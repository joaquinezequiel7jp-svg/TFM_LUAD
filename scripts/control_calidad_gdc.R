# =============================================================================
# control_calidad_gdc.R
# Control de calidad de los datos del GDC, capas 1 y 2
# (documentacion/diseno_analisis.md, sección 14). No modifica ni filtra nada.
#
#   Capa 1. Perfil sin hipótesis: para cada columna de cada tabla, tipo, NA,
#           vacíos, textos de faltante, valores únicos, variantes de escritura
#           (mayúsculas/espacios), más y menos frecuentes, mínimo, máximo,
#           mediana y valores extremos. Código genérico: no sabe nada de LUAD.
#   Capa 1b. Métricas técnicas por archivo (% asignadas, % sin gen, % sin mapear,
#           % multimapeo, % ambiguas, lecturas, hebra, genes detectados) resumidas
#           por cohorte, placa, hebra y condición; asociación de cada variable con
#           cada métrica (Kruskal-Wallis) y grupos donde se concentran los valores
#           extremos (Fisher + Benjamini-Hochberg). No se le dice qué grupos buscar.
#   Capa 2. Invariantes: reglas que deben cumplirse por construcción, escritas
#           aparte en scripts/reglas/*.yaml y evaluadas con el paquete validate.
#           Informa, por regla, cuántos archivos la cumplen, cuántos no y cuáles.
#
# Tablas que se revisan, por proyecto:
#   archivos: diseño + resumen de STAR + resumen de cada columna de la matriz
#             (suma, NA, negativos, no enteros, genes detectados) + archivo
#             descargado presente y su MD5.
#   genes:    anotación GENCODE v36 (una vez, común a los proyectos).
#
# Antes de empezar valida las entradas (archivos presentes, columnas, mismos
# file_id); si algo no cuadra, se detiene. Una regla que falla NO detiene el
# script: se informa.
# Prueba: scripts/pruebas/probar_control_calidad_gdc.R (datos inventados).
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/control_calidad_gdc.R --datos "<carpeta de descargar_gdc.R>" \
#           --salida resultados/control_calidad
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto, ambos)
#           --reglas scripts/reglas (carpeta de reglas)
#           --sin-md5 (no recalcula el MD5 de los archivos; más rápido)
#
# Salidas (en --salida):
#   capa1_perfil_<tabla>.tsv        una fila por columna
#   capa2_reglas_<tabla>.tsv        una fila por regla: cumplen, fallan, NA, error, fuente
#   (cada regla debe declarar meta: fuente y referencia; si falta, el script se detiene)
#   capa2_fallas_<tabla>.tsv        una fila por (registro, regla) que falla
#   capa1b_metricas_por_archivo.tsv métricas técnicas y z robustos de cada archivo
#   capa1b_metricas_por_grupo.tsv   cuantiles de cada métrica por cohorte, placa, hebra, condición
#   capa1b_asociacion.tsv           Kruskal-Wallis y eta2_H por variable y métrica
#   capa1b_concentracion_extremos.tsv  Fisher por grupo; senal = TRUE si el grupo concentra extremos
#   control_calidad.txt             informe legible
#   sessionInfo_control_calidad.txt versiones de R y paquetes
# =============================================================================

suppressPackageStartupMessages({ library(data.table); library(validate) })

leer_argumentos <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  opc <- list(datos = NULL, salida = NULL, proyectos = c("TCGA-LUAD", "CPTAC-3"),
              reglas = file.path("scripts", "reglas"), md5 = TRUE)
  i <- 1
  while (i <= length(a)) {
    if (a[i] == "--datos") { opc$datos <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--salida") { opc$salida <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--reglas") { opc$reglas <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--sin-md5") { opc$md5 <- FALSE; i <- i + 1 }
    else if (a[i] == "--proyectos") {
      j <- i + 1; v <- character()
      while (j <= length(a) && !startsWith(a[j], "--")) { v <- c(v, a[j]); j <- j + 1 }
      opc$proyectos <- v; i <- j
    } else stop("Argumento desconocido: ", a[i], call. = FALSE)
  }
  if (is.null(opc$datos) || is.null(opc$salida)) stop("Faltan --datos y/o --salida", call. = FALSE)
  opc
}

# ------------------------------------------------- validación de entradas ----
exigir_archivo <- function(ruta) if (!file.exists(ruta)) stop("No existe el archivo: ", ruta, call. = FALSE)
exigir_columnas <- function(tabla, cols, nombre) {
  falta <- setdiff(cols, names(tabla))
  if (length(falta)) stop("Faltan columnas en ", nombre, ": ", paste(falta, collapse = ", "), call. = FALSE)
}

# Columnas que usan las reglas (si falta alguna, la regla no se podría evaluar)
COLS_DISENO <- c("proyecto", "file_id", "md5", "paciente", "alicuota", "muestras", "sample_type", "is_ffpe",
                 "condicion", "pareado", "n_archivos_paciente_condicion", "duplicado",
                 "sexo", "edad_diagnostico", "paquetes_anio")
COLS_RESUMEN <- c("file_id", "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous",
                  "suma_unstranded", "suma_stranded_first", "suma_stranded_second")
COLS_GENES <- c("gene_id", "gene_name", "gene_type")

# ------------------------------------------------------ capa 1: perfil ----
TEXTO_FALTANTE <- "^(na|n/a|null|none|unknown|not reported|not documented|not applicable|not available|--|-|\\.)$"

perfil_columna <- function(x, nombre) {
  n <- length(x)
  es_na <- is.na(x)
  tipo <- class(x)[1]
  base <- data.table(columna = nombre, tipo = tipo, n = n, n_na = sum(es_na))
  if (is.character(x)) {
    xs <- x[!es_na]
    base[, `:=`(n_vacio = sum(trimws(xs) == ""),
                n_texto_faltante = sum(grepl(TEXTO_FALTANTE, tolower(trimws(xs)))),
                n_unicos = uniqueN(xs),
                # Si al pasar a minúsculas y quitar espacios hay menos valores únicos,
                # hay categorías escritas de más de una forma ("Stage I" y "stage i ")
                n_unicos_normalizado = uniqueN(tolower(gsub("\\s+", " ", trimws(xs)))),
                n_parecen_numeros = sum(grepl("^-?[0-9]+([.,][0-9]+)?$", xs)),
                largo_min = if (length(xs)) min(nchar(xs)) else NA_integer_,
                largo_max = if (length(xs)) max(nchar(xs)) else NA_integer_)]
    tab <- sort(table(xs), decreasing = TRUE)
    if (length(tab)) base[, `:=`(mas_frecuentes = paste0(head(names(tab), 5), " (", head(as.integer(tab), 5), ")", collapse = " | "),
                n_valores_unicos_una_vez = sum(tab == 1),
                menos_frecuentes = paste0(head(names(rev(tab)), 3), " (", head(as.integer(rev(tab)), 3), ")", collapse = " | "))]
  } else if (is.numeric(x) || is.logical(x)) {
    xv <- as.numeric(x[!es_na])
    med <- if (length(xv)) median(xv) else NA_real_
    dam <- if (length(xv)) mad(xv) else NA_real_
    base[, `:=`(n_unicos = uniqueN(xv), minimo = if (length(xv)) min(xv) else NA_real_,
                mediana = med, maximo = if (length(xv)) max(xv) else NA_real_,
                n_negativos = sum(xv < 0), n_ceros = sum(xv == 0),
                n_no_enteros = sum(xv != round(xv)),
                # Valores extremos: a más de 5 desviaciones robustas (mediana y MAD) de la mediana
                n_extremos_z5 = if (isTRUE(dam > 0)) sum(abs(xv - med) / dam > 5) else NA_integer_)]
    if (is.logical(x)) {
      tl <- table(x, useNA = "ifany")
      base[, mas_frecuentes := paste0(names(tl), " (", as.integer(tl), ")", collapse = " | ")]
    }
  }
  base
}

perfil_tabla <- function(tabla) rbindlist(lapply(names(tabla), function(cn) perfil_columna(tabla[[cn]], cn)), fill = TRUE)

# Señales del perfil que conviene mirar (no son errores seguros: son pistas)
senales_perfil <- function(p, tabla_nombre) {
  s <- character()
  col <- function(v) if (v %in% names(p)) p[[v]] else rep(NA, nrow(p))
  for (i in seq_len(nrow(p))) {
    r <- p[i]; cn <- r$columna
    if (r$n_na == r$n) s <- c(s, sprintf("%s: columna completamente vacía (NA)", cn))
    if (isTRUE(col("n_vacio")[i] > 0)) s <- c(s, sprintf("%s: %d textos vacíos ('')", cn, col("n_vacio")[i]))
    if (isTRUE(col("n_texto_faltante")[i] > 0)) s <- c(s, sprintf("%s: %d textos que significan faltante (unknown, not reported…)", cn, col("n_texto_faltante")[i]))
    if (isTRUE(col("n_unicos_normalizado")[i] < col("n_unicos")[i]))
      s <- c(s, sprintf("%s: categorías escritas de más de una forma (%d valores, %d al normalizar mayúsculas/espacios)",
                        cn, col("n_unicos")[i], col("n_unicos_normalizado")[i]))
    if (isTRUE(r$tipo == "character" & col("n_parecen_numeros")[i] > 0 & col("n_parecen_numeros")[i] == r$n - r$n_na - col("n_vacio")[i]))
      s <- c(s, sprintf("%s: es texto pero todos los valores parecen números (¿tipo mal leído?)", cn))
    if (isTRUE(col("n_extremos_z5")[i] > 0)) s <- c(s, sprintf("%s: %d valores extremos (|z robusto| > 5)", cn, col("n_extremos_z5")[i]))
    if (isTRUE(r$n_unicos == 1 & r$n > 1)) s <- c(s, sprintf("%s: un único valor en todas las filas (no aporta información)", cn))
  }
  if (length(s)) paste0("  [", tabla_nombre, "] ", s) else character()
}

# ----------------------------------------------------- capa 2: reglas ----
FUENTES_VALIDAS <- c("construccion", "GDC", "GENCODE", "definicion", "umbral_elegido")

evaluar_reglas <- function(tabla, archivo_reglas, id_col) {
  reglas <- validator(.file = archivo_reglas)
  # Cada regla debe declarar de dónde sale (meta: fuente y referencia)
  mt <- as.data.table(meta(reglas))
  if (!"fuente" %in% names(mt)) mt[, fuente := NA_character_]
  if (!"referencia" %in% names(mt)) mt[, referencia := NA_character_]
  mal <- mt[is.na(fuente) | !fuente %in% FUENTES_VALIDAS, name]
  if (length(mal)) stop("En ", basename(archivo_reglas), " hay reglas sin fuente válida (",
                        paste(FUENTES_VALIDAS, collapse = ", "), "): ", paste(mal, collapse = ", "), call. = FALSE)
  if (anyDuplicated(names(reglas))) stop("Nombres de regla repetidos en ", basename(archivo_reglas), call. = FALSE)
  cf <- confront(as.data.frame(tabla), reglas)
  s <- as.data.table(summary(cf))
  desc <- data.table(name = names(reglas), descripcion = description(reglas))
  s <- merge(s, desc, by = "name", sort = FALSE)
  s <- merge(s, mt[, .(name, fuente, referencia)], by = "name", sort = FALSE)
  s <- s[, .(regla = name, registros = items, cumplen = passes, fallan = fails, na = nNA,
             error, aviso = warning, fuente, descripcion, referencia, expresion = expression)]
  # Qué registros fallan cada regla
  v <- values(cf)
  if (!is.list(v)) v <- list(v)
  fallas <- rbindlist(lapply(v, function(m) {
    if (!is.matrix(m) || nrow(m) != nrow(tabla)) return(NULL)
    rbindlist(lapply(colnames(m), function(rg) {
      f <- which(!m[, rg] & !is.na(m[, rg]))
      if (length(f)) data.table(regla = rg, id = tabla[[id_col]][f]) else NULL
    }))
  }))
  if (!nrow(fallas)) fallas <- data.table(regla = character(), id = character())
  setnames(fallas, "id", id_col)
  list(resumen = s, fallas = fallas)
}

# ------------------------------------------- tabla de archivos por proyecto ----
armar_tabla_archivos <- function(proyecto, datos, calcular_md5, genes) {
  rutas <- file.path(datos, c(paste0("diseno_", proyecto, ".tsv"), paste0("resumen_star_", proyecto, ".tsv"),
                              paste0("conteos_", proyecto, ".rds")))
  for (r in rutas) exigir_archivo(r)
  dis <- fread(rutas[1], na.strings = "NA")   # los textos vacíos quedan como "" (para poder contarlos)
  res <- fread(rutas[2])
  obj <- readRDS(rutas[3])
  exigir_columnas(dis, COLS_DISENO, basename(rutas[1]))
  exigir_columnas(res, COLS_RESUMEN, basename(rutas[2]))
  if (!is.matrix(obj$conteos)) stop("En ", basename(rutas[3]), ", 'conteos' no es una matriz", call. = FALSE)
  X <- obj$conteos
  if (!setequal(dis$file_id, res$file_id))
    stop("Los file_id del diseño y del resumen de STAR no coinciden (", proyecto, ")", call. = FALSE)
  if (!setequal(dis$file_id, colnames(X)))
    stop("Los file_id del diseño y las columnas de la matriz no coinciden (", proyecto, ")", call. = FALSE)

  mat <- data.table(file_id = colnames(X),
                    suma_matriz = colSums(X, na.rm = TRUE),
                    na_matriz = colSums(is.na(X)),
                    negativos_matriz = colSums(X < 0, na.rm = TRUE),
                    no_enteros_matriz = colSums(X != round(X), na.rm = TRUE),
                    genes_detectados = colSums(X > 0, na.rm = TRUE))
  # Métricas de calidad de librería calculadas sobre la matriz (en % de las lecturas asignadas):
  #   pct_mito      genes mitocondriales (gene_name que empieza con "MT-", GENCODE)
  #   pct_ribosomal genes de ARN ribosomal (gene_type rRNA, rRNA_pseudogene, Mt_rRNA)
  #   pct_gen_top   el gen con más lecturas del archivo (librería dominada por pocos genes)
  ga <- genes[match(rownames(X), genes$gene_id)]
  es_mito <- !is.na(ga$gene_name) & startsWith(ga$gene_name, "MT-")
  es_ribo <- !is.na(ga$gene_type) & ga$gene_type %in% c("rRNA", "rRNA_pseudogene", "Mt_rRNA")
  tot <- pmax(mat$suma_matriz, 1)
  mat[, `:=`(pct_mito = 100 * colSums(X[es_mito, , drop = FALSE], na.rm = TRUE) / tot,
             pct_ribosomal = 100 * colSums(X[es_ribo, , drop = FALSE], na.rm = TRUE) / tot,
             pct_gen_top = 100 * apply(X, 2, max, na.rm = TRUE) / tot)]
  t <- merge(dis, res[, COLS_RESUMEN, with = FALSE], by = "file_id", sort = FALSE)
  t <- merge(t, mat, by = "file_id", sort = FALSE)

  # Archivos descargados: presentes, MD5 y sobrantes en la carpeta
  carpeta <- file.path(datos, "archivos", proyecto)
  ruta_f <- file.path(carpeta, paste0(t$file_id, ".tsv"))
  t[, archivo_existe := file.exists(ruta_f)]
  # Ojo: dentro de t[...] el nombre 'md5' es la columna del diseño, por eso el argumento se llama calcular_md5
  t[, md5_local := if (calcular_md5) ifelse(archivo_existe, unname(tools::md5sum(ruta_f)), NA_character_) else NA_character_]
  en_carpeta <- if (dir.exists(carpeta)) sub("[.]tsv$", "", list.files(carpeta, pattern = "[.]tsv$")) else character()
  attr(t, "sobrantes") <- setdiff(en_carpeta, t$file_id)
  attr(t, "orden_matriz_ok") <- identical(colnames(X), as.character(obj$diseno$file_id))
  attr(t, "genes_matriz_ok") <- identical(rownames(X), genes$gene_id)
  t
}

# ------------------------------------- capa 1b: métricas técnicas por grupo ----
# Pregunta: ¿hay grupos de archivos (cohorte, placa, hebra, condición) con un
# perfil técnico distinto? No se le dice qué grupos buscar: se calculan las
# métricas para todos los archivos y el código informa dónde se concentran los
# valores extremos. Umbrales (elegidos, ver diseno_analisis.md §14.2):
UMBRAL_Z_EXTREMO <- 5      # |z robusto| > 5 dentro de la cohorte = extremo (igual que la capa 1)
UMBRAL_Q <- 0.05           # q (Benjamini-Hochberg) de la prueba de Fisher
MIN_EXTREMOS_GRUPO <- 3    # mínimo de extremos en un grupo para señalarlo
# Métricas técnicas por archivo. Criterio (diseno_analisis.md §14.2): todas las medidas
# derivables del resumen de STAR (las 5 categorías de lecturas, que son exhaustivas, la
# hebra y el total) más estas de la matriz: genes detectados, % mitocondrial, % ribosomal
# y % del gen más expresado. Los resultados de FastQC del GDC no se repiten acá: entran
# como campos de metadatos en scripts/relacionar_metadatos_qc.R.
METRICAS <- c("lecturas_totales_M", "pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo",
              "pct_ambiguas", "frac_hebra2", "genes_detectados", "pct_mito", "pct_ribosomal", "pct_gen_top")
VARIABLES_GRUPO <- c("placa", "hebra", "condicion")

# Placa de secuenciación: 6.º bloque del código de la alícuota de TCGA (GDC, "TCGA Barcode").
placa_tcga <- function(alicuota) vapply(strsplit(alicuota, "-", fixed = TRUE), function(x)
  if (length(x) >= 7 && x[1] == "TCGA") x[6] else NA_character_, character(1))

# Clase de hebra a partir de la fracción stranded_second / (first + second):
# ~0,5 = sin hebra (las dos hebras por igual); cerca de 1 o de 0 = con hebra.
clase_hebra <- function(f) fifelse(f > 0.9, "con hebra (reversa)", fifelse(f < 0.1, "con hebra (directa)",
                           fifelse(f >= 0.4 & f <= 0.6, "sin hebra", "intermedia")))

metricas_tecnicas <- function(t, proyecto) {
  m <- t[, .(file_id, cohorte = proyecto, paciente, condicion, alicuota, genes_detectados,
             pct_mito, pct_ribosomal, pct_gen_top,
             N_unmapped, N_multimapping, N_noFeature, N_ambiguous, suma_unstranded,
             suma_stranded_first, suma_stranded_second)]
  # Cada lectura cae en una sola categoría: asignada a un gen, sin mapear, multimapeo, sin gen o ambigua
  m[, total := suma_unstranded + N_unmapped + N_multimapping + N_noFeature + N_ambiguous]
  m[, `:=`(lecturas_totales_M = total / 1e6,
           pct_asignadas = 100 * suma_unstranded / total, pct_sin_gen = 100 * N_noFeature / total,
           pct_sin_mapear = 100 * N_unmapped / total, pct_multimapeo = 100 * N_multimapping / total,
           pct_ambiguas = 100 * N_ambiguous / total,
           frac_hebra2 = suma_stranded_second / (suma_stranded_first + suma_stranded_second))]
  m[, `:=`(placa = placa_tcga(alicuota), hebra = clase_hebra(frac_hebra2))]
  # z robusto de cada métrica dentro de la cohorte
  for (mt in METRICAS) {
    x <- m[[mt]]; med <- median(x, na.rm = TRUE); dam <- mad(x, na.rm = TRUE)
    zc <- paste0("z_", mt)
    m[, (zc) := if (isTRUE(dam > 0)) (x - med) / dam else NA_real_]
  }
  m[, n_metricas_extremas := rowSums(abs(as.matrix(.SD)) > UMBRAL_Z_EXTREMO, na.rm = TRUE), .SDcols = paste0("z_", METRICAS)]
  m[, c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous", "suma_stranded_first", "suma_stranded_second", "total") := NULL]
  m
}

cuantiles <- function(x) { q <- quantile(x, c(0, .25, .5, .75, 1), na.rm = TRUE, names = FALSE)
  list(n = sum(!is.na(x)), minimo = q[1], q1 = q[2], mediana = q[3], q3 = q[4], maximo = q[5]) }

resumen_por_grupo <- function(M) {
  out <- list()
  for (mt in METRICAS) {
    d <- data.table(cohorte = M$cohorte, x = M[[mt]])
    out[[length(out) + 1]] <- d[, c(list(metrica = mt, variable = "cohorte", grupo = cohorte[1]), cuantiles(x)), by = cohorte][, cohorte := NA_character_]
    for (v in VARIABLES_GRUPO) {
      d <- data.table(cohorte = M$cohorte, grupo = M[[v]], x = M[[mt]])[!is.na(grupo)]
      if (nrow(d)) out[[length(out) + 1]] <- d[, c(list(metrica = mt, variable = v), cuantiles(x)), by = .(cohorte, grupo)]
    }
  }
  r <- rbindlist(out, use.names = TRUE, fill = TRUE)
  setcolorder(r, c("cohorte", "variable", "grupo", "metrica"))
  r
}

# ¿Cuánto explica cada variable de cada métrica? Kruskal-Wallis y eta2_H = (H - k + 1) / (n - k)
# (Tomczak & Tomczak 2014; ver documentacion/conceptos_explicados.md §14)
asociacion <- function(M) {
  filas <- list()
  combos <- c(list(list(cohorte = NA, variable = "cohorte", d = M)),
              unlist(lapply(unique(M$cohorte), function(co) lapply(VARIABLES_GRUPO, function(v)
                list(cohorte = co, variable = v, d = M[cohorte == co]))), recursive = FALSE))
  for (cb in combos) for (mt in METRICAS) {
    d <- cb$d[!is.na(get(cb$variable)) & !is.na(get(mt))]
    g <- d[[cb$variable]]; k <- uniqueN(g); n <- nrow(d)
    if (k < 2 || n <= k) next
    kw <- kruskal.test(d[[mt]], factor(g))
    filas[[length(filas) + 1]] <- data.table(cohorte = cb$cohorte, variable = cb$variable, metrica = mt, grupos = k, n = n,
                                             H = unname(kw$statistic), p = kw$p.value,
                                             eta2_H = (unname(kw$statistic) - k + 1) / (n - k))
  }
  rbindlist(filas)
}

# ¿En qué grupos se concentran los extremos? Fisher (unilateral) por cohorte, métrica, variable y grupo
concentracion_extremos <- function(M) {
  filas <- list()
  for (co in unique(M$cohorte)) for (mt in METRICAS) {
    d <- M[cohorte == co]; ext <- abs(d[[paste0("z_", mt)]]) > UMBRAL_Z_EXTREMO
    ext[is.na(ext)] <- FALSE
    if (!any(ext)) next
    for (v in VARIABLES_GRUPO) {
      g <- d[[v]]; if (all(is.na(g)) || uniqueN(g[!is.na(g)]) < 2) next
      for (gr in unique(g[!is.na(g)])) {
        en <- !is.na(g) & g == gr
        tab <- matrix(c(sum(ext & en), sum(!ext & en), sum(ext & !en), sum(!ext & !en)), 2)
        filas[[length(filas) + 1]] <- data.table(cohorte = co, metrica = mt, variable = v, grupo = gr,
          n_grupo = sum(en), extremos_grupo = sum(ext & en), extremos_cohorte = sum(ext), n_cohorte = nrow(d),
          p = fisher.test(tab, alternative = "greater")$p.value)
      }
    }
  }
  r <- rbindlist(filas)
  if (!nrow(r)) return(data.table(cohorte = character(), metrica = character(), variable = character(), grupo = character(),
                                  n_grupo = integer(), extremos_grupo = integer(), extremos_cohorte = integer(),
                                  n_cohorte = integer(), p = numeric(), q = numeric(), senal = logical()))
  r[, q := p.adjust(p, "BH")]
  r[, senal := q < UMBRAL_Q & extremos_grupo >= MIN_EXTREMOS_GRUPO]
  r[order(-senal, q)]
}

# ------------------------------------------------------------- principal ----
main <- function() {
  opc <- leer_argumentos()
  dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
  reglas_arch <- file.path(opc$reglas, "reglas_archivos_gdc.yaml")
  reglas_gen <- file.path(opc$reglas, "reglas_genes.yaml")
  for (r in c(reglas_arch, reglas_gen, file.path(opc$datos, "genes_gencode_v36.tsv"))) exigir_archivo(r)

  genes <- fread(file.path(opc$datos, "genes_gencode_v36.tsv"), na.strings = "NA")
  exigir_columnas(genes, COLS_GENES, "genes_gencode_v36.tsv")

  inf <- c(sprintf("Control de calidad (capas 1, 1b y 2) - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
           sprintf("Datos: %s | reglas: %s | MD5: %s", opc$datos, opc$reglas, if (opc$md5) "recalculado" else "omitido"))
  tablas <- list()
  for (p in opc$proyectos) {
    message("Armando tabla de archivos de ", p, " ...")
    tablas[[paste0("archivos_", p)]] <- armar_tabla_archivos(p, opc$datos, opc$md5, genes)
  }
  tablas[["genes"]] <- genes

  # Capa 1
  inf <- c(inf, "", strrep("=", 78), "CAPA 1. Perfil de cada columna (detalle en capa1_perfil_<tabla>.tsv)", strrep("=", 78),
           "Señales para mirar (pistas, no errores seguros):")
  for (nm in names(tablas)) {
    message("Capa 1: ", nm)
    p <- perfil_tabla(tablas[[nm]])
    fwrite(p, file.path(opc$salida, paste0("capa1_perfil_", nm, ".tsv")), sep = "\t")
    inf <- c(inf, senales_perfil(p, nm))
  }

  # Capa 1b
  inf <- c(inf, "", strrep("=", 78), "CAPA 1b. Métricas técnicas por grupo (detalle en capa1b_*.tsv)", strrep("=", 78))
  M <- rbindlist(lapply(opc$proyectos, function(p) metricas_tecnicas(tablas[[paste0("archivos_", p)]], p)))
  fwrite(M, file.path(opc$salida, "capa1b_metricas_por_archivo.tsv"), sep = "\t")
  RG <- resumen_por_grupo(M); fwrite(RG, file.path(opc$salida, "capa1b_metricas_por_grupo.tsv"), sep = "\t")
  AS <- asociacion(M); fwrite(AS, file.path(opc$salida, "capa1b_asociacion.tsv"), sep = "\t")
  CE <- concentracion_extremos(M); fwrite(CE, file.path(opc$salida, "capa1b_concentracion_extremos.tsv"), sep = "\t")
  inf <- c(inf, "Medianas por cohorte:")
  med <- dcast(RG[variable == "cohorte"], metrica ~ grupo, value.var = "mediana")
  inf <- c(inf, capture.output(print(med[match(METRICAS, metrica)], digits = 3, row.names = FALSE)))
  if (nrow(AS)) {
    ac <- AS[variable == "cohorte"][order(-eta2_H)]
    inf <- c(inf, "", "Cuánto separa la cohorte cada métrica (eta2_H de Kruskal-Wallis; 0 = nada, 1 = todo):",
             sprintf("  %-20s %.2f", ac$metrica, ac$eta2_H))
  }
  inf <- c(inf, "", sprintf("Grupos donde se concentran los extremos (|z| > %g dentro de la cohorte; Fisher, q < %g, al menos %d extremos):",
                            UMBRAL_Z_EXTREMO, UMBRAL_Q, MIN_EXTREMOS_GRUPO))
  ce <- CE[senal == TRUE]
  if (nrow(ce)) inf <- c(inf, sprintf("  [%s] %-18s %s = %-22s %d de %d archivos del grupo son extremos (%d extremos en la cohorte); q = %.2g",
                                      ce$cohorte, ce$metrica, ce$variable, ce$grupo, ce$extremos_grupo, ce$n_grupo,
                                      ce$extremos_cohorte, ce$q))
  else inf <- c(inf, "  Ninguno.")
  multi <- M[n_metricas_extremas >= 2][order(-n_metricas_extremas)]
  inf <- c(inf, "", "Archivos extremos en 2 o más métricas:")
  if (nrow(multi)) inf <- c(inf, sprintf("  [%s] %s  %s  placa=%s  %s  métricas extremas: %d", multi$cohorte, multi$file_id,
                                         multi$condicion, multi$placa, multi$hebra, multi$n_metricas_extremas))
  else inf <- c(inf, "  Ninguno.")

  # Capa 2
  inf <- c(inf, "", strrep("=", 78), "CAPA 2. Reglas (detalle en capa2_reglas_<tabla>.tsv y capa2_fallas_<tabla>.tsv)", strrep("=", 78))
  for (nm in names(tablas)) {
    message("Capa 2: ", nm)
    es_gen <- nm == "genes"
    r <- evaluar_reglas(tablas[[nm]], if (es_gen) reglas_gen else reglas_arch, if (es_gen) "gene_id" else "file_id")
    fwrite(r$resumen, file.path(opc$salida, paste0("capa2_reglas_", nm, ".tsv")), sep = "\t")
    fwrite(r$fallas, file.path(opc$salida, paste0("capa2_fallas_", nm, ".tsv")), sep = "\t")
    inf <- c(inf, "", sprintf("[%s] %d reglas: %d sin fallas, %d con fallas, %d con error de evaluación",
                              nm, nrow(r$resumen), sum(r$resumen$fallan == 0 & !r$resumen$error),
                              sum(r$resumen$fallan > 0), sum(r$resumen$error)))
    malas <- r$resumen[fallan > 0 | error]
    for (i in seq_len(nrow(malas)))
      inf <- c(inf, sprintf("  %-38s fallan %d de %d%s  -> %s", malas$regla[i], malas$fallan[i], malas$registros[i],
                            if (malas$error[i]) " (ERROR al evaluar)" else "",
                            paste0("[", malas$fuente[i], "] ", malas$descripcion[i])))
    if (!es_gen) {
      sob <- attr(tablas[[nm]], "sobrantes")
      inf <- c(inf, sprintf("  %-38s %d %s", "archivos_sobrantes_en_carpeta", length(sob),
                            if (length(sob)) paste0("-> ", paste(head(sob, 5), collapse = ", ")) else "(ninguno)"),
               sprintf("  %-38s %s", "orden_matriz_igual_al_diseno", attr(tablas[[nm]], "orden_matriz_ok")),
               sprintf("  %-38s %s", "filas_matriz_iguales_a_genes", attr(tablas[[nm]], "genes_matriz_ok")))
    }
  }
  writeLines(inf, file.path(opc$salida, "control_calidad.txt"), useBytes = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_control_calidad.txt"))
  message("Listo. Informe en ", file.path(opc$salida, "control_calidad.txt"))
}

main()

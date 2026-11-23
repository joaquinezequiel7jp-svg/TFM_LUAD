# =============================================================================
# explorar_metricas.R  (exploración v0.2, script 2)
# Responde, sin excluir nada, las preguntas 2 y 3 de la exploración y prepara la
# base de la pregunta 4 (documentacion/diseno_analisis.md §1, "Tabla única de las
# 13 preguntas"; comparación punto por punto aprobada el 2026-11-20).
#
#   Pregunta 2. ¿Qué valor tiene cada métrica técnica en cada archivo?
#     2a  2a_resumen_por_condicion.tsv: por cohorte, condición y métrica (solo
#         archivos que entran): n, mediana, Q1, Q3, mínimo, máximo, asimetría de
#         Bowley. 2a_tumor_contra_normal.tsv: por cohorte y métrica, A tumor contra
#         normal (Mann-Whitney, con p y q), tamaño del efecto, y mediana de
#         Δ = tumor - normal dentro de los pares, solo con pacientes que tienen UN
#         archivo por condición (se informa cuántos pares quedan afuera por repetidos).
#     2b  2b_metricas_por_archivo.tsv: una fila por archivo con las 11 métricas.
#     2c  2c_control_suma_100.tsv: archivos en los que los 5 % de destino NO suman
#         100. Por construcción (el total es la suma de las cinco cuentas) solo
#         fallan los archivos con valores faltantes o negativos.
#     2d  figura por cohorte: cajas de cada métrica, tumor y normal lado a lado.
#   Pregunta 3. ¿Qué clase de hebra tiene cada archivo y cuál es la mayoritaria?
#     3a  3a_clases_de_hebra.tsv (archivos por clase: sin hebra 0,4–0,6; > 0,9;
#         < 0,1; sin clasificar), 3a_clase_mayoritaria.tsv y 3a_saldrian_por_hebra.tsv
#         (cuántos no coinciden con la mayoritaria, por condición y par).
#     3b  3b_hebra_por_archivo.tsv: fracción, clase y si coincide con la mayoritaria.
#     3c  figura por cohorte: histograma con líneas en 0,1; 0,4; 0,6; 0,9.
#   Base de la pregunta 4 (4a–4c las arma el script 5, con el atípico del script 3):
#     4base_extremos_por_archivo.tsv: por archivo y métrica (todas menos la fracción
#         de hebra, que tiene su regla por clases): valor, mediana y MAD del grupo,
#         z robusto, lado y extremo sí/no con 2,5; 3,5 y 5. Si |Bowley| del grupo
#         > 0,2, también z y extremos con MAD doble.
#     4base_calibracion.tsv: por cohorte, métrica, condición y umbral, cuántos
#         extremos y cuántos de pacientes con par (decisión 2 del 15/11).
#     4base_alguna_metrica_destino.tsv: archivos extremos en al menos una métrica
#         de destino. 4base_grupos_mad_cero.tsv y 4base_grupos_mad_doble.tsv.
#
# Salidas (estructura aprobada el 2026-11-20): <salida>/metricas.txt (informe) y
#   sessionInfo_metricas.txt; <salida>/tablas/ (TODA tabla del informe, con el
#   código de la salida al comienzo del nombre); <salida>/figuras/ (PNG y PDF).
#   0_archivos_por_cohorte.tsv es la tabla del encabezado del informe.
#
# Reglas aplicadas (registradas en diseno_analisis.md §1):
#   - la vara (mediana, MAD, Bowley) es por COHORTE Y CONDICIÓN (18/11);
#   - se calcula SOLO con los archivos que entran (tumor primario y normal sólido,
#     columna "entra" del inventario); los demás figuran con sus valores y sin z;
#   - los archivos repetidos de un paciente entran en la vara (la decisión d es posterior);
#   - MAD = 0: no hay z (NA) y el informe nombra el grupo.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/explorar_metricas.R --datos ../datos_gdc \
#           --inventario resultados/exploracion/inventario/tablas/1b_inventario_por_archivo.tsv \
#           --salida resultados/exploracion/metricas
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto). --datos acepta varias
#   carpetas: para cada cohorte se usa la primera que tenga resumen_star_<cohorte>.tsv
#   (Seo entra cuando esté producido, con los mismos nombres de archivo).
# Entradas por cohorte: resumen_star_<p>.tsv y conteos_<p>.rds (scripts/descargar_gdc.R);
#   genes_gencode_v36.tsv; tablas/1b_inventario_por_archivo.tsv (scripts/explorar_inventario.R).
# Prueba: scripts/pruebas/probar_explorar_metricas.R
# =============================================================================

source(file.path("scripts", "funciones_comunes.R"))

# ------------------------------------------------------------ argumentos ----
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, defecto = NULL, multiple = FALSE) {
  i <- which(args == paste0("--", nombre))
  if (!length(i)) return(defecto)
  fin <- i + 1
  while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]
  if (multiple) v else v[1]
}
opc <- list(datos = leer_opcion("datos", multiple = TRUE), inventario = leer_opcion("inventario"),
            salida = leer_opcion("salida"),
            proyectos = leer_opcion("proyectos", c("TCGA-LUAD", "CPTAC-3"), multiple = TRUE))
for (o in c("datos", "inventario", "salida"))
  if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
preparar_salida(opc$salida)

COLS_RESUMEN <- c("file_id", "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous",
                  "suma_unstranded", "suma_stranded_first", "suma_stranded_second")
DESTINO <- c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas")
CLASE_METRICA <- c(pct_asignadas = "destino", pct_sin_gen = "destino", pct_sin_mapear = "destino",
                   pct_multimapeo = "destino", pct_ambiguas = "destino", frac_hebra2 = "destino",
                   lecturas_totales_M = "cantidad", genes_detectados = "cantidad",
                   pct_mito = "composicion", pct_ribosomal = "composicion", pct_gen_top = "composicion")
METRICAS <- names(CLASE_METRICA)
METRICAS_Z <- setdiff(METRICAS, "frac_hebra2")   # la hebra tiene su regla por clases (14/11)
TOLERANCIA_SUMA <- 1e-3

# --------------------------------------------------------------- lectura ----
inv <- leer_tabla_validada(opc$inventario, c("cohorte", "archivo", "paciente", "condicion", "entra",
                                             "pareado", "n_archivos_condicion"))
buscar <- function(nombre) {
  r <- file.path(opc$datos, nombre)
  r <- r[file.exists(r)]
  if (!length(r)) stop("No encuentro ", nombre, " en ", paste(opc$datos, collapse = ", "), call. = FALSE)
  r[1]
}
ruta_genes <- buscar("genes_gencode_v36.tsv")
genes <- leer_tabla_validada(ruta_genes, c("gene_id", "gene_name", "gene_type"))

metricas_cohorte <- function(p) {
  res <- leer_tabla_validada(buscar(paste0("resumen_star_", p, ".tsv")), COLS_RESUMEN,
                             numericas = COLS_RESUMEN[-1])
  obj <- readRDS(buscar(paste0("conteos_", p, ".rds")))
  X <- if (is.list(obj) && !is.null(obj$conteos)) obj$conteos else obj
  if (!is.matrix(X)) stop("conteos_", p, ".rds no contiene una matriz de conteos", call. = FALSE)
  inv_p <- inv[cohorte == p]
  # Control: los mismos archivos en el inventario, el resumen de STAR y la matriz
  a <- list(inventario = inv_p$archivo, resumen = res$file_id, matriz = colnames(X))
  for (i in 2:3) if (!setequal(a[[1]], a[[i]]))
    stop(p, ": el inventario y ", names(a)[i], " no tienen los mismos archivos (p. ej., ",
         c(setdiff(a[[1]], a[[i]]), setdiff(a[[i]], a[[1]]))[1], ")", call. = FALSE)
  if (anyDuplicated(res$file_id)) stop(p, ": archivos repetidos en el resumen de STAR", call. = FALSE)
  # Métricas de la matriz (en % de las lecturas asignadas)
  ga <- genes[match(rownames(X), genes$gene_id)]
  es_mito <- !is.na(ga$gene_name) & startsWith(ga$gene_name, "MT-")
  es_ribo <- !is.na(ga$gene_type) & ga$gene_type %in% c("rRNA", "rRNA_pseudogene", "Mt_rRNA")
  tot <- colSums(X, na.rm = TRUE)
  mat <- data.table(archivo = colnames(X), genes_detectados = colSums(X > 0, na.rm = TRUE),
                    pct_mito = 100 * colSums(X[es_mito, , drop = FALSE], na.rm = TRUE) / tot,
                    pct_ribosomal = 100 * colSums(X[es_ribo, , drop = FALSE], na.rm = TRUE) / tot,
                    pct_gen_top = 100 * apply(X, 2, max, na.rm = TRUE) / tot)
  # Métricas del resumen de STAR (en % del total que contó STAR)
  m <- res[, .(archivo = file_id,
               total = N_unmapped + N_multimapping + N_noFeature + N_ambiguous + suma_unstranded,
               N_unmapped, N_multimapping, N_noFeature, N_ambiguous, suma_unstranded,
               suma_stranded_first, suma_stranded_second)]
  m[, `:=`(lecturas_totales_M = total / 1e6,
           pct_asignadas = 100 * suma_unstranded / total, pct_sin_gen = 100 * N_noFeature / total,
           pct_sin_mapear = 100 * N_unmapped / total, pct_multimapeo = 100 * N_multimapping / total,
           pct_ambiguas = 100 * N_ambiguous / total,
           frac_hebra2 = suma_stranded_second / (suma_stranded_first + suma_stranded_second),
           negativos = (N_unmapped < 0) | (N_multimapping < 0) | (N_noFeature < 0) | (N_ambiguous < 0) |
                       (suma_unstranded < 0))]
  m <- merge(m, mat, by = "archivo", sort = FALSE)
  m <- merge(inv_p[, .(cohorte, archivo, paciente, condicion, entra, pareado, n_archivos_condicion)],
             m, by = "archivo", sort = FALSE)
  m
}
met <- rbindlist(lapply(opc$proyectos, metricas_cohorte), use.names = TRUE)
met[, suma_destino := pct_asignadas + pct_sin_gen + pct_sin_mapear + pct_multimapeo + pct_ambiguas]
met[, control_suma_100 := !is.na(suma_destino) & abs(suma_destino - 100) < TOLERANCIA_SUMA &
      !is.na(negativos) & !negativos]
guardar_tabla(met[, c("cohorte", "archivo", "paciente", "condicion", "entra", "pareado", "n_archivos_condicion",
                      METRICAS, "suma_destino", "control_suma_100"), with = FALSE],
              opc$salida, "2b_metricas_por_archivo.tsv")

# ------------------------------------------------------------ pregunta 2 ----
largo <- melt(met[, c("cohorte", "archivo", "paciente", "condicion", "entra", "pareado",
                      "n_archivos_condicion", METRICAS), with = FALSE],
              id.vars = c("cohorte", "archivo", "paciente", "condicion", "entra", "pareado", "n_archivos_condicion"),
              variable.name = "metrica", value.name = "valor", variable.factor = FALSE)
largo[, clase := unname(CLASE_METRICA[metrica])]
dentro <- largo[entra == "si"]

resumen2a <- dentro[, {
  q <- quantile(valor, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE, names = FALSE)
  .(n = sum(!is.na(valor)), mediana = q[3], Q1 = q[2], Q3 = q[4], minimo = q[1], maximo = q[5],
    bowley = if (sum(!is.na(valor)) < 2) NA_real_ else asimetria(valor))
}, by = .(cohorte, metrica, condicion)][order(cohorte, metrica, condicion)]
guardar_tabla(resumen2a, opc$salida, "2a_resumen_por_condicion.tsv")

# A tumor contra normal y Δ dentro de los pares (solo pacientes con un archivo por condición)
pares_unicos <- dentro[pareado == "si" & n_archivos_condicion == 1]
pares_unicos <- pares_unicos[, if (all(c("tumor", "normal") %in% condicion)) .SD, by = .(cohorte, metrica, paciente)]
pares_cohorte <- dentro[pareado == "si", .(pares = uniqueN(paciente)), by = cohorte]
tn <- dentro[, {
  a <- prob_A(valor[condicion == "tumor"], valor[condicion == "normal"])
  .(A_tumor_vs_normal = a$A, p_A = a$p)
}, by = .(cohorte, metrica)]
delta <- pares_unicos[, .(delta = valor[condicion == "tumor"] - valor[condicion == "normal"]),
                      by = .(cohorte, metrica, paciente)]
delta_res <- delta[, .(pares_usados = .N, mediana_delta = median(delta, na.rm = TRUE)), by = .(cohorte, metrica)]
tn <- merge(tn, delta_res, by = c("cohorte", "metrica"), all.x = TRUE)
tn <- merge(tn, pares_cohorte, by = "cohorte", all.x = TRUE)
tn[is.na(pares_usados), pares_usados := 0L]
tn[, pares_excluidos_por_repetidos := pares - pares_usados]
# (2026-11-20) Tamaño del efecto con criterio declarado (no se eligen filas a mano) y q de BH por cohorte
tn[, `:=`(distancia_a_0.5 = abs(A_tumor_vs_normal - 0.5), efecto = categoria_A(A_tumor_vs_normal))]
tn[, q_A := ajustar_bh(p_A), by = cohorte]
setcolorder(tn, c("cohorte", "metrica", "A_tumor_vs_normal", "distancia_a_0.5", "efecto", "p_A", "q_A"))
tn <- tn[order(cohorte, -distancia_a_0.5)]
guardar_tabla(tn, opc$salida, "2a_tumor_contra_normal.tsv")

control2c <- met[control_suma_100 == FALSE, .(cohorte, archivo, condicion, entra, suma_destino)]
guardar_tabla(control2c, opc$salida, "2c_control_suma_100.tsv")

# ------------------------------------------------------------ pregunta 3 ----
clase_hebra <- function(f) fifelse(is.na(f), "sin dato",
                           fifelse(f >= 0.4 & f <= 0.6, "sin hebra",
                           fifelse(f > 0.9, "con hebra (> 0,9)",
                           fifelse(f < 0.1, "con hebra (< 0,1)", "sin clasificar"))))
heb <- met[, .(cohorte, archivo, paciente, condicion, entra, pareado, frac_hebra2,
               clase_hebra = clase_hebra(frac_hebra2))]
mayor <- heb[entra == "si", .N, by = .(cohorte, clase_hebra)][order(cohorte, -N)][, .SD[1], by = cohorte]
setnames(mayor, c("clase_hebra", "N"), c("clase_mayoritaria", "archivos_clase_mayoritaria"))
heb <- merge(heb, mayor[, .(cohorte, clase_mayoritaria)], by = "cohorte", sort = FALSE)
heb[, coincide := clase_hebra == clase_mayoritaria]
guardar_tabla(heb, opc$salida, "3b_hebra_por_archivo.tsv")
por_clase <- heb[entra == "si", .N, by = .(cohorte, clase_hebra)][order(cohorte, -N)]
saldrian <- heb[entra == "si" & coincide == FALSE, .N, by = .(cohorte, condicion, pareado)][order(cohorte)]
guardar_tabla(por_clase, opc$salida, "3a_clases_de_hebra.tsv")
guardar_tabla(mayor, opc$salida, "3a_clase_mayoritaria.tsv")
guardar_tabla(saldrian, opc$salida, "3a_saldrian_por_hebra.tsv")

# --------------------------------------------------------- base pregunta 4 ----
ext <- largo[metrica %in% METRICAS_Z]
ext[, `:=`(mediana_grupo = NA_real_, mad_grupo = NA_real_, z = NA_real_, bowley_grupo = NA_real_,
           usa_mad_doble = FALSE, z_doble = NA_real_)]
mad_cero <- list()
for (g in unique(ext[entra == "si", paste(cohorte, condicion, metrica, sep = "|")])) {
  k <- strsplit(g, "|", fixed = TRUE)[[1]]
  idx <- which(ext$entra == "si" & ext$cohorte == k[1] & ext$condicion == k[2] & ext$metrica == k[3])
  v <- ext$valor[idx]
  z <- z_robusto(v)
  b <- if (sum(!is.na(v)) < 2) NA_real_ else asimetria(v)
  set(ext, idx, "mediana_grupo", median(v, na.rm = TRUE))
  set(ext, idx, "mad_grupo", CONSTANTE_MAD * median(abs(v - median(v, na.rm = TRUE)), na.rm = TRUE))
  set(ext, idx, "z", as.numeric(z))
  set(ext, idx, "bowley_grupo", b)
  if (isTRUE(attr(z, "mad_cero"))) mad_cero[[length(mad_cero) + 1]] <- data.table(cohorte = k[1], condicion = k[2], metrica = k[3])
  if (!is.na(b) && abs(b) > CORTE_BOWLEY) {
    set(ext, idx, "usa_mad_doble", TRUE)
    set(ext, idx, "z_doble", as.numeric(z_robusto_doble(v)))
  }
}
ext[, lado := fifelse(is.na(z), NA_character_, fifelse(z > 0, "alto", fifelse(z < 0, "bajo", "en la mediana")))]
ext <- cbind(ext, marcar_extremos(ext$z))
dob <- marcar_extremos(ext$z_doble); setnames(dob, sub("extremo_", "extremo_doble_", names(dob)))
dob[ext$usa_mad_doble == FALSE, (names(dob)) := NA]
ext <- cbind(ext, dob)
guardar_tabla(ext[order(cohorte, metrica, condicion, archivo)], opc$salida, "4base_extremos_por_archivo.tsv")
mad_cero <- if (length(mad_cero)) rbindlist(mad_cero) else
  data.table(cohorte = character(0), condicion = character(0), metrica = character(0))
guardar_tabla(mad_cero, opc$salida, "4base_grupos_mad_cero.tsv")
grupos_doble <- unique(ext[usa_mad_doble == TRUE, .(cohorte, condicion, metrica, bowley_grupo)])
guardar_tabla(grupos_doble, opc$salida, "4base_grupos_mad_doble.tsv")

cols_ext <- paste0("extremo_", UMBRALES_EXTREMO)
cols_dob <- paste0("extremo_doble_", UMBRALES_EXTREMO)
calib <- rbindlist(lapply(seq_along(UMBRALES_EXTREMO), function(i) {
  ext[entra == "si", .(umbral = UMBRALES_EXTREMO[i],
                       extremos = sum(get(cols_ext[i]), na.rm = TRUE),
                       extremos_con_par = sum(get(cols_ext[i]) & pareado == "si", na.rm = TRUE),
                       usa_mad_doble = usa_mad_doble[1],
                       extremos_mad_doble = if (usa_mad_doble[1]) sum(get(cols_dob[i]), na.rm = TRUE) else NA_integer_),
      by = .(cohorte, metrica, clase, condicion)]
}))[order(cohorte, metrica, umbral, condicion)]
guardar_tabla(calib, opc$salida, "4base_calibracion.tsv")
alguna_destino <- rbindlist(lapply(seq_along(UMBRALES_EXTREMO), function(i) {
  ext[entra == "si" & metrica %in% DESTINO,
      .(extremo = any(get(cols_ext[i]), na.rm = TRUE)), by = .(cohorte, archivo, condicion, pareado)][
    , .(umbral = UMBRALES_EXTREMO[i], archivos = .N, extremos_en_alguna_destino = sum(extremo),
        con_par = sum(extremo & pareado == "si")), by = .(cohorte, condicion)]
}))[order(cohorte, umbral, condicion)]
guardar_tabla(alguna_destino, opc$salida, "4base_alguna_metrica_destino.tsv")
por_cohorte <- met[, .(archivos = .N, entran = sum(entra == "si"), no_entran = sum(entra != "si")), by = cohorte]
guardar_tabla(por_cohorte, opc$salida, "0_archivos_por_cohorte.tsv")

# ---------------------------------------------------------------- figuras ----
# Cada figura en PNG (para mirar) y PDF (vectorial, para la memoria): figuras/<código>_<cohorte>
for (p in unique(met$cohorte)) {
  d <- dentro[cohorte == p]
  guardar_figura(function() {
    op <- par(mfrow = c(3, 4), mar = c(3, 3, 2.5, 1)); on.exit(par(op))
    for (mt in METRICAS) {
      x <- d[metrica == mt]
      if (nrow(x) && any(!is.na(x$valor)))
        boxplot(valor ~ factor(condicion, levels = c("tumor", "normal")), data = x, main = mt,
                xlab = "", ylab = "", col = c("grey85", "white"))
      else plot.new()
    }
  }, opc$salida, paste0("2d_cajas_", p), ancho = 1800, alto = 1400)
  h <- heb[cohorte == p & entra == "si" & !is.na(frac_hebra2)]
  guardar_figura(function() {
    if (nrow(h)) {
      hist(h$frac_hebra2, breaks = seq(0, 1, by = 0.005), main = paste(p, "- fracción de hebra 2"),
           xlab = "hebra 2 / (hebra 1 + hebra 2)", ylab = "archivos")
      abline(v = c(0.1, 0.4, 0.6, 0.9), lty = 2)
    } else plot.new()
  }, opc$salida, paste0("3c_hebra_", p), ancho = 1400, alto = 900)
}

# ---------------------------------------------------------------- informe ----
# Cada tabla se muestra (redondeada a 4 cifras) y se cita el archivo de tablas/ con los valores completos.
L <- character(0); add <- function(...) L <<- c(L, ...)
red <- function(t) { t <- copy(t); for (cn in names(t)) if (is.numeric(t[[cn]]) && !is.integer(t[[cn]])) set(t, j = cn, value = signif(t[[cn]], 4)); t }
add("EXPLORACIÓN v0.2 · SCRIPT 2 · MÉTRICAS (preguntas 2 y 3; base de la pregunta 4)",
    paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "Este informe describe; no excluye ningún archivo.",
    "Vara de los extremos: mediana y MAD por cohorte y condición, solo con los archivos que entran (tumor primario y normal sólido).",
    "Los archivos que no entran figuran en las tablas con sus valores y sin z.",
    "Tablas en tablas/ (valores completos; el informe muestra 4 cifras); figuras en figuras/ (PNG y PDF).", "")
add("Archivos por cohorte [tablas/0_archivos_por_cohorte.tsv]:", tabla_txt(por_cohorte), "")
add("PREGUNTA 2. ¿Qué valor tiene cada métrica técnica en cada archivo?", "",
    "2a. Por cohorte, métrica y condición (solo los que entran); bowley = asimetría (|B| > 0,2: muy asimétrica)",
    "    [tablas/2a_resumen_por_condicion.tsv]:",
    tabla_txt(red(resumen2a)), "",
    "2a. Tumor contra normal: A = probabilidad de que un tumor al azar tenga más valor que un normal al azar (0,5 = sin diferencia);",
    "    mediana de Δ = tumor - normal dentro de los pares, solo con pacientes de un archivo por condición.",
    sprintf("    Ordenado por distancia a 0,5. Efecto: |A - 0,5| >= %s pequeño, >= %s mediano, >= %s grande (Vargha y Delaney 2000, por verificar). q = BH por cohorte.",
            CORTES_A[["pequeno"]], CORTES_A[["mediano"]], CORTES_A[["grande"]]),
    "    [tablas/2a_tumor_contra_normal.tsv]",
    tabla_txt(red(tn)), "",
    "2b. Tabla por archivo: tablas/2b_metricas_por_archivo.tsv", "",
    "2c. Control: los 5 % de destino de las lecturas suman 100 (por construcción; fallan solo los archivos con valores faltantes o negativos)",
    "    [tablas/2c_control_suma_100.tsv: los archivos en los que NO se cumple]:")
if (nrow(control2c)) add(tabla_txt(red(control2c)), "") else add("  Se cumple en todos los archivos.", "")
add("2d. Figuras: figuras/2d_cajas_<cohorte>.png y .pdf", "")
add("PREGUNTA 3. ¿Qué clase de hebra tiene cada archivo y cuál es la mayoritaria de la cohorte?", "",
    "3a. Archivos que entran, por clase (sin hebra 0,4–0,6; con hebra > 0,9 o < 0,1; sin clasificar el resto)",
    "    [tablas/3a_clases_de_hebra.tsv]:",
    tabla_txt(por_clase), "", "Clase mayoritaria [tablas/3a_clase_mayoritaria.tsv]:", tabla_txt(mayor), "",
    "Archivos que entran y NO coinciden con la clase mayoritaria (saldrían por la regla de la hebra, que está a confirmar)",
    "    [tablas/3a_saldrian_por_hebra.tsv]:")
if (nrow(saldrian)) add(tabla_txt(saldrian), "") else add("  Ninguno.", "")
add("3b. Tabla por archivo: tablas/3b_hebra_por_archivo.tsv. 3c. Figuras: figuras/3c_hebra_<cohorte>.png y .pdf", "")
add("BASE DE LA PREGUNTA 4. Archivos extremos por métrica y umbral (z robusto; 4a–4c en el script 5)", "",
    "Grupos con MAD = 0 o sin datos (no hay z) [tablas/4base_grupos_mad_cero.tsv]:")
if (nrow(mad_cero)) add(tabla_txt(mad_cero), "") else add("  Ninguno.", "")
add("Grupos muy asimétricos (|Bowley| > 0,2): se muestran también los extremos con MAD doble [tablas/4base_grupos_mad_doble.tsv]:",
    tabla_txt(red(grupos_doble)), "",
    "Extremos por cohorte, métrica, condición y umbral (con_par = de pacientes con par; decisión 2 del 15/11)",
    "    [tablas/4base_calibracion.tsv]:",
    tabla_txt(calib), "",
    "Archivos extremos en al menos una métrica de destino (sin la fracción de hebra), por umbral y condición",
    "    [tablas/4base_alguna_metrica_destino.tsv]:",
    tabla_txt(alguna_destino), "",
    "Tabla por archivo y métrica: tablas/4base_extremos_por_archivo.tsv. Umbrales: 2,5 (Leys et al. 2013), 3,5 (Iglewicz y Hoaglin 1993), 5 (propio).", "")
writeLines(L, file.path(opc$salida, "metricas.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_metricas.txt"))
cat("Listo. Informe en", file.path(opc$salida, "metricas.txt"), "\n")

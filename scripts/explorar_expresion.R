# =============================================================================
# explorar_expresion.R  (exploración v0.2, script 3)
# Expresión de cada cohorte, sin excluir nada (documentacion/diseno_analisis.md §1:
# "Tabla única de las 13 preguntas", "Definición de 'atípico en la expresión'" y la
# comparación punto por punto aprobada el 2026-11-24, N1–N5).
#
#   VST   DESeq2::vst(blind = TRUE) por cohorte, diseño ~ 1 (sin la condición), con todos
#         los genes y SOLO los archivos que entran (tumor primario y normal sólido).
#   Filtro de baja expresión (N1): para el atípico y la PCA se conservan los genes con
#         CPM >= 1 en al menos el 10 % de los archivos que entran de la cohorte (tumores y
#         normales juntos; no usa la etiqueta). Los genes del sexo usan la VST sin filtrar.
#   Atípico en la expresión (base de la pregunta 4; 16/11 y 24/11): dentro de cada cohorte y
#         condición, perfil mediano gen por gen; d = correlación de SPEARMAN de cada archivo
#         con ese perfil; z robusto de d (solo el lado bajo) con 2,5 / 3,5 / 5; al lado, la
#         regla de GTEx (d < Q1 - 1,5 x IQR) y lo mismo con PEARSON (solo descriptivo), con la
#         coincidencia entre las dos listas. Grupos con menos de 3 archivos o MAD = 0: sin z.
#     4atipico_por_archivo.tsv, 4atipico_resumen.tsv, 4atipico_grupos_sin_z.tsv y (24/11, opción A
#     aprobada) 4atipico_por_sexo.tsv: atípicos por cohorte, condición, sexo registrado y umbral. Motivo:
#     en un grupo con mayoría de un sexo, los genes del sexo pueden correr la correlación del otro sexo;
#     si en los datos reales los atípicos se concentran en un sexo, se ve aquí y se decide con esa evidencia.
#   Pregunta 11. ¿El sexo que indica la expresión coincide con el registrado?
#     XIST contra el promedio de RPS4Y1, DDX3Y, KDM5D, UTY y EIF1AY (VST).
#     11a figura por cohorte (color = sexo registrado; forma = tumor/normal);
#     11b_sexo_por_archivo.tsv; 11c_sexo_resumen.tsv, 11c_discordancias.tsv,
#     11c_percentiles.tsv (las dos nubes por sexo registrado y condición).
#     Cortes (24/11, opción A; reemplaza a N4, que pedía pasarlos a mano después de ver 11a):
#       0_huecos_sexo.tsv: en cada cohorte y eje (XIST, promedio Y), el hueco más ancho entre
#       valores consecutivos ordenados, entre los NORMALES (base del corte) y entre todos los
#       archivos (solo para comparar): límites, ancho, punto medio, archivos que lo bordean y
#       cuántos archivos quedan a cada lado. El sexo registrado NO participa en el cálculo: solo
#       se cuenta a cada lado, como control ("separa_sexos" = hay normales de los dos sexos
#       registrados y la mayoría de cada uno queda de su lado: mujeres arriba en XIST y abajo en
#       el Y; hombres al revés).
#       Corte automático = punto medio del hueco de los normales, si separa los sexos en los dos
#       ejes; si no, la cohorte queda "sin corte (pendiente)" y el informe pide revisar.
#       --corte-xist y --corte-y (manuales) reemplazan al automático; 0_cortes_sexo.tsv dice el
#       origen y si el corte cae dentro del hueco de los normales (control de tipeo).
#     Clasificación: mujer = XIST > corte_xist y Y < corte_y; hombre = XIST <= corte_xist y
#     Y >= corte_y; si no, "ambiguo" (los dos altos o los dos bajos; en tumores puede ser
#     pérdida del Y o de XIST). "ambiguo" no cuenta como discordancia.
#   Pregunta 12. ¿El tumor y el normal de cada par muestran el mismo sexo?
#     12a_sexo_por_par.tsv: una fila por cada combinación tumor–normal de cada paciente con
#     par (N3). Patrón (reglas escritas, en este orden):
#       sin corte (pendiente)  si la cohorte no tiene corte;
#       sospecha de intercambio (tumor y normal de personas distintas)  si tumor y normal
#                                tienen sexos definidos y distintos entre sí (el par está roto);
#       tumor y normal coinciden entre sí, no con el registro  (25/11) mismo sexo definido en
#                                los dos, distinto del registrado: el par parece de una misma
#                                persona; lo dudoso es la ficha clínica (o el paciente entero);
#       no coincide con el registro; el otro archivo es ambiguo  (25/11) uno contradice el
#                                registro y el otro es ambiguo: no se sabe si el par está entero;
#       compatible con pérdida del Y en el tumor  normal hombre (y registrado hombre o sin
#                                dato) y tumor con XIST <= corte y Y < corte;
#       concordante            tumor y normal con el mismo sexo, igual al registrado (o sin dato);
#       ambiguo                el resto.
#     12b_pares_por_patron.tsv, 12b_pares_no_concordantes.tsv; 12c figura por cohorte (la de
#     11a con una línea entre el tumor y el normal de cada par).
#   Base de la pregunta 13 (las asociaciones las calcula el script 4): tres PCA por cohorte
#     (todos, tumores, normales) con los genes filtrados, centrados y sin escalar (N2), hasta
#     10 ejes: 13base_pca_varianza.tsv, 13base_pca_puntajes.tsv,
#     13base_pca_pesos_<cohorte>_<conjunto>.tsv.
#
# Salidas (estructura del 2026-11-20): <salida>/expresion.txt y sessionInfo_expresion.txt;
#   <salida>/tablas/ (toda tabla del informe); <salida>/figuras/ (PNG y PDF).
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/explorar_expresion.R --datos ../datos_gdc \
#           --inventario resultados/exploracion/inventario/tablas/1b_inventario_por_archivo.tsv \
#           --salida resultados/exploracion/expresion
#   cortes manuales (reemplazan al automático; uno para todas las cohortes o uno por cohorte):
#           --corte-xist TCGA-LUAD=6.5 CPTAC-3=6 --corte-y TCGA-LUAD=5 CPTAC-3=4.5
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto); --datos acepta varias carpetas.
# Entradas por cohorte: conteos_<p>.rds y diseno_<p>.tsv (scripts/descargar_gdc.R);
#   genes_gencode_v36.tsv; tablas/1b_inventario_por_archivo.tsv (scripts/explorar_inventario.R).
# Paquetes: data.table y DESeq2 (Bioconductor).
# Prueba: scripts/pruebas/probar_explorar_expresion.R
# =============================================================================

source(file.path("scripts", "funciones_comunes.R"))
if (!requireNamespace("DESeq2", quietly = TRUE))
  stop("Falta el paquete DESeq2 (Bioconductor): BiocManager::install(\"DESeq2\")", call. = FALSE)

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
            proyectos = leer_opcion("proyectos", c("TCGA-LUAD", "CPTAC-3"), multiple = TRUE),
            corte_xist = leer_opcion("corte-xist", multiple = TRUE),
            corte_y = leer_opcion("corte-y", multiple = TRUE))
for (o in c("datos", "inventario", "salida"))
  if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
if (xor(is.null(opc$corte_xist), is.null(opc$corte_y)))
  stop("Los cortes del sexo van juntos: --corte-xist y --corte-y", call. = FALSE)

# Cortes: "6.5" (todas las cohortes) o "TCGA-LUAD=6.5 CPTAC-3=6" (uno por cohorte)
leer_cortes <- function(v, nombre) {
  if (is.null(v)) return(NULL)
  if (length(v) == 1 && !grepl("=", v)) {
    x <- suppressWarnings(as.numeric(v))
    if (is.na(x)) stop("--", nombre, ": valor no numérico: ", v, call. = FALSE)
    return(setNames(rep(x, length(opc$proyectos)), opc$proyectos))
  }
  par <- strsplit(v, "=", fixed = TRUE)
  if (any(lengths(par) != 2)) stop("--", nombre, ": use cohorte=valor (p. ej., TCGA-LUAD=6.5)", call. = FALSE)
  x <- suppressWarnings(as.numeric(vapply(par, `[`, "", 2)))
  names(x) <- vapply(par, `[`, "", 1)
  if (anyNA(x)) stop("--", nombre, ": valor no numérico", call. = FALSE)
  faltan <- setdiff(opc$proyectos, names(x))
  if (length(faltan)) stop("--", nombre, ": falta el corte de ", paste(faltan, collapse = ", "), call. = FALSE)
  x[opc$proyectos]
}
cx <- leer_cortes(opc$corte_xist, "corte-xist")
cy <- leer_cortes(opc$corte_y, "corte-y")
manual <- !is.null(cx)
preparar_salida(opc$salida)

GENES_Y <- c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY")
GEN_X <- "XIST"
CPM_MINIMO <- 1          # N1
FRACCION_MINIMA <- 0.10  # N1
EJES_PCA <- 10
SIN_CORTE <- "sin corte (pendiente)"

# --------------------------------------------------------------- lectura ----
inv <- leer_tabla_validada(opc$inventario, c("cohorte", "archivo", "paciente", "condicion", "entra",
                                             "pareado", "n_archivos_condicion"))
buscar <- function(nombre) {
  r <- file.path(opc$datos, nombre)
  r <- r[file.exists(r)]
  if (!length(r)) stop("No encuentro ", nombre, " en ", paste(opc$datos, collapse = ", "), call. = FALSE)
  r[1]
}
genes <- leer_tabla_validada(buscar("genes_gencode_v36.tsv"), c("gene_id", "gene_name", "gene_type"))

sexo_normalizado <- function(s) {
  s <- tolower(trimws(as.character(s)))
  fifelse(s %in% c("female", "mujer", "f"), "mujer", fifelse(s %in% c("male", "hombre", "m"), "hombre", "sin dato"))
}

leer_cohorte <- function(p) {
  obj <- readRDS(buscar(paste0("conteos_", p, ".rds")))
  X <- if (is.list(obj) && !is.null(obj$conteos)) obj$conteos else obj
  if (!is.matrix(X)) stop("conteos_", p, ".rds no contiene una matriz de conteos", call. = FALSE)
  dis <- leer_tabla_validada(buscar(paste0("diseno_", p, ".tsv")), c("file_id", "sexo"))
  inv_p <- inv[cohorte == p]
  a <- list(inventario = inv_p$archivo, matriz = colnames(X), diseno = dis$file_id)
  for (i in 2:3) if (!setequal(a[[1]], a[[i]]))
    stop(p, ": el inventario y ", names(a)[i], " no tienen los mismos archivos (p. ej., ",
         c(setdiff(a[[1]], a[[i]]), setdiff(a[[i]], a[[1]]))[1], ")", call. = FALSE)
  if (anyDuplicated(colnames(X))) stop(p, ": archivos repetidos en la matriz", call. = FALSE)
  if (anyNA(X)) stop(p, ": la matriz de conteos tiene valores faltantes", call. = FALSE)
  if (any(X < 0)) stop(p, ": la matriz de conteos tiene valores negativos", call. = FALSE)
  if (any(abs(X - round(X)) > 1e-8)) stop(p, ": la matriz tiene valores no enteros (DESeq2 necesita conteos)", call. = FALSE)
  entran <- inv_p[entra == "si"]
  X <- X[, entran$archivo, drop = FALSE]
  storage.mode(X) <- "integer"
  info <- merge(entran[, .(cohorte, archivo, paciente, condicion, pareado, n_archivos_condicion)],
                dis[, .(archivo = file_id, sexo_registrado = sexo_normalizado(sexo))], by = "archivo", sort = FALSE)
  info <- info[match(colnames(X), info$archivo)]
  list(X = X, info = info)
}

# ------------------------------------------------- VST, filtro, atípico ----
correlacion_con_perfil <- function(V, metodo) {
  perfil <- apply(V, 1, median)
  as.numeric(cor(V, perfil, method = metodo))
}
atipico_grupo <- function(V, info_g, p, cond) {
  base <- info_g[, .(cohorte, archivo, paciente, condicion, pareado, n_archivos_condicion, sexo_registrado)]
  if (ncol(V) < MIN_GRUPO) {
    sin <- data.table(cohorte = p, condicion = cond, archivos = ncol(V), motivo = paste("menos de", MIN_GRUPO, "archivos"))
    return(list(tabla = cbind(base, d_spearman = NA_real_, d_pearson = NA_real_), sin_z = sin))
  }
  t <- copy(base)
  sin_z <- NULL
  for (m in c("spearman", "pearson")) {
    d <- correlacion_con_perfil(V, m)
    z <- z_robusto(d)
    q <- quantile(d, c(0.25, 0.75), names = FALSE)
    t[, (paste0("d_", m)) := d]
    t[, (paste0("z_", m)) := as.numeric(z)]
    ext <- marcar_extremos(z, lado = "bajo")
    setnames(ext, sub("extremo_", paste0("atipico_", m, "_"), names(ext)))
    t <- cbind(t, ext)
    t[, (paste0("fuera_iqr_", m)) := d < q[1] - 1.5 * (q[2] - q[1])]
    if (isTRUE(attr(z, "mad_cero")))
      sin_z <- rbind(sin_z, data.table(cohorte = p, condicion = cond, archivos = ncol(V), motivo = paste("MAD = 0 con", m)))
  }
  list(tabla = t, sin_z = sin_z)
}

resultados <- list()
for (p in opc$proyectos) {
  co <- leer_cohorte(p)
  X <- co$X; info <- co$info
  if (ncol(X) < 2) stop(p, ": hacen falta al menos 2 archivos que entran", call. = FALSE)
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = X, colData = data.frame(archivo = colnames(X), row.names = colnames(X)),
                                        design = ~ 1)
  V <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))
  cpm <- t(t(X) / colSums(X)) * 1e6
  minimo <- ceiling(FRACCION_MINIMA * ncol(X))
  filtro <- rowSums(cpm >= CPM_MINIMO) >= minimo
  Vf <- V[filtro, , drop = FALSE]
  # Atípico, por condición
  at <- list(); sin_z <- list()
  for (cond in c("tumor", "normal")) {
    idx <- which(info$condicion == cond)
    if (!length(idx)) next
    r <- atipico_grupo(Vf[, idx, drop = FALSE], info[idx], p, cond)
    at[[cond]] <- r$tabla; sin_z[[cond]] <- r$sin_z
  }
  # Sexo: VST sin filtrar
  ga <- genes[match(rownames(V), genes$gene_id)]
  fila_de <- function(nombre) {
    i <- which(ga$gene_name == nombre)
    if (length(i) != 1) stop(p, ": el gen ", nombre, " aparece ", length(i), " veces en la matriz (se esperaba 1)", call. = FALSE)
    i
  }
  sx <- info[, .(cohorte, archivo, paciente, condicion, pareado, sexo_registrado)]
  sx[, XIST := V[fila_de(GEN_X), archivo]]
  sx[, promedio_Y := colMeans(V[vapply(GENES_Y, fila_de, 1L), archivo, drop = FALSE])]
  # PCA: todos, tumores, normales
  pca <- list()
  for (conj in c("todos", "tumores", "normales")) {
    idx <- switch(conj, todos = seq_len(ncol(Vf)), tumores = which(info$condicion == "tumor"),
                  normales = which(info$condicion == "normal"))
    if (length(idx) < 3) next
    pc <- prcomp(t(Vf[, idx, drop = FALSE]), center = TRUE, scale. = FALSE)
    k <- min(EJES_PCA, length(idx) - 1, ncol(pc$x))
    var_pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    pca[[conj]] <- list(
      varianza = data.table(cohorte = p, conjunto = conj, eje = paste0("PC", seq_len(k)),
                            pct_variacion = var_pct[seq_len(k)], pct_acumulado = cumsum(var_pct)[seq_len(k)]),
      puntajes = cbind(info[idx, .(cohorte, archivo, paciente, condicion)], conjunto = conj,
                       as.data.table(pc$x[, seq_len(k), drop = FALSE])),
      pesos = cbind(data.table(gene_id = rownames(pc$rotation),
                               gene_name = genes$gene_name[match(rownames(pc$rotation), genes$gene_id)]),
                    as.data.table(pc$rotation[, seq_len(k), drop = FALSE])))
  }
  resultados[[p]] <- list(
    genes = data.table(cohorte = p, archivos_que_entran = ncol(X),
                       tumores = sum(info$condicion == "tumor"), normales = sum(info$condicion == "normal"),
                       genes_matriz = nrow(X), genes_filtro = sum(filtro), minimo_archivos_cpm = minimo),
    atipico = rbindlist(at, use.names = TRUE, fill = TRUE),
    sin_z = rbindlist(sin_z, use.names = TRUE), sexo = sx, pca = pca)
}

# ---------------------------------------------------------------- tablas ----
genes_tab <- rbindlist(lapply(resultados, `[[`, "genes"))
guardar_tabla(genes_tab, opc$salida, "0_archivos_y_genes.tsv")

atip <- rbindlist(lapply(resultados, `[[`, "atipico"), use.names = TRUE, fill = TRUE)
guardar_tabla(atip, opc$salida, "4atipico_por_archivo.tsv")
sin_z <- rbindlist(lapply(resultados, `[[`, "sin_z"), use.names = TRUE)
if (!nrow(sin_z)) sin_z <- data.table(cohorte = character(0), condicion = character(0), archivos = integer(0), motivo = character(0))
guardar_tabla(sin_z, opc$salida, "4atipico_grupos_sin_z.tsv")
columna <- function(n) if (n %in% names(atip)) atip[[n]] else rep(NA, nrow(atip))
res_at <- rbindlist(lapply(UMBRALES_EXTREMO, function(u) {
  d <- data.table(cohorte = atip$cohorte, condicion = atip$condicion,
                  s = columna(paste0("atipico_spearman_", u)), pe = columna(paste0("atipico_pearson_", u)),
                  fs = columna("fuera_iqr_spearman"), fp = columna("fuera_iqr_pearson"))
  d[, .(umbral = u, archivos = .N, atipicos_spearman = sum(s, na.rm = TRUE), atipicos_pearson = sum(pe, na.rm = TRUE),
        en_ambas = sum(s & pe, na.rm = TRUE), solo_spearman = sum(s & !pe, na.rm = TRUE),
        solo_pearson = sum(!s & pe, na.rm = TRUE),
        fuera_iqr_spearman = sum(fs, na.rm = TRUE), fuera_iqr_pearson = sum(fp, na.rm = TRUE)),
    by = .(cohorte, condicion)]
}), use.names = TRUE)[order(cohorte, condicion, umbral)]
guardar_tabla(res_at, opc$salida, "4atipico_resumen.tsv")
at_sexo <- rbindlist(lapply(UMBRALES_EXTREMO, function(u) {
  d <- data.table(cohorte = atip$cohorte, condicion = atip$condicion, sexo_registrado = atip$sexo_registrado,
                  s = columna(paste0("atipico_spearman_", u)), pe = columna(paste0("atipico_pearson_", u)))
  d[, .(umbral = u, archivos = .N, atipicos_spearman = sum(s, na.rm = TRUE), atipicos_pearson = sum(pe, na.rm = TRUE)),
    by = .(cohorte, condicion, sexo_registrado)]
}), use.names = TRUE)[order(cohorte, condicion, umbral, sexo_registrado)]
at_sexo[, pct_atipicos_spearman := round(100 * atipicos_spearman / archivos, 1)]
guardar_tabla(at_sexo, opc$salida, "4atipico_por_sexo.tsv")

# Pregunta 11
sexo <- rbindlist(lapply(resultados, `[[`, "sexo"))

# Huecos y cortes (24/11, opción A). El sexo registrado no entra en el cálculo del hueco: solo se cuenta.
hueco_mayor <- function(d, e) {
  v <- d[[e]]; n <- length(v)
  if (n < 2) return(NULL)
  o <- order(v); v <- v[o]
  i <- which.max(diff(v))
  abajo <- d$sexo_registrado[o[seq_len(i)]]; arriba <- d$sexo_registrado[o[(i + 1):n]]
  data.table(eje = e, archivos = n, debajo = i, encima = n - i,
             limite_inferior = v[i], limite_superior = v[i + 1], ancho = v[i + 1] - v[i],
             punto_medio = (v[i] + v[i + 1]) / 2,
             archivo_inferior = d$archivo[o[i]], paciente_inferior = d$paciente[o[i]],
             archivo_superior = d$archivo[o[i + 1]], paciente_superior = d$paciente[o[i + 1]],
             mujeres_debajo = sum(abajo == "mujer"), hombres_debajo = sum(abajo == "hombre"),
             mujeres_encima = sum(arriba == "mujer"), hombres_encima = sum(arriba == "hombre"))
}
huecos <- rbindlist(lapply(opc$proyectos, function(coh) rbindlist(lapply(c("normales", "todos"), function(b) {
  d <- if (b == "normales") sexo[cohorte == coh & condicion == "normal"] else sexo[cohorte == coh]
  rbindlist(lapply(c("XIST", "promedio_Y"), function(e) {
    h <- hueco_mayor(d, e)
    if (is.null(h)) NULL else cbind(data.table(cohorte = coh, base = b), h)
  }))
}))))
if (nrow(huecos)) {
  # lado esperado: en XIST, mujeres arriba y hombres abajo; en el Y, al revés
  huecos[, frac_mujeres_en_su_lado := fifelse(eje == "XIST", mujeres_encima, mujeres_debajo) / (mujeres_debajo + mujeres_encima)]
  huecos[, frac_hombres_en_su_lado := fifelse(eje == "XIST", hombres_debajo, hombres_encima) / (hombres_debajo + hombres_encima)]
  huecos[, separa_sexos := fifelse(mujeres_debajo + mujeres_encima > 0 & hombres_debajo + hombres_encima > 0 &
                                     frac_mujeres_en_su_lado > 0.5 & frac_hombres_en_su_lado > 0.5, "sí", "no", na = "no")]
}
guardar_tabla(huecos, opc$salida, "0_huecos_sexo.tsv")
hueco_normales <- function(coh, e) if (nrow(huecos)) huecos[cohorte == coh & base == "normales" & eje == e] else huecos
cortes_tab <- rbindlist(lapply(opc$proyectos, function(coh) {
  hx <- hueco_normales(coh, "XIST"); hy <- hueco_normales(coh, "promedio_Y")
  if (manual) {
    kx <- unname(cx[coh]); ky <- unname(cy[coh]); origen <- "manual (--corte-xist y --corte-y)"
  } else if (nrow(hx) == 1 && nrow(hy) == 1 && hx$separa_sexos == "sí" && hy$separa_sexos == "sí") {
    kx <- hx$punto_medio; ky <- hy$punto_medio; origen <- "automático (punto medio del hueco de los normales)"
  } else {
    kx <- NA_real_; ky <- NA_real_
    origen <- "sin corte: el hueco de los normales no separa los sexos registrados (revisar 0_huecos_sexo)"
  }
  dentro <- function(h, k) nrow(h) == 1 && !is.na(k) && k > h$limite_inferior && k < h$limite_superior
  data.table(cohorte = coh, corte_xist = kx, corte_y = ky, origen = origen,
             hueco_xist_normales = if (nrow(hx) == 1) sprintf("%.4g a %.4g", hx$limite_inferior, hx$limite_superior) else NA_character_,
             hueco_y_normales = if (nrow(hy) == 1) sprintf("%.4g a %.4g", hy$limite_inferior, hy$limite_superior) else NA_character_,
             dentro_hueco_normales = if (is.na(kx)) "no evaluable" else if (dentro(hx, kx) && dentro(hy, ky)) "sí" else "no")
}))
guardar_tabla(cortes_tab, opc$salida, "0_cortes_sexo.tsv")
cxv <- setNames(cortes_tab$corte_xist, cortes_tab$cohorte)
cyv <- setNames(cortes_tab$corte_y, cortes_tab$cohorte)
hay_alguno <- any(!is.na(cxv))

clasificar <- function(xist, y, c_x, c_y)
  fifelse(is.na(c_x) | is.na(c_y), SIN_CORTE,
          fifelse(xist > c_x & y < c_y, "mujer", fifelse(xist <= c_x & y >= c_y, "hombre", "ambiguo")))
sexo[, `:=`(corte_xist = unname(cxv[cohorte]), corte_y = unname(cyv[cohorte]))]
sexo[, sexo_por_expresion := clasificar(XIST, promedio_Y, corte_xist, corte_y)]
sexo[, coincide := fifelse(sexo_por_expresion %in% c("mujer", "hombre") & sexo_registrado %in% c("mujer", "hombre"),
                           fifelse(sexo_por_expresion == sexo_registrado, "sí", "no"), "no evaluable")]
guardar_tabla(sexo, opc$salida, "11b_sexo_por_archivo.tsv")
res11 <- sexo[, .(archivos = .N, coinciden = sum(coincide == "sí"), no_coinciden = sum(coincide == "no"),
                  ambiguos = sum(sexo_por_expresion == "ambiguo"), sin_sexo_registrado = sum(sexo_registrado == "sin dato"),
                  sin_corte = sum(sexo_por_expresion == SIN_CORTE)),
              by = .(cohorte, condicion)][order(cohorte, -condicion)]
guardar_tabla(res11, opc$salida, "11c_sexo_resumen.tsv")
disc11 <- sexo[coincide == "no", .(cohorte, condicion, paciente, archivo, sexo_registrado, sexo_por_expresion, XIST, promedio_Y)]
guardar_tabla(disc11, opc$salida, "11c_discordancias.tsv")
perc <- melt(sexo, id.vars = c("cohorte", "condicion", "sexo_registrado"), measure.vars = c("XIST", "promedio_Y"),
             variable.name = "medida", value.name = "valor", variable.factor = FALSE)[, {
  q <- quantile(valor, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE)
  .(archivos = .N, p05 = q[1], p25 = q[2], p50 = q[3], p75 = q[4], p95 = q[5], minimo = min(valor), maximo = max(valor))
}, by = .(cohorte, medida, sexo_registrado, condicion)][order(cohorte, medida, sexo_registrado, condicion)]
guardar_tabla(perc, opc$salida, "11c_percentiles.tsv")

# Pregunta 12: cada combinación tumor–normal de cada paciente con par (N3)
tu <- sexo[condicion == "tumor"]; no <- sexo[condicion == "normal"]
pares <- merge(tu[, .(cohorte, paciente, archivo_tumor = archivo, sexo_registrado, XIST_tumor = XIST,
                      Y_tumor = promedio_Y, sexo_tumor = sexo_por_expresion, corte_xist, corte_y)],
               no[, .(cohorte, paciente, archivo_normal = archivo, XIST_normal = XIST, Y_normal = promedio_Y,
                      sexo_normal = sexo_por_expresion)],
               by = c("cohorte", "paciente"), allow.cartesian = TRUE)
patron_par <- function(reg, st, sn, xt, yt, c_x, c_y) {
  if (st == SIN_CORTE) return(SIN_CORTE)
  definidos <- c(st, sn)[c(st, sn) %in% c("mujer", "hombre")]
  if (length(definidos) == 2 && st != sn) return("sospecha de intercambio (tumor y normal de personas distintas)")
  if (reg %in% c("mujer", "hombre") && length(definidos) == 2 && st != reg)        # aquí st == sn
    return("tumor y normal coinciden entre sí, no con el registro")
  if (reg %in% c("mujer", "hombre") && length(definidos) == 1 && definidos != reg)
    return("no coincide con el registro; el otro archivo es ambiguo")
  if (sn == "hombre" && reg %in% c("hombre", "sin dato") && xt <= c_x && yt < c_y)
    return("compatible con pérdida del Y en el tumor")
  if (length(definidos) == 2 && st == sn && (reg == "sin dato" || st == reg)) return("concordante")
  "ambiguo"
}
if (nrow(pares)) {
  pares[, patron := unname(mapply(patron_par, sexo_registrado, sexo_tumor, sexo_normal, XIST_tumor, Y_tumor, corte_xist, corte_y))]
} else pares[, patron := character(0)]
setcolorder(pares, c("cohorte", "paciente", "archivo_tumor", "archivo_normal", "sexo_registrado",
                     "XIST_normal", "Y_normal", "sexo_normal", "XIST_tumor", "Y_tumor", "sexo_tumor", "patron"))
guardar_tabla(pares, opc$salida, "12a_sexo_por_par.tsv")
res12 <- pares[, .(combinaciones = .N, pacientes = uniqueN(paciente)), by = .(cohorte, patron)][order(cohorte, patron)]
guardar_tabla(res12, opc$salida, "12b_pares_por_patron.tsv")
no_conc <- pares[!patron %in% c("concordante", SIN_CORTE)]
guardar_tabla(no_conc, opc$salida, "12b_pares_no_concordantes.tsv")

# Base de la pregunta 13
pca_var <- rbindlist(lapply(resultados, function(r) rbindlist(lapply(r$pca, `[[`, "varianza"))))
pca_punt <- rbindlist(lapply(resultados, function(r) rbindlist(lapply(r$pca, `[[`, "puntajes"), fill = TRUE)), fill = TRUE)
guardar_tabla(pca_var, opc$salida, "13base_pca_varianza.tsv")
guardar_tabla(pca_punt, opc$salida, "13base_pca_puntajes.tsv")
tablas_pesos <- character(0)
for (p in names(resultados)) for (conj in names(resultados[[p]]$pca))
  tablas_pesos <- c(tablas_pesos, guardar_tabla(resultados[[p]]$pca[[conj]]$pesos, opc$salida,
                                                paste0("13base_pca_pesos_", p, "_", conj, ".tsv")))

# ---------------------------------------------------------------- figuras ----
COLOR_SEXO <- c(mujer = "firebrick", hombre = "steelblue", "sin dato" = "grey50")
PCH_COND <- c(tumor = 17, normal = 1)
dibujar_sexo <- function(d, p, con_pares = FALSE) {
  plot(d$promedio_Y, d$XIST, type = "n", xlab = "promedio de RPS4Y1, DDX3Y, KDM5D, UTY y EIF1AY (VST)",
       ylab = "XIST (VST)", main = paste(p, if (con_pares) "- pares tumor-normal" else "- sexo por expresión"))
  if (con_pares) {
    pp <- pares[cohorte == p]
    segments(pp$Y_normal, pp$XIST_normal, pp$Y_tumor, pp$XIST_tumor, col = "grey60")
  }
  points(d$promedio_Y, d$XIST, col = COLOR_SEXO[d$sexo_registrado], pch = PCH_COND[d$condicion])
  if (!is.na(cxv[p])) abline(v = cyv[p], h = cxv[p], lty = 2)
  legend("topright", bty = "n", cex = 0.85,
         legend = c("mujer (registrado)", "hombre (registrado)", "sin dato", "tumor", "normal"),
         col = c(COLOR_SEXO, "black", "black"), pch = c(16, 16, 16, 17, 1))
}
for (p in names(resultados)) {
  d <- sexo[cohorte == p]
  guardar_figura(function() dibujar_sexo(d, p), opc$salida, paste0("11a_sexo_", p), ancho = 1400, alto = 1200)
  guardar_figura(function() dibujar_sexo(d[paciente %in% pares[cohorte == p, paciente]], p, TRUE),
                 opc$salida, paste0("12c_pares_", p), ancho = 1400, alto = 1200)
}

# ---------------------------------------------------------------- informe ----
L <- character(0); add <- function(...) L <<- c(L, ...)
red <- function(t) { t <- copy(t); for (cn in names(t)) if (is.numeric(t[[cn]]) && !is.integer(t[[cn]])) set(t, j = cn, value = signif(t[[cn]], 4)); t }
add("EXPLORACIÓN v0.2 · SCRIPT 3 · EXPRESIÓN (atípico en la expresión, preguntas 11 y 12, base de la 13)",
    paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "Este informe describe; no excluye ningún archivo. Solo archivos que entran (tumor primario y normal sólido).",
    "VST: DESeq2::vst(blind = TRUE) por cohorte, diseño ~ 1 (sin la condición), con todos los genes.",
    sprintf("Filtro (atípico y PCA): CPM >= %s en al menos el %s %% de los archivos que entran de la cohorte.",
            CPM_MINIMO, 100 * FRACCION_MINIMA),
    "Tablas en tablas/ (valores completos; el informe muestra 4 cifras); figuras en figuras/ (PNG y PDF).", "",
    "Archivos y genes por cohorte [tablas/0_archivos_y_genes.tsv]:", tabla_txt(genes_tab), "")
add("ATÍPICO EN LA EXPRESIÓN (base de la pregunta 4; decidido el 16/11 y el 24/11)", "",
    "d = correlación de cada archivo con el perfil mediano de su cohorte y condición (Spearman principal; Pearson al lado).",
    "Atípico = z robusto de d menor que -umbral (solo el lado bajo). Regla de GTEx al lado: d < Q1 - 1,5 x IQR.",
    "Resumen por cohorte, condición y umbral, con la coincidencia entre Spearman y Pearson [tablas/4atipico_resumen.tsv]:",
    tabla_txt(res_at), "",
    "Grupos sin z (menos de 3 archivos o MAD = 0) [tablas/4atipico_grupos_sin_z.tsv]:")
if (nrow(sin_z)) add(tabla_txt(sin_z), "") else add("  Ninguno.", "")
add("Atípicos por sexo registrado (control del 24/11: los genes del sexo pueden correr la correlación del sexo minoritario",
    "del grupo; si los atípicos se concentran en un sexo, revisarlo antes de usar el atípico) [tablas/4atipico_por_sexo.tsv]:",
    tabla_txt(at_sexo), "",
    "Tabla por archivo: tablas/4atipico_por_archivo.tsv", "")
add("PREGUNTA 11. ¿El sexo que indica la expresión coincide con el registrado?", "",
    "XIST contra el promedio de RPS4Y1, DDX3Y, KDM5D, UTY y EIF1AY (VST, sin filtro).",
    "Hueco más ancho de cada eje entre valores ordenados: entre los normales (el corte automático es su punto medio) y",
    "entre todos los archivos (solo para comparar). El sexo registrado no participa en el cálculo: se cuenta a cada lado;",
    "separa_sexos = hay normales de los dos sexos registrados y la mayoría de cada uno queda de su lado [tablas/0_huecos_sexo.tsv]:",
    tabla_txt(red(huecos)), "",
    "Cortes (origen y control de que caigan dentro del hueco de los normales) [tablas/0_cortes_sexo.tsv]:",
    tabla_txt(red(cortes_tab)), "")
sin_corte_coh <- cortes_tab[is.na(corte_xist), cohorte]
if (length(sin_corte_coh))
  add(paste0("AVISO: sin corte en ", paste(sin_corte_coh, collapse = ", "), ": el hueco de los normales no separa los sexos",
             " registrados. Revisar 0_huecos_sexo y la figura 11a; si corresponde, pasar cortes con --corte-xist y --corte-y."), "")
fuera <- cortes_tab[dentro_hueco_normales == "no", cohorte]
if (length(fuera))
  add(paste0("AVISO: el corte de ", paste(fuera, collapse = ", "), " no cae dentro del hueco de los normales: revisar el valor",
             " (¿error de tipeo?) antes de usar la clasificación."), "")
add("Percentiles de XIST y del promedio Y por cohorte, sexo registrado y condición [tablas/11c_percentiles.tsv]:",
    tabla_txt(red(perc)), "",
    "11c. Por cohorte y condición (ambiguo no cuenta como discordancia; en tumores leer con cuidado:",
    "     pérdida del Y o de XIST) [tablas/11c_sexo_resumen.tsv]:", tabla_txt(res11), "",
    "Archivos cuyo sexo por expresión no coincide con el registrado [tablas/11c_discordancias.tsv]:")
if (nrow(disc11)) add(tabla_txt(red(disc11)), "") else add(if (hay_alguno) "  Ninguno." else "  (sin cortes: no evaluado)", "")
add("11b. Tabla por archivo: tablas/11b_sexo_por_archivo.tsv. 11a. Figuras: figuras/11a_sexo_<cohorte>.png y .pdf", "")
add("PREGUNTA 12. ¿El tumor y el normal de cada par muestran el mismo sexo?", "",
    "Una fila por cada combinación tumor-normal de cada paciente con par. No detecta un intercambio entre dos personas",
    "del mismo sexo ni un tumor y un normal cruzados del mismo paciente.",
    "12b. Combinaciones y pacientes por patrón [tablas/12b_pares_por_patron.tsv]:", tabla_txt(res12), "",
    "Combinaciones no concordantes [tablas/12b_pares_no_concordantes.tsv]:")
if (nrow(no_conc)) add(tabla_txt(red(no_conc)), "") else add(if (hay_alguno) "  Ninguna." else "  (sin cortes: no evaluado)", "")
add("12a. Tabla por par: tablas/12a_sexo_por_par.tsv. 12c. Figuras: figuras/12c_pares_<cohorte>.png y .pdf", "")
add("BASE DE LA PREGUNTA 13. PCA por cohorte (todos, tumores, normales), genes filtrados, centrados, sin escalar", "",
    "% de variación de cada eje [tablas/13base_pca_varianza.tsv]:", tabla_txt(red(pca_var)), "",
    "Puntajes de cada archivo: tablas/13base_pca_puntajes.tsv",
    "Pesos de cada gen (una tabla por cohorte y conjunto):", paste0("  ", tablas_pesos), "")
writeLines(L, file.path(opc$salida, "expresion.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_expresion.txt"))
cat("Listo. Informe en", file.path(opc$salida, "expresion.txt"), "\n")

# =============================================================================
# describir_predicciones.R  (2026-12-13, 22:40; decisión del usuario "b" de las 22:19)
# Describe, por script, las predicciones de una rotación en su cohorte de prueba (R7_predicciones.tsv de
# seleccionar_panel.R --rotacion). Origen: en la rotación principal (TCGA + CPTAC -> Seo) el AUC es alto (0,98) y la
# sensibilidad con el umbral del entrenamiento es baja (0,77); se quiere ver dónde caen los errores y cómo se reparten
# las probabilidades, sin cambiar nada del análisis. Es descriptivo: no elige umbrales ni excluye muestras.
# Para cada versión del panel x clasificador:
#   P1  por condición: muestras, aciertos, errores (tumor -> falso negativo; normal -> falso positivo), cuantiles de la
#       probabilidad, umbral; y dos cifras de calibración: tumores con probabilidad por debajo del umbral pero por
#       encima del normal más alto ("bien ordenados, mal calibrados") y normales por encima del tumor más bajo.
#   P2  errores por categoría de cada variable de la muestra (serie, estadio, sexo, tabaquismo y, si se puede armonizar
#       con armonizar_clinica de funciones_seleccion.R, estadio y tabaquismo armonizados), por condición; Fisher exacto
#       (errores contra categoría, faltantes fuera) como descripción, sin corrección por comparaciones múltiples.
#   P3  tabla por muestra (R7 + variables), ordenada por probabilidad.
#   figura P4: probabilidad por condición (puntos), con el umbral (línea) y los errores resaltados; una por versión x
#       clasificador.
# Entradas: --predicciones <R7_predicciones.tsv>; --diseno <carpetas con diseno_<cohorte>.tsv> (se une por archivo = file_id).
# Salidas (--salida): tablas/P1_resumen.tsv, tablas/P2_errores_por_variable.tsv, tablas/P3_por_muestra.tsv,
#   figuras/P4_probabilidades_<version>_<clasificador>.png y .pdf, predicciones.txt, sessionInfo_predicciones.txt.
# Detalles de implementación de Claude (sin aprobar): cuantiles con quantile(type = 7); variables con un solo valor no
#   observado se omiten de Fisher; un valor vacío cuenta como "(vacío)" en P2 y queda fuera de Fisher.
# Uso (desde TFM_LUAD):
#   Rscript scripts/describir_predicciones.R --predicciones resultados/seleccion/rotacion_Seo/R7_predicciones.tsv \
#     --diseno ../datos_gdc ../datos_seo/unidos --salida resultados/seleccion/rotacion_Seo/predicciones
# Prueba: scripts/pruebas/probar_describir_predicciones.R
# =============================================================================
source(file.path("scripts", "funciones_comunes.R"))
source(file.path("scripts", "funciones_seleccion.R"))
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, defecto = NULL, multiple = FALSE) {
  i <- which(args == paste0("--", nombre)); if (!length(i)) return(defecto)
  fin <- i + 1; while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]; if (multiple) v else v[1]
}
opc <- list(predicciones = leer_opcion("predicciones"), diseno = leer_opcion("diseno", multiple = TRUE), salida = leer_opcion("salida"))
for (o in names(opc)) if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
preparar_salida(opc$salida, figuras = TRUE)

R7 <- leer_tabla_validada(opc$predicciones, c("version", "clasificador", "cohorte", "paciente", "archivo", "condicion", "probabilidad", "umbral", "clase_predicha"),
                          numericas = c("probabilidad", "umbral"))
coh <- unique(R7$cohorte)
if (length(coh) != 1) stop("R7 tiene más de una cohorte: ", paste(coh, collapse = ", "), call. = FALSE)
if (!all(R7$condicion %in% c("tumor", "normal"))) stop("condicion tiene valores distintos de tumor y normal", call. = FALSE)
R7[, error := clase_predicha != condicion]

# ---- variables de la muestra (diseno_<cohorte>.tsv)
f_dis <- file.path(opc$diseno, paste0("diseno_", coh, ".tsv")); f_dis <- f_dis[file.exists(f_dis)]
if (!length(f_dis)) stop("No encuentro diseno_", coh, ".tsv en ", paste(opc$diseno, collapse = ", "), call. = FALSE)
DIS <- fread(f_dis[1], colClasses = "character", na.strings = c("", "NA"))
if (!"file_id" %in% names(DIS)) stop(f_dis[1], " no tiene la columna file_id", call. = FALSE)
if ("edad_diagnostico" %in% names(DIS) && !"edad" %in% names(DIS)) setnames(DIS, "edad_diagnostico", "edad")
VARS <- intersect(c("serie", "estadio", "sexo", "tabaquismo"), names(DIS))
X <- DIS[match(unique(R7$archivo), file_id), c("file_id", VARS, if ("edad" %in% names(DIS)) "edad"), with = FALSE]
sin_diseno <- sum(is.na(X$file_id))
if (sin_diseno) stop(sin_diseno, " archivos de R7 no están en ", f_dis[1], call. = FALSE)
armonizado <- all(c("sexo", "tabaquismo", "estadio", "edad") %in% names(X))
if (armonizado) {
  A <- armonizar_clinica(X[, .(sexo, edad, tabaquismo, estadio)])
  X[, estadio_armonizado := A$estadio][, tabaquismo_armonizado := A$tabaquismo]
  VARS <- c(VARS, "estadio_armonizado", "tabaquismo_armonizado")
}
setnames(X, "file_id", "archivo")
D <- merge(R7, X[, c("archivo", VARS), with = FALSE], by = "archivo", all.x = TRUE, sort = FALSE)

# ---- P1: resumen por versión x clasificador x condición
P1 <- D[, {
  maxN <- max(probabilidad[condicion == "normal"]); minT <- min(probabilidad[condicion == "tumor"])
  .SD[, {
    q <- quantile(probabilidad, c(0, 0.25, 0.5, 0.75, 1), type = 7, names = FALSE)
    list(muestras = .N, aciertos = sum(!error), errores = sum(error), frac_errores = round(mean(error), 4),
         umbral = umbral[1], prob_min = q[1], prob_p25 = q[2], prob_mediana = q[3], prob_p75 = q[4], prob_max = q[5],
         bajo_umbral_sobre_max_normal = if (condicion[1] == "tumor") sum(probabilidad < umbral & probabilidad > maxN) else NA_integer_,
         sobre_umbral_bajo_min_tumor = if (condicion[1] == "normal") sum(probabilidad >= umbral & probabilidad < minT) else NA_integer_,
         max_normal = maxN, min_tumor = minT)
  }, by = condicion]
}, by = .(version, clasificador)]
setorder(P1, version, clasificador, -condicion)
guardar_tabla(P1, opc$salida, "P1_resumen.tsv")

# ---- P2: errores por categoría de cada variable, por condición; Fisher
P2 <- rbindlist(lapply(VARS, function(v) {
  D[, {
    val <- get(v); val_txt <- ifelse(is.na(val), "(vacío)", val)
    t <- data.table(valor = val_txt, error = error)[, .(muestras = .N, errores = sum(error)), by = valor][order(valor)]
    ok <- !is.na(val); p <- NA_real_
    if (length(unique(val[ok])) >= 2 && any(error[ok]) && !all(error[ok]))
      p <- fisher.test(table(factor(val[ok]), error[ok]), workspace = 2e6)$p.value
    t[, `:=`(variable = v, frac_errores = round(errores / muestras, 4), fisher_p = p)]
  }, by = .(version, clasificador, condicion)]
}))
setcolorder(P2, c("version", "clasificador", "condicion", "variable", "valor", "muestras", "errores", "frac_errores", "fisher_p"))
setorder(P2, version, clasificador, -condicion, variable, valor)
guardar_tabla(P2, opc$salida, "P2_errores_por_variable.tsv")

# ---- P3: por muestra
P3 <- D[order(version, clasificador, -condicion, probabilidad)]
guardar_tabla(P3, opc$salida, "P3_por_muestra.tsv")

# ---- P4: figuras
figs <- character(0)
for (k in unique(D[, paste(version, clasificador, sep = "_")])) {
  d <- D[paste(version, clasificador, sep = "_") == k]
  figs <- c(figs, guardar_figura(function() {
    x <- ifelse(d$condicion == "normal", 1, 2) + (rank(d$probabilidad, ties.method = "first") / nrow(d) - 0.5) * 0.5
    plot(x, d$probabilidad, xlim = c(0.5, 2.5), ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "Probabilidad de tumor",
         pch = ifelse(d$error, 19, 1), col = ifelse(d$error, "firebrick", "grey30"),
         main = sprintf("%s, %s: probabilidades en %s (llenos = errores)", d$version[1], d$clasificador[1], coh))
    axis(1, at = 1:2, labels = c(sprintf("normal (%d)", sum(d$condicion == "normal")), sprintf("tumor (%d)", sum(d$condicion == "tumor"))))
    abline(h = d$umbral[1], lty = 2, col = "steelblue")
    text(2.45, d$umbral[1], sprintf("umbral %.3f", d$umbral[1]), pos = 3, cex = 0.8, col = "steelblue")
  }, opc$salida, paste0("P4_probabilidades_", k)))
}

# ---- informe
lin <- c(sprintf("Predicciones de la rotación en la cohorte de prueba (%s), %s", coh, format(Sys.time(), "%Y-%m-%d %H:%M")),
         sprintf("Entrada: %s; variables de %s (%s%s).", opc$predicciones, f_dis[1], paste(VARS, collapse = ", "),
                 if (armonizado) "; estadio y tabaquismo armonizados con la correspondencia del 10/12" else ""),
         "Descriptivo: no elige umbrales ni excluye muestras. Error en un tumor = falso negativo; en un normal = falso positivo.", "",
         "P1. Resumen por versión, clasificador y condición [tablas/P1_resumen.tsv]:",
         "    bajo_umbral_sobre_max_normal = tumores por debajo del umbral pero por encima del normal más alto",
         "    (bien ordenados respecto de todos los normales, mal ubicados respecto del umbral del entrenamiento).",
         tabla_txt(P1), "",
         "P2. Errores por categoría de cada variable (Fisher exacto errores x categoría, sin vacíos, descriptivo) [tablas/P2_errores_por_variable.tsv]:",
         tabla_txt(P2), "",
         sprintf("P3. Tabla por muestra, ordenada por probabilidad: tablas/P3_por_muestra.tsv (%d filas).", nrow(P3)),
         sprintf("P4. Figuras: %s", paste(unique(sub("\\.(png|pdf)$", "", figs)), collapse = ", ")))
writeLines(lin, file.path(opc$salida, "predicciones.txt"), useBytes = FALSE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_predicciones.txt"))
cat("Listo. Informe en", file.path(opc$salida, "predicciones.txt"), "\n")

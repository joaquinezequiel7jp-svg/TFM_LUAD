# =============================================================================
# escala_panel.R  (2026-12-13, 23:55; decisión del usuario "b)" de las 23:36 y diseño aprobado a las 23:41)
# Comprueba por script la hipótesis de la escala: en la rotación principal (TCGA + CPTAC -> Seo) el panel ordena bien
# (AUC 0,98) pero la sensibilidad con el umbral del entrenamiento es baja (0,77). Hipótesis: después del centrado por
# cohorte (que saca las diferencias de nivel), la distancia tumor-normal de los genes del panel es más chica en la
# cohorte de prueba, y el puntaje del modelo queda comprimido hacia el medio.
# Rehace, para las tres cohortes de una rotación, la MISMA preparación que rotacion.R: pares de --pares, genes comunes,
# filtro de baja expresión con los pares de cada cohorte, VST blind = TRUE (entrenamiento: sus genes filtrados; prueba:
# sus genes filtrados más los del panel) y centrado con el promedio de cada cohorte. Usa los modelos ridge guardados en
# rotacion_<prueba>.rds (no reajusta nada).
#   C0  control de la reconstrucción: probabilidades de ridge recalculadas en la cohorte de prueba contra
#       R7_predicciones.tsv (si se da --predicciones): diferencia máxima; IGUALES si es < 1e-6.
#   E1  por gen del panel y cohorte: VST centrada media de tumores y de normales; d = diferencia pareada media
#       (tumor - normal del mismo paciente) y su desvío; d relativa = d / promedio de d en las dos cohortes de
#       entrenamiento; coeficiente del gen en el ridge.
#   E2  puntaje lineal del ridge (antes de la logística; type = "link") por cohorte y condición: cuantiles; separación
#       = diferencia pareada media del puntaje; en entrenamiento el puntaje es dentro de muestra (más extremo).
#   E3  E1 (d por gen) y E2 (separación del puntaje) por tabaquismo y sexo armonizados (armonizar_clinica, 10/12),
#       por cohorte, con la clínica del archivo tumor (como rotacion.R).
#   E4  figura: d de cada gen del panel por cohorte; puntaje por cohorte y condición.
# Entradas: --rotacion <rotacion_<prueba>.rds> --datos <carpetas con conteos_<cohorte>.rds> --pares <listas de pares>
#   --diseno <carpetas con diseno_<cohorte>.tsv> [--predicciones <R7_predicciones.tsv>] --salida <carpeta>
# Salidas: tablas/C0_control.tsv, tablas/E1_genes.tsv, tablas/E2_puntaje.tsv, tablas/E3_subgrupos.tsv,
#   figuras/E4_escala.png y .pdf, escala.txt, sessionInfo_escala.txt.
# Detalles de implementación de Claude (sin aprobar): solo los modelos ridge (random forest no tiene puntaje lineal);
#   cuantiles type 7; subgrupos con menos de 3 pacientes se informan sin desvío; d relativa NA si el promedio de
#   entrenamiento es 0.
# Uso (desde TFM_LUAD), rotación principal:
#   Rscript scripts/escala_panel.R --rotacion resultados/seleccion/rotacion_Seo/rotacion_Seo.rds \
#     --datos ../datos_gdc ../datos_seo/unidos --pares resultados/exploracion/informe/tablas/conjunto_analisis_pares.tsv \
#     resultados/exploracion/conjunto_seo/tablas/conjunto_analisis_pares.tsv --diseno ../datos_gdc ../datos_seo/unidos \
#     --predicciones resultados/seleccion/rotacion_Seo/R7_predicciones.tsv --salida resultados/seleccion/rotacion_Seo/escala
# Prueba: scripts/pruebas/probar_escala_panel.R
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
opc <- list(rotacion = leer_opcion("rotacion"), datos = leer_opcion("datos", multiple = TRUE), pares = leer_opcion("pares", multiple = TRUE),
            diseno = leer_opcion("diseno", multiple = TRUE), predicciones = leer_opcion("predicciones"), salida = leer_opcion("salida"))
for (o in c("rotacion", "datos", "pares", "diseno", "salida")) if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
if (!file.exists(opc$rotacion)) stop("No existe ", opc$rotacion, call. = FALSE)
suppressPackageStartupMessages(library(glmnet))
preparar_salida(opc$salida, figuras = TRUE)
buscar <- function(dirs, nombre) { f <- file.path(dirs, nombre); f <- f[file.exists(f)]
  if (!length(f)) stop("No encuentro ", nombre, " en ", paste(dirs, collapse = ", "), call. = FALSE); f[1] }

ROT <- readRDS(opc$rotacion)
for (cmp in c("entrenamiento", "prueba", "modelos")) if (is.null(ROT[[cmp]])) stop(opc$rotacion, " no tiene $", cmp, call. = FALSE)
ent <- ROT$entrenamiento; pru <- ROT$prueba; cohortes <- c(ent, pru)
mod_ridge <- ROT$modelos[grepl(" ridge$", names(ROT$modelos))]
if (!length(mod_ridge)) stop(opc$rotacion, " no tiene modelos ridge", call. = FALSE)
g_panel <- unique(unlist(lapply(mod_ridge, `[[`, "genes")))
cat(format(Sys.time(), "%H:%M:%S"), sprintf("rotación %s + %s -> %s; %d genes en los paneles ridge\n", ent[1], ent[2], pru, length(g_panel)))

# ---- datos (como rotacion.R)
mats <- setNames(lapply(cohortes, function(co) { x <- readRDS(buscar(opc$datos, paste0("conteos_", co, ".rds")))
  if (is.null(x$conteos)) stop("conteos_", co, ".rds no tiene $conteos", call. = FALSE); x$conteos }), cohortes)
comunes <- genes_comunes(mats)
falta_p <- setdiff(g_panel, comunes); if (length(falta_p)) stop("Genes del panel fuera de los genes comunes: ", paste(falta_p, collapse = ", "), call. = FALSE)
pares_todos <- rbindlist(lapply(opc$pares, fread, colClasses = "character"), use.names = TRUE, fill = TRUE)
centrar <- function(m) m - rowMeans(m)
prep <- lapply(setNames(cohortes, cohortes), function(co) {
  pp <- pares_todos[cohorte == co]
  if (!nrow(pp)) stop("No hay pares de ", co, call. = FALSE)
  arch <- c(pp$archivo_tumor, pp$archivo_normal)
  falta <- setdiff(arch, colnames(mats[[co]])); if (length(falta)) stop(co, ": ", length(falta), " archivos de los pares no están en la matriz", call. = FALSE)
  cont <- mats[[co]][comunes, arch, drop = FALSE]
  pac <- c(pp$paciente, pp$paciente); cond <- rep(c("tumor", "normal"), each = nrow(pp))
  validar_pares(paste(co, pac, sep = "|"), cond)
  keep <- filtrar_baja_expresion(cont)
  if (co == pru) keep <- keep | rownames(cont) %in% g_panel
  else if (!all(keep[g_panel])) stop(co, ": genes del panel que no pasan el filtro en entrenamiento: ", paste(g_panel[!keep[g_panel]], collapse = ", "), call. = FALSE)
  cat(format(Sys.time(), "%H:%M:%S"), sprintf("%s: VST (%d pares, %d genes)\n", co, nrow(pp), sum(keep)))
  V <- centrar(suppressMessages(vst_cohorte(cont[keep, , drop = FALSE])))
  list(V = V, paciente = pac, condicion = cond, archivo = arch, pares = pp)
})

# ---- clínica armonizada por paciente (archivo tumor)
clin <- rbindlist(lapply(cohortes, function(co) {
  dis <- fread(buscar(opc$diseno, paste0("diseno_", co, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
  if ("edad_diagnostico" %in% names(dis) && !"edad" %in% names(dis)) setnames(dis, "edad_diagnostico", "edad")
  falta <- setdiff(c("file_id", "sexo", "edad", "tabaquismo", "estadio"), names(dis))
  if (length(falta)) stop("diseno_", co, ".tsv: faltan columnas ", paste(falta, collapse = ", "), call. = FALSE)
  pp <- prep[[co]]$pares; x <- dis[match(pp$archivo_tumor, file_id)]
  data.table(cohorte = co, paciente = pp$paciente, sexo = x$sexo, edad = x$edad, tabaquismo = x$tabaquismo, estadio = x$estadio)
}))
clin <- armonizar_clinica(clin)

# ---- puntajes y control C0
diferencia <- function(x, pac, cond) { t <- x[cond == "tumor"]; n <- x[cond == "normal"]
  names(t) <- pac[cond == "tumor"]; names(n) <- pac[cond == "normal"]; t[names(t)] - n[names(t)] }
punt <- rbindlist(lapply(names(mod_ridge), function(nm) {
  mo <- mod_ridge[[nm]]; ver <- sub(" .*", "", nm)
  rbindlist(lapply(cohortes, function(co) { P <- prep[[co]]
    x <- t(P$V[mo$genes, , drop = FALSE])
    data.table(version = ver, cohorte = co, rol = if (co == pru) "prueba" else "entrenamiento", paciente = P$paciente, archivo = P$archivo,
               condicion = P$condicion, puntaje = as.numeric(predict(mo$fit, newx = x, s = "lambda.min", type = "link")),
               probabilidad = as.numeric(predict(mo$fit, newx = x, s = "lambda.min", type = "response")))
  }))
}))
C0 <- data.table(control = "probabilidades de ridge recalculadas en la prueba contra R7", resultado = "no evaluado (sin --predicciones)", diferencia_maxima = NA_real_, muestras = NA_integer_)
if (!is.null(opc$predicciones)) {
  R7 <- leer_tabla_validada(opc$predicciones, c("version", "clasificador", "archivo", "probabilidad"), numericas = "probabilidad")[clasificador == "ridge"]
  m <- merge(punt[rol == "prueba", .(version, archivo, p_nueva = probabilidad)], R7[, .(version, archivo, p_r7 = probabilidad)], by = c("version", "archivo"))
  if (nrow(m) != nrow(punt[rol == "prueba"])) stop("R7 no tiene todas las muestras de prueba de los modelos ridge", call. = FALSE)
  dm <- max(abs(m$p_nueva - m$p_r7))
  C0 <- data.table(control = C0$control, resultado = if (dm < 1e-6) "IGUALES" else "DISTINTAS", diferencia_maxima = signif(dm, 3), muestras = nrow(m))
}
guardar_tabla(C0, opc$salida, "C0_control.tsv")

# ---- E1: escala por gen
coefs <- rbindlist(lapply(names(mod_ridge), function(nm) { cf <- as.matrix(coef(mod_ridge[[nm]]$fit, s = "lambda.min"))
  data.table(version = sub(" .*", "", nm), gene = rownames(cf), coef_ridge = cf[, 1])[gene != "(Intercept)"] }))
E1 <- rbindlist(lapply(cohortes, function(co) { P <- prep[[co]]
  rbindlist(lapply(g_panel, function(g) { v <- P$V[g, ]; d <- diferencia(v, P$paciente, P$condicion)
    data.table(cohorte = co, rol = if (co == pru) "prueba" else "entrenamiento", gene = g, pares = length(d),
               media_tumor = mean(v[P$condicion == "tumor"]), media_normal = mean(v[P$condicion == "normal"]), d_media = mean(d), d_de = sd(d)) }))
}))
ref <- E1[rol == "entrenamiento", .(d_ref = mean(d_media)), by = gene]
E1 <- merge(E1, ref, by = "gene", sort = FALSE)[, d_relativa := fifelse(d_ref == 0, NA_real_, d_media / d_ref)]
E1 <- merge(E1, dcast(coefs, gene ~ version, value.var = "coef_ridge"), by = "gene", all.x = TRUE, sort = FALSE)
setnames(E1, intersect(c("principal", "secundaria"), names(E1)), paste0("coef_ridge_", intersect(c("principal", "secundaria"), names(E1))))
E1[, cohorte := factor(cohorte, levels = cohortes)]; setorder(E1, gene, cohorte); E1[, cohorte := as.character(cohorte)]
num <- c("media_tumor", "media_normal", "d_media", "d_de", "d_ref", "d_relativa"); E1[, (num) := lapply(.SD, round, 4), .SDcols = num]
guardar_tabla(E1, opc$salida, "E1_genes.tsv")

# ---- E2: puntaje
E2 <- punt[, { q <- quantile(puntaje, c(0, 0.25, 0.5, 0.75, 1), type = 7, names = FALSE)
  .(muestras = .N, puntaje_min = q[1], puntaje_p25 = q[2], puntaje_mediana = q[3], puntaje_p75 = q[4], puntaje_max = q[5], prob_mediana = median(probabilidad)) },
  by = .(version, cohorte, rol, condicion)]
sep <- punt[, { d <- diferencia(puntaje, paciente, condicion); .(separacion_media = mean(d), separacion_de = sd(d)) }, by = .(version, cohorte)]
E2 <- merge(E2, sep, by = c("version", "cohorte"), sort = FALSE)
num <- setdiff(names(E2), c("version", "cohorte", "rol", "condicion", "muestras")); E2[, (num) := lapply(.SD, round, 4), .SDcols = num]
guardar_tabla(E2, opc$salida, "E2_puntaje.tsv")

# ---- E3: subgrupos (tabaquismo y sexo armonizados)
E3 <- rbindlist(lapply(cohortes, function(co) { P <- prep[[co]]; cl <- clin[cohorte == co]
  rbindlist(lapply(c("tabaquismo", "sexo"), function(var) {
    val <- cl[[var]][match(P$paciente, cl$paciente)]; grupos <- unique(na.omit(val))
    rbindlist(lapply(grupos, function(gv) { s <- !is.na(val) & val == gv; npac <- length(unique(P$paciente[s]))
      gen <- rbindlist(lapply(g_panel, function(g) { d <- diferencia(P$V[g, s], P$paciente[s], P$condicion[s])
        data.table(medida = paste0("d_", g), valor_medio = mean(d), de = if (npac >= 3) sd(d) else NA_real_) }))
      pt <- rbindlist(lapply(unique(punt$version), function(ver) { pv <- punt[version == ver & cohorte == co]
        d <- diferencia(pv$puntaje[s], pv$paciente[s], pv$condicion[s])
        data.table(medida = paste0("separacion_puntaje_", ver), valor_medio = mean(d), de = if (npac >= 3) sd(d) else NA_real_) }))
      cbind(data.table(cohorte = co, variable = var, valor = gv, pacientes = npac), rbind(gen, pt)) }))
  }))
}))
E3[, `:=`(valor_medio = round(valor_medio, 4), de = round(de, 4))]
guardar_tabla(E3, opc$salida, "E3_subgrupos.tsv")

# ---- E4: figura
guardar_figura(function() {
  op <- par(mfrow = c(1, 2), mar = c(9, 4, 3, 1)); on.exit(par(op))
  w <- dcast(E1, cohorte ~ gene, value.var = "d_media"); w <- w[match(cohortes, w$cohorte)]; m <- as.matrix(w[, !"cohorte"])
  barplot(m, beside = TRUE, legend.text = cohortes, args.legend = list(x = "topright", cex = 0.7), las = 2, cex.names = 0.6,
          ylab = "d = tumor - normal (VST centrada)", main = "Distancia por gen del panel")
  abline(h = 0)
  ver_f <- if ("principal" %in% punt$version) "principal" else punt$version[1]; pv <- copy(punt[version == ver_f])
  pv[, grupo := factor(paste(cohorte, condicion), levels = as.vector(outer(cohortes, c("normal", "tumor"), paste)))]
  boxplot(puntaje ~ grupo, data = pv, las = 2, cex.axis = 0.6, xlab = "", ylab = "Puntaje lineal del ridge",
          main = sprintf("Puntaje (%s)", pv$version[1]), col = rep(c("grey85", "grey55"), each = length(cohortes)))
  abline(h = 0, lty = 3)
}, opc$salida, "E4_escala", ancho = 2200, alto = 1200)

# ---- informe
lin <- c(sprintf("Escala de los genes del panel: rotación %s + %s -> %s (%s), %s", ent[1], ent[2], pru, opc$rotacion, format(Sys.time(), "%Y-%m-%d %H:%M")),
         "Misma preparación que rotacion.R: VST blind = TRUE por cohorte, centrada con su promedio; modelos ridge del .rds (sin reajustar).", "",
         "C0. Control de la reconstrucción (probabilidades recalculadas contra R7) [tablas/C0_control.tsv]:", tabla_txt(C0), "",
         "E1. Por gen del panel y cohorte: medias de la VST centrada, d = diferencia pareada media (tumor - normal),",
         "    d relativa = d / promedio de d en las dos cohortes de entrenamiento, coeficiente del ridge [tablas/E1_genes.tsv]:", tabla_txt(E1), "",
         "E2. Puntaje lineal del ridge por cohorte y condición; separación = diferencia pareada media del puntaje",
         "    (en entrenamiento, dentro de muestra) [tablas/E2_puntaje.tsv]:", tabla_txt(E2), "",
         "E3. d por gen y separación del puntaje por tabaquismo y sexo armonizados [tablas/E3_subgrupos.tsv]:", tabla_txt(E3), "",
         "E4. Figura: figuras/E4_escala.png y .pdf")
writeLines(lin, file.path(opc$salida, "escala.txt"))
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_escala.txt"))
cat("Listo. Informe en", file.path(opc$salida, "escala.txt"), "\n")

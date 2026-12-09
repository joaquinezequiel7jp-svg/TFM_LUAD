# =============================================================================
# probar_seleccionar_panel.R
# Prueba de scripts/seleccionar_panel.R (script 7), modo --medir, con dos cohortes inventadas:
#   "A": 30 pares, 1200 genes (g0001–g0040 cambian 8 veces entre tumor y normal);
#   "B": mismos 1100 primeros genes y 100 propios -> genes comunes = 1100.
# Esperado: termina sin error; medicion_S.tsv con 2 aplicaciones (30 pares y 24 pares = 4/5);
#   G >= 30 y m = 3 en las dos; medir.txt informa 1100 genes comunes;
#   estimacion_tiempos.tsv con 4 filas y horas = aplicaciones x segundos del grupo de A1 / 3600;
#   se detiene si falta --pares y si un archivo de la lista no está en la matriz.
# Agregado el 2026-12-07, 20:00: modo --diagnosticar (6 comprobaciones más; total 12).
# Agregado el 2026-12-07, 21:15: modo --probar-boruta (5 comprobaciones más; total 17).
# Agregado el 2026-12-08, 12:35: modo --probar-deseq2 (5 comprobaciones más; total 22).
# Agregado el 2026-12-08, 13:05: modo --perfilar-deseq2 (4 comprobaciones más; total 26).
# Agregado el 2026-12-08, 18:40: modo --probar-alternativas (3 comprobaciones más; total 29).
# Agregado el 2026-12-08, 19:10: modo --permutar (4 comprobaciones más; total 33). 19:55: pares invertidos = exactamente la mitad.
# 20:10: consistencia entre pares en --probar-alternativas (1 comprobación más; total 34).
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_seleccionar_panel.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "seleccionar_panel.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- tryCatch(isTRUE(condicion), error = function(e) FALSE)
  detalle <- tryCatch(detalle, error = function(e) conditionMessage(e))
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", paste(detalle, collapse = " "), "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(salida) { s <- attr(salida, "status"); if (is.null(s)) 0L else s }

# ----------------------------------------------------------- datos inventados ----
set.seed(2)
base <- file.path(tempdir(), "prueba_seleccion"); unlink(base, recursive = TRUE)
dD <- file.path(base, "datos"); dS <- file.path(base, "salida"); dir.create(dD, recursive = TRUE)
inventar <- function(genes, NP = 30, pref) {
  pac <- sprintf("%s%02d", pref, seq_len(NP)); NG <- length(genes)
  cols <- c(paste0(pac, "T"), paste0(pac, "N"))
  mu <- matrix(rlnorm(NG, 4, 1), NG, 2 * NP) * matrix(rlnorm(NG * 2 * NP, 0, 0.2), NG)
  dg <- which(genes %in% sprintf("g%04d", 1:40))
  mu[dg, 1:NP] <- mu[dg, 1:NP] * 8
  m <- matrix(rnbinom(length(mu), mu = mu, size = 10), NG, dimnames = list(genes, cols))
  list(conteos = m, pares = data.table(paciente = pac, archivo_tumor = paste0(pac, "T"), archivo_normal = paste0(pac, "N")))
}
gA <- sprintf("g%04d", 1:1200); gB <- c(sprintf("g%04d", 1:1100), sprintf("h%04d", 1:100))
A <- inventar(gA, pref = "A"); B <- inventar(gB, pref = "B")
saveRDS(list(conteos = A$conteos), file.path(dD, "conteos_A.rds"))
saveRDS(list(conteos = B$conteos), file.path(dD, "conteos_B.rds"))
pares <- rbind(cbind(cohorte = "A", A$pares, en_sensibilidad = FALSE, sexo_registrado_dudoso = FALSE),
               cbind(cohorte = "B", B$pares, en_sensibilidad = FALSE, sexo_registrado_dudoso = FALSE))
fP <- file.path(base, "pares.tsv"); fwrite(pares, fP, sep = "\t")

# ------------------------------------------------------------------ pruebas ----
cat("Modo --medir\n")
s <- correr(c("--medir", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B", "--salida", comillas(dS)))
comprobar("termina sin error", estado(s) == 0, tail(s, 15))
med <- tryCatch(fread(file.path(dS, "medicion_S.tsv")), error = function(e) data.table())
comprobar("medicion_S.tsv: 2 aplicaciones (30 y 24 pares), G >= 30 y m = 3 en las dos",
          nrow(med) == 2 && identical(as.numeric(med$pares), c(30, 24)) && all(med$G >= 30) && all(med$m == 3), capture.output(print(med)))
inf <- tryCatch(readLines(file.path(dS, "medir.txt"), encoding = "UTF-8"), error = function(e) "")
comprobar("medir.txt informa 1100 genes comunes", any(grepl("Genes comunes entre A, B: 1100", inf, fixed = TRUE)), head(inf, 3))
est <- tryCatch(fread(file.path(dS, "estimacion_tiempos.tsv")), error = function(e) data.table())
comprobar("estimacion_tiempos.tsv: 4 filas y horas = aplicaciones x segundos del grupo de A1 / 3600",
          nrow(est) == 4 && nrow(med) == 2 && all(abs(est$horas_estimadas - round(est$aplicaciones_S * med$segundos[2] / 3600, 1)) < 1e-9),
          capture.output(print(est)))
s2 <- correr(c("--medir", "--datos", comillas(dD), "--cohorte", "A", "--salida", comillas(file.path(base, "s2"))))
comprobar("se detiene si falta --pares", estado(s2) != 0)
p3 <- copy(pares); p3[1, archivo_tumor := "NO_EXISTE"]; f3 <- file.path(base, "pares3.tsv"); fwrite(p3, f3, sep = "\t")
s3 <- correr(c("--medir", "--datos", comillas(dD), "--pares", comillas(f3), "--cohorte", "A", "--salida", comillas(file.path(base, "s3"))))
comprobar("se detiene si un archivo de la lista no está en la matriz", estado(s3) != 0 && any(grepl("no están en la matriz", s3)), tail(s3, 3))

cat("\nModo --diagnosticar (agregado el 2026-12-07, 20:00)\n")
dG <- file.path(base, "diag")
sd <- correr(c("--diagnosticar", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B", "--salida", comillas(dG)))
comprobar("termina sin error", estado(sd) == 0, tail(sd, 15))
lee <- function(n) tryCatch(fread(file.path(dG, n)), error = function(e) data.table())
d1 <- lee("D1_tiempos_por_paso.tsv"); d2 <- lee("D2_boruta_resumen.tsv"); d3 <- lee("D3_boruta_por_gen.tsv"); d4 <- lee("D4_separacion.tsv")
comprobar("D1: los 5 pasos y el total; total = suma de los pasos",
          nrow(d1) == 6 && d1$paso[6] == "total" && abs(sum(d1$segundos[1:5]) - d1$segundos[6]) <= 0.3, capture.output(print(d1)))
comprobar("D2 y D3 coherentes: confirmados + tentativos + rechazados = G = filas de D3; confirmados = los de D3",
          nrow(d2) == 1 && d2$confirmados + d2$tentativos + d2$rechazados == d2$G && nrow(d3) == d2$G &&
            d2$confirmados == sum(d3$decision == "Confirmed") && all(d3$rondas_importancia_0 <= d3$rondas_evaluado),
          capture.output(print(d2)))
comprobar("D4: signo constante = suma de D3, = siempre mayor + siempre menor; los genes que suben 8 veces dan >= 30 'siempre mayor'",
          nrow(d4) == 1 && d4$signo_constante == sum(d3$signo_constante) &&
            d4$tumor_siempre_mayor + d4$tumor_siempre_menor == d4$signo_constante && d4$tumor_siempre_mayor >= 30,
          capture.output(print(d4)))
inf <- tryCatch(readLines(file.path(dG, "diagnosticar.txt"), encoding = "UTF-8"), error = function(e) "")
comprobar("diagnosticar.txt tiene las tres partes", any(grepl("Tiempo por paso", inf)) && any(grepl("Boruta", inf)) &&
            any(grepl("mismo signo", inf)), head(inf, 3))
cat("\nModo --probar-boruta (agregado el 2026-12-07, 21:15)\n")
dPB <- file.path(base, "pb")
spb <- correr(c("--probar-boruta", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B",
                "--g-desde", comillas(file.path(dG, "D3_boruta_por_gen.tsv")), "--salida", comillas(dPB)))
comprobar("termina sin error", estado(spb) == 0, tail(spb, 15))
lpb <- function(n) tryCatch(fread(file.path(dPB, n)), error = function(e) data.table())
pb1 <- lpb("PB1_variantes.tsv"); pb2 <- lpb("PB2_criterio.tsv"); pb3 <- lpb("PB3_confirmados.tsv")
comprobar("PB1: 8 filas (B1–B4 x 2 semillas), entradas y árboles según la variante; decisiones suman G",
          nrow(pb1) == 8 && identical(pb1$variante, rep(c("B1", "B2", "B3", "B4"), each = 2)) &&
            identical(pb1$arboles, rep(c(500L, 5000L, 500L, 5000L), each = 2)) &&
            identical(pb1$entrada, rep(c("centrada", "centrada", "sin_centrar", "sin_centrar"), each = 2)) &&
            all(pb1$confirmados + pb1$tentativos + pb1$rechazados == nrow(d3)), capture.output(print(pb1)))
comprobar("PB3 coherente con PB1 (confirmados por variante y semilla)",
          all(vapply(seq_len(nrow(pb1)), function(i) nrow(pb3[variante == pb1$variante[i] & semilla == pb1$semilla[i]]) == pb1$confirmados[i], logical(1))),
          capture.output(print(pb3[, .N, by = .(variante, semilla)])))
comprobar("PB2: cumple = las cuatro condiciones; a lo sumo una elegida y es la primera que cumple (orden B1–B4)",
          nrow(pb2) == 4 && all(pb2$cumple == (pb2$sin_avisos_nan & pb2$sombra_mayor_0 & pb2$confirma_alguno & pb2$estable)) &&
            sum(pb2$elegida) == as.integer(any(pb2$cumple)) && (!any(pb2$cumple) || which(pb2$elegida) == which(pb2$cumple)[1]),
          capture.output(print(pb2)))
d3x <- copy(d3); d3x[1, gene := "NO_EXISTE"]; fx <- file.path(base, "d3x.tsv"); fwrite(d3x, fx, sep = "\t")
sx <- correr(c("--probar-boruta", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--g-desde", comillas(fx),
               "--salida", comillas(file.path(base, "pbx"))))
comprobar("se detiene si un gen de --g-desde no está en la VST", estado(sx) != 0 && any(grepl("no están en la VST", sx)), tail(sx, 3))
cat("\nModo --probar-deseq2 (agregado el 2026-12-08, 12:35)\n")
dPD <- file.path(base, "pd")
spd <- correr(c("--probar-deseq2", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B",
                "--nucleos", "2", "--salida", comillas(dPD)))
comprobar("termina sin error", estado(spd) == 0, tail(spd, 15))
pd1 <- tryCatch(fread(file.path(dPD, "PD1_tiempos_y_G.tsv")), error = function(e) data.table())
comprobar("PD1: 3 filas (actual, paralelo, glmGamPoi); el actual compara consigo mismo (Jaccard 1, correlación 1)",
          nrow(pd1) == 3 && identical(pd1$forma, c("actual", "paralelo", "glmGamPoi")) &&
            pd1[forma == "actual", jaccard_G] == 1 && pd1[forma == "actual", pearson_wald] == 1, capture.output(print(pd1)))
comprobar("paralelo (2 núcleos): exactamente el mismo G y el mismo estadístico de Wald que el actual",
          pd1[forma == "paralelo", G] == pd1[forma == "actual", G] && pd1[forma == "paralelo", jaccard_G] == 1 &&
            pd1[forma == "paralelo", max_dif_wald] < 1e-8, capture.output(print(pd1[forma == "paralelo"])))
if (requireNamespace("glmGamPoi", quietly = TRUE)) {
  comprobar("glmGamPoi: corre y da un G parecido (Jaccard >= 0,8 con el actual en los datos inventados)",
            is.finite(pd1[forma == "glmGamPoi", segundos]) && pd1[forma == "glmGamPoi", jaccard_G] >= 0.8, capture.output(print(pd1[forma == "glmGamPoi"])))
} else comprobar("sin glmGamPoi instalado: la fila lo dice", pd1[forma == "glmGamPoi", nota] == "paquete no instalado", capture.output(print(pd1)))
sx2 <- correr(c("--probar-deseq2", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--nucleos", "0",
                "--salida", comillas(file.path(base, "pdx"))))
comprobar("se detiene si --nucleos no es un entero >= 1", estado(sx2) != 0 && any(grepl("--nucleos tiene que ser", sx2)), tail(sx2, 3))
cat("\nModo --perfilar-deseq2 (agregado el 2026-12-08, 13:05)\n")
dPF <- file.path(base, "pf")
spf <- correr(c("--perfilar-deseq2", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B",
                "--salida", comillas(dPF)))
comprobar("termina sin error", estado(spf) == 0, tail(spf, 15))
pf1 <- tryCatch(fread(file.path(dPF, "PF1_tiempos_por_paso.tsv")), error = function(e) data.table())
comprobar("PF1: los 7 pasos y el total; total = suma de los pasos",
          nrow(pf1) == 8 && pf1$paso[8] == "total" && abs(sum(pf1$segundos[1:7]) - pf1$segundos[8]) <= 0.4, capture.output(print(pf1)))
comprobar("la sucesión de pasos da el mismo G que de_pareada (fila 'actual' de --probar-deseq2, mismos pacientes)",
          nrow(pf1) > 0 && pf1$G[1] == pd1[forma == "actual", G], c(pf1$G[1], pd1[forma == "actual", G]))
pf3 <- tryCatch(fread(file.path(dPF, "PF3_perfil_funciones.tsv")), error = function(e) data.table())
comprobar("PF3: perfil de funciones con filas y columnas de tiempo", nrow(pf3) >= 1 && all(c("funcion", "segundos_total", "segundos_propio") %in% names(pf3)),
          head(pf3))
cat("\nModo --probar-alternativas (agregado el 2026-12-08, 18:40)\n")
dPA <- file.path(base, "pa")
spa <- correr(c("--probar-alternativas", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B",
                "--salida", comillas(dPA)))
comprobar("termina sin error", estado(spa) == 0, tail(spa, 15))
pa1 <- tryCatch(fread(file.path(dPA, "PA1_metodos.tsv")), error = function(e) data.table())
comprobar("PA1: 3 filas (DESeq2, limma_voom, edgeR_QL); DESeq2 da el mismo G que --probar-deseq2 y Jaccard 1 consigo mismo",
          nrow(pa1) == 3 && identical(pa1$metodo, c("DESeq2", "limma_voom", "edgeR_QL")) && pa1[metodo == "DESeq2", jaccard_G] == 1 &&
            pa1[metodo == "DESeq2", G] == pd1[forma == "actual", G], capture.output(print(pa1)))
if (all(vapply(c("edgeR", "limma"), requireNamespace, logical(1), quietly = TRUE))) {
  comprobar("limma-voom y edgeR: corren y encuentran el efecto (G >= 30 y Jaccard >= 0,7 con DESeq2 en los datos inventados)",
            all(pa1[metodo != "DESeq2", G] >= 30) && all(pa1[metodo != "DESeq2", jaccard_G] >= 0.7), capture.output(print(pa1)))
} else comprobar("sin edgeR o limma: las filas lo dicen", all(grepl("no instalado", pa1[metodo != "DESeq2", nota])), capture.output(print(pa1)))
pa4 <- tryCatch(fread(file.path(dPA, "PA4_consistencia_resumen.tsv")), error = function(e) data.table())
if (all(vapply(c("edgeR", "limma"), requireNamespace, logical(1), quietly = TRUE))) {
  comprobar("PA4: consistencia por grupo; fracciones entre 0 y 1; en los genes comunes el cambio se repite en >= 90 % de los pares",
            nrow(pa4) >= 2 && all(pa4$mediana_frac_misma_direccion >= 0 & pa4$mediana_frac_misma_direccion <= 1) &&
              all(pa4[grupo == "en los dos", mediana_frac_misma_direccion] >= 0.9), capture.output(print(pa4)))
}
cat("\nModo --permutar (agregado el 2026-12-08, 19:10)\n")
if (all(vapply(c("edgeR", "limma"), requireNamespace, logical(1), quietly = TRUE))) {
  dPP <- file.path(base, "pp")
  spp <- correr(c("--permutar", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--comunes", "A", "B",
                  "--permutaciones", "2", "--nucleos", "2", "--salida", comillas(dPP)))
  comprobar("termina sin error", estado(spp) == 0, tail(spp, 15))
  pp1 <- tryCatch(fread(file.path(dPP, "PP1_permutaciones.tsv")), error = function(e) data.table())
  comprobar("PP1: 6 filas (sin permutar + 2 permutaciones, x limma y DESeq2); semillas distintas; pares invertidos = la mitad (hacia abajo)",
            nrow(pp1) == 6 && identical(pp1$permutacion, rep(0:2, each = 2)) && uniqueN(pp1[permutacion > 0, semilla]) == 2 &&
              all(pp1[permutacion > 0, pares_invertidos == floor(pares / 2)]), capture.output(print(pp1)))
  comprobar("sin permutar los dos encuentran el efecto (>= 30 genes); permutados, casi nada (<= 5 en cada corrida)",
            all(pp1[permutacion == 0, pasan] >= 30) && all(pp1[permutacion > 0, pasan] <= 5), capture.output(print(pp1)))
  sx3 <- correr(c("--permutar", "--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--permutaciones", "0",
                  "--salida", comillas(file.path(base, "ppx"))))
  comprobar("se detiene si --permutaciones no es un entero >= 1", estado(sx3) != 0 && any(grepl("--permutaciones tiene que ser", sx3)), tail(sx3, 3))
} else cat("  (sin edgeR o limma no se prueba --permutar)\n")
s0 <- correr(c("--datos", comillas(dD), "--pares", comillas(fP), "--cohorte", "A", "--salida", comillas(file.path(base, "s0"))))
comprobar("se detiene si no se indica el modo", estado(s0) != 0 && any(grepl("Indicar un modo", s0)), tail(s0, 3))

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

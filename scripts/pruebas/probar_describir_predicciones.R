# =============================================================================
# probar_describir_predicciones.R  (2026-12-13, 22:40)
# Prueba de scripts/describir_predicciones.R con predicciones inventadas, cohorte "X", 20 pacientes (P01–P20), umbral 0,8:
#   - normales: probabilidades 0,10–0,48 (máximo 0,48) en ridge; en random_forest el normal P01 sube a 0,90 (falso positivo).
#   - tumores P01–P15: 0,85–0,99 (aciertos); P16–P18: 0,60, 0,65, 0,70 (falsos negativos entre el normal más alto y el
#     umbral, en ridge); P19–P20: 0,30 y 0,35 (falsos negativos por debajo del normal más alto).
#   - serie: P01–P10 "A", P11–P20 "B" -> los 5 falsos negativos están en la serie B.
#   - estadio crudo alternado "1A"/"3A" (P20 vacío) -> armonizado I / II-IV / NA.
# Esperado: ridge tumor 5 errores y 3 "bajo umbral sobre máximo normal"; ridge normal 0 errores; random_forest normal 1
#   error y 0 "bajo umbral sobre máximo normal" en tumores (máximo normal 0,90); P2 serie B 5/10 y A 0/10 con el p de
#   Fisher exacto calculado aparte; estadio armonizado presente; P3 con 80 filas; las dos figuras; se detiene si un
#   archivo de R7 no está en el diseño o si R7 mezcla cohortes.
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_describir_predicciones.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "describir_predicciones.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(d, c, det = NULL) { ok <- tryCatch(isTRUE(c), error = function(e) FALSE)
  cat(if (ok) "  OK    " else "  FALLA ", d, "\n", sep = ""); if (!ok && !is.null(det)) cat("        ", paste(det, collapse = " "), "\n")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1 }
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(s) { x <- attr(s, "status"); if (is.null(x)) 0L else x }
base <- file.path(tempdir(), "prueba_describir_predicciones"); unlink(base, recursive = TRUE); dir.create(base, recursive = TRUE)

pac <- sprintf("P%02d", 1:20)
dis <- rbind(data.table(file_id = paste0(pac, "T"), paciente = pac, condicion = "tumor"),
             data.table(file_id = paste0(pac, "N"), paciente = pac, condicion = "normal"))
dis[, serie := ifelse(paciente %in% pac[1:10], "A", "B")]
dis[, sexo := ifelse(as.integer(substr(paciente, 2, 3)) %% 2 == 0, "male", "female")]
dis[, edad := "60"][, tabaquismo := "smoker"]
dis[, estadio := ifelse(as.integer(substr(paciente, 2, 3)) %% 2 == 0, "3A", "1A")][paciente == "P20", estadio := ""]
fwrite(dis, file.path(base, "diseno_X.tsv"), sep = "\t")

pT <- c(seq(0.85, 0.99, length.out = 15), 0.60, 0.65, 0.70, 0.30, 0.35); pN <- seq(0.10, 0.48, length.out = 20)
armar <- function(clas, pN) {
  d <- rbind(data.table(paciente = pac, archivo = paste0(pac, "T"), condicion = "tumor", probabilidad = pT),
             data.table(paciente = pac, archivo = paste0(pac, "N"), condicion = "normal", probabilidad = pN))
  d[, `:=`(version = "principal", clasificador = clas, cohorte = "X", umbral = 0.8)][, clase_predicha := ifelse(probabilidad >= umbral, "tumor", "normal")]
  setcolorder(d, c("version", "clasificador", "cohorte", "paciente", "archivo", "condicion", "probabilidad", "umbral", "clase_predicha")); d }
pN_rf <- pN; pN_rf[1] <- 0.90
R7 <- rbind(armar("ridge", pN), armar("random_forest", pN_rf))
fR7 <- file.path(base, "R7_predicciones.tsv"); fwrite(R7, fR7, sep = "\t")
lee <- function(d, n) tryCatch(fread(file.path(d, "tablas", n)), error = function(e) data.table())

cat("describir_predicciones.R\n")
d1 <- file.path(base, "s1"); s1 <- correr(c("--predicciones", comillas(fR7), "--diseno", comillas(file.path(base, "no_existe")), comillas(base), "--salida", comillas(d1)))
comprobar("termina sin error (busca diseno_X.tsv en la segunda carpeta)", estado(s1) == 0, tail(s1, 5))
P1 <- lee(d1, "P1_resumen.tsv"); P2 <- lee(d1, "P2_errores_por_variable.tsv"); P3 <- lee(d1, "P3_por_muestra.tsv")
comprobar("ridge, tumor: 20 muestras, 5 errores, 3 bajo el umbral y sobre el normal más alto (0,48)",
          nrow(P1[clasificador == "ridge" & condicion == "tumor" & muestras == 20 & errores == 5 & bajo_umbral_sobre_max_normal == 3 & abs(max_normal - 0.48) < 1e-9]) == 1,
          capture.output(print(P1)))
comprobar("ridge, normal: 0 errores", nrow(P1[clasificador == "ridge" & condicion == "normal" & errores == 0]) == 1)
comprobar("random_forest: normal con 1 error; tumores bajo el umbral y sobre el normal más alto (0,90) = 0",
          nrow(P1[clasificador == "random_forest" & condicion == "normal" & errores == 1]) == 1 &&
            nrow(P1[clasificador == "random_forest" & condicion == "tumor" & bajo_umbral_sobre_max_normal == 0]) == 1)
pF <- fisher.test(matrix(c(10, 0, 5, 5), nrow = 2, byrow = TRUE))$p.value
s <- P2[clasificador == "ridge" & condicion == "tumor" & variable == "serie"]
comprobar("P2 ridge tumor serie: A 0/10, B 5/10 y p de Fisher igual al calculado aparte",
          nrow(s) == 2 && s[valor == "A", errores] == 0 && s[valor == "B", errores] == 5 && isTRUE(all.equal(s$fisher_p[1], pF)), capture.output(print(s)))
e <- P2[clasificador == "ridge" & condicion == "tumor" & variable == "estadio_armonizado"]
comprobar("P2 estadio armonizado: I 10, II-IV 9 y (vacío) 1", nrow(e) == 3 && e[valor == "I", muestras] == 10 && e[valor == "II-IV", muestras] == 9 && e[valor == "(vacío)", muestras] == 1,
          capture.output(print(e)))
comprobar("P3: 80 filas (2 clasificadores x 40 muestras) con la columna serie", nrow(P3) == 80 && "serie" %in% names(P3))
comprobar("figuras P4 de ridge y random_forest (PNG y PDF) e informe",
          all(file.exists(file.path(d1, "figuras", paste0("P4_probabilidades_principal_", rep(c("ridge", "random_forest"), each = 2), c(".png", ".pdf"))))) &&
            file.exists(file.path(d1, "predicciones.txt")))

R7b <- copy(R7); R7b[1, archivo := "P99T"]; fb <- file.path(base, "R7_b.tsv"); fwrite(R7b, fb, sep = "\t")
s2 <- correr(c("--predicciones", comillas(fb), "--diseno", comillas(base), "--salida", comillas(file.path(base, "s2"))))
comprobar("se detiene si un archivo de R7 no está en el diseño", estado(s2) != 0, tail(s2, 3))
R7c <- copy(R7); R7c[1, cohorte := "Y"]; fc <- file.path(base, "R7_c.tsv"); fwrite(R7c, fc, sep = "\t")
s3 <- correr(c("--predicciones", comillas(fc), "--diseno", comillas(base), "--salida", comillas(file.path(base, "s3"))))
comprobar("se detiene si R7 mezcla cohortes", estado(s3) != 0, tail(s3, 3))

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

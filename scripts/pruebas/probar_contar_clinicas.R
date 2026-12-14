# =============================================================================
# probar_contar_clinicas.R  (2026-12-10, 11:15)
# Prueba de scripts/contar_clinicas.R con datos inventados:
#   cohorte "X" (GDC): 4 pares; diseno_X.tsv con 9 archivos (4 tumores, 4 normales y 1 que no está en los pares);
#     tabaquismo: 2 "Lifelong Non-Smoker", 1 "Current Smoker", 1 vacío; el normal del paciente P2 tiene otro estadio.
#   Seo: 3 pacientes (6 corridas); el paciente S3 tiene dos valores de tabaquismo.
# Esperado: K1 cuenta por paciente (no por archivo) y el vacío aparece como "(vacío)"; K2 da mediana 60 en X y 4
#   pacientes; K3 tiene P2 (estadio) y S3 (tabaquismo); se detiene si faltan columnas.
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_contar_clinicas.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "contar_clinicas.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(d, c, det = NULL) { ok <- tryCatch(isTRUE(c), error = function(e) FALSE)
  cat(if (ok) "  OK    " else "  FALLA ", d, "\n", sep = ""); if (!ok && !is.null(det)) cat("        ", paste(det, collapse = " "), "\n")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1 }
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(s) { x <- attr(s, "status"); if (is.null(x)) 0L else x }
base <- file.path(tempdir(), "prueba_clinicas"); unlink(base, recursive = TRUE); dir.create(base)
dis <- data.table(file_id = c(paste0("T", 1:4), paste0("N", 1:4), "Z"), sexo = c("male", "female", "male", "female", "male", "female", "male", "female", "male"),
                  edad_diagnostico = c("50", "60", "60", "70", "50", "60", "60", "70", "99"),
                  tabaquismo = c("Lifelong Non-Smoker", "Lifelong Non-Smoker", "Current Smoker", NA, "Lifelong Non-Smoker", "Lifelong Non-Smoker", "Current Smoker", NA, "x"),
                  estadio = c("Stage IA", "Stage IIB", "Stage IA", "Stage IV", "Stage IA", "Stage IIA", "Stage IA", "Stage IV", "x"))
fwrite(dis, file.path(base, "diseno_X.tsv"), sep = "\t")
pares <- data.table(cohorte = "X", paciente = paste0("P", 1:4), archivo_tumor = paste0("T", 1:4), archivo_normal = paste0("N", 1:4))
fP <- file.path(base, "pares.tsv"); fwrite(pares, fP, sep = "\t")
seo <- data.table(paciente = rep(paste0("S", 1:3), each = 2), sexo = "male", edad = "65",
                  tabaquismo = c("Never", "Never", "Ever", "Ever", "Never", "Ever"), estadio = "I")
fS <- file.path(base, "diseno_Seo.tsv"); fwrite(seo, fS, sep = "\t")
dS <- file.path(base, "sal")
s <- correr(c("--diseno", comillas(base), "--cohortes", "X", "--pares", comillas(fP), "--seo", comillas(fS), "--salida", comillas(dS)))
cat("contar_clinicas.R\n")
comprobar("termina sin error", estado(s) == 0, tail(s, 5))
k1 <- tryCatch(fread(file.path(dS, "K1_valores_crudos.tsv")), error = function(e) data.table())
comprobar("K1: tabaquismo de X por paciente: Lifelong Non-Smoker 2, Current Smoker 1, (vacío) 1; el archivo Z no cuenta",
          identical(k1[cohorte == "X" & variable == "tabaquismo", setNames(pacientes, valor)][c("Lifelong Non-Smoker", "Current Smoker", "(vacío)")],
                    c(`Lifelong Non-Smoker` = 2L, `Current Smoker` = 1L, `(vacío)` = 1L)) && !any(k1$valor == "x"), capture.output(print(k1)))
k2 <- tryCatch(fread(file.path(dS, "K2_edad.tsv")), error = function(e) data.table())
comprobar("K2: X con 4 pacientes y mediana 60; Seo con 3 pacientes", k2[cohorte == "X", pacientes == 4 && mediana == 60] && k2[cohorte == "Seo", pacientes] == 3,
          capture.output(print(k2)))
k3 <- tryCatch(fread(file.path(dS, "K3_desacuerdos.tsv")), error = function(e) data.table())
comprobar("K3: P2 por estadio (tumor y normal distintos) y S3 por tabaquismo; nada más",
          nrow(k3) == 2 && k3[cohorte == "X", paciente == "P2" && variable == "estadio"] && k3[cohorte == "Seo", paciente == "S3" && variable == "tabaquismo"],
          capture.output(print(k3)))
d2 <- copy(dis)[, estadio := NULL]; dir.create(file.path(base, "mal")); fwrite(d2, file.path(base, "mal", "diseno_X.tsv"), sep = "\t")
s2 <- correr(c("--diseno", comillas(file.path(base, "mal")), "--cohortes", "X", "--pares", comillas(fP), "--salida", comillas(file.path(base, "s2"))))
comprobar("se detiene si falta una columna", estado(s2) != 0 && any(grepl("faltan columnas estadio", s2)), tail(s2, 3))
cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

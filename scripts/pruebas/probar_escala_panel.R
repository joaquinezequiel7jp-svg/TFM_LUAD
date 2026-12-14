# =============================================================================
# probar_escala_panel.R  (2026-12-13, 23:55)
# Prueba de scripts/escala_panel.R con conteos inventados: tres cohortes, A y B (entrenamiento) y C (prueba), 30 pares
# cada una, 300 genes (g001–g300). Genes del panel g001–g003: en A y B el tumor tiene log2FC = 3; en C, 3 en los
# fumadores (pacientes C01–C15) y 0,75 en los que nunca fumaron (C16–C30). g004–g010 también cambian (log2FC 2) en las
# tres cohortes pero no están en el panel. Se ajusta un ridge con A + B (VST centrada por cohorte, como rotacion.R), se
# guarda un rotacion_C.rds y un R7 con sus probabilidades en C.
# Esperado: C0 IGUALES con el R7 correcto y DISTINTAS con uno alterado; E1 con 9 filas (3 genes x 3 cohortes), d
# relativa de A y B entre 0,8 y 1,25 y de C menor que 0,8; E2: separación del puntaje de C menor que la de A y la de B;
# E3: en C, d de g001 menor en "nunca" que en "alguna vez"; figura e informe; se detiene sin --rotacion válido.
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_escala_panel.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "escala_panel.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD")
source(file.path("scripts", "funciones_seleccion.R"))
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(d, c, det = NULL) { ok <- tryCatch(isTRUE(c), error = function(e) FALSE)
  cat(if (ok) "  OK    " else "  FALLA ", d, "\n", sep = ""); if (!ok && !is.null(det)) cat("        ", paste(det, collapse = " "), "\n")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1 }
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(s) { x <- attr(s, "status"); if (is.null(x)) 0L else x }
base <- file.path(tempdir(), "prueba_escala_panel"); unlink(base, recursive = TRUE); dir.create(base, recursive = TRUE)

set.seed(20261213)
G <- sprintf("g%03d", 1:300); NP <- 30
mu0 <- 2^runif(length(G), 6, 10); names(mu0) <- G
simular <- function(co, lfc_panel) {          # lfc_panel: vector por paciente (efecto de g001–g003)
  pac <- sprintf("%s%02d", co, 1:NP)
  cont <- matrix(0L, length(G), 2 * NP, dimnames = list(G, c(paste0(pac, "T"), paste0(pac, "N"))))
  for (i in 1:NP) { ef_pac <- 2^rnorm(length(G), 0, 0.3)
    muN <- mu0 * ef_pac; muT <- muN
    muT[1:3] <- muT[1:3] * 2^lfc_panel[i]; muT[4:10] <- muT[4:10] * 4
    cont[, i] <- rnbinom(length(G), mu = muT, size = 20); cont[, NP + i] <- rnbinom(length(G), mu = muN, size = 20) }
  saveRDS(list(conteos = cont), file.path(base, paste0("conteos_", co, ".rds")))
  list(pares = data.table(cohorte = co, paciente = pac, archivo_tumor = paste0(pac, "T"), archivo_normal = paste0(pac, "N")), cont = cont)
}
A <- simular("A", rep(3, NP)); B <- simular("B", rep(3, NP)); C <- simular("C", c(rep(3, 15), rep(0.75, 15)))
pares <- rbind(A$pares, B$pares, C$pares); fP <- file.path(base, "pares.tsv"); fwrite(pares, fP, sep = "\t")
for (co in c("A", "B", "C")) {
  pp <- pares[cohorte == co]
  tab <- if (co == "C") rep(c("smoker", "never smoker"), each = 15) else rep(c("Current Smoker", "Lifelong Non-Smoker"), length.out = NP)
  d <- data.table(file_id = c(pp$archivo_tumor, pp$archivo_normal), sexo = rep(rep(c("male", "female"), length.out = NP), 2),
                  edad_diagnostico = "60", tabaquismo = rep(tab, 2), estadio = rep(if (co == "C") "1A" else "Stage IA", 2 * NP))
  fwrite(d, file.path(base, paste0("diseno_", co, ".tsv")), sep = "\t")
}
# ridge con A + B, preparación de rotacion.R
centrar <- function(m) m - rowMeans(m)
panel <- c("g001", "g002", "g003")
V <- lapply(list(A = A, B = B), function(X) { k <- filtrar_baja_expresion(X$cont); centrar(vst_cohorte(X$cont[k, ])) })
x <- rbind(t(V$A[panel, ]), t(V$B[panel, ])); y <- rep(rep(c("tumor", "normal"), each = NP), 2)
pac <- c(rep(A$pares$paciente, 2), rep(B$pares$paciente, 2))
fit <- ajustar_ridge(x, y, pac)
fR <- file.path(base, "rotacion_C.rds")
saveRDS(list(entrenamiento = c("A", "B"), prueba = "C", panel = panel, modelos = list(`principal ridge` = list(fit = fit, umbral = 0.5, genes = panel))), fR)
kC <- filtrar_baja_expresion(C$cont) | rownames(C$cont) %in% panel
VC <- centrar(vst_cohorte(C$cont[kC, ]))
pC <- predecir_ridge(fit, t(VC[panel, ]))
R7 <- data.table(version = "principal", clasificador = "ridge", archivo = colnames(C$cont), probabilidad = pC)
f7 <- file.path(base, "R7.tsv"); fwrite(R7, f7, sep = "\t")
R7b <- copy(R7)[1, probabilidad := probabilidad + 0.01]; f7b <- file.path(base, "R7b.tsv"); fwrite(R7b, f7b, sep = "\t")
lee <- function(d, n) tryCatch(fread(file.path(d, "tablas", n)), error = function(e) data.table())
comunes <- c("--datos", comillas(base), "--pares", comillas(fP), "--diseno", comillas(base))

cat("escala_panel.R\n")
d1 <- file.path(base, "s1"); s1 <- correr(c("--rotacion", comillas(fR), comunes, "--predicciones", comillas(f7), "--salida", comillas(d1)))
comprobar("termina sin error", estado(s1) == 0, tail(s1, 6))
C0 <- lee(d1, "C0_control.tsv"); E1 <- lee(d1, "E1_genes.tsv"); E2 <- lee(d1, "E2_puntaje.tsv"); E3 <- lee(d1, "E3_subgrupos.tsv")
comprobar("C0: IGUALES con el R7 correcto (60 muestras)", identical(C0$resultado, "IGUALES") && C0$muestras == 60, capture.output(print(C0)))
comprobar("E1: 9 filas (g001–g003 x A, B, C), sin genes fuera del panel", nrow(E1) == 9 && setequal(E1$gene, panel), capture.output(print(E1)))
comprobar("E1: d relativa de A y B entre 0,8 y 1,25; de C menor que 0,8 en los tres genes",
          all(E1[cohorte %in% c("A", "B"), d_relativa > 0.8 & d_relativa < 1.25]) && all(E1[cohorte == "C", d_relativa < 0.8]))
s <- unique(E2[, .(cohorte, separacion_media)])
comprobar("E2: separación del puntaje de C menor que la de A y la de B",
          s[cohorte == "C", separacion_media] < min(s[cohorte %in% c("A", "B"), separacion_media]), capture.output(print(s)))
e3 <- E3[cohorte == "C" & variable == "tabaquismo" & medida == "d_g001"]
comprobar("E3: en C, d de g001 menor en 'nunca' (15 pacientes) que en 'alguna vez' (15)",
          nrow(e3) == 2 && e3[valor == "nunca", valor_medio] < e3[valor == "alguna vez", valor_medio] && all(e3$pacientes == 15), capture.output(print(e3)))
comprobar("figura E4 (PNG y PDF) e informe", all(file.exists(file.path(d1, c("figuras/E4_escala.png", "figuras/E4_escala.pdf", "escala.txt")))))
d2 <- file.path(base, "s2"); s2 <- correr(c("--rotacion", comillas(fR), comunes, "--predicciones", comillas(f7b), "--salida", comillas(d2)))
comprobar("C0: DISTINTAS con un R7 alterado", estado(s2) == 0 && identical(lee(d2, "C0_control.tsv")$resultado, "DISTINTAS"))
s3 <- correr(c("--rotacion", comillas(file.path(base, "no_existe.rds")), comunes, "--salida", comillas(file.path(base, "s3"))))
comprobar("se detiene si --rotacion no existe", estado(s3) != 0, tail(s3, 3))

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

# =============================================================================
# probar_validar_funcion.R  (2026-12-11, 18:00)
# Prueba de scripts/validar_funcion.R, parte (a) --ranking, con datos inventados: cohorte "A" de 30 pares y 1100 genes;
#   g0001–g0040 suben 8 veces en el tumor (como en las otras pruebas de la selección); g0042 todo cero (no pasa el filtro).
# Esperado: termina; el orden no tiene NA ni infinitos y no tiene a g0042; al menos 36 de los 40 primeros son genes con
#   efecto y todos esos tienen estadístico positivo; el fondo = genes del filtro; la segunda corrida no recalcula; se detiene
#   si falta --pares; control con limma (11/12): columna t_limma y Spearman con el Wald >= 0,8 en los datos inventados (7).
#   --control (13/12): termina; padj NA, genes con signo distinto y 5 quintiles por estrato coinciden con el cálculo directo;
#   Jaccard de los 40 de arriba >= 0,8 (control positivo); tabla comparativa con una fila y % de padj < 0,05 igual al directo (11).
#   --gsea (13/12) con colecciones inventadas (SUBEN = 30 genes con efecto; AZAR = 30 sin efecto) y un panel de 10 genes con
#   efecto: termina; SUBEN enriquecida hacia arriba y AZAR no; SUBEN coincidente; ORA del panel en SUBEN; panel en el leading
#   edge de SUBEN (14). --vias (13/12): termina; SUBEN_PARTE (subconjunto de SUBEN) clasificada como específica contenida en SUBEN;
#   P3 de dos paneles sin genes comunes en la misma vía: Jaccard de genes 0 y de vías >= 0,5; P1 con esperado al azar > 0 y p en (0, 1] (17); matriz del calor panel x vía sin vías en cero y con las dos columnas de paneles (18); árbol con hclust y tabla G5 (19).
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_validar_funcion.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "validar_funcion.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(d, c, det = NULL) { ok <- tryCatch(isTRUE(c), error = function(e) FALSE)
  cat(if (ok) "  OK    " else "  FALLA ", d, "\n", sep = ""); if (!ok && !is.null(det)) cat("        ", paste(det, collapse = " "), "\n")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1 }
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(s) { x <- attr(s, "status"); if (is.null(x)) 0L else x }
base <- file.path(tempdir(), "prueba_validar_funcion"); unlink(base, recursive = TRUE); dir.create(base)
set.seed(1)
genes <- sprintf("g%04d", 1:1100); n <- 30; pac <- sprintf("A%02d", 1:n)
mu <- rgamma(length(genes), 2, 0.02); efecto <- ifelse(genes %in% sprintf("g%04d", 1:40), 8, 1)
fp <- exp(rnorm(n, 0, 0.3))
tum <- sapply(1:n, function(j) rnbinom(length(genes), mu = mu * efecto * fp[j], size = 10))
nor <- sapply(1:n, function(j) rnbinom(length(genes), mu = mu * fp[j], size = 10))
m <- cbind(tum, nor); rownames(m) <- genes; colnames(m) <- c(paste0(pac, "_T"), paste0(pac, "_N")); m["g0042", ] <- 0
saveRDS(list(conteos = m), file.path(base, "conteos_A.rds"))
fP <- file.path(base, "pares.tsv"); fwrite(data.table(cohorte = "A", paciente = pac, archivo_tumor = paste0(pac, "_T"), archivo_normal = paste0(pac, "_N")), fP, sep = "\t")
dS <- file.path(base, "sal")
a <- c("--ranking", "--cohorte", "A", "--datos", comillas(base), "--pares", comillas(fP), "--salida", comillas(dS))
cat("validar_funcion.R --ranking\n")
s1 <- correr(a)
comprobar("termina sin error", estado(s1) == 0, tail(s1, 5))
rk <- tryCatch(fread(file.path(dS, "ranking_A.tsv")), error = function(e) data.table()); x <- tryCatch(readRDS(file.path(dS, "ranking_A.rds")), error = function(e) NULL)
comprobar("el orden no tiene NA ni infinitos y no tiene a g0042 (todo cero)", nrow(rk) > 0 && !anyNA(rk$stat) && all(is.finite(rk$stat)) && !("g0042" %in% rk$gene), nrow(rk))
top <- rk[order(-abs(stat))][1:40]
comprobar(">= 36 de los 40 de mayor |Wald| son genes con efecto, todos con Wald positivo", sum(top$gene %in% sprintf("g%04d", 1:40)) >= 36 &&
            all(rk[gene %in% sprintf("g%04d", 1:40), stat] > 0), sum(top$gene %in% sprintf("g%04d", 1:40)))
comprobar("fondo = genes que pasan el filtro (orden + sin estadístico)", !is.null(x) && setequal(x$fondo, c(rk$gene, x$sin_estadistico)), length(x$fondo))
comprobar("control limma: columna t_limma sin NA y Spearman con el Wald >= 0,8", "t_limma" %in% names(rk) && !anyNA(rk$t_limma) &&
            cor(rk$stat, rk$t_limma, method = "spearman") >= 0.8, if ("t_limma" %in% names(rk)) cor(rk$stat, rk$t_limma, method = "spearman"))
s2 <- correr(a)
comprobar("la segunda corrida no recalcula (mismos pares)", estado(s2) == 0 && any(grepl("no se recalcula", s2)), tail(s2, 2))
s3 <- correr(c("--ranking", "--cohorte", "A", "--datos", comillas(base), "--salida", comillas(dS)))
comprobar("se detiene si falta --pares", estado(s3) != 0 && any(grepl("Faltan", s3)), tail(s3, 2))
s4 <- correr(c("--control", "--datos", comillas(base), "--pares", comillas(fP), "--salida", comillas(dS), "--extremo", "40"))
comprobar("--control termina sin error", estado(s4) == 0, tail(s4, 5))
leer_ct <- function(n) tryCatch(fread(file.path(dS, "control", "tablas", n)), error = function(e) data.table())
c0 <- leer_ct("CR0_comparacion.tsv"); c1 <- leer_ct("CR1_padj_na.tsv"); c2 <- leer_ct("CR2_spearman_estratos.tsv")
c3 <- leer_ct("CR3_extremos.tsv"); c4 <- leer_ct("CR4_signo_distinto.tsv")
ok_l <- !is.na(rk$t_limma); n_sd <- sum(sign(rk$stat[ok_l]) != sign(rk$t_limma[ok_l]))
comprobar("--control: padj NA, genes con signo distinto y 5 quintiles por estrato coinciden con el cálculo directo",
          nrow(c1) == 5 && sum(c1$padj_na) == sum(is.na(rk$padj)) && nrow(c4) == n_sd && nrow(c2) == 10 && all(table(c2$estrato) == 5),
          c(nrow(c1), sum(c1$padj_na), sum(is.na(rk$padj)), nrow(c4), n_sd, nrow(c2)))
comprobar("--control: Jaccard de los 40 de arriba >= 0,8 (control positivo)", nrow(c3) == 2 && c3[extremo == "arriba", jaccard] >= 0.8, c3$jaccard)
comprobar("--control: tabla comparativa con una fila y % de padj < 0,05 igual al directo",
          nrow(c0) == 1 && abs(c0$pct_padj_menor_0_05 - round(100 * sum(rk$padj < 0.05, na.rm = TRUE) / nrow(rk), 1)) < 1e-9, c0$pct_padj_menor_0_05)
fC <- file.path(base, "colecciones.tsv")
fwrite(data.table(coleccion = "Prueba", termino = c(rep(c("SUBEN", "AZAR"), each = 30), rep("SUBEN_PARTE", 20)),
                  gen = c(sprintf("g%04d", 1:30), sprintf("g%04d", 501:530), sprintf("g%04d", 1:20))), fC, sep = "\t")
fPan <- file.path(base, "panel.tsv"); fwrite(data.table(gene = sprintf("g%04d", 1:10)), fPan, sep = "\t")
s5 <- correr(c("--gsea", "--cohortes", "A", "--salida", comillas(dS), "--colecciones-archivo", comillas(fC), "--panel", comillas(fPan)))
comprobar("--gsea termina sin error", estado(s5) == 0, tail(s5, 8))
g1 <- tryCatch(fread(file.path(dS, "gsea_limma", "tablas", "G1_Prueba_A.tsv")), error = function(e) data.table(ID = character(), NES = numeric(), p.adjust = numeric()))
comprobar("--gsea: SUBEN enriquecida hacia arriba (FDR < 0,05, NES > 0) y AZAR no", nrow(g1[ID == "SUBEN" & p.adjust < 0.05 & NES > 0]) == 1 &&
            nrow(g1[ID == "AZAR" & p.adjust < 0.05]) == 0, g1[, paste(ID, round(NES, 2), signif(p.adjust, 2))])
g2 <- tryCatch(fread(file.path(dS, "gsea_limma", "tablas", "G2_coincidentes_Prueba.tsv")), error = function(e) data.table(ID = character()))
g4 <- tryCatch(fread(file.path(dS, "gsea_limma", "tablas", "G4_ora_Prueba_A.tsv")), error = function(e) data.table(ID = character(), p.adjust = numeric()))
g3 <- tryCatch(fread(file.path(dS, "gsea_limma", "tablas", "G3_panel_leading_edge.tsv")), error = function(e) data.table(ID = character()))
comprobar("--gsea: SUBEN coincidente, ORA del panel en SUBEN (FDR < 0,05) y panel en su leading edge",
          "SUBEN" %in% g2$ID && nrow(g4[ID == "SUBEN" & p.adjust < 0.05]) == 1 && "SUBEN" %in% g3$ID, c(nrow(g2), nrow(g4), nrow(g3)))
fPan2 <- file.path(base, "panel2.tsv"); fwrite(data.table(gene = sprintf("g%04d", 21:30)), fPan2, sep = "\t")
s6 <- correr(c("--vias", "--cohortes", "A", "--salida", comillas(dS), "--paneles", paste0("uno=", comillas(fPan)), paste0("dos=", comillas(fPan2)), "--permutaciones", "50"))
comprobar("--vias termina sin error", estado(s6) == 0, tail(s6, 8))
leer_v <- function(n) tryCatch(fread(file.path(dS, "gsea_limma", "vias", "tablas", n)), error = function(e) data.table())
v2 <- leer_v("V2_clasificacion_Prueba_A.tsv"); p3 <- leer_v("P3_paneles.tsv"); p1v <- leer_v("P1_panel_via.tsv")
comprobar("--vias: SUBEN_PARTE específica, contenida en SUBEN", nrow(v2[ruta == "SUBEN_PARTE" & tipo == "específica" & grepl("SUBEN", contenida_en)]) == 1,
          if (nrow(v2)) v2[, paste(ruta, tipo, contenida_en)] else "sin tabla")
comprobar("--vias: P3 con Jaccard de genes 0 y de vías >= 0,5; P1 con esperado al azar > 0 y p en (0, 1]",
          nrow(p3) == 1 && p3$jaccard_genes == 0 && isTRUE(p3$jaccard_vias >= 0.5) && nrow(p1v) > 0 && any(p1v$esperado_azar > 0) &&
            all(p1v$p_empirico > 0 & p1v$p_empirico <= 1), c(nrow(p3), p3$jaccard_genes, p3$jaccard_vias, nrow(p1v)))
p4 <- leer_v("P4_calor_Prueba_consenso.tsv")
comprobar("--vias: matriz del calor panel x vía sin vías en cero, con las columnas uno y dos, y figura escrita",
          nrow(p4) > 0 && all(c("uno", "dos") %in% names(p4)) && all(rowSums(p4[, .(uno, dos)] > 0) > 0) &&
            file.exists(file.path(dS, "gsea_limma", "vias", "figuras", "paneles_vias_Prueba_consenso.png")),
          if (nrow(p4)) capture.output(print(p4)) else "sin tabla")
g5 <- tryCatch(fread(file.path(dS, "gsea_limma", "tablas", "G5_arbol_Prueba_A.tsv")), error = function(e) data.table())
inf <- tryCatch(readLines(file.path(dS, "gsea_limma", "gsea.txt")), error = function(e) character())
comprobar("--gsea: árbol dibujado con hclust (informe 'ok (hclust') y tabla de grupos con todas las rutas enriquecidas",
          any(grepl("bol Prueba A: ok \\(hclust", inf)) && nrow(g5) >= 2 && all(!is.na(g5$grupo)),
          c(grep("bol Prueba", inf, value = TRUE), nrow(g5)))
cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

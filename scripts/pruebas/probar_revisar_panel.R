# =============================================================================
# probar_revisar_panel.R  (2026-12-13, 22:30)
# Prueba de scripts/revisar_panel.R (script 9) con datos inventados. Cohorte "A": 30 pares, 1100 genes; g0001–g0040 suben
#   8 veces en el tumor. Trampas armadas a propósito:
#   - g0300 no tiene efecto biológico, pero se multiplica por 6 en las muestras del grupo "Y" de la variable técnica G1;
#     en 15 pares el tumor está en "Y" y el normal en "X" (pares discordantes) -> debe salir "posible clasificador técnico".
#   - g0003 (media 500) sube en el tumor 2^(3 + 2u) con u al azar por par; la métrica pct_mito del tumor = 5 + 3u (normal 5) -> d de g0003
#     (22:10: antes 2^(3 + u) con media al azar; el ruido tapaba la asociación, rho 0,40, q 0,135: falla de la prueba, no del script)
#     (22:15: los tumores sin par no tenían ese aumento de g0003, que es del panel; con el umbral alto de los datos
#     inventados solo 3 de 5 lo superaban. Ahora usan los mismos u que los primeros 5 pares; falla de la prueba, no del script)
#     asociada a Δ de pct_mito y en la dirección que agranda la diferencia.
#   - 5 tumores sin par (con el efecto).
# Comprobaciones (14):
#   --tecnico (GDC): termina; T1 lee la alineación de la 10b; g0300 marcado con G1 y g0001 no; g0003 asociado a pct_mito
#     (q < 0,05 y agranda); la variable continua alineada sin efecto (C1) no marca a nadie (5).
#   --tecnico (Seo): termina; servidor alineada (15 pares discordantes, todos tumor "org") y serie no (nivel paciente) (7).
#   --subgrupos: termina; AUC de varones >= 0,9 y de mujeres <= 0,8 (en mujeres la probabilidad es al azar); secundaria
#     idéntica a la principal -> diferencia 0 y versiones_identicas = TRUE (10).
#   --paneles-subgrupo (2 repeticiones, mínimo 5 pares): termina; sexo con 2 repeticiones y p en (0, 1]; estadio no se corre
#     (un solo nivel) (12).
#   --sin-par: termina; sensibilidad en los sin par >= 0,8 y AUC de control en los pares >= 0,9 (14).
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_revisar_panel.R   (tarda unos minutos: --paneles-subgrupo corre S 6 veces)
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "revisar_panel.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD")
source(file.path("scripts", "funciones_seleccion.R"), encoding = "UTF-8")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(d, c, det = NULL) { ok <- tryCatch(isTRUE(c), error = function(e) FALSE)
  cat(if (ok) "  OK    " else "  FALLA ", d, "\n", sep = ""); if (!ok && !is.null(det)) cat("        ", paste(det, collapse = " "), "\n")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1 }
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(s) { x <- attr(s, "status"); if (is.null(x)) 0L else x }
leer <- function(...) tryCatch(fread(file.path(...)), error = function(e) data.table())
base <- file.path(tempdir(), "prueba_revisar_panel"); unlink(base, recursive = TRUE); dir.create(base)
dS <- file.path(base, "salida")

# ---- datos inventados
set.seed(1)
genes <- sprintf("g%04d", 1:1100); n <- 30; pac <- sprintf("A%02d", 1:n); n_sp <- 5
mu <- rgamma(length(genes), 2, 0.02); mu[genes == "g0003"] <- 500; efecto <- ifelse(genes %in% sprintf("g%04d", 1:40), 8, 1)
u <- runif(n, 0, 3)
lote_t <- c(rep("Y", 15), rep("X", 15)); lote_n <- rep("X", n)           # 15 pares discordantes (tumor Y, normal X)
sim <- function(tumor, lote, extra = 1) {
  m <- mu * (if (tumor) efecto else 1); m[genes == "g0300"] <- m[genes == "g0300"] * ifelse(lote == "Y", 6, 1)
  m[genes == "g0003"] <- m[genes == "g0003"] * extra
  rnbinom(length(genes), mu = m, size = 10)
}
ct <- sapply(1:n, function(i) sim(TRUE, lote_t[i], 2^(3 + 2 * u[i]) / 8)); cn <- sapply(1:n, function(i) sim(FALSE, lote_n[i]))
cs <- sapply(1:n_sp, function(i) sim(TRUE, "X", 2^(3 + 2 * u[i]) / 8))   # 22:15: mismo g0003 que los tumores pareados
cont <- cbind(ct, cn, cs); rownames(cont) <- genes
arch_t <- sprintf("t%02d", 1:n); arch_n <- sprintf("n%02d", 1:n); arch_s <- sprintf("s%02d", 1:n_sp)
colnames(cont) <- c(arch_t, arch_n, arch_s)
dD <- file.path(base, "datos"); dir.create(dD)
saveRDS(list(conteos = cont), file.path(dD, "conteos_A.rds"))
cont_seo <- cont; saveRDS(list(conteos = cont_seo), file.path(dD, "conteos_Seo.rds"))
fP <- file.path(base, "pares.tsv")
fwrite(rbind(data.table(cohorte = "A", paciente = pac, archivo_tumor = arch_t, archivo_normal = arch_n),
             data.table(cohorte = "Seo", paciente = pac, archivo_tumor = arch_t, archivo_normal = arch_n)), fP, sep = "\t")
fSP <- file.path(base, "sin_par.tsv")
fwrite(data.table(cohorte = "A", paciente = sprintf("S%02d", 1:n_sp), archivo = arch_s, condicion = "tumor", origen = "nunca tuvo par", en_sensibilidad = FALSE), fSP, sep = "\t")
fPan <- file.path(base, "panel.tsv"); fwrite(data.table(gene = c(sprintf("g%04d", 1:5), "g0300")), fPan, sep = "\t")
fFam <- file.path(base, "familias.tsv")
fwrite(data.table(cohorte = "A", familia = c("G1", "C1", "G2"), representante = c("lote_tecnico", "medida_continua", "otra"),
                  tipo = c("grupos", "continua", "grupos"), pares_evaluables = n, concordantes = c(15, 0, 30), discordantes = c(15, 30, 0),
                  prop_discordantes = c(0.5, NA, 0), q_min = c(0.001, 0.001, 1), alineada = c(TRUE, TRUE, FALSE)), fFam, sep = "\t")
fVal <- file.path(base, "valores.tsv")
fwrite(rbind(data.table(cohorte = "A", archivo = c(arch_t, arch_n), condicion = rep(c("tumor", "normal"), each = n), familia = "G1",
                        representante = "lote_tecnico", tipo = "grupos", valor = c(lote_t, lote_n)),
             data.table(cohorte = "A", archivo = c(arch_t, arch_n), condicion = rep(c("tumor", "normal"), each = n), familia = "C1",
                        representante = "medida_continua", tipo = "continua", valor = as.character(c(rnorm(n, 10), rnorm(n, 5))))), fVal, sep = "\t")
fMet <- file.path(base, "metricas.tsv")
met <- data.table(cohorte = "A", archivo = c(arch_t, arch_n))
for (mm in c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas", "frac_hebra2", "lecturas_totales_M",
             "genes_detectados", "pct_ribosomal", "pct_gen_top")) met[, (mm) := rnorm(2 * n, 50, 5)]
met[, pct_mito := c(5 + 3 * u, rep(5, n))]
fwrite(rbind(met, copy(met)[, cohorte := "Seo"]), fMet, sep = "\t")
fSeo <- file.path(base, "diseno_Seo.tsv")
sexo <- rep(c("male", "female"), length.out = n)
fwrite(data.table(file_id = c(arch_t, arch_n), paciente = c(pac, pac), condicion = rep(c("tumor", "normal"), each = n),
                  serie = rep(rep(c("C", "S"), length.out = n), 2), lote = "2012",
                  servidor = c(rep("org", 15), rep("eu", 15), rep("eu", n)), tanda = "tanda_01", intento = "1", relanzada = "FALSE",
                  sexo = c(sexo, sexo), edad = 60, tabaquismo = "smoker", estadio = "1A"), fSeo, sep = "\t")
fwrite(fread(fSeo)[, .(file_id, sexo, edad, tabaquismo, estadio)], file.path(dD, "diseno_A.tsv"), sep = "\t")

# ---- --tecnico (GDC)
s1 <- correr(c("--tecnico", "--cohorte", "A", "--datos", comillas(dD), "--pares", comillas(fP), "--paneles", paste0("P=", comillas(fPan)),
               "--familias", comillas(fFam), "--valores", comillas(fVal), "--metricas", comillas(fMet), "--salida", comillas(dS)))
comprobar("--tecnico termina sin error", estado(s1) == 0, tail(s1, 8))
t1 <- leer(dS, "tecnico_A", "T1_P1_variables.tsv"); t2 <- leer(dS, "tecnico_A", "T2_marcado.tsv"); t3 <- leer(dS, "tecnico_A", "T3_metricas.tsv")
comprobar("--tecnico: P1 leída de la 10b (G1 y C1 alineadas, G2 no)", nrow(t1) == 3 && identical(t1[order(familia), alineada], c(TRUE, TRUE, FALSE)), if (nrow(t1)) t1$alineada)
comprobar("--tecnico: g0300 posible clasificador técnico con G1; g0001 no",
          nrow(t2[gene == "g0300" & familia == "G1" & marcado == "posible clasificador técnico"]) == 1 &&
            nrow(t2[gene == "g0001" & marcado == "posible clasificador técnico"]) == 0, if (nrow(t2)) t2[, paste(gene, familia, marcado)])
comprobar("--tecnico: g0003 asociado a pct_mito en la dirección que agranda (q < 0,05)",
          nrow(t3[gene == "g0003" & metrica == "pct_mito" & q < 0.05 & agranda == TRUE]) == 1, if (nrow(t3)) t3[gene == "g0003" & metrica == "pct_mito"])
comprobar("--tecnico: la continua alineada sin efecto (C1) no marca a nadie", nrow(t2[familia == "C1" & marcado == "posible clasificador técnico"]) == 0,
          if (nrow(t2)) t2[familia == "C1", paste(gene, marcado)])

# ---- --tecnico (Seo)
s2 <- correr(c("--tecnico", "--cohorte", "Seo", "--datos", comillas(dD), "--pares", comillas(fP), "--paneles", paste0("P=", comillas(fPan)),
               "--diseno-seo", comillas(fSeo), "--metricas", comillas(fMet), "--salida", comillas(dS)))
comprobar("--tecnico (Seo) termina sin error", estado(s2) == 0, tail(s2, 8))
t1s <- leer(dS, "tecnico_Seo", "T1_P1_variables.tsv")
comprobar("--tecnico (Seo): servidor alineada y serie no (nivel paciente)",
          isTRUE(t1s[familia == "servidor", alineada]) && isFALSE(t1s[familia == "serie", alineada]), if (nrow(t1s)) t1s[, paste(familia, discordantes, alineada)])

# ---- --subgrupos
dR <- file.path(base, "rotacion_A"); dir.create(dR)
pacs <- sprintf("P%02d", 1:40); sx <- rep(c("male", "female"), each = 20)
pr <- c(ifelse(seq_along(pacs) <= 20, 0.9, runif(40)), ifelse(seq_along(pacs) <= 20, 0.1, runif(40)))
r7 <- data.table(paciente = rep(pacs, 2), archivo = c(paste0(pacs, "_t"), paste0(pacs, "_n")), condicion = rep(c("tumor", "normal"), each = 40),
                 probabilidad = pr, umbral = 0.5, cohorte = "A")
r7 <- rbind(copy(r7)[, `:=`(version = "principal", clasificador = "ridge")], copy(r7)[, `:=`(version = "secundaria", clasificador = "ridge")])
r7[, clase_predicha := fifelse(probabilidad >= umbral, "tumor", "normal")]
fwrite(r7, file.path(dR, "R7_predicciones.tsv"), sep = "\t")
fwrite(data.table(cohorte = "A", paciente = paste0("A|", pacs), sexo = sx, edad = rep(c(50, 70), 20), tabaquismo = "alguna vez", estadio = "I"),
       file.path(dR, "R10_clinica_armonizada.tsv"), sep = "\t")
s3 <- correr(c("--subgrupos", "--rotaciones", comillas(dR), "--bootstrap", "200", "--salida", comillas(dS)))
comprobar("--subgrupos termina sin error", estado(s3) == 0, tail(s3, 8))
g1 <- leer(dS, "subgrupos", "S1_subgrupos.tsv"); g3 <- leer(dS, "subgrupos", "S3_principal_secundaria.tsv")
comprobar("--subgrupos: AUC de varones >= 0,9 y de mujeres <= 0,8",
          isTRUE(g1[version == "principal" & variable == "sexo" & nivel == "male" & metrica == "auc", valor] >= 0.9) &&
            isTRUE(g1[version == "principal" & variable == "sexo" & nivel == "female" & metrica == "auc", valor] <= 0.8),
          if (nrow(g1)) g1[variable == "sexo" & metrica == "auc", paste(version, nivel, valor)])
comprobar("--subgrupos: secundaria idéntica -> diferencia 0 y versiones_identicas", nrow(g3) == 3 && all(g3$diferencia_secundaria_menos_principal == 0) &&
            all(g3$versiones_identicas), if (nrow(g3)) g3)

# ---- --paneles-subgrupo
s4 <- correr(c("--paneles-subgrupo", "--cohorte", "A", "--datos", comillas(dD), "--pares", comillas(fP), "--diseno", comillas(dD),
               "--variables", "sexo", "estadio", "--n-panel", "5", "--repeticiones", "2", "--min-pares", "5", "--salida", comillas(dS)))
comprobar("--paneles-subgrupo termina sin error", estado(s4) == 0, tail(s4, 8))
ps1 <- leer(dS, "paneles_subgrupo_A", "PS1_jaccard.tsv")
comprobar("--paneles-subgrupo: sexo con 2 repeticiones y p en (0, 1]; estadio no se corre",
          isTRUE(ps1[variable == "sexo", repeticiones] == 2) && isTRUE(ps1[variable == "sexo", p_empirico > 0 & p_empirico <= 1]) &&
            isTRUE(ps1[variable == "estadio", repeticiones] == 0), if (nrow(ps1)) ps1)

# ---- --sin-par: modelo de ridge armado con los pares de A (como si fuera la rotación)
keep <- filtrar_baja_expresion(cont[, c(arch_t, arch_n)])
V <- suppressMessages(vst_cohorte(cont[keep, c(arch_t, arch_n)])); gp <- sprintf("g%04d", 1:5)
x <- t(V[gp, ] - rowMeans(V[gp, ])); y <- rep(c("tumor", "normal"), each = n); pp <- c(pac, pac)
fit <- ajustar_ridge(x, y, pp); u_r <- umbral_sensibilidad(predecir_ridge(fit, x), y)
dRS <- file.path(base, "rotacion_sinpar"); dir.create(dRS)
saveRDS(list(prueba = "A", modelos = list(`principal ridge` = list(fit = fit, umbral = u_r, genes = gp))), file.path(dRS, "rotacion_A.rds"))
s5 <- correr(c("--sin-par", "--rotacion", comillas(dRS), "--datos", comillas(dD), "--pares", comillas(fP), "--tabla-sin-par", comillas(fSP),
               "--bootstrap", "200", "--salida", comillas(dS)))
comprobar("--sin-par termina sin error", estado(s5) == 0, tail(s5, 8))
sp2 <- leer(dS, "sin_par_A", "SP2_metricas.tsv")
comprobar("--sin-par: sensibilidad en los sin par >= 0,8 y AUC de control en los pares >= 0,9",
          isTRUE(sp2$sensibilidad_sin_par >= 0.8) && isTRUE(sp2$control_pares_auc >= 0.9), if (nrow(sp2)) sp2)

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

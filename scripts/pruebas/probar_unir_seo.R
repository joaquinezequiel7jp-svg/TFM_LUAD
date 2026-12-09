# =============================================================================
# probar_unir_seo.R
# Prueba de scripts/unir_seo.R con una producción inventada (6 genes, 4 pacientes):
#   P1: R1 tumor y R2 normal, reusadas (verificacion.tsv sin columna intento), servidores org y eu;
#   P2: R3 tumor verificada en el intento 2; R4 normal con FALLA y sin carpeta (falta);
#   P3: R5 tumor del lote 2011 (archivo original "S52_sequence_R1.txt.gz"), descargada como su
#       resubida ERR900005 (nota del plan); R6 normal;
#   P4: R7 tumor con carpeta pero sin verificar (tanda en curso).
#   En R3, star_genecounts.tab y fc_conteos.tsv tienen los genes en otro orden.
# Esperado: termina sin error; matriz con R1, R2, R3, R5, R6 (en ese orden) y la columna sin hebra
#   de STAR en el orden de genes_gencode_v36.tsv; resumen_star con las filas N_* de la columna sin
#   hebra y las tres sumas; diseño con lote 2011 solo en R5, corrida_descargada ERR900005, relanzada en R3,
#   reusada en R1 y R2, servidor_par "mixto" en P1; U2 = R4 y R7; U3 = R7; featureCounts con
#   columnas renombradas al run. Se detiene si: la suma de STAR no es la entrada del log; un gen es
#   distinto; falta la carpeta de una verificada; una corrida figura "ok" dos veces; una verificada
#   no está en el plan; (con el paquete digest) el sha256 no coincide.
# Corrección del 2026-12-07 (primera corrida: 3 OK, 12 FALLA): la resubida inventada se llamaba "X5" y el
#   script reconoce en la nota del plan solo nombres "ERR<número>" (como las reales, ERR318891–895):
#   ahora es ERR900005. La comprobación de featureCounts exige que la matriz exista (había dado OK sin ella).
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_unir_seo.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "unir_seo.R")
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
correr <- function(b) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT),
  "--muestras", comillas(file.path(b, "muestras")), "--produccion", comillas(file.path(b, "produccion")),
  "--diseno", comillas(file.path(b, "diseno.tsv")), "--genes", comillas(file.path(b, "genes.tsv")),
  "--salida", comillas(file.path(b, "unidos"))), stdout = TRUE, stderr = TRUE))
estado <- function(s) { a <- attr(s, "status"); if (is.null(a)) 0L else a }
debe_detenerse <- function(descripcion, b, texto) {
  s <- correr(b)
  comprobar(paste0("se detiene si ", descripcion), estado(s) != 0 && any(grepl(texto, s, fixed = TRUE)), tail(s, 5))
}
tiene_digest <- requireNamespace("digest", quietly = TRUE)
sha <- function(f) if (tiene_digest) digest::digest(file = f, algo = "sha256") else "sin_digest"

# ----------------------------------------------------------- datos inventados ----
GENES <- sprintf("ENSG%011d.1", 1:6)
set.seed(9)
armar <- function(b) {
  unlink(b, recursive = TRUE); dir.create(file.path(b, "produccion", "reusadas"), recursive = TRUE)
  dir.create(file.path(b, "produccion", "tandas", "t1"), recursive = TRUE)
  fwrite(data.table(gene_id = GENES, gene_name = paste0("G", 1:6), gene_type = "protein_coding"),
         file.path(b, "genes.tsv"), sep = "\t")
  dis <- data.table(run = paste0("R", 1:7), paciente = c("P1", "P1", "P2", "P2", "P3", "P3", "P4"),
                    condicion = c("tumor", "normal", "tumor", "normal", "tumor", "normal", "tumor"),
                    serie = c("C", "C", "S", "S", "S", "S", "S"), pareado = c(rep("si", 6), "no"),
                    age_at_diagnosis = c(60, 60, 70, 70, 76, 76, 50), gender = c("male", "male", "female", "female", "male", "male", "female"),
                    smoking_status = "smoker", Stage = "1A", fastq_en_ENA = c("si", "si", "si", "si", "no", "si", "si"),
                    archivo_original = c("LC_C1_cRNA_sequence_R1.txt.gz", "LC_C1_nRNA_sequence_R1.txt.gz", "LC_S9_cRNA_sequence_R1.txt.gz",
                                         "LC_S9_nRNA_sequence_R1.txt.gz", "S52_sequence_R1.txt.gz", "LC_S1_nRNA_sequence_R1.txt.gz",
                                         "LC_S7_cRNA_sequence_R1.txt.gz"))
  fwrite(dis, file.path(b, "diseno.tsv"), sep = "\t")
  plan <- data.table(run = dis$run, corrida_a_descargar = dis$run, tanda = c("reusadas", "reusadas", "t1", "t1", "lote_2011", "lote_2011", "t2"),
                     servidor = "eu", origen = c("reusada", "reusada", rep("produccion", 5)), estado = "listo",
                     nota = c(rep("", 4), "resubida declarada: ERR900005", "", ""))
  fwrite(plan, file.path(b, "produccion", "plan_produccion.tsv"), sep = "\t")
  fwrite(data.table(corrida = c("R1", "R2"), servidor = c("org", "eu"), invocacion = c("i1", "i2"), resultado = "ok",
                    control_singleton_21_11 = "no aplica", detalle = ""), file.path(b, "produccion", "reusadas", "verificacion.tsv"), sep = "\t")
  fwrite(data.table(corrida = c("R3", "R4", "ERR900005", "R6"), servidor = "eu", invocacion = c("i3", "i4", "i5", "i5"),
                    intento = c(2, 1, 1, 1), resultado = c("ok", "FALLA", "ok", "ok"), detalle = ""),
         file.path(b, "produccion", "tandas", "t1", "verificacion.tsv"), sep = "\t")
  esperado <- list()
  for (e in c("R1", "R2", "R3", "ERR900005", "R6", "R7")) {
    d <- file.path(b, "muestras", e); dir.create(d, recursive = TRUE)
    u <- rpois(6, 500); f1 <- rpois(6, 250); s2 <- rpois(6, 250)
    a <- 100; m <- 200; amb <- 30; total <- 10000
    nf <- function(g) total - a - m - amb - sum(g)
    orden <- if (e == "R3") 6:1 else 1:6
    st <- data.table(V1 = c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous", GENES[orden]),
                     V2 = c(a, m, nf(u), amb, u[orden]), V3 = c(a, m, nf(f1), amb, f1[orden]), V4 = c(a, m, nf(s2), amb, s2[orden]))
    fwrite(st, file.path(d, "star_genecounts.tab"), sep = "\t", col.names = FALSE)
    writeLines(c("                          Number of input reads |\t10000", "                      Average input read length |\t202"),
               file.path(d, "star_log.txt"))
    fc <- data.table(Geneid = GENES[orden], x = (u + 1L)[orden]); setnames(fc, "x", e)
    fwrite(fc, file.path(d, "fc_conteos.tsv"), sep = "\t")
    fwrite(data.table(archivo = c("star_genecounts.tab", "star_log.txt", "fc_conteos.tsv"), origen = "inventado",
                      sha256 = sapply(file.path(d, c("star_genecounts.tab", "star_log.txt", "fc_conteos.tsv")), sha)),
           file.path(d, "origen.tsv"), sep = "\t")
    esperado[[e]] <- list(u = u, f1 = f1, s2 = s2, n = c(a, m, nf(u), amb))
  }
  invisible(esperado)
}
rehacer_origen <- function(d) fwrite(data.table(archivo = c("star_genecounts.tab", "star_log.txt", "fc_conteos.tsv"), origen = "inventado",
                                                sha256 = sapply(file.path(d, c("star_genecounts.tab", "star_log.txt", "fc_conteos.tsv")), sha)),
                                     file.path(d, "origen.tsv"), sep = "\t")

base <- file.path(tempdir(), "prueba_unir_seo")
esp <- armar(base)

# ------------------------------------------------------------------ pruebas ----
cat("Corrida normal\n")
s <- correr(base)
comprobar("termina sin error", estado(s) == 0, tail(s, 10))
U <- file.path(base, "unidos")
obj <- tryCatch(readRDS(file.path(U, "conteos_Seo.rds")), error = function(e) NULL)
X <- obj$conteos
comprobar("matriz con R1, R2, R3, R5, R6 y los genes en el orden del archivo de genes",
          identical(colnames(X), c("R1", "R2", "R3", "R5", "R6")) && identical(rownames(X), GENES), dimnames(X))
comprobar("matriz = columna sin hebra de STAR (R3 reordenada; R5 desde la carpeta ERR900005), entera",
          is.integer(X) && all(X[, "R3"] == esp$R3$u) && all(X[, "R5"] == esp$ERR900005$u) && all(X[, "R1"] == esp$R1$u), X)
res <- tryCatch(fread(file.path(U, "resumen_star_Seo.tsv")), error = function(e) data.table())
comprobar("resumen_star: N_* de la columna sin hebra y las tres sumas (R3)",
          nrow(res) == 5 && res[file_id == "R3", N_noFeature] == esp$R3$n[3] && res[file_id == "R3", suma_unstranded] == sum(esp$R3$u) &&
            res[file_id == "R3", suma_stranded_first] == sum(esp$R3$f1) && res[file_id == "R3", suma_stranded_second] == sum(esp$R3$s2) &&
            all(c("file_id", "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous", "suma_unstranded",
                  "suma_stranded_first", "suma_stranded_second") %in% names(res)), res)
d <- tryCatch(fread(file.path(U, "diseno_Seo.tsv")), error = function(e) data.table())
comprobar("diseño: lote 2011 solo en R5; corrida_descargada ERR900005; file_id = run",
          identical(d$lote, c(2012L, 2012L, 2012L, 2011L, 2012L)) && d[file_id == "R5", corrida_descargada] == "ERR900005" &&
            identical(d$file_id, d$run), d[, .(file_id, run, corrida_descargada, lote)])
comprobar("diseño: relanzada solo R3, reusada R1 y R2, servidor_par mixto en P1 y eu en P2",
          identical(d$relanzada, c(FALSE, FALSE, TRUE, FALSE, FALSE)) && identical(d$reusada, c(TRUE, TRUE, FALSE, FALSE, FALSE)) &&
            all(d[paciente == "P1", servidor_par] == "mixto") && d[paciente == "P2", servidor_par] == "eu",
          d[, .(file_id, relanzada, reusada, servidor, servidor_par)])
u2 <- tryCatch(fread(file.path(U, "tablas", "U2_corridas_faltantes.tsv")), error = function(e) data.table())
u3 <- tryCatch(fread(file.path(U, "tablas", "U3_carpetas_sin_verificar.tsv")), error = function(e) data.table())
comprobar("U2 = R4 y R7 (faltan); U3 = carpeta R7 (sin verificar, no entra)",
          setequal(u2$run, c("R4", "R7")) && identical(u3$carpeta, "R7"), list(u2, u3))
fc <- tryCatch(readRDS(file.path(U, "conteos_featurecounts_Seo.rds"))$conteos, error = function(e) NULL)
comprobar("featureCounts: columnas = run y valores en el orden de los genes",
          is.matrix(fc) && identical(colnames(fc), c("R1", "R2", "R3", "R5", "R6")) && all(fc[, "R3"] == esp$R3$u + 1L), fc)
u4 <- tryCatch(fread(file.path(U, "tablas", "U4_resumen.tsv")), error = function(e) data.table())
comprobar("U4: 5 corridas, 4 en par completo (P1 y P3)",
          u4[serie == "total", corridas] == 5 && u4[serie == "total", corridas_en_par_completo] == 4, u4)

cat("\nControles que detienen\n")
b2 <- file.path(tempdir(), "prueba_unir_seo_2")
armar(b2); l <- file.path(b2, "muestras", "R6", "star_log.txt")
writeLines(c("                          Number of input reads |\t9999"), l); rehacer_origen(dirname(l))
debe_detenerse("la suma de STAR no es el Number of input reads", b2, "no es el Number of input reads")
armar(b2); f <- file.path(b2, "muestras", "R2", "star_genecounts.tab")
t <- fread(f, header = FALSE); t$V1[5] <- "ENSG99999999999.1"; fwrite(t, f, sep = "\t", col.names = FALSE); rehacer_origen(dirname(f))
debe_detenerse("un gen de STAR no es del archivo de genes", b2, "los genes de star_genecounts.tab no son")
armar(b2); unlink(file.path(b2, "muestras", "R6"), recursive = TRUE)
debe_detenerse("falta la carpeta de una corrida verificada", b2, "La corrida verificada R6 no tiene")
armar(b2); dir.create(file.path(b2, "produccion", "tandas", "t9"))
fwrite(data.table(corrida = "R3", servidor = "org", invocacion = "i9", intento = 1, resultado = "ok", detalle = ""),
       file.path(b2, "produccion", "tandas", "t9", "verificacion.tsv"), sep = "\t")
debe_detenerse("una corrida figura \"ok\" dos veces", b2, "figura \"ok\" más de una vez")
armar(b2)
fwrite(data.table(corrida = c("R3", "Z1"), servidor = "eu", invocacion = "i3", intento = 1, resultado = "ok", detalle = ""),
       file.path(b2, "produccion", "tandas", "t1", "verificacion.tsv"), sep = "\t")
debe_detenerse("una corrida verificada no está en el plan", b2, "no está en el plan: Z1")
if (tiene_digest) {
  armar(b2); cat("x\n", file = file.path(b2, "muestras", "R1", "fc_conteos.tsv"), append = TRUE)
  debe_detenerse("el sha256 no coincide con origen.tsv", b2, "el sha256 de fc_conteos.tsv no coincide")
} else cat("  (sin el paquete digest no se prueba el sha256; la corrida real lo informa como \"no comprobado\")\n")

cat(sprintf("\nResultado: %d OK, %d FALLA\n", n_ok, n_falla))

# =============================================================================
# probar_relacionar_metadatos_qc.R
# Prueba de scripts/relacionar_metadatos_qc.R con datos inventados (30 archivos)
# en los que se sabe qué campo explica la métrica técnica y cuál no:
#
#   cases.0.samples.0.preservation_method  6 archivos "FFPE" con ~60 % sin gen,
#                                          el resto "OCT" con ~5 %  -> debe quedar 1.º
#   cases.0.samples.0.vial_del_codigo_de_muestra       la misma partición (B vs A)  -> misma familia
#   bam.cases.0.samples.0.preservation_method  copia del BAM            -> misma familia
#   bam.analysis.metadata.read_groups.0.sequencing_center  3 centros al azar,
#                                          sin relación con las métricas -> eta2_H bajo
#   cases.0.samples.0.lote_chico           3 archivos con genes_detectados muy alto (A = 1),
#                                          pero eta2_H moderado por ser un grupo chico
#   cases.0.samples.0.mitad                dos mitades de 15 con un corrimiento en pct_asignadas
#                                          (A < 1, eta2_H mayor que el del lote chico)
#                                          -> el lote chico tiene que quedar ANTES en el informe
#   cases.0.samples.0.sample_id            un valor por archivo          -> no evaluable
#   bam.analysis.metadata.read_groups.0.platform  constante              -> no evaluable
#   cases.0.samples.0.rara                 un valor que aparece 2 veces  -> se junta en "(otros)"
#   condición: los 6 FFPE son todos tumores y el resto es 6 tumores / 18 normales
#              -> FFPE "confundido con la condición"; las mitades no
# Escenario B: las métricas no tienen un archivo de los metadatos -> se detiene.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_relacionar_metadatos_qc.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

SCRIPT <- file.path("scripts", "relacionar_metadatos_qc.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- isTRUE(condicion)
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", detalle, "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}
correr <- function(meta, qc, salida) {
  out <- suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), "--metadatos", comillas(meta), "--qc", comillas(qc),
                                             "--salida", comillas(salida), "--proyectos", "TCGA-LUAD"),
                                  stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

set.seed(2)
n <- 30
f <- sprintf("f%02d", 1:n)
ffpe <- seq_len(n) > 24                                     # los 6 últimos
pres <- ifelse(ffpe, "FFPE", "OCT")
centro <- sample(c("UNC", "BCGSC", "BI"), n, replace = TRUE)
rara <- c("X", "X", rep(c("Y", "Z"), 14))                    # "X" aparece 2 veces -> "(otros)" chico -> fuera
lote <- c(rep("X", 3), rep("Y", n - 3))                      # 3 archivos con genes_detectados muy alto
mitad <- rep(c("a", "b"), each = n / 2)                      # dos mitades; la "b" con pct_asignadas mayor

base <- file.path(tempdir(), "prueba_relacion"); unlink(base, recursive = TRUE)
dM <- file.path(base, "metadatos"); dQ <- file.path(base, "qc"); dir.create(dM, recursive = TRUE); dir.create(dQ)
cr <- data.table(file_id = f, `cases.0.samples.0.preservation_method` = pres,
                 `cases.0.samples.0.vial_del_codigo_de_muestra` = ifelse(ffpe, "B", "A"),
                 `cases.0.samples.0.sample_id` = paste0("id", 1:n), `cases.0.samples.0.rara` = rara,
                 `cases.0.samples.0.lote_chico` = lote, `cases.0.samples.0.mitad` = mitad)
bam <- data.table(file_id = f, bam_id = paste0("b", 1:n), `bam.cases.0.samples.0.preservation_method` = pres,
                  `bam.analysis.metadata.read_groups.0.sequencing_center` = centro,
                  `bam.analysis.metadata.read_groups.0.platform` = "Illumina")
campos <- data.table(campo = c(names(cr)[-1], names(bam)[-(1:2)]),
                     etapa = c("2_muestra", "2_muestra", "2_muestra", "2_muestra", "2_muestra", "2_muestra",
                               "5_libreria_secuenciacion", "5_libreria_secuenciacion", "5_libreria_secuenciacion"))
# Condición: los 6 FFPE son todos tumores; el resto, 6 tumores y 18 normales -> FFPE confundido con la condición
cond <- ifelse(ffpe, "tumor", rep(c("normal", "normal", "normal", "tumor"), length.out = n))
M <- data.table(file_id = f, cohorte = "TCGA-LUAD", condicion = cond,
                pct_sin_gen = ifelse(ffpe, rnorm(n, 60, 4), rnorm(n, 5, 1)),
                pct_asignadas = rnorm(n, 70, 3) + ifelse(mitad == "b", 6, 0),
                genes_detectados = ifelse(lote == "X", 45000, rnorm(n, 33000, 1500)))
fwrite(cr, file.path(dM, "crudo_archivos_TCGA-LUAD.tsv"), sep = "\t")
fwrite(bam, file.path(dM, "crudo_bam_TCGA-LUAD.tsv"), sep = "\t")
fwrite(campos, file.path(dM, "campos_TCGA-LUAD.tsv"), sep = "\t")
fwrite(M, file.path(dQ, "capa1b_metricas_por_archivo.tsv"), sep = "\t")

cat("\nEscenario A: un campo explica la métrica y otro no\n")
sA <- file.path(base, "salida_A")
r <- correr(dM, dQ, sA)
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  rel <- fread(file.path(sA, "relacion_TCGA-LUAD.tsv")); fam <- fread(file.path(sA, "familias_TCGA-LUAD.tsv"))
  primero <- rel[1]
  comprobar("la familia que más explica es la de preservation_method, en pct_sin_gen",
            grepl("preservation_method", primero$campos) && primero$metrica == "pct_sin_gen",
            paste(primero$representante, primero$metrica))
  # Con 6 vs 24 archivos perfectamente separados, el eta2_H máximo posible es ~0,46
  comprobar("su eta2_H es alto (> 0,4) y su A = 1 (grupo FFPE)", primero$eta2_H > 0.4 && primero$A == 1 && primero$grupo_extremo == "FFPE",
            paste(primero$eta2_H, primero$A, primero$grupo_extremo))
  f_pres <- fam[campo == "cases.0.samples.0.preservation_method", familia]
  comprobar("vial_del_codigo_de_muestra y la copia del BAM quedan en la misma familia que preservation_method",
            all(fam[campo %in% c("cases.0.samples.0.vial_del_codigo_de_muestra", "bam.cases.0.samples.0.preservation_method"), familia] == f_pres))
  f_cen <- fam[campo == "bam.analysis.metadata.read_groups.0.sequencing_center", familia]
  comprobar("sequencing_center (al azar) tiene eta2_H bajo en pct_sin_gen (< 0,2)",
            rel[familia == f_cen & metrica == "pct_sin_gen", eta2_H] < 0.2,
            rel[familia == f_cen & metrica == "pct_sin_gen", eta2_H])
  f_lote <- fam[campo == "cases.0.samples.0.lote_chico", familia]; f_mit <- fam[campo == "cases.0.samples.0.mitad", familia]
  lote <- rel[familia == f_lote & metrica == "genes_detectados"]; mit <- rel[familia == f_mit & metrica == "pct_asignadas"]
  comprobar("lote chico: grupo extremo 'X' (n=3) con A = 1 en genes_detectados",
            lote$grupo_extremo == "X" && lote$n_grupo_extremo == 3 && lote$A == 1, paste(lote$grupo_extremo, lote$A))
  comprobar("mitades: A alto pero menor que 1 en pct_asignadas (0,75-0,99)", mit$A > 0.75 && mit$A < 1 || mit$A < 0.25 && mit$A > 0, mit$A)
  comprobar("eta2_H del lote chico MENOR que el de las mitades (el problema de eta2_H)", lote$eta2_H < mit$eta2_H,
            paste(lote$eta2_H, mit$eta2_H))
  comprobar("sample_id (un valor por archivo) no es evaluable", !"cases.0.samples.0.sample_id" %in% fam$campo)
  comprobar("platform (constante) no es evaluable", !"bam.analysis.metadata.read_groups.0.platform" %in% fam$campo)
  comprobar("'rara': el valor que aparece 2 veces queda fuera; se comparan 2 grupos",
            rel[familia == fam[campo == "cases.0.samples.0.rara", familia] & metrica == "pct_sin_gen", grupos == 2 & n == 28])
  comprobar("FFPE: 6 tumores / 0 normales en el grupo, marcado como confundido con la condición",
            primero$tumores_grupo == 6 && primero$normales_grupo == 0 && isTRUE(primero$confundido),
            paste(primero$tumores_grupo, primero$normales_grupo, primero$q_condicion))
  comprobar("las mitades (sin relación con la condición) NO quedan como confundidas", !isTRUE(mit$confundido), mit$q_condicion)
  txt <- paste(readLines(file.path(sA, "relacion_metadatos_qc.txt"), encoding = "UTF-8"), collapse = "\n")
  comprobar("informe: el 1.º es preservation_method", grepl(" 1\\. [^\n]*\n    campo: cases\\.0\\.samples\\.0\\.preservation_method", txt), txt)
  comprobar("informe: muestra la mediana por grupo (FFPE más alto)", grepl("FFPE (n=6)", txt, fixed = TRUE))
  comprobar("informe: marca a FFPE como CONFUNDIDO CON LA CONDICIÓN", grepl("CONFUNDIDO CON LA CONDICIÓN", txt, fixed = TRUE) &&
              grepl("preservation_method = 'FFPE' (n=6): 6 tumores / 0 normales", txt, fixed = TRUE), txt)
  pos_lote <- regexpr("campo: cases.0.samples.0.lote_chico", txt, fixed = TRUE)
  pos_mit <- regexpr("campo: cases.0.samples.0.mitad", txt, fixed = TRUE)
  comprobar("informe: el lote chico aparece ANTES que las mitades (orden por A)", pos_lote > 0 && pos_mit > 0 && pos_lote < pos_mit,
            paste(pos_lote, pos_mit))
}

cat("\nEscenario B: a las métricas les falta un archivo\n")
dQ2 <- file.path(base, "qc_falta"); dir.create(dQ2)
fwrite(M[-1], file.path(dQ2, "capa1b_metricas_por_archivo.tsv"), sep = "\t")
r <- correr(dM, dQ2, file.path(base, "salida_B"))
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje dice que los archivos no coinciden", grepl("no coinciden", r$texto, fixed = TRUE), r$texto)

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

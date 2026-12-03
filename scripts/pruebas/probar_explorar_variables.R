# =============================================================================
# probar_explorar_variables.R
# Prueba de scripts/explorar_variables.R (parte 2: pregunta 5) con datos inventados cuyos
# resultados se conocen de antemano (calculados a mano y repetidos con un programa aparte en
# Python, fuera de R, en el entorno de Claude: scratchpad parte2/espera.py).
#
# Cohorte "TCGA-LUAD", 14 archivos que entran y 1 que no (X1, recurrente):
#   P1: T1a, T1b, T1c, N1   P2: T2a, T2b, T2c, N2   P3–P5: un tumor y un normal   P6: X1
# Campos (crudo del archivo de conteos y del BAM) y lo que se espera:
#   access (constante), file_name y bam.file_name (un valor por archivo), days_to_collection
#     (vacío), sample_id y derivada.vial (menos de 2 grupos), derivada.porcion (constante)
#   total_reads del archivo (técnica, ruta analysis) y su copia bam.total_reads (sin el prefijo,
#     "otros_archivo" = administrativa): UNA familia continua, técnica por prioridad (punto 2.1)
#   hospital y su copia del BAM: una familia, técnica, nivel paciente
#   case_id (administrativa) y diagnosis_id (clínica): misma partición que el paciente ->
#     familia clínica (prioridad), "identificador de paciente" (E12 / C3)
#   gender y su copia del BAM: clínica (E1), solo pregunta 5
#   consent_type y annotations.0.category (un valor + "(sin dato)" = 2 grupos): administrativas
#   sample_type: idéntica a la condición; percent_tumor_nuclei (bajo slides: patología) tiene
#     la misma partición como grupos (tumores "(otros)", normales "(sin dato)") -> misma familia,
#     técnica por prioridad; como continua: anidada (solo hay valores en tumores)
#   specimen_type: anidada (un grupo tiene todos los normales y ningún tumor)
#   updated_datetime (bajo samples): administrativa por fecha de sistema (C2b); T5 en 2020 para que,
#     entre los tumores, no repita por azar la partición del paciente (E12 dentro de cada condición);
#     creation_datetime (bajo portions): técnica (no es fecha de sistema)
#   rna_integrity_number (12 valores): continua; aliquot_volume (3 valores): grupos y continua (V9)
#   sequencing_center (solo en el BAM, read_groups): técnica, nivel muestra
#   derivada.placa (A277, A278, 0946, 1758): técnica, nivel muestra, no es identificador
#   bam.downstream_analyses.0.workflow_type (misma partición que sequencing_center) y
#     bam.downstream_analyses.1.workflow_type (partición propia): no forman familias, motivo
#     "análisis posterior del GDC (solo en la 5)" (excepción del 02/12, opción d); sin la
#     excepción, el primero se sumaría a la familia del centro y el segundo sería una familia más
#   cases.0.samples.1.sample_id en T3, T4 y T5 (alícuota de 2 muestras): motivo "otra muestra de
#     la alícuota"; derivada.muestras_alicuota (1 / 2; grupo de 3): familia de grupos y continua,
#     técnica, nivel muestra (02/12, opción c)
#   cases.0.samples.0.pathology_report_uuid (R1 en los 3 tumores de P1, R2 en los de P2, uno propio en
#     cada otro tumor, vacío en los normales): con todos los archivos no iguala a ningún identificador;
#     entre los tumores iguala la partición del paciente -> "identificador de paciente (dentro de tumor)"
#     (E12 dentro de cada condición, 02/12, opción d)
# Totales esperados: 19 familias; técnica/ninguno 10, técnica/idéntica 1, técnica/anidada 1,
#   técnica/identificador dentro de tumor 1, patología/anidada 1, clínica/ninguno 1, clínica/identificador de paciente 1,
#   administrativa/ninguno 3. Pregunta 6, 7 y 13: técnicas 10 (+1 solo dentro de cada
#   condición); 10a: 10; 10b (nivel muestra): 9. Tabla archivo x familia: 15 familias x 14.
#   5d con el YAML vacío: "(sin tipo)" técnica 11, administrativa 3, patología 1, clínica 1.
# Parte 4 (pregunta 10), corrida 1: proporción 9 tumores / 5 normales; 10a placa 1758 (0 tumores,
#   3 normales): Fisher de dos colas p = 0,027473 (scipy, fuera de R), una sola condición; 10b: 5 pares,
#   3 usados (P3–P5), 2 excluidos (P1, P2: 8 archivos); T1a extremo (3,5) y T1b atípico (3,5) en la tabla
#   de excluidos; placa: 0 concordantes, 3 discordantes, A277 1 en el tumor y 2 en el normal, binomial
#   p = 1; RIN (12 valores, continua): Delta -0,7, -1,4, -1,5 -> 3 menores, mediana -1,4, Wilcoxon
#   p = 0,18145 (aproximación normal con corrección de continuidad, calculada fuera de R); aliquot_volume
#   (3 valores) no entra como continua; 10c: 0 alineadas.
#   Corrida 3 (N5 no entra; P5 tumor sin par): 10d edad A (con par > sin par) = 0 (4 con par: 60, 65,
#   70, 55; sin par: 75); P1 y P2 en la tabla de pacientes con varios tumores.
# Parte 5 (pregunta 13), corrida 1. PCA inventadas (pct de variación: PC1 50 %, los demás 5 %):
#   todos: PC1 = pct_sin_gen + 100 x tumor -> Spearman estratificado = 1, R2 sin estratificar 0,161;
#   tumores: PC1 = pct_sin_gen (rho = 1, fracción 1); PC3 = placa (A277 30–32, A278 20–22, 0946 10–12):
#   eta2_H = (7,2 - 2) / 6 = 0,8667 y color = 1 (A de A277 = 1); en la vía (ii) pct_sin_gen con
#   ponderado >= 50 y primera del voraz; 13d: 50 genes en PC1 de tumores, el primero G1 (peso 0,9).
# Corridas con error (C5 y controles): tipo de otro rol; campo del YAML inexistente; tipo no
#   declarado; archivo del inventario que no está en el crudo; etapa distinta de campos_<p>.tsv.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_explorar_variables.R
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# =============================================================================

suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "explorar_variables.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- tryCatch(isTRUE(condicion), error = function(e) FALSE)   # una tabla sin la fila esperada cuenta como FALLA
  detalle <- tryCatch(detalle, error = function(e) conditionMessage(e))
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", paste(detalle, collapse = " "), "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}

# ----------------------------------------------------------- datos inventados ----
ids <- c("T1a", "T1b", "T1c", "N1", "T2a", "T2b", "T2c", "N2", "T3", "N3", "T4", "N4", "T5", "N5", "X1")
paciente <- c("P1", "P1", "P1", "P1", "P2", "P2", "P2", "P2", "P3", "P3", "P4", "P4", "P5", "P5", "P6")
condicion <- c("tumor", "tumor", "tumor", "normal", "tumor", "tumor", "tumor", "normal", "tumor", "normal", "tumor", "normal", "tumor", "normal", "otro")
crudo <- data.table(file_id = ids)
crudo[["access"]] <- c("open", "open", "open", "open", "open", "open", "open", "open", "open", "open", "open", "open", "open", "open", "open")
crudo[["file_name"]] <- c("T1a.tsv", "T1b.tsv", "T1c.tsv", "N1.tsv", "T2a.tsv", "T2b.tsv", "T2c.tsv", "N2.tsv", "T3.tsv", "N3.tsv", "T4.tsv", "N4.tsv", "T5.tsv", "N5.tsv", "X1.tsv")
crudo[["analysis.input_files.0.total_reads"]] <- c("50100000", "51100000", "52100000", "53100000", "54100000", "55100000", "56100000", "57100000", "58100000", "59100000", "60100000", "61100000", "62100000", "63100000", "64100000")
crudo[["cases.0.case_id"]] <- c("case-P1", "case-P1", "case-P1", "case-P1", "case-P2", "case-P2", "case-P2", "case-P2", "case-P3", "case-P3", "case-P4", "case-P4", "case-P5", "case-P5", "case-P6")
crudo[["cases.0.diagnoses.0.diagnosis_id"]] <- c("diag-P1", "diag-P1", "diag-P1", "diag-P1", "diag-P2", "diag-P2", "diag-P2", "diag-P2", "diag-P3", "diag-P3", "diag-P4", "diag-P4", "diag-P5", "diag-P5", "diag-P6")
crudo[["cases.0.demographic.gender"]] <- c("female", "female", "female", "female", "male", "male", "male", "male", "female", "female", "male", "male", "male", "male", "male")
crudo[["cases.0.consent_type"]] <- c("Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Informed Consent", "Consent by Death", "Consent by Death", "Consent by Death", "Consent by Death", "Consent by Death")
crudo[["annotations.0.category"]] <- c("", "", "", "", "Prior malignancy", "Prior malignancy", "Prior malignancy", "Prior malignancy", "", "", "", "", "", "", "")
crudo[["cases.0.tissue_source_site.code"]] <- c("44", "44", "44", "44", "44", "44", "44", "44", "MN", "MN", "MN", "MN", "MN", "MN", "MN")
crudo[["cases.0.samples.0.sample_type"]] <- c("Primary Tumor", "Primary Tumor", "Primary Tumor", "Solid Tissue Normal", "Primary Tumor", "Primary Tumor", "Primary Tumor", "Solid Tissue Normal", "Primary Tumor", "Solid Tissue Normal", "Primary Tumor", "Solid Tissue Normal", "Primary Tumor", "Solid Tissue Normal", "Recurrent Tumor")
crudo[["cases.0.samples.0.specimen_type"]] <- c("A", "A", "A", "C", "A", "A", "B", "C", "B", "C", "B", "C", "B", "C", "A")
crudo[["cases.0.samples.0.sample_id"]] <- c("S1", "S1", "S_T1c", "S_N1", "S_T2a", "S_T2b", "S_T2c", "S_N2", "S_T3", "S_N3", "S_T4", "S_N4", "S_T5", "S_N5", "S_X1")
crudo[["cases.0.samples.1.sample_id"]] <- c("", "", "", "", "", "", "", "", "S_T3b", "", "S_T4b", "", "S_T5b", "", "")
crudo[["cases.0.samples.0.days_to_collection"]] <- c("", "", "", "", "", "", "", "", "", "", "", "", "", "", "")
crudo[["cases.0.samples.0.updated_datetime"]] <- c("2019-05-01T00:00:00", "2019-05-01T00:00:00", "2019-05-01T00:00:00", "2019-05-01T00:00:00", "2020-05-01T00:00:00", "2020-05-01T00:00:00", "2020-05-01T00:00:00", "2019-05-01T00:00:00", "2021-05-01T00:00:00", "2020-05-01T00:00:00", "2021-05-01T00:00:00", "2020-05-01T00:00:00", "2020-05-01T00:00:00", "2021-05-01T00:00:00", "2021-05-01T00:00:00")
crudo[["cases.0.samples.0.portions.0.creation_datetime"]] <- c("1290000000", "1290001000", "1290002000", "1290003000", "1290004000", "1290005000", "1290006000", "1290007000", "1290008000", "1290009000", "1290010000", "1290011000", "1290012000", "1290013000", "1290014000")
crudo[["cases.0.samples.0.portions.0.analytes.0.rna_integrity_number"]] <- c("7.1", "7.4", "6.9", "8.2", "7.8", "6.5", "7.0", "8.4", "7.3", "8.0", "6.8", "8.2", "7.1", "8.6", "5.0")
crudo[["cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_volume"]] <- c("13", "13", "13", "20", "13", "13", "13", "20", "20", "30", "20", "30", "20", "30", "13")
crudo[["cases.0.samples.0.pathology_report_uuid"]] <- c("R1", "R1", "R1", "", "R2", "R2", "R2", "", "R3", "", "R4", "", "R5", "", "R6")
crudo[["cases.0.samples.0.portions.0.slides.0.percent_tumor_nuclei"]] <- c("70", "80", "65", "", "90", "75", "60", "", "85", "", "55", "", "95", "", "50")
bam <- data.table(bam_id = paste0("bam_", ids), file_id = ids)
bam[["bam.total_reads"]] <- c("50100000", "51100000", "52100000", "53100000", "54100000", "55100000", "56100000", "57100000", "58100000", "59100000", "60100000", "61100000", "62100000", "63100000", "64100000")
bam[["bam.cases.0.tissue_source_site.code"]] <- c("44", "44", "44", "44", "44", "44", "44", "44", "MN", "MN", "MN", "MN", "MN", "MN", "MN")
bam[["bam.cases.0.demographic.gender"]] <- c("female", "female", "female", "female", "male", "male", "male", "male", "female", "female", "male", "male", "male", "male", "male")
bam[["bam.analysis.metadata.read_groups.0.sequencing_center"]] <- c("UNC", "UNC", "UNC", "UNC", "UNC", "BCM", "BCM", "UNC", "BCM", "BCM", "BCM", "BCM", "BCM", "BCM", "BCM")
bam[["bam.downstream_analyses.0.workflow_type"]] <- c("Arriba", "Arriba", "Arriba", "Arriba", "Arriba", "STAR - Counts", "STAR - Counts", "Arriba", "STAR - Counts", "STAR - Counts", "STAR - Counts", "STAR - Counts", "STAR - Counts", "STAR - Counts", "STAR - Counts")
bam[["bam.downstream_analyses.1.workflow_type"]] <- c("HTSeq - Counts", "HTSeq - Counts", "HTSeq - Counts", "HTSeq - Counts", "HTSeq - Counts", "HTSeq - Counts", "HTSeq - Counts", "STAR-Fusion", "STAR-Fusion", "STAR-Fusion", "STAR-Fusion", "STAR-Fusion", "STAR-Fusion", "STAR-Fusion", "STAR-Fusion")
bam[["bam.file_name"]] <- c("T1a.bam", "T1b.bam", "T1c.bam", "N1.bam", "T2a.bam", "T2b.bam", "T2c.bam", "N2.bam", "T3.bam", "N3.bam", "T4.bam", "N4.bam", "T5.bam", "N5.bam", "X1.bam")
alicuota <- c("TCGA-44-0001-01A-01R-A277-07", "TCGA-44-0001-01A-01R-A278-07", "TCGA-44-0001-01B-01R-0946-07", "TCGA-44-0001-11A-01R-1758-07", "TCGA-44-0002-01A-01R-A277-07", "TCGA-44-0002-01A-01R-A278-07", "TCGA-44-0002-01B-01R-0946-07", "TCGA-44-0002-11A-01R-1758-07", "TCGA-55-0003-01A-01R-A277-07", "TCGA-55-0003-11A-01R-1758-07", "TCGA-55-0004-01A-01R-A278-07", "TCGA-55-0004-11A-01R-A277-07", "TCGA-55-0005-01A-01R-0946-07", "TCGA-55-0005-11A-01R-A277-07", "TCGA-55-0006-02A-01R-A277-07")
campos_tsv <- data.table(
  campo = c("access", "file_name", "analysis.input_files.0.total_reads", "cases.0.case_id", "cases.0.diagnoses.0.diagnosis_id",
            "cases.0.demographic.gender", "cases.0.consent_type", "annotations.0.category", "cases.0.tissue_source_site.code",
            "cases.0.samples.0.sample_type", "cases.0.samples.0.specimen_type", "cases.0.samples.0.sample_id",
            "cases.0.samples.1.sample_id",
            "cases.0.samples.0.days_to_collection", "cases.0.samples.0.updated_datetime",
            "cases.0.samples.0.portions.0.creation_datetime", "cases.0.samples.0.portions.0.analytes.0.rna_integrity_number",
            "cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_volume",
            "cases.0.samples.0.portions.0.slides.0.percent_tumor_nuclei", "cases.0.samples.0.pathology_report_uuid", "bam.total_reads",
            "bam.cases.0.tissue_source_site.code", "bam.cases.0.demographic.gender",
            "bam.analysis.metadata.read_groups.0.sequencing_center", "bam.downstream_analyses.0.workflow_type",
            "bam.downstream_analyses.1.workflow_type", "bam.file_name"),
  etapa = c("otros_archivo", "otros_archivo", "6_procesamiento", "otros_archivo", "clinica", "clinica", "otros_archivo",
            "otros_archivo", "1_origen_hospital", "2_muestra", "2_muestra", "2_muestra", "2_muestra", "2_muestra", "2_muestra",
            "3_porcion", "4_extraccion", "4_extraccion", "3_porcion", "2_muestra", rep("5_libreria_secuenciacion", 7)))

# Parte 3 (preguntas 6 y 7): métricas inventadas (4base y 2b del script 2) y clínica de diseño.
#   pct_sin_gen: extremo (2,5 y 3,5) en los 5 archivos de la placa A277 (T1a, T2a, T3, N4, N5) y
#   valores altos solo en ellos (60–64; el resto 4–12). Esperado (calculado a mano, hipergeométrica):
#   placa A277, umbral 3,5: CMH exacta p = 1/84 x 1/10 = 1/840; Fisher todos 1/C(14,5) = 1/2002;
#   tumores 1/C(9,3) = 1/84; normales 1/C(5,2) = 1/10; señalado en 6b. A de van Elteren = 1.
#   pct_asignadas = 10 x RIN: Spearman estratificado de la familia del RIN = 1. Sin extremos.
#   specimen_type (anidada): sin CMH; Fisher dentro de los tumores sí.
clin_dis <- data.table(file_id = ids,
  sexo = c("female", "female", "female", "female", "male", "male", "male", "male", "female", "female", "male", "male", "male", "male", "male"),
  edad_diagnostico = c(60, 60, 60, 60, 65, 65, 65, 65, 70, 70, 55, 55, 75, 75, 80),
  tabaquismo = c(rep("Never", 4), rep("Current", 4), "Never", "Never", rep("Current", 5)),
  estadio = c(rep("Stage I", 8), rep("Stage II", 7)))
sin_gen <- c(60, 5, 6, 7, 61, 8, 9, 10, 62, 11, 12, 63, 4, 64, 13)
rin <- c(7.1, 7.4, 6.9, 8.2, 7.8, 6.5, 7.0, 8.4, 7.3, 8.0, 6.8, 8.2, 7.1, 8.6, 5.0)
a277 <- c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE)
met2b <- data.table(cohorte = "TCGA-LUAD", archivo = ids, entra = ifelse(condicion == "otro", "no", "si"),
                    pct_asignadas = 10 * rin, pct_sin_gen = sin_gen, pct_sin_mapear = 1:15, pct_multimapeo = 15:1,
                    pct_ambiguas = (1:15) %% 4, frac_hebra2 = 0.5, lecturas_totales_M = 40 + (1:15),
                    genes_detectados = 30000 + 7 * (1:15), pct_mito = (1:15) %% 3, pct_ribosomal = (1:15) %% 5,
                    pct_gen_top = 1 + (1:15) %% 2)
ext_de <- function(metrica, extremo) data.table(cohorte = "TCGA-LUAD", archivo = ids, condicion = condicion,
  entra = ifelse(condicion == "otro", "no", "si"), metrica = metrica, usa_mad_doble = FALSE,
  `extremo_2.5` = extremo, `extremo_3.5` = extremo, `extremo_5` = FALSE,
  `extremo_doble_2.5` = NA, `extremo_doble_3.5` = NA, `extremo_doble_5` = NA)
ext4 <- rbind(ext_de("pct_sin_gen", a277), ext_de("pct_asignadas", FALSE))

# PCA inventadas (pregunta 13)
set.seed(7)
entra_i <- condicion != "otro"
placa_val <- c(T1a = 30, T1b = 20, T1c = 10, T2a = 31, T2b = 21, T2c = 11, T3 = 32, T4 = 22, T5 = 12)
pca_de <- function(sel, conj, pc1, pc3 = NULL) {
  d <- data.table(cohorte = "TCGA-LUAD", archivo = ids[sel], paciente = paciente[sel], condicion = condicion[sel], conjunto = conj)
  for (k in 1:10) set(d, j = paste0("PC", k), value = rnorm(sum(sel)))
  d[, PC1 := pc1]; if (!is.null(pc3)) d[, PC3 := pc3]; d
}
pca_pun <- rbind(pca_de(entra_i, "todos", sin_gen[entra_i] + 100 * (condicion[entra_i] == "tumor")),
                 pca_de(condicion == "tumor", "tumores", sin_gen[condicion == "tumor"], unname(placa_val[ids[condicion == "tumor"]])),
                 pca_de(condicion == "normal", "normales", sin_gen[condicion == "normal"]))
pca_var <- rbindlist(lapply(c("todos", "tumores", "normales"), function(cj)
  data.table(cohorte = "TCGA-LUAD", conjunto = cj, eje = paste0("PC", 1:10), pct_variacion = c(50, rep(5, 9)))))
pca_var[, pct_acumulado := cumsum(pct_variacion), by = conjunto]
pca_pesos <- data.table(gene_id = sprintf("ENSG%011d", 1:60), gene_name = paste0("G", 1:60))
for (k in 1:10) set(pca_pesos, j = paste0("PC", k), value = round(runif(60, -0.5, 0.5), 4))
pca_pesos[1, PC1 := 0.9]

base <- file.path(tempdir(), "prueba_variables"); unlink(base, recursive = TRUE)
dT <- file.path(base, "metricas_tablas"); dM <- file.path(base, "metadatos"); dD <- file.path(base, "diseno"); dir.create(dM, recursive = TRUE); dir.create(dD)
dE <- file.path(base, "expresion")
escribir_todo <- function(cr = crudo, bm = bam, ct = campos_tsv, inv_extra = NULL, no_entra = NULL) {
  fwrite(cr, file.path(dM, "crudo_archivos_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(bm, file.path(dM, "crudo_bam_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(ct, file.path(dM, "campos_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(cbind(data.table(file_id = ids, alicuota = alicuota), clin_dis[, -1]), file.path(dD, "diseno_TCGA-LUAD.tsv"), sep = "\t")
  dir.create(dT, showWarnings = FALSE)
  fwrite(ext4, file.path(dT, "4base_extremos_por_archivo.tsv"), sep = "\t")
  fwrite(met2b, file.path(dT, "2b_metricas_por_archivo.tsv"), sep = "\t")
  inv <- data.table(cohorte = "TCGA-LUAD", archivo = ids, paciente = paciente, condicion = condicion,
                    entra = ifelse(condicion == "otro", "no", "si"))
  if (!is.null(inv_extra)) inv <- rbind(inv, inv_extra)
  if (!is.null(no_entra)) inv[archivo %in% no_entra, entra := "no"]
  dir.create(dE, showWarnings = FALSE)
  fwrite(data.table(cohorte = "TCGA-LUAD", archivo = ids, `atipico_spearman_2.5` = ids == "T1b",
                    `atipico_spearman_3.5` = ids == "T1b", `atipico_spearman_5` = FALSE), file.path(dE, "4atipico_por_archivo.tsv"), sep = "\t")
  fwrite(pca_pun, file.path(dE, "13base_pca_puntajes.tsv"), sep = "\t")
  fwrite(pca_var, file.path(dE, "13base_pca_varianza.tsv"), sep = "\t")
  for (cj in c("todos", "tumores", "normales")) fwrite(pca_pesos, file.path(dE, sprintf("13base_pca_pesos_TCGA-LUAD_%s.tsv", cj)), sep = "\t")
  fwrite(inv, file.path(base, "inventario.tsv"), sep = "\t")
}
# Cada YAML va a un archivo propio (tipos_1.yaml, tipos_2.yaml, ...): si todos usaran el mismo
# nombre, un YAML escrito después pisaría a uno guardado antes (p. ej., el vacío de las dos
# últimas corridas de error).
n_yaml <- 0L
escribir_yaml <- function(texto) {
  n_yaml <<- n_yaml + 1L
  r <- file.path(base, sprintf("tipos_%d.yaml", n_yaml)); writeLines(texto, r); r
}
correr <- function(salida, tipos) {
  a <- c(comillas(SCRIPT), "--metadatos", comillas(dM), "--inventario", comillas(file.path(base, "inventario.tsv")),
         "--diseno", comillas(dD), "--metricas", comillas(dT), "--expresion", comillas(dE), "--salida", comillas(salida), "--tipos", comillas(tipos), "--proyectos", "TCGA-LUAD")
  out <- suppressWarnings(system2(RSCRIPT, a, stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}
leer <- function(salida, nombre) fread(file.path(salida, "tablas", nombre), na.strings = c("", "NA"))

# ------------------------------------------------- corrida 1: YAML vacío (V5) ----
cat("Corrida 1: datos correctos, YAML vacío\n")
escribir_todo()
y_vacio <- escribir_yaml(c("tipos: {}", "familias: {}"))
s1 <- file.path(base, "salida1"); r1 <- correr(s1, y_vacio)
comprobar("termina sin error", r1$estado == 0, r1$texto)
if (r1$estado == 0) {
  F <- leer(s1, "5c_familias.tsv"); B <- leer(s1, "5b_campos.tsv")
  comprobar("19 familias", nrow(F) == 19, paste("hay", nrow(F)))
  cuenta <- F[, .N, by = .(rol, motivo_exclusion)]
  esperado <- data.table(rol = c("tecnica", "tecnica", "tecnica", "tecnica", "patologia", "clinica", "clinica", "administrativa"),
                         motivo_exclusion = c("ninguno", "idéntica a la condición", "anidada en la condición",
                                              "identificador de paciente (dentro de tumor)",
                                              "anidada en la condición", "ninguno", "identificador de paciente", "ninguno"),
                         N = c(10L, 1L, 1L, 1L, 1L, 1L, 1L, 3L))
  m <- merge(esperado, cuenta, by = c("rol", "motivo_exclusion"), all = TRUE, suffixes = c("_esp", "_obs"))
  comprobar("familias por rol y motivo (capas 1 y 2)", nrow(m) == 8 && all(m$N_esp == m$N_obs, na.rm = FALSE),
            capture.output(print(m)))
  fam_de <- function(cn, col = "familia_grupos") B[campo == cn][[col]]
  ft <- F[familia == fam_de("analysis.input_files.0.total_reads", "familia_continua")]
  comprobar("total_reads y bam.total_reads: una familia continua, técnica por prioridad (2.1, 2.2)",
            nrow(ft) == 1 && ft$n_campos == 2 && ft$rol == "tecnica" && grepl("prioridad", ft$motivo_rol) &&
              B[campo == "bam.total_reads"]$rol == "administrativa", ft$motivo_rol)
  fh <- F[familia == fam_de("cases.0.tissue_source_site.code")]
  comprobar("hospital y su copia del BAM: una familia técnica de nivel paciente",
            fh$n_campos == 2 && fh$rol == "tecnica" && fh$nivel == "paciente" && fh$motivo_exclusion == "ninguno")
  fi <- F[familia == fam_de("cases.0.case_id")]
  comprobar("case_id y diagnosis_id: identificador de paciente, familia clínica por prioridad",
            fi$n_campos == 2 && fi$motivo_exclusion == "identificador de paciente" && fi$rol == "clinica")
  fp <- F[familia == fam_de("derivada.placa")]
  comprobar("placa derivada: técnica, nivel muestra, 4 grupos, no es identificador",
            fp$rol == "tecnica" && fp$nivel == "muestra" && fp$n_grupos == 4 && fp$motivo_exclusion == "ninguno" &&
              B[campo == "derivada.placa"]$etapa == "4_extraccion")
  fs <- F[familia == fam_de("cases.0.samples.0.sample_type")]
  comprobar("sample_type idéntica a la condición; percent_tumor_nuclei en la misma familia de grupos",
            fs$motivo_exclusion == "idéntica a la condición" && fs$n_campos == 2 &&
              fam_de("cases.0.samples.0.portions.0.slides.0.percent_tumor_nuclei") == fs$familia)
  fn <- F[familia == fam_de("cases.0.samples.0.portions.0.slides.0.percent_tumor_nuclei", "familia_continua")]
  comprobar("percent_tumor_nuclei como continua: patología (slides) y anidada",
            fn$rol == "patologia" && fn$motivo_exclusion == "anidada en la condición")
  comprobar("specimen_type: anidada en la condición",
            F[familia == fam_de("cases.0.samples.0.specimen_type")]$motivo_exclusion == "anidada en la condición")
  comprobar("updated_datetime: administrativa por fecha de sistema; creation_datetime: técnica",
            B[campo == "cases.0.samples.0.updated_datetime"]$rol == "administrativa" &&
              grepl("fecha de sistema", B[campo == "cases.0.samples.0.updated_datetime"]$motivo_rol) &&
              B[campo == "cases.0.samples.0.portions.0.creation_datetime"]$rol == "tecnica")
  comprobar("gender y su copia del BAM: clínica (E1)",
            F[familia == fam_de("cases.0.demographic.gender")]$rol == "clinica" &&
              B[campo == "bam.cases.0.demographic.gender"]$rol == "clinica")
  fa <- F[familia == fam_de("annotations.0.category")]
  comprobar("annotations.0.category (un valor + sin dato): familia administrativa de 2 grupos",
            nrow(fa) == 1 && fa$rol == "administrativa" && fa$n_grupos == 2)
  comprobar("aliquot_volume (3 valores): familia de grupos y familia continua (V9)",
            !is.na(fam_de("cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_volume")) &&
              !is.na(fam_de("cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_volume", "familia_continua")) &&
              is.na(fam_de("cases.0.samples.0.portions.0.analytes.0.rna_integrity_number")))
  mot <- setNames(B$motivo_exclusion, B$campo)
  comprobar("campos sin familia: vacío, constante, un valor por archivo, menos de 2 grupos",
            mot[["cases.0.samples.0.days_to_collection"]] == "vacio" && mot[["access"]] == "constante" &&
              mot[["derivada.porcion"]] == "constante" && mot[["file_name"]] == "un valor distinto por archivo" &&
              mot[["bam.file_name"]] == "un valor distinto por archivo" &&
              startsWith(mot[["cases.0.samples.0.sample_id"]], "menos de 2 grupos") &&
              startsWith(mot[["derivada.vial"]], "menos de 2 grupos"))
  comprobar("downstream_analyses: sin familia, motivo 'análisis posterior del GDC'; el centro queda solo en su familia",
            mot[["bam.downstream_analyses.0.workflow_type"]] == "análisis posterior del GDC (solo en la 5)" &&
              mot[["bam.downstream_analyses.1.workflow_type"]] == "análisis posterior del GDC (solo en la 5)" &&
              is.na(fam_de("bam.downstream_analyses.0.workflow_type")) &&
              is.na(fam_de("bam.downstream_analyses.1.workflow_type")) &&
              F[familia == fam_de("bam.analysis.metadata.read_groups.0.sequencing_center")]$n_campos == 1,
            c(mot[["bam.downstream_analyses.0.workflow_type"]], mot[["bam.downstream_analyses.1.workflow_type"]]))
  fm <- F[familia == fam_de("derivada.muestras_alicuota")]
  comprobar("samples.1: motivo 'otra muestra de la alícuota'; derivada.muestras_alicuota: técnica, muestra, grupos y continua",
            mot[["cases.0.samples.1.sample_id"]] == "otra muestra de la alícuota (solo en la 5)" &&
              nrow(fm) == 1 && fm$rol == "tecnica" && fm$nivel == "muestra" && fm$n_grupos == 2 && fm$grupo_mas_chico == 3 &&
              !is.na(fam_de("derivada.muestras_alicuota", "familia_continua")), mot[["cases.0.samples.1.sample_id"]])
  P <- leer(s1, "5a_familias_por_pregunta.tsv")
  g <- function(preg, bl, col) P[pregunta == preg & bloque == bl][[col]]
  comprobar("pregunta 6, 7 y 13: técnicas 10 (+1 solo dentro), patología 0 (+1), administrativas 3; 10a 10; 10b 9",
            g("6, 7 y 13", "técnico", "todas") == 10 && g("6, 7 y 13", "técnico", "solo_dentro") == 1 &&
              g("6, 7 y 13", "patología", "todas") == 0 && g("6, 7 y 13", "patología", "solo_dentro") == 1 &&
              g("6, 7 y 13", "administrativo", "todas") == 3 && g("10a", "técnico", "todas") == 10 &&
              g("10b (vía iii)", "técnico", "todas") == 9, capture.output(print(P)))
  AF <- leer(s1, "14base_archivo_por_familia.tsv")
  comprobar("archivo x familia: 15 familias x 14 archivos, sin X1 ni la clínica",
            nrow(AF) == 210 && uniqueN(AF$familia) == 15 && !"X1" %in% AF$archivo && uniqueN(AF$archivo) == 14,
            paste(nrow(AF), "filas"))
  D <- leer(s1, "5d_disponibilidad.tsv")
  st <- D[tipo == "(sin tipo)"]
  comprobar("5d con el YAML vacío: (sin tipo) técnica 11, administrativa 3, patología 1, clínica 1",
            nrow(st) == 4 && st[rol == "tecnica"][["TCGA-LUAD"]] == 11 && st[rol == "administrativa"][["TCGA-LUAD"]] == 3 &&
              st[rol == "patologia"][["TCGA-LUAD"]] == 1 && st[rol == "clinica"][["TCGA-LUAD"]] == 1,
            capture.output(print(D)))
  # ---- parte 3: preguntas 6 y 7
  T6 <- leer(s1, "6a_concentracion_extremos.tsv"); T6b <- leer(s1, "6b_grupos_senalados.tsv")
  fp_placa <- fam_de("derivada.placa")
  a6 <- T6[familia == fp_placa & grupo == "A277" & metrica == "pct_sin_gen" & umbral == 3.5 & version == "V1"]
  comprobar("6: placa A277 en pct_sin_gen (3,5): CMH 1/840, Fisher todos 1/2002, tumores 1/84, normales 1/10",
            nrow(a6) == 1 && a6$ext_grupo == 5 && a6$ext_resto == 0 && abs(a6$p_senal - 1/840) < 1e-9 &&
              abs(a6$p_todos - 1/2002) < 1e-9 && abs(a6$p_tumores - 1/84) < 1e-9 && abs(a6$p_normales - 0.1) < 1e-9,
            capture.output(print(a6[, .(ext_grupo, ext_resto, p_senal, p_todos, p_tumores, p_normales)])))
  comprobar("6b: placa A277 señalada; sin filas 'simple' (ninguna métrica asimétrica); sin filas de pct_asignadas",
            nrow(T6b[familia == fp_placa & grupo == "A277" & metrica == "pct_sin_gen"]) == 2 && !any(T6$version == "simple") &&
              !any(T6$metrica == "pct_asignadas"))
  an6 <- T6[familia == fam_de("cases.0.samples.0.specimen_type") & grupo == "A" & metrica == "pct_sin_gen" & umbral == 3.5]
  comprobar("6: specimen_type (anidada): sin CMH ni Fisher con todos; Fisher dentro de los tumores sí",
            nrow(an6) == 1 && is.na(an6$p_senal) && is.na(an6$p_todos) && !is.na(an6$p_tumores) &&
              "clínico (las 4 de diseño, V2/E2)" %in% T6$bloque)
  G7 <- leer(s1, "7a_grupos_por_metrica.tsv"); T7 <- leer(s1, "7a_familias_por_metrica.tsv")
  comprobar("7: A de van Elteren de la placa A277 en pct_sin_gen = 1",
            isTRUE(all.equal(G7[familia == fp_placa & grupo == "A277" & metrica == "pct_sin_gen"]$A_senal, 1)))
  r7 <- T7[familia == fam_de("cases.0.samples.0.portions.0.analytes.0.rna_integrity_number", "familia_continua") & metrica == "pct_asignadas"]
  comprobar("7: Spearman estratificado RIN contra pct_asignadas (= 10 x RIN) = 1; 11 métricas por familia",
            nrow(r7) == 1 && abs(r7$efecto_senal - 1) < 1e-9 && uniqueN(T7$metrica) == 11, r7$efecto_senal)
  # ---- parte 4: pregunta 10
  Pp <- leer(s1, "10a_proporcion_cohorte.tsv"); A10 <- leer(s1, "10a_grupos_condicion.tsv")
  a1758 <- A10[familia == fp_placa & grupo == "1758"]
  comprobar("10a: 9 tumores y 5 normales; placa 1758: 0 tumores, 3 normales, una sola condición, Fisher p = 0,027473",
            Pp$tumores == 9 && Pp$normales == 5 && nrow(a1758) == 1 && a1758$tumores == 0 && a1758$normales == 3 &&
              isTRUE(a1758$una_condicion) && abs(a1758$p - 0.0274725275) < 1e-6, capture.output(print(a1758)))
  U <- leer(s1, "10b_pares_usados.tsv"); X <- leer(s1, "10b_pares_excluidos.tsv")
  comprobar("10b (V4): 5 pares, 3 usados, 2 excluidos; 8 archivos excluidos; T1a extremo 3,5, T1b atípico 3,5",
            U$pares_totales == 5 && U$pares_usados == 3 && U$pares_excluidos == 2 && nrow(X) == 8 &&
              setequal(unique(X$paciente), c("P1", "P2")) && isTRUE(X[archivo == "T1a"]$extremo_destino_3.5) &&
              isTRUE(as.logical(X[archivo == "T1b"]$atipico_3.5)) && !isTRUE(as.logical(X[archivo == "T1a"]$atipico_3.5)),
            capture.output(print(U)))
  BF <- leer(s1, "10b_familias.tsv"); BG <- leer(s1, "10b_grupos.tsv")
  bp <- BF[familia == fp_placa]; b277 <- BG[familia == fp_placa & grupo == "A277"]
  comprobar("10b placa: 0 concordantes, 3 discordantes; A277: 1 en el tumor, 2 en el normal, binomial p = 1",
            nrow(bp) == 1 && bp$concordantes == 0 && bp$discordantes == 3 && b277$disc_tumor_en_grupo == 1 &&
              b277$disc_normal_en_grupo == 2 && abs(b277$p - 1) < 1e-12, capture.output(print(b277)))
  frin <- fam_de("cases.0.samples.0.portions.0.analytes.0.rna_integrity_number", "familia_continua")
  brin <- BG[familia == frin]
  comprobar("10b RIN (E7): 3 Delta menores, mediana -1,4, Wilcoxon p = 0,18145; aliquot_volume continua fuera de la 10b",
            nrow(brin) == 1 && brin$n_menor == 3 && brin$n_mayor == 0 && abs(brin$mediana_delta + 1.4) < 1e-9 &&
              abs(brin$p - 0.1814492) < 1e-5 &&
              !fam_de("cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_volume", "familia_continua") %in% BF$familia,
            capture.output(print(brin)))
  comprobar("10c: 0 familias alineadas", leer(s1, "10c_resumen.tsv")$alineadas == 0)
  comprobar("informe: la lista de la 10d por cohorte no confunde la cohorte con la columna p",
            any(grepl("TCGA-LUAD: q < 0,05", readLines(file.path(s1, "variables.txt"), encoding = "UTF-8"))))
  # ---- parte 5: pregunta 13
  E13 <- leer(s1, "13a_ejes_por_item.tsv")
  e1 <- E13[pca == "tumores" & familia == "pct_sin_gen" & eje == "PC1"]
  e3 <- E13[pca == "tumores" & familia == fp_placa & eje == "PC3"]
  e0 <- E13[pca == "todos" & familia == "pct_sin_gen" & eje == "PC1"]
  comprobar("13a: tumores PC1 contra pct_sin_gen rho = 1; PC3 contra placa eta2_H = 0,8667 y color 1",
            nrow(e1) == 1 && abs(e1$efecto - 1) < 1e-9 && abs(e1$fraccion - 1) < 1e-9 &&
              nrow(e3) == 1 && abs(e3$fraccion - 5.2 / 6) < 1e-6 && abs(e3$color - 1) < 1e-9,
            capture.output(print(rbind(e1, e3, fill = TRUE))))
  comprobar("13a todos (V12): PC1 contra pct_sin_gen, Spearman estratificado = 1 y R2 sin estratificar 0,161",
            nrow(e0) == 1 && abs(e0$efecto - 1) < 1e-9 && abs(e0$R2 - 0.1609081) < 1e-5, capture.output(print(e0)))
  V2 <- leer(s1, "13a_via_ii.tsv"); C13 <- leer(s1, "13c_cobertura_voraz.tsv"); G13 <- leer(s1, "13d_genes_por_eje.tsv")
  comprobar("13a vía (ii) y 13c: pct_sin_gen en tumores con ponderado >= 50 y primera del voraz",
            nrow(V2[pca == "tumores" & familia == "pct_sin_gen" & ponderado >= 50]) == 1 &&
              C13[pca == "tumores" & paso == 1]$variable == "pct_sin_gen", capture.output(print(C13[pca == "tumores"])))
  g1 <- G13[pca == "tumores" & eje == "PC1"]
  comprobar("13d: 50 genes en PC1 de tumores, el primero G1; figura 13b de tumores",
            nrow(g1) == 50 && g1[puesto == 1]$gene_name == "G1" && file.exists(file.path(s1, "figuras", "13b_TCGA-LUAD_tumores.png")))
  inf <- readLines(file.path(s1, "variables.txt"), encoding = "UTF-8")
  citadas <- unique(regmatches(inf, regexpr("tablas/[A-Za-z0-9_.-]+[.]tsv", inf)))
  archivos <- file.path("tablas", list.files(file.path(s1, "tablas")))
  comprobar("cada tabla citada existe y cada archivo de tablas/ está citado",
            setequal(citadas, archivos), c("citadas sin archivo:", setdiff(citadas, archivos), "| sin citar:", setdiff(archivos, citadas)))
}

# ---------------------------------------------- corrida 2: YAML con un tipo ----
cat("Corrida 2: YAML con la placa como lote de procesamiento\n")
y_ok <- escribir_yaml(c("tipos:", "  lote_procesamiento: {rol: tecnica, descripcion: placa de las alicuotas}",
                        "familias:", "  derivada.placa: lote_procesamiento"))
s2 <- file.path(base, "salida2"); r2 <- correr(s2, y_ok)
comprobar("termina sin error", r2$estado == 0, r2$texto)
if (r2$estado == 0) {
  D2 <- leer(s2, "5d_disponibilidad.tsv")
  comprobar("5d: lote_procesamiento = derivada.placa; (sin tipo) técnica baja a 10",
            D2[tipo == "lote_procesamiento"][["TCGA-LUAD"]] == "derivada.placa" &&
              D2[tipo == "(sin tipo)" & rol == "tecnica"][["TCGA-LUAD"]] == 10, capture.output(print(D2)))
}

# ------------------------------------- corrida 3: N5 no entra (P5 tumor sin par) ----
cat("Corrida 3: N5 no entra (10d)\n")
escribir_todo(no_entra = "N5")
s3 <- file.path(base, "salida3"); r3 <- correr(s3, y_vacio)
comprobar("termina sin error", r3$estado == 0, r3$texto)
if (r3$estado == 0) {
  D10 <- leer(s3, "10d_representatividad.tsv"); V10 <- leer(s3, "10d_pacientes_varios_tumores.tsv")
  ed <- D10[familia == "clin.edad_diagnostico"]
  comprobar("10d: edad, 4 con par y 1 sin par, A (con par > sin par) = 0; P1 y P2 con varios tumores",
            nrow(ed) == 1 && ed$con_par == 4 && ed$sin_par == 1 && abs(ed$efecto) < 1e-12 &&
              setequal(V10$paciente, c("P1", "P2")) && all(V10$tiene_par), capture.output(print(ed)))
}
escribir_todo()

# ------------------------------------------------- corridas que deben detenerse ----
cat("Corridas que deben detenerse\n")
debe_detenerse <- function(descripcion, tipos, patron, preparar = NULL) {
  if (!is.null(preparar)) preparar()
  r <- correr(file.path(base, "salida_error"), tipos)
  comprobar(descripcion, r$estado != 0 && grepl(patron, r$texto), substr(r$texto, 1, 400))
  escribir_todo()
}
debe_detenerse("C5: un tipo técnico para una familia administrativa (consent_type)",
               escribir_yaml(c("tipos:", "  lote_procesamiento: {rol: tecnica}", "familias:",
                               "  cases.0.consent_type: lote_procesamiento")), "C5.*administrativa")
debe_detenerse("YAML: campo que no existe", escribir_yaml(c("tipos:", "  lote_procesamiento: {rol: tecnica}",
                                                             "familias:", "  no.existe: lote_procesamiento")), "no existe")
debe_detenerse("YAML: tipo no declarado", escribir_yaml(c("tipos: {}", "familias:", "  derivada.placa: otro_tipo")),
               "no está declarado")
debe_detenerse("archivo del inventario que no está en el crudo", y_vacio, "no están en crudo_archivos",
               function() escribir_todo(inv_extra = data.table(cohorte = "TCGA-LUAD", archivo = "Z9", paciente = "P9",
                                                                condicion = "tumor", entra = "si")))
debe_detenerse("etapa distinta de campos_<p>.tsv", y_vacio, "no coincide",
               function() { ct <- copy(campos_tsv); ct[campo == "cases.0.samples.0.sample_type", etapa := "3_porcion"]
                            escribir_todo(ct = ct) })

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

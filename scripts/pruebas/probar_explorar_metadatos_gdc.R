# =============================================================================
# probar_explorar_metadatos_gdc.R
# Prueba de scripts/explorar_metadatos_gdc.R sin internet: se arman tablas
# "crudas" inventadas con la misma forma que devuelve el GDC (columnas aplanadas
# campo.0.subcampo) y se corre el script con --desde-local. Se sabe de antemano
# en qué estado y etapa debe quedar cada campo.
#
#   campo inventado                                          etapa esperada              estado esperado
#   cases.0.tissue_source_site.code (44,44,50,50,55,55)      1_origen_hospital           agrupa
#   cases.0.samples.0.preservation_method (todo vacío)       2_muestra                   vacio
#   cases.0.samples.0.submitter_id (uno por archivo)         2_muestra                   unico_por_fila
#   cases.0.samples.0.portions.0.weight (2 valores)          3_porcion                   agrupa
#   cases.0.samples.0.portions.0.analytes.0.analyte_type     4_extraccion                constante
#   bam.analysis.metadata.read_groups.0.library_selection    5_libreria_secuenciacion    agrupa
#   bam.platform (Illumina)                                  5_libreria_secuenciacion    constante
#   analysis.workflow_type (STAR - Counts)                   6_procesamiento             constante
#   cases.0.demographic.gender                               clinica                     agrupa (no se lista)
#   Además: el archivo f6 tiene dos BAM -> "con más de un BAM: 1".
# Escenario B: falta --salida -> se detiene.
# Escenario C: el diseño tiene un archivo que el GDC no devolvió -> se detiene y lo nombra.
# Escenario D: el GDC devolvió un archivo repetido -> se detiene y lo nombra.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_explorar_metadatos_gdc.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

SCRIPT <- file.path("scripts", "explorar_metadatos_gdc.R")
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
correr <- function(args) {
  out <- suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), args), stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

base <- file.path(tempdir(), "prueba_metadatos"); unlink(base, recursive = TRUE)
dL <- file.path(base, "crudos"); sL <- file.path(base, "salida")
dir.create(dL, recursive = TRUE)

f <- paste0("f", 1:6)
cr <- data.table(file_id = f,
                 analysis.workflow_type = "STAR - Counts",
                 `analysis.input_files.0.file_id` = paste0("b", 1:6),
                 `cases.0.tissue_source_site.code` = c("44", "44", "50", "50", "55", "55"),
                 `cases.0.samples.0.preservation_method` = NA_character_,
                 `cases.0.samples.0.submitter_id` = paste0("S", 1:6),
                 `cases.0.samples.0.portions.0.weight` = c("10", "10", "10", "20", "20", "20"),
                 `cases.0.samples.0.portions.0.analytes.0.analyte_type` = "RNA",
                 `cases.0.demographic.gender` = c("female", "male", "female", "male", "female", "male"))
bam <- data.table(file_id = c(f, "f6"), bam_id = paste0("b", 1:7),
                  `bam.analysis.metadata.read_groups.0.library_selection` =
                    c("polyA", "polyA", "polyA", "polyA", "rRNA depletion", "rRNA depletion", "rRNA depletion"),
                  bam.platform = "Illumina")
fwrite(cr, file.path(dL, "crudo_archivos_TCGA-LUAD.tsv"), sep = "\t")
fwrite(bam, file.path(dL, "crudo_bam_TCGA-LUAD.tsv"), sep = "\t")

# Diseño con los mismos 6 archivos (para la validación de la respuesta)
dD <- file.path(base, "diseno_ok"); dir.create(dD)
fwrite(data.table(file_id = f), file.path(dD, "diseno_TCGA-LUAD.tsv"), sep = "\t")

cat("\nEscenario A: tablas crudas inventadas (--desde-local)\n")
r <- correr(c("--desde-local", comillas(dL), "--datos", comillas(dD), "--salida", comillas(sL), "--proyectos", "TCGA-LUAD"))
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  R <- fread(file.path(sL, "campos_TCGA-LUAD.tsv"))
  esperado <- data.table(
    campo = c("cases.0.tissue_source_site.code", "cases.0.samples.0.preservation_method", "cases.0.samples.0.submitter_id",
              "cases.0.samples.0.portions.0.weight", "cases.0.samples.0.portions.0.analytes.0.analyte_type",
              "bam.analysis.metadata.read_groups.0.library_selection", "bam.platform", "analysis.workflow_type",
              "cases.0.demographic.gender"),
    etapa = c("1_origen_hospital", "2_muestra", "2_muestra", "3_porcion", "4_extraccion",
              "5_libreria_secuenciacion", "5_libreria_secuenciacion", "6_procesamiento", "clinica"),
    estado = c("agrupa", "vacio", "unico_por_fila", "agrupa", "constante", "agrupa", "constante", "constante", "agrupa"))
  for (i in seq_len(nrow(esperado))) {
    fila <- R[campo == esperado$campo[i]]
    comprobar(sprintf("%s -> %s, %s", esperado$campo[i], esperado$etapa[i], esperado$estado[i]),
              nrow(fila) == 1 && fila$etapa == esperado$etapa[i] && fila$estado == esperado$estado[i],
              if (nrow(fila)) paste("obtenido:", fila$etapa, fila$estado) else "campo no encontrado")
  }
  comprobar("tissue_source_site: 3 valores, 100 % completos",
            R[campo == "cases.0.tissue_source_site.code", n_valores == 3 & pct_completos == 100])
  comprobar("campo sin índices: cases.samples.portions.analytes.analyte_type",
            R[campo == "cases.0.samples.0.portions.0.analytes.0.analyte_type", campo_sin_indices] ==
              "cases.samples.portions.analytes.analyte_type")
  comprobar("weight se reconoce como numérico", R[campo == "cases.0.samples.0.portions.0.weight", numerico])
  txt <- paste(readLines(file.path(sL, "metadatos_gdc.txt"), encoding = "UTF-8"), collapse = "\n")
  comprobar("informe: 1 archivo con más de un BAM", grepl("con más de un BAM: 1", txt, fixed = TRUE))
  comprobar("informe: lista library_selection entre los campos que agrupan", grepl("library_selection", txt, fixed = TRUE))
  comprobar("informe: no lista el campo clínico gender entre los técnicos", !grepl("demographic.gender", txt, fixed = TRUE))
  comprobar("informe: lista platform entre los constantes", grepl("bam.platform", txt, fixed = TRUE))
  comprobar("informe: validación correcta (6 archivos del diseño)", grepl("devolvió los 6 archivos del diseño", txt, fixed = TRUE))
  comprobar("informe: 0 archivos sin BAM", grepl("sin BAM: 0", txt, fixed = TRUE))
}

cat("\nEscenario C: el diseño tiene un archivo (f7) que el GDC no devolvió\n")
dC <- file.path(base, "diseno_falta"); dir.create(dC)
fwrite(data.table(file_id = c(f, "f7")), file.path(dC, "diseno_TCGA-LUAD.tsv"), sep = "\t")
r <- correr(c("--desde-local", comillas(dL), "--datos", comillas(dC), "--salida", comillas(file.path(base, "salida_C")),
              "--proyectos", "TCGA-LUAD"))
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje dice que falta f7", grepl("Faltan 1: f7", r$texto, fixed = TRUE), r$texto)

cat("\nEscenario D: el GDC devolvió un archivo repetido (f2)\n")
dR <- file.path(base, "crudos_rep"); dir.create(dR)
fwrite(rbind(cr, cr[file_id == "f2"]), file.path(dR, "crudo_archivos_TCGA-LUAD.tsv"), sep = "\t")
fwrite(bam, file.path(dR, "crudo_bam_TCGA-LUAD.tsv"), sep = "\t")
r <- correr(c("--desde-local", comillas(dR), "--datos", comillas(dD), "--salida", comillas(file.path(base, "salida_D")),
              "--proyectos", "TCGA-LUAD"))
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje dice que f2 está repetido", grepl("Repetidos 1: f2", r$texto, fixed = TRUE), r$texto)

cat("\nEscenario B: falta --salida\n")
r <- correr(c("--desde-local", comillas(dL)))
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje dice qué falta", grepl("Falta --salida", r$texto, fixed = TRUE), r$texto)

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

# =============================================================================
# probar_explorar_inventario.R
# Prueba de scripts/explorar_inventario.R con datos inventados en los que se sabe
# qué tiene que salir (una cohorte "TCGA-LUAD" de 15 archivos y una "Seo" de 3):
#
#   P1  tumor f1 + normal f2                      -> con par
#   P2  tumor f3 y f4 (MISMA muestra P2-01A) + normal f5
#                                                 -> con par; repetido "misma muestra";
#                                                    difieren EXACTAMENTE campo_x y campo_y
#   P3  tumor f6 (P3-01A) y f7 (P3-01B)           -> solo tumor; repetido "muestras distintas"
#   P4  normal f8                                 -> solo normal
#   P5  "Recurrent Tumor" f9 + tumor f10          -> f9 "no entra"; P5 solo tumor (no repetido)
#   P6  tumor f11 y f12 (P6-01A) y f13 (P6-01B)   -> "muestras distintas y réplica", 3 archivos, 2 muestras
#   P7  normal f14 y f15 (misma muestra, códigos que no son de TCGA, sin id de analito)
#   Nivel en que difieren (identificadores del GDC): P2 alícuota (placa distinta); P3 muestra
#       (misma placa); P6 porción, muestra, muestra; P7 "sin dato a nivel analito" (placa no disponible)
#   file_name y bam_id: un valor por archivo      -> "identificador"
#   Anotaciones (los lugares los descubre el script):
#     f1: dos (ids a1, a2; una con nivel "raro", no previsto), en annotations. y en
#         cases.0.annotations. con el mismo contenido      -> una vez cada una, "en" ambos
#     f8: id a3 con nota DISTINTA en los dos lugares        -> conflicto
#     f5: id a4 solo en cases.0.annotations.               -> se encuentra
#     f10: solo en bam.annotations., SIN annotation_id      -> se encuentra, sin_id = si
#     columna num_annotations (contiene "annotation" sin la forma lugar.N.campo)
#                                                           -> listada como no interpretada
#     total: 5 anotaciones; nivel raro avisado en el informe
#   Seo: S1 tumor y normal; S2 tumor sin FASTQ    -> S1 con par; S2 con observación
# Salidas (estructura del 2026-11-20): cada tabla citada en el informe existe en
#   tablas/ y cada archivo de tablas/ está citado; ningún .tsv suelto fuera de tablas/.
# Escenario de error: un archivo del diseño que no está en los metadatos -> se detiene.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_explorar_inventario.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "explorar_inventario.R")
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
correr <- function(datos, meta, seo, salida) {
  a <- c(comillas(SCRIPT), "--datos", comillas(datos), "--metadatos", comillas(meta),
         "--salida", comillas(salida), "--proyectos", "TCGA-LUAD")
  if (!is.null(seo)) a <- c(a, "--seo", comillas(seo))
  out <- suppressWarnings(system2(RSCRIPT, a, stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

# ----------------------------------------------------------- datos inventados ----
base <- file.path(tempdir(), "prueba_inventario"); unlink(base, recursive = TRUE)
dD <- file.path(base, "datos"); dM <- file.path(base, "meta"); dS <- file.path(base, "salida")
dir.create(dD, recursive = TRUE); dir.create(dM)

f <- sprintf("f%d", 1:10)
pac <- c("P1", "P1", "P2", "P2", "P2", "P3", "P3", "P4", "P5", "P5")
tipo <- c("Primary Tumor", "Solid Tissue Normal", "Primary Tumor", "Primary Tumor", "Solid Tissue Normal",
          "Primary Tumor", "Primary Tumor", "Solid Tissue Normal", "Recurrent Tumor", "Primary Tumor")
muestra <- c("P1-01A", "P1-11A", "P2-01A", "P2-01A", "P2-11A", "P3-01A", "P3-01B", "P4-11A", "P5-02A", "P5-01A")
# P6: tres archivos de tumor con dos códigos de muestra (P6-01A dos veces y P6-01B)
#     -> "muestras distintas y réplica"
# P7: dos archivos de normal de la misma muestra, con códigos que no son de TCGA
#     (como CPTAC) y SIN identificador de analito -> "sin dato a nivel analito";
#     placa "no disponible"
fx <- c(f, "f11", "f12", "f13", "f14", "f15")
dis <- data.table(proyecto = "TCGA-LUAD", file_id = fx, paciente = c(pac, "P6", "P6", "P6", "P7", "P7"),
                  muestras = c(muestra, "P6-01A", "P6-01A", "P6-01B", "P7-11A", "P7-11A"),
                  sample_type = c(tipo, rep("Primary Tumor", 3), rep("Solid Tissue Normal", 2)),
                  # alícuotas con código de barras de TCGA en los repetidos:
                  #   P2: misma porción y analito, otra placa -> "placa"
                  #   P3: otro vial -> "vial"
                  #   P6: f11-f12 otra porción; f11-f13 y f12-f13 otro vial
                  alicuota = c("a1", "a2", "TCGA-AA-0002-01A-01R-A001-07", "TCGA-AA-0002-01A-01R-B002-07", "a5",
                               "TCGA-AA-0003-01A-01R-A001-07", "TCGA-AA-0003-01B-02R-A001-07", "a8", "a9", "a10",
                               "TCGA-AA-0006-01A-01R-A001-07", "TCGA-AA-0006-01A-02R-A001-07", "TCGA-AA-0006-01B-01R-A001-07",
                               "CPT0000001", "CPT0000002"),
                  condicion = "x", pareado = "x")
fwrite(dis, file.path(dD, "diseno_TCGA-LUAD.tsv"), sep = "\t")

arc <- data.table(file_id = f, file_name = paste0(f, ".tsv"), access = "open",
                  campo_x = c("a", "a", "A", "B", "a", "a", "a", "a", "a", "a"),
                  campo_y = c("1", "1", "1", "2", "1", "1", "1", "1", "1", "1"),
                  `cases.0.samples.0.submitter_id` = muestra,
                  `annotations.0.entity_type` = c("case", NA, NA, NA, NA, NA, NA, "aliquot", NA, NA),
                  `annotations.0.category` = c("Prior malignancy", NA, NA, NA, NA, NA, NA, "Item flagged DNU", NA, NA),
                  `annotations.0.classification` = c("Notification", NA, NA, NA, NA, NA, NA, "Redaction", NA, NA),
                  `annotations.0.notes` = c("Nota uno", NA, NA, NA, NA, NA, NA, "Nota tres", NA, NA),
                  `annotations.1.entity_type` = c("raro", NA, NA, NA, NA, NA, NA, NA, NA, NA),
                  `annotations.1.category` = c("Otra categoria", NA, NA, NA, NA, NA, NA, NA, NA, NA),
                  `annotations.1.classification` = c("Observation", NA, NA, NA, NA, NA, NA, NA, NA, NA),
                  `annotations.1.notes` = c("Nota dos", NA, NA, NA, NA, NA, NA, NA, NA, NA),
                  `annotations.0.annotation_id` = c("a1", NA, NA, NA, NA, NA, NA, "a3", NA, NA),
                  `annotations.1.annotation_id` = c("a2", NA, NA, NA, NA, NA, NA, NA, NA, NA),
                  num_annotations = c(2, 0, 0, 0, 0, 0, 0, 1, 0, 0))   # contiene "annotation" sin la forma lugar.N.campo
arc <- rbind(arc, data.table(file_id = c("f11", "f12", "f13", "f14", "f15"), file_name = paste0("f", 11:15, ".tsv"),
                             access = "open", campo_x = "a", campo_y = "1",
                             `cases.0.samples.0.submitter_id` = c("P6-01A", "P6-01A", "P6-01B", "P7-11A", "P7-11A"),
                             num_annotations = 0), fill = TRUE)
# Identificadores del modelo de datos del GDC (muestra, porción, analito, alícuota):
#   P2 (f3, f4): misma muestra, porción y analito; otra alícuota  -> "alícuota" (placas A001/B002: distinta)
#   P3 (f6, f7): otra muestra                                    -> "muestra"  (placas A001/A001: misma)
#   P6 (f11, f12): misma muestra, otra porción -> "porción"; con f13: otra muestra -> "muestra"
#   P7 (f14, f15): misma muestra y porción, analito vacío        -> "sin dato a nivel analito"
ids <- data.table(file_id = paste0("f", 1:15),
                  s = c("s1", "s1n", "s2", "s2", "s2n", "s3a", "s3b", "s4", "s5r", "s5", "s6a", "s6a", "s6b", "s7", "s7"),
                  po = c("p1", "p1n", "p2", "p2", "p2n", "p3a", "p3b", "p4", "p5r", "p5", "p6a", "p6b", "p6c", "p7", "p7"),
                  an = c("n1", "n1n", "n2", "n2", "n2n", "n3a", "n3b", "n4", "n5r", "n5", "n6a", "n6b", "n6c", NA, NA),
                  al = paste0("q", 1:15))
arc <- arc[ids, on = "file_id"]   # conserva el orden f1..f15 (las posiciones 5 y 8 se usan abajo)
setnames(arc, c("s", "po", "an", "al"), c("cases.0.samples.0.sample_id", "cases.0.samples.0.portions.0.portion_id",
                                          "cases.0.samples.0.portions.0.analytes.0.analyte_id",
                                          "cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_id"))
# Copia "del paciente" (cases.0.annotations.*): igual a la del archivo para f1; para f8
# con OTRA nota (conflicto: mismo id a3, contenido distinto); y una anotación (id a4)
# que SOLO está en la copia del paciente, en f5.
for (campo in c("entity_type", "category", "classification", "notes", "annotation_id")) {
  for (k in 0:1) {
    v <- arc[[paste0("annotations.", k, ".", campo)]]
    if (k == 0) v[5] <- c(entity_type = "case", category = "Solo en paciente", classification = "Notification",
                          notes = "Nota cuatro", annotation_id = "a4")[campo]
    if (k == 0 && campo == "notes") v[8] <- "Nota tres (otra version)"
    arc[[paste0("cases.0.annotations.", k, ".", campo)]] <- v
  }
}
fwrite(arc, file.path(dM, "crudo_archivos_TCGA-LUAD.tsv"), sep = "\t")
# BAM: una anotación SOLO en el BAM de f10, sin annotation_id (se unifica por contenido)
bam <- data.table(bam_id = paste0("b", 1:10), file_id = f, bam.platform = "Illumina",
                  `bam.annotations.0.entity_type` = c(rep(NA, 9), "aliquot"),
                  `bam.annotations.0.category` = c(rep(NA, 9), "Solo en BAM"),
                  `bam.annotations.0.classification` = c(rep(NA, 9), "Observation"),
                  `bam.annotations.0.notes` = c(rep(NA, 9), "Nota cinco"))
bam <- rbind(bam, data.table(bam_id = paste0("b", 11:15), file_id = paste0("f", 11:15), bam.platform = "Illumina"), fill = TRUE)
fwrite(bam, file.path(dM, "crudo_bam_TCGA-LUAD.tsv"), sep = "\t")

seo <- data.table(run = c("R1", "R2", "R3"), paciente = c("S1", "S1", "S2"),
                  condicion = c("tumor", "normal", "tumor"), fastq_en_ENA = c("si", "si", "no"))
fSeo <- file.path(base, "diseno_corridas_Seo.tsv"); fwrite(seo, fSeo, sep = "\t")

# ----------------------------------------------------------------- escenario A ----
cat("Escenario A: datos correctos\n")
r <- correr(dD, dM, fSeo, dS)
comprobar("termina sin error", r$estado == 0, r$texto)
leer <- function(x) fread(file.path(dS, "tablas", x), sep = "\t", na.strings = c("", "NA"))
if (r$estado == 0) {
  inv <- leer("1b_inventario_por_archivo.tsv")
  comprobar("18 archivos en el inventario (15 + 3 de Seo)", nrow(inv) == 18)
  comprobar("f9 (Recurrent Tumor) no entra", inv[archivo == "f9", entra] == "no")
  pp <- inv[entra == "si" & cohorte == "TCGA-LUAD", .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente]
  comprobar("con par: P1 y P2", identical(sort(pp[t & n, paciente]), c("P1", "P2")))
  comprobar("P5 no figura como repetido (f9 no entra)", all(inv[paciente == "P5" & entra == "si", n_archivos_condicion] == 1))
  comprobar("Seo: S1 con par y R3 'sin FASTQ en ENA'",
            all(inv[cohorte == "Seo" & paciente == "S1", pareado] == "si") &&
              identical(inv[archivo == "R3", observacion], "sin FASTQ en ENA"))
  rp <- leer("8a_repetidos_por_paciente.tsv")
  comprobar("cuatro pacientes repetidos: P2, P3, P6 y P7", identical(sort(rp$paciente), c("P2", "P3", "P6", "P7")))
  comprobar("P6: 3 archivos de 2 muestras -> 'muestras distintas y réplica'",
            rp[paciente == "P6", tipo] == "muestras distintas y réplica" && rp[paciente == "P6", n_archivos] == 3 &&
              rp[paciente == "P6", n_muestras] == 2)
  comprobar("P2: misma muestra, 2 archivos, con par",
            rp[paciente == "P2", tipo] == "misma muestra" && rp[paciente == "P2", n_archivos] == 2 && rp[paciente == "P2", pareado] == "si")
  comprobar("P3: muestras distintas, sin par", rp[paciente == "P3", tipo] == "muestras distintas" && rp[paciente == "P3", pareado] == "no")
  pr <- leer("8a_repetidos_por_par.tsv")
  comprobar("P2: difieren en la alícuota, con distinta placa",
            identical(pr[paciente == "P2", nivel_diferencia], "alícuota") && identical(pr[paciente == "P2", misma_placa], "no"))
  comprobar("P3: difieren en la muestra, misma placa",
            identical(pr[paciente == "P3", nivel_diferencia], "muestra") && identical(pr[paciente == "P3", misma_placa], "si"))
  comprobar("P6: 3 pares (muestra, muestra, porción)",
            identical(sort(pr[paciente == "P6", nivel_diferencia]), c("muestra", "muestra", "porción")))
  comprobar("P7: sin dato a nivel analito; placa no disponible (código que no es de TCGA)",
            identical(pr[paciente == "P7", nivel_diferencia], "sin dato a nivel analito") &&
              identical(pr[paciente == "P7", misma_placa], "no disponible"))
  cd <- leer("8c_campos_distintos.tsv")
  comprobar("P2: difieren exactamente campo_x y campo_y (sin contar identificadores)",
            identical(sort(cd[paciente == "P2" & identificador == "no", campo]), c("campo_x", "campo_y")),
            paste(cd[paciente == "P2", campo], collapse = ", "))
  comprobar("P3: difiere el código de muestra",
            "cases.0.samples.0.submitter_id" %in% cd[paciente == "P3" & identificador == "no", campo])
  comprobar("file_name y bam_id marcados como identificador",
            all(c("file_name", "bam_id") %in% cd[identificador == "si", campo]))
  an <- leer("9b_anotaciones.tsv")
  comprobar("5 anotaciones (las repetidas en varios lugares se cuentan una vez)", nrow(an) == 5, paste(nrow(an), "filas"))
  comprobar("f1 'Prior malignancy' está en los dos lugares",
            an[archivo == "f1" & categoria == "Prior malignancy", en] == "annotations. y cases.0.annotations.")
  comprobar("la de f5 está solo en la copia del paciente", an[archivo == "f5", en] == "cases.0.annotations.")
  comprobar("niveles: paciente (f1), alícuota (f8) y desconocido",
            an[archivo == "f1" & categoria == "Prior malignancy", nivel] == "paciente" &&
              an[archivo == "f8", nivel] == "alícuota" && an[categoria == "Otra categoria", nivel] == "desconocido: raro")
  comprobar("la nota se conserva completa", an[archivo == "f8", nota] %in% c("Nota tres", "Nota tres (otra version)"))
  comprobar("f8 (id a3) marcada como conflicto; f1 no", an[archivo == "f8", conflicto] == "si" &&
              all(an[archivo == "f1", conflicto] == "no"))
  comprobar("la del BAM de f10: sin id, encontrada en bam.annotations.",
            an[archivo == "f10", sin_id] == "si" && an[archivo == "f10", en] == "bam.annotations.")
  inf <- paste(readLines(file.path(dS, "inventario.txt"), encoding = "UTF-8"), collapse = "\n")
  comprobar("el informe avisa el nivel no previsto", grepl("niveles de anotación no previstos: raro", inf, fixed = TRUE))
  comprobar("el informe declara que Seo no tiene anotaciones", grepl("Seo no tiene anotaciones", inf, fixed = TRUE))
  comprobar("el informe lista los lugares descubiertos, incluido el del BAM",
            grepl("Lugares de los metadatos con anotaciones", inf, fixed = TRUE) && grepl("bam.annotations.", inf, fixed = TRUE))
  comprobar("el informe avisa el conflicto", grepl("ATENCIÓN: misma anotación con contenido distinto", inf, fixed = TRUE))
  comprobar("el informe muestra el nivel en que difieren", grepl("Nivel en el que difieren", inf, fixed = TRUE))
  comprobar("el informe no corta las tablas (sin filas de tipos '<char>')", !grepl("<char>", inf, fixed = TRUE))
  comprobar("el informe lista la columna no interpretada", grepl("no interpretadas", inf, fixed = TRUE) && grepl("num_annotations", inf, fixed = TRUE))
  # (2026-11-20) Estructura de salidas: toda tabla del informe es un archivo, y al revés
  citadas <- unique(unlist(regmatches(inf, gregexpr("tablas/[A-Za-z0-9_.-]+\\.tsv", inf))))
  en_carpeta <- file.path("tablas", list.files(file.path(dS, "tablas")))
  comprobar("cada tabla citada en el informe existe en tablas/ (al menos 15)",
            length(citadas) >= 15 && all(file.exists(file.path(dS, citadas))),
            paste(setdiff(citadas, en_carpeta), collapse = ", "))
  comprobar("cada archivo de tablas/ está citado en el informe", all(en_carpeta %in% citadas),
            paste(setdiff(en_carpeta, citadas), collapse = ", "))
  comprobar("ningún .tsv suelto en la carpeta de salida (todos en tablas/)",
            !length(list.files(dS, pattern = "\\.tsv$")), paste(list.files(dS, pattern = "\\.tsv$"), collapse = ", "))
}

# ----------------------------------------------------------------- escenario B ----
cat("Escenario B: un archivo del diseño no está en los metadatos\n")
dis2 <- rbind(dis, data.table(proyecto = "TCGA-LUAD", file_id = "f99", paciente = "P9", muestras = "P9-01A", alicuota = "a99",
                              sample_type = "Primary Tumor", condicion = "tumor", pareado = "x"))
dD2 <- file.path(base, "datos2"); dir.create(dD2); fwrite(dis2, file.path(dD2, "diseno_TCGA-LUAD.tsv"), sep = "\t")
r2 <- correr(dD2, dM, NULL, file.path(base, "salida2"))
comprobar("se detiene", r2$estado != 0)
comprobar("el mensaje dice que no coinciden los archivos", grepl("no tienen los mismos archivos", r2$texto, fixed = TRUE), r2$texto)

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

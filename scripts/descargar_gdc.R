# =============================================================================
# descargar_gdc.R
# Descarga del GDC los conteos de expresión ("STAR - Counts", acceso abierto) y
# los datos clínicos de TCGA-LUAD y CPTAC-3 (adenocarcinoma de pulmón), y arma
# por proyecto: tabla de diseño por muestra, matriz de conteos y resumen de STAR.
#
# Reemplaza a scripts/descargar_gdc.py (misma lógica, en R).
#
# Todo se hace con consultas directas a la API pública del GDC (paquetes httr y
# jsonlite), sin TCGAbiolinks. Se intentó primero con TCGAbiolinks 2.38.0
# (GDCquery + GDCdownload): funcionó para TCGA-LUAD, pero GDCquery falla con
# CPTAC-3 ("objeto 'sample_type' no encontrado") porque trae todos los archivos
# del proyecto (2968, de muchos cánceres) y algunos no tienen ese campo; el
# error ocurre antes de poder filtrar. Con la API directa:
#   - se piden solo los archivos de adenocarcinoma de pulmón (el filtro por
#     órgano y enfermedad va en la misma consulta);
#   - cada paso queda explícito y es igual para las dos cohortes.
#
# Pasos por proyecto:
#   1. consultar_casos():    pacientes con sitio "Bronchus and lung" y enfermedad
#                            "Adenomas and Adenocarcinomas", con su clínica.
#   2. consultar_archivos(): archivos "STAR - Counts" (acceso abierto) de esos
#                            pacientes, con su paciente, muestras, alícuota,
#                            tipo de muestra y FFPE.
#   3. armar_diseno():       una fila por archivo + condición, pares, duplicados
#                            y clínica.
#   4. descargar():          archivos en lotes (POST /data -> .tar.gz), MD5.
#   5. armar_matriz():       matriz de conteos (columna "unstranded"), genes y
#                            resumen de STAR.
#
# Instalación (una vez, en R, con RStudio cerrado o R recién iniciado):
#   install.packages(c("httr", "jsonlite", "data.table"))
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/descargar_gdc.R --salida "<carpeta>"
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones:
#   --proyectos TCGA-LUAD CPTAC-3   (por defecto, ambos)
#   --solo-metadatos                 consulta y escribe el diseño sin descargar
#
# Salidas (en --salida, por proyecto):
#   diseno_<proyecto>.tsv            una fila por archivo (muestra secuenciada)
#   matriz_conteos_<proyecto>.tsv.gz genes x archivos, columna "unstranded"
#   conteos_<proyecto>.rds           lo mismo + diseño, para cargar rápido en R
#   genes_gencode_v36.tsv            gene_id, gene_name, gene_type
#   resumen_star_<proyecto>.tsv      líneas N_* y sumas por columna de hebra
#   archivos/<proyecto>/<file_id>.tsv  archivos originales
#   sessionInfo_descarga.txt         versiones de R y paquetes
# Recomendación: --salida fuera del repositorio (~4,3 GB).
# =============================================================================

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(data.table)
})

API <- "https://api.gdc.cancer.gov"

# Condición según sample_type del GDC (códigos de TCGA: 01 = Primary Tumor,
# 11 = Solid Tissue Normal; tabla "Sample Type Codes" del GDC).
CONDICION <- c("Primary Tumor" = "tumor", "Solid Tissue Normal" = "normal")

# ---------------------------------------------------------------- argumentos --
leer_argumentos <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  opc <- list(salida = NULL, proyectos = c("TCGA-LUAD", "CPTAC-3"), solo_metadatos = FALSE)
  i <- 1
  while (i <= length(a)) {
    if (a[i] == "--salida") { opc$salida <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--proyectos") {
      j <- i + 1; v <- character()
      while (j <= length(a) && !startsWith(a[j], "--")) { v <- c(v, a[j]); j <- j + 1 }
      opc$proyectos <- v; i <- j
    }
    else if (a[i] == "--solo-metadatos") { opc$solo_metadatos <- TRUE; i <- i + 1 }
    else stop("Argumento desconocido: ", a[i])
  }
  if (is.null(opc$salida)) stop("Falta --salida <carpeta>")
  opc
}

# ------------------------------------------------------- consulta a la API ----
# POST a la API con reintentos.
# - Consultas (destino = NULL): se pide JSON de forma explícita (format = "JSON"
#   y encabezado Accept): httr anuncia por defecto que acepta también XML, y la
#   API del GDC responde en XML. Devuelve la lista (JSON sin simplificar).
# - Descargas (destino = ruta): guarda la respuesta (un .tar.gz) en 'destino'.
pedir <- function(ruta, cuerpo, destino = NULL, intentos = 4) {
  if (is.null(destino)) cuerpo$format <- "JSON"
  for (k in seq_len(intentos)) {
    r <- tryCatch(
      if (is.null(destino))
        POST(paste0(API, ruta), body = cuerpo, encode = "json", accept_json(), timeout(600))
      else
        POST(paste0(API, ruta), body = cuerpo, encode = "json",
             write_disk(destino, overwrite = TRUE), timeout(3600)),
      error = function(e) e)
    if (!inherits(r, "error") && status_code(r) == 200) {
      if (!is.null(destino)) return(destino)
      return(fromJSON(content(r, as = "text", encoding = "UTF-8"), simplifyVector = FALSE))
    }
    if (k == intentos) stop("Falló el pedido a ", ruta,
                            if (!inherits(r, "error")) paste(" (código", status_code(r), ")"))
    message("  aviso: reintento en ", 10 * k, " s"); Sys.sleep(10 * k)
  }
}

# Filtro común: proyecto + adenocarcinoma de pulmón. 'prefijo' es "" para la
# consulta de casos y "cases." para la de archivos (los campos del paciente se
# nombran distinto según desde dónde se consulta).
filtro_luad <- function(proyecto, prefijo, extra = list()) {
  en <- function(campo, valores) list(op = "in", content = list(field = campo, value = as.list(valores)))
  list(op = "and", content = c(list(
    en(paste0(prefijo, "project.project_id"), proyecto),
    en(paste0(prefijo, "primary_site"), "Bronchus and lung"),
    en(paste0(prefijo, "disease_type"), "Adenomas and Adenocarcinomas")), extra))
}

# Casos del proyecto con sitio "Bronchus and lung" y tipo "Adenomas and
# Adenocarcinomas", con sus datos clínicos.
consultar_casos <- function(proyecto) {
  filtro <- filtro_luad(proyecto, prefijo = "")
  campos <- paste(c("case_id", "submitter_id",
                    "demographic.sex_at_birth", "demographic.gender", "demographic.race",
                    "demographic.ethnicity", "demographic.vital_status",
                    "diagnoses.age_at_diagnosis", "diagnoses.ajcc_pathologic_stage",
                    "diagnoses.primary_diagnosis", "diagnoses.tissue_or_organ_of_origin",
                    "diagnoses.diagnosis_is_primary_disease",
                    "exposures.tobacco_smoking_status", "exposures.pack_years_smoked"),
                  collapse = ",")
  r <- pedir("/cases", list(filters = filtro, fields = campos, size = 5000))
  hits <- r$data$hits
  vacio <- function(x) if (is.null(x)) NA else x
  filas <- lapply(hits, function(c) {
    dem <- if (is.null(c$demographic)) list() else c$demographic
    eleccion <- elegir_diagnostico(c$diagnoses)
    d <- eleccion$diagnostico
    exps <- if (is.null(c$exposures)) list() else c$exposures
    fumador <- NA; paquetes <- NA
    for (e in exps) {
      if (is.na(fumador) && !is.null(e$tobacco_smoking_status)) fumador <- e$tobacco_smoking_status
      if (is.na(paquetes) && !is.null(e$pack_years_smoked)) paquetes <- e$pack_years_smoked
    }
    edad <- vacio(d$age_at_diagnosis)
    data.table(
      case_id = c$case_id, paciente = c$submitter_id,
      sexo = vacio(if (!is.null(dem$sex_at_birth)) dem$sex_at_birth else dem$gender),
      raza = vacio(dem$race), etnia = vacio(dem$ethnicity), estado_vital = vacio(dem$vital_status),
      edad_diagnostico = if (is.na(edad)) NA_real_ else round(edad / 365.25, 1),  # viene en días
      estadio = vacio(d$ajcc_pathologic_stage), diagnostico = vacio(d$primary_diagnosis),
      n_diagnosticos = length(c$diagnoses), criterio_diagnostico = eleccion$criterio,
      tabaquismo = fumador, paquetes_anio = paquetes)
  })
  rbindlist(filas, fill = TRUE)
}

# Elige el diagnóstico del tumor del estudio. En TCGA, un paciente puede tener
# varios registros de diagnóstico: el del tumor primario (con estadio y edad al
# diagnóstico), registros posteriores (recidiva o progresión, con otra edad) y
# otros cánceres (p. ej., próstata). Orden de criterios:
#   1) "primario": el marcado por el GDC con diagnosis_is_primary_disease = TRUE;
#   2) "adenocarcinoma_pulmon": dice adenocarcinoma y su órgano es pulmón;
#   3) "adenocarcinoma": dice adenocarcinoma;
#   4) "primero": el primero de la lista.
# Devuelve el diagnóstico y el criterio usado (queda como columna en el diseño).
elegir_diagnostico <- function(diags) {
  if (is.null(diags) || length(diags) == 0) return(list(diagnostico = list(), criterio = "sin_diagnostico"))
  txt <- function(x) tolower(ifelse(is.null(x), "", x))
  for (d in diags)
    if (isTRUE(d$diagnosis_is_primary_disease)) return(list(diagnostico = d, criterio = "primario"))
  for (d in diags)
    if (grepl("adenocarcinoma", txt(d$primary_diagnosis)) &&
        grepl("lung|bronch", txt(d$tissue_or_organ_of_origin)))
      return(list(diagnostico = d, criterio = "adenocarcinoma_pulmon"))
  for (d in diags)
    if (grepl("adenocarcinoma", txt(d$primary_diagnosis)))
      return(list(diagnostico = d, criterio = "adenocarcinoma"))
  list(diagnostico = diags[[1]], criterio = "primero")
}

# ------------------------------------------------------------- archivos ----
# Archivos de conteo "STAR - Counts" de acceso abierto de los pacientes de
# adenocarcinoma de pulmón del proyecto. Devuelve una fila por archivo.
consultar_archivos <- function(proyecto, casos) {
  en <- function(campo, valores) list(op = "in", content = list(field = campo, value = as.list(valores)))
  filtro <- filtro_luad(proyecto, prefijo = "cases.", extra = list(
    en("data_type", "Gene Expression Quantification"),
    en("analysis.workflow_type", "STAR - Counts"),
    en("access", "open")))
  campos <- paste(c("file_id", "file_name", "file_size", "md5sum",
                    "associated_entities.entity_submitter_id",
                    "cases.case_id", "cases.submitter_id",
                    "cases.samples.submitter_id", "cases.samples.sample_type",
                    "cases.samples.is_ffpe"), collapse = ",")
  r <- pedir("/files", list(filters = filtro, fields = campos, size = 5000))
  hits <- r$data$hits
  nulo <- function(x, otro = NA) if (is.null(x)) otro else x
  filas <- lapply(hits, function(h) {
    if (length(h$cases) != 1) stop("El archivo ", h$file_id, " está asociado a ", length(h$cases), " pacientes")
    caso <- h$cases[[1]]
    muestras <- caso$samples
    # En CPTAC, una alícuota puede venir de varias muestras del mismo paciente:
    # se listan todas, separadas por ";".
    data.table(
      file_id = h$file_id, file_name = h$file_name, md5 = h$md5sum, tamano = h$file_size,
      case_id = caso$case_id, paciente = caso$submitter_id,
      alicuota = paste(vapply(h$associated_entities, function(a) nulo(a$entity_submitter_id, ""), ""), collapse = ";"),
      muestras = paste(sort(vapply(muestras, function(s) nulo(s$submitter_id, ""), "")), collapse = ";"),
      sample_type = paste(sort(unique(vapply(muestras, function(s) nulo(s$sample_type, "desconocido"), ""))), collapse = ";"),
      is_ffpe = any(vapply(muestras, function(s) isTRUE(s$is_ffpe), logical(1))))
  })
  res <- rbindlist(filas)
  # Control: todos los archivos deben ser de pacientes de la lista de casos
  fuera <- setdiff(unique(res$paciente), casos$paciente)
  if (length(fuera) > 0) warning(length(fuera), " pacientes con archivos no están en la lista de casos (p. ej., ", fuera[1], ")")
  res
}

# Tabla de diseño: una fila por archivo.
armar_diseno <- function(proyecto, res, casos) {
  tipos <- strsplit(res$sample_type, ";")
  condicion <- vapply(tipos, function(t) {
    cond <- unique(ifelse(t %in% names(CONDICION), CONDICION[t], "otro"))
    if (length(cond) == 1) cond else "mixta"
  }, character(1))
  dis <- data.table(proyecto = proyecto, res, condicion = condicion)
  # Pares y duplicados por paciente
  dis[, pareado := ifelse(all(c("tumor", "normal") %in% condicion), "si", "no"), by = paciente]
  dis[, n_archivos_paciente_condicion := .N, by = .(paciente, condicion)]
  dis[, duplicado := ifelse(n_archivos_paciente_condicion > 1, "si", "no")]
  dis <- merge(dis, casos[, !"case_id"], by = "paciente", all.x = TRUE, sort = FALSE)
  setorder(dis, paciente, condicion, file_id)
  setcolorder(dis, c("proyecto", "file_id", "file_name", "md5", "tamano", "case_id", "paciente"))
  dis
}

resumir <- function(dis, proyecto) {
  pt <- unique(dis[condicion == "tumor", paciente]); pn <- unique(dis[condicion == "normal", paciente])
  message(sprintf("  %s: %d archivos (%s); pacientes con tumor %d, con normal %d, pares %d; archivos en duplicado %d",
                  proyecto, nrow(dis), paste(names(table(dis$condicion)), table(dis$condicion), sep = "=", collapse = ", "),
                  length(pt), length(pn), length(intersect(pt, pn)), sum(dis$duplicado == "si")))
}

# ------------------------------------------------------ lectura de conteos ----
# Ruta donde se guarda cada archivo descargado.
ruta_archivo <- function(dir, proyecto, file_id) file.path(dir, proyecto, paste0(file_id, ".tsv"))

# TRUE para cada archivo que existe y cuyo MD5 coincide con el que informa el GDC.
md5_ok <- function(rutas, md5)
  vapply(seq_along(rutas), function(i) file.exists(rutas[i]) && unname(tools::md5sum(rutas[i])) == md5[i], logical(1))

# Descarga en lotes. El GDC devuelve un .tar.gz con una carpeta por archivo
# (<file_id>/<file_name>); si se pide un solo archivo, devuelve el archivo.
# Los que ya existen con el MD5 correcto no se vuelven a bajar.
descargar <- function(dis, dir, proyecto, lote = 50) {
  dir.create(file.path(dir, proyecto), recursive = TRUE, showWarnings = FALSE)
  rutas <- ruta_archivo(dir, proyecto, dis$file_id)
  ok <- md5_ok(rutas, dis$md5)
  pend <- which(!ok)
  message("  ", sum(ok), " ya descargados; ", length(pend), " pendientes")
  for (inicio in seq(1, length(pend), by = lote)) {
    if (length(pend) == 0) break
    idx <- pend[inicio:min(inicio + lote - 1, length(pend))]
    ids <- dis$file_id[idx]
    message("  lote ", (inicio - 1) %/% lote + 1, ": ", length(ids), " archivos")
    tmp <- tempfile(fileext = ".bin")
    pedir("/data", list(ids = as.list(ids)), destino = tmp)
    if (length(ids) == 1) {
      file.copy(tmp, rutas[idx], overwrite = TRUE)
    } else {
      tmpdir <- tempfile("gdc_"); dir.create(tmpdir)
      utils::untar(tmp, exdir = tmpdir)
      for (k in seq_along(ids)) {
        f <- list.files(file.path(tmpdir, ids[k]), pattern = "\\.tsv$", full.names = TRUE)
        if (length(f) == 1) file.copy(f, rutas[idx[k]], overwrite = TRUE)
      }
      unlink(tmpdir, recursive = TRUE)
    }
    unlink(tmp)
  }
  ok <- md5_ok(rutas, dis$md5)
  if (!all(ok)) stop(sum(!ok), " archivos faltan o no coinciden con su MD5 (p. ej., ", dis$file_id[which(!ok)[1]],
                     "). Volvé a correr el script: retoma lo pendiente.")
  message("  todos los archivos verificados (MD5): ", length(rutas))
}

# Lee un archivo "augmented_star_gene_counts.tsv":
#   línea 1: "# gene-model: GENCODE v36" (se saltea)
#   encabezado: gene_id gene_name gene_type unstranded stranded_first stranded_second tpm... fpkm...
#   4 filas N_unmapped, N_multimapping, N_noFeature, N_ambiguous (resumen de STAR)
#   una fila por gen (ENSG...)
leer_conteos <- function(ruta) {
  x <- fread(ruta, skip = "gene_id", sep = "\t")
  list(resumen = x[startsWith(gene_id, "N_")], genes = x[startsWith(gene_id, "ENSG")])
}

armar_matriz <- function(dis, dir_descarga, salida, proyecto) {
  rutas <- ruta_archivo(dir_descarga, proyecto, dis$file_id)

  primero <- leer_conteos(rutas[1])
  genes_ref <- primero$genes[, .(gene_id, gene_name, gene_type)]
  conteos <- matrix(0L, nrow = nrow(genes_ref), ncol = length(rutas),
                    dimnames = list(genes_ref$gene_id, dis$file_id))
  resumen <- vector("list", length(rutas))
  for (k in seq_along(rutas)) {
    x <- if (k == 1) primero else leer_conteos(rutas[k])
    if (!identical(x$genes$gene_id, genes_ref$gene_id))
      stop("El archivo ", dis$file_id[k], " tiene otra lista u orden de genes.")
    conteos[, k] <- as.integer(x$genes$unstranded)
    n <- setNames(x$resumen$unstranded, x$resumen$gene_id)
    resumen[[k]] <- data.table(file_id = dis$file_id[k], paciente = dis$paciente[k],
                               condicion = dis$condicion[k],
                               N_unmapped = n[["N_unmapped"]], N_multimapping = n[["N_multimapping"]],
                               N_noFeature = n[["N_noFeature"]], N_ambiguous = n[["N_ambiguous"]],
                               suma_unstranded = sum(x$genes$unstranded),
                               suma_stranded_first = sum(x$genes$stranded_first),
                               suma_stranded_second = sum(x$genes$stranded_second))
  }
  fwrite(data.table(gene_id = rownames(conteos), conteos),
         file.path(salida, paste0("matriz_conteos_", proyecto, ".tsv.gz")), sep = "\t", compress = "gzip")
  fwrite(genes_ref, file.path(salida, "genes_gencode_v36.tsv"), sep = "\t")
  fwrite(rbindlist(resumen), file.path(salida, paste0("resumen_star_", proyecto, ".tsv")), sep = "\t")
  saveRDS(list(conteos = conteos, diseno = dis, genes = genes_ref),
          file.path(salida, paste0("conteos_", proyecto, ".rds")))
  message(sprintf("  matriz: %d genes x %d archivos", nrow(conteos), ncol(conteos)))
}

# --------------------------------------------------------------- principal ----
main <- function() {
  opc <- leer_argumentos()
  dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
  dir_descarga <- file.path(opc$salida, "archivos")
  for (proyecto in opc$proyectos) {
    message("\n== ", proyecto, " ==")
    casos <- consultar_casos(proyecto)
    message("  casos de adenocarcinoma de pulmón: ", nrow(casos))
    res <- consultar_archivos(proyecto, casos)
    dis <- armar_diseno(proyecto, res, casos)
    fwrite(dis, file.path(opc$salida, paste0("diseno_", proyecto, ".tsv")), sep = "\t")
    resumir(dis, proyecto)
    if (opc$solo_metadatos) next
    descargar(dis, dir_descarga, proyecto)
    armar_matriz(dis, dir_descarga, opc$salida, proyecto)
  }
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_descarga.txt"))
}

main()

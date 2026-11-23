# =============================================================================
# explorar_inventario.R  (exploración v0.2, script 1)
# Responde, sin modificar ni excluir nada, tres preguntas de la exploración
# (documentacion/diseno_analisis.md §1, "Tabla única de las 13 preguntas"):
#
#   Pregunta 1. ¿Qué archivos hay, de qué pacientes y de qué tipo de muestra?
#     - Informe: por cohorte y tipo de muestra, archivos y pacientes; debajo,
#       pacientes con par, solo tumor, solo normal y con más de un archivo de la
#       misma condición. Los tipos que no son tumor primario ni normal sólido se
#       cuentan y se marcan "no entra".
#     - 1a (informe + tablas/1a_archivos_por_tipo.tsv y 1a_pacientes_por_cohorte.tsv).
#     - 1b tablas/1b_inventario_por_archivo.tsv: una fila por archivo (cohorte, archivo, paciente,
#       tipo de muestra, condición, entra, si el paciente tiene par, cuántos
#       archivos tiene de esa condición, observación). Incluye Seo (desde
#       diseno_corridas_Seo.tsv); en Seo, "observación" marca las corridas sin FASTQ en ENA.
#   Pregunta 8. ¿Qué pacientes tienen varios archivos de la misma condición, y en
#     qué difieren?  (la tabla con métricas, extremo y atípico la agrega el script 5)
#     - 8a tablas/8a_repetidos_por_paciente.tsv (+ 8a_repetidos_resumen.tsv) e informe: por cohorte y condición, cada paciente con
#       más de un archivo, cuántos tiene y de cuántas muestras, si son la MISMA
#       muestra (réplica: mismo código de muestra), MUESTRAS DISTINTAS (un archivo
#       por muestra) o MUESTRAS DISTINTAS Y RÉPLICA (más archivos que muestras),
#       y si tiene par.
#     - 8a tablas/8a_repetidos_por_par.tsv (+ 8a_nivel_diferencia_resumen.tsv) e informe: para cada par de archivos del mismo paciente,
#       el primer nivel del modelo de datos del GDC en que difieren (muestra, porción,
#       analito, alícuota; "sin dato a nivel x" si falta), y la placa derivada del
#       código de barras (solo TCGA; en otras cohortes "no disponible").
#     - 8c tablas/8c_campos_distintos.tsv: por paciente, TODOS los campos del GDC
#       (archivo de conteos y BAM de origen) cuyo valor difiere entre sus archivos.
#     - 8c tablas/8c_campos_resumen.tsv: en cuántos pacientes difiere cada campo; se
#       marca "identificador" el campo que tiene un valor distinto en cada archivo
#       de la cohorte (difiere siempre, no informa).
#   Pregunta 9. ¿Qué anotaciones del GDC tienen los pacientes y las muestras?
#     (las columnas "extremo" y "atípico" y el Fisher descriptivo los agrega el script 5)
#     - 9b tablas/9b_anotaciones.tsv: una fila por anotación y archivo, con el texto completo.
#       Los lugares se DESCUBREN (toda columna que contenga "annotation", del archivo
#       y del BAM: hoy annotations., cases.0.annotations., bam.annotations.,
#       bam.cases.0.annotations.); se unifican por annotation_id; columnas "en"
#       (lugares), "sin_id" y "conflicto". El informe lista los lugares y sus campos,
#       las columnas no interpretadas y los conflictos.
#     - 9a (informe + tablas/9a_*.tsv): archivos y pacientes anotados por categoría, clasificación y nivel
#       (paciente, muestra, alícuota; un valor desconocido se informa con su nombre
#       original), y cuántas en tumores, normales y pacientes con par. Seo no tiene
#       anotaciones del GDC: se declara.
#
# Salidas (estructura aprobada el 2026-11-20): <salida>/inventario.txt (informe) y
#   sessionInfo_inventario.txt; <salida>/tablas/ (TODA tabla del informe, con el
#   código de la salida al comienzo del nombre: 1a, 1b, 8a, 8c, 9a, 9b).
#   Antes del 2026-11-20 la tabla por archivo se llamaba inventario_archivos.tsv
#   y estaba en <salida>/ (la usa scripts/explorar_metricas.R con --inventario).
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/explorar_inventario.R --datos ../datos_gdc \
#           --metadatos resultados/metadatos_gdc --seo datos/diseno/diseno_corridas_Seo.tsv \
#           --salida resultados/exploracion/inventario
#   (en la PC del autor: "C:\Program Files\R\R-4.5.3\bin\x64\Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto, ambos); --seo es opcional.
# Entradas: <datos>/diseno_<p>.tsv (scripts/descargar_gdc.R)
#           <metadatos>/crudo_archivos_<p>.tsv y crudo_bam_<p>.tsv (scripts/explorar_metadatos_gdc.R)
# Prueba: scripts/pruebas/probar_explorar_inventario.R
# =============================================================================

source(file.path("scripts", "funciones_comunes.R"))

# ------------------------------------------------------------ argumentos ----
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, defecto = NULL, multiple = FALSE) {
  i <- which(args == paste0("--", nombre))
  if (!length(i)) return(defecto)
  fin <- i + 1
  while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]
  if (multiple) v else v[1]
}
opc <- list(datos = leer_opcion("datos"), metadatos = leer_opcion("metadatos"),
            seo = leer_opcion("seo"), salida = leer_opcion("salida"),
            proyectos = leer_opcion("proyectos", c("TCGA-LUAD", "CPTAC-3"), multiple = TRUE))
for (o in c("datos", "metadatos", "salida"))
  if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
preparar_salida(opc$salida, figuras = FALSE)   # este script no hace figuras

# Tipos de muestra que entran (decisión b del conjunto de análisis)
TIPO_ENTRA <- c("Primary Tumor" = "tumor", "Solid Tissue Normal" = "normal")
NIVEL <- c(case = "paciente", sample = "muestra", aliquot = "alícuota",
           portion = "porción", analyte = "analito")

# --------------------------------------------------------------- lectura ----
COL_DISENO <- c("file_id", "paciente", "muestras", "alicuota", "sample_type", "condicion", "pareado")
leer_cohorte <- function(p) {
  dis <- leer_tabla_validada(file.path(opc$datos, paste0("diseno_", p, ".tsv")), COL_DISENO)
  arc <- leer_tabla_validada(file.path(opc$metadatos, paste0("crudo_archivos_", p, ".tsv")), "file_id")
  bam <- leer_tabla_validada(file.path(opc$metadatos, paste0("crudo_bam_", p, ".tsv")), "file_id")
  # Control: los mismos archivos en el diseño y en los metadatos (si no, se detiene)
  solo_dis <- setdiff(dis$file_id, arc$file_id); solo_arc <- setdiff(arc$file_id, dis$file_id)
  if (length(solo_dis) || length(solo_arc))
    stop(p, ": el diseño y los metadatos no tienen los mismos archivos (solo en el diseño: ",
         length(solo_dis), "; solo en los metadatos: ", length(solo_arc), "; p. ej., ",
         c(solo_dis, solo_arc)[1], ")", call. = FALSE)
  if (anyDuplicated(dis$file_id)) stop(p, ": archivos repetidos en el diseño", call. = FALSE)
  # Metadatos completos por archivo: campos del archivo de conteos + campos del BAM
  bam <- bam[!duplicated(file_id)]
  meta <- merge(arc, bam, by = "file_id", all.x = TRUE, suffixes = c("", ".bam_dup"))
  list(diseno = dis, meta = meta)
}
datos <- setNames(lapply(opc$proyectos, leer_cohorte), opc$proyectos)

# ------------------------------------------------------------ pregunta 1 ----
inventario_gdc <- function(p, dis) {
  data.table(cohorte = p, archivo = dis$file_id, paciente = dis$paciente,
             tipo_muestra = dis$sample_type,
             condicion = ifelse(dis$sample_type %in% names(TIPO_ENTRA), unname(TIPO_ENTRA[dis$sample_type]), "otro"),
             observacion = NA_character_)
}
inv <- rbindlist(lapply(opc$proyectos, function(p) inventario_gdc(p, datos[[p]]$diseno)))
if (!is.null(opc$seo)) {
  seo <- leer_tabla_validada(opc$seo, c("run", "paciente", "condicion"))
  inv <- rbind(inv, data.table(cohorte = "Seo", archivo = seo$run, paciente = seo$paciente,
                               tipo_muestra = ifelse(seo$condicion == "tumor", "Primary Tumor",
                                                     ifelse(seo$condicion == "normal", "Solid Tissue Normal", seo$condicion)),
                               condicion = ifelse(seo$condicion %in% c("tumor", "normal"), seo$condicion, "otro"),
                               observacion = if ("fastq_en_ENA" %in% names(seo))
                                 ifelse(seo$fastq_en_ENA == "no", "sin FASTQ en ENA", NA_character_) else NA_character_))
}
inv[, entra := ifelse(condicion %in% c("tumor", "normal"), "si", "no")]
# Par y archivos por condición: se calculan solo con los archivos que entran
inv[, pareado := "no"]
inv[entra == "si", pareado := ifelse(all(c("tumor", "normal") %in% condicion), "si", "no"), by = .(cohorte, paciente)]
inv[, n_archivos_condicion := .N, by = .(cohorte, paciente, condicion)]
guardar_tabla(inv, opc$salida, "1b_inventario_por_archivo.tsv")

por_tipo <- inv[, .(archivos = .N, pacientes = uniqueN(paciente), entra = entra[1]),
                by = .(cohorte, tipo_muestra)][order(cohorte, -archivos)]
pac <- inv[entra == "si", .(tumor = any(condicion == "tumor"), normal = any(condicion == "normal"),
                            repetido = any(n_archivos_condicion > 1)), by = .(cohorte, paciente)]
por_paciente <- pac[, .(pacientes = .N, con_par = sum(tumor & normal), solo_tumor = sum(tumor & !normal),
                        solo_normal = sum(normal & !tumor), con_archivos_repetidos = sum(repetido)), by = cohorte]
guardar_tabla(por_tipo, opc$salida, "1a_archivos_por_tipo.tsv")
guardar_tabla(por_paciente, opc$salida, "1a_pacientes_por_cohorte.tsv")

# ------------------------------------------------------------ pregunta 8 ----
rep_pac <- inv[entra == "si" & n_archivos_condicion > 1 & cohorte %in% opc$proyectos]
muestra_de <- rbindlist(lapply(opc$proyectos, function(p) data.table(cohorte = p, archivo = datos[[p]]$diseno$file_id,
                                                                      muestra = datos[[p]]$diseno$muestras,
                                                                      alicuota = datos[[p]]$diseno$alicuota)))
rep_pac <- merge(rep_pac, muestra_de, by = c("cohorte", "archivo"))
# tipo: "misma muestra" (un solo código de muestra: réplica), "muestras distintas"
# (un archivo por muestra) o "muestras distintas y réplica" (más archivos que muestras)
repetidos <- rep_pac[, .(n_archivos = .N, n_muestras = uniqueN(muestra),
                         tipo = ifelse(uniqueN(muestra) == 1, "misma muestra",
                                       ifelse(.N > uniqueN(muestra), "muestras distintas y réplica", "muestras distintas")),
                         muestras = paste(sort(unique(muestra)), collapse = " | "), pareado = pareado[1]),
                     by = .(cohorte, paciente, condicion)][order(cohorte, condicion, paciente)]
guardar_tabla(repetidos, opc$salida, "8a_repetidos_por_paciente.tsv")
rep_resumen <- repetidos[, .(pacientes = .N, archivos = sum(n_archivos), con_par = sum(pareado == "si")),
                         by = .(cohorte, condicion, tipo)]
guardar_tabla(rep_resumen, opc$salida, "8a_repetidos_resumen.tsv")

# Nivel en el que difieren dos archivos del mismo paciente. Se usan los
# IDENTIFICADORES del modelo de datos del GDC, que es el mismo para todas las
# cohortes: muestra -> porción -> analito -> alícuota. Se recorre de lo general a
# lo particular y se informa el primer nivel distinto: muestra (otro trozo del
# tumor), porción (misma muestra, otro trozo), analito (misma porción, otra
# extracción), alícuota (mismo analito, otra alícuota). Si en un nivel falta el
# dato en alguno de los dos archivos, se informa "sin dato a nivel <x>" (no se
# supone que sean iguales).
# La PLACA no es un nivel del modelo del GDC: en TCGA está solo dentro del código de
# barras de la alícuota (paciente-TIPO VIAL-PORCIÓN ANALITO-PLACA-CENTRO, p. ej.
# TCGA-44-2656-01A-02R-A278-07). Se agrega como columna derivada SOLO cuando el
# código tiene esa forma; en otras cohortes queda vacía ("no disponible").
NIVELES_GDC <- c(muestra = "cases.0.samples.0.sample_id",
                 "porción" = "cases.0.samples.0.portions.0.portion_id",
                 analito = "cases.0.samples.0.portions.0.analytes.0.analyte_id",
                 "alícuota" = "cases.0.samples.0.portions.0.analytes.0.aliquots.0.aliquot_id")
PAT_BARCODE <- "^[A-Z0-9]+-[A-Z0-9]+-[A-Z0-9]+-[0-9]{2}[A-Z]-[0-9]{2}[A-Z]-([A-Z0-9]{4})-[0-9]{2}$"
placa_codigo <- function(x) ifelse(!is.na(x) & grepl(PAT_BARCODE, x), sub(PAT_BARCODE, "\\1", x), NA_character_)
ids_nivel <- rbindlist(lapply(opc$proyectos, function(p) {
  meta <- datos[[p]]$meta
  d <- data.table(cohorte = p, archivo = meta$file_id)
  for (n in names(NIVELES_GDC)) d[[paste0("id_", n)]] <- if (NIVELES_GDC[[n]] %in% names(meta)) as.character(meta[[NIVELES_GDC[[n]]]]) else NA_character_
  d
}))
nivel_diferencia <- function(x, y) {
  for (n in names(NIVELES_GDC)) {
    a <- x[[paste0("id_", n)]]; b <- y[[paste0("id_", n)]]
    if (is.na(a) || is.na(b)) return(paste("sin dato a nivel", n))
    if (a != b) return(n)
  }
  "mismos identificadores"
}
pares_rep <- rbindlist(lapply(split(rep_pac, by = c("cohorte", "paciente", "condicion")), function(g) {
  if (nrow(g) < 2) return(NULL)
  g <- merge(g, ids_nivel, by = c("cohorte", "archivo"), all.x = TRUE, sort = FALSE)
  cmb <- combn(nrow(g), 2)
  rbindlist(lapply(seq_len(ncol(cmb)), function(j) {
    x <- g[cmb[1, j]]; y <- g[cmb[2, j]]
    px <- placa_codigo(x$alicuota); py <- placa_codigo(y$alicuota)
    data.table(cohorte = g$cohorte[1], paciente = g$paciente[1], condicion = g$condicion[1],
               archivo_1 = x$archivo, archivo_2 = y$archivo, alicuota_1 = x$alicuota, alicuota_2 = y$alicuota,
               nivel_diferencia = nivel_diferencia(x, y),
               placa_1 = px, placa_2 = py,
               misma_placa = ifelse(is.na(px) | is.na(py), "no disponible", ifelse(px == py, "si", "no")))
  }))
}))
if (!nrow(pares_rep)) pares_rep <- data.table(cohorte = character(), paciente = character(), condicion = character(),
                                              archivo_1 = character(), archivo_2 = character(),
                                              alicuota_1 = character(), alicuota_2 = character(), nivel_diferencia = character(),
                                              placa_1 = character(), placa_2 = character(), misma_placa = character())
guardar_tabla(pares_rep, opc$salida, "8a_repetidos_por_par.tsv")
nivel_resumen <- pares_rep[, .(pares = .N), by = .(cohorte, condicion, nivel_diferencia, misma_placa)]
guardar_tabla(nivel_resumen, opc$salida, "8a_nivel_diferencia_resumen.tsv")

# Campos que difieren entre los archivos de cada paciente repetido (todos los campos)
igual <- function(v) { v <- as.character(v); v[is.na(v)] <- "<vacío>"; uniqueN(v) == 1 }
campos_dif <- rbindlist(lapply(opc$proyectos, function(p) {
  meta <- datos[[p]]$meta
  campos <- setdiff(names(meta), "file_id")
  # "identificador": un valor distinto en cada archivo de la cohorte (siempre difiere)
  ident <- campos[vapply(campos, function(cn) { v <- meta[[cn]]; sum(!is.na(v)) == nrow(meta) && uniqueN(v) == nrow(meta) }, logical(1))]
  r <- repetidos[cohorte == p]
  if (!nrow(r)) return(NULL)
  rbindlist(lapply(seq_len(nrow(r)), function(i) {
    ids <- rep_pac[cohorte == p & paciente == r$paciente[i] & condicion == r$condicion[i], archivo]
    sub <- meta[file_id %in% ids]
    dif <- campos[!vapply(campos, function(cn) igual(sub[[cn]]), logical(1))]
    if (!length(dif)) return(NULL)
    data.table(cohorte = p, paciente = r$paciente[i], condicion = r$condicion[i], campo = dif,
               identificador = ifelse(dif %in% ident, "si", "no"))
  }))
}))
if (!nrow(campos_dif)) campos_dif <- data.table(cohorte = character(), paciente = character(), condicion = character(),
                                                campo = character(), identificador = character())
guardar_tabla(campos_dif, opc$salida, "8c_campos_distintos.tsv")
campos_res <- campos_dif[, .(pacientes = uniqueN(paste(paciente, condicion))), by = .(cohorte, campo, identificador)]
campos_res <- merge(campos_res, repetidos[, .(total = .N), by = cohorte], by = "cohorte")
setorder(campos_res, cohorte, identificador, -pacientes, campo)
guardar_tabla(campos_res, opc$salida, "8c_campos_resumen.tsv")

# ------------------------------------------------------------ pregunta 9 ----
# Regla del 2026-11-17 (datos en varios lugares de los metadatos): los lugares se
# DESCUBREN, no se escriben a mano. Se toma toda columna cuyo nombre contenga
# "annotation" (sin distinguir mayúsculas), en los metadatos del archivo y del BAM,
# y se separa en  lugar ("bam.cases.0.annotations.") + número + campo ("category").
# Las columnas que no encajan en esa forma se informan como "no interpretadas".
# Cada (lugar, número) es una anotación; se unifican por annotation_id (si falta,
# por contenido, y se marca). Se informa en qué lugares aparece cada una y si la
# misma anotación tiene contenido distinto en dos lugares ("conflicto").
PAT_ANOT <- "^(.*?annotations?\\.)([0-9]+)\\.(.+)$"
CAMPOS_CONTENIDO <- c("entity_type", "category", "classification", "notes", "entity_submitter_id")
descubrir_anotaciones <- function(p) {
  meta <- datos[[p]]$meta
  cols <- grep("annotation", names(meta), ignore.case = TRUE, value = TRUE)
  ok <- grepl(PAT_ANOT, cols, ignore.case = TRUE, perl = TRUE)
  no_interp <- if (any(!ok)) data.table(cohorte = p, columna = cols[!ok]) else NULL
  if (!any(ok)) return(list(filas = NULL, no_interp = no_interp, campos = NULL))
  d <- data.table(columna = cols[ok],
                  lugar = sub(PAT_ANOT, "\\1", cols[ok], ignore.case = TRUE, perl = TRUE),
                  numero = sub(PAT_ANOT, "\\2", cols[ok], ignore.case = TRUE, perl = TRUE),
                  campo = sub(PAT_ANOT, "\\3", cols[ok], ignore.case = TRUE, perl = TRUE))
  campos <- d[, .(campos = paste(sort(unique(campo)), collapse = ", "), anotaciones_max = uniqueN(numero)), by = lugar][, cohorte := p]
  filas <- rbindlist(lapply(split(d, by = c("lugar", "numero")), function(g) {
    v <- function(cmp) { cn <- g[campo == cmp, columna]; if (length(cn)) as.character(meta[[cn[1]]]) else rep(NA_character_, nrow(meta)) }
    x <- data.table(cohorte = p, archivo = meta$file_id, lugar = g$lugar[1], numero = g$numero[1],
                    annotation_id = v("annotation_id"), nivel_gdc = v("entity_type"), categoria = v("category"),
                    clasificacion = v("classification"), nota = v("notes"), entidad = v("entity_submitter_id"))
    # una anotación existe en un archivo si tiene ALGÚN campo con valor
    con_valor <- Reduce(`|`, lapply(g$columna, function(cn) !is.na(meta[[cn]]) & as.character(meta[[cn]]) != ""))
    x[con_valor]
  }))
  list(filas = filas, no_interp = no_interp, campos = campos)
}
desc <- lapply(opc$proyectos, descubrir_anotaciones)
anot_todas <- rbindlist(lapply(desc, `[[`, "filas"))
anot_no_interp <- rbindlist(lapply(desc, `[[`, "no_interp"))
anot_lugares <- rbindlist(lapply(desc, `[[`, "campos"))
if (nrow(anot_todas)) {
  anot_todas[, firma := paste(nivel_gdc, categoria, clasificacion, nota, entidad, sep = " | ")]
  anot_todas[, sin_id := is.na(annotation_id)]
  anot_todas[, clave := ifelse(sin_id, paste0("contenido: ", firma), annotation_id)]
  anot_todas[, `:=`(en = paste(sort(unique(lugar)), collapse = " y "),
                    conflicto = uniqueN(firma) > 1), by = .(cohorte, archivo, clave)]
  anot <- unique(anot_todas, by = c("cohorte", "archivo", "clave"))
  anot[, `:=`(sin_id = ifelse(sin_id, "si", "no"), conflicto = ifelse(conflicto, "si", "no"))]
  comparacion_anot <- anot[, .(anotaciones = .N), by = .(cohorte, en)][order(cohorte, -anotaciones)]
  conflictos <- anot_todas[clave %in% anot[conflicto == "si", clave]][order(cohorte, archivo, clave, lugar)]
  anot[, c("lugar", "numero", "firma", "clave") := NULL]
} else {
  comparacion_anot <- data.table(cohorte = character(), en = character(), anotaciones = integer())
  conflictos <- data.table(); anot <- data.table()
}
if (nrow(anot)) {
  anot[, nivel := ifelse(nivel_gdc %in% names(NIVEL), NIVEL[nivel_gdc], paste0("desconocido: ", nivel_gdc))]
  anot <- merge(anot, inv[, .(cohorte, archivo, paciente, condicion, pareado)], by = c("cohorte", "archivo"))
  setcolorder(anot, c("cohorte", "archivo", "paciente", "condicion", "pareado", "nivel", "nivel_gdc",
                      "categoria", "clasificacion", "entidad", "nota", "annotation_id", "en", "sin_id", "conflicto"))
}
guardar_tabla(anot, opc$salida, "9b_anotaciones.tsv")
anot_cat <- if (nrow(anot)) anot[, .(archivos = uniqueN(archivo), pacientes = uniqueN(paciente),
                                     en_tumores = uniqueN(archivo[condicion == "tumor"]), en_normales = uniqueN(archivo[condicion == "normal"]),
                                     en_pacientes_con_par = uniqueN(paciente[pareado == "si"])),
                                 by = .(cohorte, categoria, clasificacion, nivel)][order(cohorte, -archivos)] else data.table()
# Tablas del informe de la pregunta 9 (vacías si no hay anotaciones: se guardan igual)
if (!nrow(anot_lugares)) anot_lugares <- data.table(lugar = character(), campos = character(),
                                                    anotaciones_max = integer(), cohorte = character())
if (!nrow(anot_no_interp)) anot_no_interp <- data.table(cohorte = character(), columna = character())
conflictos_inf <- if (nrow(conflictos)) conflictos[, .(cohorte, archivo, annotation_id, lugar, firma)] else
  data.table(cohorte = character(), archivo = character(), annotation_id = character(), lugar = character(), firma = character())
guardar_tabla(anot_lugares, opc$salida, "9a_lugares_de_anotaciones.tsv")
guardar_tabla(comparacion_anot, opc$salida, "9a_lugares_por_anotacion.tsv")
guardar_tabla(conflictos_inf, opc$salida, "9a_conflictos.tsv")
guardar_tabla(anot_cat, opc$salida, "9a_por_categoria.tsv")
guardar_tabla(anot_no_interp, opc$salida, "9a_columnas_no_interpretadas.tsv")

# ---------------------------------------------------------------- informe ----
L <- character(0); add <- function(...) L <<- c(L, ...)
# tabla_txt (funciones_comunes.R): sin cortar columnas anchas y sin las filas de tipos de data.table.
# Cada tabla mostrada cita su archivo en tablas/.
add("EXPLORACIÓN v0.2 · SCRIPT 1 · INVENTARIO (preguntas 1, 8 y 9)",
    paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "Este informe describe; no excluye ningún archivo.",
    "Cada tabla del informe está también en tablas/ (el nombre empieza con el código de la salida).", "")
add("PREGUNTA 1. ¿Qué archivos hay, de qué pacientes y de qué tipo de muestra?", "",
    "1a. Archivos y pacientes por cohorte y tipo de muestra (entra = tumor primario o normal sólido)",
    "    [tablas/1a_archivos_por_tipo.tsv]:",
    tabla_txt(por_tipo), "",
    "1a. Pacientes, contando solo los archivos que entran [tablas/1a_pacientes_por_cohorte.tsv]:", tabla_txt(por_paciente), "",
    "1b. Tabla por archivo: tablas/1b_inventario_por_archivo.tsv", "")
add("PREGUNTA 8. ¿Qué pacientes tienen varios archivos de la misma condición, y en qué difieren?", "")
if (nrow(repetidos)) {
  add("8a. Resumen por cohorte, condición y tipo de repetición [tablas/8a_repetidos_resumen.tsv]:",
      tabla_txt(rep_resumen), "",
      "8a. Cada paciente [tablas/8a_repetidos_por_paciente.tsv]:", tabla_txt(repetidos), "",
      "Nivel en el que difieren, para cada par de archivos del mismo paciente (identificadores del modelo de datos del GDC):",
      "  muestra = otro trozo del tumor; porción = misma muestra, otro trozo; analito = otra extracción;",
      "  alícuota = mismo analito, otra alícuota. Placa (solo TCGA, derivada del código de barras): misma o distinta tanda de procesamiento.",
      "  [tablas/8a_nivel_diferencia_resumen.tsv]",
      tabla_txt(nivel_resumen), "",
      "8a. Cada par [tablas/8a_repetidos_por_par.tsv]:", tabla_txt(pares_rep), "",
      "8c. Campos que más difieren entre los archivos de un mismo paciente (sin los identificadores, que difieren siempre;",
      "    las primeras 40 filas de tablas/8c_campos_resumen.tsv):",
      tabla_txt(head(campos_res[identificador == "no"], 40)), "",
      "8c. Lista completa: tablas/8c_campos_distintos.tsv y tablas/8c_campos_resumen.tsv", "")
} else add("Ningún paciente tiene más de un archivo de la misma condición.",
           "  (tablas vacías, solo con encabezado: tablas/8a_repetidos_resumen.tsv, tablas/8a_repetidos_por_paciente.tsv,",
           "   tablas/8a_nivel_diferencia_resumen.tsv, tablas/8a_repetidos_por_par.tsv, tablas/8c_campos_distintos.tsv,",
           "   tablas/8c_campos_resumen.tsv)", "")
add("PREGUNTA 9. ¿Qué anotaciones del GDC tienen los pacientes y las muestras?", "")
if (nrow(anot)) {
  add("9a. Lugares de los metadatos con anotaciones (descubiertos por el script: columnas que contienen 'annotation')",
      "    [tablas/9a_lugares_de_anotaciones.tsv]:",
      tabla_txt(anot_lugares), "",
      "9a. En qué lugares aparece cada anotación (unificadas por annotation_id; una anotación en varios lugares cuenta una vez)",
      "    [tablas/9a_lugares_por_anotacion.tsv]:",
      tabla_txt(comparacion_anot), "",
      sprintf("Anotaciones sin identificador (unificadas por contenido): %d. Sin categoría: %d.",
              sum(anot$sin_id == "si"), sum(is.na(anot$categoria))), "")
  if (nrow(conflictos)) add("ATENCIÓN: misma anotación con contenido distinto según el lugar (conflictos) [tablas/9a_conflictos.tsv]:",
                            tabla_txt(conflictos_inf), "")
  else add("Conflictos (misma anotación, contenido distinto según el lugar): ninguno [tablas/9a_conflictos.tsv, vacía].", "")
  add("9a. Por cohorte, categoría, clasificación y nivel [tablas/9a_por_categoria.tsv]:",
      tabla_txt(anot_cat), "",
      "9b. Texto completo de cada nota: tablas/9b_anotaciones.tsv", "")
  desconocidos <- unique(anot[startsWith(nivel, "desconocido"), nivel_gdc])
  if (length(desconocidos)) add(paste("ATENCIÓN: niveles de anotación no previstos:", paste(desconocidos, collapse = ", ")), "")
} else add("Ningún archivo tiene anotaciones del GDC.",
           "  (tablas vacías: tablas/9a_lugares_de_anotaciones.tsv, tablas/9a_lugares_por_anotacion.tsv, tablas/9a_conflictos.tsv,",
           "   tablas/9a_por_categoria.tsv, tablas/9b_anotaciones.tsv)", "")
if (nrow(anot_no_interp)) add("ATENCIÓN: columnas que contienen 'annotation' pero no tienen la forma lugar.N.campo (no interpretadas)",
                              "    [tablas/9a_columnas_no_interpretadas.tsv]:",
                              tabla_txt(anot_no_interp), "") else
  add("Columnas que contienen 'annotation' sin la forma lugar.N.campo: ninguna [tablas/9a_columnas_no_interpretadas.tsv, vacía].", "")
if (!is.null(opc$seo)) add("Seo no tiene anotaciones del GDC (sus metadatos vienen de GEO y ENA).", "")
writeLines(L, file.path(opc$salida, "inventario.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_inventario.txt"))
message("Listo: ", file.path(opc$salida, "inventario.txt"))

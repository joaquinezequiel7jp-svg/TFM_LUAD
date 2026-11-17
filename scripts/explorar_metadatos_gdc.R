# =============================================================================
# explorar_metadatos_gdc.R
# ¿Qué variables técnicas y de la muestra ofrece el GDC para nuestros archivos,
# y cuáles vienen completas? (documentacion/diseno_analisis.md, sección 14.3)
#
# Para no elegir a mano qué mirar (y no buscar solo lo que ya sabemos), el
# script pide al GDC la lista COMPLETA de campos que existen (/files/_mapping)
# y los consulta TODOS, para:
#   (a) los archivos de conteos de nuestro diseño, y
#   (b) los BAM de los que salieron esos conteos (ahí están los metadatos de
#       la librería y la secuenciación: "read groups").
# Después resume cada campo: cuántos archivos lo tienen completo, cuántos
# valores distintos toma y en qué estado está:
#   vacío          ningún archivo lo tiene
#   constante      un solo valor (no puede explicar diferencias)
#   único por fila un valor distinto en cada archivo (identificador, fecha exacta)
#   agrupa         entre 2 y n-1 valores: candidato a variable de grupo para las
#                  capas 1b y 4
# y lo asigna a una etapa de la vida de la muestra (origen, muestra, porción,
# extracción, librería/secuenciación, procesamiento, clínica) según su nombre.
#
# Uso (desde la carpeta TFM_LUAD; necesita internet):
#   Rscript scripts/explorar_metadatos_gdc.R --datos "<carpeta de descargar_gdc.R>" \
#           --salida resultados/metadatos_gdc
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto, ambos)
#           --desde-local <carpeta>  no consulta el GDC: vuelve a resumir las
#                                    tablas crudas guardadas en una corrida anterior
#                                    (si además se da --datos, valida contra el diseño)
# Validación: después de la consulta, el GDC tiene que haber devuelto exactamente
# los archivos del diseño (ni faltantes, ni sobrantes, ni repetidos); si no, se
# detiene. Los archivos sin BAM de origen se informan (no detienen).
# Salidas (en --salida):
#   crudo_archivos_<proyecto>.tsv  todos los campos de los archivos de conteos
#   crudo_bam_<proyecto>.tsv       todos los campos de los BAM de origen
#   campos_<proyecto>.tsv          una fila por campo: etapa, estado, completos, valores
#   campos_disponibles_gdc.txt     lista de campos que ofrece el GDC (/files/_mapping)
#   metadatos_gdc.txt              informe legible
#   sessionInfo_metadatos_gdc.txt
# Prueba: scripts/pruebas/probar_explorar_metadatos_gdc.R (sin internet).
# =============================================================================

suppressPackageStartupMessages({ library(data.table); library(httr); library(jsonlite) })

API <- "https://api.gdc.cancer.gov"
TAM_BLOQUE_CAMPOS <- 150   # campos por consulta (para no armar pedidos enormes)

leer_argumentos <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  opc <- list(datos = NULL, salida = NULL, proyectos = c("TCGA-LUAD", "CPTAC-3"), local = NULL)
  i <- 1
  while (i <= length(a)) {
    if (a[i] == "--datos") { opc$datos <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--salida") { opc$salida <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--desde-local") { opc$local <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--proyectos") {
      j <- i + 1; v <- character()
      while (j <= length(a) && !startsWith(a[j], "--")) { v <- c(v, a[j]); j <- j + 1 }
      opc$proyectos <- v; i <- j
    } else stop("Argumento desconocido: ", a[i], call. = FALSE)
  }
  if (is.null(opc$salida)) stop("Falta --salida", call. = FALSE)
  if (is.null(opc$datos) && is.null(opc$local)) stop("Falta --datos (o --desde-local)", call. = FALSE)
  opc
}

# ------------------------------------------------------------ consultas ----
# Reintenta ante fallas de red o del servidor (5xx); un error 4xx (pedido mal
# formado, p. ej. un campo que el GDC no acepta en TSV) se devuelve sin reintentar.
reintentar <- function(f, intentos = 4) {
  for (k in seq_len(intentos)) {
    r <- tryCatch(f(), error = function(e) e)
    if (!inherits(r, "error") && status_code(r) < 500) return(r)
    msg <- if (inherits(r, "error")) conditionMessage(r) else paste("HTTP", status_code(r))
    message("  intento ", k, " falló (", msg, ")"); Sys.sleep(5 * k)
  }
  stop("El GDC no respondió después de ", intentos, " intentos", call. = FALSE)
}

campos_disponibles <- function() {
  r <- reintentar(function() GET(paste0(API, "/files/_mapping"), accept_json()))
  if (status_code(r) != 200) stop("El GDC respondió HTTP ", status_code(r), " a /files/_mapping", call. = FALSE)
  sort(unique(fromJSON(content(r, "text", encoding = "UTF-8"))$fields))
}

CAMPOS_RECHAZADOS <- character()   # campos que el GDC no aceptó (se informan)

# Pide un bloque de campos; si el GDC rechaza el pedido (4xx), lo parte en dos
# hasta aislar el campo problemático, que se registra y se omite.
consultar_bloque <- function(ids, campos) {
  cuerpo <- list(filters = list(op = "in", content = list(field = "file_id", value = ids)),
                 fields = paste(unique(c("file_id", campos)), collapse = ","),
                 format = "TSV", size = length(ids) + 10)
  r <- reintentar(function() POST(paste0(API, "/files"), body = cuerpo, encode = "json"))
  if (status_code(r) == 200) {
    txt <- content(r, "text", encoding = "UTF-8")
    if (!nzchar(trimws(txt))) return(data.table(file_id = character()))
    return(fread(text = txt, sep = "\t", colClasses = "character", na.strings = c("", "NA")))
  }
  if (length(campos) == 1) {
    CAMPOS_RECHAZADOS <<- c(CAMPOS_RECHAZADOS, campos)
    return(data.table(file_id = character()))
  }
  mitad <- ceiling(length(campos) / 2)
  a <- consultar_bloque(ids, campos[1:mitad]); b <- consultar_bloque(ids, campos[(mitad + 1):length(campos)])
  unir(list(a, b))
}

unir <- function(partes) {
  partes <- Filter(function(d) "file_id" %in% names(d) && nrow(d) > 0, partes)
  if (!length(partes)) return(data.table(file_id = character()))
  Reduce(function(x, y) merge(x, y[, c("file_id", setdiff(names(y), names(x))), with = FALSE], by = "file_id", all = TRUE), partes)
}

# Consulta /files para una lista de file_id, con todos los campos (por bloques),
# en formato TSV: el GDC aplana las listas en columnas campo.0.subcampo, campo.1.subcampo…
consultar_todos_los_campos <- function(ids, campos) {
  bloques <- split(campos, ceiling(seq_along(campos) / TAM_BLOQUE_CAMPOS))
  unir(lapply(seq_along(bloques), function(b) {
    message(sprintf("    bloque de campos %d de %d", b, length(bloques)))
    consultar_bloque(ids, bloques[[b]])
  }))
}

# ------------------------------------------------------------ resumen ----
# Etapa de la vida de la muestra según el nombre del campo (el orden importa:
# de lo más específico a lo más general). Las columnas de los BAM llevan "bam.".
ETAPAS <- c(
  "read_groups"                                  = "5_libreria_secuenciacion",
  "^bam[.]"                                       = "5_libreria_secuenciacion",
  "tissue_source_site"                            = "1_origen_hospital",
  "samples[.][0-9]+[.]portions[.][0-9]+[.]analytes" = "4_extraccion",
  "samples[.][0-9]+[.]portions"                   = "3_porcion",
  "samples"                                       = "2_muestra",
  "demographic|diagnoses|exposures|follow_ups|family_histories|treatments" = "clinica",
  "^analysis|workflow"                            = "6_procesamiento")

etapa_de <- function(campo) {
  e <- rep("otros_archivo", length(campo))
  asignado <- rep(FALSE, length(campo))
  for (patron in names(ETAPAS)) {
    m <- grepl(patron, campo) & !asignado
    e[m] <- ETAPAS[[patron]]; asignado <- asignado | m
  }
  e
}

resumir_campos <- function(tabla, excluir = "file_id") {
  cols <- setdiff(names(tabla), excluir)
  rbindlist(lapply(cols, function(cn) {
    x <- tabla[[cn]]; x[!is.na(x) & trimws(x) == ""] <- NA
    v <- x[!is.na(x)]; n <- length(x); nc <- length(v); nv <- uniqueN(v)
    estado <- if (nc == 0) "vacio" else if (nv == 1) "constante" else if (nv == nc) "unico_por_fila" else "agrupa"
    tab <- if (nc) sort(table(v), decreasing = TRUE) else integer()
    data.table(campo = cn, campo_sin_indices = gsub("[.][0-9]+[.]", ".", cn), etapa = etapa_de(cn),
               estado = estado, n = n, completos = nc, pct_completos = round(100 * nc / n, 1), n_valores = nv,
               numerico = nc > 0 && all(grepl("^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$", v)),
               mas_frecuentes = if (nc) paste0(head(names(tab), 5), " (", head(as.integer(tab), 5), ")", collapse = " | ") else "")
  }))
}

# ------------------------------------------------- validación de la respuesta ----
# Después de la consulta: ¿el GDC devolvió exactamente los archivos que pedimos?
# Si falta alguno, sobra alguno o viene repetido, el informe quedaría incompleto
# sin que se note, así que el script se detiene y dice cuáles.
validar_respuesta <- function(pedidos, recibidos, proyecto) {
  faltan <- setdiff(pedidos, recibidos)
  sobran <- setdiff(recibidos, pedidos)
  repetidos <- unique(recibidos[duplicated(recibidos)])
  if (length(faltan) || length(sobran) || length(repetidos))
    stop(sprintf("%s: el GDC no devolvió exactamente los archivos del diseño (pedidos %d, recibidos %d). ",
                 proyecto, length(pedidos), length(recibidos)),
         if (length(faltan)) paste0("Faltan ", length(faltan), ": ", paste(head(faltan, 10), collapse = ", "), ". ") else "",
         if (length(sobran)) paste0("Sobran ", length(sobran), ": ", paste(head(sobran, 10), collapse = ", "), ". ") else "",
         if (length(repetidos)) paste0("Repetidos ", length(repetidos), ": ", paste(head(repetidos, 10), collapse = ", "), ".") else "",
         call. = FALSE)
  invisible(TRUE)
}

# ------------------------------------------------------------ principal ----
main <- function() {
  opc <- leer_argumentos()
  dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
  inf <- c(sprintf("Metadatos del GDC - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
           if (is.null(opc$local)) "Origen: API del GDC" else paste("Origen: tablas crudas de", opc$local))

  if (is.null(opc$local)) {
    message("Pidiendo al GDC la lista de campos disponibles ...")
    campos <- campos_disponibles()
    writeLines(campos, file.path(opc$salida, "campos_disponibles_gdc.txt"))
    inf <- c(inf, sprintf("Campos que ofrece el GDC para archivos: %d (todos se consultan)", length(campos)))
  }

  for (p in opc$proyectos) {
    inf <- c(inf, "", strrep("=", 78), p, strrep("=", 78))
    if (is.null(opc$local)) {
      ruta_dis <- file.path(opc$datos, paste0("diseno_", p, ".tsv"))
      if (!file.exists(ruta_dis)) stop("No existe el archivo: ", ruta_dis, call. = FALSE)
      dis <- fread(ruta_dis)
      if (!"file_id" %in% names(dis)) stop("Falta la columna file_id en ", basename(ruta_dis), call. = FALSE)
      message(p, ": archivos de conteos (", nrow(dis), ") ...")
      cr <- consultar_todos_los_campos(dis$file_id, campos)
      # BAM de origen: los archivos de entrada del análisis que produjo cada conteo
      col_in <- grep("^analysis[.]input_files[.][0-9]+[.]file_id$", names(cr), value = TRUE)
      rel <- if (length(col_in)) unique(melt(cr[, c("file_id", col_in), with = FALSE], id.vars = "file_id",
                                             value.name = "bam_id", na.rm = TRUE)[, .(file_id, bam_id)])
             else data.table(file_id = character(), bam_id = character())
      message(p, ": BAM de origen (", uniqueN(rel$bam_id), ") ...")
      bam <- if (nrow(rel)) consultar_todos_los_campos(unique(rel$bam_id), campos) else data.table(file_id = character())
      setnames(bam, names(bam), paste0("bam.", names(bam)))
      bam <- merge(rel, bam, by.x = "bam_id", by.y = "bam.file_id", all.x = TRUE)
      fwrite(cr, file.path(opc$salida, paste0("crudo_archivos_", p, ".tsv")), sep = "\t")
      fwrite(bam, file.path(opc$salida, paste0("crudo_bam_", p, ".tsv")), sep = "\t")
    } else {
      cr <- fread(file.path(opc$local, paste0("crudo_archivos_", p, ".tsv")), colClasses = "character")
      bam <- fread(file.path(opc$local, paste0("crudo_bam_", p, ".tsv")), colClasses = "character")
      # Con --desde-local, la validación se hace solo si se indica --datos (para tener el diseño)
      dis <- if (!is.null(opc$datos)) fread(file.path(opc$datos, paste0("diseno_", p, ".tsv"))) else NULL
    }
    if (!is.null(dis)) {
      validar_respuesta(as.character(dis$file_id), cr$file_id, p)
      inf <- c(inf, sprintf("Validación: el GDC devolvió los %d archivos del diseño, cada uno una vez.", nrow(dis)))
    } else inf <- c(inf, "Validación contra el diseño: no realizada (falta --datos).")

    n_bam <- bam[!is.na(bam_id), .N, by = file_id]
    sin_bam <- setdiff(cr$file_id, n_bam$file_id)
    inf <- c(inf, sprintf("Archivos de conteos: %d | con BAM de origen: %d | sin BAM: %d | con más de un BAM: %d",
                          nrow(cr), nrow(n_bam), length(sin_bam), sum(n_bam$N > 1)))
    if (length(sin_bam)) inf <- c(inf, paste0("  Sin BAM de origen: ", paste(head(sin_bam, 20), collapse = ", "),
                                              if (length(sin_bam) > 20) " …" else ""))
    # Un BAM por archivo de conteos (si hubiera más de uno, se usa el primero y se avisa)
    bam1 <- bam[!duplicated(file_id)][, bam_id := NULL]
    tabla <- merge(cr, bam1, by = "file_id", all.x = TRUE)
    R <- resumir_campos(tabla)
    fwrite(R, file.path(opc$salida, paste0("campos_", p, ".tsv")), sep = "\t")

    inf <- c(inf, "", "Campos por etapa y estado:")
    inf <- c(inf, capture.output(print(dcast(R, etapa ~ estado, fun.aggregate = length, value.var = "campo"), row.names = FALSE)))
    ag <- R[estado == "agrupa" & etapa != "clinica"][order(etapa, -completos)]
    inf <- c(inf, "", "Campos técnicos o de la muestra que AGRUPAN archivos (candidatos para las capas 1b y 4):")
    if (nrow(ag)) inf <- c(inf, sprintf("  %-26s %-70s %5.1f %% completos, %d valores: %s", ag$etapa,
                                        substr(ag$campo, 1, 70), ag$pct_completos, ag$n_valores, substr(ag$mas_frecuentes, 1, 120)))
    else inf <- c(inf, "  Ninguno.")
    cons <- R[estado == "constante" & etapa != "clinica"][order(etapa)]
    inf <- c(inf, "", "Campos técnicos constantes (iguales en toda la cohorte; sirven para describirla):")
    if (nrow(cons)) inf <- c(inf, sprintf("  %-26s %-70s %s", cons$etapa, substr(cons$campo, 1, 70), cons$mas_frecuentes))
    else inf <- c(inf, "  Ninguno.")
  }
  inf <- c(inf, "", sprintf("Campos que el GDC no aceptó en la consulta (omitidos): %d%s", length(CAMPOS_RECHAZADOS),
                            if (length(CAMPOS_RECHAZADOS)) paste0(" -> ", paste(unique(CAMPOS_RECHAZADOS), collapse = ", ")) else ""))
  writeLines(inf, file.path(opc$salida, "metadatos_gdc.txt"))
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_metadatos_gdc.txt"))
  message("Listo. Informe en ", file.path(opc$salida, "metadatos_gdc.txt"))
}

main()

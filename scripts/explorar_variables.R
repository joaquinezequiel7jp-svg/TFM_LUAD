# =============================================================================
# explorar_variables.R  (exploración v0.2, script 4)
# Variables registradas de cada cohorte: qué hay, qué rol tiene cada una y, en las partes
# siguientes, cómo se asocian con las métricas, con la condición y con la expresión
# (documentacion/diseno_analisis.md §1: tabla única de las 13 preguntas; V1–V12, E1–E12,
# C1–C7, paquete de la pregunta 13; comparación punto por punto cerrada el 2026-12-01).
#
# Se escribe en partes, cada una con su prueba:
#   parte 1  funciones nuevas en funciones_comunes.R (E10, E11)            [hecha]
#   parte 2  PREGUNTA 5
#   parte 3  PREGUNTAS 6 y 7                                               [hecha]
#   parte 4  PREGUNTA 10 (10a, 10b, 10c, 10d)                              [hecha]
#   parte 5  PREGUNTA 13 (13a–13d; hasta "FIN DE LA PARTE 5")               [esta]
#
# PREGUNTA 5. ¿Qué variables están registradas en cada cohorte y cuáles forman grupos?
#   Solo con los archivos que entran (columna "entra" de la 1b; 18/11).
#   Campos: todos los de crudo_archivos_<p>.tsv y crudo_bam_<p>.tsv (explorar_metadatos_gdc.R),
#   más las derivadas del código de la alícuota de TCGA: placa, vial y porción (17/11).
#   CAPA 1 (automática, por los datos; C3, C7):
#     campo vacío / constante (sin faltantes) / un valor distinto por archivo (solo texto sin faltantes: un
#     numérico es continuo, 17/11) / menos de 2 grupos después de juntar los grupos de menos
#     de 3 archivos en "(otros)" (si "(otros)" queda con menos de 3, esos archivos quedan fuera);
#     "(sin dato)" es un grupo más.
#     Excepción declarada (02/12, opción d): los campos de la lista de análisis que el GDC
#     corrió después sobre el BAM (ruta sin "bam." con "downstream_analyses.") no forman
#     familias: motivo "análisis posterior del GDC (solo en la 5)". El orden de esa lista es
#     arbitrario y no describe cómo se hicieron nuestros conteos.
#     Igual (02/12, opción c) los campos de samples.1, samples.2… (otras muestras de una
#     alícuota hecha con varias): motivo "otra muestra de la alícuota (solo en la 5)"; los
#     resume la derivada "derivada.muestras_alicuota" (cuántas muestras lista el archivo).
#     Familias: los campos con la misma partición (grupos) forman una familia; los campos
#     numéricos con los mismos valores en todos los archivos forman una familia continua
#     (punto 2.2). Un numérico con hasta 10 valores distintos va a las dos (V9).
#     Motivo de exclusión de una familia: "identificador de <entidad>" (misma partición que el
#     id de paciente, muestra, porción, analito, alícuota o lámina; E12 generalizada, C3), también
#     comparando dentro de los tumores y dentro de los normales: "identificador de <entidad> (dentro
#     de <condición>)" (02/12, opción d; caso: pathology_report_uuid, vacío en los normales);
#     "idéntica a la condición" o "anidada en la condición" (V3; en una familia continua,
#     anidada = solo tiene valores en una condición); si no, "ninguno".
#   CAPA 2 (rol por regla escrita, E1, E3, E4, C2b):
#     ruta sin el prefijo "bam."; fecha de sistema (created_datetime / updated_datetime) ->
#     administrativa; derivada -> técnica; bajo "slides" -> patología; etapa clínica ->
#     clínica; "otros_archivo" -> administrativa; el resto (etapas 1–6) -> técnica.
#     Rol de la familia: técnica > patología > clínica > administrativa (punto 2.1).
#   5a  5a_campos_por_estado.tsv, 5a_rol_por_motivo.tsv (campos y familias; C7),
#       5a_familias_por_pregunta.tsv (cuántas familias entran en 6, 7, 10a, 10b, 10d, 13, 14
#       por bloque; C7).
#   5b  5b_campos.tsv: una fila por campo (etapa, estado, tratamiento, familia, familia
#       continua, motivo de exclusión, rol del campo y de la familia, motivo del rol).
#   5c  5c_familias.tsv: una fila por familia (representante, campos, rol, motivo, NIVEL
#       paciente/muestra: paciente si en cada paciente con 2 o más archivos todos comparten
#       el grupo o el valor; grupos, grupo más chico, tipo del YAML).
#   5d  5d_disponibilidad.tsv: tipo de variable (reglas/tipos_variables.yaml) x cohorte. La
#       primera corrida va con el YAML vacío (V5): todo "sin tipo". Control C5: el script se
#       detiene si un tipo no es del rol de su familia, si un campo del YAML no existe o no
#       forma familia, si un tipo no está declarado o si una familia recibe dos tipos.
#   14base_archivo_por_familia.tsv: grupo (o valor) de cada archivo en cada familia que pasa
#       la capa 1 (técnica, patología y administrativa), para la pregunta 14 del script 5.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/explorar_variables.R --metadatos resultados/metadatos_gdc \
#           --inventario resultados/exploracion/inventario/tablas/1b_inventario_por_archivo.tsv \
#           --diseno ../datos_gdc --metricas resultados/exploracion/metricas/tablas \
#           --expresion resultados/exploracion/expresion/tablas --salida resultados/exploracion/variables
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# --expresion <tablas del script 3>: 4atipico_por_archivo.tsv (pares excluidos de la 10b) y
#   13base_pca_puntajes.tsv, 13base_pca_varianza.tsv, 13base_pca_pesos_<p>_<conjunto>.tsv (pregunta 13).
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto); --tipos (por defecto
#   scripts/reglas/tipos_variables.yaml). Seo entra cuando exista la unión de sus salidas (D9).
# Entradas por cohorte: <metadatos>/crudo_archivos_<p>.tsv, crudo_bam_<p>.tsv, campos_<p>.tsv
#   (scripts/explorar_metadatos_gdc.R); <diseno>/diseno_<p>.tsv (scripts/descargar_gdc.R:
#   código de la alícuota); tablas/1b_inventario_por_archivo.tsv (scripts/explorar_inventario.R).
# Prueba: scripts/pruebas/probar_explorar_variables.R
# =============================================================================

source(file.path("scripts", "funciones_comunes.R"))
if (!requireNamespace("yaml", quietly = TRUE))
  stop("Falta el paquete 'yaml' (lo instala el paquete validate; si no: install.packages('yaml'))", call. = FALSE)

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
opc <- list(metadatos = leer_opcion("metadatos"), inventario = leer_opcion("inventario"),
            metricas = leer_opcion("metricas"), expresion = leer_opcion("expresion"),
            diseno = leer_opcion("diseno"), salida = leer_opcion("salida"),
            tipos = leer_opcion("tipos", file.path("scripts", "reglas", "tipos_variables.yaml")),
            proyectos = leer_opcion("proyectos", c("TCGA-LUAD", "CPTAC-3"), multiple = TRUE))
for (o in c("metadatos", "inventario", "diseno", "salida", "metricas", "expresion"))
  if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
preparar_salida(opc$salida)

# ------------------------------------------------------------- constantes ----
# Etapas por la ruta: COPIA de ETAPAS de explorar_metadatos_gdc.R (mismo orden). El script
# comprueba que, para cada campo, la etapa calculada acá sea igual a la de campos_<p>.tsv.
ETAPAS <- c(
  "read_groups"                                   = "5_libreria_secuenciacion",
  "^bam[.]"                                       = "5_libreria_secuenciacion",
  "tissue_source_site"                            = "1_origen_hospital",
  "samples[.][0-9]+[.]portions[.][0-9]+[.]analytes" = "4_extraccion",
  "samples[.][0-9]+[.]portions"                   = "3_porcion",
  "samples"                                       = "2_muestra",
  "demographic|diagnoses|exposures|follow_ups|family_histories|treatments" = "clinica",
  "^analysis|workflow"                            = "6_procesamiento")
ENTIDADES <- c(paciente = "case_id", muestra = "sample_id", porcion = "portion_id",
               analito = "analyte_id", alicuota = "aliquot_id", lamina = "slide_id")   # E12 / C3
FECHAS_SISTEMA <- c("created_datetime", "updated_datetime")                          # C2b
RE_ANALISIS_POSTERIOR <- "(^|[.])downstream_analyses[.]"                             # 02/12, (d)
MOTIVO_POSTERIOR <- "análisis posterior del GDC (solo en la 5)"
PRIORIDAD_ROL <- c("tecnica", "patologia", "clinica", "administrativa")              # punto 2.1
MAX_VALORES_GRUPOS <- 10                                                             # V9
CLINICAS_DISENO <- c("sexo", "edad_diagnostico", "tabaquismo", "estadio")            # V2, E2
RE_NUMERO <- "^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$"
RE_BARCODE_TCGA <- "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]-[0-9]{2}[A-Z]-[A-Z0-9]{4}-[0-9]{2}$"
ETAPA_DERIVADA <- c(derivada.vial = "2_muestra", derivada.porcion = "3_porcion",
                    derivada.placa = "4_extraccion",   # placa de las alícuotas (procesamiento del analito)
                    derivada.muestras_alicuota = "4_extraccion")   # 02/12, opción c (cualquier cohorte del GDC)
RE_OTRA_MUESTRA <- "(^|[.])samples[.][1-9][0-9]*[.]"                                 # 02/12, (c)
MOTIVO_OTRA_MUESTRA <- "otra muestra de la alícuota (solo en la 5)"

etapa_de <- function(campo) {
  e <- rep("otros_archivo", length(campo)); hecho <- rep(FALSE, length(campo))
  for (patron in names(ETAPAS)) {
    m <- grepl(patron, campo) & !hecho
    e[m] <- ETAPAS[[patron]]; hecho <- hecho | m
  }
  e
}
sin_bam <- function(campo) sub("^bam[.]", "", campo)

# Rol de cada campo (capa 2). Devuelve rol y motivo.
rol_de_campo <- function(campo, derivada) {
  r <- sin_bam(campo); ultimo <- sub(".*[.]", "", r); e <- etapa_de(r)
  rol <- ifelse(derivada, "tecnica",
         ifelse(ultimo %in% FECHAS_SISTEMA, "administrativa",
         ifelse(grepl("(^|[.])slides[.]", r), "patologia",
         ifelse(e == "clinica", "clinica",
         ifelse(e == "otros_archivo", "administrativa", "tecnica")))))
  motivo <- ifelse(derivada, "derivada",
            ifelse(ultimo %in% FECHAS_SISTEMA, "fecha de sistema (C2b)",
            ifelse(grepl("(^|[.])slides[.]", r), "slides (E3)",
                   paste0("ruta sin bam. (etapa ", e, ")"))))
  data.table(rol = rol, motivo_rol = motivo)
}

# Grupos de un campo: vacío -> "(sin dato)"; grupos de menos de MIN_GRUPO -> "(otros)";
# si "(otros)" queda con menos de MIN_GRUPO, esos archivos quedan fuera (NA).
agrupar <- function(x) {
  x <- as.character(x); x[is.na(x) | trimws(x) == ""] <- "(sin dato)"
  n <- table(x); chicos <- names(n)[n < MIN_GRUPO]
  x[x %in% chicos] <- "(otros)"
  if (sum(x == "(otros)") < MIN_GRUPO) x[x == "(otros)"] <- NA
  x
}
# Firma de la partición: dos campos con la misma firma separan a los archivos igual.
firma <- function(g) { u <- unique(g[!is.na(g)]); paste(ifelse(is.na(g), "_", match(g, u)), collapse = ",") }
# Clave de una familia continua: los valores numéricos (NA = "_").
clave_numerica <- function(x) { v <- suppressWarnings(as.numeric(x)); paste(ifelse(is.na(v), "_", format(v, digits = 15)), collapse = ",") }

# ----------------------------------------------------------------- lectura ----
inv <- leer_tabla_validada(opc$inventario, c("cohorte", "archivo", "paciente", "condicion", "entra"))
leer_yaml_tipos <- function(ruta) {
  if (!file.exists(ruta)) stop("No existe el archivo de tipos: ", ruta, call. = FALSE)
  y <- yaml::read_yaml(ruta)
  tipos <- if (is.null(y$tipos)) list() else y$tipos
  fams <- if (is.null(y$familias)) list() else y$familias
  for (t in names(tipos)) {
    r <- tipos[[t]]$rol
    if (is.null(r) || !r %in% PRIORIDAD_ROL)
      stop("tipos_variables.yaml: el tipo '", t, "' no tiene un rol válido (", paste(PRIORIDAD_ROL, collapse = ", "), ")", call. = FALSE)
  }
  for (cn in names(fams)) if (!fams[[cn]] %in% names(tipos))
    stop("tipos_variables.yaml: el campo '", cn, "' tiene el tipo '", fams[[cn]], "', que no está declarado en 'tipos'", call. = FALSE)
  list(tipos = tipos, familias = unlist(fams))
}
TIPOS <- leer_yaml_tipos(opc$tipos)

# -------------------------------------------------------- pregunta 5 (capas) ----
analizar_cohorte <- function(p) {
  rutas <- file.path(opc$metadatos, paste0(c("crudo_archivos_", "crudo_bam_", "campos_"), p, ".tsv"))
  for (r in rutas) if (!file.exists(r)) stop("No existe el archivo: ", r, call. = FALSE)
  cr <- fread(rutas[1], colClasses = "character", na.strings = c("", "NA"))
  bam <- fread(rutas[2], colClasses = "character", na.strings = c("", "NA"))
  campos_info <- fread(rutas[3], na.strings = c("", "NA"))
  if (!"file_id" %in% names(cr) || !"file_id" %in% names(bam)) stop(p, ": falta file_id en los crudos", call. = FALSE)
  inv_p <- inv[cohorte == p & entra == "si"]
  if (!nrow(inv_p)) stop(p, ": no hay archivos que entren en el inventario", call. = FALSE)
  faltan <- setdiff(inv_p$archivo, cr$file_id)
  if (length(faltan)) stop(p, ": ", length(faltan), " archivo(s) del inventario no están en crudo_archivos (p. ej., ",
                           faltan[1], ")", call. = FALSE)
  bam <- bam[!duplicated(file_id)]
  tabla <- merge(cr, bam[, setdiff(names(bam), "bam_id"), with = FALSE], by = "file_id", all.x = TRUE, sort = FALSE)
  tabla <- tabla[match(inv_p$archivo, file_id)]
  campos <- setdiff(names(tabla), "file_id")

  # Variables derivadas del código de la alícuota (TCGA; 17/11)
  ruta_dis <- file.path(opc$diseno, paste0("diseno_", p, ".tsv"))
  n_barcode <- 0L
  if (file.exists(ruta_dis)) {
    dis <- fread(ruta_dis, colClasses = "character")
    if (all(c("file_id", "alicuota") %in% names(dis))) {
      ali <- dis$alicuota[match(inv_p$archivo, dis$file_id)]
      ok <- !is.na(ali) & grepl(RE_BARCODE_TCGA, ali)
      n_barcode <- sum(ok)
      if (n_barcode > 0) {
        partes <- strsplit(ifelse(ok, ali, NA_character_), "-", fixed = TRUE)
        pick <- function(i, desde, hasta) vapply(partes, function(z) if (length(z) == 7) substr(z[i], desde, hasta) else NA_character_, "")
        tabla[, `derivada.vial` := pick(4, 3, 3)]
        tabla[, `derivada.porcion` := pick(5, 1, 2)]
        tabla[, `derivada.placa` := pick(6, 1, 4)]
        campos <- c(campos, "derivada.vial", "derivada.porcion", "derivada.placa")
      }
    }
  } else stop("No existe ", ruta_dis, call. = FALSE)
  # Muestras en la alícuota (02/12, opción c): cuántas muestras lista el GDC para el archivo
  # (cases.0.samples.N.sample_id con dato). En CPTAC hay alícuotas hechas con 2 o 3 trozos.
  col_s <- grep("^cases[.]0[.]samples[.][0-9]+[.]sample_id$", names(tabla), value = TRUE)
  if (length(col_s)) {
    # con dato = ni NA ni texto vacío (un "" entre comillas en el TSV se lee como texto vacío, no como NA)
    con_dato <- tabla[, lapply(.SD, function(z) !is.na(z) & trimws(z) != ""), .SDcols = col_s]
    tabla[, `derivada.muestras_alicuota` := as.character(rowSums(as.matrix(con_dato)))]
    campos <- c(campos, "derivada.muestras_alicuota")
  }
  es_derivada <- campos %in% names(ETAPA_DERIVADA)

  # Control: la etapa calculada acá es la misma que la de explorar_metadatos_gdc.R
  etapa <- ifelse(es_derivada, ETAPA_DERIVADA[campos], etapa_de(campos))
  ci <- campos_info[match(campos, campos_info$campo)]
  distinta <- !es_derivada & !is.na(ci$etapa) & ci$etapa != etapa
  if (any(distinta)) stop(p, ": la etapa de ", sum(distinta), " campo(s) no coincide con campos_", p,
                          ".tsv (p. ej., ", campos[distinta][1], ": ", ci$etapa[distinta][1], " contra ",
                          etapa[distinta][1], "). Revisar ETAPAS.", call. = FALSE)
  sin_info <- sum(!es_derivada & is.na(ci$etapa))
  cond <- inv_p$condicion; pac <- inv_p$paciente

  # Estado y tratamiento de cada campo
  filas <- vector("list", length(campos)); grupos <- list(); valores <- list()
  for (j in seq_along(campos)) {
    cn <- campos[j]; x <- tabla[[cn]]; x[!is.na(x) & trimws(x) == ""] <- NA
    v <- x[!is.na(x)]; nc <- length(v); nv <- uniqueN(v)
    num <- nc > 0 && all(grepl(RE_NUMERO, v))
    n <- length(x)   # "(sin dato)" es un grupo más (14/11): un solo valor con faltantes forma 2 grupos
    estado <- if (nc == 0) "vacio" else if (nv == 1 && nc == n) "constante" else
      if (!num && nv == nc && nc == n) "unico_por_archivo" else "varia"
    trat <- if (estado != "varia") "" else if (!num || nv == 1) "grupos" else
      if (nv <= MAX_VALORES_GRUPOS) "grupos y continuo" else "continuo"
    clave_g <- NA_character_; clave_c <- NA_character_; k <- NA_integer_
    if (grepl("grupos", trat)) {
      g <- agrupar(x); k <- uniqueN(g[!is.na(g)])
      if (k >= 2) { clave_g <- firma(g); grupos[[cn]] <- g }
    }
    if (grepl("continuo", trat) && nc >= 3) { clave_c <- clave_numerica(x); valores[[cn]] <- suppressWarnings(as.numeric(x)) }
    filas[[j]] <- data.table(campo = cn, derivada = es_derivada[j], etapa = etapa[j], estado = estado,
                             completos = nc, n_valores = nv, numerico = num, tratamiento = trat,
                             grupos = k, clave_g = clave_g, clave_c = clave_c)
  }
  C <- rbindlist(filas)
  C <- cbind(C, rol_de_campo(C$campo, C$derivada))
  C[, motivo_campo := fifelse(estado == "vacio", "vacio",
                       fifelse(estado == "constante", "constante",
                       fifelse(estado == "unico_por_archivo", "un valor distinto por archivo",
                       fifelse(is.na(clave_g) & is.na(clave_c), "menos de 2 grupos (o menos de 3 valores)", ""))))]
  # Excepción declarada (02/12, opción d): downstream_analyses no forma familias (solo pregunta 5).
  # Se aplica antes de armar las familias: así un campo de esa lista no se suma a la familia de
  # un campo técnico con la misma partición.
  posterior <- grepl(RE_ANALISIS_POSTERIOR, sin_bam(C$campo)) & C$motivo_campo == ""
  C[posterior, `:=`(motivo_campo = MOTIVO_POSTERIOR, clave_g = NA_character_, clave_c = NA_character_)]
  # Excepción declarada (02/12, opción c): los datos de la 2.ª y 3.ª muestra de una alícuota
  # (samples.1, samples.2; orden arbitrario) solo en la 5; los resume derivada.muestras_alicuota.
  otra <- grepl(RE_OTRA_MUESTRA, sin_bam(C$campo)) & C$motivo_campo == ""
  C[otra, `:=`(motivo_campo = MOTIVO_OTRA_MUESTRA, clave_g = NA_character_, clave_c = NA_character_)]

  # Familias (capa 1): por partición (grupos) y por valores (continuas)
  armar_familias <- function(col_clave, prefijo, tipo) {
    d <- data.table(campo = C$campo, clave = C[[col_clave]], rol = C$rol)[!is.na(clave)]
    if (!nrow(d)) return(list(map = data.table(campo = character(0), familia = character(0)), fam = data.table()))
    d[, familia := paste0(prefijo, .GRP), by = "clave"]
    fam <- d[, .(tipo = tipo, n_campos = .N, representante = campo[which.min(nchar(campo))],
                 campos = paste(campo, collapse = " ; "),
                 roles = paste(PRIORIDAD_ROL[PRIORIDAD_ROL %in% rol], collapse = "+"),
                 rol = PRIORIDAD_ROL[min(match(rol, PRIORIDAD_ROL))]), by = familia]
    list(map = d[, .(campo, familia)], fam = fam)
  }
  FG <- armar_familias("clave_g", "G", "grupos"); FC <- armar_familias("clave_c", "C", "continua")
  C <- merge(C, setnames(copy(FG$map), "familia", "familia_grupos"), by = "campo", all.x = TRUE, sort = FALSE)
  C <- merge(C, setnames(copy(FC$map), "familia", "familia_continua"), by = "campo", all.x = TRUE, sort = FALSE)
  C <- C[match(campos, campo)]
  fam <- rbindlist(list(FG$fam, FC$fam), use.names = TRUE, fill = TRUE)
  fam[, motivo_rol := ""]
  for (i in seq_len(nrow(fam))) {
    f <- fam$familia[i]
    if (grepl("[+]", fam$roles[i])) { set(fam, i, "motivo_rol", paste0("prioridad (", fam$roles[i], "; punto 2.1)")); next }
    cs <- C[(familia_grupos %in% f) | (familia_continua %in% f)]
    set(fam, i, "motivo_rol", paste(unique(cs$motivo_rol[cs$rol == fam$rol[i]]), collapse = " / "))
  }

  # Particiones de referencia: identificadores de entidad (E12 / C3) y condición (V3)
  ref_id <- c(); ref_cond <- list()
  for (ent in names(ENTIDADES)) {
    cand <- campos[!startsWith(campos, "bam.") & grepl(paste0("(^|[.])", ENTIDADES[[ent]], "$"), campos)]
    if (length(cand)) {
      cn <- cand[which.min(nchar(cand))]; g <- agrupar(tabla[[cn]])
      if (uniqueN(g[!is.na(g)]) >= 2) ref_id[ent] <- firma(g)
      # E12 dentro de cada condición (02/12, opción d): partición del identificador entre los tumores y entre los normales
      for (cc in unique(cond)) {
        gc <- agrupar(tabla[[cn]][cond == cc])
        if (uniqueN(gc[!is.na(gc)]) >= 2) ref_cond[[paste(ent, cc, sep = "|")]] <- firma(gc)
      }
    }
  }
  # Vuelve a aplicar la regla de grupos (< MIN_GRUPO -> "(otros)") a una familia ya agrupada, dentro de un subconjunto
  reagrupar <- function(x) {
    n <- table(x[!is.na(x)]); chicos <- names(n)[n < MIN_GRUPO]
    x[x %in% chicos] <- "(otros)"
    if (sum(x %in% "(otros)") < MIN_GRUPO) x[x %in% "(otros)"] <- NA
    x
  }
  motivo_familia <- function(f) {
    fila <- fam[familia == f]
    cs <- C[familia_grupos %in% f | familia_continua %in% f]$campo
    if (fila$tipo == "grupos") {
      g <- grupos[[cs[1]]]; fg <- firma(g)
      if (length(ref_id) && fg %in% ref_id) return(paste0("identificador de ", names(ref_id)[match(fg, ref_id)]))
      for (k in names(ref_cond)) {
        cc <- sub(".*[|]", "", k); gc <- reagrupar(g[cond == cc])
        if (uniqueN(gc[!is.na(gc)]) >= 2 && firma(gc) == ref_cond[[k]])
          return(sprintf("identificador de %s (dentro de %s)", sub("[|].*", "", k), cc))
      }
      ok <- !is.na(g); tb <- table(g[ok], cond[ok])
      if (ncol(tb) == 2) {
        if (all(rowSums(tb > 0) == 1) && all(colSums(tb > 0) == 1)) return("idéntica a la condición")
        tot <- colSums(tb)
        for (cc in colnames(tb)) {
          otra <- setdiff(colnames(tb), cc)
          if (any(tb[, cc] == tot[cc] & tb[, otra] == 0)) return("anidada en la condición")
        }
      }
    } else {
      v <- valores[[cs[1]]]; conds <- unique(cond[!is.na(v)])
      if (length(conds) == 1 && uniqueN(cond) == 2) return("anidada en la condición")
    }
    "ninguno"
  }
  motivos <- vapply(fam$familia, motivo_familia, ""); fam[, motivo_exclusion := unname(motivos)]

  # Nivel (5c): paciente si en cada paciente con 2 o más archivos todos comparten el grupo o el valor
  multi <- names(which(table(pac) >= 2))
  nivel_familia <- function(f) {
    fila <- fam[familia == f]; cs <- C[familia_grupos %in% f | familia_continua %in% f]$campo
    if (!length(multi)) return("sin determinar")
    x <- if (fila$tipo == "grupos") grupos[[cs[1]]] else as.character(valores[[cs[1]]])
    x[is.na(x)] <- "(fuera)"
    iguales <- vapply(multi, function(pp) uniqueN(x[pac == pp]) == 1, logical(1))
    if (all(iguales)) "paciente" else "muestra"
  }
  niveles <- vapply(fam$familia, nivel_familia, ""); fam[, nivel := unname(niveles)]
  fam[, `:=`(n_grupos = NA_integer_, grupo_mas_chico = NA_integer_, completos = NA_integer_)]
  for (f in fam$familia) {
    cs <- C[familia_grupos %in% f | familia_continua %in% f]$campo
    if (fam[familia == f]$tipo == "grupos") {
      tg <- table(grupos[[cs[1]]])
      fam[familia == f, `:=`(n_grupos = length(tg), grupo_mas_chico = as.integer(min(tg)),
                             completos = as.integer(sum(tg)))]
    } else fam[familia == f, completos := sum(!is.na(valores[[cs[1]]]))]
  }
  fam[, bloque := c(tecnica = "técnico", patologia = "patología", administrativa = "administrativo",
                    clinica = "solo pregunta 5 (clínica: las 4 de diseño van en bloque aparte, V2)")[rol]]
  C[, rol_familia := fam$rol[match(fifelse(!is.na(familia_grupos), familia_grupos, familia_continua), fam$familia)]]
  C[, motivo_exclusion := fifelse(motivo_campo != "", motivo_campo,
                                  fam$motivo_exclusion[match(fifelse(!is.na(familia_grupos), familia_grupos, familia_continua), fam$familia)])]

  # Tabla archivo x familia (entrada de la pregunta 14; solo familias que pasan la capa 1, sin la clínica)
  pasan <- fam[motivo_exclusion %in% c("ninguno", "anidada en la condición") & rol != "clinica"]
  af <- rbindlist(lapply(pasan$familia, function(f) {
    cs <- C[familia_grupos %in% f | familia_continua %in% f]$campo
    x <- if (pasan[familia == f]$tipo == "grupos") grupos[[cs[1]]] else as.character(valores[[cs[1]]])
    data.table(cohorte = p, archivo = inv_p$archivo, condicion = cond, familia = f,
               representante = pasan[familia == f]$representante, tipo = pasan[familia == f]$tipo, valor = x)
  }))
  list(campos = data.table(cohorte = p, C[, .(campo, derivada, etapa, estado, completos, n_valores, numerico,
                                                      tratamiento, grupos, familia_grupos, familia_continua,
                                                      motivo_exclusion, rol, motivo_rol, rol_familia)]),
       familias = data.table(cohorte = p, fam), archivo_familia = af,
       info = data.table(cohorte = p, archivos = nrow(inv_p), campos = length(campos),
                         derivadas = sum(es_derivada), archivos_con_codigo_TCGA = n_barcode,
                         campos_sin_fila_en_campos_tsv = sin_info))
}

res <- lapply(opc$proyectos, analizar_cohorte)
C5b <- rbindlist(lapply(res, `[[`, "campos"))
F5c <- rbindlist(lapply(res, `[[`, "familias"), fill = TRUE)
AF <- rbindlist(lapply(res, `[[`, "archivo_familia"))
INFO <- rbindlist(lapply(res, `[[`, "info"))

# -------------------------------------------- 5d y control del YAML (V5, C5) ----
F5c[, tipo_variable := NA_character_]
if (length(TIPOS$familias)) {
  for (cn in names(TIPOS$familias)) {
    t <- TIPOS$familias[[cn]]; rol_t <- TIPOS$tipos[[t]]$rol
    filas <- C5b[campo == cn]
    if (!nrow(filas)) stop("tipos_variables.yaml: el campo '", cn, "' no existe en ninguna cohorte", call. = FALSE)
    fs <- unique(na.omit(c(filas$familia_grupos, filas$familia_continua)))
    if (!length(fs)) stop("tipos_variables.yaml: el campo '", cn, "' no forma familia en ninguna cohorte (",
                          paste(unique(filas$motivo_exclusion), collapse = ", "), ")", call. = FALSE)
    for (i in seq_len(nrow(filas))) for (f in na.omit(c(filas$familia_grupos[i], filas$familia_continua[i]))) {
      fila <- F5c[cohorte == filas$cohorte[i] & familia == f]
      if (fila$rol != rol_t)
        stop(sprintf("tipos_variables.yaml (C5): la familia %s de %s (representante %s; campo del YAML %s, ruta %s) tiene rol '%s' y el tipo '%s' es de rol '%s'. Corregir el tipo en el YAML o declarar una excepción a la regla de la ruta.",
                     f, filas$cohorte[i], fila$representante, cn, sin_bam(cn), fila$rol, t, rol_t), call. = FALSE)
      previo <- fila$tipo_variable
      if (!is.na(previo) && previo != t)
        stop(sprintf("tipos_variables.yaml (C5): la familia %s de %s recibe dos tipos ('%s' y '%s')", f, filas$cohorte[i], previo, t), call. = FALSE)
      F5c[cohorte == filas$cohorte[i] & familia == f, tipo_variable := t]
    }
  }
}
evaluables <- F5c[motivo_exclusion %in% c("ninguno", "anidada en la condición")]
disp <- if (length(TIPOS$tipos)) rbindlist(lapply(names(TIPOS$tipos), function(t) {
  rbindlist(lapply(opc$proyectos, function(p) {
    r <- evaluables[cohorte == p & tipo_variable %in% t]
    data.table(tipo = t, rol = TIPOS$tipos[[t]]$rol, cohorte = p,
               familias = if (nrow(r)) paste(r$representante, collapse = " ; ") else "no disponible")
  }))
})) else data.table(tipo = character(0), rol = character(0), cohorte = character(0), familias = character(0))
sin_tipo <- evaluables[is.na(tipo_variable), .(familias = as.character(.N)), by = .(cohorte, rol)]
sin_tipo[, tipo := "(sin tipo)"]
D5 <- rbindlist(list(disp, sin_tipo[, .(tipo, rol, cohorte, familias)]), use.names = TRUE)
D5 <- if (nrow(D5)) dcast(D5, tipo + rol ~ cohorte, value.var = "familias", fill = "no disponible") else
  data.table(tipo = character(0), rol = character(0))

# ---------------------------------------------------------- tablas de la 5a ----
estado_tab <- dcast(C5b, cohorte + rol ~ estado, fun.aggregate = length, value.var = "campo")
rol_motivo <- merge(C5b[, .(campos = .N), by = .(cohorte, rol_familia = fifelse(is.na(rol_familia), rol, rol_familia), motivo_exclusion)],
                    F5c[, .(familias = .N), by = .(cohorte, rol_familia = rol, motivo_exclusion)],
                    by = c("cohorte", "rol_familia", "motivo_exclusion"), all = TRUE)
rol_motivo[is.na(familias), familias := 0L]
setorder(rol_motivo, cohorte, rol_familia, motivo_exclusion)
# Cuántas familias entran en cada pregunta y bloque (C7). "todas" = en todas las versiones;
# "solo_dentro" = anidadas en la condición (solo en las versiones dentro de cada condición, V3).
contar <- function(d, regla) d[, .(todas = sum(motivo_exclusion == "ninguno"),
                                   solo_dentro = sum(motivo_exclusion == "anidada en la condición"),
                                   regla = regla), by = .(cohorte, bloque)]
pasa <- F5c[motivo_exclusion %in% c("ninguno", "anidada en la condición") & rol != "clinica"]
tec <- pasa[rol == "tecnica"]
clin <- data.table(cohorte = opc$proyectos, bloque = "clínico (las 4 de diseño, V2/E2)",
                   todas = length(CLINICAS_DISENO), solo_dentro = 0L)
con_pregunta <- function(d, pregunta) { d <- copy(d); d[, pregunta := pregunta]; d }
clin_r <- function(regla) { d <- copy(clin); d[, regla := regla]; d }
preg <- rbindlist(list(
  con_pregunta(rbindlist(list(contar(pasa, "técnicas, patología y administrativas; anidadas solo dentro de cada condición"),
                              clin_r("bloque clínico aparte (V2)")), use.names = TRUE), "6, 7 y 13"),
  con_pregunta(contar(tec, "solo técnicas; las anidadas no entran (V3)")[, solo_dentro := 0L], "10a"),
  con_pregunta(contar(tec[nivel == "muestra"], "técnicas de nivel muestra; las anidadas no entran (V3)")[, solo_dentro := 0L], "10b (vía iii)"),
  con_pregunta(rbindlist(list(tec[, .(todas = .N, solo_dentro = 0L, regla = "técnicas (entre tumores; las anidadas entran)"), by = .(cohorte, bloque)],
                              clin_r("4 clínicas (V2)")), use.names = TRUE), "10d"),
  con_pregunta(rbindlist(list(contar(tec, "técnicas; técnica contra técnica solo entre las señaladas (script 5)"),
                              clin_r("4 clínicas (V2)")), use.names = TRUE), "14 (candidatas)")
), use.names = TRUE, fill = TRUE)
setcolorder(preg, c("cohorte", "pregunta", "bloque", "todas", "solo_dentro", "regla"))
setorder(preg, cohorte)

# ----------------------------------------------------------------- guardar ----
guardar_tabla(INFO, opc$salida, "0_archivos_y_campos.tsv")
guardar_tabla(estado_tab, opc$salida, "5a_campos_por_estado.tsv")
guardar_tabla(rol_motivo, opc$salida, "5a_rol_por_motivo.tsv")
guardar_tabla(preg, opc$salida, "5a_familias_por_pregunta.tsv")
guardar_tabla(C5b, opc$salida, "5b_campos.tsv")
cols5c <- c("cohorte", "familia", "tipo", "representante", "n_campos", "rol", "roles", "motivo_rol", "motivo_exclusion",
            "nivel", "n_grupos", "grupo_mas_chico", "completos", "bloque", "tipo_variable", "campos")
guardar_tabla(F5c[, cols5c, with = FALSE], opc$salida, "5c_familias.tsv")
guardar_tabla(D5, opc$salida, "5d_disponibilidad.tsv")
guardar_tabla(AF, opc$salida, "14base_archivo_por_familia.tsv")

# ----------------------------------------------------------------- informe ----
L <- character(0); add <- function(...) L <<- c(L, ...)
add("EXPLORACIÓN v0.2 · SCRIPT 4 · VARIABLES (parte 2: pregunta 5)",
    paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "Solo los archivos que entran (tumor primario y normal sólido). Este informe describe; no excluye archivos.",
    "Tablas en tablas/ (valores completos).", "",
    "Archivos y campos por cohorte (derivadas = placa, vial y porción del código de la alícuota de TCGA)",
    "    [tablas/0_archivos_y_campos.tsv]:", tabla_txt(INFO), "",
    "PREGUNTA 5. ¿Qué variables están registradas en cada cohorte y cuáles forman grupos?", "",
    "5a. Campos por rol (capa 2) y estado (capa 1). varia = puede formar grupos o es numérico; un numérico es continuo",
    "    aunque tenga un valor distinto por archivo (17/11) [tablas/5a_campos_por_estado.tsv]:", tabla_txt(estado_tab), "",
    "5a. Rol de la familia (técnica > patología > clínica > administrativa, punto 2.1) por motivo de exclusión (capa 1):",
    "    campos (para los que no forman familia, el rol del campo) y familias [tablas/5a_rol_por_motivo.tsv]:",
    tabla_txt(rol_motivo),
    paste0("    '", MOTIVO_POSTERIOR, "': campos de la lista de análisis que el GDC corrió después sobre el BAM"),
    "    (downstream_analyses); el orden de la lista es arbitrario. Excepción declarada del 02/12: no forman familias.",
    paste0("    '", MOTIVO_OTRA_MUESTRA, "': datos de la 2.ª y 3.ª muestra de una alícuota hecha con varias (samples.1,"),
    "    samples.2); los resume la variable derivada 'derivada.muestras_alicuota' (1, 2 o 3). Excepción del 02/12.", "",
    "5a. Familias que entran en cada pregunta, por bloque (C7). todas = en todas las versiones; solo_dentro = anidadas",
    "    en la condición, solo en las versiones dentro de cada condición (V3) [tablas/5a_familias_por_pregunta.tsv]:",
    tabla_txt(preg), "",
    "5b. Una fila por campo: tablas/5b_campos.tsv", "",
    "5c. Una fila por familia (nivel paciente/muestra, grupos, rol y motivo): tablas/5c_familias.tsv.",
    "    Familias técnicas que pasan la capa 1:")
for (p in opc$proyectos) {
  t <- F5c[cohorte == p & rol == "tecnica" & motivo_exclusion %in% c("ninguno", "anidada en la condición"),
           .(familia, tipo, representante, n_campos, nivel, n_grupos, grupo_mas_chico, motivo_exclusion)]
  add(paste0("  ", p, ":"), tabla_txt(t), "")
}
add(sprintf("5d. Disponibilidad por tipo de variable y cohorte (%s; %d tipo(s) declarados; las familias sin tipo se cuentan",
            opc$tipos, length(TIPOS$tipos)),
    "    por rol en la fila '(sin tipo)') [tablas/5d_disponibilidad.tsv]:", tabla_txt(D5), "",
    "Tabla archivo x familia para la pregunta 14 (script 5): tablas/14base_archivo_por_familia.tsv", "")
# ============================================ PARTE 3: PREGUNTAS 6 Y 7 ========
# Entradas nuevas (--metricas, carpeta tablas/ del script 2): 4base_extremos_por_archivo.tsv
# (extremo de cada archivo por métrica y umbral, MAD simple y doble) y 2b_metricas_por_archivo.tsv.
# Ítems: las familias de la 14base (técnicas, patología y administrativas que pasan la capa 1) y
# las 4 clínicas de diseno_<cohorte>.tsv (V2, E2; bloque aparte). Idénticas e identificadores ya
# no están (V3, E12). Anidadas en la condición: solo las versiones dentro de cada condición (V3).
#
# PREGUNTA 6 (¿los extremos se concentran en un grupo?). Por familia x grupo x métrica x umbral:
#   "extremo" para señalar (V1): MAD doble si la cohorte x condición x métrica es asimétrica
#   (usa_mad_doble del script 2, |Bowley| > 0,2), simple si no. Si la métrica es asimétrica en
#   alguna condición, la fila "simple" va al lado, para leer.
#   Señala: CMH exacta de una cola, estratos tumor / normal (V10); al lado Fisher de una cola con
#   todos, solo tumores y solo normales; Breslow-Day como aviso. Familias continuas: A de van
#   Elteren del valor del campo, extremos contra no extremos (E6).
#   q: BH por cohorte x bloque x versión x métrica x umbral, sobre todos los grupos y familias
#   continuas (V8). 6a = tabla completa; 6b = señalados (q < 0,05, versión V1).
#   6c: nivel y tipo de cada familia van como columnas de la 6a y la 6b.
# PREGUNTA 7 (¿algún grupo entero está corrido?). Por familia x métrica (las 11 del script 2):
#   Señala: Kruskal-Wallis estratificado por la condición, p por permutación adaptativa (V10,
#   E11); A de van Elteren por grupo (grupo contra el resto). Familias continuas: Spearman
#   estratificado (E6). Al lado: todos, solo tumores, solo normales (7a, 7c).
#   q: BH por cohorte x bloque x métrica (V8). 7b: q < 0,05, ordenadas por la mayor |A - 0,5|
#   con eta2_H al lado (V11). 7d: cajas de las técnicas, 5 primeras por eta2_H y 5 primeras por
#   |A - 0,5| (hasta 10 por cohorte).
# ------------------------------------------------------------------------------
cat(format(Sys.time(), "%H:%M:%S"), "parte 3: leyendo las métricas\n")
METRICAS_7 <- c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas", "frac_hebra2",
                "lecturas_totales_M", "genes_detectados", "pct_mito", "pct_ribosomal", "pct_gen_top")
col_ext <- c(paste0("extremo_", UMBRALES_EXTREMO), paste0("extremo_doble_", UMBRALES_EXTREMO))
EXT <- leer_tabla_validada(file.path(opc$metricas, "4base_extremos_por_archivo.tsv"),
                           c("cohorte", "archivo", "condicion", "entra", "metrica", "usa_mad_doble", col_ext))
MET <- leer_tabla_validada(file.path(opc$metricas, "2b_metricas_por_archivo.tsv"),
                           c("cohorte", "archivo", "entra", METRICAS_7), numericas = METRICAS_7)
a_logico <- function(x) { x <- toupper(trimws(as.character(x))); ifelse(x %in% c("TRUE", "T"), TRUE, ifelse(x %in% c("FALSE", "F"), FALSE, NA)) }
for (cn in c("usa_mad_doble", col_ext)) set(EXT, j = cn, value = a_logico(EXT[[cn]]))
EXT <- EXT[entra == "si" & cohorte %in% opc$proyectos]; MET <- MET[entra == "si" & cohorte %in% opc$proyectos]

# Ítems: familias de la 14base + las 4 clínicas de diseño
fam_info <- F5c[, .(cohorte, familia, nivel, motivo_exclusion, bloque, tipo_variable)]
VAR <- merge(AF, fam_info, by = c("cohorte", "familia"), all.x = TRUE, sort = FALSE)
clin <- rbindlist(lapply(opc$proyectos, function(p) {
  dis <- fread(file.path(opc$diseno, paste0("diseno_", p, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
  falta <- setdiff(c("file_id", CLINICAS_DISENO), names(dis))
  if (length(falta)) stop("diseno_", p, ".tsv: faltan columnas ", paste(falta, collapse = ", "), call. = FALSE)
  arch <- inv[cohorte == p & entra == "si"]
  d <- dis[match(arch$archivo, file_id)]
  rbindlist(lapply(CLINICAS_DISENO, function(v) {
    x <- d[[v]]; num <- v == "edad_diagnostico"
    data.table(cohorte = p, archivo = arch$archivo, condicion = arch$condicion, familia = paste0("clin.", v),
               representante = v, tipo = if (num) "continua" else "grupos",
               valor = if (num) x else agrupar(x), nivel = "paciente", motivo_exclusion = "ninguno",
               bloque = "clínico (las 4 de diseño, V2/E2)", tipo_variable = NA_character_)
  }))
}))
VAR <- rbindlist(list(VAR, clin), use.names = TRUE, fill = TRUE)
VAR[, anidada := motivo_exclusion == "anidada en la condición"]

# ------------------------------------------------------------- pregunta 6 ----
cat(format(Sys.time(), "%H:%M:%S"), "parte 3: pregunta 6\n")
fila6 <- function(ev, en, cond, anid) {
  # ev = extremo (lógico), en = en el grupo (lógico), cond = condición. Devuelve la fila de pruebas.
  ok <- !is.na(ev) & !is.na(en)
  ev <- ev[ok]; en <- en[ok]; cond <- cond[ok]
  f1 <- function(i) { if (!any(i) || !any(en[i]) || all(en[i])) return(list(razon_odds = NA_real_, p = NA_real_))
                      fisher_2x2(sum(en[i] & ev[i]), sum(en[i] & !ev[i]), sum(!en[i] & ev[i]), sum(!en[i] & !ev[i]), "mayor") }
  ft <- f1(cond == "tumor"); fn <- f1(cond == "normal")
  fa <- if (anid) list(razon_odds = NA_real_, p = NA_real_) else f1(rep(TRUE, length(ev)))
  cm <- if (anid) list(razon_odds = NA_real_, p = NA_real_) else cmh_exacta(ev, en, cond)
  bd <- if (anid) list(p = NA_real_, motivo = "anidada (V3)") else breslow_day(ev, en, cond)
  data.table(n_grupo = sum(en), tumores = sum(en & cond == "tumor"), normales = sum(en & cond == "normal"),
             ext_grupo = sum(en & ev), ext_resto = sum(!en & ev),
             or_senal = cm$razon_odds, p_senal = cm$p, or_todos = fa$razon_odds, p_todos = fa$p,
             or_tumores = ft$razon_odds, p_tumores = ft$p, or_normales = fn$razon_odds, p_normales = fn$p,
             p_breslow_day = bd$p, aviso_bd = if (!is.na(bd$p) && bd$p < 0.05) "efecto distinto entre condiciones" else "")
}
fila6_continua <- function(ev, x, cond, anid) {
  ok <- !is.na(ev) & !is.na(x); ev <- ev[ok]; x <- x[ok]; cond <- cond[ok]
  pa <- function(i) if (sum(ev[i]) && sum(!ev[i])) prob_A(x[i & ev], x[i & !ev]) else list(A = NA_real_, p = NA_real_)
  at <- pa(cond == "tumor"); an <- pa(cond == "normal")
  ve <- if (anid) list(A = NA_real_, p = NA_real_) else a_van_elteren(x, ev, cond)
  to <- if (anid) list(A = NA_real_, p = NA_real_) else pa(rep(TRUE, length(x)))
  data.table(n_grupo = length(x), tumores = sum(cond == "tumor"), normales = sum(cond == "normal"),
             ext_grupo = sum(ev), ext_resto = 0L, A_senal = ve$A, p_senal = ve$p, A_todos = to$A, p_todos = to$p,
             A_tumores = at$A, p_tumores = at$p, A_normales = an$A, p_normales = an$p)
}
R6 <- list()
for (p in opc$proyectos) {
  vp <- VAR[cohorte == p]; ep <- EXT[cohorte == p]
  cat(format(Sys.time(), "%H:%M:%S"), "  pregunta 6:", p, "\n")
  for (m in unique(ep$metrica)) {
    em <- ep[metrica == m]
    asim <- any(em$usa_mad_doble %in% TRUE)
    for (u in UMBRALES_EXTREMO) {
      simple <- em[[paste0("extremo_", u)]]; doble <- em[[paste0("extremo_doble_", u)]]
      senal <- ifelse(em$usa_mad_doble %in% TRUE, doble, simple)
      versiones <- if (asim) list(V1 = senal, simple = simple) else list(V1 = senal)
      for (vn in names(versiones)) {
        evv <- versiones[[vn]]
        if (!any(evv %in% TRUE)) next   # sin extremos con este umbral: nada que concentrar
        for (f in unique(vp$familia)) {
          vf <- vp[familia == f]; i <- match(vf$archivo, em$archivo)
          ev <- evv[i]; cond <- vf$condicion; anid <- vf$anidada[1]
          base <- data.table(cohorte = p, bloque = vf$bloque[1], familia = f, representante = vf$representante[1],
                             tipo = vf$tipo[1], nivel = vf$nivel[1], tipo_variable = vf$tipo_variable[1],
                             motivo_familia = vf$motivo_exclusion[1], metrica = m, umbral = u, version = vn)
          if (vf$tipo[1] == "grupos") {
            for (g in sort(unique(na.omit(vf$valor))))
              R6[[length(R6) + 1]] <- cbind(base, grupo = g, fila6(ev, vf$valor == g, cond, anid))
          } else {
            R6[[length(R6) + 1]] <- cbind(base, grupo = "(continua)", fila6_continua(ev, suppressWarnings(as.numeric(vf$valor)), cond, anid))
          }
        }
      }
    }
  }
}
T6 <- rbindlist(R6, fill = TRUE)
if (nrow(T6)) {
  T6[, `:=`(q_senal = ajustar_bh(p_senal), q_todos = ajustar_bh(p_todos), q_tumores = ajustar_bh(p_tumores),
            q_normales = ajustar_bh(p_normales)), by = .(cohorte, bloque, version, metrica, umbral)]
  setcolorder(T6, c("cohorte", "bloque", "familia", "representante", "tipo", "nivel", "tipo_variable", "motivo_familia",
                    "grupo", "metrica", "umbral", "version"))
}
T6b <- if (nrow(T6)) T6[version == "V1" & !is.na(q_senal) & q_senal < 0.05 & n_grupo >= MIN_GRUPO] else T6
if (nrow(T6b)) setorder(T6b, cohorte, bloque, metrica, umbral, q_senal)

# ------------------------------------------------------------- pregunta 7 ----
cat(format(Sys.time(), "%H:%M:%S"), "parte 3: pregunta 7 (permutaciones)\n")
R7 <- list(); R7g <- list()
for (p in opc$proyectos) {
  vp <- VAR[cohorte == p]; mp <- MET[cohorte == p]
  fams <- unique(vp[, .(familia, tipo, bloque, anidada)])
  for (m in METRICAS_7) {
    for (bl in unique(fams$bloque)) {
      fb <- fams[bloque == bl]
      n_perm <- sum(fb$tipo == "grupos" & !fb$anidada); maxm <- max_mezclas_tabla(n_perm); k_orden <- 0L
      for (f in fb$familia) {
        vf <- vp[familia == f]; y <- mp[[m]][match(vf$archivo, mp$archivo)]; cond <- vf$condicion; anid <- vf$anidada[1]
        base <- data.table(cohorte = p, bloque = bl, familia = f, representante = vf$representante[1], tipo = vf$tipo[1],
                           nivel = vf$nivel[1], tipo_variable = vf$tipo_variable[1], motivo_familia = vf$motivo_exclusion[1],
                           metrica = m)
        t_ <- cond == "tumor"; n_ <- cond == "normal"
        if (vf$tipo[1] == "grupos") {
          g <- vf$valor
          if (!anid) { k_orden <- k_orden + 1L; ks <- kw_estratificado(y, g, cond, maxm, semilla_prueba(k_orden)) } else
            ks <- list(H = NA_real_, gl = NA_integer_, eta2_H = NA_real_, p = NA_real_, n_mezclas = 0L)
          et <- if (anid) list(eta2_H = NA_real_, p = NA_real_) else eta2_h(y, g)
          eu <- eta2_h(y[t_], g[t_]); en <- eta2_h(y[n_], g[n_])
          gr <- rbindlist(lapply(sort(unique(na.omit(g))), function(gg) {
            en_g <- g == gg
            ve <- if (anid) list(A = NA_real_, p = NA_real_) else a_van_elteren(y, en_g, cond)
            a_t <- if (any(en_g & t_, na.rm = TRUE) && any(!en_g & t_, na.rm = TRUE)) prob_A(y[en_g & t_], y[!en_g & t_])$A else NA_real_
            a_n <- if (any(en_g & n_, na.rm = TRUE) && any(!en_g & n_, na.rm = TRUE)) prob_A(y[en_g & n_], y[!en_g & n_])$A else NA_real_
            data.table(grupo = gg, n = sum(en_g, na.rm = TRUE), tumores = sum(en_g & t_, na.rm = TRUE),
                       normales = sum(en_g & n_, na.rm = TRUE), mediana = median(y[en_g %in% TRUE], na.rm = TRUE),
                       A_senal = ve$A, p_A = ve$p, A_tumores = a_t, A_normales = a_n)
          }))
          R7g[[length(R7g) + 1]] <- cbind(base, gr)
          dmax <- if (anid) suppressWarnings(max(abs(c(gr$A_tumores, gr$A_normales) - 0.5), na.rm = TRUE)) else
            suppressWarnings(max(abs(gr$A_senal - 0.5), na.rm = TRUE))
          imax <- if (is.finite(dmax)) which.max(abs((if (anid) pmax(gr$A_tumores, gr$A_normales, na.rm = TRUE) else gr$A_senal) - 0.5)) else NA
          R7[[length(R7) + 1]] <- cbind(base, data.table(
            n_grupos = nrow(gr), medida = "eta2_H", efecto_senal = ks$eta2_H, p_senal = ks$p, n_mezclas = ks$n_mezclas,
            efecto_todos = et$eta2_H, p_todos = et$p, efecto_tumores = eu$eta2_H, p_tumores = eu$p,
            efecto_normales = en$eta2_H, p_normales = en$p,
            max_dist_A = if (is.finite(dmax)) dmax else NA_real_, grupo_mas_corrido = if (is.na(imax)) NA_character_ else gr$grupo[imax]))
        } else {
          x <- suppressWarnings(as.numeric(vf$valor))
          se <- if (anid) list(rho = NA_real_, rho2 = NA_real_, p = NA_real_) else spearman_estratificado(x, y, cond)
          so <- if (anid) list(rho = NA_real_, p = NA_real_) else spearman(x, y)
          st <- spearman(x[t_], y[t_]); sn <- spearman(x[n_], y[n_])
          R7[[length(R7) + 1]] <- cbind(base, data.table(
            n_grupos = NA_integer_, medida = "rho (estratificado)", efecto_senal = se$rho, p_senal = se$p, n_mezclas = 0L,
            efecto_todos = so$rho, p_todos = so$p, efecto_tumores = st$rho, p_tumores = st$p,
            efecto_normales = sn$rho, p_normales = sn$p, max_dist_A = NA_real_, grupo_mas_corrido = NA_character_))
        }
      }
    }
  }
}
T7 <- rbindlist(R7, fill = TRUE); T7g <- rbindlist(R7g, fill = TRUE)
if (nrow(T7)) {
  T7[, `:=`(q_senal = ajustar_bh(p_senal), q_todos = ajustar_bh(p_todos), q_tumores = ajustar_bh(p_tumores),
            q_normales = ajustar_bh(p_normales)), by = .(cohorte, bloque, metrica)]
  T7[, categoria := ifelse(medida == "eta2_H", categoria_eta2(efecto_senal), categoria_eta2(efecto_senal^2))]
}
T7b <- if (nrow(T7)) T7[!is.na(q_senal) & q_senal < 0.05] else T7
if (nrow(T7b)) { T7b[, orden := fifelse(is.na(max_dist_A), abs(efecto_senal) / 2, max_dist_A)]; setorder(T7b, cohorte, bloque, -orden); T7b[, orden := NULL] }

# 7d: figuras de cajas (técnicas señaladas; 5 por eta2_H y 5 por |A - 0,5|, hasta 10 por cohorte)
figs7 <- character(0)
for (p in opc$proyectos) {
  s <- T7b[cohorte == p & bloque == "técnico" & tipo == "grupos"]
  if (!nrow(s)) next
  elegidas <- unique(rbind(head(s[order(-efecto_senal)], 5), head(s[order(-max_dist_A)], 5))[, .(familia, representante, metrica)])
  for (k in seq_len(nrow(elegidas))) {
    f <- elegidas$familia[k]; m <- elegidas$metrica[k]
    vf <- VAR[cohorte == p & familia == f]; y <- MET[cohorte == p][[m]][match(vf$archivo, MET[cohorte == p]$archivo)]
    nombre <- sprintf("7d_%s_%s_%s", p, f, m)
    figs7 <- c(figs7, guardar_figura(function() {
      par(mar = c(9, 5, 4, 1))
      g <- factor(vf$valor)
      boxplot(y ~ g, las = 2, xlab = "", ylab = m, outline = FALSE, col = "grey90",
              main = sprintf("%s · %s\n%s", p, elegidas$representante[k], m), cex.main = 0.8, cex.axis = 0.7)
      stripchart(y ~ g, vertical = TRUE, method = "jitter", add = TRUE, pch = ifelse(vf$condicion == "tumor", 16, 1),
                 col = ifelse(vf$condicion == "tumor", "firebrick", "steelblue"), cex = 0.6)
      legend("topright", c("tumor", "normal"), pch = c(16, 1), col = c("firebrick", "steelblue"), cex = 0.7, bty = "n")
    }, opc$salida, nombre)[1])
  }
}

# ----------------------------------------------------- guardar e informar ----
guardar_tabla(T6, opc$salida, "6a_concentracion_extremos.tsv")
guardar_tabla(T6b, opc$salida, "6b_grupos_senalados.tsv")
guardar_tabla(T7, opc$salida, "7a_familias_por_metrica.tsv")
guardar_tabla(T7g, opc$salida, "7a_grupos_por_metrica.tsv")
guardar_tabla(T7b, opc$salida, "7b_familias_senaladas.tsv")
res6 <- if (nrow(T6b)) T6b[, .(grupos_senalados = .N, familias = uniqueN(familia)), by = .(cohorte, bloque)] else data.table()
res7 <- if (nrow(T7b)) T7b[, .(pares_familia_metrica = .N, familias = uniqueN(familia)), by = .(cohorte, bloque)] else data.table()
guardar_tabla(res6, opc$salida, "6b_resumen.tsv"); guardar_tabla(res7, opc$salida, "7b_resumen.tsv")
add("PREGUNTA 6. ¿Los extremos se concentran en algún grupo? (V1, V8, V10, E6)",
    "    Señala: CMH exacta de una cola (estratos tumor/normal); continuas: A de van Elteren. Extremo para señalar: MAD doble",
    "    donde la métrica es asimétrica (|Bowley| > 0,2), simple en el resto (V1; filas 'simple' al lado). q: BH por cohorte x",
    "    bloque x versión x métrica x umbral. Anidadas: solo Fisher dentro de cada condición (V3). Tabla completa:",
    "    [tablas/6a_concentracion_extremos.tsv]. Columnas nivel y tipo_variable = salida 6c.",
    "6b. Grupos señalados (versión V1, q < 0,05, >= 3 archivos), por cohorte y bloque [tablas/6b_resumen.tsv]:", tabla_txt(res6), "",
    "    Detalle [tablas/6b_grupos_senalados.tsv]; primeras 25 filas técnicas por cohorte (por q):")
for (p in opc$proyectos) {
  t <- if (nrow(T6b)) head(T6b[cohorte == p & bloque == "técnico"][order(q_senal)], 25) else T6b
  add(paste0("  ", p, ":"), tabla_txt(if (nrow(t)) t[, .(representante, grupo, metrica, umbral, n_grupo, tumores, normales,
                                                          ext_grupo, ext_resto, or_senal, q_senal, aviso_bd)] else t), "")
}
add("PREGUNTA 7. ¿Algún grupo entero está corrido? (V10, V11, E6, E11)",
    "    Señala: Kruskal-Wallis estratificado por la condición (p por permutación adaptativa) y, por grupo, A de van Elteren;",
    "    continuas: Spearman estratificado. q: BH por cohorte x bloque x métrica. Versiones todos / tumores / normales al lado",
    "    (7c). Tabla por familia: [tablas/7a_familias_por_metrica.tsv]",
    "    Tabla por grupo (n, mediana, A de van Elteren, A dentro de cada condición): [tablas/7a_grupos_por_metrica.tsv]",
    "7b. Familias señaladas (q < 0,05), ordenadas por la mayor |A - 0,5| (V11) [tablas/7b_resumen.tsv]:", tabla_txt(res7), "",
    "    Detalle [tablas/7b_familias_senaladas.tsv]; primeras 25 técnicas por cohorte:")
for (p in opc$proyectos) {
  t <- if (nrow(T7b)) head(T7b[cohorte == p & bloque == "técnico"], 25) else T7b
  add(paste0("  ", p, ":"), tabla_txt(if (nrow(t)) t[, .(representante, metrica, medida, efecto_senal, categoria, q_senal,
                                                          max_dist_A, grupo_mas_corrido, n_mezclas)] else t), "")
}
add("7d. Figuras de cajas (figuras/7d_*.png y .pdf):", if (length(figs7)) paste("   ", figs7) else "    (ninguna: sin familias técnicas señaladas)", "")
# ============================================ PARTE 4: PREGUNTA 10 ============
# Solo familias técnicas (V2: la clínica no entra en la 10a ni en la 10b); idénticas a la condición,
# identificadores (V3, E12) y anidadas en la condición (V3) no entran en 10a ni 10b.
# 10a (todos los archivos, descriptiva): por familia de grupos y grupo, tabla 2x2 condición x
#   (grupo / resto), Fisher de dos colas y razón de odds; grupos de una sola condición marcados.
#   Familias continuas: A tumor contra normal (Mann-Whitney) [detalle de implementación]. q: BH por
#   cohorte sobre todas las filas. Proporción de tumores de la cohorte en 10a_proporcion_cohorte.tsv (20/11).
# 10b (pares, vía iii; V4): solo pacientes con un archivo de tumor y uno de normal; familias técnicas
#   de nivel muestra. Grupos: pares concordantes y discordantes; por grupo, entre los discordantes
#   que lo tocan, cuántos lo tienen en el tumor y cuántos en el normal; binomial contra 50 %.
#   Continuas (solo campos con más de 10 valores, V9): Wilcoxon de rangos con signo sobre
#   Delta = tumor - normal (E7). q: BH por cohorte sobre todos los grupos y continuas (V8).
#   10b_pares_usados.tsv y 10b_pares_excluidos.tsv: pares perdidos por V4, con alícuota, placa,
#   extremo (V1, métricas de destino) y atípico (script 3), por archivo.
# 10c: familias alineadas (q < 0,05 en algún grupo o continua) y su N por cohorte.
# 10d (V2 punto 2): pacientes con tumor, con par / sin par. Técnicas (anidadas incluidas) y las 4
#   clínicas. Nivel paciente: un valor por paciente; nivel muestra: valor del tumor, solo pacientes
#   con un archivo de tumor. Grupos < 3 pacientes -> "(otros)". 2 grupos: Fisher; más: V de Cramér
#   con permutación adaptativa (E11); continuas: A (con par > sin par) y Mann-Whitney. Por grupo:
#   Fisher grupo contra el resto. q: BH por cohorte x bloque (técnico / clínico), aparte familias y grupos.
# ------------------------------------------------------------------------------
cat(format(Sys.time(), "%H:%M:%S"), "parte 4: pregunta 10\n")
METRICAS_DESTINO <- c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas")
reagrupar <- function(x) {   # grupos < MIN_GRUPO -> "(otros)"; "(otros)" < MIN_GRUPO -> NA (unidades ya sin NA = "(sin dato)")
  n <- table(x[!is.na(x)]); chicos <- names(n)[n < MIN_GRUPO]
  x[x %in% chicos] <- "(otros)"
  if (sum(x %in% "(otros)") < MIN_GRUPO) x[x %in% "(otros)"] <- NA
  x
}
solo_continuo <- C5b[!is.na(familia_continua), .(solo_continuo = all(tratamiento == "continuo")), by = .(cohorte, familia = familia_continua)]
ATI <- NULL
if (!is.null(opc$expresion)) {
  col_at <- paste0("atipico_spearman_", UMBRALES_EXTREMO)
  ATI <- leer_tabla_validada(file.path(opc$expresion, "4atipico_por_archivo.tsv"), c("cohorte", "archivo", col_at))
  for (cn in col_at) set(ATI, j = cn, value = a_logico(ATI[[cn]]))
}
R10a <- list(); R10p <- list(); R10b <- list(); R10f <- list(); R10u <- list(); R10x <- list()
R10d <- list(); R10dg <- list(); R10dx <- list()
for (p in opc$proyectos) {
  ip <- inv[cohorte == p & entra == "si"]; vp <- VAR[cohorte == p]
  fp <- F5c[cohorte == p & rol == "tecnica"]
  R10p[[p]] <- data.table(cohorte = p, archivos = nrow(ip), tumores = sum(ip$condicion == "tumor"),
                          normales = sum(ip$condicion == "normal"), prop_tumores = mean(ip$condicion == "tumor"))
  # ---------------------------------------------------------------- 10a
  for (f in fp[motivo_exclusion == "ninguno"]$familia) {
    vf <- vp[familia == f]; cond <- vf$condicion; fi <- fp[familia == f]
    base <- data.table(cohorte = p, familia = f, representante = fi$representante, tipo = fi$tipo, nivel = fi$nivel)
    if (fi$tipo == "grupos") {
      for (g in sort(unique(na.omit(vf$valor)))) {
        en <- vf$valor %in% g; fuera <- is.na(vf$valor)
        a <- sum(en & cond == "tumor"); b <- sum(en & cond == "normal")
        c_ <- sum(!en & !fuera & cond == "tumor"); d <- sum(!en & !fuera & cond == "normal")
        fx <- fisher_2x2(a, b, c_, d, "dos")
        R10a[[length(R10a) + 1]] <- cbind(base, data.table(grupo = g, n = a + b, tumores = a, normales = b,
          prop_tumores_grupo = a / (a + b), prop_tumores_resto = c_ / (c_ + d), razon_odds = fx$razon_odds, A = NA_real_, p = fx$p,
          una_condicion = a == 0 || b == 0))
      }
    } else {
      x <- suppressWarnings(as.numeric(vf$valor)); pa <- prob_A(x[cond == "tumor"], x[cond == "normal"])
      R10a[[length(R10a) + 1]] <- cbind(base, data.table(grupo = "(continua)", n = sum(!is.na(x)),
        tumores = sum(!is.na(x) & cond == "tumor"), normales = sum(!is.na(x) & cond == "normal"),
        prop_tumores_grupo = NA_real_, prop_tumores_resto = NA_real_, razon_odds = NA_real_, A = pa$A, p = pa$p, una_condicion = NA))
    }
  }
  # ---------------------------------------------------------------- 10b (V4)
  nT <- ip[condicion == "tumor", .N, by = paciente]; nN <- ip[condicion == "normal", .N, by = paciente]
  cuenta <- merge(nT, nN, by = "paciente", all = TRUE, suffixes = c("_t", "_n"))
  cuenta[is.na(N_t), N_t := 0L]; cuenta[is.na(N_n), N_n := 0L]
  con_par <- cuenta[N_t >= 1 & N_n >= 1]; usados <- con_par[N_t == 1 & N_n == 1]$paciente
  excl <- con_par[!(paciente %in% usados)]
  R10u[[p]] <- data.table(cohorte = p, pares_totales = nrow(con_par), pares_usados = length(usados), pares_excluidos = nrow(excl))
  if (nrow(excl)) {
    ax <- ip[paciente %in% excl$paciente, .(paciente, archivo, condicion)]
    ax <- merge(ax, excl[, .(paciente, archivos_tumor = N_t, archivos_normal = N_n)], by = "paciente")
    dis <- fread(file.path(opc$diseno, paste0("diseno_", p, ".tsv")), colClasses = "character")
    ax[, alicuota := if ("alicuota" %in% names(dis)) dis$alicuota[match(archivo, dis$file_id)] else NA_character_]
    fpl <- fp[representante == "derivada.placa"]$familia
    ax[, placa := if (length(fpl)) vp[familia == fpl[1]]$valor[match(archivo, vp[familia == fpl[1]]$archivo)] else NA_character_]
    ex <- EXT[cohorte == p & metrica %in% METRICAS_DESTINO]
    for (u in UMBRALES_EXTREMO) {
      v1 <- ifelse(ex$usa_mad_doble %in% TRUE, ex[[paste0("extremo_doble_", u)]], ex[[paste0("extremo_", u)]])
      e_arch <- tapply(v1 %in% TRUE, ex$archivo, any)
      set(ax, j = paste0("extremo_destino_", u), value = unname(e_arch[ax$archivo]) %in% TRUE)
      set(ax, j = paste0("atipico_", u), value = if (is.null(ATI)) "no leído" else
        as.character(ATI[cohorte == p][[paste0("atipico_spearman_", u)]][match(ax$archivo, ATI[cohorte == p]$archivo)]))
    }
    setorder(ax, paciente, condicion, archivo); R10x[[p]] <- cbind(data.table(cohorte = p), ax)
  }
  pares <- data.table(paciente = usados,
                      at = ip[condicion == "tumor"]$archivo[match(usados, ip[condicion == "tumor"]$paciente)],
                      an = ip[condicion == "normal"]$archivo[match(usados, ip[condicion == "normal"]$paciente)])
  sc <- solo_continuo[cohorte == p]
  for (f in fp[motivo_exclusion == "ninguno" & nivel == "muestra"]$familia) {
    vf <- vp[familia == f]; fi <- fp[familia == f]
    if (fi$tipo == "continua" && !isTRUE(sc[familia == f]$solo_continuo)) next   # <= 10 valores: va como grupos (V9, E7)
    vt <- vf$valor[match(pares$at, vf$archivo)]; vn <- vf$valor[match(pares$an, vf$archivo)]
    base <- data.table(cohorte = p, familia = f, representante = fi$representante, tipo = fi$tipo)
    if (fi$tipo == "grupos") {
      ev <- !is.na(vt) & !is.na(vn); disc <- ev & vt != vn
      R10f[[length(R10f) + 1]] <- cbind(base, data.table(pares_evaluables = sum(ev), concordantes = sum(ev & !disc),
                                                         discordantes = sum(disc), prop_discordantes = if (sum(ev)) sum(disc) / sum(ev) else NA_real_))
      for (g in sort(unique(na.omit(c(vt[ev], vn[ev]))))) {
        kt <- sum(disc & vt == g); kn <- sum(disc & vn == g)
        R10b[[length(R10b) + 1]] <- cbind(base, data.table(grupo = g, disc_tumor_en_grupo = kt, disc_normal_en_grupo = kn,
          prop_tumor = if (kt + kn) kt / (kt + kn) else NA_real_, p = binomial_50(kt, kt + kn),
          n_mayor = NA_integer_, n_menor = NA_integer_, n_igual = NA_integer_, mediana_delta = NA_real_))
      }
    } else {
      w <- wilcoxon_delta(suppressWarnings(as.numeric(vt) - as.numeric(vn)))
      R10f[[length(R10f) + 1]] <- cbind(base, data.table(pares_evaluables = w$n_pares, concordantes = w$n_igual,
                                                         discordantes = w$n_pares - w$n_igual, prop_discordantes = NA_real_))
      R10b[[length(R10b) + 1]] <- cbind(base, data.table(grupo = "(continua)", disc_tumor_en_grupo = NA_integer_,
        disc_normal_en_grupo = NA_integer_, prop_tumor = w$prop_mayor, p = w$p,
        n_mayor = w$n_mayor, n_menor = w$n_menor, n_igual = w$n_igual, mediana_delta = w$mediana))
    }
  }
  # ---------------------------------------------------------------- 10d (V2, punto 2)
  pt <- cuenta[N_t >= 1]; par <- setNames(pt$N_n >= 1, pt$paciente); un_tumor <- pt[N_t == 1]$paciente
  R10dx[[p]] <- if (nrow(pt[N_t > 1])) data.table(cohorte = p, paciente = pt[N_t > 1]$paciente, archivos_tumor = pt[N_t > 1]$N_t,
                                                   tiene_par = pt[N_t > 1]$N_n >= 1) else NULL
  tum <- ip[condicion == "tumor"]
  items <- rbind(fp[motivo_exclusion %in% c("ninguno", "anidada en la condición"), .(familia, representante, tipo, nivel, bloque = "técnico")],
                 unique(vp[startsWith(familia, "clin."), .(familia, representante, tipo, nivel, bloque = "clínico")]))
  for (bl in c("técnico", "clínico")) {
    it <- items[bloque == bl]; m_perm <- 0L; prep <- list()
    for (k in seq_len(nrow(it))) {
      f <- it$familia[k]; vf <- vp[familia == f & condicion == "tumor"]
      pac_u <- if (it$nivel[k] == "muestra") un_tumor else pt$paciente
      arch <- tum$archivo[match(pac_u, tum$paciente)]
      val <- vf$valor[match(arch, vf$archivo)]
      if (it$tipo[k] == "grupos") { val <- reagrupar(val); kgr <- uniqueN(na.omit(val)); if (kgr > 2) m_perm <- m_perm + 1L }
      prep[[k]] <- list(pac = pac_u, val = val)
    }
    maxm <- max_mezclas_tabla(m_perm); orden <- 0L
    for (k in seq_len(nrow(it))) {
      f <- it$familia[k]; pac_u <- prep[[k]]$pac; val <- prep[[k]]$val; tp <- par[pac_u]
      base <- data.table(cohorte = p, bloque = bl, familia = f, representante = it$representante[k], tipo = it$tipo[k],
                         nivel = it$nivel[k], pacientes = sum(!is.na(val)), con_par = sum(!is.na(val) & tp), sin_par = sum(!is.na(val) & !tp))
      ok <- !is.na(val)
      if (it$tipo[k] == "grupos") {
        gs <- sort(unique(val[ok]))
        if (length(gs) < 2 || length(unique(tp[ok])) < 2) {
          R10d[[length(R10d) + 1]] <- cbind(base, data.table(n_grupos = length(gs), prueba = "no evaluable", efecto = NA_real_, V_nulo = NA_real_, p = NA_real_, n_mezclas = 0L)); next }
        if (length(gs) == 2) {
          a1 <- val[ok] == gs[1]; t1 <- tp[ok]
          fx <- fisher_2x2(sum(a1 & t1), sum(a1 & !t1), sum(!a1 & t1), sum(!a1 & !t1), "dos")
          R10d[[length(R10d) + 1]] <- cbind(base, data.table(n_grupos = 2L, prueba = "Fisher", efecto = fx$razon_odds, V_nulo = NA_real_, p = fx$p, n_mezclas = 0L))
        } else {
          orden <- orden + 1L; vc <- v_cramer_perm(val[ok], tp[ok], maxm, semilla_prueba(orden))
          R10d[[length(R10d) + 1]] <- cbind(base, data.table(n_grupos = length(gs), prueba = "V de Cramér (permutación)", efecto = vc$V, V_nulo = vc$V_nulo, p = vc$p, n_mezclas = vc$n_mezclas))
        }
        for (g in gs) {
          en <- val[ok] == g; t1 <- tp[ok]
          fx <- fisher_2x2(sum(en & t1), sum(en & !t1), sum(!en & t1), sum(!en & !t1), "dos")
          R10dg[[length(R10dg) + 1]] <- cbind(base[, .(cohorte, bloque, familia, representante)],
            data.table(grupo = g, n = sum(en), con_par = sum(en & t1), sin_par = sum(en & !t1), razon_odds = fx$razon_odds, p = fx$p))
        }
      } else {
        x <- suppressWarnings(as.numeric(val)); ok <- !is.na(x)
        pa <- if (any(tp[ok]) && any(!tp[ok])) prob_A(x[ok & tp], x[ok & !tp]) else list(A = NA_real_, p = NA_real_)
        R10d[[length(R10d) + 1]] <- cbind(base, data.table(n_grupos = NA_integer_, prueba = if (is.na(pa$p)) "no evaluable" else "A (con par > sin par), Mann-Whitney",
                                                           efecto = pa$A, V_nulo = NA_real_, p = pa$p, n_mezclas = 0L))
      }
    }
  }
}
T10a <- rbindlist(R10a, fill = TRUE); if (nrow(T10a)) T10a[, q := ajustar_bh(p), by = cohorte]
T10p <- rbindlist(R10p)
T10b <- rbindlist(R10b, fill = TRUE); if (nrow(T10b)) T10b[, q := ajustar_bh(p), by = cohorte]
T10f <- rbindlist(R10f, fill = TRUE)
if (nrow(T10f)) {
  qmin <- if (nrow(T10b)) T10b[, .(q_min = suppressWarnings(min(q, na.rm = TRUE))), by = .(cohorte, familia)] else data.table(cohorte = character(0), familia = character(0), q_min = numeric(0))
  T10f <- merge(T10f, qmin, by = c("cohorte", "familia"), all.x = TRUE, sort = FALSE)
  T10f[!is.finite(q_min), q_min := NA_real_]; T10f[, alineada := !is.na(q_min) & q_min < 0.05]
}
T10u <- rbindlist(R10u); T10x <- rbindlist(R10x, fill = TRUE)
if (!nrow(T10x)) T10x <- data.table(cohorte = character(0), paciente = character(0), archivo = character(0))
T10c <- data.table(cohorte = opc$proyectos)
T10c[, `:=`(familias_evaluadas = vapply(cohorte, function(x) if (nrow(T10f)) sum(T10f$cohorte == x) else 0L, 1L),
            alineadas = vapply(cohorte, function(x) if (nrow(T10f)) sum(T10f$cohorte == x & T10f$alineada) else 0L, 1L))]
T10d <- rbindlist(R10d, fill = TRUE); if (nrow(T10d)) T10d[, q := ajustar_bh(p), by = .(cohorte, bloque)]
T10dg <- rbindlist(R10dg, fill = TRUE); if (nrow(T10dg)) T10dg[, q := ajustar_bh(p), by = .(cohorte, bloque)]
T10dx <- rbindlist(R10dx); if (!nrow(T10dx)) T10dx <- data.table(cohorte = character(0), paciente = character(0), archivos_tumor = integer(0), tiene_par = logical(0))

guardar_tabla(T10p, opc$salida, "10a_proporcion_cohorte.tsv")
guardar_tabla(T10a, opc$salida, "10a_grupos_condicion.tsv")
guardar_tabla(T10u, opc$salida, "10b_pares_usados.tsv")
guardar_tabla(T10x, opc$salida, "10b_pares_excluidos.tsv")
guardar_tabla(T10f, opc$salida, "10b_familias.tsv")
guardar_tabla(T10b, opc$salida, "10b_grupos.tsv")
guardar_tabla(T10c, opc$salida, "10c_resumen.tsv")
guardar_tabla(T10d, opc$salida, "10d_representatividad.tsv")
guardar_tabla(T10dg, opc$salida, "10d_grupos.tsv")
guardar_tabla(T10dx, opc$salida, "10d_pacientes_varios_tumores.tsv")
res10a <- if (nrow(T10a)) T10a[, .(filas = .N, q_menor_005 = sum(q < 0.05, na.rm = TRUE), una_condicion = sum(una_condicion %in% TRUE)), by = cohorte] else data.table()
add("PREGUNTA 10. ¿Las variables técnicas tienen otra proporción de tumores y normales? (V3, V4, V8, E7)",
    "    Solo familias técnicas; sin idénticas, identificadores ni anidadas en la condición.",
    "10a. Todos los archivos (descriptiva). Proporción de la cohorte [tablas/10a_proporcion_cohorte.tsv]:", tabla_txt(T10p),
    "    Fisher de dos colas por grupo (continuas: A tumor contra normal); q: BH por cohorte [tablas/10a_grupos_condicion.tsv]:",
    tabla_txt(res10a), "",
    "10b. Pares (vía iii; V4: solo pacientes con un archivo por condición) [tablas/10b_pares_usados.tsv]:", tabla_txt(T10u),
    "    Pacientes excluidos, por archivo (alícuota, placa, extremo V1 en métricas de destino, atípico del script 3)",
    "    [tablas/10b_pares_excluidos.tsv]:", tabla_txt(T10x), "",
    "    Por familia (concordantes / discordantes; continuas: Delta = 0 / distinto de 0) [tablas/10b_familias.tsv]; por grupo",
    "    (binomial contra 50 %; continuas: Wilcoxon de rangos con signo) [tablas/10b_grupos.tsv]. q: BH por cohorte.",
    "10c. Variables de nivel muestra alineadas dentro de los pares (q < 0,05) [tablas/10c_resumen.tsv]:", tabla_txt(T10c))
for (p in opc$proyectos) {
  t <- if (nrow(T10f)) T10f[cohorte == p & alineada == TRUE][order(q_min)] else T10f
  add(paste0("  ", p, ": familias alineadas"), tabla_txt(if (nrow(t)) t[, .(representante, tipo, pares_evaluables, concordantes, discordantes, prop_discordantes, q_min)] else t), "")
}
res10d <- if (nrow(T10d)) T10d[, .(familias = .N, evaluables = sum(prueba != "no evaluable"), q_menor_005 = sum(q < 0.05, na.rm = TRUE)), by = .(cohorte, bloque)] else data.table()
add("10d. Representatividad de los pares: pacientes con tumor, con par contra sin par (V2 punto 2). q: BH por cohorte x bloque",
    "    [tablas/10d_representatividad.tsv]", "    Por grupo (Fisher grupo contra el resto): [tablas/10d_grupos.tsv]", tabla_txt(res10d),
    "    Pacientes con más de un archivo de tumor, fuera de las familias de nivel muestra [tablas/10d_pacientes_varios_tumores.tsv]:",
    tabla_txt(T10dx), "")
for (p in opc$proyectos) {
  coh <- p   # T10d tiene una columna "p": sin esto, "cohorte == p" compara con el p-valor
  t <- if (nrow(T10d)) T10d[cohorte == coh & !is.na(q) & q < 0.05][order(bloque, q)] else T10d
  add(paste0("  ", p, ": q < 0,05"), tabla_txt(if (nrow(t)) t[, .(bloque, representante, nivel, pacientes, con_par, sin_par, prueba, efecto, q)] else t), "")
}
# ============================================ PARTE 5: PREGUNTA 13 ============
# Tres PCA por cohorte (todos, tumores, normales; script 3), 10 ejes. Ítems: las 11 métricas, las
# familias de la 14base y las 4 clínicas. En la PCA de todos no entran las anidadas (V3).
# Por ítem x eje: familias con grupos -> eta2_H (todos: Kruskal-Wallis estratificado por la
#   condición, p por permutación adaptativa, V12, E11; tumores / normales: Kruskal-Wallis, p
#   asintótico) y color = 2 x |A - 0,5| del grupo más corrido (A de van Elteren); métricas y
#   familias continuas -> rho (todos: Spearman estratificado; si no, Spearman), fracción = rho2,
#   color = |rho| (V11). Al lado: R2 sin estratificar (decisión 4).
# q: BH por cohorte x PCA x bloque sobre ítems x 10 ejes (V8; métricas dentro del bloque técnico).
# 13a: tabla completa; por ítem, % ponderado = suma de fracción x % del eje en los ejes con
#   q < 0,05, y categoría (Cohen) de la mayor fracción con q < 0,05 (E9). Vía (ii): técnicas
#   (familias y métricas) con q < 0,05 en algún eje, por % ponderado. Por eje: ítem técnico más asociado.
# 13b: figura por cohorte y PCA: 11 métricas, 4 clínicas y 15 familias técnicas (q < 0,05;
#   orden por la mayor fracción; empate: menor q; E8). Asterisco: q < 0,05.
# 13c: voraz con k adaptativo sobre la vía (ii) de esa PCA (E9, punto 1); cada elegida en sus 2
#   ejes de mayor fracción; familias: 5 grupos más corridos en color; métricas: degradé por
#   percentil. En la PCA de todos, además ejes 1 y 2 por tumor / normal.
# 13d: 50 genes de más peso (valor absoluto) en cada eje dibujado en la 13c (V7, E9).
# ------------------------------------------------------------------------------
cat(format(Sys.time(), "%H:%M:%S"), "parte 5: pregunta 13\n")
PUN <- leer_tabla_validada(file.path(opc$expresion, "13base_pca_puntajes.tsv"),
                           c("cohorte", "archivo", "condicion", "conjunto", paste0("PC", 1:10)), numericas = paste0("PC", 1:10))
VARZ <- leer_tabla_validada(file.path(opc$expresion, "13base_pca_varianza.tsv"),
                            c("cohorte", "conjunto", "eje", "pct_variacion"), numericas = "pct_variacion")
EJES <- paste0("PC", 1:10); CONJ <- c("todos", "tumores", "normales"); N_GENES_13D <- 50L; N_FAM_13B <- 15L
R13 <- list(); R13c <- list(); R13d <- list(); figs13 <- character(0)
for (p in opc$proyectos) for (cj in CONJ) {
  pu <- PUN[cohorte == p & conjunto == cj]
  if (!nrow(pu)) next
  pct <- VARZ[cohorte == p & conjunto == cj]$pct_variacion[match(EJES, VARZ[cohorte == p & conjunto == cj]$eje)]
  cond <- pu$condicion; todos <- cj == "todos"
  cat(format(Sys.time(), "%H:%M:%S"), "  pregunta 13:", p, cj, "\n")
  # ítems: lista de (nombre, bloque, tipo, valores alineados con pu$archivo)
  items <- list()
  for (m in METRICAS_7) items[[m]] <- list(familia = m, representante = m, bloque = "técnico", clase = "métrica",
                                         tipo = "continua", x = MET[cohorte == p][[m]][match(pu$archivo, MET[cohorte == p]$archivo)])
  vp <- VAR[cohorte == p]
  for (f in unique(vp$familia)) {
    vf <- vp[familia == f]
    if (todos && vf$anidada[1]) next
    x <- vf$valor[match(pu$archivo, vf$archivo)]
    if (vf$tipo[1] == "grupos") { x <- reagrupar(x); if (uniqueN(na.omit(x)) < 2) next } else {
      x <- suppressWarnings(as.numeric(x)); if (sum(!is.na(x)) < 3 || uniqueN(na.omit(x)) < 2) next }
    bl <- sub(" \\(.*", "", vf$bloque[1])
    items[[f]] <- list(familia = f, representante = vf$representante[1], bloque = bl, clase = "familia", tipo = vf$tipo[1], x = x)
  }
  n_perm <- if (todos) 10L * sum(vapply(items, function(it) it$tipo == "grupos" && it$bloque == "técnico", logical(1))) else 0L
  orden <- 0L; filas <- list()
  for (it in items) {
    maxm <- max_mezclas_tabla(if (todos) 10L * sum(vapply(items, function(z) z$tipo == "grupos" && z$bloque == it$bloque, logical(1))) else 0L)
    for (e in seq_along(EJES)) {
      y <- pu[[EJES[e]]]
      if (it$tipo == "grupos") {
        g <- it$x
        if (todos) { orden <- orden + 1L; ks <- kw_estratificado(y, g, cond, maxm, semilla_prueba(orden)); fr <- ks$eta2_H; pv <- ks$p; nm <- ks$n_mezclas } else {
          ks <- eta2_h(y, g); fr <- ks$eta2_H; pv <- ks$p; nm <- 0L }
        dA <- suppressWarnings(max(vapply(sort(unique(na.omit(g))), function(gg) abs(a_van_elteren(y, g == gg, cond)$A - 0.5), numeric(1)), na.rm = TRUE))
        ok <- !is.na(g); r2 <- if (sum(ok) > 2) summary(lm(y[ok] ~ factor(g[ok])))$r.squared else NA_real_
        filas[[length(filas) + 1]] <- data.table(efecto = fr, color = if (is.finite(dA)) 2 * dA else NA_real_, fraccion = fr, p = pv, n_mezclas = nm, R2 = r2)
      } else {
        x <- it$x
        s <- if (todos) spearman_estratificado(x, y, cond) else { z <- spearman(x, y); list(rho = z$rho, rho2 = z$rho^2, p = z$p) }
        ok <- !is.na(x); r2 <- if (sum(ok) > 2 && uniqueN(x[ok]) > 1) cor(x[ok], y[ok])^2 else NA_real_
        filas[[length(filas) + 1]] <- data.table(efecto = s$rho, color = abs(s$rho), fraccion = s$rho2, p = s$p, n_mezclas = 0L, R2 = r2)
      }
      filas[[length(filas)]] <- cbind(data.table(cohorte = p, pca = cj, bloque = it$bloque, familia = it$familia,
                                                 representante = it$representante, clase = it$clase, tipo = it$tipo,
                                                 eje = EJES[e], pct_eje = pct[e]), filas[[length(filas)]])
    }
  }
  t13 <- rbindlist(filas); t13[, q := ajustar_bh(p), by = bloque]; R13[[length(R13) + 1]] <- t13
  # ---------------------------------------------------------------- 13c (voraz) y 13d
  pond <- t13[!is.na(q) & q < 0.05, .(ponderado = sum(fraccion * pct_eje, na.rm = TRUE)), by = .(familia)]
  via <- t13[bloque == "técnico" & familia %in% pond$familia, unique(familia)]
  if (!length(via)) next
  cand <- lapply(items[via], `[[`, "x"); names(cand) <- via
  vz <- cobertura_voraz(as.matrix(pu[, EJES, with = FALSE]), pct, cand, estratos = if (todos) cond else NULL)
  if (nrow(vz$curva)) R13c[[length(R13c) + 1]] <- cbind(data.table(cohorte = p, pca = cj, k = vz$k, referencia = vz$referencia,
                                                                   representante = vapply(vz$curva$variable, function(v) items[[v]]$representante, "")), vz$curva)
  ejes_dib <- character(0)
  pal <- c("firebrick", "steelblue", "darkgreen", "darkorange", "purple")
  dibujar_par <- function(nombre, ex, ey, col, leyenda, titulo) {
    figs13 <<- c(figs13, guardar_figura(function() {
      par(mar = c(5, 5, 4, 10), xpd = TRUE)
      plot(pu[[ex]], pu[[ey]], col = col, pch = ifelse(cond == "tumor", 16, 1), cex = 0.7,
           xlab = sprintf("%s (%.1f %%)", ex, pct[match(ex, EJES)]), ylab = sprintf("%s (%.1f %%)", ey, pct[match(ey, EJES)]),
           main = titulo, cex.main = 0.75)
      if (!is.null(leyenda)) legend("topright", inset = c(-0.32, 0), legend = names(leyenda), col = leyenda, pch = 16, cex = 0.65, bty = "n")
    }, opc$salida, nombre)[1])
  }
  for (v in vz$elegidas) {
    tv <- t13[familia == v][order(-fraccion)]; ej2 <- tv$eje[1:2]; ejes_dib <- union(ejes_dib, ej2)
    it <- items[[v]]
    titulo <- sprintf("%s · %s · %s\n%s: fracción %.3f (q %.2g); %s: fracción %.3f (q %.2g)", p, cj, it$representante,
                      ej2[1], tv$fraccion[1], tv$q[1], ej2[2], tv$fraccion[2], tv$q[2])
    if (it$tipo == "grupos") {
      gs <- sort(unique(na.omit(it$x)))
      dA <- vapply(gs, function(gg) max(abs(c(a_van_elteren(pu[[ej2[1]]], it$x == gg, cond)$A, a_van_elteren(pu[[ej2[2]]], it$x == gg, cond)$A) - 0.5), na.rm = TRUE), numeric(1))
      top <- head(gs[order(-dA)], 5); colg <- setNames(pal[seq_along(top)], top)
      col <- ifelse(it$x %in% top, colg[it$x], "grey80"); col[is.na(col)] <- "grey80"
      dibujar_par(sprintf("13c_%s_%s_%s", p, cj, v), ej2[1], ej2[2], col, colg, titulo)
    } else {
      pc <- percentil_en_estrato(it$x, rep("x", length(it$x)))
      col <- ifelse(is.na(pc), "grey80", grDevices::hcl.colors(100, "viridis")[pmax(1, ceiling(pc * 100))])
      dibujar_par(sprintf("13c_%s_%s_%s", p, cj, v), ej2[1], ej2[2], col, NULL, paste0(titulo, "\n(color: percentil, de oscuro a claro)"))
    }
  }
  if (todos) dibujar_par(sprintf("13c_%s_todos_condicion", p), "PC1", "PC2", ifelse(cond == "tumor", "firebrick", "steelblue"),
                         c(tumor = "firebrick", normal = "steelblue"), sprintf("%s · todos · tumor / normal", p))
  ruta_pesos <- file.path(opc$expresion, sprintf("13base_pca_pesos_%s_%s.tsv", p, cj))
  if (length(ejes_dib)) {
    if (!file.exists(ruta_pesos)) stop("No existe ", ruta_pesos, call. = FALSE)
    pw <- fread(ruta_pesos)
    for (ej in ejes_dib) {
      o <- head(order(-abs(pw[[ej]])), N_GENES_13D)
      asoc <- t13[eje == ej & familia %in% vz$elegidas & !is.na(q) & q < 0.05, paste(unique(representante), collapse = " ; ")]
      R13d[[length(R13d) + 1]] <- data.table(cohorte = p, pca = cj, eje = ej, puesto = seq_along(o), gene_id = pw$gene_id[o],
                                             gene_name = pw$gene_name[o], peso = pw[[ej]][o], variables_dibujadas_asociadas = asoc)
    }
  }
}
T13 <- rbindlist(R13, fill = TRUE)
T13v <- T13[, .(ponderado = sum(fraccion[!is.na(q) & q < 0.05] * pct_eje[!is.na(q) & q < 0.05]),
                fraccion_max = suppressWarnings(max(fraccion[!is.na(q) & q < 0.05])),
                ejes_q005 = sum(!is.na(q) & q < 0.05), q_min = suppressWarnings(min(q, na.rm = TRUE))),
            by = .(cohorte, pca, bloque, familia, representante, clase, tipo)]
T13v[!is.finite(fraccion_max), fraccion_max := NA_real_]; T13v[!is.finite(q_min), q_min := NA_real_]
T13v[, categoria := categoria_eta2(fraccion_max)]
setorder(T13v, cohorte, pca, bloque, -ponderado)
T13ii <- T13v[bloque == "técnico" & ejes_q005 > 0]
T13e <- T13[bloque == "técnico" & !is.na(q) & q < 0.05][order(-fraccion)][, .SD[1], by = .(cohorte, pca, eje)][
  , .(cohorte, pca, eje, pct_eje, item_tecnico_mas_asociado = representante, fraccion, q)]
setorder(T13e, cohorte, pca, eje)
T13c <- rbindlist(R13c, fill = TRUE); if (!nrow(T13c)) T13c <- data.table(cohorte = character(0), pca = character(0))
T13d <- rbindlist(R13d, fill = TRUE); if (!nrow(T13d)) T13d <- data.table(cohorte = character(0), pca = character(0), eje = character(0))
# 13b: figura por cohorte y PCA
for (p in opc$proyectos) for (cj in CONJ) {
  coh <- p   # T13 tiene una columna "p"
  t <- T13[cohorte == coh & pca == cj]
  if (!nrow(t)) next
  fam15 <- T13v[cohorte == coh & pca == cj & bloque == "técnico" & clase == "familia" & ejes_q005 > 0][order(-fraccion_max, q_min)]
  filas_b <- c(METRICAS_7, unique(t[bloque == "clínico"]$familia), head(fam15$familia, N_FAM_13B))
  filas_b <- filas_b[filas_b %in% t$familia]
  M <- dcast(t[familia %in% filas_b], familia ~ eje, value.var = "color")
  Q <- dcast(t[familia %in% filas_b], familia ~ eje, value.var = "q")
  M <- M[match(filas_b, familia)]; Q <- Q[match(filas_b, familia)]
  etiq <- t$representante[match(filas_b, t$familia)]
  mm <- as.matrix(M[, EJES, with = FALSE]); qq <- as.matrix(Q[, EJES, with = FALSE])
  pc <- t[match(EJES, eje)]$pct_eje
  figs13 <- c(figs13, guardar_figura(function() {
    par(mar = c(6, 22, 4, 2))
    image(seq_along(EJES), seq_along(filas_b), t(mm)[, rev(seq_along(filas_b)), drop = FALSE], zlim = c(0, 1),
          col = grDevices::hcl.colors(50, "YlOrRd", rev = TRUE), axes = FALSE, xlab = "", ylab = "",
          main = sprintf("13b · %s · PCA %s\ncolor: 2 x |A - 0,5| (grupos) o |rho| (numéricas); * q < 0,05", p, cj), cex.main = 0.8)
    axis(1, at = seq_along(EJES), labels = sprintf("%s\n%.1f %%", EJES, pc), las = 1, cex.axis = 0.6, padj = 0.5)
    axis(2, at = rev(seq_along(filas_b)), labels = substr(etiq, 1, 55), las = 1, cex.axis = 0.55)
    marca <- which(!is.na(qq) & qq < 0.05, arr.ind = TRUE)
    if (nrow(marca)) text(marca[, 2], length(filas_b) + 1 - marca[, 1], "*", cex = 0.9)
  }, opc$salida, sprintf("13b_%s_%s", p, cj), ancho = 1600, alto = 1800)[1])
}
guardar_tabla(T13, opc$salida, "13a_ejes_por_item.tsv")
guardar_tabla(T13v, opc$salida, "13a_resumen_por_item.tsv")
guardar_tabla(T13ii, opc$salida, "13a_via_ii.tsv")
guardar_tabla(T13e, opc$salida, "13a_item_por_eje.tsv")
guardar_tabla(T13c, opc$salida, "13c_cobertura_voraz.tsv")
guardar_tabla(T13d, opc$salida, "13d_genes_por_eje.tsv")
res13 <- if (nrow(T13ii)) T13ii[, .(via_ii = .N, familias = sum(clase == "familia"), metricas = sum(clase == "métrica")), by = .(cohorte, pca)] else data.table()
add("PREGUNTA 13. ¿Qué métricas y variables se asocian con los ejes de la PCA? (V8, V11, V12, E8, E9, E11)",
    "    Familias con grupos: eta2_H (PCA de todos: Kruskal-Wallis estratificado por la condición, p por permutación);",
    "    numéricas: rho (todos: Spearman estratificado), fracción = rho2. R2 sin estratificar al lado. q: BH por cohorte x PCA",
    "    x bloque sobre ítems x 10 ejes. El '%' es la parte de la variación de los 10 primeros ejes, sobre rangos.",
    "13a. Tabla completa [tablas/13a_ejes_por_item.tsv]",
    "    Por ítem: % ponderado (fracción x % del eje, ejes con q < 0,05) y categoría [tablas/13a_resumen_por_item.tsv]",
    "    Ítem técnico más asociado a cada eje [tablas/13a_item_por_eje.tsv]",
    "    Vía (ii): técnicas con q < 0,05 en algún eje, por % ponderado [tablas/13a_via_ii.tsv]:", tabla_txt(res13), "")
for (p in opc$proyectos) for (cj in CONJ) {
  t <- head(T13ii[cohorte == p & pca == cj], 10)
  add(sprintf("  %s, PCA %s (10 primeras):", p, cj), tabla_txt(if (nrow(t)) t[, .(representante, clase, ponderado, fraccion_max, categoria, ejes_q005)] else t), "")
}
add("13b. Figuras: figuras/13b_<cohorte>_<pca>.png y .pdf", "",
    "13c. Variables elegidas por el voraz (80 % de lo que alcanza cuando ninguna suma más; tope 5) y curva de cobertura",
    "    [tablas/13c_cobertura_voraz.tsv]:", tabla_txt(if (nrow(T13c)) T13c[, .(cohorte, pca, paso, representante, cobertura, ganancia, fraccion_de_referencia, k)] else T13c),
    "    No dibujada no significa sin efecto: la vía (ii) y la 13a muestran todas las variables.", "",
    "13d. 50 genes de más peso en cada eje dibujado en la 13c [tablas/13d_genes_por_eje.tsv]", "",
    "Figuras de la 13 (13b y 13c):", if (length(figs13)) paste("   ", figs13) else "    (ninguna)", "")
writeLines(L, file.path(opc$salida, "variables.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_variables.txt"))

# ======================================================== FIN DE LA PARTE 5 ====
cat(format(Sys.time(), "%H:%M:%S"), "Listo (preguntas 5, 6, 7, 10 y 13). Informe en", file.path(opc$salida, "variables.txt"), "\n")

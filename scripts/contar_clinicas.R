# =============================================================================
# contar_clinicas.R  (2026-12-10, 11:15)
# Cuenta, por script, los valores CRUDOS de las 4 variables clínicas de §13.2 (sexo, edad, tabaquismo, estadio)
# en los pacientes de cada cohorte, para escribir después la armonización decidida el 07/12 (tabaquismo nunca vs
# alguna vez; estadio I vs II–IV; edad continua). No armoniza nada: solo muestra lo que hay.
#   GDC (TCGA-LUAD, CPTAC-3): <diseno>/diseno_<cohorte>.tsv (columnas file_id, sexo, edad_diagnostico, tabaquismo,
#     estadio; E2), solo los pacientes de la lista de pares (--pares); el valor del paciente es el del archivo tumor y
#     se informa si el del normal difiere.
#   Seo: diseno_Seo.tsv de unir_seo.R (columnas paciente, sexo, edad, tabaquismo, estadio; clínica de GEO), todos los
#     pacientes (la lista de pares de Seo todavía no existe); se informa si las corridas de un paciente difieren.
# Salidas (--salida): K1_valores_crudos.tsv (cohorte, variable, valor, pacientes), K2_edad.tsv (resumen numérico de la
#   edad: sirve para ver la unidad, años o días), K3_desacuerdos.tsv (pacientes con valores distintos entre sus archivos),
#   clinicas.txt (informe con las tres tablas).
# Uso (desde TFM_LUAD):
#   Rscript scripts/contar_clinicas.R --diseno ../datos_gdc --cohortes TCGA-LUAD CPTAC-3 \
#     --pares resultados/exploracion/informe/tablas/conjunto_analisis_pares.tsv \
#     --seo ../datos_seo/unidos/diseno_Seo.tsv --salida resultados/seleccion/clinicas
# Prueba: scripts/pruebas/probar_contar_clinicas.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, multiple = FALSE) {
  i <- which(args == paste0("--", nombre)); if (!length(i)) return(NULL)
  fin <- i + 1; while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]; if (multiple) v else v[1]
}
opc <- list(diseno = leer_opcion("diseno"), cohortes = leer_opcion("cohortes", TRUE), pares = leer_opcion("pares"),
            seo = leer_opcion("seo"), salida = leer_opcion("salida"))
if (is.null(opc$salida)) stop("Falta --salida", call. = FALSE)
if (!is.null(opc$cohortes) && (is.null(opc$diseno) || is.null(opc$pares))) stop("Con --cohortes hacen falta --diseno y --pares", call. = FALSE)
if (is.null(opc$cohortes) && is.null(opc$seo)) stop("Indicar --cohortes (GDC), --seo o las dos", call. = FALSE)
dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
VARS <- c("sexo", "edad", "tabaquismo", "estadio")

pac <- list(); desac <- list()
if (!is.null(opc$cohortes)) {
  pares <- fread(opc$pares, colClasses = "character")
  for (p in opc$cohortes) {
    f <- file.path(opc$diseno, paste0("diseno_", p, ".tsv"))
    if (!file.exists(f)) stop("No encuentro ", f, call. = FALSE)
    dis <- fread(f, colClasses = "character", na.strings = c("", "NA"))
    falta <- setdiff(c("file_id", "sexo", "edad_diagnostico", "tabaquismo", "estadio"), names(dis))
    if (length(falta)) stop(basename(f), ": faltan columnas ", paste(falta, collapse = ", "), call. = FALSE)
    setnames(dis, "edad_diagnostico", "edad")
    pp <- pares[cohorte == p]
    if (!nrow(pp)) stop("No hay pares de ", p, " en ", opc$pares, call. = FALSE)
    t <- dis[match(pp$archivo_tumor, file_id)]; n <- dis[match(pp$archivo_normal, file_id)]
    if (anyNA(t$file_id)) stop(p, ": archivos tumor de la lista de pares que no están en ", basename(f), call. = FALSE)
    pac[[p]] <- data.table(cohorte = p, paciente = pp$paciente, t[, ..VARS])
    for (v in VARS) {
      dif <- which(!is.na(n$file_id) & !(is.na(t[[v]]) & is.na(n[[v]])) & (is.na(t[[v]]) | is.na(n[[v]]) | t[[v]] != n[[v]]))
      if (length(dif)) desac[[length(desac) + 1]] <- data.table(cohorte = p, paciente = pp$paciente[dif], variable = v,
                                                                 valores = paste(t[[v]][dif], n[[v]][dif], sep = " | "))
    }
  }
}
if (!is.null(opc$seo)) {
  if (!file.exists(opc$seo)) stop("No encuentro ", opc$seo, call. = FALSE)
  ds <- fread(opc$seo, colClasses = "character", na.strings = c("", "NA"))
  falta <- setdiff(c("paciente", VARS), names(ds))
  if (length(falta)) stop(basename(opc$seo), ": faltan columnas ", paste(falta, collapse = ", "), call. = FALSE)
  pac[["Seo"]] <- ds[, c(list(cohorte = "Seo"), lapply(.SD, function(x) x[1])), by = paciente, .SDcols = VARS][, c("cohorte", "paciente", VARS), with = FALSE]
  for (v in VARS) {
    dd <- ds[, .(n = uniqueN(get(v)), valores = paste(unique(get(v)), collapse = " | ")), by = paciente][n > 1]
    if (nrow(dd)) desac[[length(desac) + 1]] <- data.table(cohorte = "Seo", paciente = dd$paciente, variable = v, valores = dd$valores)
  }
}
P <- rbindlist(pac, use.names = TRUE)
k1 <- rbindlist(lapply(c("sexo", "tabaquismo", "estadio"), function(v) {
  x <- data.table(cohorte = P$cohorte, valor = P[[v]]); x[is.na(valor), valor := "(vacío)"]
  x[, .(pacientes = .N), by = .(cohorte, valor)][, variable := v][]
}))
setcolorder(k1, c("cohorte", "variable", "valor", "pacientes")); setorder(k1, cohorte, variable, -pacientes, valor)
k2 <- P[, {x <- suppressWarnings(as.numeric(edad)); no_num <- sum(!is.na(edad) & is.na(x))
  q <- if (any(!is.na(x))) quantile(x, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE) else rep(NA_real_, 5)
  .(pacientes = .N, vacios = sum(is.na(edad)), no_numericos = no_num, minimo = q[1], q1 = q[2], mediana = q[3], q3 = q[4], maximo = q[5])},
  by = cohorte]
k3 <- if (length(desac)) rbindlist(desac) else data.table(cohorte = character(0), paciente = character(0), variable = character(0), valores = character(0))
fwrite(k1, file.path(opc$salida, "K1_valores_crudos.tsv"), sep = "\t")
fwrite(k2, file.path(opc$salida, "K2_edad.tsv"), sep = "\t")
fwrite(k3, file.path(opc$salida, "K3_desacuerdos.tsv"), sep = "\t")
o <- options(width = 10000)
writeLines(c(sprintf("Valores crudos de las 4 variables clínicas (§13.2), %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
             sprintf("Pacientes por cohorte: %s", paste(P[, .N, by = cohorte][, sprintf("%s %d", cohorte, N)], collapse = "; ")), "",
             "Sexo, tabaquismo y estadio: valores crudos y pacientes [K1_valores_crudos.tsv]:", capture.output(print(k1, nrows = 1000)), "",
             "Edad: resumen (para ver la unidad: años o días) [K2_edad.tsv]:", capture.output(print(k2)), "",
             sprintf("Pacientes con valores distintos entre sus archivos [K3_desacuerdos.tsv]: %d", nrow(k3)), capture.output(print(k3, nrows = 200))),
           file.path(opc$salida, "clinicas.txt"))
options(o)
cat("Listo. Informe en", file.path(opc$salida, "clinicas.txt"), "\n")

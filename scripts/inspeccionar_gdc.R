# =============================================================================
# inspeccionar_gdc.R
# Inspección (control de calidad) de los datos descargados del GDC con
# scripts/descargar_gdc.R. NO modifica ni filtra nada: solo detecta y reporta
# posibles problemas, para decidir después las reglas de preprocesamiento.
#
# Antes de inspeccionar, valida las entradas (archivos presentes, columnas
# esperadas, mismos file_id y mismo orden en diseño, resumen de STAR y matriz,
# mismas filas que la anotación de genes); si algo no cuadra, se detiene.
# Su funcionamiento se comprueba con scripts/pruebas/probar_inspeccionar_gdc.R
# (datos inventados con problemas conocidos).
#
# Qué revisa, por proyecto:
#   1. Resumen general: archivos por condición y tipo de muestra.
#   2. Muestras "otro" (no son tumor primario ni tejido normal).
#   3. Duplicados: pacientes con más de un archivo de la misma condición, con
#      alícuota, placa, muestra, strandedness y lecturas de cada uno.
#   4. Pares: pacientes con tumor y normal, solo tumor o solo normal.
#   5. Valores faltantes en las variables clínicas (NA, vacío, "not reported",
#      "unknown", "not documented"), contados por paciente.
#   6. Categorías de las variables clínicas (por paciente, una vez).
#   7. Strandedness de cada librería (sin hebra / con hebra / intermedia).
#   8. Tamaño de librería (lecturas asignadas a genes) y muestras extremas.
#   9. Matriz de conteos: dimensiones, NA, negativos, no enteros, coincidencia
#      con el resumen de STAR, genes con todo en cero.
#  10. Anotación de genes: tipos, genes de la región PAR del cromosoma Y,
#      nombres repetidos.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/inspeccionar_gdc.R --datos "<carpeta de descargar_gdc.R>" \
#           --salida resultados/inspeccion_gdc
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto, ambos)
#
# Salidas (en --salida; archivos chicos, pueden ir al repositorio):
#   inspeccion_<proyecto>.txt            informe legible
#   inspeccion_<proyecto>_muestras.tsv   una fila por archivo con indicadores
#   inspeccion_<proyecto>_duplicados.tsv detalle de los duplicados
#   inspeccion_<proyecto>_faltantes.tsv  faltantes por variable clínica
#   inspeccion_genes.txt                 informe de la anotación de genes
# =============================================================================

suppressPackageStartupMessages(library(data.table))

leer_argumentos <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  opc <- list(datos = NULL, salida = NULL, proyectos = c("TCGA-LUAD", "CPTAC-3"))
  i <- 1
  while (i <= length(a)) {
    if (a[i] == "--datos") { opc$datos <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--salida") { opc$salida <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--proyectos") {
      j <- i + 1; v <- character()
      while (j <= length(a) && !startsWith(a[j], "--")) { v <- c(v, a[j]); j <- j + 1 }
      opc$proyectos <- v; i <- j
    } else stop("Argumento desconocido: ", a[i])
  }
  if (is.null(opc$datos) || is.null(opc$salida)) stop("Faltan --datos y/o --salida")
  opc
}

# Imprime un título y una tabla en el informe.
titulo <- function(txt) cat("\n", strrep("=", 78), "\n", txt, "\n", strrep("=", 78), "\n", sep = "")
mostrar <- function(x) print(x, row.names = FALSE, nrows = 1000)

# Valores que cuentan como "faltante" en las variables clínicas.
es_faltante <- function(x) {
  x <- tolower(trimws(as.character(x)))
  is.na(x) | x == "" | x == "na" | grepl("not reported|unknown|not documented|not applicable", x)
}

# Placa de secuenciación: en TCGA es el 6.º bloque del código de la alícuota
# (TCGA-44-3918-01A-01R-1107-07 -> 1107). En CPTAC no aplica (NA).
placa_tcga <- function(alicuota) {
  b <- strsplit(alicuota, "-", fixed = TRUE)
  vapply(b, function(x) if (length(x) >= 7 && x[1] == "TCGA") x[6] else NA_character_, character(1))
}

# -------------------------------------------------- validación de entradas ----
# Antes de inspeccionar, comprueba que los archivos tengan la forma esperada.
# Si algo no cuadra, se detiene con un mensaje claro (no es un problema de los
# datos, sino de que los archivos no son los que el script espera).
COLS_DISENO  <- c("file_id", "paciente", "condicion", "sample_type", "muestras", "alicuota",
                  "is_ffpe", "duplicado", "pareado")
COLS_RESUMEN <- c("file_id", "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous",
                  "suma_unstranded", "suma_stranded_first", "suma_stranded_second")
COLS_GENES   <- c("gene_id", "gene_name", "gene_type")

exigir_archivo <- function(ruta) if (!file.exists(ruta)) stop("No existe el archivo: ", ruta, call. = FALSE)
exigir_columnas <- function(tabla, cols, nombre) {
  falta <- setdiff(cols, names(tabla))
  if (length(falta)) stop("Faltan columnas en ", nombre, ": ", paste(falta, collapse = ", "), call. = FALSE)
}

validar_entradas <- function(proyecto, dis, res, obj, genes) {
  exigir_columnas(dis, COLS_DISENO, paste0("diseno_", proyecto, ".tsv"))
  exigir_columnas(res, COLS_RESUMEN, paste0("resumen_star_", proyecto, ".tsv"))
  if (!all(c("conteos", "diseno") %in% names(obj)))
    stop("conteos_", proyecto, ".rds debe tener los elementos 'conteos' y 'diseno'", call. = FALSE)
  X <- obj$conteos
  if (!is.matrix(X)) stop("En conteos_", proyecto, ".rds, 'conteos' no es una matriz", call. = FALSE)
  if (anyDuplicated(dis$file_id)) stop("Hay file_id repetidos en diseno_", proyecto, ".tsv", call. = FALSE)
  if (!setequal(dis$file_id, res$file_id) || nrow(res) != nrow(dis))
    stop("Los file_id del diseño y del resumen de STAR no coinciden (", proyecto, ")", call. = FALSE)
  if (!setequal(dis$file_id, colnames(X)) || ncol(X) != nrow(dis))
    stop("Los file_id del diseño y las columnas de la matriz no coinciden (", proyecto, ")", call. = FALSE)
  if (!identical(colnames(X), as.character(obj$diseno$file_id)))
    stop("Las columnas de la matriz no están en el mismo orden que el diseño guardado en el .rds (",
         proyecto, ")", call. = FALSE)
  if (!identical(rownames(X), genes$gene_id))
    stop("Las filas de la matriz no coinciden (o no están en el mismo orden) con genes_gencode_v36.tsv (",
         proyecto, ")", call. = FALSE)
  invisible(TRUE)
}

inspeccionar <- function(proyecto, datos, salida) {
  rutas <- file.path(datos, c(paste0("diseno_", proyecto, ".tsv"), paste0("resumen_star_", proyecto, ".tsv"),
                              paste0("conteos_", proyecto, ".rds"), "genes_gencode_v36.tsv"))
  for (r in rutas) exigir_archivo(r)
  dis <- fread(rutas[1])
  res <- fread(rutas[2])
  obj <- readRDS(rutas[3])
  genes <- fread(rutas[4])
  exigir_columnas(genes, COLS_GENES, "genes_gencode_v36.tsv")
  validar_entradas(proyecto, dis, res, obj, genes)
  X <- obj$conteos

  # Indicadores por archivo
  m <- merge(dis[, .(file_id, paciente, condicion, sample_type, muestras, alicuota, is_ffpe, duplicado, pareado)],
             res[, .(file_id, N_unmapped, N_multimapping, N_noFeature, N_ambiguous,
                     suma_unstranded, suma_stranded_first, suma_stranded_second)], by = "file_id")
  m[, placa := placa_tcga(alicuota)]
  m[, frac_hebra2 := suma_stranded_second / (suma_stranded_first + suma_stranded_second)]
  m[, hebra := fifelse(frac_hebra2 > 0.9, "con hebra (reversa)",
               fifelse(frac_hebra2 < 0.1, "con hebra (directa)",
               fifelse(frac_hebra2 > 0.4 & frac_hebra2 < 0.6, "sin hebra", "intermedia")))]
  m[, lecturas_total := suma_unstranded + N_unmapped + N_multimapping + N_noFeature + N_ambiguous]
  m[, pct_asignado := round(100 * suma_unstranded / lecturas_total, 1)]
  med <- median(m$suma_unstranded); dam <- mad(m$suma_unstranded)
  m[, z_robusto_lecturas := round((suma_unstranded - med) / dam, 2)]
  m[, alerta_lecturas := fifelse(suma_unstranded < 10e6, "menos de 10 M",
                         fifelse(abs(z_robusto_lecturas) > 3, "extrema (|z| > 3)", ""))]
  fwrite(m, file.path(salida, paste0("inspeccion_", proyecto, "_muestras.tsv")), sep = "\t")

  sink(file.path(salida, paste0("inspeccion_", proyecto, ".txt")))
  on.exit(sink(), add = TRUE)
  cat("Inspección de", proyecto, "-", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")

  titulo("1. Resumen general")
  cat("Archivos:", nrow(dis), "| pacientes:", uniqueN(dis$paciente), "\n\n")
  mostrar(dis[, .N, by = .(condicion, sample_type)][order(condicion)])

  titulo("2. Muestras 'otro' (no son tumor primario ni tejido normal)")
  otro <- dis[condicion != "tumor" & condicion != "normal", .(paciente, sample_type, alicuota)]
  if (nrow(otro)) mostrar(otro) else cat("Ninguna.\n")

  titulo("3. Duplicados (más de un archivo por paciente y condición)")
  dup <- m[duplicado == "si"][order(paciente, condicion, alicuota),
           .(paciente, condicion, muestras, alicuota, placa, hebra, frac_hebra2 = round(frac_hebra2, 3),
             lecturas_asignadas_M = round(suma_unstranded / 1e6, 1), is_ffpe, pareado)]
  fwrite(dup, file.path(salida, paste0("inspeccion_", proyecto, "_duplicados.tsv")), sep = "\t")
  if (nrow(dup)) {
    cat("Pacientes con duplicados:", uniqueN(dup[, .(paciente, condicion)]),
        "| archivos:", nrow(dup), "\n\n")
    mostrar(dup)
    cat("\nPlacas de los archivos duplicados:\n"); print(table(dup$placa, useNA = "ifany"))
  } else cat("Ninguno.\n")

  titulo("4. Pares (solo tumor primario y tejido normal)")
  tn <- dis[condicion %in% c("tumor", "normal"), .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente]
  print(table(fifelse(tn$t & tn$n, "tumor y normal", fifelse(tn$t, "solo tumor", "solo normal"))))

  titulo("5. Valores faltantes en variables clínicas (por paciente)")
  clin_cols <- intersect(c("sexo", "raza", "etnia", "estado_vital", "edad_diagnostico", "estadio",
                           "diagnostico", "tabaquismo", "paquetes_anio"), names(dis))
  pac <- unique(dis[, c("paciente", clin_cols), with = FALSE], by = "paciente")
  falt <- rbindlist(lapply(clin_cols, function(cn) {
    f <- es_faltante(pac[[cn]])
    data.table(variable = cn, faltantes = sum(f), total = nrow(pac), pct = round(100 * mean(f), 1),
               ejemplos = paste(head(unique(as.character(pac[[cn]][f])), 4), collapse = " | "))
  }))
  fwrite(falt, file.path(salida, paste0("inspeccion_", proyecto, "_faltantes.tsv")), sep = "\t")
  mostrar(falt)

  titulo("6. Categorías de las variables clínicas (por paciente)")
  for (cn in intersect(c("sexo", "raza", "estadio", "tabaquismo", "criterio_diagnostico", "n_diagnosticos"), names(dis))) {
    cat("\n--", cn, "--\n")
    print(sort(table(unique(dis[, c("paciente", cn), with = FALSE], by = "paciente")[[cn]], useNA = "ifany"), decreasing = TRUE))
  }
  if ("edad_diagnostico" %in% names(dis)) { cat("\n-- edad_diagnostico (años) --\n"); print(summary(pac$edad_diagnostico)) }

  titulo("7. Strandedness (fracción hebra 2 = stranded_second / (first + second))")
  print(table(m$hebra, m$condicion))
  cat("\nResumen de la fracción:\n"); print(summary(m$frac_hebra2))
  if (any(!is.na(m$placa))) {
    cat("\nArchivos con hebra o intermedios, por placa:\n")
    print(table(m[hebra != "sin hebra", placa], useNA = "ifany"))
  }

  titulo("8. Tamaño de librería (lecturas asignadas a genes)")
  cat("Millones de lecturas asignadas:\n"); print(summary(m$suma_unstranded / 1e6))
  cat("\n% asignado (sobre el total del resumen de STAR):\n"); print(summary(m$pct_asignado))
  al <- m[alerta_lecturas != "", .(paciente, condicion, alicuota, lecturas_asignadas_M = round(suma_unstranded / 1e6, 1),
                                    z_robusto_lecturas, pct_asignado, alerta_lecturas)]
  cat("\nMuestras con alerta (< 10 M asignadas o |z robusto| > 3):\n")
  if (nrow(al)) mostrar(al[order(lecturas_asignadas_M)]) else cat("Ninguna.\n")

  titulo("9. Matriz de conteos")
  cat("Dimensiones:", nrow(X), "genes x", ncol(X), "archivos\n")
  cat("Valores NA:", sum(is.na(X)), "| negativos:", sum(X < 0, na.rm = TRUE),
      "| no enteros:", sum(X != round(X), na.rm = TRUE), "\n")
  if (any(is.na(X))) {
    na_pos <- which(is.na(X), arr.ind = TRUE)
    cat("Archivos con algún NA:", paste(unique(colnames(X)[na_pos[, 2]]), collapse = ", "), "\n")
  }
  cs <- colSums(X, na.rm = TRUE)
  dif <- cs != res$suma_unstranded[match(colnames(X), res$file_id)]
  cat("Archivos cuya suma de columna difiere de suma_unstranded del resumen de STAR:", sum(dif), "\n")
  if (any(dif)) cat("  ", paste(colnames(X)[dif], collapse = ", "), "\n")
  cero <- rowSums(X != 0, na.rm = TRUE) == 0
  cat("Genes con 0 en todas las muestras:", sum(cero), "\n")
  cat("Genes con 0 en más del 90 % de las muestras:", sum(rowMeans(X == 0, na.rm = TRUE) > 0.9), "\n")
  cat("Genes con al menos 10 conteos en al menos 10 % de las muestras:",
      sum(rowMeans(X >= 10, na.rm = TRUE) >= 0.1), "(referencia; el filtro definitivo se decide aparte)\n")

  invisible(m)
}

inspeccionar_genes <- function(datos, salida) {
  g <- fread(file.path(datos, "genes_gencode_v36.tsv"))
  sink(file.path(salida, "inspeccion_genes.txt")); on.exit(sink(), add = TRUE)
  titulo("10. Anotación de genes (GENCODE v36)")
  cat("Genes:", nrow(g), "\n\nTipos de gen (gene_type):\n")
  print(sort(table(g$gene_type), decreasing = TRUE))
  par <- g[endsWith(gene_id, "_PAR_Y")]
  cat("\nGenes de la región PAR del cromosoma Y (ID terminado en _PAR_Y):", nrow(par), "\n")
  cat("Son copias de genes de la región pseudoautosómica (presentes en X e Y);",
      "el ID sin el sufijo existe para la copia del X.\n")
  if (nrow(par)) mostrar(head(par, 10))
  rep <- g[, .N, by = gene_name][N > 1][order(-N)]
  cat("\nNombres de gen (gene_name) repetidos en más de un gene_id:", nrow(rep), "\n")
  if (nrow(rep)) mostrar(head(rep, 15))
}

main <- function() {
  opc <- leer_argumentos()
  dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
  for (p in opc$proyectos) {
    message("Inspeccionando ", p, " ...")
    inspeccionar(p, opc$datos, opc$salida)
  }
  inspeccionar_genes(opc$datos, opc$salida)
  message("Listo. Informes en ", opc$salida)
}

main()

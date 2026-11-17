# =============================================================================
# probar_inspeccionar_gdc.R
# Prueba de scripts/inspeccionar_gdc.R con datos INVENTADOS en los que se sabe
# de antemano qué problemas hay (control positivo). Si el script los detecta
# todos, se puede confiar en lo que informa sobre los datos reales (incluido
# un "0 problemas"). Si algo falla, el error está en el código.
#
# Escenarios:
#   A. Datos con problemas conocidos (8 archivos, 7 pacientes, 10 genes):
#      - 1 paciente con 2 archivos de tumor (duplicado), uno de placa A277 con hebra reversa
#      - 1 muestra "otro" (tumor recurrente, código 02)
#      - 1 paciente con tumor y normal; 3 solo tumor; 1 solo normal
#      - faltantes clínicos: 1 sexo NA, 1 raza "not reported", 1 edad NA
#      - 1 librería de 5 M (menos de 10 M) y 1 de 300 M (extrema)
#      - matriz: 1 NA, 1 negativo, 1 gen todo en cero, 1 archivo cuya suma no coincide con STAR
#      - genes: 1 con sufijo _PAR_Y, 1 nombre repetido en 2 gene_id
#   B. Falta la columna "alicuota" en el diseño -> el script debe detenerse.
#   C. Columnas de la matriz en otro orden que el diseño -> debe detenerse.
#   D. Datos sin problemas -> el script no debe reportar ninguno (control negativo).
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_inspeccionar_gdc.R
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Resultado: una línea OK/FALLA por comprobación y un resumen al final.
# =============================================================================

suppressPackageStartupMessages(library(data.table))

SCRIPT <- file.path("scripts", "inspeccionar_gdc.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")

n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion) {
  ok <- isTRUE(condicion)
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}

# Corre inspeccionar_gdc.R y devuelve la salida de consola y el código de salida.
correr <- function(datos, salida) {
  out <- suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), "--datos", comillas(datos), "--salida",
                                             comillas(salida), "--proyectos", "TCGA-LUAD"),
                                  stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

# ------------------------------------------------ construcción de los datos ----
# limpio = TRUE arma una versión sin ningún problema (escenario D).
crear_datos <- function(carpeta, limpio = FALSE) {
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  pac <- c("TCGA-AA-0001", "TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0002",
           "TCGA-AA-0003", "TCGA-AA-0004", "TCGA-AA-0005", "TCGA-AA-0006")
  ali <- c("TCGA-AA-0001-01A-11R-1107-07", "TCGA-AA-0001-11A-11R-1107-07",
           "TCGA-AA-0002-01A-11R-1107-07", "TCGA-AA-0002-01A-21R-A277-07",
           "TCGA-AA-0003-02A-11R-1107-07", "TCGA-AA-0004-11A-11R-1107-07",
           "TCGA-AA-0005-01A-11R-1107-07", "TCGA-AA-0006-01A-11R-1107-07")
  st <- c("Primary Tumor", "Solid Tissue Normal", "Primary Tumor", "Primary Tumor",
          "Recurrent Tumor", "Solid Tissue Normal", "Primary Tumor", "Primary Tumor")
  cond <- c("tumor", "normal", "tumor", "tumor", "otro", "normal", "tumor", "tumor")
  lib <- c(40, 42, 38, 41, 39, 5, 300, 40) * 1e6       # lecturas asignadas deseadas
  if (limpio) {                                         # versión sin problemas
    pac[4] <- "TCGA-AA-0007"; ali[4] <- "TCGA-AA-0007-01A-11R-1107-07"
    st[5] <- "Primary Tumor"; cond[5] <- "tumor"; ali[5] <- "TCGA-AA-0003-01A-11R-1107-07"
    lib <- c(40, 42, 38, 41, 39, 43, 37, 40) * 1e6
  }
  fid <- sprintf("archivo-%02d", 1:8)

  dis <- data.table(proyecto = "TCGA-LUAD", file_id = fid, file_name = paste0(fid, ".tsv"), md5 = "x",
                    tamano = 1, case_id = pac, paciente = pac, alicuota = ali,
                    muestras = substr(ali, 1, 16), sample_type = st, is_ffpe = FALSE, condicion = cond)
  dis[, pareado := ifelse(all(c("tumor", "normal") %in% condicion), "si", "no"), by = paciente]
  dis[, n_archivos_paciente_condicion := .N, by = .(paciente, condicion)]
  dis[, duplicado := ifelse(n_archivos_paciente_condicion > 1, "si", "no")]
  dis[, `:=`(sexo = "female", raza = "white", etnia = "not hispanic or latino", estado_vital = "Alive",
             edad_diagnostico = 65, estadio = "Stage I", diagnostico = "Adenocarcinoma, NOS",
             n_diagnosticos = 1L, criterio_diagnostico = "primario", tabaquismo = "Current Smoker",
             paquetes_anio = 20)]
  if (!limpio) {
    dis[paciente == "TCGA-AA-0002", sexo := NA]
    dis[paciente == "TCGA-AA-0004", raza := "not reported"]
    dis[paciente == "TCGA-AA-0006", edad_diagnostico := NA]
  }

  # Genes: 10; el 10 queda todo en cero; el 9 es copia PAR del Y; 3 y 4 comparten nombre
  genes <- data.table(gene_id = c(sprintf("ENSG%011d.1", 1:8), "ENSG00000000002.1_PAR_Y", "ENSG00000000010.1"),
                      gene_name = c("G1", "G2", "REPETIDO", "REPETIDO", "G5", "G6", "G7", "G8", "G2", "G10"),
                      gene_type = c(rep("protein_coding", 6), "lncRNA", "lncRNA", "protein_coding", "miRNA"))
  if (limpio) genes[3:4, gene_name := c("G3", "G4")][9, `:=`(gene_id = "ENSG00000000009.1", gene_name = "G9")]

  # Matriz: cada librería repartida en los genes 1-8 (gen 9 con pocos conteos, gen 10 en cero)
  X <- matrix(0L, nrow = 10, ncol = 8, dimnames = list(genes$gene_id, fid))
  for (k in 1:8) { X[1:8, k] <- as.integer(lib[k] / 8); X[9, k] <- 15L }
  if (limpio) X[10, ] <- 20L
  if (!limpio) {
    X[1, 1] <- NA_integer_                              # un nulo
    X[2, 2] <- -5L                                      # un negativo
  }
  suma <- colSums(X, na.rm = TRUE)                      # lo que "reporta STAR"
  if (!limpio) suma[3] <- suma[3] + 1000                # STAR no coincide solo en el archivo 3

  # Hebra: sin hebra = mitad y mitad; el archivo de A277 con hebra reversa
  frac2 <- rep(0.5, 8); if (!limpio) frac2[4] <- 0.95
  res <- data.table(file_id = fid, paciente = pac, condicion = cond,
                    N_unmapped = 2e6, N_multimapping = 3e6, N_noFeature = 1e6, N_ambiguous = 1e6,
                    suma_unstranded = suma, suma_stranded_first = round(suma * (1 - frac2)),
                    suma_stranded_second = round(suma * frac2))

  fwrite(dis, file.path(carpeta, "diseno_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(res, file.path(carpeta, "resumen_star_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(genes, file.path(carpeta, "genes_gencode_v36.tsv"), sep = "\t")
  saveRDS(list(conteos = X, diseno = dis, genes = genes), file.path(carpeta, "conteos_TCGA-LUAD.rds"))
  invisible(list(dis = dis, res = res, X = X, genes = genes))
}

leer_informe <- function(salida) paste(readLines(file.path(salida, "inspeccion_TCGA-LUAD.txt"), encoding = "UTF-8"), collapse = "\n")
contiene <- function(texto, patron) grepl(patron, texto, fixed = TRUE)

base <- file.path(tempdir(), "prueba_inspeccion")
unlink(base, recursive = TRUE)

# ------------------------------------------------------------- escenario A ----
cat("\nEscenario A: datos con problemas conocidos\n")
dA <- file.path(base, "A_datos"); sA <- file.path(base, "A_salida")
crear_datos(dA)
r <- correr(dA, sA)
comprobar("el script termina sin error", r$estado == 0)
if (r$estado == 0) {
  inf <- leer_informe(sA)
  gen <- paste(readLines(file.path(sA, "inspeccion_genes.txt"), encoding = "UTF-8"), collapse = "\n")
  mu  <- fread(file.path(sA, "inspeccion_TCGA-LUAD_muestras.tsv"))
  du  <- fread(file.path(sA, "inspeccion_TCGA-LUAD_duplicados.tsv"))
  fa  <- fread(file.path(sA, "inspeccion_TCGA-LUAD_faltantes.tsv"))

  comprobar("detecta 2 archivos duplicados, ambos del paciente TCGA-AA-0002",
            nrow(du) == 2 && all(du$paciente == "TCGA-AA-0002"))
  comprobar("lee las placas 1107 y A277 de los duplicados", setequal(du$placa, c("1107", "A277")))
  comprobar("clasifica el archivo A277 como 'con hebra (reversa)'",
            du[placa == "A277", hebra] == "con hebra (reversa)")
  comprobar("los demás archivos quedan 'sin hebra'", all(mu[file_id != "archivo-04", hebra] == "sin hebra"))
  comprobar("lista la muestra 'otro' (TCGA-AA-0003, Recurrent Tumor)",
            contiene(inf, "TCGA-AA-0003") && contiene(inf, "Recurrent Tumor"))
  comprobar("faltantes: sexo 1", fa[variable == "sexo", faltantes] == 1)
  comprobar("faltantes: raza 1 ('not reported' cuenta como faltante)", fa[variable == "raza", faltantes] == 1)
  comprobar("faltantes: edad_diagnostico 1", fa[variable == "edad_diagnostico", faltantes] == 1)
  comprobar("faltantes: estadio 0", fa[variable == "estadio", faltantes] == 0)
  comprobar("alerta 'menos de 10 M' en la librería de 5 M (archivo-06)",
            mu[file_id == "archivo-06", alerta_lecturas] == "menos de 10 M")
  comprobar("alerta 'extrema' en la librería de 300 M (archivo-07)",
            mu[file_id == "archivo-07", alerta_lecturas] == "extrema (|z| > 3)")
  comprobar("sin alerta en las otras 6 librerías", all(mu[!file_id %in% c("archivo-06", "archivo-07"), alerta_lecturas] == ""))
  comprobar("matriz: cuenta 1 NA y 1 negativo", contiene(inf, "Valores NA: 1 | negativos: 1"))
  comprobar("matriz: identifica el archivo con NA (archivo-01)", contiene(inf, "Archivos con algún NA: archivo-01"))
  comprobar("matriz: 1 archivo cuya suma no coincide con STAR (archivo-03)",
            contiene(inf, "difiere de suma_unstranded del resumen de STAR: 1") && contiene(inf, "archivo-03"))
  comprobar("matriz: 1 gen con 0 en todas las muestras", contiene(inf, "Genes con 0 en todas las muestras: 1"))
  comprobar("genes: 1 con sufijo _PAR_Y", contiene(gen, "_PAR_Y): 1"))
  comprobar("genes: 2 nombres repetidos (REPETIDO, y G2 por la copia PAR_Y)",
            contiene(gen, "repetidos en más de un gene_id: 2"))
}

# ------------------------------------------------------------- escenario B ----
cat("\nEscenario B: falta la columna 'alicuota'\n")
dB <- file.path(base, "B_datos"); crear_datos(dB)
d <- fread(file.path(dB, "diseno_TCGA-LUAD.tsv")); d[, alicuota := NULL]
fwrite(d, file.path(dB, "diseno_TCGA-LUAD.tsv"), sep = "\t")
r <- correr(dB, file.path(base, "B_salida"))
comprobar("el script se detiene", r$estado != 0)
comprobar("el mensaje nombra la columna faltante", contiene(r$texto, "Faltan columnas") && contiene(r$texto, "alicuota"))

# ------------------------------------------------------------- escenario C ----
cat("\nEscenario C: columnas de la matriz en otro orden\n")
dC <- file.path(base, "C_datos"); crear_datos(dC)
o <- readRDS(file.path(dC, "conteos_TCGA-LUAD.rds")); o$conteos <- o$conteos[, 8:1]
saveRDS(o, file.path(dC, "conteos_TCGA-LUAD.rds"))
r <- correr(dC, file.path(base, "C_salida"))
comprobar("el script se detiene", r$estado != 0)
comprobar("el mensaje habla del orden de las columnas", contiene(r$texto, "mismo orden"))

# ------------------------------------------------------------- escenario D ----
cat("\nEscenario D: datos sin problemas (control negativo)\n")
dD <- file.path(base, "D_datos"); sD <- file.path(base, "D_salida")
crear_datos(dD, limpio = TRUE)
r <- correr(dD, sD)
comprobar("el script termina sin error", r$estado == 0)
if (r$estado == 0) {
  inf <- leer_informe(sD)
  gen <- paste(readLines(file.path(sD, "inspeccion_genes.txt"), encoding = "UTF-8"), collapse = "\n")
  mu  <- fread(file.path(sD, "inspeccion_TCGA-LUAD_muestras.tsv"))
  fa  <- fread(file.path(sD, "inspeccion_TCGA-LUAD_faltantes.tsv"))
  comprobar("0 duplicados", nrow(fread(file.path(sD, "inspeccion_TCGA-LUAD_duplicados.tsv"))) == 0)
  comprobar("ninguna muestra 'otro'", contiene(inf, "Ninguna."))
  comprobar("0 faltantes clínicos", all(fa$faltantes == 0))
  comprobar("ninguna alerta de lecturas", all(mu$alerta_lecturas == ""))
  comprobar("todos 'sin hebra'", all(mu$hebra == "sin hebra"))
  comprobar("matriz: 0 NA y 0 negativos", contiene(inf, "Valores NA: 0 | negativos: 0"))
  comprobar("matriz: todas las sumas coinciden con STAR", contiene(inf, "difiere de suma_unstranded del resumen de STAR: 0"))
  comprobar("matriz: 0 genes todo en cero", contiene(inf, "Genes con 0 en todas las muestras: 0"))
  comprobar("genes: 0 _PAR_Y y 0 nombres repetidos",
            contiene(gen, "_PAR_Y): 0") && contiene(gen, "repetidos en más de un gene_id: 0"))
}

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

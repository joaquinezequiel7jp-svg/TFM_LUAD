# =============================================================================
# probar_control_calidad_gdc.R
# Prueba de scripts/control_calidad_gdc.R (capas 1 y 2) con datos INVENTADOS.
#
# Escenario A (control positivo): 10 archivos limpios a los que se les mete
#   un error conocido en cada uno. La prueba exige que la lista de fallas sea
#   EXACTAMENTE la esperada: que estén todas (sensibilidad) y que no aparezca
#   ninguna de más (sin falsos positivos).
#     archivo-01  MD5 del GDC distinto del archivo descargado
#     archivo-02  código 11 (normal) en el barcode pero sample_type "Primary Tumor"
#     archivo-03  sexo "male" y el otro archivo del paciente dice "female"
#     archivo-05  pareado = si, pero el paciente solo tiene tumor
#     archivo-06  edad 150 y duplicado = si siendo el único archivo
#     archivo-07  la alícuota es de otro paciente
#     archivo-08  un NA en su columna de la matriz
#     archivo-09  la suma de STAR no coincide con la matriz
#     archivo-10  falta el archivo descargado y n_archivos dice 2
#     carpeta     un archivo sobrante que no está en el diseño
#     genes       un nombre vacío, un ID mal formado, un _PAR_Y sin su copia
#     capa 1      estadio escrito de dos formas, raza "not reported", edad extrema
# Escenario B: falta la columna "sexo" -> debe detenerse y nombrarla.
# Escenario C: un file_id del resumen de STAR no está en el diseño -> debe detenerse.
# Escenario D (control negativo): los mismos datos sin errores -> 0 fallas.
# Escenario E: una regla sin "fuente" en el archivo de reglas -> debe detenerse.
# Escenario F (capa 1b, control positivo): 40 archivos en 5 placas; los 6 de la
#   placa "A999" tienen otro protocolo (muchas lecturas sin gen, con hebra).
#   El script no sabe cuál es la placa rara: debe encontrarla por sí solo.
# Escenario G (capa 1b, control negativo): los mismos 40 archivos sin la placa
#   rara -> ningún grupo señalado.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_control_calidad_gdc.R
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# =============================================================================

suppressPackageStartupMessages(library(data.table))

SCRIPT <- file.path("scripts", "control_calidad_gdc.R")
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

correr <- function(datos, salida, reglas = file.path("scripts", "reglas")) {
  out <- suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), "--datos", comillas(datos), "--salida", comillas(salida),
                                             "--reglas", comillas(reglas), "--proyectos", "TCGA-LUAD"),
                                  stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

# --------------------------------------------------------- datos inventados ----
crear_datos <- function(carpeta, con_errores) {
  dir.create(file.path(carpeta, "archivos", "TCGA-LUAD"), recursive = TRUE, showWarnings = FALSE)
  pac  <- sprintf("TCGA-AA-%04d", c(1, 1, 2, 2, 3, 4, 5, 6, 7, 8))
  cod  <- c("01", "11", "01", "11", "01", "01", "01", "11", "01", "01")
  ali  <- paste0(pac, "-", cod, "A-11R-1107-07")
  st   <- ifelse(cod == "01", "Primary Tumor", "Solid Tissue Normal")
  cond <- ifelse(cod == "01", "tumor", "normal")
  edad <- c(50, 50, 60, 60, 55, 58, 64, 66, 70, 52)
  fid  <- sprintf("archivo-%02d", 1:10)

  genes <- data.table(gene_id = c(sprintf("ENSG%011d.1", 1:9), "ENSG00000000003.1_PAR_Y"),
                      gene_name = c(paste0("G", 1:6), "MT-CO1", "G8", "G9", "G3"),       # gen 7: mitocondrial
                      gene_type = c(rep("protein_coding", 7), "rRNA", "miRNA", "protein_coding"))  # gen 8: ARN ribosomal
  X <- matrix(as.integer(5e6), nrow = 10, ncol = 10, dimnames = list(genes$gene_id, fid))
  X <- X + matrix(as.integer(seq(0, 3e5, length.out = 100)), 10)   # librerías algo distintas

  dis <- data.table(proyecto = "TCGA-LUAD", file_id = fid, file_name = paste0(fid, ".tsv"), md5 = "",
                    tamano = 1000, case_id = pac, paciente = pac, alicuota = ali, muestras = substr(ali, 1, 16),
                    sample_type = st, is_ffpe = FALSE, condicion = cond)
  dis[, pareado := ifelse(all(c("tumor", "normal") %in% condicion), "si", "no"), by = paciente]
  dis[, n_archivos_paciente_condicion := .N, by = .(paciente, condicion)]
  dis[, duplicado := ifelse(n_archivos_paciente_condicion > 1, "si", "no")]
  dis[, `:=`(sexo = "female", raza = "white", etnia = "not hispanic or latino", estado_vital = "Alive",
             edad_diagnostico = edad, estadio = "Stage I", diagnostico = "Adenocarcinoma, NOS",
             n_diagnosticos = 1L, criterio_diagnostico = "primario", tabaquismo = "Current Smoker",
             paquetes_anio = 20)]

  if (con_errores) {
    dis[file_id == "archivo-02", sample_type := "Primary Tumor"]
    dis[file_id == "archivo-03", sexo := "male"]
    dis[file_id == "archivo-05", pareado := "si"]
    dis[file_id == "archivo-06", `:=`(edad_diagnostico = 150, duplicado = "si")]
    dis[file_id == "archivo-07", alicuota := "TCGA-AA-9999-01A-11R-1107-07"]
    dis[file_id == "archivo-10", `:=`(n_archivos_paciente_condicion = 2L, duplicado = "si")]
    dis[file_id == "archivo-04", estadio := "stage i "]
    dis[file_id == "archivo-09", raza := "not reported"]
    X[1, "archivo-08"] <- NA_integer_
    genes[5, gene_name := ""]
    genes[6, gene_id := "ENSG123.1"]
    genes[9, gene_id := "ENSG00000000099.1_PAR_Y"]
    rownames(X) <- genes$gene_id
  }

  suma <- colSums(X, na.rm = TRUE)
  res <- data.table(file_id = fid, paciente = pac, condicion = cond, N_unmapped = 2e6, N_multimapping = 3e6,
                    N_noFeature = 1e6, N_ambiguous = 1e6, suma_unstranded = suma,
                    suma_stranded_first = round(suma / 2), suma_stranded_second = round(suma / 2))
  if (con_errores) res[file_id == "archivo-09", suma_unstranded := suma_unstranded + 1000]

  # Archivos "descargados" y su MD5
  rutas <- file.path(carpeta, "archivos", "TCGA-LUAD", paste0(fid, ".tsv"))
  for (k in 1:10) writeLines(c("gene_id\tunstranded", paste0(genes$gene_id, "\t", X[, k])), rutas[k])
  dis[, md5 := unname(tools::md5sum(rutas))]
  if (con_errores) {
    dis[file_id == "archivo-01", md5 := "00000000000000000000000000000000"]
    file.remove(rutas[10])
    writeLines("sobrante", file.path(carpeta, "archivos", "TCGA-LUAD", "archivo-99.tsv"))
  }

  fwrite(dis, file.path(carpeta, "diseno_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(res, file.path(carpeta, "resumen_star_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(genes, file.path(carpeta, "genes_gencode_v36.tsv"), sep = "\t")
  saveRDS(list(conteos = X, diseno = dis, genes = genes), file.path(carpeta, "conteos_TCGA-LUAD.rds"))
}

par_texto <- function(d, idc) if (nrow(d)) sort(paste(d$regla, d[[idc]])) else character()
leer_txt <- function(s) paste(readLines(file.path(s, "control_calidad.txt"), encoding = "UTF-8"), collapse = "\n")
contiene <- function(texto, patron) grepl(patron, texto, fixed = TRUE)

# Datos para la capa 1b: n archivos de tumor, cada uno de un paciente distinto,
# repartidos en placas. Si placa_rara = TRUE, los de la placa A999 tienen otro protocolo.
crear_datos_placas <- function(carpeta, placa_rara) {
  set.seed(1)
  n <- 40
  dir.create(file.path(carpeta, "archivos", "TCGA-LUAD"), recursive = TRUE, showWarnings = FALSE)
  placa <- c(rep(c("1107", "0946", "2066", "A262"), each = 8 + 1)[1:34], rep("A999", 6))
  pac <- sprintf("TCGA-BB-%04d", 1:n)
  ali <- paste0(pac, "-01A-11R-", placa, "-07")
  fid <- sprintf("archivo-%02d", 1:n)
  genes <- data.table(gene_id = sprintf("ENSG%011d.1", 1:10), gene_name = paste0("G", 1:10), gene_type = "protein_coding")
  asign <- round(rnorm(n, 43e6, 3e6))                  # lecturas asignadas
  X <- sapply(asign, function(a) { v <- rep(as.integer(a %/% 10), 10); v[1] <- v[1] + as.integer(a %% 10); v })
  dimnames(X) <- list(genes$gene_id, fid)
  suma <- colSums(X)
  nofeat <- round(suma * rnorm(n, 0.055, 0.008))       # ~5 % sin gen, como TCGA
  frac2 <- rnorm(n, 0.5, 0.005)                        # sin hebra
  if (placa_rara) {
    r <- placa == "A999"
    nofeat[r] <- round(suma[r] * rnorm(sum(r), 1.2, 0.05))   # ~45 % del total sin gen, como CPTAC
    frac2[r] <- rnorm(sum(r), 0.94, 0.005)                   # con hebra reversa
  }
  res <- data.table(file_id = fid, paciente = pac, condicion = "tumor",
                    N_unmapped = round(suma * rnorm(n, 0.037, 0.004)), N_multimapping = round(suma * rnorm(n, 0.105, 0.01)),
                    N_noFeature = nofeat, N_ambiguous = round(suma * rnorm(n, 0.11, 0.008)),
                    suma_unstranded = suma, suma_stranded_first = round(suma * (1 - frac2)), suma_stranded_second = round(suma * frac2))
  dis <- data.table(proyecto = "TCGA-LUAD", file_id = fid, file_name = paste0(fid, ".tsv"), md5 = "", tamano = 1000,
                    case_id = pac, paciente = pac, alicuota = ali, muestras = substr(ali, 1, 16),
                    sample_type = "Primary Tumor", is_ffpe = FALSE, condicion = "tumor", pareado = "no",
                    n_archivos_paciente_condicion = 1L, duplicado = "no", sexo = "female", raza = "white",
                    etnia = "not hispanic or latino", estado_vital = "Alive", edad_diagnostico = round(rnorm(n, 65, 8), 1),
                    estadio = "Stage I", diagnostico = "Adenocarcinoma, NOS", n_diagnosticos = 1L,
                    criterio_diagnostico = "primario", tabaquismo = "Current Smoker", paquetes_anio = 20)
  rutas <- file.path(carpeta, "archivos", "TCGA-LUAD", paste0(fid, ".tsv"))
  for (k in 1:n) writeLines(c("gene_id\tunstranded", paste0(genes$gene_id, "\t", X[, k])), rutas[k])
  dis[, md5 := unname(tools::md5sum(rutas))]
  fwrite(dis, file.path(carpeta, "diseno_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(res, file.path(carpeta, "resumen_star_TCGA-LUAD.tsv"), sep = "\t")
  fwrite(genes, file.path(carpeta, "genes_gencode_v36.tsv"), sep = "\t")
  saveRDS(list(conteos = X, diseno = dis, genes = genes), file.path(carpeta, "conteos_TCGA-LUAD.rds"))
}

base <- file.path(tempdir(), "prueba_control_calidad"); unlink(base, recursive = TRUE)

# ------------------------------------------------------------- escenario A ----
cat("\nEscenario A: errores conocidos (control positivo)\n")
dA <- file.path(base, "A_datos"); sA <- file.path(base, "A_salida")
crear_datos(dA, con_errores = TRUE)
r <- correr(dA, sA)
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  esperadas <- sort(c("archivo_md5_correcto archivo-01",
                      "barcode_11_es_normal archivo-02", "condicion_tumor_desde_sample_type archivo-02",
                      "clinica_sexo_unico_por_paciente archivo-03", "clinica_sexo_unico_por_paciente archivo-04",
                      "pareado_recalculado archivo-05",
                      "rango_edad archivo-06", "duplicado_coherente archivo-06",
                      "clave_paciente_en_alicuota_tcga archivo-07", "clave_muestra_en_alicuota_tcga archivo-07",
                      "matriz_sin_na archivo-08", "matriz_suma_igual_a_star archivo-09",
                      "archivo_descargado archivo-10", "n_archivos_recalculado archivo-10"))
  obtenidas <- par_texto(fread(file.path(sA, "capa2_fallas_archivos_TCGA-LUAD.tsv")), "file_id")
  comprobar("archivos: detecta todas las fallas esperadas (14)", all(esperadas %in% obtenidas),
            paste("no detectó:", paste(setdiff(esperadas, obtenidas), collapse = "; ")))
  comprobar("archivos: no informa fallas de más (sin falsos positivos)", all(obtenidas %in% esperadas),
            paste("de más:", paste(setdiff(obtenidas, esperadas), collapse = "; ")))
  rg <- fread(file.path(sA, "capa2_reglas_archivos_TCGA-LUAD.tsv"))
  comprobar("archivos: ninguna regla con error de evaluación", !any(rg$error),
            paste("con error:", paste(rg[error == TRUE, regla], collapse = ", ")))

  esp_g <- sort(c("gen_nombre_presente G5", "gen_id_formato_ensembl ENSG123.1", "gen_par_y_tiene_copia_x ENSG00000000099.1_PAR_Y"))
  fg <- fread(file.path(sA, "capa2_fallas_genes.tsv"))
  gen_ids <- fread(file.path(dA, "genes_gencode_v36.tsv"))
  fg[, gene_id := ifelse(gene_id == gen_ids$gene_id[5], "G5", gene_id)]
  obt_g <- par_texto(fg, "gene_id")
  comprobar("genes: exactamente las 3 fallas esperadas", identical(obt_g, esp_g),
            paste("obtenidas:", paste(obt_g, collapse = "; ")))
  rgg <- fread(file.path(sA, "capa2_reglas_genes.tsv"))
  comprobar("genes: ninguna regla con error de evaluación", !any(rgg$error))

  txt <- leer_txt(sA)
  comprobar("informe: 1 archivo sobrante (archivo-99)", contiene(txt, "archivos_sobrantes_en_carpeta") && contiene(txt, "archivo-99"))
  comprobar("informe: filas de la matriz = genes", grepl("filas_matriz_iguales_a_genes\\s+TRUE", txt))
  comprobar("capa 1: estadio escrito de más de una forma", contiene(txt, "estadio: categorías escritas de más de una forma"))
  comprobar("capa 1: raza con texto de faltante", contiene(txt, "raza: 1 textos que significan faltante"))
  comprobar("capa 1: edad con 1 valor extremo", contiene(txt, "edad_diagnostico: 1 valores extremos"))
  comprobar("capa 1: gene_name con 1 texto vacío", contiene(txt, "gene_name: 1 textos vacíos"))
  # Métricas de la matriz (capa 1b): se recalculan acá a mano para archivo-02 y se comparan
  Mq <- fread(file.path(sA, "capa1b_metricas_por_archivo.tsv"))
  Xq <- readRDS(file.path(dA, "conteos_TCGA-LUAD.rds"))$conteos[, "archivo-02"]
  comprobar("pct_mito = gen MT-CO1 / total (archivo-02)", abs(Mq[file_id == "archivo-02", pct_mito] - 100 * Xq[7] / sum(Xq)) < 1e-6)
  comprobar("pct_ribosomal = gen de tipo rRNA / total (archivo-02)", abs(Mq[file_id == "archivo-02", pct_ribosomal] - 100 * Xq[8] / sum(Xq)) < 1e-6)
  comprobar("pct_gen_top = gen más expresado / total (archivo-02)", abs(Mq[file_id == "archivo-02", pct_gen_top] - 100 * max(Xq) / sum(Xq)) < 1e-6)
  comprobar("capa1b_asociacion usa la columna eta2_H", "eta2_H" %in% names(fread(file.path(sA, "capa1b_asociacion.tsv"))) ||
              nrow(fread(file.path(sA, "capa1b_asociacion.tsv"))) == 0)
}

# ------------------------------------------------------------- escenario B ----
cat("\nEscenario B: falta la columna 'sexo'\n")
dB <- file.path(base, "B_datos"); crear_datos(dB, con_errores = FALSE)
d <- fread(file.path(dB, "diseno_TCGA-LUAD.tsv")); d[, sexo := NULL]; fwrite(d, file.path(dB, "diseno_TCGA-LUAD.tsv"), sep = "\t")
r <- correr(dB, file.path(base, "B_salida"))
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje nombra la columna", contiene(r$texto, "Faltan columnas") && contiene(r$texto, "sexo"), r$texto)

# ------------------------------------------------------------- escenario C ----
cat("\nEscenario C: file_id del resumen de STAR que no está en el diseño\n")
dC <- file.path(base, "C_datos"); crear_datos(dC, con_errores = FALSE)
s <- fread(file.path(dC, "resumen_star_TCGA-LUAD.tsv")); s[1, file_id := "archivo-XX"]; fwrite(s, file.path(dC, "resumen_star_TCGA-LUAD.tsv"), sep = "\t")
r <- correr(dC, file.path(base, "C_salida"))
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje dice que los file_id no coinciden", contiene(r$texto, "no coinciden"), r$texto)

# ------------------------------------------------------------- escenario D ----
cat("\nEscenario D: datos sin errores (control negativo)\n")
dD <- file.path(base, "D_datos"); sD <- file.path(base, "D_salida")
crear_datos(dD, con_errores = FALSE)
r <- correr(dD, sD)
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  fa <- fread(file.path(sD, "capa2_fallas_archivos_TCGA-LUAD.tsv")); fg <- fread(file.path(sD, "capa2_fallas_genes.tsv"))
  comprobar("archivos: 0 fallas", nrow(fa) == 0, paste(par_texto(fa, "file_id"), collapse = "; "))
  comprobar("genes: 0 fallas", nrow(fg) == 0, paste(par_texto(fg, "gene_id"), collapse = "; "))
  rg <- rbind(fread(file.path(sD, "capa2_reglas_archivos_TCGA-LUAD.tsv")), fread(file.path(sD, "capa2_reglas_genes.tsv")))
  comprobar("ninguna regla con error de evaluación", !any(rg$error))
  comprobar("todas las reglas declaran una fuente válida",
            all(rg$fuente %in% c("construccion", "GDC", "GENCODE", "definicion", "umbral_elegido")))
  comprobar("las reglas umbral_elegido tienen justificación", all(nchar(rg[fuente == "umbral_elegido", referencia]) > 0))
  txt <- leer_txt(sD)
  comprobar("0 archivos sobrantes", grepl("archivos_sobrantes_en_carpeta\\s+0", txt))
  comprobar("capa 1: sin categorías escritas de más de una forma", !contiene(txt, "escritas de más de una forma"))
  comprobar("capa 1: sin textos de faltante ni vacíos", !contiene(txt, "significan faltante") && !contiene(txt, "textos vacíos"))
  comprobar("capa 1: sin valores extremos", !contiene(txt, "valores extremos"))
}

# ------------------------------------------------------------- escenario E ----
cat("\nEscenario E: una regla sin fuente\n")
rE <- file.path(base, "E_reglas"); dir.create(rE, recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(file.path("scripts", "reglas", "reglas_genes.yaml"), rE))
ya <- readLines(file.path("scripts", "reglas", "reglas_archivos_gdc.yaml"), encoding = "UTF-8")
writeLines(c(ya, "- name: regla_sin_fuente", '  expr: "suma_unstranded >= 0"', '  description: "Regla de prueba sin meta."'),
           file.path(rE, "reglas_archivos_gdc.yaml"), useBytes = TRUE)
r <- correr(dD, file.path(base, "E_salida"), reglas = rE)
comprobar("se detiene", r$estado != 0)
comprobar("el mensaje nombra la regla sin fuente", contiene(r$texto, "sin fuente") && contiene(r$texto, "regla_sin_fuente"), r$texto)

# ------------------------------------------------------------- escenario F ----
cat("\nEscenario F: una placa con otro protocolo (capa 1b, control positivo)\n")
dF <- file.path(base, "F_datos"); sF <- file.path(base, "F_salida")
crear_datos_placas(dF, placa_rara = TRUE)
r <- correr(dF, sF)
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  ce <- fread(file.path(sF, "capa1b_concentracion_extremos.tsv"), colClasses = list(character = "grupo"))
  se <- ce[senal == TRUE]
  comprobar("señala la placa A999 en % sin gen", nrow(se[metrica == "pct_sin_gen" & variable == "placa" & grupo == "A999"]) == 1,
            paste(capture.output(print(se)), collapse = "\n"))
  comprobar("señala 'con hebra (reversa)' en la fracción de hebra",
            nrow(se[metrica == "frac_hebra2" & variable == "hebra" & grupo == "con hebra (reversa)"]) == 1)
  comprobar("no señala ninguna otra placa", all(se[variable == "placa", grupo] == "A999"),
            paste(unique(se[variable == "placa", grupo]), collapse = ", "))
  comprobar("todo lo señalado es la placa A999 o 'con hebra (reversa)'",
            all((se$variable == "placa" & se$grupo == "A999") | (se$variable == "hebra" & se$grupo == "con hebra (reversa)")))
  M <- fread(file.path(sF, "capa1b_metricas_por_archivo.tsv"), colClasses = list(character = "placa"))
  comprobar("lee las 5 placas del código de la alícuota", setequal(unique(M$placa), c("1107", "0946", "2066", "A262", "A999")))
  comprobar("clasifica la hebra de los 6 archivos de A999 como reversa y el resto sin hebra",
            all(M[placa == "A999", hebra] == "con hebra (reversa)") && all(M[placa != "A999", hebra] == "sin hebra"))
  comprobar("los % de las 5 categorías de STAR suman 100",
            all(abs(M$pct_asignadas + M$pct_sin_gen + M$pct_sin_mapear + M$pct_multimapeo + M$pct_ambiguas - 100) < 1e-6))
  comprobar("informe: lista la placa A999 entre los grupos con extremos", contiene(leer_txt(sF), "placa = A999"))
}

# ------------------------------------------------------------- escenario G ----
cat("\nEscenario G: todas las placas iguales (capa 1b, control negativo)\n")
dG <- file.path(base, "G_datos"); sG <- file.path(base, "G_salida")
crear_datos_placas(dG, placa_rara = FALSE)
r <- correr(dG, sG)
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  ce <- fread(file.path(sG, "capa1b_concentracion_extremos.tsv"))
  comprobar("ningún grupo señalado", nrow(ce) == 0 || !any(ce$senal), paste(capture.output(print(ce[senal == TRUE])), collapse = "\n"))
  txt <- leer_txt(sG)
  comprobar("informe: 'Ninguno' en grupos con extremos", grepl("concentran los extremos[^\n]*\n  Ninguno", txt))
}

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

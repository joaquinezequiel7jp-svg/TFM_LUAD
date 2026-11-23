# =============================================================================
# probar_explorar_metricas.R
# Prueba de scripts/explorar_metricas.R con datos inventados cuyos resultados se
# calculan a mano (no con el script):
#
#   Cohorte "TCGA-LUAD" (10 000 lecturas por archivo; % sin gen elegido a mano):
#     tumores T1–T4 (pacientes P1–P4, con par)          % sin gen 1; 1,1; 1,2; 1,4
#     tumores T5a y T5b (P5, con par, REPETIDO)          1,7; 2,1
#     tumores T6–T9 (P6–P9, sin par)                     2,8; 4; 6; 10   (T9 además con hebra 0,95)
#     normales N1–N5 (P1–P5)                             3 en todos      (MAD = 0)
#     R10 (P10, tumor recurrente, NO ENTRA)              50
#   Cohorte "CPTAC-3": 3 pares; el normal Q3n tiene N_ambiguous faltante.
#   Matriz: 18 genes con 10 lecturas, MT-CO1 con 20 y un ARN ribosomal con 0
#     -> % mitocondrial 10, % gen más expresado 10, genes detectados 19.
#
#   Esperado (a mano):
#     tumores TCGA, % sin gen: mediana 1,9; Bowley 0,469 (> 0,2: usa MAD doble);
#       con 2,5, la MAD simple marca T8 (6) y T9 (10); la MAD doble solo T9
#       (el mismo vector que la prueba de funciones_comunes.R)
#     normales TCGA, % sin gen: MAD = 0 -> sin z, informado
#     R10: sin z (no entra)
#     A tumor contra normal (% sin gen) = 3 tumores > 3, sobre 10 x 5 -> 3*5/50 = 0,3
#     Δ (tumor - normal), solo pares con un archivo por condición: P1–P4 ->
#       -2; -1,9; -1,8; -1,6 -> mediana -1,85; 4 pares usados; 1 excluido (P5)
#     hebra: clase mayoritaria "sin hebra"; T9 "con hebra (> 0,9)", no coincide
#     control 2c: TCGA suma 100; Q3n no (dato faltante)
#   Salidas (estructura del 2026-11-20): cada tabla citada en el informe existe en
#     tablas/ y cada archivo de tablas/ está citado; 2c_control_suma_100.tsv lista
#     solo Q3n; 4base_grupos_mad_cero.tsv tiene el grupo de normales TCGA; figuras
#     en PNG y PDF; ningún .tsv suelto fuera de tablas/.
#   Errores: un archivo del resumen que no está en el inventario -> se detiene;
#            falta --salida -> se detiene.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_explorar_metricas.R
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# =============================================================================

suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "explorar_metricas.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- isTRUE(condicion)
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", paste(detalle, collapse = " "), "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}
cerca <- function(a, b, tol = 1e-3) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
correr <- function(datos, inventario, salida, extra = character(0)) {
  a <- c(comillas(SCRIPT), "--datos", comillas(datos), "--inventario", comillas(inventario),
         if (!is.null(salida)) c("--salida", comillas(salida)), "--proyectos", "TCGA-LUAD", "CPTAC-3", extra)
  out <- suppressWarnings(system2(RSCRIPT, a, stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

# ----------------------------------------------------------- datos inventados ----
base <- file.path(tempdir(), "prueba_metricas"); unlink(base, recursive = TRUE)
dD <- file.path(base, "datos"); dS <- file.path(base, "salida"); dir.create(dD, recursive = TRUE)

genes <- data.table(gene_id = c(sprintf("G%02d", 1:18), "GMT", "GRR"),
                    gene_name = c(sprintf("GEN%02d", 1:18), "MT-CO1", "RNA5S1"),
                    gene_type = c(rep("protein_coding", 18), "Mt_protein_coding", "rRNA"))
fwrite(genes, file.path(dD, "genes_gencode_v36.tsv"), sep = "\t")
matriz <- function(ids) {
  X <- matrix(c(rep(10, 18), 20, 0), nrow = 20, ncol = length(ids), dimnames = list(genes$gene_id, ids))
  X
}
resumen <- function(ids, sin_gen_pct, frac2 = rep(0.5, length(ids)), ambiguas = rep(100, length(ids))) {
  nf <- round(sin_gen_pct * 100)
  asign <- 10000 - 200 - 300 - 100 - nf
  data.table(file_id = ids, N_unmapped = 200, N_multimapping = 300, N_noFeature = nf, N_ambiguous = ambiguas,
             suma_unstranded = asign, suma_stranded_first = round(asign * (1 - frac2)),
             suma_stranded_second = round(asign * frac2))
}
# TCGA
tid <- c("T1", "T2", "T3", "T4", "T5a", "T5b", "T6", "T7", "T8", "T9", "N1", "N2", "N3", "N4", "N5", "R10")
sg <- c(1, 1.1, 1.2, 1.4, 1.7, 2.1, 2.8, 4, 6, 10, rep(3, 5), 50)
fr <- c(rep(0.5, 9), 0.95, rep(0.5, 6))
fwrite(resumen(tid, sg, fr), file.path(dD, "resumen_star_TCGA-LUAD.tsv"), sep = "\t")
saveRDS(list(conteos = matriz(tid)), file.path(dD, "conteos_TCGA-LUAD.rds"))
inv_t <- data.table(cohorte = "TCGA-LUAD", archivo = tid,
                    paciente = c("P1", "P2", "P3", "P4", "P5", "P5", "P6", "P7", "P8", "P9", "P1", "P2", "P3", "P4", "P5", "P10"),
                    condicion = c(rep("tumor", 10), rep("normal", 5), "otro"),
                    entra = c(rep("si", 15), "no"),
                    pareado = c(rep("si", 6), rep("no", 4), rep("si", 5), "no"),
                    n_archivos_condicion = c(1, 1, 1, 1, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1))
# CPTAC
cid <- c("Q1t", "Q2t", "Q3t", "Q1n", "Q2n", "Q3n")
amb <- c(100, 100, 100, 100, 100, NA)
fwrite(resumen(cid, c(5, 6, 7, 4, 4.5, 5), ambiguas = amb), file.path(dD, "resumen_star_CPTAC-3.tsv"), sep = "\t")
saveRDS(list(conteos = matriz(cid)), file.path(dD, "conteos_CPTAC-3.rds"))
inv_c <- data.table(cohorte = "CPTAC-3", archivo = cid, paciente = rep(c("Q1", "Q2", "Q3"), 2),
                    condicion = rep(c("tumor", "normal"), each = 3), entra = "si", pareado = "si",
                    n_archivos_condicion = 1)
fInv <- file.path(base, "inventario_archivos.tsv")
fwrite(rbind(inv_t, inv_c), fInv, sep = "\t")

# ------------------------------------------------------------------ escenario A ----
cat("Escenario A: datos inventados\n")
r <- correr(dD, fInv, dS)
comprobar("el script termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  tab <- function(x) fread(file.path(dS, "tablas", x), na.strings = c("", "NA"))
  m <- tab("2b_metricas_por_archivo.tsv")
  comprobar("2b: % sin gen de T9 = 10", cerca(m[archivo == "T9", pct_sin_gen], 10))
  comprobar("2b: % mitocondrial 10, % gen más expresado 10 y 19 genes detectados (T1)",
            cerca(m[archivo == "T1", pct_mito], 10) && cerca(m[archivo == "T1", pct_gen_top], 10) &&
              m[archivo == "T1", genes_detectados] == 19)
  comprobar("2c: TCGA suma 100 en todos; Q3n (dato faltante) no",
            all(m[cohorte == "TCGA-LUAD", control_suma_100]) && !m[archivo == "Q3n", control_suma_100])
  s2 <- tab("2a_resumen_por_condicion.tsv")
  x <- s2[cohorte == "TCGA-LUAD" & metrica == "pct_sin_gen" & condicion == "tumor"]
  comprobar("2a: tumores TCGA, % sin gen: n = 10 (sin R10), mediana 1,9, Bowley 0,469",
            x$n == 10 && cerca(x$mediana, 1.9) && cerca(x$bowley, 0.4693878), x)
  tn <- tab("2a_tumor_contra_normal.tsv")
  y <- tn[cohorte == "TCGA-LUAD" & metrica == "pct_sin_gen"]
  comprobar("2a: A tumor contra normal = 0,3", cerca(y$A_tumor_vs_normal, 0.3), y)
  comprobar("2a: efecto de A = 0,3 (distancia 0,2) = mediano, con q", y$efecto == "mediano" && !is.na(y$q_A), y)
  comprobar("2a: tabla ordenada por distancia a 0,5 dentro de cada cohorte",
            all(tn[, !is.unsorted(-distancia_a_0.5, na.rm = TRUE), by = cohorte]$V1))
  comprobar("2a: mediana de Δ = -1,85 con 4 pares; 1 par excluido por repetidos",
            cerca(y$mediana_delta, -1.85) && y$pares_usados == 4 && y$pares_excluidos_por_repetidos == 1, y)
  e <- tab("4base_extremos_por_archivo.tsv")
  t25 <- e[cohorte == "TCGA-LUAD" & metrica == "pct_sin_gen" & condicion == "tumor" & extremo_2.5 == TRUE, sort(archivo)]
  d25 <- e[cohorte == "TCGA-LUAD" & metrica == "pct_sin_gen" & condicion == "tumor" & extremo_doble_2.5 == TRUE, sort(archivo)]
  comprobar("base 4: con 2,5, la MAD simple marca T8 y T9", identical(t25, c("T8", "T9")), t25)
  comprobar("base 4: con 2,5, la MAD doble marca solo T9", identical(d25, "T9"), d25)
  comprobar("base 4: T9 extremo hacia arriba (lado alto)", e[archivo == "T9" & metrica == "pct_sin_gen", lado] == "alto")
  comprobar("base 4: normales TCGA, % sin gen (MAD = 0) sin z",
            all(is.na(e[cohorte == "TCGA-LUAD" & metrica == "pct_sin_gen" & condicion == "normal", z])))
  comprobar("base 4: R10 (no entra) figura con su valor y sin z",
            nrow(e[archivo == "R10"]) > 0 && all(is.na(e[archivo == "R10", z])) && cerca(e[archivo == "R10" & metrica == "pct_sin_gen", valor], 50))
  comprobar("base 4: la fracción de hebra no está en la tabla de extremos", !"frac_hebra2" %in% e$metrica)
  cal <- tab("4base_calibracion.tsv")
  z1 <- cal[cohorte == "TCGA-LUAD" & metrica == "pct_sin_gen" & condicion == "tumor" & umbral == 2.5]
  comprobar("calibración: 2 extremos con MAD simple (0 con par) y 1 con MAD doble",
            z1$extremos == 2 && z1$extremos_con_par == 0 && z1$extremos_mad_doble == 1, z1)
  h <- tab("3b_hebra_por_archivo.tsv")
  comprobar("3b: T9 'con hebra (> 0,9)', no coincide con la mayoritaria 'sin hebra'",
            h[archivo == "T9", clase_hebra] == "con hebra (> 0,9)" && h[archivo == "T9", clase_mayoritaria] == "sin hebra" &&
              !h[archivo == "T9", coincide])
  comprobar("3b: T1 sin hebra (0,5) y coincide", h[archivo == "T1", clase_hebra] == "sin hebra" && h[archivo == "T1", coincide])
  txt <- readLines(file.path(dS, "metricas.txt"), encoding = "UTF-8")
  comprobar("informe: 2c nombra Q3n", any(grepl("Q3n", txt)))
  comprobar("informe: lista el grupo con MAD = 0 (normales, % sin gen)",
            any(grepl("TCGA-LUAD.*normal.*pct_sin_gen", txt)))
  fig <- as.vector(outer(c("2d_cajas_", "3c_hebra_"), c("TCGA-LUAD", "CPTAC-3"), paste0))
  comprobar("figuras 2d y 3c de cada cohorte, en PNG y PDF, dentro de figuras/",
            all(file.exists(file.path(dS, "figuras", c(paste0(fig, ".png"), paste0(fig, ".pdf"))))))
  # (2026-11-20) Estructura de salidas: toda tabla del informe es un archivo, y al revés
  citadas <- unique(unlist(regmatches(txt, gregexpr("tablas/[A-Za-z0-9_.-]+\\.tsv", txt))))
  en_carpeta <- file.path("tablas", list.files(file.path(dS, "tablas")))
  comprobar("cada tabla citada en el informe existe en tablas/ (al menos 14)",
            length(citadas) >= 14 && all(file.exists(file.path(dS, citadas))), setdiff(citadas, en_carpeta))
  comprobar("cada archivo de tablas/ está citado en el informe", all(en_carpeta %in% citadas), setdiff(en_carpeta, citadas))
  c2 <- tab("2c_control_suma_100.tsv")
  comprobar("2c_control_suma_100.tsv lista solo Q3n", identical(c2$archivo, "Q3n"), c2)
  mc <- tab("4base_grupos_mad_cero.tsv")
  comprobar("4base_grupos_mad_cero.tsv tiene normales TCGA, % sin gen",
            nrow(mc[cohorte == "TCGA-LUAD" & condicion == "normal" & metrica == "pct_sin_gen"]) == 1, mc)
  comprobar("ningún .tsv suelto en la carpeta de salida (todos en tablas/)",
            !length(list.files(dS, pattern = "\\.tsv$")), list.files(dS, pattern = "\\.tsv$"))
}

# ------------------------------------------------------------------ errores ----
cat("\nEscenario B: errores de entrada\n")
fInv2 <- file.path(base, "inventario_incompleto.tsv")
fwrite(rbind(inv_t[archivo != "T7"], inv_c), fInv2, sep = "\t")
r <- correr(dD, fInv2, file.path(base, "salida_b"))
comprobar("un archivo del resumen que no está en el inventario: se detiene",
          r$estado != 0 && grepl("no tienen los mismos archivos", r$texto), r$texto)
r <- correr(dD, fInv, NULL)
comprobar("sin --salida: se detiene", r$estado != 0 && grepl("Falta la opción --salida", r$texto), r$texto)

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

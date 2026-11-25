# =============================================================================
# probar_explorar_expresion.R
# Prueba de scripts/explorar_expresion.R con conteos inventados, con lo esperado
# armado a mano (no con el script). Necesita DESeq2.
#
#   Cohorte "TCGA-LUAD": 1950 genes base (200–5000 lecturas), los 6 genes del sexo,
#     20 genes en cero, 6 genes con lecturas en UN solo archivo que entra (y en el que
#     no entra) y 6 genes con lecturas en DOS archivos que entran.
#     Pacientes P1–P8 con par (P4 con DOS normales: N4a y N4b), tumores sin par T9 y T10,
#     y R11 (tumor recurrente, NO ENTRA). 19 archivos entran: 10 tumores y 9 normales.
#     Sexo registrado: hombres P1, P3, P6, P8, P10; mujeres P2, P4, P7, P9, R11; P5 sin dato
#     ("not reported"; su expresión es de hombre).
#     Casos puestos a propósito:
#       T3: tumor "degradado" (40 % de los genes con un factor al azar) -> atípico.
#       T1: tumor de hombre sin Y y sin XIST -> ambiguo; par "pérdida del Y".
#       N2: normal de una mujer registrada con perfil de hombre -> discordancia;
#           par P2 "sospecha de intercambio".
#   Cohorte "CPTAC-3": 4 pares sin problemas (Q1 y Q3 hombres, Q2 y Q4 mujeres) y, desde el 25/11:
#     Q5: mujer registrada con tumor y normal de perfil de hombre -> "tumor y normal coinciden
#         entre sí, no con el registro" (par entero, ficha dudosa);
#     Q6: hombre registrado con tumor de perfil de mujer y normal sin Y ni XIST (ambiguo) ->
#         "no coincide con el registro; el otro archivo es ambiguo".
#   Variación biológica (24/11): cada archivo tiene su propio nivel de cada gen base (factor
#     exp(N(0; 0,4))). Sin ella (primera versión), las muestras eran idénticas salvo el ruido del
#     conteo, la MAD quedaba diminuta y los 6 genes del sexo bastaban para marcar como atípicas a
#     las 3 mujeres entre 6 hombres (z ~ -9). Con ella, el sexo deja de pesar (simulación fuera de
#     los scripts: la tasa de falsos atípicos es la misma con y sin genes del sexo). Queda un
#     riesgo propio de los grupos muy chicos (MAD de 9 valores): ~4 % de que un normal limpio pase
#     el umbral 5 por azar; si esta comprobación falla, mirar los z que muestra.
#
#   Esperado (a mano):
#     filtro TCGA: 10 % de 19 = 1,9 -> al menos 2 archivos: 1950 + 6 + 6 = 1962 genes
#       (salen los 20 en cero y los 6 de un archivo, aunque también estén en R11).
#     atípico: T3 atípico con Spearman en el umbral 5; ningún normal atípico en 5.
#     (24/11, opción A) huecos y cortes automáticos, sin opciones:
#       0_huecos_sexo: entre los normales de TCGA, el hueco de XIST va del XIST más alto de los
#       normales con perfil de hombre (N1, N2, N3, N5, N6, N8) al más bajo de los de mujer (N4a,
#       N4b, N7), y el del Y al revés; corte = punto medio. Debajo del hueco de XIST: 4 hombres
#       registrados, 1 mujer (N2) y P5 sin dato; encima: 3 mujeres; separa los sexos (la mayoría
#       de cada sexo de su lado). Clasificación con esos cortes: discordancias N2, Q5t, Q5n y Q6t;
#       T1 y Q6n ambiguos; P5 no evaluable; patrones: P1 pérdida del Y, P2 sospecha de
#       intercambio (personas distintas), Q5 tumor y normal coinciden entre sí y no con el
#       registro, Q6 no coincide con el registro con el otro ambiguo, el resto concordante; P4
#       con 2 filas.
#     B: cortes manuales (los mismos, calculados aquí a mano) -> origen manual, dentro del hueco,
#       mismos resultados; un corte fuera del hueco (error de tipeo) -> "no" y aviso.
#     D: los sexos registrados de CPTAC cambiados (todos mujer): el hueco de CPTAC no cambia (el
#       registro no participa en el cálculo), pero no separa los sexos -> CPTAC sin corte y aviso;
#       TCGA igual que en A.
#     PCA: TCGA todos 10 ejes, tumores 9, normales 8; CPTAC (12 archivos) 10, 5 y 5.
#     Salidas: toda tabla citada existe y toda tabla está citada; figuras PNG y PDF.
#   Errores: inventario sin un archivo de la matriz; un solo corte; falta UTY.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_explorar_expresion.R
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# =============================================================================

suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "explorar_expresion.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
if (!requireNamespace("DESeq2", quietly = TRUE)) stop("La prueba necesita DESeq2 (Bioconductor)")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- isTRUE(condicion)
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", paste(capture.output(print(detalle)), collapse = "\n        "), "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}
correr <- function(datos, inventario, salida, extra = character(0)) {
  a <- c(comillas(SCRIPT), "--datos", comillas(datos), "--inventario", comillas(inventario),
         "--salida", comillas(salida), "--proyectos", "TCGA-LUAD", "CPTAC-3", extra)
  out <- suppressWarnings(system2(RSCRIPT, a, stdout = TRUE, stderr = TRUE))
  list(texto = paste(out, collapse = "\n"), estado = if (is.null(attr(out, "status"))) 0L else attr(out, "status"))
}

# ----------------------------------------------------------- datos inventados ----
base <- file.path(tempdir(), "prueba_expresion"); unlink(base, recursive = TRUE)
dD <- file.path(base, "datos"); dir.create(dD, recursive = TRUE)
set.seed(20261124)
SEXO_G <- c("XIST", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY")
genes <- data.table(gene_id = c(sprintf("B%04d", 1:1950), paste0("S", 1:6), sprintf("Z%02d", 1:20),
                                sprintf("U%02d", 1:6), sprintf("D%02d", 1:6)),
                    gene_name = c(sprintf("BASE%04d", 1:1950), SEXO_G, sprintf("CERO%02d", 1:20),
                                  sprintf("UNO%02d", 1:6), sprintf("DOS%02d", 1:6)),
                    gene_type = "protein_coding")
fwrite(genes, file.path(dD, "genes_gencode_v36.tsv"), sep = "\t")
media_base <- exp(runif(1950, log(200), log(5000)))

perfil_sexo <- function(tipo) switch(tipo,
  mujer = c(3000, rep(0.3, 5)), hombre = c(0.3, rep(400, 5)), ninguno = c(0.3, rep(0.3, 5)))
simular <- function(archivos, sexos, degradado = character(0), uno = character(0), dos = character(0)) {
  X <- matrix(0L, nrow(genes), length(archivos), dimnames = list(genes$gene_id, archivos))
  for (j in seq_along(archivos)) {
    sf <- runif(1, 0.7, 1.3)
    mu <- media_base * exp(rnorm(1950, 0, 0.4))      # variación biológica entre muestras
    if (archivos[j] %in% degradado) { k <- sample(1950, 780); mu[k] <- mu[k] * exp(rnorm(780, 0, 1.5)) }
    X[1:1950, j] <- rpois(1950, mu * sf)
    X[1950 + 1:6, j] <- rpois(6, perfil_sexo(sexos[j]) * sf)
    if (archivos[j] %in% uno) X[grep("^U", genes$gene_id), j] <- 100L
    if (archivos[j] %in% dos) X[grep("^D", genes$gene_id), j] <- 100L
  }
  X
}
# TCGA
t_arch <- c(paste0("T", 1:10), paste0("N", c(1:3, "4a", "4b", 5:8)), "R11")
t_pac  <- c(paste0("P", 1:10), paste0("P", c(1:4, 4, 5:8)), "P11")
t_cond <- c(rep("tumor", 10), rep("normal", 9), "recurrente")
reg_pac <- c(P1 = "male", P2 = "female", P3 = "male", P4 = "female", P5 = "not reported", P6 = "male",
             P7 = "female", P8 = "male", P9 = "female", P10 = "male", P11 = "female")
expr_pac <- c(P1 = "hombre", P2 = "mujer", P3 = "hombre", P4 = "mujer", P5 = "hombre", P6 = "hombre",
              P7 = "mujer", P8 = "hombre", P9 = "mujer", P10 = "hombre", P11 = "mujer")
t_sexo <- unname(expr_pac[t_pac])
t_sexo[t_arch == "T1"] <- "ninguno"     # pérdida del Y en el tumor de un hombre
t_sexo[t_arch == "N2"] <- "hombre"      # normal de una mujer registrada con perfil de hombre
Xt <- simular(t_arch, t_sexo, degradado = "T3", uno = c("T5", "R11"), dos = c("T6", "N7"))
saveRDS(Xt, file.path(dD, "conteos_TCGA-LUAD.rds"))
fwrite(data.table(file_id = t_arch, sexo = unname(reg_pac[t_pac])), file.path(dD, "diseno_TCGA-LUAD.tsv"), sep = "\t")
# CPTAC
c_arch <- c(paste0("Q", 1:6, "t"), paste0("Q", 1:6, "n")); c_pac <- rep(paste0("Q", 1:6), 2)
c_sexo <- c(c("hombre", "mujer", "hombre", "mujer", "hombre", "mujer"),     # tumores (Q6t: perfil de mujer)
            c("hombre", "mujer", "hombre", "mujer", "hombre", "ninguno"))   # normales (Q6n: sin Y ni XIST)
c_reg <- rep(c("male", "female", "male", "female", "female", "male"), 2)   # Q5 registrada mujer; Q6 hombre
Xc <- simular(c_arch, c_sexo)
saveRDS(Xc, file.path(dD, "conteos_CPTAC-3.rds"))
fwrite(data.table(file_id = c_arch, sexo = c_reg), file.path(dD, "diseno_CPTAC-3.tsv"), sep = "\t")
# Inventario (como el 1b del script 1)
inv <- rbind(
  data.table(cohorte = "TCGA-LUAD", archivo = t_arch, paciente = t_pac,
             condicion = ifelse(t_cond == "recurrente", "otro", t_cond)),
  data.table(cohorte = "CPTAC-3", archivo = c_arch, paciente = c_pac, condicion = rep(c("tumor", "normal"), each = 6)))
inv[, entra := ifelse(condicion %in% c("tumor", "normal"), "si", "no")]
inv[, pareado := "no"]
inv[entra == "si", pareado := ifelse(all(c("tumor", "normal") %in% condicion), "si", "no"), by = .(cohorte, paciente)]
inv[, n_archivos_condicion := .N, by = .(cohorte, paciente, condicion)]
fInv <- file.path(base, "inventario.tsv"); fwrite(inv, fInv, sep = "\t")

tab <- function(dS, n) fread(file.path(dS, "tablas", n), sep = "\t", encoding = "UTF-8")

# ---------------------------------------------------- A: sin cortes ----
cat("Escenario A: sin opciones de corte (cortes automáticos, opción A del 24/11)\n")
dA <- file.path(base, "salida_a")
r <- correr(dD, fInv, dA)
comprobar("termina sin error", r$estado == 0, r$texto)
if (r$estado == 0) {
  g <- tab(dA, "0_archivos_y_genes.tsv")
  comprobar("TCGA: 19 archivos entran (10 tumores, 9 normales); el recurrente no",
            g[cohorte == "TCGA-LUAD", archivos_que_entran == 19 & tumores == 10 & normales == 9], g)
  comprobar("filtro TCGA: al menos 2 archivos; 1962 genes (salen los 20 en cero y los 6 de un archivo, aunque estén en R11)",
            g[cohorte == "TCGA-LUAD", genes_filtro == 1962 & minimo_archivos_cpm == 2], g)
  at <- tab(dA, "4atipico_por_archivo.tsv")
  comprobar("T3 (degradado) atípico con Spearman en el umbral 5", isTRUE(at[archivo == "T3", atipico_spearman_5]),
            at[archivo == "T3", .(d_spearman, z_spearman)])
  comprobar("ningún normal atípico con Spearman en el umbral 5 (control negativo)",
            !any(at[condicion == "normal", atipico_spearman_5], na.rm = TRUE), at[condicion == "normal", .(archivo, z_spearman)])
  comprobar("el atípico trae Pearson y la regla de GTEx al lado",
            all(c("d_pearson", "z_pearson", "atipico_pearson_2.5", "fuera_iqr_spearman", "fuera_iqr_pearson") %in% names(at)), names(at))
  as <- tab(dA, "4atipico_por_sexo.tsv")
  comprobar("4atipico_por_sexo: atípicos por cohorte, condición, sexo registrado y umbral (TCGA normales: mujer, hombre y sin dato)",
            setequal(as[cohorte == "TCGA-LUAD" & condicion == "normal" & umbral == 5, sexo_registrado], c("mujer", "hombre", "sin dato")) &&
            all(c("atipicos_spearman", "pct_atipicos_spearman") %in% names(as)), as)
  ra <- tab(dA, "4atipico_resumen.tsv")
  comprobar("4atipico_resumen: coincidencia Spearman/Pearson por cohorte, condición y umbral (3 umbrales x 4 grupos)",
            nrow(ra) == 12 && all(c("en_ambas", "solo_spearman", "solo_pearson") %in% names(ra)), ra)
  sx <- tab(dA, "11b_sexo_por_archivo.tsv")
  comprobar("11b: R11 (no entra) no figura", !"R11" %in% sx$archivo, sx)
  comprobar("11b: XIST alto en las mujeres y promedio Y alto en los hombres (con el perfil puesto)",
            min(sx[archivo %in% c("T2", "T4", "N4a", "T7", "N7"), XIST]) > max(sx[archivo %in% c("T3", "N3", "T6", "N2"), XIST]) &&
            min(sx[archivo %in% c("T3", "N3", "N2"), promedio_Y]) > max(sx[archivo %in% c("T2", "T4", "T1"), promedio_Y]), sx)
  pa <- tab(dA, "12a_sexo_por_par.tsv")
  comprobar("12a: una fila por combinación (P4 con 2 normales = 2 filas; 9 en TCGA)",
            nrow(pa[cohorte == "TCGA-LUAD"]) == 9 && nrow(pa[paciente == "P4"]) == 2, pa)
  hu <- tab(dA, "0_huecos_sexo.tsv")
  sxn <- sx[cohorte == "TCGA-LUAD" & condicion == "normal"]
  esp_x <- c(max(sxn[archivo %in% c("N1", "N2", "N3", "N5", "N6", "N8"), XIST]), min(sxn[archivo %in% c("N4a", "N4b", "N7"), XIST]))
  esp_y <- c(max(sxn[archivo %in% c("N4a", "N4b", "N7"), promedio_Y]), min(sxn[archivo %in% c("N1", "N2", "N3", "N5", "N6", "N8"), promedio_Y]))
  hx <- hu[cohorte == "TCGA-LUAD" & base == "normales" & eje == "XIST"]
  hy <- hu[cohorte == "TCGA-LUAD" & base == "normales" & eje == "promedio_Y"]
  comprobar("0_huecos_sexo: hueco de los normales de TCGA entre las dos nubes (XIST y Y), punto medio, 9 normales; 8 filas en total",
            nrow(hu) == 8 && nrow(hx) == 1 && nrow(hy) == 1 && hx$archivos == 9 &&
            abs(hx$limite_inferior - esp_x[1]) < 1e-9 && abs(hx$limite_superior - esp_x[2]) < 1e-9 &&
            abs(hx$punto_medio - mean(esp_x)) < 1e-9 &&
            abs(hy$limite_inferior - esp_y[1]) < 1e-9 && abs(hy$limite_superior - esp_y[2]) < 1e-9, list(hu, esp_x, esp_y))
  comprobar("0_huecos_sexo: debajo del hueco de XIST 6 normales (4 hombres y 1 mujer registrados, P5 sin dato), encima 3 mujeres; separa los sexos",
            hx$debajo == 6 && hx$hombres_debajo == 4 && hx$mujeres_debajo == 1 && hx$encima == 3 && hx$mujeres_encima == 3 &&
            hx$hombres_encima == 0 && hx$separa_sexos == "sí" && hy$separa_sexos == "sí", hx)
  ct <- tab(dA, "0_cortes_sexo.tsv")
  comprobar("0_cortes_sexo: corte automático = punto medio del hueco de los normales, dentro del hueco, en las dos cohortes",
            all(grepl("^automático", ct$origen)) && all(ct$dentro_hueco_normales == "sí") &&
            abs(ct[cohorte == "TCGA-LUAD", corte_xist] - hx$punto_medio) < 1e-9 &&
            abs(ct[cohorte == "TCGA-LUAD", corte_y] - hy$punto_medio) < 1e-9, ct)
  di <- tab(dA, "11c_discordancias.tsv")
  comprobar("discordancias: N2 (TCGA), Q5t y Q5n (mujer registrada, perfil de hombre) y Q6t (hombre registrado, perfil de mujer)",
            setequal(di$archivo, c("N2", "Q5t", "Q5n", "Q6t")) && nrow(di) == 4, di)
  comprobar("T1 (sin Y y sin XIST) queda 'ambiguo' y no cuenta como discordancia",
            sx[archivo == "T1", sexo_por_expresion == "ambiguo" & coincide == "no evaluable"], sx[archivo == "T1"])
  comprobar("P5 (sin sexo registrado): no evaluable", all(sx[paciente == "P5", coincide == "no evaluable"]), sx[paciente == "P5"])
  comprobar("P1: compatible con pérdida del Y en el tumor", pa[paciente == "P1", patron] == "compatible con pérdida del Y en el tumor",
            pa[paciente == "P1"])
  comprobar("P2 (tumor de mujer, normal de hombre): sospecha de intercambio (personas distintas)",
            pa[paciente == "P2", patron] == "sospecha de intercambio (tumor y normal de personas distintas)", pa[paciente == "P2"])
  comprobar("Q5 (tumor y normal de hombre, registrada mujer): coinciden entre sí, no con el registro",
            pa[paciente == "Q5", patron] == "tumor y normal coinciden entre sí, no con el registro", pa[paciente == "Q5"])
  comprobar("Q6 (tumor de mujer, normal ambiguo, registrado hombre): no coincide con el registro; el otro ambiguo",
            pa[paciente == "Q6", patron] == "no coincide con el registro; el otro archivo es ambiguo", pa[paciente == "Q6"])
  comprobar("el resto concordante (P4 con 2 filas; P5 sin sexo registrado también; CPTAC Q1-Q4)",
            all(pa[!paciente %in% c("P1", "P2", "Q5", "Q6"), patron] == "concordante"), pa[!paciente %in% c("P1", "P2", "Q5", "Q6")])
  nc <- tab(dA, "12b_pares_no_concordantes.tsv")
  comprobar("12b: no concordantes = P1, P2, Q5 y Q6", setequal(nc$paciente, c("P1", "P2", "Q5", "Q6")), nc)
  pc <- tab(dA, "11c_percentiles.tsv")
  comprobar("11c_percentiles: por cohorte, medida, sexo registrado y condición", nrow(pc) > 0 &&
            all(c("p05", "p50", "p95") %in% names(pc)), pc)
  pv <- tab(dA, "13base_pca_varianza.tsv")
  ejes <- pv[, .N, by = .(cohorte, conjunto)]
  esperado <- data.table(cohorte = c(rep("TCGA-LUAD", 3), rep("CPTAC-3", 3)),
                         conjunto = rep(c("todos", "tumores", "normales"), 2), N = c(10L, 9L, 8L, 10L, 5L, 5L))
  comprobar("PCA: ejes TCGA 10/9/8, CPTAC 10/5/5", isTRUE(all.equal(ejes[order(cohorte, conjunto)], esperado[order(cohorte, conjunto)],
                                                                    check.attributes = FALSE)), ejes)
  pp <- tab(dA, "13base_pca_puntajes.tsv")
  comprobar("PCA: puntajes de 19+10+9 archivos en TCGA y 12+6+6 en CPTAC",
            nrow(pp[cohorte == "TCGA-LUAD"]) == 38 && nrow(pp[cohorte == "CPTAC-3"]) == 24, pp[, .N, by = .(cohorte, conjunto)])
  pw <- tab(dA, "13base_pca_pesos_TCGA-LUAD_todos.tsv")
  comprobar("PCA: pesos de los 1962 genes filtrados de TCGA", nrow(pw) == 1962, nrow(pw))
  txt <- readLines(file.path(dA, "expresion.txt"), encoding = "UTF-8")
  comprobar("informe: muestra los huecos y no avisa nada (cortes automáticos dentro del hueco)",
            any(grepl("0_huecos_sexo.tsv", txt, fixed = TRUE)) && !any(grepl("^AVISO", txt)))
  citadas <- unique(unlist(regmatches(txt, gregexpr("tablas/[A-Za-z0-9_.-]+\\.tsv", txt))))
  en_carpeta <- file.path("tablas", list.files(file.path(dA, "tablas")))
  comprobar("cada tabla citada en el informe existe en tablas/", length(citadas) >= 16 && all(file.exists(file.path(dA, citadas))),
            setdiff(citadas, en_carpeta))
  comprobar("cada archivo de tablas/ está citado en el informe", all(en_carpeta %in% citadas), setdiff(en_carpeta, citadas))
  fig <- as.vector(outer(c("11a_sexo_", "12c_pares_"), c("TCGA-LUAD", "CPTAC-3"), paste0))
  comprobar("figuras 11a y 12c de cada cohorte, en PNG y PDF",
            all(file.exists(file.path(dA, "figuras", c(paste0(fig, ".png"), paste0(fig, ".pdf"))))))
  comprobar("sessionInfo guardado", file.exists(file.path(dA, "sessionInfo_expresion.txt")))

  # ------------------------------------------------ B: con cortes ----
  cat("\nEscenario B: cortes manuales (reemplazan al automático)\n")
  corte <- function(coh, mujeres, hombres) {
    s <- sx[cohorte == coh]
    c(xist = (max(s[archivo %in% hombres, XIST]) + min(s[archivo %in% mujeres, XIST])) / 2,
      y = (max(s[archivo %in% mujeres, promedio_Y]) + min(s[archivo %in% hombres, promedio_Y])) / 2)
  }
  kt <- corte("TCGA-LUAD", c("T2", "T4", "N4a", "N4b", "T7", "N7", "T9"), c("T3", "N3", "T5", "N5", "T6", "N6", "T8", "N8", "T10", "N1", "N2"))
  kc <- corte("CPTAC-3", c("Q2t", "Q2n", "Q4t", "Q4n", "Q6t"), c("Q1t", "Q1n", "Q3t", "Q3n", "Q5t", "Q5n"))
  dB <- file.path(base, "salida_b")
  r <- correr(dD, fInv, dB, c("--corte-xist", sprintf("TCGA-LUAD=%.4f", kt[["xist"]]), sprintf("CPTAC-3=%.4f", kc[["xist"]]),
                              "--corte-y", sprintf("TCGA-LUAD=%.4f", kt[["y"]]), sprintf("CPTAC-3=%.4f", kc[["y"]])))
  comprobar("termina sin error", r$estado == 0, r$texto)
  if (r$estado == 0) {
    di <- tab(dB, "11c_discordancias.tsv")
    comprobar("con los cortes manuales, las mismas discordancias (N2, Q5t, Q5n, Q6t)",
              setequal(di$archivo, c("N2", "Q5t", "Q5n", "Q6t")) && nrow(di) == 4, di)
    ct <- tab(dB, "0_cortes_sexo.tsv")
    comprobar("0_cortes_sexo: origen manual, los cortes dados, dentro del hueco de los normales",
              all(grepl("^manual", ct$origen)) && all(ct$dentro_hueco_normales == "sí") &&
              abs(ct[cohorte == "TCGA-LUAD", corte_xist] - kt[["xist"]]) < 1e-3, ct)
  }
  dB2 <- file.path(base, "salida_b2")
  r <- correr(dD, fInv, dB2, c("--corte-xist", sprintf("TCGA-LUAD=%.4f", 10 * kt[["xist"]] + 100), sprintf("CPTAC-3=%.4f", kc[["xist"]]),
                               "--corte-y", sprintf("TCGA-LUAD=%.4f", kt[["y"]]), sprintf("CPTAC-3=%.4f", kc[["y"]])))
  if (r$estado == 0) {
    ct <- tab(dB2, "0_cortes_sexo.tsv")
    txt <- readLines(file.path(dB2, "expresion.txt"), encoding = "UTF-8")
    comprobar("corte manual fuera del hueco (error de tipeo): dentro_hueco_normales = no en TCGA (sí en CPTAC) y AVISO en el informe",
              ct[cohorte == "TCGA-LUAD", dentro_hueco_normales] == "no" && ct[cohorte == "CPTAC-3", dentro_hueco_normales] == "sí" &&
              any(grepl("^AVISO: el corte de TCGA-LUAD no cae dentro del hueco", txt)), list(ct, grep("AVISO", txt, value = TRUE)))
  } else comprobar("corte manual fuera del hueco: termina sin error", FALSE, r$texto)

  # ------------------------------------------------ D: registro sin hombres en CPTAC ----
  cat("\nEscenario D: CPTAC con todos los sexos registrados como mujer (el hueco no separa los sexos)\n")
  dD4 <- file.path(base, "datos_cptac_mujeres"); dir.create(dD4)
  for (f in list.files(dD)) file.copy(file.path(dD, f), dD4)
  fwrite(data.table(file_id = c_arch, sexo = "female"), file.path(dD4, "diseno_CPTAC-3.tsv"), sep = "\t")
  dS4 <- file.path(base, "salida_d")
  r <- correr(dD4, fInv, dS4)
  comprobar("termina sin error", r$estado == 0, r$texto)
  if (r$estado == 0) {
    hu4 <- tab(dS4, "0_huecos_sexo.tsv")
    num <- c("limite_inferior", "limite_superior", "punto_medio", "debajo", "encima")
    comprobar("el hueco de CPTAC no cambia al cambiar los sexos registrados (el registro no participa en el cálculo)",
              isTRUE(all.equal(hu4[cohorte == "CPTAC-3", ..num], hu[cohorte == "CPTAC-3", ..num], check.attributes = FALSE)),
              list(hu4[cohorte == "CPTAC-3"], hu[cohorte == "CPTAC-3"]))
    ct4 <- tab(dS4, "0_cortes_sexo.tsv")
    sx4 <- tab(dS4, "11b_sexo_por_archivo.tsv")
    txt4 <- readLines(file.path(dS4, "expresion.txt"), encoding = "UTF-8")
    comprobar("CPTAC: no separa los sexos -> sin corte, todos 'sin corte (pendiente)' y AVISO; TCGA con corte automático",
              hu4[cohorte == "CPTAC-3" & base == "normales", all(separa_sexos == "no")] &&
              is.na(ct4[cohorte == "CPTAC-3", corte_xist]) && grepl("^sin corte", ct4[cohorte == "CPTAC-3", origen]) &&
              all(sx4[cohorte == "CPTAC-3", sexo_por_expresion] == "sin corte (pendiente)") &&
              grepl("^automático", ct4[cohorte == "TCGA-LUAD", origen]) &&
              any(grepl("^AVISO: sin corte en CPTAC-3", txt4)), list(ct4, grep("AVISO", txt4, value = TRUE)))
  }
}

# ------------------------------------------------------------------ errores ----
cat("\nEscenario C: errores de entrada\n")
fInv2 <- file.path(base, "inventario_incompleto.tsv")
fwrite(inv[archivo != "T7"], fInv2, sep = "\t")
r <- correr(dD, fInv2, file.path(base, "salida_c1"))
comprobar("un archivo de la matriz que no está en el inventario: se detiene",
          r$estado != 0 && grepl("no tienen los mismos archivos", r$texto), r$texto)
r <- correr(dD, fInv, file.path(base, "salida_c2"), c("--corte-xist", "6"))
comprobar("un solo corte: se detiene (van juntos)", r$estado != 0 && grepl("van juntos", r$texto), r$texto)
dD3 <- file.path(base, "datos_sin_uty"); dir.create(dD3)
for (f in list.files(dD)) file.copy(file.path(dD, f), dD3)
g3 <- copy(genes); g3[gene_name == "UTY", gene_name := "OTRO"]
fwrite(g3, file.path(dD3, "genes_gencode_v36.tsv"), sep = "\t")
r <- correr(dD3, fInv, file.path(base, "salida_c3"))
comprobar("falta un gen del Y (UTY): se detiene nombrándolo", r$estado != 0 && grepl("UTY aparece 0 veces", r$texto), r$texto)

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

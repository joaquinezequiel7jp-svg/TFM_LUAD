# =============================================================================
# probar_explorar_informe.R
# Prueba de scripts/explorar_informe.R (script 5) con una cohorte inventada "TCGA-LUAD" de 10
# archivos: P1 (T1a, T1b, N1: dos tumores), P2–P3 y P5 (un par cada uno), P4 (tumor sin par).
# Resultados esperados (calculados a mano):
#   extremos en pct_sin_gen (destino): T1a y T3; en pct_mito: T2; atípicos: T1a y T3; N5 de otra hebra.
#   4c, umbral 3,5: salen 2 por extremo, 1 por hebra, 3 en la unión; 4 pares, 2 perdidos (P3 y P5).
#   P6–P9: tumores sin par, sin extremos (agregados para que la 4b tenga potencia).
#   4b, tumores, pct_sin_gen, 3,5: tabla 2 / 0 / 0 / 8, Fisher de una cola p = 1 / C(10, 2) = 1/45;
#     pct_mito (T2 extremo, no atípico) p = 1; BH con 2 métricas: q = 2/45 < 0,05 -> pct_sin_gen tiene peso.
#   4d (regla b, umbral 5): salen T1a y T3; P3 pierde el par (1); atrapa los 2 atípicos; ningún normal.
#   4d (hebra, 5): N5 sale solo por la hebra; unión: 1 normal, 2 pares perdidos (P3 y P5).
#   8b: P1, 2 archivos; campo elegido preservation_method (T1a FFPE); analysis_id (identificador) no.
#   8b: T1a sale por exclusión técnica, T1b queda; a P1 le queda 1 (no se aplica d).
#   9d (e): T2 (P2) con neoadyuvancia sale; T1a anotado pero ya sale por c; T4 y T5 en sensibilidad.
#   Conjunto de análisis: sospecha de intercambio solo en la combinación T1a-N1 (T1a ya salió): P1 ingresa con T1b.
#   9c: solo "Prior malignancy" (3 archivos): 3 umbrales x 2 (extremo, atípico) = 6 filas.
#   Covariables: placa vías i+ii+iii (6b con 2,5 y 3,5); hospital solo i (7b);
#     la familia marcada como identificador por el script 4 (E12 dentro de cada condición) no entra; RIN sin vías.
#   14 (todos): sexo contra hospital = misma partición -> "idénticas", V = 1; edad contra RIN
#     (= edad / 10) -> Spearman 1.
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_explorar_informe.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "explorar_informe.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", SCRIPT, ")")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- tryCatch(isTRUE(condicion), error = function(e) FALSE)
  detalle <- tryCatch(detalle, error = function(e) conditionMessage(e))
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", paste(detalle, collapse = " "), "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}

# ----------------------------------------------------------- datos inventados ----
P <- "TCGA-LUAD"
ids <- c("T1a", "T1b", "N1", "T2", "N2", "T3", "N3", "T4", "T5", "N5", "T6", "T7", "T8", "T9")
pac <- c("P1", "P1", "P1", "P2", "P2", "P3", "P3", "P4", "P5", "P5", "P6", "P7", "P8", "P9")
cond <- ifelse(startsWith(ids, "T"), "tumor", "normal")
edad <- c(P1 = 60, P2 = 65, P3 = 70, P4 = 55, P5 = 75, P6 = 50, P7 = 52, P8 = 54, P9 = 56)[pac]
base <- file.path(tempdir(), "prueba_informe"); unlink(base, recursive = TRUE)
dI <- file.path(base, "inv"); dM <- file.path(base, "met"); dE <- file.path(base, "exp"); dV <- file.path(base, "var")
dMeta <- file.path(base, "meta"); dD <- file.path(base, "dis")
for (d in c(dI, dM, dE, dV, dMeta, dD)) dir.create(d, recursive = TRUE)
w <- function(t, d, n) fwrite(t, file.path(d, n), sep = "\t")
w(data.table(cohorte = P, archivo = ids, paciente = pac, condicion = cond, entra = "si", pareado = ifelse(pac %in% c("P4", "P6", "P7", "P8", "P9"), "no", "si")), dI, "1b_inventario_por_archivo.tsv")
ext_m <- function(m, valor, ext) data.table(cohorte = P, archivo = ids, condicion = cond, entra = "si", metrica = m, valor = valor,
  usa_mad_doble = FALSE, `extremo_2.5` = ext, `extremo_3.5` = ext, `extremo_5` = ext,
  `extremo_doble_2.5` = NA, `extremo_doble_3.5` = NA, `extremo_doble_5` = NA)
w(rbind(ext_m("pct_sin_gen", ifelse(ids %in% c("T1a", "T3"), 60, 5), ids %in% c("T1a", "T3")),
        ext_m("pct_mito", ifelse(ids == "T2", 30, 2), ids == "T2"),
        ext_m("frac_hebra2", 0.5, ids == "N5")), dM, "4base_extremos_por_archivo.tsv")
w(data.table(cohorte = P, archivo = ids, clase_hebra = ifelse(ids == "N5", "con hebra", "sin hebra"), coincide = ids != "N5"), dM, "3b_hebra_por_archivo.tsv")
at <- ids %in% c("T1a", "T3")
w(data.table(cohorte = P, archivo = ids, `atipico_spearman_2.5` = at, `atipico_spearman_3.5` = at, `atipico_spearman_5` = at), dE, "4atipico_por_archivo.tsv")
w(data.table(cohorte = P, paciente = c("P1", "P1", "P2", "P3", "P5"), archivo_tumor = c("T1a", "T1b", "T2", "T3", "T5"),
             archivo_normal = c("N1", "N1", "N2", "N3", "N5"),
             patron = c("sospecha de intercambio (tumor y normal de personas distintas)", rep("concordante", 4))), dE, "12a_sexo_por_par.tsv")
w(data.table(cohorte = P, familia = c("G1", "G2", "G3", "C1"), tipo = c("grupos", "grupos", "grupos", "continua"),
             representante = c("derivada.placa", "cases.0.tissue_source_site.code", "cases.0.samples.0.pathology_report_uuid",
                               "cases.0.samples.0.portions.0.analytes.0.rna_integrity_number"),
             rol = "tecnica", motivo_exclusion = c("ninguno", "ninguno", "identificador de paciente (dentro de tumor)", "ninguno"), nivel = c("muestra", "paciente", "muestra", "muestra"),
             campos = c("derivada.placa", "cases.0.tissue_source_site.code ; bam.cases.0.tissue_source_site.code",
                        "cases.0.samples.0.pathology_report_uuid", "cases.0.samples.0.portions.0.analytes.0.rna_integrity_number")), dV, "5c_familias.tsv")
placa <- c("X", "X", "X", "Y", "Y", "Y", "Z", "Z", "Z", "Z", "Z", "Z", "Z", "Z")
hosp <- ifelse(pac %in% c("P1", "P2"), "44", "MN")
w(rbind(data.table(cohorte = P, archivo = ids, condicion = cond, familia = "G1", representante = "derivada.placa", tipo = "grupos", valor = placa),
        data.table(cohorte = P, archivo = ids, condicion = cond, familia = "G2", representante = "hospital", tipo = "grupos", valor = hosp),
        data.table(cohorte = P, archivo = ids, condicion = cond, familia = "G3", representante = "uuid", tipo = "grupos", valor = placa),
        data.table(cohorte = P, archivo = ids, condicion = cond, familia = "C1", representante = "rin", tipo = "continua", valor = as.character(edad / 10))),
  dV, "14base_archivo_por_familia.tsv")
w(data.table(cohorte = P, bloque = "técnico", familia = "G1", grupo = "X", metrica = "pct_sin_gen", umbral = c(2.5, 3.5), version = "V1"), dV, "6b_grupos_senalados.tsv")
w(data.table(cohorte = P, bloque = "técnico", familia = "G2", metrica = "pct_mito"), dV, "7b_familias_senaladas.tsv")
w(data.table(cohorte = P, pca = c("tumores", "todos"), bloque = "técnico", familia = c("G1", "G3"), clase = "familia", ponderado = c(5, 3), categoria = "grande"), dV, "13a_via_ii.tsv")
w(data.table(cohorte = P, familia = c("G1", "C1"), alineada = c(TRUE, FALSE)), dV, "10b_familias.tsv")
w(data.table(cohorte = P, paciente = "P1", condicion = "tumor", n_archivos = 2), dI, "8a_repetidos_por_paciente.tsv")
w(data.table(cohorte = P, campo = c("cases.0.samples.0.preservation_method", "analysis.analysis_id"), identificador = c("no", "si"), pacientes = 1, total = 1), dI, "8c_campos_resumen.tsv")
w(data.table(file_id = ids, `cases.0.samples.0.preservation_method` = ifelse(ids == "T1a", "FFPE", "OCT"), `analysis.analysis_id` = paste0("a", seq_along(ids))), dMeta, "crudo_archivos_TCGA-LUAD.tsv")
w(data.table(bam_id = paste0("b", ids), file_id = ids, `bam.file_name` = paste0(ids, ".bam")), dMeta, "crudo_bam_TCGA-LUAD.tsv")
w(data.table(cohorte = P, archivo = c("T2", "T4", "T5", "T1a", "T2"), categoria = c(rep("Prior malignancy", 3), "Other", "Neoadjuvant therapy")), dI, "9b_anotaciones.tsv")
w(data.table(file_id = ids, alicuota = paste0("TCGA-00-", ids), sexo = ifelse(pac %in% c("P1", "P2"), "female", "male"), edad_diagnostico = edad,
             tabaquismo = "Never", estadio = ifelse(pac %in% c("P4", "P5"), "Stage II", "Stage I")), dD, "diseno_TCGA-LUAD.tsv")

sal <- file.path(base, "salida")
a <- c(comillas(SCRIPT), "--metadatos", comillas(dMeta), "--inventario", comillas(dI), "--metricas", comillas(dM), "--expresion", comillas(dE),
       "--variables", comillas(dV), "--diseno", comillas(dD), "--salida", comillas(sal), "--proyectos", P)
out <- suppressWarnings(system2(RSCRIPT, a, stdout = TRUE, stderr = TRUE)); est <- attr(out, "status")
cat("Corrida: cohorte inventada\n")
comprobar("termina sin error", is.null(est) || est == 0, paste(out, collapse = "\n"))
if (is.null(est) || est == 0) {
  leer <- function(n) fread(file.path(sal, "tablas", n), na.strings = c("", "NA"))
  C <- leer("4c_saldrian_por_umbral.tsv")[umbral == 3.5 & archivos == "todos"]
  comprobar("4c (3,5): salen 2 por extremo, 1 por hebra, 3 en la unión; 4 pares, 2 perdidos",
            C$salen_extremo_destino == 2 && C$salen_otra_hebra == 1 && C$salen_union == 3 && C$pares_totales == 4 && C$pares_perdidos == 2,
            capture.output(print(C)))
  B <- leer("4b_peso_metricas.tsv")[umbral == 3.5 & condicion == "tumor" & metrica == "pct_sin_gen"]
  comprobar("4b (tumores, pct_sin_gen, 3,5): 2/0/0/8, Fisher p = 1/45 y q = 2/45 (2 métricas); sin la fracción de hebra",
            B$ext_ati == 2 && B$ext_no_ati == 0 && B$no_ext_ati == 0 && B$no_ext_no_ati == 8 && abs(B$p_valor - 1/45) < 1e-9 &&
              abs(B$q - 2/45) < 1e-9 &&
              !"frac_hebra2" %in% leer("4b_peso_metricas.tsv")$metrica, capture.output(print(B)))
  A4 <- leer("4a_archivos_extremos.tsv")[umbral == 3.5]
  comprobar("4a (3,5): T1a extremo en 1 métrica y atípico; T2 extremo solo en composición",
            A4[archivo == "T1a"]$n_metricas == 1 && isTRUE(A4[archivo == "T1a"]$atipico) && A4[archivo == "T2"]$n_destino == 0)
  D4 <- leer("4d_resumen.tsv")[umbral == 5 & condicion == "tumor"]; K4 <- leer("4d_captura.tsv")[umbral_extremo == 5 & umbral_atipico == 5 & condicion == "tumor"]
  comprobar("4d (regla b, 5): salen T1a y T3 (pct_sin_gen con peso), 1 par perdido (P3); atrapa los 2 atípicos; normales 0",
            D4$salen == 2 && D4$pares_perdidos_cohorte == 1 && K4$salen_atipicos == 2 && K4$atipicos == 2 &&
              leer("4d_resumen.tsv")[umbral == 5 & condicion == "normal"]$salen == 0 &&
              setequal(leer("4d_por_archivo.tsv")$archivo, c("T1a", "T3", "N5")), capture.output(print(D4)))
  H4 <- leer("4d_resumen.tsv")[umbral == 5 & condicion == "normal"]
  comprobar("4d (hebra, 5): N5 sale solo por la hebra (1 no por la regla b); unión: 1 normal y 2 pares perdidos (P3 y P5)",
            H4$salen_otra_hebra == 1 && H4$hebra_no_regla_b == 1 && H4$salen_union == 1 && H4$pares_perdidos_union == 2 &&
              D4$hebra_no_regla_b == 0 && D4$salen_union == 2, capture.output(print(H4)))
  R8 <- leer("8b_archivos_repetidos.tsv"); C8 <- leer("8b_campos_elegidos.tsv")
  comprobar("8b: 2 archivos de P1; preservation_method elegido (T1a FFPE); el identificador no",
            nrow(R8) == 2 && nrow(C8) == 1 && R8[archivo == "T1a"][["campo:cases.0.samples.0.preservation_method"]] == "FFPE",
            capture.output(print(C8)))
  Q8 <- leer("8b_quedan_por_paciente.tsv")
  comprobar("8b: T1a sale por exclusión técnica (regla b, 5) y T1b no; a P1 le queda 1 tumor, sin d",
            isTRUE(R8[archivo == "T1a"]$sale_por_exclusion_tecnica) && !isTRUE(R8[archivo == "T1b"]$sale_por_exclusion_tecnica) &&
              nrow(Q8) == 1 && Q8$archivos == 2 && Q8$quedan == 1 && !isTRUE(Q8$se_aplica_d), capture.output(print(Q8)))
  E9 <- leer("9d_resumen.tsv"); A9 <- leer("9d_por_archivo.tsv")
  comprobar("9d (e): T2 sale por neoadyuvancia (no por c); T4 y T5 en sensibilidad; pares perdidos 2 con c (P3, P5) y 3 con c + e (P2)",
            E9$anotados == 4 && E9$salen_por_anotacion == 1 && E9$salen_por_anotacion_y_no_por_c == 1 && E9$en_sensibilidad == 2 &&
              E9$pares_perdidos_c == 2 && E9$pares_perdidos_c_y_e == 3 && isTRUE(A9[archivo == "T2"]$sale_por_anotacion) &&
              setequal(A9[en_sensibilidad == TRUE]$archivo, c("T4", "T5")), capture.output(print(E9)))
  CA <- leer("conjunto_analisis_resumen.tsv")
  comprobar("conjunto de análisis: 4 pares; c pierde 2 (P3, P5), e 1 más (P2), sexo 0 (la sospecha de P1 es con T1a, que ya salió); ingresa 1 (P1); 3 muestras a sin par (N3, T5, N2)",
            CA$pares_totales == 4 && CA$perdidos_exclusion_tecnica == 2 && CA$perdidos_ademas_anotaciones == 1 &&
              CA$perdidos_ademas_sexo == 0 && CA$pares_que_ingresan == 1 && CA$muestras_a_sin_par == 3, capture.output(print(CA)))
  LPa <- leer("conjunto_analisis_pares.tsv"); LSa <- leer("conjunto_analisis_sin_par.tsv")
  comprobar("listas: 1 par (P1: T1b con N1, sin sensibilidad ni sexo dudoso); sin par = N3, T5, N2 (par perdido) y T4, T6-T9 (nunca tuvo par)",
            nrow(LPa) == 1 && LPa$paciente == "P1" && LPa$archivo_tumor == "T1b" && LPa$archivo_normal == "N1" &&
              !isTRUE(LPa$en_sensibilidad) && !isTRUE(LPa$sexo_registrado_dudoso) &&
              setequal(LSa[origen == "par perdido"]$archivo, c("N3", "T5", "N2")) &&
              setequal(LSa[origen == "nunca tuvo par"]$archivo, c("T4", "T6", "T7", "T8", "T9")), capture.output(print(LSa)))
  N9 <- leer("9c_fisher_anotaciones.tsv")
  comprobar("9c: solo 'Prior malignancy' (3 archivos), 6 filas", nrow(N9) == 6 && all(N9$categoria == "Prior malignancy") && all(N9$anotados == 3))
  CV <- leer("covariables_por_via.tsv")
  comprobar("covariables: placa i+ii+iii con 2,5 y 3,5; hospital solo i; identificador (script 4) fuera; RIN sin vías",
            CV[familia == "G1"]$vias == "i+ii+iii" && CV[familia == "G1"]$umbrales_6 == "2.5, 3.5" && CV[familia == "G2"]$vias == "i" &&
              !"G3" %in% CV$familia && !"C1" %in% CV$familia, capture.output(print(CV)))
  T14 <- leer("14a_confusion.tsv")[version == "todos"]
  sh <- T14[variable_1 == "clin.sexo" & variable_2 == "G2"]; er <- T14[variable_1 == "clin.edad_diagnostico" & variable_2 == "C1"]
  comprobar("14 (todos): sexo contra hospital idénticas con V = 1; edad contra RIN Spearman 1; sin la familia uuid",
            nrow(sh) == 1 && sh$anidamiento == "idénticas" && abs(sh$efecto - 1) < 1e-9 && nrow(er) == 1 && abs(er$efecto - 1) < 1e-9 &&
              !any(c(T14$variable_1, T14$variable_2) == "G3"), capture.output(print(rbind(sh, er))))
  comprobar("14c: figura de la versión todos", file.exists(file.path(sal, "figuras", "14c_TCGA-LUAD_todos.png")))
  inf <- readLines(file.path(sal, "informe.txt"), encoding = "UTF-8")
  citadas <- unique(unlist(regmatches(inf, gregexpr("tablas/[A-Za-z0-9_.-]+[.]tsv", inf))))
  archivos <- file.path("tablas", list.files(file.path(sal, "tablas")))
  comprobar("cada tabla citada existe y cada archivo de tablas/ está citado", setequal(citadas, archivos),
            c("citadas sin archivo:", setdiff(citadas, archivos), "| sin citar:", setdiff(archivos, citadas)))
}
cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

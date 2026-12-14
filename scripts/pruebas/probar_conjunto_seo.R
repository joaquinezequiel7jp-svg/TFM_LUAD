# =============================================================================
# probar_conjunto_seo.R  (2026-12-10, 11:50)
# Prueba de scripts/conjunto_seo.R con tablas inventadas de los scripts 1–3, cohorte "X":
#   25 pacientes con tumor y normal (P01–P25) y un tumor sin par (P26).
#   - tumores P01–P05: extremos en pct_asignadas (todos los umbrales) y atípicos -> la métrica tiene peso -> salen.
#   - tumor P06: extremo en pct_sin_mapear pero no atípico -> esa métrica no tiene peso -> queda.
#   - normal P07: otra clase de hebra -> sale.
#   - P08: patrón "sospecha de intercambio" -> el par sale entero.  P09: "tumor y normal coinciden entre sí…" -> dudoso.
#   - con --anotaciones: tumor P11 "Neoadjuvant therapy" -> sale; normal P12 "Other" -> en sensibilidad.
#   - frac_hebra2 está en la 4base y no tiene que entrar en la 4b.
# Esperado: 17 pares (sin P01–P05, P07, P08, P11); 8 sin par (normales P01–P05, tumor P07 y normal P11 como "par perdido";
#   P26 "nunca tuvo par"); resumen 25 / 6 / 1 / 1 / 17 / 7; equivalencia IGUALES con la referencia armada a mano y DISTINTAS
#   con una alterada; sin --anotaciones, 18 pares (P11 entra); se detiene si queda un paciente con dos tumores.
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_conjunto_seo.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
SCRIPT <- file.path("scripts", "conjunto_seo.R")
if (!file.exists(SCRIPT)) stop("Ejecutar desde la carpeta TFM_LUAD")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
comillas <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
n_ok <- 0; n_falla <- 0
comprobar <- function(d, c, det = NULL) { ok <- tryCatch(isTRUE(c), error = function(e) FALSE)
  cat(if (ok) "  OK    " else "  FALLA ", d, "\n", sep = ""); if (!ok && !is.null(det)) cat("        ", paste(det, collapse = " "), "\n")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1 }
correr <- function(a) suppressWarnings(system2(RSCRIPT, c(comillas(SCRIPT), a), stdout = TRUE, stderr = TRUE))
estado <- function(s) { x <- attr(s, "status"); if (is.null(x)) 0L else x }
base <- file.path(tempdir(), "prueba_conjunto_seo"); unlink(base, recursive = TRUE)
dI <- file.path(base, "inv"); dM <- file.path(base, "met"); dE <- file.path(base, "exp"); for (d in c(dI, dM, dE)) dir.create(d, recursive = TRUE)
pac <- sprintf("P%02d", 1:25)
inv <- rbind(data.table(cohorte = "X", archivo = paste0(pac, "T"), paciente = pac, condicion = "tumor", entra = "si", pareado = "si"),
             data.table(cohorte = "X", archivo = paste0(pac, "N"), paciente = pac, condicion = "normal", entra = "si", pareado = "si"),
             data.table(cohorte = "X", archivo = "P26T", paciente = "P26", condicion = "tumor", entra = "si", pareado = "no"))
fwrite(inv, file.path(dI, "1b_inventario_por_archivo.tsv"), sep = "\t")
U <- c(2.5, 3.5, 5)
ext_fila <- function(a, cond, met, ext) { d <- data.table(cohorte = "X", archivo = a, condicion = cond, entra = "si", metrica = met, valor = 1, usa_mad_doble = FALSE)
  for (u in U) { set(d, j = paste0("extremo_", u), value = ext); set(d, j = paste0("extremo_doble_", u), value = ext) }; d }
ext <- rbindlist(c(lapply(seq_len(nrow(inv)), function(i) { a <- inv$archivo[i]; cnd <- inv$condicion[i]
  rbind(ext_fila(a, cnd, "pct_asignadas", a %in% paste0(sprintf("P%02d", 1:5), "T")),
        ext_fila(a, cnd, "pct_sin_mapear", a == "P06T"), ext_fila(a, cnd, "frac_hebra2", a == "P01N")) })))
fwrite(ext, file.path(dM, "4base_extremos_por_archivo.tsv"), sep = "\t")
fwrite(data.table(cohorte = "X", archivo = inv$archivo, clase_hebra = ifelse(inv$archivo == "P07N", "otra", "sin hebra"), coincide = inv$archivo != "P07N"),
       file.path(dM, "3b_hebra_por_archivo.tsv"), sep = "\t")
ati <- data.table(cohorte = "X", archivo = inv$archivo)
for (u in U) set(ati, j = paste0("atipico_spearman_", u), value = inv$archivo %in% c(paste0(sprintf("P%02d", 1:5), "T"), "P10N"))
fwrite(ati, file.path(dE, "4atipico_por_archivo.tsv"), sep = "\t")
fwrite(data.table(cohorte = "X", paciente = pac, archivo_tumor = paste0(pac, "T"), archivo_normal = paste0(pac, "N"),
                  patron = ifelse(pac == "P08", "sospecha de intercambio de muestras", ifelse(pac == "P09", "tumor y normal coinciden entre sí, no con el registro", "coinciden con el registro"))),
       file.path(dE, "12a_sexo_por_par.tsv"), sep = "\t")
fA <- file.path(base, "9b_anotaciones.tsv")
fwrite(data.table(cohorte = "X", archivo = c("P11T", "P12N"), categoria = c("Neoadjuvant therapy", "Other")), fA, sep = "\t")
# referencia armada a mano (lo que daría el script 5)
quedan <- setdiff(pac, sprintf("P%02d", c(1:5, 7, 8, 11)))
refP <- data.table(cohorte = "X", paciente = quedan, archivo_tumor = paste0(quedan, "T"), archivo_normal = paste0(quedan, "N"),
                   en_sensibilidad = quedan == "P12", sexo_registrado_dudoso = quedan == "P09")
refS <- data.table(cohorte = "X", paciente = c(sprintf("P%02d", 1:5), "P07", "P11", "P26"), archivo = c(paste0(sprintf("P%02d", 1:5), "N"), "P07T", "P11N", "P26T"),
                   condicion = c(rep("normal", 5), "tumor", "normal", "tumor"), origen = c(rep("par perdido", 7), "nunca tuvo par"), en_sensibilidad = FALSE)
dR <- file.path(base, "ref"); dir.create(dR); fwrite(refP, file.path(dR, "conjunto_analisis_pares.tsv"), sep = "\t"); fwrite(refS, file.path(dR, "conjunto_analisis_sin_par.tsv"), sep = "\t")
dR2 <- file.path(base, "ref2"); dir.create(dR2); fwrite(refP[-1], file.path(dR2, "conjunto_analisis_pares.tsv"), sep = "\t"); fwrite(refS, file.path(dR2, "conjunto_analisis_sin_par.tsv"), sep = "\t")
comunes <- c("--proyectos", "X", "--inventario", comillas(dI), "--metricas", comillas(dM), "--expresion", comillas(dE))
lee <- function(d, n) tryCatch(fread(file.path(d, "tablas", n)), error = function(e) data.table())

cat("conjunto_seo.R\n")
d1 <- file.path(base, "s1"); s1 <- correr(c(comunes, "--anotaciones", comillas(fA), "--comparar", comillas(dR), "--salida", comillas(d1)))
comprobar("termina sin error (con --anotaciones y --comparar)", estado(s1) == 0, tail(s1, 5))
lp <- lee(d1, "conjunto_analisis_pares.tsv"); ls <- lee(d1, "conjunto_analisis_sin_par.tsv"); ca <- lee(d1, "CA_resumen.tsv")
comprobar("17 pares (sin P01–P05, P07, P08, P11); dudoso solo P09; en sensibilidad solo P12",
          setequal(lp$paciente, quedan) && identical(lp[sexo_registrado_dudoso == TRUE, paciente], "P09") && identical(lp[en_sensibilidad == TRUE, paciente], "P12"),
          capture.output(print(lp)))
comprobar("8 sin par: normales P01–P05, tumor P07, normal P11 ('par perdido') y P26 ('nunca tuvo par'); P08 no está",
          nrow(ls) == 8 && setequal(ls$archivo, refS$archivo) && ls[archivo == "P26T", origen] == "nunca tuvo par" && !("P08" %in% ls$paciente), capture.output(print(ls)))
comprobar("CA_resumen: 25 pares, 6 por c, 1 más por anotaciones, 1 más por sexo, 17 ingresan, 7 a sin par",
          nrow(ca) == 1 && identical(as.integer(unlist(ca[, -1])), c(25L, 6L, 1L, 1L, 17L, 7L)), capture.output(print(ca)))
b4 <- lee(d1, "4b_peso_metricas.tsv")
comprobar("4b: pct_asignadas de los tumores con peso (q < 0,05, umbral 5); pct_sin_mapear sin peso; frac_hebra2 no entra",
          b4[umbral == 5 & condicion == "tumor" & metrica == "pct_asignadas", q] < 0.05 && b4[umbral == 5 & condicion == "tumor" & metrica == "pct_sin_mapear", q] >= 0.05 &&
            !("frac_hebra2" %in% b4$metrica), capture.output(print(b4[umbral == 5])))
eq <- lee(d1, "equivalencia.tsv"); d2 <- file.path(base, "s2")
s2 <- correr(c(comunes, "--anotaciones", comillas(fA), "--comparar", comillas(dR2), "--salida", comillas(d2))); eq2 <- lee(d2, "equivalencia.tsv")
comprobar("equivalencia: IGUALES con la referencia a mano; DISTINTAS (1 par solo en este script) con la referencia alterada",
          nrow(eq) == 2 && all(eq$resultado == "IGUALES") && eq2[lista == "conjunto_analisis_pares", resultado == "DISTINTAS" && solo_en_este == 1], capture.output(print(rbind(eq, eq2))))
d3 <- file.path(base, "s3"); s3 <- correr(c(comunes, "--salida", comillas(d3))); lp3 <- lee(d3, "conjunto_analisis_pares.tsv")
comprobar("sin --anotaciones (como Seo): 18 pares, P11 entra y nadie en sensibilidad", estado(s3) == 0 && nrow(lp3) == 18 && "P11" %in% lp3$paciente && !any(lp3$en_sensibilidad),
          capture.output(print(lp3)))
dI4 <- file.path(base, "inv4"); dir.create(dI4)
fwrite(rbind(inv, data.table(cohorte = "X", archivo = "P13T_b", paciente = "P13", condicion = "tumor", entra = "si", pareado = "si")), file.path(dI4, "1b_inventario_por_archivo.tsv"), sep = "\t")
s4 <- correr(c("--proyectos", "X", "--inventario", comillas(dI4), "--metricas", comillas(dM), "--expresion", comillas(dE), "--salida", comillas(file.path(base, "s4"))))
comprobar("se detiene si a un paciente le quedan dos tumores (decisión d)", estado(s4) != 0 && any(grepl("decisión d", s4)), tail(s4, 3))
cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

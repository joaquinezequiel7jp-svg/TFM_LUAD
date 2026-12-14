# =============================================================================
# conjunto_seo.R  (2026-12-10, 11:50; decisión del usuario "b" de las 11:46)
# Conjunto de análisis de una cohorte SIN las tablas del script 4 (pensado para Seo; alcance de la exploración de
# Seo decidido el 07/12, 19:22). Aplica las MISMAS reglas que explorar_informe.R (script 5), copiadas de ahí:
#   4b  peso de cada métrica: Fisher 2x2 de una cola (extremo en la métrica contra atípico en la expresión), por
#       cohorte x condición x umbral x métrica (métricas de la 4base sin la fracción de hebra); q: BH por cohorte x condición.
#   c   regla del archivo extremo (opción b, 02/12): sale el archivo extremo (V1: MAD doble si es asimétrica) en una métrica
#       de destino con peso (q < 0,05) en su cohorte y condición, con el umbral elegido (5, 02/12 21:15); más la regla
#       de la hebra (sale el archivo de otra clase de hebra que la mayoritaria; 02/12 21:36).
#   e   (solo si se da --anotaciones) salen los archivos con anotación "Neoadjuvant therapy" o "Item may not meet study
#       protocol"; los demás anotados quedan y se marcan para el análisis de sensibilidad. Seo no tiene anotaciones.
#   sexo se saca el par con patrón "sospecha de intercambio" (12a del script 3) entre los que quedan; "tumor y normal
#       coinciden entre sí…" marca sexo_registrado_dudoso.
#   Listas con el formato del script 5: conjunto_analisis_pares.tsv y conjunto_analisis_sin_par.tsv; se detiene si a un
#       paciente le queda más de un archivo en una condición (decisión d, no implementada).
# No calcula 4a/4c/4d completas, 8b, 9b–9c, covariables por vía ni la pregunta 14 (necesitan el script 4 o el GDC).
# Control de equivalencia (--comparar <tablas del script 5>): compara las dos listas con las del script 5 para las mismas
#   cohortes (aplicado a TCGA y CPTAC con --anotaciones tiene que dar IGUALES); el informe dice IGUALES o DISTINTAS.
# Entradas (tablas de los scripts 1–3): --inventario (1b_inventario_por_archivo.tsv), --metricas (4base_extremos_por_archivo.tsv,
#   3b_hebra_por_archivo.tsv), --expresion (4atipico_por_archivo.tsv, 12a_sexo_por_par.tsv); --proyectos <cohortes>.
# Salidas (--salida): tablas/4b_peso_metricas.tsv, tablas/c_por_archivo.tsv (cada archivo: extremo con peso, otra hebra,
#   anotación, si sale), tablas/CA_resumen.tsv, tablas/conjunto_analisis_pares.tsv, tablas/conjunto_analisis_sin_par.tsv,
#   tablas/equivalencia.tsv (si --comparar), conjunto.txt, sessionInfo_conjunto_seo.txt.
# Uso (desde TFM_LUAD), Seo:
#   Rscript scripts/conjunto_seo.R --proyectos Seo --inventario <tablas del script 1 con Seo> \
#     --metricas <tablas del script 2 con Seo> --expresion <tablas del script 3 con Seo> --salida resultados/exploracion/conjunto_seo
# Control de equivalencia (TCGA y CPTAC):
#   Rscript scripts/conjunto_seo.R --proyectos TCGA-LUAD CPTAC-3 --inventario resultados/exploracion/inventario/tablas \
#     --metricas resultados/exploracion/metricas/tablas --expresion resultados/exploracion/expresion/tablas \
#     --anotaciones resultados/exploracion/inventario/tablas/9b_anotaciones.tsv \
#     --comparar resultados/exploracion/informe/tablas --salida resultados/exploracion/conjunto_equivalencia
# Prueba: scripts/pruebas/probar_conjunto_seo.R
# =============================================================================
source(file.path("scripts", "funciones_comunes.R"))
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, defecto = NULL, multiple = FALSE) {
  i <- which(args == paste0("--", nombre)); if (!length(i)) return(defecto)
  fin <- i + 1; while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]; if (multiple) v else v[1]
}
opc <- list(inventario = leer_opcion("inventario"), metricas = leer_opcion("metricas"), expresion = leer_opcion("expresion"),
            salida = leer_opcion("salida"), proyectos = leer_opcion("proyectos", multiple = TRUE),
            anotaciones = leer_opcion("anotaciones"), comparar = leer_opcion("comparar"))
for (o in c("inventario", "metricas", "expresion", "salida", "proyectos")) if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
preparar_salida(opc$salida, figuras = FALSE)
METRICAS_DESTINO <- c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas")
UMBRAL_ELEGIDO <- 5
CATS_EXCLUYE_E <- c("Neoadjuvant therapy", "Item may not meet study protocol")
a_logico <- function(x) { x <- toupper(trimws(as.character(x))); ifelse(x %in% c("TRUE", "T"), TRUE, ifelse(x %in% c("FALSE", "F"), FALSE, NA)) }
ruta <- function(dir, nombre) file.path(dir, nombre)

# ---- lectura (como el script 5)
INV <- leer_tabla_validada(ruta(opc$inventario, "1b_inventario_por_archivo.tsv"), c("cohorte", "archivo", "paciente", "condicion", "entra", "pareado"))
INV <- INV[entra == "si" & cohorte %in% opc$proyectos]
falta <- setdiff(opc$proyectos, INV$cohorte)
if (length(falta)) stop("Sin archivos que entran en el inventario para: ", paste(falta, collapse = ", "), call. = FALSE)
col_ext <- c(paste0("extremo_", UMBRALES_EXTREMO), paste0("extremo_doble_", UMBRALES_EXTREMO))
EXT <- leer_tabla_validada(ruta(opc$metricas, "4base_extremos_por_archivo.tsv"), c("cohorte", "archivo", "condicion", "entra", "metrica", "valor", "usa_mad_doble", col_ext))
for (cn in c("usa_mad_doble", col_ext)) set(EXT, j = cn, value = a_logico(EXT[[cn]]))
EXT <- EXT[entra == "si" & cohorte %in% opc$proyectos & metrica != "frac_hebra2"]
for (u in UMBRALES_EXTREMO) set(EXT, j = paste0("ext_", u), value = ifelse(EXT$usa_mad_doble %in% TRUE, EXT[[paste0("extremo_doble_", u)]], EXT[[paste0("extremo_", u)]]) %in% TRUE)
HEB <- leer_tabla_validada(ruta(opc$metricas, "3b_hebra_por_archivo.tsv"), c("cohorte", "archivo", "clase_hebra", "coincide"))
HEB[, coincide := a_logico(coincide)]
col_at <- paste0("atipico_spearman_", UMBRALES_EXTREMO)
ATI <- leer_tabla_validada(ruta(opc$expresion, "4atipico_por_archivo.tsv"), c("cohorte", "archivo", col_at))
for (cn in col_at) set(ATI, j = cn, value = a_logico(ATI[[cn]]))
S12 <- leer_tabla_validada(ruta(opc$expresion, "12a_sexo_por_par.tsv"), c("cohorte", "paciente", "archivo_tumor", "archivo_normal", "patron"))
ANO <- if (!is.null(opc$anotaciones)) leer_tabla_validada(opc$anotaciones, c("cohorte", "archivo", "categoria"))[cohorte %in% opc$proyectos] else
  data.table(cohorte = character(0), archivo = character(0), categoria = character(0))

por_archivo <- INV[, .(cohorte, archivo, paciente, condicion, pareado)]
for (u in UMBRALES_EXTREMO) set(por_archivo, j = paste0("atipico_", u),
  value = ATI[[paste0("atipico_spearman_", u)]][match(paste(por_archivo$cohorte, por_archivo$archivo), paste(ATI$cohorte, ATI$archivo))])
por_archivo[HEB, on = .(cohorte, archivo), otra_hebra := !(i.coincide %in% TRUE)]

# ---- 4b (como el script 5)
R4b <- list()
for (u in UMBRALES_EXTREMO) {
  ce <- paste0("ext_", u); ca <- paste0("atipico_", u)
  x <- merge(EXT[, c("cohorte", "archivo", "condicion", "metrica", ce), with = FALSE], por_archivo[, c("cohorte", "archivo", ca), with = FALSE], by = c("cohorte", "archivo"))
  setnames(x, c(ce, ca), c("ext", "ati"))
  b <- x[!is.na(ati), {
    f <- fisher_2x2(sum(ext & ati), sum(ext & !ati), sum(!ext & ati), sum(!ext & !ati), "mayor")
    .(ext_ati = sum(ext & ati), ext_no_ati = sum(ext & !ati), no_ext_ati = sum(!ext & ati), no_ext_no_ati = sum(!ext & !ati),
      razon_odds = f$razon_odds, p_valor = f$p)
  }, by = .(cohorte, condicion, metrica)]
  b[, q := ajustar_bh(p_valor), by = .(cohorte, condicion)]; R4b[[length(R4b) + 1]] <- cbind(data.table(umbral = u), b)
}
T4b <- rbindlist(R4b); setorder(T4b, umbral, cohorte, condicion, q)

# ---- c (regla b con 5 MAD + hebra), como 4d y 9d del script 5
PESO <- T4b[!is.na(q) & q < 0.05 & metrica %in% METRICAS_DESTINO & umbral == UMBRAL_ELEGIDO, .(cohorte, condicion, metrica)]
e <- EXT[get(paste0("ext_", UMBRAL_ELEGIDO)) == TRUE & metrica %in% METRICAS_DESTINO, .(cohorte, archivo, condicion, metrica)]
e <- merge(e, PESO, by = c("cohorte", "condicion", "metrica"))
P <- copy(por_archivo)
P[, extremo_con_peso := paste(cohorte, archivo) %in% paste(e$cohorte, e$archivo)]
P[, metricas_con_peso := vapply(paste(cohorte, archivo), function(k) paste(e[paste(cohorte, archivo) == k, metrica], collapse = "; "), "")]
P[, sale_por_exclusion_tecnica := extremo_con_peso | otra_hebra %in% TRUE]
cat9 <- unique(ANO[, .(cohorte, archivo, categoria)])[, .(categorias = paste(sort(categoria), collapse = " ; "),
          excluye = any(categoria %in% CATS_EXCLUYE_E)), by = .(cohorte, archivo)]
P[, `:=`(categorias = NA_character_, sale_por_anotacion = NA)]   # sin anotaciones (Seo) las columnas existen igual
P[cat9, on = .(cohorte, archivo), `:=`(categorias = i.categorias, sale_por_anotacion = i.excluye)]
P[, anotado := !is.na(categorias)][, sale_por_anotacion := sale_por_anotacion %in% TRUE]
P[, en_sensibilidad := anotado & !sale_por_anotacion & !sale_por_exclusion_tecnica]

# ---- CA y listas (como el script 5)
par_de9 <- function(d) d[, .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente][t & n]$paciente
TCA <- list(); LP <- list(); LS <- list()
for (coh in opc$proyectos) {
  pa <- P[cohorte == coh]; p0 <- par_de9(pa)
  sale_ce <- pa$sale_por_exclusion_tecnica | pa$sale_por_anotacion
  p_c <- par_de9(pa[!(sale_por_exclusion_tecnica)]); p_ce <- par_de9(pa[!sale_ce])
  qa <- pa[!sale_ce]
  rep_d <- qa[, .N, by = .(paciente, condicion)][N > 1]
  if (nrow(rep_d)) stop(sprintf("%s: %d paciente(s) con más de un archivo en una condición después de c y e (se aplica la decisión d, no implementada): %s",
                                coh, uniqueN(rep_d$paciente), paste(head(unique(rep_d$paciente), 5), collapse = ", ")), call. = FALSE)
  s <- S12[cohorte == coh & archivo_tumor %in% qa$archivo & archivo_normal %in% qa$archivo]
  p_sexo <- unique(s[grepl("^sospecha de intercambio", patron)]$paciente)
  p_fin <- setdiff(par_de9(qa), p_sexo)
  dud <- unique(s[grepl("^tumor y normal coinciden entre sí", patron)]$paciente)
  sin_par <- pa[!sale_ce & paciente %in% setdiff(p0, p_fin) & !(paciente %in% p_sexo)]
  TCA[[coh]] <- data.table(cohorte = coh, pares_totales = length(p0), perdidos_exclusion_tecnica = length(setdiff(p0, p_c)),
                           perdidos_ademas_anotaciones = length(setdiff(p_c, p_ce)), perdidos_ademas_sexo = length(intersect(p_ce, p_sexo)),
                           pares_que_ingresan = length(p_fin), muestras_a_sin_par = nrow(sin_par))
  tt <- qa[paciente %in% p_fin & condicion == "tumor"]; nn <- qa[paciente %in% p_fin & condicion == "normal"]
  lp <- merge(tt[, .(paciente, archivo_tumor = archivo, sens_t = en_sensibilidad)], nn[, .(paciente, archivo_normal = archivo, sens_n = en_sensibilidad)], by = "paciente")
  lp[, `:=`(cohorte = coh, en_sensibilidad = sens_t | sens_n, sexo_registrado_dudoso = paciente %in% dud)]
  LP[[coh]] <- lp[, .(cohorte, paciente, archivo_tumor, archivo_normal, en_sensibilidad, sexo_registrado_dudoso)]
  ls <- qa[!(paciente %in% p_fin) & !(paciente %in% p_sexo)]
  ls[, origen := ifelse(paciente %in% p0, "par perdido", "nunca tuvo par")]
  LS[[coh]] <- ls[, .(cohorte, paciente, archivo, condicion, origen, en_sensibilidad)]
}
TCA <- rbindlist(TCA); TLP <- rbindlist(LP); TLS <- rbindlist(LS)
setorder(TLP, cohorte, paciente); setorder(TLS, cohorte, origen, paciente, archivo)
TC <- P[, .(cohorte, archivo, paciente, condicion, pareado, extremo_con_peso, metricas_con_peso, otra_hebra = otra_hebra %in% TRUE,
            sale_por_exclusion_tecnica, categorias, sale_por_anotacion, en_sensibilidad)]

# ---- control de equivalencia con el script 5
EQ <- NULL
if (!is.null(opc$comparar)) {
  norm <- function(t) { t <- as.data.table(t); for (cn in names(t)) set(t, j = cn, value = as.character(t[[cn]]))
    setorderv(t, names(t)); t }
  rp <- leer_tabla_validada(ruta(opc$comparar, "conjunto_analisis_pares.tsv"), names(TLP))[cohorte %in% opc$proyectos, names(TLP), with = FALSE]
  rs <- leer_tabla_validada(ruta(opc$comparar, "conjunto_analisis_sin_par.tsv"), names(TLS))[cohorte %in% opc$proyectos, names(TLS), with = FALSE]
  rp[, en_sensibilidad := a_logico(en_sensibilidad)][, sexo_registrado_dudoso := a_logico(sexo_registrado_dudoso)]; rs[, en_sensibilidad := a_logico(en_sensibilidad)]
  dif <- function(a, b) nrow(fsetdiff(norm(a), norm(b)))
  EQ <- data.table(lista = c("conjunto_analisis_pares", "conjunto_analisis_sin_par"), filas_este_script = c(nrow(TLP), nrow(TLS)),
                   filas_script_5 = c(nrow(rp), nrow(rs)), solo_en_este = c(dif(TLP, rp), dif(TLS, rs)), solo_en_script_5 = c(dif(rp, TLP), dif(rs, TLS)))
  EQ[, resultado := fifelse(solo_en_este == 0 & solo_en_script_5 == 0, "IGUALES", "DISTINTAS")]
}

# ---- salidas
guardar_tabla(T4b, opc$salida, "4b_peso_metricas.tsv"); guardar_tabla(TC, opc$salida, "c_por_archivo.tsv")
guardar_tabla(TCA, opc$salida, "CA_resumen.tsv"); guardar_tabla(TLP, opc$salida, "conjunto_analisis_pares.tsv")
guardar_tabla(TLS, opc$salida, "conjunto_analisis_sin_par.tsv"); if (!is.null(EQ)) guardar_tabla(EQ, opc$salida, "equivalencia.tsv")
writeLines(c(sprintf("Conjunto de análisis sin el script 4 (%s), %s", paste(opc$proyectos, collapse = ", "), format(Sys.time(), "%Y-%m-%d %H:%M")),
             sprintf("Reglas del script 5: c (archivo extremo con %s MAD en una métrica de destino con peso, q < 0,05; hebra), %s, sexo.", UMBRAL_ELEGIDO,
                     if (is.null(opc$anotaciones)) "e no se aplica (sin --anotaciones)" else "e (anotaciones)"), "",
             "4b. Métricas con peso (q < 0,05) con el umbral elegido [tablas/4b_peso_metricas.tsv]:",
             tabla_txt(T4b[umbral == UMBRAL_ELEGIDO & !is.na(q) & q < 0.05]), "",
             "Archivos que salen por c o por e [tablas/c_por_archivo.tsv]:", tabla_txt(TC[sale_por_exclusion_tecnica | sale_por_anotacion]), "",
             "Conjunto de análisis por cohorte [tablas/CA_resumen.tsv]:", tabla_txt(TCA), "",
             sprintf("Listas: %d pares [tablas/conjunto_analisis_pares.tsv]; %d muestras sin par [tablas/conjunto_analisis_sin_par.tsv]", nrow(TLP), nrow(TLS)),
             if (!is.null(EQ)) c("", "Control de equivalencia con el script 5 [tablas/equivalencia.tsv]:", tabla_txt(EQ))),
           file.path(opc$salida, "conjunto.txt"))
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_conjunto_seo.txt"))
cat("Listo. Informe en", file.path(opc$salida, "conjunto.txt"), "\n")

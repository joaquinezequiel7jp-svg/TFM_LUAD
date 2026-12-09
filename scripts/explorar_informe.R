# =============================================================================
# explorar_informe.R  (exploración v0.2, script 5)
# Reúne las salidas de los scripts 1–4 y calcula lo que necesita de varios a la vez
# (documentacion/diseno_analisis.md §1: tabla única de las 13 preguntas; plan de scripts de la
# v0.2; V2 punto 3 (pregunta 14); comparación punto por punto del 02/12, puntos 1–8, aprobados).
#
# 4a  archivos extremos (versión V1: MAD doble si la métrica es asimétrica) con cada umbral, en
#     cuántas y cuáles métricas, si tiene par y si es atípico en la expresión con el MISMO umbral (punto 1).
# 4b  peso de cada métrica: Fisher 2x2 (extremo en la métrica contra atípico), de una cola (los
#     extremos son más atípicos), por cohorte x condición x umbral x métrica (las métricas de la
#     4base, sin la fracción de hebra); q: BH por cohorte x condición x umbral (punto 2).
# 4c  cuántos saldrían con cada umbral: extremos en alguna métrica de destino; otra clase de hebra
#     (3b); la unión; en total, por condición y entre los pareados; pares que se pierden (punto 3).
# 4d  regla del archivo extremo decidida el 02/12 (opción b): sale el archivo extremo (V1) en una
#     métrica de destino con peso en su cohorte y condición (4b, q < 0,05), con el mismo umbral.
#     4d_por_archivo: si sale con cada umbral, con placa (si hay), par y atípico; 4d_resumen: por
#     cohorte, condición y umbral, cuántos salen, cuántos agrega frente al umbral siguiente (más
#     alto), cuántos de esos son atípicos y pares perdidos; 4d_captura: umbral del extremo x
#     umbral del atípico: salen, de ellos atípicos, atípicos del grupo y atrapados. Justifica el
#     umbral elegido (5 MAD, 02/12, 21:15). Regla de la hebra confirmada el 02/12 (21:36): en
#     4d_resumen, salen por otra hebra, cuántos de esos no salen por la regla b, la unión y los
#     pares perdidos con la unión; 4d_por_archivo incluye también los de otra hebra.
# 8b  archivos de los pacientes con varios de la misma condición: alícuota, placa, hebra, métricas,
#     extremo y atípico, y los valores de los campos que difieren en TODOS los pacientes repetidos
#     de la cohorte (8c_campos_resumen: pacientes = total, no identificador; punto 4; 18/11).
#     Columna sale_por_exclusion_tecnica y 8b_quedan_por_paciente (02/12, 22:07): archivos que
#     salen por la exclusión técnica (decisión c: regla del archivo extremo con 5 MAD o regla de la
#     hebra) y cuántos le quedan a cada paciente; si le queda más de uno, se aplica la decisión d.
# 9d  decisión e (02/12, 22:15, opción iv): salen los archivos con anotación de las categorías de
#     CATS_EXCLUYE_E (el tejido medido no representa un primario de pulmón sin tratar); los demás
#     anotados quedan, vigilados, y se marcan para el análisis de sensibilidad de la selección.
#     9d_por_archivo (anotados) y 9d_resumen (por cohorte; pares perdidos con c y con c + e).
# CA  conjunto de análisis (aprobado el 03/12, escrito el 07/12): por cohorte, pares totales, pares
#     perdidos por la exclusión técnica (c), además por anotaciones (e) y además por sexo (sospecha de
#     intercambio en 12a del script 3, entre las combinaciones tumor-normal que quedan), pares que
#     ingresan y muestras que pasan al grupo "sin par" (decisión f).
#     Listas (07/12): conjunto_analisis_pares.tsv (un tumor y un normal por paciente, con marcas de
#     sensibilidad y de sexo registrado dudoso) y conjunto_analisis_sin_par.tsv (nunca tuvo par o
#     perdió el par). Si a un paciente le queda más de un archivo en una condición, el script se detiene
#     (la decisión d no se aplica hoy a nadie; su criterio 1 necesita los grupos de 6 y 7).
# 9b  anotaciones del GDC con extremo y atípico por umbral. 9c: Fisher descriptivo de dos colas
#     (anotados contra extremos o atípicos), categorías con >= 3 archivos; BH por cohorte.
# Covariables por vía (solo familias técnicas): (i) 6b con cualquier umbral (punto 5) o 7b;
#     (ii) 13a_via_ii; (iii) 10b alineadas. Los identificadores ya salen en el script 4 (E12, también
#     dentro de cada condición; 02/12, opción d, que reemplaza la regla por nombre del punto 8).
# 14  confusión variable contra variable: 4 clínicas contra todas las técnicas; técnica contra
#     técnica solo entre las covariables (punto 7). Versiones todos (sin estratificar, sin las
#     anidadas; punto 6), tumores y normales. Grupos x grupos: V de Cramér con permutación
#     adaptativa y marca de anidamiento; grupos x numérica: eta2_H; numérica x numérica: Spearman.
#     q: BH por cohorte x versión (V8). 14a tabla, 14b informe, 14c figura matriz.
#
# Uso (desde TFM_LUAD):
#   Rscript scripts/explorar_informe.R --metadatos resultados/metadatos_gdc \
#     --inventario resultados/exploracion/inventario/tablas --metricas resultados/exploracion/metricas/tablas \
#     --expresion resultados/exploracion/expresion/tablas --variables resultados/exploracion/variables/tablas \
#     --diseno ../datos_gdc --salida resultados/exploracion/informe
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto).
# Prueba: scripts/pruebas/probar_explorar_informe.R
# =============================================================================

source(file.path("scripts", "funciones_comunes.R"))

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
opc <- list(metadatos = leer_opcion("metadatos"), inventario = leer_opcion("inventario"), metricas = leer_opcion("metricas"),
            expresion = leer_opcion("expresion"), variables = leer_opcion("variables"), diseno = leer_opcion("diseno"),
            salida = leer_opcion("salida"), proyectos = leer_opcion("proyectos", c("TCGA-LUAD", "CPTAC-3"), multiple = TRUE))
for (o in setdiff(names(opc), "proyectos")) if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)
preparar_salida(opc$salida)

METRICAS_DESTINO <- c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas")
CLINICAS_DISENO <- c("sexo", "edad_diagnostico", "tabaquismo", "estadio")
a_logico <- function(x) { x <- toupper(trimws(as.character(x))); ifelse(x %in% c("TRUE", "T"), TRUE, ifelse(x %in% c("FALSE", "F"), FALSE, NA)) }
reagrupar <- function(x) {   # grupos < MIN_GRUPO -> "(otros)"; "(otros)" < MIN_GRUPO -> NA
  n <- table(x[!is.na(x)]); chicos <- names(n)[n < MIN_GRUPO]
  x[x %in% chicos] <- "(otros)"
  if (sum(x %in% "(otros)") < MIN_GRUPO) x[x %in% "(otros)"] <- NA
  x
}
agrupar <- function(x) { x <- as.character(x); x[is.na(x) | trimws(x) == ""] <- "(sin dato)"; reagrupar(x) }
ruta <- function(dir, nombre) file.path(dir, nombre)

# ----------------------------------------------------------------- lectura ----
cat(format(Sys.time(), "%H:%M:%S"), "leyendo las entradas\n")
INV <- leer_tabla_validada(ruta(opc$inventario, "1b_inventario_por_archivo.tsv"), c("cohorte", "archivo", "paciente", "condicion", "entra", "pareado"))
INV <- INV[entra == "si" & cohorte %in% opc$proyectos]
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
F5c <- leer_tabla_validada(ruta(opc$variables, "5c_familias.tsv"), c("cohorte", "familia", "tipo", "representante", "rol", "motivo_exclusion", "nivel", "campos"))
AF <- leer_tabla_validada(ruta(opc$variables, "14base_archivo_por_familia.tsv"), c("cohorte", "archivo", "condicion", "familia", "representante", "tipo", "valor"))
T6b <- leer_tabla_validada(ruta(opc$variables, "6b_grupos_senalados.tsv"), c("cohorte", "bloque", "familia", "grupo", "metrica", "umbral", "version"))
T7b <- leer_tabla_validada(ruta(opc$variables, "7b_familias_senaladas.tsv"), c("cohorte", "bloque", "familia", "metrica"))
V13 <- leer_tabla_validada(ruta(opc$variables, "13a_via_ii.tsv"), c("cohorte", "pca", "bloque", "familia", "clase", "ponderado", "categoria"))
B10 <- leer_tabla_validada(ruta(opc$variables, "10b_familias.tsv"), c("cohorte", "familia", "alineada"))
B10[, alineada := a_logico(alineada)]

# por archivo y umbral: extremo en alguna métrica de destino, atípico
por_archivo <- INV[, .(cohorte, archivo, paciente, condicion, pareado)]
for (u in UMBRALES_EXTREMO) {
  e <- EXT[metrica %in% METRICAS_DESTINO, .(v = any(get(paste0("ext_", u)))), by = .(cohorte, archivo)]
  por_archivo[e, on = .(cohorte, archivo), (paste0("extremo_destino_", u)) := i.v]
  set(por_archivo, j = paste0("extremo_destino_", u), value = por_archivo[[paste0("extremo_destino_", u)]] %in% TRUE)
  set(por_archivo, j = paste0("atipico_", u),
      value = ATI[[paste0("atipico_spearman_", u)]][match(paste(por_archivo$cohorte, por_archivo$archivo), paste(ATI$cohorte, ATI$archivo))])
}
por_archivo[HEB, on = .(cohorte, archivo), otra_hebra := !(i.coincide %in% TRUE)]

# ------------------------------------------------------------- 4a, 4b, 4c ----
cat(format(Sys.time(), "%H:%M:%S"), "pregunta 4\n")
R4a <- list(); R4b <- list(); R4c <- list()
for (u in UMBRALES_EXTREMO) {
  ce <- paste0("ext_", u); ca <- paste0("atipico_", u)
  e <- EXT[get(ce) == TRUE, .(n_metricas = .N, n_destino = sum(metrica %in% METRICAS_DESTINO),
                               metricas = paste(sprintf("%s=%s", metrica, signif(valor, 4)), collapse = "; ")), by = .(cohorte, archivo)]
  a <- merge(e, por_archivo[, c("cohorte", "archivo", "paciente", "condicion", "pareado", ca), with = FALSE], by = c("cohorte", "archivo"))
  setnames(a, ca, "atipico"); R4a[[length(R4a) + 1]] <- cbind(data.table(umbral = u), a)
  x <- merge(EXT[, c("cohorte", "archivo", "condicion", "metrica", ce), with = FALSE], por_archivo[, c("cohorte", "archivo", ca), with = FALSE], by = c("cohorte", "archivo"))
  setnames(x, c(ce, ca), c("ext", "ati"))
  b <- x[!is.na(ati), {
    f <- fisher_2x2(sum(ext & ati), sum(ext & !ati), sum(!ext & ati), sum(!ext & !ati), "mayor")
    .(ext_ati = sum(ext & ati), ext_no_ati = sum(ext & !ati), no_ext_ati = sum(!ext & ati), no_ext_no_ati = sum(!ext & !ati),
      razon_odds = f$razon_odds, p_valor = f$p)
  }, by = .(cohorte, condicion, metrica)]
  b[, q := ajustar_bh(p_valor), by = .(cohorte, condicion)]; R4b[[length(R4b) + 1]] <- cbind(data.table(umbral = u), b)
  for (coh in opc$proyectos) {
    pa <- por_archivo[cohorte == coh]
    sale_e <- pa[[paste0("extremo_destino_", u)]]; sale_h <- pa$otra_hebra %in% TRUE; sale <- sale_e | sale_h
    queda <- pa[!sale]
    con_par <- pa[, .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente][t & n]$paciente
    sigue <- queda[, .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente][t & n]$paciente
    for (cnd in c("todos", "tumor", "normal", "pareados")) {
      i <- if (cnd == "todos") rep(TRUE, nrow(pa)) else if (cnd == "pareados") pa$pareado == "si" else pa$condicion == cnd
      R4c[[length(R4c) + 1]] <- data.table(umbral = u, cohorte = coh, archivos = cnd, entran = sum(i), salen_extremo_destino = sum(sale_e & i),
                                           salen_otra_hebra = sum(sale_h & i), salen_union = sum(sale & i),
                                           pares_totales = length(con_par), pares_perdidos = length(setdiff(con_par, sigue)))
    }
  }
}
T4a <- rbindlist(R4a); T4b <- rbindlist(R4b); T4c <- rbindlist(R4c)
setorder(T4a, umbral, cohorte, -n_metricas); setorder(T4b, umbral, cohorte, condicion, q)

# --------------------------------------------------------------------- 4d ----
cat(format(Sys.time(), "%H:%M:%S"), "salida 4d (regla b)\n")
PESO <- T4b[!is.na(q) & q < 0.05 & metrica %in% METRICAS_DESTINO, .(cohorte, condicion, umbral, metrica)]
P4d <- copy(por_archivo)
for (u in UMBRALES_EXTREMO) {
  e <- EXT[get(paste0("ext_", u)) == TRUE & metrica %in% METRICAS_DESTINO, .(cohorte, archivo, condicion, metrica)]
  e <- merge(e, PESO[umbral == u], by = c("cohorte", "condicion", "metrica"))
  set(P4d, j = paste0("sale_", u), value = paste(P4d$cohorte, P4d$archivo) %in% paste(e$cohorte, e$archivo))
}
pl4 <- F5c[representante == "derivada.placa", .(cohorte, familia)]
P4d[, placa := NA_character_]
for (k in seq_len(nrow(pl4))) {
  af <- AF[cohorte == pl4$cohorte[k] & familia == pl4$familia[k]]
  P4d[cohorte == pl4$cohorte[k], placa := af$valor[match(archivo, af$archivo)]]
}
UMBRAL_ELEGIDO <- 5   # umbral del extremo decidido el 02/12 (21:15)
U <- sort(UMBRALES_EXTREMO); R4d <- list(); R4k <- list()
for (coh in opc$proyectos) {
  pa <- P4d[cohorte == coh]
  par_de <- function(d) d[, .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente][t & n]$paciente
  p0 <- par_de(pa)
  for (j in seq_along(U)) {
    u <- U[j]; sale <- pa[[paste0("sale_", u)]]
    sig <- if (j < length(U)) pa[[paste0("sale_", U[j + 1])]] else rep(FALSE, nrow(pa))
    perd <- length(setdiff(p0, par_de(pa[!sale])))
    oh <- pa$otra_hebra %in% TRUE; uni <- sale | oh
    perd_u <- length(setdiff(p0, par_de(pa[!uni])))
    for (cnd in c("tumor", "normal")) {
      i <- pa$condicion == cnd; ag <- sale & !sig & i
      R4d[[length(R4d) + 1]] <- data.table(cohorte = coh, condicion = cnd, umbral = u, salen = sum(sale & i),
        agrega_frente_al_siguiente = sum(ag), agregados_atipicos = sum(ag & pa[[paste0("atipico_", u)]] %in% TRUE),
        agregados_con_par = sum(ag & pa$pareado == "si"), pares_perdidos_cohorte = perd,
        salen_otra_hebra = sum(oh & i), hebra_no_regla_b = sum(oh & !sale & i), salen_union = sum(uni & i),
        pares_perdidos_union = perd_u)
      for (ua in UMBRALES_EXTREMO) {
        at <- pa[[paste0("atipico_", ua)]] %in% TRUE
        R4k[[length(R4k) + 1]] <- data.table(cohorte = coh, condicion = cnd, umbral_extremo = u, umbral_atipico = ua,
          salen = sum(sale & i), salen_atipicos = sum(sale & at & i), atipicos = sum(at & i), atrapados = sum(sale & at & i))
      }
    }
  }
}
T4d <- P4d[Reduce(`|`, lapply(paste0("sale_", U), function(cn) P4d[[cn]])) | otra_hebra %in% TRUE]
T4dr <- rbindlist(R4d); T4dk <- rbindlist(R4k)

# --------------------------------------------------------------------- 8b ----
cat(format(Sys.time(), "%H:%M:%S"), "pregunta 8\n")
REP <- leer_tabla_validada(ruta(opc$inventario, "8a_repetidos_por_paciente.tsv"), c("cohorte", "paciente", "condicion", "n_archivos"))
C8 <- leer_tabla_validada(ruta(opc$inventario, "8c_campos_resumen.tsv"), c("cohorte", "campo", "identificador", "pacientes", "total"))
R8 <- list(); campos8 <- data.table(cohorte = character(0), campo = character(0))
for (coh in opc$proyectos) {
  rp <- REP[cohorte == coh]
  if (!nrow(rp)) next
  ar <- INV[cohorte == coh][rp[, .(paciente, condicion)], on = .(paciente, condicion), nomatch = 0L]
  sel <- C8[cohorte == coh & identificador == "no" & as.integer(pacientes) == as.integer(total)]$campo
  campos8 <- rbind(campos8, data.table(cohorte = rep(coh, length(sel)), campo = sel))
  d <- merge(ar[, .(cohorte, archivo, paciente, condicion, pareado)], por_archivo[, c("cohorte", "archivo", grep("^(extremo_destino|atipico)_", names(por_archivo), value = TRUE)), with = FALSE], by = c("cohorte", "archivo"))
  d[HEB, on = .(cohorte, archivo), clase_hebra := i.clase_hebra]
  dis <- fread(file.path(opc$diseno, paste0("diseno_", coh, ".tsv")), colClasses = "character")
  if ("alicuota" %in% names(dis)) d[, alicuota := dis$alicuota[match(archivo, dis$file_id)]]
  fpl <- F5c[cohorte == coh & representante == "derivada.placa"]$familia
  if (length(fpl)) { af <- AF[cohorte == coh & familia == fpl[1]]; d[, placa := af$valor[match(archivo, af$archivo)]] }
  mv <- dcast(EXT[cohorte == coh & archivo %in% d$archivo], archivo ~ metrica, value.var = "valor")
  d <- merge(d, mv, by = "archivo", all.x = TRUE)
  if (length(sel)) {
    cr <- fread(file.path(opc$metadatos, paste0("crudo_archivos_", coh, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
    bm <- fread(file.path(opc$metadatos, paste0("crudo_bam_", coh, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
    bm <- bm[!duplicated(file_id)]
    for (cn in sel) {
      src <- if (cn %in% names(cr)) cr else if (cn %in% names(bm)) bm else NULL
      set(d, j = paste0("campo:", cn), value = if (is.null(src)) NA_character_ else src[[cn]][match(d$archivo, src$file_id)])
    }
  }
  ex <- P4d[cohorte == coh]
  d[, sale_por_exclusion_tecnica := (ex[[paste0("sale_", UMBRAL_ELEGIDO)]] | ex$otra_hebra %in% TRUE)[match(archivo, ex$archivo)] %in% TRUE]
  setorder(d, paciente, condicion, archivo); R8[[coh]] <- d
}
T8b <- rbindlist(R8, fill = TRUE)
if (!nrow(T8b)) T8b <- data.table(cohorte = character(0), archivo = character(0), paciente = character(0),
                                  condicion = character(0), pareado = character(0), sale_por_exclusion_tecnica = logical(0))
T8q <- T8b[, .(archivos = .N, salen_por_exclusion_tecnica = sum(sale_por_exclusion_tecnica), quedan = sum(!sale_por_exclusion_tecnica)),
           by = .(cohorte, paciente, condicion, pareado)]
T8q[, se_aplica_d := quedan > 1]

# --------------------------------------------------------------- 9b y 9c ----
cat(format(Sys.time(), "%H:%M:%S"), "pregunta 9\n")
ANO <- leer_tabla_validada(ruta(opc$inventario, "9b_anotaciones.tsv"), c("cohorte", "archivo", "categoria"))
ANO <- ANO[cohorte %in% opc$proyectos]
T9b <- merge(ANO, por_archivo[, c("cohorte", "archivo", grep("^(extremo_destino|atipico)_", names(por_archivo), value = TRUE)), with = FALSE], by = c("cohorte", "archivo"), all.x = TRUE)
R9 <- list()
for (coh in opc$proyectos) {
  pa <- por_archivo[cohorte == coh]; an <- unique(ANO[cohorte == coh & archivo %in% pa$archivo, .(archivo, categoria)])
  for (cat9 in an[, .N, by = categoria][N >= MIN_GRUPO]$categoria) {
    en <- pa$archivo %in% an[categoria == cat9]$archivo
    for (u in UMBRALES_EXTREMO) for (que in c("extremo_destino", "atipico")) {
      ev <- pa[[paste0(que, "_", u)]] %in% TRUE
      f <- fisher_2x2(sum(en & ev), sum(en & !ev), sum(!en & ev), sum(!en & !ev), "dos")
      R9[[length(R9) + 1]] <- data.table(cohorte = coh, categoria = cat9, umbral = u, contra = que, anotados = sum(en),
                                         anotados_con = sum(en & ev), resto_con = sum(!en & ev), razon_odds = f$razon_odds, p_valor = f$p)
    }
  }
}
T9c <- rbindlist(R9); if (nrow(T9c)) T9c[, q := ajustar_bh(p_valor), by = cohorte] else T9c <- data.table(cohorte = character(0), categoria = character(0))

# 9d: decisión e (opción iv)
CATS_EXCLUYE_E <- c("Neoadjuvant therapy", "Item may not meet study protocol")
P9d <- P4d[, .(cohorte, archivo, paciente, condicion, pareado,
               sale_por_exclusion_tecnica = get(paste0("sale_", UMBRAL_ELEGIDO)) | otra_hebra %in% TRUE)]
cat9 <- unique(ANO[, .(cohorte, archivo, categoria)])[, .(categorias = paste(sort(categoria), collapse = " ; "),
          excluye = any(categoria %in% CATS_EXCLUYE_E)), by = .(cohorte, archivo)]
P9d[cat9, on = .(cohorte, archivo), `:=`(categorias = i.categorias, sale_por_anotacion = i.excluye)]
P9d[, anotado := !is.na(categorias)][, sale_por_anotacion := sale_por_anotacion %in% TRUE]
P9d[, en_sensibilidad := anotado & !sale_por_anotacion & !sale_por_exclusion_tecnica]
par_de9 <- function(d) d[, .(t = any(condicion == "tumor"), n = any(condicion == "normal")), by = paciente][t & n]$paciente
T9dr <- rbindlist(lapply(opc$proyectos, function(coh) {
  pa <- P9d[cohorte == coh]; p0 <- par_de9(pa)
  data.table(cohorte = coh, anotados = sum(pa$anotado), salen_por_anotacion = sum(pa$sale_por_anotacion),
             salen_por_anotacion_y_no_por_c = sum(pa$sale_por_anotacion & !pa$sale_por_exclusion_tecnica),
             en_sensibilidad = sum(pa$en_sensibilidad), pares_totales = length(p0),
             pares_perdidos_c = length(setdiff(p0, par_de9(pa[!(sale_por_exclusion_tecnica)]))),
             pares_perdidos_c_y_e = length(setdiff(p0, par_de9(pa[!(sale_por_exclusion_tecnica | sale_por_anotacion)]))))
}))
T9d <- P9d[anotado == TRUE][, anotado := NULL]

# CA: conjunto de análisis
S12 <- leer_tabla_validada(ruta(opc$expresion, "12a_sexo_por_par.tsv"), c("cohorte", "paciente", "archivo_tumor", "archivo_normal", "patron"))
TCA <- rbindlist(lapply(opc$proyectos, function(coh) {
  pa <- P9d[cohorte == coh]; p0 <- par_de9(pa)
  sale_ce <- pa$sale_por_exclusion_tecnica | pa$sale_por_anotacion
  p_c <- par_de9(pa[!(sale_por_exclusion_tecnica)]); p_ce <- par_de9(pa[!sale_ce])
  quedan <- pa$archivo[!sale_ce]
  s <- S12[cohorte == coh & archivo_tumor %in% quedan & archivo_normal %in% quedan]
  p_sexo <- unique(s[grepl("^sospecha de intercambio", patron)]$paciente)
  p_fin <- setdiff(p_ce, p_sexo)
  sin_par <- pa[!sale_ce & paciente %in% setdiff(p0, p_fin) & !(paciente %in% p_sexo)]
  data.table(cohorte = coh, pares_totales = length(p0),
             perdidos_exclusion_tecnica = length(setdiff(p0, p_c)),
             perdidos_ademas_anotaciones = length(setdiff(p_c, p_ce)),
             perdidos_ademas_sexo = length(intersect(p_ce, p_sexo)),
             pares_que_ingresan = length(p_fin), muestras_a_sin_par = nrow(sin_par))
}))

# listas del conjunto de análisis
LP <- list(); LS <- list()
for (coh in opc$proyectos) {
  pa <- P9d[cohorte == coh]; p0 <- par_de9(pa)
  sale_ce <- pa$sale_por_exclusion_tecnica | pa$sale_por_anotacion
  qa <- pa[!sale_ce]
  rep_d <- qa[, .N, by = .(paciente, condicion)][N > 1]
  if (nrow(rep_d)) stop(sprintf("%s: %d paciente(s) con más de un archivo en una condición después de c y e (se aplica la decisión d, no implementada): %s",
                                coh, uniqueN(rep_d$paciente), paste(head(unique(rep_d$paciente), 5), collapse = ", ")))
  s <- S12[cohorte == coh & archivo_tumor %in% qa$archivo & archivo_normal %in% qa$archivo]
  p_sexo <- unique(s[grepl("^sospecha de intercambio", patron)]$paciente)
  p_fin <- setdiff(par_de9(qa), p_sexo)
  dud <- unique(s[grepl("^tumor y normal coinciden entre sí", patron)]$paciente)
  tt <- qa[paciente %in% p_fin & condicion == "tumor"]; nn <- qa[paciente %in% p_fin & condicion == "normal"]
  lp <- merge(tt[, .(paciente, archivo_tumor = archivo, sens_t = en_sensibilidad)],
              nn[, .(paciente, archivo_normal = archivo, sens_n = en_sensibilidad)], by = "paciente")
  lp[, `:=`(cohorte = coh, en_sensibilidad = sens_t | sens_n, sexo_registrado_dudoso = paciente %in% dud)]
  LP[[coh]] <- lp[, .(cohorte, paciente, archivo_tumor, archivo_normal, en_sensibilidad, sexo_registrado_dudoso)]
  ls <- qa[!(paciente %in% p_fin) & !(paciente %in% p_sexo)]
  ls[, origen := ifelse(paciente %in% p0, "par perdido", "nunca tuvo par")]
  LS[[coh]] <- ls[, .(cohorte, paciente, archivo, condicion, origen, en_sensibilidad)]
}
TLP <- rbindlist(LP); TLS <- rbindlist(LS)
setorder(TLP, cohorte, paciente); setorder(TLS, cohorte, origen, paciente, archivo)
TLSr <- TLS[, .N, by = .(cohorte, origen, condicion)]

# ------------------------------------------------------------- covariables ----
cat(format(Sys.time(), "%H:%M:%S"), "lista de covariables\n")
tec <- F5c[rol == "tecnica" & motivo_exclusion %in% c("ninguno", "anidada en la condición") & cohorte %in% opc$proyectos]
v6 <- T6b[bloque == "técnico" & version == "V1", .(umbrales_6 = paste(sort(unique(umbral)), collapse = ", "),
                                                     metricas_6 = paste(sort(unique(metrica)), collapse = ", ")), by = .(cohorte, familia)]
v7 <- T7b[bloque == "técnico", .(metricas_7 = paste(sort(unique(metrica)), collapse = ", ")), by = .(cohorte, familia)]
v13 <- V13[bloque == "técnico" & clase == "familia", .(pcas = paste(sort(unique(pca)), collapse = ", "), ponderado_max = max(ponderado),
                                                         categoria = categoria[which.max(ponderado)]), by = .(cohorte, familia)]
v10 <- B10[alineada == TRUE, .(cohorte, familia, via_iii = TRUE)]
COV <- tec[, .(cohorte, familia, representante, nivel, motivo_exclusion)]
COV <- Reduce(function(a, b) merge(a, b, by = c("cohorte", "familia"), all.x = TRUE), list(COV, v6, v7, v13, v10))
COV[, `:=`(via_i = !is.na(umbrales_6) | !is.na(metricas_7), via_ii = !is.na(pcas), via_iii = via_iii %in% TRUE)]
COV[, vias := gsub("^\\+|\\+$", "", gsub("\\+\\++", "+", paste(ifelse(via_i, "i", ""), ifelse(via_ii, "ii", ""), ifelse(via_iii, "iii", ""), sep = "+")))]
COV <- COV[via_i | via_ii | via_iii]
COV <- COV[order(cohorte, -as.integer(via_iii), -ponderado_max)]
setcolorder(COV, c("cohorte", "familia", "representante", "nivel", "vias", "via_i", "umbrales_6", "metricas_6", "metricas_7", "via_ii", "pcas", "ponderado_max", "categoria", "via_iii"))
RCOV <- COV[, .(covariables = .N, via_i = sum(via_i), via_ii = sum(via_ii), via_iii = sum(via_iii), las_tres = sum(via_i & via_ii & via_iii)), by = cohorte]

# --------------------------------------------------------------------- 14 ----
cat(format(Sys.time(), "%H:%M:%S"), "pregunta 14 (permutaciones)\n")
anidamiento <- function(x, y) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  xy <- all(tapply(y, x, uniqueN) == 1); yx <- all(tapply(x, y, uniqueN) == 1)
  if (xy && yx) "idénticas" else if (xy) "1 en 2" else if (yx) "2 en 1" else ""
}
R14 <- list()
for (coh in opc$proyectos) {
  dis <- fread(file.path(opc$diseno, paste0("diseno_", coh, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
  ip <- INV[cohorte == coh]; d <- dis[match(ip$archivo, file_id)]
  items <- list()
  for (v in CLINICAS_DISENO) items[[paste0("clin.", v)]] <- list(nombre = v, bloque = "clínico", tipo = if (v == "edad_diagnostico") "continua" else "grupos",
                                                                anidada = FALSE, x = if (v == "edad_diagnostico") suppressWarnings(as.numeric(d[[v]])) else agrupar(d[[v]]))
  for (f in tec[cohorte == coh]$familia) {
    af <- AF[cohorte == coh & familia == f]; x <- af$valor[match(ip$archivo, af$archivo)]
    tp <- tec[cohorte == coh & familia == f]$tipo
    items[[f]] <- list(nombre = tec[cohorte == coh & familia == f]$representante, bloque = "técnico", tipo = tp,
                       anidada = tec[cohorte == coh & familia == f]$motivo_exclusion == "anidada en la condición",
                       x = if (tp == "continua") suppressWarnings(as.numeric(x)) else x)
  }
  senal <- intersect(COV[cohorte == coh]$familia, names(items)); clin <- paste0("clin.", CLINICAS_DISENO)
  pares <- rbind(CJ(a = clin, b = setdiff(names(items), clin)),
                 if (length(senal) > 1) as.data.table(t(combn(senal, 2))) else NULL, use.names = FALSE)
  setnames(pares, c("a", "b"))
  for (ver in c("todos", "tumores", "normales")) {
    sel <- if (ver == "todos") rep(TRUE, nrow(ip)) else ip$condicion == c(tumores = "tumor", normales = "normal")[[ver]]
    prep <- function(it) { x <- it$x[sel]; if (it$tipo == "grupos") reagrupar(x) else x }
    xs <- lapply(items, prep)
    usable <- function(k) { it <- items[[k]]; x <- xs[[k]]
      !(ver == "todos" && it$anidada) && (if (it$tipo == "grupos") uniqueN(na.omit(x)) >= 2 else sum(!is.na(x)) >= 3 && uniqueN(na.omit(x)) >= 2) }
    ok <- vapply(names(items), usable, logical(1))
    pv <- pares[ok[a] & ok[b]]
    n_perm <- sum(vapply(pv$a, function(k) items[[k]]$tipo, "") == "grupos" & vapply(pv$b, function(k) items[[k]]$tipo, "") == "grupos")
    maxm <- max_mezclas_tabla(n_perm); orden <- 0L
    filas <- vector("list", nrow(pv))
    for (i in seq_len(nrow(pv))) {
      ka <- pv$a[i]; kb <- pv$b[i]; ia <- items[[ka]]; ib <- items[[kb]]; xa <- xs[[ka]]; xb <- xs[[kb]]
      if (ia$tipo == "grupos" && ib$tipo == "grupos") {
        orden <- orden + 1L; vc <- v_cramer_perm(xa, xb, maxm, semilla_prueba(orden))
        okk <- !is.na(xa) & !is.na(xb)
        tb <- table(xa[okk], xb[okk]); tab <- if (length(tb) <= 36) paste(apply(which(tb > 0, arr.ind = TRUE), 1, function(r) sprintf("%s×%s:%d", rownames(tb)[r[1]], colnames(tb)[r[2]], tb[r[1], r[2]])), collapse = "; ") else "(más de 36 celdas)"
        res <- data.table(medida = "V de Cramér", efecto = vc$V, V_nulo = vc$V_nulo, p_valor = vc$p, n_mezclas = vc$n_mezclas, n = sum(okk),
                          anidamiento = anidamiento(xa, xb), tabla = tab)
      } else if (ia$tipo == "continua" && ib$tipo == "continua") {
        s <- spearman(xa, xb)
        res <- data.table(medida = "Spearman", efecto = s$rho, V_nulo = NA_real_, p_valor = s$p, n_mezclas = 0L, n = s$n, anidamiento = "", tabla = "")
      } else {
        g <- if (ia$tipo == "grupos") xa else xb; y <- if (ia$tipo == "grupos") xb else xa
        e <- eta2_h(y, g)
        res <- data.table(medida = "eta2_H", efecto = e$eta2_H, V_nulo = NA_real_, p_valor = e$p, n_mezclas = 0L, n = e$n, anidamiento = "", tabla = "")
      }
      filas[[i]] <- cbind(data.table(cohorte = coh, version = ver, tipo_par = if (ia$bloque == "clínico") "clínica x técnica" else "técnica x técnica",
                                     variable_1 = ka, nombre_1 = ia$nombre, variable_2 = kb, nombre_2 = ib$nombre), res)
    }
    t14 <- rbindlist(filas)
    if (nrow(t14)) { t14[, q := ajustar_bh(p_valor)]; R14[[length(R14) + 1]] <- t14 }
  }
}
T14 <- rbindlist(R14, fill = TRUE)
if (!nrow(T14)) T14 <- data.table(cohorte = character(0), version = character(0), q = numeric(0))
T14b <- T14[!is.na(q) & q < 0.05][order(cohorte, version, -abs(efecto))]
figs14 <- character(0)
for (coh in opc$proyectos) for (ver in c("todos", "tumores", "normales")) {
  t <- T14[cohorte == coh & version == ver]
  if (!nrow(t)) next
  vars <- unique(c(t$variable_1, t$variable_2)); nm <- setNames(c(t$nombre_1, t$nombre_2), c(t$variable_1, t$variable_2))[vars]
  M <- matrix(NA_real_, length(vars), length(vars), dimnames = list(vars, vars)); Q <- M
  for (i in seq_len(nrow(t))) { M[t$variable_1[i], t$variable_2[i]] <- M[t$variable_2[i], t$variable_1[i]] <- abs(t$efecto[i])
                                Q[t$variable_1[i], t$variable_2[i]] <- Q[t$variable_2[i], t$variable_1[i]] <- t$q[i] }
  figs14 <- c(figs14, guardar_figura(function() {
    par(mar = c(14, 14, 4, 2))
    k <- length(vars)
    image(seq_len(k), seq_len(k), M[, rev(seq_len(k)), drop = FALSE], zlim = c(0, 1), col = grDevices::hcl.colors(50, "YlOrRd", rev = TRUE),
          axes = FALSE, xlab = "", ylab = "", main = sprintf("14c · %s · %s\ncolor: V de Cramér, eta2_H o |rho|; * q < 0,05", coh, ver), cex.main = 0.8)
    axis(1, at = seq_len(k), labels = substr(nm, 1, 40), las = 2, cex.axis = 0.45)
    axis(2, at = rev(seq_len(k)), labels = substr(nm, 1, 40), las = 1, cex.axis = 0.45)
    mk <- which(!is.na(Q) & Q < 0.05, arr.ind = TRUE)
    if (nrow(mk)) text(mk[, 1], k + 1 - mk[, 2], "*", cex = 0.6)
  }, opc$salida, sprintf("14c_%s_%s", coh, ver), ancho = 1800, alto = 1800)[1])
}

# ------------------------------------------------------------- guardar ----
guardar_tabla(T4a, opc$salida, "4a_archivos_extremos.tsv")
guardar_tabla(T4b, opc$salida, "4b_peso_metricas.tsv")
guardar_tabla(T4c, opc$salida, "4c_saldrian_por_umbral.tsv")
guardar_tabla(T4d, opc$salida, "4d_por_archivo.tsv")
guardar_tabla(T4dr, opc$salida, "4d_resumen.tsv")
guardar_tabla(T4dk, opc$salida, "4d_captura.tsv")
guardar_tabla(T8b, opc$salida, "8b_archivos_repetidos.tsv")
guardar_tabla(campos8, opc$salida, "8b_campos_elegidos.tsv")
guardar_tabla(T8q, opc$salida, "8b_quedan_por_paciente.tsv")
guardar_tabla(T9b, opc$salida, "9b_anotaciones_cruzadas.tsv")
guardar_tabla(T9c, opc$salida, "9c_fisher_anotaciones.tsv")
guardar_tabla(T9d, opc$salida, "9d_por_archivo.tsv")
guardar_tabla(T9dr, opc$salida, "9d_resumen.tsv")
guardar_tabla(TCA, opc$salida, "conjunto_analisis_resumen.tsv")
guardar_tabla(TLP, opc$salida, "conjunto_analisis_pares.tsv")
guardar_tabla(TLS, opc$salida, "conjunto_analisis_sin_par.tsv")
guardar_tabla(COV, opc$salida, "covariables_por_via.tsv")
guardar_tabla(RCOV, opc$salida, "covariables_resumen.tsv")
guardar_tabla(T14, opc$salida, "14a_confusion.tsv")
guardar_tabla(T14b, opc$salida, "14b_pares_senalados.tsv")

# ------------------------------------------------------------- informe ----
L <- character(0); add <- function(...) L <<- c(L, ...)
r4a <- if (nrow(T4a)) T4a[, .(archivos = .N, atipicos = sum(atipico %in% TRUE), en_destino = sum(n_destino > 0)), by = .(umbral, cohorte)] else data.table()
r4b <- if (nrow(T4b)) T4b[!is.na(q) & q < 0.05, .(umbral, cohorte, condicion, metrica, ext_ati, ext_no_ati, razon_odds, q)] else data.table()
r14 <- if (nrow(T14)) T14[, .(pares = .N, q_menor_005 = sum(q < 0.05, na.rm = TRUE), anidados = sum(anidamiento != "", na.rm = TRUE)), by = .(cohorte, version, tipo_par)] else data.table()
add("EXPLORACIÓN v0.2 · SCRIPT 5 · INFORME (preguntas 4, 8, 9, 14 y covariables)", paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "Solo los archivos que entran. Describe; no excluye. Tablas en tablas/.", "",
    "PREGUNTA 4. Archivos extremos (versión V1) y atípicos en la expresión, con el mismo umbral (punto 1)",
    "4a. Por umbral y cohorte [tablas/4a_archivos_extremos.tsv]:", tabla_txt(r4a), "",
    "4b. Peso de cada métrica: Fisher de una cola (extremo contra atípico); q por cohorte x condición x umbral",
    "    [tablas/4b_peso_metricas.tsv]; filas con q < 0,05:", tabla_txt(r4b), "",
    "4c. Cuántos saldrían: extremo en alguna métrica de destino, otra clase de hebra y la unión; pares perdidos (punto 3)",
    "    [tablas/4c_saldrian_por_umbral.tsv]:", tabla_txt(T4c), "",
    "4d. Regla del archivo extremo (b): extremo en una métrica de destino con peso (4b, q < 0,05) en su cohorte y condición.",
    "    Umbral elegido el 02/12: 5 MAD. Por cohorte, condición y umbral; 'agrega' = sale con este umbral y no con el siguiente",
    "    más alto. Regla de la hebra (confirmada el 02/12): 'hebra_no_regla_b' = salen por otra clase de hebra y no por la",
    "    regla b; 'salen_union' y 'pares_perdidos_union' = las dos reglas juntas [tablas/4d_resumen.tsv]:", tabla_txt(T4dr),
    "    Atípicos atrapados: umbral del extremo x umbral del atípico [tablas/4d_captura.tsv]:",
    tabla_txt(T4dk[salen > 0 | atipicos > 0]),
    "    Archivos que salen con algún umbral o por la hebra, con placa, par y atípico [tablas/4d_por_archivo.tsv]", "",
    "PREGUNTA 8b. Archivos de los pacientes repetidos, con los campos que difieren en todos ellos (punto 4)",
    sprintf("    %d archivos; campos elegidos por el script: %d [tablas/8b_campos_elegidos.tsv]", nrow(T8b), nrow(campos8)),
    "    Tabla [tablas/8b_archivos_repetidos.tsv]",
    "    Columna sale_por_exclusion_tecnica: TRUE si el archivo sale del conjunto de análisis por alguno de los dos criterios",
    sprintf("    técnicos de exclusión (decisión c): (1) regla del archivo extremo: extremo (más de %s MAD de la mediana de su", UMBRAL_ELEGIDO),
    "    cohorte y condición) en al menos una métrica de destino con peso en su cohorte y condición (4b); o (2) regla de la",
    "    hebra: su clase de hebra no es la mayoritaria de su cohorte.",
    "    Por paciente: archivos, cuántos salen por exclusión técnica y cuántos quedan; 'se_aplica_d' = le queda más de uno y",
    "    se elige con la decisión d (orden: fuera de grupos señalados por 6 o 7; más lecturas; primero por identificador)",
    "    [tablas/8b_quedan_por_paciente.tsv]:", tabla_txt(T8q), "",
    "PREGUNTA 9. Anotaciones con extremo y atípico [tablas/9b_anotaciones_cruzadas.tsv]",
    "9c. Fisher descriptivo de dos colas, categorías con >= 3 archivos; no decide [tablas/9c_fisher_anotaciones.tsv]:",
    tabla_txt(if (nrow(T9c)) T9c[umbral == 3.5] else T9c), "    (en la tabla, los tres umbrales)", "",
    "9d. Decisión e (02/12, opción iv): sale el archivo con una anotación de estas categorías (el tejido medido no representa",
    sprintf("    un adenocarcinoma primario de pulmón sin tratar): %s.", paste(CATS_EXCLUYE_E, collapse = "; ")),
    "    Los demás anotados quedan, vigilados (bloque administrativo, E4); 'en_sensibilidad' = anotado que no sale ni por",
    "    anotación ni por la exclusión técnica (c): se saca en el análisis de sensibilidad de la selección. Pares perdidos con c",
    "    sola y con c + e [tablas/9d_resumen.tsv]:", tabla_txt(T9dr),
    "    Anotados, con sus categorías y si salen [tablas/9d_por_archivo.tsv]", "",
    "CONJUNTO DE ANÁLISIS (decisiones c, d, e, f y sexo). Por cohorte: pares totales; pares perdidos por la exclusión técnica",
    "    (c: regla del archivo extremo con 5 MAD y regla de la hebra); además por anotaciones (e); además por sexo (patrón",
    "    'sospecha de intercambio' del script 3 entre las combinaciones tumor-normal que quedan); pares que ingresan; y",
    "    muestras que quedan sin su par y pasan al grupo 'sin par' (f). La decisión d no cambia pares (elige un archivo)",
    "    [tablas/conjunto_analisis_resumen.tsv]:", tabla_txt(TCA),
    "    Lista de pares que entran a la selección: un tumor y un normal por paciente; 'en_sensibilidad' = alguno de los dos",
    "    está anotado (se saca en el análisis de sensibilidad); 'sexo_registrado_dudoso' = expresión de tumor y normal",
    "    coinciden entre sí y no con el registro (el sexo registrado se trata como NA) [tablas/conjunto_analisis_pares.tsv]",
    "    Muestras del grupo 'sin par' (nunca tuvieron par o lo perdieron por c o e), por origen y condición",
    "    [tablas/conjunto_analisis_sin_par.tsv]:", tabla_txt(TLSr), "",
    "COVARIABLES POR VÍA (solo familias técnicas): (i) 6b con cualquier umbral o 7b; (ii) 13a vía ii; (iii) 10b alineadas",
    "    Resumen [tablas/covariables_resumen.tsv]:", tabla_txt(RCOV),
    "    Lista [tablas/covariables_por_via.tsv]", "")
for (coh in opc$proyectos) {
  t <- head(COV[cohorte == coh], 25)
  add(paste0("  ", coh, " (25 primeras: alineadas en los pares primero, después por % ponderado):"),
      tabla_txt(if (nrow(t)) t[, .(representante, nivel, vias, umbrales_6, pcas, ponderado_max, categoria)] else t), "")
}
add("PREGUNTA 14. Confusión variable contra variable (V2 punto 3; puntos 6 y 7). q: BH por cohorte x versión",
    "    'todos' sin estratificar y sin las anidadas: los pacientes con par cuentan dos veces (límite declarado).",
    "14a [tablas/14a_confusion.tsv]:", tabla_txt(r14), "",
    "14b. Pares con q < 0,05 [tablas/14b_pares_senalados.tsv]; 15 primeros por cohorte y versión:")
for (coh in opc$proyectos) for (ver in c("todos", "tumores", "normales")) {
  t <- head(T14b[cohorte == coh & version == ver], 15)
  add(sprintf("  %s, %s:", coh, ver), tabla_txt(if (nrow(t)) t[, .(nombre_1, nombre_2, medida, efecto, q, anidamiento)] else t), "")
}
add("14c. Figuras:", if (length(figs14)) paste("   ", figs14) else "    (ninguna)", "")
writeLines(L, file.path(opc$salida, "informe.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_informe.txt"))
cat(format(Sys.time(), "%H:%M:%S"), "Listo. Informe en", file.path(opc$salida, "informe.txt"), "\n")

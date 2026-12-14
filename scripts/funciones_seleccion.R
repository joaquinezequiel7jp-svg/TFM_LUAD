# =============================================================================
# funciones_seleccion.R  (script 6; 2026-12-07)
# Procedimiento de selección S como funciones (diseno_analisis.md §3, decisiones del 07/12).
# Lo usan seleccionar_panel.R (script 7) y validar_funcion.R (script 8).
#
# Orden de S para un conjunto de pares (un tumor y un normal por paciente):
#   0. genes comunes entre cohortes (genes_comunes) y VST blind = TRUE por cohorte completa
#      (vst_cohorte), una sola vez y fuera de S; filtro de baja expresión por cohorte
#      (filtrar_baja_expresion: CPM >= 1 en >= 10 % de las muestras).
#   1. limma-voom pareado (~ paciente + condicion) sobre conteos: TMM, voom, treat(lfc = 1), padj (BH) < 0,01 -> G
#      (decisión H1 del 08/12, 20:43; reemplaza a DESeq2, decidido el 07/12, 10:49: ver diseno_analisis.md §1).
#   2. Tres métodos ordenan los G genes:
#      Boruta (VST SIN centrar y 5000 árboles por ronda: variante B4, decidida el 07/12, 21:52, con
#      desviación declarada del criterio; K = confirmados, con piso 20 y techo 200; orden por importancia
#      mediana), elastic net (VST centrada por paciente: decidido el 07/12, 22:03; alfa = 0,5; orden de
#      entrada en el camino de lambda) y estadístico del filtro (|t moderado| de treat de limma; hasta el
#      08/12 era el |Wald| de DESeq2).
#   3. m = menor número de coincidencias con menos de 1 gen esperado por azar (binomial).
#   4. Lista ordenada de todos los G genes: votos (en los primeros K de 3, 2, 1 método) y rango
#      promedio (puesto de cada método dentro de G); empates por identificador.
#   Marcado de interacciones clínicas (§13.6): limma sobre d = VST tumor - VST normal,
#      d ~ cohorte + sexo + edad/10 + tabaquismo + estadio; FDR < 0,05 y |efecto| >= 1.
#
# Detalles de implementación (Claude, 07/12; sin aprobar): desempate de elastic net por |peso| en
# el lambda de entrada y después por identificador; genes que nunca entran van al final; DESeq2
# con padj NA (filtrado independiente) cuenta como "no pasa"; VST con
# varianceStabilizingTransformation si hay menos de 1000 genes (vst() necesita >= 1000); el
# marcado usa casos completos del modelo (los pares con alguna clínica faltante no entran).
# 2026-12-07, 20:00: ordenar_boruta devuelve también el objeto de Boruta ("modelo"), para el modo
# --diagnosticar de seleccionar_panel.R; no cambia ningún resultado. 21:15: parámetro num_arboles (por defecto
# 500, el valor por defecto del bosque), para --probar-boruta. 21:20: se pasa como "ntree" (Boruta 10 usa fru).
# 22:05: aplicar_S usa Boruta con la VST sin centrar y BORUTA_ARBOLES = 5000 (B4); elastic net sigue centrada.
# 08/12, 12:35: de_pareada acepta ajuste = "paralelo" o "glmGamPoi" (para --probar-deseq2); por defecto, sin cambios.
# 08/12, 18:35: de_pareada_alternativa (limma-voom y edgeR QL, mismo diseño), solo para --probar-alternativas.
# 08/12, 20:50 (H1, aprobada por el usuario a las 20:43): filtro_S = de_pareada_alternativa(..., FILTRO_S = "limma_voom");
#   aplicar_S lo usa en lugar de de_pareada; el método 3 se llama "estadistico" (ordenar_estadistico; ordenar_wald queda
#   como el mismo cálculo con el nombre viejo). de_pareada (DESeq2) sigue para el orden del GSEA y la referencia en TCGA.
# 2026-12-10, 11:20 (modo --rotacion, comparación aprobada a las 11:16): armonizar_clinica (correspondencia del 10/12,
#   11:14), panel_rotacion (paso B con signo y completado de los dos G), umbral_sensibilidad, metricas_clasificacion,
#   panel_secundario, jaccard_azar; al final del archivo.
# 2026-12-09, 20:05 (modo --cohorte del script 7, estructura aprobada a las 19:56): funciones de A1 y A2 al final
#   (grupos_por_paciente, auc_rangos, ajustar_ridge, elegir_n_1ee, jaccard). Detalles de implementación de Claude, sin aprobar:
#   grupos de A1 = pacientes barajados con la semilla SEMILLA_SELECCION + 1000 + repetición y repartidos en orden (tamaños
#   que difieren a lo sumo en 1); validación cruzada interna del ridge con 5 grupos por paciente (semilla fija); el error
#   estándar de la regla es el del n con el AUC promedio máximo (de de los 50 AUC / raíz de 50).
# =============================================================================
suppressPackageStartupMessages(library(data.table))

SEMILLA_SELECCION <- 20261207L
CPM_MIN <- 1; FRAC_MIN_EXPRESION <- 0.10
LFC_UMBRAL <- 1; PADJ_MAX <- 0.01
K_PISO <- 20L; K_TECHO <- 200L
N_MIN <- 3L; N_MAX <- 50L; GRUPOS_A1 <- 5L; REPETICIONES_A1 <- 10L   # regla de n (07/12, 11:11)
ALFA_ENET <- 0.5
BORUTA_ARBOLES <- 5000L   # árboles por ronda de Boruta en S (variante B4, 07/12, 21:52)
FILTRO_S <- "limma_voom"  # método del filtro que da G (H1, 08/12, 20:43)
FDR_INTERACCION <- 0.05; EFECTO_INTERACCION <- 1

# ---- paso 0 ------------------------------------------------------------------
genes_comunes <- function(lista_conteos) {
  if (!length(lista_conteos)) stop("genes_comunes: lista vacía")
  Reduce(intersect, lapply(lista_conteos, rownames))
}

filtrar_baja_expresion <- function(conteos, cpm_min = CPM_MIN, frac_min = FRAC_MIN_EXPRESION) {
  lib <- colSums(conteos)
  if (any(lib <= 0)) stop("filtrar_baja_expresion: hay muestras sin conteos")
  cpm <- sweep(conteos, 2, lib, "/") * 1e6
  rowMeans(cpm >= cpm_min) >= frac_min
}

# --- Filtro pareado con limma-voom o edgeR QL (08/12, 18:35; limma-voom es el filtro de S desde H1, 08/12, 20:43) ---
# Mismo diseño (~ paciente + condicion), misma hipótesis (|log2FC| > 1) y mismo umbral (padj < 0,01).
#   "limma_voom": TMM (edgeR::calcNormFactors) -> voom -> lmFit -> treat(lfc = 1) -> topTreat (BH).
#   "edgeR_QL":   TMM -> estimateDisp -> glmQLFit -> glmTreat(lfc = 1) -> topTags (BH).
# stat: limma, el t de treat; edgeR (no da un t), el p de glmTreat pasado a z con el signo del log2FC.
# Devuelve la misma tabla que de_pareada: gene, log2FC, stat, p, padj, pasa.
de_pareada_alternativa <- function(conteos, paciente, condicion, metodo, lfc = LFC_UMBRAL, padj_max = PADJ_MAX) {
  metodo <- match.arg(metodo, c("limma_voom", "edgeR_QL"))
  validar_pares(paciente, condicion)
  for (p in c("edgeR", "limma")) if (!requireNamespace(p, quietly = TRUE)) stop("de_pareada_alternativa: falta el paquete ", p)
  pac <- factor(paciente); cond <- factor(condicion, levels = c("normal", "tumor"))
  dis <- model.matrix(~ pac + cond)
  coef <- "condtumor"
  y <- edgeR::DGEList(counts = round(conteos))
  y <- edgeR::calcNormFactors(y)
  if (metodo == "limma_voom") {
    v <- limma::voom(y, dis)
    fit <- limma::lmFit(v, dis)
    tr <- limma::treat(fit, lfc = lfc)
    tt <- limma::topTreat(tr, coef = coef, number = Inf, sort.by = "none")
    out <- data.table(gene = rownames(tt), log2FC = tt$logFC, stat = tt$t, p = tt$P.Value, padj = tt$adj.P.Val)
  } else {
    y <- edgeR::estimateDisp(y, dis)
    fit <- edgeR::glmQLFit(y, dis)
    tr <- edgeR::glmTreat(fit, coef = coef, lfc = lfc)
    tt <- edgeR::topTags(tr, n = Inf, sort.by = "none")$table
    z <- sign(tt$logFC) * qnorm(pmax(tt$PValue, 1e-300) / 2, lower.tail = FALSE)
    out <- data.table(gene = rownames(tt), log2FC = tt$logFC, stat = z, p = tt$PValue, padj = tt$FDR)
  }
  out[, pasa := !is.na(padj) & padj < padj_max]
  out[]
}

# Filtro de S (paso 1): el método de FILTRO_S con el umbral de log2FC y de padj de siempre.
filtro_S <- function(conteos, paciente, condicion) de_pareada_alternativa(conteos, paciente, condicion, FILTRO_S)

vst_cohorte <- function(conteos) {
  suppressPackageStartupMessages(library(DESeq2))
  cd <- data.frame(row.names = colnames(conteos), uno = rep(1, ncol(conteos)))
  dds <- DESeqDataSetFromMatrix(round(conteos), cd, design = ~ 1)
  v <- if (nrow(conteos) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
  assay(v)
}

# ---- centrado por paciente y diferencia pareada ---------------------------------
validar_pares <- function(paciente, condicion) {
  if (length(paciente) != length(condicion)) stop("pares: largo distinto de paciente y condición")
  if (!all(condicion %in% c("tumor", "normal"))) stop("pares: condición distinta de tumor/normal")
  t <- table(paciente, factor(condicion, levels = c("normal", "tumor")))
  if (!all(t[, "tumor"] == 1 & t[, "normal"] == 1)) stop("pares: cada paciente necesita exactamente un tumor y un normal")
  invisible(TRUE)
}

centrar_por_paciente <- function(mat, paciente) {
  grupos <- split(seq_along(paciente), as.character(paciente))
  medias <- do.call(cbind, lapply(grupos, function(i) rowMeans(mat[, i, drop = FALSE])))
  colnames(medias) <- names(grupos)
  out <- mat - medias[, as.character(paciente), drop = FALSE]
  dimnames(out) <- dimnames(mat); out
}

diferencia_pareada <- function(mat, paciente, condicion) {
  validar_pares(paciente, condicion)
  pa <- sort(unique(paciente))
  t <- match(pa, paciente[condicion == "tumor"]); n <- match(pa, paciente[condicion == "normal"])
  d <- mat[, condicion == "tumor", drop = FALSE][, t, drop = FALSE] - mat[, condicion == "normal", drop = FALSE][, n, drop = FALSE]
  colnames(d) <- pa; d
}

# ---- paso 1: DESeq2 pareado ------------------------------------------------------
# ajuste (08/12, para --probar-deseq2; por defecto, lo de siempre):
#   "actual"    DESeq() con sus valores por defecto, un núcleo;
#   "paralelo"  lo mismo repartiendo los genes entre `nucleos` procesos (BiocParallel::SnowParam);
#   "glmGamPoi" DESeq(fitType = "glmGamPoi"): la dispersión y los coeficientes con el paquete glmGamPoi.
de_pareada <- function(conteos, paciente, condicion, lfc = LFC_UMBRAL, padj_max = PADJ_MAX,
                       ajuste = "actual", nucleos = 1L) {
  ajuste <- match.arg(ajuste, c("actual", "paralelo", "glmGamPoi"))
  validar_pares(paciente, condicion)
  suppressPackageStartupMessages(library(DESeq2))
  cd <- data.frame(row.names = colnames(conteos), paciente = factor(paciente),
                   condicion = factor(condicion, levels = c("normal", "tumor")))
  dds <- DESeqDataSetFromMatrix(round(conteos), cd, design = ~ paciente + condicion)
  if (ajuste == "actual") dds <- DESeq(dds, quiet = TRUE)
  if (ajuste == "paralelo") {
    if (!requireNamespace("BiocParallel", quietly = TRUE)) stop("de_pareada: falta el paquete BiocParallel")
    dds <- DESeq(dds, quiet = TRUE, parallel = TRUE, BPPARAM = BiocParallel::SnowParam(workers = nucleos))
  }
  if (ajuste == "glmGamPoi") {
    if (!requireNamespace("glmGamPoi", quietly = TRUE)) stop("de_pareada: falta el paquete glmGamPoi")
    dds <- DESeq(dds, quiet = TRUE, fitType = "glmGamPoi")
  }
  r <- results(dds, name = "condicion_tumor_vs_normal", lfcThreshold = lfc, altHypothesis = "greaterAbs")
  out <- data.table(gene = rownames(r), log2FC = r$log2FoldChange, stat = r$stat, p = r$pvalue, padj = r$padj)
  out[, pasa := !is.na(padj) & padj < padj_max]
  out[]
}

# ---- paso 2: métodos ------------------------------------------------------------
# x: muestras x genes (VST centrada por paciente, solo genes de G); y: factor normal/tumor
ordenar_boruta <- function(x, y, semilla = SEMILLA_SELECCION, num_arboles = 500L) {
  suppressPackageStartupMessages(library(Boruta))
  set.seed(semilla)
  # num_arboles: árboles del bosque por ronda (parámetro agregado el 07/12 para --probar-boruta). Se pasa
  # como "ntree", que aceptan los dos adaptadores de importancia: getImpFruZ (fru; el que usa Boruta 10
  # por defecto, instalado en la PC del autor) y getImpRfZ (ranger; el de Boruta <= 9). En los dos el
  # valor por defecto es 500, así que con 500 el resultado es el mismo que antes. (Corrección del 07/12,
  # 21:20: la primera versión pasaba "num.trees", que fru no acepta.)
  b <- Boruta(x = as.data.frame(x, check.names = FALSE), y = factor(y), doTrace = 0, ntree = num_arboles)
  st <- attStats(b)
  d <- data.table(gene = rownames(st), mediana = st$medianImp, decision = as.character(st$decision))
  setorder(d, -mediana, gene)
  d[, puesto := seq_len(.N)]
  list(orden = d, confirmados = sum(d$decision == "Confirmed"), modelo = b)   # modelo: para el diagnóstico (07/12)
}

ordenar_enet <- function(x, y, alfa = ALFA_ENET) {
  suppressPackageStartupMessages(library(glmnet))
  fit <- glmnet(as.matrix(x), factor(y), family = "binomial", alpha = alfa)
  b <- as.matrix(fit$beta)
  entrada <- apply(b != 0, 1, function(v) if (any(v)) which(v)[1] else NA_integer_)
  peso <- vapply(seq_len(nrow(b)), function(i) if (is.na(entrada[i])) 0 else abs(b[i, entrada[i]]), numeric(1))
  d <- data.table(gene = rownames(b), entrada = entrada, peso = peso)
  setorder(d, entrada, -peso, gene, na.last = TRUE)
  d[, puesto := seq_len(.N)]
  d[]
}

# Método 3: orden por |estadístico| de la prueba del filtro (t moderado de treat con limma; Wald con DESeq2).
ordenar_estadistico <- function(de_g) {
  d <- de_g[, .(gene, abs_stat = abs(stat))]
  setorder(d, -abs_stat, gene)
  d[, puesto := seq_len(.N)]
  d[]
}
ordenar_wald <- ordenar_estadistico   # nombre anterior (hasta H1), mismo cálculo

# ---- K y m -------------------------------------------------------------------------
calcular_K <- function(confirmados, G, piso = K_PISO, techo = K_TECHO) {
  as.integer(min(G, max(piso, min(techo, confirmados))))
}

calcular_m <- function(M, K, G) {
  if (K > G) stop("calcular_m: K mayor que G")
  p <- K / G
  for (m in seq_len(M)) if (G * pbinom(m - 1, M, p, lower.tail = FALSE) < 1) return(as.integer(m))
  as.integer(M)
}

# ---- paso 4: consenso ----------------------------------------------------------------
# puestos: lista nombrada de data.table(gene, puesto) sobre los mismos G genes
consenso <- function(puestos, K, m) {
  M <- length(puestos)
  if (m < 1 || m > M) stop("consenso: m fuera de 1..M")
  genes <- puestos[[1]]$gene
  if (!all(vapply(puestos, function(p) setequal(p$gene, genes), logical(1)))) stop("consenso: los métodos no ordenan los mismos genes")
  tab <- data.table(gene = genes)
  for (n in names(puestos)) tab[puestos[[n]], on = "gene", (paste0("puesto_", n)) := i.puesto]
  pc <- grep("^puesto_", names(tab), value = TRUE)
  tab[, votos := rowSums(as.matrix(.SD) <= K), .SDcols = pc]
  tab[, rango_promedio := rowMeans(as.matrix(.SD)), .SDcols = pc]
  tab[, en_consenso := votos >= m]
  setorder(tab, -votos, rango_promedio, gene)
  tab[, orden := seq_len(.N)]
  tab[]
}

# ---- S completo para un conjunto de pares ---------------------------------------------
# conteos: genes x muestras (ya filtrados por baja expresión y genes comunes);
# vst: misma forma (VST blind de la cohorte); paciente, condicion: por columna.
aplicar_S <- function(conteos, vst, paciente, condicion, semilla = SEMILLA_SELECCION, clinica = NULL) {
  validar_pares(paciente, condicion)
  if (!identical(colnames(conteos), colnames(vst))) stop("aplicar_S: columnas distintas entre conteos y VST")
  de <- filtro_S(conteos, paciente, condicion)
  g <- de[pasa == TRUE]
  G <- nrow(g)
  if (G < 3) stop(sprintf("aplicar_S: G = %d genes pasan el filtro; no alcanza para seleccionar", G))
  x_sin <- t(vst[g$gene, , drop = FALSE])                                  # Boruta: VST sin centrar (B4)
  x_cen <- t(centrar_por_paciente(vst[g$gene, , drop = FALSE], paciente))  # elastic net: VST centrada por paciente
  y <- factor(condicion, levels = c("normal", "tumor"))
  bo <- ordenar_boruta(x_sin, y, semilla, BORUTA_ARBOLES)
  en <- ordenar_enet(x_cen, y)
  es <- ordenar_estadistico(g)
  K <- calcular_K(bo$confirmados, G)
  m <- calcular_m(3L, K, G)
  lista <- consenso(list(boruta = bo$orden[, .(gene, puesto)], enet = en[, .(gene, puesto)], estadistico = es[, .(gene, puesto)]), K, m)
  inter <- if (is.null(clinica)) NULL else marcar_interacciones(diferencia_pareada(vst[g$gene, , drop = FALSE], paciente, condicion), clinica)
  list(lista = lista, G = G, K = K, m = m, confirmados = bo$confirmados,
       en_interseccion = sum(lista$en_consenso), de = de, interacciones = inter)
}

# ---- marcado de interacciones clínicas (§13.6) ------------------------------------------
# d: genes x pacientes; clinica: data.table con paciente, cohorte, sexo, edad, tabaquismo, estadio
marcar_interacciones <- function(d, clinica, fdr = FDR_INTERACCION, efecto_min = EFECTO_INTERACCION) {
  suppressPackageStartupMessages(library(limma))
  cl <- as.data.table(clinica)[match(colnames(d), paciente)]
  if (any(is.na(cl$paciente))) stop("marcar_interacciones: pacientes de d sin clínica")
  vars <- c("sexo", "edad", "tabaquismo", "estadio")
  completo <- complete.cases(cl[, ..vars])
  cl <- cl[completo]; d <- d[, completo, drop = FALSE]
  cl[, edad10 := edad / 10]
  terminos <- c(if (uniqueN(cl$cohorte) > 1) "cohorte", "sexo", "edad10", "tabaquismo", "estadio")
  terminos <- terminos[vapply(terminos, function(v) uniqueN(cl[[v]]) > 1, logical(1))]
  X <- model.matrix(reformulate(terminos), data = cl)
  asig <- attr(X, "assign"); nom <- c("(intercepto)", terminos)[asig + 1]
  fit <- eBayes(lmFit(d, X))
  res <- rbindlist(lapply(which(nom %in% c("sexo", "edad10", "tabaquismo", "estadio")), function(j) {
    tt <- topTable(fit, coef = j, number = Inf, sort.by = "none")
    data.table(gene = rownames(tt), variable = sub("edad10", "edad", nom[j]), coeficiente = colnames(X)[j],
               efecto = tt$logFC, q = tt$adj.P.Val)
  }))
  res[, marcado := q < fdr & abs(efecto) >= efecto_min]
  attr(res, "pares_usados") <- ncol(d)
  res[]
}

# ---- A1 y A2 (modo --cohorte del script 7; 2026-12-09) ----------------------------------------
# Grupos por paciente para una repetición: los dos miembros del par quedan siempre en el mismo grupo.
grupos_por_paciente <- function(pacientes, k = GRUPOS_A1, semilla) {
  pac <- sort(unique(as.character(pacientes)))
  if (length(pac) < k) stop("grupos_por_paciente: menos pacientes que grupos")
  set.seed(semilla)
  orden <- sample(pac)
  setNames(rep_len(seq_len(k), length(orden)), orden)
}

# AUC por rangos (Mann-Whitney): probabilidad de que un tumor tenga un puntaje mayor que un normal (empates = 1/2).
auc_rangos <- function(puntaje, clase) {
  pos <- clase == "tumor"; n1 <- sum(pos); n0 <- sum(!pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(puntaje)
  (sum(r[pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Logística con ridge (alfa = 0), lambda.min por validación cruzada interna con grupos por paciente.
ajustar_ridge <- function(x, clase, paciente, k_interno = 5L, semilla = SEMILLA_SELECCION) {
  suppressPackageStartupMessages(library(glmnet))
  g <- grupos_por_paciente(paciente, min(k_interno, uniqueN(paciente)), semilla)
  y <- factor(clase, levels = c("normal", "tumor"))
  cv.glmnet(as.matrix(x), y, family = "binomial", alpha = 0, foldid = unname(g[as.character(paciente)]),
            type.measure = "deviance")
}
predecir_ridge <- function(fit, x) as.numeric(predict(fit, newx = as.matrix(x), s = "lambda.min", type = "response"))

# Regla de un error estándar: el n más chico cuyo AUC promedio está a menos de un error estándar del máximo.
# curva: data.table(n, media, ee); el ee que se usa es el del n con el promedio máximo (el primero, si hay empate).
elegir_n_1ee <- function(curva) {
  cu <- curva[order(n)]
  i <- which.max(cu$media)
  as.integer(cu[media >= cu$media[i] - cu$ee[i], min(n)])
}

jaccard <- function(a, b) { u <- length(union(a, b)); if (u == 0) NA_real_ else length(intersect(a, b)) / u }

# ---- --rotacion (2026-12-10) ---------------------------------------------------------------------
# Armonización de §13.2 con la correspondencia decidida el 10/12, 11:14 (valores crudos de contar_clinicas.R).
# Un valor que no está en la tabla detiene (no se convierte en faltante sin avisar).
TABAQUISMO_NUNCA <- c("Lifelong Non-Smoker", "never smoker")
TABAQUISMO_ALGUNA <- c("Current Smoker", "Current Reformed Smoker for < or = 15 yrs", "Current Reformed Smoker for > 15 yrs",
                       "Current Reformed Smoker, Duration Not Specified", "smoker", "current smoker")
TABAQUISMO_FALTA <- c("Smoking history not documented", "Not Reported")
ESTADIO_I <- c("Stage IA", "Stage IB", "Stage IA1", "Stage IA2", "Stage IA3", "1A", "1B")
# 2026-12-13: "3B" agregado (aparece en Seo con los 71 pares; equivale a "Stage IIIB").
ESTADIO_II_IV <- c("Stage II", "Stage IIA", "Stage IIB", "Stage IIIA", "Stage IIIB", "Stage IV", "2A", "2B", "3A", "3B", "4")
ESTADIO_FALTA <- c("Not Reported")
armonizar_clinica <- function(cl) {
  cl <- as.data.table(copy(cl))
  for (v in c("sexo", "tabaquismo", "estadio")) { x <- as.character(cl[[v]]); x[!is.na(x) & x == ""] <- NA; set(cl, j = v, value = x) }
  raros <- list(sexo = setdiff(na.omit(cl$sexo), c("male", "female")),
                tabaquismo = setdiff(na.omit(cl$tabaquismo), c(TABAQUISMO_NUNCA, TABAQUISMO_ALGUNA, TABAQUISMO_FALTA)),
                estadio = setdiff(na.omit(cl$estadio), c(ESTADIO_I, ESTADIO_II_IV, ESTADIO_FALTA)))
  raros <- raros[lengths(raros) > 0]
  if (length(raros)) stop("armonizar_clinica: valores crudos sin correspondencia (agregarlos a la tabla del 10/12 antes de seguir): ",
                          paste(sprintf("%s = %s", names(raros), vapply(raros, function(x) paste0("'", x, "'", collapse = ", "), "")), collapse = "; "))
  cl[, tabaquismo := fifelse(tabaquismo %in% TABAQUISMO_NUNCA, "nunca", fifelse(tabaquismo %in% TABAQUISMO_ALGUNA, "alguna vez", NA_character_))]
  cl[, estadio := fifelse(estadio %in% ESTADIO_I, "I", fifelse(estadio %in% ESTADIO_II_IV, "II-IV", NA_character_))]
  cl[, edad := suppressWarnings(as.numeric(edad))]
  cl[]
}

# Paso B (07/12, 11:12; agregados del 09/12): intersección de los dos paneles sin los genes de signo de log2FC opuesto;
# si quedan menos que min(n1, n2), se completa con genes de los dos G (mismo signo) por puesto promedio en las dos listas.
# l1, l2: listas de A2 (gene, orden); p1, p2: paneles; lfc1, lfc2: log2FC con nombres = genes (de los dos G al menos).
# Devuelve list(panel = data.table(gene, origen, puesto1, puesto2, puesto_promedio, lfc1, lfc2),
#               signo_opuesto = genes sacados de la intersección, ranking = candidatos en orden (para el panel secundario)).
panel_rotacion <- function(l1, l2, p1, p2, lfc1, lfc2) {
  comun_G <- intersect(l1$gene, l2$gene)
  t <- data.table(gene = comun_G, puesto1 = l1$orden[match(comun_G, l1$gene)], puesto2 = l2$orden[match(comun_G, l2$gene)],
                  lfc1 = unname(lfc1[comun_G]), lfc2 = unname(lfc2[comun_G]))
  if (anyNA(t$lfc1) || anyNA(t$lfc2)) stop("panel_rotacion: faltan log2FC de genes de los dos G")
  t[, puesto_promedio := (puesto1 + puesto2) / 2][, mismo_signo := sign(lfc1) == sign(lfc2)]
  inter <- intersect(p1, p2)
  opuesto <- t[gene %in% inter & !mismo_signo, gene]
  objetivo <- min(length(p1), length(p2))
  ranking <- t[mismo_signo == TRUE][order(puesto_promedio, gene)]
  pan <- ranking[gene %in% inter][, origen := "intersección"]
  if (nrow(pan) < objetivo) {
    extra <- ranking[!(gene %in% pan$gene)]
    extra <- extra[seq_len(min(nrow(extra), objetivo - nrow(pan)))][, origen := "completado"]
    pan <- rbind(pan, extra)
  }
  pan <- pan[order(puesto_promedio, gene), .(gene, origen, puesto1, puesto2, puesto_promedio, lfc1, lfc2)]
  list(panel = pan, signo_opuesto = opuesto, ranking = ranking$gene)
}

# Panel secundario (§13.6, punto 3): los genes marcados del panel se reemplazan por los siguientes del ranking no marcados.
panel_secundario <- function(panel, ranking, marcados) {
  quedan <- setdiff(panel, marcados)
  sig <- setdiff(ranking, c(panel, marcados))
  c(quedan, head(sig, length(panel) - length(quedan)))
}

# Paso D (07/12, 11:19): el umbral más alto con sensibilidad >= sens_min (tumor si p >= umbral).
umbral_sensibilidad <- function(p, clase, sens_min = 0.95) {
  pt <- sort(p[clase == "tumor"], decreasing = TRUE)
  if (!length(pt)) stop("umbral_sensibilidad: sin tumores")
  pt[ceiling(sens_min * length(pt))]
}
metricas_clasificacion <- function(p, clase, umbral) {
  y <- clase == "tumor"; pred <- p >= umbral
  sens <- mean(pred[y]); esp <- mean(!pred[!y])
  c(auc = auc_rangos(p, clase), sensibilidad = sens, especificidad = esp, accuracy_balanceada = (sens + esp) / 2,
    brier = mean((p - y)^2))
}
# Jaccard esperado entre dos listas al azar de tamaños a y b sacadas de N genes (10/12, 11:06).
jaccard_azar <- function(a, b, N) { e <- a * b / N; e / (a + b - e) }


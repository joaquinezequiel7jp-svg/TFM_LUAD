# =============================================================================
# validar_funcion.R  (script 8; parte (a) escrita el 2026-12-11, 18:00, con aprobación del usuario de las 17:55)
# Validación funcional del objetivo 6 (diseno_analisis.md §15). Partes:
#   (a) --ranking: orden del GSEA de una cohorte (§15, decidido el 07/12, 11:34): estadístico de Wald con signo de la
#       PRUEBA COMÚN de DESeq2 pareado (~ paciente + condición; nula log2FC = 0, sin lfcThreshold, sin lfcShrink), con los
#       pares del conjunto de análisis y los genes que pasan el filtro de baja expresión de la cohorte (el mismo de S:
#       CPM >= 1 en >= 10 % de las muestras; son también el "fondo de genes analizados"). DESeq2 se mantiene para esto con
#       H1 (08/12, 20:43). Genes con estadístico NA (p. ej., todo cero en una condición) quedan fuera del orden y se cuentan.
#       --nucleos N usa DESeq2 en paralelo (SnowParam), que da exactamente el mismo resultado (--probar-deseq2, 08/12).
#       Retoma: si ya existe ranking_<cohorte>.rds en --salida con los mismos pares, no se vuelve a calcular.
#       Control (decisión del 11/12, 18:06, opción a): también el t moderado de limma-voom de la prueba común (treat con
#       lfc = 0, mismo diseño; segundos) y la correlación de Spearman entre los dos órdenes, con la fracción de genes con el
#       mismo signo. El orden del GSEA sigue siendo el Wald de DESeq2.
#   (b)+(c) --gsea (escrito el 2026-12-13, 13:30; orden = t de limma por decisión del usuario del 13/12, 13:11, opción a):
#       GSEA preranked por cohorte con clusterProfiler::GSEA (fgsea por dentro; semilla fija), rutas de 15 a 500 genes, BH,
#       tabla completa; colecciones Hallmark (principal) y Reactome (secundaria) de msigdbr (o un archivo con
#       --colecciones-archivo: columnas coleccion, termino, gen). Orden: --orden limma (por defecto; t moderado guardado en
#       ranking_<cohorte>.rds) o deseq2 (Wald). Identificadores Ensembl sin versión; si dos quedan iguales (p. ej., _PAR_Y),
#       se conserva el primero y se cuenta. Enriquecida = FDR < 0,05; coincidente = enriquecida en todas las cohortes dadas
#       con el mismo signo del NES (§15). Con --panel <tabla con columna gene> (R1_panel.tsv de una rotación): genes del panel
#       en el leading edge de las rutas enriquecidas y ORA del panel (enricher, fondo = genes que pasan el filtro de cada
#       cohorte, 15 a 500 genes, BH). Figuras (si fallan, se informa y sigue): mapa de enriquecimiento (pairwise_termsim +
#       emapplot, 25 rutas), árbol (agrupamiento de las rutas por genes compartidos, decidido el 13/12 antes de las 20:54; dibujado con hclust de Ward
#       sobre la similitud de pairwise_termsim desde las 23:58, porque treeplot no dejaba sacar las etiquetas; grupos en
#       tablas/G5_arbol_<coleccion>_<cohorte>.tsv) y gseaplot2 de las 3 rutas de mayor |NES| enriquecidas, por cohorte y colección.
#       Salidas en <salida>/gsea_<orden>/: gsea.txt; tablas/G1_<coleccion>_<cohorte>.tsv (tabla completa con tags, list_pct,
#       signal y leading edge en símbolos), G2_coincidentes_<coleccion>.tsv, G3_panel_leading_edge.tsv,
#       G4_ora_<coleccion>_<cohorte>.tsv; figuras/; sessionInfo_gsea.txt.
#   --vias (diseño aprobado el 2026-12-13, antes de las 20:54, "lo recomendado en las 3"; diseno_analisis.md §15): lee las tablas G1 de
#       <salida>/gsea_<orden>/ y los ranking_<cohorte>.rds. (Bloque 2) Rutas coincidentes de cada colección y leading edge de
#       consenso = genes en el leading edge en al menos ceiling(2/3 de las cohortes) (2 de 3). (Bloque 3, actividad 39)
#       Solapamiento con dirección entre todos los pares de rutas enriquecidas (por cohorte) y entre las coincidentes
#       (consenso): genes de cada leading edge, compartidos, % de A cubierto, % de B cubierto, Jaccard y coeficiente de
#       solapamiento (compartidos / tamaño de la más chica; Merico 2010). Ruta específica = su leading edge está contenido en
#       >= --contenida (0,8) en el de otra ruta más grande; general = contiene a otra; independiente = ninguna.
#       (Bloque 4) Con --paneles nombre=tabla (columna gene): P1 por panel y vía, genes del panel en el leading edge, % del
#       panel y comparación con paneles al azar de genes igual de diferenciales (por cada gen del panel, un gen al azar
#       dentro de +-100 puestos de |t| en la cohorte, sin genes del panel; --permutaciones 1000; p empírico y BH por panel,
#       cohorte y colección). P2 por gen del panel: vías (por cohorte y en el consenso), su tipo y la vía más específica.
#       (Bloque 5) P3 por par de paneles: Jaccard de genes y Jaccard de vías (Hallmark, leading edge de consenso de las
#       rutas coincidentes). Figuras: calor ruta x ruta del coeficiente de solapamiento (Hallmark, por cohorte y consenso) y
#       calor panel x vía (% del panel; Hallmark, consenso). Salidas en <salida>/gsea_<orden>/vias/: vias.txt;
#       tablas/V1_solapamiento_<coleccion>_<ambito>.tsv, V2_clasificacion_<coleccion>_<ambito>.tsv, P1_panel_via.tsv,
#       P2_genes_panel.tsv, P3_paneles.tsv, P4_calor_<coleccion>_consenso.tsv (la matriz del calor panel x vía: solo vías
#       con genes de algún panel); figuras/.
#   --control (aprobado el 2026-12-13, 12:31, con la parte 0 pedida por el usuario): control descriptivo, sin umbrales, de los
#       órdenes ya guardados (no vuelve a correr DESeq2). Lee todos los ranking_<cohorte>.rds de --salida, la matriz de conteos
#       de cada cohorte (--datos) y sus pares (--pares; se detiene si no son los del ranking). Expresión media de cada gen =
#       promedio de log2(CPM + 1) en las muestras de los pares (CPM con el total de la matriz). Quintiles = 5 grupos con la
#       misma cantidad de genes (Q1 = menor). Partes: 0 comparación entre cohortes (pares, genes, padj < 0,05 y padj NA en
#       cantidad y %, Spearman, mismo signo, Jaccard de los extremos); 1 padj NA por quintil de expresión (filtrado
#       independiente de DESeq2); 2 Spearman Wald–t de limma por quintil de expresión y por quintil de |Wald|; 3 Jaccard entre
#       los --extremo genes (por defecto 500, el tamaño máximo de ruta del GSEA) más altos y más bajos de cada orden;
#       4 genes con signo distinto (cantidad, %, medianas de |Wald| y |t|, por quintil; tabla completa); 5 figura Wald contra t.
#       Salidas en <salida>/control/: control_ranking.txt, tablas/CR0_comparacion.tsv, CR1_padj_na.tsv,
#       CR2_spearman_estratos.tsv, CR3_extremos.tsv, CR4_signo_distinto.tsv, control_<cohorte>.png, sessionInfo_control.txt.
# Salidas de (a) en --salida: ranking_<cohorte>.tsv (gene, log2FC, stat, p, padj, t_limma, log2FC_limma), ranking_<cohorte>.rds,
#   ranking_<cohorte>_histograma.png (control del orden pedido en §15), ranking_<cohorte>.txt, sessionInfo_ranking_<cohorte>.txt.
# Uso (desde TFM_LUAD):
#   Rscript scripts/validar_funcion.R --ranking --cohorte CPTAC-3 --datos ../datos_gdc \
#     --pares resultados/exploracion/informe/tablas/conjunto_analisis_pares.tsv --nucleos 4 --salida resultados/funcion
#   (Seo: --datos ../datos_seo/unidos y --pares con la lista de conjunto_seo.R)
#   Rscript scripts/validar_funcion.R --gsea --cohortes TCGA-LUAD CPTAC-3 Seo --orden limma --salida resultados/funcion \
#     [--panel resultados/seleccion/rotacion_Seo/R1_panel.tsv]
#   Rscript scripts/validar_funcion.R --vias --cohortes TCGA-LUAD CPTAC-3 Seo --orden limma --salida resultados/funcion \
#     --paneles TCGA=resultados/seleccion/cohorte_TCGA-LUAD/C7_panel_cohorte.tsv CPTAC=... Seo=... rot_Seo=.../R1_panel.tsv ...
#   Rscript scripts/validar_funcion.R --control --datos ../datos_gdc ../datos_seo/unidos \
#     --pares resultados/exploracion/informe/tablas/conjunto_analisis_pares.tsv [lista de Seo] --salida resultados/funcion
# Prueba: scripts/pruebas/probar_validar_funcion.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
source(file.path("scripts", "funciones_seleccion.R"))
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, defecto = NULL, multiple = FALSE) {
  i <- which(args == paste0("--", nombre)); if (!length(i)) return(defecto)
  fin <- i + 1; while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]; if (multiple) v else v[1]
}
aviso <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")
MODOS <- c("ranking", "control", "gsea", "vias")
modo <- MODOS[vapply(MODOS, function(m) paste0("--", m) %in% args, logical(1))]
if (length(modo) != 1) stop("Indicar un modo: ", paste0("--", MODOS, collapse = ", "), " (--gsea y --ora, por escribir).", call. = FALSE)
co <- leer_opcion("cohorte"); dirs <- leer_opcion("datos", multiple = TRUE); fp <- leer_opcion("pares", multiple = TRUE); sal <- leer_opcion("salida")
nuc <- suppressWarnings(as.integer(leer_opcion("nucleos", "1")))
if (modo == "ranking" && (is.null(co) || is.null(dirs) || is.null(fp) || is.null(sal))) stop("Faltan --cohorte, --datos, --pares o --salida", call. = FALSE)
if (modo == "control" && (is.null(dirs) || is.null(fp) || is.null(sal))) stop("Faltan --datos, --pares o --salida", call. = FALSE)
if (modo %in% c("gsea", "vias") && (is.null(leer_opcion("cohortes")) || is.null(sal))) stop("Faltan --cohortes o --salida", call. = FALSE)
if (is.na(nuc) || nuc < 1) stop("--nucleos tiene que ser un entero >= 1", call. = FALSE)
dir.create(sal, recursive = TRUE, showWarnings = FALSE)

if (modo == "ranking") {
  f_rds <- file.path(dirs, paste0("conteos_", co, ".rds")); f_rds <- f_rds[file.exists(f_rds)]
  if (!length(f_rds)) stop("No encuentro conteos_", co, ".rds en ", paste(dirs, collapse = ", "), call. = FALSE)
  x <- readRDS(f_rds[1]); if (is.null(x$conteos)) stop(f_rds[1], " no tiene $conteos", call. = FALSE)
  pares <- rbindlist(lapply(fp, fread, colClasses = "character"), use.names = TRUE, fill = TRUE)[cohorte == co]
  if (!nrow(pares)) stop("No hay pares de ", co, " en ", paste(fp, collapse = ", "), call. = FALSE)
  arch <- c(pares$archivo_tumor, pares$archivo_normal)
  falta <- setdiff(arch, colnames(x$conteos))
  if (length(falta)) stop(co, ": ", length(falta), " archivos de la lista de pares no están en la matriz", call. = FALSE)
  paciente <- c(pares$paciente, pares$paciente); condicion <- rep(c("tumor", "normal"), each = nrow(pares))
  firma <- sort(paste(pares$paciente, pares$archivo_tumor, pares$archivo_normal))
  f_out <- file.path(sal, paste0("ranking_", co, ".rds"))
  if (file.exists(f_out) && identical(readRDS(f_out)$firma_pares, firma)) {
    aviso("%s: ya existe %s con los mismos pares; no se recalcula", co, f_out); quit(save = "no", status = 0)
  }
  cont <- x$conteos[, arch, drop = FALSE]
  keep <- filtrar_baja_expresion(cont)
  aviso("%s: DESeq2 pareado, prueba común (%d pares, %d genes que pasan el filtro de %d; %d núcleo(s))", co, nrow(pares), sum(keep), nrow(cont), nuc)
  t0 <- proc.time()[["elapsed"]]
  de <- de_pareada(cont[keep, , drop = FALSE], paciente, condicion, lfc = 0, ajuste = if (nuc > 1) "paralelo" else "actual", nucleos = nuc)
  seg <- proc.time()[["elapsed"]] - t0
  de[, pasa := NULL]
  aviso("%s: control con limma-voom (t moderado de la prueba común)", co)
  li <- de_pareada_alternativa(cont[keep, , drop = FALSE], paciente, condicion, "limma_voom", lfc = 0)
  de[li, on = "gene", `:=`(t_limma = i.stat, log2FC_limma = i.log2FC)]
  n_na <- sum(is.na(de$stat))
  rk <- de[!is.na(stat)][order(-stat, gene)]
  fwrite(rk, file.path(sal, paste0("ranking_", co, ".tsv")), sep = "\t")
  saveRDS(list(cohorte = co, ranking = rk, sin_estadistico = de[is.na(stat), gene], fondo = rownames(cont)[keep], firma_pares = firma,
               segundos = seg, version = "2026-12-11"), f_out)
  png(file.path(sal, paste0("ranking_", co, "_histograma.png")), width = 1400, height = 1000, res = 130)
  hist(rk$stat, breaks = 100, main = sprintf("%s: estadístico de Wald (prueba común, %d genes)", co, nrow(rk)), xlab = "Wald (tumor contra normal)", ylab = "genes")
  dev.off()
  ok_ctl <- !is.na(rk$t_limma)
  rho <- if (sum(ok_ctl) > 2) cor(rk$stat[ok_ctl], rk$t_limma[ok_ctl], method = "spearman") else NA_real_
  res <- data.table(cohorte = co, pares = nrow(pares), genes_matriz = nrow(cont), genes_filtro = sum(keep), genes_en_orden = nrow(rk),
                    sin_estadistico = n_na, infinitos = sum(!is.finite(rk$stat)), positivos = sum(rk$stat > 0), negativos = sum(rk$stat < 0),
                    padj_menor_0_05 = sum(rk$padj < 0.05, na.rm = TRUE), minimo = round(min(rk$stat), 2), maximo = round(max(rk$stat), 2),
                    segundos = round(seg, 1), nucleos = nuc,
                    spearman_deseq2_limma = round(rho, 4), mismo_signo_deseq2_limma = round(mean(sign(rk$stat[ok_ctl]) == sign(rk$t_limma[ok_ctl])), 4))
  o <- options(width = 10000)
  writeLines(c(sprintf("Orden del GSEA (§15): Wald de la prueba común de DESeq2 pareado, %s, %s", co, format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Resumen (spearman_deseq2_limma: correlación entre el Wald de DESeq2 y el t moderado de limma-voom, control del 11/12):",
               capture.output(print(res)), "",
               "Primeros 15 (más altos en el tumor) y últimos 15 [ranking_<cohorte>.tsv; histograma en ranking_<cohorte>_histograma.png]:",
               capture.output(print(head(rk, 15))), capture.output(print(tail(rk, 15)))),
             file.path(sal, paste0("ranking_", co, ".txt")))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(sal, paste0("sessionInfo_ranking_", co, ".txt")))
  aviso("Listo (%.0f s). Informe en %s", seg, file.path(sal, paste0("ranking_", co, ".txt")))
}

if (modo == "control") {
  ext <- suppressWarnings(as.integer(leer_opcion("extremo", "500")))
  if (is.na(ext) || ext < 10) stop("--extremo tiene que ser un entero >= 10", call. = FALSE)
  f_rk <- sort(list.files(sal, pattern = "^ranking_.*\\.rds$", full.names = TRUE))
  if (!length(f_rk)) stop("No hay ranking_<cohorte>.rds en ", sal, call. = FALSE)
  pares_todos <- rbindlist(lapply(fp, fread, colClasses = "character"), use.names = TRUE, fill = TRUE)
  dc <- file.path(sal, "control"); dir.create(file.path(dc, "tablas"), recursive = TRUE, showWarnings = FALSE)
  quintil <- function(x) as.integer(ceiling(5 * frank(x, ties.method = "first") / length(x)))
  spear <- function(a, b) if (length(a) > 2) suppressWarnings(cor(a, b, method = "spearman")) else NA_real_
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  T0 <- list(); T1 <- list(); T2 <- list(); T3 <- list(); T4 <- list(); lineas <- character()
  for (f in f_rk) {
    x <- readRDS(f); co <- x$cohorte; rk <- copy(x$ranking)
    aviso("control del orden: %s", co)
    pp <- pares_todos[cohorte == co]
    if (!nrow(pp)) stop("No hay pares de ", co, " en --pares (hay ranking guardado de esa cohorte)", call. = FALSE)
    if (!identical(sort(paste(pp$paciente, pp$archivo_tumor, pp$archivo_normal)), x$firma_pares))
      stop(co, ": los pares de --pares no son los del ranking guardado", call. = FALSE)
    f_c <- file.path(dirs, paste0("conteos_", co, ".rds")); f_c <- f_c[file.exists(f_c)]
    if (!length(f_c)) stop("No encuentro conteos_", co, ".rds en ", paste(dirs, collapse = ", "), call. = FALSE)
    m <- readRDS(f_c[1])$conteos[, c(pp$archivo_tumor, pp$archivo_normal), drop = FALSE]
    lib <- colSums(m)
    rk[, expresion := rowMeans(log2(t(t(m[gene, , drop = FALSE]) / lib) * 1e6 + 1))]
    rm(m)
    rk[, `:=`(q_expr = quintil(expresion), q_wald = quintil(abs(stat)))]
    ok <- !is.na(rk$t_limma); r2 <- rk[ok]; n <- nrow(rk)
    t1 <- rk[, .(genes = .N, padj_na = sum(is.na(padj)), pct_padj_na = round(100 * mean(is.na(padj)), 1),
                 expresion_min = round(min(expresion), 2), expresion_max = round(max(expresion), 2)), keyby = .(quintil_expresion = q_expr)]
    t2 <- rbind(r2[, .(estrato = "expresion", genes = .N, spearman = round(spear(stat, t_limma), 4)), keyby = .(quintil = q_expr)],
                r2[, .(estrato = "abs_wald", genes = .N, spearman = round(spear(stat, t_limma), 4)), keyby = .(quintil = q_wald)])
    e <- min(ext, floor(nrow(r2) / 2))
    arr_d <- r2[order(-stat)][seq_len(e), gene]; arr_l <- r2[order(-t_limma)][seq_len(e), gene]
    aba_d <- r2[order(stat)][seq_len(e), gene];  aba_l <- r2[order(t_limma)][seq_len(e), gene]
    t3 <- data.table(extremo = c("arriba", "abajo"), genes_por_extremo = e,
                     en_comun = c(length(intersect(arr_d, arr_l)), length(intersect(aba_d, aba_l))),
                     jaccard = round(c(jac(arr_d, arr_l), jac(aba_d, aba_l)), 4))
    sd_ <- r2[sign(stat) != sign(t_limma)]
    t4 <- sd_[, .(gene, stat, t_limma, padj, expresion = round(expresion, 3), quintil_expresion = q_expr)]
    t4r <- data.table(genes_signo_distinto = nrow(sd_), pct = round(100 * nrow(sd_) / nrow(r2), 2),
                      mediana_abs_wald = round(median(abs(sd_$stat)), 3), mediana_abs_t = round(median(abs(sd_$t_limma)), 3),
                      maximo_abs_wald = round(max(c(0, abs(sd_$stat))), 3))
    t4q <- sd_[, .(genes = .N), keyby = .(quintil_expresion = q_expr)]
    n05 <- sum(rk$padj < 0.05, na.rm = TRUE)
    T0[[co]] <- data.table(cohorte = co, pares = length(x$firma_pares), genes_en_orden = n,
                           padj_menor_0_05 = n05, pct_padj_menor_0_05 = round(100 * n05 / n, 1),
                           padj_na = sum(is.na(rk$padj)), pct_padj_na = round(100 * mean(is.na(rk$padj)), 1),
                           spearman = round(spear(r2$stat, r2$t_limma), 4), mismo_signo = round(mean(sign(r2$stat) == sign(r2$t_limma)), 4),
                           genes_por_extremo = e, jaccard_arriba = t3$jaccard[1], jaccard_abajo = t3$jaccard[2])
    T1[[co]] <- cbind(cohorte = co, t1); T2[[co]] <- cbind(cohorte = co, t2); T3[[co]] <- cbind(cohorte = co, t3); T4[[co]] <- cbind(cohorte = rep(co, nrow(t4)), t4)
    png(file.path(dc, paste0("control_", co, ".png")), width = 1400, height = 1200, res = 130)
    cols <- c("#d7191c", "#fdae61", "#bdbdbd", "#abd9e9", "#2c7bb6")
    plot(r2$stat, r2$t_limma, pch = 16, cex = 0.3, col = adjustcolor(cols[r2$q_expr], 0.5), xlab = "Wald (DESeq2)",
         ylab = "t moderado (limma-voom)", main = sprintf("%s: Wald contra t de limma (color = quintil de expresión media)", co))
    abline(h = 0, v = 0, col = "grey60")
    legend("topleft", legend = c("Q1 (menor)", "Q2", "Q3", "Q4", "Q5 (mayor)"), col = cols, pch = 16, bty = "n")
    dev.off()
    o <- options(width = 10000)
    lineas <- c(lineas, "", sprintf("== %s (expresión = media de log2(CPM + 1) en las muestras de los pares; Q1 = menor) ==", co),
                "1. padj NA por quintil de expresión [tablas/CR1_padj_na.tsv]:", capture.output(print(t1)),
                "2. Spearman entre el Wald y el t de limma, por quintil de expresión y por quintil de |Wald| [tablas/CR2_spearman_estratos.tsv]:",
                capture.output(print(t2)),
                sprintf("3. Extremos: los %d genes más altos (arriba) y más bajos (abajo) de cada orden [tablas/CR3_extremos.tsv]:", e),
                capture.output(print(t3)),
                "4. Genes con signo distinto entre los dos órdenes [tabla completa en tablas/CR4_signo_distinto.tsv]:", capture.output(print(t4r)),
                "   por quintil de expresión:", capture.output(print(t4q)),
                sprintf("5. Figura: control/control_%s.png", co))
    options(o)
  }
  t0 <- rbindlist(T0)
  fwrite(t0, file.path(dc, "tablas", "CR0_comparacion.tsv"), sep = "\t")
  fwrite(rbindlist(T1), file.path(dc, "tablas", "CR1_padj_na.tsv"), sep = "\t")
  fwrite(rbindlist(T2), file.path(dc, "tablas", "CR2_spearman_estratos.tsv"), sep = "\t")
  fwrite(rbindlist(T3), file.path(dc, "tablas", "CR3_extremos.tsv"), sep = "\t")
  fwrite(rbindlist(T4), file.path(dc, "tablas", "CR4_signo_distinto.tsv"), sep = "\t")
  o <- options(width = 10000)
  writeLines(c(sprintf("Control del orden del GSEA (§15; aprobado el 13/12, 12:31): %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Descriptivo, sin umbrales. Órdenes: Wald de DESeq2 (el del GSEA) y t moderado de limma-voom (control).",
               "0. Comparación entre las cohortes con ranking guardado [tablas/CR0_comparacion.tsv] (porcentajes sobre los genes en el orden):",
               capture.output(print(t0)), lineas), file.path(dc, "control_ranking.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(dc, "sessionInfo_control.txt"))
  aviso("Listo. Informe en %s", file.path(dc, "control_ranking.txt"))
}

# Árbol (13/12, decisión "a)" de las 23:58; reemplaza a treeplot, que en la versión instalada de enrichplot no acepta los
# parámetros para sacar las etiquetas de grupo): agrupamiento jerárquico (hclust, Ward, "ward.D") sobre 1 - similitud entre
# rutas de pairwise_termsim (Jaccard entre los leading edges), que es el mismo cálculo que hace treeplot por dentro; 5 grupos
# (cutree) coloreados; sin prefijos HALLMARK_/REACTOME_. La asignación de cada ruta a su grupo se guarda en una tabla.
dibujar_arbol <- function(gs, terminos, archivo, titulo, tabla) {
  S <- as.matrix(gs@termsim); t_ok <- intersect(terminos, intersect(rownames(S), colnames(S)))
  n <- length(t_ok); if (n < 2) return("menos de 2 rutas con similitud")
  S <- S[t_ok, t_ok, drop = FALSE]; S[is.na(S)] <- t(S)[is.na(S)]; S[is.na(S)] <- 0; diag(S) <- 1
  nombres <- sub("^(HALLMARK|REACTOME)_", "", t_ok); dimnames(S) <- list(nombres, nombres)
  hc <- stats::hclust(stats::as.dist(1 - S), method = "ward.D")
  k <- max(1, min(5, n - 1)); grupo <- stats::cutree(hc, k = k)
  fwrite(data.table(ruta = t_ok, nombre = nombres, grupo = unname(grupo[nombres]), orden_en_el_arbol = match(nombres, hc$labels[hc$order])),
         tabla, sep = "\t")
  colores <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")
  den <- stats::dendrapply(stats::as.dendrogram(hc), function(nd) {
    if (stats::is.leaf(nd)) attr(nd, "nodePar") <- list(pch = NA, lab.col = colores[grupo[attr(nd, "label")]], lab.cex = 0.7); nd })
  tryCatch({ png(archivo, width = 1800, height = max(900, 300 + 40 * n), res = 130); op <- par(mar = c(4, 1, 3, 24))
    plot(den, horiz = TRUE, main = titulo, xlab = "Altura (Ward sobre 1 - similitud de Jaccard)", cex.main = 0.9)
    par(op); dev.off(); sprintf("ok (hclust Ward, %d rutas, %d grupos)", n, k) },
    error = function(e) { try(dev.off(), silent = TRUE); conditionMessage(e) })
}
# Calor panel x vía (13/12, mismo arreglo): solo las vías con algún gen de algún panel, sin dendrogramas, con el % escrito en
# cada celda; la matriz dibujada se guarda como tabla para que se pueda ver por script.
dibujar_calor <- function(M, archivo, titulo) {
  M <- M[rowSums(M > 0, na.rm = TRUE) > 0, , drop = FALSE]
  if (!nrow(M)) return("sin vías con genes de los paneles")
  alto <- max(700, 140 + 70 * nrow(M)); ancho <- max(1000, 500 + 160 * ncol(M))
  png(archivo, width = ancho, height = alto, res = 130)
  op <- par(mar = c(6, 22, 4, 2))
  image(seq_len(ncol(M)), seq_len(nrow(M)), t(M), col = colorRampPalette(c("white", "#d7191c"))(50), zlim = c(0, 100),
        axes = FALSE, xlab = "", ylab = "", main = titulo, cex.main = 0.9)
  axis(1, at = seq_len(ncol(M)), labels = colnames(M), las = 2, tick = FALSE)
  axis(2, at = seq_len(nrow(M)), labels = sub("^(HALLMARK|REACTOME)_", "", rownames(M)), las = 1, tick = FALSE, cex.axis = 0.8)
  text(rep(seq_len(ncol(M)), each = nrow(M)), rep(seq_len(nrow(M)), ncol(M)), sprintf("%.1f %%", M), cex = 0.8)
  par(op); dev.off(); "ok"
}

if (modo == "gsea") {
  for (p in c("clusterProfiler", "enrichplot", "ggplot2")) if (!requireNamespace(p, quietly = TRUE)) stop("Falta el paquete ", p, call. = FALSE)
  coh <- leer_opcion("cohortes", multiple = TRUE); orden <- leer_opcion("orden", "limma")
  if (!orden %in% c("limma", "deseq2")) stop("--orden tiene que ser limma o deseq2", call. = FALSE)
  f_panel <- leer_opcion("panel"); f_col <- leer_opcion("colecciones-archivo")
  semilla <- suppressWarnings(as.integer(leer_opcion("semilla", "20261207")))
  dg <- file.path(sal, paste0("gsea_", orden)); dir.create(file.path(dg, "tablas"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dg, "figuras"), showWarnings = FALSE)
  sin_version <- function(x) sub("\\..*$", "", x)
  # Colecciones: data.table(coleccion, termino, gen, simbolo)
  if (!is.null(f_col)) {
    COL <- fread(f_col, colClasses = "character")
    if (!all(c("coleccion", "termino", "gen") %in% names(COL))) stop(f_col, " necesita las columnas coleccion, termino y gen", call. = FALSE)
    if (!"simbolo" %in% names(COL)) COL[, simbolo := gen]
    fuente_col <- paste("archivo", f_col)
  } else {
    if (!requireNamespace("msigdbr", quietly = TRUE)) stop("Falta el paquete msigdbr", call. = FALSE)
    leer_msig <- function(col, sub = NULL) {
      fm <- names(formals(msigdbr::msigdbr))
      x <- if ("collection" %in% fm) msigdbr::msigdbr(species = "Homo sapiens", collection = col, subcollection = sub) else
             msigdbr::msigdbr(species = "Homo sapiens", category = col, subcategory = sub)
      x <- as.data.table(x)
      ce <- intersect(c("ensembl_gene", "db_ensembl_gene"), names(x))[1]; cs <- intersect(c("gene_symbol", "db_gene_symbol"), names(x))[1]
      if (is.na(ce) || is.na(cs)) stop("msigdbr no trae columnas de Ensembl y símbolo (columnas: ", paste(names(x), collapse = ", "), ")", call. = FALSE)
      unique(data.table(termino = x$gs_name, gen = x[[ce]], simbolo = x[[cs]])[!is.na(gen) & gen != ""])
    }
    COL <- rbind(cbind(coleccion = "Hallmark", leer_msig("H")), cbind(coleccion = "Reactome", leer_msig("C2", "CP:REACTOME")))
    fuente_col <- sprintf("msigdbr %s (Homo sapiens): Hallmark (H) y Reactome (C2, CP:REACTOME)", as.character(packageVersion("msigdbr")))
  }
  simbolo_de <- unique(COL[, .(gen, simbolo)])[!duplicated(gen)]
  a_simbolos <- function(x) vapply(strsplit(x, "/", fixed = TRUE), function(g) paste(simbolo_de$simbolo[match(g, simbolo_de$gen)], collapse = "/"), character(1))
  panel <- NULL
  if (!is.null(f_panel)) { tp <- fread(f_panel, colClasses = "character")
    if (!"gene" %in% names(tp)) stop(f_panel, " necesita la columna gene", call. = FALSE)
    panel <- unique(sin_version(tp$gene)) }
  RES <- list(); ORA <- list(); RESUMEN <- list(); LE <- list(); figs <- character(); lineas <- character()
  for (co in coh) {
    f_rk <- file.path(sal, paste0("ranking_", co, ".rds")); if (!file.exists(f_rk)) stop("No existe ", f_rk, " (correr antes --ranking)", call. = FALSE)
    x <- readRDS(f_rk); rk <- copy(x$ranking)
    v <- if (orden == "limma") rk$t_limma else rk$stat
    ok <- is.finite(v); ids <- sin_version(rk$gene[ok]); v <- v[ok]
    dup <- duplicated(ids); n_dup <- sum(dup); ids <- ids[!dup]; v <- v[!dup]
    gl <- sort(setNames(v, ids), decreasing = TRUE)
    fondo <- unique(sin_version(x$fondo))
    aviso("GSEA %s: %d genes en el orden (%s; %d sin valor, %d identificadores repetidos sin versión)", co, length(gl), orden, sum(!ok), n_dup)
    for (cl in unique(COL$coleccion)) {
      t2g <- as.data.frame(COL[coleccion == cl, .(termino, gen)])
      set.seed(semilla)
      g <- suppressWarnings(clusterProfiler::GSEA(gl, TERM2GENE = t2g, minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1,
                                                  pAdjustMethod = "BH", eps = 0, seed = TRUE, by = "fgsea", verbose = FALSE))
      tab <- as.data.table(as.data.frame(g))
      if (nrow(tab)) {
        le <- tstrsplit(tab$leading_edge, ", ", fixed = TRUE)
        tab[, `:=`(tags = as.numeric(gsub("[^0-9.]", "", le[[1]])), list_pct = as.numeric(gsub("[^0-9.]", "", le[[2]])),
                   signal = as.numeric(gsub("[^0-9.]", "", le[[3]])), core_simbolos = a_simbolos(core_enrichment))]
        tab <- tab[order(p.adjust, -abs(NES))]
      }
      tab <- cbind(cohorte = rep(co, nrow(tab)), coleccion = rep(cl, nrow(tab)), tab)
      fwrite(tab, file.path(dg, "tablas", sprintf("G1_%s_%s.tsv", cl, co)), sep = "\t")
      RES[[paste(co, cl)]] <- tab
      enr <- tab[p.adjust < 0.05]
      RESUMEN[[paste(co, cl)]] <- data.table(cohorte = co, coleccion = cl, rutas_probadas = nrow(tab), enriquecidas = nrow(enr),
                                             arriba_en_tumor = sum(enr$NES > 0), abajo_en_tumor = sum(enr$NES < 0))
      if (nrow(enr)) {
        top <- head(enr[order(-abs(NES))], 3)$ID
        r <- tryCatch({ png(file.path(dg, "figuras", sprintf("curvas_%s_%s.png", cl, co)), width = 1600, height = 1200, res = 130)
          print(enrichplot::gseaplot2(g, geneSetID = top, title = sprintf("%s, %s: 3 rutas de mayor |NES|", co, cl))); dev.off(); "ok" },
          error = function(e) { try(dev.off(), silent = TRUE); conditionMessage(e) })
        figs <- c(figs, sprintf("curvas %s %s: %s", cl, co, r))
        if (nrow(enr) >= 2) {
          gs <- NULL
          r <- tryCatch({ gs <- enrichplot::pairwise_termsim(g)
            png(file.path(dg, "figuras", sprintf("mapa_%s_%s.png", cl, co)), width = 1600, height = 1400, res = 130)
            print(enrichplot::emapplot(gs, showCategory = min(25, nrow(enr))) + ggplot2::ggtitle(sprintf("%s, %s: mapa de enriquecimiento", co, cl)))
            dev.off(); "ok" }, error = function(e) { try(dev.off(), silent = TRUE); conditionMessage(e) })
          figs <- c(figs, sprintf("mapa %s %s: %s", cl, co, r))
          r <- if (is.null(gs)) "sin similitud entre rutas (falló pairwise_termsim)" else dibujar_arbol(gs, head(enr$Description[order(enr$p.adjust)], 30),
                 file.path(dg, "figuras", sprintf("arbol_%s_%s.png", cl, co)), sprintf("%s, %s: árbol de rutas por genes compartidos", co, cl),
                 file.path(dg, "tablas", sprintf("G5_arbol_%s_%s.tsv", cl, co)))
          figs <- c(figs, sprintf("árbol %s %s: %s", cl, co, r))
        }
        if (!is.null(panel)) {
          LE[[paste(co, cl)]] <- enr[, .(cohorte = co, coleccion = cl, ID, NES, p.adjust,
                                          genes_panel_en_leading_edge = vapply(strsplit(core_enrichment, "/", fixed = TRUE),
                                            function(gg) paste(simbolo_de$simbolo[match(intersect(gg, panel), simbolo_de$gen)], collapse = "/"), character(1)))][genes_panel_en_leading_edge != ""]
        }
      }
      if (!is.null(panel)) {
        o <- suppressWarnings(clusterProfiler::enricher(intersect(panel, fondo), universe = fondo, TERM2GENE = t2g, minGSSize = 15, maxGSSize = 500,
                                                        pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH"))
        to <- if (is.null(o)) data.table() else as.data.table(as.data.frame(o))
        if (nrow(to)) to[, genes_simbolos := a_simbolos(geneID)]
        to <- cbind(cohorte = rep(co, nrow(to)), coleccion = rep(cl, nrow(to)), to)
        fwrite(to, file.path(dg, "tablas", sprintf("G4_ora_%s_%s.tsv", cl, co)), sep = "\t")
        ORA[[paste(co, cl)]] <- to
      }
    }
  }
  resumen <- rbindlist(RESUMEN)
  COINC <- list()
  for (cl in unique(COL$coleccion)) {
    tt <- rbindlist(RES[grepl(paste0(" ", cl, "$"), names(RES))], fill = TRUE)
    if (!nrow(tt)) next
    w <- tt[, .(cohortes_enriquecidas = sum(p.adjust < 0.05), signos = paste(sort(unique(sign(NES[p.adjust < 0.05]))), collapse = ","),
                NES = paste(sprintf("%s=%.2f", cohorte, NES), collapse = "; "), FDR = paste(sprintf("%s=%.2g", cohorte, p.adjust), collapse = "; ")),
            by = .(ID)]
    cc <- w[cohortes_enriquecidas == length(coh) & signos %in% c("-1", "1")][order(signos, ID)]
    cc[, direccion := ifelse(signos == "1", "arriba en el tumor", "abajo en el tumor")][, signos := NULL]
    cc <- cbind(coleccion = rep(cl, nrow(cc)), cc)
    fwrite(cc, file.path(dg, "tablas", sprintf("G2_coincidentes_%s.tsv", cl)), sep = "\t")
    COINC[[cl]] <- cc
  }
  le_tab <- rbindlist(LE, fill = TRUE); if (!is.null(panel)) fwrite(le_tab, file.path(dg, "tablas", "G3_panel_leading_edge.tsv"), sep = "\t")
  o <- options(width = 10000)
  top_txt <- unlist(lapply(names(RES), function(k) { t <- RES[[k]][p.adjust < 0.05]
    if (!nrow(t)) return(c(sprintf("  %s: ninguna ruta con FDR < 0,05", k)))
    c(sprintf("  %s: 10 enriquecidas de mayor |NES| [tablas/G1_*]:", k),
      capture.output(print(head(t[order(-abs(NES)), .(ID, setSize, NES, p.adjust, tags, list_pct, signal)], 10)))) }))
  writeLines(c(sprintf("GSEA preranked (§15), orden = %s, %s", if (orden == "limma") "t moderado de limma-voom (decisión del 13/12)" else "Wald de DESeq2",
                       format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Colecciones: %s. Rutas de 15 a 500 genes; BH; enriquecida = FDR < 0,05; semilla %d.", fuente_col, semilla),
               "", "Resumen por cohorte y colección:", capture.output(print(resumen)), "",
               sprintf("Rutas coincidentes (enriquecidas en las %d cohortes con el mismo signo del NES) [tablas/G2_coincidentes_<coleccion>.tsv]:", length(coh)),
               unlist(lapply(names(COINC), function(cl) c(sprintf("  %s: %d", cl, nrow(COINC[[cl]])),
                                                       if (nrow(COINC[[cl]])) capture.output(print(COINC[[cl]][, .(ID, direccion, NES)]))))),
               "", "Rutas enriquecidas por cohorte:", top_txt, "",
               if (is.null(panel)) "Panel: no se dio --panel (sin leading edge del panel ni ORA)." else
                 c(sprintf("Panel (%s): %d genes.", f_panel, length(panel)),
                   "Genes del panel en el leading edge de rutas enriquecidas [tablas/G3_panel_leading_edge.tsv]:", capture.output(print(le_tab)),
                   "ORA del panel (FDR < 0,05) [tablas/G4_ora_*]:",
                   unlist(lapply(names(ORA), function(k) { t <- ORA[[k]]; if (!nrow(t)) return(sprintf("  %s: sin rutas evaluables", k))
                     t <- t[p.adjust < 0.05]; if (!nrow(t)) return(sprintf("  %s: ninguna ruta con FDR < 0,05", k))
                     c(sprintf("  %s:", k), capture.output(print(t[, .(ID, GeneRatio, BgRatio, p.adjust, genes_simbolos)]))) }))),
               "", "Figuras [figuras/]:", if (length(figs)) paste0("  ", figs) else "  ninguna (sin rutas enriquecidas)"),
             file.path(dg, "gsea.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(dg, "sessionInfo_gsea.txt"))
  aviso("Listo. Informe en %s", file.path(dg, "gsea.txt"))
}

if (modo == "vias") {
  coh <- leer_opcion("cohortes", multiple = TRUE); orden <- leer_opcion("orden", "limma")
  dg <- file.path(sal, paste0("gsea_", orden)); dv <- file.path(dg, "vias")
  dir.create(file.path(dv, "tablas"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(dv, "figuras"), showWarnings = FALSE)
  corte <- suppressWarnings(as.numeric(leer_opcion("contenida", "0.8"))); B <- suppressWarnings(as.integer(leer_opcion("permutaciones", "1000")))
  ventana <- 100L; semilla <- suppressWarnings(as.integer(leer_opcion("semilla", "20261207")))
  if (is.na(corte) || corte <= 0 || corte > 1) stop("--contenida tiene que estar entre 0 y 1", call. = FALSE)
  if (is.na(B) || B < 10) stop("--permutaciones tiene que ser un entero >= 10", call. = FALSE)
  sin_version <- function(x) sub("\\..*$", "", x)
  f_g1 <- list.files(file.path(dg, "tablas"), pattern = "^G1_.*\\.tsv$", full.names = TRUE)
  if (!length(f_g1)) stop("No hay tablas G1 en ", file.path(dg, "tablas"), " (correr antes --gsea)", call. = FALSE)
  G1 <- rbindlist(lapply(f_g1, fread, colClasses = c(core_enrichment = "character")), fill = TRUE)[cohorte %in% coh]
  falta <- setdiff(coh, unique(G1$cohorte)); if (length(falta)) stop("Sin tablas G1 de: ", paste(falta, collapse = ", "), call. = FALSE)
  cols <- unique(G1$coleccion)
  genes_de <- function(x) if (is.na(x) || x == "") character() else strsplit(x, "/", fixed = TRUE)[[1]]
  # símbolos (de core_enrichment y core_simbolos)
  simb <- unique(rbindlist(lapply(seq_len(nrow(G1)), function(i) { g <- genes_de(G1$core_enrichment[i]); s <- genes_de(G1$core_simbolos[i])
    if (length(g) == length(s)) data.table(gen = g, simbolo = s) else NULL })))[!duplicated(gen)]
  a_simb <- function(g) { s <- simb$simbolo[match(g, simb$gen)]; ifelse(is.na(s) | s == "NA", g, s) }
  # leading edges por ámbito: cada cohorte (enriquecidas) y "consenso" (coincidentes, LE en >= k cohortes)
  k_cons <- ceiling(2 * length(coh) / 3)
  LEs <- list()   # LEs[[coleccion]][[ambito]] = lista nombrada ruta -> genes
  COINC <- list()
  for (cl in cols) {
    g <- G1[coleccion == cl]
    LEs[[cl]] <- list()
    for (co in coh) { e <- g[cohorte == co & p.adjust < 0.05]; LEs[[cl]][[co]] <- setNames(lapply(e$core_enrichment, genes_de), e$ID) }
    w <- g[, .(n_enr = sum(p.adjust < 0.05), signos = length(unique(sign(NES[p.adjust < 0.05])))), by = ID][n_enr == length(coh) & signos == 1]
    COINC[[cl]] <- w$ID
    LEs[[cl]][["consenso"]] <- setNames(lapply(w$ID, function(id) { gg <- unlist(lapply(g[ID == id & p.adjust < 0.05, core_enrichment], genes_de))
      tb <- table(gg); names(tb)[tb >= k_cons] }), w$ID)
  }
  # Bloque 3: solapamiento y clasificación
  CLASIF <- list(); resumen_v <- list()
  for (cl in cols) for (amb in names(LEs[[cl]])) {
    le <- LEs[[cl]][[amb]]; le <- le[lengths(le) > 0]; rutas <- names(le); n <- length(rutas)
    pares <- if (n >= 2) CJ(a = seq_len(n), b = seq_len(n))[a < b] else data.table(a = integer(), b = integer())
    v1 <- pares[, { A <- le[[a]]; Bb <- le[[b]]; i <- length(intersect(A, Bb))
      .(ruta_a = rutas[a], ruta_b = rutas[b], genes_a = length(A), genes_b = length(Bb), compartidos = i,
        pct_a_cubierto = round(100 * i / length(A), 1), pct_b_cubierto = round(100 * i / length(Bb), 1),
        jaccard = round(i / length(union(A, Bb)), 3), coef_solapamiento = round(i / min(length(A), length(Bb)), 3)) }, by = .(a, b)][, `:=`(a = NULL, b = NULL)]
    fwrite(v1[order(-coef_solapamiento)], file.path(dv, "tablas", sprintf("V1_solapamiento_%s_%s.tsv", cl, amb)), sep = "\t")
    # A contenida en B: >= corte de A en B y B más grande
    cont <- rbind(v1[pct_a_cubierto >= 100 * corte & genes_b > genes_a, .(especifica = ruta_a, general = ruta_b)],
                  v1[pct_b_cubierto >= 100 * corte & genes_a > genes_b, .(especifica = ruta_b, general = ruta_a)])
    v2 <- data.table(ruta = rutas, genes_leading_edge = lengths(le))
    v2[, contenida_en := vapply(ruta, function(r) paste(cont[especifica == r, general], collapse = "; "), "")]
    v2[, contiene := vapply(ruta, function(r) paste(cont[general == r, especifica], collapse = "; "), "")]
    v2[, tipo := fifelse(contenida_en != "", "específica", fifelse(contiene != "", "general", "independiente"))]
    v2 <- cbind(coleccion = rep(cl, nrow(v2)), ambito = rep(amb, nrow(v2)), v2)
    fwrite(v2, file.path(dv, "tablas", sprintf("V2_clasificacion_%s_%s.tsv", cl, amb)), sep = "\t")
    CLASIF[[paste(cl, amb)]] <- v2
    resumen_v[[paste(cl, amb)]] <- data.table(coleccion = cl, ambito = amb, rutas = n, pares = nrow(v1),
                                              especificas = sum(v2$tipo == "específica"), generales = sum(v2$tipo == "general"), independientes = sum(v2$tipo == "independiente"))
    if (cl == "Hallmark" && n >= 2) {
      M <- matrix(1, n, n, dimnames = list(rutas, rutas))
      for (i in seq_len(nrow(v1))) { M[v1$ruta_a[i], v1$ruta_b[i]] <- v1$coef_solapamiento[i]; M[v1$ruta_b[i], v1$ruta_a[i]] <- v1$coef_solapamiento[i] }
      png(file.path(dv, "figuras", sprintf("solapamiento_%s_%s.png", cl, amb)), width = 1600, height = 1500, res = 130)
      heatmap(M, scale = "none", col = colorRampPalette(c("white", "#2c7bb6"))(50), margins = c(14, 14), cexRow = 0.6, cexCol = 0.6,
              main = sprintf("%s, %s: coeficiente de solapamiento del leading edge", cl, amb))
      dev.off()
    }
  }
  clasif <- rbindlist(CLASIF, fill = TRUE)
  tipo_de <- function(cl, amb, r) { x <- clasif[coleccion == cl & ambito == amb & ruta == r, tipo]; if (length(x)) x else NA_character_ }
  # Bloque 4 y 5: paneles
  f_pan <- leer_opcion("paneles", multiple = TRUE)
  P1 <- list(); P2 <- list(); P3 <- data.table(); lineas_p <- "Paneles: no se dio --paneles."
  if (!is.null(f_pan)) {
    if (!all(grepl("=", f_pan))) stop("--paneles va como nombre=tabla", call. = FALSE)
    nom <- sub("=.*$", "", f_pan); arch <- sub("^[^=]*=", "", f_pan)
    PAN <- setNames(lapply(arch, function(f) { t <- fread(f, colClasses = "character")
      if (!"gene" %in% names(t)) stop(f, " necesita la columna gene", call. = FALSE); unique(sin_version(t$gene)) }), nom)
    RANK <- setNames(lapply(coh, function(co) { x <- readRDS(file.path(sal, paste0("ranking_", co, ".rds")))$ranking
      v <- if (orden == "limma") x$t_limma else x$stat; d <- data.table(gen = sin_version(x$gene), v = v)[is.finite(v)][!duplicated(gen)]
      d[order(-abs(v))][, puesto := .I] }), coh)
    set.seed(semilla)
    for (pn in names(PAN)) {
      pg <- PAN[[pn]]
      for (cl in cols) for (amb in names(LEs[[cl]])) {
        le <- LEs[[cl]][[amb]]; le <- le[lengths(le) > 0]; if (!length(le)) next
        allg <- unique(unlist(le)); L <- matrix(FALSE, length(allg), length(le), dimnames = list(allg, names(le)))
        for (j in seq_along(le)) L[le[[j]], j] <- TRUE
        contar <- function(gs) { gs <- intersect(gs, allg); if (!length(gs)) integer(length(le)) else as.integer(colSums(L[gs, , drop = FALSE])) }
        obs <- contar(pg)
        # azar: en el consenso se usa el orden de la primera cohorte (se declara); en una cohorte, su orden
        rk <- RANK[[if (amb == "consenso") coh[1] else amb]]
        pos <- rk$puesto[match(pg, rk$gen)]; pos <- pos[!is.na(pos)]
        nul <- matrix(0L, B, length(le))
        if (length(pos)) for (bb in seq_len(B)) {
          azar <- vapply(pos, function(p) { cand <- rk$gen[max(1, p - ventana):min(nrow(rk), p + ventana)]; cand <- setdiff(cand, pg); sample(cand, 1) }, "")
          nul[bb, ] <- contar(azar)
        }
        p_emp <- (1 + colSums(sweep(nul, 2, obs, ">="))) / (1 + B)
        t1 <- data.table(panel = pn, coleccion = cl, ambito = amb, ruta = names(le), tipo = vapply(names(le), function(r) tipo_de(cl, amb, r), ""),
                         genes_panel = length(pg), genes_panel_en_leading_edge = obs, pct_panel = round(100 * obs / length(pg), 1),
                         esperado_azar = round(colMeans(nul), 2), p_empirico = signif(p_emp, 3),
                         genes = vapply(le, function(g) paste(a_simb(intersect(pg, g)), collapse = "/"), ""))
        t1[, padj := signif(p.adjust(p_empirico, "BH"), 3)]
        P1[[paste(pn, cl, amb)]] <- t1
      }
      p1p <- rbindlist(P1[grepl(paste0("^", pn, " "), names(P1))])[genes_panel_en_leading_edge > 0]
      P2[[pn]] <- rbindlist(lapply(pg, function(g) {
        r <- p1p[vapply(strsplit(genes, "/", fixed = TRUE), function(x) a_simb(g) %in% x, TRUE)]
        esp <- r[ambito == "consenso" & tipo == "específica"]
        data.table(panel = pn, gene = g, simbolo = a_simb(g),
                   vias_por_ambito = paste(r[, .N, by = .(coleccion, ambito)][, sprintf("%s/%s=%d", coleccion, ambito, N)], collapse = "; "),
                   vias_consenso = paste(r[ambito == "consenso", sprintf("%s (%s)", ruta, tipo)], collapse = "; "),
                   via_mas_especifica_consenso = if (nrow(esp)) esp$ruta[1] else NA_character_)
      }))
    }
    # P3: Jaccard de genes y de vías (Hallmark, consenso)
    cl_p3 <- if ("Hallmark" %in% cols) "Hallmark" else cols[1]
    le_h <- LEs[[cl_p3]][["consenso"]]
    vias_de <- function(pg) names(le_h)[vapply(le_h, function(g) length(intersect(pg, g)) > 0, TRUE)]
    jac <- function(a, b) if (!length(union(a, b))) NA_real_ else length(intersect(a, b)) / length(union(a, b))
    if (length(PAN) >= 2) P3 <- rbindlist(combn(names(PAN), 2, function(pp) data.table(panel_a = pp[1], panel_b = pp[2],
      genes_a = length(PAN[[pp[1]]]), genes_b = length(PAN[[pp[2]]]), genes_compartidos = length(intersect(PAN[[pp[1]]], PAN[[pp[2]]])),
      jaccard_genes = round(jac(PAN[[pp[1]]], PAN[[pp[2]]]), 3), vias_a = length(vias_de(PAN[[pp[1]]])), vias_b = length(vias_de(PAN[[pp[2]]])),
      vias_compartidas = length(intersect(vias_de(PAN[[pp[1]]]), vias_de(PAN[[pp[2]]]))),
      jaccard_vias = round(jac(vias_de(PAN[[pp[1]]]), vias_de(PAN[[pp[2]]])), 3)), simplify = FALSE))
    p1 <- rbindlist(P1); p2 <- rbindlist(P2)
    fwrite(p1, file.path(dv, "tablas", "P1_panel_via.tsv"), sep = "\t"); fwrite(p2, file.path(dv, "tablas", "P2_genes_panel.tsv"), sep = "\t")
    fwrite(P3, file.path(dv, "tablas", "P3_paneles.tsv"), sep = "\t")
    hm <- p1[coleccion == cl_p3 & ambito == "consenso"]
    fig_calor <- "sin datos"
    if (nrow(hm)) {
      M <- as.matrix(dcast(hm, ruta ~ panel, value.var = "pct_panel", fill = 0), rownames = "ruta")
      Mt <- M[rowSums(M > 0) > 0, , drop = FALSE]
      fwrite(data.table(ruta = rownames(Mt), Mt), file.path(dv, "tablas", sprintf("P4_calor_%s_consenso.tsv", cl_p3)), sep = "\t")
      fig_calor <- tryCatch(dibujar_calor(M, file.path(dv, "figuras", sprintf("paneles_vias_%s_consenso.png", cl_p3)),
                                          sprintf("%% del panel en el leading edge de consenso (%s)", cl_p3)),
                            error = function(e) { try(dev.off(), silent = TRUE); conditionMessage(e) })
    }
    o <- options(width = 10000)
    lineas_p <- c(sprintf("Paneles: %s.", paste(sprintf("%s (%d genes)", names(PAN), lengths(PAN)), collapse = ", ")),
                  sprintf("P1. Vías con genes del panel en el leading edge, contra paneles al azar de genes igual de diferenciales (+-%d puestos de |t|; %d permutaciones; en el consenso, el orden de %s) [tablas/P1_panel_via.tsv]. Con padj < 0,05:", ventana, B, coh[1]),
                  capture.output(print(p1[padj < 0.05][order(panel, coleccion, ambito, padj)])),
                  "P2. Por gen del panel [tablas/P2_genes_panel.tsv]:", capture.output(print(p2)),
                  sprintf("P3. Comparación de paneles: Jaccard de genes y de vías (%s, leading edge de consenso de las rutas coincidentes) [tablas/P3_paneles.tsv]:", cl_p3),
                  capture.output(print(P3)),
                  sprintf("Figura panel x vía (%s, consenso) [figuras/paneles_vias_%s_consenso.png; matriz en tablas/P4_calor_%s_consenso.tsv]: %s", cl_p3, cl_p3, cl_p3, fig_calor))
    options(o)
  }
  o <- options(width = 10000)
  writeLines(c(sprintf("Vías (§15, diseño del 13/12): orden %s, cohortes %s; %s", orden, paste(coh, collapse = ", "), format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Leading edge de consenso: genes en el leading edge en al menos %d de %d cohortes. Ruta específica: >= %.0f %% de su leading edge en el de otra ruta más grande.", k_cons, length(coh), 100 * corte),
               "", "Rutas coincidentes por colección:", unlist(lapply(names(COINC), function(cl) sprintf("  %s: %d", cl, length(COINC[[cl]])))),
               "", "Bloque 3. Solapamiento y clasificación por ámbito [tablas/V1_*, V2_*]:", capture.output(print(rbindlist(resumen_v))),
               "", "Rutas específicas del consenso y en qué rutas generales están contenidas:",
               capture.output(print(clasif[ambito == "consenso" & tipo == "específica", .(coleccion, ruta, genes_leading_edge, contenida_en)])),
               "", lineas_p), file.path(dv, "vias.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(dv, "sessionInfo_vias.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "vias.txt"))
}

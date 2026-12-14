# =============================================================================
# seleccionar_panel.R  (script 7; 2026-12-07, en partes)
# Una rotación del diseño de §8 (A1, A2, B, C, D y estabilidad 1–3). Por ahora solo el modo
# --medir (decidido el 07/12): cronometra una aplicación del procedimiento S (funciones_seleccion.R)
# con los datos reales de una cohorte, para decidir cómo se reduce el nivel 4 de estabilidad y si
# hace falta paralelismo. El resto de la rotación se escribe después de ver la medición.
#
# --medir hace, para --cohorte:
#   1. lee conteos_<cohorte>.rds (descargar_gdc.R) y la lista de pares del script 5
#      (conjunto_analisis_pares.tsv); se queda con los archivos de los pares de la cohorte;
#   2. genes comunes = intersección de gene_id entre las cohortes de --comunes (informada);
#   3. filtro de baja expresión (CPM >= 1 en >= 10 % de las muestras de los pares) y VST
#      blind = TRUE, una vez;
#   4. aplica S dos veces y mide el tiempo: con todos los pares (como en A2) y con 4/5 de los
#      pacientes elegidos con la semilla (como un grupo de A1);
#   5. junta los avisos de R (warnings) de cada aplicación: mensaje y cantidad.
# Salidas (--salida): medicion_S.tsv, avisos_S.tsv, medir.txt, sessionInfo_medir.txt
#
# --diagnosticar (aprobado el 2026-12-07, 19:53, después de la medición: Boruta confirmó 0 genes con
# avisos de importancias NaN, y la medición no separaba el tiempo por método). Mismos pasos 1–3 que
# --medir; después aplica S UNA vez con todos los pares, paso por paso (las mismas funciones que
# aplicar_S, en el mismo orden), y escribe:
#   D1_tiempos_por_paso.tsv  segundos del filtro (limma-voom desde H1, 08/12; antes DESeq2), Boruta, elastic net,
#                            estadístico del filtro (|t|; antes Wald) y consenso (y el total);
#   D2_boruta_resumen.tsv    rondas hechas; confirmados, tentativos y rechazados; % de las
#                            importancias de los genes que son 0 (Boruta reemplaza los NaN por 0:
#                            el gen no se usó en ningún árbol de esa ronda); mediana de la mejor
#                            sombra (shadowMax) y de la importancia de los 20 mejores genes (los %
#                            se calculan sobre las rondas en que cada gen se evaluó);
#   D3_boruta_por_gen.tsv    por gen de G: importancia mediana, decisión, rondas en que se evaluó
#                            (Boruta deja de evaluar a los rechazados: -Inf en su historial), de ellas con importancia 0,
#                            signo constante (sí/no) y |estadístico del filtro| (abs_estadistico; antes abs_wald);
#   D4_separacion.tsv        cuántos genes de G tienen el tumor por encima (o por debajo) del
#                            normal en TODOS los pares (d = VST tumor - VST normal, todos > 0 o
#                            todos < 0): con la VST centrada por paciente, cada uno de esos genes
#                            separa tumor y normal sin error (hipótesis de los NaN, 07/12);
#   D5_avisos.tsv, diagnosticar.txt (informe) y sessionInfo_diagnosticar.txt.
#   Uso: igual que --medir, cambiando --medir por --diagnosticar (y --salida resultados/seleccion/diagnostico).
#
# --probar-boruta (aprobado el 2026-12-07, 21:07; criterio fijado ANTES de ver los resultados). El
# diagnóstico mostró que con la VST centrada por paciente ~330 genes separan sin error, cada árbol hace
# un solo corte y Boruta no confirma nada. Prueba 4 variantes con los mismos datos y dos semillas:
#   B1 VST centrada por paciente, 500 árboles (el diseño actual)   B2 centrada, 5000 árboles
#   B3 VST sin centrar, 500 árboles                                B4 sin centrar, 5000 árboles
# G se toma de --g-desde (D3_boruta_por_gen.tsv del diagnóstico: los genes de G y su |Wald|), sin
# repetir DESeq2; la VST se recalcula igual que en los otros modos.
# Criterio (decidido antes de correr): una variante CUMPLE si, con las dos semillas, (1) no hay avisos
#   de importancias NaN, (2) la mediana de la mejor sombra es > 0, (3) confirma al menos 1 gen, y
#   (4) los confirmados son estables: índice de Jaccard entre las dos semillas >= 0,8 (umbral propuesto
#   por Claude). Entre las que cumplen se elige la más simple, en el orden B1, B2, B3, B4 (cambiar la
#   cantidad de árboles es un parámetro; cambiar la entrada cambia el diseño). Si ninguna cumple, se
#   evalúa otro método (decisión del usuario, 21:07).
# Salidas: PB1_variantes.tsv (una fila por variante y semilla), PB2_criterio.tsv (una por variante),
#   PB3_confirmados.tsv (genes confirmados por variante y semilla), PB4_avisos.tsv, probar_boruta.txt y
#   sessionInfo_probar_boruta.txt.
#   Uso: como --diagnosticar, cambiando el modo por --probar-boruta y agregando
#   --g-desde y --salida:
#   Rscript scripts/seleccionar_panel.R --probar-boruta --datos ../datos_gdc --pares <conjunto_analisis_pares.tsv>
#     --cohorte TCGA-LUAD --comunes TCGA-LUAD CPTAC-3 --g-desde resultados/seleccion/diagnostico/D3_boruta_por_gen.tsv
#     --salida resultados/seleccion/probar_boruta
#
# --probar-deseq2 (aprobado el 2026-12-08, 12:28): DESeq2 es el 99 % del tiempo de S y crece como
# (pares)^2,8. Mismos pasos 1–3 que --medir; con los mismos 4/5 de los pacientes que --medir (un grupo
# de A1) ajusta el filtro pareado de tres formas y compara con la actual:
#   actual      DESeq() por defecto, un núcleo (lo que usa S hoy);
#   paralelo    lo mismo con --nucleos procesos (BiocParallel; debe dar exactamente el mismo G);
#   glmGamPoi   DESeq(fitType = "glmGamPoi") (si el paquete no está, la fila lo dice).
# Salidas: PD1_tiempos_y_G.tsv (segundos, G, Jaccard del G con el actual, genes que entran y salen,
#   correlación de Pearson y de Spearman del estadístico de Wald con el actual, máxima diferencia
#   absoluta del estadístico y coincidencia de los 200 primeros por |Wald|), PD2_genes_distintos.tsv,
#   probar_deseq2.txt y sessionInfo_probar_deseq2.txt.
#   Uso: como --medir, cambiando el modo por --probar-deseq2, con --nucleos 4 y
#   --salida resultados/seleccion/probar_deseq2.
#
# --perfilar-deseq2 (aprobado el 2026-12-08, 12:58): el paralelo aceleró solo 1,22 veces, así que el
# tiempo no está donde se suponía. Con los mismos 4/5 de los pacientes, llama uno por uno a los pasos
# que hace DESeq() (estimateSizeFactors, estimateDispersionsGeneEst, estimateDispersionsFit,
# estimateDispersionsMAP, nbinomWaldTest) y results(), mide cada uno, junta los mensajes de DESeq2
# (p. ej., "rows did not converge in beta") y perfila las funciones de R con Rprof. Con este diseño
# (cada muestra es única en la matriz del modelo) DESeq() no reemplaza valores atípicos, así que la
# sucesión de pasos da el mismo resultado que DESeq(); el G se informa para compararlo con --probar-deseq2.
# Salidas: PF1_tiempos_por_paso.tsv (segundos y % de cada paso; genes sin convergencia en la dispersión
#   y en los coeficientes; G), PF2_mensajes.tsv, PF3_perfil_funciones.tsv (las 40 funciones con más
#   tiempo total y propio, de Rprof), perfilar_deseq2.txt y sessionInfo_perfilar_deseq2.txt.
#   Uso: como --medir, cambiando el modo por --perfilar-deseq2 y --salida resultados/seleccion/perfilar_deseq2.
#
# --probar-alternativas (aprobado el 2026-12-08, 18:33): el perfil mostró que el costo de DESeq2 es el
# núcleo del ajuste (crece ~ pares^2,8; CPTAC no entra en el plazo). Con los mismos 4/5 de los pacientes,
# corre el filtro pareado con DESeq2 (forma actual) y con dos alternativas del mismo diseño y la misma
# hipótesis (|log2FC| > 1, padj < 0,01): limma-voom con treat y edgeR QL con glmTreat
# (de_pareada_alternativa en funciones_seleccion.R). Compara con DESeq2: segundos, G, Jaccard, genes que
# entran y salen, Pearson y Spearman del estadístico, coincidencia de los 200 primeros por |estadístico|.
# Salidas: PA1_metodos.tsv, PA2_genes_distintos.tsv, probar_alternativas.txt, sessionInfo_probar_alternativas.txt.
# (20:10) PA3_consistencia_por_gen.tsv y PA4_consistencia_resumen.tsv: en los genes que solo uno de los dos métodos
# declara (y en los comunes, como referencia), fracción de pares que cambian en la dirección del log2FC y con |d| > 1.
#   Uso: como --medir, cambiando el modo por --probar-alternativas y --salida resultados/seleccion/probar_alternativas.
#
# --permutar (aprobado el 2026-12-08, 19:02): limma-voom y DESeq2 difieren (Jaccard 0,807; top 200 143/200)
# y no hay una verdad conocida. Con los mismos 4/5 de los pacientes se intercambian al azar las etiquetas
# tumor/normal DENTRO de cada par (se invierte EXACTAMENTE la mitad de los pares, al azar; corregido el
# 08/12, 19:55: antes cada par se invertía con probabilidad 1/2 y, si se invertían pocos, quedaba parte de
# la diferencia real, p. ej. 12 de 41 → ~41 % del efecto): se conservan pacientes,
# profundidad y ruido, pero no hay diferencia real, así que ningún gen debería pasar el filtro (|log2FC| > 1,
# padj < 0,01). Los que pasan son falsos positivos. Se corre también la versión sin permutar (permutación 0).
# Opciones: --permutaciones N (por defecto 3; semilla = SEMILLA_SELECCION + 100 + b), --nucleos (DESeq2 en
# paralelo si > 1; da el mismo resultado, 08/12).
# Salidas: PP1_permutaciones.tsv (permutación, semilla, pares invertidos, método, segundos, genes que pasan,
#   genes con padj < 0,05, menor padj), PP2_genes_falsos.tsv (genes que pasan con etiquetas permutadas),
#   permutar.txt y sessionInfo_permutar.txt.
#   Uso: como --medir, cambiando el modo por --permutar y --salida resultados/seleccion/permutar.
# --seleccionar-cohorte (2026-12-09, 20:05; estructura en dos modos aprobada por el usuario a las 19:56): A1 + A2 de UNA
# cohorte (diseno_analisis.md §1, decisiones del 07/12: k = 5 grupos por paciente x 10 repeticiones; S en los 4/5; logística
# con ridge, lambda.min con grupos por paciente, sobre la VST sin centrar; n de 3 a 50; regla de un error estándar).
# En cada grupo: S -> lista ordenada -> para cada n, ridge con los primeros n genes -> AUC en los pacientes apartados.
# Después: curva AUC(n), n*, estabilidad nivel 2 (Jaccard entre los paneles de los 50 grupos) y A2 (S con todos los pares;
# panel de la cohorte = primeros n*). Lo guardado sirve para las tres rotaciones (S es por cohorte; --rotacion, por escribir).
# Retoma: cada grupo terminado queda en <salida>/grupos/; si la corrida se corta, el mismo comando sigue desde ahí.
#   --repeticiones R (por defecto 10; menos solo para pruebas).
# Salidas: C1_curva_auc.tsv, C2_auc_por_grupo.tsv, C3_listas_grupos.tsv (primeros 50 de cada grupo), C4_estabilidad_A1.tsv,
#   C5_frecuencia_genes_A1.tsv, C6_lista_A2.tsv, C7_panel_cohorte.tsv, C8_avisos.tsv, C9_grupos_A1.tsv, resumen_cohorte.tsv,
#   cohorte_<cohorte>.rds (para --rotacion), seleccionar_cohorte.txt (informe), sessionInfo_seleccionar_cohorte.txt.
#   Uso: como --medir, cambiando el modo por --seleccionar-cohorte y --salida resultados/seleccion/cohorte_<cohorte>.
# --rotacion (2026-12-10, 11:25; comparación aprobada a las 11:16): B, marcado, C y D de una rotación, en scripts/rotacion.R
#   (ver su encabezado: opciones, salidas y decisiones).
# Uso (desde TFM_LUAD):
#   Rscript scripts/seleccionar_panel.R --medir --datos ../datos_gdc \
#     --pares resultados/exploracion/informe/tablas/conjunto_analisis_pares.tsv \
#     --cohorte TCGA-LUAD --comunes TCGA-LUAD CPTAC-3 --salida resultados/seleccion/medir
# Prueba: scripts/pruebas/probar_seleccionar_panel.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
source(file.path("scripts", "funciones_seleccion.R"), encoding = "UTF-8")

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
hay_bandera <- function(nombre) any(args == paste0("--", nombre))
aviso <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

MODOS <- c("medir", "diagnosticar", "probar-boruta", "probar-deseq2", "perfilar-deseq2", "probar-alternativas", "permutar", "seleccionar-cohorte", "rotacion")
modo <- MODOS[vapply(MODOS, hay_bandera, logical(1))]
if (length(modo) != 1) stop("Indicar un modo: ", paste0("--", MODOS, collapse = ", "), ".", call. = FALSE)
# (2026-12-10, 11:25) --rotacion tiene sus propias opciones (tres cohortes): está en scripts/rotacion.R y termina ahí.
if (modo == "rotacion") source(file.path("scripts", "rotacion.R"), encoding = "UTF-8")
opc <- list(datos = leer_opcion("datos"), pares = leer_opcion("pares"), cohorte = leer_opcion("cohorte"), g_desde = leer_opcion("g-desde"),
            nucleos = leer_opcion("nucleos"), permutaciones = leer_opcion("permutaciones"), repeticiones = leer_opcion("repeticiones"),
            comunes = leer_opcion("comunes", multiple = TRUE), salida = leer_opcion("salida"))
for (n in c("datos", "pares", "cohorte", "salida")) if (is.null(opc[[n]])) stop("Falta --", n, call. = FALSE)
if (is.null(opc$comunes)) opc$comunes <- opc$cohorte
if (!(opc$cohorte %in% opc$comunes)) stop("--cohorte tiene que estar en --comunes", call. = FALSE)
dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)

leer_rds <- function(coh) {
  r <- file.path(opc$datos, paste0("conteos_", coh, ".rds"))
  if (!file.exists(r)) stop("No encuentro ", r, call. = FALSE)
  x <- readRDS(r)
  if (is.null(x$conteos)) stop(r, " no tiene $conteos", call. = FALSE)
  x$conteos
}

aviso("leyendo los conteos")
mats <- setNames(lapply(opc$comunes, leer_rds), opc$comunes)
comunes <- genes_comunes(mats)
cont <- mats[[opc$cohorte]]
pares <- fread(opc$pares)[cohorte == opc$cohorte]
if (!nrow(pares)) stop("No hay pares de ", opc$cohorte, " en ", opc$pares, call. = FALSE)
arch <- c(pares$archivo_tumor, pares$archivo_normal)
falta <- setdiff(arch, colnames(cont))
if (length(falta)) stop(length(falta), " archivos de la lista de pares no están en la matriz (p. ej., ", falta[1], ")", call. = FALSE)
cont <- cont[comunes, arch, drop = FALSE]
paciente <- c(pares$paciente, pares$paciente)
condicion <- rep(c("tumor", "normal"), each = nrow(pares))

aviso("filtro de baja expresión y VST (%d pares, %d genes comunes)", nrow(pares), length(comunes))
keep <- filtrar_baja_expresion(cont)
cont <- cont[keep, , drop = FALSE]
t0 <- proc.time()[["elapsed"]]
v <- vst_cohorte(cont)
seg_vst <- proc.time()[["elapsed"]] - t0

if (modo == "seleccionar-cohorte") {
  # (2026-12-09, 20:05; estructura aprobada a las 19:56) A1 + A2 de UNA cohorte. Lo que se guarda sirve para las tres
  # rotaciones (S es por cohorte). Retoma: cada grupo de A1 terminado queda en <salida>/grupos/; si se corta, al volver a
  # correr el mismo comando se saltean los grupos ya hechos (se comprueba que sean los mismos pacientes).
  R <- suppressWarnings(as.integer(if (is.null(opc$repeticiones)) as.character(REPETICIONES_A1) else opc$repeticiones))
  if (is.na(R) || R < 1) stop("--repeticiones tiene que ser un entero >= 1", call. = FALSE)
  validar_pares(paciente, condicion)
  dG <- file.path(opc$salida, "grupos"); dir.create(dG, showWarnings = FALSE)
  avisos <- character(0)
  atrapar <- function(expr) withCallingHandlers(expr, warning = function(w) {
    avisos <<- c(avisos, conditionMessage(w)); invokeRestart("muffleWarning") })
  t_ini <- proc.time()[["elapsed"]]
  auc_g <- list(); listas_g <- list(); info_g <- list(); retomados <- 0L
  for (r in seq_len(R)) {
    gr <- grupos_por_paciente(paciente, GRUPOS_A1, SEMILLA_SELECCION + 1000L + r)
    for (k in seq_len(GRUPOS_A1)) {
      prueba <- names(gr)[gr == k]
      f <- file.path(dG, sprintf("r%02d_g%d.rds", r, k))
      if (file.exists(f)) {
        x <- readRDS(f)
        if (!identical(sort(x$pacientes_prueba), sort(prueba))) stop(f, " es de otros pacientes: borrar la carpeta grupos/ o cambiar --salida", call. = FALSE)
        retomados <- retomados + 1L
      } else {
        tr <- which(!(paciente %in% prueba)); te <- which(paciente %in% prueba)
        aviso("A1: repetición %d de %d, grupo %d de %d (%d pares de entrenamiento)", r, R, k, GRUPOS_A1, length(tr) / 2)
        t0 <- proc.time()[["elapsed"]]
        S <- atrapar(aplicar_S(cont[, tr, drop = FALSE], v[, tr, drop = FALSE], paciente[tr], condicion[tr]))
        nmax <- min(N_MAX, S$G)
        aucs <- vapply(N_MIN:nmax, function(n) {
          gn <- S$lista$gene[seq_len(n)]
          fit <- atrapar(ajustar_ridge(t(v[gn, tr, drop = FALSE]), condicion[tr], paciente[tr]))
          auc_rangos(predecir_ridge(fit, t(v[gn, te, drop = FALSE])), condicion[te])
        }, numeric(1))
        x <- list(pacientes_prueba = prueba,
                  auc = data.table(repeticion = r, grupo = k, n = N_MIN:nmax, auc = aucs),
                  lista = S$lista[seq_len(nmax), .(repeticion = r, grupo = k, orden, gene, votos)],
                  info = data.table(repeticion = r, grupo = k, pares_entrenamiento = length(tr) / 2, pares_prueba = length(te) / 2,
                                    G = S$G, confirmados_boruta = S$confirmados, K = S$K, m = S$m, en_interseccion = S$en_interseccion,
                                    segundos = round(proc.time()[["elapsed"]] - t0, 1)))
        saveRDS(x, f)
      }
      auc_g[[length(auc_g) + 1]] <- x$auc; listas_g[[length(listas_g) + 1]] <- x$lista; info_g[[length(info_g) + 1]] <- x$info
    }
  }
  c2 <- rbindlist(auc_g); c3 <- rbindlist(listas_g); c_info <- rbindlist(info_g)
  # curva AUC(n): solo los n que tienen los 50 (R x 5) grupos
  c1 <- c2[, .(grupos = .N, media = mean(auc), de = sd(auc), ee = sd(auc) / sqrt(.N), minimo = min(auc), maximo = max(auc)), by = n]
  c1 <- c1[grupos == R * GRUPOS_A1][order(n)]
  n_est <- elegir_n_1ee(c1)
  c1[, elegido := n == n_est]
  # estabilidad nivel 2: panel de cada grupo = sus primeros n* genes
  paneles <- split(c3[orden <= n_est, gene], c3[orden <= n_est, paste(repeticion, grupo)])
  combos <- if (length(paneles) > 1) combn(names(paneles), 2) else matrix(character(0), 2, 0)
  jac <- apply(combos, 2, function(cc) jaccard(paneles[[cc[1]]], paneles[[cc[2]]]))
  c4 <- data.table(n_elegido = n_est, paneles = length(paneles), pares_de_paneles = length(jac), jaccard_media = round(mean(jac), 3),
                   jaccard_de = round(sd(jac), 3), jaccard_mediana = round(median(jac), 3), jaccard_min = round(min(jac), 3),
                   jaccard_max = round(max(jac), 3))
  c5 <- c3[orden <= n_est, .(grupos_que_lo_eligen = .N, frecuencia = .N / length(paneles)), by = gene][order(-grupos_que_lo_eligen, gene)]
  # A2: S con todos los pares
  aviso("A2: S con todos los pares (%d)", nrow(pares))
  t0 <- proc.time()[["elapsed"]]
  S2 <- atrapar(aplicar_S(cont, v, paciente, condicion))
  seg_a2 <- proc.time()[["elapsed"]] - t0
  c6 <- copy(S2$lista)
  c7 <- c6[orden <= n_est, .(orden, gene, votos, rango_promedio)]
  c7[, frecuencia_en_A1 := c5$frecuencia[match(gene, c5$gene)]][is.na(frecuencia_en_A1), frecuencia_en_A1 := 0]
  res <- data.table(cohorte = opc$cohorte, pares = nrow(pares), genes_comunes = length(comunes), genes_tras_filtro = nrow(cont),
                    repeticiones = R, grupos = R * GRUPOS_A1, grupos_retomados = retomados,
                    n_elegido = n_est, auc_max = round(max(c1$media), 4), n_auc_max = c1[which.max(media), n],
                    auc_en_n_elegido = round(c1[n == n_est, media], 4),
                    G_A2 = S2$G, confirmados_A2 = S2$confirmados, K_A2 = S2$K, m_A2 = S2$m, en_interseccion_A2 = S2$en_interseccion,
                    jaccard_A1_media = c4$jaccard_media, segundos_A2 = round(seg_a2, 1),
                    segundos_total_esta_corrida = round(proc.time()[["elapsed"]] - t_ini, 1))
  c8 <- if (length(avisos)) data.table(aviso = substr(avisos, 1, 200))[, .(veces = .N), by = aviso] else data.table(aviso = character(0), veces = integer(0))
  fwrite(c1, file.path(opc$salida, "C1_curva_auc.tsv"), sep = "\t")
  fwrite(c2, file.path(opc$salida, "C2_auc_por_grupo.tsv"), sep = "\t")
  fwrite(c3, file.path(opc$salida, "C3_listas_grupos.tsv"), sep = "\t")
  fwrite(c4, file.path(opc$salida, "C4_estabilidad_A1.tsv"), sep = "\t")
  fwrite(c5, file.path(opc$salida, "C5_frecuencia_genes_A1.tsv"), sep = "\t")
  fwrite(c6, file.path(opc$salida, "C6_lista_A2.tsv"), sep = "\t")
  fwrite(c7, file.path(opc$salida, "C7_panel_cohorte.tsv"), sep = "\t")
  fwrite(c_info, file.path(opc$salida, "C9_grupos_A1.tsv"), sep = "\t")
  fwrite(c8, file.path(opc$salida, "C8_avisos.tsv"), sep = "\t")
  fwrite(res, file.path(opc$salida, "resumen_cohorte.tsv"), sep = "\t")
  saveRDS(list(cohorte = opc$cohorte, comunes = opc$comunes, genes_filtrados = rownames(cont), lista_A2 = c6, n_elegido = n_est,
               panel = c7$gene, curva = c1, version = "2026-12-09"), file.path(opc$salida, paste0("cohorte_", opc$cohorte, ".rds")))
  o <- options(width = 10000)
  writeLines(c(sprintf("Selección en una cohorte: A1 + A2 (%s, %d pares), %s", opc$cohorte, nrow(pares), format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Genes comunes entre %s: %d; después del filtro de baja expresión: %d; VST: %.1f s",
                       paste(opc$comunes, collapse = ", "), length(comunes), nrow(cont), seg_vst),
               sprintf("A1: %d repeticiones x %d grupos por paciente (%d retomados de una corrida anterior); n de %d a %d; regla de un error estándar.",
                       R, GRUPOS_A1, retomados, N_MIN, N_MAX), "",
               "Resumen [resumen_cohorte.tsv]:", capture.output(print(res)), "",
               "Curva AUC(n) de A1 (media de los grupos; ee = de / raíz de la cantidad de grupos) [C1_curva_auc.tsv; por grupo en C2_auc_por_grupo.tsv]:",
               capture.output(print(c1[, .(n, media = round(media, 4), ee = round(ee, 4), minimo = round(minimo, 4), elegido)])), "",
               "Estabilidad dentro de la cohorte (nivel 2): Jaccard entre los paneles de los grupos de A1 (primeros n* genes de cada uno) [C4_estabilidad_A1.tsv]:",
               capture.output(print(c4)), "",
               "Panel de la cohorte (A2: primeros n* de la lista con todos los pares; frecuencia_en_A1 = fracción de los grupos de A1 que lo eligen) [C7_panel_cohorte.tsv; lista completa en C6_lista_A2.tsv]:",
               capture.output(print(c7)), "",
               "S en cada grupo de A1 (G, K, m, intersección, segundos) [C9_grupos_A1.tsv]:", capture.output(print(c_info)), "",
               sprintf("Avisos de R (mensaje y cantidad) [C8_avisos.tsv]: %d mensajes distintos (los de esta corrida; los grupos retomados no se cuentan)", nrow(c8)),
               capture.output(print(c8))),
             file.path(opc$salida, "seleccionar_cohorte.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_seleccionar_cohorte.txt"))
  aviso("Listo. n* = %d; panel de %d genes. Informe en %s", n_est, nrow(c7), file.path(opc$salida, "seleccionar_cohorte.txt"))
  quit(save = "no", status = 0)
}

if (modo == "permutar") {
  nperm <- suppressWarnings(as.integer(if (is.null(opc$permutaciones)) "3" else opc$permutaciones))
  if (is.na(nperm) || nperm < 1) stop("--permutaciones tiene que ser un entero >= 1", call. = FALSE)
  nuc <- suppressWarnings(as.integer(if (is.null(opc$nucleos)) "1" else opc$nucleos))
  if (is.na(nuc) || nuc < 1) stop("--nucleos tiene que ser un entero >= 1", call. = FALSE)
  set.seed(SEMILLA_SELECCION)
  pac_g <- sample(unique(paciente), round(0.8 * uniqueN(paciente)))   # los mismos 4/5 que los otros modos
  sel <- which(paciente %in% pac_g)
  pa <- paciente[sel]; co <- condicion[sel]; X <- cont[, sel, drop = FALSE]
  validar_pares(pa, co)
  filas <- list(); falsos <- list()
  for (b in 0:nperm) {
    if (b == 0) { co_b <- co; sem <- NA_integer_; inv <- 0L } else {
      sem <- SEMILLA_SELECCION + 100L + b
      set.seed(sem)
      pacs <- unique(pa)
      # (19:55) exactamente la mitad de los pares (redondeada hacia abajo): con una proporción al azar
      # quedaba parte de la diferencia real (permutación 3 del 08/12: 12 de 41 invertidos)
      girar <- sample(pacs, floor(length(pacs) / 2))
      co_b <- ifelse(pa %in% girar, ifelse(co == "tumor", "normal", "tumor"), co)
      inv <- length(girar)
    }
    for (me in c("limma_voom", "DESeq2")) {
      aviso("permutar: %s, %s (%d pares invertidos)", if (b == 0) "sin permutar" else paste("permutación", b), me, inv)
      t0 <- proc.time()[["elapsed"]]
      r <- suppressMessages(suppressWarnings(
        if (me == "DESeq2") de_pareada(X, pa, co_b, ajuste = if (nuc > 1) "paralelo" else "actual", nucleos = nuc) else
          de_pareada_alternativa(X, pa, co_b, me)))
      seg <- proc.time()[["elapsed"]] - t0
      filas[[length(filas) + 1]] <- data.table(permutacion = b, semilla = sem, pares_invertidos = inv, pares = uniqueN(pa), metodo = me,
        segundos = round(seg, 1), pasan = sum(r$pasa), padj_menor_005 = sum(!is.na(r$padj) & r$padj < 0.05),
        menor_padj = signif(suppressWarnings(min(r$padj, na.rm = TRUE)), 3))
      if (b > 0 && any(r$pasa)) falsos[[length(falsos) + 1]] <- r[pasa == TRUE, .(permutacion = b, metodo = me, gene, log2FC, stat, padj)]
    }
  }
  pp1 <- rbindlist(filas)
  pp2 <- if (length(falsos)) rbindlist(falsos) else data.table(permutacion = integer(0), metodo = character(0), gene = character(0),
                                                                 log2FC = numeric(0), stat = numeric(0), padj = numeric(0))
  res_m <- pp1[permutacion > 0, .(permutaciones = .N, pasan_promedio = round(mean(pasan), 1), pasan_maximo = max(pasan)), by = metodo]
  res_m[, pasan_sin_permutar := pp1[permutacion == 0][match(res_m$metodo, metodo), pasan]]
  res_m[, falsos_sobre_reales_pct := round(100 * pasan_promedio / pasan_sin_permutar, 2)]
  fwrite(pp1, file.path(opc$salida, "PP1_permutaciones.tsv"), sep = "\t")
  fwrite(pp2, file.path(opc$salida, "PP2_genes_falsos.tsv"), sep = "\t")
  o <- options(width = 10000)
  writeLines(c(sprintf("Etiquetas permutadas dentro de los pares (%s, %d pares = 4/5 de los pacientes; %d genes; |log2FC| > 1, padj < 0,01), %s",
                       opc$cohorte, uniqueN(pa), nrow(X), format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Con las etiquetas permutadas no hay diferencia real: los genes que pasan son falsos positivos.", "",
               "Por permutación y método [PP1_permutaciones.tsv]:", capture.output(print(pp1)), "",
               "Resumen por método (permutaciones 1 en adelante; % = falsos promedio / genes que pasan sin permutar):", capture.output(print(res_m)), "",
               sprintf("Genes que pasan con etiquetas permutadas: %d filas [PP2_genes_falsos.tsv].", nrow(pp2))),
             file.path(opc$salida, "permutar.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_permutar.txt"))
  aviso("Listo. Informe en %s", file.path(opc$salida, "permutar.txt"))
  quit(save = "no", status = 0)
}

if (modo == "probar-alternativas") {
  set.seed(SEMILLA_SELECCION)
  pac_g <- sample(unique(paciente), round(0.8 * uniqueN(paciente)))   # los mismos 4/5 que --medir y --probar-deseq2
  sel <- which(paciente %in% pac_g)
  validar_pares(paciente[sel], condicion[sel])
  metodos <- c("DESeq2", "limma_voom", "edgeR_QL")
  res <- list(); seg <- c(); nota <- setNames(rep("", 3), metodos)
  for (me in metodos) {
    if (me != "DESeq2" && !all(vapply(c("edgeR", "limma"), requireNamespace, logical(1), quietly = TRUE))) { nota[me] <- "paquete no instalado (edgeR o limma)"; next }
    aviso("probar alternativas: %s (%d pares)", me, length(sel) / 2)
    t0 <- proc.time()[["elapsed"]]
    res[[me]] <- suppressMessages(suppressWarnings(
      if (me == "DESeq2") de_pareada(cont[, sel, drop = FALSE], paciente[sel], condicion[sel]) else
        de_pareada_alternativa(cont[, sel, drop = FALSE], paciente[sel], condicion[sel], me)))
    seg[me] <- proc.time()[["elapsed"]] - t0
  }
  ref <- res$DESeq2; gref <- ref[pasa == TRUE, gene]
  top_ref <- head(ref[order(-abs(stat), gene)]$gene, 200)
  pa1 <- rbindlist(lapply(metodos, function(me) {
    if (is.null(res[[me]])) return(data.table(metodo = me, segundos = NA_real_, G = NA_integer_, jaccard_G = NA_real_, entran = NA_integer_,
      salen = NA_integer_, pearson_stat = NA_real_, spearman_stat = NA_real_, top200_coinciden = NA_integer_, nota = nota[[me]]))
    x <- res[[me]]; gx <- x[pasa == TRUE, gene]
    st <- x$stat[match(ref$gene, x$gene)]; ok <- is.finite(st) & is.finite(ref$stat)
    data.table(metodo = me, segundos = round(seg[[me]], 1), G = length(gx),
      jaccard_G = round(length(intersect(gx, gref)) / length(union(gx, gref)), 4),
      entran = length(setdiff(gx, gref)), salen = length(setdiff(gref, gx)),
      pearson_stat = round(cor(st[ok], ref$stat[ok]), 4), spearman_stat = round(cor(st[ok], ref$stat[ok], method = "spearman"), 4),
      top200_coinciden = length(intersect(head(x[order(-abs(stat), gene)]$gene, 200), top_ref)), nota = nota[[me]])
  }))
  pa1[, veces_mas_rapido := round(pa1[metodo == "DESeq2", segundos] / segundos, 1)]
  pa2 <- rbindlist(lapply(setdiff(names(res), "DESeq2"), function(me) {
    gx <- res[[me]][pasa == TRUE, gene]; d <- c(setdiff(gx, gref), setdiff(gref, gx))
    if (!length(d)) return(NULL)
    data.table(metodo = me, gene = d, en_DESeq2 = d %in% gref, en_metodo = d %in% gx,
               padj_DESeq2 = ref$padj[match(d, ref$gene)], padj_metodo = res[[me]]$padj[match(d, res[[me]]$gene)],
               log2FC_DESeq2 = ref$log2FC[match(d, ref$gene)], log2FC_metodo = res[[me]]$log2FC[match(d, res[[me]]$gene)])
  }))
  if (!nrow(pa2)) pa2 <- data.table(metodo = character(0), gene = character(0), en_DESeq2 = logical(0), en_metodo = logical(0),
                                    padj_DESeq2 = numeric(0), padj_metodo = numeric(0), log2FC_DESeq2 = numeric(0), log2FC_metodo = numeric(0))
  # (20:10, aprobado por el usuario) Consistencia del cambio entre pares en los genes donde los métodos
  # difieren: ¿el cambio se repite en la mayoría de los pares (potencia) o viene de pocos (robustez)?
  # d = VST(tumor) - VST(normal) por par (la VST de la cohorte, blind); dirección = signo del log2FC de DESeq2.
  grupos_c <- list()
  for (me in setdiff(names(res), "DESeq2")) {
    gx <- res[[me]][pasa == TRUE, gene]
    grupos_c[[me]] <- rbind(data.table(metodo = me, grupo = "solo DESeq2", gene = setdiff(gref, gx)),
                            data.table(metodo = me, grupo = paste("solo", me), gene = setdiff(gx, gref)),
                            data.table(metodo = me, grupo = "en los dos", gene = intersect(gref, gx)))
  }
  pa3 <- rbindlist(grupos_c)
  if (nrow(pa3)) {
    gu <- unique(pa3$gene)
    dmat <- diferencia_pareada(v[gu, sel, drop = FALSE], paciente[sel], condicion[sel])
    dirc <- sign(ref$log2FC[match(gu, ref$gene)]); names(dirc) <- gu
    cons <- data.table(gene = gu,
      frac_pares_misma_direccion = rowMeans(sign(dmat) == dirc[rownames(dmat)]),
      frac_pares_cambio_mayor_1 = rowMeans(sign(dmat) == dirc[rownames(dmat)] & abs(dmat) > 1),
      mediana_d = apply(dmat, 1, median), log2FC_DESeq2 = ref$log2FC[match(gu, ref$gene)])
    pa3 <- merge(pa3, cons, by = "gene", sort = FALSE)
    pa4 <- pa3[, .(genes = .N, mediana_frac_misma_direccion = round(median(frac_pares_misma_direccion), 3),
                   mediana_frac_cambio_mayor_1 = round(median(frac_pares_cambio_mayor_1), 3),
                   mediana_abs_d = round(median(abs(mediana_d)), 2), mediana_abs_log2FC_DESeq2 = round(median(abs(log2FC_DESeq2)), 2)),
               by = .(metodo, grupo)]
  } else pa4 <- data.table()
  fwrite(pa1, file.path(opc$salida, "PA1_metodos.tsv"), sep = "\t")
  fwrite(pa2, file.path(opc$salida, "PA2_genes_distintos.tsv"), sep = "\t")
  fwrite(pa3, file.path(opc$salida, "PA3_consistencia_por_gen.tsv"), sep = "\t")
  fwrite(pa4, file.path(opc$salida, "PA4_consistencia_resumen.tsv"), sep = "\t")
  o <- options(width = 10000)
  writeLines(c(sprintf("Alternativas al filtro pareado de DESeq2 (%s, %d pares = 4/5 de los pacientes; %d genes; ~ paciente + condicion; |log2FC| > 1; padj < 0,01), %s",
                       opc$cohorte, length(sel) / 2, nrow(cont), format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Comparación con DESeq2 [PA1_metodos.tsv]:", capture.output(print(pa1)), "",
               sprintf("Genes que entran o salen de G respecto de DESeq2: %d filas [PA2_genes_distintos.tsv].", nrow(pa2)), "",
               "Consistencia del cambio entre pares (d = VST tumor - VST normal; dirección = signo del log2FC de DESeq2) [PA4_consistencia_resumen.tsv; por gen en PA3]:",
               "  frac_misma_direccion: fracción de pares que cambian en la dirección del log2FC; frac_cambio_mayor_1: además con |d| > 1.",
               capture.output(print(pa4))),
             file.path(opc$salida, "probar_alternativas.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_probar_alternativas.txt"))
  aviso("Listo. Informe en %s", file.path(opc$salida, "probar_alternativas.txt"))
  quit(save = "no", status = 0)
}

if (modo == "perfilar-deseq2") {
  suppressPackageStartupMessages(library(DESeq2))
  set.seed(SEMILLA_SELECCION)
  pac_g <- sample(unique(paciente), round(0.8 * uniqueN(paciente)))   # los mismos 4/5 que --medir y --probar-deseq2
  sel <- which(paciente %in% pac_g)
  validar_pares(paciente[sel], condicion[sel])
  cd <- data.frame(row.names = colnames(cont)[sel], paciente = factor(paciente[sel]),
                   condicion = factor(condicion[sel], levels = c("normal", "tumor")))
  mensajes <- list(); tiempos <- c()
  paso <- function(nombre, expr) {
    aviso("perfil DESeq2: %s", nombre)
    t0 <- proc.time()[["elapsed"]]
    r <- withCallingHandlers(expr,
      message = function(m) { mensajes[[length(mensajes) + 1]] <<- data.table(paso = nombre, mensaje = trimws(conditionMessage(m))); invokeRestart("muffleMessage") },
      warning = function(w) { mensajes[[length(mensajes) + 1]] <<- data.table(paso = nombre, mensaje = paste("AVISO:", conditionMessage(w))); invokeRestart("muffleWarning") })
    tiempos[nombre] <<- proc.time()[["elapsed"]] - t0
    r
  }
  arch_prof <- file.path(opc$salida, "rprof.out")
  Rprof(arch_prof, interval = 0.05)
  dds <- paso("DESeqDataSetFromMatrix", DESeqDataSetFromMatrix(round(cont[, sel, drop = FALSE]), cd, design = ~ paciente + condicion))
  dds <- paso("estimateSizeFactors", estimateSizeFactors(dds))
  dds <- paso("estimateDispersionsGeneEst", estimateDispersionsGeneEst(dds))
  dds <- paso("estimateDispersionsFit", estimateDispersionsFit(dds))
  dds <- paso("estimateDispersionsMAP", estimateDispersionsMAP(dds))
  dds <- paso("nbinomWaldTest", nbinomWaldTest(dds))
  r <- paso("results (lfcThreshold = 1)", results(dds, name = "condicion_tumor_vs_normal", lfcThreshold = LFC_UMBRAL, altHypothesis = "greaterAbs"))
  Rprof(NULL)
  mc <- mcols(dds)
  n_disp_noconv <- if ("dispConv" %in% names(mc)) sum(!mc$dispConv, na.rm = TRUE) else NA_integer_
  n_beta_noconv <- if ("betaConv" %in% names(mc)) sum(!mc$betaConv, na.rm = TRUE) else NA_integer_
  G <- sum(!is.na(r$padj) & r$padj < PADJ_MAX)
  pf1 <- data.table(paso = names(tiempos), segundos = round(as.numeric(tiempos), 1))
  pf1 <- rbind(pf1, data.table(paso = "total", segundos = round(sum(tiempos), 1)))
  pf1[, porcentaje := round(100 * segundos / segundos[.N], 1)]
  pf1[, `:=`(pares = length(sel) / 2, genes = nrow(dds), coeficientes = ncol(model.matrix(design(dds), cd)),
             genes_sin_convergencia_dispersion = n_disp_noconv, genes_sin_convergencia_coeficientes = n_beta_noconv, G = G)]
  pf2 <- if (length(mensajes)) rbindlist(mensajes)[, .(veces = .N), by = .(paso, mensaje)] else data.table(paso = character(0), mensaje = character(0), veces = integer(0))
  sp <- summaryRprof(arch_prof)
  tot <- data.table(funcion = rownames(sp$by.total), segundos_total = sp$by.total$total.time, pct_total = sp$by.total$total.pct)
  pro <- data.table(funcion = rownames(sp$by.self), segundos_propio = sp$by.self$self.time, pct_propio = sp$by.self$self.pct)
  pf3 <- merge(tot, pro, by = "funcion", all = TRUE)
  pf3[is.na(segundos_propio), `:=`(segundos_propio = 0, pct_propio = 0)]
  setorder(pf3, -segundos_total, -segundos_propio)
  pf3 <- head(pf3, 40)
  fwrite(pf1, file.path(opc$salida, "PF1_tiempos_por_paso.tsv"), sep = "\t")
  fwrite(pf2, file.path(opc$salida, "PF2_mensajes.tsv"), sep = "\t")
  fwrite(pf3, file.path(opc$salida, "PF3_perfil_funciones.tsv"), sep = "\t")
  o <- options(width = 10000)
  writeLines(c(sprintf("Perfil de DESeq2 paso por paso (%s, %d pares = 4/5 de los pacientes; %d genes; %d coeficientes), %s",
                       opc$cohorte, length(sel) / 2, nrow(dds), pf1$coeficientes[1], format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("G = %d (comparar con la forma actual de --probar-deseq2). Genes sin convergencia: dispersión %s; coeficientes %s.",
                       G, n_disp_noconv, n_beta_noconv), "",
               "Tiempo por paso [PF1_tiempos_por_paso.tsv]:", capture.output(print(pf1[, .(paso, segundos, porcentaje)])), "",
               "Mensajes de DESeq2 [PF2_mensajes.tsv]:", capture.output(print(pf2)), "",
               "Funciones de R con más tiempo (Rprof; total = incluye lo que llaman; propio = solo su código) [PF3_perfil_funciones.tsv]:",
               capture.output(print(head(pf3, 20)))),
             file.path(opc$salida, "perfilar_deseq2.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_perfilar_deseq2.txt"))
  aviso("Listo. Informe en %s", file.path(opc$salida, "perfilar_deseq2.txt"))
  quit(save = "no", status = 0)
}

if (modo == "probar-deseq2") {
  nuc <- suppressWarnings(as.integer(if (is.null(opc$nucleos)) "4" else opc$nucleos))
  if (is.na(nuc) || nuc < 1) stop("--nucleos tiene que ser un entero >= 1", call. = FALSE)
  set.seed(SEMILLA_SELECCION)
  pac_g <- sample(unique(paciente), round(0.8 * uniqueN(paciente)))   # los mismos 4/5 que --medir
  sel <- which(paciente %in% pac_g)
  validar_pares(paciente[sel], condicion[sel])
  formas <- c("actual", "paralelo", "glmGamPoi")
  res <- list(); seg <- c(); nota <- c()
  for (fo in formas) {
    if (fo == "glmGamPoi" && !requireNamespace("glmGamPoi", quietly = TRUE)) { nota[fo] <- "paquete no instalado"; next }
    aviso("probar DESeq2: %s (%d pares%s)", fo, length(sel) / 2, if (fo == "paralelo") sprintf(", %d núcleos", nuc) else "")
    t0 <- proc.time()[["elapsed"]]
    res[[fo]] <- suppressWarnings(de_pareada(cont[, sel, drop = FALSE], paciente[sel], condicion[sel], ajuste = fo, nucleos = nuc))
    seg[fo] <- proc.time()[["elapsed"]] - t0
    nota[fo] <- ""
  }
  ref <- res$actual; gref <- ref[pasa == TRUE, gene]
  top_ref <- head(ref[order(-abs(stat), gene)]$gene, 200)
  pd1 <- rbindlist(lapply(formas, function(fo) {
    if (is.null(res[[fo]])) return(data.table(forma = fo, nucleos = NA_integer_, segundos = NA_real_, G = NA_integer_,
      jaccard_G = NA_real_, entran = NA_integer_, salen = NA_integer_, pearson_wald = NA_real_, spearman_wald = NA_real_,
      max_dif_wald = NA_real_, top200_wald_coinciden = NA_integer_, nota = nota[[fo]]))
    x <- res[[fo]]; gx <- x[pasa == TRUE, gene]
    st <- x$stat[match(ref$gene, x$gene)]; ok <- is.finite(st) & is.finite(ref$stat)
    data.table(forma = fo, nucleos = if (fo == "paralelo") nuc else 1L, segundos = round(seg[[fo]], 1), G = length(gx),
      jaccard_G = round(length(intersect(gx, gref)) / length(union(gx, gref)), 4),
      entran = length(setdiff(gx, gref)), salen = length(setdiff(gref, gx)),
      pearson_wald = round(cor(st[ok], ref$stat[ok]), 6), spearman_wald = round(cor(st[ok], ref$stat[ok], method = "spearman"), 6),
      max_dif_wald = signif(max(abs(st[ok] - ref$stat[ok])), 4),
      top200_wald_coinciden = length(intersect(head(x[order(-abs(stat), gene)]$gene, 200), top_ref)), nota = nota[[fo]])
  }))
  pd1[, veces_mas_rapido := round(pd1[forma == "actual", segundos] / segundos, 2)]
  pd2 <- rbindlist(lapply(setdiff(names(res), "actual"), function(fo) {
    gx <- res[[fo]][pasa == TRUE, gene]
    d <- c(setdiff(gx, gref), setdiff(gref, gx))
    if (!length(d)) return(NULL)
    data.table(forma = fo, gene = d, en_actual = d %in% gref, en_forma = d %in% gx,
               padj_actual = ref$padj[match(d, ref$gene)], padj_forma = res[[fo]]$padj[match(d, res[[fo]]$gene)],
               log2FC_actual = ref$log2FC[match(d, ref$gene)])
  }))
  if (!nrow(pd2)) pd2 <- data.table(forma = character(0), gene = character(0), en_actual = logical(0), en_forma = logical(0),
                                    padj_actual = numeric(0), padj_forma = numeric(0), log2FC_actual = numeric(0))
  fwrite(pd1, file.path(opc$salida, "PD1_tiempos_y_G.tsv"), sep = "\t")
  fwrite(pd2, file.path(opc$salida, "PD2_genes_distintos.tsv"), sep = "\t")
  o <- options(width = 10000)
  writeLines(c(sprintf("Prueba de formas de ajustar DESeq2 (%s, %d pares = 4/5 de los pacientes, como un grupo de A1; %d genes tras el filtro de baja expresión), %s",
                       opc$cohorte, length(sel) / 2, nrow(cont), format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Comparación con la forma actual (DESeq() por defecto, un núcleo) [PD1_tiempos_y_G.tsv]:", capture.output(print(pd1)), "",
               sprintf("Genes que entran o salen de G respecto del actual: %d filas [PD2_genes_distintos.tsv].", nrow(pd2))),
             file.path(opc$salida, "probar_deseq2.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_probar_deseq2.txt"))
  aviso("Listo. Informe en %s", file.path(opc$salida, "probar_deseq2.txt"))
  quit(save = "no", status = 0)
}

if (modo == "probar-boruta") {
  if (is.null(opc$g_desde)) stop("Falta --g-desde (D3_boruta_por_gen.tsv del diagnóstico)", call. = FALSE)
  if (!file.exists(opc$g_desde)) stop("No existe ", opc$g_desde, call. = FALSE)
  d3 <- fread(opc$g_desde)
  # D3 de antes de H1 trae abs_wald (DESeq2); desde H1, abs_estadistico (limma). Se acepta cualquiera.
  if (!("abs_estadistico" %in% names(d3)) && "abs_wald" %in% names(d3)) setnames(d3, "abs_wald", "abs_estadistico")
  if (!all(c("gene", "abs_estadistico") %in% names(d3))) stop(opc$g_desde, " no tiene las columnas gene y abs_estadistico (o abs_wald)", call. = FALSE)
  falta <- setdiff(d3$gene, rownames(v))
  if (length(falta)) stop(length(falta), " genes de --g-desde no están en la VST de la cohorte (p. ej., ", falta[1], ")", call. = FALSE)
  validar_pares(paciente, condicion)
  genesG <- d3$gene; G <- length(genesG)
  y <- factor(condicion, levels = c("normal", "tumor"))
  entradas <- list(centrada = t(centrar_por_paciente(v[genesG, , drop = FALSE], paciente)),
                   sin_centrar = t(v[genesG, , drop = FALSE]))
  dif <- diferencia_pareada(v[genesG, , drop = FALSE], paciente, condicion)
  separa <- rownames(dif)[apply(dif, 1, function(z) all(z > 0) || all(z < 0))]
  top_wald <- head(d3[order(-abs_estadistico, gene)]$gene, 200)
  variantes <- data.table(variante = c("B1", "B2", "B3", "B4"), entrada = c("centrada", "centrada", "sin_centrar", "sin_centrar"),
                          arboles = c(500L, 5000L, 500L, 5000L))
  semillas <- SEMILLA_SELECCION + 0:1
  filas <- list(); conf <- list(); avs <- list()
  for (i in seq_len(nrow(variantes))) for (sem in semillas) {
    vr <- variantes[i]
    aviso("probar Boruta: %s (%s, %d árboles), semilla %d", vr$variante, vr$entrada, vr$arboles, sem)
    avisos <- character(0)
    t0 <- proc.time()[["elapsed"]]
    bo <- withCallingHandlers(ordenar_boruta(entradas[[vr$entrada]], y, sem, vr$arboles),
                              warning = function(w) { avisos <<- c(avisos, conditionMessage(w)); invokeRestart("muffleWarning") })
    seg <- proc.time()[["elapsed"]] - t0
    H <- bo$modelo$ImpHistory
    reales <- H[, setdiff(colnames(H), c("shadowMax", "shadowMean", "shadowMin")), drop = FALSE]
    cg <- bo$orden[decision == "Confirmed", gene]
    filas[[length(filas) + 1]] <- data.table(variante = vr$variante, entrada = vr$entrada, arboles = vr$arboles, semilla = sem,
      segundos = round(seg, 1), rondas = nrow(H), confirmados = length(cg), tentativos = sum(bo$orden$decision == "Tentative"),
      rechazados = sum(bo$orden$decision == "Rejected"),
      pct_importancias_0 = round(100 * sum(is.finite(reales) & reales == 0) / sum(is.finite(reales)), 1),
      avisos_nan = sum(grepl("NA\\(s\\) or NaN", avisos)),
      mediana_shadowMax = round(median(H[, "shadowMax"], na.rm = TRUE), 4),
      confirmados_separadores = sum(cg %in% separa), confirmados_en_top200_wald = sum(cg %in% top_wald))
    conf[[length(conf) + 1]] <- data.table(variante = rep(vr$variante, length(cg)), semilla = rep(sem, length(cg)), gene = cg,
                                           separa_sin_error = cg %in% separa)
    if (length(avisos)) avs[[length(avs) + 1]] <- data.table(variante = vr$variante, semilla = sem, aviso = substr(avisos, 1, 200))[, .(veces = .N), by = .(variante, semilla, aviso)]
  }
  pb1 <- rbindlist(filas); pb3 <- rbindlist(conf)
  pb4 <- if (length(avs)) rbindlist(avs) else data.table(variante = character(0), semilla = integer(0), aviso = character(0), veces = integer(0))
  jac <- function(a, b) if (!length(union(a, b))) NA_real_ else length(intersect(a, b)) / length(union(a, b))
  pb2 <- pb1[, .(sin_avisos_nan = all(avisos_nan == 0), sombra_mayor_0 = all(mediana_shadowMax > 0), confirma_alguno = all(confirmados >= 1),
                 confirmados_semilla_1 = confirmados[1], confirmados_semilla_2 = confirmados[2]), by = .(variante, entrada, arboles)]
  pb2[, jaccard := vapply(variante, function(vv) jac(pb3[variante == vv & semilla == semillas[1], gene],
                                                      pb3[variante == vv & semilla == semillas[2], gene]), numeric(1))]
  pb2[, estable := !is.na(jaccard) & jaccard >= 0.8]
  pb2[, cumple := sin_avisos_nan & sombra_mayor_0 & confirma_alguno & estable]
  pb2[, elegida := FALSE]
  if (any(pb2$cumple)) pb2[which(cumple)[1], elegida := TRUE]
  pb2[, jaccard := round(jaccard, 3)]
  dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
  fwrite(pb1, file.path(opc$salida, "PB1_variantes.tsv"), sep = "\t")
  fwrite(pb2, file.path(opc$salida, "PB2_criterio.tsv"), sep = "\t")
  fwrite(pb3, file.path(opc$salida, "PB3_confirmados.tsv"), sep = "\t")
  fwrite(pb4, file.path(opc$salida, "PB4_avisos.tsv"), sep = "\t")
  conclusion <- if (any(pb2$elegida)) sprintf("Variante elegida por el criterio: %s (%s, %d árboles).", pb2[elegida == TRUE, variante],
                                              pb2[elegida == TRUE, entrada], pb2[elegida == TRUE, arboles]) else
    "Ninguna variante cumple el criterio: se evalúa otro método (decisión del usuario, 07/12, 21:07)."
  o <- options(width = 10000)
  writeLines(c(sprintf("Prueba de variantes de Boruta (%s, %d pares, G = %d de %s), %s", opc$cohorte, nrow(pares), G, opc$g_desde,
                       format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Genes de G que separan tumor y normal en todos los pares: %d. Semillas: %s.", length(separa), paste(semillas, collapse = ", ")),
               "Criterio (fijado antes de correr): sin avisos NaN, mediana de shadowMax > 0, al menos 1 confirmado y Jaccard >= 0,8 entre semillas; la más simple en el orden B1, B2, B3, B4.", "",
               "Por variante y semilla [PB1_variantes.tsv]:", capture.output(print(pb1)), "",
               "Criterio por variante [PB2_criterio.tsv]:", capture.output(print(pb2)), "", conclusion, "",
               sprintf("Confirmados por variante y semilla: PB3_confirmados.tsv. Avisos: PB4_avisos.tsv (%d filas).", nrow(pb4))),
             file.path(opc$salida, "probar_boruta.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_probar_boruta.txt"))
  aviso("Listo. %s Informe en %s", conclusion, file.path(opc$salida, "probar_boruta.txt"))
  quit(save = "no", status = 0)
}

if (modo == "diagnosticar") {
  avisos <- character(0)
  atrapar <- function(expr) withCallingHandlers(expr, warning = function(w) {
    avisos <<- c(avisos, conditionMessage(w)); invokeRestart("muffleWarning") })
  tiempos <- list()
  cron <- function(nombre, expr) {
    t0 <- proc.time()[["elapsed"]]; r <- atrapar(expr)
    tiempos[[nombre]] <<- proc.time()[["elapsed"]] - t0; r
  }
  validar_pares(paciente, condicion)
  # (08/12, 20:50, H1) el filtro es filtro_S (limma-voom), igual que en aplicar_S; el método 3, su |t|.
  aviso("diagnóstico: filtro pareado %s (%d pares)", FILTRO_S, nrow(pares))
  de <- cron(sprintf("filtro pareado %s (da G)", FILTRO_S), filtro_S(cont, paciente, condicion))
  g <- de[pasa == TRUE]; G <- nrow(g)
  if (G < 3) stop(sprintf("G = %d genes pasan el filtro; no alcanza", G), call. = FALSE)
  # (22:05) mismas entradas que aplicar_S: Boruta con la VST sin centrar y BORUTA_ARBOLES (B4); elastic net centrada.
  # El diagnóstico del 07/12, 20:17 se corrió con la versión anterior (Boruta centrada, 500 árboles).
  x <- t(v[g$gene, , drop = FALSE])
  x_cen <- t(centrar_por_paciente(v[g$gene, , drop = FALSE], paciente))
  y <- factor(condicion, levels = c("normal", "tumor"))
  aviso("diagnóstico: Boruta (G = %d)", G)
  bo <- cron("Boruta", ordenar_boruta(x, y, SEMILLA_SELECCION, BORUTA_ARBOLES))
  aviso("diagnóstico: elastic net, estadístico del filtro y consenso")
  en <- cron("elastic net", ordenar_enet(x_cen, y))
  wa <- cron("estadístico del filtro (orden)", ordenar_estadistico(g))
  lista <- cron("consenso (K, m y lista)", {
    K <- calcular_K(bo$confirmados, G); m <- calcular_m(3L, K, G)
    consenso(list(boruta = bo$orden[, .(gene, puesto)], enet = en[, .(gene, puesto)], estadistico = wa[, .(gene, puesto)]), K, m)
  })
  d1 <- data.table(paso = names(tiempos), segundos = round(unlist(tiempos), 1))
  d1 <- rbind(d1, data.table(paso = "total", segundos = round(sum(unlist(tiempos)), 1)))
  d1[, porcentaje := round(100 * segundos / segundos[.N], 1)]
  # Boruta
  b <- bo$modelo
  H <- b$ImpHistory
  reales <- H[, setdiff(colnames(H), c("shadowMax", "shadowMean", "shadowMin")), drop = FALSE]
  dif <- diferencia_pareada(v[g$gene, , drop = FALSE], paciente, condicion)
  signo_cte <- apply(dif, 1, function(z) all(z > 0) || all(z < 0))
  por_gen <- merge(bo$orden[, .(gene, mediana_importancia = mediana, decision, puesto_boruta = puesto)],
                   data.table(gene = colnames(reales), rondas_evaluado = colSums(is.finite(reales)),
                              rondas_importancia_0 = colSums(is.finite(reales) & reales == 0)), by = "gene")
  por_gen[, signo_constante := signo_cte[gene]]
  por_gen[, abs_estadistico := abs(g$stat[match(gene, g$gene)])]   # |t| de limma desde H1 (antes abs_wald)
  setorder(por_gen, puesto_boruta)
  top20 <- head(por_gen$mediana_importancia, 20)
  d2 <- data.table(G = G, K = K, m = m, en_interseccion = sum(lista$en_consenso), rondas = nrow(H),
                   confirmados = sum(por_gen$decision == "Confirmed"), tentativos = sum(por_gen$decision == "Tentative"),
                   rechazados = sum(por_gen$decision == "Rejected"),
                   pct_importancias_0 = round(100 * sum(is.finite(reales) & reales == 0) / sum(is.finite(reales)), 1),
                   genes_siempre_0 = sum(por_gen$rondas_importancia_0 == por_gen$rondas_evaluado),
                   mediana_shadowMax = round(median(H[, "shadowMax"], na.rm = TRUE), 3),
                   mediana_importancia_top20 = round(median(top20), 3),
                   max_importancia_mediana = round(max(por_gen$mediana_importancia), 3))
  d4 <- data.table(G = G, signo_constante = sum(signo_cte), pct_signo_constante = round(100 * mean(signo_cte), 1),
                   tumor_siempre_mayor = sum(apply(dif, 1, function(z) all(z > 0))),
                   tumor_siempre_menor = sum(apply(dif, 1, function(z) all(z < 0))),
                   signo_constante_entre_20_mejores_estadistico = sum(signo_cte[head(wa$gene, 20)]))
  d5 <- if (length(avisos)) data.table(aviso = substr(avisos, 1, 200))[, .(veces = .N), by = aviso] else data.table(aviso = character(0), veces = integer(0))
  fwrite(d1, file.path(opc$salida, "D1_tiempos_por_paso.tsv"), sep = "\t")
  fwrite(d2, file.path(opc$salida, "D2_boruta_resumen.tsv"), sep = "\t")
  fwrite(por_gen, file.path(opc$salida, "D3_boruta_por_gen.tsv"), sep = "\t")
  fwrite(d4, file.path(opc$salida, "D4_separacion.tsv"), sep = "\t")
  fwrite(d5, file.path(opc$salida, "D5_avisos.tsv"), sep = "\t")
  o <- options(width = 10000)
  writeLines(c(sprintf("Diagnóstico de S (%s, %d pares), %s", opc$cohorte, nrow(pares), format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Genes comunes: %d; después del filtro de baja expresión: %d; VST: %.1f s", length(comunes), nrow(cont), seg_vst), "",
               "Tiempo por paso [D1_tiempos_por_paso.tsv]:", capture.output(print(d1)), "",
               "Boruta [D2_boruta_resumen.tsv; por gen en D3_boruta_por_gen.tsv]:", capture.output(print(d2)), "",
               "Genes de G con el mismo signo de tumor - normal en todos los pares [D4_separacion.tsv]:", capture.output(print(d4)), "",
               sprintf("Avisos de R [D5_avisos.tsv]: %d mensajes distintos", nrow(d5)), capture.output(print(d5))),
             file.path(opc$salida, "diagnosticar.txt"))
  options(o)
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_diagnosticar.txt"))
  aviso("Listo. Informe en %s", file.path(opc$salida, "diagnosticar.txt"))
  quit(save = "no", status = 0)
}

medir_S <- function(sel, etiqueta) {
  avisos <- character(0)
  t0 <- proc.time()[["elapsed"]]
  s <- withCallingHandlers(
    aplicar_S(cont[, sel, drop = FALSE], v[, sel, drop = FALSE], paciente[sel], condicion[sel]),
    warning = function(w) { avisos <<- c(avisos, conditionMessage(w)); invokeRestart("muffleWarning") })
  seg <- proc.time()[["elapsed"]] - t0
  av <- if (length(avisos)) data.table(aplicacion = etiqueta, aviso = substr(avisos, 1, 200))[, .(veces = .N), by = .(aplicacion, aviso)] else
    data.table(aplicacion = character(0), aviso = character(0), veces = integer(0))
  list(fila = data.table(aplicacion = etiqueta, pares = length(sel) / 2, segundos = round(seg, 1),
                         G = s$G, confirmados_boruta = s$confirmados, K = s$K, m = s$m,
                         en_interseccion = s$en_interseccion, avisos = length(avisos)), avisos = av)
}

aviso("S con todos los pares (como A2)")
r1 <- medir_S(seq_along(paciente), "todos los pares (A2)")
set.seed(SEMILLA_SELECCION)
pac_g <- sample(unique(paciente), round(0.8 * uniqueN(paciente)))
aviso("S con 4/5 de los pacientes (como un grupo de A1)")
r2 <- medir_S(which(paciente %in% pac_g), "4/5 de los pacientes (un grupo de A1)")

med <- rbind(r1$fila, r2$fila)
med[, segundos_vst_una_vez := round(seg_vst, 1)]
av <- rbind(r1$avisos, r2$avisos)
fwrite(med, file.path(opc$salida, "medicion_S.tsv"), sep = "\t")
fwrite(av, file.path(opc$salida, "avisos_S.tsv"), sep = "\t")
seg_a1 <- r2$fila$segundos
est <- data.table(opcion = c("una corrida del procedimiento (A1: 50 grupos x 2 cohortes + A2: 2)",
                             "nivel 4 completo (100 repeticiones)", "nivel 4, opción a (n fijo: 100 x 2 A2)",
                             "nivel 4, opción b (20 repeticiones completas)"),
                  aplicaciones_S = c(102, 10200, 200, 2040))
est[, horas_estimadas := round(aplicaciones_S * seg_a1 / 3600, 1)]
fwrite(est, file.path(opc$salida, "estimacion_tiempos.tsv"), sep = "\t")
writeLines(c(sprintf("Medición de S (%s), %s", opc$cohorte, format(Sys.time(), "%Y-%m-%d %H:%M")),
             sprintf("Genes comunes entre %s: %d; después del filtro de baja expresión: %d", paste(opc$comunes, collapse = ", "), length(comunes), nrow(cont)),
             sprintf("VST (una vez): %.1f s", seg_vst), "",
             "Aplicaciones de S [medicion_S.tsv]:", capture.output(print(med)), "",
             "Estimación (calculada por el script con el tiempo del grupo de A1; la cohorte de 4/5 y la otra cohorte pueden tardar distinto) [estimacion_tiempos.tsv]:",
             capture.output(print(est)), "",
             sprintf("Avisos de R (mensaje y cantidad) [avisos_S.tsv]: %d mensajes distintos", nrow(av)), capture.output(print(av))),
           file.path(opc$salida, "medir.txt"))
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_medir.txt"))
aviso("Listo. Informe en %s", file.path(opc$salida, "medir.txt"))

# =============================================================================
# revisar_panel.R  (script 9; 2026-12-13, 22:30)
# Revisión del panel después de la selección (diseno_analisis.md §1 "Scripts de la selección y la validación", 07/12, 19:01;
# alcance decidido el 13/12, 21:44, usuario: opción b, las seis partes). Cuatro modos; cada uno se corre por separado.
#
# --tecnico (partes i y ii), por cohorte. Genes de --paneles (nombre=tabla con columna gene).
#   (i) Marcado técnico P1–P4 (lógica decidida el 16/11; decisión 5 del 16/11; E7 del 01/12):
#     P1  ¿la variable técnica está alineada con tumor/normal dentro de los pares? TCGA y CPTAC: se lee de la exploración
#         (10b_familias.tsv, columna alineada; vía iii); no se recalcula. Seo (no pasó por el script 4, decisión del 07/12,
#         19:22): se calcula acá con la misma lógica: grupos -> pares discordantes y binomial 50 % por grupo; continuas ->
#         Wilcoxon de rangos con signo sobre Δ = valor(tumor) - valor(normal); BH sobre todas las pruebas de Seo; alineada si
#         q < 0,05. Variables de Seo (diseno_Seo.tsv): serie, lote (decididas el 07/12) y servidor, tanda, intento y relanzada
#         (variables de procesamiento en Galaxy, agregadas por Claude: son de nivel muestra y podrían estar alineadas).
#     Solo las variables alineadas pasan a P2–P4 (si no hay ninguna, ningún gen puede ser clasificador técnico en esa cohorte).
#     P2  ¿la variable mueve el gen? Dentro de cada condición: grupos -> Kruskal-Wallis con η²_H (grupos de >= 3 muestras);
#         continuas -> Spearman. BH por cohorte sobre gen x variable x condición.
#     P3  ¿lo mueve en la dirección que agranda la diferencia tumor - normal? x = s * d, con d = VST(tumor) - VST(normal) y
#         s = signo de la mediana de d (x > 0 = el par separa en la dirección del gen). Grupos -> pares discordantes contra
#         concordantes: A = P(x discordante > x concordante) y p de Mann-Whitney (con dos grupos el KW es esa prueba; se
#         informa A, decisión 5); continuas -> Spearman de x con sΔ * Δ (sΔ = signo de la mediana de Δ). Agranda si A > 0,5
#         (o rho > 0) con q < 0,05. BH por cohorte sobre gen x variable. Mínimo 3 pares por grupo.
#     P4  ¿cuánto? Grupos: (mediana x discordantes - mediana x concordantes) / mediana x de todos; y la proporción de pares
#         concordantes con x > 0 (¿sigue separando solo con ellos?). Continuas (pendiente (d) del 16/11, propuesta de Claude):
#         pendiente de Theil-Sen de x sobre sΔ * Δ por la mediana de sΔ * Δ, sobre la mediana de x; y la proporción con x > 0
#         en los pares con |Δ| por debajo de la mediana (detalle de Claude).
#     Marcado: P1, P2 y P3 -> "posible clasificador técnico" (con el peso de P4); P2 sin P3 -> "variación técnica, sin marcar".
#   (ii) Contaminación por métricas (decisión 1 del 15/11): Spearman de d con Δ de cada una de las 11 métricas técnicas, por
#     gen, BH por cohorte sobre gen x métrica; dirección (x contra sΔ * Δ) y peso (Theil-Sen, como arriba). Se informa como
#     asociación, SIN marcar genes (cómo entran las métricas al marcado quedó abierto el 16/11; propuesta de Claude del 13/12:
#     una asociación con una métrica de composición puede ser técnica o biológica).
#   Opciones: --cohorte --datos --pares --paneles --metricas <2b_metricas_por_archivo.tsv> y, según la cohorte,
#     --familias <10b_familias.tsv> --valores <14base_archivo_por_familia.tsv> (TCGA, CPTAC) o --diseno-seo <diseno_Seo.tsv>.
#   Salidas en --salida/tecnico_<cohorte>/: T1_P1_variables.tsv, T2_marcado.tsv (gen x variable), T3_metricas.tsv,
#     T4_resumen_genes.tsv, tecnico.txt, sessionInfo_tecnico.txt.
#
# --subgrupos (partes iii y iv), con las salidas de --rotacion (R7_predicciones.tsv, R10_clinica_armonizada.tsv, R4_versiones.tsv).
#   (iii) Rendimiento por subgrupo clínico en la prueba (§13.5): AUC, sensibilidad y especificidad por sexo, tabaquismo,
#     estadio y edad (< 65 / >= 65 años; corte de Claude), con IC 95 % por bootstrap por paciente (--bootstrap, 2000), y la
#     diferencia entre los dos niveles con su IC (bootstrap independiente en cada nivel). Con el umbral de la rotación.
#   (iv) Sensibilidad (§13.6, punto 4): versión principal contra secundaria (sin genes marcados) en los mismos pacientes:
#     diferencia de AUC, sensibilidad y especificidad con IC por bootstrap pareado por paciente.
#   Opciones: --rotaciones <carpetas de rotación> --bootstrap --salida. Salidas en --salida/subgrupos/: S1_subgrupos.tsv,
#     S2_diferencias.tsv, S3_principal_secundaria.tsv, figuras/auc_subgrupos_<prueba>.png, subgrupos.txt.
#
# --paneles-subgrupo (parte v; §13.5): S aplicado solo a un nivel de la variable y solo al otro, con el mismo número de pares m
#   (el menor de los dos; el nivel más grande se submuestrea una vez con la semilla), panel = primeros n genes de cada lista;
#   Jaccard entre los dos paneles contra el Jaccard entre dos mitades al azar de m pares sacadas de los dos niveles juntos
#   (--repeticiones, 10 por defecto; cada repetición son 2 corridas de S). p empírico = (1 + repeticiones con Jaccard <= el
#   observado) / (1 + repeticiones): un Jaccard más bajo que el de mitades al azar sugiere paneles propios de cada nivel.
#   n = largo del panel de la cohorte (--seleccion cohorte_<X>.rds) o --n-panel. Variables con < --min-pares (10) pares en
#   algún nivel no se corren (se informa). VST y filtro una vez con todos los pares de la cohorte (como en A1, 09/12).
#   Opciones: --cohorte --datos --pares --diseno <carpetas con diseno_<cohorte>.tsv> [--variables sexo tabaquismo estadio]
#     [--seleccion | --n-panel] --repeticiones --min-pares --salida. Salidas en --salida/paneles_subgrupo_<cohorte>/:
#     PS1_jaccard.tsv, PS2_paneles.tsv, PS3_nulo.tsv, paneles_subgrupo.txt. Retoma: cada corrida de S queda en
#     corridas/<clave>.rds; si se corta, el mismo comando sigue desde ahí.
#
# --sin-par (parte vi, opcional en el diseño): los tumores sin par de la cohorte de prueba, con los modelos de la rotación
#   (rotacion_<prueba>.rds). VST de la prueba recalculada con los pares MÁS los tumores sin par (mismos genes que en la
#   rotación: filtro de los pares más los del panel) y centrada con el promedio de las muestras pareadas, como en la rotación.
#   Se informa la sensibilidad en los sin par (son todos tumores) y, como control, las métricas de los pares con esta VST
#   (tienen que parecerse a R6). Detalle de Claude: la VST cambia un poco al sumar muestras (blind = TRUE, sin etiquetas).
#   Opciones: --rotacion <carpeta> --datos --pares --tabla-sin-par <conjunto_analisis_sin_par.tsv> --bootstrap --salida.
#   (13/12, 22:10: la opción se llamaba --sin-par, igual que el modo, y leer_opcion encontraba dos; se renombró.)
#   Salidas en --salida/sin_par_<prueba>/: SP1_predicciones.tsv, SP2_metricas.tsv, sin_par.txt.
#
# --estabilidad (niveles 3 y 4 de estabilidad, diseno_analisis.md §1 del 13/11; opción "a)" decidida por el usuario el 14/12,
#   11:55): repetir la selección del panel de una rotación con remuestreo de pacientes. En cada repetición r se sortea, sin
#   reposición, la fracción --fraccion (0,8) de los pares de cada cohorte de entrenamiento (semilla SEMILLA_SELECCION + 6000 + r),
#   se aplica S a cada cohorte con esos pares y se arma el panel como en B (panel_rotacion: intersección de los primeros n de
#   cada lista, sin signo opuesto, completado por puesto promedio), con n fijo = n* de cada cohorte (--n-panel, o el largo del
#   panel de --selecciones). Simplificación declarada: no se repite A1 (n no se vuelve a elegir) y el filtro y la VST se hacen una
#   vez con todos los pares (como en A1). Nivel 4: Jaccard entre los paneles de todas las repeticiones y de cada uno con el panel
#   entregado (--principal, R1_panel.tsv). Nivel 3: frecuencia de cada gen en los paneles de las repeticiones. Cada S queda en
#   corridas/<cohorte>_rep<r>.rds: con --solo <cohorte> se corren solo las de esa cohorte (para repartir entre dos PC) y
#   --desde/--hasta limitan las repeticiones; el informe se arma con las repeticiones que tienen las dos cohortes.
#   Opciones: --cohortes <c1> <c2> --datos --pares [--selecciones | --n-panel n1 n2] --principal --repeticiones (50) --fraccion
#     [--solo] [--desde --hasta] --salida. Salidas en --salida/estabilidad_<c1>_<c2>/: E1_paneles.tsv, E2_frecuencia_genes.tsv,
#     E3_jaccard.tsv, E4_jaccard_pares.tsv, estabilidad.txt.
# --pureza (14/12, decisión "a)" del usuario, 12:25): puntajes ESTIMATE (Yoshihara et al., 2013; paquete tidyestimate)
#   estromal, inmune y su suma por muestra, con log2(CPM + 1) de cada cohorte y símbolos de msigdbr (o --simbolos gen\tsimbolo).
#   ESTIMATE ordena los genes dentro de cada muestra (ssGSEA), así que depende menos del procesamiento de cada cohorte que los
#   niveles absolutos; igual, la comparación entre cohortes es descriptiva. Sin corrección por largo de gen (igual en las tres).
#   Preguntas: (1) por condición, Seo contra cada otra cohorte (medianas, A de Vargha y Delaney, p de Mann-Whitney);
#   (1b) tumor contra normal dentro de cada cohorte (pareado); (2) en cada cohorte de prueba, tumores falsos negativos contra
#   verdaderos positivos del panel principal con ridge (R7) y, en Seo, por sexo y tabaquismo; (3) Spearman entre la probabilidad
#   de tumor y cada puntaje, en los tumores y en los normales. Todo descriptivo, sin corrección por comparaciones múltiples.
#   Opciones: --cohortes --datos --pares --rotaciones <carpetas con R7 y R10> [--simbolos] --salida. Salidas en
#   --salida/pureza/: PZ1_puntajes.tsv, PZ2_entre_cohortes.tsv, PZ3_tumor_normal.tsv, PZ4_falsos_negativos.tsv,
#   PZ5_spearman.tsv, PZ6_seo_subgrupos.tsv, figuras/, pureza.txt.
# Regla del 12/12 (Nygaard): ningún p sobre datos centrados sin ese factor en el modelo. Acá todos los p son sobre d (la
#   diferencia del propio par) o dentro de una condición; las predicciones centradas se usan solo para clasificar.
# Semillas (detalle de Claude): bootstrap SEMILLA_SELECCION + 4000; paneles por subgrupo SEMILLA_SELECCION + 5000 (+ repetición).
# Uso (desde TFM_LUAD), ejemplos:
#   Rscript scripts/revisar_panel.R --tecnico --cohorte TCGA-LUAD --datos ../datos_gdc \
#     --pares resultados/exploracion/conjunto_equivalencia/tablas/conjunto_analisis_pares.tsv \
#     --paneles TCGA=resultados/seleccion/cohorte_TCGA-LUAD/C7_panel_cohorte.tsv rot_Seo=resultados/seleccion/rotacion_Seo/R4_versiones.tsv \
#     --familias resultados/exploracion/variables/tablas/10b_familias.tsv \
#     --valores resultados/exploracion/variables/tablas/14base_archivo_por_familia.tsv \
#     --metricas resultados/exploracion/metricas/tablas/2b_metricas_por_archivo.tsv --salida resultados/revision
#   Rscript scripts/revisar_panel.R --subgrupos --rotaciones resultados/seleccion/rotacion_Seo ... --salida resultados/revision
# Prueba: scripts/pruebas/probar_revisar_panel.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
source(file.path("scripts", "funciones_seleccion.R"), encoding = "UTF-8")
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre, defecto = NULL, multiple = FALSE) {
  i <- which(args == paste0("--", nombre)); if (!length(i)) return(defecto)
  fin <- i + 1; while (fin <= length(args) && !startsWith(args[fin], "--")) fin <- fin + 1
  if (fin - 1 < i + 1) stop("Falta el valor de --", nombre, call. = FALSE)
  v <- args[(i + 1):(fin - 1)]; if (multiple) v else v[1]
}
aviso <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")
MODOS <- c("tecnico", "subgrupos", "paneles-subgrupo", "sin-par", "estabilidad", "pureza")
modo <- MODOS[vapply(MODOS, function(m) paste0("--", m) %in% args, logical(1))]
if (length(modo) != 1) stop("Indicar un modo: ", paste0("--", MODOS, collapse = ", "), call. = FALSE)
sal <- leer_opcion("salida"); if (is.null(sal)) stop("Falta --salida", call. = FALSE)
B <- suppressWarnings(as.integer(leer_opcion("bootstrap", "2000")))
if (is.na(B) || B < 10) stop("--bootstrap tiene que ser un entero >= 10", call. = FALSE)
MIN_GRUPO_R <- 3L
METRICAS <- c("pct_asignadas", "pct_sin_gen", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas", "frac_hebra2",
              "lecturas_totales_M", "genes_detectados", "pct_mito", "pct_ribosomal", "pct_gen_top")
VARIABLES_SEO <- c("serie", "lote", "servidor", "tanda", "intento", "relanzada")
sin_version <- function(x) sub("\\..*$", "", x)
buscar <- function(dirs, nombre) { f <- file.path(dirs, nombre); f <- f[file.exists(f)]
  if (!length(f)) stop("No encuentro ", nombre, " en ", paste(dirs, collapse = ", "), call. = FALSE); f[1] }
escribir_tabla <- function(t, dir, nombre) fwrite(t, file.path(dir, nombre), sep = "\t")
imprimir <- function(t, n = 200) { o <- options(width = 10000); on.exit(options(o)); capture.output(print(t, nrows = n)) }

# ---- estadística chica ---------------------------------------------------------------------------
kw_eta <- function(v, g) {   # Kruskal-Wallis con η²_H sobre los grupos de >= 3 valores
  ok <- !is.na(v) & !is.na(g); v <- v[ok]; g <- as.character(g[ok])
  tb <- table(g); g_ok <- names(tb)[tb >= MIN_GRUPO_R]; k <- length(g_ok)
  sel <- g %in% g_ok; v <- v[sel]; g <- g[sel]; n <- length(v)
  if (k < 2 || n <= k || length(unique(v)) < 2) return(list(eta2 = NA_real_, p = NA_real_, k = k, n = n))
  kw <- suppressWarnings(kruskal.test(v, factor(g)))
  list(eta2 = (unname(kw$statistic) - k + 1) / (n - k), p = kw$p.value, k = k, n = n)
}
rho_sp <- function(x, y) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) return(list(rho = NA_real_, p = NA_real_, n = length(x)))
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); list(rho = unname(ct$estimate), p = ct$p.value, n = length(x))
}
prob_mayor <- function(x, y) {   # A = P(x > y), empates 1/2; p de Mann-Whitney
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < MIN_GRUPO_R || length(y) < MIN_GRUPO_R) return(list(A = NA_real_, p = NA_real_))
  rk <- rank(c(x, y)); nx <- length(x)
  list(A = (sum(rk[seq_len(nx)]) - nx * (nx + 1) / 2) / (nx * length(y)), p = suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value))
}
theil_sen <- function(x, y) {   # pendiente de y sobre x
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 3) return(NA_real_)
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE); dx <- x[ij[, 2]] - x[ij[, 1]]
  s <- (y[ij[, 2]] - y[ij[, 1]])[dx != 0] / dx[dx != 0]; if (!length(s)) NA_real_ else median(s)
}
bh <- function(p) { q <- rep(NA_real_, length(p)); ok <- !is.na(p); q[ok] <- p.adjust(p[ok], "BH"); q }

# ---- lectura de una cohorte (pares, VST de los pares con los genes del panel) ------------------------------
leer_paneles <- function(f_pan) {
  if (is.null(f_pan)) stop("Falta --paneles nombre=tabla", call. = FALSE)
  if (!all(grepl("=", f_pan))) stop("--paneles va como nombre=tabla", call. = FALSE)
  nom <- sub("=.*$", "", f_pan); arch <- sub("^[^=]*=", "", f_pan)
  rbindlist(lapply(seq_along(arch), function(i) { t <- fread(arch[i], colClasses = "character")
    if (!"gene" %in% names(t)) stop(arch[i], " necesita la columna gene", call. = FALSE)
    if ("version" %in% names(t)) t <- t[version == "principal" | version == "secundaria"][, panel := paste(nom[i], version, sep = "_")]
    else t[, panel := nom[i]]
    unique(t[, .(panel, gene)]) }))
}
preparar_cohorte <- function(co, dirs, f_pares, genes_extra = character()) {
  x <- readRDS(buscar(dirs, paste0("conteos_", co, ".rds"))); m <- x$conteos
  if (is.null(m)) stop("conteos_", co, ".rds no tiene $conteos", call. = FALSE)
  pp <- rbindlist(lapply(f_pares, fread, colClasses = "character"), fill = TRUE)[cohorte == co]
  if (!nrow(pp)) stop("No hay pares de ", co, " en --pares", call. = FALSE)
  arch <- c(pp$archivo_tumor, pp$archivo_normal); falta <- setdiff(arch, colnames(m))
  if (length(falta)) stop(co, ": ", length(falta), " archivos de los pares no están en la matriz", call. = FALSE)
  m <- m[, arch, drop = FALSE]
  pac <- c(pp$paciente, pp$paciente); cond <- rep(c("tumor", "normal"), each = nrow(pp))
  validar_pares(pac, cond)
  # genes del panel: por identificador completo o, si no está, sin versión
  ext <- genes_extra[genes_extra %in% rownames(m)]
  sv <- setdiff(genes_extra, ext); idx <- match(sin_version(sv), sin_version(rownames(m)))
  mapa <- c(setNames(ext, ext), setNames(rownames(m)[idx[!is.na(idx)]], sv[!is.na(idx)]))
  fb <- filtrar_baja_expresion(m); names(fb) <- rownames(m)
  keep <- fb | rownames(m) %in% mapa
  list(cont = m[keep, , drop = FALSE], vst = suppressMessages(vst_cohorte(m[keep, , drop = FALSE])), paciente = pac, condicion = cond,
       pares = pp, mapa = mapa, no_encontrados = setdiff(genes_extra, names(mapa)), filtro = setNames(unname(fb[unname(mapa)]), names(mapa)))
}

# =============================================================================
if (modo == "tecnico") {
  co <- leer_opcion("cohorte"); dirs <- leer_opcion("datos", multiple = TRUE); fp <- leer_opcion("pares", multiple = TRUE)
  f_met <- leer_opcion("metricas"); f_fam <- leer_opcion("familias"); f_val <- leer_opcion("valores"); f_seo <- leer_opcion("diseno-seo")
  if (is.null(co) || is.null(dirs) || is.null(fp) || is.null(f_met)) stop("Faltan --cohorte, --datos, --pares o --metricas", call. = FALSE)
  if (is.null(f_seo) && (is.null(f_fam) || is.null(f_val))) stop("Faltan --familias y --valores (o --diseno-seo para Seo)", call. = FALSE)
  dv <- file.path(sal, paste0("tecnico_", co)); dir.create(dv, recursive = TRUE, showWarnings = FALSE)
  pan <- leer_paneles(leer_opcion("paneles", multiple = TRUE))
  aviso("%s: conteos, pares y VST (%d genes de %d paneles)", co, uniqueN(pan$gene), uniqueN(pan$panel))
  X <- preparar_cohorte(co, dirs, fp, unique(pan$gene))
  genes <- names(X$mapa)
  pp <- X$pares; np <- nrow(pp)
  it <- seq_len(np); inn <- np + seq_len(np)                         # columnas: tumores 1..np, normales np+1..2np
  vst_g <- X$vst[unname(X$mapa), , drop = FALSE]; rownames(vst_g) <- genes
  d <- vst_g[, it, drop = FALSE] - vst_g[, inn, drop = FALSE]        # mismo orden de pacientes (los dos vienen de pp)
  s_gen <- sign(apply(d, 1, median)); s_gen[s_gen == 0] <- 1
  xg <- d * s_gen                                                    # x > 0: el par separa en la dirección del gen

  # ---- variables técnicas por archivo y P1
  if (!is.null(f_seo)) {
    dis <- fread(f_seo, colClasses = "character")
    vs <- intersect(VARIABLES_SEO, names(dis))
    val <- rbindlist(lapply(vs, function(v) data.table(archivo = dis$file_id, familia = v, representante = v, tipo = "grupos", valor = dis[[v]])))
    p1 <- rbindlist(lapply(vs, function(v) {
      vt <- val[familia == v][match(pp$archivo_tumor, archivo), valor]; vn <- val[familia == v][match(pp$archivo_normal, archivo), valor]
      ok <- !is.na(vt) & !is.na(vn); disc <- ok & vt != vn
      gr <- unique(c(vt[disc], vn[disc]))
      pg <- vapply(gr, function(g) { k <- sum(vt[disc] == g); n <- sum(vt[disc] == g | vn[disc] == g); if (n) binom.test(k, n)$p.value else NA_real_ }, 0)
      data.table(familia = v, representante = v, tipo = "grupos", pares_evaluables = sum(ok), concordantes = sum(ok & !disc),
                 discordantes = sum(disc), p_min = if (length(pg)) min(pg, na.rm = TRUE) else NA_real_, pruebas = length(pg), p_grupos = list(pg))
    }))
    todas <- unlist(p1$p_grupos); qq <- bh(todas); pos <- rep(seq_len(nrow(p1)), p1$pruebas); npr <- p1$pruebas
    qm <- vapply(seq_len(nrow(p1)), function(i) if (npr[i] > 0) min(qq[pos == i], na.rm = TRUE) else NA_real_, 0)
    p1[, q_min := qm][, p_grupos := NULL][, pruebas := NULL]
    p1[, alineada := !is.na(q_min) & q_min < 0.05][, origen := "calculada acá (Seo)"]
  } else {
    fam <- fread(f_fam)[cohorte == co]
    if (!nrow(fam)) stop("10b_familias.tsv no tiene filas de ", co, call. = FALSE)
    p1 <- fam[, .(familia, representante, tipo, pares_evaluables, concordantes, discordantes, q_min, alineada = as.logical(alineada))][, origen := "exploración (10b)"]
    al <- p1[alineada == TRUE, familia]
    val <- if (length(al)) fread(f_val, colClasses = c(valor = "character"))[cohorte == co & familia %in% al, .(archivo, familia, representante, tipo, valor)] else
      data.table(archivo = character(), familia = character(), representante = character(), tipo = character(), valor = character())
  }
  escribir_tabla(p1, dv, "T1_P1_variables.tsv")
  alineadas <- p1[alineada == TRUE]

  # ---- P2–P4 por gen x variable alineada
  filas <- list()
  for (j in seq_len(nrow(alineadas))) {
    f <- alineadas$familia[j]; tp <- alineadas$tipo[j]; vv <- val[familia == f]
    v_arch <- vv$valor[match(colnames(X$cont), vv$archivo)]
    vt <- v_arch[it]; vn <- v_arch[inn]
    for (g in genes) {
      e <- vst_g[g, ]; x <- xg[g, ]
      if (tp == "grupos") {
        p2t <- kw_eta(e[it], vt); p2n <- kw_eta(e[inn], vn)
        ok <- !is.na(vt) & !is.na(vn); disc <- ok & vt != vn; conc <- ok & vt == vn
        a <- prob_mayor(x[disc], x[conc])
        peso <- if (sum(disc) >= MIN_GRUPO_R && sum(conc) >= MIN_GRUPO_R) (median(x[disc]) - median(x[conc])) / median(x) else NA_real_
        filas[[length(filas) + 1]] <- data.table(gene = g, familia = f, representante = alineadas$representante[j], tipo = tp,
          p2_tumor_efecto = p2t$eta2, p2_tumor_p = p2t$p, p2_normal_efecto = p2n$eta2, p2_normal_p = p2n$p,
          p3_efecto = a$A, p3_p = a$p, pares_discordantes = sum(disc), pares_concordantes = sum(conc),
          p4_peso = peso, p4_separa_sin_tecnica = if (sum(conc)) mean(x[conc] > 0) else NA_real_)
      } else {
        nt <- suppressWarnings(as.numeric(vt)); nn <- suppressWarnings(as.numeric(vn))
        p2t <- rho_sp(e[it], nt); p2n <- rho_sp(e[inn], nn)
        delta <- nt - nn; sd_ <- sign(median(delta, na.rm = TRUE)); if (is.na(sd_) || sd_ == 0) sd_ <- 1
        r3 <- rho_sp(x, sd_ * delta); pend <- theil_sen(sd_ * delta, x)
        chico <- !is.na(delta) & abs(delta) <= median(abs(delta), na.rm = TRUE)
        filas[[length(filas) + 1]] <- data.table(gene = g, familia = f, representante = alineadas$representante[j], tipo = tp,
          p2_tumor_efecto = p2t$rho, p2_tumor_p = p2t$p, p2_normal_efecto = p2n$rho, p2_normal_p = p2n$p,
          p3_efecto = r3$rho, p3_p = r3$p, pares_discordantes = NA_integer_, pares_concordantes = NA_integer_,
          p4_peso = pend * median(sd_ * delta, na.rm = TRUE) / median(x), p4_separa_sin_tecnica = if (any(chico)) mean(x[chico] > 0) else NA_real_)
      }
    }
  }
  t2 <- if (length(filas)) rbindlist(filas) else data.table(gene = character(), familia = character(), representante = character(), tipo = character(),
    p2_tumor_efecto = numeric(), p2_tumor_p = numeric(), p2_normal_efecto = numeric(), p2_normal_p = numeric(), p3_efecto = numeric(), p3_p = numeric(),
    pares_discordantes = integer(), pares_concordantes = integer(), p4_peso = numeric(), p4_separa_sin_tecnica = numeric())
  if (nrow(t2)) {
    q2 <- bh(c(t2$p2_tumor_p, t2$p2_normal_p)); t2[, p2_tumor_q := q2[seq_len(.N)]][, p2_normal_q := q2[.N + seq_len(.N)]]
    t2[, p3_q := bh(p3_p)]
    t2[, p2 := (!is.na(p2_tumor_q) & p2_tumor_q < 0.05) | (!is.na(p2_normal_q) & p2_normal_q < 0.05)]
    t2[, p3 := !is.na(p3_q) & p3_q < 0.05 & ((tipo == "grupos" & p3_efecto > 0.5) | (tipo == "continua" & p3_efecto > 0))]
    t2[, marcado := fifelse(p2 & p3, "posible clasificador técnico", fifelse(p2, "variación técnica, sin marcar", "sin evidencia"))]
  } else t2[, `:=`(p2_tumor_q = numeric(), p2_normal_q = numeric(), p3_q = numeric(), p2 = logical(), p3 = logical(), marcado = character())]
  escribir_tabla(t2, dv, "T2_marcado.tsv")

  # ---- (ii) métricas
  met <- fread(f_met)[cohorte == co]
  mets <- intersect(METRICAS, names(met))
  t3 <- rbindlist(lapply(mets, function(mm) {
    mt <- met[[mm]][match(pp$archivo_tumor, met$archivo)]; mn <- met[[mm]][match(pp$archivo_normal, met$archivo)]
    delta <- mt - mn; sd_ <- sign(median(delta, na.rm = TRUE)); if (is.na(sd_) || sd_ == 0) sd_ <- 1
    rbindlist(lapply(genes, function(g) { x <- xg[g, ]; r <- rho_sp(d[g, ], delta); r3 <- rho_sp(x, sd_ * delta)
      data.table(gene = g, metrica = mm, pares = r$n, rho_d_delta = r$rho, p = r$p, rho_direccion = r3$rho,
                 peso = theil_sen(sd_ * delta, x) * median(sd_ * delta, na.rm = TRUE) / median(x)) }))
  }))
  if (nrow(t3)) t3[, q := bh(p)][, agranda := !is.na(q) & q < 0.05 & rho_direccion > 0]
  escribir_tabla(t3, dv, "T3_metricas.tsv")

  # ---- resumen por gen
  t4 <- pan[, .(paneles = paste(sort(unique(panel)), collapse = "; ")), by = gene]
  t4[, encontrado := gene %in% genes][, pasa_filtro_cohorte := unname(X$filtro[gene])]
  t4[, mediana_d := ifelse(encontrado, round(apply(d, 1, median)[gene], 3), NA_real_)]
  t4[, pares_que_separan := ifelse(encontrado, round(rowMeans(xg > 0)[gene], 3), NA_real_)]
  if (nrow(t2)) {
    r2 <- t2[, .(variables_probadas = .N, p2_si = sum(p2), p3_si = sum(p3), marcado = any(marcado == "posible clasificador técnico"),
                 variables_marcado = paste(representante[marcado == "posible clasificador técnico"], collapse = "; ")), by = gene]
    t4 <- merge(t4, r2, by = "gene", all.x = TRUE)
  }
  if (nrow(t3)) t4 <- merge(t4, t3[, .(metricas_asociadas = sum(!is.na(q) & q < 0.05), metricas_agrandan = sum(agranda, na.rm = TRUE)), by = gene], by = "gene", all.x = TRUE)
  escribir_tabla(t4, dv, "T4_resumen_genes.tsv")
  writeLines(c(sprintf("Revisión técnica del panel (script 9, partes i y ii): %s, %d pares; %s", co, np, format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Genes de los paneles: %d (%d paneles); no encontrados en la matriz: %s", uniqueN(pan$gene), uniqueN(pan$panel),
                       if (length(X$no_encontrados)) paste(X$no_encontrados, collapse = ", ") else "ninguno"), "",
               sprintf("P1. Variables técnicas alineadas con tumor/normal dentro de los pares: %d de %d [T1_P1_variables.tsv]:", nrow(alineadas), nrow(p1)),
               imprimir(alineadas[, .(familia, representante, tipo, pares_evaluables, concordantes, discordantes, q_min, origen)]),
               if (!nrow(alineadas)) "Ninguna variable alineada: en esta cohorte ningún gen puede ser clasificador técnico.", "",
               "P2–P4 por gen y variable alineada (BH por cohorte; marcado = P1 + P2 + P3) [T2_marcado.tsv]. Marcados y variación sin marcar:",
               if (nrow(t2)) imprimir(t2[marcado != "sin evidencia", .(gene, representante, tipo, p2_tumor_q, p2_normal_q, p3_efecto, p3_q, p4_peso, p4_separa_sin_tecnica, marcado)]) else "(sin pruebas)",
               if (nrow(t2)) sprintf("Resumen: %d pruebas gen x variable; %d con P2; %d con P3; %d posibles clasificadores técnicos.", nrow(t2), sum(t2$p2), sum(t2$p3),
                                     sum(t2$marcado == "posible clasificador técnico")), "",
               sprintf("(ii) Métricas técnicas: Spearman de d con Δ de la métrica (BH por cohorte sobre gen x métrica; %d métricas). Informativo, sin marcar [T3_metricas.tsv]. Con q < 0,05:", length(mets)),
               if (nrow(t3)) imprimir(t3[!is.na(q) & q < 0.05][order(q)]) else "(sin métricas)", "",
               "Resumen por gen [T4_resumen_genes.tsv]:", imprimir(t4)), file.path(dv, "tecnico.txt"))
  writeLines(capture.output(sessionInfo()), file.path(dv, "sessionInfo_tecnico.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "tecnico.txt"))
}

# =============================================================================
if (modo == "subgrupos") {
  rot <- leer_opcion("rotaciones", multiple = TRUE); if (is.null(rot)) stop("Falta --rotaciones", call. = FALSE)
  dv <- file.path(sal, "subgrupos"); dir.create(file.path(dv, "figuras"), recursive = TRUE, showWarnings = FALSE)
  metr <- function(p, y, u) { m <- metricas_clasificacion(p, y, u); m[c("auc", "sensibilidad", "especificidad")] }
  s1 <- list(); s2 <- list(); s3 <- list()
  for (r in rot) {
    r7 <- fread(file.path(r, "R7_predicciones.tsv")); r10 <- fread(file.path(r, "R10_clinica_armonizada.tsv"))
    pru <- unique(r7$cohorte); if (length(pru) != 1) stop(r, ": R7 con más de una cohorte", call. = FALSE)
    cl <- r10[cohorte == pru][, paciente := sub("^[^|]*\\|", "", paciente)]
    cl[, edad_grupo := fifelse(is.na(edad), NA_character_, fifelse(edad < 65, "< 65", ">= 65"))]
    r7 <- merge(r7, cl[, .(paciente, sexo, tabaquismo, estadio, edad_grupo)], by = "paciente", all.x = TRUE)
    for (v in c("sexo", "tabaquismo", "estadio", "edad_grupo")) set(r7, which(r7[[v]] == ""), v, NA_character_)   # 14/12: R10 guarda los NA como vacío
    aviso("%s: %d pacientes de prueba", pru, uniqueN(r7$paciente))
    for (ver in unique(r7$version)) for (clf in unique(r7$clasificador)) {
      z <- r7[version == ver & clasificador == clf]; u <- unique(z$umbral)
      for (v in c("sexo", "tabaquismo", "estadio", "edad_grupo")) {
        niv <- sort(unique(na.omit(z[[v]]))); est <- list(); bts <- list()
        for (nv in niv) {
          w <- z[!is.na(get(v)) & get(v) == nv]; pacs <- unique(w$paciente)
          if (length(pacs) < MIN_GRUPO_R || uniqueN(w$condicion) < 2) next
          set.seed(SEMILLA_SELECCION + 4000L)
          bt <- t(vapply(seq_len(B), function(b) { s <- sample(pacs, replace = TRUE); i <- unlist(lapply(s, function(p) which(w$paciente == p)))
            metr(w$probabilidad[i], w$condicion[i], u) }, numeric(3)))
          e <- metr(w$probabilidad, w$condicion, u); est[[nv]] <- e; bts[[nv]] <- bt
          s1[[length(s1) + 1]] <- data.table(prueba = pru, version = ver, clasificador = clf, variable = sub("edad_grupo", "edad", v), nivel = nv,
            pacientes = length(pacs), metrica = names(e), valor = round(e, 4), ic_inf = round(apply(bt, 2, quantile, 0.025, na.rm = TRUE), 4),
            ic_sup = round(apply(bt, 2, quantile, 0.975, na.rm = TRUE), 4))
        }
        if (length(est) == 2) { dif <- est[[2]] - est[[1]]; dbt <- bts[[2]] - bts[[1]]
          s2[[length(s2) + 1]] <- data.table(prueba = pru, version = ver, clasificador = clf, variable = sub("edad_grupo", "edad", v),
            comparacion = paste(names(est)[2], "-", names(est)[1]), metrica = names(dif), diferencia = round(dif, 4),
            ic_inf = round(apply(dbt, 2, quantile, 0.025, na.rm = TRUE), 4), ic_sup = round(apply(dbt, 2, quantile, 0.975, na.rm = TRUE), 4)) }
      }
    }
    # (iv) principal contra secundaria, pareado por paciente
    for (clf in unique(r7$clasificador)) {
      a <- r7[version == "principal" & clasificador == clf]; b <- r7[version == "secundaria" & clasificador == clf]
      if (!nrow(a) || !nrow(b)) next
      b <- b[match(a$archivo, b$archivo)]
      ua <- unique(a$umbral); ub <- unique(b$umbral); pacs <- unique(a$paciente)
      ea <- metr(a$probabilidad, a$condicion, ua); eb <- metr(b$probabilidad, b$condicion, ub)
      set.seed(SEMILLA_SELECCION + 4000L)
      dbt <- t(vapply(seq_len(B), function(k) { s <- sample(pacs, replace = TRUE); i <- unlist(lapply(s, function(p) which(a$paciente == p)))
        metr(b$probabilidad[i], b$condicion[i], ub) - metr(a$probabilidad[i], a$condicion[i], ua) }, numeric(3)))
      iguales <- isTRUE(all.equal(a$probabilidad, b$probabilidad))
      s3[[length(s3) + 1]] <- data.table(prueba = pru, clasificador = clf, metrica = names(ea), principal = round(ea, 4), secundaria = round(eb, 4),
        diferencia_secundaria_menos_principal = round(eb - ea, 4), ic_inf = round(apply(dbt, 2, quantile, 0.025, na.rm = TRUE), 4),
        ic_sup = round(apply(dbt, 2, quantile, 0.975, na.rm = TRUE), 4), versiones_identicas = iguales)
    }
  }
  s1 <- rbindlist(s1); s2 <- rbindlist(s2); s3 <- rbindlist(s3)
  escribir_tabla(s1, dv, "S1_subgrupos.tsv"); escribir_tabla(s2, dv, "S2_diferencias.tsv"); escribir_tabla(s3, dv, "S3_principal_secundaria.tsv")
  figs <- character()
  for (pru in unique(s1$prueba)) {
    f <- s1[prueba == pru & version == "principal" & clasificador == "ridge" & metrica == "auc"]
    if (!nrow(f)) next
    f[, etiqueta := sprintf("%s: %s (n = %d)", variable, nivel, pacientes)]
    archivo <- file.path(dv, "figuras", sprintf("auc_subgrupos_%s.png", pru))
    r <- tryCatch({ png(archivo, width = 1400, height = 200 + 70 * nrow(f), res = 130); op <- par(mar = c(5, 16, 3, 2))
      y <- rev(seq_len(nrow(f)))
      plot(f$valor, y, xlim = range(c(0.5, 1, f$ic_inf, f$ic_sup), na.rm = TRUE), yaxt = "n", pch = 19, xlab = "AUC (IC 95 % bootstrap por paciente)", ylab = "",
           main = sprintf("Prueba %s: AUC por subgrupo (panel principal, ridge)", pru), cex.main = 0.9)
      segments(f$ic_inf, y, f$ic_sup, y); abline(v = 0.5, lty = 2, col = "grey50")
      axis(2, at = y, labels = f$etiqueta, las = 1, cex.axis = 0.75); par(op); dev.off(); "ok" },
      error = function(e) { try(dev.off(), silent = TRUE); conditionMessage(e) })
    figs <- c(figs, sprintf("%s: %s", basename(archivo), r))
  }
  writeLines(c(sprintf("Subgrupos clínicos y sensibilidad (script 9, partes iii y iv); %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Rotaciones: %s. IC 95 %% por bootstrap por paciente (%d). Edad: < 65 / >= 65 años (corte de Claude).", paste(rot, collapse = ", "), B), "",
               "(iii) Métricas por subgrupo, panel principal [S1_subgrupos.tsv; todas las versiones y clasificadores en la tabla]:",
               imprimir(s1[version == "principal"], 500), "",
               "Diferencia entre los dos niveles de cada variable (IC que no cruza 0 = diferencia compatible con los datos) [S2_diferencias.tsv]:",
               imprimir(s2[version == "principal"], 500), "",
               "(iv) Panel secundario (sin genes marcados) menos principal, mismos pacientes (bootstrap pareado) [S3_principal_secundaria.tsv]:",
               imprimir(s3), "", "Figuras [figuras/]:", paste0("  ", figs)), file.path(dv, "subgrupos.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "subgrupos.txt"))
}

# =============================================================================
if (modo == "paneles-subgrupo") {
  co <- leer_opcion("cohorte"); dirs <- leer_opcion("datos", multiple = TRUE); fp <- leer_opcion("pares", multiple = TRUE)
  ddis <- leer_opcion("diseno", multiple = TRUE)
  if (is.null(co) || is.null(dirs) || is.null(fp) || is.null(ddis)) stop("Faltan --cohorte, --datos, --pares o --diseno", call. = FALSE)
  vars <- leer_opcion("variables", c("sexo", "tabaquismo", "estadio"), multiple = TRUE)
  R <- suppressWarnings(as.integer(leer_opcion("repeticiones", "10"))); minp <- suppressWarnings(as.integer(leer_opcion("min-pares", "10")))
  n_pan <- if (!is.null(leer_opcion("seleccion"))) length(readRDS(leer_opcion("seleccion"))$panel) else suppressWarnings(as.integer(leer_opcion("n-panel", NA)))
  if (is.na(R) || R < 1 || is.na(minp) || minp < 3 || is.na(n_pan) || n_pan < 1) stop("Revisar --repeticiones, --min-pares y --seleccion o --n-panel", call. = FALSE)
  if (!all(vars %in% c("sexo", "tabaquismo", "estadio"))) stop("--variables: sexo, tabaquismo, estadio", call. = FALSE)
  dv <- file.path(sal, paste0("paneles_subgrupo_", co)); dir.create(file.path(dv, "corridas"), recursive = TRUE, showWarnings = FALSE)
  aviso("%s: conteos, pares, filtro y VST con todos los pares", co)
  X <- preparar_cohorte(co, dirs, fp)
  dis <- fread(buscar(ddis, paste0("diseno_", co, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
  if ("edad_diagnostico" %in% names(dis) && !"edad" %in% names(dis)) setnames(dis, "edad_diagnostico", "edad")
  x <- dis[match(X$pares$archivo_tumor, file_id)]
  cl <- armonizar_clinica(data.table(paciente = X$pares$paciente, sexo = x$sexo, edad = x$edad, tabaquismo = x$tabaquismo, estadio = x$estadio))
  correr_S <- function(pacs, clave) {
    f <- file.path(dv, "corridas", paste0(clave, ".rds")); if (file.exists(f)) return(readRDS(f))
    i <- which(X$paciente %in% pacs); t0 <- Sys.time()
    r <- tryCatch({ s <- aplicar_S(X$cont[, i, drop = FALSE], X$vst[, i, drop = FALSE], X$paciente[i], X$condicion[i])
      list(panel = head(s$lista$gene, n_pan), G = s$G, error = NA_character_) },
      error = function(e) list(panel = character(), G = NA_integer_, error = conditionMessage(e)))
    r$segundos <- as.numeric(difftime(Sys.time(), t0, units = "secs")); r$pacientes <- sort(pacs); saveRDS(r, f); r
  }
  ps1 <- list(); ps2 <- list(); ps3 <- list()
  for (v in vars) {
    niv <- sort(unique(na.omit(cl[[v]])))
    tam <- vapply(niv, function(nv) sum(cl[[v]] == nv, na.rm = TRUE), 0L)
    if (length(niv) != 2 || min(tam) < minp) {
      ps1[[length(ps1) + 1]] <- data.table(variable = v, nivel_1 = niv[1], nivel_2 = niv[2], pares_1 = tam[1], pares_2 = tam[2], m = NA_integer_,
        jaccard_observado = NA_real_, jaccard_azar_media = NA_real_, jaccard_azar_min = NA_real_, jaccard_azar_max = NA_real_,
        repeticiones = 0L, p_empirico = NA_real_, nota = sprintf("no se corre: < %d pares en algún nivel", minp)); next }
    m <- min(tam); set.seed(SEMILLA_SELECCION + 5000L)
    pa <- lapply(niv, function(nv) { p <- cl[!is.na(get(v)) & get(v) == nv, paciente]; if (length(p) > m) sort(sample(p, m)) else sort(p) })
    aviso("%s: S en %s = %s y %s (m = %d pares cada uno)", co, v, niv[1], niv[2], m)
    o1 <- correr_S(pa[[1]], paste(v, "nivel1", sep = "_")); o2 <- correr_S(pa[[2]], paste(v, "nivel2", sep = "_"))
    j_obs <- jaccard(o1$panel, o2$panel)
    ps2[[length(ps2) + 1]] <- data.table(variable = v, corrida = c(niv[1], niv[2]), G = c(o1$G, o2$G), segundos = round(c(o1$segundos, o2$segundos)),
      error = c(o1$error, o2$error), panel = c(paste(o1$panel, collapse = ";"), paste(o2$panel, collapse = ";")))
    pool <- cl[!is.na(get(v)), paciente]; jn <- numeric()
    for (k in seq_len(R)) {
      set.seed(SEMILLA_SELECCION + 5000L + k); s <- sample(pool, 2 * m)
      a <- correr_S(sort(s[seq_len(m)]), sprintf("%s_azar%02d_a", v, k)); b <- correr_S(sort(s[m + seq_len(m)]), sprintf("%s_azar%02d_b", v, k))
      jn[k] <- jaccard(a$panel, b$panel)
      ps3[[length(ps3) + 1]] <- data.table(variable = v, repeticion = k, jaccard = jn[k], segundos = round(a$segundos + b$segundos),
                                           error = paste(na.omit(c(a$error, b$error)), collapse = " | "))
      aviso("%s: repetición %d de %d (Jaccard %.3f)", v, k, R, jn[k])
    }
    ok <- !is.na(jn)
    ps1[[length(ps1) + 1]] <- data.table(variable = v, nivel_1 = niv[1], nivel_2 = niv[2], pares_1 = tam[1], pares_2 = tam[2], m = m,
      jaccard_observado = round(j_obs, 4), jaccard_azar_media = round(mean(jn[ok]), 4), jaccard_azar_min = round(min(jn[ok]), 4),
      jaccard_azar_max = round(max(jn[ok]), 4), repeticiones = sum(ok),
      p_empirico = if (!is.na(j_obs) && any(ok)) round((1 + sum(jn[ok] <= j_obs)) / (1 + sum(ok)), 4) else NA_real_, nota = "")
  }
  ps1 <- rbindlist(ps1, fill = TRUE); ps2 <- rbindlist(ps2); ps3 <- rbindlist(ps3)
  escribir_tabla(ps1, dv, "PS1_jaccard.tsv"); escribir_tabla(ps2, dv, "PS2_paneles.tsv"); escribir_tabla(ps3, dv, "PS3_nulo.tsv")
  writeLines(c(sprintf("Paneles por subgrupo (script 9, parte v; §13.5): %s; %s", co, format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("Panel = primeros %d genes de la lista de S; %d repeticiones al azar por variable; mínimo %d pares por nivel.", n_pan, R, minp), "",
               "Jaccard entre los paneles de los dos niveles contra mitades al azar (p = proporción de mitades al azar con Jaccard <= el observado) [PS1_jaccard.tsv]:",
               imprimir(ps1), "", "Corridas de S por nivel [PS2_paneles.tsv]:", imprimir(ps2), "", "Mitades al azar [PS3_nulo.tsv]:", imprimir(ps3)),
             file.path(dv, "paneles_subgrupo.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "paneles_subgrupo.txt"))
}

# =============================================================================
if (modo == "sin-par") {
  rd <- leer_opcion("rotacion"); dirs <- leer_opcion("datos", multiple = TRUE); fp <- leer_opcion("pares", multiple = TRUE); fsp <- leer_opcion("tabla-sin-par")
  if (is.null(rd) || is.null(dirs) || is.null(fp) || is.null(fsp)) stop("Faltan --rotacion, --datos, --pares o --tabla-sin-par", call. = FALSE)
  f_rds <- list.files(rd, pattern = "^rotacion_.*\\.rds$", full.names = TRUE)
  if (length(f_rds) != 1) stop("No encuentro un único rotacion_<prueba>.rds en ", rd, call. = FALSE)
  suppressPackageStartupMessages(library(glmnet))
  if (!requireNamespace("ranger", quietly = TRUE)) stop("Falta el paquete ranger", call. = FALSE)
  ro <- readRDS(f_rds); pru <- ro$prueba
  dv <- file.path(sal, paste0("sin_par_", pru)); dir.create(dv, recursive = TRUE, showWarnings = FALSE)
  sp <- fread(fsp, colClasses = "character")[cohorte == pru & condicion == "tumor"]
  if (!nrow(sp)) { writeLines(sprintf("%s no tiene tumores sin par en %s: no hay nada que evaluar.", pru, fsp), file.path(dv, "sin_par.txt"))
    aviso("%s sin tumores sin par", pru); quit(save = "no", status = 0) }
  m <- readRDS(buscar(dirs, paste0("conteos_", pru, ".rds")))$conteos
  pp <- rbindlist(lapply(fp, fread, colClasses = "character"), fill = TRUE)[cohorte == pru]
  # mismos genes comunes que la rotación (genes de las tres cohortes) no se pueden recalcular acá: se usan los de la matriz
  # de la prueba; el filtro y los genes del panel son los mismos que en rotacion.R
  arch_p <- c(pp$archivo_tumor, pp$archivo_normal); falta <- setdiff(c(arch_p, sp$archivo), colnames(m))
  if (length(falta)) stop(pru, ": ", length(falta), " archivos no están en la matriz", call. = FALSE)
  g_panel <- unique(unlist(lapply(ro$modelos, `[[`, "genes")))
  if (!all(g_panel %in% rownames(m))) stop("Genes del panel que no están en la matriz de ", pru, call. = FALSE)
  keep <- filtrar_baja_expresion(m[, arch_p, drop = FALSE]) | rownames(m) %in% g_panel
  mm <- m[keep, c(arch_p, sp$archivo), drop = FALSE]
  aviso("%s: VST de %d pares + %d tumores sin par (%d genes)", pru, nrow(pp), nrow(sp), nrow(mm))
  VT <- suppressMessages(vst_cohorte(mm))
  medias <- rowMeans(VT[, arch_p, drop = FALSE])
  cond <- c(rep("tumor", nrow(pp)), rep("normal", nrow(pp)), rep("tumor", nrow(sp)))
  grupo <- c(rep("par", 2 * nrow(pp)), rep("sin par", nrow(sp))); pac <- c(pp$paciente, pp$paciente, sp$paciente)
  sp1 <- list(); sp2 <- list()
  for (nm in names(ro$modelos)) {
    mo <- ro$modelos[[nm]]; ver <- sub(" .*", "", nm); clf <- sub("^[^ ]* ", "", nm)
    xt <- t(VT[mo$genes, , drop = FALSE] - medias[mo$genes])
    p <- if (clf == "ridge") predecir_ridge(mo$fit, xt) else ranger:::predict.ranger(mo$fit, data = as.data.frame(xt))$predictions[, "tumor"]
    sp1[[length(sp1) + 1]] <- data.table(version = ver, clasificador = clf, grupo = grupo, paciente = pac, archivo = colnames(VT), condicion = cond,
                                         probabilidad = p, umbral = mo$umbral, clase_predicha = fifelse(p >= mo$umbral, "tumor", "normal"))
    ip <- grupo == "par"; m_par <- metricas_clasificacion(p[ip], cond[ip], mo$umbral)
    is_ <- grupo == "sin par"; sens <- mean(p[is_] >= mo$umbral)
    set.seed(SEMILLA_SELECCION + 4000L); ps <- unique(pac[is_])
    bt <- vapply(seq_len(B), function(b) { s <- sample(ps, replace = TRUE); i <- unlist(lapply(s, function(q) which(is_ & pac == q))); mean(p[i] >= mo$umbral) }, 0)
    sp2[[length(sp2) + 1]] <- data.table(version = ver, clasificador = clf, umbral = mo$umbral, tumores_sin_par = sum(is_),
      sensibilidad_sin_par = round(sens, 4), ic_inf = round(quantile(bt, 0.025), 4), ic_sup = round(quantile(bt, 0.975), 4),
      control_pares_auc = round(m_par[["auc"]], 4), control_pares_sensibilidad = round(m_par[["sensibilidad"]], 4),
      control_pares_especificidad = round(m_par[["especificidad"]], 4))
  }
  sp1 <- rbindlist(sp1); sp2 <- rbindlist(sp2)
  r6 <- tryCatch(fread(file.path(rd, "R6_metricas.tsv"))[metrica %in% c("auc", "sensibilidad", "especificidad")], error = function(e) data.table())
  escribir_tabla(sp1, dv, "SP1_predicciones.tsv"); escribir_tabla(sp2, dv, "SP2_metricas.tsv")
  writeLines(c(sprintf("Tumores sin par (script 9, parte vi): prueba %s; %s", pru, format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("%d tumores sin par; VST recalculada con los %d pares y los sin par; centrado con el promedio de las muestras pareadas; IC por bootstrap por paciente (%d).",
                       nrow(sp), nrow(pp), B), "",
               "Sensibilidad en los tumores sin par y control con los pares (comparar con R6 de la rotación) [SP2_metricas.tsv]:", imprimir(sp2), "",
               "R6 de la rotación (para comparar el control):", if (nrow(r6)) imprimir(r6) else "(no se encontró R6_metricas.tsv)"),
             file.path(dv, "sin_par.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "sin_par.txt"))
}

# =============================================================================
if (modo == "estabilidad") {
  coh <- leer_opcion("cohortes", multiple = TRUE); dirs <- leer_opcion("datos", multiple = TRUE); fp <- leer_opcion("pares", multiple = TRUE)
  if (length(coh) != 2 || is.null(dirs) || is.null(fp)) stop("Faltan --cohortes (dos), --datos o --pares", call. = FALSE)
  R <- suppressWarnings(as.integer(leer_opcion("repeticiones", "50"))); fr <- suppressWarnings(as.numeric(leer_opcion("fraccion", "0.8")))
  desde <- suppressWarnings(as.integer(leer_opcion("desde", "1"))); hasta <- suppressWarnings(as.integer(leer_opcion("hasta", as.character(R))))
  solo <- leer_opcion("solo")
  if (is.na(R) || R < 2 || is.na(fr) || fr <= 0 || fr >= 1 || is.na(desde) || is.na(hasta) || desde < 1 || hasta > R || desde > hasta)
    stop("Revisar --repeticiones (>= 2), --fraccion (entre 0 y 1), --desde y --hasta", call. = FALSE)
  if (!is.null(solo) && !solo %in% coh) stop("--solo tiene que ser una de --cohortes", call. = FALSE)
  f_sel <- leer_opcion("selecciones", multiple = TRUE)
  n_raw <- leer_opcion("n-panel", multiple = TRUE)
  if (is.null(f_sel) && is.null(n_raw)) stop("Indicar --selecciones (dos .rds, en el orden de --cohortes) o --n-panel n1 n2", call. = FALSE)
  n_p <- if (!is.null(f_sel)) vapply(f_sel, function(f) length(readRDS(f)$panel), 0L) else suppressWarnings(as.integer(n_raw))
  if (length(n_p) == 2) names(n_p) <- coh
  if (length(n_p) != 2 || anyNA(n_p) || any(n_p < 1)) stop("Indicar --selecciones (dos .rds, en el orden de --cohortes) o --n-panel n1 n2", call. = FALSE)
  dv <- file.path(sal, paste0("estabilidad_", paste(coh, collapse = "_"))); dir.create(file.path(dv, "corridas"), recursive = TRUE, showWarnings = FALSE)
  correr <- if (is.null(solo)) coh else solo
  X <- list()
  for (co in correr) {
    aviso("%s: conteos, pares, filtro y VST con todos los pares", co); X[[co]] <- preparar_cohorte(co, dirs, fp)
    pacs <- unique(X[[co]]$pares$paciente); np <- length(pacs); k <- round(fr * np)
    for (r in desde:hasta) {
      f <- file.path(dv, "corridas", sprintf("%s_rep%03d.rds", co, r)); if (file.exists(f)) next
      set.seed(SEMILLA_SELECCION + 6000L + r); sp <- sort(sample(pacs, k)); i <- which(X[[co]]$paciente %in% sp); t0 <- Sys.time()
      o <- tryCatch({ s <- aplicar_S(X[[co]]$cont[, i, drop = FALSE], X[[co]]$vst[, i, drop = FALSE], X[[co]]$paciente[i], X[[co]]$condicion[i])
        list(lista = s$lista[, .(gene, orden)], lfc = setNames(s$de$log2FC, s$de$gene), G = s$G, error = NA_character_) },
        error = function(e) list(lista = NULL, lfc = NULL, G = NA_integer_, error = conditionMessage(e)))
      o$pacientes <- sp; o$segundos <- as.numeric(difftime(Sys.time(), t0, units = "secs")); saveRDS(o, f)
      aviso("%s: repetición %d de %d (%d pares, %.0f s%s)", co, r, R, k, o$segundos, if (is.na(o$error)) "" else paste0(", error: ", o$error))
    }
  }
  # ---- informe con las repeticiones que tienen las dos cohortes
  reps <- Filter(function(r) all(file.exists(file.path(dv, "corridas", sprintf("%s_rep%03d.rds", coh, r)))), seq_len(R))
  e1 <- list(); errores <- character(); tiempos <- list()
  for (r in reps) {
    o <- lapply(coh, function(co) readRDS(file.path(dv, "corridas", sprintf("%s_rep%03d.rds", co, r))))
    tiempos[[length(tiempos) + 1]] <- data.table(repeticion = r, cohorte = coh, segundos = round(vapply(o, `[[`, 0, "segundos")), G = vapply(o, function(x) as.integer(x$G), 0L))
    if (any(!is.na(vapply(o, `[[`, "", "error")))) { errores <- c(errores, sprintf("rep %d: %s", r, paste(na.omit(vapply(o, `[[`, "", "error")), collapse = " | "))); next }
    pr <- tryCatch(panel_rotacion(o[[1]]$lista, o[[2]]$lista, head(o[[1]]$lista$gene, n_p[1]), head(o[[2]]$lista$gene, n_p[2]), o[[1]]$lfc, o[[2]]$lfc),
                   error = function(e) { errores <<- c(errores, sprintf("rep %d: %s", r, conditionMessage(e))); NULL })
    if (!is.null(pr)) e1[[length(e1) + 1]] <- pr$panel[, .(repeticion = r, gene, origen)]
  }
  e1 <- rbindlist(e1); tiempos <- rbindlist(tiempos)
  escribir_tabla(e1, dv, "E1_paneles.tsv")
  if (!nrow(e1)) { writeLines(c(sprintf("Estabilidad: %d repeticiones con las dos cohortes; ninguna dio panel.", length(reps)), errores), file.path(dv, "estabilidad.txt"))
    aviso("Sin paneles todavía (%d repeticiones completas)", length(reps)); quit(save = "no", status = 0) }
  pans <- split(e1$gene, e1$repeticion); nr <- length(pans)
  principal <- { f <- leer_opcion("principal"); if (is.null(f)) character() else unique(fread(f, colClasses = "character")$gene) }
  e2 <- e1[, .(repeticiones = .N, frecuencia = round(.N / nr, 3), como_interseccion = sum(origen == "intersección")), by = gene]
  e2[, en_panel_entregado := gene %in% principal]
  nunca <- setdiff(principal, e2$gene)
  if (length(nunca)) e2 <- rbind(e2, data.table(gene = nunca, repeticiones = 0L, frecuencia = 0, como_interseccion = 0L, en_panel_entregado = TRUE))
  e2 <- e2[order(-frecuencia, gene)]
  escribir_tabla(e2, dv, "E2_frecuencia_genes.tsv")
  pj <- if (nr >= 2) rbindlist(combn(names(pans), 2, function(p) data.table(rep_a = as.integer(p[1]), rep_b = as.integer(p[2]), jaccard = jaccard(pans[[p[1]]], pans[[p[2]]])), simplify = FALSE)) else data.table()
  escribir_tabla(pj, dv, "E4_jaccard_pares.tsv")
  jp <- if (length(principal)) vapply(pans, function(p) jaccard(p, principal), 0) else numeric()
  resumen <- function(x, que) data.table(comparacion = que, valores = length(x), media = round(mean(x), 3), de = round(sd(x), 3), mediana = round(median(x), 3),
                                          minimo = round(min(x), 3), maximo = round(max(x), 3))
  e3 <- rbind(if (nrow(pj)) resumen(pj$jaccard, "entre repeticiones (nivel 4)"), if (length(jp)) resumen(jp, "cada repetición contra el panel entregado"))
  escribir_tabla(e3, dv, "E3_jaccard.tsv")
  writeLines(c(sprintf("Estabilidad del panel de la rotación (niveles 3 y 4): %s + %s; %s", coh[1], coh[2], format(Sys.time(), "%Y-%m-%d %H:%M")),
               sprintf("%d repeticiones con las dos cohortes de %d previstas; %.0f %% de los pares por cohorte, sin reposición; n fijo: %s = %d, %s = %d (A1 no se repite).",
                       length(reps), R, 100 * fr, coh[1], n_p[1], coh[2], n_p[2]),
               if (length(errores)) c("Repeticiones con error (sin panel):", paste0("  ", errores)) else "Sin errores.", "",
               "Nivel 4. Jaccard entre los paneles de las repeticiones y con el panel entregado [E3_jaccard.tsv; por par en E4_jaccard_pares.tsv]:", imprimir(e3), "",
               sprintf("Nivel 3. Frecuencia de cada gen en los %d paneles (los del panel entregado, marcados; los que nunca salieron, con 0) [E2_frecuencia_genes.tsv; paneles en E1_paneles.tsv]:", nr),
               imprimir(e2, 100), "", "Tiempo y G de cada S:", imprimir(tiempos[, .(segundos_media = round(mean(segundos)), G_media = round(mean(G, na.rm = TRUE))), by = cohorte])),
             file.path(dv, "estabilidad.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "estabilidad.txt"))
}

# =============================================================================
if (modo == "pureza") {
  if (!requireNamespace("tidyestimate", quietly = TRUE)) stop("Falta el paquete tidyestimate: install.packages(\"tidyestimate\")", call. = FALSE)
  coh <- leer_opcion("cohortes", multiple = TRUE); dirs <- leer_opcion("datos", multiple = TRUE); fp <- leer_opcion("pares", multiple = TRUE)
  rot <- leer_opcion("rotaciones", multiple = TRUE)
  if (is.null(coh) || is.null(dirs) || is.null(fp) || is.null(rot)) stop("Faltan --cohortes, --datos, --pares o --rotaciones", call. = FALSE)
  dv <- file.path(sal, "pureza"); dir.create(file.path(dv, "figuras"), recursive = TRUE, showWarnings = FALSE)
  f_sim <- leer_opcion("simbolos")
  mapa <- if (!is.null(f_sim)) unique(fread(f_sim, colClasses = "character")[, .(gen = gen, simbolo = simbolo)]) else {
    m <- as.data.table(msigdbr::msigdbr(species = "Homo sapiens"))
    ce <- intersect(c("db_ensembl_gene", "ensembl_gene"), names(m))[1]; cs <- intersect(c("db_gene_symbol", "gene_symbol"), names(m))[1]
    if (is.na(ce) || is.na(cs)) stop("msigdbr sin columnas de Ensembl o de símbolo", call. = FALSE)
    unique(data.table(gen = m[[ce]], simbolo = m[[cs]]))[!is.na(gen) & gen != ""] }
  mapa <- mapa[!duplicated(gen)]
  estimar <- function(lc) {
    g <- sin_version(rownames(lc)); sm <- mapa$simbolo[match(g, mapa$gen)]; ok <- !is.na(sm) & !duplicated(sm)
    df <- as.data.frame(lc[ok, , drop = FALSE]); rownames(df) <- sm[ok]
    f <- tidyestimate::filter_common_genes(df, id = "hgnc_symbol", tidy = FALSE, tell_missing = FALSE, find_alias = FALSE)
    e <- as.data.table(tidyestimate::estimate_score(f, is_affymetrix = FALSE))
    setnames(e, names(e), sub("^sample$", "archivo", names(e)))
    list(puntajes = e, genes_con_simbolo = sum(ok), genes_comunes = nrow(f))
  }
  pz <- list(); avisos <- character()
  for (co in coh) {
    x <- readRDS(buscar(dirs, paste0("conteos_", co, ".rds")))$conteos
    pp <- rbindlist(lapply(fp, fread, colClasses = "character"), fill = TRUE)[cohorte == co]
    arch <- c(pp$archivo_tumor, pp$archivo_normal); x <- x[, arch, drop = FALSE]
    lc <- log2(t(t(x) / colSums(x)) * 1e6 + 1)
    aviso("%s: ESTIMATE en %d muestras", co, ncol(lc))
    r <- estimar(lc)
    avisos <- c(avisos, sprintf("%s: %d genes con símbolo; %d de los genes comunes de ESTIMATE presentes", co, r$genes_con_simbolo, r$genes_comunes))
    pz[[co]] <- merge(data.table(cohorte = co, paciente = c(pp$paciente, pp$paciente), archivo = arch, condicion = rep(c("tumor", "normal"), each = nrow(pp))),
                      r$puntajes, by = "archivo")
  }
  pz <- rbindlist(pz)
  puntos <- intersect(c("stromal", "immune", "estimate"), names(pz))
  # predicciones (panel principal, ridge) y clínica armonizada
  r7 <- rbindlist(lapply(rot, function(r) fread(file.path(r, "R7_predicciones.tsv"))[version == "principal" & clasificador == "ridge",
                  .(archivo, prueba = cohorte, probabilidad, umbral)]))
  cl <- unique(rbindlist(lapply(rot, function(r) fread(file.path(r, "R10_clinica_armonizada.tsv"))))[, paciente := sub("^[^|]*\\|", "", paciente)], by = c("cohorte", "paciente"))
  pz <- merge(pz, r7, by = "archivo", all.x = TRUE)
  pz <- merge(pz, cl[, .(cohorte, paciente, sexo, tabaquismo)], by = c("cohorte", "paciente"), all.x = TRUE)
  for (v in c("sexo", "tabaquismo")) set(pz, which(pz[[v]] == ""), v, NA_character_)   # 14/12: R10 guarda los NA como vacío (PZ6 salteaba tabaquismo)
  pz[condicion == "tumor" & !is.na(probabilidad), resultado := fifelse(probabilidad >= umbral, "verdadero positivo", "falso negativo")]
  pz[condicion == "normal" & !is.na(probabilidad), resultado := fifelse(probabilidad >= umbral, "falso positivo", "verdadero negativo")]
  escribir_tabla(pz, dv, "PZ1_puntajes.tsv")
  comparar <- function(a, b) { r <- prob_mayor(a, b); list(n_a = sum(!is.na(a)), n_b = sum(!is.na(b)), mediana_a = round(median(a, na.rm = TRUE)),
    mediana_b = round(median(b, na.rm = TRUE)), A = round(r$A, 3), p = signif(r$p, 3)) }
  # (1) entre cohortes, por condición: Seo (o la última de --cohortes) contra cada otra
  ref <- if ("Seo" %in% coh) "Seo" else tail(coh, 1)
  pz2 <- rbindlist(lapply(c("tumor", "normal"), function(cd) rbindlist(lapply(setdiff(coh, ref), function(o) rbindlist(lapply(puntos, function(pt)
    c(list(condicion = cd, puntaje = pt, cohorte_a = ref, cohorte_b = o), comparar(pz[cohorte == ref & condicion == cd][[pt]], pz[cohorte == o & condicion == cd][[pt]]))))))))
  escribir_tabla(pz2, dv, "PZ2_entre_cohortes.tsv")
  # (1b) tumor contra normal dentro de cada cohorte, pareado
  pz3 <- rbindlist(lapply(coh, function(co) rbindlist(lapply(puntos, function(pt) {
    w <- dcast(pz[cohorte == co], paciente ~ condicion, value.var = pt); d <- w$tumor - w$normal
    list(cohorte = co, puntaje = pt, pares = sum(!is.na(d)), mediana_tumor = round(median(w$tumor, na.rm = TRUE)), mediana_normal = round(median(w$normal, na.rm = TRUE)),
         mediana_diferencia = round(median(d, na.rm = TRUE)), pares_tumor_mayor = sum(d > 0, na.rm = TRUE),
         p_wilcoxon_pareado = if (sum(!is.na(d)) >= MIN_GRUPO_R) signif(suppressWarnings(wilcox.test(d)$p.value), 3) else NA_real_) }))))   # 14/12: sin pares con puntaje -> NA
  escribir_tabla(pz3, dv, "PZ3_tumor_normal.tsv")
  # (2) falsos negativos contra verdaderos positivos, por cohorte de prueba
  pz4 <- rbindlist(lapply(unique(na.omit(pz$prueba)), function(co) rbindlist(lapply(puntos, function(pt) {
    t <- pz[cohorte == co & condicion == "tumor"]
    c(list(prueba = co, puntaje = pt, comparacion = "falsos negativos - verdaderos positivos"),
      comparar(t[resultado == "falso negativo"][[pt]], t[resultado == "verdadero positivo"][[pt]])) }))))
  escribir_tabla(pz4, dv, "PZ4_falsos_negativos.tsv")
  # (3) Spearman entre probabilidad y puntaje
  pz5 <- rbindlist(lapply(unique(na.omit(pz$prueba)), function(co) rbindlist(lapply(c("tumor", "normal"), function(cd) rbindlist(lapply(puntos, function(pt) {
    w <- pz[cohorte == co & condicion == cd]; r <- rho_sp(w$probabilidad, w[[pt]])
    list(prueba = co, condicion = cd, puntaje = pt, n = r$n, rho = round(r$rho, 3), p = signif(r$p, 3)) }))))))
  escribir_tabla(pz5, dv, "PZ5_spearman.tsv")
  # Seo: tumores por sexo y tabaquismo
  pz6 <- if ("Seo" %in% coh) rbindlist(lapply(c("sexo", "tabaquismo"), function(v) {
    t <- pz[cohorte == "Seo" & condicion == "tumor" & !is.na(get(v))]; nv <- sort(unique(t[[v]]))
    if (length(nv) != 2) return(NULL)
    rbindlist(lapply(puntos, function(pt) c(list(condicion = "tumor", variable = v, comparacion = paste(nv[1], "-", nv[2]), puntaje = pt),
      comparar(t[get(v) == nv[1]][[pt]], t[get(v) == nv[2]][[pt]])))) })) else data.table()
  escribir_tabla(pz6, dv, "PZ6_seo_subgrupos.tsv")
  figs <- character()
  for (pt in intersect(c("stromal", "immune"), puntos)) {
    f <- file.path(dv, "figuras", sprintf("cajas_%s.png", pt))
    r <- tryCatch({ png(f, width = 1400, height = 900, res = 130); op <- par(mar = c(8, 5, 3, 1))
      pz[, grupo := factor(paste(cohorte, condicion), levels = as.vector(outer(coh, c("normal", "tumor"), paste)))]
      boxplot(get(pt) ~ grupo, data = pz, las = 2, xlab = "", ylab = paste("Puntaje ESTIMATE", pt), main = sprintf("Puntaje %s por cohorte y condición", pt),
              col = rep(c("#9ecae1", "#fc9272"), each = length(coh)), cex.axis = 0.8)
      par(op); dev.off(); "ok" }, error = function(e) { try(dev.off(), silent = TRUE); conditionMessage(e) })
    figs <- c(figs, sprintf("%s: %s", basename(f), r))
  }
  writeLines(c(sprintf("Pureza estimada (ESTIMATE, tidyestimate %s; script 9, modo --pureza); %s", as.character(utils::packageVersion("tidyestimate")), format(Sys.time(), "%Y-%m-%d %H:%M")),
               "Puntaje estromal e inmune: más alto = más células no tumorales de ese tipo. Descriptivo; sin corrección por comparaciones múltiples.", avisos, "",
               sprintf("(1) %s contra cada otra cohorte, por condición (A = P(%s > otra)) [PZ2_entre_cohortes.tsv]:", ref, ref), imprimir(pz2), "",
               "(1b) Tumor contra normal dentro de cada cohorte, pareado [PZ3_tumor_normal.tsv]:", imprimir(pz3), "",
               "(2) Tumores falsos negativos contra verdaderos positivos del panel principal (ridge) en cada cohorte de prueba (A = P(falso negativo > verdadero positivo)) [PZ4_falsos_negativos.tsv]:",
               imprimir(pz4), "", "(3) Spearman entre la probabilidad de tumor y cada puntaje [PZ5_spearman.tsv]:", imprimir(pz5), "",
               "Seo, tumores por sexo y tabaquismo [PZ6_seo_subgrupos.tsv]:", if (nrow(pz6)) imprimir(pz6) else "(no corresponde)", "",
               "Figuras [figuras/]:", paste0("  ", figs)), file.path(dv, "pureza.txt"))
  writeLines(capture.output(sessionInfo()), file.path(dv, "sessionInfo_pureza.txt"))
  aviso("Listo. Informe en %s", file.path(dv, "pureza.txt"))
}

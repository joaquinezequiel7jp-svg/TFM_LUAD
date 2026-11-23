# =============================================================================
# funciones_comunes.R
# Funciones compartidas por los scripts de la exploración (v0.2).
# Cada cálculo se escribe UNA sola vez: si dos preguntas usan el z robusto,
# lo calculan con la misma función y no pueden dar resultados incoherentes.
# (Plan de scripts: documentacion/diseno_analisis.md §1, "Plan de scripts de la v0.2".)
#
# Uso, al comienzo de cada script (desde la carpeta TFM_LUAD):
#   source(file.path("scripts", "funciones_comunes.R"))
#
# Contenido:
#   z_robusto(x)              (x - mediana) / (1,4826 * MAD)
#   z_robusto_doble(x)        igual, con una MAD por debajo y otra por encima de la mediana
#   asimetria(x)              coeficiente de Bowley (cuartiles)
#   marcar_extremos(z, ...)   extremo sí/no para cada umbral, con el lado que corresponda
#   eta2_h(valores, grupos)   Kruskal-Wallis y eta2_H
#   prob_A(x, y)              A = P(x > y) (Mann-Whitney) y su p
#   categoria_A(A)            tamaño del efecto de A: despreciable / pequeño / mediano / grande (agregada el 2026-11-20)
#   fisher_2x2(a, b, c, d)    Fisher de una o dos colas, con razón de odds
#   spearman(x, y)            correlación de Spearman (rho, p, n) sin los pares con NA (agregada el 2026-11-18)
#   binomial_50(k, n)         binomial contra 50 %
#   ajustar_bh(p)             q de Benjamini-Hochberg (respeta los NA)
#   grupos_validos(g, minimo) qué elementos pertenecen a grupos con al menos `minimo`
#   leer_tabla_validada(...)  lee una tabla y se detiene si falta algo
#   preparar_salida(salida)   crea <salida>, <salida>/tablas y <salida>/figuras (agregadas el 2026-11-20:
#   guardar_tabla(t, ...)       cada tabla del informe también queda como archivo en tablas/;
#   guardar_figura(...)         cada figura en PNG y PDF en figuras/)
#   tabla_txt(t)              una tabla como texto para el informe, sin cortar columnas anchas
#
# Prueba: scripts/pruebas/probar_funciones_comunes.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

CONSTANTE_MAD <- 1.4826          # hace que la MAD equivalga al desvío estándar si los datos fueran normales
UMBRALES_EXTREMO <- c(2.5, 3.5, 5)   # Leys et al. 2013 (2,5); Iglewicz y Hoaglin 1993 (3,5); propio (5)
MIN_GRUPO <- 3                   # mínimo de archivos por grupo para probar (convención declarada)
CORTE_BOWLEY <- 0.2              # |Bowley| > 0,2 = "muy asimétrica" (convención declarada, revisable)
CORTES_A <- c(pequeno = 0.06, mediano = 0.14, grande = 0.21)  # |A - 0,5|: Vargha y Delaney (2000), POR VERIFICAR en el original

# -----------------------------------------------------------------------------
# z robusto. Si la MAD es 0 (más de la mitad de los valores iguales a la mediana),
# el z no se puede calcular: devuelve NA y deja la marca en el atributo "mad_cero".
# -----------------------------------------------------------------------------
z_robusto <- function(x) {
  stopifnot(is.numeric(x))
  med <- median(x, na.rm = TRUE)
  m <- CONSTANTE_MAD * median(abs(x - med), na.rm = TRUE)
  if (is.na(m) || m == 0) {
    z <- rep(NA_real_, length(x)); attr(z, "mad_cero") <- TRUE; return(z)
  }
  z <- (x - med) / m
  attr(z, "mad_cero") <- FALSE
  z
}

# MAD doble: los valores por debajo de la mediana se miden con la MAD de los que
# están por debajo (o en) la mediana, y los de arriba con la de los de arriba.
# Pensado para métricas asimétricas (decisión del 2026-11-17).
z_robusto_doble <- function(x) {
  stopifnot(is.numeric(x))
  if (all(is.na(x))) {   # grupo sin datos (agregado el 2026-11-18): NA, como z_robusto()
    z <- rep(NA_real_, length(x))
    attr(z, "mad_bajo") <- NA_real_; attr(z, "mad_alto") <- NA_real_; attr(z, "mad_cero") <- TRUE
    return(z)
  }
  med <- median(x, na.rm = TRUE)
  d <- abs(x - med)
  bajo <- !is.na(x) & x <= med
  alto <- !is.na(x) & x >= med
  m_bajo <- CONSTANTE_MAD * median(d[bajo])
  m_alto <- CONSTANTE_MAD * median(d[alto])
  z <- rep(NA_real_, length(x))
  if (!is.na(m_bajo) && m_bajo > 0) z[!is.na(x) & x < med] <- (x[!is.na(x) & x < med] - med) / m_bajo
  if (!is.na(m_alto) && m_alto > 0) z[!is.na(x) & x > med] <- (x[!is.na(x) & x > med] - med) / m_alto
  z[!is.na(x) & x == med] <- 0
  attr(z, "mad_bajo") <- m_bajo; attr(z, "mad_alto") <- m_alto
  z
}

# Coeficiente de Bowley: (Q3 + Q1 - 2 * mediana) / (Q3 - Q1). Usa solo cuartiles,
# así que unos pocos extremos no lo mueven. 0 = simétrica; positivo = cola hacia arriba.
asimetria <- function(x) {
  q <- quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  if (q[3] == q[1]) return(NA_real_)
  (q[3] + q[1] - 2 * q[2]) / (q[3] - q[1])
}

# Extremo sí/no para cada umbral. lado = "ambos" (métricas), "bajo" (atípico en la
# expresión: solo cuenta parecerse poco) o "alto". Devuelve una tabla con una
# columna lógica por umbral (extremo_2.5, extremo_3.5, extremo_5).
marcar_extremos <- function(z, umbrales = UMBRALES_EXTREMO, lado = c("ambos", "bajo", "alto")) {
  lado <- match.arg(lado)
  r <- lapply(umbrales, function(u) switch(lado,
    ambos = !is.na(z) & abs(z) > u,
    bajo  = !is.na(z) & z < -u,
    alto  = !is.na(z) & z > u))
  names(r) <- paste0("extremo_", umbrales)
  as.data.table(r)
}

# -----------------------------------------------------------------------------
# Kruskal-Wallis y eta2_H = (H - k + 1) / (n - k) (Tomczak y Tomczak 2014).
# Se descartan los NA. Con menos de 2 grupos o n <= k devuelve NA.
# Ojo con la escala: con n chico, la separación perfecta no llega a 1.
# -----------------------------------------------------------------------------
eta2_h <- function(valores, grupos) {
  ok <- !is.na(valores) & !is.na(grupos)
  v <- valores[ok]; g <- as.character(grupos[ok])
  k <- length(unique(g)); n <- length(v)
  if (k < 2 || n <= k) return(list(H = NA_real_, p = NA_real_, k = k, n = n, eta2_H = NA_real_))
  kw <- suppressWarnings(kruskal.test(v, factor(g)))
  H <- unname(kw$statistic)
  list(H = H, p = kw$p.value, k = k, n = n, eta2_H = (H - k + 1) / (n - k))
}

# A = U / (nx * ny) = probabilidad de que un valor de x supere a uno de y
# (empates cuentan 1/2, rangos promedio). 0,5 = sin diferencia. p de Mann-Whitney.
prob_A <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  nx <- length(x); ny <- length(y)
  if (nx == 0 || ny == 0) return(list(A = NA_real_, p = NA_real_))
  rk <- rank(c(x, y))
  A <- (sum(rk[seq_len(nx)]) - nx * (nx + 1) / 2) / (nx * ny)
  p <- suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value)
  list(A = A, p = p)
}

# Tamaño del efecto de A según la distancia a 0,5 (cortes CORTES_A; el lado no cambia la categoría).
# Se redondea a 10 decimales para que, p. ej., A = 0,44 cuente como 0,06 y no como 0,0599999.
categoria_A <- function(A) {
  d <- round(abs(A - 0.5), 10)
  ifelse(is.na(d), NA_character_,
         ifelse(d >= CORTES_A[["grande"]], "grande",
                ifelse(d >= CORTES_A[["mediano"]], "mediano",
                       ifelse(d >= CORTES_A[["pequeno"]], "pequeño", "despreciable"))))
}

# -----------------------------------------------------------------------------
# Fisher para una tabla 2x2:            evento sí | evento no
#                         en el grupo       a     |     b
#                         en el resto       c     |     d
# cola = "dos" (alineación con la condición) o "mayor" (¿el grupo tiene MÁS
# eventos que el resto? concentración de extremos). Razón de odds = estimación
# condicional de fisher.test (puede ser 0 o Inf con celdas en 0).
# -----------------------------------------------------------------------------
fisher_2x2 <- function(a, b, c, d, cola = c("dos", "mayor")) {
  cola <- match.arg(cola)
  stopifnot(all(c(a, b, c, d) >= 0))
  tabla <- matrix(c(a, b, c, d), 2, byrow = TRUE)
  f <- fisher.test(tabla, alternative = if (cola == "dos") "two.sided" else "greater")
  list(razon_odds = unname(f$estimate), p = f$p.value)
}

# Correlación de Spearman = Pearson sobre los rangos (empates: rango promedio).
# Descarta los pares con NA. Con menos de 3 pares o un vector constante devuelve NA.
spearman <- function(x, y) {
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 3 || length(unique(x)) < 2 || length(unique(y)) < 2)
    return(list(rho = NA_real_, p = NA_real_, n = n))
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value, n = n)
}

# Binomial contra 50 % (pares discordantes, pregunta 10b), de dos colas.
binomial_50 <- function(k, n) {
  if (n == 0) return(NA_real_)
  binom.test(k, n, p = 0.5)$p.value
}

# q de Benjamini-Hochberg; los NA se mantienen como NA y no cuentan como pruebas.
ajustar_bh <- function(p) {
  q <- rep(NA_real_, length(p)); ok <- !is.na(p)
  q[ok] <- p.adjust(p[ok], method = "BH")
  q
}

# TRUE para los elementos que pertenecen a un grupo con al menos `minimo` elementos.
grupos_validos <- function(grupos, minimo = MIN_GRUPO) {
  g <- as.character(grupos)
  tam <- table(g[!is.na(g)])
  !is.na(g) & g %in% names(tam)[tam >= minimo]
}

# -----------------------------------------------------------------------------
# Lee una tabla (tsv, también .gz) y se detiene con un mensaje claro si:
# el archivo no existe, está vacío, faltan columnas obligatorias, hay columnas
# repetidas, o una columna que debe ser numérica no lo es.
# -----------------------------------------------------------------------------
leer_tabla_validada <- function(ruta, columnas, numericas = character(0)) {
  if (!file.exists(ruta)) stop("No existe el archivo: ", ruta, call. = FALSE)
  t <- fread(ruta, sep = "\t", na.strings = c("", "NA"))
  if (nrow(t) == 0) stop("El archivo no tiene filas: ", ruta, call. = FALSE)
  if (anyDuplicated(names(t))) stop("Columnas repetidas en ", ruta, ": ",
                                    paste(unique(names(t)[duplicated(names(t))]), collapse = ", "), call. = FALSE)
  faltan <- setdiff(columnas, names(t))
  if (length(faltan)) stop("Faltan columnas en ", ruta, ": ", paste(faltan, collapse = ", "), call. = FALSE)
  no_num <- numericas[!vapply(numericas, function(cn) is.numeric(t[[cn]]), logical(1))]
  if (length(no_num)) stop("Columnas que deberían ser numéricas y no lo son en ", ruta, ": ",
                           paste(no_num, collapse = ", "), call. = FALSE)
  t
}

# -----------------------------------------------------------------------------
# Salidas de los scripts (2026-11-20, aprobado por el usuario). Estructura:
#   <salida>/<informe>.txt y sessionInfo_<script>.txt
#   <salida>/tablas/<código>_<nombre>.tsv   (TODA tabla que aparece en el informe)
#   <salida>/figuras/<código>_<nombre>.png y .pdf
# El código es el de la salida en la "Tabla única de las 13 preguntas" (p. ej., 2a, 3b).
# guardar_tabla y guardar_figura devuelven la ruta relativa a <salida>, para citarla
# en el informe. Una tabla sin filas se guarda igual (solo el encabezado): así se ve
# que se calculó y dio vacía.
# -----------------------------------------------------------------------------
preparar_salida <- function(salida, figuras = TRUE) {
  for (d in c(salida, file.path(salida, c("tablas", if (figuras) "figuras"))))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  invisible(salida)
}
guardar_tabla <- function(t, salida, nombre) {
  if (!grepl("\\.tsv$", nombre)) stop("El nombre de la tabla debe terminar en .tsv: ", nombre, call. = FALSE)
  ruta <- file.path(salida, "tablas", nombre)
  t <- as.data.table(t)
  if (!ncol(t)) file.create(ruta) else fwrite(t, ruta, sep = "\t")   # tabla sin columnas: archivo vacío
  invisible(file.path("tablas", nombre))   # invisible: Rscript no la imprime en la consola
}
guardar_figura <- function(dibujar, salida, nombre, ancho = 1800, alto = 1400, res = 130) {
  base <- file.path(salida, "figuras", nombre)
  png(paste0(base, ".png"), width = ancho, height = alto, res = res)
  tryCatch(dibujar(), finally = dev.off())
  pdf(paste0(base, ".pdf"), width = ancho / res, height = alto / res)
  tryCatch(dibujar(), finally = dev.off())
  invisible(file.path("figuras", paste0(nombre, c(".png", ".pdf"))))
}
tabla_txt <- function(t) {
  if (is.null(t) || !nrow(t)) return("(sin filas)")
  ant <- options(width = 10000); on.exit(options(ant))
  capture.output(print(as.data.frame(t), row.names = FALSE, right = FALSE))
}

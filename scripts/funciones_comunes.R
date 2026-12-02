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
# Agregadas el 2026-12-01 para el script 4 (explorar_variables.R; decisiones E6, E7, E9, E10, E11,
# V2, V10, V12 y parte 1, puntos 1-5, en documentacion/diseno_analisis.md §1):
#   max_mezclas_tabla(m)      máximo de mezclas de una prueba: el mayor entre 1000 y 20 x m (E11)
#   semilla_prueba(i)         semilla de la prueba i de una tabla (SEMILLA + i; punto 5a)
#   perm_adaptativa(...)      p por permutación adaptativa: bloques de 1000, corte con 10 mezclas al
#                             menos tan extremas, p = (k + 1) / (n + 1) (E11; punto 4)
#   kw_estratificado(...)     Kruskal-Wallis estratificado: H de cada estrato sumados, eta2_H
#                             combinado y p por permutación dentro de cada estrato (V10, V12; punto 5g)
#   a_van_elteren(...)        A del grupo contra el resto, combinado entre estratos con los pesos de
#                             van Elteren, y p de la prueba de van Elteren (V10, E6, V12; punto 3)
#   percentil_en_estrato(x,e) (rango - 0,5) / N dentro de cada estrato
#   spearman_estratificado()  Pearson sobre percentiles dentro de cada estrato (E6, V12; punto 2)
#   cmh_exacta(...)           Cochran-Mantel-Haenszel exacta de una cola; con un estrato, Fisher (V10; punto 5d)
#   breslow_day(...)          homogeneidad de la razón de odds entre estratos, sin Tarone (V10; punto 5c)
#   v_cramer_perm(...)        V de Cramér, V nulo medio y p por permutación (V2 2d, pregunta 14; punto 5e)
#   wilcoxon_delta(delta)     Wilcoxon de rangos con signo sobre Delta tumor - normal (E7; punto 5f)
#   categoria_eta2(x)         despreciable / pequeño / mediano / grande (Cohen, por verificar; E9; punto 5h)
#   cobertura_voraz(...)      variables de la 13c por cobertura conjunta con el voraz (E9; punto 1; punto 5b)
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

# =============================================================================
# Funciones del script 4 (explorar_variables.R), agregadas el 2026-12-01.
# Cada una dice qué decisión cumple (documentacion/diseno_analisis.md §1).
# =============================================================================

SEMILLA <- 20261201                # semilla fija de las permutaciones (punto 5a)
BLOQUE_MEZCLAS <- 1000             # mezclas por bloque y mínimo por prueba (E11; punto 4)
MIN_EXCESOS <- 10                  # corte: mezclas al menos tan extremas como el real (E11)
FACTOR_MAX_MEZCLAS <- 20           # máximo = 20 x m, m = pruebas de la tabla BH (E11)
TOLERANCIA_PERM <- 1e-10           # "al menos tan extremo" con tolerancia de redondeo (punto 4)
CORTES_ETA2 <- c(pequeno = 0.01, mediano = 0.06, grande = 0.14)  # Cohen, POR VERIFICAR (E9)
OBJETIVO_COBERTURA <- 0.8          # k = menor que llega al 80 % de la referencia (E9; punto 1)
K_MAX_VORAZ <- 5                   # tope de variables de la 13c (E9)
PASOS_MAX_VORAZ <- 20              # tope de pasos del voraz hasta que nada suma (punto 1)
TOLERANCIA_GANANCIA <- 1e-9        # una ganancia menor que esto es 0 (redondeo de una variable redundante)

max_mezclas_tabla <- function(m) as.integer(max(BLOQUE_MEZCLAS, FACTOR_MAX_MEZCLAS * m))
semilla_prueba <- function(i) SEMILLA + as.integer(i)

# -----------------------------------------------------------------------------
# Permutación adaptativa (E11; punto 4). `real` = estadístico observado (más grande = más
# extremo). `generar_bloque(B)` devuelve B estadísticos de datos mezclados. Se hacen bloques de
# 1000; después de cada bloque, si k (mezclas >= real) llega a 10, se corta; si no, se sigue hasta
# `max_mezclas`. p = (k + 1) / (n + 1): nunca 0 (Phipson y Smyth 2010, por verificar).
# Devuelve p, n (mezclas hechas), k y la media de los estadísticos mezclados (para el V nulo).
# -----------------------------------------------------------------------------
perm_adaptativa <- function(real, generar_bloque, max_mezclas = BLOQUE_MEZCLAS, semilla = NULL,
                            bloque = BLOQUE_MEZCLAS, min_excesos = MIN_EXCESOS) {
  if (is.na(real)) return(list(p = NA_real_, n = 0L, k = NA_integer_, media = NA_real_))
  if (!is.null(semilla)) set.seed(semilla)
  tol <- TOLERANCIA_PERM * max(1, abs(real))
  n <- 0L; k <- 0L; suma <- 0
  repeat {
    b <- min(bloque, max_mezclas - n)
    if (b <= 0) break
    s <- generar_bloque(b)
    if (length(s) != b) stop("perm_adaptativa: el generador devolvió ", length(s), " valores y se pidieron ", b, call. = FALSE)
    k <- k + sum(s >= real - tol)
    suma <- suma + sum(s)
    n <- n + as.integer(b)
    if (k >= min_excesos || n >= max_mezclas) break
  }
  list(p = (k + 1) / (n + 1), n = n, k = as.integer(k), media = suma / n)
}

# -----------------------------------------------------------------------------
# Kruskal-Wallis estratificado (V10, pregunta 7; V12, pregunta 13 en la PCA de todos; punto 5g).
# En cada estrato: H con corrección por empates (como kruskal.test), con los grupos presentes en
# ese estrato; un estrato con menos de 2 grupos (o N <= K) no aporta. H = suma de los H.
# eta2_H combinado = suma(H_c - K_c + 1) / suma(N_c - K_c). p por permutación de las etiquetas de
# grupo DENTRO de cada estrato (equivale a mezclar los rangos con los grupos fijos).
# -----------------------------------------------------------------------------
kw_estratificado <- function(valores, grupos, estratos, max_mezclas = BLOQUE_MEZCLAS, semilla = NULL) {
  ok <- !is.na(valores) & !is.na(grupos) & !is.na(estratos)
  v <- valores[ok]; g <- as.character(grupos[ok]); e <- as.character(estratos[ok])
  partes <- list(); det <- list()
  for (s in sort(unique(e))) {
    i <- which(e == s); N <- length(i)
    f <- factor(g[i]); K <- nlevels(f); H <- NA_real_
    if (K >= 2 && N > K) {
      r <- rank(v[i]); te <- table(v[i]); C <- 1 - sum(te^3 - te) / (N^3 - N)
      if (C > 0) {
        gc <- as.integer(f)
        calc <- local({
          nk <- tabulate(gc, K); cte <- 12 / (N * (N + 1)); NN <- N; CC <- C
          function(S) (cte * colSums(S^2 / nk) - 3 * (NN + 1)) / CC
        })
        H <- calc(rowsum(matrix(r), gc))
        partes[[length(partes) + 1]] <- list(r = r, gc = gc, N = N, K = K, H = H, calc = calc)
      }
    }
    det[[length(det) + 1]] <- data.table(estrato = s, N = N, K = K, H = H)
  }
  detalle <- rbindlist(det)
  if (!length(partes))
    return(list(H = NA_real_, gl = NA_integer_, eta2_H = NA_real_, p = NA_real_, n_mezclas = 0L,
                k = NA_integer_, detalle = detalle))
  H <- sum(vapply(partes, `[[`, numeric(1), "H"))
  gl <- sum(vapply(partes, function(pt) pt$K - 1L, integer(1)))
  eta2 <- sum(vapply(partes, function(pt) pt$H - pt$K + 1, numeric(1))) /
          sum(vapply(partes, function(pt) pt$N - pt$K, numeric(1)))
  generar <- function(B) {
    tot <- numeric(B)
    for (pt in partes) {
      idx <- replicate(B, sample.int(pt$N))
      P <- matrix(pt$r[idx], nrow = pt$N)
      tot <- tot + pt$calc(rowsum(P, pt$gc))
    }
    tot
  }
  pr <- perm_adaptativa(H, generar, max_mezclas, semilla)
  list(H = H, gl = gl, eta2_H = eta2, p = pr$p, n_mezclas = pr$n, k = pr$k, detalle = detalle)
}

# -----------------------------------------------------------------------------
# A de van Elteren (V10, E6, V12; punto 3). En cada estrato, A_c = U / (n_grupo x n_resto) (como
# prob_A). A = promedio de los A_c con los pesos de la prueba de van Elteren, n_grupo x n_resto /
# (N_c + 1): así A - 0,5 tiene siempre el signo de z. Un estrato sin archivos del grupo o del
# resto no entra. p: aproximación normal de la prueba de van Elteren, con corrección por empates,
# de dos colas. Con un solo estrato coincide con Mann-Whitney sin corrección de continuidad.
# -----------------------------------------------------------------------------
a_van_elteren <- function(valores, en_grupo, estratos) {
  ok <- !is.na(valores) & !is.na(en_grupo) & !is.na(estratos)
  v <- valores[ok]; g <- as.logical(en_grupo[ok]); e <- as.character(estratos[ok])
  est <- 0; esp <- 0; vari <- 0; sw <- 0; swa <- 0; det <- list()
  for (s in sort(unique(e))) {
    i <- e == s; x <- v[i]; gi <- g[i]; N <- length(x); n1 <- sum(gi); n2 <- N - n1
    if (n1 == 0 || n2 == 0) {
      det[[length(det) + 1]] <- data.table(estrato = s, n_grupo = n1, n_resto = n2, A = NA_real_, peso = 0)
      next
    }
    r <- rank(x); W <- sum(r[gi]); U <- W - n1 * (n1 + 1) / 2
    te <- table(x); varW <- n1 * n2 / 12 * ((N + 1) - sum(te^3 - te) / (N * (N - 1)))
    w <- n1 * n2 / (N + 1)
    est <- est + W / (N + 1); esp <- esp + n1 / 2; vari <- vari + varW / (N + 1)^2
    sw <- sw + w; swa <- swa + w * U / (n1 * n2)
    det[[length(det) + 1]] <- data.table(estrato = s, n_grupo = n1, n_resto = n2, A = U / (n1 * n2), peso = w)
  }
  detalle <- rbindlist(det)
  if (sw == 0) return(list(A = NA_real_, z = NA_real_, p = NA_real_, estratos_usados = 0L, detalle = detalle))
  z <- if (vari > 0) (est - esp) / sqrt(vari) else NA_real_
  list(A = swa / sw, z = z, p = if (is.na(z)) NA_real_ else 2 * pnorm(-abs(z)),
       estratos_usados = sum(detalle$peso > 0), detalle = detalle)
}

# -----------------------------------------------------------------------------
# Spearman estratificado (E6, V12; punto 2): cada variable pasa a percentiles dentro de cada
# estrato, (rango - 0,5) / N_c, y se calcula Pearson con todos. rho2 = fracción. p de cor.test
# (n - 2 grados de libertad). Con un solo estrato es igual a spearman().
# -----------------------------------------------------------------------------
percentil_en_estrato <- function(x, estratos) {
  p <- rep(NA_real_, length(x)); e <- as.character(estratos)
  for (s in unique(e[!is.na(e)])) {
    i <- which(e == s & !is.na(x))
    if (length(i)) p[i] <- (rank(x[i]) - 0.5) / length(i)
  }
  p
}
spearman_estratificado <- function(x, y, estratos) {
  ok <- !is.na(x) & !is.na(y) & !is.na(estratos)
  n <- sum(ok)
  px <- percentil_en_estrato(x[ok], estratos[ok]); py <- percentil_en_estrato(y[ok], estratos[ok])
  if (n < 3 || length(unique(px)) < 2 || length(unique(py)) < 2)
    return(list(rho = NA_real_, rho2 = NA_real_, p = NA_real_, n = n))
  ct <- cor.test(px, py, method = "pearson")
  rho <- unname(ct$estimate)
  list(rho = rho, rho2 = rho^2, p = ct$p.value, n = n)
}

# -----------------------------------------------------------------------------
# Tablas 2x2 por estrato:           evento sí | evento no
#                     en el grupo        a     |     b
#                     en el resto        c     |     d
# Un estrato es "evaluable" si sus cuatro márgenes son > 0 (punto 5d).
# -----------------------------------------------------------------------------
tablas_2x2_por_estrato <- function(evento, en_grupo, estratos) {
  ok <- !is.na(evento) & !is.na(en_grupo) & !is.na(estratos)
  ev <- as.logical(evento[ok]); g <- as.logical(en_grupo[ok]); e <- as.character(estratos[ok])
  tb <- rbindlist(lapply(sort(unique(e)), function(s) {
    i <- e == s
    data.table(estrato = s, a = sum(g[i] & ev[i]), b = sum(g[i] & !ev[i]),
               c = sum(!g[i] & ev[i]), d = sum(!g[i] & !ev[i]))
  }))
  if (!nrow(tb)) tb <- data.table(estrato = character(0), a = integer(0), b = integer(0), c = integer(0), d = integer(0))
  tb[, evaluable := (a + b) > 0 & (c + d) > 0 & (a + c) > 0 & (b + d) > 0]
  tb
}

# CMH exacta de una cola: ¿el grupo tiene MÁS eventos que el resto? (V10; punto 5d).
# Estratos no evaluables fuera; con uno solo, Fisher de una cola; sin ninguno, NA.
cmh_exacta <- function(evento, en_grupo, estratos) {
  tb <- tablas_2x2_por_estrato(evento, en_grupo, estratos)
  u <- tb[evaluable == TRUE]
  if (!nrow(u)) return(list(razon_odds = NA_real_, p = NA_real_, estratos_usados = 0L, tablas = tb))
  if (nrow(u) == 1) {
    f <- fisher_2x2(u$a, u$b, u$c, u$d, cola = "mayor")
    return(list(razon_odds = f$razon_odds, p = f$p, estratos_usados = 1L, tablas = tb))
  }
  arr <- array(unlist(lapply(seq_len(nrow(u)), function(k) c(u$a[k], u$c[k], u$b[k], u$d[k]))),
               dim = c(2, 2, nrow(u)))
  m <- mantelhaen.test(arr, alternative = "greater", exact = TRUE)
  list(razon_odds = unname(m$estimate), p = m$p.value, estratos_usados = nrow(u), tablas = tb)
}

# Breslow-Day sin corrección de Tarone (V10; punto 5c): ¿la razón de odds es la misma en los
# estratos? Solo con al menos 2 estratos evaluables y razón de odds común (Mantel-Haenszel)
# finita y > 0; si no, NA con el motivo. Aviso descriptivo: no señala.
breslow_day <- function(evento, en_grupo, estratos) {
  u <- tablas_2x2_por_estrato(evento, en_grupo, estratos)[evaluable == TRUE]
  sin_dato <- function(motivo) list(estadistico = NA_real_, gl = NA_integer_, p = NA_real_, motivo = motivo)
  if (nrow(u) < 2) return(sin_dato("menos de 2 estratos evaluables"))
  n <- u$a + u$b + u$c + u$d
  or <- sum(u$a * u$d / n) / sum(u$b * u$c / n)
  if (!is.finite(or) || or <= 0) return(sin_dato("razón de odds común 0 o infinita"))
  x2 <- 0
  for (k in seq_len(nrow(u))) {
    n1 <- u$a[k] + u$b[k]; n2 <- u$c[k] + u$d[k]; m1 <- u$a[k] + u$c[k]
    lo <- max(0, m1 - n2); hi <- min(n1, m1)
    if (abs(or - 1) < 1e-12) {
      ae <- n1 * m1 / (n1 + n2)
    } else {   # a esperado con la razón de odds común: raíz de una cuadrática dentro de [lo, hi]
      qa <- 1 - or; qb <- n2 - m1 + or * (n1 + m1); qc <- -or * n1 * m1
      raices <- (-qb + c(-1, 1) * sqrt(qb^2 - 4 * qa * qc)) / (2 * qa)
      ae <- raices[raices >= lo - 1e-9 & raices <= hi + 1e-9][1]
    }
    vk <- 1 / (1 / ae + 1 / (n1 - ae) + 1 / (m1 - ae) + 1 / (n2 - m1 + ae))
    x2 <- x2 + (u$a[k] - ae)^2 / vk
  }
  gl <- nrow(u) - 1L
  list(estadistico = x2, gl = gl, p = pchisq(x2, gl, lower.tail = FALSE), motivo = "")
}

# -----------------------------------------------------------------------------
# V de Cramér con p por permutación (V2 punto 2d, salida 10d; pregunta 14; punto 5e).
# chi2 sin corrección de continuidad; V = raíz(chi2 / (n x (mín(filas, columnas) - 1))).
# Se mezcla y (la segunda variable; en la 10d, "tiene par") y se recalcula V; V nulo = promedio
# de V en las mezclas hechas.
# -----------------------------------------------------------------------------
v_cramer_perm <- function(x, y, max_mezclas = BLOQUE_MEZCLAS, semilla = NULL) {
  ok <- !is.na(x) & !is.na(y)
  fx <- factor(x[ok]); fy <- factor(y[ok]); n <- length(fx); kx <- nlevels(fx); ky <- nlevels(fy)
  if (kx < 2 || ky < 2)
    return(list(chi2 = NA_real_, V = NA_real_, V_nulo = NA_real_, p = NA_real_, n_mezclas = 0L, k = NA_integer_, n = n))
  cx <- as.integer(fx); cy <- as.integer(fy); celdas <- kx * ky; minimo <- min(kx, ky) - 1
  esp <- as.vector(outer(tabulate(cx, kx), tabulate(cy, ky)) / n)   # celda (i, j) en i + (j - 1) * kx
  v_de <- function(obs) sqrt(colSums((obs - esp)^2 / esp) / (n * minimo))
  V <- v_de(matrix(tabulate(cx + (cy - 1L) * kx, celdas), ncol = 1))
  generar <- function(B) {
    Y <- replicate(B, cy[sample.int(n)])
    cod <- cx + (Y - 1L) * kx + rep((seq_len(B) - 1L) * celdas, each = n)
    v_de(matrix(tabulate(cod, celdas * B), nrow = celdas))
  }
  pr <- perm_adaptativa(V, generar, max_mezclas, semilla)
  list(chi2 = V^2 * n * minimo, V = V, V_nulo = pr$media, p = pr$p, n_mezclas = pr$n, k = pr$k, n = n)
}

# -----------------------------------------------------------------------------
# Wilcoxon de rangos con signo sobre Delta = tumor - normal por par (E7; punto 5f).
# R descarta los Delta = 0 de la prueba (aproximación normal, corrección de continuidad y por
# empates); se informan aparte, con los Delta > 0 y < 0 y la mediana.
# -----------------------------------------------------------------------------
wilcoxon_delta <- function(delta) {
  d <- delta[!is.na(delta)]
  r <- list(n_pares = length(d), n_mayor = sum(d > 0), n_menor = sum(d < 0), n_igual = sum(d == 0),
            prop_mayor = if (length(d)) mean(d > 0) else NA_real_,
            mediana = if (length(d)) median(d) else NA_real_, p = NA_real_)
  if (any(d != 0)) r$p <- suppressWarnings(wilcox.test(d, exact = FALSE)$p.value)
  r
}

# Categoría del tamaño del efecto para eta2_H o rho2 (Cohen, cortes CORTES_ETA2, por verificar; E9).
categoria_eta2 <- function(x) {
  x <- round(x, 10)
  ifelse(is.na(x), NA_character_,
         ifelse(x >= CORTES_ETA2[["grande"]], "grande",
                ifelse(x >= CORTES_ETA2[["mediano"]], "mediano",
                       ifelse(x >= CORTES_ETA2[["pequeno"]], "pequeño", "despreciable"))))
}

# -----------------------------------------------------------------------------
# Cobertura conjunta con el algoritmo voraz (E9, 13c; punto 1; punto 5b).
#   ejes        matriz archivos x ejes (puntajes de la PCA; en la práctica, los 10 primeros)
#   pct_eje     % de variación de cada eje
#   candidatas  lista con nombre: las variables de la vía (ii) de esa PCA (numéricas o con grupos)
#   estratos    NULL (PCA de tumores o de normales) o la condición (PCA de todos)
# Los ejes y las variables numéricas pasan a percentiles dentro de cada estrato; una numérica
# con faltantes recibe 0,5 donde falta y una columna "falta sí/no" (punto 5b); una con grupos
# entra como indicadoras (NA = "(sin dato)"). Con estratos, el modelo incluye siempre la
# indicadora del estrato (base): una variable que solo separa estratos no suma nada.
# Cobertura(S) = suma sobre los ejes de máx(0, R2 ajustado del eje sobre S) x % del eje.
# En cada paso entra la variable que más cobertura da (empate: la primera de `candidatas`); se
# detiene cuando ninguna suma más que TOLERANCIA_GANANCIA o a los PASOS_MAX_VORAZ pasos.
# Referencia = cobertura final; k = menor paso que llega al 80 % de la referencia, tope 5.
# -----------------------------------------------------------------------------
.columnas_variable <- function(x, estratos) {
  if (is.numeric(x)) {
    falta <- is.na(x)
    if (all(falta)) return(NULL)
    p <- percentil_en_estrato(x, estratos); p[falta] <- 0.5
    m <- matrix(p, ncol = 1)
    if (any(falta)) m <- cbind(m, as.numeric(falta))
    return(m)
  }
  f <- as.character(x); f[is.na(f)] <- "(sin dato)"; f <- factor(f)
  if (nlevels(f) < 2) return(NULL)
  model.matrix(~ f)[, -1, drop = FALSE]
}
.r2_ajustado <- function(Y, X) {
  n <- nrow(Y); X1 <- if (is.null(X)) matrix(1, n, 1) else cbind(1, X); q <- qr(X1); p <- q$rank - 1L
  if (n - p - 1 <= 0) return(rep(NA_real_, ncol(Y)))
  res <- qr.resid(q, Y)
  sst <- colSums(sweep(Y, 2, colMeans(Y))^2)
  1 - (colSums(res^2) / sst) * (n - 1) / (n - p - 1)
}
cobertura_voraz <- function(ejes, pct_eje, candidatas, estratos = NULL, objetivo = OBJETIVO_COBERTURA,
                            k_max = K_MAX_VORAZ, pasos_max = PASOS_MAX_VORAZ) {
  ejes <- as.matrix(ejes); n <- nrow(ejes)
  if (length(pct_eje) != ncol(ejes)) stop("cobertura_voraz: un % de variación por eje", call. = FALSE)
  if (!is.list(candidatas) || is.null(names(candidatas)) || any(names(candidatas) == ""))
    stop("cobertura_voraz: `candidatas` tiene que ser una lista con nombre", call. = FALSE)
  if (any(lengths(candidatas) != n)) stop("cobertura_voraz: cada candidata tiene que tener un valor por archivo", call. = FALSE)
  est <- if (is.null(estratos)) rep("todos", n) else as.character(estratos)
  Y <- matrix(apply(ejes, 2, percentil_en_estrato, estratos = est), nrow = n)
  base <- if (length(unique(est)) > 1) model.matrix(~ factor(est))[, -1, drop = FALSE] else NULL
  cols <- lapply(candidatas, .columnas_variable, estratos = est)
  cols <- cols[!vapply(cols, is.null, logical(1))]
  cobertura <- function(sel) {
    X <- do.call(cbind, c(list(base), unname(cols[sel])))
    r <- .r2_ajustado(Y, X)
    if (anyNA(r)) return(-Inf)
    sum(pmax(0, r) * pct_eje)
  }
  sel <- character(0); actual <- cobertura(sel); curva <- list()
  for (paso in seq_len(min(pasos_max, length(cols)))) {
    resto <- setdiff(names(cols), sel)
    if (!length(resto)) break
    val <- vapply(resto, function(v) cobertura(c(sel, v)), numeric(1))
    mejor <- which.max(val)
    ganancia <- unname(val[mejor]) - actual
    if (!is.finite(val[mejor]) || ganancia <= TOLERANCIA_GANANCIA) break
    sel <- c(sel, resto[mejor]); actual <- unname(val[mejor])
    curva[[length(curva) + 1]] <- data.table(paso = length(sel), variable = resto[mejor],
                                             cobertura = actual, ganancia = ganancia)
  }
  curva <- rbindlist(curva)
  if (!nrow(curva))
    return(list(elegidas = character(0), k = 0L, referencia = 0, objetivo = objetivo,
                curva = data.table(paso = integer(0), variable = character(0), cobertura = numeric(0),
                                   ganancia = numeric(0), fraccion_de_referencia = numeric(0))))
  ref <- curva$cobertura[nrow(curva)]
  curva[, fraccion_de_referencia := cobertura / ref]
  k <- min(which(curva$fraccion_de_referencia >= objetivo - 1e-12)[1], k_max)
  list(elegidas = curva$variable[seq_len(k)], k = as.integer(k), referencia = ref, objetivo = objetivo, curva = curva)
}

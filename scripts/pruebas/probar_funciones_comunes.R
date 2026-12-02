# =============================================================================
# probar_funciones_comunes.R
# Prueba de scripts/funciones_comunes.R contra resultados conocidos de antemano
# (calculados a mano o con otra herramienta), no contra lo que dé la función.
#
#   z_robusto        un valor lejano en un vector simétrico: solo ese sale extremo;
#                    vector con MAD = 0: devuelve NA y lo avisa
#   z_robusto_doble  vector con cola larga hacia arriba (MAD = 1,26; MAD de abajo
#                    = 1,04; MAD de arriba = 3,11): con umbral 2,5 la MAD simple
#                    marca 2 valores (6 y 10) y la doble solo 1 (10)
#   asimetria        1:9 -> 0; el vector con cola larga -> 0,469
#   marcar_extremos  lado "bajo" solo marca los negativos
#   eta2_h           separación perfecta de 10 valores en 2 grupos de 5:
#                    H = 6,818, eta2_H = 0,727 (ejemplo de la pregunta 13)
#   prob_A           x todo por encima de y -> A = 1; x igual a y -> A = 0,5
#   fisher_2x2       11/0 contra 23/518, una cola: p = phyper(10, 34, 518, 11, cola superior)
#   binomial_50      14 de 16 -> p = 274/65536 = 0,00418 (ejemplo de la placa 1758)
#   categoria_A      (2026-11-20) 0,5 despreciable; 0,44 y 0,60 pequeño; 0,36 mediano;
#                    0,75 y 0,17 grande; NA -> NA
#   spearman         (2026-11-18) muestra E contra el perfil típico = 0,829; con un
#                    empate = 0,638 (ejemplos de preguntas_repaso.md); vector
#                    constante -> NA; descarta los pares con NA
#   z_robusto_doble  (2026-11-18) grupo todo NA -> NA, sin error
#   ajustar_bh       igual a p.adjust("BH") y respeta los NA
#   grupos_validos   grupos de 3, 2 y 1 elementos y un NA
#   leer_tabla_validada  tabla correcta -> la lee; columna faltante, columna no
#                    numérica y archivo inexistente -> se detiene (controles de error)
#   salidas          (2026-11-20) preparar_salida crea tablas/ y figuras/; guardar_tabla
#                    guarda en tablas/ (también una tabla sin filas, con su encabezado) y
#                    se detiene si el nombre no termina en .tsv; guardar_figura deja el
#                    PNG y el PDF; tabla_txt de una tabla vacía -> "(sin filas)"
#
# Agregado el 2026-12-01 (funciones del script 4; resultados esperados calculados con Python/scipy,
# fuera de R, en el entorno de Claude: scratchpad parte1/ref.py, ref2.py y ref3.py):
#   perm_adaptativa  generadores fijos: siempre por encima (corta en 1000, p = 1); nunca (llega
#                    al máximo 2800 en bloques 1000 + 1000 + 800, p = 1/2801); 1 de cada 1000
#                    (corta en 10 000, p = 11/10001); igual al real con redondeo (cuenta)
#   kw_estratificado separación perfecta en 2 estratos de 6: H = 3,857 + 3,857, eta2_H 0,714,
#                    p exacto 0,01 (se acepta 0,003-0,025); solo composición: H = 0, p = 1 (con
#                    todos, eta2_H 0,130); estrato con un solo grupo no aporta (H = 2, gl = 1)
#   a_van_elteren    2 estratos con empates: A 0,29, z -1,2331, p 0,2175; un estrato = Mann-Whitney
#                    sin corrección (A 0,40625, p 0,6612); contra coin si está instalado
#   spearman_estratificado  rho 0,1478 (p 0,6836); solo composición: 0 (con todos, 0,762); con un
#                    estrato = spearman()
#   cmh_exacta       p 0,03646 (convolución de hipergeométricas); estrato sin grupo o sin eventos
#                    fuera -> Fisher de una cola del otro (0,1680)
#   breslow_day      X2 8,4485, p 0,003653; un estrato -> NA; contra DescTools si está instalado
#   v_cramer_perm    chi2 1,667, V 0,333 (contra DescTools si está); asociación perfecta con 30
#                    archivos: k = 0, p = 1/2001; misma semilla -> mismo resultado
#   wilcoxon_delta   p 0,06584 (igual a scipy y a la fórmula de R); conteos y mediana; todo 0 -> NA
#   categoria_eta2   cortes 0,01 / 0,06 / 0,14
#   cobertura_voraz  40 archivos inventados, 3 ejes (20 %, 10 %, 5 %): elige a, cc, f, d
#                    (19,145 / 28,074 / 29,906 / 29,917), nunca b (= a reescalada), k = 2;
#                    con 2 estratos, una variable que solo separa estratos no entra
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/pruebas/probar_funciones_comunes.R
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# =============================================================================

FUNCIONES <- file.path("scripts", "funciones_comunes.R")
if (!file.exists(FUNCIONES)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", FUNCIONES, ")")
source(FUNCIONES)

n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- isTRUE(condicion)
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", detalle, "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}
cerca <- function(a, b, tol = 1e-3) isTRUE(all.equal(a, b, tolerance = tol))
se_detiene <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

cat("z_robusto\n")
x <- c(10, 11, 9, 10, 12, 8, 10, 11, 9, 40)
z <- z_robusto(x)
comprobar("solo el valor lejano (40) supera 3,5",
          identical(which(abs(z) > 3.5), 10L), paste("marcados:", paste(which(abs(z) > 3.5), collapse = ",")))
z0 <- z_robusto(c(5, 5, 5, 5, 7))
comprobar("MAD = 0 -> NA y aviso en el atributo", all(is.na(z0)) && isTRUE(attr(z0, "mad_cero")))

cat("z_robusto_doble y asimetria\n")
cola <- c(1, 1.1, 1.2, 1.4, 1.7, 2.1, 2.8, 4, 6, 10)
zs <- z_robusto(cola); zd <- z_robusto_doble(cola)
comprobar("MAD de abajo = 1,038 y de arriba = 3,113",
          cerca(attr(zd, "mad_bajo"), 1.03782) && cerca(attr(zd, "mad_alto"), 3.11346),
          sprintf("abajo %.4f, arriba %.4f", attr(zd, "mad_bajo"), attr(zd, "mad_alto")))
comprobar("con 2,5, la MAD simple marca 6 y 10", identical(cola[abs(zs) > 2.5], c(6, 10)))
comprobar("con 2,5, la MAD doble marca solo 10", identical(cola[abs(zd) > 2.5], 10))
comprobar("Bowley de 1:9 = 0", cerca(asimetria(1:9), 0))
comprobar("Bowley del vector con cola = 0,469", cerca(asimetria(cola), 0.4693878), sprintf("da %.4f", asimetria(cola)))

zna <- tryCatch(z_robusto_doble(c(NA_real_, NA_real_, NA_real_)), error = function(e) NULL)
comprobar("z_robusto_doble con un grupo todo NA: NA, sin error", !is.null(zna) && all(is.na(zna)))

cat("marcar_extremos\n")
m <- marcar_extremos(c(-4, 0, 4), umbrales = 3, lado = "bajo")
comprobar("lado 'bajo' marca solo el negativo", identical(m$extremo_3, c(TRUE, FALSE, FALSE)))
m2 <- marcar_extremos(c(-4, 0, 4, NA))
comprobar("lado 'ambos', tres umbrales, NA = no extremo",
          identical(names(m2), c("extremo_2.5", "extremo_3.5", "extremo_5")) &&
            identical(m2$extremo_3.5, c(TRUE, FALSE, TRUE, FALSE)))

cat("eta2_h y prob_A\n")
e <- eta2_h(c(-3.1, -2.4, -2.8, -1.9, -2.2, 2.0, 2.6, 1.8, 3.0, 2.5), rep(c("A", "B"), each = 5))
comprobar("H = 6,818 y eta2_H = 0,727", cerca(e$H, 6.818182) && cerca(e$eta2_H, 0.7272727),
          sprintf("H %.4f, eta2_H %.4f", e$H, e$eta2_H))
comprobar("un solo grupo -> NA", is.na(eta2_h(1:5, rep("A", 5))$eta2_H))
comprobar("A = 1 si x está todo por encima", cerca(prob_A(6:10, 1:5)$A, 1))
comprobar("A = 0,5 si x e y son iguales", cerca(prob_A(1:5, 1:5)$A, 0.5))

comprobar("categoria_A: 0,5 / 0,44 / 0,60 / 0,36 / 0,75 / 0,17 / NA",
          identical(categoria_A(c(0.5, 0.44, 0.60, 0.36, 0.75, 0.17, NA)),
                    c("despreciable", "pequeño", "pequeño", "mediano", "grande", "grande", NA)),
          paste(categoria_A(c(0.5, 0.44, 0.60, 0.36, 0.75, 0.17, NA)), collapse = ", "))

cat("fisher_2x2 y binomial_50\n")
f1 <- fisher_2x2(11, 0, 23, 518, cola = "mayor")
comprobar("Fisher de una cola = hipergeométrica", cerca(f1$p, phyper(10, 34, 518, 11, lower.tail = FALSE), 1e-6),
          sprintf("da %.3g", f1$p))
f2 <- fisher_2x2(5, 5, 50, 50, cola = "dos")
comprobar("sin diferencia: p = 1 y razón de odds = 1", cerca(f2$p, 1) && cerca(f2$razon_odds, 1))
comprobar("binomial 14 de 16 = 0,00418", cerca(binomial_50(14, 16), 274 / 65536, 1e-6))
comprobar("binomial 8 de 16 = 1", cerca(binomial_50(8, 16), 1))

cat("spearman\n")
perfil <- c(11.8, 10.1, 8.2, 6.1, 4.1, 2.1)
s1 <- spearman(c(9, 10.5, 9.5, 7.5, 6, 5.5), perfil)
comprobar("muestra E contra el perfil típico = 0,829", cerca(s1$rho, 0.8285714) && s1$n == 6, sprintf("da %.4f", s1$rho))
s2 <- spearman(c(9, 10.5, 9.5, 9.5, 6, 5.5), perfil)
comprobar("con un empate (rango promedio) = 0,638", cerca(s2$rho, 0.6377481), sprintf("da %.4f", s2$rho))
comprobar("vector constante -> NA", is.na(spearman(rep(1, 5), 1:5)$rho))
s3 <- spearman(c(1, 2, 3, NA, 5), c(2, 4, 6, 8, NA))
comprobar("descarta los pares con NA (quedan 3, rho = 1)", s3$n == 3 && cerca(s3$rho, 1))

cat("ajustar_bh y grupos_validos\n")
p <- c(0.01, 0.04, NA, 0.03, 0.2)
q <- ajustar_bh(p)
comprobar("igual a p.adjust y respeta el NA",
          is.na(q[3]) && cerca(q[-3], p.adjust(p[-3], "BH"), 1e-9))
g <- c("a", "a", "a", "b", "b", "c", NA)
comprobar("solo el grupo de 3", identical(grupos_validos(g), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)))

cat("leer_tabla_validada\n")
tmp <- tempfile(fileext = ".tsv")
data.table::fwrite(data.table::data.table(archivo = c("f1", "f2"), valor = c(1.5, 2), texto = c("x", "y")), tmp, sep = "\t")
t <- tryCatch(leer_tabla_validada(tmp, c("archivo", "valor"), numericas = "valor"), error = function(e) NULL)
comprobar("tabla correcta: la lee", !is.null(t) && nrow(t) == 2)
comprobar("columna faltante: se detiene", se_detiene(leer_tabla_validada(tmp, c("archivo", "no_existe"))))
comprobar("columna no numérica: se detiene", se_detiene(leer_tabla_validada(tmp, c("texto"), numericas = "texto")))
comprobar("archivo inexistente: se detiene", se_detiene(leer_tabla_validada(file.path(tempdir(), "no_hay.tsv"), "a")))

cat("salidas: preparar_salida, guardar_tabla, guardar_figura, tabla_txt\n")
dsal <- file.path(tempdir(), "prueba_salidas"); unlink(dsal, recursive = TRUE)
preparar_salida(dsal)
comprobar("crea tablas/ y figuras/", all(dir.exists(file.path(dsal, c("tablas", "figuras")))))
r1 <- guardar_tabla(data.table::data.table(a = 1:2, b = c("x", "y")), dsal, "2a_prueba.tsv")
comprobar("guarda la tabla en tablas/ y devuelve la ruta relativa",
          identical(r1, file.path("tablas", "2a_prueba.tsv")) &&
            nrow(data.table::fread(file.path(dsal, r1))) == 2)
guardar_tabla(data.table::data.table(cohorte = character(0), archivo = character(0)), dsal, "2c_vacia.tsv")
comprobar("una tabla sin filas queda con su encabezado",
          identical(readLines(file.path(dsal, "tablas", "2c_vacia.tsv")), "cohorte\tarchivo"))
comprobar("nombre sin .tsv: se detiene", se_detiene(guardar_tabla(data.table::data.table(a = 1), dsal, "2a_prueba")))
rf <- guardar_figura(function() plot(1:3), dsal, "2d_prueba", ancho = 600, alto = 400)
comprobar("guardar_figura deja el PNG y el PDF en figuras/",
          all(file.exists(file.path(dsal, rf))) && identical(basename(rf), c("2d_prueba.png", "2d_prueba.pdf")))
comprobar("tabla_txt de una tabla vacía -> (sin filas)", identical(tabla_txt(data.table::data.table()), "(sin filas)"))

# =============================================================================
# Funciones del script 4 (agregadas el 2026-12-01)
# =============================================================================
expandir_2x2 <- function(tablas) {   # tablas: lista de c(a, b, c, d) con nombre = estrato
  do.call(rbind, lapply(names(tablas), function(s) { t <- tablas[[s]]
    data.frame(estrato = s,
               en_grupo = rep(c(TRUE, TRUE, FALSE, FALSE), t),
               evento   = rep(c(TRUE, FALSE, TRUE, FALSE), t)) }))
}

cat("perm_adaptativa\n")
comprobar("max_mezclas_tabla: 10 pruebas -> 1000; 140 -> 2800",
          max_mezclas_tabla(10) == 1000 && max_mezclas_tabla(140) == 2800)
p1 <- perm_adaptativa(1, function(B) rep(5, B), max_mezclas = 2800)
comprobar("siempre por encima: corta en 1000 y p = 1", p1$n == 1000 && p1$k == 1000 && cerca(p1$p, 1, 1e-12))
p2 <- perm_adaptativa(1, function(B) rep(0, B), max_mezclas = 2800)
comprobar("nunca por encima: llega a 2800 y p = 1/2801", p2$n == 2800 && p2$k == 0 && cerca(p2$p, 1 / 2801, 1e-12),
          sprintf("n %d, k %d, p %.6g", p2$n, p2$k, p2$p))
bloques <- integer(0)
p2b <- perm_adaptativa(1, function(B) { bloques <<- c(bloques, B); rep(0, B) }, max_mezclas = 2800)
comprobar("bloques de 1000 + 1000 + 800", isTRUE(all.equal(bloques, c(1000, 1000, 800))), paste(bloques, collapse = " + "))
p3 <- perm_adaptativa(1, function(B) c(2, rep(0, B - 1)), max_mezclas = 20000)
comprobar("1 de cada 1000: corta en 10 000 con k = 10, p = 11/10001",
          p3$n == 10000 && p3$k == 10 && cerca(p3$p, 11 / 10001, 1e-12), sprintf("n %d, k %d", p3$n, p3$k))
p4 <- perm_adaptativa(0.1 + 0.2, function(B) rep(0.3, B), max_mezclas = 1000)
comprobar("igual al real salvo redondeo (0,1 + 0,2 contra 0,3): cuenta como tan extremo", p4$k == 1000)

cat("kw_estratificado\n")
k1 <- kw_estratificado(c(1:6, 11:16), rep(rep(c("A", "B"), each = 3), 2), rep(c("T", "N"), each = 6),
                       max_mezclas = 20000, semilla = semilla_prueba(1))
comprobar("H de cada estrato = 3,857 (igual a kruskal.test) y H total = 7,714",
          cerca(k1$detalle$H, rep(3.857142857, 2), 1e-8) && cerca(k1$H, 7.714285714, 1e-8) &&
            cerca(k1$detalle$H[1], unname(kruskal.test(11:16, rep(c("A", "B"), each = 3))$statistic), 1e-10),
          paste(round(k1$detalle$H, 6), collapse = ", "))
comprobar("eta2_H combinado = 0,714 y gl = 2", cerca(k1$eta2_H, 0.7142857143, 1e-8) && k1$gl == 2)
comprobar("p por permutación cerca del exacto 0,01 (entre 0,003 y 0,025)", k1$p > 0.003 && k1$p < 0.025,
          sprintf("p %.4f con %d mezclas", k1$p, k1$n_mezclas))
k1b <- kw_estratificado(c(1:6, 11:16), rep(rep(c("A", "B"), each = 3), 2), rep(c("T", "N"), each = 6),
                        max_mezclas = 20000, semilla = semilla_prueba(1))
comprobar("misma semilla -> mismo p y mismas mezclas", identical(k1$p, k1b$p) && identical(k1$n_mezclas, k1b$n_mezclas))
vals <- c(21:28, 1:8); grp <- c(strsplit("AABAABAA", "")[[1]], strsplit("BBABBABB", "")[[1]]); est <- rep(c("T", "N"), each = 8)
k2 <- kw_estratificado(vals, grp, est, max_mezclas = 2000, semilla = semilla_prueba(2))
comprobar("solo composición: H = 0 y p = 1 (corta en 1000)", cerca(k2$H, 0, 1e-10) && cerca(k2$p, 1, 1e-12) && k2$n_mezclas == 1000,
          sprintf("H %.4g, p %.4g, n %d", k2$H, k2$p, k2$n_mezclas))
comprobar("la misma familia con todos juntos: eta2_H = 0,130", cerca(eta2_h(vals, grp)$eta2_H, 0.1302521, 1e-6))
xT <- c(3.1, 4.2, 2.2, 5.5, 6.1, 7.3, 1.0)
k3 <- kw_estratificado(c(xT, 10, 11, 12, NA), c(strsplit("AABBBBA", "")[[1]], "C", "C", "C", "C"),
                       c(rep("T", 7), rep("N", 4)), max_mezclas = 1000, semilla = semilla_prueba(3))
comprobar("estrato con un solo grupo no aporta: H = 2, gl = 1, eta2_H = 0,2; NA descartado",
          cerca(k3$H, 2, 1e-8) && k3$gl == 1 && cerca(k3$eta2_H, 0.2, 1e-8) && is.na(k3$detalle[estrato == "N"]$H) &&
            k3$detalle[estrato == "N"]$N == 3)

cat("a_van_elteren\n")
xv <- c(3, 5, 5, 7, 8, 9, 9, 10, 1, 2, 2, 4, 6)
gv <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
ev <- c(rep("T", 8), rep("N", 5))
v1 <- a_van_elteren(xv, gv, ev)
comprobar("2 estratos con empates: A 0,29, z -1,2331, p 0,2175",
          cerca(v1$A, 0.29, 1e-8) && cerca(v1$z, -1.2331017185, 1e-8) && cerca(v1$p, 0.2175378164, 1e-8),
          sprintf("A %.6f, z %.6f, p %.6f", v1$A, v1$z, v1$p))
comprobar("A - 0,5 y z tienen el mismo signo", sign(v1$A - 0.5) == sign(v1$z))
v2 <- a_van_elteren(xv[1:8], gv[1:8], ev[1:8])
comprobar("un estrato: A = prob_A y p = Mann-Whitney sin corrección de continuidad",
          cerca(v2$A, prob_A(xv[1:8][gv[1:8]], xv[1:8][!gv[1:8]])$A, 1e-10) &&
            cerca(v2$p, wilcox.test(xv[1:8][gv[1:8]], xv[1:8][!gv[1:8]], exact = FALSE, correct = FALSE)$p.value, 1e-10) &&
            cerca(v2$A, 0.40625, 1e-10))
v3 <- a_van_elteren(xv, c(gv[1:8], rep(FALSE, 5)), ev)
comprobar("estrato sin archivos del grupo: no entra (1 estrato usado, A = el del otro)",
          v3$estratos_usados == 1 && cerca(v3$A, v2$A, 1e-10))
if (requireNamespace("coin", quietly = TRUE)) {
  bf <- factor(ev)
  it <- coin::independence_test(xv ~ factor(gv) | bf, teststat = "scalar",
          ytrafo = function(data) coin::trafo(data, numeric_trafo = function(y) rank(y) / (length(y) + 1), block = bf))
  zc <- as.numeric(coin::statistic(it, type = "standardized"))
  comprobar("contra coin (van Elteren con rangos / (N + 1) dentro de cada estrato): mismo |z|",
            cerca(abs(zc), abs(v1$z), 1e-6), sprintf("coin %.6f, propia %.6f", zc, v1$z))
} else cat("  (coin no está instalado: se saltea la comparación de van Elteren)\n")

cat("spearman_estratificado\n")
xs <- c(10:15, 1:4); ys <- c(20, 22, 21, 24, 23, 25, 4, 3, 2, 1); es <- c(rep("T", 6), rep("N", 4))
s1 <- spearman_estratificado(xs, ys, es)
comprobar("rho 0,1478 y p 0,6836", cerca(s1$rho, 0.1478260870, 1e-8) && cerca(s1$p, 0.6836047151, 1e-6) &&
            cerca(s1$rho2, s1$rho^2, 1e-12), sprintf("rho %.6f, p %.6f", s1$rho, s1$p))
x2 <- c(10:13, 1:4); y2 <- c(31, 33, 30, 32, 2, 4, 1, 3); e2 <- rep(c("T", "N"), each = 4)
comprobar("solo composición: estratificado 0, con todos 0,762",
          abs(spearman_estratificado(x2, y2, e2)$rho) < 1e-12 && cerca(spearman(x2, y2)$rho, 0.7619047619, 1e-8))
comprobar("un estrato = spearman()", cerca(spearman_estratificado(xs[1:6], ys[1:6], rep("T", 6))$rho, spearman(xs[1:6], ys[1:6])$rho, 1e-12))

cat("cmh_exacta y breslow_day\n")
d1 <- expandir_2x2(list(T = c(4, 6, 10, 40), N = c(3, 2, 5, 20)))
c1 <- cmh_exacta(d1$evento, d1$en_grupo, d1$estrato)
comprobar("CMH exacta de una cola: p 0,03646 (2 estratos)", cerca(c1$p, 0.036457274459, 1e-8) && c1$estratos_usados == 2,
          sprintf("p %.10f", c1$p))
d2 <- expandir_2x2(list(T = c(4, 6, 10, 40), N = c(0, 0, 5, 20)))
c2 <- cmh_exacta(d2$evento, d2$en_grupo, d2$estrato)
comprobar("grupo ausente en un estrato: queda 1, Fisher de una cola 0,1680",
          c2$estratos_usados == 1 && cerca(c2$p, 0.16799445857, 1e-8))
d3 <- expandir_2x2(list(T = c(4, 6, 10, 40), N = c(0, 2, 0, 20)))
c3 <- cmh_exacta(d3$evento, d3$en_grupo, d3$estrato)
comprobar("estrato sin eventos: fuera, mismo resultado", c3$estratos_usados == 1 && cerca(c3$p, c2$p, 1e-12))
d4 <- expandir_2x2(list(T = c(8, 2, 10, 30), N = c(1, 9, 6, 14)))
b1 <- breslow_day(d4$evento, d4$en_grupo, d4$estrato)
comprobar("Breslow-Day: X2 8,4485, gl 1, p 0,003653",
          cerca(b1$estadistico, 8.448490892, 1e-7) && b1$gl == 1 && cerca(b1$p, 0.003653464742, 1e-7),
          sprintf("X2 %.6f, p %.6f", b1$estadistico, b1$p))
comprobar("Breslow-Day con un solo estrato evaluable: NA con motivo",
          is.na(breslow_day(d2$evento, d2$en_grupo, d2$estrato)$p) && nzchar(breslow_day(d2$evento, d2$en_grupo, d2$estrato)$motivo))
if (requireNamespace("DescTools", quietly = TRUE)) {
  arr <- array(c(8, 10, 2, 30, 1, 6, 9, 14), dim = c(2, 2, 2))
  bd <- DescTools::BreslowDayTest(arr)
  comprobar("contra DescTools::BreslowDayTest", cerca(unname(bd$statistic), b1$estadistico, 1e-6) && cerca(bd$p.value, b1$p, 1e-6),
            sprintf("DescTools %.6f", unname(bd$statistic)))
} else cat("  (DescTools no está instalado: se saltea la comparación de Breslow-Day)\n")

cat("v_cramer_perm\n")
xx <- strsplit("aaaaabbbbbccccc", "")[[1]]; yy <- strsplit("sssnnssnnnnnnns", "")[[1]]
vc <- v_cramer_perm(xx, yy, max_mezclas = 1000, semilla = semilla_prueba(4))
comprobar("chi2 1,667 y V 0,333", cerca(vc$chi2, 1.666666667, 1e-8) && cerca(vc$V, 1 / 3, 1e-8))
if (requireNamespace("DescTools", quietly = TRUE)) {
  comprobar("V igual a DescTools::CramerV", cerca(DescTools::CramerV(table(xx, yy)), vc$V, 1e-8))
} else cat("  (DescTools no está instalado: se saltea la comparación de V)\n")
xp <- rep(c("u", "v"), each = 15)
vp <- v_cramer_perm(xp, xp, max_mezclas = 2000, semilla = semilla_prueba(5))
comprobar("asociación perfecta (30 archivos): V = 1, k = 0, p = 1/2001, 0 < V nulo < 0,5",
          cerca(vp$V, 1, 1e-10) && vp$k == 0 && vp$n_mezclas == 2000 && cerca(vp$p, 1 / 2001, 1e-12) &&
            vp$V_nulo > 0 && vp$V_nulo < 0.5, sprintf("k %d, n %d, V nulo %.3f", vp$k, vp$n_mezclas, vp$V_nulo))
vp2 <- v_cramer_perm(xp, xp, max_mezclas = 2000, semilla = semilla_prueba(5))
comprobar("misma semilla -> mismo V nulo", identical(vp$V_nulo, vp2$V_nulo))

cat("wilcoxon_delta y categoria_eta2\n")
dl <- c(0.35, 0.5, -0.2, 0, 1.1, 0.7, -0.4, 0.9, 0.35, 0.2, NA)
w1 <- wilcoxon_delta(dl)
comprobar("p 0,06584; 10 pares: 7 > 0, 2 < 0, 1 = 0; proporción 0,7; mediana 0,35",
          cerca(w1$p, 0.0658399777, 1e-8) && w1$n_pares == 10 && w1$n_mayor == 7 && w1$n_menor == 2 &&
            w1$n_igual == 1 && cerca(w1$prop_mayor, 0.7) && cerca(w1$mediana, 0.35), sprintf("p %.8f", w1$p))
comprobar("todos los Delta = 0: p NA", is.na(wilcoxon_delta(c(0, 0, 0))$p))
comprobar("categoria_eta2: 0,005 / 0,01 / 0,059 / 0,06 / 0,14 / 0,5 / NA",
          identical(categoria_eta2(c(0.005, 0.01, 0.059, 0.06, 0.14, 0.5, NA)),
                    c("despreciable", "pequeño", "pequeño", "mediano", "grande", "grande", NA)))

cat("cobertura_voraz\n")
vz <- local({
  a <- c(0.001, 0.299, -0.274, -0.891, -0.455, -0.992, 0.06, 1.34, -0.492, -0.62, 0.49, 0.357, 0.105, -0.93, -0.029, 0.695, -1.344, -0.458, -1.901, -1.29, -1.842, -0.235, -1.267, 0.271, 0.157, -0.187, -2.517, -0.539, -0.049, 0.113, -1.53, -0.478, -0.979, -0.809, 1.061, -0.808, -0.033, 0.884, -0.584, -0.112)
  b <- c(1.002, 1.598, 0.452, -0.782, 0.09, -0.984, 1.12, 3.68, 0.016, -0.24, 1.98, 1.714, 1.21, -0.86, 0.942, 2.39, -1.688, 0.084, -2.802, -1.58, -2.684, 0.53, -1.534, 1.542, 1.314, 0.626, -4.034, -0.078, 0.902, 1.226, -2.06, 0.044, -0.958, -0.618, 3.122, -0.616, 0.934, 2.768, -0.168, 0.776)
  cc <- c("g1", "g2", "g1", "g3", "g1", "g1", "g3", "g3", "g1", "g2", "g2", "g2", "g1", "g2", "g1", "g3", "g1", "g3", "g2", "g1", "g3", "g3", "g3", "g3", "g1", "g2", "g3", "g2", "g2", "g2", "g3", "g2", "g3", "g1", "g1", "g2", "g2", "g1", "g1", "g3")
  d <- c(1.145, -1.324, -0.795, 0.647, -1.992, -0.463, -0.097, 1.257, 0.689, -0.327, -0.369, -0.25, 1.524, -0.428, -0.304, 0.353, -0.121, -0.197, -1.114, -0.012, -0.444, 1.166, 0.653, -0.024, 0.668, -0.34, 1.052, -0.005, 0.583, -1.291, 0.347, -1.688, -2.035, -0.304, -0.9, 0.164, 2.245, -0.832, -0.624, 0.205)
  f <- c(0.493, -0.176, NA, 0.702, 0.52, -1.034, -0.079, 0.035, -1.054, NA, -0.858, 0.972, 0.193, 0.089, -0.591, -0.119, -1.998, NA, 0.363, -2.129, 0.847, -1.746, 0.757, -0.845, 0.779, 0.131, -1.537, 1.249, 1.442, -0.066, NA, -0.16, -0.975, 1.099, -0.543, -0.051, -0.793, -0.626, -1.278, 1.257)
  e1 <- c(-0.045, 0.589, -0.27, -1.099, -0.553, -1.16, 0.062, 1.227, -0.582, -1.034, 0.248, 0.853, -0.096, -1.246, 0.072, 1.117, -1.78, -0.521, -2.091, -1.818, -1.622, -0.242, -1.246, 0.045, 0.293, -0.349, -2.56, -0.871, -0.414, 0.514, -1.682, -0.39, -0.989, -0.941, 0.909, -0.619, -0.124, 0.839, -0.577, 0.241)
  e2 <- c(0.34, 1.691, -0.282, -1.691, 0.475, 0.483, -1.07, -0.729, 0.391, 1.916, 1.961, 1.272, 0.757, 0.877, 0.431, -0.753, 0.437, -0.06, 2.242, -0.573, -1.844, -0.592, -1.508, -1.006, 0.42, 0.678, -2.055, 1.63, 1.522, 1.377, -0.981, 1.07, -1.757, -0.083, -0.486, 0.678, 1.753, -0.031, 0.203, -1.495)
  e3 <- c(-0.033, -0.975, -0.915, 0.858, -0.106, -0.749, 0.193, 1.655, -2.168, 0.97, -0.93, 0.961, -0.967, -0.279, 0.004, -0.185, -1.933, -1.364, 1.287, -2.146, -0.913, -2.3, -0.818, -3.446, 0.355, 1.198, -1.499, 0.311, 0.689, 0.838, -0.148, -0.122, -1.018, 1.13, 0.101, 0.391, -0.62, -1.46, -0.869, 0.71)
  list(a = a, b = b, cc = cc, d = d, f = f, ejes = cbind(e1, e2, e3))
})
cv <- cobertura_voraz(vz$ejes, c(20, 10, 5), vz[c("a", "b", "cc", "d", "f")])
comprobar("curva del voraz: a, cc, f, d con cobertura 19,145 / 28,074 / 29,906 / 29,917",
          identical(cv$curva$variable, c("a", "cc", "f", "d")) &&
            cerca(cv$curva$cobertura, c(19.1450662569, 28.0738185870, 29.9055059625, 29.9168729864), 1e-8),
          paste(cv$curva$variable, round(cv$curva$cobertura, 4), collapse = "; "))
comprobar("b (= a reescalada) nunca entra; referencia = 29,917; k = 2 (a y cc: 93,8 %)",
          !"b" %in% cv$curva$variable && cerca(cv$referencia, 29.9168729864, 1e-8) && cv$k == 2 &&
            identical(cv$elegidas, c("a", "cc")))
cv2 <- cobertura_voraz(vz$ejes, c(20, 10, 5), list(s = rep(c("T", "N"), each = 20), a = vz$a, cc = vz$cc),
                       estratos = rep(c("T", "N"), each = 20))
comprobar("con 2 estratos: la variable que solo separa estratos no entra (a 18,720; cc 27,403)",
          identical(cv2$curva$variable, c("a", "cc")) && cerca(cv2$curva$cobertura, c(18.7202976961, 27.4032777045), 1e-8),
          paste(cv2$curva$variable, round(cv2$curva$cobertura, 4), collapse = "; "))
comprobar("candidatas sin nombre: se detiene", se_detiene(cobertura_voraz(vz$ejes, c(20, 10, 5), list(vz$a, vz$cc))))

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

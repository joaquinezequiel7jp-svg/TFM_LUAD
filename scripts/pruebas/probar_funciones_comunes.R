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

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))
if (n_falla > 0) quit(status = 1)

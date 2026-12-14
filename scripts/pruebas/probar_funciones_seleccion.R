# =============================================================================
# probar_funciones_seleccion.R
# Prueba de scripts/funciones_seleccion.R (script 6) con conteos inventados y resultados conocidos.
# Datos: 30 pacientes con par (60 muestras), 1200 genes, conteos binomial negativa (size = 10),
#   efecto propio de cada paciente (multiplicativo). Genes conocidos:
#   g0001–g0020 suben 8 veces en el tumor; g0021–g0040 bajan 8 veces;
#   g0041 se expresa solo en el tumor (media 300) -> debe pasar el filtro de baja expresión;
#   g0042 tiene conteo 0 en todas las muestras -> debe salir por baja expresión;
#   g0043 sube 8 veces en el tumor de las mujeres y 64 veces en el de los varones -> pasa el filtro
#     (está en G) y tiene interacción con el sexo (diferencia de d entre sexos = 3 en log2);
#   el resto no cambia.
# Esperado:
#   filtro: g0041 queda y g0042 sale; centrado por paciente: tumor + normal de cada paciente suma 0.
#   calcular_m(3, 100, 2000) = 3 y calcular_m(4, 100, 2000) = 3 (G * P(Bin >= 3) = 0,25 y 0,96);
#   calcular_K: 5 -> 20 (piso), 350 -> 200 (techo), 50 -> 50, y nunca mayor que G (5 con G = 10 -> 10).
#   consenso de juguete (A, B, C, D; K = 2; m = 2): orden A, B, C, D; votos 3, 2, 1, 0; en consenso A y B.
#   DESeq2 pareado: al menos 36 de g0001–g0040 pasan y a lo sumo 5 genes nulos.
#   filtro_S (limma-voom, H1 del 08/12): lo mismo (>= 36 y <= 5); y aplicar_S usa exactamente filtro_S
#     (su tabla de/G es idéntica a la de filtro_S). Agregadas el 08/12, 20:50 (total 16).
#   Funciones de A1 (agregadas el 09/12, 20:05; total 20): auc_rangos = 1 con separación perfecta, 0 invertida, 0,5 con
#     todo empatado y 0,75 en un ejemplo a mano (tumores 2 y 4, normales 1 y 3); elegir_n_1ee elige 4 en una curva
#     inventada (máximo 0,95 en n = 6 con ee 0,02: el primer n con media >= 0,93 es 4); grupos_por_paciente reparte 23
#     pacientes en 5 grupos de 4 o 5 y la misma semilla da los mismos grupos; jaccard({A,B,C,D},{A,B,E,F}) = 2/6.
#   Funciones de --rotacion (agregadas el 10/12, 11:25; total 25): armonizar_clinica (correspondencia del 10/12 y se
#     detiene con 'Stage X'); panel_rotacion en un ejemplo a mano (b sale por signo opuesto; se completa con c y d);
#     panel_secundario (c marcado -> a, d, e); umbral_sensibilidad y metricas_clasificacion en un ejemplo a mano
#     (umbral 0,6; AUC 11/12; especificidad 2/3; Brier 0,7725/7); jaccard_azar(5, 5, 2000) = 0,0125 / 9,9875.
#   S completo: los primeros 20 de la lista están entre los genes con efecto (g0001–g0041, g0043); m = 3.
#   interacciones: g0043 marcado por sexo; a lo sumo 2 de g0001–g0040 marcados por sexo.
# Uso (desde TFM_LUAD): Rscript scripts/pruebas/probar_funciones_seleccion.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
FUN <- file.path("scripts", "funciones_seleccion.R")
if (!file.exists(FUN)) stop("Ejecutar desde la carpeta TFM_LUAD (no encuentro ", FUN, ")")
source(FUN, encoding = "UTF-8")
n_ok <- 0; n_falla <- 0
comprobar <- function(descripcion, condicion, detalle = NULL) {
  ok <- tryCatch(isTRUE(condicion), error = function(e) FALSE)
  detalle <- tryCatch(detalle, error = function(e) conditionMessage(e))
  cat(if (ok) "  OK    " else "  FALLA ", descripcion, "\n", sep = "")
  if (!ok && !is.null(detalle)) cat("        ", paste(detalle, collapse = " "), "\n", sep = "")
  if (ok) n_ok <<- n_ok + 1 else n_falla <<- n_falla + 1
}
debe_detenerse <- function(descripcion, expr) {
  r <- tryCatch({ force(expr); "sin error" }, error = function(e) "error")
  comprobar(descripcion, r == "error", "no se detuvo")
}

# ----------------------------------------------------------- datos inventados ----
set.seed(1)
NP <- 30; NG <- 1200
pac <- sprintf("P%02d", seq_len(NP))
paciente <- rep(pac, each = 2); condicion <- rep(c("tumor", "normal"), NP)
muestras <- paste0(paciente, ifelse(condicion == "tumor", "T", "N"))
genes <- sprintf("g%04d", seq_len(NG))
sexo <- ifelse(seq_len(NP) %% 2 == 0, "hombre", "mujer"); names(sexo) <- pac
base <- rlnorm(NG, meanlog = 4, sdlog = 1)
efecto_pac <- matrix(rlnorm(NG * NP, 0, 0.2), NG, NP, dimnames = list(genes, pac))
lfc <- rep(0, NG); lfc[1:20] <- 3; lfc[21:40] <- -3
mu <- matrix(0, NG, 2 * NP, dimnames = list(genes, muestras))
for (j in seq_along(muestras)) {
  p <- paciente[j]; tum <- condicion[j] == "tumor"
  f <- 2^(lfc * tum)
  if (tum) f[43] <- if (sexo[p] == "hombre") 64 else 8
  mu[, j] <- base * efecto_pac[, p] * f
}
mu[41, ] <- ifelse(condicion == "tumor", 300, 0)
mu[42, ] <- 0
conteos <- matrix(rnbinom(length(mu), mu = mu, size = 10), NG, dimnames = dimnames(mu))

# ------------------------------------------------------------------ pruebas ----
cat("Funciones de la selección (S)\n")
keep <- filtrar_baja_expresion(conteos)
comprobar("filtro de baja expresión: g0041 (solo en el tumor) queda y g0042 (todo cero) sale",
          keep["g0041"] && !keep["g0042"], c(keep["g0041"], keep["g0042"]))
cf <- conteos[keep, ]
v <- vst_cohorte(cf)
comprobar("VST: misma forma que los conteos filtrados", identical(dim(v), dim(cf)) && identical(colnames(v), colnames(cf)))
cc <- centrar_por_paciente(v, paciente)
sumas <- sapply(pac, function(p) max(abs(rowSums(cc[, paciente == p]))))
comprobar("centrado por paciente: tumor + normal de cada paciente suman 0", max(sumas) < 1e-8, max(sumas))
d <- diferencia_pareada(v, paciente, condicion)
comprobar("diferencia pareada: un valor por paciente e igual a tumor - normal",
          ncol(d) == NP && abs(d["g0001", "P01"] - (v["g0001", "P01T"] - v["g0001", "P01N"])) < 1e-12)

comprobar("calcular_m(3, 100, 2000) = 3 y calcular_m(4, 100, 2000) = 3",
          calcular_m(3, 100, 2000) == 3 && calcular_m(4, 100, 2000) == 3, c(calcular_m(3, 100, 2000), calcular_m(4, 100, 2000)))
comprobar("calcular_K: piso 20, techo 200, intermedio igual, nunca mayor que G",
          calcular_K(5, 500) == 20 && calcular_K(350, 500) == 200 && calcular_K(50, 500) == 50 && calcular_K(5, 10) == 10)

pz <- list(boruta = data.table(gene = c("A", "B", "C", "D"), puesto = 1:4),
           enet = data.table(gene = c("B", "A", "D", "C"), puesto = 1:4),
           wald = data.table(gene = c("C", "A", "B", "D"), puesto = 1:4))
cz <- consenso(pz, K = 2, m = 2)
comprobar("consenso de juguete: orden A, B, C, D; votos 3, 2, 1, 0; en consenso A y B",
          identical(cz$gene, c("A", "B", "C", "D")) && identical(as.integer(cz$votos), c(3L, 2L, 1L, 0L)) &&
            identical(cz[en_consenso == TRUE]$gene, c("A", "B")), capture.output(print(cz)))

de <- de_pareada(cf, paciente, condicion)
con_efecto <- sprintf("g%04d", c(1:41, 43))
comprobar("DESeq2 pareado: >= 36 de g0001–g0040 pasan y <= 5 nulos",
          sum(de[pasa == TRUE]$gene %in% sprintf("g%04d", 1:40)) >= 36 && sum(!(de[pasa == TRUE]$gene %in% con_efecto)) <= 5,
          c(sum(de[pasa == TRUE]$gene %in% sprintf("g%04d", 1:40)), sum(!(de[pasa == TRUE]$gene %in% con_efecto))))

dl <- filtro_S(cf, paciente, condicion)
comprobar("filtro_S (limma-voom): >= 36 de g0001–g0040 pasan y <= 5 nulos",
          FILTRO_S == "limma_voom" && sum(dl[pasa == TRUE]$gene %in% sprintf("g%04d", 1:40)) >= 36 &&
            sum(!(dl[pasa == TRUE]$gene %in% con_efecto)) <= 5,
          c(sum(dl[pasa == TRUE]$gene %in% sprintf("g%04d", 1:40)), sum(!(dl[pasa == TRUE]$gene %in% con_efecto))))

clin <- data.table(paciente = pac, cohorte = "X", sexo = sexo[pac], edad = round(runif(NP, 45, 80)),
                   tabaquismo = sample(c("nunca", "alguna vez"), NP, TRUE), estadio = sample(c("I", "II-IV"), NP, TRUE))
S <- aplicar_S(cf, v, paciente, condicion, clinica = clin)
comprobar("S completo: los primeros 20 de la lista son genes con efecto; m = 3",
          all(S$lista$gene[1:20] %in% con_efecto) && S$m == 3, c(S$G, S$K, S$m, head(S$lista$gene, 20)))
comprobar("S usa filtro_S: su tabla del filtro es idéntica a la de filtro_S y G = genes que pasan",
          isTRUE(all.equal(S$de, dl)) && S$G == sum(dl$pasa), c(S$G, sum(dl$pasa)))
comprobar("S: la lista ordena exactamente los G genes que pasan el filtro",
          setequal(S$lista$gene, S$de[pasa == TRUE]$gene) && nrow(S$lista) == S$G)
it <- S$interacciones
comprobar("interacciones: g0043 (en G) marcado por sexo; a lo sumo 2 de g0001–g0040 marcados por sexo",
          isTRUE(it[gene == "g0043" & variable == "sexo"]$marcado) &&
            sum(it[variable == "sexo" & gene %in% sprintf("g%04d", 1:40)]$marcado) <= 2,
          capture.output(print(it[gene == "g0043"])))

comprobar("auc_rangos: 1 separados, 0 invertidos, 0,5 empatados, 0,75 en el ejemplo a mano",
          auc_rangos(c(1, 2, 3, 4), c("normal", "normal", "tumor", "tumor")) == 1 &&
            auc_rangos(c(4, 3, 2, 1), c("normal", "normal", "tumor", "tumor")) == 0 &&
            auc_rangos(rep(1, 4), c("normal", "normal", "tumor", "tumor")) == 0.5 &&
            auc_rangos(c(1, 2, 3, 4), c("normal", "tumor", "normal", "tumor")) == 0.75)
cu <- data.table(n = 3:8, media = c(0.90, 0.935, 0.94, 0.95, 0.95, 0.949), ee = c(0.03, 0.03, 0.02, 0.02, 0.01, 0.01))
comprobar("elegir_n_1ee: n = 4 en la curva inventada", elegir_n_1ee(cu) == 4, elegir_n_1ee(cu))
gp <- grupos_por_paciente(sprintf("P%02d", 1:23), 5, 7)
comprobar("grupos_por_paciente: 23 pacientes en 5 grupos de 4 o 5; misma semilla, mismos grupos",
          length(gp) == 23 && all(table(gp) %in% c(4, 5)) && identical(gp, grupos_por_paciente(sprintf("P%02d", 23:1), 5, 7)), table(gp))
comprobar("jaccard({A,B,C,D},{A,B,E,F}) = 2/6", isTRUE(all.equal(jaccard(c("A", "B", "C", "D"), c("A", "B", "E", "F")), 2 / 6)))

ac <- armonizar_clinica(data.table(paciente = 1:5, sexo = c("male", "female", "", "male", "female"), edad = c("60", "70.5", NA, "50", "40"),
                                   tabaquismo = c("Lifelong Non-Smoker", "smoker", "Not Reported", "Current Reformed Smoker for > 15 yrs", NA),
                                   estadio = c("Stage IA3", "3A", "Not Reported", "Stage IIIB", "1B")))
comprobar("armonizar_clinica: nunca/alguna vez/NA, I/II-IV/NA, edad numérica, sexo vacío -> NA",
          identical(ac$tabaquismo, c("nunca", "alguna vez", NA, "alguna vez", NA)) && identical(ac$estadio, c("I", "II-IV", NA, "II-IV", "I")) &&
            isTRUE(all.equal(ac$edad, c(60, 70.5, NA, 50, 40))) && is.na(ac$sexo[3]), capture.output(print(ac)))
comprobar("armonizar_clinica: estadio '3B' (Seo, 13/12) -> II-IV",
          identical(armonizar_clinica(data.table(paciente = 1, sexo = "male", edad = "60", tabaquismo = "smoker", estadio = "3B"))$estadio, "II-IV"))
debe_detenerse("armonizar_clinica: estadio 'Stage X' sin correspondencia",
               armonizar_clinica(data.table(paciente = 1, sexo = "male", edad = "60", tabaquismo = "smoker", estadio = "Stage X")))
l1 <- data.table(gene = c("a", "b", "c", "d", "e", "f"), orden = 1:6); l2 <- data.table(gene = c("b", "a", "c", "g", "d", "e"), orden = 1:6)
lf1 <- c(a = 2, b = 2, c = 2, d = 2, e = 2, f = 2); lf2 <- c(a = 2, b = -2, c = 2, g = 2, d = 2, e = 2)
pr <- panel_rotacion(l1, l2, c("a", "b", "c"), c("b", "a", "d"), lf1, lf2)
comprobar("panel_rotacion: b sale por signo opuesto; panel a (intersección) + c, d (completado); ranking a, c, d, e",
          identical(pr$panel$gene, c("a", "c", "d")) && identical(pr$panel$origen, c("intersección", "completado", "completado")) &&
            identical(pr$signo_opuesto, "b") && identical(pr$ranking, c("a", "c", "d", "e")), capture.output(print(pr)))
comprobar("panel_secundario: c marcado -> a, d, e", identical(panel_secundario(c("a", "c", "d"), c("a", "c", "d", "e"), "c"), c("a", "d", "e")))
pp <- c(0.9, 0.8, 0.7, 0.6, 0.1, 0.2, 0.65); cc <- c(rep("tumor", 4), rep("normal", 3))
u <- umbral_sensibilidad(pp, cc); mm <- metricas_clasificacion(pp, cc, u)
comprobar("umbral 0,6; AUC 11/12; sensibilidad 1; especificidad 2/3; Brier 0,7725/7; jaccard_azar(5, 5, 2000) = 0,0125/9,9875",
          u == 0.6 && isTRUE(all.equal(unname(mm[c("auc", "sensibilidad", "especificidad", "brier")]), c(11 / 12, 1, 2 / 3, 0.7725 / 7))) &&
            isTRUE(all.equal(jaccard_azar(5, 5, 2000), 0.0125 / 9.9875)), c(u, mm))

debe_detenerse("pares: un paciente sin normal", validar_pares(c("P1", "P1", "P2"), c("tumor", "normal", "tumor")))
debe_detenerse("consenso: m mayor que la cantidad de métodos", consenso(pz, K = 2, m = 4))
debe_detenerse("calcular_m: K mayor que G", calcular_m(3, 50, 10))

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

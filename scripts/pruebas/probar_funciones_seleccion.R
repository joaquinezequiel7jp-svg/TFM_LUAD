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

debe_detenerse("pares: un paciente sin normal", validar_pares(c("P1", "P1", "P2"), c("tumor", "normal", "tumor")))
debe_detenerse("consenso: m mayor que la cantidad de métodos", consenso(pz, K = 2, m = 4))
debe_detenerse("calcular_m: K mayor que G", calcular_m(3, 50, 10))

cat(sprintf("\nResumen: %d OK, %d FALLA\n", n_ok, n_falla))

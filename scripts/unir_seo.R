# =============================================================================
# unir_seo.R  (unión de Seo, D9; detalles decididos por el usuario el 2026-12-07, 19:19)
# Junta las corridas de Seo verificadas en la producción de Galaxy en los mismos archivos que
# arma scripts/descargar_gdc.R para TCGA y CPTAC, para que Seo entre a los scripts 1, 2, 3 y a la
# parte del conjunto de análisis del script 5 (alcance decidido el 2026-12-07, 19:22: Seo no pasa
# por el script 4). Registro: documentacion/diseno_analisis.md §3, "Script de unión de Seo (D9)".
#
# Qué corridas entran (detalle 4): solo las que figuran "ok" en algún verificacion.tsv de la
#   producción (resultados/produccion_seo/reusadas/ y tandas/<tanda>/). Las corridas del diseño que
#   todavía no están verificadas se listan (no detienen). Las carpetas de muestras/ sin verificar
#   (p. ej., una tanda en curso) se listan y NO entran.
# Identificador (columna de la matriz y file_id): el "run" del diseño (diseno_corridas_Seo.tsv),
#   el mismo que usa el inventario (script 1). Si se descargó otra corrida (la resubida de un
#   tumor del lote 2011, declarada en la nota del plan), su nombre queda en "corrida_descargada".
# Lote (detalle 1): "2011" si archivo_original NO empieza con "LC_" (hoy: ERR062334–338, nombres
#   S5x_sequence_R1.txt.gz), "2012" si empieza; se asigna con el archivo original del diseño,
#   aunque se procese la resubida.
#
# Salidas (en --salida, detalle 2: datos_seo/unidos/, fuera del repositorio; mismos nombres que
# esperan los scripts 2 y 3):
#   conteos_Seo.rds                list(conteos = matriz genes x corridas, columna "sin hebra" de
#                                  STAR GeneCounts; diseno; genes), como conteos_<p>.rds del GDC
#   resumen_star_Seo.tsv           formato del GDC: file_id, paciente, condicion, N_unmapped,
#                                  N_multimapping, N_noFeature, N_ambiguous (columna sin hebra),
#                                  suma_unstranded, suma_stranded_first, suma_stranded_second
#   diseno_Seo.tsv                 una fila por corrida: file_id, run (= file_id, para --seo del
#                                  script 1), corrida_descargada, paciente, condicion, serie,
#                                  pareado, lote, tanda, servidor, servidor_par, intento, relanzada,
#                                  reusada, sexo, edad, tabaquismo, estadio, fastq_en_ENA,
#                                  archivo_original
#   conteos_featurecounts_Seo.rds  list(conteos = matriz de featureCounts), para la sensibilidad
#   unir_seo.txt (informe), sessionInfo_unir_seo.txt y tablas/:
#     U1_corridas_incluidas.tsv    una fila por corrida que entra, con los controles
#     U2_corridas_faltantes.tsv    corridas del diseño sin verificar (tanda y estado del plan)
#     U3_carpetas_sin_verificar.tsv carpetas de muestras/ que no entran
#     U4_resumen.tsv               corridas y pares por serie, lote y condición
#
# Controles (se detiene si falla alguno):
#   - el plan tiene exactamente las corridas del diseño; cada corrida verificada corresponde a una
#     sola corrida del plan (por "run", "corrida_a_descargar" o la resubida de la nota);
#   - ninguna corrida figura "ok" dos veces;
#   - cada corrida verificada tiene su carpeta con star_genecounts.tab, star_log.txt,
#     fc_conteos.tsv y origen.tsv;
#   - sha256 de los archivos usados igual al de origen.tsv (si está el paquete digest; si no,
#     queda "no comprobado" en U1);
#   - los genes de STAR y de featureCounts son los de genes_gencode_v36.tsv (mismo conjunto; la
#     matriz queda en el orden de ese archivo);
#   - conteos enteros, sin faltantes ni negativos;
#   - en STAR, cada una de las tres columnas suma (4 filas N_* + genes) el "Number of input reads"
#     de star_log.txt (comprobado por comando el 07/12 en ERR164590: 25 639 079).
#
# Uso (desde la carpeta TFM_LUAD; una sola línea):
#   Rscript scripts/unir_seo.R --muestras ../datos_seo/muestras --produccion resultados/produccion_seo
#           --diseno datos/diseno/diseno_corridas_Seo.tsv --genes ../datos_gdc/genes_gencode_v36.tsv
#           --salida ../datos_seo/unidos
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
#   Después: script 1 con --seo ../datos_seo/unidos/diseno_Seo.tsv; scripts 2 y 3 con
#   --datos ../datos_gdc ../datos_seo/unidos --proyectos TCGA-LUAD CPTAC-3 Seo.
# Prueba: scripts/pruebas/probar_unir_seo.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

# ------------------------------------------------------------ argumentos ----
args <- commandArgs(trailingOnly = TRUE)
leer_opcion <- function(nombre) {
  i <- which(args == paste0("--", nombre))
  if (!length(i)) return(NULL)
  if (i == length(args) || startsWith(args[i + 1], "--")) stop("Falta el valor de --", nombre, call. = FALSE)
  args[i + 1]
}
opc <- list(muestras = leer_opcion("muestras"), produccion = leer_opcion("produccion"),
            diseno = leer_opcion("diseno"), genes = leer_opcion("genes"), salida = leer_opcion("salida"))
for (o in names(opc)) if (is.null(opc[[o]])) stop("Falta la opción --", o, call. = FALSE)

leer <- function(ruta, columnas) {
  if (!file.exists(ruta)) stop("No existe el archivo: ", ruta, call. = FALSE)
  t <- fread(ruta, sep = "\t", na.strings = c("", "NA"), colClasses = "character")
  faltan <- setdiff(columnas, names(t))
  if (length(faltan)) stop("Faltan columnas en ", ruta, ": ", paste(faltan, collapse = ", "), call. = FALSE)
  t
}
parar <- function(...) stop(..., call. = FALSE)

# ----------------------------------------------------- diseño, plan, genes ----
dis <- leer(opc$diseno, c("run", "paciente", "condicion", "serie", "pareado", "age_at_diagnosis", "gender",
                          "smoking_status", "Stage", "fastq_en_ENA", "archivo_original"))
if (anyDuplicated(dis$run)) parar("Corridas repetidas en el diseño: ", dis$run[duplicated(dis$run)][1])
plan <- leer(file.path(opc$produccion, "plan_produccion.tsv"),
             c("run", "corrida_a_descargar", "tanda", "servidor", "origen", "estado", "nota"))
if (!setequal(plan$run, dis$run))
  parar("El plan y el diseño no tienen las mismas corridas (p. ej., ",
        c(setdiff(plan$run, dis$run), setdiff(dis$run, plan$run))[1], ")")
plan[, resubida := fifelse(grepl("resubida declarada: *ERR[0-9]+", nota),
                           sub(".*resubida declarada: *(ERR[0-9]+).*", "\\1", nota), NA_character_)]
genes <- leer(opc$genes, c("gene_id", "gene_name", "gene_type"))
if (anyDuplicated(genes$gene_id)) parar("Genes repetidos en ", opc$genes)

# Nombre de corrida (descargada) -> run del diseño
alias <- unique(rbind(plan[, .(nombre = run, run)], plan[, .(nombre = corrida_a_descargar, run)],
                      plan[!is.na(resubida), .(nombre = resubida, run)]))
if (anyDuplicated(alias$nombre)) parar("Un nombre de corrida corresponde a dos corridas del plan: ",
                                       alias$nombre[duplicated(alias$nombre)][1])

# ------------------------------------------------------------- verificadas ----
arch_ver <- list.files(opc$produccion, pattern = "^verificacion\\.tsv$", recursive = TRUE, full.names = TRUE)
if (!length(arch_ver)) parar("No hay ningún verificacion.tsv en ", opc$produccion)
ver <- rbindlist(lapply(arch_ver, function(f) {
  t <- leer(f, c("corrida", "servidor", "invocacion", "resultado"))
  if (!"intento" %in% names(t)) t[, intento := "1"]   # reusadas: un solo intento
  t[, .(corrida, servidor, invocacion, intento = as.integer(intento), resultado,
        tanda_verificada = basename(dirname(f)))]
}))
ver <- ver[resultado == "ok"]
if (anyDuplicated(ver$corrida)) {
  d <- ver$corrida[duplicated(ver$corrida)][1]
  parar("La corrida ", d, " figura \"ok\" más de una vez (", paste(ver[corrida == d, tanda_verificada], collapse = ", "), ")")
}
sin_plan <- setdiff(ver$corrida, alias$nombre)
if (length(sin_plan)) parar("Corrida verificada que no está en el plan: ", sin_plan[1])
ver[, run := alias$run[match(corrida, alias$nombre)]]
if (anyDuplicated(ver$run)) parar("Dos corridas verificadas corresponden a la misma corrida del diseño: ",
                                  ver$run[duplicated(ver$run)][1])
ver <- ver[order(match(run, dis$run))]

# ------------------------------------------------------------ sha256 ----
tiene_digest <- requireNamespace("digest", quietly = TRUE)
sha_ok <- function(carpeta, archivos) {
  if (!tiene_digest) return("no comprobado (falta el paquete digest)")
  org <- leer(file.path(carpeta, "origen.tsv"), c("archivo", "sha256"))
  for (a in archivos) {
    esperado <- org$sha256[match(a, org$archivo)]
    if (is.na(esperado)) parar(carpeta, ": ", a, " no figura en origen.tsv")
    real <- digest::digest(file = file.path(carpeta, a), algo = "sha256")
    if (!identical(tolower(real), tolower(esperado))) parar(carpeta, ": el sha256 de ", a, " no coincide con origen.tsv")
  }
  "ok"
}

# ---------------------------------------------------------- lectura ----
leer_star <- function(ruta) {
  x <- fread(ruta, header = FALSE, sep = "\t", colClasses = c("character", "numeric", "numeric", "numeric"))
  if (ncol(x) != 4) parar(ruta, ": se esperaban 4 columnas (gen, sin hebra, primera, segunda)")
  setnames(x, c("gene_id", "unstranded", "stranded_first", "stranded_second"))
  n <- x[startsWith(gene_id, "N_")]
  if (!identical(n$gene_id, c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")))
    parar(ruta, ": las primeras filas no son N_unmapped, N_multimapping, N_noFeature, N_ambiguous")
  list(n = n, g = x[!startsWith(gene_id, "N_")])
}
leer_entrada_star <- function(ruta) {
  l <- grep("Number of input reads", readLines(ruta, warn = FALSE), value = TRUE)
  if (length(l) != 1) parar(ruta, ": no encuentro una línea \"Number of input reads\"")
  as.numeric(trimws(sub(".*\\|", "", l)))
}
controlar_conteos <- function(v, que) {
  if (anyNA(v)) parar(que, ": conteos faltantes")
  if (any(v < 0)) parar(que, ": conteos negativos")
  if (any(abs(v - round(v)) > 1e-8)) parar(que, ": conteos no enteros")
}

ng <- nrow(genes); nv <- nrow(ver)
X <- matrix(0L, ng, nv, dimnames = list(genes$gene_id, ver$run))
Mfc <- matrix(0L, ng, nv, dimnames = list(genes$gene_id, ver$run))
filas_res <- vector("list", nv); filas_u1 <- vector("list", nv)
for (k in seq_len(nv)) {
  e <- ver$corrida[k]; r <- ver$run[k]
  carpeta <- file.path(opc$muestras, e)
  usados <- c("star_genecounts.tab", "star_log.txt", "fc_conteos.tsv")
  falta <- c(usados, "origen.tsv")[!file.exists(file.path(carpeta, c(usados, "origen.tsv")))]
  if (length(falta)) parar("La corrida verificada ", e, " no tiene ", paste(falta, collapse = ", "), " en ", carpeta)
  sha <- sha_ok(carpeta, usados)
  s <- leer_star(file.path(carpeta, "star_genecounts.tab"))
  if (!setequal(s$g$gene_id, genes$gene_id) || anyDuplicated(s$g$gene_id))
    parar(e, ": los genes de star_genecounts.tab no son los de ", basename(opc$genes))
  g <- s$g[match(genes$gene_id, gene_id)]
  for (cc in c("unstranded", "stranded_first", "stranded_second")) controlar_conteos(c(s$n[[cc]], g[[cc]]), paste(e, "STAR", cc))
  entrada <- leer_entrada_star(file.path(carpeta, "star_log.txt"))
  sumas <- vapply(c("unstranded", "stranded_first", "stranded_second"), function(cc) sum(s$n[[cc]]) + sum(g[[cc]]), numeric(1))
  if (any(sumas != entrada))
    parar(e, ": la suma de STAR GeneCounts (", paste(format(sumas, scientific = FALSE), collapse = " / "),
          ") no es el Number of input reads de star_log.txt (", format(entrada, scientific = FALSE), ")")
  X[, k] <- as.integer(g$unstranded)
  fc <- fread(file.path(carpeta, "fc_conteos.tsv"), sep = "\t")
  if (ncol(fc) != 2 || names(fc)[1] != "Geneid" || names(fc)[2] != e)
    parar(e, ": fc_conteos.tsv debe tener dos columnas, Geneid y ", e)
  if (!setequal(fc$Geneid, genes$gene_id) || anyDuplicated(fc$Geneid))
    parar(e, ": los genes de fc_conteos.tsv no son los de ", basename(opc$genes))
  vf <- fc[[2]][match(genes$gene_id, fc$Geneid)]
  controlar_conteos(vf, paste(e, "featureCounts"))
  Mfc[, k] <- as.integer(vf)
  dk <- dis[run == r]
  n <- setNames(s$n$unstranded, s$n$gene_id)
  filas_res[[k]] <- data.table(file_id = r, paciente = dk$paciente, condicion = dk$condicion,
                               N_unmapped = n[["N_unmapped"]], N_multimapping = n[["N_multimapping"]],
                               N_noFeature = n[["N_noFeature"]], N_ambiguous = n[["N_ambiguous"]],
                               suma_unstranded = sum(g$unstranded), suma_stranded_first = sum(g$stranded_first),
                               suma_stranded_second = sum(g$stranded_second))
  filas_u1[[k]] <- data.table(run = r, corrida_descargada = e, tanda = ver$tanda_verificada[k],
                              servidor = ver$servidor[k], intento = ver$intento[k],
                              lecturas_entrada_star = entrada, suma_columnas_star_igual_entrada = TRUE,
                              asignadas_featurecounts = sum(vf), sha256 = sha)
}
res <- rbindlist(filas_res); u1 <- rbindlist(filas_u1)

# ------------------------------------------------------------- diseño ----
d <- merge(dis, plan[, .(run, origen)], by = "run", sort = FALSE)[match(ver$run, run)]
d <- d[, .(file_id = run, run, corrida_descargada = ver$corrida, paciente, condicion, serie, pareado,
           lote = fifelse(startsWith(archivo_original, "LC_"), "2012", "2011"),
           tanda = ver$tanda_verificada, servidor = ver$servidor, intento = ver$intento,
           relanzada = ver$intento > 1, reusada = origen == "reusada",
           sexo = gender, edad = suppressWarnings(as.numeric(age_at_diagnosis)), tabaquismo = smoking_status,
           estadio = Stage, fastq_en_ENA, archivo_original)]
# Servidor del par con lo que realmente corrió: "mixto" si el tumor y el normal se procesaron en servidores distintos
srv <- d[, .(servidor_par = if (uniqueN(servidor) > 1) "mixto" else servidor[1]), by = paciente]
d[, servidor_par := srv$servidor_par[match(paciente, srv$paciente)]]
setcolorder(d, c(setdiff(names(d), c("sexo", "edad", "tabaquismo", "estadio", "fastq_en_ENA", "archivo_original")),
                 c("sexo", "edad", "tabaquismo", "estadio", "fastq_en_ENA", "archivo_original")))

# ------------------------------------------------- faltantes y carpetas ----
u2 <- merge(dis[!run %in% ver$run, .(run, paciente, condicion, serie)],
            plan[, .(run, tanda_plan = tanda, estado_plan = estado)], by = "run", sort = FALSE)
carpetas <- list.dirs(opc$muestras, recursive = FALSE, full.names = FALSE)
u3 <- data.table(carpeta = setdiff(carpetas, ver$corrida))
u3[, run := alias$run[match(carpeta, alias$nombre)]]
u3[, motivo := fifelse(is.na(run), "no está en el plan", "no figura \"ok\" en ningún verificacion.tsv")]

# ------------------------------------------------------------- resumen ----
con_par <- d[, .(par = all(c("tumor", "normal") %in% condicion)), by = paciente]
d[, en_par_completo := con_par$par[match(paciente, con_par$paciente)]]
u4 <- d[, .(corridas = .N, tumores = sum(condicion == "tumor"), normales = sum(condicion == "normal"),
            corridas_en_par_completo = sum(en_par_completo)), by = .(serie, lote)][order(serie, lote)]
u4 <- rbind(u4, d[, .(serie = "total", lote = "total", corridas = .N, tumores = sum(condicion == "tumor"),
                      normales = sum(condicion == "normal"), corridas_en_par_completo = sum(en_par_completo))])
d[, en_par_completo := NULL]

# ------------------------------------------------------------- salidas ----
dir.create(file.path(opc$salida, "tablas"), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(conteos = X, diseno = d, genes = genes), file.path(opc$salida, "conteos_Seo.rds"))
saveRDS(list(conteos = Mfc, diseno = d, genes = genes), file.path(opc$salida, "conteos_featurecounts_Seo.rds"))
fwrite(res, file.path(opc$salida, "resumen_star_Seo.tsv"), sep = "\t")
fwrite(d, file.path(opc$salida, "diseno_Seo.tsv"), sep = "\t")
tab <- function(t, nombre) { fwrite(t, file.path(opc$salida, "tablas", nombre), sep = "\t"); file.path("tablas", nombre) }
r1 <- tab(u1, "U1_corridas_incluidas.tsv"); r2 <- tab(u2, "U2_corridas_faltantes.tsv")
r3 <- tab(u3, "U3_carpetas_sin_verificar.tsv"); r4 <- tab(u4, "U4_resumen.tsv")
txt <- function(t) { if (!nrow(t)) return("(sin filas)"); o <- options(width = 10000); on.exit(options(o))
  capture.output(print(as.data.frame(t), row.names = FALSE, right = FALSE)) }
pares_completos <- sum(con_par$par)
inf <- c("Unión de Seo (scripts/unir_seo.R; D9)", paste("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
         sprintf("Corridas del diseño: %d. Verificadas que entran: %d. Faltan: %d. Pares completos: %d.",
                 nrow(dis), nv, nrow(u2), pares_completos),
         sprintf("Genes: %d (los de %s, en ese orden).", ng, basename(opc$genes)),
         sprintf("sha256: %s.", if (tiene_digest) "comprobado en todas las corridas" else "NO comprobado (falta el paquete digest)"),
         "Controles: suma de cada columna de STAR = Number of input reads en todas las corridas que entran.", "",
         paste0("Resumen por serie y lote (", r4, "):"), txt(u4), "",
         paste0("Corridas del diseño sin verificar (", r2, "):"), txt(u2), "",
         paste0("Carpetas de muestras/ que no entran (", r3, "):"), txt(u3), "",
         paste0("Corridas que entran, con sus controles: ", r1))
writeLines(inf, file.path(opc$salida, "unir_seo.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_unir_seo.txt"))
cat(inf, sep = "\n")

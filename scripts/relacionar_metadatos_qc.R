# =============================================================================
# relacionar_metadatos_qc.R
# Segundo informe sobre los metadatos del GDC: ¿qué campos EXPLICAN las
# diferencias técnicas entre archivos? (documentacion/diseno_analisis.md, §14.4)
#
# No se eligen campos por nombre ni se descarta ninguno: se toman TODOS los
# campos que bajó scripts/explorar_metadatos_gdc.R y, para cada uno, se mide
# cuánto separa las métricas técnicas de la capa 1b (scripts/control_calidad_gdc.R):
# % asignadas, % sin gen, % sin mapear, % multimapeo, % ambiguas, hebra,
# genes detectados y lecturas totales.
#
# Procedimiento, por cohorte y por campo:
#   1. Cada valor del campo es un grupo; "sin dato" (vacío) también es un grupo,
#      porque que un campo falte en algunos archivos puede ser una señal.
#   2. Los grupos con menos de MIN_N archivos se juntan en "(otros)"; si "(otros)"
#      queda con menos de MIN_N, esos archivos no entran en la comparación.
#      Hace falta que queden al menos 2 grupos (si no, el campo no se evalúa:
#      constante, o con un valor distinto por archivo, como un identificador).
#   3. Campos que parten a los archivos EXACTAMENTE igual (p. ej. el código, el
#      nombre y el id del hospital) forman una FAMILIA y se evalúan una vez;
#      el informe lista todos sus nombres.
#   4. Para cada familia y métrica:
#      - Kruskal-Wallis y eta2_H = (H - K + 1)/(N - K) (Tomczak & Tomczak 2014):
#        fracción de la variación de los rangos que explica el campo, descontado
#        el azar. Responde "¿este campo estructura a toda la cohorte?"; subestima
#        grupos chicos (techo de ~0,06 para 11 de 552 archivos).
#      - A de cada grupo contra el resto = U/(n1 n2) = P(grupo > resto) (Mann-
#        Whitney), y se guarda el grupo más alejado de 0,5. Responde "¿hay un
#        grupo, aunque sea chico, distinto del resto?"; no depende del tamaño.
#      - q de Benjamini-Hochberg para ambos p-valores.
#      (Fundamentos: documentacion/conceptos_explicados.md, §14.)
#   4b. Confusión con la condición: para el grupo extremo de cada familia y métrica,
#      tabla de 2x2 (en el grupo / en el resto x tumor / normal) y Fisher bilateral,
#      con q de BH. "confundido" = q < 0,05: el grupo técnico está cargado hacia una
#      condición, y el clasificador podría aprender el artefacto en vez de la biología.
#   5. Se ordenan las familias por |A - 0,5| de su mejor métrica (a igualdad,
#      por eta2_H) y se muestran las que tienen q_A < 0,05, con la mediana de
#      esa métrica en cada grupo.
#
# Uso (desde la carpeta TFM_LUAD):
#   Rscript scripts/relacionar_metadatos_qc.R --metadatos resultados/metadatos_gdc \
#           --qc resultados/control_calidad --salida resultados/relacion_metadatos_qc
#   (en la PC del autor: "C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe")
# Opciones: --proyectos TCGA-LUAD CPTAC-3 (por defecto, ambos)
#           --mostrar 25 (familias que se muestran en el informe)
# Entradas: <metadatos>/crudo_archivos_<p>.tsv, crudo_bam_<p>.tsv, campos_<p>.tsv
#           <qc>/capa1b_metricas_por_archivo.tsv
# Salidas (en --salida):
#   relacion_<p>.tsv      una fila por familia y métrica: eta2_H, p, q, grupo extremo, A, p_A, q_A
#   familias_<p>.tsv      a qué familia pertenece cada campo evaluado
#   relacion_metadatos_qc.txt  informe legible
# Prueba: scripts/pruebas/probar_relacionar_metadatos_qc.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

MIN_N <- 3   # mínimo de archivos por grupo (umbral elegido: con 1 o 2 no se puede comparar)
METRICAS <- c("pct_sin_gen", "pct_asignadas", "pct_sin_mapear", "pct_multimapeo", "pct_ambiguas",
              "frac_hebra2", "genes_detectados", "lecturas_totales_M", "pct_mito", "pct_ribosomal", "pct_gen_top")

leer_argumentos <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  opc <- list(metadatos = NULL, qc = NULL, salida = NULL, proyectos = c("TCGA-LUAD", "CPTAC-3"), mostrar = 25L)
  i <- 1
  while (i <= length(a)) {
    if (a[i] == "--metadatos") { opc$metadatos <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--qc") { opc$qc <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--salida") { opc$salida <- a[i + 1]; i <- i + 2 }
    else if (a[i] == "--mostrar") { opc$mostrar <- as.integer(a[i + 1]); i <- i + 2 }
    else if (a[i] == "--proyectos") {
      j <- i + 1; v <- character()
      while (j <= length(a) && !startsWith(a[j], "--")) { v <- c(v, a[j]); j <- j + 1 }
      opc$proyectos <- v; i <- j
    } else stop("Argumento desconocido: ", a[i], call. = FALSE)
  }
  for (k in c("metadatos", "qc", "salida")) if (is.null(opc[[k]])) stop("Falta --", k, call. = FALSE)
  opc
}

exigir_archivo <- function(ruta) if (!file.exists(ruta)) stop("No existe el archivo: ", ruta, call. = FALSE)

# Agrupa los valores de un campo: vacío = "(sin dato)"; grupos chicos -> "(otros)";
# devuelve NA para los archivos que quedan fuera (si "(otros)" es chico).
agrupar <- function(x) {
  x <- as.character(x); x[is.na(x) | trimws(x) == ""] <- "(sin dato)"
  n <- table(x); chicos <- names(n)[n < MIN_N]
  x[x %in% chicos] <- "(otros)"
  if (sum(x == "(otros)") < MIN_N) x[x == "(otros)"] <- NA
  x
}

# Firma de la partición: dos campos con la misma firma separan a los archivos igual
firma <- function(g) { u <- unique(g[!is.na(g)]); paste(ifelse(is.na(g), "_", match(g, u)), collapse = ",") }

relacionar <- function(tabla, M, campos_info) {
  cols <- setdiff(names(tabla), c("file_id", "bam_id"))
  met <- intersect(METRICAS, names(M))
  M <- M[match(tabla$file_id, M$file_id)]
  cond <- if ("condicion" %in% names(M)) M$condicion else rep(NA_character_, nrow(M))
  # 1-3. Agrupar cada campo y armar las familias
  info <- rbindlist(lapply(cols, function(cn) {
    g <- agrupar(tabla[[cn]])
    k <- uniqueN(g[!is.na(g)])
    data.table(campo = cn, evaluable = k >= 2, firma = if (k >= 2) firma(g) else NA_character_)
  }))
  ev <- info[evaluable == TRUE]
  if (!nrow(ev)) return(list(relacion = data.table(), familias = data.table()))
  ev[, familia := .GRP, by = firma]
  ev <- merge(ev, campos_info[, .(campo, etapa)], by = "campo", all.x = TRUE, sort = FALSE)
  ev[is.na(etapa), etapa := "sin_etapa"]
  fam <- ev[, .(n_campos = .N, representante = campo[which.min(nchar(campo))],
                campos = paste(campo, collapse = " ; "), etapas = paste(sort(unique(etapa)), collapse = ", ")), by = familia]
  # 4. Kruskal-Wallis por familia y métrica
  rel <- rbindlist(lapply(seq_len(nrow(fam)), function(i) {
    g <- agrupar(tabla[[fam$representante[i]]])
    rbindlist(lapply(met, function(mt) {
      y <- M[[mt]]; ok <- !is.na(g) & !is.na(y)
      gg <- g[ok]; yy <- y[ok]; k <- uniqueN(gg); n <- length(yy)
      if (k < 2 || n <= k) return(NULL)
      kw <- suppressWarnings(kruskal.test(yy, factor(gg)))
      med <- tapply(yy, gg, median); nn <- table(gg)
      ord <- order(-med)
      # A de cada grupo contra el resto: A = U / (n_grupo * n_resto) = P(grupo > resto),
      # con rangos promedio para los empates. Se elige el grupo que más se aparta de 0,5
      # (a igual distancia, el más chico).
      rk <- rank(yy)
      ga <- rbindlist(lapply(names(nn), function(gr) {
        en <- gg == gr; ng <- sum(en); nr <- n - ng
        A <- (sum(rk[en]) - ng * (ng + 1) / 2) / (ng * nr)
        data.table(grupo = gr, ng = ng, A = A)
      }))[order(-abs(A - 0.5), ng)][1]
      pA <- suppressWarnings(wilcox.test(yy[gg == ga$grupo], yy[gg != ga$grupo], exact = FALSE)$p.value)
      # ¿El grupo extremo está confundido con la condición? Tumor/normal dentro del grupo
      # contra el resto (se excluyen "otro" y los archivos sin grupo); Fisher bilateral.
      tn <- !is.na(g) & cond %in% c("tumor", "normal")
      en_g <- tn & g == ga$grupo; en_r <- tn & g != ga$grupo
      tabla_c <- matrix(c(sum(en_g & cond == "tumor"), sum(en_g & cond == "normal"),
                          sum(en_r & cond == "tumor"), sum(en_r & cond == "normal")), 2, byrow = TRUE)
      p_cond <- if (all(rowSums(tabla_c) > 0) && all(colSums(tabla_c) > 0)) fisher.test(tabla_c)$p.value else NA_real_
      data.table(familia = fam$familia[i], metrica = mt, n = n, grupos = k, H = unname(kw$statistic),
                 p = kw$p.value, eta2_H = (unname(kw$statistic) - k + 1) / (n - k),
                 grupo_extremo = ga$grupo, n_grupo_extremo = ga$ng, A = ga$A, p_A = pA,
                 tumores_grupo = tabla_c[1, 1], normales_grupo = tabla_c[1, 2],
                 tumores_resto = tabla_c[2, 1], normales_resto = tabla_c[2, 2], p_condicion = p_cond,
                 medianas_por_grupo = paste0(names(med)[ord], " (n=", as.integer(nn[names(med)[ord]]), "): ",
                                             signif(med[ord], 3), collapse = " | "))
    }))
  }))
  if (!nrow(rel)) return(list(relacion = data.table(), familias = ev[, .(campo, etapa, familia)]))
  rel[, `:=`(q = p.adjust(p, "BH"), q_A = p.adjust(p_A, "BH"), q_condicion = p.adjust(p_condicion, "BH"))]
  rel[, confundido := !is.na(q_condicion) & q_condicion < 0.05]
  rel[, distancia_A := abs(A - 0.5)]
  rel <- merge(rel, fam, by = "familia", sort = FALSE)
  # Orden: primero cuánto se aparta el grupo más extremo del resto (A), después eta2_H
  setorder(rel, -distancia_A, -eta2_H)
  list(relacion = rel, familias = ev[, .(campo, etapa, familia)])
}

pct <- function(t, n) ifelse(t + n > 0, sprintf("%.0f %%", 100 * t / (t + n)), "-")

main <- function() {
  opc <- leer_argumentos()
  dir.create(opc$salida, recursive = TRUE, showWarnings = FALSE)
  ruta_m <- file.path(opc$qc, "capa1b_metricas_por_archivo.tsv"); exigir_archivo(ruta_m)
  Mtodo <- fread(ruta_m)
  if (!all(c("file_id", "cohorte") %in% names(Mtodo))) stop("Faltan file_id/cohorte en ", basename(ruta_m), call. = FALSE)
  if (!length(intersect(METRICAS, names(Mtodo)))) stop("No hay métricas técnicas en ", basename(ruta_m), call. = FALSE)

  inf <- c(sprintf("Relación entre metadatos del GDC y métricas técnicas - %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
           sprintf("Grupos con menos de %d archivos se juntan en '(otros)'.", MIN_N),
           "A = P(un archivo del grupo más extremo > uno del resto) (U de Mann-Whitney / (n1 n2)): 0,5 = no se distingue; 1 o 0 = separado por completo. No depende del tamaño del grupo.",
           "eta2_H = (H - K + 1)/(N - K) de Kruskal-Wallis: fracción de la variación de los rangos que explica el campo, descontado el azar (0 = nada). Subestima grupos chicos.",
           "Orden: |A - 0,5| (de mayor a menor), y a igualdad, eta2_H. Solo familias con q_A < 0,05 en su mejor métrica.",
           "Confusión con la condición: para el grupo extremo, tumores/normales en el grupo contra el resto (Fisher bilateral, q de BH). Un efecto técnico confundido puede hacer que el clasificador aprenda el artefacto en lugar de la biología.")
  for (p in opc$proyectos) {
    rutas <- file.path(opc$metadatos, paste0(c("crudo_archivos_", "crudo_bam_", "campos_"), p, ".tsv"))
    for (r in rutas) exigir_archivo(r)
    cr <- fread(rutas[1], colClasses = "character")
    bam <- fread(rutas[2], colClasses = "character")
    campos_info <- fread(rutas[3])
    tabla <- merge(cr, bam[!duplicated(file_id)], by = "file_id", all.x = TRUE)
    M <- Mtodo[cohorte == p]
    # Validación: los mismos archivos en los metadatos y en las métricas técnicas
    faltan_m <- setdiff(tabla$file_id, M$file_id); faltan_t <- setdiff(M$file_id, tabla$file_id)
    if (length(faltan_m) || length(faltan_t))
      stop(sprintf("%s: los archivos de los metadatos y de las métricas técnicas no coinciden (sin métricas: %d; sin metadatos: %d). ",
                   p, length(faltan_m), length(faltan_t)),
           paste(head(c(faltan_m, faltan_t), 5), collapse = ", "), call. = FALSE)

    message(p, ": evaluando ", ncol(tabla) - 2, " campos ...")
    r <- relacionar(tabla, M, campos_info)
    fwrite(r$relacion, file.path(opc$salida, paste0("relacion_", p, ".tsv")), sep = "\t")
    fwrite(r$familias, file.path(opc$salida, paste0("familias_", p, ".tsv")), sep = "\t")

    inf <- c(inf, "", strrep("=", 78), p, strrep("=", 78),
             sprintf("Archivos: %d | campos: %d | evaluables (al menos 2 grupos de %d o más archivos): %d | familias: %d",
                     nrow(tabla), ncol(tabla) - 2, MIN_N, nrow(r$familias), uniqueN(r$familias$familia)))
    if (!nrow(r$relacion)) { inf <- c(inf, "Ningún campo evaluable."); next }
    mejor <- r$relacion[, .SD[1], by = familia][q_A < 0.05][order(-distancia_A, -eta2_H)]
    inf <- c(inf, sprintf("Familias con un grupo distinto del resto en alguna métrica técnica: %d. Se muestran las %d primeras (su mejor métrica):",
                          nrow(mejor), min(opc$mostrar, nrow(mejor))))
    for (i in seq_len(min(opc$mostrar, nrow(mejor)))) {
      x <- mejor[i]
      inf <- c(inf, "",
               sprintf("%2d. %s: grupo '%s' (n=%d) contra el resto: A = %.2f (q = %.1g) | eta2_H del campo = %.2f | %d grupos | %d campo(s) | etapa: %s",
                       i, x$metrica, x$grupo_extremo, x$n_grupo_extremo, x$A, x$q_A, x$eta2_H, x$grupos, x$n_campos, x$etapas),
               sprintf("    campo: %s", x$representante),
               if (x$n_campos > 1) sprintf("    misma partición: %s", substr(x$campos, 1, 400)) else NULL,
               sprintf("    %s por grupo: %s", x$metrica, substr(x$medianas_por_grupo, 1, 400)),
               sprintf("    condición: grupo '%s' = %d tumores / %d normales (%s tumores) | resto = %d / %d (%s)%s",
                       x$grupo_extremo, x$tumores_grupo, x$normales_grupo,
                       pct(x$tumores_grupo, x$normales_grupo), x$tumores_resto, x$normales_resto,
                       pct(x$tumores_resto, x$normales_resto),
                       if (isTRUE(x$confundido)) sprintf("  ->  CONFUNDIDO CON LA CONDICIÓN (q = %.1g)", x$q_condicion) else ""))
    }
    conf <- mejor[confundido == TRUE]
    inf <- c(inf, "", sprintf("Efectos técnicos CONFUNDIDOS con tumor/normal (el grupo técnico no está repartido como el resto; q < 0,05): %d", nrow(conf)))
    if (nrow(conf)) inf <- c(inf, sprintf("  - %s = '%s' (n=%d): %d tumores / %d normales, contra %s tumores en el resto; afecta %s",
                                          conf$representante, conf$grupo_extremo, conf$n_grupo_extremo, conf$tumores_grupo,
                                          conf$normales_grupo, pct(conf$tumores_resto, conf$normales_resto), conf$metrica))
  }
  writeLines(inf, file.path(opc$salida, "relacion_metadatos_qc.txt"))
  writeLines(capture.output(sessionInfo()), file.path(opc$salida, "sessionInfo_relacion_metadatos_qc.txt"))
  message("Listo. Informe en ", file.path(opc$salida, "relacion_metadatos_qc.txt"))
}

main()

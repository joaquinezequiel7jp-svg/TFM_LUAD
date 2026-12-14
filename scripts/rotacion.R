# =============================================================================
# rotacion.R  (2026-12-10, 11:25) — modo --rotacion del script 7 (seleccionar_panel.R lo carga con source()).
# Comparación punto por punto aprobada por el usuario el 10/12, 11:16 (diseno_analisis.md §1):
#   B  intersección de los paneles de las dos cohortes de entrenamiento (cohorte_<X>.rds de --seleccionar-cohorte),
#      sin los genes de signo de log2FC opuesto (log2FC del filtro de S recalculado con todos los pares); si quedan menos
#      que min(n1, n2), se completa con genes de los dos G por puesto promedio (09/12, decisiones b y A).
#   Marcado (§13.6; 10/12, 11:04): limma sobre d de las dos cohortes juntas, d ~ cohorte + sexo + edad + tabaquismo +
#      estadio (armonizar_clinica, 10/12 11:14); FDR < 0,05 y |efecto| >= 1. Panel secundario: los marcados del panel
#      reemplazados por los siguientes del ranking (mismo n).
#   C1 VST de cada cohorte de entrenamiento (su filtro, blind = TRUE) centrada con el promedio de sus muestras pareadas.
#   C2 logística con ridge (lambda.min, grupos por paciente) y random forest (ranger por defecto), con las dos versiones.
#   D  umbral = el más alto con sensibilidad >= 0,95 en las predicciones fuera de grupo (5 grupos por paciente, los dos
#      clasificadores; 10/12 10:52). Prueba: VST de la cohorte de prueba sobre sus genes filtrados MÁS los del panel
#      (10/12 10:40; informa los que no habrían pasado), centrada con su promedio; AUC, sensibilidad, especificidad,
#      accuracy balanceada y Brier, con IC por bootstrap por paciente (2000; percentiles 2,5 y 97,5; 10/12 10:53).
#   Estabilidad nivel 1: Jaccard entre los paneles de las cohortes (las dos de entrenamiento, y la de prueba si se da
#      --seleccion-prueba), con el esperado por azar en dos universos (genes expresados en las dos; genes de los dos G).
# Opciones: --entrenamiento X Y  --prueba Z  --selecciones <cohorte_X.rds> <cohorte_Y.rds> [--seleccion-prueba <cohorte_Z.rds>]
#   --datos <carpetas con conteos_<cohorte>.rds> --pares <listas de pares> --diseno <carpetas con diseno_<cohorte>.tsv>
#   --bootstrap B (por defecto 2000) --salida <carpeta>
# Salidas: R1_panel.tsv, R2_signo_opuesto.tsv, R3_marcado.tsv, R4_versiones.tsv, R5_umbrales.tsv, R6_metricas.tsv,
#   R7_predicciones.tsv (cada muestra de prueba; para el script 9), R8_panel_en_prueba.tsv, R9_jaccard.tsv,
#   R10_clinica_armonizada.tsv, rotacion_<prueba>.rds, rotacion.txt, sessionInfo_rotacion.txt.
# Semillas (detalle de implementación de Claude): grupos de C2 SEMILLA_SELECCION + 2000; ranger SEMILLA_SELECCION;
#   bootstrap SEMILLA_SELECCION + 3000.
# =============================================================================
ent <- leer_opcion("entrenamiento", multiple = TRUE); pru <- leer_opcion("prueba")
sel <- leer_opcion("selecciones", multiple = TRUE); sel_p <- leer_opcion("seleccion-prueba")
dirs_datos <- leer_opcion("datos", multiple = TRUE); arch_pares <- leer_opcion("pares", multiple = TRUE)
dirs_dis <- leer_opcion("diseno", multiple = TRUE); salida <- leer_opcion("salida")
B <- suppressWarnings(as.integer(leer_opcion("bootstrap", "2000")))
if (length(ent) != 2) stop("--entrenamiento necesita dos cohortes", call. = FALSE)
if (is.null(pru) || pru %in% ent) stop("--prueba necesita una cohorte distinta de las de entrenamiento", call. = FALSE)
if (length(sel) != 2) stop("--selecciones necesita los dos cohorte_<X>.rds, en el orden de --entrenamiento", call. = FALSE)
for (n in c("dirs_datos", "arch_pares", "dirs_dis", "salida")) if (is.null(get(n))) stop("Faltan --datos, --pares, --diseno o --salida", call. = FALSE)
if (is.na(B) || B < 10) stop("--bootstrap tiene que ser un entero >= 10", call. = FALSE)
if (!requireNamespace("ranger", quietly = TRUE)) stop("Falta el paquete ranger (random forest secundario): install.packages(\"ranger\")", call. = FALSE)
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
cohortes <- c(ent, pru)
buscar <- function(dirs, nombre) { f <- file.path(dirs, nombre); f <- f[file.exists(f)]
  if (!length(f)) stop("No encuentro ", nombre, " en ", paste(dirs, collapse = ", "), call. = FALSE); f[1] }

aviso("rotación: entrenamiento %s + %s, prueba %s", ent[1], ent[2], pru)
S <- lapply(sel, readRDS); names(S) <- ent
for (i in 1:2) if (!identical(S[[i]]$cohorte, ent[i])) stop(sel[i], " es de ", S[[i]]$cohorte, ", no de ", ent[i], call. = FALSE)
mats <- setNames(lapply(cohortes, function(co) { x <- readRDS(buscar(dirs_datos, paste0("conteos_", co, ".rds")))
  if (is.null(x$conteos)) stop("conteos_", co, ".rds no tiene $conteos", call. = FALSE); x$conteos }), cohortes)
comunes <- genes_comunes(mats)
pares_todos <- rbindlist(lapply(arch_pares, fread, colClasses = "character"), use.names = TRUE, fill = TRUE)
prep <- function(co) {
  pp <- pares_todos[cohorte == co]
  if (!nrow(pp)) stop("No hay pares de ", co, " en ", paste(arch_pares, collapse = ", "), call. = FALSE)
  arch <- c(pp$archivo_tumor, pp$archivo_normal)
  falta <- setdiff(arch, colnames(mats[[co]]))
  if (length(falta)) stop(co, ": ", length(falta), " archivos de la lista de pares no están en la matriz", call. = FALSE)
  cont <- mats[[co]][comunes, arch, drop = FALSE]
  pac <- paste(co, c(pp$paciente, pp$paciente), sep = "|")
  cond <- rep(c("tumor", "normal"), each = nrow(pp))
  validar_pares(pac, cond)
  list(cont = cont, paciente = pac, condicion = cond, keep = filtrar_baja_expresion(cont), pares = pp)
}
D <- setNames(lapply(cohortes, prep), cohortes)
clin <- rbindlist(lapply(cohortes, function(co) {
  dis <- fread(buscar(dirs_dis, paste0("diseno_", co, ".tsv")), colClasses = "character", na.strings = c("", "NA"))
  if ("edad_diagnostico" %in% names(dis) && !"edad" %in% names(dis)) setnames(dis, "edad_diagnostico", "edad")
  falta <- setdiff(c("file_id", "sexo", "edad", "tabaquismo", "estadio"), names(dis))
  if (length(falta)) stop("diseno_", co, ".tsv: faltan columnas ", paste(falta, collapse = ", "), call. = FALSE)
  pp <- D[[co]]$pares; x <- dis[match(pp$archivo_tumor, file_id)]
  data.table(cohorte = co, paciente = paste(co, pp$paciente, sep = "|"), sexo = x$sexo, edad = x$edad, tabaquismo = x$tabaquismo, estadio = x$estadio)
}))
clin <- armonizar_clinica(clin)

# ---- entrenamiento: comprobar que los datos son los de --seleccionar-cohorte; log2FC; VST
V <- list(); lfc <- list()
for (co in ent) {
  g_f <- rownames(D[[co]]$cont)[D[[co]]$keep]
  if (!setequal(g_f, S[[co]]$genes_filtrados)) stop(co, ": los genes que pasan el filtro no son los de ", co, " en --selecciones (¿otros datos o pares?)", call. = FALSE)
  aviso("%s: filtro de S con todos los pares (log2FC) y VST", co)
  de <- suppressMessages(filtro_S(D[[co]]$cont[D[[co]]$keep, , drop = FALSE], D[[co]]$paciente, D[[co]]$condicion))
  if (!setequal(de[pasa == TRUE, gene], S[[co]]$lista_A2$gene)) stop(co, ": el filtro recalculado no da el G de --selecciones", call. = FALSE)
  lfc[[co]] <- setNames(de$log2FC, de$gene)
  V[[co]] <- suppressMessages(vst_cohorte(D[[co]]$cont[D[[co]]$keep, , drop = FALSE]))
}

# ---- B
pr <- panel_rotacion(S[[1]]$lista_A2, S[[2]]$lista_A2, S[[1]]$panel, S[[2]]$panel, lfc[[1]], lfc[[2]])
panel <- pr$panel$gene
r2 <- data.table(gene = pr$signo_opuesto, lfc1 = lfc[[1]][pr$signo_opuesto], lfc2 = lfc[[2]][pr$signo_opuesto])

# ---- marcado (§13.6): d de las dos cohortes, sobre el ranking completo
aviso("marcado de interacciones (%d genes candidatos)", length(pr$ranking))
dd <- do.call(cbind, lapply(ent, function(co) diferencia_pareada(V[[co]][pr$ranking, , drop = FALSE], D[[co]]$paciente, D[[co]]$condicion)))
mk <- suppressWarnings(marcar_interacciones(dd, clin))
marcados <- unique(mk[marcado == TRUE, gene])
panel2 <- panel_secundario(panel, pr$ranking, marcados)
versiones <- list(principal = panel, secundaria = panel2)

# ---- C1: VST centrada por cohorte
centrar <- function(m) m - rowMeans(m)
X_ent <- function(genes) do.call(rbind, lapply(ent, function(co) t(centrar(V[[co]][genes, , drop = FALSE]))))
y_ent <- unlist(lapply(ent, function(co) D[[co]]$condicion)); pac_ent <- unlist(lapply(ent, function(co) D[[co]]$paciente))

# ---- C2 y umbral (D)
ajustar_rf <- function(x, clase) ranger::ranger(x = as.data.frame(x), y = factor(clase, levels = c("normal", "tumor")), probability = TRUE,
                                                seed = SEMILLA_SELECCION)
predecir_rf <- function(fit, x) predict(fit, data = as.data.frame(x))$predictions[, "tumor"]
gr <- grupos_por_paciente(pac_ent, 5L, SEMILLA_SELECCION + 2000L)
modelos <- list(); r5 <- list()
for (ver in names(versiones)) {
  x <- X_ent(versiones[[ver]])
  for (clf in c("ridge", "random_forest")) {
    aviso("C2: %s, panel %s (%d genes)", clf, ver, ncol(x))
    oof <- numeric(nrow(x))
    for (k in 1:5) {
      te <- gr[pac_ent] == k
      if (clf == "ridge") { f <- ajustar_ridge(x[!te, , drop = FALSE], y_ent[!te], pac_ent[!te]); oof[te] <- predecir_ridge(f, x[te, , drop = FALSE]) }
      else { f <- ajustar_rf(x[!te, , drop = FALSE], y_ent[!te]); oof[te] <- predecir_rf(f, x[te, , drop = FALSE]) }
    }
    u <- umbral_sensibilidad(oof, y_ent)
    fit <- if (clf == "ridge") ajustar_ridge(x, y_ent, pac_ent) else ajustar_rf(x, y_ent)
    modelos[[paste(ver, clf)]] <- list(fit = fit, umbral = u, genes = versiones[[ver]])
    m_oof <- metricas_clasificacion(oof, y_ent, u)
    r5[[length(r5) + 1]] <- data.table(version = ver, clasificador = clf, genes = ncol(x), umbral = u, sens_fuera_de_grupo = m_oof[["sensibilidad"]],
                                       esp_fuera_de_grupo = m_oof[["especificidad"]], auc_fuera_de_grupo = m_oof[["auc"]])
  }
}
r5 <- rbindlist(r5)

# ---- D: cohorte de prueba
Tt <- D[[pru]]
g_panel <- unique(c(panel, panel2))
cpm <- sweep(Tt$cont[g_panel, , drop = FALSE], 2, colSums(Tt$cont), "/") * 1e6
r8 <- data.table(gene = g_panel, en_principal = g_panel %in% panel, en_secundaria = g_panel %in% panel2,
                 pasa_filtro_prueba = Tt$keep[g_panel], fraccion_muestras_cpm_1 = rowMeans(cpm >= CPM_MIN), mediana_cpm = apply(cpm, 1, median))
keep_T <- Tt$keep | rownames(Tt$cont) %in% g_panel
aviso("%s: VST de la prueba (%d genes: los que pasan su filtro más %d del panel que no pasan)", pru, sum(keep_T), sum(!r8$pasa_filtro_prueba))
VT <- suppressMessages(vst_cohorte(Tt$cont[keep_T, , drop = FALSE]))
r6 <- list(); r7 <- list()
set.seed(SEMILLA_SELECCION + 3000L)
pacs_T <- unique(Tt$paciente)
muestras_boot <- lapply(seq_len(B), function(b) { s <- sample(pacs_T, replace = TRUE); unlist(lapply(s, function(p) which(Tt$paciente == p))) })
for (nm in names(modelos)) {
  mo <- modelos[[nm]]; ver <- sub(" .*", "", nm); clf <- sub("^[^ ]* ", "", nm)
  xt <- t(centrar(VT[mo$genes, , drop = FALSE]))
  p <- if (clf == "ridge") predecir_ridge(mo$fit, xt) else predecir_rf(mo$fit, xt)
  est <- metricas_clasificacion(p, Tt$condicion, mo$umbral)
  bt <- t(vapply(muestras_boot, function(i) metricas_clasificacion(p[i], Tt$condicion[i], mo$umbral), numeric(5)))
  lo <- apply(bt, 2, quantile, 0.025, na.rm = TRUE); hi <- apply(bt, 2, quantile, 0.975, na.rm = TRUE)
  r6[[length(r6) + 1]] <- data.table(version = ver, clasificador = clf, metrica = names(est), valor = round(est, 4),
                                     ic_inf = round(lo, 4), ic_sup = round(hi, 4))
  r7[[length(r7) + 1]] <- data.table(version = ver, clasificador = clf, cohorte = pru, paciente = sub("^[^|]*\\|", "", Tt$paciente),
                                     archivo = colnames(Tt$cont), condicion = Tt$condicion, probabilidad = p, umbral = mo$umbral,
                                     clase_predicha = fifelse(p >= mo$umbral, "tumor", "normal"))
}
r6 <- rbindlist(r6); r7 <- rbindlist(r7)

# ---- estabilidad nivel 1
paneles_coh <- setNames(lapply(S, `[[`, "panel"), ent)
G_coh <- setNames(lapply(S, function(s) s$lista_A2$gene), ent); F_coh <- setNames(lapply(S, `[[`, "genes_filtrados"), ent)
if (!is.null(sel_p)) { sp <- readRDS(sel_p)
  if (!identical(sp$cohorte, pru)) stop(sel_p, " es de ", sp$cohorte, ", no de ", pru, call. = FALSE)
  paneles_coh[[pru]] <- sp$panel; G_coh[[pru]] <- sp$lista_A2$gene; F_coh[[pru]] <- sp$genes_filtrados }
cmb <- combn(names(paneles_coh), 2)
r9 <- rbindlist(lapply(seq_len(ncol(cmb)), function(j) { a <- cmb[1, j]; b <- cmb[2, j]; pa <- paneles_coh[[a]]; pb <- paneles_coh[[b]]
  N1 <- length(intersect(F_coh[[a]], F_coh[[b]])); N2 <- length(intersect(G_coh[[a]], G_coh[[b]]))
  data.table(cohorte_1 = a, cohorte_2 = b, n_1 = length(pa), n_2 = length(pb), en_comun = length(intersect(pa, pb)), jaccard = round(jaccard(pa, pb), 4),
             universo_expresados = N1, jaccard_azar_expresados = signif(jaccard_azar(length(pa), length(pb), N1), 3),
             universo_dos_G = N2, jaccard_azar_dos_G = signif(jaccard_azar(length(pa), length(pb), N2), 3)) }))

# ---- salidas
r4 <- data.table(version = rep(names(versiones), lengths(versiones)), orden = unlist(lapply(versiones, seq_along)), gene = unlist(versiones))
r4[, marcado := gene %in% marcados]
fwrite(pr$panel, file.path(salida, "R1_panel.tsv"), sep = "\t"); fwrite(r2, file.path(salida, "R2_signo_opuesto.tsv"), sep = "\t")
fwrite(mk, file.path(salida, "R3_marcado.tsv"), sep = "\t"); fwrite(r4, file.path(salida, "R4_versiones.tsv"), sep = "\t")
fwrite(r5, file.path(salida, "R5_umbrales.tsv"), sep = "\t"); fwrite(r6, file.path(salida, "R6_metricas.tsv"), sep = "\t")
fwrite(r7, file.path(salida, "R7_predicciones.tsv"), sep = "\t"); fwrite(r8, file.path(salida, "R8_panel_en_prueba.tsv"), sep = "\t")
fwrite(r9, file.path(salida, "R9_jaccard.tsv"), sep = "\t"); fwrite(clin, file.path(salida, "R10_clinica_armonizada.tsv"), sep = "\t")
saveRDS(list(entrenamiento = ent, prueba = pru, panel = panel, panel_secundario = panel2, marcados = marcados, modelos = modelos,
             metricas = r6, version = "2026-12-10"), file.path(salida, paste0("rotacion_", pru, ".rds")))
o <- options(width = 10000)
cuenta_clin <- clin[, .(pacientes = .N, sexo_faltante = sum(is.na(sexo)), edad_faltante = sum(is.na(edad)), nunca = sum(tabaquismo == "nunca", na.rm = TRUE),
                        alguna_vez = sum(tabaquismo == "alguna vez", na.rm = TRUE), tabaquismo_faltante = sum(is.na(tabaquismo)),
                        estadio_I = sum(estadio == "I", na.rm = TRUE), estadio_II_IV = sum(estadio == "II-IV", na.rm = TRUE), estadio_faltante = sum(is.na(estadio))), by = cohorte]
writeLines(c(sprintf("Rotación: entrenamiento %s + %s, prueba %s (%s)", ent[1], ent[2], pru, format(Sys.time(), "%Y-%m-%d %H:%M")),
             sprintf("Genes comunes entre %s: %d. Pares: %s", paste(cohortes, collapse = ", "), length(comunes),
                     paste(sprintf("%s %d", cohortes, vapply(D, function(d) nrow(d$pares), 1L)), collapse = "; ")), "",
             sprintf("B. Panel de la rotación: %d genes (%d de la intersección, %d completados; objetivo = menor n* = %d; n* %s = %d, %s = %d); %d sacados de la intersección por signo opuesto [R1_panel.tsv, R2_signo_opuesto.tsv]:",
                     nrow(pr$panel), sum(pr$panel$origen == "intersección"), sum(pr$panel$origen == "completado"),
                     min(length(S[[1]]$panel), length(S[[2]]$panel)), ent[1], length(S[[1]]$panel), ent[2], length(S[[2]]$panel), nrow(r2)),
             capture.output(print(pr$panel)), if (nrow(r2)) capture.output(print(r2)), "",
             sprintf("Marcado de interacciones (§13.6; %d pacientes con clínica completa de %d; %d genes del ranking marcados; del panel: %s) [R3_marcado.tsv]:",
                     attr(mk, "pares_usados"), ncol(dd), length(marcados), if (any(panel %in% marcados)) paste(intersect(panel, marcados), collapse = ", ") else "ninguno"),
             capture.output(print(mk[marcado == TRUE])), "",
             "Versiones del panel (principal y secundaria) [R4_versiones.tsv]:", capture.output(print(r4)), "",
             "Clínica armonizada por cohorte (§13.2, correspondencia del 10/12) [R10_clinica_armonizada.tsv]:", capture.output(print(cuenta_clin)), "",
             "Umbrales (sensibilidad >= 0,95 en las predicciones fuera de grupo de C2, 5 grupos por paciente) [R5_umbrales.tsv]:", capture.output(print(r5)), "",
             sprintf("Genes del panel en la cohorte de prueba (%s): %d de %d no pasan su filtro de baja expresión [R8_panel_en_prueba.tsv]:", pru, sum(!r8$pasa_filtro_prueba), nrow(r8)),
             capture.output(print(r8)), "",
             sprintf("D. Métricas en la prueba (%s), con IC 95 %% por bootstrap por paciente (%d) [R6_metricas.tsv; predicciones por muestra en R7_predicciones.tsv]:", pru, B),
             capture.output(print(r6, nrows = 100)), "",
             "Estabilidad nivel 1: Jaccard entre los paneles de las cohortes y esperado por azar en los dos universos [R9_jaccard.tsv]:", capture.output(print(r9))),
           file.path(salida, "rotacion.txt"))
options(o)
writeLines(capture.output(sessionInfo()), file.path(salida, "sessionInfo_rotacion.txt"))
aviso("Listo. Informe en %s", file.path(salida, "rotacion.txt"))
quit(save = "no", status = 0)

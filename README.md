# TFM: Detección de biomarcadores de expresión génica en adenocarcinoma de pulmón

Pipeline reproducible de RNA-seq y validación funcional (Máster en Bioinformática, CEMP).

**Objetivos del trabajo: ver [`OBJETIVOS.md`](OBJETIVOS.md).**

- **Cohortes:** TCGA-LUAD y CPTAC-3 (conteos del GDC) y Seo et al. (2012), GEO GSE40419 / ENA ERP001058 (77 pares, procesados en Galaxy desde las lecturas crudas).
- **Panel del trabajo:** se selecciona con TCGA y CPTAC y se prueba en Seo (decisión del 2026-11-13; `documentacion/diseno_analisis.md` §1).

## Estructura

| Carpeta | Contenido |
|---|---|
| `datos/metadatos/` | Archivos descargados de los repositorios: `GSE40419_series_matrix.txt` (GEO) y `filereport_read_run_PRJEB2784.tsv` (ENA) |
| `datos/diseno/` | Tabla de diseño por muestra (`diseno_corridas_Seo.tsv`) y corridas excluidas (`excluidas_ENA.tsv`) |
| `datos/listas_corridas/` | Listas de corridas (códigos ERR) que se suben a Galaxy: piloto, tandas, etapa 1 ampliada |
| `scripts/` | Código Python del proyecto |
| `galaxy/workflows/` | Workflows de Galaxy exportados (`.ga`) |
| `resultados/` | Salidas descargadas de Galaxy (resúmenes, conteos, reportes de calidad) |
| `documentacion/` | Bitácora de decisiones y documentos de cada etapa |

## Scripts

| Script | Qué hace | Entradas | Salidas |
|---|---|---|---|
| `identificar_corridas.py` | Cruza GEO y ENA, verifica etiquetas, define pares y tandas | `datos/metadatos/*` | `diseno_corridas_Seo.tsv`, `excluidas_ENA.tsv`, `listas_corridas/*.txt` |
| `sortear_pares.py` | Sorteo reproducible (semilla fija) de pares para control de calidad | `diseno_corridas_Seo.tsv` | `<prefijo>.txt`, `<prefijo>.tsv` |
| `descargar_coleccion_galaxy.py` | Descarga los datasets de colecciones de Galaxy (por HID) con nombres legibles (BioBlend) | HIDs, `GALAXY_API_KEY` | `<salida>/hid_<n>/*.txt` |
| `extraer_metricas_fastqc.py` | Extrae métricas numéricas de los informes de FastQC y elige los pares típico y peor (Q_cola de R2 del tumor) | `fastqc_data.txt`, `diseno_corridas_Seo.tsv` | `metricas_fastqc.tsv` |
| `resumir_calidad_fastqc.py` | Resumen estadístico de la calidad (por serie y condición, Wilcoxon pareado y Mann-Whitney exactas) y candidatos por serie | `metricas_fastqc.tsv` | `resumen_calidad.tsv` |
| `descargar_gdc.R` | Descarga del GDC los conteos "STAR - Counts" y los datos clínicos de TCGA-LUAD y CPTAC-3 LUAD (consultas directas a la API pública del GDC con httr y jsonlite); arma diseño por muestra (condición, pares, duplicados), matriz de conteos (columna *unstranded*), anotación de genes y resumen de STAR | `--salida` (carpeta fuera de MEGAsync) | `diseno_<proyecto>.tsv`, `matriz_conteos_<proyecto>.tsv.gz`, `conteos_<proyecto>.rds`, `genes_gencode_v36.tsv`, `resumen_star_<proyecto>.tsv` |
| `inspeccionar_gdc.R` | Control de calidad de los datos del GDC sin modificarlos: muestras "otro", duplicados (alícuota, placa, hebra, lecturas), pares, faltantes clínicos, strandedness, tamaño de librería (alerta < 10 M o \|z robusto\| > 3), chequeos de la matriz (NA, negativos, no enteros, sumas, genes en cero) y anotación de genes | `--datos` (carpeta de `descargar_gdc.R`), `--salida` | `inspeccion_<proyecto>.txt`, `inspeccion_<proyecto>_{muestras,duplicados,faltantes}.tsv`, `inspeccion_genes.txt` |
| `pruebas/probar_inspeccionar_gdc.R` | Prueba de `inspeccionar_gdc.R` con datos inventados de problemas conocidos (control positivo), entradas mal formadas (debe detenerse) y datos limpios (control negativo) | — (ejecutar desde `TFM_LUAD`) | Líneas OK/FALLA y resumen |
| `control_calidad_gdc.R` | Control de calidad en capas (sección 14 de `diseno_analisis.md`). Capa 1: perfil genérico de cada columna (NA, vacíos, textos de faltante, categorías escritas de varias formas, extremos). Capa 1b: métricas técnicas de STAR por archivo resumidas por cohorte, placa, hebra y condición, y grupos donde se concentran los extremos (Fisher + BH). Capa 2: reglas (invariantes) de `scripts/reglas/*.yaml` evaluadas con `validate`: cuántos y cuáles registros fallan cada regla | `--datos`, `--salida`, `--reglas`, `--sin-md5` | `capa1_perfil_<tabla>.tsv`, `capa1b_*.tsv`, `capa2_reglas_<tabla>.tsv`, `capa2_fallas_<tabla>.tsv`, `control_calidad.txt` |
| `reglas/reglas_archivos_gdc.yaml`, `reglas/reglas_genes.yaml` | Reglas que deben cumplirse por construcción (claves, barcode, condición, pares, duplicados, rangos, matriz vs STAR, archivos y MD5; anotación de genes). Para agregar una regla se agrega un bloque | — | — |
| `pruebas/probar_control_calidad_gdc.R` | Prueba de `control_calidad_gdc.R`: 14 errores conocidos (debe detectar exactamente esos, sin falsos positivos), entradas mal formadas y datos limpios | — (ejecutar desde `TFM_LUAD`) | Líneas OK/FALLA |
| `explorar_metadatos_gdc.R` | Consulta **todos** los campos que ofrece el GDC (lista de `/files/_mapping`) para los archivos de conteos y sus BAM de origen; clasifica cada campo por etapa de la vida de la muestra y por estado (vacío, constante, único por fila, agrupa) | `--datos`, `--salida` (o `--desde-local`) | `crudo_*_<proyecto>.tsv`, `campos_<proyecto>.tsv`, `metadatos_gdc.txt` |
| `pruebas/probar_explorar_metadatos_gdc.R` | Prueba de `explorar_metadatos_gdc.R` sin internet (tablas crudas inventadas) | — | Líneas OK/FALLA |
| `relacionar_metadatos_qc.R` | Segundo informe sobre los metadatos: qué campos (todos, sin filtrar por nombre) separan a los archivos en grupos que difieren en las métricas técnicas de la capa 1b; agrupa campos con la misma partición en familias y las ordena por η²_H de Kruskal-Wallis (antes rotulada "épsilon²"; renombrada el 2026-11-10) | `--metadatos`, `--qc`, `--salida` | `relacion_<p>.tsv`, `familias_<p>.tsv`, `relacion_metadatos_qc.txt` |
| `pruebas/probar_relacionar_metadatos_qc.R` | Prueba con datos inventados (un campo que explica, uno al azar, familias, campos no evaluables) | — | Líneas OK/FALLA |
| `verificar_galaxy_recortes.py` | Verifica por código los resultados de la comparación de recortes en Galaxy: deduce rama y muestra de cada job por su procedencia, y comprueba estado, salidas no vacías, versión y parámetros iguales a los del workflow (incluidos los relanzamientos manuales); dice qué STAR y featureCounts usar por rama y muestra (BioBlend). Desde el 2026-11-18 lee también una combinación corrida en otro servidor (usegalaxy.eu), comparando su STAR con la referencia guardada de .org | `--invocacion` (o `--desde-json`), `--salida`, `GALAXY_API_KEY`; para el otro servidor `--externo-url`, `--externo-historia`, `GALAXY_API_KEY_EU` | `registros_galaxy.json`, `jobs_verificados.tsv`, `resumen_por_muestra.tsv`, `verificacion_galaxy.txt` |
| `pruebas/probar_verificar_galaxy_recortes.py` | Prueba sin conexión (registros inventados: BAM vacío en estado ok, otro parámetro, otra versión, jobs en curso; desde el 2026-11-18, una combinación en otro servidor) | — | Líneas OK/FALLA |
| `comparar_recortes.py` | (2026-11-18) Compara T0, T1 y T4 en Seo y aplica la regla del recorte aprobada (T0 por defecto; cambio solo ante un problema claro; control con la correlación de conteos); descriptivos: pérdida por etapa, tumor − normal, hebra, log2FC por paciente, STAR contra featureCounts, genes que más cambian. Modo `--descargar` (BioBlend) y modo de cálculo sin conexión | `--descargar --verificacion --datos` / `--datos --diseno --fastqc --salida` | `metricas_por_combinacion.tsv`, `pares_tumor_normal.tsv`, `genes_que_mas_cambian_*.tsv`, `comparacion_recortes.txt`; desde el 2026-11-21, `--descargar-singleton galaxy/featurecounts_con_singleton.tsv` y `featurecounts_singleton.tsv` (sensibilidad del featureCounts contando los pares Singleton) |
| `pruebas/probar_comparar_recortes.py` | Prueba con salidas de STAR inventadas (sin problema → T0; problema de T0 → T1; falta T0 → se declara; problema también de T1 → T4; errores de entrada); desde el 2026-11-21, featureCounts con Singleton (30 comprobaciones) | — | Líneas OK/FALLA |
| `armar_workflow_produccion.py` | (2026-11-22) Genera los workflows de producción de Seo copiando pasos de los workflows ya usados (fasterq-dump y FastQC del v2; STAR y featureCounts de la comparación) y aplicando solo los cambios declarados (aplanado antes de FastQC; featureCounts con `only_both_ends` = false; flagstat); comprueba por código que no cambió nada más; uuids reproducibles | `--v2 --comparacion --salida` | `galaxy/workflows/LUAD_Seo_produccion_v1.ga`, `LUAD_Seo_produccion_desde_BAM_v1.ga`, `armado_workflow_produccion.txt` |
| `pruebas/probar_armar_workflow_produccion.py` | Prueba con los workflows reales (estado de STAR idéntico, una sola diferencia en featureCounts, versiones, salidas marcadas, reproducibilidad, uuid de versión 4) y tres orígenes alterados que deben detenerlo (15 comprobaciones) | — | Líneas OK/FALLA |
| `armar_plan_produccion.py` | (2026-11-22) Plan de producción de Seo: qué corrida va a qué tanda y servidor (reglas R1–R6: universo del diseño, tandas del 20/10, reusadas desde la verificación, lote 2011 con prueba de descarga y resubidas, tandas enteras por servidor alternando, pares de referencia de NCBI —si no, ENA— para el control de descarga completa, desde el 23/11). Modo `--descargar-ena` (API de ENA y, con `--ncbi`, ficha del SRA de NCBI de las originales y resubidas del lote 2011) | `--diseno --listas --verificacion --ena --ncbi --reemplazos --salida [--prueba-descarga]` | `resultados/produccion_seo/plan_produccion.tsv`, `listas/<tanda>__<servidor>.txt`, `plan_produccion.txt` |
| `pruebas/probar_armar_plan_produccion.py` | Prueba con un diseño inventado (reusadas y servidor mixto, lote 2011 en sus tres desenlaces, tamaño distinto en NCBI, sin NCBI, nombre de otro paciente, errores de entrada, ENA y NCBI simulados, referencia NCBI para todas las corridas con diferencia ENA–NCBI; 28 comprobaciones) | — | Líneas OK/FALLA |
| `importar_workflows.py` | (2026-11-22) Importa los workflows de producción en usegalaxy.org y usegalaxy.eu (BioBlend; claves en el entorno) y compara la copia guardada en cada servidor con el `.ga` del repositorio y entre sí (versiones, parámetros, conexiones, salidas marcadas); informa los parámetros completados por el servidor | `--ga ... [--importar] --registro --informe [--servidores]` | `galaxy/workflows_importados.tsv`, `resultados/produccion_seo/control_importacion.txt` |
| `pruebas/probar_importar_workflows.py` | Prueba con un Galaxy simulado: cambios inocuos, salida descartada, otra versión, otro parámetro, solo control, `.ga` cambiado, sin registro, uuid que no es de versión 4 (10 comprobaciones) | — | Líneas OK/FALLA |
| `funciones_comunes.R` | (v0.2) Funciones compartidas por los scripts de la exploración: z robusto y z robusto doble (MAD), asimetría de Bowley, marcado de extremos, Kruskal-Wallis con η²_H, A de Mann-Whitney y su categoría de tamaño del efecto, Fisher 2×2, Spearman, binomial contra 50 %, Benjamini-Hochberg, grupos ≥ 3, lectura validada de tablas y (2026-11-20) salidas: `preparar_salida()`, `guardar_tabla()`, `guardar_figura()` (PNG y PDF), `tabla_txt()` | — (se carga con `source`) | — |
| `pruebas/probar_funciones_comunes.R` | Prueba de `funciones_comunes.R` contra resultados conocidos de antemano y controles de error | — (ejecutar desde `TFM_LUAD`) | Líneas OK/FALLA (35 comprobaciones desde el 2026-11-20) |
| `explorar_inventario.R` | (v0.2, script 1) Preguntas 1, 8 y 9 de la exploración: inventario por cohorte y tipo de muestra (columna `entra`), pacientes con par, archivos repetidos y en qué difieren, anotaciones del GDC descubiertas por patrón | `--datos`, `--metadatos`, `--seo`, `--salida` | `inventario.txt`; `tablas/1a_*`, `1b_inventario_por_archivo.tsv`, `8a_*`, `8c_*`, `9a_*`, `9b_anotaciones.tsv` (estructura del 2026-11-20) |
| `pruebas/probar_explorar_inventario.R` | Prueba con datos inventados (36 comprobaciones desde el 2026-11-20) | — | Líneas OK/FALLA |
| `explorar_metricas.R` | (v0.2, script 2; 2026-11-20) Preguntas 2 y 3 y base de la 4: 11 métricas por archivo, resumen por cohorte y condición con Bowley, A tumor contra normal y Δ en los pares, control de suma 100, clase de hebra, extremos con 2,5/3,5/5 (MAD simple y doble) con la vara por cohorte y condición, figuras | `--datos`, `--inventario` (`tablas/1b_inventario_por_archivo.tsv` del script 1), `--salida` | `metricas.txt`; `tablas/0_*`, `2a_*`, `2b_*`, `2c_*`, `3a_*`, `3b_*`, `4base_*`; `figuras/2d_cajas_*` y `3c_hebra_*` en PNG y PDF (estructura del 2026-11-20) |
| `pruebas/probar_explorar_metricas.R` | Prueba con datos inventados y resultados calculados a mano (28 comprobaciones desde el 2026-11-20) | — | Líneas OK/FALLA |
| `descargar_gdc.py` | Versión anterior en Python (reemplazada por `descargar_gdc.R`; se conserva como referencia) | — | — |
| `procesar_tandas.py` | (Reescrito el 2026-11-23 según D1–D9 y N1–N6.) Producción de Seo en Galaxy (.org y .eu, BioBlend). **Etapa 1**, modo `--reusadas` (D7): workflow desde BAM sobre las 6 corridas reusadas, verificación de parámetros (D3: R-a, R-b, R-c), descarga a `datos_seo` (D6) con `origen.tsv` y `trabajos.json`, control de conteos contra el 21/11. **Etapa 2**: `--preparar-historias` (N3: historia de producción por servidor con preferido permanente y GTF descomprimido de 1 383 072 363 B) y modo de tandas (lista comparada con el plan, subida sin retorno de carro y controlada; workflow principal; verificación D3 de los 7 pasos; descarga completa contra NCBI; relanzamiento D1 ante fallas de servidor; purga D5 por procedencia solo con `--purgar`; métricas sin umbrales D4; registro con bloqueo N1; varias tandas solo con `--purgar` N2). `--sin-lanzar`: solo lee Galaxy. Falta `--prueba-descarga` (D8, espera N6) | `--reusadas --datos ../datos_seo` / `--preparar-historias` / `--tanda <tanda> --datos ../datos_seo [--purgar]`; todos con `[--sin-lanzar]` | `resultados/produccion_seo/reusadas/`, `historias_produccion.{tsv,txt}`, `tandas/<tanda>/` (informe, verificación, métricas, `purga_pendiente.tsv`, listas subidas), `registro_invocaciones.tsv`, `registro_purgas.tsv`, `galaxy/referencia_produccion_<herramienta>.json`, `TFM/datos_seo/muestras/<ERR>/` |
| `pruebas/probar_procesar_tandas.py` | Prueba con un Galaxy simulado y los workflows reales: sin lanzar, corrida completa, retomar, R-a/R-c, R-b, falla de servidor, BAM purgado, plan distinto, conteos distintos, `--datos` dentro del repositorio, GTF incorrecto, formato de flagstat, salida vacía, `.ga` cambiado, descarga incompleta, log de la descarga purgado, plan sin referencia y, desde el 24/11, respuestas reales de usegalaxy.org (33 comprobaciones) | — | Líneas OK/FALLA |
| `pruebas/probar_procesar_tandas_etapa2.py` | (2026-11-23) Prueba de la etapa 2 con un Galaxy simulado, el workflow principal real y la referencia real de STAR: preparar historias (sin lanzar, completo, GTF sin descomprimir, historia repetida), piloto completo, retomar y purgar, relanzamiento D1 (una vez y agotado), R-a/R-c, falla de fasterq-dump, descarga incompleta, lista distinta del plan o con retorno de carro, lote 2011, N2, R-a con trabajos reales, almacenamiento temporal, registro bloqueado, FASTQ vacío, carpetas sin registro y, desde el 24/11, aplanado sin trabajo en el paso y respuestas reales (41 comprobaciones; simulador ajustado a la API real) | — | Líneas OK/FALLA |

Detalles de uso al inicio de cada script.

## Reproducir la preparación de datos

```
python3 scripts/identificar_corridas.py datos/metadatos/GSE40419_series_matrix.txt \
        datos/metadatos/filereport_read_run_PRJEB2784.tsv salida/
python3 scripts/sortear_pares.py datos/diseno/diseno_corridas_Seo.tsv --semilla 20261021 \
        --n-por-serie 3 --excluir LC_C12 LC_S40 --prefijo etapa1_ampliada
```

## Estado

Estado vigente: `documentacion/estado_actual.md` (cronología en `documentacion/bitacora_TFM.md`).

## Requisitos de R

- R ≥ 4.5 (en la PC del autor: R 4.5.3, `C:\Program Files\R\R-4.5.3`). Si `Rscript` no está en el PATH, usar la ruta completa (`file.path(R.home("bin"), "Rscript.exe")` la muestra).
- Paquetes para la descarga del GDC: `install.packages(c("httr", "jsonlite", "data.table"))` (TCGAbiolinks se probó y se descartó: falla con CPTAC-3). Instalar o actualizar con RStudio cerrado (evita "Permission denied" sobre paquetes cargados). Sin Rtools, usar binarios: `options(install.packages.compile.from.source = "never")`.
- Paquete para el control de calidad: `install.packages("validate")` (versión usada: 1.1.7).
- Cada script guarda su `sessionInfo` (versiones de R y de los paquetes).
- Los datos descargados del GDC se guardan fuera del repositorio (`TFM/datos_gdc`): son públicos y se regeneran con `scripts/descargar_gdc.R`.

## Versiones

El registro de versiones del pipeline (qué cambió, por qué y con qué pruebas) está en `documentacion/versiones.md`. Cada versión lleva una etiqueta de git.

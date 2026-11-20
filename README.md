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
| `comparar_recortes.py` | (2026-11-18) Compara T0, T1 y T4 en Seo y aplica la regla del recorte aprobada (T0 por defecto; cambio solo ante un problema claro; control con la correlación de conteos); descriptivos: pérdida por etapa, tumor − normal, hebra, log2FC por paciente, STAR contra featureCounts, genes que más cambian. Modo `--descargar` (BioBlend) y modo de cálculo sin conexión | `--descargar --verificacion --datos` / `--datos --diseno --fastqc --salida` | `metricas_por_combinacion.tsv`, `pares_tumor_normal.tsv`, `genes_que_mas_cambian_*.tsv`, `comparacion_recortes.txt` |
| `pruebas/probar_comparar_recortes.py` | Prueba con salidas de STAR inventadas (sin problema → T0; problema de T0 → T1; falta T0 → se declara; problema también de T1 → T4; errores de entrada) | — | Líneas OK/FALLA |
| `funciones_comunes.R` | (v0.2) Funciones compartidas por los scripts de la exploración: z robusto y z robusto doble (MAD), asimetría de Bowley, marcado de extremos, Kruskal-Wallis con η²_H, A de Mann-Whitney, Fisher 2×2, Spearman, binomial contra 50 %, Benjamini-Hochberg, grupos ≥ 3 y lectura validada de tablas | — (se carga con `source`) | — |
| `pruebas/probar_funciones_comunes.R` | Prueba de `funciones_comunes.R` contra resultados conocidos de antemano y controles de error | — (ejecutar desde `TFM_LUAD`) | Líneas OK/FALLA (23 OK el 2026-11-17) |
| `descargar_gdc.py` | Versión anterior en Python (reemplazada por `descargar_gdc.R`; se conserva como referencia) | — | — |
| `procesar_tandas.py` | Lanza el workflow de Galaxy por tanda, descarga, verifica y purga intermedios (BioBlend) | Listas de corridas, workflow `.ga`, `GALAXY_API_KEY` | `resultados/<tanda>/`, `matriz_conteos.tsv` |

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

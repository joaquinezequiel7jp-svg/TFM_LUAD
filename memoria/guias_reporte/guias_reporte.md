# Guías de reporte para la memoria del TFM

Para la etapa de escritura. Verificar los datos de cada guía en su documento original antes de citarla.

## 1. Qué es la red EQUATOR

**EQUATOR** (*Enhancing the QUAlity and Transparency Of health Research*) es una iniciativa internacional, con sede principal en la Universidad de Oxford, que reúne y difunde **guías de reporte** para investigación en salud.

- **Problema que aborda:** muchos artículos no informan lo suficiente para que otro investigador evalúe la confiabilidad de los resultados o los reproduzca (cómo se eligieron las muestras, cómo se validó, etc.).
- **Qué es una guía de reporte:** una lista de chequeo que indica **qué informar** según el tipo de estudio. No dice cómo hacer el estudio, sino qué contar de él.
- Muchas revistas exigen adjuntar la lista de chequeo completa al enviar un artículo.
- Sitio: equator-network.org (buscador de guías por tipo de estudio, con documentos y listas descargables).

| Guía | Tipo de estudio |
|---|---|
| CONSORT | Ensayos clínicos aleatorizados |
| PRISMA | Revisiones sistemáticas y metaanálisis |
| STROBE | Estudios observacionales |
| **STARD** | Precisión de pruebas diagnósticas |
| **TRIPOD / TRIPOD+AI** | Modelos de predicción (diagnóstico o pronóstico) |
| **REMARK** | Marcadores tumorales pronósticos |
| ARRIVE | Investigación con animales |

## 2. Guías que aplican a este TFM

| Guía | Por qué aplica | Prioridad |
|---|---|---|
| **TRIPOD+AI** (BMJ, 2024) | Se desarrolla y valida un modelo de predicción con machine learning (selección de genes + clasificador). Es la actualización del TRIPOD original (2015) para regresión y machine learning | Alta |
| **STARD** | Se evalúa la capacidad diagnóstica del panel (tumor vs. normal) | Alta |
| **REMARK** (McShane et al., 2005) | Pensada para marcadores **pronósticos**; útil como lista de chequeo para muestras y validación, y para la parte de supervivencia con TCGA | Media |

**Referencias verificadas (2026-10-27):**
- REMARK: McShane LM, et al. *Reporting Recommendations for Tumor Marker Prognostic Studies (REMARK).* 2005, publicada en simultáneo en varias revistas (entre ellas *Journal of Clinical Oncology* y *Journal of the National Cancer Institute*).
- TRIPOD+AI: *TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods.* BMJ, 2024.
- STARD: pendiente de verificar (versión vigente y referencia).

## 3. Qué contiene cada guía

Cada guía se publica en dos o tres documentos:

1. **Declaración (*statement*):** por qué existe la guía, cómo se elaboró (consenso de expertos), la **lista de chequeo** (ítems numerados ordenados por sección del artículo) y, a veces, un diagrama de flujo modelo (por ejemplo, STARD pide un diagrama de participantes incluidos, excluidos y analizados).
2. **Explicación y elaboración (*explanation and elaboration*):** para cada ítem, por qué importa y **ejemplos reales** de buen reporte, citados de artículos publicados. Es el más útil al escribir.
3. **Lista de chequeo descargable:** formulario con los ítems y una columna para anotar en qué página o sección se informa cada uno.

## 4. Cómo usarlas al escribir

1. Descargar las listas de chequeo de **TRIPOD+AI** y **STARD** (y sus documentos de explicación y elaboración) desde EQUATOR y guardarlas en esta carpeta.
2. Recorrerlas ítem por ítem al escribir Metodología y Resultados; anotar dónde se cubre cada uno.
3. Si un ítem no aplica, justificarlo.
4. Mencionar en la memoria que el reporte siguió estas guías.

## 5. Ítems y dónde se cubren en el TFM (borrador)

Ejemplo ilustrativo del tipo de ítems que pide TRIPOD+AI; la numeración y la redacción exacta se completan con la lista oficial.

| Sección | Ítem (resumido) | Qué informar | Dónde está en el trabajo |
|---|---|---|---|
| Métodos | Fuente de datos | Origen de las muestras, criterios de inclusión y exclusión | `documentacion/identificacion_corridas_Seo.md`; TCGA-LUAD (GDC) |
| Métodos | Participantes | Características de las cohortes | Perfil clínico de Seo (bitácora); TCGA pendiente |
| Métodos | Predictores | Cómo se midieron las variables (expresión) | Workflow de Galaxy hasta conteos; normalización |
| Métodos | Tamaño muestral | Justificación del número de muestras | 77 pares (Seo); pares de TCGA |
| Métodos | Desarrollo del modelo | Selección de variables, ajuste de hiperparámetros | `documentacion/diseno_analisis.md`, pasos 1–3 |
| Métodos | Validación | Interna y externa | Validación cruzada por paciente + test entre cohortes |
| Métodos | Desbalance de clases | Cómo se manejó | TCGA (~9:1 tumor:normal); métricas balanceadas |
| Resultados | Flujo de participantes | Incluidos, excluidos y motivos | 168 corridas → 164 → 77 pares (identificación de corridas) |
| Resultados | Rendimiento | Métricas con intervalos de confianza | Paso 5 (test cruzado) |
| Discusión | Limitaciones | Sesgos, diferencias entre cohortes | `memoria/notas_por_seccion.md` |
| Otros | Disponibilidad de código y datos | Enlaces | Repositorio GitHub (obligatorio según la guía del TFM) |

## 6. Fuentes

- REMARK, versión JCO 2005: https://seom.org/seomcms/images/stories/recursos/GIT/REMARK_JCO-2005-McShane-9067-72-1.pdf
- REMARK, versión JNCI 2005: https://webarchive.library.unt.edu/eot2008/20090131081133/http:/cancerdiagnosis.nci.nih.gov/diagnostics/REMARK_JNCI_Aug2005_final.pdf
- TRIPOD+AI, BMJ 2024: https://epub.ub.uni-muenchen.de/116670/1/bmj-2023-078378.full.pdf

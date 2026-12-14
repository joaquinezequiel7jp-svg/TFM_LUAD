# Búsqueda bibliográfica

Creado el 2026-10-27. Objetivo: ver cómo otros trabajos descubrieron y validaron paneles de genes (en especial, en adenocarcinoma de pulmón), y respaldar las decisiones de diseño del TFM.

## 1. Lecturas sugeridas (clásicos y referencias puntuales)

> Verificar los datos de cada referencia (autores, año, revista, DOI) antes de citarlas en la memoria. Salvo las marcadas como verificadas, provienen del conocimiento general del asistente, no de una búsqueda.

| Tema | Referencia | Para qué sirve en el TFM |
|---|---|---|
| Sesgo de selección | Ambroise C, McLachlan GJ. *Selection bias in gene extraction on the basis of microarray gene-expression data.* PNAS, 2002. | Justifica repetir la selección de genes dentro de cada grupo de la validación cruzada y usar el test una sola vez |
| Estabilidad de firmas | Ein-Dor L, et al. *Outcome signature genes in breast cancer: is there a unique set?* Bioinformatics, 2005. | Firmas distintas del mismo dataset pueden predecir igual de bien con pocos genes en común: contexto para interpretar el Jaccard entre paneles |
| Estabilidad de la selección | Meinshausen N, Bühlmann P. *Stability selection.* Journal of the Royal Statistical Society, Series B, 2010. | Método para elegir variables estables bajo remuestreo |
| Recorte de lecturas | Liao Y, Shi W. *Read trimming is not required for mapping and quantification of RNA-seq reads at the gene level.* NAR Genomics and Bioinformatics, 2020. | Respaldo para la comparación de recortes (T0, T1, T4) |
| Recorte de lecturas | Williams CR, et al. *Trimming of sequence reads alters RNA-Seq gene expression estimates.* BMC Bioinformatics, 2016. | El recorte agresivo puede alterar las estimaciones de expresión |
| Guía de reporte | **TRIPOD+AI:** *TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods.* BMJ, 2024. *(Verificada.)* | Lista de chequeo para el modelo de predicción con machine learning; reemplaza al TRIPOD original (2015) |
| Guía de reporte | **STARD** (*Standards for Reporting Diagnostic Accuracy*). *(Versión y referencia a verificar.)* | Lista de chequeo para la capacidad diagnóstica del panel |
| Guía de reporte | **REMARK:** McShane LM, et al. *Reporting Recommendations for Tumor Marker Prognostic Studies.* 2005 (JCO, JNCI y otras). *(Verificada.)* | Pensada para marcadores pronósticos; útil para muestras, validación y la parte de supervivencia |

Detalle de las guías y cómo usarlas al escribir: `memoria/guias_reporte/guias_reporte.md`.

## 2. Búsquedas para PubMed

Campos: `[tiab]` = título y resumen; `[MeSH]` = vocabulario controlado; `[pt]` = tipo de publicación.

### 2.1 Paneles diagnósticos en adenocarcinoma, con validación externa
```
("Adenocarcinoma of Lung"[MeSH] OR "lung adenocarcinoma"[tiab])
AND ("gene signature"[tiab] OR "gene panel"[tiab] OR biomarker*[tiab])
AND ("RNA-seq"[tiab] OR "RNA sequencing"[tiab] OR transcriptom*[tiab])
AND (diagnos*[tiab] OR "tumor versus normal"[tiab] OR "adjacent normal"[tiab])
AND ("independent cohort"[tiab] OR "external validation"[tiab] OR "validation cohort"[tiab])
```

Variante con machine learning:
```
("lung adenocarcinoma"[tiab] OR "non-small cell lung"[tiab])
AND ("machine learning"[tiab] OR "random forest"[tiab] OR LASSO[tiab] OR "support vector"[tiab])
AND ("feature selection"[tiab] OR "gene selection"[tiab])
AND (TCGA[tiab] OR GEO[tiab])
```

### 2.2 Validación cruzada entre estudios
```
("cross-study validation"[tiab] OR "cross-cohort"[tiab] OR "between-study"[tiab]
 OR "independent datasets"[tiab])
AND ("gene expression"[tiab] OR transcriptom*[tiab])
AND (classifier*[tiab] OR signature*[tiab] OR "prediction model"[tiab])
```

### 2.3 Combinación de métodos de selección
```
("ensemble feature selection"[tiab] OR "consensus feature selection"[tiab]
 OR "feature selection"[tiab] AND (intersection[tiab] OR consensus[tiab] OR aggregat*[tiab]))
AND ("gene expression"[tiab] OR microarray[tiab] OR "RNA-seq"[tiab])
AND biomarker*[tiab]
```

### 2.4 Estabilidad y reproducibilidad de firmas génicas
```
("signature stability"[tiab] OR "stability selection"[tiab]
 OR ("gene signature*"[tiab] AND (stability[tiab] OR reproducib*[tiab] OR overlap[tiab])))
AND (cancer[tiab] OR tumor[tiab] OR tumour[tiab])
```

### 2.5 Sesgo de selección y validación cruzada
```
("selection bias"[tiab] OR "nested cross-validation"[tiab] OR "information leakage"[tiab]
 OR "data leakage"[tiab])
AND ("gene expression"[tiab] OR genomic*[tiab] OR "high-dimensional"[tiab])
AND (classif*[tiab] OR "feature selection"[tiab])
```

### 2.6 Efecto de lote y diferencias de procesamiento entre cohortes
```
("batch effect*"[tiab] OR "cross-platform"[tiab] OR "data harmonization"[tiab]
 OR "cohort effect"[tiab])
AND ("RNA-seq"[tiab] OR "gene expression"[tiab])
AND (classifier*[tiab] OR "prediction"[tiab] OR TCGA[tiab])
```

### 2.7 Recorte de lecturas en RNA-seq
```
(trimming[tiab] OR "read trimming"[tiab] OR "adapter trimming"[tiab] OR "quality trimming"[tiab])
AND ("RNA-seq"[tiab] OR "RNA sequencing"[tiab])
AND (quantification[tiab] OR "gene expression"[tiab] OR alignment[tiab])
```

### 2.8 Guías de reporte
**Documentos de las guías:** no hace falta buscarlos en PubMed; se descargan directamente de equator-network.org (STARD, TRIPOD+AI, REMARK), con su lista de chequeo y su documento de explicación y elaboración.

**Estudios que aplican las guías:** casi nunca las nombran en el título o el resumen, sino en la Metodología, por lo que una búsqueda con `[tiab]` no los encuentra. Hay que buscar en **texto completo**, en **PubMed Central (PMC)**:
```
"TRIPOD" AND "lung adenocarcinoma" AND ("gene signature" OR "gene panel")
```
Excepción: los estudios metodológicos que evalúan el cumplimiento de las guías sí las nombran en el resumen (útiles para la Discusión).

## 3. Búsquedas para Google Scholar

- `"lung adenocarcinoma" "gene signature" RNA-seq "external validation" machine learning`
- `"cross-study validation" gene expression classifier`
- `"ensemble feature selection" gene expression biomarker`
- `"gene signature" stability reproducibility cancer overlap`
- `"selection bias" "gene expression" classification cross-validation`
- `"read trimming" RNA-seq quantification gene level`

## 4. Criterios de búsqueda y selección

**Filtros:**
- Fecha: últimos 10 años, salvo los clásicos de la sección 1.
- Idioma: inglés y español.
- Para el estado del arte: agregar `AND (review[pt] OR systematic review[pt])`.
- Preferir *Free full text*, para poder subir los artículos al proyecto.

**Ajuste de las búsquedas:**
- Demasiados resultados: agregar términos del bloque central.
- Muy pocos resultados: quitar el último bloque.

**Criterios de inclusión (para la tabla de extracción):**
- Estudios de expresión génica (RNA-seq o microarrays) con selección de genes para clasificación o diagnóstico.
- Con al menos una cohorte de validación independiente, o con una discusión explícita de validación, estabilidad o sesgo de selección.
- Prioridad: adenocarcinoma de pulmón o cáncer de pulmón de células no pequeñas; luego, otros cánceres.

**Criterios de exclusión:**
- Solo análisis de supervivencia o pronóstico, sin componente de clasificación tumor vs. normal (salvo para la parte de validación clínica).
- Sin descripción reproducible de la selección de genes.

## 5. Tabla de extracción

Para cada artículo:

| Aspecto | Pregunta |
|---|---|
| Cohortes | ¿Cuántas, de dónde, cuántas muestras? ¿Cuál para descubrir y cuál para validar? |
| Procesamiento | ¿Desde FASTQ o desde conteos? ¿Cómo manejaron las diferencias entre cohortes (normalización, corrección de lote)? |
| Selección | ¿Qué métodos? ¿Combinaron varios? ¿Dentro de la validación cruzada o antes? |
| Tamaño del panel | ¿Cómo lo eligieron? ¿Cuántos genes quedaron? |
| Métricas | ¿Cuáles reportan? ¿Con intervalos de confianza? |
| Reproducibilidad | ¿Midieron estabilidad o superposición entre cohortes? |
| Validación funcional | ¿Enriquecimiento, supervivencia, bibliografía? |
| Guías de reporte | ¿Sigue alguna (TRIPOD, STARD, REMARK)? Criterio de calidad, no de búsqueda |

## 6. Artículos ya revisados

| Archivo | Referencia | Rol en el TFM |
|---|---|---|
| `salida_con_lineas.pdf` | Prodduturi et al., 2018, *BMC Medical Genomics* (PanMutsRx) | Fuente del dataset (Seo) y del preprocesamiento |
| `3.pdf` | Castillo-Secilla et al., 2021, *Computers in Biology and Medicine* (KnowSeq) | Esquema de análisis: genes diferenciales → selección → clasificadores → enriquecimiento |
| `6.pdf` | Lyu y Haque, 2018, ACM-BCB (CNN pan-cáncer) | Contraste: biomarcadores que reflejan el tejido de origen |
| `7.pdf` | Jin et al., 2021, *Bioinformatics* (ECMarker) | Modelo de validación funcional y clínica en TCGA |
| `TFM/bioengineering-10-00173-v2.pdf` | Alharbi F, Vakanski A. *Machine Learning Methods for Cancer Classification Using Gene Expression Data: A Review.* Bioengineering, 2023, 10:173 | Marco teórico de la selección de variables |
| (PMC9447897, leído en línea el 11/12) | Abdelwahab O, Awad N, Elserafy M, Badr E. *A feature selection-based framework to identify biomarkers for cancer diagnosis: a focus on lung adenocarcinoma.* PLoS One. 2022;17(9):e0269126 | Precedente directo del consenso de métodos de selección (tumor/normal, TCGA-LUAD, validación externa) |

### Ficha: Alharbi y Vakanski (2023)
- **Tipo:** revisión general (machine learning clásico y profundo para clasificación de cáncer con datos de expresión).
- **Sección útil:** 3 (*feature engineering*): métodos de **filtro** (univariados y multivariados, p. ej., mRMR), **envoltorio** (deterministas como RFE; aleatorizados como algoritmos genéticos), **integrados** (p. ej., LASSO, importancia en random forest) e **híbridos** (filtro previo + envoltorio; ensambles). Tabla 5: ventajas y desventajas de cada grupo. Citable en Introducción y Metodología.
- **Selección vs. extracción:** la PCA es extracción (crea variables nuevas, no usa etiquetas); para un panel interesa la selección.
- **Lectura crítica:** la tabla 4 compara precisiones (87–100 %) de estudios con datasets y problemas distintos, sin informar cómo se validó cada uno (selección dentro o fuera de la validación cruzada, cohorte externa). Precisiones de 99–100 % sugieren posible sesgo de selección. No trata la estabilidad de los genes seleccionados. La afirmación de que los integrados "en general rinden mejor" es una tendencia, no una regla.
- **Tabla de extracción:** cohortes, n/a; procesamiento, sección 2; selección, sección 3; tamaño del panel, métricas y reproducibilidad, no tratados de forma sistemática; guías de reporte, n/a.

### Ficha: Abdelwahab et al. (2022) — leído completo el 2026-12-11 (PMC9447897; acceso abierto, CC-BY)
- **Qué hacen:** TCGA-LUAD (conteos HTSeq), 495 tumores primarios y 54 normales **sin parear**; estandarización z por gen; partición 60/40 en entrenamiento y prueba. Tres métodos: información mutua seguida de SVM con incorporación sucesiva (19 genes), RFE con SVM lineal (76 genes) y random forest (1261 genes). **Consenso = genes que eligen los tres: 12** (casi todos bajan en el tumor: AGER, SFTPC, FABP4, CAVIN2, CLEC3B, ADRB2, …); 44 más elegidos por al menos dos. SVM con los 12: exactitud ~0,98, AUC ~0,99 (validación cruzada estratificada de 5 grupos); control con etiquetas al azar (exactitud balanceada ~0,52). Cohorte externa GSE81089 (36 tumores y 19 normales de LUAD). Confirman con DESeq2 que los 12 son diferenciales.
- **Coincidencias con el TFM:** combinar métodos de selección distintos en vez de uno; control con etiquetas permutadas; confirmación con expresión diferencial; cohorte externa.
- **Lectura crítica (de Claude; no lo dicen los autores):** (1) la estandarización se hace con todas las muestras antes de partir (fuga leve de información de la prueba al entrenamiento); (2) no queda claro que la selección se haya hecho solo con el 60 % de entrenamiento; (3) el AUC de 1,0 en la cohorte externa se informa "con validación cruzada de 5 grupos", lo que sugiere un modelo reajustado con esos datos y no aplicado fijo (no es validación externa en sentido estricto); (4) el texto nombra la cohorte externa como GSE81809 y como GSE81089 (inconsistencia); (5) diseño sin parear y desbalanceado (9:1): la especificidad es la métrica más baja (0,84–0,92); (6) el consenso por intersección estricta, sin elegir el tamaño del panel por validación cruzada.
- **Para la Discusión:** los 12 genes son marcadores de pulmón sano: un panel así separa "tejido pulmonar normal" de "no normal" y puede no ser específico de adenocarcinoma (ver la decisión del 15/11 sobre marcadores de pulmón sano y el análisis de errores).
- **Tabla de extracción:** cohortes, TCGA (descubrimiento) + GSE81089 (externa); procesamiento, conteos del GDC, z global, sin corrección de lote; selección, tres métodos + intersección, fuera de la validación cruzada (probable); tamaño, 12 por intersección; métricas, exactitud, sensibilidad, especificidad, exactitud balanceada, F1, AUC (con desvío entre grupos, sin IC); reproducibilidad, no medida; validación funcional, bibliografía por gen; guías de reporte, ninguna citada.

### Búsqueda en PubMed del 2026-12-11 (paneles diagnósticos de LUAD con validación externa)
- 5 consultas (variantes de §2.1, desde 2016). La consulta de §2.1 completa devolvió 0 resultados (demasiados bloques); variantes más cortas: 9, 7 y 3 resultados. La mayoría son genes sueltos pronósticos o de inmunoterapia, o paneles de miARN, lncRNA o metilación: fuera de los criterios de inclusión.
- Agregados a `memoria/bibliografia.md` (grupo F): Abdelwahab 2022 (leído), Wu X 2026 (Discov Oncol; GEO + TCGA juntados, 113 combinaciones de algoritmos, 4 genes; solo resumen) y Wu S 2025 (Drug Dev Res; entrenamiento en 4 conjuntos de GEO, validación en TCGA, AUC 0,893; solo resumen).
- Observación (muestra chica; redactar con prudencia): los trabajos encontrados juntan cohortes o validan en una sola; ninguno usa pares tumor/normal ni rota cohortes.
- Falta: Google Scholar (§3) y la búsqueda de validación entre estudios (§2.2).


### Ficha: Nygaard, Rødland y Hovig (2016) — leído completo el 2026-12-11 (PMC4679072)
- **Problema:** corregir el efecto de lote cuando los grupos están repartidos de forma desigual entre lotes. Modelo: valor = media + efecto del grupo + efecto del lote + error.
- **Advertencia 1 (centrar cada lote):** con desbalance, la media del lote contiene parte de la diferencia entre grupos; restarla achica diferencias reales y puede crear diferencias falsas (su figura 1c, con tres grupos). Con diseño balanceado, centrar quita la mayor parte de la varianza del lote y deja la de los grupos.
- **Advertencia 2 (corregir "preservando el grupo" y analizar después sin lote; ComBat o limma con el grupo como covariable):** el error de estimación del efecto de lote se aplica a todo el lote y, con desbalance, se confunde con el grupo; la prueba posterior usa el tamaño nominal en vez del efectivo (ν0 ≥ ν; iguales solo si la proporción de grupos es la misma en todos los lotes), y el F se infla por un factor que depende del desbalance, **no del tamaño de muestra**. Demostración con números al azar (p amontonados cerca de 0) y dos reanálisis (Towfic 2014: 2011 genes con ComBat contra 11 bloqueando por lote en limma; Johnson 2007: 1003 contra 377).
- **Recomendaciones:** (1) diseño balanceado; (2) incluir el lote en el modelo del análisis; (3) si se corrige igual, tratar los resultados como lista ordenada de candidatos y comparar con y sin covariable; describir siempre cómo se corrigió.
- **Para el TFM (lectura de Claude, 11/12):** (a) el centrado por cohorte de C1 y el centrado por paciente de elastic net quedan respaldados porque cada cohorte y cada paciente tienen 1:1 tumor/normal (solo pares); (b) los modelos de expresión diferencial siguen la recomendación 2 (`~ paciente + condición`; bloqueo por paciente en limma); con pares, ν = ν0 (TCGA: 25,5 y 25,5), así que desaparece la parte del problema que viene de la confusión lote–grupo, **pero no la de los grados de libertad** (lotes chicos y numerosos, que el artículo menciona de pasada): corregir por paciente y después probar sin el paciente en el modelo infla los p (simulación del 11/12: 17,4 % contra 5,1 %). [Corregido el 12/12: antes decía que con pares no había inflación posible.] (c) no se usa ComBat; (d) **riesgo**: si la cohorte de prueba incluye tumores sin par, deja de estar 50/50 y el centrado por su media corre las clases (pendiente en `diseno_analisis.md` §1).
- **Carta de respuesta (Towfic, Kusko, Zeskind 2016; PMC5379915; doi:10.1093/biostatistics/kxw031):** aceptan la premisa; sostienen que el reanálisis de Nygaard depende de cómo se tratan las réplicas técnicas y proponen modelos mixtos (réplica como efecto aleatorio). No cambia nada para el TFM: también modelan el lote en vez de corregir antes.

### Ficha: Bernau et al. (2014) — leído completo el 2026-12-11 (PMC4058929)
- **Qué proponen:** "validación entre estudios" (*cross-study validation*, esquema "dejar un estudio adentro"): entrenar en un estudio y validar en cada uno de los demás; matriz de resultados (fila = entrenamiento, columna = validación; diagonal = validación cruzada de 4 grupos) resumida por la media o la mediana fuera de la diagonal (recomiendan la mediana).
- **Datos:** 8 cohortes de cáncer de mama RE+ (microarreglos), supervivencia libre de metástasis (índice C); 6 algoritmos (lasso, ridge, CoxBoost, SuperPC, Unicox, Plusminus); simulaciones por remuestreo de estudios y pacientes.
- **Resultados:** la validación cruzada, aun bien hecha, da rendimientos más altos que la validación entre estudios (~0,65 contra ~0,55 en simulaciones; ~0,06 de índice C en los datos reales) y puede ordenar distinto los algoritmos; la validación entre estudios detecta estudios atípicos (2 de 8) que la validación cruzada no ve. Ridge y Plusminus entre los mejores; lasso entre los peores.
- **Para el TFM (lectura de Claude, 11/12):** respalda la rotación entre cohortes como medida principal del panel (nuestro esquema es "dejar una cohorte afuera": entrenar con dos, probar en la tercera); el AUC de A1 (dentro de cada cohorte, ~0,999) es optimista por diseño y conviene no interpretar diferencias en la cuarta decimal (observación pendiente sobre n*); el AUC de la cohorte que queda afuera es la estimación honesta.

### Búsqueda §2.2 en PubMed (2026-12-11)
- Consulta: `"cross-study validation"[tiab] AND (prediction[tiab] OR classifier*[tiab] OR signature*[tiab])`: 18 resultados. Útiles: Bernau 2014 (leído) y Patil y Parmigiani 2018 (PNAS; entrenar con varios estudios mejora la replicabilidad; solo resumen). Descartados: aplicaciones a otros problemas (asma, taxanos, miARN en colon), métodos de corrección (pSVA) y pares de genes (MetaKTSP, RXA), sin relación directa con el diseño.

## 7. Efectos técnicos confundidos con la condición y genes de una firma (búsqueda del 2026-11-16)

**Motivo:** rediseñar el marcado de genes del panel que podrían clasificar por algo técnico. Ninguno de los 12 artículos de `biblio1` y `biblio2` revisa los genes elegidos contra variables técnicas: los que tratan el tema corrigen antes (ComBat) o transforman los datos (binarización, estandarización por conjunto).

**Búsquedas para PubMed:**
```
("batch effect*"[tiab] OR "technical variation"[tiab] OR "unwanted variation"[tiab])
AND (confound*[tiab]) AND ("gene signature*"[tiab] OR classifier*[tiab] OR biomarker*[tiab])
AND ("RNA-seq"[tiab] OR "gene expression"[tiab])

("RNA degradation"[tiab] OR "RNA integrity"[tiab] OR "ischemi* time"[tiab] OR "sample processing"[tiab])
AND ("RNA-seq"[tiab] OR "gene expression"[tiab]) AND (bias[tiab] OR artifact*[tiab] OR "gene-specific"[tiab])

TCGA[tiab] AND ("batch effect*"[tiab] OR plate[tiab] OR "tissue source site"[tiab])
AND ("gene expression"[tiab] OR "RNA-seq"[tiab])

("variance partition*"[tiab] OR "variance decomposition"[tiab] OR "surrogate variable*"[tiab])
AND ("gene expression"[tiab] OR "RNA-seq"[tiab])
```

**Lista corta (verificada el 2026-11-16 en la fuente indicada):**

| Referencia | Qué dice | Para qué nos sirve | Verificación |
|---|---|---|---|
| Leek JT et al. *Tackling the widespread and critical impact of batch effects in high-throughput data.* Nat Rev Genet. 2010;11. doi:10.1038/nrg2825 | Los efectos de lote son comunes y llevan a conclusiones erróneas cuando se correlacionan con el resultado de interés. | Marco general del problema. | resumen (cbcb.umd.edu) |
| Nygaard V, et al. *Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses.* Biostatistics. 2016 | Si los grupos están desbalanceados entre lotes, corregir el lote sesga las diferencias entre grupos (en general, las achica); los métodos que preservan las diferencias (modelando grupo y lote a la vez) pueden dar confianza exagerada. | Respalda no corregir con ComBat cuando el lote está alineado con la condición. | título y parte del resumen (OmicsDI); falta leer las recomendaciones completas |
| Lauss M, et al. *Monitoring of Technical Variation in Quantitative High-Throughput Datasets.* Cancer Inform. 2013;12:193–201 | En TCGA, el lote sigue de cerca al sitio de origen, la fecha de envío y la placa; se asocia con los primeros ejes de la PCA en todos los tipos de datos. Proponen "Prince plots": regresión de los 10 primeros ejes contra cada anotación (p o R²), y gráficos de confusión entre anotaciones (Fisher/chi-cuadrado). | Precedente directo de nuestra vía 2 (ejes de la PCA contra variables) y de la vía 3 (variables contra la condición). Usan R²: confirma que es lo habitual. | texto completo (PMC) |
| Gallego Romero I, Pai AA, Tung J, Gilad Y. *RNA-seq: impact of RNA degradation on transcript quantification.* BMC Biol. 2014;12:42 | La degradación del ARN afecta a los genes de forma **no uniforme**; la normalización estándar no lo corrige. Proponen incluir la calidad del ARN (RIN) como covariable; funciona mejor cuando la calidad no está asociada con el efecto de interés. | Respalda vigilar las métricas de calidad gen por gen (no basta normalizar). | resumen (DSpace MIT) |
| Ferreira PG, et al. *The effects of death and post-mortem cold ischemia on human tissue transcriptomes.* Nat Commun. 2018;9:490 | El tiempo de isquemia cambia genes de forma específica de cada tejido; recomiendan registrar los tiempos y usarlos como covariable. | Contexto: el tumor y el normal de una cirugía pueden diferir en tiempo de isquemia (dato que no tenemos). | texto completo (CORE); no estudia muestras quirúrgicas |
| Caboux E, et al. *Impact of Delay to Cryopreservation on RNA Integrity and Genome-Wide Expression Profiles in Resected Tumor Samples.* PLoS One. 2013;8(11):e79826 | Muestras quirúrgicas, hasta 2 h de demora: en carcinoma de pulmón no hubo genes alterados significativamente; en hepatocarcinoma, 12 genes, algunos reportados como biomarcadores. Piden identificar los genes sensibles a la manipulación de cada tejido. | Pulmón parece poco sensible a demoras cortas; muestra que biomarcadores publicados pueden ser artefactos de manipulación. Estudio chico (3 tumores por tipo). | texto completo (PMC) |
| Dvinge H, et al. *Sample processing obscures cancer-specific alterations in leukemic transcriptomes.* PNAS. 2014 | El procesamiento de la muestra explica hasta el 40 % de las diferencias de expresión entre leucemia y normal. Proponen: identificar los genes que responden al procesamiento y excluirlos de las firmas; procesar los controles igual que los casos. | **El precedente más cercano a nuestro problema:** artefactos técnicos que se hacen pasar por diferencias tumor/normal, y un procedimiento para marcar genes sensibles. | resumen y recomendaciones (PMC) |

**Pendiente:** leer Nygaard (2016) completo; buscar trabajos que revisen los genes **ya elegidos** de una firma contra variables técnicas en diseños pareados tumor/normal.

### 7.1 Citas completas, pendientes de descarga y revisión (anotado el 2026-11-16)

| Estado | Cita |
|---|---|
| **Pendiente de descarga y revisión** | Dvinge H, Ries RE, Ilagan JO, Stirewalt DL, Meshinchi S, Bradley RK. Sample processing obscures cancer-specific alterations in leukemic transcriptomes. *Proc Natl Acad Sci U S A.* 2014;111(47):16802–16807. doi:10.1073/pnas.1413374111. PMID 25385641; PMCID PMC4250124. Revisar también el material suplementario (métodos estadísticos y umbrales no están en el texto principal). |
| **Pendiente de descarga y revisión** | Lauss M, Visne I, Kriegner A, Ringnér M, Jönsson G, Höglund M. Monitoring of Technical Variation in Quantitative High-Throughput Datasets. *Cancer Inform.* 2013;12:193–201. doi:10.4137/CIN.S12862. PMID 24092958; PMCID PMC3785384. Paquete de R: `swamp` (CRAN). |

**Lo leído hasta ahora (2026-11-16, texto en PMC):**
- **Lauss et al.:** "Prince plot": cada uno de los 10 primeros ejes de la PCA se regresa, por separado, sobre cada anotación; cada celda muestra el log10 del p (o el R²). "Gráfico de confusión": todas las anotaciones entre sí (Fisher o chi-cuadrado para categóricas; modelos lineales para numéricas). En TCGA, el lote se asoció con los primeros ejes en todos los tipos de datos, y siguió de cerca al sitio de origen, la fecha de envío y la placa; en LUAD (RNA-seq), con los ejes 2, 3 y 4. En colon, quitaron los ejes dominados por lo técnico y volvieron a revisar. Advierten que corregir puede achicar asociaciones reales cuando el lote está correlacionado con la variable biológica.
- **Dvinge et al.:** sangre de 4 donantes sanos dejada a temperatura ambiente de 0 a 48 h antes de procesar; identificaron genes y exones que cambian con el tiempo de espera; entre un tercio y hasta un 40 % de las diferencias publicadas entre leucemia y normal coincidían con esos cambios. Panel de 27 exones para ordenar muestras según cuánto esperaron (sin umbral numérico). Recomiendan: procesar rápido o en hielo; detectar y corregir; excluir los genes sensibles de las firmas; procesar los controles igual que los casos. Los tumores sólidos de TCGA mostraron poca coincidencia con estos cambios.

### 7.2 Resto de la lista corta: citas completas, pendientes de descarga y revisión (anotado el 2026-11-16)

PMID y PMCID confirmados con búsqueda web el 2026-11-16; volumen y páginas a confirmar al descargar.

| Estado | Cita |
|---|---|
| **Pendiente de descarga y revisión** | Leek JT, Scharpf RB, Bravo HC, Simcha D, Langmead B, Johnson WE, Geman D, Baggerly K, Irizarry RA. Tackling the widespread and critical impact of batch effects in high-throughput data. *Nat Rev Genet.* 2010;11(10):733–739. doi:10.1038/nrg2825. PMID 20838408; PMCID PMC3880143. |
| **Leído completo el 2026-12-11 (PMC4679072); carta de respuesta (PMC5379915) también leída. Ficha más abajo** | Nygaard V, Rødland EA, Hovig E. Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics.* 2016;17(1):29–39. doi:10.1093/biostatistics/kxv027. PMID 26272994; PMCID PMC4679072. Hay una carta de respuesta posterior (PMC5379915) a revisar junto con el artículo. |
| **Pendiente de descarga y revisión** | Gallego Romero I, Pai AA, Tung J, Gilad Y. RNA-seq: impact of RNA degradation on transcript quantification. *BMC Biol.* 2014;12:42. doi:10.1186/1741-7007-12-42. PMID 24885439; PMCID PMC4071332. |
| **Pendiente de descarga y revisión** | Ferreira PG, Muñoz-Aguirre M, Reverter F, et al. The effects of death and post-mortem cold ischemia on human tissue transcriptomes. *Nat Commun.* 2018;9(1):490. doi:10.1038/s41467-017-02772-x. PMID 29440659; PMCID PMC5811508. |
| **Pendiente de descarga y revisión** | Caboux E, Paciencia M, Durand G, et al. Impact of delay to cryopreservation on RNA integrity and genome-wide expression profiles in resected tumor samples. *PLoS One.* 2013;8(11):e79826. doi:10.1371/journal.pone.0079826. PMID 24278187; PMCID PMC3835918. |

### 7.3 Detección de muestras atípicas en la expresión (anotado el 2026-11-16)

| Estado | Cita | Para qué |
|---|---|---|
| Verificado (documento de métodos) | GTEx Consortium. Portal Analysis Methods, release v6p (2016-08-18). https://storage.googleapis.com/gtex-public-data/Portal_Analysis_Methods_v6p_08182016.pdf | d_i = correlación de cada muestra con el perfil mediano del tejido; excluye fuera de 1,5 × IQR; filtro de genes log > 1 en > 10 % de las muestras. No dice Pearson o Spearman. |
| Verificado (texto completo, PMC) | Kauffmann A, Gentleman R, Huber W. arrayQualityMetrics — a bioconductor package for quality assessment of microarray data. *Bioinformatics.* 2009;25(3):415–416. doi:10.1093/bioinformatics/btn647. PMCID PMC2639074. | Distancia entre arreglos = diferencia absoluta media; suma por arreglo; atípico fuera de los bigotes del diagrama de cajas. |
| **Pendiente de descarga y revisión** | Wright FA, Sullivan PF, Brooks AI, et al. Heritability and genomics of gene expression in peripheral blood. *Nat Genet.* 2014;46(5):430–437. doi:10.1038/ng.2951. PMCID PMC4012342. | Origen del estadístico que cita GTEx; ver si usa Pearson o Spearman. | **[24/11] Ya no bloquea: Pearson o Spearman se decidió sin él (Spearman principal). El texto principal (Online Methods) no dice cuál usa; la definición del estadístico D está en el Supplementary Note (Europe PMC, SD1: `NIHMS576016-supplement-1.pdf`), que no se pudo leer desde la sesión. Consulta opcional.**

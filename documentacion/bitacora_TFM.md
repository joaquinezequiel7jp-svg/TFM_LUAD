# Bitácora del TFM: pipeline RNA-seq para biomarcadores de adenocarcinoma de pulmón

Registro de decisiones y acciones, en orden cronológico. Sirve de base para la sección de Metodología y para el anexo de reproducibilidad.

---

## 2026-10-20: Preparación de datos (dataset de Seo et al. 2012)

### Fuentes
| Repositorio | Accesión | Uso |
|---|---|---|
| GEO | GSE40419 | Metadatos de muestras (tumor/normal, paciente, datos clínicos). Contiene solo las 164 muestras del paper. |
| ENA / SRA | ERP001058 (PRJEB2784) | Lecturas crudas (FASTQ). Contiene 168 corridas, incluidas algunas ajenas al paper. |

Archivos usados para el cruce (en `datos/metadatos/`): `GSE40419_series_matrix.txt` (GEO) y `filereport_read_run_PRJEB2784.tsv` (ENA, con la columna `experiment_accession`).

### Cruce GEO ↔ ENA
- Cada experimento de GEO (ERX) tiene exactamente una corrida (ERR) en ENA: **164/164 cruzadas**.
- Verificación independiente con los nombres de archivo originales de los autores (`LC_Cn_cRNA` = tumor, `LC_Cn_nRNA` = normal): **159 muestras verificadas, 0 discrepancias**; 5 sin ese patrón (LC_S1–S5, archivos `S52`–`S56`).
- Proceso completo documentado en `documentacion/identificacion_corridas_Seo.md` y reproducible con `scripts/identificar_corridas.py`.

### Diseño resultante
- **87 tumores y 77 normales**; **77 pares completos** (154 muestras) para la expresión diferencial pareada.
- 10 tumores sin normal (LC_C4, C6, C8, C13, C15, C23, C26, C27, C32, LC_S12): excluidos del análisis pareado; opcionales para entrenar clasificadores.
- Dos series de muestras: **C** (36 tumores / 27 pares) y **S** (51 tumores / 50 pares). Posible efecto de lote: el término `paciente` lo absorbe en la expresión diferencial pareada, pero hay que vigilarlo en PCA y clasificadores.
- Perfil clínico (87 tumores): estadio I = 55, II = 13, III = 13, IV = 4, sin dato = 2; 36 nunca fumadores; 53 hombres / 34 mujeres; edad 38–85 (media ~64).

### Corridas excluidas
| Corrida | Motivo |
|---|---|
| ERR058695 | Metástasis hepática del paciente AK55 (no es tumor primario de pulmón) |
| ERR164587, ERR164597, ERR164599 | Segundas librerías (`-2`) de LC_S6, S16, S17; GEO usa la librería `-1` |

### Pendiente
- LC_S1 a LC_S5 (ERR062334–338): sin FASTQ en ENA. Probar fasterq-dump desde NCBI; si falla, usar las resubidas ERR318891–895 (mismo número de bases, una por una).
- **Strandedness:** no figura en los metadatos de GEO ni de ENA. Hipótesis: sin hebra. Verificar empíricamente (ver resultados del piloto).

### Entregables generados
- `datos/diseno/diseno_corridas_Seo.tsv`: tabla de diseño (corrida, ERX, GSM, paciente, condición, serie, pareado, tanda, datos clínicos, FASTQ en ENA, archivo original).
- `datos/listas_corridas/`: una lista de corridas por tanda para fasterq-dump.
  - `piloto`: pares LC_C12 y LC_S40 (uno de cada serie), ~17 GB.
  - `tanda_01`–`tanda_07`: 10 pares cada una; `tanda_08`: 5 pares.
  - `opcional_sin_par`: los 10 tumores sin normal.
- Volumen total estimado: ~1.400 Gbases, ~1 TB de FASTQ comprimidos.

### Workflow de Galaxy
- `galaxy/workflows/LUAD_Seo_RNAseq_conteos_v2.ga`, adaptado del workflow de la actividad 42: fasterq-dump → FastQC (crudas) → Trimmomatic (TruSeq3-PE, SLIDINGWINDOW 4:20, MINLEN 36) → FastQC (recortadas) → HISAT2 (índice **hg38canon** del servidor) → featureCounts (GENCODE v36, exon/gene_id, fragmentos, ambos extremos, sin quiméricos, MAPQ ≥ 10) → MultiQC.
- Strandedness provisional: sin hebra (HISAT2 vacío, featureCounts 0).
- **Índice hg38canon en lugar de hg38:** el índice hg38 completo incluye contigs alternativos; las lecturas de genes con versiones alternativas se alinearían en varias posiciones (MAPQ bajo) y se perderían con el filtro MAPQ ≥ 10. hg38canon contiene solo los cromosomas canónicos.
- **SplitNCigarReads no se aplica antes del conteo:** featureCounts interpreta los saltos intrónicos (N en el CIGAR) de los alineamientos empalmados. SplitNCigarReads es exclusivo de la rama de llamada de variantes (GATK).
- Solo la salida **pareada** de Trimmomatic pasa al alineamiento; de todos modos featureCounts exige ambos extremos alineados.
- La versión 1 (la que corrió el piloto) está guardada en la cuenta de Galaxy; difiere de la 2 solo en que no marca el resumen de HISAT2 y el log de descarga como salidas finales.

---

## 2026-10-20: Gestión del almacenamiento en Galaxy (usegalaxy.org)

### Situación inicial
- Almacenamiento por defecto: 74,1 GB usados de 268,4 GB (27%).
- Almacenamiento *scratch* (temporal): 1,1 TB disponibles, sin uso.
- Un único historial: **"GSEA en Pleurotus (Xingyu2025)"** (actividad 42), de 74,1 GB.

### Limpieza realizada (con confirmación del usuario)
Borrado **permanente** (purga) en el historial de la actividad 42:

| HID | Elemento | Tipo |
|---|---|---|
| 45 | Pair-end data (fasterq-dump): FASTQ crudos | colección, 9 pares |
| 188 | Trimmomatic on collection 45: paired: FASTQ recortados | colección, 9 pares |
| 239 | HISAT2 on collection 188: aligned reads (BAM) | colección, 9 BAM |
| 236 | NCBI Genome Datasets: genome fasta | colección, 1 elemento |
| 238 | Genoma de *P. ostreatus* descomprimido (2 datasets) | datasets |

Además se purgaron **24 elementos** que estaban borrados pero seguían ocupando espacio.

Se conservaron (livianos y suficientes para rehacer el análisis en R): 44 lista SRA, 48 log de fasterq-dump, 67/68/166 FastQC, 186/187 MultiQC, 249 GTF, 250/251 conteos y resumen de featureCounts.

### Resultado
- Historial de la actividad 42: **74,1 GB → 130,6 MB**.
- Uso total de la cuenta tras recalcular: **130,6 MB (~0% de la cuota)**.
- Nota: Galaxy mostró inicialmente 36,2 GB de uso tras la purga; era un valor desactualizado que se corrigió al recalcular el uso de disco.

### Estrategia para el TFM
- Intermedios pesados (FASTQ y BAM) en el almacenamiento **temporal de 30 días**; conteos, resúmenes y reportes en el **permanente**.
- Ciclo por tanda: subir lista de ERR → correr workflow → verificar conteos y calidad → guardar lo liviano → purgar FASTQ crudos, recortados y BAM → siguiente lista. Las listas se conservan como registro.
- Considerar conservar BAM o FASTQ de unos pocos pares si se hace la extensión de variantes y fusiones.

---

## 2026-10-20: Prueba piloto en Galaxy

- Historial: **"TFM LUAD Seo - piloto"**, con almacenamiento preferido **30-day Storage at TACC** (`corral4-scratch`).
- Un primer intento de descarga separada con fasterq-dump se **canceló** para correr todo desde el workflow (evita descargar dos veces).
- Workflow **LUAD_Seo_RNAseq_conteos** importado a la cuenta (índice hg38canon), sin errores de importación.
- Entradas:
  - `piloto.txt`: ERR164561 y ERR164481 (tumor y normal de LC_C12, serie C); ERR164622 y ERR164537 (tumor y normal de LC_S40, serie S).
  - `gencode.v36.annotation.gtf`: subido por URL desde el FTP de GENCODE (release 36).
- Invocación `a9fe3f44a05ffc45` (resultados más abajo).
- Si el piloto confirma los parámetros, sus conteos (LC_C12, LC_S40) entran en la matriz final sin reprocesar.

---

## 2026-10-21: Decisión sobre la llamada de variantes

- **No se incluye en el workflow de expresión.** Se hará como workflow aparte, después de tener los conteos, sobre un subconjunto de pacientes.
- Motivos: requiere estructura pareada por paciente (tumor + normal juntos), otro alineador (STAR two-pass, más sensible a indels), y preprocesamiento GATK; en usegalaxy.org está Mutect2 (GATK 4.6.2) pero no se encontró SplitNCigarReads. Duplicaría cómputo y almacenamiento y pondría en riesgo el núcleo del TFM.
- Uso previsto: **validación del pipeline** (recuperar las mutaciones conocidas de Seo: EGFR, KRAS, EML4-ALK) con llamada somática pareada. Si se suman variantes al clasificador, deberán llamarse **por muestra** (las somáticas pareadas generan fuga de información) y agregarse a nivel de gen o hotspot.

---

## 2026-10-21: Automatización del procesamiento por tandas (Python + BioBlend)

### Decisiones
- **Un único workflow aplicado a varias listas** (una ejecución por lista), en lugar de un workflow con copias de los pasos: Galaxy ejecuta en paralelo todo lo que tiene sus entradas listas, así que las copias no correrían en secuencia, el pico de almacenamiento superaría la cuota temporal (~3 TB vs. 1,1 TB) y cualquier cambio de parámetro habría que replicarlo en cada copia.
- El bucle (lanzar lista *i*, esperar, verificar, limpiar, lanzar *i+1*) se hace **fuera de Galaxy**, con el script `scripts/procesar_tandas.py` (BioBlend).
- La automatización se usa una vez fijados los parámetros; durante la optimización se trabaja paso a paso.
- Al lanzar cada ejecución se indican dos almacenamientos: **intermedios → 30-day Storage** (`corral4-scratch`), **salidas finales → Permanent Storage** (`corral4`).
- El workflow (versión 2) marca como salidas finales: conteos, resumen de featureCounts, **resumen de HISAT2** y **log de descarga** (agregados en esta versión), y el reporte de MultiQC.
- Identificación de muestras: las columnas de la matriz de conteos son los códigos ERR (fasterq-dump nombra los elementos de la colección por corrida). Condición, paciente y serie se asocian en R desde `diseno_corridas_Seo.tsv`, con verificación de correspondencia.

### Qué hace el script, por tanda
1. Sube la lista al historial "TFM LUAD Seo - procesamiento" (y el GTF de GENCODE v36 si falta).
2. Lanza el workflow y espera a que terminen todos los trabajos.
3. Descarga las salidas finales a `resultados/<tanda>/`.
4. Verifica: todas las corridas de la lista tienen conteos; fragmentos asignados ≥ 50%; alineamiento global ≥ 70% (umbrales configurables). Escribe `verificacion.tsv`.
5. Si la verificación pasa, **purga** FASTQ crudos, FASTQ recortados y BAM. Si falla, no purga y se detiene.
6. Registra la ejecución en `resultados/registro_invocaciones.tsv`.
- `--unir` arma `resultados/matriz_conteos.tsv` (genes × corridas) con todas las tandas y verifica que no haya corridas duplicadas ni genes distintos entre tandas.
- `--conservar-intermedios` para las tandas con pacientes reservados para el análisis de variantes (y para el piloto, cuyos BAM se necesitan para verificar la strandedness).

### Validación del script
- Funciones de lectura, verificación y unión probadas con datos simulados en el formato de Galaxy (detecta corridas faltantes y muestras con baja asignación).
- Las llamadas a la API se verificaron contra el código fuente de BioBlend 1.9.0. En el piloto se confirmó que los pasos de la invocación exponen sus salidas en `outputs` y `output_collections`, como asume el script.

---

## 2026-10-21: Resultados del piloto

Invocación `a9fe3f44a05ffc45` completada; todos los trabajos en estado ok. Las muestras quedan identificadas por su ERR en todas las salidas.

| Corrida | Muestra | Pares crudos | Tras recorte | Perdido en recorte | Alineamiento global | Asignados (sobre pares alineables) | Útiles / crudos |
|---|---|---|---|---|---|---|---|
| ERR164481 | LC_C12 normal | 27,2 M | 21,2 M | 22% | 98,1% | 16,8 M (79%) | 62% |
| ERR164561 | LC_C12 tumor | 33,8 M | 15,5 M | 54% | 93,0% | 10,2 M (66%) | 30% |
| ERR164537 | LC_S40 normal | 28,1 M | 21,3 M | 24% | 97,9% | 16,5 M (78%) | 59% |
| ERR164622 | LC_S40 tumor | 33,7 M | 19,5 M | 42% | 96,9% | 13,6 M (70%) | 40% |

- Lecturas de 101 pb (crudas); 36–101 pb tras el recorte.
- **Los tumores pierden mucho más en el recorte que los normales** (42–54% vs. 22–24%). En el FastQC de las crudas, las lecturas reversas de los tumores fallan en calidad por secuencia, GC por secuencia y secuencias sobrerrepresentadas; las de los normales no. Con 2 pares no es concluyente (prueba de signos, p = 0,25), pero es una posible variable de confusión técnica.
- Además, en ambos pacientes el tumor tiene menos asignación a genes y más fragmentos fuera de exones anotados (*NoFeatures*: 13–15% vs. 8–10%).
- **MultiQC defectuoso:** FastQC nombra cada archivo por su posición en el par (`forward`/`reverse`), no por la corrida, y MultiQC mezcla las muestras (mismo problema que en la actividad 42). Solución prevista: *Flatten collection* antes de cada FastQC y un MultiQC separado para crudas y recortadas.
- **Strandedness:** con featureCounts en modo sin hebra (0) el porcentaje asignado no permite inferirla. Pendiente verificar con featureCounts en modos 1 y 2 (o RSeQC *infer_experiment*) sobre los BAM del piloto.

---

## 2026-10-21: Plan de trabajo aprobado

1. **Optimizar el recorte** (y verificaciones asociadas).
2. **Ajustar el workflow** (recorte elegido, *Flatten collection* para MultiQC, salidas de texto de FastQC como salidas finales) y el script de tandas (descarga de los `fastqc_data.txt`).
3. **Procesar todas las tandas.**
4. **Armar la tabla de covariables técnicas y la matriz de conteos.**
5. **Wilcoxon pareado** (tumor vs. normal) por covariable, con corrección FDR.
6. **PCA de la expresión** (VST de DESeq2, genes más variables) global y por condición, y **correlaciones de Spearman** entre covariables y componentes, por condición y con diferencias pareadas tumor − normal (FDR).
7. **Análisis de sensibilidad en DESeq2**: modelo con y sin las covariables que cumplan ambas condiciones (asociadas con la condición y con la expresión); comparar listas de genes diferenciales.

### Paso 1: optimización del recorte
- **Desglose:**
  - 1a. Etapa 1 ampliada: 2 pares del piloto + 6 sorteados, descarga + FastQC de las crudas (ver `documentacion/etapa1_ampliada.md`).
  - 1b. Correr T0 y T1 sobre los pares elegidos (típico y peor, según Q_cola de R2 del tumor).
  - 1c. Verificar strandedness: featureCounts en modos 1 y 2 sobre los BAM del piloto.
  - 1d. Tabla comparativa y decisión.
- **Objetivo:** maximizar fragmentos útiles / pares crudos en tumores y normales sin degradar la calidad de los conteos; reportar la diferencia tumor–normal en la pérdida (no es un objetivo en sí: si las librerías de los tumores son peores, parte de la diferencia persiste).
- **Configuraciones:**
  - T0: sin recorte (el alineador recorta extremos con *soft-clipping*).
  - T1: solo adaptadores (Trimmomatic ILLUMINACLIP + MINLEN:36). **Se corre sin umbral previo de adaptadores** (decisión del 2026-10-21).
  - T4: actual (ILLUMINACLIP + SLIDINGWINDOW:4:20 + MINLEN:36); ya corrida en el piloto.
  - Opcionales si hiciera falta: SLIDINGWINDOW:4:15, Trim Galore (recorte 3' tolerante a baches), fastp.
- **Por qué SLIDINGWINDOW es agresivo:** corta todo lo que sigue a la primera ventana de 4 bases con calidad media < Q20, aunque la calidad se recupere después.
- **Métricas:** útiles / crudos; alineamiento global y concordante único; *Singleton*; asignación a genes; diferencia tumor–normal en la pérdida; correlación de los conteos entre configuraciones y del log2FC tumor/normal por paciente; contenido de adaptadores.
- **Criterio de decisión: en debate.** Opciones: (A) no aceptar bajas en % alineado ni % asignado; (B) tolerancia acotada (p. ej. 2 puntos) si aumentan los fragmentos asignados; (C) más fragmentos asignados en números absolutos, sin aumento de discordantes, *Singleton* ni multimapeo, y concordancia de la expresión con la configuración actual (correlación ≥ 0,99, sin genes con cambios sistemáticos).
- **Regla general:** los parámetros se eligen por métricas de calidad, nunca por resultados de expresión diferencial.
- **Bibliografía a verificar:** Liao y Shi (2020, *NAR Genomics and Bioinformatics*): el recorte no es necesario para alinear y cuantificar RNA-seq a nivel de gen. Williams et al. (2016, *BMC Bioinformatics*): el recorte agresivo puede alterar las estimaciones de expresión. Verificar también si KnowSeq y Prodduturi recortan (por lo leído, no describen recorte).

### Verificaciones (no optimizaciones)
- Strandedness; largo de lectura por serie; tamaño de fragmentos; contenido de rRNA y secuencias sobrerrepresentadas; duplicados (solo describir).
- Se mantienen con valores estándar y se documentan: alineador (HISAT2), exclusión de multimapeo y de fragmentos ambiguos en featureCounts.

### Covariables técnicas (pasos 4–7)
- Candidatas: Q_cola, % lecturas de baja calidad, %GC, % duplicación, % sobrerrepresentadas, % adaptadores (FastQC crudas, R1 y R2); % perdido en el recorte; % alineado y concordante único (HISAT2); % asignado, *NoFeatures*, *MultiMapping* (featureCounts); tamaño de librería.
- Se usan métricas numéricas del `fastqc_data.txt`, no las alertas pass/warn/fail (varias fallan siempre en RNA-seq por diseño: contenido por base, duplicación, sobrerrepresentadas, GC por secuencia).
- Distancias, si se usan: euclídea sobre z-scores (no correlación), eliminando métricas redundantes.
- Solo importan las que varían dentro del par tumor–normal (lo constante por paciente lo absorbe el término `paciente`).
- Una covariable se incluye en el modelo solo si se asocia con la condición **y** con la expresión, y se evalúa con análisis de sensibilidad (riesgo de eliminar señal biológica si la covariable es en parte biológica, p. ej. *NoFeatures*).
- La correlación con PC1 global no es evidencia (PC1 ≈ tumor vs. normal): se evalúa dentro de cada condición o con diferencias pareadas.

---

## 2026-10-21: Etapa 1 ampliada (en curso)

- Sorteo de 6 pares con `scripts/sortear_pares.py` (semilla 20261021): LC_C19, LC_C25, LC_C28 (serie C); LC_S6, LC_S32, LC_S33 (serie S). Lista en `datos/listas_corridas/etapa1_ampliada.txt`.
- Métrica para elegir los pares de la optimización: **Q_cola de R2 del tumor** (control: % de lecturas con calidad media < 20).
- Detalle en `documentacion/etapa1_ampliada.md`.

---

## 2026-10-27: Diseño del análisis acordado

- **Producto:** panel de genes (tumor vs. normal) + medida de reproducibilidad del método de selección con su incertidumbre. Eje del trabajo: el título (descubrimiento de biomarcadores mediante un pipeline reproducible).
- **Validación cruzada entre estudios:** descubrir en Seo y testear en TCGA, y descubrir en TCGA (pares) y testear en Seo. Reemplaza la idea de partir TCGA (pocos normales).
- Dentro de cada cohorte: selección con varios métodos → intersección → elección del tamaño por validación cruzada de k grupos por paciente (con la selección repetida dentro de cada grupo) → panel final con la cohorte completa. El test en la otra cohorte se usa una sola vez.
- Métricas: AUC, sensibilidad, especificidad, accuracy balanceada, Brier (en lugar de MSE); tamaño y estabilidad del panel. Reproducibilidad: frecuencia de selección, Jaccard intra y entre cohortes con IC por *bootstrap*.
- TCGA vía conteos del GDC (FASTQ de acceso controlado); misma anotación GENCODE v36. La cohorte de punta a punta queda como opcional.
- Detalle en `documentacion/diseno_analisis.md`.
- Próximo: decidir HISAT2 vs. STAR; retomar la etapa 1 ampliada.

---

## 2026-10-28: Decisiones del preprocesamiento

- **Alineador: STAR** (en lugar de HISAT2). Razones: (1) **es el mismo alineador y modo de conteo del GDC** (procesamiento de TCGA, la otra cohorte de la validación cruzada entre estudios), lo que reduce el efecto técnico en la variabilidad entre los paneles seleccionados en cada cohorte; (2) **comodidad para verificar la strandedness**: `ReadsPerGene.out.tab` da los conteos sin hebra, hebra 1 y hebra 2 en una sola corrida; (3) detección de fusiones (STAR-Fusion) para la extensión. Implica rehacer el alineamiento del piloto. Nota: en los apuntes del máster (OMICAS 8) se cita un estudio de 2020 en el que HISAT2 tuvo menor tasa de error de mapeo; para conteos a nivel de gen las diferencias entre ambos suelen ser chicas.
- **Multimapeo, fragmentos ambiguos y duplicados:** se mantienen los valores por defecto de featureCounts (no contar multimapeos ni ambiguos; no eliminar duplicados). Limitación registrada en `memoria/notas_por_seccion.md` (Discusión).
- **Etapa 1 ampliada:** fasterq-dump completado (12 corridas, colección 96); *Flatten collection* (colección 148, nombres `ERR..._forward/_reverse`) y FastQC lanzados (colecciones 149 y 150).
- BLASTX para *frameshift*: descartado; STAR-Fusion informa si cada fusión es *in-frame* o *frameshift*, y los anotadores de variantes clasifican los indels.

### Parámetros del GDC (documentación "mRNA Analysis Pipeline", versión actual, DR32+)
- Fuente: https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline (copia HTML guardada por el usuario).
- **Índice:** GRCh38 + GENCODE v36, `--sjdbOverhang 100`.
- **Alineamiento STAR en dos pasadas** (`--twopassMode Basic`): `--outFilterMultimapNmax 20`, `--outFilterMismatchNmax 999`, `--outFilterMismatchNoverLmax 0.1`, `--outFilterType BySJout`, `--outFilterScoreMinOverLread 0.33`, `--outFilterMatchNminOverLread 0.33`, `--alignSJoverhangMin 8`, `--alignSJDBoverhangMin 1`, `--alignIntronMin 20`, `--alignIntronMax 1000000`, `--alignMatesGapMax 1000000`, `--alignSoftClipAtReferenceEnds Yes`, `--outFilterIntronMotifs None`, `--outSAMstrandField intronMotif`, `--limitSjdbInsertNsj 1200000`, `--quantMode TranscriptomeSAM GeneCounts`, `--outSAMunmapped Within`.
- **Quiméricos (para STAR-Fusion):** `--chimSegmentMin 15`, `--chimJunctionOverhangMin 15`, `--chimOutType Junctions SeparateSAMold WithinBAM SoftClip`, `--chimOutJunctionFormat 1`, `--chimMainSegmentMultNmax 1`.
- **Implicancias para el workflow:**
  1. El GDC **cuenta con STAR** (`--quantMode GeneCounts`), no con featureCounts ni HTSeq (desde DR32).
  2. **Todas las lecturas se tratan como no estrandadas** ("all RNA-Seq reads are treated as unstranded"): para comparar con TCGA se usa la columna *unstranded*.
  3. Las lecturas que caen en más de un gen no se cuentan (igual que featureCounts por defecto): la limitación de fragmentos ambiguos aplica también a TCGA.
  4. **El GDC no recorta antes de alinear** (solo FastQC y luego STAR con *soft-clipping*): T0 sería la configuración más coherente con TCGA. Considerarlo en la decisión del recorte.

### Strandedness: consecuencias de una configuración equivocada (cuadro de referencia)

| Librería real | Conteo configurado como | Consecuencia |
|---|---|---|
| Sin hebra | sin hebra (0) | Correcto |
| Sin hebra | con hebra (1 o 2) | Pierde ~50 % de los fragmentos |
| Con hebra | dirección equivocada | Pierde ~90 % de los fragmentos |
| Con hebra | sin hebra (0) | Cuenta casi todo, pero no distingue genes superpuestos en hebras opuestas (efecto menor) |

- El GDC está en el último caso si alguna librería de TCGA es con hebra. Si Seo resulta con hebra y se cuenta como sin hebra, quedamos en la misma situación que TCGA.
- Verificación: comparar asignados con 0, 1 y 2 (featureCounts) o las tres columnas de `ReadsPerGene.out.tab` de STAR, o RSeQC *infer_experiment*.

### Paso 1 actualizado (plan)
- **Corridas:** sobre los pares elegidos (típico y peor por Q_cola de R2 del tumor): FastQC → recorte (T0 / T1 / T4) → **STAR con los parámetros del GDC** → conteo con **STAR GeneCounts y featureCounts (modo 0) sobre el mismo BAM**.
- **No se corre la rama HISAT2** (alineador ya decidido).
- **Strandedness:** se verifica con las tres columnas de `ReadsPerGene.out.tab` (sin hebra, hebra 1, hebra 2), en la misma corrida. Es una verificación, no una optimización: no se cruza con las configuraciones de recorte.
- **Comparación featureCounts vs STAR GeneCounts:** % asignado sobre pares crudos, desglose de no asignados (*NoFeature*, *Ambiguous*, *MultiMapping*) y correlación de conteos por gen. Si la diferencia es mínima, se prefiere STAR GeneCounts por coherencia con TCGA.
- **Pérdida en cada etapa:** pares crudos → tras el recorte → mapeo único (`Log.final.out`) → asignados a genes. El denominador es siempre pares crudos.
- **En discusión:** optimizar el preprocesamiento o replicar el del GDC (T0 + STAR GeneCounts sin hebra).

- **¿El pipeline del GDC está optimizado?** No para cada conjunto de datos: es un pipeline de **armonización**, pensado para procesar igual miles de muestras de distintos centros, con parámetros estándar de STAR (tomados del ICGC/ENCODE). Prioriza la uniformidad, no el máximo rendimiento por muestra. Por eso **se mantiene la comparación STAR GeneCounts vs featureCounts** (decisión del usuario, 2026-10-28).

### Tercera cohorte (opción B del diseño): candidata
- **CPTAC-3 LUAD** (estudio inicial: Gillette et al., 2020, *Cell* 182:200–225; PMID 32649874). **Verificado en la API del GDC (2026-10-28)**, proyecto CPTAC-3, sitio *Bronchus and lung*, tipo *Adenomas and Adenocarcinomas*, datos *Gene Expression Quantification*:
  - 446 archivos, **todos de acceso abierto**, flujo **"STAR - Counts"** (el mismo pipeline que TCGA).
  - 230 casos con tumor (231 muestras) y 215 con normal; **215 pares tumor–normal**.
  - Raza informada: 108 asiáticos, 109 blancos, 5 negros, 8 otros o sin dato. Población intermedia entre Seo (coreanos) y TCGA (mayormente blancos).
  - Las cifras superan las del artículo de 2020 (~110 tumores): el proyecto se amplió después.
- Se evalúa si conviene; por ahora el diseño principal sigue siendo la opción A (estabilidad dentro de Seo; TCGA como test independiente).

### Diseño del análisis (tarde del 2026-10-28)
- **Regla para *K*:** cantidad de genes confirmados por Boruta en cada conjunto de datos (piso 20, techo 200); todos los métodos aportan sus primeros *K*.
- **Regla para *m*:** el menor número de métodos coincidentes con < 1 gen esperado por azar (binomial con *p* = *K*/*G*).
- **Propuesta en discusión:** dejar una cohorte afuera rotando (Seo, TCGA, CPTAC-3), con selección pareada y centrado por cohorte con las muestras pareadas para el clasificador final. Detalle en `documentacion/diseno_analisis.md`, sección 8.
- **Aprobado por el usuario:** el diseño de dejar una cohorte afuera rotando reemplaza la validación cruzada entre dos estudios (`diseno_analisis.md`, sección 8).

### RNA STAR en usegalaxy.org: correspondencia con los parámetros del GDC (revisado 2026-10-28)
- Herramienta: **RNA STAR 2.7.11b+galaxy1** (el GDC usa STAR 2.7.5c; diferencia de versión menor, a documentar).
- **Índice:** no hay un índice humano con anotación incluida. Opción equivalente: índice incorporado **hg38canon** (sin contigs alternativos, como GRCh38.d1.vd1) + **GTF de GENCODE v36 del historial** insertado al alinear (`without-gtf-with-gtf`), con `sjdbOverhang 100` (valor por defecto en Galaxy, igual al del GDC). El GDC además incluye secuencias señuelo y virales (d1.vd1).
- **Disponibles en el formulario:**
  - Dos pasadas: `twopass = Basic`.
  - Conteo: `quantMode = TranscriptomeSAM GeneCounts` (o solo `GeneCounts`).
  - Filtros (`filter.output_params2 = yes`): `outFilterType BySJout`, `outFilterMultimapNmax 20`, `outFilterMismatchNmax 999`, `outFilterMismatchNoverLmax 0.1`, `outFilterScoreMinOverLread 0.33`, `outFilterMatchNminOverLread 0.33`.
  - Alineamiento (`algo.params = full`): `alignIntronMin 20`, `alignIntronMax 1000000`, `alignMatesGapMax 1000000`, `alignSJoverhangMin 8`, `alignSJDBoverhangMin 1`; `limitSjdbInsertNsj 1200000`.
  - Quiméricos: `chimOutType` (Junctions / WithinBAM SoftClip), `chimSegmentMin 15`, `chimJunctionOverhangMin 15`, `chimMainSegmentMultNmax 1`.
  - Atributos SAM: NH HI AS nM NM ch.
- **No expuestos (o no hace falta):** `alignSoftClipAtReferenceEnds Yes` y `outFilterIntronMotifs None` son los valores por defecto de STAR; `outSAMstrandField intronMotif` solo agrega una etiqueta para ensambladores (no afecta los conteos); `chimOutJunctionFormat 1` solo cambia el formato del archivo de uniones. A verificar al armar el workflow: si `chimOutType` admite varias opciones a la vez.

## 2026-10-28 (noche): Calidad de la etapa 1 ampliada

- Scripts nuevos: `descargar_coleccion_galaxy.py` (descarga colecciones por HID con BioBlend), `extraer_metricas_fastqc.py` (métricas de FastQC y elección de pares) y `resumir_calidad_fastqc.py` (resumen estadístico). Entorno de conda `tfm_luad` con BioBlend y `GALAXY_API_KEY`.
- Resultado (8 pares): la **serie** separa la calidad de la cola de R2 (C mala en tumores **y** normales; S buena); tumores R2 C vs. S, p = 0,029. Tumor vs. normal: Q_cola sin diferencia (p = 1,00), pero % de lecturas con calidad media < 20 mayor en tumores (+16 puntos, p = 0,023).
- La regla del "típico" global empató (LC_C25 / LC_S40); con n par la mediana siempre empata entre los dos valores centrales. Propuesta en discusión: elegir peor de C, típico de C y típico de S, con desempate explícito. Detalle en `documentacion/etapa1_ampliada.md`.
- Partición de la varianza por gen (condición, cohorte, paciente) aprobada como análisis descriptivo: `diseno_analisis.md`, sección 12.
- **Aprobado:** pares para la comparación de recortes elegidos por serie, con desempate por menor Q_cola: **LC_C28** (peor de C), **LC_C19** (típico de C) y **LC_S6** (típico de S). Detalle en `etapa1_ampliada.md`.

### Workflow de comparación de recortes (subido a Galaxy el 2026-10-28)
- Archivo: `galaxy/workflows/LUAD_Seo_comparacion_recortes_v1.ga`. En usegalaxy.org: **LUAD_Seo_comparacion_recortes_v1** (id 947bf026c3010bfc). Importado y verificado por la API: sin errores en ningún paso; parámetros de STAR comprobados.
- **Entradas:** `pares_FASTQ` (colección list:paired con los FASTQ crudos) y `gencode_v36.gtf`.
- **Ramas:**
  - T0: FASTQ crudos → STAR.
  - T1: Trimmomatic (ILLUMINACLIP TruSeq3-PE 2:30:10:8:true + MINLEN:36) → STAR.
  - T4: Trimmomatic (ILLUMINACLIP + SLIDINGWINDOW:4:20 + MINLEN:36, como en v2) → STAR.
  - En cada rama: STAR (parámetros del GDC; índice hg38canon + GTF v36 al vuelo, sjdbOverhang 100; dos pasadas; GeneCounts) → featureCounts sobre el BAM de STAR (misma configuración que v2: exon/gene_id, PE_fragments, ambos extremos, sin quiméricos, MAPQ ≥ 10, sin hebra) → MultiQC (log y GeneCounts de STAR + resumen de featureCounts). Un MultiQC por rama para que no se mezclen las muestras de igual nombre.
- **Salidas marcadas:** `star_log_T*` (Log.final.out), `star_genecounts_T*` (ReadsPerGene.out.tab: sin hebra, hebra 1 y hebra 2), `star_quimericos_T*`, `fc_conteos_T*`, `fc_resumen_T*`, `multiqc_T*`.
- **Diferencias con el GDC:** STAR 2.7.11b (GDC 2.7.5c); genoma hg38canon (GDC GRCh38.d1.vd1, con señuelos y virus); `chimOutType Junctions` solo (GDC agrega WithinBAM SoftClip); `chimMultimapNmax 1` (Galaxy exige ≥ 1; el GDC usa el valor por defecto 0, detección quimérica "antigua"). Las diferencias en quiméricos no afectan los conteos por gen.
- **Lanzado el 2026-11-03** en el historial "TFM LUAD Seo - piloto":
  - Lista de corridas subida como `comparacion_recortes_corridas.txt` (HID 199): ERR164577, ERR164492, ERR164568, ERR164486, ERR164586, ERR164505.
  - *Filter collection* (remove_if_absent) sobre la colección 96 → colección **200** "comparacion_recortes_FASTQ (LC_C28, LC_C19, LC_S6)" (6 muestras list:paired; no duplica archivos). La 201 contiene las 6 descartadas.
  - Invocación **bb7b0b4a0228886a** con la colección 200 y el GTF (HID 6); intermedios en almacenamiento temporal (corral4-scratch) y salidas marcadas en permanente (corral4). Se usó `allow_tool_state_corrections` (Galaxy completa con valores por defecto parámetros no especificados de STAR: outWigStrand, outBAMsortingBinsN, winAnchorMultimapNmax).
  - Estado inicial: programada; Trimmomatic corriendo.

## 2026-11-05: Comparación de recortes y cohortes externas

- **Galaxy:** 3 de los 18 STAR fallaron con "Remote job server indicated a problem running or monitoring this job" (falla de infraestructura durante la caída de usegalaxy.org del 4/11; sin código de salida ni mensaje de STAR): ERR164486 en dos ramas recortadas y ERR164492 en una. Relanzados el 5/11 con `rerun_remap_job_id` (reemplaza las salidas y debe reanudar los featureCounts y MultiQC en pausa).
- **Script `scripts/descargar_gdc.py`:** descarga de la API pública del GDC los conteos "STAR - Counts" y los datos clínicos de TCGA-LUAD y CPTAC-3 (adenocarcinoma de pulmón); arma por proyecto la tabla de diseño (condición según sample_type, pareado, duplicados, clínica), la matriz de conteos (columna *unstranded*, la que usa el GDC), la anotación de genes y un resumen de STAR (N_* y sumas por columna de hebra, para verificar la strandedness). Verifica MD5 y retoma descargas. Probado con una API simulada; formato real de los archivos verificado.
- **Consulta del GDC (2026-11-05), "STAR - Counts", acceso abierto:** 998 archivos, ~4,2 GB.
  - TCGA-LUAD: 496 Primary Tumor, 54 Solid Tissue Normal, 2 Recurrent Tumor.
  - CPTAC-3 LUAD: 228 Primary Tumor, 215 Solid Tissue Normal, 3 Metastatic. 63 archivos de CPTAC corresponden a alícuotas formados por varias muestras del mismo tipo (el script las lista).
  - En el archivo de ejemplo de CPTAC, stranded_first ≈ 0 y stranded_second = unstranded: librería con hebra (reversa). El GDC usa la columna *unstranded* para todas.
- **Descarga del GDC reescrita en R (`scripts/descargar_gdc.R`)** a pedido del usuario, por coherencia con el análisis (R/DESeq2) y porque es la forma habitual en los artículos. Usa TCGAbiolinks (`GDCquery`, `GDCdownload`) para buscar y bajar los archivos; consulta directa a la API (httr + jsonlite) para la lista de casos de adenocarcinoma de pulmón (CPTAC-3 incluye muchos cánceres y `GDCquery` no filtra por sitio ni enfermedad) y para la clínica (eligiendo el diagnóstico de adenocarcinoma de pulmón); la matriz se arma leyendo los archivos con data.table en lugar de `GDCprepare` (que consulta biomaRt y trata de forma especial las alícuotas de CPTAC). Verifica MD5; guarda también un `.rds` y `sessionInfo`. Argumentos y estructura de carpetas verificados contra el código fuente de TCGAbiolinks 2.37.1; **no probado todavía** (R no disponible en el entorno de Claude). El script de Python queda como referencia.
- **Códigos de tipo de muestra de TCGA** (posiciones 14–15 del código de barras): 01 = Primary Solid Tumor, 11 = Solid Tissue Normal (01–09 tumores, 10–19 normales). Fuente: tabla "Sample Type Codes" del GDC y página "TCGA Barcode" de la documentación del GDC. El script no depende del código de barras: usa el campo `sample_type` de la API.

- **Revisión de los datos del GDC con ejemplos reales (2026-11-05):**
  - CPTAC-3 tiene 2968 archivos "STAR - Counts" de muchos órganos (pulmón 652, riñón 521, útero 493, páncreas, piel, cerebro, …); en pulmón hay además carcinomas escamosos (206). Por eso se filtra por sitio **y** por tipo de enfermedad antes de descargar.
  - TCGA-LUAD (543 casos de adenocarcinoma de pulmón): 232 casos tienen más de un registro de diagnóstico (hasta 6). Ejemplo TCGA-44-3918: el diagnóstico primario (pulmón, estadio IA, edad 22 236 días) y dos registros posteriores (edad 22 747 días, sin órgano). Ejemplo TCGA-44-6146: un registro posterior aparece **antes** que el primario en la lista, y hay un registro de próstata. El GDC marca el primario con `diagnosis_is_primary_disease = TRUE` (480 de los 543 casos; 63 sin registros de diagnóstico). CPTAC: un diagnóstico por caso (228 marcados como primarios).
  - `descargar_gdc.R` actualizado: elige primero el diagnóstico con `diagnosis_is_primary_disease = TRUE`, y agrega las columnas `n_diagnosticos`, `criterio_diagnostico` e `is_ffpe`.
  - Duplicados reales en TCGA: TCGA-44-3918 tiene 3 archivos de tumor (muestras 01A y 01B; alícuotas de las placas 1107, A277 y A278) y TCGA-44-6146, 3 de tumor y 1 normal. Las placas A277/A278 corresponden a un re-secuenciado (posiblemente muestras FFPE; verificar con `is_ffpe`). Definir regla para elegir un archivo por paciente y condición.

## 2026-11-06: Comparación de recortes (Galaxy)
- Estado: Trimmomatic 12/12; STAR 5 terminados, 4 corriendo, 4 en espera, 3 relanzados (5/11) en espera.
- 2 fallas nuevas de STAR (5/11, 16:35), mismo mensaje de infraestructura ("Remote job server indicated a problem…"): T0 de ERR164486 y T0 de ERR164568. No se relacionan con el tamaño de las muestras (fallaron muestras de 31–40 M lecturas; terminaron otras de 53–58 M); se agrupan en el tiempo → problemas del servidor. Relanzadas el 6/11 con `rerun_remap_job_id` (parámetros verificados: hg38canon, dos pasadas).
- usegalaxy.org corre ~4 trabajos a la vez por usuario y cada STAR (dos pasadas, GTF insertado al vuelo) tarda muchas horas: fin estimado entre el 8 y el 9/11.

### Puesta a punto de R y primera corrida de `descargar_gdc.R` (2026-11-06)
- **R del usuario:** R 4.5.3 instalado en `C:\Program Files\R\R-4.5.3` (fuera de conda; el entorno `tfm_luad` es solo para Python). Bibliotecas: la personal (`C:\Users\joaquin\AppData\Local\R\win-library\4.5`) y la del sistema (no se puede escribir sin permisos de administrador; no hace falta).
- **Inconvenientes y soluciones:**
  1. Aviso "Rtools is required": se ignora; se instalan versiones ya compiladas (`options(install.packages.compile.from.source = 'never')`).
  2. `jsonlite` no se pudo reemplazar ("Permission denied"): estaba cargado en la sesión de RStudio abierta. Solución: reiniciar R (o cerrar RStudio) antes de instalar o actualizar.
  3. TCGAbiolinks no cargaba: "namespace 'rlang' 1.2.0 is already loaded, but >= 1.3.0 is required" (al instalarlo se respondió "none" a actualizar dependencias). Solución, con RStudio cerrado: `Rscript -e "options(install.packages.compile.from.source='never'); update.packages(ask=FALSE, repos='https://cran.rstudio.com')"`. Actualizó 41 paquetes de la biblioteca personal (rlang 1.3.0); el error final sobre la biblioteca del sistema ("is not writable") no afecta.
  4. "Rscript no se reconoce": R no está en el PATH. Se usa la ruta completa: `"C:/PROGRA~1/R/R-45~1.3/bin/x64/Rscript.exe"` (obtenida con `file.path(R.home("bin"), "Rscript.exe")`).
  5. Versiones verificadas: TCGAbiolinks 2.38.0, rlang 1.3.0.
  6. **Error "lexical error: invalid char in json text … <?xml"**: la API del GDC respondió en XML porque `httr`, por defecto, anuncia que acepta también XML. Corrección en `pedir()`: `format = "JSON"` en el cuerpo y encabezado `accept_json()`.
  7. La primera corrección no llegó a la carpeta del usuario (el archivo local seguía siendo la versión anterior); se reenvió y se verificó el contenido del archivo en la PC antes de volver a correr.
- **Revisión de la sincronización con la carpeta del usuario (2026-11-06):** al comparar tamaños y contenido, varios envíos anteriores de Claude a la PC no se habían aplicado aunque el envío informó éxito: `conceptos_explicados.md` (sección 13), `memoria/notas_por_seccion.md` (objetivos, criterios y datos crudos del 3/11), `etapa1_ampliada.md` (decisión de pares del 28/10), además de esta bitácora y el README. Se reenviaron y se verificó tamaño y contenido en la PC. Además, `diseno_analisis.md` en la PC tenía una sección nueva (13, "Variables clínicas: análisis exploratorio y robustez del panel") escrita desde otra conversación; se adoptó esa versión como vigente.
- **Lección:** después de cada envío, verificar tamaño o contenido del archivo en la PC; y evitar trabajar sobre los mismos archivos desde dos conversaciones a la vez (una puede pisar los cambios de la otra).
- **Ubicación de las salidas:** `TFM\datos_gdc` (raíz del TFM, fuera de `TFM_LUAD`, que es lo que va a GitHub). Sigue dentro de MEGAsync: la descarga completa (~4,2 GB) se sincronizará salvo que se excluya la carpeta en MEGAsync.

### Primera corrida de la descarga del GDC y cambio de enfoque (2026-11-06)
- **TCGA-LUAD con TCGAbiolinks: funcionó** (`--solo-metadatos`): 543 casos de adenocarcinoma de pulmón; 552 archivos (496 tumor, 54 normal, 2 "otro" = recidivas); 475 pacientes con tumor, 54 con normal, **53 pares** (un paciente tiene normal sin tumor; antes se había estimado ~58); 32 archivos en duplicado.
- **CPTAC-3 con TCGAbiolinks: falló dentro de `GDCquery`** ("objeto 'sample_type' no encontrado"): trae todos los archivos del proyecto (2968, de muchos cánceres) y algunos no tienen el campo `sample_type`; el error ocurre antes de poder filtrar.
- **Decisión (aprobada por el usuario):** reescribir `descargar_gdc.R` **sin TCGAbiolinks**, con consultas directas a la API del GDC (httr + jsonlite) para las dos cohortes: el filtro por órgano y enfermedad va en la misma consulta de archivos (`cases.primary_site`, `cases.disease_type`), la descarga es por lotes (POST /data → .tar.gz → `utils::untar`) con verificación MD5, y los archivos quedan en `<salida>/archivos/<proyecto>/<file_id>.tsv`. Mismo procedimiento para ambas cohortes; cada paso explícito. Para la memoria: se intentó TCGAbiolinks y se descartó por esta falla con CPTAC-3.
- Consulta equivalente verificada en la API (2026-11-06): TCGA-LUAD 552 archivos (igual que TCGAbiolinks), CPTAC-3 446; ningún archivo sin `sample_type`.
- **FFPE:** según el campo `is_ffpe` del GDC, **ninguna** muestra de estos archivos es FFPE (0 de 552 y 0 de 446). Los duplicados de las placas A277/A278 en TCGA son re-secuenciados, pero no de FFPE (corrige la hipótesis anterior). La regla para elegir un archivo por paciente y condición sigue pendiente.

- **Prueba con el script nuevo (solo metadatos, 2026-11-06): funcionó para las dos cohortes.**
  - TCGA-LUAD: 543 casos; 552 archivos (496 tumor, 54 normal, 2 otro); 475 pacientes con tumor, 54 con normal, **53 pares**; 32 archivos en duplicado. Mismo resultado que con TCGAbiolinks.
  - CPTAC-3: 230 casos; 446 archivos (228 tumor, 215 normal, 3 otro = metástasis); 228 pacientes con tumor, 215 con normal, **215 pares**; 2 archivos en duplicado (no son de tumor ni de normal: un paciente con 2 archivos de "otro"). Resuelve la duda de "231 muestras de tumor en 230 casos": eran 228 tumores primarios + 3 metástasis.
- **Descarga completa del GDC (2026-11-06): exitosa.** TCGA-LUAD 552 archivos y CPTAC-3 446, todos con MD5 verificado; matrices de 60 660 genes × 552 y × 446. Salidas en `TFM/datos_gdc` (fuera del repositorio). R 4.5.3 (Windows 11).
- **Control de calidad descriptivo** (`resumen_star_*.tsv`, `diseno_*.tsv`):
  - **Strandedness** (fracción stranded_second / (first + second)): CPTAC-3, **todas las librerías con hebra reversa** (0,90–0,95). TCGA-LUAD: 529 sin hebra (~0,50), 22 con hebra reversa y 1 intermedia (0,88). **Los 22 archivos de las placas A277/A278 son los re-secuenciados con hebra** (21 reversa + 1 intermedia), todos duplicados; hay 1 archivo más con hebra fuera de esas placas (no duplicado). El GDC usa la columna *unstranded* para todos, así que los conteos son comparables en ese sentido, pero el protocolo de librería difiere.
  - Lecturas asignadas a genes: TCGA 8,6–103,7 M (mediana 43,1); CPTAC 20,2–53,6 M (mediana 36,2).
  - Diagnóstico: TCGA 552/552 por `diagnosis_is_primary_disease`; CPTAC 443 por esa marca y 3 por "adenocarcinoma_pulmon".
  - Tumores: TCGA 272 mujeres / 224 varones, 71 nunca fumadores; CPTAC 83 mujeres / 145 varones, 88 nunca fumadores.
  - **Duplicados de TCGA: 11 pacientes con 2–3 archivos de tumor** (32 archivos): las alícuotas de las placas A277/A278 (re-secuenciado con hebra) más, en 10 de ellos, la alícuota original (p. ej., placa 0946). Un paciente (TCGA-44-3917) solo tiene A277 y A278. CPTAC: sin duplicados de tumor ni normal.
  - **Propuesta de regla (pendiente de decisión):** por paciente y condición, quedarse con la alícuota que **no** sea de las placas A277/A278 (protocolo original, sin hebra, como el resto de la cohorte); si solo hay A277/A278, la de la muestra 01A.

- **Script de inspección `scripts/inspeccionar_gdc.R` (2026-11-06, pedido del usuario):** reproduce por código todos los chequeos que antes se hicieron a mano, sin filtrar nada: muestras "otro", duplicados (con placa, hebra y lecturas), pares, faltantes clínicos (NA, vacío, "not reported", "unknown", "not documented"), categorías clínicas, strandedness, tamaño de librería, chequeos de la matriz y anotación de genes. Las decisiones de preprocesamiento se toman después, a partir de sus informes.
- **Muestras "otro":** TCGA-50-5066 y TCGA-50-5946 = *Recurrent Tumor* (código 02: el tumor volvió tras el tratamiento); CPTAC C243909 (2 alícuotas) y C266664 = *Metastatic*. Se excluyen: la pregunta es tumor primario vs normal.
- **Anotación GENCODE v36:** 60 660 genes; 44 con sufijo `_PAR_Y`; protein_coding 19 962, lncRNA 16 901, processed_pseudogene 10 167; 59 427 nombres únicos (hay nombres repetidos en varios gene_id → trabajar con gene_id).
- **Filtrar genes por loadings de PCA:** se descarta como filtro para el modelado (la PCA ordena por varianza, no por discriminación, y es inestable); se puede usar para gráficos exploratorios. **PCA como control de calidad:** sirve para detectar muestras fuera de lugar; solo se excluyen por criterios declarados antes de mirar el desempeño.

- **Criterio general para los scripts (decisión del usuario, 2026-11-06):** la verificación no se hace "a mano", sino por código, en dos niveles:
  1. **Validación de entradas** dentro de cada script: comprueba archivos, columnas, identificadores y orden; si algo no cuadra, se detiene con un mensaje claro.
  2. **Prueba con datos inventados** (`scripts/pruebas/`): datos chicos con problemas conocidos de antemano (**control positivo**: el script debe detectarlos todos), entradas mal formadas (debe detenerse) y datos limpios (**control negativo**: no debe reportar nada). Así, cuando con los datos reales el script informa "0 problemas", se le puede creer. Correrlo con los datos reales dice qué problemas tienen *esos* datos; la prueba dice que el detector funciona.
  - Primera aplicación: `inspeccionar_gdc.R` (validación agregada) y `scripts/pruebas/probar_inspeccionar_gdc.R` (escenarios A–D).

- **Capas 1 y 2 del control de calidad (2026-11-06):** `scripts/control_calidad_gdc.R` con reglas en `scripts/reglas/` (paquete `validate` 1.1.7, instalado por el usuario) y prueba `scripts/pruebas/probar_control_calidad_gdc.R`. La prueba exige que las fallas detectadas sean **exactamente** las 14 introducidas (sensibilidad y sin falsos positivos), más la detención ante entradas mal formadas y 0 fallas con datos limpios. `inspeccionar_gdc.R` queda como informe descriptivo (tablas de duplicados, hebra, lecturas). Capas 3 y 4 (coherencia biológica, PCA) para después, sobre la matriz normalizada.
- **Fuente de cada regla (2026-11-06, aprobado):** las 35 reglas llevan `meta: fuente / referencia`; el script se detiene si alguna no la tiene (escenario E de la prueba). El tope de edad se ajustó de 100 a **90**, con fuente: el GDC muestra a los mayores de 89 años como 90 (HIPAA; https://gdc.cancer.gov/content/i-only-see-patients-ages-90-years-or-less-gdc-why). El procedimiento para reglas nuevas quedó en `diseno_analisis.md` §14.1.
- **Prueba de `control_calidad_gdc.R` (2026-11-06): 28 OK, 0 FALLA** (R 4.5.3, validate 1.1.7). La primera corrida encontró un error real del script: el argumento `md5` chocaba con la columna `md5` del diseño dentro de `data.table` (las columnas tienen prioridad sobre las variables); se renombró a `calcular_md5`. Ejemplo de por qué la prueba es necesaria.
- **Control de calidad con datos reales, capas 1 y 2 (2026-11-06):**
  - **Capa 2:** las 30 reglas de archivos se cumplen en TCGA-LUAD (552) y en CPTAC-3 (446), y las 5 de genes también. No hay archivos sobrantes, el orden de la matriz es igual al del diseño, las filas coinciden con los genes y todos los MD5 son correctos.
  - **Capa 1, faltantes** (contados por archivo, no por paciente):
    - Hay dos códigos distintos para lo mismo: "not reported" y "Unknown". En el preprocesamiento hay que unificarlos a NA.
    - Edad NA: TCGA 35, CPTAC 9. Edad máxima 88,8, dentro del tope de 90.
    - Estadio vacío: TCGA 9; CPTAC 3 vacíos y 6 "not reported".
    - Etnia faltante: TCGA 135, CPTAC 311. Paquetes-año NA: TCGA 183, CPTAC 230.
    - Estado vital "Not Reported": CPTAC 43.
  - **Capa 1, hallazgo técnico:**
    - Fracción de lecturas sin gen (N_noFeature / (N_noFeature + asignadas)): TCGA mediana 0,054; CPTAC mediana 0,519.
    - Los 19 extremos de N_noFeature de TCGA son todos de las placas **A277/A278**, las re-secuenciadas con hebra. También explican la mayoría de los extremos de N_unmapped y N_multimapping. El archivo con hebra de la placa A96R también es extremo en unmapped y multimapping.
    - CPTAC además detecta más genes (mediana 41 856 vs 32 791).
    - **Hipótesis (sin verificar):** CPTAC y las placas A277/A278 usan un protocolo de librería distinto al de TCGA (ARN total con depleción de ribosomal, que deja muchas lecturas intrónicas = sin gen), además de la hebra. Hay que verificarlo en la documentación de CPTAC y del GDC.
    - Si se confirma: (a) refuerza descartar A277/A278 en la regla de duplicados; (b) es otra fuente del efecto de cohorte, que justifica el diseño LOCO con centrado por cohorte.
- **Capa 1b (2026-11-07, pedido del usuario: "esto tiene que poder observarse gracias a un script"):** el hallazgo anterior (A277/A278 y CPTAC con mucho `N_noFeature`) se había calculado con un análisis aparte. Ahora lo hace `control_calidad_gdc.R`:
  - calcula las métricas técnicas por archivo;
  - las resume por cohorte, placa, hebra y condición;
  - señala, sin saber de antemano qué buscar, los grupos donde se concentran los extremos (Fisher + BH).
  Con esto, las placas A277/A278 tienen que aparecer solas. Diseño en `diseno_analisis.md` §14.2. Se agregaron a la prueba los escenarios F (placa rara inventada) y G (sin placa rara).
- **Metadatos del GDC, búsqueda sistemática (2026-11-07):** el usuario señaló que la placa se miró porque ya conocíamos el problema de A277/A278, no por un criterio sistemático. Para corregirlo se escribió `scripts/explorar_metadatos_gdc.R`, que consulta **todos** los campos que ofrece el GDC (lista tomada de `/files/_mapping`, sin selección manual) para los conteos y sus BAM, y los clasifica por etapa y estado. Tiene modo `--desde-local` (vuelve a resumir sin internet) y su prueba es `scripts/pruebas/probar_explorar_metadatos_gdc.R`. Criterio en `diseno_analisis.md` §14.3.
- **Validación de la respuesta del GDC en `explorar_metadatos_gdc.R` (2026-11-07, aprobado):** después de la consulta, el GDC tiene que haber devuelto exactamente los archivos del diseño: ni faltantes, ni sobrantes, ni repetidos. Si no, el script se detiene y los nombra. Los archivos sin BAM de origen se informan, pero no detienen. La prueba suma los escenarios C (falta un archivo) y D (archivo repetido).
- **Resultado de `explorar_metadatos_gdc.R` (2026-11-07):** el GDC ofrece 1139 campos. Volvieron los 552 + 446 archivos, todos con su BAM de origen, y ningún campo fue rechazado. Hallazgos (vistos en las tablas crudas; el usuario pidió que se vean por script, lo que motivó `relacionar_metadatos_qc.R`):
  - **CPTAC-3:** `library_selection = rRNA Depletion` y `library_strand = First_Stranded` en los 446. La hipótesis de ARN total queda **confirmada por metadato**.
  - **TCGA, A277:** los 11 archivos tienen `preservation_method = FFPE`, son de vial 01B/01C y tienen mediana ~62 % sin gen.
  - **TCGA, A278:** son el vial 01A congelado re-secuenciado, con ~15 % sin gen.
  - **CORRECCIÓN:** antes se había afirmado "no hay FFPE" basándose solo en `is_ffpe` (FALSE en todos). El GDC se contradice: `is_ffpe = FALSE` y `preservation_method = FFPE` para los mismos archivos. Lección: no apoyarse en un solo campo. Se propone una regla de capa 2 (pendiente de aprobación).
  - **TCGA, A96R:** `rRNA Depletion`, 75 pb, secuenciado en 2024. El resto de TCGA es `Poly-T Enrichment` con 48–50 pb.
  - **CPTAC:** varía la fecha de secuenciación (44), el equipo (HiSeq 4000 en 443 archivos, 2500 en 3) y la flow cell (53).
  - **El informe (2565 líneas) es ilegible.** El usuario propuso no limpiarlo con reglas, sino armar un segundo informe por criterio: `scripts/relacionar_metadatos_qc.R` (§14.4).

## 2026-11-09: Comparación de recortes en Galaxy (invocación bb7b0b4a0228886a)

- **Estado al 9/11:**
  - STAR completo en T0 (5/6 válidos) y T4 (6/6); en T1, 3/6.
  - Las 7 fallas de STAR son de infraestructura: sin código de salida ni mensaje ("Remote job server indicated a problem…").
- **Los relanzamientos anteriores no quedaron conectados al workflow.** Generaron datasets nuevos (HID 412–431), y los featureCounts y MultiQC dependientes siguieron en pausa, apuntando a los datasets fallidos. El workflow no se completa solo.
- **Falla silenciosa:** el STAR relanzado `…8d31cf07` (T0, ERR164568) quedó en estado *ok* con el BAM, el log y los conteos **vacíos (0 bytes)**; solo se escribieron las uniones quiméricas. "ok" en Galaxy no garantiza un resultado válido, así que hace falta una verificación por script.
- **Acciones del 9/11 (aprobadas por el usuario).** En todos los casos se usaron los mismos parámetros del job original (`build_for_rerun`), con las mismas entradas:

  | Paso | Rama | Muestra | Job original | Job nuevo | Salidas (HID) |
  |---|---|---|---|---|---|
  | STAR | T0 | ERR164568 | …742f57be | …6ad4d478c | 432–436 |
  | STAR | T1 | ERR164486 | …30d39d44 | …4995e7f2b0 | 437–441 |
  | STAR | T1 | ERR164577 | …8aa52efa | …4030183dcb | 442–446 |
  | STAR | T1 | ERR164586 | …57b7557d | …89c5334d08 | 447–451 |
  | featureCounts | T0 | ERR164486 | (pausado …224ec5e0) | …e187785668 | 452–453, sobre el BAM 425 |
  | featureCounts | T1 | ERR164492 | (pausado …fa159881) | …8f713ed68d85 | 454–455, sobre el BAM 415 |
  | featureCounts | T4 | ERR164486 | (pausado …a3d81d65) | …f504067be4b4 | 456–457, sobre el BAM 420 |

- **Pendiente:** featureCounts sobre los 4 STAR nuevos, cuando terminen. MultiQC no se corre: la comparación usa los resúmenes de STAR y featureCounts.
- **Registro:** la invocación queda incompleta en Galaxy, con jobs en error o pausa. La reproducibilidad se apoya en tres cosas:
  1. el workflow `.ga` del repositorio;
  2. la procedencia de cada dataset en Galaxy (herramienta, versión y parámetros de cada job);
  3. esta tabla.
  Se propone un script que verifique por código que cada resultado final usó la herramienta, la versión y los parámetros del workflow, y que no esté vacío.
- **`scripts/verificar_galaxy_recortes.py` (2026-11-09, aprobado):** verifica por código los 18 resultados (3 ramas × 6 muestras), sin confiar en el estado de Galaxy ni en la bitácora.
  - **Rama y muestra** se deducen de la procedencia de cada job: la entrada de STAR vino del Trimmomatic T1 o T4, o del FASTQ crudo.
  - **Para cada job** comprueba: estado ok, salidas no vacías, misma versión que el `.ga` y mismos parámetros que el job original de la invocación (se ignoran solo las referencias a datasets).
  - **Comprobación previa en Galaxy:** los parámetros limpiados de un STAR relanzado y de un featureCounts manual coinciden con los originales.
  - **Prueba:** `probar_verificar_galaxy_recortes.py`, 17 OK, ejecutada también en este entorno.
- **Repaso de Kruskal-Wallis y tamaño del efecto (2026-11-09):** documentado en `conceptos_explicados.md` §14.
  - **Corrección de nombre:** la medida de los scripts es **η²_H** = (H − K + 1)/(N − K) (Tomczak & Tomczak, 2014), no épsilon². Hay que renombrarla.
  - **Limitación detectada:** η²_H subestima a los grupos chicos muy distintos. Para FFPE contra el resto, en TCGA, el techo es 0,057 aunque A = 1,0. Ordenar el segundo informe solo por η²_H puede esconder lotes como A277.
  - **Propuesta (pendiente):** agregar A = P(grupo > resto), basada en U de Mann-Whitney.
  - **Hallazgo a revisar:** los archivos OCT de TCGA (72) tienen más % sin gen que los "Unknown" (mediana 5,9 % contra 4,0 %).
  - **Pendiente:** declarar el criterio de las 8 métricas técnicas y decidir si se suman métricas de la matriz (% mitocondrial, % ribosomal, % del gen más expresado) y los resultados de FastQC del GDC.
- **Cambios aprobados (2026-11-10):**
  - "épsilon²" pasa a `eta2_H` en `control_calidad_gdc.R` y `relacionar_metadatos_qc.R`.
  - Se agrega A (grupo contra el resto, Mann-Whitney) al segundo informe, que ahora se ordena por |A − 0,5|.
  - Se declara el criterio de las métricas técnicas y se suman % mitocondrial, % ribosomal y % del gen más expresado. FastQC del GDC: ya entra como campo de metadatos.
  - Las pruebas se ampliaron: recálculo a mano de las métricas nuevas; un caso con un lote chico (A = 1, η²_H bajo) que tiene que quedar antes que dos mitades con un corrimiento moderado (η²_H mayor).
  - El hallazgo de OCT se revisa más adelante, después de detectar los efectos técnicos principales.
- **Capa 1b con datos reales (2026-11-10).** Prueba: 44 OK, 0 FALLA. Lo que encontró el script, sin que le nombráramos los grupos:
  - **A277 y A278:** son los grupos donde más se concentran los extremos. Además de la hebra (los 22 archivos), A277 tiene extremos en 11 de 11 en % sin gen y % ambiguas; A278, en 11 de 11 en % asignadas. Coincide con la tabla que se había armado a mano.
  - **A96R** aparece entre los archivos extremos en 2 o más métricas (6 métricas).
  - **Nuevo, no conocido antes: la placa A24H** (30 archivos, sin hebra) tiene la fracción de hebra levemente corrida (mediana 0,483 contra ~0,499 en el resto de las placas): 23 de 30 son extremos. Es un desbalance chico entre hebras en una librería sin hebra. Su efecto sobre la expresión se verá en la capa 4.
  - **CPTAC:** las 3 muestras "otro" (metástasis) son extremas en % sin gen y % ambiguas. Ya se excluyen por la pregunta del TFM.
  - **Diferencias entre cohortes (eta2_H):** genes detectados 0,71, % sin gen 0,69, hebra 0,67, % asignadas 0,65, % mitocondrial 0,55 (TCGA 4,0 % contra CPTAC 1,1 %).
- **2026-11-10, Galaxy:** los 4 STAR relanzados siguen corriendo. Los 3 featureCounts manuales terminaron bien (no vacíos). Hay 14 de 18 combinaciones completas.
- **Confusión con la condición (2026-11-10, aprobado):** `relacionar_metadatos_qc.R` mide si cada grupo técnico extremo está cargado hacia tumor o normal (Fisher, q de BH) y lo marca como CONFUNDIDO en el informe. La prueba suma un caso: los FFPE inventados son todos tumores y deben quedar como confundidos; las dos mitades, no. Motivo: los 22 archivos de A277/A278 de TCGA son todos tumores, algo que se había visto a mano y ahora queda por script.
- **Registro del 2026-11-10 (aprobado):**
  - `conceptos_explicados.md` §15: código de la alícuota y placas; hebra con dUTP y las 3 columnas de STAR; pruebas contra tamaños del efecto; extremos por cohorte; archivo suelto contra efecto de lote; confusión; usos de la detección de efectos técnicos.
  - `diseno_analisis.md` §14.7: marco lógico (síntomas y causas candidatas), regla para las causas inferidas, límites, arquitectura v0.2 y **lista de control de hallazgos**.
  - Nuevo `documentacion/versiones.md`: registro de versiones (v0.1-qc-inicial y plan de la v0.2).
  - Galaxy, 11/11 a las 02:00 UTC: los 4 STAR siguen corriendo. Próxima revisión programada.
- **Referencia de la v0.1 (2026-11-10):** `relacionar_metadatos_qc.R`. Prueba: 19 OK, 0 FALLA. Corrida real: TCGA con 3431 campos, 2220 evaluables y 714 familias, 62 de ellas con un grupo distinto (q_A < 0,05); CPTAC con 1496 campos y 312 familias, 220 con un grupo distinto.
  - **El 1.º de TCGA es `preservation_method = FFPE`** (n = 11): A = 1,00, mediana 61,7 % sin gen contra 5,9 % (OCT) y 4,0 % (Unknown). **A277 = FFPE ahora aparece por script.** También aparecen `experimental_protocol_type = "HighPure miRNA (Allprep DNA) FFPE RNA"` y `portions.is_ffpe = True`.
  - **FFPE no queda marcado como confundido** (11 tumores / 0 normales contra 90 % tumores en el resto): con solo 54 normales en TCGA, un grupo chico 100 % tumor no alcanza significación en Fisher. Para la v0.2: marcar además los grupos con **una sola condición**.
  - **Hallazgo nuevo: `aliquot_volume = 13.0`** (= `source_center = 23`, 118–121 archivos) son **solo tumores**, con % sin gen algo mayor (6,5 % contra 4,2 %). Marcado CONFUNDIDO (q = 0,0002). Es un posible lote técnico de procesamiento cargado hacia tumores. A revisar con la PCA.
  - **Ruido a corregir en la v0.2:**
    - la lista de confundidos incluye campos que **son** la condición (`sample_type`, `tissue_type`) o que dependen de ella (`percent_necrosis` vacío en los normales, que no tienen láminas);
    - muchas familias casi iguales (el mismo grupo "(sin dato)" de 7 archivos) llenan el top 25;
    - aparecen campos administrativos (md5 de archivos derivados, `updated_datetime`).
  - **CPTAC:** los primeros lugares son grupos de 3 archivos en `pct_ambiguas` (flow cell AHLK5VBBXY, fecha 20210713), probablemente las 3 metástasis secuenciadas juntas. A verificar.

## 2026-11-11 y 12: lectura de los informes y reenfoque del control de calidad

- **Explicación detallada de los informes** (de qué tabla sale cada columna y cada señal), con tres correcciones: `N_unmapped` y `N_noFeature` no marcan los mismos 19 archivos (comparten 10); los extremos de `pct_gen_top` son A277, A278 y A96R; la regla `archivo_md5_correcto` figura cumplida en 552 porque el MD5 se omitió (no verificó nada).
- **Galaxy (12/11):** de los 4 STAR relanzados, 2 terminaron bien y 2 fallaron por error del servidor remoto. 14 de 18 combinaciones.
- **Recorrido de `descargar_gdc.R` paso a paso** (hasta el paso 1.2). Punto débil encontrado: pide `size = 5000` sin comprobar el total. `/files` ya trae las anotaciones del paciente (82 de 552 archivos de TCGA con alguna).
- **Nuevo `documentacion/preguntas_repaso.md`:** registro de preguntas y respuestas, con temas a reforzar.
- **Reenfoque (§14.8 del diseño):** el control de calidad analizaba 552 archivos, pero el conjunto pareado de TCGA son 116 (53 pacientes). Hallazgos: 5 pacientes pareados con 3 tumores; 15 de 53 pares con tumor y normal en placas distintas; la placa 1758 con 11 normales y ningún tumor. La exploración produce la lista de covariables, con tres usos.
- **Revisión del diseño completo (12/11):** falta la validación funcional; restos del diseño de dos cohortes en §3 y §9; premisas débiles (panel final sin prueba, TCGA y CPTAC comparten pipeline, el centrado usa los pares de la prueba, AUC poco discriminante).

## 2026-11-13: objetivos y panel del trabajo

- **Galaxy:** lanzados los featureCounts de los BAM 445 y 450, y relanzados los 2 STAR fallidos (parámetros verificados contra los originales).
- **Método de trabajo nuevo, a pedido del usuario:** ir más lento; definir primero los objetivos y revisar el diseño contra ellos.
- **Objetivos aprobados** (general y 6 específicos): `OBJETIVOS.md`. Fundamento de cada redacción en `diseno_analisis.md` §1.
- **Decisiones:** solo pares para seleccionar y entrenar (decisión propia; la bibliografía del proyecto usa todas las muestras de una cohorte); análisis principal por cohorte completa; **panel del trabajo** = seleccionado con TCGA y CPTAC y probado en Seo (reemplaza al panel final "2 de 3", que no tenía cohorte de prueba); panel definido aplicando el procedimiento una vez; estabilidad en 4 niveles.

## 2026-11-14: cohortes, conjunto de análisis y reglas de exclusión

- **Paso 1 cerrado (cohortes),** con la rotación completa.
- **Conjunto de análisis:** tipos de muestra aprobados (solo tumor primario y normal sólido); informe de exclusión por un solo script, después de la exploración.
- **A pedido del usuario:** los criterios concretos se definen después de explorar; de antemano solo las reglas. Dos destinos de un hallazgo: excluir o covariable. Dos caminos de exploración: outliers primero y grupos primero.
- **Reglas aprobadas:** archivo extremo (solo métricas de destino de las lecturas; las de cantidad y composición no excluyen); hebra por clases contra la mayoritaria de la cohorte. El umbral se elige con una tabla por script (2,5; 3,5; 5).
- **Regla de exclusión de grupos: aprobada y después descartada.** Motivos: no agregaba archivos en TCGA y su condición "otro método" era un juicio humano no aplicable por script.
- **Revisión de coherencia:** contradicción con la fracción de hebra (MAD 0,0012: marcaba 23 archivos de A24H por una diferencia de 0,02), resuelta con la regla de la hebra. Error propio corregido: no existe un "FFPE de valor intermedio".
- **Tabla de fundamentos** de cada criterio, con su estado de verificación.
- **Orden de los pasos corregido** (observación del usuario): la exploración va antes que el conjunto de análisis.
- **Exploración, para qué:** definición aprobada, con 5 finalidades (A integridad, B archivos anómalos, C variables técnicas, D alineación con la condición, E identidad).

## 2026-11-15: preguntas de la exploración y Galaxy

- **Aprobadas las 12 preguntas** de la exploración (se agregaron la alineación con la condición y el sexo según la expresión).
- **Marcadores de pulmón sano:** fuera de la exploración; pasan a un análisis de errores posterior a la prueba, solo con marcadores de la bibliografía. (Se había registrado por error "dos fuentes" antes de que el usuario lo decidiera; corregido.)
- **Catálogo de tipos de errores de integridad** agregado al diseño.
- **Galaxy:** featureCounts de 445 y 450 terminados; STAR de T1 ERR164486 terminado (BAM de 6,5 GB); STAR de T0 ERR164568 falló por tercera vez ("Bus error" a los 36 s al cargar el genoma; marcado "ok" con salidas vacías). Lanzados el featureCounts del BAM 470 y un cuarto intento del STAR. 16 de 18 combinaciones.
- **`estado_actual.md` reescrito** para poder retomar en una conversación nueva.

## 2026-11-16 (noche) — Lógica del marcado de genes del panel
- Decidido: el marcado como "posible clasificador técnico" se basa en 4 preguntas (alineación de la variable con la condición dentro de los pares; ¿mueve el gen dentro de cada condición?; ¿infla d en los pares discordantes?; ¿cuánto, y sigue separando con solo pares concordantes?). Detalles se fijan después de la exploración y antes de seleccionar el panel. Registro en `diseno_analisis.md` §1.

## 2026-11-16 21:00 — Revisión programada de Galaxy (piloto)
- featureCounts de T1 ERR164486 (job bbd44e69cb8906b5eda9080f427f45e1, HID 472–473): ok, código de salida 0, Counts 1,27 MB, Summary 421 B. Assigned 28 367 063 de 41 884 147 fragmentos (67,7 %; cálculo fuera de los scripts). → **17 de 18 combinaciones completas.**
- STAR T0 ERR164568, cuarto intento (job bbd44e69cb8906b58830ca078fb408c5, HID 474–478): sigue "running", BAM 0 B, sin actualización desde 2026-11-15 22:51 (~49 h). Probable trabajo trabado. Pendiente de decisión del usuario: esperar, o cancelar y correr en usegalaxy.eu. FASTQ temporales del piloto vencen ~20/11.
- 21:20 — Con permiso del usuario: cancelado el STAR trabado (job bbd44e69cb8906b58830ca078fb408c5; estado "deleting"). La combinación T0 ERR164568 se correrá en usegalaxy.eu. Parámetros de referencia (job de HID 470): rna_star 2.7.11b+galaxy1, índice integrado hg38canon, GTF de la historia en tiempo de ejecución, sjdbOverhang 100, two-pass Basic, GeneCounts. Hay que comprobar que .eu tenga la misma versión y un índice equivalente.
- `.gitignore`: agregada la carpeta `bibliografia/` (PDF con derechos de autor). Git todavía sin inicializar.

## 2026-11-16 — Resumen del día (agregado en la revisión general)
- **Bibliografía:** explicados Lauss et al. (2013; prince plot y gráfico de confusión, respaldo de la pregunta 13 y de la vía de Fisher) y Dvinge et al. (2014; genes de una firma que responden al procesamiento, precedente del marcado). Registradas con cita completa y como pendientes de descarga y revisión: Lauss, Dvinge, Leek, Nygaard (prioridad), Gallego Romero, Ferreira, Caboux y Wright (2014). Verificados GTEx (métodos del portal v6p) y arrayQualityMetrics (Kauffmann 2009). Corrección: el artículo del proyecto que usa arrayQualityMetrics es Alwahaishi y Nisar (2026), no KnowSeq.
- **Exploración:** tabla única de las 13 preguntas con columna de salida; salidas de las preguntas 1 a 5 decididas. Pregunta 13 corregida para remitir a la decisión 4 (η²_H y Spearman, R² al lado).
- **Reglas de exclusión reabiertas** (pedido del usuario): la del archivo extremo y la de la hebra se confirman después de ver los archivos marcados.
- **Peso de cada métrica:** Fisher exacto "extremo en la métrica" contra "atípico en la expresión", por condición (propuesta del usuario). **Cambio de alcance aprobado:** la exploración puede usar la expresión global sin etiqueta para decidir exclusiones.
- **"Atípico en la expresión":** esquema de GTEx; Pearson o Spearman pendiente.
- **Tipos de variable (5d):** tres capas.
- **Preferencia del usuario:** al citar un ítem numerado, escribir también qué dice.
- **Git:** repositorio inicializado en la carpeta del TFM; commit `4b2bf87` (113 archivos) y etiqueta `v0.1-qc-inicial`. `bibliografia/` agregada al `.gitignore`.
- **Error encontrado en la revisión general:** tres archivos (`bitacora_TFM.md`, `busqueda_bibliografica.md`, `preguntas_repaso.md`) habían quedado en la computadora sin su última anotación, y así entraron en el commit `4b2bf87`. Corregidos; falta un segundo commit. A partir de ahora, cada escritura se comprueba releyendo el archivo de la computadora.
- **Revisión general:** marcas de estado agregadas en `diseno_analisis.md` (sin borrar anotaciones), `estado_actual.md`, `versiones.md`, `README.md` y `memoria/notas_por_seccion.md` actualizados.
- **Segundo commit `d929e83`:** los 8 archivos de la revisión general (incluidos los tres que estaban incompletos).

## 2026-11-16 21:40 — usegalaxy.eu: comprobación de herramientas (solo lectura)
- usegalaxy.eu tiene las **mismas versiones** que se usaron en .org: rna_star 2.7.11b+galaxy1 (con índice integrado **hg38canon**, "Human (Homo sapiens) (b38): hg38 Canonical"), featurecounts 2.1.1+galaxy1 y fasterq_dump 3.1.1+galaxy1.
- Origen de las entradas en .org: FASTQ de ERR164568 obtenidos con fasterq_dump 3.1.1+galaxy1 (--split-3, skip_technical, defline `@$ac.$sn/$ri`; R1 3 446 990 675 B, R2 3 353 856 132 B); GTF `gencode.v36.annotation.gtf` desde https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz, descomprimido (1 383 072 363 B). Los tamaños sirven para comprobar que en .eu se obtienen los mismos archivos.

## 2026-11-17 — Exploración: salidas de las preguntas 6, 7 y 8; principios de la decisión d
- Salida de la pregunta 6 (extremos concentrados en grupos): Fisher de una cola, con versión por condición al lado; todas las familias.
- Salida de la pregunta 7 (grupos corridos): Kruskal-Wallis, η²_H y A por grupo; versión por condición; figuras de las 10 primeras familias.
- Salida de la pregunta 8 (pacientes con varios archivos): 8a–8c, incluido el recorrido de todos los campos que difieren.
- Decisión d: **principios decididos** (técnica, única y en orden, desempate fijo, congelada antes de seleccionar genes); criterios candidatos anotados, incluida la propuesta del usuario (preferir el archivo que no está en un grupo señalado por 6 o 7). La regla concreta se fija al ver la salida 8.

## 2026-11-17 12:02 — usegalaxy.eu: pasos 2 y 3 (con permiso del usuario)
- Historia creada: "TFM LUAD Seo - T0 ERR164568 (eu)" (id 11ac94870d0bb33a0ed5ed4298cc1e42).
- GTF subido desde https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz, descomprimido, dbkey hg38 (HID 1, dataset 40160950115d555e6e336784b8898392, job 4838ba20a6d86765dff27c4668bb7dc2). Control: debe pesar 1 383 072 363 B, como en .org.
- 12:05 — Paso 4 (con permiso): fasterq_dump 3.1.1+galaxy1 para ERR164568 (accesión escrita; --split-3, skip_technical, defline `@$ac.$sn/$ri`, sin minlen; mismas opciones que en .org). Job 4838ba20a6d86765fda59873057c298e; colección de pares HID 2 (id 2733561531ca8357); log HID 5. Control: R1 3 446 990 675 B y R2 3 353 856 132 B.
- Salida de la pregunta 9 (anotaciones del GDC) decidida: 9a–9c, combinando la versión anterior (pacientes, Fisher descriptivo, fundamento de la decisión e por significado de la categoría) y la nueva (columnas extremo/atípico, conteo en pacientes con par).
- Salida de la pregunta 10 (alineación con la condición) decidida: 10a Fisher en todos los archivos (descriptiva), 10b binomial contra 50 % en los pares discordantes (principal, solo nivel muestra), 10c informe con N de variables alineadas por cohorte.
- Salida de la pregunta 11 (sexo por expresión) decidida: 11a–11c; corte después de ver la figura, con categoría "ambiguo". Se discutió si vale el esfuerzo: sí, por bajo costo; recortable.
- Salida de la pregunta 12 (sexo dentro del par) decidida: 12a–12c, con patrón que distingue pérdida del Y (sin XIST) de sospecha de intercambio (XIST alto).
- Cruce de etiquetas tumor/normal del mismo paciente: se confirma lo decidido el 15/11 (no se puede detectar antes del análisis sin fuga; análisis de errores posterior con marcadores de la bibliografía; la PCA de la pregunta 13 lo describe sin excluir; límite declarado).
- Salida de la pregunta 13 (PCA) decidida: tres PCA por cohorte (todos, solo tumores, solo normales), 13a–13d. **Con esto quedan decididas las salidas de las 13 preguntas de la exploración.**

## 2026-11-17 13:07 — Revisión programada de usegalaxy.eu: no se pudo hacer
- La conexión con la computadora del usuario (y por lo tanto con el navegador integrado) no estaba disponible. No se comprobaron el GTF ni los FASTQ. Pendiente: repetir la revisión cuando la app de escritorio vuelva a estar conectada. (Esta entrada se escribió en la copia de trabajo; se sincroniza con la computadora cuando vuelva la conexión.)

## 2026-11-17 17:50 — usegalaxy.eu: controles de los pasos 3 y 4
- GTF (HID 1): ok, **1 383 072 363 B** (igual que en .org).
- fasterq_dump (job 4838ba20a6d86765fda59873057c298e): ok, código de salida 0, terminó 16:17 UTC. R1 (forward, dataset 40160950115d555ecce1d2a51ef3454c): **3 446 990 675 B**; R2 (reverse, dataset 40160950115d555e477b72e2eb6890db): **3 353 856 132 B**. Ambos idénticos a .org → mismas lecturas.
- Pendiente: permiso para el paso 5 (STAR).
- 17:55 — Paso 5 (con permiso): STAR en .eu, job 4838ba20a6d867659dbb5672a4436477 (rna_star 2.7.11b+galaxy1; entradas: GTF HID 1, R1 y R2 de HID 6 y 7; salidas HID 8–12, BAM = HID 11). Parámetros construidos desde la referencia de .org guardada en `galaxy/parametros_referencia_STAR_T0_ERR164568_org.json`; comprobado por código que los **76 valores** registrados por Galaxy en el trabajo de .eu son **idénticos** a los de .org (solo cambian los identificadores de las entradas).

## 2026-11-17 18:05 — Plan de scripts de la v0.2
- Decidido: 6 piezas (funciones comunes; inventario; métricas; expresión; variables; informe) con la tabla de asignación de las 42 salidas en `diseno_analisis.md` §1. La primera propuesta tenía tres errores de orden (dependencias); corregidos tras la verificación pedida por el usuario contra las 13 preguntas, las decisiones y los objetivos.
- Decidido: asimetría por métrica en 2a y MAD doble como segunda vista de la pregunta 4 (`z_robusto_doble()` en funciones comunes).
- Decidido: conteo principal de Seo = STAR GeneCounts; featureCounts sobre el mismo BAM = sensibilidad del panel (propuesta del usuario). En la producción se guardan ambas salidas.
- 18:20 — Escritos `scripts/funciones_comunes.R` (script 0 de la v0.2) y su prueba `scripts/pruebas/probar_funciones_comunes.R` (resultados conocidos de antemano: eta2_H 0,727; binomial 14/16 = 0,00418; Fisher = hipergeométrica; MAD doble en un vector con cola; controles de error de la lectura). Asimetría: Bowley, corte |B| > 0,2 (convención declarada). **Pendiente: que el usuario corra la prueba** (no hay R en el entorno de Claude).
- 18:20 — Prueba de `funciones_comunes.R` corrida por el usuario: **23 OK, 0 FALLA** (yo había anunciado 22; eran 23 comprobaciones).
- 18:45 — Escritos `scripts/explorar_inventario.R` (script 1 de la v0.2: preguntas 1, 8 y 9, con las tres correcciones al comparar con lo registrado) y su prueba `scripts/pruebas/probar_explorar_inventario.R` (datos inventados con resultado conocido y un escenario de error). Pendiente: que el usuario corra la prueba y después el script con los datos reales.
- 18:55 — Corrección pedida por el usuario: que las anotaciones del GDC aparezcan en dos lugares ("annotations.N.*" y "cases.0.annotations.N.*") lo vi con un comando a mano (**fuera de los scripts**), y el script suponía que eran iguales sin comprobarlo. Ahora `explorar_inventario.R` lee los dos, informa cuántas anotaciones están en ambos lugares y cuántas en uno solo (columna "en" de anotaciones.tsv y tabla en el informe) y las une sin repetir. La prueba suma un caso con una anotación solo en la copia del paciente (22 comprobaciones).
- 19:05 — Las anotaciones del GDC están en **cuatro** lugares (archivo, paciente, BAM, paciente del BAM; comando a mano, fuera de los scripts), no en dos. Registrada la regla general: descubrir por patrón, unificar por identificador, informar origen y conflictos. Pendiente: implementarla en `explorar_inventario.R`.
- 19:15 — Implementada la regla en `explorar_inventario.R`: las anotaciones se descubren buscando toda columna que contenga "annotation" (archivo y BAM), se separan en lugar + número + campo, se unifican por `annotation_id` (sin id, por contenido, marcado), y el informe lista lugares y campos, columnas no interpretadas, anotaciones sin id o sin categoría y conflictos. Prueba ampliada: 26 comprobaciones (cuatro lugares posibles, conflicto, anotación sin id solo en el BAM, columna no interpretable).
- 19:20 — Prueba de `explorar_inventario.R` corrida por el usuario: **26 OK, 0 FALLA**.
- 19:30 — Primera corrida de `explorar_inventario.R` con datos reales (usuario). Dos problemas vistos en la salida: (1) el informe cortaba las tablas anchas (ilegible) → `tabla_txt` imprime sin cortar; (2) 10 de los 11 pacientes repetidos de TCGA tienen 3 archivos con 2 códigos de muestra, y el script los llamaba solo "muestras distintas" → tercera categoría "muestras distintas y réplica" y columna n_muestras. Prueba ampliada (paciente P6 con ese caso; 28 comprobaciones). Pendiente: correr la prueba y volver a correr con los datos reales.
- 19:40 — Agregado a `explorar_inventario.R` (pedido del usuario tras la explicación de "muestras distintas"): para cada par de archivos repetidos del mismo paciente, el **primer nivel del código de barras de TCGA en que difieren** (vial, porción, analito, placa, centro; código no interpretable si no tiene la forma de TCGA). Salida `repetidos_pares.tsv` y tabla en el informe. Origen: a mano vi que en TCGA-44-2656 dos archivos comparten vial, porción y analito y solo cambian de placa (A278 y 0946: el mismo ARN secuenciado dos veces). Prueba: 32 comprobaciones.
- 19:45 — Decidido el principio de variables técnicas distintas por cohorte (pregunta del usuario: ¿sirve para los objetivos? Sí, porque todo el análisis técnico es dentro de cada cohorte). Agregado al plan del script 4: extraer placa, vial y porción del código de barras de TCGA como variables derivadas. Para el script 1: niveles de diferencia por identificadores del GDC (sirven para cualquier cohorte) y placa del código de barras como columna solo de TCGA.
- 19:55 — `explorar_inventario.R`: el nivel en que difieren los archivos repetidos ahora se calcula con los **identificadores del modelo de datos del GDC** (muestra, porción, analito, alícuota; "sin dato a nivel x" si falta), que sirven para cualquier cohorte; la placa del código de barras queda como columna derivada solo de TCGA ("no disponible" en otras). Prueba: 33 comprobaciones (incluye un paciente con códigos que no son de TCGA y sin id de analito).
- 20:00 — Decidido: CPTAC sin variables derivadas (sus tandas son campos del GDC); campos numéricos tratados como continuos en el script 4; tiempo de isquemia de CPTAC anotado como variable de interés (Dvinge 2014, Caboux 2013).
- 20:05 — Prueba de `explorar_inventario.R`: **33 OK, 0 FALLA**. Corrida con datos reales (usuario): informe legible en `resultados/exploracion/inventario/inventario.txt`. Resultados principales: TCGA 53 pacientes con par, CPTAC 215, Seo 77; 11 pacientes de TCGA repetidos (todos tumores, todos del centro 44): 10 "muestras distintas y réplica" y 1 "muestras distintas"; 31 pares de archivos, 21 difieren en la muestra y 10 en la alícuota, y en **ningún** par coincide la placa (las 01B/01C en A277, las 01A en A278 y en una placa anterior: 0946, 1107, 1628, 1755 o 1858). Anotaciones: TCGA 99, todas en los cuatro lugares, sin conflictos, sin anotaciones sin identificador ni sin categoría; CPTAC 1. "Tratamiento antes de la cirugía": 5 archivos, 4 pacientes, **1** con par. **Corrección:** antes (19:30) dije "2 de esos pacientes tienen par"; había contado filas (archivos) en lugar de pacientes con una tabla leída a mano.

## 2026-11-18 13:00 — usegalaxy.eu: STAR T0 ERR164568
- Job 4838ba20a6d867659dbb5672a4436477 sigue en "running" desde 2026-11-17 20:53 UTC (~19 h), salidas HID 8–12 en 0 B, sin errores. Uso de cuota 3 % (8,3 GB). Pendiente: decisión del usuario sobre cuánto esperar.
- 13:15 — Registrado en el plan del script 5 (salida 8b): incluir los valores de los campos que difieren en todos los pacientes repetidos (elegidos por el script a partir de `repetidos_campos_resumen.tsv`). Sirve para comprobar por script la hipótesis del FFPE en los pacientes repetidos de TCGA, que sigue **sin comprobar**.
- 13:15 — Decisión del usuario sobre el STAR de .eu: **esperar hasta el 19/11 a las 9:00** (revisión programada); si sigue igual o falló, **plan B**: cancelar y decidir el recorte con 17 de las 18 combinaciones, declarando la faltante.
- 15:15 — **Cambio de diseño (pedido del usuario):** la mediana y la MAD del z robusto (y el Bowley de la MAD doble) pasan a calcularse **por cohorte y condición**, en lugar de con toda la cohorte. Motivos en `diseno_analisis.md` §1. **Corrección:** al explicar la regla anterior, Claude dio dos argumentos ("una sola vara por cohorte", "pocos normales") que no estaban en los registros.
- 15:20 — **Revisión de coherencia de registros y scripts** (pedido del usuario). Encontrado y corregido con notas, sin borrar: (1) la regla del 14/11 y la decisión 2 del 15/11 hablaban de la vara de toda la cohorte; (2) `diseno_analisis.md` no avisaba que las secciones 2–14 son antecedentes (dos cohortes, "cohorte de descubrimiento", "épsilon²"): nota al comienzo; (3) "covariables por dos vías" cuando son tres; (4) en `preguntas_repaso.md`, "R² de cada eje" y la primera definición de "atípico" (correlación mediana), ambas reemplazadas; (5) en `memoria/notas_por_seccion.md`, la limitación de cuantificación hablaba de featureCounts como conteo usado: ahora el principal es STAR GeneCounts. Scripts: `funciones_comunes.R` y `explorar_inventario.R` sin incoherencias con lo decidido (el z robusto es una función genérica; quien la llama elige el grupo); los scripts de la v0.1 conservan la vara de toda la cohorte, como corresponde a su versión.
- 15:30 — **Aprobado:** la vara (mediana, MAD, Bowley) se calcula solo con los archivos que entran (tumor primario y normal sólido); los 2 recurrentes de TCGA y las 3 metástasis de CPTAC figuran con sus valores, sin z. **Corrección:** dije que un corrimiento de toda una condición "lo cubre la pregunta 7"; la pregunta 7 registrada no nombra la condición. Donde se ve es en 2a/2d, y su efecto sobre los genes lo mide la decisión 1 (d contra Δ). Propuesta pendiente: agregar a 2a una comparación tumor contra normal por métrica.
- 15:35 — **Aprobado:** la salida 2a suma, por cohorte y métrica, A tumor contra normal (con p de Mann-Whitney) y la mediana de Δ (tumor − normal) dentro de los pares.
- 15:45 — **Revisión global del diseño y los scripts** (pedido del usuario). Hallazgos (detalle en `estado_actual.md`, "Revisión global del 18/11"): decisiones viejas sin cerrar que bloquean pronto (criterio del recorte, "en debate" desde el 21/10; hebra de Seo nunca verificada; LC_S1–S5 sin FASTQ: 72 pares con FASTQ, no 77; vencimiento de los FASTQ temporales); hebra de CPTAC al borde del corte 0,9 (mínimo 0,9018 entre los 443 archivos que entran; comando a mano, fuera de los scripts); alcance de los scripts 3–5 (¿solo archivos que entran?); §12 y §13 sin objetivo aprobado; objetivo 6 sin diseño; en los scripts, falta Spearman en `funciones_comunes.R` (lo pide el plan), `z_robusto_doble()` falla con un grupo todo NA, la capa 1b de `control_calidad_gdc.R` sigue produciendo salidas con la vara vieja, `descargar_gdc.R` no comprueba el total del GDC, y `verificar_galaxy_recortes.py` solo lee la historia de .org (no ve la combinación de .eu). Nada se decidió todavía: se tratan de a uno.
- 16:25 — **Aprobado (punto 7 de la revisión global):** los scripts 3, 4 y 5 de la exploración calculan solo con los archivos que entran por tipo de muestra (TCGA 550, CPTAC 443, Seo 164); el script 1 los lista todos y el script 2 muestra los valores de los que no entran, sin z. **Omisión corregida:** al resumir las reglas de exclusión no dije que la del archivo extremo está reabierta hasta ver la salida 4 y el peso de cada métrica (4b); lo señaló el usuario.
- 16:35 — **Aprobado el criterio del recorte de Seo** (punto 1 de la revisión global), antes de ver la tabla: T0 por defecto (coherencia con el GDC); cambio solo ante un problema claro de T0 frente a T1 (umbrales de 5 puntos, elegidos por nosotros); el recorte menos agresivo; control con la correlación de conteos ≥ 0,99. Reemplaza las opciones A/B/C del 21/10. Detalle en `diseno_analisis.md` §1.
- 16:50 — **Aprobado:** diseño de los scripts de la comparación de recortes (correlación Pearson sobre log2(conteo + 1) con genes ≥ 10 conteos; featureCounts en .eu con permiso cuando termine el STAR; `verificar_galaxy_recortes.py` ampliado para .eu y `comparar_recortes.py` nuevo, con la tabla de genes que más cambian). Detalle en `diseno_analisis.md` §1.
- 17:30 — Escritos: ampliación de `verificar_galaxy_recortes.py` (combinación de otro servidor; el STAR externo se compara con `galaxy/parametros_referencia_STAR_T0_ERR164568_org.json`; la muestra se deduce también de los parámetros de fasterq_dump; clave de .eu en `GALAXY_API_KEY_EU`, nombre propuesto por Claude) y `comparar_recortes.py` nuevo (regla del recorte y descriptivos). Lectura de "el recorte menos agresivo que lo resuelva" usada en el script: queda T1, salvo que T1 tenga a su vez un problema claro frente a T4 (mismos criterios). Pruebas ejecutadas en el entorno de Claude: 27 OK y 22 OK. Pendiente: que el usuario las corra.
- 17:20 — Pruebas corridas por el usuario: `probar_verificar_galaxy_recortes.py` **27 OK, 0 FALLA**; `probar_comparar_recortes.py` **22 OK, 0 FALLA**.
- 17:25 — Confirmados por el usuario: lectura de "el recorte menos agresivo que lo resuelva", fuente de los pares crudos (FastQC de la etapa 1, con control contra T0) y nombre de la variable `GALAXY_API_KEY_EU`, que el usuario ya guardó en el entorno `tfm_luad`.
- 17:35 — **Decidido (punto 5 de la revisión global, vencimiento en Galaxy):** (1) descargar hoy las salidas chicas de las 17 combinaciones de .org con `verificar_galaxy_recortes.py` y `comparar_recortes.py --descargar` (las de los relanzamientos probablemente están en el almacenamiento de 30 días; sin comprobar); la de .eu, mañana; (2) no conservar FASTQ crudos (piloto y etapa 1), FASTQ recortados ni BAM: la producción baja todo de nuevo desde ENA; los BAM para la extensión opcional de variantes y fusiones se deciden en la producción.
- 18:40 — Verificación de .org corrida por el usuario: **17 de 18 combinaciones completas** (falta T0 ERR164568, que corre en .eu). Para T0 ERR164568 el script encontró **5 trabajos de STAR** en .org (el original de la invocación y 4 relanzamientos), ninguno válido; dos figuran "ok" con salidas vacías (6/11 y 13/11), como estaba registrado. Además lista como no válidos 4 featureCounts del 21/10 sin rama ni muestra: por la fecha son los del piloto con HISAT2 (sus BAM no vienen de STAR); esa identificación la hice con un comando sobre `jobs_verificados.tsv`, **fuera del script**.
- 18:50 — Descarga corrida por el usuario: **68 archivos** (4 por cada una de las 17 combinaciones de .org) en `resultados/comparacion_recortes/salidas_galaxy/`, ninguno vacío (listado de la carpeta). Comprobado con un comando sobre T0 ERR164486 que el script lee bien el formato real: 60 660 genes en STAR y en featureCounts; entrada de STAR 37 810 104 pares, igual al FastQC de la etapa 1. **Corrección:** el resumen de featureCounts sí informa *Singleton* (Unassigned_Singleton); lo que no informa STAR. Propuesta pendiente: sumarlo a los descriptivos de `comparar_recortes.py`.
- 18:55 — **Decidido (punto 4 de la revisión global):** LC_S1–S5 se intentan conseguir al empezar la producción (originales → resubidas ERR318891–895 con bases comprobadas → si no, 72 pares declarados); el lote 2011/2012 de Seo pasa a ser variable técnica derivada, documentada, para las preguntas 5–10 y el marcado.

## 2026-11-19 09:01 — Revisión programada de usegalaxy.eu: no se pudo hacer
- La computadora del usuario no estaba conectada (dos intentos), así que no hubo acceso al navegador integrado ni a la consola. No se revisó el STAR de .eu (job 4838ba20a6d867659dbb5672a4436477); no se pidió el featureCounts ni se aplicó el plan B. No se reprograma: se retoma cuando vuelva la conexión. (Entrada escrita en la copia de trabajo; se sincroniza con la computadora cuando vuelva la conexión.)

## 2026-11-20 — usegalaxy.eu: STAR T0 ERR164568 terminado
- Revisión (solo lectura, API de .eu desde el navegador integrado) al volver la conexión: job 4838ba20a6d867659dbb5672a4436477 en estado **ok**, código de salida **0**, terminó el 2026-11-18 22:09 UTC (~25 h desde el inicio). Salidas: log (HID 8) 2 041 B, quiméricas (HID 9) 32 485 692 B, uniones (HID 10) 11 039 537 B, **BAM (HID 11) 7 274 483 767 B**, conteos por gen (HID 12) 1 588 726 B. No hace falta el plan B. Pendiente: permiso del usuario para featureCounts 2.1.1+galaxy1 en .eu con los parámetros del featureCounts de .org.
- **Punto 11 de la revisión global (aprobado: a, b, e, f ahora; c y d antes del conjunto de análisis).** (a) `funciones_comunes.R`: `spearman()` (rho, p, n; NA con menos de 3 pares o un vector constante); (b) `z_robusto_doble()` devuelve NA sin error con un grupo todo NA; prueba en R con 28 comprobaciones (los ejemplos de preguntas_repaso: 0,829 y 0,638), pendiente de que la corra el usuario (no hay R en el entorno de Claude). (e) `verificar_galaxy_recortes.py`: los featureCounts cuyo BAM no viene de ningún STAR (piloto con HISAT2) figuran como "fuera de la comparación" y no entre los no válidos; (f) `comparar_recortes.py` informa el Singleton del resumen de featureCounts. Pruebas de Python en el entorno de Claude: 28 OK y 23 OK.
- 13:05 — **featureCounts en usegalaxy.eu (con permiso del usuario):** featurecounts 2.1.1+galaxy1 sobre el BAM HID 11 y el GTF HID 1; job 4838ba20a6d867651b70e65487bcce53, salidas HID 13 (conteos) y 14 (resumen); estado inicial "queued". Parámetros construidos desde el featureCounts de .org bbd44e69cb8906b5e6ec93e187785668 y comparados por código con las funciones de `verificar_galaxy_recortes.py` (`_parametros`, `_diferencias`): misma herramienta, **33 valores, 0 diferencias** (se ignoran solo referencias a datasets, chromInfo, dbkey y __input_ext, como en el verificador).
- 18:55 — featureCounts de .eu (job 4838ba20a6d867651b70e65487bcce53): **ok**, código de salida 0, terminó 16:06 UTC; conteos (HID 13) 1 267 923 B y resumen (HID 14) 418 B. Con esto están las 18 combinaciones; siguen la verificación con .eu, la descarga y la comparación (las corre el usuario).
- 19:05 — Prueba de `funciones_comunes.R` corrida por el usuario: **28 OK, 0 FALLA** (incluye `spearman()`: 0,829 y 0,638, y `z_robusto_doble()` con un grupo todo NA).
- 19:06 — Pruebas de Python corridas por el usuario: `probar_verificar_galaxy_recortes.py` **28 OK**, `probar_comparar_recortes.py` **23 OK**, 0 FALLA.
- 19:15 — **Control de registros pedido por el usuario.** Revisado lo hecho desde la revisión global del 18/11 contra bitácora, diseño, estado, preguntas, versiones, README, notas para la memoria y proyecto. Faltaba o estaba desactualizado, y se corrigió: `estado_actual.md` (fecha; script 0 con 28 comprobaciones; pruebas 28/23; hebra de Seo ya cubierta por la comparación; punto 11 en parte hecho; siguiente paso inmediato; sección de Galaxy con las 18 combinaciones; vencimientos decididos; Liao y Shi en la bibliografía pendiente; aviso de commit); tabla de fundamentos de `diseno_analisis.md` (seis criterios nuevos: vara por condición, T0 por defecto, umbrales de 5 puntos, correlación de control, pares crudos, corte de Bowley); `memoria/notas_por_seccion.md` (Metodología: LC_S1–S5, criterio del recorte, vara por condición). Nota: la propuesta "sumar el Singleton" del 18/11 quedó hecha el 20/11 (punto 11 f).
- 19:20 — **Fecha de entrega: 15/12/2026** (informada por el usuario). Quedan 25 días. Riesgo principal: la producción de Seo (164 corridas) estimada en más de un mes en usegalaxy.org (estimación propia: ~20 h por STAR entre cola y alineamiento, ~4 trabajos a la vez; la comparación de 18 STAR llevó del 3/11 al 20/11). Hay que replanificar el alcance antes de lanzar la producción. Pendiente también: commit de git de los cambios desde el 17/11 (comandos pasados al usuario).
- 19:18 — **Commit `b5b97af`** (hecho por el usuario; revisada antes la lista de `git status`: sin claves ni datos privados). Incluye las 68 salidas de Galaxy de la comparación, que en Galaxy van a vencer.
- 19:25 — **Comparación de recortes con datos reales** (corrida por el usuario): verificación con .eu **18 de 18**; descarga de 72 archivos (los 4 de T0 ERR164568 desde .eu); `comparar_recortes.py` → **la regla elige T0** (T0 sin problema claro frente a T1 en ninguna muestra). Control de crudos: se cumple en las 6 muestras. Hebra de Seo: sin hebra (0,500–0,505). Descriptivos: T1 ≈ T0; T4 pierde 22–81 % de los pares y amplía la diferencia tumor − normal (efecto técnico alineado con la condición); featureCounts asigna 11–19 puntos menos que STAR en los tumores de la serie C por pares Singleton (35 % y 58 %). Detalle en `diseno_analisis.md` §1 ("RESULTADO de la regla"). Pendiente: confirmación del usuario y decisión sobre los parámetros de featureCounts en la sensibilidad.
- 19:27 — **Recorte de Seo cerrado: T0** (confirmado por el usuario). Siguiente: replanificación del alcance con la fecha del 15/12.
- 19:32 — **Replanificación, primera decisión (usuario): se mantiene el plan completo** (opción A: los 77 pares de Seo procesados en Galaxy), a pesar de la estimación de plazo (Claude había recomendado un subconjunto con el RPKM de GEO como respaldo). Preguntas del usuario: ¿conteo por STAR o por featureCounts?, ¿la diferencia se debe a pares con un solo extremo alineado?, ¿cómo seguimos con el script 2 de la exploración?
- 19:40 — **Prueba de la hipótesis de los pares Singleton (con permiso del usuario).** featureCounts 2.1.1+galaxy1 con los parámetros de .org salvo **un solo cambio: contar también los pares con un solo extremo alineado** (`only_both_ends` = false; comprobado por código: única diferencia con la referencia). (1) usegalaxy.eu, T0 ERR164568 (tumor LC_C19), BAM HID 11: job 4838ba20a6d8676508a93c5dfb9e5efb, salidas HID 15–16. (2) usegalaxy.org, T0 ERR164577 (tumor LC_C28, BAM HID 282) y T0 ERR164486 (normal LC_C19, control, BAM HID 425): **no lanzados**: el único GTF de la historia de .org (HID 6, subido el 20/10) está **borrado y purgado** (almacenamiento de 30 días). Hace falta volver a subirlo (pedir permiso). Los BAM siguen "ok" (vencen ~3/12). Consecuencia para la producción: cada historia nueva necesita su GTF.
- 19:45 — Con permiso del usuario: GTF de GENCODE v36 subido de nuevo a la historia de .org desde https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz (descomprimido, gtf, hg38): job bbd44e69cb8906b5fef047c0c3ef2192, HID 479. Control: debe pesar 1 383 072 363 B. Después se lanzan los dos featureCounts de prueba de .org.
- 19:45 — **Idea del usuario (sin evaluar; "después vemos cómo tendría coherencia con el diseño"):** máquina de vectores de soporte (SVM) sobre los ejes de la PCA de los conteos normalizados, con un margen mínimo como criterio de corte sobre los genes seleccionados. Se registra en `diseno_analisis.md` §1 como idea pendiente para el paso 7 (selección) / 8 (clasificador).
- 19:50 — **Decidido (usuario):** el porcentaje de tumores y normales por cohorte (proporción esperada de la pregunta 10) lo calcula e informa el script 4 en la salida 10a, no el script 1. (Cuenta fuera de los scripts, con los conteos del inventario: TCGA 90,2 % tumores, CPTAC 51,5 %, Seo 53,0 %.)
- 19:50 — GTF de .org, primer intento (HID 479): quedó **sin descomprimir** (44 507 458 B en lugar de 1 383 072 363 B): no se usa. Segundo intento con la descompresión indicada en el elemento: job bbd44e69cb8906b5c2cf9c7289a4e464, HID 480.
- 19:58 — GTF de .org, segundo intento (HID 480): **1 383 072 363 B**, igual al original. Lanzados los dos featureCounts de prueba de .org con el mismo único cambio (`only_both_ends` = false; resto igual a la referencia, revisado en los parámetros del trabajo): T0 ERR164577 (tumor LC_C28, BAM HID 282) job bbd44e69cb8906b532e99fe986da56af, salidas HID 481–482; T0 ERR164486 (normal LC_C19, control, BAM HID 425) job bbd44e69cb8906b5cfa05873c66f5391, salidas HID 483–484. El HID 479 (GTF sin descomprimir) queda sin usar.
- 19:58 — **Aprobada (usuario) la comparación punto por punto del script 2** (21 ítems registrados, cada uno con cómo lo resuelve el script) con dos decisiones: (1) Δ dentro de los pares se calcula **solo con pacientes que tienen un archivo por condición**, informando cuántos quedan afuera (en TCGA, 5 de los 53 pares tienen tumores repetidos); (2) punto 8 de la revisión global: nota en las preguntas 2 y 3 de que las indicaciones viejas para Seo (tabla de equivalencias STAR ↔ featureCounts; cálculo propio de la hebra) quedaron superadas por el conteo con STAR GeneCounts (17/11).
- 20:30 — Escritos `scripts/explorar_metricas.R` (script 2) y su prueba `scripts/pruebas/probar_explorar_metricas.R` (21 comprobaciones con resultados calculados a mano: mediana 1,9 y Bowley 0,469; extremos T8 y T9 con MAD simple y solo T9 con MAD doble; A = 0,3; Δ mediana −1,85 con 4 pares y 1 excluido; MAD = 0; archivo que no entra sin z; hebra; control 2c; errores de entrada). No hay R en el entorno de Claude: falta que el usuario corra la prueba. README: agregadas las filas de `explorar_inventario.R` (faltaba desde el 17/11) y de `explorar_metricas.R`. Detalle de implementación declarado en el script: el control 2c se cumple por construcción (el total es la suma de las cinco cuentas), así que solo detecta valores faltantes o negativos.
- 20:16 — Prueba de `explorar_metricas.R` corrida por el usuario: **21 OK, 0 FALLA** (primera corrida, sin errores de programación). Pendiente pedido por el usuario: explicar más adelante, en detalle, el cálculo de A con rangos (anotado en `preguntas_repaso.md`, "Temas a reforzar").
- 20:20 — **Script 2 con datos reales** (corrido por el usuario; informe `resultados/exploracion/metricas/metricas.txt`, figuras revisadas). TCGA 550 archivos que entran (2 no), CPTAC 443 (3 no). 2c: se cumple en todos. Ningún grupo con MAD = 0. 19 grupos cohorte × condición × métrica con |Bowley| > 0,2 (MAD doble al lado). **Hebra (3a):** CPTAC 443 con hebra (> 0,9; mínimo 0,9018); TCGA 527 sin hebra, 22 con hebra > 0,9 y 1 sin clasificar → 23 no coinciden con la mayoritaria (todos tumores; 10 de pacientes con par). **Tumor contra normal (A):** TCGA % asignadas 0,17 (Δ mediana −1,95 puntos, 48 pares; 5 excluidos por repetidos), % multimapeo 0,80, % ambiguas 0,79, % sin mapear 0,70; CPTAC % gen más expresado 0,88, % mito 0,75, % multimapeo 0,70, % sin gen 0,25 (Δ −3,54). **Extremos en al menos una métrica de destino (sin hebra), MAD simple, 2,5 / 3,5 / 5:** TCGA tumores 90 / 55 / 35 (con par 15 / 15 / 12), normales 11 / 7 / 4; CPTAC tumores 39 / 17 / 6, normales 44 / 33 / 20. Observación: en algunos grupos la MAD doble marca **más** extremos que la simple (p. ej., CPTAC normales % sin gen con 2,5: 7 contra 12), porque usa la MAD más chica del lado corto de la distribución. Nada se excluye: el umbral y la regla siguen pendientes del peso de cada métrica (4b, scripts 3 y 5).
- 20:40 — **Corrección (pregunta del usuario):** la tabla de A que mostré en el chat (4 filas) la elegí a ojo, sin criterio declarado, y omití dos filas con efecto igual de grande (CPTAC % mitocondrial 0,75; TCGA % gen más expresado 0,29). Propuesta pendiente: que el script 2 clasifique el tamaño del efecto de A con un criterio declarado (Vargha y Delaney 2000, por verificar) y ordene la tabla por |A − 0,5|, con q (BH).
- 20:55 — **Aprobado y hecho:** `categoria_A()` en `funciones_comunes.R` (cortes declarados en `CORTES_A`, Vargha y Delaney 2000, por verificar); el script 2 agrega a la tabla de A la distancia a 0,5, la categoría del efecto y el q de BH por cohorte, y la ordena por distancia. Pruebas: funciones comunes 29 comprobaciones, script 2 23 (pendientes de que las corra el usuario). Pedido del usuario: que tablas y figuras queden guardadas en carpetas, además de en el informe (propuesta de estructura enviada, sin decidir).
- 21:00 — **Aprobada (usuario) y hecha la estructura de salidas** de los scripts de la exploración (`diseno_analisis.md` §1, con la tabla de equivalencia de nombres): informe y `sessionInfo` en la carpeta de salida; **toda** tabla del informe también en `tablas/` (nombre con el código de la salida: 1a, 2b, 8c, `4base`…); figuras en `figuras/` en PNG y PDF; el informe cita el archivo de cada tabla; las tablas vacías se guardan con su encabezado. Funciones nuevas en `funciones_comunes.R`: `preparar_salida()`, `guardar_tabla()`, `guardar_figura()`, `tabla_txt()` (antes `tabla_txt` estaba repetida en cada script). Aplicado a `explorar_inventario.R` (15 tablas) y `explorar_metricas.R` (14 tablas y 4 figuras × 2 formatos); `--inventario` del script 2 pasa a `resultados/exploracion/inventario/tablas/1b_inventario_por_archivo.tsv`. Pruebas: funciones comunes 35 comprobaciones (6 nuevas), script 1 36 (3 nuevas), script 2 28 (5 nuevas: cada tabla citada existe, cada archivo está citado, 2c lista solo Q3n, grupo con MAD = 0 en su tabla, ningún `.tsv` suelto; la de figuras ahora pide PNG y PDF). Sin R en el entorno de Claude: falta que el usuario corra las tres pruebas y vuelva a correr los scripts 1 y 2 con los datos reales. Las salidas viejas de la carpeta (nombres anteriores) no se borran solas.

## 2026-11-21 — Prueba de la hipótesis de los pares Singleton: resultado
- 12:30 — Revisión (solo lectura, API de .org y .eu desde el navegador integrado; acceso a usegalaxy.eu aprobado por el usuario). Los tres featureCounts con `only_both_ends` = false terminaron **ok**, código de salida 0: .eu job 4838ba20a6d8676508a93c5dfb9e5efb (T0 ERR164568, tumor LC_C19; HID 15–16), .org bbd44e69cb8906b532e99fe986da56af (T0 ERR164577, tumor LC_C28; HID 481–482) y bbd44e69cb8906b5cfa05873c66f5391 (T0 ERR164486, normal LC_C19; HID 483–484).
- Comparación con los featureCounts de la comparación de recortes (`only_both_ends` = true), en % de los pares crudos. **Cálculo con un comando, FUERA DE LOS SCRIPTS** (resúmenes nuevos leídos de la API; viejos de `resultados/comparacion_recortes/salidas_galaxy/T0_*/fc_resumen.tsv`; STAR de `metricas_por_combinacion.tsv`):

  | Muestra | STAR asignadas | featureCounts antes | featureCounts ahora | Singleton antes |
  |---|---|---|---|---|
  | ERR164568 (tumor LC_C19) | 71,51 | 60,80 | **73,16** | 34,91 |
  | ERR164577 (tumor LC_C28) | 67,48 | 48,61 | **68,76** | 58,25 |
  | ERR164486 (normal LC_C19, control) | 75,28 | 74,88 | **76,83** | 6,14 |

  El total de cada resumen no cambia (50 161 281; 75 530 762; 41 977 309): los pares Singleton se reparten entre asignadas y otras categorías. **Hipótesis confirmada:** la diferencia STAR − featureCounts en los tumores de la serie C se debía a los pares con un solo extremo alineado; contándolos, featureCounts queda 1,3–1,6 puntos **por encima** de STAR en las tres muestras (antes, 10,7 y 18,9 puntos por debajo en los tumores). En el normal casi no cambia (+1,95). Observación sin explicar: al contar los Singleton aparece `Unassigned_MappingQuality` (antes 0): 16,5 %, 26,8 % y 2,8 % de los pares crudos (hipótesis sin verificar: el extremo no alineado lleva calidad de mapeo 0 en el BAM). Hipótesis sin verificar sobre el origen de los Singleton: la cola de baja calidad de R2 en la serie C (etapa 1).
- Pendiente: (1) que esta comparación salga de un script (propuesta: ampliar `comparar_recortes.py`); (2) decisión del usuario sobre `only_both_ends` en el featureCounts de la producción (sensibilidad).
- 12:45 — **Decidido (usuario): featureCounts de la producción de Seo con `only_both_ends` = false** (cuenta también los pares Singleton), en todas las muestras. Pedidos: comunicarlo en la memoria (registrado en `notas_por_seccion.md`) y ver por qué hay más Singleton en los tumores que en los normales (pendiente). Pregunta del usuario sobre la calidad de mapeo: respondida en `preguntas_repaso.md` (el orden de los filtros explica por qué aparece; por qué esos Singleton tienen MAPQ < 10, sin explicar).
- 13:00 — **`comparar_recortes.py` ampliado (aprobado por el usuario):** modo `--descargar-singleton` (lista declarada `galaxy/featurecounts_con_singleton.tsv` con los 3 jobs; baja resumen, conteos y parámetros del job, y guarda los parámetros del featureCounts de referencia elegido por la verificación) y, en el cálculo, tabla `featurecounts_singleton.tsv` + sección del informe: % asignadas de STAR / featureCounts con pares completos / con Singleton, reparto de cada categoría antes y después, control de que el total no cambie, correlación de conteos STAR contra featureCounts con Singleton y parámetros distintos (la misma limpieza que el verificador; se espera solo `only_both_ends`). Prueba: escenario F nuevo (7 comprobaciones; control negativo con total distinto y dos parámetros distintos): **30 OK, 0 FALLA** en el entorno de Claude; la del verificador sigue en 28 OK. El modo de descarga no se puede probar sin conexión. Comprobación previa (comando fuera de los scripts, con los parámetros leídos de la API): en los 3 jobs la única diferencia con su referencia es `pe_parameters|only_both_ends`. Aviso: si se vuelve a correr `verificar_galaxy_recortes.py`, verá estos 3 featureCounts como no válidos (otro parámetro), y es lo correcto.
- 13:15 — Corridas del usuario: `probar_comparar_recortes.py` **30 OK, 0 FALLA**; `comparar_recortes.py --descargar-singleton` bajó los 3 resúmenes y conteos; el cálculo sigue eligiendo T0. **La sensibilidad de los Singleton ahora sale del script** (`resultados/comparacion_recortes/comparacion/comparacion_recortes.txt`, sección SENSIBILIDAD, y `featurecounts_singleton.tsv`): mismos números que el cálculo a mano de las 12:30 (featureCounts con Singleton 76,834 / 73,158 / 68,76 % contra STAR 75,277 / 71,514 / 67,477; diferencia +1,56 / +1,64 / +1,28 puntos); control del total: se cumple en las 3; parámetros distintos de la referencia: solo `pe_parameters|only_both_ends` en las 3; correlación de conteos STAR contra featureCounts con Singleton 0,996 / 0,996 / 0,997 (21 588–22 873 genes).
- 13:15 — **Decidido (usuario): la producción de Seo mide los pares Singleton con `samtools flagstat` sobre el BAM de STAR**, porque el featureCounts con `only_both_ends` = false ya no los informa. Sirve para el pedido de ver por qué hay más Singleton en los tumores. Se agrega al armar el workflow de producción.
- Nota: en la misma salida pegada por el usuario figuran corridas anteriores a la reestructura de carpetas (prueba del script 2 con 21 OK y el script 2 con `--inventario .../inventario_archivos.tsv`); las pruebas en R de la versión nueva (35, 36 y 28 comprobaciones) siguen sin correr.
- 13:20 — **Scripts 1 y 2 corridos por el usuario con la estructura nueva** (sin errores). Comprobado listando las carpetas: `inventario/tablas/` con las 15 tablas y `metricas/tablas/` con las 14; `metricas/figuras/` con las 4 figuras en PNG y PDF. Las tablas que existían antes tienen el mismo tamaño en bytes que con el nombre viejo (p. ej., 1b 98 497; 2b 252 028; 4base_extremos 2 274 972); `2a_tumor_contra_normal.tsv` es más grande que `metricas_tumor_normal.tsv` (3 079 contra 2 016 B) por las columnas del tamaño del efecto y el q. Arreglo menor: la consola mostraba cada ruta (`[1] "tablas/..."`) porque `guardar_tabla()` la devolvía visible; ahora la devuelve con `invisible()` (también `guardar_figura()`); no cambia ninguna salida ni las pruebas. Las pruebas en R de la versión nueva siguen sin resultado registrado.
- 13:20 — **Corrección del registro de las 13:15 (aclaración del usuario):** el usuario aprobó `samtools flagstat` pensando en **indagar unos pocos tumores**, no en agregarlo a todas las muestras de la producción. Queda sin decidir dónde se usa (propuesta de Claude en el chat). El usuario señala que **lo más urgente es el workflow de producción de Seo**.
- 13:25 — **Decidido (usuario): `samtools flagstat` en el workflow de producción de Seo, para todas las muestras.** Motivo: el plan purga los BAM después de cada tanda (no se puede medir después); cuesta segundos y deja un texto chico por muestra; con los 77 pares se puede comparar tumor contra normal por script. **Opcional:** contar en los BAM de la comparación de recortes (3 tumores y sus normales, en .org hasta ~3/12) cuál lectura del par no se alineó (R1 o R2), con `samtools view` por banderas, para la hipótesis de la cola de R2. Siguiente: comparación punto por punto del workflow de producción con lo registrado.
- 13:30 — **Comparación punto por punto del workflow de producción de Seo** (12 ítems decididos con su resolución; mostrada al usuario): sin Trimmomatic (T0); STAR igual a la rama T0 de la comparación; se guarda ReadsPerGene; featureCounts con `only_both_ends` = false; `samtools flagstat` nuevo; fasterq-dump 3.1.1 con las mismas opciones; GTF por historia con control de tamaño; almacenamientos de 30 días y permanente; prueba de LC_S1–S5 (tandas 03 y 04) antes de esas tandas; `procesar_tandas.py` a reescribir (hoy verifica con HISAT2); mismas tandas (piloto 2 pares, 01–07 de 10, 08 de 5); sin MultiQC. Pendientes A–F: servidores; reusar los 3 pares de la comparación; FastQC de las crudas; uniones quiméricas; tumores sin par; relanzamiento automático.
- 14:30 — **Decidido (usuario), punto A: la producción de Seo corre en usegalaxy.org y usegalaxy.eu en paralelo.** Motivos: plazo (en .org, más de un mes con ~4 trabajos a la vez); .eu tiene las mismas versiones e índice hg38canon (16/11) y su STAR dio parámetros idénticos a .org (17/11) y terminó en un solo intento. Se declara en la Metodología. Pendiente antes de lanzar: comprobar la cuota y los almacenamientos de .eu (la historia de .eu usaba el 3 % con 8,3 GB el 18/11, lo que sugiere una cuota de unos 250 GB; una tanda de 10 pares necesita del orden de 280 GB entre FASTQ y BAM; sin comprobar) y cómo se reparten las tandas.
- 14:35 — **Cuotas y almacenamientos (solo lectura, API de .org y .eu desde el navegador integrado, con acceso aprobado por el usuario):**
  - usegalaxy.eu: permanente 268,4 GB (usado 15,6 GB, 5 %); **temporal ("scratch") 2,2 TB, sin uso; se borra a los 60 días**; almacenamientos elegibles: `files38` (permanente, Freiburg), `s3_scratch_netapp01` (corto plazo, 60 días) y `s3_private_netapp01` (privado). La historia de .eu no tiene almacenamiento preferido, así que sus datos fueron al permanente.
  - usegalaxy.org: permanente 268,4 GB (usado 0,66 GB); **30 días 1,1 TB (usado 262,7 GB, 23 %: FASTQ y BAM de la comparación y la etapa 1)**; `corral4` (permanente) y `corral4-scratch` (30 días).
  - Conclusión: una tanda de 10 pares (del orden de 280 GB, estimado con ERR164568: FASTQ 6,8 GB + BAM 7,3 GB por corrida) entra en el temporal de cada servidor. Corrección de lo dicho a las 14:30: la cuota de .eu no es un problema si los intermedios van al temporal. En .eu hay que elegir `s3_scratch_netapp01` para los intermedios.
- 14:35 — **Decidido (usuario), punto B: se reusan los 3 pares de la comparación de recortes** (LC_C28, LC_C19, LC_S6: ERR164577, ERR164492, ERR164568, ERR164486, ERR164586, ERR164505), con su STAR T0 (parámetros idénticos a la producción, verificados por script en la comparación). Hay que declarar que vienen de la invocación de la comparación. Falta: featureCounts con Singleton para ERR164492 (BAM HID 267), ERR164586 (HID 287) y ERR164505 (HID 272) (los otros 3 ya están, 20/11); `samtools flagstat` en los 6 BAM; sacar las 6 corridas de las tandas 02 y 04 (registrar el cambio de las listas). Estado de los BAM (API, solo lectura): .org HID 267, 272, 282, 287 (creados el 4/11) y 425 (6/11), todos "ok", sin borrar, en el almacenamiento de 30 días → vencen alrededor del **4/12** (425: ~6/12; sin verificar si el plazo cuenta desde la creación o la última modificación); .eu HID 11, "ok", en el almacenamiento **permanente** (`files38`), no vence.
- 15:10 — **Decidido (usuario), punto C: FastQC de las lecturas crudas en la producción de Seo**, solo de las crudas y guardando solo `fastqc_data.txt` (sin HTML). Motivos: calidad de la cola de R2 por muestra para poner a prueba por script la hipótesis de los Singleton con los 77 pares; variables técnicas propias de Seo (anotadas como candidatas el 21/10); no se puede recuperar después porque los FASTQ se purgan por tanda. Los 3 pares reusados ya tienen FastQC de las crudas (etapa 1, `resultados/etapa1/`); al armar el workflow hay que comprobar que la versión de FastQC sea la misma o declarar la diferencia.
- 19:20 — **Decidido (usuario), punto D: se guardan las uniones quiméricas de STAR** (`Chimeric.out.junction`, ~32 MB por muestra, ~5 GB en total, en el almacenamiento permanente). La detección de quiméricos queda activada como en el GDC (no cambia los conteos por gen, 28/10). Motivo: permite la extensión opcional de fusiones (STAR-Fusion; EML4-ALK como validación del pipeline, 21/10) sin volver a alinear; no se recupera después de purgar los BAM.
- 19:20 — **Decidido (usuario), punto E: los 10 tumores de Seo sin normal** (`opcional_sin_par`: LC_C4, C6, C8, C13, C15, C23, C26, C27, C32, LC_S12) **se procesan al final**, como tanda 09 después de los 77 pares, **solo si el plazo lo permite**. Si se procesan, su uso en la prueba (sensibilidad en Seo, con el centrado calculado solo con los pares) se declara antes de verla. Si no se procesan, la exploración de Seo queda con 154 archivos y se declara.

## 2026-11-22 — Workflow de producción de Seo: última decisión previa
- 18:10 — **Decidido (usuario), punto F: relanzamiento automático ante fallas del servidor, hasta 5 relanzamientos por muestra, alternando entre .org y .eu.** Solo en las dos fallas de servidor ya vistas: error sin código de salida con el mensaje del servidor remoto ("Remote job server indicated a problem…"), y trabajo "ok" con salidas vacías. Con los mismos parámetros, comprobados por código; cada relanzamiento se anota en el registro. Cualquier otra falla (error de la herramienta, salidas que no pasan la verificación, sexto intento) detiene el script y avisa. Es un permiso dado de antemano solo para esta clase de relanzamiento; lanzar cada tanda sigue necesitando permiso. Lectura de Claude, a confirmar: "5" = relanzamientos (hasta 6 intentos en total); relanzar en el otro servidor implica procesar esa muestra completa allá (fasterq-dump incluido), y cada muestra queda registrada con el servidor que la produjo (como T0 ERR164568, 17/11).
- Con esto quedan decididos los puntos A–F de la comparación punto por punto del workflow de producción.
- 18:20 — **Versiones de las herramientas en los dos servidores (solo lectura; API `/api/tools/<id>/build` de .org y .eu).** Las cinco versiones que va a usar la producción están instaladas en **los dos** servidores, con los mismos programas por dentro:

  | Herramienta (versión de Galaxy) | Programa | .org | .eu | Última versión instalada |
  |---|---|---|---|---|
  | fasterq_dump 3.1.1+galaxy1 | sra-tools 3.1.1 | sí | sí | .org galaxy1; .eu galaxy2 |
  | FastQC 0.74+galaxy1 | fastqc 0.12.1 | sí | sí | galaxy1 en los dos |
  | rna_star 2.7.11b+galaxy1 | STAR 2.7.11b (samtools 1.18) | sí | sí | galaxy1 en los dos |
  | featurecounts 2.1.1+galaxy1 | subread 2.1.1 (samtools 1.21) | sí | sí | galaxy3 en los dos |
  | samtools_flagstat 2.0.8 | samtools 1.22 | sí | sí | 2.0.8 en los dos |

  **FastQC de la etapa 1:** el job que generó la colección 150 usó FastQC 0.74+galaxy1 (comprobado en la procedencia del dataset), y los `fastqc_data.txt` dicen FastQC 0.12.1: es **la misma versión** que la de la producción, así que los 3 pares reusados no necesitan otro FastQC. Como featureCounts y fasterq_dump tienen versiones más nuevas instaladas, el workflow tiene que fijar la versión exacta de cada herramienta (no tomar la última).
- 18:50 — Aclaración pedida por el usuario: los trabajos de los 3 pares reusados no son un análisis aparte (no son la calidad de las bases de los Singleton, que la responde la producción con FastQC y flagstat en los 77 pares); son completar esas 6 corridas con las dos salidas que la producción tiene y la comparación no (featureCounts con Singleton y flagstat). Se resuelven con un segundo workflow que arranca desde el BAM.
- 18:53 — **Aprobado (usuario) el diseño de los workflows de producción:** `LUAD_Seo_produccion_v1` (fasterq_dump 3.1.1+galaxy1 → aplanado → FastQC 0.74+galaxy1 sobre las crudas; STAR 2.7.11b+galaxy1 copia exacta del STAR T0 de la comparación → featureCounts 2.1.1+galaxy1 con `only_both_ends` = false → samtools_flagstat 2.0.8; salidas marcadas: log de la descarga, `fastqc_data.txt`, log de STAR, conteos por gen, uniones quiméricas, featureCounts y flagstat) y `LUAD_Seo_produccion_desde_BAM_v1` (featureCounts y flagstat idénticos, para las 6 corridas reusadas). Los `.ga` los genera un script, no se escriben a mano; después de importarlos (con permiso) se comparan por código con los parámetros que quedaron en cada servidor.
- 19:10 — Escritos `scripts/armar_workflow_produccion.py` y su prueba (14 OK, 0 FALLA en el entorno de Claude; workflows reales: STAR con estado idéntico, featureCounts con una sola diferencia, `only_both_ends` True → False). Nombre de la salida de flagstat (`output1`) tomado del XML de la herramienta en el Tool Shed (versión 2.0.4; sin verificar en la 2.0.8: lo comprueba el control después de importar). Falta: que el usuario corra la prueba y genere los `.ga`; importarlos en .org y .eu; script de control después de importar.
- 19:05 — Propuesta del plan de producción por script (`armar_plan_produccion.py`; comparación punto por punto mostrada al usuario): universo desde `diseno_corridas_Seo.tsv`; composición de tandas del 20/10 sin las reusadas; reusadas derivadas de la verificación; tandas enteras por servidor (tumor y normal juntos), alternando .org y .eu, con informe de balance serie × servidor; lecturas y bases de ENA por corrida para comprobar que la descarga esté completa. **Corrección:** Claude dijo que `read_count` y `base_count` de ENA ya estaban en el repositorio; no están (el `filereport` guardado no tiene esas columnas): el script tiene que bajarlos de ENA en la computadora del usuario.
- 19:10 — **Decidido (usuario): par LC_C19 con servidor mixto, opción (a)**: el STAR del tumor (ERR164568) corrió en .eu y el del normal (ERR164486) en .org; se acepta y se declara (mismas versiones; 76 parámetros de STAR iguales; FASTQ de entrada idénticos byte por byte). En el plan figura como "servidor mixto".
- 19:15 — **Decidido (usuario): LC_S1–LC_S5.** Al empezar la producción se prueba la descarga de los tumores sin FASTQ en ENA (ERR062334–ERR062338). Si no se logra descargarlos, **los 5 tumores se excluyen directamente** y sus **5 normales se usan como se usan los tumores sin normal** de Seo: fuera de la selección y del entrenamiento (solo pares), opcionales en la prueba y procesados al final, si hay tiempo. Seo quedaría con 72 pares. Reemplaza, en lo que se contradiga, la secuencia del 18/11 (originales → resubidas ERR318891–895 → excluir). Pendiente de confirmar por el usuario: si "directamente" significa no intentar las resubidas.
- 19:20 — Conteo pedido por el usuario (comando sobre los archivos del repositorio, fuera de los scripts): 164 muestras en el diseño (87 tumores, 77 normales); 168 corridas en el informe de ENA de PRJEB2784 (164 del diseño + 4 excluidas) más las 5 resubidas fuera del informe = 173 corridas; 163 corridas con FASTQ en ENA (2 archivos cada una: 326); sin FASTQ, las 5 originales de LC_S1–S5. Si las resubidas tienen FASTQ en ENA no está comprobado.
- 19:22 — **Decidido (usuario): se mantiene el intento con las resubidas** (ERR318891–895) para LC_S1–S5, como el 18/11, y antes de Galaxy se consulta en ENA si tienen FASTQ y si sus lecturas y bases coinciden con las originales. Orden: original → resubida (con las mismas bases en ENA) → si ninguna baja, tumor excluido y su normal a la tanda final opcional. Con esto queda aprobado el plan de producción por script, con LC_S1–S5 en una tanda propia ("lote_2011").
- 19:45 — Escritos `scripts/armar_plan_produccion.py` (modo `--descargar-ena` y modo plan; reglas R1–R6 en la cabecera), su prueba (19 OK, 0 FALLA en el entorno de Claude; escenarios con reusadas y servidor mixto, lote 2011 sin prueba, con la original, con la resubida, sin ninguna, bases distintas, pares incompletos, corrida ajena a una lista, ENA simulado) y la tabla declarada `datos/diseno/reemplazos_lote2011.tsv` (original → resubida, fuente: `identificacion_corridas_Seo.md` §4). **Corrida de prueba con los datos reales y un archivo de ENA vacío (fuera de los scripts del usuario; solo para ver la forma):** 164 corridas; reusadas 6 (LC_C19 mixto); tandas piloto org (2 pares), 01 eu (10), 02 org (8), 03 eu (6), 04 org (8), 05 eu (10), 06 org (10), 07 eu (10), 08 org (5), lote_2011 eu (5, espera prueba), 09 opcional org (10 tumores); **balance de pares: .org serie C 9 / S 24 (33 pares), .eu C 16 / S 25 (41 pares)**: la alternancia deja más carga y más serie C en .eu (a revisar con el usuario).
- 19:30 — **Corridas del usuario:** prueba de `armar_plan_produccion.py` **19 OK, 0 FALLA**; `--descargar-ena` bajó 168 corridas de PRJEB2784 y las 5 resubidas (`datos/metadatos/ena_conteos_Seo.tsv`, 173 filas); plan generado (`resultados/produccion_seo/plan_produccion.txt`): mismas tandas y balance que la corrida de prueba (.org C 9 / S 24; .eu C 16 / S 25); 10 listas; **todas las corridas a descargar tienen lecturas en ENA** (el control de descarga completa es posible para todas). **Hallazgo sobre LC_S1–S5 (informe del script, sección "Lote 2011"):** en ENA las 5 originales (ERR062334–338) figuran con **0 lecturas y 0 bases** y solo los archivos subidos S52–S56; las 5 resubidas (ERR318891–895) **tienen FASTQ** (dos archivos de 3,3–4,9 GB cada una), lecturas y bases (p. ej., ERR318891: 35 853 815 lecturas, 7 242 470 630 bases = 202 por par), otro experimento (ERX292039–043) y **sus archivos subidos se llaman `LC_S1_cRNA_sequence_R1.txt.gz` … `LC_S5_cRNA…`** (el patrón de nombre del paso 4 de la identificación, que las originales no tenían). Consecuencia: la regla "mismas bases en ENA" no se puede aplicar (las originales dan 0 en ENA); el "mismo número de bases" del 20/10 venía de SRA Explorer (NCBI), no de ENA. A decidir con el usuario.
- 19:45 — **Aprobado (usuario), después de una explicación detallada:** nuevo control de equivalencia original → resubida para LC_S1–S5, en reemplazo de "mismas bases en ENA" (imposible: ENA da 0 para las originales). Se acepta la resubida si (a) su archivo subido dice `<paciente>_cRNA` y (b) NCBI (ficha del SRA: pares y bases) da el mismo tamaño para la original; si NCBI no tiene contada la original, se acepta solo por el nombre y se declara; si da otro tamaño, el script se detiene. Motivo de consultar NCBI: fasterq-dump baja de NCBI, y el "mismo número de bases" del 20/10 salió de SRA Explorer (NCBI), listado que no quedó guardado.
- 20:05 — `armar_plan_produccion.py` ampliado: `--descargar-ena` también consulta NCBI (E-utilities: búsqueda por accesión y ficha *runinfo*) para las 5 originales y las 5 resubidas y guarda `datos/metadatos/ncbi_runinfo_lote2011.tsv` (`--ncbi`); el informe muestra, por paciente, ENA y NCBI de la original y la resubida, el nombre del archivo subido de la resubida y si pasa el control. Prueba: **23 OK, 0 FALLA** en el entorno de Claude (escenarios nuevos: tamaño distinto en NCBI, sin ficha de NCBI, nombre de otro paciente, ficha de NCBI simulada). Corrida de prueba con el ENA real del usuario y sin NCBI (fuera de los scripts del usuario): las 5 resubidas pasan "solo por el nombre" (`LC_S1_cRNA_sequence_R1.txt.gz` … `LC_S5_cRNA…`).
- 19:50 — **Corridas del usuario:** prueba de `armar_plan_produccion.py` **23 OK, 0 FALLA**; `--descargar-ena` con NCBI (`datos/metadatos/ncbi_runinfo_lote2011.tsv`); plan regenerado. **Resultado (informe del script, sección "Lote 2011"): NCBI tiene contadas las 5 originales, con exactamente los mismos pares y bases que su resubida** (LC_S1 35 853 815 pares / 7 242 470 630 bases; LC_S2 44 654 797 / 9 020 268 994; LC_S3 52 449 083 / 10 594 714 766; LC_S4 48 421 741 / 9 781 191 682; LC_S5 46 449 533 / 9 382 805 666), y los archivos subidos de las resubidas se llaman `LC_Sx_cRNA`: **las 5 pasan el control de equivalencia por las dos evidencias**. Confirma por script lo visto el 20/10 con SRA Explorer. Como fasterq-dump baja de NCBI y NCBI tiene procesadas las originales, es probable que la prueba de descarga con las originales funcione (sin comprobar). Balance sin cambios (.org C 9 / S 24; .eu C 16 / S 25).
- 19:52 — **Decidido (usuario): se deja la alternancia simple de servidores** (regla R5 sin excepciones): .org 33 pares (serie C 9, S 24), .eu 41 pares (C 16, S 25), sin contar reusadas ni opcionales. Se descartó mover la tanda 03 a .org (propuesta de Claude para equilibrar carga y serie C). El desbalance de serie entre servidores se declara; la serie es de nivel paciente y el servidor queda igual dentro de cada par (salvo LC_C19, mixto).
- 19:55 — **El usuario generó los workflows** con `armar_workflow_produccion.py` (`galaxy/workflows/LUAD_Seo_produccion_v1.ga`, `LUAD_Seo_produccion_desde_BAM_v1.ga`, `armado_workflow_produccion.txt`). Comprobado: el contenido es idéntico al generado en el entorno de Claude (mismo MD5 sin contar los fines de línea); en Windows quedaron con fin de línea CRLF. Arreglo: el script ahora escribe siempre LF (mismos bytes en Windows y Linux); prueba 14 OK. Hay que volver a generarlos antes de importar.
- 20:10 — Escrito `scripts/importar_workflows.py` (aprobado el 22/11 junto con la importación): `--importar` importa cada `.ga` en .org y .eu (claves en las variables del entorno), registra el id y el sha256 del `.ga` en `galaxy/workflows_importados.tsv`, baja la copia que guardó cada servidor y la compara paso por paso con el `.ga` (herramienta y versión, parámetros, conexiones, salidas marcadas) y las dos copias entre sí; los parámetros que el servidor agrega con su valor por defecto se informan como "completados" (se comprueban después en cada trabajo); cualquier otra diferencia da "NO COINCIDE" y el resultado dice no lanzar la producción. Sin `--importar`, solo controla (avisa si el `.ga` cambió desde que se importó). Prueba con un Galaxy simulado: **9 OK, 0 FALLA** en el entorno de Claude.
- 20:01 — **Importación rechazada por usegalaxy.org** (corrida del usuario; antes, prueba de `probar_importar_workflows.py` **9 OK, 0 FALLA** en su computadora): `400 Invalid step UUID4 '3537c537-cc15-5817-8692-e099fcf8845c'`, que es el uuid del paso 0 (lista de corridas) del workflow principal. Causa: error de Claude en `armar_workflow_produccion.py`, que generaba los uuid con `uuid5` (versión 5) para que fueran reproducibles, y Galaxy exige versión 4. El error ocurrió en la primera importación (workflow principal en .org), antes de anotar el registro: no quedó nada registrado (Galaxy respondió 400, así que no debería haber guardado el workflow; sin comprobar en la cuenta).
- 20:10 — **Corregido:** los uuid se siguen derivando del nombre (uuid5) pero con los bits de versión 4 (`uuid.UUID(bytes=…, version=4)`): siguen siendo reproducibles y son UUID4 válidos. `importar_workflows.py` ahora comprueba, **antes de conectarse**, que todos los uuid del `.ga` (workflow, pasos, salidas marcadas) sean de versión 4 y no se repitan. Pruebas en el entorno de Claude: `probar_armar_workflow_produccion.py` **15 OK** (nueva: uuid de versión 4 y sin repetir); `probar_importar_workflows.py` **10 OK** (escenario G nuevo: el uuid rechazado por Galaxy → se detiene sin conectarse ni registrar). Falta: que el usuario corra las pruebas, regenere los `.ga` y vuelva a importar.

## 2026-11-23 — Workflows de producción importados y controlados
- 08:04 — **Importación corrida por el usuario** (`importar_workflows.py --importar`; antes regeneró los `.ga` con la corrección de los uuid). Registro `galaxy/workflows_importados.tsv` (4 filas) e informe `resultados/produccion_seo/control_importacion.txt`:

  | Workflow | .org | .eu | sha256 del `.ga` |
  |---|---|---|---|
  | LUAD_Seo_produccion_v1 | f912e661fee3d39d | 2a2dd5e1a4f4323a | 9edd433af931… |
  | LUAD_Seo_produccion_desde_BAM_v1 | 89a90413144f51ab | 098c1fd19d3e1be0 | efcc5603e7b5… |

  **Resultado: todas las copias coinciden con el repositorio** y entre los dos servidores (herramientas y versiones, parámetros, conexiones y salidas marcadas, incluida la de flagstat `output1`, que se conservó al importar en los dos servidores).
- Único parámetro completado por los servidores: en STAR, `perf = {}` (sección vacía de parámetros de rendimiento), en .org y en .eu. No es un cambio nuestro: el `.ga` de la comparación de recortes tampoco tiene `perf` (comprobado con un comando sobre los dos `.ga`, fuera de los scripts), y en el trabajo de STAR de referencia Galaxy lo completó al correr con los valores por defecto `perf.outBAMsortingBinsN = 50` y `perf.winAnchorMultimapNmax = 50` (`galaxy/parametros_referencia_STAR_T0_ERR164568_org.json`). Se comprobará en cada trabajo de la producción al verificar sus parámetros contra la referencia.
- Comprobado con un comando (fuera de los scripts): los `.ga` de la computadora del usuario son idénticos byte por byte a los que genera el script en el entorno de Claude.
- Siguiente: reescribir `procesar_tandas.py` (comparación punto por punto antes), prueba de descarga del lote 2011 y workflow desde BAM para las 6 corridas reusadas (BAM de .org vencen ~4/12).
- 08:15 — **Comparación punto por punto de la reescritura de `procesar_tandas.py`** (mostrada al usuario): 14 puntos ya decididos (invocación por tanda; listas del plan con control contra `plan_produccion.tsv`; una tanda por servidor a la vez; almacenamientos por servidor; GTF por historia con control de tamaño; workflow por el id registrado y sha256; verificación por código: salidas no vacías, descarga completa contra `read_count` de ENA en FastQC y en la entrada de STAR, versiones y parámetros contra referencia; relanzamiento F; descarga; purga solo si pasa; registro; permiso por tanda; sin Trimmomatic/HISAT2/MultiQC; claves en el entorno) y 9 por decidir (D1 relanzamiento; D2 historias; D3 parámetros de herramientas sin trabajo de referencia; D4 umbrales de calidad; D5 qué se purga y BAM para variantes; D6 carpetas; D7 reusadas desde BAM; D8 prueba del lote 2011; D9 unir matrices). Estado de las 164 corridas en el plan (comando sobre `plan_produccion.tsv`, fuera de los scripts): piloto 4, tandas 01–08 134, reusadas 6, lote_2011 10 (espera prueba), tanda_09_opcional 10.
- 08:17 — **D1 decidido (usuario):** relanzamiento = invocación nueva del workflow con una lista de una sola corrida (la que falló), en el otro servidor; solo la corrida, no el par (el par queda "mixto", declarado); hasta 5 relanzamientos (6 intentos). Siguiente: D2.
- 08:23 — **D2 decidido (usuario):** una historia de producción por servidor con almacenamiento preferido permanente (GTF y listas no vencen); intermedios al temporal y salidas marcadas al permanente en cada invocación; relanzamientos a la historia del otro servidor; búsqueda por nombre exacto (dos con el mismo nombre → se detiene); tamaño del GTF comprobado antes de cada tanda. El usuario pidió **un control completo y detallado del proyecto (coherencia, robustez, reglas de trabajo, prioridades) a las 12:30** (agendado). Siguiente: D3.
- 08:25 — **D3 decidido (usuario):** parámetros de cada trabajo con las reglas R-a (lo que fija el `.ga`), R-b (lo que completa el servidor, igual en toda la producción y en los dos servidores; referencia guardada por herramienta en `galaxy/referencia_produccion_<herramienta>.json`) y R-c (STAR y featureCounts contra sus trabajos de referencia validados). Incumplimiento → se detiene (no se relanza). Siguiente: D4.
- 08:30 — **D4 decidido (usuario): opción (a), sin umbrales de calidad en el procesamiento** (solo integridad; métricas al informe sin juicio; la purga sigue). Descartada (b) (alarma con únicas < 50 % u hebra fuera de 0,4–0,6). Valores de referencia de la comparación (T0, leídos de `metricas_por_combinacion.tsv` con un comando, fuera de los scripts): únicas 82,3–92,4 %, asignadas 67,5–77,3 %, hebra 0,500–0,505. Nota para el control de las 12:30: en el registro de D3, el primer envío a la computadora escribió la versión anterior de los tres archivos (lo detectó la comparación byte por byte; se reenvió). Siguiente: D5.
- 08:33 — **D5 decidido (usuario):** se purga todo lo no marcado de cada invocación (FASTQ, aplanado, BAM, empalmes, HTML), nunca lista ni GTF; solo con la tanda entera verificada (intentos fallidos, al pasar su relanzamiento); solo con `--purgar` (sin la opción, lista con tamaños; con ella, la lista queda en el registro); ningún BAM se guarda para variantes (cierra el pendiente del 18/11). Siguiente: D6.
- 08:37 — **D6 decidido (usuario):** salidas por corrida en `TFM/datos_seo/muestras/<ERR>/`, fuera del repositorio (~6 GB, sobre todo uniones quiméricas; `--datos` sin valor por defecto), con nombres fijos y `trabajos.json`; informes chicos en `resultados/produccion_seo/`; las 6 reusadas reciben copia de su STAR y su FastQC con `origen.tsv` (sha256). Corrige la propuesta inicial (`resultados/produccion_seo/muestras/`), que no tenía en cuenta el tamaño en el repositorio. Siguiente: D7.
- 08:42 — **D7 decidido (usuario):** modo `--reusadas` (BAM desde `resumen_por_muestra.tsv`; workflow desde BAM en las historias viejas: 5 en .org, 1 en .eu; las 6 corridas; verificación D3; control de conteos idénticos en las 3 con featureCounts con Singleton del 21/11; salidas a `datos_seo` con copia de STAR y FastQC; sin purga). Datos de los BAM leídos de `resumen_por_muestra.tsv` y `jobs_verificados.tsv` con un comando, fuera de los scripts. Siguiente: D8.
- 08:51 — **D8 decidido (usuario):** modo `--prueba-descarga` con las 5 originales del lote 2011 (cambia "una sola corrida" del 18/11), solo fasterq-dump en la historia de producción de .eu, resubida si falla la original, "ok" = pares iguales a NCBI, tabla `prueba_descarga_lote2011.tsv` para la regla R4, purga con `--purgar`. **Ajuste por pregunta del usuario** ("si descargamos de NCBI, ¿por qué importa que ENA figure con 0?"; respuesta: para la descarga no importa; solo era la fuente del conteo de referencia): la referencia del control de descarga completa pasa a ser NCBI para las 164 corridas, con ENA al lado y diferencias listadas. Siguiente: D9.
- 08:55 — **D9 decidido (usuario):** la unión de las salidas de Seo (matrices de STAR y featureCounts, resumen de STAR con formato del GDC, diseño) va a un script aparte, escrito cuando terminen las primeras tandas, con comparación punto por punto previa contra la exploración; se quita `--unir` de `procesar_tandas.py`. **Quedan decididas D1–D9.**
- 09:05 — **Control de registros pedido por el usuario** (¿quedó todo lo decidido en su archivo, según las reglas de trabajo?). Revisado lo del 22 y 23/11 contra diseño §1, bitácora, estado, preguntas de repaso, notas para la memoria, versiones, README, identificación de corridas y conceptos. Estaba bien: las decisiones D1–D9 en diseño §1, bitácora y estado. **Faltaba, y se agregó ahora:** (1) `preguntas_repaso.md`: 7 preguntas del usuario del 22 y 23/11 (origen de las listas del plan; para qué eran los trabajos de los 3 pares; control de importación; LC_S1–S5 y NCBI; qué se bajaba de ENA; cuántas corridas hay con las resubidas; por qué importa ENA si se descarga de NCBI); (2) `memoria/notas_por_seccion.md`: Metodología de la producción de Seo (dos servidores, versiones, workflows, reusadas, LC_S1–S5, relanzamiento, sin umbrales de calidad, purga, referencia NCBI, datos fuera del repositorio); (3) `conceptos_explicados.md` §16 (Galaxy: historias, almacenamientos, purga de archivos compartidos, UUID, parámetros completados); (4) `versiones.md`: estado real de las pruebas (plan 23 OK corrida por el usuario; generador 15 y importador 10 sin corrida del usuario registrada) y la reescritura planificada de `procesar_tandas.py`; (5) `README.md`: la fila de `procesar_tandas.py` describía la versión del 21/10; (6) `identificacion_corridas_Seo.md` §4: D8; (7) `estado_actual.md`: el "Siguiente paso inmediato" era del 20/11; (8) en `diseno_analisis.md` §1, notas de reemplazo (sin borrar) en textos que ya no valen: prueba de LC_S1–S5 "antes de las tandas 03 y 04", tandas de `datos/listas_corridas/`, "pendiente: reparto de las tandas", "pendiente de confirmar las resubidas", "número de bases" y "una sola corrida".
- 09:30 — Pregunta del usuario: cómo ejecutar comandos de Anaconda Prompt cuando escribe desde el celular. Respuesta en el chat (sin decisión): hace falta la computadora encendida con la app de escritorio abierta y este chat vinculado; hoy la sesión no tiene la consola de la computadora entre sus herramientas (sí la tuvo antes en esta conversación); la alternativa es el control de la pantalla (escribir en Anaconda Prompt), más lento. En cualquier caso cada comando se sigue pidiendo con permiso.
- 10:15 — **`procesar_tandas.py` reescrito, etapa 1** (partes comunes + modo `--reusadas`, D7) y prueba nueva `probar_procesar_tandas.py` (Galaxy simulado con los workflows reales y la referencia real de STAR): **22 OK, 0 FALLA** en el entorno de Claude. Antes de escribir la prueba se comprobaron las reglas D3 con parámetros reales (comando fuera de los scripts): featureCounts sin diferencias contra el trabajo con Singleton del 21/11 y entre .org y .eu; STAR sin diferencias contra la referencia (77 valores) y con 3 valores completados por el servidor (`outWigStrand`, `perf` ×2). Detalle de implementación declarado en el script: en `--reusadas` no hay relanzamiento automático (el BAM existe en un solo servidor; D1 no aplica): ante cualquier falla se detiene; además se baja la salida de uniones quiméricas del STAR reusado (D6 la incluye) y `log_descarga.txt` figura "NO DISPONIBLE" en `origen.tsv`. Las llamadas a la API real de Galaxy no se pudieron probar en el entorno de Claude: el primer paso del usuario es `--sin-lanzar` (solo lectura).
- 10:05 — Pregunta del usuario (más detalle sobre "log_descarga.txt NO DISPONIBLE" en las reusadas). Respuesta: el log es la salida de texto de fasterq-dump (accesión, errores, lecturas), marcada en el workflow de producción; las 6 reusadas no pasaron por ese workflow (5 se bajaron en la etapa 1, 28/10, en .org, almacenamiento de 30 días, vence ~27/11; ERR164568 el 17/11 en .eu, permanente). Claude había puesto "NO DISPONIBLE" sin buscarlo (simplificación no decidida). Además se detectó que `--reusadas` no comprobaba la descarga completa contra la referencia, como el resto de la producción.
- 10:08 — **Aprobado (usuario):** (1) buscar el log por la procedencia (STAR → entradas → fasterq-dump), bajarlo una vez por trabajo o declarar el motivo si no está; (2) descarga completa también para las reusadas (FastQC de la etapa 1 contra NCBI). Para (2) se adelanta parte de D8 en `armar_plan_produccion.py`: ficha de NCBI de las 164 corridas y columnas `pares_referencia` y `fuente_referencia` en el plan.
- 10:15 — Hecho. `armar_plan_produccion.py`: `consultas_ncbi()` (lote 2011 + diseño, sin repetir), `descargar_ncbi()` generalizado con reintentos, R6 con referencia NCBI → ENA y listado de diferencias ENA–NCBI en el informe; prueba **28 OK** (5 nuevas). `procesar_tandas.py --reusadas`: control 3b (FastQC R1 y R2 contra `pares_referencia`, antes de lanzar) y 3c (log por la procedencia, `logs_descarga/` en `datos_seo` como caché, copia en cada carpeta con "menciona <ERR>"); prueba **28 OK** (6 nuevas). Las dos, en el entorno de Claude. Nota: el FastQC de ERR164568 es el de la etapa 1 (descarga de .org); su STAR corrió en .eu con una descarga propia, idéntica byte por byte (17/11).
- 10:19 — Pregunta del usuario ("es importante saber cómo las obtuvimos"): cómo se obtienen los ERR que recibe fasterq-dump en Galaxy. Recorrido explicado: GEO (GSM → ERX por `Sample_relation`) y ENA (ERX → ERR) → `identificar_corridas.py` (164/164 cruzadas; 159 verificadas por el nombre del archivo subido; 4 excluidas) → diseño y listas del 20/10 → listas usadas (piloto, etapa 1 con `sortear_pares.py`, comparación por filtrado de la colección 96, ERR164568 escrito a mano en .eu) → producción: listas del plan (`armar_plan_produccion.py`) subidas a la historia y pasadas a fasterq-dump como lista de accesiones. **Puntos manuales o débiles, A ANALIZAR DESPUÉS (pedido del usuario, 10:26; sin decidir):** (1) las dos fuentes (`GSE40419_series_matrix.txt` de GEO y `filereport_read_run_PRJEB2784.tsv` de ENA) se bajaron a mano el 20/10; están guardadas pero no hay script que las vuelva a bajar y compare; (2) las resubidas ERR318891–895 se encontraron el 20/10 en un listado de SRA Explorer que no quedó guardado; `datos/diseno/reemplazos_lote2011.tsv` lo escribió Claude a mano el 22/11 desde `identificacion_corridas_Seo.md` §4 (la equivalencia sí se comprobó por script: nombre y NCBI); (3) el tamaño que eligió el piloto también vino de ese listado de SRA Explorer; (4) ERR164568 se escribió a mano en el formulario de fasterq-dump de .eu el 17/11 (compensado por el control byte por byte contra .org); (5) el vínculo GSM → ERX depende del enlace de GEO (respaldado por el nombre del archivo subido en 159 de 164; las 5 del lote 2011, recién el 22/11 por NCBI). Propuesta de Claude no aceptada por ahora: un modo de `identificar_corridas.py` que baje GEO y ENA por script y avise diferencias con los archivos guardados.
- 10:31 — **Pedido del usuario, registrado para analizar después (sin responder todavía):** necesita saber (a) de qué bibliografía salieron los códigos del estudio (GEO GSE40419 y ENA PRJEB2784 / ERP001058); (b) por qué se bajó el *Series Matrix File* de GEO; (c) la lógica del camino seguido para identificar las corridas. Se suma al pendiente de las 10:19 (origen de los ERR).
- 10:37 — **Corrida del usuario:** `armar_plan_produccion.py --descargar-ena --diseno …`: ENA (PRJEB2784 168 corridas + 5 resubidas) y **NCBI: 169 de 169 accesiones con ficha** (`datos/metadatos/ncbi_runinfo_Seo.tsv`); las 5 originales del lote 2011, igual que el 22/11 (mismos pares y bases que su resubida). La prueba del plan (paso 1) no figura en la salida pegada. Pregunta del usuario: por qué hace falta consultar ENA si la referencia es NCBI (respuesta en `preguntas_repaso.md`). Siguiente: regenerar el plan (paso 3).
- 10:39 — Prueba de `armar_plan_produccion.py` corrida por el usuario: **28 OK, 0 FALLA**.

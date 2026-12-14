% Detección de biomarcadores de expresión génica en adenocarcinoma de pulmón mediante un pipeline reproducible de RNA-seq y validación funcional
% Joaquín Ezequiel Pena
% Trabajo Fin de Máster — Máster en Bioinformática (CEMP) — Diciembre de 2026

# Resumen

[COMPLETAR al final, con los resultados de las tres rotaciones: problema, datos, procedimiento, rendimiento en las cohortes de prueba, estabilidad, función biológica y conclusión principal, en no más de 300 palabras.]

# 1. Introducción

## 1.1. El problema: distinguir el tumor del tejido que lo rodea

El cáncer de pulmón es una de las principales causas de muerte por cáncer en el mundo [@GLOBOCAN 2022] [@Siegel 2026], y el adenocarcinoma es su subtipo histológico más frecuente. [VERIFICAR las cifras en GLOBOCAN 2022 y Siegel 2026 antes de agregar números.] Entre las preguntas que la transcriptómica puede responder sobre este tumor, la más elemental es qué genes cambian su expresión cuando el tejido pulmonar se vuelve tumoral. Responderla con un conjunto pequeño de genes, un panel, tiene dos usos: como herramienta de clasificación y, sobre todo, como punto de partida para entender qué procesos biológicos separan al tumor del tejido del que proviene.

La secuenciación de ARN (RNA-seq) mide la expresión de todo el transcriptoma en una sola corrida y, además, permite detectar variantes y fusiones [@Prodduturi 2018]. Hoy existen cohortes públicas grandes de adenocarcinoma de pulmón con RNA-seq de tumores y de tejido normal adyacente: la del consorcio TCGA [@TCGA LUAD], la del consorcio CPTAC [@CPTAC LUAD], ambas distribuidas por el Genomic Data Commons (GDC) [@GDC Heath 2021], y la de Seo y colaboradores, de pacientes coreanos [@Seo 2012]. Las tres permiten, en principio, buscar genes que distingan tumor de normal y comprobar si lo que se encuentra en una se repite en las otras.

En este trabajo comparamos siempre el tumor con el tejido normal **adyacente** del mismo paciente. Esa elección define el alcance: el panel que se busca distingue adenocarcinoma de pulmón vecino, no cáncer de pulmón en general ni tumor de lesión benigna, que es el escenario clínico real. El tejido adyacente tampoco es tejido sano; volvemos sobre esta limitación en la Discusión.

## 1.2. Estado del arte: cómo se seleccionan genes para clasificar

Los trabajos que buscan biomarcadores de expresión siguen, en general, un mismo esquema: genes diferencialmente expresados, un método que reduce la lista, uno o varios clasificadores y un análisis de enriquecimiento funcional. KnowSeq lo implementa como un flujo completo [@KnowSeq]; ECMarker agrega un modelo interpretable y validación funcional y clínica en TCGA [@ECMarker]. Los métodos de reducción se suelen agrupar en filtros, envoltorios, integrados e híbridos [@Alharbi 2023]. Una distinción útil para nuestro diseño es la de Nilsson y colaboradores: algunos métodos buscan **todos** los genes relevantes y otros el conjunto **mínimo** que predice bien [@Nilsson], y por eso dos métodos razonables pueden elegir genes distintos. Combinar varios métodos en un consenso es una forma de aprovechar esa diferencia [@Saeys] [@Abeel]. En adenocarcinoma de pulmón, Abdelwahab y colaboradores combinaron tres métodos de selección sobre TCGA-LUAD para distinguir tumor de normal [@Abdelwahab 2022], y otros trabajos recientes entrenan paneles diagnósticos con cohortes de GEO y TCGA [@Wu 2025] [@Wu 2026].

En la comparación tumor contra normal es habitual encontrar precisiones cercanas al 100 % (p. ej., la tabla 4 de [@Alharbi 2023]). El problema no es el número, sino cómo se obtiene. Tres trampas conocidas lo inflan:

- **Sesgo de selección.** Si los genes se eligen con todos los datos y después se estima el rendimiento por validación cruzada, los pacientes de prueba ya participaron de la elección. Ambroise y McLachlan mostraron que así se obtienen errores casi nulos incluso sin señal real; la selección tiene que repetirse dentro de cada grupo de la validación cruzada [@Ambroise].
- **Validación dentro de un solo estudio.** La validación cruzada dentro de una cohorte sobreestima el rendimiento que se obtiene en otro estudio [@Bernau 2014]; entrenar con varios estudios mejora la replicabilidad [@Patil 2018].
- **Efectos técnicos alineados con la condición.** Si los tumores y los normales se procesaron de manera distinta (en otro lote, con otra calidad de ARN, con otro tiempo de isquemia), un gen puede separar las clases por un artefacto [@Leek 2010] [@Dvinge 2014] [@Gallego Romero 2014] [@Ferreira 2018]. Corregir ese efecto después no es inocuo: con grupos desbalanceados entre lotes, la corrección en dos pasos exagera la confianza de las pruebas posteriores [@Nygaard].

Una cuarta observación cambia cómo se leen los resultados. Ein-Dor y colaboradores mostraron que, con los tamaños de muestra habituales, la lista de genes seleccionada cambia mucho al cambiar los pacientes, aunque el rendimiento casi no cambie [@Ein-Dor]; paneles distintos pueden predecir igual de bien [@Fan 2006], porque comparten procesos biológicos más que genes [@Reyal 2008]. Por eso la estabilidad del panel se mide aparte de su rendimiento [@Meinshausen], y la comparación entre paneles conviene hacerla también a nivel de vías.

## 1.3. Lo que este trabajo agrega

Este trabajo no propone un método nuevo. Su aporte es el **diseño**: un procedimiento de selección fijado antes de mirar los resultados, aplicado a tres cohortes independientes que rotan entre entrenamiento y prueba, con la selección repetida dentro de cada partición, con una revisión explícita de las variables técnicas y clínicas que podrían explicar el panel, y con la validación funcional hecha sobre cada cohorte por separado. Además, una de las cohortes (Seo) se procesó desde las lecturas crudas, con la misma cadena del GDC, en una plataforma pública (Galaxy) [@Galaxy 2024], y todo filtro, hallazgo y decisión queda registrado por un script que genera su propio informe.

# 2. Objetivos

## 2.1. Objetivo general

Identificar, con un procedimiento reproducible, un panel de genes cuya expresión distinga el adenocarcinoma de pulmón del tejido pulmonar normal adyacente en cohortes independientes, y caracterizar su función biológica.

## 2.2. Objetivos específicos

1. Obtener la expresión génica de tumores y tejido normal adyacente de tres cohortes públicas independientes, con un procesamiento reproducible y documentado.
2. Seleccionar, en cada cohorte, un conjunto reducido de genes cuya expresión discrimine el tumor del tejido normal adyacente.
3. Evaluar la capacidad discriminativa de los genes seleccionados en cohortes no usadas para seleccionarlos.
4. Cuantificar la estabilidad de los genes seleccionados ante cambios en los pacientes y entre cohortes.
5. Examinar si los genes seleccionados se asocian con las variables técnicas disponibles de las muestras.
6. Caracterizar la función biológica de los genes del panel y su relación conocida con el adenocarcinoma de pulmón.

# 3. Metodología

La Figura 1 resume el flujo de trabajo. [COMPLETAR: Figura 1, esquema del flujo: tres cohortes → conjunto de análisis → S por cohorte (A1, A2) → rotaciones (B, C, D) → revisión del panel → validación funcional.] Cada paso se implementó en un script de R o de Python que deja un informe de texto, las tablas que cita y sus figuras; cada script tiene una prueba con datos inventados que comprueba que encuentra lo que se armó a propósito (control positivo) y que no encuentra lo que no está (control negativo). El código está disponible en [COMPLETAR: enlace al repositorio].

## 3.1. Cohortes y datos

Usamos tres cohortes públicas de adenocarcinoma de pulmón con tumor y tejido normal adyacente secuenciados por RNA-seq:

- **TCGA-LUAD** [@TCGA LUAD] y **CPTAC-3** [@CPTAC LUAD]: conteos por gen ("STAR - Counts") descargados del GDC [@GDC Heath 2021]. Las lecturas son de acceso controlado, así que no pudimos reprocesarlas: usamos los conteos del pipeline armonizado del GDC (alineamiento con STAR sobre GRCh38 y anotación GENCODE v36) [@GDC Zhang 2021] [@STAR] [@GENCODE].
- **Seo** [@Seo 2012] (GEO GSE40419; ENA ERP001058): lecturas abiertas, que procesamos nosotros (sección 3.2).

Como las dos cohortes del GDC no se pueden reprocesar, llevamos a Seo al procesamiento del GDC (mismo alineador, misma anotación y mismo modo de conteo), y no al revés. Las diferencias que no se pudieron replicar (por ejemplo, el genoma con secuencias señuelo y virales del GDC) quedan registradas y se discuten.

Se trabajó solo con pacientes que tienen un tumor y un normal (pares). Después de las reglas del conjunto de análisis (sección 3.3) ingresaron 51 pares de TCGA-LUAD, 215 de CPTAC-3 y 71 de Seo. [VERIFICAR los tres números con `conjunto_analisis_resumen.tsv` y `CA_resumen.tsv` al cerrar.]

## 3.2. Procesamiento de Seo

Las 144 corridas de 72 pares se procesaron en los servidores públicos de Galaxy (usegalaxy.org y usegalaxy.eu) con un mismo flujo de trabajo, generado por script e importado en los dos servidores, con control de que la copia de cada servidor coincidiera con la del repositorio. Herramientas y versiones: fasterq-dump 3.1.1 (SRA Toolkit) [@SRA Toolkit] [@SRA Leinonen 2011], FastQC 0.12.1 [@FastQC], STAR 2.7.11b [@STAR] con el índice hg38canon y GENCODE v36 [@GENCODE], featureCounts 2.1.1 [@featureCounts] y samtools 1.22. Cada tanda de corridas se lanzó, verificó y purgó con un script que comprueba, por corrida, que la descarga esté completa contra el registro de NCBI, que las salidas no estén vacías y que los parámetros coincidan con la referencia; ante una falla del servidor, la corrida se relanza automáticamente en el otro servidor. No se aplicaron umbrales de calidad durante el procesamiento: las exclusiones salen de la exploración, igual que en TCGA y CPTAC.

**Recorte de adaptadores.** La decisión se tomó con una regla fijada antes de ver la comparación: sin recorte (T0, como el GDC) salvo que T0 mostrara un problema claro frente a recortes suaves (T1) o agresivos (T4) en tres pares. T0 no mostró ese problema y se mantuvo [@Liao Shi 2020] [@Williams 2016].

**Hebra y conteo.** La hebra de la biblioteca no figura en los metadatos; la determinamos empíricamente [@how_are_we_stranded_here] [@RSeQC]: Seo es sin hebra (fracción 0,50). El conteo principal es el de STAR (GeneCounts, columna sin hebra), como en el GDC; featureCounts sobre el mismo alineamiento se usó como análisis de sensibilidad.

**Pares que quedan fuera.** El paciente LC_S39 se excluyó por sospecha de intercambio de muestras en el control de sexo por expresión (sección 3.3), y 10 tumores de la última tanda sin normal no se procesaron por el plazo; ambas cosas se declaran como limitación.

## 3.3. Exploración y conjunto de análisis

Antes de elegir genes, cada cohorte pasó por una exploración en cinco scripts, con las mismas reglas en las tres (Seo, sin el script de variables del GDC, que no tiene sus metadatos):

1. **Métricas técnicas por archivo** (11): porcentaje de lecturas asignadas a genes, sin gen, sin mapear, con multimapeo y ambiguas; fracción de la segunda hebra; lecturas totales; genes detectados; y porcentaje mitocondrial, ribosomal y del gen más expresado.
2. **Archivos extremos.** Para cada métrica, un archivo es extremo si se aleja de la mediana de su cohorte y condición en más de 5 desviaciones absolutas medianas (MAD) [@Leys 2013] [@Iglewicz y Hoaglin]. Se excluyen los extremos en las métricas de destino con peso (regla b). El umbral se eligió mirando una tabla de calibración (2,5; 3,5 y 5 MAD) con tumores y normales por separado.
3. **Muestras atípicas en la expresión**, con la correlación de cada muestra con el perfil mediano de su grupo [@Wright 2014] [@GTEx métodos] [@Kauffmann 2009].
4. **Variables técnicas y clínicas** frente a la expresión, por tres vías: (i) las métricas; (ii) los ejes de un análisis de componentes principales contra cada variable, con η²_H de Kruskal-Wallis para variables con grupos y Spearman para las continuas [@Lauss 2013]; y (iii) la alineación de cada variable con tumor/normal **dentro de los pares** (pares concordantes, en los que tumor y normal comparten el valor, y discordantes). La corrección de Benjamini-Hochberg [@BH] se aplicó por tabla que se lee junta.
5. **Controles de identidad:** sexo por expresión (XIST contra el promedio de RPS4Y1, DDX3Y, KDM5D, UTY y EIF1AY, con cortes fijados en los normales de cada cohorte) y hebra.

El tamaño de los efectos se informa con A de Vargha y Delaney [@Vargha Delaney] y η²_H. El conjunto de análisis de cada cohorte queda en una tabla de pares generada por script, con el motivo de cada exclusión.

## 3.4. Diseño del análisis: tres cohortes que rotan

El diseño sigue la validación entre estudios [@Bernau 2014]: en cada **rotación**, dos cohortes se usan para seleccionar el panel y entrenar el clasificador, y la tercera se usa una sola vez para evaluarlo. Hay tres rotaciones; la principal entrena con TCGA-LUAD y CPTAC-3 y prueba en Seo, porque es la cohorte procesada por nosotros y la más distinta en población. Todas las decisiones del procedimiento (umbrales, métodos, regla del tamaño, umbral de decisión) se fijaron antes de ver la cohorte de prueba y están registradas con su fecha. Seguimos las recomendaciones de TRIPOD+AI, STARD y REMARK para el reporte [@TRIPOD+AI] [@STARD 2015] [@REMARK].

Dos decisiones del diseño responden directamente a los problemas de la sección 1.2. La selección se repite completa dentro de cada partición, de modo que ningún paciente de evaluación participa de la elección de genes [@Ambroise]. Y no se corrigen lotes: cada cohorte se transforma y se centra por separado, y ninguna prueba estadística se hace sobre datos centrados por paciente o por cohorte sin ese factor en el modelo [@Nygaard].

## 3.5. Procedimiento de selección S

Llamamos S al procedimiento que, dado un conjunto de pares, devuelve una lista ordenada de genes. Es el mismo en todas partes donde se elige un panel.

**Paso 0 (una vez por cohorte, fuera de S).** Genes comunes a las cohortes (intersección de identificadores; 60 660 genes en TCGA y CPTAC); filtro de baja expresión (CPM ≥ 1 en al menos el 10 % de las muestras de los pares); transformación estabilizadora de la varianza (VST) de DESeq2 sin usar la condición (`blind = TRUE`) [@DESeq2]. Hacer el filtro y la VST con toda la cohorte antes de la validación cruzada es una simplificación declarada: ninguno de los dos usa la etiqueta tumor/normal.

**Paso 1 (filtro).** Expresión diferencial pareada con limma-voom (`~ paciente + condición`), normalización TMM, pesos de voom y prueba contra un umbral de |log2FC| = 1 (treat), con padj de Benjamini-Hochberg < 0,01 [@limma] [@voom] [@TMM] [@TREAT] [@BH]. Los genes que pasan forman G. [Originalmente el filtro era DESeq2 pareado; se cambió a limma-voom el 08/12 porque DESeq2 hacía inviable la validación cruzada en CPTAC (su tiempo crece aproximadamente con la potencia 2,8 del número de pares). En permutaciones balanceadas de las etiquetas, ninguno de los dos dio falsos positivos, y el Jaccard entre sus G fue 0,807. VERIFICAR la redacción con la bitácora del 08/12.]

**Paso 2 (tres órdenes).** Tres métodos ordenan los genes de G:

- **Boruta** [@Boruta] sobre la VST sin centrar, con 5000 árboles por ronda, ordenado por la importancia mediana; K = número de genes confirmados, con piso 20 y techo 200. La variante se eligió con un criterio fijado de antemano entre cuatro; ninguna lo cumplía del todo, y se usó la que fallaba solo por los avisos de importancias indefinidas (desviación declarada).
- **Elastic net** [@elastic net] [@glmnet] sobre la VST centrada por paciente, con α = 0,5, ordenado por el orden de entrada en el camino de λ.
- **El estadístico del filtro**: |t moderado| de limma.

**Paso 3 (consenso).** m = menor número de coincidencias entre los tres métodos con menos de un gen esperado por azar (binomial, con probabilidad K/G). La lista final ordena todos los genes de G por votos (cuántos métodos lo ponen entre sus primeros K) y, a igual voto, por rango promedio [@Saeys] [@Abeel].

## 3.6. Panel de cada cohorte: tamaño por validación cruzada (A1 y A2)

**A1.** Validación cruzada de 5 grupos por paciente (el par queda siempre junto), repetida 10 veces. En cada grupo, S se aplica a los 4/5 de entrenamiento; con los primeros n genes de la lista (n de 3 a 50) se ajusta una regresión logística con penalización ridge [@glmnet] y se calcula el AUC en los pacientes apartados. El tamaño n* es el menor n cuyo AUC promedio está a menos de un error estándar del máximo (regla de un error estándar). La frecuencia con que cada gen aparece en los 50 paneles mide la estabilidad dentro de la cohorte.

**A2.** S con todos los pares de la cohorte; el panel de la cohorte son los primeros n* genes. n* fue 5 en TCGA-LUAD, 12 en CPTAC-3 y 35 en Seo.

## 3.7. Rotación: panel común, clasificador y prueba

**B (panel de la rotación).** Intersección de los paneles de las dos cohortes de entrenamiento, sin los genes cuyo log2FC tiene signo opuesto entre ellas; si quedan menos genes que el menor n*, se completa con genes de los dos G, del mismo signo, por puesto promedio en las dos listas.

**Marcado de interacciones clínicas.** Sobre la diferencia pareada d = VST(tumor) − VST(normal) de las dos cohortes de entrenamiento, limma con `d ~ cohorte + sexo + edad/10 + tabaquismo + estadio` [@limma]. Un gen se marca si su interacción con alguna variable tiene FDR < 0,05 y efecto ≥ 1 en log2. La clínica se armonizó entre cohortes (tabaquismo nunca / alguna vez; estadio I / II–IV; edad en años) con una tabla escrita en el código que detiene el script ante un valor no previsto. La versión **principal** del panel es la sin filtrar; la **secundaria** reemplaza los genes marcados por los siguientes del orden (mismo tamaño). Las dos se declararon antes de la prueba.

**C (clasificador).** Cada cohorte de entrenamiento se transforma con su VST y se centra con el promedio de sus propias muestras pareadas. Clasificador principal: regresión logística con ridge (λ por validación cruzada interna con grupos por paciente; λ mínimo) [@glmnet]; secundario: random forest con los valores por defecto de ranger [@random forest] [@ranger].

**D (umbral y prueba).** El umbral de decisión es el más alto que logra sensibilidad ≥ 0,95 en las predicciones fuera de grupo de una validación cruzada de 5 grupos por paciente sobre las dos cohortes de entrenamiento. La cohorte de prueba se transforma con su propia VST (sus genes filtrados más los del panel) y se centra con su promedio. Se informan AUC (principal), sensibilidad, especificidad, exactitud balanceada y puntaje de Brier, con intervalos de confianza del 95 % por bootstrap por paciente (2000 remuestreos, percentiles 2,5 y 97,5).

**Estabilidad entre cohortes.** Jaccard entre los paneles de las tres cohortes, comparado con el esperado entre dos listas al azar de los mismos tamaños, en dos universos (genes expresados en las dos cohortes y genes de los dos G).

## 3.8. Revisión del panel

Un script aparte (script 9) revisa el panel después de la selección, en cuatro partes:

- **Variables técnicas (objetivo 5).** Para cada gen del panel y cada variable técnica, cuatro preguntas: P1, ¿la variable está alineada con tumor/normal dentro de los pares? (sale de la exploración, sin mirar genes); P2, ¿la variable mueve el gen dentro de cada condición? (Kruskal-Wallis o Spearman); P3, ¿lo mueve en la dirección que agranda la diferencia tumor − normal? (pares discordantes contra concordantes, con A de Vargha y Delaney, o Spearman de d con la diferencia de la variable); y P4, ¿cuánto pesa? Un gen con P1, P2 y P3 se informa como "posible clasificador técnico". Las 11 métricas se revisan aparte con la correlación de Spearman entre d y la diferencia de la métrica en el par, sin marcar genes: una asociación con una métrica de composición puede ser técnica o biológica.
- **Subgrupos clínicos.** AUC, sensibilidad y especificidad en la prueba por sexo, tabaquismo, estadio y edad (< 65 / ≥ 65 años), con IC por bootstrap por paciente, y la diferencia entre niveles.
- **Sensibilidad al marcado clínico.** Versión secundaria contra principal en los mismos pacientes (bootstrap pareado).
- **Paneles por subgrupo.** S aplicado por separado a cada nivel de sexo, tabaquismo y estadio con el mismo número de pares; el Jaccard entre los dos paneles se compara con el de mitades al azar del mismo tamaño.
- **Tumores sin par**, evaluados con los modelos de la rotación (sensibilidad).

## 3.9. Validación funcional

**GSEA por cohorte.** En cada cohorte, todos los genes que pasan el filtro se ordenan por el t moderado de limma-voom pareado y se aplica GSEA preordenado [@GSEA] con fgsea [@fgsea] a través de clusterProfiler [@clusterProfiler 4], con las colecciones Hallmark [@Hallmark] y Reactome [@Reactome] de MSigDB (msigdbr 26.1.1), conjuntos de 15 a 500 genes, FDR (BH) < 0,05 y semilla fija. Una vía es **coincidente** si sale enriquecida en todas las cohortes con el mismo signo del puntaje normalizado (NES). El orden se iba a hacer con el estadístico de Wald de DESeq2 [@DESeq2]; se cambió al t de limma porque en CPTAC DESeq2 asignó el mismo error estándar al 54 % de los genes, y el Wald quedó como control en TCGA.

**Estructura de las vías.** Para cada vía coincidente, el leading edge de consenso son los genes que están en el leading edge en al menos 2 de 3 cohortes. Entre pares de vías se calcula el solapamiento de sus leading edges con dirección (porcentaje de cada una cubierto por la otra), el Jaccard y el coeficiente de solapamiento [@Merico 2010] [@Reimand 2019]; una vía es específica si al menos el 80 % de su leading edge está contenido en el de otra más grande. Se dibujan el mapa de enriquecimiento y un árbol de vías agrupadas por genes compartidos.

**El panel en las vías.** Para cada vía y panel, cuántos genes del panel están en el leading edge. Como el panel se eligió entre los genes más diferenciales, caer en un leading edge es casi automático; la referencia de comparación son 1000 paneles al azar de genes igual de diferenciales (cada gen del panel se reemplaza por uno al azar dentro de ±100 puestos de |t| en la misma cohorte), con p empírico y BH [@Goeman 2007] [@Venet 2011] [@Khatri 2012]. Finalmente, para cada par de paneles se compara el Jaccard de genes con el Jaccard de vías Hallmark [@Fan 2006] [@Reyal 2008].

## 3.10. Reproducibilidad

Todo el análisis se hizo en R [COMPLETAR versión de `sessionInfo`] y Python, con semilla fija (20261207) y las versiones de los paquetes guardadas por cada script (`sessionInfo`). Cada decisión del diseño quedó registrada con su fecha, su fundamento y si fue aprobada antes de ver los resultados que afecta. Los informes de cada script citan las tablas de las que salen sus números; los números de esta memoria salen de esos informes.

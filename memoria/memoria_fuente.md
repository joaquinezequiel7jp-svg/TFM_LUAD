% Detección de biomarcadores de expresión génica en adenocarcinoma de pulmón mediante un pipeline reproducible de RNA-seq y validación funcional
% Joaquín Ezequiel Pena
% Trabajo Fin de Máster — Máster en Bioinformática (CEMP) — Diciembre de 2026

# Resumen

El adenocarcinoma es el subtipo más frecuente de cáncer de pulmón. Buscamos un panel pequeño de genes que distinga el tumor de su tejido normal adyacente y que se mantenga en cohortes independientes. Usamos tres cohortes con pares tumor–normal secuenciados por RNA-seq: TCGA-LUAD (51 pares) y CPTAC-3 (215), descargadas del GDC, y Seo (71), procesada por nosotros desde las lecturas crudas en Galaxy con la misma cadena del GDC. Un procedimiento de selección fijado de antemano (filtro con limma-voom y consenso de Boruta, elastic net y el estadístico t) se aplicó dentro de cada partición; las cohortes rotaron entre entrenamiento y prueba, y el panel de cada rotación fue la intersección de los paneles de las dos cohortes de entrenamiento. El panel principal, elegido en TCGA-LUAD y CPTAC-3 (PYCR1, AGER, RAMP2, FHL1 y ENSG00000180440), separó tumor de normal en Seo con AUC 0,9835 y especificidad 1, pero con sensibilidad 0,7746: los genes conservaron la dirección del cambio con menor magnitud, y el umbral del entrenamiento no se transfirió, sobre todo en mujeres y en quienes nunca fumaron. En las otras dos rotaciones, el AUC fue de 0,9993 o más. Al rehacer el panel 50 veces con el 80 % de los pacientes, sus cinco genes fueron los más frecuentes (del 54 al 96 % de las repeticiones). Ningún gen del panel se asoció con variables técnicas. Las vías alteradas se repitieron entre cohortes (20 Hallmark y 268 Reactome) más que los genes, y la dirección de cambio de cuatro genes coincide con la bibliografía. Discriminar y calibrar son propiedades distintas: un panel transferido a otra cohorte necesita recalibrar su umbral.

# 1. Introducción

## 1.1. El problema: distinguir el tumor del tejido que lo rodea

El cáncer de pulmón es una de las principales causas de muerte por cáncer en el mundo [@GLOBOCAN 2022] [@Siegel 2026], y el adenocarcinoma es su subtipo histológico más frecuente. Entre las preguntas que la transcriptómica puede responder sobre este tumor, la más elemental es qué genes cambian su expresión cuando el tejido pulmonar se vuelve tumoral. Responderla con un conjunto pequeño de genes, un panel, tiene dos usos: como herramienta de clasificación y, sobre todo, como punto de partida para entender qué procesos biológicos separan al tumor del tejido del que proviene.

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

La Figura 1 resume el flujo de trabajo. Cada paso se implementó en un script de R o de Python que deja un informe de texto, las tablas que cita y sus figuras; cada script tiene una prueba con datos inventados que comprueba que encuentra lo que se armó a propósito (control positivo) y que no encuentra lo que no está (control negativo). El código está disponible en https://github.com/joaquinezequiel7jp-svg/TFM_LUAD (anexo A).

![](figuras/figura1_flujo.png)

Figura 1. Flujo de trabajo. Las tres cohortes pasan por el mismo conjunto de reglas; S se aplica dentro de cada cohorte (A1 y A2) y en cada rotación dos cohortes eligen el panel y la tercera lo prueba; después se revisa el panel y se caracteriza su función. VC: validación cruzada.

## 3.1. Cohortes y datos

Usamos tres cohortes públicas de adenocarcinoma de pulmón con tumor y tejido normal adyacente secuenciados por RNA-seq:

- **TCGA-LUAD** [@TCGA LUAD] y **CPTAC-3** [@CPTAC LUAD]: conteos por gen ("STAR - Counts") descargados del GDC [@GDC Heath 2021]. Las lecturas son de acceso controlado, así que no pudimos reprocesarlas: usamos los conteos del pipeline armonizado del GDC (alineamiento con STAR sobre GRCh38 y anotación GENCODE v36) [@GDC Zhang 2021] [@STAR] [@GENCODE].
- **Seo** [@Seo 2012] (GEO GSE40419; ENA ERP001058): lecturas abiertas, que procesamos nosotros (sección 3.2).

Como las dos cohortes del GDC no se pueden reprocesar, llevamos a Seo al procesamiento del GDC (mismo alineador, misma anotación y mismo modo de conteo), y no al revés. Las diferencias que no se pudieron replicar (por ejemplo, el genoma con secuencias señuelo y virales del GDC) quedan registradas y se discuten.

Se trabajó solo con pacientes que tienen un tumor y un normal (pares). Después de las reglas del conjunto de análisis (sección 3.3) ingresaron 51 pares de TCGA-LUAD, 215 de CPTAC-3 y 71 de Seo.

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

**Paso 1 (filtro).** Expresión diferencial pareada con limma-voom (`~ paciente + condición`), normalización TMM, pesos de voom y prueba contra un umbral de |log2FC| = 1 (treat), con padj de Benjamini-Hochberg < 0,01 [@limma] [@voom] [@TMM] [@TREAT] [@BH]. Los genes que pasan forman G. El filtro se planeó originalmente con DESeq2 pareado y se cambió a limma-voom porque DESeq2 hacía inviable la validación cruzada en CPTAC-3: su tiempo crece aproximadamente con la potencia 2,8 del número de pares. En permutaciones balanceadas de las etiquetas dentro de los pares, ninguno de los dos métodos declaró genes, y el Jaccard entre sus G fue 0,807.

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

Un script aparte (script 9) revisa el panel después de la selección. Cada parte deja su informe y sus tablas:

- **Variables técnicas (objetivo 5).** Para cada gen del panel y cada variable técnica, cuatro preguntas: P1, ¿la variable está alineada con tumor/normal dentro de los pares? (sale de la exploración, sin mirar genes); P2, ¿la variable mueve el gen dentro de cada condición? (Kruskal-Wallis o Spearman); P3, ¿lo mueve en la dirección que agranda la diferencia tumor − normal? (pares discordantes contra concordantes, con A de Vargha y Delaney, o Spearman de d con la diferencia de la variable); y P4, ¿cuánto pesa? Un gen con P1, P2 y P3 se informa como "posible clasificador técnico". Las 11 métricas se revisan aparte con la correlación de Spearman entre d y la diferencia de la métrica en el par, sin marcar genes: una asociación con una métrica de composición puede ser técnica o biológica.
- **Subgrupos clínicos.** AUC, sensibilidad y especificidad en la prueba por sexo, tabaquismo, estadio y edad (< 65 / ≥ 65 años), con IC por bootstrap por paciente, y la diferencia entre niveles.
- **Sensibilidad al marcado clínico.** Versión secundaria contra principal en los mismos pacientes (bootstrap pareado).
- **Paneles por subgrupo.** Para sexo, tabaquismo y estadio, S se aplica por separado a cada nivel con el mismo número de pares, m, que es el tamaño del nivel más chico (del otro nivel se sortean m pacientes); se exigen al menos 10 pares por nivel. El panel son los primeros genes de la lista de S, tantos como el panel de esa cohorte (n* de la sección 3.6). El Jaccard entre los paneles de los dos niveles se compara con el de 10 pares de mitades al azar: en cada repetición se sortean 2m pacientes sin mirar la variable, se parten en dos grupos de m y se aplica S a cada uno. El p empírico es (1 + número de mitades con Jaccard menor o igual que el observado) / (1 + número de repeticiones); con 10 repeticiones, el menor valor posible es 0,09. Un Jaccard entre niveles más bajo que el de las mitades al azar indica que lo que mejor separa tumor de normal no es lo mismo en los dos subgrupos.
- **Tumores sin par.** Los tumores que no tienen normal no entraron en el conjunto de análisis. Se evalúan con los modelos y el umbral de la rotación en la que su cohorte es la de prueba, con la VST recalculada con los pares y los sin par, y centrando con el promedio de las muestras pareadas; como solo hay tumores, se informa la sensibilidad, y como control se vuelven a evaluar los pares con la misma VST.
- **Estabilidad del panel (niveles 3 y 4).** Se repite 50 veces la construcción del panel de la rotación principal: en cada repetición se sortea, sin reposición, el 80 % de los pacientes de cada cohorte de entrenamiento (TCGA-LUAD y CPTAC-3), se aplica S en cada una con el n* de la cohorte fijo (la validación cruzada A1 no se repite, porque multiplicaría el cómputo unas cien veces) y se arma el panel de intersección y completado como en la sección 3.7. El nivel 4 es el Jaccard entre los paneles de las repeticiones y el de cada repetición con el panel entregado; el nivel 3, la frecuencia con que vuelve a aparecer cada gen. Mide la estabilidad ante cambios de pacientes dentro de las mismas cohortes, no ante una cohorte nueva.
- **Pureza tumoral estimada.** Con ESTIMATE [@Yoshihara 2013] (paquete tidyestimate), sobre log2(CPM + 1) con símbolos de gen, se calculan en cada muestra los puntajes estromal e inmune (141 genes cada uno) y su suma. Usamos los puntajes y no la pureza, cuya fórmula se ajustó con datos de microarreglos. Se comparan los tumores y los normales de Seo con los de las otras cohortes, cada tumor con su normal (Wilcoxon pareado), los falsos negativos con los verdaderos positivos del panel del trabajo (A de Vargha y Delaney y Wilcoxon), los puntajes con la probabilidad de tumor (Spearman) y, en Seo, los tumores por sexo y por tabaquismo. Estas comparaciones son descriptivas, sin corrección por comparaciones múltiples.

## 3.9. Validación funcional

**GSEA por cohorte.** En cada cohorte, todos los genes que pasan el filtro se ordenan por el t moderado de limma-voom pareado y se aplica GSEA preordenado [@GSEA] con fgsea [@fgsea] a través de clusterProfiler [@clusterProfiler 4], con las colecciones Hallmark [@Hallmark] y Reactome [@Reactome] de MSigDB (msigdbr 26.1.1), conjuntos de 15 a 500 genes, FDR (BH) < 0,05 y semilla fija. Una vía es **coincidente** si sale enriquecida en todas las cohortes con el mismo signo del puntaje normalizado (NES). El orden se iba a hacer con el estadístico de Wald de DESeq2 [@DESeq2]; se cambió al t de limma porque en CPTAC DESeq2 asignó el mismo error estándar al 54 % de los genes, y el Wald quedó como control en TCGA.

**Estructura de las vías.** Para cada vía coincidente, el leading edge de consenso son los genes que están en el leading edge en al menos 2 de 3 cohortes. Entre pares de vías se calcula el solapamiento de sus leading edges con dirección (porcentaje de cada una cubierto por la otra), el Jaccard y el coeficiente de solapamiento [@Merico 2010] [@Reimand 2019]; una vía es específica si al menos el 80 % de su leading edge está contenido en el de otra más grande. Se dibujan el mapa de enriquecimiento y un árbol de las 30 vías con menor FDR: la distancia entre dos vías es 1 menos su similitud por genes compartidos (`pairwise_termsim` de enrichplot), el árbol se arma con agrupamiento jerárquico de Ward y se corta en 5 grupos, cuya composición queda en una tabla.

**El panel en las vías.** Para cada vía y panel, cuántos genes del panel están en el leading edge. Como el panel se eligió entre los genes más diferenciales, caer en un leading edge es casi automático; la referencia de comparación son 1000 paneles al azar de genes igual de diferenciales (cada gen del panel se reemplaza por uno al azar dentro de ±100 puestos de |t| en la misma cohorte), con p empírico y BH [@Goeman 2007] [@Venet 2011] [@Khatri 2012]. Finalmente, para cada par de paneles se compara el Jaccard de genes con el Jaccard de vías Hallmark [@Fan 2006] [@Reyal 2008].

## 3.10. Reproducibilidad

Todo el análisis se hizo en R 4.5.3 (las repeticiones 1 a 25 de la estabilidad de CPTAC-3 se corrieron en una segunda computadora con R 4.5.2 y la misma semilla por repetición) y Python, con semilla fija (20261207) y las versiones de los paquetes guardadas por cada script (`sessionInfo`). Cada decisión del diseño quedó registrada con su fecha, su fundamento y si fue aprobada antes de ver los resultados que afecta. Los informes de cada script citan las tablas de las que salen sus números; los números de esta memoria salen de esos informes.

# 4. Resultados

Todos los números de esta sección salen de los informes de los scripts (entre corchetes, el archivo de cada tabla del repositorio). Los símbolos de los genes salen de la tabla P2 de la validación funcional (`vias.txt`), que los toma de los leading edges; los genes que no están en ningún leading edge se nombran por su identificador de Ensembl.

## 4.1. Conjunto de análisis

Después de las reglas de la sección 3.3 ingresaron 51 pares de TCGA-LUAD, 215 de CPTAC-3 y 71 de Seo. En Seo, de 164 corridas del diseño entraron 144 (72 pares), con controles de integridad (sha256), de anotación (GENCODE v36, 60 660 genes en el mismo orden) y de la suma de conteos de STAR [`unir_seo.txt`]; todas las bibliotecas resultaron sin hebra, y el paciente LC_S39 salió por sospecha de intercambio de muestras en el control de sexo (cortes XIST 7,204 y cromosoma Y 9,213), lo que dejó 71 pares [`conjunto_seo/conjunto.txt`]. La Tabla 1 resume la clínica armonizada de los pacientes que ingresaron. De los pares disponibles (53 en TCGA-LUAD, 215 en CPTAC-3 y 72 en Seo), TCGA-LUAD perdió dos (uno por exclusión técnica y otro por las anotaciones del GDC) y Seo uno (el control de sexo); CPTAC-3 no perdió ninguno. Una muestra de TCGA-LUAD pasó al conjunto de tumores sin par [`conjunto_analisis_resumen.tsv`, `CA_resumen.tsv`].

Tabla 1. Clínica armonizada de los pacientes con par tumor–normal [`R10_clinica_armonizada.tsv`].

| Cohorte | Pacientes | Nunca fumadores | Alguna vez | Tabaquismo sin dato | Estadio I | Estadio II–IV | Estadio sin dato | Edad sin dato |
|---|---|---|---|---|---|---|---|---|
| TCGA-LUAD | 51 | 7 | 39 | 5 | 28 | 22 | 1 | 6 |
| CPTAC-3 | 215 | 80 | 128 | 7 | 114 | 98 | 3 | 3 |
| Seo | 71 | 32 | 36 | 3 | 47 | 22 | 2 | 0 |

El sexo no faltó en ningún paciente.

## 4.2. Panel de cada cohorte (A1 y A2)

El filtro de baja expresión dejó 18 360 genes en TCGA-LUAD, 24 995 en CPTAC-3 y 20 413 en Seo, sobre 60 660 genes comunes. La Tabla 2 resume la validación cruzada (A1) y la selección con todos los pares (A2).

Tabla 2. Selección dentro de cada cohorte [`resumen_cohorte.tsv`, `C1_curva_auc.tsv`, `C4_estabilidad_A1.tsv`].

| Cohorte | Pares | AUC máximo en A1 (n) | n* | AUC en n* | Jaccard medio entre los 50 paneles de A1 | G en A2 | Genes en los tres métodos (A2) |
|---|---|---|---|---|---|---|---|
| TCGA-LUAD | 51 | 1 (5) | 5 | 1 | 0,358 | 2594 | 70 |
| CPTAC-3 | 215 | 0,9997 (50) | 12 | 0,9996 | 0,591 | 4186 | 76 |
| Seo | 71 | 0,996 (47) | 35 | 0,9949 | 0,504 | 1830 | 40 |

En las tres cohortes el AUC medio de A1 fue mayor que 0,98 con 3 genes (TCGA-LUAD 0,9986; CPTAC-3 0,9991; Seo 0,9887) y la curva fue casi plana a partir de ahí; en Seo la curva siguió subiendo de a milésimas hasta n = 47, y la regla de un error estándar eligió n* = 35. En las tres, K fue 200 (el techo) y m fue 3. En TCGA-LUAD, todos los genes del panel tuvieron los tres votos; su frecuencia en los 50 paneles de A1 fue de 0,40 a 0,94. En CPTAC-3, 10 de los 12 genes aparecieron en al menos el 80 % de los paneles de A1 y dos (ENSG00000164035 y ENSG00000165810) en el 38 % y el 34 %. [Detalle por gen en `C7_panel_cohorte.tsv` de cada cohorte.]

**Estabilidad entre cohortes.** Los paneles de cohorte compartieron pocos genes, pero más que lo esperado por azar (Tabla 3). PYCR1 (ENSG00000183010) está en los tres paneles.

Tabla 3. Jaccard entre los paneles de cohorte [`R9_jaccard.tsv`].

| Paneles | Tamaños | En común | Jaccard | Azar (genes expresados) | Azar (genes de los dos G) |
|---|---|---|---|---|---|
| TCGA-LUAD – CPTAC-3 | 5 y 12 | 1 | 0,0625 | 0,0002 | 0,0016 |
| TCGA-LUAD – Seo | 5 y 35 | 2 | 0,0526 | 0,0002 | 0,0033 |
| CPTAC-3 – Seo | 12 y 35 | 3 | 0,0682 | 0,0005 | 0,0058 |

## 4.3. Rotaciones: rendimiento en cohortes no usadas para seleccionar

La Tabla 4 resume las tres rotaciones con el panel principal. En ninguna rotación hubo genes sacados de la intersección por signo opuesto, y ningún gen del panel quedó marcado por interacción con la clínica (en el orden completo se marcaron 6 genes en la rotación hacia Seo, 0 en la rotación hacia CPTAC-3 y 7 en la rotación hacia TCGA-LUAD); por eso la versión secundaria fue idéntica a la principal en las tres. Todos los genes de los paneles pasaron el filtro de baja expresión en la cohorte de prueba.

Tabla 4. Rendimiento en la cohorte de prueba, panel principal; IC 95 % por bootstrap por paciente (2000) [`R1_panel.tsv`, `R5_umbrales.tsv`, `R6_metricas.tsv`].

| Entrenamiento → prueba | Genes (intersección + completados) | Clasificador | Umbral | AUC (IC 95 %) | Sensibilidad (IC 95 %) | Especificidad (IC 95 %) | Brier |
|---|---|---|---|---|---|---|---|
| TCGA-LUAD + CPTAC-3 → Seo | 5 (1 + 4) | Ridge | 0,789 | 0,9835 (0,9575–0,9988) | 0,7746 (0,6761–0,8592) | 1 (1–1) | 0,0450 |
| | | Random forest | 0,896 | 0,9843 (0,9593–0,9986) | 0,7887 (0,6901–0,8732) | 1 (1–1) | 0,0390 |
| TCGA-LUAD + Seo → CPTAC-3 | 5 (2 + 3) | Ridge | 0,613 | 0,9996 (0,9987–1) | 0,9860 (0,9674–1) | 0,9907 (0,9767–1) | 0,0108 |
| | | Random forest | 0,776 | 0,9993 (0,9978–1) | 0,9860 (0,9674–1) | 0,9907 (0,9767–1) | 0,0095 |
| CPTAC-3 + Seo → TCGA-LUAD | 12 (3 + 9) | Ridge | 0,789 | 1 (1–1) | 0,9608 (0,9020–1) | 1 (1–1) | 0,0030 |
| | | Random forest | 0,802 | 1 (1–1) | 0,9608 (0,9020–1) | 1 (1–1) | 0,0025 |

En la rotación principal (prueba en Seo), el umbral fijado en el entrenamiento dio sensibilidad 0,9511 y especificidad 1 en las predicciones fuera de grupo de las cohortes de entrenamiento, y en Seo la sensibilidad bajó a 0,7746. En Seo hubo 16 falsos negativos de 71 tumores y ningún falso positivo (Figura 2); el normal con mayor probabilidad tuvo 0,628, por debajo del umbral (0,789). Los falsos negativos fueron más frecuentes en mujeres (12 de 33, contra 4 de 38 en hombres; prueba exacta de Fisher, p = 0,012) y en quienes nunca fumaron (11 de 32, contra 4 de 36; p = 0,038); estas comparaciones son descriptivas, sin corrección por comparaciones múltiples, y en Seo el sexo y el tabaquismo van juntos [`rotacion_Seo/predicciones/predicciones.txt`].

![](../resultados/seleccion/rotacion_Seo/predicciones/figuras/P4_probabilidades_principal_ridge.png)

Figura 2. Probabilidad de tumor de cada muestra de Seo con el panel del trabajo (ridge); los puntos llenos son errores y la línea punteada es el umbral fijado en el entrenamiento (0,789). Los tumores quedan ordenados por encima de los normales (AUC 0,98), pero 16 caen debajo del umbral [`rotacion_Seo/predicciones/predicciones.txt`].

Para describir de dónde sale la caída de la sensibilidad se reconstruyeron las predicciones a partir del panel (el control reproduce exactamente las probabilidades de la rotación) [`rotacion_Seo/escala/escala.txt`]. Los cinco genes del panel conservan en Seo el signo de la diferencia tumor − normal, pero con menor magnitud: la diferencia relativa a la del entrenamiento va de 0,67 a 0,87. La separación media del puntaje lineal del ridge entre tumor y normal del mismo paciente fue 5,18 en Seo, contra 6,41 en CPTAC-3 y 7,30 en TCGA-LUAD (en las cohortes de entrenamiento, dentro de muestra). En Seo la separación fue 5,75 en quienes fumaron alguna vez, 4,57 en quienes nunca fumaron y 4,45 en mujeres; en CPTAC-3, quienes nunca fumaron no tuvieron menor separación (6,64 contra 6,28).

Los genes de los paneles de rotación fueron: hacia Seo, PYCR1 (ENSG00000183010; intersección), AGER (ENSG00000204305), RAMP2 (ENSG00000131477), ENSG00000180440 y FHL1 (ENSG00000022267); hacia CPTAC-3, ENSG00000243566 y ENSG00000183010 (intersección), ENSG00000180440, ENSG00000150625 y ENSG00000105974; hacia TCGA-LUAD, ENSG00000150625, ENSG00000180440 y ENSG00000183010 (intersección) y 9 completados [`R1_panel.tsv`]. Todos los genes del panel hacia Seo, salvo PYCR1, tienen menor expresión en el tumor (log2FC de −2,8 a −6,7 en las dos cohortes de entrenamiento); PYCR1 tiene mayor expresión (log2FC 3,6).

## 4.4. Revisión del panel

En esta sección, "panel del trabajo" es el de la rotación principal (TCGA-LUAD + CPTAC-3 → Seo; sección 4.3). Las otras dos rotaciones y los paneles de cada cohorte se revisaron con los mismos criterios.

**Variables técnicas.** En TCGA-LUAD, 8 de las 46 variables técnicas evaluables quedaron alineadas con tumor/normal dentro de los pares (entre ellas, el tamaño medio del inserto y el número de integridad del ARN). De las 400 pruebas gen × variable, ninguna cumplió P2 ni P3, así que no se marcó ningún gen [`tecnico_TCGA-LUAD/tecnico.txt`]. En CPTAC-3 se alinearon 15 de 20 variables; de 750 pruebas, 102 cumplieron P2 y 7 cumplieron P3. Tres genes quedaron como posibles clasificadores técnicos, los tres por el tamaño medio del inserto: ENSG00000179913 y ENSG00000145247, del panel de la cohorte Seo, y ENSG00000099953, del panel de la rotación hacia TCGA-LUAD. Su peso fue bajo (P4 entre 0,04 y 0,06), y con solo los pares concordantes siguieron separando tumor de normal en el 99–100 % de los pares [`tecnico_CPTAC-3/tecnico.txt`]. En Seo ninguna de las 6 variables quedó alineada, de modo que en esa cohorte ningún gen puede ser clasificador técnico [`tecnico_Seo/tecnico.txt`]. **Ningún gen del panel del trabajo quedó marcado en ninguna cohorte.** Entre las métricas, la diferencia tumor − normal se asoció con el porcentaje de lecturas sin gen asignado en dos genes que no están en el panel del trabajo: ENSG00000261143 en TCGA-LUAD (ρ = 0,54; q = 0,022) y ENSG00000135604 en Seo (ρ = −0,53; q = 0,0012). Esta revisión es informativa y no marca genes, porque una asociación con una métrica de composición puede ser técnica o biológica.

**Tumores sin par.** Con los modelos de la rotación hacia TCGA-LUAD (panel de 12 genes) y su umbral, la sensibilidad en los 414 tumores de TCGA-LUAD que no tienen normal fue 0,9565 (IC 95 % 0,9348–0,9758) con ridge y 0,9614 (0,9420–0,9783) con random forest. Como control, los pares evaluados con la misma VST recalculada dieron AUC 1 y sensibilidad 0,9804 con ridge (0,9608 en la rotación). En CPTAC-3, los 13 tumores sin par se clasificaron todos como tumor (sensibilidad 1). Seo no tiene tumores sin par [`sin_par_<prueba>/sin_par.txt`]. Estos tumores no intervinieron en ninguna selección ni en ningún umbral, así que amplían la prueba sin riesgo de fuga, aunque solo informan la sensibilidad.

**Subgrupos clínicos.** En CPTAC-3 y TCGA-LUAD el panel funcionó de forma pareja en todos los subgrupos: AUC de 0,998 o más y sensibilidad entre 0,89 y 1 (el valor más bajo, 0,8947, en los menores de 65 años de TCGA-LUAD, con 19 pacientes) [`subgrupos/subgrupos.txt`]. En Seo, en cambio, la sensibilidad del panel del trabajo (ridge) varió según la clínica, mientras que la especificidad fue 1 en todos los subgrupos (Tabla 5). La diferencia entre hombres y mujeres fue 0,2584 (IC 95 % 0,0582–0,4362) y la diferencia entre quienes nunca fumaron y quienes fumaron alguna vez fue −0,2326 (−0,4376 a −0,0451); las diferencias por estadio y por edad tuvieron intervalos que incluyen el cero. El AUC también fue algo menor en las mujeres (0,9614 contra 1; diferencia 0,0386, IC 0,0018–0,0964) y en los mayores de 65 años (diferencia −0,0353, IC −0,0900 a −0,0021). Con random forest la dirección fue la misma (sensibilidad 0,7273 en mujeres y 0,8421 en hombres). Estas comparaciones son descriptivas: no tienen corrección por comparaciones múltiples, y en Seo el sexo y el tabaquismo van juntos (sección 4.3). La versión secundaria del panel fue idéntica a la principal en las tres rotaciones, así que sus diferencias fueron cero.

Tabla 5. Panel del trabajo en Seo (ridge) por subgrupo clínico; IC 95 % por bootstrap por paciente (2000) [`S1_subgrupos.tsv`].

| Variable | Nivel | Pacientes | AUC (IC 95 %) | Sensibilidad (IC 95 %) |
|---|---|---|---|---|
| Sexo | Mujer | 33 | 0,9614 (0,9036–0,9982) | 0,6364 (0,4848–0,7879) |
| | Hombre | 38 | 1 (1–1) | 0,8947 (0,7895–0,9737) |
| Tabaquismo | Nunca | 32 | 0,9648 (0,9062–1) | 0,6562 (0,4688–0,8125) |
| | Alguna vez | 36 | 0,9961 (0,9861–1) | 0,8889 (0,7778–0,9722) |
| Estadio | I | 47 | 0,9769 (0,9389–0,9986) | 0,7234 (0,5957–0,8511) |
| | II–IV | 22 | 1 (1–1) | 0,8636 (0,7261–1) |
| Edad | < 65 años | 33 | 1 (1–1) | 0,8485 (0,7273–0,9697) |
| | ≥ 65 años | 38 | 0,9647 (0,9100–0,9979) | 0,7105 (0,5789–0,8421) |

**Paneles por subgrupo.** Para cada variable clínica aplicamos S por separado a cada nivel, con el mismo número de pares (el del nivel más chico), y comparamos el Jaccard entre los dos paneles con el de 10 pares de mitades al azar del mismo tamaño, sorteadas sin mirar la variable. El largo del panel es el de cada cohorte (sección 4.2): 5 genes en TCGA-LUAD, 12 en CPTAC-3 y 35 en Seo; por eso los resultados de las cohortes no se comparan entre sí. En TCGA-LUAD (panel de 5 genes, 18 a 22 pares por nivel), dos mitades al azar no compartieron ningún gen en ninguna repetición, igual que los paneles de los dos niveles; ahí la comparación entre subgrupos no puede detectar paneles propios de cada subgrupo. Tabaquismo no se corrió en TCGA-LUAD porque quienes nunca fumaron tenían 7 pares, menos que el mínimo de 10. En Seo (panel de 35 genes, 22 a 33 pares por nivel), las mitades al azar compartieron genes (Jaccard medio 0,12 a 0,14). El panel de mujeres y el de hombres compartieron menos genes que cualquiera de las 10 mitades al azar (0,045 contra 0,077 a 0,207; p empírico 0,09, el menor posible con 10 repeticiones); en tabaquismo y estadio, el Jaccard entre niveles estuvo dentro de lo esperado al azar (p = 0,18 y 1) [`paneles_subgrupo_<cohorte>/paneles_subgrupo.txt`]. En CPTAC-3 (panel de 12 genes, 80 a 98 pares por nivel), las mitades al azar también compartieron genes (Jaccard medio 0,16 a 0,20). Como en Seo, el panel de mujeres y el de hombres compartieron menos genes que cualquiera de las 10 mitades al azar (0,044 contra 0,091 a 0,263; p empírico 0,09), y lo mismo ocurrió entre quienes nunca fumaron y quienes fumaron alguna vez (0,044 contra 0,143 a 0,263; p = 0,09); en estadio, el Jaccard estuvo dentro de lo esperado al azar (0,20; p = 0,64). A diferencia de Seo, en CPTAC-3 el panel del trabajo no perdió sensibilidad en mujeres ni en quienes nunca fumaron. En cambio, el panel de la rotación, armado con el 80 % de los pacientes de cada cohorte (41 pares de TCGA-LUAD y 172 de CPTAC-3), conservó sus genes entre repeticiones (siguiente párrafo): la inestabilidad de los paneles por subgrupo viene sobre todo del tamaño de los grupos y del largo del panel. Una prueba más informativa necesitaría más repeticiones al azar, grupos más grandes y una medida basada en la lista ordenada.

**Estabilidad del panel.** Las 50 repeticiones terminaron sin errores. Con el 80 % de los pacientes de cada cohorte de entrenamiento (41 pares de TCGA-LUAD y 172 de CPTAC-3) y el tamaño de panel fijo de cada cohorte, el Jaccard medio entre los paneles de dos repeticiones fue 0,428 (DE 0,172; de 0,111 a 1), y el de cada repetición con el panel entregado fue 0,573 (mediana 0,667; de 0,250 a 1) [`estabilidad_TCGA-LUAD_CPTAC-3/estabilidad.txt`]. Los cinco genes del panel entregado fueron los cinco más frecuentes: PYCR1 apareció en 48 de los 50 paneles (0,96), AGER en 41 (0,82), ENSG00000180440 en 34 (0,68), RAMP2 en 28 (0,56) y FHL1 en 27 (0,54). En total aparecieron solo 16 genes distintos, y ningún otro superó el 28 %. PYCR1 entró por la intersección en 18 repeticiones; FHL1 nunca lo hizo: siempre entró como gen completado.

**Pureza tumoral estimada.** Para ver si la proporción de células no tumorales acompaña a los errores usamos los puntajes estromal e inmune de ESTIMATE [@Yoshihara 2013], que se calculan con 141 genes cada uno; estaban todos presentes en las tres cohortes. Usamos los puntajes y no la pureza, porque la fórmula de la pureza se ajustó con datos de microarreglos. En las tres cohortes, los tumores tuvieron puntajes estromal e inmune más bajos que su normal (Wilcoxon pareado, p < 0,001). Los tumores de Seo tuvieron un puntaje inmune más alto que los de CPTAC-3 (mediana 1496 contra 1004; A = 0,629, p = 0,001), y no distinto del de TCGA-LUAD (A = 0,571, p = 0,18); el estromal no difirió. En Seo, los 16 falsos negativos tuvieron puntajes más altos que los 55 verdaderos positivos, tanto inmune (mediana 1827 contra 1190; A = 0,739, p = 0,004) como estromal (965 contra 612; A = 0,691, p = 0,021). En las otras dos cohortes los falsos negativos fueron muy pocos para comparar (3 en CPTAC-3 y 2 en TCGA-LUAD). En los tumores, la probabilidad de tumor bajó a medida que subía el puntaje inmune en las tres cohortes (Spearman: Seo −0,515, TCGA-LUAD −0,442, CPTAC-3 −0,304; p ≤ 0,0012); en los normales, la relación fue la inversa (0,35 a 0,44). En Seo, los tumores no difirieron en sus puntajes ni por sexo (mujeres contra hombres, A = 0,53, p = 0,67 en el inmune) ni por tabaquismo (alguna vez contra nunca, A = 0,45, p = 0,49 en el inmune; resultados similares en el estromal y en la suma). Todas estas comparaciones son descriptivas y no tienen corrección por comparaciones múltiples [`pureza/pureza.txt`].

## 4.5. Validación funcional

**GSEA por cohorte.** La Tabla 6 resume las rutas enriquecidas (FDR < 0,05) en cada cohorte [`gsea_limma/gsea.txt`].

Tabla 6. Rutas enriquecidas por cohorte y colección (GSEA preordenado por el t de limma-voom).

| Cohorte | Colección | Probadas | Enriquecidas | Arriba en el tumor | Abajo en el tumor |
|---|---|---|---|---|---|
| TCGA-LUAD | Hallmark | 50 | 26 | 12 | 14 |
| TCGA-LUAD | Reactome | 1108 | 487 | 389 | 98 |
| CPTAC-3 | Hallmark | 50 | 23 | 12 | 11 |
| CPTAC-3 | Reactome | 1116 | 534 | 434 | 100 |
| Seo | Hallmark | 50 | 38 | 10 | 28 |
| Seo | Reactome | 1114 | 450 | 211 | 239 |

**Rutas coincidentes.** Veinte rutas Hallmark salieron enriquecidas en las tres cohortes con el mismo signo (Tabla 7), y 268 de Reactome [`G2_coincidentes_<colección>.tsv`].

Tabla 7. Rutas Hallmark coincidentes en las tres cohortes, con su NES en TCGA-LUAD / CPTAC-3 / Seo.

| Dirección | Ruta (NES) |
|---|---|
| Arriba en el tumor | E2F_TARGETS (3,31 / 3,16 / 2,98); G2M_CHECKPOINT (3,11 / 2,87 / 2,75); MYC_TARGETS_V1 (3,10 / 2,92 / 2,36); MYC_TARGETS_V2 (2,67 / 2,67 / 2,03); GLYCOLYSIS (2,58 / 2,77 / 2,34); UNFOLDED_PROTEIN_RESPONSE (2,40 / 2,57 / 1,64); MTORC1_SIGNALING (2,33 / 2,36 / 1,63); DNA_REPAIR (2,05 / 2,34 / 1,41); MITOTIC_SPINDLE (1,71 / 1,59 / 1,36); SPERMATOGENESIS (1,61 / 1,66 / 1,57) |
| Abajo en el tumor | TNFA_SIGNALING_VIA_NFKB (−2,03 / −2,62 / −3,10); MYOGENESIS (−2,17 / −2,09 / −2,57); INFLAMMATORY_RESPONSE (−1,72 / −2,06 / −2,28); UV_RESPONSE_DN (−1,82 / −1,98 / −2,40); TGF_BETA_SIGNALING (−1,70 / −1,86 / −2,66); COAGULATION (−1,73 / −1,53 / −1,71); IL6_JAK_STAT3_SIGNALING (−1,48 / −1,74 / −1,86); KRAS_SIGNALING_UP (−1,49 / −1,65 / −1,85); COMPLEMENT (−1,43 / −1,65 / −1,90); IL2_STAT5_SIGNALING (−1,37 / −1,45 / −2,01) |

En TCGA-LUAD, las rutas Reactome de mayor NES incluyeron CD22_MEDIATED_BCR_REGULATION (3,20), FCGR_ACTIVATION (3,10) y SCAVENGING_OF_HEME_FROM_PLASMA (2,90), junto con rutas de ciclo celular y replicación del ADN; en CPTAC-3 y Seo, las de mayor NES fueron de ciclo celular y replicación [`gsea.txt`].

**Estructura de las vías.** Ninguna ruta Hallmark quedó contenida en otra (todas independientes, en cada cohorte y en el consenso). En Reactome, de las 268 rutas coincidentes, 184 fueron específicas (al menos el 80 % de su leading edge de consenso dentro del de otra ruta más grande), 51 generales y 33 independientes [`vias/vias.txt`, `V2_clasificacion_*`]. La Figura 3 muestra el árbol de las 30 rutas Reactome con menor FDR en Seo. Se agrupan en cinco temas: reparación del ADN y puntos de control del ciclo celular; replicación del ADN; un grupo amplio de señalización (receptores acoplados a proteína G, receptores con actividad tirosina quinasa), traducción y desgranulación de neutrófilos; contracción muscular; y mitosis [`G5_arbol_Reactome_Seo.tsv`].

![](../resultados/funcion/gsea_limma/figuras/arbol_Reactome_Seo.png)

Figura 3. Árbol de las 30 rutas Reactome con menor FDR en Seo, agrupadas por genes compartidos (agrupamiento de Ward sobre 1 − similitud de Jaccard; cinco grupos, por color) [`arbol_Reactome_Seo.png`, `G5_arbol_Reactome_Seo.tsv`].

**El panel en las vías.** Los símbolos de los genes salen de los leading edges (tabla P2 de `vias.txt`); los genes que no están en ningún leading edge conservan su identificador. El panel del trabajo (rotación hacia Seo) contiene PYCR1 (ENSG00000183010), AGER (ENSG00000204305), RAMP2 (ENSG00000131477), ENSG00000180440 y FHL1 (ENSG00000022267). En el consenso de las tres cohortes, PYCR1 está en el leading edge de METABOLISM_OF_AMINO_ACIDS_AND_DERIVATIVES (Reactome, ruta general); AGER, en el de IL2_STAT5_SIGNALING (Hallmark); RAMP2, en cuatro rutas Reactome de receptores acoplados a proteína G (entre ellas G_ALPHA_S_SIGNALLING_EVENTS y CLASS_B_2_SECRETIN_FAMILY_RECEPTORS); FHL1, en MYOGENESIS (Hallmark); y ENSG00000180440 no está en ningún leading edge.

Frente a paneles al azar de genes igual de diferenciales, quedaron con padj < 0,05 [`P1_panel_via.tsv`]: el panel de TCGA-LUAD en MYOGENESIS (2 de 5 genes, FHL1 y SGCG; esperado por azar 0,03; en los ámbitos CPTAC-3 y Seo); el panel de CPTAC-3 y el panel del trabajo en IL2_STAT5_SIGNALING (AGER; 1 gen; esperado 0,00; en el panel del trabajo, también en TCGA-LUAD y en el consenso); y el panel de la rotación hacia TCGA-LUAD en 11 rutas Reactome del ámbito Seo, por CAV1, SH3GL3 y RSPO1 (1 o 2 genes por ruta). En todos los casos el p empírico fue el mínimo posible con 1000 permutaciones (0,000999).

**Comparación de paneles.** La Tabla 8 compara pares de paneles por sus genes y por sus vías Hallmark del consenso [`P3_paneles.tsv`]. Cada panel toca de una a tres vías Hallmark.

Tabla 8. Jaccard de genes y de vías Hallmark entre paneles (selección; tabla completa en `P3_paneles.tsv`).

| Paneles | Genes en común | Jaccard de genes | Vías Hallmark (a / b) | Vías en común | Jaccard de vías |
|---|---|---|---|---|---|
| TCGA – CPTAC | 1 | 0,062 | 1 / 1 | 0 | 0 |
| TCGA – Seo | 2 | 0,053 | 1 / 3 | 0 | 0 |
| CPTAC – Seo | 3 | 0,068 | 1 / 3 | 0 | 0 |
| TCGA – rotación hacia Seo | 2 | 0,250 | 1 / 2 | 1 | 0,500 |
| CPTAC – rotación hacia Seo | 3 | 0,214 | 1 / 2 | 1 | 0,500 |
| Rotación hacia CPTAC – rotación hacia TCGA | 5 | 0,417 | 1 / 2 | 1 | 0,500 |

# 5. Discusión

**Hallazgo principal.** Un panel de cinco genes elegido en TCGA-LUAD y CPTAC-3 separó tumor de normal en una cohorte que no participó de la selección, procesada por nosotros desde las lecturas crudas: en Seo, el AUC fue 0,9835 (IC 95 % 0,9575–0,9988) y la especificidad 1. En las otras dos rotaciones, el AUC fue de 0,9993 o más. Que la selección se haya repetido completa dentro de cada partición, sin que ningún paciente de prueba participara en la elección de genes [@Ambroise], hace que estas cifras no estén infladas por sesgo de selección. Al mismo tiempo, distinguir un tumor de su tejido adyacente es un problema fácil para la transcriptómica: en las tres cohortes, tres genes ya daban un AUC mayor que 0,98 en la validación cruzada. Lo que el trabajo aporta no es la cifra de AUC, sino lo que muestran la rotación y la revisión sobre cómo se comporta un panel cuando cambia la cohorte.

**Discriminación y calibración.** En Seo, el panel ordenó casi perfectamente a los pacientes (AUC 0,98), pero el umbral fijado en el entrenamiento dejó afuera a 16 de 71 tumores (sensibilidad 0,7746, contra 0,9511 esperada). Son dos propiedades distintas. El AUC depende solo del orden de los puntajes; la sensibilidad depende de dónde cae el umbral. La reconstrucción de las predicciones mostró por qué se separan: los genes del panel conservan en Seo la dirección del cambio, pero con el 67 al 87 % de su magnitud en el entrenamiento, y la separación media del puntaje fue 5,18, contra 6,41 y 7,30 en las otras cohortes. Un corrimiento de escala así no afecta al orden, pero mueve a parte de los tumores por debajo de un umbral fijo. La consecuencia práctica es que un panel transferido a otra cohorte, otra plataforma u otro procesamiento necesita recalibrar su umbral, aunque discrimine bien. Con los datos que tenemos no podemos separar cuánto del corrimiento es biológico (población, tipo de tumor) y cuánto técnico (época de secuenciación, procesamiento).

**Estabilidad.** Los paneles de cada cohorte compartieron pocos genes entre sí (Jaccard de 0,053 a 0,068), aunque más que lo esperado por azar. Esto coincide con lo descrito por Ein-Dor y colaboradores: con los tamaños habituales hay muchos genes casi intercambiables, y la lista elegida depende de qué pacientes entran [@Ein-Dor]. La prueba de los paneles por subgrupo lo mostró en el extremo: con 18 a 22 pares y paneles de 5 genes, dos mitades al azar de TCGA-LUAD no compartieron ningún gen. En cambio, el panel de la rotación fue estable: al rehacerlo 50 veces con el 80 % de los pacientes, los cinco genes entregados fueron los cinco más frecuentes (PYCR1 en el 96 % de las repeticiones, FHL1, el menos frecuente, en el 54 %), y en total aparecieron solo 16 genes distintos. Exigir que un gen salga en dos cohortes independientes funciona como un filtro de estabilidad más fuerte que el remuestreo dentro de una sola cohorte. Esta estabilidad mide cambios de pacientes dentro de las mismas cohortes, no la que tendría el panel frente a una cohorte nueva.

**Variables técnicas.** Ningún gen del panel del trabajo quedó marcado como posible clasificador técnico en ninguna cohorte. Los tres genes marcados en CPTAC-3, todos por el tamaño medio del inserto, pertenecen a otros paneles, tienen un peso bajo y siguen separando tumor de normal sin el componente técnico. En Seo no había ninguna variable técnica alineada con tumor/normal, así que esa revisión no podía marcar genes. La revisión depende de las variables que cada repositorio publica: una diferencia técnica no registrada no puede detectarse así.

**Relación conocida de los genes del panel con el adenocarcinoma de pulmón.** La dirección del cambio de los cuatro genes del panel con nombre coincide con lo descrito. PYCR1, el único que aumenta en el tumor, codifica una enzima de la síntesis de prolina; su proteína está aumentada en el adenocarcinoma respecto del tejido adyacente y se asocia con el grado [@She 2019], su expresión alta se asoció con peor pronóstico y su silenciamiento redujo la proliferación y la invasión de líneas celulares [@Gao 2020]. Los otros tres disminuyen en el tumor, como describe la bibliografía: AGER se expresa poco en el cáncer de pulmón no microcítico, y su sobreexpresión redujo la proliferación y la invasión de una línea celular [@Wang 2020]; RAMP2 se silencia por hipermetilación del promotor en el 38 al 50 % de los tumores primarios de pulmón, y su pérdida se asoció con mayor grado [@Yue 2007]; y la proteína FHL1 estuvo disminuida en más del 90 % de 80 tumores de pulmón, en relación con el tipo histológico y la diferenciación [@Niu 2012]. El panel combina, entonces, un gen que sube en el tumor con genes del pulmón normal que el tumor pierde. Eso es coherente con lo observado en Seo: un tumor que conserva rasgos del tejido normal, o que trae mezclado mucho tejido no tumoral, se parece más a un normal. Estos trabajos son, en su mayoría, de un solo grupo y con líneas celulares: muestran asociación y efectos in vitro, no que estos genes sean causales en el tumor.

**Por qué el panel falla más en mujeres y en quienes nunca fumaron (hipótesis).** En Seo, la sensibilidad fue menor en mujeres y en quienes nunca fumaron, sin que sus tumores tuvieran puntajes de ESTIMATE más altos, pero con menor separación tumor − normal del puntaje del panel (secciones 4.3 y 4.4). Una explicación compatible es el tipo de tumor. Por su perfil de expresión, los adenocarcinomas se dividen en un tipo "unidad respiratoria terminal" (TRU), que conserva rasgos del pulmón periférico normal y tiene mutaciones de EGFR con más frecuencia, y un tipo no TRU, asociado con la proliferación [@Takeuchi 2006]; el adenocarcinoma de quienes nunca fumaron, frecuente en Asia oriental, se caracteriza por el tipo TRU [@Suda 2011]. Un tumor de tipo TRU conservaría en parte la expresión de AGER, RAMP2 y FHL1 y quedaría más cerca del normal en el puntaje del panel. No lo comprobamos: no incorporamos el estado de EGFR ni el subtipo de expresión de los pacientes, y en Seo el sexo y el tabaquismo van juntos. En dos cohortes independientes (Seo y CPTAC-3), los paneles elegidos solo con mujeres o solo con quienes nunca fumaron compartieron con los de su contraparte menos genes que dos mitades al azar del mismo tamaño, mientras que el estadio no cambió los genes elegidos. Esto sugiere que la diferencia tumor–normal varía con el sexo o el tabaquismo; en CPTAC-3 esa variación no afectó la sensibilidad del panel común, y en Seo se sumó al corrimiento de escala.

**Biología a nivel de vías.** Las vías que cambian entre tumor y normal se repitieron entre cohortes mucho más que los genes: 20 rutas Hallmark y 268 de Reactome salieron enriquecidas en las tres cohortes con el mismo signo. La biología del tumor es reproducible aunque la lista de genes no lo sea. Los genes del panel caen en algunas de esas vías, pero la mayoría de esas pertenencias son las esperables para cualquier gen muy diferencial. Frente a paneles al azar igual de diferenciales, se destacó AGER en la señalización IL2–STAT5. A diferencia de lo descrito en cáncer de mama [@Fan 2006] [@Reyal 2008], los paneles de cohorte no coincidieron en vías Hallmark. Con paneles tan cortos, que tocan de una a tres vías cada uno, esa comparación tiene poca resolución.

**Limitaciones.**

- El tejido normal adyacente no es pulmón sano: puede llevar cambios de campo del propio tumor.
- La cohorte de prueba se centra con su promedio. Como solo tiene pares, ese promedio está a mitad de camino entre tumor y normal, lo que favorece a las métricas con umbral. El AUC no se ve afectado, pero en una muestra clínica sin pareo la sensibilidad y la especificidad podrían ser algo menores.
- Tres cohortes permiten tres rotaciones; no hay una cuarta cohorte para medir la estabilidad frente a datos nuevos.
- La comparación por subgrupos y la pureza son descriptivas, sin corrección por comparaciones múltiples. En Seo, sexo y tabaquismo van juntos.
- Los paneles por subgrupo usaron 10 repeticiones al azar, de modo que su p no puede bajar de 0,09.
- Los puntajes de ESTIMATE son estimaciones a partir de la expresión. Compararlos entre cohortes procesadas distinto es frágil.
- La "validación funcional" es bioinformática: asociación con vías y bibliografía, no experimentos. Parte de esa bibliografía la leímos solo en resumen.
- No incorporamos el estado mutacional ni el subtipo de expresión, que podrían explicar los errores en Seo.

# 6. Conclusión

Con un procedimiento fijado de antemano y aplicado a tres cohortes que rotan entre entrenamiento y prueba, obtuvimos un panel de cinco genes (PYCR1, AGER, RAMP2, FHL1 y ENSG00000180440) que distingue el adenocarcinoma de pulmón de su tejido adyacente en una cohorte independiente con AUC 0,98, que es estable ante cambios de pacientes y que no muestra señales de depender de variables técnicas. Su dirección de cambio coincide con lo descrito en la bibliografía para cuatro de sus genes. La principal lección del trabajo es que discriminar y calibrar son cosas distintas: el panel ordenó bien a los pacientes de la cohorte nueva, pero su umbral no se transfirió, sobre todo en mujeres y en quienes nunca fumaron. Para usar un panel así fuera de las cohortes que lo generaron, habría que recalibrar su umbral y estudiar si su desempeño depende del subtipo molecular del tumor.

# Anexo A. Código

El código, los informes y las tablas de resultados están en https://github.com/joaquinezequiel7jp-svg/TFM_LUAD (versión de esta memoria: commit a11a57a y posteriores). El archivo README.md describe cada script, sus entradas y sus salidas; `documentacion/bitacora_TFM.md` registra cada corrida y cada decisión con su fecha. No están en el repositorio los datos crudos (se descargan del GDC y del SRA con los scripts de descarga) ni los archivos `.rds` intermedios, que los scripts regeneran.

Orden de los scripts principales:

1. Descarga: `descargar_gdc.R` (TCGA-LUAD y CPTAC-3 desde el GDC).
2. Seo: `procesar_tandas.py` (procesamiento en Galaxy), `unir_seo.R` (unión y controles) y `conjunto_seo.R` (conjunto de análisis de Seo).
3. Exploración y conjunto de análisis: `explorar_inventario.R`, `explorar_metricas.R`, `explorar_variables.R`, `explorar_expresion.R` y `explorar_informe.R`.
4. Selección por cohorte (A1 y A2): `seleccionar_panel.R`, con `funciones_seleccion.R` y `funciones_comunes.R`.
5. Rotaciones (B, C y D): `rotacion.R`; descripción de las predicciones y de la escala: `describir_predicciones.R` y `escala_panel.R`.
6. Revisión del panel: `revisar_panel.R` (modos técnico, subgrupos, sin par, paneles por subgrupo, estabilidad y pureza).
7. Validación funcional: `validar_funcion.R`.

Cada script tiene una prueba con datos inventados en `scripts/pruebas/` (por ejemplo, `Rscript scripts/pruebas/probar_revisar_panel.R`), que comprueba que el script encuentra lo que se armó a propósito y no encuentra lo que no está.

# Anexo B. Material suplementario

Las figuras de este anexo sostienen afirmaciones del texto; salen de cada script tal como están en el repositorio. Los enlaces apuntan a la versión a11a57a del repositorio, de modo que no cambian aunque el repositorio se actualice.

![](../resultados/funcion/control/control_TCGA-LUAD.png)

Figura B1. TCGA-LUAD: estadístico de Wald de DESeq2 contra el t moderado de limma-voom para cada gen, coloreado por quintil de expresión media. Los dos órdenes coinciden en lo general; es el control del cambio de DESeq2 a limma-voom para ordenar los genes del GSEA (sección 3.9) [`funcion/control/control_TCGA-LUAD.png`].

![](../resultados/seleccion/rotacion_Seo/escala/figuras/E4_escala.png)

Figura B2. Rotación hacia Seo: diferencia tumor − normal de cada gen del panel (izquierda) y puntaje lineal del ridge (derecha) en las tres cohortes. Los genes conservan el signo en Seo con menor magnitud (sección 4.3) [`rotacion_Seo/escala/escala.txt`].

![](../resultados/revision/subgrupos/figuras/auc_subgrupos_Seo.png)

Figura B3. Seo: AUC del panel del trabajo (ridge) por subgrupo clínico, con IC 95 % por bootstrap por paciente (Tabla 5) [`revision/subgrupos/subgrupos.txt`].

![](../resultados/revision/pureza/figuras/cajas_immune.png)

Figura B4. Puntaje inmune de ESTIMATE por cohorte y condición (sección 4.4) [`revision/pureza/pureza.txt`].

![](../resultados/funcion/gsea_limma/vias/figuras/paneles_vias_Hallmark_consenso.png)

Figura B5. Porcentaje de los genes de cada panel que está en el leading edge de consenso de cada ruta Hallmark (sección 4.5) [`funcion/gsea_limma/vias/vias.txt`].

Otras figuras, solo como enlace:

- Control Wald contra limma en CPTAC-3 y en Seo: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/blob/a11a57a/resultados/funcion/control/control_CPTAC-3.png y https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/blob/a11a57a/resultados/funcion/control/control_Seo.png
- Probabilidades de las tres rotaciones, con ridge y random forest y con las versiones principal y secundaria: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/seleccion/rotacion_Seo/predicciones/figuras, https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/seleccion/rotacion_CPTAC-3/predicciones/figuras y https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/seleccion/rotacion_TCGA-LUAD/predicciones/figuras
- Árboles, mapas de enriquecimiento y curvas de GSEA de las tres cohortes (Hallmark y Reactome): https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/funcion/gsea_limma/figuras
- Solapamiento de vías por cohorte y de consenso: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/funcion/gsea_limma/vias/figuras
- Histogramas del estadístico de orden: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/funcion
- AUC por subgrupo en TCGA-LUAD y CPTAC-3: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/revision/subgrupos/figuras
- Puntaje estromal de ESTIMATE: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/blob/a11a57a/resultados/revision/pureza/figuras/cajas_stromal.png
- Exploración (ejes de la PCA y variables técnicas, métricas por condición): https://github.com/joaquinezequiel7jp-svg/TFM_LUAD/tree/a11a57a/resultados/exploracion

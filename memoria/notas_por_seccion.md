# Notas para la escritura de la memoria, por sección

Ideas, argumentos y referencias que surgen durante el trabajo. Detalle técnico y cronología en `documentacion/bitacora_TFM.md`.

## Requisitos de la guía del TFM (tema 7, trabajo práctico)

- Estructura: Índice, Lista de tablas y figuras, Resumen, Introducción, Objetivos, Metodología, Resultados, Discusión, Conclusión, Bibliografía, Anexo con el código.
- 30–60 páginas (sin portada ni índice). Times New Roman 12, interlineado 1,5, justificado, espaciado 6 pt anterior / 0 posterior.
- **Objetivos en infinitivo y sobre el fenómeno biológico**, no sobre la técnica (bien: "Identificar genes cuya expresión discrimine…"; mal: "Aplicar random forest…").
- Introducción y Metodología **sin exposiciones teóricas** de técnicas (no explicar qué es un random forest).
- Resultados: (i) resumen gráfico y numérico de los datos, (ii) contrastes de hipótesis y correlaciones, (iii) comparación del rendimiento de los modelos. **Sin interpretaciones** (van en la Discusión).
- Discusión: interpretar los resultados con referencias.
- Conclusión: uno o dos párrafos.
- Código obligatorio, con enlace en el PDF. Bibliografía en Vancouver o APA.
- Defensa: video de 3–10 minutos (resumen, mayor dificultad, futuro profesional).

## Objetivos (aprobados el 2026-11-13; reemplazan la propuesta del 2026-11-03)

Texto de referencia: `OBJETIVOS.md` (raíz del repositorio). Fundamento de cada redacción: `documentacion/diseno_analisis.md` §1.

**Objetivo general:** identificar, con un procedimiento reproducible, un panel de genes cuya expresión distinga el adenocarcinoma de pulmón del tejido pulmonar normal adyacente en cohortes independientes, y caracterizar su función biológica.

**Objetivos específicos:**
1. Obtener la expresión génica de tumores y tejido normal adyacente de tres cohortes públicas independientes, con un procesamiento reproducible y documentado.
2. Seleccionar, en cada cohorte, un conjunto reducido de genes cuya expresión discrimine el tumor del tejido normal adyacente.
3. Evaluar la capacidad discriminativa de los genes seleccionados en cohortes no usadas para seleccionarlos.
4. Cuantificar la estabilidad de los genes seleccionados ante cambios en los pacientes y entre cohortes.
5. Examinar si los genes seleccionados se asocian con las variables técnicas disponibles de las muestras.
6. Caracterizar la función biológica de los genes del panel y su relación conocida con el adenocarcinoma de pulmón.

Para la Metodología: la validación funcional es *in silico*; el análisis principal clasifica por cohorte completa; el panel del trabajo se selecciona con TCGA y CPTAC y se prueba en Seo.

Alcance: adenocarcinoma vs. tejido pulmonar normal **adyacente** (no "cáncer de pulmón" en general ni lesiones benignas).

## Criterios de cumplimiento (para Metodología; fijarlos antes de ver resultados)

**El panel se considerará válido si:**
- **Rendimiento:** en cada cohorte de test (3 rotaciones) y con cada clasificador (regresión logística de referencia y random forest), AUC ≥ 0,95 (umbral propuesto) con IC 95 %; se reportan especificidad con sensibilidad ≥ 0,95 y Brier.
- **Parsimonia:** menor tamaño compatible con ese rendimiento (regla de un error estándar).
- **Estabilidad:** Jaccard entre los paneles de las tres cohortes mayor que el esperado por azar (prueba de permutación); alta frecuencia de selección dentro de cada cohorte.
- **Coherencia biológica:** enriquecimiento funcional y bibliografía consistentes con el adenocarcinoma.

**El pipeline se considerará de calidad si es:**
- **Reproducible:** código y workflows versionados y publicados, semillas fijas, versiones de herramientas registradas, datos públicos con accesiones.
- **Robusto:** conclusiones estables ante variaciones razonables del preprocesamiento (T0/T1/T4; STAR vs. featureCounts, p. ej., correlación de conteos ≥ 0,99) y ante la cohorte usada.
- **Coherente:** mismo alineador, anotación y modo de conteo que las cohortes externas (GDC); selección dentro de la validación cruzada; cada test se usa una sola vez.
- **Justificado:** parámetros elegidos por métricas de calidad documentadas, nunca por resultados de expresión diferencial ("justificado" en lugar de "optimizado": se replicó el GDC y se verificó su adecuación).
- **Técnicamente factible:** corre con recursos públicos (usegalaxy.org y una PC) en los plazos del TFM.

## Disponibilidad de datos crudos (verificado en la API del GDC, 2026-11-03)

| Cohorte | Lecturas | Conteos por gen |
|---|---|---|
| Seo (GEO/ENA) | Abiertas (FASTQ en ENA) | Generados en este trabajo |
| TCGA-LUAD | Acceso controlado (1803 BAM de RNA-seq) | Abiertos (GDC, "STAR - Counts") |
| CPTAC-3 LUAD | Acceso controlado (1338 BAM de RNA-seq) | Abiertos (GDC, "STAR - Counts") |

- Solo Seo permite estudiar el preprocesamiento (recortes, strandedness, contador).
- **Justificación central de la armonización:** como TCGA y CPTAC no se pueden reprocesar, se lleva Seo al procesamiento del GDC (STAR, GENCODE v36, conteo sin hebra).
- La robustez se demuestra en dos niveles: en Seo, frente a variaciones del preprocesamiento; entre cohortes, por la estabilidad del panel.
- **Limitación (Discusión):** el procesamiento de TCGA y CPTAC es fijo; diferencias no replicables (genoma con señuelos y virales, versión de STAR) quedan documentadas.

## Introducción

- Adenocarcinoma de pulmón: subtipo más frecuente de cáncer de pulmón.
- RNA-seq permite medir expresión, variantes y fusiones (Prodduturi et al., 2018).
- Estado del arte en selección de genes y clasificación:
  - Taxonomía de métodos de selección (filtro, envoltorio, integrado, híbrido): Alharbi y Vakanski (2023), sección 3.
  - KnowSeq (Castillo-Secilla et al., 2021): genes diferenciales → mRMR → clasificadores → enriquecimiento; panel de 6 genes.
  - ECMarker (Jin et al., 2021): modelo interpretable; validación en TCGA y supervivencia.
  - Lyu y Haque (2018): CNN pan-cáncer; los "biomarcadores" reflejan en gran parte el tejido de origen.
- Problemas conocidos del área: sesgo de selección (Ambroise y McLachlan, 2002); inestabilidad de las firmas génicas (Ein-Dor et al., 2005). *Referencias a verificar.*

## Metodología

- **[Reemplazado el 2026-11-13: ya no hay un "dataset de descubrimiento"; tres cohortes con rotación y panel del trabajo seleccionado con TCGA y CPTAC, probado en Seo.]** Dataset de descubrimiento: Seo et al. (2012), GSE40419 / ERP001058. Identificación de corridas verificada (164/164; 159 verificadas por nombre de archivo, 0 discrepancias); 4 corridas excluidas y por qué.
- Diseño pareado tumor–normal (77 pares). **[18/11: 5 tumores de Seo (LC_S1–S5) sin FASTQ en ENA; se intentan con fasterq-dump y, si no, con las resubidas de 2013; si no se consiguen, 72 pares, declarado.]**
- **(18/11) Recorte de Seo, criterio fijado antes de ver la comparación:** T0 (sin recorte) por defecto, por coherencia con el GDC; se cambia solo ante un problema claro de T0 (umbrales de 5 puntos, elegidos y declarados); control con la correlación de conteos (≥ 0,99). Denominador de todos los porcentajes: pares crudos (FastQC).
- **(18/11) Exploración:** "extremo" se define por cohorte y condición (mediana y MAD de los tumores, por un lado, y de los normales, por el otro), solo con los archivos que entran por tipo de muestra; todos los cálculos de la exploración usan esa misma base.
- Preprocesamiento en Galaxy: workflow versionado, índice hg38canon (por qué no hg38 completo), GENCODE v36 (misma anotación que el GDC).
- Optimización del recorte con criterios de calidad, **nunca con resultados de expresión diferencial**.
- Verificación empírica de la strandedness (no figura en los metadatos).
- **[Reemplazado: tres cohortes (TCGA, CPTAC, Seo), rotación dejando una afuera; ver `diseno_analisis.md` §1.]** Diseño del análisis: validación cruzada entre estudios (Seo ↔ TCGA); selección de genes repetida dentro de cada grupo de la validación cruzada; test usado una sola vez; Brier en lugar de MSE.
- **[Reemplazado el 2026-11-15/16: exploración con tres vías (métricas, ejes de la PCA con η²_H y Spearman, alineación con la condición) y marcado de los genes del panel con P1–P4; ver `diseno_analisis.md` §1.]** Covariables técnicas: Wilcoxon pareado + correlación con componentes de la expresión dentro de cada condición; análisis de sensibilidad.
- **(20/11) Reproducibilidad de las salidas:** cada script de la exploración deja un informe de texto que cita, junto a cada tabla, su archivo (`tablas/`, con el código de la pregunta que responde) y las figuras en PNG y PDF (`figuras/`); las pruebas con datos inventados comprueban que toda tabla citada exista y que no haya tablas sin citar. Sirve para el apartado de disponibilidad del código y para las figuras de la memoria (PDF vectorial).
- **(21/11) Conteo de sensibilidad de Seo (featureCounts sobre el BAM de STAR): se cuentan también los pares con una sola lectura alineada (Singleton; `only_both_ends` = false), en todas las muestras.** Declararlo (pedido del usuario): sin ese ajuste, featureCounts perdía 35 % y 58 % de los pares en dos tumores de la serie C contra 6 % en los normales.
- **(22–23/11) Producción de Seo en Galaxy (declarar en Metodología):** dos servidores en paralelo (usegalaxy.org y usegalaxy.eu) con las mismas versiones (fasterq-dump 3.1.1, FastQC 0.12.1, STAR 2.7.11b, featureCounts 2.1.1, samtools 1.22) y el mismo índice (hg38canon) + GENCODE v36; workflows generados por script e importados con control de que la copia de cada servidor coincide con el repositorio; tandas enteras por servidor (pares en el mismo servidor, salvo pares "mixtos" declarados: LC_C19 y los relanzados); 6 corridas reusadas de la comparación de recortes (mismo STAR); relanzamiento automático solo ante fallas del servidor (hasta 5, en el otro servidor); sin umbrales de calidad en el procesamiento (las exclusiones salen de la exploración, igual que en TCGA y CPTAC); verificación por script de cada corrida (descarga completa contra NCBI, salidas no vacías, parámetros contra referencia); intermedios (FASTQ, BAM) purgados; ningún BAM conservado. LC_S1–S5: si las originales no bajan, resubidas de 2013 con equivalencia por nombre de archivo y tamaño en NCBI. Disponibilidad: salidas por corrida fuera del repositorio (`datos_seo`, ~6 GB), con `trabajos.json` de trazabilidad. Detalles de procedimiento (23/11): una historia por servidor con almacenamiento permanente para el GTF y las listas; cada lista se compara con el plan y se controla después de subirla; la purga se decide por la procedencia de cada archivo (lo que produjo la invocación menos las salidas marcadas), con registro previo; métricas por corrida informadas sin umbrales.
- **(24/11) Robustez de la comunicación con Galaxy (detalle técnico, para Metodología o el anexo):** cada pedido a la API tiene un plazo máximo (300 s sin datos); las consultas se reintentan (hasta 4 intentos) y los pedidos que crean o borran algo nunca se reintentan solos (evita invocaciones duplicadas); el script informa cada etapa con la hora. Motivo: un lanzamiento quedó colgado ~1 h esperando una respuesta de usegalaxy.org que no llegó.
- **(24/11) Sexo por expresión (control de identidad, pregunta 11):** XIST contra el promedio de RPS4Y1, DDX3Y, KDM5D, UTY y EIF1AY (VST); cortes = punto medio del hueco más ancho entre los **normales** de cada cohorte, en cada eje (el tejido normal no tiene pérdida del Y ni XIST encendido), sin usar el sexo registrado; TCGA 5,96 / 8,51, CPTAC 11,29 / 8,50. "Ambiguo" (los dos valores altos o los dos bajos) no cuenta como discordancia: en tumores es esperable. Discutir: la pérdida del Y y la activación de XIST en tumores de hombres.
- Seguir **TRIPOD+AI** y **STARD** (ver `memoria/guias_reporte/guias_reporte.md`).

## Resultados

- (Pendiente)
- Piloto: alineamiento 93–98 %; asignación ~70 %; pérdida en el recorte 22–54 %, mayor en tumores.
- **(20/11) Comparación de recortes (3 pares de Seo, T0/T1/T4):** la regla fijada de antemano elige T0. T1 ≈ T0 (r de conteos 0,999–1,0). T4 pierde 22–81 % de los pares y amplía la diferencia tumor − normal en asignadas (de −3,8/−9,8 a −28,6/−46,5 puntos en los pares de la serie C). Hebra de Seo: sin hebra (0,50). STAR GeneCounts contra featureCounts: r 0,992–0,996; en los tumores de la serie C featureCounts asigna 11–19 puntos menos (pares Singleton: 35 % y 58 %). Tabla en `resultados/comparacion_recortes/comparacion/`.
- **(20/11) Métricas técnicas de TCGA y CPTAC (script 2):** hebra: CPTAC con hebra en los 443 archivos (0,90–0,95); TCGA sin hebra salvo 23 tumores. Tumores contra normales (A): TCGA asignan menos (A = 0,17) y multimapean más (0,80); CPTAC concentran más lecturas en el gen más expresado (0,88) y tienen menos % sin gen (0,25). Archivos extremos en al menos una métrica de destino (2,5 / 3,5 / 5 MAD): TCGA 101 / 62 / 39 de 550; CPTAC 83 / 50 / 26 de 443. Fuente: `resultados/exploracion/metricas/metricas.txt`.

## Discusión

- **Precisiones del 99–100 % en la bibliografía:** muchos trabajos (p. ej., la tabla 4 de Alharbi y Vakanski, 2023) reportan precisiones muy altas sin informar si la selección de genes se hizo dentro de la validación cruzada ni si hubo cohorte externa: señal de posible sesgo de selección. Contrastar con el diseño de este trabajo.
- **Techo esperado** en tumor vs. normal (AUC ~0,98–0,99): por eso el énfasis en tamaño del panel, estabilidad y validación externa.
- **Diferencias de procesamiento entre cohortes:** TCGA procesado por el GDC (STAR, GRCh38.d1.vd1) y Seo con nuestro workflow; la misma anotación (GENCODE v36) atenúa pero no elimina. Validar entre cohortes es una prueba más exigente.
- **Diferencias poblacionales:** Seo (coreanos, muchos no fumadores, más EGFR) vs. TCGA (mayormente norteamericanos, fumadores, más KRAS).
- **Tejido normal adyacente no es tejido sano** (efecto de campo); posible sesgo de espectro: el escenario clínico real compara tumor vs. lesión benigna.
- **(21/11) Más pares Singleton en los tumores que en los normales** (35 % y 58 % en dos tumores de la serie C, 6–7 % en los normales y en LC_S6; comparación de recortes): comunicarlo y, si se investiga, explicar por qué (pendiente; hipótesis: cola de baja calidad de R2 en la serie C).
- **Calidad técnica distinta entre tumor y normal** observada en el piloto (posible variable de confusión): discutir según el resultado del análisis de covariables. **(20/11)** La comparación de recortes lo confirma en 3 pares: los tumores asignan menos que sus normales, y un recorte agresivo (T4) multiplica esa diferencia; por eso se eligió no recortar (T0), como el GDC. Los pares con un solo extremo alineado se concentran en los tumores de la serie C.
- **Reproducibilidad de los paneles:** interpretar el Jaccard entre Seo y TCGA a la luz de Ein-Dor et al. (2005): paneles distintos pueden predecir igual de bien.
- Limitaciones de datos: LC_S1–S5 sin FASTQ en ENA; 10 tumores sin normal.
- **[Actualizado el 2026-11-18: el conteo principal de Seo es STAR GeneCounts, como el GDC; featureCounts sobre el mismo BAM es análisis de sensibilidad. STAR GeneCounts tampoco cuenta multimapeo ni lecturas sobre dos genes (bitácora, 2026-11-05), así que la limitación vale igual, y también para TCGA y CPTAC.]** **Limitación de la cuantificación: multimapeo y fragmentos ambiguos.** Se usó la configuración por defecto de featureCounts: los fragmentos que se alinean en varios lugares del genoma (multimapeo; 8–11 % en el piloto) y los que caen en dos genes superpuestos (ambiguos; ~5 %) **no se cuentan**. Es la opción más conservadora (no asigna conteos a genes equivocados) y la habitual con DESeq2, pero **subestima los genes con parálogos casi idénticos, pseudogenes o repeticiones, y los genes superpuestos**. Para la mayoría de los genes el efecto es despreciable. Alternativas no usadas: contar en todos los lugares (`-M`, infla), repartir en fracciones (`-M --fraction`, reparte a ciegas), asignación al gen de mayor superposición (`--largestOverlap`), o asignación probabilística con salmon/RSEM + tximport (la más precisa). **Revisar si algún gen del panel pertenece a una familia de parálogos o se superpone con otro gen**; si es así, mencionarlo explícitamente.

## Conclusión

- (Pendiente)

# Diseño del análisis: descubrimiento y validación del panel de genes

Acordado el 2026-10-27. Ver también `documentacion/bitacora_TFM.md`.

**[Nota del 2026-11-18, revisión de coherencia] Cómo leer este archivo:** la **sección 1** es la revisión vigente del diseño (desde el 2026-11-12). Las secciones 2 a 14 son **antecedentes**: varias partes quedaron reemplazadas (p. ej., la sección 2, de dos cohortes, y la sección 3, "cohorte de descubrimiento"; las secciones 14 con la v0.1 del control de calidad y el rótulo "épsilon²", luego η²_H). Ante una contradicción, vale lo decidido en la sección 1.

## 1. Producto

- **Producto principal:** un **panel de genes** cuya expresión distingue adenocarcinoma de pulmón de tejido pulmonar normal, obtenido con un pipeline reproducible (el método).
- **Frase objetivo de la Conclusión (acordada el 2026-11-13):** "Identificamos un panel de *n* genes que distingue adenocarcinoma de tejido normal adyacente en cohortes no usadas para seleccionarlo, con un procedimiento reproducible cuya estabilidad cuantificamos." Cada parte del diseño debe servir a alguna parte de esta frase.
- **Revisión del diseño desde los objetivos (iniciada el 2026-11-13).** Orden: objetivo general → objetivos específicos → revisión de cada sección del diseño contra ellos.
  - **Decidido (2026-11-13):** el análisis principal clasifica **por cohorte completa** (centrado por cohorte); la versión de **muestra única** es un análisis secundario opcional, declarado de antemano. Motivos: es lo que pide el objetivo; tumor vs. normal adyacente no es una necesidad diagnóstica real (el valor es metodológico y biológico); tiempo.
  - **Objetivo general (aprobado el 2026-11-13):** "Identificar, con un procedimiento reproducible, un panel de genes cuya expresión distinga el adenocarcinoma de pulmón del tejido pulmonar normal adyacente en cohortes independientes, y caracterizar su función biológica."
  - **Objetivos específicos (en revisión, de a uno):**
    1. (Aprobado el 2026-11-13) "Obtener la expresión génica de tumores y tejido normal adyacente de tres cohortes públicas independientes, con un procesamiento reproducible y documentado." No dice "homogéneo": TCGA y CPTAC usan los conteos del GDC; Seo se procesa en Galaxy desde las lecturas crudas.
    2. (Aprobado el 2026-11-13) "Seleccionar, en cada cohorte, un conjunto reducido de genes cuya expresión discrimine el tumor del tejido normal adyacente." Un conjunto que discrimina en conjunto (panel), no una lista de genes diferenciales; la regla del tamaño es parte del método.
    3. (Aprobado el 2026-11-13) "Evaluar la capacidad discriminativa de los genes seleccionados en cohortes no usadas para seleccionarlos." Consecuencia: todo panel que se informe debe tener una cohorte que no participó en su selección.
    4. (Aprobado el 2026-11-13) "Cuantificar la estabilidad de los genes seleccionados ante cambios en los pacientes y entre cohortes." Se usa "estabilidad" (cuánto cambian los genes elegidos al cambiar los datos) y no "reproducibilidad", que en el objetivo general significa que el procedimiento se puede volver a ejecutar.
    5. (Aprobado el 2026-11-13) "Examinar si los genes seleccionados se asocian con las variables técnicas disponibles de las muestras." No dice "independiente": solo se pueden examinar las variables conocidas, y no hallar asociación no prueba que no exista. "Disponibles": el alcance depende de lo que informa cada cohorte.
    6. (Aprobado el 2026-11-13) "Caracterizar la función biológica de los genes del panel y su relación conocida con el adenocarcinoma de pulmón." Es la "validación funcional" del título, en sentido computacional (*in silico*: enriquecimiento funcional y bibliografía), no experimental; se aclara en la Metodología.
  - **Panel del trabajo (decidido el 2026-11-13; reemplaza al "panel final = genes en al menos 2 de 3 paneles" de §9.7 y §10.7, que no tenía cohorte de prueba):**
    - Es **uno de los tres paneles de rotación, elegido por una regla fijada de antemano**: el seleccionado con **TCGA y CPTAC** (intersección de sus paneles por cohorte) y probado en **Seo**. Motivo: Seo es la única cohorte con procesamiento distinto del GDC, así que es la prueba más exigente. Costo: el panel no usa los pares de Seo para elegir genes.
    - Se define aplicando el procedimiento **una sola vez con todos los pacientes** (sin remuestreo, sin corte por frecuencia). Se descartó la selección por estabilidad (panel = genes más frecuentes en remuestreos; Meinshausen y Bühlmann, 2010) por requerir un umbral más y multiplicar el cómputo.
    - Las otras dos rotaciones se mantienen: evidencia de que el procedimiento funciona con otras combinaciones.
    - Opcional si hay tiempo: cuarta cohorte para probar un panel de consenso.
  - **Estabilidad: qué se mide y entre qué paneles (2026-11-13).** Jaccard = genes en común / genes en total.

    | Nivel | Jaccard entre… | Qué muestra |
    |---|---|---|
    | 1. Entre cohortes | los paneles **por cohorte, antes de la intersección** (TCGA–CPTAC, TCGA–Seo, CPTAC–Seo) | si la selección elige genes parecidos con pacientes distintos (no comparten muestras). Jaccard(TCGA, CPTAC) = panel del trabajo / unión |
    | 2. Dentro de una cohorte | paneles de la misma cohorte con subconjuntos de pacientes | sensibilidad de la selección a cambios en los pacientes |
    | 3. Por gen | (no es Jaccard) frecuencia con que cada gen del panel del trabajo vuelve a aparecer en el nivel 4 | qué genes son firmes y cuáles entraron por poco |
    | 4. Panel de intersección | paneles de intersección al **repetir todo el procedimiento** con remuestreo de pacientes de TCGA y CPTAC (p. ej., 100 veces) | estabilidad del panel que se entrega |

    Límites: el nivel 4 mide estabilidad ante cambios de pacientes dentro de las mismas cohortes, no ante una cohorte nueva (harían falta 4 cohortes para dos intersecciones independientes), y cuesta cómputo. Los tres paneles de rotación comparten datos entre sí: su Jaccard sale inflado y, si se informa, se aclara.
  - **Revisión de la metodología, un paso a la vez (acordado el 2026-11-13).**
    - **Cómo se trabaja cada paso:** (1) qué dice hoy el diseño sobre ese paso; (2) si sirve al objetivo, si es lógico y si se usa en trabajos similares; (3) qué queda decidido y qué queda pendiente. Lo ya hecho se revisa igual; lo que no sirva a ningún objetivo se saca o queda como opcional.
    - **Orden de los pasos (corregido el 2026-11-14 por observación del usuario: el conjunto de análisis depende de lo que muestra la exploración, así que la exploración va antes).** Lógica: primero se tienen los datos, después se los explora, y con eso a la vista se decide qué entra. Las referencias a "paso N" escritas antes de esta corrección usan la numeración vieja (conjunto de análisis = 2; variables técnicas = 4; preparación = 5; selección = 6).

      | Paso | Qué se define | Objetivo |
      |---|---|---|
      | 1 | Las cohortes: cuáles son y de dónde sale cada una | 1 |
      | 2 | El procesamiento: cómo se llega a los conteos en cada cohorte | 1 |
      | 3 | **La exploración**, sobre todos los archivos: métricas, variables registradas, extremos, asociaciones | 5 |
      | 4 | **El conjunto de análisis**: criterios congelados e informe de exclusión | 1 |
      | 5 | Las variables técnicas en el conjunto de análisis: ¿alineadas con tumor o normal? | 5 |
      | 6 | La preparación de la expresión: filtro de genes y normalización | 2 |
      | 7 | La selección de genes en cada cohorte | 2 |
      | 8 | El clasificador y la prueba en la cohorte no vista | 3 |
      | 9 | La estabilidad | 4 |
      | 10 | La asociación de los genes del panel con las variables técnicas | 5 |
      | 11 | La función biológica | 6 |

      Estado del conjunto de análisis: decisiones a, b y c cerradas (abajo); d (varios archivos por paciente), e (anotaciones del GDC) y la elección del umbral quedan **para después de ejecutar la exploración**; f (qué pasa con el par) es una regla general, pendiente. Siguiente tema: **diseñar la exploración** (qué preguntas responde y qué tablas entrega), antes de programar la v0.2. **[Actualizado el 2026-11-16:** salidas de las preguntas 1 a 5 decididas (tabla única de las 13 preguntas, paso 3); siguen las salidas de las preguntas 6 a 13.**]**
    - **Paso 1, cerrado el 2026-11-14: las cohortes.** TCGA-LUAD y CPTAC-3 (conteos del GDC) y Seo (lecturas crudas, procesadas en Galaxy). Se mantiene la **rotación dejando una cohorte afuera** (las tres rotaciones); la rotación principal, fijada de antemano, es la que selecciona con TCGA y CPTAC y prueba en Seo (panel del trabajo). Las otras dos rotaciones son evidencia adicional de que el procedimiento funciona con otras combinaciones.
      - Independencia: pacientes, laboratorios y poblaciones distintos en las tres; el procesamiento solo es independiente entre Seo y las otras dos (TCGA y CPTAC comparten el pipeline del GDC). Por eso Seo es la prueba principal.
      - A tener presente: tamaños desparejos (pares: TCGA 53, CPTAC 215, Seo 77; el de CPTAC se contó fuera de los scripts, pendiente de confirmar en el paso 2) **[2026-11-18: confirmado por script, `explorar_inventario.R`: TCGA 53, CPTAC 215, Seo 77; en Seo, 5 de esos 77 tumores (LC_S1–S5) no tienen FASTQ en ENA: con FASTQ disponibles son 72 pares (comando a mano, fuera de los scripts)]** → paso 6; tipos de biblioteca distintos (poliA en TCGA y Seo; depleción de ribosomal en CPTAC) → paso 5.
    - **Paso 2 (numeración vieja; hoy paso 4), en revisión: el conjunto de análisis.** Decisiones: (a) unidad = paciente con un tumor y un normal [decidida]; (b) tipos de muestra; (c) criterios técnicos de exclusión; (d) qué archivo se elige si hay varios; (e) exclusión por anotaciones del GDC; (f) qué pasa con el par si se excluye una de sus muestras.
      - **(d) Principios decididos el 2026-11-17; regla concreta después de ver la salida de la pregunta 8.** Principios: (1) **técnica**: solo métricas técnicas y campos del GDC, **nunca la expresión** (sería fuga); (2) **única y en orden**: una lista de criterios aplicada igual a todos los pacientes, nada caso por caso; (3) el último criterio **desempata siempre**; (4) **declarada y congelada** antes de seleccionar genes, aplicada por el script del conjunto de análisis, que informa qué archivo quedó y por qué. **Criterios candidatos** (orden tentativo; se confirman al ver la salida 8): 1) preferir el archivo que no es extremo en una métrica de destino; 2) preferir el archivo que no está en un grupo señalado por las preguntas 6 o 7 (**propuesta del usuario**; p. ej., el de una placa no corrida antes que el de una placa corrida en % sin gen); 3) el de más lecturas; 4) el primero por identificador (desempate fijo).
      - **(b) Aprobada el 2026-11-14:** entran solo "tumor primario" y "tejido normal sólido". Quedan fuera, con motivo declarado, los tumores recurrentes (2 en TCGA: ya pasaron por tratamiento) y las metástasis (3 en CPTAC: no son tumor en pulmón). Coherente con las corridas excluidas de Seo.
      - **Informe de exclusión (acordado el 2026-11-14):** lo genera **un solo script**, el que arma el conjunto de análisis. Se ejecuta **después** de la exploración (que aporta las métricas y los metadatos) y **antes** de seleccionar genes, con los criterios ya declarados y congelados. Forma: diagrama de flujo de muestras por cohorte (archivos iniciales → excluidos por cada motivo, en orden → pares finales), como piden las guías de reporte (STARD). Cada archivo excluido figura con su motivo.
      - **(c) Reformulada el 2026-11-14 (observación del usuario):** los criterios técnicos concretos **no se fijan ahora**; se definen **después** de la exploración de cada cohorte, que se hace como si no se conocieran los datos. Lo que se fija de antemano son las **reglas** para derivarlos (pendiente de aprobar): técnicos y no de rendimiento; justificados por algo externo a los datos; congelados antes de seleccionar genes.
      - **[REEMPLAZADO el 2026-11-14 al descartar la regla de exclusión de grupos; ver "CRITERIOS DE EXCLUSIÓN TÉCNICA VIGENTES". Hoy las variables nunca excluyen: un archivo sale solo por sus propias métricas, y toda variable asociada va a covariables. Se conserva como registro.]** **Dos destinos de un hallazgo de la exploración** ("la variable técnica V se asocia con el síntoma S"; síntomas = métricas técnicas, p. ej. % de lecturas asignadas o ambiguas):
        - **Excluir archivos:** cuando el hallazgo señala una **minoría de archivos producidos de otra manera** (otro protocolo de biblioteca, otra conservación) o un **archivo extremo**. Se puede prescindir de ellos sin perder la cohorte. Va al informe de exclusión.
        - **Conservar como covariable:** cuando la variable **recorre toda la cohorte** (todos los archivos tienen una placa, un centro, un flow cell; las métricas continuas). No se puede excluir. Va a la lista de covariables, que se usa para (i) ver si está alineada con tumor/normal en el conjunto de análisis y (ii) examinar después los genes del panel (objetivo 5).
      - **[2026-11-16: las dos reglas de este punto quedan A CONFIRMAR después de ver las salidas de las preguntas 3 y 4; ver "REABIERTA" y "A CONFIRMAR" más abajo.]** **CRITERIOS DE EXCLUSIÓN TÉCNICA VIGENTES (cerrado el 2026-11-14):** un archivo se excluye **solo por lo que muestran sus propias métricas**: (i) regla del archivo extremo (métricas de destino, umbral a elegir con la tabla) y (ii) regla de la hebra (clase distinta de la mayoritaria de la cohorte). Las variables del GDC **no excluyen**: explican los extremos (Fisher), van a la lista de covariables y se interpretan en la Discusión. La clasificación de variables en método/lote queda solo para interpretar.
      - **Regla de exclusión de grupos: DESCARTADA el 2026-11-14** (se conserva el texto como registro). Motivos: (1) con la regla del archivo extremo, solo agregaba los archivos no extremos de un grupo de otro método, caso no observado (los 11 FFPE de TCGA son todos extremos); (2) su condición 2 (decidir si un campo indica "otro método" y respaldarlo con bibliografía) es un juicio humano campo por campo, no aplicable por script y con casos dudosos (p. ej., `aliquot_volume`); un juicio así no debe decidir qué datos entran. Consecuencia aceptada: un archivo de otro método con métricas normales se conserva, y su método queda como covariable (objetivo 5). Texto de la regla descartada: Se excluye si se cumplen todas: (1) comparten un valor de una variable técnica; (2) ese valor indica **otro método de obtención** (conservación, protocolo de biblioteca), no otro lote del mismo método (placa, centro, flow cell, fecha), con respaldo externo de que el método cambia lo que se mide; (3) **distancia:** la mediana del grupo es un valor extremo en al menos una métrica **de destino de las lecturas** (mismo umbral que para un archivo; mediana y MAD calculadas una sola vez con todos los archivos de la cohorte); (4) son **minoría** en la cohorte. Si falta alguna, el grupo se conserva y la variable va a la lista de covariables. Ejemplo en TCGA: FFPE (mediana 61,7 % de lecturas sin gen) se excluye; OCT (5,86 %) no. La clasificación método/lote de cada variable se escribe en un archivo, con su fuente.
      - **Origen del umbral de "extremo" (revisado el 2026-11-14).** El valor 5 usado hasta ahora es un **umbral elegido** por nosotros, no de la bibliografía. El método (distancia a la mediana en unidades de MAD) sí es estándar; los valores publicados son más bajos: 3,5 (Iglewicz y Hoaglin, 1993; puntaje z modificado, citado en el manual del NIST) y 2,5 (Leys et al., 2013). **Decidido el 2026-11-14:** el umbral se elige **después** de ver, por script, cuántos archivos marca cada valor (2,5; 3,5; 5) en cada métrica y cohorte; se congela antes de seleccionar genes. No hay fuga: en ese momento solo se cuentan archivos, sin genes ni clasificador. Leys et al. (2013) se confirmó de forma indirecta (documentación del paquete de R `performance`, función `check_outliers`): leer el original antes de citarlo.
      - **Dos caminos de exploración, complementarios (decidido el 2026-11-14).** (O) **Outliers primero:** marcar los archivos extremos en cada métrica y probar, para cada valor de **todos** los campos (no solo placa, hebra y condición, como en la v0.1), si los extremos se concentran ahí; ve grupos lejanos y archivos sueltos; alimenta el destino **excluir**. (G) **Grupos primero:** comparar la distribución completa de cada métrica entre los grupos de cada campo; ve corrimientos moderados de un grupo entero; alimenta el destino **covariables**.
      - **Qué métricas pueden motivar una exclusión (decidido el 2026-11-14).** Las once métricas no pesan igual. Se clasifican en un archivo declarado, con justificación:

        | Clase | Métricas | ¿Puede motivar una exclusión? |
        |---|---|---|
        | Destino de las lecturas | % asignadas, % sin gen, % sin mapear, % multimapeo, % ambiguas, fracción de hebra | **sí**: un valor raro indica biblioteca o ARN distintos |
        | Cantidad | lecturas totales, genes detectados | no sola: se conserva como covariable (la normalización compensa en buena parte) |
        | Composición | % mitocondrial, % ribosomal, % del gen más expresado | no sola: puede ser biológica (en TCGA, los 34 extremos de mitocondrial y ribosomal son tumores); covariable |

        Motivos: no todas indican un cambio de método; los cinco porcentajes de destino suman 100 (no son pruebas independientes); con muchas métricas es más fácil que alguna dé extremo. Se descartó pedir "al menos dos métricas" porque las de destino se mueven juntas.
      - **[REABIERTA el 2026-11-16, pedido del usuario] Regla del archivo extremo:** no se da por buena hasta ver la salida de la pregunta 4 con los archivos marcados. Motivo: con varias métricas, muchos archivos pueden ser extremos en al menos una (adelanto fuera de los scripts, TCGA, métricas de destino sin la hebra: 91, 56 y 34 de 552 archivos con 2,5, 3,5 y 5 MAD; 17, 16 y 12 de los 116 archivos pareados); y las métricas no pesan igual. Pendiente: definir cómo se ve el peso de cada métrica (ver preguntas_repaso, 2026-11-16).
      - **[REEMPLAZADO el 2026-11-18, pedido del usuario] Vara de los extremos por cohorte Y CONDICIÓN.** La mediana y la MAD del z robusto (y la asimetría de Bowley que decide si se usa la MAD doble) se calculan **por cohorte y condición** (tumores con tumores, normales con normales), una sola vez, antes de excluir nada. Motivos: (1) "extremo" significa raro **comparado con sus pares**; con la vara de toda la cohorte, en TCGA (496 tumores, 54 normales) la mediana la ponen casi solo los tumores y un normal sano podría salir extremo por ser normal; (2) coherencia con el resto del diseño, que ya trabaja por condición (resumen de métricas, atípico en la expresión, Fisher del peso, preguntas 6 y 7); (3) la tabla de calibración solo mostraba el sesgo, no lo evitaba; (4) los tamaños alcanzan (el menor: 54 normales de TCGA). Lo que se pierde: si toda una condición fuera técnicamente peor, la vara por condición no lo marca; eso es un grupo corrido y lo ven la pregunta 7 y la PCA. **[Corrección del mismo día: la pregunta 7, tal como está registrada, compara los grupos de cada campo técnico y no nombra la condición; donde la condición se ve entera es en la salida 2a/2d (tumor y normal lado a lado), y si la diferencia llega a la diferencia tumor−normal de los genes lo mide la decisión 1 (d contra Δ en los pares). Dentro de una cohorte, un corrimiento técnico perfectamente alineado con la condición no se distingue de la biología; la defensa es la prueba en otra cohorte (§14.8).]** **[Aprobado el 2026-11-18] Solo los archivos que entran forman la vara:** tumores primarios y normales sólidos. Los 2 tumores recurrentes de TCGA y las 3 metástasis de CPTAC figuran en las tablas con sus valores, marcados "no entra", sin z (no mueven la mediana ni la MAD). **[Aprobado el 2026-11-18] Regla única para toda la exploración:** el script 1 lista todos los archivos (columna `entra`); el script 2 muestra los valores de los que no entran, sin z; los scripts 3, 4 y 5 (VST, atípico, PCA, sexo, variables, informe) calculan **solo con los archivos que entran** (etapa 1, tipo de muestra: TCGA 550, CPTAC 443, Seo 164 según `inventario_archivos.tsv`). Los archivos repetidos de un paciente entran en todos los cálculos (la decisión d es posterior). Los tumores de Seo sin FASTQ entran pero figuran "sin datos". Motivo: misma base en todas las salidas; ningún número depende de archivos que nunca se usan (el atípico, además, no se puede calcular en un grupo "otro" de 2–3 archivos). **Corrección del registro:** el 2026-11-18 Claude justificó la vara de toda la cohorte con "una sola vara por cohorte" y "pocos normales"; esos argumentos **no estaban registrados** (el texto de abajo solo decía "una sola vez, antes de excluir nada").
      - **Regla del archivo suelto extremo (aprobada el 2026-11-14).** Un archivo se excluye si es extremo en al menos una métrica de destino de las lecturas (umbral a elegir con la tabla). Mediana y MAD se calculan una sola vez con todos los archivos de la cohorte, antes de excluir nada. **[2026-11-18: la vara pasa a ser por cohorte y condición; ver arriba.]** Las métricas de cantidad y composición no excluyen: el archivo queda marcado. Cada exclusión figura en el informe con métrica, valor y umbral. Práctica habitual (p. ej., KnowSeq elimina muestras atípicas detectadas por al menos 2 de 3 métodos).
      - **Cómo encajan las reglas con el camino de outliers:** (1) marcar extremos; (2) Fisher por familia de campos: **explica** los extremos (si se concentran en un grupo), no excluye; va al informe y a la lista de covariables; (3) regla del archivo suelto: sale cada archivo extremo, por su propia métrica; (4) **[descartada el 2026-11-14; ver "Regla de exclusión de grupos: DESCARTADA"]** regla de grupos: sale el grupo **entero**, incluidos sus archivos no extremos, si los hay, porque comparten otro método. (Corrección: en TCGA no existe un "FFPE de valor intermedio"; los 11 FFPE son extremos en % sin gen con umbral 3,5 y con 5. El archivo "intermedio" del 12/11 se refería a la hebra. El caso queda como posible, no observado.)
      - **Revisión de coherencia del 2026-11-14** (pedido del usuario: ver si lo registrado hoy contradice el resto del documento):
        - Corregido en el texto: la regla de grupos decía "al menos una métrica técnica" (ahora: de destino) y "respecto del resto" (ahora: umbral único por cohorte); el ejemplo de objetivo con "independiente" (reemplazado por el objetivo 5 aprobado).
        - **Reemplazado por lo de hoy:** la tabla de "Principios" de §14.8, Uso 1 (lista fija: hebra, FFPE, \|z\| > 5) pasa a ser un **ejemplo de lo hallado en TCGA**, no criterios fijados de antemano; el umbral 5 de §14.2 y §14.8 queda **sin fijar**; "panel final" de §9.7 y §10.7 (ya anotado).
        - **Contradicción con §14.6:** allí se dice que los archivos de un grupo técnico "confundido" con la condición "se excluyen o se tratan". Con las reglas de hoy, la exclusión depende solo del método y de las métricas, **nunca de la condición**; la confusión es un resultado descriptivo (Uso 2). Vale lo de hoy.
        - **Problema abierto 1 (fracción de hebra):** esta métrica tiene una dispersión muy chica; con \|z\| > 5, la placa A24H tenía 23 de 30 archivos "extremos" por una diferencia de 0,483 contra 0,499. La regla del archivo suelto los excluiría, contra lo acordado (A24H es un lote, no otro método). Pendiente de decidir (propuesta: para la fracción de hebra, usar las clases ya declaradas en §14.2 —sin hebra 0,4–0,6; con hebra < 0,1 o > 0,9— en lugar del z).
        - **Problema abierto 2 (hebra y regla de grupos):** el campo de hebra del GDC está vacío (551 de 552 en TCGA), así que "biblioteca con hebra" solo se conoce por la fracción de hebra. No puede usarse en la regla de grupos (sería circular, §14.7): esos archivos salen por la regla del archivo suelto.
        - **Comprobación con datos de TCGA (cálculo fuera de los scripts; debe salir de la v0.2):** la MAD de la fracción de hebra es 0,0012; los 23 archivos de A24H marcados valen entre 0,473 y 0,500, y ninguno es de un paciente pareado. Hay un hueco limpio: 529 archivos entre 0,473 y 0,502, y 23 por encima de 0,6. OCT: 0 archivos extremos en % sin gen con umbral 5 (1 con 3,5); Fisher p = 0,25 (el camino de outliers no ve ese corrimiento, como decía la tabla). Adelanto de la tabla de umbrales, métricas de destino sin la fracción de hebra: archivos extremos en alguna métrica, 91 (2,5), 56 (3,5) y 34 (5) de 552; entre los 116 archivos pareados, 17, 16 y 12.
        - Precisión sobre la tabla de los dos caminos: el camino de grupos no usa umbral de "extremo", pero sí umbrales propios (q < 0,05; grupos de al menos 3 archivos).
        - **Sin definir:** si las reglas de exclusión se aplican también a los tumores sin par que se usen en el test.
        - Aclaración de nombres: las "reglas" de la capa 2 (§14.1) **informan**, no excluyen; las reglas de exclusión de este paso son otra cosa y viven en el script del conjunto de análisis.
        - Secciones que siguen desactualizadas y se revisarán en su paso: §2 y §3 (pasos 3 y 4, diseño de dos cohortes), §5, §9 y §10.
      - **[A CONFIRMAR, 2026-11-16, pedido del usuario] Regla de la hebra:** como la del archivo extremo, se da por buena solo después de ver las salidas 3a–3c (los cortes 0,1/0,4/0,6/0,9 son una tolerancia elegida, sin respaldo bibliográfico verificado).
      - **Regla de la hebra (aprobada el 2026-11-14; resuelve el problema abierto 1).** (1) Cada archivo se clasifica por su fracción de hebra: sin hebra (0,4–0,6), con hebra en un sentido (> 0,9), con hebra en el otro (< 0,1), sin clasificar (cualquier otro valor). (2) La categoría más frecuente de la cohorte es su tipo mayoritario. (3) Se excluyen los archivos de cualquier otra categoría. Reemplaza al umbral de extremo solo para la fracción de hebra; las otras cinco métricas de destino siguen con el umbral. Fundamento: los valores esperados (0,5; 0; 1) salen de la definición del protocolo; los cortes son una tolerancia elegida.
      - **Estado del fundamento de cada criterio (registro pedido el 2026-11-14).** Todo criterio lleva su fundamento y si está verificado. Clases: *definición* (se deduce del protocolo o de la construcción), *bibliografía verificada*, *bibliografía por verificar*, *elegido por nosotros* (hay que justificarlo en la memoria).

        | Criterio | Fundamento | Estado |
        |---|---|---|
        | Hebra: valores esperados 0,5 / 0 / 1 | definición del protocolo | firme |
        | Hebra: cortes 0,4–0,6 y 0,1 / 0,9 | elegido por nosotros; herramientas de inferencia de hebra usarían cortes parecidos | **por verificar** (how_are_we_stranded_here, RSeQC) |
        | "Extremo" = distancia a la mediana en unidades de MAD | bibliografía (Iglewicz y Hoaglin, 1993, vía manual del NIST) | verificado de forma indirecta; leer el original |
        | Valor del umbral (2,5; 3,5; 5) | 3,5: Iglewicz y Hoaglin; 2,5: Leys et al. (2013); 5: elegido por nosotros | Leys **por verificar** en el original; valor **sin decidir** (tabla por script) |
        | (Ya no es criterio) FFPE como explicación de los archivos extremos | bibliografía sobre degradación del ARN en FFPE | falta buscar y citar, **para la Discusión** |
        | (Ya no es criterio) Clasificación de variables en método / lote | elegido por nosotros, por el significado de cada campo | solo para interpretar; no decide exclusiones |
        | Clases de métricas (destino / cantidad / composición) | elegido por nosotros, con razonamiento | falta respaldo bibliográfico para "composición puede ser biológica" |
        | Solo pares: evita que la cohorte prediga la clase al juntar cohortes | razonamiento propio | **por verificar** si Leek et al. (2010) u otra fuente lo respalda |
        | Sacar muestras atípicas antes del análisis | práctica habitual (KnowSeq, 2021, en el proyecto) | verificado en el artículo |
        | Grupos de al menos 3 archivos; q < 0,05 | elegido por nosotros (convención) | declarado |
        | (16/11) "Atípico en la expresión" = correlación con el perfil mediano del grupo | bibliografía: GTEx, métodos del portal v6p | verificado en el documento de métodos |
        | (16/11) Umbral de "atípico" con z robusto (MAD), regla de GTEx (1,5 × IQR) al lado | MAD: coherencia con las métricas (elegido por nosotros); IQR: GTEx | declarado |
        | (16/11) Pearson o Spearman para "atípico" | Wright et al. (2014), citado por GTEx | **por verificar** (pendiente de descarga) |
        | (16/11) Peso de cada métrica = Fisher (extremo en la métrica contra atípico en la expresión), por condición | elegido por nosotros (propuesta del usuario) | declarado; sin respaldo bibliográfico buscado |
        | (16/11) Lógica del marcado de genes del panel (P1–P4) | razonamiento propio; precedente: Dvinge et al. (2014), genes de una firma que responden al procesamiento | Dvinge **pendiente de descarga y revisión**; no se encontró aún un precedente observacional y pareado |
        | (18/11) Vara de los extremos por cohorte y condición, solo con los archivos que entran | coherencia con el resto del diseño (atípico, Fisher del peso, preguntas 2, 6 y 7): "extremo" = raro frente a sus pares | elegido por nosotros; declarado |
        | (18/11) Recorte de Seo: T0 por defecto | coherencia con el GDC, que no recorta (el panel se elige con TCGA y CPTAC) | razonamiento propio; Liao y Shi (2020) **por verificar** |
        | (18/11) Umbrales de la regla del recorte: 5 puntos (asignadas; sin mapear por cortas) | ninguno externo | **elegido por nosotros**; declararlo |
        | (18/11) Correlación de control del recorte: Pearson sobre log2(conteo + 1), genes ≥ 10 conteos, corte 0,99 | 0,99: criterio "Robusto" de la memoria; 10 conteos: elegido | elegido por nosotros; declarado |
        | (18/11) Pares crudos = total de R1 del FastQC de las lecturas crudas | definición (cada par tiene una R1); control contra la entrada de STAR en T0 | firme |
        | (17/11) Asimetría de Bowley, corte \|B\| > 0,2 para usar la MAD doble | convención | declarado; revisable |
    - **Paso 3, en diseño: la exploración.**
      - **Para qué (definición aprobada el 2026-11-14; unifica lo dicho en §14, §14.2–14.4, §14.7 y §14.8):** el análisis exploratorio sirve para decidir, con evidencia y por script, **qué datos entran al trabajo y qué hay que vigilar en ellos**.

        | # | Finalidad | Pregunta | Objetivo | Estado |
        |---|---|---|---|---|
        | A | Integridad | ¿Los datos están completos y bien armados? | 1 | hecho (capas 1 y 2 de la v0.1) |
        | B | Archivos anómalos | ¿Qué archivos no deberían entrar? | 1 | reglas aprobadas; falta programar **[2026-11-16: reglas a confirmar después de ver las salidas 3 y 4]** |
        | C | Variables técnicas | ¿Qué variables técnicas hay en cada cohorte y cuáles se asocian con las métricas? | 5 | v0.1 parcial |
        | D | Alineación con la condición | ¿Alguna variable técnica está cargada hacia tumor o normal? | 5 | v0.1 parcial |
        | E | Identidad de las muestras | ¿Hay muestras mal etiquetadas o intercambiadas? | 1 | pendiente (capa 3) |

        Fuera de la definición, como análisis descriptivo posterior: F, ¿los efectos técnicos llegan a la expresión? (PCA, capa 4). **[Corregido el 2026-11-15: la PCA vuelve a la exploración como pregunta 13; ver "Pregunta 13 de la exploración".]**
      - **Tipos de errores que busca la finalidad A, integridad (catálogo armado el 2026-11-15 a pedido del usuario; en §14 estaban repartidos por capa, sin lista única):**

        | Tipo de error | Ejemplo | Capa que lo busca | ¿Apareció? |
        |---|---|---|---|
        | De lectura | una columna numérica leída como texto; fechas o números mal interpretados | 1 (perfil) | no |
        | De codificación | la misma categoría escrita de dos formas | 1 (perfil) | sí: "not reported" y "Unknown" para el dato faltante |
        | Valores imposibles | edad negativa; conteos negativos o con decimales | 1 y 2 | no |
        | Faltantes | celdas vacías, archivos que no bajaron | 1 y 2 | sí: estadio vacío en 9 archivos de TCGA |
        | De identidad | un identificador repetido; un archivo asignado a dos pacientes | 2 (reglas) | no |
        | De coherencia interna | el barcode dice "normal" y el tipo de muestra dice "tumor"; `pareado` mal calculado | 2 (reglas) | no |
        | De coherencia entre tablas | la matriz no coincide con el resumen de STAR; columnas en otro orden que el diseño | 2 (reglas y controles extra) | no |
        | De descarga | archivo dañado (MD5 distinto); archivos sobrantes | 2 (reglas) | MD5 **sin verificar** en la última ejecución |
        | Del procesamiento propio | Galaxy marca "ok" con salidas vacías | script de verificación de Galaxy | sí: tres veces |

        Los errores de identidad de la muestra (finalidad E) y los archivos técnicamente anómalos (finalidad B) no son errores de integridad: se tratan aparte.
      - **[DECIDIDO el 2026-11-16] Definición de "atípico en la expresión" (para la pregunta 4):** esquema de GTEx (métodos del portal, v6p): dentro de cada cohorte y condición, (1) expresión VST (la misma de la PCA) sin genes de baja expresión (filtro equivalente al de GTEx: log > 1 en más del 10 % de las muestras; se declara la diferencia de normalización); (2) perfil mediano del grupo (para cada gen, la mediana entre muestras); (3) d_i = correlación de cada muestra con ese perfil; (4) atípica si el z robusto de d_i (mediana/MAD) queda por debajo del umbral (solo el lado bajo; umbral 2,5/3,5/5 a elegir viendo la salida); al lado se informa si queda fuera de 1,5 × IQR (regla de GTEx) y el valor de d_i. Sin RLE (el corrimiento general probablemente ya lo captan las métricas de STAR). **Pendiente:** Pearson o Spearman, después de leer Wright et al. (2014).
      - **[CAMBIO aprobado el 2026-11-16] Alcance:** la exploración **sí puede usar la expresión global (sin etiqueta para calcularla) para pesar las métricas y decidir exclusiones** (pregunta 4, salidas 4a–4c). Motivo: con muchas métricas, muchos archivos son extremos en alguna; ver si además son atípicos en la expresión dice qué métricas importan. Sin fuga: no selecciona genes ni usa la etiqueta para elegir. Práctica habitual (GTEx; arrayQualityMetrics). El texto anterior se conserva:
      - **Alcance:** la exploración no excluye nada (mide e informa); **no selecciona genes ni usa la expresión para decidir exclusiones**. Sí puede mirar la expresión para comprobar identidad (E) y describir (F). Cuidado pendiente: en la capa 3, los marcadores de pulmón normal se comparan con la etiqueta tumor/normal y son candidatos al panel; esa comprobación no debe influir en la selección.
      - **Preguntas que debe responder (borrador del 2026-11-14, para B, C y D):** (1) qué archivos hay, de qué pacientes y tipo de muestra; (2) valor de cada métrica técnica por archivo; (3) clase de hebra de cada archivo y mayoritaria de la cohorte; (4) archivos extremos por métrica con cada umbral (2,5; 3,5; 5), mostrando los valores; (5) variables registradas en cada cohorte y cuáles forman grupos (tabla de disponibilidad); (6) si los extremos se concentran en algún grupo de alguna variable (todos los campos); (7) si algún grupo entero está corrido en alguna métrica; (8) pacientes con varios archivos de la misma condición y en qué difieren; (9) anotaciones del GDC de pacientes y muestras. **Agregadas y aprobadas el 2026-11-15:** (10) para cada variable técnica, si sus grupos tienen una proporción de tumores y normales distinta de la del resto, y si algún grupo tiene una sola condición [finalidad D]; (11) si el sexo que indica la expresión coincide con el sexo registrado; (12) si el tumor y el normal de cada par muestran el mismo sexo [finalidad E]. Las preguntas de A ya están respondidas en la v0.1. Además, como descripción y sin usar la etiqueta: muestras atípicas en la expresión global (correlación entre muestras); detecta fallas técnicas, no etiquetas cambiadas. Límite de (11) y (12): no detectan un cruce entre el tumor y el normal del mismo paciente.
      - **Tabla única de las 13 preguntas de la exploración (armada el 2026-11-16; reúne el párrafo de arriba y la pregunta 13). La columna "Salida" se llena a medida que se decide.**

        | # | Pregunta | Finalidad | Salida | Estado |
        |---|---|---|---|---|
        | 1 | ¿Qué archivos hay, de qué pacientes y de qué tipo de muestra? | B | **1a (informe):** por cohorte y tipo de muestra (tumor primario, normal sólido, otros), archivos y pacientes; debajo, pacientes con par, solo tumor, solo normal, con más de un archivo de la misma condición. **1b (`.tsv`, una fila por archivo):** archivo, paciente, tipo de muestra, condición, si el paciente tiene par, cuántos archivos tiene de esa condición. Reúne lo que ya calculan `descargar_gdc.R` e `inspeccionar_gdc.R`; "otros" se cuentan y se marcan "no entran"; Seo con las mismas columnas desde `diseno_corridas_Seo.tsv`. | **decidida 2026-11-16** |
        | 2 | ¿Qué valor tiene cada métrica técnica en cada archivo? | B | **2a (informe):** por cohorte, métrica y condición (tumor y normal por separado): mediana, Q1, Q3, mín., máx. **2b (`.tsv`):** archivo + las 11 métricas. **2c:** control de que los 5 % de destino suman 100 (informa los que no). **2d (figura):** cajas por métrica, tumor y normal lado a lado, una figura por cohorte. Seo: tabla de equivalencias STAR ↔ featureCounts escrita antes de calcular. **[Agregado el 2026-11-18, aprobado por el usuario] 2a suma, por cohorte y métrica: A tumor contra normal (probabilidad de que un tumor al azar tenga más valor que un normal al azar; Mann-Whitney, con su p) sobre los archivos que entran, y la mediana de Δ = métrica(tumor) − métrica(normal) dentro de los pares.** Motivo: que el corrimiento de una condición entera quede medido con números (la vara por condición no lo marca). | **decidida 2026-11-16** |
        | 3 | ¿Qué clase de hebra tiene cada archivo y cuál es la mayoritaria de la cohorte? | B | **3a (informe):** por cohorte, archivos por clase (sin hebra, > 0,9, < 0,1, sin clasificar), clase mayoritaria y cuántos saldrían (tumor/normal; pareados/no pareados). **3b (`.tsv`):** fracción de hebra, clase, coincide o no con la mayoritaria; para los que no: paciente, condición, si tiene par. **3c (figura):** histograma de la fracción de hebra por cohorte con líneas en 0,1; 0,4; 0,6; 0,9. Seo: cálculo propio de la fracción (featureCounts con/sin hebra o herramienta de inferencia), a definir con sus salidas. | **decidida 2026-11-16** |
        | 4 | ¿Qué archivos son extremos en cada métrica con cada umbral (2,5; 3,5; 5), mostrando los valores? | B | **4a (`.tsv` + informe):** por archivo marcado, en cuántas y cuáles métricas es extremo, valor, tumor/normal, si tiene par, si es atípico en la expresión. **4b:** por métrica × umbral × condición, Fisher exacto 2×2 (extremo en la métrica contra atípico en la expresión): conteos, razón de odds, p, q (BH) = **peso de la métrica** (propuesta del usuario). **4c:** cuántos archivos saldrían con cada umbral, en total y entre los pareados. "Atípico en la expresión": dentro de cada condición, sin usar la etiqueta para calcularlo; definición **decidida el 2026-11-16 (ver arriba, "Definición de 'atípico en la expresión'")**. | **decidida 2026-11-16** |
        | 5 | ¿Qué variables están registradas en cada cohorte y cuáles forman grupos? (tabla de disponibilidad) | C | **5a (informe):** por cohorte, campos consultados, vacíos, constantes, únicos por archivo, que agrupan, familias; por familia: representante, n.º de grupos, grupo más chico, grupos con ≥ 3 archivos. **5b (`.tsv`):** una fila por campo: cohorte, campo, etapa, estado, familia. **5c:** nivel paciente / muestra calculado por el script (paciente si todos sus archivos comparten el valor). **5d:** tabla de disponibilidad por tipo de variable × cohorte, con tipos asignados en **tres capas**: (1) automático: familias, nivel y etapa por la ruta del modelo de datos del GDC; (2) YAML versionado familia → tipo, con la definición del diccionario como fundamento; (3) controles: familias sin tipo salen como "sin tipo", campo inexistente o tipo doble = error, prueba con datos inventados. El tipo solo sirve para comparar cohortes; las pruebas usan todas las familias. | **decidida 2026-11-16** |
        | 6 | ¿Los extremos se concentran en algún grupo de alguna variable? | C | Camino de outliers (14/11) sobre **todas** las familias. **6a (`.tsv`):** familia × grupo × métrica (las 11) × umbral (2,5; 3,5; 5): tamaño del grupo, extremos dentro y fuera, razón de odds, p, q (BH), tumores y normales del grupo. **Fisher de una cola** (solo "más extremos que el resto"); al lado, el mismo Fisher **dentro de cada condición** (si la concentración desaparece al separar, era la condición). **6b (informe):** grupos con q < 0,05 y ≥ 3 archivos, por razón de odds, con su tabla 2×2. **6c:** nivel (paciente/muestra) y tipo de cada familia (de la pregunta 5). No excluye: explica; la familia señalada entra en la lista de covariables (vía i). | **decidida 2026-11-17** |
        | 7 | ¿Algún grupo entero está corrido en alguna métrica? | C | Camino de grupos (14/11). Kruskal-Wallis entre los grupos de cada familia, por métrica (las 11). **7a (`.tsv`):** familia × métrica: H, p, q (BH), η²_H; tabla por grupo: n, mediana, A contra el resto; grupos ≥ 3 archivos. **7b (informe):** familias con q < 0,05 por η²_H, con la mediana de cada grupo. **7c:** lo mismo dentro de tumores y dentro de normales, al lado. **7d (figura):** cajas de la métrica por grupo para las familias de 7b (máximo 10). Ejemplo: OCT en TCGA, sin extremos (pregunta 6 no lo ve) pero con la mediana de % sin gen corrida. Ya existe en parte en `relacionar_metadatos_qc.R` v0.1 (sin 7c, 7d ni la tabla por grupo). No excluye: la familia señalada entra en la lista de covariables (vía i). | **decidida 2026-11-17** |
        | 8 | ¿Qué pacientes tienen varios archivos de la misma condición, y en qué difieren? | B | Alimenta la decisión d. **8a (informe):** por cohorte y condición, pacientes con más de un archivo y cuántos; separados en misma muestra (réplica de alícuota) y muestras distintas; cuántos tienen par. **8b (`.tsv`):** una fila por archivo de esos pacientes: paciente, condición, muestra, alícuota, placa, clase de hebra, 11 métricas, extremo (pregunta 4), atípico en la expresión. **8c:** por paciente, todos los campos (pregunta 5) cuyo valor difiere entre sus archivos, y resumen de los campos que más difieren. La regla de d será técnica, única, declarada y fijada antes de seleccionar genes; nunca por la expresión. | **decidida 2026-11-17** |
        | 9 | ¿Qué anotaciones del GDC tienen los pacientes y las muestras? | B | Alimenta la decisión e. **9a (informe):** por cohorte, archivos y pacientes con anotaciones, por categoría, clasificación y nivel (paciente, muestra, alícuota); cuántas en tumores, normales y pacientes con par. **9b (`.tsv`):** una fila por anotación con el texto completo de la nota, más las columnas "extremo" (pregunta 4) y "atípico en la expresión". **9c:** Fisher descriptivo (anotados contra extremos o atípicos) solo para categorías con ≥ 3 archivos; poca potencia; **no decide**. Las categorías de anotación también entran como familia en las preguntas 5, 6 y 7. Seo no tiene anotaciones (se declara en 5d). **Decisión e:** por el significado de cada categoría con fundamento externo (p. ej., tratamiento previo a la cirugía altera la biología del tumor), nunca por cómo se ven los datos; mismos principios que la d. | **decidida 2026-11-17** |
        | 10 | Para cada variable técnica, ¿sus grupos tienen otra proporción de tumores y normales? ¿Algún grupo tiene una sola condición? | D | Nota (2026-11-16): la salida tiene que incluir, por variable de nivel muestra, cuántos **pares concordantes y discordantes** hay (es la P1 del marcado de los genes del panel). **Salida (2026-11-17):** **10a (todos los archivos, descriptiva):** por familia y grupo, tabla 2×2 condición × (grupo / resto), Fisher de dos colas, razón de odds, q (BH); grupos de una sola condición marcados (la proporción esperada es la de la cohorte, no 50 %). Sirve para explicar la pregunta 6 y para la Discusión. **10b (pares, principal; solo familias de nivel muestra, porque las de nivel paciente siempre tienen igual cantidad de tumores y normales dentro de los pares):** pares concordantes (tumor y normal en el mismo grupo) y discordantes; por grupo, entre los pares discordantes que lo tocan, en cuántos tiene el tumor y en cuántos el normal; **prueba binomial contra 50 %**, q (BH). **10c (informe):** familias alineadas en los pares (q < 0,05) con su proporción de pares discordantes y su tabla; por cohorte, "variables de nivel muestra alineadas dentro de los pares: N" (si N = 0, ningún gen del panel puede ser clasificador técnico ahí). Responde la P1 del marcado y define los pares concordantes de P3 y P4. | **decidida 2026-11-17** |
        | 11 | ¿El sexo que indica la expresión coincide con el registrado? | E | XIST contra el promedio de genes del cromosoma Y (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY), en VST. **11a (figura por cohorte):** XIST contra promedio Y, color = sexo registrado, forma = tumor/normal. **11b (`.tsv`):** por archivo, XIST, promedio Y, sexo por expresión, sexo registrado, coincide. **11c (informe):** discordancias por cohorte, tumores y normales por separado. Corte elegido **después de ver 11a**, en el hueco entre las nubes; categoría "ambiguo" aparte (no cuenta como discordancia). En tumores, leer con cuidado (pérdida del cromosoma Y, pérdida de XIST). Qué hacer con una discordancia: se decide en el conjunto de análisis. Se incluye por costo bajo y porque protege el supuesto del diseño pareado; recortable si falta tiempo. Respaldo por verificar: Toker, Feng y Pavlidis (2016). | **decidida 2026-11-17** |
        | 12 | ¿El tumor y el normal de cada par muestran el mismo sexo? | E | Reusa la tabla de la 11. **12a (`.tsv`, una fila por par):** sexo registrado; XIST y promedio Y de tumor y normal; sexo por expresión de cada uno; **patrón** con reglas escritas: concordante / compatible con pérdida del Y en el tumor (tumor sin Y y sin XIST en hombre registrado) / sospecha de intercambio (perfil completo del otro sexo, con XIST alto) / ambiguo. **12b (informe):** pares por patrón y cohorte, con la lista de los no concordantes. **12c (figura):** la de 11a con una línea entre tumor y normal de cada par. Lo que distingue pérdida del Y de intercambio es XIST. No detecta el cruce tumor/normal del mismo paciente. Qué hacer con un par sospechoso: se decide en el conjunto de análisis. | **decidida 2026-11-17** |
        | 13 | ¿Qué métricas y qué variables se asocian con los ejes principales de la PCA de la expresión? (medida: decisión 4) | C | Tres PCA por cohorte: **todos los archivos, solo tumores y solo normales** (dentro de cada condición, la biología principal no tapa lo técnico). 10 primeros ejes (como Lauss et al. 2013). **13a (`.tsv`):** eje × variable o métrica: η²_H (grupos) o Spearman (métricas), R² al lado, p, q (BH). **13b (figura tipo prince plot):** variables y métricas × ejes 1–10 con el % de variación de cada eje; color = fuerza de la asociación. **13c (figuras de los ejes, solo la PCA de todos):** eje 1 contra eje 2, coloreada por tumor/normal y por la variable técnica más asociada; describe sin excluir si algún archivo cae en la nube de la otra condición. **13d (solo la PCA de todos):** genes con más peso en cada eje asociado a una variable técnica (q < 0,05), para el marcado (evidencia complementaria). Lectura: el eje acompaña a la variable, no prueba causa; si R² y η²_H/Spearman difieren mucho, pocos archivos arrastran la asociación. | **decidida 2026-11-17** |

      - **Decidido el 2026-11-15:**
        - **Covariables por dos vías en paralelo** **[luego tres vías: se suma (iii), ver la misma línea]** (no en embudo), sobre todas las familias evaluables: (i) asociación con las métricas técnicas; (ii) asociación con los ejes de la PCA de la expresión; más (iii) alineación con tumor/normal. Cada variable de la lista lleva la marca de qué vía la señaló. Motivo: en embudo se perderían las variables que afectan la expresión sin cambiar las métricas. "Covariable" = variable a vigilar (alineación con la condición; asociación con los genes del panel); no entra en ningún modelo ni se corrige.
        - **Pregunta 13 de la exploración (la PCA vuelve a la exploración):** ¿qué métricas técnicas y qué variables se asocian con los ejes principales de la expresión? PCA **por cohorte, con todos los genes** (filtrados por baja expresión; opcionalmente los más variables), normalización VST sin usar la condición; las variables no entran en el cálculo, solo en la asociación de cada eje con cada variable (medida: ver decisión 4 de abajo, η²_H para variables con grupos y Spearman para métricas continuas, con el R² al lado; corregido el 2026-11-16, antes decía solo R²). Sin etiqueta tumor/normal en el cálculo: sin fuga. Se distingue de la revisión de los **genes del panel** (objetivo 5, paso 10), que es posterior y gen por gen. Corrige la decisión del 14/11 de dejar la PCA como "descriptiva posterior", que no tenía un motivo sólido.
      - **Decisiones pendientes (anotadas el 2026-11-15; el usuario pidió no olvidarlas):**
        1. **[DECIDIDO el 2026-11-15, propuesta del usuario]** Para las métricas, la revisión principal de los genes del panel se hace con **diferencias pareadas**: por par, d = gen(tumor) − gen(normal) contra Δ = métrica(tumor) − métrica(normal), entre los pares (Spearman). Reemplaza a la correlación dentro de cada condición. Motivos: responde si la métrica **contamina la diferencia tumor/normal**, que es lo que usa el clasificador; cancela lo propio de cada paciente; misma lógica que la clínica (§13.4) y que los pares concordantes y discordantes de placa. Interpretación: para las métricas de composición (% mitocondrial, % ribosomal, % del gen más expresado), una asociación indica "técnico o biológico, no distinguible", porque Δ puede tener parte biológica.
        2. **[DECIDIDO el 2026-11-15]** La tabla de calibración del umbral muestra, para cada umbral (2,5; 3,5; 5), métrica y cohorte, cuántos extremos son **tumores y cuántos normales**. Motivo: la mediana y la MAD se calculan con las dos condiciones juntas; si una métrica difiere naturalmente entre tumor y normal, un umbral podría excluir por tejido y no por calidad. **[2026-11-18: la vara pasa a ser por cohorte y condición, así que este riesgo ya no aplica; la tabla sigue mostrando tumores y normales por separado.]** No hay fuga: la etiqueta solo se cuenta, antes de elegir genes. Se declara que la elección del umbral considera este equilibrio.
        3. **[DECIDIDO el 2026-11-15]** Las seis métricas de destino también entran en la lista de cosas a vigilar (además de excluir los archivos extremos). Con esto, **las 11 métricas técnicas** se vigilan (cantidad y composición, decidido el 14/11). Motivo: excluir saca los valores muy extremos; la variación que queda en los archivos que entraron también puede mover genes, y se detecta con las diferencias pareadas (decisión 1). Son dos usos de la misma métrica que no se pisan. La fracción de hebra casi no varía después de excluir por clase (MAD 0,0012 en TCGA): vigilarla no cuesta nada, aunque es esperable que no encuentre nada.
        4. **[DECIDIDO el 2026-11-15] Medida para la vía 2 (ítems contra los ejes de la PCA):** **η²_H** (Kruskal-Wallis) como medida principal para las variables con grupos y **Spearman** para las métricas continuas; el **R²** se informa al lado. Reemplaza al R² solo de §14 (6/11). Motivos: coherencia con el resto del análisis (todo sobre rangos); no lo arrastran unos pocos archivos extremos; responde si la variable mueve la expresión de la cohorte. El R² al lado permite comparar con la bibliografía (verificar que sea lo habitual) y, cuando difiere mucho de η²_H, indica que la asociación la ponen pocos archivos. Ejemplo inventado: eje contra % sin gen, R² 0,99 y Spearman 0,55, porque toda la asociación la ponían 2 muestras FFPE.
        5. **[DECIDIDO el 2026-11-16, propuesta del usuario] Concordancia del par (revisión de los genes del panel):** Kruskal-Wallis sobre los **rangos de las diferencias pareadas d** entre grupos de pares (concordantes y discordantes, o por combinación de placas del par), con η²_H; con dos grupos, informar también **A** (probabilidad de que un par de un grupo tenga d mayor que uno del otro). Peso de lo técnico: **diferencia de medianas** de d entre grupos, comparada con la mediana de d de todos los pares. Grupos de al menos 3 pares.
      - **[DECIDIDO el 2026-11-16] Lógica del marcado de los genes del panel como posibles clasificadores técnicos (rediseño).** Lo que se quiere saber de cada gen del panel: ¿parte de su capacidad de separar tumor de normal podría venir de algo técnico? Cuatro preguntas, por gen × variable × cohorte:
        - **P1. Alineación** (sale de la exploración, vía iii; sin mirar genes): ¿hay una variable técnica en la que tumores y normales caen en grupos distintos dentro de los pares (pares discordantes)? Si no hay ninguna en una cohorte, ningún gen puede ser clasificador técnico ahí y se informa así. Las variables de nivel paciente (p. ej., centro de origen) no pueden estar alineadas dentro de los pares: solo cuentan las de nivel muestra (placa, hebra, alícuota).
        - **P2. ¿La variable mueve el gen?** Kruskal-Wallis del gen entre los grupos de la variable, **dentro de cada condición** (solo normales; aparte, solo tumores). Propuesta del usuario.
        - **P3. ¿Lo mueve en la dirección que agranda la diferencia tumor−normal?** Kruskal-Wallis sobre los rangos de d, pares concordantes contra discordantes (decisión 5). Si la variable achica la diferencia, el gen no es un clasificador "de mentira".
        - **P4. ¿Cuánto?** Diferencia de medianas de d (discordantes − concordantes) sobre la mediana de d; y si el gen sigue separando tumor de normal con **solo los pares concordantes**.
        - **Marcado:** sí en P1, P2 y P3 → "posible clasificador técnico", con el peso de P4. Si la variable mueve el gen pero no infla la diferencia → se informa como variación técnica, sin marcar.
        - **Papel de las vías (i) y (ii) de la exploración:** encuentran y explican las variables técnicas; el peso (loading) del gen en un eje técnico de la PCA va como evidencia complementaria. No deciden el marcado.
        - **Orden:** la lógica se fija ahora; los detalles (familias, agrupación de pares, mínimo por grupo, umbrales, corrección BH) se fijan **después de la exploración y antes de seleccionar el panel**, sin mirar genes del panel. Después solo se aplica.
        - **Alcance:** versión proporcionada (un script, una tabla por gen × variable × cohorte, pruebas con datos inventados). Límites a declarar: datos observacionales (solo "posible"), poca potencia (pocos pares discordantes), Seo con pocas variables técnicas; no afirmar novedad sin terminar la búsqueda bibliográfica.
        - Reemplaza el esquema anterior de etapas 4 y 5 en lo que se contradiga; sus pendientes (a)–(d) de abajo quedan como detalles a fijar después de la exploración.
      - **Pendientes de la etapa 4 (revisión de los genes del panel), anotados el 2026-11-16:** (a) ¿se hace solo con las cohortes de selección (TCGA y CPTAC en la rotación principal), y Seo solo se describe después de la prueba?; (b) ¿el peso de lo técnico se informa como proporción de d?; (c) ¿para las variables con grupos, la revisión principal es la concordancia del par y la de dentro de cada condición queda como complemento?; (d) para las métricas (d contra Δ), ¿cómo se mide el peso técnico sobre rangos? (propuesta: pendiente robusta de Theil-Sen × Δ mediano de los pares).
        - **[Nota del 2026-11-16, revisión general]** (c) queda respondida por la lógica del marcado: hacen falta **las dos** revisiones (P2, dentro de cada condición; P3, concordancia del par), no una principal y otra complementaria. **Pendiente nuevo:** las **métricas** (decisión 1, d contra Δ) no entran en P1–P4, que están pensadas para variables con grupos; falta decidir cómo entran las métricas en el marcado.
      - **[DECIDIDO el 2026-11-17] Asimetría de las métricas y MAD doble.** El z robusto (mediana/MAD) no supone normalidad para calcularse, pero el factor 1,4826 y la lectura de los umbrales vienen de la normal, y la MAD es simétrica: en métricas asimétricas marca de más del lado de la cola larga. Se agrega a la salida **2a** una medida de **asimetría** por métrica, cohorte y condición, y la salida de la **pregunta 4** muestra para las métricas muy asimétricas los extremos **también con MAD doble** (una MAD por debajo y otra por encima de la mediana). El umbral y la versión se eligen viendo las dos. `funciones_comunes.R` suma `z_robusto_doble()`.
      - **[DECIDIDO el 2026-11-18] Criterio para elegir el recorte de Seo** (reemplaza el "criterio de decisión: en debate", opciones A/B/C del 21/10, que usaban métricas de HISAT2 y featureCounts). Fijado **antes** de ver la tabla de la comparación. (1) **Por defecto, T0** (sin recorte): coherencia con el GDC, que no recorta, porque el panel se elige con TCGA y CPTAC y se prueba en Seo. (2) T0 se reemplaza solo si tiene un **problema de calidad claro** en alguna de las 6 muestras (3 pares), comparado con T1: % de asignadas por STAR GeneCounts sobre pares crudos al menos **5 puntos** más bajo, o % de sin mapear por lecturas muy cortas al menos **5 puntos** más alto (señal de adaptadores que el soft-clipping no resuelve). En ese caso se elige el recorte **menos agresivo** que lo resuelva (T1 antes que T4). (3) **Control:** correlación de los conteos por gen entre T0 y la configuración elegida; si es ≥ 0,99 en todas las muestras, se informa que el recorte no cambia los conteos (criterio "Robusto" de la memoria). Los umbrales de 5 puntos son **elegidos por nosotros**, sin respaldo bibliográfico (declararlo); Liao y Shi (2020), por verificar, apoyaría que el recorte no hace falta para contar por gen. Con 17 combinaciones (plan B), la regla se aplica a las otras 5 muestras y se declara la faltante (T0 de ERR164568). La tabla comparativa debe salir de un script con informe.
        - **[DECIDIDO el 2026-11-18] Scripts de la comparación de recortes** (comparación punto por punto con lo registrado: 16 ítems, mostrada al usuario). (a) Correlación del paso 3: **Pearson sobre log2(conteo + 1)**, genes con al menos 10 conteos en alguna de las dos configuraciones (10 = elegido por nosotros). (b) featureCounts de T0 ERR164568 en usegalaxy.eu, cuando termine el STAR, con permiso y los parámetros de .org, para completar la comparación STAR contra featureCounts. (c) Dos scripts: `verificar_galaxy_recortes.py` ampliado para la combinación de .eu (compara sus parámetros con `galaxy/parametros_referencia_STAR_T0_ERR164568_org.json`; hasta ahora esa comparación se hizo con un comando, fuera de los scripts) y `comparar_recortes.py` nuevo (métricas por muestra y configuración, regla del recorte y descriptivos: pérdida por etapa con denominador en los crudos, diferencia tumor−normal en la pérdida, adaptadores de la etapa 1, fracción y clase de hebra, correlación del log2FC tumor/normal por paciente, STAR contra featureCounts y **tabla de los genes que más cambian** entre T0 y la configuración elegida). Los descriptivos no entran en la regla. No aplican con STAR: concordancia y *Singleton* (métricas de HISAT2); se declara. **[Confirmado por el usuario el 2026-11-18, al escribir los scripts]** (1) "el recorte menos agresivo que lo resuelva" = queda T1, salvo que T1 tenga a su vez un problema claro frente a T4 (mismos dos criterios); entonces T4; (2) pares crudos = total de R1 del FastQC de las lecturas crudas de la etapa 1 (existe aunque falte T0), con el control de que coincida con la entrada de STAR en T0; (3) clave de API de usegalaxy.eu en la variable `GALAXY_API_KEY_EU` del entorno `tfm_luad` (guardada por el usuario).
      - **[DECIDIDO el 2026-11-18] Tumores LC_S1–LC_S5 de Seo (ERR062334–ERR062338, sin FASTQ en ENA).** (1) Se confirma la secuencia registrada el 20/10 (`identificacion_corridas_Seo.md` §4): primero fasterq-dump con las corridas originales (descarga de NCBI); si falla, las resubidas de 2013 ERR318891–ERR318895, comprobando por script que el número de bases coincide una por una; si tampoco, se excluyen por falta de datos y Seo queda con 72 pares (se declara). Se ejecuta al empezar la producción, con una prueba previa sobre una sola corrida (con permiso). (2) El **lote** (2011: archivos originales S52–S56; 2012: el resto) se registra como **variable técnica derivada de Seo**, documentada, a partir del nombre del archivo original; entra en las preguntas 5–10 y en el marcado. Motivo: si entran, son 5 pares con el tumor y el normal en lotes distintos (variable de nivel muestra). Son además las únicas 5 muestras de Seo aceptadas solo con la etiqueta de GEO. Las variables técnicas no excluyen (14/11).
      - **[DECIDIDO el 2026-11-17] Conteo de Seo.** Principal: **STAR GeneCounts** (columna sin hebra), igual que el GDC, porque el panel se elige con conteos de STAR (confirma lo anotado el 2026-11-05). **featureCounts sobre el mismo BAM**: análisis de sensibilidad; el panel se prueba en Seo con los dos conteos y, si el rendimiento casi no cambia, es robusto al método de conteo (criterio "Robusto" de la memoria). El workflow no cambia: en la producción de Seo se guardan las dos salidas.
      - **[DECIDIDO el 2026-11-17] Regla para datos que aparecen en varios lugares de los metadatos.** El script descubre los lugares por patrón (nunca escritos a mano), unifica por el identificador de la fuente (p. ej., `annotation_id`), informa de dónde salió cada dato y avisa los conflictos (mismo identificador, contenido distinto); sin identificador, unifica por contenido y lo marca. Caso que la originó: las anotaciones del GDC están en `annotations.`, `cases.0.annotations.`, `bam.annotations.` y `bam.cases.0.annotations.` (TCGA; visto con un comando fuera de los scripts el 2026-11-17), y `explorar_inventario.R` solo leía el primero.
      - **[DECIDIDO el 2026-11-17] Principio: variables técnicas distintas en cada cohorte.** Todo el análisis de variables técnicas (preguntas 5, 6, 7, 10, 13 y el marcado P1–P4) se hace **dentro de cada cohorte**, con las variables que esa cohorte tiene registradas; no hace falta que sean las mismas (el objetivo 5 dice "variables técnicas **disponibles**"). La comparación entre cohortes se hace por el rendimiento del panel, no por el tamaño de un efecto técnico; no se corrigen lotes con las cohortes juntas. **Base común a las tres cohortes:** las 11 métricas técnicas (Seo con la tabla de equivalencias) y los controles por expresión (atípico, PCA, sexo). **Límites a declarar:** (1) sensibilidad desigual: en una cohorte con pocas variables (probablemente Seo), "no se encontró efecto de lote" no significa que no lo haya (tabla de disponibilidad, Discusión); (2) las tandas no son equivalentes (placa de TCGA = procesamiento de alícuotas; celda de flujo y fecha de secuenciación de CPTAC = secuenciación): se nombran por su **etapa**, no con un nombre común forzado; (3) esfuerzo parejo: solo campos del GDC más **variables derivadas documentadas** (placa, vial y porción del código de barras de TCGA; campos de ENA en Seo), extraídas por script y declaradas como derivadas. Origen: comprobación (comando a mano) de que la placa de TCGA solo está en el código de barras y que CPTAC registra en cambio celda de flujo (53 grupos) y fecha de secuenciación (44 grupos).
      - **[DECIDIDO el 2026-11-17] Agregado al plan del script 4 (`explorar_variables.R`):** extraer del código de barras de TCGA la **placa**, el **vial** y la **porción** como variables derivadas **[18/11: y en Seo, el lote 2011/2012 desde el nombre del archivo original]** (declaradas como tales en la tabla de disponibilidad), para que entren en las preguntas 5, 6, 7, 10 y 13 y en el marcado. Sin esto, la variable técnica más conocida de TCGA (Lauss et al. 2013) no se vería, porque no es un campo del GDC.
      - **[DECIDIDO el 2026-11-17] CPTAC y variables numéricas.** (1) CPTAC no necesita variables derivadas: sus tandas ya son campos del GDC (celda de flujo, 53 valores; fecha de secuenciación, 44; código de multiplexado, 111; rango de tamaño, 61; adaptador, 24; modelo de secuenciador, 2) y el script 4 los toma solo. (2) El script 4 trata los campos **numéricos como continuos** (lo decide con la columna "numérico" de la tabla de campos), no como grupos: si no, cada valor sería un grupo de 1–2 archivos y se descartaría por el mínimo de 3. Adaptación por pregunta (a detallar al escribir el script 4, comparando con lo registrado): pregunta 7 y 13, Spearman (con las métricas y con los ejes); pregunta 6, A entre archivos extremos y no extremos; pregunta 10, diferencia de la variable entre tumor y normal dentro de los pares. (3) **Variable de interés:** CPTAC registra el **tiempo de isquemia** (extirpación → congelamiento, 41 valores en 438 archivos; pinzamiento → congelamiento, 46 en 272), el efecto técnico estudiado por Dvinge et al. (2014) y Caboux et al. (2013); TCGA no lo tiene. Entra en las preguntas 6, 7, 10 y 13 y, si está alineado con la condición, en el marcado; para la Discusión. Valores vistos con un comando a mano el 2026-11-17; en el análisis los produce la pregunta 5.
      - **[DECIDIDO el 2026-11-17] Plan de scripts de la v0.2 (exploración).** Seis piezas en R, cada una con su prueba de datos inventados; ninguna excluye archivos (las reglas de exclusión y las decisiones d y e van al script del conjunto de análisis, posterior). Se conservan `descargar_gdc.R`, `explorar_metadatos_gdc.R` (bajan datos) y la capa 2 de `control_calidad_gdc.R` (finalidad A, integridad). `inspeccionar_gdc.R`, la capa 1b de `control_calidad_gdc.R` y `relacionar_metadatos_qc.R` quedan reemplazados (se conservan en la etiqueta v0.1). Seo: mismos scripts, con un convertidor previo de las salidas de Galaxy a las mismas tablas de entrada (tabla de equivalencias STAR ↔ featureCounts), a escribir con la producción de Seo.

        | Orden | Script | Salidas (de la tabla de las 13 preguntas) |
        |---|---|---|
        | 0 | `funciones_comunes.R` | z robusto (MAD 1,4826), η²_H, A, Fisher, binomial, Spearman, BH, grupos ≥ 3, lectura y validación de entradas: cada cálculo se hace de una sola manera |
        | 1 | `explorar_inventario.R` | 1a, 1b, 8a, 8c, 9a, 9b (sin columnas cruzadas). **Corrección del 2026-11-17 (al comparar con lo registrado):** el informe de la pregunta 1 incluye el bloque de pacientes con par, solo tumor, solo normal y con más de un archivo de la misma condición; **Seo entra en la pregunta 1** desde `diseno_corridas_Seo.tsv` (no necesita los conteos de Galaxy); el informe de la pregunta 8 incluye cuántos archivos tiene cada paciente y cuántos de esos pacientes tienen par; el nivel de cada anotación sale de `entity_type` y un valor desconocido se informa con su nombre original; el informe dice que Seo no tiene anotaciones. |
        | 2 | `explorar_metricas.R` | 2a–2d, 3a–3c, extremos con cada umbral (base de 4a). **[2026-11-18] z robusto, MAD doble y Bowley por cohorte y condición, solo con los archivos que entran.** **[2026-11-18] 2a suma A tumor contra normal y mediana de Δ en los pares.** |
        | 3 | `explorar_expresion.R` **[18/11: solo archivos que entran]** | VST sin la condición, "atípico en la expresión" (GTEx), 11a–11c, 12a–12c, tres PCA (todos, tumores, normales): puntajes, % de variación, pesos |
        | 4 | `explorar_variables.R` **[18/11: solo archivos que entran]** | 5a–5d (con `reglas/tipos_variables.yaml`), 6a–6c, 7a–7d, 10a–10c, 13a–13d |
        | 5 | `explorar_informe.R` **[18/11: solo archivos que entran]** | 4a, 4b, 4c, 8b, columnas cruzadas de 9b, 9c, **lista de covariables por vía** (i: 6 y 7; ii: 13; iii: 10), informe único. **Agregado del 2026-11-18 (8b):** la tabla de archivos repetidos incluye además los **valores** de los campos que, según `repetidos_campos_resumen.tsv` del script 1, difieren en **todos** los pacientes repetidos de la cohorte (sin contar identificadores). El script los elige solo, sin nombres escritos a mano. Motivo: comprobar por script la hipótesis (sin comprobar) de que cada paciente repetido de TCGA tiene un archivo FFPE (`is_ffpe` está entre esos campos). |

        Verificación del 2026-11-17: las **42 salidas** decididas tienen script asignado; el orden respeta las dependencias (corregidos tres errores de la primera propuesta: 8b y 9b/9c necesitaban extremos y atípicos; 13a/13b necesitaban las familias; 13c/13d necesitaban 13a). Relación con los objetivos: la exploración sirve al objetivo 1 (procesamiento documentado) y al 5 (P1, lista de covariables, pesos de los genes), e indirectamente a 2–4 (qué datos entran); no tiene relación con el 6.
      - **[DECIDIDO el 2026-11-17] Decisión d (qué archivo entra si un paciente tiene varios de la misma condición): principios.** (1) **Técnica:** solo métricas técnicas y campos del GDC; nunca la expresión (elegir el archivo que "parece más tumor" sería fuga). (2) **Única y en orden:** una lista de criterios aplicada igual a todos los pacientes; nada caso por caso. (3) **Siempre resuelve:** el último criterio desempata siempre. (4) **Declarada y congelada** antes de seleccionar genes; el script del conjunto de análisis informa qué archivo quedó y por qué.
        - **Criterios candidatos (orden tentativo; se confirman al ver la salida de la pregunta 8):** (i) preferir el archivo que no es extremo en una métrica de destino; (ii) **propuesta del usuario:** preferir el archivo que no está en un grupo señalado por las preguntas 6 o 7 (ejemplo inventado: tumor en placa A26W y otro en A32O, con A32O corrida en % sin gen → queda el de A26W); (iii) el de más lecturas; (iv) el primero por identificador (desempate fijo). Depende de los resultados de 6 y 7 (y del umbral): puede no decidir ningún caso real.
      - **Marcadores de pulmón sano: fuera de la exploración (decidido el 2026-11-15).** La comprobación "un normal debe tener altos SFTPC y AGER" se descarta como paso previo: usa la expresión y la etiqueta tumor/normal con genes candidatos al panel, y sacar las muestras discordantes eliminaría los casos difíciles (fuga; clases artificialmente separadas). Pasa a ser un **análisis de errores posterior a la prueba** (paso 8): ¿cómo son las muestras que el panel clasifica mal? Fuente aprobada: marcadores de la **bibliografía**, declarados de antemano con su referencia (referencia independiente de nuestros datos; SFTPC y AGER están sin cita: buscar y verificar). **Decidido el 2026-11-15: solo la bibliografía.** Se descartó agregar la lista de genes en los que esas muestras son atípicas respecto de su clase: como explicación es circular (son en gran parte los genes que separan las clases) y suma trabajo sin explicar nada nuevo. (Nota: el 15/11 se había registrado por error como aprobado antes de que el usuario lo decidiera.) Hecho después de congelar el conjunto de análisis y el panel, el análisis no produce fuga. No se cambia ninguna etiqueta ni se saca ninguna muestra: un posible error de etiqueta se comenta en la Discusión como explicación posible.
  - La detección de covariables técnicas va en los **objetivos específicos**, redactada por su finalidad (objetivo 5: "examinar si los genes seleccionados se asocian con las variables técnicas disponibles de las muestras"). El análisis exploratorio exhaustivo es el **medio** y se describe en la Metodología. No se habla de "eliminación de ruido": se excluyen archivos con criterios declarados y se comprueba la confusión; no se corrigen los datos.
- **Producto secundario:** una medida de la **reproducibilidad del método** de selección: qué tan parecidos son los paneles que produce en cohortes y submuestras distintas, con su incertidumbre (valor ± desvío o intervalo de confianza).

## 2. Cohortes y roles: validación cruzada entre estudios (REEMPLAZADA por la sección 8 el 2026-10-28; se conserva como antecedente)

Cada cohorte se usa entera para descubrir un panel y la otra entera para probarlo.

| Dirección | Descubrimiento | Test |
|---|---|---|
| A | Seo (77 pares, procesados con nuestro workflow) | TCGA-LUAD |
| B | TCGA-LUAD (pares tumor–normal, conteos del GDC) | Seo |

- Ventajas frente a partir TCGA: no se dividen los pocos normales de TCGA (~58), el diseño es simétrico y la reproducibilidad se mide entre paneles descubiertos en cohortes completas e independientes.
- **Muestras de TCGA para el descubrimiento:** preferentemente solo los pares tumor–normal, para que las dos direcciones tengan el mismo diseño (a confirmar).
- **Panel final:** se define **antes** de ver los resultados del test cuál de los dos es el panel principal (propuesta: el de Seo, cohorte de descubrimiento según el título). Se reportan ambos; su comparación es el resultado de reproducibilidad.
- Si se quisiera un panel consenso (genes de ambos), haría falta una tercera cohorte independiente para testearlo (por ejemplo, la cohorte de punta a punta opcional).

## 3. Procedimiento dentro de cada cohorte de descubrimiento

### Procedimiento de selección de genes (S)
Es la **definición** del procedimiento (la "receta"), no un paso que se ejecute por separado. Se aplica en los pasos 1 a 3: dentro de cada grupo de la validación cruzada (paso 1), con la cohorte completa (paso 2) y en la otra cohorte (paso 3).

- Métodos candidatos (a definir): random forest (importancia), regresión logística con LASSO y/o ridge, PCA (loadings; no supervisado), expresión diferencial.
- Cada método produce un **ranking de genes**. Se toma la **intersección** (o el consenso de al menos *m* de los *M* métodos) de los primeros *K* genes de cada método.
- **Regla para *K* (acordada el 2026-10-28):** *K* = cantidad de genes **confirmados por Boruta** en ese mismo conjunto de datos (cada grupo de la validación cruzada o cohorte completa), con un piso de 20 y un techo de 200. Se fija la **regla**, no el valor: *K* se adapta a los datos, pero no se ajusta por rendimiento. Todos los métodos aportan sus primeros *K* (un *K* común iguala la contribución de cada método; ridge y PCA no tienen un corte natural).
  - No se usa el tamaño de elastic net: no hace pruebas de hipótesis (no da "genes significativos"); la cantidad de coeficientes distintos de cero depende de la penalización elegida (λ, α), tan arbitraria como un *K* fijo.
- **Regla para *m* (acordada el 2026-10-28):** *m* = el menor número de métodos coincidentes tal que la cantidad de genes esperada por azar sea < 1. Con *G* genes candidatos tras el filtro de expresión diferencial, cada método elige un gen al azar con probabilidad *p* = *K*/*G*; la cantidad de genes elegidos por al menos *m* de *M* métodos por azar es *G* · P(Binomial(*M*, *p*) ≥ *m*).
  - Ejemplo: *G* = 2000, *M* = 4, *K* = 100 (*p* = 0,05): al menos 2 métodos → ~28 genes por azar; al menos 3 → ~1 gen. Se elige *m* = 3.
  - Es una referencia mínima: los métodos no eligen al azar (están correlacionados entre sí).
- Orden dentro de la intersección: por ejemplo, ranking promedio entre métodos.
- Si la intersección tiene pocos genes: completar con genes fuera de ella por ranking o por correlación (a analizar).

### Paso 1. Elección del tamaño del panel (validación cruzada de k grupos)
- La cohorte se parte en k grupos **por paciente** (tumor y normal del mismo paciente siempre juntos), estratificados.
- Para cada grupo k:
  - Con los otros k−1 grupos: se aplica **el procedimiento S completo** (métodos → rankings → intersección) y se entrena el clasificador con los primeros *n* genes, para cada tamaño candidato *n*.
  - En el grupo k: se miden las métricas de cada tamaño.
- Se promedian las métricas entre grupos y se elige el tamaño que maximiza la función de métricas (incluye el tamaño del panel como penalización).
- **La selección de genes se repite dentro de cada grupo.** Seleccionar una vez con toda la cohorte y luego validar produce métricas infladas (sesgo de selección; Ambroise y McLachlan, 2002, *PNAS*).
- Estas son **métricas para elegir**: no se reportan como rendimiento del panel (son optimistas por elegir el máximo entre opciones).

### Paso 2. Panel final de la cohorte
- Con el tamaño elegido, se aplica el procedimiento S **una vez con la cohorte completa** y se toman los primeros *n* genes de esa intersección.
- Hay, entonces, una intersección por grupo en el paso 1 (solo para elegir *n*) y una intersección final en este paso (la que da el panel).
- Se entrena el clasificador con la cohorte completa.

### Paso 3. Repetir en la otra cohorte
- Pasos 1 y 2 en TCGA → panel de TCGA.

### Paso 4. Test cruzado
- Panel y clasificador de Seo aplicados **una sola vez** a TCGA; panel y clasificador de TCGA aplicados **una sola vez** a Seo.
- Estas son las **métricas de test**: las que se reportan como rendimiento.

**Por qué no hace falta validación cruzada anidada:** sirve para estimar honestamente el rendimiento cuando no hay una cohorte independiente. Aquí esa función la cumple el test cruzado.

## 4. Métricas

- **De clasificación:** AUC-ROC, sensibilidad, especificidad, accuracy balanceada (TCGA está desbalanceado), **puntaje de Brier** (error cuadrático entre probabilidad predicha y clase real; reemplaza al MSE, que es para variables continuas).
- **Del panel:** cantidad de genes, estabilidad.
- **Clasificador de referencia:** para comparar paneles, conviene medirlos con un mismo clasificador simple (por ejemplo, regresión logística), además de otros, para que la comparación refleje los genes y no el modelo.
- **Regla para combinar métricas entre clasificadores y métricas:** a definir en conjunto (opciones: promedio, peor caso, ranking promedio; frente de Pareto rendimiento vs. tamaño). Pregunta previa: qué error pesa más en el uso diagnóstico (falsos negativos o falsos positivos).
- **Techo esperado:** tumor vs. normal suele dar AUC ~0,98–0,99 en muchos paneles; los desempates se hacen por tamaño, estabilidad y rendimiento en la otra cohorte.

## 5. Reproducibilidad e incertidumbre

| Fuente de variabilidad | Pregunta | Cómo se cuantifica |
|---|---|---|
| Dentro de una cohorte | ¿El método elige los mismos genes si cambian un poco las muestras? | Listas de genes de cada grupo de la validación cruzada (repetida o con *bootstrap* de pacientes): frecuencia de selección de cada gen; Jaccard entre repeticiones (media ± desvío) |
| Entre cohortes | ¿El método elige genes parecidos en Seo y en TCGA? | Jaccard entre panel de Seo y panel de TCGA; intervalo de confianza por *bootstrap* de pacientes en ambas cohortes; comparación con el Jaccard esperado entre listas al azar |
| Rendimiento en test | ¿Cuánto rinde el panel en la otra cohorte? | Métricas de test con IC 95% por *bootstrap* de las muestras de test; caída respecto de la validación cruzada interna |

**Índice de Jaccard:** genes en común / genes en total. Ejemplo: Seo {A, B, C, D}, TCGA {A, B, E, F} → 2/6 = 0,33.

## 6. Consideraciones de procesamiento

- TCGA se usa a partir de los conteos del GDC (los FASTQ son de acceso controlado). Su pipeline (STAR, GRCh38.d1.vd1) difiere del nuestro; la anotación es la misma (GENCODE v36).
- Para que el clasificador sea poco sensible a diferencias de escala entre cohortes: normalizar cada cohorte por separado y/o usar variables relativas dentro de cada muestra.
- Alinear Seo con STAR reduciría la diferencia de procesamiento entre cohortes (decisión pendiente, antes de la comparación de recortes).

## 7. Opcional

- **Cohorte de punta a punta:** una tercera cohorte con FASTQ de acceso abierto, procesada con el workflow final congelado. Valida el pipeline de detección completo y permitiría testear un panel consenso. Se hace si hay tiempo.

## 8. Diseño aprobado (2026-10-28): dejar una cohorte afuera, rotando

Reemplaza a la sección 2. Tres cohortes: Seo, TCGA-LUAD y **CPTAC-3 LUAD** (215 pares, conteos abiertos del GDC con el mismo pipeline que TCGA; ver bitácora).

**Esquema de una rotación** (ejemplo: test = CPTAC; entrenamiento = Seo y TCGA):
0. Normalización y VST dentro de cada cohorte; identificación de los pares.
A. En cada cohorte de entrenamiento por separado:
   - A1. Validación cruzada por paciente para elegir *n*: S en cada grupo (expresión diferencial **pareada**, `~ paciente + condición`), clasificador interno con los primeros *n* genes, curva de AUC según *n*. Jaccard entre grupos (estabilidad dentro de la cohorte). No hace falta centrar (una sola cohorte).
   - A2. S sobre la cohorte completa → P_Seo y P_TCGA.
B. Entre cohortes: Jaccard(P_Seo, P_TCGA) (reproducibilidad); intersección completada por rango promedio → panel de la rotación.
C. Clasificador final:
   - C1. **Centrado por cohorte** de cada gen del panel con el promedio de las **muestras pareadas** (50 % tumor, 50 % normal).
   - C2. Entrenamiento con Seo y TCGA centrados juntos; hiperparámetros por validación cruzada por paciente.
D. Test (una sola vez): CPTAC centrado con el promedio de sus muestras pareadas (no requiere las etiquetas) → AUC (principal, resiste corrimientos), sensibilidad, especificidad y Brier.
Se rota la cohorte de test (3 rotaciones).

**Por qué pares y no ComBat ni muestreo balanceado al azar:** la diferencia tumor − normal cancela el efecto de cohorte sin estimarlo y controla los factores del paciente; el muestreo balanceado solo convierte la cohorte en ruido; ComBat puede exagerar diferencias cuando el lote está asociado a la condición y produce fuga si se aplica al test.

**Muestras sin par** (tumores de TCGA): fuera de la selección y del entrenamiento (reintroducirían el atajo "TCGA = tumor"); opcionales en el test.

**Confirmado el 2026-11-13 (revisión del diseño, paso 2):** solo pares para seleccionar y entrenar; tumores sin par opcionales en el test. Es una **decisión propia**: en la bibliografía del proyecto (GA-FDT 2026, FWSE 2023, KnowSeq 2021 en pulmón) se usan todas las muestras de una sola cohorte. Fundamento:
1. **Entrenamos con cohortes juntas.** Con todas las muestras, la proporción tumor/normal difiere entre cohortes (TCGA 496/54; CPTAC 228/215), así que la cohorte predice la clase y el modelo puede aprender "cohorte" en lugar de "tumor". Con pares, cada cohorte aporta 50 % y 50 %.
2. **Control de las variables del paciente** (efecto principal de sexo, edad, tabaquismo, ancestría): quedan igualadas entre clases por construcción. Es la lógica del diseño pareado clásico (cada paciente es su propio control).
3. **El centrado por cohorte (C1) necesita una composición conocida**; con pares es 50/50.
4. **Clases equilibradas** sin remuestreo; con 510 vs. 59 la exactitud engaña.
Costos declarados: se pierden ~440 tumores sin par de TCGA (menos variedad tumoral en el entrenamiento); el pareo no controla interacciones (§13) ni variables de la muestra (§14.8); evaluar con pares se parece menos al uso clínico (por eso los tumores sin par van al test).

**Reproducibilidad:** hay 3 paneles, uno por cohorte (P_Seo, P_TCGA, P_CPTAC); cada rotación usa la intersección de dos. El Jaccard entre los 3 paneles es la medida independiente (no comparten muestras).

**Pendientes de este diseño:** regla para completar la intersección (completar hasta *n* o aceptar un panel más chico); regla si *n* sale distinto en cada cohorte; método de muestra única para uso clínico (análisis secundario).

## 9. Pendiente de definir

1. Métodos de selección (procedimiento S) y cómo completar una intersección chica. (*K* y *m*: definidos en la sección 3.)
2. Función/regla para combinar métricas y tamaño del panel.
3. Valor de k y tamaños de panel candidatos.
4. Muestras de TCGA para el descubrimiento (solo pares o todos los tumores).
5. Cuál es el panel principal (definirlo antes del test).
6. Clasificadores a usar para medir los paneles.
7. **Panel final del trabajo:** con este diseño, las rotaciones estiman el rendimiento del **procedimiento**; definir cómo se arma el panel que se entrega (por ejemplo, genes presentes en al menos 2 de los 3 paneles por cohorte) y declararlo antes de ver los tests.
8. Filtro de expresión diferencial (umbrales de padj y |log2FC|), filtro de baja expresión y genes comunes entre cohortes (mismos identificadores de GENCODE v36).
9. Regla para elegir *n* (por ejemplo, regla de un error estándar) y rango de *n* candidatos.
10. Muestras de CPTAC: revisar duplicados (231 muestras de tumor en 230 casos) y confirmar los pares exactos de TCGA.

## 10. Aclaraciones y propuestas sobre los pendientes (2026-10-28)

Estado: **P** = propuesta (falta decidir), **A** = aclaración.

1. **Métodos de S (P).** Para que el consenso tenga sentido, los métodos deben ser **de familias distintas** (si dos se parecen, cuentan doble):
   - Boruta: no lineal; ya está basado en random forest. **No agregar la importancia de random forest por separado**, porque duplicaría el mismo criterio.
   - Elastic net: lineal, disperso. **Ridge es muy parecido** (lineal penalizado); usar uno de los dos.
   - Ranking de la expresión diferencial pareada (estadístico de Wald): filtro univariado.
   - Análisis de redes de coexpresión (por ejemplo, WGCNA: genes centrales de los módulos asociados a tumor/normal): aporta un criterio biológico distinto. Las redes de interacción proteína–proteína (STRING) favorecen genes muy estudiados; mejor para interpretar que para seleccionar.
   - PCA: elige genes por varianza, no por discriminación; es el más débil como selector.
   - Propuesta: M = 4 (Boruta, elastic net, Wald, WGCNA).
2. **Filtro de expresión diferencial vs estadístico de Wald (A).** No son alternativas. En DESeq2 el estadístico de Wald (log2FC / error estándar) da el valor p, que se corrige como padj; el log2FC es el tamaño del efecto. El filtro usa ambos: significativo **y** con un cambio grande. Propuesta (P): prueba con umbral en DESeq2 (`lfcThreshold = 1`, que contrasta directamente |log2FC| ≤ 1) y padj < 0,01. Con ~60–200 pares casi todo sale significativo, por eso hace falta el umbral de efecto. El estadístico de Wald sirve después para **ordenar** genes (método 3 de S).
3. **Filtros previos (A).**
   - Baja expresión: se eliminan los genes con muy pocos conteos (por ejemplo, < 10 en la mayoría de las muestras); son ruido.
   - Genes comunes: cada matriz tiene una fila por gen identificada por su ID de Ensembl (p. ej., ENSG00000141510.17). Hay que usar exactamente la misma lista de genes en las tres cohortes; si no, un gen del panel podría faltar en la cohorte de test. Con GENCODE v36 en todas debería coincidir; se verifica.
4. **Elección de n (A).** Sí, se elige con la curva de AUC según n. La regla decide **qué punto** de la curva: como el AUC se aplana cerca de 0,99, muchos n empatan. Regla de un error estándar: el n más chico cuyo AUC esté a menos de un error estándar del máximo. Ejemplo: n = 5 → 0,975; n = 10 → 0,985; n = 20 → 0,988 ± 0,010 (máximo). Límite 0,978 → se elige n = 10. Propuesta (P): k = 5, validación cruzada repetida 10 veces, n candidatos entre 3 y 50.
5. **n y la intersección entre cohortes (A + P).** Sí: n es la cantidad de genes que aporta cada cohorte (los primeros n de su ranking de S) a la intersección. Propuesta: cada cohorte usa su propio n; si la intersección tiene menos genes que el **menor** de los dos n, se completa por rango promedio hasta ese valor (el menor n es el que ambas cohortes consideran suficiente).
6. **Clasificadores (P).** Regresión logística como referencia (es la que se usa para elegir n) y random forest como alternativa.
7. **Panel final (A + P).** "3 paneles por cohorte" significa **3 paneles, uno por cohorte**: P_Seo, P_TCGA y P_CPTAC. Propuesta: el panel entregado son los genes presentes en al menos 2 de esos 3. Ejemplo: P_Seo {A, B, C}, P_TCGA {A, C, D}, P_CPTAC {A, D, E} → panel {A, C, D}. No tiene un test independiente propio: su rendimiento se estima con las 3 rotaciones (que evalúan el procedimiento).
8. **Combinación de métricas (A + P).** Originalmente era para armar una jerarquía entre alternativas (selectores × clasificadores × tamaños). Con el diseño actual se simplifica: los selectores se combinan por consenso (no compiten), n se elige con la curva de AUC y la regla de un error estándar, y los clasificadores se reportan todos. Propuesta: AUC como métrica principal; Brier como secundaria; desempates por tamaño y estabilidad. Sobre los errores: en diagnóstico de cáncer suele pesar más el falso negativo; propuesta: fijar un umbral con sensibilidad ≥ 0,95 y reportar la especificidad correspondiente.
9. **Muestras (pendiente):** revisar duplicados de CPTAC y pares exactos de TCGA.
10. **Muestra única (A).** Los genes del panel sirven igual para una muestra única: el clasificador se entrena con muestras individuales. Lo único que no se traslada es el **centrado por cohorte**, porque necesita un grupo de muestras. Los métodos de muestra única no cambian el panel; cambian **cómo se calculan las variables**: dentro de la propia muestra (cociente contra genes de referencia o comparaciones "gen A > gen B"). Análisis secundario opcional.

## 11. Dudas pendientes del usuario (para retomar; 2026-10-28)

Temas explicados pero no del todo comprendidos. Retomarlos con ejemplos antes de decidir.

1. **Muestra única: ¿test final o exploratorio?** Respuesta dada: si se define antes de ver los tests, es parte del test final (en cada rotación se evalúan las dos versiones una sola vez; la principal es la de centrado por cohorte y la secundaria, la de muestra única). Si se decide después, es exploratoria.
2. **Variables relativas a genes de referencia y varianza de los corrimientos.** Restar genes de referencia cancela la parte del corrimiento común a todos los genes; queda la diferencia entre el corrimiento propio del gen y el de las referencias (C +0,3 y referencias +0,3 → 0; C +0,5 y referencias +0,3 → +0,2). Funciona bien cuando los corrimientos de los distintos genes se parecen (baja varianza entre genes).
3. **¿Por qué los genes del panel no cambian con la versión de muestra única?** La selección (S) es la misma; cambia solo cómo se calculan las variables para el clasificador. Matiz: con pares de genes, el panel se mantiene si los pares se arman entre genes del panel; si se buscan pares en toda la matriz, podrían sumarse genes.
4. **¿De dónde salen los genes de referencia?** De la matriz completa, no del panel: genes estables entre muestras y cohortes y sin cambio tumor vs. normal, elegidos solo con los datos de entrenamiento. ACTB o GAPDH no suelen ser estables en cáncer.


## 12. Análisis complementario: partición de la varianza por gen (aprobado como descriptivo, 2026-10-28)

- Con las tres cohortes juntas, separar la varianza de cada gen en componentes: **condición** (tumor/normal), **cohorte**, **paciente** y **residuo** (modelo mixto; paquete de R variancePartition, a verificar).
- La varianza total sola no sirve: mezcla biología, efecto técnico/poblacional y diferencias entre pacientes.
- **Usos:**
  1. **Elegir los genes de referencia** para la versión de muestra única: baja varianza total y sin componente de condición (calculado solo con las cohortes de entrenamiento de cada rotación).
  2. **Explicar la estabilidad:** correlación de Spearman entre la fracción de varianza debida a la cohorte y la frecuencia de selección de cada gen. Hipótesis: los genes con mucha varianza por cohorte son los menos estables entre cohortes. Resultado para la Discusión.
- **No se usa como criterio de selección del panel.**

## 13. Variables clínicas: análisis exploratorio y robustez del panel (2026-11-06)

Estado: **D** = decidido por el usuario, **P** = propuesta (falta decidir), **A** = aclaración.

### 13.1 Idea central (A)
- **Efecto principal** de una variable clínica (p. ej., el gen difiere entre varones y mujeres): en el diseño pareado cada paciente aporta un tumor y un normal con el mismo sexo, edad y tabaquismo, así que la variable está balanceada entre las clases. Un gen con solo efecto principal no distingue tumor de normal y no es un problema para el panel. Ejemplo: RPS4Y1, varones N = 10, T = 10; mujeres N = 2, T = 2.
- **Interacción** (modificación del efecto): la diferencia tumor − normal del gen cambia según la variable. Ejemplo: varones N = 5, T = 8; mujeres N = 5, T = 5 → marcador solo en varones; un panel que lo incluya rinde peor en una cohorte con más mujeres. **Esto es lo que se busca.**
- Caso biológico real: pérdida del cromosoma Y en tumores de varones (frecuente en cáncer de pulmón, asociada al tabaquismo): los genes del Y cambian tumor vs. normal solo en varones.

### 13.2 Variables (D)
- **Todas las comunes a las tres cohortes:** sexo, edad, tabaquismo y estadio.
- Armonización (P): edad al diagnóstico (continua); tabaquismo **nunca vs. alguna vez** (común a las tres; paquetes-año como análisis secundario donde exista); estadio **I vs. II–IV** (pocos casos III–IV en Seo; versiones distintas del AJCC entre cohortes). Casos completos por variable; informar cuántos faltan.

### 13.3 Exploratorio (P)
1. **Partición de la varianza ampliada** (sección 12) con sexo, edad, tabaquismo y estadio además de condición, cohorte y paciente.
2. **PCA dentro de cada condición** coloreado por cada variable clínica y correlación de las componentes con ellas (misma maquinaria que las covariables técnicas). Revisar también la asociación de la clínica con la serie C/S y con las métricas técnicas (confusión).
3. **Efecto principal por gen** (descriptivo), dentro de cada condición (en `~ paciente + condición` el sexo queda absorbido por el paciente):
   - Probabilidad de concordancia: P(gen en un varón al azar > gen en una mujer al azar) = AUC / Mann-Whitney (0,5 = sin diferencia).
   - Probabilidad del signo: DESeq2 con `lfcShrink(type = "apeglm", svalue = TRUE)`; 1 − s-valor ≈ probabilidad de que el gen esté de verdad más expresado en un grupo.
4. **Heatmap con clustering jerárquico y barras de metadatos clínicos** (propuesta del usuario, 2026-11-06; P): matriz VST (genes centrados por fila) con las muestras agrupadas por expresión y, al costado, una barra por variable (condición, cohorte/serie, sexo, edad, tabaquismo, estadio). Muestra si los grupos que forma la expresión coinciden con alguna variable clínica. Paquetes: ComplexHeatmap o pheatmap.
   - Qué genes: (a) los más variables, sin usar etiquetas (exploratorio); (b) los del panel (¿sus genes se agrupan por sexo o tabaquismo además de por condición?).
   - Con todas las muestras el agrupamiento lo domina tumor vs. normal; para ver la clínica, hacerlo **dentro de cada condición** o con las **diferencias pareadas** d.
   - Es visual: complementarlo con una medida (p. ej., prueba exacta de Fisher o índice de Rand ajustado entre los grupos del dendrograma y cada variable).
   - Decisiones a declarar: distancia (euclídea sobre z-scores o 1 − correlación), método de enlace (p. ej., Ward) y número de grupos al cortar el árbol.

### 13.4 Interacción por gen (P)
- Diferencia pareada por paciente y gen: d = VST(tumor) − VST(normal).
- `limma`: `d ~ cohorte + sexo + edad + tabaquismo + estadio` (modelo **multivariable**: sexo y tabaquismo están correlacionados, sobre todo en Seo, y hay que separarlos). FDR por variable.
- Probabilidad de concordancia también sobre d (P(d varón > d mujer)).

### 13.5 Robustez del panel según la clínica (P)
- **Paneles por subgrupo:** S aplicado solo a mujeres y solo a varones (submuestreados al mismo tamaño); Jaccard entre ambos paneles comparado con el Jaccard entre mitades al azar del mismo tamaño (referencia nula). Igual para tabaquismo y estadio.
- **Rendimiento por subgrupo** en el test: AUC, sensibilidad y especificidad estratificadas por cada variable, con IC por *bootstrap* (TRIPOD+AI).
- La rotación de cohortes mide la parte poblacional (Seo: coreanos, muchos nunca fumadores; TCGA: mayormente fumadores).

### 13.6 Qué hacer con los genes con interacción
- **Decidido (D):** no descartarlos de entrada; **comparar el panel con y sin ellos** (análisis de sensibilidad).
- Propuestas para que la comparación sea válida (P; **pendientes de decisión**, revisadas por el usuario el 2026-11-06):
  1. **Criterio de marcado:** interacción con FDR < 0,05 **y** grande: diferencia de d entre grupos ≥ 1 en log2 (el cambio tumor/normal difiere al menos el doble; edad: por cada 10 años).
  2. **Sin fuga:** el marcado usa las etiquetas tumor/normal, así que se hace **dentro de S**, solo con los datos de entrenamiento (en cada grupo de la validación cruzada y, en cada rotación, solo con las dos cohortes de entrenamiento).
  3. **Mismo tamaño:** en la versión "sin", cada gen marcado se reemplaza por el siguiente del ranking de consenso, para que las dos versiones tengan el mismo *n* (si no, se confunde el efecto de los genes con el del tamaño).
  4. **Declarado antes del test:** versión principal = panel sin filtrar; versión secundaria = sin genes marcados. Ambas se evalúan una sola vez en cada test.
  5. **Cromosomas sexuales:** no se excluyen de entrada; los genes del Y y XIST que entren al panel se informan como categoría aparte.
- **Potencia (A):** subgrupos chicos (p. ej., estadio IV = 4 en Seo); un "no significativo" no prueba ausencia de interacción.

## 14. Control de calidad de los datos en 4 capas (aprobado por el usuario, 2026-11-06)

Objetivo: buscar errores por código sin depender de conocerlos de antemano. Ninguna capa garantiza encontrar "todos" los errores; juntas son sistemáticas y cada hallazgo nuevo se convierte en una regla escrita.

1. **Perfil sin hipótesis.** Para cada columna de cada tabla (diseño, clínica, resumen de STAR, anotación de genes): tipo, NA y vacíos, valores únicos, más y menos frecuentes, mínimo, máximo y distribución. Es código genérico, sin conocimiento de LUAD. Sirve para descubrir problemas no previstos (tipos mal leídos, categorías escritas de dos formas, valores imposibles).
2. **Invariantes (reglas que deben cumplirse por construcción)**, escritas en un archivo de reglas aparte (paquete `validate` de R), versionado en el repositorio. Por tipo:
   - estructura: columnas y tipos;
   - claves: `file_id` único; `paciente` = primeros 12 caracteres de la alícuota;
   - coherencia interna: código del barcode ↔ `sample_type` ↔ `condicion`; `pareado` y `duplicado` recalculados;
   - coherencia entre fuentes: mismos archivos en diseño, resumen y matriz; sumas = STAR; MD5;
   - rangos: conteos enteros ≥0, edad, fracción de hebra;
   - completitud: archivos del GDC presentes, sin sobrantes.
   El informe dice, por regla, cuántos registros la cumplen y cuántos no.
3. **Coherencia biológica.**
   - Sexo por expresión (XIST, genes del Y: RPS4Y1, DDX3Y…) vs. sexo clínico.
   - El mismo sexo por expresión en el tumor y el normal de cada par.
   - Marcadores de pulmón normal (SFTPC, AGER) vs. la condición.
   - Correlación entre muestras: casi idénticas = archivo duplicado; ninguna parecida = falla técnica.
4. **Multivariado.**
   - **La PCA se calcula solo con la expresión:** conteos filtrados por baja expresión, VST `blind = TRUE`, por cohorte; opcionalmente los ~1000–2000 genes más variables.
   - **Los metadatos (condición, placa, hebra, sexo, lecturas, estadio…) no entran en el cálculo.** Se usan para colorear los gráficos y para medir la asociación de cada eje (PC1–PC10) con cada variable: R² de la regresión del PC sobre la variable, en una tabla/heatmap de ejes × variables. Motivos: son de otro tipo y escala (codificarlos sería arbitrario), y si entraran en el cálculo la asociación sería circular.
   - Se calcula por cohorte y luego con las cohortes juntas, donde se espera que el PC1 sea la cohorte, lo que justifica el diseño LOCO con centrado por cohorte.

Ciclo reproducible: explorar (capas 1 y 4) → convertir lo visto en regla (capa 2) → volver a correr. Cada capa se prueba con datos inventados: control positivo (problemas conocidos) y control negativo (datos limpios).

### 14.1 Origen de las reglas y procedimiento para reglas nuevas (aprobado, 2026-11-06)

Cada regla de `scripts/reglas/*.yaml` declara en `meta` su **fuente** y su **referencia**. Si a una regla le falta la fuente, el script se detiene.

| fuente | Significado | referencia |
|---|---|---|
| `construccion` | Comprueba algo que calculamos nosotros (p. ej., `pareado` en `descargar_gdc.R`) | Script y función |
| `GDC` | Está escrito en la documentación del GDC (barcode, códigos de muestra, MD5) | Página citada |
| `GENCODE` | Está escrito en la anotación GENCODE v36 | Documento |
| `definicion` | Es cierto por definición (un conteo es entero y ≥0; un paciente tiene un solo sexo) | — |
| `umbral_elegido` | Valor elegido por nosotros | **Justificación obligatoria** |

Umbrales elegidos actuales:
- **Edad entre 18 y 90.** El tope 90 tiene fuente: el GDC muestra a los mayores de 89 años como 90, por HIPAA. El mínimo 18 es elegido.
- **Paquetes-año ≤ 300:** elegido.
- **Códigos de muestra de TCGA esperados (01, 02, 11):** los observados en la descarga.

**Procedimiento para una regla nueva:**
1. **Proponer:** qué debe ser cierto, por qué y de qué fuente sale. Orígenes posibles: una señal de las capas 1 o 4, un error encontrado, documentación nueva o una cohorte nueva.
2. **Aprobar:** el usuario decide si de verdad es un invariante y, si es un umbral, su justificación.
3. **Escribir** el bloque en el `.yaml`: `name`, `expr`, `description`, `meta` (fuente, referencia).
4. **Probar:** agregar a la prueba un caso que la viole (debe fallar) y comprobar que los datos limpios la cumplen.
5. **Correr** la prueba y después los datos reales.
6. **Registrar** en la bitácora la fecha, la regla, el motivo y lo que encontró.

**Una regla informa, no excluye.** La exclusión de muestras se decide por criterios declarados antes de mirar el desempeño del clasificador.

### 14.2 Capa 1b: métricas técnicas por grupo (2026-11-07, pedido del usuario)

Objetivo: que los grupos de archivos con un perfil técnico distinto (por ejemplo, una placa re-secuenciada con otro protocolo, o una cohorte) aparezcan **por código**, sin decirle al script qué grupos buscar.

- **Métricas por archivo.** Cada lectura cae en una sola de cinco categorías de STAR: asignada, sin mapear, multimapeo, sin gen (`N_noFeature`) o ambigua. Se calcula el % de cada una sobre el total. Además: lecturas totales, fracción de hebra 2 y genes detectados.
- **Variables de grupo:**
  - cohorte;
  - placa (6.º bloque del barcode de TCGA, según el GDC "TCGA Barcode");
  - clase de hebra: sin hebra si la fracción de hebra 2 está entre 0,4 y 0,6; con hebra si es > 0,9 o < 0,1; intermedia en otro caso;
  - condición.
- **Salidas:**
  1. Cuantiles de cada métrica por grupo.
  2. Asociación de cada variable con cada métrica: Kruskal-Wallis y épsilon² = (H − k + 1)/(n − k), de 0 (no separa) a 1 (separa todo).
  3. **Concentración de extremos:** dentro de cada cohorte, extremo = |z robusto| > 5. Para cada grupo, una prueba de Fisher unilateral contrasta si tiene más extremos de lo esperado, con corrección de Benjamini-Hochberg. Se **señala** el grupo si q < 0,05 y tiene al menos 3 extremos.
  4. Archivos extremos en 2 o más métricas.
- **Umbrales elegidos** (justificación):
  - |z| > 5: igual que la capa 1; conservador, para que solo aparezcan desvíos grandes.
  - q < 0,05: convención.
  - ≥ 3 extremos: un grupo de uno o dos archivos no permite hablar de "grupo".
  - Cortes de hebra: una librería sin hebra da ~0,5 por construcción; los cortes 0,4–0,6 y 0,1/0,9 dejan margen.
- **Prueba:** escenario F, con una placa inventada de otro protocolo que el script debe encontrar sola, y escenario G, sin placa rara, donde no debe señalar nada.
- Lo que la capa 1b señala no es un error. Es una diferencia técnica que se documenta y que puede motivar una decisión de preprocesamiento declarada de antemano (por ejemplo, la regla de duplicados).

### 14.3 Dónde buscar fuentes de variación: la vida de la muestra (2026-11-07)

Para la capa 1b, la placa se miró porque ya se sabía de A277/A278, y eso es un sesgo. Para no depender de lo que ya sabemos, se recorren **todas** las etapas por las que pasa una muestra. Cada etapa puede introducir variación técnica.

1. Origen (hospital, *tissue source site*).
2. Muestra: tipo, preservación, isquemia.
3. Porción.
4. Extracción: analito, calidad del ARN.
5. Librería y secuenciación: selección poli-A o depleción de ribosomal, hebra, centro, fecha, equipo, largo de lectura.
6. Procesamiento: workflow y referencia.

**Referencias:**
- Las guías dicen qué reportar: TRIPOD+AI (modelo de predicción), BRISQ (variables preanalíticas de biomuestras) y MINSEQE (información mínima de secuenciación).
- La literatura de efectos de lote (Leek et al., 2010) y el *TCGA Batch Effects Viewer* identifican placa, centro, fecha y sitio de origen como fuentes conocidas de lote.

**Por código** (`scripts/explorar_metadatos_gdc.R`):
- El script pide al GDC la lista **completa** de campos (`/files/_mapping`) y los consulta todos, para los archivos de conteos y para los BAM de origen, que es donde están los *read groups* con los datos de la librería. No se eligen campos a mano.
- Cada campo se clasifica por etapa (según su nombre) y por estado:
  - vacío;
  - constante;
  - único por fila;
  - **agrupa**: entre 2 y n−1 valores.
- Los campos que **agrupan** son los candidatos a variables de grupo de las capas 1b y 4. Los vacíos y constantes se documentan para describir las cohortes, como pide BRISQ.

### 14.4 Segundo informe: qué campos explican diferencias técnicas (2026-11-07, propuesta del usuario)

El informe completo de `explorar_metadatos_gdc.R` queda **sin filtrar**. En lugar de limpiarlo con reglas por nombre, que pueden descartar algo útil o dejar pasar campos, un segundo script (`scripts/relacionar_metadatos_qc.R`) busca lo que interesa **con un criterio**: *un campo interesa si separa a los archivos en grupos que difieren en las métricas técnicas de la capa 1b*.

**Procedimiento:**
1. Se toman todos los campos; "sin dato" cuenta como un grupo más.
2. Los grupos con menos de 3 archivos se juntan en "(otros)".
3. Los campos que parten a los archivos igual forman una **familia** y se evalúan una vez.
4. Para cada familia y cada métrica se calculan Kruskal-Wallis, épsilon² y q de BH.
5. Se ordenan las familias por su mayor épsilon².

**Límite:** no encuentra campos relevantes por razones biológicas; eso lo cubren otras capas.

**Prueba:** datos inventados donde un campo (FFPE) explica el % sin gen, otros dos campos tienen la misma partición (deben quedar en la misma familia), otro campo es al azar (épsilon² bajo) y hay campos constantes o únicos por archivo (no evaluables).

### 14.5 Métricas técnicas y medidas de efecto (2026-11-10, aprobado por el usuario)

- **Criterio de las métricas técnicas de la capa 1b:**
  - todas las medidas por archivo derivables del resumen de STAR: las 5 categorías de lecturas (asignadas, sin gen, sin mapear, multimapeo, ambiguas), que son exhaustivas, más la fracción de hebra y el total;
  - estas medidas de la matriz: genes detectados, **% mitocondrial** (genes `MT-`), **% ribosomal** (gene_type rRNA, rRNA_pseudogene, Mt_rRNA) y **% del gen más expresado**.
  - Los resultados de FastQC del GDC no se duplican como métricas: ya entran como campos de metadatos en `relacionar_metadatos_qc.R`.
- **Medidas de efecto en `relacionar_metadatos_qc.R`:**
  - **A** = P(grupo > resto) = U/(n₁n₂) de Mann-Whitney, para el grupo más alejado de 0,5. Detecta grupos distintos del resto aunque sean chicos.
  - **η²_H** = (H − K + 1)/(N − K) de Kruskal-Wallis. Mide cuánto estructura el campo a toda la cohorte; subestima grupos chicos.
  - El informe ordena por |A − 0,5| y, a igualdad, por η²_H. Muestra las familias con q_A < 0,05.
  - Fundamentos en `conceptos_explicados.md` §14.
- **Corrección de nombre:** la medida rotulada antes "épsilon²" es η²_H. Se renombró a `eta2_H` en los dos scripts.

### 14.6 Confusión entre efecto técnico y condición (2026-11-10, aprobado)

`relacionar_metadatos_qc.R` mide, para el grupo extremo de cada familia y métrica, si el grupo técnico está repartido entre tumores y normales como el resto de la cohorte:
- tabla de 2×2: en el grupo / en el resto × tumor / normal, sin los "otro";
- Fisher bilateral y q de BH;
- "confundido" = q < 0,05.

Un efecto técnico **confundido** puede hacer que el clasificador aprenda el artefacto en lugar de la biología. Por ejemplo, los 22 archivos de A277/A278 son todos tumores. Esos archivos se excluyen o se tratan con un criterio declarado antes de entrenar. (**Corregido el 2026-11-14:** la exclusión no depende de la condición; se decide por método y métricas, según las reglas del paso 2, §1. La confusión es un resultado descriptivo.) El informe los lista al final de cada cohorte.

### 14.7 Marco lógico de la detección de efectos técnicos (2026-11-10, aprobado)

Un **efecto técnico** es la asociación entre un **síntoma** (algo medido en cada archivo que muestra que "algo pasó") y una **causa candidata** (algo que describe cómo se obtuvo o procesó la muestra).

```
 SÍNTOMAS                              CAUSAS CANDIDATAS
 11 métricas técnicas por archivo       a) campos del GDC (1139 → familias)
                                        b) TODOS los bloques del código de la alícuota
                                           (hospital, tipo, vial, porción, analito, placa, centro)
                                        c) propiedades del protocolo inferidas de los datos (hebra)
                 └──────── ¿están asociadas? ────────┘
   Fisher sobre extremos → ¿el grupo concentra archivos muy raros?
   A (Mann-Whitney)      → ¿el grupo está corrido respecto del resto? (aunque sea chico)
   η²_H (Kruskal-Wallis) → ¿el campo ordena toda la cohorte?
   Fisher de confusión   → ¿el grupo técnico está cargado hacia tumor o normal?
```

Fuera del esquema de grupos quedan dos cosas:
- **archivos sueltos raros** (grupos de 1, como A96R);
- **la comparación entre cohortes.**

**Regla para las causas inferidas de los datos:** una causa candidata solo se infiere de los datos cuando describe una propiedad del protocolo que falta en los metadatos (p. ej., `library_strand` está vacío en 551 de 552 archivos de TCGA), y **nunca se prueba contra la métrica de la que se calculó**. La hebra contra la fracción de hebra es circular.

**Límites declarados:**
- Las familias son campos **redundantes** (la misma partición), no combinaciones. No se prueban **combinaciones** de variables (p. ej., FFPE × placa); un efecto que aparezca solo en una combinación no se detectaría.
- La condición tumor/normal es **biológica**: sus diferencias en las métricas (p. ej., genes detectados) no son artefactos.

**Arquitectura (versión 0.2, en preparación):**

| Script | Rol |
|---|---|
| `control_calidad_gdc.R` | Capas 1 y 2 (forma y reglas). Capa 1b **solo** para archivos sueltos raros y la comparación entre cohortes (sin variables de grupo elegidas a mano) |
| `relacionar_metadatos_qc.R` | **Toda** la búsqueda de causas técnicas: campos del GDC + bloques del código de la alícuota + hebra inferida; Fisher sobre extremos, A, η²_H y confusión |
| PCA (capa 4, pendiente) | Mismas causas candidatas contra la **expresión**: qué efectos técnicos llegan a los genes |

Motivo del cambio: en la versión 0.1 la capa 1b usaba 4 variables de grupo elegidas a mano (cohorte, placa, hebra, condición). La placa se eligió porque ya se conocía A277/A278, y la prueba de la hebra contra la fracción de hebra era circular.

**Lista de control de hallazgos.** Ningún hallazgo entra a la memoria del TFM si no aparece **directamente** en la salida de un script probado (script, archivo y sección). Estado al 2026-11-10:

| Hallazgo | Estado | Dónde, o qué falta |
|---|---|---|
| Datos completos y coherentes (35 reglas) | ✅ | `control_calidad.txt`, capa 2 |
| A277, A278, A24H concentran extremos | ✅ | `control_calidad.txt`, capa 1b (v0.1) |
| A96R archivo raro en 6 métricas | ✅ | `control_calidad.txt`, capa 1b |
| Metástasis de CPTAC distintas | ✅ | `control_calidad.txt`, capa 1b |
| CPTAC = depleción de ribosomal y con hebra | ⚠️ | Enterrado en `metadatos_gdc.txt`; debe salir en el segundo informe |
| A277 = FFPE | ❌ | Debe salir en el segundo informe |
| A278 sin campo propio en el GDC | ❌ | Cálculo aparte; con v0.2 sale por el bloque "placa" |
| A96R = depleción de ribosomal, 75 pb, 2024 | ❌ | Cálculo aparte |
| Dos campos `is_ffpe` (muestra FALSE, porción TRUE en A277) | ❌ | Cálculo aparte; candidato a regla de capa 2 |
| OCT con más % sin gen que Unknown | ❌ | Cálculo aparte; debe salir en el segundo informe |
| A277/A278 son todos tumores (confusión) | ❌ → ✅ | Bloque de confusión agregado el 2026-11-10; falta correr |
| Tablas de 2×2 de cada señal | ❌ | Agregar al informe en v0.2 |
| BAM vacío en Galaxy (estado ok) | ✅ pendiente | `verificar_galaxy_recortes.py`, cuando terminen los STAR |
| Pares de TCGA con tumor y normal en placas distintas (15/53); placa 1758 con 11 normales y 0 tumores en el conjunto pareado | ❌ | Cálculo aparte del 2026-11-12; debe salir del informe del conjunto de análisis (§14.8) |
| 5 pacientes pareados con 3 tumores (estándar + A277 + A278) | ❌ | Cálculo aparte del 2026-11-12; debe salir del informe del conjunto de análisis (§14.8) |

### 14.8 Reenfoque del control de calidad hacia el objetivo (2026-11-12, aprobado por el usuario)

**Motivo.** El producto es un panel tumor vs. normal entrenado **solo con pares** (§8). En la v0.1, el control de calidad analizaba los 552 archivos de TCGA, pero 436 son tumores sin par que no entran a la selección ni al entrenamiento. Al cruzar los hallazgos con el conjunto pareado (53 pacientes, 116 archivos: 63 tumores y 53 normales) aparece lo que de verdad importa:
- 5 pacientes pareados tienen 3 archivos de tumor (uno estándar, uno de A277 = FFPE y con hebra, uno de A278 = con hebra): hay que elegir uno.
- En 15 de los 53 pares, el tumor y el normal están en **placas distintas**, y la placa 1758 tiene 11 normales y ningún tumor. El pareo cancela al paciente, pero no a un lote alineado con la condición.
(Números calculados fuera de los scripts; deben salir de la v0.2.)

**Cadena lógica.** La exploración no es un fin; produce la **lista de covariables técnicas** de cada cohorte, que se usa en tres momentos:

```
Exploración (capa 1b + relacionar_metadatos_qc.R)
   → LISTA de covariables técnicas por cohorte
     (hebra, conservación, placa, centro, flow cell, métricas técnicas…)
        ├─ Uso 1, ANTES del panel: elegir archivos (criterios de descarte)
        ├─ Uso 2, ANTES del panel: confusión con la condición EN EL CONJUNTO DE ANÁLISIS
        │                          (concordancia de lote dentro de cada par; lotes de una sola condición)
        └─ Uso 3, DESPUÉS de elegir genes: ¿la expresión de cada gen del panel
                                           se asocia con alguna covariable técnica?
```

**Uso 1. Conjunto de análisis y criterios de descarte.**
- Pares 1:1: un tumor y un normal por paciente.
- Los criterios **salen de la exploración** y es legítimo, con tres condiciones:
  1. son **técnicos**, nunca de rendimiento (no miran la separación tumor/normal ni los genes): no hay fuga hacia el clasificador;
  2. se **declaran y congelan antes** de seleccionar el panel;
  3. se formulan como **principios generales**, aplicables a las tres cohortes, no como "sacar A277".
- Principios (**reemplazado el 2026-11-14 por las reglas del paso 2, §1**: lo que sigue queda como ejemplo de lo hallado en TCGA, no como criterios fijados de antemano; el umbral 5 no está fijado):

| Principio | Detectado por | Justificación independiente |
|---|---|---|
| Protocolo de biblioteca distinto del mayoritario de la cohorte (hebra) | frac_hebra2 | el conteo con/sin hebra cambia la asignación de lecturas a genes |
| Conservación distinta de la mayoritaria (FFPE vs. congelado) | preservation_method | literatura: el FFPE degrada y modifica el ARN |
| Métrica técnica extrema dentro de la cohorte (\|z robusto\| > 5) | capa 1b | umbral elegido, declarado como tal (§14.2) |

- Si un paciente tiene varios archivos de la misma condición, se elige el que cumple los principios; si varios los cumplen, una regla fija declarada (a definir).
- El script informa qué archivos se descartaron y por qué.

**Uso 2. Confusión en el conjunto de análisis.** Por script, para cada cohorte:
- concordancia de lote **dentro de cada par** (misma placa, mismo centro, mismo flow cell);
- lotes que quedan con **una sola condición**;
- son resultados descriptivos, **no** criterios de descarte: alimentan un **análisis de sensibilidad** (p. ej., panel con todos los pares vs. solo pares de la misma placa; 38 en TCGA).

**Uso 3. Genes del panel asociados a covariables técnicas.**
- En cada cohorte, para cada gen del panel: asociación de su expresión con cada covariable técnica (A y η²_H para grupos; correlación para métricas continuas), **dentro de cada condición** (si no, la diferencia tumor/normal lo tapa). Puede sumarse como componente en la partición de la varianza (§12).
- Con un gen marcado se procede como con la clínica (§13.6): no se descarta de entrada; panel con y sin él; marcado solo con datos de entrenamiento; versión principal declarada antes del test.

**Cohortes con menos información (Seo).** El método es el **procedimiento**, no la lista de campos. En cada cohorte se reúne todo lo disponible, se ubica por etapa de la vida de la muestra (§14.3) y se informa una **tabla de disponibilidad** (BRISQ). En Seo: serie C/S, lote 2011 (LC_S1–S5), flow cell y carril de los encabezados de las lecturas, y métricas técnicas de nuestro pipeline. Pregunta clave: ¿el tumor y el normal de cada paciente compartieron corrida? Lo que no se puede evaluar (conservación, hospital) se declara como limitación.

**Defensa principal contra artefactos.** La validación entre cohortes (§8): un artefacto propio del procesamiento de una cohorte no debería clasificar igual en cohortes procesadas de otra forma. El control de calidad aporta lo que la validación no ve: datos de entrenamiento limpios y ausencia de lotes alineados con la condición dentro de cada cohorte. Ningún control **prueba** que un gen sea biológico; reduce el riesgo.

**Exploración exhaustiva.** Se congela como herramienta de descubrimiento (documentada); no se sigue refinando (familias, ordenamientos) salvo lo necesario para los tres usos.

**v0.2.** Se redefine alrededor del conjunto de análisis (a acordar en palabras antes de escribir código).

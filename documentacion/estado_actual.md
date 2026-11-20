# Estado actual del TFM (actualizado 2026-11-20)

Leer esto primero al iniciar una conversación nueva. El detalle está en los archivos indicados.

## Fecha de entrega

**15/12/2026** (informada por el usuario el 20/11; la guía prevé una recuperación de un mes). Al 20/11 quedan 25 días: el plan tiene que ajustarse a esa fecha (producción de Seo estimada en más de un mes en usegalaxy.org; ver bitácora del 20/11).

## Qué es

TFM tema 7 (Máster CEMP). Objetivos aprobados: `OBJETIVOS.md` (raíz del repositorio). En una frase: identificar, con un procedimiento reproducible, un panel de genes que distinga adenocarcinoma de pulmón de tejido normal adyacente en cohortes independientes, y caracterizar su función.

## Forma de trabajo (preferencias del usuario)

- **Ir lento:** una idea o una decisión por vez; no avanzar hasta que el usuario la cierre. No registrar como aprobado algo que no aprobó.
- Explicar con datos reales, tablas y analogías. Recordatorios cortos de los términos que no se usan hace rato.
- Registrar todo: decisiones en `documentacion/diseno_analisis.md` §1; preguntas y respuestas en `documentacion/preguntas_repaso.md`.
- **Pedir permiso antes de cualquier acción** (scripts, Galaxy, borrados).
- Todo hallazgo y todo filtro tiene que salir de un script con informe; pruebas con datos inventados (control positivo y negativo). Lo calculado fuera de los scripts se marca como tal.
- Cada criterio lleva su fundamento y si está verificado (tabla en `diseno_analisis.md` §1).
- El usuario quiere entender los scripts paso a paso (quedó pendiente el recorrido de `descargar_gdc.R` desde el paso 1.3).
- **Variables técnicas por cohorte** (17/11): cada cohorte se revisa con las variables que tiene; base común = métricas y controles por expresión; sensibilidad desigual declarada; tandas nombradas por etapa; variables derivadas solo por script y documentadas (p. ej., placa del código de barras de TCGA).
- **Un mismo dato en varios lugares de los metadatos** (17/11): el script descubre los lugares **por patrón** (nunca escritos a mano), unifica **por el identificador de la fuente** (no por el texto), informa de dónde salió cada dato y avisa los conflictos (mismo identificador con contenido distinto). Origen: las anotaciones del GDC aparecen en cuatro lugares (archivo, paciente, BAM, paciente del BAM) y el script solo miraba uno.
- **Números sobre archivos** (comprobaciones, líneas, archivos, pacientes): siempre de un comando sobre el archivo, nunca de memoria (17/11).
- **Antes de proponer un script:** comparar punto por punto con lo registrado para sus preguntas y mostrar la comparación (17/11).
- **Al citar un ítem numerado de los registros** ("pregunta 13", "decisión 4", "etapa 2"), escribir también qué dice, no solo el número (pedido del 16/11: entre tantas anotaciones le cuesta encontrarlos).
- La clave de API de Galaxy va en una variable del entorno de conda `tfm_luad`, nunca en archivos ni en el chat.

## Dónde estamos: revisión del diseño desde los objetivos

Se está revisando la metodología un paso a la vez (`diseno_analisis.md` §1). Para cada paso: qué dice hoy el diseño; si sirve al objetivo, es lógico y se usa en trabajos similares; qué queda decidido y qué pendiente.

| Paso | Tema | Estado |
|---|---|---|
| 1 | Cohortes | **cerrado** |
| 2 | Procesamiento (cómo se llega a los conteos) | sin revisar |
| 3 | Exploración | **diseño cerrado** (salidas de las 13 preguntas decididas); **plan de scripts de la v0.2 decidido**; script 0 (`funciones_comunes.R`) escrito y probado (28 OK desde el 20/11, con `spearman()`); script 1 (`explorar_inventario.R`) escrito, probado (33 OK) y corrido con los datos reales; **script 2 (`explorar_metricas.R`) en diseño** |
| 4 | Conjunto de análisis | a y b cerradas; las reglas de c (archivo extremo y hebra) **a confirmar** tras ver las salidas 3 y 4; d, e, f y el umbral esperan a la exploración |
| 5–11 | Variables técnicas en el conjunto, preparación, selección, prueba, estabilidad, genes y variables técnicas, función | sin revisar |

### Decisiones cerradas (resumen)

- **Cohortes:** TCGA-LUAD y CPTAC-3 (conteos del GDC) y Seo (procesado en Galaxy). Rotación dejando una cohorte afuera. **Panel del trabajo:** se selecciona con TCGA y CPTAC (intersección de sus paneles) y se prueba en Seo; definido aplicando el procedimiento una vez con todos los pacientes.
- **Solo pares** para seleccionar y entrenar; tumores sin par opcionales en la prueba. Análisis principal **por cohorte completa**; muestra única, secundario opcional.
- **Estabilidad en 4 niveles** (entre cohortes antes de la intersección; dentro de una cohorte; por gen; panel de intersección con remuestreo).
- **Exploración, para qué:** decidir con evidencia y por script qué datos entran y qué hay que vigilar. Finalidades: A integridad, B archivos anómalos, C variables técnicas, D alineación con la condición, E identidad de las muestras.
- **Exclusión técnica:** un archivo sale **solo por sus propias métricas**: (i) extremo en una métrica de destino de las lecturas; (ii) clase de hebra distinta de la mayoritaria de la cohorte. Las variables del GDC no excluyen: explican (Fisher) y quedan como covariables. La regla de exclusión de grupos se descartó. **[16/11: las dos reglas quedan a confirmar después de ver los archivos marcados (salidas 3 y 4).]**
- **Vara de los extremos (18/11):** mediana y MAD (y Bowley para la MAD doble) **por cohorte y condición**; reemplaza "con toda la cohorte" (14/11). Solo con los archivos que entran (tumor primario y normal sólido); recurrentes y metástasis figuran sin z. La salida 2a suma A tumor contra normal y la mediana de Δ en los pares (corrimiento de la condición entera).
- **Umbral de "extremo":** se elige después de ver, por script, cuántos archivos marcan 2,5, 3,5 y 5 (mostrando los valores).
- **Tipos de muestra:** solo tumor primario y tejido normal sólido.
- **Marcadores de pulmón sano:** fuera de la exploración; análisis de errores posterior a la prueba, solo con marcadores de la bibliografía.
- **(16/11) Exploración, 13 preguntas** en una tabla única (`diseno_analisis.md` §1, buscar "Tabla única de las 13 preguntas"); salidas de la 1 a la 5 decididas.
- **(16/11) Peso de cada métrica:** Fisher exacto entre "extremo en la métrica" y "atípico en la expresión", por condición (salida 4b). Para eso se cambió el alcance: la exploración puede usar la expresión global (sin etiqueta) para decidir exclusiones.
- **(16/11) "Atípico en la expresión":** esquema de GTEx (correlación de cada muestra con el perfil mediano de su grupo, por cohorte y condición), z robusto con MAD y la regla de GTEx al lado; Pearson o Spearman pendiente (Wright 2014).
- **(16/11) Marcado de los genes del panel como posibles clasificadores técnicos:** 4 preguntas (P1 alineación dentro de los pares; P2 ¿mueve el gen dentro de cada condición?; P3 ¿agranda d en los pares discordantes?; P4 ¿cuánto?). Lógica fijada; detalles después de la exploración y antes de seleccionar el panel. Pendiente: cómo entran las métricas.
- **(16/11) Tipos de variable (tabla 5d):** tres capas (automático; YAML declarado; controles del script).

### Siguiente paso inmediato

**(20/11)** Correr con los datos reales la verificación con .eu (18 de 18), la descarga y `comparar_recortes.py`; revisar el informe y registrar el recorte elegido. Después: arrancar la producción de Seo (con la prueba de LC_S1–S5) y seguir con el script 2 de la exploración (`explorar_metricas.R`), empezando por la comparación punto por punto con lo registrado. **Texto anterior:** Programar la v0.2 de a un script, en el orden del plan (`diseno_analisis.md` §1, "Plan de scripts de la v0.2"): antes de escribir cada uno, comparar punto por punto con lo registrado para sus preguntas; el usuario corre cada prueba. Después: programar la v0.2, probar con datos inventados, ejecutar, y volver al conjunto de análisis con los números reales. En paralelo: STAR de T0 ERR164568 corriendo en usegalaxy.eu (ver Galaxy).

### Revisión global del 18/11 (pendientes, en orden de urgencia; ninguno decidido)

1. ~~Criterio del recorte de Seo~~ **Decidido el 18/11:** T0 por defecto; se cambia solo si T0 tiene un problema claro frente a T1 (asignadas ≥ 5 puntos más bajas o sin mapear por cortas ≥ 5 puntos más altas en alguna muestra), y entonces el recorte menos agresivo; control con la correlación de conteos (`diseno_analisis.md` §1). Falta el script de la tabla comparativa.
2. **Scripts de la comparación de recortes:** diseño aprobado el 18/11 (`verificar_galaxy_recortes.py` ampliado para .eu y `comparar_recortes.py` nuevo, que también calcula la hebra de Seo, punto 3); escritos y probados (28 OK y 23 OK desde el 20/11, también en la computadora del usuario); clave de .eu en `GALAXY_API_KEY_EU`. STAR de .eu terminado ok (18/11); featureCounts de .eu lanzado el 20/11 (job 4838ba20a6d867651b70e65487bcce53, parámetros iguales a .org). Cuando termine: verificación con .eu, descarga y comparación.
3. **Hebra de Seo:** la calcula `comparar_recortes.py` (fracción y clase por muestra); se verá en su informe.
4. ~~LC_S1–S5~~ **Decidido el 18/11:** al empezar la producción, primero las corridas originales con fasterq-dump, después las resubidas ERR318891–895 (bases comprobadas por script), si no, 72 pares declarados; el lote 2011/2012 pasa a ser variable técnica derivada de Seo.
5. ~~Vencimiento de los FASTQ temporales~~ **Decidido el 18/11:** se descargan las salidas chicas de la comparación (log y conteos de STAR, featureCounts; ~50 MB) y se dejan vencer los FASTQ y los BAM; la producción vuelve a bajar todo de ENA. Producción de Seo sin empezar.
6. **Hebra de CPTAC al borde del corte 0,9:** mínimo 0,9018 entre los 443 archivos que entran; mediana 0,936 (comando a mano, fuera de los scripts). Lo mostrará la salida 3c; la regla de la hebra está a confirmar.
7. ~~Alcance de los scripts 3–5~~ **Decidido el 18/11:** los scripts 3, 4 y 5 calculan solo con los archivos que entran (etapa 1, tipo de muestra).
8. **Notas de Seo en las preguntas 2 y 3** anteriores a la decisión de contar con STAR GeneCounts (17/11): con STAR, Seo tiene las mismas filas N_* y las tres columnas de hebra que el GDC.
9. **§12 (partición de la varianza) y §13 (variables clínicas)** no están ligados a ningún objetivo aprobado ni mencionados en §1.
10. **Objetivo 6 (función biológica)** sin sección de diseño.
11. Scripts: ~~falta `spearman`~~ y ~~`z_robusto_doble()` con grupo todo NA~~ **hechos el 20/11** (también el piloto "fuera de la comparación" en el verificador y el Singleton en la comparación). Pendientes (antes del conjunto de análisis): la regla `archivo_md5_correcto` tiene que decir "no evaluada" cuando se omite el MD5 (hoy dice "cumple"), y correr la capa 2 con MD5; la capa 1b de `control_calidad_gdc.R` sigue produciendo salidas con la vara vieja; `descargar_gdc.R` no comprueba el total que informa el GDC.
12. Ya conocidos: pasos 2 y 5–11 sin revisar; decisión f; exclusión en tumores sin par de la prueba; cómo entran las métricas en el marcado P1–P4.

### Pendientes abiertos

- Verificaciones bibliográficas (tabla de fundamentos): cortes de hebra; Leys et al. (2013); marcadores SFTPC y AGER; respaldo de "solo pares evita que la cohorte prediga la clase"; FFPE para la Discusión.
- MD5 sin verificar en la última ejecución del control de calidad (la regla figura "cumple" sin haber evaluado; ver punto 11).
- Ordenar §1 de `diseno_analisis.md` (creció por capas; reescribir limpio al cerrar el diseño de la exploración).
- Falta en el diseño la sección de validación funcional; §3 y §9 tienen restos del diseño de dos cohortes; el criterio de AUC es ambiguo (revisión del 12/11).
- Bibliografía pendiente de descarga y revisión: Dvinge (2014), Lauss (2013), Leek (2010), Nygaard (2016, prioridad), Gallego Romero (2014), Ferreira (2018), Caboux (2013), Wright (2014, para Pearson o Spearman), Liao y Shi (2020, para el criterio del recorte); citas en `documentacion/busqueda_bibliografica.md` §7.1–7.3.
- Git: **hecho el 16/11** (repositorio en la carpeta del TFM; commit `4b2bf87`; etiqueta `v0.1-qc-inicial`). Segundo commit `d929e83` (16/11): completa los tres archivos que se habían guardado incompletos y los arreglos de la revisión general. Los cambios desde el 17/11 están sin commit (los hace el usuario); al 20/11 son muchos: conviene un commit antes de la producción de Seo. Más adelante: subirlo a un repositorio público (la guía pide el enlace al código).
- Prueba de `relacionar_metadatos_qc.R`: sin registro de que se haya corrido después de los cambios del 10/11 (las salidas con datos reales sí son posteriores a esos cambios).

## Galaxy (usegalaxy.org, historia "TFM LUAD Seo - piloto", bbd44e69cb8906b573ae87f97c897fca)

- **(20/11) Las 18 combinaciones están completas:** 17 en .org (verificación del 18/11) y T0 ERR164568 en usegalaxy.eu (STAR ok el 18/11; featureCounts ok el 20/11, parámetros iguales a .org: 33 valores, 0 diferencias). Salidas de .org descargadas (68 archivos). Falta la verificación con .eu, la descarga y la comparación.
- Piloto de comparación de recortes: **17 de 18 combinaciones completas** (al 16/11; featureCounts de T1 ERR164486, HID 472–473, ok: 67,7 % asignadas).
- STAR T0 ERR164568: cuatro intentos fallidos en usegalaxy.org por infraestructura (el cuarto, trabado ~49 h; **cancelado el 16/11** con permiso). Se correrá en **usegalaxy.eu** (el usuario tiene cuenta): lecturas crudas desde ENA, GTF de GENCODE v36, rna_star 2.7.11b+galaxy1, índice equivalente a hg38canon, sjdbOverhang 100, two-pass Basic, GeneCounts; comprobar versión e índice antes de correr. Clave de API de .eu en otra variable del entorno de conda. **[18/11] Lanzado** en .eu (historia 11ac94870d0bb33a0ed5ed4298cc1e42; GTF y FASTQ con el mismo tamaño en bytes que en .org; 76 parámetros iguales a los de .org); "corriendo" desde el 17/11 20:53 UTC. Revisión programada el 19/11 a las 09:00 (Argentina). Si termina bien: featureCounts con los parámetros de .org (pedir permiso). Si no: plan B, cancelar (con permiso) y decidir el recorte con 17 de 18.
- Con las 18: ejecutar `scripts/verificar_galaxy_recortes.py`, decidir el recorte y pasar a producción de Seo.
- **Vencimiento de los FASTQ temporales: ~20/11 (piloto) y ~26/11 (etapa 1).** Decidido el 18/11: se dejan vencer (la producción baja todo de ENA).

## Archivos clave

- `OBJETIVOS.md`: objetivos aprobados.
- `documentacion/diseno_analisis.md`: diseño; **§1 = revisión en curso y decisiones vigentes**; §14 = control de calidad (versión 0.1, en parte reemplazada).
- `documentacion/preguntas_repaso.md`: preguntas y respuestas, con los temas a reforzar.
- `documentacion/bitacora_TFM.md`: cronología.
- `documentacion/conceptos_explicados.md`, `documentacion/versiones.md`.
- `memoria/notas_por_seccion.md`: notas para escribir la memoria.
- Scripts: `scripts/descargar_gdc.R`, `inspeccionar_gdc.R`, `control_calidad_gdc.R`, `explorar_metadatos_gdc.R`, `relacionar_metadatos_qc.R`, `verificar_galaxy_recortes.py`; pruebas en `scripts/pruebas/`.
- Datos del GDC: `TFM/datos_gdc` (fuera del repositorio).

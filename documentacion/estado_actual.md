# Estado actual del TFM (actualizado 2026-11-16)

Leer esto primero al iniciar una conversación nueva. El detalle está en los archivos indicados.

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
- **Al citar un ítem numerado de los registros** ("pregunta 13", "decisión 4", "etapa 2"), escribir también qué dice, no solo el número (pedido del 16/11: entre tantas anotaciones le cuesta encontrarlos).
- La clave de API de Galaxy va en una variable del entorno de conda `tfm_luad`, nunca en archivos ni en el chat.

## Dónde estamos: revisión del diseño desde los objetivos

Se está revisando la metodología un paso a la vez (`diseno_analisis.md` §1). Para cada paso: qué dice hoy el diseño; si sirve al objetivo, es lógico y se usa en trabajos similares; qué queda decidido y qué pendiente.

| Paso | Tema | Estado |
|---|---|---|
| 1 | Cohortes | **cerrado** |
| 2 | Procesamiento (cómo se llega a los conteos) | sin revisar |
| 3 | Exploración | **en diseño**: salidas de las preguntas 1–5 decididas; faltan 6–13 |
| 4 | Conjunto de análisis | a y b cerradas; las reglas de c (archivo extremo y hebra) **a confirmar** tras ver las salidas 3 y 4; d, e, f y el umbral esperan a la exploración |
| 5–11 | Variables técnicas en el conjunto, preparación, selección, prueba, estabilidad, genes y variables técnicas, función | sin revisar |

### Decisiones cerradas (resumen)

- **Cohortes:** TCGA-LUAD y CPTAC-3 (conteos del GDC) y Seo (procesado en Galaxy). Rotación dejando una cohorte afuera. **Panel del trabajo:** se selecciona con TCGA y CPTAC (intersección de sus paneles) y se prueba en Seo; definido aplicando el procedimiento una vez con todos los pacientes.
- **Solo pares** para seleccionar y entrenar; tumores sin par opcionales en la prueba. Análisis principal **por cohorte completa**; muestra única, secundario opcional.
- **Estabilidad en 4 niveles** (entre cohortes antes de la intersección; dentro de una cohorte; por gen; panel de intersección con remuestreo).
- **Exploración, para qué:** decidir con evidencia y por script qué datos entran y qué hay que vigilar. Finalidades: A integridad, B archivos anómalos, C variables técnicas, D alineación con la condición, E identidad de las muestras.
- **Exclusión técnica:** un archivo sale **solo por sus propias métricas**: (i) extremo en una métrica de destino de las lecturas; (ii) clase de hebra distinta de la mayoritaria de la cohorte. Las variables del GDC no excluyen: explican (Fisher) y quedan como covariables. La regla de exclusión de grupos se descartó. **[16/11: las dos reglas quedan a confirmar después de ver los archivos marcados (salidas 3 y 4).]**
- **Umbral de "extremo":** se elige después de ver, por script, cuántos archivos marcan 2,5, 3,5 y 5 (mostrando los valores).
- **Tipos de muestra:** solo tumor primario y tejido normal sólido.
- **Marcadores de pulmón sano:** fuera de la exploración; análisis de errores posterior a la prueba, solo con marcadores de la bibliografía.
- **(16/11) Exploración, 13 preguntas** en una tabla única (`diseno_analisis.md` §1, buscar "Tabla única de las 13 preguntas"); salidas de la 1 a la 5 decididas.
- **(16/11) Peso de cada métrica:** Fisher exacto entre "extremo en la métrica" y "atípico en la expresión", por condición (salida 4b). Para eso se cambió el alcance: la exploración puede usar la expresión global (sin etiqueta) para decidir exclusiones.
- **(16/11) "Atípico en la expresión":** esquema de GTEx (correlación de cada muestra con el perfil mediano de su grupo, por cohorte y condición), z robusto con MAD y la regla de GTEx al lado; Pearson o Spearman pendiente (Wright 2014).
- **(16/11) Marcado de los genes del panel como posibles clasificadores técnicos:** 4 preguntas (P1 alineación dentro de los pares; P2 ¿mueve el gen dentro de cada condición?; P3 ¿agranda d en los pares discordantes?; P4 ¿cuánto?). Lógica fijada; detalles después de la exploración y antes de seleccionar el panel. Pendiente: cómo entran las métricas.
- **(16/11) Tipos de variable (tabla 5d):** tres capas (automático; YAML declarado; controles del script).

### Siguiente paso inmediato

Diseño de la exploración: seguir con las **salidas de las preguntas 6 a 13** (una por vez). Después: programar la v0.2, probar con datos inventados, ejecutar, y volver al conjunto de análisis con los números reales. En paralelo: correr en usegalaxy.eu la combinación T0 ERR164568 (ver Galaxy).

### Pendientes abiertos

- Verificaciones bibliográficas (tabla de fundamentos): cortes de hebra; Leys et al. (2013); marcadores SFTPC y AGER; respaldo de "solo pares evita que la cohorte prediga la clase"; FFPE para la Discusión.
- MD5 sin verificar en la última ejecución del control de calidad.
- Ordenar §1 de `diseno_analisis.md` (creció por capas; reescribir limpio al cerrar el diseño de la exploración).
- Falta en el diseño la sección de validación funcional; §3 y §9 tienen restos del diseño de dos cohortes; el criterio de AUC es ambiguo (revisión del 12/11).
- Bibliografía pendiente de descarga y revisión: Dvinge (2014), Lauss (2013), Leek (2010), Nygaard (2016, prioridad), Gallego Romero (2014), Ferreira (2018), Caboux (2013), Wright (2014, para Pearson o Spearman); citas en `documentacion/busqueda_bibliografica.md` §7.1–7.3.
- Git: **hecho el 16/11** (repositorio en la carpeta del TFM; commit `4b2bf87`; etiqueta `v0.1-qc-inicial`). Pendiente: segundo commit con los tres archivos que se guardaron incompletos y los arreglos de la revisión general del 16/11. Más adelante: subirlo a un repositorio público (la guía pide el enlace al código).
- Prueba de `relacionar_metadatos_qc.R`: sin registro de que se haya corrido después de los cambios del 10/11 (las salidas con datos reales sí son posteriores a esos cambios).

## Galaxy (usegalaxy.org, historia "TFM LUAD Seo - piloto", bbd44e69cb8906b573ae87f97c897fca)

- Piloto de comparación de recortes: **17 de 18 combinaciones completas** (al 16/11; featureCounts de T1 ERR164486, HID 472–473, ok: 67,7 % asignadas).
- STAR T0 ERR164568: cuatro intentos fallidos en usegalaxy.org por infraestructura (el cuarto, trabado ~49 h; **cancelado el 16/11** con permiso). Se correrá en **usegalaxy.eu** (el usuario tiene cuenta): lecturas crudas desde ENA, GTF de GENCODE v36, rna_star 2.7.11b+galaxy1, índice equivalente a hg38canon, sjdbOverhang 100, two-pass Basic, GeneCounts; comprobar versión e índice antes de correr. Clave de API de .eu en otra variable del entorno de conda.
- Con las 18: ejecutar `scripts/verificar_galaxy_recortes.py`, decidir el recorte y pasar a producción de Seo.
- **Vencimiento de los FASTQ temporales: ~20/11 (piloto) y ~26/11 (etapa 1).**

## Archivos clave

- `OBJETIVOS.md`: objetivos aprobados.
- `documentacion/diseno_analisis.md`: diseño; **§1 = revisión en curso y decisiones vigentes**; §14 = control de calidad (versión 0.1, en parte reemplazada).
- `documentacion/preguntas_repaso.md`: preguntas y respuestas, con los temas a reforzar.
- `documentacion/bitacora_TFM.md`: cronología.
- `documentacion/conceptos_explicados.md`, `documentacion/versiones.md`.
- `memoria/notas_por_seccion.md`: notas para escribir la memoria.
- Scripts: `scripts/descargar_gdc.R`, `inspeccionar_gdc.R`, `control_calidad_gdc.R`, `explorar_metadatos_gdc.R`, `relacionar_metadatos_qc.R`, `verificar_galaxy_recortes.py`; pruebas en `scripts/pruebas/`.
- Datos del GDC: `TFM/datos_gdc` (fuera del repositorio).

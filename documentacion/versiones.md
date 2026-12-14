# Registro de versiones del pipeline

Cada versión del conjunto de scripts lleva una etiqueta de git (`vX.Y-descripcion`) y una entrada acá. Desde la v0.2, cada script declara `VERSION` en su encabezado y la imprime en su informe, para que cada salida diga qué versión la generó.

## v0.1-qc-inicial (2026-11-10)

Estado con el que se generaron los informes del 2026-11-10. Etiqueta de git pendiente: se crea al inicializar el repositorio, antes de los cambios de la v0.2.

**Etiqueta creada el 2026-11-16** sobre el commit `4b2bf87` (primer commit del repositorio). Los scripts no cambiaron desde el 2026-11-10, así que la etiqueta corresponde a esta versión; el commit incluye además la documentación al 2026-11-16 (con tres archivos de documentación incompletos, corregidos en el commit siguiente).

| Script | Qué hace | Prueba (resultado) |
|---|---|---|
| `descargar_gdc.R` | Descarga de conteos y clínica del GDC (TCGA-LUAD, CPTAC-3) | Probado con datos reales |
| `inspeccionar_gdc.R` | Informe descriptivo (duplicados, hebra, lecturas) | `probar_inspeccionar_gdc.R` |
| `control_calidad_gdc.R` | Capa 1 (perfil), capa 1b (11 métricas técnicas; extremos y Fisher con 4 variables de grupo elegidas a mano: cohorte, placa, hebra, condición), capa 2 (35 reglas con fuente) | `probar_control_calidad_gdc.R`: 44 OK, 0 FALLA |
| `explorar_metadatos_gdc.R` | Consulta los 1139 campos del GDC para conteos y BAM; clasifica por etapa y estado | `probar_explorar_metadatos_gdc.R`: 25 OK, 0 FALLA |
| `relacionar_metadatos_qc.R` | Familias de campos; Kruskal-Wallis (η²_H), A (Mann-Whitney), confusión con la condición | `probar_relacionar_metadatos_qc.R`: pendiente de correr tras los cambios del 2026-11-10 |
| `verificar_galaxy_recortes.py` | Verifica los 18 resultados de STAR/featureCounts en Galaxy | `probar_verificar_galaxy_recortes.py`: 17 OK (ejecutada en el entorno de Claude) |

Limitaciones conocidas que motivan la v0.2:
- variables de grupo de la capa 1b elegidas a mano;
- prueba circular de la hebra contra la fracción de hebra;
- el segundo script no ve la placa ni otros bloques del código de la alícuota;
- el informe no muestra las tablas de 2×2 ni la versión del script.

## v0.2 (en preparación)

Plan (aprobado el 2026-11-10):
1. Correr la prueba y el segundo script con los datos reales tal como están (referencia). **[16/11: las salidas con datos reales de `relacionar_metadatos_qc.R` son posteriores a los cambios del 10/11; no hay registro de que se haya corrido la prueba.]**
2. Inicializar git, commit y etiqueta `v0.1-qc-inicial`. **[Hecho el 2026-11-16.]**
3. Cambio de roles (`diseno_analisis.md` §14.7):
   - `relacionar_metadatos_qc.R` suma todos los bloques del código de la alícuota, la hebra inferida, Fisher sobre extremos y las tablas de 2×2;
   - `control_calidad_gdc.R` deja en la capa 1b solo los archivos sueltos y la comparación entre cohortes;
   - `VERSION` en cada script e impresa en los informes.
4. Pruebas, nueva corrida y comparación con la referencia: el script nuevo debe encontrar todo lo que encontraban los dos anteriores.
5. Commit y etiqueta `v0.2`; actualizar la lista de control de hallazgos (`diseno_analisis.md` §14.7).

## v0.2 (en curso, desde el 2026-11-17): exploración

Plan: `documentacion/diseno_analisis.md` §1, "Plan de scripts de la v0.2" (seis piezas y asignación de las 42 salidas de las 13 preguntas).

| Pieza | Estado |
|---|---|
| `funciones_comunes.R` + prueba | escrito; prueba corrida por el usuario: 23 OK, 0 FALLA (2026-11-17). **2026-11-20:** agregados `spearman()` y el caso "grupo todo NA" de `z_robusto_doble()`; la prueba pasa a 28 comprobaciones; corrida por el usuario el 2026-11-20: **28 OK, 0 FALLA**. Después, el mismo día: `categoria_A()` (29) y las funciones de salidas `preparar_salida()`, `guardar_tabla()`, `guardar_figura()`, `tabla_txt()` (**35 comprobaciones**, falta que el usuario la corra) |
| `explorar_inventario.R` + prueba | escrito; prueba: 33 OK, 0 FALLA; corrido con los datos reales (2026-11-17). **2026-11-20:** estructura de salidas (`tablas/` con código de salida; toda tabla del informe como archivo); prueba: **36 comprobaciones**, falta que el usuario la corra y vuelva a correr el script con los datos reales |
| `explorar_metricas.R` + prueba | escrito el 2026-11-20 (comparación punto por punto aprobada); prueba corrida por el usuario el 2026-11-20: **21 OK, 0 FALLA**; el mismo día se agregó la categoría del tamaño del efecto de A y el q de BH (prueba: 23 comprobaciones; `funciones_comunes.R`: 29, con `categoria_A()`). Después: estructura de salidas (`tablas/`, `figuras/` en PNG y PDF; `--inventario` pasa a `tablas/1b_inventario_por_archivo.tsv`); prueba: **28 comprobaciones**, falta que el usuario la corra y vuelva a correr el script |
| `explorar_expresion.R` + prueba | ver líneas fechadas abajo (42 OK el 25/11) |
| `explorar_variables.R` + prueba | partes 2 a 5 escritas (02/12; preguntas 5, 6, 7, 10 y 13); prueba 45 OK; ver líneas fechadas abajo |
| `explorar_informe.R` + prueba | escrito el 02/12 (4a–4d, 8b, 9b–9c, covariables por vía, 14); prueba **11 OK**; corrido con los datos reales (02/12, 21:26); ampliado el 02/12 y el 07/12 (4d con hebra, 8b, 9d, conjunto de análisis): pruebas 12, 13 y 14 OK (02/12) y 15 comprobaciones desde el 07/12 (falta correrla) |

Comparación de recortes de Seo (2026-11-18, fuera de la exploración): `verificar_galaxy_recortes.py` ampliado para usegalaxy.eu (prueba: 27 OK, 0 FALLA, ejecutada en el entorno de Claude) y `comparar_recortes.py` nuevo (prueba: 22 OK, 0 FALLA, ejecutada en el entorno de Claude). Pruebas corridas también por el usuario en su computadora (2026-11-18): 27 OK y 22 OK, 0 FALLA. **2026-11-20:** el verificador marca "fuera de la comparación" los featureCounts cuyo BAM no viene de STAR (piloto con HISAT2) y la comparación suma el Singleton de featureCounts; pruebas en el entorno de Claude y en la computadora del usuario (2026-11-20): **28 OK y 23 OK, 0 FALLA**. **2026-11-21:** `comparar_recortes.py` suma la sensibilidad del featureCounts con los pares Singleton (`--descargar-singleton`, `featurecounts_singleton.tsv`); prueba: **30 OK** en el entorno de Claude y en la computadora del usuario (21/11); corrido con los datos reales.

Commit `b5b97af` (2026-11-20, hecho por el usuario): v0.2 en curso — `funciones_comunes.R` (con `spearman()`), `explorar_inventario.R`, `comparar_recortes.py`, `verificar_galaxy_recortes.py` ampliado, sus pruebas, las salidas de la comparación de recortes (`resultados/comparacion_recortes/`) y del inventario, y los registros del 17 al 20/11.

Producción de Seo (2026-11-22): `armar_workflow_produccion.py` nuevo (genera `LUAD_Seo_produccion_v1.ga` y `LUAD_Seo_produccion_desde_BAM_v1.ga` desde los workflows ya usados); prueba: **14 OK, 0 FALLA** en el entorno de Claude; falta que el usuario la corra y genere los `.ga` en el repositorio.
Plan de producción de Seo (2026-11-22): `armar_plan_produccion.py` nuevo, con `datos/diseno/reemplazos_lote2011.tsv`; prueba: **19 OK, 0 FALLA** en el entorno de Claude; falta que el usuario la corra, baje los datos de ENA y genere el plan.
2026-11-22, más tarde: `armar_plan_produccion.py` con la ficha de NCBI y el control de equivalencia por nombre y tamaño; prueba: **23 OK, 0 FALLA** en el entorno de Claude (el usuario había corrido la versión anterior: 19 OK). **[Después, el mismo 22/11: el usuario corrió la prueba nueva: 23 OK, 0 FALLA.]**
Importación de workflows (2026-11-22): `importar_workflows.py` nuevo; prueba **9 OK, 0 FALLA** en el entorno de Claude. `armar_workflow_produccion.py` escribe con fin de línea LF (prueba 14 OK).
Corrección (2026-11-22, 20:10): Galaxy rechazó la importación ("Invalid step UUID4"): `armar_workflow_produccion.py` generaba uuid de versión 5; ahora versión 4, reproducibles. `importar_workflows.py` controla los uuid antes de conectarse. Pruebas en el entorno de Claude: **15 OK** y **10 OK**.
Workflows de producción importados (2026-11-23): `LUAD_Seo_produccion_v1` (sha256 9edd433af931…) y `LUAD_Seo_produccion_desde_BAM_v1` (efcc5603e7b5…) en usegalaxy.org y usegalaxy.eu; control: todas las copias coinciden. Prueba de `probar_importar_workflows.py` en la computadora del usuario: 9 OK (versión anterior a la corrección de los uuid).
Estado de pruebas al 2026-11-23 (control de registros): `probar_armar_workflow_produccion.py` **15 OK** y `probar_importar_workflows.py` **10 OK** solo en el entorno de Claude (el usuario corrió las versiones anteriores: 9 OK del importador; del generador no hay corrida registrada); los `.ga` que generó el usuario son idénticos a los de Claude. `procesar_tandas.py` (versión del 21/10, un servidor, HISAT2, MultiQC) **se reescribe** según D1–D9 (`diseno_analisis.md` §1, 23/11).
`procesar_tandas.py` reescrito (2026-11-23, etapa 1: partes comunes + modo `--reusadas`; la versión del 21/10 queda en git). Prueba nueva `probar_procesar_tandas.py`: **22 OK, 0 FALLA** en el entorno de Claude (Galaxy simulado; las llamadas a la API real no se pudieron probar: primero correr con `--sin-lanzar`). Reglas D3 comprobadas con parámetros reales (comando fuera de los scripts): featureCounts del `.ga` contra el trabajo con Singleton del 21/11 (R-a 0 diferencias, nada completado; R-c .org contra .eu 0 diferencias); STAR del `.ga` contra la referencia de .org (R-a 0 diferencias en 77 valores; completados: `outWig|outWigStrand`, `perf|outBAMsortingBinsN` 50, `perf|winAnchorMultimapNmax` 50).
2026-11-23, más tarde: `armar_plan_produccion.py` con referencia de NCBI para todas las corridas (D8 adelantado; prueba **28 OK**) y `procesar_tandas.py --reusadas` con descarga completa y log de la descarga por la procedencia (prueba **28 OK**); las dos en el entorno de Claude, sin corrida del usuario todavía.
2026-11-23 10:39: el usuario corrió `probar_armar_plan_produccion.py` (versión con referencia NCBI): **28 OK, 0 FALLA**.
Commit `03c0498` (2026-11-23, usuario): producción de Seo hasta la etapa 1 de `procesar_tandas.py`, plan del 22/11 y fichas de ENA y NCBI (110 archivos).
2026-11-23 11:34: el usuario corrió `probar_procesar_tandas.py` (**28 OK, 0 FALLA**) y `procesar_tandas.py --reusadas --sin-lanzar` contra Galaxy real, sin errores.
2026-11-23 12:00: `procesar_tandas.py` etapa 2 (`--preparar-historias` y modo de tandas; falta `--prueba-descarga`) y prueba nueva `probar_procesar_tandas_etapa2.py`: **37 OK, 0 FALLA** en el entorno de Claude (Galaxy simulado); la prueba de la etapa 1 sigue **28 OK**. Cinco errores introducidos a propósito en el script (sin buscar por procedencia, sin intentos fallidos en la purga, sin conversión de fines de línea, sin alternar servidores, sin control de descarga completa) los detecta la prueba. R-a con datos reales (dentro de la prueba): STAR y featureCounts del `.ga` de producción sin diferencias con sus trabajos de referencia. Sin corrida del usuario todavía.
2026-11-24: correcciones de `procesar_tandas.py` tras el control del proyecto (estado `completed`, mensaje de falla del servidor en `misc_info`, aplanado por el paso de la invocación, versión desde el `tool_id`); simuladores de las pruebas ajustados a la API real y respuestas reales en `scripts/pruebas/datos/respuestas_galaxy_reales.json`. `probar_procesar_tandas.py` **33 OK** y `probar_procesar_tandas_etapa2.py` **41 OK** en el entorno de Claude; los cuatro errores, reintroducidos a propósito, hacen fallar las pruebas. Sin corrida del usuario todavía.
2026-11-24 11:57: el usuario corrió las cuatro pruebas de la producción con la última versión: `probar_procesar_tandas.py` **33 OK**, `probar_procesar_tandas_etapa2.py` **41 OK**, `probar_armar_workflow_produccion.py` **15 OK**, `probar_importar_workflows.py` **10 OK** (0 FALLA en todas).
2026-11-24 15:40: `explorar_expresion.R` (script 3 de la exploración v0.2) y su prueba `probar_explorar_expresion.R` (32 comprobaciones). **Sin correr:** R no está en el entorno de Claude; la prueba la corre el usuario (necesita DESeq2).
2026-11-24 20:05: el usuario corrió `probar_explorar_expresion.R` con la versión de la opción A: **33 OK, 0 FALLA**. Lanzada la primera corrida real del script 3 (TCGA y CPTAC, sin cortes).
2026-11-24 21:40: P1–P4 (conexión con Galaxy) en `importar_workflows.py` (plazo de 300 s, reintentos de consultas) y `procesar_tandas.py` (detención con código 3 y etapa en curso, avance visible). En el entorno de Claude: `probar_importar_workflows.py` **17 OK** (escenario I salteado: no hay BioBlend; contra una imitación de BioBlend 1.9.0, **20 OK**), `probar_procesar_tandas_etapa2.py` **48 OK**, `probar_procesar_tandas.py` **33 OK**, `probar_verificar_galaxy_recortes.py` **28 OK**. BioBlend del usuario: **1.9.0**. Falta la corrida del usuario.
2026-11-24 21:18: el usuario corrió las tres pruebas de la producción con P1–P4: `probar_importar_workflows.py` **20 OK** (escenario I con BioBlend 1.9.0 real), `probar_procesar_tandas_etapa2.py` **48 OK**, `probar_procesar_tandas.py` **33 OK** (0 FALLA). Commit `a4a55a4`. Piloto lanzado: invocación `0496dcbeec72d792` (.org).
2026-11-24 21:48: `explorar_expresion.R` con cortes automáticos (opción A: punto medio del hueco de los normales; `0_huecos_sexo.tsv`; origen y controles en `0_cortes_sexo.tsv`) y su prueba con **40 comprobaciones**. Sin correr (R no está en el entorno de Claude): la prueba la corre el usuario.
2026-11-25: prueba de `explorar_expresion.R` corrida por el usuario: **40 OK** (cortes automáticos).
2026-11-25 10:23: `explorar_expresion.R` con los patrones del par separados; prueba con **42 comprobaciones** (sin correr; la corre el usuario).
2026-11-25 10:45: prueba de `explorar_expresion.R` (patrones separados) corrida por el usuario: **42 OK**.
2026-11-30 15:08: `procesar_tandas.py` con T1–T5 (límite de tiempo del clúster como falla de servidor; purga que espera a Galaxy; código 4). Pruebas del usuario: `probar_procesar_tandas_etapa2.py` **70 OK**, `probar_procesar_tandas.py` **33 OK**.
2026-12-01 20:22: commit `9f4c243` (usuario; 63 archivos).
2026-12-01 20:51: `funciones_comunes.R` con las funciones del script 4 (parte 1: permutación adaptativa, Kruskal-Wallis estratificado, van Elteren, Spearman estratificado, CMH exacta, Breslow-Day, V de Cramér, Wilcoxon de Δ, voraz). Prueba del usuario: **73 OK** (con `coin` y `DescTools`).
2026-12-02 12:45: `explorar_variables.R` parte 2 (pregunta 5) con las excepciones `downstream_analyses` y `samples.N` (02/12) y la derivada `muestras_alicuota`. Prueba del usuario: **28 OK**.
2026-12-02 12:59: `explorar_variables.R` parte 3 (preguntas 6 y 7); prueba con **33 comprobaciones**: primera corrida 32 OK y 1 FALLA (dos tablas citadas en el mismo renglón del informe; corregido). **[15:49] 33 OK (usuario).** El script con la parte 3 ya se corrió con los datos reales (02/12, ~15:30).
2026-12-02 15:40: commit `3af3ca5` (usuario; 65 archivos): script 4 partes 1–3, YAML de tipos, salidas de la exploración de variables.
2026-12-02 19:01: `explorar_variables.R` parte 4 (pregunta 10: 10a–10d) y entrada `--expresion`. Prueba del usuario: 39 OK y 1 FALLA (cita de tabla; corregido), después **40 OK**. Corrida real 19:02 (10c: TCGA 8, CPTAC 15 familias alineadas); error del informe de la 10d (columna `p`) corregido.
2026-12-02 19:10: `explorar_variables.R` parte 5 (pregunta 13: 13a–13d); `--expresion` obligatoria. Prueba del usuario: **45 OK**. Falta la corrida real.
2026-12-10 11:39: paquete R **ranger 0.18.0** instalado por el usuario en la PC A (random forest secundario de `--rotacion`). Pruebas del usuario: `probar_funciones_seleccion.R` **25 OK**, `probar_seleccionar_panel.R` **49 OK** (con `--seleccionar-cohorte` y `--rotacion`). Otras pruebas de estos días: `probar_procesar_tandas_etapa2.py` **75 OK** y `probar_procesar_tandas.py` **33 OK** (10/12, con `--servidor`); `probar_contar_clinicas.R` **5 OK** (10/12). PC B: edgeR instalado, limma 3.66.0 (09/12); `ranger` en la PC B sin confirmar.


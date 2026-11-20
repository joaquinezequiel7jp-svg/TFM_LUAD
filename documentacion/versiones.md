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
| `funciones_comunes.R` + prueba | escrito; prueba corrida por el usuario: 23 OK, 0 FALLA (2026-11-17). **2026-11-20:** agregados `spearman()` y el caso "grupo todo NA" de `z_robusto_doble()`; la prueba pasa a 28 comprobaciones; corrida por el usuario el 2026-11-20: **28 OK, 0 FALLA** |
| `explorar_inventario.R` + prueba | escrito; prueba: 33 OK, 0 FALLA; corrido con los datos reales (2026-11-17) |
| `explorar_metricas.R`, `explorar_expresion.R`, `explorar_variables.R`, `explorar_informe.R` | pendientes |

Comparación de recortes de Seo (2026-11-18, fuera de la exploración): `verificar_galaxy_recortes.py` ampliado para usegalaxy.eu (prueba: 27 OK, 0 FALLA, ejecutada en el entorno de Claude) y `comparar_recortes.py` nuevo (prueba: 22 OK, 0 FALLA, ejecutada en el entorno de Claude). Pruebas corridas también por el usuario en su computadora (2026-11-18): 27 OK y 22 OK, 0 FALLA. **2026-11-20:** el verificador marca "fuera de la comparación" los featureCounts cuyo BAM no viene de STAR (piloto con HISAT2) y la comparación suma el Singleton de featureCounts; pruebas en el entorno de Claude y en la computadora del usuario (2026-11-20): **28 OK y 23 OK, 0 FALLA**.

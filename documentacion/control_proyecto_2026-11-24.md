# Control completo del proyecto (2026-11-24)

Control agendado por el usuario el 23/11 para las 12:30 (coherencia, robustez, reglas de trabajo y prioridades). El aviso llegó con ~6 h de demora y el control se hizo el 24/11. Se revisó además, **solo leyendo**, el estado real de Galaxy (.org) con el navegador. Ordenado por gravedad. Lo corregido se marca **[corregido el 24/11, aprobado por el usuario]**.

## Graves (bloqueaban la producción)

1. **`--reusadas` quedó esperando para siempre.** Los 10 trabajos de la invocación `1da93dded02f0e15` (.org) terminaron "ok" el 23/11 a las 11:52 y sus 3 colecciones de salida están completas; la invocación quedó en estado `completed` (Galaxy 26.2) y el script esperaba `scheduled`. Afectaba a todos los modos. **[corregido el 24/11, aprobado por el usuario]**
2. **El trabajo del aplanado no se habría encontrado.** El aplanado no crea datasets: la colección aplanada apunta a los mismos FASTQ, que figuran creados por fasterq-dump (comprobado en la colección 148 de la etapa 1: elemento `ERR164486_forward` = dataset hid 124, `creating_job` = fasterq-dump; el trabajo `__FLATTEN__` no tiene salidas). La etapa 2 habría tomado fasterq-dump como "aplanado" y R-a habría fallado en todas las corridas. **[corregido: se toma del paso de la invocación "Aplanar pares" o, si no, por la herramienta]**
3. **La falla de servidor no se habría reconocido.** El mensaje "Remote job server indicated a problem…" está en el `misc_info` del dataset de salida, no en el trabajo (comprobado en dos STAR de .org que fallaron así el 9 y el 11/11). La regla de relanzar (D1) nunca se habría activado (el script se habría detenido). **[corregido]**
4. **Causa común: pruebas no realistas.** El Galaxy simulado de las pruebas se armó con supuestos de Claude, no con respuestas reales; los tres errores pasaban 28 y 37 OK. **[corregido: los simuladores imitan la API real, y hay escenarios con respuestas reales guardadas en `scripts/pruebas/datos/respuestas_galaxy_reales.json`; cada uno de los errores, introducido a propósito, hace fallar la prueba]**

## Medios

5. La API no devuelve `tool_version` en el trabajo: `trabajos.json` la habría guardado vacía. **[corregido: versión sacada del `tool_id`]**
6. Pruebas que el usuario no corrió con la última versión: `probar_armar_workflow_produccion.py` (15), `probar_importar_workflows.py` (10), `probar_procesar_tandas.py` (ahora 33) y `probar_procesar_tandas_etapa2.py` (ahora 41).
7. Sin commit desde `03c0498` (23/11): etapa 2, sus pruebas, las correcciones del 24/11 y los documentos.
8. Registros desactualizados en `estado_actual.md`: fecha del encabezado (20/11); "Siguiente paso inmediato" describía pasos ya hechos; paso 2 del diseño (procesamiento) "sin revisar" aunque D1–D9 lo decidieron; revisión global, punto 4 ("bases comprobadas por script": reemplazado el 22/11 por nombre de archivo + tamaño en NCBI) y punto 5 ("vuelve a bajar todo de ENA": la descarga es de NCBI, D8). En `diseno_analisis.md`, D4 dice "descarga completa contra ENA" (D8 lo cambió a NCBI). **[corregido el 24/11: anotaciones agregadas, sin borrar lo anterior]**
9. La bitácora marca 20 cálculos "fuera de los scripts" (comando sobre el archivo). Algunos ya salen de un script y otros no (por ejemplo, la hebra mínima de CPTAC, 0,9018). Pendiente: revisarlos uno por uno.

## Reglas de trabajo

En general se cumplieron (comparación punto por punto antes de cada script, permisos, números desde comandos). Desvío de Claude: el 23/11 a las 18:09 sugirió "cola lenta" sin revisar Galaxy; tendría que haberlo comprobado.

## Prioridades (21 días hasta el 15/12/2026)

- Seo es la cohorte de **prueba** del panel del trabajo (seleccionado con TCGA y CPTAC). El camino crítico es otro: pasos 5–11 del diseño (conjunto de análisis, selección, prueba, estabilidad, genes y variables técnicas, función) con TCGA y CPTAC, que no dependen de Seo, y la redacción de la memoria (30–60 páginas).
- Propuesta (sin decidir): la producción de Seo corre en Galaxy mientras se avanza con lo anterior; dejar afuera la tanda_09 opcional; de la exploración (scripts 3–5), solo lo necesario para decidir el conjunto de análisis.
- Vencimientos en .org: logs de la etapa 1 ~27/11; BAM de la comparación ~4/12.

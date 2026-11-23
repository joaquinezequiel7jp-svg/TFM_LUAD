# Identificación de las corridas de RNA-seq del dataset de Seo et al. (2012)

**Objetivo:** determinar, de forma verificable y reproducible, qué corridas de secuenciación del estudio ERP001058 corresponden a las muestras de tumor y tejido normal adyacente analizadas en Seo et al. (2012), cómo se parean por paciente y en qué orden se procesan.

**Script que reproduce todo el proceso:** `scripts/identificar_corridas.py`.

---

## 1. Fuentes de datos

El estudio está depositado en dos repositorios complementarios:

| Repositorio | Accesión | Contenido | Uso en este trabajo |
|---|---|---|---|
| GEO (NCBI) | GSE40419 | Expresión procesada (RPKM) y metadatos por muestra (tejido, paciente, datos clínicos) | Definir **qué muestras** forman el diseño y su condición |
| ENA / SRA | ERP001058 (= BioProject PRJEB2784) | Lecturas crudas (FASTQ) por corrida | Obtener **qué corrida** descargar para cada muestra |

El vínculo entre ambos está declarado en GEO: el resumen de la serie indica que los datos crudos se depositaron en el archivo europeo bajo ERP001058, y cada muestra de GEO enlaza a su experimento de SRA (código ERX).

**Archivos de entrada** (en `datos/metadatos/`):
1. `GSE40419_series_matrix.txt`: descargado desde la página de GSE40419 → *Series Matrix File(s)*.
2. `filereport_read_run_PRJEB2784.tsv`: descargado desde la página de PRJEB2784 en ENA → *Download report* (TSV), con las columnas `run_accession` y `experiment_accession`.

**Comando:**
```
python3 scripts/identificar_corridas.py datos/metadatos/GSE40419_series_matrix.txt \
        datos/metadatos/filereport_read_run_PRJEB2784.tsv salida/
```

### Jerarquía de identificadores
- **GSM** (GEO): una muestra biológica.
- **ERX** (SRA/ENA): un experimento (una librería secuenciada de esa muestra).
- **ERR** (SRA/ENA): una corrida de secuenciación de ese experimento. **Es el identificador que usa fasterq-dump.**

GEO aporta GSM → ERX; ENA aporta ERX → ERR. El cruce se hace por el ERX.

---

## 2. Proceso

### Paso 1. Metadatos de GEO
De la *series matrix* se extrajo, para cada una de las 164 muestras: GSM, título (por ejemplo `LC_C12` o `LC_C12_nor`), tejido de origen, edad, sexo, tabaquismo, estadio y el ERX enlazado.

- **Condición:** según el tejido de origen declarado (*Lung cancer cells* = tumor; *Adjacent lung normal cells* = normal).
- **Paciente:** el título sin el sufijo `_nor`. Así, `LC_C12` (tumor) y `LC_C12_nor` (normal) pertenecen al paciente `LC_C12`.
- **Serie:** la letra del identificador (C o S).

Resultado: **87 tumores y 77 normales**, lo que coincide con el diseño declarado en GEO y en el paper.

### Paso 2. Corridas de ENA
El informe de ENA lista **168 corridas** del estudio, cada una con su experimento. Se comprobó que **cada experimento tiene exactamente una corrida**, por lo que la relación ERX → ERR es uno a uno.

### Paso 3. Cruce GEO → ENA
Cada una de las **164 muestras de GEO tiene su corrida** en ENA (164/164). No hay muestras de GEO sin datos crudos asociados.

### Paso 4. Verificación independiente
Para descartar errores de etiquetado, se contrastó la condición y el paciente de GEO con un dato independiente: el **nombre de archivo original** que subieron los autores a ENA, que sigue el patrón `LC_<paciente>_cRNA` (*cancer*, tumor) o `LC_<paciente>_nRNA` (normal).

- **159 muestras verificadas: paciente y condición coinciden con GEO, sin ninguna discrepancia.**
- 5 muestras sin ese patrón: los tumores LC_S1 a LC_S5, cuyos archivos originales se llaman `S52`–`S56` (lote anterior, de 2011). Se aceptan con la etiqueta de GEO.

### Paso 5. Corridas de ENA excluidas
Las 4 corridas de ENA que no corresponden a ninguna muestra de GEO se excluyen:

| Corrida | Experimento | Archivo original | Motivo |
|---|---|---|---|
| ERR058695 | ERX036541 | `s_6_1_sequence` | Metástasis hepática de adenocarcinoma del paciente AK55 (según los metadatos de la muestra en SRA). No es un tumor primario de pulmón ni forma parte del paper |
| ERR164587 | ERX140464 | `LC_S6-2_cRNA` | Segunda librería del tumor LC_S6; GEO usa la librería `-1` |
| ERR164597 | ERX140474 | `LC_S16-2_cRNA` | Segunda librería del tumor LC_S16; ídem |
| ERR164599 | ERX140476 | `LC_S17-2_cRNA` | Segunda librería del tumor LC_S17; ídem |

### Paso 6. Pareo tumor–normal
- **77 pares completos** (154 muestras): todos los normales tienen su tumor del mismo paciente.
- **10 tumores sin normal:** LC_C4, C6, C8, C13, C15, C23, C26, C27, C32 y LC_S12. Se excluyen de la expresión diferencial pareada; pueden usarse opcionalmente en los clasificadores.
- Los datos clínicos figuran solo en los tumores en GEO; se copiaron a la muestra normal del mismo paciente.

Distribución por serie: **C** = 36 tumores / 27 pares; **S** = 51 tumores / 50 pares. Cada paciente pertenece a una sola serie, por lo que en el modelo pareado (`~ paciente + condición`) la serie queda absorbida por el término de paciente. En el análisis exploratorio y en los clasificadores se evaluará como posible efecto de lote.

### Paso 7. Tandas de procesamiento
Para respetar la cuota de almacenamiento de Galaxy, las corridas se organizaron en tandas, siempre manteniendo juntos el tumor y el normal de cada paciente:

| Lista | Contenido | Descarga aprox.* |
|---|---|---|
| `piloto` | Pares LC_C12 (serie C) y LC_S40 (serie S) | ~17 GB |
| `tanda_01` a `tanda_07` | 10 pares cada una, ordenados por serie y número de paciente | 104–130 GB c/u |
| `tanda_08` | 5 pares | ~54 GB |
| `opcional_sin_par` | Los 10 tumores sin normal | ~69 GB |

\*Estimado a partir del número de bases de cada corrida (exportación de SRA Explorer) y la relación tamaño comprimido/bases observada (~0,69 bytes por base).

**Criterio del piloto:** un par de cada serie (para detectar diferencias de protocolo entre C y S), con FASTQ disponible en ENA, sin librerías repetidas, y de menor tamaño dentro de su serie. Sirve para verificar la strandedness y la calidad antes de procesar el resto.

Volumen total estimado: ~1.400 Gbases, ~1 TB de FASTQ comprimidos.

---

## 3. Resultado

| | Cantidad |
|---|---|
| Corridas en ENA (ERP001058) | 168 |
| Corridas excluidas (no forman parte del paper) | 4 |
| Corridas del diseño (= muestras de GEO) | 164 |
| — tumores | 87 |
| — normales | 77 |
| Pares completos para el análisis pareado | 77 (154 corridas) |
| Tumores sin normal (opcionales) | 10 |

**Archivos generados por el script** (copiados en `datos/diseno/` y `datos/listas_corridas/`):
- `diseno_corridas_Seo.tsv`: una fila por muestra con corrida, ERX, GSM, título, paciente, condición, serie, pareado, tanda, datos clínicos, disponibilidad de FASTQ en ENA y nombre de archivo original. Es la tabla de metadatos para DESeq2.
- `excluidas_ENA.tsv`: las 4 corridas excluidas.
- `listas_corridas/*.txt`: una lista de corridas por tanda, entrada directa de fasterq-dump en Galaxy.

---

## 4. Pendientes y limitaciones

1. **LC_S1 a LC_S5 (ERR062334–ERR062338) no tienen FASTQ en ENA**, solo los archivos originales. Hay que comprobar si fasterq-dump los obtiene desde NCBI. Si falla, existen 5 corridas resubidas en 2013 (ERR318891–ERR318895), fuera del informe de PRJEB2784, con exactamente el mismo número de bases que las originales, una por una (ERR062334↔ERR318891, 335↔892, 336↔893, 337↔894, 338↔895). Si se usan, hay que documentar el reemplazo. **[2026-11-18: secuencia confirmada; se ejecuta al empezar la producción, con una prueba sobre una sola corrida; si no se consiguen, se excluyen y Seo queda con 72 pares. El lote 2011/2012 se usa como variable técnica derivada (`diseno_analisis.md` §1).]** **[2026-11-22, usuario: si no se logra descargarlos al empezar la producción, los 5 tumores se excluyen directamente y sus normales se usan como los tumores sin normal; pendiente de confirmar si se omite el intento con las resubidas.]** **[2026-11-22, más tarde: se mantiene el intento con las resubidas. ENA (consulta por script) da 0 lecturas y 0 bases para las 5 originales; las resubidas tienen FASTQ y sus archivos subidos se llaman `LC_S1_cRNA_sequence_R1.txt.gz` … `LC_S5_cRNA…`. La equivalencia se controla por ese nombre y por el tamaño en NCBI (`scripts/armar_plan_produccion.py`).]** **[2026-11-22: NCBI tiene las 5 originales con exactamente los mismos pares y bases que su resubida (ficha del SRA consultada por script; `datos/metadatos/ncbi_runinfo_lote2011.tsv`): equivalencia confirmada por nombre y tamaño.]** **[2026-11-23, D8: la prueba de descarga se hace con las 5 originales (no una sola), solo con fasterq-dump; si una falla, se prueba su resubida; la referencia de "descarga completa" pasa a ser NCBI para las 164 corridas.]**
2. **Strandedness de la librería:** no figura en los metadatos de GEO ni de ENA (en ENA la selección figura como *unspecified*). Se verificará empíricamente en el piloto.
3. **Largo de lectura:** el paper de Prodduturi reporta lecturas de 101 pb, pero la corrida excluida de AK55 tiene ~85 pb por lectura. En el piloto las 4 corridas miden 101 pb; se verificará por serie en la etapa 1 ampliada.

---

## 5. Notas sobre el proceso

- **[2026-11-23, a analizar después (pedido del usuario)] Puntos manuales o débiles en el origen de los ERR:** (1) las dos fuentes (`GSE40419_series_matrix.txt` de GEO y `filereport_read_run_PRJEB2784.tsv` de ENA) se bajaron a mano el 20/10; están guardadas pero no hay script que las vuelva a bajar y compare; (2) las resubidas ERR318891–895 se encontraron el 20/10 en un listado de SRA Explorer que no quedó guardado; `datos/diseno/reemplazos_lote2011.tsv` lo escribió Claude a mano el 22/11 desde `identificacion_corridas_Seo.md` §4 (la equivalencia sí se comprobó por script: nombre y NCBI); (3) el tamaño que eligió el piloto también vino de ese listado de SRA Explorer; (4) ERR164568 se escribió a mano en el formulario de fasterq-dump de .eu el 17/11 (compensado por el control byte por byte contra .org); (5) el vínculo GSM → ERX depende del enlace de GEO (respaldado por el nombre del archivo subido en 159 de 164; las 5 del lote 2011, recién el 22/11 por NCBI).

- Una primera exportación de corridas con **SRA Explorer** no incluía la columna de experimento (ERX), por lo que no permitía un cruce exacto. Se observó que los rangos de ERX y ERR del lote de 2012 tenían la misma longitud (162), lo que sugería una correspondencia en orden, pero se descartó como criterio por ser una suposición. El cruce definitivo se hizo con el informe de ENA, que sí incluye el ERX.
- El **SRA Run Selector** de NCBI no cargó la tabla del estudio en el momento de la consulta; se usó ENA como alternativa equivalente.

# Etapa 1 ampliada: control de calidad previo al recorte

Parte del paso 1 del plan (optimización del recorte). Ver `documentacion/bitacora_TFM.md`.

## Objetivos
1. **Representatividad del piloto:** ubicar los pares del piloto (LC_C12, LC_S40) dentro de la distribución de calidad de una muestra mayor.
2. **Tumor vs. normal (exploratorio):** ver si la peor calidad de los tumores del piloto se repite en otros pacientes (Wilcoxon pareado con 8 pares; p mínimo posible = 0,008).
3. **Largo de lectura y profundidad:** detectar lotes técnicos (series C/S, tumor/normal).
4. **Adaptadores:** porcentaje y tipo (confirmar el archivo de adaptadores de Trimmomatic).
5. **Secuencias sobrerrepresentadas:** identificarlas (adaptadores, rRNA, transcriptos abundantes; las *No Hit* con BLAST).
6. **Elegir los pares para optimizar el recorte:** un par típico y el par de peor calidad, según **Q_cola de R2 del tumor** (calidad media de las posiciones 81–101); control: % de lecturas con calidad media < 20.
   - Típico: tumor más cercano a la mediana de Q_cola R2.
   - Peor: tumor con menor Q_cola R2.
   - Se eligen **pares completos** (tumor + normal del mismo paciente) para conservar la comparación pareada.

## Selección de muestras

**Script:** `scripts/sortear_pares.py`
**Entrada:** `datos/diseno/diseno_corridas_Seo.tsv` (salida de `scripts/identificar_corridas.py`).
**Comando:**
```
python3 scripts/sortear_pares.py datos/diseno/diseno_corridas_Seo.tsv --semilla 20261021 \
    --n-por-serie 3 --excluir LC_C12 LC_S40 --prefijo etapa1_ampliada
```

**Procedimiento:**
1. Pacientes con par completo (77), ordenados por serie y número.
2. Exclusiones:
   - Pacientes del piloto: LC_C12, LC_S40 (pasados como argumento).
   - Pacientes con alguna corrida sin FASTQ en ENA: LC_S1–LC_S5 (detectados automáticamente desde la columna `fastq_en_ENA`). La exclusión no depende de la calidad, por lo que no sesga la muestra.
3. Candidatos: **26 pares de la serie C y 44 de la serie S**.
4. Sorteo con `random.Random(20261021)` de Python: un único generador, primero 3 pares de la serie C y después 3 de la S (`rng.sample`).

**Resultado:**

| Paciente | Serie | Tumor | Normal |
|---|---|---|---|
| LC_C19 | C | ERR164568 | ERR164486 |
| LC_C25 | C | ERR164574 | ERR164491 |
| LC_C28 | C | ERR164577 | ERR164492 |
| LC_S6 | S | ERR164586 | ERR164505 |
| LC_S32 | S | ERR164614 | ERR164529 |
| LC_S33 | S | ERR164615 | ERR164530 |

- 12 corridas, ~104 Gbases (~71 GB comprimidos).
- LC_S6: se usa la librería `-1` (la que usa GEO).
- Junto con el piloto: **8 pares** (4 de cada serie).
- Salidas del script (en `datos/listas_corridas/`): `etapa1_ampliada.txt` (lista de corridas) y `etapa1_ampliada.tsv` (detalle con ERX y GSM).

## Carga de la lista de corridas en Galaxy

Historial: **"TFM LUAD Seo - piloto"** (almacenamiento de 30 días), para mantener toda la etapa 1 junta.

**Opción A: pegar el contenido**
1. En el historial, **Upload** → **Paste/Fetch data**.
2. Pegar el contenido de `etapa1_ampliada.txt` (una corrida por línea, sin encabezado ni líneas vacías intermedias).
3. Nombre: `etapa1_ampliada.txt`. Tipo: **txt**.
4. **Start**, y esperar a que el dataset quede en verde.

**Opción B: subir el archivo** (recomendada)
1. En el historial, **Upload** → **Choose local file**, y seleccionar `datos/listas_corridas/etapa1_ampliada.txt`.
2. Tipo: **txt**. **Start**.

La opción B evita errores de copiado y deja el archivo idéntico al generado por el script.

**Verificación:** al abrir el dataset (ícono del ojo), deben verse 12 líneas, cada una con un código `ERR` y nada más.

## Procesamiento
- fasterq-dump con la lista como entrada (`--split-3`, salida en colección de pares): colección 96.
- *Flatten collection* (colección 148, elementos `ERR..._forward` / `ERR..._reverse`) y FastQC sobre las crudas: colecciones 149 (Webpage) y 150 (RawData). Completado el 2026-10-28: 24 informes en estado OK.
- FastQC de las crudas del piloto: colección 38 (`list:paired`, elementos `ERR.../forward` y `ERR.../reverse`).
- Sin recorte ni alineamiento. Los FASTQ no se borran: se reutilizan si el par queda elegido para la optimización del recorte.

## Extracción de métricas y elección de pares

### 1. Descarga de los informes: `scripts/descargar_coleccion_galaxy.py`
- **Qué hace:** se conecta a Galaxy con BioBlend (clave en la variable de entorno `GALAXY_API_KEY`), busca el historial por nombre, toma las colecciones indicadas por su número (HID) y descarga cada dataset con un nombre legible: los identificadores de la colección unidos por "_" (por ejemplo, `ERR164481_forward.txt`). Recorre colecciones anidadas (`list:paired`). Cada colección va en una subcarpeta `hid_<número>`. Si un archivo ya existe, no lo vuelve a descargar.
- **Comando** (desde `TFM_LUAD`, con el entorno de conda activado):
  ```
  python scripts/descargar_coleccion_galaxy.py --hids 150 38 --salida resultados/etapa1/fastqc_crudas
  ```
- **Salida:** `resultados/etapa1/fastqc_crudas/hid_150/` (24 archivos) y `hid_38/` (8 archivos).

### 2. Métricas y elección: `scripts/extraer_metricas_fastqc.py`
- **Qué hace:** lee todos los `fastqc_data.txt` de las carpetas (o .zip) indicadas, identifica corrida (ERR) y lectura (R1/R2) por el nombre del archivo (o por la línea `Filename` del informe), cruza con la tabla de diseño (paciente, condición, serie) y extrae:
  - `total_lecturas`, `largo`, `gc` (Basic Statistics);
  - `q_cola`: calidad media de las posiciones 81–101, promedio ponderado por la superposición con los intervalos de FastQC (que agrupa posiciones de a 2 desde la 10);
  - `pct_q_media_lt20`: % de lecturas con calidad media < 20;
  - `pct_adaptador_max`: máximo % acumulado de adaptadores en cualquier posición;
  - `pct_duplicacion`: 100 − *Total Deduplicated Percentage*;
  - `pct_sobrerrepresentadas`: suma de los % de las secuencias sobrerrepresentadas.
- **Elección:** entre los tumores (lectura R2) que tienen su normal, el **peor** es el de menor `q_cola` y el **típico**, el más cercano a la mediana (excluyendo al peor). Imprime la tabla de tumores ordenada y los dos pares completos (corridas de tumor y normal).
- **Comando:**
  ```
  python scripts/extraer_metricas_fastqc.py resultados/etapa1/fastqc_crudas --diseno datos/diseno/diseno_corridas_Seo.tsv --salida resultados/etapa1/metricas_fastqc.tsv
  ```
- **Salida:** `resultados/etapa1/metricas_fastqc.tsv` (una fila por corrida y lectura) y la elección en pantalla.
- Probado con datos simulados (2026-10-28); formato verificado contra los informes reales de Galaxy (FastQC 0.12.1).

### 3. Resumen estadístico: `scripts/resumir_calidad_fastqc.py`
- **Qué hace:** a partir de `metricas_fastqc.tsv`: (1) resumen por serie, condición y lectura (n, mediana, mínimo y máximo de `q_cola` y `pct_q_media_lt20`); (2) ranking de tumores R2 con la mediana global y aviso de empates; (3) candidatos por serie (peor y típico, con aviso de empates); (4) tumor − normal por paciente (R2) con prueba de Wilcoxon de rangos con signo exacta; (5) serie C vs. S (tumores R2) con Mann-Whitney exacta. Pruebas exactas por enumeración (sin dependencias externas); exploratorias.
- **Comando:**
  ```
  python scripts/resumir_calidad_fastqc.py resultados/etapa1/metricas_fastqc.tsv --salida resultados/etapa1/resumen_calidad.tsv
  ```

## Resultados (2026-10-28; 8 pares: piloto + etapa 1 ampliada)

**Tumores, lectura R2:**

| Paciente | Serie | Q_cola (pos. 81–101) | % lecturas con Q media < 20 |
|---|---|---|---|
| LC_C28 | C | 13,70 | 52,9 |
| LC_C19 | C | 18,56 | 34,8 |
| LC_C12 | C | 18,68 | 32,8 |
| LC_C25 | C | 18,89 | 33,3 |
| LC_S40 | S | 20,66 | 27,9 |
| LC_S6 | S | 25,18 | 14,6 |
| LC_S32 | S | 25,90 | 12,7 |
| LC_S33 | S | 26,11 | 12,4 |

**Medianas por grupo (R2):** serie C: normales Q_cola 17,1 y tumores 18,6; serie S: normales 26,9 y tumores 25,5.

**Hallazgos:**
1. **La serie separa la calidad de la cola de R2**, no la condición: en la serie C, R2 es malo **tanto en tumores como en normales**; en S, ambos son buenos. Tumores R2, C vs. S: Mann-Whitney exacta p = 0,029 (4 vs. 4).
2. **Tumor vs. normal (R2, pareado, 8 pares):**
   - Q_cola: sin diferencia sistemática (mediana de la diferencia +0,10; Wilcoxon p = 1,00).
   - % de lecturas con calidad media < 20: **mayor en los tumores** (mediana +16 puntos; p = 0,023). La calidad media por lectura sí distingue tumor de normal; la calidad de la cola, no.
3. **Elección de pares con la regla original:** peor = LC_C28; típico global = **empate** entre LC_C25 y LC_S40 (ambos a 0,885 de la mediana 19,775); el script desempató por orden alfabético (LC_C25). Con un número par de valores, la mediana es el promedio de los dos centrales y **siempre** empata entre ellos: la regla necesita un desempate explícito.
4. **Por serie:** C (peor LC_C28; típico empate LC_C12 / LC_C19); S (peor LC_S40; típico empate LC_S32 / LC_S6).

**Decisión (aprobada el 2026-10-28): elección por serie**, porque la mediana global cae entre dos grupos y no representa a ninguno. Típico = tumor R2 más cercano a la mediana de su serie; **desempate: el de menor Q_cola** (valor central inferior; pone a prueba el recorte en condiciones algo peores).

| Rol | Paciente | Serie | Q_cola tumor R2 | Tumor | Normal |
|---|---|---|---|---|---|
| Peor de C | LC_C28 | C | 13,70 | ERR164577 | ERR164492 |
| Típico de C | LC_C19 | C | 18,56 (empate con LC_C12, 18,68) | ERR164568 | ERR164486 |
| Típico de S | LC_S6 | S | 25,18 (empate con LC_S32, 25,90) | ERR164586 | ERR164505 |

Los tres pares están en la colección 96 (FASTQ de la etapa 1 ampliada). En el diseño completo, la serie C tiene 27 pares y la S, 50 (45 con FASTQ en ENA).


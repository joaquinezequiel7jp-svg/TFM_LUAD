# Guía de corridas en Galaxy: producción de Seo

Armada el 2026-11-26 (11:30), a pedido del usuario, para tener a mano los comandos y los pasos que siguen
después de `python scripts/procesar_tandas.py --tanda piloto --datos ../datos_seo`.

**Fuentes:** el encabezado de `scripts/procesar_tandas.py`, `resultados/produccion_seo/plan_produccion.txt`
y las decisiones D1–D9, N1–N6 y P1–P4 de `diseno_analisis.md` §1.
Esta guía **no agrega decisiones**. Lo que todavía no está decidido figura como **[SIN DECIDIR]** y las
sugerencias de Claude, como **[SUGERENCIA]**.

---

## 0. Abrir la consola (cada vez)

En el Anaconda Prompt, un comando por línea:

```
conda activate tfm_luad
```

```
cd "C:\Users\joaquin\Documents\MEGAsync\bioinformatica\Master CEMP\TFM\TFM_LUAD"
```

**Claves:** `GALAXY_API_KEY` (.org) y `GALAXY_API_KEY_EU` (.eu) viven solo en el entorno `tfm_luad`. Nunca se
escriben en un comando ni en un archivo. Para comprobar que están, sin mostrarlas (tiene que imprimir `True True`):

```
python -c "import os; print(bool(os.environ.get('GALAXY_API_KEY')), bool(os.environ.get('GALAXY_API_KEY_EU')))"
```

Pendiente aparte: en Windows hay además una `GALAXY_API_KEY` a nivel de máquina, para revisar juntos.

---

## 1. Dónde estamos (26/11, 11:30)

**[02/12] Tabla histórica:** el estado actual de las tandas está en `estado_produccion_seo.md`.

| Tanda | Corridas | Pares | Servidor del plan | Estado |
|---|---|---|---|---|
| reusadas | 6 | 3 | .org y .eu | **hecha** (24/11, 13:35) |
| (historias de producción) | — | — | .org y .eu | **hechas** (24/11, 12:13) |
| **piloto** | 4 | 2 | .org (3 relanzadas en .eu) | **hecho, revisado y purgado** (30/11; 70 de 70 datasets) |
| tanda_01 | 20 | 10 | .eu | pendiente |
| tanda_02 | 16 | 8 | .org | **se puede lanzar ya** (N4 modificada el 26/11, 12:28; ver sección 5) |
| tanda_03 | 12 | 6 | .eu | pendiente |
| tanda_04 | 16 | 8 | .org | pendiente |
| tanda_05 | 20 | 10 | .eu | pendiente |
| tanda_06 | 20 | 10 | .org | pendiente |
| tanda_07 | 20 | 10 | .eu | pendiente |
| tanda_08 | 10 | 5 | .org | pendiente |
| lote_2011 | 10 | 5 | .eu | **bloqueada**: espera `--prueba-descarga` (sección 6) |
| tanda_09_opcional | 10 | 0 | .org | opcional (sección 6) |

**Piloto** (`registro_invocaciones.tsv`):
- Intento 1, el 24/11 a las 21:20, en .org: invocación `0496dcbeec72d792` (ERR164561, ERR164481, ERR164622, ERR164537).
- ERR164561, ERR164481 y ERR164537 fallaron por el servidor. El script los relanzó solos en .eu, una invocación por corrida (decisiones F y D1):
  - `e704b4d0e09f21d4` (ERR164561, 10:22);
  - `0a50c7fa7bf67a64` (ERR164481, 10:25);
  - `298ca9cd749af670` (ERR164537, 10:31).

---

## 2. Mientras corre el comando

- **Dejar la consola abierta.** El script consulta cada 600 s y escribe una línea con la hora (P4). Galaxy trabaja en sus servidores; la computadora solo espera.
- **Qué dicen las líneas de espera:** `ready` o `scheduled` es el estado de la invocación, y `trabajos new / running / ok` son sus pasos. Cada corrida tiene 5 trabajos, más 1 de fasterq-dump por invocación.
- **Si hay que cortar** (suspender o trasladar la PC):
  - Solo mientras dice `esperando la invocación ...`. Eso es una consulta, que solo lee.
  - `Ctrl+C` corta, pero puede tardar hasta 300 s. `Ctrl+Pausa` corta en el acto.
  - **No cortar** mientras dice `subiendo la lista`, `lanzando la invocación` o `purgando`.
- **Para retomar**, correr **el mismo comando**. El script lee el registro y sigue esperando lo ya lanzado; no lanza de nuevo.

```
python scripts/procesar_tandas.py --tanda piloto --datos ../datos_seo
```

---

## 3. Cómo termina: mensajes y códigos

El final de la salida muestra `RESULTADO: ...`. Para ver el código de salida en la consola de Windows:

```
echo %errorlevel%
```

| Código | Qué pasó | Qué hacer |
|---|---|---|
| 0 | Todas las corridas quedaron verificadas y descargadas | Revisar el informe (sección 4) |
| 1 | `HAY CORRIDAS CON FALLAS` (no relanzables, o 6 intentos agotados). No se purga nada (D5-2) | No seguir. Revisarlo juntos |
| 2 | `DETENIDO: ...`. Falló un control: lista distinta del plan, GTF, parámetros (D3), descarga incompleta, fasterq-dump de la tanda, etc. | No volver a correr hasta entender el motivo. Pasarle el mensaje a Claude |
| 3 | `DETENIDO: falló la comunicación con Galaxy durante «...»` (P3) | Seguir la línea `Qué hacer:` (tabla de abajo) |
| 4 | (30/11, T4) Las corridas quedaron verificadas, pero `PURGA INCOMPLETA`: Galaxy no marcó como purgados algunos datasets después de 4 consultas extra | Volver a correr el mismo comando con `--purgar` (no purga de nuevo lo ya purgado; si todo figura purgado dice "no queda nada por purgar") |

Qué hacer con el código 3, según la etapa en que se cortó:

| Etapa | Qué hacer |
|---|---|
| consulta | Volver a correr el mismo comando es seguro |
| subida de la lista | Volver a correr es seguro: puede quedar una lista sin usar en la historia, que no molesta |
| creación (historia, colección) | Antes de repetir, correr el mismo comando con `--sin-lanzar` |
| **lanzamiento** | **No volver a correr todavía.** Primero mirar en la historia de producción del servidor si apareció una invocación nueva. Si apareció, se anota en el registro antes de seguir; si no, se lanzaría dos veces |
| purga | Volver a correr es seguro |

---

## 4. Al terminar el piloto: revisar antes de seguir (N4)

N4 (23/11): el piloto se revisa **antes** de lanzar las demás tandas.

**Qué mirar:**

| Archivo | Qué tiene |
|---|---|
| `resultados/produccion_seo/tandas/piloto/informe.txt` | Resumen: cada corrida con servidor, intento e invocación; valores completados por el servidor (D3); purga; resultado |
| `resultados/produccion_seo/tandas/piloto/verificacion.tsv` | Una fila por corrida: resultado y detalle |
| `resultados/produccion_seo/tandas/piloto/metricas.tsv` | Pares (referencia, FastQC R1 y R2, entrada de STAR), % únicas, % multimapeo, % asignadas, % singletons. Sin umbrales (D4) |
| `resultados/produccion_seo/tandas/piloto/purga_pendiente.tsv` | Lo que se purgaría (con tamaños), sin haberlo borrado (D5-3) |
| `resultados/produccion_seo/registro_invocaciones.tsv` | Todas las invocaciones e intentos |
| `galaxy/referencia_produccion_<herramienta>.json` | Valores que completó el servidor la primera vez (R-b). Desde ahora, toda la producción tiene que coincidir con ellos |
| `TFM/datos_seo/muestras/<ERR>/` | Por corrida, los 9 archivos de D6 más `trabajos.json` y `origen.tsv` (lista de abajo) |

Los 9 archivos de D6 son: `log_descarga.txt`, `fastqc_forward.txt`, `fastqc_reverse.txt`, `star_log.txt`,
`star_genecounts.tab`, `star_quimericos.tsv`, `fc_conteos.tsv`, `fc_resumen.tsv` y `flagstat.txt`.

**Después de la revisión:**
**[HECHO el 30/11]** Purga del piloto corrida (13:03–13:13) y piloto dado por revisado (14:47). El informe dijo "66 de 70" y "HAY CORRIDAS CON FALLAS" porque el script consultó antes de que Galaxy terminara; los 4 restantes figuran purgados desde las 13:13:54 (comprobado en Galaxy, solo lectura).

1. **Decidir la purga** (pendiente del piloto). Si se aprueba, correr el mismo comando con `--purgar`. Retoma lo registrado, no relanza, anota la lista en `registro_purgas.tsv` y después purga. Incluye lo que quedó de los intentos fallidos en .org (D5-2).

```
python scripts/procesar_tandas.py --tanda piloto --datos ../datos_seo --purgar
```

2. Commit (lo hace el usuario).

---

## 5. Tandas siguientes (después de revisar el piloto)

**Reglas ya decididas:**
- **N1:** dos consolas, una por servidor, cada una con su tanda. El registro tiene un bloqueo para que los dos procesos no se pisen.
- **N2:** sin `--purgar`, una sola tanda por comando. Varias tandas seguidas en un mismo comando solo con `--purgar`, porque sin purga el temporal de .org se llena en unas 3 tandas. El script se detiene en la primera tanda que no queda completa.
- **D1:** un relanzamiento va al **otro** servidor. Una tanda de la consola de .eu puede crear invocaciones en .org, y al revés. Hasta 5 relanzamientos por corrida, alternando servidores.
- **D4:** sin umbrales de calidad. Las exclusiones se deciden después, en la exploración.

**[DECIDIDO el 26/11, 12:28] N4 modificada:** la **tanda_02 (.org)** se puede lanzar mientras el piloto termina en .eu, con tres condiciones: (1) primero `--sin-lanzar` y revisar lo que muestra; (2) **ninguna tanda con `--purgar` hasta terminar de revisar el piloto entero**, incluida su purga; (3) espacio de .org revisado (12:30: temporal 296,5 GB de 1,1 TB, 26 %; la tanda_02 necesita unos 250–320 GB, estimación). Las demás tandas siguen esperando la revisión del piloto.

**[30/11, 14:47] Piloto revisado:** las demás tandas ya se pueden lanzar y usar `--purgar` (cada lanzamiento sigue pidiendo permiso).

**[SUGERENCIA]** Orden dentro de cada servidor: el numérico del plan. El plan no fija un orden entre tandas de un mismo servidor.

| Consola .eu | Consola .org |
|---|---|
| tanda_01 (20) | tanda_02 (16) |
| tanda_03 (12) | tanda_04 (16) |
| tanda_05 (20) | tanda_06 (20) |
| tanda_07 (20) | tanda_08 (10) |

**Comandos para una tanda, en orden** (ejemplo con tanda_01; para otra, se cambia el nombre). Cada consola abre con la sección 0. Desde el 26/11 (I1) cada tanda se lanza como una invocación por par; `--sin-lanzar` lo muestra.

1. **[SUGERENCIA]** Revisión sin lanzar: solo lee Galaxy y muestra qué haría. Escribe `tandas/<tanda>/revision_sin_lanzar.txt`. Es la lección del 24/11: mirar primero el resultado real.

```
python scripts/procesar_tandas.py --tanda tanda_01 --sin-lanzar
```

2. Lanzar (o retomar), esperar, verificar y descargar:

```
python scripts/procesar_tandas.py --tanda tanda_01 --datos ../datos_seo
```

3. Purgar, si la tanda quedó completa y se aprueba:

```
python scripts/procesar_tandas.py --tanda tanda_01 --datos ../datos_seo --purgar
```

**Variante de N2: varias tandas seguidas con purga automática.** Solo si se decide que la purga ya no necesita revisión tanda por tanda **[SIN DECIDIR]**:

```
python scripts/procesar_tandas.py --tanda tanda_03 tanda_05 tanda_07 --datos ../datos_seo --purgar
```

---

**[30/11] Cambio T1–T5 en `procesar_tandas.py`:** el **límite de tiempo del clúster** se relanza solo, como las otras fallas de servidor (D1); la purga espera a Galaxy y una purga incompleta sale con código 4. Pasos, uno por línea, en la consola:

```
python scripts/pruebas/probar_procesar_tandas_etapa2.py
```

```
python scripts/pruebas/probar_procesar_tandas.py
```

Se espera 70 OK y 33 OK. Después, el piloto otra vez con `--purgar` (no purga nada nuevo; reescribe su informe con el resultado correcto):

```
python scripts/procesar_tandas.py --tanda piloto --datos ../datos_seo --purgar
```

Y, con permiso, la tanda_02 (sin `--relanzar-descarga`: relanzaría sus 6 corridas de a una en .eu, intento 3):

```
python scripts/procesar_tandas.py --tanda tanda_02 --sin-lanzar
```

```
python scripts/procesar_tandas.py --tanda tanda_02 --datos ../datos_seo
```

---

## 6. Lo que todavía no se puede correr

- **lote_2011 (5 pares, .eu):** espera el modo `--prueba-descarga` (D8: prueba de las 5 originales ERR062334–338 y, si una falla, su resubida). N6 está decidida desde el 24/11 (la cantidad de pares sale del log de fasterq-dump), pero **el modo todavía no está escrito**. Además está **[SIN DECIDIR]** el punto (ii) del 23/11: qué carpeta lleva una corrida cuando lo que se descarga es la resubida (`ERR062334` o `ERR318891`). Hasta entonces, el script no lanza esa tanda. Los comandos se agregan a esta guía cuando el modo exista.
- **tanda_09_opcional (10 corridas sin par: 9 de la serie C y 1 de la S, .org):** **[SIN DECIDIR]** si se corre.
- **Si falla el trabajo de fasterq-dump de una tanda** (uno solo para todas sus corridas): el script se detiene (código 2). Cómo relanzarlo es el punto (i) del 23/11, **[SIN DECIDIR]**. **[26/11, 22:47] Decidido: opción c**, relanzar sus corridas partidas en invocaciones chicas (una por par) en el mismo servidor; hace falta modificar el script antes (detalles sin decidir). **La tanda_02 falló así el 26/11 (13:48, "Disk quota exceeded" en .org).** **[26/11, 22:55] Script modificado (I1–I6):** desde ahora **toda tanda se lanza como una invocación por par**; si falla una descarga, las corridas quedan "DESCARGA FALLIDA" y se relanzan por par **solo** con la opción `--relanzar-descarga` (mismo servidor si la invocación fallida era la tanda entera; el otro si ya era de un par). Para retomar la tanda_02, después de correr las pruebas:

```
python scripts/pruebas/probar_procesar_tandas_etapa2.py
```

```
python scripts/pruebas/probar_procesar_tandas.py
```

```
python scripts/procesar_tandas.py --tanda tanda_02 --sin-lanzar
```

```
python scripts/procesar_tandas.py --tanda tanda_02 --datos ../datos_seo --relanzar-descarga
```

---

## 7. Después de todas las tandas

- **Unión de las salidas de Seo (D9):** un script aparte, **todavía no escrito**. Se escribe cuando terminen las primeras tandas, con una comparación punto por punto previa. Produce:
  - matriz de STAR GeneCounts (principal);
  - matriz de featureCounts (sensibilidad);
  - resumen de STAR con el formato del GDC;
  - diseño.
  Puede correrse con la producción a medias.
- Commits del usuario después de cada tanda o grupo de tandas.

---

## 8. Seguimiento con Claude

- Pegarle a Claude las líneas de la consola, como el 26/11. Claude las compara con `registro_invocaciones.tsv`.
- Si hace falta, Claude revisa Galaxy **solo leyendo**, siempre con permiso.
- Lanzar, relanzar a mano y purgar lo hace el script, desde la consola del usuario, después de acordarlo.
- Plazo del TFM: 15/12/2026.

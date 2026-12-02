# Estado de la producción de Seo en Galaxy (archivo de seguimiento)

Archivo temporal, pedido por el usuario el 2026-11-30 (15:10), para saber de un vistazo en qué
quedaron las corridas. Se actualiza a mano en cada paso; **los números salen de
`resultados/produccion_seo/registro_invocaciones.tsv` y de los informes de cada tanda**. Lo que no
sale de un archivo está marcado. Cuando la producción termine, se borra (lo permanente queda en la
bitácora y en `guia_corridas_galaxy.md`).

**Última actualización: 2026-12-02, 19:30.**

## Resumen

- Corridas verificadas y descargadas en `datos_seo/muestras/`: **58 de 164** (reusadas 6, piloto 4,
  tanda_01 20, tanda_02 16, tanda_03 12), más las de la tanda_04 que terminaron en .org (sin contar: la
  tanda no terminó). Las 164 son 154 de los 77 pares + 10 tumores sin par (tanda opcional).
- Script: `procesar_tandas.py` con el cambio T1–T5 del 30/11 (límite de tiempo del clúster = falla de
  servidor; la purga espera a Galaxy; código 4 = purga incompleta). Pruebas del usuario: 70 OK y 33 OK.
- Purga: permitida en todas las tandas desde el 30/11, 14:47 (piloto revisado, N4 cumplida).
- Espacio (30/11): .org temporal 309,5 GB de 1,1 TB (28/11); .eu permanente 33,0 GB de 268,4 GB,
  temporal 2,2 TB casi sin uso.

## Por tanda

| Tanda | Servidor | Corridas | Estado | Purga | Qué falta |
|---|---|---|---|---|---|
| reusadas | .org y .eu | 6 | **hecha** (24/11) | no corresponde (D7) | — |
| piloto | .org (3 relanzadas en .eu) | 4 | **hecha y revisada** (30/11) | **hecha** (70 de 70; 30/11 15:13: "no queda nada por purgar") | — (informe reescrito: 4 verificadas, código 0) |
| tanda_01 | .eu | 20 | **hecha**: 20 de 20 verificadas y descargadas, intento 1, sin relanzamientos (informe 30/11, 23:11) | **hecha** (01/12): 160 de 160 datasets, 399,9 GB | — |
| tanda_02 | .org (6 relanzadas en .eu) | 16 | **hecha**: 16 de 16 verificadas y descargadas (informe 30/11, 21:54) | **hecha** (30/11, 23:16): 224 de 224 datasets, 389,5 GB | — |
| tanda_03 | .eu | 12 | **hecha**: 12 de 12 verificadas y descargadas, intento 1, sin relanzamientos (informe 01/12, 22:11) | **hecha** (02/12, 19:08: 96 de 96 datasets, 252,7 GB; informe: 12 de 12 verificadas, R-b igual en los 7 pasos) | — |
| tanda_04 | .org (relanzamientos en .eu) | 16 | **detenida** (01/12, 23:45): las 8 invocaciones de .org terminaron y se verificaron; al relanzar en .eu (D1) la primera corrida con falla de servidor (ERR164590), **la subida de la lista quedó "paused"** y el script se detuvo. Hipótesis sin comprobar: cuota de .eu llena (la consulta de Claude a la API de .eu fue bloqueada por el control de permisos de su entorno) | — | después de la purga de la tanda_03, volver a correr `--tanda tanda_04 --datos ../datos_seo` (retoma) |
| tanda_05 | .eu | 20 | sin lanzar | — | |
| tanda_06 | .org | 20 | sin lanzar | — | |
| tanda_07 | .eu | 20 | sin lanzar | — | |
| tanda_08 | .org | 10 | sin lanzar | — | |
| lote_2011 | .eu | 10 | **bloqueada** | — | escribir `--prueba-descarga` (D8) y decidir el punto (ii) (carpeta cuando se baja la resubida) |
| tanda_09_opcional | .org | 10 (sin par) | sin decidir si se corre | — | decisión E: solo si alcanza el tiempo |

## Próximos comandos (cada uno, con permiso)

1. ~~Consola 1: esperar el final del piloto~~ **hecho (15:13)**.
2. ~~Consola 1: tanda_01 --sin-lanzar~~ **hecho (19:21)**.
3. ~~Consola 2: tanda_02 --sin-lanzar~~ **hecho (19:22)**.
4. **Lanzados (19:25), sin `--purgar`:**
   - consola 1: `python scripts/procesar_tandas.py --tanda tanda_01 --datos ../datos_seo`
   - consola 2: `python scripts/procesar_tandas.py --tanda tanda_02 --datos ../datos_seo`

5. ~~Consola 2: tanda_02 con `--purgar`~~ **hecho (30/11, 23:16)**; consola 1: tanda_01 **terminada** (30/11, 23:11).
6. ~~Consola 1: tanda_01 con `--purgar`~~ **hecho (01/12)**; ~~consola 2: tanda_04 `--sin-lanzar`~~ **hecho (01/12, 12:48)**.
7. ~~tanda_03 y tanda_04 lanzadas~~ (01/12). **8. Siguiente:** ~~consola 1, purga de la tanda_03~~ **hecha (02/12, 19:08)**; ahora, consola 2: `python scripts/procesar_tandas.py --tanda tanda_04 --datos ../datos_seo`; luego tandas 05–08 (`--sin-lanzar` primero). (Texto anterior del punto 7:) consola 2: `python scripts/procesar_tandas.py --tanda tanda_04 --datos ../datos_seo`; consola 1: `python scripts/procesar_tandas.py --tanda tanda_03 --datos ../datos_seo` (`--sin-lanzar` revisado a las 17:55).

## Invocaciones registradas (del informe de la tanda_02, 30/11)

| Tanda | Servidor | Invocaciones |
|---|---|---|
| reusadas | .org / .eu | 1 / 1 |
| piloto | .org / .eu | 1 / 3 |
| tanda_01 | .eu | 10 (por par, intento 1) |
| tanda_02 | .org / .eu | 9 (1 fallida en la descarga + 8 por par) / 6 (relanzamientos, intento 3) |

## Pendientes ligados a la producción (no bloquean las tandas 01–08)

- Script de unión de las salidas (D9): se escribe cuando terminen las primeras tandas.
- `--prueba-descarga` y lote_2011 (D8, punto ii).
- Commit del usuario: el último es `9f4c243` (01/12, 20:22); falta uno con el script 4 (partes 2 y 3), el YAML de tipos, las tandas 03–04 y los registros del 02/12.
- Por qué los tumores tienen más singletons (se ve con los 77 pares, en la exploración).

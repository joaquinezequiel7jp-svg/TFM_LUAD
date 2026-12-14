#!/usr/bin/env python3
"""
Producción de Seo en Galaxy (usegalaxy.org y usegalaxy.eu). Reescritura del 2026-11-23 según
las decisiones D1–D9 (documentacion/diseno_analisis.md §1, "procesar_tandas.py (reescritura)").
La versión del 21/10 (un servidor, HISAT2, MultiQC) queda en el historial de git.

ETAPA 1 (23/11): partes comunes + modo --reusadas.
ETAPA 2 (23/11, comparación de 14 puntos y N1–N6 aprobadas): --preparar-historias y modo de tandas.
Falta --prueba-descarga (D8): se escribe cuando se vea el log real de fasterq-dump (N6).
CORRECCIONES (24/11, aprobadas por el usuario después del control del proyecto; comprobadas contra la
API real de usegalaxy.org): (1) la invocación termina en "completed" (Galaxy 26), no solo en
"scheduled": --reusadas había quedado esperando para siempre; (2) el mensaje de la falla del servidor
está en el misc_info del dataset de salida, no en el trabajo; (3) el trabajo del aplanado se toma del
paso de la invocación (el FASTQ aplanado figura creado por fasterq-dump); (4) la versión de cada paso
sale del tool_id (la API no devuelve tool_version).
CONEXIÓN (24/11, P1–P4 aprobados por el usuario después de que el piloto quedara colgado ~1 h en una
consulta a usegalaxy.org que nunca respondió; sin plazo, Ctrl+C no lo cortaba en Windows):
  P1 plazo máximo de 300 s sin recibir datos y P2 reintentos solo de consultas (GET): en conectar()
     de importar_workflows.py.
  P3 los pedidos que crean o borran algo (subir la lista, lanzar, purgar) nunca se reintentan solos:
     si falla la comunicación, el script se detiene (código 3) diciendo en qué etapa estaba y qué hacer;
     si estaba lanzando, NO volver a correr antes de comprobar en Galaxy si la invocación se creó.
  P4 una línea con la hora en cada etapa (conectando, historia, almacenamiento, GTF, subida de la
     lista, verificación, lanzamiento, espera, verificación y descarga, purga).

Modo --preparar-historias (N3; paso aparte, con su propio permiso): en cada servidor, la historia
"TFM LUAD Seo - produccion (org|eu)" (D2: nombre exacto; si hay dos, se detiene; la crea si no
existe) con almacenamiento preferido permanente (corral4 / files38), y su GTF de GENCODE v36 subido
por URL pidiendo la descompresión; si no pesa 1 383 072 363 bytes, se detiene (el 20/11 un primer
intento quedó sin descomprimir). Salida: resultados/produccion_seo/historias_produccion.{tsv,txt}.

Modo de tandas (--tanda T [T ...]):
  1. Corridas: las de la tanda en el plan; todas "listo" (u "opcional"), con pares de referencia y
     con la corrida a descargar igual a la del diseño; la lista del disco (listas/<tanda>__<srv>.txt)
     tiene que decir exactamente esas corridas. Si no, se detiene antes de subir nada.
  2. Antes de lanzar: historia de producción (una, preferido permanente), GTF del tamaño correcto
     (D2) y workflow principal importado sin cambios desde la importación.
  3. (26/11, I1–I3) Lanza UNA INVOCACIÓN POR PAR (las corridas se agrupan por el paciente del plan,
     en el orden de la lista; una corrida sin par va sola). Para cada una: sube su lista con fines de
     línea de Linux (las del disco tienen los de Windows), la vuelve a bajar y comprueba que dice
     exactamente esas corridas, sin retorno de carro; lanza (intermedios al temporal, salidas
     marcadas al permanente) y anota en el registro, con bloqueo (N1).
  4. Espera y verifica cada corrida: trabajos ok y salidas no vacías; D3 (herramienta y versión;
     R-a, R-b, R-c) en los 7 pasos (descarga y aplanado, una vez por invocación); descarga completa
     (FastQC R1 y R2 y entrada de STAR iguales a los pares de referencia, D8); formato de cada archivo.
     Descarga a <datos>/muestras/<ERR>/ (D6): los 9 archivos de D6 más trabajos.json y origen.tsv
     (desde el 07/12, 20:05, sin star_quimericos.tsv: queda en Galaxy, ver NO_DESCARGAR);
     el log de fasterq-dump es uno por invocación (se baja una vez y se copia a cada carpeta del par).
  (10/12, decisión del usuario "b)": .eu con la cuota trabada) --servidor org|eu lanza una tanda en otro servidor que el
     del plan (misma lista; workflow y parámetros iguales en los dos servidores). Solo con una tanda y si la tanda no tiene
     invocaciones registradas en otro servidor; el registro anota el motivo "servidor cambiado con --servidor (plan: X)".
  5. Falla de servidor (decisión F: error con el mensaje del servidor remoto, o "ok" con salida
     vacía, incluido un FASTQ vacío; 30/11, T1: error por el límite de tiempo del clúster, "ran longer
     than the maximum allowed job run time" / "DUE TO TIME LIMIT"): invocación nueva con una lista de esa sola corrida en el otro
     servidor (D1), hasta 5 relanzamientos alternando servidores. Cualquier otra falla detiene y
     avisa, sin relanzar.
  5b (26/11, punto i = opción c, I1–I6) Falla de la DESCARGA (el trabajo de fasterq-dump, uno por
     invocación, en error; la invocación puede quedar "failed", como la tanda_02 el 26/11 con
     "Disk quota exceeded" en .org): sus corridas quedan "DESCARGA FALLIDA" y el script no relanza
     nada solo (I4). Con --relanzar-descarga, las relanza en invocaciones de un par cada una (I2;
     una corrida sin par va sola, I3): en el mismo servidor si la invocación fallida era más grande
     que el par (el caso de la tanda entera), en el otro servidor si ya era de ese par (I5); hasta
     6 intentos por corrida.
  6. Purga (D5), solo si todas las corridas pasaron: todo lo que produjo cada invocación de la tanda
     y no es salida marcada (por la procedencia, sin nombres escritos a mano; nunca la lista ni el
     GTF; las salidas de un intento fallido sí). Sin --purgar, lo lista en purga_pendiente.tsv; con
     --purgar, lo anota en registro_purgas.tsv y después lo purga. (30/11, T3) Galaxy purga en
     segundo plano: si alguno todavía no figura purgado, vuelve a consultar (solo lectura) hasta 4
     veces cada 30 s. (T4) Si las corridas están ok pero la purga queda incompleta, el resultado lo
     dice aparte ("PURGA INCOMPLETA") y el código de salida es 4 (no 1).
  7. Métricas por corrida en metricas.tsv, sin umbrales (D4). Salidas en
     resultados/produccion_seo/tandas/<tanda>/ (informe.txt, verificacion.tsv, metricas.tsv).
  Varias tandas en un comando solo con --purgar (N2); se detiene en la primera incompleta.
  Volver a correr el mismo comando retoma lo registrado (no lanza de nuevo lo registrado; si un
  lanzamiento quedó a medias, lanza solo los pares que no figuran en el registro).

Modo --reusadas (D7): completa las 6 corridas reusadas de la comparación de recortes con las
dos salidas de la producción que les faltan (featureCounts con Singleton y flagstat), corriendo
el workflow LUAD_Seo_produccion_desde_BAM_v1 sobre sus BAM.
  1. Corridas: las de resumen_por_muestra.tsv (rama T0, estado completo); tienen que ser
     exactamente las de la tanda "reusadas" de plan_produccion.tsv.
  2. BAM: el de cada trabajo de STAR "a usar" (ninguno escrito a mano); el trabajo tiene que
     estar "ok", con la herramienta del workflow de producción y los parámetros de STAR de la
     referencia (R-c); el BAM, "ok", no borrado y no vacío. Si no, se detiene.
  3. En cada servidor, la historia de sus BAM (tiene que ser una sola) y su GTF de GENCODE v36
     (nombre con "gencode.v36", estado ok, no borrado, 1 383 072 363 bytes).
  3b (aprobado el 23/11) Descarga completa, igual que el resto de la producción: los pares del
     FastQC de la etapa 1 (R1 y R2, "Total Sequences") tienen que ser iguales a la referencia
     del plan (pares_referencia: NCBI; si no, ENA, declarado). Si no, se detiene.
  3c (aprobado el 23/11) Log de la descarga por la procedencia: desde el trabajo de STAR, hacia
     atrás por las entradas (salvo el GTF), hasta el trabajo de fasterq-dump; si su log existe
     se baja (uno por trabajo; en .org es uno para las 12 corridas de la etapa 1) y se copia a
     cada carpeta; si fue purgado o no se encuentra, "NO DISPONIBLE" con el motivo.
  4. Lanza (o retoma, si ya figura en el registro) una invocación por servidor: colección con
     los BAM (cada elemento con su ERR) + GTF; intermedios al temporal y salidas al permanente.
  5. Espera, verifica cada corrida (D3: herramienta y versión; R-a, R-b, R-c; estado ok;
     salidas no vacías y con el formato esperado) y descarga (D6) a <datos>/muestras/<ERR>/:
     fc_conteos.tsv, fc_resumen.tsv, flagstat.txt, star_quimericos.tsv (del STAR reusado),
     log_descarga.txt (3c), copia de star_log.txt y star_genecounts.tab (comparación) y de
     fastqc_forward.txt / fastqc_reverse.txt (etapa 1), con origen.tsv (origen y sha256) y
     trabajos.json.
  6. Control D7: donde existe el featureCounts con Singleton del 21/11, los conteos nuevos
     tienen que ser idénticos gen por gen.
  Sin purga (D7). Sin relanzamiento automático: el BAM existe en un solo servidor, así que
  la regla D1 (relanzar en el otro servidor) no se puede aplicar; ante cualquier falla se
  detiene y avisa.

Reglas de parámetros (D3), para cada trabajo:
  R-a  cada valor que fija el .ga tiene que estar igual en el trabajo;
  R-b  lo que completó el servidor (no está en el .ga) tiene que ser igual en todos los
       trabajos de esa herramienta en toda la producción; el primero queda guardado en
       galaxy/referencia_produccion_<herramienta>.json;
  R-c  STAR y featureCounts, además, iguales a sus trabajos de referencia validados.
  Se ignoran solo las referencias a datasets (como verificar_galaxy_recortes.py).

Claves de API: GALAXY_API_KEY (.org) y GALAXY_API_KEY_EU (.eu) en el entorno tfm_luad.

Uso (desde la carpeta TFM_LUAD; una sola línea):
  python scripts/procesar_tandas.py --reusadas --sin-lanzar
      lee Galaxy y muestra qué lanzaría (BAM, historias, GTF); no cambia nada.
  python scripts/procesar_tandas.py --reusadas --datos ../datos_seo
      lanza (o retoma), espera, verifica y descarga.
  python scripts/procesar_tandas.py --preparar-historias --sin-lanzar
  python scripts/procesar_tandas.py --preparar-historias
  python scripts/procesar_tandas.py --tanda piloto --sin-lanzar
  python scripts/procesar_tandas.py --tanda piloto --datos ../datos_seo
  python scripts/procesar_tandas.py --tanda piloto --datos ../datos_seo --purgar
  python scripts/procesar_tandas.py --tanda tanda_02 --datos ../datos_seo --relanzar-descarga
      (26/11) relanza por par las corridas cuya descarga falló.
Pruebas: python scripts/pruebas/probar_procesar_tandas.py (etapa 1)
         python scripts/pruebas/probar_procesar_tandas_etapa2.py (etapa 2)
"""
import argparse
import contextlib
import csv
import datetime
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verificar_galaxy_recortes as vgr  # noqa: E402  (_parametros, _diferencias)
import importar_workflows as iw          # noqa: E402  (conectar)

# ----------------------------------------------------------------------------- constantes
ALMACENES = {  # decisiones A y D2: intermedios al temporal, salidas marcadas al permanente
    "org": {"temporal": "corral4-scratch", "permanente": "corral4"},
    "eu": {"temporal": "s3_scratch_netapp01", "permanente": "files38"},
}
GTF_BYTES = 1383072363                       # GENCODE v36 descomprimido (20/11)
GA_PRINCIPAL = Path("galaxy/workflows/LUAD_Seo_produccion_v1.ga")
GA_DESDE_BAM = Path("galaxy/workflows/LUAD_Seo_produccion_desde_BAM_v1.ga")
REGISTRO_WF = Path("galaxy/workflows_importados.tsv")
RESUMEN_COMPARACION = Path("resultados/comparacion_recortes/verificacion/resumen_por_muestra.tsv")
PLAN = Path("resultados/produccion_seo/plan_produccion.tsv")
SALIDAS_COMPARACION = Path("resultados/comparacion_recortes/salidas_galaxy")
FASTQC_ETAPA1 = Path("resultados/etapa1/fastqc_crudas/hid_150")
REF_STAR = Path("galaxy/parametros_referencia_STAR_T0_ERR164568_org.json")
REF_FC = SALIDAS_COMPARACION / "T0_ERR164568" / "fc_singleton_job.json"
CARPETA_REF = Path("galaxy")
REGISTRO = Path("resultados/produccion_seo/registro_invocaciones.tsv")
CAMPOS_REGISTRO = ["fecha", "modo", "tanda", "servidor", "historia", "workflow", "workflow_id", "sha256_ga",
                   "invocacion", "corridas", "intento", "motivo"]
TERMINALES = {"ok", "error", "deleted", "deleting", "failed", "paused", "skipped"}
# estados de la invocación: Galaxy 26 marca "completed" cuando todo terminó (comprobado el 24/11 en .org:
# la invocación de --reusadas quedó "completed" y el script esperaba "scheduled"); versiones anteriores, "scheduled"
INV_TERMINADA = {"scheduled", "completed"}
INV_FALLIDA = {"failed", "cancelled", "cancelling"}
MENSAJE_SERVIDOR = "Remote job server indicated a problem"   # falla de servidor (decisión F)
# (30/11, T1, amplía F) límite de tiempo del clúster: el mensaje de Galaxy en el misc_info de las salidas y el de
# SLURM en el stderr (forma real: STAR de ERR164573 y FastQC de ERR164574, tanda_02 en .org, 28/11)
MENSAJES_TIEMPO = ("ran longer than the maximum allowed job run time", "DUE TO TIME LIMIT")
ESPERAS_PURGA, PAUSA_PURGA = 4, 30     # (30/11, T3) consultas extra, solo lectura, si Galaxy todavía no marca la purga
# claves internas o de entradas: las mismas que ignora verificar_galaxy_recortes.py, más las del .ga
IGNORAR_GA = {"__page__", "__rerun_remap_job_id__"} | set(vgr.CLAVES_IGNORADAS)
LINEAS_FC = 60661                            # encabezado + 60 660 genes de GENCODE v36
LINEAS_GENECOUNTS = 60664                    # 4 filas N_* + 60 660 genes (ReadsPerGene de STAR)
# etapa 2 (aprobada el 23/11: comparación de 14 puntos y N1–N6)
NOMBRE_HISTORIA = "TFM LUAD Seo - produccion ({})"   # D2
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz"
GTF_NOMBRE = "gencode.v36.annotation.gtf"
LISTAS = Path("resultados/produccion_seo/listas")
SALIDA_PROD = Path("resultados/produccion_seo")
SALIDA_TANDAS = Path("resultados/produccion_seo/tandas")
REGISTRO_PURGAS = Path("resultados/produccion_seo/registro_purgas.tsv")
CAMPOS_PURGA = ["fecha", "tanda", "servidor", "historia", "invocacion", "dataset", "nombre", "bytes", "trabajo",
                "herramienta", "salida"]
ESTADOS_LANZABLES = {"listo", "opcional"}    # estado de la corrida en el plan
OTRO = {"org": "eu", "eu": "org"}
MAX_INTENTOS = 6                             # D1: el intento original + hasta 5 relanzamientos
POR_CORRIDA = ("star_log", "star_genecounts", "star_quimericos", "fc_conteos", "fc_resumen", "flagstat")
ARCHIVO = {"fastqc_forward": "fastqc_forward.txt", "fastqc_reverse": "fastqc_reverse.txt", "star_log": "star_log.txt",
           "star_genecounts": "star_genecounts.tab", "star_quimericos": "star_quimericos.tsv",
           "fc_conteos": "fc_conteos.tsv", "fc_resumen": "fc_resumen.tsv", "flagstat": "flagstat.txt"}
# (2026-12-07, 20:05, decisión del usuario, opción b) salidas que NO se descargan en el modo de tandas:
# las uniones quiméricas de STAR (~40 MB por corrida; desde usegalaxy.org bajaban a 15-20 KB/s, ~38 min
# por corrida). Quedan en Galaxy como salida marcada (almacenamiento permanente; la purga no las toca) para
# la extensión opcional de fusiones (STAR-Fusion; decisión D del 21/11). origen.tsv dice dónde quedaron.
NO_DESCARGAR = {"star_quimericos"}


class Detener(Exception):
    """Falla que detiene el script con un mensaje claro."""


def ahora():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M")


# P3/P4 (24/11): etapa en curso, para el aviso de avance y para el mensaje si falla la comunicación
ETAPA = {"texto": "inicio", "tipo": "consulta"}
QUE_HACER = {
    "consulta": "volver a correr el mismo comando es seguro: solo se estaba leyendo Galaxy y el script retoma "
                "desde el registro.",
    "subida": "puede haber quedado en la historia una lista subida sin usar; no molesta. Volver a correr el mismo "
              "comando es seguro (sube otra).",
    "creacion": "Galaxy pudo haber creado lo que se estaba pidiendo. Antes de repetir, correr el mismo comando con "
                "--sin-lanzar para ver qué hay.",
    "lanzamiento": "NO volver a correr todavía: Galaxy pudo haber creado la invocación sin que quedara en el registro "
                   "(se lanzaría dos veces). Primero comprobar en la historia de producción si hay una invocación nueva "
                   "del workflow; si la hay, se anota en el registro antes de seguir.",
    "purga": "volver a correr es seguro: purgar lo que ya está purgado no cambia nada.",
}


def etapa(texto, tipo="consulta"):
    """P4: muestra la etapa con la hora; P3: la recuerda por si falla la comunicación."""
    ETAPA.update(texto=texto, tipo=tipo)
    print(f"  {ahora()} {texto}", flush=True)


def es_falla_comunicacion(e):
    """P3: plazo vencido, conexión cortada o respuesta de error de Galaxy (requests o BioBlend)."""
    import requests
    return isinstance(e, (requests.exceptions.RequestException, TimeoutError, ConnectionError)) or \
        (type(e).__name__ == "ConnectionError" and type(e).__module__.split(".")[0] == "bioblend")


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def leer_tsv(p):
    if not Path(p).exists():
        raise Detener(f"no existe {p}")
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def escribir_tsv(p, filas, campos):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(filas)


def anotar(p, fila, campos):
    nuevo = not Path(p).exists()
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        if nuevo:
            w.writeheader()
        w.writerow(fila)


@contextlib.contextmanager
def bloqueo(p, espera=120):
    """N1: dos consolas (una por servidor) escriben el mismo registro; solo una a la vez.
    Crea <archivo>.lock en exclusiva; si otro proceso lo tiene, espera hasta 'espera' segundos."""
    lock = Path(str(p) + ".lock")
    lock.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(max(int(espera), 1)):
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            time.sleep(1)
            continue
        os.write(fd, f"proceso {os.getpid()} desde {ahora()}\n".encode("utf-8"))
        os.close(fd)
        break
    else:
        raise Detener(f"{lock} existe hace más de {espera} s: si no hay otro procesar_tandas.py corriendo, borrarlo a mano")
    try:
        yield
    finally:
        lock.unlink(missing_ok=True)


def anotar_seguro(p, filas, campos):
    """Agrega una o varias filas al registro bajo el bloqueo (N1)."""
    with bloqueo(p):
        for fila in (filas if isinstance(filas, list) else [filas]):
            anotar(p, fila, campos)


# ----------------------------------------------------------------------------- parámetros (D3)
def aplanar(x, ruta=""):
    """Dict anidado -> {'a|b': valor}. Las referencias a datasets ('<dataset>') se omiten."""
    out = {}
    if isinstance(x, dict):
        for k, v in x.items():
            out.update(aplanar(v, f"{ruta}{k}|"))
    elif x != "<dataset>":
        out[ruta.rstrip("|")] = x
    return out


def _normal(v):
    """Mismo valor escrito distinto en el .ga y en el trabajo ("10" y 10; "false" y False; None y "")."""
    if isinstance(v, str):
        if v == "":
            return ""
        try:
            v = json.loads(v)
        except (ValueError, TypeError):
            return v
    if v is None:
        return ""
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return float(v)
    return v


def params_ga(paso):
    """Parámetros que fija el .ga (sin marcadores de entradas conectadas ni claves internas)."""
    e = paso.get("tool_state") or {}
    e = json.loads(e) if isinstance(e, str) else dict(e)

    def limpiar(x):
        if isinstance(x, dict):
            if x.get("__class__") in ("ConnectedValue", "RuntimeValue"):
                return "<dataset>"
            return {k: limpiar(v) for k, v in x.items() if k not in IGNORAR_GA}
        return x
    return {k: _normal(v) for k, v in aplanar(limpiar(e)).items()}


def params_job(job):
    return {k: _normal(v) for k, v in aplanar(vgr._parametros(job)).items() if k.split("|")[-1] not in IGNORAR_GA}


def regla_a(ga, job):
    """Valores del .ga distintos (o ausentes) en el trabajo."""
    return [f"{k}: .ga {v!r} / trabajo {job.get(k, '(falta)')!r}" for k, v in sorted(ga.items())
            if k not in job or job[k] != v]


def completados(ga, job):
    return {k: v for k, v in sorted(job.items()) if k not in ga}


def regla_b(herramienta, comp, origen, carpeta=CARPETA_REF):
    """Compara lo completado por el servidor con la referencia de la producción; la crea si no existe."""
    p = Path(carpeta) / f"referencia_produccion_{herramienta}.json"
    with bloqueo(p):                        # N1: las dos consolas pueden llegar a la vez al primer trabajo
        if not p.exists():
            p.parent.mkdir(parents=True, exist_ok=True)
            with open(p, "w", encoding="utf-8", newline="\n") as f:
                json.dump({"creada": ahora(), "origen": origen, "completados": comp}, f, indent=1, sort_keys=True)
            return [], f"referencia creada ({p.name}: {len(comp)} valor(es))"
    ref = json.loads(p.read_text(encoding="utf-8"))["completados"]
    dif = [f"{k}: referencia {ref.get(k, '(falta)')!r} / trabajo {comp.get(k, '(falta)')!r}"
           for k in sorted(set(ref) | set(comp)) if ref.get(k) != comp.get(k)]
    return dif, f"igual a {p.name}"


def regla_c(job, ref_job):
    return vgr._diferencias(vgr._parametros(ref_job), vgr._parametros(job))


def herramienta_de(tool_id):
    partes = (tool_id or "").split("/")
    return partes[-2] if len(partes) >= 2 else (tool_id or "").strip("_").lower()   # __FLATTEN__ -> flatten


def reglas_trabajo(job, paso, etq, origen, carpeta_ref, ref_job=None, nombre_ref=""):
    """D3 sobre un trabajo: herramienta y versión del .ga, R-a, R-b y (si hay referencia) R-c."""
    problemas, avisos = [], []
    if job.get("tool_id") != paso["tool_id"]:
        problemas.append(f"{etq}: herramienta {job.get('tool_id')} en lugar de {paso['tool_id']}")
    ga, pj = params_ga(paso), params_job(job)
    dif_a = regla_a(ga, pj)
    if dif_a:
        problemas.append(f"{etq}: R-a: {dif_a}")
    else:
        dif_b, nota = regla_b(herramienta_de(paso["tool_id"]), completados(ga, pj), origen, carpeta_ref)
        if dif_b:
            problemas.append(f"{etq}: R-b: {dif_b}")
        else:
            avisos.append(f"{etq}: R-b {nota}")
    if ref_job is not None:
        dif_c = regla_c(job, ref_job)
        if dif_c:
            problemas.append(f"{etq}: R-c ({nombre_ref}): {dif_c}")
    return problemas, avisos


def pasos_ga(ruta):
    ga = json.loads(Path(ruta).read_text(encoding="utf-8"))
    return ga, {s.get("label"): s for s in ga["steps"].values()}


def workflow_registrado(servidor, ga_path, registro=REGISTRO_WF):
    ga = json.loads(Path(ga_path).read_text(encoding="utf-8"))
    filas = [f for f in leer_tsv(registro) if f["servidor"] == servidor and f["workflow"] == ga["name"]]
    if not filas:
        raise Detener(f"{ga['name']} no figura importado en {servidor} ({registro})")
    if filas[-1]["sha256_ga"] != sha256(ga_path):
        raise Detener(f"{ga_path} cambió desde que se importó en {servidor}: volver a importar y controlar")
    return filas[-1]["workflow_id"], filas[-1]["sha256_ga"]


# ----------------------------------------------------------------------------- Galaxy
def version_de(tool_id):
    """La API no devuelve tool_version en el trabajo (24/11); la versión está al final del tool_id."""
    return tool_id.split("/")[-1] if tool_id and "/" in tool_id else ""


def es_falla_servidor(job, salidas):
    """Las fallas de servidor de la decisión F (dos) y de T1 (30/11, límite de tiempo del clúster).
    'salidas': los datasets de salida del trabajo. El mensaje del servidor remoto está en el misc_info
    del dataset de salida, no en el trabajo (comprobado el 24/11 en dos STAR de .org que fallaron así el
    9 y el 11/11); el del límite de tiempo, en el misc_info de las salidas y en el stderr (SLURM)."""
    texto = " ".join(str(job.get(k) or "") for k in ("stderr", "job_stderr", "tool_stderr", "info", "job_messages"))
    texto += " " + " ".join(str(d.get("misc_info") or "") for d in salidas)
    if job.get("state") == "error" and MENSAJE_SERVIDOR in texto:
        return "error del servidor remoto"
    if job.get("state") == "error" and any(m in texto for m in MENSAJES_TIEMPO):
        return "límite de tiempo del clúster"
    tam = [d.get("file_size") or 0 for d in salidas]
    if job.get("state") == "ok" and tam and min(tam) == 0:
        return "ok con salidas vacías"
    return ""


def buscar_gtf(gi, historia):
    cands = []
    for c in gi.histories.show_history(historia, contents=True, deleted=False):
        if c.get("history_content_type", "dataset") != "dataset" or "gencode.v36" not in (c.get("name") or "").lower():
            continue
        d = gi.datasets.show_dataset(c["id"])
        if d.get("state") == "ok" and not d.get("deleted") and not d.get("purged") and d.get("file_size") == GTF_BYTES:
            cands.append(d)
    if not cands:
        raise Detener(f"historia {historia}: no hay GTF de GENCODE v36 'ok' de {GTF_BYTES} bytes")
    return max(cands, key=lambda d: d.get("hid") or 0), len(cands)


def esperar(gi, inv_id, esperados, intervalo, dormir=time.sleep, avisar=print, atascada=None):
    """Espera a que la invocación termine. Con 'atascada' = n, también vuelve si n consultas seguidas
    muestran todos los trabajos terminados y alguno con error o en pausa (la invocación ya no avanza:
    por ejemplo, falló la descarga y los pasos siguientes no se pueden programar)."""
    quietas = 0
    while True:
        inv = gi.invocations.show_invocation(inv_id)
        jobs = gi.jobs.get_jobs(invocation_id=inv_id)
        estados = [j["state"] for j in jobs]
        if inv.get("state") in INV_FALLIDA:
            if descarga_fallida(jobs):      # 26/11: la descarga falló y los pasos siguientes no se programaron
                return inv
            raise Detener(f"invocación {inv_id} en estado {inv['state']}")
        terminados = bool(estados) and all(s in TERMINALES for s in estados)
        # "completed" (Galaxy 26) ya dice que todo terminó; con "scheduled" (versiones anteriores) los trabajos
        # pueden no estar creados todavía, así que además se exige la cantidad esperada
        if (inv.get("state") == "completed" and terminados) or \
                (inv.get("state") in INV_TERMINADA and len(jobs) >= esperados and terminados):
            return inv
        if atascada and estados and all(s in TERMINALES for s in estados) and \
                any(s in ("error", "failed", "paused") for s in estados):
            quietas += 1
            if quietas >= atascada:
                avisar(f"  {ahora()} invocación {inv_id}: no avanza ({inv.get('state')}; trabajos terminados con error o en pausa)")
                return inv
        else:
            quietas = 0
        avisar(f"  {ahora()} invocación {inv_id}: {inv.get('state')}; trabajos "
               + (", ".join(f"{s} {estados.count(s)}" for s in sorted(set(estados))) or "ninguno todavía"))
        dormir(intervalo)


def elementos(gi, hdca_id):
    col = gi.dataset_collections.show_dataset_collection(hdca_id)
    return {e["element_identifier"]: e["object"]["id"] for e in col["elements"]}


def lanzar(gi, wid, historia, entradas, servidor):
    """Invocación por la API: intermedios al temporal, salidas marcadas al permanente (D2)."""
    carga = {"history_id": historia, "inputs": entradas, "inputs_by": "step_index",
             "require_exact_tool_versions": True, "allow_tool_state_corrections": True,
             "use_cached_job": False,
             "preferred_intermediate_object_store_id": ALMACENES[servidor]["temporal"],
             "preferred_outputs_object_store_id": ALMACENES[servidor]["permanente"]}
    r = gi.make_post_request(f"{gi.url}/workflows/{wid}/invocations", payload=carga)
    r = r[0] if isinstance(r, list) else r
    return r["id"]


# ----------------------------------------------------------------------------- formatos
def control_formato(nombre, ruta):
    txt = Path(ruta).read_text(encoding="utf-8", errors="replace")
    if nombre == "fc_conteos":
        lin = txt.splitlines()
        if lin and lin[0].startswith("Geneid") and len(lin) == LINEAS_FC:
            return ""
        return f"esperaba encabezado Geneid y {LINEAS_FC - 1} genes; tiene {max(len(lin) - 1, 0)} filas"
    if nombre == "fc_resumen":
        return "" if "Assigned" in txt else "sin la fila Assigned"
    if nombre == "flagstat":
        return "" if "in total" in txt and "singletons" in txt else "sin las líneas 'in total' / 'singletons'"
    if nombre == "star_log":
        return "" if "Number of input reads" in txt else "sin 'Number of input reads'"
    if nombre == "star_genecounts":
        lin = txt.splitlines()
        n_n = sum(x.startswith("N_") for x in lin[:4])
        if n_n == 4 and len(lin) == LINEAS_GENECOUNTS:
            return ""
        return f"esperaba 4 filas N_* y {LINEAS_GENECOUNTS - 4} genes; tiene {n_n} N_* y {len(lin)} líneas"
    if nombre.startswith("fastqc_"):
        return "" if total_fastqc(ruta) else "sin 'Total Sequences'"
    return ""


def leer_conteos(ruta):
    out = {}
    for lin in Path(ruta).read_text(encoding="utf-8").splitlines()[1:]:
        g, c = lin.split("\t")[:2]
        out[g] = int(c)
    return out


# ----------------------------------------------------------------------------- modo --reusadas
def corridas_reusadas(resumen=RESUMEN_COMPARACION, plan=PLAN):
    reus = {}
    for f in leer_tsv(resumen):
        if f["rama"] == "T0" and f["estado"] == "completo":
            reus[f["muestra"]] = {"servidor": f["servidor_star"], "star_job": f["star_a_usar"].split(":")[-1]}
    filas_plan = {f["run"]: f for f in leer_tsv(plan) if f["tanda"] == "reusadas"}
    if not reus or set(reus) != set(filas_plan):
        raise Detener(f"las reusadas no coinciden: comparación {sorted(reus)} / plan {sorted(filas_plan)}")
    sin_ref = [e for e, f in filas_plan.items() if not f.get("pares_referencia")]
    if sin_ref:
        raise Detener(f"el plan no tiene pares de referencia para {sorted(sin_ref)}: regenerar el plan con la ficha "
                      "de NCBI de las 164 corridas (D8; armar_plan_produccion.py --descargar-ena con --diseno)")
    for e in reus:
        reus[e]["pares_referencia"] = filas_plan[e]["pares_referencia"]
        reus[e]["fuente_referencia"] = filas_plan[e].get("fuente_referencia", "")
    return reus


def total_fastqc(p):
    for lin in Path(p).read_text(encoding="utf-8", errors="replace").splitlines():
        if lin.startswith("Total Sequences"):
            return lin.split("\t")[1].strip()
    return ""


def control_descarga(err, d, fastqc_dir):
    """3b: pares de FastQC (R1 y R2) iguales a la referencia del plan. Devuelve (ok, texto)."""
    tot = {}
    for lado in ("forward", "reverse"):
        p = Path(fastqc_dir) / f"{err}_{lado}.txt"
        tot[lado] = total_fastqc(p) if p.exists() else "sin FastQC"
    ok = tot["forward"] == tot["reverse"] == d["pares_referencia"]
    return ok, (f"FastQC R1 {tot['forward']} / R2 {tot['reverse']} contra {d['pares_referencia']} "
                f"({d['fuente_referencia'] or 'fuente sin dato'})")


def buscar_log_descarga(gi, star_job, profundidad=6):
    """3c: sigue las entradas del STAR hacia atrás hasta el fasterq-dump. Devuelve (job o None, motivo)."""
    pendientes, vistos = [(io["id"], 0) for k, io in (star_job.get("inputs") or {}).items()
                          if io.get("src") == "hda" and "sjdb" not in k.lower() and "gtf" not in k.lower()], set()
    while pendientes:
        did, nivel = pendientes.pop(0)
        if did in vistos or nivel > profundidad:
            continue
        vistos.add(did)
        jid = gi.datasets.show_dataset(did).get("creating_job")
        if not jid:
            continue
        job = gi.jobs.show_job(jid, full_details=True)
        if "fasterq_dump" in (job.get("tool_id") or ""):
            return job, ""
        pendientes += [(io["id"], nivel + 1) for io in (job.get("inputs") or {}).values() if io.get("src") == "hda"]
    return None, "no se encontró el trabajo de fasterq-dump en la procedencia del STAR"


def estado_log(gi, job):
    """Dataset del log del fasterq-dump si se puede bajar; si no, (None, motivo)."""
    if job is None:
        return None, ""
    lid = ((job.get("outputs") or {}).get("log") or {}).get("id")
    if not lid:
        return None, f"el trabajo {job['id']} no tiene salida 'log'"
    d = gi.datasets.show_dataset(lid)
    if d.get("purged") or d.get("deleted") or d.get("state") != "ok":
        return None, f"log {lid} no disponible en Galaxy (estado {d.get('state')}, borrado {d.get('deleted')}, purgado {d.get('purged')})"
    return d, ""


def preparar_servidor(gi, servidor, corridas, ga_principal, ref_star):
    """Comprueba el STAR y el BAM de cada corrida; devuelve la historia y lo necesario de cada una."""
    _, pasos = pasos_ga(ga_principal)
    tool_star = pasos["STAR"]["tool_id"]
    info, historias, problemas = {}, set(), []
    for err, d in sorted(corridas.items()):
        job = gi.jobs.show_job(d["star_job"], full_details=True)
        if job.get("state") != "ok":
            problemas.append(f"{err}: STAR {d['star_job']} en estado {job.get('state')}")
            continue
        if job.get("tool_id") != tool_star:
            problemas.append(f"{err}: STAR con {job.get('tool_id')}, no {tool_star}")
        dif = regla_c(job, ref_star)
        if dif:
            problemas.append(f"{err}: STAR distinto de la referencia (R-c): {dif}")
        bam = gi.datasets.show_dataset(job["outputs"]["mapped_reads"]["id"])
        if bam.get("state") != "ok" or bam.get("deleted") or bam.get("purged") or not bam.get("file_size"):
            problemas.append(f"{err}: BAM {bam['id']} no usable (estado {bam.get('state')}, borrado {bam.get('deleted')}, "
                             f"purgado {bam.get('purged')}, {bam.get('file_size')} bytes)")
            continue
        historias.add(bam["history_id"])
        qui = ((job.get("outputs") or {}).get("chimeric_junctions") or {}).get("id")
        info[err] = {"star_job": job, "bam": bam, "quimericos": qui, "ref": d}
    if problemas:
        raise Detener(f"{servidor}: " + "; ".join(problemas))
    if len(historias) != 1:
        raise Detener(f"{servidor}: los BAM están en {len(historias)} historias ({sorted(historias)}); se esperaba una")
    return historias.pop(), info


def verificar_corrida(gi, err, ids, pasos_bam, ref_fc, carpeta_ref):
    """Trabajos de featureCounts y flagstat de una corrida. Devuelve (problemas, trabajos, avisos)."""
    problemas, trabajos, avisos = [], {}, []
    for etq, salidas in (("featureCounts", ("fc_conteos", "fc_resumen")), ("flagstat", ("flagstat",))):
        dss = [gi.datasets.show_dataset(ids[s]) for s in salidas]
        jobs = {d.get("creating_job") for d in dss}
        if len(jobs) != 1:
            problemas.append(f"{etq}: las salidas vienen de {len(jobs)} trabajos")
            continue
        job = gi.jobs.show_job(jobs.pop(), full_details=True)
        trabajos[etq] = job
        tam = [d.get("file_size") or 0 for d in dss]
        falla = es_falla_servidor(job, dss)
        if falla:
            problemas.append(f"{etq}: falla de servidor ({falla}); en --reusadas no se relanza")
            continue
        if job.get("state") != "ok" or any(d.get("state") != "ok" for d in dss) or min(tam) == 0:
            problemas.append(f"{etq}: trabajo {job.get('state')}, salidas {[d.get('state') for d in dss]} {tam} bytes")
            continue
        p, av = reglas_trabajo(job, pasos_bam[etq], etq, f"{err} {job['id']}", carpeta_ref,
                               ref_fc if etq == "featureCounts" else None, "contra el trabajo con Singleton del 21/11")
        problemas += p
        avisos += av
    return problemas, trabajos, avisos


def resumen_trabajo(j):
    """Lo que guarda trabajos.json de cada paso (D6): id, herramienta, versión y parámetros."""
    return {"id": j.get("id"), "tool_id": j.get("tool_id"), "version": version_de(j.get("tool_id")), "params": j.get("params")}


def copiar(origen, destino, filas_origen, nombre):
    if Path(origen).exists():
        shutil.copyfile(origen, destino)
        filas_origen.append({"archivo": nombre, "origen": str(origen), "sha256": sha256(destino)})
    else:
        filas_origen.append({"archivo": nombre, "origen": f"NO DISPONIBLE ({origen})", "sha256": ""})


def guardar_corrida(gi, a, servidor, inv_id, err, i, ids, trabajos):
    """Descarga y copias de una corrida verificada (D6). Devuelve (problemas, control 21/11)."""
    problemas = []
    dest = Path(a.datos) / "muestras" / err
    dest.mkdir(parents=True, exist_ok=True)
    origen = []
    for s, nombre in (("fc_conteos", "fc_conteos.tsv"), ("fc_resumen", "fc_resumen.tsv"), ("flagstat", "flagstat.txt")):
        gi.datasets.download_dataset(ids[s], file_path=str(dest / nombre), use_default_filename=False)
        m = control_formato(s, dest / nombre)
        if m:
            problemas.append(f"{nombre}: {m}")
        origen.append({"archivo": nombre, "origen": f"Galaxy {servidor}, invocación {inv_id}", "sha256": sha256(dest / nombre)})
    if i["quimericos"]:
        gi.datasets.download_dataset(i["quimericos"], file_path=str(dest / "star_quimericos.tsv"), use_default_filename=False)
        origen.append({"archivo": "star_quimericos.tsv", "origen": f"Galaxy {servidor}, STAR {i['star_job']['id']}",
                       "sha256": sha256(dest / "star_quimericos.tsv")})
    else:
        origen.append({"archivo": "star_quimericos.tsv", "origen": "NO DISPONIBLE (el STAR no tiene la salida)", "sha256": ""})
    if i.get("log"):
        cache = Path(a.datos) / "logs_descarga" / f"{servidor}_{i['descarga']['id']}.txt"
        if not cache.exists():
            cache.parent.mkdir(parents=True, exist_ok=True)
            gi.datasets.download_dataset(i["log"]["id"], file_path=str(cache), use_default_filename=False)
        shutil.copyfile(cache, dest / "log_descarga.txt")
        menciona = err in cache.read_text(encoding="utf-8", errors="replace")
        origen.append({"archivo": "log_descarga.txt", "origen": f"Galaxy {servidor}, fasterq-dump {i['descarga']['id']} "
                       f"(log {i['log']['id']}; menciona {err}: {'sí' if menciona else 'no'})",
                       "sha256": sha256(dest / "log_descarga.txt")})
    else:
        origen.append({"archivo": "log_descarga.txt", "origen": f"NO DISPONIBLE ({i.get('motivo_log') or 'sin dato'})",
                       "sha256": ""})
    comp = Path(a.salidas_comparacion) / f"T0_{err}"
    copiar(comp / "star_log.txt", dest / "star_log.txt", origen, "star_log.txt")
    copiar(comp / "star_genecounts.tab", dest / "star_genecounts.tab", origen, "star_genecounts.tab")
    for lado in ("forward", "reverse"):
        copiar(Path(a.fastqc_etapa1) / f"{err}_{lado}.txt", dest / f"fastqc_{lado}.txt", origen, f"fastqc_{lado}.txt")
    escribir_tsv(dest / "origen.tsv", origen, ["archivo", "origen", "sha256"])
    with open(dest / "trabajos.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump({"corrida": err, "servidor": servidor, "invocacion": inv_id, "reusada": True,
                   "STAR": resumen_trabajo(i["star_job"]),
                   "descarga": resumen_trabajo(i["descarga"]) if i.get("descarga") else None,
                   "control_descarga": control_descarga(err, i["ref"], a.fastqc_etapa1)[1],
                   **{etq: resumen_trabajo(j) for etq, j in trabajos.items()}},
                  f, indent=1, sort_keys=True)
    viejo = comp / "fc_singleton_conteos.tsv"
    if not viejo.exists():
        return problemas, "no aplica"
    if problemas:
        return problemas, "no evaluado"
    if leer_conteos(viejo) == leer_conteos(dest / "fc_conteos.tsv"):
        return problemas, "idénticos"
    return problemas + ["conteos distintos de los del featureCounts con Singleton del 21/11"], "DISTINTOS"


def correr_reusadas(a, conectar=iw.conectar, dormir=time.sleep):
    reus = corridas_reusadas(a.resumen, a.plan)
    ref_star = json.loads(Path(a.ref_star).read_text(encoding="utf-8"))
    ref_fc = json.loads(Path(a.ref_fc).read_text(encoding="utf-8"))
    _, pasos_bam = pasos_ga(a.ga_desde_bam)
    informe = [f"Producción de Seo, modo --reusadas ({ahora()})" + ("  [--sin-lanzar]" if a.sin_lanzar else ""), ""]
    filas_ver, todo_ok = [], True
    for servidor in ("org", "eu"):
        corr = {e: d for e, d in reus.items() if d["servidor"] == servidor}
        if not corr:
            continue
        gi = conectar(servidor)
        wid, huella = workflow_registrado(servidor, a.ga_desde_bam, a.registro_wf)
        historia, info = preparar_servidor(gi, servidor, corr, a.ga_principal, ref_star)
        gtf, n_gtf = buscar_gtf(gi, historia)
        informe.append(f"[{servidor}] historia {historia}; workflow {wid}; GTF {gtf['id']} (hid {gtf.get('hid')}; "
                       f"{n_gtf} candidato(s) válido(s))")
        malas = []
        for e, i in sorted(info.items()):
            ok_d, txt_d = control_descarga(e, corr[e], a.fastqc_etapa1)
            fjob, motivo = buscar_log_descarga(gi, i["star_job"])
            i["descarga"], (i["log"], i["motivo_log"]) = fjob, estado_log(gi, fjob)
            i["motivo_log"] = i["motivo_log"] or motivo
            informe.append(f"  {e}: STAR {i['star_job']['id']} ok y igual a la referencia; BAM {i['bam']['id']} "
                           f"(hid {i['bam'].get('hid')}, {i['bam']['file_size']} bytes)")
            informe.append(f"      descarga completa: {'sí' if ok_d else 'NO'} ({txt_d})")
            informe.append(f"      log de la descarga: " + (f"{i['log']['id']} del fasterq-dump {fjob['id']}" if i["log"]
                                                            else f"NO DISPONIBLE ({i['motivo_log']})"))
            if not ok_d:
                malas.append(f"{e}: {txt_d}")
        if malas:
            print("\n".join(informe))
            raise Detener(f"{servidor}: descarga incompleta o sin control (3b): " + "; ".join(malas))
        previas = [f for f in (leer_tsv(a.registro) if Path(a.registro).exists() else [])
                   if f["modo"] == "reusadas" and f["servidor"] == servidor]
        if a.sin_lanzar:
            informe += [("  ya registrada la invocación " + previas[-1]["invocacion"]) if previas
                        else f"  lanzaría una invocación con estos {len(info)} BAM y este GTF", ""]
            continue
        if previas:
            inv_id = previas[-1]["invocacion"]
            informe.append(f"  retoma la invocación registrada {inv_id}")
        else:
            etapa(f"[{servidor}] creando la colección de BAM y lanzando la invocación", "lanzamiento")
            col = gi.histories.create_dataset_collection(historia, {
                "collection_type": "list", "name": f"reusadas_BAM_{servidor}",
                "element_identifiers": [{"name": e, "src": "hda", "id": i["bam"]["id"]} for e, i in sorted(info.items())]})
            inv_id = lanzar(gi, wid, historia, {"0": {"src": "hdca", "id": col["id"]}, "1": {"src": "hda", "id": gtf["id"]}},
                            servidor)
            anotar_seguro(a.registro, {"fecha": ahora(), "modo": "reusadas", "tanda": "reusadas", "servidor": servidor,
                                "historia": historia, "workflow": "LUAD_Seo_produccion_desde_BAM_v1", "workflow_id": wid,
                                "sha256_ga": huella, "invocacion": inv_id, "corridas": ",".join(sorted(info)),
                                "intento": "1", "motivo": ""}, CAMPOS_REGISTRO)
            informe.append(f"  lanzada la invocación {inv_id} (colección {col['id']})")
            print("\n".join(informe[-1:]))
        etapa(f"[{servidor}] esperando la invocación {inv_id}")
        inv = esperar(gi, inv_id, 2 * len(info), a.intervalo, dormir)
        cols = inv.get("output_collections") or {}
        faltan = [s for s in ("fc_conteos", "fc_resumen", "flagstat") if s not in cols]
        if faltan:
            raise Detener(f"{servidor}: la invocación {inv_id} no tiene las salidas {faltan}")
        por_salida = {s: elementos(gi, cols[s]["id"]) for s in ("fc_conteos", "fc_resumen", "flagstat")}
        for err, i in sorted(info.items()):
            ids = {s: por_salida[s].get(err) for s in por_salida}
            fila = {"corrida": err, "servidor": servidor, "invocacion": inv_id, "control_singleton_21_11": ""}
            if None in ids.values():
                problemas, trabajos, avisos = [f"faltan salidas: {[s for s, v in ids.items() if v is None]}"], {}, []
            else:
                problemas, trabajos, avisos = verificar_corrida(gi, err, ids, pasos_bam, ref_fc, a.carpeta_ref)
            if not problemas:
                problemas, fila["control_singleton_21_11"] = guardar_corrida(gi, a, servidor, inv_id, err, i, ids, trabajos)
            fila["resultado"] = "ok" if not problemas else "FALLA"
            fila["detalle"] = "; ".join(problemas + avisos)
            filas_ver.append(fila)
            todo_ok &= not problemas
            informe.append(f"  {err}: {fila['resultado']}" + (f" ({fila['detalle']})" if fila["detalle"] else ""))
        informe.append("")
    if not a.sin_lanzar:
        escribir_tsv(Path(a.salida) / "verificacion.tsv", filas_ver,
                     ["corrida", "servidor", "invocacion", "resultado", "control_singleton_21_11", "detalle"])
        completo = todo_ok and len(filas_ver) == len(reus)
        informe.append("RESULTADO: " + (f"las {len(reus)} corridas reusadas quedaron completas y verificadas" if completo
                                        else "HAY CORRIDAS CON FALLAS: revisar antes de seguir"))
        todo_ok = completo
    Path(a.salida).mkdir(parents=True, exist_ok=True)
    with open(Path(a.salida) / ("revision_sin_lanzar.txt" if a.sin_lanzar else "informe.txt"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("\n".join(informe) + "\n")
    print("\n".join(informe))
    return todo_ok


# ----------------------------------------------------------------------------- etapa 2: Galaxy
def historias_con_nombre(gi, nombre):
    return [h for h in gi.histories.get_histories(name=nombre) if h.get("name") == nombre and not h.get("deleted")]


def almacen_preferido(gi, hid):
    return gi.histories.show_history(hid, keys=["id", "name", "preferred_object_store_id"]).get("preferred_object_store_id")


def esperar_trabajo(gi, jid, dormir, intervalo=30):
    while True:
        j = gi.jobs.show_job(jid)
        if j.get("state") in TERMINALES:
            return j
        dormir(intervalo)


def subir(gi, historia, elemento, dormir):
    """Sube un archivo con la API fetch de Galaxy, espera su trabajo y devuelve el dataset."""
    r = gi.make_post_request(f"{gi.url}/tools/fetch", payload={
        "history_id": historia, "targets": [{"destination": {"type": "hdas"}, "elements": [elemento]}]})
    salida, trabajo = (r.get("outputs") or [None])[0], (r.get("jobs") or [None])[0]
    if not salida or not trabajo:
        raise Detener(f"la subida de {elemento.get('name')} no devolvió dataset y trabajo: {r}")
    j = esperar_trabajo(gi, trabajo["id"], dormir)
    d = gi.datasets.show_dataset(salida["id"])
    while d.get("state") not in TERMINALES:
        dormir(10)
        d = gi.datasets.show_dataset(salida["id"])
    if j.get("state") != "ok" or d.get("state") != "ok":
        raise Detener(f"la subida de {elemento.get('name')} terminó en estado {j.get('state')} (dataset {d.get('state')})")
    return d


# ----------------------------------------------------------------------------- modo --preparar-historias (N3)
def correr_preparar(a, conectar, dormir):
    """N3 (paso aparte, con su propio permiso): por servidor, la historia de producción (D2: nombre
    exacto, una sola, almacenamiento preferido permanente) y su GTF (subido por URL, descomprimido,
    1 383 072 363 bytes; el 20/11 un primer intento quedó sin descomprimir)."""
    informe = [f"Producción de Seo: preparar historias ({ahora()})" + ("  [--sin-lanzar]" if a.sin_lanzar else ""), ""]
    filas = []
    for servidor in a.servidores:
        gi = conectar(servidor)
        perm, nombre = ALMACENES[servidor]["permanente"], NOMBRE_HISTORIA.format(servidor)
        hs = historias_con_nombre(gi, nombre)
        if len(hs) > 1:
            raise Detener(f"{servidor}: hay {len(hs)} historias llamadas '{nombre}' ({[h['id'] for h in hs]}); "
                          "tiene que haber una (D2)")
        if not hs:
            if a.sin_lanzar:
                informe += [f"[{servidor}] crearía la historia '{nombre}', con almacenamiento preferido {perm},",
                            f"  y subiría el GTF desde {GTF_URL} (descomprimido; control {GTF_BYTES} bytes)", ""]
                continue
            etapa(f"[{servidor}] creando la historia '{nombre}'", "creacion")
            hid = gi.histories.create_history(nombre)["id"]
            informe.append(f"[{servidor}] historia '{nombre}' creada: {hid}")
        else:
            hid = hs[0]["id"]
            informe.append(f"[{servidor}] historia '{nombre}' ya existe: {hid}")
        pref = almacen_preferido(gi, hid)
        if pref == perm:
            informe.append(f"  almacenamiento preferido: {perm} (correcto)")
        elif a.sin_lanzar:
            informe.append(f"  almacenamiento preferido {pref!r}: lo cambiaría a {perm}")
        else:
            etapa(f"[{servidor}] fijando el almacenamiento preferido {perm}", "creacion")
            gi.histories.update_history(hid, preferred_object_store_id=perm)
            pref = almacen_preferido(gi, hid)
            if pref != perm:
                raise Detener(f"{servidor}: no se pudo fijar el almacenamiento preferido {perm} (Galaxy informa {pref!r})")
            informe.append(f"  almacenamiento preferido fijado: {perm}")
        try:
            gtf, _ = buscar_gtf(gi, hid)
            informe.append(f"  GTF ya presente: {gtf['id']} (hid {gtf.get('hid')}, {gtf['file_size']} bytes)")
        except Detener:
            gtf = None
        if gtf is None and a.sin_lanzar:
            informe.append(f"  subiría el GTF desde {GTF_URL} (descomprimido; control {GTF_BYTES} bytes)")
        elif gtf is None:
            etapa(f"[{servidor}] subiendo el GTF desde GENCODE", "creacion")
            gtf = subir(gi, hid, {"src": "url", "url": GTF_URL, "ext": "gtf", "dbkey": "hg38", "name": GTF_NOMBRE,
                                  "auto_decompress": True}, dormir)
            if gtf.get("file_size") != GTF_BYTES:
                raise Detener(f"{servidor}: el GTF subido ({gtf['id']}) tiene {gtf.get('file_size')} bytes y no {GTF_BYTES} "
                              "(¿quedó sin descomprimir, como el 20/11?): no se usa")
            informe.append(f"  GTF subido: {gtf['id']} (hid {gtf.get('hid')}, {GTF_BYTES} bytes, igual al del 20/11)")
        if gtf is not None and gtf.get("object_store_id") not in (None, perm):
            raise Detener(f"{servidor}: el GTF {gtf['id']} está en el almacenamiento {gtf.get('object_store_id')}, no en {perm} "
                          "(vencería)")
        if gtf is not None:
            informe.append(f"  almacenamiento del GTF: {gtf.get('object_store_id') or 'Galaxy no lo informa'}")
        informe.append("")
        filas.append({"servidor": servidor, "historia": hid, "nombre": nombre, "almacenamiento_preferido": pref,
                      "gtf": gtf["id"] if gtf else "", "gtf_bytes": gtf.get("file_size") if gtf else "", "fecha": ahora()})
    sal = Path(a.salida_prod)
    sal.mkdir(parents=True, exist_ok=True)
    if not a.sin_lanzar:
        escribir_tsv(sal / "historias_produccion.tsv", filas,
                     ["servidor", "historia", "nombre", "almacenamiento_preferido", "gtf", "gtf_bytes", "fecha"])
    with open(sal / ("historias_produccion_sin_lanzar.txt" if a.sin_lanzar else "historias_produccion.txt"), "w",
              encoding="utf-8", newline="\n") as f:
        f.write("\n".join(informe) + "\n")
    print("\n".join(informe))
    return True


# ----------------------------------------------------------------------------- modo de tandas: preparación
def corridas_tanda(plan, tanda, listas):
    """Corridas de la tanda según el plan, comparadas con su lista. Devuelve (servidor, corridas, filas)."""
    filas = [f for f in leer_tsv(plan) if f["tanda"] == tanda]
    if not filas:
        raise Detener(f"la tanda {tanda} no está en el plan ({plan})")
    servs = sorted({f["servidor"] for f in filas})
    if len(servs) != 1:
        raise Detener(f"{tanda}: el plan la reparte en {servs}; se esperaba un servidor")
    servidor = servs[0]
    no_listas = [f"{f['run']} ({f['estado']})" for f in filas if f["estado"] not in ESTADOS_LANZABLES]
    if no_listas:
        raise Detener(f"{tanda}: corridas que el plan no da por listas para lanzar: {no_listas}")
    distintas = [f"{f['run']} -> {f['corrida_a_descargar']}" for f in filas if f["corrida_a_descargar"] != f["run"]]
    if distintas:
        raise Detener(f"{tanda}: la corrida a descargar no es la del diseño en {distintas}; el nombre de la carpeta "
                      "en ese caso no está decidido")
    sin_ref = [f["run"] for f in filas if not f.get("pares_referencia")]
    if sin_ref:
        raise Detener(f"{tanda}: el plan no tiene pares de referencia para {sin_ref} (D8)")
    p = Path(listas) / f"{tanda}__{servidor}.txt"
    if not p.exists():
        raise Detener(f"no existe la lista {p}")
    lineas = [x.strip() for x in p.read_text(encoding="utf-8").splitlines() if x.strip()]
    if len(lineas) != len(set(lineas)) or set(lineas) != {f["run"] for f in filas}:
        raise Detener(f"la lista {p} no coincide con el plan: sobran {sorted(set(lineas) - {f['run'] for f in filas})}, "
                      f"faltan {sorted({f['run'] for f in filas} - set(lineas))}, repetidas {len(lineas) - len(set(lineas))}")
    return servidor, lineas, {f["run"]: f for f in filas}


def grupos_por_paciente(corridas, plan):
    """I1–I3 (26/11): una invocación por par. Agrupa las corridas por el paciente del plan, en el orden
    de la lista; una corrida sin par queda sola."""
    grupos = {}
    for e in corridas:
        grupos.setdefault(plan[e]["paciente"], []).append(e)
    return list(grupos.values())


def motivo_descarga(job):
    """Texto corto del motivo de una descarga fallida: la línea del error de espacio si la hay; si no,
    la última línea no vacía de la salida de error."""
    texto = "\n".join(str(job.get(k) or "") for k in ("stderr", "job_stderr", "tool_stderr", "stdout"))
    for clave in ("Disk quota exceeded", "No space left on device", "exhausted your space"):
        if clave in texto:
            return clave + (f" (código de salida {job.get('exit_code')})" if job.get("exit_code") is not None else "")
    lineas = [x.strip() for x in texto.splitlines() if x.strip()]
    return (lineas[-1][:200] if lineas else "sin mensaje") + (f" (código de salida {job.get('exit_code')})"
                                                             if job.get("exit_code") is not None else "")


def descarga_fallida(jobs):
    """¿El trabajo de fasterq-dump de la invocación terminó en error?"""
    return any(herramienta_de(j.get("tool_id")) == "fasterq_dump" and j.get("state") in ("error", "failed") for j in jobs)


def contexto(gi, servidor, a):
    """Historia de producción (D2), su GTF (tamaño, antes de cada tanda) y el workflow importado."""
    nombre = NOMBRE_HISTORIA.format(servidor)
    etapa(f"[{servidor}] buscando la historia de producción")
    hs = historias_con_nombre(gi, nombre)
    if len(hs) != 1:
        raise Detener(f"{servidor}: hay {len(hs)} historias '{nombre}'; tiene que haber una: correr antes "
                      "--preparar-historias (N3)")
    hid = hs[0]["id"]
    etapa(f"[{servidor}] comprobando el almacenamiento preferido de la historia {hid}")
    pref = almacen_preferido(gi, hid)
    if pref != ALMACENES[servidor]["permanente"]:
        raise Detener(f"{servidor}: la historia {hid} tiene almacenamiento preferido {pref!r}, no "
                      f"{ALMACENES[servidor]['permanente']} (D2): correr --preparar-historias")
    etapa(f"[{servidor}] buscando el GTF")
    gtf, _ = buscar_gtf(gi, hid)
    wid, huella = workflow_registrado(servidor, a.ga_principal, a.registro_wf)
    return {"gi": gi, "servidor": servidor, "historia": hid, "gtf": gtf, "wid": wid, "huella": huella}


def lanzar_intento(c, a, tanda, corridas, intento, motivo, dormir):
    """Sube la lista (fines de línea de Linux), la vuelve a bajar y la compara, lanza y registra."""
    nombre = f"lista_{tanda}_{corridas[0]}_intento{intento}__{c['servidor']}.txt"   # una por invocación (I1)
    etapa(f"[{c['servidor']}] subiendo la lista {nombre}", "subida")
    d = subir(c["gi"], c["historia"], {"src": "pasted", "paste_content": "".join(e + "\n" for e in corridas),
                                       "ext": "txt", "name": nombre, "to_posix_lines": True}, dormir)
    control = Path(a.salida_tandas) / tanda / "listas_subidas" / f"{c['servidor']}_{d['id']}.txt"
    control.parent.mkdir(parents=True, exist_ok=True)
    etapa(f"[{c['servidor']}] verificando la lista subida {d['id']}")
    c["gi"].datasets.download_dataset(d["id"], file_path=str(control), use_default_filename=False)
    crudo = control.read_bytes()
    if b"\r" in crudo or crudo.decode("utf-8").splitlines() != list(corridas):
        raise Detener(f"la lista subida {d['id']} ({nombre}) no dice exactamente {list(corridas)}, una por línea y sin "
                      f"retorno de carro (copia en {control}): no se lanza")
    etapa(f"[{c['servidor']}] lanzando la invocación (intento {intento}; {len(corridas)} corrida(s))", "lanzamiento")
    inv = lanzar(c["gi"], c["wid"], c["historia"], {"0": {"src": "hda", "id": d["id"]}, "1": {"src": "hda", "id": c["gtf"]["id"]}},
                 c["servidor"])
    anotar_seguro(a.registro, {"fecha": ahora(), "modo": "tanda", "tanda": tanda, "servidor": c["servidor"],
                               "historia": c["historia"], "workflow": "LUAD_Seo_produccion_v1", "workflow_id": c["wid"],
                               "sha256_ga": c["huella"], "invocacion": inv, "corridas": ",".join(corridas),
                               "intento": str(intento), "motivo": motivo}, CAMPOS_REGISTRO)
    print(f"  {ahora()} lanzada la invocación {inv} en {c['servidor']} (intento {intento}; lista {d['id']}; "
          f"{len(corridas)} corrida(s))")
    return inv


# ----------------------------------------------------------------------------- modo de tandas: verificación
def trabajo_aplanado(gi, inv):
    """El trabajo del aplanado sale del paso de la invocación ("Aplanar pares"), no de la procedencia:
    el aplanado no crea datasets nuevos y cada FASTQ aplanado figura creado por fasterq-dump
    (comprobado el 24/11 en la colección 148 de la etapa 1). Si el paso no trae el trabajo, se busca
    entre los trabajos de la invocación por la herramienta __FLATTEN__."""
    for st in inv.get("steps") or []:
        if st.get("workflow_step_label") == "Aplanar pares" and st.get("job_id"):
            return st["job_id"]
    cands = [j["id"] for j in gi.jobs.get_jobs(invocation_id=inv["id"]) if j.get("tool_id") == "__FLATTEN__"]
    return cands[0] if len(cands) == 1 else None


def salidas_invocacion(gi, inv):
    cols = inv.get("output_collections") or {}
    por = {etq: (elementos(gi, cols[etq]["id"]) if etq in cols else {}) for etq in ("fastqc_crudas_datos",) + POR_CORRIDA}
    return por, ((inv.get("outputs") or {}).get("log_descarga") or {}).get("id"), trabajo_aplanado(gi, inv)


def evaluar_corrida(gi, err, por, log_id, aplanado_id, pasos, refs, carpeta_ref, cache):
    """Una corrida de una invocación del workflow principal.
    estado: 'ok'; 'servidor' (falla de servidor de la decisión F: se relanza, D1); 'descarga' (falló el
    fasterq-dump de la invocación: se relanza por par solo con --relanzar-descarga, I4); 'falla' (se detiene)."""
    r = {"estado": "ok", "problemas": [], "avisos": [], "trabajos": {}, "ids": {}, "motivo": ""}

    def job(jid):
        if jid not in cache:
            cache[jid] = gi.jobs.show_job(jid, full_details=True)
        return cache[jid]

    def ds(did):
        if ("d", did) not in cache:
            cache[("d", did)] = gi.datasets.show_dataset(did)
        return cache[("d", did)]

    def termina(estado, texto):
        r["estado"] = estado
        if estado == "falla":
            r["problemas"].append(texto)
        else:
            r["motivo"] = texto
        return r

    # 1. descarga: un trabajo de fasterq-dump para toda la tanda
    if not log_id:
        return termina("falla", "la invocación no tiene el log de la descarga (¿no llegó a correr fasterq-dump?)")
    fq = job(ds(log_id)["creating_job"])
    r["trabajos"]["descarga"] = fq
    if aplanado_id:
        r["trabajos"]["aplanado"] = job(aplanado_id)
    if fq.get("state") != "ok":
        tipo = es_falla_servidor(fq, [ds(log_id)])
        return termina("descarga", f"descarga: el trabajo de fasterq-dump ({fq['id']}) está en estado {fq.get('state')}: "
                                   f"{motivo_descarga(fq)}" + (f" ({tipo})" if tipo else ""))
    # 2. salidas de la corrida, en el orden del workflow
    r["ids"] = {"fastqc_forward": por["fastqc_crudas_datos"].get(f"{err}_forward"),
                "fastqc_reverse": por["fastqc_crudas_datos"].get(f"{err}_reverse"),
                **{e: por[e].get(err) for e in POR_CORRIDA}}
    grupos = (("FastQC R1", ("fastqc_forward",)), ("FastQC R2", ("fastqc_reverse",)),
              ("STAR", ("star_log", "star_genecounts", "star_quimericos")),
              ("featureCounts", ("fc_conteos", "fc_resumen")), ("flagstat", ("flagstat",)))
    for etq, claves in grupos:
        faltan = [k for k in claves if not r["ids"][k]]
        if faltan:
            return termina("falla", f"{etq}: faltan salidas en la invocación ({faltan})")
        dss = [ds(r["ids"][k]) for k in claves]
        jobs = {d.get("creating_job") for d in dss}
        if len(jobs) != 1:
            return termina("falla", f"{etq}: las salidas vienen de {len(jobs)} trabajos")
        j = job(jobs.pop())
        if etq.startswith("FastQC"):
            ent = [ds(io["id"]) for io in (j.get("inputs") or {}).values() if io.get("src") == "hda"]
            if ent and all(e.get("state") == "ok" for e in ent) and min(e.get("file_size") or 0 for e in ent) == 0:
                return termina("servidor", f"descarga: FASTQ vacío ({etq[-2:]}; ok con salidas vacías)")
        tipo = es_falla_servidor(j, dss)
        if tipo:
            return termina("servidor", f"{etq}: {tipo} (trabajo {j['id']})")
        if j.get("state") != "ok" or any(d.get("state") != "ok" for d in dss):
            return termina("falla", f"{etq}: trabajo {j.get('state')}, salidas {[d.get('state') for d in dss]}")
        r["trabajos"][etq] = j
    # 3. reglas D3 en cada trabajo (los compartidos por la tanda, una sola vez)
    for etq, etiqueta in (("descarga", "Descarga SRA"), ("aplanado", "Aplanar pares"), ("FastQC R1", "FastQC crudas"),
                          ("FastQC R2", "FastQC crudas"), ("STAR", "STAR"), ("featureCounts", "featureCounts"),
                          ("flagstat", "flagstat")):
        j = r["trabajos"].get(etq)
        if j is None:
            r["problemas"].append(f"{etq}: no se encontró el trabajo")
            continue
        if ("reglas", j["id"]) not in cache:
            ref, nombre_ref = refs.get(etq, (None, ""))
            cache[("reglas", j["id"])] = reglas_trabajo(j, pasos[etiqueta], etq, f"{err} {j['id']}", carpeta_ref, ref, nombre_ref)
        p, av = cache[("reglas", j["id"])]
        r["problemas"] += p
        r["avisos"] += av
    if r["problemas"]:
        r["estado"] = "falla"
    return r


def valores_star(ruta):
    v = {}
    for lin in Path(ruta).read_text(encoding="utf-8", errors="replace").splitlines():
        if "|" in lin:
            k, x = [p.strip() for p in lin.split("|", 1)]
            v[k] = x
    return v


def metricas_corrida(dest):
    """D4: métricas descriptivas, sin umbrales."""
    m = {"fastqc_r1": total_fastqc(dest / "fastqc_forward.txt"), "fastqc_r2": total_fastqc(dest / "fastqc_reverse.txt")}
    st = valores_star(dest / "star_log.txt")
    m.update(star_entrada=st.get("Number of input reads", ""), star_unicas_pct=st.get("Uniquely mapped reads %", "").rstrip("%"),
             star_multi_pct=st.get("% of reads mapped to multiple loci", "").rstrip("%"))
    filas = [x.split("\t") for x in (dest / "fc_resumen.tsv").read_text(encoding="utf-8").splitlines()[1:] if "\t" in x]
    total = sum(int(c[1]) for c in filas if c[1].isdigit())
    asig = sum(int(c[1]) for c in filas if c[0] == "Assigned")
    m["fc_asignadas_pct"] = f"{100 * asig / total:.2f}" if total else ""
    tot = sing = None
    for x in (dest / "flagstat.txt").read_text(encoding="utf-8").splitlines():
        if "in total" in x:
            tot = int(x.split()[0])
        if "singletons" in x:
            sing = int(x.split()[0])
    m["flagstat_singletons_pct"] = f"{100 * sing / tot:.2f}" if tot and sing is not None else ""
    return m


def guardar_tanda(gi, a, servidor, inv_id, intento, err, r, fila_plan, log_id):
    """Descarga de una corrida verificada (D6), control de descarga completa y métricas."""
    dest = Path(a.datos) / "muestras" / err
    dest.mkdir(parents=True, exist_ok=True)
    problemas, origen = [], []
    for clave, nombre in ARCHIVO.items():
        if clave in NO_DESCARGAR:
            # (07/12, 20:05, decisión del usuario, opción b) las uniones quiméricas quedan en Galaxy: salida
            # marcada en el almacenamiento permanente (la purga no la toca); se comprueba que esté ok y no vacía.
            d = gi.datasets.show_dataset(r["ids"][clave])
            tam = d.get("file_size") or 0
            if d.get("state") != "ok" or tam == 0:
                problemas.append(f"{nombre}: en Galaxy está {d.get('state')} con {tam} bytes")
            txt = (f"NO DESCARGADO (decisión del 2026-12-07): queda en Galaxy {servidor}, invocación {inv_id} "
                   f"(dataset {r['ids'][clave]}; {tam} bytes; salida marcada, no se purga)")
            sha = ""
            local = dest / nombre
            if local.exists():   # copia de una corrida anterior del script (antes del cambio): se dice si está completa
                if local.stat().st_size == tam:
                    txt += "; hay una copia local completa de una descarga anterior (sha256 en esta fila)"
                    sha = sha256(local)
                else:
                    txt += f"; hay una copia local INCOMPLETA de una descarga anterior ({local.stat().st_size} de {tam} bytes): no usarla"
            origen.append({"archivo": nombre, "origen": txt, "sha256": sha})
            continue
        gi.datasets.download_dataset(r["ids"][clave], file_path=str(dest / nombre), use_default_filename=False)
        m = control_formato(clave, dest / nombre)
        if m:
            problemas.append(f"{nombre}: {m}")
        origen.append({"archivo": nombre, "origen": f"Galaxy {servidor}, invocación {inv_id} (dataset {r['ids'][clave]})",
                       "sha256": sha256(dest / nombre)})
    fq = r["trabajos"]["descarga"]
    cache = Path(a.datos) / "logs_descarga" / f"{servidor}_{fq['id']}.txt"
    if not cache.exists():
        cache.parent.mkdir(parents=True, exist_ok=True)
        gi.datasets.download_dataset(log_id, file_path=str(cache), use_default_filename=False)
    shutil.copyfile(cache, dest / "log_descarga.txt")
    menciona = err in cache.read_text(encoding="utf-8", errors="replace")
    origen.append({"archivo": "log_descarga.txt", "origen": f"Galaxy {servidor}, fasterq-dump {fq['id']} (log {log_id}; "
                   f"un log por invocación; menciona {err}: {'sí' if menciona else 'no'})", "sha256": sha256(dest / "log_descarga.txt")})
    met = metricas_corrida(dest) if not problemas else {}
    ref = fila_plan["pares_referencia"]
    vistos = (met.get("fastqc_r1"), met.get("fastqc_r2"), met.get("star_entrada"))
    txt_d = (f"FastQC R1 {vistos[0]} / R2 {vistos[1]} / STAR entrada {vistos[2]} contra {ref} "
             f"({fila_plan.get('fuente_referencia') or 'fuente sin dato'})")
    if not problemas and not all(v == ref for v in vistos):
        problemas.append(f"descarga incompleta: {txt_d}")
    escribir_tsv(dest / "origen.tsv", origen, ["archivo", "origen", "sha256"])
    with open(dest / "trabajos.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump({"corrida": err, "servidor": servidor, "invocacion": inv_id, "intento": intento, "reusada": False,
                   "verificada": not problemas, "control_descarga": txt_d,
                   **{etq: resumen_trabajo(j) for etq, j in r["trabajos"].items()}},
                  f, indent=1, sort_keys=True)
    return problemas, met


# ----------------------------------------------------------------------------- modo de tandas: purga (D5)
def lista_purga(gi, inv_id, fallidas):
    """D5 (1): todo lo que produjo la invocación y no es salida marcada (sin lista de nombres escrita a mano).
    Producido = salidas de sus trabajos y entradas de sus trabajos creadas por otro trabajo de la misma
    invocación (así entran los FASTQ y la colección aplanada aunque Galaxy no los liste como salidas).
    Nunca entran la lista ni el GTF (los creó la subida, no la invocación). Las salidas marcadas de
    las corridas que fallaron en esta invocación ('fallidas') no se protegen: se relanzaron y pasaron."""
    inv = gi.invocations.show_invocation(inv_id)
    marcados = {o["id"] for o in (inv.get("outputs") or {}).values()}
    for o in (inv.get("output_collections") or {}).values():
        for ident, did in elementos(gi, o["id"]).items():
            if not any(ident == e or ident.startswith(e + "_") for e in fallidas):
                marcados.add(did)
    trabajos = {jb["id"]: gi.jobs.show_job(jb["id"], full_details=True) for jb in gi.jobs.get_jobs(invocation_id=inv_id)}
    cand = {}
    for j in trabajos.values():
        for nombre, o in (j.get("outputs") or {}).items():
            if o.get("src") == "hda":
                cand[o["id"]] = (j, nombre)
    for j in trabajos.values():
        for nombre, o in (j.get("inputs") or {}).items():
            if o.get("src") == "hda" and o["id"] not in cand:
                d = gi.datasets.show_dataset(o["id"])
                if d.get("creating_job") in trabajos:
                    cand[o["id"]] = (trabajos[d["creating_job"]], f"(entrada de {herramienta_de(j.get('tool_id'))})")
    filas = []
    for did, (j, nombre) in sorted(cand.items()):
        if did in marcados:
            continue
        d = gi.datasets.show_dataset(did)
        filas.append({"dataset": did, "nombre": d.get("name"), "bytes": d.get("file_size") or 0,
                      "historia": d.get("history_id"), "trabajo": j["id"], "herramienta": herramienta_de(j.get("tool_id")),
                      "salida": nombre, "purgado": bool(d.get("purged"))})
    return filas, trabajos


def purgar_tanda(a, tanda, filas_reg, final, contextos, informe, dormir=time.sleep):
    """D5 (2)(3): solo con todas las corridas verificadas; sin --purgar, lista lo que purgaría.
    (30/11, T3) Galaxy purga en segundo plano: si después de purgar alguno todavía no figura purgado,
    vuelve a consultar (solo lectura; nunca vuelve a purgar, P3) hasta ESPERAS_PURGA veces, con
    PAUSA_PURGA s entre consultas. (T4) Los GB informados son los de lo purgado."""
    todas, avisos = [], []
    for row in filas_reg:
        corr = row["corridas"].split(",")
        fallidas = [e for e in corr if final[e]["invocacion"] != row["invocacion"]]
        c = contextos(row["servidor"])
        filas, trabajos = lista_purga(c["gi"], row["invocacion"], fallidas)
        ids = {f["dataset"] for f in filas}
        for e in corr:          # control: el BAM de cada corrida que pasó con esta invocación tiene que estar
            if e in fallidas:
                continue
            star = final[e]["res"]["trabajos"].get("STAR") or {}
            bam = ((star.get("outputs") or {}).get("mapped_reads") or {}).get("id")
            if bam and bam not in ids:
                raise Detener(f"{tanda}: la lista de purga de {row['invocacion']} no incluye el BAM de {e} ({bam}); no se purga")
        for f in filas:
            f.update(tanda=tanda, servidor=row["servidor"], invocacion=row["invocacion"], fecha=ahora())
        todas += filas
    pendientes = [f for f in todas if not f["purgado"]]
    gb = sum(int(f["bytes"]) for f in pendientes) / 1e9
    if not a.purgar:
        escribir_tsv(Path(a.salida_tandas) / tanda / "purga_pendiente.tsv", pendientes, CAMPOS_PURGA)
        informe.append(f"PURGA: sin --purgar no se borró nada; se purgarían {len(pendientes)} datasets ({gb:.1f} GB), "
                       f"listados en purga_pendiente.tsv (D5-3)")
        return True
    if pendientes:
        anotar_seguro(a.registro_purgas, pendientes, CAMPOS_PURGA)      # la lista queda registrada antes de purgar
        etapa(f"purgando {len(pendientes)} datasets de {tanda}", "purga")
    if not pendientes:
        informe.append("PURGA (--purgar): no queda nada por purgar (todo lo de la lista ya figura purgado en Galaxy)")
        return True
    for f in pendientes:
        contextos(f["servidor"])["gi"].histories.delete_dataset(f["historia"], f["dataset"], purge=True)

    def sin_purgar(filas):
        return [f for f in filas if not contextos(f["servidor"])["gi"].datasets.show_dataset(f["dataset"]).get("purged")]
    quedan = sin_purgar(pendientes)
    for i in range(ESPERAS_PURGA):           # T3: solo lectura, nunca se vuelve a purgar (P3)
        if not quedan:
            break
        etapa(f"{tanda}: Galaxy todavía no marca como purgados {len(quedan)} dataset(s); nueva consulta en {PAUSA_PURGA} s "
              f"({i + 1} de {ESPERAS_PURGA})")
        dormir(PAUSA_PURGA)
        quedan = sin_purgar(quedan)
    ids_quedan = {f["dataset"] for f in quedan}
    gb_ok = sum(int(f["bytes"]) for f in pendientes if f["dataset"] not in ids_quedan) / 1e9
    informe.append(f"PURGA (--purgar): {len(pendientes) - len(quedan)} de {len(pendientes)} datasets purgados ({gb_ok:.1f} GB), "
                   f"registrados en {Path(a.registro_purgas).name}"
                   + (f"; PURGA INCOMPLETA: Galaxy no marca como purgados {sorted(ids_quedan)} "
                      f"después de {ESPERAS_PURGA} consultas extra; volver a correr con --purgar para comprobar" if quedan else ""))
    return not quedan


# ----------------------------------------------------------------------------- modo de tandas
def correr_tanda(a, tanda, conectar, dormir):
    servidor, corridas, plan = corridas_tanda(a.plan, tanda, a.listas)
    servidor_plan = servidor
    motivo_inicial = ""
    if getattr(a, "servidor", None) and a.servidor != servidor_plan:   # (10/12) --servidor
        otras = [f for f in (leer_tsv(a.registro) if Path(a.registro).exists() else [])
                 if f["modo"] == "tanda" and f["tanda"] == tanda and f["intento"] == "1" and f["servidor"] != a.servidor]
        if otras:
            raise Detener(f"{tanda}: ya tiene invocaciones registradas en {sorted({f['servidor'] for f in otras})}; "
                          "--servidor solo cambia el servidor de una tanda que todavía no se lanzó")
        servidor = a.servidor
        motivo_inicial = f"servidor cambiado con --servidor (plan: {servidor_plan})"
    _, pasos = pasos_ga(a.ga_principal)
    refs = {"STAR": (json.loads(Path(a.ref_star).read_text(encoding="utf-8")), "referencia de STAR T0 ERR164568"),
            "featureCounts": (json.loads(Path(a.ref_fc).read_text(encoding="utf-8")), "trabajo con Singleton del 21/11")}
    ctx = {}

    def contextos(s):
        if s not in ctx:
            etapa(f"[{s}] conectando")
            ctx[s] = contexto(conectar(s), s, a)
        return ctx[s]
    c = contextos(servidor)
    sal = Path(a.salida_tandas) / tanda
    informe = [f"Producción de Seo, {tanda} ({ahora()})" + ("  [--sin-lanzar]" if a.sin_lanzar else ""), "",
               f"[{servidor}] historia {c['historia']}; workflow {c['wid']}; GTF {c['gtf']['id']} (hid {c['gtf'].get('hid')}, "
               f"{c['gtf']['file_size']} bytes); {len(corridas)} corridas; lista igual al plan"
               + (f"; SERVIDOR CAMBIADO con --servidor (plan: {servidor_plan})" if motivo_inicial else "")]

    def registro_tanda():
        return [f for f in (leer_tsv(a.registro) if Path(a.registro).exists() else [])
                if f["modo"] == "tanda" and f["tanda"] == tanda]
    previas = registro_tanda()
    if not previas and a.datos:
        ya = [e for e in corridas if (Path(a.datos) / "muestras" / e / "trabajos.json").exists()]
        if ya:
            raise Detener(f"{tanda}: {ya} ya tienen carpeta en {a.datos} pero la tanda no figura en el registro")
    registradas = {e for f in previas for e in f["corridas"].split(",")}
    sin_registro = grupos_por_paciente([e for e in corridas if e not in registradas], plan)   # I1: una invocación por par
    if a.sin_lanzar:
        if previas:
            informe.append(f"  ya registrada: {[(f['servidor'], f['invocacion'], f['intento']) for f in previas]}")
            for inv_id, srv in dict.fromkeys((f["invocacion"], f["servidor"]) for f in previas):
                jobs = contextos(srv)["gi"].jobs.get_jobs(invocation_id=inv_id)
                est = contextos(srv)["gi"].invocations.show_invocation(inv_id).get("state")
                informe.append(f"    {srv} {inv_id}: estado {est}" + ("; DESCARGA FALLIDA: se relanza por par solo con "
                                                                       "--relanzar-descarga" if descarga_fallida(jobs) else ""))
        if sin_registro:
            informe.append(f"  lanzaría {len(sin_registro)} invocación(es), una por par (I1–I3): "
                           + "; ".join(",".join(g) for g in sin_registro))
        sal.mkdir(parents=True, exist_ok=True)
        with open(sal / "revision_sin_lanzar.txt", "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(informe) + "\n")
        print("\n".join(informe))
        return True
    if previas:
        informe.append(f"  retoma lo registrado: {[(f['servidor'], f['invocacion'], f['intento']) for f in previas]}")
    for g in sin_registro:            # tanda nueva, o lanzamiento que quedó a medias: solo los pares sin registro
        lanzar_intento(c, a, tanda, g, 1, motivo_inicial, dormir)
    final = {}
    while True:
        reg = registro_tanda()
        ultimo = {e: [f for f in reg if e in f["corridas"].split(",")][-1] for e in corridas}
        pendientes = {}
        for e in corridas:
            if e in final and final[e]["invocacion"] == ultimo[e]["invocacion"]:
                continue
            pendientes.setdefault(ultimo[e]["invocacion"], (ultimo[e], []))[1].append(e)
        for inv_id, (row, errs) in pendientes.items():
            gi = contextos(row["servidor"])["gi"]
            etapa(f"[{row['servidor']}] esperando la invocación {inv_id} (consulta cada {a.intervalo} s)")
            # 5 trabajos por corrida + fasterq-dump (el aplanado no se cuenta: puede no figurar en la lista de trabajos)
            inv = esperar(gi, inv_id, 5 * len(row["corridas"].split(",")) + 1, a.intervalo, dormir, atascada=3)
            etapa(f"[{row['servidor']}] verificando y descargando {', '.join(errs)}")
            por, log_id, aplanado_id = salidas_invocacion(gi, inv)
            cache = {}
            for e in errs:
                r = evaluar_corrida(gi, e, por, log_id, aplanado_id, pasos, refs, a.carpeta_ref, cache)
                if r["estado"] == "ok":
                    probs, r["metricas"] = guardar_tanda(gi, a, row["servidor"], inv_id, int(row["intento"]), e, r, plan[e], log_id)
                    if probs:
                        r["estado"], r["problemas"] = "falla", r["problemas"] + probs
                final[e] = {"res": r, "invocacion": inv_id, "servidor": row["servidor"], "intento": int(row["intento"])}
        fallas = [e for e in corridas if final[e]["res"]["estado"] == "falla"]
        relanzar = [e for e in corridas if final[e]["res"]["estado"] == "servidor"]
        descargas = [e for e in corridas if final[e]["res"]["estado"] == "descarga"] if a.relanzar_descarga else []
        if fallas or not (relanzar or descargas):
            break
        for g in grupos_por_paciente(descargas, plan):     # 5b: I2–I5, solo con --relanzar-descarga (I4)
            st = final[g[0]]
            intento = max(final[e]["intento"] for e in g)
            if intento >= MAX_INTENTOS:
                for e in g:
                    final[e]["res"]["estado"] = "falla"
                    final[e]["res"]["problemas"].append(f"descarga fallida en los {MAX_INTENTOS} intentos")
                continue
            fila = [f for f in registro_tanda() if f["invocacion"] == st["invocacion"]][-1]
            mas_grande = set(fila["corridas"].split(",")) - set(g)       # la invocación fallida tenía otras corridas
            srv = st["servidor"] if mas_grande else OTRO[st["servidor"]]   # I5: si ya era del par, al otro servidor
            lanzar_intento(contextos(srv), a, tanda, g, intento + 1,
                           f"falla de la descarga en {st['servidor']} (invocación {st['invocacion']}): {st['res']['motivo']}", dormir)
        for e in relanzar:              # D1: invocación nueva, una sola corrida, en el otro servidor
            st = final[e]
            if st["intento"] >= MAX_INTENTOS:
                st["res"]["estado"] = "falla"
                st["res"]["problemas"].append(f"falla de servidor en los {MAX_INTENTOS} intentos (D1: hasta 5 relanzamientos)")
                continue
            lanzar_intento(contextos(OTRO[st["servidor"]]), a, tanda, [e], st["intento"] + 1,
                           f"falla de servidor en {st['servidor']} (invocación {st['invocacion']}): {st['res']['motivo']}", dormir)
        if not any(final[e]["res"]["estado"] == "servidor" and final[e]["intento"] < MAX_INTENTOS for e in relanzar) \
                and not any(final[e]["res"]["estado"] == "descarga" for e in descargas):
            break
    filas_ver, filas_met, avisos = [], [], []
    for e in corridas:
        st, r = final[e], final[e]["res"]
        resultado = {"ok": "ok", "falla": "FALLA", "servidor": "FALLA DE SERVIDOR (sin relanzar: la tanda tiene otras fallas)",
                     "descarga": ("DESCARGA FALLIDA (sin relanzar: la tanda tiene otras fallas)" if a.relanzar_descarga else
                                  "DESCARGA FALLIDA: para relanzarla por par, volver a correr con --relanzar-descarga")}[r["estado"]]
        filas_ver.append({"corrida": e, "servidor": st["servidor"], "invocacion": st["invocacion"], "intento": st["intento"],
                          "resultado": resultado, "detalle": "; ".join(r["problemas"] + ([r["motivo"]] if r["motivo"] else []))})
        if r.get("metricas"):
            filas_met.append({"corrida": e, "paciente": plan[e]["paciente"], "condicion": plan[e]["condicion"],
                              "serie": plan[e]["serie"], "servidor": st["servidor"], "intento": st["intento"],
                              "pares_referencia": plan[e]["pares_referencia"], **r["metricas"]})
        avisos += [x for x in r["avisos"] if x not in avisos]
        informe.append(f"  {e}: {resultado} (servidor {st['servidor']}, intento {st['intento']}, invocación {st['invocacion']})"
                       + (f" - {filas_ver[-1]['detalle']}" if filas_ver[-1]["detalle"] else ""))
    reg = registro_tanda()
    relanzadas = [f for f in reg if int(f["intento"]) > 1]
    informe += ["", f"Invocaciones de la tanda: {len(reg)} ({len(relanzadas)} relanzamiento(s): D1 o descarga por par)"]
    informe += [f"  {f['servidor']} {f['invocacion']} intento {f['intento']}: {f['corridas']}" + (f" ({f['motivo']})" if f["motivo"] else "")
                for f in reg]
    informe += ["", "Parámetros (D3), valores completados por el servidor:"] + [f"  {x}" for x in sorted(set(avisos))]
    corridas_ok = all(final[e]["res"]["estado"] == "ok" for e in corridas)
    purga_ok = True
    informe.append("")
    if corridas_ok:
        etapa(f"{tanda}: armando la lista de purga")
        purga_ok = purgar_tanda(a, tanda, reg, final, contextos, informe, dormir)
    else:
        informe.append("PURGA: no se purga nada: hay corridas sin verificar (D5-2)")
    # (30/11, T4) una purga incompleta no es una falla de las corridas: mensaje y código propios (4)
    if corridas_ok and purga_ok:
        todo_ok = True
        informe.append(f"RESULTADO: las {len(corridas)} corridas de {tanda} quedaron verificadas y descargadas")
    elif corridas_ok:
        todo_ok = "purga_incompleta"
        informe.append(f"RESULTADO: las {len(corridas)} corridas de {tanda} quedaron verificadas y descargadas; "
                       f"PURGA INCOMPLETA (ver la línea PURGA): volver a correr con --purgar antes de seguir")
    else:
        todo_ok = False
        informe.append("RESULTADO: HAY CORRIDAS CON FALLAS: revisar antes de seguir")
    escribir_tsv(sal / "verificacion.tsv", filas_ver, ["corrida", "servidor", "invocacion", "intento", "resultado", "detalle"])
    escribir_tsv(sal / "metricas.tsv", filas_met, ["corrida", "paciente", "condicion", "serie", "servidor", "intento",
                                                    "pares_referencia", "fastqc_r1", "fastqc_r2", "star_entrada", "star_unicas_pct",
                                                    "star_multi_pct", "fc_asignadas_pct", "flagstat_singletons_pct"])
    with open(sal / "informe.txt", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(informe) + "\n")
    print("\n".join(informe))
    return todo_ok


def correr_tandas(a, conectar, dormir):
    """N2: varias tandas seguidas solo con --purgar; se detiene en la primera que no queda completa
    (corridas con fallas: False; purga incompleta: "purga_incompleta", T4)."""
    for tanda in a.tanda:
        r = correr_tanda(a, tanda, conectar, dormir)
        if r is not True:
            return r
    return True


# ----------------------------------------------------------------------------- main
def main(argv=None, conectar=iw.conectar, dormir=time.sleep):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    modo = ap.add_mutually_exclusive_group(required=True)
    modo.add_argument("--reusadas", action="store_true", help="modo D7: las 6 corridas reusadas")
    modo.add_argument("--preparar-historias", action="store_true", help="N3: historias de producción y GTF")
    modo.add_argument("--tanda", nargs="+", help="tanda(s) del plan (varias solo con --purgar; N2)")
    ap.add_argument("--datos", help="carpeta de datos fuera del repositorio (D6), p. ej. ../datos_seo")
    ap.add_argument("--sin-lanzar", action="store_true", help="solo lee Galaxy y muestra qué haría")
    ap.add_argument("--purgar", action="store_true", help="D5: purga lo no marcado de las tandas verificadas")
    ap.add_argument("--relanzar-descarga", action="store_true",
                    help="(26/11, I4) relanza por par las corridas cuya descarga (fasterq-dump) falló")
    ap.add_argument("--servidores", nargs="+", choices=["org", "eu"], default=["org", "eu"],
                    help="--preparar-historias: servidores (por defecto los dos)")
    ap.add_argument("--servidor", choices=["org", "eu"],
                    help="(10/12) modo de tandas: lanzar la tanda en este servidor en lugar del del plan")
    ap.add_argument("--intervalo", type=int, default=600, help="segundos entre consultas (por defecto 600)")
    ap.add_argument("--salida", default="resultados/produccion_seo/reusadas")
    ap.add_argument("--salida-prod", default=str(SALIDA_PROD))
    ap.add_argument("--salida-tandas", default=str(SALIDA_TANDAS))
    ap.add_argument("--listas", default=str(LISTAS))
    ap.add_argument("--registro", default=str(REGISTRO))
    ap.add_argument("--registro-purgas", default=str(REGISTRO_PURGAS))
    ap.add_argument("--registro-wf", default=str(REGISTRO_WF))
    ap.add_argument("--ga-principal", default=str(GA_PRINCIPAL))
    ap.add_argument("--ga-desde-bam", default=str(GA_DESDE_BAM))
    ap.add_argument("--resumen", default=str(RESUMEN_COMPARACION))
    ap.add_argument("--plan", default=str(PLAN))
    ap.add_argument("--salidas-comparacion", default=str(SALIDAS_COMPARACION))
    ap.add_argument("--fastqc-etapa1", default=str(FASTQC_ETAPA1))
    ap.add_argument("--ref-star", default=str(REF_STAR))
    ap.add_argument("--ref-fc", default=str(REF_FC))
    ap.add_argument("--carpeta-ref", default=str(CARPETA_REF))
    a = ap.parse_args(argv)
    necesita_datos = a.reusadas or a.tanda
    if necesita_datos and not a.datos and not a.sin_lanzar:
        ap.error("--datos es obligatorio (carpeta fuera del repositorio; D6)")
    if a.datos and Path(a.datos).resolve().is_relative_to(Path.cwd().resolve()):
        ap.error("--datos tiene que estar fuera del repositorio (D6), p. ej. ../datos_seo")
    if a.tanda and len(a.tanda) > 1 and not a.purgar:
        ap.error("varias tandas en un mismo comando solo con --purgar (N2: sin purga, el temporal de .org se llena)")
    if a.purgar and not a.tanda:
        ap.error("--purgar es solo para el modo de tandas")
    if a.servidor and (not a.tanda or len(a.tanda) != 1):
        ap.error("--servidor es solo para el modo de tandas, con una sola tanda")
    if a.relanzar_descarga and not a.tanda:
        ap.error("--relanzar-descarga es solo para el modo de tandas")
    ETAPA.update(texto="inicio", tipo="consulta")
    try:
        if a.reusadas:
            ok = correr_reusadas(a, conectar=conectar, dormir=dormir)
        elif a.preparar_historias:
            ok = correr_preparar(a, conectar, dormir)
        else:
            ok = correr_tandas(a, conectar, dormir)
    except Detener as e:
        print(f"DETENIDO: {e}")
        sys.exit(2)
    except Exception as e:                      # P3: falla de comunicación con Galaxy, sin reintento automático
        if not es_falla_comunicacion(e):
            raise
        print(f"DETENIDO: falló la comunicación con Galaxy durante «{ETAPA['texto']}» "
              f"({type(e).__name__}: {str(e)[:300]})")
        print(f"Qué hacer: {QUE_HACER[ETAPA['tipo']]}")
        sys.exit(3)
    sys.exit(0 if ok is True else 4 if ok == "purga_incompleta" else 1)   # T4 (30/11): 4 = purga incompleta


if __name__ == "__main__":
    main()

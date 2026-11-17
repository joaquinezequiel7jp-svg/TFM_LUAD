#!/usr/bin/env python3
"""
Procesamiento por tandas del dataset de Seo et al. (2012) en Galaxy (usegalaxy.org).

Para cada lista de corridas (ERR), en orden:
  1. Sube la lista al historial de trabajo (si no está).
  2. Lanza el workflow LUAD_Seo_RNAseq_conteos:
       - intermedios (FASTQ, BAM) -> almacenamiento de 30 días
       - salidas finales (conteos, resúmenes, MultiQC) -> almacenamiento permanente
  3. Espera a que terminen todos los trabajos.
  4. Descarga las salidas finales a resultados/<tanda>/.
  5. Verifica: todas las corridas de la lista tienen conteos, tasa de alineamiento
     y porcentaje de fragmentos asignados por encima de los umbrales.
  6. Si la verificación pasa, purga los intermedios pesados (FASTQ crudos,
     FASTQ recortados, BAM). Si falla, NO purga y se detiene.
  7. Registra la ejecución en resultados/registro_invocaciones.tsv.

Requisitos:
  pip install bioblend
  Variable de entorno GALAXY_API_KEY con tu clave de API
  (Galaxy -> User Preferences -> Manage API Key).

Uso:
  python procesar_tandas.py tanda_01 tanda_02 tanda_03
      Procesa esas tandas en orden (listas en listas_corridas/<tanda>.txt).

  python procesar_tandas.py --adjuntar piloto a9fe3f44a05ffc45
      Retoma una ejecución ya lanzada (espera, descarga, verifica y purga).

  python procesar_tandas.py --unir
      Une los conteos descargados de todas las tandas en resultados/matriz_conteos.tsv.

Opciones:
  --conservar-intermedios   no purga FASTQ ni BAM (p. ej. pacientes para variantes)
  --sin-purgar-si-falla     (por defecto) nunca purga una tanda que no pasó la verificación
  --min-asignadas 0.5       fracción mínima de fragmentos asignados a genes
  --min-alineamiento 70     porcentaje mínimo de alineamiento global (HISAT2)
  --intervalo 300           segundos entre consultas de estado
  --actualizar-workflow LUAD_Seo_RNAseq_conteos.ga
                            reemplaza el workflow guardado en Galaxy por este archivo
"""
import argparse
import csv
import datetime
import io
import json
import os
import re
import sys
import time
import zipfile
from pathlib import Path

# ---------------------------------------------------------------------------
# Configuración
# ---------------------------------------------------------------------------
GALAXY_URL = "https://usegalaxy.org"
WORKFLOW_NAME = "LUAD_Seo_RNAseq_conteos"
HISTORY_NAME = "TFM LUAD Seo - procesamiento"
GTF_NAME = "gencode.v36.annotation.gtf"
GTF_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
           "release_36/gencode.v36.annotation.gtf.gz")
STORE_PERMANENTE = "corral4"            # Permanent Storage at TACC
STORE_TEMPORAL = "corral4-scratch"      # 30-day Storage at TACC

CARPETA_LISTAS = Path("listas_corridas")
CARPETA_RESULTADOS = Path("resultados")

# Salidas pesadas a purgar, por etiqueta de paso del workflow
PESADAS = {
    "Descarga SRA": ["list_paired", "output_collection", "output_collection_other"],
    "Trimmomatic": ["fastq_out_paired", "fastq_out_unpaired"],
    "HISAT2 hg38canon": ["output_alignments"],
}
# Salidas finales a descargar (etiqueta de salida del workflow -> archivo local)
FINALES = {
    "conteos_por_muestra": "conteos.zip",
    "resumen_featureCounts": "resumen_featureCounts.zip",
    "resumen_hisat2": "resumen_hisat2.zip",
    "log_descarga": "log_descarga.txt",
    "reporte_multiqc": "multiqc.html",
}
ACTIVOS = ("new", "queued", "running", "waiting", "upload")
MALOS = ("error", "paused", "failed", "deleted", "deleting")


def log(msg):
    print(f"[{datetime.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# Lectura de resultados (no requieren conexión a Galaxy)
# ---------------------------------------------------------------------------
def _miembros(zip_path):
    """(identificador ERR, contenido de texto) de cada archivo de un zip de colección."""
    with zipfile.ZipFile(zip_path) as z:
        for nombre in z.namelist():
            if nombre.endswith("/"):
                continue
            m = re.search(r"(ERR\d+)", nombre)
            if m:
                yield m.group(1), z.read(nombre).decode("utf-8", errors="replace")


def leer_resumen_featurecounts(zip_path):
    """{ERR: (asignados, total)} a partir del zip de resúmenes de featureCounts."""
    out = {}
    for err, texto in _miembros(zip_path):
        asignados, total = 0, 0
        for linea in texto.splitlines():
            partes = linea.split("\t")
            if len(partes) < 2 or not partes[1].strip().isdigit():
                continue
            n = int(partes[1])
            total += n
            if partes[0] == "Assigned":
                asignados = n
        out[err] = (asignados, total)
    return out


def leer_resumen_hisat2(zip_path):
    """{ERR: porcentaje de alineamiento global}."""
    out = {}
    for err, texto in _miembros(zip_path):
        m = re.search(r"([\d.]+)% overall alignment rate", texto)
        out[err] = float(m.group(1)) if m else None
    return out


def leer_conteos(zip_path):
    """{ERR: {gen: conteo}}."""
    out = {}
    for err, texto in _miembros(zip_path):
        d = {}
        for linea in texto.splitlines():
            partes = linea.split("\t")
            if len(partes) < 2 or not partes[1].strip().isdigit():
                continue                      # encabezado u otras líneas
            d[partes[0]] = int(partes[1])
        out[err] = d
    return out


def verificar(carpeta, corridas_esperadas, min_asignadas, min_alineamiento):
    """Escribe verificacion.tsv y devuelve (ok, lista de problemas)."""
    fc = leer_resumen_featurecounts(carpeta / FINALES["resumen_featureCounts"])
    hs = {}
    if (carpeta / FINALES["resumen_hisat2"]).exists():
        hs = leer_resumen_hisat2(carpeta / FINALES["resumen_hisat2"])
    conteos = leer_conteos(carpeta / FINALES["conteos_por_muestra"])

    problemas = []
    faltan = sorted(set(corridas_esperadas) - set(conteos))
    sobran = sorted(set(conteos) - set(corridas_esperadas))
    if faltan:
        problemas.append(f"corridas sin conteos: {faltan}")
    if sobran:
        problemas.append(f"conteos de corridas que no están en la lista: {sobran}")

    filas = []
    for err in sorted(set(corridas_esperadas) | set(conteos)):
        asig, tot = fc.get(err, (0, 0))
        frac = asig / tot if tot else 0.0
        alin = hs.get(err)
        ok = err in conteos and frac >= min_asignadas and (alin is None or alin >= min_alineamiento)
        if err in conteos and not ok:
            problemas.append(f"{err}: asignadas {frac:.1%}, alineamiento {alin}%")
        filas.append([err, tot, asig, f"{frac:.4f}", "" if alin is None else alin,
                      len(conteos.get(err, {})), "si" if ok else "NO"])
    with open(carpeta / "verificacion.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["run", "fragmentos_total", "asignados", "frac_asignados",
                    "pct_alineamiento", "n_genes", "ok"])
        w.writerows(filas)
    if not hs:
        problemas.append("aviso: no se encontró el resumen de HISAT2 (no se verificó el alineamiento)")
    criticos = [p for p in problemas if not p.startswith("aviso")]
    return (not criticos), problemas


def unir(carpeta_resultados=CARPETA_RESULTADOS):
    """Une los conteos de todas las tandas en una matriz genes x corridas."""
    matriz, origen = {}, {}
    for zip_path in sorted(carpeta_resultados.glob("*/" + FINALES["conteos_por_muestra"])):
        tanda = zip_path.parent.name
        for err, d in leer_conteos(zip_path).items():
            if err in matriz:
                raise SystemExit(f"{err} aparece en {origen[err]} y en {tanda}")
            matriz[err], origen[err] = d, tanda
    if not matriz:
        raise SystemExit("No hay conteos descargados en " + str(carpeta_resultados))
    genes = list(next(iter(matriz.values())))
    for err, d in matriz.items():
        if list(d) != genes:
            raise SystemExit(f"{err} no tiene los mismos genes en el mismo orden")
    corridas = sorted(matriz)
    salida = carpeta_resultados / "matriz_conteos.tsv"
    with open(salida, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id"] + corridas)
        for g in genes:
            w.writerow([g] + [matriz[e][g] for e in corridas])
    log(f"Matriz escrita: {salida} ({len(genes)} genes x {len(corridas)} corridas)")
    return salida


# ---------------------------------------------------------------------------
# Interacción con Galaxy
# ---------------------------------------------------------------------------
def conectar():
    from bioblend.galaxy import GalaxyInstance
    clave = os.environ.get("GALAXY_API_KEY")
    if not clave:
        raise SystemExit("Definí la variable de entorno GALAXY_API_KEY con tu clave de API de Galaxy.")
    gi = GalaxyInstance(GALAXY_URL, key=clave)
    usuario = gi.users.get_current_user()
    log(f"Conectado a {GALAXY_URL} como {usuario.get('username')}")
    return gi


def historial(gi):
    for h in gi.histories.get_histories(name=HISTORY_NAME):
        if not h.get("deleted"):
            return h["id"]
    h = gi.histories.create_history(HISTORY_NAME)
    gi.make_put_request(f"{gi.url}/histories/{h['id']}",
                        payload={"preferred_object_store_id": STORE_PERMANENTE})
    log(f"Historial creado: {HISTORY_NAME}")
    return h["id"]


def buscar_dataset(gi, hid, nombre):
    for d in gi.histories.show_history(hid, contents=True, deleted=False, visible=True):
        if d.get("name") == nombre and d.get("history_content_type") == "dataset" \
                and d.get("state") in ("ok", "queued", "running", "new"):
            return d["id"]
    return None


def asegurar_gtf(gi, hid):
    did = buscar_dataset(gi, hid, GTF_NAME)
    if not did:
        log("Subiendo la anotación GENCODE v36 desde el FTP de GENCODE...")
        r = gi.make_post_request(f"{gi.url}/tools/fetch", payload={
            "history_id": hid, "auto_decompress": True, "files": [],
            "targets": [{"destination": {"type": "hdas"}, "elements": [
                {"src": "url", "url": GTF_URL, "name": GTF_NAME, "ext": "gtf", "dbkey": "hg38"}]}]})
        did = r["outputs"][0]["id"]
    gi.datasets.wait_for_dataset(did, maxwait=7200)
    return did


def asegurar_lista(gi, hid, tanda):
    archivo = CARPETA_LISTAS / f"{tanda}.txt"
    corridas = [l.strip() for l in archivo.read_text().splitlines() if l.strip()]
    nombre = f"{tanda}.txt"
    did = buscar_dataset(gi, hid, nombre)
    if not did:
        r = gi.tools.paste_content("\n".join(corridas) + "\n", hid, file_name=nombre, file_type="txt")
        did = r["outputs"][0]["id"]
    gi.datasets.wait_for_dataset(did)
    return did, corridas


def workflow(gi, actualizar=None):
    wfs = [w for w in gi.workflows.get_workflows(name=WORKFLOW_NAME) if not w.get("deleted")]
    if actualizar:
        dic = json.loads(Path(actualizar).read_text(encoding="utf-8"))
        if wfs:
            gi.workflows.update_workflow(wfs[0]["id"], workflow=dic)
            log(f"Workflow actualizado desde {actualizar}")
            return wfs[0]["id"]
        wid = gi.workflows.import_workflow_dict(dic)["id"]
        log(f"Workflow importado desde {actualizar}")
        return wid
    if not wfs:
        raise SystemExit(f"No encontré el workflow '{WORKFLOW_NAME}'. Usá --actualizar-workflow archivo.ga")
    return wfs[0]["id"]


def lanzar(gi, wid, hid, lista_id, gtf_id):
    entradas = {"0": {"src": "hda", "id": lista_id}, "1": {"src": "hda", "id": gtf_id}}
    try:
        inv = gi.workflows.invoke_workflow(
            wid, inputs=entradas, history_id=hid, inputs_by="step_index",
            preferred_intermediate_object_store_id=STORE_TEMPORAL,
            preferred_outputs_object_store_id=STORE_PERMANENTE)
    except Exception as e:  # servidor sin soporte para almacenamiento separado
        log(f"Aviso: no se pudo separar intermedios/salidas ({e}); todo va al almacenamiento temporal")
        inv = gi.workflows.invoke_workflow(wid, inputs=entradas, history_id=hid,
                                           inputs_by="step_index",
                                           preferred_object_store_id=STORE_TEMPORAL)
    return inv["id"]


def esperar(gi, inv_id, intervalo):
    while True:
        inv = gi.invocations.show_invocation(inv_id)
        if inv["state"] in ("failed", "cancelled", "cancelling"):
            return False, {"invocacion": inv["state"]}
        estados = gi.invocations.get_invocation_summary(inv_id).get("states", {})
        activos = sum(estados.get(s, 0) for s in ACTIVOS)
        if inv["state"] == "scheduled" and estados and activos == 0:
            malos = {s: n for s, n in estados.items() if s in MALOS}
            return not malos, estados
        log(f"  invocación {inv_id}: {inv['state']}, trabajos {estados}")
        time.sleep(intervalo)


def mapa_pasos(gi, inv):
    """{etiqueta del paso: id del paso de la invocación}."""
    wf = gi.workflows.export_workflow_dict(inv["workflow_id"])
    etiqueta_por_orden = {int(k): (s.get("label") or s.get("name")) for k, s in wf["steps"].items()}
    return {etiqueta_por_orden.get(s["order_index"]): s["id"] for s in inv["steps"]}


def salidas_finales(gi, inv):
    """{etiqueta: (id, 'hda'|'hdca')}, con respaldo para el resumen de HISAT2."""
    out = {k: (v["id"], "hda") for k, v in inv.get("outputs", {}).items()}
    out.update({k: (v["id"], "hdca") for k, v in inv.get("output_collections", {}).items()})
    if "resumen_hisat2" not in out:   # ejecuciones lanzadas con la versión anterior del workflow
        paso = mapa_pasos(gi, inv).get("HISAT2 hg38canon")
        if paso:
            det = gi.invocations.show_invocation_step(inv["id"], paso)
            c = det.get("output_collections", {}).get("summary_file")
            if c:
                out["resumen_hisat2"] = (c["id"], "hdca")
    return out


def descargar(gi, inv, carpeta):
    carpeta.mkdir(parents=True, exist_ok=True)
    for etiqueta, (oid, tipo) in salidas_finales(gi, inv).items():
        if etiqueta not in FINALES:
            continue
        destino = carpeta / FINALES[etiqueta]
        if tipo == "hdca":
            gi.dataset_collections.download_dataset_collection(oid, str(destino))
        else:
            gi.datasets.download_dataset(oid, file_path=str(destino), use_default_filename=False)
        log(f"  descargado {destino}")


def purgar_intermedios(gi, inv):
    pasos = mapa_pasos(gi, inv)
    hid = inv["history_id"]
    purgados = []
    for etiqueta, nombres in PESADAS.items():
        paso = pasos.get(etiqueta)
        if not paso:
            log(f"  aviso: no encontré el paso '{etiqueta}'")
            continue
        det = gi.invocations.show_invocation_step(inv["id"], paso)
        for nombre in nombres:
            c = det.get("output_collections", {}).get(nombre)
            d = det.get("outputs", {}).get(nombre)
            if c:
                gi.make_delete_request(f"{gi.url}/histories/{hid}/contents/dataset_collections/{c['id']}",
                                       params={"recursive": "true", "purge": "true"})
                purgados.append(f"{etiqueta}:{nombre}")
            elif d:
                gi.make_delete_request(f"{gi.url}/histories/{hid}/contents/datasets/{d['id']}",
                                       params={"purge": "true"})
                purgados.append(f"{etiqueta}:{nombre}")
    log(f"  purgados: {', '.join(purgados) or 'nada'}")
    return purgados


def registrar(fila):
    CARPETA_RESULTADOS.mkdir(exist_ok=True)
    reg = CARPETA_RESULTADOS / "registro_invocaciones.tsv"
    nuevo = not reg.exists()
    with open(reg, "a", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        if nuevo:
            w.writerow(["fecha", "tanda", "invocacion", "historial", "estados", "verificacion",
                        "intermedios_purgados"])
        w.writerow(fila)


def procesar(gi, tanda, args, inv_id=None):
    carpeta = CARPETA_RESULTADOS / tanda
    corridas = [l.strip() for l in (CARPETA_LISTAS / f"{tanda}.txt").read_text().splitlines() if l.strip()]
    if inv_id is None:
        wid = workflow(gi, args.actualizar_workflow)
        args.actualizar_workflow = None          # solo la primera vez
        hid = historial(gi)
        gtf = asegurar_gtf(gi, hid)
        lista, corridas = asegurar_lista(gi, hid, tanda)
        inv_id = lanzar(gi, wid, hid, lista, gtf)
        log(f"{tanda}: lanzada la invocación {inv_id} ({len(corridas)} corridas)")
    else:
        log(f"{tanda}: retomando la invocación {inv_id}")

    ok_trabajos, estados = esperar(gi, inv_id, args.intervalo)
    inv = gi.invocations.show_invocation(inv_id)
    log(f"{tanda}: terminó con estados {estados}")
    if not ok_trabajos:
        registrar([datetime.datetime.now().isoformat(timespec="seconds"), tanda, inv_id,
                   inv["history_id"], json.dumps(estados), "trabajos con error", "no"])
        return False

    descargar(gi, inv, carpeta)
    ok, problemas = verificar(carpeta, corridas, args.min_asignadas, args.min_alineamiento)
    for p in problemas:
        log(f"  {p}")
    log(f"{tanda}: verificación {'OK' if ok else 'FALLIDA'} (detalle en {carpeta / 'verificacion.tsv'})")

    purgados = []
    if ok and not args.conservar_intermedios:
        purgados = purgar_intermedios(gi, inv)
    registrar([datetime.datetime.now().isoformat(timespec="seconds"), tanda, inv_id,
               inv["history_id"], json.dumps(estados), "ok" if ok else "fallida",
               ";".join(purgados) or "no"])
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tandas", nargs="*", help="nombres de las listas (sin .txt), en orden")
    ap.add_argument("--adjuntar", nargs=2, metavar=("TANDA", "INVOCACION"))
    ap.add_argument("--unir", action="store_true")
    ap.add_argument("--conservar-intermedios", action="store_true")
    ap.add_argument("--min-asignadas", type=float, default=0.5)
    ap.add_argument("--min-alineamiento", type=float, default=70.0)
    ap.add_argument("--intervalo", type=int, default=300)
    ap.add_argument("--actualizar-workflow", metavar="ARCHIVO_GA")
    args = ap.parse_args()

    if args.unir:
        unir()
        return
    if not args.tandas and not args.adjuntar:
        ap.error("indicá al menos una tanda, --adjuntar o --unir")

    gi = conectar()
    if args.adjuntar:
        if not procesar(gi, args.adjuntar[0], args, inv_id=args.adjuntar[1]):
            sys.exit(1)
    for tanda in args.tandas:
        if not procesar(gi, tanda, args):
            log(f"Me detengo: la tanda {tanda} no pasó la verificación. Revisá antes de seguir.")
            sys.exit(1)
    log("Listo.")


if __name__ == "__main__":
    main()

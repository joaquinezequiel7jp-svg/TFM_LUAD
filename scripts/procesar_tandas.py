#!/usr/bin/env python3
"""
Producción de Seo en Galaxy (usegalaxy.org y usegalaxy.eu). Reescritura del 2026-11-23 según
las decisiones D1–D9 (documentacion/diseno_analisis.md §1, "procesar_tandas.py (reescritura)").
La versión del 21/10 (un servidor, HISAT2, MultiQC) queda en el historial de git.

ETAPA 1 (este archivo, 23/11): partes comunes + modo --reusadas.
Los modos --prueba-descarga (D8) y de tandas se agregan después, sobre las mismas partes.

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
Prueba: python scripts/pruebas/probar_procesar_tandas.py
"""
import argparse
import csv
import datetime
import hashlib
import json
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
MENSAJE_SERVIDOR = "Remote job server indicated a problem"   # falla de servidor (decisión F)
# claves internas o de entradas: las mismas que ignora verificar_galaxy_recortes.py, más las del .ga
IGNORAR_GA = {"__page__", "__rerun_remap_job_id__"} | set(vgr.CLAVES_IGNORADAS)
LINEAS_FC = 60661                            # encabezado + 60 660 genes de GENCODE v36


class Detener(Exception):
    """Falla que detiene el script con un mensaje claro."""


def ahora():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M")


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
    return partes[-2] if len(partes) >= 2 else (tool_id or "")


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
def es_falla_servidor(job, tam_salidas):
    """Las dos fallas de servidor de la decisión F."""
    texto = " ".join(str(job.get(k) or "") for k in ("stderr", "job_stderr", "tool_stderr", "info"))
    if job.get("state") == "error" and MENSAJE_SERVIDOR in texto:
        return "error del servidor remoto"
    if job.get("state") == "ok" and tam_salidas and min(tam_salidas) == 0:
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


def esperar(gi, inv_id, esperados, intervalo, dormir=time.sleep, avisar=print):
    while True:
        inv = gi.invocations.show_invocation(inv_id)
        jobs = gi.jobs.get_jobs(invocation_id=inv_id)
        estados = [j["state"] for j in jobs]
        if inv.get("state") in ("failed", "cancelled"):
            raise Detener(f"invocación {inv_id} en estado {inv['state']}")
        if inv.get("state") == "scheduled" and len(jobs) >= esperados and all(s in TERMINALES for s in estados):
            return inv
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
        falla = es_falla_servidor(job, tam)
        if falla:
            problemas.append(f"{etq}: falla de servidor ({falla}); en --reusadas no se relanza")
            continue
        if job.get("state") != "ok" or any(d.get("state") != "ok" for d in dss) or min(tam) == 0:
            problemas.append(f"{etq}: trabajo {job.get('state')}, salidas {[d.get('state') for d in dss]} {tam} bytes")
            continue
        paso = pasos_bam[etq]
        if job.get("tool_id") != paso["tool_id"]:
            problemas.append(f"{etq}: herramienta {job.get('tool_id')} en lugar de {paso['tool_id']}")
        ga, pj = params_ga(paso), params_job(job)
        dif_a = regla_a(ga, pj)
        if dif_a:
            problemas.append(f"{etq}: R-a: {dif_a}")
        else:
            dif_b, nota = regla_b(herramienta_de(paso["tool_id"]), completados(ga, pj), f"{err} {job['id']}", carpeta_ref)
            if dif_b:
                problemas.append(f"{etq}: R-b: {dif_b}")
            else:
                avisos.append(f"{etq}: R-b {nota}")
        if etq == "featureCounts":
            dif_c = regla_c(job, ref_fc)
            if dif_c:
                problemas.append(f"featureCounts: R-c (contra el trabajo con Singleton del 21/11): {dif_c}")
    return problemas, trabajos, avisos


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
                   "STAR": {k: i["star_job"].get(k) for k in ("id", "tool_id", "params")},
                   "descarga": ({k: i["descarga"].get(k) for k in ("id", "tool_id", "params")} if i.get("descarga") else None),
                   "control_descarga": control_descarga(err, i["ref"], a.fastqc_etapa1)[1],
                   **{etq: {k: j.get(k) for k in ("id", "tool_id", "params")} for etq, j in trabajos.items()}},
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
            col = gi.histories.create_dataset_collection(historia, {
                "collection_type": "list", "name": f"reusadas_BAM_{servidor}",
                "element_identifiers": [{"name": e, "src": "hda", "id": i["bam"]["id"]} for e, i in sorted(info.items())]})
            inv_id = lanzar(gi, wid, historia, {"0": {"src": "hdca", "id": col["id"]}, "1": {"src": "hda", "id": gtf["id"]}},
                            servidor)
            anotar(a.registro, {"fecha": ahora(), "modo": "reusadas", "tanda": "reusadas", "servidor": servidor,
                                "historia": historia, "workflow": "LUAD_Seo_produccion_desde_BAM_v1", "workflow_id": wid,
                                "sha256_ga": huella, "invocacion": inv_id, "corridas": ",".join(sorted(info)),
                                "intento": "1", "motivo": ""}, CAMPOS_REGISTRO)
            informe.append(f"  lanzada la invocación {inv_id} (colección {col['id']})")
            print("\n".join(informe[-1:]))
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


# ----------------------------------------------------------------------------- main
def main(argv=None, conectar=iw.conectar, dormir=time.sleep):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reusadas", action="store_true", help="modo D7 (único modo escrito en esta etapa)")
    ap.add_argument("--datos", help="carpeta de datos fuera del repositorio (D6), p. ej. ../datos_seo")
    ap.add_argument("--sin-lanzar", action="store_true", help="solo lee Galaxy y muestra qué lanzaría")
    ap.add_argument("--intervalo", type=int, default=600, help="segundos entre consultas (por defecto 600)")
    ap.add_argument("--salida", default="resultados/produccion_seo/reusadas")
    ap.add_argument("--registro", default=str(REGISTRO))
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
    if not a.reusadas:
        ap.error("en esta etapa solo está escrito el modo --reusadas")
    if not a.datos and not a.sin_lanzar:
        ap.error("--datos es obligatorio (carpeta fuera del repositorio; D6)")
    if a.datos and Path(a.datos).resolve().is_relative_to(Path.cwd().resolve()):
        ap.error("--datos tiene que estar fuera del repositorio (D6), p. ej. ../datos_seo")
    try:
        ok = correr_reusadas(a, conectar=conectar, dormir=dormir)
    except Detener as e:
        print(f"DETENIDO: {e}")
        sys.exit(2)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

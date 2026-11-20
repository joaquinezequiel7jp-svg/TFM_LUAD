#!/usr/bin/env python3
"""
Verifica por código los resultados de la comparación de recortes en Galaxy
(workflow LUAD_Seo_comparacion_recortes_v1: ramas T0, T1, T4 -> STAR -> featureCounts).

Por qué hace falta: la invocación quedó incompleta (fallas de infraestructura),
hubo relanzamientos manuales fuera de la invocación, y un relanzamiento quedó
"ok" con el BAM vacío. Este script no confía en el estado de Galaxy ni en la
bitácora: reconstruye desde la procedencia de cada job qué rama y qué muestra
procesó, y comprueba para cada uno:

  - estado ok y salidas NO vacías (BAM, log y conteos de STAR; conteos y
    resumen de featureCounts);
  - misma herramienta y versión que el paso del workflow (.ga);
  - mismos parámetros que el job original de la invocación para ese paso
    (se ignoran solo las referencias a datasets de entrada);
  - para featureCounts, que el BAM que usó venga de un STAR válido.

Rama y muestra se deducen de la procedencia, no del nombre que uno le puso:
  rama  = T1 o T4 si la entrada de STAR la produjo el Trimmomatic de ese paso
          de la invocación; T0 si la entrada es el FASTQ crudo.
  muestra = código ERR del nombre del dataset de entrada.

Combinación corrida en otro servidor (agregado el 2026-11-18): T0 de ERR164568
falló cuatro veces en usegalaxy.org y se corrió en usegalaxy.eu, fuera de la
invocación. Con --externo-url y --externo-historia el script lee también los
jobs de STAR y featureCounts de esa historia y los evalúa igual que los demás,
con dos diferencias:
  - STAR externo: sus parámetros se comparan con la referencia guardada de
    .org (--referencia-externa, por defecto
    galaxy/parametros_referencia_STAR_T0_ERR164568_org.json), porque no hay un
    job de la invocación en ese servidor;
  - featureCounts externo: se compara con el featureCounts de la invocación de
    su rama, como cualquier relanzamiento manual.
  La muestra sale del nombre del dataset de entrada o, si no lo tiene, de los
  parámetros del job que lo creó (la accesión de fasterq_dump). Los
  identificadores del servidor externo llevan delante su alias (p. ej. "eu:").

Salidas (en --salida):
  registros_galaxy.json     todo lo leído de Galaxy (permite repetir la
                            evaluación sin conexión con --desde-json)
  jobs_verificados.tsv      una fila por job de STAR y featureCounts, con cada control
  resumen_por_muestra.tsv   una fila por rama y muestra: ¿hay un STAR y un
                            featureCounts válidos? cuáles usar
  verificacion_galaxy.txt   informe legible

Uso (desde la carpeta TFM_LUAD, con el entorno de conda que tiene GALAXY_API_KEY):
  python scripts/verificar_galaxy_recortes.py --invocacion bb7b0b4a0228886a \
      --salida resultados/comparacion_recortes/verificacion
  python scripts/verificar_galaxy_recortes.py --desde-json <registros_galaxy.json> --salida <carpeta>
  Con la combinación de usegalaxy.eu (clave de .eu en la variable GALAXY_API_KEY_EU):
  python scripts/verificar_galaxy_recortes.py --desde-json <registros_galaxy.json> \
      --externo-url https://usegalaxy.eu --externo-historia 11ac94870d0bb33a0ed5ed4298cc1e42 \
      --salida resultados/comparacion_recortes/verificacion
Prueba: python scripts/pruebas/probar_verificar_galaxy_recortes.py
"""
import argparse
import copy
import csv
import json
import os
import re
import sys
from datetime import datetime
from pathlib import Path

WORKFLOW = Path("galaxy/workflows/LUAD_Seo_comparacion_recortes_v1.ga")
RAMAS = ["T0", "T1", "T4"]
# Parámetros que son referencias a datasets de entrada o datos internos del job:
# se ignoran al comparar (todo lo demás tiene que coincidir).
CLAVES_IGNORADAS = {"singlePaired", "alignment", "__workflow_invocation_uuid__", "chromInfo",
                    "dbkey", "__input_ext", "__job_resource", "__use_cached_job__"}
SALIDAS_STAR = ["mapped_reads", "output_log", "reads_per_gene"]
SALIDAS_FC = ["output_short", "output_summary"]


# ------------------------------------------------------------------ lectura de Galaxy
def recolectar(url, clave, invocacion):
    from bioblend.galaxy import GalaxyInstance
    gi = GalaxyInstance(url, key=clave)
    inv = gi.invocations.show_invocation(invocacion)
    hist = inv["history_id"]
    pasos = {}
    for st in inv["steps"]:
        d = gi.invocations.show_invocation_step(invocacion, st["id"])
        pasos[st.get("workflow_step_label") or str(st["order_index"])] = [j["id"] for j in d.get("jobs", [])]
    jobs, datasets = {}, {}
    for j in gi.jobs.get_jobs(history_id=hist, limit=2000):
        if not re.search(r"/(rna_star|featurecounts|trimmomatic)/", j["tool_id"]):
            continue
        f = gi.jobs.show_job(j["id"], full_details=True)
        jobs[j["id"]] = {k: f.get(k) for k in ("id", "tool_id", "state", "create_time", "params", "inputs", "outputs")}
        for io in list((f.get("inputs") or {}).values()) + list((f.get("outputs") or {}).values()):
            if io.get("src") == "hda" and io["id"] not in datasets:
                ds = gi.datasets.show_dataset(io["id"])
                datasets[io["id"]] = {k: ds.get(k) for k in ("id", "hid", "name", "state", "file_size", "creating_job")}
    return {"invocacion": invocacion, "historia": hist, "leido": datetime.now().isoformat(timespec="seconds"),
            "pasos": pasos, "jobs": jobs, "datasets": datasets}


def recolectar_externo(url, clave, historia, alias, referencia):
    """Jobs de STAR, featureCounts, Trimmomatic y fasterq_dump de una historia de otro
    servidor. Los ids llevan delante el alias para que no choquen con los de .org."""
    from bioblend.galaxy import GalaxyInstance
    gi = GalaxyInstance(url, key=clave)
    pre = f"{alias}:"
    jobs, datasets = {}, {}
    for j in gi.jobs.get_jobs(history_id=historia, limit=2000):
        if not re.search(r"/(rna_star|featurecounts|trimmomatic|fasterq_dump)/", j["tool_id"]):
            continue
        f = gi.jobs.show_job(j["id"], full_details=True)
        reg = {k: f.get(k) for k in ("id", "tool_id", "state", "create_time", "params", "inputs", "outputs")}
        reg["id"] = pre + reg["id"]
        for lado in ("inputs", "outputs"):
            nuevo = {}
            for k, io in (reg.get(lado) or {}).items():
                io = dict(io)
                if io.get("src") == "hda":
                    if pre + io["id"] not in datasets:
                        ds = gi.datasets.show_dataset(io["id"])
                        d = {k2: ds.get(k2) for k2 in ("id", "hid", "name", "state", "file_size", "creating_job")}
                        d["id"] = pre + d["id"]
                        d["creating_job"] = pre + d["creating_job"] if d.get("creating_job") else None
                        datasets[d["id"]] = d
                    io["id"] = pre + io["id"]
                nuevo[k] = io
            reg[lado] = nuevo
        jobs[reg["id"]] = reg
    return {"alias": alias, "url": url, "historia": historia, "leido": datetime.now().isoformat(timespec="seconds"),
            "referencia_star": referencia, "jobs": jobs, "datasets": datasets}


# ------------------------------------------------------------------ evaluación (sin red)
def _limpiar(x):
    """Quita referencias a datasets ({'values': [...]}, {'id':..,'src':..}) para comparar parámetros."""
    if isinstance(x, str):
        try:
            x = json.loads(x)
        except (ValueError, TypeError):
            return x
    if isinstance(x, dict):
        if "values" in x or "src" in x:
            return "<dataset>"
        return {k: _limpiar(v) for k, v in x.items() if k not in CLAVES_IGNORADAS}
    if isinstance(x, list):
        return [_limpiar(v) for v in x]
    return x


def _parametros(job):
    p = copy.deepcopy(job.get("params") or {})
    return _limpiar({k: v for k, v in p.items() if k not in CLAVES_IGNORADAS})


def _diferencias(a, b, pre=""):
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            out += _diferencias(a.get(k), b.get(k), f"{pre}{k}|")
        return out
    return [] if a == b else [pre.rstrip("|")]


def evaluar(reg, herramientas_workflow):
    jobs, ds, pasos = dict(reg["jobs"]), dict(reg["datasets"]), reg["pasos"]
    paso_de_job = {jid: et for et, ids in pasos.items() for jid in ids}
    externo_de_job, ref_externa = {}, {}
    for ex in reg.get("externos", []):
        jobs.update(ex["jobs"]); ds.update(ex["datasets"])
        for jid in ex["jobs"]:
            externo_de_job[jid] = ex["alias"]
        ref_externa[ex["alias"]] = ex.get("referencia_star")

    def entrada(job, patron):
        for k, v in (job.get("inputs") or {}).items():
            if re.search(patron, k):
                return ds.get(v["id"])
        return None

    def tam(job, nombre):
        o = (job.get("outputs") or {}).get(nombre)
        d = ds.get(o["id"]) if o else None
        return d["file_size"] if d and d.get("file_size") is not None else 0

    # Referencia de parámetros: el job original de la invocación de cada paso (el primero en estado ok, si hay)
    referencia = {}
    for et, ids in pasos.items():
        cand = [jobs[i] for i in ids if i in jobs]
        if cand:
            ok = [j for j in cand if j["state"] == "ok"]
            referencia[et] = _parametros((ok or cand)[0])

    filas = []
    star_info = {}
    for j in sorted(jobs.values(), key=lambda x: x["create_time"]):
        tipo = "STAR" if "/rna_star/" in j["tool_id"] else "featureCounts" if "/featurecounts/" in j["tool_id"] else None
        if tipo is None:
            continue
        if tipo == "STAR":
            e = entrada(j, r"input1$|input\|")
            crea = e.get("creating_job") if e else None
            m_err = re.search(r"ERR\d+", (e or {}).get("name") or "")
            if not m_err and crea in jobs:   # p. ej. en .eu: accesión en los parámetros de fasterq_dump
                m_err = re.search(r"ERR\d+", json.dumps(jobs[crea].get("params") or {}))
            muestra = m_err.group(0) if m_err else "?"
            rama = "T0"
            if crea and crea in jobs and "/trimmomatic/" in jobs[crea]["tool_id"]:
                et = paso_de_job.get(crea, "")
                rama = "T1" if et.endswith("T1") else "T4" if et.endswith("T4") else "?"
            salidas_ok = all(tam(j, s) > 0 for s in SALIDAS_STAR)
            star_valido_previo = True
            fuera = False
        else:
            bam = entrada(j, r"^alignment$")
            sj = jobs.get(bam.get("creating_job")) if bam else None
            si = star_info.get(sj["id"]) if sj else None
            rama, muestra = (si["rama"], si["muestra"]) if si else ("?", "?")
            # (2026-11-18) BAM que no produjo ningún STAR leído (p. ej. el piloto con HISAT2): fuera de la comparación
            fuera = bam is not None and sj is None
            salidas_ok = all(tam(j, s) > 0 for s in SALIDAS_FC)
            star_valido_previo = bool(si and si["valido"])
        paso = f"{tipo} {rama}"
        version_ok = j["tool_id"] == herramientas_workflow.get(paso)
        alias = externo_de_job.get(j["id"])
        if alias and tipo == "STAR":
            ref = ref_externa.get(alias)
            dif = (_diferencias(_parametros(j), _parametros({"params": ref["params"]})) if ref else ["sin referencia"])
            if ref and ref.get("tool_id") and ref["tool_id"] != j["tool_id"]:
                version_ok = False
        else:
            dif = _diferencias(_parametros(j), referencia[paso]) if paso in referencia else ["sin referencia"]
        valido = j["state"] == "ok" and salidas_ok and version_ok and not dif and star_valido_previo
        fila = {"paso": tipo, "rama": rama, "muestra": muestra, "job": j["id"],
                "origen": ("invocacion" if j["id"] in paso_de_job else f"externo ({alias})" if alias else "manual"),
                "estado": j["state"],
                "creado": j["create_time"][:16], "salidas_no_vacias": salidas_ok, "version_ok": version_ok,
                "parametros_ok": not dif, "parametros_distintos": ";".join(dif[:10]),
                "entrada_valida": star_valido_previo, "valido": valido, "fuera_de_comparacion": fuera}
        if tipo == "STAR":
            fila["bam_bytes"] = tam(j, "mapped_reads")
            star_info[j["id"]] = fila
        filas.append(fila)

    muestras = sorted({f["muestra"] for f in filas if f["paso"] == "STAR" and f["muestra"] != "?"})
    resumen = []
    for r in RAMAS:
        for m in muestras:
            st = [f for f in filas if f["paso"] == "STAR" and f["rama"] == r and f["muestra"] == m]
            fc = [f for f in filas if f["paso"] == "featureCounts" and f["rama"] == r and f["muestra"] == m]
            st_ok = [f for f in st if f["valido"]]
            fc_ok = [f for f in fc if f["valido"]]
            if fc_ok:
                estado = "completo"
            elif st_ok:
                estado = "falta featureCounts" if not any(f["estado"] in ("new", "queued", "running") for f in fc) else "featureCounts en curso"
            elif any(f["estado"] in ("new", "queued", "running") for f in st):
                estado = "STAR en curso"
            else:
                estado = "falta STAR válido"
            resumen.append({"rama": r, "muestra": m, "estado": estado,
                            "star_jobs": len(st), "star_validos": len(st_ok), "fc_jobs": len(fc), "fc_validos": len(fc_ok),
                            "star_a_usar": st_ok[-1]["job"] if st_ok else "", "fc_a_usar": fc_ok[-1]["job"] if fc_ok else "",
                            "servidor_star": (externo_de_job.get(st_ok[-1]["job"], "org") if st_ok else "")})
    return filas, resumen


def herramientas_del_workflow(ruta):
    w = json.loads(Path(ruta).read_text(encoding="utf-8"))
    return {s["label"]: s["tool_id"] for s in w["steps"].values() if s.get("tool_id") and s.get("label")}


def escribir(filas, resumen, reg, salida):
    salida.mkdir(parents=True, exist_ok=True)
    for nombre, tabla in (("jobs_verificados.tsv", filas), ("resumen_por_muestra.tsv", resumen)):
        campos = list(dict.fromkeys(k for f in tabla for k in f))
        with open(salida / nombre, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t")
            w.writeheader(); w.writerows(tabla)
    completos = sum(r["estado"] == "completo" for r in resumen)
    inf = [f"Verificación de la comparación de recortes - invocación {reg['invocacion']} (leído {reg['leido']})",
           f"Combinaciones rama x muestra: {len(resumen)} | completas (STAR y featureCounts válidos): {completos}"]
    for ex in reg.get("externos", []):
        ref = ex.get("referencia_star") or {}
        inf.append(f"Servidor externo '{ex['alias']}': {ex['url']}, historia {ex['historia']} (leído {ex['leido']}); "
                   f"{len(ex['jobs'])} jobs leídos; STAR comparado con la referencia: {ref.get('origen', 'SIN REFERENCIA')}")
    inf.append("")
    inf.append("rama  muestra     estado                    STAR válidos/jobs  featureCounts válidos/jobs")
    for r in resumen:
        inf.append(f"{r['rama']:5} {r['muestra']:11} {r['estado']:25} {r['star_validos']}/{r['star_jobs']:<17} {r['fc_validos']}/{r['fc_jobs']}")
    fuera = [f for f in filas if f.get("fuera_de_comparacion")]
    malos = [f for f in filas if f["estado"] == "ok" and not f["valido"] and not f.get("fuera_de_comparacion")]
    inf += ["", "Jobs en estado 'ok' que NO son válidos (Galaxy dice ok, pero algo no cuadra):"]
    inf += [f"  {f['paso']} {f['rama']} {f['muestra']} job {f['job']}: "
            + ", ".join(x for x, c in (("salidas vacías", not f["salidas_no_vacias"]), ("otra versión", not f["version_ok"]),
                                       (f"parámetros distintos ({f['parametros_distintos']})", not f["parametros_ok"]),
                                       ("su BAM no es de un STAR válido", not f["entrada_valida"])) if c)
            for f in malos] or ["  Ninguno."]
    inf += ["", "featureCounts fuera de la comparación (su BAM no lo produjo ningún STAR de la historia; "
            "p. ej. los del piloto con HISAT2):"]
    inf += [f"  job {f['job']} (creado {f['creado']}, estado {f['estado']})" for f in fuera] or ["  Ninguno."]
    (salida / "verificacion_galaxy.txt").write_text("\n".join(inf) + "\n", encoding="utf-8")
    return completos


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--invocacion")
    ap.add_argument("--desde-json")
    ap.add_argument("--salida", required=True)
    ap.add_argument("--url", default="https://usegalaxy.org")
    ap.add_argument("--workflow", default=str(WORKFLOW))
    ap.add_argument("--externo-url", help="servidor de una combinación corrida fuera de la invocación (p. ej. https://usegalaxy.eu)")
    ap.add_argument("--externo-historia", help="id de la historia en ese servidor")
    ap.add_argument("--externo-alias", default="eu")
    ap.add_argument("--externo-clave-var", default="GALAXY_API_KEY_EU",
                    help="variable de entorno con la clave de API de ese servidor")
    ap.add_argument("--referencia-externa", default="galaxy/parametros_referencia_STAR_T0_ERR164568_org.json")
    ap.add_argument("--externo-desde-json", help="registros de un servidor externo ya leídos (para pruebas o sin conexión)")
    a = ap.parse_args()
    salida = Path(a.salida)
    if a.desde_json:
        reg = json.loads(Path(a.desde_json).read_text(encoding="utf-8"))
    else:
        if not a.invocacion:
            sys.exit("Falta --invocacion (o --desde-json).")
        clave = os.environ.get("GALAXY_API_KEY")
        if not clave:
            sys.exit("Definí la variable de entorno GALAXY_API_KEY con tu clave de API de Galaxy.")
        print("Leyendo jobs y datasets de Galaxy (puede tardar unos minutos)...")
        reg = recolectar(a.url, clave, a.invocacion)
        salida.mkdir(parents=True, exist_ok=True)
        (salida / "registros_galaxy.json").write_text(json.dumps(reg, indent=1), encoding="utf-8")
    if a.externo_desde_json or a.externo_url:
        if a.externo_desde_json:
            ex = json.loads(Path(a.externo_desde_json).read_text(encoding="utf-8"))
        else:
            if not a.externo_historia:
                sys.exit("Falta --externo-historia.")
            ruta_ref = Path(a.referencia_externa)
            if not ruta_ref.exists():
                sys.exit(f"No existe la referencia de parámetros: {ruta_ref}")
            clave_ex = os.environ.get(a.externo_clave_var)
            if not clave_ex:
                sys.exit(f"Definí la variable de entorno {a.externo_clave_var} con tu clave de API de {a.externo_url}.")
            print(f"Leyendo la historia {a.externo_historia} de {a.externo_url}...")
            ex = recolectar_externo(a.externo_url, clave_ex, a.externo_historia, a.externo_alias,
                                    json.loads(ruta_ref.read_text(encoding="utf-8")))
        reg["externos"] = [e for e in reg.get("externos", []) if e["alias"] != ex["alias"]] + [ex]
        salida.mkdir(parents=True, exist_ok=True)
        (salida / "registros_galaxy.json").write_text(json.dumps(reg, indent=1), encoding="utf-8")
    filas, resumen = evaluar(reg, herramientas_del_workflow(a.workflow))
    completos = escribir(filas, resumen, reg, salida)
    print(f"Listo: {completos} de {len(resumen)} combinaciones completas. Informe en {salida / 'verificacion_galaxy.txt'}")


if __name__ == "__main__":
    main()

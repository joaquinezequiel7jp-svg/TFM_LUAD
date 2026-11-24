#!/usr/bin/env python3
"""
Prueba de scripts/procesar_tandas.py (etapa 1: modo --reusadas) con un Galaxy simulado.

Usa los workflows reales del repositorio (galaxy/workflows/*.ga) y la referencia real de STAR
(galaxy/parametros_referencia_STAR_T0_ERR164568_org.json). Los parámetros de los trabajos de
featureCounts y flagstat simulados se arman a partir del .ga, en el formato que devuelve
Galaxy (valores de primer nivel como texto JSON). Todo lo demás (BAM, GTF, conteos) es inventado.
(24/11) El simulador imita lo que devuelve la API real (comprobado en usegalaxy.org): la invocación
termina en "completed"; el mensaje de una falla del servidor está en el misc_info del dataset de
salida; el trabajo no trae tool_version; flagstat no completa ningún parámetro. Además, el
escenario R usa respuestas reales guardadas en scripts/pruebas/datos/respuestas_galaxy_reales.json.

Escenarios:
  A  --sin-lanzar: informa 5 BAM en .org y 1 en .eu, historias y GTF; no crea nada en Galaxy
     ni en el registro.
  B  corrida completa: 6 corridas ok; control 21/11 "idénticos" en las 3 que lo tienen; 10
     archivos por corrida (con origen.tsv y trabajos.json); registro con 2 invocaciones;
     invocación con intermedios al temporal y salidas al permanente de cada servidor y la
     colección nombrada por ERR; referencias R-b creadas (featureCounts sin completados;
     flagstat con addthreads).
  C  volver a correrlo: retoma las invocaciones registradas, sin crear nada nuevo.
  D  featureCounts con only_both_ends = true en una corrida: FALLA (R-a y R-c) y no se guarda.
  E  flagstat de .eu con un valor completado (addthreads) que el de .org no tiene: FALLA por R-b.
  F  flagstat con el error del servidor remoto: FALLA, "no se relanza".
  G  un BAM purgado: se detiene antes de lanzar, nombrando la corrida.
  H  el plan no tiene las mismas reusadas: se detiene.
  I  conteos distintos de los del 21/11: FALLA "DISTINTOS".
  J  --datos dentro del repositorio: error.
  K  la historia no tiene un GTF del tamaño correcto: se detiene.
  L  flagstat sin la línea de singletons: FALLA de formato.
  M  flagstat "ok" con salida vacía: FALLA como falla de servidor.
  N  el .ga cambió desde la importación: se detiene.
  (23/11, aprobado: descarga completa y log de la descarga por la procedencia)
  B  además: log_descarga.txt en cada carpeta (11 archivos), bajado una sola vez por trabajo de
     fasterq-dump (en .org, uno para las 5 corridas) y con "menciona <ERR>: sí".
  O  el FastQC de la etapa 1 de una corrida no coincide con la referencia del plan: se detiene
     antes de lanzar, nombrando la corrida (3b).
  P  el log de la etapa 1 de .org fue purgado: las 5 corridas de .org siguen ok, con el log
     "NO DISPONIBLE" y el motivo; la de .eu, con su log.
  Q  el plan no tiene pares de referencia: se detiene pidiendo regenerarlo con NCBI.
  (24/11, corrección de los errores encontrados en el control)
  R  respuestas reales: la invocación "completed" de --reusadas termina la espera; el STAR que falló
     el 9/11 se reconoce como falla de servidor por el misc_info de su salida; el flagstat real
     cumple R-a contra el .ga; trabajos.json guarda la versión sacada del tool_id.

Uso (desde la carpeta TFM_LUAD): python scripts/pruebas/probar_procesar_tandas.py
"""
import contextlib
import copy
import csv
import hashlib
import io
import json
import shutil
import sys
import tempfile
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(RAIZ / "scripts"))
import procesar_tandas as pt  # noqa: E402

GA_P = RAIZ / "galaxy" / "workflows" / "LUAD_Seo_produccion_v1.ga"
GA_B = RAIZ / "galaxy" / "workflows" / "LUAD_Seo_produccion_desde_BAM_v1.ga"
REF_STAR = RAIZ / "galaxy" / "parametros_referencia_STAR_T0_ERR164568_org.json"
CORRIDAS = {"ERR164577": "org", "ERR164492": "org", "ERR164586": "org", "ERR164505": "org", "ERR164486": "org",
            "ERR164568": "eu"}
CON_SINGLETON = ["ERR164568", "ERR164577", "ERR164486"]
N_GENES = 60660

n_ok = n_falla = 0
TEMPORALES = []


def comprobar(desc, cond, detalle=""):
    global n_ok, n_falla
    if cond:
        n_ok += 1
        print(f"  OK    {desc}")
    else:
        n_falla += 1
        print(f"  FALLA {desc}" + (f"\n        {str(detalle)[:900]}" if detalle else ""))


def tsv(p, filas, campos):
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(filas)


def leer(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def conteos(semilla):
    return "Geneid\tRNA STAR on dataset: mapped.bam\n" + "".join(f"ENSG{i:011d}.1\t{(i * semilla) % 97}\n" for i in range(N_GENES))


def params_desde_ga(paso, ent):
    """tool_state del .ga -> params de un trabajo, como los devuelve Galaxy."""
    e = json.loads(paso["tool_state"])

    def conv(x):
        if isinstance(x, dict):
            if x.get("__class__") in ("ConnectedValue", "RuntimeValue"):
                return {"values": [{"id": ent, "src": "hda"}]}
            return {k: conv(v) for k, v in x.items()}
        return x
    return {k: json.dumps(conv(v)) for k, v in e.items() if k not in ("__page__", "__rerun_remap_job_id__")}


class Componente:
    def __init__(self, g):
        self.g = g


class Galaxy:
    """Galaxy simulado de un servidor. 'cambio(tipo, err, objeto)' permite alterar lo que produce."""

    def __init__(self, servidor, mundo, cambio):
        self.servidor, self.m, self.cambio = servidor, mundo, cambio
        self.url = f"https://{servidor}.simulado/api"
        self.llamadas = []
        self.jobs = self.datasets = self.histories = self.invocations = self.dataset_collections = self
        self.contador = 0
        self.consultas = {}

    def nuevo(self, pre):
        self.contador += 1
        return f"{self.servidor}-{pre}{self.contador}"

    # --- jobs
    def show_job(self, jid, full_details=False):
        return copy.deepcopy(self.m["jobs"][jid])

    def get_jobs(self, invocation_id=None, **kw):
        return [{"id": j, "state": self.m["jobs"][j]["state"]} for j in self.m["invocaciones"][invocation_id]["jobs"]]

    # --- datasets
    def show_dataset(self, did):
        return copy.deepcopy(self.m["datasets"][did])

    def download_dataset(self, did, file_path, use_default_filename=False):
        self.m.setdefault("descargas", []).append(did)
        Path(file_path).write_text(self.m["datasets"][did]["contenido"], encoding="utf-8")
        return file_path

    # --- histories
    def show_history(self, hid, contents=False, deleted=False):
        return [{"id": d, "name": self.m["datasets"][d]["name"], "history_content_type": "dataset"}
                for d in self.m["historias"][hid]]

    def create_dataset_collection(self, hid, desc):
        self.llamadas.append(("coleccion", desc))
        cid = self.nuevo("hdca")
        self.m["colecciones"][cid] = {e["name"]: e["id"] for e in desc["element_identifiers"]}
        return {"id": cid}

    # --- invocations
    def make_post_request(self, url, payload):
        self.llamadas.append(("invocacion", url, payload))
        elems = self.m["colecciones"][payload["inputs"]["0"]["id"]]
        _, pasos = pt.pasos_ga(GA_B)
        jobs, salidas = [], {"fc_conteos": {}, "fc_resumen": {}, "flagstat": {}}
        for err in elems:
            jf = self.nuevo("job")
            self.m["jobs"][jf] = {"id": jf, "state": "ok", "tool_id": pasos["featureCounts"]["tool_id"],
                                  "params": params_desde_ga(pasos["featureCounts"], "x")}
            jg = self.nuevo("job")
            pf = params_desde_ga(pasos["flagstat"], "x")     # como en .org, el servidor no completa nada
            self.m["jobs"][jg] = {"id": jg, "state": "ok", "tool_id": pasos["flagstat"]["tool_id"], "params": pf}
            semilla = self.m["semillas"][err]
            for s, j, cont in (("fc_conteos", jf, conteos(semilla)),
                               ("fc_resumen", jf, "Status\tmapped.bam\nAssigned\t100\nUnassigned_NoFeatures\t5\n"),
                               ("flagstat", jg, "200 + 0 in total (QC-passed reads + QC-failed reads)\n"
                                                "7 + 0 singletons (3.50% : N/A)\n")):
                did = self.nuevo("hda")
                self.m["datasets"][did] = {"id": did, "state": "ok", "file_size": len(cont), "creating_job": j,
                                           "contenido": cont, "name": s, "history_id": payload["history_id"]}
                salidas[s][err] = did
            jobs += [jf, jg]
            self.cambio("despues_de_crear", err, {"g": self, "jf": jf, "jg": jg, "salidas": salidas})
        cols = {}
        for s, d in salidas.items():
            cid = self.nuevo("hdca")
            self.m["colecciones"][cid] = d
            cols[s] = {"id": cid, "src": "hdca"}
        iid = self.nuevo("inv")
        self.m["invocaciones"][iid] = {"id": iid, "jobs": jobs, "output_collections": cols, "consultas": 0}
        return {"id": iid}

    def show_invocation(self, iid):
        inv = self.m["invocaciones"][iid]
        inv["consultas"] += 1
        if inv["consultas"] > 50:            # si la espera no reconoce el estado final, la prueba falla en vez de colgarse
            raise pt.Detener("la espera no termina (más de 50 consultas)")
        estado = "ready" if inv["consultas"] == 1 else "completed"      # Galaxy 26 (24/11)
        return {"id": iid, "state": estado, "output_collections": inv["output_collections"]}

    # --- collections
    def show_dataset_collection(self, cid):
        return {"elements": [{"element_identifier": e, "object": {"id": d}} for e, d in self.m["colecciones"][cid].items()]}


PARES = {e: str(30_000_000 + 1000 * i) for i, e in enumerate(sorted(CORRIDAS))}


def armar(tmp, cambio=lambda *a: None, plan_sin=None, sha_mal=False, sin_referencia=False, fastqc_mal=None):
    """Archivos de entrada en tmp y un 'conectar' con un Galaxy simulado por servidor."""
    ref = json.loads(REF_STAR.read_text(encoding="utf-8"))
    _, pp = pt.pasos_ga(GA_P)
    mundos, filas_res = {}, []
    for s in ("org", "eu"):
        m = {"jobs": {}, "datasets": {}, "historias": {f"{s}-hist": []}, "colecciones": {}, "invocaciones": {},
             "semillas": {}}
        gtf = f"{s}-gtf"
        m["datasets"][gtf] = {"id": gtf, "hid": 480, "state": "ok", "file_size": pt.GTF_BYTES, "name": "gencode.v36.annotation.gtf",
                              "history_id": f"{s}-hist", "contenido": ""}
        m["historias"][f"{s}-hist"].append(gtf)
        fqd, log = f"{s}-fasterq", f"{s}-log"       # un fasterq-dump por servidor (en .org, el de la etapa 1)
        m["jobs"][fqd] = {"id": fqd, "state": "ok", "tool_id": "toolshed/repos/iuc/sra_tools/fasterq_dump/3.1.1+galaxy1",
                          "params": {}, "inputs": {}, "outputs": {"log": {"id": log, "src": "hda"}}}
        m["datasets"][log] = {"id": log, "state": "ok", "file_size": 100, "name": "log", "history_id": f"{s}-hist",
                              "creating_job": fqd, "deleted": False, "purged": False,
                              "contenido": "".join(f"spots read: {PARES[e]} ({e})\n" for e, sv in sorted(CORRIDAS.items()) if sv == s)}
        mundos[s] = m
    for n, (err, s) in enumerate(sorted(CORRIDAS.items()), start=1):
        m = mundos[s]
        m["semillas"][err] = n + 1
        bam, qui, job = f"{s}-bam-{err}", f"{s}-qui-{err}", f"{s}-star-{err}"
        m["datasets"][bam] = {"id": bam, "hid": 200 + n, "state": "ok", "file_size": 5_000_000_000 + n, "name": "mapped.bam",
                              "history_id": f"{s}-hist", "deleted": False, "purged": False, "contenido": ""}
        m["datasets"][qui] = {"id": qui, "state": "ok", "file_size": 30, "name": "chimeric", "history_id": f"{s}-hist",
                              "contenido": f"chr1\t100\t+\tchr2\t200\t-\t{err}\n"}
        m["historias"][f"{s}-hist"] += [bam, qui]
        fq = f"{s}-fq-{err}"
        m["datasets"][fq] = {"id": fq, "state": "ok", "file_size": 7, "name": err, "creating_job": f"{s}-fasterq",
                             "history_id": f"{s}-hist", "contenido": ""}
        m["jobs"][job] = {"id": job, "state": "ok", "tool_id": pp["STAR"]["tool_id"], "params": copy.deepcopy(ref["params"]),
                          "inputs": {"singlePaired|input": {"id": fq, "src": "hda"}, "sjdbGTFfile": {"id": f"{s}-gtf", "src": "hda"}},
                          "outputs": {"mapped_reads": {"id": bam, "src": "hda"}, "chimeric_junctions": {"id": qui, "src": "hda"}}}
        filas_res.append({"rama": "T0", "muestra": err, "estado": "completo", "star_a_usar": ("eu:" if s == "eu" else "") + job,
                          "servidor_star": s})
        comp = tmp / "comp" / f"T0_{err}"
        comp.mkdir(parents=True, exist_ok=True)
        (comp / "star_log.txt").write_text(f"Number of input reads |\t{n}\n", encoding="utf-8")
        (comp / "star_genecounts.tab").write_text("N_unmapped\t1\t1\t1\n", encoding="utf-8")
        if err in CON_SINGLETON:
            (comp / "fc_singleton_conteos.tsv").write_text(conteos(n + 1), encoding="utf-8")
        (tmp / "fqc").mkdir(exist_ok=True)
        for lado in ("forward", "reverse"):
            total = "123" if (err == fastqc_mal and lado == "reverse") else PARES[err]
            (tmp / "fqc" / f"{err}_{lado}.txt").write_text(f"##FastQC\t0.12.1\nFilename\t{err}_{lado}\n"
                                                         f"Total Sequences\t{total}\n", encoding="utf-8")
    filas_res.append({"rama": "T1", "muestra": "ERR164486", "estado": "completo", "star_a_usar": "otro", "servidor_star": "org"})
    tsv(tmp / "resumen.tsv", filas_res, ["rama", "muestra", "estado", "star_a_usar", "servidor_star"])
    plan = [{"run": e, "tanda": "reusadas", "pares_referencia": "" if sin_referencia else PARES[e], "fuente_referencia": "NCBI"}
            for e in CORRIDAS if e != plan_sin] + [{"run": "ERR999", "tanda": "tanda_01", "pares_referencia": "1",
                                                     "fuente_referencia": "NCBI"}]
    tsv(tmp / "plan.tsv", plan, ["run", "tanda", "pares_referencia", "fuente_referencia"])
    huella = hashlib.sha256(GA_B.read_bytes()).hexdigest()
    tsv(tmp / "wf.tsv", [{"servidor": s, "workflow": "LUAD_Seo_produccion_desde_BAM_v1", "workflow_id": f"wf-{s}",
                          "importado": "2026-11-23 08:04", "sha256_ga": ("0" * 64 if sha_mal else huella)} for s in ("org", "eu")],
        ["servidor", "workflow", "workflow_id", "importado", "sha256_ga"])
    ref_fc = {"id": "ref-fc", "tool_id": pt.pasos_ga(GA_B)[1]["featureCounts"]["tool_id"],
              "params": params_desde_ga(pt.pasos_ga(GA_B)[1]["featureCounts"], "x")}
    (tmp / "ref_fc.json").write_text(json.dumps(ref_fc), encoding="utf-8")
    instancias = {}

    def conectar(s):
        instancias.setdefault(s, Galaxy(s, mundos[s], cambio))
        return instancias[s]
    return conectar, instancias, mundos


def argumentos(tmp, extra=()):
    return ["--reusadas", "--datos", str(tmp / "datos_seo"), "--intervalo", "0", "--salida", str(tmp / "salida"),
            "--registro", str(tmp / "registro.tsv"), "--registro-wf", str(tmp / "wf.tsv"), "--ga-principal", str(GA_P),
            "--ga-desde-bam", str(GA_B), "--resumen", str(tmp / "resumen.tsv"), "--plan", str(tmp / "plan.tsv"),
            "--salidas-comparacion", str(tmp / "comp"), "--fastqc-etapa1", str(tmp / "fqc"), "--ref-star", str(REF_STAR),
            "--ref-fc", str(tmp / "ref_fc.json"), "--carpeta-ref", str(tmp / "ref")] + list(extra)


def correr(tmp, conectar, extra=()):
    salida = io.StringIO()
    with contextlib.redirect_stdout(salida):
        try:
            pt.main(argumentos(tmp, extra), conectar=conectar, dormir=lambda s: None)
            codigo = 0
        except SystemExit as e:
            codigo = e.code if isinstance(e.code, int) else 1
    return codigo, salida.getvalue()


def fila(tmp, err):
    return next(f for f in leer(tmp / "salida" / "verificacion.tsv") if f["corrida"] == err)


def escenario(nombre, cambio=lambda *a: None, **kw):
    tmp = Path(tempfile.mkdtemp())
    TEMPORALES.append(tmp)
    conectar, inst, mundos = armar(tmp, cambio, **kw)
    print(f"\nEscenario {nombre}")
    return tmp, conectar, inst, mundos


def main():
    tmp, con, inst, _ = escenario("A: --sin-lanzar")
    cod, txt = correr(tmp, con, ["--sin-lanzar"])
    comprobar("termina sin error, con 5 BAM en .org y 1 en .eu", cod == 0 and txt.count("BAM org-bam") == 5
              and txt.count("BAM eu-bam") == 1, txt[-900:])
    comprobar("no crea nada en Galaxy ni en el registro", all(not g.llamadas for g in inst.values())
              and not (tmp / "registro.tsv").exists(), [g.llamadas for g in inst.values()])

    tmp, con, inst, _ = escenario("B: corrida completa")
    cod, txt = correr(tmp, con)
    ver = leer(tmp / "salida" / "verificacion.tsv")
    comprobar("6 corridas ok y RESULTADO completo", cod == 0 and len(ver) == 6 and all(f["resultado"] == "ok" for f in ver)
              and "quedaron completas" in txt, txt[-900:])
    comprobar("control 21/11: 'idénticos' en las 3 que lo tienen y 'no aplica' en las otras",
              sorted(f["corrida"] for f in ver if f["control_singleton_21_11"] == "idénticos") == sorted(CON_SINGLETON)
              and sum(f["control_singleton_21_11"] == "no aplica" for f in ver) == 3, ver)
    carpeta = tmp / "datos_seo" / "muestras" / "ERR164492"
    esperados = {"fc_conteos.tsv", "fc_resumen.tsv", "flagstat.txt", "star_quimericos.tsv", "star_log.txt",
                 "star_genecounts.tab", "fastqc_forward.txt", "fastqc_reverse.txt", "log_descarga.txt", "origen.tsv",
                 "trabajos.json"}
    comprobar("11 archivos por corrida, con los nombres de D6 (incluido log_descarga.txt)",
              {p.name for p in carpeta.iterdir()} == esperados, sorted(p.name for p in carpeta.iterdir()))
    orig = {f["archivo"]: f for f in leer(carpeta / "origen.tsv")}
    comprobar("origen.tsv: sha256 de las copias; log del fasterq-dump de .org que menciona la corrida",
              len(orig["star_log.txt"]["sha256"]) == 64 and "fasterq-dump org-fasterq" in orig["log_descarga.txt"]["origen"]
              and "menciona ERR164492: sí" in orig["log_descarga.txt"]["origen"], orig)
    comprobar("el log de .org se bajó una sola vez para las 5 corridas (y el de .eu una vez)",
              inst["org"].m["descargas"].count("org-log") == 1 and inst["eu"].m["descargas"].count("eu-log") == 1,
              (inst["org"].m["descargas"].count("org-log"), inst["eu"].m["descargas"].count("eu-log")))
    trab = json.loads((carpeta / "trabajos.json").read_text(encoding="utf-8"))
    comprobar("trabajos.json: trabajo de descarga y control de descarga completa",
              trab["descarga"]["id"] == "org-fasterq" and PARES["ERR164492"] in trab["control_descarga"], trab.get("control_descarga"))
    comprobar("informe: descarga completa 'sí' en las 6", txt.count("descarga completa: sí") == 6, txt[:1500])
    reg = leer(tmp / "registro.tsv")
    comprobar("registro con 2 invocaciones (org con 5 corridas, eu con 1)", len(reg) == 2
              and {r["servidor"]: len(r["corridas"].split(",")) for r in reg} == {"org": 5, "eu": 1}, reg)
    inv_org = next(c for c in inst["org"].llamadas if c[0] == "invocacion")[2]
    inv_eu = next(c for c in inst["eu"].llamadas if c[0] == "invocacion")[2]
    comprobar("almacenamientos: temporal y permanente de cada servidor (D2)",
              (inv_org["preferred_intermediate_object_store_id"], inv_org["preferred_outputs_object_store_id"]) == ("corral4-scratch", "corral4")
              and (inv_eu["preferred_intermediate_object_store_id"], inv_eu["preferred_outputs_object_store_id"]) == ("s3_scratch_netapp01", "files38"),
              (inv_org, inv_eu))
    col = next(c for c in inst["org"].llamadas if c[0] == "coleccion")[1]
    comprobar("la colección de .org nombra cada BAM con su ERR y el GTF va en la entrada 1",
              sorted(e["name"] for e in col["element_identifiers"]) == sorted(e for e, s in CORRIDAS.items() if s == "org")
              and inv_org["inputs"]["1"]["id"] == "org-gtf", col)
    rfc = json.loads((tmp / "ref" / "referencia_produccion_featurecounts.json").read_text(encoding="utf-8"))
    rfl = json.loads((tmp / "ref" / "referencia_produccion_samtools_flagstat.json").read_text(encoding="utf-8"))
    comprobar("R-b: referencias creadas (featureCounts y flagstat sin valores completados, como en .org)",
              rfc["completados"] == {} and rfl["completados"] == {}, (rfc, rfl))
    comprobar("trabajos.json: versión de cada paso sacada del tool_id (la API no trae tool_version)",
              trab["featureCounts"]["version"] == "2.1.1+galaxy1" and trab["flagstat"]["version"] == "2.0.8"
              and trab["STAR"]["version"] == "2.7.11b+galaxy1", {k: v.get("version") for k, v in trab.items() if isinstance(v, dict)})

    print("\nEscenario C: volver a correrlo (retoma)")
    n_antes = {s: len(g.llamadas) for s, g in inst.items()}
    cod, txt = correr(tmp, con)
    comprobar("retoma las invocaciones registradas sin crear nada nuevo",
              cod == 0 and {s: len(g.llamadas) for s, g in inst.items()} == n_antes and txt.count("retoma la invocación") == 2,
              txt[-600:])

    def obe(tipo, err, o):
        if err == "ERR164505":
            p = json.loads(o["g"].m["jobs"][o["jf"]]["params"]["pe_parameters"])
            p["only_both_ends"] = True
            o["g"].m["jobs"][o["jf"]]["params"]["pe_parameters"] = json.dumps(p)
    tmp, con, inst, _ = escenario("D: only_both_ends = true", obe)
    cod, txt = correr(tmp, con)
    f = fila(tmp, "ERR164505")
    comprobar("FALLA por R-a y R-c nombrando only_both_ends, sin guardar la corrida", cod == 1 and f["resultado"] == "FALLA"
              and "R-a" in f["detalle"] and "R-c" in f["detalle"] and "only_both_ends" in f["detalle"]
              and not (tmp / "datos_seo" / "muestras" / "ERR164505").exists(), f)

    def hilos(tipo, err, o):
        if o["g"].servidor == "eu":
            o["g"].m["jobs"][o["jg"]]["params"]["addthreads"] = json.dumps("4")
    tmp, con, inst, _ = escenario("E: flagstat de .eu con otro valor completado", hilos)
    cod, txt = correr(tmp, con)
    f = fila(tmp, "ERR164568")
    comprobar("FALLA por R-b en .eu (addthreads que la referencia no tiene); las de .org, ok", cod == 1 and f["resultado"] == "FALLA"
              and "R-b" in f["detalle"] and "addthreads" in f["detalle"] and fila(tmp, "ERR164577")["resultado"] == "ok", f)

    def remoto(tipo, err, o):
        if err == "ERR164492":
            o["g"].m["jobs"][o["jg"]]["state"] = "error"       # como en .org: el trabajo no trae el mensaje
            o["g"].m["datasets"][o["salidas"]["flagstat"][err]].update(
                state="error", file_size=0, contenido="",
                misc_info="Remote job server indicated a problem running or monitoring this job.")
    tmp, con, inst, _ = escenario("F: error del servidor remoto en flagstat", remoto)
    cod, txt = correr(tmp, con)
    f = fila(tmp, "ERR164492")
    comprobar("FALLA como falla de servidor, sin relanzar", cod == 1 and "error del servidor remoto" in f["detalle"]
              and "no se relanza" in f["detalle"] and sum(c[0] == "invocacion" for c in inst["org"].llamadas) == 1, f)

    tmp, con, inst, mundos = escenario("G: BAM purgado")
    mundos["org"]["datasets"]["org-bam-ERR164577"]["purged"] = True
    cod, txt = correr(tmp, con)
    comprobar("se detiene antes de lanzar, nombrando la corrida", cod == 2 and "ERR164577" in txt and "no usable" in txt
              and not any(c[0] == "invocacion" for g in inst.values() for c in g.llamadas), txt[-400:])

    tmp, con, inst, _ = escenario("H: el plan no tiene las mismas reusadas", plan_sin="ERR164586")
    cod, txt = correr(tmp, con)
    comprobar("se detiene: las reusadas no coinciden", cod == 2 and "no coinciden" in txt, txt[-300:])

    tmp, con, inst, _ = escenario("I: conteos distintos de los del 21/11")
    (tmp / "comp" / "T0_ERR164486" / "fc_singleton_conteos.tsv").write_text(conteos(50), encoding="utf-8")
    cod, txt = correr(tmp, con)
    f = fila(tmp, "ERR164486")
    comprobar("FALLA con control 'DISTINTOS'", cod == 1 and f["resultado"] == "FALLA" and f["control_singleton_21_11"] == "DISTINTOS", f)

    tmp, con, inst, _ = escenario("J: --datos dentro del repositorio")
    salida = io.StringIO()
    with contextlib.redirect_stderr(salida):
        try:
            pt.main(argumentos(tmp)[:1] + ["--datos", str(RAIZ / "datos_seo")] + argumentos(tmp)[3:], conectar=con,
                    dormir=lambda s: None)
            cod = 0
        except SystemExit as e:
            cod = e.code
    comprobar("error: tiene que estar fuera del repositorio", cod == 2 and "fuera del repositorio" in salida.getvalue(),
              salida.getvalue()[-300:])

    tmp, con, inst, mundos = escenario("K: GTF de otro tamaño")
    mundos["eu"]["datasets"]["eu-gtf"]["file_size"] = 44507458
    cod, txt = correr(tmp, con)
    comprobar("se detiene: no hay GTF de GENCODE v36 del tamaño correcto", cod == 2 and "no hay GTF" in txt, txt[-300:])

    def sin_singletons(tipo, err, o):
        if err == "ERR164505":
            d = o["salidas"]["flagstat"][err]
            o["g"].m["datasets"][d]["contenido"] = "200 + 0 in total\n"
            o["g"].m["datasets"][d]["file_size"] = 17
    tmp, con, inst, _ = escenario("L: flagstat sin la línea de singletons", sin_singletons)
    cod, txt = correr(tmp, con)
    f = fila(tmp, "ERR164505")
    comprobar("FALLA de formato en flagstat.txt", cod == 1 and "flagstat.txt" in f["detalle"] and "singletons" in f["detalle"], f)

    def vacio(tipo, err, o):
        if err == "ERR164586":
            d = o["salidas"]["flagstat"][err]
            o["g"].m["datasets"][d].update(contenido="", file_size=0)
    tmp, con, inst, _ = escenario("M: flagstat 'ok' con salida vacía", vacio)
    cod, txt = correr(tmp, con)
    f = fila(tmp, "ERR164586")
    comprobar("FALLA como falla de servidor ('ok con salidas vacías')", cod == 1 and "ok con salidas vacías" in f["detalle"], f)

    tmp, con, inst, _ = escenario("N: el .ga cambió desde la importación", sha_mal=True)
    cod, txt = correr(tmp, con)
    comprobar("se detiene: volver a importar y controlar", cod == 2 and "volver a importar" in txt, txt[-300:])

    for t in TEMPORALES:
        shutil.rmtree(t, ignore_errors=True)
    tmp, con, inst, _ = escenario("O: FastQC de la etapa 1 distinto de la referencia", fastqc_mal="ERR164505")
    cod, txt = correr(tmp, con)
    comprobar("se detiene antes de lanzar, nombrando la corrida (descarga incompleta)", cod == 2 and "ERR164505" in txt
              and "descarga incompleta" in txt and not any(c[0] == "invocacion" for g in inst.values() for c in g.llamadas),
              txt[-500:])

    tmp, con, inst, mundos = escenario("P: log de la etapa 1 de .org purgado")
    mundos["org"]["datasets"]["org-log"]["purged"] = True
    cod, txt = correr(tmp, con)
    o_org = {f["archivo"]: f for f in leer(tmp / "datos_seo" / "muestras" / "ERR164577" / "origen.tsv")}
    o_eu = {f["archivo"]: f for f in leer(tmp / "datos_seo" / "muestras" / "ERR164568" / "origen.tsv")}
    comprobar("las 6 siguen ok; en .org el log figura 'NO DISPONIBLE' con el motivo (purgado); en .eu, bajado",
              cod == 0 and "purgado True" in o_org["log_descarga.txt"]["origen"]
              and not (tmp / "datos_seo" / "muestras" / "ERR164577" / "log_descarga.txt").exists()
              and "eu-fasterq" in o_eu["log_descarga.txt"]["origen"], (o_org["log_descarga.txt"], txt[-400:]))

    tmp, con, inst, _ = escenario("Q: plan sin pares de referencia", sin_referencia=True)
    cod, txt = correr(tmp, con)
    comprobar("se detiene pidiendo regenerar el plan con NCBI", cod == 2 and "regenerar el plan" in txt, txt[-300:])

    print("\nEscenario R: respuestas reales de usegalaxy.org")
    real = json.loads((RAIZ / "scripts" / "pruebas" / "datos" / "respuestas_galaxy_reales.json").read_text(encoding="utf-8"))

    class GalaxyReal:
        def __init__(self):
            self.invocations = self.jobs = self

        def show_invocation(self, iid):
            return real["invocacion_completada"]

        def get_jobs(self, invocation_id=None, **kw):
            return [{"id": f"j{i}", "state": "ok"} for i in range(10)]
    avisos = []
    inv = pt.esperar(GalaxyReal(), "1da93dded02f0e15", 10, 0, dormir=lambda s: avisos.append("durmió"), avisar=avisos.append)
    comprobar("la invocación 'completed' de --reusadas termina la espera sin dormir", inv["state"] == "completed" and not avisos, avisos)
    comprobar("el STAR del 9/11 se reconoce como falla de servidor (mensaje en el misc_info de su salida)",
              pt.es_falla_servidor(real["trabajo_star_falla_servidor"], [real["dataset_star_falla_servidor"]])
              == "error del servidor remoto", real["dataset_star_falla_servidor"]["misc_info"])
    comprobar("un flagstat real ok, con salida no vacía, no es falla de servidor",
              pt.es_falla_servidor(real["trabajo_flagstat_ok"], [{"file_size": 512, "misc_info": None}]) == "", "")
    _, pasos_b = pt.pasos_ga(GA_B)
    tmp_r = Path(tempfile.mkdtemp())
    TEMPORALES.append(tmp_r)
    prob, av = pt.reglas_trabajo(real["trabajo_flagstat_ok"], pasos_b["flagstat"], "flagstat", "real", tmp_r)
    comprobar("el flagstat real cumple R-a contra el .ga y no tiene valores completados (R-b)", prob == []
              and json.loads((tmp_r / "referencia_produccion_samtools_flagstat.json").read_text(encoding="utf-8"))["completados"] == {},
              (prob, av))
    for t in TEMPORALES:
        shutil.rmtree(t, ignore_errors=True)
    print(f"\nResumen: {n_ok} OK, {n_falla} FALLA")
    sys.exit(1 if n_falla else 0)


if __name__ == "__main__":
    main()

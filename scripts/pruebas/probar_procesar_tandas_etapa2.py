#!/usr/bin/env python3
"""
Prueba de scripts/procesar_tandas.py, etapa 2 (--preparar-historias y modo de tandas), con un
Galaxy simulado. La etapa 1 (--reusadas) tiene su propia prueba: probar_procesar_tandas.py.

Usa el workflow principal real (galaxy/workflows/LUAD_Seo_produccion_v1.ga) y la referencia real
de STAR: los trabajos de STAR simulados llevan los parámetros del trabajo de referencia, así que
R-a y R-c se comprueban contra valores reales. Los demás trabajos se arman desde el .ga, en el
formato en que Galaxy devuelve los parámetros. Lecturas, conteos y tamaños son inventados.
(24/11) El simulador imita lo que devuelve la API real (comprobado en usegalaxy.org): la invocación
termina en "completed"; el aplanado no crea datasets (la colección aplanada apunta a los mismos
FASTQ, que figuran creados por fasterq-dump) y su trabajo no tiene salidas; el trabajo del aplanado
se conoce por el paso de la invocación; el mensaje de una falla del servidor está en el misc_info
del dataset de salida; los trabajos no traen tool_version; flagstat no completa ningún parámetro.
fasterq-dump no lista los FASTQ como salidas (para comprobar que la purga los encuentra igual).

Escenarios:
  PA  --preparar-historias --sin-lanzar: dice qué crearía; no toca Galaxy.
  PB  --preparar-historias: crea las dos historias con almacenamiento preferido permanente, sube el
      GTF por URL pidiendo la descompresión y comprueba el tamaño; volver a correrlo no crea nada.
  PC  el GTF queda sin descomprimir (como el 20/11): se detiene.
  PD  dos historias con el mismo nombre: se detiene.
  TA  tanda piloto --sin-lanzar: dice qué lanzaría; no sube ni lanza nada.
  TB  piloto completo: 4 corridas ok; 11 archivos por corrida; lista subida sin retorno de carro;
      almacenamientos de la invocación; registro; métricas; referencias R-b; sin --purgar no
      borra nada y lista lo que purgaría (FASTQ, aplanados, BAM, HTML, uniones de empalme), nunca
      la lista, el GTF, el log ni las salidas marcadas.
  TC  volver a correrlo con --purgar: retoma sin lanzar y purga exactamente esa lista, registrada.
  TD  falla de servidor en el STAR de una corrida: relanzada sola en .eu (D1), ok; la purga incluye
      lo que quedó del intento fallido en .org.
  TE  la falla de servidor se repite: 6 intentos alternando .org y .eu, después FALLA; sin purga.
  TF  featureCounts con only_both_ends = true: FALLA por R-a y R-c, sin relanzar ni purgar.
  TG  falla el fasterq-dump de la tanda: FALLA ("no está decidido"), sin relanzar.
  TH  FastQC con otra cantidad de pares que NCBI: FALLA "descarga incompleta".
  TI  la lista del disco no coincide con el plan: se detiene antes de subir.
  TJ  la lista vuelve de Galaxy con retorno de carro: se detiene antes de lanzar.
  TK  tanda lote_2011 (espera la prueba de descarga): se detiene.
  TL  dos tandas sin --purgar: error (N2).
  TM  datos reales: el STAR y el featureCounts del .ga de producción no difieren (R-a) de sus
      trabajos de referencia reales; lo que completa el servidor en STAR son los 3 valores conocidos.
  TN  historia con almacenamiento preferido temporal: se detiene.
  TO  el registro está bloqueado por otro proceso: se detiene nombrando el .lock.
  TP  FASTQ vacío ("ok" con salida vacía) en una corrida: falla de servidor, relanzada, ok.
  TQ  ya hay carpetas de la tanda en --datos pero la tanda no está en el registro: se detiene.
  TR  (24/11) el paso de la invocación no trae el trabajo del aplanado: se encuentra entre los
      trabajos de la invocación por la herramienta; si tampoco está, FALLA nombrando el aplanado.
  TT  (24/11, P3 y P4) fallas de comunicación con Galaxy (el reintento de las consultas, P2, se
      prueba en probar_importar_workflows.py):
      TT1 vence el plazo al lanzar: se detiene con código 3, "NO volver a correr", sin registro,
          con una sola subida y sin segundo lanzamiento;
      TT2 vence al subir la lista: código 3, "volver a correr es seguro", sin lanzar;
      TT3 vence la consulta del almacenamiento preferido (lo que pasó el 24/11): código 3, nombra
          la etapa, sin subir ni lanzar;
      TT4 error de BioBlend al purgar: código 3, "purgar lo ya purgado no cambia nada"; la lista
          de purga quedó registrada antes;
      TT5 un error que no es de comunicación no se esconde (sale como error de programa);
      TT6 avance visible: las etapas aparecen en orden, con la hora.

Uso (desde la carpeta TFM_LUAD): python scripts/pruebas/probar_procesar_tandas_etapa2.py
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
import requests  # noqa: E402

ErrorBioBlend = type("ConnectionError", (Exception,), {"__module__": "bioblend"})   # como bioblend.ConnectionError

GA_P = RAIZ / "galaxy" / "workflows" / "LUAD_Seo_produccion_v1.ga"
REF_STAR = RAIZ / "galaxy" / "parametros_referencia_STAR_T0_ERR164568_org.json"
REF_FC_REAL = RAIZ / "resultados" / "comparacion_recortes" / "salidas_galaxy" / "T0_ERR164568" / "fc_singleton_job.json"
PILOTO = ["ERR164561", "ERR164481", "ERR164622", "ERR164537"]
TANDA01 = ["ERR164500", "ERR164501"]
LOTE = ["ERR062334", "ERR164600"]
PARES = {e: str(40_000_000 + 1000 * i) for i, e in enumerate(PILOTO + TANDA01 + LOTE)}
N_GENES = 60660
GENECOUNTS = "N_unmapped\t5\t5\t5\nN_multimapping\t4\t4\t4\nN_noFeature\t3\t9\t9\nN_ambiguous\t2\t1\t1\n" + \
    "".join(f"ENSG{i:011d}.1\t{i % 7}\t{i % 3}\t{i % 5}\n" for i in range(N_GENES))
CONTEOS = "Geneid\tmapped.bam\n" + "".join(f"ENSG{i:011d}.1\t{i % 11}\n" for i in range(N_GENES))

n_ok = n_falla = 0
TEMPORALES = []


def comprobar(desc, cond, detalle=""):
    global n_ok, n_falla
    if cond:
        n_ok += 1
        print(f"  OK    {desc}")
    else:
        n_falla += 1
        print(f"  FALLA {desc}" + (f"\n        {str(detalle)[:1200]}" if detalle else ""))


def tsv(p, filas, campos):
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(filas)


def leer(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def params_desde_ga(paso, ent="x"):
    e = json.loads(paso["tool_state"])

    def conv(x):
        if isinstance(x, dict):
            if x.get("__class__") in ("ConnectedValue", "RuntimeValue"):
                return {"values": [{"id": ent, "src": "hda"}]}
            return {k: conv(v) for k, v in x.items()}
        return x
    return {k: json.dumps(conv(v)) for k, v in e.items() if k not in ("__page__", "__rerun_remap_job_id__")}


class Galaxy:
    """Galaxy simulado de un servidor, con el workflow principal."""

    def __init__(self, servidor, mundo, opc):
        self.servidor, self.m, self.opc = servidor, mundo, opc
        self.url = f"https://{servidor}.simulado/api"
        self.llamadas = []
        self.jobs = self.datasets = self.histories = self.invocations = self.dataset_collections = self
        self.contador = 0

    def nuevo(self, pre):
        self.contador += 1
        return f"{self.servidor}-{pre}{self.contador}"

    def ds(self, nombre, contenido, hist, job=None, tam=None, estado="ok"):
        did = self.nuevo("hda")
        self.m["datasets"][did] = {"id": did, "name": nombre, "state": estado, "contenido": contenido,
                                   "file_size": len(contenido.encode("utf-8")) if tam is None else tam, "creating_job": job,
                                   "history_id": hist, "deleted": False, "purged": False, "hid": len(self.m["datasets"]) + 1}
        self.m["historias"][hist]["items"].append(did)
        return did

    def job(self, tool, params, inputs, outputs, estado="ok"):
        jid = self.nuevo("job")
        self.m["jobs"][jid] = {"id": jid, "state": estado, "tool_id": tool,       # sin tool_version, como la API real
                               "params": params, "inputs": inputs, "outputs": outputs}
        return jid

    # --- histories
    def get_histories(self, name=None, **kw):
        return [{"id": h, "name": d["name"], "deleted": False} for h, d in self.m["historias"].items()
                if name is None or d["name"] == name]

    def create_history(self, name):
        self.llamadas.append(("crear_historia", name))
        hid = self.nuevo("hist")
        self.m["historias"][hid] = {"name": name, "preferred": None, "items": []}
        return {"id": hid}

    def show_history(self, hid, contents=False, deleted=None, keys=None, **kw):
        if keys and self.opc.get("vence") == "almacenamiento":
            raise requests.exceptions.ReadTimeout("Read timed out. (read timeout=300)")
        h = self.m["historias"][hid]
        if contents:
            return [{"id": d, "name": self.m["datasets"][d]["name"], "history_content_type": "dataset"} for d in h["items"]
                    if not self.m["datasets"][d]["deleted"]]
        return {"id": hid, "name": h["name"], "preferred_object_store_id": h["preferred"]}

    def update_history(self, hid, **kw):
        self.llamadas.append(("actualizar_historia", kw))
        self.m["historias"][hid]["preferred"] = kw["preferred_object_store_id"]

    def delete_dataset(self, hid, did, purge=False):
        self.llamadas.append(("purgar", did))
        if self.opc.get("vence") == "purga":
            raise ErrorBioBlend("Unexpected HTTP status code: 502")
        self.m["datasets"][did].update(deleted=True, purged=purge)

    # --- jobs / datasets / collections
    def show_job(self, jid, full_details=False):
        return copy.deepcopy(self.m["jobs"][jid])

    def get_jobs(self, invocation_id=None, **kw):
        return [{"id": j, "state": self.m["jobs"][j]["state"], "tool_id": self.m["jobs"][j]["tool_id"]}
                for j in self.m["invocaciones"][invocation_id]["jobs"] if j not in self.opc.get("ocultar_trabajos", ())]

    def show_dataset(self, did):
        return copy.deepcopy(self.m["datasets"][did])

    def download_dataset(self, did, file_path, use_default_filename=False):
        self.m.setdefault("descargas", []).append(did)
        Path(file_path).write_bytes(self.m["datasets"][did]["contenido"].encode("utf-8"))
        return file_path

    def show_dataset_collection(self, cid):
        return {"elements": [{"element_identifier": e, "object": {"id": d}} for e, d in self.m["colecciones"][cid].items()]}

    def show_invocation(self, iid):
        inv = self.m["invocaciones"][iid]
        inv["consultas"] += 1
        if inv["consultas"] > 60:            # si la espera no reconoce el estado final, la prueba falla en vez de colgarse
            raise pt.Detener("la espera no termina (más de 60 consultas)")
        estado = inv.get("estado_fijo") or ("ready" if inv["consultas"] == 1 else "completed")   # Galaxy 26
        return {"id": iid, "state": estado, "outputs": inv["outputs"], "output_collections": inv["output_collections"],
                "steps": inv.get("steps", [])}

    # --- POST: subida (fetch) o invocación
    def make_post_request(self, url, payload):
        self.llamadas.append(("post", url))
        if self.opc.get("vence") == ("subida" if url.endswith("/tools/fetch") else "invocacion"):
            raise requests.exceptions.ReadTimeout("Read timed out. (read timeout=300)")
        if self.opc.get("error_programa") and not url.endswith("/tools/fetch"):
            raise KeyError("id")
        if url.endswith("/tools/fetch"):
            return self.subida(payload)
        return self.invocacion(url, payload)

    def subida(self, payload):
        el = payload["targets"][0]["elements"][0]
        self.llamadas.append(("subida", el))
        hist = payload["history_id"]
        jid = self.job("__DATA_FETCH__", {}, {}, {})
        if el["src"] == "url":
            tam = 44507458 if self.opc.get("gtf_comprimido") else pt.GTF_BYTES
            did = self.ds(el["name"], "", hist, jid, tam)
        else:
            txt = el["paste_content"]
            if self.opc.get("retorno_de_carro"):
                txt = txt.replace("\n", "\r\n")
            elif el.get("to_posix_lines"):
                txt = txt.replace("\r\n", "\n")
            did = self.ds(el["name"], txt, hist, jid)
        self.m["datasets"][did]["object_store_id"] = self.m["historias"][hist]["preferred"]
        self.m["jobs"][jid]["outputs"] = {"output0": {"id": did, "src": "hda"}}
        return {"outputs": [{"id": did}], "jobs": [{"id": jid}]}

    def invocacion(self, url, payload):
        self.llamadas.append(("invocacion", url, payload))
        hist = payload["history_id"]
        corridas = self.m["datasets"][payload["inputs"]["0"]["id"]]["contenido"].split()
        gtf = payload["inputs"]["1"]["id"]
        _, pasos = pt.pasos_ga(GA_P)
        tid = {k: pasos[k]["tool_id"] for k in pasos if k}
        jobs, cols = [], {k: {} for k in ("fastqc_crudas_datos",) + pt.POR_CORRIDA}
        jfq = self.job(tid["Descarga SRA"], params_desde_ga(pasos["Descarga SRA"]), {}, {})
        log = self.ds("log", "".join(f"{e}: spots read {PARES[e]}\n" for e in corridas), hist, jfq)
        self.m["jobs"][jfq]["outputs"] = {"log": {"id": log, "src": "hda"}}     # los FASTQ no figuran como salidas
        jfl = self.job("__FLATTEN__", params_desde_ga(pasos["Aplanar pares"]), {}, {})
        jobs += [jfq, jfl]
        if self.opc.get("falla_descarga"):
            self.m["jobs"][jfq]["state"] = "error"          # el mensaje queda en el dataset, como en .org
            self.m["datasets"][log].update(state="error", file_size=0,
                                           misc_info="Remote job server indicated a problem running or monitoring this job.")
            iid = self.nuevo("inv")
            self.m["invocaciones"][iid] = {"jobs": [jfq], "outputs": {"log_descarga": {"id": log, "src": "hda"}},
                                           "output_collections": {}, "consultas": 0, "estado_fijo": "ready"}
            return {"id": iid}
        for e in corridas:
            self.m["intentos"][e] = self.m["intentos"].get(e, 0) + 1
            o = {"g": self, "intento": self.m["intentos"][e], "servidor": self.servidor}
            fq = {lado: self.ds(f"{e}:{lado}", "@r\nACGT\n+\nIIII\n", hist, jfq) for lado in ("forward", "reverse")}
            fl = fq                          # el aplanado apunta a los mismos FASTQ (no crea datasets)
            self.m["jobs"][jfl]["inputs"].update({f"input{len(self.m['jobs'][jfl]['inputs']) + k + 1}": {"id": fq[l], "src": "hda"}
                                                  for k, l in enumerate(("forward", "reverse"))})
            o["fq"] = fq
            for lado in ("forward", "reverse"):
                jq = self.job(tid["FastQC crudas"], params_desde_ga(pasos["FastQC crudas"]),
                              {"input_file": {"id": fl[lado], "src": "hda"}}, {})
                h = self.ds("html", "<html/>", hist, jq)
                t = self.ds("text", f"##FastQC\t0.12.1\nFilename\t{e}_{lado}\nTotal Sequences\t{PARES[e]}\n", hist, jq)
                self.m["jobs"][jq]["outputs"] = {"html_file": {"id": h, "src": "hda"}, "text_file": {"id": t, "src": "hda"}}
                cols["fastqc_crudas_datos"][f"{e}_{lado}"] = t
                o[f"fastqc_{lado}"] = t
                jobs.append(jq)
            js = self.job(tid["STAR"], copy.deepcopy(self.m["ref_star"]["params"]),
                          {"singlePaired|input|forward": {"id": fq["forward"], "src": "hda"},
                           "singlePaired|input|reverse": {"id": fq["reverse"], "src": "hda"},
                           "refGenomeSource|GTFconditional|sjdbGTFfile": {"id": gtf, "src": "hda"}}, {})
            sal = {"mapped_reads": self.ds("bam", "BAM", hist, js, 5_000_000_000),
                   "output_log": self.ds("log", f"Number of input reads |\t{PARES[e]}\nUniquely mapped reads % |\t85.00%\n"
                                                f"% of reads mapped to multiple loci |\t5.00%\n", hist, js),
                   "reads_per_gene": self.ds("rpg", GENECOUNTS, hist, js),
                   "chimeric_junctions": self.ds("chim", f"chr1\t100\t+\tchr2\t200\t-\t{e}\n", hist, js),
                   "splice_junctions": self.ds("sj", "chr1\t10\t20\n", hist, js)}
            self.m["jobs"][js]["outputs"] = {k: {"id": v, "src": "hda"} for k, v in sal.items()}
            cols["star_log"][e], cols["star_genecounts"][e], cols["star_quimericos"][e] = \
                sal["output_log"], sal["reads_per_gene"], sal["chimeric_junctions"]
            jf = self.job(tid["featureCounts"], params_desde_ga(pasos["featureCounts"]),
                          {"alignment": {"id": sal["mapped_reads"], "src": "hda"}, "anno|reference_gene_sets": {"id": gtf, "src": "hda"}}, {})
            fc = {"output_short": self.ds("fc", CONTEOS, hist, jf),
                  "output_summary": self.ds("fcs", "Status\tmapped.bam\nAssigned\t80\nUnassigned_NoFeatures\t20\n", hist, jf)}
            self.m["jobs"][jf]["outputs"] = {k: {"id": v, "src": "hda"} for k, v in fc.items()}
            cols["fc_conteos"][e], cols["fc_resumen"][e] = fc["output_short"], fc["output_summary"]
            pf = params_desde_ga(pasos["flagstat"])        # como en .org, el servidor no completa nada
            jg = self.job(tid["flagstat"], pf, {"input1": {"id": sal["mapped_reads"], "src": "hda"}}, {})
            g = self.ds("flagstat", "200 + 0 in total (QC-passed reads + QC-failed reads)\n7 + 0 singletons (3.50% : N/A)\n", hist, jg)
            self.m["jobs"][jg]["outputs"] = {"output1": {"id": g, "src": "hda"}}
            cols["flagstat"][e] = g
            jobs += [js, jf, jg]
            o.update(star=js, fc=jf, flagstat=jg, sal=sal)
            self.opc.get("cambio", lambda *a: None)(e, o)
        iid = self.nuevo("inv")
        cids = {}
        for k, d in cols.items():
            cid = self.nuevo("hdca")
            self.m["colecciones"][cid] = d
            cids[k] = {"id": cid, "src": "hdca"}
        pasos_inv = [{"workflow_step_label": k, "job_id": None} for k in ("lista_corridas_ERR.txt", "gencode_v36.gtf",
                                                                          "Descarga SRA", "FastQC crudas", "STAR", "featureCounts", "flagstat")]
        pasos_inv.append({"workflow_step_label": "Aplanar pares", "job_id": None if self.opc.get("paso_sin_trabajo") else jfl})
        self.m["invocaciones"][iid] = {"jobs": jobs, "outputs": {"log_descarga": {"id": log, "src": "hda"}},
                                       "output_collections": cids, "consultas": 0, "steps": pasos_inv}
        return {"id": iid}


def armar(tmp, opc=None, preparadas=True, preferido=None, listas_mal=False):
    opc = opc or {}
    ref_star = json.loads(REF_STAR.read_text(encoding="utf-8"))
    mundos, inst = {}, {}
    intentos = {}                                    # compartido: cuenta intentos por corrida en los dos servidores
    for s in ("org", "eu"):
        mundos[s] = {"jobs": {}, "datasets": {}, "historias": {}, "colecciones": {}, "invocaciones": {},
                     "ref_star": ref_star, "intentos": intentos}
        g = Galaxy(s, mundos[s], opc)
        inst[s] = g
        if preparadas:
            h = g.create_history(pt.NOMBRE_HISTORIA.format(s))["id"]
            mundos[s]["historias"][h]["preferred"] = preferido or pt.ALMACENES[s]["permanente"]
            g.ds(pt.GTF_NOMBRE, "", h, None, pt.GTF_BYTES)
            g.llamadas.clear()
    plan = []
    for t, s, corr, estado in (("piloto", "org", PILOTO, "listo"), ("tanda_01", "eu", TANDA01, "listo"),
                               ("lote_2011", "eu", LOTE, "espera prueba de descarga")):
        for i, e in enumerate(corr):
            plan.append({"run": e, "corrida_a_descargar": e, "paciente": f"P{i // 2}", "condicion": ("tumor", "normal")[i % 2],
                         "serie": "C", "tanda": t, "servidor": s, "estado": estado, "pares_referencia": PARES[e],
                         "fuente_referencia": "NCBI"})
        if estado == "listo":
            lista = corr[:-1] + ["ERR000001"] if (listas_mal and t == "piloto") else corr
            (tmp / "listas").mkdir(parents=True, exist_ok=True)
            (tmp / "listas" / f"{t}__{s}.txt").write_bytes("".join(e + "\r\n" for e in lista).encode())   # como en Windows
    tsv(tmp / "plan.tsv", plan, list(plan[0]))
    huella = hashlib.sha256(GA_P.read_bytes()).hexdigest()
    tsv(tmp / "wf.tsv", [{"servidor": s, "workflow": "LUAD_Seo_produccion_v1", "workflow_id": f"wf-{s}",
                          "importado": "2026-11-23 08:04", "sha256_ga": huella} for s in ("org", "eu")],
        ["servidor", "workflow", "workflow_id", "importado", "sha256_ga"])
    _, pasos = pt.pasos_ga(GA_P)
    (tmp / "ref_fc.json").write_text(json.dumps({"id": "ref-fc", "tool_id": pasos["featureCounts"]["tool_id"],
                                                 "params": params_desde_ga(pasos["featureCounts"])}), encoding="utf-8")
    return (lambda s: inst[s]), inst, mundos


def argumentos(tmp, modo, extra=()):
    return modo + ["--datos", str(tmp / "datos_seo"), "--intervalo", "0", "--salida-prod", str(tmp / "prod"),
                   "--salida-tandas", str(tmp / "tandas"), "--listas", str(tmp / "listas"), "--registro", str(tmp / "registro.tsv"),
                   "--registro-purgas", str(tmp / "purgas.tsv"), "--registro-wf", str(tmp / "wf.tsv"), "--ga-principal", str(GA_P),
                   "--plan", str(tmp / "plan.tsv"), "--ref-star", str(REF_STAR), "--ref-fc", str(tmp / "ref_fc.json"),
                   "--carpeta-ref", str(tmp / "ref")] + list(extra)


def correr(tmp, con, modo, extra=()):
    salida, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(salida), contextlib.redirect_stderr(err):
        try:
            pt.main(argumentos(tmp, modo, extra), conectar=con, dormir=lambda s: None)
            codigo = 0
        except SystemExit as e:
            codigo = e.code if isinstance(e.code, int) else 1
    return codigo, salida.getvalue() + err.getvalue()


def escenario(nombre, **kw):
    tmp = Path(tempfile.mkdtemp())
    TEMPORALES.append(tmp)
    print(f"\nEscenario {nombre}")
    return (tmp,) + armar(tmp, **kw)


def ver(tmp, tanda="piloto"):
    return {f["corrida"]: f for f in leer(tmp / "tandas" / tanda / "verificacion.tsv")}


def invocaciones(inst):
    return [(s, c[2]) for s, g in inst.items() for c in g.llamadas if c[0] == "invocacion"]


def main():
    PILOTO_T = ["--tanda", "piloto"]
    # ---------------------------------------------------------------- --preparar-historias
    tmp, con, inst, m = escenario("PA: --preparar-historias --sin-lanzar", preparadas=False)
    cod, txt = correr(tmp, con, ["--preparar-historias", "--sin-lanzar"])
    comprobar("dice que crearía las dos historias y subiría el GTF, sin tocar Galaxy",
              cod == 0 and txt.count("crearía la historia") == 2 and all(not g.llamadas for g in inst.values()), txt[-600:])

    tmp, con, inst, m = escenario("PB: --preparar-historias", preparadas=False)
    cod, txt = correr(tmp, con, ["--preparar-historias"])
    hs = {s: list(m[s]["historias"].values()) for s in m}
    sub = {s: [c[1] for c in g.llamadas if c[0] == "subida"] for s, g in inst.items()}
    comprobar("crea una historia por servidor con el nombre de D2 y el almacenamiento preferido permanente",
              cod == 0 and all(len(hs[s]) == 1 and hs[s][0]["name"] == pt.NOMBRE_HISTORIA.format(s)
                               and hs[s][0]["preferred"] == pt.ALMACENES[s]["permanente"] for s in hs), (hs, txt[-500:]))
    comprobar("sube el GTF de GENCODE v36 por URL pidiendo la descompresión, uno por servidor",
              all(len(sub[s]) == 1 and sub[s][0]["url"] == pt.GTF_URL and sub[s][0]["auto_decompress"] is True
                  and sub[s][0]["ext"] == "gtf" for s in sub), sub)
    filas = leer(tmp / "prod" / "historias_produccion.tsv")
    comprobar("historias_produccion.tsv con los dos servidores, GTF de 1 383 072 363 bytes",
              len(filas) == 2 and all(f["gtf_bytes"] == str(pt.GTF_BYTES) for f in filas), filas)
    n_antes = {s: len(g.llamadas) for s, g in inst.items()}
    cod, txt = correr(tmp, con, ["--preparar-historias"])
    comprobar("volver a correrlo no crea ni sube nada", cod == 0 and {s: len(g.llamadas) for s, g in inst.items()} == n_antes
              and txt.count("ya existe") == 2 and txt.count("GTF ya presente") == 2, txt[-500:])

    tmp, con, inst, m = escenario("PC: GTF sin descomprimir", preparadas=False, opc={"gtf_comprimido": True})
    cod, txt = correr(tmp, con, ["--preparar-historias", "--servidores", "org"])
    comprobar("se detiene: 44 507 458 bytes, ¿sin descomprimir?", cod == 2 and "sin descomprimir" in txt, txt[-400:])

    tmp, con, inst, m = escenario("PD: dos historias con el mismo nombre")
    inst["eu"].create_history(pt.NOMBRE_HISTORIA.format("eu"))
    cod, txt = correr(tmp, con, ["--preparar-historias"])
    comprobar("se detiene: tiene que haber una (D2)", cod == 2 and "hay 2 historias" in txt, txt[-400:])

    # ---------------------------------------------------------------- tandas
    tmp, con, inst, m = escenario("TA: piloto --sin-lanzar")
    cod, txt = correr(tmp, con, PILOTO_T + ["--sin-lanzar"])
    comprobar("dice que lanzaría las 4 corridas; no sube, no lanza, no registra",
              cod == 0 and "lanzaría una invocación con las 4 corridas" in txt and all(not g.llamadas for g in inst.values())
              and not (tmp / "registro.tsv").exists(), txt[-500:])

    tmp, con, inst, m = escenario("TB: piloto completo")
    cod, txt = correr(tmp, con, PILOTO_T)
    v = ver(tmp)
    comprobar("4 corridas ok y RESULTADO completo", cod == 0 and len(v) == 4 and all(f["resultado"] == "ok" for f in v.values())
              and "quedaron verificadas" in txt, txt[-1500:])
    carpeta = tmp / "datos_seo" / "muestras" / "ERR164481"
    esperados = {"log_descarga.txt", "fastqc_forward.txt", "fastqc_reverse.txt", "star_log.txt", "star_genecounts.tab",
                 "star_quimericos.tsv", "fc_conteos.tsv", "fc_resumen.tsv", "flagstat.txt", "trabajos.json", "origen.tsv"}
    comprobar("11 archivos por corrida con los nombres de D6", carpeta.exists() and {p.name for p in carpeta.iterdir()} == esperados,
              sorted(p.name for p in carpeta.iterdir()) if carpeta.exists() else "sin carpeta")
    sub = [c[1] for c in inst["org"].llamadas if c[0] == "subida"]
    lista_sub = sorted((tmp / "tandas" / "piloto" / "listas_subidas").iterdir())
    comprobar("lista subida con to_posix_lines, sin retorno de carro, igual al plan (y la copia bajada lo confirma)",
              len(sub) == 1 and sub[0]["to_posix_lines"] is True and sub[0]["paste_content"] == "".join(e + "\n" for e in PILOTO)
              and len(lista_sub) == 1 and lista_sub[0].read_bytes() == "".join(e + "\n" for e in PILOTO).encode(), sub)
    inv = invocaciones(inst)
    comprobar("una invocación en .org: intermedios al temporal, salidas al permanente, lista en 0 y GTF en 1",
              len(inv) == 1 and inv[0][1]["preferred_intermediate_object_store_id"] == "corral4-scratch"
              and inv[0][1]["preferred_outputs_object_store_id"] == "corral4" and inv[0][1]["require_exact_tool_versions"] is True,
              inv)
    reg = leer(tmp / "registro.tsv")
    comprobar("registro: 1 fila modo tanda, intento 1, las 4 corridas, workflow principal",
              len(reg) == 1 and reg[0]["modo"] == "tanda" and reg[0]["intento"] == "1" and reg[0]["corridas"] == ",".join(PILOTO)
              and reg[0]["workflow"] == "LUAD_Seo_produccion_v1", reg)
    trab = json.loads((carpeta / "trabajos.json").read_text(encoding="utf-8"))
    comprobar("trabajos.json: los 7 pasos con herramienta, versión (del tool_id) y parámetros; el aplanado es el "
              "trabajo __FLATTEN__ (no fasterq-dump); verificada; control de descarga",
              {"descarga", "aplanado", "FastQC R1", "FastQC R2", "STAR", "featureCounts", "flagstat"} <= set(trab)
              and trab["STAR"]["version"] == "2.7.11b+galaxy1" and trab["aplanado"]["tool_id"] == "__FLATTEN__"
              and trab["verificada"] is True
              and f"STAR entrada {PARES['ERR164481']} contra {PARES['ERR164481']}" in trab["control_descarga"], list(trab))
    met = {f["corrida"]: f for f in leer(tmp / "tandas" / "piloto" / "metricas.tsv")}
    comprobar("metricas.tsv (D4, sin juicio): 4 filas con FastQC, STAR, featureCounts y flagstat",
              len(met) == 4 and met["ERR164481"]["star_unicas_pct"] == "85.00" and met["ERR164481"]["fc_asignadas_pct"] == "80.00"
              and met["ERR164481"]["flagstat_singletons_pct"] == "3.50" and met["ERR164481"]["fastqc_r1"] == PARES["ERR164481"], met)
    rb = {p.name: json.loads(p.read_text(encoding="utf-8"))["completados"] for p in (tmp / "ref").iterdir() if p.suffix == ".json"}
    comprobar("R-b: una referencia por herramienta; STAR con los 3 valores que completa el servidor; flagstat sin valores",
              set(rb) == {f"referencia_produccion_{h}.json" for h in ("fasterq_dump", "flatten", "fastqc", "rna_star", "featurecounts",
                                                                       "samtools_flagstat")}
              and set(rb["referencia_produccion_rna_star.json"]) == {"outWig|outWigStrand", "perf|outBAMsortingBinsN",
                                                                      "perf|winAnchorMultimapNmax"}
              and rb["referencia_produccion_samtools_flagstat.json"] == {}, rb)
    pend = leer(tmp / "tandas" / "piloto" / "purga_pendiente.tsv")
    ds = m["org"]["datasets"]
    nombres = sorted({f["nombre"] for f in pend})
    marcados = {d for c in m["org"]["colecciones"].values() for d in c.values()}
    comprobar("sin --purgar no purga nada y lista 6 por corrida (2 FASTQ, que son también los aplanados; 2 HTML; BAM; "
              "uniones de empalme)",
              not any(c[0] == "purgar" for c in inst["org"].llamadas) and len(pend) == 24
              and nombres == sorted({"html", "bam", "sj"} | {f"{e}:{l}" for e in PILOTO for l in ("forward", "reverse")})
              and "se purgarían 24 datasets" in txt, (len(pend), nombres))
    comprobar("la lista de purga no tiene la lista de corridas, el GTF, el log ni ninguna salida marcada",
              not any(ds[f["dataset"]]["name"] in (pt.GTF_NOMBRE, "log") or f["dataset"] in marcados
                      or ds[f["dataset"]]["name"].startswith("lista_") for f in pend), pend[:3])

    print("\nEscenario TC: volver a correrlo con --purgar")
    n_inv = len(invocaciones(inst))
    cod, txt = correr(tmp, con, PILOTO_T, ["--purgar"])
    purg = [c[1] for c in inst["org"].llamadas if c[0] == "purgar"]
    comprobar("retoma sin lanzar y purga exactamente los 24 listados, registrados antes en registro_purgas",
              cod == 0 and len(invocaciones(inst)) == n_inv and sorted(purg) == sorted(f["dataset"] for f in pend)
              and len(leer(tmp / "purgas.tsv")) == 24 and "24 de 24 datasets purgados" in txt, txt[-600:])
    comprobar("las salidas marcadas, la lista y el GTF siguen sin purgar",
              not any(ds[d]["purged"] for d in marcados) and not any(d["purged"] for d in ds.values()
                                                                     if d["name"] in (pt.GTF_NOMBRE, "lista_piloto__org.txt")), "")

    def star_remoto(siempre):
        def cambio(e, o):
            if e == "ERR164481" and (siempre or o["intento"] == 1):
                o["g"].m["jobs"][o["star"]]["state"] = "error"       # el mensaje va en las salidas, como en .org
                for d in o["sal"].values():
                    o["g"].m["datasets"][d].update(state="error", file_size=0, contenido="",
                                                   misc_info="Remote job server indicated a problem running or monitoring this job.")
        return cambio
    tmp, con, inst, m = escenario("TD: falla de servidor en un STAR, relanzada", opc={"cambio": star_remoto(False)})
    cod, txt = correr(tmp, con, PILOTO_T, ["--purgar"])
    reg = leer(tmp / "registro.tsv")
    v = ver(tmp)
    comprobar("relanzada sola en .eu (intento 2), con el motivo; queda ok", cod == 0 and len(reg) == 2
              and (reg[1]["servidor"], reg[1]["corridas"], reg[1]["intento"]) == ("eu", "ERR164481", "2")
              and "falla de servidor en org" in reg[1]["motivo"] and v["ERR164481"]["resultado"] == "ok"
              and v["ERR164481"]["servidor"] == "eu", (reg, txt[-800:]))
    sub_eu = [c[1]["name"] for c in inst["eu"].llamadas if c[0] == "subida"]
    trab = json.loads((tmp / "datos_seo" / "muestras" / "ERR164481" / "trabajos.json").read_text(encoding="utf-8"))
    comprobar("lista de una corrida con su nombre; la carpeta guarda solo el intento que pasó (eu, 2)",
              sub_eu == ["lista_piloto_ERR164481_intento2__eu.txt"] and (trab["servidor"], trab["intento"]) == ("eu", 2), (sub_eu, trab))
    col_org = [c for c in m["org"]["colecciones"].values() if "ERR164481" in c]
    viejo = col_org[0]["ERR164481"] if col_org else None
    comprobar("la purga incluye lo que quedó del intento fallido en .org (sus salidas marcadas) y lo del intento de .eu",
              viejo is not None and m["org"]["datasets"][viejo]["purged"] and any(d["purged"] for d in m["eu"]["datasets"].values()),
              viejo)

    tmp, con, inst, m = escenario("TE: la falla de servidor se repite", opc={"cambio": star_remoto(True)})
    cod, txt = correr(tmp, con, PILOTO_T, ["--purgar"])
    reg = leer(tmp / "registro.tsv")
    serv = [f["servidor"] for f in reg if "ERR164481" in f["corridas"].split(",")]
    comprobar("6 intentos alternando org/eu, después FALLA; sin purga", cod == 1 and serv == ["org", "eu"] * 3
              and "6 intentos" in ver(tmp)["ERR164481"]["detalle"] and "no se purga nada" in txt
              and not any(c[0] == "purgar" for g in inst.values() for c in g.llamadas), (serv, txt[-500:]))

    def obe(e, o):
        if e == "ERR164622":
            j = o["g"].m["jobs"][o["fc"]]
            p = json.loads(j["params"]["pe_parameters"])
            p["only_both_ends"] = True
            j["params"]["pe_parameters"] = json.dumps(p)
    tmp, con, inst, m = escenario("TF: featureCounts con only_both_ends = true", opc={"cambio": obe})
    cod, txt = correr(tmp, con, PILOTO_T, ["--purgar"])
    f = ver(tmp)["ERR164622"]
    comprobar("FALLA por R-a y R-c, sin relanzar ni purgar", cod == 1 and f["resultado"] == "FALLA" and "R-a" in f["detalle"]
              and "R-c" in f["detalle"] and len(invocaciones(inst)) == 1 and "no se purga nada" in txt, f)

    tmp, con, inst, m = escenario("TG: falla el fasterq-dump de la tanda", opc={"falla_descarga": True})
    cod, txt = correr(tmp, con, PILOTO_T)
    v = ver(tmp)
    comprobar("las 4 FALLA 'no está decidido', sin relanzar", cod == 1 and all("no está decidido" in x["detalle"] for x in v.values())
              and len(invocaciones(inst)) == 1, txt[-600:])

    def fastqc_mal(e, o):
        if e == "ERR164537":
            d = o["g"].m["datasets"][o["fastqc_reverse"]]
            d["contenido"] = d["contenido"].replace(PARES[e], "123")
    tmp, con, inst, m = escenario("TH: FastQC distinto de NCBI", opc={"cambio": fastqc_mal})
    cod, txt = correr(tmp, con, PILOTO_T)
    f = ver(tmp)["ERR164537"]
    comprobar("FALLA 'descarga incompleta' nombrando los números", cod == 1 and "descarga incompleta" in f["detalle"]
              and "R2 123" in f["detalle"], f)

    tmp, con, inst, m = escenario("TI: la lista no coincide con el plan", listas_mal=True)
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("se detiene antes de subir", cod == 2 and "no coincide con el plan" in txt and "ERR000001" in txt
              and all(not g.llamadas for g in inst.values()), txt[-400:])

    tmp, con, inst, m = escenario("TJ: la lista vuelve con retorno de carro", opc={"retorno_de_carro": True})
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("se detiene sin lanzar", cod == 2 and "sin retorno de carro" in txt and not invocaciones(inst), txt[-400:])

    tmp, con, inst, m = escenario("TK: lote_2011")
    cod, txt = correr(tmp, con, ["--tanda", "lote_2011"])
    comprobar("se detiene: no está lista (espera la prueba de descarga)", cod == 2 and "espera prueba de descarga" in txt, txt[-300:])

    tmp, con, inst, m = escenario("TL: dos tandas sin --purgar")
    cod, txt = correr(tmp, con, ["--tanda", "piloto", "tanda_01"])
    comprobar("error N2", cod == 2 and "N2" in txt and all(not g.llamadas for g in inst.values()), txt[-300:])

    print("\nEscenario TM: datos reales (R-a de los pasos de producción contra los trabajos de referencia)")
    _, pasos = pt.pasos_ga(GA_P)
    ref = json.loads(REF_STAR.read_text(encoding="utf-8"))
    ga, pj = pt.params_ga(pasos["STAR"]), pt.params_job(ref)
    comprobar("STAR: el .ga coincide con el trabajo de referencia real; el servidor completa 3 valores",
              pt.regla_a(ga, pj) == [] and pt.completados(ga, pj) == {"outWig|outWigStrand": False, "perf|outBAMsortingBinsN": 50.0,
                                                                       "perf|winAnchorMultimapNmax": 50.0}, pt.regla_a(ga, pj))
    if REF_FC_REAL.exists():
        fc = json.loads(REF_FC_REAL.read_text(encoding="utf-8"))
        ga, pj = pt.params_ga(pasos["featureCounts"]), pt.params_job(fc)
        comprobar("featureCounts: el .ga coincide con el trabajo con Singleton del 21/11 y no hay valores completados",
                  pt.regla_a(ga, pj) == [] and pt.completados(ga, pj) == {}, pt.regla_a(ga, pj))
    else:
        comprobar(f"featureCounts: falta {REF_FC_REAL}", False)

    tmp, con, inst, m = escenario("TN: historia con almacenamiento temporal", preferido="corral4-scratch")
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("se detiene antes de lanzar", cod == 2 and "corral4-scratch" in txt and not invocaciones(inst), txt[-300:])

    print("\nEscenario TO: registro bloqueado por otro proceso")
    tmp = Path(tempfile.mkdtemp())
    TEMPORALES.append(tmp)
    (tmp / "registro.tsv.lock").write_text("otro", encoding="utf-8")
    try:
        with pt.bloqueo(tmp / "registro.tsv", espera=1):
            pass
        cod, msj = 0, ""
    except pt.Detener as e:
        cod, msj = 2, str(e)
    comprobar("se detiene nombrando el .lock", cod == 2 and "registro.tsv.lock" in msj and "borrarlo" in msj, msj)

    def fastq_vacio(e, o):
        if e == "ERR164622" and o["intento"] == 1:
            o["g"].m["datasets"][o["fq"]["forward"]].update(contenido="", file_size=0)
    tmp, con, inst, m = escenario("TP: FASTQ vacío", opc={"cambio": fastq_vacio})
    cod, txt = correr(tmp, con, PILOTO_T)
    reg = leer(tmp / "registro.tsv")
    comprobar("falla de servidor ('ok con salidas vacías'), relanzada en .eu y ok", cod == 0 and len(reg) == 2
              and "FASTQ vacío" in reg[1]["motivo"] and ver(tmp)["ERR164622"]["resultado"] == "ok", (reg, txt[-500:]))

    tmp, con, inst, m = escenario("TQ: carpetas sin registro")
    (tmp / "datos_seo" / "muestras" / "ERR164561").mkdir(parents=True)
    (tmp / "datos_seo" / "muestras" / "ERR164561" / "trabajos.json").write_text("{}", encoding="utf-8")
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("se detiene sin lanzar", cod == 2 and "no figura en el registro" in txt and not invocaciones(inst), txt[-300:])

    tmp, con, inst, m = escenario("TR1: el paso no trae el trabajo del aplanado", opc={"paso_sin_trabajo": True})
    cod, txt = correr(tmp, con, PILOTO_T)
    trab = json.loads((tmp / "datos_seo" / "muestras" / "ERR164481" / "trabajos.json").read_text(encoding="utf-8")) \
        if (tmp / "datos_seo" / "muestras" / "ERR164481" / "trabajos.json").exists() else {}
    comprobar("lo encuentra entre los trabajos de la invocación por la herramienta; piloto ok",
              cod == 0 and trab.get("aplanado", {}).get("tool_id") == "__FLATTEN__", txt[-500:])

    def ocultar_aplanado(e, o):
        o["g"].opc["ocultar_trabajos"] = {j for j, x in o["g"].m["jobs"].items() if x["tool_id"] == "__FLATTEN__"}
    tmp, con, inst, m = escenario("TR2: el trabajo del aplanado no aparece en ningún lado",
                                  opc={"paso_sin_trabajo": True, "cambio": ocultar_aplanado})
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("FALLA nombrando el aplanado, sin purgar", cod == 1 and all("aplanado: no se encontró el trabajo" in x["detalle"]
                                                                       for x in ver(tmp).values()) and "no se purga nada" in txt,
              txt[-500:])

    # ---------------------------------------------------------------- P3 y P4 (24/11)
    def posts(inst, tipo):
        return [c for g in inst.values() for c in g.llamadas if c[0] == "post" and c[1].endswith("/tools/fetch") == (tipo == "subida")]

    tmp, con, inst, m = escenario("TT1: vence el plazo al lanzar", opc={"vence": "invocacion"})
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("código 3, nombra la etapa y dice NO volver a correr sin comprobar en Galaxy",
              cod == 3 and "durante «[org] lanzando la invocación" in txt and "NO volver a correr" in txt
              and "ReadTimeout" in txt, txt[-600:])
    comprobar("sin registro, una sola subida y un solo intento de lanzamiento (no reintenta lo que crea algo)",
              not (tmp / "registro.tsv").exists() and len(posts(inst, "subida")) == 1 and len(posts(inst, "invocacion")) == 1,
              (len(posts(inst, "subida")), len(posts(inst, "invocacion"))))

    tmp, con, inst, m = escenario("TT2: vence el plazo al subir la lista", opc={"vence": "subida"})
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("código 3, «subiendo la lista», volver a correr es seguro; sin lanzar ni registrar",
              cod == 3 and "subiendo la lista lista_piloto__org.txt" in txt and "es seguro (sube otra)" in txt
              and not posts(inst, "invocacion") and not (tmp / "registro.tsv").exists(), txt[-600:])

    tmp, con, inst, m = escenario("TT3: no responde la consulta del almacenamiento (24/11)", opc={"vence": "almacenamiento"})
    cod, txt = correr(tmp, con, PILOTO_T)
    comprobar("código 3, nombra la etapa, retoma desde el registro; sin subir ni lanzar",
              cod == 3 and "comprobando el almacenamiento preferido" in txt and "retoma desde el registro" in txt
              and not posts(inst, "subida") and not posts(inst, "invocacion"), txt[-600:])

    tmp, con, inst, m = escenario("TT4: error de BioBlend al purgar", opc={"vence": "purga"})
    cod, txt = correr(tmp, con, PILOTO_T, ["--purgar"])
    comprobar("código 3, «purgando», volver a correr es seguro; la lista quedó registrada antes",
              cod == 3 and "purgando 24 datasets" in txt and "purgar lo que ya está purgado" in txt
              and len(leer(tmp / "purgas.tsv")) == 24, txt[-600:])

    tmp, con, inst, m = escenario("TT5: error de programa (no de comunicación)", opc={"error_programa": True})
    try:
        cod, txt = correr(tmp, con, PILOTO_T)
        escondido = True
    except KeyError:
        escondido = False
    comprobar("no se esconde como falla de comunicación: sale el error de programa", not escondido)

    tmp, con, inst, m = escenario("TT6: avance visible")
    cod, txt = correr(tmp, con, PILOTO_T)
    marcas = ["[org] conectando", "[org] buscando la historia de producción", "[org] comprobando el almacenamiento preferido",
              "[org] buscando el GTF", "[org] subiendo la lista", "[org] verificando la lista subida",
              "[org] lanzando la invocación (intento 1; 4 corrida(s))", "[org] esperando la invocación",
              "[org] verificando y descargando ERR164561", "piloto: armando la lista de purga"]
    pos = [txt.find(x) for x in marcas]
    comprobar("las 10 etapas aparecen en orden, cada una con la hora, y el piloto termina bien",
              cod == 0 and -1 not in pos and pos == sorted(pos)
              and all(f"{pt.ahora()[:10]}" in txt[max(0, i - 20):i] for i in pos), list(zip(marcas, pos)))

    print("\nEscenario TS: respuestas reales de usegalaxy.org (aplanado)")
    real = json.loads((RAIZ / "scripts" / "pruebas" / "datos" / "respuestas_galaxy_reales.json").read_text(encoding="utf-8"))
    comprobar("dato real: el FASTQ aplanado figura creado por fasterq-dump, no por el aplanado (por eso se usa el paso)",
              real["dataset_aplanado"]["creating_job"] != real["trabajo_aplanado"]["id"]
              and real["trabajo_aplanado"]["outputs"] == {}, real["dataset_aplanado"]["creating_job"])
    tmp_r = Path(tempfile.mkdtemp())
    TEMPORALES.append(tmp_r)
    prob, _ = pt.reglas_trabajo(real["trabajo_aplanado"], pasos["Aplanar pares"], "aplanado", "real", tmp_r)
    comprobar("el trabajo real de aplanado (etapa 1) cumple R-a contra el paso del .ga", prob == [], prob)

    for t in TEMPORALES:
        shutil.rmtree(t, ignore_errors=True)
    print(f"\nResumen: {n_ok} OK, {n_falla} FALLA")
    sys.exit(1 if n_falla else 0)


if __name__ == "__main__":
    main()

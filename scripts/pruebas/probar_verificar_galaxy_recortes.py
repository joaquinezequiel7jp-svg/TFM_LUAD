#!/usr/bin/env python3
"""
Prueba de scripts/verificar_galaxy_recortes.py sin conexión a Galaxy: se arma un
registros_galaxy.json inventado (2 muestras x 3 ramas) con situaciones conocidas
y se corre el script con --desde-json.

  rama  muestra  situación                                                    resultado esperado
  T0    ERR1     STAR y featureCounts originales ok                           completo
  T0    ERR2     STAR original en error; relanzado "ok" con BAM vacío;
                 relanzado otra vez y válido; featureCounts manual sobre el
                 válido (y otro sobre el BAM vacío)                           completo
  T1    ERR1     STAR ok; featureCounts "ok" con resumen vacío                falta featureCounts
  T1    ERR2     STAR original en error; relanzado en curso                   STAR en curso
  T4    ERR1     STAR ok y featureCounts ok; además un STAR manual con otro
                 parámetro (outFilterMultimapNmax 10 en vez de 20)            completo (el manual, no válido)
  T4    ERR2     STAR original en error; manual con otra versión de STAR      falta STAR válido

Escenario C (agregado el 2026-11-18): combinación corrida en otro servidor ("eu"),
fuera de la invocación, con la muestra solo en los parámetros de fasterq_dump:
  T0    ERR3     STAR externo con los parámetros de la referencia; otro STAR
                 externo con outFilterMultimapNmax 10; featureCounts externo  completo, servidor eu
Escenario D: --externo-url sin --externo-historia -> se detiene.
(2026-11-18) En A, además, un featureCounts del piloto sobre un BAM de HISAT2
(job que no es STAR): figura como fuera de la comparación, no como no válido.

Uso (desde la carpeta TFM_LUAD):  python scripts/pruebas/probar_verificar_galaxy_recortes.py
"""
import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path("scripts/verificar_galaxy_recortes.py")
if not SCRIPT.exists():
    sys.exit("Ejecutar desde la carpeta TFM_LUAD")
STAR = "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.11b+galaxy1"
STAR_OTRA = "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.10b+galaxy4"
FC = "toolshed.g2.bx.psu.edu/repos/iuc/featurecounts/featurecounts/2.1.1+galaxy1"
TRIM = "toolshed.g2.bx.psu.edu/repos/pjbriggs/trimmomatic/trimmomatic/0.39+galaxy2"

jobs, ds, pasos = {}, {}, {}
n = [0]


def dataset(nombre, tam=1000, creador=None):
    n[0] += 1
    i = f"d{n[0]}"
    ds[i] = {"id": i, "hid": n[0], "name": nombre, "state": "ok", "file_size": tam, "creating_job": creador}
    return i


def job(jid, tool, estado, params, inputs, salidas, paso=None, t="2026-11-04T00:00"):
    out = {k: {"id": dataset(f"{jid}:{k}", tam, jid), "src": "hda"} for k, tam in salidas.items()}
    jobs[jid] = {"id": jid, "tool_id": tool, "state": estado, "create_time": t, "params": params,
                 "inputs": {k: {"id": v, "src": "hda"} for k, v in inputs.items()}, "outputs": out}
    if paso:
        pasos.setdefault(paso, []).append(jid)
    return out


def p_star(multimap="20", invocacion=True):
    p = {"singlePaired": json.dumps({"sPaired": "paired_collection"}),
         "refGenomeSource": json.dumps({"genomeDir": "hg38canon", "sjdbGTFfile": {"values": [{"id": "gtf", "src": "hda"}]}}),
         "algo": json.dumps({"outFilterMultimapNmax": multimap})}
    if invocacion:
        p["__workflow_invocation_uuid__"] = '"u1"'
    return p


P_FC = {"strand_specificity": '"0"', "anno": json.dumps({"reference_gene_sets": {"values": [{"id": "gtf", "src": "hda"}]}})}
STAR_OK = {"mapped_reads": 5000, "output_log": 2000, "reads_per_gene": 1500}
FC_OK = {"output_short": 900, "output_summary": 300}

crudos = {m: dataset(f"{m}:forward") for m in ("ERR1", "ERR2")}
recort = {}
for r in ("T1", "T4"):
    for m in ("ERR1", "ERR2"):
        o = job(f"trim_{r}_{m}", TRIM, "ok", {}, {"input": crudos[m]}, {"fastq_out_r1_paired": 100}, paso=f"Trimmomatic {r}")
        ds[o["fastq_out_r1_paired"]["id"]]["name"] = f"Trimmomatic on {m}:forward (R1 paired)"
        recort[(r, m)] = o["fastq_out_r1_paired"]["id"]


def entrada(r, m):
    return {"singlePaired|input1": crudos[m] if r == "T0" else recort[(r, m)]}


# T0 ERR1: completo
o = job("s0_1", STAR, "ok", p_star(), entrada("T0", "ERR1"), STAR_OK, "STAR T0")
job("f0_1", FC, "ok", dict(P_FC, __workflow_invocation_uuid__='"u1"'), {"alignment": o["mapped_reads"]["id"]}, FC_OK, "featureCounts T0")
# T0 ERR2: error -> manual vacío -> manual válido
o = job("s0_2", STAR, "error", p_star(), entrada("T0", "ERR2"), {k: 0 for k in STAR_OK}, "STAR T0")
job("f0_2", FC, "paused", dict(P_FC, __workflow_invocation_uuid__='"u1"'), {"alignment": o["mapped_reads"]["id"]}, {k: 0 for k in FC_OK}, "featureCounts T0")
o = job("s0_2b", STAR, "ok", p_star(invocacion=False), entrada("T0", "ERR2"), {k: 0 for k in STAR_OK}, t="2026-11-06T00:00")
job("f0_2b", FC, "ok", P_FC, {"alignment": o["mapped_reads"]["id"]}, FC_OK, t="2026-11-06T01:00")
o = job("s0_2c", STAR, "ok", p_star(invocacion=False), entrada("T0", "ERR2"), STAR_OK, t="2026-11-09T00:00")
job("f0_2c", FC, "ok", P_FC, {"alignment": o["mapped_reads"]["id"]}, FC_OK, t="2026-11-09T01:00")
# T1 ERR1: featureCounts con resumen vacío
o = job("s1_1", STAR, "ok", p_star(), entrada("T1", "ERR1"), STAR_OK, "STAR T1")
job("f1_1", FC, "ok", dict(P_FC, __workflow_invocation_uuid__='"u1"'), {"alignment": o["mapped_reads"]["id"]},
    {"output_short": 900, "output_summary": 0}, "featureCounts T1")
# T1 ERR2: relanzado en curso
job("s1_2", STAR, "error", p_star(), entrada("T1", "ERR2"), {k: 0 for k in STAR_OK}, "STAR T1")
job("s1_2b", STAR, "running", p_star(invocacion=False), entrada("T1", "ERR2"), {k: 0 for k in STAR_OK}, t="2026-11-09T00:00")
# T4 ERR1: completo + un manual con otro parámetro
o = job("s4_1", STAR, "ok", p_star(), entrada("T4", "ERR1"), STAR_OK, "STAR T4")
job("f4_1", FC, "ok", dict(P_FC, __workflow_invocation_uuid__='"u1"'), {"alignment": o["mapped_reads"]["id"]}, FC_OK, "featureCounts T4")
job("s4_1b", STAR, "ok", p_star(multimap="10", invocacion=False), entrada("T4", "ERR1"), STAR_OK, t="2026-11-07T00:00")
# T4 ERR2: original en error; manual con otra versión
job("s4_2", STAR, "error", p_star(), entrada("T4", "ERR2"), {k: 0 for k in STAR_OK}, "STAR T4")
job("s4_2b", STAR_OTRA, "ok", p_star(invocacion=False), entrada("T4", "ERR2"), STAR_OK, t="2026-11-07T00:00")

# featureCounts del piloto: su BAM lo creó un HISAT2 (no se lee: no es STAR ni featureCounts)
bam_hisat = dataset("HISAT2 on data 1: aligned reads (BAM)", 5000, "hisat_piloto")
job("f_pil", "toolshed.g2.bx.psu.edu/repos/iuc/featurecounts/featurecounts/2.0.1+galaxy2", "ok", P_FC,
    {"alignment": bam_hisat}, FC_OK, t="2026-10-21T02:40")

reg = {"invocacion": "prueba", "historia": "h", "leido": "2026-11-09T00:00:00", "pasos": pasos, "jobs": jobs, "datasets": ds}

ok = falla = 0


def comprobar(desc, cond, detalle=""):
    global ok, falla
    print(("  OK    " if cond else "  FALLA ") + desc + ("" if cond or not detalle else f"\n          {detalle}"))
    if cond:
        ok += 1
    else:
        falla += 1


with tempfile.TemporaryDirectory() as tmp:
    j = Path(tmp) / "registros_galaxy.json"
    j.write_text(json.dumps(reg), encoding="utf-8")
    sal = Path(tmp) / "salida"
    r = subprocess.run([sys.executable, str(SCRIPT), "--desde-json", str(j), "--salida", str(sal)], capture_output=True, text=True)
    print("\nEscenario A: registros inventados")
    comprobar("el script termina sin error", r.returncode == 0, r.stderr[-500:])
    if r.returncode == 0:
        res = {(x["rama"], x["muestra"]): x for x in csv.DictReader(open(sal / "resumen_por_muestra.tsv", encoding="utf-8"), delimiter="\t")}
        jv = {x["job"]: x for x in csv.DictReader(open(sal / "jobs_verificados.tsv", encoding="utf-8"), delimiter="\t")}
        esperado = {("T0", "ERR1"): "completo", ("T0", "ERR2"): "completo", ("T1", "ERR1"): "falta featureCounts",
                    ("T1", "ERR2"): "STAR en curso", ("T4", "ERR1"): "completo", ("T4", "ERR2"): "falta STAR válido"}
        for k, v in esperado.items():
            comprobar(f"{k[0]} {k[1]}: {v}", res.get(k, {}).get("estado") == v, res.get(k))
        comprobar("rama deducida por procedencia: s1_1 es T1 y s4_1 es T4", jv["s1_1"]["rama"] == "T1" and jv["s4_1"]["rama"] == "T4")
        comprobar("T0 ERR2 usa el STAR s0_2c y el featureCounts f0_2c",
                  res[("T0", "ERR2")]["star_a_usar"] == "s0_2c" and res[("T0", "ERR2")]["fc_a_usar"] == "f0_2c")
        comprobar("s0_2b ('ok' con BAM vacío) no es válido por salidas vacías",
                  jv["s0_2b"]["valido"] == "False" and jv["s0_2b"]["salidas_no_vacias"] == "False")
        comprobar("f0_2b no es válido porque su BAM viene de un STAR inválido",
                  jv["f0_2b"]["valido"] == "False" and jv["f0_2b"]["entrada_valida"] == "False")
        comprobar("s4_1b no es válido por parámetros distintos (outFilterMultimapNmax)",
                  jv["s4_1b"]["parametros_ok"] == "False" and "outFilterMultimapNmax" in jv["s4_1b"]["parametros_distintos"])
        comprobar("s4_2b no es válido por otra versión", jv["s4_2b"]["version_ok"] == "False")
        comprobar("los relanzados manuales con los mismos parámetros sí pasan (s0_2c)",
                  jv["s0_2c"]["parametros_ok"] == "True" and jv["s0_2c"]["origen"] == "manual")
        txt = (sal / "verificacion_galaxy.txt").read_text(encoding="utf-8")
        comprobar("informe: 3 de 6 combinaciones completas", "completas (STAR y featureCounts válidos): 3" in txt)
        comprobar("informe: lista s0_2b entre los 'ok' no válidos", "job s0_2b: salidas vacías" in txt, txt)
        comprobar("featureCounts del piloto: fuera de la comparación, no entre los no válidos",
                  jv["f_pil"]["fuera_de_comparacion"] == "True" and "job f_pil (creado" in txt
                  and "featureCounts ? ? job f_pil" not in txt, txt[-500:])

    print("\nEscenario C: combinación en otro servidor (eu)")
    pre = "eu:"
    exj, exd = {}, {}

    def ex_ds(i, nombre, tam, creador):
        exd[pre + i] = {"id": pre + i, "hid": len(exd) + 1, "name": nombre, "state": "ok", "file_size": tam,
                        "creating_job": pre + creador if creador else None}
        return pre + i

    def ex_job(jid, tool, estado, params, inputs, salidas):
        out = {k: {"id": ex_ds(f"{jid}_{k}", k, tam, jid), "src": "hda"} for k, tam in salidas.items()}
        exj[pre + jid] = {"id": pre + jid, "tool_id": tool, "state": estado, "create_time": "2026-11-17T20:00",
                          "params": params, "inputs": {k: {"id": v, "src": "hda"} for k, v in inputs.items()}, "outputs": out}
        return out

    fq = ex_job("fq3", "toolshed.g2.bx.psu.edu/repos/iuc/sra_tools/fasterq_dump/3.1.1+galaxy1", "ok",
                {"input": json.dumps({"accession": "ERR3"})}, {}, {"forward": 3000})
    p_ref = {k: json.loads(v) for k, v in p_star(invocacion=False).items()}
    o = ex_job("s0_3", STAR, "ok", p_star(invocacion=False), {"singlePaired|input1": fq["forward"]["id"]}, STAR_OK)
    ex_job("s0_3x", STAR, "ok", p_star(multimap="10", invocacion=False), {"singlePaired|input1": fq["forward"]["id"]}, STAR_OK)
    ex_job("f0_3", FC, "ok", P_FC, {"alignment": o["mapped_reads"]["id"]}, FC_OK)
    externo = {"alias": "eu", "url": "https://usegalaxy.eu", "historia": "hx", "leido": "2026-11-18T00:00:00",
               "referencia_star": {"origen": "referencia de prueba", "tool_id": STAR, "params": p_ref},
               "jobs": exj, "datasets": exd}
    jx = Path(tmp) / "externo.json"
    jx.write_text(json.dumps(externo), encoding="utf-8")
    salc = Path(tmp) / "salida_c"
    r = subprocess.run([sys.executable, str(SCRIPT), "--desde-json", str(j), "--externo-desde-json", str(jx),
                        "--salida", str(salc)], capture_output=True, text=True)
    comprobar("el script termina sin error", r.returncode == 0, r.stderr[-500:])
    if r.returncode == 0:
        res = {(x["rama"], x["muestra"]): x for x in csv.DictReader(open(salc / "resumen_por_muestra.tsv", encoding="utf-8"), delimiter="\t")}
        jv = {x["job"]: x for x in csv.DictReader(open(salc / "jobs_verificados.tsv", encoding="utf-8"), delimiter="\t")}
        comprobar("muestra ERR3 deducida de los parámetros de fasterq_dump", ("T0", "ERR3") in res, sorted(res))
        c = res.get(("T0", "ERR3"), {})
        comprobar("T0 ERR3: completo, con el STAR y el featureCounts de eu",
                  c.get("estado") == "completo" and c.get("star_a_usar") == "eu:s0_3" and c.get("fc_a_usar") == "eu:f0_3", c)
        comprobar("servidor del STAR a usar = eu", c.get("servidor_star") == "eu", c)
        comprobar("el STAR externo igual a la referencia es válido y figura como externo",
                  jv["eu:s0_3"]["valido"] == "True" and jv["eu:s0_3"]["origen"] == "externo (eu)", jv.get("eu:s0_3"))
        comprobar("el STAR externo con otro parámetro no es válido",
                  jv["eu:s0_3x"]["parametros_ok"] == "False" and "outFilterMultimapNmax" in jv["eu:s0_3x"]["parametros_distintos"])
        comprobar("las combinaciones de .org no cambian (T4 ERR2 sigue sin STAR válido)",
                  res[("T4", "ERR2")]["estado"] == "falta STAR válido")
        txt = (salc / "verificacion_galaxy.txt").read_text(encoding="utf-8")
        comprobar("informe: nombra el servidor externo y la referencia", "Servidor externo 'eu'" in txt and "referencia de prueba" in txt, txt[:400])
        comprobar("registros_galaxy.json guarda el servidor externo",
                  "externos" in json.loads((salc / "registros_galaxy.json").read_text(encoding="utf-8")))

    print("\nEscenario D: --externo-url sin --externo-historia")
    r = subprocess.run([sys.executable, str(SCRIPT), "--desde-json", str(j), "--externo-url", "https://usegalaxy.eu",
                        "--salida", str(Path(tmp) / "d")], capture_output=True, text=True)
    comprobar("se detiene con mensaje", r.returncode != 0 and "Falta --externo-historia" in r.stderr, r.stderr)

    print("\nEscenario B: falta --invocacion y --desde-json")
    r = subprocess.run([sys.executable, str(SCRIPT), "--salida", str(Path(tmp) / "b")], capture_output=True, text=True)
    comprobar("se detiene con mensaje", r.returncode != 0 and "Falta --invocacion" in r.stderr, r.stderr)

print(f"\nResumen: {ok} OK, {falla} FALLA")
sys.exit(1 if falla else 0)

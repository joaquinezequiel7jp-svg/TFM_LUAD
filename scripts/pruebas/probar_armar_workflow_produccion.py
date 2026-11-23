#!/usr/bin/env python3
"""
Prueba de scripts/armar_workflow_produccion.py.

Escenario A  con los workflows reales del repositorio (v2 y comparación de recortes):
             termina; 8 pasos en el principal y 4 en el de BAM; STAR con el estado
             idéntico al de la comparación; featureCounts con una sola diferencia
             (only_both_ends true -> false); versiones fijadas; las 8 salidas marcadas
             esperadas y ni FASTQ ni BAM marcados; FastQC conectado a la colección
             aplanada (unión "_"); pasos del workflow de BAM idénticos al principal;
             volver a correrlo da los mismos archivos (byte por byte); todos los uuid
             (workflow, pasos, salidas) son de versión 4 y no se repiten.
Escenario B  el featureCounts de origen ya tiene only_both_ends = false -> se detiene.
Escenario C  el STAR de origen usa otra versión -> se detiene.
Escenario D  el v2 no tiene el paso "FastQC crudas" -> se detiene.

Uso (desde la carpeta TFM_LUAD): python scripts/pruebas/probar_armar_workflow_produccion.py
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]
SCRIPT = RAIZ / "scripts" / "armar_workflow_produccion.py"
V2 = RAIZ / "galaxy" / "workflows" / "LUAD_Seo_RNAseq_conteos_v2.ga"
COMP = RAIZ / "galaxy" / "workflows" / "LUAD_Seo_comparacion_recortes_v1.ga"
sys.path.insert(0, str(RAIZ / "scripts"))
import armar_workflow_produccion as awp  # noqa: E402

n_ok = n_falla = 0


def comprobar(desc, cond, detalle=""):
    global n_ok, n_falla
    if cond:
        n_ok += 1
        print(f"  OK    {desc}")
    else:
        n_falla += 1
        print(f"  FALLA {desc}" + (f"\n        {str(detalle)[:600]}" if detalle else ""))


def correr(v2, comp, salida):
    return subprocess.run([sys.executable, str(SCRIPT), "--v2", str(v2), "--comparacion", str(comp), "--salida", str(salida)],
                          capture_output=True, text=True)


def leer(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def paso(wf, etiqueta):
    return next(s for s in wf["steps"].values() if s["label"] == etiqueta)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        print("Escenario A: workflows reales")
        r = correr(V2, COMP, tmp / "A")
        archivos = ["LUAD_Seo_produccion_v1.ga", "LUAD_Seo_produccion_desde_BAM_v1.ga", "armado_workflow_produccion.txt"]
        comprobar("termina sin error y escribe los 3 archivos",
                  r.returncode == 0 and all((tmp / "A" / f).exists() for f in archivos), r.stderr[-500:])
        if r.returncode == 0:
            p = leer(tmp / "A" / archivos[0])
            b = leer(tmp / "A" / archivos[1])
            c = leer(COMP)
            comprobar("8 pasos en el principal y 4 en el de BAM", len(p["steps"]) == 8 and len(b["steps"]) == 4)
            comprobar("STAR: estado idéntico al 'STAR T0' de la comparación (texto completo)",
                      paso(p, "STAR")["tool_state"] == paso(c, "STAR T0")["tool_state"])
            d = awp.diferencias(awp.estado(paso(c, "featureCounts T0")), awp.estado(paso(p, "featureCounts")))
            comprobar("featureCounts: una sola diferencia, only_both_ends true -> false",
                      d == [("pe_parameters.only_both_ends", True, False)], d)
            herramientas = {s["tool_id"] for s in p["steps"].values() if s["type"] == "tool"}
            comprobar("versiones: todas las herramientas con la versión fijada (más el aplanado)",
                      herramientas == set(awp.VERSIONES.values()) | {"__FLATTEN__"}, herramientas)
            marcadas = {o["label"] for s in p["steps"].values() for o in s["workflow_outputs"]}
            esperadas = {"log_descarga", "fastqc_crudas_datos", "star_log", "star_genecounts", "star_quimericos",
                         "fc_conteos", "fc_resumen", "flagstat"}
            comprobar("salidas marcadas: las 8 esperadas", marcadas == esperadas, marcadas ^ esperadas)
            nombres = {o["output_name"] for s in p["steps"].values() for o in s["workflow_outputs"]}
            comprobar("ni FASTQ (list_paired) ni BAM (mapped_reads) ni HTML de FastQC marcados",
                      not nombres & {"list_paired", "mapped_reads", "html_file"}, nombres)
            fq, fl = paso(p, "FastQC crudas"), paso(p, "Aplanar pares")
            comprobar("FastQC conectado a la colección aplanada, con unión '_'",
                      fq["input_connections"]["input_file"][0]["id"] == fl["id"]
                      and json.loads(fl["tool_state"])["join_identifier"] == "_")
            iguales = all(awp.estado(paso(b, et)) == awp.estado(paso(p, et)) and paso(b, et)["tool_id"] == paso(p, et)["tool_id"]
                          for et in ("featureCounts", "flagstat"))
            comprobar("workflow de BAM: featureCounts y flagstat idénticos al principal, conectados a la colección de BAM",
                      iguales and paso(b, "featureCounts")["input_connections"]["alignment"][0]["id"] == 0)
            def uuids(wf):
                return [wf["uuid"]] + [s["uuid"] for s in wf["steps"].values()] + \
                       [o["uuid"] for s in wf["steps"].values() for o in s["workflow_outputs"]]
            todos = uuids(p) + uuids(b)
            comprobar("uuid de versión 4 (los exige Galaxy) y sin repetir",
                      all(awp.uuid.UUID(u).version == 4 and str(awp.uuid.UUID(u)) == u for u in todos)
                      and len(set(todos)) == len(todos), [u for u in todos if awp.uuid.UUID(u).version != 4][:3])
            r2 = correr(V2, COMP, tmp / "A2")
            comprobar("volver a correrlo da los mismos archivos (byte por byte)",
                      r2.returncode == 0 and all((tmp / "A" / f).read_bytes() == (tmp / "A2" / f).read_bytes() for f in archivos))
            inf = (tmp / "A" / archivos[2]).read_text(encoding="utf-8")
            comprobar("informe: STAR sin diferencias y featureCounts con only_both_ends True -> False",
                      "STAR (comparación 'STAR T0'): 0 diferencia(s)" in inf
                      and "pe_parameters.only_both_ends True -> False" in inf, inf[:800])

        print("\nEscenario B: el featureCounts de origen ya tiene only_both_ends = false")
        c = leer(COMP)
        f = paso(c, "featureCounts T0")
        e = json.loads(f["tool_state"]); e["pe_parameters"]["only_both_ends"] = False; f["tool_state"] = json.dumps(e)
        (tmp / "compB.ga").write_text(json.dumps(c), encoding="utf-8")
        r = correr(V2, tmp / "compB.ga", tmp / "B")
        comprobar("se detiene y no escribe los workflows",
                  r.returncode != 0 and "only_both_ends" in r.stderr + r.stdout and not (tmp / "B").exists(), r.stderr[-300:])

        print("\nEscenario C: el STAR de origen usa otra versión")
        c = leer(COMP)
        s = paso(c, "STAR T0"); s["tool_id"] = s["tool_id"].replace("2.7.11b+galaxy1", "2.7.11b+galaxy0")
        (tmp / "compC.ga").write_text(json.dumps(c), encoding="utf-8")
        r = correr(V2, tmp / "compC.ga", tmp / "C")
        comprobar("se detiene nombrando la versión fijada", r.returncode != 0 and "versión fijada" in r.stderr + r.stdout, r.stderr[-300:])

        print("\nEscenario D: el v2 no tiene el paso 'FastQC crudas'")
        v = leer(V2)
        paso(v, "FastQC crudas")["label"] = "otro nombre"
        (tmp / "v2D.ga").write_text(json.dumps(v), encoding="utf-8")
        r = correr(tmp / "v2D.ga", COMP, tmp / "D")
        comprobar("se detiene nombrando la etiqueta que falta", r.returncode != 0 and "FastQC crudas" in r.stderr + r.stdout, r.stderr[-300:])

    print(f"\nResumen: {n_ok} OK, {n_falla} FALLA")
    sys.exit(1 if n_falla else 0)


if __name__ == "__main__":
    main()

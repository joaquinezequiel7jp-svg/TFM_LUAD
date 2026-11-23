#!/usr/bin/env python3
"""
Arma los workflows de producción de Seo a partir de los workflows ya usados
(diseño aprobado el 2026-11-22; documentacion/diseno_analisis.md §1, "Workflow de
producción de Seo"). Los .ga NO se escriben a mano: este script copia los pasos de
los workflows existentes, aplica solo los cambios declarados y comprueba por código
que no cambió nada más.

Workflow principal, LUAD_Seo_produccion_v1 (entradas: lista de corridas ERR y GTF):
  paso  herramienta (versión fija)          origen
  2     fasterq_dump 3.1.1+galaxy1          copia del paso "Descarga SRA" del workflow v2, sin cambios
  3     Flatten collection (__FLATTEN__)    nuevo (como la colección 148 de la etapa 1): ERR..._forward / _reverse
  4     FastQC 0.74+galaxy1                 copia del paso "FastQC crudas" del v2, sin cambios, sobre la colección aplanada
  5     rna_star 2.7.11b+galaxy1            copia EXACTA del paso "STAR T0" de la comparación de recortes
  6     featurecounts 2.1.1+galaxy1         copia del "featureCounts T0" de la comparación; único cambio:
                                            pe_parameters.only_both_ends = false (decisión del 21/11)
  7     samtools_flagstat 2.0.8             nuevo (decisión del 21/11), sobre el BAM de STAR
Salidas marcadas (van al almacenamiento permanente): log de la descarga, fastqc_data.txt
(sin HTML), log de STAR, conteos por gen, uniones quiméricas, conteos y resumen de
featureCounts, flagstat. FASTQ y BAM no se marcan (temporales; se purgan).

Workflow para las corridas reusadas, LUAD_Seo_produccion_desde_BAM_v1 (entradas:
colección de BAM y GTF): los pasos de featureCounts y flagstat, idénticos a los del
principal (decisión B del 21/11).

Controles (si alguno falla, se detiene y no escribe nada):
  - fasterq_dump, FastQC y STAR: estado de la herramienta idéntico al del origen;
  - featureCounts: la única diferencia con el origen es pe_parameters.only_both_ends (true -> false);
  - versiones: las fijadas el 22/11 (comprobadas en .org y .eu);
  - conexiones: cada paso se conecta solo con pasos anteriores que existen;
  - los pasos del workflow desde BAM son idénticos a los del principal.
Los identificadores (uuid) se derivan del nombre del workflow y del paso: volver a
correr el script produce los mismos archivos, byte por byte. Galaxy exige uuid de
versión 4 ("Invalid step UUID4", 22/11): se toma el uuid5 del nombre y se le ponen
los bits de versión 4 (sigue siendo reproducible y es un UUID4 válido).

Uso (desde la carpeta TFM_LUAD):
  python scripts/armar_workflow_produccion.py \\
      --v2 galaxy/workflows/LUAD_Seo_RNAseq_conteos_v2.ga \\
      --comparacion galaxy/workflows/LUAD_Seo_comparacion_recortes_v1.ga \\
      --salida galaxy/workflows
Salidas: LUAD_Seo_produccion_v1.ga, LUAD_Seo_produccion_desde_BAM_v1.ga y
armado_workflow_produccion.txt (informe de cambios paso por paso).
Prueba: python scripts/pruebas/probar_armar_workflow_produccion.py
"""
import argparse
import copy
import json
import sys
import uuid
from pathlib import Path

VERSIONES = {  # fijadas el 2026-11-22 (bitácora): mismas en usegalaxy.org y usegalaxy.eu
    "fasterq_dump": "toolshed.g2.bx.psu.edu/repos/iuc/sra_tools/fasterq_dump/3.1.1+galaxy1",
    "fastqc": "toolshed.g2.bx.psu.edu/repos/devteam/fastqc/fastqc/0.74+galaxy1",
    "rna_star": "toolshed.g2.bx.psu.edu/repos/iuc/rgrnastar/rna_star/2.7.11b+galaxy1",
    "featurecounts": "toolshed.g2.bx.psu.edu/repos/iuc/featurecounts/featurecounts/2.1.1+galaxy1",
    "samtools_flagstat": "toolshed.g2.bx.psu.edu/repos/devteam/samtools_flagstat/samtools_flagstat/2.0.8",
}
CAMBIO_FC = ("pe_parameters", "only_both_ends")   # único cambio permitido en featureCounts
ESPACIO_UUID = uuid.UUID("2f6c3b8e-6d1a-4b7e-9a0c-5e4f7d2b1a90")  # fijo: uuids reproducibles


def fallar(msg):
    sys.exit(f"ERROR: {msg}")


def uid(*partes):
    base = uuid.uuid5(ESPACIO_UUID, "/".join(map(str, partes)))
    return str(uuid.UUID(bytes=base.bytes, version=4))   # versión 4, como exige Galaxy


def paso_por_etiqueta(wf, etiqueta, origen):
    pasos = [s for s in wf["steps"].values() if s.get("label") == etiqueta]
    if len(pasos) != 1:
        fallar(f"{origen}: se esperaba un paso con la etiqueta '{etiqueta}' y hay {len(pasos)}")
    return pasos[0]


def estado(paso):
    """tool_state como diccionario, sin las claves internas que Galaxy reescribe."""
    e = json.loads(paso["tool_state"]) if isinstance(paso["tool_state"], str) else dict(paso["tool_state"])
    for k in ("__page__", "__rerun_remap_job_id__", "chromInfo", "__input_ext"):
        e.pop(k, None)
    return e


def diferencias(a, b, ruta=()):
    """Lista de (ruta, valor en a, valor en b) donde dos estados difieren."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            out += diferencias(a.get(k, "<falta>"), b.get(k, "<falta>"), ruta + (k,))
        return out
    return [] if a == b else [(".".join(ruta), a, b)]


def copiar_paso(origen, nuevo_id, conexiones, salidas, nombre_wf, etiqueta=None):
    p = copy.deepcopy(origen)
    p["id"] = nuevo_id
    p["input_connections"] = conexiones
    p["uuid"] = uid(nombre_wf, nuevo_id)
    if etiqueta:
        p["label"] = p["name"] = etiqueta
    p["workflow_outputs"] = [{"label": lab, "output_name": out, "uuid": uid(nombre_wf, nuevo_id, out)} for out, lab in salidas]
    p["position"] = {"left": 220 * nuevo_id, "top": 200}
    p["post_job_actions"] = {}
    return p


def con(id_, salida):
    return [{"id": id_, "output_name": salida}]


def paso_entrada(nombre_wf, id_, etiqueta, descripcion, coleccion=None):
    p = {"id": id_, "type": "data_collection_input" if coleccion else "data_input", "label": etiqueta,
         "name": "Input dataset collection" if coleccion else "Input dataset", "annotation": descripcion,
         "inputs": [{"name": etiqueta, "description": descripcion}], "input_connections": {}, "outputs": [],
         "tool_id": None, "tool_version": None, "content_id": None, "errors": None, "when": None,
         "tool_state": json.dumps({"optional": False, "tag": None, **({"collection_type": coleccion} if coleccion else {})}),
         "uuid": uid(nombre_wf, id_), "position": {"left": 0, "top": 200 * id_}, "workflow_outputs": []}
    return p


def armar(v2, comp):
    inf = []
    # ---- pasos de origen
    o_fasterq = paso_por_etiqueta(v2, "Descarga SRA", "workflow v2")
    o_fastqc = paso_por_etiqueta(v2, "FastQC crudas", "workflow v2")
    o_star = paso_por_etiqueta(comp, "STAR T0", "workflow de comparación")
    o_fc = paso_por_etiqueta(comp, "featureCounts T0", "workflow de comparación")
    for p, clave in ((o_fasterq, "fasterq_dump"), (o_fastqc, "fastqc"), (o_star, "rna_star"), (o_fc, "featurecounts")):
        if p["tool_id"] != VERSIONES[clave]:
            fallar(f"el paso '{p['label']}' usa {p['tool_id']}, no la versión fijada {VERSIONES[clave]}")

    # ---- featureCounts: el único cambio
    e_fc = estado(o_fc)
    if e_fc.get(CAMBIO_FC[0], {}).get(CAMBIO_FC[1]) is not True:
        fallar(f"en el featureCounts de origen {'.'.join(CAMBIO_FC)} no es true; no se puede aplicar el cambio declarado")
    e_fc_nuevo = copy.deepcopy(json.loads(o_fc["tool_state"]))
    e_fc_nuevo[CAMBIO_FC[0]][CAMBIO_FC[1]] = False

    # ---- workflow principal
    N = "LUAD_Seo_produccion_v1"
    pasos = {}
    pasos[0] = paso_entrada(N, 0, "lista_corridas_ERR.txt", "Archivo de texto con una corrida ERR... por línea (ERP001058).")
    pasos[1] = paso_entrada(N, 1, "gencode_v36.gtf", "GENCODE v36 (gencode.v36.annotation.gtf, descomprimido, 1 383 072 363 B).")
    pasos[2] = copiar_paso(o_fasterq, 2, {"input|file_list": con(0, "output")}, [("log", "log_descarga")], N)
    pasos[3] = {"id": 3, "type": "tool", "label": "Aplanar pares", "name": "Flatten collection",
                "annotation": "Aplana list:paired -> list (ERR..._forward / ERR..._reverse), como la colección 148 de la etapa 1.",
                "tool_id": "__FLATTEN__", "tool_version": "1.0.0", "content_id": "__FLATTEN__", "errors": None, "when": None,
                "tool_state": json.dumps({"input": {"__class__": "ConnectedValue"}, "join_identifier": "_",
                                          "__page__": None, "__rerun_remap_job_id__": None}),
                "input_connections": {"input": con(2, "list_paired")}, "inputs": [], "outputs": [],
                "post_job_actions": {}, "uuid": uid(N, 3), "position": {"left": 660, "top": 400}, "workflow_outputs": []}
    pasos[4] = copiar_paso(o_fastqc, 4, {"input_file": con(3, "output")}, [("text_file", "fastqc_crudas_datos")], N)
    pasos[5] = copiar_paso(o_star, 5, {"singlePaired|input": con(2, "list_paired"),
                                       "refGenomeSource|GTFconditional|sjdbGTFfile": con(1, "output")},
                           [("output_log", "star_log"), ("reads_per_gene", "star_genecounts"),
                            ("chimeric_junctions", "star_quimericos")], N, etiqueta="STAR")
    pasos[6] = copiar_paso(o_fc, 6, {"alignment": con(5, "mapped_reads"), "anno|reference_gene_sets": con(1, "output")},
                           [("output_short", "fc_conteos"), ("output_summary", "fc_resumen")], N, etiqueta="featureCounts")
    pasos[6]["tool_state"] = json.dumps(e_fc_nuevo)
    pasos[6]["annotation"] = ("featureCounts como en la comparación de recortes (exon/gene_id, PE_fragments, sin quiméricos, "
                              "MAPQ>=10, sin hebra), contando también los pares con una sola lectura alineada "
                              "(only_both_ends = false; decisión del 2026-11-21).")
    pasos[7] = {"id": 7, "type": "tool", "label": "flagstat", "name": "Samtools flagstat",
                "annotation": "Resumen de banderas del BAM de STAR (incluye singletons; decisión del 2026-11-21).",
                "tool_id": VERSIONES["samtools_flagstat"], "content_id": VERSIONES["samtools_flagstat"], "tool_version": "2.0.8",
                "tool_shed_repository": {"changeset_revision": "a0d8e49a018c", "name": "samtools_flagstat", "owner": "devteam",
                                         "tool_shed": "toolshed.g2.bx.psu.edu"},
                "tool_state": json.dumps({"input1": {"__class__": "ConnectedValue"}, "output_fmt": "txt",
                                          "__page__": None, "__rerun_remap_job_id__": None}),
                "input_connections": {"input1": con(5, "mapped_reads")}, "inputs": [], "outputs": [], "errors": None,
                "when": None, "post_job_actions": {}, "uuid": uid(N, 7), "position": {"left": 1540, "top": 200},
                "workflow_outputs": [{"label": "flagstat", "output_name": "output1", "uuid": uid(N, 7, "output1")}]}
    principal = {"a_galaxy_workflow": "true", "format-version": "0.1", "name": N, "version": 1,
                 "annotation": ("Producción de Seo (ERP001058): fasterq-dump -> FastQC de las crudas -> STAR (parámetros del GDC, "
                                "hg38canon + GENCODE v36, sin recorte: T0) -> featureCounts (contando Singleton) y samtools flagstat. "
                                "Generado por scripts/armar_workflow_produccion.py."),
                 "tags": ["RNA-seq", "LUAD", "TFM", "produccion"], "uuid": uid(N), "steps": {str(k): v for k, v in pasos.items()}}

    # ---- workflow desde BAM (corridas reusadas)
    M = "LUAD_Seo_produccion_desde_BAM_v1"
    q = {0: paso_entrada(M, 0, "bam_STAR", "Colección (list) de BAM de STAR T0 de las corridas reusadas.", coleccion="list"),
         1: paso_entrada(M, 1, "gencode_v36.gtf", pasos[1]["annotation"])}
    q[2] = copiar_paso(pasos[6], 2, {"alignment": con(0, "output"), "anno|reference_gene_sets": con(1, "output")},
                       [("output_short", "fc_conteos"), ("output_summary", "fc_resumen")], M, etiqueta="featureCounts")
    q[3] = copiar_paso(pasos[7], 3, {"input1": con(0, "output")}, [("output1", "flagstat")], M, etiqueta="flagstat")
    desde_bam = {"a_galaxy_workflow": "true", "format-version": "0.1", "name": M, "version": 1,
                 "annotation": ("Corridas de Seo reusadas de la comparación de recortes (decisión B del 2026-11-21): featureCounts y "
                                "flagstat idénticos a LUAD_Seo_produccion_v1. Generado por scripts/armar_workflow_produccion.py."),
                 "tags": ["RNA-seq", "LUAD", "TFM", "produccion"], "uuid": uid(M), "steps": {str(k): v for k, v in q.items()}}

    # ---- controles
    def controlar(nombre, actual, origen, permitido):
        d = diferencias(estado(origen), estado(actual))
        inesperadas = [x for x in d if x[0] not in permitido]
        inf.append(f"  {nombre}: {len(d)} diferencia(s) con el origen" + ("" if not d else ": " +
                   "; ".join(f"{r} {a!r} -> {b!r}" for r, a, b in d)))
        if inesperadas or (permitido and not d):
            fallar(f"{nombre}: diferencias no declaradas con el origen: {inesperadas or 'falta el cambio declarado'}")
    inf.append("Estado de cada herramienta comparado con su paso de origen (se ignoran __page__, chromInfo, __input_ext):")
    controlar("fasterq_dump (v2 'Descarga SRA')", pasos[2], o_fasterq, set())
    controlar("FastQC (v2 'FastQC crudas')", pasos[4], o_fastqc, set())
    controlar("STAR (comparación 'STAR T0')", pasos[5], o_star, set())
    controlar("featureCounts (comparación 'featureCounts T0')", pasos[6], o_fc, {".".join(CAMBIO_FC)})
    for nombre, a, b in (("featureCounts desde BAM", q[2], pasos[6]), ("flagstat desde BAM", q[3], pasos[7])):
        if diferencias(estado(a), estado(b)) or a["tool_id"] != b["tool_id"]:
            fallar(f"{nombre}: no es idéntico al paso del workflow principal")
        inf.append(f"  {nombre}: idéntico al paso del workflow principal")
    for wf in (principal, desde_bam):
        for k, p in wf["steps"].items():
            for nom, lista in p["input_connections"].items():
                for c in (lista if isinstance(lista, list) else [lista]):
                    if c["id"] >= int(k) or str(c["id"]) not in wf["steps"]:
                        fallar(f"{wf['name']}, paso {k}: conexión '{nom}' a un paso inexistente o posterior ({c['id']})")
            if p["type"] == "tool" and p["tool_id"] != "__FLATTEN__" and p["tool_id"] not in VERSIONES.values():
                fallar(f"{wf['name']}, paso {k}: herramienta sin versión fijada ({p['tool_id']})")
    inf.append("Conexiones: cada paso se conecta solo con pasos anteriores (se cumple en los dos workflows).")
    for wf in (principal, desde_bam):
        inf.append(f"{wf['name']}:")
        for k in sorted(wf["steps"], key=int):
            p = wf["steps"][k]
            sal = ", ".join(o["label"] for o in p["workflow_outputs"]) or "-"
            inf.append(f"  {k} {p['label']}: {p['tool_id'] or p['type']} | salidas marcadas: {sal}")
    return principal, desde_bam, inf


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v2", required=True)
    ap.add_argument("--comparacion", required=True)
    ap.add_argument("--salida", required=True)
    a = ap.parse_args(argv)
    for f in (a.v2, a.comparacion):
        if not Path(f).exists():
            fallar(f"no existe {f}")
    v2 = json.loads(Path(a.v2).read_text(encoding="utf-8"))
    comp = json.loads(Path(a.comparacion).read_text(encoding="utf-8"))
    principal, desde_bam, inf = armar(v2, comp)
    sal = Path(a.salida)
    sal.mkdir(parents=True, exist_ok=True)
    for wf in (principal, desde_bam):
        with open(sal / f"{wf['name']}.ga", "w", encoding="utf-8", newline="\n") as f:   # mismos bytes en Windows y Linux
            f.write(json.dumps(wf, indent=2, ensure_ascii=False) + "\n")
    cab = [f"Armado de los workflows de producción de Seo (scripts/armar_workflow_produccion.py)",
           f"Origen: {Path(a.v2).name} y {Path(a.comparacion).name}", ""]
    with open(sal / "armado_workflow_produccion.txt", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(cab + inf) + "\n")
    print(f"Listo: {principal['name']}.ga y {desde_bam['name']}.ga en {sal}; informe en armado_workflow_produccion.txt")


if __name__ == "__main__":
    main()

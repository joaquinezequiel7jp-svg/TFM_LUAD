#!/usr/bin/env python3
"""
Descarga del GDC los conteos de expresión ("STAR - Counts", acceso abierto) y los
datos clínicos de TCGA-LUAD y CPTAC-3 (adenocarcinoma de pulmón), y arma por
proyecto: tabla de diseño por archivo, matriz de conteos y resumen de STAR.

No requiere clave: usa la API pública del GDC (https://api.gdc.cancer.gov).
Solo usa la biblioteca estándar de Python.

Pasos:
  1. Consulta los archivos: proyecto TCGA-LUAD o CPTAC-3; sitio "Bronchus and lung";
     tipo "Adenomas and Adenocarcinomas"; "Gene Expression Quantification";
     flujo "STAR - Counts".
  2. Consulta los datos clínicos de los casos (sexo, raza, etnia, edad, estadio,
     tabaquismo, paquetes-año, diagnóstico).
  3. Descarga los archivos en lotes (POST /data, .tar.gz), los guarda como
     <salida>/archivos/<proyecto>/<file_id>.tsv y verifica el MD5.
     Si un archivo ya existe con el MD5 correcto, no se vuelve a descargar.
  4. Por proyecto escribe:
       diseno_<proyecto>.tsv         una fila por archivo (muestra), con condición,
                                     pareado, duplicados y datos clínicos
       matriz_conteos_<proyecto>.tsv.gz   genes x archivos, columna "unstranded"
                                     (la que usa el GDC; conteos de STAR GeneCounts)
       genes_gencode_v36.tsv         gene_id, gene_name, gene_type
       resumen_star_<proyecto>.tsv   por archivo: N_unmapped, N_multimapping,
                                     N_noFeature, N_ambiguous y la suma de conteos
                                     en genes por columna (unstranded,
                                     stranded_first, stranded_second), para
                                     verificar la strandedness de cada librería

Condición de cada archivo (según sample_type):
  "Primary Tumor"        -> tumor
  "Solid Tissue Normal"  -> normal
  otros ("Recurrent Tumor", "Metastatic", ...) -> otro (se conservan, marcados)
En CPTAC, algunos alícuotas provienen de varias muestras del mismo tipo; se listan todas.

Uso (desde la carpeta TFM_LUAD):
  python scripts/descargar_gdc.py --salida "C:/Users/joaquin/datos_TFM/gdc"

Recomendación: los archivos crudos ocupan ~4,3 GB; conviene una carpeta fuera de
MEGAsync y del repositorio. Las tablas finales (diseño, resumen) son chicas.

Opciones:
  --proyectos TCGA-LUAD CPTAC-3   (por defecto, ambos)
  --lote N                        archivos por pedido de descarga (por defecto 50)
  --solo-metadatos                consulta y escribe el diseño sin descargar
"""
import argparse
import array
import csv
import gzip
import hashlib
import json
import shutil
import sys
import tarfile
import tempfile
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

API = "https://api.gdc.cancer.gov"
CAMPOS_ARCHIVOS = ",".join([
    "file_id", "file_name", "file_size", "md5sum",
    "associated_entities.entity_submitter_id", "associated_entities.entity_type",
    "cases.case_id", "cases.submitter_id", "cases.project.project_id",
    "cases.samples.submitter_id", "cases.samples.sample_type", "cases.samples.tissue_type",
])
CAMPOS_CASOS = ",".join([
    "case_id", "submitter_id", "project.project_id",
    "demographic.sex_at_birth", "demographic.gender", "demographic.race",
    "demographic.ethnicity", "demographic.vital_status",
    "diagnoses.age_at_diagnosis", "diagnoses.ajcc_pathologic_stage",
    "diagnoses.primary_diagnosis", "diagnoses.tissue_or_organ_of_origin",
    "exposures.tobacco_smoking_status", "exposures.pack_years_smoked",
])
CONDICION = {"Primary Tumor": "tumor", "Solid Tissue Normal": "normal"}
COLUMNAS_CONTEO = ("unstranded", "stranded_first", "stranded_second")


def pedir(ruta, cuerpo, destino=None, intentos=4):
    """POST JSON a la API con reintentos. Devuelve el JSON, o guarda la respuesta en 'destino'."""
    datos = json.dumps(cuerpo).encode()
    for i in range(intentos):
        try:
            req = urllib.request.Request(API + ruta, data=datos,
                                         headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=600) as r:
                if destino is not None:
                    with open(destino, "wb") as fh:
                        shutil.copyfileobj(r, fh)
                    return destino
                return json.load(r)
        except Exception as e:  # noqa: BLE001
            if i == intentos - 1:
                raise
            espera = 10 * (i + 1)
            print(f"  aviso: {e}; reintento en {espera} s", file=sys.stderr)
            time.sleep(espera)


def filtro(proyecto):
    c = [{"op": "in", "content": {"field": "cases.project.project_id", "value": [proyecto]}},
         {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
         {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
         {"op": "in", "content": {"field": "access", "value": ["open"]}},
         {"op": "in", "content": {"field": "cases.primary_site", "value": ["Bronchus and lung"]}},
         {"op": "in", "content": {"field": "cases.disease_type", "value": ["Adenomas and Adenocarcinomas"]}}]
    return {"op": "and", "content": c}


def consultar_archivos(proyecto):
    r = pedir("/files", {"filters": filtro(proyecto), "fields": CAMPOS_ARCHIVOS, "size": 5000})
    hits = r["data"]["hits"]
    filas = []
    for h in hits:
        if len(h["cases"]) != 1:
            sys.exit(f"Archivo {h['file_id']} asociado a {len(h['cases'])} casos: revisar.")
        caso = h["cases"][0]
        tipos = sorted({s["sample_type"] for s in caso["samples"]})
        condiciones = {CONDICION.get(t, "otro") for t in tipos}
        condicion = condiciones.pop() if len(condiciones) == 1 else "mixta"
        alicuota = ";".join(a["entity_submitter_id"] for a in h.get("associated_entities", []))
        filas.append({
            "proyecto": proyecto, "file_id": h["file_id"], "file_name": h["file_name"],
            "md5": h["md5sum"], "tamano": h["file_size"],
            "case_id": caso["case_id"], "paciente": caso["submitter_id"],
            "alicuota": alicuota,
            "muestras": ";".join(sorted(s["submitter_id"] for s in caso["samples"])),
            "sample_type": ";".join(tipos), "condicion": condicion,
        })
    return filas


def marcar_pares_y_duplicados(filas):
    """Agrega: pareado (el paciente tiene tumor y normal) y n_archivos (por paciente y condición)."""
    por_paciente = defaultdict(set)
    n = Counter()
    for f in filas:
        por_paciente[f["paciente"]].add(f["condicion"])
        n[(f["paciente"], f["condicion"])] += 1
    for f in filas:
        conds = por_paciente[f["paciente"]]
        f["pareado"] = "si" if {"tumor", "normal"} <= conds else "no"
        f["n_archivos_paciente_condicion"] = n[(f["paciente"], f["condicion"])]
        f["duplicado"] = "si" if f["n_archivos_paciente_condicion"] > 1 else "no"


def elegir_diagnostico(diags):
    """El diagnóstico de adenocarcinoma de pulmón (TCGA incluye otros tumores previos)."""
    for d in diags:
        pd = (d.get("primary_diagnosis") or "").lower()
        org = (d.get("tissue_or_organ_of_origin") or "").lower()
        if "adenocarcinoma" in pd and ("lung" in org or "bronch" in org):
            return d
    for d in diags:
        if "adenocarcinoma" in (d.get("primary_diagnosis") or "").lower():
            return d
    return diags[0] if diags else {}


def consultar_clinica(case_ids):
    clin = {}
    ids = sorted(case_ids)
    for i in range(0, len(ids), 500):
        f = {"op": "in", "content": {"field": "case_id", "value": ids[i:i + 500]}}
        r = pedir("/cases", {"filters": f, "fields": CAMPOS_CASOS, "size": 1000})
        for c in r["data"]["hits"]:
            dem = c.get("demographic") or {}
            d = elegir_diagnostico(c.get("diagnoses") or [])
            exps = c.get("exposures") or [{}]
            fumador = next((e.get("tobacco_smoking_status") for e in exps
                            if e.get("tobacco_smoking_status")), "")
            paquetes = next((e.get("pack_years_smoked") for e in exps
                             if e.get("pack_years_smoked") is not None), "")
            edad = d.get("age_at_diagnosis")
            clin[c["case_id"]] = {
                "sexo": dem.get("sex_at_birth") or dem.get("gender") or "",
                "raza": dem.get("race", ""), "etnia": dem.get("ethnicity", ""),
                "estado_vital": dem.get("vital_status", ""),
                "edad_diagnostico": round(edad / 365.25, 1) if edad is not None else "",
                "estadio": d.get("ajcc_pathologic_stage", "") or "",
                "diagnostico": d.get("primary_diagnosis", "") or "",
                "tabaquismo": fumador or "", "paquetes_anio": paquetes,
            }
    return clin


def md5(ruta):
    h = hashlib.md5()
    with open(ruta, "rb") as fh:
        for bloque in iter(lambda: fh.read(1 << 20), b""):
            h.update(bloque)
    return h.hexdigest()


def descargar(filas, carpeta, lote):
    carpeta.mkdir(parents=True, exist_ok=True)
    pendientes = []
    for f in filas:
        destino = carpeta / f"{f['file_id']}.tsv"
        if destino.exists() and md5(destino) == f["md5"]:
            continue
        pendientes.append(f)
    print(f"  {len(filas) - len(pendientes)} ya descargados; {len(pendientes)} pendientes")
    por_id = {f["file_id"]: f for f in pendientes}
    for i in range(0, len(pendientes), lote):
        ids = [f["file_id"] for f in pendientes[i:i + lote]]
        print(f"  lote {i // lote + 1}: {len(ids)} archivos")
        with tempfile.NamedTemporaryFile(delete=False, suffix=".bin") as tmp:
            tmp_path = Path(tmp.name)
        pedir("/data", {"ids": ids}, destino=tmp_path)
        try:
            if len(ids) == 1:
                shutil.copy(tmp_path, carpeta / f"{ids[0]}.tsv")
            else:
                with tarfile.open(tmp_path, "r:gz") as tar:
                    for m in tar.getmembers():
                        if not m.isfile():
                            continue
                        fid = Path(m.name).parts[0]
                        if fid in por_id and m.name.endswith(".tsv"):
                            with tar.extractfile(m) as src, open(carpeta / f"{fid}.tsv", "wb") as dst:
                                shutil.copyfileobj(src, dst)
        finally:
            tmp_path.unlink(missing_ok=True)
    errores = [f["file_id"] for f in filas
               if not (carpeta / f"{f['file_id']}.tsv").exists()
               or md5(carpeta / f"{f['file_id']}.tsv") != f["md5"]]
    if errores:
        sys.exit(f"  {len(errores)} archivos faltan o no coinciden con su MD5 (p. ej., {errores[0]}). "
                 "Volvé a correr el script: retoma lo pendiente.")
    print("  todos los archivos verificados (MD5)")


def leer_conteos(ruta):
    """Devuelve (genes, conteos por columna, resumen N_*)."""
    genes, cols, resumen = [], {c: array.array("l") for c in COLUMNAS_CONTEO}, {}
    with open(ruta, encoding="utf-8") as fh:
        lector = csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")
        enc = next(lector)
        idx = {c: enc.index(c) for c in ("gene_id", "gene_name", "gene_type") + COLUMNAS_CONTEO}
        for fila in lector:
            gid = fila[idx["gene_id"]]
            if gid.startswith("N_"):
                resumen[gid] = int(fila[idx["unstranded"]])
                continue
            genes.append((gid, fila[idx["gene_name"]], fila[idx["gene_type"]]))
            for c in COLUMNAS_CONTEO:
                cols[c].append(int(fila[idx[c]]))
    return genes, cols, resumen


def armar_matriz(filas, carpeta_arch, salida, proyecto):
    genes_ref, unstr, resumenes = None, {}, []
    for f in filas:
        genes, cols, res = leer_conteos(carpeta_arch / f"{f['file_id']}.tsv")
        if genes_ref is None:
            genes_ref = genes
        elif [g[0] for g in genes] != [g[0] for g in genes_ref]:
            sys.exit(f"El archivo {f['file_id']} tiene otra lista de genes.")
        unstr[f["file_id"]] = cols["unstranded"]
        resumenes.append({"file_id": f["file_id"], "paciente": f["paciente"], "condicion": f["condicion"],
                          **res, **{f"suma_{c}": sum(cols[c]) for c in COLUMNAS_CONTEO}})
    ids = [f["file_id"] for f in filas]
    with gzip.open(salida / f"matriz_conteos_{proyecto}.tsv.gz", "wt", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id"] + ids)
        for i, g in enumerate(genes_ref):
            w.writerow([g[0]] + [unstr[fid][i] for fid in ids])
    with open(salida / "genes_gencode_v36.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "gene_name", "gene_type"])
        w.writerows(genes_ref)
    with open(salida / f"resumen_star_{proyecto}.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resumenes[0]), delimiter="\t")
        w.writeheader()
        w.writerows(resumenes)
    print(f"  matriz: {len(genes_ref)} genes x {len(ids)} archivos")


def escribir_tabla(filas, ruta):
    with open(ruta, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0]), delimiter="\t")
        w.writeheader()
        w.writerows(filas)


def resumir(filas, proyecto):
    c = Counter(f["condicion"] for f in filas)
    pac_t = {f["paciente"] for f in filas if f["condicion"] == "tumor"}
    pac_n = {f["paciente"] for f in filas if f["condicion"] == "normal"}
    dup = sum(1 for f in filas if f["duplicado"] == "si")
    print(f"  {proyecto}: {len(filas)} archivos ({dict(c)}); pacientes con tumor {len(pac_t)}, "
          f"con normal {len(pac_n)}, pares {len(pac_t & pac_n)}; archivos en duplicado {dup}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--salida", required=True, help="Carpeta de salida (fuera de MEGAsync)")
    ap.add_argument("--proyectos", nargs="+", default=["TCGA-LUAD", "CPTAC-3"])
    ap.add_argument("--lote", type=int, default=50)
    ap.add_argument("--solo-metadatos", action="store_true")
    args = ap.parse_args()
    salida = Path(args.salida)
    salida.mkdir(parents=True, exist_ok=True)

    for proyecto in args.proyectos:
        print(f"\n== {proyecto} ==")
        filas = consultar_archivos(proyecto)
        marcar_pares_y_duplicados(filas)
        clin = consultar_clinica({f["case_id"] for f in filas})
        vacio = {k: "" for k in next(iter(clin.values()))} if clin else {}
        for f in filas:
            f.update(clin.get(f["case_id"], vacio))
        filas.sort(key=lambda f: (f["paciente"], f["condicion"], f["file_id"]))
        escribir_tabla(filas, salida / f"diseno_{proyecto}.tsv")
        resumir(filas, proyecto)
        print(f"  -> {salida / f'diseno_{proyecto}.tsv'}")
        if args.solo_metadatos:
            continue
        carpeta = salida / "archivos" / proyecto
        descargar(filas, carpeta, args.lote)
        armar_matriz(filas, carpeta, salida, proyecto)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Identificación de las corridas de RNA-seq del estudio de Seo et al. (2012)
para el TFM "Detección de biomarcadores de expresión génica en adenocarcinoma
de pulmón".

Entradas:
  1. GSE40419_series_matrix.txt      (GEO: metadatos de las 164 muestras del paper)
  2. filereport_read_run_PRJEB2784.tsv (ENA: corridas del estudio ERP001058,
                                        con la columna experiment_accession)
Salidas (en el directorio indicado):
  - diseno_corridas_Seo.tsv : una fila por muestra (corrida, paciente, condición, ...)
  - excluidas_ENA.tsv       : corridas de ENA que no forman parte del diseño
  - listas_corridas/*.txt   : listas de corridas para fasterq-dump, por tanda

Uso:
  python3 identificar_corridas.py GSE40419_series_matrix.txt \
          filereport_read_run_PRJEB2784.tsv salida/
"""
import collections
import csv
import os
import re
import sys

geo_path, ena_path, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(os.path.join(outdir, "listas_corridas"), exist_ok=True)

# ---------------------------------------------------------------------------
# Paso 1. Metadatos de GEO: una entrada por muestra (GSM)
# ---------------------------------------------------------------------------
campos = collections.defaultdict(list)
with open(geo_path, encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("!Sample_"):
            partes = line.rstrip("\n").split("\t")
            campos[partes[0][1:]].append([p.strip().strip('"') for p in partes[1:]])

n = len(campos["Sample_title"][0])
geo = []
for i in range(n):
    m = {
        "GSM": campos["Sample_geo_accession"][0][i],
        "titulo": campos["Sample_title"][0][i],
        "fuente": campos["Sample_source_name_ch1"][0][i],
    }
    for fila in campos["Sample_characteristics_ch1"]:
        if ":" in fila[i]:
            k, v = fila[i].split(":", 1)
            m[k.strip()] = v.strip()
    relaciones = " ".join(f[i] for f in campos["Sample_relation"])
    erx = re.search(r"(ERX\d+)", relaciones)
    m["ERX"] = erx.group(1) if erx else ""
    # Condición según el campo "source name"; paciente = título sin "_nor"
    m["condicion"] = "tumor" if m["fuente"].startswith("Lung cancer") else "normal"
    m["paciente"] = m["titulo"].replace("_nor", "")
    m["serie"] = m["paciente"].split("_")[1][0]          # C o S
    geo.append(m)

# ---------------------------------------------------------------------------
# Paso 2. Corridas de ENA, indexadas por experimento (ERX)
# ---------------------------------------------------------------------------
with open(ena_path, encoding="utf-8") as fh:
    ena = list(csv.DictReader(fh, delimiter="\t"))
por_erx = collections.defaultdict(list)
for c in ena:
    por_erx[c["experiment_accession"]].append(c)

assert all(len(v) == 1 for v in por_erx.values()), "Hay experimentos con más de una corrida"

# ---------------------------------------------------------------------------
# Paso 3. Cruce GEO -> ENA por ERX
# ---------------------------------------------------------------------------
sin_corrida = [m["titulo"] for m in geo if m["ERX"] not in por_erx]
assert not sin_corrida, f"Muestras de GEO sin corrida en ENA: {sin_corrida}"
for m in geo:
    c = por_erx[m["ERX"]][0]
    m["run"] = c["run_accession"]
    m["archivo_original"] = c["submitted_ftp"].split(";")[0].split("/")[-1]
    m["fastq_en_ENA"] = "si" if c["fastq_ftp"] else "no"

# ---------------------------------------------------------------------------
# Paso 4. Verificación independiente con los nombres de archivo originales
#         LC_<id>_cRNA = tumor (cancer); LC_<id>_nRNA = normal
# ---------------------------------------------------------------------------
verificadas, sin_patron, discrepancias = 0, [], []
for m in geo:
    p = re.match(r"(LC_[CS]\d+)(?:-\d)?_([cn])RNA", m["archivo_original"])
    if not p:
        sin_patron.append((m["titulo"], m["archivo_original"]))
        continue
    cond = "tumor" if p.group(2) == "c" else "normal"
    if p.group(1) == m["paciente"] and cond == m["condicion"]:
        verificadas += 1
    else:
        discrepancias.append((m["titulo"], m["archivo_original"]))
assert not discrepancias, f"Discrepancias GEO/ENA: {discrepancias}"

# ---------------------------------------------------------------------------
# Paso 5. Corridas de ENA que no están en GEO (excluidas del diseño)
# ---------------------------------------------------------------------------
erx_geo = {m["ERX"] for m in geo}
excluidas = [c for c in ena if c["experiment_accession"] not in erx_geo]

# ---------------------------------------------------------------------------
# Paso 6. Pareo tumor-normal y datos clínicos del paciente en ambas muestras
# ---------------------------------------------------------------------------
T = {m["paciente"] for m in geo if m["condicion"] == "tumor"}
N = {m["paciente"] for m in geo if m["condicion"] == "normal"}
pares = T & N
clin = {m["paciente"]: m for m in geo if m["condicion"] == "tumor"}
for m in geo:
    m["pareado"] = "si" if m["paciente"] in pares else "no"
    for k in ("age_at_diagnosis", "gender", "smoking_status", "Stage"):
        m[k] = clin[m["paciente"]].get(k, "")

# ---------------------------------------------------------------------------
# Paso 7. Tandas de procesamiento
#   piloto: un par de cada serie (C y S), con FASTQ disponible y sin librerías
#           repetidas; el más chico de cada serie según número de corrida.
#   tandas: 10 pares cada una, en orden de serie y número de paciente.
#   opcional_sin_par: tumores sin normal.
# ---------------------------------------------------------------------------
def orden(p):
    return (p.split("_")[1][0], int(p.split("_")[1][1:]))

por_pac = collections.defaultdict(list)
for m in geo:
    if m["pareado"] == "si":
        por_pac[m["paciente"]].append(m)

def apto_piloto(p):
    return all(x["fastq_en_ENA"] == "si" and "-1_" not in x["archivo_original"]
               for x in por_pac[p])

PILOTO = ["LC_C12", "LC_S40"]          # elegidos por tamaño (ver documentación)
assert all(apto_piloto(p) for p in PILOTO)
resto = sorted((p for p in por_pac if p not in PILOTO), key=orden)
tanda = {p: "piloto" for p in PILOTO}
for i, p in enumerate(resto):
    tanda[p] = f"tanda_{i // 10 + 1:02d}"
for m in geo:
    m["tanda"] = tanda.get(m["paciente"], "opcional_sin_par") if m["pareado"] == "si" \
        else "opcional_sin_par"

# ---------------------------------------------------------------------------
# Salidas
# ---------------------------------------------------------------------------
cols = ["run", "ERX", "GSM", "titulo", "paciente", "condicion", "serie", "pareado",
        "tanda", "age_at_diagnosis", "gender", "smoking_status", "Stage",
        "fastq_en_ENA", "archivo_original"]
geo.sort(key=lambda m: (m["pareado"] != "si", orden(m["paciente"]), m["condicion"] != "tumor"))
with open(os.path.join(outdir, "diseno_corridas_Seo.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(geo)
with open(os.path.join(outdir, "excluidas_ENA.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["run", "ERX", "archivo_original"])
    for c in excluidas:
        w.writerow([c["run_accession"], c["experiment_accession"],
                    c["submitted_ftp"].split(";")[0].split("/")[-1]])
por_tanda = collections.defaultdict(list)
for m in geo:
    por_tanda[m["tanda"]].append(m["run"])
for t, runs in por_tanda.items():
    with open(os.path.join(outdir, "listas_corridas", f"{t}.txt"), "w") as fh:
        fh.write("\n".join(runs) + "\n")

# Resumen
print(f"Muestras GEO: {len(geo)} ({len(T)} tumores, {len(N)} normales)")
print(f"Corridas ENA: {len(ena)}; cruzadas: {len(geo)}; excluidas: {len(excluidas)}")
print(f"Verificadas por nombre de archivo: {verificadas}; sin patrón: {len(sin_patron)}; "
      f"discrepancias: {len(discrepancias)}")
print(f"Pares completos: {len(pares)}; tumores sin normal: {sorted(T - N, key=orden)}")
print("Sin FASTQ en ENA:", [(m['titulo'], m['run']) for m in geo if m['fastq_en_ENA'] == 'no'])
print("Excluidas:", [(c['run_accession'], c['submitted_ftp'].split(';')[0].split('/')[-1]) for c in excluidas])
print("Tandas:", {t: len(r) for t, r in sorted(por_tanda.items())})

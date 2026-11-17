#!/usr/bin/env python3
"""
Sorteo de pares tumor-normal para la etapa 1 ampliada (control de calidad previo
al recorte) del TFM sobre el dataset de Seo et al. (2012).

Selecciona al azar, con semilla fija, una cantidad de pacientes con par completo
de cada serie (C y S), excluyendo:
  - los pacientes del piloto (ya procesados), y
  - los pacientes con alguna corrida sin FASTQ disponible en ENA
    (la descarga podría fallar; la exclusión no depende de la calidad).

Entrada:
  diseno_corridas_Seo.tsv  (salida de identificar_corridas.py)

Salidas:
  <prefijo>.txt  lista de corridas (una por línea), tumor y normal de cada paciente,
                 lista para subir a Galaxy como entrada de fasterq-dump
  <prefijo>.tsv  detalle de la selección (paciente, serie, condición, corrida)

Uso (reproduce la selección del 2026-10-21):
  python3 sortear_pares.py diseno_corridas_Seo.tsv --semilla 20261021 \
      --n-por-serie 3 --excluir LC_C12 LC_S40 --prefijo etapa1_ampliada
"""
import argparse
import csv
import random


def orden(paciente):
    """LC_C12 -> ('C', 12): ordena por serie y número de paciente."""
    sufijo = paciente.split("_")[1]
    return (sufijo[0], int(sufijo[1:]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("diseno", help="diseno_corridas_Seo.tsv")
    ap.add_argument("--semilla", type=int, required=True)
    ap.add_argument("--n-por-serie", type=int, default=3)
    ap.add_argument("--excluir", nargs="*", default=[], help="pacientes a excluir (p. ej., el piloto)")
    ap.add_argument("--prefijo", default="etapa1_ampliada")
    args = ap.parse_args()

    with open(args.diseno, encoding="utf-8") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))

    # Pacientes con par completo
    pares = sorted({f["paciente"] for f in filas if f["pareado"] == "si"}, key=orden)

    # Pacientes con alguna corrida sin FASTQ en ENA
    sin_fastq = {f["paciente"] for f in filas if f["fastq_en_ENA"] != "si"}
    excluidos = set(args.excluir) | sin_fastq

    candidatos = {s: [p for p in pares if orden(p)[0] == s and p not in excluidos] for s in ("C", "S")}
    print(f"Excluidos: piloto/otros = {sorted(args.excluir, key=orden)}; "
          f"sin FASTQ en ENA = {sorted(sin_fastq, key=orden)}")
    print(f"Candidatos: serie C = {len(candidatos['C'])}, serie S = {len(candidatos['S'])}")

    # Un único generador con semilla fija; primero la serie C, después la S
    rng = random.Random(args.semilla)
    elegidos = []
    for s in ("C", "S"):
        elegidos += sorted(rng.sample(candidatos[s], args.n_por_serie), key=orden)
    print(f"Elegidos: {elegidos}")

    # Tumor y normal de cada paciente elegido
    detalle = []
    for p in elegidos:
        for f in sorted((f for f in filas if f["paciente"] == p), key=lambda f: f["condicion"] != "tumor"):
            detalle.append(f)

    with open(f"{args.prefijo}.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(f["run"] for f in detalle) + "\n")
    with open(f"{args.prefijo}.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["paciente", "serie", "condicion", "run", "ERX", "GSM"])
        for f in detalle:
            w.writerow([f["paciente"], f["serie"], f["condicion"], f["run"], f["ERX"], f["GSM"]])
    print(f"Escritos {args.prefijo}.txt ({len(detalle)} corridas) y {args.prefijo}.tsv")


if __name__ == "__main__":
    main()

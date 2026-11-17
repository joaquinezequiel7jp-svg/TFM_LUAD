#!/usr/bin/env python3
"""
Extrae métricas numéricas de los informes de FastQC (fastqc_data.txt, salida
"RawData" de Galaxy) y elige los pares para la comparación de recortes.

Métricas por archivo:
  - total_lecturas, largo, gc               (Basic Statistics)
  - q_cola: calidad media de las posiciones DESDE–HASTA (por defecto 81–101),
    promedio ponderado por la superposición de cada intervalo de FastQC
  - pct_q_media_lt20: % de lecturas con calidad media < 20 (Per sequence quality scores)
  - pct_adaptador_max: máximo % acumulado de adaptadores en cualquier posición
  - pct_duplicacion: 100 - "Total Deduplicated Percentage"
  - pct_sobrerrepresentadas: suma de los % de las secuencias sobrerrepresentadas

Elección de pares (entre los tumores, lectura R2):
  - típico: tumor con q_cola más cercano a la mediana
  - peor:   tumor con menor q_cola
  Se devuelven pares completos (tumor + normal del mismo paciente).

Uso:
  python extraer_metricas_fastqc.py CARPETA_O_ZIP [CARPETA_O_ZIP ...] \
      --diseno datos/diseno/diseno_corridas_Seo.tsv \
      --salida resultados/etapa1/metricas_fastqc.tsv

Cada argumento puede ser una carpeta (se busca en subcarpetas) o un .zip
descargado de Galaxy. Se leen todos los archivos de texto que empiecen con
"##FastQC". La corrida (ERR...) y la lectura (R1/R2) se toman del nombre del
archivo; si no aparecen, de la línea "Filename" del informe.
"""
import argparse
import csv
import io
import re
import statistics
import sys
import zipfile
from pathlib import Path

RE_RUN = re.compile(r"(ERR\d+)")
RE_R1 = re.compile(r"(forward|_1(?:\D|$)|R1)", re.I)
RE_R2 = re.compile(r"(reverse|_2(?:\D|$)|R2)", re.I)


def leer_fuentes(rutas):
    """Devuelve (nombre, texto) de cada informe de FastQC encontrado."""
    for ruta in map(Path, rutas):
        if ruta.is_file() and ruta.suffix.lower() == ".zip":
            with zipfile.ZipFile(ruta) as z:
                for n in z.namelist():
                    if n.endswith("/"):
                        continue
                    texto = z.read(n).decode("utf-8", errors="replace")
                    if texto.startswith("##FastQC"):
                        yield n, texto
        elif ruta.is_dir():
            for f in sorted(ruta.rglob("*")):
                if f.is_file() and f.suffix.lower() != ".zip":
                    texto = f.read_text(encoding="utf-8", errors="replace")
                    if texto.startswith("##FastQC"):
                        yield str(f), texto
        elif ruta.is_file():
            texto = ruta.read_text(encoding="utf-8", errors="replace")
            if texto.startswith("##FastQC"):
                yield str(ruta), texto
        else:
            sys.exit(f"No existe: {ruta}")


def modulos(texto):
    """Separa el informe en módulos: {nombre: [filas (listas de campos)]}."""
    mods, actual = {}, None
    for linea in texto.splitlines():
        if linea.startswith(">>END_MODULE"):
            actual = None
        elif linea.startswith(">>"):
            actual = linea[2:].split("\t")[0]
            mods[actual] = []
        elif actual is not None and linea.strip():
            mods[actual].append(linea.split("\t"))
    return mods


def intervalo(base):
    """'7' -> (7, 7); '80-81' -> (80, 81)."""
    if "-" in base:
        a, b = base.split("-")
        return int(a), int(b)
    return int(base), int(base)


def metricas(texto, desde, hasta):
    m = modulos(texto)
    res = {}
    basic = {f[0]: f[1] for f in m.get("Basic Statistics", []) if len(f) > 1}
    res["filename_fastqc"] = basic.get("Filename", "")
    res["total_lecturas"] = int(basic.get("Total Sequences", "0"))
    res["largo"] = basic.get("Sequence length", "")
    res["gc"] = basic.get("%GC", "")

    # Calidad media de la cola, ponderada por superposición con [desde, hasta]
    suma = peso = 0.0
    for f in m.get("Per base sequence quality", []):
        if f[0].startswith("#"):
            continue
        a, b = intervalo(f[0])
        sup = min(b, hasta) - max(a, desde) + 1
        if sup > 0:
            suma += float(f[1]) * sup
            peso += sup
    res["q_cola"] = round(suma / peso, 2) if peso else ""

    # % de lecturas con calidad media < 20
    total = bajas = 0.0
    for f in m.get("Per sequence quality scores", []):
        if f[0].startswith("#"):
            continue
        q, c = float(f[0]), float(f[1])
        total += c
        if q < 20:
            bajas += c
    res["pct_q_media_lt20"] = round(100 * bajas / total, 3) if total else ""

    # Máximo % acumulado de adaptadores
    maximo = 0.0
    for f in m.get("Adapter Content", []):
        if f[0].startswith("#"):
            continue
        maximo = max([maximo] + [float(x) for x in f[1:] if x])
    res["pct_adaptador_max"] = round(maximo, 3)

    # Duplicación
    dup = ""
    for f in m.get("Sequence Duplication Levels", []):
        if f[0].startswith("#Total Deduplicated Percentage"):
            dup = round(100 - float(f[1]), 2)
    res["pct_duplicacion"] = dup

    # Sobrerrepresentadas
    res["pct_sobrerrepresentadas"] = round(
        sum(float(f[2]) for f in m.get("Overrepresented sequences", [])
            if not f[0].startswith("#") and len(f) > 2), 3)
    return res


def identificar(nombre, filename_fastqc):
    for fuente in (Path(nombre).name, nombre, filename_fastqc):
        run = RE_RUN.search(fuente)
        if run:
            resto = fuente[run.end():]
            if RE_R2.search(resto):
                return run.group(1), "R2"
            if RE_R1.search(resto):
                return run.group(1), "R1"
    return None, None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("entradas", nargs="+", help="Carpetas o .zip con los fastqc_data.txt")
    ap.add_argument("--diseno", required=True, help="diseno_corridas_Seo.tsv")
    ap.add_argument("--salida", required=True, help="TSV de salida con las métricas")
    ap.add_argument("--desde", type=int, default=81, help="Primera posición de la cola (81)")
    ap.add_argument("--hasta", type=int, default=101, help="Última posición de la cola (101)")
    args = ap.parse_args()

    with open(args.diseno, encoding="utf-8") as fh:
        diseno = {r["run"]: r for r in csv.DictReader(fh, delimiter="\t")}

    filas, vistos = [], set()
    for nombre, texto in leer_fuentes(args.entradas):
        met = metricas(texto, args.desde, args.hasta)
        run, lectura = identificar(nombre, met["filename_fastqc"])
        if run is None:
            print(f"AVISO: no pude identificar corrida/lectura en {nombre}; se omite.",
                  file=sys.stderr)
            continue
        if (run, lectura) in vistos:
            print(f"AVISO: {run} {lectura} repetido ({nombre}); se omite.", file=sys.stderr)
            continue
        vistos.add((run, lectura))
        d = diseno.get(run, {})
        if not d:
            print(f"AVISO: {run} no está en la tabla de diseño.", file=sys.stderr)
        filas.append({"run": run, "lectura": lectura,
                      "paciente": d.get("paciente", ""), "condicion": d.get("condicion", ""),
                      "serie": d.get("serie", ""), **met, "archivo": nombre})

    if not filas:
        sys.exit("No se encontraron informes de FastQC.")
    filas.sort(key=lambda r: (r["paciente"], r["condicion"], r["lectura"]))
    Path(args.salida).parent.mkdir(parents=True, exist_ok=True)
    with open(args.salida, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0]), delimiter="\t")
        w.writeheader()
        w.writerows(filas)
    print(f"{len(filas)} informes -> {args.salida}")

    # Elección de pares: tumores, R2, con su normal presente
    pacientes_con_normal = {r["paciente"] for r in filas if r["condicion"] == "normal"}
    tumores = [r for r in filas if r["condicion"] == "tumor" and r["lectura"] == "R2"
               and r["q_cola"] != "" and r["paciente"] in pacientes_con_normal]
    if len(tumores) < 2:
        sys.exit("Menos de 2 tumores R2 con su normal: no se puede elegir.")
    mediana = statistics.median(r["q_cola"] for r in tumores)
    peor = min(tumores, key=lambda r: r["q_cola"])
    candidatos = [r for r in tumores if r["paciente"] != peor["paciente"]]
    tipico = min(candidatos, key=lambda r: (abs(r["q_cola"] - mediana), r["paciente"]))

    print(f"\nTumores R2 (Q_cola posiciones {args.desde}-{args.hasta}), mediana = {mediana:.2f}")
    print(f"{'paciente':<10}{'run':<12}{'Q_cola':>8}{'%Q<20':>8}")
    for r in sorted(tumores, key=lambda r: r["q_cola"]):
        print(f"{r['paciente']:<10}{r['run']:<12}{r['q_cola']:>8}{r['pct_q_media_lt20']:>8}")

    def runs_par(paciente):
        return sorted({r["run"] for r in filas if r["paciente"] == paciente})

    print(f"\nPar típico: {tipico['paciente']} (Q_cola tumor R2 = {tipico['q_cola']}) "
          f"-> {', '.join(runs_par(tipico['paciente']))}")
    print(f"Par peor:   {peor['paciente']} (Q_cola tumor R2 = {peor['q_cola']}) "
          f"-> {', '.join(runs_par(peor['paciente']))}")


if __name__ == "__main__":
    main()

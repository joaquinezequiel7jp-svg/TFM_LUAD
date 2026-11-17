#!/usr/bin/env python3
"""
Resumen estadístico de la calidad de las lecturas crudas (salida de
extraer_metricas_fastqc.py) y candidatos para la comparación de recortes.

Qué hace:
  1. Resumen por serie, condición y lectura: n, mediana, mínimo y máximo de
     q_cola y de pct_q_media_lt20.
  2. Ranking de los tumores (lectura R2) por q_cola, con la mediana global y
     aviso de empates en la elección del "típico" global.
  3. Candidatos por serie: el peor (menor q_cola) y el típico (más cercano a la
     mediana de su serie), con aviso de empates.
  4. Tumor vs. normal (pares, lectura R2): diferencia por paciente y prueba de
     rangos con signo de Wilcoxon exacta (bilateral), para q_cola y pct_q_media_lt20.
  5. Serie C vs. S (tumores, R2): prueba de Mann-Whitney exacta (bilateral) para q_cola.

Las pruebas son exactas (enumeran todas las permutaciones), adecuadas para
muestras chicas; con 8 pares el p mínimo posible de Wilcoxon es 2/256 = 0,0078.
Son exploratorias.

Uso:
  python scripts/resumir_calidad_fastqc.py resultados/etapa1/metricas_fastqc.tsv \
      --salida resultados/etapa1/resumen_calidad.tsv
"""
import argparse
import csv
import itertools
import statistics
from pathlib import Path

METRICAS = ("q_cola", "pct_q_media_lt20")


def rangos(valores):
    """Rangos promedio (1 = menor), con empates."""
    orden = sorted(range(len(valores)), key=lambda i: valores[i])
    r = [0.0] * len(valores)
    i = 0
    while i < len(orden):
        j = i
        while j + 1 < len(orden) and valores[orden[j + 1]] == valores[orden[i]]:
            j += 1
        for k in range(i, j + 1):
            r[orden[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def wilcoxon_exacta(dif):
    """Wilcoxon de rangos con signo, exacta y bilateral. Descarta diferencias 0."""
    d = [x for x in dif if x != 0]
    n = len(d)
    if n == 0:
        return None, 0
    r = rangos([abs(x) for x in d])
    w_obs = sum(ri for ri, x in zip(r, d) if x > 0)
    media = sum(r) / 2
    extremo = abs(w_obs - media)
    total = cuenta = 0
    for signos in itertools.product((0, 1), repeat=n):
        w = sum(ri for ri, s in zip(r, signos) if s)
        total += 1
        if abs(w - media) >= extremo - 1e-12:
            cuenta += 1
    return cuenta / total, n


def mann_whitney_exacta(a, b):
    """Mann-Whitney exacta y bilateral (permutación del estadístico de rangos)."""
    todos = a + b
    r = rangos(todos)
    n1 = len(a)
    obs = sum(r[:n1])
    media = n1 * (len(todos) + 1) / 2
    extremo = abs(obs - media)
    total = cuenta = 0
    for idx in itertools.combinations(range(len(todos)), n1):
        s = sum(r[i] for i in idx)
        total += 1
        if abs(s - media) >= extremo - 1e-12:
            cuenta += 1
    return cuenta / total


def mas_cercano(filas, objetivo):
    """Devuelve (elegido, empatados) por cercanía a 'objetivo' en q_cola."""
    dist = {r["paciente"]: round(abs(r["q_cola"] - objetivo), 6) for r in filas}
    minimo = min(dist.values())
    empatados = sorted(p for p, v in dist.items() if v == minimo)
    elegido = next(r for r in sorted(filas, key=lambda r: r["paciente"])
                   if r["paciente"] == empatados[0])
    return elegido, empatados


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("metricas", help="metricas_fastqc.tsv (salida de extraer_metricas_fastqc.py)")
    ap.add_argument("--salida", required=True, help="TSV con el resumen por serie/condición/lectura")
    args = ap.parse_args()

    with open(args.metricas, encoding="utf-8") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))
    for r in filas:
        for m in METRICAS:
            r[m] = float(r[m])

    # 1. Resumen por grupo
    grupos = {}
    for r in filas:
        grupos.setdefault((r["serie"], r["condicion"], r["lectura"]), []).append(r)
    resumen = []
    for clave in sorted(grupos):
        g = grupos[clave]
        fila = {"serie": clave[0], "condicion": clave[1], "lectura": clave[2], "n": len(g)}
        for m in METRICAS:
            v = [r[m] for r in g]
            fila[f"{m}_mediana"] = round(statistics.median(v), 2)
            fila[f"{m}_min"] = round(min(v), 2)
            fila[f"{m}_max"] = round(max(v), 2)
        resumen.append(fila)
    Path(args.salida).parent.mkdir(parents=True, exist_ok=True)
    with open(args.salida, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resumen[0]), delimiter="\t")
        w.writeheader()
        w.writerows(resumen)
    print("1. Resumen por serie, condición y lectura (mediana [mín–máx])")
    for f in resumen:
        print(f"   {f['serie']} {f['condicion']:<7}{f['lectura']}  n={f['n']}  "
              f"Q_cola {f['q_cola_mediana']} [{f['q_cola_min']}–{f['q_cola_max']}]  "
              f"%Q<20 {f['pct_q_media_lt20_mediana']} "
              f"[{f['pct_q_media_lt20_min']}–{f['pct_q_media_lt20_max']}]")
    print(f"   -> {args.salida}")

    # 2. Ranking global de tumores R2
    normales = {r["paciente"] for r in filas if r["condicion"] == "normal"}
    tum = [r for r in filas if r["condicion"] == "tumor" and r["lectura"] == "R2"
           and r["paciente"] in normales]
    med = statistics.median(r["q_cola"] for r in tum)
    print(f"\n2. Tumores R2 ordenados por Q_cola (mediana global = {med:.3f})")
    for r in sorted(tum, key=lambda r: r["q_cola"]):
        print(f"   {r['paciente']:<8}{r['serie']}  {r['q_cola']:6.2f}   %Q<20 {r['pct_q_media_lt20']:6.2f}")
    peor = min(tum, key=lambda r: r["q_cola"])
    elegido, emp = mas_cercano([r for r in tum if r is not peor], med)
    print(f"   Peor global: {peor['paciente']}.  Típico global: {elegido['paciente']}"
          + (f"  ** EMPATE entre {', '.join(emp)} **" if len(emp) > 1 else ""))

    # 3. Candidatos por serie
    print("\n3. Candidatos por serie (tumores R2)")
    for serie in sorted({r["serie"] for r in tum}):
        ts = [r for r in tum if r["serie"] == serie]
        m = statistics.median(r["q_cola"] for r in ts)
        p = min(ts, key=lambda r: r["q_cola"])
        e, emp = mas_cercano(ts, m)
        print(f"   Serie {serie} (n={len(ts)}, mediana {m:.3f}): peor {p['paciente']} ({p['q_cola']}); "
              f"típico {e['paciente']} ({e['q_cola']})"
              + (f"  ** EMPATE entre {', '.join(emp)} **" if len(emp) > 1 else ""))

    # 4. Tumor vs normal pareado (R2)
    print("\n4. Tumor − normal por paciente (lectura R2), Wilcoxon exacta bilateral")
    por_pac = {}
    for r in filas:
        if r["lectura"] == "R2":
            por_pac.setdefault(r["paciente"], {})[r["condicion"]] = r
    pares = {p: v for p, v in por_pac.items() if "tumor" in v and "normal" in v}
    for m in METRICAS:
        dif = [pares[p]["tumor"][m] - pares[p]["normal"][m] for p in sorted(pares)]
        pval, n = wilcoxon_exacta(dif)
        texto = ", ".join(f"{p} {d:+.2f}" for p, d in zip(sorted(pares), dif))
        print(f"   {m}: mediana de la diferencia {statistics.median(dif):+.2f}; p = {pval:.4f} (n = {n})")
        print(f"      {texto}")

    # 5. Serie C vs S (tumores R2)
    c = [r["q_cola"] for r in tum if r["serie"] == "C"]
    s = [r["q_cola"] for r in tum if r["serie"] == "S"]
    if c and s:
        print(f"\n5. Q_cola de tumores R2, serie C vs. S: medianas {statistics.median(c):.2f} vs "
              f"{statistics.median(s):.2f}; Mann-Whitney exacta p = {mann_whitney_exacta(c, s):.4f} "
              f"(n = {len(c)} y {len(s)})")


if __name__ == "__main__":
    main()

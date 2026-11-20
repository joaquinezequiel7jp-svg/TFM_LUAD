#!/usr/bin/env python3
"""
Prueba de scripts/comparar_recortes.py con salidas de STAR y featureCounts
inventadas (3 pares = 6 muestras, 60 genes, 1 000 000 de pares crudos cada una).
Los resultados esperados se calculan aquí por otro camino, no con el script.

  Escenario A  sin problemas: T1 = T0 x 1,02 y T4 = T0 x 0,97         -> queda T0
               además: G0005 duplicado en T1 (debe ser el gen que más cambia);
               ERR2 con pares crudos de FastQC distintos de la entrada de T0
               (el control debe avisarlo); ERR6 en T0 con 95 % en la hebra 2
               (clase "con hebra (> 0,9)"); featureCounts solo en T0 ERR1, con
               20 000 pares Singleton (2 % de los crudos)
  Escenario B  T0 de ERR3 con 15 % menos conteos (asignadas 6,6 puntos menos que T1) -> T1
  Escenario C  como A, sin T0 de ERR1 (plan B)                         -> T0, ERR1 fuera de la regla
  Escenario D  como B, y T1 de ERR3 con 10 % de "too short" (T4: 1 %)  -> T4
  Escenario E  errores de entrada: falta --salida; carpeta de datos inexistente

Uso (desde la carpeta TFM_LUAD):  python scripts/pruebas/probar_comparar_recortes.py
"""
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path("scripts/comparar_recortes.py")
if not SCRIPT.exists():
    sys.exit("Ejecutar desde la carpeta TFM_LUAD")

CRUDOS = 1_000_000
PARES = {"P1": ("ERR1", "ERR2"), "P2": ("ERR3", "ERR4"), "P3": ("ERR5", "ERR6")}   # (tumor, normal)
MUESTRAS = [m for t in PARES.values() for m in t]
GENES = [f"G{i:04d}" for i in range(1, 61)]
FACTOR = {"T0": 1.0, "T1": 1.02, "T4": 0.97}
ENTRADA = {"T0": 1.0, "T1": 0.98, "T4": 0.90}


def base(muestra):
    """Conteos de T0: decrecen con el gen (algunos < 10); el tumor sube los 10 primeros."""
    tumor = any(muestra == t for t, _ in PARES.values())
    c = {g: int(16000 * 0.9 ** i) + 3 for i, g in enumerate(GENES)}
    if tumor:
        for g in GENES[:10]:
            c[g] *= 2
    return c


def conteos(rama, muestra, esc):
    c = {g: round(v * FACTOR[rama]) for g, v in base(muestra).items()}
    if rama == "T1":
        c["G0005"] *= 2
    if esc in ("B", "D") and rama == "T0" and muestra == "ERR3":
        c = {g: round(v * 0.85) for g, v in c.items()}
    return c


def escribir_star(carpeta, rama, muestra, esc):
    carpeta.mkdir(parents=True)
    c = conteos(rama, muestra, esc)
    entrada = int(CRUDOS * ENTRADA[rama])
    cortas = int(0.02 * entrada)
    if esc == "D" and muestra == "ERR3":
        cortas = {"T0": int(0.02 * CRUDOS), "T1": int(0.10 * CRUDOS), "T4": int(0.01 * CRUDOS)}[rama]
    unicas = int(0.85 * entrada)
    (carpeta / "star_log.txt").write_text(
        f"                          Number of input reads |\t{entrada}\n"
        f"                   Uniquely mapped reads number |\t{unicas}\n"
        f"        Number of reads mapped to multiple loci |\t{int(0.07 * entrada)}\n"
        f"        Number of reads mapped to too many loci |\t{int(0.001 * entrada)}\n"
        f"   Number of reads unmapped: too many mismatches |\t0\n"
        f"             Number of reads unmapped: too short |\t{cortas}\n"
        f"                 Number of reads unmapped: other |\t{int(0.01 * entrada)}\n", encoding="utf-8")
    h2 = 0.95 if (rama == "T0" and muestra == "ERR6") else 0.5
    lineas = ["N_unmapped\t1000\t1000\t1000", "N_multimapping\t2000\t2000\t2000",
              "N_noFeature\t50000\t60000\t60000", "N_ambiguous\t30000\t1000\t1000"]
    lineas += [f"{g}\t{v}\t{round(v * (1 - h2))}\t{round(v * h2)}" for g, v in c.items()]
    (carpeta / "star_genecounts.tab").write_text("\n".join(lineas) + "\n", encoding="utf-8")
    if esc in ("A",) and rama == "T0" and muestra == "ERR1":
        (carpeta / "fc_conteos.tsv").write_text("Geneid\tERR1\n" + "".join(f"{g}\t{v}\n" for g, v in c.items()), encoding="utf-8")
        (carpeta / "fc_resumen.tsv").write_text(f"Status\tERR1\nAssigned\t{int(sum(c.values()) * 0.98)}\nUnassigned_Singleton\t20000\nUnassigned_NoFeatures\t100\n",
                                                encoding="utf-8")
    return c


def preparar(tmp, esc):
    datos = Path(tmp) / f"datos_{esc}"
    for m in MUESTRAS:
        for r in ("T0", "T1", "T4"):
            if esc == "C" and r == "T0" and m == "ERR1":
                continue
            escribir_star(datos / f"{r}_{m}", r, m, esc)
    return datos


ok = falla = 0


def comprobar(desc, cond, detalle=""):
    global ok, falla
    print(("  OK    " if cond else "  FALLA ") + desc + ("" if cond or not detalle else f"\n          {detalle}"))
    if cond:
        ok += 1
    else:
        falla += 1


def correr(datos, sal, dis, fq):
    return subprocess.run([sys.executable, str(SCRIPT), "--datos", str(datos), "--diseno", str(dis), "--fastqc", str(fq),
                           "--salida", str(sal)], capture_output=True, text=True)


def leer(ruta):
    return list(csv.DictReader(open(ruta, encoding="utf-8"), delimiter="\t"))


with tempfile.TemporaryDirectory() as tmp:
    dis = Path(tmp) / "diseno.tsv"
    dis.write_text("run\tpaciente\tcondicion\n" + "".join(f"{t}\t{p}\ttumor\n{n}\t{p}\tnormal\n" for p, (t, n) in PARES.items()),
                   encoding="utf-8")
    fq = Path(tmp) / "fastqc.tsv"
    fq.write_text("run\tlectura\ttotal_lecturas\tpct_adaptador_max\n" +
                  "".join(f"{m}\tR1\t{999999 if m == 'ERR2' else CRUDOS}\t0.5\n{m}\tR2\t{CRUDOS}\t1.5\n" for m in MUESTRAS),
                  encoding="utf-8")

    print("Escenario A: sin problemas")
    sal = Path(tmp) / "sal_A"
    r = correr(preparar(tmp, "A"), sal, dis, fq)
    comprobar("termina sin error y elige T0", r.returncode == 0 and "elegida por la regla: T0" in r.stdout, r.stderr[-600:] + r.stdout)
    if r.returncode == 0:
        f = {(x["rama"], x["muestra"]): x for x in leer(sal / "metricas_por_combinacion.tsv")}
        esperado = 100 * sum(base("ERR1").values()) / CRUDOS
        comprobar(f"% asignadas de T0 ERR1 = suma de los conteos / crudos ({esperado:.3f})",
                  abs(float(f[("T0", "ERR1")]["pct_asignadas"]) - esperado) < 0.001, f[("T0", "ERR1")]["pct_asignadas"])
        comprobar("pérdida en el recorte: T0 0 %, T1 2 %, T4 10 % (ERR1)",
                  [float(f[(rr, "ERR1")]["pct_perdido_recorte"]) for rr in ("T0", "T1", "T4")] == [0.0, 2.0, 10.0])
        comprobar("hebra: T0 ERR1 = 0,5 (sin hebra); T0 ERR6 = 0,95 (con hebra > 0,9)",
                  f[("T0", "ERR1")]["clase_hebra"] == "sin hebra" and f[("T0", "ERR6")]["clase_hebra"] == "con hebra (> 0,9)"
                  and abs(float(f[("T0", "ERR6")]["frac_hebra2"]) - 0.95) < 0.002, f[("T0", "ERR6")])
        comprobar("control de crudos: ERR2 no coincide; ERR1 sí",
                  f[("T0", "ERR2")]["control_crudos_T0"] == "False" and f[("T0", "ERR1")]["control_crudos_T0"] == "True")
        comprobar("correlación T4 contra T0 >= 0,99 (conteos proporcionales)", float(f[("T4", "ERR1")]["r_vs_T0"]) >= 0.99)
        comprobar("featureCounts solo en T0 ERR1: r STAR-fc = 1 y diferencia de asignadas = 2 % de la suma",
                  f[("T0", "ERR1")].get("r_star_vs_fc") == "1.0"
                  and abs(float(f[("T0", "ERR1")]["dif_star_menos_fc"]) - 0.02 * esperado) < 0.01
                  and not f[("T1", "ERR1")].get("r_star_vs_fc"), f[("T0", "ERR1")])
        g = leer(sal / "genes_que_mas_cambian_T1_vs_T0.tsv")
        comprobar("el gen que más cambia entre T0 y T1 es G0005 (duplicado), en 6 muestras",
                  g[0]["gen"] == "G0005" and g[0]["muestras"] == "6" and len(g) <= 20, g[:2])
        p = {(x["paciente"], x["rama"]): x for x in leer(sal / "pares_tumor_normal.tsv")}
        dif = 100 * (sum(base("ERR1").values()) - sum(base("ERR2").values())) / CRUDOS
        comprobar(f"par P1, T0: asignadas tumor - normal = {dif:.3f} puntos",
                  abs(float(p[("P1", "T0")]["dif_pct_asignadas_T_menos_N"]) - dif) < 0.01, p[("P1", "T0")])
        comprobar("par P1, T4: log2FC tumor/normal igual que en T0 (r >= 0,99)", float(p[("P1", "T4")]["r_log2FC_vs_T0"]) >= 0.99)
        txt = (sal / "comparacion_recortes.txt").read_text(encoding="utf-8")
        comprobar("informe: 'No, en ninguna muestra' y el control de crudos nombra ERR2",
                  "No, en ninguna muestra." in txt and "NO se cumple en ERR2" in txt, txt[:800])
        comprobar("informe: declara lo que STAR no informa y los umbrales elegidos",
                  "STAR no informa concordancia" in txt and "Umbrales elegidos por nosotros: 5 puntos" in txt)
        comprobar("Singleton de featureCounts en T0 ERR1 = 20 000 / crudos = 2 %",
                  f[("T0", "ERR1")].get("pct_singleton_fc") == "2.0" and "Singleton (featureCounts) 2.0 %" in txt, f[("T0", "ERR1")])

    print("\nEscenario B: T0 de ERR3 con asignadas 6,6 puntos más bajas que T1")
    sal = Path(tmp) / "sal_B"
    r = correr(preparar(tmp, "B"), sal, dis, fq)
    comprobar("elige T1", r.returncode == 0 and "elegida por la regla: T1" in r.stdout, r.stderr[-600:] + r.stdout)
    if r.returncode == 0:
        txt = (sal / "comparacion_recortes.txt").read_text(encoding="utf-8")
        comprobar("informe: nombra ERR3 y el motivo (asignadas)", "  ERR3: asignadas" in txt, txt[txt.find("REGLA"):][:600])
        comprobar("informe: control de T1 contra T0 (todas >= 0,99)", "T1: todas >= 0,99" in txt, txt[txt.find("Paso 3"):][:300])

    print("\nEscenario C: falta T0 de ERR1 (plan B)")
    sal = Path(tmp) / "sal_C"
    r = correr(preparar(tmp, "C"), sal, dis, fq)
    comprobar("elige T0", r.returncode == 0 and "elegida por la regla: T0" in r.stdout, r.stderr[-600:] + r.stdout)
    if r.returncode == 0:
        txt = (sal / "comparacion_recortes.txt").read_text(encoding="utf-8")
        comprobar("informe: 5 muestras en la regla y ERR1 fuera", "Muestras en la regla (con T0 y T1): 5; fuera (se declaran): ERR1" in txt,
                  txt[txt.find("REGLA"):][:300])
        comprobar("informe: lista 'T0 ERR1' entre las combinaciones sin STAR", "Combinaciones sin STAR: T0 ERR1" in txt)
        f = {(x["rama"], x["muestra"]): x for x in leer(sal / "metricas_por_combinacion.tsv")}
        comprobar("ERR1 sigue teniendo crudos (de FastQC) y métricas de T1",
                  f[("T1", "ERR1")]["crudos"] == str(CRUDOS) and f[("T1", "ERR1")]["pct_perdido_recorte"] == "2.0")

    print("\nEscenario D: además, T1 de ERR3 con 10 % de lecturas 'too short' (T4: 1 %)")
    sal = Path(tmp) / "sal_D"
    r = correr(preparar(tmp, "D"), sal, dis, fq)
    comprobar("elige T4", r.returncode == 0 and "elegida por la regla: T4" in r.stdout, r.stderr[-600:] + r.stdout)

    print("\nEscenario E: errores de entrada")
    r = subprocess.run([sys.executable, str(SCRIPT), "--datos", str(Path(tmp) / "datos_A")], capture_output=True, text=True)
    comprobar("sin --salida: se detiene", r.returncode != 0 and "Falta --salida" in r.stderr, r.stderr)
    r = subprocess.run([sys.executable, str(SCRIPT), "--datos", str(Path(tmp) / "no_existe"), "--salida", str(Path(tmp) / "x"),
                        "--diseno", str(dis), "--fastqc", str(fq)], capture_output=True, text=True)
    comprobar("carpeta de datos inexistente: se detiene", r.returncode != 0 and "No existe la carpeta de datos" in r.stderr, r.stderr)

print(f"\nResumen: {ok} OK, {falla} FALLA")
sys.exit(1 if falla else 0)

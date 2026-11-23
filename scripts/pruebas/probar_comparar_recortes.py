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
  Escenario F  (2026-11-21) como A, más featureCounts contando los pares Singleton:
               T0 ERR1: los 20 000 Singleton pasan a asignadas (12 000) y a calidad de
               mapeo (8 000); total igual; un solo parámetro distinto (only_both_ends)
               -> control del total se cumple, "solo cambia only_both_ends" = True;
               T0 ERR2: 5 000 más asignadas pero desaparecen 20 000 Singleton (total
               distinto) y dos parámetros distintos -> el control y los parámetros lo avisan

Uso (desde la carpeta TFM_LUAD):  python scripts/pruebas/probar_comparar_recortes.py
"""
import csv
import json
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
    if esc in ("A", "F") and rama == "T0" and muestra in (("ERR1",) if esc == "A" else ("ERR1", "ERR2")):
        (carpeta / "fc_conteos.tsv").write_text(f"Geneid\t{muestra}\n" + "".join(f"{g}\t{v}\n" for g, v in c.items()), encoding="utf-8")
        asig = int(sum(c.values()) * 0.98)
        (carpeta / "fc_resumen.tsv").write_text(f"Status\t{muestra}\nAssigned\t{asig}\nUnassigned_Singleton\t20000\nUnassigned_NoFeatures\t100\n",
                                                encoding="utf-8")
        if esc == "F":
            if muestra == "ERR1":   # los 20 000 Singleton se reparten: 12 000 asignadas, 8 000 calidad de mapeo
                res = f"Assigned\t{asig + 12000}\nUnassigned_Singleton\t0\nUnassigned_MappingQuality\t8000\nUnassigned_NoFeatures\t100\n"
                pe_nuevo = {"only_both_ends": "false", "exclude_chimerics": "true"}
            else:                   # total distinto (control negativo) y dos parámetros distintos
                res = f"Assigned\t{asig + 5000}\nUnassigned_Singleton\t0\nUnassigned_NoFeatures\t100\n"
                pe_nuevo = {"only_both_ends": "false", "exclude_chimerics": "false"}
            (carpeta / "fc_singleton_resumen.tsv").write_text(f"Status\t{muestra}\n" + res, encoding="utf-8")
            (carpeta / "fc_singleton_conteos.tsv").write_text(f"Geneid\t{muestra}\n" + "".join(f"{g}\t{v}\n" for g, v in c.items()),
                                                              encoding="utf-8")
            def job(pe):
                return {"id": "x", "tool_id": "featurecounts", "params": {
                    "pe_parameters": json.dumps(pe), "anno": json.dumps({"reference_gene_sets": {"values": [{"id": "gtf", "src": "hda"}]}}),
                    "alignment": json.dumps({"values": [{"id": "bam", "src": "hda"}]}), "chromInfo": "\"/x/hg38.len\""}}
            (carpeta / "fc_referencia_job.json").write_text(json.dumps(job({"only_both_ends": "true", "exclude_chimerics": "true"})), encoding="utf-8")
            (carpeta / "fc_singleton_job.json").write_text(json.dumps(job(pe_nuevo)), encoding="utf-8")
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

    print("\nEscenario F: featureCounts contando los pares Singleton")
    sal = Path(tmp) / "sal_F"
    r = correr(preparar(tmp, "F"), sal, dis, fq)
    comprobar("termina sin error y sigue eligiendo T0", r.returncode == 0 and "elegida por la regla: T0" in r.stdout, r.stderr[-600:] + r.stdout)
    if r.returncode == 0:
        s1 = {x["muestra"]: x for x in leer(sal / "featurecounts_singleton.tsv")}
        suma1 = sum(base("ERR1").values()); asig1 = int(suma1 * 0.98)
        x = s1.get("ERR1", {})
        comprobar(f"ERR1: fc pares completos {100 * asig1 / CRUDOS:.3f} %, con Singleton {100 * (asig1 + 12000) / CRUDOS:.3f} %, "
                  f"diferencia con STAR {100 * (asig1 + 12000 - suma1) / CRUDOS:.3f}",
                  abs(float(x.get("pct_asignadas_fc_pares_completos", "nan")) - 100 * asig1 / CRUDOS) < 0.001
                  and abs(float(x.get("pct_asignadas_fc_con_singleton", "nan")) - 100 * (asig1 + 12000) / CRUDOS) < 0.001
                  and abs(float(x.get("dif_con_singleton_menos_star", "nan")) - 100 * (asig1 + 12000 - suma1) / CRUDOS) < 0.001, x)
        comprobar("ERR1: Singleton 2,0 -> 0,0 %; calidad de mapeo 0,0 -> 0,8 %",
                  x.get("pct_singleton_antes") == "2.0" and x.get("pct_singleton_ahora") == "0.0"
                  and x.get("pct_calidad_mapeo_antes") == "0.0" and x.get("pct_calidad_mapeo_ahora") == "0.8", x)
        comprobar("ERR1: control del total se cumple; un solo parámetro distinto (only_both_ends)",
                  x.get("control_total_igual") == "True" and x.get("solo_cambia_only_both_ends") == "True"
                  and x.get("parametros_distintos") == "pe_parameters|only_both_ends", x)
        y = s1.get("ERR2", {})
        comprobar("ERR2 (control negativo): total distinto y dos parámetros distintos",
                  y.get("control_total_igual") == "False" and y.get("solo_cambia_only_both_ends") == "False"
                  and "exclude_chimerics" in y.get("parametros_distintos", ""), y)
        txt = (sal / "comparacion_recortes.txt").read_text(encoding="utf-8")
        comprobar("informe: sección de sensibilidad, control que nombra ERR2 y los parámetros",
                  "SENSIBILIDAD: featureCounts contando también los pares Singleton" in txt and "NO se cumple en ERR2" in txt
                  and "ERR1: pe_parameters|only_both_ends" in txt, txt[txt.find("SENSIBILIDAD"):][:900])
        comprobar("sin archivos de Singleton (escenario A) no hay tabla de sensibilidad",
                  not (Path(tmp) / "sal_A" / "featurecounts_singleton.tsv").exists())

    print("\nEscenario E: errores de entrada")
    r = subprocess.run([sys.executable, str(SCRIPT), "--datos", str(Path(tmp) / "datos_A")], capture_output=True, text=True)
    comprobar("sin --salida: se detiene", r.returncode != 0 and "Falta --salida" in r.stderr, r.stderr)
    r = subprocess.run([sys.executable, str(SCRIPT), "--datos", str(Path(tmp) / "no_existe"), "--salida", str(Path(tmp) / "x"),
                        "--diseno", str(dis), "--fastqc", str(fq)], capture_output=True, text=True)
    comprobar("carpeta de datos inexistente: se detiene", r.returncode != 0 and "No existe la carpeta de datos" in r.stderr, r.stderr)

print(f"\nResumen: {ok} OK, {falla} FALLA")
sys.exit(1 if falla else 0)

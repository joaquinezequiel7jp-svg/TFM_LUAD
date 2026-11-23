#!/usr/bin/env python3
"""
Prueba de scripts/armar_plan_produccion.py con un diseño inventado.

Diseño: P1, P2 (serie C, pares), P3 (tumor C sin normal), S3, S4, S5 (serie S, pares),
L1 y L2 (serie S, pares cuyo tumor no tiene FASTQ en ENA: lote 2011; resubidas R1 y R2).
Listas del "20/10": piloto = S3; tanda_01 = P1, P2; tanda_02 = L1, L2, S4, S5; opcional_sin_par = P3.
Reusadas (verificación): P2 (tumor en eu, normal en org) y S4 (los dos en org).

Escenario A  sin prueba de descarga: reusadas fuera de sus tandas; P2 "mixto"; L1 y L2
             en lote_2011 esperando; servidores alternados por tanda (piloto org,
             tanda_01 eu, tanda_02 org, lote_2011 eu, tanda_09_opcional org); listas solo
             con lo que está listo; lecturas de ENA en el plan; informe con el balance.
Escenario B  prueba: L1 bajó la original; L2 no, pero bajó su resubida R2 con las mismas
             bases -> L2 se descarga como R2; lista del lote 2011 escrita.
Escenario C  prueba: L2 no bajó ni la original ni la resubida -> tumor excluido y su
             normal pasa a la tanda final opcional.
Escenario D  la resubida bajó pero NCBI da otro tamaño para la original -> se detiene.
Escenario H  como B pero sin ficha de NCBI -> L2 se acepta "solo por el nombre" (declarado).
Escenario I  como B pero el archivo subido de la resubida no dice "L2_cRNA" -> se detiene.
Escenario E  la verificación tiene un tumor reusado sin su normal -> se detiene.
Escenario F  una lista tiene una corrida que no está en el diseño -> se detiene.
Escenario G  --descargar-ena con respuestas de ENA simuladas: guarda PRJEB2784 y las resubidas;
             y la ficha de NCBI simulada: una original sin ficha y una resubida con pares y bases;
             con el diseño, consulta también sus corridas (una sola vez cada una) (D8, 23/11).
Escenario J  (D8, 23/11) ficha de NCBI de todas las corridas: la referencia es NCBI; P1t con
             otro número en NCBI que en ENA -> referencia de NCBI y listada como diferencia;
             S5n sin ficha -> referencia de ENA, declarada.
(2026-11-22) Las originales del lote 2011 figuran en ENA con 0 lecturas y 0 bases, como en los
datos reales; la equivalencia se controla por el nombre del archivo subido y por NCBI.

Uso (desde la carpeta TFM_LUAD): python scripts/pruebas/probar_armar_plan_produccion.py
"""
import csv
import io
import subprocess
import sys
import tempfile
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]
SCRIPT = RAIZ / "scripts" / "armar_plan_produccion.py"
sys.path.insert(0, str(RAIZ / "scripts"))
import armar_plan_produccion as app  # noqa: E402

n_ok = n_falla = 0


def comprobar(desc, cond, detalle=""):
    global n_ok, n_falla
    if cond:
        n_ok += 1
        print(f"  OK    {desc}")
    else:
        n_falla += 1
        print(f"  FALLA {desc}" + (f"\n        {str(detalle)[:700]}" if detalle else ""))


def tsv(p, filas):
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(filas)


def leer(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


PACIENTES = [("P1", "C", True, "si"), ("P2", "C", True, "si"), ("P3", "C", False, "si"), ("S3", "S", True, "si"),
             ("S4", "S", True, "si"), ("S5", "S", True, "si"), ("L1", "S", True, "no"), ("L2", "S", True, "no")]


def preparar(tmp, esc):
    b = Path(tmp) / esc
    (b / "listas").mkdir(parents=True)
    (b / "verif").mkdir()
    dis, ena = [], []
    for p, serie, par, fq in PACIENTES:
        dis.append({"run": f"{p}t", "paciente": p, "condicion": "tumor", "serie": serie,
                    "pareado": "si" if par else "no", "fastq_en_ENA": fq})
        ena.append({"run_accession": f"{p}t", "read_count": "0" if fq == "no" else "1000",
                    "base_count": "0" if fq == "no" else "202000",
                    "fastq_ftp": "" if fq == "no" else f"ftp/{p}t_1.fastq.gz;ftp/{p}t_2.fastq.gz",
                    "submitted_ftp": f"ftp/S5{p[-1]}_sequence_R1.txt.gz" if fq == "no" else "", "fuente": "PRJEB2784"})
        if par:
            dis.append({"run": f"{p}n", "paciente": p, "condicion": "normal", "serie": serie, "pareado": "si", "fastq_en_ENA": "si"})
            ena.append({"run_accession": f"{p}n", "read_count": "900", "base_count": "181800",
                        "fastq_ftp": f"ftp/{p}n_1.fastq.gz;ftp/{p}n_2.fastq.gz", "submitted_ftp": "", "fuente": "PRJEB2784"})
    for r, pac in (("R1", "L1"), ("R2", "X9" if esc == "I" else "L2")):
        ena.append({"run_accession": r, "read_count": "1000", "base_count": "202000",
                    "fastq_ftp": f"ftp/{r}_1.fastq.gz;ftp/{r}_2.fastq.gz",
                    "submitted_ftp": f"ftp/{r}/{pac}_cRNA_sequence_R1.txt.gz;ftp/{r}/{pac}_cRNA_sequence_R2.txt.gz",
                    "fuente": "resubida"})
    if esc == "J":   # ficha de NCBI de todas las corridas (D8): P1t distinto de ENA; S5n sin ficha
        filas_n = []
        for x in ena:
            acc = x["run_accession"]
            if acc in ("S5n", "R1", "R2"):
                continue
            sp, ba = (x["read_count"], x["base_count"]) if x["read_count"] != "0" else ("1000", "202000")
            if acc == "P1t":
                sp = "999"
            filas_n.append({"accesion": acc, "papel": "diseño", "paciente": "", "en_ncbi": "si", "spots": sp, "bases": ba})
        tsv(b / "ncbi.tsv", filas_n)
    if esc in ("B", "C", "D", "I"):   # ficha de NCBI: L1t sin ficha; L2t con tamaño igual (o distinto en D)
        tsv(b / "ncbi.tsv", [
            {"accesion": "L1t", "papel": "original", "paciente": "L1", "en_ncbi": "no", "spots": "", "bases": ""},
            {"accesion": "R1", "papel": "resubida", "paciente": "L1", "en_ncbi": "si", "spots": "1000", "bases": "202000"},
            {"accesion": "L2t", "papel": "original", "paciente": "L2", "en_ncbi": "si", "spots": "1000",
             "bases": "999" if esc == "D" else "202000"},
            {"accesion": "R2", "papel": "resubida", "paciente": "L2", "en_ncbi": "si", "spots": "1000", "bases": "202000"}])
    tsv(b / "diseno.tsv", dis)
    tsv(b / "ena.tsv", ena)
    tsv(b / "reemplazos.tsv", [{"original": "L1t", "resubida": "R1"}, {"original": "L2t", "resubida": "R2"}])
    listas = {"piloto": ["S3t", "S3n"], "tanda_01": ["P1t", "P1n", "P2t", "P2n"],
              "tanda_02": ["L1t", "L1n", "L2t", "L2n", "S4t", "S4n", "S5t", "S5n"], "opcional_sin_par": ["P3t"]}
    if esc == "F":
        listas["tanda_01"].append("XXX")
    for n, rs in listas.items():
        (b / "listas" / f"{n}.txt").write_text("\n".join(rs) + "\n", encoding="utf-8")
    verif = [{"rama": "T0", "muestra": "P2t", "estado": "completo", "servidor_star": "eu"},
             {"rama": "T0", "muestra": "P2n", "estado": "completo", "servidor_star": "org"},
             {"rama": "T0", "muestra": "S4t", "estado": "completo", "servidor_star": "org"},
             {"rama": "T1", "muestra": "S4t", "estado": "completo", "servidor_star": "org"}]
    if esc != "E":
        verif.append({"rama": "T0", "muestra": "S4n", "estado": "completo", "servidor_star": "org"})
    tsv(b / "verif" / "resumen_por_muestra.tsv", verif)
    prueba = {"B": [("L1t", "ok"), ("L2t", "falla"), ("R2", "ok")], "C": [("L1t", "ok"), ("L2t", "falla"), ("R2", "falla")],
              "D": [("L1t", "ok"), ("L2t", "falla"), ("R2", "ok")], "H": [("L1t", "ok"), ("L2t", "falla"), ("R2", "ok")],
              "I": [("L1t", "ok"), ("L2t", "falla"), ("R2", "ok")]}.get(esc)
    if prueba:
        tsv(b / "prueba.tsv", [{"corrida": c, "resultado": r} for c, r in prueba])
    return b


def correr(b, con_prueba=False):
    cmd = [sys.executable, str(SCRIPT), "--diseno", str(b / "diseno.tsv"), "--listas", str(b / "listas"),
           "--verificacion", str(b / "verif"), "--ena", str(b / "ena.tsv"), "--reemplazos", str(b / "reemplazos.tsv"),
           "--salida", str(b / "sal")]
    if con_prueba:
        cmd += ["--prueba-descarga", str(b / "prueba.tsv")]
    if (b / "ncbi.tsv").exists():
        cmd += ["--ncbi", str(b / "ncbi.tsv")]
    return subprocess.run(cmd, capture_output=True, text=True)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        print("Escenario A: sin prueba de descarga")
        b = preparar(tmp, "A")
        r = correr(b)
        comprobar("termina sin error", r.returncode == 0, r.stderr[-500:])
        if r.returncode == 0:
            p = {x["run"]: x for x in leer(b / "sal" / "plan_produccion.tsv")}
            comprobar("15 corridas en el plan (7 pares + 1 tumor sin par)", len(p) == 15, len(p))
            comprobar("reusadas: P2 y S4 en 'reusadas', con el servidor de su STAR",
                      all(p[r]["tanda"] == "reusadas" for r in ("P2t", "P2n", "S4t", "S4n"))
                      and (p["P2t"]["servidor"], p["P2n"]["servidor"], p["S4t"]["servidor"]) == ("eu", "org", "org"))
            comprobar("P2: servidor del par 'mixto'; S4: 'org'",
                      p["P2t"]["servidor_par"] == "mixto" and p["S4n"]["servidor_par"] == "org")
            comprobar("L1 y L2 (tumor y normal) en lote_2011, esperando la prueba",
                      all(p[r]["tanda"] == "lote_2011" and p[r]["estado"] == "espera prueba de descarga"
                          for r in ("L1t", "L1n", "L2t", "L2n")))
            serv = {t: {x["servidor"] for x in p.values() if x["tanda"] == t} for t in
                    ("piloto", "tanda_01", "tanda_02", "lote_2011", "tanda_09_opcional")}
            comprobar("servidores alternados: piloto org, tanda_01 eu, tanda_02 org, lote_2011 eu, tanda_09 org",
                      serv == {"piloto": {"org"}, "tanda_01": {"eu"}, "tanda_02": {"org"}, "lote_2011": {"eu"},
                               "tanda_09_opcional": {"org"}}, serv)
            listas = sorted(x.name for x in (b / "sal" / "listas").iterdir())
            comprobar("listas: piloto__org, tanda_01__eu (sin P2), tanda_02__org (solo S5), tanda_09_opcional__org; sin lote_2011",
                      listas == ["piloto__org.txt", "tanda_01__eu.txt", "tanda_02__org.txt", "tanda_09_opcional__org.txt"]
                      and (b / "sal" / "listas" / "tanda_01__eu.txt").read_text().split() == ["P1t", "P1n"]
                      and sorted((b / "sal" / "listas" / "tanda_02__org.txt").read_text().split()) == ["S5n", "S5t"], listas)
            comprobar("lecturas y bases de ENA en el plan (P1t: 1000 y 202000)",
                      p["P1t"]["ena_read_count"] == "1000" and p["P1t"]["ena_base_count"] == "202000")
            comprobar("sin ficha de NCBI: referencia de ENA, declarada (P1t 1000, 'ENA (sin ficha de NCBI)')",
                      (p["P1t"]["pares_referencia"], p["P1t"]["fuente_referencia"]) == ("1000", "ENA (sin ficha de NCBI)"))
            inf = (b / "sal" / "plan_produccion.txt").read_text(encoding="utf-8")
            comprobar("informe: balance por serie (org: C 0, S 2; eu: C 1, S 2) y prueba sin resultado",
                      "org: serie C 0, serie S 2" in inf and "eu: serie C 1, serie S 2" in inf
                      and "sin resultado todavía" in inf, inf[-1500:])

        print("\nEscenario B: L2 baja con su resubida")
        b = preparar(tmp, "B")
        r = correr(b, True)
        comprobar("termina sin error", r.returncode == 0, r.stderr[-500:])
        if r.returncode == 0:
            p = {x["run"]: x for x in leer(b / "sal" / "plan_produccion.tsv")}
            comprobar("L1t se descarga como L1t; L2t como R2, por nombre y mismo tamaño en NCBI",
                      p["L1t"]["corrida_a_descargar"] == "L1t" and p["L2t"]["corrida_a_descargar"] == "R2"
                      and "mismo tamaño en NCBI" in p["L2t"]["nota"], p["L2t"]["nota"])
            inf = (b / "sal" / "plan_produccion.txt").read_text(encoding="utf-8")
            comprobar("informe: archivo subido de la resubida y control de equivalencia",
                      "archivo subido: L2_cRNA_sequence_R1.txt.gz" in inf and "control de equivalencia: pasa" in inf,
                      inf[inf.find("Lote 2011"):][:900])
            lote = (b / "sal" / "listas" / "lote_2011__eu.txt")
            comprobar("lista del lote 2011 escrita con L1t, L1n, R2, L2n",
                      lote.exists() and sorted(lote.read_text().split()) == ["L1n", "L1t", "L2n", "R2"])

        print("\nEscenario C: L2 no baja de ninguna forma")
        b = preparar(tmp, "C")
        r = correr(b, True)
        comprobar("termina sin error", r.returncode == 0, r.stderr[-500:])
        if r.returncode == 0:
            p = {x["run"]: x for x in leer(b / "sal" / "plan_produccion.tsv")}
            comprobar("L2t excluido; L2n pasa a tanda_09_opcional",
                      p["L2t"]["estado"] == "excluido" and p["L2n"]["tanda"] == "tanda_09_opcional"
                      and p["L2n"]["estado"] == "opcional")
            comprobar("la lista de la tanda final incluye P3t y L2n; la del lote 2011 solo L1",
                      sorted((b / "sal" / "listas" / "tanda_09_opcional__org.txt").read_text().split()) == ["L2n", "P3t"]
                      and sorted((b / "sal" / "listas" / "lote_2011__eu.txt").read_text().split()) == ["L1n", "L1t"])

        print("\nEscenario D: NCBI da otro tamaño para la original")
        b = preparar(tmp, "D")
        r = correr(b, True)
        comprobar("se detiene: tamaño distinto en NCBI", r.returncode != 0 and "tamaño distinto en NCBI" in r.stderr + r.stdout,
                  r.stderr[-300:])

        print("\nEscenario H: sin ficha de NCBI")
        b = preparar(tmp, "H")
        r = correr(b, True)
        comprobar("termina; L2t como R2 'solo por el nombre' (declarado)", r.returncode == 0 and
                  "solo por el nombre" in {x["run"]: x for x in leer(b / "sal" / "plan_produccion.tsv")}["L2t"]["nota"],
                  r.stderr[-300:])

        print("\nEscenario I: el archivo de la resubida no es del paciente")
        b = preparar(tmp, "I")
        r = correr(b, True)
        comprobar("se detiene: el archivo subido no dice L2_cRNA", r.returncode != 0 and "L2_cRNA" in r.stderr + r.stdout,
                  r.stderr[-300:])

        print("\nEscenario J: ficha de NCBI de todas las corridas (D8)")
        b = preparar(tmp, "J")
        r = correr(b)
        comprobar("termina sin error", r.returncode == 0, r.stderr[-500:])
        if r.returncode == 0:
            p = {x["run"]: x for x in leer(b / "sal" / "plan_produccion.tsv")}
            comprobar("referencia de NCBI (P1t: 999, aunque ENA diga 1000); S5n sin ficha: ENA, declarado",
                      (p["P1t"]["pares_referencia"], p["P1t"]["fuente_referencia"]) == ("999", "NCBI")
                      and (p["S5n"]["pares_referencia"], p["S5n"]["fuente_referencia"]) == ("900", "ENA (sin ficha de NCBI)"),
                      (p["P1t"], p["S5n"]))
            inf = (b / "sal" / "plan_produccion.txt").read_text(encoding="utf-8")
            comprobar("informe: P1t listada como diferencia ENA–NCBI (y ninguna otra) y conteo de fuentes",
                      "difieren: P1t (ENA 1000 pares / 202000 bases; NCBI 999 / 202000)" in inf
                      and "ENA (sin ficha de NCBI) 1, NCBI 14" in inf, inf[inf.find("Referencia de descarga"):][:700])

        print("\nEscenario E: tumor reusado sin su normal")
        r = correr(preparar(tmp, "E"))
        comprobar("se detiene: no forman pares completos", r.returncode != 0 and "pares completos" in r.stderr + r.stdout,
                  r.stderr[-300:])

        print("\nEscenario F: corrida de una lista que no está en el diseño")
        r = correr(preparar(tmp, "F"))
        comprobar("se detiene nombrando la corrida", r.returncode != 0 and "XXX" in r.stderr + r.stdout, r.stderr[-300:])

        print("\nEscenario G: --descargar-ena con ENA simulado")
        b = Path(tmp) / "G"
        b.mkdir()
        tsv(b / "reemplazos.tsv", [{"original": "L1t", "resubida": "R1"}])
        respuestas = {"PRJEB2784": "run_accession\tread_count\tbase_count\tfastq_ftp\nA1\t10\t2020\tf1;f2\nA2\t20\t4040\t\n",
                      "R1": "run_accession\tread_count\tbase_count\tfastq_ftp\nR1\t10\t2020\tg1;g2\n"}

        class Resp(io.BytesIO):
            def __enter__(self):
                return self

            def __exit__(self, *a):
                return False

        def abrir(url):
            acc = url.split("accession=")[1].split("&")[0]
            return Resp(respuestas[acc].encode("utf-8"))
        app.descargar_ena(b / "reemplazos.tsv", b / "ena.tsv", abrir=abrir)
        g = leer(b / "ena.tsv")
        comprobar("guarda 3 corridas, con la fuente de cada una",
                  [(x["run_accession"], x["fuente"]) for x in g] == [("A1", "PRJEB2784"), ("A2", "PRJEB2784"), ("R1", "resubida")], g)
        ficha = {"L1t": None, "R1": "Run,ReleaseDate,LoadDate,spots,bases,avgLength,size_MB,Experiment,LibraryLayout\n"
                                    "R1,2013-07-01,2013-07-01,10,2020,202,1,E9,PAIRED\n"}

        def abrir_ncbi(url):
            if "esearch" in url:
                acc = url.split("term=")[1].split("[")[0]
                return Resp(('{"esearchresult": {"idlist": %s}}' % ('["77"]' if ficha[acc] else "[]")).encode())
            return Resp(ficha["R1"].encode())
        app.descargar_ncbi(app.consultas_ncbi(b / "reemplazos.tsv"), b / "ncbi.tsv", abrir=abrir_ncbi, pausa=0)
        nc = {x["accesion"]: x for x in leer(b / "ncbi.tsv")}
        comprobar("NCBI: la original sin ficha ('no'); la resubida con 10 pares y 2020 bases",
                  nc["L1t"]["en_ncbi"] == "no" and (nc["R1"]["en_ncbi"], nc["R1"]["spots"], nc["R1"]["bases"]) == ("si", "10", "2020"), nc)
        tsv(b / "diseno.tsv", [{"run": "L1t", "paciente": "L1"}, {"run": "A1", "paciente": "Z1"}])
        q = app.consultas_ncbi(b / "reemplazos.tsv", b / "diseno.tsv")
        comprobar("con el diseño: consulta L1t (como original, una sola vez), R1 y A1",
                  [(x["accesion"], x["papel"]) for x in q] == [("L1t", "original"), ("R1", "resubida"), ("A1", "diseño")], q)

    print(f"\nResumen: {n_ok} OK, {n_falla} FALLA")
    sys.exit(1 if n_falla else 0)


if __name__ == "__main__":
    main()

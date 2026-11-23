#!/usr/bin/env python3
"""
Comparación de recortes de Seo (T0 sin recorte, T1 solo adaptadores, T4
adaptadores + SLIDINGWINDOW:4:20) y aplicación de la regla aprobada el
2026-11-18 (documentacion/diseno_analisis.md §1, "Criterio para elegir el
recorte de Seo" y "Scripts de la comparación de recortes").

Regla (fijada antes de ver los resultados):
  1. Por defecto, T0 (coherencia con el GDC, que no recorta).
  2. T0 se reemplaza solo si, en alguna muestra, tiene un problema claro
     comparado con T1:
       - % de asignadas por STAR GeneCounts sobre pares crudos al menos
         5 puntos más bajo que en T1, o
       - % de sin mapear por "too short" (sobre pares crudos) al menos
         5 puntos más alto que en T1.
     En ese caso se elige el recorte menos agresivo que lo resuelva. Lectura
     usada por este script: queda T1, salvo que T1 tenga a su vez un problema
     claro comparado con T4 (mismos dos criterios); entonces, T4.
  3. Control: correlación de los conteos por gen entre T0 y la configuración
     elegida (Pearson sobre log2(conteo + 1), genes con >= 10 conteos en alguna
     de las dos). Si es >= 0,99 en todas las muestras, el recorte no cambia los
     conteos.
  Umbrales de 5 puntos y de 10 conteos: elegidos por nosotros (declarados).
  Muestras sin T0 o sin T1 (p. ej. plan B: falta T0 de ERR164568) no entran en
  la regla y se declaran.

Descriptivos (NO entran en la regla): pérdida por etapa con denominador en los
pares crudos (crudos -> entrada a STAR -> mapeo único -> asignadas), diferencia
tumor - normal dentro de cada par, adaptadores de las lecturas crudas (etapa 1),
fracción y clase de hebra (control de Seo), correlación del log2FC tumor/normal
por paciente entre configuraciones, STAR contra featureCounts y genes que más
cambian entre T0 y cada recorte. STAR no informa concordancia ni Singleton; el
Singleton (pares con una sola lectura alineada) sale del resumen de featureCounts.

Sensibilidad del featureCounts con los pares Singleton (agregado el 2026-11-21):
  si en <rama>_<muestra>/ están fc_singleton_resumen.tsv (featureCounts con
  only_both_ends = false: cuenta también los pares con una sola lectura alineada),
  el script agrega la tabla featurecounts_singleton.tsv y una sección del informe:
  % asignadas de STAR, de featureCounts solo con pares completos y de featureCounts
  con Singleton (sobre pares crudos), el reparto de cada categoría del resumen antes
  y después, el control de que el total del resumen no cambie, y las diferencias de
  parámetros entre los dos featureCounts (con fc_referencia_job.json y
  fc_singleton_job.json; la única esperada es only_both_ends).

Tres modos:
  --descargar-singleton <lista.tsv>  baja los featureCounts con Singleton declarados en
                la lista (servidor, job_id, rama, muestra; galaxy/featurecounts_con_singleton.tsv)
                y guarda sus parámetros y los del featureCounts de referencia
                (el elegido por la verificación, de --verificacion).
  --descargar   baja de Galaxy, para cada combinación, las salidas que la
                verificación (verificar_galaxy_recortes.py) eligió como válidas:
                <datos>/<rama>_<muestra>/star_log.txt, star_genecounts.tab,
                fc_conteos.tsv, fc_resumen.tsv (claves en GALAXY_API_KEY y,
                para el servidor externo, en la variable que se indique).
  (por defecto) calcula todo desde <datos>, sin conexión.

Uso (desde la carpeta TFM_LUAD):
  python scripts/comparar_recortes.py --descargar \
      --verificacion resultados/comparacion_recortes/verificacion \
      --datos resultados/comparacion_recortes/salidas_galaxy
  python scripts/comparar_recortes.py --datos resultados/comparacion_recortes/salidas_galaxy \
      --diseno datos/diseno/diseno_corridas_Seo.tsv --fastqc resultados/etapa1/metricas_fastqc.tsv \
      --salida resultados/comparacion_recortes/comparacion
  python scripts/comparar_recortes.py --descargar-singleton galaxy/featurecounts_con_singleton.tsv \
      --verificacion resultados/comparacion_recortes/verificacion \
      --datos resultados/comparacion_recortes/salidas_galaxy
Prueba: python scripts/pruebas/probar_comparar_recortes.py
"""
import argparse
import csv
import json
import math
import os
import re
import statistics
import sys
from pathlib import Path

RAMAS = ["T0", "T1", "T4"]
UMBRAL_PUNTOS = 5.0        # elegido por nosotros
MIN_CONTEOS = 10           # elegido por nosotros
UMBRAL_R = 0.99            # criterio "Robusto" de la memoria
N_GENES_TOP = 20
# Categorías del resumen de featureCounts que se comparan antes / después (nombre corto)
CATEGORIAS_FC = [("Assigned", "asignadas"), ("Unassigned_Unmapped", "sin_mapear"),
                 ("Unassigned_Singleton", "singleton"), ("Unassigned_MappingQuality", "calidad_mapeo"),
                 ("Unassigned_MultiMapping", "multimapeo"), ("Unassigned_NoFeatures", "sin_gen"),
                 ("Unassigned_Ambiguity", "ambiguas")]


# ------------------------------------------------------------------ lectura de archivos
def leer_log_star(ruta):
    """Log.final.out de STAR -> dict con los números que usa la comparación."""
    v = {}
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        if "|" not in linea:
            continue
        k, x = [p.strip() for p in linea.split("|", 1)]
        v[k] = x
    def num(k, obligatorio=True):
        if k not in v:
            if obligatorio:
                raise ValueError(f"{ruta}: falta '{k}'")
            return 0
        return int(v[k])
    return {"entrada": num("Number of input reads"),
            "unicas": num("Uniquely mapped reads number"),
            "multi": num("Number of reads mapped to multiple loci") + num("Number of reads mapped to too many loci"),
            "cortas": num("Number of reads unmapped: too short"),
            "otras_sin_mapear": num("Number of reads unmapped: other") + num("Number of reads unmapped: too many mismatches", False)}


def leer_genecounts(ruta):
    """ReadsPerGene.out.tab: 4 filas N_* y luego gen, sin hebra, hebra 1, hebra 2."""
    n, genes = {}, {}
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        c = linea.rstrip("\n").split("\t")
        if len(c) < 4:
            continue
        if c[0].startswith("N_"):
            n[c[0]] = int(c[1])
        else:
            genes[c[0]] = (int(c[1]), int(c[2]), int(c[3]))
    faltan = {"N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"} - set(n)
    if faltan or not genes:
        raise ValueError(f"{ruta}: no tiene el formato de ReadsPerGene.out.tab (faltan {sorted(faltan)} o genes)")
    return n, genes


def leer_fc_conteos(ruta):
    g = {}
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        if linea.startswith("#"):
            continue
        c = linea.split("\t")
        if len(c) >= 2 and c[0] not in ("Geneid", "gene_id"):
            g[c[0]] = int(c[-1])
    return g


def leer_fc_resumen(ruta):
    r = {}
    for linea in Path(ruta).read_text(encoding="utf-8").splitlines():
        c = linea.split("\t")
        if len(c) >= 2 and c[0] != "Status":
            r[c[0]] = int(c[-1])
    return r


def leer_tsv(ruta):
    with open(ruta, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ------------------------------------------------------------------ cálculos
def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def r_conteos(a, b):
    """Pearson sobre log2(conteo + 1), genes con >= MIN_CONTEOS en alguna de las dos."""
    genes = [g for g in a if g in b and (a[g] >= MIN_CONTEOS or b[g] >= MIN_CONTEOS)]
    return pearson([math.log2(a[g] + 1) for g in genes], [math.log2(b[g] + 1) for g in genes]), len(genes)


def cpm(c):
    tot = sum(c.values())
    return {g: v / tot * 1e6 for g, v in c.items()} if tot else {}


def clase_hebra(f):
    if f is None or isinstance(f, float) and math.isnan(f):
        return "sin dato"
    if 0.4 <= f <= 0.6:
        return "sin hebra"
    if f > 0.9:
        return "con hebra (> 0,9)"
    if f < 0.1:
        return "con hebra (< 0,1)"
    return "sin clasificar"


def pct(a, b):
    return 100.0 * a / b if b else float("nan")


def r3(x):
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else round(x, 3)


# ------------------------------------------------------------------ descarga
def descargar(verif, datos, clave_var_externo):
    from bioblend.galaxy import GalaxyInstance
    reg = json.loads((verif / "registros_galaxy.json").read_text(encoding="utf-8"))
    resumen = leer_tsv(verif / "resumen_por_muestra.tsv")
    jobs = dict(reg["jobs"])
    servidores = {"org": ("https://usegalaxy.org", os.environ.get("GALAXY_API_KEY"))}
    for ex in reg.get("externos", []):
        jobs.update(ex["jobs"])
        servidores[ex["alias"]] = (ex["url"], os.environ.get(clave_var_externo))
    gis = {}
    archivos = {"output_log": "star_log.txt", "reads_per_gene": "star_genecounts.tab",
                "output_short": "fc_conteos.tsv", "output_summary": "fc_resumen.tsv"}
    for fila in resumen:
        for col in ("star_a_usar", "fc_a_usar"):
            jid = fila.get(col)
            if not jid:
                continue
            alias = jid.split(":", 1)[0] if ":" in jid else "org"
            url, clave = servidores[alias]
            if not clave:
                sys.exit(f"Falta la clave de API para {url}.")
            gi = gis.setdefault(alias, GalaxyInstance(url, key=clave))
            carpeta = datos / f"{fila['rama']}_{fila['muestra']}"
            carpeta.mkdir(parents=True, exist_ok=True)
            for salida, nombre in archivos.items():
                o = (jobs[jid].get("outputs") or {}).get(salida)
                if o:
                    did = o["id"].split(":", 1)[1] if ":" in o["id"] else o["id"]
                    print(f"  {fila['rama']} {fila['muestra']}: {nombre} ({alias})")
                    gi.datasets.download_dataset(did, file_path=str(carpeta / nombre), use_default_filename=False)


def descargar_singleton(lista, verif, datos, clave_var_externo):
    """featureCounts con Singleton declarados en <lista>: resumen, conteos y parámetros;
    además, los parámetros del featureCounts de referencia (elegido por la verificación)."""
    from bioblend.galaxy import GalaxyInstance
    reg = json.loads((verif / "registros_galaxy.json").read_text(encoding="utf-8"))
    jobs = dict(reg["jobs"])
    for ex in reg.get("externos", []):
        jobs.update(ex["jobs"])
    ref = {(f["rama"], f["muestra"]): f.get("fc_a_usar") for f in leer_tsv(verif / "resumen_por_muestra.tsv")}
    servidores = {"org": ("https://usegalaxy.org", os.environ.get("GALAXY_API_KEY")),
                  "eu": ("https://usegalaxy.eu", os.environ.get(clave_var_externo))}
    for fila in leer_tsv(lista):
        url, clave = servidores[fila["servidor"]]
        if not clave:
            sys.exit(f"Falta la clave de API para {url}.")
        gi = GalaxyInstance(url, key=clave)
        j = gi.jobs.show_job(fila["job_id"], full_details=True)
        if j.get("state") != "ok":
            sys.exit(f"{fila['job_id']} ({fila['muestra']}): estado {j.get('state')}, no 'ok'.")
        carpeta = datos / f"{fila['rama']}_{fila['muestra']}"
        carpeta.mkdir(parents=True, exist_ok=True)
        guardado = {k: j.get(k) for k in ("id", "tool_id", "tool_version", "state", "create_time", "params", "inputs", "outputs")}
        guardado["servidor"], guardado["cambio_declarado"] = url, fila.get("cambio", "")
        (carpeta / "fc_singleton_job.json").write_text(json.dumps(guardado, indent=1), encoding="utf-8")
        jr = ref.get((fila["rama"], fila["muestra"]))
        if jr and jr in jobs:
            (carpeta / "fc_referencia_job.json").write_text(json.dumps(jobs[jr], indent=1), encoding="utf-8")
        else:
            print(f"  AVISO: sin featureCounts de referencia para {fila['rama']} {fila['muestra']}")
        for salida, nombre in (("output_summary", "fc_singleton_resumen.tsv"), ("output_short", "fc_singleton_conteos.tsv")):
            o = (j.get("outputs") or {}).get(salida)
            if not o:
                sys.exit(f"{fila['job_id']}: no tiene la salida {salida}")
            print(f"  {fila['rama']} {fila['muestra']}: {nombre} ({fila['servidor']})")
            gi.datasets.download_dataset(o["id"], file_path=str(carpeta / nombre), use_default_filename=False)


def diferencias_parametros(ruta_ref, ruta_nuevo):
    """Lista de parámetros distintos entre dos jobs guardados (misma limpieza que el verificador)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from verificar_galaxy_recortes import _parametros, _diferencias
    a = json.loads(Path(ruta_ref).read_text(encoding="utf-8"))
    b = json.loads(Path(ruta_nuevo).read_text(encoding="utf-8"))
    return _diferencias(_parametros(a), _parametros(b))


# ------------------------------------------------------------------ comparación
def comparar(datos, diseno, fastqc, salida):
    dis = {f["run"]: f for f in leer_tsv(diseno)}
    crudos_fq = {}
    if fastqc:
        for f in leer_tsv(fastqc):
            if f.get("lectura") == "R1":
                crudos_fq[f["run"]] = int(f["total_lecturas"])
    adapt = {}
    if fastqc:
        for f in leer_tsv(fastqc):
            adapt[f["run"]] = max(adapt.get(f["run"], 0.0), float(f["pct_adaptador_max"] or 0))

    comb = {}
    for carpeta in sorted(p for p in datos.iterdir() if p.is_dir()):
        m = re.fullmatch(r"(T0|T1|T4)_(ERR\d+)", carpeta.name)
        if not m:
            continue
        rama, muestra = m.groups()
        e = {"rama": rama, "muestra": muestra}
        if (carpeta / "star_log.txt").exists() and (carpeta / "star_genecounts.tab").exists():
            e["log"] = leer_log_star(carpeta / "star_log.txt")
            e["n"], e["genes"] = leer_genecounts(carpeta / "star_genecounts.tab")
        if (carpeta / "fc_conteos.tsv").exists() and (carpeta / "fc_resumen.tsv").exists():
            e["fc"] = leer_fc_conteos(carpeta / "fc_conteos.tsv")
            e["fc_res"] = leer_fc_resumen(carpeta / "fc_resumen.tsv")
        if (carpeta / "fc_singleton_resumen.tsv").exists():
            e["fcs_res"] = leer_fc_resumen(carpeta / "fc_singleton_resumen.tsv")
            if (carpeta / "fc_singleton_conteos.tsv").exists():
                e["fcs"] = leer_fc_conteos(carpeta / "fc_singleton_conteos.tsv")
            if (carpeta / "fc_referencia_job.json").exists() and (carpeta / "fc_singleton_job.json").exists():
                e["fcs_param"] = diferencias_parametros(carpeta / "fc_referencia_job.json", carpeta / "fc_singleton_job.json")
        comb[(rama, muestra)] = e
    muestras = sorted({k[1] for k in comb})
    if not muestras:
        sys.exit(f"No hay carpetas <rama>_<ERR> en {datos}")
    star = {k: v for k, v in comb.items() if "log" in v}

    # ---- métricas por combinación
    filas = []
    for m in muestras:
        crudos = crudos_fq.get(m)
        origen_crudos = "FastQC de la etapa 1" if crudos else ""
        if not crudos and ("T0", m) in star:
            crudos, origen_crudos = star[("T0", m)]["log"]["entrada"], "entrada de STAR en T0"
        for r in RAMAS:
            e = star.get((r, m))
            d = dis.get(m, {})
            fila = {"rama": r, "muestra": m, "paciente": d.get("paciente", ""), "condicion": d.get("condicion", ""),
                    "crudos": crudos or "", "origen_crudos": origen_crudos, "pct_adaptador_max_crudas": adapt.get(m, "")}
            if not e:
                fila["estado"] = "sin STAR"
                filas.append(fila)
                continue
            lg, n, genes = e["log"], e["n"], e["genes"]
            asign = sum(v[0] for v in genes.values())
            h1 = sum(v[1] for v in genes.values()); h2 = sum(v[2] for v in genes.values())
            frac = h2 / (h1 + h2) if (h1 + h2) else float("nan")
            fila.update({
                "estado": "ok",
                "control_crudos_T0": ("" if r != "T0" or not crudos_fq.get(m) else lg["entrada"] == crudos_fq[m]),
                "entrada_star": lg["entrada"],
                "pct_entrada": r3(pct(lg["entrada"], crudos)), "pct_perdido_recorte": r3(100 - pct(lg["entrada"], crudos)),
                "pct_unicas": r3(pct(lg["unicas"], crudos)), "pct_multimapeo": r3(pct(lg["multi"], crudos)),
                "pct_cortas": r3(pct(lg["cortas"], crudos)), "pct_otras_sin_mapear": r3(pct(lg["otras_sin_mapear"], crudos)),
                "pct_asignadas": r3(pct(asign, crudos)), "pct_sin_gen": r3(pct(n["N_noFeature"], crudos)),
                "pct_ambiguas": r3(pct(n["N_ambiguous"], crudos)),
                "frac_hebra2": r3(frac), "clase_hebra": clase_hebra(frac)})
            e["asignadas"] = asign
            e["pct_asig"] = pct(asign, crudos)
            e["pct_cortas"] = pct(lg["cortas"], crudos)
            if r != "T0" and ("T0", m) in star:
                rr, ng = r_conteos({g: v[0] for g, v in star[("T0", m)]["genes"].items()}, {g: v[0] for g, v in genes.items()})
                fila["r_vs_T0"], fila["genes_r_vs_T0"] = r3(rr), ng
                e["r_vs_T0"] = rr
            if "fc" in comb[(r, m)]:
                rr, ng = r_conteos({g: v[0] for g, v in genes.items()}, comb[(r, m)]["fc"])
                fa = comb[(r, m)]["fc_res"].get("Assigned", 0)
                sg = comb[(r, m)]["fc_res"].get("Unassigned_Singleton")
                fila.update({"pct_asignadas_fc": r3(pct(fa, crudos)), "dif_star_menos_fc": r3(pct(asign, crudos) - pct(fa, crudos)),
                             "r_star_vs_fc": r3(rr), "pct_singleton_fc": r3(pct(sg, crudos)) if sg is not None else ""})
            filas.append(fila)

    # ---- sensibilidad: featureCounts contando los pares Singleton (2026-11-21)
    sing = []
    for (r, m), e in sorted(comb.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        if "fcs_res" not in e:
            continue
        f = next((x for x in filas if x["rama"] == r and x["muestra"] == m), {})
        crudos = f.get("crudos") or None
        antes, ahora = e.get("fc_res"), e["fcs_res"]
        fila = {"rama": r, "muestra": m, "paciente": f.get("paciente", ""), "condicion": f.get("condicion", ""),
                "crudos": crudos or "", "pct_asignadas_star": f.get("pct_asignadas", ""),
                "pct_asignadas_fc_pares_completos": r3(pct(antes.get("Assigned", 0), crudos)) if antes and crudos else "",
                "pct_asignadas_fc_con_singleton": r3(pct(ahora.get("Assigned", 0), crudos)) if crudos else ""}
        if crudos and "pct_asig" in e:
            fila["dif_con_singleton_menos_star"] = r3(pct(ahora.get("Assigned", 0), crudos) - e["pct_asig"])
        for cat, corto in CATEGORIAS_FC:
            if antes and crudos:
                fila[f"pct_{corto}_antes"] = r3(pct(antes.get(cat, 0), crudos))
            if crudos:
                fila[f"pct_{corto}_ahora"] = r3(pct(ahora.get(cat, 0), crudos))
        fila["control_total_igual"] = (sum(antes.values()) == sum(ahora.values())) if antes else ""
        if "fcs" in e and "genes" in e:
            rr, ng = r_conteos({g: v[0] for g, v in e["genes"].items()}, e["fcs"])
            fila["r_star_vs_fc_con_singleton"], fila["genes_r"] = r3(rr), ng
        if "fcs_param" in e:
            d = e["fcs_param"]
            fila["parametros_distintos"] = "; ".join(d) if d else "ninguno"
            fila["solo_cambia_only_both_ends"] = len(d) == 1 and "only_both_ends" in d[0]
        else:
            fila["parametros_distintos"] = "sin datos de parámetros"
        sing.append(fila)

    # ---- regla
    def problema(a, b):
        """¿a tiene un problema claro frente a b? (dos criterios, en puntos sobre crudos)"""
        motivos = []
        if b["pct_asig"] - a["pct_asig"] >= UMBRAL_PUNTOS:
            motivos.append(f"asignadas {a['pct_asig']:.2f} % contra {b['pct_asig']:.2f} %")
        if a["pct_cortas"] - b["pct_cortas"] >= UMBRAL_PUNTOS:
            motivos.append(f"sin mapear por cortas {a['pct_cortas']:.2f} % contra {b['pct_cortas']:.2f} %")
        return motivos

    en_regla = [m for m in muestras if ("T0", m) in star and ("T1", m) in star]
    fuera = [m for m in muestras if m not in en_regla]
    prob_t0 = {m: problema(star[("T0", m)], star[("T1", m)]) for m in en_regla}
    prob_t0 = {m: v for m, v in prob_t0.items() if v}
    prob_t1 = {}
    if prob_t0:
        for m in en_regla:
            if ("T4", m) in star:
                p = problema(star[("T1", m)], star[("T4", m)])
                if p:
                    prob_t1[m] = p
        elegida = "T4" if prob_t1 else "T1"
    else:
        elegida = "T0"
    sin_t4 = [m for m in en_regla if ("T4", m) not in star]

    # ---- control de la regla y genes que más cambian
    control = {m: star[(elegida, m)].get("r_vs_T0") for m in en_regla if elegida != "T0" and (elegida, m) in star}
    comparada = elegida if elegida != "T0" else "T1"
    cambios = {}
    for m in muestras:
        if ("T0", m) in star and (comparada, m) in star:
            a = {g: v[0] for g, v in star[("T0", m)]["genes"].items()}
            b = {g: v[0] for g, v in star[(comparada, m)]["genes"].items()}
            ca, cb = cpm(a), cpm(b)
            for g in a:
                if g in b and (a[g] >= MIN_CONTEOS or b[g] >= MIN_CONTEOS):
                    cambios.setdefault(g, []).append(math.log2(cb[g] + 1) - math.log2(ca[g] + 1))
    top = sorted(({"gen": g, "mediana_log2_cambio": statistics.median(v), "muestras": len(v),
                   "min": min(v), "max": max(v)} for g, v in cambios.items()),
                 key=lambda x: -abs(x["mediana_log2_cambio"]))[:N_GENES_TOP]

    # ---- pares tumor/normal
    pares = []
    pac = {}
    for m in muestras:
        d = dis.get(m)
        if d:
            pac.setdefault(d["paciente"], {})[d["condicion"]] = m
    for p, cm in sorted(pac.items()):
        if not {"tumor", "normal"} <= set(cm):
            continue
        t, nn = cm["tumor"], cm["normal"]
        for r in RAMAS:
            if (r, t) not in star or (r, nn) not in star:
                pares.append({"paciente": p, "rama": r, "tumor": t, "normal": nn, "estado": "falta una muestra"})
                continue
            ft = next(f for f in filas if f["rama"] == r and f["muestra"] == t)
            fn = next(f for f in filas if f["rama"] == r and f["muestra"] == nn)
            fila = {"paciente": p, "rama": r, "tumor": t, "normal": nn, "estado": "ok",
                    "dif_pct_perdido_recorte_T_menos_N": r3(ft["pct_perdido_recorte"] - fn["pct_perdido_recorte"]),
                    "dif_pct_asignadas_T_menos_N": r3(ft["pct_asignadas"] - fn["pct_asignadas"])}
            if r != "T0" and ("T0", t) in star and ("T0", nn) in star:
                def lfc(rama):
                    ct = cpm({g: v[0] for g, v in star[(rama, t)]["genes"].items()})
                    cn = cpm({g: v[0] for g, v in star[(rama, nn)]["genes"].items()})
                    return ct, cn
                ct0, cn0 = lfc("T0"); ctx, cnx = lfc(r)
                g0t = star[("T0", t)]["genes"]; g0n = star[("T0", nn)]["genes"]
                genes = [g for g in g0t if g in g0n and g in ctx and g in cnx
                         and (g0t[g][0] >= MIN_CONTEOS or g0n[g][0] >= MIN_CONTEOS)]
                x = [math.log2(ct0[g] + 1) - math.log2(cn0[g] + 1) for g in genes]
                y = [math.log2(ctx[g] + 1) - math.log2(cnx[g] + 1) for g in genes]
                fila["r_log2FC_vs_T0"] = r3(pearson(x, y))
            pares.append(fila)

    # ---- escritura
    salida.mkdir(parents=True, exist_ok=True)
    def tsv(nombre, tabla):
        campos = list(dict.fromkeys(k for f in tabla for k in f))
        with open(salida / nombre, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=campos, delimiter="\t")
            w.writeheader(); w.writerows(tabla)
    tsv("metricas_por_combinacion.tsv", filas)
    tsv("pares_tumor_normal.tsv", pares)
    if sing:
        tsv("featurecounts_singleton.tsv", sing)
    tsv(f"genes_que_mas_cambian_{comparada}_vs_T0.tsv", [{k: r3(v) if isinstance(v, float) else v for k, v in t.items()} for t in top])

    inf = ["Comparación de recortes de Seo (regla aprobada el 2026-11-18; diseno_analisis.md §1)", "",
           f"Muestras: {len(muestras)} | combinaciones con STAR: {len(star)} de {len(muestras) * len(RAMAS)}",
           "Pares crudos: " + ", ".join(sorted({f['origen_crudos'] or 'sin dato' for f in filas})), ""]
    falt = [f"{r} {m}" for m in muestras for r in RAMAS if (r, m) not in star]
    inf.append("Combinaciones sin STAR: " + (", ".join(falt) if falt else "ninguna"))
    ctrl = [f for f in filas if f.get("control_crudos_T0") is False]
    inf.append("Control: entrada de STAR en T0 = pares crudos de FastQC: "
               + ("se cumple en todas las muestras con ambos datos" if not ctrl else
                  "NO se cumple en " + ", ".join(f["muestra"] for f in ctrl)))
    inf += ["", "Pérdida por etapa, % sobre pares crudos (crudos -> entrada a STAR -> mapeo único -> asignadas):",
            "rama  muestra     cond.   entrada  únicas  asignadas  multimapeo  cortas  sin gen  ambiguas  hebra2  clase"]
    for f in filas:
        if f.get("estado") == "ok":
            inf.append(f"{f['rama']:5} {f['muestra']:11} {f['condicion']:7} {f['pct_entrada']:>7} {f['pct_unicas']:>7} "
                       f"{f['pct_asignadas']:>10} {f['pct_multimapeo']:>11} {f['pct_cortas']:>7} {f['pct_sin_gen']:>8} "
                       f"{f['pct_ambiguas']:>9} {f['frac_hebra2']:>7}  {f['clase_hebra']}")
    inf += ["", "REGLA",
            f"Muestras en la regla (con T0 y T1): {len(en_regla)}" + (f"; fuera (se declaran): {', '.join(fuera)}" if fuera else ""),
            f"Paso 2. ¿T0 tiene un problema claro frente a T1 (>= {UMBRAL_PUNTOS:g} puntos)?"]
    inf += [f"  {m}: " + "; ".join(v) for m, v in prob_t0.items()] or ["  No, en ninguna muestra."]
    if prob_t0:
        inf.append(f"  ¿T1 tiene a su vez un problema claro frente a T4?")
        inf += [f"  {m}: " + "; ".join(v) for m, v in prob_t1.items()] or ["  No, en ninguna muestra."]
        if sin_t4:
            inf.append(f"  Sin T4 para comparar: {', '.join(sin_t4)}")
    inf.append(f"Configuración elegida: {elegida}")
    inf.append(f"Paso 3. Control: correlación de conteos con T0 (Pearson, log2(conteo + 1), genes >= {MIN_CONTEOS} conteos):")
    if elegida == "T0":
        inf.append("  No aplica (queda T0). Correlaciones de T1 y T4 contra T0, solo descriptivas:")
    else:
        bajos = [m for m, v in control.items() if v is None or v < UMBRAL_R]
        inf.append(f"  {elegida}: " + ("todas >= 0,99: el recorte no cambia los conteos." if not bajos else
                                       f"por debajo de 0,99 en {', '.join(bajos)}."))
    for f in filas:
        if f.get("r_vs_T0") not in (None, ""):
            inf.append(f"  {f['rama']} {f['muestra']}: r = {f['r_vs_T0']} ({f['genes_r_vs_T0']} genes)")
    inf += ["", "DESCRIPTIVOS (no entran en la regla)",
            "Diferencia tumor - normal dentro de cada par (puntos) y correlación del log2FC tumor/normal contra T0:"]
    for p in pares:
        if p["estado"] == "ok":
            inf.append(f"  {p['paciente']:8} {p['rama']}: pérdida en el recorte {p['dif_pct_perdido_recorte_T_menos_N']}, "
                       f"asignadas {p['dif_pct_asignadas_T_menos_N']}" + (f", r log2FC = {p['r_log2FC_vs_T0']}" if "r_log2FC_vs_T0" in p else ""))
        else:
            inf.append(f"  {p['paciente']:8} {p['rama']}: {p['estado']}")
    inf.append("STAR GeneCounts contra featureCounts (mismo BAM):")
    fc = [f for f in filas if "r_star_vs_fc" in f]
    inf += [f"  {f['rama']} {f['muestra']}: asignadas STAR {f['pct_asignadas']} %, featureCounts {f['pct_asignadas_fc']} %, "
            f"r = {f['r_star_vs_fc']}; Singleton (featureCounts) {f['pct_singleton_fc']} %" for f in fc] or ["  Sin salidas de featureCounts."]
    inf.append(f"Adaptadores en las lecturas crudas (máximo % acumulado, FastQC de la etapa 1): " +
               ", ".join(f"{m} {adapt[m]}" for m in muestras if m in adapt) if adapt else "Adaptadores: sin datos de FastQC.")
    inf.append(f"Genes que más cambian entre T0 y {comparada} (mediana del cambio en log2(CPM + 1); "
               f"tabla genes_que_mas_cambian_{comparada}_vs_T0.tsv):")
    inf += [f"  {t['gen']}: {t['mediana_log2_cambio']:.3f} ({t['muestras']} muestras)" for t in top[:10]]
    if sing:
        inf += ["", "SENSIBILIDAD: featureCounts contando también los pares Singleton (only_both_ends = false; tabla featurecounts_singleton.tsv)",
                "% asignadas sobre pares crudos: STAR | featureCounts solo pares completos | featureCounts con Singleton (diferencia con STAR)"]
        for x in sing:
            inf.append(f"  {x['rama']} {x['muestra']} ({x['condicion']}): {x['pct_asignadas_star']} | "
                       f"{x['pct_asignadas_fc_pares_completos']} | {x['pct_asignadas_fc_con_singleton']} "
                       f"({x.get('dif_con_singleton_menos_star', '')})")
        inf.append("Reparto del resumen de featureCounts, % de los pares crudos (antes -> ahora):")
        for x in sing:
            partes = [f"{corto} {x.get(f'pct_{corto}_antes', '')} -> {x.get(f'pct_{corto}_ahora', '')}" for _, corto in CATEGORIAS_FC]
            inf.append(f"  {x['muestra']}: " + "; ".join(partes))
        inf.append("Control: el total del resumen es el mismo antes y después: " +
                   ("se cumple en todas" if all(x["control_total_igual"] is True for x in sing) else
                    "NO se cumple en " + ", ".join(x["muestra"] for x in sing if x["control_total_igual"] is not True)))
        inf.append("Parámetros distintos del featureCounts de referencia (esperado: solo only_both_ends):")
        inf += [f"  {x['muestra']}: {x['parametros_distintos']}" for x in sing]
    inf += ["", "STAR no informa concordancia de pares ni Singleton; el Singleton sale del resumen de featureCounts.",
            f"Umbrales elegidos por nosotros: {UMBRAL_PUNTOS:g} puntos (regla) y {MIN_CONTEOS} conteos (correlaciones)."]
    (salida / "comparacion_recortes.txt").write_text("\n".join(str(x) for x in inf) + "\n", encoding="utf-8")
    return elegida


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--descargar", action="store_true")
    ap.add_argument("--descargar-singleton", metavar="LISTA", help="lista declarada de featureCounts con Singleton (TSV)")
    ap.add_argument("--verificacion", help="carpeta de salida de verificar_galaxy_recortes.py")
    ap.add_argument("--clave-var-externo", default="GALAXY_API_KEY_EU")
    ap.add_argument("--datos", required=True, help="carpeta con <rama>_<muestra>/ (salidas de Galaxy)")
    ap.add_argument("--diseno", default="datos/diseno/diseno_corridas_Seo.tsv")
    ap.add_argument("--fastqc", default="resultados/etapa1/metricas_fastqc.tsv")
    ap.add_argument("--salida")
    a = ap.parse_args()
    datos = Path(a.datos)
    if a.descargar_singleton:
        if not a.verificacion:
            sys.exit("Falta --verificacion (carpeta de salida de verificar_galaxy_recortes.py).")
        descargar_singleton(Path(a.descargar_singleton), Path(a.verificacion), datos, a.clave_var_externo)
        return
    if a.descargar:
        if not a.verificacion:
            sys.exit("Falta --verificacion (carpeta de salida de verificar_galaxy_recortes.py).")
        descargar(Path(a.verificacion), datos, a.clave_var_externo)
        return
    if not a.salida:
        sys.exit("Falta --salida.")
    if not datos.is_dir():
        sys.exit(f"No existe la carpeta de datos: {datos}")
    for ruta, nombre in ((a.diseno, "--diseno"), (a.fastqc, "--fastqc")):
        if ruta and not Path(ruta).exists():
            sys.exit(f"No existe {nombre}: {ruta}")
    elegida = comparar(datos, Path(a.diseno), Path(a.fastqc) if a.fastqc else None, Path(a.salida))
    print(f"Configuración elegida por la regla: {elegida}. Informe en {Path(a.salida) / 'comparacion_recortes.txt'}")


if __name__ == "__main__":
    main()

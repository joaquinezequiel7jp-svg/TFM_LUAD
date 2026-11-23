#!/usr/bin/env python3
"""
Plan de producción de Seo: qué corrida se procesa, en qué tanda y en qué servidor
(aprobado por el usuario el 2026-11-22; documentacion/diseno_analisis.md §1,
"Workflow de producción de Seo"). Las listas de cada tanda SALEN de este plan;
no se editan a mano.

Reglas (cada una con su registro):
  R1  Universo: las 164 corridas de datos/diseno/diseno_corridas_Seo.tsv. Los 77 pares
      se procesan; los 10 tumores sin normal van a la tanda final opcional (decisión E, 21/11).
  R2  Composición de las tandas: la registrada el 20/10 (datos/listas_corridas/), sin cambiar
      qué pares van juntos.
  R3  Corridas reusadas (decisión B, 21/11): las de la verificación de la comparación de
      recortes con T0 completo (resumen_por_muestra.tsv); tienen que formar pares completos.
      Salen de sus tandas; servidor = el del STAR elegido (par con servidores distintos:
      "mixto", aceptado el 22/11 para LC_C19).
  R4  LC_S1–LC_S5 (tumores sin FASTQ en ENA) salen con sus normales a una tanda propia,
      "lote_2011", que espera la prueba de descarga (22/11). Resultado de la prueba
      (--prueba-descarga, una fila por corrida intentada: corrida, resultado ok/falla):
        - baja la original -> se usa la original;
        - si no, baja la resubida (tabla de reemplazos) -> la resubida, si pasa el control de
          equivalencia (cambiado el 2026-11-22 al ver que ENA da 0 lecturas y 0 bases para
          las originales, que nunca procesó):
            (a) nombre: el archivo subido de la resubida contiene "<paciente>_cRNA" (tumor del
                paciente correcto; mismo patrón que verificó las otras 159 muestras);
            (b) tamaño en NCBI: pares y bases de la original en la ficha del SRA de NCBI
                (--ncbi) iguales a los de la resubida. Si NCBI no tiene contada la original,
                se usa con la sola evidencia del nombre y se declara;
                si la tiene y difiere, se detiene;
        - si no -> el tumor se excluye y su normal pasa a la tanda final opcional
          (como los tumores sin normal; decisión del 22/11).
  R5  Servidor: tandas enteras (tumor y normal de cada paciente juntos), alternando
      .org y .eu en el orden piloto, tanda_01 ... tanda_08, lote_2011, tanda_09_opcional
      (decisión A, 21/11). El informe muestra el balance serie x servidor.
  R6  Cantidad de referencia para comprobar después que cada descarga esté completa
      (cambiado el 2026-11-23, decisión D8: fasterq-dump baja de NCBI): pares de la ficha del
      SRA de NCBI (--ncbi) de la corrida a descargar; si NCBI no la tiene contada, los de ENA
      (--ena), declarado en la columna fuente_referencia. El informe lista las corridas en que
      ENA y NCBI difieren. --descargar-ena baja ENA (PRJEB2784 y las 5 resubidas) y, con
      --ncbi, la ficha de NCBI de las originales y resubidas del lote 2011 y, si se pasa
      --diseno, de las 164 corridas del diseño (datos/metadatos/ncbi_runinfo_Seo.tsv).

Modos:
  --descargar-ena   consulta la API de ENA y escribe datos/metadatos/ena_conteos_Seo.tsv, y la
                    API de NCBI (E-utilities) y escribe --ncbi (necesita internet; corre en la
                    computadora del usuario).
  (por defecto)     arma el plan sin conexión.

Uso (desde la carpeta TFM_LUAD):
  python scripts/armar_plan_produccion.py --descargar-ena --diseno datos/diseno/diseno_corridas_Seo.tsv \\
      --reemplazos datos/diseno/reemplazos_lote2011.tsv --ena datos/metadatos/ena_conteos_Seo.tsv \\
      --ncbi datos/metadatos/ncbi_runinfo_Seo.tsv
  python scripts/armar_plan_produccion.py --diseno datos/diseno/diseno_corridas_Seo.tsv \\
      --listas datos/listas_corridas --verificacion resultados/comparacion_recortes/verificacion \\
      --ena datos/metadatos/ena_conteos_Seo.tsv --reemplazos datos/diseno/reemplazos_lote2011.tsv \\
      --ncbi datos/metadatos/ncbi_runinfo_Seo.tsv --salida resultados/produccion_seo [--prueba-descarga resultados/produccion_seo/prueba_descarga_lote2011.tsv]
Salidas: plan_produccion.tsv (una fila por corrida), listas/<tanda>__<servidor>.txt
(solo corridas listas para lanzar) y plan_produccion.txt (informe).
Prueba: python scripts/pruebas/probar_armar_plan_produccion.py
"""
import argparse
import csv
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ORDEN_TANDAS = ["piloto"] + [f"tanda_0{i}" for i in range(1, 9)] + ["lote_2011", "tanda_09_opcional"]
SERVIDORES = ["org", "eu"]
CAMPOS_ENA = "run_accession,experiment_accession,read_count,base_count,fastq_ftp,fastq_bytes,submitted_ftp"
URL_NCBI_BUSCAR = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term={acc}[Accession]&retmode=json"
URL_NCBI_FICHA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={uid}&rettype=runinfo&retmode=text"
CAMPOS_NCBI = ["Run", "spots", "bases", "avgLength", "size_MB", "Experiment", "LibraryLayout", "ReleaseDate", "LoadDate"]
URL_ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={campos}&format=tsv"


def fallar(msg):
    sys.exit(f"ERROR: {msg}")


def leer_tsv(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def escribir_tsv(p, filas, campos=None):
    campos = campos or list(dict.fromkeys(k for f in filas for k in f))
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=campos, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(filas)


# ------------------------------------------------------------------ ENA
def _leer_url(abrir, url, intentos=3, espera=2.0):
    import time
    for k in range(intentos):
        try:
            with abrir(url) as resp:
                return resp.read().decode("utf-8")
        except OSError:
            if k == intentos - 1:
                raise
            time.sleep(espera)


def consultas_ncbi(reemplazos, diseno=None):
    """Qué accesiones consultar en NCBI: originales y resubidas del lote 2011 y, si se pasa el
    diseño, todas sus corridas (decisión D8, 23/11)."""
    out, vistas = [], set()
    for r in leer_tsv(reemplazos):
        for acc, papel in ((r["original"], "original"), (r["resubida"], "resubida")):
            out.append({"accesion": acc, "papel": papel, "paciente": r.get("paciente", "")})
            vistas.add(acc)
    for f in (leer_tsv(diseno) if diseno else []):
        if f["run"] not in vistas:
            out.append({"accesion": f["run"], "papel": "diseño", "paciente": f.get("paciente", "")})
            vistas.add(f["run"])
    return out


def descargar_ncbi(consultas, salida, abrir=urllib.request.urlopen, pausa=0.4):
    """Ficha del SRA de NCBI (runinfo) de cada accesión: esearch (accesión -> id) y efetch (ficha)."""
    import json
    import time
    filas = []
    for q in consultas:
        acc = q["accesion"]
        ids = json.loads(_leer_url(abrir, URL_NCBI_BUSCAR.format(acc=acc))).get("esearchresult", {}).get("idlist", [])
        time.sleep(pausa)   # NCBI pide no más de 3 consultas por segundo sin clave
        fila = dict(q, en_ncbi="no")
        if ids:
            texto = _leer_url(abrir, URL_NCBI_FICHA.format(uid=ids[0]))
            time.sleep(pausa)
            lineas = [l for l in texto.splitlines() if l.strip()]
            if len(lineas) >= 2 and lineas[0].startswith("Run,"):
                enc = lineas[0].split(",")
                for l in lineas[1:]:
                    v = dict(zip(enc, l.split(",")))
                    if v.get("Run") == acc:
                        fila.update({k: v.get(k, "") for k in CAMPOS_NCBI}, en_ncbi="si")
        filas.append(fila)
        print(f"  NCBI {acc} ({q['papel']}): " + (f"{fila.get('spots')} pares, {fila.get('bases')} bases"
                                                    if fila["en_ncbi"] == "si" else "sin ficha"))
    Path(salida).parent.mkdir(parents=True, exist_ok=True)
    escribir_tsv(salida, filas, ["accesion", "papel", "paciente", "en_ncbi"] + CAMPOS_NCBI)
    print(f"Listo: {salida} ({sum(f['en_ncbi'] == 'si' for f in filas)} de {len(filas)} con ficha)")


def descargar_ena(reemplazos, salida, abrir=urllib.request.urlopen):
    """PRJEB2784 completo + cada resubida declarada en la tabla de reemplazos."""
    filas = []
    for acc, fuente in [("PRJEB2784", "PRJEB2784")] + [(r["resubida"], "resubida") for r in leer_tsv(reemplazos)]:
        with abrir(URL_ENA.format(acc=acc, campos=CAMPOS_ENA)) as resp:
            texto = resp.read().decode("utf-8")
        lineas = [l for l in texto.splitlines() if l.strip()]
        if not lineas:
            fallar(f"ENA no devolvió nada para {acc}")
        enc = lineas[0].split("\t")
        nuevas = [dict(zip(enc, l.split("\t")), fuente=fuente) for l in lineas[1:]]
        if not nuevas:
            fallar(f"ENA no tiene corridas para {acc}")
        filas += nuevas
        print(f"  {acc}: {len(nuevas)} corrida(s)")
    Path(salida).parent.mkdir(parents=True, exist_ok=True)
    escribir_tsv(salida, filas, CAMPOS_ENA.split(",") + ["fuente"])
    print(f"Listo: {salida}")


# ------------------------------------------------------------------ plan
def equivalencia(orig, resub, paciente, e, n):
    """Control de equivalencia original -> resubida (R4). Devuelve (aceptada, motivo)."""
    nombre_ok = f"{paciente}_cRNA" in e.get(resub, {}).get("submitted_ftp", "")
    no, nr = n.get(orig, {}), n.get(resub, {})
    pares_r = nr.get("spots") or e.get(resub, {}).get("read_count", "")
    bases_r = nr.get("bases") or e.get(resub, {}).get("base_count", "")
    if no.get("en_ncbi") == "si" and no.get("spots") not in ("", "0") and no.get("bases") not in ("", "0"):
        tam = "igual" if (no["spots"] == pares_r and no["bases"] == bases_r) else "distinto"
    else:
        tam = "sin dato"
    if not nombre_ok:
        return False, f"el archivo subido de {resub} no dice {paciente}_cRNA"
    if tam == "distinto":
        return False, (f"tamaño distinto en NCBI: {orig} {no.get('spots')} pares / {no.get('bases')} bases contra "
                       f"{resub} {pares_r} / {bases_r}")
    if tam == "igual":
        return True, f"nombre {paciente}_cRNA y mismo tamaño en NCBI ({pares_r} pares, {bases_r} bases)"
    falta = ("no se consultó NCBI" if orig not in n else
             "NCBI no tiene ficha de la original" if no.get("en_ncbi") != "si" else "NCBI da 0 pares o 0 bases para la original")
    return True, f"solo por el nombre {paciente}_cRNA ({falta}; declarado)"


def armar(diseno, listas, verif, ena, reemplazos, prueba=None, ncbi=None):
    inf = []
    d = {f["run"]: f for f in diseno}
    # R2: composición registrada
    tanda_de = {}
    for nombre, runs in listas.items():
        for r in runs:
            if r not in d:
                fallar(f"la lista {nombre} tiene {r}, que no está en la tabla de diseño")
            if r in tanda_de:
                fallar(f"{r} está en dos listas: {tanda_de[r]} y {nombre}")
            tanda_de[r] = nombre
    faltan = set(d) - set(tanda_de)
    if faltan:
        fallar(f"corridas del diseño que no están en ninguna lista: {sorted(faltan)}")
    # R1: pareados en las tandas; sin par en la tanda final
    for r, f in d.items():
        if (f["pareado"] == "si") == (tanda_de[r] == "opcional_sin_par"):
            fallar(f"{r}: pareado = {f['pareado']} pero está en la lista {tanda_de[r]}")
    # R3: reusadas
    reus = {f["muestra"]: f.get("servidor_star", "") for f in verif if f["rama"] == "T0" and f["estado"] == "completo"}
    for r in reus:
        if r not in d:
            fallar(f"la verificación tiene {r}, que no está en la tabla de diseño")
    pac_reus = defaultdict(set)
    for r in reus:
        pac_reus[d[r]["paciente"]].add(d[r]["condicion"])
    incompletos = [p for p, c in pac_reus.items() if c != {"tumor", "normal"}]
    if incompletos:
        fallar(f"las corridas reusadas no forman pares completos: {sorted(incompletos)}")
    # R6: ENA
    e = {f["run_accession"]: f for f in ena}
    remp = {f["original"]: f["resubida"] for f in reemplazos}
    n = {f["accesion"]: f for f in (ncbi or [])}
    # R4: lote 2011
    lote_t = [r for r, f in d.items() if f["fastq_en_ENA"] == "no"]
    pac_lote = {d[r]["paciente"] for r in lote_t}
    if any(d[r]["condicion"] != "tumor" for r in lote_t):
        fallar("hay corridas sin FASTQ en ENA que no son tumores; la regla R4 no las prevé")
    sin_remp = [r for r in lote_t if r not in remp]
    if sin_remp:
        fallar(f"tumores sin FASTQ en ENA sin resubida declarada: {sin_remp}")
    res_prueba = {f["corrida"]: f["resultado"].strip().lower() for f in (prueba or [])}

    plan = []
    for r, f in d.items():
        fila = {"run": r, "paciente": f["paciente"], "condicion": f["condicion"], "serie": f["serie"],
                "pareado": f["pareado"], "tanda_20_10": tanda_de[r], "corrida_a_descargar": r,
                "origen": "produccion", "estado": "listo", "nota": ""}
        if r in reus:
            fila.update(origen="reusada", tanda="reusadas", estado="reusada (STAR de la comparación)",
                        servidor=reus[r] or "")
        elif f["paciente"] in pac_lote:
            fila["tanda"] = "lote_2011"
            if f["condicion"] == "tumor":
                rs = remp[r]
                if not res_prueba:
                    fila.update(estado="espera prueba de descarga", nota=f"resubida declarada: {rs}")
                elif res_prueba.get(r) == "ok":
                    fila["nota"] = "la original bajó en la prueba"
                elif res_prueba.get(rs) == "ok":
                    ok, motivo = equivalencia(r, rs, f["paciente"], e, n)
                    if not ok:
                        fallar(f"{r} -> {rs}: no pasa el control de equivalencia: {motivo}")
                    fila.update(corrida_a_descargar=rs, nota=f"reemplazada por la resubida {rs}: {motivo}")
                else:
                    fila.update(tanda="excluida", estado="excluido",
                                nota="no bajó ni la original ni la resubida (decisión del 22/11)")
        elif tanda_de[r] == "opcional_sin_par":
            fila.update(tanda="tanda_09_opcional", estado="opcional")
        else:
            fila["tanda"] = tanda_de[r]
        plan.append(fila)
    # normales del lote 2011 cuyo tumor quedó excluido -> tanda final opcional
    excluidos = {x["paciente"] for x in plan if x["estado"] == "excluido"}
    for x in plan:
        if x["paciente"] in excluidos and x["condicion"] == "normal":
            x.update(tanda="tanda_09_opcional", estado="opcional",
                     nota="su tumor quedó excluido; se usa como los tumores sin normal (decisión del 22/11)")
        if x["tanda"] == "lote_2011" and x["condicion"] == "normal" and not res_prueba:
            x.update(estado="espera prueba de descarga")
    # R5: servidor por tanda entera, alternando
    presentes = [t for t in ORDEN_TANDAS if any(x["tanda"] == t for x in plan)]
    serv_tanda = {t: SERVIDORES[i % 2] for i, t in enumerate(presentes)}
    for x in plan:
        if x["origen"] == "produccion" and x["tanda"] != "excluida":
            x["servidor"] = serv_tanda[x["tanda"]]
        elif x["tanda"] == "excluida":
            x["servidor"] = ""
    serv_pac = defaultdict(set)
    for x in plan:
        if x.get("servidor"):
            serv_pac[x["paciente"]].add(x["servidor"])
    for x in plan:
        x["servidor_par"] = "mixto" if len(serv_pac[x["paciente"]]) > 1 else x.get("servidor", "")
    # ENA por corrida (la que se descarga)
    for x in plan:
        en = e.get(x["corrida_a_descargar"], {})
        x["ena_read_count"], x["ena_base_count"] = en.get("read_count", ""), en.get("base_count", "")
        x["ena_fastq"] = "si" if en.get("fastq_ftp", "").strip() else ("no" if en else "sin dato")
        x["ena_fuente"] = en.get("fuente", "")
        nc = n.get(x["corrida_a_descargar"], {})
        x["ncbi_spots"] = nc.get("spots", "") if nc.get("en_ncbi") == "si" else ""
        x["ncbi_bases"] = nc.get("bases", "") if nc.get("en_ncbi") == "si" else ""
        if x["ncbi_spots"] not in ("", "0"):
            x["pares_referencia"], x["fuente_referencia"] = x["ncbi_spots"], "NCBI"
        elif x["ena_read_count"] not in ("", "0"):
            x["pares_referencia"], x["fuente_referencia"] = x["ena_read_count"], "ENA (sin ficha de NCBI)"
        else:
            x["pares_referencia"], x["fuente_referencia"] = "", "sin dato"
    orden = {t: i for i, t in enumerate(["reusadas"] + ORDEN_TANDAS + ["excluida"])}
    plan.sort(key=lambda x: (orden.get(x["tanda"], 99), x["paciente"], x["condicion"] != "tumor"))

    # ---- informe
    inf.append("Plan de producción de Seo (scripts/armar_plan_produccion.py)")
    inf.append(f"Corridas del diseño: {len(plan)} ({Counter(x['condicion'] for x in plan)['tumor']} tumores, "
               f"{Counter(x['condicion'] for x in plan)['normal']} normales).")
    inf.append("")
    inf.append("Por tanda (pares = pacientes con tumor y normal en la tanda):")
    for t in ["reusadas"] + presentes + (["excluida"] if excluidos else []):
        xs = [x for x in plan if x["tanda"] == t]
        pacs = defaultdict(set)
        for x in xs:
            pacs[x["paciente"]].add(x["condicion"])
        pares = sum(c == {"tumor", "normal"} for c in pacs.values())
        serie = Counter(x["serie"] for x in xs)
        estados = Counter(x["estado"] for x in xs)
        serv = serv_tanda.get(t, ", ".join(sorted({x.get("servidor", "") for x in xs if x.get("servidor")})) or "-")
        inf.append(f"  {t}: {len(xs)} corridas, {pares} pares, serie C {serie['C']} / S {serie['S']}, "
                   f"servidor {serv}; estado: {dict(estados)}")
    inf.append("")
    inf.append("Reusadas (R3; STAR de la comparación de recortes):")
    for p in sorted(pac_reus):
        xs = [x for x in plan if x["paciente"] == p]
        inf.append(f"  {p}: " + ", ".join(f"{x['run']} ({x['condicion']}, {x['servidor']})" for x in xs)
                   + (" -> servidor mixto (aceptado y declarado, 22/11)" if xs[0]["servidor_par"] == "mixto" else ""))
    inf.append("")
    inf.append("Balance de pares por serie y servidor (sin reusadas ni opcionales):")
    bal = Counter()
    for x in plan:
        if x["origen"] == "produccion" and x["estado"] in ("listo", "espera prueba de descarga") and x["condicion"] == "tumor":
            bal[(x["servidor"], x["serie"])] += 1
    for s in SERVIDORES:
        inf.append(f"  {s}: serie C {bal[(s, 'C')]}, serie S {bal[(s, 'S')]}")
    inf.append("")
    inf.append("Lote 2011 (R4): tumores sin FASTQ en ENA y su resubida declarada" +
               ("" if ncbi else " (sin ficha de NCBI: falta --ncbi)") + ":")
    for r in sorted(lote_t):
        rs = remp[r]
        eo, er = e.get(r, {}), e.get(rs, {})
        no, nr = n.get(r, {}), n.get(rs, {})
        arch = (er.get("submitted_ftp", "").split(";")[0].rsplit("/", 1)[-1]) or "sin dato"
        ok, motivo = equivalencia(r, rs, d[r]["paciente"], e, n)
        inf.append(f"  {d[r]['paciente']}:")
        inf.append(f"    original {r}: ENA {eo.get('read_count', 'sin dato')} pares, {eo.get('base_count', 'sin dato')} bases, "
                   f"FASTQ {'si' if eo.get('fastq_ftp', '').strip() else 'no'} | NCBI "
                   + (f"{no.get('spots')} pares, {no.get('bases')} bases" if no.get("en_ncbi") == "si" else "sin ficha"))
        inf.append(f"    resubida {rs}: ENA {er.get('read_count', 'sin dato')} pares, {er.get('base_count', 'sin dato')} bases, "
                   f"FASTQ {'si' if er.get('fastq_ftp', '').strip() else ('no' if er else 'sin dato')} | NCBI "
                   + (f"{nr.get('spots')} pares, {nr.get('bases')} bases" if nr.get("en_ncbi") == "si" else "sin ficha")
                   + f" | archivo subido: {arch}")
        inf.append(f"    control de equivalencia: {'pasa' if ok else 'NO pasa'} ({motivo})")
    inf.append("  Prueba de descarga: " + ("sin resultado todavía (la tanda lote_2011 espera)" if not res_prueba
                                          else "; ".join(f"{k} {v}" for k, v in sorted(res_prueba.items()))))
    inf.append("")
    activos = [x for x in plan if x["tanda"] != "excluida"]
    fuentes = Counter(x["fuente_referencia"] for x in activos)
    inf.append("Referencia de descarga completa (R6, D8 del 23/11: pares de NCBI; si no, de ENA): "
               + ", ".join(f"{k} {v}" for k, v in sorted(fuentes.items())) + f" (de {len(activos)} corridas)")
    sin_ref = [x["corrida_a_descargar"] for x in activos if not x["pares_referencia"]]
    inf.append("  Corridas sin cantidad de referencia (no se podrá comprobar la descarga): "
               + (", ".join(sin_ref) if sin_ref else "ninguna"))
    difs = [f"{x['corrida_a_descargar']} (ENA {x['ena_read_count']} pares / {x['ena_base_count']} bases; "
            f"NCBI {x['ncbi_spots']} / {x['ncbi_bases']})" for x in activos
            if x["ncbi_spots"] not in ("", "0") and x["ena_read_count"] not in ("", "0")
            and (x["ncbi_spots"] != x["ena_read_count"] or x["ncbi_bases"] != x["ena_base_count"])]
    inf.append("  Corridas en que ENA y NCBI difieren: " + (", ".join(difs) if difs else "ninguna"))
    return plan, inf


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--descargar-ena", action="store_true")
    ap.add_argument("--diseno")
    ap.add_argument("--listas")
    ap.add_argument("--verificacion")
    ap.add_argument("--ena", required=True)
    ap.add_argument("--reemplazos", required=True)
    ap.add_argument("--prueba-descarga")
    ap.add_argument("--ncbi", help="ficha del SRA de NCBI (TSV): lote 2011 y, con --diseno al descargar, las 164 corridas")
    ap.add_argument("--salida")
    a = ap.parse_args(argv)
    if a.descargar_ena:
        descargar_ena(a.reemplazos, a.ena)
        if a.ncbi:
            descargar_ncbi(consultas_ncbi(a.reemplazos, a.diseno), a.ncbi)
        return
    for nombre in ("diseno", "listas", "verificacion", "salida"):
        if not getattr(a, nombre):
            fallar(f"falta --{nombre}")
    for p in (a.diseno, a.ena, a.reemplazos, Path(a.verificacion) / "resumen_por_muestra.tsv"):
        if not Path(p).exists():
            fallar(f"no existe {p}")
    listas = {}
    for p in sorted(Path(a.listas).glob("*.txt")):
        if p.stem in ("etapa1_ampliada",):
            continue
        listas[p.stem] = [l.strip() for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]
    plan, inf = armar(leer_tsv(a.diseno), listas, leer_tsv(Path(a.verificacion) / "resumen_por_muestra.tsv"),
                      leer_tsv(a.ena), leer_tsv(a.reemplazos), leer_tsv(a.prueba_descarga) if a.prueba_descarga else None,
                      leer_tsv(a.ncbi) if a.ncbi and Path(a.ncbi).exists() else None)
    sal = Path(a.salida)
    (sal / "listas").mkdir(parents=True, exist_ok=True)
    escribir_tsv(sal / "plan_produccion.tsv", plan,
                 ["run", "corrida_a_descargar", "paciente", "condicion", "serie", "pareado", "tanda_20_10", "tanda",
                  "servidor", "servidor_par", "origen", "estado", "ena_read_count", "ena_base_count", "ena_fastq",
                  "ena_fuente", "ncbi_spots", "ncbi_bases", "pares_referencia", "fuente_referencia", "nota"])
    listas_escritas = []
    for t in ORDEN_TANDAS:
        xs = [x for x in plan if x["tanda"] == t and x["estado"] in ("listo", "opcional")]
        if xs:
            nombre = f"{t}__{xs[0]['servidor']}.txt"
            (sal / "listas" / nombre).write_text("".join(x["corrida_a_descargar"] + "\n" for x in xs), encoding="utf-8")
            listas_escritas.append(f"{nombre} ({len(xs)})")
    inf += ["", "Listas escritas (solo corridas listas para lanzar u opcionales): " + ", ".join(listas_escritas)]
    (sal / "plan_produccion.txt").write_text("\n".join(inf) + "\n", encoding="utf-8")
    print(f"Listo: {sal / 'plan_produccion.tsv'}, {len(listas_escritas)} listas; informe en {sal / 'plan_produccion.txt'}")


if __name__ == "__main__":
    main()

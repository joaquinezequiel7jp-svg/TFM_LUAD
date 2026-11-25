#!/usr/bin/env python3
"""
Importa los workflows de producción de Seo en usegalaxy.org y usegalaxy.eu y controla
que la copia que guardó cada servidor sea la del repositorio (aprobado por el usuario
el 2026-11-22; documentacion/diseno_analisis.md §1, "Workflow de producción de Seo").

Por qué hace falta el control: al importar, Galaxy no guarda el .ga tal cual; lo vuelve a
leer contra las herramientas instaladas en ese servidor y puede (1) completar parámetros
que el archivo no trae con sus valores por defecto, (2) descartar sin avisar una salida
marcada cuyo nombre no existe en la herramienta, (3) usar otra versión de una herramienta.
Lo que corre es la copia del servidor; este script la baja (API) y la compara paso por paso
con el .ga del repositorio, que es lo que se documenta.

Antes de conectarse comprueba que todos los uuid del .ga (workflow, pasos, salidas
marcadas) sean de versión 4 y no se repitan: Galaxy rechaza los demás ("Invalid step
UUID4", 22/11).

Modos:
  --importar   importa cada .ga en cada servidor, registra el id en --registro y controla.
  (por defecto) solo controla: toma el último id registrado para ese workflow y servidor.

Qué compara, paso por paso (los pasos se emparejan por etiqueta):
  - herramienta y versión: deben ser iguales                          -> si no, NO COINCIDE
  - parámetros (tool_state, sin __page__, __rerun_remap_job_id__, chromInfo, __input_ext):
      valor distinto o parámetro que falta en el servidor             -> NO COINCIDE
      parámetro que el servidor agregó con su valor por defecto       -> se informa ("completado")
  - conexiones (paso de origen por etiqueta + salida)                 -> si difieren, NO COINCIDE
  - salidas marcadas (salida + etiqueta)                              -> si falta alguna, NO COINCIDE
  Además compara entre sí las copias de .org y .eu (mismos criterios).
  Los parámetros "completados" se comprueban después en cada trabajo (verificador de Galaxy).

Claves de API: en variables del entorno de conda tfm_luad (GALAXY_API_KEY para .org,
GALAXY_API_KEY_EU para .eu), nunca en archivos.

Conexión (P1 y P2, aprobados el 24/11 después de que el piloto quedara colgado esperando una
respuesta de usegalaxy.org que nunca llegó; BioBlend 1.9.0 no pone plazo por defecto):
  - plazo máximo: un pedido que pasa PLAZO_S segundos sin recibir ningún dato da error
    (atributo timeout de GalaxyClient, que usan GET y POST). Una descarga larga que sigue
    recibiendo datos no se corta.
  - reintentos solo en consultas (GET, que no crean nada): plazo vencido, conexión cortada o
    error del servidor (código >= 500) se reintentan hasta INTENTOS_GET veces en total, con
    ESPERA_GET_S segundos entre intentos, avisando en pantalla. Un 404 no se reintenta.
    Los pedidos que crean o borran algo (POST, DELETE) nunca se reintentan solos.

Uso (desde la carpeta TFM_LUAD):
  python scripts/importar_workflows.py --importar \\
      --ga galaxy/workflows/LUAD_Seo_produccion_v1.ga galaxy/workflows/LUAD_Seo_produccion_desde_BAM_v1.ga \\
      --registro galaxy/workflows_importados.tsv --informe resultados/produccion_seo/control_importacion.txt
Prueba: python scripts/pruebas/probar_importar_workflows.py
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
import sys
import time
import uuid
from pathlib import Path

SERVIDORES = {"org": ("https://usegalaxy.org", "GALAXY_API_KEY"),
              "eu": ("https://usegalaxy.eu", "GALAXY_API_KEY_EU")}
IGNORAR = {"__page__", "__rerun_remap_job_id__", "chromInfo", "__input_ext"}
CAMPOS_REGISTRO = ["servidor", "workflow", "workflow_id", "importado", "sha256_ga"]
PLAZO_S = 300        # P1 (24/11): segundos sin recibir datos antes de dar por vencido un pedido
INTENTOS_GET = 4     # P2 (24/11): intentos en total de cada consulta (GET)
ESPERA_GET_S = 60    # P2: segundos entre intentos


def fallar(msg):
    sys.exit(f"ERROR: {msg}")


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def estado(paso):
    e = paso.get("tool_state") or {}
    e = json.loads(e) if isinstance(e, str) else dict(e)
    return {k: v for k, v in e.items() if k not in IGNORAR}


def marcador(v):
    """Las entradas conectadas aparecen como {"__class__": "ConnectedValue"} o RuntimeValue: equivalentes."""
    return isinstance(v, dict) and v.get("__class__") in ("ConnectedValue", "RuntimeValue")


def comparar_estado(a, b, ruta=()):
    """Devuelve (distintos, faltan_en_b, agregados_en_b) como listas de rutas con valores."""
    dist, falt, agre = [], [], []
    if marcador(a) and marcador(b):
        return dist, falt, agre
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            r = ruta + (k,)
            if k not in b:
                falt.append((".".join(r), a[k]))
            elif k not in a:
                agre.append((".".join(r), b[k]))
            else:
                d, f, g = comparar_estado(a[k], b[k], r)
                dist += d; falt += f; agre += g
        return dist, falt, agre
    if a != b:
        dist.append((".".join(ruta), a, b))
    return dist, falt, agre


def conexiones(wf, paso):
    etq = {str(s["id"]): s.get("label") for s in wf["steps"].values()}
    out = set()
    for entrada, lista in (paso.get("input_connections") or {}).items():
        for c in (lista if isinstance(lista, list) else [lista]):
            out.add((entrada, etq.get(str(c["id"])), c["output_name"]))
    return out


def salidas(paso):
    return {(o["output_name"], o.get("label")) for o in paso.get("workflow_outputs") or []}


def comparar_workflows(ref, otro, nombre_otro):
    """Compara 'otro' contra 'ref'. Devuelve (coincide, líneas de informe)."""
    lin, ok = [], True
    pr = {s.get("label"): s for s in ref["steps"].values()}
    po = {s.get("label"): s for s in otro["steps"].values()}
    if set(pr) != set(po):
        ok = False
        lin.append(f"    pasos distintos: faltan {sorted(set(pr) - set(po), key=str)}, sobran {sorted(set(po) - set(pr), key=str)}")
    for etq in [e for e in pr if e in po]:
        a, b = pr[etq], po[etq]
        prob = []
        if (a.get("tool_id"), a.get("tool_version")) != (b.get("tool_id"), b.get("tool_version")):
            prob.append(f"herramienta {a.get('tool_id')} {a.get('tool_version')} -> {b.get('tool_id')} {b.get('tool_version')}")
        if a.get("type") == "tool":
            dist, falt, agre = comparar_estado(estado(a), estado(b))
            prob += [f"parámetro {r}: {x!r} -> {y!r}" for r, x, y in dist]
            prob += [f"parámetro {r} falta en {nombre_otro}" for r, _ in falt]
            if agre:
                lin.append(f"    {etq}: completado por {nombre_otro} (valor por defecto del servidor): "
                           + "; ".join(f"{r} = {v!r}" for r, v in agre))
        if conexiones(ref, a) != conexiones(otro, b):
            prob.append(f"conexiones {sorted(conexiones(ref, a))} -> {sorted(conexiones(otro, b))}")
        faltan = salidas(a) - salidas(b)
        if faltan:
            prob.append(f"salidas marcadas que faltan en {nombre_otro}: {sorted(faltan)}")
        if prob:
            ok = False
            lin += [f"    {etq}: {p}" for p in prob]
    lin.insert(0, f"  {nombre_otro}: " + ("COINCIDE" if ok else "NO COINCIDE"))
    return ok, lin


def uuids_invalidos(ga):
    """Uuid que Galaxy rechazaría: no son de versión 4 o están repetidos."""
    todos = [("workflow", ga.get("uuid"))]
    for s in ga["steps"].values():
        todos.append((f"paso {s.get('label')}", s.get("uuid")))
        todos += [(f"salida {o.get('label')}", o.get("uuid")) for o in s.get("workflow_outputs") or []]
    malos = []
    for donde, u in todos:
        if u is None:
            continue
        try:
            ok = uuid.UUID(str(u)).version == 4
        except ValueError:
            ok = False
        if not ok:
            malos.append(f"{donde}: {u} (no es versión 4)")
    vistos = [u for _, u in todos if u is not None]
    malos += [f"repetido: {u}" for u in sorted({u for u in vistos if vistos.count(u) > 1})]
    return malos


def leer_registro(p):
    if not Path(p).exists():
        return []
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def anotar_registro(p, fila):
    nuevo = not Path(p).exists()
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CAMPOS_REGISTRO, delimiter="\t", lineterminator="\n")
        if nuevo:
            w.writeheader()
        w.writerow(fila)


def con_reintentos(get, intentos=INTENTOS_GET, espera=ESPERA_GET_S, dormir=None, avisar=None):
    """P2: envuelve make_get_request (solo consultas GET, que no crean nada). Reintenta ante plazo
    vencido, conexión cortada o error del servidor (>= 500); en el último intento devuelve la
    respuesta o deja pasar el error. Un 404 u otro 4xx se devuelve enseguida: repetir no lo arregla."""
    import requests
    pasajeros = (requests.exceptions.Timeout, requests.exceptions.ConnectionError,
                 requests.exceptions.ChunkedEncodingError)
    avisar = avisar or (lambda m: print(m, flush=True))
    dormir = dormir or time.sleep

    def get_con_reintentos(url, **kw):
        for i in range(1, intentos + 1):
            try:
                r = get(url, **kw)
            except pasajeros as e:
                if i == intentos:
                    raise
                motivo = type(e).__name__
            else:
                if r.status_code < 500 or i == intentos:
                    return r
                motivo = f"error {r.status_code} del servidor"
            avisar(f"  aviso {datetime.datetime.now():%H:%M}: consulta a Galaxy sin respuesta válida ({motivo}); "
                   f"intento {i + 1} de {intentos} en {espera} s")
            dormir(espera)
    return get_con_reintentos


def conectar(servidor):
    from bioblend.galaxy import GalaxyInstance
    url, var = SERVIDORES[servidor]
    clave = os.environ.get(var)
    if not clave:
        fallar(f"falta la variable {var} con la clave de API de {url}")
    gi = GalaxyInstance(url, key=clave)
    if not hasattr(gi, "timeout"):          # comprobado en BioBlend 1.9.0 (24/11)
        fallar("esta versión de BioBlend no tiene el atributo 'timeout': no se trabaja sin plazo máximo (P1)")
    gi.timeout = PLAZO_S                                    # P1
    gi.make_get_request = con_reintentos(gi.make_get_request)   # P2 (el reintento propio de BioBlend queda en 1)
    return gi


def correr(ga_paths, servidores, registro, informe, importar, conectar_fn=conectar):
    gas = {}
    for p in ga_paths:
        if not Path(p).exists():
            fallar(f"no existe {p}")
        gas[p] = json.loads(Path(p).read_text(encoding="utf-8"))
        malos = uuids_invalidos(gas[p])
        if malos:
            fallar(f"{p}: uuid que Galaxy rechaza: " + "; ".join(malos[:5]) + " (volver a generar el .ga)")
    if not importar:   # antes de conectar: cada workflow tiene que figurar importado en cada servidor
        reg = leer_registro(registro)
        for ga in gas.values():
            for s in servidores:
                if not any(f["servidor"] == s and f["workflow"] == ga["name"] for f in reg):
                    fallar(f"{ga['name']} no figura importado en {s} en {registro}; usar --importar")
    inf = [f"Control de importación de workflows ({datetime.datetime.now():%Y-%m-%d %H:%M})", ""]
    todo_ok = True
    for p, ga in gas.items():
        nombre, huella = ga["name"], sha256(p)
        inf.append(f"{nombre} ({Path(p).name}, sha256 {huella[:12]}):")
        copias = {}
        for s in servidores:
            gi = conectar_fn(s)
            if importar:
                wid = gi.workflows.import_workflow_dict(ga)["id"]
                anotar_registro(registro, {"servidor": s, "workflow": nombre, "workflow_id": wid,
                                           "importado": f"{datetime.datetime.now():%Y-%m-%d %H:%M}", "sha256_ga": huella})
                inf.append(f"  importado en {s}: id {wid}")
            else:
                filas = [f for f in leer_registro(registro) if f["servidor"] == s and f["workflow"] == nombre]
                if not filas:
                    fallar(f"{nombre} no figura importado en {s} en {registro}; usar --importar")
                wid = filas[-1]["workflow_id"]
                if filas[-1]["sha256_ga"] != huella:
                    todo_ok = False
                    inf.append(f"  AVISO: el .ga cambió desde que se importó en {s} (sha256 distinto): hay que volver a importar")
            copias[s] = gi.workflows.export_workflow_dict(wid)
            ok, lin = comparar_workflows(ga, copias[s], f"{s} (id {wid})")
            todo_ok &= ok
            inf += lin
        if len(copias) == 2:
            ok, lin = comparar_workflows(copias[servidores[0]], copias[servidores[1]], f"{servidores[1]} contra {servidores[0]}")
            todo_ok &= ok
            inf += [l.replace("COINCIDE", "COINCIDE (copias de los dos servidores)", 1) if i == 0 else l
                    for i, l in enumerate(lin)]
        inf.append("")
    inf.append("RESULTADO: " + ("todas las copias coinciden con el repositorio" if todo_ok
                                else "HAY DIFERENCIAS: no lanzar la producción hasta resolverlas"))
    Path(informe).parent.mkdir(parents=True, exist_ok=True)
    with open(informe, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(inf) + "\n")
    print("\n".join(inf))
    return todo_ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ga", nargs="+", required=True)
    ap.add_argument("--servidores", nargs="+", default=["org", "eu"], choices=list(SERVIDORES))
    ap.add_argument("--registro", required=True)
    ap.add_argument("--informe", required=True)
    ap.add_argument("--importar", action="store_true")
    a = ap.parse_args(argv)
    ok = correr(a.ga, a.servidores, a.registro, a.informe, a.importar)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

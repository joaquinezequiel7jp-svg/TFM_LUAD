#!/usr/bin/env python3
"""
Prueba de scripts/importar_workflows.py con un Galaxy simulado (sin conexión).
Usa los workflows reales generados por armar_workflow_produccion.py (se generan en una
carpeta temporal a partir de los .ga del repositorio).

Escenario A  los dos servidores guardan la copia con cambios inocuos: conexiones como
             diccionario en vez de lista, ConnectedValue -> RuntimeValue y un parámetro
             agregado con su valor por defecto en flagstat -> COINCIDE en todo; el agregado
             figura como "completado"; el registro tiene 4 filas (2 workflows x 2 servidores).
Escenario B  .org descarta la salida marcada de flagstat (nombre de salida inexistente)
             -> NO COINCIDE, nombrando la salida.
Escenario C  .eu usa otra versión de featureCounts -> NO COINCIDE (contra el repositorio y
             contra la copia de .org).
Escenario D  .eu cambia only_both_ends a true -> NO COINCIDE, nombrando el parámetro.
Escenario E  solo control, con el registro de A -> COINCIDE; si el .ga cambió desde que se
             importó -> aviso y resultado con diferencias.
Escenario F  solo control sin registro -> se detiene.
Escenario G  .ga con un uuid de versión 5 (el error real del 22/11) -> se detiene antes
             de conectarse, nombrando el paso; sin registro.
Escenario H  (24/11, P1 y P2) reintentos de consultas con un GET simulado: plazo vencido dos veces
             y después bien -> devuelve la respuesta con 2 avisos; 4 plazos vencidos -> deja pasar
             el error después del 4.º intento; 503 y después bien -> sigue; 404 -> sin reintento;
             503 cuatro veces -> devuelve el 503 en el último intento; conexión cortada -> reintenta;
             los argumentos llegan iguales a cada intento.
Escenario I  (24/11, P1 y P2, necesita BioBlend: se saltea si no está) conectar() con la BioBlend
             instalada y requests simulado (sin red, con una clave de prueba): plazo de 300 s en el
             atributo y en cada pedido; una consulta de historia que nunca responde se intenta 4
             veces y termina en error (antes quedaba colgada); un POST que vence se intenta una sola
             vez (nunca se reintenta lo que crea algo).

Uso (desde la carpeta TFM_LUAD): python scripts/pruebas/probar_importar_workflows.py
"""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(RAIZ / "scripts"))
import importar_workflows as iw  # noqa: E402

n_ok = n_falla = 0


def comprobar(desc, cond, detalle=""):
    global n_ok, n_falla
    if cond:
        n_ok += 1
        print(f"  OK    {desc}")
    else:
        n_falla += 1
        print(f"  FALLA {desc}" + (f"\n        {str(detalle)[:700]}" if detalle else ""))


def inocuo(wf):
    """Lo que Galaxy suele cambiar sin que importe."""
    w = copy.deepcopy(wf)
    for s in w["steps"].values():
        s["input_connections"] = {k: (v[0] if isinstance(v, list) and len(v) == 1 else v)
                                  for k, v in (s.get("input_connections") or {}).items()}
        if s.get("type") == "tool":
            e = json.loads(s["tool_state"])
            for k, v in list(e.items()):
                if isinstance(v, dict) and v.get("__class__") == "ConnectedValue":
                    e[k] = {"__class__": "RuntimeValue"}
            if s.get("label") == "flagstat":
                e["addthreads"] = "1"
            s["tool_state"] = json.dumps(e)
    return w


def paso(wf, etq):
    return next(s for s in wf["steps"].values() if s.get("label") == etq)


class Galaxy:
    def __init__(self, servidor, cambio):
        self.servidor, self.cambio, self.guardados = servidor, cambio, {}
        self.workflows = self

    def import_workflow_dict(self, ga):
        wid = f"{self.servidor}-{len(self.guardados) + 1}"
        self.guardados[wid] = self.cambio(self.servidor, ga)
        return {"id": wid}

    def export_workflow_dict(self, wid):
        return copy.deepcopy(self.guardados[wid])


def con_cambio(cambio):
    instancias = {}

    def conectar(s):
        instancias.setdefault(s, Galaxy(s, cambio))
        return instancias[s]
    return conectar, instancias


class RespuestaSimulada:
    def __init__(self, codigo):
        self.status_code = codigo


def get_simulado(secuencia):
    """Devuelve un GET que, en cada llamada, lanza la excepción o devuelve la respuesta que sigue."""
    llamadas = []

    def get(url, **kw):
        llamadas.append((url, kw))
        x = secuencia[min(len(llamadas), len(secuencia)) - 1]
        if isinstance(x, Exception):
            raise x
        return RespuestaSimulada(x)
    return get, llamadas


def probar_conexion():
    import requests
    vence = requests.exceptions.ReadTimeout("Read timed out. (read timeout=300)")
    print("\nEscenario H: reintentos de consultas (P2)")

    def envolver(secuencia):
        get, llamadas = get_simulado(secuencia)
        avisos, esperas = [], []
        return iw.con_reintentos(get, dormir=esperas.append, avisar=avisos.append), llamadas, avisos, esperas

    f, ll, av, es = envolver([vence, vence, 200])
    r = f("https://x/api/histories/1", params={"keys": "id"}, stream=False)
    comprobar("plazo vencido 2 veces y después bien: devuelve la respuesta, 3 intentos, 2 avisos, esperas de 60 s",
              r.status_code == 200 and len(ll) == 3 and len(av) == 2 and es == [60, 60] and "ReadTimeout" in av[0]
              and "intento 2 de 4" in av[0], av)
    comprobar("los argumentos llegan iguales a cada intento",
              all(x == ("https://x/api/histories/1", {"params": {"keys": "id"}, "stream": False}) for x in ll), ll)
    f, ll, av, es = envolver([vence] * 4)
    try:
        f("https://x/api/histories/1")
        paso = False
    except requests.exceptions.ReadTimeout:
        paso = True
    comprobar("4 plazos vencidos: después del 4.º intento deja pasar el error (el script se detiene)",
              paso and len(ll) == 4 and len(av) == 3, (len(ll), av))
    f, ll, av, es = envolver([503, 200])
    comprobar("503 y después bien: sigue", f("u").status_code == 200 and len(ll) == 2 and "error 503" in av[0], av)
    f, ll, av, es = envolver([404])
    comprobar("404: se devuelve enseguida, sin reintento ni aviso", f("u").status_code == 404 and len(ll) == 1 and not av)
    f, ll, av, es = envolver([503] * 4)
    comprobar("503 cuatro veces: devuelve el 503 en el 4.º intento (BioBlend lo convierte en error)",
              f("u").status_code == 503 and len(ll) == 4 and len(av) == 3)
    f, ll, av, es = envolver([requests.exceptions.ConnectionError("cortada"), 200])
    comprobar("conexión cortada y después bien: reintenta", f("u").status_code == 200 and len(ll) == 2)

    print("\nEscenario I: conectar() con la BioBlend instalada (P1 y P2)")
    try:
        import bioblend
    except ImportError:
        print("  (BioBlend no está instalada aquí: escenario salteado; correr esta prueba en el entorno tfm_luad)")
        return
    import os
    var = iw.SERVIDORES["org"][1]
    antes = os.environ.get(var)
    get_orig, post_orig, sleep_orig = requests.get, requests.post, iw.time.sleep
    try:
        os.environ[var] = "clave-de-prueba"          # no se usa la clave real; no hay pedidos a la red
        iw.time.sleep = lambda s: None
        gets, posts = [], []

        def get_colgado(url, **kw):
            gets.append(kw.get("timeout"))
            raise requests.exceptions.ReadTimeout("Read timed out. (read timeout=300)")

        def post_colgado(url, **kw):
            posts.append(kw.get("timeout"))
            raise requests.exceptions.ReadTimeout("Read timed out. (read timeout=300)")
        requests.get, requests.post = get_colgado, post_colgado
        gi = iw.conectar("org")
        comprobar(f"BioBlend {bioblend.__version__}: plazo de {iw.PLAZO_S} s y reintento propio de BioBlend en 1",
                  gi.timeout == 300 and getattr(gi, "max_get_attempts", getattr(gi, "_max_get_attempts", None)) == 1,
                  gi.timeout)
        try:
            gi.histories.show_history("h1", keys=["id", "preferred_object_store_id"])
            termina = False
        except requests.exceptions.ReadTimeout:
            termina = True
        comprobar("la consulta que se colgó el 24/11 ahora se intenta 4 veces con plazo de 300 s y termina en error",
                  termina and gets == [300] * 4, gets)
        try:
            gi.make_post_request(f"{gi.url}/workflows/w1/invocations", payload={"x": 1})
            termina = False
        except requests.exceptions.ReadTimeout:
            termina = True
        comprobar("un POST (crea algo) que vence se intenta una sola vez, con plazo de 300 s",
                  termina and posts == [300], posts)
    finally:
        requests.get, requests.post, iw.time.sleep = get_orig, post_orig, sleep_orig
        if antes is None:
            os.environ.pop(var, None)
        else:
            os.environ[var] = antes


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        r = subprocess.run([sys.executable, str(RAIZ / "scripts" / "armar_workflow_produccion.py"),
                            "--v2", str(RAIZ / "galaxy" / "workflows" / "LUAD_Seo_RNAseq_conteos_v2.ga"),
                            "--comparacion", str(RAIZ / "galaxy" / "workflows" / "LUAD_Seo_comparacion_recortes_v1.ga"),
                            "--salida", str(tmp / "wf")], capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stderr)
            sys.exit("no se pudieron generar los workflows de prueba")
        gas = [str(tmp / "wf" / "LUAD_Seo_produccion_v1.ga"), str(tmp / "wf" / "LUAD_Seo_produccion_desde_BAM_v1.ga")]

        print("Escenario A: copias con cambios inocuos")
        con, inst = con_cambio(lambda s, ga: inocuo(ga))
        ok = iw.correr(gas, ["org", "eu"], tmp / "A.tsv", tmp / "A.txt", True, conectar_fn=con)
        txt = (tmp / "A.txt").read_text(encoding="utf-8")
        comprobar("COINCIDE en todo (repositorio y entre servidores)", ok and "NO COINCIDE" not in txt, txt[:1200])
        comprobar("el parámetro agregado figura como completado", "completado por org" in txt and "addthreads" in txt)
        comprobar("registro con 4 filas (2 workflows x 2 servidores)", len(iw.leer_registro(tmp / "A.tsv")) == 4)

        print("\nEscenario B: .org descarta la salida marcada de flagstat")
        def sin_salida(s, ga):
            w = inocuo(ga)
            if s == "org":
                for st in w["steps"].values():
                    if st.get("label") == "flagstat":
                        st["workflow_outputs"] = []
            return w
        con, _ = con_cambio(sin_salida)
        ok = iw.correr(gas[:1], ["org", "eu"], tmp / "B.tsv", tmp / "B.txt", True, conectar_fn=con)
        txt = (tmp / "B.txt").read_text(encoding="utf-8")
        comprobar("NO COINCIDE, nombrando la salida de flagstat", not ok and "salidas marcadas que faltan" in txt
                  and "output1" in txt, txt[:900])

        print("\nEscenario C: .eu usa otra versión de featureCounts")
        def otra_version(s, ga):
            w = inocuo(ga)
            if s == "eu":
                st = paso(w, "featureCounts")
                st["tool_id"] = st["tool_id"].replace("2.1.1+galaxy1", "2.1.1+galaxy3")
                st["tool_version"] = "2.1.1+galaxy3"
            return w
        con, _ = con_cambio(otra_version)
        ok = iw.correr(gas[:1], ["org", "eu"], tmp / "C.tsv", tmp / "C.txt", True, conectar_fn=con)
        txt = (tmp / "C.txt").read_text(encoding="utf-8")
        comprobar("NO COINCIDE contra el repositorio y entre servidores, nombrando la versión",
                  not ok and txt.count("2.1.1+galaxy3") >= 2 and "eu contra org" in txt, txt[:900])

        print("\nEscenario D: .eu cambia only_both_ends a true")
        def otro_parametro(s, ga):
            w = inocuo(ga)
            if s == "eu":
                st = paso(w, "featureCounts")
                e = json.loads(st["tool_state"]); e["pe_parameters"]["only_both_ends"] = True
                st["tool_state"] = json.dumps(e)
            return w
        con, _ = con_cambio(otro_parametro)
        ok = iw.correr(gas[:1], ["org", "eu"], tmp / "D.tsv", tmp / "D.txt", True, conectar_fn=con)
        txt = (tmp / "D.txt").read_text(encoding="utf-8")
        comprobar("NO COINCIDE nombrando pe_parameters.only_both_ends", not ok and "pe_parameters.only_both_ends" in txt, txt[:900])

        print("\nEscenario E: solo control, con el registro de A")
        con, inst2 = con_cambio(lambda s, ga: inocuo(ga))
        for s in ("org", "eu"):          # el servidor simulado ya tiene lo importado en A
            con(s).guardados = inst[s].guardados
        ok = iw.correr(gas, ["org", "eu"], tmp / "A.tsv", tmp / "E.txt", False, conectar_fn=con)
        comprobar("COINCIDE sin volver a importar", ok and len(iw.leer_registro(tmp / "A.tsv")) == 4)
        w = json.loads(Path(gas[0]).read_text(encoding="utf-8")); w["annotation"] += " (cambio)"
        Path(gas[0]).write_text(json.dumps(w), encoding="utf-8")
        ok = iw.correr(gas[:1], ["org", "eu"], tmp / "A.tsv", tmp / "E2.txt", False, conectar_fn=con)
        comprobar("si el .ga cambió desde la importación: aviso y resultado con diferencias",
                  not ok and "volver a importar" in (tmp / "E2.txt").read_text(encoding="utf-8"))

        print("\nEscenario F: solo control sin registro")
        r = subprocess.run([sys.executable, str(RAIZ / "scripts" / "importar_workflows.py"), "--ga", gas[1],
                            "--registro", str(tmp / "no_existe.tsv"), "--informe", str(tmp / "F.txt")],
                           capture_output=True, text=True)
        comprobar("se detiene antes de conectarse: no figura importado", r.returncode != 0
                  and "no figura importado" in r.stderr + r.stdout, r.stderr[-300:])

        print("\nEscenario G: uuid que no es de versión 4")
        w = json.loads(Path(gas[1]).read_text(encoding="utf-8"))
        etq = next(s["label"] for s in w["steps"].values() if s.get("label") == "flagstat")
        for s in w["steps"].values():
            if s.get("label") == etq:
                s["uuid"] = "3537c537-cc15-5817-8692-e099fcf8845c"   # el uuid5 que rechazó usegalaxy.org
        malo = tmp / "malo.ga"
        malo.write_text(json.dumps(w), encoding="utf-8")
        r = subprocess.run([sys.executable, str(RAIZ / "scripts" / "importar_workflows.py"), "--importar", "--ga", str(malo),
                            "--registro", str(tmp / "G.tsv"), "--informe", str(tmp / "G.txt")],
                           capture_output=True, text=True)
        comprobar("se detiene antes de conectarse, nombrando el paso, sin registro",
                  r.returncode != 0 and "no es versión 4" in r.stderr + r.stdout and "flagstat" in r.stderr + r.stdout
                  and not (tmp / "G.tsv").exists(), (r.stderr + r.stdout)[-400:])

    probar_conexion()
    print(f"\nResumen: {n_ok} OK, {n_falla} FALLA")
    sys.exit(1 if n_falla else 0)


if __name__ == "__main__":
    main()

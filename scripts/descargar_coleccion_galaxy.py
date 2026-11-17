#!/usr/bin/env python3
"""
Descarga de Galaxy todos los datasets de una o más colecciones de un historial,
identificadas por su número (HID), con nombres legibles.

Cada dataset se guarda como <identificadores unidos por "_">.txt; por ejemplo,
en una colección list:paired el elemento ERR164481 / forward queda como
ERR164481_forward.txt. Cada colección va en su propia subcarpeta (hid_<número>).
Si un archivo ya existe, no se vuelve a descargar.

Requisitos:
  - BioBlend (pip install bioblend)
  - Variable de entorno GALAXY_API_KEY con tu clave de API de Galaxy

Uso (desde la carpeta TFM_LUAD):
  python scripts/descargar_coleccion_galaxy.py --hids 150 38 \
      --salida resultados/etapa1/fastqc_crudas

Opciones:
  --historia  nombre del historial (por defecto "TFM LUAD Seo - piloto")
  --url       servidor de Galaxy (por defecto https://usegalaxy.org)
"""
import argparse
import os
import sys
from pathlib import Path

from bioblend.galaxy import GalaxyInstance


def elementos(gi, coleccion, prefijo=()):
    """Recorre la colección (también anidada) y devuelve (nombre, id_dataset)."""
    for e in coleccion["elements"]:
        nombre = prefijo + (e["element_identifier"],)
        if e["element_type"] == "dataset_collection":
            yield from elementos(gi, e["object"], nombre)
        else:
            yield "_".join(nombre), e["object"]["id"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hids", nargs="+", type=int, required=True, help="Números (HID) de las colecciones")
    ap.add_argument("--salida", required=True, help="Carpeta de destino")
    ap.add_argument("--historia", default="TFM LUAD Seo - piloto")
    ap.add_argument("--url", default="https://usegalaxy.org")
    args = ap.parse_args()

    clave = os.environ.get("GALAXY_API_KEY")
    if not clave:
        sys.exit("Definí la variable de entorno GALAXY_API_KEY con tu clave de API de Galaxy.")
    gi = GalaxyInstance(args.url, key=clave)

    historias = [h for h in gi.histories.get_histories(name=args.historia) if not h.get("deleted")]
    if not historias:
        sys.exit(f"No encontré el historial '{args.historia}'.")
    hist_id = historias[0]["id"]

    contenidos = gi.histories.show_history(hist_id, contents=True, deleted=False)
    colecciones = {c["hid"]: c for c in contenidos if c.get("history_content_type") == "dataset_collection"}

    for hid in args.hids:
        if hid not in colecciones:
            print(f"AVISO: no hay una colección con HID {hid} en el historial; se omite.", file=sys.stderr)
            continue
        info = colecciones[hid]
        coleccion = gi.dataset_collections.show_dataset_collection(info["id"])
        carpeta = Path(args.salida) / f"hid_{hid}"
        carpeta.mkdir(parents=True, exist_ok=True)
        print(f"Colección {hid}: {info['name']} -> {carpeta}")
        n = 0
        for nombre, ds_id in elementos(gi, coleccion):
            destino = carpeta / f"{nombre}.txt"
            if destino.exists() and destino.stat().st_size > 0:
                print(f"  ya existe: {destino.name}")
            else:
                gi.datasets.download_dataset(ds_id, file_path=str(destino), use_default_filename=False)
                print(f"  descargado: {destino.name}")
            n += 1
        print(f"  {n} archivos")


if __name__ == "__main__":
    main()

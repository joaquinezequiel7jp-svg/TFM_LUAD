# figura1_flujo.py (2026-12-14): dibuja la Figura 1 de la memoria (flujo de trabajo) en figura1_flujo.png,
# en la misma carpeta que este script. Uso: python figura1_flujo.py  (requiere matplotlib)
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({"font.size": 9, "savefig.dpi": 400, "savefig.bbox": "tight"})
fig, ax = plt.subplots(figsize=(6.3, 4.2))
ax.set_xlim(0, 100); ax.set_ylim(0, 72); ax.axis("off")


def caja(x, y, w, h, titulo, cuerpo):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                                fc="#F2F2F2", ec="#4D4D4D", lw=0.8))
    nt = titulo.count("\n") + 1
    ax.text(x + w / 2, y + h - 1.5, titulo, ha="center", va="top", fontsize=8, fontweight="bold", linespacing=1.15)
    ax.text(x + w / 2, y + h - 1.5 - nt * 3.9 - 1.8, cuerpo, ha="center", va="top", fontsize=7, linespacing=1.3)


def flecha(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=8, lw=0.9, color="#4D4D4D"))


caja(0.5, 50, 17, 21, "TCGA-LUAD", "GDC\n51 pares")
caja(0.5, 26, 17, 21, "CPTAC-3", "GDC\n215 pares")
caja(0.5, 0.5, 17, 23, "Seo", "SRA → Galaxy\n(STAR,\nfeatureCounts)\n71 pares")
caja(21.5, 10, 17, 50, "Conjunto de\nanálisis", "métricas técnicas\nvariables técnicas\ncontrol de sexo\nsolo pares\ntumor–normal")
caja(42.5, 10, 17, 50, "Selección S\npor cohorte",
     "filtro limma-voom\n(TREAT)\nBoruta, elastic net\ny |t|: consenso\nA1: n* por VC\nA2: panel con\ntodos los pares")
caja(63.5, 10, 16, 50, "Rotación\n(× 3)",
     "B: intersección\nde dos paneles\nC: ridge y\nrandom forest\nD: umbral\n(sens. ≥ 0,95)\nprueba en la\ntercera cohorte")
caja(83, 37, 16.5, 34, "Revisión\ndel panel", "variables técnicas\nsubgrupos clínicos\nsin par\nestabilidad\npureza")
caja(83, 0.5, 16.5, 32, "Validación\nfuncional", "GSEA (Hallmark,\nReactome)\nestructura de vías\nbibliografía")
for y in (60, 36, 12):
    flecha(18.4, y, 21.0, 35)
flecha(39.3, 35, 42.0, 35); flecha(60.3, 35, 63.0, 35)
flecha(80.3, 40, 82.5, 52); flecha(80.3, 30, 82.5, 18)
fig.savefig(Path(__file__).with_name("figura1_flujo.png"))

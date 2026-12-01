"""Figura de la extensión vnCDR: comparación a 3,0 Å y error de cada mitigación según la distancia."""
import json
from pathlib import Path

import matplotlib.pyplot as plt

aqui = Path(__file__).resolve().parent
res = sorted((json.loads(p.read_text()) for p in aqui.glob("resultados_vncdr_*.json")), key=lambda r: r["d"])
COLORES = {"Sin mitigar": "#8a8a85", "ZNE": "#2a78d6", "CDR": "#eb6834", "vnCDR": "#1baf7a"}
TINTA, TINTA2, GRILLA = "#1f1f1e", "#5f5e5a", "#e6e5e0"

plt.rcParams.update({"font.size": 10, "axes.edgecolor": GRILLA, "axes.labelcolor": TINTA2,
                     "xtick.color": TINTA2, "ytick.color": TINTA2, "axes.spines.top": False,
                     "axes.spines.right": False})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1, 1.35]})

# Panel 1: los cuatro métodos a 3,0 Å
r3 = next(r for r in res if abs(r["d"] - 3.0) < 1e-9)
metodos = ["Sin mitigar", "ZNE", "CDR", "vnCDR"]
for i, m in enumerate(metodos):
    e, b = r3["metodos"][m]["error_mHa"], r3["metodos"][m]["barra_mHa"]
    a1.errorbar(e, i, xerr=b, fmt="o", ms=8, color=COLORES[m], ecolor=COLORES[m], elinewidth=2, capsize=4,
                markeredgecolor="white", markeredgewidth=2)
    a1.annotate(f"{e:+.0f} ± {b:.0f}", (e, i), xytext=(0, 11), textcoords="offset points",
                ha="center", color=TINTA, fontsize=9)
a1.axvline(0, color=TINTA2, lw=1)
a1.set_yticks(range(len(metodos)), metodos); a1.invert_yaxis()
a1.set_xlabel("Error respecto de la energía exacta (mHa)")
a1.set_title("d = 3,0 Å · 343 CZ con ruido de la consigna", loc="left", color=TINTA, fontsize=11)
a1.grid(axis="x", color=GRILLA); a1.set_ylim(3.6, -0.6)

# Panel 2: error de las tres mitigaciones según la distancia
d = [r["d"] for r in res]
a2.axhspan(-1.6, 1.6, color="#1baf7a", alpha=0.12, lw=0)
a2.text(d[0] + 0.3, -3, "banda verde: precisión química (±1,6 mHa)", color=TINTA2, fontsize=8.5, ha="center", va="top")
a2.axhline(0, color=TINTA2, lw=1)
desp = {"ZNE": -0.04, "CDR": 0.0, "vnCDR": 0.04}
for m in ["ZNE", "CDR", "vnCDR"]:
    e = [r["metodos"][m]["error_mHa"] for r in res]; b = [r["metodos"][m]["barra_mHa"] for r in res]
    a2.errorbar([x + desp[m] for x in d], e, yerr=b, fmt="-o", ms=6, lw=2, capsize=3, color=COLORES[m],
                markeredgecolor="white", markeredgewidth=1.5, label=m)
a2.set_xlabel("Distancia entre átomos d · CZ del circuito · error sin mitigar"); a2.set_ylabel("Error (mHa)")
a2.set_title("Error de cada mitigación según la distancia", loc="left", color=TINTA, fontsize=11)
etiquetas = [f"{r['d']:.1f} Å".replace(".", ",") + f"\n{r['cz']} CZ\n{r['metodos']['Sin mitigar']['error_mHa']:.0f} mHa" for r in res]
a2.grid(axis="y", color=GRILLA); a2.set_xticks(d, etiquetas)
a2.legend(frameon=False, ncol=1, loc="upper right")

fig.suptitle("Extensión posterior al QuantumJam: vnCDR (CDR con varios niveles de ruido)",
             x=0.01, ha="left", color=TINTA, fontsize=12.5, fontweight="bold")
fig.tight_layout()
fig.savefig(aqui.parent / "figuras" / "vncdr_h4.png", dpi=150, bbox_inches="tight")
print("ok", [r["d"] for r in res])

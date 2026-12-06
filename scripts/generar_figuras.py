import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with open("resultados/metricas_grafos_20.csv", newline="") as f:
    datos = list(csv.DictReader(f))

metricas = [
    ("eficiencia_global", "Eficiencia global"),
    ("clustering_medio", "Coeficiente de agrupamiento"),
    ("fuerza_media", "Fuerza media")
]

fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))

for ax, (columna, titulo) in zip(axes, metricas):
    controles = np.array([
        float(d[columna]) for d in datos
        if d["grupo"] == "Control"
    ])
    gliomas = np.array([
        float(d[columna]) for d in datos
        if d["grupo"] == "Glioma"
    ])

    grupos = [controles, gliomas]

    bp = ax.boxplot(
        grupos,
        positions=[1, 2],
        widths=0.45,
        patch_artist=True,
        showfliers=False
    )

    for caja, color in zip(bp["boxes"], ["#4472C4", "#E69F00"]):
        caja.set_facecolor(color)
        caja.set_alpha(0.35)

    rng = np.random.default_rng(42)

    for posicion, valores, color in zip(
        [1, 2], grupos, ["#4472C4", "#E69F00"]
    ):
        x = posicion + rng.uniform(-0.12, 0.12, len(valores))
        ax.scatter(x, valores, color=color, s=35,
                   edgecolor="black", linewidth=0.4, zorder=3)

    ax.set_xticks([1, 2])
    ax.set_xticklabels(["Controles\n(n=11)", "Gliomas\n(n=10)"])
    ax.set_title(titulo, fontsize=11)
    ax.grid(axis="y", alpha=0.2)

fig.suptitle(
    "Conectividad funcional cerebral | Densidad 20%",
    fontsize=14
)
fig.tight_layout()

fig.savefig("figuras/comparacion_gliomas_controles.png", dpi=300)
fig.savefig("figuras/comparacion_gliomas_controles.pdf")
plt.close(fig)

print("Figuras generadas correctamente.")

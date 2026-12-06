import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

densidades = [15, 20, 25, 30]
metricas = [
    ("eficiencia_global", "Eficiencia global"),
    ("clustering_medio", "Clustering medio"),
    ("fuerza_media", "Fuerza media")
]

fig, axes = plt.subplots(1, 3, figsize=(13, 4))

for ax, (columna, titulo) in zip(axes, metricas):
    for grupo, color in [
        ("Control", "#4472C4"),
        ("Glioma", "#E69F00")
    ]:
        medias = []
        for densidad in densidades:
            ruta = f"resultados/metricas_grafos_{densidad}.csv"
            with open(ruta, newline="") as f:
                datos = list(csv.DictReader(f))

            valores = [
                float(d[columna]) for d in datos
                if d["grupo"] == grupo
            ]
            medias.append(np.mean(valores))

        ax.plot(
            densidades, medias,
            marker="o", linewidth=2,
            color=color, label=grupo
        )

    ax.set_title(titulo)
    ax.set_xlabel("Densidad de red (%)")
    ax.set_xticks(densidades)
    ax.grid(alpha=0.2)

axes[0].set_ylabel("Media grupal")
axes[0].legend()

fig.suptitle(
    "Sensibilidad de las métricas a la densidad de red"
)
fig.tight_layout()

fig.savefig("figuras/sensibilidad_densidades.png", dpi=300)
fig.savefig("figuras/sensibilidad_densidades.pdf")
plt.close(fig)

print("Figura de sensibilidad generada correctamente.")

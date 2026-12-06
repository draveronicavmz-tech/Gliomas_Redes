import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

out = Path("figuras")
out.mkdir(exist_ok=True)

# Estadisticos t de las 2278 conexiones
t = np.load("resultados/NBS/t_observado.npy")

i, j = np.triu_indices(68, k=1)

M = np.zeros((68, 68))
M[i, j] = t
M[j, i] = t

# FIGURA 1: matriz completa
fig, ax = plt.subplots(figsize=(9, 8))
limite = max(3.5, np.max(np.abs(t)))

im = ax.imshow(
    M,
    cmap="RdBu_r",
    vmin=-limite,
    vmax=limite,
    interpolation="nearest"
)

ax.set_title(
    "Conectividad funcional: gliomas vs controles\n"
    "Estadisticos t ajustados por edad y TR",
    fontsize=13
)
ax.set_xlabel("Region cortical DK68")
ax.set_ylabel("Region cortical DK68")

cbar = fig.colorbar(im, ax=ax, shrink=0.8)
cbar.set_label("t del efecto de grupo")

fig.tight_layout()
fig.savefig(
    out / "NBS_matriz_t.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close(fig)

# FIGURA 2: componente exploratorio principal
fig, ax = plt.subplots(figsize=(8, 5))

pos = {
    10: (0, 1),
    44: (0, -1),
    67: (2, 0)
}

labels = {
    10: "Frontal opercular\nizquierda",
    44: "Frontal opercular\nderecha",
    67: "Temporal superior\nderecha"
}

edges = [
    (10, 67, -3.2198366494075303),
    (44, 67, -3.0540816881527353)
]

for a, b, value in edges:
    x1, y1 = pos[a]
    x2, y2 = pos[b]
    ax.plot(
        [x1, x2], [y1, y2],
        color="#4878a8",
        linewidth=2.5
    )
    ax.text(
        (x1+x2)/2,
        (y1+y2)/2 + 0.12,
        f"t = {value:.2f}",
        ha="center",
        fontsize=10
    )

for node, (x, y) in pos.items():
    ax.scatter(
        x, y,
        s=1500,
        color="#dce9f6",
        edgecolor="#285b91",
        linewidth=2,
        zorder=3
    )
    ax.text(
        x, y,
        str(node),
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold",
        zorder=4
    )
    ax.text(
        x, y-0.38,
        labels[node],
        ha="center",
        va="top",
        fontsize=10
    )

ax.set_xlim(-0.9, 2.9)
ax.set_ylim(-1.9, 1.7)
ax.axis("off")
ax.set_title(
    "Componente NBS exploratorio (t = 3.0)\n"
    "Controles > Gliomas | p FWE = 0.386",
    fontsize=12
)

fig.tight_layout()
fig.savefig(
    out / "NBS_componente_exploratorio.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close(fig)

print("FIGURAS GENERADAS:")
print(out / "NBS_matriz_t.png")
print(out / "NBS_componente_exploratorio.png")

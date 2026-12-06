from pathlib import Path
from scipy.io import loadmat
import numpy as np
import bct
import csv

base = Path("ds001226/derivatives/TVB")
densidad = float(__import__('sys').argv[1])

salida = Path(f"resultados/metricas_grafos_{int(densidad*100)}.csv")

controles = [f"CON{i:02d}" for i in range(1, 12)]
gliomas = [
    "PAT05", "PAT16", "PAT20", "PAT22", "PAT25",
    "PAT26", "PAT27", "PAT28", "PAT29", "PAT31"
]

resultados = []

for sujeto in controles + gliomas:
    grupo = "Control" if sujeto in controles else "Glioma"

    ruta = base / f"sub-{sujeto}/ses-preop/FC.mat"
    M = np.asarray(loadmat(ruta)["FC_cc_DK68"], dtype=float)

    if M.shape != (68, 68):
        raise ValueError(f"Dimensiones incorrectas: {sujeto}")
    if not np.isfinite(M).all():
        raise ValueError(f"Valores no finitos: {sujeto}")
    if not np.allclose(M, M.T):
        raise ValueError(f"Matriz asimetrica: {sujeto}")

    # Conservar correlaciones positivas
    W = np.maximum(M, 0)
    np.fill_diagonal(W, 0)

    # Mantener el 20% de las conexiones mas fuertes
    W = bct.threshold_proportional(W, densidad)

    # Metricas ponderadas
    eficiencia = float(bct.efficiency_wei(W))
    clustering = float(np.mean(bct.clustering_coef_wu(W)))
    fuerza = float(np.mean(bct.strengths_und(W)))

    conexiones = int(np.count_nonzero(np.triu(W, 1)))
    densidad_real = conexiones / (68 * 67 / 2)

    resultados.append({
        "sujeto": sujeto,
        "grupo": grupo,
        "eficiencia_global": eficiencia,
        "clustering_medio": clustering,
        "fuerza_media": fuerza,
        "densidad_real": densidad_real
    })

with salida.open("w", newline="") as f:
    escritor = csv.DictWriter(f, fieldnames=resultados[0].keys())
    escritor.writeheader()
    escritor.writerows(resultados)

print("Archivo generado:", salida)
print("Participantes:", len(resultados))
print()
print("Sujeto Grupo Eficiencia Clustering Fuerza")

for r in resultados:
    print(
        r["sujeto"],
        r["grupo"],
        round(r["eficiencia_global"], 4),
        round(r["clustering_medio"], 4),
        round(r["fuerza_media"], 4)
    )

import csv
import numpy as np
from scipy.stats import mannwhitneyu

archivo = "resultados/metricas_grafos_20.csv"

with open(archivo, newline="") as f:
    datos = list(csv.DictReader(f))

metricas = [
    ("eficiencia_global", "Eficiencia global"),
    ("clustering_medio", "Clustering medio"),
    ("fuerza_media", "Fuerza media")
]

resultados = []

for columna, nombre in metricas:
    controles = np.array([
        float(d[columna]) for d in datos
        if d["grupo"] == "Control"
    ])
    gliomas = np.array([
        float(d[columna]) for d in datos
        if d["grupo"] == "Glioma"
    ])

    U, p = mannwhitneyu(
        controles, gliomas,
        alternative="two-sided"
    )

    resultados.append({
        "metrica": nombre,
        "n_controles": len(controles),
        "n_gliomas": len(gliomas),
        "mediana_controles": round(float(np.median(controles)), 4),
        "mediana_gliomas": round(float(np.median(gliomas)), 4),
        "diferencia_medianas": round(
            float(np.median(controles) - np.median(gliomas)), 4
        ),
        "U": float(U),
        "p": float(p)
    })

# Correccion de Holm para las tres comparaciones
orden = sorted(range(len(resultados)),
               key=lambda i: resultados[i]["p"])

ajustados = [0.0] * len(resultados)
maximo = 0.0

for rango, indice in enumerate(orden):
    p_ajustada = min(
        1.0,
        (len(resultados) - rango) * resultados[indice]["p"]
    )
    maximo = max(maximo, p_ajustada)
    ajustados[indice] = maximo

for i, fila in enumerate(resultados):
    fila["p_holm"] = round(ajustados[i], 6)
    fila["p"] = round(fila["p"], 6)

salida = "resultados/tabla_estadistica.csv"

with open(salida, "w", newline="") as f:
    escritor = csv.DictWriter(
        f, fieldnames=resultados[0].keys()
    )
    escritor.writeheader()
    escritor.writerows(resultados)

print("TABLA ESTADISTICA - DENSIDAD 20%")
for fila in resultados:
    print(fila)

print("\nArchivo guardado:", salida)

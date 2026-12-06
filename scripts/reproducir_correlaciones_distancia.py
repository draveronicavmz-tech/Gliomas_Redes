import csv
import math
from collections import defaultdict
from scipy.stats import spearmanr

entrada = "resultados/conectividad_distancia_ROI.csv"
referencia = "resultados/correlaciones_distancia_original.csv"

datos = defaultdict(list)

with open(entrada, newline="") as f:
    for fila in csv.DictReader(f):
        if int(fila["superposicion"]) != 0:
            continue

        distancia = float(fila["distancia_minima_mm"])
        z = float(fila["z_score"])

        if math.isfinite(distancia) and math.isfinite(z):
            datos[fila["paciente"]].append(
                (distancia, abs(z))
            )

with open(referencia, newline="") as f:
    originales = {
        fila["paciente"]: fila
        for fila in csv.DictReader(f)
    }

print("=== REPRODUCIBILIDAD DE CORRELACIONES ===")

for paciente in sorted(datos):
    pares = datos[paciente]

    distancias = [x[0] for x in pares]
    alteraciones = [x[1] for x in pares]

    rho, p = spearmanr(distancias, alteraciones)

    esperado = float(originales[paciente]["rho_original"])
    diferencia = abs(rho - esperado)

    estado = "OK" if diferencia < 0.0001 else "REVISAR"

    print(
        paciente,
        "| ROI:", len(pares),
        "| rho:", round(float(rho), 6),
        "| diferencia:", round(diferencia, 8),
        "|", estado
    )

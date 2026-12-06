# Instrucciones de reproducción

## Requisitos

Python 3 y las dependencias de requirements.txt.

Instalación:
pip install -r requirements.txt

## Datos

Descargar OpenNeuro ds001226, versión 5.0.1.

La carpeta ds001226 debe ubicarse en la raíz del proyecto.

Los scripts deben ejecutarse desde esa raíz.

## 1. Teoría de grafos

python scripts/calcular_metricas.py 0.15
python scripts/calcular_metricas.py 0.20
python scripts/calcular_metricas.py 0.25
python scripts/calcular_metricas.py 0.30

Genera los archivos metricas_grafos_15.csv,
metricas_grafos_20.csv, metricas_grafos_25.csv
y metricas_grafos_30.csv.

## 2. Comparación estadística

python scripts/tabla_estadistica.py

Compara controles y gliomas mediante Mann-Whitney
y aplica la corrección de Holm.

## 3. Figuras generales

python scripts/generar_figuras.py
python scripts/figura_sensibilidad.py

## 4. Análisis regional

python scripts/reproducir_correlaciones_distancia.py

Requiere las tablas derivadas:
resultados/conectividad_distancia_ROI.csv
resultados/correlaciones_distancia_original.csv

Este script verifica las correlaciones de Spearman,
pero no reconstruye las distancias desde imágenes anatómicas.

## 5. Network-Based Statistic

python scripts/nbs_gliomas.py

Utiliza matrices FC_cc_DK68 y participants.tsv.
Genera resultados en resultados/NBS/.

## 6. Figuras NBS

python scripts/figuras_nbs.py

Requiere resultados/NBS/t_observado.npy,
generado en el paso anterior.

## Consideraciones

Los resultados regionales son exploratorios.
La reconstrucción anatómica completa no está automatizada.
Los datos originales deben obtenerse de OpenNeuro.

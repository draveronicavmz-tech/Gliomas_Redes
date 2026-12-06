# Más allá de la lesión
## Alteraciones de la conectividad funcional en reposo en pacientes con glioma

Proyecto de análisis de conectividad funcional cerebral utilizando
el conjunto de datos OpenNeuro ds001226, versión 5.0.1.

### Muestra
- 10 pacientes con glioma
- 11 controles
- 68 regiones corticales Desikan-Killiany

### Análisis
1. Teoría de grafos: eficiencia global, clustering y fuerza nodal.
2. Relación entre distancia tumoral y alteración funcional regional.
3. Network-Based Statistic (NBS) con permutaciones.

### Scripts
- calcular_metricas.py: métricas de grafos.
- tabla_estadistica.py: Mann-Whitney y corrección Holm.
- reproducir_correlaciones_distancia.py: verificación de correlaciones regionales.
- nbs_gliomas.py: análisis NBS.
- generar_figuras.py: figuras generales.
- figura_sensibilidad.py: análisis de sensibilidad.
- figuras_nbs.py: figuras NBS.

### Fuente de datos
OpenNeuro: https://openneuro.org/datasets/ds001226

Los datos originales deben obtenerse de OpenNeuro.

### Reproducibilidad
Los scripts de teoría de grafos y NBS se conservan de la ejecución original.
El análisis regional puede reproducir las correlaciones desde las tablas
derivadas, pero todavía no incluye la generación completa de las distancias
anatómicas desde las imágenes.

Las instrucciones de instalación, dependencias y orden de ejecución
se documentarán después de verificar los archivos de entrada de cada script.

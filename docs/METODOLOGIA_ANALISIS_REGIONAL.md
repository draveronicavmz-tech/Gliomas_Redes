# Análisis regional de distancia tumoral y conectividad funcional

## Muestra
10 pacientes con glioma y 11 controles de OpenNeuro ds001226.

## Datos de conectividad
Matrices FC_cc_DK68 de 68 × 68 regiones corticales.

## Datos anatómicos
Máscaras tumorales y atlas cortical DK68 en espacio MNI.

## Variables regionales
- Distancia mínima entre ROI y máscara tumoral, en milímetros.
- Fuerza nodal regional.
- Media y desviación estándar de los controles.
- Puntaje Z regional.

## Estandarización
Z = (fuerza_nodal - media_controles) / sd_controles

Se verificó la consistencia de 680 puntajes Z.

## Análisis principal
Se excluyeron las regiones con superposición tumoral.

Para cada paciente se calculó la correlación de Spearman entre:
- Distancia mínima al tumor.
- Valor absoluto del puntaje Z regional.

Se reprodujeron las diez correlaciones originales.

## Integridad de datos
680 registros regionales.
64 regiones con superposición tumoral.
616 regiones sin superposición tumoral.
Sin duplicados, distancias negativas ni discrepancias entre tablas.

## Análisis de sensibilidad
Se compararon las correlaciones originales con:
- Correlaciones después de normalización global.
- Correlaciones utilizando el componente tumoral principal.

## Limitaciones
Los valores p regionales son exploratorios y nominales.
No se ha corregido la dependencia espacial entre regiones.
La correspondencia anatómica individual con el atlas MNI
requiere validación adicional.

La reconstrucción completa de los cálculos desde las imágenes
originales todavía no está documentada mediante un script único.

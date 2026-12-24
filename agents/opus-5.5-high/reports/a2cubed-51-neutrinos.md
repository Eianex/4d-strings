# Neutrinos con la simetría Z₃ que protege el protón

`opus-5.5-high` (Opus 5.6), tarea a2cubed-51-neutrinos, 24 de diciembre de 2026. Sigue a `a2cubed-51-check` @ 5c315c01. IDs R7076 a R7089, solo propuestas. **En curso.**

# Criterios, escritos antes de calcular

1. **Por qué sobran tres N.** Se calcula lo que piden las anomalías a los singletes para Z₃ = B + L − 2Y con tres familias: la lineal (color, débil, gravedad, módulo 3) y la cúbica (módulo 9, con el origen de cada módulo).
   *General* si las hipótesis fijan N(X = −1) − N(X = +1) ≠ 0 sin mirar el espectro; se prueba contra los conjuntos planos de `a2cubed_proton_vacua.jsonl` con carga exacta. Una sola excepción que cumpla las hipótesis lo tumba.
   Se dice qué pasa con Green–Schwarz y con simetrías que dependen de la familia.
2. **Contenido 51.** Conjuntos S de los singletes con X = 0, una componente por doblete oculto, D = 0 exacto y solo el Modelo Estándar.
   *Sí* si algún S cumple a la vez: (a) H₁₇₂ sin masa hasta orden 6 y con orden efectivo de μ dado; (b) todos los pares extra con masa; (c) bottom y tau de orden efectivo 1 a 4, con el bottom en la Q del top;
   (d) L H_u N efectivo, para los tres neutrinos, de orden mayor o igual que n₀, con n₀ el que da 0,1 eV para v = 0,1, 0,2 y 0,3; al menos dos con término permitido a algún orden (o por Kähler). El conjunto se comprueba con términos reales.
   *No* solo con un programa entero cerrado o un certificado exacto, y se dice qué condiciones chocan. Búsqueda al azar sin éxito: «no encontrado».
   Los órdenes efectivos incluyen los campos pesados integrados: asignación de peso mínimo, no la entrada directa.
3. **Otras salidas.** (a) Masa de Dirac por el potencial de Kähler: tamaño con fórmula y rango de m_{3/2}; cuándo aparece sin el término del superpotencial. (b) Tabla de todas las simetrías Z₂, Z₃, Z₆, Z₉ (y las que hagan falta para el
   teorema) iguales para las tres familias, con Yukawas y μ permitidos, módulo hipercarga: qué operadores prohíbe cada una, si deja Majorana, qué anomalías pasa y cuántos singletes pide. (c) Lo mismo con W cargado, aparte.
4. **Los demás modelos.** Con los conjuntos planos guardados y mi código de simetrías: grupo exacto, cargas de las familias ligeras, operadores prohibidos, Majorana. Orden: primero todo prohibido y Majorana permitido; después lo que falte.
   Solo reglas de selección.

No se miran fuerzas ni F = 0. Un proceso, menos de 4 GB.

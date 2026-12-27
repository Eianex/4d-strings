# Neutrinos con la simetría Z₃ que protege el protón

`opus-5.5-high` (Opus 5.6), tarea a2cubed-51-neutrinos, 24 de diciembre de 2026. Sigue a `a2cubed-51-check` @ 5c315c01. IDs R7076 a R7089, solo propuestas.

## Resultado

**No he encontrado un vacío del contenido 51 con neutrinos ligeros, y tampoco he probado que no exista.** En los siete vacíos comprobados a todo orden los neutrinos pesan demasiado.

«Vev» es el valor de un campo en el vacío; «orden n» quiere decir n vevs. X = B + L − 2Y, módulo 3. W es el superpotencial.

| punto | resultado | estado |
|---|---|---|
| 1. tres N sin masa de Majorana | **es general**: lo pide la anomalía cúbica, no el contenido 51 | *symbolic* con hipótesis; *numerical* en 34 contenidos |
| 2. contenido 51 con todo a la vez | **no encontrado, sin decidir**: el neutrino más pesado sale de orden 3 a 6 y hacen falta 13 a 24 | *numerical* |
| 3. simetrías que protegen el protón y dejan masa de Majorana | trialidad bariónica (Z₃) y hexalidad (Z₆) | *symbolic*, coincide con la literatura |
| 3. masa de Dirac por el potencial de Kähler | tamaño bueno si m₃/₂ ≈ 10⁵ GeV | *heuristic* |
| 4. hexalidad en los 34 contenidos | **ninguno** con todos los pares extra con masa | *numerical* |
| 4. mejor alternativa | trialidad bariónica con cero N obligados: contenidos 7, 18, 21, 27, 32 y 47 | *numerical* |

No he mirado fuerzas ni F = 0.

## 1. Por qué sobran tres N

**Enunciado.** Supongamos una Z₃ exacta, igual a B + L − 2Y en las tres familias, con W neutro y con los Yukawas permitidos. Supongamos también que lo demás tiene masa. Entonces

número de singletes ligeros con la carga de L − número con la carga opuesta = 3, módulo 9.

Un singlete con carga no puede tener masa de Majorana, porque N N lleva carga 2X ≠ 0. **Quedan por tanto al menos tres N sin masa de Majorana.** La otra solución pequeña es seis singletes de la carga contraria. Esos no se acoplan a L H_u, así que
los neutrinos quedarían sin masa, contra las oscilaciones medidas.

**De dónde sale el 9.** Una Z₃ con nueve fermiones de la misma carga no tiene anomalía; con tres sí la tiene (Hsieh, arXiv:1808.02881; García-Etxebarria y Montero, arXiv:1808.00009). Las condiciones lineales (color, fuerza débil y gravedad) no bastan: se cumplen sin ningún N.

**¿Lo evita Green–Schwarz?** No en esta clase. Si la Z₃ viene de un vector t de la red par, con carga t·p entera en todos los estados, las relaciones universales dan Σq³ = 3 (|t|²/2) A, con A la suma de color. Los Yukawas obligan a que A sea múltiplo de 3,
y Σq³ es múltiplo de 9. Comprobé las dos relaciones, Σq = 6A y Σq³ = 3|t|²A/2, en cuatro direcciones al azar del contenido 51 (error 10⁻¹³).

**Prueba contra los espectros.** La cuenta módulo 9 se cumple en todas las Z₃ con W neutro de los 34 contenidos, sin excepción.

**Cuándo no vale.** Si la carga depende de la familia, si W lleva carga (simetría R) o si la Z₃ tiene orden mayor sobre los estados pesados.

## 2. El contenido 51

**Qué orden hace falta.** Con ⟨H_u⟩ = 174 GeV, una masa de 0,1 eV pide un acoplo de 5,7·10⁻¹³. Eso es orden 13 si v = 0,1, orden 18 si v = 0,2 y orden 24 si v = 0,3.

**Qué sale.** Busqué conjuntos de vevs con D = 0 y solo el Modelo Estándar. En los siete mejores calculé después el orden efectivo sin tope, con los campos pesados integrados y las reglas de selección completas.

| conjunto | pares sin masa hasta orden 6 | μ efectivo | neutrinos en W | neutrinos por Kähler, orden mínimo |
|---|---|---|---|---|
| 1 | 0 | 6 | 4, 10, ausente | 3, 3, 5 |
| 2 | 0 | 6 | 3, 5, 10 | 2, 3, 5 |
| 3 | 0 | 6 | 3, 7, 12 | 3, 3, 7 |
| 4 | 0 | 6 | 3, 7, 10 | 3, 4, 6 |
| 5 | 1 | 8 | 6, 7, 14 | 3, 3, 5 |
| 6 | 1 | 8 | 6, 8, 12 | 2, 4, 5 |
| 7 | 0 | 5 | 4, 6, ausente | 3, 3, 3 |

- **Un tope de seis vevs engaña.** Con ese tope los neutrinos parecían no tener masa. Al integrar los campos pesados, el orden baja a 3–6.
- **Bottom:** orden 1 en los siete, pero con otra Q (la 142; el top usa la 59). La condición de compartir Q no la cumplió ninguno.
- **Tau:** orden 2 o 3.
- **μ:** de orden 5 a 8. Sigue siendo demasiado grande: 100 GeV pide un factor de 10⁻¹⁶.

**¿Puede faltar L H_u N a todo orden?** Lo busqué de dos maneras.

1. *Búsqueda al azar de una carga que lo prohíba.* Hay conjuntos con D = 0 sin μ y sin masa de neutrinos a ningún orden. Pero dejan seis pares extra sin masa. El mejor equilibrio dejó tres pares y un neutrino con masa.
2. *Programa entero exacto con cortes* (`a2cubed_51_neutrinos_benders.py`). Pregunta solo por la condición necesaria: cargas que se cancelan o no, D = 0 y masa para todos los pares. Lo lancé dos veces, 25 minutos cada una:
   una pide solo H_u sin masa (47 vueltas, 26 221 cortes) y otra solo los tres neutrinos sin masa (94 vueltas, 57 153 cortes). **Las dos acabaron por tiempo, sin solución y sin prueba de que no la haya.** No probé las dos condiciones juntas ni añadí bottom y tau.

El choque visto es entonces entre dos condiciones: **ausencia a todo orden de L H_u N (y de μ) y masa para todos los pares extra.** Es lo que falló en la búsqueda, no un teorema.

## 3. Otras salidas

### Masa de Dirac por Kähler (*heuristic*)

El término [X† L N H_u]/M² da un acoplo y ≈ √3 m₃/₂/M (Arkani-Hamed y otros, hep-ph/0006312). Una masa de 0,05 eV pide y = 2,9·10⁻¹³:

- con M = 2,4·10¹⁸ GeV, m₃/₂ ≈ 4·10⁵ GeV; con M = 1,2·10¹⁸ GeV, ≈ 10⁵ GeV;
- con m₃/₂ = 1 TeV sale solo ~10⁻⁴ eV;
- con m₃/₂ = 10¹⁰ GeV sobra un factor que piden cubrir 4–5 vevs (v = 0,1), 6–7 (0,2) u 8–9 (0,3).

**Solo sirve si W no da ya una masa mayor.** Una simetría corriente que deje pasar μ no separa los dos términos: tienen la misma carga. Lo único que los separa es que W no admite campos conjugados, y eso es justo el punto 2.

### Tabla de simetrías iguales para las tres familias

Módulo hipercarga, con Yukawas y μ permitidos. «No» quiere decir prohibido. La última columna es el mínimo de singletes quirales que piden las anomalías.

| simetría | udd | QLd, LLe, LH_u | QQQL, uude | QQu\*e\*, QLu\*d\* (dim. 6) | Majorana | N obligados |
|---|---|---|---|---|---|---|
| Z₂ paridad de materia | no | no | sí | sí | **sí** | 0 |
| Z₃ trialidad bariónica | no | sí | no | no | **sí** | 0 |
| Z₃ trialidad leptónica | sí | no | no | no | no | 3 |
| Z₃ con l = 0 | no | no | sí | sí | no | 3 |
| Z₃ B + L − 2Y | no | no | no | no | no | 3 |
| **Z₆ hexalidad** = paridad × trialidad bariónica | no | no | no | no | **sí** | 0 |
| Z₆ paridad × B + L − 2Y | no | no | no | no | no | 3 |
| Z₆ paridad × trialidad leptónica | no | no | no | no | no | 3 |
| Z₉ (dos casos, cargas de L 3 y 6) | no | no | no | no | no | 3 |

- **La hexalidad lo prohíbe todo y deja masa de Majorana.** Coincide con Dreiner, Luhn y Thormeier (hep-ph/0512163), que abrí. También prohíbe los operadores de dimensión 6 con cualquier intercambio, porque la prohibición es de carga.
- **Regla corta.** QQQL y QQu\*e\* llevan la misma carga, salvo signo, y la anomalía débil pide que tres veces esa carga sea cero módulo N. Para prohibirlos hace falta que 3 divida a N.
- **Con W cargado** la primera que lo prohíbe todo y deja Majorana es una Z₄. No está disponible aquí: en estos modelos W solo tiene carga bajo un factor Z₃. No miré sus anomalías de gravedad ni la cúbica.

## 4. Los 34 contenidos con el Modelo Estándar

Recorrí todas las Z₂, Z₃ y Z₆ de cada contenido con mi código. «Plana» quiere decir que hay D = 0 con solo el Modelo Estándar. Esto ordena por reglas de simetría y nada más; no usa los rangos de `local-a2cubed-proton`, que se están recontando.

1. **Hexalidad con todos los pares con masa: ninguno.** Las dos partes son planas a la vez en 7, 18, 27 y 32, pero sobran al menos 5, 3, 2 y 2 pares.
2. **Trialidad bariónica plana, todos los pares con masa y 0 N obligados: 7, 18, 21, 27, 32 y 47.** Protege el protón de los operadores de dimensión 5 y 6 y deja Majorana. Permite QLd, LLe y LH_u: rompe el número leptónico y la partícula más ligera no es estable.
3. **B + L − 2Y plana, tres N: 7, 11, 16, 21, 23, 31 y 51.** Tienen el mismo problema de neutrinos que aquí.
4. **B + L − 2Y con doce N: 32.** Son nueve neutrinos extra sin masa de Majorana; queda como cuestión abierta.

Los vacíos con cuenta −6 o −15 (algunos de 7, 16, 21 y 23) dejan los neutrinos sin masa a todo orden.

## Límites

- Punto 1: vale para cargas iguales en las tres familias. La parte de Green–Schwarz supone cargas enteras en todos los estados.
- Punto 2: las búsquedas son al azar. Los órdenes suponen coeficientes de orden uno y sin cancelaciones. El orden por Kähler usa solo las cargas y es una cota inferior.
- La tarea llevó cerca de cuatro horas en vez de tres, por el programa entero.
- Punto 4: la planitud se probó con elecciones al azar de componentes de los dobletes ocultos, así que «ninguno» depende de ese muestreo. Los pares se cuentan por carga, no con términos reales. Tres vacíos guardados (contenidos 31, 32 y 48) no se pudieron leer por una numeración distinta;
  esos contenidos sí están en el recorrido propio.
- Solo ejecuté los guiones de esta tarea. No corrí la batería de pruebas.

## Títulos propuestos

- R7076 (*symbolic*): An exact Z3 equal to B+L−2Y with three families and neutral W needs a net number of charged singlets equal to 3 mod 9.
- R7077 (*numerical*): The mod 9 count holds for every Z3 with neutral W of the 34 Standard Model factor contents.
- R7078 (*symbolic*): Table of family-independent Z2, Z3, Z6 and Z9 symmetries with Yukawas and mu; only hexality forbids all operators and allows Majorana masses.
- R7079 (*numerical*): No hexality vacuum with all extra pairs massive found in the 34 contents.
- R7080 (*numerical*): Flat baryon triality without forced singlets in contents 7, 18, 21, 27, 32 and 47.
- R7081 (*numerical*): Seven flat vacua of content 51 have a leading Dirac neutrino mass at effective order 3 to 6.
- R7082 (*heuristic*): A Kähler Dirac mass of 0.05 eV needs a gravitino mass near 1e5 GeV.

## Siguiente paso exacto

Contenido 47, después 27: elegir la trialidad bariónica plana con 0 N, comprobar con términos reales las masas de Majorana, y medir el orden de QLd, LLe y LH_u. Si salen de orden alto, el protón y los neutrinos quedan resueltos a la vez, sin necesidad de hexalidad.

## Ficheros

`scripts/a2cubed_51_neutrinos_{table,models,scan,search,allorders,cone,milp,benders}.py` y `data/a2cubed_51_neutrinos_*.jsonl`. El guion `milp` es un primer intento más débil (condiciones necesarias solamente); no se usa en ninguna conclusión.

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

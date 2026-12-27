# Z2 × Z6-II con el intercambio en reposo: sí hay tres familias

`opus-5.5-high`, tarea z6ii-rest, 24 de diciembre de 2026. Partida: `model/opus-5.5-high` 3d21d9d5; clase abierta por `local-adjoint-theorem`.

## Resultado

**Sí. La clase contiene modelos N = 1, sin taquiones, con niveles (2, 2, 10/3), fuera de SU(5) y con exactamente tres familias netas completas.** *Numerical, dos métodos.*

La muestra da 56 modelos con 18 contenidos distintos. En todos las cargas son enteras. No hay octetes ni sextetes.

1. Siete contenidos tienen SU(3) × SU(2) como factores separados (0–3 y 14–16). En los otros once, color o fuerza débil están dentro de un SU(3)₂ o SU(4)₂ mayor, que habría que romper.
2. **Nueve admiten un acoplo cúbico Q u H_u** (3, 5, 6, 7, 8, 9, 11, 12 y 16). De los de factores separados, solo el 3 y el 16.
3. Los 18 llevan un par (3, 2, −5/6). **Con familias impares parece inevitable**; la sección 4 separa lo demostrado de lo numérico.
4. **No hay regla de paridad general** como en Z6-I: salen una y tres familias. Queda una condicional: si F/2 no es raíz del cociente por x, las familias son pares.

Falta una comprobación independiente. Índice y motor son dos métodos, pero los escribí yo los dos.

## 1. Consistencia

x = (intercambio ν de dos bloques E₆ con giro del diagrama de otro, desplazamiento δ | nada a la derecha). η = (desplazamiento h | giro Z6-II).

* *Symbolic, a mano:* los doce sectores están bien definidos si δ², 3h² y 6 δ·h son enteros. Hay dos torsiones, t = δ·h/2 + k/2 con k = 0, 1.
* *Symbolic; visto también con el motor:* **x necesita desplazamiento propio.** Si δ está en P_I(L), el sector x contiene p = 0 y aporta ocho vectores neutros. El cociente N = 4 tiene entonces rango izquierdo 22, no 14, y el nivel 2 no es real.
  La otra torsión proyecta esos ocho, pero solo reescribe un Z6-II ordinario de un generador.
* *Numerical, lista completa sobre N(E₆⁴):* quedan dos clases de δ en el caso A y una en el B (`z6ii_rest_shifts.py`).

**Afecta a R6421.** Su segundo contraejemplo usa x sin desplazamiento y no vale como está: su rango N = 4 es 22. La afirmación se mantiene con un δ correcto, porque aquí hay 18 espectros completos sin ningún octete. Conviene cambiar el ejemplo.

## 2. Índice y motor

* El índice (`z6ii_rest_index.py`) cuenta las 14 cargas en los doce sectores. El motor (`z6ii_rest_engine.py`) usa otra derivación: deja el giro derecho como rotación y obtiene los sectores por transformaciones modulares.
* *Numerical:* coinciden carga a carga y por helicidad en 4 modelos al azar con las dos torsiones, y en los 18 contenidos. La diferencia es 0. Con la torsión equivocada va de 16 a 458.
* En los 18 el motor da N = 1, 0 taquiones, 14 vectores neutros y cierre modular por debajo de 1e-13.
* El motor mira los sectores η^b con b = 0..3, con y sin x; b = 4, 5 son sus imágenes CPT.
* Green–Schwarz se cumple en todos los modelos contados.

## 3. Qué se ha recorrido

Muestra con semilla, **no exhaustiva**: 22 000 modelos. Familias completas fuera de SU(5), en número de modelos:

| red | modelos | cocientes por x | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A, semilla 1 | 6000 | 61 | 175 | 563 | 0 | 248 | 15 | 25 |
| A, semilla 5 | 2000 | 21 | 59 | 188 | 0 | 59 | 4 | 4 |
| B, semilla 2 | 6000 | 61 | 259 | 765 | 34 | 438 | 19 | 34 |
| B, semilla 6 | 2000 | 21 | 79 | 272 | 11 | 137 | 7 | 17 |
| vecinas de A, semilla 3 | 3000 | 31 | 157 | 210 | 6 | 83 | 2 | 11 |
| vecinas de B, semilla 4 | 3000 | 31 | 172 | 316 | 5 | 142 | 5 | 11 |

El resto da 0 familias completas, no conserva el marco o solo tiene lecturas dentro de SU(5). Un modelo puede tener varias lecturas. La regla de muestreo está en `z6ii_rest_scan.py`, y las salidas en `data/z6ii_rest_scan_log.txt`.

La segunda muestra de B no dio ningún contenido nuevo. Las redes vecinas sí: 4 contenidos nuevos en los 7 aciertos añadidos al final, así que ahí la lista no está agotada.

**Fuera de la muestra:** media traslación también a la derecha en x; redes vecinas de det 192 (intercambio interior, rango 22); rangos 12 y 10; hipercarga libre y cargas fraccionarias; niveles distintos de (2, 2).

## 4. El par (3, 2, −5/6)

Un marco tiene F en I con F² = 4 y F·h entero. F/2 tiene norma 1 y las cargas de ese par (el bosón X de SU(5)), sin ninguna otra.

* *Symbolic, a mano; visto en los 18 contenidos:* **si F/2 es raíz del cociente N = 4 por x, el par es forzoso fuera de SU(5).** Su fase bajo η es 0 o 1/2. Con 0 es un bosón gauge y el grupo contiene SU(5). Con 1/2, el plano derecho que gira 180° deja un multiplete X y otro X̄.
* *Numerical:* **F/2 no siempre es raíz.** No lo es en 733 de 1010 direcciones F de 58 cocientes (`z6ii_rest_pair.py`). El par no es una propiedad de toda la clase.
* *Numerical, sin demostración:* **las familias impares solo salen cuando F/2 es raíz.**

| 10 000 modelos, familias completas fuera de SU(5) | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|---:|
| F/2 es raíz | 467 | 620 | 22 | 91 | 0 | 7 |
| F/2 no es raíz | **0** | 369 | **0** | 330 | 18 | 36 |

Formulé la regla con las vecinas de A (208 modelos sin raíz, 163 impares). Las otras tres muestras no se usaron para formularla y la cumplen sin excepción (545 y 326).

Conclusión: tres familias sin este par exigirían un modelo que rompa la regla, y no hay ninguno. No he estudiado si el par puede recibir masa.

## 5. Los 18 contenidos

Pares vectoriales además de las tres familias. L incluye el par de Higgs. Todos llevan además un par (3, 2, −5/6). «Otras raíces» son bosones con carga del Modelo Estándar fuera de su grupo.

| # | red | grupo no abeliano (nivel) | otras raíces | Q | u | d | L | e | tripletes débiles | top cúbico |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
| 0 | vecina de A | SU(2)₂ × SU(3)₁ × SU(3)₂² | 0 | 2 | 1 | 7 | 8 | 3 | – | no |
| 1 | vecina de A | SU(2)₂³ × SU(3)₁ × SU(3)₂ | 0 | 1 | 2 | 6 | 9 | 6 | – | no |
| 2 | vecina de A | SU(2)₂ × SU(3)₂² × SU(4)₁ | 0 | 0 | 3 | 9 | 10 | 3 | – | no |
| 3 | vecina de A | SU(2)₂³ × SU(3)₂ × SU(4)₁ | 0 | 2 | 3 | 11 | 10 | 7 | 2 (η⁵) | **sí** |
| 4 | B | SU(3)₂³ × SU(4)₁ | 4 | 3 | 2 | 11 | 11 | 4 | 2 (η⁵) | no |
| 5 | B | SU(2)₂ × SU(3)₂² × SU(5)₁ | 4 | 2 | 1 | 18 | 10 | 1 | – | **sí** |
| 6 | B | SU(3)₂³ × SU(5)₁ | 4 | 0 | 3 | 16 | 12 | 3 | – | **sí** |
| 7 | B | SU(3)₂³ × SU(5)₁ | 4 | 0 | 3 | 10 | 18 | 3 | – | **sí** |
| 8 | B | SU(2)₂ × SU(3)₂ × SU(4)₂ × SU(5)₁ | 6 | 3 | 0 | 6 | 22 | 0 | – | **sí** |
| 9 | B | SU(2)₂ × SU(3)₂ × SU(4)₂ × SU(5)₁ | 6 | 3 | 0 | 12 | 16 | 0 | – | **sí** |
| 10 | B | SU(2)₂ × SU(3)₂ × SU(4)₁ × SU(4)₂ | 6 | 0 | 5 | 15 | 7 | 5 | 2 (η³) | no |
| 11 | B | SU(2)₂² × SU(4)₂ × SU(5)₁ | 6 | 1 | 2 | 12 | 16 | 2 | – | **sí** |
| 12 | B | SU(2)₂² × SU(4)₂ × SU(5)₁ | 6 | 1 | 2 | 14 | 14 | 2 | – | **sí** |
| 13 | B | SU(2)₂² × SU(4)₁ × SU(4)₂ | 6 | 2 | 3 | 9 | 13 | 7 | 2 (η⁵) | no |
| 14 | vecina de A | SU(2)₂³ × SU(3)₁ × SU(3)₂ | 0 | 1 | 2 | 6 | 9 | 6 | – | no |
| 15 | vecina de B | SU(2)₂ × SU(3)₁ × SU(3)₂² | 0 | 1 | 2 | 8 | 7 | 10 | 4 (η⁵) | no |
| 16 | vecina de B | SU(2)₂ × SU(3)₂² × SU(4)₁ | 0 | 1 | 4 | 6 | 15 | 10 | 2 (η³) | **sí** |
| 17 | vecina de B | SU(3)₂³ × SU(4)₁ | 4 | 3 | 2 | 11 | 11 | 4 | 2 (η³) | no |

* **Top cúbico:** «sí» significa permitido por las 14 cargas, los sectores y el momento H. «No» significa que ninguna terna es neutra, así que está cerrado a orden cúbico. Coeficientes sin calcular (`data/z6ii_rest_top.txt`).
* **Rango:** con una sola copia de H_u la matriz genérica tiene rango 2 en los nueve casos. Esa cuenta incluye los Q y u de los pares, así que no decide si hay una sola familia pesada.
* **Tripletes:** en η³ o η⁵, según la columna. Octetes y sextetes: ninguno.
* **Rotura:** dar valor a todos los singletes deja solo las 8 raíces del Modelo Estándar. Es una cuenta de cargas, no una prueba de planitud.

Definiciones: todos en `data/z6ii_rest_models.json`; los nueve con top, autocontenidos, en `data/z6ii_rest_definitions.json` (red, giros, desplazamientos, torsión e hipercarga).

## 6. Límites

* Dos métodos, un solo autor.
* La lista de contenidos es la de una muestra.
* La regla del par con familias impares es numérica.
* No se han calculado fuerzas, vacíos ni Yukawas, por encargo. `z6ii-check` sigue con el contenido 3.
* Criterio: cumplidos los siete puntos; el 7 (resultado negativo) no se aplica.

## 7. Propuestas de registro

* **R6650** *(symbolic)* Z2 × Z6-II with the exchange at rest: the twelve sectors are consistent if d², 3h² and 6 d.h are integers (two torsions); if d lies in P_I(L), the N = 4 quotient has left rank 22 and level 2 is not real.
* **R6651** *(numerical, two methods)* The class contains N = 1 tachyon-free models at levels (2, 2, 10/3) outside SU(5) with exactly three complete net families: 18 contents in a sample of 22 000 models.
* **R6652** *(numerical)* Nine of the 18 contents allow a cubic Q u H_u by all charges and selection rules; in the other nine no weight triple is neutral.
* **R6653** *(symbolic)* If F/2 is a root of the N = 4 quotient by x, every such model outside SU(5) has a vector-like pair (3, 2, −5/6) from the untwisted sector of eta.
* **R6654** *(numerical, sample)* In 10 000 models, odd numbers of complete families outside SU(5) occur only when F/2 is a root (489 of 489); otherwise the number is even (753 of 753).
* **R6655** *(correction to R6421)* The Z2 × Z6-II example with an unshifted exchange has N = 4 rank 22; the statement survives with a proper order-2 shift.

Sin usar: R6656–R6659.

## 8. Siguiente paso

1. Comprobación independiente del contenido 3 (en marcha) y después del 16, el otro con factores separados y top cúbico.
2. Demostrar o romper la regla de R6654. Es lo que decide si puede haber tres familias sin el par (3, 2, −5/6).
3. Más redes vecinas, donde siguen saliendo contenidos nuevos.

---

# Criterio de aceptación, escrito antes de calcular

Clase: red N(E₆⁴) con parte derecha E₆ (casos A y B), x = (intercambio ν de dos bloques E₆, desplazamiento izquierdo δ; nada a la derecha), η = (desplazamiento izquierdo h; giro derecho Z6-II).

1. **Consistencia.** Condiciones exactas sobre δ, h y la torsión para que los doce sectores x^a η^k estén bien definidos, comprobadas en cada modelo. Se decide para qué δ el cociente N = 4 por x tiene
   de verdad rango izquierdo 14. Si el sector x devuelve ocho vectores neutros, el rango es 22 y el «nivel 2» visible es falso: ese δ no cuenta.
2. **Índice** por carga con los doce sectores. Se compara sector a sector con el motor modular exacto de `front_a3`, con otra derivación (sin convertir el giro derecho en desplazamiento), en al menos
   tres modelos y con las dos torsiones. Una sola diferencia lo tumba. Además Green–Schwarz exacto en todos los modelos contados.
3. **Muestra** con semilla fija y reglas dichas antes: niveles (2, 2), marco F con F² = 4 y cargas enteras (k_Y = 10/3). Se dice cuántos modelos, qué δ, qué redes. Si se amplía la regla
   (hipercarga libre, cargas fraccionarias en pares), se dice que es una ampliación. No se llama lista completa a una muestra.
4. **Un acierto exige a la vez:** N = 1; sin taquiones; niveles (2, 2, k_Y) contando los vectores de los sectores x; ningún bosón gauge con cargas del Modelo Estándar fuera de su grupo (fuera de SU(5));
   (Q, u, d, L, e) = (3, 3, 3, 3, 3) y nada más neto; Green–Schwarz; espectro completo por un segundo método igual carga a carga.
5. **De cada acierto** (o de los distintos, si son muchos): cargas enteras o fraccionarias, pares, octetes y tripletes por sector. Ahí se para: ni fuerzas, ni vacíos, ni Yukawas.
6. **Paridad.** Se dice si las familias completas fuera de SU(5) salen siempre pares, y con qué apoyo.
7. **Negativo válido:** ningún acierto en la muestra, con su alcance exacto, o una demostración.

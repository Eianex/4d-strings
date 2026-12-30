**Decisión en 4D que cambia: la condición Cero no hay que soltarla por la hipercarga. Hay cuerdas que la cumplen, con tres familias, color y fuerza débil separados y k_Y = 5/3. El precio son partículas de carga 1/2 sueltas. Ese es ahora el problema.**

# core-hyper: ¿puede una cuerda de la ley tener nuestra hipercarga?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11540 a R11553, solo propuestas. Rama `opus-5.5-high/core-hyper`. Un autor, un programa, sin revisar, a nivel árbol. Programa: [core_hyper.py](../scripts/core_hyper.py); salida: [core_hyper.txt](../data/core_hyper.txt).

## 1. En una página

**La pregunta.** La ley en cinco frases (`core-chain`) deja D = 4 y un tercio de vuelta en los tres planos. Su última frase, **Cero**, dice que ninguna cuerda girada empieza bajo cero por el lado de las cargas. Todas las cuerdas conocidas que la cumplían con tres familias tenían la hipercarga demasiado débil.

**Qué mide k_Y.** Es lo que «pesa» la hipercarga comparada con la fuerza débil. A la escala de la cuerda, k_Y = (1/α de la hipercarga) ÷ (1/α de la fuerza débil). Los datos, con solo las partículas conocidas, piden entre 1,2 y 1,3. Las cuerdas de la ley daban 17/3 ≈ 5,7.

**Paso 1. De dónde salía el 17/3.** De exigir que toda partícula de la cuerda tenga carga entera.

1. Las cargas permitidas forman una red. En ella, las longitudes al cuadrado son 2, 4, 6…
2. La hipercarga, junto con un trozo de color (2/3) y otro de fuerza débil (1/2), tiene que ser un vector de esa red.
3. Entonces k_Y/2 + 2/3 + 1/2 = 2, 4, 6…
4. Con 2 sale k_Y = 5/3. Pero un vector de longitud 2 es una fuerza más, que une color y débil en SU(5).
5. Con 4 sale k_Y = 17/3. Es el primero que los deja separados.

**Paso 2. Qué cambia si hay cargas fraccionarias atadas.** Una fuerza oculta puede atarlas como el color ata a los quarks. Su trozo, de tamaño w², también entra en la suma:

        k_Y = 17/3 − 2 × w²

Cada SU(2) oculto da hasta 1/2 de w². Un SU(4), hasta 1. **Para bajar a 5/3 hace falta w² = 2:** cuatro SU(2), o un SU(4) y dos SU(2).

**Paso 3. Qué hay en la lista completa.** 404 clases con dos líneas de Wilson y 36 con una.

| Qué se pide a las cargas fraccionarias | k_Y ÷ k_2 más pequeño con tres familias | Lo que falla |
|---|---|---|
| Que no haya | 17/3 | demasiado grande |
| Que estén todas atadas | **8/3** | todavía grande: su propia materia extra permite 1,9 como mucho |
| **Que puedan estar sueltas, y en parejas** | **5/3**, en 44 clases | la más ligera es estable |
| Atadas, con color y débil hechos de dos copias iguales | 7/6 | no hay partícula sin masa que junte las dos copias |

**La mejor cuerda** (clase 49; propongo llamarla **M53**). Fuerzas SU(3) × SU(2) × SU(2) oculto × U(1)¹². Sus fermiones con carga entera son casi los nuestros:

| Q | u | d | L | e |
|---|---|---|---|---|
| 4 − 1 | 3 | 3 | 3, más una pareja del SU(2) oculto | 3 |

Tiene seis dobletes de Higgs y masa directa para quarks de tipo up y down. Le sobran 116 fermiones de carga ±1/2, todos en parejas: 92 sin fuerza débil y 24 en dobletes débiles.

**Lo que hay que aceptar.** La carga 1/2 no puede desaparecer del todo: la partícula más ligera con ella es estable. No se ha visto ninguna.

- El LHC excluye masas de hasta 640 GeV, para cargas de 1/3 a 0,9.
- En 70 mg de aceite de silicona hay menos de 1,17 × 10⁻²² por nucleón.

Eso no prohíbe que existan. Pide que sean pesadas y que apenas queden en el universo.

**Lo primero que falla.** La masa de esas partículas. A primer orden pueden ganar masa como mucho 96 de esos 116 fermiones. Quedan 20 para términos con más campos. *Sin vacío calculado.*

**Lo que añade a la ley.** Nada a la cuenta 26 → 10 → 4. Quita un motivo para abandonarla: la frase Cero y nuestra hipercarga caben en la misma cuerda.

| | Qué |
|---|---|
| **Impuesto** | Espín, Una, Todo gira, Peldaño, Cero; las líneas de Wilson; el sitio de color, débil e hipercarga (elegido de una lista); aceptar carga 1/2 suelta |
| **Observado y usado** | las cargas de las partículas; tres familias; color y débil separados; las tres fuerzas medidas |
| **Deducido** | k_Y = 17/3 − 2w² si todo está atado; ningún caso de tres familias por debajo de 8/3 con todo atado; ninguno por debajo de 5/3 con la hipercarga en los U(1) |
| **Contraejemplo que lo tumbaría** | una hipercarga de esta lista, sin tocar las fuerzas ocultas, con tres familias y k_Y menor que 5/3; o un vector de longitud 4 con w² = 2 y tres familias |

## 2. Cuánto piden las fuerzas medidas

Un lazo, desde M_Z, con k_3 = k_2. *Estimación.*

| Escala de la cuerda | k_Y ÷ k_2, solo partículas conocidas | 1/α₂ ÷ 1/α₃ |
|---|---|---|
| 10¹⁶ GeV | 1,38 | 1,03 |
| 10¹⁷ GeV | **1,29** | 1,00 |
| 10¹⁸ GeV | 1,21 | 0,97 |

Confirma el 1,3 de `core-m50`. **Con materia extra cambia, y hacia los dos lados:**

1. Una pareja con hipercarga baja 1/α de la hipercarga. k_Y pedido: menor.
2. Una pareja de dobletes débiles sin hipercarga baja 1/α₂. k_Y pedido: mayor. Una sola, desde 1 TeV, quita 3,5 de unos 47.

He preguntado qué k_Y admite cada cuerda *con su propia materia*, eligiendo la masa de cada tipo de campo y pidiendo α₂ = α₃:

| Cuerda | Su k_Y | Máximo si las masas bajan hasta 1 TeV | Máximo si no bajan de 10¹⁰ GeV |
|---|---|---|---|
| M53 | 5/3 | 3,3 a 3,55 | **1,7 a 1,8** |
| 8/3 con todo atado (clases 28 y 31) | 8/3 | 1,65 a 1,9 | 1,35 a 1,5 |

**5/3 cabe en M53; 8/3 no cabe en la suya.** Son masas elegidas, no calculadas: solo prueba que no hay contradicción.

## 3. La cota, a mano

**Sin pedir nada a las cargas fraccionarias.** El electrón diestro no tiene color ni fuerza débil, y su hipercarga es 1. Su vector de cargas mide como mucho 2 en longitud². Luego k_Y ≥ 1. Si el electrón nace en un punto fijo, mide 4/3 y k_Y ≥ 3/2. *Conocido: Dienes, Faraggi y March-Russell, [hep-th/9510223](https://arxiv.org/abs/hep-th/9510223), sección 2.* Así que 5/3 no está prohibido de entrada, ni 1,3.

**Con todo atado.** Las cargas permitidas de una cuerda, también las masivas, forman una red. «Todo atado» quiere decir que la parte fraccionaria de la carga solo depende de la clase de la fuerza oculta. Eso equivale a que exista un peso oculto w tal que hipercarga + color + débil + w esté en la red que conservan la operación y las líneas.

1. Esa suma tiene longitud² par.
2. Si es 2, es una fuerza que mezcla color, débil y oculta. Los factores dejarían de estar separados.
3. Si es 4: k_Y = 2 × (4 − 7/6 − w²) = 17/3 − 2w².
4. Si es 6: k_Y = 29/3 − 2w² pide w² ≥ 4. Aquí el máximo es 2,5 con dos líneas y 3,17 con una. ∎

*La misma cuenta está en hep-th/9510223: su SU(10) da 22/15, y 17/3 − 2 × 21/10 = 22/15.* No es nueva.

**¿Es Cero lo que estorba?** Solo en parte. Cero deja pocas fuerzas, y con ellas poco w². Aun así, 210 de los 1123 sitios de dos líneas y 142 de los 184 de una llegan a w² = 2 o más. En esos sitios hay vectores con k_Y = 5/3, y ninguno da tres familias. **Es la materia la que falla, no la cuenta de fuerzas.**

| Con todo atado: k_Y | 8/3 | 19/6 | 10/3 | 11/3 | 25/6 | 13/3 | 14/3 |
|---|---|---|---|---|---|---|---|
| w² | 3/2 | 5/4 | 7/6 | 1 | 3/4 | 2/3 | 1/2 |
| ¿Tres familias? | sí | sí | sí | sí | sí | sí | sí |

Los valores 4/3, 5/3, 11/6, 13/6, 34/15 y 7/3 existen en la lista y no dan tres familias completas.

## 4. La búsqueda completa

**Qué se busca.** Todas las hipercargas posibles, no una lista de formas. La incógnita es un vector de hasta 11 números. Se pide que el número neto de cada tipo de campo sea exactamente el de tres familias, y nada más con mano.

**Cómo.** Tiene que haber un campo que sea Q, otro e, otro u y otro d. Cada elección es una ecuación lineal y alarga el vector. Si pasa de 5/3 se corta la rama. Lo que queda se resuelve igual, campo a campo, hasta que todo cuadra. Es completa dentro de la tolerancia numérica (10⁻⁵): ninguna rama quedó sin terminar.

| Hipercarga | Sitios con tres Q netos | Clases que pasan | k_Y más bajo |
|---|---|---|---|
| Solo en los U(1) | 272 | **44**, todas de dos líneas | **5/3, siempre exacto** |
| También dentro de las fuerzas ocultas | 272 | 114 | 1,39; ver abajo |

En la primera fila hay 464 soluciones. **Ninguna baja de 5/3.** No tengo una razón a mano para ese suelo.

**La segunda fila** exige romper esas fuerzas ocultas hasta dejar la hipercarga. Hace falta al menos un escalar neutro sin masa que toque cada fuerza usada. Con él presente, el mínimo es 1,49. Las más bajas llevan más de diez fracciones de carga distintas. No las he seguido.

**Las 464 soluciones en tipos:**

- *Solo carga 1/2:* 24 clases. M53 es una; en otras Q sale del sector del signo.
- *Sextos:* otra lectura de 13 de esas 24 clases. Son las únicas con masa directa también para el electrón. Tienen 258 fermiones fraccionarios.
- *Doceavos:* las otras 20 clases, y también lecturas de las 13.
- Todas tienen 4 − 1 dobletes Q y seis dobletes de Higgs. En todas quedan fraccionarios sueltos.

**M53 en detalle.** Notación: tres veces cada línea, y seis veces la hipercarga.

- Línea 1: (0⁸) en el primer E8; (−3, −3, −1, −1, 1, 1, −1, −1)/2 en el segundo.
- Línea 2: (−1, 1, 0, 0, 0, −1, 1, 0); (0, 0, 1, 0, 1, 0, 0, 0).
- 6Y = (0, 0, 1, 1, 1, 0, 0, 3); (−3, 3, 0⁶).
- Comprobación a mano: k_Y = 2 × (3 + 9 + 18) ÷ 36 = 5/3.
- La suma de hipercargas de los fermiones es cero: −4 + 1 (Q), +6 (u), −3 (d), +3 (L), −3 (e).

| Extra | Cuántos |
|---|---|
| Fermiones de carga ±1/2 sin color ni débil | 46 parejas |
| Dobletes débiles sin hipercarga (cargas ±1/2) | 12 |
| Pareja de Q y pareja de L del SU(2) oculto | 1 y 1 |
| Escalares: dobletes de Higgs, tripletes de carga entera, tripletes fraccionarios, solteros ±1/2 | 6, 6, 12, 48 |

Las masas a primer orden siguen el dibujo de tres planos, (m, m, 0), más lo que llene el cuarto Q (`core-m50`). El electrón no tiene término directo. Hay taquión si el toro es pequeño, L² por debajo de 1,24, como en sus hermanas. En los puntos fijos se cumple Cero.

**¿Se puede atar la carga 1/2 de M53?** No. Su SU(2) oculto da w² = 1/2 y harían falta 2. Casi todas las fraccionarias ni lo notan.

## 5. Dos copias de color y de fuerza débil

Era barato y lo he mirado. Si color y débil son la suma de dos copias (nivel 2), la cuenta del paso 1 cambia: 4/3 + 1 en vez de 2/3 + 1/2. Con todo atado,

        k_Y ÷ k_2 = 5/3 − w²

1. **w² = 0:** 5/3 con todas las cargas enteras. Tres familias en 18 clases.
2. **w² = 1/2:** **7/6 ≈ 1,17, con un solo SU(2) oculto que ata todas las cargas 1/2.** Tres familias en cuatro clases de una línea (10, 14, 25 y 34).

El segundo está muy cerca de lo que piden los datos. **Pero no se puede montar.** Para fundir las dos copias hacen falta dos escalares sin masa, uno que lleve los dos colores y otro que lleve las dos débiles. En las 2072 soluciones de la lista ninguna tiene ambos. En las clases 10, 14, 25 y 34 está el de la débil y falta el del color. *Numérico, contando todos los escalares sin masa, también los que llevan oscilador.*

No he mirado subir solo uno de los dos niveles: exigiría α₂ y α₃ distintas por un factor 2 a la escala de la cuerda.

## 6. Correcciones

- **R11104 y R11491 (`core-m50`, `core-chain`):** siguen en pie con cargas enteras. Pero «480 hipercargas con 5/3 y ninguna sirve» solo probaba las de tipo SU(5), en una línea. Hay otras formas de 5/3, y con dos líneas pasan.
- **`core-chain`, sección 1:** «todas las cuerdas con tres familias que cumplen Cero tienen una hipercarga demasiado débil» deja de ser cierto. Solo lo es con cargas enteras.
- **`core-chain`, sección 6:** la pregunta queda contestada. Sí existe una, con carga 1/2 suelta. Con todas las fraccionarias atadas, no.
- **Encargo:** «25 clases de una línea» son las que tienen tres familias enteras. Aquí he usado las 36 con color y débil.

## 7. Límites

- «Tres familias» es la cuenta neta de fermiones de una mano. No hay vacío, ni masas, ni Higgs ligero protegido.
- El máximo de 96 de 116 enciende a la vez los 66 campos neutros sin comprobar que eso sea un mínimo. Es una cota superior.
- Las ventanas de k_Y usan masas elegidas, un lazo y ningún efecto de umbral de la cuerda.
- Atar una carga 1/2 exige además que la fuerza oculta se haga fuerte. No lo he calculado en las clases de 8/3 y 7/6.
- La lista es la de `core-m50`: hijas de M50 con una o dos líneas. Tres líneas y M52 quedan fuera.
- No afirmo que M53 sea nueva. En [arXiv:1407.6362](https://arxiv.org/abs/1407.6362) hay 128 modelos Z₃ al azar con k_Y = 5/3; no sé si está entre ellos.
- Fuentes abiertas: hep-th/9510223 (texto, en parte), [2402.09932](https://arxiv.org/abs/2402.09932) y [hep-ex/0204003](https://arxiv.org/abs/hep-ex/0204003) (resúmenes). El peso de la muestra de aceite viene de una búsqueda, no del resumen.
- Comprobado: anomalías de las 440 cuerdas; una segunda función (`families` de `core_m50.py`) confirma tres familias en las 464; dos versiones de la búsqueda dan lo mismo en la clase 108. `ruff` limpio. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11540 | One loop, known particles only, k_3 = k_2: k_Y / k_2 = 1.38, 1.29, 1.21 at 1e16, 1e17, 1e18 GeV; matter with hypercharge lowers it, weak doublets without hypercharge raise it | numerical estimate |
| R11541 | Level 1, colour and weak force as separate factors, every fractional charge of the whole string bound by hidden non-abelian forces: k_Y = 17/3 - 2 w^2 when w^2 < 4, w the hidden weight; k_Y <= 5/3 needs w^2 >= 2 | symbolic; same counting as hep-th/9510223 |
| R11542 | Daughters of M50 with nothing turned below zero (404 two-line, 36 one-line classes): with every fractional charge bound the smallest k_Y with three families is 8/3 (classes 28 and 31, hidden SU(4) x SU(2)^2, one line); vectors with 5/3 and 4/3 exist and give none | numerical, complete list |
| R11543 | The same list, hypercharge in the U(1)s only, exactly three net families: 44 two-line classes have k_Y = 5/3, none less, none with one line | numerical, complete search |
| R11544 | Hence 'nothing turned below zero', three families, separate colour and weak force and k_Y = 5/3 are compatible | numerical, by R11543 |
| R11545 | M53 (class 49): SU(3) x SU(2) x SU(2) x U(1)^12, fermions Q 4 - 1, u 3, d 3, L 3 plus one pair, e 3, only fractional charge 1/2, 116 such fermions, free, in pairs, first-order up and down terms, none for the electron | numerical |
| R11546 | M53 cannot bind its half charges (w^2 = 1/2, 2 needed), so its lightest half-charged state is stable | symbolic, by R11541 |
| R11547 | First-order terms with neutral scalars make at most 96 of the 116 fractional fermions of M53 heavy | numerical upper bound, no vacuum |
| R11548 | One loop, own matter with chosen masses: M53 admits k_Y = 5/3, even with nothing extra below 1e10 GeV; the k_Y = 8/3 strings admit 1.9 at most | numerical estimate |
| R11549 | Hypercharge partly inside hidden forces: 114 classes, k_Y down to 1.39, or 1.49 when a massless neutral scalar touches each hidden force used | numerical, not followed |
| R11550 | Colour and weak force as two diagonal copies, everything bound: k_Y / k_2 = 5/3 - w^2; three families at 5/3 with whole charges (18 classes) and at 7/6 with one hidden SU(2) binding every half charge (classes 10, 14, 25, 34) | symbolic rule; numerical list |
| R11551 | None of the 2072 level-2 readings has massless scalars that join both the two colours and the two weak forces | numerical |
| R11552 | SCOPE of R11104 and R11491: the 480 hypercharges tried there are of SU(5) type; other forms of k_Y = 5/3 exist and pass with two lines | correction |
| R11553 | Measured: fractional charges from e/3 to 0.9e excluded up to 640 GeV (CMS); fewer than 1.17e-22 per nucleon in silicone oil for 0.18e to 0.82e | literature, abstracts |

R11554 a R11559 quedan libres.

**Mapa.** M53: **candidato** a comprobar, cumple la ley y tiene k_Y = 5/3; falla la carga 1/2 suelta. Clases 28 y 31 (8/3): **apartadas**, las fuerzas no cuadran. Clases 10, 14, 25, 34 (7/6): **en reserva**, falta el escalar que une los colores.

**Siguiente paso.** En M53: buscar los términos con cuatro y cinco campos que den masa a los 20 fermiones de carga fraccionaria que quedan, y ver si basta un conjunto pequeño de campos neutros encendidos que conserve la hipercarga. Si alguno queda ligero siempre, M53 cae.

## Nota al integrar (30 de diciembre, integración 66)

- Se ha repetido solo `run`: misma salida. La búsqueda y los espectros no se han repetido. La prueba rehace a mano k_Y = 5/3, las 116 cargas 1/2 y la suma de hipercargas de M53 a partir de la salida guardada.
- Las 44 clases cumplen la **versión A** de la ley. No la B: su lado izquierdo también gira (R11604).
- **M53, apartada (`core-m53`, R11640 a R11653).** Lo primero que falla no es la carga 1/2: con siete campos pueden pesar las 116. Es una fuerza B − L sin masa que nada apaga. A las 44 clases con 5/3 les sobra siempre una fuerza sobre la materia.
- **Alcance de R11551 (`core-diag`, R11585).** Vale cuando cada fuerza débil es un factor SU(2) entero. Si una es un trozo de un SU(3) oculto, hay una cuerda con los dos campos que juntan, M55.
- «Cero» se lee en los puntos fijos. Con el toro pequeño, estas hijas tienen un taquión.

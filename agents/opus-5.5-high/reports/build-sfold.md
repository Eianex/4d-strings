**Qué se ha construido:** (a) la cuerda IIA en K3 × T² dividida por un giro de orden tres que fija el dilatón de su gemela heterótica, contada partícula a partícula; (b) una cuerda IIB compacta en cuatro dimensiones cuya intensidad está clavada por una operación de orden tres, con SU(3)³, tres familias de una sola mano y la carga de tres-branas justa para una sola pila.
**Qué elección cambia:** el 3 puede sujetar el dilatón y dejar materia quiral, pero la intensidad que fija es de orden uno (1/α = 0,29 por fuerza). Clavar el dilatón con un 3 queda cerrado como origen directo de *nuestras* fuerzas; no se usará como remedio de la condición de `build-partner`.
**Qué es nuevo y qué es comprobación:** nuevo aquí, el cociente compacto (b) con su cuenta de carga y sus dos fallos, y la regla de qué giros de orden dos caben junto a este 3. Comprobación de cosas conocidas: los espectros de (a), los S-folds, las tres familias en ℂ³/ℤ₃. No he encontrado (b) publicado en dos búsquedas cortas; eso no prueba que no lo esté.

# build-sfold: un tres que sujeta la intensidad de las fuerzas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17357 a R17369, solo propuestas. Un autor, un programa, sin lector. Programa: [build_sfold.py](../scripts/build_sfold.py) (26 s). Salida: [build_sfold.txt](../data/build_sfold.txt).

## 1. La página corta

**La pregunta.** El dilatón es el campo cuyo valor decide la intensidad de las fuerzas. Si queda suelto, los cuerpos caerían de manera distinta y ya se habría visto. En vez de darle masa, ¿se puede quitar del todo?

**Paso 1. La intensidad se comporta como la forma de un dónut.** Se llama τ a un número complejo: su parte imaginaria es 4π/g², es decir 1/α. Hay una simetría exacta que cambia eléctrico por magnético y mueve τ. Son los mismos movimientos que dejan igual un dónut plano al elegir otros dos lados.

- El dónut cuadrado se deja girar 90 grados.
- El dónut hexagonal se deja girar 120 grados. En él, 1/α = √3/2 = 0,866.

Si dividimos la cuerda por el giro de 120 grados, solo queda el dónut hexagonal. *La intensidad deja de ser una elección.*

**Paso 2. La versión que se puede contar.** La cuerda heterótica tiene una gemela, la IIA en K3 × T², donde ese dónut es de verdad un trozo del espacio. El giro es allí un giro corriente. Resultado:

- Con el 3 en un solo lado, el dilatón heterótico desaparece, **pero los sectores nuevos traen un cuarto gravitino y, con él, otro campo que hace el mismo papel**. El problema vuelve con otro nombre.
- Con el 3 en los dos lados no vuelve. Queda la intensidad de la propia IIA, que para la heterótica es un tamaño.

*Regla: en toda cuerda que sabemos calcular vibración a vibración sobrevive el dilatón de esa descripción. El 3 quita el de la gemela, no el suyo.*

**Paso 3. Qué les pasa a las fuerzas.** El giro convierte un gluón en una partícula magnética. Una fuerza de una sola copia no lo aguanta: el gluón no es igual a su imagen. Hay una salida: tres copias iguales, colocadas en tres sitios, que el giro lleva de una a otra. Queda una fuerza corriente, con la intensidad de una copia: 1/α = 0,866.

**Paso 4. El 2 no cabe al lado de este 3, salvo por triplicado.** Marca en el dónut hexagonal los puntos a media vuelta: son tres, y el giro de 120 grados los baraja. Marca los puntos a un tercio: son ocho, y dos se quedan quietos.

*Un desplazamiento de carga de orden tres es compatible con el giro. Uno de orden dos, no: arrastra a sus dos imágenes.*

**Paso 5. Una cuerda entera con materia.** Uso la IIB, donde las fuerzas viven en tres-branas (hojas que llenan nuestro espacio).

1. Tomo seis direcciones cerradas, tres dónuts hexagonales.
2. Divido por θ: girar los tres un tercio de vuelta. Una pila de tres-branas en un punto quieto da SU(3) × SU(3) × SU(3) **con tres familias, una por plano, y de una sola mano**.
3. Divido por ρ: el giro que clava la intensidad, junto con un paso de un tercio en el primer dónut. Ese paso lleva cada punto quieto de θ a otro, así que las familias no se tocan.
4. Cuento la carga total, que debe ser cero. Los puntos de ρ son nueve y cada uno pone −1/3: total −3. La pila de tres familias pone +3. **Cuadra exactamente, y no sobra sitio para otra pila.**

Es una cuerda con gravedad, una supersimetría, tres familias quirales y ninguna intensidad que elegir.

**Paso 6. Por qué no es nuestro mundo.**

- **Es demasiado fuerte.** Cada SU(3) recibe un tercio de la hoja: 1/α = 0,866/3 = 0,289, o sea α = 3,5. Las nuestras necesitan 1/α de decenas a energías altas.
- **No tiene escala.** Con justo tres familias la intensidad no cambia con la energía: 9 − 3 × 3 = 0. No se forman protones.
- **No se deja romper hasta el Modelo Estándar.** Con supersimetría y el color entero, el reparto que rompe la SU(3) de la izquierda rompe también la fuerza débil.
- **Dos quarks pesados iguales, no uno.** Las masas salen (m, m, 0).

**Paso 7. Lo que sí deja.** El tirón del dilatón sobre un protón era de 700 a 4400 veces la gravedad. Sin dilatón queda el de los tamaños: tres cuartos de la gravedad, casi igual para todos los cuerpos. Mejora por mil, pero la luz junto al Sol lo sigue excluyendo si ese tamaño no pesa. *Clavar la intensidad no evita tener que sujetar los tamaños.*

## 2. Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Dualidad heterótica/IIA y S ↔ T | tomado | *literature* (Kounnas y Kumar) |
| Supersimetría entera, nivel árbol | impuesto | – |
| Espectros de la sección 3 | deducido | *numerical*, un lazo, enteros a 10⁻⁵ |
| Regla del 2 y del 3 | deducido | *symbolic* |
| Tres copias dejan una fuerza | deducido | *heuristic*; no hay descripción libre donde contarla |
| Número de Euler, carga, puntos fijos | deducido | *symbolic*, contado por dos caminos |
| El paso de un tercio y torsión discreta nula | **impuesto** | – |
| Que θ y ρ se puedan dividir a la vez con tres-branas a α de orden uno | supuesto | *heuristic* |
| Contenido SU(3)³ con tres familias | tomado para ℂ³/ℤ₃ | *literature*; anomalías comprobadas |

## 3. La IIA en K3 × T² dividida por el 3 (R17357 a R17360)

**3.1. Traducción.** S heterótica = T de la IIA = U de la IIB (tras una dualidad T en un círculo). El orden tres en T gira p_L 120° y p_R −120°. En la IIB es el giro geométrico del T². El «S-fold» heterótico con N = 2 es, pues, la IIB en un espacio de Calabi–Yau corriente, (K3 × T²)/ℤ₃. Con T y U hexagonales a la vez se puede girar solo p_L.

**3.2. Cuenta.** Red SU(3)³, giros (izquierda; derecha), K3 = T⁴/ℤ₂. Número de estados de cada helicidad, con dos signos cuando la helicidad no es cero:

| Cuerda | gravitinos | vectores | fermiones 1/2 | escalares | lectura |
|---|---|---|---|---|---|
| Sin el 3: (½, −½, 0) en los dos lados | 4 | 28 | 92 | 134 | N = 4, 22 multipletes; dilatón heterótico presente |
| A: (1/6, 1/6, −1/3; ½, −½, 0) | 3 + 1 | 16 | 44 | 62 | sector sin torcer N = 3; con los torcidos, **N = 4 con 10 multipletes** |
| B: (1/6, 1/6, −1/3) en los dos | 2 | 30 | 70 | 82 | N = 2, 29 vectoriales y 6 híper |
| B′: lo mismo, la otra IIA/IIB | 2 | 6 | 70 | 130 | N = 2, 5 vectoriales y 30 híper |

Comprobaciones: K3 × T² da los 28 y 134 conocidos. B y B′ dan (h11, h21) = (29, 5), lo esperado para este espacio. El giro (1/3, 1/3, −2/3; 0) solo da N = 6 con 16 vectores y 30 escalares, consistente con la supergravedad N = 6.

**3.3. Lo que falla en A.** El cuarto gravitino sale del sector θ⁴. Con N = 4 completa hay por fuerza un factor SL(2)/U(1), es decir otra S. No es el dilatón de la IIA. Habría que quitar ese gravitino con un desplazamiento; no lo he construido. Kounnas y Kumar (hep-th/9709061) ya tienen modelos N = 3 con el dilatón heterótico clavado en S = i, de orden dos. La idea general es, por tanto, conocida desde 1997.

**3.4. Lo que nunca se va.** El estado ψ^μ × ψ̃^ν del espacio-tiempo no siente ningún giro interno. Las dos componentes dilatón-axión de la IIA sobreviven en las cinco cuentas. En lenguaje heterótico son el tamaño T de un plano.

**3.5. Qué fija y qué no.** Los vectores RR tienen intensidad fijada por T, clavada. Los NSNS dependen todavía del dilatón de la IIA. *Argumento físico.*

## 4. Las fuerzas (R17361 a R17363)

**4.1. Una copia no.** En cargas (eléctrica, magnética), el elemento de orden tres lleva (α, 0) a (a Rα, c Rα) con c ≠ 0. Dentro de un mismo factor simple, para alguna raíz el emparejamiento c β·Rα no es cero: dos partículas sin masa no locales entre sí. Eso no es una fuerza corriente. Son las teorías N = 3 de García-Etxebarria y Regalado, sin gluones.

**4.2. Tres copias sí.** En IIB, una singularidad ADE × T² da N = 4 con τ = U. Tres singularidades iguales, permutadas mientras el T² gira, dan en el cociente una sola. 1/α = m √3/2, con m el número de órbitas en las que se reparte la fuerza. Con copias en bloque, el rango 22 limita m: a lo sumo 7 para SU(2) y 3 para SU(3), así que 1/α no pasa de 6,1 y 2,6.

**4.3. El 2 y el 3.** Un desplazamiento eléctrico de orden p es un vector v ⊗ s con s en ℤ_p². Para que ρ lo conserve, s debe ser un vector propio de una matriz con a² + a + 1 = 0 módulo p.

- p = 2: no hay solución. Las imágenes son eléctrica, magnética y diónica: el grupo pasa a ser ℤ₂ × ℤ₂ con el 3 que las rota (orden 12).
- p = 3: a = 1.
- Con cargas afinadas N veces: sí para N = 1 y 3; no para 2, 4, 6, 8, 9, 12.

Consecuencia condicionada: si el elemento de orden seis exp(2πiY) entra como desplazamiento puramente eléctrico, su parte de orden dos impide clavar S con un 3. Un giro de orden dos que no desplace cargas sí cabe (B lo contiene).

## 5. La cuerda compacta con tres familias (R17364 a R17369)

**5.1. Datos.** T⁶ de tres planos hexagonales, τ = e^{2πi/3}. En tercios de vuelta, planos 1, 2, 3 y toro de τ:

- θ = (1, 1, 1; 0).
- ρ = (1, −1, 1; −1), más una traslación t en el plano 1, con t un punto fijo del giro (un tercio de período).

Conmutan, porque (ω − 1)t está en la red. Es la teoría F en T⁸/(ℤ₃ × ℤ₃). ρ sola deja N = 3; las dos juntas, N = 1.

**5.2. Elementos.**

| Elemento | giro | qué deja quieto |
|---|---|---|
| θ | (1, 1, 1; 0) | 27 puntos de T⁶, que ρ agrupa en 9 |
| ρ | (1, −1, 1; −1) | 27 puntos, que θ agrupa en 9: S-folds de carga −1/3 |
| ρθ | (2, 0, 2; −1) | 9 dónuts, que θ agrupa en 3: teorías N = 2 fuertemente acopladas |
| ρθ⁻¹ | (0, −2, 0; −1) | nada, por la traslación: **no hay siete-branas** |

**5.3. Carga.** χ = 8 × 81/9 = 72 y χ/24 = 3. Por otro camino: 9 × (−1/3) = −3. La carga −1/3 es la publicada para el S-fold sin torsión (1512.06434; ℓ = 1 en 1602.08638). Si n de los nueve puntos usan la variante +1/3, quedan 3 − 2n/3 branas: solo n = 0 permite la pila. Sin la traslación, χ/24 = 21 y hay siete-branas.

**5.4. La pila.** Nueve branas en el recubrimiento de un punto fijo de θ, 27 con sus imágenes, 3 en el cociente. Representación regular (3, 3, 3), sin siete-branas. Contenido: 3 × [(3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3)]. Anomalías cúbicas 0, 0, 0. b = 0, 0, 0. Los U(1) anómalos se hacen pesados con los campos torcidos (conocido).

**5.5. Intensidad.** 1/α_i = Im τ / 3 = 1/(2√3) = 0,2887. Es también el punto de orden tres de Γ₀(3), el grupo que la regla 4.3 permite. Llegar a 1/α = 25 pediría juntar 29 branas enteras en una misma fuerza; aquí hay tres. No es un ajuste, es la distancia.

**5.6. Masas.** W = ε_ijk X_i Y_j Z_k. Con cualquier mezcla de los tres Higgs la matriz de los quarks es antisimétrica: (m, m, 0). Con tres etiquetas iguales a los tres planos y nada que las distinga, sale el caso malo de la regla 3 − 1 − 1.

**5.7. Rotura.** Con color entero, X = Z = 0. Entonces D = 0 exige Σ Y Y† proporcional a la identidad de SU(3)_L. O es cero, o las tres filas tienen el mismo tamaño y la SU(2) débil se rompe con ellas. *Symbolic*, con supersimetría y a nivel árbol.

**5.8. Escalares que quedan.** Sin torcer: 5 tamaños con sus axiones, 2 campos de B₂ y C₂, ninguna forma de los planos y ninguna τ. Más los torcidos. Para el tamaño común, K = −3 ln(T + T̄) y M_s/M_P ∝ T^(−3/4), así que α² = 3/4 y γ − 1 = −0,86, frente a (2,1 ± 2,3) × 10⁻⁵ de Cassini. *Heuristic.*

## 6. Con el 3 y sin él

| | Sin ρ | Con ρ |
|---|---|---|
| Intensidad | libre: un dilatón y un axión sin masa | fija: no existen |
| Gravitinos de T⁶/θ | 2 (N = 2), sin contar branas | 1 (N = 1) |
| Carga que hay que compensar | 0: no cabe una pila de tres-branas | −3: cabe una, la de tres familias |
| Materia quiral en las branas | no compacta | tres familias, una por plano |
| Axión universal para curar anomalías | sí | no: han de cancelar solas o con campos torcidos |
| Sectores nuevos | – | 9 S-folds vacíos y 3 dónuts con teorías N = 2 sin gluones libres |

*El 3 no solo quita el dilatón: su carga negativa es la que permite que haya materia.* Es el hecho físico de esta construcción.

## 7. Veredicto

**Cerrada para nuestras fuerzas, en una línea:** el valor que fija el 3 es 1/α = √3/2 por hoja, y las nuestras necesitan decenas; ningún número de hojas permitido aquí llega.

**Qué queda abierto.** El 3 puede sujetar la intensidad de la gravedad y de un sector oculto, si nuestras fuerzas vienen de siete-branas, donde 1/α es un tamaño.

**Siguiente construcción exacta.** El mismo T⁸/(ℤ₃ × ℤ₃) **sin** la traslación. ρθ⁻¹ actúa entonces solo sobre el plano 2 y el toro de τ, que forman T⁴/ℤ₃: un K3 con E6 × E6 × E6 en siete-branas. θ lo divide después. Carga 21. Hay que contar cuántas familias 27 quedan en cada E6 y qué fija su tamaño. Aviso: por dualidad debe ser la heterótica con E6³ y giro (1,1,1)/3. Allí τ es una forma del dónut heterótico, no su intensidad, así que el dilatón heterótico vuelve a estar suelto como tamaño. Merece la pena solo si la carga 21 o los S-folds dan algo que sujete ese tamaño.

## 8. Límites

- Un autor y un programa. La sección 3 es una cuenta de un lazo en un solo punto de la red.
- La sección 5 no es una teoría conforme libre: τ es de orden uno. El espectro de la pila se toma del marco perturbativo de ℂ³/ℤ₃ y se apoya en que la IIB es exacta bajo SL(2, ℤ). Los sectores de ρθ no están calculados.
- No he estudiado torsión discreta entre θ y ρ, ni flujos, ni correcciones a K.
- Rompe el esquema de la ley 26 → 10 → 4 en un punto: aquí la materia nace en extremos de branas, no en un sector girado con vacío −1/6.

## 9. Registros propuestos (en inglés)

- R17357 *Type IIA on K3 x T2 divided by a left-only order-three turn loses the heterotic dilaton but a twisted gravitino restores N = 4 and a new SL(2)/U(1) scalar* (numerical)
- R17358 *The same order-three turn on both sides gives N = 2 with (29, 5) or (5, 29) and no restored supersymmetry* (numerical, check)
- R17359 *The dilaton of the computable frame survives every inner turn; the order-three operation removes only that of the dual frame* (symbolic)
- R17360 *N = 3 strings with the heterotic dilaton fixed at S = i are known since 1997* (literature)
- R17361 *A single simple force cannot survive an order-three electric-magnetic quotient; three permuted copies leave one with 1/alpha = sqrt 3/2* (heuristic)
- R17362 *An order-three charge shift can commute with the order-three duality, an order-two one cannot and comes with its two images* (symbolic)
- R17363 *With block copies in rank 22, 1/alpha at the order-three point is at most 6.1 for SU(2) and 2.6 for SU(3)* (symbolic, given R17361)
- R17364 *F-theory on T8/(Z3 x Z3) with a third-period shift has chi = 72, three-brane charge 3 and no seven-branes* (symbolic)
- R17365 *That charge is saturated by one stack at a C3/Z3 point: SU(3)^3 with three chiral families and fixed coupling* (heuristic)
- R17366 *There 1/alpha = 1/(2 sqrt 3) for each SU(3) and the one-loop running vanishes for exactly three families* (symbolic)
- R17367 *Its quark masses are (m, m, 0) for any mixture of the three Higgses* (symbolic)
- R17368 *With unbroken colour and supersymmetry D = 0 forbids breaking SU(3)_L without breaking weak SU(2)* (symbolic)
- R17369 *With the dilaton removed the common size still pulls with alpha^2 = 3/4 and misses Cassini if massless* (heuristic)

R17370 a R17376 quedan libres.

## 10. Referencias abiertas

- C. Kounnas, A. Kumar, hep-th/9709061 (resumen, introducción y pasajes sobre S = i).
- I. García-Etxebarria, D. Regalado, 1512.06434 (resumen y la sección de cargas); 1611.05769 (resumen).
- O. Aharony, Y. Tachikawa, 1602.08638 (secciones 1 y 2, tabla de cargas).
- G. Aldazabal, L. Ibáñez, F. Quevedo, A. Uranga, hep-th/0005067 (resumen e introducción).
- S. Sethi, C. Vafa, E. Witten, hep-th/9606122 (resumen).
- Y. Gautier, C. Hull, D. Israël, 1906.02165 (resumen).
- S. Giacomelli, R. Savelli, 2304.11148 (resumen): S-folds locales con N = 1.

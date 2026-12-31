**Qué se ha construido:** la matriz de masas de los quarks ligeros de M30, en el vacío guardado S1a, con acoplos de cuatro campos calculados en la cuerda. Ningún coeficiente es libre.
**Qué predicción cambia:** el polo de 1/6 sí llega a los quarks ligeros en M30, pero a través de Higgs que en S1a son pesados. Los dos Q ligeros quedan sin masa de tipo up. En los down aparece una sola masa, con un solo campo encendido, y su doblete **no** es el del top: eso va contra lo observado.
**Qué es nuevo y qué es comprobación:** nuevos son los dos números universales de los acoplos de M30, su reparto entre polos y la matriz de S1a. La fórmula de cuatro campos ya estaba (`m30-couplings`), con el coeficiente que después usó también `m43-proton`. La idea de que se tomaban «de orden uno» solo vale para los términos de cinco campos o más.

# build-mix: ¿da masa a los quarks ligeros el estado de nivel 1/6? (R17118 a R17125 propuestos)

`opus-5.5-high` (Opus 5.6), 31-12-2026. Rama `opus-5.5-high/build-amp`. Un autor, nadie lo ha revisado. Nivel árbol, supersimetría sin romper.

## 1. La página corta

**La pregunta.** Los dos quarks ligeros de M30 no tienen masa a primer orden. ¿Se la da la partícula pesada de nivel 1/6 que encontró `build-amp`?

**Paso 1. Cómo una partícula pesada da masa a una ligera.** Un quark y un Higgs se unen un instante en una partícula pesada R. R se deshace en otro quark y un campo S. Si S tiene un valor fijo en todo el espacio, queda un quark, otro quark y un Higgs: eso es una masa. Su tamaño es

y = (número) × g × S / M_P.

M_P = 2,435 × 10¹⁸ GeV es la masa de Planck reducida.

**Paso 2. El número sale de la cuerda.** Hay que sumar todas las partículas pesadas posibles, no solo la primera. La suma es el choque completo con energía cero. En M30 solo salen dos números para los quarks:

1. Si todo pasa por niveles de tercios: 7,743 / √6 = **3,161**.
2. Si entran sextos y tercios: 9,756 / √6 = **3,983**.

Cuando los quarks o los Higgs vienen en copias iguales, ese número se reparte entre ellas. Lo que no cambia es la suma de los cuadrados.

**Paso 3. ¿Cuánto pone la primera partícula?** En el segundo caso:

- el nivel 1/6 solo da g² / M_R, exactamente lo que decía la idea del encargo;
- la suma entera es 1,63 veces más;
- así que la partícula de 1/6 pone el 61 %, la de 1/3 el 31 % y todas las demás el 8 %.

**Paso 4. ¿Qué pasa en M30?**

- **Quarks up ligeros.** El polo de 1/6 está ahí: une los dos Q ligeros con cuatro u, si se enciende el campo 443, que en S1a está encendido. Pero lo hace con los Higgs 103 y 129, y en S1a esos dos son pesados. El Higgs ligero no los contiene. **La masa es cero** hasta cuatro campos.
- **Quarks down.** El camino va por el nivel 1/3. Una sola combinación recibe masa, con y entre 0 y 0,0093 según la dirección del Higgs; la mitad de las direcciones queda por encima de 0,0069.
- **El problema.** Ese quark down pesado se empareja sobre todo con los dos Q ligeros. La parte que comparte con el top es 0,28 de 1. En la naturaleza, el quark pesado de abajo y el top son pareja casi perfecta: ese número es casi 1.

**Conclusión.** El mecanismo existe y su número está fijado. En S1a no explica los quarks ligeros. Un vacío que lo use necesita que el Higgs ligero contenga a 103 o a 129. *Esa condición es nueva y se comprueba sin conocer ningún coeficiente.*

## 2. ¿Existe el acoplo? (encargo 1)

- Los cuatro campos son quirales, así que el término es del superpotencial. En la amplitud ψ ψ S h con quarks de la misma mano, el intercambio de una fuerza o de un gravitón no aparece, porque conserva la mano. El intercambio de un campo sin masa pediría un término de masa, que no hay. No queda nada que restar.
- Regla de cargas: las izquierdas suman cero y el momento H suma (1, 1, 1) más un vector unidad en un plano a. Las derechas suman menos una raíz de E6 con parte en ese plano.
- En M30 dos términos de S1a tienen un polo sin masa en las funciones Gamma: Q290 d230 H155 con 96, y Q290 d232 H154 con 93. Su coeficiente c es cero (10⁻¹⁶). El acoplo es **cero**, no desconocido. `m30-couplings` los había dejado sin calcular y sin usar.

## 3. El número (encargo 2)

W contiene λ₄ Q d S h, con

λ₄ = (g² / M₁) × c × G = (g / M_P) × c × G, y G = Π Γ(1 + l_i) / Π Γ(−r_i).

- l y r son los exponentes de las tres parejas de campos, los de `build-amp`. M₁ = g M_P.
- c es el peso de la raíz en la derivada del plano a. En los planos de 1/6, la suma de c² de cada doblete de copias es 1/6. En el de 1/3, cada multiplete de cuatro suma 1/3. *Numérico, 9 cifras, dos orientaciones.*
- La normalización la fija el polo de los gluones del mismo correlador, y coincide con la usada antes en el repositorio.
- **Comprobación cruzada:** c² = L es justo lo que hace falta para que el primer polo dé g · g / M_R con los acoplos g de `build-amp`. Con L = 1/6: (1/√6) × 6 = √6 = M₁ / M_R.

**En E8 × E8 × E6.** He fijado un quark del sector 1 y he buscado todos sus acoplos con uno de cada sector 0, 2 y 3. Son 240. En todos, G es 9,7558, 6,5039 o 3,2519: proporción 3 : 2 : 1 según las cargas. El valor es el mismo en los 24 órdenes posibles de los campos. El primero es Γ(1/3) Γ(1/6) / [Γ(2/3) Γ(5/6)].

| G | Niveles que se abren | Primer polo | Resto |
|---|---|---|---|
| 9,7558 (sectores 0, 1, 2, 3) | 1/6, 1/3, 1/2 | 1/6: 6,00 (61,5 %) | 1/3: 3,00 (30,7 %); desde 7/6: 7,7 % |
| 7,7432 (sectores 0, 2, 2, 2) | 1/3 en los tres canales | 1/3: 3,00 + 3,00 (77,5 %) | desde 4/3: 22,5 % |

El reparto entre canales depende de qué variable se deja quieta al sumar. El total no.

## 4. M30 (encargo 3)

La red y las cargas de M30 cumplen lo mismo: P² = 2, R² = 3/4, exponenciales puras. La fórmula vale tal cual. Entre los quarks impares hay 15 entradas (Q, d) y 16 (Q, u) con algún acoplo de cuatro campos o con el polo de coeficiente cero.

**Los que tienen su campo S encendido en S1a** (entre paréntesis, el sector; los números son los de `m30_engine`):

| Quarks | Higgs | S | Nivel más bajo | Suma cuadrática sobre copias |
|---|---|---|---|---|
| Q ligeros (0) con u 228, 229 (2) | 103 (1) | 443 (3) | **1/6, en Q con H** | 3,983 por Q |
| Q ligeros (0) con u 394, 395 (2) | 129 (1) | 443 (3) | **1/6, en Q con H** | 3,983 por Q |
| Q ligeros (0) con u 316, 317 (2) | 338, 339 (2) | 176 (2) | 1/3 | – |
| Q ligeros (0) con d 224, 225 (2) | 332 (2) | 283 (2) | 1/3 | 3,161 por Q |
| Q ligeros (0) con d 233 (2) | 324, 325 (2) | 283 (2) | 1/3 | 3,161 por Q |
| Q pesado (2) con d 224, 225, 232, 233 (2) | 324, 325, 330, 332 | 31, 58 (0) | 1/3 | – |
| Q pesado (2) con u 228, 229, 394, 395 (2) | 338, 339, 164, 165 | 20 (0) | 1/3 | – |

El estado de 1/6 con cargas de Higgs (Q con d) no aparece en ningún acoplo de esta lista. El que cuenta es el de Q con H, que lleva color.

**La matriz.** Uso los valores de «X of one point» guardados. En esa escala, |S| = √X × M₁ / (4π), así que y = (número) × g² √X / (4π). Con α = 1/25:

| | Higgs ligeros (3 y 3 direcciones) | Campos ligeros | Filas de cada Q, sumando los Higgs ligeros |
|---|---|---|---|
| up | 164, 245, 246 | 5 u | Q45: 0; Q71: 0; Q287: 0,709 |
| down | mezcla de 324, 325, 328, 330 y todo 332 | 123, 153, 233, 406, 407 | Q48: 0,0082; Q74: 0,0079; Q290: 0,0034 |

- 224 y 225 son pesados en S1a. De los down ligeros, solo el 233 tiene acoplo con estos Higgs. Por eso hay **una** masa down y no dos: rango 1 en las 200 direcciones del Higgs probadas.
- Tamaño: mediana 0,0069, máximo 0,0093. Sale igual con tres orientaciones de las copias, salvo un 1 % en la mediana.
- La parte del Q del top en ese quark: mediana 0,28 y entre 0,02 y 0,38.
- Precisa a `m30-couplings`: allí el bottom se buscó en d406 y d407, y sigue en cero. Hay otra masa down, por 233, con un solo valor.

**Elegido y deducido.** Elegidos: la cuerda, la hipercarga, la paridad, los 19 campos encendidos, sus valores y α. Deducidos: los números, los ceros, el rango. Medidas reproducidas: ninguna.

## 5. La misma cuerda sin el 3 (encargo 4)

Todos los acoplos de la tabla usan el sector 1 o tres campos del sector 2. *Argumento por sectores; no he construido las otras cuerdas.*

1. **Solo el 2:** no hay sectores 1 ni 2. Desaparecen todos los acoplos de la tabla, y también la materia de una sola mano.
2. **Solo el 3:** pueden quedar los de tipo 0, 2, 2, 2, con el mismo G = 7,743. El primer polo está en 1/3.
3. **El 2 y el 3:** se añaden los de sectores 0, 1, 2, 3, con G = 9,756 y primer polo en 1/6. En M30 son las entradas de los Q ligeros con u 228, 229, 394 y 395.

La marca propia del 2 × 3 en las masas es ese segundo número: 9,756 / 7,743 = **1,26** veces el primero, a igual valor de S. *No es una medida posible hoy: los valores de S se eligen.*

## 6. Límites

- S1a es una dirección con D = 0, no un vacío. Sus valores son un punto entre muchos.
- Quedan tres parejas de Higgs ligeras. Cuál sobrevive depende de términos de cinco o más valores, sin calcular. Las 200 direcciones son un sorteo acotado para no elegir una.
- No he incluido correcciones a la normalización de los campos con valores encendidos.
- No he mirado S1b y S1c con la matriz; sus acoplos sí están en la lista.
- La orientación de las copias guardada en S1a es una elección. He probado tres.

## 7. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17118 | symbolic | *Four-field superpotential couplings are (g/M_P) c G at tree level, G a ratio of Gamma functions of the charge products; no massless exchange has to be subtracted* |
| R17119 | numerical | *For the turn (1,1,2)/6 the squared picture-changing weights sum to 1/6 per doublet of copies in the planes turned 1/6 and to 1/3 per quartet in the plane turned 1/3* |
| R17120 | numerical | *In E8 x E8 x E6 with exp(2 pi i Y) the 240 couplings of one sector-1 quark with sectors 0, 2, 3 have G = 9.7558, 6.5039 or 3.2519, equal in all 24 orders* |
| R17121 | numerical | *In M30 every non-zero four-field quark coupling has G = 7.7432 (first pole 1/3) or 9.7558 (first pole 1/6); with G = 9.7558 the 1/6 pole alone is g^2/M_R, 61.5 per cent of the total* |
| R17122 | numerical | *The couplings Q290 d230 H155 with field 96 and Q290 d232 H154 with field 93 of M30 vanish: their Gamma functions have a massless pole but the coefficient is zero* |
| R17123 | numerical | *In the stored direction S1a the two light quark doublets get no up-type mass through four fields: the couplings with a 1/6 pole use the doublets 103 and 129, which are heavy there* |
| R17124 | numerical | *In S1a exactly one down-type quark gets a mass with one value, through d233, Yukawa coupling at most 0.0093 at the stored point with alpha = 1/25* |
| R17125 | numerical | *The doublet of that quark holds the top's doublet with amplitude 0.28 (median over light Higgs directions), against the nearly complete top-bottom pairing observed* |

R17126 y R17167 a R17176 quedan libres. Precisión propuesta para R10322 y para el texto de `m30-couplings` sobre el bottom: «cero hasta cuatro campos para d406 y d407».

## 8. Siguiente paso exacto

Buscar en M30, por cargas y rango exacto, si hay una elección de campos encendidos en la que el Higgs ligero contenga a la vez a 245 o 246 (el top) y a 103 o 129 (los Q ligeros, por el polo de 1/6), con 443 encendido. Es una pregunta de sí o no sobre la matriz de ocho por ocho de los Higgs, sin ajustar masas. Si la respuesta es no, M30 no puede usar el 1/6 para sus quarks ligeros.

## 9. Archivos

`scripts/build_mix.py` (lista de acoplos: medio minuto; `matrix`: menos de un minuto), `scripts/build_amp.py quartic` (dos segundos), salida en `data/build_mix.txt`. Usa `m30_quartic.py` y `m30_masses.py` sin cambiarlos. `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** M30: **sin cambio de estado**; S1a deja sin masa up a los dos Q ligeros y empareja mal el down pesado.

# R1600–R1608 · Frente A-sexto: de dónde sale el ⅙ que falta, cómo suplirlo y qué dice de k_Y

Registros R1600–R1608 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_a_sixth.py`](../src/strings4d/front_a_sixth.py), que usa el motor exacto de
[`front_a3.py`](../src/strings4d/front_a3.py) y los modelos de [`front_a5.py`](../src/strings4d/front_a5.py).
Pruebas: [`tests/test_front_a_sixth.py`](../tests/test_front_a_sixth.py). Las rápidas tardan unos 30 s;
las funciones de partición exactas (ℤ₆ y ℤ₁₂) y el espectro del modelo B necesitan `STRINGS4D_SLOW=1`.
Responde a tres preguntas del propietario sobre [front-b-10.md](front-b-10.md) (R1295) y
[front-a-5.md](front-a-5.md) (R1145), con la ayuda de front-a-6 (R1150–R1153, `notes/front-a-6.md` en la rama
`opus-5.5-high/front-a-6`).

## La idea en un párrafo

Front-b-10 demostró que, con el plano del espacio-tiempo dentro de D₄, ningún elemento 6A admite
SU(3) × SU(2) × U(1) en un mismo bloque SU(6): el ajuste de niveles falla siempre por ⅙. Aquí
localizamos ese ⅙. **Es una anomalía ℤ₂ que vive en el sector ½**: el subgrupo de orden 3 está bien,
el de orden 2 no. Y lo lleva consigo la propia hipercarga: el elemento exp(2πiY) tiene
Y² = ½ + ⅓ = ⅚, que es ⅙ más un múltiplo de ⅓. **El arreglo natural existe**: el mismo elemento de
Weyl admite levantamientos de orden 12, y en ℤ₁₂ el ⅙ ya no es un fallo. El motor exacto lo confirma:
modelos consistentes (invariancia modular, N = 1, sin taquiones) con el color y el isospín en un solo
SU(6) y el plano en D₄. Pero en todos los que hemos calculado los dobletes de quarks salen en pares
vectoriales: **cero quarks quirales**. Los demás candidatos son callejones, cada uno decidido con
código. Sobre k_Y: **25/3 no es 5 × 5/3**. Hay una fórmula exacta que lo explica:
k_Y = 2·(Z² − ½ − ⅔·(1 + h)), donde Z es un vector de la red que mide la cuantización de la carga
y h el número de grupos SU(3) ocultos que confinan las cargas fraccionarias. En el modelo B, Z² = 6
y h = 1, lo que da 25/3. En la lectura de front-a-6, Z² = 4 y h = 2, lo que da 3. Los 72 estados de
carga fraccionaria son todos tripletes de un SU(3) oculto: 72 = 3 × 24, con el 3 del color oculto, no
de la familia.

| Registro | Contenido | Confianza |
|---|---|---|
| R1600 | El ⅙ es una anomalía ℤ₂ del sector ½; exp(2πiY) lleva el mismo ⅙ (Y² = ⅚) | comprobado con código (aritmética y motor exacto) |
| R1601 | Levantamientos de orden 12: cumplen el ajuste ℤ₁₂; cierran con N = 1 y sin taquiones | comprobado con código |
| R1602 | En los modelos ℤ₁₂ calculados, cero dobletes de quarks netos | comprobado con código (barrido parcial) |
| R1603 | Callejones: desplazamientos y líneas de Wilson, otro levantamiento o cociclo, segundo giro, reescalar el plano, D₄⁶, Fricke | comprobado con código; (b) y (c) son argumentos estándar |
| R1604 | k_Y = 2·(Z² − ½ − ⅔·(1 + h)), Z en la red: escalera de valores de k_Y | comprobado con código; la deducción es un argumento en papel |
| R1605 | Modelo B: Z² = 6, h = 1 ⇒ 25/3; front-a-6: Z² = 4, h = 2 ⇒ 3; «5 × 5/3» es numerología | comprobado con código |
| R1606 | Los 72: 27 del sector ½ y 45 del ⅙; todos tripletes de SU(3)_b4; no 3 × 24 de familia | comprobado con código |
| R1607 | Veredicto | argumento físico |
| R1608 | Visto en dos pasos, el arreglo ℤ₁₂ cambia N por su vecina de Kneser, que vuelve a ser A₅⁴D₄ | comprobado con código |

## 1. Lo básico: el ajuste de niveles y el ⅙

**El modelo.** Es el de front-a-4, front-a-5 y front-b-10. La cuerda es heterótica: 22 bosones
izquierdos internos se mueven en la red L = N ∩ F⊥, donde N = N(A₅⁴D₄) es la red de Niemeier y F es
el plano del espacio-tiempo. Los 6 bosones derechos viven en R = A₂ ⊕ D₄ y los gira el giro Z6-II, de
ángulos ⅙, ⅓ y ½. El elemento del orbifold es g = (exp(2πi V·p), θ_R). Aquí V es un desplazamiento
de la izquierda: cada estado de momento p gana la fase e^{2πi V·p}. Escribimos V en doceavos: la
entrada 5 significa 5/12.

**Ajuste de niveles.** Para que la cuerda sea consistente, la función de partición debe ser
invariante bajo los cambios de forma del toro τ → τ + 1 y τ → −1/τ (invariancia modular). Para un
ℤ_n esto exige, entre otras cosas, que la energía de los sectores torcidos esté bien cuantizada. Con
un desplazamiento V y un giro derecho supersimétrico, la condición se reduce a una sola cuenta:

  n·V²/2 debe ser entero (más condiciones sobre la red, que aquí se cumplen).

Para n = 6 eso es 3V² ∈ ℤ, es decir, V² ∈ ℤ/3: «V² múltiplo de ⅓». Ejemplo: V² = 2 cumple
(3 · 2 = 6); V² = 13/6 no cumple (3 · 13/6 = 13/2). **«Falla por ⅙»** quiere decir V² = ⅙ + k/3: el resto
de dividir V² entre ⅓ es ⅙. En doceavos al cuadrado (unidad 1/144), ⅓ = 48/144 y ⅙ = 24/144. Por eso el
código mira 144·V² módulo 48: 0 es consistente; 24 es el fallo de ⅙.

## 2. R1600: el ⅙ es una anomalía ℤ₂ del sector ½

**La cuenta.** ℤ₆ tiene un subgrupo de orden 2, generado por g³, y uno de orden 3, generado por g². Cada
subgrupo cíclico debe cumplir su propio ajuste de niveles (Vafa, Nucl. Phys. B273 (1986) 592). El
elemento g^d tiene desplazamiento d·V y orden 6/d, así que la condición es (6/d)·(dV)²/2 ∈ ℤ, es decir,
3d·V² ∈ ℤ. Con V² = ⅙:

* d = 2 (orden 3, el sector ⅓): 6·⅙ = 1, entero. **Bien.**
* d = 3 (orden 2, el sector ½): 9·⅙ = 3/2, no entero. **Falla.**
* d = 1 (todo ℤ₆): 3·⅙ = ½, no entero. Falla.

Así que el ⅙ vive entero en el sector ½. *(Código: `anomaly_split`.)*

**El motor exacto lo confirma** *(`sector_anomaly`)*. Tomamos un levantamiento de R1295 (perfil P1,
bloque 3 + 2 + 1 impar, plano en D₄, V² = 456/144 ≡ ⅙ mód ⅓). Las 36 funciones de partición Z(gᵃ, gᵇ)
fallan el cierre con defecto 2. Restringidas a los pares del subgrupo ⟨g²⟩ cierran a 2·10⁻¹⁵, y
restringidas a ⟨g³⟩ fallan con defecto 2. *(Comprobado con código.)*

**La hipercarga lleva el ⅙.** El elemento del Modelo Estándar de SU(6) (front-a-5, R1140) es exp(2πiY),
con Y = (−⅓, −⅓, −⅓, ½, ½, 0). Su norma es

  Y² = 3·(⅓)² + 2·(½)² = ⅓ + ½ = ⅚ = ⅙ + ⅔,

así que Y² ≡ ⅙ (mód ⅓). **Tomado como desplazamiento de orden 6, exp(2πiY) falla el ajuste de niveles
por exactamente ⅙.** Y el ⅚ es el famoso k_Y = 5/3 de la unificación, porque k_Y = 2Y². Entre los 12
elementos MS de SU(6), los 6 que difieren de exp(2πiY) por el centro ℤ₃ tienen el mismo ⅙. Los otros 6
llevan además el −1 del centro ℤ₂ y tienen V² ≡ 0. *(Código: `sm_element_norms`.)* Así que el ⅙ es un
asunto ℤ₂: se activa o se apaga con el ℤ₂ del centro. En la familia S de front-a-5 lo compensa la parte
de D₄. En los elementos 6A con el plano en D₄ (R1295) la aritmética no deja compensarlo.

## 3. R1601: el arreglo, levantamientos de orden 12

**La idea.** Un elemento de Weyl g de orden 6 tiene muchos levantamientos al álgebra de vértices de la
red, uno por cada μ fijo por g: V = Kostant + μ. R1295 solo miró los de **orden 6** (6V ∈ N). Pero un
levantamiento puede tener orden 12: es el fenómeno estándar de «doblado de orden» de los levantamientos
de automorfismos de red. Entonces el grupo es ℤ₁₂, g⁶ es un desplazamiento puro de orden 2 (un ℤ₂ que
no toca a los derechos), y la condición pasa a ser 12·V²/2 = 6V² ∈ ℤ, es decir, V² ∈ ℤ/6. **Un V² ≡ ⅙
(mód ⅓) la cumple.** En el lenguaje de §2, el subgrupo de orden 2 se convierte en uno de orden 4, y su
anomalía desaparece. *(Código: `anomaly_split(…, 12)`: todos los subgrupos de ℤ₁₂ cumplen.)*

**Cuántos hay.** Recorremos todos los levantamientos (cualquier paridad, 12V en N) de los dos perfiles
de front-b-10 que tienen un bloque (2, 1⁴) y fijan el plano en D₄:

* P1 = (6)(6)(3,3)(2,1⁴) | trasposición en D₄;
* P2 = (6)(6)(1,2,3)(2,1⁴) | 3-ciclo en D₄.

Por perfil *(código: `order12_census`)*:

| orden | 144·V² mód 48 | paridad del bloque MS | número | ¿consistente? |
|---|---|---|---|---|
| 6 | 24 | impar | 373 248 | no (R1295) |
| 12 | 0 | mixta | 279 936 | sí (ℤ₁₂) |
| 12 | 24 | mixta | 279 936 | sí (ℤ₁₂) |
| 12 | otros | cualquiera | resto | no |

Todos los de orden 6 fallan por ⅙, que es R1295 otra vez. Los de orden 12 consistentes tienen siempre un
bloque MS de **paridad mixta**: el color y el isospín llevan doceavos de paridad distinta.

**Motor exacto ℤ₁₂.** El motor de front-a-3 admite n = 12 sin cambios; el giro derecho tiene orden 6.
Los cuatro representantes más cortos son uno por clase de 144V² mód 48 y por perfil (`Z12_REPS`; por
ejemplo, P1_0 = (ρ/6, ρ/6, (5,1,−3,7,3,−13), (4,−2,1,1,4,−8); (0,4,−2,−2))). Resultado:

| modelo | cierre (144 pares) | N | taquiones | grupo no abeliano |
|---|---|---|---|---|
| P1_0 | 7·10⁻¹⁵ | 1 | 0 | SU(3) × SU(2) × SU(2) |
| P1_24 | 6·10⁻¹⁵ | 1 | 0 | SU(3) × SU(2) × SU(2) |
| P2_0 | 5·10⁻¹⁵ | 1 | 0 | SU(3) × SU(2) × SU(3) |
| P2_24 | 5·10⁻¹⁵ | 1 | 0 | SU(3) × SU(2) × SU(3) |

*(Comprobado con código.)* **El ⅙ se puede suplir:** con un ℤ₂ de desplazamiento metido dentro del
propio levantamiento, hay modelos consistentes con SU(3) × SU(2) dentro de un solo SU(6) y el plano en
D₄. Es exactamente la obstrucción de R1295, levantada.

**Otra forma de verlo** *(argumento físico)*. Orbifoldar por ℤ₁₂ es lo mismo que orbifoldar primero por
el ℤ₂ = ⟨g⁶⟩ y después por el ℤ₆ que queda. El primer paso es un desplazamiento puro de orden 2, W = 6V,
y cambia la red de Niemeier por una vecina de Kneser: N′ = N₀ ∪ (N₀ + W), donde N₀ son los vectores de N
con W·λ entero. **R1608: ¿qué red es N′?** Contamos sus raíces (vectores de norma 2) por clases de
pegado *(código: `neighbour_roots`)*: 128 de N₀ y 16 nuevas en N₀ + W, 144 en total. Una red de Niemeier
con 144 raíces tiene número de Coxeter 144/24 = 6, así que es A₅⁴D₄ o D₄⁶. Como N₀ conserva tres bloques
A₅ enteros y D₄⁶ no tiene ningún A₅, **N′ vuelve a ser A₅⁴D₄**. El bloque MS se rompe en A₃ + A₁ (12 + 2
raíces), y con las 16 nuevas forma un A₅ nuevo (30 = 12 + 2 + 16). Así que el arreglo no lleva a otra
red de Niemeier: **vuelve a pegar la misma de otra forma**. En N′ el elemento tiene orden 6 y ajuste de
niveles, de modo que, por R1295, ya no puede ser un levantamiento de un elemento con forma 6A de N′. El
precio del arreglo es justo ese: el «6A» pasa a ser un ℤ₂ escondido.

## 4. R1602: pero sin quarks quirales

Llamamos Q al número neto de dobletes de quarks: (3, 2) menos (3̄, 2) entre los fermiones de helicidad
+½. En los cuatro modelos de §3, **Q = 0**. Sector a sector (P1_0):

| sector | contenido |
|---|---|
| sin torcer | (8,1) + (1,3) + (3,1) + (3̄,1) + 79 singletes (gauginos incluidos) |
| g⁶ (el ℤ₂ puro) | **(3,2) + (3̄,2)** + 2 (1,2) |
| g³, g⁴, g⁵, g⁸, g⁹, g¹¹ | solo singletes |
| g, g², g⁷, g¹⁰ | nada sin masa |

El único (3, 2) sale en el sector del ℤ₂ puro y viene con su conjugado: es un par vectorial. La razón
probable *(argumento físico)*: en un bloque MS de paridad mixta, las raíces (3, 2) tienen fase impar en
doceavos (en P1_0, 3/12 = ¼), que no coincide con ningún ángulo del giro derecho (sextos). Así que ningún
sector con giro derecho las proyecta de forma quiral, y solo las recoge el sector sin giro derecho, g⁶,
que no distingue helicidades.

**Barrido.** Para P1 recorremos las 48 clases de bloques MS de paridad mixta (salvo el S₄ que permuta sus
cuatro entradas fijas). Para cada una completamos con el V más corto que cumple ℤ₁₂ y calculamos el
espectro exacto (`z12_report`). **Las 48 clases dan lo mismo**: N = 1, grupo SU(3) × SU(2) × SU(2) por
U(1), Q = 0 y un contenido neto de 138 singletes, sin ningún estado coloreado ni doblete quiral. *(Comprobado con código; el barrido fija los otros bloques en la
compleción más corta.)*

**Consecuencia.** Ningún modelo ℤ₁₂ calculado tiene tres familias, así que **no hay conexión con la
lectura k_Y = 3 de front-a-6**: allí hacen falta tres (3, 2) netos, y aquí no hay ninguno.

## 5. R1603: los demás candidatos, uno por uno

**(a) Un desplazamiento derecho o una línea de Wilson discreta.** El giro derecho no deja fija ninguna
dirección: det(1 − θ_R) = 12 ≠ 0 *(código: `right_shift_is_conjugation`)*. Un desplazamiento derecho w
se escribe entonces w = (1 − θ_R)x, y trasladar el toro derecho por x lo elimina. Es el lema de Coxeter
de front-b-10 (R1290). **No aporta nada.**

**(b) Un desplazamiento izquierdo extra, otro levantamiento, otro cociclo.** Todos los levantamientos
de g son ĝ·exp(2πi w·p) con w cualquiera. Conjugar por el toro cambia w en (1 − g)x, así que solo cuenta
la parte de w fija por g. Esa parte es un cambio de μ, y R1295 ya recorrió todos los μ de orden 6.
Cambiar el cociclo es lo mismo: otro carácter de la red, es decir, otro w. **Lo único nuevo que puede dar
un w es el orden 12, y eso es §3.** *(Argumento estándar; la enumeración es la de R1295 y la de §3.)*

**(c) Un segundo giro.** Con un ℤ₂ independiente, el grupo ℤ₆ × ℤ₂ contiene todavía el subgrupo cíclico
⟨g⟩, y el ajuste de niveles se exige subgrupo a subgrupo (Vafa 1986). La torsión discreta de ℤ₆ × ℤ₂
solo cambia fases entre sectores de elementos distintos; no arregla el de un elemento. **Callejón**,
salvo que el ℤ₂ sea g⁶, que es §3.

**(d) Una contribución del sector ⅙.** En el marco del desplazamiento, la parte derecha de cada sector
torcido tiene su estado fundamental sin masa, por la supersimetría del giro. Así que no aporta nada a la
condición, que se reduce a V² (y a las normas de L*, que ya cumplen). El sector ⅙ no tiene un número
libre que mover. **Callejón** *(argumento físico, coherente con los 57 + 4 modelos calculados: cierran
exactamente cuando V² cumple)*.

**(e) Reescalar el plano del espacio-tiempo.** El plano F debe estar fijo por el elemento.

* En P2, el 3-ciclo de D₄ deja fijo un espacio de dimensión 2, así que **F es único**.
* En P1, la trasposición deja fijo un espacio de dimensión 3, y F puede ser cualquier plano dentro de
  él. Además, F tiene que pegarse con la red derecha: su determinante debe ser 12, y sus formas de
  discriminante deben coincidir. Recorremos todos los planos con normal n = (a, b, c, c), |a|, |b|, |c| ≤ 4
  (257 planos). **Solo 4 se pegan, y son las 4 imágenes de A₂(2) por simetrías de D₄.** Ninguno tiene un
  levantamiento con ajuste de niveles. Los planos que sí lo tendrían no se pegan a la red derecha. *(Código:
  `plane_scan_p1`.)*

**Callejón.**

**(f) Otra red de Niemeier.** Las redes de Niemeier tienen todas sus componentes con el mismo número de
Coxeter h. Con h = 6, el de los elementos 6A como elementos de Coxeter, solo hay dos: A₅⁴D₄ y D₄⁶
(Conway–Sloane, cap. 16). D₄ no contiene un A₂ con una raíz perpendicular: SO(8) no tiene un
SU(3) × SU(2) regular *(código: `d4_has_a2_plus_a1`)*. Así que **en D₄⁶ el 3 + 2 + 1 no cabe en un
bloque**. Con otros h, el elemento 6A deja de ser el de Coxeter y habría que enumerar sus clases de
nuevo; no lo hemos hecho. La «red vecina» de §3 (R1608) parecía la forma consistente de esta idea, pero
resulta ser otra vez A₅⁴D₄.

**(g) La involución de Fricke.** El polinomio característico de P1 y de P2 sobre N ⊗ ℝ es
(x⁶ − 1)²(x³ − 1)²(x² − 1)²(x − 1)², así que su forma de marco es 1²2²3²6². Es **equilibrada**: la de Fricke
W₆ (m ↔ 6/m) y las de Atkin–Lehner W₂ (1 ↔ 2, 3 ↔ 6) y W₃ (1 ↔ 3, 2 ↔ 6) la dejan igual *(código:
`frame_shape`, `balanced`)*. Esas involuciones intercambian los papeles de los sectores ½, ⅓ y ⅙, pero
llevan la familia 6A a sí misma. Además, la anomalía de §2 es el elemento de orden 2 de ℤ₆, que todo
automorfismo de ℤ₆ deja fijo. **Callejón.**

## 6. R1604: k_Y desde la cuantización de la carga

**Lo básico.** La hipercarga es una dirección Y en el espacio de 22 dimensiones de los momentos
izquierdos. La carga de un estado de momento x es Y·x, y k_Y = 2Y² (con las raíces de norma 2). La carga
eléctrica es Q = T₃ + Y. En el Modelo Estándar todas las partículas cumplen una regla: Q + t/3 es
entero, donde t es la «trialidad» del color (1 para un triplete, 2 para un antitriplete, 0 sin color).
Ejemplo: el quark u tiene Q = ⅔ y t = 1, y ⅔ + ⅓ = 1.

**El vector de cuantización.** Esa regla se escribe con un solo vector. Sean ω_c un peso fundamental del
color (norma ⅔) y ω_i uno del isospín (norma ½). Entonces Z = Y + ω_c + ω_i cumple Z·x = Q + t/3
(módulo enteros) en cada estado. **Si Z es un vector de la red L** y Z·V es entero, Z·x es entero para
todo momento x de todos los sectores, incluidos los masivos: no hay ninguna carga fraccionaria.

**La fórmula.** Y es perpendicular a ω_c y a ω_i, porque conmuta con el color y el isospín, así que
Z² = Y² + ⅔ + ½. L es una red par: Z² es un entero par (2, 4, 6, …). Despejando,

  k_Y = 2Y² = 2·(Z² − ½ − ⅔).

Con Z² = 2 sale k_Y = 2·(2 − 7/6) = 5/3: es SU(5), donde Z es una raíz. Con Z² = 4 sale 17/3, con 6 sale
29/3, y así sucesivamente.

**Con ayuda oculta.** Si un grupo oculto SU(3) confina las cargas fraccionarias, la regla pasa a ser
Q + t/3 − t_oculto/3 entera, y Z gana el peso de ese SU(3) (norma ⅔ más). Con h grupos así:

  **k_Y = 2·(Z² − ½ − ⅔·(1 + h)), con Z² par.**

| h | valores posibles de k_Y |
|---|---|
| 0 (ninguna carga fraccionaria) | 5/3, 17/3, 29/3, … |
| 1 | 1/3, 13/3, **25/3**, … |
| 2 | **3**, 7, 11, … |

Dos consecuencias exactas *(código: `k_y_formula`, `k_y_ladder`)*:

* k_Y ≡ 5/3 − 4h/3 (mód 4): el resto de k_Y al dividir entre 4 cuenta los grupos ocultos que hacen falta;
* k_Y/2 ≡ ⅙ (mód ⅓) siempre, porque −½ ≡ ⅙ (mód ⅓) y ⅔ ≡ 0. **Es el mismo ⅙ de §2**: el ½ del doblete de
  isospín, visto módulo ⅓. Así que cualquier hipercarga con la carga bien cuantizada, tomada como
  desplazamiento exp(2πiY), falla el ajuste de niveles ℤ₆ por ⅙.

*(La deducción es un argumento en papel, una variante del de Schellekens, Phys. Lett. B 237 (1990) 363,
que no he releído. El código comprueba la aritmética y los dos casos de §7.)*

## 7. R1605: 25/3 en el modelo B, y 3 en front-a-6

**Modelo B (front-a-5).** Con la hipercarga de front-a-5, el Z «desnudo» Y + ω_c + ω_i no está en la red:
da tercios en dos vectores de L. Probamos a añadir pesos de los cinco SU(3) ocultos del modelo (de los
bloques 2, 3 y 4 y de D₄), con todas las trialidades. **Sale exactamente una solución**:
Z′ = Y + ω_c + ω_i − ω(SU(3)_b4), con

* Z′ ∈ L y Z′·V = 0;
* Z′² = 6;
* por bloques: (⅔, −⅓, −⅓, ⅔, −⅓, −⅓) en el bloque MS (un peso Λ² de SU(6), norma 4/3), 0 en el bloque 2,
  (−⅙, −⅙, −⅙, ⅚, −⅙, −⅙) en el bloque 3 (un peso fundamental de SU(6), norma ⅚), (−7/6, −⅙, −⅙, −⅙, ⅚, ⅚)
  en el bloque 4 (norma 17/6) y (−1, 0, 0, 0) en D₄ (norma 1). Suma: 4/3 + ⅚ + 17/6 + 1 = 6.

Por tanto **k_Y = 2·(6 − ½ − ⅔ − ⅔) = 2·25/6 = 25/3** *(comprobado con código)*. La carga fraccionaria es
exactamente la trialidad de SU(3)_b4: Q + t/3 − t_b4/3 es entero en todos los estados del modelo, también
en los masivos.

**La lectura de front-a-6 (k_Y = 3).** Allí la hipercarga rompe el SU(6) oculto en SU(3) × SU(3) × U(1).
De nuevo hay una única solución, con dos SU(3) ocultos: uno salido del SU(6) roto y SU(3)_b3. Z″ = (Λ²,
peso fundamental, peso fundamental, 0; espinor de D₄), con norma 4/3 + ⅚ + ⅚ + 1 = 4, así que
**k_Y = 2·(4 − ½ − 3·⅔) = 3** *(comprobado con código)*. Z″ es el vector **más corto** de su clase de
pegado de N(A₅⁴D₄). En el modelo B, Z′ está una «raíz» por encima del mínimo de la suya: la entrada
−7/6 del bloque 4 añade 2 a Z². Esa es la versión exacta del «coste del pegado» de front-a-6. La
entrada −⅚ de la hipercarga es la huella de los pesos fundamentales de SU(6), de norma ⅚ = 1 − ⅙.

**¿25/3 = 5 × 5/3?** **Es numerología.** La estructura es 25/3 = 2·6 − 2·(½ + ⅔ + ⅔): la longitud de un
vector de la red menos el precio del isospín, del color y de un color oculto. Ningún factor 5 multiplica
nada. El 5 que sí es estructural es el de 5/3 = 2·(½ + ⅓) = 2·(1 − ⅙), el de Y² = ⅚ en §2.

**¿Algún arreglo del ⅙ baja k_Y a 5/3?** Para k_Y = 5/3 hace falta h = 0 y Z² = 2: ninguna carga
fraccionaria y Z una raíz, como en SU(5). Los modelos ℤ₁₂ de §3 no tienen tres familias, así que no
tienen ninguna lectura de hipercarga con la que comparar. **Bajar k_Y cuesta algo concreto**: por la
fórmula, cada SU(3) oculto que confina cargas fraccionarias resta 4/3, y cada unidad de Z² suma 2. Pasar
de 25/3 a 3 (front-a-6) cambia h = 1, Z² = 6 por h = 2, Z² = 4. El precio es **romper el SU(6) oculto**
(un mecanismo de Higgs más) y **confinar con dos grupos ocultos en vez de uno**. Bajar a 5/3 exigiría
quitar toda carga fraccionaria (h = 0) con Z una raíz.

## 8. R1606: los 72 estados de carga fraccionaria

Contamos los estados de helicidad +½ sin color con Q no entero, incluidas las dimensiones de los grupos
ocultos *(código: `fractional_states`)*:

* **total: 72** (lo de front-a-5);
* por sector: **27 del sector ½ (g³) y 45 del sector ⅙ (g⁵)**; ninguno de los sectores sin torcer ni ⅓;
* por carga: +⅓ (24), −⅓ (24), +⅔ (12), −⅔ (12);
* todos son **singletes de SU(2)**;
* **todos son tripletes o antitripletes de SU(3)_b4**, como pide §7.

Por representaciones de SU(6)_oculto × SU(3)_b3 × SU(3)_b4 × SU(3)_F:

| sector | representación | estados |
|---|---|---|
| ½ | 3 × (1, 1, 3̄, 1) | 9 |
| ½ | (6, 1, 3̄, 1) | 18 |
| ⅙ | 3 × (1, 1, 3, 1) | 9 |
| ⅙ | 3 × (1, 1, 3, 3̄) | 27 |
| ⅙ | (1, 3̄, 3̄, 1) | 9 |

(«3 ×» son tres copias con cargas U(1) distintas.)

**¿72 = 3 × 24?** Sí, pero **el 3 es el color oculto SU(3)_b4, no la familia**: son 24 multipletes de
SU(3)_b4 (9 del sector ½ y 15 del ⅙), cada uno de dimensión 3. Bajo el SU(3)_F de familia, 27 estados
están en tripletes y 45 son singletes: **no son tres copias de un 24**. Si SU(3)_b4 confina, los 72 forman
estados ligados de carga entera, como los quarks forman hadrones *(argumento físico; front-a-6 R1154
llegó a lo mismo por otro camino)*. Que 24 coincida con χ(K3) = 24 o con el 24 de la regla del 4 es,
con lo calculado, **numerología**: el 24 de aquí es 9 + 15 y no sale de ninguna estructura de K3.

## 9. Respuestas a las tres preguntas

1. **¿Se puede suplir o quitar el ⅙?** Sí, de una sola manera natural entre las probadas. El ⅙ es la
   anomalía ℤ₂ del sector ½, y la quita el **levantamiento de orden 12**: el ℤ₂ de g⁶ dentro del propio
   elemento. Visto de otro modo, es volver a pegar A₅⁴D₄ por su vecina de Kneser W = 6V, que es otra vez
   A₅⁴D₄; allí el elemento ya no tiene forma 6A (R1608). Da modelos consistentes, con
   N = 1, sin taquiones y con el 3 + 2 + 1 en un SU(6) y el plano en D₄. Pero en todo lo calculado
   **Q = 0: no hay quarks quirales**. Los demás candidatos son callejones (§5): el desplazamiento o la
   línea de Wilson derecha, otro μ, levantamiento o cociclo, un segundo giro independiente, el sector ⅙,
   reescalar el plano, D₄⁶ y Fricke.
2. **¿25/3 = 5 × 5/3 es casualidad?** Sí, es numerología. Lo estructural es
   k_Y = 2·(Z² − ½ − ⅔·(1 + h)): 25/3 tiene Z² = 6 y h = 1, y el 3 de front-a-6 tiene Z² = 4 y h = 2. El
   ⅙ sí entra en Y²: k_Y/2 ≡ ⅙ (mód ⅓) para toda hipercarga bien cuantizada, y es el mismo ⅙ que el de la
   anomalía (el ½ del isospín, módulo ⅓). Ningún arreglo de la pregunta 1 da k_Y = 5/3, porque no da tres
   familias. Para 5/3 haría falta quitar toda carga fraccionaria con Z una raíz. Bajar de 25/3 a 3 cuesta
   romper el SU(6) oculto y confinar con dos SU(3) ocultos.
3. **¿72 = 24 × 3?** Como 3 copias de un 24 de familia, no: 27 + 45 bajo SU(3)_F. Como 24 tripletes de un
   color oculto (SU(3)_b4), sí, y ese 3 es estructural: es el grupo que convierte las cargas
   fraccionarias en enteras. La relación con χ(K3) o con la regla del 4 es numerología.

## 10. R1607: veredicto y siguiente paso

* **Prometedor.**
  * El ⅙ tiene ahora una lectura limpia: es una anomalía ℤ₂, la lleva la propia hipercarga (Y² = ½ + ⅓),
    y se cura doblando el orden.
  * La fórmula de k_Y convierte una pregunta de búsqueda en una de geometría de redes: k_Y lo fijan la
    longitud del vector de cuantización y el número de colores ocultos que confinan.
* **No prometedor.**
  * El arreglo ℤ₁₂ no da quarks quirales en ningún caso calculado.
  * k_Y = 5/3 exige ausencia total de cargas fraccionarias, cosa que ningún modelo de estos frentes ha
    tenido.
* **Siguiente paso concreto.**
  1. Terminar el barrido ℤ₁₂: las clases de P2 y las otras compleciones de P1. Si Q = 0 es general,
     demostrarlo con la regla de fases de §4.
  2. Buscar modelos con h = 0 y Z² = 2, es decir, Z una raíz: es la condición exacta para k_Y = 5/3 sin
     cargas fraccionarias. Se puede imponer desde el principio, eligiendo V con Z·V entero para algún Z
     corto.

## Referencias

* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592,
  (ajuste de niveles por subgrupo cíclico; citado de memoria, no releído).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (comprobada en front-a-3).
* A. N. Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B 237 (1990) 363
  (cuantización de la carga y k_Y; no releída).
* X. G. Wen, E. Witten, *Electric and magnetic charges in superstring models*, Nucl. Phys. B 261 (1985)
  651 (cargas fraccionarias en compactificaciones de cuerdas; no releída).
* D. Tong, *Line Operators in the Standard Model*, JHEP 07 (2017) 104, arXiv:1705.01853 (el ℤ₆ del
  Modelo Estándar; comprobada en front-a-5).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (redes de Niemeier y
  números de Coxeter; vecinos de Kneser).

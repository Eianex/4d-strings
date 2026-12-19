# R125–R129 · Las hipótesis de la cadena intrínseca, una por una

Registros R125–R129. Continúa [el núcleo de la línea intrínseca](intrinsic-core.md)
(R120–R124, #243–#247) y la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Todo el cálculo es exacto (fracciones y enteros) en
[`tests/test_intrinsic_core2.py`](../tests/test_intrinsic_core2.py),
[`src/strings4d/intrinsic_core2.py`](../src/strings4d/intrinsic_core2.py) y
[`src/strings4d/channel_rank.py`](../src/strings4d/channel_rank.py).
Solo usamos los primos 2 y 3.

La cadena de R124 era: anomalía + canal 1/6, 1/3, 1/2 (C) + fidelidad (F) +
primer nivel con giro sin masa (P1) + «el espacio-tiempo son las hebras fijas»
(A2) + permutación genuina (A3) + primos 2 y 3 ⇒ giro 6A y D = 4. Aquí
revisamos P1, A2 y F una por una. También respondemos al informe del árbitro B
(`notes/verify-core-b.md`, rama `opus-5.5-high/verify-core-b`), que tiene
prioridad.

## Resumen

| Hipótesis | ¿Se deduce? | Estado |
|---|---|---|
| P1 | **Sí, si se admite A2.** Basta la invariancia modular (ajuste de niveles) junto con D_izq = D_der. | comprobado por código (exacto) |
| A2 | **No. Es un ansatz y lo concedemos** (objeción 1 del árbitro). Sin A2, el lado izquierdo no selecciona D. | comprobado por código (exacto) |
| F | **No.** Ni la quiralidad ni la supersimetría derecha la imponen. Es una selección. Sin F, aparece además D = 8. | argumento físico + contraejemplo del repositorio |
| C | Es donde entra D = 4 (objeción 3 del árbitro). | concedido |
| Red mínima del canal fuerte | Rango 4 imposible si el exponente del discriminante divide a 6, a 12 o a 18. | comprobado por código (exacto, con ese alcance) |

**Conclusión honesta.** La cadena no deduce D = 4 solo de la física de la hoja
de mundo. Muestra una coherencia: **con A2, el peso 1/6 de la derecha y D = 4
de la izquierda son la misma elección**, y P1 deja de ser una hipótesis. A2
sigue siendo un ansatz con nombre propio.

## 1. P1 sale del ajuste de niveles (R125)

**Recordatorio.** Una permutación de los 24 bosones izquierdos tiene una forma
de ciclos ∏ d^{m_d}: m_d ciclos de longitud d, con Σ d·m_d = 24. Un ciclo de
longitud d equivale a un solo bosón sobre una cuerda d veces más larga. Su
energía de vacío es −1/(24d). La energía del vacío con giro es entonces

    E_g = −(1/24) · Σ_d m_d/d .

Por ejemplo, para 6A = 1²2²3²6²: Σ m_d/d = 2 + 1 + 2/3 + 1/3 = 4, así que
E_g = −4/24 = −1/6.

**Lo que pide la invariancia modular.** En un orbifold cíclico de orden N, la
invariancia modular solo exige el *ajuste de niveles*: N·E_g debe ser entero
(Vafa 1986; Narain, Sarmadi y Vafa, Nucl. Phys. B288 (1987) 551). Es decir,
E_g = −k/N con k entero. En rigor, la condición es N·(E_izq − E_der) entero.
Si a la derecha g actúa como una rotación supersimétrica de orden par N, todas
las energías derechas del sector con giro están en (1/N)ℤ: el vacío de Ramond
vale 0, el de Neveu–Schwarz es múltiplo de 1/2 y los modos son múltiplos de 1/N.
Así que la condición se reduce a N·E_g entero. Es necesaria, no suficiente: para
N par hay condiciones adicionales, y solo quitarían más formas. P1 es el caso
k = 1. Los modos con giro pesan
múltiplos de 1/N, así que con k > 1 el primer estado sin masa necesita k cuantos
de 1/N. Esto no es incoherente: los niveles izquierdos negativos sin pareja a la
derecha simplemente no son físicos, como el vacío −1 del lado bosónico.

**Censo (exacto).** Entre todas las permutaciones de 24 puntos con orden
2^a·3^b, ajuste de niveles y 6 | N hay exactamente cuatro:

| Forma | N | k = −N·E_g | m₁ | D = 2 + m₁ (A2) | ¿Permitido a la derecha? |
|---|---|---|---|---|---|
| 1²2²3²6² (6A) | 6 | 1 | 2 | **4** | **sí** |
| 1⁵2⁵3·6 | 6 | 2 | 5 | 7 | no |
| 1·2³3³4² | 12 | 2 | 1 | 3 | no |
| 1⁷3·4²6 | 12 | 4 | 7 | 9 | no |

La forma 1⁵2⁵3·6 es una de las de [R098](non-uniform-left-twists.md), que allí
pasaba todas las comprobaciones de coherencia.

**El lado derecho.** R120 deja a la derecha D ∈ {2, 4, 6, 8}. La proyección GSO
por flujo espectral pide c_der = 12 − (3/2)(D − 2) múltiplo de 3, así que D es
par. El primario quiral de peso 1/2 pide c_der ≥ 3, así que D ≤ 8. De las
cuatro formas, **solo 6A da una D par**. Por tanto, con A2, F, C y A3:

> **P1 no es una hipótesis.** Se deduce de la invariancia modular (ajuste de
> niveles) y de que la dimensión vista a la izquierda coincida con la de la
> derecha. Estado: **comprobado por código, exacto**. La deducción usa A2.

**P1 es la condición «equilibrada» de Fricke.** El árbitro B lo señala
(Persson y Volpato, arXiv:1504.07260, citado del informe; no lo he releído). Una
forma es equilibrada si m_d = m_{N/d}. El test comprueba que, en todo el censo de
permutaciones con orden 2^a·3^b, P1 equivale a ser equilibrada. Su lectura
modular es la siguiente. La función de partición del sector con giro, 1/η_g(−1/τ),
es proporcional a 1/η_g(τ/N): el sector con giro es una copia del sector sin
giro (con g insertado) sobre una cuerda N veces más larga. Su vacío es el del
sector sin giro, −1, dividido por N. Esta simetría de Fricke no forma parte de
SL(2, ℤ), y por eso la invariancia modular sola no la impone. Aquí la impone la
coincidencia de dimensiones.

**Sin F.** Si solo pedimos que el orden izquierdo divida al orden 6 de las
etiquetas, las formas con ajuste de niveles dan D = 26, 10, 8, 4, 17 y 7 con
A2. Quedan D = 4 (6A) y **D = 8 (1⁶3⁶)**. Para D = 8 hace falta una teoría
derecha con c = 3 que lleve el canal. R123 la excluye para todos los Gepner de
tipo A, pero no para cualquier teoría con c = 3.

## 2. A2 es un ansatz (R126; objeción 1 del árbitro)

**La objeción es correcta.** Una permutación deja fija la suma de los bosones de
cada ciclo, X₁ + … + X_d. El subespacio invariante tiene dimensión Σ_d m_d (el
número de ciclos), no m₁. Para 6A son 8 direcciones invariantes, no 2. Un bosón
del espacio-tiempo no compacto solo necesita ser invariante. Nada obliga a que
sea un ciclo de longitud 1.

**Cuatro lecturas, cuatro respuestas (exacto).**

| Lectura del espacio-tiempo | Regla | Formas uniformes N = 1, 2, 3, 6 | Con P1, N = 6 y la derecha |
|---|---|---|---|
| (i) A2: los ciclos de longitud 1 | D = 2 + m₁ | 26, 10, 8, **4** | **D = 4** (6A) |
| (ii) todas las direcciones invariantes de una permutación | D = 2 + Σ m_d | 26, 18, 14, 10 | ninguna: 6A da 10 > 8 |
| (iii) solo Lorentz: el espacio-tiempo está dentro del invariante | D − 2 ≤ Σ m_d | — | D ∈ {2, 4, 6, 8}: **no selecciona** |
| (iv) automorfismo general, giro interno sin direcciones fijas | D = 2 + dim del invariante | — | D ∈ {2, 6, 8, 10, 12}: **nunca 4** |

En la lectura (iv) contamos por autovalores. Un automorfismo de orden 6 tiene
polinomio característico ∏ (x^d − 1)^{m_d} con m_d enteros que pueden ser
negativos (formas generalizadas, como en R098). La dimensión invariante es Σ m_d.
Por ejemplo, 1⁷2⁻⁵3⁻⁵6⁷ tiene vacío −1/6, cuatro direcciones invariantes y da
D = 6. En la lectura (iv) con 6 | N y N = 12, 18 o 24 sí aparece D = 4. Así que
tampoco hay selección en esa lectura.

**Qué dice A2 en términos limpios.** m₁ es la traza de g sobre los 24
bosones transversos, porque un ciclo de longitud d > 1 tiene traza 0. A2
equivale a que **la traza de g sobre los bosones internos sea cero**. Para una
forma equilibrada, m₁ = m_N, y m_N cuenta los estados sin masa del primer modo
con giro (uno por ciclo de longitud N). A2 diría entonces: «hay tantos modos
fraccionarios sin masa como direcciones transversas». La simetría de Fricke
intercambia los ciclos de longitud 1 con los de longitud N. Estado: **idea por
comprobar**. No es una deducción.

**Un contraejemplo dentro del repositorio.** [R090](non-6a-completions.md)
construyó compleciones coherentes en D = 4, con el plano F del espacio-tiempo
dentro de la red fija, y giros izquierdos 1⁶3⁶ y 1⁸2⁸. Con A2 esas formas darían
D = 8 y D = 10. Así que A2 no es una condición de coherencia de esas
construcciones.

**Veredicto.** Concedemos la objeción 1. A2 es un ansatz de construcción de
modelos: «cada dirección transversa lleva su propio bloque, con ella misma como
único ciclo de longitud 1» (la condición L de R121). Sin A2, el lado izquierdo
solo da la cota de Lorentz (iii) y **no selecciona D**. La dimensión la fija
entonces la derecha, que permite D ∈ {2, 4, 6, 8}.

## 3. F no se deduce de la quiralidad (R127)

**Qué dice F.** Ningún sector con giro es trivial a la izquierda. Si g^k actúa
solo a la derecha, el sector g^k es sin giro a la izquierda: vacío −1 y, en el
nivel 1, los osciladores α^μ₋₁ del espacio-tiempo.

**Intento de deducción.** Junto a un estado fundamental de Ramond con giro a la
derecha (un espinor), α^μ₋₁ daría un estado sin masa de espín 3/2: un gravitino
extra. Con dos gravitinos en 4D hay supersimetría N = 2, y el espectro no es
quiral (literatura estándar). Como la interacción débil es quiral (hecho
experimental), F se seguiría de la quiralidad.

**El intento falla.** La proyección del orbifold decide si ese gravitino
sobrevive, y no tiene por qué hacerlo. R090 lo muestra con un contraejemplo. Su
compleción IV³ (giro izquierdo 1⁸2⁸, orden 2, con la rotación Z₆-II de orden 6 a
la derecha) tiene un sector trivial a la izquierda, el g², y aun así da 2
familias netas: es quiral. La supersimetría derecha tampoco ayuda, porque el
sector trivial a la izquierda es una rotación supersimétrica de la derecha.

**Veredicto.** F es una selección, no una condición de coherencia. Su contenido
físico es el de R090 y R096: sin F aparecen estados sin masa de norma dos en los
sectores con giro. Sin F, la cadena admite además la rama D = 8 (sección 1).
Estado: **argumento físico** con contraejemplo **comprobado por código** (R090).

## 4. Dónde entra D = 4 (objeción 3 del árbitro)

**Concedido.** P1 sola deja, con orden 2^a·3^b, siete formas. Tres de ellas
tienen m₁ = 2: 1²2⁷4² (N = 4), 6A (N = 6) y 1²2·4·8² (N = 8). Las formas de
orden 4 y 8 solo usan el primo 2, así que la restricción a los primos 2 y 3 no
las quita. Lo que elige 6A es C, es decir 6 | N.

La lectura física de C es la intuición del propietario. El grupo de etiquetas
tiene que contener a la vez un Z₂ (el 2 del fermión) y un Z₃ (el 3 de la
interacción cúbica a·b·c con etiquetas que suman 0). Las formas de orden 4 y 8
no tienen el 3. Con A2, por tanto, **«el fermión y la interacción cúbica fuerzan
D = 4» es correcto como equivalencia, no como deducción**: el peso 1/6 de la
derecha y D = 4 de la izquierda son la misma elección.

## 5. ¿Sin padre de diez dimensiones? (objeción 4 del árbitro)

**Concedido.** Una permutación de bosones compactos libres es un orbifold
asimétrico de una red de Narain. Toda red par unimodular de signatura (22, 6) es
un punto del heterótico sobre T⁶. Por eso estos modelos son de tipo CHL
(Chaudhuri y Polchinski, hep-th/9506048, citado del informe del árbitro). La
cadena **no usa** un padre de diez dimensiones, pero **no produce** una teoría
sin él. La frase correcta es: «formulada intrínsecamente en la hoja de mundo,
sin referencia a una compactificación». Solo un lado izquierdo interactivo y
sin red podría ir más allá (sección 7).

**Objeción 5.** También la aceptamos: «1/6 + 1/3 + 1/2 = 1 = c/24 porque 6 es
perfecto» suma pesos de tres sectores distintos. Esa suma no aparece en ninguna
función de partición. Es aritmética, no física.

## 6. La red más pequeña con el canal fuerte (R128)

**El problema.** Tenemos una red par positiva L, su dual M = L* y una graduación
k: M → ℤ₆ que se anula en L. El peso de un vector es la mitad de su longitud al
cuadrado. El *canal fuerte* de R046 pide que los vectores más ligeros de las
clases {1, 5}, {2, 4} y {3} pesen exactamente 1/6, 1/3 y 1/2. Pide además el
trío: p (clase 1, peso 1/6) y q (clase 2, peso 1/3) ortogonales, de modo que
−p − q tenga clase 3 y peso 1/2. R046 lo realiza en rango 6 y deja abiertos los
rangos 4 y 5.

**Método (búsqueda completa para un exponente dado).** Sea e un múltiplo de 6
tal que e·M ⊂ L, es decir, el exponente del grupo L*/L divide a e. Escribimos
H = e × (matriz de Gram de M), que es entera.

* El plano de p y q está saturado en M. Un punto racional suyo, reducido,
  pesaría menos que todos los umbrales y caería en la clase 0, lo que haría
  k(p) = 0 o k(q) = 0.
* Por eso M tiene una base (p, q, v₃, v₄), con v₃ y v₄ reducidos frente a p y q,
  y su proyección ortogonal reducida (Lagrange).
* La graduación es exhaustiva sobre ℤ₆, así que |L*/L| ≥ 6. Eso acota el
  determinante y deja una búsqueda finita.

**Resultado (exacto).**

| Exponente de L*/L divide a | Redes duales M examinadas (rango 4) | Con el canal fuerte |
|---|---|---|
| 6 | 38 | **0** |
| 12 | 130 | **0** |
| 18 | 288 | **0** |

El código reproduce el ejemplo de rango 6 de R046 (control positivo). Tiene
exponente 6 y 8 graduaciones válidas.

**Lectura.** Rango 5 no importa para un lado derecho libre. Con r bosones y r
fermiones internos, c_der = 3r/2, y la GSO por flujo espectral pide c_der ∈ 3ℤ,
así que r es par. Si la búsqueda vale en general, el canal fuerte en una red
interna libre necesita r ≥ 6. Entonces c_der ≥ 9, y por la anomalía
**D ≤ 4**.

**Alcance.** Es una red de juguete de bosones (como R039 y R046). No es la red
de Narain completa, que no es definida positiva. Los fermiones bosonizados
añaden rango. Solo cubrimos exponentes que dividen a 12 o a 18 (no, por ejemplo, 24 o 36). No hemos demostrado el
caso general.

## 7. La cadena revisada y un lado izquierdo interactivo (R129)

| Paso | Estado tras esta nota |
|---|---|
| A1 anomalía | literatura |
| C canal (6 \| N_der) | entrada. Aquí entra D = 4 (objeción 3) |
| F fidelidad | selección. No se deduce de la quiralidad (contraejemplo de R090). Sin ella, también D = 8 |
| P1 | **deducida** del ajuste de niveles y de D_izq = D_der, dado A2 |
| A2 hebras fijas = espacio-tiempo | **ansatz, concedido.** Sin A2 el lado izquierdo no selecciona D |
| A3 permutación genuina | necesaria para (i). Con automorfismos generales y la lectura (iv), N = 6 nunca da D = 4 |
| ⇒ D = 4 | **coherencia** entre C y A2, no deducción |

**Primer vistazo a un lado izquierdo interactivo.** En el cono de luz, el lado
izquierdo tiene que contener los D − 2 bosones libres del espacio-tiempo. Es
(D − 2 bosones) ⊗ W, con W una teoría interna de c = 26 − D, y g actúa solo
sobre W. P1 se convierte en una condición sobre W: E_W(g) = −1/N + (D − 2)/24.
Para D = 4 y N = 6, E_W = −1/6 + 1/12 = −1/12. En el caso libre, la forma interna
2²3²6² lo cumple: (1/24)(2/2 + 2/3 + 2/6) = 2/24 = 1/12. Pero con W
interactivo, «hebras fijas» no tiene significado. La única cuenta disponible es
la de las direcciones libres invariantes, es decir, las lecturas (ii)–(iv). Así
que **sustituir A3 por una W interactiva hace desaparecer la selección de D
desde la izquierda**, salvo que se añada una estructura de bloques como L.
Estado: **argumento físico**.

## Siguientes pasos

1. Buscar un principio que fije A2: por ejemplo, la traza de g sobre la parte
   interna igual a cero, o la dualidad de Fricke entre ciclos de longitud 1 y
   de longitud N. Si no aparece, la línea debe presentarse como coherencia, no
   como deducción.
2. Cerrar la rama D = 8 sin F: ¿alguna teoría N = 2 con c = 3 lleva el canal
   con etiquetas de ℤ₆? (R123 excluye los Gepner de tipo A.)
3. Extender R128 a exponentes generales (2^a·3^b) y al rango 5, o encontrar una
   cota teórica.
4. Pasar a Lean los censos finitos de R125 y R126.

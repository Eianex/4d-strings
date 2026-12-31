# build-bridge: los quarks nuevos sí dan las masas, pero deshacen el protón

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs propuestos R18209 a R18216; libres R18217 a R18219 y R18250 a R18259.

**Qué se ha construido:** el puente en (8,5,4). Un campo neutro de número 1 mezcla los quarks ligeros con los nuevos y abre las masas que faltaban, incluida la del top.
**Qué predicción o elección cambia:** con el puente las tres matrices pueden tener rango 3, pero el protón se desintegra demasiado deprisa. Otro juego de la misma cuerda, con paridad exacta, junta las fuerzas a 0,83–0,92 y cae también por el protón. Decide qué pedir: *los tripletes ligeros tienen que ser impares*.
**Qué es nuevo y qué es comprobación:** nuevos para nosotros son el puente con números de la cuerda, el origen natural de su tamaño y las dos muertes. La cota del protón es la usual. Corrige dos frases de build-light25 sobre el top.

Un autor, sin lector. Sin pytest ni Lean; `ruff` sí. Órdenes en `scripts/build_bridge.py`, salidas en `data/build_bridge.txt`. **No propongo etiqueta M.**

## Para el propietario, por pasos

**1. De dónde venimos.** Una regla de orden tres pone a cada campo un número 0, 1 o 2. Un término está permitido si los números suman 2, contando de tres en tres. La regla deja ligeros el Higgs y unos quarks nuevos, y junta las fuerzas. Pero faltaban masas.

**2. La idea del puente.** Los quarks Q de siempre llevan 2 y los Q nuevos llevan 1. Con el Higgs, de número 0:

- Q nuevo + u + Higgs = 1 + 1 + 0 = 2: *permitido*
- Q de siempre + u + Higgs = 2 + 1 + 0 = 3: *prohibido*

Si algo mezcla los dos Q, el de siempre toma prestada la masa del nuevo.

**3. Quién los mezcla.** Un campo neutro S de número 1, encendido con un valor v. Entonces Q̄ + Q + S = 2 + 2 + 1 = 5, que vale 2. La mezcla es un ángulo de tamaño v ÷ m. *La cuerda tiene dos buenos*: acoplan con un solo valor encendido más.

**4. Funciona.** Con S encendido, los quarks de carga 2/3 y los de −1/3 pueden tener las tres masas. Los leptones ya podían sin él.

**5. Una sorpresa.** El top de esta cuerda acopla al Q *nuevo*, no al de siempre. Sin puente ni siquiera el top pesa. Por eso el ángulo tiene que ser grande: v al menos como m.

**6. ¿Estropea el Higgs?** No. S suelto no puede darle masa: 1 + 0 + 0 no es 2. Dos S sí, y sale v² ÷ M. Con v = m = 10¹⁰ GeV son unos 200 GeV. Es la escala débil, y sale sin ponerla. *No la doy por resultado:* a ese Higgs la rotura de la supersimetría ya le da una masa m, mucho mayor.

**7. El protón.** Aquí muere. Hacen falta dos cosas para deshacerlo: un término que rompa el número de quarks y otro que rompa el de leptones.

- El primero, u d d, ya estaba: 0 + 1 + 1 = 2.
- El segundo, Q L d, estaba prohibido entre partículas ligeras. *El puente lo abre junto con las masas.*

Es la misma razón. El Higgs H_d y dos leptones llevan el mismo número 0. Lo que da masa con uno, rompe leptones con los otros.

**8. Cuánto sobra.** Con supercompañeras de 10¹⁰ GeV, el producto de los dos acoplamientos no puede pasar de unos 10⁻¹¹. La cuerda da alrededor de una centésima, antes de ángulos. Bajar los ángulos deja sin top.

**9. El segundo juego.** Hay otro con una paridad exacta que prohíbe esos dos términos. Con las masas reales, sus fuerzas fallan solo en 0,83–0,92. El top, un quark de carga −1/3 y un leptón cargado pesan los tres a primer orden. Es mejor de lo que decía mi lista anterior.

**10. También cae.** Entre sus partículas ligeras hay dos parejas de tripletes *pares*, como un Higgs con color. Se acoplan a dos quarks por un lado y a quark y leptón por el otro. Intercambiando uno, el protón se deshace. Además se quedan sin masa el electrón, el muon y un quark d.

**11. Qué hemos aprendido.** Las fuerzas piden tripletes hacia 10¹⁰ GeV. A esa masa el protón solo los tolera si llevan la misma paridad que un quark. *Ésa es la condición que faltaba, y se puede exigir antes de contar nada.*

## A. A mano: los cuatro pasos con los números exactos

Juego de build-light25, W = 2 (`symbolic`; los números, orden `neutrals`).

| Campo | 0 | 1 | 2 | Ligeros |
|---|---:|---:|---:|---|
| Q | – | 2 | 3 | 2, 2, 2 |
| Q̄ | – | – | 2 | pesan m con los Q de número 1 |
| u | 1 | 2 | – | 0, 1, 1 |
| d | 6 | 4 | 4 | 1, 1, 1 |
| d̄ | 7 | 1 | 3 | tres de número 0 pesan m con d de número 0 |
| L o H_d | 5 | 4 | 6 | 0, 0, 1, y H_d = 0 |
| e | – | 1 | 2 | 1, 2, 2 |

**Los puentes con S de número 1.**

- Q̄(2) Q(2) S: 5 = 2. Mezcla dos de los tres Q ligeros.
- d̄(0) d(1) S: 2. Mezcla los tres d ligeros con los d de número 0, que pesan m. Entonces vale Q(2) d(0) H_d = 2.
- Leptones: L(0) e(2) H_d y L(1) e(1) H_d ya suman 2.

**Rangos permitidos por la regla** de las matrices 3 × 3 (sin masas m ÷ M):

| Encendidos | carga 2/3 | carga −1/3 | leptones |
|---|---:|---:|---:|
| ninguno | 1 | 0 | 3 |
| S de número 1 | 3 | 3 | 3 |
| S de número 2, dos veces | 3 con ángulo v² ÷ (m M) | 3 igual | 3 |

El 1 de la primera casilla es Q(2) u(0) H: la regla lo permite, pero en la cuerda pide más de siete valores (`numerical`). Los dos de primer orden son Q(1) u(1) H. *El top es del quark nuevo.*

**Relación entre ángulos y masas.** Sin elegir coeficientes: las masas que pasan solo por el puente son proporcionales a los mismos ángulos v ÷ m. Eso da m_b ÷ m_t del orden de un ángulo solo si el top *no* lo necesita. Aquí lo necesita, y no queda relación. `heuristic`

## B. Qué sujeta v

**1. Qué S hay.** De los 23 neutros apagados, diez son de número 1 y trece de número 2 (`numerical`).

- S = 87 y S = 88: Q̄ Q S con un valor más.
- S = 264: d̄ d S a primer orden, y Q̄ Q S con dos.

**2. No son ligeros.** S(1) S(1) suma 2: una masa grande está permitida. A todo orden los diez pueden pesar. Con cuatro valores o menos pesan cuatro. La pareja 87–88 pide seis: M·x⁶, unos 10¹⁶ GeV. *Una masa blanda negativa de tamaño m no los enciende.* Si no pesaran, el primer término solo de S es S⁵ ÷ M², y v subiría a 10¹⁵ GeV, demasiado. `symbolic` para los términos, `heuristic` para los tamaños.

**3. Un origen natural.** La materia de SU(8) forma el compuesto X = 28̄·8̄·8̄, y uno de ellos tiene número 1. Entonces X S está permitido en W. Cuando SU(8) frena, X vale del orden de m·M², porque ése es el tamaño de W. La ecuación de S da

**v ≈ m ÷ xⁿ**

con n los valores que cuesta la masa de S. *Sale cerca de m o algo por encima, sin elegirlo.* `heuristic`: supone que ese X se enciende y que los coeficientes son del orden de uno.

**4. El Higgs.** S H_u H_d suma 1: prohibido. S² H_u H_d suma 2: masa v² ÷ M, menor que m si v < 7·10¹³ GeV. S de número 2 sería peor: S H_u H_d suma 2 y da masa v. D = 0 se reajusta con los siete tamaños libres mientras v sea pequeño. Las trece ecuaciones F = 0 siguen sin resolver.

**5. Paredes y axión.** La regla es discreta y la rompe ya el freno: habría paredes entre dominios, que piden inflación después de esa rotura. No queda axión ligero de S, porque S pesa M·xⁿ. `heuristic`

## C. El protón, primera muerte

Órdenes `proton` y `leptons`. Menor número de valores encendidos que pide cada término (`numerical`):

| Término | Números | Valores que pide |
|---|---|---|
| u d d | 0 + 1 + 1 | 4 |
| Q(1) d(1) L(0) | 1 + 1 + 0 | 0, 2, 4 |
| L L e | 0 + 0 + 2 | 0, 2, 4 |
| Q(1) u(1) H_u | 1 + 1 + 0 | 0, 2, 4 |

- De los cinco dobletes de número 0, dos pesan arriba. Quedan 33, 308 y 354. Uno es H_d. Los tres acoplan a Q(1) d(1), con 4, 0 y 2 valores. *Al menos dos son leptones ligeros.*
- Las reglas que quedan no distinguen a esos tres. No hay nada exacto que prohíba el término.
- Con x = 0,52, los acoplamientos son del orden de 0,07 para u d d y de 0,07 a 1 para Q L d, por los ángulos.
- Cota: (m ÷ 3·10¹⁵ GeV)², unos 10⁻¹¹ para m = 10¹⁰ GeV.
- Sin puente, Q L d está prohibido entre ligeros, pero no hay top. *El mismo ángulo abre el top y deshace el protón.*

`heuristic` en los tamaños; las prohibiciones y permisos, `symbolic`. **Muerte.** No sigo con sus masas.

## D. Una mirada a dos más

**Primera: el juego con paridad** (órdenes `second` y `other`). Doce valores, ninguna U(1) de más, anotado con 1,91 en build-light25 con tamaños genéricos. Con los suyos:

| Dato | Valor |
|---|---|
| Fallo de las fuerzas | 0,83 a 0,92, m entre 4 y 8·10⁹ GeV |
| Ligeras en m | 2 Q y 2 de tipo d, además del Higgs |
| Tamaño mínimo de los valores | x = 0,74: las potencias frenan poco |
| Paridad de la materia | exacta: u d d, Q L d y L L e prohibidos |

Una de las dos parejas Q no pesa ni con las supercompañeras. Necesita el puente con un S par de número 1. Hay nueve, y uno, el 89, acopla con un solo valor.

- *Primer orden:* el top, un quark de carga −1/3 y un leptón cargado.
- *Rangos:* 3, 2 y 1. Faltan un quark d, el muon y el electrón. Aquí el puente no ayuda: sus compañeros pesan M, y el ángulo sería v ÷ M.
- *Protón:* las dos parejas ligeras de tipo d son pares, d(2) y d̄(1). Q(0) L(0) d(2) pide 3 valores y Q(0) Q(1) d̄(1) pide 4. Con x = 0,74 son 0,4 y 0,3. La cota pide un producto de unos 10⁻¹². **Muerte.**

**Segunda:** el juego sin paridad en que salían los tres quarks de carga 2/3. Con sus potencias, las fuerzas fallan en 2,4. **Muerte.** Paro aquí, como pide el encargo.

**La condición que sale.** Las fuerzas piden parejas Q y tripletes de tipo d hacia 10¹⁰ GeV. Si un triplete es *par* y toca Q Q por un lado y Q L por el otro, el protón cae. Si es *impar*, como un quark d, la paridad prohíbe los dos toques. Se exige con cargas, sin calcular tamaños. `symbolic`

## E. El freno

No lo he construido: las muertes son anteriores. Solo la escala, a 1/α = 16 (`heuristic`):

- tamaño 6: 2·10¹¹ GeV por x^(e/6)
- tamaño 5: 8·10⁹ GeV por x^(e/5)

Los dos pueden dar 10¹⁰ GeV. Con tamaño 5 hace falta que las masas de la materia oculta casi no cuesten.

## Límites

- Un solo Higgs, combinación desconocida de los de su número. Coeficientes uno.
- Los permisos a todo orden suponen que cualquier potencia de los valores encendidos está disponible.
- La cota del protón es una estimación por dimensiones. Los ángulos de sabor no están calculados; tendrían que ganar nueve órdenes o más.
- He mirado dos juegos más de 154, como pedía el encargo.

## Títulos propuestos para el registro

- R18209 `symbolic`: in the good set of (8,5,4) a neutral of number 1 mixes light quarks with the new ones at m and allows rank 3 for the three mass matrices.
- R18210 `numerical`: ten neutrals of that set have number 1; two couple to the quark-doublet pairs with one more value.
- R18211 `numerical`: the first-order top coupling of that set belongs to the new quark doublets; without the bridge the top coupling asks for more than seven values. Corrects build-light25.
- R18212 `symbolic`: the bridge gives the Higgs pair at most v² ÷ M, since S H_u H_d is forbidden.
- R18213 `heuristic`: a composite of the SU(8) brake with number 1 gives the bridge a value v ≈ m ÷ xⁿ.
- R18214 `numerical`: in that set u d d and Q L d are both allowed by the bridge, with four and zero values; no exact rule separates H_d from two leptons.
- R18215 `numerical`: a set of twelve values with exact matter parity joins the forces within 0.83 to 0.92, with top, one down quark and one charged lepton at first order.
- R18216 `numerical`: its light triplets are even and couple to Q Q and Q L with four and three values.

## Siguiente paso exacto

Pedir la condición nueva desde el principio. Con la paridad exacta de (8,5,4), separar las 14 d y 11 d̄ en pares e impares y preguntar: ¿hay una regla de orden tres que deje en m solo tripletes *impares*, junto a las dos Q? La paridad deja 10 d y 7 d̄ impares, así que sitio hay. Es una pasada corta con el programa que ya existe. Si ninguna lo da, (8,5,4) queda cerrada, y la condición pasa a las madres de E6.

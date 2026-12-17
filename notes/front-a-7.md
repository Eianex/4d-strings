# Frente A-7 · El plano ⅓ en todas las redes: por qué es forzado, qué cuenta y qué no

Registros R1500–R1507 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a7.py`](../src/strings4d/front_a7.py); pruebas:
[`tests/test_front_a7.py`](../tests/test_front_a7.py). Las rápidas tardan alrededor de 1 min. El
recorrido de N(E₆⁴) (unos 6 min) y el cierre modular exacto del modelo con D₁ = 1 de N(D₄⁶) necesitan
`STRINGS4D_SLOW=1`. Sin Lean en esta sesión. Continúa [front-b-7.md](front-b-7.md),
[front-b-8.md](front-b-8.md), [front-b-9.md](front-b-9.md), [front-b-10.md](front-b-10.md) y
[front-b-11.md](front-b-11.md). No toca N(A₅⁴D₄) ni la ruta SU(6) (los lleva front-a-6), ni el marco de
giro de Leech ni los Yukawas (los lleva front-b-12).

## La idea en siete frases

1. **El plano ⅓ es obligatorio, sea cual sea el lado derecho.** Un giro interno de orden exactamente 6
   (también sobre los espinores, sin pasar a orden 12) que no deje ningún plano quieto solo puede ser
   Z6-I (⅙, ⅙, ⅓) o Z6-II (⅙, ⅓, ½). Los dos tienen exactamente un plano girado ⅓, con sus 3 puntos
   fijos. La razón es una paridad: tres ángulos impares (en sextos) suman un número impar.
   *(Demostración en papel y enumeración con código.)*
2. **La supersimetría del espacio-tiempo sale gratis y se puede quitar.** Los dos giros admiten un
   espinor invariante (⅙ + ⅙ = ⅓ y ⅙ + ⅓ = ½). La otra elección del signo de los espinores, que también
   tiene orden 6, la rompe sin tocar los planos. Así que el ⅓ no depende de la supersimetría.
3. **Tres redes con raíces confirman la regla «quiralidad ⇔ 3 | D₁».** Los elementos de Weyl con forma
   6A de N(D₄⁶) y N(E₆⁴) dan seis clases de planos nuevas. Con las ocho de antes son 14 clases en 5
   redes, y no hay ninguna excepción. Por primera vez aparecen D₁ = 12 (b = 2) y D₁ = 18 = 2 · 3², y en
   todas ellas hay quiralidad. *(Comprobado con código.)*
4. **N(D₄⁶) repite Leech exactamente, pero con raíces.** Tiene dos clases de planos, como Leech: una
   con D₁ = 3 e I = A₂(2)³ (8 cosets quirales × 27 estados) y otra con D₁ = 1, emparejada. El grupo gauge
   tiene ahora rango 22, por ejemplo SU(3)³ × U(1)¹⁶. *(Comprobado con código.)*
5. **D₁ tiene un significado que no depende del marco.** En el marco del desplazamiento, los estados del
   sector ⅙ se agrupan en «fibras» con la misma carga invariante. Cada fibra tiene exactamente D₁
   estados, o 2·D₁ cuando la carga invariante es 0 (dos osciladores). Esto se cumple en todas las clases
   probadas. Así, **las D₁ copias del marco del giro son D₁ vectores distintos del marco del
   desplazamiento**, que solo difieren en las direcciones que el elemento 6A mueve. *(Comprobado con
   código.)*
6. **Corrección: «la quiralidad necesita el plano ⅓» vale para las cargas invariantes, no para todo el
   grupo gauge.** En N(D₄⁶) con D₁ = 1, el sector ⅙ es vectorial en las cargas invariantes. Pero es
   quiral (74 estados) en las 16 cargas U(1) de las direcciones que el 6A mueve. Lo que el ⅓ sí
   garantiza siempre es la multiplicidad: si hay quiralidad invariante, cada carga sale 3·2ᵇ veces.
   *(Comprobado con código; la lectura es un argumento físico.)*
7. **El sabor en N(D₄⁶):** las 3 copias de cada familia llevan las tres clases ℤ₃ de los puntos fijos
   del plano ⅓ (0, ⅓, ⅔). Los estados del sector ½ son todos de clase 0. Los acoplamientos F F F X que
   conservan la carga son 432, y todos son «uno de cada familia». *(Recuentos con código; la lectura es
   un argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1500 | \|V_K\|² = Σ e_d (d − 1/d)/12 = 5/3 para cualquier elemento de Weyl con forma 6A, en cualquier red; el ajuste de niveles queda μ² ∈ ℤ/3 | demostración en papel + código (D₄⁶, E₆⁴) |
| R1501 | N(D₄⁶): un único tipo de elemento 6A de Weyl; dos clases de planos, las de Leech (D₁ = 3 con A₂(2)³, y D₁ = 1) | código; la unicidad, argumento en papel |
| R1502 | N(E₆⁴): D_L = 6 y 4; clases con D₁ = 18, 6, 12, 4; quiral ⇔ 3 \| D₁ en las cuatro; suficiencia con b = 1, 2 y con 3² \| D₁ | comprobado con código (planos muestreados) |
| R1503 | Teorema de fibras: en el marco del desplazamiento, el sector ⅙ se fibra sobre las cargas invariantes con fibras de tamaño D₁ (o 2D₁ en la carga 0) | comprobado con código en 6 clases y todos los levantamientos probados |
| R1504 | Corrección: con raíces, la quiralidad en todo el Cartan no necesita el 3 (D₄⁶ con D₁ = 1: 74 estados quirales; E₆⁴ con D₁ = 4: 64 o 104) | código + cierre modular exacto |
| R1505 | El plano ⅓ es forzado: los únicos giros de orden 6 sin plano fijo con levantamiento de orden 6 a los espinores son Z6-I y Z6-II | demostración en papel + enumeración con código |
| R1506 | En N(D₄⁶), las 3 copias de cada familia son las 3 clases ℤ₃ del plano ⅓; el sector ½ es de clase 0; el propio 6A no es la simetría de familia | comprobado con código |
| R1507 | Sabor en N(D₄⁶): familias singletes de SU(3)³; 432 acoplamientos F F F X, todos «uno de cada»; los 24 X que intervienen son singletes; la regla de R1276 queda exacta | recuentos con código; lectura, argumento físico |

## 1. Lo básico

**La cuerda.** Es heterótica. Tiene 24 bosones que se mueven hacia la izquierda y 8 hacia la derecha
(contando solo las direcciones transversales), y los momentos internos forman una red par autodual Γ
de signatura (22, 6). Dos direcciones izquierdas, el plano F, se hacen grandes: son las 2 direcciones
transversales de nuestro espacio-tiempo de 4 dimensiones (4 = 2 + 2).

**El giro.** El orbifold usa un elemento θ de orden 6. A la derecha gira los 6 bosones internos en tres
planos complejos con ángulos (⅙, ⅓, ½) de vuelta: es el giro **Z6-II**. A la izquierda actúa un
elemento con la «forma» de 6A, 1²2²3²6². La forma lista los ciclos: dos de longitud 1, dos de 2, dos
de 3 y dos de 6, y 2·1 + 2·2 + 2·3 + 2·6 = 24.

**Dos maneras de escribir lo mismo.** Si el elemento izquierdo w es del grupo de Weyl (un producto de
reflexiones en raíces), hay dos descripciones equivalentes:

* **marco del giro:** w gira bosones. La red I = Γ^θ de vectores que θ deja quietos tiene rango 6, y el
  sector ⅙ tiene D₁ estados fundamentales («puntos fijos»). D₁ se calcula con la fórmula de
  Narain–Sarmadi–Vafa, D₁² · det I = 15 552 = 2⁶ · 3⁵. Por ejemplo, en Leech quiral det I = 1728, y
  15 552 / 1728 = 9 = 3², así que D₁ = 3;
* **marco del desplazamiento:** no se gira nada. θ es una fase exp(2πi V·p), con V = V_K + μ. Aquí
  V_K es el **vector de Kostant** de w y μ es cualquier vector quieto por w y perpendicular a F. Cada
  estado sin masa del sector ⅙ es un vector x de norma 2 del conjunto desplazado L* − V (R1291). L es
  la red izquierda N ∩ F^⊥, y L* su dual.

**El vector de Kostant.** Si w es el elemento de Coxeter de un sistema de raíces con número de Coxeter
h, V_K = ρ/h, donde ρ es la mitad de la suma de las raíces positivas. Por ejemplo, para D₄, h = 6 y
ρ = (3, 2, 1, 0), así que V_K = (3, 2, 1, 0)/6. Si w es un producto de varios elementos de Coxeter
sobre sistemas ortogonales, V_K es la suma de los ρ_j/h_j.

**Las dos hipótesis de front-b-9.**

* **H1:** p · θ³p es par para todo p ∈ Γ (el levantamiento estándar de θ tiene orden 6 y no 12).
* **H2:** los grupos gauge que miramos tienen su Cartan dentro de I.

Leech cumple las dos. Una red con raíces, mirada en el marco del desplazamiento, rompe H2: el Cartan
completo tiene rango 22, y solo 6 de esas direcciones están en I.

## 2. R1505: el plano ⅓ es obligatorio (lo general primero)

**Enunciado.** Sea un giro de las 6 direcciones internas derechas con ángulos (a, b, c)/6 de vuelta,
uno por plano complejo, con a, b, c ∈ {1, …, 5}. Pedimos tres cosas:

1. **Ningún plano queda quieto.** Si uno quedara quieto, el sector ⅙ tendría modos cero fermiónicos
   y saldría con las dos helicidades, es decir, vectorial (front-b-10 §3).
2. **Orden exactamente 6**, es decir, algún ángulo vale 1 o 5 (sextos).
3. **Orden 6 también sobre los espinores.** El generador actúa sobre un peso de espinor
   s = (±½, ±½, ±½) con la fase e^{2πi s·(a,b,c)/6}, y su potencia sexta vale (−1)^{a+b+c}. Para que
   el grupo siga siendo ℤ₆ (y no ℤ₁₂, que metería 2² = 4), a + b + c tiene que ser par.

Entonces, salvo la orientación de cada plano y el orden, **el giro es Z6-I = (1, 1, 2)/6 o Z6-II =
(1, 2, 3)/6**. Los dos tienen **exactamente un plano girado ⅓** (el ángulo 2/6 = ⅓).

**Demostración.** Si ningún ángulo fuera 2 o 4 (un plano ⅓), los tres estarían en {1, 3, 5}, que son
impares. La suma de tres impares es impar, lo que contradice la condición 3. Así que hay un 2 o un 4.
Con un 1 (condición 2) y un 2, el tercero tiene que dar suma par: 1 + 2 + 1 = 4 o 1 + 2 + 3 = 6 (los
demás valores, salvo orientación, repiten estos o dan suma impar). ∎ *(Código:
`order6_right_twists`, que enumera los 5³ = 125 casos.)*

**Puntos fijos.** Un plano girado una fracción x de vuelta tiene |1 − e^{2πix}|² puntos fijos: 1 para
x = ⅙, 3 para x = ⅓ y 4 para x = ½. Z6-I tiene 1 · 1 · 3 = 3 y Z6-II tiene 1 · 3 · 4 = 12. **El factor
3, el de los tres puntos fijos del plano ⅓, está en los dos.**

**La supersimetría.** En los dos casos hay signos con ±a ± b ± c = 0: 1 + 1 − 2 = 0 y 1 + 2 − 3 = 0.
Son las relaciones ⅙ + ⅙ = ⅓ y ⅙ + ⅓ = ½ del propietario. Eso da un espinor invariante, un gravitino
en 4 dimensiones. Pero cada giro tiene dos levantamientos a los espinores, que difieren en (−1)^F, y
**los dos tienen orden 6**. El otro levantamiento quita el gravitino sin cambiar los planos. Así que el
plano ⅓ no depende de la supersimetría del espacio-tiempo, que el propietario no exige.

**Lectura** *(argumento físico)*. Las tres cosas que pedíamos explicar salen del mismo sitio:

* **D = 4.** El ajuste de niveles con 6A a la izquierda permite un solo plano ⅓ (R1234), y R1505 dice
  que, de todos modos, solo puede haber uno.
* **La quiralidad del sector ⅙.** Exige que ningún plano quede quieto (condición 1).
* **El 3.** Es el número de puntos fijos del plano ⅓, que la paridad 2 · 3 hace obligatorio.

El ingrediente común es «orden exactamente 6 = 2 · 3 sobre todos los campos». El primo 2 obliga a que
la suma sea par, y eso fuerza un ángulo de un tercio.

## 3. R1500: el vector de Kostant tiene la misma norma en todas las redes

**Enunciado.** Para cualquier elemento de Weyl w con forma ∏ d^{e_d},

    |V_K|² = Σ_d e_d (d − 1/d) / 12.

Para 6A: [2·(1 − 1) + 2·(2 − ½) + 2·(3 − ⅓) + 2·(6 − ⅙)] / 12 = (0 + 3 + 16/3 + 35/3) / 12 = 20/12 =
**5/3**.

**De dónde sale.** La «fórmula extraña» de Freudenthal y de Vries dice que |ρ|² = h · dim/12 para un
sistema simplemente enlazado. Así, |ρ/h|² = dim/(12h). Por ejemplo, para D₄: dim = 28 y h = 6, así que
28/72 = 7/18, que coincide con (9 + 4 + 1 + 0)/36 = 14/36. Sumando sobre las piezas de Coxeter de w se
obtiene la fórmula, que además es exactamente el doble de la energía de vacío de los bosones girados
(`twisted_energy`). Esa es la razón por la que el marco del desplazamiento reproduce la energía del
marco del giro.

**Consecuencia.** V_K vive en las direcciones que w mueve y μ en las que deja quietas, así que son
perpendiculares y V² = 5/3 + μ². El ajuste de niveles (V² ∈ ℤ/3) queda **μ² ∈ ℤ/3**, el mismo en todas
las redes. *(Código: comprobado en N(D₄⁶) y en los elementos IV e I de N(E₆⁴); también que 6V_K ∈ N.)*

## 4. R1501: N(D₄⁶) es «Leech con raíces»

**El elemento.** Los elementos de Weyl de D₄ con autovalores de orden 1, 2, 3 o 6 tienen polinomios
característicos hechos con Φ₁ = x − 1, Φ₂ = x + 1, Φ₃ = x² + x + 1 y Φ₆ = x² − x + 1. La forma 6A,
1²2²3²6², pide en total Φ₁⁸ Φ₂⁴ Φ₃⁴ Φ₆². En W(D₄), Φ₆ solo aparece en el elemento de Coxeter, con
Φ₂²Φ₆. Un 3-ciclo con signo tiene autovalores −1, e^{±2πi/6}, y la paridad de los cambios de signo
obliga a un −1 más. Φ₃² no existe en W(D₄). Así que **la única posibilidad es dos elementos de Coxeter
de D₄ (Φ₂²Φ₆) y cuatro de un A₂ dentro de D₄ (Φ₁²Φ₃)**, salvo dónde se colocan y la clase de
conjugación dentro de cada W(D₄) (no hemos comprobado si la trialidad da clases distintas).
*(Argumento en papel; la forma se comprueba con código, `cyclotomic_frame`.)*

**Las clases de planos.** El retículo fijo N^w tiene rango 8. Tiene 720 pares de vectores que dan una
base A₂(2), y caen en dos clases (según det K′, con K′ = N^w ∩ F^⊥):

| det K′ | D₁ | H1 | I | cosets quirales (cargas invariantes) | en Leech |
|---|---|---|---|---|---|
| 1728 | 3 | sí | A₂(2)³ | 8 × 27 | clase det 1728, igual |
| 15 552 | 1 | sí | — (det 15 552) | 0 | clase det 15 552, igual |

*(Código: `rotation_data`, `test_r1501_*`.)*

**Lectura.** Es exactamente la estructura de Leech (front-b-7, R1262): mismos determinantes, mismos D₁,
el mismo I = A₂(2)³ y los mismos 8 × 27 estados quirales. La diferencia es que **N(D₄⁶) tiene raíces**.
En el levantamiento quiral que probamos, el grupo gauge que sobrevive es SU(3)³ × U(1)¹⁶, de rango 22
(R1507). Y como cumple H1, el no-go R1285 solo cae aquí por H2: los SU(3) tienen su Cartan fuera de I.
Esto abre una tercera salida al no-go, distinta de (a) b > 0 y de (b) A₅⁴D₄ (que rompe H1).

## 5. R1502: N(E₆⁴), con D₁ = 12 y D₁ = 18

Usamos los elementos de [niemeier_e6.py](../src/strings4d/niemeier_e6.py) que son productos de
elementos de Coxeter sobre subsistemas ortogonales. Son IV = (D₄, 1, A₅ × A₁, 3A₂) e
I = (A₂, A₂, A₅ × A₁, A₅ × A₁). El V, con su pieza C3C6C6, no tiene un V_K de esta forma y lo dejamos.

**La red izquierda tiene puntos fijos propios.** det N^w vale 36 en IV y 81 en I, en lugar de
1296 = 1 · 2² · 3² · 6². Así que D_L² = 1296/36 = 36 (D_L = 6) y 1296/81 = 16 (D_L = 4). Con la fórmula
de front-b-7, D₁ = D_L · 12/i, aparecen valores nuevos:

| elemento | det K′ | D₁ = D_L · 12/i | b | v₃(D₁) | cosets quirales | estados por coset | ¿quiral? |
|---|---|---|---|---|---|---|---|
| IV | 48 | 6 · 12/4 = **18** | 1 | **2** | 80 | 3 | sí |
| IV | 432 | 6 · 12/12 = 6 | 1 | 1 | 8 | 9 | sí |
| I | 108 | 4 · 12/4 = **12** | **2** | 1 | 80 | 6 o 9 | sí |
| I | 972 | 4 · 12/12 = 4 | 2 | 0 | 0 | — | no |

(Aquí v₃(D₁) es el exponente del 3 en D₁. *Código: 120 planos al azar por elemento; solo salen estas
dos clases. No es una clasificación completa de los planos.*)

**Qué confirma.**

* **La regla «quiralidad de las cargas invariantes ⇔ 3 | D₁»** se cumple en las cuatro clases. Con las
  ocho de front-b-7 y las dos de N(D₄⁶) son **14 clases en 5 redes, sin excepción**.
* **La suficiencia con b > 0**, que front-b-9 dejó abierta (R1283), se cumple con D₁ = 6, con D₁ = 12
  (b = 2, el primer caso) y con D₁ = 18.
* **El número de cosets quirales sigue a R1271.** Con v₃(D₁) = 2, el espacio V₃ tiene dimensión
  1 + 2·2 = 5, y una forma no degenerada de dimensión 5 sobre F₃ tiene 3⁴ − 1 = 80 vectores isótropos
  no nulos: los 80 cosets de IV con det 48. Con D₁ = 12 hay 8 clases de orden 3 por 10 clases de
  orden 2 admisibles, que da 80.
* **D₁ no tiene por qué dividir a 12.** Con D_L > 1, la cuenta «3 × 2ᵇ» de front-b-7 se amplía a 3ᶜ·2ᵇ
  con c = 2.

Una demostración general de la suficiencia sigue abierta, pero ya no hay ningún caso conocido sin
comprobar.

## 6. R1503: el teorema de fibras (qué es D₁ en cualquier marco)

**Enunciado** *(comprobado con código)*. Tomamos un elemento de Weyl con forma 6A, un plano y un
levantamiento V = V_K + μ. Proyectamos cada vector x del sector ⅙ (marco del desplazamiento) sobre
las direcciones quietas por w: x = p + y. Entonces, para cada carga invariante p:

    #{x con esa p} = D₁ si p² = ⅓,   y   2·D₁ si p = 0.

**Por qué es lo esperado.** En el marco del giro, un estado sin masa del sector ⅙ tiene un momento
p ∈ I* + h y una excitación de los bosones girados de nivel N, con p²/2 + N = ⅙. Hay dos casos:

* p² = ⅓ y N = 0: un solo estado de osciladores;
* p = 0 y N = ⅙: los dos osciladores α_{−1/6}, uno por cada 6-ciclo.

Cada uno sale con multiplicidad D₁. En el marco del desplazamiento, la parte y lleva la energía
y²/2 = 1 − p²/2 = 5/6 + N, y el número de vectores y de esa norma resulta ser D₁ × (estados de
osciladores). Es la identidad entre la función theta del coset girado y el carácter de los bosones
girados (un argumento físico sobre la transformación modular del sector torcido).

**Comprobación.**

| red y clase | D₁ | levantamientos probados | fibras |
|---|---|---|---|
| D₄⁶, det 1728 | 3 | todos (9 clases) | 27 × 3 (quirales); 18 × 3 + 1 × 6 (trivial) |
| D₄⁶, det 15 552 | 1 | todos | 72 × 1 + 1 × 2 |
| E₆⁴ IV, det 48 | 18 | 25 | 3 × 18; 6 × 18 + 1 × 36 |
| E₆⁴ IV, det 432 | 6 | 9 (todos) | 9 × 6; 12 × 6 + 1 × 12 |
| E₆⁴ I, det 108 | 12 | 25 | 6 × 12, 9 × 12, 4 × 12; 6 × 12 + 1 × 24 |
| E₆⁴ I, det 972 | 4 | 10 (todos) | 16 × 4; 24 × 4 + 1 × 8 |

En todos los casos, la quiralidad de las cargas invariantes coincide con la del marco del giro
(front-b-8): mismos cosets y mismo número de estados por coset. **Esto es la equivalencia de marcos a
nivel de recuentos**, para elementos que cumplen H1. Front-a-4 (R1136) la había dejado sin comprobar.

**Lo que significa D₁.** D₁ depende del marco (R1136), pero tiene un significado que no depende de él:
es el tamaño de las fibras. **Las D₁ «copias» son vectores distintos del marco del desplazamiento que
comparten todas las cargas invariantes y solo difieren en las direcciones que el elemento 6A mueve.**
En particular, el número de estados con una carga invariante dada es siempre múltiplo de D₁.

## 7. R1504: una corrección (aviso temprano)

**El hecho** *(código + cierre modular exacto)*. Tomamos N(D₄⁶) con el plano de det 15 552 (D₁ = 1) y
el levantamiento trivial. El sector ⅙ tiene 74 vectores, y **ninguno tiene su opuesto**. Bajo las 22
cargas U(1) del Cartan completo, el sector es quiral. Pero sus cargas invariantes vienen en pares ±p:
bajo los U(1)⁶ de I es vectorial, como predice R1271. El modelo pasa el cierre modular exacto (defecto
3·10⁻¹⁵). En E₆⁴ I con det 972 (D₁ = 4) pasa lo mismo, con 64 o 104 estados.

**Por qué.** Un vector x está en L* − V y su opuesto −x en L* + V. Los dos conjuntos son distintos en
cuanto 2V ∉ L*. Así que, con el Cartan completo, el sector ⅙ es quiral casi siempre, tenga o no el
plano ⅓.

**La corrección.** «La quiralidad necesita el plano ⅓» (R1263, R1271) es un enunciado sobre las
**cargas invariantes**, es decir, sobre grupos gauge con su Cartan en I (H2). En Leech coinciden con
todo el grupo gauge, porque no hay raíces. Con raíces no coinciden. Lo que el plano ⅓ sí garantiza en
general es:

* si hay quiralidad en las cargas invariantes, entonces 3 | D₁;
* y cada carga invariante sale con multiplicidad múltiplo de D₁ (R1503).

Si el grupo del Modelo Estándar tuviera parte de su Cartan en las direcciones que w mueve, su
quiralidad podría no necesitar el 3. Eso queda abierto. *(Argumento físico.)*

**Control sin H1.** En el perfil de color de N(A₅⁴D₄) (solo lo citamos, sin trabajar en él), el sector
⅙ tiene 64 = 2⁶ estados y D₁ = 2 en el marco del giro (R1136). Ahí ni siquiera el 3 de multiplicidad
aparece. Con H1 roto, el levantamiento tiene una parte de orden 4, y la quiralidad puede venir solo del
primo 2.

## 8. R1506 y R1507: el sabor en N(D₄⁶)

Usamos el levantamiento quiral μ = ((−4, −2), (2, −4), (4, −2))/6 en las componentes 1, 2, 3, con la
forma (a, b, b, b)/6 por componente.

**Las 3 copias son los 3 puntos fijos del plano ⅓** *(código)*. El momento p = x + V de cada estado
tiene una clase en L*/L ≅ K*/K. La parte ℤ₃ de esa clase es la imagen de los 3 puntos fijos del plano
⅓ (front-b-10, R1290). En cada una de las 27 fibras, los tres estados tienen las tres clases distintas:
0, ⅓ y ⅔. Es R1260 de Leech, ahora en una red con raíces y en el marco del desplazamiento.

* **El 6A no es la simetría de familia.** w y w² no conservan el sector ⅙. El ℤ₃ de familia es del
  tipo traslación de front-b-11, no del tipo gauge. Cuadra con front-b-11: rotar los ciclos de A₂ da
  tercios que el pegado de D₄⁶ (solo mitades) no puede absorber.
* **Las familias son singletes del grupo no abeliano.** El grupo gauge es SU(3)³ × U(1)¹⁶: 18 raíces
  sobreviven, 6 en cada una de las componentes 0, 2 y 3. Los 81 estados del sector ⅙ tienen producto 0
  con las 18 raíces.

**El sector ½** *(código)*. Tiene 109 estados de helicidad positiva sin pareja. Todos tienen clase ℤ₃
igual a 0: son neutros de familia, porque θ³ no gira el plano ⅓ (R1300). Forman multipletes no
abelianos: hay 162 movimientos de un estado a otro sumando una raíz. En Leech eran 9 (R1275). Aquí el rango 22
añade muchos más estados cargados.

**Acoplamientos F F F X.** Pedimos conservación de toda la carga izquierda y la regla de giros
5 + 5 + 5 + 3 = 18 ≡ 0 (mód 6):

* hay **432** acoplamientos, **todos «uno de cada familia»**: las tres F tienen clases 0, ⅓ y ⅔;
* intervienen **24 estados X**, todos **singletes** de SU(3)³ (ninguna raíz los mueve), así que los
  acoplamientos son invariantes gauge;
* sus cargas invariantes: 18 distintas con multiplicidad 1 y una con multiplicidad 6.

**Por qué la regla de R1276 ya es exacta.** Las clases ℤ₃ se suman, porque la carga se conserva y la
clase es aditiva. Como X tiene clase 0, las tres F tienen que sumar 0 módulo 3: o las tres iguales o
una de cada. Era la conjetura R1276; en el marco del desplazamiento es una consecuencia directa de la
conservación de la carga. En este modelo, la carga completa elige además solo «una de cada».

**Lectura** *(argumento físico, por comprobar)*:

* Un valor de vacío de un X da un término cúbico F₁F₂F₃, el «ε_{abc}» de tres tripletes. Es una
  textura sin términos diagonales, que mezcla las tres familias a la vez.
* Las preguntas del encargo:
  * ¿**Neutrinos derechos**? Los X son neutros de familia y singletes del grupo no abeliano, lo que
    encaja con un singlete pesado. Pero tienen cargas U(1) y no hemos identificado una hipercarga.
  * ¿**Copias del Higgs**? No, en este modelo: son singletes de familia, no tripletes.
  * ¿**Triplete ⊗ triplete**? Tampoco: el sector ½ no lleva la etiqueta ℤ₃.
* La lectura más natural es **«singletes de sabor que acoplan las tres familias de forma
  democrática»**. Es una predicción de textura (ε_{abc}), no una partícula identificada.

## 9. R1505 de nuevo: qué hipótesis usamos sin decirlo (la pregunta 3)

| hipótesis | ¿se usa? | ¿cambia D = 4 / quiralidad / 3 al quitarla? |
|---|---|---|
| supersimetría del worldsheet (tipo 1) | sí: el lado derecho es superconforme, y el argumento de los modos cero lo usa | se mantiene (el propietario la conserva) |
| supersimetría del espacio-tiempo (tipo 2) | no | **no cambia nada**: R1505 da el plano ⅓ sin ella; (−1)^F la quita |
| autodualidad de Γ | sí: invariancia modular del sector sin torcer | sin ella no hay modelo de red consistente; salir de las redes (CFT no reticulares, tipo Gepner) es otro marco, no estudiado aquí |
| elección del lado derecho | Z6-II sobre A₂ ⊕ D₄ | **no cambia el 3**: cualquier giro de orden 6 válido es Z6-I o Z6-II, y los dos tienen un plano ⅓ (R1505). Z6-I tiene 3 puntos fijos en total, en lugar de 12; no lo hemos construido |
| H1 (levantamiento de orden 6) | en R1271 | **sí cambia**: sin H1 (A₅⁴D₄) hay quiralidad con D₁ = 2 y 64 = 2⁶ estados |
| H2 (Cartan en I) | en R1263–R1285 | **sí cambia la lectura**: con raíces, la quiralidad en todo el Cartan no necesita el 3 (R1504), pero la multiplicidad 3 de las cargas invariantes sigue (R1503) |
| el marco (giro o desplazamiento) | — | D₁ depende del marco, pero el tamaño de las fibras no (R1503) |

**Conclusión.** El 3 es robusto frente a todo lo que el propietario permite relajar:

* la supersimetría del espacio-tiempo;
* el lado derecho;
* la red: Leech, A₁²⁴, A₂¹², D₄⁶ y E₆⁴ dan todas «quiral ⇔ 3 | D₁».

Solo dos cosas lo cambian:

* **romper H1**, que pasa a orden 12 = 2² · 3 y sale de la regla «solo 2 y 3 con N = 6»;
* **mirar la quiralidad en las direcciones que el 6A mueve**, que es otra pregunta.

## 10. Qué es prometedor y qué no

* **Prometedor.**
  * R1505 explica el plano ⅓ sin ningún detalle de la red: es «orden 6 = 2 · 3 sobre los espinores y
    ningún plano quieto». Es la versión más corta de «el plano de D = 4 es el plano de las familias».
  * N(D₄⁶) es una red con raíces, con H1 y con exactamente el 3 de Leech. Escapa del no-go R1285 por
    H2, con un SU(3)³ de nivel 1 con su Cartan fuera de I. Es una candidata limpia para el frente A,
    distinta de A₅⁴D₄.
  * La suficiencia se cumple en todos los casos conocidos, también con b = 1, 2 y con 3² | D₁.
* **Callejones (aviso temprano).**
  * «Quiralidad ⇒ plano ⅓» no es cierto para todo el grupo gauge cuando hay raíces (R1504).
  * El 6A no es él mismo la simetría de familia en D₄⁶.
  * En A₁²⁴ y A₂¹² no hay ningún elemento de Weyl con forma 6A: W(A₁) y W(A₂) no tienen 6-ciclos. Así
    que allí no hay marco del desplazamiento con 6A, y el contador de R1303 solo sirve para
    desplazamientos genéricos. Sus elementos 6A permutan componentes y viven solo en el marco del
    giro (front-b-7).
* **Abierto.**
  * Una demostración de la suficiencia para todo b.
  * La demostración del teorema de fibras (la identidad de caracteres).
  * Si el Modelo Estándar puede vivir en N(D₄⁶) con el color en uno de los SU(3).

## 11. Siguiente paso concreto

1. **N(D₄⁶) como modelo del frente A.** Recorrer los 9 levantamientos de la clase det 1728 con
   `fibre_profile` y el contador R1303 (cuestión de segundos). Buscar uno donde un SU(3) actúe sobre el
   sector ⅙ con tripletes y antitripletes de la misma quiralidad. Ese es el criterio del no-go R1285,
   ahora sin H2.
2. **Demostrar R1503.** Escribir la función theta del coset y + V_K de las direcciones movidas como
   D₁ × el carácter de los bosones girados. Debería salir de la transformación S del sector sin torcer
   con w insertado.
3. **Z6-I.** Construir el lado derecho con (⅙, ⅙, ⅓) y comprobar si el ajuste de niveles con 6A a la
   izquierda deja D = 4 y el mismo 3.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (fórmula de las degeneraciones; ya citada en front-b-7).
* H. Freudenthal, H. de Vries, *Linear Lie Groups*, Academic Press (1969): la «fórmula extraña»
  |ρ|² = h · dim / 12 (simplemente enlazado). Cito el libro de memoria, sin sección comprobada. Aquí la
  fórmula se comprueba con código en cada caso usado.
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple Lie
  group*, Amer. J. Math. 81 (1959) 973–1032: el elemento exp(2πiρ/h) y su relación con el elemento de
  Coxeter. Referencia estándar, no releída. front-a-4 ya usa este vector.
* J. A. Harvey, G. W. Moore, arXiv:1707.08888 (levantamientos de orden doble; ya citado en front-b-9).

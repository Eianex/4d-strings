# Frente A-12 · Las familias son el fondo del pozo, y el sector ⅙ no tiene antiquarks (A/D, E₆⁴, E₇, E₈)

Registros R1520–R1526 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a12.py`](../src/strings4d/front_a12.py); pruebas:
[`tests/test_front_a12.py`](../tests/test_front_a12.py). Las rápidas tardan unos 2 min. Los recorridos
completos (todos los levantamientos de N(D₄⁶), N(D₈³) y de las tres clases de N(E₆⁴) con 3 | D₁) y el
censo de las redes con componentes E₇ y E₈ necesitan `STRINGS4D_SLOW=1` (varias horas en total). Sin
Lean. Continúa [front-a-9.md](front-a-9.md) (R1510–R1515). No toca N(A₅⁴D₄) (lo lleva front-a-11), ni
los moduli, ni Z6-I frente a Z6-II.

## La idea en siete frases

1. **Las familias quirales son el estado fundamental de su clase.** Un estado sin masa del sector ⅙
   es un vector x del conjunto desplazado C = L* − V con x² = 2. En N(D₄⁶) y N(D₈³), un levantamiento
   da 81 familias quirales exactamente cuando **ningún vector de C es más corto que 2**; en los demás
   hay exactamente 3 vectores de norma 5/3 = |V_K|² y el nivel sin masa es un nivel excitado.
   *(Comprobado con código en todos los levantamientos: R1521.)*
2. **En el fondo del pozo, cada raíz ve a cada familia con −1, 0 o +1.** Si x tiene la norma mínima
   de C, entonces |x·α| ≤ 1 para toda raíz α de L (si fuera 2 o más, x − α sería más corto). Así que
   bajo cualquier SU(3) que sobrevive una familia solo puede ser 1, 3 o 3̄, nunca 8 ni 6, y un
   triplete necesita un **empate**: x y x − α a la vez sin masa. *(Demostración de una línea: R1520.)*
3. **En las componentes D los empates solo ocurren en coordenadas ½.** Con las coordenadas de x en
   [−½, ½], x·α = ±1 para α = ±eᵢ ± eⱼ solo si |xᵢ| = |xⱼ| = ½. Un triplete de un SU(3) dentro de una
   D_n necesita tres coordenadas así en el mismo estado. En D₄⁶ el vector V nunca deja más de dos
   (en ninguno de los 15 552 levantamientos): **segunda demostración de R1511, sin presupuesto**.
   En D₈³, V deja tres en la mitad de los levantamientos quirales, pero en el levantamiento quiral
   comprobado cada estado usa como mucho dos.
   *(Demostración + código: R1522.)*
4. **E₆⁴ sí pone color en las familias, pero de un solo lado.** En las clases con D₁ = 18 y D₁ = 6,
   en todos los levantamientos de 54 estados los SU(3) que viven en la componente E₆ girada por 3A₂
   ven **6 tripletes y ningún antitriplete**. En la clase con D₁ = 12 las familias no ven ningún SU(3).
   En los 17 496 levantamientos de las tres clases nunca aparecen tripletes y antitripletes juntos.
   *(Comprobado con código, recorrido completo: R1523.)*
5. **Por tanto «el color cuesta el 3 exacto» es falso tal cual.** Lo que se pierde no es el color,
   sino los **antiquarks**: con D₁ ≠ 3 el color aparece, pero siempre de un solo lado.
6. **Censo de las redes con E₇ y E₈** (E₈³, D₁₆E₈, A₁₇E₇, D₁₀E₇², A₁₁D₇E₆; 282 elementos con la
   forma de 6A). D₁ = 3 con H1 aparece en **tres** elementos: uno de D₁₀E₇² y dos de E₈³. Los tres
   tienen otra vez las piezas de Leech, **D₄² A₂⁴**. Y en los tres **las familias sí llevan color**:
   SU(3) con 9 tripletes, o con las 81 familias convertidas en 27 tripletes, **nunca con
   antitripletes**. **La conjetura R1515 es falsa** fuera de las redes A/D. *(Comprobado con código:
   censo completo para las clases construidas; color en muestras de levantamientos: R1524.)*
7. **El cuadro grande (R1525, R1526).** En todos los modelos calculados, el sector ⅙ nunca lleva
   tripletes y antitripletes del mismo SU(3) a la vez. Conjetura: **el color del sector ⅙ es siempre
   de un solo lado**. Con el 3 exacto y H1 la receta es siempre la de Leech; el color puede estar o no
   (A/D: no; E₇/E₈: sí), pero los antiquarks nunca. Una familia del Modelo Estándar (Q con u^c y d^c,
   de la misma quiralidad) no cabe entera en el sector ⅙: tiene que repartirse entre sectores, como en
   el modelo B.

| Registro | Contenido | Confianza |
|---|---|---|
| R1520 | Lema de Voronoi: en el mínimo de C, \|x·α\| ≤ 1 para toda raíz; bajo un SU(3) solo 1, 3, 3̄, y 3 o 3̄ necesitan empates | demostración en papel; comprobado con código en D₄⁶ y D₈³ |
| R1521 | Quiral ⇔ el mínimo de C es 2; si no, 3 vectores de norma 5/3 = \|V_K\|² | comprobado con código (todos los levantamientos de D₄⁶ y D₈³) |
| R1522 | Empates solo en coordenadas ½ de las componentes D; D₄⁶ sin color por V solo; D₈³ ≤ 2 coordenadas ½ por estado y bloque | demostración + código; la caja \|xᵢ\| ≤ ½, comprobada con código |
| R1523 | N(E₆⁴): color en las familias con D₁ = 18 y 6, siempre de un solo lado (6 tripletes, 0 antitripletes); D₁ = 12 sin color | comprobado con código (recorrido completo, 17 496 levantamientos) |
| R1524 | Censo E₇/E₈: D₁ = 3 con H1 solo en un elemento de D₁₀E₇² y dos de E₈³, todos D₄²A₂⁴; en los tres las familias llevan color de un solo lado: R1515 es falsa | código (censo; color en todos los levantamientos de una muestra de 1000 por elemento); completitud de W(E₇), W(E₈) no demostrada |
| R1525 | Conjetura: el sector ⅙ nunca tiene 3 y 3̄ del mismo SU(3) | conjetura (todos los casos calculados) |
| R1526 | Dicotomía: «3 exacto + H1 ⇒ receta de Leech D₄²A₂⁴ y sector ⅙ sin antiquarks» en los 6 elementos (5 redes) donde ocurre; el color visible completo necesita varios sectores (o romper H1) | argumento físico sobre resultados comprobados |

## 1. Lo básico

Todo es como en [front-a-9.md](front-a-9.md) §1. Recordamos lo mínimo.

* **N** es una red de Niemeier (24 dimensiones, par, autodual) con raíces. **w** es un elemento de su
  grupo de Weyl con la forma de 6A (1²2²3²6²). **F** es un plano A₂(2) fijo por w: las dos direcciones
  transversales del espacio-tiempo (4 = 2 + 2). **L** = N ∩ F^⊥ es lo que queda a la izquierda.
* **El marco del desplazamiento.** El giro θ actúa como la fase exp(2πi V·p), con V = V_K + μ:
  V_K es el **vector de Kostant** (la suma de ρ/h sobre las piezas de Coxeter de w; |V_K|² = 5/3) y
  μ es un vector quieto bajo w (un **levantamiento**). **H1** quiere decir que el levantamiento
  estándar de θ tiene orden 6.
* Un estado sin masa del sector ⅙ es un vector x del **conjunto desplazado** C = L* − V con x² = 2.
* **D₁** es el número de copias de cada carga invariante (la degeneración de puntos fijos de
  Narain–Sarmadi–Vafa, D₁² · det I = 15 552 = 2⁶ · 3⁵). Las familias del Modelo Estándar quieren
  D₁ = 3.
* **El grupo gauge** lo forman las raíces α de L con α·V entero.
* **Color visible** (criterio de R1285): un SU(3) bajo el cual el sector ⅙ tiene, en neto,
  **tripletes y antitripletes a la vez** (los quarks Q y los antiquarks u^c, d^c de una familia tienen
  la misma quiralidad).

Bajo un SU(3) con raíces simples α₁, α₂, un estado x tiene los índices enteros p = x·α₁ y q = x·α₂. La
**trialidad** (p + 2q) mód 3 vale 1 en un 3, 2 en un 3̄ y 0 en un singlete o un 8.

## 2. R1521: las familias quirales son el fondo del pozo

**Qué es el mínimo de C.** C es una red trasladada: sus vectores no pasan por el origen. Su norma
mínima mide cuánta «energía» cuesta el estado más barato del sector ⅙ (energía = norma / 2). Un
estado sin masa necesita exactamente norma 2.

**El resultado** *(código, los 15 552 levantamientos de cada red)*:

| red | levantamientos | estados netos del sector ⅙ | vectores de C más cortos que 2 |
|---|---|---|---|
| N(D₄⁶) | 13 824 | 81 (quirales) | ninguno: el mínimo es 2 |
| N(D₄⁶) | 1728 | 60 | 3 vectores de norma 5/3 |
| N(D₈³) | 13 824 | 81 (quirales) | ninguno |
| N(D₈³) | 1728 | 60 | 3 vectores de norma 5/3 |

**Lectura** *(argumento físico)*. 5/3 es la norma del propio V_K (R1500), la energía 5/6 del vacío
girado. Un vector de norma 5/3 es un estado girado sin carga invariante (p_I = 0 en el marco del giro).
Cuando existe, el nivel sin masa está un ⅙ por encima: son estados excitados, que vienen por pares y
no son quirales en las cargas invariantes. Cuando no existe, la carga invariante más barata tiene
norma ⅓ y **las familias quirales son exactamente los estados fundamentales del sector ⅙**:
5/3 + ⅓ = 2. Es la regla del ⅙ del propietario: el vacío girado se lleva 5/6 de la energía 1 y deja ⅙.

## 3. R1520: el lema de Voronoi (lo general)

**Enunciado.** Sea x un vector de C con la norma mínima de C. Entonces, para toda raíz α de L (rota o
no), |x·α| ≤ 1.

**Demostración.** α está en L y C = L* − V, así que x − α también está en C. Por minimalidad,
|x − α|² ≥ |x|². Desarrollando, |x|² − 2 x·α + 2 ≥ |x|², es decir, x·α ≤ 1. Lo mismo con −α. ∎

**Consecuencias** (con R1521, para las familias quirales, que están en el mínimo):

* Si α sobrevive (α·V entero), x·α es entero, así que **x·α ∈ {−1, 0, 1}**.
* Bajo un SU(3) que sobrevive, el peso de x tiene productos −1, 0 o 1 con las seis raíces. Los únicos
  pesos así son 0 y los pesos del 3 y del 3̄ (un peso del 8 da 2 con alguna raíz). **Una familia en el
  fondo del pozo es 1, 3 o 3̄; nunca 8 ni 6.**
* x·α = 1 quiere decir |x − α|² = |x|²: x y x − α son **dos estados sin masa empatados**. Un triplete
  es un triángulo de tres estados empatados: x, x − α₁ y x − α₁ − α₂.

Así que la pregunta «¿por qué las familias son singletes?» se convierte en «¿por qué no hay
triángulos de empates?».

## 4. R1522: en las componentes D, los empates viven en las coordenadas ½

En una componente D_n usamos coordenadas ortonormales: las raíces son ±eᵢ ± eⱼ.

**La caja.** En todos los estados quirales de D₄⁶ y D₈³, cada coordenada cumple |xᵢ| ≤ ½ *(código)*.
Con eso:

* x·(±eᵢ ± eⱼ) = ±xᵢ ± xⱼ vale ±1 **solo si |xᵢ| = |xⱼ| = ½**.
* Un SU(3) dentro de una D_n usa siempre tres coordenadas (raíces sᵢeᵢ − sⱼeⱼ). Para un peso del 3,
  por ejemplo p = 1, q = 0, hacen falta sᵢxᵢ − sⱼxⱼ = 1 (dos coordenadas ½) y sⱼxⱼ − s_kx_k = 0 (la
  tercera también ½). **Un triplete necesita tres coordenadas ½ en el mismo estado y el mismo bloque.**
* Las coordenadas de x en un bloque D son todas de −V + ℤ o todas de −V + ℤ + ½. Así que |xᵢ| = ½ solo
  donde Vᵢ ≡ ½ (mód 1) o solo donde Vᵢ ≡ 0, según la clase del estado.

**D₄⁶: demostración sin presupuesto.** En la receta de Leech, las coordenadas de V en un bloque son:

* pieza A₂ (un 3-ciclo): (⅓ + m, m, −⅓ + m), con m ∈ ℤ/6 que pone μ; como mucho una coordenada ≡ ½ y
  una ≡ 0;
* punto fijo (1-ciclo): μᵢ, una coordenada;
* pieza D₄ de Coxeter: (½, ⅓, ⅙, 0): una ≡ ½ y una ≡ 0.

En cada D₄ de D₄⁶ (un 1-ciclo y un 3-ciclo, o una pieza D₄) hay **como mucho dos coordenadas de la
misma clase**. El código lo confirma en los 15 552 levantamientos. Así que ninguna familia puede ser un
triplete. Es una segunda demostración de R1511, que ya no usa el presupuesto de ⅙.

**D₈³: lo mismo, estado a estado.** Aquí la primera componente tiene dos 1-ciclos y dos 3-ciclos, y
V puede dejar tres o cuatro coordenadas de la misma clase (en 6912 de los 13 824 levantamientos
quirales). Pero en el levantamiento quiral estudiado, ningún estado tiene más de dos coordenadas ½ en
un mismo bloque, y los únicos empates son los de los SU(2) de las coordenadas (11, 12) y (19, 20),
donde V = (−½, ½): son los dobletes que ya vio front-a-9. *(Código; el recorrido completo de
front-a-9, R1514, cubre todos los levantamientos.)*

**Lo que no está demostrado.** La caja |xᵢ| ≤ ½ es un hecho comprobado, no un teorema: el lema de
Voronoi da |xᵢ ± xⱼ| ≤ 1 y |xᵢ| ≤ 1, pero bajar a ½ exige un vector de L* de la forma eᵢ + (algo
gratis en los otros bloques), que depende del pegado.

## 5. R1523: N(E₆⁴), color en las familias pero de un solo lado

Usamos los elementos de front-a-7 (R1502): IV = (D₄, 1, A₅×A₁, 3A₂) e I = (A₂, A₂, A₅×A₁, A₅×A₁),
con su V_K, y el motor del desplazamiento extendido a componentes E (las raíces simples de E_n en R⁸,
como en Bourbaki). Recorremos **todos** los levantamientos de las tres clases con 3 | D₁ y H1:

| clase | D₁ | levantamientos | estados | grupo no abeliano | color en el sector ⅙ |
|---|---|---|---|---|---|
| IV, det K′ = 48 | 18 | 2304 | 54 | SU(2)¹⁰ × SU(3)³ | los 3 SU(3): **6 tripletes, 0 antitripletes** |
| | | 1536 | 54 | SU(2)⁴ × SU(3)⁶ | 3 SU(3) con 6 tripletes y 0 antitripletes; 3 sin color |
| | | 48 | 144 | SU(2)⁴ × SU(3)⁵ × SO(8) | 16 o 18 tripletes, 0 antitripletes |
| IV, det K′ = 432 | 6 | 1728 | 54 | SU(2)⁴ × SU(3)⁵ | 3 SU(3) con 6 tripletes y 0 antitripletes |
| | | 1728 | 54 | SU(2)⁷ × SU(3)³ | los 3: 6 tripletes, 0 antitripletes |
| | | 432 | 84 | SU(2)⁴ × SU(3)⁶ | 4, 6 o 12 tripletes, 0 antitripletes |
| I, det K′ = 108 | 12 | 7776 + 972 | 72, 48 | SU(2)⁹, SU(2)¹⁰ | no hay SU(3) |
| | | 864 + 108 | 108, 96 | SU(2)⁸ × SU(3)¹⁻² | singletes |

*(Comprobado con código, los 17 496 levantamientos; «tripletes» cuenta el lado que aparezca, la
orientación de cada SU(3) es arbitraria.)*

**Qué significa.**

* Los SU(3) con color viven en la componente E₆ girada por **3A₂** (presupuesto
  ⅓ + 3 · 2/9 = 1 > ⅔). Ahí los empates no necesitan coordenadas ½: los vértices de Kostant de las
  tres piezas A₂ dentro de E₆ forman triángulos.
* **Nunca hay tripletes y antitripletes juntos.** Es el patrón de R1285 (Leech: todo el sector ⅙
  son tripletes del SU(3)₆) y de los levantamientos no quirales de D₈³ (R1514), ahora con el color a
  nivel 1 y con D₁ ≠ 3.
* **Respuesta a la pregunta 2:** el color aparece sin el 3 exacto, pero solo de un lado. «El color
  cuesta el 3 exacto» no es la frase correcta. La correcta es: **«los antiquarks no aparecen nunca en
  el sector ⅙»**.

La clase det K′ = 972 (D₁ = 4) no entra: 3 ∤ D₁ y no es quiral en las cargas invariantes (R1502).

## 6. R1524: el censo de las redes con E₇ y E₈

**Los elementos de W(E_n) con w⁶ = 1.** Una componente E_n no se puede describir con permutaciones con
signo, así que construimos los elementos:

* productos de elementos de Coxeter de subsistemas ortogonales de tipo A₁, A₂, A₅ y D₄, más −1 sobre
  un D₄ y tres reflexiones ortogonales dentro de un D₄ (las clases 4A₁″ y 3A₁″);
* las potencias regulares de Coxeter: c² en E₆ (E₆(a₂)), c³ en E₇ (E₇(a₄)), c⁵ en E₈ (E₈(a₈)), y el
  elemento D₆(a₂) = (3̄, 3̄) de W(D₆), sobre subsistemas E₆, E₇, D₆ elegidos al azar, por el resto.

Los separamos por invariantes de conjugación (polinomio característico, raíces fijadas y negadas por w,
w², w³, y el determinante de la red fija). Salen **15 clases en E₆, 28 en E₇ y 42 en E₈**. En E₆ son
exactamente las 15 clases de orden que divide a 6 de la lista de Carter (1, A₁, 2A₁, 3A₁, 4A₁, A₂,
A₂+A₁, A₂+2A₁, 2A₂, 2A₂+A₁, 3A₂, D₄, A₅, A₅+A₁, E₆(a₂)). Para E₇ y E₈ no hemos comprobado la
completitud contra la tabla de Carter.

**Las combinaciones.** Elegimos una clase por componente (las A y D, con los tipos de ciclos de
front-a-9) de modo que los exponentes ciclotómicos sumen (8, 4, 4, 2), los de 6A. Salen 62 elementos
en E₈³, 48 en D₁₆E₈, 14 en A₁₇E₇, 95 en D₁₀E₇² y 63 en A₁₁D₇E₆. Para cada uno buscamos todos los
planos A₂(2) de N^w, los agrupamos por det K′ (que da D₁) y probamos H1. El det se calcula sin álgebra
simbólica: det K′ = det F · det N^w / g², con g el máximo común divisor de los menores 2 × 2 de los
productos de F con una base de N^w.

**Resultado** *(código)*. De los 282 elementos, 130 tienen alguna clase de planos con D₁ = 3, pero
H1 se cumple solo en **tres**:

| red | piezas por componente | planos D₁ = 3 | con H1 |
|---|---|---|---|
| D₁₀E₇² | D₁₀: tres 1-ciclos, un 3-ciclo y (1̄, 3̄) → A₂ + D₄; E₇: 3A₂; E₇: D₄ | 288 | un tipo de plano |
| E₈³ | 3A₂; A₂ + D₄; D₄ | 192 | un tipo de plano |
| E₈³ | A₂ + D₄; A₂ + D₄; 2A₂ | 12 | un tipo de plano |

(Un «tipo de plano» agrupa los planos por las normas de sus vectores mínimos en cada componente; H1
se prueba en un plano de cada tipo.) **Los tres son D₄² A₂⁴**, la receta de Leech. Junto con R1513:
*en todas las redes de Niemeier con raíces salvo A₅⁴D₄ (que no recorro), D₁ = 3 con H1 solo aparece
con las piezas de Coxeter de Leech*, en seis elementos de cinco redes: D₄⁶, D₈³, A₇²D₅², D₁₀E₇² y dos
de E₈³.

**El color en los tres** *(código: un levantamiento quiral entero, y 1000 levantamientos al azar de
cada uno)*. Los 15 552 levantamientos se reparten igual que en D₄⁶: quirales (81 estados, mínimo de C
igual a 2) o no quirales (60 estados, 3 vectores de norma 5/3). En los quirales:

| elemento | SU(3) con color en las familias | dónde vive |
|---|---|---|
| D₁₀E₇² | 3 SU(3), cada uno con **9 tripletes** (27 estados) y 54 singletes | el E₇ girado por 3A₂ |
| E₈³ (3A₂; A₂+D₄; D₄) | 3 SU(3) con 9 tripletes, y **uno con las 81 familias en 27 tripletes** | el E₈ con 3A₂, y el E₈ con A₂+D₄ |
| E₈³ (A₂+D₄; A₂+D₄; 2A₂) | **dos SU(3)**, cada uno con las 81 familias en 27 tripletes | los dos E₈ con A₂+D₄ |

**En ningún levantamiento hay tripletes y antitripletes del mismo SU(3).** Cuando las 81 familias son
27 tripletes es exactamente el patrón de Leech (R1285), donde todo el sector ⅙ eran tripletes, pero
ahora a nivel 1.

**Qué hipótesis de R1515 falla.** R1515 decía que, con D₁ = 3 y H1, las familias son singletes de
color. Es cierta en las redes A/D (§4: los empates necesitan coordenadas ½, y no hay tres en un mismo
estado y bloque), pero **falsa con bloques E**: allí los vértices de Kostant de 3A₂ o de A₂ + D₄ forman
triángulos de empates. El presupuesto lo permitía (⅓ + 3 · 2/9 = 1 y ⅓ + 2/9 + 7/18 = 17/18). Lo que
sobrevive de R1515 es la mitad débil: **el 3 y la receta de Leech, sí; los antiquarks, no**.

## 7. R1525 y R1526: el cuadro grande

**R1525 (conjetura).** *En todo modelo de este tipo (6A a la izquierda, Z6-II a la derecha), ningún
SU(3) que sobrevive tiene a la vez tripletes y antitripletes en el sector ⅙.* Lo apoyan:

* Leech (R1285): todo triplete;
* N(D₄⁶), N(D₈³), N(A₇²D₅²) (todos los levantamientos, R1511, R1514, R1513);
* N(E₆⁴), las tres clases con 3 | D₁ (todos los levantamientos, R1523);
* N(D₁₀E₇²) y los dos elementos de N(E₈³) con D₁ = 3 y H1 (1000 levantamientos de cada uno, R1524);
* N(A₅⁴D₄) con el levantamiento de orden 12 del perfil de color (front-a-4, R1135): el sector ⅙ solo
  da singletes; el color viene de los sectores ⅓ y sin girar.

No tengo una demostración. El lema de Voronoi dice que en el fondo del pozo solo hay 1, 3 y 3̄; lo
que falta es ver por qué los empates de un SU(3) eligen siempre la misma orientación.

**R1526 (dicotomía, argumento físico sobre resultados comprobados).**

| eslabón | estado |
|---|---|
| Quiral ⇔ las familias son el estado fundamental de C (mínimo 2) | código: D₄⁶, D₈³ (todos los levantamientos) |
| En el fondo del pozo, solo 1, 3, 3̄ y con empates | demostrado (R1520) |
| D₁ = 3 con H1 ⇒ piezas D₄²A₂⁴ (seis elementos en cinco redes) | código (R1513, R1524); A₅⁴D₄ fuera; E₇/E₈ salvo completitud de las clases |
| A/D: familias singletes de color | código (todos los levantamientos) + demostración en D₄⁶ |
| E₇/E₈: familias con color, de un solo lado | código (muestras de 1000 levantamientos) |
| Con D₁ ≠ 3 (E₆⁴) también color de un solo lado | código (todos los levantamientos) |
| El sector ⅙ nunca tiene 3 y 3̄ juntos | conjetura (R1525) |

En una frase: **el 3 de Leech vive en el sector ⅙, y el sector ⅙ no sabe llevar quarks y antiquarks a
la vez.** Con el 3 exacto y H1 la receta es siempre la de Leech; con bloques A/D ni siquiera hay color,
con bloques E hay quarks pero no antiquarks. Una familia completa del Modelo Estándar
tiene que juntar estados de varios sectores, que es exactamente lo que hace el modelo B (los
dobletes de quarks salen del sector ⅓ como un triplete de SU(3) de familia; R1143, R1145). La
pregunta útil ya no es «qué red da color a las 3 copias», sino **«cómo se reparten Q, u^c y d^c entre
los sectores ⅙, ⅓ y ½ con el 3 exacto»**.

## 8. Callejones y aviso temprano

* **Callejón (pregunta 1):** R1515 no se puede demostrar porque es falsa: con bloques E₇ o E₈, la
  receta de Leech con D₁ = 3 y H1 sí pone color en las familias (R1524). Lo que sí está demostrado es
  la reducción (Voronoi + empates) y, en los bloques D, por qué no hay triángulos de empates.
* **Callejón (la hipótesis exacta que falla):** «el presupuesto deja sitio» no basta (D₈³, R1514);
  lo que falla en E₇/E₈ es la falta de coordenadas ½: los empates de las piezas de Kostant dentro de
  un bloque E sí forman triángulos. Y lo que falla siempre, en todas las redes, es el antitriplete.
* **Sin cubrir:** N(A₅⁴D₄) (front-a-11); la completitud de las clases de W(E₇) y W(E₈) (salen 28 y
  42; E₆ coincide con Carter); el recorrido completo de los 15 552 levantamientos de los tres
  elementos E (hecho en una muestra de 1000).

## 9. Siguiente paso concreto

1. **Demostrar R1525** con la orientación de los empates: en el E₈ con A₂ + D₄ las 81 familias son
   27 tripletes; escribir ese triángulo de empates y ver qué fija su orientación (¿la orientación del
   giro, ρ/h frente a −ρ/h?). Si es eso, el teorema sería de una línea y valdría en todas las redes.
2. **Contar quarks y antiquarks por sectores** en los modelos con el 3 exacto (D₄⁶, D₈³): el sector ½
   de D₄⁶ sí tiene tripletes y antitripletes (6 y 3 por SU(3), R1511). ¿Se pueden juntar con los
   singletes de familia del sector ⅙ en algo con forma de familia?
3. **Comprobar R1525 en un levantamiento de orden 12** (H1 roto) fuera de A₅⁴D₄, por ejemplo en las
   clases D₁ = 3 de A₈³.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (la degeneración D₁).
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple Lie
  group*, Amer. J. Math. 81 (1959) 973–1032 (el vector ρ/h; todos los levantamientos de un elemento
  elíptico son conjugados).
* R. W. Carter, *Conjugacy classes in the Weyl group*, Compositio Math. 25 (1972) 1–59 (la lista de
  clases de W(E₆) con la que comparamos).
* N. Bourbaki, *Groupes et algèbres de Lie*, cap. VI, planchas V–VII (las raíces simples de E₆, E₇,
  E₈ en R⁸).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16, tabla 16.1 (los
  códigos de pegado).

# Frente A-15 · ¿Dónde viven las familias de una gran unificación? SU(6) en E₈³ con el 3 exacto, pero el 3 no son los puntos fijos

Registros R1540–R1546 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a15.py`](../src/strings4d/front_a15.py); pruebas:
[`tests/test_front_a15.py`](../tests/test_front_a15.py) (las rápidas, unos 3 min con una CPU; el
recorrido de todos los conjuntos de raíces de los dos elementos de E₈³ necesita `STRINGS4D_SLOW=1`,
unos 20 min cada uno). Censo: [`scripts/front_a15_census.py`](../scripts/front_a15_census.py)
(horas con una CPU). Sin Lean. Continúa [front-a-12.md](front-a-12.md) (R1520–R1526) y
[front-a-9.md](front-a-9.md). No toca N(A₅⁴D₄) (cerrado en front-a-13), ni Z6-I frente a Z6-II.

## La idea en siete frases

1. **La pregunta.** Si el sector ⅙ nunca ve quarks y antiquarks a la vez (R1525), una familia
   entera en un solo multiplete (16 de SO(10), 10 + 5̄ de SU(5), 27 de E₆) no puede vivir en él.
   ¿Puede vivir en otro sector, en un modelo con el 3 exacto (D₁ = 3) y H1?
2. **Sí, en dos modelos.** De los seis elementos con D₁ = 3 y H1 (R1513, R1524), solo los dos de
   **E₈³** dejan un grupo de gran unificación: **SU(6)** en todos los levantamientos quirales (y
   SU(7) en los no quirales). Los de D₄⁶, D₈³, A₇²D₅² y D₁₀E₇² no pasan de SU(4).
   *(Comprobado con código, todos los levantamientos: R1541.)*
3. **Tres familias de SU(5), exactas.** En los levantamientos quirales, cada SU(6) lleva
   **3 × (15 + 6̄ + 6̄)**, la familia clásica de SU(6): bajo SU(5) ⊂ SU(6) es una familia
   10 + 5̄ más un par vectorial 5 + 5̄. El 15 + 6̄ viene del sector sin girar y el segundo 6̄ del sector
   ½. **El sector ⅙ (y el ⅓) son singletes de SU(6).** *(Código: R1542.)*
4. **El 3 de las familias es un triplete de sabor.** Las tres copias forman un **3̄ de un SU(3)
   gauge** que vive en el mismo bloque E₈ que el SU(6): es la cadena E₈ ⊃ SU(3) × E₆ ⊃ SU(3) × SU(6)
   × SU(2) (con el SU(2) roto), el mecanismo clásico de las tres familias del orbifold ℤ₃.
   *(Código: R1543.)*
5. **No son los puntos fijos.** Las D₁ = 3 copias de cada carga invariante del sector ⅙ tienen el
   mismo peso bajo todos los factores no abelianos: **no forman el triplete de sabor**. El sector ⅙
   hace otra cosa: son 27 tripletes del SU(3) de sabor, justo los que **cancelan la anomalía de
   sabor** de las familias (−27 + 27 = 0). *(Código: R1543.)*
6. **Fuera del 3 exacto hay más.** El censo completo de las redes con bloques E (Z6-II, 3 | D₁,
   H1; 309 elementos) da 33 elementos con gran unificación: **SO(10) con 3 dieciséis netos** (desde
   D₁ = 6), **E₆ con 3 veintisietes netos** (D₁ = 12 y 36, todos del sector sin girar) y SU(9) con
   84 + 9 × 9̄. El número de familias sale 3 en la mitad de los casos, pero también 0, 1, 2, 4, 5, 6
   o 9, con D₁ entre 3 y 72: **el 3 de las familias no está atado a D₁**. Y en las 447 filas con un
   factor GUT, **el sector ⅙ no aporta ni un 10, ni un 16, ni un 27 netos**. *(Código: R1545.)*
7. **Veredicto (R1546).** Familias completas de gran unificación y «3 exacto + H1» **son
   compatibles** (E₈³, SU(6)). Pero se pierde la frase «familias = puntos fijos»: las familias no son
   estados del sector ⅙, y su 3 es el triplete de un SU(3) de sabor gauge, no los 3 puntos fijos. El
   sector ⅙ queda como el **compañero de anomalía** de las familias. Pati–Salam: no aparece
   (R1544).

| Registro | Contenido | Confianza |
|---|---|---|
| R1540 | Método: multipletes por órbitas de Weyl (solo minúsculos y adjunta), SU(5) ⊂ SU(n+1), SO(10) ⊂ SO(2n) | comprobado con código |
| R1541 | De los seis elementos con D₁ = 3 y H1, solo E₈³/a y E₈³/b dejan SU(6) (quirales) o SU(7) (no quirales) | comprobado con código (todos los levantamientos) |
| R1542 | E₈³/a, b: 3 × (15 + 6̄ + 6̄) de SU(6) = 3 familias de SU(5); sin girar + sector ½; ⅙ y ⅓ singletes | comprobado con código |
| R1543 | El 3 es un 3̄ de un SU(3) gauge del mismo E₈; el sector ⅙ cancela su anomalía; las copias D₁ no son el triplete | comprobado con código |
| R1544 | Sin familias de Pati–Salam en D₈³ y D₁₀E₇² | comprobado con código (un levantamiento por grupo gauge) |
| R1545 | Censo Z6-II con bloques E (completo): 33 elementos con GUT; SO(10) con 3 × 16, E₆ con 3 × 27, SU(9) con 84 + 9 × 9̄; el número de familias no sigue a D₁; el sector ⅙ nunca da 10, 16 ni 27 | código (censo completo; un levantamiento por grupo gauge) |
| R1546 | Veredicto: GUT y 3 exacto compatibles; el 3 de las familias es sabor, no puntos fijos; el sector ⅙ es el compañero de anomalía | argumento físico sobre resultados de código |

## 1. Lo básico

Todo es como en [front-a-12.md](front-a-12.md) §1. Recordamos lo mínimo.

* **N** es una red de Niemeier (24 dimensiones, par, autodual). **w** es un elemento de su grupo de
  Weyl con la forma de 6A. **F** es un plano fijo por w: las dos direcciones transversales del
  espacio-tiempo. Con Z6-II a la derecha, F es un A₂(2) (vectores de norma 4). **L** = N ∩ F^⊥.
* **Marco del desplazamiento.** El giro θ actúa como la fase exp(2πi V·p), con V = V_K + μ: V_K es el
  vector de Kostant (la suma de ρ/h de las piezas de Coxeter de w) y μ = a·K′/6 es un
  **levantamiento** (a en (ℤ/6)⁶, con la condición a G′ a ≡ 0 mód 12; K′ = N^w ∩ F^⊥).
* **El grupo gauge** sin romper lo forman las raíces α de L con α·V entero. Su rango es siempre 22.
* **Los sectores.** Sector k = 0 (sin girar), 1 (⅙, θ), 2 (⅓, θ²) y 3 (½, θ³). Un estado sin masa
  con carga es un vector x de norma 2 (x² = 2); el código da el número **neto** (zurdos menos
  diestros) de cada carga. **D₁** es la degeneración de puntos fijos del sector ⅙: D₁² · det K′ = 15 552.
* **Qué es una «familia» en cada grupo.** El Modelo Estándar (MS) tiene SU(3) × SU(2) × U(1). Una
  familia del MS cabe en:
  * **SU(5)**: 10 + 5̄ (el 10 lleva Q, u^c, e^c; el 5̄ lleva d^c y L);
  * **SU(6)**: 15 + 6̄ + 6̄ (bajo SU(5): 15 = 10 + 5 y 6̄ = 5̄ + 1, así que es 10 + 5̄ más un par 5 + 5̄);
  * **SO(10)**: un 16 (familia + neutrino diestro);
  * **E₆**: un 27 (= 16 + 10 + 1 de SO(10));
  * **Pati–Salam** SU(4) × SU(2)_L × SU(2)_R: (4, 2, 1) + (4̄, 1, 2).

  Todas contienen a la vez 3 y 3̄ de color. Por eso R1525 las prohíbe en el sector ⅙.

## 2. R1540: cómo se cuentan los multipletes

Para un factor simple G del grupo gauge, la proyección de un estado x da un peso de G con
**índices de Dynkin** p_i = x·α_i (enteros, porque α_i·V es entero). Llevamos el peso a la cámara
dominante con reflexiones y agrupamos.

**Por qué basta con contar órbitas.** Como x² = 2, el peso de x bajo G tiene norma ≤ 2. Un
multiplete solo puede ser sin masa si **todos** sus pesos lo son, y el más largo es el peso máximo.
Las únicas representaciones con peso máximo de norma ≤ 2 son las **minúsculas** (una sola órbita de
Weyl) y la **adjunta**. Ejemplos de normas: en SU(6), 6 → 5/6, 15 → 4/3, 20 → 3/2; en SO(10),
10 → 1, 16 → 5/4; en E₆, 27 → 4/3; las raíces → 2. En cambio el 21 de SU(6) (simétrico) tiene
peso máximo de norma 10/3 > 2: no puede aparecer. Así que el número neto de multipletes de una
representación minúscula es el número neto de estados de su órbita dividido por el tamaño de la
órbita (su dimensión). *(Argumento + código: `irrep_counts`; en todos los casos la división es
exacta.)*

**Ramificaciones usadas.**

* SU(n+1) ⊃ SU(5) × SU(n−4): Λᵏ(n+1) = ⊕_j Λʲ(5) ⊗ Λ^{k−j}(n−4). Con Λ²(5) = 10, Λ³(5) = 10̄,
  Λ⁴(5) = 5̄ salen el 10 neto y el 5̄ neto (`su5_families`). Ejemplo: 15 + 6̄ + 6̄ de SU(6) da (1, 1),
  una familia.
* SO(2n) ⊃ SO(10): para n = 5 el 16 neto es #s − #c; para n ≥ 6 el espinor da 16 y 16̄ por igual
  (vectorial).

*(Comprobado con código: `test_r1540_dynkin_order_and_minuscule_names`.)*

## 3. R1541: solo E₈³ deja una gran unificación con el 3 exacto

Recorremos **todos** los levantamientos admisibles (15 552) de los seis elementos con D₁ = 3 y H1:

| elemento | levantamientos quirales (13 824) | no quirales (1728) |
|---|---|---|
| N(D₄⁶) | SU(3)³ | SU(2)⁹ |
| N(D₈³) | SU(4)² × SU(3) × SU(2)⁴ | SU(4)² × SU(3)² × SU(2)³ |
| N(A₇²D₅²) | SU(2)² | SU(2)⁴ (R1513) |
| N(D₁₀E₇²) | SU(4) × SU(3)³ × SU(2)³ | SU(4) × SU(3)⁴ × SU(2)² |
| N(E₈³)/a (3A₂ ∣ A₂+D₄ ∣ D₄) | **SU(6)** × SU(3)⁴ × SU(2)³ | **SU(7)** × SU(3)⁵ |
| N(E₈³)/b (A₂+D₄ ∣ A₂+D₄ ∣ 2A₂) | **SU(6)²** × SU(3)³ | **SU(7)²** × SU(2)³ |

(Más U(1) hasta rango 22.) *(Código: R1541.)* Ningún SO(10) ni E₆ con el 3 exacto: el único
camino es SU(5) ⊂ SU(6) o SU(7).

## 4. R1542: tres familias de SU(5) en los dos modelos de E₈³

En un levantamiento quiral de E₈³/b (los demás dan lo mismo, ver la prueba lenta), cada SU(6)
lleva, en la orientación en que aparece el 15:

| sector | multipletes de SU(6) |
|---|---|
| sin girar (k = 0) | 3 × 15 + 3 × 6̄ + 20 |
| ⅙ (k = 1) | ninguno: 81 estados, todos singletes de SU(6) |
| ⅓ (k = 2) | ninguno (0 estados netos) |
| ½ (k = 3) | 3 × 6̄ + 20 |

Juntos: **3 × (15 + 6̄ + 6̄) + 2 × 20**. El 20 de SU(6) es su propio conjugado, así que no cuenta
para la quiralidad. Comprobaciones:

* **Anomalía de SU(6).** A(6̄) = −1, A(15) = +2, A(20) = 0. Sin girar: 3·2 − 3 = 3; sector ½: −3.
  Total 0. Ninguno de los dos sectores se cancela solo: **hacen falta los dos**.
* **Bajo SU(5).** 15 → 10 + 5 y 6̄ → 5̄ + 1. Netos: tres 10 (todos del sector sin girar) y tres 5̄
  (el 5 del 15 se cancela con el 5̄ del primer 6̄; los tres 5̄ netos vienen del sector ½).
  **3 familias exactas**, más tres pares 5 + 5̄ (candidatos a Higgs).
* En E₈³/a pasa lo mismo con un solo SU(6) (y SU(3)⁴ × SU(2)³ alrededor).
* En los levantamientos no quirales (SU(7)) también salen netas **3 familias** de SU(5) ⊂ SU(7).

*(Código: R1542; el recorrido de los 3888 conjuntos de raíces distintos de cada elemento es la
prueba lenta.)*

## 5. R1543: el 3 es un triplete de sabor, no los puntos fijos

**El triplete.** Con todos los factores a la vez, el contenido del SU(6) de E₈³/b es

* sin girar: (3̄_F, 15) + (3̄_F, 6̄) + 20,
* sector ½: (3̄_F, 6̄) + 20,

con el **mismo** SU(3)_F en todos. Las tres familias son las tres componentes de un 3̄ de un SU(3)
gauge. SU(6) y SU(3)_F viven en el **mismo** bloque E₈ (el girado por A₂ + D₄). Es la ramificación
clásica

  E₈ ⊃ SU(3) × E₆ ⊃ SU(3) × SU(6) × SU(2): 248 ⊃ (3, 27) + …, con 27 = (15, 1) + (6̄, 2),

con el SU(2) roto: el doblete (6̄, 2) se parte entre el sector sin girar y el sector ½. Es el
mecanismo del orbifold ℤ₃ de toda la vida (tres familias del (3, 27) de E₈ ⊃ SU(3) × E₆; véase
L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B 187 (1987) 25),
aquí con el SU(3) gauge (sabor) en lugar de geométrico.

**El sector ⅙ es el compañero de anomalía.** Los 81 estados del sector ⅙ son 9 × (3_F, 3_F′), con
F′ el SU(3) del otro bloque. Anomalía de SU(3)_F: las familias dan −(15 + 6 + 6) = −27, el sector ⅙
da 9 × 3 = +27. **Total 0.** El 27 = 15 + 6 + 6 de las familias se refleja en los 27 tripletes del
sector ⅙ (que siguen siendo de un solo lado, como dice R1525).

**Las copias de los puntos fijos.** Las 81 cargas del sector ⅙ son 27 cargas invariantes × D₁ = 3
copias. En cada terna, las tres copias tienen **el mismo peso** bajo todos los factores no abelianos
(SU(6)², SU(3)³): las copias de los puntos fijos se distinguen solo por cargas U(1). **El 3 de los
puntos fijos y el 3 de las familias son dos cosas distintas.** *(Código: R1543.)*

## 6. R1544: sin Pati–Salam

Con SU(4) y al menos dos SU(2) (D₈³, D₁₀E₇²) calculamos, para cada SU(4) y cada par ordenado de
SU(2), el índice (netos (4, 2, 1), netos (4̄, 1, 2)) sumado sobre los sectores. Una familia de
Pati–Salam pide (n, n). **Siempre sale (k, 0) o (0, k)**: aparecen (4̄, 2, 2) y (4̄, 1, 2) sueltos,
nunca la pareja. *(Código: un levantamiento de cada grupo gauge; en una exploración previa, 60 conjuntos de
raíces de D₈³ dieron lo mismo.)*

## 7. R1545: el censo de las redes con bloques E (Z6-II)

**Qué recorre** (`z6ii_gut_rows`, [`scripts/front_a15_census.py`](../scripts/front_a15_census.py),
22 min con una CPU). Todos los elementos con forma de 6A de E₈³, D₁₆E₈, A₁₇E₇, D₁₀E₇², A₁₁D₇E₆ y E₆⁴
de front-a-12 (**309**; 213 con V_K de tipo Coxeter, los únicos que el motor sabe tratar); sus planos
A₂(2) agrupados por det K′ y por tipo; solo las clases con **3 | D₁ y H1** (H1 probado en un plano de
cada tipo). Para cada una, el grupo gauge de todos los levantamientos admisibles y, para cada grupo
con un factor GUT (A_n con n ≥ 4, D_n con n ≥ 5, E_n), el espectro exacto de **un** levantamiento.

**Recuento** *(código)*:

| paso | número |
|---|---|
| elementos | 309 (E₈³ 62, D₁₆E₈ 48, A₁₇E₇ 14, D₁₀E₇² 95, A₁₁D₇E₆ 63, E₆⁴ 27) |
| con alguna clase 3 \| D₁ | 169 |
| con alguna clase 3 \| D₁ y H1 | 39 |
| con un grupo GUT en esa clase | **33** |
| filas (factor GUT, grupo gauge, plano) | 447 |

**Familias netas por tipo** (número de filas):

| factor | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 9 |
|---|---|---|---|---|---|---|---|---|
| SU(n) ⊃ SU(5) (10 + 5̄) | 35 | 46 | 51 | **171** | 33 | 12 | 9 | 6 |
| SO(10) (16) | 20 | — | 4 | **5** | 5 | — | 11 | — |
| E₆ (27) | 5 | — | 2 | **9** | 5 | — | 3 | — |

(En SO(2n) con n ≥ 6 los espinores son vectoriales bajo SO(10), y E₇ no da 27 quirales.)

**Con D₁ = 3** solo aparecen los dos elementos de E₈³ de §3–§5: SU(6) o SU(7), siempre con 3
familias. **Con D₁ más grande** aparecen los demás grupos:

| grupo | familias netas | D₁ | ejemplo | de qué sectores |
|---|---|---|---|---|
| SO(10) | 3 × 16 | 6 | E₈³: 3A₂ ∣ A₁+A₅ ∣ D₄, SU(3)⁵ × SU(2)² × SO(10) | 4 sin girar − 1 del ½ |
| SO(10) | 3 × 16 | 36 | E₈³: 4A₂ ∣ D₄ ∣ D₄, SU(9) × SO(10) × SU(2) | 4 del ½ − 1 sin girar |
| E₆ | 3 × 27 | 12 | E₈³: A₂+D₄ ∣ A₂+D₄ ∣ 2A₂, SU(3)² × SU(6) × E₆ | todas sin girar |
| E₆ | 3 × 27 | 12, 36 | D₁₆E₈, E₈³ (varios) | todas sin girar |
| SU(9) | 3 de SU(5) (84 + 9 × 9̄) | 9, 18, 36 | E₈³: 4A₂ ∣ D₄ ∣ D₄ | 84 sin girar; 9̄ del ⅙ y del ⅓ |

El E₆ con 3 × 27 del sector sin girar es el mecanismo de E₈ ⊃ SU(3) × E₆ en estado puro (el (3, 27)
de E₈); el de D₁ = 12 vive en el mismo elemento que el modelo SU(6) de D₁ = 3, en otra clase de
planos.

**El modelo SO(10) de D₁ = 36 en detalle** (`so10_engine`, H1): grupo SU(9) × SO(10) × SU(2) × U(1).

| sector | SO(10) | SU(9) |
|---|---|---|
| sin girar | 16 + (16̄, 2) + 10 + (10, 2) | 84 |
| ⅙ | singletes | **12 × 9̄** |
| ⅓ | singletes | (9, 2) × 3 + 3 × 9̄ |
| ½ | **4 × 16** + 4 × (10, 2) | singletes |

Netos: **3 × 16** de SO(10) (4 − 2 + 1). El SU(9) lleva 84 + 9 × 9̄ (12 + 3 − 6 = 9), que da 3
familias de SU(5) (es el contenido de un modelo de SU(9) de «unificación del sabor» de Frampton;
*referencia a confirmar, no la registro*).

**El sector ⅙ en todo el censo.** En las 447 filas, el sector ⅙ aporta **cero** dieces netos de
SU(5), cero dieciséis de SO(10), cero veintisiete de E₆ y cero espinores de SO(12) o SO(14). Solo
aporta 5̄ (dentro de 9̄ de SU(9) o de 6̄ de SU(6)): los 5̄ contienen d^c (3̄ de color) y L, nunca el 3 de
color, de nuevo de un solo lado. Es R1525 visto desde la gran unificación: **el sector ⅙ puede llevar
la mitad 5̄ de una familia, nunca la mitad 10**. *(Código, todas las filas del censo.)*

**Lo que enseña.** El número neto de familias toma valores de 0 a 9 según el modelo, y 3 familias
netas aparecen con D₁ = 3, 6, 9, 12, 18, 24, 36 y 72. **El 3 de las familias no sigue a D₁**: viene
del bloque E₈ que lleva la gran unificación (SU(3) × E₆, SU(9) con su Λ³, …). Que el 3 sea el valor
más frecuente es lo esperable de E₈ ⊃ SU(3) × E₆.

## 8. R1546: el cuadro grande

**Respuesta a la pregunta 1 (dónde).** Con D₁ = 3 y H1, las familias de gran unificación viven
solo en N(E₈³), en el bloque E₈ girado por **A₂ + D₄**: SU(6) con 3 × (15 + 6̄ + 6̄), del sector sin
girar y del sector ½. Con 3 | D₁ más grande aparecen SO(10), E₆ y SU(9). En ningún caso calculado
hay un multiplete de familia completo (16, 27, 10 + 5̄) en el sector ⅙: en 447 filas del censo, el
sector ⅙ nunca aporta un 10, un 16 ni un 27 netos.

**Respuesta a la pregunta 2 (¿familias = puntos fijos?).** En los dos modelos con D₁ = 3 el número
neto es **3**, pero **no son los puntos fijos**: es el 3̄ de un SU(3)_F gauge del mismo E₈. Qué se
conserva y qué se pierde del cuadro del frente B:

| ingrediente | en E₈³ con SU(6) |
|---|---|
| D = 4 | se conserva (construcción) |
| quiralidad | se conserva: 3 familias netas quirales de SU(5) |
| D₁ = 3 y H1 | se conservan |
| ½ + ⅓ + ⅙ = 1 | cambia de papel: familias = sin girar + ½; el ⅓ está vacío (0 netos); el ⅙ cancela la anomalía de sabor |
| grupo de sabor | ya no es el discreto de los puntos fijos (Δ(27), Δ(54)): es un **SU(3)_F gauge** continuo |
| «3 familias = 3 puntos fijos» | **se pierde**: el 3 es el triplete de E₈ ⊃ SU(3) × E₆ |

**El resultado más limpio.** *Con el 3 exacto y H1, las familias completas de gran unificación son
posibles (SU(6) ⊃ SU(5) en N(E₈³)), pero salen del bloque E₈ y no del sector ⅙; su 3 es el triplete
de un SU(3) de sabor gauge, y el sector ⅙, con sus 3 puntos fijos, es exactamente el compañero que
cancela la anomalía de ese SU(3).* Esto complementa front-b-32: la prohibición del sector ⅙ (R1525)
no impide familias GUT, solo las empuja a los sectores sin girar y ½.

**Lo abierto (ideas a comprobar).**

* Romper SU(6) → SU(5) × U(1) → MS: hay 6, 15 y 20 sin masa. Un 6 rompe SU(6) → SU(5); el 10 ⊂ 15
  podría romper SU(5) × U(1) → MS como en SU(5) invertido. No hay adjuntos (nivel 1). *Idea a
  comprobar.*
* E₈³/b tiene **dos** SU(6), cada uno con sus 3 familias (¿un sector espejo?). E₈³/a tiene uno
  solo: es el más económico.
* El SU(3)_F gauge con las familias en 3̄ y el sector ⅙ en 3: ¿se puede romper de modo que quede la
  jerarquía de masas? *Idea a comprobar.*

## 9. Callejones, cobertura y aviso temprano

* **Callejón:** las familias GUT en el sector ⅙. En todos los casos calculados el sector ⅙ es
  singlete de SO(10), E₆ y SU(6), o lleva solo 9̄ de SU(9) (de un solo lado).
* **Callejón:** Pati–Salam en D₈³ y D₁₀E₇² (R1544).
* **Callejón:** «familias = puntos fijos» en los modelos GUT (R1543).
* **Cobertura del censo.** Completo para Z6-II (planos A₂(2)) en las seis redes con bloques E, pero
  solo clases con 3 | D₁ y H1 (probado en un plano de cada tipo), solo elementos con V_K de tipo
  Coxeter (213 de 309) y un levantamiento por grupo gauge. Las redes solo A/D salen sin GUT con
  D₁ = 3 (R1541), pero con D₁ = 6 o 12 no las he recorrido.
* **Z6-I no cubierto.** El motor del marco del desplazamiento solo sabe Z6-II. Para Z6-I (planos A₂
  de raíces) `e_census_rows` da una cota del grupo gauge sobre todos los μ, sin espectros, y no lo
  he recorrido entero (una prueba en E₈³ mostró SO(10) y SU(6) posibles también en planos A₂).
  *Abierto.*

## Referencias

* L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B 187 (1987)
  25–32 (tres familias del sector sin girar de E₈ ⊃ SU(3) × E₆ en el orbifold ℤ₃).
* R. Slansky, *Group theory for unified model building*, Phys. Rep. 79 (1981) 1–128 (ramificaciones
  de E₈, E₆, SU(n), SO(10); representaciones minúsculas).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577 (D₁).
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple Lie
  group*, Amer. J. Math. 81 (1959) 973–1032 (ρ/h).

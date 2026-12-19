# Frente A-22 · Familias en un factor grande con sector ⅓ cargado: casi siempre Georgi–Glashow; y la regla de los «tres tercios»

Registros R1960–R1966 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a22.py`](../src/strings4d/front_a22.py); pruebas:
[`tests/test_front_a22.py`](../tests/test_front_a22.py) (las rápidas, unos dos minutos con una CPU:
E₈³(a) y D₁₀E₇²(a); `STRINGS4D_SLOW=1` añade modelos del censo reconstruidos desde su fila);
censo: [`scripts/front_a22_census.py`](../scripts/front_a22_census.py) (unos 40 minutos);
las tres preguntas sobre filas del censo:
[`scripts/front_a22_hits.py`](../scripts/front_a22_hits.py) (5–15 minutos por modelo). Sin Lean.
Continúa [front-a-20.md](front-a-20.md) (R1900–R1909), [front-a-19.md](front-a-19.md)
(R1860–R1866) y [front-a-15.md](front-a-15.md) (R1545).

## Resumen en siete frases

1. **La pregunta.** Front-a-20 conjeturó que para pasar el filtro de rotura con una k_Y pequeña
   hacen falta a la vez familias en un factor grande (SU(6), SU(7), SU(9), SO(10), E₆) **y** un
   sector ⅓ (θ², θ⁴) cargado bajo ese factor. Recorremos el censo Z6-II completo de front-a-15
   buscando las dos cosas. *(Código: R1960.)*
2. **Hay muchos candidatos**: 99 filas, 47 tipos (red, elemento, D₁, factor): SU(6) 48, SU(9)
   46, SU(7) 3, SO(10) 2; **E₆ ninguno** (sus 3 × 27 nunca tienen sector ⅓ cargado).
3. **Pero ninguno pasa.** En los 20 modelos probados (cubren 22 de los 47 tipos, incluidos los
   dos SU(7) con D₁ = 3 y los dos SO(10)) hay 22 lecturas de un factor con sector ⅓ cargado: en
   21 la única hipercarga de tres familias es la de Georgi–Glashow (k_Y = 5/3, fuga 0, 6 pares de
   raíces atascadas, ninguna dirección libre), que no se puede romper. La excepción (un SU(6) con
   D₁ = 12) tiene una Y limpia con fuga, pero **cara** (k_Y = 11/3, fuga 3) y **sin ninguna
   dirección D-plana**. *(Código: R1961.)*
4. **El dilema.** Las hipercargas invertidas baratas (k_Y = 8/3, fuga 2) solo aparecen en SU(6)
   cuyo sector ⅓ es **neutro**, y allí la rotura muere: sin dirección D-plana con esa Y (dos
   modelos nuevos) o sin planitud F (E₈³(a), (b)). Sector ⅓ cargado ⇒ Y rígida (o fuga ≥ 3 sin
   D-plano); sector ⅓ neutro ⇒ la rotura solo puede usar θ⁰ y θ³. La conjetura de R1909 **no se
   realiza** en el censo. *(Código + argumento físico: R1962.)*
5. **La regla de los tres tercios (R1908 demostrada para los campos sin girar).** Un campo sin
   girar del plano i tiene x·V ≡ −vᵢ (mód 1), con v = (⅙, ⅓, ½). Un monomio invariante gauge suma
   x·V = 0, así que vᵢ + vⱼ + vₗ tiene que ser entero: solo ⅙ + ⅓ + ½ = 1 (un campo por plano, que
   **es** la regla de los momentos H de W) o ⅓ + ⅓ + ⅓ = 1 (tres del plano ⅓, que no está en W).
   En los espectros completos de seis modelos, **todo** monomio cúbico invariante gauge es término
   de W salvo los «tres tercios»: tres campos sin girar del plano ⅓ o tres del sector ⅓ (θ⁴)³.
   *(Papel + código: R1963.)*
6. **Los tercios son F-planos gratis.** Vevs solo en campos sin girar del plano ⅓ y en un sector
   ⅓ (θ² o θ⁴, no los dos) nunca forman un término F cúbico: la aritmética de los momentos H lo
   prohíbe. Por la misma cuenta, el triplete torcido ⅙ + ⅓ + ½ (sectores θ⁵, θ⁴, θ³) es término
   de W en cuanto es invariante gauge: un Yukawa Q u^c H con un campo de cada sector torcido no
   necesita nada más. *(Papel: R1964.)*
7. **Pero los tercios solos no rompen.** En E₈³(a), E₈³(b) y D₁₀E₇²(a) no hay ninguna rotura
   D-plana con vevs solo en tercios; la de D₁₀E₇²(a) necesita θ³ y θ⁵. *(Código: R1965.)*
   Veredicto (R1966): «fuga pequeña + sector ⅓ cargado» no aparece en el censo Z6-II; no hemos
   encontrado una prueba general de que sea imposible.

| Registro | Contenido | Confianza |
|---|---|---|
| R1960 | Censo: 310 filas, 33 elementos; 99 filas (47 tipos) con 3 familias en un factor grande y sector ⅓ cargado; E₆ nunca | comprobado con código (censo completo, un levantamiento por grupo) |
| R1961 | 20 modelos, 22 tipos, 22 lecturas con ⅓ cargado: 21 solo Georgi–Glashow (atascada); 1 con Y limpia de fuga 3 (k_Y 11/3) sin D-plano | comprobado con código (pruebas lentas + script) |
| R1962 | El dilema: Y invertida (8/3) solo con sector ⅓ neutro, y allí muere en D (dos modelos) o en F (E₈³); la conjetura de R1909 no se realiza | código + argumento físico |
| R1963 | Tres tercios: invariante cúbico ∈ W ⇔ no todos con la misma q; las excepciones son (⅓-plano)³ y (θ⁴)³ | demostración en papel (sin girar) + código (seis modelos, todos los sectores) |
| R1964 | Vevs en {plano ⅓ sin girar} ∪ θ² (o ∪ θ⁴): ningún término F cúbico; el triplete θ³θ⁴θ⁵ siempre en W | demostración en papel (enumeración) |
| R1965 | Tercios solos: ninguna rotura D-plana en E₈³(a), E₈³(b), D₁₀E₇²(a) | comprobado con código |
| R1966 | Cuadro grande y siguiente paso | argumento físico |

## 1. Lo básico

* **El modelo** (como en front-a-15/20): cuerda heterótica en 4 dimensiones; a la izquierda una
  red L de 22 dimensiones (una red de Niemeier sin un plano), a la derecha el giro Z6-II, que gira
  tres planos internos con ⅙, ⅓ y ½ de vuelta (v = (⅙, ⅓, −½); −½ y ½ son el mismo giro). Sectores
  θᵏ: sin girar (k = 0), ⅙ (k = 1, 5), ⅓ (k = 2, 4) y ½ (k = 3). El desplazamiento V (un vector de
  la red dividido por 6) dice cómo actúa el giro sobre las cargas.
* **Supercampo quiral**: (sector k, momento H q, peso x). El momento H dice en qué plano interno
  vive: sin girar (1,0,0), (0,1,0) o (0,0,1); θ²: (⅔,⅓,0); θ³: (½,0,½); θ⁴: (⅓,⅔,0); θ⁵: (⅙,⅓,½).
  Son los únicos valores que aparecen en todos los modelos (`Q_TABLE`, comprobado en E₈³(a),
  E₈³(b), D₁₀E₇²(a)).
* **Término cúbico de W** (reglas de selección, condiciones necesarias): pesos que suman 0 (eso es
  «invariante gauge»), sectores que suman 0 mód 6 y momentos H que suman (1, 1, 1).
* **Factor grande y familias** (front-a-15): SU(n) con n ≥ 5 (familias de SU(5): 10 + 5̄),
  SO(10) (16), E₆ (27). «Sector ⅓ cargado» = algún estado de θ² o θ⁴ con carga bajo ese factor,
  contado sin cancelar pares vectoriales (los pares son justo lo que necesita el cono D).
* **Las tres preguntas** de front-a-20 (R1909): (1) ¿hay una Y de tres familias que se fugue fuera
  de los factores visibles? (si no, las raíces de un SU(5) quedan atascadas, R1901); (2) ¿rodean el
  0 las cargas de los singletes disponibles (dirección D-plana)? (3) ¿sigue habiéndola con la
  planitud F cúbica?

## 2. R1960: el censo

`third_sector_rows` repite el censo de front-a-15 (todos los elementos con forma de 6A de E₈³,
D₁₆E₈, A₁₇E₇, D₁₀E₇², A₁₁D₇E₆ y E₆⁴; clases de planos A₂(2) con 3 | D₁ y H1; un levantamiento por
grupo gauge con factor grande) y añade, para cada factor grande, las familias netas y los estados
del sector ⅓ cargados bajo él (`gross_states`: el índice neto sin cancelar los pares vectoriales).

| factor | filas con 3 familias | … y sector ⅓ cargado |
|---|---|---|
| SU(6) | 121 | 48 |
| SU(7) | 3 | 3 (D₁ = 3) |
| SU(9) | 47 | 46 |
| SO(10) | 5 | 2 (D₁ = 6) |
| E₆ | 9 | **0** |

Son 99 filas y 47 tipos distintos (red, elemento, D₁, factor): 31 en E₈³, 9 en D₁₀E₇², 7 en
D₁₆E₈. 310 filas y 33 elementos en total, como en R1545. Los E₆ con 3 × 27 (todos del sector sin
girar) tienen siempre el sector ⅓ neutro: E₆ no sirve para la conjetura.

## 3. R1961: todos mueren en la pregunta 1

Para cada modelo reconstruimos el motor exacto desde su fila (`census_model`), y en cada lectura de
gran unificación (color y SU(2) dentro de una cadena A₄ del factor) hacemos las tres preguntas
(`three_questions`):

| fila | elemento (E₈³ salvo indicación) | D₁ | factor | Y de tres familias | 2. D | 3. D + F |
|---|---|---|---|---|---|---|
| 103 | 3A₂ ∣ A₂+D₄ ∣ D₄ | 3 | SU(7) | solo GG | sí | sí |
| 144 | A₂+D₄ ∣ A₂+D₄ ∣ 2A₂ | 3 | SU(7) × 2 | solo GG (los dos) | sí | sí |
| 29 | 4A₂ ∣ D₄ ∣ D₄ | 9 | SU(9) | solo GG | sí | sí |
| 5 | 4A₂ ∣ D₄ ∣ D₄ | 36 | SU(9), SU(6) | solo GG (los dos) | sí | sí |
| 132 | 3A₂ ∣ A₁+A₅ ∣ D₄ | 6 | SU(6) | solo GG | no | no |
| 100 | 3A₂ ∣ A₂+D₄ ∣ D₄ | 6 | SU(6) (⅓ cargado) | solo GG | sí | sí |
| 133 | 3A₂ ∣ A₁+A₅ ∣ D₄ | 6 | SO(10) | solo GG (dos) | sí | sí |
| 154 | A₂+D₄ ∣ A₁+A₅ ∣ 2A₂ | 6 | SO(10) | solo GG (dos) | sí | sí |
| 189 | D₁₆E₈ | 6 | SU(6) | solo GG | sí | no |
| 263 | D₁₀E₇² | 6 | SU(6) | solo GG | no | no |
| 298 | D₁₀E₇² | 6 | SU(6) | solo GG | no | no |
| 80 | A₁+A₂+A₅ ∣ 2A₂ ∣ D₄ | 12 | SU(6) (⅓ cargado: 36) | GG y **dos limpias con fuga 3, k_Y = 11/3** | **no** | no |
| 207 | D₁₆E₈ | 12 | SU(6) | solo GG | no | no |
| 284 | D₁₀E₇² | 12 | SU(6) | solo GG | no | no |
| 13 | 4A₂ ∣ D₄ ∣ D₄ | 18 | SU(9) | solo GG | sí | sí |
| 75 | A₁+A₂+A₅ ∣ 2A₂ ∣ D₄ | 18 | SU(6) × 2 | solo GG (los dos) | sí | sí |
| 243 | D₁₆E₈ | 18 | SU(9) | solo GG | sí | sí |
| 72 | A₁+A₂+A₅ ∣ 2A₂ ∣ D₄ | 24 | SU(9) | solo GG | sí | sí |
| 70 | A₁+A₂+A₅ ∣ 2A₂ ∣ D₄ | 24 | SU(6) (⅓ cargado) | solo GG | sí | sí |
| 37 | A₁+A₂+A₅ ∣ A₂+D₄ ∣ A₂ | 72 | SU(9) | solo GG | sí | sí | «Solo GG» quiere decir: la única hipercarga con tres familias limpias es la de Georgi–Glashow,
**k_Y = 5/3, fuga 0, 6 pares de raíces atascadas y ninguna dirección libre** (la familia afín
Y = y₀ + N t tiene N vacía). Por el lema de la fuga (R1901) los bosones X, Y de SU(5) no se rompen
con ningún vev: la lectura muere en la pregunta 1, aunque las preguntas 2 y 3 pasen sin
hipercarga en muchas de ellas.

**La excepción (fila 80).** El elemento A₁+A₂+A₅ ∣ 2A₂ ∣ D₄ con D₁ = 12 tiene dos SU(6); el que
lleva 36 estados del sector ⅓ admite, además de GG, **dos hipercargas con fuga 3 (k_Y = 11/3) y
cargas limpias** (ningún estado sin color con carga fraccionaria). Es la combinación que buscaba
R1909, pero con una fuga mayor que la de las invertidas (3 frente a 2) y, peor, **sin ninguna
dirección D-plana que rompa el SU(6)**, ni siquiera sin hipercarga: muere en la pregunta 2.

**La fuga mínima compatible con tres familias limpias** es, pues: 0 (GG, atascada) en 21 de las
22 lecturas con sector ⅓ cargado, y 3 (k_Y = 11/3) en la otra; nunca 2 o menos. Con k_Y ≥ 11/3 los
acoplamientos medidos ya fallan con el espectro propio de estos modelos (R1865, R1906): la prueba
de un lazo y los Yukawas cúbicos no llegan a plantearse, porque ninguna lectura pasa la rotura.

## 4. R1962: el dilema

Las hipercargas invertidas (k_Y = 8/3 = ⅔ + 2, fuga 2), las mismas que en el SU(6) de E₈³(a) y
(b) (R1902), aparecen en dos modelos nuevos, siempre en el SU(6) **cuyo sector ⅓ es neutro**:

* fila 100 (3A₂ ∣ A₂+D₄ ∣ D₄, D₁ = 6): dos invertidas (36 estados sin color con carga
  fraccionaria) y **ni siquiera dirección D-plana** sin hipercarga;
* fila 70 (A₁+A₂+A₅ ∣ 2A₂ ∣ D₄, D₁ = 24): doce invertidas (60 estados fraccionarios); sin
  hipercarga la etapa A pasa (D con 3 vevs, D + F con 7), pero **con cualquiera de las doce Y no
  hay ninguna rotura D-plana** (filtro completo, etapa B).

El otro SU(6) de esos mismos modelos, con sector ⅓ cargado, solo tiene Georgi–Glashow.

Así que el censo muestra un dilema:

* **sector ⅓ cargado ⇒ Y rígida de Georgi–Glashow** (atascada), con una sola excepción de fuga 3
  y sin dirección D-plana (fila 80). Argumento físico (idea a
  comprobar): las multipletes del sector ⅓ (3 a 9 copias netas de 6, 9 o 7̄) entran en la cuenta
  de anomalías del factor y se cancelan con multipletes de otros sectores que tienen otras cargas
  U(1). Con Y dentro del factor (sin fuga) esas cancelaciones solo miran la representación de
  SU(5) y salen tres familias; una Y que se fuga desplaza la carga de cada multiplete en una
  constante distinta por sector, las cancelaciones dejan de funcionar y aparecen exóticos quirales.
  Cuantos más sectores llevan multipletes del factor, menos sitio queda para la fuga; en los datos,
  ninguno.
* **sector ⅓ neutro ⇒ la rotura solo usa θ⁰ y θ³** (las dos orientaciones sin graduar, R1783), y
  sus invariantes cúbicos en planos distintos son términos de W (R1963): muere en D (filas 100 y
  70) o en F (E₈³(a), (b), R1902).

**La conjetura de R1909 no se realiza en el censo Z6-II de las redes con bloques E.** Lo que no
hemos probado: los 25 tipos que faltan (sobre todo SU(9) y SU(6) con D₁ = 12–72) y otros
levantamientos del mismo grupo gauge; las redes solo A/D (front-a-9 las recorrió para el color, no
para las familias de gran unificación; no las rehacemos aquí: no es barato).

## 5. R1963: la regla de los tres tercios

**El caso sin girar (demostración).** La proyección del orbifold sobre un supercampo quiral del
sector sin girar del plano i exige x·V − q·v ≡ ρ (mód 1), con un ρ que solo depende del plano.
En los datos (`residue_table`): ρ = ⅔, ⅓, 0 para los planos 1, 2, 3, es decir **x·V ≡ −vᵢ**:
−⅙, −⅓, −½. Para tres campos sin girar de pesos x₁ + x₂ + x₃ = 0 (invariante gauge):

  0 = x₁·V + x₂·V + x₃·V ≡ −(vᵢ + vⱼ + vₗ) (mód 1).

Con v = (⅙, ⅓, ½), las diez elecciones de planos dan (`untwisted_plane_triples`):

| planos | suma | ¿entera? |
|---|---|---|
| 1, 2, 3 | ⅙ + ⅓ + ½ = 1 | **sí** |
| 2, 2, 2 | ⅓ + ⅓ + ⅓ = 1 | **sí** |
| 1, 1, 1 | ½ | no |
| 3, 3, 3 | 3/2 | no |
| las seis mixtas | ⅔, ⅚, ⅚, 7/6, 7/6, 4/3 | no |

Un campo por plano es justo la regla de los momentos H ((1,0,0) + (0,1,0) + (0,0,1) = (1,1,1)):
**la invariancia gauge implica la regla de W**, salvo los tres campos del plano ⅓, que suman
(0, 3, 0) y no están en W. Es la regla ⅙ + ⅓ + ½ = 1 de siempre, y la excepción 3 × ⅓ = 1.

**Los sectores girados (comprobación).** En los sectores girados ρ toma varios valores (depende
de los datos de punto fijo; por ejemplo θ³: 0, ⅙, ½, ⅔), así que el argumento no se cierra en el
papel. Contamos todos los monomios cúbicos invariantes gauge del espectro completo
(`all_cubic_invariants`):

| modelo | (0,0,0) en W | (0,0,0) tres tercios | (0,3,3) | (0,2,4) | (3,4,5) | (4,4,4) tres tercios |
|---|---|---|---|---|---|---|
| E₈³(a) | 432 | 134 | 438 | — | — | — |
| E₈³(b) | 756 | 187 | 858 | — | — | — |
| D₁₀E₇²(a) | 98 | 62 | 238 | 18 | 36 | — |
| SO(10), D₁ = 36 | 354 | 361 | 1416 | 54 | 216 | — |
| SO(10), D₁ = 6 | 414 | 116 | 360 | 174 | 72 | **12** |
| E₆, D₁ = 12 | 390 | 361 | 1560 | 162 | 648 | — |

En los seis: **ningún monomio invariante gauge viola la regla de los sectores**, y todos cumplen la
de los momentos H **salvo los que tienen las tres q iguales**, que son siempre «tres tercios»: tres
campos sin girar del plano ⅓, o tres del sector θ⁴ (cuyo momento H suma (1, 2, 0)). Es R1908
generalizado a todo el espectro, con la excepción nueva (θ⁴)³: el mismo 3 × ⅓ = 1 en el sector ⅓.

**Consecuencia.** A orden cúbico, W es «todos los invariantes gauge menos los tres tercios». La
pregunta 3 de front-a-20 («¿hay un invariante fuera de W?») se reduce a: ¿la dirección D-plana
usa tres tercios (o invariantes de orden mayor)? Y la pregunta de los Yukawas se reduce a la red:
**Q u^c H_u está en W en cuanto existe un H con el peso −(x_Q + x_u)** (salvo que los tres sean del
plano ⅓). El fallo de D₁₀E₇²(a) (R1907) es, por tanto, un fallo de la red: no hay doblete con ese
peso.

## 6. R1964: los tercios son F-planos gratis

Llamamos **tercios** a los campos sin girar del plano ⅓ (q = (0,1,0)) y a los de **un** sector ⅓
(θ², q = (⅔,⅓,0), o θ⁴, q = (⅓,⅔,0)). Si dos tercios φ_a, φ_b tienen vev, un término F cúbico
necesita un tercer campo con sector −(k_a + k_b) mód 6 y momento (1,1,1) − q_a − q_b. Las seis
cuentas (`thirds_are_f_flat`):

* plano ⅓ + plano ⅓: hace falta (1, −1, 1) en el sector 0: no existe;
* plano ⅓ + θ⁴: (⅔, −⅔, 1) en el sector 2: no existe;
* θ⁴ + θ⁴: (⅓, −⅓, 1) en el sector 4: no existe;
* y lo mismo con θ² ((⅓, −⅓, 1) en el sector 4; (−⅓, ⅓, 1) en el sector 2).

Ninguna componente negativa es posible: **cualquier conjunto de vevs en tercios es F-plano a orden
cúbico**, sea cual sea el modelo. Mezclar θ² y θ⁴ rompe la regla: θ² θ⁴ pide (0, 0, 1) en el sector
0, un campo sin girar del plano ½, que existe (los términos (0,2,4) de la tabla).

**El triplete ⅙ + ⅓ + ½.** Con los sectores girados θ⁵, θ⁴, θ³ los momentos suman
(⅙,⅓,½) + (⅓,⅔,0) + (½,0,½) = (1,1,1) **sin elegir nada** (`twisted_h_sums`; también θ²θ⁵θ⁵).
Así que un Yukawa con un campo de cada sector girado (por ejemplo Q de θ³, u^c de θ⁴, H de θ⁵) está
en W en cuanto es invariante gauge. Ayudaría si las familias vinieran de sectores girados; en los
modelos del censo Q viene del sector sin girar (D₁₀E₇²(a), R1907) o la Y es la atascada.

## 7. R1965: los tercios solos no rompen

`breaking_filter(keep=is_third(2 o 4))` restringe los vevs a los tercios (la planitud F es
automática por R1964; el MILP lo confirma: con y sin F da lo mismo):

| modelo, lectura | candidatos tercios | rotura D-plana sin Y | con cada Y de tres familias |
|---|---|---|---|
| E₈³(a), SU(6) | 44 | no | no (GG 5/3, invertidas 8/3) |
| E₈³(b), los dos SU(6) | 62 cada uno | no | no (GG 5/3, invertidas 8/3) |
| D₁₀E₇²(a), C = A₂#3, W = A₂#4 | 35 | no | no (las siete Y, 11/3 a 17/3) |

La rotura de D₁₀E₇²(a) (R1905) usa θ², θ³, θ⁴ y θ⁵: los tercios dan la planitud F, pero el cono
D-plano necesita las dos orientaciones, y los tercios de un solo sector ⅓ solo dan una (la
graduación ℤ₃ de R1783: θ² y θ⁴ tienen clases opuestas).

## 8. R1966: el cuadro grande

1. **Lo que se cierra.** «Familias en un factor grande + sector ⅓ cargado» existe en abundancia
   (99 filas), pero en los modelos probados la hipercarga queda rígida en Georgi–Glashow y se
   atasca (21 de 22 lecturas); la única fuga encontrada cuesta 3 (k_Y = 11/3) y no tiene dirección
   D-plana. La conjetura de R1909 no da un modelo en el censo Z6-II con bloques E.
2. **Lo que se entiende.** La regla «⅙ + ⅓ + ½ = 1» no es una regla aparte del superpotencial:
   para los campos sin girar **es** la invariancia gauge (con la proyección del orbifold), y en los
   seis modelos lo es para todos los sectores. Lo único invariante que no está en W son los «tres
   tercios», 3 × ⅓ = 1. De ahí sale por qué el sector ⅓ ayuda en la pregunta 3: sus vevs (con los
   del plano ⅓) son F-planos gratis. Las mismas fracciones del giro que dan D = 4 en el origen del
   proyecto (⅙, ⅓, ½) ordenan también el superpotencial.
3. **¿Es imposible «fuga pequeña + sector ⅓»?** No tenemos una prueba general. La escalera de
   normas de front-b-36 (2, ⅓, ⅔, 1 por sector) vale para el momento fijo por el giro en el marco
   de la red I; en el marco de desplazamiento todos los estados cargados sin masa tienen |x|² = 2 y
   la cota de Cauchy–Schwarz (R1861) no prohíbe una fuga pequeña: un 6 de SU(6) deja 2 − ⅚ = 7/6
   de norma fuera del factor. Lo que lo impide en los datos es la rigidez de la hipercarga (R1962),
   no la norma.

## 9. Callejones y avisos tempranos

* **SU(7) con D₁ = 3** (los dos elementos con sector ⅓ cargado): solo GG, atascada (R1961).
* **SU(9) con 84 + 9 × 9̄** (el contenido de «unificación del sabor»): solo GG, en todos los D₁
  probados (9, 18, 24, 36, 72).
* **SU(6) con sector ⅓ cargado y fuga 3** (fila 80): k_Y = 11/3 limpio, pero sin dirección D-plana.
* **SU(6) invertidos con sector ⅓ neutro** (filas 100 y 70): sin dirección D-plana con la Y.
* **SO(10) con D₁ = 6 y sector ⅓ cargado**: solo GG (dos), como los SO(10) de R1903.
* **E₆**: nunca tiene el sector ⅓ cargado con 3 familias.
* **Vevs solo en tercios**: F-planos gratis, pero nunca D-planos con rotura (R1965).

## 10. Siguiente paso concreto

1. **Una línea de Wilson discreta** (un segundo generador que conmute con θ, R1866): romper el
   factor grande en la propia cuerda dejando Y en sus raíces, que es la salida clásica y la única
   que el censo deja abierta para k_Y = 5/3.
2. **Familias de sectores girados**: buscar en el censo factores cuyas familias netas vengan de
   θ³ y θ⁴ (el SO(10) de D₁ = 36 tiene 4 × 16 del sector ½), donde el Yukawa Q u^c H sería un
   triplete ⅙ + ⅓ + ½ automático (R1964).
3. **Demostrar R1963 para los sectores girados** incluyendo los datos de punto fijo (la regla del
   grupo espacial), y la rigidez de R1962 con un recuento de las cancelaciones por sector.

## Referencias

* L. E. Ibáñez, D. Lüst, *String Theory and Particle Physics*, Cambridge University Press (2012),
  capítulos sobre orbifolds heteróticos (reglas de selección: invariancia gauge, regla del grupo
  espacial, conservación del momento H).
* S. Hamidi, C. Vafa, *Interactions on orbifolds*, Nucl. Phys. B279 (1987) 465; L. Dixon,
  D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl. Phys. B282
  (1987) 13 (reglas de selección de los acoplamientos torcidos).
* A. Font, L. E. Ibáñez, F. Quevedo, *Higher-level Kac–Moody string models and their
  phenomenological implications*, Nucl. Phys. B345 (1990) 389 (a nivel 1 no hay adjuntos).
* M. A. Luty, W. Taylor, *Varieties of vacua in classical supersymmetric gauge theories*,
  arXiv:hep-th/9506098.

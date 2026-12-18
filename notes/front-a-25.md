# Frente A-25 · Nivel superior permutando bloques E₈: qué se gana y dónde se rompe

Registros R2140–R2147 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a25.py`](../src/strings4d/front_a25.py); pruebas:
[`tests/test_front_a25.py`](../tests/test_front_a25.py) (las rápidas tardan medio minuto;
`STRINGS4D_SLOW=1` añade el motor modular exacto sobre el modelo de intercambio, unos cuatro
minutos). Sin Lean. Continúa front-a-19/21/23 (el tope de nivel uno, R2061) y usa la regla de las
órbitas de front-b-37 (R1840: una órbita de longitud ℓ da el subgrupo diagonal a nivel ℓ).

## Resumen en ocho frases

1. **Una permutación cíclica de los tres E₈ es imposible.** El giro debe fijar punto a punto el
   plano F del espacio-tiempo, cuyos vectores tienen norma 4; un 3-ciclo de los bloques solo fija
   vectores (x, xu₁, xu₁u₂) de norma 3|x|², que es múltiplo de 6. Además, la forma 6A no admite
   ningún 3-ciclo de bloques de rango 8. *(Demostración + código: R2140, R2141.)*
2. **Un intercambio ℤ₂ de dos E₈ sí cabe, y la forma 6A lo fija del todo.** El polinomio
   característico obliga a g = (x₁, x₂, x₃) ↦ (x₂, x₁c, x₃w₃) con c y w₃ de forma 1²3² (dos
   elementos de Coxeter de A₂ + A₂). Los autovalores son exactamente los de 6A.
   *(Demostración + código: R2141.)*
3. **Ese modelo es consistente.** En el motor exacto: cierre modular 2·10⁻¹³, proyecciones enteras,
   N = 1, sin taquiones. La red invariante es A₂(2)³ (det 1728); la parte visible a nivel 2 es
   SU(3) × SU(3) (la diagonal de los dos A₂ que c deja fijos). Sin desplazamiento el espectro es
   vectorial. *(Código, motor exacto: R2142.)*
4. **La fórmula de R2061 a nivel k.** Si el color, el SU(2) y la hipercarga viven en la diagonal
   de una órbita de k bloques, φ_Y = (x, …, x) + z con x en el bloque y z oculto, y
   **k_Y/k₂ = 2|x|² − 7/3 + 2|z|²/k**. Como |x|² y |z|² son pares: la razón 5/3 exige x raíz y
   z = 0, y entonces el bosón X es una raíz diagonal que sobrevive si y solo si las cargas son
   enteras: **SU(5) sin romper, como a nivel 1**. Con el grupo exacto del Modelo Estándar,
   **k_Y/k₂ ≥ 5/3 + 4/k**: 17/3 (k = 1), 11/3 (k = 2), 3 (k = 3), 7/3 (k = 6).
   *(Demostración en papel + código: R2143.)*
5. **En el intercambio 6A el color queda suelto y las cargas no pueden ser enteras.** El color a
   nivel 2 es uno de los dos A₂(2) diagonales, que son sumandos ortogonales de la red invariante;
   el vector (a₁ + 2a₂)/3 que φ_Y necesita no está en su proyección. Así que en el sector g hay
   estados (al menos masivos) con Q + t/3 fraccionario, para **cualquier** hipercarga y cualquier
   desplazamiento. *(Demostración + código: R2144.)*
6. **Sin la forma 6A (c = 1, E₈ diagonal completo a nivel 2) el modelo no es modular** sin
   desplazamiento (cierre 83), pero con un desplazamiento h = λ/6, λ² = 8, sí: dos modelos
   consistentes (N = 1, sin taquiones, quirales) con **SO(14) o E₇ a nivel 2 y un multiplete
   quiral en la adjunta**. Es justo lo que faltaba a nivel 1 (R1864: sin adjunta no se puede
   romper el GUT). Pero dan un solo 64 o un solo 56 quiral: **cero familias netas** del Modelo
   Estándar. *(Código, motor exacto: R2145.)*
7. **El balance.** Subir de nivel suaviza el tope (el coste de la pieza oculta se divide por k)
   pero no lo quita: 5/3 sigue siendo GUT a cualquier nivel. Y las razones sin GUT cuestan: a un
   lazo, 11/3 no se alcanza nunca por encima de M_Z, 3 junta g_Y y g₂ a 2·10⁵ GeV (MSSM) y 7/3 a
   2·10¹¹ GeV; el acoplamiento de cuerda crece como √k (R2024). *(Código + argumento: R2146.)*
8. **La salida real.** La permutación no rompe el tope en el grupo de la cuerda, pero cambia dónde
   se rompe el GUT: a nivel 2 existe la adjunta, así que SU(5) o SO(10) puede romperse por un vev
   en la teoría de campos, con k_Y/k₂ = 5/3 exacto y cargas enteras. Lo que falta es la otra
   mitad: tres familias. *(Argumento físico: R2147.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2140 | Un 3-ciclo de los bloques de N(E₈³) solo fija vectores de norma 3|x|² ∈ 6ℤ: nunca fija F (norma 4) | demostración + código |
| R2141 | Forma 6A y órbitas de bloques: ℤ₂ en E₈ obliga a c, w₃ de forma 1²3²; ℤ₃ en E₈ imposible; ℤ₃ en E₆ obliga a c de forma 1⁴2² | demostración + código |
| R2142 | El intercambio 6A de N(E₈³) es consistente: cierre 2·10⁻¹³, N = 1, sin taquiones, I = A₂(2)³, 104 bosones gauge, vectorial sin desplazamiento | código (motor exacto) |
| R2143 | k_Y/k₂ = 2|x|² − 7/3 + 2|z|²/k; 5/3 ⇔ bosón X diagonal sin masa (cargas enteras); grupo exacto ⇒ k_Y/k₂ ≥ 5/3 + 4/k | demostración en papel + código |
| R2144 | En el intercambio 6A el color de nivel 2 es sumando ortogonal: Q + t/3 fraccionario en el sector g para toda hipercarga | demostración + código |
| R2145 | Intercambio sin forma 6A (c = 1): no modular sin desplazamiento; con h = λ/6, λ² = 8: SO(14)₂ × U(1) o E₇,₂ × U(1), N = 1, sin taquiones, una adjunta quiral, un 64 / un 56, cero familias netas | código (motor exacto) |
| R2146 | Balance: el nivel suaviza el tope como 4/k; a un lazo las razones 11/3, 3, 7/3 no unifican cerca de M_U; g_cuerda ∝ √k | código (un lazo) + argumento |
| R2147 | Cuadro grande: la permutación no quita el tope del grupo de cuerda, pero a nivel 2 la adjunta existe y el GUT se puede romper en teoría de campos con 5/3 y cargas enteras; faltan las familias | argumento físico |

## 1. Lo básico

* **El marco.** Como en front-a-12/16: N es una red de Niemeier (aquí N(E₈³), tres copias de la red
  E₈), F es el plano A₂(2) que se pega a los modos derechos (el espacio-tiempo y el giro Z6-II), y
  el giro izquierdo g debe conservar N y **fijar F punto a punto**. Hasta ahora g era un elemento
  del grupo de Weyl (equivalente a un desplazamiento). Una permutación de bloques **no** es de Weyl:
  es un automorfismo «exterior», y no se puede escribir como desplazamiento. Por eso aquí se usa el
  motor exacto de front-a-3 con una rotación de verdad a la izquierda.
* **Nivel por órbita (R1840).** Si g lleva el bloque 1 al 2 y el 2 al 1, las corrientes gauge de los
  dos bloques solo sobreviven en la combinación simétrica J₁ + J₂: el grupo que queda es el
  diagonal, con **nivel 2** (dos copias sumadas). Con un 3-ciclo, nivel 3.
* **La forma 6A.** El giro 6A en las 24 direcciones tiene polinomio característico
  (x − 1)²(x² − 1)²(x³ − 1)²(x⁶ − 1)² = Φ₁⁸Φ₂⁴Φ₃⁴Φ₆², donde Φ_d es el polinomio ciclotómico
  (Φ₁ = x − 1, Φ₂ = x + 1, Φ₃ = x² + x + 1, Φ₆ = x² − x + 1). Es lo que da los ángulos (⅙)², (⅓)⁴,
  (½)² en las 22 direcciones internas y, con ellos, el ajuste de nivel con el Z6-II.

## 2. R2140: el 3-ciclo de los tres E₈ no cabe

**Enunciado.** Sea g = (x₁, x₂, x₃) ↦ (x₃u₃, x₁u₁, x₂u₂) con u_i isometrías de E₈ (cualquier
elemento de Weyl, combinado o no con un desplazamiento, que no cambia la acción sobre la red).
Sus vectores fijos son (x, xu₁, xu₁u₂) con x u₁u₂u₃ = x, de norma |x|² + |x|² + |x|² = 3|x|².
Como E₈ es par, |x|² ∈ {0, 2, 4, …} y la norma es 0, 6, 12, …: **nunca 4**. F contiene vectores de
norma 4 (los de A₂(2)), así que no puede estar fijo. ∎

Comprobado con código (`cyclic_block_obstruction`: la red fija para u = 1 es E₈(3), norma mínima
6). Además (R2141) ningún 3-ciclo de bloques de rango 8 tiene forma 6A. **Callejón sin salida en
N(E₈³)**: el nivel 3 por permutación necesita al menos cuatro componentes iguales (por ejemplo
N(E₆⁴), con F en la cuarta).

## 3. R2141: la forma 6A fija el intercambio

Para una órbita de k bloques con «aplicación de vuelta» c (el producto de los u_i), el polinomio
característico de g en la órbita es P_c(x^k). Para k = 2: Φ₁(y) da Φ₁Φ₂(x), Φ₃(y) da Φ₃Φ₆(x), y
Φ₂, Φ₆ darían Φ₄, Φ₁₂, que 6A no tiene. Con P_c = Φ₁ᵃΦ₃ᵇ de grado a + 2b = 8, y el bloque 3
completando Φ₁⁸Φ₂⁴Φ₃⁴Φ₆², la única solución es **a = 4, b = 2**: c tiene forma Φ₁⁴Φ₃² = 1²3²
(el Coxeter de A₂ + A₂), y w₃ también. Para k = 3: Φ₁(y) → Φ₁Φ₃, Φ₂(y) → Φ₂Φ₆, con a ≤ 4 y b ≤ 2
(grado ≤ 6 < 8): **imposible en E₈**; en bloques E₆ (rango 6) sale exactamente a = 4, b = 2.

El elemento construido (`swap_element`): E₈ ⊃ A₂⁴; c = w₃ = Coxeter de los dos primeros A₂; F =
la diagonal de los otros dos A₂ del bloque 3 (Gram [[4, −2], [−2, 4]]). Su polinomio es el de 6A
y sus ángulos izquierdos son exactamente los de `LEECH_LEFT_ANGLES`.

## 4. R2142: el modelo de intercambio en el motor exacto

| magnitud | valor |
|---|---|
| cierre modular (36 pares, S y T) | 2·10⁻¹³ |
| proyecciones | enteras y no negativas en todos los sectores |
| supersimetría | N = 1 |
| taquiones | 0 |
| red invariante I | A₂(2) ⊕ A₂(2) ⊕ A₂(2), det 1728 |
| bosones gauge | 104 (sector sin torcer): 6 + 8 de Cartan, 12 de norma 1, 6 de 4/3, 36 de 2/3, 36 de 1/3 |
| estados quirales netos por sector (θ⁰ … θ⁵) | 0, 0, 0, 0, 0, 0 |

Lectura. Los 12 de norma 1 = 2/k con k = 2 son las raíces de SU(3) × SU(3) a nivel 2 (la diagonal de
los dos A₂ que c deja fijos). Los de norma 1/3 y 2/3 vienen de órbitas de longitud 6: son raíces del
mismo álgebra diagonal cuya parte de Cartan cae fuera de I (los 8 vectores neutros con p_L²/2 = 1).
Sin desplazamiento todo es vectorial: la quiralidad tiene que venir de un desplazamiento h ∈ I/6.

## 5. R2143: la razón k_Y/k₂ a nivel k

**Montaje.** Una órbita de k bloques iguales B (unimodular, como E₈) con vuelta u; su red
invariante es B^u(k) = {(x, xu₁, …)}: norma k|x|². Color (raíces a₁, a₂), SU(2) (raíz b) y la
hipercarga Y viven en la diagonal; las raíces diagonales tienen norma 2k. Como en R2061 (Y
ortogonal a color y SU(2)):

  φ_Y = Y + b/2 + (a₁ + 2a₂)/3,  |b/2 + (a₁ + 2a₂)/3|² = k(1/2 + 2/3) = 7k/6,  k_Y = 2|Y|².

Ejemplo de la cuenta: |a₁ + 2a₂|² = 2k + 4·2k − 4k = 6k, dividido por 9 da 2k/3; |b/2|² = 2k/4 =
k/2; suma 7k/6.

**Paso 1 (cargas enteras ⇒ φ_Y en la red).** Todos los estados (masivos incluidos) tienen momentos
en I* + nh, y Q + t/3 = φ_Y·p. Que sea entero para todos obliga a φ_Y ∈ I** = I. Como la órbita
es un sumando unimodular, I = B^u(k) ⊕ I_oculto y φ_Y = (x, …, x) + z con x ∈ B^u, z ∈ I_oculto,
ambas de norma par.

**Paso 2 (la fórmula).** k_Y = 2|φ_Y|² − 7k/3 = 2k|x|² + 2|z|² − 7k/3, y como k₂ = k:

  **k_Y/k₂ = 2|x|² − 7/3 + 2|z|²/k.**

Ejemplos: x raíz (|x|² = 2) y z = 0 da 4 − 7/3 = 5/3; con |z|² = 2 suma 4/k: 17/3 a nivel 1 (es
R2061), 11/3 a nivel 2, 3 a nivel 3, 7/3 a nivel 6.

**Paso 3 (5/3 es siempre SU(5)).** Si k_Y/k₂ = 5/3, entonces z = 0 y x es una raíz de B con
x·a₁ = 0, x·a₂ = x·b = 1; ξ = a₁ + a₂ − x es otra raíz (norma 2 + 2 − 2 = 2), el bosón X con
cargas (3, 2)₋₅/₆. Su combinación diagonal sobrevive si y solo si la fase k ξ·v es entera (v la
parte diagonal del desplazamiento). Por otro lado φ_Y·h = k x·v ≡ −k ξ·v (mód 1), porque las raíces
de color sobreviven (k a_i·v ∈ ℤ). Así que **cargas enteras en los sectores torcidos ⇔ bosón X sin
masa**: SU(5)_k sin romper, como a nivel 1. ∎ (Hipótesis: la elevación estándar del giro, sin
signos en las órbitas, como en R2061.)

**Consecuencia.** Con el grupo exacto del Modelo Estándar y cargas enteras: k_Y/k₂ ≥ 5/3 + 4/k.
El nivel divide por k el precio de la pieza oculta, pero 5/3 sigue prohibido.

Comprobado con código: `ky_ratio_ladder` (la escalera de valores) y `level1_x_vectors` (en E₈, los
6 vectores x de norma 2 con esos productos dan todos una raíz ξ).

## 6. R2144 y R2145: por qué el intercambio 6A no sirve, y qué pasa sin 6A

**R2144.** En el modelo 6A, B^c = A₂ ⊕ A₂ **sin pegado** (E₈ ⊃ A₂⁴ con el tetracódigo, de peso
mínimo 3: ninguna palabra vive solo en dos posiciones). El color a nivel 2 es uno de esos A₂
diagonales, y es un sumando ortogonal de I. Entonces la proyección de φ_Y sobre el plano del color
es (a₁ + 2a₂)/3, que no es un vector de A₂: φ_Y ∉ I. Más directo: el vector dual d₁ (d₁·a₁ = 1,
d₁·a₂ = 0) está en I*, y dos estados del sector g que difieren en d₁ tienen Q + t/3 distintos en
⅓: **para toda hipercarga y todo desplazamiento hay estados con carga fraccionaria** (al menos
masivos). Comprobado con código (`colour_glue_test`: sumando ortogonal, (a₁ + 2a₂)/3 fuera de la
proyección) en los dos A₂ diagonales. **Callejón sin salida.**

**R2145.** Sin la forma 6A, c = 1 deja el E₈ diagonal completo a nivel 2 (con el color pegado,
porque la red invariante de los bloques 1 y 2 es todo E₈(2)). Con w₃ = Coxeter de A₂ + A₂ o de A₂,
el motor exacto lo rechaza sin desplazamiento: cierre 83 y proyecciones no enteras. La cuenta que lo
explica: la energía de torsión del sector g es Σ φ(1 − φ)/2 sobre los ángulos; en 6A,
2·(⅙·⅚)/2 + 4·(⅓·⅔)/2 + 2·(½·½)/2 = 5/36 + 4/9 + 1/4 = 5/6; con c = 1 y w₃ = 2A₂,
4·(½·½)/2 + 2·(⅓·⅔)/2 = 1/2 + 2/9 = 13/18. Falta 5/6 − 13/18 = 1/9, y 6 × 1/9 = 2/3 no es entero.
Un desplazamiento h = λ/6 con λ ∈ I suma 6·h²/2 = λ²/12 a esa cuenta; con λ² = 8 suma 8/12 = 2/3 y
lo arregla. Hay dos elecciones mínimas (`c1_shift`):

| modelo | λ | cierre | N | taquiones | grupo visible a nivel 2 | adjunta quiral | quiralidad neta |
|---|---|---|---|---|---|---|---|
| A | diag(x), x de norma 4 en E₈ | 9·10⁻¹³ | 1 | 0 | SO(14) × U(1) (84 raíces de norma 1, rango 7) | 1 (r·v = −½, plano ½) | un 64 y diez 14 de SO(14) |
| B | diag(α) + z, α raíz, z de norma 4 oculto | 9·10⁻¹³ | 1 | 0 | E₇ × U(1) (126 raíces de norma 1, rango 7) | 1 | un 56 de E₇ y singletes |

La adjunta sale de la combinación antisimétrica J₁ − J₂ de los dos bloques intercambiados (fase −1
bajo g) junto con el módulo del plano de ángulo ½ (fase −1): el producto es invariante. A nivel 1
esto no existe (R1864).

**Familias.** Un 64 de SO(14) se parte bajo SO(10) × SO(4) en (16, 2, 1) + (16̄, 1, 2): dos 16 y dos
16̄, **cero familias netas** de SO(10). Un 56 de E₇ bajo E₆ es 27 + 27̄ + 1 + 1: también cero. Los 14
son vectoriales bajo SO(10). Así que estos dos modelos no tienen familias del Modelo Estándar.
*(Código para el recuento; la ramificación es estándar.)*

## 7. R2146: el balance, con números

**Qué gana el nivel.** La pieza oculta cuesta 4/k en vez de 4. A nivel 2 el mínimo sin GUT es
11/3 (en vez de 17/3).

**Qué cuesta.** A un lazo (pendientes del SM y del MSSM, valores medidos de R2024), la escala M a la
que α_Y⁻¹ = (k_Y/k₂)·α₂⁻¹ (`y2_meeting_scale`):

| k_Y/k₂ | nivel donde es el mínimo sin GUT | M (MSSM) | M (SM) |
|---|---|---|---|
| 5/3 | (GUT) | 2.0·10¹⁶ GeV | 1.0·10¹³ GeV |
| 7/3 | 6 | 1.6·10¹¹ GeV | 3.9·10⁷ GeV |
| 3 | 3 | 1.8·10⁵ GeV | 3.7·10³ GeV |
| 11/3 | 2 | nunca (ya en M_Z la razón es 3.33 y baja) | nunca |
| 17/3 | 1 | nunca | nunca |

Y la constante de cuerda crece como √k (R2024: α_cuerda = k·α_U, con α_U⁻¹ = 24.3):
g_cuerda = 0.72, 1.02, 1.25, 1.76 para k = 1, 2, 3, 6, y la escala de Kaplunovsky
M_cuerda = g_cuerda × 5.27·10¹⁷ GeV crece igual.

**Conclusión honesta.** La permutación no escapa del tope: lo convierte en 5/3 + 4/k. Para que una
razón sin GUT junte g_Y y g₂ cerca de 10¹⁶ GeV haría falta k grande (y entonces el acoplamiento de
cuerda se sale de la zona perturbativa), o materia extra que cambie las pendientes (pregunta
abierta, no la descarto). En N(E₈³) en particular la forma 6A ya cierra la puerta (R2140, R2144).

## 8. R2147: el cuadro grande

El tope de nivel 1 tenía dos piezas: (i) con cargas enteras, 5/3 obliga a un bosón X sin masa
(R2061), y (ii) a nivel 1 no hay adjunta, así que ese GUT no se puede romper (R1864). La
permutación **no toca (i)**: a cualquier nivel, en el grupo de la cuerda, 5/3 sigue siendo GUT
(R2143). Pero **quita (ii)**: a nivel 2 la adjunta existe y aparece de hecho (R2145). Así que el
camino «GUT de nivel 2 roto por una adjunta» da k_Y/k₂ = 5/3 exacto, cargas enteras (la red de
cargas no cambia al dar un vev) y el bosón X masivo por mecanismo de Higgs. Lo que no da todavía es
quiralidad de familias: en los dos modelos calculados las familias netas son cero. El precio es el
de R2024: g_cuerda = 1.02 en vez de 0.72. Y no es la forma 6A: en N(E₈³) la forma 6A cierra esta
puerta (R2144). *(Argumento físico.)*

## 9. Lo que no se ha hecho y el siguiente paso

* No se ha buscado un desplazamiento quiral en el modelo 6A (no serviría: R2144 vale para todos).
* En el intercambio c = 1 solo se han probado los dos desplazamientos mínimos (λ² = 8). Un censo de
  h ∈ I/6 (I de rango 10, det 3072) con λ² ≡ 8 (mód 12) buscando un 16 neto de SO(10) es el paso
  directo; cada modelo cuesta unos tres minutos en el motor exacto.
* **Siguiente paso más prometedor**: N(E₆⁴) con un 3-ciclo de tres E₆ (c de forma 1⁴2², que R2141
  permite) y F en el cuarto. Allí el grupo diagonal es E₆^ĉ a nivel 3 (SU(6) × SU(2) o
  SO(10) × U(1)), el mínimo sin GUT sería 3, y la red B^c = E₆ ∩ (2A₁)^⊥ puede tener pegado (hay que
  comprobar si el color queda pegado: es la prueba de R2144). Es la familia de modelos de
  Kakushadze y Tye con grupo a nivel 3 por automorfismo exterior ℤ₃ (Phys. Rev. Lett. 77 (1996)
  2612, de memoria, sin arXiv comprobado).
* Referencia de fondo sobre niveles y normalizaciones exóticas de la hipercarga: Dienes, Faraggi y
  March-Russell, Nucl. Phys. B 467 (1996) 44, arXiv:hep-th/9510223 (de memoria).

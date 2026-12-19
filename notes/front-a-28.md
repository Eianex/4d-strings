# Frente A-28 · Z6-I con candado, contado entero: las familias nunca son solo puntos fijos

Registros R2220–R2227 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a28.py`](../src/strings4d/front_a28.py); pruebas:
[`tests/test_front_a28.py`](../tests/test_front_a28.py) (las rápidas, 5 s; `STRINGS4D_SLOW=1` añade
D₂ en un modelo del censo, el barrido de nivel 6 de los 233 modelos Z6-I, unos 4 min, y el motor
exacto en tres cosets, 1 min). Resumen del censo por coset:
[`scripts/front_a28_uniformity.py`](../scripts/front_a28_uniformity.py) →
`tests/data/front_a28_uniform.json`. Sin Lean. Continúa [front-a-27.md](front-a-27.md) (R2180–R2187)
y [front-b-35.md](front-b-35.md) (R1760–R1764).

## Resumen en siete frases

1. **Un quark no cabe en el sector ⅙ por debajo del nivel 4 (R2220).** Todo estado cargado del
   sector ⅙ tiene carga de norma exactamente ⅓; con SU(3) y SU(2) de nivel k y k_Y = 5k/3, un Q
   (o un u^c, o un e^c) necesita norma 6/(5k), y 6/(5k) ≤ ⅓ exige k ≥ 18/5. **De los niveles que
   permite el candado (2, 3, 6), solo el 6 sirve**, en Z6-I y en Z6-II. *(Papel + código.)*
2. **El candado fija el orden del desplazamiento (R2221).** La trialidad de color es la parte de
   orden 3 de h: con candado h tiene orden 3 o 6 módulo I*, el sector ⅙ es quiral, y 3 divide a D₁.
   *(Papel.)*
3. **D₂ siempre lleva un 3 más que D₁ (R2222).** D₂ = 3^(2 + ν − c_J/2), con ν = v₃(D₁) y
   c_J ∈ {0, 2}: v₃(D₂) > v₃(D₁) en todo modelo Z6-I. *(Papel + censo: 14 tipos y N(A₂¹²).)*
4. **Un solo neto por coset (R2223).** En los 21 520 cosets quirales del censo Z6-I, todas las
   cargas de familia del coset tienen el mismo neto D₁ − D₂k: ni una excepción. *(Código; demostrado
   para D₁ = 3.)*
5. **El teorema de la cuenta (R2224).** En Z6-I con candado, la especie del sector ⅙ (Q, o u^c y
   d^c en la etiqueta espejo) suma (D₁ − D₂k) por peso, y θ² solo puede restarle. **Neto 3 sin
   cancelación entre sectores es imposible para todo D₁**: haría falta D₁ = 3 con k = 0, y D₁ = 3
   obliga a k = 1 (3 − 9 = −6). ν ≥ 2 también es imposible (todo es múltiplo de 9). Queda una
   ventana aritmética, ν = 1 con D₁ ∈ {6, 12, …}: **3 = 12 − 9 o 3 = 6 − 3, familias como saldo,
   no como puntos fijos.** *(Papel + motor.)*
6. **Pero en el censo no hay color de nivel 6 (R2225, R2226).** En los 233 modelos Z6-I del censo
   de Weyl ninguna órbita de raíces da un SU(3) de nivel 6, para ningún desplazamiento; los SU(3)
   de nivel 3 que sí hay no pueden ser el color (R2220). La construcción natural con color en una
   órbita, N(A₂¹²) con el elemento de M12 de ciclos 1·2·3·6 y el plano en la componente fija, es
   consistente y tiene SU(3)₆ × SU(3)₃ × SU(3)₂, pero D₁ = 1: **ningún coset quiral**. *(Código.)*
7. **La tensión es un teorema (R2227).** Con candado: Z6-I da antiquarks quirales gratis, pero sus
   familias nunca son solo puntos fijos; Z6-II da familias = puntos fijos, pero los antiquarks
   dependen de θ², que tiene un toro fijo. **«Cada especie son los puntos fijos de un sector, sin
   cancelación» solo puede cumplirse en Z6-II con θ² quiral.** *(Argumento sobre piezas
   comprobadas.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2220 | quark en el sector ⅙ ⇒ 6/(5k) ≤ ⅓ ⇒ k ≥ 18/5: con candado solo nivel 6 | papel + código |
| R2221 | candado ⇒ h de orden 3 o 6 (la trialidad es su parte de orden 3) ⇒ sector ⅙ quiral, 3 \| D₁ | papel |
| R2222 | D₂ = 3^(2 + ν − c_J/2), c_J ∈ {0, 2}: v₃(D₂) > v₃(D₁) | papel + código |
| R2223 | un solo neto por coset: 21 520 de 21 520 cosets del censo | código (D₁ = 3: papel) |
| R2224 | Z6-I con candado: la especie del sector ⅙ nunca son solo puntos fijos; D₁ = 3 y ν ≥ 2 imposibles; ventana ν = 1 | papel + motor |
| R2225 | ningún SU(3) de nivel 6 en los 233 modelos Z6-I del censo: Z6-I + candado + MS vacío allí | código |
| R2226 | N(A₂¹²), color en el 6-ciclo, Z6-I: consistente, D = (1, 3, 2), ningún coset quiral | código |
| R2227 | la tensión Z6-I / Z6-II como teorema; la única salida «puntos fijos» es θ² quiral en Z6-II | argumento sobre piezas comprobadas |

## 1. Lo básico

* **El escenario** (front-b-22, front-b-35): cuerda heterótica con red izquierda N (par, autodual,
  rango 24) y un giro w de forma 6A. En Z6-I el plano del espacio-tiempo es K = A₂ y la red derecha
  E₆; en Z6-II, K no tiene raíces (o es A₁ + ⟨6⟩). Las cargas gauge U(1)⁶ viven en I = N^w ∩ K^⊥;
  las del sector k están en I* + k h.
* **La escalera de normas** (R1801): un estado cargado del sector ⅙ tiene momento izquierdo p con
  p²/2 = 1/6 (energía del vacío) menos osciladores de tamaño múltiplo de 1/6; si está cargado,
  p² = 2 · 1/6 = **⅓ exactamente**. En θ² el momento es P = p + y con P² = ⅔, p la carga gauge e
  y en la parte de N donde w vale −1 (la red J).
* **D₁, D₂**: cuántas copias da cada carga en los sectores θ¹ y θ² (los «puntos fijos»).
* **k(p)**: cuántos pares ±y de norma ⅓ acompañan a −p en θ² (R1762): el neto de una carga p del
  sector ⅙ es **D₁ − D₂·k(p)**.
* **El candado** (R2183): la trialidad de color es j·t₁ en el sector j. Con t₁ = 1, en Z6-I los
  campos izquierdos con color del sector ⅙ son tripletes y los de θ² antitripletes; θ⁰ y θ³ no
  tienen color.

## 2. R2220: el tamaño de un quark

Si el SU(3), el SU(2) y la hipercarga tienen su Cartan dentro de I (como en front-a-24/27 y
front-b-41), la norma de la carga de un estado es la suma de tres trozos más una parte oculta ≥ 0:

* color: un peso de triplete mide ⅔ en nivel 1, y en nivel k mide **2/(3k₃)**;
* SU(2): un peso de doblete mide ½ en nivel 1, en nivel k **1/(2k₂)**;
* hipercarga: una carga Y con nivel k_Y aporta **2Y²/k_Y** (el nivel de q · y es 2|y|²).

Con k₂ = k₃ = k y k_Y = 5k/3 (2/k_Y = 6/(5k)):

| campo | color | doblete | Y | norma mínima |
|---|---|---|---|---|
| Q | 2/(3k) | 1/(2k) | (1/36)·6/(5k) | (20 + 15 + 1)/(30k) = **6/(5k)** |
| u^c | 2/(3k) | — | (4/9)·6/(5k) | (2/3 + 8/15)/k = **6/(5k)** |
| d^c | 2/(3k) | — | (1/9)·6/(5k) | (2/3 + 2/15)/k = **4/(5k)** |
| L | — | 1/(2k) | (1/4)·6/(5k) | (1/2 + 3/10)/k = **4/(5k)** |
| e^c | — | — | 6/(5k) | **6/(5k)** |

(Son los 10 y 5̄ de SU(5): no es casualidad, 5k/3 es la normalización de SU(5).)

**Consecuencia.** El sector ⅙ solo admite norma ⅓: 6/(5k) ≤ ⅓ ⇔ k ≥ 18/5 = 3,6. Con candado en
Z6-I la especie del sector ⅙ es Q (o, en la etiqueta espejo, u^c y d^c), y las dos cuestan 6/(5k):

| k | 2 | 3 | 6 |
|---|---|---|---|
| 6/(5k) | 3/5 | 2/5 | **1/5** |
| ¿cabe en ⅓? | no | no | **sí** (queda 2/15 de carga oculta) |

Así que **los niveles 2 y 3 con candado mueren** (en Z6-I y en Z6-II, porque la escalera es la
misma). Ojo: niveles mixtos como (k₃, k₂, k_Y) = (3, 6, 10) sí caben (2/9 + 1/12 + 1/180 = 14/45 <
⅓), pero no ajustan los acoplamientos medidos (R2186). θ² (P² = ⅔) admitiría quarks desde el nivel 2.

## 3. R2221: el candado fija el orden del desplazamiento

La trialidad es una función lineal mód 3 de la carga: vale 0 en I* (sector sin torcer) y t₁ = 1
en h. Si h tuviera orden 1 o 2 módulo I*, 2h ∈ I* daría 2t(h) ≡ 0, o sea t(h) ≡ 0: contradicción.
**Con candado, h tiene orden 3 o 6**: la trialidad es exactamente la parte de orden 3 de h. Por
tanto el sector ⅙ nunca contiene a la vez q y −q (sus trialidades son 1 y 2): es quiral, y eso exige
**3 | D₁** (R1271, demostrado para Z6-II; en Z6-I lo confirman los modelos con D₁ = 1 y 2, que no
tienen ningún coset quiral).

## 4. R2222: D₂ siempre lleva un 3 más

Narain–Sarmadi–Vafa: D₂² = det′(1 − g²)/|disc Γ^{g²}| = 3⁹/det I₂ (el giro derecho de θ² es una
rotación de orden 3 sin vectores fijos en E₆, det = 27, y w² tiene 12 direcciones de autovalor ω,
3⁶). Como en R1763, det I₂ = det T · i₂²/3, con T = N^{w²}. Tres hechos:

* T ⊇ S ⊕ J con índice potencia de 2, así que la parte 3 de det T es la de det S por la de det J:
  3^(4 − 2v₃(D_L)) · 3^(c_J), con det S = 1296/D_L² y c_J ≤ 2 (|disc₃ J| ≤ 9, front-b-35);
* el pegado de K = A₂ es 3-ádico y vive dentro de S, así que **i₂ = i**;
* D₁ = 3 D_L / i, o sea ν = v₃(D₁) = 1 + v₃(D_L) − v₃(i).

Juntando: D₂² = 3^(10 − 4 + 2v₃(D_L) − c_J − 2v₃(i)) = 3^(4 + 2ν − c_J). Como D₂ es entero, c_J es
par: **D₂ = 3^(ν+2) (c_J = 0) o 3^(ν+1) (c_J = 2)**. Siempre v₃(D₂) > v₃(D₁).

*Comprobación (código):* los 14 tipos (red, D_L, i) del censo dan D₂ = 9 para D₁ ∈ {2, 3, 6, 12} y
27 para D₁ ∈ {18, 36}; c_J = 2 salvo en el tipo D₁ = 2 (no quiral), con c_J = 0. El modelo de
N(A₂¹²) de §7 (D₁ = 1) da D₂ = 3: la regla con ν = 0 y c_J = 2.

## 5. R2223: un solo neto por coset

El contador rápido de front-b-29 guardó, coset por coset, el neto de cada carga de familia
(`local/front_b29/m*_cheap.json`; el resumen que estaba en el repositorio solo daba un valor por
coset). Releído: **los 21 520 cosets quirales de los 222 modelos contados tienen un único neto**,
y la tabla por D₁ coincide con la de R1492. Para D₁ = 3 es un teorema: J = A₂(2)², cada clase de
valor ½ tiene un solo par ±y (R1760), k = 1 en todas las cargas. En general no lo he demostrado.

**Por qué importa:** con un único neto n por coset, Q y el conjugado de u^c (si los dos vienen del
sector ⅙) tendrían el mismo neto n, y como uno es partícula y el otro antipartícula del Modelo
Estándar, saldrían con quiralidades opuestas. Los antiquarks tienen que venir de estados de θ² que
no son compañeros de cargas del sector ⅙.

## 6. R2224: el teorema de la cuenta en Z6-I

**Qué carga cada sector** (con candado, t₁ = 1, en la etiqueta en que Q son tripletes):

* **θ¹:** tripletes, cada peso p con D₁ copias. Solo Q (y conjugados de u^c, d^c).
* **θ²:** antitripletes. Los compañeros −q + y de las cargas del sector ⅙ (D₂ por par, R1762), y
  estados sin compañero: con y ≠ 0 (D₂ por par) o con momento fijo por w (y = 0, norma de carga ⅔),
  que el motor da en múltiplos de **D₂/3** (3 o 6 con D₂ = 9; 9 con D₂ = 27).
* **θ⁰, θ³:** sin color (leptones, Higgs).

Así, para la especie S del sector ⅙ (Q; o u^c y d^c en la etiqueta espejo, que es el mismo Modelo
Estándar con 3 ↔ 3̄ e Y → −Y):

  neto(S) = Σ_p (D₁ − D₂·k(p)) − r,   r ≥ 0 (antiestados de θ²).

**Teorema.** *En un modelo Z6-I consistente con candado y Cartan del MS en I:*

1. **S nunca son solo puntos fijos.** Neto 3 con todos los k(p) = 0 y r = 0 pide m·D₁ = 3 (m pesos
   distintos), o sea D₁ = 3 y m = 1. Pero D₁ = 3 obliga a J = A₂(2)² y a h de orden 3 (R1760,
   R1761), con k = 1: neto 3 − 9 = −6. **Así que el neto 3 de S siempre es una cancelación entre
   θ¹ y θ²**, para todo D₁, no solo D₁ = 3 (generaliza R1763).
2. **D₁ = 3 muere del todo:** cada peso de S da −6 < 0, y θ² solo resta.
3. **ν = v₃(D₁) ≥ 2 muere:** 9 | D₁, 27 | D₂ y las unidades D₂/3 de θ² son múltiplos de 9: todo
   neto de una especie con color es múltiplo de 9, nunca 3. *(La regla D₂/3 está comprobada con el
   motor en tres modelos, no demostrada.)*
4. **La ventana que queda:** ν = 1, D₁ ∈ {6, 12, 15, 21, 24, …} y un peso con D₁ − D₂k > 0. Los
   saldos más pequeños (D₂ = 9, r en unidades de 3):

| D₁ | saldo que da 3 | lectura |
|---|---|---|
| 3 | 3 − 0 | prohibido (k = 1 obligado) |
| 6 | 6 − 3 | 6 puntos fijos de θ¹ menos 3 antiestados de θ² con momento fijo |
| 12 | 12 − 9, o 12 − 3 − 3 − 3 | 12 puntos fijos menos un par de θ², o menos tres de momento fijo |
| 18, 36 | ninguno | todo es múltiplo de 9 |

**Lectura física.** En Z6-I «tres familias netas» siempre significa un saldo entre dos sectores
(por ejemplo 12 − 9), nunca «los tres puntos fijos». Los antiquarks sí pueden ser puntos fijos
limpios de θ² (un estado de momento fijo con 3 copias). Con mente abierta, los estados que se
cancelan son pares vectoriales pesados, no un defecto; pero la idea «familias = puntos fijos» no
sobrevive en Z6-I.

*Motor exacto* (prueba lenta): en E₆⁴ con D₁ = 3 la familia da (0, 3, −9, 0) y los estados de θ²
sin compañero, de norma ⅔, dan 3; en E₆⁴ con D₁ = 6 (coset de orden 6) la familia da 6 y θ² lleva
9 (y ≠ 0, norma ⅓), 3 y 6 (norma ⅔); en D₁₀E₇² con D₁ = 18 la familia da (0, 18, −54, 0) y θ²
lleva 9: todo múltiplo de 9.

## 7. R2225–R2226: ¿hay color de nivel 6 en Z6-I?

**El censo (R2225).** Un bosón gauge del sector sin torcer tiene carga c = (1/ℓ) Σ w^j α (la media de
una órbita de raíces de N ortogonales a K, R1840), y un SU(3) de nivel 6 necesita seis cargas de norma
⅓ en forma de A₂. Como esto se mira **antes** de la proyección del desplazamiento, vale para todos los
cosets. Resultado en los 233 modelos consistentes del censo Z6-I:

| red | D₁ | cargas de norma ⅓ | SU(3) de nivel 6 |
|---|---|---|---|
| E₆⁴ (204 modelos) | 3, 6, 12, 36 | 0 | no |
| D₁₀E₇² (29 modelos) | 2, 3, 6, 18 | 0, 4, 8 o 16 (factores SU(2)₆) | no |

Las raíces que sí aparecen tienen norma ⅔ (nivel 3; por ejemplo 18 en el modelo VIII de E₆⁴), 1
(nivel 2) o mayor, y R2220 descarta esos niveles para el color; el nivel 1 no admite candado (R2183). **Conclusión: en el
censo Z6-I no hay ningún modelo con candado y el Modelo Estándar.** El detector se comprueba en un
control: A₂⁶ con w la permutación cíclica da exactamente un SU(3) de nivel 6.

**La construcción natural (R2226).** Color «de una órbita del giro» en Z6-I: N(A₂¹²) con el elemento
de M12 de ciclos 1·2·3·6 (`niemeier_a2.PERM_6B`, forma 6A) y el plano del espacio-tiempo en la
componente fija (K = A₂, red derecha E₆). Es consistente (Γ par unimodular y preservada, H1,
cuantización del espín) y su grupo antes de la proyección es **SU(3)₆ (6-ciclo) × SU(3)₃ (3-ciclo) ×
SU(3)₂ (2-ciclo)**: el color de nivel 6 que pedía R2220. Pero D = (1, 3, 2): **D₁ = 1, y no hay ningún
coset quiral** (R1271, R2221). Cualquier holonomía no trivial sobre un ciclo (el producto de los
giros de A₂ a lo largo del ciclo) cambia el polinomio característico y rompe la forma 6A, y la
componente fija debe quedar fija para ser K; así que con esta permutación no hay otra elección.

## 8. R2227: la tensión es un teorema

Con candado, en todo modelo 6A consistente con un plano ⅓ y el Cartan del MS en I:

* **Z6-I** (θ² solo con puntos fijos): los antiquarks son quirales gratis (R2184), pero **la especie
  del sector ⅙ nunca son solo puntos fijos** (R2224.1): su neto 3 es siempre un saldo entre θ¹ y θ²,
  y además hace falta ν = 1 con D₁ ≥ 6.
* **Z6-II** (θ² con un toro fijo): θ¹ da exactamente D₁ por carga, sin compañeros (R1802), y con
  D₁ = 3 las familias son los tres puntos fijos (R1804); pero los antiquarks solo pueden venir de θ²
  (R2184), donde la quiralidad no es automática.

**Enunciado.** *«Cada especie quiral del Modelo Estándar son los puntos fijos de un único sector, sin
cancelación entre sectores» se cumple, si se cumple, solo en Z6-II con un θ² quiral en antitripletes.*
Z6-I lo viola siempre para la especie del sector ⅙. Es la versión general de la tensión de R2184:
no es un accidente del censo, sale de la aritmética D₁ − D₂k y de D₁ = 3 ⇒ k = 1.

## Callejones (avisados pronto)

* **Niveles 2 y 3 con candado:** un quark no cabe en el sector ⅙ (R2220).
* **Z6-I con D₁ = 3 o con 9 | D₁:** nunca 3 netas, en ninguna etiqueta (R2224).
* **Z6-I del censo de Weyl (E₆⁴, D₁₀E₇²):** no hay color de nivel 6 (R2225).
* **N(A₂¹²) con color en el 6-ciclo:** consistente pero no quiral (R2226).
* **El modelo explícito del punto 2 del encargo** (MS exacto de nivel k, cargas enteras, 3 netas,
  prueba de acoplamientos a un lazo) **no existe en las construcciones conocidas de Z6-I**; no he
  hecho la prueba de acoplamientos porque no hay contenido ligero que probar (el coste del nivel 6 ya
  está en R2024/R2186).

## Siguiente paso

* **Lo más prometedor sigue siendo Z6-II con θ² quiral** (front-b-44): R2227 dice que es la única
  salida que conserva «familias = puntos fijos».
* **Si se quiere insistir en Z6-I:** buscar un elemento 6A que no sea de Weyl (permutación de
  componentes) con plano A₂ fijo, ν = 1, D₁ ∈ {6, 12} y una órbita de 6 A₂ ortogonales (SU(3)₆). Las
  candidatas obvias son N(A₂¹²) con giros de Weyl extra sobre la componente fija (deben dejar K fijo,
  así que no ayudan) o redes con componentes A₂ dentro de A₅ o E₆ permutadas.
* **Demostrar** la unicidad del neto por coset (R2223) y la regla D₂/3 de θ² en general.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (D_k y el orbifold asimétrico).
* P. Ginsparg, Phys. Lett. B 197 (1987) 139 (k_a g_a² = g²; el nivel de una carga).
* K. R. Dienes, A. E. Faraggi, J. March-Russell, Nucl. Phys. B 467 (1996) 44,
  arXiv:hep-th/9510223 (niveles altos y representaciones sin masa).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 10–11 (el código de
  Golay ternario y M12) y cap. 15 (formas de discriminante).
* Notas previas: front-a-27, front-b-35, front-b-36, front-b-29, front-b-22.

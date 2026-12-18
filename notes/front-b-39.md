# Frente B-39 · Color en una línea: el grupo gauge vive dentro de SU(3)³, y N(D₄⁶) da SU(3) × SU(3)

Registros R1980–R1987 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b39.py`](../src/strings4d/front_b39.py); pruebas:
[`tests/test_front_b39.py`](../tests/test_front_b39.py) (las rápidas, unos 3 min; la lenta,
`STRINGS4D_SLOW=1`, unos 10 min). Censo:
[`scripts/front_b39_colour_census.py`](../scripts/front_b39_colour_census.py) →
`tests/data/front_b39_colour_census.json`. Sin Lean. Continúa [front-b-37.md](front-b-37.md)
(R1840–R1845).

## La idea en cinco frases

1. **Regla de las líneas (R1980, demostrada).** Las 27 cargas de familia forman el patrón 3 × 3 × 3:
   q = u₁ + u₂ + u₃, con u_i uno de los tres pesos de la «línea» i. Una raíz gauge actúa sobre ellas
   por su reflexión de Weyl, que tiene que llevar las 27 cargas a sí mismas. Las simetrías del
   patrón son las del grafo de Hamming H(3, 3) (1296 = 6⁴ elementos) y **solo 9 son reflexiones:
   las que intercambian dos pesos de una misma línea**. Así que toda raíz gauge que actúa sobre
   las familias mueve exactamente una línea, tiene c² = ⅓, y **el grupo gauge visible está dentro
   de SU(3) × SU(3) × SU(3), con cada línea llevando nada, SU(2) o SU(3)**.
2. **Las raíces de c² = 1 nunca sobreviven (R1986, demostrado).** Para una órbita de ℓ raíces
   ortogonales entre sí, el SU(2) diagonal tiene su Cartan a lo largo de c y c² = 2/ℓ. La regla de las
   líneas exige c² = ⅓, o sea ℓ = 6: las órbitas de 1, 2 o 3 raíces ortogonales (c² = 2, 1, ⅔) mueren
   siempre. Es el «hecho observado» de front-b-37, ahora con demostración.
3. **Dónde puede vivir el color (R1981).** c² = ⅓ = 2/6 es «índice 6». Un SU(3) de índice 6 solo sale
   de tres sitios: un 6-ciclo de bloques A₂ (solo N(A₂¹²), sin D₁ = 3), un 3-ciclo de E₆ o A₅ con
   el giro de su diagrama (N(E₆⁴), N(A₅⁴D₄)), o **un 2-ciclo de bloques D₄ con trialidad**
   (N(D₄⁶)).
4. **Censo (R1982).** E₆⁴ y A₅⁴D₄ no tienen planos con D₁ = 3 y H1 (con el giro del diagrama en el
   3-ciclo, D₁ = 4 o 2). **N(D₄⁶) sí: el elemento ω · (2 3)(4 5) del grupo umbral 3.S₆** (multiplica
   el hexacódigo por ω, o sea trialidad en los seis D₄, e intercambia dos parejas de componentes)
   tiene 12 planos A₂(2) sin raíces con D₁ = 3, todos con H1.
5. **El modelo (R1983–R1985).** Z6-II, N = 1, sin taquiones, sin anomalías, grupo gauge
   **SU(3) × SU(3) × U(1)²**. Las familias de los puntos fijos son **(3, 3)**: con un SU(3) como color
   y SU(2) ⊂ el otro SU(3), cada familia es **(3, 2) + (3, 1)**, la forma de Q más un quark de tipo d.
   Hay una hipercarga única con Y(Q) = 1/6, cargas eléctricas en tercios y sin anomalías.

| Registro | Contenido | Confianza |
|---|---|---|
| R1980 | regla de las líneas: raíces que actúan = raíces de línea (c² = ⅓); grupo visible ⊂ SU(3)³ | papel + código |
| R1981 | fuentes de un SU(3) de índice 6: 6-ciclo de A₂, 3-ciclo de E₆/A₅ con giro, 2-ciclo de D₄ con trialidad | argumento (tabla de índices de Kac) |
| R1982 | censo de esas tres fuentes: solo N(D₄⁶) da D₁ = 3 con H1 | código (censo) |
| R1983 | modelo N(D₄⁶), ω · (2 3)(4 5): SU(3) × SU(3) × U(1)², N = 1, sin taquiones ni anomalías, en los 8 cosets | código (motor) |
| R1984 | espectro quiral neto: 9 × (3, 3) en los puntos fijos + estados del sector Z₂ en −3 × (pesos de línea) | código (motor) |
| R1985 | hipercarga: única, Y(Q) = 1/6, quark d de carga −⅓, un e^c, cuadruplete débil, 10̄ de color | código |
| R1986 | las órbitas de raíces ortogonales de longitud 1, 2, 3 nunca sobreviven (c² = 1 incluido) | papel + código |
| R1987 | síntesis: el color existe en la imagen «familias = puntos fijos»; lo que falta para el Modelo Estándar | argumento físico sobre piezas comprobadas |

## 1. Lo básico

El escenario es el de front-b-36/37. La cuerda heterótica tiene a la izquierda una red de Niemeier N
(par, autodual, dimensión 24) con un giro w de forma 6A (ciclos 1²2²3²6²; polinomio
característico Φ₁⁸Φ₂⁴Φ₃⁴Φ₆², con Φ₁ = x − 1, Φ₂ = x + 1, Φ₃ = x² + x + 1, Φ₆ = x² − x + 1). A la
derecha, el giro Z6-II de ángulos (⅙, ⅓, ½). El plano del espacio-tiempo K = A₂(2) está en el espacio
fijo de w y no contiene raíces; I = la parte fija perpendicular a K, de rango 6, da las cargas U(1)⁶.

* **Familias.** Sector ⅙: cargas q ∈ I* + h de norma ⅓, cada una con D₁ = 3 copias (los 3 puntos
  fijos). D₁² · det I = 1296 · 12 = 15552, así que D₁ = 3 ⇔ det I = 15552 / 9 = 1728 = 12³.
* **Bosones gauge.** Una raíz α ⊥ K da un bosón de carga c = media de su órbita bajo w. La órbita de
  longitud ℓ sobrevive a la proyección si y solo si ℓ · (h · c) es entero (h el desplazamiento; es
  la traza no torcida del motor, con signos de levantamiento triviales).
* **El patrón 3³ (R1422).** Las 27 cargas de familia son q = u₁ + u₂ + u₃: tres planos ortogonales
  («líneas»), y en cada uno tres pesos de norma 1/9 que suman cero (los pesos del triplete de SU(3),
  reescalados). Dos familias que difieren en d líneas tienen q · q′ = ⅓ − d/6.

## 2. R1980: la regla de las líneas

**Enunciado.** Sea un modelo Z6-II con D₁ = 3 en el que las cargas de norma ⅓ con quiralidad neta no
nula sean exactamente las 27 del patrón 3³ (cada una con neto 3). Sea c ≠ 0 la carga de un bosón gauge
cuyo SU(2) tiene el Cartan dentro de U(1)⁶. Entonces c = u_i^a − u_i^b para una línea i (c² = ⅓). En
consecuencia, la parte del grupo gauge con Cartan en U(1)⁶ es un subsistema de raíces de
A₂ + A₂ + A₂: en cada línea, nada, SU(2) o SU(3).

**Demostración.** (a) La quiralidad neta n(q) es un carácter virtual del grupo gauge, así que la
reflexión de Weyl s_c (que en las cargas de I actúa como la reflexión en c) la conserva. Como s_c es una
isometría, conserva el conjunto de cargas de norma ⅓ con n ≠ 0: las 27.
(b) Las 27 generan R⁶ y q · q′ = ⅓ − d(q, q′)/6, con d la distancia de Hamming en (Z/3)³. Una isometría
que conserva el conjunto es una permutación que conserva d, es decir, un automorfismo del grafo de
Hamming H(3, 3): el grupo S₃ ≀ S₃, de orden 6³ · 6 = 1296 (permutar las 3 líneas y, en cada línea,
los 3 valores). Y al revés: cada uno de esos automorfismos es una isometría.
(c) ¿Cuáles son reflexiones (un autovalor −1 y el resto +1)? Si el elemento permuta líneas, sobre dos
líneas intercambiadas actúa como (x₁, x₂) ↦ (A x₂, B x₁), cuyos autovalores van en parejas ±; sobre
un 3-ciclo de líneas, los autovalores son raíces cúbicas: nunca es una reflexión. Si no permuta
líneas, es (σ₁, σ₂, σ₃) con σ_i en el grupo de Weyl del triplete (S₃) de cada línea, y es reflexión solo
si una σ_i es una trasposición y las otras la identidad. Total: 3 líneas × 3 trasposiciones = **9
reflexiones**, cada una en la diferencia de dos pesos de una línea, de norma 1/9 + 1/9 + 1/9 = ⅓. ∎
*(Código: `s27_isometries` encuentra las 1296 isometrías y `s27_reflections` las 9, todas de una
línea y norma ⅓.)*

**Qué dice y qué no.** Las raíces que mueven 2 o 3 líneas (c² = ⅔ o 1, R1841) no pueden ser gauge.
No hay SU(4) ni nada mayor sobre una línea; el máximo concebible es SU(3)³ con familias en
(3, 3, 3). El enunciado necesita que el Cartan del SU(2) esté en U(1)⁶. Con «Cartan escondido»
(vectores neutros extra) puede fallar: N(D₄⁶) con el elemento de Weyl de R1803 tiene raíces de
c² = 4/3 que sobreviven junto a 16 vectores neutros. N(A₂¹²) (R1844) tiene 8 vectores neutros extra
y ninguna raíz cargada.

## 3. R1986: las raíces de c² = 1 nunca sobreviven

Sea una órbita de ℓ raíces α, wα, … ortogonales entre sí (es el caso de los ciclos de componentes de
front-b-37). La diferencia de dos raíces ortogonales tiene norma 4, no es raíz, así que
[Σ e^{w^j α}, Σ e^{−w^j α}] = Σ w^j α = ℓ c: **el Cartan del SU(2) diagonal está a lo largo de c**, la
hipótesis de R1980 se cumple sola. Como c² = 2/ℓ (R1840), la regla de las líneas da 2/ℓ = ⅓, o sea
ℓ = 6. **Las órbitas de 1, 2 o 3 raíces ortogonales (c² = 2, 1, ⅔) no sobreviven nunca.** ∎

Comprobado en los tres modelos con raíces de 2-ciclos: M24 (8), N(A₂¹²) (24) y N(D₄⁶) (24 raíces
de c² = 1, muertas en los 8 cosets). Un detalle de la cuenta: para c = (α + wα)/2 se tiene 2c ∈ I, y
la condición de supervivencia 2 h · c ∈ Z falla porque 2 h · c ≡ ±⅓ (mod 1) en todos los cosets
quirales.

## 4. R1981: de dónde puede salir un SU(3) de color

c² = ⅓ = 2/6 quiere decir que la raíz está «diluida» 6 veces respecto a una raíz de N (norma 2):
índice de inmersión 6. Si la raíz viene de un ℓ-ciclo de componentes iguales X con monodromía μ (el
producto de los automorfismos a lo largo del ciclo), el índice es ℓ · k′, donde k′ es el índice de la
subálgebra fija de un automorfismo de orden finito de X: 1 (automorfismo interno), 2 (raíces cortas
del giro del diagrama), 3 (trialidad de D₄), 4 (giro de A_{2n}) (Kac, cap. 8). Para 6 = ℓ · k′:
(ℓ, k′) = (6, 1), (3, 2) o (2, 3). Y el presupuesto 6A (Φ₆², Φ₃⁴, Φ₂⁴) deja:

* **(6, 1):** un 6-ciclo con monodromía trivial aporta (x⁶ − 1)^{rango X}, así que rango X ≤ 2 (Φ₆²):
  X = A₁ (solo SU(2), el modelo M24) o X = A₂ (SU(3)). Seis copias de A₂ solo hay en N(A₂¹²), y su
  6-ciclo es el 6A de M12, sin planos con D₁ = 3 (R1842). **Descartado.**
* **(3, 2):** un 3-ciclo con monodromía de orden 2 cuyos autovalores −1 sean como mucho 2 (cada uno da
  un Φ₆). Raíces cortas que formen un A₂ cerrado: E₆ (giro → F₄ ⊃ A₂ corto) y A₅ (giro → C₃ ⊃ A₂
  corto). D₄, D₆, A₄, A₆ no sirven (sus raíces cortas no forman A₂ o el giro tiene más de dos −1).
  Componentes que aparecen 3 veces o más: **N(E₆⁴) y N(A₅⁴D₄)**.
* **(2, 3):** un 2-ciclo de D₄ con monodromía de orden 3 (trialidad): la subálgebra fija contiene el
  su(3) de índice 3 (la inmersión por la adjunta, 8 de so(8)); en el 2-ciclo, índice 6. **N(D₄⁶).**

*(Argumento: usa la tabla de índices de Kac de memoria; la cuenta de normas para D₄ está en
`test_r1981_d4_triality_two_cycle_roots_have_norm_one_third`: con trialidad, 18 raíces dan norma ⅔ y
6 dan norma 2, las raíces cortas y largas de G₂; en el 2-ciclo, ⅓ y 1.)*

## 5. R1982: el censo de las tres fuentes

El código enumera los automorfismos de código (permutación de componentes por automorfismos del
diagrama que conservan el código de pegado), compone con todas las clases de Weyl de las monodromías
que dan la forma 6A, y en cada elemento busca los planos A₂(2) sin raíces, su det I y H1:

| red | automorfismos de código considerados | resultado |
|---|---|---|
| N(E₆⁴) | 16 con un 3-ciclo | con giro en el 3-ciclo: det I = 972 (D₁ = 4); sin giro: 432 (D₁ = 6). **Ningún D₁ = 3** |
| N(A₅⁴D₄) | 16 con un 3-ciclo | con giro en el 3-ciclo: det I = 3888 o 972 (D₁ = 2 o 4); sin giro hay D₁ = 3 pero **H1 falla siempre** |
| N(D₄⁶) | 180 de formas 1²2² y 1⁴2; los 90 con un 2-ciclo de trialidad son todos 1²2² (dos tipos, ω y ω̄) | **12 planos con D₁ = 3, los 12 con H1** |

El elemento de N(D₄⁶) es literalmente un elemento de orden 6 del **grupo umbral 3.S₆** de N(D₄⁶) (el
grupo de automorfismos del hexacódigo): el escalar ω de F₄ (trialidad en cada D₄) por una doble
trasposición de S₆. No hace falta ningún elemento de Weyl: w = ω · (2 3)(4 5).

## 6. R1983: el modelo N(D₄⁶)

Plano: u = −(suma de las raíces simples del D₄ n.º 0) + (la del n.º 1), v = −α₁(n.º 0) + α₁(n.º 1)
(u² = v² = 4, u · v = −2). det N^w = 1296 (D_L = 1), det I = 1728 (D₁ = 3), H1. **I = A₂(2)³: las
tres líneas son, literalmente, los tres factores A₂(2) de I.** Dos líneas vienen de los dos 2-ciclos y
la tercera de los dos D₄ fijos.

Motor exacto, en los 8 cosets quirales (la prueba lenta los recorre todos; la rápida, uno):

* **N = 1**, **sin taquiones**, **sin anomalías** U(1)⁶. Las anomalías no abelianas también se
  cancelan: el polinomio de anomalías es invariante gauge y queda fijado por su restricción al Cartan,
  que es U(1)⁶.
* 18 vectores = 6 Cartan + 12 raíces de norma ⅓: **SU(3) × SU(3) × U(1)²**. Cada SU(3) es el su(3)
  de índice 6 de un 2-ciclo de D₄ (las 36 raíces cortas de G₂ de cada 2-ciclo, en 6 órbitas de 6);
  las 24 raíces largas (c² = 1) mueren, como exige R1986.
* Familias: neto 3 por carga, todo en los puntos fijos (perfil (0, 3, 0, 0, 3) en las 27 cargas). Las
  raíces de cada SU(3) son las diferencias de los tres pesos de su línea: **las 27 cargas son
  Σ_b (3, 3)_b**, un (3, 3) por cada valor b de la línea abeliana. 108 parejas (familia, raíz) llevan
  una familia a otra.

## 7. R1984: el espectro quiral neto completo

En el primer coset quiral (la prueba rápida), además de las familias, el sector Z₂ (el torcido por θ³) tiene quiralidad neta: 9 cargas de norma 1,
neto 1 cada una, **cada una en una sola línea y igual a −3 veces un peso de esa línea**. En
representaciones:

* sector ⅙ (los 3 puntos fijos): 3 × Σ_b (3, 3)_b = 9 × (3, 3);
* sector Z₂: (10̄ − 8 + 1, 1) + (1, 10̄ − 8 + 1) + 3 singletes con cargas −3u_b de la línea abeliana.

(Un carácter virtual: los pesos −3u_a son las tres esquinas del 10̄ de SU(3), y 10̄ − 8 + 1 tiene
multiplicidad 1 exactamente en ellas. La cuenta de anomalías cúbicas cuadra: 9 × (3, 3) son 27
tripletes de cada SU(3), con anomalía 27, y el 10̄ tiene anomalía −27.)

## 8. R1985: ¿hay hipercarga del Modelo Estándar?

Tomamos SU(3)_c = un SU(3), SU(2)_L ⊂ el otro (dos de sus tres pesos forman el doblete). Las 9 copias
de (3, 2) son Q, con Y = 1/6. Como los tres valores b de la línea abeliana suman cero, Y no puede tener
componente en esa línea, y la hipercarga queda **única**: Y = 1/6, 1/6, −1/3 en los tres pesos de la
línea débil. El espectro neto, en lenguaje del Modelo Estándar:

| campo (levógiro) | número | comentario |
|---|---|---|
| (3, 2)_{1/6} | 9 | **Q**, los dobletes de quarks |
| (3, 1)_{−1/3} | 9 | quark de tipo d con carga −⅓, pero levógiro (el espejo de d_R) |
| (1, 1)_{+1} | 1 | **e^c** (positrón levógiro) |
| (1, 4)_{−1/2} − (1, 2)_{−1/2} | 1 | cuadruplete débil (cargas +1, 0, −1, −2) y un doblete de quiralidad opuesta |
| (10̄ − 8 + 1, 1)_0 | 1 | decuplete de color neutro |
| (1, 1)_0 | 3 | singletes neutros |

*(Código: Y anula las anomalías Y y Y³ del espectro neto, todas las cargas eléctricas están en Z/3 y
las neutras de color son enteras.)* Las anomalías SU(3)²Y y SU(2)²Y también se anulan (9 · ½ · ⅙ · 2
= 9 · ½ · ⅓ para el color; para SU(2): 9 · 3 · ½ · ⅙ = 5 · ½ − ½ · ½).

**Lectura.** Es la estructura de un modelo «3-3-1» (SU(3)_c × SU(3)_L × U(1)): el (3, 3) se parte en
el doblete Q y un quark singlete J (aquí de carga −⅓). Lo que falta para el Modelo Estándar: los
antiquarks u^c, d^c (3̄, 1) y los dobletes leptónicos L no aparecen como estados quirales netos, y
sobran el quark J levógiro y las piezas exóticas del sector Z₂ (10̄ de color, cuadruplete). Siguiendo
la directriz de mente abierta: son preguntas abiertas, no defectos. El dato duro es que **el color
SU(3) actúa sobre las familias de los puntos fijos y los quarks salen como (3, 2)_{1/6}**.

## 9. R1987: qué significa

* **El color existe en la imagen «familias = puntos fijos».** Front-b-37 encontró SU(2) en dos líneas
  (M24). Aquí, el grupo umbral 3.S₆ de N(D₄⁶) da SU(3) entero en dos líneas.
* **El límite general es SU(3)³** (R1980): el grupo visible actúa sobre las 27 cargas como un
  subgrupo de SU(3) × SU(3) × SU(3), con las familias en (3, 3, 3). Es la versión «trifundamental»,
  no el 27 de E₆ de la trinificación ((3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3)).
* **El papel del 2 y del 3.** El color sale de la trialidad (orden 3) en un 2-ciclo (orden 2):
  2 × 3 = 6, el índice ⅓ = 2/6. Es la misma aritmética que la escalera de normas 2, 1, ⅔, ⅓.
* **La tercera línea.** En este modelo es abeliana (los D₄ fijos con trialidad dan G₂, cuyas raíces
  no son perpendiculares al plano del espacio-tiempo). Un SU(2) en la tercera línea (para
  SU(3) × SU(2) más un SU(3) de «sabor», o para tres SU(3)) necesitaría otra fuente de índice 6 en el
  mismo elemento; el presupuesto Φ₆² ya está gastado en los dos 2-ciclos.

## Callejones sin salida (aviso temprano)

* **N(E₆⁴) y N(A₅⁴D₄) con 3-ciclos:** el giro del diagrama en el 3-ciclo da D₁ = 4 o 2, nunca 3; sin
  giro, A₅⁴D₄ tiene D₁ = 3 pero H1 falla siempre. Las dos fuentes (3, 2) de color están muertas.
* **6-ciclo de A₂ (N(A₂¹²)):** muerto desde front-b-37.
* **SU(n) con n ≥ 4 sobre una línea, o raíces que muevan 2 o 3 líneas:** imposibles (R1980).
* **N(D₄⁶) con otras monodromías del mismo automorfismo de código:** el censo solo encuentra la
  combinación pura (sin factores de Weyl, o conjugada a ella).

## Qué queda abierto

* El sector Z₂ y su 10̄: ¿hay una variante (otro coset, otro plano, otra red) en la que la quiralidad
  neta del sector Z₂ desaparezca o se convierta en antiquarks u^c, d^c?
* La hipótesis de R1980 (Cartan en U(1)⁶) frente a los modelos con vectores neutros extra (N(A₂¹²)
  tiene 8): ¿actúa ese álgebra escondida sobre los 3 puntos fijos? Sería un SU(3) de sabor que
  convertiría la multiplicidad D₁ = 3 en un triplete gauge (el puente con Front A).
* El resto de las redes de Niemeier con raíces: según R1981 no pueden dar un SU(3) de índice 6
  dentro de un ciclo de componentes, pero un SU(2) en la tercera línea sí (raíces cortas de B₃ en un
  3-ciclo de D₄, por ejemplo).

## Siguiente paso más prometedor

**Romper SU(3)_L → SU(2) × U(1) con un desplazamiento en la línea débil**, o buscar en N(D₄⁶) los
elementos de 3.S₆ que combinen un 2-ciclo de trialidad (color) con una fuente de SU(2) (un 3-ciclo
con giro de dos patas, raíces cortas de B₃) dentro del presupuesto 6A. Así las familias serían
directamente 3 × [(3, 2) + (3, 1)]. Y entender el sector Z₂: si su 10̄ puede convertirse en los
antiquarks que faltan.

## Referencias

* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (redes de Niemeier,
  Tabla 16.1; el hexacódigo y N(D₄⁶)) y cap. 3 (hexacódigo).
* M. C. N. Cheng, J. F. R. Duncan, J. A. Harvey, *Umbral moonshine and the Niemeier lattices*,
  arXiv:1307.5793 (los grupos umbrales, entre ellos 3.S₆ para D₄⁶).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (automorfismos de orden finito;
  subálgebras fijas e índices; citado de memoria).
* A. E. Brouwer, A. M. Cohen, A. Neumaier, *Distance-Regular Graphs*, Springer 1989, §9.2 (el grupo
  de automorfismos del grafo de Hamming H(d, q) es S_q ≀ S_d).
* F. Pisano, V. Pleitez, *SU(3) ⊗ U(1) model of electroweak interactions*, Phys. Rev. D 46 (1992)
  410, doi:10.1103/PhysRevD.46.410; P. H. Frampton, *Chiral dilepton model and the flavor question*,
  Phys. Rev. Lett. 69 (1992) 2889, doi:10.1103/PhysRevLett.69.2889 (modelos 3-3-1; citados de memoria).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* Notas previas: front-b-37 (R1840–R1845), front-b-36 (R1800–R1804), front-b-22 (R1422: el patrón 3³).

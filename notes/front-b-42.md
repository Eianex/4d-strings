# Frente B-42 · Color y una segunda línea no abeliana en N(D₄⁶): el candado de la trialidad

Registros R2040–R2045 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b42.py`](../src/strings4d/front_b42.py); pruebas:
[`tests/test_front_b42.py`](../tests/test_front_b42.py) (las rápidas, unos 2 min; las lentas,
`STRINGS4D_SLOW=1`, unos 15 min). Censo:
[`scripts/front_b42_census.py`](../scripts/front_b42_census.py) →
`tests/data/front_b42_census.json` (unos 6 min). Sin Lean. Continúa
[front-b-39.md](front-b-39.md) (R1980–R1987).

## La pregunta

Front-b-39 encontró en N(D₄⁶) el modelo Z6-II con D₁ = 3 y grupo SU(3) × SU(3) × U(1)², familias
(3, 3) en los puntos fijos. Para el Modelo Estándar (o la trinificación) faltaban dos cosas: una
tercera línea no abeliana (un SU(2) o un SU(3) más) y los antiquarks u^c, d^c. La pregunta de esta
sesión: ¿hay en el grupo umbral 3.S₆ de N(D₄⁶) un elemento de forma 6A que junte el color (un 2-ciclo
de D₄ con trialidad) con otra fuente de raíces de índice 6 (por ejemplo las raíces cortas de B₃ en
un 3-ciclo de D₄ con el giro de dos patas), con D₁ = 3, H1 y plano A₂(2) sin raíces?

## La respuesta en cinco frases

1. **El elemento existe y es único en su clase (R2040).** El grupo de código de N(D₄⁶) tiene
   2160 = |3.S₆| elementos. Los que tienen un 2-ciclo de trialidad son de tres formas: 1²2² (el
   modelo de front-b-39), 2·4 (nunca 6A) y **1·2·3** (360 elementos): trialidad en el 2-ciclo y el
   giro de orden 2 (fija so(7) = B₃) en el 3-ciclo y en el D₄ fijo. Su polinomio característico es
   exactamente el de 6A sin ningún factor de Weyl.
2. **Pero no tiene D₁ = 3 (R2040).** Los 360 elementos tienen 10 planos A₂(2) sin raíces, todos con
   H1: 9 con det I = 432 (D₁ = 6) y 1 con det I = 108 (D₁ = 12). **Ninguno con D₁ = 3.**
3. **Por qué no hay más opciones (R2041).** Cada fuente de raíces de índice 6 gasta al menos un
   factor Φ₆ del presupuesto 6A, que tiene dos. Con color, la única segunda fuente posible en
   cualquier red de Niemeier es la de 1·2·3. Con D₁ = 3 la tercera línea es siempre abeliana; y en
   N(D₄⁶) ningún elemento, de ninguna forma, tiene tres 2-ciclos con trialidad.
4. **El modelo con D₁ = 6 (R2042).** Con un plano de det I = 432: Z6-II, N = 1, sin taquiones,
   **SU(3) × SU(2) × SU(2) × U(1)²**, un U(1) anómalo de forma Green–Schwarz universal, y familias
   **6 × [(3, 2, 1) + (3, 1, 2)]**: el contenido de quarks de un modelo izquierda-derecha, pero los dos
   dobletes son tripletes de color con la misma quiralidad, así que el segundo no es Q^c.
5. **El candado de la trialidad (R2043).** En los dos modelos con color, cada estado del sector k
   tiene trialidad de color −k (mód 3), en las dos helicidades. El sector θ (familias de los puntos
   fijos) tiene una sola helicidad, así que **las familias son siempre tripletes y los antiquarks
   u^c, d^c solo pueden venir de los sectores θ² y θ⁴**. En el modelo D₁ = 3 esos sectores están
   vacíos; en el D₁ = 6 solo llevan esquinas de sextete. Por eso ningún modelo con color en una línea
   visto hasta ahora tiene la quiralidad del Modelo Estándar.

| Registro | Contenido | Confianza |
|---|---|---|
| R2040 | censo: 1·2·3 es el único elemento 6A de N(D₄⁶) con color y una segunda fuente; D₁ = 6 o 12, nunca 3 | código (censo) |
| R2041 | presupuesto Φ₆: con D₁ = 3 y 6A, a lo sumo dos líneas no abelianas; SU(3)³ imposible en N(D₄⁶) | argumento + censo |
| R2042 | modelo D₁ = 6: SU(3) × SU(2)² × U(1)², N = 1, sin taquiones, U(1) anómalo GS, 6 × [(3,2,1) + (3,1,2)] | código (motor) |
| R2043 | candado: trialidad de color = −k en el sector k; antiquarks solo de θ²/θ⁴ | código (motor, dos modelos) + argumento |
| R2044 | trinificación en los puntos fijos imposible: las familias son (3, 3, 3), nunca el 27 de E₆ | argumento sobre piezas comprobadas |
| R2045 | síntesis y siguiente paso: buscar modelos con quiralidad neta de antitripletes en θ² | idea por comprobar |

## 1. Lo básico (recordatorio)

N(D₄⁶) es la red de Niemeier hecha con seis copias de D₄ (la red de raíces de so(8)) pegadas por el
hexacódigo, un código de longitud 6 sobre el cuerpo de 4 elementos F₄ = {0, 1, ω, ω̄}. Cada D₄ tiene
tres «patas» intercambiables (la trialidad, de orden 3) y, entre ellas, giros de orden 2 que cambian
dos patas. Un automorfismo de código permuta los seis D₄ y aplica en cada uno uno de esos giros, de
forma que el hexacódigo vaya a sí mismo. El grupo de todos ellos es el grupo umbral 3.S₆ (orden
3 · 720 = 2160).

Para el orbifold Z6-II el giro w de la izquierda tiene que tener la forma 6A: polinomio
característico Φ₁⁸Φ₂⁴Φ₃⁴Φ₆², con Φ₁ = x − 1, Φ₂ = x + 1, Φ₃ = x² + x + 1, Φ₆ = x² − x + 1 (los
factores cuyas raíces son las raíces sextas de la unidad de orden 1, 2, 3 y 6). El número de
familias por carga es D₁, con D₁² · det I = 15552 = 1296 · 12, así que D₁ = 3 ⇔ det I = 1728.

**Línea, índice 6 (front-b-39).** Las 27 cargas de familia son q = u₁ + u₂ + u₃, una por cada elección
de un peso u_i (de tres) en cada una de tres «líneas». Las raíces gauge que actúan sobre las familias
mueven una sola línea y tienen c² = ⅓ = 2/6: «índice 6». Un ciclo de ℓ componentes con monodromía de
índice k′ da índice ℓ · k′, y 6 = 2 · 3 (2-ciclo con trialidad) = 3 · 2 (3-ciclo con un giro de
orden 2) = 6 · 1 (6-ciclo).

## 2. R2040: el censo

El script recorre los 2160 automorfismos de código y anota la forma de la permutación y el orden de
la monodromía de cada ciclo (el producto de los giros a lo largo del ciclo). Los que tienen un 2-ciclo
con monodromía de orden 3 (trialidad, la fuente del color):

| forma | elementos | ¿6A? | planos sin raíces (det I: número) | D₁ = 3 con H1 |
|---|---|---|---|---|
| 1²2² | 90 | sí | 1728: 12, 108: 2 | 12 por elemento (front-b-39) |
| 2·4 | 180 | **nunca** (el 4-ciclo de trialidad da Φ₁₂) | — | — |
| **1·2·3** | **360** | **sí, sin factor de Weyl** | **432: 9, 108: 1** | **0** |

El elemento 1·2·3 canónico: el D₄ n.º 0 fijo con un giro de dos patas, los D₄ 1 ↔ 2 con trialidad
como monodromía, y el 3-ciclo 3 → 4 → 5 → 3 con monodromía de orden 2. Su polinomio característico:

* 3-ciclo con giro (autovalores 1, 1, 1, −1 en R⁴): (x³ − 1)³(x³ + 1) = Φ₁³Φ₃³ · Φ₂Φ₆;
* 2-ciclo con trialidad (autovalores 1, 1, ω, ω̄): (x² − 1)²(x⁴ + x² + 1) = Φ₁²Φ₂² · Φ₃Φ₆;
* D₄ fijo con giro: Φ₁³Φ₂.

Total Φ₁⁸Φ₂⁴Φ₃⁴Φ₆²: exactamente 6A. Es justo el elemento que pedía la pregunta (color del 2-ciclo,
SU(2) de las raíces cortas de B₃ del 3-ciclo). Pero sus planos dan det I = 432 = 1728/4 o 108 =
1728/16: **D₁ = 6 o 12**. Una forma de verlo: det K · det I = det N^w · j², con j el índice de K ⊕ I
dentro de la red fija N^w; aquí det K = 12, det N^w = 1296, y D₁ = 3 exige j = 4, mientras que estos
planos solo tienen j = 2 o 1. *(Código: `test_r2040_*`; los 360 elementos dan la misma tabla.)*

## 3. R2041: el presupuesto Φ₆

**Enunciado.** En un modelo Z6-II de forma 6A, cada fuente de raíces de índice 6 gasta factores Φ₆:

| fuente | qué da | Φ₆ |
|---|---|---|
| 2-ciclo de D₄ con trialidad | SU(3) en una línea (color) | 1 |
| 3-ciclo de D_n con giro de dos patas | raíces cortas de B_{n−1}: SU(2) ortogonales | 1 |
| 3-ciclo de E₆ o A₅ con giro | raíces cortas de F₄ o C₃ | 2 |
| 6-ciclo de A₁ / de A₂ | SU(2) / SU(3) | 1 / 2 |

y 6A tiene solo Φ₆². **Con color**, la segunda fuente tiene que costar un solo Φ₆ y estar en la
misma red que un par de D₄: el único caso es un 3-ciclo de D₄ con giro, o sea el elemento 1·2·3
(N(A₅⁴D₄) solo tiene un D₄). El otro uso del presupuesto, dos 2-ciclos de trialidad, es el modelo
SU(3) × SU(3) de front-b-39, cuya tercera línea (los D₄ fijos) solo da raíces de índice 3 (c² = ⅔),
que nunca sobreviven. Con las fuentes de 2 Φ₆ (A₂ en 6-ciclo, E₆ o A₅ en 3-ciclo) no queda presupuesto,
y los censos de front-b-37/39 ya mostraron que no tienen D₁ = 3 con H1.

**Consecuencia.** Con D₁ = 3 y 6A, **a lo sumo dos líneas son no abelianas** (SU(3) × SU(3) en
N(D₄⁶), SU(2) × SU(2) en N(A₁²⁴)). Además, en N(D₄⁶) **ningún elemento de 3.S₆ tiene tres 2-ciclos
con trialidad** (los de forma 2³ tienen monodromía trivial), así que SU(3)³ por trialidad es
imposible en esa red con cualquier forma. *(Confianza: argumento con la tabla de índices de Kac de
front-b-39, más el censo; el recuento de Φ₆ de cada fuente está en `test_r2041_index_six_budget`.)*

## 4. R2042: el modelo con D₁ = 6

Aunque no tenga D₁ = 3, el elemento 1·2·3 da un modelo consistente, y la directriz del propietario es
no rechazar resultados por ideas previas («deberían ser 3 familias»). Con el primer plano de
det I = 432 (pasa H1) y el primero de sus 24 cosets quirales (la prueba lenta recorre los 24; en
16 de ellos el grupo es exactamente el de abajo, en los otros 8 sobreviven además 6 raíces, 2 de
c² = 2 y 4 de c² = ⅔, 22 vectores y 15 cargas de familia; en los 24: N = 1, sin taquiones, neto 6
por carga en θ, anomalías de forma Green–Schwarz con el mismo 1/12; los 9 planos de det I = 432 dan
la misma tabla de raíces):

* **N = 1**, **sin taquiones**.
* 16 vectores = 6 de Cartan + 10 raíces de c² = ⅓: **SU(3) × SU(2) × SU(2) × U(1)²**. El SU(3) es el
  del 2-ciclo de trialidad; los dos SU(2) son raíces cortas de B₃ del 3-ciclo. Los tres tienen nivel
  2/c² = 6.
* **Anomalías:** un U(1) anómalo, con forma **Green–Schwarz universal**: Σ n q_i q_j q_k =
  (1/12)(L_i G_jk + L_j G_ik + L_k G_ij), con L_i = Σ n q_i. Es la anomalía que la cuerda cancela con
  el campo B (la que aparece en casi todos los orbifolds heteróticos); las anomalías no abelianas se
  anulan.
* **Espectro quiral neto** (90 estados):

| origen | estados | en SU(3) × SU(2) × SU(2) |
|---|---|---|
| sector θ (6 puntos fijos) | 12 cargas × 6 | **6 × [(3, 2, 1) + (3, 1, 2)]** |
| sector θ² | 3 cargas × 3 | 3 × (6̄ − 3): esquinas −2u de un sextete de color |
| sector θ³ | 4 cargas × 2 | esquinas de cuadrupletes de los SU(2) (−3 × un peso de doblete) |
| sector sin torcer | 1 carga × 1 | un singlete (norma 2) |

La anomalía cúbica del color cuadra: 24 tripletes (+24) contra 3 × (6̄ − 3) (3 × (−7 − 1) = −24).

**Lectura.** (3, 2, 1) + (3, 1, 2) es la forma de Q_L y Q_R de un modelo izquierda-derecha
SU(3) × SU(2)_L × SU(2)_R. Pero en el Modelo Estándar, en una misma helicidad, Q es un triplete y
Q^c = (u^c, d^c) un antitriplete; aquí los dos son tripletes. Con cualquier hipercarga, el segundo
doblete da quarks «espejo» (levógiros de carga +⅔ y −⅓ en el 3), no u^c, d^c. **La quiralidad del
Modelo Estándar falla**, igual que en el modelo D₁ = 3 (R1985). Las 6 copias por carga (en vez de 3)
quedan como pregunta abierta, no como defecto.

## 5. R2043: el candado de la trialidad

**Qué es la trialidad.** Cada representación de SU(3) tiene una «trialidad» t ∈ {0, 1, 2}: el número
de cajas de su diagrama de Young módulo 3. El triplete 3 tiene t = 1, el antitriplete 3̄ t = 2, el
octete y los singletes t = 0. Un quark Q es un 3; los antiquarks u^c, d^c son 3̄. En términos de
pesos: con etiquetas de Dynkin (l₁, l₂), t = l₁ + 2 l₂ (mód 3).

**Lo comprobado.** En el motor exacto, para los dos modelos con color (D₁ = 3 de front-b-39 y D₁ = 6
de arriba), todos los fermiones del sector k tienen la misma trialidad, igual a k veces la del sector
1 (mód 3), en las dos helicidades:

| sector k | 0 | 1 (θ) | 2 (θ²) | 3 (θ³) | 4 (θ⁴) | 5 (θ⁵) |
|---|---|---|---|---|---|---|
| trialidad | 0 | t₁ | 2t₁ | 0 | t₁ | 2t₁ |
| helicidades | ambas | solo una | ambas | ambas | ambas | solo la otra |

**Por qué (argumento).** Las cargas del sector k están en I* + k·h (h el desplazamiento); el color vive
en una línea y la clase de I* + k h en esa línea es k veces la de h. Es la «trialidad diagonal» que
front-b-40 vio en M24 (R2003).

**Consecuencia.** El sector θ solo tiene una helicidad (son los multipletes quirales de los puntos
fijos), con trialidad t₁: **las familias de los puntos fijos son siempre tripletes**, nunca
antitripletes. En la misma helicidad, trialidad 2t₁ solo aparece en θ² (y en θ⁵, que solo tiene la
helicidad opuesta). Así que **u^c y d^c solo pueden venir del sector θ² (o su conjugado θ⁴)**, y θ³ y el
sector sin torcer solo dan color de trialidad 0 (singletes, octetes, el 10̄ de front-b-39).

* Modelo D₁ = 3 (front-b-39): **θ² y θ⁴ no tienen ningún estado sin masa**. Imposible tener u^c,
  d^c; la anomalía de color de los 27 tripletes la cancela el 10̄ (trialidad 0) de θ³.
* Modelo D₁ = 6: θ² tiene quiralidad neta, pero en las esquinas −2u (sextetes), no en −u (antitripletes).

*(En el modelo D₁ = 6 el candado está comprobado en los 16 cosets con SU(3) × SU(2)²; en el D₁ = 3,
en el primer coset.)*

## 6. R2044: la trinificación en los puntos fijos es imposible

La familia de la trinificación es el 27 de E₆ = (3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3): cada línea
lleva tripletes y antitripletes y singletes. Las familias de los puntos fijos son el patrón 3³:
q = u₁ + u₂ + u₃ es un triplete en cada línea a la vez, o sea la representación (3, 3, 3) de
SU(3)³ (R1980), y por el candado todas tienen la misma trialidad en la línea de color. **Aunque las
tres líneas fueran no abelianas, las familias serían (3, 3, 3), nunca el 27 de E₆.** Tres líneas no
abelianas no arreglarían la quiralidad: el problema no es el tamaño del grupo sino de qué sector vienen
los antiquarks.

## 7. R2045: qué significa y siguiente paso

* El objeto umbral funciona como se esperaba: el grupo 3.S₆ contiene exactamente un tipo de elemento
  6A que junta color (trialidad, el 3) con un SU(2) (el giro de dos patas, el 2), y da
  SU(3) × SU(2) × SU(2) con quarks izquierda-derecha. Pero lo hace con 6 copias por carga, no 3, y
  con la quiralidad equivocada en Q^c.
* El límite es estructural: **en los modelos «familias = puntos fijos», la quiralidad del Modelo
  Estándar exige antitripletes de color netos en el sector θ²**. Ningún modelo con color estudiado
  los tiene.
* **Siguiente paso más prometedor:** cambiar la pregunta de «qué grupo actúa en las líneas» a
  «cuándo tiene el sector θ² (los toros fijos de θ², D₂ en la notación de Z6-II) quiralidad neta en
  las cargas −u de la línea de color». Es un cálculo pequeño de redes: las cargas de norma ⅓ de
  I* + 2h en el motor, por coset y por plano, para los 12 planos de front-b-39 y los 10 de 1·2·3.
  Si hay un coset con antitripletes netos en θ², ese es el candidato a u^c, d^c.

## Callejones sin salida (aviso temprano)

* **1·2·3 en N(D₄⁶) con D₁ = 3:** imposible (los 360 elementos, los 10 planos de cada uno).
* **Tres líneas no abelianas con D₁ = 3 en 6A:** imposible en cualquier red de Niemeier (R2041).
* **SU(3)³ por trialidad en N(D₄⁶):** imposible con cualquier forma (no hay tres 2-ciclos de trialidad).
* **Trinificación en los puntos fijos:** imposible por el patrón 3³ (R2044).
* **u^c, d^c en el modelo D₁ = 3 de front-b-39:** imposible, θ² y θ⁴ vacíos (R2043).

## Referencias

* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (N(D₄⁶) y el
  hexacódigo) y cap. 3.
* M. C. N. Cheng, J. F. R. Duncan, J. A. Harvey, *Umbral moonshine and the Niemeier lattices*,
  arXiv:1307.5793 (el grupo umbral 3.S₆ de D₄⁶).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (índices de subálgebras fijas;
  citado de memoria).
* M. Dine, N. Seiberg, E. Witten, *Fayet-Iliopoulos terms in string theory*, Nucl. Phys. B 289 (1987)
  589, doi:10.1016/0550-3213(87)90395-6 (el U(1) anómalo y su cancelación de Green–Schwarz).
* J. C. Pati, A. Salam, Phys. Rev. D 10 (1974) 275, doi:10.1103/PhysRevD.10.275; R. N. Mohapatra,
  J. C. Pati, Phys. Rev. D 11 (1975) 2558, doi:10.1103/PhysRevD.11.2558 (modelos izquierda-derecha;
  citados de memoria).
* Notas previas: front-b-39 (R1980–R1987), front-b-40 (R2000–R2008), front-b-37 (R1840–R1845).

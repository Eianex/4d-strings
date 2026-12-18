# Frente B-37 · Las familias de los puntos fijos sí sienten un grupo no abeliano: M24 y las representaciones minúsculas

Registros R1840–R1845 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b37.py`](../src/strings4d/front_b37.py); pruebas:
[`tests/test_front_b37.py`](../tests/test_front_b37.py) (las rápidas, unos 3 min; las lentas,
`STRINGS4D_SLOW=1`, unos 8 min). Censo: [`scripts/front_b37_umbral_census.py`](../scripts/front_b37_umbral_census.py)
→ `tests/data/front_b37_umbral_census.json`. Sin Lean. Continúa [front-b-36.md](front-b-36.md)
(R1800–R1804).

## La idea en cinco frases

1. **La cota que buscaba es falsa (callejón sin salida, aviso temprano).** No es verdad que toda raíz
   que sobrevive tenga c² ≥ 4/3 cuando el plano no tiene raíces. Contraejemplo: la red de Niemeier
   N(A₁²⁴) con el elemento 6A del grupo de Mathieu M24, cuyos ciclos **1²2²3²6² son literalmente la
   forma 6A**. Con un plano A₂(2) sin raíces, D₁ = 3 y Z6-II, el grupo gauge es SU(2) × SU(2) × U(1)⁴
   y **las familias de los puntos fijos son dobletes de SU(2)**. *(Código, motor exacto, 8 de 8
   desplazamientos quirales.)*
2. **La escalera de las órbitas (R1840).** Una órbita de ℓ raíces ortogonales tiene carga U(1)⁶ de
   norma c² = 2/ℓ: 2, 1, ⅔, ⅓ para ℓ = 1, 2, 3, 6. Son los mismos números que la escalera de normas
   de los sectores torcidos (R1801). Su combinación invariante es el SU(2) (o SU(n)) diagonal de ℓ
   copias: nivel ℓ. *(Papel + código.)*
3. **Lema minúsculo (R1841).** En un coset quiral, cada familia tiene peso −1, 0 o +1 bajo cualquier
   raíz gauge. Es decir, **las familias de los puntos fijos solo pueden estar en representaciones
   minúsculas**: fundamentales de SU(n), nunca adjuntas ni tensores simétricos. Justo el tipo de
   representación que usan los quarks y leptones (3, 3̄, 2, 1). *(Papel.)*
4. **Clasificación en las dos redes «umbrales» (R1842).** En N(A₁²⁴) solo hay dos tipos de giro con
   forma 6A (6A de M24, y 3A de M24 con signos); solo el primero tiene planos con D₁ = 3 y H1. En
   N(A₂¹²) solo el tipo 1⁴2⁴ los tiene, y sus raíces cortas no sobreviven: grupo abeliano.
   *(Código, censo completo.)*
5. **Qué significa (R1845).** «Familias = puntos fijos» y «grupo gauge no abeliano sobre las familias»
   son compatibles. El grupo actúa sobre las 27 cargas 3 × 3 × 3 (tres «líneas» con tres valores cada
   una) como subgrupos de un SU(3) por línea. En el modelo M24 sale SU(2) × SU(2) sobre dos líneas:
   3 × [(2, 2) + (2, 1) + (1, 2) + (1, 1)], el patrón izquierda-derecha. Falta un SU(3) entero en una
   línea para tener color.

| Registro | Contenido | Confianza |
|---|---|---|
| R1840 | escalera de las órbitas: c² = 2/ℓ = 2, 1, ⅔, ⅓, como la escalera de normas | papel + código |
| R1841 | lema minúsculo: pesos de familia en {−1, 0, 1}; con el patrón 3³, las raíces que actúan tienen c² = ⅓, ⅔, 1 y mueven 1, 2 o 3 líneas | papel + código |
| R1842 | clasificación de giros 6A con plano A₂(2), D₁ = 3 y H1 en N(A₁²⁴) y N(A₂¹²) | código (censo) |
| R1843 | modelo M24: SU(2)² × U(1)⁴ de nivel 6, N = 1, sin taquiones, sin anomalías U(1), familias 3 × (2 + 1) ⊗ (2 + 1) | código (motor) |
| R1844 | modelo N(A₂¹²) 1⁴2⁴ (D_L = 1 y 3): las raíces de c² = 1 no sobreviven; 14 vectores neutros, familias singletes | código (motor, lento) |
| R1845 | síntesis: la cota de 4/3 no es un no-go; las familias son minúsculas; lo que falta para el color | argumento físico sobre piezas comprobadas |

## 1. Lo básico

El escenario es el de front-b-36. La cuerda heterótica tiene a la izquierda una red par autodual N de
dimensión 24 con un giro w de forma 6A (ciclos 1²2²3²6²: el polinomio característico es
Φ₁⁸Φ₂⁴Φ₃⁴Φ₆², donde Φ₁ = x − 1, Φ₂ = x + 1, Φ₃ = x² + x + 1, Φ₆ = x² − x + 1). A la derecha, el giro
Z6-II de ángulos (⅙, ⅓, ½). El plano del espacio-tiempo F está dentro del espacio fijo de w;
K = N ∩ F es A₂(2) (sin vectores de norma 2) y la parte fija perpendicular I da las cargas U(1)⁶.

* **Familias.** En el sector ⅙, cargas q ∈ I* + h de norma q² = ⅓, cada una con D₁ = 3 copias (los
  3 puntos fijos). D₁² · det I = 1296 · 12, así que D₁ = 3 ⇔ det I = 1728.
* **Bosones gauge.** Una raíz α de N perpendicular a F (α² = 2) da, si su órbita sobrevive a la
  proyección, un bosón de carga c = proyección de α sobre el espacio fijo, es decir, la media de la
  órbita: c = (1/6) Σ_j w^j α.
* **La cota de front-b-36 (R1803).** El bosón lleva la familia q a q + c. Para que q + c sea otra
  familia hace falta (q + c)² = ⅓, o sea q · c = −c²/2; Cauchy–Schwarz da c² ≤ 4/3, con igualdad
  imposible en un coset quiral. En N(D₄⁶) todas las raíces tenían c² = 4/3 y las familias eran
  singletes. La pregunta de este frente: ¿es siempre así?

## 2. R1840: la escalera de las órbitas

Si la órbita de α tiene longitud ℓ y sus ℓ raíces son ortogonales entre sí, la media es

  c = (1/ℓ)(α + wα + … + w^{ℓ−1}α),  c² = (1/ℓ²) · ℓ · 2 = **2/ℓ**.

Para ℓ = 1, 2, 3, 6 sale c² = 2, 1, ⅔, ⅓. Son **los mismos números que la escalera de normas de los
sectores** (R1801: p² = 2, 1, ⅔, ⅓ en los sectores 0, 3, ±2, ±1). Un ejemplo con números: ℓ = 6,
c² = 2/6 = ⅓.

La combinación invariante Σ_j e_{w^j α} es el generador del SU(2) **diagonal** de las ℓ copias de
SU(2) que permuta el giro: su nivel es ℓ (la norma de la raíz baja de 2 a 2/ℓ). Con la cota R1803,
**una órbita de longitud ℓ = 1 (c² = 2) nunca actúa; ℓ = 2, 3, 6 sí pueden**.

En N(D₄⁶) las órbitas no son ortogonales (el giro mezcla coordenadas dentro de cada D₄) y salía
c² = 1 + ⅓ = 4/3, justo en el borde. En N(A₁²⁴) con M24 las 24 raíces de los 6-ciclos tienen
c² = ⅓ y las 8 de los 2-ciclos c² = 1 *(código: `root_orbit_norms`)*.

## 3. R1841: las familias solo pueden ser minúsculas

**Lema.** En un coset quiral (h de orden 3 o 6 módulo I*), para toda raíz gauge de carga c (con su
Cartan a lo largo de c), cada carga de familia q tiene peso 2 q · c / c² ∈ {−1, 0, 1}.

*Demostración.* El peso es un entero (teoría de representaciones de SU(2)). Si |2 q · c / c²| ≥ 2,
entonces c² ≤ |q · c| ≤ √(c²/3) (Cauchy–Schwarz con q² = ⅓), es decir c² ≤ ⅓, y la igualdad de
Cauchy–Schwarz obliga a q = ±c. Pero c ∈ I* y q ∈ I* + h con h ∉ I*: imposible. ∎

Una representación en la que toda raíz da pesos −1, 0 o 1 es **minúscula**: el 3 y el 3̄ de SU(3), el
2 de SU(2), las potencias exteriores de la fundamental de SU(n), los espinores, el 27 de E₆. No
pueden ser adjuntas (peso 2), ni el 6 de SU(3), ni el triplete de SU(2). **Toda la materia del Modelo
Estándar está en representaciones minúsculas** (quarks: 3 de color y 2 de isospín; leptones: 2 y 1).

**Con el patrón 3³.** En todos los modelos con D₁ = 3 que conocemos (Leech, N(D₄⁶), N(A₁²⁴),
N(A₂¹²)) las 27 cargas de familia son q = u₁ + u₂ + u₃, con u_i uno de los tres pesos de una «línea»
(norma 1/9 cada uno; R1422). La diferencia de dos familias que se distinguen en 1, 2 o 3 líneas tiene
norma ⅓, ⅔ o 1. Así, **una raíz que actúa sobre familias tiene c² = ⅓, ⅔ o 1 y mueve 1, 2 o 3 líneas
a la vez**; con órbitas ortogonales eso es ℓ = 6, 3, 2 *(código: prueba de las diferencias y Gram de
las familias del motor: valores ⅓, ⅙, 0, −⅙ con multiplicidades 27, 162, 324, 216)*.

## 4. R1842: clasificación en N(A₁²⁴) y N(A₂¹²)

Las simetrías de estas redes son permutaciones con signos de sus componentes:
O(N(A₁²⁴)) = 2²⁴ : M24 (M24 conserva el código de Golay binario) y O(N(A₂¹²)) = W(A₂)¹² : 2.M12 (2.M12
conserva el código de Golay ternario). Un ciclo de longitud ℓ de componentes con «monodromía» μ (el
producto de los signos o elementos de Weyl a lo largo del ciclo) aporta det(x^ℓ − μ) al polinomio
característico. Solo los ciclos de longitud 1, 2, 3, 6 dan factores Φ₁, Φ₂, Φ₃, Φ₆ (un 4-ciclo ya
trae Φ₄ = x² + 1).

**N(A₁²⁴).** Las clases de M24 con ciclos de longitud 1, 2, 3 o 6 son 1²⁴, 1⁸2⁸, 2¹², 1⁶3⁶, 3⁸,
1²2²3²6², 6⁴ (ATLAS). Resolviendo los exponentes, la forma 6A sale **solo** de:

* **6A de M24** sin signos (1²2²3²6²);
* **3A de M24** (1⁶3⁶) con 2 de los 6 puntos fijos y 2 de los 6 tres-ciclos con signo −.

El censo (225 elecciones de signos para 3A):

| elemento | det S | planos con D₁ = 3 | con H1 |
|---|---|---|---|
| 6A de M24 | 1296 (D_L = 1) | 4 | **4** |
| 3A con signos, conjunto volteado = octada (15) | 324 (D_L = 2) | 0 | — |
| 3A con signos, el resto (210) | 1296 | 12 o 4 | **0** |

(H1 es la condición «x · g³x par» de front-b-35; sin ella el modelo no es consistente.) Así que
**en N(A₁²⁴) el único giro con plano sin raíces, D₁ = 3 y H1 es el 6A de M24**.

**N(A₂¹²).** Las clases de M12 con ciclos 1, 2, 3, 6 son 1¹², 1⁴2⁴, 2⁶, 1³3³, 3⁴, 1·2·3·6, 6²; las
monodromías son ±1, ±r (rotación de orden 3), ±s (reflexión). La forma 6A admite 27 combinaciones
(tipos 1¹², 1³3³, 1⁴2⁴ y 1·2·3·6); el censo las realiza con los levantamientos reales a 2.M12 y
encuentra planos con D₁ = 3 **solo en el tipo 1⁴2⁴** (2B de M12), con monodromías (1, 1, r, r) en
los puntos fijos y en los 2-ciclos, y siempre con H1. Según dónde caigan las rotaciones respecto del
código hay dos tipos:

| N(A₂¹²) | elementos | det S | planos con D₁ = 3 | con H1 |
|---|---|---|---|---|
| 1⁴2⁴, tipo D_L = 1 | 24 | 1296 | 12 | 12 |
| 1⁴2⁴, tipo D_L = 3 | 12 | 144 | 384 | 384 |
| 1³3³ | 9 | 1296 | 0 | — |
| 1·2·3·6 (6A de M12) | 1 | 1296 | 0 | — |

(Las 9 combinaciones de tipo 1¹² no se pueden realizar: con la permutación trivial los signos del
levantamiento son todos iguales.) El elemento «bonito» 1·2·3·6, el 6A de M12, tiene D₁ = 1, 2 o 4,
nunca 3. *(El JSON del censo lo guarda; `test_r1842_census_summary` lo lee.)*

## 5. R1843: el modelo M24

N(A₁²⁴), w = 6A de M24, plano A₂(2) sin raíces con det I = 1728 (D₁ = 3), H1, Z6-II. El plano vive en
los puntos fijos y los 3-ciclos de w; los dos 6-ciclos y los dos 2-ciclos quedan perpendiculares.
Hay 9 cosets de desplazamiento y **8 son quirales**. El motor exacto da en los 8:

* **N = 1** en el espacio-tiempo, **sin taquiones**, **sin anomalías** U(1)⁶ (cúbicas y mixtas
  gravitacionales);
* vectores sin masa: 6 Cartan + 4 raíces de norma ⅓ = **SU(2) × SU(2) × U(1)⁴**, cada SU(2) el
  diagonal de los seis A₁ de un 6-ciclo (nivel 6). Las raíces de los 2-ciclos (c² = 1) no sobreviven a
  la proyección en ningún coset;
* neto **3 por carga, todo en los puntos fijos** del sector ⅙ (perfil (0, 3, 0, 0, 3) en las 27
  cargas), como exige R1802;
* bajo SU(2)₁ × SU(2)₂ las 27 cargas forman **3 × [(2, 2) + (2, 1) + (1, 2) + (1, 1)]**
  = 3 × (2 + 1) ⊗ (2 + 1): cada SU(2) es el SU(2) ⊂ SU(3) de una línea (el 3 de SU(3) se parte en
  2 + 1), y la tercera línea (la del plano) queda abeliana. 36 parejas (familia, raíz) llevan una
  familia a otra.

Con los 3 puntos fijos, el espectro quiral es 3 × 27 = 81 multipletes, organizados como
**3 copias de (2, 1) + (1, 2) + (2, 2) + (1, 1) por cada valor de la tercera línea**. En lenguaje del
Modelo Estándar: dobletes «izquierdos», dobletes «derechos», bidobletes (el tipo de representación de
un Higgs en los modelos izquierda-derecha) y singletes. *(Código.)*

## 6. R1844: N(A₂¹²) no ayuda

En el único tipo con D₁ = 3 (1⁴2⁴), los 2-ciclos sin giro tienen raíces de c² = 1 (un SU(3) diagonal
de nivel 2 cabría en la cota). Pero **no sobreviven a la proyección**, ni en el tipo D_L = 1 ni en el
D_L = 3: el motor da 14 vectores neutros, ninguna raíz, y las familias son singletes (perfil
27 × (0, 3, 0, 0, 3), N = 1, sin anomalías). Las 27 cargas siguen el patrón 3³. Igual que en M24, las
raíces de los 2-ciclos mueren. *(Código, pruebas lentas.)*

## 7. R1845: qué significa

* **El no-go no existe.** «Las familias de los puntos fijos son siempre singletes gauge» es falso. La
  imagen «familias = puntos fijos» es compatible con un grupo no abeliano que actúa sobre ellas.
* **Lo que sí es general es la forma de las representaciones**: minúsculas (R1841). No hace falta
  imponerlo: lo obliga que q² = ⅓ y h ∉ I*.
* **Las líneas del 3³.** Las raíces que actúan sobre las familias mueven 1, 2 o 3 líneas con c² = ⅓,
  ⅔, 1 (6-ciclos, 3-ciclos, 2-ciclos). En los ejemplos solo sobreviven las de los 6-ciclos (una línea).
  Leech: ninguna (U(1)⁶). N(D₄⁶): sus raíces (c² = 4/3) no mueven familias. M24: SU(2) en dos líneas.
* **Frente A frente a frente B.** Front A encontró un SU(3) de sabor gauge como origen de las 3
  familias exactas. Aquí las 3 familias siguen siendo los 3 puntos fijos (multiplicidad D₁, no un
  triplete gauge), y lo que sienten un grupo no abeliano son las **27 cargas** de cada punto fijo. Las
  dos imágenes no se excluyen: el SU(3) de una línea, si sobreviviera entero, sería un SU(3) gauge
  bajo el que las cargas son tripletes, en cada uno de los 3 puntos fijos.
* **Para el Modelo Estándar** hace falta un SU(3) entero en una línea (color) y un SU(2) en otra
  (isospín): las familias serían 3 × [(3, 2) + (3, 1)] por valor de la tercera línea, la forma de Q y
  de u o d. Ninguno de los modelos estudiados da el SU(3) entero: en N(A₂¹²) el 6-ciclo de bloques A₂
  (que daría SU(3) de nivel 6 con c² = ⅓) solo existe en el 6A de M12, que no tiene D₁ = 3.

## Callejones sin salida (aviso temprano)

* **La cota general c² ≥ 4/3 para raíces que sobreviven: falsa** (contraejemplo M24, c² = ⅓).
* **6A de M12 en N(A₂¹²):** es el candidato natural a SU(3) de color (un 6-ciclo de bloques A₂), pero
  no tiene planos con D₁ = 3.
* **3A de M24 con signos:** forma 6A, pero o D_L = 2 (sin D₁ = 3) o falla H1.
* **Raíces de 2-ciclos (c² = 1):** en los tres modelos con D₁ = 3 estudiados (M24 y los dos tipos de
  N(A₂¹²)) no sobreviven nunca. No tengo demostración general.

## Qué queda abierto

* Las otras 20 redes de Niemeier con raíces (con sus automorfismos de código, no solo Weyl): no están
  clasificadas aquí. Leech y N(D₄⁶) estaban hechas (R1444, R1803).
* ¿Por qué mueren las raíces de los 2-ciclos? Si es un teorema, solo quedarían las de 3- y 6-ciclos.
* El lema minúsculo supone que el Cartan del SU(2) de cada raíz va a lo largo de c (rango gauge = 6 en
  el modelo M24; en N(D₄⁶) hay 16 bosones neutros extra y el enunciado necesita más cuidado).

## Siguiente paso más prometedor

**Buscar un SU(3) entero en una línea.** Hace falta una órbita de raíces de un A₂ (o mayor) en un
6-ciclo, con las tres raíces positivas sobreviviendo: c² = ⅓ y SU(3) de nivel 6. Candidatos: redes con
componentes permutadas en 6-ciclos con monodromía de tipo A₂ (N(A₂¹²) queda descartada; mirar N(D₄⁶) y
N(E₆⁴) con automorfismos de código, y N(A₅⁴D₄), N(A₈³) con elementos de Weyl de tipo 3³). Es una
cuenta pequeña con las herramientas de este frente (`frame_solutions`, `a2_2_planes`, `h1_holds`).

## Referencias

* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 10 (Golay, M24, M12) y
  cap. 16 (redes de Niemeier, Tabla 16.1).
* R. T. Curtis, *A new combinatorial approach to M24*, Math. Proc. Cambridge Philos. Soc. 79 (1976) 25,
  doi:10.1017/S0305004100052075 (clases de M24; citado de memoria).
* The ATLAS of Finite Groups (Conway, Curtis, Norton, Parker, Wilson; Oxford 1985): formas de ciclos
  de M24 y M12.
* M. C. N. Cheng, J. F. R. Duncan, J. A. Harvey, *Umbral moonshine*, arXiv:1204.2779 (las redes de
  Niemeier N(A₁²⁴), N(A₂¹²) y sus grupos M24, 2.M12).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (automorfismos de orden finito;
  pesos minúsculos).
* Notas previas: front-b-36, front-b-35, front-b-22 (R1422: el patrón 3³).

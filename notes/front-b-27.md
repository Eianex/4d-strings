# Frente B-27 · En la sub-bola de la jerarquía los grupos no abelianos están ocultos: no hay dobletes de quarks

Registros R1470–R1477 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b27.py`](../src/strings4d/front_b27.py); pruebas:
[`tests/test_front_b27.py`](../tests/test_front_b27.py), todas rápidas (unos 100 s con una CPU). Sin
Lean. Continúa [front-b-26.md](front-b-26.md) (R1460–R1466). No toca N(A₅⁴D₄), ni el teorema de
color de Niemeier, ni Z6-I frente a Z6-II.

## La idea en siete frases

1. **El grupo gauge de R1460 está bien.** Reconstruyo el levantamiento estándar por otro camino y
   cuento los vectores con la fórmula de trazas de la función de partición: salen 30, es decir
   su(3)² ⊕ su(2)³ ⊕ u(1)⁵. Ningún sector torcido da vectores, en ningún punto de los módulos.
   *(Comprobado con código.)*
2. **El sector sin torcer se calcula exactamente.** Da 3 tripletes y 3 antitripletes de cada su(3),
   un octete de cada una, un (2,2,2) de su(2)³ y singletes. Ningún estado lleva a la vez color de un
   su(3) y carga de un su(2). *(Código.)*
3. **Las familias no ven los su(2) ni su(3)_A.** Las 3 familias son los 3 puntos fijos del toro H, y
   ninguna corriente gauge actúa sobre H. Los 27 estados de cada familia son singletes de su(2)³ y de
   su(3)_A. 9 de ellos podrían ser tripletes de su(3)_B. *(Código; lo de su(3)_B queda abierto.)*
4. **La respuesta decisiva es negativa.** En ningún sector aparece el patrón de pesos de un (3, 2).
   Sin dobletes de quarks no hay isospín débil en las familias, ni hipercarga con k_Y. Los factores
   no abelianos son ocultos o exóticos. *(Código, como condición necesaria.)*
5. **Una lección de método.** Que una raíz una dos pesos sin masa no implica que actúe entre ellos.
   Con ese criterio su(3)_A actuaría sobre parejas, y ninguna representación de su(3) lo permite.
   *(Código, con un ejemplo de juguete.)*
6. **Los coeficientes beta de los su(2) salen casi enteros.** El coeficiente umbral b′ = 3 es exacto
   e igual para los tres. b depende de una fase que no he calculado; las opciones compatibles con las
   anomalías son pocas. *(Código.)*
7. **El racetrack entre dos su(2) pone T muy lejos.** Sale Im T ≈ 16π Re S ≈ 100, no 2–3. Solo queda
   abierto un racetrack con su(3)_A, y pediría una casi coincidencia de números. *(Argumento físico
   apoyado en código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1470 | Cruce de R1460: levantamiento estándar independiente, 30 vectores por trazas, sin vectores torcidos | código |
| R1471 | Sector sin torcer exacto: 3·3 + 3·3̄ + 8 de cada su(3), (2,2,2), singletes; niveles 2, 2, 1 | código |
| R1472 | Sector de familias: 3 × 27, ciego al grupo gauge; singletes de su(2)³ y su(3)_A; 9 posibles tripletes de su(3)_B | código |
| R1473 | Ningún patrón (3, 2) en ningún sector: no hay dobletes de quarks ni k_Y | código (condición necesaria) |
| R1474 | El criterio «una raíz une dos pesos» no vale; se usan patrones completos | código |
| R1475 | Sector θ³ bajo so(8)_F: 8_v + 8_s + 8_c, D₃ = 2; b^{N=2} = 9, b′ = 3 para cada su(2) | código |
| R1476 | b(su(2)_i) ∈ {(4,2,2), (2,2,2), (0,2,2), (7/2)³, (4,3,3), (3,4,4)}; su(3): b ≤ 3 | código |
| R1477 | Racetrack: Im T* = 48π Re S (k₁/b₁ − k₂/b₂)/(b′₁/b₁ − b′₂/b₂); entre dos su(2), ≈ 100 | argumento físico |

## 1. Lo básico (repaso)

* **El modelo.** Es una cuerda heterótica en 4 dimensiones sin geometría. A la izquierda hay una red
  de 22 direcciones sacada de la red de Leech; a la derecha, 6 direcciones con sus fermiones. Se
  divide por un giro θ de orden 6: el elemento 6A de Leech a la izquierda y el giro Z6-II a la
  derecha, con ángulos (⅙, ⅓, −½) en tres planos. Los estados físicos son los invariantes bajo θ más
  los «sectores torcidos» θᵏ (k = 1, …, 5), cuerdas que se cierran solo después de girar.
* **La sub-bola y T.** El tamaño del toro del «plano ⅓» es un número complejo T. Las familias son los
  3 puntos fijos de ese toro, y la jerarquía de masas pide Im T ≈ 2–3 (R1373). Sin líneas de Wilson,
  la red se parte como Γ = H ⊕ Γ′, con H el toro (R1365).
* **El grupo gauge allí** (R1460). La parte puramente izquierda L = Γ′ ∩ W_R^⊥ tiene 120 raíces
  (vectores de norma 2), que forman cinco copias de D₄ (el álgebra de SO(8)). θ deja fija una copia,
  F, y cambia entre sí las otras cuatro en dos parejas, A y B. Lo que sobrevive es
  * de F: su(2)³ ⊕ u(1);
  * de A: su(3)_A ⊕ u(1)²;
  * de B: su(3)_B ⊕ u(1)².
* **Las cargas I.** I = Γ^θ es la red de vectores que θ deja fijos (rango 6, I = A₂(2)³). Sus 6
  direcciones son corrientes u(1) que se ven en todos los sectores, también en los torcidos. Por eso
  cada estado tiene un vector de 6 «cargas I». Las cargas I se parten en tres planos de dimensión 2,
  uno dentro de cada bloque F, A y B.

## 2. R1470: el grupo de R1460, comprobado de otra forma

**(a) El levantamiento, reconstruido.** Un automorfismo de la red se «levanta» a los estados con unas
fases, y el levantamiento estándar es el que da fase 1 a los momentos fijos. Lo construyo sin usar el
código de R1460: un refinamiento cuadrático del cociclo, que resulta ser un carácter sobre I, y un
desplazamiento que anula la fase en I. Con él, la holonomía de las 24 órbitas de raíces vale 1, y
también e(|O|·h₀·α) = 1 en todas. Así que las 24 órbitas dan una corriente invariante. El signo
(−1)^{α·(1+θ+θ²)α} de R1460 vale siempre +1, porque α·(1+θ+θ²)α = α² + 2α·θα y la red es par.
*(Código.)*

**(b) La fórmula de trazas.** El número de vectores sin masa del sector sin torcer es

  N = (1/6)·Σ_{j=0}^{5} Tr(θʲ),

donde la traza recorre los 22 osciladores izquierdos y las 120 raíces. Una raíz solo cuenta en Tr(θʲ)
si θʲ la deja fija, y entonces con la fase e(j·h₀·p). Es la misma fase que fija los momentos I* + h
del sector torcido, y por eso esta cuenta es la que exige la función de partición. Sale **N = 30**.
*(Código.)*

**(c) Los sectores torcidos no dan vectores, en ningún punto.** Un vector sin masa necesita un estado
derecho de helicidad ±1 sin masa. La lista de estados derechos sin masa de cada sector θᵏ
(k = 1, …, 5) no tiene ninguno. Como el lado derecho no depende de los módulos, esto vale en toda la
bola, también en los puntos de simetría aumentada. *(Código.)*

**Lo que no cubre.** En valores especiales de T (por ejemplo, el punto SU(3) del toro) H tiene raíces
propias, que añadirían corrientes. No cambian nada en T genérico.

## 3. R1471: el sector sin torcer, exacto

Construyo el álgebra de Lie D₄⁵ con el automorfismo físico y reparto los 140 estados de peso 1 según
el valor propio e(j/6) de θ. Para cada parte calculo los cinco Casimir (el número que distingue
representaciones: 3/8 en un doblete de su(2), 4/9 en un triplete de su(3), 1 en la adjunta).
*(Código.)*

| valor propio | contenido |
|---|---|
| 1 | la adjunta del grupo gauge (30) |
| e(±1/6) | 3 tripletes de su(3)_A + 3 de su(3)_B |
| e(±1/3) | 1 singlete + 3 tripletes de su(3)_A + 3 de su(3)_B + (2,2,2) de su(2)³ |
| −1 | 4 singletes + 8 de su(3)_A + 8 de su(3)_B |

Los multipletes quirales del plano i son los estados con valor propio e(−v_i), con
v = (⅙, ⅓, −½). En cada su(3) salen 3 tripletes, 3 antitripletes y un octete. La anomalía cúbica se
anula en el propio sector sin torcer. Y **ningún estado sin torcer lleva a la vez carga de un su(3) y
de un su(2)**.

**Niveles.** su(3)_A y su(3)_B están en diagonal dentro de una pareja de D₄, cada una de nivel 1, así
que tienen nivel de Kac–Moody 2. Los su(2) están dentro de un solo D₄ y tienen nivel 1. *(Argumento
estándar.)*

## 4. R1472: el sector de las familias

**Lo que no cambia.** El sector θ no depende de T: sus momentos son I* + h, que solo usa I, y sus
estados sin masa tienen norma 1/3. Siguen siendo **3 familias × 27**. El 3 son los 3 puntos fijos del
toro H, y ninguna corriente gauge actúa sobre H, porque Γ = H ⊕ Γ′ y las raíces están en Γ′. Así que
**el grupo gauge no distingue familias**.

**El criterio.** Una corriente invariante de la órbita O, al actuar sobre un estado torcido, cambia su
carga I en el peso I de O. Por eso una representación no trivial deja huella en las cargas I:

* un doblete de su(2)_i necesita dos cargas que se diferencien en la raíz de su(2)_i;
* una representación no trivial de su(3) necesita un «triángulo unidad»: tres cargas que difieren dos
  a dos en raíces de ese su(3).

Si falta el patrón, la representación queda excluida. Si está, no se sabe: podrían ser singletes con
cargas centrales distintas.

**El resultado** *(código)*:

* ninguna pareja separada por una raíz de su(2): **los 27 son singletes de su(2)³**;
* ningún triángulo de su(3)_A: **singletes de su(3)_A**;
* tres triángulos de su(3)_B, con 9 estados en orientación 3̄ (en la convención de R1471): **tripletes
  o singletes**, sin decidir.

Las normas de las proyecciones sobre los planos F, A y B son: 1/9 (los 27); 0 (9) y 1/6 (18);
2/9 (9) y 1/18 (18).

## 5. R1473: la respuesta decisiva

Pregunta: ¿hay en algún sector un (3, 2), es decir, un doblete de quarks con color y con isospín
débil? Su huella en las cargas I es un triángulo de su(3) cuyos tres puntos aparecen también
desplazados por una raíz de un su(2). Lo busco en todos los sectores *(código)*:

| sector | cargas I distintas | parejas su(2) | triángulos su(3)_A / su(3)_B | patrón (3, 2) |
|---|---|---|---|---|
| sin torcer | exacto (R1471) | sí, el (2,2,2) | sí | **no** |
| θ (familias) | 27 | 0 | 0 / sí | **no** |
| θ² | 6 | 0 | 0 / 0 | **no** |
| θ³ en la sub-bola | 73 (264 momentos de norma 1 y p = 0) | sí | sí / sí | **no** |

El sector θ³ sí cambia al entrar en la sub-bola: sus momentos están en M* + 3h, con M = L^{θ³} (rango
12, determinante 1024). Aun así no hay ningún (3, 2).

**Conclusión.** En la sub-bola donde vive la jerarquía **no aparece una estructura del Modelo
Estándar**. No hay dobletes de quarks; las familias no llevan isospín débil; y sin ese espectro no se
puede definir una hipercarga con su k_Y. El objeto que da la jerarquía (el tamaño del toro) **no** trae
también el grupo del Modelo Estándar. Los SU(3)² × SU(2)³ son grupos ocultos o exóticos, ciegos a las
familias. Es un callejón sin salida para la idea de «un objeto, varios trabajos», en esta forma.

## 6. R1474: una lección de método

Mi primer intento usó un criterio más débil: «si el peso de una raíz une dos cargas sin masa, la
corriente actúa entre ellas». Ese criterio da una contradicción. En el sector de las familias,
su(3)_A uniría 18 parejas de estados por una raíz c = a + b sin que existan los estados intermedios
(q + a y q + b tienen masa). Una corriente no nula ahí haría que su(3)_A actuara sobre conjuntos de 2
pesos, y ninguna representación de su(3) es así. Lo mismo pasa en un ejemplo de juguete: un solo D₄
con θ², donde cada clase no trivial tiene 2 pesos mínimos unidos por una raíz. *(Código.)*

Moraleja: esas aristas deben anularse, y solo los patrones completos (triángulos, parejas) sirven como
condición necesaria. La «lectura» de R1460 («un SU(3) y un SU(2) aparecen donde vive la jerarquía»)
queda así juzgada: aparecen, pero no actúan sobre las familias como color y como isospín.

## 7. R1475–R1476: los coeficientes beta

**θ³ bajo so(8)_F.** El D₄ fijo, F, es invariante bajo θ³, y sus raíces actúan en el sector θ³ como
traslaciones de la red: aquí no hay ambigüedad. De los 264 momentos, 24 tienen componente de norma 1 en
F (8_v + 8_s + 8_c, con complemento nulo) y 240 son singletes. La degeneración de puntos fijos es
D₃ = √(2¹²/1024) = 2. *(Código.)*

**El coeficiente umbral b′.** El sub-orbifold ⟨θ³⟩ es un sector N = 2 que deja sin girar el toro de T.
Su coeficiente para so(8)_F es

  b^{N=2} = 2·C(so(8)) − Σ_hiper T(R) = 2·6 − ½·2·3 = 9,

donde C(so(8)) = 6 y cada 8 tiene T = 1. Los estados sin torcer impares bajo θ³ son singletes de
so(8)_F. Así, para cada su(2)_i (índice 1), **b′ = 9·2/6 = 3, igual para los tres**. *(Código; fórmula
de Dixon–Kaplunovsky–Louis sin término de Green–Schwarz.)*

**El coeficiente b de N = 1.** b = 3C(G) − Σ T(R) sobre los multipletes quirales. Para cada su(2):
3·2 = 6, menos 2 del (2,2,2) sin torcer, menos lo que aporte θ³. θ actúa en so(8)_F como el elemento de
Kac x = (½, ½, ⅙, ⅙), y sus autoespacios no tratan igual a los tres su(2). Qué autoespacio sobrevive
depende de la fase con que θ actúa en los dos estados fundamentales degenerados de θ³, y esa fase no
la he calculado. Las opciones con anomalía mixta u(1)_F–su(2)_i² universal son *(código)*:

  b(su(2)₀, su(2)₁, su(2)₃) ∈ {(4,2,2), (2,2,2), (0,2,2), (7/2, 7/2, 7/2), (4,3,3), (3,4,4)}.

Para los su(3) (nivel 2), el sector sin torcer ya da T = 6, así que b ≤ 3 antes de θ³. Si los
triángulos de las familias son tripletes de su(3)_B, b(su(3)_B) ≤ 9 − 6 − 9·½ = −3/2: no sería
asintóticamente libre y no condensaría.

## 8. R1477: dónde pone T un racetrack

**La fórmula.** Cada condensado da W_a ∝ exp(−24π² k_a S/b_a)·η(T)^{6b′_a/b_a}, con k_a el nivel. Lejos de
la cúspide, log|η(T)| ≈ −π Im T/12. Los dos términos se equilibran en

  Im T* = 48π Re S · (k₁/b₁ − k₂/b₂) / (b′₁/b₁ − b′₂/b₂).

**Entre dos su(2).** k = 1 y b′ = 3 en los dos, así que el cociente no depende de b₁ ≠ b₂:
Im T* = 16π Re S. Con Re S ≈ 2 (g² ≈ ½) sale **Im T* ≈ 100**, muy lejos de la ventana 1,9–3,3. Para
llegar a ella haría falta Re S ≈ 0,05, acoplamiento fuerte. *(Argumento físico; b′ y la fórmula,
código.)*

**Con su(3)_A.** Un racetrack su(2)–su(3)_A cae en la ventana solo si k₁/b₁ y k₂/b₂ casi coinciden.
No he determinado b ni b′ de su(3)_A, porque su sector θ³ es del tipo «permutación» y las cargas I no
bastan.

**Veredicto sobre R1461.** No hay un racetrack natural entre los factores calculados. Queda abierto
solo a través de su(3)_A, y pediría una casi coincidencia de números.

## 9. Callejones sin salida

* **«El grupo de la jerarquía contiene el del Modelo Estándar»:** no. No hay ningún (3, 2) en ningún
  sector, y las familias son singletes de su(2)³ (R1473).
* **«Si un peso de raíz une dos estados, hay carga no abeliana»:** criterio inválido (R1474).
* **«Racetrack su(2)–su(2) en Im T ≈ 2–3»:** no. Sale Im T ≈ 16π Re S (R1477).

## 10. Siguiente paso (el más prometedor)

1. **¿Son tripletes los 9 estados de su(3)_B por familia?** Se decide con las trazas torcidas
   Z(θ, g) con g = exp(2πi t·J), para J una corriente de carga I nula de la pareja B. Equivale a
   conjugar θ, dentro del grupo gauge, a «permutación × desplazamiento», donde las 12 cargas de Cartan
   son momentos. Esto también daría b y b′ de su(3)_A, y cerraría R1461.
2. **Fuera de la sub-bola.** Las líneas de Wilson del bloque ω rompen D₄⁵. Hay que ver si algún
   punto cercano con Im T ≈ 2–3 tiene un factor que actúe sobre H (sobre las familias); solo un
   grupo así podría ser el del Modelo Estándar con familias.

## Referencias

* L. J. Dixon, V. S. Kaplunovsky, J. Louis, *Moduli dependence of string loop corrections to gauge
  coupling constants*, Nucl. Phys. B 355 (1991) 649 (coeficientes b′ de los sectores N = 2; de
  memoria, sin arXiv).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315
  (módulos torcidos de un álgebra de vértices de red y sus pesos).
* J. Lepowsky, *Calculus of twisted vertex operators*, Proc. Natl. Acad. Sci. USA 82 (1985) 8295
  (levantamiento estándar; de memoria, sin arXiv).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551
  (degeneraciones de puntos fijos; ya citada en front-b-7).
* A. Font, L. E. Ibáñez, D. Lüst, F. Quevedo, *Supersymmetry breaking from duality invariant gaugino
  condensation*, Phys. Lett. B 245 (1990) 401 (condensados con η(T); ya citada en front-b-26).
* B. de Carlos, J. A. Casas, C. Muñoz, *Supersymmetry breaking and determination of the unification
  gauge coupling constant in string theories*, arXiv:hep-th/9204012 (racetrack con umbrales de T).

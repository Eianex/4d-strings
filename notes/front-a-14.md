# Frente A-14 · Qué fija la orientación del color, y una lectura con 3 familias netas en N(E₈³)

Registros R1530–R1536 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a14.py`](../src/strings4d/front_a14.py); pruebas:
[`tests/test_front_a14.py`](../tests/test_front_a14.py) (las rápidas tardan unos minutos con una
CPU; la muestra más amplia de levantamientos necesita `STRINGS4D_SLOW=1`, media hora). Sin Lean.
Continúa [front-a-12.md](front-a-12.md) (R1520–R1526). No toca N(A₅⁴D₄) (front-a-13), ni P* ni la
bola B⁴ (front-b-30), ni Z6-I frente a Z6-II (front-b-29).

## La idea en ocho frases

1. **La trialidad de un estado se lee en su parte perpendicular.** Fijado un SU(3) que sobrevive,
   el conjunto desplazado C del sector ⅙ se parte en tres clases (trialidad 0, 1, 2). Lo que decide
   la clase es la parte del vector perpendicular al plano del SU(3). *(Demostración en papel;
   comprobado con código.)*
2. **Las tres clases nunca son iguales: dos de ellas son gemelas.** En todos los SU(3) calculados,
   las dos clases distintas de una clase privilegiada g tienen exactamente las mismas normas, y g es
   la más baja. *(Comprobado con código: E₈³ (a y b), D₁₀E₇², D₄⁶.)*
3. **El porqué es un «resto de realidad» del giro.** Si una simetría u del conmutante del SU(3)
   lleva el desplazamiento V a −V salvo un vector δ, entonces −u intercambia las dos clases gemelas
   y deja fija la clase g. La clase g la fija δ, un elemento del centro ℤ₃ del SU(3): mide cuánto
   le falta al giro para ser «real» (conjugado a su inverso). *(Demostración en papel: R1531.)*
4. **De ahí sale R1525 en forma de dicotomía.** Si g ≠ 0, una de las gemelas es la clase de los
   singletes, así que la otra trialidad cuesta siempre ⅔ más que un singlete con la misma parte
   perpendicular: no hay antitripletes sin masa. Si g = 0, tripletes y antitripletes son gemelos a
   todos los niveles: el color es vectorial. **Lo que nunca puede pasar es un color quiral con los
   dos lados.** En todos los casos calculados g ≠ 0. *(Demostración + código.)*
5. **¿De dónde salen los antiquarks?** En N(E₈³) el sector ⅓ (θ²) no tiene **ningún** estado
   quiral neto. Los antitripletes que cancelan la anomalía de color vienen del sector sin torcer y
   del sector ½. En N(D₁₀E₇²) el sector ⅓ sí aporta, pero mezclado. *(Código.)*
6. **Lectura de trinificación en N(E₈³)(a).** Si el color es uno de los tres SU(3) del bloque E₈
   girado por 3A₂ y el SU(2) débil vive dentro de otro de ellos, el espectro quiral neto tiene
   exactamente **3 dobletes de quarks**, y hay 9 hipercargas sin anomalía bajo las que el contenido
   neto es **exactamente 3 familias del Modelo Estándar** (Q, u^c, d^c, L, e^c), sin cargas
   fraccionarias exóticas, con k_Y = 11/3, 17/3 o 35/3. Los Q salen del sector sin torcer; u^c y
   d^c, del sector ⅙. *(Código, en 7 levantamientos quirales; falta la ruptura SU(3) → SU(2) × U(1).)*
7. **Con un SU(2) de verdad** (un factor A₁ del grupo gauge, sin romper nada), N(D₁₀E₇²) da dobletes
   de quarks con color: 4 netos (3 del sector ⅙ y 1 del ⅓), con hipercargas de 4 familias
   (k_Y = 25/3). N(E₈³)(b) da 9. *(Código.)*
8. **El cuadro grande.** La orientación del color del sector ⅙ es una clase ℤ₃ ligada al giro: θ
   lleva g, su conjugado CPT lleva −g, y los antiquarks de la misma helicidad tienen que venir de
   sectores donde esa clase no actúa. En P* (front-b-28) la misma clase es el conmutador de
   Heisenberg de las familias. *(Argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1530 | Las clases de trialidad de C son clases de la parte perpendicular; si el SU(3) es un sumando ortogonal de L, el estado fundamental es singlete | demostración en papel; comprobado con código |
| R1531 | Lema de realidad: un u con uV_⊥ + V_⊥ = δ ∈ M* da la isometría −u entre las clases g ± 1; g = 2(τ(δ) − 2s) mód 3. Si g ≠ 0 no hay estados sin masa de trialidad −g; si g = 0 el color es vectorial | demostración en papel; testigo explícito comprobado con código |
| R1532 | En todos los SU(3) de E₈³ (a, b), D₁₀E₇² y D₄⁶ calculados: clase mínima única g ≠ 0 y las otras dos isoespectrales; testigo explícito en todos los de E₈³(b) y D₄⁶ y en parte de los demás. R1525 queda reducida a «g ≠ 0» | comprobado con código (muestra); la existencia del testigo en general no está demostrada |
| R1533 | Reparto por sectores: en E₈³ (a, b) el sector ⅓ no tiene estados quirales netos; los antitripletes vienen de θ⁰ y θ³ (o de θ si el color es del bloque 3A₂). En D₁₀E₇² el ⅓ aporta 1 Q y 2 antitripletes | comprobado con código |
| R1534 | E₈³(a), color y SU(2) en el bloque 3A₂: 3 Q netos, y 9 hipercargas sin anomalía (Tr Y = Tr Y³ = A₃₃Y = A₂₂Y = 0) con 3 familias netas exactas, sin exóticos fraccionarios, k_Y ∈ {11/3, 17/3, 35/3}. El SU(3) de los 27 tripletes no admite lectura del Modelo Estándar | comprobado con código (7 levantamientos); la ruptura de SU(3)_L no está calculada |
| R1535 | Con un SU(2) que es factor A₁: D₁₀E₇² da 4 Q netos y 4 familias (k_Y = 25/3); con SU(2) dentro de un SU(3), 3 familias (k_Y ≥ 14/3). E₈³(b): 9 bifundamentales (3̄, 3̄), 9 «familias» de tipo trinificación | comprobado con código (un levantamiento) |
| R1536 | Cuadro grande: la orientación es una clase ℤ₃ del giro (θ: g, θ⁻¹: −g); en P* es el conmutador de Heisenberg. Los antiquarks quirales vienen de sectores sin esa clase | argumento físico / idea por comprobar |

## 1. Lo básico (repaso)

Como en [front-a-12.md](front-a-12.md) §1. Lo mínimo:

* **N** es una red de Niemeier, **w** un elemento de su grupo de Weyl con la forma de 6A, **F** el
  plano A₂(2) que se lleva el espacio-tiempo y **L** = N ∩ F^⊥ lo que queda a la izquierda (22
  dimensiones).
* **El marco del desplazamiento.** El giro θ actúa como la fase exp(2πi V·p), V = V_K + μ (V_K, el
  vector de Kostant; μ, el levantamiento).
* **El sector ⅙** (θ): sus estados son vectores x del conjunto desplazado **C = L* − V**; un estado
  es sin masa si x² = 2. Cada x cuenta +1; su opuesto −x está en −C (el sector ⅚, θ⁻¹) y es su
  conjugado CPT.
* **Un SU(3) que sobrevive** está dado por dos raíces simples α₁, α₂ de L con α·V entero. La
  **trialidad** de un estado es t(x) = x·(α₁ + 2α₂) mód 3: vale 1 en un 3, 2 en un 3̄ y 0 en un
  singlete. Ejemplo: el peso más alto del 3 tiene x·α₁ = 1, x·α₂ = 0, así que t = 1 + 0 = 1.
* **P** es el plano del SU(3) y **M** = L ∩ P^⊥, la red de lo que queda perpendicular a él (su
  conmutante).

## 2. R1530: la trialidad vive en la parte perpendicular

**Paso 1.** Escribimos cada x ∈ C como x = x_∥ + x_⊥ (parte en P y parte perpendicular). Como el
SU(3) sobrevive, x_∥ es un peso del SU(3) (está en A₂*, la red de pesos).

**Paso 2.** Dos estados con la misma x_⊥ difieren en un vector de L* ∩ P. Esa red es A₂ (las
raíces) o A₂* (todos los pesos):

* si es A₂* (el SU(3) se separa de L como sumando ortogonal, sin «pegado»), la parte x_∥ se puede
  llevar siempre a 0 sin cambiar x_⊥: **el estado de mínima norma es un singlete**. Para tener
  color en el fondo hace falta que el SU(3) esté pegado al resto de L;
* si es A₂, la trialidad es una función de x_⊥, y la parte x_∥ más corta de cada clase cuesta 0
  (t = 0) o ⅔ (t = 1, 2: los pesos del 3 y del 3̄ tienen norma ⅔).

**Consecuencia.** Si m_t es la norma mínima de x_⊥ en la clase t, la norma mínima de los estados
de trialidad t es m₀ para los singletes y m_t + ⅔ para t = 1, 2. Un estado del fondo del sector ⅙
(norma 2 en los levantamientos quirales, R1521) con color necesita m_t = 4/3.

En los cinco casos calculados todos los SU(3) que son factores del grupo gauge están pegados.

## 3. R1531: el lema de realidad

**El enunciado.** Sea u una isometría del espacio perpendicular P^⊥ que conserva M y actúa
trivialmente sobre su pegado con el SU(3) (por ejemplo, cualquier elemento del grupo de Weyl de las
raíces de M). Supongamos que u lleva V_⊥ a −V_⊥ salvo un vector δ de M*:

  u(V_⊥) = −V_⊥ + δ.

Entonces σ = −u lleva la clase t a la clase c − t, con c = τ(δ) − 2s (mód 3), donde s = t(V) y
τ(δ) = 3 δ·γ (mód 3) para un vector γ de L de trialidad 1.

**Demostración.** Un estado es x = z − V con z ∈ L*. Su parte perpendicular es z_⊥ − V_⊥ y su
trialidad t = τ(z_⊥) − s (porque z ∈ L* obliga a que la trialidad de z_∥ sea τ(z_⊥)). Aplicamos σ:

  σ(z_⊥ − V_⊥) = −u(z_⊥) + u(V_⊥) = (δ − u z_⊥) − V_⊥.

El vector δ − u z_⊥ está otra vez en M*, con τ = τ(δ) − τ(z_⊥) (u no cambia τ). Así que la nueva
trialidad es τ(δ) − τ(z_⊥) − s = τ(δ) − 2s − t = c − t. Como σ es una isometría, las clases t y
c − t tienen exactamente las mismas normas. ∎

**La clase fija.** σ deja fija la clase g con 2g ≡ c, es decir g = 2c mód 3, e intercambia las
otras dos. Hay dos casos:

* **g ≠ 0.** Las dos clases intercambiadas son 0 y −g. La clase −g tiene las mismas normas
  perpendiculares que los singletes, pero cada estado suyo cuesta ⅔ más. Un antitriplete (si g = 1)
  sin masa necesitaría un singlete de norma 2 − ⅔ = 4/3 en C, que no existe porque el mínimo de C
  es 2 o 5/3 (R1521). **Ningún estado sin masa del sector ⅙ tiene trialidad −g.**
* **g = 0.** Las clases 1 y 2 son gemelas: a cada nivel hay tantos tripletes como antitripletes.
  El color es vectorial.

**Por qué «realidad».** u(V) ≡ −V dice que el giro exp(2πiV), restringido al conmutante, es
conjugado a su inverso. δ es lo que falta: un elemento del centro ℤ₃ que el SU(3) comparte con su
conmutante. g ≠ 0 quiere decir que **el giro no es real ni siquiera salvo el centro**, y esa falta
de realidad elige la orientación. Es la respuesta a la pregunta de front-a-12: la orientación no la
fija el signo de ρ/h por sí solo (cada ρ/h sí es real: w₀ lo lleva a −ρ/h), sino cómo el
conmutante del SU(3) corta las piezas de Kostant y el levantamiento μ.

## 4. R1532: lo que se ha comprobado

`orientation_profile` y `reality_witness` calculan, para cada SU(3), las normas mínimas de las tres
clases, la serie de normas de cada clase hasta |x_⊥|² = 2, y buscan un testigo u: en cada
componente simple de las raíces de M, −1 si está en el grupo de Weyl, o un elemento de W o de −W;
±1 en la parte sin raíces.

| red (4 levantamientos al azar, quirales o no) | SU(3) (factores A₂) | clase mínima | gemelas | testigo explícito |
|---|---|---|---|---|
| E₈³(b) | 9 | única, g ∈ {1, 2} | sí, siempre | en todos (u = −1 en E₈, Weyl en E₆, D₄, A₂) |
| E₈³(a) | 17 | única, g ∈ {1, 2} | sí, siempre | en 4 |
| D₁₀E₇² | 13 | única, g ∈ {1, 2} | sí, siempre | en 2 |
| D₄⁶ | 9 | única, g ∈ {1, 2} | sí, siempre | en todos |

Las pruebas repiten la comprobación en levantamientos quirales (rápidas: 2 de E₈³(b), 1 de cada
uno de los demás; lenta: 6 más de cada elemento E). Cuando hay testigo, su g coincide con la clase mínima y −u es una isometría de los conjuntos de
clases calculados. En todos los casos con color, el color está del lado g. **g = 0 no aparece
nunca.** En D₄⁶ la clase g está solo ⅓ por debajo de los singletes, así que las familias quirales
son singletes (como sabíamos, R1511); en los bloques E está 1 por debajo y las familias llevan
color.

**Lo que falta.** Un teorema de existencia del testigo. Donde no lo encuentro (parte de E₈³(a) y
D₁₀E₇²), las clases siguen siendo gemelas, así que la isometría existe pero no tiene la forma de
producto que busco: probablemente intercambia dos componentes iguales de M (por ejemplo los dos A₂
del bloque 3A₂). Y falta demostrar g ≠ 0 en general. **R1525 queda así: el sector ⅙ tiene color de
un solo lado o color vectorial; un color quiral de los dos lados es imposible si existe el testigo;
y «g ≠ 0» se cumple en todos los casos calculados.**

## 5. R1533: cómo se reparten los quarks entre sectores

Con `ShiftEngine.spectrum` (el contador R1303 de front-b-11, comparado con el motor modular exacto
`front_a3.Orbifold` en front-b-11), en un levantamiento quiral de cada elemento:

| elemento | grupo gauge no abeliano | estados quirales netos por sector (θ⁰, ⅙, ⅓, ½) |
|---|---|---|
| E₈³(a) | SU(3)⁴ × SU(6) × SU(2)³ | 138, 81, **0**, 61 |
| E₈³(b) | SU(3)³ × SU(6)² | 180, 81, **0**, 109 |
| D₁₀E₇²(a) | SU(4) × SU(3)³ × SU(2)³ | 82, 81, 24, 61 |

**La pregunta de front-b-28** («¿da θ² los antitripletes?»): **en N(E₈³), no**. El sector ⅓ no
tiene ningún estado quiral neto. La anomalía de cada SU(3) se cancela entre el sector ⅙ y los
sectores sin torcer y ½. Ejemplo, el SU(3) que ve las 81 familias como 27 tripletes en E₈³(a):
27 tripletes del ⅙ contra 21 antitripletes del sector sin torcer y 6 del ½. En D₁₀E₇² el sector ⅓
sí aporta, pero de los dos lados (1 doblete de quarks y 2 antitripletes para un SU(3)).

**Un aviso sobre θ² y θ⁴.** El motor cuenta los estados de helicidad +½ del sector ⅓ en el
conjunto L* + 2V, que es el de θ⁴, no el de θ² (L* − 2V). Con la regla del §3, θᵏ prefiere la
clase k·g: θ (k = 1) y θ⁴ (4g = g) prefieren la misma; θ² y θ⁵ la opuesta, pero son los conjugados
CPT. Así que «θ² lleva la representación conjugada», que es cierto, **no** da antiquarks de la
misma helicidad: da las antipartículas. *(Argumento; además, en el sector ⅓ los estados sin masa
no son estados fundamentales y la regla no obliga.)*

## 6. R1534: tres familias netas en N(E₈³)(a)

**La idea: trinificación.** El bloque E₈ girado por 3A₂ deja tres SU(3) intactos: E₈ ⊃ SU(3)⁴, la
misma cadena que E₆ ⊃ SU(3)_C × SU(3)_L × SU(3)_R de los modelos de trinificación (Glashow; véase
Babu, He, Pakvasa, Phys. Rev. D 33 (1986) 763, de memoria, sin arXiv). Tomamos el color en uno de
ellos y el SU(2) débil dentro de otro (SU(3)_L ⊃ SU(2)_L × U(1)).

**El recuento** (`sm_table`, total de todos los sectores, por multipletes):

| | (3, 2) | (3, 1) | (3̄, 1) | (1, 2) |
|---|---|---|---|---|
| sector sin torcer | **3** | 3 | – | 9 |
| sector ⅙ | – | – | **9** | – |
| sectores ⅓ y ½ | – | – | – | – |
| total | 3 | 3 | 9 | 9 |

Las 6 elecciones ordenadas (color, SU(2)) dentro del bloque dan lo mismo.

**La hipercarga** (`hypercharge_search`). Buscamos Y = y·p, con y en L ⊗ ℝ perpendicular a las
raíces del color y del SU(2), tal que todo (3, 2) tenga Y = 1/6, todo (3, 1) Y ∈ {−1/3, 2/3}, todo
(3̄, 1) Y ∈ {−2/3, 1/3} y todo doblete sin color Y = ±1/2. Es un problema lineal con elecciones
discretas; lo recorre una búsqueda en profundidad que solo ramifica cuando sube el rango.

* Salen 15 hipercargas; **9 no tienen anomalía** (Tr Y, Tr Y³, SU(3)²·Y y SU(2)²·Y nulas sobre todo el
  espectro quiral neto, colores y singletes incluidos).
* Bajo las 9, el contenido **neto** es exactamente **Q = u^c = d^c = L = e^c = 3**: tres familias. Lo
  demás se empareja de forma vectorial: 3 D (−1/3) con 3 D^c (1/3), 3 pares de dobletes de tipo
  Higgs (±1/2) y pares de singletes.
* **Ninguna carga es fraccionaria exótica**: todas las Y son múltiplos de 1/6 con el patrón del
  Modelo Estándar; con k_Y = 11/3 todas cumplen |Y| ≤ 1.
* k_Y (la normalización 2|y|², que vale 5/3 en SU(5)) toma los valores **11/3, 17/3, 35/3**, tres
  hipercargas de cada uno.

**Lo comprobé en 7 levantamientos quirales** (1 en las pruebas rápidas, 6 más en la lenta): siempre
las mismas cifras.

**El SU(3) de los 27 tripletes no sirve de color.** Con él, el sector ⅙ da 3 (3, 2) y 21 (3, 1),
pero ninguna hipercarga encaja. La lectura buena pone los u^c y d^c en el sector ⅙ y los Q en el
sector sin torcer.

**Lo que falta, por orden.** (i) Romper SU(3)_L → SU(2)_L × U(1) (una línea de Wilson o un vev en
la dirección adecuada) y comprobar que el espectro quiral neto no cambia. (ii) Ver si el 3 neto
viene de D₁ = 3 (el 3 exacto) o es otra cosa: el sector ⅙ tiene 81 = 9 × 9 estados, y aquí solo
aporta 9 antitripletes. (iii) k_Y = 11/3 está lejos de 5/3; no es un límite experimental, pero
cambia la unificación.

## 7. R1535: con un SU(2) que ya es un factor

* **N(D₁₀E₇²)(a).** El grupo tiene tres factores A₁. Bajo el SU(3) del E₇ girado por 3A₂ y uno de
  esos A₁, hay **4 dobletes de quarks netos**: 3 del sector ⅙ y 1 del sector ⅓. Hay hipercargas sin
  anomalía con **4 familias netas exactas** (k_Y = 25/3). Con el SU(2) dentro de otro SU(3) salen
  3 familias (k_Y mínimo 14/3). *(Código, un levantamiento.)*
* **N(E₈³)(b).** El sector ⅙ son 9 bifundamentales (3̄, 3̄) de los dos SU(3) de los bloques A₂ + D₄:
  con el SU(2) dentro de uno de ellos, 9 dobletes de quarks. Es un patrón de trinificación con 9
  familias, y 27 antitripletes = 9 × 3 (u^c, d^c, D^c), como en un 27 de E₆. *(Código.)*

## 8. R1536: el cuadro grande, y la comparación con P*

**Una frase.** *El color del sector ⅙ es una clase ℤ₃ que el giro lleva consigo: θ la lleva con un
signo, su inverso con el otro, y por eso el sector ⅙ (y su conjugado) nunca tienen los dos lados; las
familias completas se arman con los sectores donde esa clase no actúa.*

* **Lado de la red (aquí).** La clase es g, el resto de realidad del giro en el conmutante del
  SU(3) (R1531). θ: g; θ⁻¹ (CPT): −g. Los antiquarks de la misma helicidad vienen del sector sin
  torcer y del ½ (R1533), y en E₈³(a) eso basta para 3 familias (R1534).
* **Lado de los módulos (front-b-28, P*).** La clase es el conmutador de Heisenberg B de los tres
  puntos fijos; en θ² es −B. Allí el 3 de H es un triplete gauge en θ y la conjugada en θ².

**¿Es el mismo mecanismo?** En parte. Los dos son una clase ℤ₃ que cambia de signo con θ → θ⁻¹ y
que impide los dos lados en un mismo sector. Pero en la red el SU(3) que ve el color es un factor
de L, no el SU(3) de familias de P*, y el sector ⅓ no aporta antiquarks (en E₈³ está vacío). Si el
3 de H fuera el color (la idea R1486), habría que mirar el sector θ⁴, no el θ², para los estados de
la misma helicidad (§5). *(Argumento físico; idea por comprobar.)*

## 9. Callejones y avisos tempranos

* **«El signo de ρ/h fija la orientación»:** no por sí solo. Cada ρ/h es real (w₀ ρ = −ρ). Lo que
  fija la orientación es la parte no real del giro vista desde el conmutante del SU(3) (R1531).
* **«El sector θ² da los antiquarks»** (front-b-28, R1486): en N(E₈³) el sector ⅓ no tiene estados
  quirales netos; en D₁₀E₇² da de los dos lados. Los antiquarks vienen de θ⁰ y θ³.
* **«El SU(3) de los 27 tripletes es el color»:** no admite hipercarga del Modelo Estándar con el
  SU(2) en el bloque 3A₂ (R1534).
* **Testigo de producto:** no siempre existe (§4). Las clases sí son gemelas siempre.
* **Primera versión del código:** el proyector sobre cada componente usaba QR sobre raíces
  dependientes y daba testigos de menos. Corregido con SVD (`_span_projector`).

## 10. Siguiente paso concreto

1. **Romper SU(3)_L en E₈³(a)** con una línea de Wilson de orden 2 o 3 compatible con el giro, y
   recalcular el espectro quiral neto: si quedan 3 familias netas con una de las 9 hipercargas, es el
   primer modelo de esta línea con el contenido quiral del Modelo Estándar.
2. **Demostrar la existencia del testigo** con isometrías que permutan componentes, y **g ≠ 0** a
   partir de la forma de 6A (la parte de orden 3 de V no es real en ningún conmutante de SU(3)).
3. **El contenido de los otros elementos con el 3 exacto** (D₄⁶, D₈³, A₇²D₅²) con SU(2) dentro de
   un SU(3): ¿aparece también la lectura de trinificación?

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8.
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple Lie
  group*, Amer. J. Math. 81 (1959) 973–1032 (ρ/h; w₀ρ = −ρ).
* F. Beye, T. Kobayashi, S. Kuwakino, *Gauge origin of discrete flavor symmetries in heterotic
  orbifolds*, arXiv:1406.4660 (la clase de Heisenberg de front-b-28).
* K. S. Babu, X.-G. He, S. Pakvasa, *Neutrino masses and proton decay modes in SU(3) × SU(3) × SU(3)
  trinification*, Phys. Rev. D 33 (1986) 763 (trinificación; de memoria, sin arXiv).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (los códigos de
  pegado).

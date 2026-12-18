# Frente A-29 · Nivel 3 con un 3-ciclo de bloques E₆: un GUT SU(6) × SU(2) con tres familias y su adjunta

Registros R2240–R2248 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a29.py`](../src/strings4d/front_a29.py) y un cambio pequeño en el
motor exacto [`src/strings4d/front_a3.py`](../src/strings4d/front_a3.py) (caracteres de elevación
opcionales, `Orbifold.lift_z`, vacío por defecto); pruebas:
[`tests/test_front_a29.py`](../tests/test_front_a29.py) (rápidas ≈ 1 min; `STRINGS4D_SLOW=1` añade el
motor exacto, ≈ 8 min); guion: [`scripts/front_a29_models.py`](../scripts/front_a29_models.py). Sin
Lean. Continúa front-a-25 (R2141: un 3-ciclo de bloques E₆ con c de forma 1⁴2² es la única órbita de
longitud 3 compatible con 6A; R2147: falta la mitad «familias» del camino GUT de nivel ≥ 2).

## Resumen en ocho frases

1. **El elemento existe y el tetracódigo fija los signos.** En N(E₆⁴) el 3-ciclo
   g = (x₁, x₂, x₃, x₄) ↦ (x₃u₃, x₁u₁, x₂u₂, x₄w₄) conserva la red solo con dos patrones de signos
   sobre el grupo de pegado ℤ₃: «interno» (c = u₁u₂u₃ en W(E₆), clase 2A₁, raíces fijas A₃) y
   «externo» (c = −w(4A₁), raíces fijas D₄). En ambos g tiene exactamente el espectro de 6A y fija
   el plano F en el cuarto bloque. *(Código: R2240.)*
2. **El color de nivel 3 sí está pegado.** La prueba de R2144 (que mató el intercambio de E₈) pasa
   en los dos casos: el vector (A₁ + 2A₂)/3 está en la proyección de la red invariante sobre el
   plano del color. Las cargas enteras no quedan excluidas. *(Código: R2241.)*
3. **Caso externo: F₄ a nivel 3, sin quiralidad.** Modular sin desplazamiento (cierre 10⁻¹²),
   N = 1, sin taquiones, grupo F₄,₃ × SU(3)₁ oculto, todo vectorial. F₄ no contiene SU(3) × SU(2)
   del mismo nivel (raíces largas a nivel 3, cortas a nivel 6): **callejón para el Modelo Estándar
   con niveles iguales**. *(Código + argumento: R2242.)*
4. **Caso interno: la elevación tiene orden 12 y se arregla.** p·g³p es impar para algunos
   vectores (obstrucción de Lepowsky), así que la elevación estándar de g tiene orden 12. Calculé la
   elevación exacta con un cociclo explícito (caracteres en las redes fijas de g² y g⁶) y la
   compensé con un desplazamiento h = λ′/12 + μ/6. De las 6⁶ = 46 656 clases de μ, 11 664 cumplen el
   ajuste de nivel; las probadas cierran con defecto 0. *(Código: R2243.)*
5. **El modelo interno: SU(6) × SU(2) a nivel 3, N = 1, sin taquiones, quiral.** El álgebra
   visible es la parte de E₆ fija por la involución interna (dimensión 38, rango 6: 4 direcciones
   de Cartan en la red invariante y 2 «neutras»), es decir **SU(6)₃ × SU(2)₃**, más U(1)⁴ ocultas
   (una anómala, tipo Green–Schwarz; las anomalías visibles se cancelan). *(Código, motor exacto:
   R2244.)*
6. **Tres familias netas.** Leyendo los pesos restringidos contra el 27 de E₆: sector g²:
   3 × 15̄; sector g⁴: 3 × (6̄, 2); sector g⁵: 12 × 6 (el resto: singletes y dobletes/cuartetos del
   SU(2) extra, neutros para el Modelo Estándar). La anomalía cúbica de SU(6) da
   −6 − 6 + 12 = 0. Bajo SU(5) ⊂ SU(6): 3 × 10̄ y 12 − 3 − 6 = 3 × 5 netos, es decir **tres familias
   10 + 5̄** (en la convención de helicidad opuesta). *(Código, motor exacto: R2245.)*
7. **La adjunta está ahí.** En el sector sin torcer, en el plano cuyo autovalor izquierdo es una
   raíz cúbica de la unidad, hay exactamente 38 estados quirales con cargas de raíz o neutras: una
   copia completa de (35, 1) + (1, 3). Es el autoespacio ω del 3-ciclo sobre E₆ ⊕ E₆ ⊕ E₆, que es
   isomorfo al álgebra fija misma. Así **SU(5)₃ ⊂ SU(6)₃ se puede romper al Modelo Estándar en
   teoría de campos**, con k_Y/k₂ = 5/3 exacto y cargas enteras (todo estado está en una
   representación de SU(6)). *(Código + teoría de grupos: R2246.)*
8. **Robustez y precio.** En un muestreo de 20 desplazamientos válidos, 18 dan exactamente este
   modelo y 2 uno vectorial (con el oculto agrandado). A un lazo, 5/3 unifica como el MSSM
   (2·10¹⁶ GeV, α_U⁻¹ ≈ 24.3) y nivel 3 da g_cuerda ≈ 1.25 (M_cuerda ≈ 6.6·10¹⁷ GeV de
   Kaplunovsky). *(Código: R2247; un lazo: R2248.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2240 | 3-ciclo de E₆ en N(E₆⁴): dos patrones de signos (interno 2A₁, externo −4A₁), espectro 6A, F fijo | código |
| R2241 | El color de nivel 3 está pegado en los dos casos (prueba de R2144 superada) | código |
| R2242 | Externo: F₄,₃ × SU(3)₁, N = 1, sin taquiones, vectorial; F₄ no da SU(3) × SU(2) del mismo nivel | código (motor exacto) + argumento |
| R2243 | Interno: obstrucción de Lepowsky (orden 12), caracteres exactos de la elevación, h = λ′/12 + μ/6; 11 664 / 46 656 clases ajustan nivel | código |
| R2244 | Modelo interno (μ = (0,1,0,0,1,0)): cierre 0, N = 1, sin taquiones, SU(6)₃ × SU(2)₃ × U(1)⁴, anomalías visibles nulas | código (motor exacto) |
| R2245 | Espectro quiral neto 3·15̄ + 3·(6̄,2) + 12·6 (+ singletes del MS): tres familias netas de SU(5) | código (motor exacto) + lectura por pesos |
| R2246 | Adjunta quiral (35,1) + (1,3) en el sector sin torcer: ruptura SU(5)₃ → MS en teoría de campos con 5/3 y cargas enteras | código + teoría de grupos |
| R2247 | Muestreo: 18/20 desplazamientos dan este modelo, 2/20 uno vectorial | código (motor exacto) |
| R2248 | Cuadro grande: el camino GUT de nivel 3 con adjunta y tres familias está abierto en N(E₆⁴)/6A | argumento físico |

## 1. Lo básico

* **El marco** es el de front-a-25: N es una red de Niemeier, F = A₂(2) es el plano que se pega a
  los modos derechos (espacio-tiempo y Z6-II), y el giro izquierdo g conserva N y fija F punto a
  punto. N(E₆⁴) son cuatro copias de E₆ pegadas por el **tetracódigo** (un código de longitud 4 sobre
  los enteros módulo 3, con 9 palabras). El grupo de pegado de cada E₆ es ℤ₃ (el 27 tiene «trialidad»
  1, el 27̄ trialidad 2).
* **Nivel por órbita.** Si g mueve los bloques 1 → 2 → 3 → 1, las corrientes de los tres bloques
  sobreviven solo en combinaciones simétricas: un grupo diagonal de **nivel 3** (tres copias sumadas).
  La «aplicación de vuelta» c = u₁u₂u₃ decide qué parte de E₆ sobrevive: la parte fija por c.
* **La forma 6A** (R2141): con un 3-ciclo, P_c(x³) debe encajar en (x − 1)²(x² − 1)²(x³ − 1)²(x⁶ − 1)²,
  lo que obliga a c con polinomio (x − 1)⁴(x + 1)² («forma 1⁴2²»: cuatro direcciones fijas y dos
  invertidas) y a w₄ igual en el cuarto bloque.

## 2. R2240: los dos elementos

Una isometría u_i de E₆ actúa sobre el pegado ℤ₃ por ε_i = ±1 (+1 para el grupo de Weyl, −1 para su
producto por −1). El 3-ciclo con signos ε conserva el tetracódigo solo para
ε = (1, −1, −1, 1) y ε = (−1, 1, 1, −1) (`glue_signs`). El signo de c es ε₁ε₂ε₃:

* **interno** (+1): c en W(E₆) con polinomio 1⁴2²: 270 elementos, una clase (2A₁: producto de dos
  reflexiones en raíces ortogonales); raíces fijas A₃ (12);
* **externo** (−1): c = −w con w de clase 4A₁: 45 elementos; raíces fijas D₄ (24).

Construcción (`cycle_element`): u₁ = ε₁, u₂ = ε₂, u₃ = ε₁ε₂c, y w₄ el primer elemento de forma 1⁴2²
con signo ε₄ cuya red fija contiene un A₂(2) (que es F). Comprobado: polinomio de 6A, ángulos
izquierdos = los de 6A, g⁶ = 1, F fijo.

## 3. R2241: el color está pegado

Color = un A₂ de raíces fijas por c, puesto en la diagonal (a, a u₁, a u₁u₂, 0). Como en R2144, se
proyecta la red invariante I sobre el plano del color. Resultado (todos los pares de raíces de
color posibles): **no** es un sumando ortogonal y **(A₁ + 2A₂)/3 está en la proyección** (índice
1/9), en los dos casos. Es lo contrario que en el intercambio de E₈ (R2144): aquí las palabras
del tetracódigo pegan el color con el resto. Redes invariantes: interno det 432 (A₁ ⊕ A₁ oculto ⊕
una red de rango 4 de la órbita), externo det 972 (A₂ oculto ⊕ D₄(3)).

## 4. R2242: el caso externo es F₄ a nivel 3

Motor exacto, sin desplazamiento: cierre 1.4·10⁻¹², N = 1, 0 taquiones, 60 bosones gauge: 24 de norma
2/3 (raíces largas de F₄ a nivel 3), 24 de norma 1/3 (cortas), 6 de norma 2 (SU(3)₁ oculto) y 6 de
Cartan; todo vectorial. F₄ tiene solo representaciones reales, así que la quiralidad necesitaría un
desplazamiento. Pero hay una razón más dura para dejarlo: dentro de F₄ un A₂ y un A₁ ortogonales
nunca son ambos largos ni ambos cortos (en D₄ no hay ninguna raíz ortogonal a un A₂), así que el
color y el SU(2) tendrían niveles 3 y 6; con niveles distintos los acoplamientos no encajan (front-a-27).
**Callejón para niveles iguales.** *(Código + argumento.)*

## 5. R2243: la elevación de orden 12 y cómo se compensa

**El problema.** Para un giro θ de orden par N, la elevación estándar a los estados de red e^p
tiene orden N solo si p·θ^{N/2}p es par para todo p (Lepowsky). En el caso interno, p·g³p es impar
para algunos p: g³ actúa en cada bloque como c = s_α s_β y x·cx = |x|² − (x·α)² − (x·β)², impar si
x·α + x·β es impar. Sin arreglo el motor da cierre 31.

**El cálculo exacto.** Con un cociclo explícito ε(a, b) = (−1)^{aEb} (E = triángulo superior de la
Gram, diagonal G_ii/2), la elevación ĝe^a = η(a)e^{ga} exige q(a + b) − q(a) − q(b) = aDb (mod 2)
con D = AEAᵀ + E; q queda fijado por q = 0 en I (elevación estándar). Entonces ĝ^d e^p =
(−1)^{s_d(p)} e^p en la red fija de g^d, con s_d(p) = Σ_{j<d} q(pA^j) (`lift_characters`). Resultado:
s₁ = s₃ = 0, s₂ ≠ 0 y s₆ = p·g³p (la comprobación de Lepowsky, exacta). El motor admite ahora estos
caracteres (`Orbifold.lift_z`).

**El arreglo.** Un desplazamiento h con e^{2πi·6p·h}(−1)^{p·g³p} = 1 para todo p: 6h ≡ λ′/2 (mód I),
con λ′ ∈ I el único vector (mód 2I) con λ′·p ≡ p·g³p (`lift_obstruction`). Así h = λ′/12 + μ/6, μ ∈ I.

**Ajuste de nivel.** En el sector g^d los momentos están en Λ_d* + ν_d, ν_d = d·h + κ_d (κ_d el
carácter). La invariancia bajo T^{6/d} pide (6/d)(γ²/2 + γ·ν_d) ∈ ℤ para todo γ ∈ Λ_d* (parte lineal:
se cumple para las 46 656 clases) y (6/d)ν_d²/2 ∈ ℤ (parte de vacío: 11 664 clases, la cuarta parte)
(`level_matching_scan`). Comprobado en el motor: las clases que fallan dan cierre ≠ 0; las que pasan,
cierre 0.

## 6. R2244–R2246: el modelo interno

μ = (0, 1, 0, 0, 1, 0) (coordenadas en la base reducida de I):

| magnitud | valor |
|---|---|
| cierre modular (36 pares) | 0 (< 10⁻⁹) |
| supersimetría | N = 1 |
| taquiones | 0 |
| bosones gauge | 42: 6 de Cartan, 4 neutros con p_L²/2 = 1, 16 de norma ½, 4 de norma ⅔, 12 de norma ⅓ |
| fermiones (total, netos quirales) por sector θ⁰ … θ⁵ | (175, 1), (0, 0), (45, 45), (40, 8), (36, 36), (72, 72) |

**El grupo.** Los 4 neutros son las órbitas {±α}, {±β} de las raíces que c invierte (dos en la
órbita, dos en el bloque 4): combinaciones tipo cos(α·X) que conmutan con I. En la parte visible:
32 raíces + 4 + 2 Cartan = 38, rango 6. Un álgebra fija por un automorfismo interno de E₆ es una
subálgebra regular (de lazo simple) de rango 6; con 32 raíces solo puede ser **A₅ + A₁ = SU(6) × SU(2)**.
Nivel 3 (índice de inmersión 1). El oculto: U(1)⁴. Anomalías (tensores cúbicos y lineales de todas
las U(1) de I): solo la dirección oculta b₀ es anómala (traza −24), las visibles se cancelan.

**Las familias (R2245).** El 27 de E₆ se parte como (15, 1) + (6̄, 2). Sus pesos restringidos a la
parte de Cartan que ve I se calculan directamente (`restricted_27`). Comparación exacta
(`family_reading`):

* sector θ⁴: 3 copias de una unidad de 12 pesos contenida en el 27 → **(6̄, 2)**;
* sector θ²: 3 copias de una unidad de 15 pesos igual al conjugado de (27 menos esa unidad) → **15̄**;
* sector θ⁵: 12 copias de una unidad de 6 pesos = (subconjunto del 27̄) + (peso de doblete) → **6**
  (la parte de (6, 2) ⊂ 27̄ desplazada por medio peso de SU(2));
* sector θ³: dobletes y cuartetos del SU(2) extra con cargas ocultas; θ⁰: un singlete.

Anomalía cúbica de SU(6) (A(6) = 1, A(15) = 2): 3·(−2) + 6·(−1) + 12·(+1) = **0** (comprobación
independiente de la lectura). Bajo SU(5) × U(1) ⊂ SU(6): 15̄ = 10̄ + 5̄, 6̄ = 5̄ + 1, 6 = 5 + 1, así que
el contenido neto es **3 × 10̄ y 12 − 3 − 6 = 3 × 5**: tres familias (10 + 5̄ en helicidad −½). Los
nueve pares 5 + 5̄ restantes son vectoriales bajo SU(5) (no bajo SU(6) × SU(2)).

**La adjunta (R2246).** En el sector sin torcer, el plano 2 (r = (½, −½, ½, −½)) contiene 32 estados
con carga de raíz y 6 neutros: 38 = dim (35, 1) + (1, 3). La razón: el autoespacio σ = ω de la
permutación cíclica σ de E₆ ⊕ E₆ ⊕ E₆ (con σ³ = ĉ) es {x : ĉx = ω³x = x} ≅ e₆^ĉ, el álgebra fija misma.
Los otros dos planos tienen 28 estados con carga de raíz y 4 u 8 neutros: no son una adjunta completa (lectura detallada pendiente).

**Hipercarga.** Y dentro de SU(5) ⊂ SU(6): k_Y = (5/3)·3 = 5, k₂ = k₃ = 3, k_Y/k₂ = 5/3. Como el
grupo del Modelo Estándar dentro de SU(5) es (SU(3) × SU(2) × U(1))/ℤ₆ y todo estado de la cuerda
(masivo o no) está en una representación de SU(6) × SU(2) × U(1)⁴, **los estados sin color tienen
carga entera**. Es exactamente R2143 + R2147: a nivel de cuerda 5/3 es un GUT sin romper (aquí
SU(6)); la adjunta permite romperlo con un vev ⟨35⟩ ∝ diag(2, 2, 2, −3, −3, 0) (queda
SU(3) × SU(2) × U(1)_Y × U(1)′; U(1)′ y SU(2)′ se rompen con vevs de singletes/dobletes).

## 7. R2247–R2248: muestreo, acoplamientos y cuadro grande

**Muestreo** (orden aleatorio fijo, semilla 7): de 20 clases μ que ajustan nivel, 18 dan exactamente
la tabla de arriba (42 bosones, mismos números quirales) y 2 dan un modelo vectorial con 50 bosones
(el mismo SU(6) × SU(2) visible y 8 raíces ocultas de norma 1). No se ha hecho la reducción por
simetrías, pero el modelo de tres familias es el genérico.

**Un lazo** (`front_a25.y2_meeting_scale`, R2024): con 5/3 las rectas de g_Y y g₂ se cortan a
2.0·10¹⁶ GeV con el contenido del MSSM (1.0·10¹³ con el del SM), con α_U⁻¹ ≈ 24.3. A nivel 3,
α_cuerda = 3α_U: g_cuerda ≈ 1.25 y M_cuerda ≈ 6.6·10¹⁷ GeV (Kaplunovsky), frente a 0.72 y 3.8·10¹⁷ a
nivel 1. El desfase de escala (factor ≈ 30) es el habitual de la cuerda heterótica, algo mayor.
*(Código, un lazo.)*

**Cuadro grande (R2248).** Front-a-25 dejó el camino «GUT de nivel ≥ 2 roto por la adjunta» con
una mitad hecha (la adjunta) y otra pendiente (las familias). En N(E₆⁴) con un 3-ciclo de forma 6A
las dos mitades aparecen juntas, en un modelo modular exacto, N = 1, sin taquiones, con el color
pegado: **SU(6)₃ × SU(2)₃ con tres familias netas de SU(5) y una adjunta quiral**. Por tanto el
camino de nivel 3 **no está cerrado** en el marco Niemeier/6A; el de nivel 2 sigue cerrado en
N(E₈³) por la forma 6A (R2144). *(Argumento físico sobre resultados de código.)*

## 8. Lo que no se ha hecho y el siguiente paso

* **Planitud D y F** de la ruptura SU(6) × SU(2) × U(1)⁴ → MS: el vev de la adjunta necesita un
  superpotencial (Tr Σ², Tr Σ³) que no se ha calculado; la U(1) anómala necesita un vev que cancele
  su término de Fayet–Iliopoulos.
* **Yukawas y Higgs**: 10·10·5_H y 10·5̄·5̄_H; los candidatos a Higgs son los pares 5 + 5̄ de los
  sectores θ⁴/θ⁵; separación doblete–triplete sin estudiar.
* **Los nueve pares 5 + 5̄ extra** y los dobletes/cuartetos de SU(2)′: masas por vevs (pregunta
  abierta, no un defecto).
* **Censo completo** de las 11 664 clases módulo simetrías, y los otros w₄ y planos F.
* **Siguiente paso más prometedor**: el filtro de ruptura de front-a-20 (vevs singletes del MS,
  D-plano con FI, F cúbico) adaptado al GUT: buscar un vev de (35, 1) + singletes que deje
  exactamente el Modelo Estándar con D y F planos.
* Referencias: elevaciones de automorfismos de redes, Lepowsky, Proc. Natl. Acad. Sci. 82 (1985)
  8295 (de memoria); modelos de nivel 3 por automorfismo exterior ℤ₃, Kakushadze y Tye,
  Phys. Rev. Lett. 77 (1996) 2612 (de memoria, sin arXiv comprobado).

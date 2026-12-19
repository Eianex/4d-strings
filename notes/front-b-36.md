# Frente B-36 · Z6-II da exactamente D₁ familias netas en cualquier red: la escalera de normas

Registros R1800–R1804 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b36.py`](../src/strings4d/front_b36.py); pruebas:
[`tests/test_front_b36.py`](../tests/test_front_b36.py) (unos 3 min: los lemas en segundos, el
motor exacto en tres modelos). Sin Lean. Continúa [front-b-35.md](front-b-35.md) (R1760–R1764) y
[front-b-29.md](front-b-29.md) (R1490–R1494).

## La idea en cinco frases

1. **En Z6-II cada potencia propia del giro fija un plano.** g² fija el plano ½ (2 · ½ = 1) y g³ fija
   el plano ⅓ (3 · ⅓ = 1). Por eso, en todos los sectores, una órbita de momentos de longitud mayor
   que 1 da materia vectorial: las dos helicidades salen con la misma fase. La quiralidad solo puede
   venir de momentos fijos por g. *(Papel + código.)*
2. **Los momentos fijos por g son la carga.** El giro derecho no fija ningún vector, así que un momento
   fijo por g es puramente izquierdo y vive en I ⊗ ℝ: su carga U(1)⁶ es el propio momento.
3. **La escalera de normas.** Sin masa, la norma de ese momento la fija el sector: p² = −2E_k − 2N,
   con E_k la energía del vacío izquierdo de 6A. Sale p² = 2, ⅓, ⅔, 1 en los sectores 0, ±1, ±2, 3.
   **La norma de familia, ⅓, solo cabe en el sector ⅙.** *(Papel; el motor lo confirma.)*
4. **Teorema (R1802).** Para cualquier red, cualquier isometría con forma 6A, cualquier plano y
   cualquier desplazamiento con ajuste de niveles, Z6-II da por carga de familia exactamente D₁
   si h tiene orden 3 o 6 módulo I*, y 0 si no. Sin clases 2-ádicas ni 3-ádicas: no hacen falta.
5. **La equivalencia (R1804).** Con D₁ = 3: «las familias netas son los 3 puntos fijos del plano ⅓»
   ⇔ Z6-II ⇔ plano sin raíces. Sin D₁ = 3 la equivalencia es falsa: Z6-I con desplazamientos de
   orden 6 también da D₁ (por ejemplo +6 o +12).

| Registro | Contenido | Confianza |
|---|---|---|
| R1800 | Z6-II: g² y g³ fijan un plano, toda órbita no fija es vectorial; en Z6-I g² no fija nada | papel + código |
| R1801 | escalera de normas de 6A: cargas quirales de norma 2, ⅓, ⅔, 1 en los sectores 0, ±1, ±2, 3 | papel + código |
| R1802 | teorema: Z6-II da neto D₁ (orden 3 o 6) o 0, para cualquier red; motor en tres modelos | papel (general) + código |
| R1803 | cota gauge: un bosón de carga c actúa sobre familias solo si c² < 4/3; en N(D₄⁶) las familias son singletes de SU(3)³ | papel + código |
| R1804 | equivalencia con D₁ = 3: neto = 3 puntos fijos ⇔ Z6-II ⇔ plano sin raíces | papel + código |

## 1. Lo básico

El escenario es el de los frentes anteriores. La cuerda es heterótica: a la izquierda hay una red
par autodual N de dimensión 24 con un giro w de forma 6A (ciclos 1²2²3²6²); a la derecha, 6
direcciones internas con un giro θ de orden 6 sin vectores fijos. Hay dos giros posibles con un
plano ⅓ (R1505):

* **Z6-I**, ángulos (⅙, ⅙, ⅓);
* **Z6-II**, ángulos (⅙, ⅓, ½).

g = (w, θ) actúa sobre la red Γ de signatura (22, 6). I = Γ^g es la parte fija: rango 6, puramente
izquierda. Las cargas U(1)⁶ de un estado son la proyección de su momento sobre I ⊗ ℝ.

**Las familias.** En el sector ⅙ (θ¹) los momentos están en I* + h, con h el desplazamiento. Un
estado sin masa tiene p² = ⅓ (el vacío izquierdo es −⅙ y p²/2 = ⅙). Hay D₁ copias de cada uno (los
puntos fijos) y una sola helicidad. Una **carga de familia** es un q ∈ I* + h con q² = ⅓.

**El índice neto** de una carga q es el número de fermiones zurdos menos diestros con esa carga,
sumado sobre todos los sectores. La pregunta es si algún otro sector (0, θ², θ³) lo cambia.

## 2. R1800: en Z6-II solo cuentan los momentos fijos

g mueve los momentos de cada sector en órbitas. Si una órbita tiene longitud d > 1, su estabilizador
es g^d con d ∈ {2, 3} (o el trivial), y el proyector deja, de esa órbita, los estados de una fibra
invariantes por g^d. Esa fibra lleva los estados derechos sin masa del sector.

**El lema.** Sobre un estado derecho con momento H r, g^d actúa con la fase exp(2πi d r·v), donde v es
el vector del giro (por un factor que no depende de la helicidad). Si g^d fija un plano j (d·v_j
entero), la aplicación que cambia el signo de la helicidad r₀ y de r_j es una biyección entre los
estados sin masa que conserva la fase. Así, para cada fase, hay tantos estados de una helicidad como de
la otra: **la órbita da pares vectoriales**.

* Z6-II, v = (⅙, ⅓, −½): 2v = (⅓, ⅔, −1) fija el tercer plano, 3v = (½, 1, −3/2) fija el segundo.
  **Toda órbita no fija es vectorial, en todos los sectores.**
* Z6-I, v = (⅙, ⅙, −⅓): 2v = (⅓, ⅓, −⅔) no fija ningún plano. Las órbitas de longitud 2 pueden ser
  quirales en los sectores 0, 2 y 4. Ahí están los −q ± y del sector θ² que dan el −9 de R1763.

*(Código: `chiral_stabilisers` recorre los 6 sectores y los estabilizadores posibles; da [] para Z6-II
y [(0, 2), (2, 2), (4, 2)] para Z6-I.)*

## 3. R1801: la escalera de normas

Un momento fijo por g está en el espacio fijo de g, que es I ⊗ ℝ (θ no fija nada). Entonces **su carga
es su momento**. La condición de masa nula del lado izquierdo es

  p²/2 + N + E_k = 0,

con E_k la energía del vacío del giro w^k sobre 24 bosones y N la energía de los osciladores. Para la
forma 6A: E₀ = −1, E₁ = −⅙, E₂ = −⅓, E₃ = −½ (R1120). Los osciladores de w^k tienen modos múltiplos de
1/orden(w^k): 1, ⅙, ⅓, ½. Así p² solo puede valer:

| sector k | −2E_k | modos | p² posibles (p ≠ 0) |
|---|---|---|---|
| 0 | 2 | enteros | 2 |
| ±1 | ⅓ | ⅙ | **⅓** |
| ±2 | ⅔ | ⅓ | ⅔ |
| 3 | 1 | ½ | 1 |

Es decir, p² = 2 · (1, ⅙, ⅓, ½): las mismas fracciones ⅙, ⅓, ½ del giro. La norma ⅓ de las familias
**solo cabe en los sectores ±1**.

## 4. R1802: el teorema

Juntando §2 y §3, en Z6-II un fermión quiral de carga q (q² = ⅓) solo puede venir de los sectores 1 y
5. El sector 1 da D₁ zurdos de carga q si q ∈ C (C = cargas de norma ⅓ en I* + h); el sector 5 da los
conjugados. Así

  **neto(q) = D₁ · ([q ∈ C] − [−q ∈ C]).**

−q está en I* − h, que es el mismo coset que I* + h si y solo si 2h ∈ I*. Por tanto:

* **h de orden 1 o 2 módulo I*:** el coset es vectorial, neto 0;
* **h de orden 3 o 6:** neto **exactamente D₁** para cada carga de familia.

No hace falta saber nada de N, del plano ni de las clases 2-ádicas o 3-ádicas de las redes propias de
w. Las hipótesis son las estándar: el modelo es consistente (Γ par autodual y preservada, ajuste de
niveles), y g^d actúa sobre la parte derecha por exp(2πi d r·v) por un factor ciego a la helicidad (en
particular g^k actúa trivialmente sobre los estados con ajuste de niveles de su propio sector, Vafa).

**Comprobación con el motor exacto** (front_a3, sin ninguna hipótesis sobre los sectores):

| modelo | sector 0 | (1, 5) | (2, 4) | 3 |
|---|---|---|---|---|
| Z6-II, N(D₄⁶), plano sin raíces, D₁ = 3 | — | ⅓ | — | 1 |
| Z6-II, N(E₆⁴) elemento VI, K = A₂, D₁ = 6 | 2 | ⅓ | ⅔ | 1 |
| Z6-I, el mismo elemento | 2 **y 1** | ⅓ | ⅔ **y ⅓** | 1 |

(normas de las cargas con índice neto no nulo en cada par de sectores). Z6-II sigue la escalera; Z6-I
la rompe exactamente donde g² no fija plano: carga de norma 1 en el sector 0 y de norma ⅓ en θ².
Además, en N(D₄⁶) (8 cosets), N(E₆⁴) VI y N(D₁₆E₈) sobre A₁ ⊕ ⟨6⟩ (24 cosets), los cosets quirales
son exactamente los de h de orden 3 o 6 *(código)*.

Esto cierra lo que front-b-35 dejaba abierto: la recíproca «Z6-II ⇒ neto = D₁» ya no está comprobada
solo en tres tipos de plano, es general.

## 5. R1804: la equivalencia, con sus hipótesis

> **Para una cuerda heterótica con giro izquierdo de forma 6A y giro derecho de orden 6 con un plano ⅓
> (Z6-I o Z6-II), en una red par autodual de rango 24 cualquiera, consistente (H1, ajuste de niveles), y
> con D₁ = 3: las familias netas son exactamente los 3 puntos fijos del plano ⅓, sin parejas en otros
> sectores, si y solo si el giro es Z6-II; y eso equivale a un plano del espacio-tiempo sin raíces.**

* ⇐: R1802 (neto = D₁ = 3 en todo coset quiral, y ningún otro sector lleva fermiones quirales de
  norma ⅓).
* ⇒: R1763 (Z6-I con D₁ = 3 da −6 en todo coset quiral).
* Z6-II con D₁ = 3 ⇔ plano sin raíces: R1490 + R1441.

**Sin D₁ = 3 es falsa.** Z6-I con desplazamiento de orden 6 también da neto D₁ (R1762): en el censo,
11 824 cosets con D₁ = 6 dan +6 y 5184 con D₁ = 12 dan +12. Lo que distingue a Z6-II para cualquier D₁
es más fuerte: **la escalera de normas vale para todo desplazamiento**, mientras que en Z6-I falla en
cuanto el sector θ² tiene vectores y de norma ⅓ en la clase adecuada (k ≥ 1).

## 6. R1803: ¿y el grupo gauge?

**La cota.** Un bosón gauge sin masa de carga c lleva una familia q a otro estado q + c del mismo
sector. Para que sea otra familia hace falta (q + c)² = ⅓, es decir q·c = −c²/2. Por Cauchy–Schwarz,
|q·c| ≤ √(c²/3), así que **c² ≤ 4/3**, con igualdad solo si c = −2q. Pero −2q lleva q a −q, que está en
I* − h, otro coset (en un coset quiral). Así:

* **un bosón gauge solo puede actuar sobre las familias si su carga U(1)⁶ tiene c² < 4/3**;
* las raíces con su Cartan dentro de I (c² = 2) nunca actúan: es el no-go R1285 (hipótesis H2) visto
  desde la escalera.

**N(D₄⁶), plano sin raíces, D₁ = 3.** El motor da 6 + 16 bosones neutros (rango 22) y 18 cargados,
todos con c² = 4/3: el grupo es SU(3)³ × U(1)¹⁶ (como R1507). Las 27 cargas de familia son
**singletes**: ninguna raíz lleva una familia a otra *(código)*. Justo en el borde de la cota.

**Respuesta honesta a la pregunta.** SU(3)³ contiene SU(3) × SU(2) × U(1) como subgrupo (es el patrón
de «trinificación»), así que en ese sentido sí existe un modelo con plano sin raíces cuyo grupo gauge
contiene SU(3) × SU(2). Pero **las familias no lo ven**: en este modelo son singletes. Para que el
Modelo Estándar actúe sobre las familias hace falta un modelo con raíces de carga c² < 4/3 (por
ejemplo ⅔ o 1). Leech no tiene raíces (solo U(1)⁶). No he buscado otros modelos con plano sin raíces:
eso queda abierto.

## Callejones sin salida (aviso temprano)

* **Las clases 2-ádicas y 3-ádicas no hacen falta para la recíproca.** Empecé por el camino de
  front-b-35 (orden de h, clases de J y U), pero la recíproca no depende de la red: la decide el lado
  derecho (qué potencias fijan un plano) y la escalera de normas. La aritmética de las redes solo
  importa en Z6-I, donde g² no fija plano.
* **«Neto = D₁ ⇒ Z6-II» sin D₁ = 3 es falso** (Z6-I con orden 6). No hay equivalencia general en D₁.

## Qué queda abierto

* ¿Hay un modelo con plano sin raíces y D₁ = 3 con raíces de carga c² < 4/3, de modo que las familias
  lleven carga no abeliana? En N(D₄⁶) (un elemento, un levantamiento) todas tienen c² = 4/3.
* El lema de §2 supone que g^d actúa sobre la parte derecha por exp(2πi d r·v) por un factor ciego a la
  helicidad. Es la convención del motor (y de Vafa); el motor lo confirma en los tres modelos.

## Siguiente paso más prometedor

**Buscar raíces cortas.** La cota c² < 4/3 dice exactamente qué tiene que tener un modelo para que las
familias sientan un grupo no abeliano. c² = (1/6) Σ_j α·w^j α para una raíz α de N ⊥ F. Recorrer los
elementos 6A con un plano A₂(2) sin raíces (en N(D₄⁶) y en las demás redes de Niemeier que los tengan)
y ver si alguna raíz da c² < 4/3 con la fase adecuada es una cuenta pequeña de redes, no de modelos.

## Referencias

* L. J. Dixon, J. A. Harvey, C. Vafa, E. Witten, *Strings on orbifolds II*, Nucl. Phys. B 274 (1986)
  285, doi:10.1016/0550-3213(86)90287-7 (sectores con toro fijo: materia vectorial).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592,
  doi:10.1016/0550-3213(86)90379-2.
* Notas previas: front-b-35, front-b-29, front-b-25, front-b-22, front-a-7.

# Frente B-44 · ¿De dónde saldrían los antiquarks? El sector θ² y el truco θ³_L en el modelo de color

Registros R2120–R2127 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b44.py`](../src/strings4d/front_b44.py); pruebas:
[`tests/test_front_b44.py`](../tests/test_front_b44.py) (las rápidas, menos de un minuto; las lentas,
`STRINGS4D_SLOW=1`); barridos: [`scripts/front_b44_scan.py`](../scripts/front_b44_scan.py) →
`tests/data/front_b44_scan.json` (unas horas con una CPU). Sin Lean. Continúa
[front-b-42](front-b-42.md) (R2040–R2045, el candado de la trialidad) y usa el truco de
front-b-33/34 (R1730–R1747: un segundo generador k = θ³ que solo actúa a la izquierda).

## La pregunta

Front-b-42 dejó una condición clara: en los modelos «familias = puntos fijos» con color en una línea,
las familias son siempre tripletes de color, y los antiquarks u^c, d^c del Modelo Estándar (antitripletes
zurdos) solo pueden venir del sector θ² (o de su conjugado θ⁴). Esta sesión hace las tres cuentas que
deciden si eso puede pasar:

1. el barrido de la quiralidad neta de θ²/θ⁴ en los 12 planos de R1982 y los 10 de R2040, en todos sus
   cosets quirales;
2. el truco de front-b-33/34 en el modelo de color con D₁ = 3: añadir k = θ³_L y mirar si θ²k da
   antitripletes quirales;
3. la conclusión: ¿cabe una familia completa (Q, u^c, d^c, L, e^c) con la quiralidad correcta?

## La respuesta en seis frases

1. **Barrido (R2120).** En los 12 planos con D₁ = 3 (96 cosets) θ² y θ⁴ **no tienen ningún estado sin
   masa**. En los 9 planos del elemento 1·2·3 con D₁ = 6 (216 cosets) θ² sí es quiral, pero
   **todas** sus cargas netas son esquinas de sextete de color, nunca antitripletes. El plano con
   D₁ = 12 (80 cosets) no tiene color de línea; en 8 cosets aparece otro SU(3), de índice 3, con
   tripletes y antitripletes en la misma quiralidad (una pista abierta, fuera de esta clase).
2. **El candado vale para el grupo grande (R2121).** Con G = ⟨θ⟩ × ⟨k⟩ y k de orden 2, la trialidad
   de color es un homomorfismo G → ℤ₃, así que k no aporta nada: el sector θʲkˡ tiene trialidad j·t₁.
   Como k no toca los movimientos a la derecha, θʲkˡ tiene las helicidades de θʲ. Los antitripletes
   zurdos solo pueden estar en **θ² y θ²k**.
3. **Una cota de normas (R2122).** θ²k gira la izquierda con w⁵, que tiene la misma energía de vacío
   que w: sus cargas sin masa tienen norma exactamente ⅓, y las de norma ⅓ de la clase de trialidad 2
   son exactamente las 27 cargas −S27, conjugadas de las familias. Un u^c necesita norma ≥ ⅔.
4. **El motor (R2123).** El orbifold cíclico ⟨θ²k⟩ sale consistente (enteros, sin taquiones, sin
   anomalías, con SU(3) × SU(3)). θ² dentro de G es vacío (ya lo era en ⟨θ⟩). θ²k tiene **9 cargas**
   con 3 copias cada una y las dos helicidades (en 48 de los 96 cosets; en los otros 48 está vacío):
   exactamente −(u_c + u_C + u_ab^{b₀}), es decir, **una sola rebanada abeliana** de familias
   conjugadas, un (3̄, 3̄) de SU(3) × SU(3). El sector θk de ⟨θk⟩ está vacío.
5. **La obstrucción (R2124, R2125).** Todo antitriplete zurdo de G está en esa rebanada. Para cualquier
   hipercarga que conmute con SU(3)_c × SU(2)_L, los singletes de SU(2)_L de la rebanada tienen **todos
   la misma Y**. u^c (Y = −⅔) y d^c (Y = +⅓) tienen Y distintas: **no pueden estar los dos.** No
   depende de las fases de Bakalov–Kac ni de la torsión discreta.
6. **Veredicto (R2126, R2127).** En esta clase (modelo de color D₁ = 3 de N(D₄⁶), con ⟨θ⟩ o con
   ⟨θ⟩ × ⟨θ³_L⟩) **no cabe una familia completa del Modelo Estándar con la quiralidad correcta.** Con la
   hipercarga que fija R1985 la rebanada solo da quarks de tipo d (Y = +⅓) y nunca u^c. Callejón sin
   salida, avisado pronto.

| Registro | Contenido | Confianza |
|---|---|---|
| R2120 | barrido θ²/θ⁴: D₁ = 3 vacío (96 cosets); 1·2·3 con D₁ = 6 solo sextetes (216 cosets); D₁ = 12: SU(3) de índice 3 en 8 de 80 cosets | código (motor) |
| R2121 | candado en G = ⟨θ⟩ × ⟨k⟩: trialidad j·t₁, helicidades de θʲ; antitripletes zurdos solo en θ², θ²k | argumento + tabla |
| R2122 | cota: θ²k (w⁵) solo tiene cargas de norma ⅓ = −S27; u^c necesita norma ≥ ⅔ | código (aritmética exacta) |
| R2123 | motor ⟨θ²k⟩ y ⟨θk⟩: θ²k = una rebanada de 9 cargas × 3 (48 cosets) o vacío (48); θk vacío | código (motor, 96 cosets) |
| R2124 | obstrucción: todos los singletes 3̄ zurdos tienen la misma Y; u^c y d^c no pueden coexistir | argumento sobre piezas comprobadas |
| R2125 | k = θ³_L es la única involución del grupo de código que conmuta con el elemento y fija U(1)⁶ | código (censo) |
| R2126 | veredicto: ninguna familia completa del Modelo Estándar en esta clase | argumento sobre piezas comprobadas |
| R2127 | siguiente paso: antiquarks singletes de la segunda línea (segundo desplazamiento); pista D₁ = 12 con SU(3) de índice 3 | idea por comprobar |

## 1. Lo básico (recordatorio)

* **Trialidad.** Cada representación de SU(3) tiene una trialidad t ∈ {0, 1, 2}: el número de cajas de
  su diagrama de Young módulo 3. Triplete 3: t = 1; antitriplete 3̄: t = 2; octete y singletes: t = 0.
  En el Modelo Estándar, con todos los campos zurdos: Q = (3, 2)_{1/6} tiene t = 1; u^c = (3̄, 1)_{−2/3}
  y d^c = (3̄, 1)_{1/3} tienen t = 2; L y e^c tienen t = 0.
* **Coordenadas de línea.** I = A₂(2)³ (R2020): tres «líneas» ortogonales de dimensión 2. En cada una
  usamos coordenadas x = (x₁, x₂) en la base de los pesos u¹ = (1, 0), u² = (0, 1) (u³ = (−1, −1)), con
  producto escalar (x₁² + x₂² − x₁x₂)·2/18, así que |u|² = 1/9. Llamamos **n = x₁ + x₂**. La red I* de
  cada línea es {n ≡ 0 (mód 3)}, y las cargas del sector j de ⟨θ⟩ son las de I* + j·h, es decir
  **n ≡ j (mód 3) en las tres líneas a la vez**.
* **Por qué n importa.** En la línea de color la trialidad es n (mód 3) (u tiene n = 1, el triplete).
  En la línea débil la hipercarga de R1985 es Y = n/6: Y(u¹) = Y(u²) = 1/6 (el doblete), Y(u³) = −2/6 =
  −1/3. Así que la trialidad y 6Y van juntas módulo 3, igual que en el Modelo Estándar (Q: 1 y 1; u^c: 2
  y −4 ≡ 2; d^c: 2 y 2). El candado por sí solo no prohíbe nada: lo que decide son las normas y los
  sectores.

## 2. R2120: el barrido de θ²/θ⁴

Para cada plano y cada coset quiral se corre el motor exacto en los sectores 2 y 4 y se suma, carga a
carga, #(zurdos) − #(diestros).

| elemento | planos | cosets | estados en θ² / θ⁴ | cargas netas | colores de las cargas netas |
|---|---|---|---|---|---|
| ω·(2 3)(4 5) (D₁ = 3) | 12 | 96 | **0 / 0** en todos | 0 | — |
| 1·2·3, det I = 432 (D₁ = 6) | 9 | 216 | 54 / 54 | 6 por coset | esquinas de sextete (etiquetas de Dynkin ±(2, 0), ±(−2, 2), ±(0, −2)) |
| 1·2·3, det I = 108 (D₁ = 12) | 1 | 80 | 162 / 162 | 18 por coset | 72 cosets sin ningún SU(3); 8 con un SU(3) de índice 3 (raíces de c² = ⅔): 3 + 3̄ + 3 singletes |

**Con color en una línea, ningún coset tiene antitripletes netos en θ².** La excepción del plano
D₁ = 12 no es color de línea: su SU(3) está hecho de raíces de c² = ⅔ (índice 3), y bajo él tanto
las familias de θ (12 copias) como θ² (3 copias) llevan 3 + 3̄ + 3 singletes con la misma quiralidad
(la anomalía cúbica de ese SU(3) se anula sola; hay un U(1) anómalo). Es el equilibrio de color de una
familia del Modelo Estándar (dos 3 y dos 3̄ zurdos por familia), y el candado de la trialidad no se
aplica porque ese SU(3) no vive en una línea. Lo dejamos como pista abierta (R2127). *(Código: `test_r2120_*`; datos en
`tests/data/front_b44_scan.json`.)*

## 3. R2121: el candado para ⟨θ⟩ × ⟨k⟩

**El k correcto.** k es «θ³ a la izquierda»: (w³, desplazamiento 3h) en los movimientos a la izquierda y
la identidad a la derecha. Sobre los estados sin torcer k coincide con θ³ (la parte derecha de los
bosones gauge es invariante), así que **no rompe el color**. (Si se quita el desplazamiento 3h, k mata las
raíces de color: el motor da 18 vectores y ningún SU(3). Es un error fácil, y lo dejamos anotado.)

**Trialidad.** Las cargas del sector θʲkˡ están en I* + (j + 3l)·h (la proyección de cualquier red
fija sobre I cae en I*, porque Γ es unimodular). La clase de color de (j + 3l)h es (j + 3l)·t₁ ≡ j·t₁
(mód 3). Visto de otro modo: la trialidad es un homomorfismo G → ℤ₃, y un elemento de orden 2 va a 0.

**Helicidades.** k no toca los movimientos a la derecha, así que θʲkˡ tiene el giro derecho θʲ_R:

| j | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| trialidad | 0 | t₁ | 2t₁ | 0 | t₁ | 2t₁ |
| helicidades | ambas | solo zurdos | ambas | ambas | ambas | solo diestros |

Antitripletes zurdos (trialidad 2t₁): **solo en θ² y θ²k** (θ⁵ y θ⁵k solo tienen diestros, que son los
conjugados CPT de θ y θk). *(Código: `left_antitriplet_sectors`.)*

## 4. R2122: la cota de normas

La energía del vacío de los bosones izquierdos con giros de ángulos complejos φ es
E = −1 + Σ φ(1 − φ)/2 (sobre las 8 direcciones complejas que se mueven). Un estado sin masa sin
osciladores tiene p²/2 = −E. Para 6A (ángulos ⅙ ×2, ⅓ ×4, ½ ×2):

| giro a la izquierda | w (θ) | w² (θ²) | w³ | w⁴ | w⁵ (θ²k) |
|---|---|---|---|---|---|
| E | −1/6 | −1/3 | −1/2 | −1/3 | −1/6 |
| norma máxima p² | ⅓ | ⅔ | 1 | ⅔ | ⅓ |

Ejemplo de la cuenta, para w: 2 · (⅙ · ⅚)/2 + 4 · (⅓ · ⅔)/2 + 2 · (½ · ½)/2 = 5/36 + 16/36 + 9/36 =
30/36 = ⅚, y −1 + ⅚ = −⅙: p² = ⅓, la norma de las familias.

* **θ²k solo tiene norma ⅓.** Las cargas de la clase j = 2 (n ≡ 2 en las tres líneas) de norma ≤ ⅓ son
  exactamente 27: cada línea con norma 1/9, o sea −u. Son **−S27**, las conjugadas de las familias. En
  lenguaje del Modelo Estándar: (3̄, 2)_{−1/6} (18 cargas) y (3̄, 1)_{+1/3} (9 cargas, tipo d^c).
* **u^c necesita norma ≥ ⅔.** Color 3̄ (1/9), singlete de SU(2)_L con 6Y = −4 en la línea débil
  (x = (−2, −2) = 2u³, norma 4/9) y algo de la clase en la línea abeliana (≥ 1/9): en total ≥ ⅔. Solo
  cabría con el giro w² (el sector θ² puro), nunca en θ²k. *(Código: `test_r2122_*`.)*

## 5. R2123: el motor en ⟨θ²k⟩ y ⟨θk⟩

El motor de front-a-3 acepta cualquier elemento cíclico (giro izquierdo, giro derecho, desplazamiento).
Con g′ = θ²k = (w⁵, θ²_R, 5h) el orbifold ⟨g′⟩ sale consistente: multiplicidades enteras y no negativas,
sin taquiones, sin anomalías U(1) (comprobado en un coset), N = 2 (el giro derecho θ²_R deja fijo un toro) y SU(3) × SU(3) intacto.
Contiene θ², θ⁴, k, θ²k y θ⁴k, pero no θ. Como G solo proyecta más (cada sector de G es un subespacio
del mismo sector de cualquier subgrupo cíclico que lo contenga):

* **θ² y θ⁴ de G: vacíos** (ya lo eran en ⟨θ⟩ y en ⟨θ²k⟩).
* **θ²k de G ⊂ 9 cargas × 3 copias, en las dos helicidades** (en 48 de los 96 cosets; en los otros 48
  θ²k está vacío). Las 9 cargas son
  −(u_c^a + u_C^b + u_ab^{b₀}) con a, b libres y **b₀ fijo**: un (3̄, 3̄) de SU(3) × SU(3) en una sola
  rebanada de la línea abeliana. (Por qué solo 9 de 27: θ²_R deja fijo un toro derecho y la red fija de
  θ²k tiene signatura (6, 2); las cargas con p_R = 0 forman una subred de índice 3 de I*.)
* **θk de ⟨θk⟩ (g = (w⁴, θ_R, 4h)): vacío.** En G las familias solo pueden venir de θ.

*(Código: `test_r2123_*`, en los 12 planos × 8 cosets.)*

## 6. R2124: la obstrucción

Sea Y cualquier hipercarga que conmute con SU(3)_c × SU(2)_L, con SU(2)_L ⊂ el SU(3) de la segunda línea
(la única forma de tener dobletes sobre los puntos fijos, R1985). Entonces Y no tiene componente en la
línea de color, y en la línea débil es proporcional a n: Y = β·n_C + γ·x_ab, con β y γ libres.

* Los antitripletes zurdos de G están todos en la rebanada −(u_c + u_C + u_ab^{b₀}).
* Los que son singletes de SU(2)_L tienen u_C = u³ (el único peso singlete del 3 de la línea débil):
  Y = −(β·n(u³) + γ·u_ab^{b₀}) = 2β − γ·u_ab^{b₀}, **un único valor**.
* u^c y d^c necesitan dos valores distintos (−⅔ y +⅓). **Imposible**, sean cuales sean β, γ, las fases
  de Bakalov–Kac que decidan qué estados de θ²k sobreviven, y la torsión discreta.

Con la hipercarga de R1985 (β = 1/6, γ = 0), ese único valor es +⅓: la rebanada solo puede dar quarks
de tipo d^c, y además cada d^c viene con su (3̄, 2)_{−1/6}, el conjugado de un doblete de quarks.

## 7. R2125: no hay otra involución

En el grupo de código de N(D₄⁶) (2160 elementos), con signos ±1 en cada D₄ (64 elecciones), las
involuciones que conmutan con ω·(2 3)(4 5) y dejan fijo punto a punto su espacio fijo (para conservar
U(1)⁶ y el color) son **una sola: w³**. El truco de front-b-33/34 tiene aquí una única versión.
*(Código: censo en `scripts/front_b44_scan.py`; los elementos de Weyl generales no se recorren.)*

## 8. R2126–R2127: veredicto y siguiente paso

**Veredicto.** En el modelo de color con D₁ = 3 de N(D₄⁶), ni con ⟨θ⟩ ni con ⟨θ⟩ × ⟨θ³_L⟩ cabe una
familia completa del Modelo Estándar con la quiralidad correcta. La razón es de dos piezas: (i) el
candado obliga a que los antitripletes zurdos vengan de los sectores ⅓ (θ², θ²k); (ii) en esta clase
esos sectores solo tienen cargas conjugadas de una rebanada de familias, y por eso como mucho un tipo de
antiquark singlete. El patrón 3³ (familias = (3, 3, 3)) es el responsable: **los antiquarks del
Modelo Estándar son singletes de la segunda línea, y el patrón 3³ nunca da singletes de una línea.**

**Siguiente paso (idea por comprobar).** Buscar antiquarks fuera del patrón 3³: cargas del sector ⅓
con componente **cero** en la línea débil (singletes de SU(3)_2), que en la línea de color sean −u. Eso
exige un sector cuya clase de I* tenga n ≡ 0 en la línea débil y n ≡ 2 en la de color: imposible con
un solo desplazamiento h (las tres líneas van juntas), posible con un segundo desplazamiento que
distinga líneas (una línea de Wilson discreta de orden 3 en la línea débil). Es la versión «sin
geometría» de lo que hacen los modelos Z₃ con líneas de Wilson para separar u^c y d^c de Q.

**Pista abierta.** En el plano D₁ = 12 del elemento 1·2·3, 8 de 80 cosets tienen un SU(3) de índice 3
bajo el que cada familia lleva 3 y 3̄ en la misma quiralidad (R2120). Falta leer el grupo completo
(24 raíces), la hipercarga y si hay un SU(2) que actúe sobre las mismas familias.

## Callejones sin salida (aviso temprano)

* **θ²/θ⁴ en los 12 planos con D₁ = 3:** vacíos en los 96 cosets.
* **θ² en los 9 planos D₁ = 6 de 1·2·3:** solo sextetes de color, ningún 3̄ neto.
* **k = θ³_L sin desplazamiento:** rompe el color (sin SU(3) en ⟨θk⟩).
* **k = θ³_L con desplazamiento:** θ²k solo da una rebanada de familias conjugadas; u^c y d^c no
  pueden coexistir.

## Referencias

* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315 (las
  fases de k sobre los estados torcidos; aquí no hacen falta, la obstrucción no depende de ellas).
* L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B 187 (1987) 25,
  doi:10.1016/0370-2693(87)90066-1 (líneas de Wilson que separan representaciones; citado de memoria).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (N(D₄⁶)).
* Notas previas: front-b-42 (R2040–R2045), front-b-41 (R2020–R2027), front-b-39 (R1980–R1987),
  front-b-34 (R1740–R1747), front-b-33 (R1730–R1736).

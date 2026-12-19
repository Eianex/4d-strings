# R750–R755 · Texturas de sabor y doblete-triplete en el punto de tres familias con k_Y = 5/3

Registros R750–R755. Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-35.md](core-35.md) (R670–R673: y_t = g, matriz de rango 2, tablas de Higgs) y
[astra-line22.md](astra-line22.md) (R682–R683: el SU(3) de familia y la dirección D-plana de 12
vevs). No toca la ruptura geométrica de su(6), que lleva core-36. Sólo usamos los primos 2 y 3.

Código: [`src/strings4d/core_forty.py`](../src/strings4d/core_forty.py); datos:
[`scripts/core40_tables.py`](../scripts/core40_tables.py) → `tests/data/core40_tables.json`
(~2 min, un proceso); pruebas: [`tests/test_core_forty.py`](../tests/test_core_forty.py)
(7 rápidas, ~9 s). Issue: #130.

## Respuesta corta

1. **R750 · Ningún vev de un singlete puede romper SU(5) (comprobado por código, exacto).** Los 238
   candidatos a vev (singletes del Modelo Estándar con Y = 0) tienen etiquetas nulas en los cuatro
   nodos del su(5) que vive dentro de su(6)₁. La hipercarga es exactamente
   Y = (2/3)a₀ + (1/3)a₁ + a₂ + (1/2)a₃ en esas etiquetas, en los 403 estados. Así que en **todo**
   vacío hecho con vevs de campos queda un SU(5) gauge exacto. La materia forma multipletes
   completos de SU(5) × SU(3)_familia:
   * T (10, singlete de familia, plano 1);
   * T_a (10, triplete, plano 2): las tres familias;
   * T̄ (10̄, plano 1);
   * diez 5 (H_u + d̄): un triplete en el plano 2, un antitriplete en el plano 3 y 4 singletes en θ²;
   * trece 5̄ (L + d^c): tripletes en los planos 1 y 3, 2 singletes en θ y 5 en θ⁴.
2. **R751 · El problema doblete-triplete no tiene solución con vevs (consecuencia de R750, comprobado
   por código).** Como SU(5) no se rompe, la masa de cada doblete de Higgs es **igual**, coeficiente a
   coeficiente, a la de su triplete de color: no hay ninguna elección de vevs, a ningún grado, que deje
   un par de dobletes ligero con los tripletes pesados. Lo comprobamos además en las tablas de grados
   (vevs genéricos, hasta 3 inserciones, reglas H y R): las de H_u – L y d̄ – d^c son idénticas. Con la
   regla H el rango estructural es 10, así que no queda ningún par de Higgs ligero. Separar dobletes de
   tripletes exige romper SU(5) **sin** vevs de campos, por ejemplo con una línea de Wilson (core-36).
3. **R752 · La dirección de 12 vevs de R683 sola no basta (comprobado por código, exacto).** Con sólo
   esos vevs, el 10̄ **no recibe masa a ningún orden**: la regla gauge ya lo prohíbe (cono de pesos,
   programa lineal). Dos de los diez 5 tampoco reciben masa, y el rango 5 × 5̄ es como mucho 7 a todo
   orden (6 hasta 6 inserciones). Quedarían ligeros un 10 + 10̄ y tres 5 + 5̄ de más. El vacío real
   necesita más vevs. Para el sabor usamos por eso los vevs genéricos (los 238).
4. **R753 · Arriba: el top y el charm salen degenerados (análisis + modelo numérico).** El cúbico
   sin torcer es g · T · T_a · H^a (una delta en familia), con un 10 de cada lado. En SU(5), Q y u^c
   van en el mismo 10, así que la matriz ligera es Y = u vᵀ + v uᵀ. Sus valores singulares son
   **(s, s, 0)** cuando el compañero pesado del 10̄ vive sólo en el triplete. En general, comprobado en
   20 000 casos al azar,

     m_t − m_c ≤ 2 g |μ₀/μ| |h_U3|,

   donde μ₀/μ es la parte de la masa del 10̄ que va al 10 del plano 1. Su grado es 5 frente a 3, así
   que μ₀/μ ~ ε² (regla H); con la regla R ese término ni aparece hasta grado 5. Resultado:
   **m_c/m_t = 1 − O(ε²)** y **m_u/m_t ~ ε³**. Ninguna alineación del Higgs ligero da rango 1 con y_t ~ g:
   si se alinea el Higgs con la dirección pesada, el rango baja a 1 pero y_t ≈ 2g|μ₀/μ| ~ 2gε².
5. **R754 · Abajo y leptones (modelo numérico).** SU(5) obliga a **Y_e = Y_dᵀ** (m_d = m_e, m_s = m_μ y
   m_b = m_τ en la escala de ruptura). El cúbico T_a F̄_b F̄′_c lleva el tensor ε^{abc} de familia y
   sólo dos filas ligeras. Sale **m_s/m_b = O(1)** (mediana 0,35, sin depender de ε) y m_d/m_b ~ ε con
   la regla H (con la regla R no aparece hasta grado 6). Los ángulos CKM son de orden uno: |V_us| ≈ 0,5
   y |V_cb| ≈ |V_ub| ≈ 0,7, porque t y c degenerados se mezclan libremente.
6. **R755 · El veredicto (idea con apoyo de código).** Con vevs de campos, el patrón de sabor **no es
   compatible** con lo medido: m_c/m_t sale ≈ 1 en lugar de 1/136. Hay una salida condicional, que
   habría que comprobar en core-36. Si la ruptura geométrica de SU(5) deja ligero el Q del plano 1 y
   pesado su u^c (un «multiplete partido», como en las GUT de orbifold), el cúbico pasa a rango 1 con
   **y_t = g**. Entonces m_c/m_t ~ ε³, que da 1/136 con ε ≈ 0,18. Pero aun así m_u/m_c = O(1) (falla
   por un factor ~200), |V_cb| ~ ε ≈ 0,18 (se mide 0,041) y m_s/m_b = O(1).

| Registro | Contenido | Confianza |
|---|---|---|
| R750 | Los 238 singletes Y = 0 son singletes de su(5); Y ∈ su(5); SU(5) × SU(3)_fam completos | comprobado por código (exacto) |
| R751 | Dobletes = tripletes a todo orden con vevs de campos; tablas idénticas (H y R); rango 10 (H) | comprobado por código + teoría de grupos |
| R752 | Con sólo los 12 vevs de R683: 10̄ sin masa a todo orden; rango 5 × 5̄ ≤ 7 | comprobado por código (cono gauge, exacto) |
| R753 | Arriba: (s, s, 0) en el cúbico; m_t − m_c ≤ 2g\|μ₀/μ\|; m_c/m_t = 1 − O(ε²), m_u/m_t ~ ε³ | cota comprobada por código; jerarquías: modelo tropical |
| R754 | Y_e = Y_dᵀ; m_s/m_b ≈ 0,35; m_d/m_b ~ ε; CKM de orden uno | modelo tropical (reglas de selección + coeficientes O(1) al azar) |
| R755 | Incompatible con vevs; con 10 partido (core-36): m_c/m_t ~ ε³, pero m_u, V_cb, m_s/m_b fallan | idea con apoyo de código |

## 1. Lo básico

**Las jerarquías que hay que explicar.** Las masas de los quarks de tipo arriba son m_u ≈ 2 MeV,
m_c ≈ 1,27 GeV y m_t ≈ 173 GeV. Los cocientes son m_c/m_t ≈ 1/136 ≈ 0,0074 y m_u/m_t ≈ 1,3·10⁻⁵.
Abajo, en la escala de unificación, m_s/m_b ≈ 0,02 y m_d/m_b ≈ 10⁻³. Para los leptones, m_μ/m_τ ≈ 0,06.
Los ángulos de mezcla de los quarks (la matriz CKM) son |V_us| ≈ 0,225, |V_cb| ≈ 0,041 y
|V_ub| ≈ 0,004.

**El mecanismo que se busca (Froggatt–Nielsen).** Si una simetría de familia prohíbe casi todos los
Yukawas a nivel cúbico, los demás aparecen con campos φ que toman un vev pequeño ⟨φ⟩ = ε·M (M es la
escala de cuerda). Un término con n campos en total y n − 3 vevs vale ~ ε^{n−3}. Por ejemplo, con
ε = 0,2, un término de grado 6 da ε³ = 0,008, más o menos m_c/m_t. Así las jerarquías salen como
potencias de un solo número ε. Lo mismo pasa con las masas de los pares vectoriales: un término de
masa de grado n vale ~ ε^{n−2}·M.

**Las reglas de selección.** Son las de core-35: gauge (los pesos suman cero), ℤ6 (los sectores suman
0 módulo 6) y momento H («H»; «R» añade la simetría R discreta). No comprobamos la regla del grupo
espacial ni los coeficientes torcidos.

**Qué es SU(5) aquí.** El color SU(3) y el SU(2)_L viven dentro del su(6)₁ de la cuerda. Dentro de
su(6) hay un su(5) (los nodos 0–3 del diagrama de Dynkin A5) que contiene a los dos, y la hipercarga
también vive dentro (R750). En SU(5) una familia es 10 + 5̄. El 10 lleva Q, u^c y e^c; el 5̄ lleva
d^c y L. El Higgs H_u va en un 5 con un triplete de color d̄, y H_d en un 5̄ con un d^c.

## 2. R750: SU(5) no se puede romper con vevs de campos

Un vev rompe una simetría sólo si el campo tiene carga bajo ella. Para conservar el Modelo Estándar,
los campos que toman vev tienen que ser singletes de color y de SU(2)_L con Y = 0. En el punto
su(6)₁ hay 238 pesos así. Calculamos sus etiquetas de Dynkin en los cuatro nodos de su(5): **todas son
cero**. Por eso todas las raíces de su(5) siguen sin romper.

Que la hipercarga esté dentro de su(5) se comprueba resolviendo Y = Σ cᵢ aᵢ, con aᵢ la etiqueta del
nodo i, en los 403 estados. La solución exacta es (c₀, c₁, c₂, c₃) = (2/3, 1/3, 1, 1/2), la de la GUT
SU(5), y vale en todos los estados.

La razón de fondo: a nivel 1, su(6) sólo tiene las representaciones 6, 15 y 20 (y sus conjugadas).
Al bajar a su(5) dan 6 = 5 + 1, 15 = 10 + 5 y 20 = 10 + 10̄. El único singlete del Modelo Estándar con
Y = 0 es el 1 del 6, que es singlete de su(5). No hay adjunta (el 24) para romper SU(5) a lo Georgi y
Glashow. Esto encaja con core-32, que vio que romper su(6) con vevs cuesta k_Y ≥ 2,19.

Las familias son tres copias del 10 en el plano 2, un triplete del SU(3) de familia de R682. Además
hay un 10 singlete en el plano 1 con su pareja vectorial 10̄. Las tablas de core-35 «Q, u^c, e^c en
el mismo sitio» son exactamente esta estructura.

Confianza: **comprobado por código, exacto** (`test_r750_*`).

## 3. R751–R752: el problema doblete-triplete

**Con vevs genéricos (R751).** Mientras SU(5) no se rompa, la matriz de masas 5 × 5̄ es invariante.
Cada entrada empareja un 5 con un 5̄ enteros, así que el doblete (H_u – L) y el triplete (d̄ – d^c)
tienen **la misma masa, con el mismo coeficiente**. Esto vale para cualquier vacío hecho con vevs de
singletes, a cualquier grado y con las reglas que sean. Las tablas de grados lo confirman (son
idénticas con la regla H y con la R), y con la regla H el rango estructural es 10, el máximo: los diez
5 se casan y no queda ningún Higgs ligero. Si se ajusta un par para que quede ligero (el problema μ),
su triplete queda igual de ligero, y eso da desintegración del protón por operadores de dimensión 5.
**Respuesta a la pregunta (2): no hay ninguna elección de vevs, a ningún grado, que lo arregle.**

**Con los 12 vevs de R683 (R752).** Usamos un programa lineal para saber si −(w₁ + w₂) es combinación
no negativa de los 12 pesos con vev. Si no lo es, ningún operador con esos campos existe **a ningún
orden**; basta la regla gauge. Resultado: el 10̄ no se puede casar con ninguno de los cuatro 10, y dos
de los diez 5 (uno del plano 2 y uno de θ²) no se casan con nada. El rango 5 × 5̄ es como mucho 7. Con
las reglas H, hasta 6 inserciones, es 6. Esa dirección rompe el SU(3) de familia (R683), pero deja
ligeros un 10 + 10̄ y tres 5 + 5̄ de más: hacen falta más vevs.

Confianza: **comprobado por código** (`test_r751_*`, `test_r752_*`; el cono es exacto, el programa
lineal es numérico, con HiGHS).

## 4. R753: los quarks de tipo arriba

**El cúbico.** De core-35 (R671): Q u^c H_u sólo existe como U1 U2 U3, y vale |y| = g. En lenguaje
SU(5) es un único término, g · T · T_a · H^a: el 10 del plano 1, una familia del plano 2 y el
antitriplete de Higgs del plano 3. Es invariante bajo el SU(3) de familia con una delta (comprobado:
son exactamente los 6 tríos de multipletes de core-35).

**Por qué sale una pareja degenerada.** Como 10 · 10 · 5 es simétrico, el término da a la vez Q₁ u_a
y Q_a u₁ con el mismo coeficiente. En la base de los cuatro 10 (T, T₁, T₂, T₃) la matriz es
Y = g (e_T hᵀ + h e_Tᵀ), con h las componentes del Higgs ligero en el plano 3. Un 10 se va con el 10̄
(masa μ = (μ₀, μ₁, μ₂, μ₃)), y los tres ligeros son el complemento. Si μ₀ = 0, la matriz ligera es
[[0, hᵀ], [h, 0]] y sus valores singulares son |h|, |h| y 0: **el top y el charm pesan lo mismo**.
En general, con 20 000 casos al azar,

  m_t − m_c ≤ 2 g |μ₀|/|μ| · |h|,

y la cota se satura. μ₀ es el término T̄ T, de grado 5, frente a T̄ T_a, de grado 3, así que
μ₀/μ ~ ε² con la regla H. Con la regla R ese término ni siquiera aparece hasta grado 5.

**Las correcciones (tabla de grados, regla H, 238 vevs, ≤ 3 inserciones).**

| término | grado | Higgs |
|---|---|---|
| T T_a H^a | 3 (y = g) | plano 3 |
| T T H | 5 | θ² (dos de los cuatro) |
| T T H, T T_a H | 6 | plano 3 y plano 2 |
| T_a T_b H | 6 | θ² |
| T_a T_b H del plano 3 | no hasta grado 6 | — |

**Modelo tropical.** Cada entrada permitida de grado n vale c · ε^{n−3}, con c un número complejo
O(1) al azar (semilla fija). El cúbico lleva su valor exacto. Integramos fuera las parejas
vectoriales. Como Higgs ligero tomamos el par de menor valor singular de la matriz 10 × 13 (un μ
ajustado), que tiene ~0,5 de componente en el plano 3. Medianas de 200 semillas:

| ε | m_c/m_t (H) | m_c/m_t (R) | m_u/m_t | medido |
|---|---|---|---|---|
| 0,3 | 0,91 | 0,98 | 0,024 | m_c/m_t = 0,0074 |
| 0,1 | 0,992 | 0,9992 | 9·10⁻⁴ | m_u/m_t = 1,3·10⁻⁵ |
| 0,03 | 0,9992 | 0,99998 | 2,5·10⁻⁵ | |

Así que **a = 0** (m_c/m_t → 1) y **b = 3** (m_u/m_t ~ ε³).

**¿Alguna alineación del Higgs da rango 1?** Sólo si h apunta a la dirección pesada (h ∥ μ*). Entonces
el rango es 1, pero y_t ≈ 2g|μ₀/μ| ~ 2gε², demasiado pequeño para un top de 173 GeV salvo con
ε ≳ 0,5, y entonces ya no hay jerarquía. Si el Higgs ligero viene sobre todo de θ² o del plano 2, el
top sale a grado 5–6 (y_t ~ ε²–ε³). **Ninguna alineación da «el top solo pesado con y_t ~ g»**
mientras SU(5) esté intacto.

Confianza: la cota y la degeneración, **comprobadas por código** (`test_r753_*`); las potencias, **modelo
tropical** (reglas de selección y coeficientes O(1) al azar, no coeficientes calculados).

## 5. R754: abajo y leptones

**SU(5) fija Y_e = Y_dᵀ.** El término 10 · 5̄ · 5̄ da a la vez Q d^c H_d y e^c L H_d. Sin romper SU(5),
m_d = m_e, m_s = m_μ y m_b = m_τ en la escala de ruptura. b–τ funciona; las otras dos no (es el
problema de Georgi y Jarlskog).

**El cúbico.** T_a F̄_b F̄′_c, con F̄ del plano 1 y F̄′ del plano 3. Invariante de familia: 3 · 3 · 3
sólo tiene el singlete ε^{abc}, totalmente antisimétrico. Son 12 tríos, los mismos que en core-35. El
10 del plano 1 no tiene cúbico abajo. Así que, a grado 3, la matriz ligera tiene sólo dos filas útiles:
rango 2 con dos valores singulares de orden g.

**Modelo tropical (regla H, medianas):**

| ε | m_s/m_b | m_d/m_b | \|V_us\| | \|V_cb\| | \|V_ub\| |
|---|---|---|---|---|---|
| 0,3 | 0,45 | 0,12 | 0,50 | 0,63 | 0,69 |
| 0,1 | 0,36 | 0,05 | 0,48 | 0,70 | 0,71 |
| 0,03 | 0,35 | 0,015 | 0,49 | 0,71 | 0,71 |
| medido | ≈ 0,02 | ≈ 10⁻³ | 0,225 | 0,041 | 0,004 |

m_s/m_b no depende de ε: son dos entradas de orden uno. m_d/m_b ~ ε viene de términos de grado 4 del
10 del plano 1 con los 5̄ de θ y θ⁴; con la regla R desaparecen hasta grado 6. Las mezclas CKM son de
orden uno porque t y c son casi degenerados: cualquier rotación entre ellos vale.

Confianza: **modelo tropical** (`test_r753_r754_textures_su5`).

## 6. R755: el veredicto, y una salida condicional

**Con vevs de campos (el único mecanismo que hay en el punto sin core-36):** el patrón no es compatible
con lo medido. La señal más clara es m_c/m_t ≈ 1 − ε² frente a 1/136. Es estructural: viene de SU(5)
más el SU(3) de familia, no de los coeficientes. Abajo, m_s/m_b = O(1) y las mezclas de orden uno lo
confirman.

**Si SU(5) se rompe de forma geométrica (core-36).** En las GUT de orbifold, una línea de Wilson
puede dejar ligero el Q de un 10 y quitar su u^c (un «multiplete partido»). Si eso pasa con el 10 del
plano 1, el cúbico sólo tiene Q₁ u_a H^a: **rango 1 con y_t = g**, el top solo. Modelándolo (u^c₁
pesado, Q₁ ligero; mismas tablas, regla H):

| ε | m_c/m_t | m_u/m_t | \|V_us\| | \|V_cb\| |
|---|---|---|---|---|
| 0,3 | 0,032 | 0,012 | 0,47 | 0,34 |
| 0,1 | 1,2·10⁻³ | 4·10⁻⁴ | 0,15 | 0,11 |
| 0,03 | 3,3·10⁻⁵ | 1,2·10⁻⁵ | 0,04 | 0,03 |

m_c/m_t ≈ 1,2 ε³ da el 1/136 con **ε ≈ 0,18**, un valor natural. Pero m_u/m_c ≈ 0,35 (se mide
1,7·10⁻³, falla por un factor ~200), |V_cb| ≈ ε ≈ 0,18 frente a 0,041, y abajo sigue m_s/m_b = O(1).
Además, la línea de Wilson también cambia las tablas de grados (rompe SU(5) en las reglas gauge), y
eso no lo hemos calculado. **Es una dirección para core-36, no un resultado.**

Confianza: **idea con apoyo de código**.

## 7. Hipótesis y lo que no está hecho

* Reglas de selección de arXiv:1107.2137 (gauge, ℤ6, momento H; R opcional). **Sin** la regla del grupo
  espacial (no hay etiquetas de puntos fijos), **sin** coeficientes torcidos y **sin** F-planitud.
* Vevs genéricos: los 238 singletes, todos del mismo orden ε, hasta 3 inserciones (grado ≤ 6 en
  Yukawas). Las entradas ausentes pueden aparecer a grado mayor. Esto no cambia los órdenes dominantes,
  que salen de la estructura cúbica y de SU(5).
* El Higgs ligero se toma como el par de menor valor singular (un μ ajustado). R751 dice que no puede
  separarse de su triplete.
* Coeficientes O(1) al azar: los cocientes son medianas. Un cociente de 0,02 donde la mediana es 0,35
  pide un ajuste de ~1 en 20.

## 8. Qué es conocido y qué es nuestro

**Conocido:** Froggatt y Nielsen (Nucl. Phys. B147 (1979) 277); SU(5) y el problema doblete-triplete
(Georgi y Glashow, Phys. Rev. Lett. 32 (1974) 438); Georgi y Jarlskog (Phys. Lett. B86 (1979) 297); los
multipletes partidos en GUT de orbifold (Kawamura, Prog. Theor. Phys. 105 (2001) 999,
arXiv:hep-ph/0012125; Asaka, Buchmüller y Covi, arXiv:hep-ph/0108021); las reglas de selección
(arXiv:1107.2137). No releídos en esta sesión.

**De otros:** el SU(3) de familia y los 12 vevs (astra-line22, R682–R683); las tablas y el cúbico de
core-35.

**Nuestro:** que SU(5) no se rompe con ningún vev (R750), la consecuencia exacta para doblete-triplete
(R751), la insuficiencia de R683 a todo orden (R752), la degeneración top–charm y su cota (R753), las
texturas tropicales (R754) y la salida del multiplete partido (R755).

## Siguiente paso

1. **core-36 (ruptura geométrica):** comprobar si la línea de Wilson que rompe su(6) parte el 10 del
   plano 1 (Q₁ ligero, u^c₁ pesado) y los 5 de Higgs (dobletes ligeros, tripletes fuera). Las dos
   preguntas de esta nota dependen de eso.
2. Rehacer las tablas de grados con las reglas gauge de la línea de Wilson (SU(5) roto) y mirar si
   aparece un ε^{n} distinto para m_u y para V_cb.
3. Calcular los coeficientes torcidos y la regla del grupo espacial para las entradas de grado 4–6
   que fijan m_u, m_d y los ángulos.

# Frente B-46 · ¿Abre una línea de Wilson discreta la puerta de los antiquarks?

Registros R2280–R2287 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b46.py`](../src/strings4d/front_b46.py); pruebas:
[`tests/test_front_b46.py`](../tests/test_front_b46.py) (las rápidas, unos dos minutos; las lentas,
`STRINGS4D_SLOW=1`); barridos: [`scripts/front_b46_scan.py`](../scripts/front_b46_scan.py) →
`tests/data/front_b46_scan.json` (hora y media con una CPU). Sin Lean. Continúa
[front-b-44](front-b-44.md) (R2120–R2127) y usa el truco de front-a-21 (R1921: una fase izquierda
g que conmuta con θ convierte ℤ₆ × ℤ₃ en un orbifold cíclico de otra red Γ_A).

## La pregunta

Front-b-44 cerró la clase «modelo de color con D₁ = 3 y un solo desplazamiento h»: con un solo h las tres
líneas de I = A₂(2)³ se desplazan juntas (el sector θʲ tiene cargas con n ≡ j en las tres líneas), y en
esa clase nunca salen a la vez u^c y d^c. Dejó dos pistas:

1. **(rápida)** el plano D₁ = 12 del elemento 1·2·3, donde 8 de 80 cosets tienen un SU(3) de índice 3 con
   3 y 3̄ de la misma quiralidad;
2. **(principal)** un segundo desplazamiento de orden 3, una línea de Wilson discreta A que actúe solo en
   la línea débil y conmute con el giro, para mover las líneas por separado y dejar sitio a antiquarks
   singletes de SU(2)_L con Y = −⅔ (u^c) y +⅓ (d^c).

## La respuesta en siete frases

1. **La pista D₁ = 12 se cierra (R2280).** En los 8 cosets el grupo es el mismo: **SO(7) de nivel 3 ×
   SU(3) de nivel 1 × U(1)** (24 raíces: 12 largas de c² = ⅔ y 6 cortas de c² = ⅓ forman B₃; 6 de
   c² = 2 forman A₂). El SU(3) de índice 3 vive dentro de SO(7) (en su SU(4) de raíces largas). θ lleva
   12 copias del espinor 8 de SO(7) (= 4 + 4̄ de SU(4), de ahí el «3 + 3̄» de la misma quiralidad) más un
   singlete. Pero **ningún estado quiral lleva carga de los dos factores**, y SU(3) × SU(2) no cabe en
   SO(7): no hay dobletes de quarks. **0 familias del Modelo Estándar.** Callejón sin salida.
2. **Todas las líneas de Wilson de orden 3 (R2281).** Una fase izquierda g = exp(2πi A·p) de orden 3 que
   conmuta con θ es un B = 3A de la red izquierda con B(θ − 1) ∈ 3Γ. Forman un espacio **F₃⁷** (2187
   elementos) en cada uno de los 96 cosets de los 12 planos. Lo que importa de A es su **clase de línea**:
   n mód 3 de su proyección en cada línea, un elemento de ℤ₃³; las 27 clases aparecen, 81 veces cada una.
3. **La regla del 0 o 3 (R2282).** El acoplamiento de niveles (3A² par) se cumple **exactamente** cuando
   A no desplaza ninguna línea o desplaza las tres. Nunca una sola, nunca dos. La razón es aritmética:
   3A² ≡ (4/3)·Σ nᵢ² (mód 2) y n₁² + n₂² ≡ 0 (mód 3) obliga a n₁ = n₂ = 0, porque −1 no es un cuadrado
   módulo 3. **Una línea de Wilson que actúe solo en la línea débil no existe.**
4. **Las que separan rompen el color (R2283).** Las 648 que desplazan las tres líneas dejan **2 de las 6
   raíces** de cada SU(3): SU(3)_color → SU(2) × U(1). La parte nueva de Γ_A no puede devolverlas
   (tiene la clase desplazada en las otras dos líneas). Solo en la clase alineada con −h un sector torcido
   tiene clase (0, 0, 0); el motor exacto en ese caso confirma: modelo consistente, pero solo 4 raíces (SU(2) × SU(2)) y ningún vector torcido. **El color no vuelve.**
5. **Las que no separan no cambian el candado (R2284).** Si A no desplaza ninguna línea, Γ_A proyecta
   sobre el mismo I*: cada sector θʲgᵐ tiene cargas con n ≡ j en las tres líneas. El motor exacto en las
   22 que conservan algún SU(3) (plano 0, coset 0): todos consistentes (N = 1, sin taquiones, sin
   anomalías), **θ² y θ⁴ vacíos**, y el color neto zurdo idéntico al de ⟨θ⟩: **27 tripletes, 0
   antitripletes**.
6. **La ventana de θ² está cerrada (R2285).** Los momentos de θ² sin componente fuera de I forman
   J + 2h con J = (Γ^{θ²})* ∩ (I ⊗ ℚ). Sin línea de Wilson J = 2I*, y J + 2h = 2(I* + h) tiene norma
   mínima 4/3 > 2/3: ningún estado de θ² gasta toda su energía en carga. Con cualquiera de las 728 líneas
   acopladas, J_A + 2h sigue sin vectores de norma ⅔. Un u^c (norma ≥ ⅔, R2122) no cabe nunca en θ².
7. **La hipercarga no es el problema (R2286).** Y = −n_w/6 + (⅓, ⅓, −⅔) en las tres rebanadas de la
   línea abeliana da Q, u^c y d^c con las cargas exactas, **k_Y = 10 y sin²θ_W = 3/8**: es la hipercarga
   de la trinificación. (La de R1985, Y = n_w/6 sola, tiene k_Y = 2.) Faltan los antiquarks, no la
   hipercarga: hacen falta antitripletes zurdos de tipo −S27 en **dos** rebanadas abelianas distintas.

| Registro | Contenido | Confianza |
|---|---|---|
| R2280 | D₁ = 12: SO(7)₃ × SU(3)₁ × U(1), θ = 12 × (8 + 1), ningún estado con carga de los dos factores; 0 familias | código (motor, 8 cosets) + literatura (subálgebras de B₃) |
| R2281 | líneas de Wilson de orden 3 que conmutan con θ: F₃⁷; clases de línea ℤ₃³, 81 por clase | código (96 cosets) |
| R2282 | acoplamiento de niveles ⇔ 0 o 3 líneas desplazadas (−1 no es cuadrado mód 3) | código (96 × 2186) + argumento |
| R2283 | las que separan dejan 2 de 6 raíces por línea: el color se rompe | código (96 cosets) + motor (caso alineado) |
| R2284 | las que no separan: candado intacto; 22 modelos exactos sin θ², 27 tripletes y 0 antitripletes | código (motor, 22 modelos) |
| R2285 | ventana de θ²: J = 2I*, J + 2h sin norma ⅔; igual con las 728 líneas | código (aritmética exacta) |
| R2286 | hipercarga de trinificación: cargas exactas, k_Y = 10, sin²θ_W = 3/8; faltan −S27 zurdos en dos rebanadas | código (aritmética exacta) |
| R2287 | veredicto: ninguna línea de Wilson izquierda de orden 2, 3 o 6 abre la puerta; siguiente paso | argumento sobre piezas comprobadas |

## 1. Lo básico (recordatorio)

* **Líneas y n.** I = A₂(2)³ son tres planos ortogonales («líneas»). En cada línea usamos coordenadas
  x = (x₁, x₂) en la base de los pesos u¹ = (1, 0), u² = (0, 1) (u³ = (−1, −1)), con |u|² = 1/9. Llamamos
  **n = x₁ + x₂**. La red dual I* es, en cada línea, {n ≡ 0 (mód 3)}. Las cargas del sector θʲ están en
  I* + j·h: **n ≡ j en las tres líneas a la vez**. Color: línea 2 (o 1); débil: la otra línea con SU(3);
  abeliana: la línea 0.
* **Una cuenta que se usa todo el rato.** 9·|x|² = x₁² − x₁x₂ + x₂², y módulo 3 eso es (x₁ + x₂)² = n²
  (porque −x₁x₂ ≡ 2x₁x₂). Así que **9·q² ≡ número de líneas con n ≢ 0 (mód 3)**. Ejemplo: una familia
  u_c + u_w + u_ab tiene 9q² = 1 + 1 + 1 = 3, q² = ⅓.
* **Línea de Wilson discreta.** Es una fase g = exp(2πi A·p) sobre los movimientos a la izquierda, de
  orden 3 (3A ∈ Γ). Conmuta con θ si Aθ − A ∈ Γ. Front-a-21 (R1921) mostró que el orbifold por ⟨θ, g⟩ es
  el orbifold cíclico por θ de Γ_A = {λ + mA : A·λ + mA²/2 ∈ ℤ}, par y autodual si 3A² es par. Así el
  motor exacto calcula todos los sectores mixtos θʲgᵐ.

## 2. R2280: la pista D₁ = 12

Plano det I = 108 del elemento 1·2·3 (front-b-42), 80 cosets quirales. 72 tienen 12 raíces y ningún
A₂; los 8 restantes, 24 raíces, todos con el mismo espectro:

| dato | valor |
|---|---|
| raíces | 12 de c² = ⅔ y 6 de c² = ⅓ (matriz de Cartan de B₃), 6 de c² = 2 (A₂) |
| grupo | SO(7) a nivel 3 (k = 2/c²_larga) × SU(3) a nivel 1 × U(1) |
| N, taquiones | N = 1, ninguno |
| quiralidad neta por sector | θ: 9 cargas × 12; θ²: 9 × 3; θ³: ±4; no torcido ±1 |
| θ | 12 × (8 de SO(7) + singlete): las 8 cargas forman el espinor (peso más alto (0, 0, 1)) |
| θ² | 3 × (6 pesos del 7 de SO(7)) + 3 × (3 de SU(3)₁) |
| estados con carga de ambos factores | **ninguno** |
| U(1) | anómalo (uno, como en R2120) |

El SU(3) de índice 3 de front-b-44 está dentro del SU(4) = SO(6) de raíces largas de SO(7): bajo SU(4) el
8 es 4 + 4̄, y bajo SU(3) ⊂ SU(4) eso es 3 + 3̄ + 2 singletes. Por eso salían tripletes y antitripletes
de la misma quiralidad: es la estructura de Pati–Salam (quarks y leptones en un 4). Pero:

* **SU(3) × SU(2) no cabe en SO(7).** Las subálgebras de rango máximo de B₃ (diagrama extendido menos un
  nodo) son B₃, A₃ = D₃ y A₁ + A₁ + A₁; ninguna es A₂ + A₁. Y SU(3) dentro de SO(7) solo conmuta con un
  U(1). Así que SU(2)_L tendría que salir del SU(3) de nivel 1.
* **Ningún estado quiral lleva carga de SO(7) y de SU(3)₁ a la vez** (código). Entonces no hay (3, 2) en
  ninguna lectura: no hay dobletes de quarks.

**Familias netas: 0** (12 copias del 4 + 4̄ de un SU(4) de nivel 3, sin SU(2) que las acompañe; con mente
abierta es una curiosidad, no una familia). *(Código: `test_r2280_*`.)*

## 3. R2281–R2282: todas las líneas de Wilson de orden 3 y la regla del 0 o 3

**El espacio.** Sea K = Γ ∩ (izquierda) (rango 22). Una línea de orden 3 es B = 3A ∈ K (módulo 3K) con
B(θ − 1) ∈ 3Γ. Es un problema lineal sobre F₃: el núcleo tiene **dimensión 7** en los 96 cosets de los 12
planos (2186 líneas no triviales cada uno). A no tiene por qué estar fijo por θ: basta que lo esté su
clase módulo Γ. Su proyección A_f sobre I ⊗ ℚ tiene, en cada línea, una clase n mód 3: el vector de
clases es un elemento de ℤ₃³, y **las 27 clases aparecen, 81 veces cada una** (la clase 0, 80 veces sin
contar la línea trivial).

**El acoplamiento de niveles** (3A² par, R1921) depende solo de la clase:

| líneas desplazadas | elementos (por coset) | ¿acoplado? |
|---|---|---|
| ninguna | 80 | **sí** (todas) |
| una | 3 × 162 = 486 | no (ninguna) |
| dos | 3 × 324 = 972 | no (ninguna) |
| las tres | 648 | **sí** (todas) |

**Por qué.** Para A fijo en una línea, x = 3A = p b₁ + q b₂ con Gram [[4, ±2], [±2, 4]]:
3A² = x²/3 = 4(p² ± pq + q²)/3, y p² ± pq + q² ≡ (p ∓ q)² = n² (mód 3). Sumando las tres líneas,
3A² ≡ (4/3)·Σ nᵢ² (mód 4) y ser par exige **Σ nᵢ² ≡ 0 (mód 3)**. Los cuadrados módulo 3 son 0 y 1:
la suma de 1, 2 o 3 unos es 1, 2 o 0. Solo valen «ninguna» o «las tres». (Con dos líneas: n₁² + n₂² ≡ 0
obligaría a n₁² ≡ −n₂², y −1 no es un cuadrado módulo 3.) El barrido confirma que la parte de A fuera
de I no cambia nada. *(Código: `test_r2281_*`, `test_r2282_*`.)*

**Consecuencia directa.** La línea de Wilson que pedía front-b-44 («en la línea débil, para que n_w ≡ 0
mientras n_c ≡ 2») **no existe**: desplazar solo la línea débil (o la débil y la abeliana) viola el
acoplamiento de niveles.

## 4. R2283: las que separan rompen el color

Las 648 líneas que desplazan las tres líneas sí separan los sectores: θʲgᵐ tiene clase
(j + mε_c, j + mε_w, j + mε_ab) con εᵢ = ±1. Pero:

* **Proyección.** En los 96 cosets, cada una deja exactamente **2 de las 6 raíces** de cada línea con
  SU(3) (las 648/648). SU(3)_color → SU(2) × U(1), y lo mismo en la línea débil. Es lo que hace un A con
  clase ±1 en una línea: actúa como 2u³ (que conserva u¹ − u² y rompe las otras dos raíces).
* **Nada lo devuelve desde Γ_A.** Una raíz de SU(3)_color tiene carga en el plano de color, clase
  (0, 0, 0). La parte nueva de Γ_A (m ≠ 0) tiene clase m·ε ≠ 0 en las otras líneas. Un sector torcido
  θʲgᵐ solo tiene clase (0, 0, 0) si j ≡ −mεᵢ en las tres líneas, es decir, si ε es proporcional a la
  clase de h: **la clase alineada A ≡ −h**. El motor exacto en esa línea (det I_A = 15552, unos 20–45
  minutos, 7 GB): consistente (N = 1, sin taquiones, sin anomalías U(1)), **solo 4 raíces (2 por línea,
  SU(2) × SU(2)) y ningún vector en los sectores torcidos**. El color no vuelve. (Curiosidad con mente
  abierta: en ese modelo θ² y θ⁴ sí tienen estados, 60 cada uno; pero ya no hay SU(3) de color.)

## 5. R2284: las que no separan dejan el candado como estaba

Si A no desplaza ninguna línea, A_f ∈ I* y la proyección de Γ_A sobre I ⊗ ℚ sigue dentro de I*: las
cargas de θʲgᵐ están en I* + j·h. **El candado (n ≡ j en las tres líneas) no se mueve.** Lo único que
puede cambiar es qué estados sobreviven. De las 80 (40 salvo el signo), 22 conservan algún SU(3) por
proyección (4 conservan los dos, 9 + 9 uno). El motor exacto en las 22 (plano 0, coset 0):

| dato | valor |
|---|---|
| consistencia | N = 1, sin taquiones, sin anomalías U(1), multiplicidades enteras: las 22 |
| θ², θ⁴ | **vacíos** en las 22 |
| grupo | SU(3) × SU(3) en 14 (en 10 de ellas la parte nueva de Γ_A devuelve el SU(3) que la proyección rompía); en las otras 8 la línea débil queda en U(1)² (sin SU(2)) y cada carga de raíz de color aparece **tres veces**, con 8 vectores neutros más: un realce escondido de 32 vectores en el que el color visible es la diagonal de un grupo mayor (no un SU(3) de línea de nivel 6) |
| color neto zurdo | **81 pesos de triplete (27 tripletes) y 0 de antitriplete** en las 22, como en ⟨θ⟩ |

*(Código: `test_r2284_*`; un modelo se recalcula en la prueba rápida.)*

## 6. R2285: la ventana de θ²

¿Por qué θ² está vacío? En θ² el giro izquierdo es w², la cota es p² ≤ ⅔ y los estados sin masa tienen
p_R = 0. Si toda la energía va a la carga (|q|² = ⅔), el momento no tiene componente fuera de I y vive en

  J + 2h, con J = (Γ^{θ²})* ∩ (I ⊗ ℚ).

Sobre Γ^{θ²} el giro θ es una involución, así que la proyección de Γ^{θ²} sobre I ⊗ ℚ es
(1 + θ)Γ^{θ²}/2, que está entre I e I/2; por tanto 2I* ⊆ J ⊆ I*. **En el modelo de color, J = 2I*
exactamente**, y J + 2h = 2(I* + h) tiene norma mínima 4·⅓ = 4/3 > ⅔. Ningún estado de θ² puede gastar
toda su energía en carga.

Eso basta para u^c: con el candado, un u^c (3̄ de color, singlete de SU(2)_L, Y = −⅔ con la hipercarga
de R1985) necesita |q|² ≥ ⅔ (R2122), así que en θ² necesitaría justo |q|² = ⅔ y momento dentro de I.
**Con las 728 líneas acopladas** (80 + 648), J_A + 2h sigue sin vectores de norma ⅔ (en 72 de las que no
separan J_A = 2I*; en 8, J_A es aún más pequeño). *(Código: `test_r2285_*`.)*

## 7. R2286: la hipercarga no es el problema

Con SU(2)_L en la línea débil (raíz u¹ − u²), toda hipercarga que conmute con SU(3)_c × SU(2)_L es
Y = β·n_w + g_c, con g_c el valor en la rebanada c de la línea abeliana (g₁ + g₂ + g₃ = 0). Pedimos:

* Q = (u_c, u_w¹, u_ab¹): β + g₁ = ⅙;
* u^c = −(u_c, u_w³, u_ab²): −(−2β + g₂) = −⅔;
* d^c = −(u_c, u_w³, u_ab³): −(−2β + g₃) = +⅓.

Solución única: **β = −⅙, g = (⅓, ⅓, −⅔)**. Su norma: |y|² = 36β² + 6·Σg² = 1 + 4 = 5, así que
**k_Y = 2|y|² = 10 y sin²θ_W = k₂/(k₂ + k_Y) = 6/16 = 3/8**, con k₃ = k₂ = 6. Es la hipercarga de la
trinificación SU(3)_c × SU(3)_L × SU(3)_R con la tercera línea en el papel del Cartan de SU(3)_R. En
las 27 cargas de las familias da (3, 2)_{1/6} en las rebanadas 1 y 2, (3, 2)_{−5/6} en la 3,
(3, 1)_{2/3} en la 1 y 2 y (3, 1)_{−1/3} en la 3. (La hipercarga de R1985, Y = n_w/6 sola, tiene
|y|² = 1, k_Y = 2 y sin²θ_W = 3/4: para 3/8 hace falta la parte abeliana.)

**Lo que falta, dicho con precisión:** antitripletes zurdos de tipo −S27 (norma ⅓) en **dos rebanadas
abelianas distintas** (una con g = ⅓ para u^c, otra con g = −⅔ para d^c), en un sector con helicidad
zurda. Con ⟨θ⟩ y con ⟨θ⟩ × ⟨θ³_L⟩ solo hay una rebanada (R2123); con líneas de Wilson de orden 3, ninguna.

## 8. R2287: veredicto y siguiente paso

**Veredicto.** En el modelo de color con D₁ = 3 de N(D₄⁶), **ninguna línea de Wilson discreta de
orden 3 que actúe solo a la izquierda y conmute con el giro abre la puerta de los antiquarks manteniendo
k₃ = k₂ = 6**. Las que separan las líneas tienen que desplazar las tres (regla del 0 o 3) y rompen el
SU(3) de color; las que no separan dejan el candado intacto, θ² vacío y el color neto en 27 tripletes
sin antitripletes. La hipercarga con sin²θ_W = 3/8 existe (trinificación); lo que falta son los −S27
zurdos en dos rebanadas. Las líneas de orden 2 no cambian las clases módulo 3 (2c ≡ 0 obliga a c = 0), así
que lo mismo vale para órdenes 2, 3 y 6.

**Siguiente paso (idea por comprobar).** La única puerta que queda dentro de esta familia es poblar θ²
(o θ²k) con −S27 en dos rebanadas: (i) combinar k = θ³_L con una línea de Wilson que no separe (la
rebanada b₀ de θ²k podría moverse con g); (ii) líneas de Wilson con parte derecha (desplazamientos de
enrollamiento, que no son fases izquierdas y no entran en el truco de R1921); (iii) planos o elementos
donde J = (Γ^{θ²})* ∩ (I ⊗ ℚ) sea más grande que 2I*, el criterio limpio de que θ² pueda llevar carga.

## Callejones sin salida (aviso temprano)

* **D₁ = 12:** SO(7)₃ × SU(3)₁ × U(1), sin estados con carga de ambos: sin dobletes de quarks.
* **Línea de Wilson solo en la línea débil (o débil + abeliana):** prohibida por el acoplamiento de
  niveles (−1 no es cuadrado módulo 3).
* **Líneas que desplazan las tres líneas:** rompen el color a SU(2) × U(1).
* **Líneas que no separan:** θ² vacío, color neto 27 tripletes / 0 antitripletes.

## Referencias

* L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B 187 (1987) 25,
  doi:10.1016/0370-2693(87)90066-1 (líneas de Wilson discretas; citado de memoria).
* A. Borel, J. de Siebenthal, *Les sous-groupes fermés de rang maximum des groupes de Lie clos*, Comment.
  Math. Helv. 23 (1949) 200, doi:10.1007/BF02565599 (subálgebras de rango máximo: diagrama extendido).
* A. De Rújula, H. Georgi, S. L. Glashow, *Trinification of all elementary particle forces*, Fifth
  Workshop on Grand Unification (Providence, 1984) (la hipercarga de la trinificación; citado de memoria).
* P. Ginsparg, *Gauge and gravitational couplings in four-dimensional string theories*, Phys. Lett. B 197
  (1987) 139, doi:10.1016/0370-2693(87)90357-1 (1/g_a² = k_a/g², sin²θ_W = 3/8 con k_Y = 5/3 k₂).
* Notas previas: front-b-44 (R2120–R2127), front-a-21 (R1920–R1921), front-b-42 (R2040–R2045),
  front-b-41 (R2020–R2027), front-b-39 (R1980–R1987).

# Frente B-33 · El ℤ₂ que hace quiral el sector ⅓ es θ³ actuando en un solo lado

Registros R1730–R1736 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b33.py`](../src/strings4d/front_b33.py); pruebas:
[`tests/test_front_b33.py`](../tests/test_front_b33.py) (las rápidas tardan 1 min con una CPU; las del
motor exacto, unos 4 min más, con `STRINGS4D_SLOW=1`); informe completo:
[`scripts/front_b33_report.py`](../scripts/front_b33_report.py). Sin Lean. Continúa
[front-b-32](front-b-32.md) (R1727) y usa el motor de [front-a-3](front-a-3.md) y el modelo de
[front-b-24](front-b-24.md), [front-b-30](front-b-30.md) y [front-b-31](front-b-31.md). No toca la
demostración de R1525 (front-a-14), ni las familias GUT (front-a-15), ni Z6-I frente a Z6-II
(front-b-29).

## La idea en seis frases

1. **No existe un ℤ₂ que gire solo el plano ½ por la derecha.** Ninguna simetría de la red que
   conmute con θ separa el plano ½ del plano ⅙: el pegado del D₄ derecho los ata. *(Código: R1730.)*
2. **Así que el ℤ₂ que separa las dos helicidades de θ² es, salvo θ³, una simetría del lado
   izquierdo.** La más pequeña es exactamente **θ³ actuando solo a la izquierda** (k = θ³_L), y
   entonces θ³k = θ³_R es θ³ actuando solo a la derecha. *(Código: R1731.)*
3. **Con G = ⟨θ⟩ × ⟨k⟩ el sector ⅓ se vuelve quiral.** Sus 6 cargas conservan la multiplicidad 3 de
   los puntos fijos y ahora tienen **una sola helicidad** cada una: 2 zurdas y 4 diestras.
   La supersimetría N = 1 se mantiene. *(Motor exacto: R1732.)*
4. **Por tanto el no-go de front-b-32 se esquiva por donde se predijo.** En la lectura «color =
   puntos fijos» aparecen antitripletes 3̄ zurdos, y en la lectura «familias = puntos fijos»
   aparecen antiquarks zurdos con el 3 de los puntos fijos. *(Argumento sobre el código: R1733.)*
5. **El resto del espectro queda abierto.** Los sectores torcidos por k necesitan pares de elementos
   que no caben en ningún subgrupo cíclico. La construcción ingenua de esas trazas es coherente con
   las transformaciones modulares, pero falsa: predice momentos que no existen. *(Código, resultado
   negativo: R1734.)*
6. **El Yukawa ⅙ + ⅓ + ½ = 1 es real como regla, pero no distingue al top.** Es la regla de
   selección del lado derecho, y hay 14 canales θ · θ² · θ³ con carga conservada. Pero la simetría de
   los puntos fijos obliga a que la matriz de Yukawa sea de rango 3 (las tres familias con la misma
   intensidad), no de rango 1. *(Código: R1735; veredicto: R1736.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1730 | 32 involuciones de signo; el plano ½ nunca gira solo; solo θ³_R separa helicidades | código |
| R1731 | k = θ³_L: entera, conmuta con θ, orden 2, fija h₀ y todo L_ω; ⟨θk⟩, ⟨θ²k⟩ cierran | código |
| R1732 | θ² quiral bajo G: 6 cargas × 3, 2 zurdas + 4 diestras, 18 escalares | código (motor exacto) |
| R1733 | El no-go A/B de front-b-32 se esquiva: 3̄ zurdos con los puntos fijos | argumento sobre código |
| R1734 | La semilla ingenua Z(θ, k) cierra bajo SL(2, ℤ) pero no es la traza de k | código (negativo) |
| R1735 | Regla derecha ⅙ + ⅓ + ½ = 1; 14 canales; tensor de familia único y de rango 3 | código |
| R1736 | Veredicto sobre «el top es ⅙ + ⅓ + ½ = 1» y siguiente paso | argumento físico |

## 1. Lo básico

* **El modelo.** Es la cuerda heterótica de front-b-30: una red Γ de 28 dimensiones, 22 de ellas a
  la izquierda y 6 a la derecha, dividida por un giro θ de orden 6. A la izquierda θ tiene la forma
  6A; a la derecha gira tres planos con ángulos (⅙, ⅓, −½) de vuelta (Z6-II). Se añade además un
  desplazamiento h₀ de orden 3. Los estados de la cuerda cerrada que solo se cierra tras girar k
  veces forman el **sector θᵏ**.
* **Helicidad.** Un fermión en 4 dimensiones tiene helicidad −½ o +½. En el sector θ² el plano ½ no
  gira (2 · ½ = 1 vuelta entera), y sus dos modos cero dan dos estados de helicidad opuesta. Si los
  dos sobreviven con las mismas cargas, la pareja es **vectorial**: puede tener masa sin romper nada.
  Eso es lo que pasaba en front-b-30 (R1700).
* **Un ℤ₂ que separe helicidades.** Un giro de media vuelta (180°) del plano ½ a la derecha
  multiplica los dos estados por fases que difieren en un signo, −1. Si además ese giro es una
  simetría independiente, la proyección se queda con uno solo de los dos.
* **Por qué el giro tiene que conmutar con θ.** El grupo nuevo es G = ⟨θ⟩ × ⟨h⟩, de 6 × 2 = 12
  elementos, y tiene que ser abeliano para que cada sector esté bien definido.

## 2. R1730: qué ℤ₂ pueden existir

Parto Γ ⊗ ℚ en trozos ortogonales en los que θ actúa de forma pura (código `pieces`):

* **H**, el toro del plano ⅓ (izquierda y derecha juntas, Γ = H ⊕ Γ′);
* **B1₀, B1₁, B1₂**, las tres A₂(2) de I = Γ^θ (las U(1)⁶ de carga);
* **K₀, K₁, K₂**, donde θ = ω (rotación de 120°);
* **WLm** y **WL6**, las partes izquierdas donde θ = −1 y θ = ζ₆ (rotación de 60°);
* **WR1** y **WR3**, el D₄ derecho partido en el plano ⅙ y el plano ½.

Una involución de signos pone −1 en algunos trozos y +1 en el resto. Conmuta con θ porque cada trozo
es estable. Es una simetría de la cuerda si manda Γ en Γ. De las 2¹¹ = 2048 elecciones, **32**
cumplen eso, y forman un grupo generado por cinco: {B1₀, K₀}, {B1₁, B1₂, K₁, K₂}, {H}, {WLm, WL6} y
{WR1, WR3}.

**WR1 y WR3 siempre van juntos.** Para separarlos habría que tener 2·(parte en el plano ½) dentro de
Γ, y el pegado del D₄ lo impide. Así que la acción a la derecha (signos en los planos ⅙, ⅓, ½) solo
puede ser (+,+,+), (+,−,+), (−,+,−) o (−,−,−).

**El paso a espinores.** Girar media vuelta un número impar de planos da un elemento cuyo cuadrado es
(−1)^F en los fermiones: sería un ℤ₄, no un ℤ₂. Con un número par quedan (+,+,+) y (−,+,−). Y para
separar las helicidades de θ² hace falta −1 en el plano ½: solo queda **(−,+,−), que es la acción
derecha de θ³**.

Además, ninguna simetría de Γ puede mover el plano ½ a la derecha sin mover el ⅙. Una simetría debe
mandar el espacio derecho al espacio derecho. Debe conmutar con θ, y por eso actúa por ±1 en el plano
⅙ (las reflexiones no conmutan con un giro de 60°). Y en el plano ½ no puede ser una reflexión: el
determinante −1 cambiaría la quiralidad del espinor. Esa pregunta se reduce, pues, a los signos de
arriba.

**Conclusión.** Salvo multiplicar por θ³, el ℤ₂ que buscamos es una simetría del **lado izquierdo**.
El ℤ₂ «solo a la derecha» que pedía R1727 no existe; su papel lo hace θ³_R, que ya está en el
grupo. *(Código: `involution_census`; dentro de esta familia de involuciones de signo. Las que
permutan trozos, como B1₁ ↔ B1₂, no las he mirado.)*

## 3. R1731: el candidato mínimo, k = θ³ a la izquierda

Las involuciones izquierdas que fijan el desplazamiento h₀ son, dentro de las 32, solo la identidad
y **k = −1 en WLm ⊕ WL6**. (Las que tocan B1 cambian h₀ y además quitan bosones gauge de las U(1)⁶.)
Y resulta que k es exactamente θ³ restringido a la izquierda: θ³ vale −1 justo donde θ es −1 o ζ₆.
Por tanto:

  k = θ³_L,  θ³k = θ³_R,  G = ⟨θ⟩ × ⟨θ³_L⟩.

Es decir, **el ℤ₂ consiste en separar θ³ en su mitad izquierda y su mitad derecha**. Es el objeto más
pequeño posible: no añade ninguna red ni ningún desplazamiento nuevos. Comprobaciones (código
`k_checks`):

* k es entera, k² = 1 y conmuta con θ;
* p · kp es par para todo p de Γ, así que k se levanta con orden 2;
* θ³k no mueve ninguna coordenada izquierda: es θ³_R;
* k fija h₀, todo I (las U(1)⁶) y todo L_ω (H, K y la bola de líneas de Wilson B⁴). En
  particular conserva el plano derecho en W_R, en V_W y en P*, y deja intactas las raíces del
  D4_F de front-b-28.

Las trazas de G se reparten en tres subgrupos cíclicos de orden 6: ⟨θ⟩, ⟨θk⟩ y ⟨θ²k⟩. Con el motor
exacto (`front_a3.Orbifold`), los tres cierran bajo S y T con error menor que 10⁻¹²
(`engine(1).closure_defect()`, `engine(2).closure_defect()`). Cada elemento está ajustado en niveles
y sin taquiones posibles en su subgrupo, porque la supercarga de θ también es invariante bajo θ³_R.

## 4. R1732: el sector ⅓ se vuelve quiral

El sector θ² solo necesita pares cíclicos: todo elemento de G es de la forma θʲ o θʲk, y el par
(θ², g) siempre cae en uno de los tres subgrupos de arriba. La proyección es

  n(estado) = (1/12) Σ_{g ∈ G} Z(θ², g)  (el signo (−1)^F de los fermiones aparte).

La comprobé estado por estado: sale entera y no negativa. Las cargas U(1)⁶ de los tres motores se
llevan a la misma base de I. Resultado (`theta2_sector`):

| sector θ² | cargas | helicidades por carga | multiplicidad | escalares |
|---|---|---|---|---|
| solo ⟨θ⟩ (front-b-30) | 6 | las dos | 3 | 36 |
| G = ⟨θ⟩ × ⟨θ³_L⟩ | 6 | **una**: 2 cargas zurdas, 4 diestras | 3 | 18 |

Zurda quiere decir aquí la helicidad del sector θ (−½ en el convenio del motor).
**La multiplicidad 3 sobrevive**, porque k no toca H, donde viven los puntos fijos. Cada fermión
conserva su escalar compañero, así que N = 1 sigue intacta.

**Por qué funciona.** Antes, θ³ actuaba a la vez sobre la izquierda (emparejando los momentos y ↔
−y) y sobre la derecha (cambiando el signo de una helicidad). Por eso cada momento acababa con las
dos helicidades. Ahora θ³_R va por separado: actúa solo sobre los modos cero derechos y elige una
helicidad para cada estado izquierdo. Es la ruptura de la hipótesis «θ² vectorial» de front-b-32,
hecha con el objeto más pequeño posible.

## 5. R1733: el no-go de front-b-32 se esquiva

* **Lectura «color = puntos fijos»** (front-b-28/30). Los estados de θ² llevan la carga de
  Heisenberg 2, así que son 3̄ de su(3)_F. Ahora son quirales: 2 cargas con (3̄) zurdo y 4 con (3̄)
  diestro, que equivalen a (3) zurdos. Antes, R1724 decía «ningún 3̄ quiral». En G ya no es cierto.
  k deja intactos D4_F y su(3)_F, porque viven en L_ω.
* **Lectura «familias = puntos fijos»**. El sector ⅓ da campos zurdos con el 3 de los puntos fijos y
  la carga conjugada, que es lo que pide u^c. Es la puerta que R1725 cerraba con Z6 puro.

**La etiqueta de cada sector.** En G cada sector es (θ_L)^a (θ_R)^b con a ≡ b (mód 3). La carga de
Heisenberg (el 3 o el 3̄ de los puntos fijos) es a mód 3. La quiralidad la fija b: b = 1 y 5 tienen
una helicidad, y b = 2 y 4 ahora también se pueden separar.

**Una predicción del recuento de anomalías.** Supongo, como en R1724, que todo lo que no viene de
los puntos fijos tiene trialidad 0. Esos estados contribuyen a la anomalía de su(3)_F en múltiplos
de 9 (R1723). Cuento la anomalía de los campos zurdos, con A(3) = 1 y A(3̄) = −1:

* θ: 27 tripletes zurdos, +27 si sobreviven;
* el 10̄ sin torcer: −27, si sobrevive (k no lo toca);
* θ²: 2 cargas de (3̄) zurdo (−2) y 4 cargas de (3̄) diestro, que son (3) zurdos (+4): en total +2.

Como 27 es múltiplo de 9, lo calculado suma 2 (mód 9), sobrevivan o no las familias de θ. Un total
nulo exige que los sectores nuevos θk, θ²k y sus conjugados aporten ≡ −2 (mód 9). En particular,
**no pueden estar vacíos**. *(Argumento; esos sectores no están calculados.)*

## 6. R1734: lo que no está calculado, y por qué

Los sectores θ, θ³, θ⁵, k, θk, θ²k, θ³k, θ⁴k y θ⁵k necesitan trazas Z(g₁, g₂) en las que g₁ y g₂
tienen partes ℤ₂ × ℤ₂ distintas y no triviales, por ejemplo (θ, k). Esas trazas no salen de ningún
subgrupo cíclico: el motor de front-a-3 no las da.

Probé la construcción más simple. Tomé Z(θ, k) igual a Z(θ, 1), con −1 en los osciladores torcidos
de WLm y WL6, y con k actuando como una constante sobre los momentos y los puntos fijos. Después
generé su órbita bajo SL(2, ℤ) (48 pares) y la de Z(θ³, k) (6 pares).

* La órbita **cierra** (error 10⁻¹³) y el sector θ sale entero: con una fase conserva las 27 × 3
  familias y con la otra las quita todas.
* Pero es **falsa**. Su imagen Z(θk, θ⁻¹) pone estados sin masa en 156 claves que el sector θk del
  motor cíclico ⟨θk⟩ no tiene. El motor cíclico, con momentos en (Γ^{θk})* + h₀, solo tiene 26
  claves. La comprobación directa con la red lo confirma: con la norma de los estados sin masa y sin
  componente en WLm, hay 3 momentos en (Γ^{θk})* + h₀ frente a 81 en I* + h₀.

**Lectura.** k no es una constante sobre los estados fundamentales torcidos. En el módulo inducido de
Lepowsky, e^{kα} = e^{α} e^{kα−α} lleva un cociclo que depende de α. Eso mezcla la etiqueta de
momento con la de punto fijo, y la traza de k en cada momento puede valer 0, ±1 o ±3. Hasta
calcular esa acción no sé:

* si las 3 familias del sector θ sobreviven enteras, se parten en 2 + 1 o desaparecen;
* qué contienen θk, θ²k, θ³, k y θ³k;
* si se anulan las anomalías U(1)⁶ y su(3)_F.

## 7. R1735–R1736: el Yukawa ⅙ + ⅓ + ½ = 1

**Reglas de selección.** Un acoplamiento entre los sectores g₁, g₂, g₃ de G necesita g₁g₂g₃ = 1. En
G eso son **dos** reglas: la suma de las potencias izquierdas a y la de las derechas b, cada una
≡ 0 (mód 6). Q tiene el giro derecho ⅙ (b = 1), u^c el ⅓ (b = 2) y H el ½ (b = 3), y
1 + 2 + 3 = 6. A la izquierda caben cuatro asignaciones (`right_twist_triples`):

  (a₁, a₂, a₃) = (1, 2, 3), (1, 5, 0), (4, 2, 0), (4, 5, 3).

Así que **⅙ + ⅓ + ½ = 1 es exactamente la regla del lado derecho**, y vale en las cuatro. La primera
es θ · θ² · θ³, la de R1727. La regla de momentos H de los fermiones derechos también lo permite
(front_b12.h_momentum_channels: θ, θ² fermiones y θ³ bosón).

**Canales con carga.** Fermiones zurdos de θ (27 cargas) y de θ² (las 2 cargas zurdas). Bosones del
sector θ³ del modelo ⟨θ⟩ (37 cargas, candidatos, porque el θ³ de G no está calculado). La
conservación de las U(1)⁶ da **14 canales**: 12 de las 27 cargas de quark acoplan, y las 2 de
antiquark también (`yukawa_channels`).

**Estructura de familia** (`heisenberg_yukawa`). Q está en el 3 del grupo de Heisenberg de los puntos
fijos (carga 1) y u^c en el 3̄ (carga 2, R1720). H, en θ³, no ve los puntos fijos de H: lleva como
mucho un carácter. Para cada uno de los 9 caracteres posibles, el tensor invariante Y_{ff′} es
**único y de rango 3**: Y es proporcional a una matriz unitaria. Las tres familias acoplan con la
misma intensidad.

**Veredicto honesto (R1736).**

* **Real:** ⅙ + ⅓ + ½ = 1 es la regla de selección derecha del Yukawa quark–antiquark–Higgs. Con G,
  por primera vez, los dos fermiones son quirales y llevan los puntos fijos.
* **No real:** «el top es ⅙ + ⅓ + ½ = 1». La simetría Δ(27) de los puntos fijos da un Yukawa
  universal, de rango 3, no un top de rango 1. Romper esa degeneración pide lo mismo que en
  front-b-12/27: un Higgs localizado o módulos, y eso ya está cerrado con módulos naturales.
* **Abierto:** que el modelo completo sea consistente y anomaly-free, y que el θ³ de G contenga el
  Higgs.

## 8. Callejones sin salida (contados pronto)

* **«Un ℤ₂ que gire solo el plano ½ a la derecha»:** no existe en Γ (R1730). El pegado del D₄
  lo impide.
* **«Un ℤ₂ que gire H y el plano ½»** (signos (+,−,−)): tampoco existe. Con H girado, el número de
  planos derechos girados es impar y el elemento es un ℤ₄, cuyo cuadrado es (−1)^F.
* **«La traza de k en un sector torcido es una constante»:** falso (R1734). Cierra bajo SL(2, ℤ) y
  aun así no es la traza de k.
* **«El Yukawa ⅙ + ⅓ + ½ da un top de rango 1»:** no con H ciego a la familia (R1735).

## 9. Siguiente paso (el más prometedor)

1. **Calcular la acción de k = θ³_L en los sectores torcidos θ y θ³** con el módulo inducido de
   Lepowsky (Bakalov–Kac, math/0402315): la fase del cociclo ε(α, kα − α) en cada clase de
   Γ/(1 − θ)Γ. Con eso las dos semillas Z(θ, k) y Z(θ³, k) quedan fijadas, sus órbitas dan los 12
   sectores, y se puede contestar: ¿sobreviven las 3 familias?, ¿qué traen θk y θ²k?, ¿se anulan
   las anomalías? La prueba de soporte de R1734 sirve de control: la imagen en θk debe caer en las 26
   claves del motor cíclico.
2. Si el modelo cierra, mirar con su(3)_F (en V_W o P*) si θ da Q-tripletes y θ²/θ²k da u^c-antitripletes
   con anomalía neta cero. Es la pregunta 2 de esta tarea, que aquí queda contestada solo para θ².

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551
  (trazas torcidas y degeneraciones; sin arXiv).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315 (el
  módulo inducido y la acción de automorfismos que conmutan).
* C. Dong, H. Li, G. Mason, *Modular-invariance of trace functions in orbifold theory and generalized
  moonshine*, arXiv:q-alg/9703016 (trazas Z(g, h) para pares que conmutan).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020 (el Δ(27) de los puntos fijos y la estructura de los
  Yukawas).

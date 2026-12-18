# Frente B-34 · θ³ a la izquierda sobre los estados torcidos: el modelo ℤ₆ × ℤ₂ completo, sin anomalías y con 27 tripletes netos

Registros R1740–R1747 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b34.py`](../src/strings4d/front_b34.py); pruebas:
[`tests/test_front_b34.py`](../tests/test_front_b34.py) (las rápidas tardan 30 s con una CPU; las del
motor exacto, unos 5 min más, con `STRINGS4D_SLOW=1`); informe:
[`scripts/front_b34_report.py`](../scripts/front_b34_report.py) (con `--full` repite también la
búsqueda completa, una hora más). Sin Lean. Continúa [front-b-33](front-b-33.md) (R1730–R1736) y usa el
motor exacto de [front-a-3](front-a-3.md). No toca E8³(a), las familias GUT, Z6-I frente a Z6-II ni
N(A₅⁴D₄).

## La idea en siete frases

1. **La traza de k = θ³_L en un sector torcido no es una constante: es una fase cuadrática en el
   momento.** Sale de las reglas de Bakalov–Kac para los módulos torcidos de un álgebra de vértices
   de red. Es exactamente lo que fallaba en R1734. *(Derivación + código: R1740.)*
2. **Las tres familias de los puntos fijos nunca se parten en 2 + 1.** k no toca el toro H donde viven
   los puntos fijos, y la parte restante de la red tiene un único estado fundamental por momento. Así
   que k actúa igual sobre los tres puntos fijos: sobreviven los tres o ninguno. *(Código: R1740.)*
3. **Las comprobaciones eligen una única solución.** Se exige que cada traza viva dentro de los estados
   que realmente existen en su sector (la prueba de soporte de R1734, ahora sobre las 54 trazas). Así
   quedan una fase para el sector θ y una para el θ³. La integralidad fija después las dos constantes,
   salvo el signo de torsión discreta. *(Código: R1741, R1742.)*
4. **El modelo completo existe y no tiene anomalías.** Los 12 sectores dan números enteros y no
   negativos. La invariancia modular cierra con error de 10⁻¹³, se conserva N = 1, y las anomalías
   U(1)⁶ cúbicas y gravitacionales se anulan exactamente (torsión +). *(Código: R1743.)*
5. **De las 27 cargas del sector θ sobreviven 17, y el nuevo sector θk aporta 10.** Todas son zurdas y
   llevan los tres puntos fijos. El sector ⅓ es quiral (θ² y θ²k), pero en la lectura «color = puntos
   fijos» sus tripletes y antitripletes zurdos se compensan: 6 y 6. *(Código: R1743, R1744.)*
6. **El número neto de tripletes sigue siendo 27 = 3 · 9, no 3.** La regla «múltiplo de 9» de R1723
   se cumple, y la otra torsión da el mismo 27 (23 + 4). *(Código: R1744, R1745.)*
7. **Veredicto.** ⟨θ⟩ × ⟨θ³_L⟩ es un modelo consistente y quiral: un paso real de la línea 6A limpia.
   Pero no lleva al contenido del Modelo Estándar con «color = puntos fijos»: el 27 está protegido
   por la regla del 9. *(Argumento sobre código: R1747.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1740 | Traza de θ³_L en θ y θ³: fase cuadrática (Bakalov–Kac); familias enteras o nada | código + derivación |
| R1741 | Soporte en las 54 trazas: una sola fase por semilla (8 → 2 de 64; 13 de 1024 → 1) | código |
| R1742 | Integralidad de los 12 sectores: (c₁, c₃) = (ω, 1) o (−ω, −1) (torsión discreta) | código |
| R1743 | Espectro completo (torsión +): N = 1, sin anomalías U(1)⁶, 17 + 10 cargas zurdas × 3 | código |
| R1744 | Lectura color = puntos fijos: 27 tripletes zurdos de ⅙; el ⅓ da 6 3̄ y 6 3 (neto 0) | código + lectura |
| R1745 | Torsión −: un U(1) anómalo con forma de Green–Schwarz; 10 + 13 cargas; 4 vectores en k | código |
| R1746 | Yukawas ⅙ + ⅓ + ½ = 1 con el espectro real: 42 canales en 4 asignaciones | código |
| R1747 | Veredicto: modelo consistente, paso real; sin 3 neto en la lectura de color | argumento físico |

## 1. Lo básico

* **El modelo.** Es el de front-b-33. Una cuerda heterótica sobre una red Γ de 28 dimensiones (22 a la
  izquierda y 6 a la derecha), par y unimodular. Se divide por un giro θ de orden 6 (6A a la izquierda,
  Z6-II a la derecha) con un desplazamiento h₀ de orden 3, y además por k = θ³_L: media vuelta de los
  bosones izquierdos que θ gira 180° o 60° (los trozos WLm y WL6). El grupo es G = ⟨θ⟩ × ⟨k⟩, con
  12 elementos θʲkˡ.
* **Las trazas Z(g₁, g₂).** La función de partición de un orbifold es una suma de trazas: se cuentan los
  estados del sector torcido por g₁ (cuerdas que se cierran tras aplicar g₁) con g₂ insertado. Con g₂
  insertado, cada estado cuenta con el autovalor de g₂. La proyección del sector g₁ es

    n(estado) = (1/12) · Σ_{g₂ ∈ G} Z(g₁, g₂),

  y tiene que salir entera y no negativa. Las trazas se transforman entre sí por S (τ → −1/τ, que
  cambia (g₁, g₂) por (g₂, g₁⁻¹)) y por T (τ → τ + 1, que cambia (g₁, g₂) por (g₁, g₁g₂)).
* **Lo que faltaba.** Hay 144 pares. Los 90 «cíclicos» (g₁ y g₂ potencias de un mismo elemento) los
  calcula el motor de front-a-3. Los otros 54 forman dos órbitas, la de (θ, k), con 48 pares, y la de
  (θ³, k), con 6. Basta conocer **dos trazas semilla**, Z(θ, k) y Z(θ³, k): cuánto vale k sobre los
  estados de los sectores θ y θ³.
* **El estado fundamental torcido.** En el sector θ cada momento p (un vector de I* + h₀, la red dual
  de la parte fija I = U(1)⁶) lleva d estados fundamentales. d se llama el **defecto**, y d² es igual a
  |det′(1 − θ)| / det I. Aquí d² = 15552 / 1728 = 9, así que d = 3: los **tres puntos fijos** del toro H.

## 2. R1740: la traza de k es una fase cuadrática

**Por qué no es una constante.** En el módulo torcido, cada vector α de la red actúa con un operador
U_α que suma π₀(α) al momento (π₀ es la proyección sobre la parte fija). Bakalov y Kac
(arXiv:math/0402315, §4) dan dos reglas:

* producto: U_α U_β = ε(α, β) B_{α,β}⁻¹ U_{α+β} (su ec. 4.42);
* conmutador: si π₀(β) = 0, U_β U_γ U_β⁻¹ U_γ⁻¹ = exp 2πi ((1 − θ)⁻¹β | γ) (su ec. 4.44, para una red
  par).

k conmuta con θ y fija h₀, así que lleva el módulo torcido en sí mismo y actúa con un operador K que
cumple K U_α K⁻¹ = s(α) U_{kα}. Como k fija I, K no cambia el momento: K|p⟩ = c(p)|p⟩. Escribiendo
U_{kα} = (fase) · U_β U_α con β = kα − α = −2 π_W(α) (π_W es la proyección sobre WLm ⊕ WL6), se obtiene

  c(p + π₀α) / c(p) = A(α) · exp 2πi (f(α) | p),

con f(α) = −π₀(λ) y λ cualquier vector de Γ cuya parte móvil sea (1 − θ)⁻¹β. El factor
exp 2πi(f | p) **depende de p**: c no es una constante, es una **fase cuadrática** en el momento. La
prueba ingenua de R1734 tomaba c constante, y por eso fallaba.

**Lo que se comprueba con código** (`twist_data`):

* para los 28 vectores de la base existe ese λ (sector θ y sector θ³);
* f está bien definida: vale 0 (módulo I) sobre los vectores con π₀ = 0;
* la forma Φ_ij = (f(e_i) | e_j) es simétrica módulo 1 y toma valores en ½ℤ.

Que Φ sea semientera es justo lo que pide K² = constante (K² conmuta con todo y, por el lema de Schur,
es un número). Por tanto c(p) = c₀ · (±1), con un signo que es una **forma cuadrática sobre F₂**. Las
elecciones posibles de la parte lineal (los «refinamientos») forman un sistema afín sobre F₂: hay
**64** para θ y **1024** para θ³.

**Las familias, enteras o nada.** Γ = H ⊕ Γ′ (suma ortogonal) y k = 1 sobre H (`fixed_points_untouched`).
El estado fundamental de θ se factoriza como (3 puntos fijos de H) ⊗ (parte de Γ′), y el defecto de Γ′
es d² = 9/9 = 1. Así que K actúa sobre los tres puntos fijos con un mismo número. **Las tres familias de
cada carga sobreviven juntas o desaparecen juntas: nunca 2 + 1.** En el sector θ³ (d² = 4096/1024 = 4,
d = 2) también se comprueba que (k − 1)Γ cae en (1 − θ³)Γ, así que K es un número por momento.

## 3. R1741: la prueba de soporte elige una única fase

**La prueba.** Toda traza Z(g₁, g₂) es una suma sobre los estados del sector g₁. Por eso solo puede
tener términos en los estados que de verdad existen en ese sector, y esos los da el motor cíclico de
g₁. Esto se comprueba en el nivel sin masa (`orbit_support`).

* **Semilla θ.** Con la prueba de R1734 sobre una sola imagen, Z(θk, θ⁻¹), pasan 8 de los 64
  refinamientos (la semilla constante dejaba 156 estados fuera; estos 8, ninguno). Con la prueba sobre
  los **48** pares de la órbita, pasan **2**. La órbita cierra bajo S y T con error 1,2 · 10⁻¹³.
* **Semilla θ³.** Hay dos imágenes que se pueden comprobar: S → Z(k, θ³), que debe caer en el sector k
  (motor ⟨θ²k⟩), y ST → Z(θ³k, θ³), en el sector θ³k (motor ⟨θk⟩). Pasan **13** de 1024, y los 13
  pasan también la prueba sobre los 6 pares (cierre 1,8 · 10⁻¹⁴).

## 4. R1742: la integralidad fija las constantes

Con c₁ = c₀ de la órbita de θ y c₃ = c₀ de la de θ³, se piden enteros no negativos en todos los sectores
(`admissible_c`, recorriendo las raíces duodécimas de la unidad):

* el sector θ admite c₁ = ω = e^{2πi/3} o c₁ = −ω para cualquiera de las fases que quedan;
* los sectores θ³, k y θ³k solo salen enteros con **una** de las 2 fases de θ y **una** de las 13 de
  θ³ (`EPS1`, `EPS3`), y entonces c₃ = 1 si c₁ = ω, y c₃ = −1 si c₁ = −ω.

Las dos soluciones (ω, 1) y (−ω, −1) se diferencian en el signo de k en todos los sectores torcidos.
Es la **torsión discreta** de ℤ₆ × ℤ₂ (H²(G, U(1)) = ℤ₂). Los 12 sectores salen enteros en las dos.
Además, ninguno de los 10 vecinos de `EPS3` pasa las pruebas (`neighbours3`). **Dentro de la estructura
de Bakalov–Kac, la solución es única salvo la torsión.**

## 5. R1743: el espectro completo (torsión +)

Estados sin masa por sector. Zurdo = helicidad −½ (la del sector θ). Cada fermión tiene un escalar
compañero, así que N = 1 se conserva. Los únicos bosones gauge son los 6 de U(1)⁶, del sector sin
torcer.

| sector | giro derecho | zurdos | diestros | cargas | multiplicidad |
|---|---|---|---|---|---|
| θ | ⅙ | 51 | 0 | 17 | 3 |
| θk | ⅙ | 30 | 0 | 10 | 3 |
| θ² | ⅓ | 6 | 12 | 6 | 3 |
| θ²k | ⅓ | 12 | 6 | 6 | 3 |
| θ³ | ½ | 25 | 25 | 20 | 1 o 2 |
| θ³k | 0 | 26 | 26 | 17 | 1, 2 o 6 |
| k | 0 | 6 | 6 | 1 | 2 o 4 |

(θ⁵, θ⁴, θ⁵k y θ⁴k son los conjugados CPT de θ, θ², θk y θ²k.) **Anomalías:** los tensores
Σ n q_i q_j q_k y Σ n q_i de las U(1)⁶ son **exactamente cero**. Es una comprobación independiente de
todo lo anterior: un error de fase en las trazas casi nunca da anomalía nula. En total quedan 90
fermiones quirales netos.

**Respuesta a la pregunta de las familias.** En el sector θ, **17 de las 27 cargas** sobreviven con sus
tres puntos fijos y 10 desaparecen enteras. El nuevo sector θk trae **10 cargas más**, también con tres
puntos fijos. 17 + 10 = 27.

## 6. R1744: la lectura «color = puntos fijos»

La carga de Heisenberg de un sector θʲkˡ es j mód 3, porque k no toca H: 3 si j = 1, 4 y 3̄ si
j = 2, 5 (R1720). Contando tripletes zurdos (un estado diestro cuenta como su conjugado zurdo):

* **⅙ (θ, θk):** 17 + 10 = **27 tripletes 3 zurdos**, candidatos a Q;
* **⅓ (θ², θ²k):** θ² da 2 antitripletes 3̄ zurdos y 4 tripletes 3; θ²k da 4 antitripletes 3̄ y 2
  tripletes 3. En total, **6 antitripletes zurdos (candidatos a u^c, d^c) y 6 tripletes**: neto 0;
* la anomalía de los puntos fijos suma 27 + 0 = 27 = 3 · 9. Cumple la regla «múltiplo de 9» (R1723),
  que solo usa que lo demás tiene trialidad 0. En front-b-30 el 10̄ sin torcer aportaba −27; k no
  toca L_ω, donde vive su(3)_F.

**Corrección de R1733.** R1733 suponía que las 27 cargas de θ sobrevivían y predecía que θk y θ²k
aportarían ≡ −2 (mód 9). Sobreviven 17, y θk, θ²k aportan 10 − 2 = 8 ≡ −1 (mód 9). La regla de fondo, el
total ≡ 0 (mód 9), sí se cumple.

**¿3 netos?** No. Hay tripletes quirales Q de ⅙ y antitripletes u^c de ⅓, como se pedía, pero el
número neto es 27, no 3, y en el sector ⅓ los 3̄ van acompañados de otros tantos 3.

**Lectura «familias = puntos fijos».** Cada una de las 17 + 10 cargas de ⅙ y de las 2 + 4 cargas zurdas
de ⅓ viene en tres copias, una por punto fijo. La ranura u^c (la carga conjugada de los puntos fijos),
que estaba cerrada en Z6 (R1725), queda abierta.

## 7. R1745: la otra torsión

Con (c₁, c₃) = (−ω, −1) el modelo también es entero en los 12 sectores. θ conserva 10 cargas y θk 13
(10 + 13 = 23). θ² y θ²k dan 4 antitripletes 3̄ zurdos y 8 tripletes 3, así que la anomalía de los
puntos fijos suma 23 + 4 = **27** otra vez. El sector k trae 4 vectores neutros más. Las anomalías U(1)⁶
no se anulan, pero tienen la forma de Green–Schwarz de **un solo U(1) anómalo**: A(x) = κ · L(x) · |v|²,
con κ = ¼ en todas las direcciones probadas. Es la relación universal Tr Q³ / (3k) = Tr Q / 24 con
nivel k = 2|v|². Es una variante consistente y menos limpia.

## 8. R1746: los Yukawas ⅙ + ⅓ + ½ = 1 con el espectro real

La regla derecha de R1735 deja cuatro tríos de sectores. Con el espectro de G (Q y u^c fermiones zurdos,
H escalar) y conservando la carga U(1)⁶:

| trío | Q | u^c | H | canales |
|---|---|---|---|---|
| θ · θ² · θ³ | 17 | 2 | 20 | 8 |
| θ · θ²k · θ³k | 17 | 4 | 17 | 16 |
| θk · θ² · θ³k | 10 | 2 | 17 | 6 |
| θk · θ²k · θ³ | 10 | 4 | 20 | 12 |

En total hay 42 canales. Sustituyen a los 14 de R1735, que usaban el θ³ de ⟨θ⟩ como candidato. La
estructura de familia (rango 3, universal) de R1735 no cambia, porque H sigue sin ver los puntos fijos.

## 9. R1747: veredicto

* **Real (código):** el modelo ⟨θ⟩ × ⟨θ³_L⟩ sobre Leech está **completo y es consistente**. Tiene los 144
  pares, invariancia modular a 10⁻¹³, los 12 sectores enteros, N = 1 y anomalías U(1)⁶ nulas. Es el
  primer orbifold no cíclico de la línea 6A calculado entero. El 3 de los puntos fijos sobrevive y el
  sector ⅓ es quiral.
* **Real (código):** las familias de los puntos fijos van siempre enteras (3 o 0). Lo garantiza la
  estructura: k = 1 sobre H.
* **No:** «Q de ⅙ y u^c de ⅓ con 3 netos». Con color = puntos fijos, el neto es 27 = 3 · 9 en las dos
  torsiones, y el sector ⅓ es vectorial en trialidad. La regla del 9 protege el 27: cualquier ℤ₂ que no
  toque H deja la anomalía de los puntos fijos en un múltiplo de 9. Para llegar a 3 hace falta trialidad
  distinta de 0 fuera de los puntos fijos, es decir, abandonar «color = puntos fijos».
* **Abierto:** la lectura «familias = puntos fijos» con un grupo gauge mayor. k fija L_ω y la bola de
  Wilson B⁴, así que los módulos que llevan a su(3)_W y a P* sobreviven en G.

## 10. Callejones sin salida (contados pronto)

* **«k es una constante sobre los estados torcidos»:** falso (R1734, ahora explicado por R1740). Es
  una fase cuadrática.
* **«Con la prueba de soporte en una sola imagen basta»:** no. De las 8 fases que la pasan, 6 fallan
  en otros pares de la órbita, por ejemplo en Z(k, θ).
* **«Las familias se pueden partir 2 + 1 con un ℤ₂ izquierdo»:** imposible mientras el ℤ₂ no toque H.
* **«El sector ⅓ quiral da antiquarks netos»:** no. En la lectura de color sus 3̄ y sus 3 zurdos se
  compensan (6 y 6).

## 11. Siguiente paso (el más prometedor)

Seguir con G en la lectura «familias = puntos fijos». k fija la bola de Wilson B⁴ y L_ω, así que se
puede llevar el espectro de G a los puntos V_W y P*, donde U(1)⁶ crece hasta su(3)_W y otros grupos
(front-b-28/31). Allí se leería qué representaciones forman las 17 + 10 cargas de ⅙ y las 2 + 4 de ⅓:
¿un SU(3) × SU(2) × U(1) con tres copias por punto fijo? Técnicamente basta repetir
`sector_parts` con la red de cada punto: las fases `EPS1` y `EPS3` no dependen de esos módulos.

## Referencias

* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315 (§4: los
  operadores U_α, ecs. 4.30, 4.42–4.44; el defecto, ec. 4.53; la clasificación, Teorema 4.2).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551 (sin
  arXiv).
* C. Dong, H. Li, G. Mason, *Modular-invariance of trace functions in orbifold theory and generalized
  moonshine*, arXiv:q-alg/9703016 (trazas Z(g, h) para pares que conmutan).
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592 (la
  torsión discreta; sin arXiv).

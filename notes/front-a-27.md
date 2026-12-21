# Frente A-27 · El mapa de niveles: qué da cada nivel k = 1, 2, 3, 6

Registros R2180–R2187 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a27.py`](../src/strings4d/front_a27.py); pruebas:
[`tests/test_front_a27.py`](../tests/test_front_a27.py) (las rápidas, 1 s; `STRINGS4D_SLOW=1` añade
la fila de nivel 6 comprobada en las redes de M24 y N(D₄⁶), unos 45 s). Sin Lean. Generaliza
R2100–R2106 ([front-a-24.md](front-a-24.md)) y el candado de trialidad R2021/R2043
([front-b-41.md](front-b-41.md), [front-b-42.md](front-b-42.md)).

## Resumen en siete frases

1. **Qué k_Y permite cada nivel (R2180).** Con SU(3) y SU(2) de nivel k (k₂ = k₃ = k), una red
   gauge par da k_Y ∈ 4ℕ − 7k/3: nivel 1 {5/3, 17/3, …}, nivel 2 {10/3, 22/3, …}, nivel 3
   {1, 5, 9, …}, nivel 6 {2, 6, 10, …}. **El valor «GUT» 5k/3 está permitido en todos los
   niveles** (|φ_Y|² = 2k, par), y es el 1.º, 1.º, 2.º y 3.º de la lista. *(Papel + código.)*
2. **Qué es el vector tipo X en cada nivel (R2181).** x_X = a₁ + a₂ − φ_Y/k tiene norma 2/k y peso
   conforme mínimo h_X = 1, 53/80, 23/45, 269/864 en k = 1, 2, 3, 6. El flujo espectral e^{iφ_Y·X},
   que la integralidad de las cargas pone en la teoría, tiene peso k: **solo en nivel 1 es una
   corriente (el bosón X, SU(5) forzado)**; en nivel k ≥ 2 es la «potencia k-ésima» de un X y no
   obliga a nada. *(Papel + código.)*
3. **Qué representaciones caben y qué fuerza la anomalía (R2182).** Nivel 1: solo 1 y 3 (y 3̄) de
   color, la anomalía SU(3)³ obliga a tantos antitripletes netos como tripletes: **los antiquarks
   están garantizados**. Nivel ≥ 2: sextetes (anomalía 7), y en nivel ≥ 3 decupletes (27) y 15
   (14), pueden cancelarla en su lugar. *(Código.)*
4. **El candado de trialidad en general (R2183).** Si la trialidad de color es constante en cada
   sector de un orbifold Z_N (estados con y sin masa), es un homomorfismo: **t(j) = j·t₁ (mód 3)**,
   posible solo si 3 divide a N. Entonces ningún bosón gauge (sector 0) tiene color triplete y el
   X nunca es bosón: 5k/3 sin GUT en cualquier nivel. **En nivel 1 el candado es imposible** (el
   covector de color ω tiene norma ⅔ y no está en la red autodual). *(Papel + código.)*
5. **Dónde van quarks y antiquarks (R2184).** Con candado: Q en los sectores con j·t₁ ≡ 1, u^c y d^c
   en los de j·t₁ ≡ 2, leptones y Higgs en j ≡ 0 (mód 3). **Z3: no-go** (solo θ¹ da campos
   izquierdos con color, así que nunca hay Q y u^c a la vez). **Z6-I:** Q en θ¹, u^c en θ², ambos
   quirales automáticamente. **Z6-II:** Q en θ¹ (o θ⁴), u^c solo en θ², que tiene un toro fijo:
   la quiralidad no es automática. *(Código + papel.)*
6. **El enunciado limpio (R2185).** Para familias en los puntos fijos (θ¹, Z6-II, que es el que da
   3 netas, R1764): el Modelo Estándar quiral existe **si y solo si el sector θ² tiene quiralidad
   neta de antitripletes** (o la anomalía la pagan sextetes); y entonces el Yukawa está en los
   sectores (1, 2, 3): **⅙ + ⅓ + ½ = 1**. *(Argumento sobre piezas comprobadas.)*
7. **El mapa (R2186–R2187).** Coste: α_cuerda = k·α_U (0,041, 0,082, 0,123, 0,247) y M_cuerda crece
   como √k (3,8, 5,4, 6,6, 9,3 · 10¹⁷ GeV). **Niveles mixtos k₂ ≠ k₃ no ajustan los acoplamientos
   medidos** (MSSM, un lazo): solo k₂ = k₃. **El más prometedor: nivel 6** — el único donde el
   candado ya existe (modelos de puntos fijos), da 5/3 sin GUT, cargas enteras y el Yukawa
   ½ + ⅓ + ⅙; le falta una sola cosa: θ² quiral. *(Código + argumento.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2180 | k_Y permitidos por nivel (y mixtos); 5k/3 siempre permitido, |φ_Y|² = 2k | papel + código |
| R2181 | x_X = a₁ + a₂ − φ_Y/k: norma 2/k, peso h_X; el flujo de φ_Y pesa k: bosón X forzado solo en k = 1 | papel + código |
| R2182 | representaciones sin masa por nivel; anomalía: antiquarks garantizados solo en nivel 1 | código |
| R2183 | candado ⇒ t(j) = j t₁, 3 \| N, X nunca bosón gauge; imposible en nivel 1 | papel + código |
| R2184 | colocación con candado: Z3 no-go; Z6-I automático; Z6-II necesita θ² quiral | código + papel |
| R2185 | enunciado limpio en nivel 6 (puntos fijos): MS quiral ⇔ θ² quiral en antitripletes; Yukawa (1, 2, 3) | argumento |
| R2186 | coste: α_cuerda = k α_U, M_cuerda ∝ √k; niveles mixtos no ajustan (MSSM y MS, un lazo) | código |
| R2187 | el mapa k = 1, 2, 3, 6, contrastado con E₈³(a)/MODEL_B (k = 1) y M24, N(D₄⁶) (k = 6); el mejor: nivel 6 | código + argumento |

## 1. Lo básico

* **Nivel.** Un grupo como SU(3) puede aparecer en la cuerda «de nivel k»: sus corrientes cumplen
  un álgebra con un número entero k delante. En una red, eso se ve en que sus raíces miden 2/k en
  vez de 2. Consecuencia física directa: las constantes de acoplamiento cumplen k_a·g_a² = g²_cuerda,
  así que un grupo de nivel k es k veces más débil que la cuerda.
* **El vector de carga** (front-a-24): φ_Y = Y + T₃ + ω, con φ_Y·p = Q + t/3 para todo estado de
  momento p (t = trialidad: 1 para un triplete de color, 2 para un antitriplete, 0 sin color).
  Su norma: |T₃|² = k₂/2, |ω|² = 2k₃/3, |Y|² = k_Y/2, así que **k_Y = 2|φ_Y|² − k₂ − 4k₃/3**.
* **La condición.** Si todo estado sin color tiene carga entera, φ_Y·p es entero para todo p, y φ_Y
  está en la red gauge, que es par: |φ_Y|² ∈ {2, 4, 6, …}. Ejemplo en nivel 1:
  k_Y = 2·2 − 1 − 4/3 = 4 − 7/3 = 5/3.

## 2. R2180: qué k_Y permite cada nivel

Con k₂ = k₃ = k: |c|² = k/2 + 2k/3 = 7k/6 y k_Y = 2|φ_Y|² − 7k/3 con |φ_Y|² par, o sea
**k_Y ∈ 4ℕ − 7k/3**, positivo:

| k | 7k/3 | k_Y permitidos | 5k/3 | posición de 5k/3 | |φ_Y|² en 5k/3 |
|---|---|---|---|---|---|
| 1 | 7/3 | 5/3, 17/3, 29/3, … | 5/3 | 1.º | 2 |
| 2 | 14/3 | 10/3, 22/3, 34/3, … | 10/3 | 1.º | 4 |
| 3 | 7 | 1, 5, 9, … | 5 | 2.º | 6 |
| 6 | 14 | 2, 6, 10, … | 10 | 3.º | 12 |

**5k/3 siempre está permitido:** 3·(5k/3) + 3k + 4k = 12k ≡ 0 (mód 12). Es lo esperado (SU(5) de
nivel k contiene el Modelo Estándar con esas cargas), pero ahora con la cuenta de por qué.

Niveles mixtos (k₂ ≠ k₃), por la misma congruencia 3k_Y + 3k₂ + 4k₃ ≡ 0 (mód 12): por ejemplo
(k₂, k₃) = (1, 3) da {3, 7, 11, …} y (3, 2) da {7/3, 19/3, …} (tabla completa en `allowed`).

## 3. R2181: el vector tipo X, nivel a nivel

**El vector.** x_X, con cargas (3, 2)_{−5/6}, es x_X = a₁ + a₂ − φ_Y/k (para k_Y = 5k/3): el trozo
de color a₁ + a₂ − ω/k = (2a₁ + a₂)/3 es un peso de triplete, el de SU(2) es −T₃/k = −b/2 y el de Y
es −Y/k. Norma: |a₁ + a₂|² + |φ_Y|²/k² − 2(a₁ + a₂)·φ_Y/k = 2/k + 2k/k² − 2/k = **2/k**.

**Su peso.** Un estado con esas cargas tiene peso conforme al menos h_X = C₂(3)/(k+3) + C₂(2)/(k+2)
+ Y²/k_Y, con C₂(3) = 4/3, C₂(2) = 3/4, Y = −5/6:

| k | 1 | 2 | 3 | 6 |
|---|---|---|---|---|
| norma de x_X | 2 | 1 | ⅔ | ⅓ |
| h_X | 1/3 + 1/4 + 5/12 = **1** | 53/80 | 23/45 | 269/864 ≈ 0,31 |
| peso del flujo e^{iφ_Y·X} | 1 | 2 | 3 | 6 |

**Qué significa.** La integralidad de las cargas hace del flujo e^{iφ_Y·X} un operador local de la
teoría, de peso |φ_Y|²/2 = k. En nivel 1 pesa 1: **es una corriente, el bosón X**, y SU(5) está
forzado (R2101). En nivel k ≥ 2 pesa k: es el producto de k bosones X (la componente extrema de
la potencia k-ésima de una corriente X de SU(5)_k), y su existencia no obliga a que exista la
corriente de peso 1. Por tanto, en nivel ≥ 2 el estado X:
* es bosón gauge **solo si** el modelo tiene SU(5)_k entero (no forzado);
* puede ser materia sin masa (h_X < 1, cabe en un sector torcido) o masiva;
* en los modelos con candado (§5) nunca es bosón gauge.

## 4. R2182: representaciones sin masa y anomalía

Para SU(3) de nivel k caben las representaciones de etiquetas de Dynkin (a, b) con a + b ≤ k, y
para estar sin masa h = C₂/(k + 3) ≤ 1 (C₂(a, b) = (a² + b² + ab + 3a + 3b)/3). Anomalía cúbica
A(a, b), con A(3) = 1:

| k | SU(3) sin masa (dimensiones) | SU(2) (isospín máximo) | anomalías ≠ ±1 que aparecen |
|---|---|---|---|
| 1 | 1, 3, 3̄ | ½ | ninguna |
| 2 | + 6, 6̄, 8 | 1 | 6: 7 |
| 3 | + 10, 15 | 3/2 | 10: 27, 15: 14 |
| 6 | + 24, 27 | 2 | 24: 64 |

**Lectura.** La anomalía SU(3)³ se cancela siempre (consistencia de la cuerda). En nivel 1 solo
cuentan 3 y 3̄, así que *n(3̄) neto = n(3) neto*: si hay quarks quirales, hay antiquarks quirales.
**En nivel ≥ 2 no**: 3 familias de Q (6 tripletes) pueden cancelarse con sextetes en vez de con
u^c, d^c. Es justo lo que pasa en el modelo D₁ = 6 de front-b-42 (los sectores θ²/θ⁴ solo llevan
esquinas de sextete).

## 5. R2183: el candado de trialidad, en general

**Lema.** Sea un orbifold Z_N cuyos bosones gauge están todos en el sector sin torcer (cierto si cada
sector torcido gira el espacio interno de los modos derechos, como en Z3, Z6-I y Z6-II). Si la
trialidad t es la misma para todos los estados de cada sector θ^j (con y sin masa), entonces:

1. **t(j) = j·t₁ (mód 3).** *Prueba:* al fusionar un estado de θ^i con uno de θ^j sale uno de
   θ^{i+j}, y la trialidad se suma; una función aditiva de ℤ_N a ℤ₃ es j ↦ j·t(1). Además
   N·t₁ ≡ 0 (mód 3), así que **3 divide a N** si t₁ ≠ 0.
2. **El X nunca es bosón gauge**, en ningún nivel: tiene t = 1 y los bosones viven en θ⁰, con t = 0.
3. **Las reglas de selección coinciden:** j₁ + j₂ + j₃ ≡ 0 (mód N) implica t₁ + t₂ + t₃ ≡ 0
   (mód 3): todo acoplamiento permitido por el orbifold conserva el color trivialmente.

**En nivel 1 es imposible.** Con raíces de color de norma 2 dentro de una red par autodual Γ (las
hipótesis de R2101: el giro solo actúa a la derecha), el sector sin torcer tiene estados masivos
en todo vector de Γ, y su trialidad es ω·p con ω = (a₁ + 2a₂)/3. ω tiene norma ⅔, no está en
Γ* = Γ, así que algún p tiene ω·p fraccionario. En E₈ (la red de front-a-24) los 241 vectores de
norma ≤ 2 se reparten 79/81/81 en trialidades 0/1/2. Concuerda con los modelos de nivel 1 que
conocemos: en D₁₀E₇²(a) Q está sin torcer y u^c en θ⁵ (R1907).

**En nivel 6 se cumple** en los modelos de familias en puntos fijos (R2021, R2043, con el motor
exacto en M24, N(D₄⁶), N(A₂¹²) y Leech).

**Niveles 2 y 3.** El lema no los excluye, pero el candado necesita 3 | N. En nivel 3 por
permutación ℤ₃ de E₈³ (front-a-25) el candado **no** se cumple: los estados masivos sin torcer
con momento en una sola copia de E₈ tienen trialidad 1. Así que allí no hay restricción de
colocación (ni ayuda del candado).

## 6. R2184–R2185: dónde van quarks y antiquarks

Convención N = 1: un sector θ^j sin planos fijos (solo puntos fijos) da campos de una sola
helicidad (izquierda si j < N/2; su compañero θ^{N−j} lleva los conjugados); un sector con un toro
fijo puede dar las dos. Con candado y t₁ = 1 (familias tripletes en θ¹):

| giro | sectores con campos izquierdos | Q (t = 1) | u^c, d^c (t = 2) | L, e^c, H (t = 0) | ¿Q y u^c quirales? | Yukawas Q u^c H |
|---|---|---|---|---|---|---|
| Z3, (1, 1, −2)/3 | θ⁰ ambos, θ¹ izquierdo | θ¹ | **ninguno** | θ⁰ | **no-go** | — |
| Z6-I, (1, 1, −2)/6 | θ¹, θ² izquierdos; θ⁰, θ³ ambos | θ¹ | θ² | θ⁰, θ³ | sí, automático | (1, 2, 3) |
| Z6-II, (1, 2, −3)/6 | θ¹ izquierdo; θ⁰, θ², θ³, θ⁴ ambos | θ¹, θ⁴ | θ² | θ⁰, θ³ | solo si θ² es quiral | (1, 2, 3), (4, 2, 0) |

**El no-go de Z3.** Los únicos campos izquierdos con color están en θ¹ y tienen todos la misma
trialidad: o todos quarks o todos antiquarks, nunca Q y u^c a la vez. La anomalía la tienen que
pagar sextetes o decupletes del mismo sector.

**La tensión de Z6.** Z6-I da antiquarks quirales gratis (θ² tiene solo puntos fijos), pero
front-b-25 y front-b-35 mostraron que «3 netas = los 3 puntos fijos» exige Z6-II (R1764, general). En Z6-II los
antiquarks dependen de un sector con toro fijo.

**Enunciado limpio (R2185).** En nivel 6 con familias en los puntos fijos (θ¹ de Z6-II) y el
candado:
* **el Modelo Estándar quiral ⇔ el sector θ² tiene quiralidad neta de antitripletes** (si no, la
  anomalía de las familias la pagan sextetes, como en el modelo D₁ = 6 de front-b-42);
* y entonces el Yukawa de arriba y el de abajo están en los sectores (θ¹, θ², θ³):
  **1/6 + 1/3 + 1/2 = 1**, la identidad del propietario, como regla de selección.

Esto no demuestra que θ² sea quiral; dice que es *la única* condición que queda (front-b-44 la
está buscando).

## 7. R2186: el precio en acoplamientos

Con el contenido del MSSM a un lazo, α₁ = α₂ en M_U = 2,0·10¹⁶ GeV con α_U⁻¹ = 24,3. Como
k_a·g_a² = g²_cuerda, α_cuerda = k·α_U, y la escala de Kaplunovsky es M_cuerda = g_cuerda ·
5,27·10¹⁷ GeV:

| k | α_cuerda | g_cuerda | M_cuerda (GeV) | M_cuerda / M_U |
|---|---|---|---|---|
| 1 | 0,041 | 0,72 | 3,8·10¹⁷ | 19 |
| 2 | 0,082 | 1,02 | 5,4·10¹⁷ | 27 |
| 3 | 0,123 | 1,24 | 6,6·10¹⁷ | 33 |
| 6 | 0,247 | 1,76 | 9,3·10¹⁷ | 46 |

El factor √k (M_cuerda ∝ g_cuerda ∝ √k) agrava el viejo desajuste entre M_U y M_cuerda; en nivel 6
la cuerda sigue siendo perturbativa (α ≈ ¼).

**Niveles mixtos.** Para cada (k₂, k₃) ∈ {1, 2, 3, 6}², la escala M donde α₂⁻¹/k₂ = α₃⁻¹/k₃ y el
k_Y que pide α_Y allí: con el MSSM **solo k₂ = k₃ ajusta** (M = 2,3·10¹⁶ GeV y k_Y = 5k/3 dentro
del 1 %); los demás dan M fuera de [10¹⁵ GeV, M_Planck] o un k_Y lejos de todo valor permitido.
Con solo el contenido del Modelo Estándar, ninguno ajusta (ni siquiera los iguales, como ya se
sabía). Conclusión: **niveles iguales, o nada**.

## 8. R2187: el mapa

| | k = 1 | k = 2 | k = 3 | k = 6 |
|---|---|---|---|---|
| k_Y permitidos | 5/3, 17/3, 29/3 | 10/3, 22/3 | 1, 5, 9 | 2, 6, 10 |
| 5k/3 | 5/3 | 10/3 | 5 | 10 |
| ¿GUT necesario para 5k/3? | **sí** (X forzado) | no | no | no |
| vector X: norma / peso | 2 / 1 (corriente) | 1 / 0,66 | ⅔ / 0,51 | ⅓ / 0,31 |
| papel del X | bosón gauge | libre | libre | materia (sector 1 o 4) |
| candado de trialidad | imposible | posible solo si 3 \| N | falla en E₈³/ℤ₃ | **sí** (R2021) |
| antiquarks | garantizados por anomalía | no garantizados | no garantizados | solo en θ² |
| SU(3) sin masa | 1, 3 | + 6, 8 | + 10, 15 | + 24, 27 |
| α_cuerda | 0,041 | 0,082 | 0,123 | 0,247 |
| M_cuerda (GeV) | 3,8·10¹⁷ | 5,4·10¹⁷ | 6,6·10¹⁷ | 9,3·10¹⁷ |

**Contraste con los modelos que tenemos:**
* **Nivel 1:** E₈³(a) da 5/3 (SU(5) sin romper), 11/3 (no está en la lista: cargas ½ en estados
  sin color, R2102) o 17/3 (el 2.º valor); MODEL_B tiene exactamente 17/3 (R2062). Coincide con
  la fila.
* **Nivel 6:** M24 y N(D₄⁶) dan k₂ = k₃ = 6, k_Y = 10 = 5·6/3, el 3.º valor de la lista, con
  tres vectores tipo X de norma ⅓ en el sector de familias (prueba lenta, motor de front-a-24).

**El nivel más prometedor: 6.** Es el único donde el candado ya existe en modelos concretos, y el
candado lo da casi todo de golpe: 5/3 sin GUT, cargas enteras en los estados sin color, las
familias como tripletes en los puntos fijos, la colocación de u^c, d^c (θ²) y de leptones y Higgs
(θ⁰, θ³), y el Yukawa como ⅙ + ⅓ + ½ = 1. Le falta una pieza, y es una sola: **un sector θ² quiral
en antitripletes**. El precio (α_cuerda ≈ ¼, M_cuerda √6 más lejos de M_U) ya se conocía (R2024).
El nivel 2 es el más barato en acoplamientos y deja 5/3 libre, pero en nuestro marco no tiene ni
candado ni familias de puntos fijos; el nivel 3 por permutación no tiene candado.

## Callejones (avisados pronto)

* **Niveles mixtos k₂ ≠ k₃:** no reproducen los acoplamientos medidos en ningún caso de
  {1, 2, 3, 6}² (un lazo, MSSM o MS).
* **Z3 con candado:** nunca da Q y u^c quirales a la vez (cualquier nivel).
* **Buscar el bosón X en nivel ≥ 2 como obstrucción:** no la hay; el flujo de φ_Y pesa k.

## Siguiente paso

* **θ² quiral en nivel 6** (Z6-II, familias en los puntos fijos): es la única condición que queda,
  y la fórmula de la anomalía dice qué medir: n(3̄) − n(3) neto en θ² debe igualar 2·(familias)
  menos 7·(sextetes netos). Lo trabaja front-b-44.
* **Idea por comprobar:** un modelo Z6 de nivel 2 con candado (3 | 6 lo permite); ningún modelo
  conocido lo realiza.

## Referencias

* A. N. Schellekens, Phys. Lett. B 237 (1990) 363, doi:10.1016/0370-2693(90)91190-M (la
  congruencia 3k₁ + 3k₂ + 4k₃ ≡ 0 mód 12).
* K. R. Dienes, A. E. Faraggi, J. March-Russell, Nucl. Phys. B 467 (1996) 44, arXiv:hep-th/9510223
  (niveles altos: representaciones sin masa y coste en acoplamientos).
* V. S. Kaplunovsky, Nucl. Phys. B 307 (1988) 145, arXiv:hep-th/9205068 (M_cuerda = g · 5,27·10¹⁷ GeV; de memoria).
* P. Ginsparg, Phys. Lett. B 197 (1987) 139 (k_a g_a² = g²).
* Los Yukawas en sectores (1, 2, 3) de Z6-II son los del «mini-landscape»: O. Lebedev et al.,
  Phys. Lett. B 645 (2007) 88, arXiv:hep-th/0611095 (de memoria).

# Frente A-26 · ¿Esconde un SU(2) oculto las cargas ½ de 11/3? Un candado exacto y una dinámica que no confina

Registros R2160–R2167 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a26.py`](../src/strings4d/front_a26.py); pruebas:
[`tests/test_front_a26.py`](../tests/test_front_a26.py) (las rápidas, unos 40 s con una CPU;
`STRINGS4D_SLOW=1` añade D₁₀E₇²(a) y el conteo de dobletes con el motor exacto, unos 4 min);
tabla completa: [`scripts/front_a26_chain.py`](../scripts/front_a26_chain.py). Sin Lean. Continúa
[front-a-24.md](front-a-24.md) (R2102), [front-a-20.md](front-a-20.md) (R1905–R1907) y
[front-a-19.md](front-a-19.md) (R1865).

## Resumen en seis frases

1. **Hay un candado exacto (R2160–R2161).** En las lecturas de nivel 1 con k_Y = 11/3 de E₈³(a)
   y con k_Y = 14/3 de D₁₀E₇²(a), las cargas fraccionarias no son un accidente: φ_Y coincide, módulo
   la red gauge, con un elemento del centro de un SU(2) oculto. Así que **Q + t/3 ≡ (carga bajo
   ese centro) (mód 1) para todo estado de la cuerda, con masa o sin ella**: un estado tiene
   Q = ±½ (mód 1) *si y solo si* es doblete del SU(2) oculto (en E₈³(a), del producto diagonal de
   dos de los tres SU(2) ocultos). Es el análogo exacto, en nivel 1, del candado de trialidad de
   color del Modelo Estándar. *(Código, solución única en cada lectura.)*
2. **No siempre.** La hipercarga 11/3 que el filtro de front-a-20 encuentra en D₁₀E₇²(a) tiene 100
   estados sin color fraccionarios y **ningún** elemento del centro oculto los explica; además sus
   vevs rompen los SU(2) ocultos y quedan **76 estados sin masa con carga fraccionaria libres**.
   *(Código.)*
3. **La dinámica no acompaña (R2162–R2163).** Los SU(2) ocultos tienen demasiada materia: 18
   dobletes cada uno en E₈³(a), 14 en el de D₁₀E₇²(a). Con supercompañeros, b = 6 − n/2 es −3 y −1:
   **libres en el infrarrojo, no confinan**. Tras la ruptura de front-a-20, los vevs dan masa (a
   orden cúbico) a 2 dobletes como mucho: quedan 12–14, otra vez libres o marginales. Para confinar
   hacen falta **como mucho 6 dobletes ligeros** (fases exactas de Seiberg), y para que la escala
   de confinamiento pase del TeV, **como mucho 2**. *(Código + literatura.)*
4. **Sin supercompañeros** el SU(2) sí es asintóticamente libre (b = 22/3 − n/3 > 0 hasta 21
   dobletes), pero con 12–14 dobletes ligeros confina a Λ ≈ 10 MeV o 10⁻⁷ GeV: los «criptones» serían
   pares de partículas de carga ½ unidas por cuerdas macroscópicas («quirks»). No es una salida
   limpia. *(Código, un lazo.)*
5. **La cadena completa (R2165–R2166).** E₈³(a) en 11/3 muere antes, en la ruptura (R1553).
   D₁₀E₇²(a) en 14/3 pasa la ruptura (y su SU(2) oculto sobrevive a los vevs, sin cargas libres)
   pero cae en el **confinamiento** (primer eslabón), en los **acoplamientos** (k_Y ≤ 1,50 con su
   contenido; 14/3 pediría supercompañeros más un par de dobletes de quarks vectorial y tres pares
   D) y en los **Yukawas** (R1907). *(Código.)*
6. **El cuadro grande (R2167).** «Carga fraccionaria ⇔ confinada por un grupo oculto» sí es el
   análogo de nivel 1 del candado de trialidad de front-b: en ambos casos la hipercarga está
   **atada al centro** de un grupo no abeliano. La diferencia es física: el color confina porque
   SU(3) tiene poca materia; los SU(2) ocultos de estos modelos tienen demasiada. El candado es
   gratis; la dinámica no. *(Argumento físico sobre piezas comprobadas.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2160 | E₈³(a), lecturas de 11/3 y 35/3: φ_Y ≡ (b_i + b_j)/2, el centro diagonal de dos de los tres SU(2) ocultos (única solución); 17/3: φ_Y en la red | código |
| R2161 | D₁₀E₇²(a): las tres Y de 14/3 que pasan la ruptura, φ_Y ≡ b₆/2 (un SU(2) oculto; los 28 estados fraccionarios son sus 14 dobletes); la Y de 11/3 no tiene clase central y deja 76 estados fraccionarios libres | código (prueba lenta + script) |
| R2162 | b = 6 − n/2 (SUSY) y 22/3 − n/3 (sin SUSY); fases de Seiberg; 18 dobletes por SU(2) en E₈³(a), 14 en D₁₀E₇²(a): libres en el infrarrojo con SUSY | código + literatura |
| R2163 | Λ_h a un lazo (α⁻¹_cuerda = 24): SUSY 4,6·10⁶ GeV (n = 0), 3·10⁴ (2), 16 (4), 6·10⁻⁵ (6); sin SUSY 4,5·10⁸ (0) … 3,5·10³ (8), 9·10⁻³ (12) | código |
| R2164 | literatura: criptones (Ellis–López–Nanopoulos 1990), fases de SU(2) supersimétrico (Intriligator–Seiberg), quirks (Kang–Luty), búsquedas de carga fraccionaria libre (Perl–Lee–Loomba) | literatura |
| R2165 | D₁₀E₇²(a), 14/3: ruptura sí, SU(2)₆ intacto, sin cargas libres; vevs cúbicos dan masa a 0 o 2 dobletes ⇒ 12–14 ligeros ⇒ no confina con SUSY | código (prueba lenta + script) |
| R2166 | 14/3 con el contenido de D₁₀E₇²(a): k_Y ≤ 1,29 (MS) / 1,50 (MSSM); 14/3 pide MSSM + 1 par Q + 3 pares D | código (un lazo) |
| R2167 | conclusión: candado exacto pero sin confinamiento; primer eslabón que falla: ruptura (E₈³(a)), confinamiento (D₁₀E₇²(a)) | argumento físico |

## 1. Lo básico

* **El vector de carga** (front-a-24): φ_Y = Y + T₃ + ω_C, con φ_Y·p = Q + t/3 para cada estado de
  momento p (t la trialidad de color: 1 para un triplete, 2 para un antitriplete, 0 sin color). Si
  φ_Y está en la red gauge (u·p entero para todo estado: u ∈ K y u·V entero, K la red izquierda y
  V el desplazamiento del orbifold), todas las cargas son «buenas».
* **El centro de SU(2).** El elemento −1 de SU(2) vale −1 en un doblete y +1 en un triplete o un
  singlete. Como fase, es e^{2πi T₃} con T₃ = (b/2)·p: T₃ = ±½ da −1, T₃ entero da +1. El vector
  b/2 (b la raíz, de norma 2) es el «coweight central» de SU(2). En SU(n) son los pesos
  fundamentales ω_m (elementos del centro ℤ_n).
* **El candado.** Si u = φ_Y − z está en la red gauge con z un coweight central, entonces
  Q + t/3 ≡ z·p (mód 1) para todo p. Para z = b/2: **Q + t/3 es semientero exactamente en los
  dobletes**. Los singletes del SU(2) oculto, ligados o libres, tienen carga entera.
* **Correr un acoplamiento.** α⁻¹(μ) = α⁻¹(M) − (b/2π) ln(M/μ). Si b > 0, α crece hacia el
  infrarrojo y diverge en Λ = M·e^{−2π α⁻¹(M)/b}: ahí confina. Si b ≤ 0, nunca (a un lazo).
  Para SU(2): con supercompañeros b = 3·2 − n·½ (2 = C₂(SU(2)), ½ = índice del doblete, n
  dobletes quirales): b = 6 − n/2. Sin supercompañeros, con n dobletes de Weyl:
  b = (11/3)·2 − (2/3)·½·n = 22/3 − n/3.
* **Nivel 1:** el acoplamiento oculto empieza igual que el de la cuerda, α_h = α_cuerda en
  M_cuerda = 5,27·10¹⁷ g GeV (Kaplunovsky). Con α⁻¹ = 24, M_cuerda ≈ 3,8·10¹⁷ GeV.

## 2. R2160–R2161: el candado

`centre_class` prueba todas las combinaciones z (ninguno o un coweight fundamental por factor
oculto A_n) y comprueba si φ_Y − z está en la red gauge. `e8a_lock` además verifica la congruencia
estado a estado en todo el espectro sin masa.

**E₈³(a)**, lectura (1, 2), grupo A₂³ (bloque visible) × A₅ × A₂ × A₁³:

| k_Y | φ_Y ≡ | estados sin color fraccionarios |
|---|---|---|
| 11/3 (×3) | (b₆ + b₇)/2, (b₅ + b₆)/2, (b₅ + b₇)/2 | 16 |
| 17/3 (×3) | 0 | 0 |
| 35/3 (×3) | los mismos tres pares | 16 |

Cada hipercarga de 11/3 escoge **un par** de los tres SU(2) ocultos, y cada par sale una vez
(suponemos, sin comprobarlo, que la simetría ℤ₃ de las tres copias de familia, R1862, permuta los
tres SU(2)). La regla es
Q + t/3 ≡ T₃⁽ⁱ⁾ + T₃⁽ʲ⁾ (mód 1): fraccionario ⇔ doblete de exactamente uno de los dos. Un
bifundamental (2, 2) tiene carga entera. Ningún otro z funciona (solución única), y ni el A₅ ni
los A₂ ocultos intervienen.

**D₁₀E₇²(a)**, lectura (3, 4) de front-a-20, grupo A₃ × A₁ × A₁ × A₂³ × A₁: las tres hipercargas de
14/3 que pasan la ruptura (y las de front-a-24, 14/3 y 38/3) cumplen **φ_Y ≡ b₆/2**: un solo
SU(2) oculto, y sus 14 dobletes (28 estados) son exactamente los 28 estados fraccionarios.

**El contraejemplo.** La Y de 11/3 de D₁₀E₇²(a) (front-a-20, con fuga a los U(1)) no tiene clase
central: φ_Y no es congruente con ningún elemento del centro oculto. Sus cargas fraccionarias
viven, al menos en parte, en U(1)s. Peor: la ruptura que la acompaña (12 vevs) rompe los tres
SU(2) ocultos y deja **76 estados sin masa, sin color, con carga fraccionaria y singletes de todo lo
que queda sin romper**. Nada los puede confinar. Las búsquedas de carga fraccionaria libre (en
materia, en rayos cósmicos y en aceleradores) no han encontrado ninguna (Perl–Lee–Loomba 2009):
esta Y está excluida salvo que todos esos estados tomen masas enormes y se diluyan, que no hemos
estudiado.

## 3. R2162–R2163: ¿confina?

**Contenido.** Contando todos los supercampos quirales sin masa (motor exacto, `hidden_sum_t`):
cada SU(2) oculto de E₈³(a) tiene Σ T = 9, es decir **18 dobletes**; el SU(2)₆ de D₁₀E₇²(a),
Σ T = 7, **14 dobletes**. Con supercompañeros: b = 6 − 9 = −3 y b = 6 − 7 = −1. **Libres en el
infrarrojo**: el acoplamiento se hace más débil al bajar, no hay confinamiento.

**Fases exactas** (SU(2) supersimétrico con n = 2N_f dobletes; Intriligator–Seiberg):

| n | b | fase | Λ_h (GeV, α⁻¹ = 24) |
|---|---|---|---|
| 0 | 6 | confina (condensado de gauginos) | 4,6·10⁶ |
| 2 | 5 | confina si los dobletes tienen masa | 3·10⁴ |
| 4 | 4 | confina (espacio de moduli deformado) | 16 |
| 6 | 3 | confina (s-confinamiento) | 6·10⁻⁵ |
| 8, 10 | 2, 1 | ventana conforme: **no confina** | — |
| ≥ 12 | ≤ 0 | libre en el infrarrojo | — |

Así que **hace falta dejar como mucho 6 dobletes ligeros para confinar, y como mucho 2 para que
Λ_h esté por encima del TeV** (y los criptones sean pesados). Si todos los dobletes tomaran masa
cerca de la escala de los vevs (M_cuerda/10), el SU(2) puro confinaría hacia 10⁶ GeV: sería
la salida buena. La pregunta es si los vevs pueden darles masa.

**Sin supercompañeros** (dobletes de Weyl; escalares y gauginos pesados): b = 22/3 − n/3 > 0 hasta
n = 21, así que siempre es asintóticamente libre. Pero Λ_h baja deprisa: 4,5·10⁸ GeV (n = 0),
3,5·10³ (n = 8), 9·10⁻³ (n = 12), 10⁻⁷ (n = 14). Con muchos dobletes ligeros, las partículas de
carga ½ quedarían unidas por cuerdas de flujo de longitud macroscópica: son los «quirks» de
Kang–Luty. Sus estados ligados tienen carga entera (no contradicen las búsquedas de carga
fraccionaria), pero son física exótica a escala del TeV con su propia fenomenología: pregunta
abierta, no un fallo de consistencia.

## 4. R2165: la cadena en D₁₀E₇²(a), 14/3

`d10_chain` recorre las hipercargas de tres familias que pasan el filtro de front-a-20 (D-plano +
F cúbico + rotura de las raíces visibles, con Y = 0 sobre los vevs):

| k_Y | estados fraccionarios | clase central | SU(2)₆ tras los vevs | libres | dobletes con masa cúbica |
|---|---|---|---|---|---|
| 14/3 (×3) | 28 | b₆/2 | intacto | 0 | 2, 0, 2 (de 14) |
| 17/3 | 0 | — | intacto | 0 | — |
| 11/3 | 100 | **ninguna** | roto | **76** | — |

En 14/3 todo lo que pide el candado se cumple: el SU(2)₆ sobrevive a la ruptura y no queda ningún
estado fraccionario libre. Pero a orden cúbico (campos del soporte mínimo del filtro con
acoplamientos genéricos, `doublet_mass_rank`) solo **2 dobletes** toman masa: quedan 12 o 14, con
b = 0 o −1. **No confina.** Haría falta que términos de orden superior (o un soporte de vevs más
grande) dieran masa a 6 dobletes más como mínimo; no lo hemos calculado (idea a comprobar).

## 5. R2166: acoplamientos y Yukawas en 14/3

sin²θ_W en la escala de la cuerda vale 1/(1 + k_Y) = 3/17 ≈ 0,18 con 14/3. Con los pares
vectoriales que el modelo realmente tiene (7–29 pares E, 3–5 pares D, 0–2 pares U, 4 pares L, más los
14 pares de criptones de carga ½), el método de R1865 (un lazo, umbrales |δ| ≤ 1, α_cuerda ≤ ¼)
deja **k_Y ≤ 1,29 sin supercompañeros y ≤ 1,50 con ellos**: los pares sin color o sin doblete no
ayudan, y los de carga ½ empeoran sin²θ_W. 14/3 cabría con supercompañeros, **un par vectorial de
dobletes de quarks Q + Q̄ y tres pares D** (k_Y ≤ 5,56); con un par Q y dos D no basta (≤ 4,35).
D₁₀E₇²(a) no tiene ningún par Q. Y no tiene ningún Yukawa cúbico de quarks para ninguna
hipercarga (R1907).

## 6. R2167: conclusión

**¿Qué eslabón falla primero?**

* **E₈³(a), 11/3:** el candado es perfecto (R2160), pero el modelo muere antes, en la ruptura: su
  SU(3) débil no se rompe D-planamente (R1553). Además sus SU(2) son libres en el infrarrojo (18
  dobletes).
* **D₁₀E₇²(a), 14/3:** ruptura sí, candado sí (R2161), **confinamiento no** (R2165): demasiados
  dobletes ligeros. Detrás caen los acoplamientos (falta un par Q) y los Yukawas.
* **D₁₀E₇²(a), 11/3:** no hay candado: cargas fraccionarias libres, excluidas por experimento.

**El cuadro grande.** El Modelo Estándar tiene un candado: Q + t/3 ∈ ℤ, la carga atada al centro
ℤ₃ del color. Por eso los quarks, de carga fraccionaria, nunca salen libres: el color confina. En
nivel 1 con k_Y < 17/3 (sin SU(5)) el teorema de front-a-24 obliga a cargas ½; lo que este frente
añade es que, en los modelos calculados, **esas cargas también vienen con su candado**: atadas al
centro ℤ₂ de un SU(2) oculto, exactamente igual que las de los quarks lo están al ℤ₃ del color. El
grupo gauge efectivo es (SU(3) × SU(2) × U(1) × SU(2)_oculto)/ℤ₆ × ℤ₂, como el del Modelo
Estándar con un factor más. Es la forma correcta de la salida de los criptones, y es exacta.
Lo que falla es la dinámica: SU(3)_C confina porque tiene 6 sabores; los SU(2) ocultos de estos
modelos tienen 14–18 dobletes. **El candado es topológico y gratis; el confinamiento depende del
contenido de materia y aquí no se da.** En nivel 6 (front-b, R2104), la trialidad compartida hace
el mismo trabajo sin necesitar ningún grupo oculto que confine: es más económica.

## Callejones (avisados pronto)

* **11/3 en E₈³(a) vía criptones:** muere antes, en la ruptura (R1553), y sus SU(2) son libres en
  el infrarrojo.
* **11/3 en D₁₀E₇²(a):** sin candado; 76 cargas fraccionarias libres.
* **14/3 en D₁₀E₇²(a) con supercompañeros y vevs cúbicos:** 12–14 dobletes ligeros, sin
  confinamiento.

## Siguiente paso

* **El recuento que decide:** ¿pueden términos de orden superior en el superpotencial
  (S^m D D, m ≥ 2) dar masa a 6 de los dobletes del SU(2)₆ de D₁₀E₇²(a) sin romperlo? Si sí, el
  SU(2) confina hacia 10⁶ GeV y el eslabón pasa; quedarían los acoplamientos (falta un par Q) y los
  Yukawas.
* **Mejor:** buscar directamente modelos de nivel 1 cuyo SU(2) oculto tenga ≤ 6 dobletes (Σ T ≤ 3)
  y un par Q vectorial; o seguir el nivel 6 (front-b), donde el candado no necesita confinamiento.

## Referencias

* J. Ellis, J. L. López, D. V. Nanopoulos, *Confinement of fractional charges yields integer-charged
  relics in string models*, Phys. Lett. B 247 (1990) 257, doi:10.1016/0370-2693(90)90893-B (registro
  comprobado; volumen y página de memoria; el texto no lo he leído). Los criptones de SU(5)
  invertido: constituyentes de carga ±½ ligados por un grupo oculto.
* K. Intriligator, N. Seiberg, *Lectures on supersymmetric gauge theories and electric-magnetic
  duality*, arXiv:hep-th/9509066 (fases de SU(N_c) con N_f sabores).
* J. Kang, M. A. Luty, *Macroscopic strings and "quirks" at colliders*, JHEP 0911 (2009) 065,
  arXiv:0805.4642.
* M. L. Perl, E. R. Lee, D. Loomba, *Searches for fractionally charged particles*, Annu. Rev. Nucl.
  Part. Sci. 59 (2009) 47, doi:10.1146/annurev-nucl-121908-122035 (registro comprobado; volumen y
  página de memoria).
* A. N. Schellekens, Phys. Lett. B 237 (1990) 363 (la congruencia de nivel 1, ver front-a-24).

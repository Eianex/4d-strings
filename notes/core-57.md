# R920–R925 · Tres familias sobre V\*: ¿salen D = 4 y el Modelo Estándar de la misma construcción?

Registros R920–R925 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_fiftyseven.py`](../src/strings4d/core_fiftyseven.py);
barrido: [`scripts/core57_scan.py`](../scripts/core57_scan.py) y
[`scripts/core57_pack.py`](../scripts/core57_pack.py); datos: `tests/data/core57_scan.json` y
`tests/data/core57_energy.json`; pruebas rápidas (unos 15 s):
[`tests/test_core_fiftyseven.py`](../tests/test_core_fiftyseven.py). Continúa
[core-56.md](core-56.md) (R910–R915: la clase V\*), [core-47.md](core-47.md) y
[core-50.md](core-50.md) (el motor de espectros).

## Respuesta corta

**Veredicto (R925): no.** En la construcción barrida no hay ningún modelo en el que D = 4 (el giro
6A en todos los puntos fijos) y una fenomenología de tipo Modelo Estándar salgan a la vez.

1. **El barrido es exhaustivo, no una muestra** (R920). Sobre V\* = (0⁷, 1/6, (1/3)⁷, 1/2)
   enumeramos **todas** las líneas de Wilson de la red SU(3)³: la de orden 3 (plano 2) y las dos de
   orden 2 (plano 3), enteras y espinoriales, con todas sus elevaciones a la red. Solo identificamos
   configuraciones que se obtienen permutando coordenadas idénticas. Filtramos en este orden:
   invariancia modular (reglas de core-47), forma 6A de los **12** giros locales del sector θ (la
   prueba R912) y cotas de energía con P1 (la prueba R911). Quedan **138 modelos**.
2. **Ninguno tiene tres familias** (R921–R922). Los 138 están libres de anomalías y tienen 17 grupos
   gauge distintos. Resultados:
   * **SU(5) de nivel 1 sin romper** (dentro de SU(7) o de SO(14)): como mucho **2 familias** netas;
   * **Modelo Estándar de nivel 1** con la hipercarga de SU(5) (k_Y = 5/3), cuando las líneas de
     Wilson rompen SU(5): índice neto de quarks Q como mucho **1**, siempre con exóticos quirales de
     carga fraccionaria. Además, en los 48 casos la hipercarga es **anómala** (Y·T ≠ 0), así que no
     es una hipercarga válida;
   * **SU(5)₂ diagonal de nivel 2**: imposible. En ningún modelo hay los pares bifundamentales que
     rompen SU(5) × SU(5) → SU(5)₂.
3. **La GUT no se puede romper dentro del marco 6A** (R923). Una SU(5) de nivel 1 no tiene adjunto
   sin masa. La ruptura geométrica (las propias líneas de Wilson) que respeta el marco 6A solo da
   las hipercargas anómalas de arriba.
4. **El casi acierto** (R924, comparación). Si relajamos el filtro y pedimos solo las cotas de energía
   de R911, sin la forma 6A en todos los puntos fijos, aparecen **16 modelos SU(7) × SU(7) × U(1)⁴ y
   SU(7) × SU(6) × U(1)⁵ con exactamente 3 familias de SU(5) ⊂ SU(7)**. Tienen la línea de Wilson
   espinorial W5, energías exactamente (−1/6, −1/3, −1/2) y P1 en los 12 puntos fijos. Pero solo 6
   de sus 12 giros locales son 6A, y su SU(5) no se puede romper. Completarlos con una segunda línea
   de orden 2 tampoco da el Modelo Estándar con tres familias (ver §5).
5. **Unificación** (R925). No hay ningún modelo al que aplicarla. Como referencia, cualquier modelo de
   nivel 1 con k_Y = 5/3 y solo el contenido del Modelo Estándar tendría:
   * **con supersimetría de tipo 2** (la del espacio-tiempo), una predicción a la escala de cuerdas
     de sin²θ_W = 0,2155 y α_s = 0,21. Es el conocido problema de la escala de cuerdas;
   * **sin ella**, α₁ = α₂ a 1,0·10¹³ GeV y α₃⁻¹ − α₁⁻¹ = −5,6 allí: no hay unificación.

| Registro | Contenido | Confianza |
|---|---|---|
| R920 | Enumeración exhaustiva de las líneas de Wilson sobre V\* y filtros 6A: 11 664 líneas de orden 3 (368 modulares, 36 con marco 6A); 256 + 256 de orden 2 (4 y 0); 138 modelos 6A en total | comprobado por código, exacto |
| R921 | Los 138 están libres de anomalías y tienen 17 grupos; SU(5)₁ con como mucho 2 familias, nunca 3 | comprobado por código, exacto |
| R922 | Modelo Estándar de nivel 1 con Y de SU(5): \|índice Q\| ≤ 1, exóticos quirales, Y anómala en los 48 casos; ningún candidato a SU(5)₂ | comprobado por código, exacto |
| R923 | La GUT no se puede romper dentro del marco 6A: sin adjunto a nivel 1, y la ruptura geométrica que respeta 6A da Y anómala | comprobado por código (hipótesis indicadas) |
| R924 | Comparación con las cotas de energía solas (una línea de orden 2): 16 modelos con 3 familias de SU(5)₁ ⊂ SU(7), pero solo 6/12 giros 6A y SU(5) irrompible; una segunda línea no da el Modelo Estándar con 3 familias | comprobado por código, exacto |
| R925 | Veredicto: en esta construcción, D = 4 (6A en todos los puntos fijos) y el Modelo Estándar no salen juntos. Unificación de referencia | argumento físico sobre resultados comprobados por código |

## 1. Lo básico: líneas de Wilson y el marco 6A

**El orbifold.** Partimos de la cuerda heterótica Spin(32)/Z2 sobre el toro T⁶ = (red SU(3))³,
dividido por el giro Z6-II v = (1, 2, −3)/6. Esto quiere decir que el giro rota el plano 1 un
ángulo de 2π·1/6 (60°), el plano 2 2π·2/6 (120°) y el plano 3 2π·(−3/6) (−180°). En el sector gauge,
el giro actúa como un desplazamiento V\*: un estado de momento p de la red gauge adquiere la fase
e^{2πi p·V\*}.

**Puntos fijos.** El giro θ deja fijos 1 · 3 · 4 = 12 puntos del toro: 1 en el plano 1, 3 en el
plano 2 y 4 en el plano 3. Cada punto fijo es un «pequeño universo» donde viven estados torcidos (la
materia quiral). Una **línea de Wilson** es un desplazamiento gauge extra asociado a dar una vuelta
al toro. Su efecto es que cada punto fijo ve un desplazamiento local distinto:

  V_h = V\* + j·W + a₅·W5 + a₆·W6,  con j ∈ {0, 1, 2} y a₅, a₆ ∈ {0, 1}.

Son 3 · 2 · 2 = 12 desplazamientos locales, uno por punto fijo. W tiene orden 3 (3W está en la red),
porque el plano 2 gira 120°. W5 y W6 tienen orden 2, porque el plano 3 gira 180°. El plano 1 (60°)
no admite líneas de Wilson. Las líneas sirven para dos cosas: rompen el grupo gauge y separan las
familias entre los puntos fijos. Ese es el mecanismo estándar para obtener tres familias.

**El filtro 6A.** El teorema de D = 4 (R134) habla de **cada** giro. Con líneas de Wilson, el giro
que actúa en cada punto fijo es (θ, traslación), con desplazamiento local V_h. Por eso pedimos que
**los 12 V_h** estén en una de las 7 clases de desplazamientos que son marcos 6A (R914). Esa es la
prueba de formas R912 aplicada a cada giro local. Pedimos además que las energías izquierdas
mínimas de los sectores θ, θ² y θ³ sean ≥ (−1/6, −1/3, −1/2), con −1/6 alcanzado en θ (P1). Eso es
la prueba R911.

**Modularidad.** Las condiciones de core-47, todas módulo 2: 6(V² − v²), 3V·W, 2V·W5, 2V·W6,
3W², 2W5², 2W6², W·W5, W·W6 y 2W5·W6 deben ser enteros pares. Ejemplo: para V\*,
V\*² = 1/36 + 7/9 + 1/4 = 19/18 y v² = (1 + 4 + 9)/36 = 7/18, así que 6(V\*² − v²) = 6·12/18 = 4,
que es par.

## 2. R920: el barrido exhaustivo

**Cómo se enumera.** Una línea de Wilson queda fijada, salvo traslaciones de la red Spin(32)/Z2,
por sus restos módulo 1 en cada coordenada y por una elevación:

* **orden 3**: restos {0, 1/3, 2/3}. La elevación es única: la condición «3W en la red» fija la
  paridad. La forma espinorial (3W en D16 + s) es equivalente a la entera, porque W + s ≡ W;
* **orden 2 entera**: restos {0, 1/2}, con un número par de 1/2. Hay dos elevaciones, W y W + e₁, y
  no son equivalentes;
* **orden 2 espinorial**: restos {1/4, 3/4}. También dos elevaciones.

Las coordenadas con la misma columna (mismo valor de V\* y de las líneas ya puestas) se pueden
permutar sin cambiar nada. Por eso basta un multiconjunto de restos por grupo de columnas. Es una
identificación exacta, no una aproximación. No usamos los cambios de signo dentro de SO(14): eso
solo duplica algunos modelos, sin perder ninguno.

**Recuento** (`tests/data/core57_scan.json`, `stats`):

| etapa | enumeradas | modulares | con marco 6A en los 12 puntos |
|---|---|---|---|
| W sola (orden 3) | 11 664 | 368 | **36** |
| W5 entera sola | 256 | 12 | 4 (incluida W5 = 0) |
| W5 espinorial sola | 256 | 16 | **0** |
| W5 dada W (enteras / espinoriales) | 85 340 / 85 376 | 294 / 304 | 52 / 0 |
| W6 dadas W, W5 | 162 232 / 162 336 | 256 / 134 | 50 / 0 |
| **modelos 6A en total** | | | **138** |

La cota de energía nunca elimina un modelo que ya tiene el marco 6A. Es la comprobación de
coherencia de R914: las 7 clases 6A cumplen todas la cota. Ninguna línea espinorial sobrevive al
filtro 6A.

Confianza: **comprobado por código, exacto** (`test_r920_single_line_enumeration`,
`test_r920_fast_modular_matches_core47`, `test_r921_scan_counts`).

## 3. R921–R922: qué sale en el espacio 6A

**Grupos.** 17 grupos distintos, desde SU(7) × SO(14) × U(1)³ (V\* sola) hasta
SU(4) × SU(3)³ × U(1)⁷. Los 138 cumplen la anomalía cúbica de todos los factores SU(n). Es la
validación de las fases.

**Cómo buscamos el Modelo Estándar.**

* **Nivel 1, hipercarga de SU(5).** El color es un factor SU(3) sobre 3 coordenadas con signo y el
  SU(2) débil un factor SU(2) sobre otras 2. La hipercarga es
  Y = diag(−1/3, −1/3, −1/3, 1/2, 1/2) sobre esas 5 coordenadas. Su normalización es
  k_Y = 2·Y² = 2·(3·1/9 + 2·1/4) = 2·5/6 = 5/3, el suelo de R720. Y debe conmutar con todo el grupo
  sin romper: Y·α = 0 para cada raíz α. A nivel 1 no hay otra opción con k_Y ≤ 1,7·k₂: la escalera
  de R720 da k_Y = 5/3 + 4m, y el siguiente valor, 17/3, ya se pasa.
* **SU(5) de nivel 1 sin romper.** Toda SU(5) de raíces sin romper (5 coordenadas con signo; incluye
  SU(5) ⊂ SU(7) y SU(5) ⊂ SO(10) ⊂ SO(14)). Familias = número neto de 10 (o de 1̄0).
* **Nivel 2.** SU(5)₂ diagonal de dos SU(5) disjuntas, con los pares (5, 5̄) + (5̄, 5) que la
  rompen hasta la diagonal (la prueba de core-47).

**Resultados** (`summary` en los datos):

| lectura | casos | familias |
|---|---|---|
| SU(5)₁ sin romper | 108 bloques | 70 con 0, 24 con 1, **14 con 2**; ninguno con 3 |
| Modelo Estándar de nivel 1 (SU(5) roto por las líneas) | 48 en 10 modelos | \|índice Q\| = 1 siempre, con exóticos quirales |
| SU(5)₂ diagonal | 0 | no existen los pares bifundamentales |

**Los modelos de Modelo Estándar están lejos.** Un ejemplo (grupo SU(3) × SU(2)³ × SO(10) × U(1)⁶):
índice neto de (3, 2)_{1/6} igual a 1, de (3̄, 1)_{1/3} igual a −4, y además
(1, 2)_{−1/6} × 3, (1, 1)_{−1/3} × 19, … Son estados de carga eléctrica fraccionaria que vienen de
los sectores torcidos. Además, **Y·T = ±24 ≠ 0** en los 48 casos. Aquí T es la suma de todos los
pesos sin masa, la dirección de la U(1) anómala. Así que esa «hipercarga» tiene anomalía y no puede
ser la del Modelo Estándar.

Confianza: **comprobado por código, exacto** (`test_r921_scan_counts`, `test_r922_recompute_sample`,
`test_r923_all_sm_hypercharges_anomalous`). Hipótesis: hipercarga de tipo SU(5) a nivel 1 (la
única con k_Y ≤ 1,7 si las cargas están cuantizadas, R720). No buscamos la ventana de cargas
confinadas de R730 (k_Y = 4/3, 3/2).

## 4. R923: ¿se puede romper la GUT?

* **SU(5)₁ sin romper.** A nivel 1 no hay adjunto 24 sin masa: la materia no torcida tiene
  p·V\* ∉ ℤ, y las raíces de SU(5) tienen p·V\* ∈ ℤ. Por tanto, una SU(5)₁ que sobrevive al
  orbifold no se puede romper con un campo de Higgs en este vacío. Es la misma obstrucción que
  core-36 y core-40 encontraron en los puntos 5/3 de E8 × E8 (R715, R755).
* **Ruptura geométrica.** Son las propias líneas de Wilson. Ya están incluidas en el barrido: los 48
  casos de Modelo Estándar de nivel 1 son exactamente las rupturas geométricas que respetan el marco
  6A, y todos tienen Y anómala.
* **Nivel 2.** Haría falta un SU(5)₂ con un 24, como P47. Pero no hay ningún candidato.

Confianza: **comprobado por código** dentro del barrido. Que la ruptura por un modulo continuo de
línea de Wilson no salga del marco 6A es una hipótesis: una línea continua es un desplazamiento
genérico, y sus giros locales dejan de ser 6A.

## 5. R924: comparación, solo con las cotas de energía

Para saber qué condición es la que mata las tres familias, repetimos el barrido con un filtro más
débil: modularidad y las cotas de energía de R911 con P1, **sin** pedir la forma 6A en cada punto
fijo. Para que el coste sea razonable, nos quedamos en W más **una** línea de orden 2.

**Recuento** (`tests/data/core57_energy.json`):

| filtro | modelos | 3 familias de SU(5)₁ | Modelo Estándar de nivel 1 limpio | 3 familias |
|---|---|---|---|---|
| marco 6A en los 12 puntos (R920–R922) | 138 | 0 (máx. 2) | 0 | **0** |
| solo cotas de energía, W + una línea de orden 2 | 2513 | **16** | 19 modelos, con **1** familia | **0** |
| los 16 anteriores + una segunda línea W6 | 250 | 206 bloques, SU(5) sin romper | 0 | **0** |

Todos los modelos están libres de anomalías. El espacio con solo las cotas de energía es 18 veces
mayor (204 líneas W en vez de 36, y además sobreviven las líneas espinoriales), y aparecen cosas
nuevas:

* **Los 16 modelos con 3 familias de SU(5)₁.** Son V\* con W = 0 y una línea espinorial W5
  (entradas 1/4 y 3/4). Sus grupos son SU(7) × SU(7) × U(1)⁴ (8 modelos) y SU(7) × SU(6) × U(1)⁵
  (8 modelos). La SU(5) está dentro de la SU(7) que viene del bloque (1/3)⁷ de V\*, con 3 familias
  netas, sin 15 y sin nada más quiral bajo SU(5). Las energías torcidas son **exactamente**
  (−1/6, −1/3, −1/2) y P1 se cumple en los **12** puntos fijos (h = 19/36 en todos). Pero solo
  **6 de sus 12 giros locales** son marcos 6A. Los otros 6 están en una clase con P1 que no es 6A
  (de las 28 clases con P1 de R914, solo V\* es 6A).
* **Su SU(5) no se puede romper.** No hay adjunto a nivel 1. Tampoco hay SU(5)₂: no existen pares
  bifundamentales (7, 7̄) que rompan SU(7) × SU(7) a la diagonal. Y la segunda línea W6, la ruptura
  geométrica, nunca la rompe conservando las tres familias: en las 250 completaciones, la SU(5) con
  3 familias sigue intacta (206 bloques), y las lecturas de Modelo Estándar tienen |índice Q| ≤ 1.
  Además, la segunda línea baja los giros 6A a 3 o 6 de 12.
* **Un Modelo Estándar limpio, pero de una sola familia.** En 19 modelos (cada uno con una lectura y
  su conjugada) sale exactamente **una** familia, sin exóticos quirales, con Y no anómala
  (Y·T = 0) y SU(5) rota por las líneas. Ninguno llega a tres.

**Lectura.** La condición que mata las tres familias es la forma 6A en todos los puntos fijos. Con
solo las cotas de energía de R911, las tres familias aparecen; con el marco 6A completo, no pasan de
dos. Lo que no aparece en ninguno de los dos espacios es la ruptura de SU(5) con tres familias.

Confianza: **comprobado por código, exacto** (`test_r924_energy_comparison`). Hipótesis: como en
R920; en este barrido solo hay una línea de orden 2, salvo las completaciones de los 16 modelos.

## 6. R925: unificación de referencia y veredicto

**Unificación.** No hay ningún modelo de tres familias al que aplicarla. Como referencia, esto es lo
que tendría que cumplir un candidato de nivel 1 (k_Y = 5/3, k₂ = k₃ = 1, k_Y ≤ 1,7·k₂) con solo el
contenido del Modelo Estándar (`reference_unification`):

* **Con supersimetría de tipo 2** (del espacio-tiempo; el propietario no la exige; la supersimetría
  de la hoja de mundo se mantiene): con el MSSM desde 1 TeV, la escala de cuerdas
  M_s = g·5,27·10¹⁷ GeV ≈ 3,9·10¹⁷ GeV predice sin²θ_W = 0,2155 (medido: 0,2312) y α_s = 0,21
  (medido: 0,118). Falla, salvo umbrales de cuerdas o una escala GUT intermedia.
* **Sin ella**, con el Modelo Estándar a un lazo: α₁ = α₂ a 1,0·10¹³ GeV, donde
  α₃⁻¹ − α₁⁻¹ = −5,6. No hay unificación sin materia extra.

**Veredicto.** En la construcción Spin(32)/Z2 sobre T⁶/Z6-II con red SU(3)³ y la clase V\*, ninguna
elección de líneas de Wilson discretas da a la vez:

1. el giro 6A en los 12 puntos fijos (la condición que da D = 4 en R134), y
2. tres familias netas con un grupo que contenga el Modelo Estándar y que se pueda romper.

Lo más cerca son dos «medios aciertos»:

* **dentro del marco 6A**: SU(5)₁ ⊂ SU(7) con **2** familias (por ejemplo, V\* sola);
* **fuera del marco 6A, pero con las cotas de energía exactas y P1 en todos los puntos**: SU(7) ×
  SU(7) con **3** familias de SU(5)₁, irrompible, con 6 de 12 giros locales 6A.

Por tanto, hoy, **D = 4 (6A) y la fenomenología de tipo Modelo Estándar no salen de la misma
construcción.** Esto es un resultado negativo sobre un espacio exhaustivo, no una prueba de
imposibilidad general.

Confianza: **argumento físico** sobre resultados comprobados por código. Hipótesis: red SU(3)³ y
líneas de Wilson discretas; marcos producto (los marcos que mezclan geometría y gauge, la salvedad
de R913, no están cubiertos); hipercarga de tipo SU(5) a nivel 1; SU(5)₂ solo por pares
bifundamentales.

## Siguiente paso

* **Marcos mixtos** (la salvedad de R913). Los 16 modelos SU(7) × SU(7) de R924 cumplen las cotas
  de energía de forma exacta y P1 en todos los puntos fijos. Si un marco que mezcla geometría y
  gauge, en un punto realzado por las líneas de Wilson, hiciera 6A los otros 6 giros, tendrían D = 4
  con tres familias. Les faltaría todavía romper SU(5), para lo que haría falta un SU(7)₂ diagonal
  u otra vía.
* **Otras redes Z6-II** (G2 × SU(3) × SO(4), etc.), donde las líneas de Wilson permitidas son
  distintas.
* **La ventana de cargas confinadas** (R730, k_Y = 4/3, 3/2) sobre los modelos 6A.

## Referencias

* K. S. Narain, Phys. Lett. B 169 (1986) 41.
* L. E. Ibáñez, H. P. Nilles y F. Quevedo, Phys. Lett. B 187 (1987) 25 (líneas de Wilson en
  orbifolds).
* L. E. Ibáñez, J. Mas, H. P. Nilles y F. Quevedo, Nucl. Phys. B 301 (1988) 157 (líneas de Wilson
  discretas y sus condiciones).
* Aldazabal, Font, Ibáñez y Uranga, arXiv:hep-th/9508033 (Spin(32)/Z2 Z6-II).
* X.-G. Wen y E. Witten, Nucl. Phys. B 261 (1985) 651 (cargas fraccionarias con líneas de Wilson).
* V. S. Kaplunovsky, Nucl. Phys. B 307 (1988) 145 (escala de cuerdas).

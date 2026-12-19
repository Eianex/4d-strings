# R1020–R1026 · La ruta 3-3-1 (y la de SU(4) de color) en los 60 modelos de índice 3 de V\*

Registros R1020–R1026 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_sixtyseven.py`](../src/strings4d/core_sixtyseven.py);
barridos: [`scripts/core67_scan.py`](../scripts/core67_scan.py); datos: `tests/data/core67.json`;
pruebas rápidas: [`tests/test_core_sixtyseven.py`](../tests/test_core_sixtyseven.py).
Continúa [core-61.md](core-61.md) (los 60 modelos, R964–R965), [core-58.md](core-58.md) (la regla de
acoplamientos de la literatura, `rules_ok_lit`) y [core-57.md](core-57.md).

## Respuesta corta

core-61 dejó una puerta abierta: en los 60 modelos de V\* con índice neto 3 de dobletes de quarks
(3, 2), el SU(2) débil está dentro de un SU(3) (o el color dentro de un SU(4)), y ninguna hipercarga
que conmute con todo el grupo da tres familias. Aquí rompemos ese factor con vevs y buscamos la
hipercarga **de todas las maneras posibles**.

1. **La ruta 3-3-1 no da tres familias** (R1021). En los 32 modelos con SU(3)_c × SU(3)_L (las dos
   maneras de elegir cuál SU(3) es el color), **ninguna** hipercarga Y = β T8 + X da exactamente tres
   familias, ni siquiera dejando libre la normalización, la cuantización de la carga y la condición
   de anomalía. El índice neto es el de tres familias 3-3-1 (3 × (3, 3) conjugados, 9 tripletes de
   color netos y 9 tripletes de SU(3)_L netos), pero las cargas U(1) que trae la cuerda no se dejan
   ordenar en u^c, d^c, L y e^c más pares vectoriales.
2. **La ruta SU(4) de color da tres familias en 17 modelos** (R1021). En los 17 modelos
   SU(6) × SU(4) × SU(2) × U(1)⁷, con Y = (B − L)/2 + (una U(1) tipo T_R), hay 30 hipercargas con
   12Y ∈ D16⁺, Y no anómala y k_Y ≤ 6 que dan **exactamente** tres familias netas. La más baja tiene
   k_Y = 8/3. Los 11 modelos SU(5) × SU(4) × SU(2)² no dan ninguna.
3. **Romper SU(3)_L o SU(4) no es el problema** (R1022). En las 92 inclusiones (64 de tipo 3-3-1 y
   28 de tipo SU(4)_c) hay vacíos D-planos (con el término FI) que rompen el factor, y en 82 de 92 son
   F-planos hasta grado 6 término a término con la regla de la literatura.
4. **Pero el vacío que conserva la hipercarga casi nunca existe** (R1023). En los 17 modelos, de las
   30 hipercargas solo las 4 con **k_Y = 14/3** admiten un vacío D-plano que rompe SU(4) sin romper Y,
   y solo si el SU(6) oculto también se rompe. Para k_Y = 8/3 no hay ninguno.
5. **El candidato k_Y = 14/3** (R1024). F-plano hasta grado 6; el acoplamiento del top Q u^c H_u
   está permitido como **cúbico** (grado 3, sin vevs). Pero el espectro ligero, incluso encendiendo
   todas las vevs permitidas, lleva muchos exóticos vectoriales con **carga eléctrica fraccionaria**
   (singletes de color con Q = ±1/2, tripletes de color con Y = 1/6), y k_Y = 14/3 da sen²θ_W = 3/17
   en la escala de la cuerda, lejos de lo que pide la extrapolación con el MSSM (R1025).

**Veredicto (R1026).** La ruta 3-3-1 está cerrada en V\*. La ruta SU(4)_c abre por primera vez un
vacío de V\* dentro de 6A con exactamente tres familias netas y top en el nivel cúbico, pero con
k_Y = 14/3 y un espectro ligero lleno de cargas fraccionarias. Lo dejamos como **pregunta abierta**,
no como fallo: hay que ver si esos exóticos se hacen pesados a orden más alto o quedan confinados.

| Registro | Contenido | Confianza |
|---|---|---|
| R1020 | Contenido de campos bajo (factor del color) × (factor del débil) en las 92 inclusiones de los 60 modelos, y candidatos a vev | comprobado por código, exacto |
| R1021 | Resolvedor exacto de hipercargas de la ruta con vevs: 3-3-1, ninguna (cualquier normalización); SU(4)_c, 30 por modelo en los 17 SU(6) × SU(4) × SU(2), mínimo k_Y = 8/3; ninguna en los 11 SU(5) × SU(4) × SU(2)² | comprobado por código, exacto (con las hipótesis de §3) |
| R1022 | Vacíos D-planos con FI que rompen SU(3)_L o SU(4) en las 92 inclusiones; F-planos hasta grado 6 en 82 | comprobado por código (D a nivel de Cartan; F término a término) |
| R1023 | Con Y conservada: vacío solo para k_Y = 14/3 y con el SU(6) oculto roto; ninguno para 8/3 ni para el resto | comprobado por código (nivel de Cartan) |
| R1024 | El vacío k_Y = 14/3: F-plano hasta grado 6; top cúbico; espectro ligero con exóticos fraccionarios | comprobado por código, hasta el grado indicado |
| R1025 | Consecuencias: sen²θ_W = 3/17 en M_s; cargas fraccionarias ligeras; Z′ y leptoquarks en la escala FI | argumento físico |
| R1026 | Veredicto | argumento físico sobre resultados comprobados por código |

## 1. Lo básico: qué es la ruta 3-3-1

**El Modelo Estándar** tiene el grupo SU(3)_c × SU(2)_L × U(1)_Y: el color (SU(3)), la interacción débil
(SU(2)) y la hipercarga Y. Una familia son cinco piezas: Q = (3, 2) con Y = 1/6 (los quarks
izquierdos), u^c = (3̄, 1) con Y = −2/3, d^c = (3̄, 1) con Y = 1/3, L = (1, 2) con Y = −1/2 (los leptones
izquierdos) y e^c = (1, 1) con Y = 1. La carga eléctrica es Q_em = T₃ + Y, con T₃ = ±1/2 en un doblete.

**El modelo 3-3-1** (Pisano y Pleitez; Frampton) agranda el SU(2) débil a un SU(3)_L: el grupo es
SU(3)_c × SU(3)_L × U(1)_X. Un triplete de SU(3)_L se parte en un doblete de SU(2)_L más un singlete, y
la hipercarga es una combinación Y = β T8 + X, con T8 la dirección de SU(3)_L que conmuta con el SU(2)
débil. Una vev en la componente neutra de un triplete (1, 3) rompe SU(3)_L × U(1)_X → SU(2)_L × U(1)_Y.
Los quarks izquierdos viven en (3, 3) = Q + un quark exótico J. Lo mismo vale para el color: si el
color está dentro de un SU(4) (como en Pati–Salam, donde el leptón es el «cuarto color»), una vev en
un 4 rompe SU(4) → SU(3)_c × U(1)_{B−L}, y Y = (B − L)/2 + T_R.

**Por qué esto era lo que faltaba.** core-61 (R964) demostró que, en los 6998 modelos de V\* que pasan
la prueba global 6A, solo 60 tienen índice neto 3 de (3, 2); y que en ellos ninguna hipercarga que
conmute con **todo** el grupo da tres familias (R965). Pero si el débil está dentro de un SU(3), esa Y
no puede contener T8: hay que romper el SU(3) con vevs. Eso es lo que hacemos aquí.

**Qué se conserva al romper.** El **índice neto** de una representación R es n(R) − n(R̄): el número de
copias de R menos el de su conjugada. Las parejas R + R̄ pueden ganar masa juntas (pares
vectoriales); el índice no cambia nunca, ni con vevs ni con masas. Por eso, si el índice neto
después de romper no es exactamente el de tres familias, ningún vacío lo arregla. Esto es lo que
calcula R1021, sin elegir todavía el vacío.

## 2. R1020: el contenido de campos

Las inclusiones de índice 3 de los 60 modelos son de dos tipos (`embeddings`, `route`):

| grupo | modelos | ruta | color | débil |
|---|---|---|---|---|
| SU(5) × SU(3)² × SU(2) × U(1)⁷ | 17 | 3-3-1 (dos maneras) | un SU(3) | dentro del otro SU(3) |
| SU(6) × SU(3)² × U(1)⁷ | 15 | 3-3-1 (dos maneras) | un SU(3) | dentro del otro SU(3) |
| SU(5) × SU(4) × SU(2)² × U(1)⁷ | 11 | SU(4)_c | dentro del SU(4) | un SU(2) |
| SU(6) × SU(4) × SU(2) × U(1)⁷ | 17 | SU(4)_c | dentro del SU(4) | el SU(2) |

(Los 17 SU(5) × SU(3)² × SU(2) tienen además la inclusión con el débil igual al SU(2): es la que ya
miró core-61.) Contando con la dimensión de los demás factores y sumando sobre las cargas U(1)
(`route_table`):

**3-3-1** (SU(3)_c × SU(3)_L), en todos los modelos:

| representación | número | conjugada | índice neto |
|---|---|---|---|
| (3, 3) | 3 | 6 | −3 |
| (3, 1) | 21 | 12 | 9 |
| (1, 3) | 20 | 11 | 9 |

Es decir, en lectura conjugada: 3 × (3, 3) (los quarks izquierdos, todos en la misma representación),
9 × (3̄, 1) (u^c, d^c y J^c de cada familia) y 9 × (1, 3̄) (leptones). Las anomalías de SU(3)_L se
cancelan: 3 × 3 = 9 tripletes contra 9 antitripletes. Es la variante 3-3-1 con las tres familias de
quarks iguales; la mínima de Pisano–Pleitez–Frampton pone una familia distinta y no es la que sale.
Candidatos a vev: 15–21 tripletes y 5–12 antitripletes de SU(3)_L que son singletes de todo lo demás.

**SU(4)_c** (SU(4) × SU(2)_L): (4, 2) con índice −3 (tres (4, 2) en lectura conjugada: Q y L juntos,
como en Pati–Salam), (4, 1) con índice +6 (seis (4̄, 1): u^c + ν^c y d^c + e^c), (1, 2) vectorial, y en
los modelos SU(5) × SU(4) dos pares (6, 1). Candidatos a vev: 15–17 cuatripletes y 5–7 4̄.

Confianza: **comprobado por código, exacto**.

## 3. R1021: el resolvedor exacto de hipercargas

**El espacio de Y.** Y debe conmutar con SU(3)_c × SU(2)_L y con los factores que no tocamos (el SU(5)
o SU(6) oculto, el otro SU(2)), pero no con el factor que contiene al color o al débil. En la red,
cada raíz es ±e_i ± e_j, así que la condición «Y ortogonal a la raíz» iguala dos coordenadas (con
signo). Las coordenadas se agrupan en bloques (`y_blocks`): 8 bloques en cada inclusión, uno más que
los 7 de core-61 (es la dirección T8, o T15 en SU(4)).

**El problema.** Escribimos Y = Σ a_B u_B y descomponemos el espectro en multipletes de
SU(3)_c × SU(2)_L con su vector de cargas e (las coordenadas de bloque del peso). La hipercarga de un
multiplete es a·e. Quitamos lo que es vectorial para cualquier Y y nos quedan unos pocos «ítems
quirales» por tipo: 1 de tipo (3, 2), 7–9 de tipo (3, 1), 6–11 de tipo (1, 2) y 32–46 de tipo (1, 1).

**La idea.** Para una Y válida, los ítems de cada tipo se agrupan por su valor de Y. Cada grupo o
está en un valor de familia (1/6 para Q; 2/3 y −1/3 para los tripletes; −1/2 para L; 1 para e^c) con
la multiplicidad justa (3 familias), o tiene índice total cero (pares vectoriales). Así que
recorremos **todas** las particiones de los ítems en grupos así, y cada una da ecuaciones lineales
a·e_i = a·e_j o a·e_i = valor. Las resolvemos exactamente con fracciones (`Affine`) y podamos en cuanto
son incompatibles. Es completo: el agrupamiento de cualquier Y válida es uno de los recorridos. Tras
las etapas (3, 2), (3, 1), (1, 2) (y, si hace falta, (1, 1)), cada solución es un subespacio afín;
los puntos aislados se comprueban de forma exacta (`exact_families`, la de core-57); en los
subespacios de dimensión positiva enumeramos los puntos con 12Y ∈ D16⁺ y k_Y = 2Y² ≤ 6 (`solve`).
Las familias pueden salir en lectura conjugada (σ = −1); probamos las dos.

**Control positivo** (`test_r1021_solver_positive_control`): un espectro sintético con tres familias
de cargas aleatorias, un par vectorial y un par de tripletes que solo se cancela en el punto correcto:
el resolvedor encuentra ese punto.

**Resultados** (`scripts/core67_scan.py`; las etapas no usan ni la cota de k_Y ni la cuantización):

| inclusiones | dónde muere | resultado |
|---|---|---|
| 3-3-1 en SU(5) × SU(3)² × SU(2) (34) | etapa (1, 2): ningún reparto de los dobletes | ninguna Y, de ninguna normalización |
| 3-3-1 en SU(6) × SU(3)² (30) | las cuatro etapas dejan solo puntos aislados (30 o 49 por inclusión), y todos fallan la comprobación exacta | ninguna Y, de ninguna normalización |
| SU(4)_c en SU(5) × SU(4) × SU(2)² (11) | 22 puntos aislados, todos fallan la comprobación exacta | ninguna Y, de ninguna normalización |
| SU(4)_c en SU(6) × SU(4) × SU(2) (17) | sobrevive un plano de dimensión 2 | **30 Y por modelo** con 12Y ∈ D16⁺, k_Y ≤ 6, Y·T = 0 |

Con σ = −1 (lectura conjugada) todo muere en la primera etapa. La lista de k_Y en cada uno de los 17
modelos es la misma: 8/3 (2 Y), 49/18, 26/9, 19/6, 32/9, 73/18, 14/3 y 97/18 (4 Y cada uno). La más
baja es

  Y = −½ e₀ + ½ (e₈ + e₉ + e₁₀) + ⅙ (e₁₁ + e₁₂ + e₁₃) − ½ e₁₄,  k_Y = 2Y² = 8/3.

Las coordenadas 11–14 son el SU(4): (1/6, 1/6, 1/6, −1/2) es exactamente (B − L)/2 de Pati–Salam; el
resto hace de T_R. Todas las 30 son no anómalas (Y·T = 0).

**Sobre «cualquier normalización»**: el barrido `--anyy` recorre las cuatro etapas (también la de
singletes (1, 1)) en los 43 modelos sin solución en la red, sin cota de k_Y ni cuantización ni
condición de anomalía. En las 75 inclusiones no queda **ningún** subespacio de dimensión positiva, y
los puntos aislados (0, 22, 30 o 49 por inclusión) fallan todos la comprobación exacta (datos:
`tests/data/core67.json`, `any_y`). En los 17 modelos SU(6) × SU(4) × SU(2) la etapa de singletes
sobre el plano de dimensión 2 es demasiado cara; allí basta la búsqueda en la red.

**Hipótesis.** Color y débil de nivel 1 (cadenas de raíces, un representante por clase de Weyl, como
en core-61); se rompe solo el factor que contiene al color o al débil (los demás factores no
abelianos se conservan y Y conmuta con ellos); en la búsqueda en la red, 12Y ∈ D16⁺ y k_Y ≤ 6. Romper
también el SU(5)/SU(6) oculto da un espacio de Y de dimensión 13 que no hemos podido recorrer (la
enumeración de particiones explota): **queda abierto**.

Confianza: **comprobado por código, exacto** (con esas hipótesis).

## 4. R1022: romper SU(3)_L o SU(4) es posible

Una vev en un solo peso x, con módulo |v|², contribuye |v|² x a los términos D de las U(1) de Cartan.
El término de Fayet–Iliopoulos (FI) de la U(1) anómala, de dirección T = Σ (pesos sin masa), obliga a
Σ n_j x_j = −T con n_j ≥ 0 (la convención de core-47). Buscamos, por programación lineal, una
solución con los pesos que son singletes de SU(3)_c × SU(2)_L y de los factores que se conservan, con
peso positivo en algún x que rompa el factor (x·t ≠ 0, t = T8 o T15: `breaking_direction`). Por la
norma, un peso con todas las etiquetas de Dynkin nulas es un singlete de verdad (x + α tiene otra
norma).

* **Las 92 inclusiones** admiten un vacío D-plano (nivel de Cartan) con FI que rompe el factor
  (`d_flat_breaking`). Soporte de 4 a 8 pesos.
* **F-planitud** (`f_flat_check`): buscamos términos X · Π(vevs) de grado ≤ 6, invariantes gauge y
  permitidos por la regla de la literatura (`core_fiftyeight.rules_ok_lit`: grupo espacial, las tres
  leyes R corregidas, H-momento), con X cualquier campo. En 82 de las 92 no hay ninguno (F-plano
  término a término hasta grado 6); en 10 inclusiones 3-3-1 hay un término cúbico.

Así que el obstáculo de la ruta 3-3-1 **no** es la ruptura: es la hipercarga (R1021).

Confianza: **comprobado por código** (D a nivel de Cartan; F término a término y con un solo campo por
peso de vev).

## 5. R1023: el vacío que conserva la hipercarga

Para los 17 modelos con tres familias, repetimos la búsqueda D-plana exigiendo además Y·x = 0 en
cada vev (si no, la vev rompería la hipercarga).

* **Con el SU(6) oculto intacto**: ninguna de las 30 hipercargas tiene vacío. Con k_Y = 8/3 la única
  dirección que rompe SU(4) sin tocar Y (la componente tipo ν^c de un 4) no puede compensar el FI.
* **Dejando romper el SU(6) oculto**: solo las 4 hipercargas con **k_Y = 14/3** tienen vacío D-plano.
  Para 8/3, 49/18, 26/9, 19/6, 32/9, 73/18 y 97/18, ninguno.

Los 17 modelos dan exactamente los mismos números en todo lo que sigue.

Confianza: **comprobado por código** (nivel de Cartan). Salvedad: en el vacío de 14/3 hay pares de
vevs cuyos pesos difieren en una raíz del SU(6), así que los términos D no diagonales de SU(6) no se
anulan automáticamente; no lo hemos comprobado.

## 6. R1024: el candidato k_Y = 14/3

Hipercarga (modelo 32; los otros 16 son iguales):

  Y = (−3/4, −1/4, −1/4, 1/4, 1/4, 1/4, 1/4, 1/4, 1/4, 1/4, 3/4, −1/12, −1/12, −1/12, −3/4, −1/4).

En el SU(4) (coordenadas 11–14) es (B − L)/2 más un desplazamiento común. Vacío mínimo: 12 pesos
(`d_flat_with_y`), F-plano hasta grado 6 término a término.

**Las tres cosas que pide el enunciado, por separado.** Contamos componentes: un multiplete del SU(6)
oculto (ya roto) cuenta tantas veces como su dimensión.

1. **Índice neto**: exactamente 3 × (Q, u^c, d^c, L, e^c), sin exóticos quirales. Es exacto y no
   depende del vacío.
2. **Multiplicidades antes de las masas** (número de multipletes y de conjugados):

| tipo (color, débil, Y) | quirales | conjugados | lectura |
|---|---|---|---|
| (3, 2, 1/6) | 6 | 3 | 3 Q + 3 pares |
| (3̄, 1, −2/3) | 4 | 1 | 3 u^c + 1 par |
| (3̄, 1, 1/3) | 4 | 1 | 3 d^c + 1 par |
| (1, 2, −1/2) | 9 | 6 | 3 L + 6 pares (Higgs) |
| (1, 1, 1) | 19 | 16 | 3 e^c + 16 pares |
| (3, 1, 1/6) | 9 | 9 | exóticos: tripletes con Q_em = 1/6 |
| (1, 2, 0) | 24 | 24 | exóticos: dobletes con Q_em = ±1/2 |
| (1, 1, 1/2) | 43 | 43 | exóticos: singletes con Q_em = ±1/2 |
| (1, 2, 1) | 3 | 3 | exóticos: Q_em = 3/2, 1/2 |
| (1, 1, 0) | 117 | — | neutros |

3. **Modos ligeros tras las masas** (`mass_analysis`; masas A B M con M un producto de vevs,
   invariancia gauge con los pesos completos y la regla de la literatura; coeficientes genéricos, así
   que el número de pares masivos es el emparejamiento máximo):

| tipo | ligeros, vacío mínimo (grado ≤ 6) | ligeros, todas las 68 vevs con Y = 0 (grado ≤ 4) |
|---|---|---|
| Q | 3 | 3 |
| u^c | 3 + 1 par | 3 + 1 par |
| d^c | 3 + 1 par | 3 + 1 par |
| L + Higgs | 3 + 3 pares | 3 + **1 par** (H_u, H_d) |
| e^c | 3 + 5 pares | 3 + 2 pares |
| (3, 1, 1/6) | 8 pares | 3 pares |
| (1, 2, 0) | 17 pares | 14 pares |
| (1, 1, 1/2) | 32 pares | 31 pares |
| (1, 2, 1) | 3 pares | 1 par |

La segunda columna es una cota de lo mejor que pueden hacer esas vevs a ese orden (no comprobamos
F ni D para todas a la vez). **El espectro ligero contiene exactamente las tres familias del Modelo
Estándar más un par de Higgs**, y además pares vectoriales de exóticos con carga fraccionaria que no
ganan masa hasta grado 4–6.

**El top.** Q u^c H_u (`yukawa`) está permitido como **cúbico, sin vevs** (grado 3; 12 de las
6 × 4 × 6 elecciones de multipletes), con la regla de la literatura. En el vacío mínimo hay además 6
términos de grado 4. Un cúbico es el candidato natural a y_t ~ g; no hemos calculado qué combinación
de dobletes queda ligera ni si el H_u ligero es el del cúbico (lo que mató a P47 en core-65).

**Doblete–triplete.** Aquí no hay SU(5): los Higgs (1, 2, ±1/2) no tienen un compañero triplete
obligado. Pero queda ligero un par de tripletes con números cuánticos de d^c (y otro de u^c): si se
acoplan a QQ o Q L, median desintegración del protón. No lo hemos calculado.

Confianza: **comprobado por código**, hasta los grados indicados y con las hipótesis de coeficientes
genéricos.

## 7. R1025: qué significaría físicamente

* **El ángulo débil.** Con k_Y = 14/3 y SU(2) de nivel 1, en la escala de la cuerda
  sen²θ_W = 1/(1 + k_Y) = 3/17 ≈ 0,18 (con 5/3 sería 3/8). Para que los acoplamientos se unan en la
  cuerda, el cociente α_Y⁻¹/α₂⁻¹ (hipercarga en la normalización del Modelo Estándar) tiene que valer
  k_Y allí. En M_Z vale 98,4/29,5 ≈ 3,3, y con el contenido del MSSM ese cociente **disminuye** al subir
  de energía (llega a 5/3 cerca de 2·10¹⁶ GeV), así que nunca llega a 14/3 ≈ 4,7. Haría falta mucha materia ligera con carga
  débil y poca hipercarga (los dobletes (1, 2, 0) van en esa dirección). Para k_Y = 8/3 (que no tiene
  vacío) el cociente sí cabría. **Argumento físico, no calculado.**
* **Cargas fraccionarias.** Los singletes de color con Q_em = ±1/2 y los tripletes con Q_em = 1/6 (que
  forman hadrones con carga ±1/2) serían partículas estables con carga fraccionaria si son ligeros:
  las búsquedas de cargas fraccionarias en materia y en colisionadores los excluyen a masas bajas.
  Son pares vectoriales, así que pueden ser pesados a orden más alto o en otro vacío, o quedar
  confinados por lo que quede del SU(6) oculto (como en Wen–Witten). **Pregunta abierta.**
* **Predicciones propias.** En la ruta SU(4)_c, los bosones leptoquark de SU(4)/SU(3) y el Z′ de B − L
  tienen masa ~ la vev que rompe SU(4), que aquí la fija el FI (cerca de la escala de la cuerda):
  invisibles en el LHC. Las predicciones típicas de 3-3-1 (Z′ con límites del LHC por encima de unos
  4 TeV en los casos más restrictivos, Alves et al., arXiv:2203.02520; quarks exóticos J; dileptones
  doblemente cargados en algunas variantes) **no aplican**, porque la ruta 3-3-1 no da familias
  (R1021).

## 8. R1026: veredicto

1. **3-3-1: cerrada en V\*.** En los 32 modelos con SU(3)_c × SU(3)_L, ninguna hipercarga (de
   cualquier normalización y cuantización) da exactamente tres familias, aunque romper SU(3)_L sea
   D- y F-plano. Las cargas U(1) de la cuerda no se dejan repartir en u^c, d^c, L y e^c.
2. **SU(4)_c: una puerta nueva, con un precio.** En los 17 modelos SU(6) × SU(4) × SU(2) hay
   hipercargas con tres familias exactas (k_Y ≥ 8/3), pero solo k_Y = 14/3 tiene un vacío que conserva
   Y, rompiendo además el SU(6) oculto. Ese vacío da las tres familias del Modelo Estándar, un par de
   Higgs y top cúbico, y también muchos exóticos vectoriales ligeros con carga fraccionaria (a este
   orden) y un k_Y que no casa con la extrapolación del MSSM.
3. Es la primera vez en V\* dentro de 6A que el índice neto es exactamente el de tres familias del
   Modelo Estándar. Lo dejamos como **candidato con preguntas abiertas**, no como modelo de nuestro
   mundo.

## Siguiente paso

* **Masas de los exóticos a orden más alto** en el vacío k_Y = 14/3 (grados 7–10, con las vevs del
  SU(6) roto) y la F-planitud de todo el conjunto; y comprobar los términos D no diagonales de SU(6).
* **¿Qué queda del SU(6)?** Si queda un subgrupo que confina, los singletes de carga ±1/2 podrían
  quedar ligados (ventana de R730).
* **El Higgs del top**: qué doblete queda ligero y si es el del cúbico (la prueba que P47 no pasó).
* **Romper también el SU(5)/SU(6) oculto en la búsqueda de Y** (espacio de dimensión 13): necesita un
  algoritmo mejor que las particiones.
* **Corrida de acoplamientos** con el espectro ligero real (los dobletes (1, 2, 0) cambian b₂).

## Referencias

* F. Pisano y V. Pleitez, Phys. Rev. D46 (1992) 410; P. H. Frampton, Phys. Rev. Lett. 69 (1992) 2889
  (el modelo 3-3-1).
* J. C. Pati y A. Salam, Phys. Rev. D10 (1974) 275 (el leptón como cuarto color).
* C. Salazar, R. H. Benavides, W. A. Ponce y E. Rojas, arXiv:1503.03519, JHEP 07 (2015) 096 (límites
  del LHC sobre Z′ de 3-3-1).
* A. Alves et al., arXiv:2203.02520 (límites de 3-3-1 con 13 TeV y 139 fb⁻¹; m_Z′ > 4 TeV en los
  casos más restrictivos, según su resumen).
* T. Kobayashi, S. Parameswaran, S. Ramos-Sánchez e I. Zavala, arXiv:1107.2137 (reglas de
  acoplamiento; ver core-58).
* X.-G. Wen y E. Witten, Nucl. Phys. B261 (1985) 651 (cargas fraccionarias confinadas).

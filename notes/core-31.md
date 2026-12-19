# R610–R615 · Reglas de selección exactas en c49, el candidato de tres familias de c48 no se puede alcanzar, y romper Pati–Salam sin supersimetría

Registros R610–R615 (issues #570–#575). Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-29.md](core-29.md) (R590–R596). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_thirtyone.py`](../src/strings4d/core_thirtyone.py); pruebas:
[`tests/test_core_thirtyone.py`](../tests/test_core_thirtyone.py) (rápidas, unos 30 s; la búsqueda
completa de c49 con `STRINGS4D_SLOW=1`, unos 7 min).

## Respuesta corta

1. **c49, decidido a todos los órdenes** (R610). Los pesos de los vevs de un vacío-vértice son
   independientes, así que cada término posible tiene **un único** conjunto de exponentes: basta
   un sistema lineal exacto para saber si existe *a algún orden*. Así se deciden los 296 casos que
   core-29 dejó abiertos (todos tienen fuentes F a grado 10 o 12) y la búsqueda de vacíos queda
   **completa**: exactamente los 12 vacíos de R592.
2. **c49 sin masas para los quarks pesados** (R611). En esos 12 vacíos **ningún** Yukawa existe a
   ningún orden. En **cualquier** vacío que conserve el Modelo Estándar (superposiciones incluidas)
   las reglas permiten el Yukawa de abajo desde grado 5 (4 con un estado que nunca puede tener vev)
   y los de arriba y del leptón solo desde **grado 8**: el Yukawa del top sería ~10⁻⁴–10⁻⁵ en vez de
   ~1. Como las reglas son necesarias, es una cota: **c49 no puede dar la masa del top** con vevs de
   la escala FI. Si existe un vacío plano con esos vevs sigue abierto.
3. **El candidato de tres familias de c48 no se puede alcanzar** (R612). Ningún estado sin masa
   está cargado a la vez bajo los dos SU(2) cuya diagonal sería SU(2)_L: ninguna vev, ni
   superposición, produce esa diagonal. La única diagonal de tres factores que da las mismas tres
   familias, (4, 0, 7), tampoco se forma (los factores 0 y 7 solo se tocan en un (3, 2), sin
   singlete diagonal).
4. **Cargas fraccionarias en c48** (R613). Los exóticos quirales 2 (1,1)₋₁/₂ + 2 (3,1)₁/₆ son un
   doblete de un SU(2) oculto: si ese SU(2) confina, solo forman estados de carga entera; si no,
   serían partículas de carga −½ ligeras, excluidas. Otros 72 estados vectoriales de carga ½ no
   tienen esa salida y tendrían que ganar masa.
5. **Acoplamientos** (R614). Con un SU(2)_L de nivel 2 o 4, sin²θ_W(M_Z) sale 0,30–0,45 (medido
   0,231). **No hay ningún vacío consistente de tres familias** al que aplicar la evolución.
6. **Pati–Salam sin supersimetría** (R615). En c49 el ν^c tiene acoplamientos renormalizables con
   dos dobletes de un SU(2) oculto, la estructura que hace falta para que su masa se vuelva
   negativa por correcciones cuánticas (como la del Higgs por el top). Estimación: ruptura hacia
   10⁷ GeV con masas blandas, cerca de 10¹⁶ GeV sin supersimetría ninguna; el signo necesita la
   versión N = 0 de R369 (sin hacer).

| Registro | Contenido | Confianza |
|---|---|---|
| R610 | Test F exacto (pesos independientes en un vértice: exponentes únicos); los 296 casos abiertos de R592 (16 vértices) tienen fuentes a grado 10 o 12; búsqueda completa en c49: exactamente los 12 vacíos que conservan Pati–Salam | comprobado por código |
| R611 | c49: ningún Yukawa a ningún orden en los 12 vacíos; con vevs en cualquier singlete del SM con B − L = 0 (superposiciones incluidas, sin exigir planitud): abajo desde grado 4 (5 sin los estados que nunca tienen vev), arriba y leptón desde grado 8 → el top no puede salir | comprobado por código (reglas necesarias) + argumento físico |
| R612 | c48: ningún estado cargado bajo los factores 4 y 7 a la vez → ninguna vev da SU(2)_L = diag(4, 7); diag(4, 0, 7) da el mismo índice 3, 4, 4, 3, 4 (k_Y = 5/3, nivel 4) pero 0 y 7 solo se tocan en un (3, 2) sin singlete diagonal: el candidato no se realiza | comprobado por código + teoría de grupos |
| R613 | c48: exóticos quirales = un doblete del SU(2)₃ oculto, Q ≡ 2τ/3 + d₃/2 (confinables); 72 estados vectoriales de color singlete con carga ½ sin explicación oculta | comprobado por código (confinación: argumento físico) |
| R614 | Evolución a un lazo con niveles: (5/3, 1) reproduce R545; SU(2)_L de nivel 2 (4): sin² = 0,30–0,31 (0,37–0,45), α_s no perturbativo; no hay vacío de tres familias que evolucionar | comprobado por código (sin umbrales) |
| R615 | Sin supersimetría: en c49 ν^c tiene acoplamientos de grado 3 (θ⁴ θ⁰ θ²) con dos dobletes del SU(2)₃ oculto; parte cuártica 5/4 x²; estimación radiativa ~10⁷ GeV; el signo de la masa de ν^c pide la versión N = 0 de R369 | comprobado por código (acoplamientos) + argumento físico (estimación) |

## 1. Lo básico

**Reglas de selección.** Un término del superpotencial (un producto de campos) solo puede
aparecer si pasa tres reglas: (1) **gauge**: los pesos de los campos suman cero (así es invariante
bajo todo el grupo gauge, colores e hipercarga incluidos); (2) **ℤ6**: los sectores torcidos
t = 0, …, 5 de los campos suman un múltiplo de 6; (3) **momento H**: para los términos cúbicos, la
suma de los momentos de los tres planos internos es (1, 1, 1). Son condiciones **necesarias**:
si una falla, el término no está; si pasan todas, suponemos que está con un coeficiente genérico
(no lo calculamos). Para términos de grado mayor que 3 la regla del momento H tiene una forma más
complicada (con osciladores, arXiv:1107.2137) que aquí **no** imponemos: en grado ≥ 4 nuestras
reglas pueden dejar pasar términos que en realidad están prohibidos.

**Vacío.** Los campos con vev (valor en el vacío) deben anular el término de Fayet–Iliopoulos
(«D-plano»: Σ x_i μ_i = −t_A, con x_i = |vev_i|² ≥ 0 y μ_i el peso del campo) y no deben
recibir ninguna fuerza del superpotencial («F-plano»: ningún término ψ φ₁ ⋯ φ_n con un solo
campo ψ sin vev, o φ₁ ⋯ φ_n solo con vevs, pasa las reglas).

**Yukawa efectivo.** Si el término Q u^c H_u φ₁ ⋯ φ_n pasa las reglas y los φ tienen vev, queda
un Yukawa de tamaño ~ g · ε^n con ε = vev / M_P ≈ 0,07–0,14 (los vevs de c49). El grado
d = 3 + n fija la jerarquía: d = 3 da masas del orden del quark top; cada vev de más divide
aproximadamente por 10.

## 2. R610: el test F exacto y la búsqueda completa en c49

**La observación.** Un punto D-plano que es un vértice del programa lineal tiene los pesos de
sus vevs **linealmente independientes** (es una solución básica). Entonces, para un peso
objetivo T, la ecuación Σ n_i μ_i = T tiene **como mucho una** solución n. El término ψ ∏ φ^n
existe *a algún orden* si y solo si esa n es un vector de enteros ≥ 0 que pasa ℤ6 (y el momento H
si es cúbico). Basta resolver un sistema lineal exacto (fracciones) por cada campo ψ: no hace
falta enumerar monomios hasta un grado máximo.

**Lo que decide.** En core-29 la búsqueda de vacíos de c49 sobre los 66 singletes de Pati–Salam
con Y = 0 dejaba 296 hojas sin decidir (16 vértices distintos), porque la cota de grado de
programación lineal (15 o 27) superaba el tope de enumeración (9). Con el test exacto:

* los 16 vértices tienen fuentes F: 5 a grado 10 (el campo ψ = 97 por nueve vevs) y 11 a grado 12;
* la búsqueda por ramificación rehecha con el test exacto es **completa sin hojas indecisas**
  (6510 nodos, unos 6–7 min): hay **exactamente los 12 vacíos** de R592 (en el sentido de la
  búsqueda: cada rama acaba en un vértice plano o sin punto D-plano).

Los 66 singletes de Pati–Salam con Y = 0 son exactamente los singletes del Modelo Estándar con
B − L = 0: no hay más candidatos a vev que conserven el Modelo Estándar con supersimetría
(R593 excluye los de B − L ≠ 0).

Confianza: **comprobado por código** (`test_r610_exact_all_orders_f_test_at_c49`; la búsqueda
completa en `test_r610_c49_complete_search_exact`, lenta).

## 3. R611: Yukawas en c49

**En los 12 vacíos.** Con el test exacto (los pesos de los vevs son independientes), un Yukawa
Q u^c H_u ∏ φ^n existe a algún orden si y solo si la n única es entera y ≥ 0 y pasa ℤ6. En el
vacío de R592 **ningún** Yukawa (arriba, abajo, leptón) existe **a ningún orden**: core-29 lo
había visto hasta grado 10; ahora es exacto. Ningún vacío de c49 que conserve Pati–Salam da
masa a los quarks.

**En cualquier vacío que conserve el Modelo Estándar.** Un vev sobre una superposición de estados
(por ejemplo dentro de un multiplete del sector oculto) se desarrolla en monomios de estados de
peso, así que basta permitir vevs en **todos** los singletes del Modelo Estándar con B − L = 0 (66
clases; con supersimetría los de B − L ≠ 0 no pueden tener vev, R593). La pregunta «¿hay enteros
n ≥ 0 con Σ n_i μ_i = −(μ_Q + μ_u + μ_H) que pasen ℤ6?» es un problema de programación entera.
Resultado (grado más bajo, sin exigir todavía que los vevs formen un vacío plano):

| Yukawa | grado mínimo (las 66 clases) | sin los 2 estados que nunca pueden tener vev | tamaño ~ ε^(grado − 3), ε ≈ 0,1 |
|---|---|---|---|
| abajo (Q d^c H_d) | 4 | 5 (12 tripletes), 7, 8 | ~10⁻² (unos GeV) |
| arriba (Q u^c H_u) | 8 | 8 | ~10⁻⁵ (unos MeV) |
| leptón (L e^c H_d) | 8 | 8 | ~10⁻⁵ |

Los «2 estados» (clases 121 y 122) tienen un término cúbico φ³ propio que pasa las reglas:
nunca pueden tener vev, y el Yukawa de abajo de grado 4 necesitaba el 122. Dejando vevs también a
los dos ν^c (sin supersimetría) los grados no cambian.

**Lo que significa.** Como nuestras reglas son **necesarias** (dejan pasar de más, nunca de
menos), estos grados son **cotas inferiores**: en **ningún** vacío de c49 que conserve el Modelo
Estándar puede haber un Yukawa de arriba de grado menor que 8. Con vevs del orden de la escala FI
(ε ≈ 0,07–0,14) el Yukawa del top sería ≲ 10⁻⁴ en vez de ~1: **c49 no puede dar la masa del quark
top** (173 GeV, un dato experimental). La salida sería un vev mucho mayor a lo largo de una
dirección plana (un módulo), donde ε no es pequeño; no lo hemos encontrado.

**¿Hay un vacío plano con esos vevs?** No lo sabemos. Los 30 conjuntos mínimos de vevs que pide la
programación entera: 22 tienen ya una fuente F propia; para los otros, una construcción aleatoria
(añadir estados mientras el conjunto siga F-plano) nunca llega a un punto D-plano, y ninguna unión
de dos de los 12 vacíos es plana (los vacíos son aislados). Una búsqueda completa (programación
entera mixta con cortes perezosos, `yukawa_vacuum_milp`) funciona pero es lenta (≈ 9 s por corte,
cientos de cortes por Yukawa): **pregunta abierta**.

Confianza: **comprobado por código** (`test_r611_c49_yukawas`), con reglas necesarias (sin la regla
del momento H de grado alto) y sin coeficientes. La conclusión sobre el top es un **argumento físico**
apoyado en la cota de grado.

## 4. R612: el candidato de tres familias de c48 no se puede alcanzar con vevs

**El candidato** (R591). En c48, si SU(2)_L es la diagonal de dos SU(2) de nivel 1 (los
factores 4 y 7 de g0), hay una hipercarga con k_Y = 5/3 y tres familias (índice 3, 4, 4, 3, 4) más
2 (1,1)₋₁/₂ + 2 (3,1)₁/₆.

**Qué hace falta.** Para que solo quede la diagonal de SU(2)₄ × SU(2)₇, algún campo con vev
tiene que estar cargado bajo **los dos** factores a la vez y contener un singlete de la diagonal
(por ejemplo un bidoblete (2, 2), cuyo singlete es la combinación ε: w(+,−) − w(−,+)). Un vev de un
campo cargado solo bajo uno de ellos rompe ese factor por separado, nunca lo «ata» al otro.

**Lo que sale.**

* **Ningún** estado sin masa de c48 está cargado a la vez bajo los factores 4 y 7 (contamos los
  pesos: 0). Así que **ninguna** vev, ni de estados de peso ni de superposiciones, rompe
  SU(2)₄ × SU(2)₇ a su diagonal.
* Queda la vía indirecta: una diagonal de **tres** factores, atando 4 y 7 a través de un tercero.
  Los factores que comparten estados con 4 y con 7 son el 0, el 1, el 5 (y el su(4) y el SU(2)_R de
  Pati–Salam, que no sirven). Con la búsqueda completa de hipercargas (R591): diag(4, 1, 7) y
  diag(4, 5, 7) no dan tres familias con k_Y ≤ 11/3; **diag(4, 0, 7)** da exactamente el mismo
  índice 3, 4, 4, 3, 4 más los mismos exóticos con k_Y = 5/3, con SU(2)_L de **nivel 4** (el factor
  0 es de nivel 2).
* Pero los factores 0 y 7 solo se tocan en un estado sin torcer de tipo (3, 2) (pesos con etiqueta
  ±2 bajo el factor 0): 3 ⊗ 2 = 2 ⊕ 4 **no contiene singlete** de la diagonal. El único bidoblete
  con singlete diagonal, sin color y con Y = 0 es de (4, 0). Así que tampoco se puede formar
  diag(4, 0, 7).

**Conclusión.** En este punto del espacio de módulos, el candidato de tres familias de c48 **no
se puede realizar** con vevs de campos sin masa: el SU(2)_L diagonal no es el resultado de
ninguna ruptura. (Moverse del punto es dar vev a estados sin torcer, que ya están en la cuenta.)
Para completar: con SU(2)_L diagonal los singletes del Modelo Estándar tienen B − L de **los dos
signos** (+1 cinco veces, −1 dos), así que la obstrucción de R593 no aplicaría aquí; no sirve de
nada si la diagonal no se alcanza.

Confianza: **comprobado por código** (`test_r612_c48_diagonal_su2_unreachable`) más un argumento
de teoría de grupos (estándar).

## 5. R613: auditoría de cargas fraccionarias en c48

Aunque el vacío no exista, contestamos la pregunta de las cargas, porque es la misma en
cualquier modelo de este tipo. Carga eléctrica Q = T3 + Y (con T3 de la diagonal).

* **Los exóticos quirales** 2 (1,1)₋₁/₂ + 2 (3,1)₁/₆ son **un doblete** de un SU(2) oculto (el
  factor 3, de nivel 1): son la pieza (4, 1, 1) de un «doblete izquierdo» de Pati–Salam bajo el
  SU(2) equivocado. Como son quirales (índice neto 2), **no pueden ganar masa** mientras el grupo
  del Modelo Estándar no se rompa: no hay compañeros conjugados con los que emparejarse. Sus cargas
  cumplen Q ≡ 2τ/3 + d₃/2 (mód 1), con τ la trialidad de color y d₃ = 1 para un doblete del factor
  3. Si ese SU(2)₃ queda sin romper y **confina** (como el color), todos sus estados ligados tienen
  carga entera: la carga fraccionaria quedaría escondida, como la de los quarks. Es la salida
  clásica (Schellekens, Phys. Lett. B 237 (1990) 363, no releído). Si SU(2)₃ se rompe, quedan
  partículas libres de carga −½ que solo ganarían masa con la ruptura electrodébil (≲ 1 TeV):
  **excluidas por los experimentos**.
* **Otros 72 estados de peso** de color singlete tienen carga fraccionaria (½) que **ninguna**
  simetría oculta explica: dobletes (1, 2)₀ de la diagonal y singletes (1, 1)±₁/₂. Son vectoriales
  (vienen en pares conjugados), así que **podrían** ganar masa grande con vevs; no lo comprobamos
  porque no hay vacío (R612).

Confianza: **comprobado por código** (`test_r613_c48_charge_audit`); la confinación es un
argumento físico.

## 6. R614: los acoplamientos con un SU(2)_L de nivel 2 o 4

Evolución a un lazo desde M_cuerda = g · 5,27 · 10¹⁷ GeV (Kaplunovsky), sin umbrales, con
α_a⁻¹(M_cuerda) = k_a / α_cuerda (k_a el nivel), fijando α_cuerda con α_em(M_Z):

| niveles (k_Y, k_2, k_3) | espectro | sin²θ_W(M_Z) | α_s(M_Z) |
|---|---|---|---|
| (5/3, 1, 1) | MSSM | 0,215 | 0,21 |
| (5/3, 1, 1) | solo SM | 0,173 | no perturbativo |
| (5/3, 2, 1) | MSSM / SM | 0,297 / 0,315 | no perturbativo |
| (5/3, 4, 1) | MSSM / SM | 0,373 / 0,448 | no perturbativo |
| medido | | 0,2312 | 0,118 |

La primera fila reproduce R545. Un SU(2)_L de nivel 2 o 4 empeora mucho el ángulo de mezcla (en la
escala de cuerdas sin²θ_W = k_2 / (k_2 + k_Y): 6/11 con k_2 = 2, 12/17 con k_2 = 4, frente a 3/8 con
k_2 = 1) y la evolución no lo puede bajar hasta 0,23. Junto con R612: el candidato de c48 **no es un
modelo**. **No hay ningún vacío consistente de tres familias** al que aplicar el código de R545.

Confianza: **comprobado por código** (`test_r614_running_with_levels`; sin umbrales ni estados
exóticos ligeros).

## 7. R615: romper Pati–Salam sin supersimetría

**El problema** (R593). Con supersimetría, ningún vev D-plano rompe Pati–Salam al Modelo
Estándar: todos los ν^c (singletes del Modelo Estándar con B − L ≠ 0) tienen el mismo signo de
B − L y B − L no tiene término FI. Sin supersimetría (el propietario no la exige) la energía D sigue
ahí, pero ya no hace falta anularla: basta que el campo escalar de ν^c tenga masa al cuadrado
**negativa**, −μ².

**Lo que se puede calcular ya.**

1. **La parte cuártica.** Con todos los demás singletes del Modelo Estándar libres, la energía D
   mínima con |ν^c|² = x es (g²/2) · (5/4) · x² también en c49 (como en c52, c33, c48). El
   potencial V(x) = −μ² x + (5/8) g² x² tiene su mínimo en x₀ = 4μ²/(5g²): la escala de ruptura de
   Pati–Salam es del orden de μ (masa de los bosones W_R y de los leptoquarks M_V ~ g √x₀ ≈ 0,9 μ).
2. **Los acoplamientos que pueden volver negativa la masa.** Igual que el quark top vuelve negativa
   la masa del Higgs en el MSSM («ruptura radiativa»), hace falta un acoplamiento grande de ν^c. En
   c49 el ν^c tiene **acoplamientos renormalizables** (grado 3, sectores θ⁴ θ⁰ θ²) con dos campos
   que son dobletes del SU(2)₃ oculto: (4̄, 1, 2) × (4, 1, 1; 2) × (1, 1, 2; 2), invariante bajo
   Pati–Salam. Como uno de los campos es del sector sin torcer, el acoplamiento es del orden de g.
   En c52 el ν^c tiene el acoplamiento ν^c L H_u (el Yukawa del neutrino), también de grado 3.

**Estimación** (idea por comprobar). Si la supersimetría se rompe con masas blandas m₀ (todas
iguales) en la escala de cuerdas, la evolución a un lazo baja la masa de ν^c como
m²(μ) ≈ m₀² [1 − (3 N y²/8π²) ln(M_cuerda/μ)], con N = 2 (el doblete oculto) e y² ≈ g² ≈ 0,54. Se
hace negativa en ln(M_cuerda/μ) ≈ 8π²/(6 · 0,54) ≈ 24, es decir μ ≈ 10⁷ GeV, por encima de la cota
de los leptoquarks de Pati–Salam (~10⁶ GeV, por K_L → μ e). Las masas de los gauginos empujan en
sentido contrario, así que el resultado depende del espectro blando, que no conocemos. Sin
supersimetría ninguna en la escala de cuerdas, la masa de ν^c a un lazo es ~ (g²/16π²) M_cuerda² con
un signo que fija la diferencia bosones − fermiones del espectro que acopla a ν^c; entonces Pati–Salam
se rompería cerca de 10¹⁶ GeV.

**Lo que no se puede calcular aún.** El signo. Z6-II no tiene versión N = 0 «barata» (R365); la
mejor pista, Z6-II × Z2 con desplazamiento (R369, 9 candidatos sin taquiones), tiene la proyección
sin hacer. Con ella, la masa a nivel árbol de ν^c en la versión N = 0 se leería del espectro; a un
lazo hace falta la integral modular. **Siguiente paso concreto:** terminar la proyección de R369 en
el punto c49 y mirar si el escalar de ν^c queda con masa negativa (taquiónica) o positiva.

Confianza: acoplamientos y parte cuártica **comprobados por código**
(`test_r615_nu_couplings_and_estimate`); la estimación es un **argumento físico**.

## Qué es conocido y qué es nuestro

**Conocido:** reglas de selección de orbifolds (Hamidi y Vafa, Nucl. Phys. B 279 (1987) 465;
Dixon, Friedan, Martinec y Shenker, Nucl. Phys. B 282 (1987) 13; la versión completa para grado
alto, Kobayashi, Parameswaran, Ramos-Sánchez y Zavala, arXiv:1107.2137); niveles de Kac–Moody y
sin²θ_W en la escala de cuerdas (Dienes, arXiv:hep-th/9602045); carga fraccionaria y confinación en
cuerdas (Wen y Witten, Nucl. Phys. B 261 (1985) 651; Schellekens, Phys. Lett. B 237 (1990) 363);
ruptura radiativa (Ibáñez y Ross, Phys. Lett. B 110 (1982) 215). No releídos.

**Nuestro:** el test F exacto por independencia de los pesos; la búsqueda completa de c49; la
búsqueda de vacíos con Yukawa por programación entera con cortes perezosos; la imposibilidad de la
diagonal de c48; la auditoría de cargas; los acoplamientos de ν^c en c49.

## Siguiente paso

1. c49, Yukawas: terminar la búsqueda completa `yukawa_vacuum_milp` (acelerarla con los monomios
   invariantes pequeños como cortes previos); y, más importante, implementar la regla del momento H
   de grado alto (arXiv:1107.2137), que puede subir aún más los grados.
2. c49 y el top: buscar direcciones planas con vevs grandes (módulos) donde ε no sea pequeño.
3. Sin supersimetría: hacer la proyección de R369 (Z6-II × Z2) en c49 y leer el signo de la masa
   del ν^c.
4. Tres familias: el mapa de R595 sigue en dos familias de nivel 1; buscar otros puntos (c27 y
   c107 con otros representantes, Z6-I) antes que forzar diagonales.

## Referencias

* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez e I. Zavala, arXiv:1107.2137 (no releído).
* S. Hamidi y C. Vafa, Nucl. Phys. B 279 (1987) 465 (no releído).
* L. Dixon, D. Friedan, E. Martinec y S. Shenker, Nucl. Phys. B 282 (1987) 13 (no releído).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (no releído).
* X.-G. Wen y E. Witten, Nucl. Phys. B 261 (1985) 651 (no releído).
* A. N. Schellekens, Phys. Lett. B 237 (1990) 363 (no releído).
* L. E. Ibáñez y G. G. Ross, Phys. Lett. B 110 (1982) 215 (no releído).
* G. Valencia y S. Willenbrock, Phys. Rev. D 50 (1994) 6843, arXiv:hep-ph/9409201 (no releído).
* [core-29.md](core-29.md), [core-27.md](core-27.md), [nosusy-tachyon.md](nosusy-tachyon.md).

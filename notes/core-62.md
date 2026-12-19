# R970–R975 · ¿Rompen los tripletes ocultos la simetría R de P47?

Registros R970–R975 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-59.md](core-59.md) (R940–R946), [core-51.md](core-51.md) (R860–R866) y
[core-55.md](core-55.md). Código: [`src/strings4d/core_sixtytwo.py`](../src/strings4d/core_sixtytwo.py);
script de las partes lentas: [`scripts/core62_run.py`](../scripts/core62_run.py); pruebas rápidas:
[`tests/test_core_sixtytwo.py`](../tests/test_core_sixtytwo.py). Datos crudos en `local/core62/`
(no versionados). Solo aparecen los primos 2 y 3.

## Respuesta corta

El problema central de P47 es una simetría R exacta del plano 2. Hace que ningún vacío controlado
equilibre términos del superpotencial, y por eso el adjunto 24 queda sin masa. core-59 (R943) mostró
que, con vevs solo de singletes, la simetría aguanta hasta grado 15 (primera rotura a grado 16). Con
vevs de los tripletes del SU(3) oculto daba una **cota** de grado ≥ 10. Esa cota solo pedía peso
total cero en las componentes de los tripletes, sin comprobar que los índices de SU(3) se pudieran
contraer en un singlete.

**Lo que sale aquí:**

| pregunta | respuesta | estado |
|---|---|---|
| ¿Los términos de grado 10–12 que rompen R con tripletes son invariantes gauge de verdad? | **No.** El de grado 10 lleva el triplete de U2 cuatro veces, (#3)⁴·3̄, y Sym⁴(3) ⊗ 3̄ no contiene ningún singlete de SU(3). | comprobado por código (R970) |
| ¿Cuál es el primer grado de rotura con invariantes genuinos? | **13**, óptimo demostrado (cota dual 13). | comprobado por código (R970) |
| ¿Pueden valer no cero en una dirección plana en D, con el término FI? | **Sí.** Hay una dirección plana en D (con el FI cancelado por S0) en la que el término de grado 13 no se anula. | comprobado por código (R971) |
| ¿Basta eso para un vacío con el adjunto masivo? | **No, a vevs controlados.** Ver R972–R974. | argumento físico + comprobado por código |
| ¿Es 18 el óptimo de pares con masa en el vacío plano de core-59? | **Sí.** El programa entero termina en el óptimo (cota dual 18,01): 19 pares es imposible, y el óptimo es otra vez V16. | comprobado por código (R975) |

**Veredicto (R974).** Los tripletes ocultos rompen la simetría R del plano 2 a grado 13, antes que
los singletes (16), pero no rescatan a P47:

* todos los términos de rotura de grado 13 llevan, entre sus propios campos, un término cúbico
  simétrico 3 · 3̄ · singlete, diez órdenes más grande;
* el primer término de rotura sin un término simétrico de grado menor sobre sus campos (grado 14)
  obliga a F_X ≠ 0 a orden 2 para un campo sin vev;
* en 15 soportes aleatorios con un término de rotura (planos en D y sin simetría R en el
  soporte), el sistema F = D = 0 no converge nunca: el residuo normalizado queda en ~1.

Por tanto los vacíos controlados siguen siendo planos término a término, y el adjunto sigue sin
masa. El no-go de P47 (R863, R946) se mantiene.

**Confianza:**

* **alta** en el grado 13 y en la dirección plana en D: son programas enteros resueltos hasta el
  óptimo, con la teoría de invariantes de SU(3) exacta;
* **media** en «no hay vacío controlado con rotura»: es un argumento de tamaños más una búsqueda
  numérica (15 soportes), no exhaustiva;
* **alta** en que 18 pares es el óptimo del programa de vacío de core-59 (R975): HiGHS lo
  demuestra, dentro de las hipótesis del programa.

## 1. Los tripletes ocultos de P47

El grupo gauge de P47 contiene un SU(3) oculto (direcciones 6, 7, 8 de la red de 16 dimensiones).
Sus campos cargados, todos singletes de los dos SU(5), son:

| campo | sector | representación | R₂ corregida |
|---|---|---|---|
| #3 | U2 (no torcido) | 3 | **1** |
| #70, #93 | θ³ | 3 | 0 |
| #73, #80, #81 | θ³ | 3̄ | 0 |

Las otras cargas R₂ son las de core-59: 1/3 para los 21 singletes de θ y 0 para el resto. La ley
de la literatura pide Σ R₂ ≡ 1 (mod 3). Un término es **simétrico** si Σ R₂ = 1 y **rompe** la
simetría si Σ R₂ = 4, 7, … Si n_θ es el número de singletes de θ y n₃ el número de veces que
aparece #3, entonces Σ R₂ = n_θ/3 + n₃. Romper exige, por ejemplo, (n_θ, n₃) = (3, 3), (6, 2),
(9, 1), (0, 4) o (12, 0).

## 2. Cuándo un monomio de tripletes es un invariante (R970)

**La regla.** Con tres tripletes 3 y tres antitripletes 3̄, todos los invariantes de SU(3) son
polinomios en tres tipos de contracción (primer teorema fundamental para SL(3) con vectores y
covectores, *literatura*: H. Weyl, *The Classical Groups*, cap. II):

* el producto escalar a · b̄ = Σᵢ aᵢ b̄ⁱ de un 3 y un 3̄ (9 combinaciones);
* el determinante ε(a, a′, a″) de tres 3 **distintos**: ε(#3, #70, #93);
* el determinante ε(b̄, b̄′, b̄″) de tres 3̄ distintos: ε(#73, #80, #81).

Un ε con un campo repetido se anula, porque ε es antisimétrico. Por eso un contenido de campos
admite un invariante no nulo **si y solo si** es una suma de contenidos de esas contracciones. Son
condiciones lineales en enteros, así que caben en el programa entero de core-59.

**Comprobación independiente.** `invariant_dimension` cuenta los singletes de
⊗_f Sym^{n_f}(R_f) con la fórmula de caracteres de Weyl (multiplicidad del peso 0 en
χ · Π_{α>0}(1 − e^{−α})). Ejemplos:

* 3 ⊗ 3̄: 1 singlete;
* ε(3, 3′, 3″): 1;
* Sym³(3): **0**, aunque tiene peso total cero (e₁ + e₂ + e₃ = 0);
* Sym⁴(3) ⊗ 3̄: **0**.

**El resultado.** El mismo programa entero de core-59 (gauge, Z6, grupo espacial, las tres leyes R
corregidas, momento H, (ΦΦ̄)^p), en tres versiones:

| versión | condición de SU(3) | primer grado de rotura | ¿invariante? |
|---|---|---|---|
| core-59 (componentes) | solo peso cero | 10: (#3)⁴ · #73 · (#75)³ · (#82)² | **no** (Sym⁴(3) ⊗ 3̄ no tiene singlete) |
| exacta (contracciones) | invariante genuino | **13** (cota dual 13) | sí |
| una componente por triplete | genuino y plano en D de SU(3) | **13** | sí |

* Un ejemplo del grado 13: (#3 · #80)³ · (#82)³ · #8 · #25 · #31 · #89. Tiene tres singletes de θ
  y tres #3, así que Σ R₂ = 1 + 3 = 4.
* Con Σ R₂ = 7 el mínimo es 21; con p hasta 20 pares ΦΦ̄ sigue siendo 13.
* El control con Σ R₂ = 1 da el grado 3: los cúbicos 3 · 3̄ · singlete de core-51. Con la regla de
  la literatura hay exactamente 5: (#3, #73, #75), (#3, #80, #82), (#3, #80, #83), (#3, #81, #82)
  y (#3, #81, #83).

**Por tanto la simetría R del plano 2 es exacta hasta grado 12 también con tripletes**, y se rompe
a grado 13. Es antes que con solo singletes (16), pero no a grado 10.

*Estado:* comprobado por código (`first_r_breaking_su3`; pruebas `test_r970_*`).

## 3. Una dirección plana en D (R971)

**El ansatz de una componente.** Si cada triplete tiene una sola componente distinta de cero (en
la base de pesos), las partes no diagonales del término D de SU(3), Σ z_i z̄_j (i ≠ j), se anulan
idénticamente. Queda solo la parte de Cartan, que es lineal en las normas |z|². Además, todo
monomio de peso cero en ese ansatz es la restricción de un producto de contracciones:

* los pares 3, 3̄ de la misma componente son productos escalares;
* lo que sobra son ternas de tres 3 (o tres 3̄) distintos con las tres componentes distintas, es
  decir determinantes.

**El programa.** Se añade al programa entero la planitud D de Cartan con el término FI (la misma
ecuación que core-48: Σ_v n_v w_v + d w = −T, con n_v = |vev|² en unidades del FI). Se exige
n_v ≥ 10⁻³ en cada campo del término, se deja que otros singletes tomen vev y se minimiza la suma
de normas.

**El resultado:** el óptimo sigue en grado 13, por ejemplo

(#3 · #73)(#3 · #80)² · #18 · #20 · #21 · #60 · #75 · (#82)²,

con todos sus campos a norma 10⁻³ y el FI cancelado por S0 (#83, norma 12, como el vacío mínimo).
Es decir, **existe una dirección plana en D en la que el invariante de rotura no se anula**, y los
vevs pueden ser tan pequeños como se quiera frente al FI. El término no está prohibido por los
términos D.

*Estado:* comprobado por código (`test_r971_d_flat_direction_with_fi`).

## 4. Los términos de rotura llevan dentro un cúbico simétrico (R972)

Que un término de rotura pueda valer no cero no basta. Hace falta un vacío plano en F en el que
los términos se equilibren (core-51 §3). Aquí hay una estructura que lo impide a vevs pequeños.

**Grado 13.** He enumerado 400 contenidos de grado 13 (todos válidos: reglas, peso cero e
invariante de SU(3)). Todos tienen la misma forma: tres singletes de θ, tres #3, tres antitripletes
y cuatro singletes de θ³. Además, para los 60 primeros:

* **ninguno se factoriza** en cuatro términos simétricos permitidos (`factorisations`);
* **todos contienen un cúbico simétrico** 3 · 3̄ · s, con s un singlete de θ³ (los cinco de §2),
  como submulticonjunto.

**Prueba exacta para todo el grado 13.** Se repite el programa entero prohibiendo que los campos
del término contengan los de uno de los cinco cúbicos. El mínimo sube a **14**. Así que **todo**
término de rotura de grado 13 contiene un cúbico simétrico.

**Qué significa.** Si un término B de grado 13 vale no cero en un vacío, su cúbico C también vale
no cero, porque todos sus campos tienen vev. Como C es un submulticonjunto de B,

|B| / |C| = producto de las otras diez vevs de B ≤ ε¹⁰,

con ε la mayor vev en unidades de M_cuerda. Para ε = 0,2 eso es 10⁻⁷. Las ecuaciones F en las que
entra C quedan dominadas por términos simétricos, y para ellos vale el argumento de
Nelson–Seiberg de core-51: con coeficientes genéricos no se equilibran. La rotura solo puede
competir si ε¹⁰ ~ 1, es decir, con vevs a la escala de la cuerda.

**Grado 14, el término «sin escudo».** Por generación de cortes (`unshielded_breaking`: buscar B,
buscar el término simétrico más bajo sobre los campos de B, prohibir sus campos y repetir), el
primer término de rotura sin ningún término simétrico de grado menor sobre sus campos es

B₁₄ = #1 · (#3 · #73)³ · (#31)³ · #53 · #82 · #89 · #90 (grado 14, óptimo).

Sobre sus campos no hay ningún término simétrico. Pero:

* **el único término puro sobre esos campos es B₁₄** (hasta grado 28): entonces F = ∂W/∂φ ∝ B₁₄/φ
  y la planitud F obliga a B₁₄ = 0;
* **ampliar el soporte no ayuda a orden bajo.** Con #3 y #73 con vev, el cúbico (#3, #73, #75) da
  F_{#75} = c · v₃ v₇₃ ≠ 0 a orden 2 si #75 no tiene vev. Si #75 sí tiene vev, el cúbico es un
  término puro y volvemos al caso del grado 13.

*Estado:* comprobado por código (`unshielded_breaking`, `lowest_term_on_fields`,
`support_catalogue`; prueba `test_r972_breaking_term_contains_symmetric_cubic`). La conclusión
sobre tamaños es un argumento físico.

## 5. Búsqueda de vacíos por cancelación (R973)

Para no depender solo del argumento de tamaños, he repetido la búsqueda de core-51/55 con los
tripletes:

* **soportes:** un término de rotura plano en D (el programa de §3 con 6 singletes prohibidos al
  azar, semilla fija) más los campos de 2 términos al azar del catálogo de singletes de grado 5;
* **el catálogo del soporte** (`support_catalogue`), con las reglas de la literatura hasta grado 15:
  * todos los monomios puros de peso cero;
  * todos los términos X · M lineales en un campo X sin vev (sus términos F);
  * un término con dos componentes del mismo triplete solo se guarda si es la restricción de un
    producto de contracciones (`_genuine`);
* **filtros:** planitud D con el FI, y que no haya simetría R accidental en el soporte
  (N r = 1 sin solución);
* **resolución:** `core_fiftyfive.solve` (mínimos cuadrados con residuos F normalizados, que
  solo se anulan por cancelación; ξ = ε²/12 con ε = 0,2; 3 arranques por soporte; p = 0).

**Lo que sale** (*comprobado por código*, `scripts/core62_run.py cancel`; semillas 0–7, 15–23
y 30–34):

| | número |
|---|---|
| soportes generados | 22 |
| demasiado grandes (catálogo de grado 15 > 150 s, se saltan) | 7 |
| resueltos (todos planos en D y sin simetría R en el soporte) | 15 |
| **que convergen a F = D = 0** | **0** |
| residuo normalizado del mejor arranque | 0,96–1,34 |

* **Todos los términos de rotura que salen son de grado 13**, con 19 a 148 términos puros en el
  soporte.
* **Todos tienen la simetría R rota en el soporte:** el residuo de N r = 1 está entre 0,6 y 0,94.
* **El residuo normalizado se queda en ~1 en todos.** Es decir, no se cancela nada: el
  minimizador manda algunos vevs a cero (mínimo 10⁻³ o menos) o los sube por encima de 1 (hasta
  4,8). Es lo que predice §4: los términos de rotura son diez órdenes más pequeños que los cúbicos
  que llevan dentro, y no pueden equilibrarlos a vevs pequeños.
* **Con el sector de Φ** (p ≤ 3, primera prueba de §4 sobre un soporte de grado 13): el residuo
  baja a 0,03–0,2, pero solo porque A = |φ|² se escapa a 2–10⁹. Son vevs de Φ a la escala de la
  cuerda o más, como en core-55.

**La masa del adjunto.** En ningún vacío controlado se activa la rotura, así que el adjunto sigue
sin masa (todas las f_p = Σ c M se anulan término a término, R863). La búsqueda no es exhaustiva:
22 soportes de los muchos posibles, 3 arranques cada uno, coeficientes al azar de tamaño 1.

## 6. ¿Es 18 el óptimo de pares con masa en V16? (R975)

core-59 (R942) dejó el programa entero del vacío (`core_fiftyfive.mass_milp`) parado por tiempo:
3 semillas × 150 s, y 18 pares con masa como mejor solución, sin demostrar que fuera el óptimo.

**Lo que he probado primero** (`pair_relaxation`, descartado): una cota superior barata. Un par
solo puede tener masa si alguno de sus conjuntos de masa cabe, él solo, en un vacío plano; la
cota es el emparejamiento máximo de esos pares. Hace falta un programa entero por cada par posible
y casi todos los pares son posibles por separado, así que la cota sería débil. Lo paré a los
45 minutos.

**Lo que funciona:** el mismo programa de core-59, sin cambios (planitud D de Cartan con el FI,
planitud F término a término frente al catálogo de grado 6, conjuntos de masa hasta orden 6 para
los pares 5–5̄ y 10–1̄0), con un solo proceso y hasta 40 minutos. HiGHS **termina en el óptimo**
en 1445 s:

* valor del objetivo −18,0096 (18 pares, más un término secundario pequeño por cada vev);
* cota dual −18,0114.

El término secundario suma menos de 0,05, así que 19 pares darían un objetivo ≤ −19, por debajo de
la cota dual. **Ningún vacío de este programa da masa a 19 pares o más a orden 6: 18 es el
óptimo.** El soporte óptimo vuelve a ser V16.

*Estado:* comprobado por código (`scripts/core62_run.py v16milp`, `local/core62/v16milp.json`).
El óptimo es el del programa: normas entre 0,05 y 1000 en unidades del FI, planitud término a
término y solo vevs de singletes. No es una prueba rápida (24 minutos), así que no tiene test.

## 7. Veredicto y cambios en el registro (R974)

* **R943 se mantiene** en su parte de singletes (primera rotura a grado 16). Su frase «con los
  tripletes ocultos la cota es grado ≥ 10» se **afina**: con invariantes genuinos el primer grado
  es 13 (R970), y existe una dirección plana en D en la que el término no se anula (R971).
* **El no-go de P47 sigue en pie** (R863, R946): todos los términos de grado 13 llevan dentro un
  cúbico simétrico (R972), y ninguna búsqueda encuentra un vacío controlado con la rotura activa
  (R973). El adjunto sigue sin masa a vevs controlados (R974). Un adjunto masivo pide vevs ~ M_cuerda, y
  allí la expansión no está controlada.
* **Escala del adjunto si se fuerza.** Si de todos modos se acepta un vacío con términos de
  grado 13 activos, su tamaño natural es ε¹³ M_cuerda. Para ε = 0,2–0,3 eso da 4 · 10⁸ – 8 · 10¹⁰ GeV,
  frente a los 3,5 · 10¹³ GeV que pide la unificación supersimétrica (R865): de 400 a 10⁵ veces
  más ligero. Y si ε ~ 1, la jerarquía desaparece. *Argumento físico.*

## 8. Siguiente paso

1. Un argumento de tamaños riguroso (tropical): en cada ecuación F los términos dominantes deben
   cancelarse entre sí; mostrar que los dominantes son siempre simétricos para ε < ε₀.
2. Cerrar la línea P47 en el resumen: la simetría R del plano 2 aguanta hasta grado 12 con
   tripletes y 15 sin ellos, y los vacíos controlados son planos término a término.
3. Volver a la línea 6A (V\*) o a P50a/P50b con la regla correcta desde el principio.

## Referencias

* A. E. Nelson, N. Seiberg, *R-symmetry breaking versus supersymmetry breaking*, hep-ph/9309299.
* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137 (reglas de
  selección, momento H).
* N. G. Cabo Bizet et al., arXiv:1301.2322; H. P. Nilles et al., arXiv:1308.3435 (leyes R con las
  fases γ).
* H. Weyl, *The Classical Groups* (Princeton, 1939), cap. II: primer teorema fundamental de la
  teoría de invariantes para SL(n) (aquí n = 3).
* M. A. Luty, W. Taylor, hep-th/9506098: direcciones planas en D ↔ invariantes holomorfos.

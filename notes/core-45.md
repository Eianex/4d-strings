# R800–R806 · Las últimas clases Z6-II y el punto A1 + D4 + E6 + E8: búsqueda completa de marcos

Registros R800–R806 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026.
Continúa [core-39.md](core-39.md) (R740–R744) y [core-38.md](core-38.md) (R730–R736). Solo usamos
los primos 2 y 3. Código: [`src/strings4d/core_fortyfive.py`](../src/strings4d/core_fortyfive.py),
[`scripts/core45_frames.py`](../scripts/core45_frames.py) (marcos),
[`scripts/core45_spectra.py`](../scripts/core45_spectra.py) (filtros y búsquedas) y
[`scripts/core45_balanced.py`](../scripts/core45_balanced.py) (punto equilibrado). Datos:
[`tests/data/core45.json`](../tests/data/core45.json) y
[`tests/data/core45_balanced.json`](../tests/data/core45_balanced.json). Pruebas rápidas
(unos segundos, solo datos guardados y cuentas exactas pequeñas):
[`tests/test_core_fortyfive.py`](../tests/test_core_fortyfive.py).

## Respuesta corta

1. **La búsqueda de marcos ya es completa** (R800). Antes probábamos, en orden, los 40 primeros
   candidatos de una lista que solo usaba las raíces. Ahora generamos **todos** los candidatos
   compatibles con tres condiciones exactas: (a) todos los automorfismos del diagrama de Dynkin
   (core-17 solo probaba «−1», que en D4 y D_par no cambia nada); (b) que la torsión tenga orden 6
   en todo el retículo, no solo en las raíces; (c) el ajuste de nivel del sector torcido. El
   control funciona: en c96 sale exactamente el espectro de core-39.
2. **Por el camino apareció un fallo silencioso de las comprobaciones antiguas.** Un marco en el
   que todos los sectores torcidos quedan vacíos pasa las tres comprobaciones de core-32 sin
   comprobar nada. Todos los marcos de ese tipo que encontramos (en c70, c87 y c101) violan el
   ajuste de nivel. No son orbifolds válidos.
3. **Las cinco clases sin marco** (R801). c88, c89 y c70 **no tienen ningún marco consistente**:
   agotamos sus listas completas (96, 96 y 288 candidatos). c101 y c87 **sí lo tienen**. En c101
   el marco correcto está en la tercera clase exterior, que el tope de 40 nunca alcanzaba. En c87
   hace falta un intercambio de dos patas de D4, que el «−1» no da.
4. **c107 era un fallo del método** (R802): g_L contiene dos D4, y la Φ entera pide la trialidad de
   D4. Con ella, c107 tiene marcos consistentes (444 estados quirales). Su único suelo ≤ 1,7 es
   **5/3 con el color y su(2)_L dentro del su(6)₁, un ínfimo que no se alcanza**. Con la Y de 5/3
   las cargas están cuantizadas, Y es de SU(5) y hay **exactamente dos familias**: lo mismo que
   c75 y c83 (R742).
5. **A1 + D4 + E6 + E8 era redondeo** (R803): ahora tiene espectro exacto y certificado.
6. **Y resulta ser un quinto punto de tipo R621** (R804): con el color y su(2)_L dentro del su(6)₁,
   **tres familias exactas a k_Y = 5/3**, alcanzado, con todas las cargas cuantizadas. Pero Y es
   la hipercarga de un SU(5) que ningún vev que conserve el Modelo Estándar puede romper, y
   forzarlo cuesta k_Y ≥ 8/3, como en R622.
7. **Ningún punto nuevo con tres familias a 4/3 o 3/2** (R805). En c87, c101, c107 y el punto
   equilibrado, ninguna lectura baja de 1,7, salvo el 5/3 de SU(5). El filtro de core-38 solo deja
   5/3 (sin pegamento) en c87, c101 y c107. En el punto equilibrado hay una clase oculta con h = 13/12,
   que permitiría 4/3, pero la búsqueda confinada no encuentra nada por debajo de 1,7.

| Registro | Contenido | Confianza |
|---|---|---|
| R800 | Búsqueda completa de marcos (automorfismos del diagrama × shifts mód. 12 con σ'⁶ = 1 × ajuste de nivel); control c96; los marcos «consistentes» con sectores vacíos no están ajustados en nivel | comprobado por código (la universalidad de la constante 6E_R es argumento físico) |
| R801 | c88, c89, c70: sin marco consistente (listas completas agotadas); c101 (clase exterior 2) y c87 (clase exterior 1, intercambio de patas de D4): marcos consistentes | comprobado por código |
| R802 | c107: hace falta la trialidad de D4; marcos consistentes; único suelo ≤ 1,7 = 5/3 de SU(5), no alcanzado, con dos familias exactas | comprobado por código |
| R803 | A1 + D4 + E6 + E8: el fallo era el redondeo `fr`; espectro exacto con certificado (Cartan y etiquetas de Dynkin enteras) | comprobado por código |
| R804 | A1 + D4 + E6 + E8: tres familias exactas a 5/3 (SU(5) en su(6)₁, cargas cuantizadas), SU(5) irrompible en el presupuesto (≥ 8/3) | comprobado por código |
| R805 | Ningún punto nuevo con tres familias a 4/3 o 3/2 (c87, c101, c107, A1 + D4 + E6 + E8; ventana confinada vacía) | comprobado por código |

## 1. Lo básico: qué es un «marco» y por qué faltaban clases

Cada clase del censo Z6-II (R541) es un retículo par autodual Γ con una torsión g de orden 6. Para
leer los estados en el lenguaje del álgebra gauge cuatridimensional g0 hay que cambiar de marco
(core-17): se escribe la torsión como **σ' = Φ̂ · e(b · p)**, donde

* **Φ** es una isometría entera de Γ (la torsión vista en la base de raíces de g0). Φ se fija salvo
  un automorfismo del diagrama de Dynkin del álgebra izquierda g_L (la elección de ι);
* **b** es un vector de desplazamiento (shift) en el subespacio fijo; solo importan los números
  β_i = b · f_i (mód. 1) sobre una base f_i del retículo fijo I_1;
* **e(x) = exp(2πi x)**; **Φ̂** es el levantamiento estándar de Φ a los operadores de vértice.

Las raíces de g_L fijan b · s para cada suma de órbita s de una raíz, pero no fijan b del todo:
queda una lista de candidatos. core-32 y core-39 probaban esos candidatos en orden y paraban en el
número 40. Cada candidato se acepta si cumple tres comprobaciones (core-32): cuentas enteras de
estados en cada sector torcido, t_A central (Green–Schwarz) y sin anomalía cúbica.

**Qué cambiamos (R800).** Tres cosas, todas exactas:

1. **Todos los automorfismos del diagrama.** core-17 solo probaba «−1 en cada factor simple».
   Para A_n, D_impar y E6, −1 es el automorfismo del diagrama salvo un elemento de Weyl. Pero para
   **D4** (trialidad, un grupo S3 de 6 elementos) y para D_par (el cambio de los dos espinores) −1
   es un elemento de Weyl y no cambia nada. Ahora probamos **todos** los automorfismos del diagrama
   de g_L (también las permutaciones de factores iguales). Como los elementos de Weyl son
   automorfismos del retículo, que Φ sea entera solo depende de la clase exterior: la lista es
   completa.
2. **σ'⁶ = 1 en todo el retículo, no solo en las raíces.** En un estado e^{ip},
   σ'⁶ e^{ip} = (−1)^{χ_6(p)} e(b · s_6(p)) e^{ip}, con s_6(p) = p + pΦ + … + pΦ⁵ (un vector de
   I_1) y χ_6 el carácter de signo del levantamiento estándar. Hay que pedir
   b · s_6(p) + χ_6(p)/2 ∈ ℤ en una base de Γ. Si χ_6 no es trivial (Φ̂ de orden 12), b necesita
   denominador 12, que core-17 no permitía. Resolvemos raíces y orden 6 a la vez, módulo 12
   (eliminación sobre F_3 y levantamiento de F_2 a ℤ/4, unidos por el teorema chino del resto).
   La lista resultante es **completa**: todo b compatible con las raíces y con σ'⁶ = 1.
3. **Ajuste de nivel (level matching).** En el sector θ (y θ⁵) los momentos son P ∈ I_1* + w.
   T⁶ actúa como una fase constante solo si 6 · P²/2 (mód. 1) es igual en todo el coset:
   6 λ · μ ∈ ℤ en I_1* y 6 (w · λ + λ²/2) ∈ ℤ en una base. Lo comprobamos antes de calcular las
   trazas. **Con esto aparece un fallo de las comprobaciones antiguas:** un marco con todos los
   sectores torcidos vacíos pasa las tres comprobaciones de core-32 sin comprobar nada (las cuentas
   de un conjunto vacío son enteras). En la lista completa aparecen marcos así en c70 (144), c101 (2)
   y c87 (1), y todos tienen una constante de nivel distinta de 0 (ver abajo). core-27 ya los
   descartaba con una regla más tosca: «θ y θ² no vacíos».

**Control.** En c96 (espectro conocido de core-39, marco (0, 4)) la búsqueda nueva encuentra 6 de
24 candidatos consistentes, todos con los sectores 150 / 64 / 32 / 128 / 58 de core-39. La máquina
nueva reproduce el resultado antiguo.

Confianza: **comprobado por código** (`_solve_mod` contra fuerza bruta, prueba
`test_solve_mod_matches_brute_force`; recuento de automorfismos, `test_diagram_automorphisms`).

## 2. R801: las cinco clases sin marco

Notación: «clases exteriores» = automorfismos del diagrama de g_L con Φ entera; «raíces» = número
de shifts den-6 que solo cumplen las ecuaciones de las raíces (la lista que recorría core-39, por
clase exterior); «orden 6» = los que además cumplen σ'⁶ = 1 en todo Γ (la lista completa; en
estas clases el levantamiento estándar tiene orden 6, así que no aparece ningún denominador 12).

| clase | g_L | clases exteriores | raíces → orden 6 | candidatos | resultado |
|---|---|---|---|---|---|
| c88 | D4 + A5 + D7 | 24 | 36 → 4 | 96 | ninguno consistente (todos fallan la integridad: proyecciones 1/2, 1/6, …) |
| c89 | D4 + A5 + D7 | 24 | 36 → 4 | 96 | ninguno consistente (igual) |
| c70 | A2 + A5 + D7 | 8 | 1296 → 36 | 288 | ninguno consistente y ajustado en nivel: 144 fallan la integridad; los otros 144 pasan las comprobaciones de core-32, pero **todos** con el sector θ vacío (104 con θ y θ² vacíos) y constante de nivel 1/2 o 5/6 |
| c101 | A5 + D10 | 4 | 432 → 12 | 48 | **4 consistentes**: (2, 6) y (3, 6) con todos los sectores poblados (104 / 64 / 32 / 96 / 58, constante 0); (2, 9) y (3, 9) con θ vacío y constante 1/2 (no ajustados) |
| c87 | A1³ + A2² + D4 + D7 | 288 | 36 → 4 | 1152 | **consistente** en el sexto candidato, (1, 0): la clase exterior intercambia dos patas de D4 (nodos 16 ↔ 17); sectores 66 / 64 / 32 / 128 / 58, constante 0. Paramos en el primero (regla de core-32) |
| c96 (control) | D4 + D13 | 12 | 6 → 2 | 24 | 12 consistentes, todos con los sectores de core-39 (150 / 64 / 32 / 128 / 58) |

**La prueba de agotamiento.** Para c70, c88 y c89, la lista de candidatos es completa por
construcción: contiene todas las clases exteriores con Φ entera y todos los b (mód. 12) que
cumplen las raíces y el orden 6. Cualquier marco consistente tendría que estar en ella. Los hemos
probado **todos** (con las trazas completas, también en c70), y ninguno da a la vez proyecciones
enteras y ajuste de nivel. En c88 y c89 todos fallan ya la integridad. En c70, los 144 que la pasan
tienen el sector θ vacío y una constante de nivel distinta de 0: los excluyen a la vez la regla de
core-27 (θ no vacío) y el ajuste de nivel. Por tanto, dentro de
la construcción de core-17 (ι ajustada por las componentes de B1), estas tres clases **no dan un
orbifold consistente**. No es que falte cálculo: no hay espectro que calcular.

**La constante de nivel.** En el sector θ, 6(L0 − L̄0) = 6(P²/2 + E_L − E_R) + enteros. Los
marcos con estados sin masa en θ fijan c = 6(w²/2 + E_L) ≡ 6E_R (mód. 1). En todos los marcos
poblados que encontramos (c96, c101, c107) sale **c = 0**. La parte derecha (la torsión en los
planos derechos y la parte interna) es la misma en todo el censo, así que tomamos 6E_R ≡ 0 como
condición. Que sea universal es un argumento físico, no está comprobado clase por clase.
Confianza: **comprobado por código** (salvo esa universalidad).

## 3. R802: c107 era un fallo del método, no de la física

core-39 decía «Φ no entera con ninguna elección de diagrama». La razón: en c107,
g_L = D4 + D4 + D13. core-17 solo probaba −1 en cada factor, y en D4 el −1 está en el grupo de Weyl
(no cambia la clase). El ι correcto necesita la **trialidad** de D4 (el grupo S3 que permuta las
tres patas del diagrama). Con los 72 automorphismos del diagrama, 36 dan una Φ entera. Cada uno
tiene 2 shifts de orden 6, y los 8 que probamos son consistentes, con los mismos sectores
(162 / 64 / 32 / 128 / 58; constante de nivel 0). Barremos uno (el primero, regla de core-32).

**El espectro** (marco (0, 0)): g0 = su(2) + so(10) + su(6) + su(2)⁴ + su(2)₃ + u(1)⁴, 444 estados
quirales, 17 inmersiones, 34 lecturas.

* Las 16 lecturas con el color en el so(10)₁: el u^c más barato cuesta 704/519 ≈ 1,36 (pasan el
  filtro), pero **no hay tres familias por debajo de 1,7**.
* Las 18 lecturas con el color en el su(6)₁ (u^c desde 172/141 ≈ 1,22): solo las tres directas con
  su(2)_L **dentro del su(6)₁** llegan a **5/3**, y es un ínfimo **que no se alcanza**. Con la Y de
  5/3 exacta: 0 de 444 pesos y 0 de 82 raíces con carga fraccionaria, 12 raíces leptoquark (Y de
  SU(5), el caso de igualdad de R720) y contenido neto **2 × (Q + u^c + d^c + L + e^c)**. Es el
  mismo fenómeno que en c75 y c83 (R742): moviéndose dentro del plano vuelven las tres familias,
  pero entonces k_Y > 5/3 y por R720 alguna carga es fraccionaria.
* **Filtro de core-38:** con los factores ocultos de cada lectura (su(6)₁ o so(10)₁, su(2)₁, su(2)₃),
  la única entrada de la ventana es 5/3 sin pegamento. Ninguna clase oculta tiene h ≡ 1/12 o
  1/24, así que 4/3 y 3/2 son imposibles aquí. Y como 5/3 es un ínfimo, cualquier Y con tres
  familias tiene k_Y > 5/3, fuera de la ventana.

Confianza: **comprobado por código** (`test_r802_c107`).

## 4. R803: A1 + D4 + E6 + E8 era redondeo

El método sin χ termina bien (unos 12 minutos): 377 estados quirales, g0 = su(6) + su(3) + su(2) +
su(3) + su(2) + u(1)⁶. La aserción que fallaba es `fr`: redondeaba cada número con
`limit_denominator` y exigía un error < 10⁻⁸. Pero los pesos salen de una diagonalización numérica
con errores de ~10⁻⁷. Una carga 1,000000049 falla esa prueba con denominador ≤ 1000. Peor: una
entrada de la forma invariante 4,2222223 **la pasa**, con un racional falso de denominador grande en
vez de 38/9.

El arreglo (`core_fortyfive.snap`) toma el racional de **menor denominador** a menos de 10⁻⁵, y un
**certificado exacto** (`exact_certificate`) comprueba en aritmética racional que el resultado es
coherente: forma definida positiva, matrices de Cartan enteras en todos los factores, y etiquetas de
Dynkin enteras (2 (q, α)/(α, α) ∈ ℤ) para los 377 pesos en todas las raíces simples. Si un solo
número se hubiera redondeado mal, alguna etiqueta dejaría de ser entera. Además, ningún factor
tiene anomalía cúbica.

Confianza: **comprobado por código** (`test_r803_balanced_exact_certificate`, sobre los datos
guardados).

## 5. R804: los espectros nuevos en el presupuesto

**A1 + D4 + E6 + E8** (R804). Niveles de los factores: su(6)₁, su(3)₁, su(2)₁, su(3)₂, su(2)₃.
10 lecturas (5 inmersiones × 2):

| color / su(2)_L | lectura | u^c | tres familias ≤ 1,7 | confinado (por clase oculta) |
|---|---|---|---|---|
| su(6) / su(6) (SU(5)) | directa | 4/3 | **5/3, alcanzado** | h = 0: 5/3; las demás (h = 1, 13/12, 2), nada ≤ 1,7 |
| su(6) / su(6) | conjugada | 4/3 | ninguna | nada |
| su(6) / su(3)₁ | ambas | 56/39, 4/3 | ninguna | nada |
| su(6) / su(2)₁ | ambas | 4/3 | ninguna | nada (incluida h = 13/12) |
| su(3)₁ / su(6) | ambas | 4/3, 16/9 | ninguna | nada |
| su(3)₁ / su(2)₁ | ambas | 4/3, 20/9 | ninguna | nada (h = 25/12, 13/12) |

**El punto 5/3.** En su mínimo: índices 3, 3, 3, 3, 3. El contenido neto bajo SU(3) × SU(2) × U(1)_Y
es **exactamente tres familias**: 3 × (Q, 1/6) + 3 × (u^c, −2/3) + 3 × (d^c, 1/3) + 3 × (L, −1/2) +
3 × (e^c, 1). Los 377 estados tienen carga cuantizada. Las cuatro raíces simples del su(5) son las
0–3 del su(6), y tiene 6 raíces leptoquark. Ninguna la rompe un vev de un singlete del Modelo
Estándar con Y = 0. Los 5 singletes con carga de SU(5) tienen Y ≠ 0, y forzar cualquiera a Y = 0
con tres familias cuesta k_Y = 8/3 (o 217/36). Es **el mismo resultado que R621–R622** en
A2 + D4 + E6 + E8 y A2² + D4 + E6 + E8 (allí también 8/3).

**La ventana confinada.** La clase oculta h = 13/12 (por ejemplo, la del su(3)₁ con el su(2)₃)
tiene k_min = 4/3 (R730: 7/12 + 13/12 + 4/3 · 1/4 = 2, un entero). Aparece en tres de las cinco
inmersiones. Pero la búsqueda exacta con las cargas cuantizadas módulo esa clase no encuentra
ninguna Y con tres familias por debajo de 1,7. **4/3 está permitido por el pegamento, pero no
lleva tres familias.**

**c87** (R805). g0 = su(4)₁ + su(2)₁⁶ + su(2)₃ + u(1)⁶, 348 estados quirales, 6 inmersiones (color
en el su(4)₁), 12 lecturas. El u^c más barato cuesta 2288/1515 ≈ 1,51 (pasan todas menos las de
472/131), pero **ninguna tiene tres familias por debajo de 1,7**. El filtro de core-38 solo deja
5/3 sin pegamento.

**c101** (R805). Los dos marcos poblados ((2, 6) y (3, 6), 16 lecturas cada uno): ningún u^c baja
de 1,7 (20/3 y 40/21). Los dos marcos con θ vacío ((2, 9), (3, 9); no ajustados en nivel, los
barrimos igual por si acaso): 11 lecturas pasan el filtro de u^c, ninguna tiene tres familias
≤ 1,7. El filtro de core-38 solo deja 5/3 sin pegamento.

Confianza: **comprobado por código** (`test_r804_balanced_sweep`, `test_r805_new_spectra_no_window_point`;
búsquedas acotadas completas por debajo de 1,7 y reverificadas en racionales).

## 6. R805–R806: balance

| conjunto | estado tras core-45 | tres familias ≤ 1,7 |
|---|---|---|
| Z6-II con color de nivel 1 (83 clases) | 78 de core-32/39 + c87 + c101 + c107 = **81 con espectro**; c70, c88, c89 **sin orbifold consistente** (listas completas agotadas). **El censo está cerrado** | ninguna con tres familias netas; los únicos 5/3 (c75, c83, c107) son SU(5) con dos familias |
| forma equilibrada (R520, 6 puntos) | **6 de 6** con espectro | 5/3 de SU(5) en cinco puntos (los cuatro de R621 + A1 + D4 + E6 + E8), irrompible en el presupuesto |

**Para el objetivo.** Las clases que faltaban eran el último sitio donde podía esconderse un
k_Y = 4/3 o 3/2 con tres familias (core-38). Ya no queda ninguna. En todo lo calculable, la
única puerta con tres familias y k_Y ≤ 1,7 sigue siendo el SU(5) de nivel 1 dentro de un su(6)₁,
ahora en cinco puntos, y en ninguno se puede romper ese SU(5) sin salirse del presupuesto. Las
líneas que siguen abiertas son las mismas: romper el su(6)₁ de forma geométrica (core-36: no
funciona a orden 2 o 3), el nivel 2 (core-44) o algo fuera del censo.

## 7. Lo que no está hecho

* **Los demás marcos de c87.** Paramos en el primer marco consistente (6 de 1152 candidatos).
  Su levantamiento estándar tiene orden 12, pero las ecuaciones de orden 6 solo dejan shifts de
  denominador 6. Otros marcos consistentes de c87, si los hay, darían otros modelos.
* **Universalidad de 6E_R ≡ 0.** La leímos de los marcos poblados. Una derivación directa desde
  los estados derechos (core_sixteen.right_states) la cerraría.
* **Ajuste de nivel en θ² y θ³.** Solo comprobamos el coset de θ y θ⁵. Los sectores θ², θ³ y θ⁴
  quedan cubiertos por la integridad de las proyecciones, como en core-32.
* **Un marco por clase.** En c101 y c107 barrimos uno o dos marcos consistentes por clase (todos
  los de c107 tienen los mismos sectores). No probamos que sean equivalentes.
* **Cuantización en todo el retículo**: como en core-39, la auditoría mira los pesos sin masa y las
  raíces de g0.

## Siguiente paso

1. El censo Z6-II de nivel 1 está cerrado. Con cinco puntos SU(5) en su(6)₁ y ninguno rompible por vevs, el problema sigue siendo
   geométrico: buscar una ruptura de orden 6 (no 2 ni 3) del su(6)₁ en A1 + D4 + E6 + E8, que tiene
   otros factores ocultos (su(3)₂, su(2)₃) distintos de los de R621.

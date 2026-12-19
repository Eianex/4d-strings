# R910–R915 · ¿Está P47 dentro del marco 6A que da D = 4?

Registros R910–R915 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_fiftysix.py`](../src/strings4d/core_fiftysix.py);
pruebas rápidas (unos 6 s): [`tests/test_core_fiftysix.py`](../tests/test_core_fiftysix.py).
Parte de [intrinsic-core-status.md](intrinsic-core-status.md) (R134, el teorema de D = 4),
[core-17.md](core-17.md) (marcos «red + desplazamiento»), [core-47.md](core-47.md) (P47) y
[core-50.md](core-50.md) (P50a, P50b y las 75 clases de desplazamientos).

## Respuesta corta

**Veredicto (c), con un puente.** P47 está **fuera** de la familia de marcos 6A que da D = 4. Pero
cumple tres de las condiciones de selección del teorema: P1, C y F.

1. **Qué fija el argumento de D = 4** (R910). El teorema R134 habla del giro de los **24 bosones
   izquierdos transversos**: 2 de espacio-tiempo, 6 geométricos y 16 de la red gauge. No fija la red
   gauge: la red de Narain Γ^{22,6} es única, así que «E8 × E8 o Spin(32)/Z2» es solo una elección de
   punto de módulos. Lo que sí fija es **cómo actúa el giro sobre los 16 bosones gauge**. Con la
   rotación Z6-II sobre los geométricos, la forma 6A pide que el giro gauge actúe sobre el Cartan con
   forma **1²2¹3²6¹**. Un orbifold simétrico con desplazamiento (P47) tiene, en su marco natural,
   la forma **1¹⁶2¹6¹**. El lado derecho solo entra por la condición C, que da los ángulos Z6-II.
2. **Prueba que no depende del marco** (R911). La energía izquierda más baja de cada sector torcido
   es un invariante. Cualquier marco 6A exige E_L ≥ (−1/6, −1/3, −1/2) en los sectores θ, θ², θ³.
   **P47 da (−1/6, −1/3, 0)**. Cumple **P1 exactamente**: el vacío del primer sector torcido vale
   −1/6, el mismo «1/6» de la cadena. **P50b y 4 de las 6 realizaciones de P50a dan
   E_L(θ²) = −2/3 < −1/3**: no son giros 6A en ningún punto de módulos.
3. **Ningún cambio de marco convierte P47 en 6A** (R912, R913). Probamos todos los elementos del
   grupo de Weyl de so(32) de orden que divide a 6 (296 tipos de ciclos con signo) y las dos
   elevaciones centrales. La clase de P47 admite 31 formas gauge, pero ninguna es 1²2¹3²6¹. El
   resultado no cambia en puntos con su(3)³ realzado (10 marcos geométricos, una lista más amplia
   de lo necesario), ni con la red de Niemeier N(D16 E8). Tampoco funciona para ningún
   desplazamiento local de P47, P50a o P50b.
4. **Sí existe una clase Spin(32)/Z2 dentro del marco 6A** (R914). De las 75 clases Z6-II de
   desplazamientos, 7 son marcos 6A, y **solo una cumple además P1**:
   **V\* = (0⁷, 1/6, (1/3)⁷, 1/2)**. Sus energías torcidas son **exactamente** (−1/6, −1/3, −1/2), las
   de 6A sin ningún momento extra. Su grupo sin romper es SO(14) × SU(7) × U(1)³.
5. **Consecuencia** (R915). Hoy la historia de D = 4 y la fenomenología de P47/P50 están
   **desacopladas**. En P47, D = 4 sale de compactificar T⁶, no del mecanismo 6A. El puente es
   parcial: P47 comparte P1, C y F, pero no H4 (la forma 6A). La vía para unirlas es V\*.

| Registro | Contenido | Confianza |
|---|---|---|
| R910 | La cadena de D = 4 fija la forma del giro de los 24 bosones izquierdos, no la red gauge. Para Z6-II, 6A exige la forma gauge 1²2¹3²6¹. El marco natural de P47 es 1¹⁶2¹6¹ | argumento físico (la aritmética de formas está comprobada por código) |
| R911 | Energías torcidas invariantes: P47 (−1/6, −1/3, 0) cumple P1. P50b y 4/6 de P50a violan la cota en θ² (−2/3) | comprobado por código, exacto |
| R912 | Ningún reencuadre de Weyl de so(32) da 6A para P47 ni para ningún desplazamiento local de P47/P50. El diccionario de la representación vectorial está comprobado numéricamente | comprobado por código, exacto |
| R913 | Tampoco en puntos su(3)³ ni en N(D16 E8). La mezcla de geometría y gauge en puntos realzados por líneas de Wilson queda abierta | comprobado por código, con hipótesis indicadas |
| R914 | Censo de las 75 clases: 40 pasan la cota, 28 cumplen P1, 7 son 6A y 1 es 6A con P1 (V\*) | comprobado por código, exacto |
| R915 | Veredicto (c) con puente: P47 cumple P1, C y F, pero no H4. Siguiente paso: tres familias en V\* | argumento físico |

## 1. Lo básico: qué es una «forma» y de dónde sale el 6A

**Bosones transversos.** En el cono de luz, la cuerda heterótica tiene 24 bosones que se mueven a la
izquierda y 8 a la derecha (más los fermiones de la derecha). Si el espacio-tiempo tiene D
dimensiones, D − 2 de esos 24 son direcciones transversas del espacio-tiempo. En D = 4 son 2. Los
otros 22 son internos: en una compactificación heterótica, 6 son las coordenadas izquierdas del
toro T⁶ y 16 son los bosones de la red gauge (E8 × E8 o Spin(32)/Z2).

**Forma de un giro.** Un giro g de orden 6 actúa sobre los 24 bosones con autovalores que son
raíces sextas de la unidad. Contamos a₁ autovalores 1, a₂ autovalores −1, a₃ pares de giros de
120° y a₆ pares de giros de 60°, con a₁ + a₂ + 2a₃ + 2a₆ = 24. La **forma** ∏ d^{m_d} se lee así:
m₆ = a₆, m₃ = a₃ − a₆, m₂ = a₂ − a₆ y m₁ = a₁ − a₂ − a₃ + a₆. Ejemplo: 6A = 1²2²3²6² tiene
a = (8, 4, 4, 2). Comprobación: 8 + 4 + 2·4 + 2·2 = 24.

**El vacío del sector torcido.** Cada ciclo de longitud d equivale a un bosón sobre una cuerda d
veces más larga, con energía de vacío −1/(24d). En el sector torcido por g^k, la energía de vacío
de los osciladores es E_k = −(1/24)·Σ m_d·mcd(d, k)²/d. Para 6A:

* k = 1: −(1/24)(2/1 + 2/2 + 2/3 + 2/6) = −(1/24)·4 = **−1/6**;
* k = 2: −(1/24)(2 + 2·4/2 + 2/3 + 2·4/6) = −(1/24)·8 = **−1/3**;
* k = 3: −(1/24)(2 + 2/2 + 2·9/3 + 2·9/6) = −(1/24)·12 = **−1/2**.

**El teorema** (R134) dice: si g es una permutación de bosones libres (H4), con el primer nivel
torcido sin masa, E_g = −1/6 (P1), con el canal 1/6 + 1/3 de la derecha (C), sin sectores triviales
a la izquierda (F) y solo con los primos 2 y 3, entonces g tiene forma 6A, y como 6A tiene m₁ = 2,
sale D = 4.

## 2. R910: qué parte del argumento toca la red gauge

* **El lado derecho** solo entra por la condición C. Los ángulos del giro derecho Z6-II son
  1/6, 1/3 y −1/2, y su suma es cero, que es la condición de supersimetría de la hoja de mundo.
* **El lado izquierdo** es donde vive el 6A. La forma 6A se refiere a los 24 bosones izquierdos, y
  16 de ellos son los de la red gauge. Así que **el argumento sí restringe el sector gauge, pero no
  la red: restringe cómo actúa el giro sobre ella**.
* **La red no queda fijada.** La red de Narain par y autodual de signatura (22, 6) es única salvo
  isometría (literatura: Narain 1986; las heteróticas E8 × E8 y Spin(32)/Z2 están conectadas por
  módulos de T-dualidad, Ginsparg 1987). El marco 6A ya se ha realizado en la red de Leech, en N(A₁²⁴) y en
  puntos racionales de Γ^{22,6} con raíces D4 + E7 + E8 y similares. Esos puntos son la «fenomenología
  E8 × E8» de core-26 a core-45.

**Las cuentas.** La rotación Z6-II, v = (1, 2, −3)/6, actúa sobre los 6 bosones geométricos
izquierdos con un par de 60°, un par de 120° y dos autovalores −1. Su forma es 1⁻²2¹6¹ (dimensión
−2 + 2 + 6 = 6). Con los 2 externos (1²) queda 2¹6¹ sobre 8 bosones. Un desplazamiento gauge V no
mueve el Cartan: forma 1¹⁶. El marco natural de P47 sobre los 24 es **1¹⁶2¹6¹**, con vacío
−(1/24)(16 + 1/2 + 1/6) = −25/36. Para llegar a 6A, el giro gauge tendría que ser
6A / (1² · 1⁻²2¹6¹) = **1²2¹3²6¹** sobre los 16 bosones gauge (2 + 2 + 6 + 6 = 16).

**Pero la forma depende del marco.** Un desplazamiento e(V·p) de un álgebra gauge no abeliana se
puede conjugar con un automorfismo interior a un elemento que gira otro Cartan (core-17; Kac, *Infinite
dimensional Lie algebras*, cap. 8). Por eso heterotic-six-a.md encontró 6A en un modelo Z6-I de E8 × E8
con desplazamientos. La pregunta correcta es, por tanto: **¿hay algún marco en el que el giro de P47
tenga forma 6A?** Las secciones 3 y 4 la responden.

## 3. R911: la prueba invariante, las energías de los sectores torcidos

**La idea.** Conjugar el giro no cambia el espectro. En particular, no cambia la energía izquierda
más baja de cada sector torcido, E_L(θ^k) = mín (L₀ − 1). En un marco «isometría Φ + desplazamiento b»,
los estados torcidos tienen L₀ − 1 = (vacío de los osciladores de Φ) + (osciladores) + ½ p_L², y los
dos últimos sumandos son ≥ 0. Así que **cualquier marco 6A exige E_L(θ^k) ≥ (−1/6, −1/3, −1/2)**, y P1
exige la igualdad en θ.

**En P47.** E_L(θ^k) = −1 + δ_k + h_k, donde δ_k = ½ Σ η(1 − η) es el desplazamiento de punto cero
de la geometría (η = parte fraccionaria de k·vᵢ) y h_k = mín ½(P + V_g)² es el mínimo sobre la red
gauge y sobre todas las clases de puntos fijos (V_g es el desplazamiento local).

* θ: δ₁ = ½(1/6·5/6 + 1/3·2/3 + 1/2·1/2) = ½·22/36 = 11/36, y h₁ = 19/36. E_L = −1 + 11/36 + 19/36
  = **−1/6**.
* θ²: δ₂ = 2/9 y h₂ = 4/9. E_L = **−1/3**.
* θ³: δ₃ = 1/4 y h₃ = 3/4. E_L = **0** (≥ −1/2).

**P47 cumple P1.** No es automático. La condición de nivel de Z6-II, 6(V² − v²) ∈ 2ℤ, permite
h₁ ∈ {1/36, 7/36, 13/36, 19/36, 25/36, …}, y de las 75 clases solo 28 tienen h₁ = 19/36.

**P50a y P50b.** Con la línea de Wilson de orden 3, algunos puntos fijos de θ² tienen h = 1/9, así
que E_L(θ²) = −1 + 2/9 + 1/9 = **−2/3**, por debajo de la cota −1/3. **P50b y 4 de las 6 realizaciones
de P50a no pueden ser giros 6A en ningún marco ni en ningún punto de módulos.** Las otras 2
realizaciones de P50a dan (−1/6, −1/3, 0). Tienen el mismo espectro sin masa: el invariante también
ve estados con masa.

Confianza: **comprobado por código, exacto** (`test_r911_invariant_energies_p47_p50`, los 53
modelos de tres familias de core-50).

## 4. R912–R913: ningún reencuadre lleva P47 a 6A

**El método.** El álgebra de vértices de la red D16⁺ tiene como grupo de automorfismos Spin(32)/Z2
(D16⁺ no tiene automorfismos de diagrama). Un marco es un elemento que conserva otro Cartan y actúa
sobre él con un elemento w del grupo de Weyl de D16: permutaciones con un número par de cambios de
signo. En la representación vectorial:

* un ciclo positivo de longitud d con fase θ (la fase es libre en el toro fijo) tiene exponentes
  θ + j/d, con j = 0, …, d − 1;
* un ciclo negativo de longitud 1 da los autovalores reales +1 y −1; uno de longitud 3 da
  {+1, −1, ω, ω², −ω, −ω²}. Con un número par de ciclos negativos se agrupan en planos de exponentes
  0, 1/2, 1/3 y 1/6.

La clase de un desplazamiento es su multiconjunto de residuos plegados más dos paridades
(`core_fifty.canonical_shift`). Para cada uno de los **296 tipos de ciclos con signo** de orden que
divide a 6, buscamos todas las fases y comparamos clases exactas, con las dos elevaciones centrales
(V y V + e₁; las dos son elevaciones de w). El diccionario está comprobado con matrices explícitas
(`test_r912_vector_dictionary_numeric`).

**Resultado.** La clase de V47 admite 31 formas gauge, desde 1¹⁶ (el marco natural) hasta 1²2⁷.
**Ninguna es 1²2¹3²6¹.** Lo mismo vale para cada desplazamiento local del sector θ de P47, P50a y
P50b. Usamos el grupo de Weyl entero de so(32), aunque las líneas de Wilson lo reducen, así que el
«no» es robusto.

**Puntos realzados del toro** (R913). En el punto su(3)₁ de cada plano A2, también la rotación
geométrica izquierda se puede reencuadrar. Permitimos más opciones de las que hacen falta: plano 1
(60°, exterior) y plano 3 (−1, exterior) por cualquier automorfismo fuera del grupo de Weyl de A2;
plano 2 (Coxeter, interior) por la identidad o por el Coxeter. Salen 10 marcos geométricos y 10
formas gauge objetivo. **P47 no alcanza ninguna.**

**Niemeier** (R913). En la imagen de 24 bosones con la red N(D16 E8) = D16⁺ ⊕ E8, un automorfismo 6A
sería un par (w₁, w₂) ∈ W(D16) × W(E8) con forma producto 6A. Para las 31 formas de P47, el cociente
6A / (forma gauge) **nunca es siquiera una forma válida de 8 dimensiones**. (Que la heterótica
Spin(32)/Z2 corresponda a N(D16 E8) es la imagen del «bosonic string map»; aquí la usamos solo
como argumento físico.)

**Lo que no cubrimos.** Hay puntos de módulos donde las líneas de Wilson realzan el álgebra y mezclan
bosones gauge y geométricos. Ahí un reencuadre podría mezclar los dos sectores. La prueba
invariante de R911 no lo excluye para P47: P47 pasa las tres cotas.

Confianza: **comprobado por código, exacto**, con la hipótesis de marcos producto (R913).

## 5. R914: la clase V\*, el Spin(32)/Z2 que sí es 6A

Recorremos las 75 clases Z6-II de Spin(32)/Z2 (sin líneas de Wilson):

| | clases |
|---|---|
| total | 75 |
| pasan la cota 6A de energías | 40 |
| cumplen P1 (E_L(θ) = −1/6) | 28 (P47 está aquí) |
| son marcos 6A (genéricos; los mismos 7 en su(3)³) | 7 |
| son marcos 6A **y** cumplen P1 | **1: V\*** |

**Una comprobación de coherencia.** Ninguna de las 35 clases que violan la cota es alcanzable por
un marco 6A. El diccionario de Weyl y la cota de energías son cálculos independientes, y coinciden.

**V\* = (0⁷, 1/6, (1/3)⁷, 1/2).** Sus energías torcidas son E_L = (−1/6, −1/3, −1/2): **exactamente**
los vacíos de 6A, sin momento torcido en ningún sector. Es el caso en que el giro es literalmente una
permutación 6A con P1. Las raíces con α·V ∈ ℤ son 84 + 42 = 126, así que el grupo sin romper es
**SO(14) × SU(7) × U(1)³** (rango 7 + 6 + 3 = 16). Su forma gauge 1²2¹3²6¹ deja como complemento 2¹6¹
(Z6-II más espacio-tiempo), que es una clase de W(E8). Por tanto V\* también cabe en N(D16 E8) con un
automorfismo 6A.

core-50 no exploró V\*: buscaba un SU(5)₂ diagonal y pedía dos bloques unitarios de tamaño ≥ 5. V\*
solo tiene uno, SU(7).

Confianza: **comprobado por código, exacto** (`test_r914_shift_class_census`). Las clases de W(E8)
salen de palabras aleatorias (21 formas de orden que divide a 6).

## 6. R915: veredicto

* **(a) P47 dentro del marco 6A: no.** P47 viola H4: su giro no es un marco 6A en ningún marco
  producto que sepamos construir.
* **(b) compatible pero no derivado: en parte.** P47 cumple P1 (calculado: E_L(θ) = −1/6), C (los
  ángulos Z6-II 1/6, 1/3 y 1/2 son su giro) y F (ningún sector torcido es trivial a la izquierda).
* **(c) fuera, con la historia de D = 4 desacoplada: es la respuesta honesta hoy.** En P47, D = 4
  viene de compactificar 10 dimensiones en T⁶, no de la forma 6A. P50a y P50b están más lejos todavía,
  porque violan la cota en θ².

**Qué haría falta para un Spin(32)/Z2 compatible con 6A:**

1. un giro gauge en la clase **V\*** (es la única de las 75 con 6A y P1);
2. líneas de Wilson que mantengan E_L(θ^k) ≥ (−1/6, −1/3, −1/2) en todos los puntos fijos (P50 falla
   justo aquí) y un marco 6A del giro completo;
3. tres familias. El SM tendría que vivir en SO(14) × SU(7) × U(1)³ y sus rupturas por líneas de
   Wilson; por ejemplo, SU(5) ⊂ SU(7) de nivel 1, con k_Y = 5/3 según R720 si las cargas están
   cuantizadas.

Confianza del veredicto: **argumento físico** sobre resultados comprobados por código.

## Siguiente paso

**core-57: búsqueda de tres familias sobre V\*.** Hay que escanear las líneas de Wilson de orden 3
(plano 2) y de orden 2 (plano 3) que conservan la cota de energías y la forma 6A, con el motor de
core-47 y core-50 y filtros SU(5) ⊂ SU(7) o SO(10) ⊂ SO(14). Si sale un modelo de tres familias, la
historia de D = 4 y la fenomenología quedarían unidas en un mismo modelo.

## Referencias

* K. S. Narain, Phys. Lett. B 169 (1986) 41 (red Γ^{22,6}, par y autodual).
* P. Ginsparg, Phys. Rev. D 35 (1987) 648 (las dos heteróticas, conectadas en 9D).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (automorfismos de orden finito).
* B. Bakalov y V. G. Kac, arXiv:math/0402315 (automorfismos torcidos de VOA de red).
* Aldazabal, Font, Ibáñez y Uranga, arXiv:hep-th/9508033 (Spin(32)/Z2 Z6-II, base de core-46/47).

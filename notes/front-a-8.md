# R1160–R1167 · Frente A-8: el vacío del modelo B, su simetría R y el quark top

Registros R1160–R1167 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_a8.py`](../src/strings4d/front_a8.py), sobre el motor exacto de
[`front_a3.py`](../src/strings4d/front_a3.py) y los modelos de [`front_a5.py`](../src/strings4d/front_a5.py)
y [`front_a6.py`](../src/strings4d/front_a6.py). Pruebas: [`tests/test_front_a8.py`](../tests/test_front_a8.py)
(las rápidas tardan menos de un segundo; las del modelo B necesitan `STRINGS4D_SLOW=1`, alrededor de
un minuto). Continúa [front-a-6.md](front-a-6.md) y responde a su §9.

## La idea en un párrafo

El modelo B da tres familias exactas del Modelo Estándar con k_Y = 3 (sin²θ_W = 1/4 a la escala de
la cuerda), pero solo si el SU(6) oculto se rompe. Faltaban tres cosas: (1) una regla de selección
de la carga R bien derivada, porque sin ella no se sabe qué términos del superpotencial existen;
(2) un vacío, es decir, valores de campos que anulen el término de Fayet–Iliopoulos y todos los
términos D y F; (3) ver qué pasa con el top. Aquí: (1) la regla R sale **exacta** pasando la
rotación de Coxeter de A₂ a un desplazamiento (teorema de Kac). Las fases de los estados
fundamentales torcidos son δ·P, con P el vector más corto de una clase lateral de A₂. Esas fases
cancelan exactamente los novenos de front-a-6 y dependen de forma cuadrática de la clase de pegado.
(2) **Hay vacíos**: de 400 direcciones planas en D (con el término FI anulado), 288 son planas en F
**a todos los órdenes**. Una de ellas lo es incluso sin la regla R. En todas, el SU(6) oculto
acaba en un solo SU(3), SU(3)_F se rompe y las 54 cargas fraccionarias siguen cargadas bajo un
SU(3) oculto que no se rompe, así que pueden confinarse. (3) El top es el doblete del sector ⅙, con
el único Yukawa cúbico de tipo «arriba» entre los campos ligeros (rango 1). Hay un error en
front-a-6 que corregimos: el test del tau usaba un Higgs con la hipercarga cambiada de signo. Con el
signo correcto sí hay un término cúbico de tipo tau. Lo que no sale bien: las masas de los quarks
«abajo» ligeros, que en dos de los tres vacíos de referencia no aparecen a ningún orden.

| Registro | Contenido | Confianza |
|---|---|---|
| R1160 | Regla R exacta: ρ = Coxeter(A₂), fases δ·P − q₂/3; todas en tercios | argumento físico (teorema de Kac) comprobado con código |
| R1161 | No hay otra simetría R: el centralizador en D₄ son las potencias de θ_D4 | comprobado con código |
| R1162 | Yukawas con la regla R; top cúbico sobrevive; corrección del tau de front-a-6 | comprobado con código (condicionado a R1160) |
| R1163 | Vacíos planos en D y F a todos los órdenes; qué rompen; cargas fraccionarias confinables | comprobado con código |
| R1164 | Con singletes neutros, el SU(6) no se queda en SU(3) × SU(3): acaba en un SU(3) | argumento físico apoyado en código |
| R1165 | Masas vectoriales; los pares tipo u y el par de dobletes extra los protege la simetría R | comprobado con código (rango genérico) |
| R1166 | Top = doblete del sector ⅙ (rango 1); tau a orden 5; quarks abajo, mal | comprobado con código |
| R1167 | Veredicto | argumento físico |

## 1. Lo básico: qué es una regla de selección y por qué hacía falta

**El superpotencial.** En una teoría supersimétrica las interacciones entre partículas de materia
(los Yukawas que dan masa a los quarks, por ejemplo) vienen de un polinomio W de los campos, el
superpotencial. Un término como Q·u^c·H_u da masa al quark top cuando el Higgs H_u toma un valor de
fondo. En la cuerda, cada término de W existe solo si pasa unas **reglas de selección**: unas
cantidades conservadas que la suma de los campos del término tiene que respetar.

**Las tres reglas.**

1. *Gauge*: la suma de los pesos (las cargas) de los campos es cero en las 28 coordenadas.
2. *Sectores*: cada campo nace en un sector torcido a = 0, 1, …, 5 (cuántas veces «da la vuelta» con
   el giro de orden 6). La suma de los sectores es múltiplo de 6.
3. *Carga R*: una simetría ρ de la superficie de la cuerda que gira el plano interno de ángulo ⅓.
   Como gira también las coordenadas θ del superespacio, el superpotencial entero tiene una carga
   fija bajo ρ. Front-a-6 no pudo imponer esta regla: el cálculo ingenuo daba fases en novenos.

**Por qué salían novenos.** Un campo del sector a tiene su momento H (el número cuántico del
fermión en ese plano) desplazado por a·⅓. Si ρ gira ⅓, la fase es e^{2πi·(momento)/3}, y
(a/3)/3 = a/9: novenos. Falta la fase con la que ρ actúa sobre el **estado fundamental torcido**
de los bosones. El motor modular de front-a3 no la puede dar: para obtener la traza de ρ en el
sector a habría que relacionarla con el sector sin torcer por S y T. Eso solo es posible si g^a y ρ
generan un grupo cíclico, y no lo generan cuando el orden de g^a es múltiplo de 3.

## 2. R1160: la fase exacta, pasando la rotación a un desplazamiento

**El truco.** La red de Narain contiene vectores puramente derechos de A₂. Eso significa que la
teoría madre tiene corrientes derechas de SU(3) a nivel 1. La rotación de Coxeter de A₂ (girar el
plano de A₂ un tercio de vuelta) es un elemento del grupo de Weyl de SU(3). Un teorema clásico de Kac
dice que su levantamiento a la teoría es **conjugado** (mediante una rotación interna de SU(3)) a un
desplazamiento puro: ρ ≅ e^{2πi δ·P}, con

  δ = (vector de Weyl)/3 = (α₁ + α₂)/3,

donde α₁ y α₂ son las raíces simples de A₂ y P es el momento derecho en A₂. Con un desplazamiento
todo se vuelve aritmética de redes. En el sector a, P recorre la clase lateral A₂ + c + a·δ, donde c
es la clase de pegado (una de las 3 clases de A₂*/A₂ que lleva el momento izquierdo). Los estados
sin masa están en el vector más corto, y la fase buscada es δ·P en ese vector.

**Ejemplo, sector 1, clase c = 0.** El vector más corto de A₂ + δ es δ mismo. Su norma es
δ² = (2 + 2 − 2)/9 = 2/9. La mitad de la norma, 1/9, es justo la energía del vacío de un bosón
complejo girado un tercio: ½·⅓·⅔ = 1/9. Su fase es δ·δ = 2/9. Para c ≠ 0 el vector más corto es,
por ejemplo, −α₂/3, con la misma norma 2/9 y fase δ·(−α₂/3) = −1/9 ≡ 8/9.

| sector a | fase δ·P, c = 0 | fase δ·P, c = ±1 |
|---|---|---|
| 1 y 4 | 2/9 | 8/9 |
| 2 y 5 | 7/9 | 1/9 |
| 0 y 3 | 0 | (sin estados sin masa) |

**Los novenos se cancelan.** La fase total de un campo escalar es δ·P − q₂/3, donde q₂ es su momento
H en el plano ⅓. El signo relativo lo fija el propio motor: en el sector a, q₂ ≡ −a/3 (mód 1).
Sumando, todas las fases de los 422 estados del modelo B caen en **tercios** (0, ⅓, ⅔). La fase
ingenua sí daba novenos. Que se cancelen no lo hemos impuesto: es la comprobación de que ρ tiene
orden 3, como debe.

**La dependencia en la clase es cuadrática.** c = +1 y c = −1 dan la misma fase y c = 0 otra
distinta. Una dependencia lineal la absorbería la invariancia gauge (la suma de las clases de un
término es cero). Una cuadrática no: es información nueva.

**La regla.** Para un término Φ₁⋯Φ_n de W, la suma de las fases de los escalares tiene que ser
⅔ (mód 1). El valor sale de pedir que el Yukawa ψψφ⋯φ sea invariante: los fermiones tienen fase
desplazada por s₂/3 respecto a su escalar, con s = (½, ½, ½) el peso del gaugino. Por eso la suma
de escalares es −2s₂/3 ≡ ⅔. Coincide con el término U₁U₂U₃ de los campos sin torcer.

**Confianza.** Argumento físico (teorema de Kac y la conjugación) con comprobaciones por código: las
fases caen en tercios, el estado fundamental es único y su energía es 1/9. No es una comprobación
independiente con una función de partición girada, que el motor cíclico no puede calcular en estos
sectores. *(Código: `rho_phase`, `ground_phase`; pruebas `test_r1160_*`.)*

**R1161: no hay más simetrías R** *(comprobado con código)*. Las rotaciones de D₄ que conmutan con
θ_D4, actúan trivialmente en D₄*/D₄ y conservan la orientación de los dos planos son exactamente las
6 potencias de θ_D4, que ya están en el grupo generado por g y ρ. ρ (de orden 3) es la única simetría
R nueva. *(Búsqueda exhaustiva en Aut(D₄), de orden 1152: `d4_centralizer_rotations`.)*

## 3. R1162: los Yukawas con la regla R, y una corrección

| término | solo gauge y sectores (front-a-6) | con la regla R |
|---|---|---|
| top cúbico Q₅ u^c H_u (sectores 5, 3, 4) | 18 | **18, sobrevive** |
| top cuártico del triplete Q_F (2, 2, 4, 4) | 18 | **0, eliminado** |
| bottom cúbico (2, 4, 0) y (5, 4, 3) | 18 + 6 | 18 + 6 |
| tau cúbico L e^c H_d | 0 en front-a-6, **por un error** | (3, 5, 4) y (4, 5, 3): 2 + 2 |

**La corrección.** En la orientación en que el motor lista los estados (el Modelo Estándar
conjugado), L tiene y = +½ y e^c tiene y = −1. Para que la suma sea cero, el Higgs del tau tiene que
tener y = +½, igual que el del bottom. Front-a-6 usó y = −½: la suma daba ½ − 1 − ½ = −1, y ningún
término podía pasar la regla gauge. El «no hay Yukawa del tau» de R1155 era automático. **R1155 queda
superado por R1162.** *(Comprobado con código: `test_r1162_yukawas_with_r_rule`.)*

## 4. R1163–R1164: el vacío

**Qué hay que conseguir.**

* Romper el SU(6) oculto de modo que la hipercarga Y₃ (k_Y = 3) quede intacta.
* Anular el término FI del U(1) anómalo, que obliga a que algunos campos tomen valor.
* Que todos los términos D (uno por generador gauge) y todos los términos F (las derivadas de W)
  sean cero.
* No tocar SU(3)_c × SU(2)_L × U(1)_Y: solo pueden tomar valor los singletes del Modelo Estándar con
  Y₃ = 0. Hay 75.

**El campo clave.** Uno de esos 75 (del sector 4) es una componente de un **20** del SU(6) oculto:
la que es singlete de SU(3) × SU(3). Rompe exactamente las 18 raíces que k_Y = 3 necesita romper y
ninguna más. Es la ruptura buscada en un solo campo.

**Planitud D.** Cada campo toma valor en una sola componente de peso w. Entonces los términos D
fuera de la diagonal se anulan solos. Los diagonales piden Σ n_w·w = −λ·t_A, con n_w = |φ_w|² ≥ 0 y
λ > 0, donde t_A es la dirección del U(1) anómalo (con Tr Q_A > 0, así que el término FI es
positivo). Es un programa lineal. Con objetivos aleatorios, salen 400 direcciones distintas que
contienen el 20, cada una con un punto exacto en números racionales.

**Planitud F a todos los órdenes.** Un término peligroso es un monomio (valores)^m · X, con X
cualquier campo, que pasa las tres reglas: daría F_X ≠ 0. Los pesos de los campos con valor tienen
un núcleo de dimensión 1 con signos mezclados. Por eso, para cada X, las soluciones enteras m ≥ 0 de
Σ m_i w_i = −w_X son los puntos enteros de un segmento acotado, y se pueden listar **todos**. El
resultado vale a todos los órdenes y es exacto.

| reglas impuestas | direcciones planas en F a todos los órdenes (de 358 donde el método aplica) |
|---|---|
| gauge + sectores + R | **288** |
| solo gauge + sectores | 4 |

La regla R es decisiva. Si estuviera mal, la mayoría de los vacíos caería. Pero hay 4 direcciones
que son planas **sin necesitarla**. Guardamos tres vacíos de referencia: A (13 campos), B (15) y C
(15, plano incluso sin la regla R). *(Comprobado con código: `test_r1163_*`.)*

**Qué rompen** (igual en las 288):

| grupo | antes | después |
|---|---|---|
| SU(3)_c × SU(2)_L × U(1)_{Y₃} | intacto | intacto |
| SU(6) oculto (bloque 2) | SU(6) | **un SU(3)** |
| SU(3)_F (familias, en D₄) | SU(3) | roto |
| SU(3) del bloque 4 | SU(3) | roto |
| SU(3) del bloque 3 | SU(3) | **intacto** (ningún singlete neutro lleva su carga) |
| U(1) anómalo | — | roto (término FI anulado) |
| U(1) extra | 8 | 2 en el vacío A, 0 en B y C |

**R1164: por qué un SU(3) y no SU(3) × SU(3)** *(argumento físico apoyado en código)*. Para anular
el término D del 20 hace falta otro campo con carga en el bloque 2. Entre los singletes neutros, solo
los 9 antitripletes del sector 3 la tienen, y todos son antitripletes del segundo SU(3). Hay que usar
tres componentes distintas (la suma de los tres pesos de un 3̄ es cero), y eso rompe ese SU(3) entero.
k_Y = 3 no cambia, porque Y₃ sigue intacta. Que un valor genuinamente no abeliano (varias
componentes de un mismo campo) lo evite no lo hemos buscado.

**Cargas fraccionarias.** Hay 54 estados sin color con carga eléctrica fraccionaria. En los tres
vacíos, **todos** siguen cargados bajo el SU(3) oculto que queda o bajo el SU(3) del bloque 3. Pueden
confinarse en estados ligados de carga entera, como los quarks en los protones. Ninguno queda libre.
Todos los campos del Modelo Estándar son singletes de esos grupos ocultos.

## 5. R1165: qué toma masa

Masas vectoriales a todos los órdenes en el vacío A. Contamos el rango genérico de la matriz de
masas para una componente de SU(3) × SU(2): el emparejamiento máximo del grafo de entradas no nulas.

| clase | partículas, conjugadas | pares con masa |
|---|---|---|
| tipo d (3̄, 1, ⅓) | 17, 14 | 7 |
| tipo e (1, 1, 1) | 14, 11 | 5 |
| dobletes (1, 2, ½) | 10, 7 | 5 |
| tipo u (3̄, 1, −⅔) | 7, 4 | **0** |
| doblete de quarks extra | 4, 1 | **0** |
| cargas fraccionarias | 18 + 9 pares | **0** (no hay término gauge posible) |

**Los pares tipo u y el par de dobletes extra los protege la simetría R.** Sus términos de masa
existen con las reglas gauge y de sectores, pero ninguno pasa la regla R. Pasa en los 288 vacíos (con
hasta seis campos de fondo). Es la versión de cuerdas de un mecanismo conocido: una simetría R deja
ligeras partículas vectoriales hasta que la ruptura de la supersimetría la rompe. Entonces su masa
sería del orden de la ruptura, quizá TeV. *(Argumento físico.)* Sería una predicción comprobable: 4
pares de quarks vectoriales de tipo u y un par de dobletes de quarks ligeros. Front-a-6 (R1153)
necesitaba precisamente un par (3, 2, ⅙) ligero para que k_Y = 3 encajara con los acoplamientos
medidos. Con 4 pares de tipo u en vez de 2 de tipo d el ajuste a un lazo **no lo hemos rehecho**.

## 6. R1166: el top, el bottom y el tau

«Ligero» quiere decir que el campo no está emparejado en todo emparejamiento máximo de la matriz de
masas (descomposición de Dulmage–Mendelsohn). Los campos que sí lo están son pesados y no tienen
componente en los estados sin masa. Orden = número de campos del término.

| Yukawa entre campos ligeros | vacío A | vacío B | vacío C |
|---|---|---|---|
| top: Q₅ u^c H_u (sectores 5, 3, 4) | **3** | **3** | **3** |
| arriba, triplete de familias | 6 | — | 5 |
| abajo | 7 | ninguno | ninguno |
| tau | 5 | 5 | 5 |

* **Top** *(comprobado con código)*. El único Yukawa cúbico de tipo arriba es el del doblete Q₅ del
  sector ⅙, el singlete de SU(3)_F: rango 1 a primer orden. Las otras dos familias lo tienen con
  dos o tres campos de fondo más, es decir, suprimido por potencias de ⟨φ⟩/M_cuerda. Es una
  jerarquía de tipo top. **Respuesta a la pregunta 3:** el doblete del sector ⅙ no se mezcla en una
  familia pesada. El par vectorial extra queda ligero (§5), así que el top es directamente Q₅.
* **Bottom y tau.** Los d^c y el doblete de los términos cúbicos (2, 4, 0), (5, 4, 3) y del tau
  cúbico son **pesados** en todos los emparejamientos. Entre campos ligeros, el tau sale con dos
  campos de fondo (orden 5) en los tres vacíos. **Respuesta:** sí, el Yukawa del tau aparece con
  valores de fondo.
* **Quarks abajo: el punto débil.** En el vacío A aparecen a orden 7. En B y C no aparecen a ningún
  orden del superpotencial. Si esto se mantiene, los quarks d, s y b serían sin masa en esos vacíos
  (salvo efectos no holomorfos o de la ruptura de supersimetría). *(Comprobado con código, con las
  hipótesis de rango genérico.)*

## 7. R1167: qué significa

* **Prometedor.**
  * La regla R sale de un principio limpio (Kac) y no de un ajuste. Además explica por sí sola por
    qué los novenos eran un síntoma.
  * Hay vacíos supersimétricos consistentes, planos a todos los órdenes, que hacen exactamente lo que
    k_Y = 3 pedía. Uno no depende de la regla R.
  * Las cargas fraccionarias quedan confinables y el top sale como el único Yukawa cúbico.
  * La misma simetría R protege quarks vectoriales ligeros, justo del tipo que el ajuste de los
    acoplamientos necesitaba.
* **No prometedor / abierto.**
  * Masas de los quarks abajo: ausentes en B y C, muy suprimidas en A.
  * Sobreviven un SU(3) oculto y el SU(3) del bloque 3: hay que estimar sus escalas de confinamiento.
  * El vacío A deja 2 U(1) extra (posibles Z′).
  * La regla R no tiene una comprobación independiente.
* **Callejones señalados.**
  * Romper el SU(6) solo a SU(3) × SU(3) con valores de una sola componente: imposible (R1164).
  * El «no hay tau» de front-a-6: era un error de signo.

## 8. Siguiente paso concreto

1. **Quarks abajo:** recorrer los 288 vacíos buscando uno con Yukawas de tipo abajo de bajo orden
   entre campos ligeros. Si ninguno lo tiene, mirar valores no abelianos de varias componentes.
2. **Comprobación independiente de la regla R:** la traza de ρ en el sector 3 es calculable con el
   motor cíclico (⟨g³, ρ⟩ es cíclico). Es una prueba parcial del signo y de la normalización.
3. **Ajuste a un lazo** con el contenido ligero real de estos vacíos: 4 pares tipo u, 1 par
   (3, 2, ⅙), los dobletes ligeros y el SU(3) oculto.

## Referencias

* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge University Press (1990),
  cap. 8 (automorfismos de orden finito; el levantamiento del elemento de Coxeter es conjugado al
  automorfismo principal). Citado de memoria por capítulo.
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (comprobada en front-a-3).
* M. Dine, N. Seiberg, E. Witten, *Fayet–Iliopoulos terms in string theory*, Nucl. Phys. B 289 (1987)
  589, doi:10.1016/0550-3213(87)90395-6 (el término FI del U(1) anómalo; referencia estándar, no
  comprobada aquí en línea).
* Los métodos de direcciones planas «estrictas», campo a campo, siguen la práctica de los modelos
  heteróticos fermiónicos (Cleaver, Faraggi, Nanopoulos y colaboradores). No damos un arXiv concreto
  porque no lo hemos comprobado.

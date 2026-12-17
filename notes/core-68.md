# R1030–R1037 · Marcos 6A que mezclan geometría y gauge, y la cuenta honesta de familias

Registros R1030–R1037 (hilo del issue #130, revisión de Astra de core-61, core-64 y core-66). Autor
`opus-5.5-high`, 17 de diciembre de 2026. Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_sixtyeight.py`](../src/strings4d/core_sixtyeight.py); barrido:
[`scripts/core68_scan.py`](../scripts/core68_scan.py); datos: `tests/data/core68.json`; pruebas
rápidas: [`tests/test_core_sixtyeight.py`](../tests/test_core_sixtyeight.py). Continúa
[core-66.md](core-66.md) (R1010–R1016), [core-64.md](core-64.md) (la auditoría de filtros) y
[core-61.md](core-61.md) (R960, R966).

## Respuesta corta

Hemos construido todos los puntos realzados invariantes bajo θ, con raíces que mezclan gauge y toro
o sin ellas, y en cada uno buscamos un marco 6A con aritmética exacta.

1. **El punto genérico, ya exacto** (R1031). La conjugación exacta en G_A que core-66 dejó sin
   programar está hecha. Los **80 modelos 12/12 son 6A**, todos con un marco explícito D4 + 3A2. Eso
   incluye los 4 que core-66 dejó sin marco. Ningún modelo abierto lo es en el punto genérico, tampoco
   los 13 de 8/12 cuya traza sí encajaba (la traza no basta).
2. **Los 216 abiertos** (R1032, R1033). Ninguno tiene un marco 6A en ningún punto **interior**
   (8094 pruebas exactas: 4047 puntos con las dos formas posibles del plano 1). En los puntos
   **exteriores**, donde el giro del toro no es un elemento de Weyl, aplicamos dos pruebas
   necesarias. Resultado:
   * **147 no son 6A en ningún marco**, con mezcla incluida;
   * **69 quedan indecididos**: tienen algún punto exterior que pasa las dos pruebas (con el plano 1
     genérico: 474 del plano 3, 116 del plano 2 con y0² = 4/3 y 288 con los dos planos exteriores).
   * **Ninguno sale 6A.**
3. **Sin líneas de Wilson** (R1035). La misma búsqueda reproduce R1012: V\* tiene marcos en sus puntos
   interiores y las otras 5 clases que pasan R960 no tienen ninguno.
4. **Familias, sin trampas** (R1036). El «como mucho 2 familias» de core-61 es un **índice neto**: el
   número de (3, 2) menos el de (3̄, 2), sumado sobre todas las demás cargas. Ninguna masa, mezcla ni
   cambio de módulos que respete SU(3) × SU(2) lo cambia. En los 296 modelos vale como mucho 2 (87, 129
   y 80 modelos con 0, 1 y 2). Las copias brutas llegan a 5 o 6 (40 modelos tienen ≥ 3), pero siempre
   con espejos. El experimento fija neto = 3 en (3, 2)_{1/6} y no admite quarks quirales exóticos. Por
   tanto, **neto ≤ 2 está excluido por el experimento, hagan lo que hagan los espejos**.
5. **Veredicto** (R1037). V\* con líneas de Wilson discretas en SU(3)³ **no da tres familias**, ni en
   los 80 modelos 6A ni en los 216 abiertos. Lo único que queda abierto, y solo para los 69 indecididos,
   es si son 6A en un marco torcido (puntos exteriores). Quedan además las hipótesis de §5. **Para
   la física, la cuestión está cerrada; para las matemáticas del marco, no del todo.**

## 1. Lo básico: qué es un «marco 6A» y por qué importan los puntos realzados

El modelo es la cuerda heterótica Spin(32)/Z2 compactificada en el orbifold Z6-II del toro SU(3)³.
Hay 16 bosones gauge izquierdos (la red D16⁺) y 6 del toro (tres planos complejos). El orbifold está
generado por un único operador θ̂: gira los planos del toro (60°, 120° y 180°) y desplaza los bosones
gauge con el vector V\* = (0⁷, 1/6, (1/3)⁷, 1/2). Las líneas de Wilson W (orden 3, plano 2) y W5, W6
(orden 2, plano 3) están dentro de la red de Narain Γ(A).

Una **forma** (o «tipo de marco») resume cómo actúa una matriz de orden 6 sobre una red. Se escribe
1^a 2^b 3^c 6^d y quiere decir que el polinomio característico es (x−1)^a (x²−1)^b (x³−1)^c (x⁶−1)^d.
Por ejemplo, un giro de 60° en un plano (autovalores e^{±iπ/3}) tiene polinomio x² − x + 1 =
(x⁶−1)(x−1)/((x²−1)(x³−1)), es decir, forma 1·2⁻¹3⁻¹6. La pregunta de core-56 (R134) es si existe
un **marco** en el que θ̂ sea «isometría de red × fase», con forma **2²3²6²** sobre los 22 bosones
izquierdos internos (2·2 + 3·2 + 6·2 = 22). A eso lo llamamos ser 6A.

En el punto genérico del espacio de módulos solo hay los bosones gauge sin romper (las raíces R_A,
vectores de norma 2 de Λ_A). Pero en puntos especiales del toro aparecen raíces nuevas que **mezclan**
un vector gauge x y un momento del toro y: (x, y) con x² + y² = 2. Allí el grupo gauge crece (por
ejemplo D16 + plano 3 → D18) y hay más elementos de Weyl con los que cambiar de marco. core-66 dejó
216 modelos abiertos justo por eso: pasan las pruebas invariantes R960 y R960\*, pero no el filtro
local 12/12, así que solo podrían ser 6A en un marco que mezcle gauge y toro.

## 2. R1030: el método (exacto, aritmética racional)

**Los puntos.** Un punto invariante bajo θ queda descrito por la red Y_i de momentos izquierdos en
cada plano realzado:

* plano 3 (θ = −1, T3 y U3 libres): Y3 generado por uno o dos vectores de norma 1 o 2;
* plano 2 (giro de 120°, U2 = ω fijo): Y2 = Z[ω]·y0 con y0² ∈ {2/3, 4/3, 2};
* el plano 1 no tiene línea de Wilson y nunca mezcla, así que un marco es un producto (plano 1) ×
  (resto). Con T1 genérico, el plano 1 aporta el giro de 60° (forma 1·2⁻¹3⁻¹6). En su punto SU(3),
  ese giro es un automorfismo **exterior** de su(3) a nivel 1. Por el teorema de Kac, todo elemento
  de la componente exterior es conjugado a σ·e(t), donde σ es la inversión del diagrama (una
  reflexión, forma 2) y t está en su recta fija. Así que el plano 1 también puede aportar la forma 2,
  y eso cambia la forma buscada en el resto. La forma −1 no es posible: sus levantamientos tienen
  orden ≤ 4 y el giro tiene orden 6. Probamos las dos opciones.

Cada vector y lleva una **etiqueta** c(y) del grupo discriminante Λ_A\*/Λ_A (la clase gauge a la que
está pegado), con q(c) = −y²/2 y b(c, c′) = −y·y′ mod 1. Enumeramos todas las configuraciones
etiquetadas consistentes (`plane2_options`, `plane3_options`): un superconjunto de las realizables,
que es la dirección segura para un «no hay marco».

**Las raíces.** (x, y) con y ∈ Y, x ∈ Λ_A + c(y) y x² + y² = 2: raíces gauge (y = 0), del toro puras
(x = 0) y mixtas.

**Interior o exterior.** θ̂ actúa como el desplazamiento V en la parte gauge y como el giro ρ en Y.
Si las raíces puras del toro contienen A1² (plano 3), A1 (recta del plano 3) o A2 (plano 2), ρ es un
elemento de Weyl y el punto es **interior**: θ̂ restringido a la red L del punto es el elemento de
toro u0 = V + x_ρ (x_ρ = (β1+β2)/4, β/4 o ρ_A2/3). Si no, el punto es **exterior**: ρ es un
automorfismo exterior del álgebra realzada. Comprobado: un elemento de W(R) que fija la parte gauge
punto a punto está generado por reflexiones en raíces puras (Steinberg), así que el criterio es
exacto.

**Marcos en un punto interior (exacto).** Un marco 6A es un w′ ∈ W(R) cuya forma sobre E (el espacio
de L) completa 2²3²6² junto con los planos de fuera, y con n_w′ t conjugado a e(u0). Todo elemento de
W(R) de orden divisor de 6 es conjugado a un producto de **piezas** en subsistemas ortogonales:
Coxeter de A1, A2, A5, D4, la clase 3̄3̄ de D6, y las clases regulares E6(a2), E7(a4), E8(a8) (Carter
1972; Springer 1974). El levantamiento de cada pieza es conjugado a e(x) con x = ρ/h (Kostant), ρ/6
(regular) o las coordenadas de D6 de core-56. El marco existe si y solo si alguna inmersión R′ de las
piezas cumple x − P(u0) ∈ (L ∩ span R′)\*. La búsqueda coloca las raíces simples una a una, cada una
módulo las reflexiones que fijan u0 mod L y lo ya colocado (`Search.run`).

**Puntos exteriores.** Allí θ̂ está en otra componente, G·δ (δ = clase del automorfismo de
diagrama). Programamos dos pruebas **necesarias**:

* **Lineal exacta** (`outer_linear_test`): ¿hay w ∈ W(R) con ρ′w de la forma buscada? ρ′ permuta las
  componentes de R. Una órbita de ℓ componentes K, con ρ′^ℓ en la clase de diagrama τ, aporta las
  raíces ℓ-ésimas de los autovalores de un elemento de W(K)τ. Las tablas: W(A_n), W(D_n) (ciclos con
  signo), W(D_n)·flip (número impar de ciclos negativos), −W(A_n), −W(E6), W(D4)·trialidad (las 192
  matrices) y W(E6), W(E7), W(E8) (15, 26 y 39 clases de orden divisor de 6 con polinomio ciclotómico,
  calculadas con la misma búsqueda; la de E6 coincide con la lista de Carter).
* **Potencia** (`point_test`): ρ^k es interior para k = 2 (plano 3) o k = 3 (plano 2). Si θ̂ tiene un
  marco de forma S, θ̂^k tiene un marco de forma S^k, y eso ya es una búsqueda exacta interior.

Si las dos pasan, el punto queda **abierto**: falta la conjugación del levantamiento en la componente
torcida (coordenadas de Kac torcidas con el pegado de L). Si las dos exteriores están a la vez
(plano 2 con y0² = 4/3 y plano 3 exterior), solo hay la prueba lineal.

**Control.** En el punto genérico la búsqueda reproduce la conjugación exacta en G_A que core-66 dejó
sin programar (R1016): V\* y el testigo 12/12 tienen el marco D4 + 3A2; los testigos 6/12 y el casi
acierto, ninguno. Sin líneas de Wilson (`--nowl`), V\* tiene un marco en 6 de sus 8 configuraciones
etiquetadas, todas interiores, y las otras 5 clases de R960 en ninguna interior. Es lo mismo que
R1012 (allí todos los marcos son productos).

Confianza: **comprobado por código** para la búsqueda; la lista de piezas (que todo elemento de orden
divisor de 6 sea conjugado a un producto de ellas) es **literatura** (Carter 1972) con la tabla de E6
comprobada.

## 3. R1031–R1033: los 216 modelos (y los 80 de control)

Barrido completo: `python scripts/core68_scan.py local/core68 2` (2 procesos, unas 1,2 horas;
124 minutos de CPU). Para cada modelo se prueba el punto genérico y luego todos los puntos realzados,
salvo isometrías de Y: con raíces mixtas o solo con raíces puras del toro (estos son productos). Cada
punto se prueba con las dos formas posibles del plano 1 (genérico: giro de 60°; punto SU(3): forma
2). En total, 40 894 pruebas de punto en los 216 abiertos. Un primer barrido solo con puntos mixtos y
el plano 1 genérico dio exactamente los mismos veredictos, modelo a modelo.

| | modelos | veredicto |
|---|---|---|
| 12/12 | 80 | **6A**: marco D4 + 3A2 en el punto genérico (los 80; core-66 tenía 76) |
| abiertos, 4–10 giros 6A locales | 147 | **no 6A en ningún marco** |
| abiertos | 69 | **indecididos** (28 con 4/12, 41 con 8/12) |

Pruebas de punto en los 216 abiertos (plano 1 genérico / plano 1 en SU(3)):

| tipo de punto | resultado | genérico | SU(3) |
|---|---|---|---|
| interior, mixto | sin marco (exacto) | 1729 | 1729 |
| interior, producto | sin marco (exacto) | 2318 | 2318 |
| exterior | falla la prueba lineal (exacto: ningún ρ′w tiene la forma) | 12 066 | 14 329 |
| exterior, plano 3 | falla θ̂² | 3426 | 1671 |
| exterior, plano 2 | falla θ̂³ | 30 | 20 |
| exterior, plano 3 | **pasa θ̂²** (abierto; 298 de ellos productos) | 474 | 0 |
| exterior, plano 2 (y0² = 4/3) | **pasa θ̂³** (abierto) | 116 | 92 |
| los dos planos exteriores | pasa la lineal; no hay potencia interior (abierto) | 288 | 288 |

Los 69 indecididos según el tipo de punto abierto: 35 solo del plano 3; 8 del plano 2 y de los dos
planos exteriores; 6 del plano 3 y de los dos planos; 16 de los tres tipos; 4 solo con los dos planos
exteriores. Cuatro modelos abiertos no tienen ningún punto con raíces mixtas. La opción SU(3) del
plano 1 no abre ningún modelo nuevo.

Lo que significa: **en los 216, la mezcla gauge-toro no salva el 6A en ningún punto interior**. En
esos puntos el giro es un elemento de toro y la prueba es exacta. Solo quedan los marcos torcidos: θ̂
en la componente exterior G·δ del grupo realzado. Ahí las pruebas lineal y de potencias son
necesarias, pero no suficientes.

Confianza: **comprobado por código** (las tablas de puntos), con las hipótesis del método (§2): la
enumeración de puntos es un superconjunto y la lista de piezas es completa (Carter).

## 4. R1036: la cuenta honesta de familias (auditoría de core-64 y revisión de Astra)

Astra pidió separar tres cosas que se mezclaban al decir «como mucho 2 familias». Las separamos con
la misma maquinaria de core-61 (`family_audit`). Para cada SU(3) × SU(2) de nivel 1 regular dentro
del grupo gauge sin romper (color: cadena A2; débil: cadena A1, ortogonal):

1. **Multiplicidades antes de masas** (n₃₂ y n₃̄₂): cuántos multipletes (3, 2) y (3̄, 2) quirales a
   izquierdas hay, sumando todas las demás cargas.
2. **Índice neto** n₃₂ − n₃̄₂. Un término de masa invariante bajo SU(3) × SU(2), una mezcla o un
   cambio de módulos que conserve ese grupo solo puede emparejar un (3, 2) con un (3̄, 2): **el
   índice neto no cambia**. Es lo que mide «el número de familias» en el sentido experimental.
3. **Modos ligeros observables tras las masas**: como mínimo |neto| dobletes de quarks quirales; los
   pares vectoriales pueden ser pesados si hay singletes con vev que los acoplen (eso ya es dinámica:
   **argumento físico**).

Resultado (**comprobado por código**, los 296 modelos que pasan R960 y R960\*):

| | modelos | neto 0 | neto 1 | neto 2 | neto ≥ 3 |
|---|---|---|---|---|---|
| 12/12 (6A) | 80 | 12 | 30 | 38 | 0 |
| no 6A | 147 | 75 | 67 | 5 | 0 |
| indecididos | 69 | 0 | 32 | 37 | 0 |
| **total** | **296** | **87** | **129** | **80** | **0** |

Coincide modelo a modelo con `q_index_bound` de core-61 (87/129/80, igual que en core-66).

Multiplicidades brutas (n₃₂, n₃̄₂) de la inmersión con más copias: hay (6, 4) en 12 modelos 12/12;
(5, 5), (4, 2), (3, 3) y (3, 1) entre los abiertos. 40 modelos tienen ≥ 3 copias brutas de (3, 2) en
alguna inmersión. Las tres «familias» brutas vienen siempre con espejos (3̄, 2): por ejemplo
(3, 1) = 3 copias + 1 espejo = neto 2. En 40 de los 216 abiertos no cabe ningún SU(3) × SU(2) de
nivel 1 (neto 0 sin más). Los extras, clasificados:

* **por cargas**: pares (3, 2)_Y + (3̄, 2)_{−Y} (hipercargas opuestas) son **vectoriales**. Pares con
  hipercargas que no se cancelan son **quirales exóticos**, y el índice suma las dos clases;
* **por masas**: un par vectorial puede ganar masa con un singlete del SM que tenga vev (dinámica, no
  la calculamos); un exótico quiral solo con el Higgs, a la escala electrodébil;
* **por mezclas**: la mezcla de un doblete vectorial con los quirales no cambia el índice;
* **por observables**: un doblete de quarks vectorial ligero está excluido por debajo de ~1.5 TeV
  (core-52, core-64), pero puede ser pesado. Un exótico quiral no puede serlo.

**Qué fija el experimento y qué no.** Lo establecido sin duda es: tres dobletes de quarks quirales
(u, d), (c, s), (t, b), es decir **índice neto 3 en (3, 2)_{1/6}**, y ningún otro estado quiral
coloreado y con carga débil por debajo de la escala electrodébil. El índice que calculamos es la suma
sobre **todas** las hipercargas. Si |neto| ≤ 2 y el Modelo Estándar necesita 3 en Y = 1/6, el resto
del espectro tiene que aportar −1 o menos en otras hipercargas: un (3̄, 2)_{Y′} quiral con Y′ ≠ −1/6
(o varios). Ese estado solo podría ganar masa al romperse la simetría electrodébil, como una cuarta
familia quiral, y eso está excluido por los datos del Higgs y del LHC (Djouadi y Lenz, arXiv:1204.1252;
Kuflik, Nir y Volansky, arXiv:1204.1975). Conclusión: **un modelo con |neto| ≤ 2 está excluido por el
experimento, hagan lo que hagan los espejos**, con independencia de la hipercarga elegida.

Hipótesis de esta cuenta (y por tanto de la exclusión): SU(3) y SU(2) de nivel 1 y regulares (dentro
del grupo gauge del punto genérico); no cubre inmersiones diagonales o de nivel superior, ni un
SU(3) × SU(2) que use raíces mixtas de un punto realzado (allí el espectro sin masa cambia y no lo
hemos calculado).

Confianza: el índice, **comprobado por código**; la exclusión experimental, **argumento físico**
apoyado en **literatura**.

## 5. R1037: veredicto sobre V\* con líneas de Wilson discretas

**Lo que está cerrado** (comprobado por código, con las hipótesis de abajo):

* el punto genérico: 80 modelos 6A (12/12), exactos y con marco explícito;
* 147 de los 216 abiertos: no son 6A en ningún marco, mixtos incluidos;
* las tres familias: **ninguno de los 296 tiene índice neto 3**, así que V\* con líneas de Wilson
  discretas en SU(3)³ ≅ G2 × SU(3) × SO(4) no da el Modelo Estándar con tres familias, sea cual sea
  el veredicto 6A de los 69 indecididos. R966 sigue en pie y ahora sin la salvedad de los marcos
  mixtos.

**Lo que queda abierto, con sus hipótesis exactas:**

1. **Marcos torcidos en los 69 indecididos**: θ̂ en la componente exterior en 1258 pruebas de punto
   abiertas (878 con el plano 1 genérico y 380 en su punto SU(3)). Hace falta la conjugación de Kac
   torcida con el pegado de L. Es una pregunta sobre el marco, no sobre las familias.
2. **Líneas de Wilson continuas: no hay.** Con un encaje por desplazamiento, θ̂ actúa trivialmente
   sobre las direcciones de la red gauge. Un módulo que mezcle gauge y toro sería invariante solo si
   el giro del toro tuviera autovalor 1, y Z6-II en SU(3)³ (v = (1/6, 1/3, −1/2)) no tiene ninguno.
   Los módulos invariantes son T1, T2, T3 y U3, y sus puntos realzados son los de este informe.
   Habría líneas continuas si el giro actuara sobre la red gauge como una rotación (Ibáñez, Mas,
   Nilles y Quevedo 1988), pero eso es otra construcción y no la cubrimos (**argumento físico** y
   **literatura**).
3. **Otras construcciones con la misma huella** (las mismas trazas R960/R960\*): otras redes Z6-II
   (SU(6) × SU(2), SU(3) × SO(8)), E8 × E8 (core-63), orbifolds asimétricos. No dicen nada sobre ellas.
4. **Las hipótesis del método**: (a) la lista de piezas de Carter (comprobada para E6); (b) el valor x
   de cada pieza (Kostant / Springer / core-56); (c) los puntos se enumeran por etiquetas consistentes
   (un superconjunto, la dirección segura para un «no»); (d) la cuenta de familias con SU(3) × SU(2)
   regular de nivel 1 en el punto genérico. Un SU(3) que use raíces mixtas de un punto realzado tiene
   otro espectro, y no lo hemos calculado.

Confianza del veredicto: **argumento físico** sobre resultados **comprobados por código**.

## Lo que no hemos hecho

* **La tarea (3) opcional** (una versión θ̂³ de R960\* para las 4 clases sin líneas que pasan R960 y
  R960\* sin ser 6A): no la hemos programado. El barrido sin líneas de este informe (§2) cubre en
  cambio todos sus puntos interiores de forma exacta.
* **La conjugación torcida en puntos exteriores** (ver §5).

## Siguiente paso

* **Coordenadas de Kac torcidas con pegado** en los puntos exteriores abiertos. Lo natural es
  empezar por los del plano 2 (116 + 92): en los ejemplos que hemos mirado, ρ′ actúa como
  trialidad de D4 o como un 3-ciclo de A1, y la parte fija es de tipo G2. Con eso se decidirían los
  69.
* **Encajes con el giro gauge como rotación** (donde sí hay líneas de Wilson continuas): la misma
  cuenta neta y la misma búsqueda de marcos.
* Repetir la cuenta neta (R1036) para las clases E8 × E8 de core-63 y las otras redes Z6-II.

## Referencias

* R. W. Carter, «Conjugacy classes in the Weyl group», Compositio Math. 25 (1972) 1–59 (clases de
  W(E6), W(E7), W(E8) y diagramas admisibles).
* T. A. Springer, «Regular elements of finite reflection groups», Invent. Math. 25 (1974) 159–198.
* B. Kostant, «The principal three-dimensional subgroup...», Amer. J. Math. 81 (1959) 973–1032
  (ρ/h y el elemento de Coxeter).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (automorfismos de orden finito,
  también los exteriores).
* R. Steinberg, «Differential equations invariant under finite reflection groups», Trans. Amer.
  Math. Soc. 112 (1964) 392–400 (el estabilizador de un punto está generado por reflexiones).
* A. Djouadi y A. Lenz, arXiv:1204.1252; E. Kuflik, Y. Nir y T. Volansky, arXiv:1204.1975 (una cuarta
  familia quiral excluida por los datos del Higgs).
* K. S. Narain, M. H. Sarmadi y E. Witten, Nucl. Phys. B279 (1987) 369; L. E. Ibáñez, H. P. Nilles y
  F. Quevedo, Phys. Lett. B187 (1987) 25 (líneas de Wilson); L. E. Ibáñez, J. Mas, H. P. Nilles y
  F. Quevedo, Nucl. Phys. B301 (1988) 157 (líneas de Wilson continuas con giros gauge que rotan).

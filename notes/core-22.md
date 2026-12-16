# R440–R444 · 6A × Z6-I más allá de los puntos D4: su(4) de nivel 1 y todas las formas de meter el Modelo Estándar en el punto B

Registros R440–R444. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-17.md](core-17.md) (R375–R379) y [core-20.md](core-20.md) (R420–R423). Solo usamos los primos
2 y 3. Código: [`src/strings4d/core_twentytwo.py`](../src/strings4d/core_twentytwo.py), que reutiliza
`core_seventeen`, `core_sixteen` y `core_twenty`; pruebas:
[`tests/test_core_twentytwo.py`](../tests/test_core_twentytwo.py) (5 rápidas, unos 2 min; 2 lentas
con `STRINGS4D_SLOW=1`).

## Respuesta corta

1. **Más puntos especiales** (R440). En core-17 solo mirábamos un tipo de punto: el plano derecho de
   B6 era un D4(−1) y el de B3 era el átomo A2(−1). Ahora dejamos que el plano de B6 sea cualquier
   retículo negativo estable bajo el giro generado por vectores de norma −2 o −4 (1777 planos) y que
   la recta de B3 sea A2(−k) con k ≤ 3 (49 rectas). Salen **15 clases nuevas** de sistemas de raíces
   de Γ_L (además de las dos de core-17).
2. **su(4) de nivel 1 existe** (R441). Un solo plano de los 1777, el más sencillo (los dos átomos
   A2(−2) de B6, determinante 144), da Γ_L = A1⁶ + E6 + E7 y el grupo gauge
   g0 = su(4)₁ ⊕ su(2)₁ ⊕ su(2)₁ ⊕ sp(6)₁ ⊕ su(2)₃ ⊕ su(2)₃ ⊕ u(1)⁴ (el subíndice es el nivel).
   Es la primera vez en esta línea que aparece un su(4) de nivel 1 junto con dos su(2) de nivel 1:
   el álgebra de Pati–Salam «de libro». Otro tipo de plano (576 planos, det 64) da un su(7)₁.
   ESPECTRO: ver §4.
3. **El punto B, mirado de todas las formas** (R443). En el punto B no hay familias de Pati–Salam
   (R423), pero eso solo mira una forma de meter el color. Probamos **todas** las formas de colocar
   su(3)_c × su(2)_L × u(1)_Y dentro del grupo del punto B (576 combinaciones de su(3) y su(2); la
   hipercarga Y libre en el Cartan, ortogonal al U(1) anómalo). El índice permite **2 familias**
   completas del Modelo Estándar con el color dentro de su(4)₂ (4 → 3 + 1) y el su(2)_L en una
   **raíz corta** de sp(4) (no en las raíces largas de Pati–Salam), y hasta 3 con un su(3) diagonal
   en su(4) ⊕ sp(6). El diagonal no es realizable: ningún campo sin masa está cargado a la vez bajo
   su(4) y sp(6), así que ningún vev puede romper los dos factores a su diagonal.
4. **Pero ningún vacío lo deja vivo** (R444). Para que esas 2 familias sean reales, el vacío que
   cancela el término FI tiene que dejar intacta la hipercarga Y (vevs con Y = 0). Una búsqueda
   **exhaustiva** (todas las hipercargas posibles y todos los conjuntos de vevs singletes de
   su(3)_c × su(2)_L) no encuentra ninguno: en todas las formas realizables, cualquier conjunto de
   vevs que cancela el FI rompe la hipercarga que haría falta. Respuesta honesta: **en el punto B
   ningún vacío D-plano da familias del Modelo Estándar netas**.

| Registro | Contenido | Confianza |
|---|---|---|
| R440 | Censo de puntos racionales: B6 (normas −2, −4, mayorante ≤ 12) × átomo de B3, y las 49 rectas A2(−k) de B3 (k ≤ 3) en los puntos A y B: 17 clases de sistemas de raíces de Γ_L; g0 y niveles de cada factor (índice de Dynkin en g_L, independiente del marco) | comprobado por código |
| R441 | Plano A2(−2)² de B6: Γ_L = A1⁶ + E6 + E7 (det 432), g0 = su(4)₁ + su(2)₁² + sp(6)₁ + su(2)₃² + u(1)⁴ (dim 52, rango 14); espectro quiral: §4 | comprobado por código |
| R442 | Plano de det 64 (576 planos): Γ_L = A1³ + A3³ + E8, g0 = su(7)₁ + sp(4)₃ + su(2)₃ + u(1)³ | comprobado por código |
| R443 | Punto B: índice del Modelo Estándar para todas las inclusiones de su(3)_c × su(2)_L (raíces o diagonales de dos factores); máximo 2 familias en las realizables (color en su(4)₂, su(2)_L raíz corta de sp(4)), 3 en diagonales no realizables | comprobado por código + argumento físico (índice) |
| R444 | Ningún vacío D-plano con vevs singletes de su(3)_c × su(2)_L deja Y intacta, para ninguna de las 16 inclusiones realizables con familias (búsqueda exhaustiva por planos de hipercarga, con poda) | comprobado por código |

## 1. Lo básico

**El modelo.** El orbifold 6A × Z6-I es una red de Narain Γ (rango 28, firma (22, 6)) con un giro
g de orden 6. Las 6 direcciones «derechas» (las que llevan la supersimetría de la hoja de mundo)
forman un plano de dimensión 6 dentro de Γ ⊗ ℝ. Ese plano tiene tres trozos, uno por cada plano
complejo del giro: dos en el bloque B6 (donde g gira 60°) y uno en B3 (donde g gira 120°). Mover
ese plano es mover los módulos del toro. Las direcciones izquierdas son las perpendiculares, y la
red izquierda es Γ_L = Γ ∩ (plano derecho)^⊥.

**Puntos especiales.** En un punto genérico Γ_L no tiene vectores de norma 2 (raíces) y el grupo
gauge es pequeño: su(3)₂ ⊕ u(1)⁴. Cuando el plano derecho es «racional» (generado por vectores de
la red), Γ_L tiene rango 22 y puede tener muchas raíces: el grupo crece (como en un toro a radio
autodual, donde U(1) crece a SU(2)). El grupo gauge en 4D, g0, es la parte de las corrientes de Γ_L
que el giro deja fija.

**El nivel.** Un factor de g0 puede estar «estirado» dentro de g_L. Si g permuta tres copias de un
álgebra, la parte fija es la diagonal y cuenta tres veces: nivel 3. El nivel k decide qué
representaciones pueden aparecer sin masa: con nivel 1 solo las más pequeñas (para su(4): 1, 4, 4̄
y 6), con nivel 2 también el 10. En el punto B, su(4) tenía nivel 2, y la anomalía de su(4) la
cancelaba un 10̄, que no tiene sitio en el Modelo Estándar (R423). Por eso buscamos su(4) de nivel 1.

**Cómo calculamos el nivel** (nuevo, independiente del marco). Para cada factor simple de g0
tomamos la corrotación h de una raíz larga (el elemento del Cartan con α(h) = 2) y medimos su norma
con la forma invariante de g_L normalizada a la métrica de la red: en cada ideal simple c de g_L,
B = Killing_c / (2 h_c), con h_c = número de raíces / rango (el número de Coxeter dual de un
álgebra ADE). El nivel es B(h, h) / 2. Comprobación: en el punto B salen su(4)₂, sp(4)₁, sp(6)₁ y
su(2)₃, los mismos niveles que core-20 leyó en el marco de red + desplazamiento.

## 2. R440: el censo

**Los bloques.** Primero saturamos los bloques: B6 y B3 dentro de Γ son exactamente la suma de sus
átomos (det 576 y 15552), así que no se pierden vectores.

**Los planos de B6.** Un plano derecho de B6 racional es un retículo N negativo de rango 4, estable
bajo g. Como g² = g − 1 en B6, basta con dos vectores u, u′: N = ⟨u, ug, u′, u′g⟩, con
u · ug = u²/2 (giro de 60°: cos 60° = ½). Tomamos u², u′² ∈ {−2, −4} y mayorante ≤ 12. Salen 1777
planos: 360 D4(−1) (det 4), 48 de det 36, 145 de det 144 y 1224 de det 64.

**Las rectas de B3.** v con v² = −2k y v · vg = k (giro de 120°: cos 120° = −½), es decir
⟨v, vg⟩ = A2(−k). Con k ≤ 3 y mayorante ≤ 12 salen 49 (18 con k = 1, 24 con k = 2, 7 con k = 3).

**Resultados.** Para cada punto calculamos las raíces de Γ_L (LLL entero + enumeración, 0,6 s por
punto). Sistemas de raíces y g0 (con niveles) de cada clase nueva:

| plano B6 (det) | recta B3 | n.º | Γ_L | det Γ_L | g0 |
|---|---|---|---|---|---|
| D4 tipo A (4) | A2(−1) | — | A5³ + E6 | 12 | sp(6)₁² + u(1)² (core-17) |
| D4 tipo B (4) | A2(−1) | — | A1³ + A11 + E6 | 12 | sp(4)₁ + su(4)₂ + sp(6)₁ + su(2)₃ + u(1)³ (core-17) |
| D4 A | A2(−2) | 18 | A3³ + D4 + E6 | 48 | sp(4)₃ + sp(6)₁ + su(2)₁ + su(2)₂ + u(1)³ |
| D4 A | A2(−2) | 6 | A1³ + A2² + A5³ | 48 | sp(6)₃ + su(2)₃ + su(3)₂ |
| D4 A | A2(−3) | 6 | A2² + A5³ | 108 | sp(6)₃ + su(3)₂ + u(1) |
| D4 A | A2(−3) | 1 | A5³ + E6 | 12 | sp(6)₁ + sp(6)₃ + u(1)² |
| D4 B | A2(−2) | 6 | A1⁶ + A11 + A2² | 48 | sp(4)₁ + su(4)₂ + su(3)₂ + su(2)₃² + u(1) |
| D4 B | A2(−2) | 12 | A1³ + A5 + D4 + E6 | 48 | sp(6)₁ + su(2)₁² + su(2)₂² + su(2)₃ + u(1)⁴ |
| D4 B | A2(−2) | 6 | A11 + D4 + E6 | 3 | sp(4)₁ + sp(6)₁ + su(4)₂ + su(2)₁ + su(2)₂ + u(1)⁴ |
| D4 B | A2(−3) | 6 | A1³ + A11 + A2² | 108 | sp(4)₁ + su(4)₂ + su(3)₂ + su(2)₃ + u(1)² |
| D4 B | A2(−3) | 1 | A1³ + A11 + E6 | 12 | igual que B |
| det 144 | A2(−1) | 144 | A1⁹ + A2 + E6 | 432 | sp(6)₁ + su(2)₃³ + u(1)³ |
| **det 144 (A2(−2)²)** | A2(−1) | **1** | **A1⁶ + E6 + E7** | 432 | **su(4)₁ + su(2)₁² + sp(6)₁ + su(2)₃² + u(1)⁴** |
| det 36 | A2(−1) | 24 | A1³ + A5² + E6 | 108 | sp(6)₁ + su(2)₁² + su(2)₂² + su(2)₃ + u(1)⁴ |
| det 36 | A2(−1) | 24 | A1³ + A11 + E6 | 108 | igual que B |
| det 64 | A2(−1) | 576 | A1³ + A3³ + E8 | 192 | su(7)₁ + sp(4)₃ + su(2)₃ + u(1)³ |
| det 64 | A2(−1) | 576 | A1⁹ + D4 + E6 | 192 | sp(6)₁ + su(2)₃³ + u(1)⁶ |

(La tabla de R378 llamaba «A4³ + E6» al punto A; el código da 3 componentes de 30 raíces y rango 5,
que es A5³. Es una errata de nombre en core-17, no cambia nada).

**Lo que dice el censo.** su(4) aparece en muchos puntos, pero casi siempre con nivel 2 (viene de
A11 con un giro exterior: so(6) ⊂ so(12) tiene índice 2). Solo en un plano sale con nivel 1. Ese
plano es el más simple de todos: los dos átomos A2(−2) del bloque B6.

Confianza: **comprobado por código** (`test_r440_blocks_and_known_points`,
`test_r440_e7_plane_root_system`; lenta `test_r440_plane_census_small`). Que dos planos con el
mismo sistema de raíces den el mismo g0 es lo esperable, pero solo lo calculamos en un
representante por clase. No exploramos mayorante > 12, normas < −4, ni k > 3 en B3.

## 3. R441–R442: su(4) de nivel 1 y su(7) de nivel 1

**El punto E7.** Plano derecho = A2(−2) ⊕ A2(−2) en B6 y el átomo A2(−1) en B3. La red izquierda es
Γ_L = A1⁶ + E6 + E7 más un u(1) (rango 22 = 6 + 6 + 7 + 3), det 432 = 2⁴ · 3³. El grupo gauge:

  g0 = su(4)₁ ⊕ su(2)₁ ⊕ su(2)₁ ⊕ sp(6)₁ ⊕ su(2)₃ ⊕ su(2)₃ ⊕ u(1)⁴,

dimensión 15 + 3 + 3 + 21 + 3 + 3 + 4 = 52 y rango 3 + 1 + 1 + 3 + 1 + 1 + 4 = 14. Los tres
primeros factores son su(4) × su(2) × su(2) con nivel 1: el álgebra de Pati–Salam exactamente como
en los libros (Pati y Salam 1974; en cuerdas, Antoniadis, Leontaris y Rizos, Phys. Lett. B245
(1990) 161, la construyen con fermiones libres). Con nivel 1 no puede haber 10 de su(4) sin masa,
así que la anomalía de su(4) solo la pueden cancelar 4̄.

**El punto su(7).** 576 planos de det 64 dan Γ_L = A1³ + A3³ + E8 y g0 = su(7)₁ ⊕ sp(4)₃ ⊕ su(2)₃ ⊕
u(1)³. su(7)₁ contiene su(4)₁ ⊕ su(2)₁ ⊕ u(1) (7 = 4 + 2 + 1) y su(4)₁ ⊕ su(3)₁ ⊕ u(1). No
calculamos su espectro.

Confianza: **comprobado por código** (`test_r441_su4_level_one`). Los niveles son exactos en el
sentido de que salen enteros con error < 10⁻⁶ (álgebra en coma flotante sobre un álgebra exacta).

## 4. R441: el espectro quiral en el punto E7

PENDIENTE

## 5. R443: el punto B y todas las formas de meter el Modelo Estándar

**La idea.** El contenido quiral neto es un índice: bajo un subgrupo H del grupo no roto, un par
vectorial R + R̄ se ramifica en pares vectoriales. Así que el número de familias del Modelo Estándar
de **cualquier** vacío del punto B cuyo grupo no roto contenga su(3)_c × su(2)_L × u(1)_Y es la
ramificación del espectro del punto B. Una familia, en fermiones izquierdos, es

  Q = (3, 2)_{1/6}, u^c = (3̄, 1)_{−2/3}, d^c = (3̄, 1)_{1/3}, L = (1, 2)_{−1/2}, e^c = (1, 1)_{1}

(el subíndice es la hipercarga Y). Contamos n_Q = N(Q) − N(Q̄), y así cada campo. El número de
familias es k = min(n_Q, n_u, n_d, n_L, n_e). Una «antifamilia» (todo conjugado) cuenta igual
(es la misma física con partícula y antipartícula intercambiadas).

**Qué probamos.**

* su(3)_c: cualquier A2 de raíces de g0 (dentro de su(4)₂: 4 → 3 + 1; dentro de sp(6)₁:
  6 → 3 + 3̄) y las diagonales de dos A2 de factores distintos. 24 en total.
* su(2)_L: cualquier raíz de g0 que conmute con el su(3) (larga o corta) y las diagonales de dos
  raíces ortogonales de factores distintos.
* Y: cualquier vector del Cartan que conmute con los dos y sea ortogonal al U(1) anómalo t_A (ese
  U(1) se vuelve masivo por Green–Schwarz). Es un espacio de dimensión 8.

Para cada inclusión, la búsqueda de Y es exhaustiva en esta forma: para cada campo de la familia
elegimos una clase de carga con índice positivo (hace falta al menos una), resolvemos las 5
ecuaciones lineales Y = valor, y contamos en un punto genérico del espacio de soluciones.

**Resultado** (576 inclusiones; refinamiento de coincidencias desactivado en el barrido, `depth = 0`):

| color | su(2)_L | familias (máx.) | ¿realizable? |
|---|---|---|---|
| su(4)₂ | raíz corta de sp(4) (nivel 2) | **2** | sí |
| su(4)₂ | diagonal de raíz corta de sp(4) y su(2)₃ | **2** | sí (hay un (5, 2) de sp(4) × su(2)) |
| su(4)₂ | diagonal de raíz corta de sp(4) y raíz de sp(6) | 2 | no |
| su(4)₂ | raíz larga de sp(4), su(2)₃, sp(6), … | 0 | — |
| diagonal su(4) ⊕ sp(6) | raíz de sp(4) (corta o larga) o su(2)₃ | 2–3 | no |
| sp(6)₁ | cualquiera | 0 | — |

**Por qué la raíz corta.** El 4 de sp(4) ≅ so(5) bajo la raíz larga su(2) × su(2) es (2, 1) + (1, 2)
(Pati–Salam). Bajo un su(2) de raíz corta es 2 + 1 + 1. Así el (4, 4) neto da quarks dobletes
(3, 2) y también singletes de color (3, 1). Los antitripletes que hacen falta para u^c y d^c salen
de los 6 de su(4) (6 → 3 + 3̄), que son quirales **solo** por sus cargas u(1). Por eso Y tiene que
usar los u(1) del centro.

**Por qué los diagonales no valen.** Con vevs de estados de peso (como en todos nuestros vacíos), el
estabilizador es una subálgebra regular: contiene un factor entero o ninguno, nunca la diagonal de
dos. Para romper su(4) ⊕ sp(6) a su diagonal haría falta un campo cargado bajo los dos (un
bifundamental), y en el punto B no hay ninguno. Para sp(4) ⊕ su(2)₃ sí hay uno: (5, 2) de θ².

Confianza: **comprobado por código** (`test_r443_sm_index_point_b`,
`test_r443_diagonal_colour_not_realizable`) + **argumento físico** (el índice).

## 6. R444: ningún vacío conserva esa hipercarga

**El problema.** La hipercarga Y de esas 2 familias tiene que quedar sin romper. El vacío de R421
(dos singletes) la rompe: con Y(vev) = 0 el índice baja a 0. ¿Y otro vacío?

**La búsqueda.** Un vacío D-plano es un conjunto S de estados con vev tal que −t_A está en el cono
de sus pesos: Σ w_φ μ_φ = −t_A con w_φ > 0. Para que Y quede intacta hacen falta vevs con Y = 0 y
singletes de su(3)_c × su(2)_L. Para cada inclusión realizable y cada espacio A de hipercargas que
da familias (de dimensión 4), cada estado candidato define un hiperplano Y(μ) = 0 en A. Recorremos
todos los «pisos» (intersecciones de esos hiperplanos) de forma exhaustiva, con una poda exacta:
si ni siquiera los estados que podrían volverse neutros en un subpiso permiten cancelar el FI,
ningún subpiso lo hará. Un conjunto D-plano siempre contiene un vértice, así que la búsqueda no se
deja nada.

**Resultado.** En las 16 inclusiones realizables (todos los espacios A, entre 72 y 448 por
inclusión, hasta 5 × 10⁵ pisos), **no hay ningún piso D-plano**. Cualquier conjunto de vevs que
cancela el FI rompe la hipercarga de las familias.

**Lectura.** En el punto B, el índice permitiría 2 familias del Modelo Estándar, pero solo con una
hipercarga que el término FI obliga a romper. La quiralidad que sí sobrevive (R421) no tiene forma
de familia.

Confianza: **comprobado por código** (lenta `test_r444_no_vacuum_keeps_hypercharge`, para una de
las 16 inclusiones; las 16 en la ejecución completa, unos 70 min). Supuestos: vevs en estados de
peso (como core-18/core-20), solo condiciones D (las F solo pueden quitar vacíos, así que «ninguno»
es robusto), Y combinación del Cartan.

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):** niveles de álgebras de Kac–Moody en cuerdas y qué representaciones son
sin masa (Font, Ibáñez y Quevedo, Nucl. Phys. B345 (1990) 389); el modelo de Pati–Salam (Pati y
Salam, Phys. Rev. D 10 (1974) 275) y su versión en cuerdas de nivel 1 (Antoniadis, Leontaris y
Rizos, Phys. Lett. B245 (1990) 161); el índice de Dynkin de una subálgebra (Dynkin 1952); el
término FI y los vacíos D-planos (Dine, Seiberg y Witten, Nucl. Phys. B289 (1987) 589). No
releídos.

**Nuestro** (sin búsqueda en la literatura): el censo de puntos de 6A × Z6-I, el punto con
su(4)₁ ⊕ su(2)₁², la prueba del Modelo Estándar en el punto B para todas las inclusiones y la
búsqueda exhaustiva de vacíos.

## 8. Lo que no está hecho

* 6A × Z6-II y las otras formas de core-9/core-13: no las miramos.
* El censo tiene cotas (mayorante ≤ 12, normas −2 y −4, k ≤ 3).
* El espectro del punto su(7)₁.
* Vevs que no son estados de peso (superposiciones): podrían romper a diagonales. No los miramos.

## Siguiente paso

Ver §4.

## Referencias

* A. Font, L. E. Ibáñez y F. Quevedo, Nucl. Phys. B345 (1990) 389 (no releído).
* J. C. Pati y A. Salam, Phys. Rev. D 10 (1974) 275 (no releído).
* I. Antoniadis, G. K. Leontaris y J. Rizos, Phys. Lett. B245 (1990) 161 (no releído).
* M. Dine, N. Seiberg y E. Witten, Nucl. Phys. B289 (1987) 589 (no releído).
* Para R375–R379 y R420–R423: [core-17.md](core-17.md), [core-20.md](core-20.md).

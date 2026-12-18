# R1140–R1147 · Frente A-5: el Modelo Estándar dentro de un solo SU(6)

Registros R1140–R1147 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_a5.py`](../src/strings4d/front_a5.py), que usa el motor exacto de
[`front_a3.py`](../src/strings4d/front_a3.py). Pruebas: [`tests/test_front_a5.py`](../tests/test_front_a5.py).
Las rápidas tardan unos 7 s; los espectros completos (unos 45 s cada uno) y las búsquedas de
hipercarga necesitan `STRINGS4D_SLOW=1`. Lean: [`lean/FourDStrings/FrontA5.lean`](../lean/FourDStrings/FrontA5.lean),
sin `sorry`. Continúa [front-a-4.md](front-a-4.md) y responde a su §9.

## La idea en un párrafo

En front-a-4 el color salía de un bloque A₅ y el isospín del trozo A₂ de D₄. Son trozos
ortogonales de la red, así que ningún estado llevaba las dos cargas a la vez: no había quarks (3, 2).
La solución natural es meter color e isospín **en el mismo SU(6)**, repartiendo el 6 como 3 + 2 + 1.
Empezamos por una pregunta de matemáticas pura: ¿qué elementos de orden 6 de SU(6) tienen
autovalores repetidos 3, 2 y 1 veces? La respuesta es muy rígida. Salvo el centro de SU(6) y la
conjugación compleja, **hay exactamente uno**, y es exp(2πiY), con Y la hipercarga de SU(5). Es
justo el generador del ℤ₆ del Modelo Estándar que ninguna partícula conocida detecta (Tong).
Además, sus tres fases están separadas en el círculo por **½, ⅓ y ⅙**, y las raíces (3, 2), (3, 1)
y (1, 2) llevan exactamente las fases ⅙, ⅓ y ½ del giro Z6-II. Con ese único elemento como
principio, el problema queda en una lista finita: **57 modelos**, todos calculados enteros con el
motor exacto. Los 57 son consistentes (invariancia modular, N = 1, sin taquiones). Con el plano de
front-a-4 (dentro de D₄) el número neto de dobletes de quarks es siempre 0 o 2, **nunca 3**. Con el
otro plano del repositorio (el diagonal, que deja libre todo el D₄) aparecen **modelos con
exactamente 3 dobletes de quarks netos**. Uno de ellos, el **modelo B**, admite una hipercarga con la
que el espectro quiral es **exactamente tres familias del Modelo Estándar, sin exóticos quirales**.
Los tres dobletes de quarks salen del sector ⅓ como un **triplete de un SU(3) gauge de familia**. El
precio es k_Y = 25/3, muy lejos del 5/3 de la unificación estándar. Por último, la ruta «levantar un
elemento de Weyl con forma 6A» queda cerrada por un motivo aritmético limpio: V² ≡ ⅙ (mód ⅓).

| Registro | Contenido | Confianza |
|---|---|---|
| R1140 | Los elementos de orden 6 de SU(6) con multiplicidades (3, 2, 1) son 12; salvo centro y conjugación, uno solo: exp(2πiY). Huecos ½, ⅓, ⅙; fases de raíz ⅙ en (3, 2), ⅓ en (3, 1), ½ en (1, 2) | comprobado en Lean y con código |
| R1141 | Familia S, V = (elemento MS, 0, 0, 0; d): 18 vectores con el plano en D₄ y 39 con el plano diagonal. Los 57 cierran modularmente (defecto ≤ 5·10⁻¹⁵), N = 1, sin taquiones | comprobado con código |
| R1142 | Plano en D₄: el número neto de dobletes de quarks es 0 o ±2 en los 18; nunca 3 | comprobado con código |
| R1143 | Plano diagonal: Q neto ∈ {0, ±1, ±2, ±3, ±4}; exactamente ±3 en 5 clases (A–E); el sector sin torcer da siempre un (3, 2), un (3̄, 1) y un par de dobletes | comprobado con código |
| R1144 | Test de color de la hipercarga (exhaustivo): A, C y E fallan; B y D pasan | comprobado con código |
| R1145 | Modelo B: con Y fija, 3 familias del Modelo Estándar exactas y ningún exótico quiral; k_Y = 25/3; los 3 Q son un triplete de SU(3)_F en el sector ⅓ | comprobado con código; «ninguna lectura con k_Y menor» es idea por comprobar |
| R1146 | Familia W (levantamientos de elementos de Weyl con forma 6A, plano en D₄) vacía: V² ≡ ⅙ (mód ⅓) siempre que un bloque es (3, 2, 1) | comprobado con código y en Lean (aritmética) |
| R1147 | Veredicto y siguiente paso | argumento físico |

## 1. R1140: el «elemento del Modelo Estándar» de SU(6)

**Lo básico.** SU(6) son las matrices complejas 6 × 6 unitarias de determinante 1. Un elemento
diagonal de orden 6 tiene en la diagonal potencias de ζ = e^{2πi/6}, la raíz sexta de la unidad:

  g = diag(ζᵃ, ζᵃ, ζᵃ, ζᵇ, ζᵇ, ζᶜ),  con a, b, c ∈ {0, 1, …, 5}.

* «Multiplicidades (3, 2, 1)» quiere decir que a, b y c son distintos: el autovalor ζᵃ sale tres
  veces (el color), ζᵇ dos (el isospín) y ζᶜ una (un singlete).
* Determinante 1 quiere decir ζ^{3a + 2b + c} = 1, es decir, 3a + 2b + c ≡ 0 (mód 6).
* Las matrices de SU(6) que conmutan con g son las que no mezclan autovalores distintos: bloques
  3 × 3, 2 × 2 y 1 × 1. Forman SU(3) × SU(2) × U(1) × U(1). Hay **dos** U(1), no uno: SU(6) tiene
  rango 5, y SU(3) × SU(2) solo usa 3.

**Cuántos hay.** Basta probar los 6³ = 216 trios (a, b, c). Salen **12**. Si se suma la misma k a
las tres fases (multiplicar por el centro de SU(6), ζᵏ veces la identidad), la condición sigue
valiendo, porque 3k + 2k + k = 6k ≡ 0. Si se cambia el signo de todo (conjugación compleja),
también. Salvo esas dos operaciones, **los 12 son el mismo elemento**: (a, b, c) = (4, 3, 0), o sea

  Y = diag(−⅓, −⅓, −⅓, ½, ½, 0),  g = exp(2πiY) = diag(ω̄, ω̄, ω̄, −1, −1, 1),  ω = e^{2πi/3}.

Ejemplo: e^{2πi·(−1/3)} = ω̄ y e^{2πi·(1/2)} = −1. Y es la hipercarga de SU(5) (traza nula:
3·(−⅓) + 2·½ + 0 = 0; norma 2Y² = 2(3·⅑ + 2·¼) = 5/3, el famoso k_Y = 5/3). Y exp(2πiY) es el
generador del ℤ₆ del Modelo Estándar: el grupo gauge del Modelo Estándar puede ser
(SU(3) × SU(2) × U(1))/Γ con Γ ⊂ ℤ₆, y ninguna partícula conocida detecta ese ℤ₆
(Tong, arXiv:1705.01853). *(Lean: `sm_count`, `sm_unique`; código: `sm_block_elements`.)*

**El ½ + ⅓ + ⅙ = 1.** Las tres fases de g, en vueltas, son 0, ½ y ⅔ (porque −⅓ ≡ ⅔). Recorriendo el
círculo: de 0 a ½ hay ½, de ½ a ⅔ hay ⅙ y de ⅔ a 1 hay ⅓. **Los tres huecos son ½, ⅓ y ⅙, y suman
1.** Lo mismo pasa en los 12 elementos, y eso no lo hemos impuesto: sale de la condición de
determinante. *(Lean: `sm_root_phases`.)*

**Lo que eso significa para las partículas.** Las raíces de SU(6) que se rompen son los bosones
gauge que conectan bloques distintos. Su fase bajo g es la diferencia de dos fases:

| raíces | representación | fase | ángulo del giro Z6-II |
|---|---|---|---|
| color – isospín | (3, 2) | ±⅙ | ⅙ |
| color – singlete | (3, 1) | ±⅓ | ⅓ |
| isospín – singlete | (1, 2) | ½ | ½ |

El giro derecho Z6-II tiene ángulos (⅙, ⅓, ½) (front-a-2). En el sector sin torcer, un estado de
momento α es materia sin masa si su fase V·α coincide con uno de esos ángulos. Así que **el sector
sin torcer da siempre un doblete de quarks (3, 2) por el plano ⅙, un triplete (3, 1) por el plano ⅓
y un par de dobletes (1, 2) por el plano ½** (± ½ es la misma fase, así que salen los dos signos:
un par vectorial, como H_u y H_d). Lo comprobamos en los 57 modelos: el sector sin torcer tiene
siempre un (3, 2) + un (3̄, 1) + 2 dobletes, o su conjugado. *(Comprobado con código.)*
Es la regla «⅓ ↔ color, ½ ↔ isospín», con el ⅙ para los quarks que llevan las dos cargas.

## 2. R1141: los 57 modelos, todos consistentes

**El modelo.** Igual que en front-a-4: la cuerda heterótica con 22 bosones izquierdos en la red de
Niemeier N(A₅⁴D₄) cortada perpendicularmente al plano del espacio-tiempo F, y 6 derechos en
A₂ ⊕ D₄ girados por Z6-II. El elemento de orden 6 es un desplazamiento puro exp(2πiV·p). Todo
levantamiento de un elemento de Weyl es de esta forma, así que no perdemos generalidad.

**Principio: el desplazamiento vive en un solo bloque más D₄.** Tomamos V = (V₁, 0, 0, 0; d): V₁ es
un elemento MS en el primer A₅, los otros tres A₅ quedan intactos, y d está en la parte de D₄
perpendicular a F. Dos razones:

1. es lo mínimo: un bloque para el Modelo Estándar y el resto sin tocar;
2. hace el problema finito. Ninguna palabra del pegado de N(A₅⁴D₄) vive solo en un bloque A₅ más D₄:
   su norma sería como mucho 9/6 + 1 < 4. Así que 6V₁ debe estar en la red de raíces de A₅, con las
   fases en sextos, y la lista de §1 es completa.

Las condiciones son orden 6 (6V en la red L = N ∩ F⊥) y niveles ajustados (V² ∈ ℤ/3, como en
front-a-4 R1131). Recorremos los 6 elementos MS salvo V → −V (el centro sí cambia el modelo, porque
los bloques están pegados) y todos los d del alcobo de Weyl con 6d en la red de raíces:

* **plano en D₄** (el de front-a-4, F dentro de D₄; d vive en el A₂ ⊥ F): **18 vectores**;
* **plano diagonal** ([niemeier-a5d4-z6ii.md](niemeier-a5d4-z6ii.md): F es el A₂ diagonal sobre tres
  coordenadas de los bloques 3 y 4; D₄ entero queda libre, SO(8)): **39 vectores**.

Los 57 cierran bajo τ → τ + 1 y τ → −1/τ (las 36 funciones Z(gᵃ, gᵇ), defecto máximo
4,5·10⁻¹⁵). Los 57 tienen **N = 1** y **ningún taquión**. *(Comprobado con código; tabla completa en
`front_a5.family_s` y el test `test_r1141_*`.)*

## 3. R1142: con el plano de front-a-4 nunca salen 3

Llamamos Q al número neto de dobletes de quarks: número de (3, 2) menos número de (3̄, 2) entre
todos los fermiones de helicidad +½. Con el plano en D₄, Q depende solo de la clase central del
elemento MS (no de d):

| clase (a, b, c) | Q neto | contenido coloreado neto |
|---|---|---|
| (0, 1, 4) | 0 | 2 (3, 2) + 2 (3̄, 2) + 6 (3, 1) + 6 (3̄, 1) |
| (1, 0, 3) | 0 | 2 (3, 2) + 2 (3̄, 2) + (3, 1) + (3̄, 1) |
| (1, 2, 5) | −2 | 4 (3, 2) + 6 (3̄, 2) + … |
| (2, 1, 4) | −2 | 4 (3, 2) + 6 (3̄, 2) + … |
| (2, 3, 0) | 0 | (3, 2) + (3̄, 2) + … |
| (3, 2, 5) | +2 | 6 (3, 2) + 4 (3̄, 2) + … |

**Con el plano de front-a-4 la respuesta es cerrada: nunca hay 3 dobletes de quarks netos.**
*(Comprobado con código.)*

## 4. R1143: con el plano diagonal salen exactamente 3

Con el plano diagonal, Q neto recorre {0, ±1, ±2, ±3, ±4}. En los 39 vectores: 11 con Q = 0, 2 con
|Q| = 1, 10 con |Q| = 2, **10 con |Q| = 3** y 6 con |Q| = 4. Los 10 de |Q| = 3 son 5 clases (cambiar
el signo de la última coordenada de d es una simetría de D₄ y da el mismo espectro). Fases en
doceavos; en vueltas, d = (½, ⅓, ⅓, −⅙) para A, por ejemplo.

| modelo | clase (a, b, c) | d (doceavos) | (3, 2) netos | contenido coloreado neto | grupo gauge (dim.) |
|---|---|---|---|---|---|
| A | (0, 1, 4) | (6, 4, 4, −2) | 3 (3, 2) | 10 (3̄, 1) + 4 (3, 1) | SU(3)·SU(2)·SU(6)·SU(3)²·SU(2)′·U(1)⁹ (74) |
| B | (1, 2, 5) | (6, 2, 2, −2) | 4 (3̄, 2) − 1 (3, 2) | 12 (3, 1) + 6 (3̄, 1) | SU(3)·SU(2)·SU(6)·SU(3)³·U(1)⁸ (78) |
| C | (1, 2, 5) | (6, 6, 6, −6) | 3 (3, 2) | 30 (3̄, 1) + 24 (3, 1) | 96 |
| D | (2, 1, 4) | (6, 4, 4, −2) | 4 (3̄, 2) − 1 (3, 2) | 11 (3, 1) + 5 (3̄, 1) | 74 |
| E | (3, 2, 5) | (6, 6, 6, −6) | 3 (3̄, 2) | 30 (3, 1) + 24 (3̄, 1) | 96 |

En todos, (3̄, 1) − (3, 1) = 2·Q (o al revés, en la orientación conjugada): las trazas de color
cuadran como en 3 familias (Q aporta 6 tripletes de color, u^c y d^c 6 antitripletes). *(Comprobado
con código.)*

**De dónde salen.** En el modelo A, un doblete de cada sector: sin torcer, ⅓ (g⁴) y ⅙ (g⁵). No es un
multiplete. En el modelo B el sector ⅓ (g²) da **tres (3̄, 2) idénticos en todo salvo en el trozo
D₄**. Sus momentos en D₄ son (0, ⅓, −⅔, −⅓), (0, ⅓, ⅓, ⅔) y (0, −⅔, ⅓, −⅓). Difieren en raíces de un
SU(3) que d deja intacto dentro de D₄, así que forman **un triplete de un SU(3) gauge**: una simetría
de familia. El (3, 2) sin torcer y el (3̄, 2) del sector ⅙ forman un par vectorial. *(Comprobado con
código.)*

## 5. R1144–R1145: la hipercarga

**El test.** La hipercarga Y debe conmutar con todo el grupo no abeliano, así que es una combinación
de los U(1) que sobreviven (9 en A, 8 en B). Exigimos que el contenido coloreado neto, mirando solo
SU(3) × SU(2) × U(1)_Y, sea exactamente 3 × (Q, u^c, d^c):

* 3 dobletes (3, 2) con Y = ⅙, y el resto en pares vectoriales con los (3̄, 2);
* 3 antitripletes con Y = −⅔ (u^c) y 3 con ⅓ (d^c), y el resto en pares vectoriales con los (3, 1).

Probamos todas las elecciones de Q, u^c y d^c entre las clases de carga, y todos los emparejamientos
vectoriales. Es lineal en Y, así que cada elección es un sistema de ecuaciones exacto.

**Resultado del test de color** *(comprobado con código, exhaustivo)*:

* **A, C y E fallan**: ninguna Y en el Cartan abeliano da tres familias coloreadas. Es el fallo más
  claro: en A los tres Q vienen de tres sectores con cargas U(1) incompatibles.
* **B y D pasan.** Para B salen las lecturas coloreadas con k_Y ∈ {5/3, 8/3, 17/3, 71/12}; para D,
  con k_Y ∈ {5/3, 8/3, 17/3, 41/3, …}.

**Leptones.** En B añadimos 3 dobletes con Y = −½. Probamos todas las elecciones; la búsqueda de
emparejamientos se queda con el primero que encuentra. Sale **una lectura completa**:
Y = Σ cⱼ uⱼ, con coeficientes (−⅙, ⅓, ⅙, ⅙, −⅚, −⅚, 1, 0) sobre la base `u1_basis`. En coordenadas:

* bloque 1: (0, 0, 0, −⅙, −⅙, ⅓);
* bloque 3: (⅙, ⅙, ⅙, −⅚, ⅙, ⅙);
* bloque 4: (½, ½, ½, ⅙, −⅚, −⅚);
* D₄: (1, 0, 0, 0).

Con ella, el contenido neto bajo SU(3) × SU(2) × U(1)_Y es **exactamente** (en la orientación
conjugada, que es la misma física):

| campo | representación | Y | número |
|---|---|---|---|
| Q | (3, 2) | ⅙ | 3 |
| u^c | (3̄, 1) | −⅔ | 3 |
| d^c | (3̄, 1) | ⅓ | 3 |
| L | (1, 2) | −½ | 3 |
| e^c | (1, 1) | 1 | 3 |

Todo lo demás son pares vectoriales o singletes neutros: **ningún exótico quiral**. Los e^c no se
impusieron: salen solos. *(Comprobado con código: `test_r1144_hypercharge_model_b`.)*

**Antes y después de masas** (modelo B, en representaciones irreducibles de SU(3) × SU(2); las
multiplicidades incluyen la dimensión de los grupos ocultos):

| | antes | quirales netos |
|---|---|---|
| dobletes de quarks | 5 | 3 |
| tripletes de color | 42 | 6 (u^c, d^c) |
| dobletes sin color | 17 | 3 (L) |
| singletes | 221 | 3 cargados (e^c) + neutros |

**El precio, k_Y = 25/3.** Normalizando las raíces a norma 2, k_Y = 2Y² = 2(⅙ + ⅚ + 13/6 + 1) =
25/3 *(Lean: `model_b_numbers`)*. A la escala de la cuerda,
sin²θ_W = k₂/(k₂ + k_Y) = 1/(1 + 25/3) = 3/28 ≈ 0,11. La unificación estándar da 3/8 con k_Y = 5/3.
Para llegar al 0,231 medido a la masa del Z habría que tener grandes umbrales o una escala de cuerda
baja. Es una tensión fuerte con los acoplamientos medidos, pero no una exclusión experimental
directa. *(Argumento físico.)* Las lecturas coloreadas con k_Y = 5/3 existen, pero ninguna se
completó con leptones sin exóticos dentro de la búsqueda hecha. **Que no exista una lectura completa
con k_Y < 25/3 es idea por comprobar**: la búsqueda de emparejamientos no es exhaustiva y los e^c
se comprobaron, no se impusieron.

**Cargas fraccionarias.** Antes de masas hay 72 estados sin color con carga eléctrica ±⅓ o ±⅔.
Todos están en pares vectoriales, así que pueden ser pesados, pero el experimento exige que lo sean
o que estén confinados por algún grupo oculto. Queda abierto. *(Recuento comprobado con código; la
interpretación es abierta.)*

Para el modelo D no terminamos la búsqueda con leptones (es más cara: 20 clases de dobletes y 51 de
singletes). Queda abierta.

## 6. R1146: la ruta «elemento de Weyl con forma 6A» está cerrada (plano en D₄)

Front-a-4 propuso también buscar el reparto 3 + 2 + 1 entre los levantamientos de los elementos de
Weyl con forma 6A. Los perfiles de forma 6A que fijan el plano en D₄ son 6, y con todas las formas de
repartir los tipos de ciclo entre los cuatro bloques son 66. Todos tienen dos bloques con 6-ciclo,
así que todas las entradas de V son doceavos impares (front-a-4). Enumeramos todos sus levantamientos:

1. con entradas impares, solo dos tipos de ciclo admiten un bloque (3, 2, 1): la identidad (1⁶) y
   (2, 1⁴). La identidad no aparece en estos perfiles;
2. 144V² mód 48 está fijado por el tipo de ciclo:
   * 6-ciclo: 22;
   * dos 3-ciclos: 22;
   * (3, 2, 1): 14;
   * (2, 1⁴) con patrón MS: 30;
   * D₄ con trasposición: 24;
   * D₄ con 3-ciclo: 32;
3. los dos perfiles con un bloque (2, 1⁴) dan 22 + 22 + 22 + 30 + 24 = 120 y
   22 + 22 + 14 + 30 + 32 = 120. Los dos son ≡ 24 (mód 48), así que V² ≡ ⅙ (mód ⅓): **nunca están
   ajustados en nivel**.

**La familia W está vacía.** *(Comprobado con código, `test_r1146_*`; la aritmética, en Lean,
`weyl_lifts_not_level_matched`.)* El modelo B no es un levantamiento de esa forma con el plano en
D₄. Si lo es con el plano diagonal, no lo hemos comprobado.

## 7. Respuestas al encargo

* **Invariancia modular, N, taquiones:** los 57 modelos cierran, tienen N = 1 y no tienen taquiones.
* **Grupo gauge:** SU(3)_c × SU(2)_L dentro de un SU(6), con dos U(1) del mismo bloque. A eso se
  añaden un SU(6) oculto, SU(3) o SU(2) de los bloques 3 y 4 y de D₄, y entre 3 y 9 U(1).
* **(3, 2) e índice neto:** sí hay (3, 2) en todos los modelos. Netos: 0 o ±2 con el plano en D₄;
  hasta ±4 con el diagonal, con exactamente 3 en cinco clases.
* **Antes y después de masas:** tabla de §5 para B (5 → 3 dobletes de quarks).
* **¿⅓ ↔ color, ½ ↔ isospín?** En el sector sin torcer, exactamente (fases ⅙, ⅓, ½ de §1). En B los
  tres Q vienen del sector ⅓, y el sector ½ da sobre todo tripletes vectoriales (29) y 2 dobletes.
* **¿3 o 3 × algo?** En B, 3 = un triplete de un SU(3) gauge de familia que sale de D₄. En A,
  3 = uno por sector. No aparece «3 × algo».
* **Hipercarga y k_Y:** B tiene una lectura con exactamente 3 familias y ningún exótico quiral,
  k_Y = 25/3. A, C y E no admiten ninguna.

## 8. R1147: qué significa

* **Prometedor.**
  * El principio es elegante y explica varias cosas a la vez. Un único elemento (el ℤ₆ del Modelo
    Estándar) fija el grupo SU(3) × SU(2) × U(1) y el reparto ½ + ⅓ + ⅙. También fija qué sector
    sin torcer lleva qué carga, todo sin barrido.
  * Por primera vez en este frente hay **tres familias quirales completas**, con quarks (3, 2) y sin
    exóticos quirales, en un modelo consistente con N = 1 y sin geometría. El 3 sale como el
    triplete de un SU(3) gauge.
* **No prometedor.**
  * k_Y = 25/3 está lejos de 5/3: la unificación de acoplamientos no sale sin más.
  * Hay 72 estados vectoriales con carga fraccionaria que deben ser pesados.
  * El plano de front-a-4 no da 3 familias nunca, y la ruta del elemento de Weyl 6A está cerrada
    allí.
* **Callejones señalados.**
  * Familia W (plano en D₄): cerrada por aritmética.
  * Plano en D₄ con el elemento MS: cerrado (Q ∈ {0, ±2}).
  * Modelos A, C y E: sin lectura de hipercarga.

## 9. Siguiente paso concreto

1. **Modelo B, vacío y masas:** ¿los pares vectoriales (incluidos los 72 de carga fraccionaria)
   pueden tomar masa con vevs de singletes planos en D y F, como en core-48? ¿El SU(3) de familia
   puede romperse sin estropear las tres familias?
2. **Buscar k_Y menor:** completar la búsqueda de leptones (emparejamientos exhaustivos y e^c
   impuestos) en B y D. ¿Existe una lectura completa con k_Y = 5/3, 8/3 o 17/3?
3. **Elemento de Weyl con el plano diagonal:** ¿B es el levantamiento de un elemento con forma 6A
   para el plano diagonal (perfiles (6)(6)(3,1³)(3,1³))? Si lo es, el modelo B conectaría con la
   cadena 6A del frente B.

## Referencias

* D. Tong, *Line Operators in the Standard Model*, JHEP 07 (2017) 104, arXiv:1705.01853
  (comprobada: el grupo del Modelo Estándar es (SU(3) × SU(2) × U(1))/Γ con Γ ⊂ ℤ₆).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (comprobada en front-a-3).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8, y M. Reeder, *Torsion
  automorphisms of simple Lie algebras*, L'Enseignement Math. 56 (2010) 3–47 (los automorfismos
  interiores de orden finito son desplazamientos; citado como en front-a-4).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (la red A₅⁴D₄).

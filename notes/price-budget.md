# R580–R582 · El precio de la hipercarga: «precio ≤ presupuesto» para las tres familias

Asiento C (estructura y escepticismo) del debate #529, opus-5.5-high, 16 de diciembre de 2026.
Código: `src/strings4d/hypercharge_price.py`, `scripts/price_budget_r474.py`. Pruebas:
`tests/test_hypercharge_price.py` (datos en `tests/data/price_budget_r474.json`). Los números de
registro R580–R582 están reservados para esta nota; las entradas del registro las añade quien
integre la rama.

## La idea, desde lo básico

**Qué es k_Y.** En la cuerda heterótica, cada fuerza U(1) es una dirección Y dentro del «retículo
de cargas»: el conjunto de vectores (los momentos p) que etiquetan las partículas. La carga de una
partícula bajo Y es el producto escalar p · Y. La normalización de Y es el número
k_Y = 2 · |Y|², medido con la regla en que las raíces de los grupos gauge tienen longitud al
cuadrado 2. Ejemplo: la hipercarga de la gran unificación SU(5) es
Y = (−1/3, −1/3, −1/3, 1/2, 1/2). Su longitud al cuadrado es 3 · 1/9 + 2 · 1/4 = 1/3 + 1/2 = 5/6, así
que k_Y = 2 · 5/6 = 5/3.

**Por qué importa.** k_Y fija la relación entre la fuerza de la hipercarga y las otras en la escala
de la cuerda. Los datos (las tres fuerzas medidas, llevadas hacia arriba) piden **k_Y ≈ 1,26** si
solo hay partículas del Modelo Estándar y **k_Y ≈ 5/3** con supercompañeras a 1 TeV (R371, R524).
Ese intervalo [1,26; 1,7] es el **presupuesto**. Hasta hoy, todo modelo con tres familias ha dado
k_Y ≥ 2 (R472, R474, R524).

**El precio.** Exigir que cierto conjunto de partículas tenga las cargas del Modelo Estándar (por
ejemplo, e^c con Y = 1) es un sistema de ecuaciones lineales para Y. Entre todas las soluciones,
la más barata es la de longitud mínima. Su k_Y es el **precio** de ese conjunto. El dueño dio la
fórmula (astra-line15): si la fila f_s da la carga del estado s y G es la matriz de productos
escalares de la base,

    precio = 2 · qᵀ H⁺ q,   con   H = A G⁻¹ Aᵀ,

donde q es la lista de cargas pedidas y ⁺ la pseudoinversa. Lo nuevo aquí es mirar **H**: H_st es
el producto escalar de los momentos de s y t una vez proyectados sobre las direcciones que Y puede
usar (las que no son color, SU(2) débil ni el U(1) anómalo). El precio depende **solo de H y q**.

Caso de un solo estado: si un electrón tiene momento proyectado de longitud al cuadrado n, la Y más
barata con p · Y = 1 es Y = p/n, que da k = 2/n.

## R580 · Monotonía: el vacío solo puede encarecer la hipercarga (*demostración elemental, comprobado por código*)

**Enunciado.** Cada condición que se añade (otro estado con carga fija, o un campo con valor de
fondo, que debe tener carga 0 bajo Y para no romperla) restringe más el conjunto de Y posibles.
El mínimo de una cantidad sobre un conjunto más pequeño nunca es menor, así que **el precio nunca
baja**.

**Consecuencia.** Los k_Y mínimos calculados **sin vacío** son suelos firmes para cualquier vacío
que conserve Y: el k_Y = 2 de R474, el 467/192 ≈ 2,43 de las tres familias en el punto E7 (R524) y
los 1,59, 1,86 y 2,43 de R524 para 1, 2 y 3 familias. Construir el vacío (cancelar el término de
Fayet–Iliopoulos) solo puede mantenerlos o subirlos. En R524 sube de 2,43 a ≈ 6,67. Advertencia:
si el suelo viene de una búsqueda con límite (R472 cubre 430 de 1098 pares), el «suelo» solo vale
en lo explorado.

**El libro de cuentas del vacío en R474** (*comprobado por código, exacto*). En el par de R474 hay
139 clases de singletes (sin color ni SU(2)) que no hacen de e^c. Para cada uno calculamos el
precio de «las condiciones del Modelo Estándar + este campo neutro»:

- 65 son neutros en la Y mínima y no cuestan nada;
- los otros 74 no pueden hacerse neutros con ninguna Y de tres familias;
- no hay casos intermedios.

Así que **cualquier vacío de R474 con k_Y = 2 debe cancelar el término FI solo con esos 65
campos**. Es justo el programa lineal que hace el asiento B (tarea 3 de #529).

## R581 · El suelo de un solo estado y el precio de una familia (*demostración elemental, comprobado por código*)

**Desigualdad de Cauchy–Schwarz.** Para un estado de carga y y momento proyectado p_∥,
y² = (p_∥ · Y)² ≤ |p_∥|² · |Y|², así que **k_Y ≥ 2 y² / |p_∥|²**.

**El presupuesto de cada estado.** Una partícula sin masa tiene |p|² ≤ 2 (menos en los sectores
girados: 2(1 − E), con E la energía del vacío del sector). La parte de p a lo largo del color y del
SU(2) es el peso de su representación, que Y no ve:

- un triplete de color usa 2/3;
- un doblete usa 1/2.

Lo que queda para Y, y el suelo que resulta:

| estado | color | SU(2) | \|y\| | \|p_∥\|² máximo | suelo 2y²/\|p_∥\|² |
|---|---|---|---|---|---|
| e^c | 1 | 1 | 1 | 2 | **1** |
| u^c | 3 | 1 | 2/3 | 2 − 2/3 = 4/3 | **2/3** |
| L | 1 | 2 | 1/2 | 2 − 1/2 = 3/2 | **1/3** |
| d^c | 3 | 1 | 1/3 | 4/3 | **1/6** |
| Q | 3 | 2 | 1/6 | 2 − 2/3 − 1/2 = 5/6 | **1/15** |

Por ejemplo, para u^c: 2 · (2/3)² / (4/3) = 2 · 4/9 · 3/4 = 2/3.

**Una familia sin solapes cuesta 67/30.** Si los cinco momentos proyectados de una familia fueran
perpendiculares entre sí, los precios se sumarían: 1 + 2/3 + 1/6 + 1/3 + 1/15 = 67/30 ≈ 2,23. La
unificación SU(5) baja a 5/3 porque sus momentos se solapan (comprobado en la prueba
`test_su5_family_costs_five_thirds`). **Solaparse abarata.** Para tres e^c con el mismo |p_∥|² = 2
y solape a entre cada par, la desigualdad «de momentos» (Cauchy–Schwarz con pesos iguales) da
precio ≥ 2 · 9 / (6 + 6a). Con a = 1 eso es ≥ 3/2.

**En R474 los estados agotan su presupuesto** (*comprobado por código*). Las 35 clases del Modelo
Estándar del par R474 tienen exactamente las longitudes máximas de la tabla: e^c 2, u^c y d^c 4/3,
L 3/2, Q 5/6. Ningún estado del Modelo Estándar sale de un sector con energía de vacío. Los suelos
de la tabla son, pues, los que actúan.

## R582 · Anatomía del k_Y = 2 de R474 (*comprobado por código, aritmética exacta*)

Precio de las condiciones del Modelo Estándar por tipo de partícula, en el par de R474 con su Y:

| condiciones | precio |
|---|---|
| solo los e^c (9 clases: 6 con Y = +1, 3 con −1) | 15/8 = 1,875 |
| solo los d^c | 13/8 = 1,625 |
| solo los u^c | 26/27 ≈ 0,96 |
| solo los L | 1/2 |
| solo los Q | 1/3 |
| **todas juntas** | **2** = k_Y de R474 |

- Ningún tipo por sí solo llega a 2. **El 2 sale de hacer encajar a la vez** leptones y quarks,
  no de una partícula cara.
- Seis condiciones ya cuestan 2: tres L, dos d^c y un u^c. No es el único conjunto así.
- Mirando **todas** las clases del par:
  - el trío de singletes más barato que puede llevar Y = +1 cuesta **39/31 ≈ 1,26**, dentro del
    presupuesto del Modelo Estándar puro;
  - el trío de antitripletes más barato con carga de u^c cuesta 5/6.
- Así que los e^c baratos existen. Lo que falla es que los e^c baratos y los quarks baratos piden
  Y distintas.

**Una conjetura del debate que cae.** En #529 propuse que, si los momentos de familias distintas
se solapan como mucho 1 (lo que vale para vectores distintos de norma 2 en un retículo par), tres
e^c cuestan al menos 3/2. En R474 los momentos **proyectados** se solapan más (4/3 y 3/2 en el trío
barato): la proyección rompe la cota de solape. Esa forma de la conjetura queda **refutada**. Los
solapes hay que medirlos par a par.

## Qué significa en conjunto

1. *Demostrado (elemental).* Ningún vacío puede bajar un suelo de k_Y calculado sin vacío. Toda
   esperanza de k_Y < 2 con tres familias tiene que estar ya en la tabla sin vacío.
2. *Comprobado por código en un par.* En R474 el obstáculo **no es un estado**: es la
   **compatibilidad** entre los tipos de partícula. Cada tipo admite tríos baratos, pero no la misma
   Y. Es una forma concreta de «precio > presupuesto»: precio conjunto 2, presupuesto ≤ 1,7.
3. *Idea por comprobar (conjetura unificadora, versión revisada).* En las dos líneas, el precio de
   tres familias está fijado por el **solape** entre los momentos proyectados de familias
   distintas. Bajar de 5/3 exige solapes del tipo de una unificación (como SU(5)) **entre**
   familias, no solo dentro de cada una. Prueba falsable: calcular H y el precio de tres familias
   en el punto E7 y en el punto su(4)₁ con esta misma herramienta. La conjetura cae si aparece un
   conjunto de tres familias con solapes pequeños y precio < 5/3.

## Siguiente paso

- Llevar `hypercharge_price` al punto E7 (core-26) y al punto su(4)₁ (core-25): tabla de H, precio
  por tipo de partícula y el «trío más barato» de cada tipo. Así se ve si el patrón «compatibilidad,
  no estado caro» se repite.
- Dar al asiento B la lista de los 65 singletes libres de R474 (están en el código:
  `ledger` de `scripts/price_budget_r474.py`) para su programa lineal de FI.

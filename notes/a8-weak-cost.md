# Cuánto cuesta emparejar las cargas con diecinueve campos

**R020, comprobado por código con enteros y racionales.** Partimos de la
[selección reducida de R019](a8-light-bound.md). Una inserción débil es un
factor de uno de los últimos cuatro campos. Los primeros quince pueden
aparecer cualquier número de veces. Todos los exponentes son enteros no
negativos. No hay bariones. Para cada pareja de componentes sin color y
cargas eléctricas opuestas buscamos el menor número de inserciones débiles
que anula la suma de sus momentos izquierdos.

| Carga absoluta | 0 | ≤1 | ≤2 | ≤3 | ≤4 | ≤5 | ≤6 | Coste total mínimo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/6 | 32 | 32 | 32 | 32 | 32 | 32 | 32 | 0 |
| 1/3 | 21 | 23 | 25 | 25 | 25 | 25 | 27 | 22 |
| 1/2 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | 0 |
| 2/3 | 0 | 2 | 4 | 4 | 4 | 4 | 4 | 6 |
| 1 | 2 | 3 | 3 | 3 | 3 | 3 | 3 | 1 |

Las columnas centrales cuentan parejas disjuntas con el límite indicado
por entrada. La última minimiza la suma de los costes de un emparejamiento
completo. Seis es el umbral para poder completar el bloque de un tercio.
Una pareja aislada exige seis. En otro bloque los costes por fila son
(0,0,0), (0,6,6) y (0,6,6). Las dos últimas filas compiten por la misma
columna hasta orden cinco. El umbral no identifica dos partículas físicas
con masa conocida.

## Cálculo exacto

Numeramos desde cero en el orden reducido. Las filas 0 a 12, 15 y 16
son independientes y generan la red entera de las 19. Rechazamos objetivos
fuera de esa red. El objetivo es el opuesto de la suma de los dos momentos.
Llamemos z, x, y a sus coordenadas en las posiciones 4, 15 y 16.

Podemos ignorar las otras doce coordenadas tras comprobar la integralidad.
Las catorce filas neutras distintas de la 4 tienen una relación positiva
que se obtiene dando coeficientes 1 y 3 a las filas 13 y 14 y compensando
con las doce independientes. Sumando múltiplos de esa relación se elimina
cualquier coeficiente negativo en esas doce posiciones.

En las tres coordenadas restantes las filas 17 y 18 son (−1,−1,−1) y
(1,1,1). Si e es la multiplicidad de 17 menos la de 18, las filas 4, 15
y 16 requieren z+e, x+e e y+e copias, respectivamente. Por tanto e debe
ser al menos −min(z,x,y). La fila 4 es neutra. El coste mínimo para e fijo
es x+y+2e+|e|, pues bastan |e| copias de una sola de las dos últimas filas.
Al aumentar e en uno, el coste sube una o tres unidades. El mínimo se
alcanza en el extremo inferior permitido.

**Control independiente.** Para la carga de un tercio enumeramos los 210
multiconjuntos de hasta seis factores débiles. Para cada uno resolvemos solo
el problema de los quince neutros, conservando el signo de la posición 4.
Se reproduce el coste de cada arista. La prueba está en
`_check_reduced_costs` y `_enumerate_thirds` de
`tests/test_niemeier_a8_model.py`, con `reduced_costs` de
`src/strings4d/a8_light.py`.

Las cargas solo permiten o excluyen términos. Faltan las amplitudes, el
control de las nueve fuentes de grado nueve y la normalización cinética.
Una inserción compuesta o un cambio del conjunto de campos exige otro cálculo.

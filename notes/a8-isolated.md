# La pareja aislada de carga de un tercio

**R021, comprobado por código con aritmética exacta.** En el bloque de
[R020](a8-weak-cost.md) elegimos la única pareja que requiere seis
inserciones débiles y en la que ninguna de las dos componentes tiene otra
compañera. Usamos FIRST y los diecinueve campos en el mismo orden que en
R020. Solo admitimos potencias enteras no negativas de estos campos.

## De seis inserciones débiles a veinte inserciones en total

Sea nᵢ la multiplicidad del campo de posición i, contando desde cero.
El grado D es dos por las patas de la pareja más la suma de las diecinueve
multiplicidades. Al exigir que el momento izquierdo total se anule resulta

    D = 22 + 5 n₁₃ + 5 n₄ + 8 n₁₈ + 10 n₆.

El certificado usa la matriz U de diecinueve filas de momentos. Si dos
soluciones se restan, su diferencia pertenece al núcleo de la traspuesta
de U. Sea K una matriz cuyas columnas forman una base de ese núcleo.
Las filas 13, 4, 18 y 6 de K forman una matriz invertible. Al sumarlas
con pesos 5, 5, 8 y 10 se obtiene exactamente la suma de todas las filas
de K. Esto prueba la fórmula para diferencias y la unicidad dados esos
cuatro números. La siguiente solución fija la constante en 22.

    n = (2,0,0,1,0,2,0,1,0,3,2,1,0,0,2,2,2,2,0)

Las últimas cuatro entradas suman seis. Las demás suman catorce. Si cambia
alguna de las cuatro coordenadas libres, el grado aumenta al menos cinco.

## El plano que descarta el grado 22

Aplicamos el [filtro de esfera](a8-balance.md). Las tres cargas internas H
suman por plano (10,6,6). Al restar una unidad en cada plano quedan (9,5,5)
cambios de imagen. El momento derecho que falta, en sextos cartesianos, es
(−18,0,18,0,0,12,0). Su tercera coordenada menos la primera vale 36.

Para cada raíz permitida del primer o tercer plano, esa diferencia es cero.
En el segundo el máximo es seis. Sus cinco cambios aportan como máximo
30, insuficiente para alcanzar 36. La exclusión se mantiene aunque algunas
raíces admitidas por el filtro tengan coeficiente nulo.

## Una combinación que pasa a grado 27

    n = (3,1,1,1,0,2,0,0,0,3,2,1,1,1,3,2,2,2,0)

Aquí H suma (11,8,8). Hay (10,7,7) cambios disponibles. El test
`_check_isolated_pair` en `tests/test_niemeier_a8_model.py` verifica
una suma explícita de 24 raíces que aporta (−12,0,12,0,0,6,−6). Las seis
inserciones débiles se conservan. Aumenta de catorce a diecinueve el número
de factores neutros bajo los dos grupos débiles.

El filtro sobreestima las raíces disponibles. Falta calcular los coeficientes
del supercorriente, las fases y la amplitud integrada. Tampoco se ha probado
la estabilidad del fondo. La conclusión solo fija el primer grado que supera
estas condiciones necesarias para esta pareja y este conjunto de campos.

## ¿Se pueden retirar las nueve fuentes de una vez?

**R022, comprobado por código.** En el mismo fondo, las nueve candidatas
de grado nueve de R019 corresponden a nueve derivadas distintas. Los
únicos factores comunes a sus nueve productos de ocho inserciones son las
posiciones 0 y 14. Examinamos la sustitución de una sola de esas posiciones
por un campo sin color, de hipercarga cero y con ambos pesos débiles nulos.
Exigimos que los diecinueve incrementos de módulos cuadrados sigan siendo
estrictamente positivos y sumen cero al ponderarlos por sus momentos.

De 74 opciones neutras, quince ya están activas. De las 59 restantes,
40 están fuera del espacio generado por los diecinueve momentos. Una
única inserción de ese tipo con coeficiente positivo no se puede compensar.

En la base de filas independientes que da la reducción por columnas de la
traspuesta de U, la primera coordenada vale +1 en la posición 0, −1 en la
14 y cero en las otras diecisiete. De las 19 opciones dentro del espacio,
diecisiete tienen coordenada cero y solo hay una de cada signo. Para cada
sustitución queda una única posibilidad. En ambos casos toda relación lineal
entre las nuevas filas obliga a que los coeficientes de las posiciones 1, 3
y 4 sumen cero. Es imposible que los tres sean positivos.

Este argumento solo descarta el cambio individual con la relación homogénea
indicada. Se pueden investigar cambios simultáneos, resolver directamente el
balance con el término FI o calcular si las nueve amplitudes se anulan.

# R2301 · Qué tiene que aportar el sector del tercio de vuelta

**Comprobado por código con enteros.** Diagnóstico condicional de cargas para
#130 y #606. Se adopta la lectura de color de
[R2022](https://github.com/Eianex/4d-strings/blob/6f73940/notes/front-b-41.md)
como hipótesis explícita. El recuento es independiente del censo de modelos.
El problema planteado en R2043 y R2185 requiere separar representaciones
electrodébiles dentro del índice de color.

## Convención y alcance

En cada plano usamos los tres vértices (1,0), (0,1), (−1,−1). El producto
escalar de dos vértices distintos es −1/18 y el cuadrado de cada uno es
1/9. Por tanto nueve veces la longitud al cuadrado de (x,y) es
x²−xy+y². La suma de coordenadas módulo tres da la clase del plano.
En orden débil, derecho y color, escribimos los dos primeros vectores
como (x,y) y (a,b). El doble del isospín débil es x−y. Seis veces la
hipercarga es −x−y+2a−4b. Es una elección concreta de generador.
Se supone que estos pesos se leen ya bajo el grupo visible indicado.

Tomamos tres copias netas del cubo completo de 27 cargas en el primer
sector, sin copias adicionales en ese sector. Suponemos la misma clase
en los tres planos, igual al número de sector módulo tres. Los sectores
cero y tres no pueden aportar tripletes ni antitripletes. Se cuentan
conjugados una sola vez. En el sector dos se resta el cuatro conjugado,
o de forma equivalente se usa el carácter con signo de las dos helicidades
en el dos. Los números siguientes cuentan multipletes, sin multiplicar
por el número de colores ni por las componentes débiles.

## Contabilidad antes de interpretar una familia

Cada copia del cubo contiene dos dobletes de quarks de hipercarga 1/6.
Entre los singletes débiles
(es decir, tripletes de color con isospín cero) hay dos de hipercarga
2/3 y uno de −1/3. Son los conjugados de los antiquarks buscados.
Queda además un doblete de color triplete de hipercarga −5/6.

Sean A, U y D los índices aportados por el segundo sector para el
doblete conjugado, el antiquark de tipo arriba y el de tipo abajo.
Los tres saldos visibles son **6−A, U−6 y D−3**. Para tres copias
netas o más se necesitan simultáneamente A ≤ 3, U ≥ 9 y D ≥ 6.
Es un objetivo de índice. El espectro completo podría contener tres
copias observables y espejos aun con índices menores. Ni las masas ni
la presencia de leptones se deciden aquí.

## Dos posiciones para el tipo arriba

En el sector dos, al elevar al cuadrado los ciclos de longitudes 1, 2, 3
y 6 repetidos dos veces, quedan seis pares complejos con giro de un
tercio. Su coste de vacío izquierdo es seis veces (1/3)(2/3)/2,
es decir 2/3. Con intercepto uno queda 1/3 para momento y osciladores.
Por positividad, el momento proyectado tiene cuadrado como máximo 2/3.

En cada plano la clase dos permite un vértice negativo (coste 1 en
unidades de 1/9) o un vértice doble (coste 4). La enumeración es
exhaustiva porque cuatro veces el coste es al menos tres veces el
cuadrado de cada coordenada. Hay 27 combinaciones mínimas y 81 con
un vértice doble. No se presupone que todas sobrevivan.

Para extraer antitripletes se resta al peso (1,1) de color el recuento
en (2,0), descontando los sextetes que contienen el primer peso.
No caben pesos dominantes superiores de esa clase. Para el singlete
débil se resta al recuento de isospín tercero cero el de isospín
tercero uno, con las demás cargas iguales. Para el doblete se usan
1/2 y 3/2. Las restas son válidas en caracteres completos con signo.

A hipercarga −2/3, las únicas posiciones de peso débil cero para
el peso de color (1,1) tienen primer plano (1,1) y plano derecho
(−1,0) o (1,1). Ambas son mínimas. Tras las restas quedan dos
multiplicidades enteras con signo. Si suman al menos nueve, una es
al menos cinco. A estas posiciones les queda 1/6 de energía izquierda
fuera de los tres planos. Falta contar las fibras de momento adicionales
y aplicar la proyección completa. No se ha probado que se alcance cinco.

Para el acoplamiento cúbico con el doblete de quarks del primer sector,
el tercer campo debe compensar la suma de las cargas. En el plano
derecho las diferencias posibles son (0,0), (2,1) y (−2,−1).
Con las dos componentes débiles son seis pesos candidatos de hipercarga
1/2, dos de cuadrado 1/3 y cuatro de cuadrado 2/3. La conservación de
carga no garantiza un Higgs ligero ni un correlador distinto de cero.

Pruebas en `tests/test_triangle_quarks.py`. El carácter con saldos
(3,3,3) es un control sintético de la aritmética. No constituye un
espectro de cuerda.

# Dos términos de grado nueve que no pueden compensar el momento

**R034, comprobado por código con aritmética exacta.** El resultado aplica
el filtro de [R033](class-v-current.md) al modelo de [las dos hipercargas](a8-masas.md).
Se supone la supercorriente toroidal canónica conjugada dentro de cada
bloque derecho. El recuento cubre los términos elementales de grado nueve
del cálculo de esfera con dos fermiones.

## Qué respeta el intercambio

En las siete coordenadas derechas el intercambio cambia todos los signos
y permuta los pares de posiciones (0,2), (3,4) y (5,6), contando desde cero.
Así mantiene separados los tres primeros ejes de A₂ y los cuatro de D₄.
La prueba aplica la transformación a cada raíz admitida. En los planos
de un sexto, un tercio y media vuelta permuta respectivamente las cinco,
tres y seis opciones del filtro. En el último plano usamos una cota superior
para las opciones. El conjunto de los 238 vértices también se conserva,
incluidas sus cargas internas escalares.

Como la transformación es ortogonal, conserva cada producto escalar entre
raíz y momento, y lleva cualquier suma nula a otra suma nula. Su inversa
es ella misma. Por tanto hay una correspondencia en ambos sentidos entre
las asignaciones que pasan el filtro, incluso si se fijan las posiciones
que reciben los cambios de imagen. Esto no establece que el intercambio
preserve los coeficientes complejos de la supercorriente ni los cociclos.

## Por qué caen ocho y nueve derivadas

En cada ejemplo de [R026](a8-triple-cost.md) había trece derivadas
candidatas. Un término interno, compuesto solo por campos activos,
aportaba ocho en el primero y nueve en el segundo. Ambos términos suman
cargas internas escalares (5,2,2). Tras restar una unidad en cada plano
quedan cuatro cambios de imagen en el primero y uno en cada uno de los otros dos.

El momento total en A₂ es cero en ambos casos. El único cambio del
segundo plano tendría que aportar un vector nulo. Sus tres opciones son
(−1,1,0), (0,−1,1) y (1,0,−1). Ninguna sirve. Los demás cambios actúan
en D₄ y no pueden compensarlo. El filtro anterior permitía usar una raíz
de D₄ de la misma fase en ese segundo plano. Los recuentos anteriores
siguen describiendo ese filtro más amplio.

| Selección | Términos distintos antes | Tras separar los bloques | Derivadas que quedan |
|---|---:|---:|---:|
| [Veinte campos originales](a8-balance.md) | 3 | 3 | 3 |
| [Diecinueve campos de R022](a8-isolated.md) | 9 | 8 | 8 |
| Primera terna de R026 | 6 | 5 | 5 |
| Segunda terna de R026 | 5 | 4 | 4 |

## Una prueba local para cada término restante

En el cálculo de exponenciales, sea p el momento derecho de un campo,
h su carga escalar en el plano elegido y r la raíz de la corriente.
El exponente del producto local es el producto escalar de r y p menos h.
Para un polo simple pedimos que valga −1. El código guarda ambos vectores
en sextos, así que compara el producto de los enteros con 36 veces
(h − 1). El 36 sale de multiplicar los dos denominadores de seis.

En grado nueve hay seis cambios de imagen. Dejamos tres posiciones sin
cambiar, dos fermiones y un escalar. Hay 9 × 8 × 7 maneras de elegir
esas posiciones en orden y cada terna se repite 3 × 2 × 1 veces.
Al dividir obtenemos 84 elecciones. Se distinguen las posiciones aunque
se repita el campo. Para cada elección buscamos una raíz por posición
cambiada que dé el polo simple, respete los recuentos por plano y compense
el momento total. Los términos que sobreviven admiten al menos una
asignación en cada una de las 84 elecciones. No son 84 amplitudes.

[Implementación](../src/strings4d/a8_balance.py) y
[prueba](../tests/test_niemeier_a8_model.py). Quedan por determinar las
fases relativas, la suma de contribuciones y la integral de esfera.
La supervivencia de un término no implica que su amplitud sea no nula.

## La pareja aislada de carga un tercio

**R035, comprobado por código.** En [R021](a8-isolated.md), el ejemplo
de grado 27 utilizaba una opción de D₄ para el segundo plano. Sustituimos
la asignación de raíces manteniendo los mismos campos. En orden
lexicográfico dentro de cada plano, las multiplicidades son

- (5,1,4,0,0) para el giro de un sexto,
- (3,3,1) para el de un tercio,
- (0,0,2,0,2,3) para el de media vuelta.

Suman diez, siete y siete, en total 24. Aportan (−12,0,12,0,0,6,−6)
en sextos, justo el momento necesario. El grado 22 ya fallaba incluso
con el filtro más amplio y el argumento de R021 excluye grados intermedios.
Por tanto se mantiene el umbral 27 para esta prueba.

Para distribuir las 24 raíces, cada copia necesita una posición distinta
donde produzca un polo simple. De las 27 posiciones podemos dejar tres
sin usar de 27 × 26 × 25 dividido por seis maneras, es decir, 2925.
Un solo certificado sirve para todas ellas.

Hay nueve tipos de raíz con multiplicidad positiva. Para cada subconjunto
no vacío de tipos contamos las posiciones donde cabe al menos uno y
restamos el número total de copias de esos tipos. Entre los 511 subconjuntos
el mínimo es tres. Basta considerar todas las copias de cada tipo elegido
porque retirar una copia sin retirar el tipo no reduce las posiciones
disponibles. Al borrar tres posiciones cualesquiera sigue habiendo, para
cada grupo de copias, al menos tantas posiciones vecinas como copias.
Por el criterio de emparejamiento de Hall existe una asignación sin
repetir posiciones. La asignación puede cambiar al cambiar las posiciones
omitidas. El test no calcula una masa ni asegura una amplitud no nula.

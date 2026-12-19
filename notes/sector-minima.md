# Cuándo el sexto, el tercio y el medio son los primeros pesos

En [R039 y R040](intrinsic-fusion.md) bastaba encontrar tres momentos.
Ahora exigimos que ningún otro momento con la misma etiqueta tenga peso
menor. Trabajamos con el dual completo de una red par positiva. El peso
es la mitad de la longitud al cuadrado. Las etiquetas se suman módulo seis.
Los rangos cuentan direcciones internas del modelo de prueba.

## R046. Un ejemplo de rango seis

**Comprobado por código con cotas algebraicas.** Tomamos un vector e de
norma cuadrada tres y n vectores unitarios ortogonales entre sí y a e.
Usamos las combinaciones enteras cuya suma de coeficientes es par. Esta
condición hace par la norma cuadrada. Por separado añadimos A₂, con dos
vectores de norma cuadrada dos y producto escalar menos uno.

Para escribir un momento del primer dual tomamos el múltiplo a · e/6 y sumamos
zᵢ veces cada vector unitario dividido por dos. Aquí a y las entradas de z
son enteros de la misma paridad. En efecto, dos veces cada generador está
en la red y también la suma de dos generadores diferentes. Sus productos
con el momento dan exactamente estas condiciones. En el dual de A₂ usamos
los productos i y j con sus dos generadores. Al invertir la matriz de
productos se obtiene el peso h y definimos la etiqueta k mediante

    24h = a² + 3 Σ zᵢ² + 8(i² + ij + j²)
    k = (a + 3 Σ zᵢ)/2 + 2i + 4j  módulo seis.

El 24 aquí solo elimina denominadores. Para n impar el primer cociente
es entero. La etiqueta es el producto con e más tres veces la suma de
los unitarios, más el producto con dos y cuatro veces los generadores
de A₂ respectivamente. Este vector pertenece a la red y sus productos
con ella son múltiplos de seis. Por tanto la etiqueta desciende a las clases.

Basta enumerar 24h hasta doce. En particular |a| ≤ 3, |zᵢ| ≤ 2 y
|i|, |j| ≤ 1 porque i² + ij + j² ≥ 3i²/4 y también ≥ 3j²/4.
Para n = 1, 3 y 5 los rangos internos son 4, 6 y 8. Los mínimos son

| Rango | Etiquetas 1 y 5 | Etiquetas 2 y 4 | Etiqueta 3 |
|---|---|---|---|
| 4 | 1/6 | 1/6 | 1/2 |
| 6 | 1/6 | 1/3 | 1/2 |
| 8 | 1/6 | 1/3 | 1/2 |

El primer ejemplo falla porque a = z₁ = 1, con i = j = 0, da etiqueta
dos y peso un sexto. Con tres unitarios, las entradas impares cuestan
al menos (1 + 3 × 3)/24 = 5/12. Esto eleva los mínimos. No se excluyen
otras redes de rango cuatro o cinco.

Contamos ternas sin orden, de momento total cero, etiquetas no nulas y
peso total uno. Escribimos 123 para las etiquetas 1, 2 y 3. En rangos seis
y ocho, si cada momento tiene el peso mínimo de su etiqueta, hay tres
ternas 123, tres conjugadas 345 y una de cada tipo 222 y 444.
Estas últimas proceden de triángulos equiláteros del bloque A₂.

## R047. Eliminar el triángulo de tres tercios

**Comprobado por código con cotas algebraicas.** Conservamos el primer
bloque con tres unitarios. Sustituimos A₂ por una recta con generador f
de norma cuadrada seis y la red D₁₀, los diez enteros de suma par.
Añadimos el vector (f + s)/2, donde s tiene diez unos en D₁₀. Su norma
cuadrada es (6 + 10)/4 = 4 y sus productos con la red son enteros.
El bloque ampliado tiene determinante seis. La etiqueta adicional es el
producto con −2f módulo seis. El rango total es 4 + 1 + 10 = 15.

Un momento del dual de este bloque se escribe m f/6 + t. Aquí m es entero
y t tiene todas sus coordenadas enteras o todas semienteras, por los
productos con las diferencias de ejes y los ejes duplicados de D₁₀.
La extensión exige que m más la suma de las coordenadas de t sea par.

- Si son semienteras, la norma cuadrada de t es al menos 10/4, mayor que uno.
- Si son enteras, hasta norma cuadrada uno solo caben el cero y los
  unitarios con signo. Un unitario obliga a m impar y supera el límite.
- Con t nulo solo quedan m = 0, 2 o −2. Así, además de cero, quedan un
  único momento b = f/3 de etiqueta dos y su opuesto de etiqueta cuatro.

Se conservan los tres mínimos. Al quedar un solo momento de etiqueta dos
y peso un tercio, tres copias no pueden sumar cero. El recuento en los
mínimos da **una terna 123 y su conjugada 345**. El rango no se ha
minimizado. No se ha deducido una proyección física sobre los mínimos.

## Por qué sobrevive otro canal fuera de los mínimos

**Deducción general.** Sean p y q los momentos de pesos 1/6 y 1/3 y
etiquetas uno y dos del canal buscado. Si −p−q tiene peso 1/2, entonces
p y q son ortogonales. Por ello q−p también tiene peso 1/2. La terna
(p,−q,q−p) suma cero y lleva etiquetas 1, 4 y 1. En cualquier dual
completo con estas hipótesis aparece 114 y, por inversión, 255.
En R047 hay cinco de cada tipo contando todos los pesos hasta medio.

La restricción a mínimos elimina 114 porque los mínimos de 1, 1 y 4
solo suman 1/6 + 1/6 + 1/3 = 2/3. Para relacionar esto con la clase V
de R040 falta derivar una regla física que elimine los canales sobrantes.
La cuenta no fija el intercepto, la cancelación de anomalías ni la dimensión
del espacio-tiempo.

[Enumeración](../src/strings4d/intrinsic_fusion.py) y
[certificados](../tests/test_intrinsic_fusion.py).

## Una truncación que falla

**Contraejemplo exacto en R047.** Probamos la regla de sumar momentos y
poner el producto a cero cuando el resultado no tiene peso mínimo en
su etiqueta. Incluimos el momento cero como unidad. Si primero combinamos
p con −q, obtenemos peso medio en la etiqueta cinco, cuyo mínimo es un
sexto. La regla anula ese producto. Si primero combinamos −q con q queda
la unidad y al multiplicar por p recuperamos p. Por tanto esta regla no
es asociativa. La prueba se refiere a esta multiplicación de símbolos
de momento. No descarta una teoría con estados intermedios adicionales
o una definición distinta del producto físico.

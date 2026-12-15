# Tres pesos, una suma y una etiqueta de orden seis

## Qué se intenta explicar

El [anillo cúbico](cubic-chiral-ring.md) ya realiza la suma de pesos
1/6 + 1/3 + 1/2 = 1. Aquí imponemos otra condición. Queremos que cada
estado tenga una etiqueta que se sume módulo seis al combinar momentos,
incluso fuera del trío elegido. Investigamos una red interna de la hoja
de mundo sin fijar de partida la dimensión del espacio-tiempo.

**R039.** Argumento algebraico bajo las hipótesis siguientes, con residuos
y ejemplo comprobados por código. No es una prueba en Lean.

Tomamos una red L positiva y par, es decir, los cuadrados de sus longitudes
son enteros pares. Su dual contiene los vectores cuyo producto escalar con
toda la red es entero. Dos momentos del dual representan la misma clase si
difieren en un vector de L. Usamos el peso de una exponencial libre,
h(p) = p²/2, sin osciladores. Para el contexto de estas clases y sus series
theta véase [Möller y Scheithauer, arXiv:1910.04947](https://arxiv.org/abs/1910.04947).
El cálculo solo usa la suma de clases y sus pesos.

Buscamos tres momentos a, b y c del dual de pesos 1/6, 1/3 y 1/2,
con suma cero. Pedimos una aplicación aditiva de **todo** el grupo de
clases a los enteros módulo seis que les asigne 1, 2 y 3 respectivamente.
La etiqueta no tiene por qué coincidir con el orden de la clase.

## Por qué dos direcciones no bastan

Los cuadrados de las longitudes son 1/3, 2/3 y 1. Como c = −a − b,
el cuadrado de a + b es la suma de los dos primeros cuadrados. Luego
a y b son ortogonales. Esto excluye el rango uno.

Para cualquier vector x de L, llamemos m y n a sus productos con a y b.
Son enteros. Su proyección sobre el plano es 3m a + (3n/2)b, de norma
cuadrada 3m² + 3n²/2. En rango dos esta es toda la norma. Al duplicarla,
6m² + 3n² debe ser múltiplo de cuatro. Solo sirven m y n pares.
Entonces a/2 pertenece al dual y la etiqueta de a sería el doble de otra,
imposible para la etiqueta 1 módulo seis.

## Una realización de rango tres

Usamos la siguiente matriz de productos entre vectores de la base de L.

    12  0  6
     0  6  0
     6  0  4

El determinante es 72. En coordenadas duales, que son los productos con
esa base, tomamos a = (2,0,1), b = (0,2,0) y c = (−2,−2,−1). La matriz
inversa da exactamente los pesos pedidos. La etiqueta de (i,j,k) puede
ser el resto de 2i + j + 3k al dividir por seis. Se anula sobre cada fila
de la matriz, luego no depende del representante. Como a tiene etiqueta
uno, aparecen las seis etiquetas.

Hay cuatro elecciones de aplicación aditiva compatibles con a y b.
Para cada una hay dos tríos de momentos con estos pesos y etiquetas en
este orden. Enumeramos los vectores de norma cuadrada a lo sumo uno.
Por Cauchy–Schwarz, el cuadrado de cada coordenada dual está acotado
por la entrada diagonal correspondiente de la matriz.

## Un estado más ligero es inevitable en rango tres

La etiqueta de a exige algún m impar. Las parejas (m,n) reducidas módulo
dos forman un subespacio. Debe contener (1,0). De lo contrario sería
la recta generada por (1,1), y (a+b)/2 estaría en el dual pese a que
la etiqueta de a+b es impar.

Tomemos x de paridades (1,0). Al restar su proyección, el vector restante
u tiene norma cuadrada impar. Si existiera otro vector con n impar, su
resto v tendría dos veces su norma cuadrada impar. Además 2u·v es entero
por la fórmula de proyección y la integralidad de L. En rango tres ambos
restos están en una sola recta, así que

    (2u·v)² = (2u²)(2v²).

El lado derecho vale dos módulo cuatro. Ningún cuadrado entero tiene ese
resto. Por tanto n siempre es par y b/2 pertenece al dual. Su peso es
(1/3)/4 = 1/12. Su etiqueta es 1 o 4, las dos soluciones de duplicar
una etiqueta y obtener 2. En el segundo caso −b/2 tiene etiqueta 2.
Así que el peso deseado no puede ser el mínimo simultáneamente en los
sectores 1 y 2. La conclusión presupone el dual completo sin proyecciones.

## Comparación con el giro de clase V

**R040, comprobado por código.** En el ejemplo anterior pedimos momentos
de suma cero, pesos individuales a lo sumo 1/2, peso total uno y etiquetas
no nulas. Las cuatro graduaciones dan los seis tipos de terna neutra,
sin importar el orden. Para distinguirlas escribimos sus tres etiquetas
seguidas. Aparecen 114, 123, 222, 255, 345 y 444.

En cambio, para las 420 componentes torcidas de [R032](class-v-momenta.md)
las cargas escalares internas H del sector k son los residuos de k, 2k
y −3k módulo seis divididos por seis. La prueba comprueba esa fórmula
sobre cada vértice. Exigir H total (1,1,1) deja 114 y 123. Al conservar
además los momentos izquierdos y derechos quedan 448 ternas, todas 123.
Catorce contienen el campo de índice 255 de [R037](ps-plane.md), entre
ellas (84,255,289) y (222,255,144). Este índice numera un campo, mientras
que la etiqueta triple 255 anterior designaba tres sectores.

La comparación es entre reglas necesarias en dos espectros diferentes.
No hemos identificado operadores entre modelos ni calculado los coeficientes.
La red de rango tres realiza el canal, pero su graduación no explica por
qué se selecciona. Tampoco determina la dimensión crítica. El paso siguiente
es comprobar qué rango permite imponer los tres pesos como mínimos de
sector y si la selección cúbica mejora al hacerlo.

[Construcción](../src/strings4d/intrinsic_fusion.py),
[prueba de red](../tests/test_intrinsic_fusion.py) y
[contraste independiente](../tests/test_astra_class_v.py).

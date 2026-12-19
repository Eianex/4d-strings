# R2324–R2326 · Conservar el doblete ligero al resolver la mezcla completa

**Ejemplo algebraico exacto en la teoría efectiva.** Usamos el soporte de
[R2322–23](tri-cycle-separation.md), las traslaciones de
[R2313–14](tri-cycle-family.md) con carácter total trivial y las reglas
necesarias de esfera de R2316. Los coeficientes compatibles con estos
filtros se dejan libres. Su valor en la cuerda sigue abierto.

## 1. Qué hacía falta resolver

Las filas 90 y 105 tienen tres copias cada una. Denotamos sus columnas
de valores de vacío por b y x, respectivamente. Las filas de una sola
copia 49, 65, 72 y 76 se fijan en valores no nulos, que se absorben
en los coeficientes. El doblete de arriba de la fila 94 pasa el filtro
de masa. El de abajo necesita una componente v no nula en la fila 119,
y puede mezclar una componente u de la fila 101. Con A, B y C las matrices
de masa de 101 con 61, 119 con 61 y 119 con 100, se necesita

$$
C^t v=0,\qquad A^t u+B^t v=0.
$$

La traspuesta es bilineal porque se trabaja en el superpotencial. R2323
aseguraba que la primera condición podía cumplirse junto a las tres
fuentes de materia. Para resolver la segunda estudiamos A.

## 2. Qué permite la simetría de familias (R2324)

El único término de A tiene las patas 101, 61, 105 y 49. En el punto de
simetría ampliada, 101 y 105 son los pesos cuarto y sexto del mismo
fundamental. La fila 61 es el opuesto de su suma en el tensor de dos
índices antisimétricos. La pata 49 es singlete de ese grupo. La
contracción cambia de signo al intercambiar los dos índices del
fundamental. Como los supercampos conmutan, el tensor de familias debe
cambiar también de signo al intercambiar las dos patas correspondientes.

Las tres primeras patas se transforman como ternas positivas. El único
cambio de imagen va al primer plano. En el segundo, los momentos de las
tres ternas deben sumar cero. En la base de [R2318](tri-cycle-right.md)
esto exige tres etiquetas distintas. Fijada la simetría cíclica simultánea
y el carácter trivial, las dos orientaciones tienen coeficientes opuestos.
En el punto ampliado la matriz es por tanto alternante salvo escala.
Para x no nulo su rango es dos si la escala es no nula y cero si se anula.

En la deformación mixta conservamos solo las restricciones probadas para
ese punto. No imponemos la relación de signo del grupo ampliado. El reloj
de familias exige que los índices sumen cero módulo tres. Las tres
posiciones iguales y los dos órdenes cíclicos de tres etiquetas distintas
dan tres coeficientes d, f y r. En una base común se obtiene

$$
A(x)=\begin{pmatrix}
d x_0 & f x_2 & r x_1\\
r x_2 & d x_1 & f x_0\\
f x_1 & r x_0 & d x_2
\end{pmatrix},
\qquad
\det A=(d^3+f^3+r^3)x_0x_1x_2-dfr(x_0^3+x_1^3+x_2^3).
$$

En particular, aun dejando d en cero, basta que las tres componentes
de x y la suma de los cubos de f y r sean no nulas. Las traslaciones
permiten levantar la degeneración. No se ha calculado si la deformación
física lo hace.

## 3. Un cero regular con componente en la fila 119 (R2325)

Para evitar atribuir el resultado a un ajuste singular, construimos un
cero con cuatro derivadas independientes. Los índices se toman módulo
tres. Escribimos

$$
P=x_0x_1x_2\sum_i b_i^3,\qquad
S_j=\sum_i b_i^3 x_{i+j}^3.
$$

Cada polinomio tiene grado tres en b y tres en x. Es invariante al
permutar cíclicamente las dos ternas a la vez y al aplicar las fases del
reloj con signos opuestos. Para las fuentes 2, 3 y 4 elegimos, en ese orden,

$$
F_j=S_j-c_jP/54,\qquad (c_0,c_1,c_2)=(65,224,35).
$$

Para C tomamos la diagonal de entradas $b_i x_i$, de grado uno en cada
terna. El punto $b=(1,2,0)$ y $x=(1,2,3)$ da $P=54$ y $S_j=c_j$.
Las fuentes se anulan y C tiene diagonal (1,4,0). Con las primeras
componentes de b y x fijadas en uno, la matriz de derivadas de las tres
fuentes y el determinante de C respecto de las otras cuatro coordenadas,
en el orden $b_1,b_2,x_1,x_2$, tiene determinante −2 907 576.

Tomamos d igual a cero, f igual a uno y r igual a dos. El determinante de
A es 54. Para **cualquier matriz B**, incluso si otras reglas la anulan,
podemos elegir

$$
v=(0,0,1)^t,\qquad u=-(A^t)^{-1}B^t v .
$$

Así quedan resueltas las dos condiciones. Como en R2323 se reescalan las
ternas para imponer sus módulos cuadrados 36 y 36. Los ceros se conservan
por homogeneidad. Las matrices A y C solo se multiplican por escalares
no nulos y se resuelve de nuevo para u con la B reescalada.

## 4. Tres menores de rango completo

Sea h la dirección elegida en la fila 94. Para las tres copias de quarks
de tipo arriba elegimos la matriz

$$
Y_u=\mathrm{diag}(x)\sum_j h_j b_j^2.
$$

Para los quarks de tipo abajo y los leptones cargados del bloque uno
elegimos independientemente dos matrices con la misma forma

$$
Y_d=\mathrm{diag}(x)\left(\sum_j v_j x_j^2\right)\sum_k b_k^3.
$$

Solo se dan aquí las entradas del menor que usa el bloque uno y la
componente 119. La componente 101 no añade entradas a este menor, porque
las cargas no permiten ese término. Los campos externos de materia
de dicho bloque están protegidos por R2322. El cálculo usa los grados
(2,1) y (3,3) en b y x, respectivamente. La simetría se comprueba sobre
los productos completos, incluidas las patas externas. Con $h=(1,0,0)^t$
el determinante de arriba vale 6. El de abajo y el de los leptones
valen cada uno $6\times81^3$. Sus
magnitudes no son masas ni predicciones de acoplamientos.

Por el teorema de la función implícita, el cero de las cuatro ecuaciones
persiste al variar ligeramente los coeficientes dentro de estas reglas.
El rango dos de C se conserva sobre el determinante nulo porque un menor
de orden dos permanece no nulo. Se puede elegir v localmente de manera
continua, resolver u y conservar los tres menores no nulos. Esto demuestra
existencia en un abierto de **coeficientes efectivos**. Falta saber si la
familia de amplitudes de cuerda alcanza ese abierto. No se deduce que
solo haya tres familias ligeras, que ocurra la ruptura electrodébil o que
las masas coincidan con las medidas.

[Código](../src/strings4d/tri_cycle_higgs.py) y
[pruebas exactas](../tests/test_tri_cycle_higgs.py).

## 5. Qué queda libre en las mezclas (R2326)

En el mismo cero regular se pueden generar todas las matrices de tres
por tres, manteniendo fijas las direcciones de vacío y del Higgs.
Tomamos coeficientes independientes para los distintos operadores de la
teoría efectiva con las simetrías indicadas. Usamos el mismo orden para
los tres índices de familia en todos los sectores.

Sea X el desplazamiento cíclico que envía el índice k a k más uno módulo
tres. Las columnas b, Xb y X²b forman una matriz de determinante 9.
Por tanto los nueve productos exteriores

$$
M_{ij}=(X^i b)(X^j b)^t
$$

forman una base. Cuando se insertan entre dos ternas positivas, cada
producto tiene carga de reloj i más j módulo tres. Para el canal de
arriba se multiplica por $x^t X^{-i-j}h$. Este factor cancela la carga y
vale una componente de x, todas distintas de cero.

Para el de abajo o el leptónico se multiplica por

$$
(v^t X b)\sum_{k=0}^2 x_k^2 x_{k+m},\qquad m=-i-j-1\pmod 3 .
$$

El primer factor da una unidad de carga y el segundo da m. Ambos son
no nulos en el ejemplo porque $v^t X b=2$ y las tres componentes de x
son positivas. Cada término es invariante bajo el desplazamiento simultáneo.
Los grados en b y x siguen siendo los requeridos. Así, cada una de las
dos listas sigue siendo una base. El argumento vale también para el otro
bloque de materia, pues cambia la potencia de los singletes con una sola
copia y se mantiene el grado en las dos ternas.

Como control, el código reconstruye con coeficientes complejos las matrices

$$
Y_u=\operatorname{diag}(1,2,3),\qquad
Y_d=\begin{pmatrix}1&1&0\\0&1&1\\i&0&1\end{pmatrix}
$$

donde i es aquí la unidad imaginaria. Para los productos hermíticos
$H_u=Y_uY_u^\dagger$ y $H_d=Y_dY_d^\dagger$ se obtiene
$\det(H_uH_d-H_dH_u)=240i$. En un sistema aislado de tres familias con
cinética canónica, un resultado no nulo prueba que la fase compleja no
se elimina mediante un cambio de base
([criterio de Jarlskog](https://doi.org/10.1103/PhysRevLett.55.1039)).
En este cálculo solo prueba la libertad del ejemplo restringido. No se
ha eliminado el resto de estados ni se ha derivado una fase a partir
de la cuerda. Esa libertad impide predecir la mezcla con estos filtros
solos.

## 5. Qué medir en el primer orden de la deformación (R2327)

**Filtro simbólico exacto para la inserción en el interior de la esfera.**
Fijamos los estados externos en el punto ampliado y el cambio de imagen
del primer plano de R2324. La tangente de R2309 inserta una corriente
izquierda y otra del segundo plano derecho. En este último la rotación
permuta tres coordenadas. Las dos corrientes diagonales sin traza tienen
componentes $(1,z,z^2)$ y $(1,z^2,z)$, donde z es una raíz cúbica primitiva
de la unidad. La transformación de Fourier que diagonaliza la rotación
convierte esas corrientes en las dos permutaciones cíclicas inversas.
Por tanto aparecen solo raíces, sin componente de momento cero.

En las unidades de la exportación, seis veces el momento, las tres patas
de familia llevan cada una dos veces una raíz cíclica y la cuarta lleva
cero. Para compensar una corriente se necesitan seis veces una raíz.
La desigualdad triangular se satura únicamente si las tres raíces son
iguales. Para cada terna igual hay una única raíz opuesta. Las dos
orientaciones de etiquetas distintas tienen momento total cero y quedan
fuera a primer orden.

Sea a el acoplamiento alternante inicial, t el parámetro de deformación
y p el coeficiente diagonal de esta inserción en la base común de
traslaciones. El filtro da $d=tp$, $f=a$, $r=-a$ hasta términos de
segundo orden. La fórmula de la sección 2 da

$$
\left.\frac{d}{dt}\det A\right|_{t=0}
=a^2 p(x_0^3+x_1^3+x_2^3).
$$

En la dirección del ejemplo la suma vale 1 + 8 + 27 = 36. La adjunta
clásica inicial es $a^2xx^t$, por lo que un cambio infinitesimal de
base de filas o columnas no aporta pendiente al determinante nulo.
Tampoco contribuye variar x, pues el determinante inicial se anula
idénticamente en x. La dirección del ejemplo sirve de prueba algebraica,
sin suponer que el vacío de la sección 3 se prolongue al punto ampliado.
Aún faltan la suma izquierda con fases, los términos de contacto y la
integración. El filtro no demuestra que a o p sean distintos de cero.

## 6. Integral de una inserción en el interior de la esfera (R2328)

**Argumento físico condicionado al bloque de corrientes libres.** Momentos,
órdenes y factores de la integral comprobados por código. Fijamos las tres
patas 101, 61 y 105 en 0, 1 e infinito. Dejamos fija la posición de 49.
Separamos la dependencia de la posición z de la corriente de R2327. La
normalización usa la medida plana usual, sin dividir por pi. Se trata de
un bloque con etiquetas externas fijas y sin términos de contacto.

Las tres patas tienen el mismo giro cíclico izquierdo, pues sus sectores
5, 2 y 5 dejan resto dos al dividir por tres. Las normas izquierdas
proyectadas son 2/3 en las tres y 2 en la pata 49. Agotan la energía
disponible después del vacío torcido. La fila 49 carece de carga en las
seis direcciones diagonales y no tiene momento móvil. Por tanto no produce
polo en la corriente de diferencias de R2309. En la derecha, cada pata
de familia tiene momento p de norma cuadrada 2/9 y la raíz que se inserta
es $-3p$. El producto escalar vale $-2/3$. La parte derecha aporta así
$[\bar z(\bar z-1)]^{-2/3}$ salvo un factor independiente de z.

**Por qué queda una sola constante.** Suponemos la descripción de
corrientes de Cartan permutadas sobre una cubierta, como en el
[método de cubiertas para permutaciones](https://arxiv.org/abs/hep-th/0006196).
La aplicación al bloque asimétrico aquí es condicional. La cubierta
$y^3=z(z-1)$ tiene tres ramificaciones triples. Cerca de cada una,
el posible residuo de carga es igual en las tres hojas y desaparece en
la diferencia. Sin excitaciones adicionales la corriente levantada es
holomorfa. Para $z^n dz/y^j$, con j entre cero y dos, el orden en cero
es $3n+2-j$, en uno es $2-j$ y en infinito $2j-4-3n$. Los dos primeros
impiden polos de la función racional multiplicadora en cero y uno.
Sin otros polos finitos, basta ensayar polinomios. Solo queda n cero y
j dos. Bajo una vuelta alrededor de cero, y adquiere una raíz cúbica
primitiva y $dz/y^2$ adquiere esa misma fase. La derecha tiene la fase
inversa. Esta compatibilidad admite un coeficiente P, posiblemente nulo.
P incluye la suma de bloques izquierdos y depende de la normalización
de la diferencial. No se ha calculado su valor.

**Integral por unidad de P.** El producto de los dos factores da

$$
I=\int_{\mathbb C}\frac{d^2z}{|z|^{4/3}|1-z|^{4/3}}
=\pi\left[\frac{\Gamma(1/3)}{\Gamma(2/3)}\right]^3
\simeq 24.32588479 .
$$

En cada punto finito singular queda una integral radial de potencia
−1/3 y en infinito de potencia −5/3. Para derivarla, escribimos cada
potencia inversa de una distancia cuadrada como integral exponencial
con parámetro positivo y exponente $a=2/3$. Al integrar z, los parámetros
s y t dan $\pi\exp[-st/(s+t)]/(s+t)$. Cambiamos a la suma y la fracción
$s/(s+t)$. La suma da $\Gamma(2a-1)$ y la fracción una beta de argumentos
$1-a,1-a$. Dividiendo por las dos normalizaciones $\Gamma(a)$ resulta
la expresión anterior.

Como contraste, la inversión intercambia el exterior y el interior del
disco unidad. La expansión angular da $I/(4\pi)=\sum_{n\ge0}c_n^2/(2n+2/3)$,
con $c_0=1$ y $c_{n+1}/c_n=(n+2/3)/(n+1)$. Con los
factores del producto, tomando
logaritmos y usando $\log(1-u)\le -u$, se obtiene
$c_n\le(n+1)^{-1/3}$. La cola desde N queda acotada por
$3(N-1)^{-2/3}/4$ al comparar con una integral. La prueba usa 12 000 términos.

El resultado separa la integral en z del problema de interferencia.
Ni la suma de fases, ni la integración sobre la otra posición, ni los
contactos quedan determinados por este factor positivo.

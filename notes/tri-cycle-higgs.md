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

## R2362 · Qué dirección controla la matriz de dobletes

**Ejemplo simbólico en el modelo efectivo mixto.** En la notación de
[R2361](tri-cycle-period.md), C es aquí x, V es b y H es h. La matriz
C de esta nota es un bloque de masa distinto. La fila 94, que contiene h,
queda libre en R2323. Las ecuaciones de núcleo restringen el Higgs de
abajo. Por tanto no fuerzan h paralelo a x.

Tomamos x=(1,0,0), b=(1,t,t), con t complejo no nulo. Definimos
pᵢ=bᵢxᵢ y Tⱼ como la suma de bᵢ₊ⱼ³ xᵢ³, con índices cíclicos.
Elegimos como fuentes T₁−t³T₀, T₂−t³T₀ y la suma de pᵢ²pᵢ₊₁.
El bloque C es diagonal con entradas pᵢ+pᵢ₊₁. Los tres términos
fuente y el determinante se anulan. Su jacobiano en b₁,b₂,x₁,x₂
tiene determinante 9t⁶, manteniendo fijos los coeficientes. Cada t
define un ejemplo distinto. La regularidad no proporciona un módulo
continuo de una teoría fija. El reescalado de R2325 sigue siendo posible.

C tiene diagonal (1,0,1), luego v=(0,1,0). Con d=f=r=1 en R2324,
A tiene determinante −1 y admite solución u para cualquier B.
Con la forma alternante del punto ampliado la primera columna de A es
cero y las otras dos son independientes. En estas coordenadas haría
falta además B[1,0]=0, contando desde cero. El ejemplo mixto no prueba
que ese punto ampliado realice la misma solución.

## R2363 · Cuánto alineamiento necesita el término de cuarto orden

**Álgebra condicional.** Para la selección de momentos de R2361 tomamos
x y b como arriba y h=(1,s,s). La entrada 00 es cero. Las otras entradas
de la primera fila y columna combinan t² y st. Cada término del
determinante contiene dos de estas entradas. Con el testigo de R2361,
a s fijo no nulo el término inicial es 3843 s²t². Si s es igual a kt,
con k fijo, el coeficiente de t⁴ es 3843 k² + 7472 k + 3625. Por tanto
una desviación del Higgs del mismo orden que la del vacío es compatible
con la ley cuártica salvo cancelaciones. Esta prueba usa una trayectoria
simétrica y coeficientes libres.

Hay un límite importante. La interacción efectiva de arriba de R2325
añade solo a 00 el término δ(1+2st²), donde δ es su coeficiente. Con el
mismo testigo el determinante en t=0 pasa a −165δ. Si δ es independiente
y constante, el cero desaparece. Para mantener una contribución de orden
cuatro o menor en magnitud a lo largo de s=kt, sin compensaciones, δ
debe ser como máximo del orden de t⁴. Esta adición prueba sensibilidad
al relajar el filtro de momentos. No calcula δ ni afirma que los otros
coeficientes se conserven al deformar el punto ampliado.

## R2364 · Dos condiciones para mantener x exactamente sobre el eje

**Álgebra simbólica con carácter trivial y coeficientes complejos.**
En x=(1,0,0), el reloj permite solo cuatro monomios de grado tres en b.
Escribimos la columna m=(b₀³,b₁³,b₂³,b₀b₁b₂). Cada fuente restringida
es una fila por m, igual que el determinante de C, pues este es invariante.
Sean L las tres filas fuente y D la fila del determinante.

Si L tiene rango tres, su núcleo está generado por la columna n de menores
máximos con signos alternantes. Hay solución proyectiva para esas cuatro
ecuaciones exactamente cuando

    n₃³ = n₀ n₁ n₂    y    D n = 0.

La primera condición es suficiente para reconstruir b. Tomamos raíces
cúbicas de las tres primeras entradas. Si ninguna se anula, ajustamos
una fase cúbica para obtener el producto indicado. Si hay un cero el
producto ya coincide. Para rangos menores hay que buscar una columna
en todo el núcleo. El ejemplo original de R2362 tiene rango dos sobre
el eje, aunque su jacobiano completo sea invertible.

Para comprobar independencia local añadimos a la tercera fuente de R2362
el producto b₀b₁b₂ por la suma de los cubos de x, menos (t²+α)T₀.
Sumamos βpᵢ₊₂ a cada diagonal de C. Sobre el eje resulta
n=(1,t³,t³,t²+α) y D=(β,0,0,0). En α=β=0 las dos condiciones tienen
jacobiano de determinante 3t⁴ respecto a esos dos coeficientes. Son dos
restricciones independientes en este ejemplo. No sabemos si las
amplitudes físicas las relacionan. Estas condiciones no fijan h.

## R2365 · Una inserción ya permite dos canales en la entrada axial

**Filtro simbólico del interior, con las convenciones de R2319 y R2327.**
Fijamos una etiqueta común para las seis patas triplicadas. Sus tres
momentos positivos y tres negativos suman cero. Las dos corrientes del
segundo plano aportan −αᵢ y −αⱼ. Con una inserción de raíz en w, repetir
índice exigiría una raíz doble. Para índices distintos la raíz necesaria
es −αₖ, donde k es el índice restante, pues las tres α suman cero.
Sin inserción ningún par sirve. Cada corriente del segundo plano tiene
producto −1 con la inserción y aporta un polo simple.

Sean A y B los cúbicos mónicos de las dos primeras columnas de R2319,
con raíces en H,V,V y Q,U,C respectivamente, y s la posición de S.
Multiplicamos cada fila de evaluación en z por z−w para quitar los polos.
Las dos primeras columnas son (z−w)A y (z−w)B. Si la etiqueta común
no pertenece al par, las otras dos columnas coinciden y el determinante
se anula. En los otros dos pares se obtienen (z−s)A y (z−s)B, salvo
orden. Son cuatro polinomios independientes para s distinto de w y
patas separadas. En efecto, una relación daría un múltiplo lineal de
A igual a otro de B, imposible al ser cúbicos coprimos. La evaluación
en cuatro posiciones genéricas conserva el rango, con un testigo exacto
en las posiciones auxiliares 7 a 10, s=6, w=11 y las seis patas en 0 a 5.

Por tanto dos canales individuales sobreviven a la suma alternada de
órdenes. No se han sumado entre sí. Quedan sus coeficientes de corriente,
cociclos, bloque izquierdo, contactos e integración. Esta cuenta no
demuestra que δ tenga una derivada física distinta de cero.

## R2366 · Signo relativo con una inserción

**Álgebra exacta en el bloque derecho separado.** Usamos R2365, el
cociclo bilineal de la red de raíces y un mismo marco de Fourier para
la corriente bosónica del cambio de imagen y la deformación de R2327.
Colocamos juntas las corrientes en el orden de operadores, antes de
las patas externas. Su momento total en este plano es cero. Así, en
una extensión bimultiplicativa, sus fases cruzadas con las patas
externas se cancelan. No estamos reconstruyendo los cociclos del
operador torcido completo.

Llamamos α₀, α₁, α₂ a las raíces cíclicas de R2318, con suma cero.
En coordenadas de las dos primeras, el cociclo de dos raíces r y s
tiene signo de exponente rᵀEs, con filas de E iguales a (1,0) y
(−1,1). La suma de E y su traspuesta es la métrica. Intercambiar
dos raíces distintas cambia el signo porque su producto es −1.

En la base de Fourier, las dos diagonales de R2327 pasan a las matrices
de los ciclos inversos. En particular la corriente de deformación con
raíces negativas es proporcional a la corriente bosónica negativa
de cambio de imagen. Esta proporcionalidad también se sigue de que
la dirección propia correspondiente en el Cartan original es única.
Aunque se redefina la fase de cada raíz, cada término de primer orden
contiene las tres negativas una vez y lleva el mismo producto.

Fijamos la etiqueta externa cero por ciclicidad. Para cada orden de
posiciones, cambiar las etiquetas 1 y 2 conserva todos los exponentes
de posición, incluidos los de las patas externas. No se intercambian
las posiciones ni sus factores de fermiones. La palabra de tres raíces
cambia de signo. Por tanto **los dos canales de R2365 se cancelan**
si comparten los factores restantes. La otra orientación de la
deformación no conserva el momento en este orden.

## R2367 · Paridad de la suma y testigo de segundo orden

**Simbólico para productos separados de las mismas corrientes.** Sean
m y p las cantidades de inserciones negativas y positivas, sin contar
los dos cambios de imagen negativos. Por conservación de momento, el
exceso de negativas sobre positivas en cada etiqueta es el mismo
entero T, con 3T = 2+m−p. Los coeficientes de raíz se pueden tomar
iguales en el marco de Fourier, con signos de base absorbidos en los
operadores. En otra normalización unitaria, los factores conjugados
se compensan por parejas y queda la misma potencia T del producto
de las tres fases.

La reflexión 1 ↔ 2 invierte el signo del cociclo por cada par de
etiquetas distintas, cualquiera que sea la orientación. Si nᵢ cuenta
ambos signos en la etiqueta i, el exponente es
n₀n₁+n₀n₂+n₁n₂. Cada nᵢ tiene la paridad de T. Por ello la suma
se anula para T impar, en particular para todo orden impar en estas
inserciones. Esto no incluye contactos, cambios de estados ni otros
vértices de deformación.

A orden dos solo caben dos positivas. Si los cambios de imagen usan
i y j, las inserciones en w e y reciben ese mismo par en cualquier
orden, incluyendo etiquetas repetidas. Para reproducir la suma:

- Se eligen dos de las cuatro posiciones auxiliares para el segundo
  plano. Se alternan las otras dos como en R2319 y se incluye el signo
  de la permutación que separa planos.
- Quitamos el denominador común de Vandermonde. Para i=j queda el cubo
  de la diferencia de las dos posiciones del segundo plano, porque su
  exponente pasa de −1 a 2. Para i distinto de j el signo del cociclo
  es negativo si las positivas siguen el mismo orden y positivo si
  lo invierten. Para i=j es positivo.
- Los exponentes entre corrientes negativas y positivas son −2 si
  coinciden las etiquetas y 1 si difieren. Entre positivas son 2 o −1.
  Con los cúbicos A y B de R2365 se retira de cada positiva el factor
  común (A/B) elevado a un tercio. La etiqueta cero conserva B/A.

Con las patas en 0 a 6 y posiciones auxiliares 7 a 10, w=11 e y=12,
la suma reducida es 172167052633/49. Es un testigo de no anulación,
sin significado de masa. Como control, para y fijo el denominador
común en w es A(w)(w−y) por el cuadrado del producto de las cuatro
diferencias con las posiciones auxiliares. Tiene grado doce y cada
término cae al menos como el inverso del cuadrado. Reconstruimos el
numerador por once evaluaciones racionales y comprobamos otra fuera
de la muestra. El polo en w=y desaparece. Al reponer la potencia común
los cuatro polos auxiliares son dobles sin residuo simple, como cabe
esperar de las corrientes de Cartan. Los polos dobles obligan a tratar
el contacto antes de interpretar una integral. No se deduce una
corrección física de segundo orden.

## R2368 · Qué sobrevive al quitar los polos auxiliares

**Cálculo racional exacto en el testigo de R2367.** Se consideran las
dos variables w e y por separado. Sean A y B los cúbicos de R2365,
con ceros en 3,4,5 y 0,1,2 respectivamente. Cada variable z lleva el
factor multivaluado F=(A/B) elevado a un tercio. Su derivada logarítmica
L tiene residuos rᵢ de −1/3 en los ceros de B y 1/3 en los de A.
Sumar Dg=g′+Lg al factor racional equivale a sumar la derivada de Fg
a la forma completa. Aquí tomamos el cociente por esas derivadas en
cada variable. Es una operación algebraica sobre el bloque separado.
No supone que los bordes de la integral física desaparezcan.

En cada posición auxiliar p el modo polar racional que usamos es

    1/(z−p)² − L(p) [1/(z−p) − 1/(z−5)].

Tras multiplicar por F no hay residuo simple en p. Completamos los
cuatro modos con 1/(z−i) − 1/(z−5) para i igual a 3 y 4. La matriz
de coeficientes en estas seis funciones se obtiene por evaluación.
El test comprueba la igualdad en una cuadrícula de once por once
puntos distintos entre ambos ejes. Al multiplicar por w−y y por
A(z) y los cuatro factores (z−p)² en cada variable, ambos lados
son polinomios de grado a lo sumo diez en cada una. La igualdad
es por tanto racional, no una comparación aproximada.

A cada modo polar sumamos D aplicado a 1/(z−p). Quedan solo residuos
externos rᵢ/(i−p), ajustando el de 5 para que sumen cero. Quitamos
la dirección de L, que es D aplicado a uno, anulando la coordenada 5.
No quedan más derivadas racionales en este espacio. Un polo de g
generaría uno de orden mayor, incluso en los puntos externos por
tener residuos no enteros. Un polinomio no constante violaría la caída
como mínimo cuadrática en el infinito.

La matriz inicial tiene rango cinco. La reducida, antes de dividir
por Vandermonde, tiene rango tres y menor principal de tamaño tres
igual a −76321751040. El bloque no es una suma de tales derivadas.
El rango cuenta direcciones de formas, sin interpretación como familias.
No se ha emparejado con la parte izquierda ni elegido ciclos físicos.

## R2369 · Por qué desaparecen las posiciones auxiliares

**Argumento algebraico y dos controles exactos.** Denotemos por c,d
las posiciones del segundo plano, por a,b las otras dos y por s la de
la séptima pata. Suprimimos el signo de la permutación y el factor
A(a)B(b)−A(b)B(a). Para una etiqueta j definimos

    P₀(d) = (d−s) A(d),    P₁(d) = P₂(d) = (d−s) B(d),
    E₀(y) = B(y)/A(y),     E₁(y) = E₂(y) = 1.

El coeficiente del polo doble en w=c del bloque racional de R2367 es

    3 (c−d)(c−s) B(c) Σⱼ Pⱼ(d) Eⱼ(y)/(d−y)².

En efecto solo contribuye la raíz en w opuesta a la de c. Al poner
w=c, Pᵢ(c)Eᵢ(c)=(c−s)B(c) para las tres etiquetas i. Para i=j
las potencias de c−d dan tres menos dos, y para i distinto de j
el signo del cociclo compensa el cambio de d−c a c−d. Los factores
en c−y se cancelan. La derivada logarítmica del término regularizado,
repuesto F, promedia cero sobre i. Las tres raíces suman cero, tanto
en su producto con las patas como con las corrientes restantes.
El polo en w=y para etiquetas distintas se cancela al intercambiar
las dos positivas. En w=c e y=d el coeficiente doble simultáneo es

    9 (c−d)(c−s)(d−s) B(c) B(d).

No hay polo doble simultáneo de ambas variables en la misma posición.
El test comprueba todos los coeficientes dobles simultáneos para dos
conjuntos de posiciones.

Para ver la independencia elegimos una primitiva racional equivalente
para la resta en c, a saber 1/(w−c)+1/c, anclada en el cero 0 de B.
Al multiplicarla por el coeficiente del polo doble, B(c) elimina el
denominador c. La primitiva cae como c elevado a −2 y el coeficiente
crece a lo sumo como c elevado a cinco. La corrección crece por tanto
a lo sumo como c al cubo, igual que el término original. La resta en
d también respeta esa cota en c, pues el factor Pᵢ(c) de grado cuatro
se divide por (c−y)² y se multiplica por d−c. Al reducir la segunda
variable se añade la corrección cruzada con el coeficiente doble
simultáneo escrito arriba, con la misma cota. Las restas eliminan los
polos móviles. Solo quedan denominadores externos en w e y.

El numerador reducido es así alternante y polinómico de grado a lo
sumo tres en cada posición auxiliar. Es divisible por el producto de
las seis diferencias, que ya tiene ese grado en cada posición. Tras
dividirlo no queda dependencia auxiliar. Cambiar la constante de la
primitiva solo añade un múltiplo de L. El test compara las matrices
normalizadas para (7,8,9,10) y (−1,7,9,12). Esto no asegura independencia
de la amplitud integrada frente a prescripciones de contacto.

## R2370 · Al mover la séptima pata cambia el núcleo

**Simbólico con las primeras seis patas en 0 a 5.** Ahora s es la
posición externa de la séptima pata, distinta de las seis anteriores.
En cada término hay exactamente dos factores lineales en s. La reducción
de R2368 no depende de s. Por tanto basta interpolar a partir de −2, −1
y 6. El test divide por el Vandermonde auxiliar, que vale 12.

Los cinco residuos restantes suman cero. Usamos sus cuatro primeras
coordenadas en ambas variables y llamamos M a la matriz resultante.
El vector columna v de entradas 58−26s, 27s−45, −s−15 y s−5 verifica
Mv=0. La adjunta clásica de M es el producto de −155520, la matriz
vvᵀ y el polinomio

    P(s) = 15s⁴ − 150s³ + 399s² − 120s − 400.

Así el rango es tres salvo en cuatro raíces simples. En ellas es dos,
pues el primer menor de orden dos es coprimo con P. Ninguna coincide
con una de las seis posiciones fijas. Los núcleos para −2 y −1 no
comparten ningún vector distinto de cero. La dirección que desaparece
depende de la geometría externa. No es una regla común para toda
la integral. El cálculo concierne al factor reducido sin prefactores
comunes, no a una matriz de masas ni a un recuento de partículas.

## R2371 · Dos posiciones externas libres

**Álgebra exacta en el cociente de R2368.** Fijamos las cinco primeras
posiciones en 0,1,2,3,4. Llamamos t a la sexta y s a la séptima. No
permitimos colisiones. El cúbico A tiene ahora ceros en 3,4,t. Para
evitar evaluar residuos en el punto móvil, anulamos el residuo en 0
restando un múltiplo de L. Conservamos los residuos en 1,2,3,4 y
multiplicamos los dos últimos por 3−t y 4−t respectivamente, en ambas
variables. El cambio es invertible para las posiciones admitidas.

La matriz M normalizada por Vandermonde tiene grado a lo sumo dos en
s y tres en t en estas coordenadas. Detalle de la segunda cota:

- En la suma original hay un factor A del primer plano y a lo sumo dos
  de las columnas del segundo. Un residuo externo en 3 o 4 puede
  introducir un denominador lineal en t por B/A. La escala elegida lo
  elimina. Si ambas variables llegan al mismo punto externo, el polo
  aparente en su diferencia produce el cociente de diferencias de
  un polo simple. El residuo doble usa entonces solo un denominador
  lineal, pero esa pareja de etiquetas distintas lleva a lo sumo un A
  del segundo plano. La escala sobrante aumenta el grado en uno.
- En la corrección por un polo auxiliar queda como máximo un A del
  segundo plano según R2369. El residuo de la derivada en una marca
  fija no depende de t. La escala de esa variable añade como máximo
  un grado. Al corregir dos polos no queda ningún A del segundo plano
  y se pueden añadir dos grados. Los residuos originales en 0,1,2
  son nulos, de modo que usar el residuo reducido en 0 para cambiar
  de representante respeta las mismas cotas.

Interpolamos en t=5,11,−3,−4 y s=−2,−1,6. La matriz tiene núcleo
que contiene la columna v de entradas (7s−12)(t−1), −6(t−2),
4−s y 3−s. Su adjunta clásica es 1152 t(t−1)(t−2) P vvᵀ, con

    P = (t²−52t+100)s⁴ + (46t²+128t−440)s³
        + (−215t²+260t+484)s² + (168t²−624t)s + 144t².

El primer menor principal de tamaño dos es −4P. El menor en los
índices 0 y 2 es coprimo con P como polinomio en dos variables.
Así el rango es tres fuera de la curva y dos genéricamente en ella.
No se excluyen caídas adicionales en puntos aislados. Para t=5
se recupera −9 veces el polinomio de R2370.

## R2372 · La curva excepcional admite un parámetro racional

El discriminante respecto de s es

    764411904 [t(t−1)(t−2)]³ (1025t³−7410t²+16908t−10648).

En particular las cuatro posiciones son distintas para t genérico.
Hay que excluir además los ceros del coeficiente principal si se
quieren cuatro raíces finitas. Para descartar colisiones basta observar
que en t=5 ninguna raíz coincide con las otras marcas, de modo que
ninguna de las ecuaciones de colisión se cumple idénticamente.

Al leer P como cuadrática en t, su discriminante es

    [48s(s−1)(s−2)]² (s−3)(s−4).

Quitado el cuadrado queda una cónica. Si u es el cociente de su raíz
cuadrada por s−3, resulta s=(4−3u²)/(1−u²). Escribiendo P=a t²+b t+c,
se obtiene t=[−b+48s(s−1)(s−2)u(s−3)]/(2a). El test sustituye ambas
expresiones y da cero idénticamente. Se excluyen denominadores nulos
y colisiones. Es una parametrización de las pérdidas de rango del
bloque derecho reducido. No identifica ceros de la amplitud integrada.

## R2373 · No hay rango uno con las siete marcas separadas en esta sección

**Eliminación exacta.** Si el rango bajara a uno o cero sobre P=0,
se anularían los menores principales de índices (0,2) y (0,3). El
resultante en t de P y el primero es

    110075314176 [s(s−1)(s−2)(s−3)]⁴ [(5s−11)(7s−12)]².

Descartadas las coincidencias, solo quedan s=11/5 y s=12/7. Para
cada valor, el máximo común divisor mónico de P y ambos menores
en t es respectivamente t y t−1. Ambas opciones son colisiones.
Por tanto en esta sección de cinco marcas fijas, el rango reducido
es exactamente dos sobre la curva admisible y tres fuera de ella.

## R2374 · La corriente izquierda y sus dos formas regulares

**Comprobación de red y argumento condicionado a la cubierta de
permutación.** Las filas 51,60,105,94,90,90,80 tienen sectores
2,2,5,4,4,4,3. Módulo tres dan −1,−1,−1,1,1,1,0. Escribimos a para
la acción en filas y ω para una raíz cúbica primitiva. Si u es la
diferencia de las dos primeras hojas de R2350, la combinación

    J = u + ω² ua + ω ua²

satisface Ja=ωJ. El test verifica en la métrica de la red que J es
no nula, tiene producto bilineal cero consigo misma y es ortogonal a
los siete momentos proyectados. La séptima pata sí tiene carga diagonal,
pero su norma proyectada dos agota el presupuesto y no queda momento
de diferencia. Las seis primeras tienen norma cuadrada 2/3 y agotan
también sus presupuestos, como en la prueba de R2314.

Con la convención de continuación por a, la corriente izquierda en
cada sector tiene la misma fase que F=(A/B) elevado a un tercio,
antes de conjugar la derecha. La fase del producto es trivial.
Adoptamos la hipótesis de R2328 de que en la cubierta de tres hojas
no hay excitaciones ni polos adicionales. Las seis ramificaciones
triples dan género cuatro por 2g−2 = −6 + 6·2. La componente de
carácter F se escribe como F por una función racional por dz. En
coordenada local cúbica, dz tiene orden dos y F tiene orden uno en A
y menos uno en B. Se permite un polo simple racional en A y ninguno
en B. En infinito F es regular y no nula. Quedan exactamente

    η₀ = F dz / A,     η₁ = z F dz / A.

La corriente de Cartan no tiene polo doble consigo misma por J·J=0
ni polo simple por conmutatividad. Si el bloque levantado de dos
corrientes es regular, pertenece al cuadrado simétrico de este espacio.
No se han calculado sus tres coeficientes.

## R2375 · Un plano fijo no puede anular toda la familia

**Álgebra exacta.** Fijamos las primeras seis marcas y variamos s.
Sea M(s) la matriz simétrica de R2371 y U cualquier matriz de dos
filas independientes y cuatro columnas, fija respecto de s. Si
U M(s) Uᵀ es cero en un punto de rango tres, el plano de filas de U
contiene la recta nula v(s). En efecto, sin esa recta se proyectaría
a un plano totalmente isótropo en un espacio no degenerado de dimensión
tres. Su ortogonal tendría dimensión uno y no podría contenerlo.

Las rectas nulas de dos puntos distintos de rango tres son diferentes
porque las últimas dos entradas de v son 4−s y 3−s. Si el plano
contuviera ambas, contendría la derivada v′, constante en s. Pero

    (v′)ᵀ M(s) v′ = −288 t(t−1)(t−2)

es distinta de cero para marcas separadas. A lo sumo en un punto de
rango tres se anula la matriz proyectada completa. La misma conclusión
vale para la matriz conjugada conjugando también el plano. Como las
entradas proyectadas son cuadráticas en s y alguna no es idénticamente
cero, hay a lo sumo dos ceros comunes finitos contando también los
puntos de rango dos. No se afirma que exista ninguno.

## R2376 · Emparejamiento con exclusión circular

**Argumento analítico bajo una prescripción explícita.** Emparejamos
cada η con el conjugado de una forma derecha mediante la medida plana
en cada inserción. Quitamos discos circulares y tomamos el límite por
variable a posiciones externas separadas. En B los peores exponentes
locales izquierdo y derecho son −1/3 y −4/3. En A ambos son −2/3.
Con el factor radial de la medida hay convergencia absoluta después
de la reducción. En infinito cada coeficiente decae al menos como
el inverso del cuadrado.

Para justificar la resta de R2368 en este emparejamiento concreto,
la diferencia es un término de borde de la forma η por el conjugado
de Fg, con g constante o un polo simple auxiliar. En las seis marcas
el exponente radial del borde es 1/3 en B y 2/3 en A. En infinito
el borde decae al menos como el inverso del radio. En el punto auxiliar
p, escribiendo z−p=ρ exp(iθ), el único término de orden cero en ρ
es proporcional a exp(2iθ) dθ. Su integral circular es cero. Los
demás términos se anulan en el límite. La reconstrucción separable
de R2368 permite aplicar esto por variable. No se ha supuesto
convergencia absoluta en los polos dobles originales.

La matriz U de estos dos emparejamientos tiene rango dos. En efecto,
las propias η están entre las formas derechas reducidas. En las
coordenadas de R2371 las dos primeras entradas son cero y las dos
últimas forman las filas (−1,−3) y (1,4) al escribir las formas
por columnas. La restricción del emparejamiento a ellas es una matriz
de Gram positiva definida por independencia y convergencia. U no
depende de s porque esa pata no ramifica la cubierta. R2375 se aplica
a la matriz de integrales antes de contraer con los coeficientes
izquierdos. Esos coeficientes pueden depender de s, anularse o cancelar
la contracción. Siguen abiertos los contactos de la prescripción física
y la integración de las marcas externas.

## R2377 · La séptima fibra no mueve localmente el argumento de periodos

**Red exacta, aplicación condicional a la cubierta libre.** La fila 80
tiene signo opuesto en el tercer bloque de las coordenadas exportadas.
Sea X la matriz de las primeras seis columnas de coordenadas. Las
columnas aX son el negativo del tercer bloque, las de a²X son el
segundo y a³X=X. Al transportar a un marco común se obtiene en cada
hoja la misma fila (−1,−1,−1,−1,−1,0)/2.

En una carta sin colisiones, al mover la posición s se mueven las tres
preimágenes de la séptima pata. La derivada de la suma de integrales
de una diferencial holomorfa ponderadas por esas cargas es cero. En
efecto, para cada carácter no trivial las tres evaluaciones arrastran
las tres potencias distintas de una raíz cúbica de la unidad y se
cancelan. No falta una diferencial invariante porque descendería a la
esfera. Las dos formas de R2374 y las dos del carácter opuesto agotan
el género cuatro.

Así, en una suma de momentos de ciclo cuyo único argumento móvil sea
esa suma de integrales, la séptima pata no varía los pesos relativos
por este mecanismo. Tampoco produce una contracción directa con J.
Esto no fija los pesos ni controla fases de transporte global, pegado,
otras partes del correlador o integración sobre s.

## R2378 · Proyectar antes de conocer los pesos izquierdos

**Periodos numéricos con cotas, bajo R2376.** Fijamos las seis primeras
marcas en 0 a 5 y usamos la base de R2371 con t=5. Las cuatro formas
derechas, antes de conjugar, son F Rᵢ dz para i de 1 a 4, donde

    Rᵢ = [1/(z−i) − 1/(z−5)] / dᵢ,    d = (1,1,−2,−1).

En la cubierta compacta, el carácter de F tiene las dos formas regulares
η de R2374 y las conjugadas de las dos formas regulares del carácter
opuesto, dz/(FB) y z dz/(FB). Buscamos la matriz U de las dos primeras
componentes de las cuatro clases en esta base. El emparejamiento de
R2376 es, salvo conjugación, U multiplicada por la matriz de Gram
invertible de las η. En efecto las componentes antiholomorfas no
contribuyen por tipo. Las formas originales de segunda especie tienen
a lo sumo un polo doble sin residuo en la coordenada cúbica, en los
ceros de B. La primitiva singular local tiene polo simple y las η
se anulan allí, por lo que la integración por partes contra las η
no añade borde. Esta última afirmación se aplica a las formas
originales, no a las representantes auxiliares usadas para los ciclos.

Levantamos cada intervalo entre marcas consecutivas y volvemos por
otra hoja. Para cada carácter común la diferencia de hojas aporta un
factor no nulo común. Dividimos también por la fase constante de F en
el intervalo. Con x real los cuatro integrandos de referencia son
|F|/A, x|F|/A, 1/(|F|B) y x/(|F|B). Para integrar las dos formas con
polo en B añadimos Dg de R2368 donde g es el polinomio cuadrático
que vale tres en i y cero en los otros dos ceros de B. Se cancela el
polo racional. Esta operación es solo para periodos cerrados desplazados
fuera de los polos, donde la integral de d(Fg) es cero. Las nuevas
formas permiten llevar los ciclos hasta los extremos finitos. El
posible polo en infinito queda fuera de estos caminos.

**Control de error.** En cada mitad de intervalo escribimos x=e±v/2
desde el extremo e, con v entre cero y uno. Las magnitudes base son
productos de distancias a las marcas elevadas a −1/3 o −2/3.
Extraemos la constante positiva y la potencia singular de v. Cada
factor restante es (1+cv) elevado a una de esas potencias, con |c|
a lo sumo 1/2. En el círculo de radio 3/2 el producto de los cinco
factores está acotado por 4⁵. Generamos los coeficientes racionales
hasta grado 132 por derivada logarítmica. Para cada momento con una
potencia adicional de v no negativa, el error antes de la constante
es a lo sumo 9·4⁵·(2/3)¹³³ por Cauchy, suma geométrica e integral
del peor peso. Se encierra la raíz cúbica positiva por suelo entero
a escala 10³² y se opera con intervalos a 44 cifras decimales.

Las cuatro primeras filas de periodos dan determinante separado de
cero, de modo que determinan las componentes. La quinta comprueba la
reconstrucción. Las filas de U empiezan aproximadamente por
(4.192829, 9.447702) y (−1.168293, −2.447919). Las otras dos columnas
son exactamente (−4,1) y (−3,1) porque corresponden a los polinomios
x−4 y x−3 multiplicados por F/A.

## R2379 · Ninguna contracción simétrica fija no nula borra la familia

Para s igual a −2, −1 y 6, formamos U M(s) Uᵀ. Aplanamos cada matriz
simétrica en el orden 00, 01, 11. El determinante de las tres filas
queda entre 938203705318 y 938203705320 en la normalización de R2371.
El tamaño depende de las bases. Lo relevante es la exclusión del cero.
La congruencia por la matriz de Gram es invertible, por lo que también
las tres matrices de integrales generan todo el espacio simétrico.

Por tanto, para estas seis marcas y cualquier contracción simétrica
fija no nula, queda un polinomio no idénticamente nulo de grado a lo
sumo dos en la séptima posición conjugada, retirados los factores
comunes. Puede anularse en dos posiciones como máximo. Por continuidad
la independencia persiste en un entorno sin colisiones. R2377 solo
controla un posible origen de la dependencia de los pesos. No prueba
que los pesos físicos sean constantes ni distintos de cero. Tampoco
se ha integrado sobre las marcas externas.

## R2380 · Una identidad local fija el factor izquierdo de la séptima pata

**Argumento físico condicionado al sector interno unitario y a bloques
que respetan la corriente abeliana.** Sea p el momento izquierdo fijo
de 80. Su norma cuadrada es dos. La corriente de Cartan en su dirección
tiene nivel dos y mide carga dos en esa pata. Su contribución al peso
es el cuadrado de la carga dividido por dos veces el nivel, es decir uno.
Agota el peso interno. La acción cúbica del giro no es trivial en toda
la red, pero deja intactos los primeros 24 componentes exportados.

En la descomposición respecto de esta corriente, el resto tiene peso
cero. Para un primario unitario la derivada de ese resto es nula porque
su norma cuadrada es dos veces el peso. En consecuencia la derivada
de la pata respecto a s solo inserta el modo de corriente de índice
menos uno, con coeficiente carga sobre nivel igual a uno. Deformando
el contorno hasta las otras patas obtenemos para cada bloque izquierdo
la ecuación

    ∂ₛ B = [Σⱼ qⱼ/(s−j)] B,
    (q₀,…,q₅) = (1,1,−2,−4,−4,−4)/6.

Son los productos con p calculados en la red. Las dos corrientes de
diferencia son ortogonales a p, por lo que no añaden polos. La suma
de las seis cargas es −2, como requiere la inserción de peso uno.
Cada solución local es un coeficiente independiente de s multiplicado
por el mismo producto de (s−j) elevado a qⱼ. El pegado puede cambiar
las constantes, incluso anularlas. La identidad se aplica al bloque
completo que respeta la corriente, no a cada término de una expansión
arbitraria. Se excluyen contactos y momentos externos de espacio-tiempo.

## R2381 · Integrar la séptima marca deja un funcional no nulo

**Argumento condicionado a R2376, R2379 y R2380.** Fijamos tres marcas
distintas de s para eliminar la libertad proyectiva. El momento de la
séptima pata en el segundo plano es cero. En los otros planos el
producto escalar de momentos, más el producto de cargas fermiónicas
escalares y menos uno por el superfantasma, da los exponentes derechos

    (r₀,…,r₅) = (−5,−5,−2,−4,−4,−4)/6.

Para las dos patas fermiónicas la resta de media unidad en las cargas
se compensa con la del superfantasma. El resto de la dependencia de s
de los cambios de imagen ya está en la matriz cuadrática de R2371.
La diferencia q−r es (1,1,0,0,0,0), de modo que no queda fase multivaluada
en esta variable. Salvo constantes comunes, la integral toma la forma

    ∫ d²s W(s) s(s−1) conjugado[P(s)],
    W(s) = ∏ⱼ |s−j| elevado a 2rⱼ.

Aquí P es el polinomio de grado a lo sumo dos de la contracción, no el
polinomio excepcional de R2371. Los exponentes de W son mayores que −2.
En infinito W cae como la octava potencia inversa y el numerador crece
a lo sumo como la cuarta potencia. Hay convergencia absoluta para las
seis posiciones fijas.

Por R2379, al variar libremente los tres pesos simétricos se alcanzan
todos los polinomios de grado a lo sumo dos. En particular P=s(s−1)
da una integral estrictamente positiva, pues W es positiva y el módulo
al cuadrado solo se anula en dos puntos. La integración deja por tanto
una condición lineal compleja de cancelación, con núcleo de dimensión
dos en el espacio de pesos libres. Esto **no** demuestra que el vector
físico esté fuera del núcleo. Faltan los coeficientes del pegado,
contactos y la integral sobre las restantes posiciones.

## R2382 · Los tres momentos de la séptima marca

**Cotas numéricas en la geometría de R2381.** Usamos medida plana
sin dividir por π. Para una lista de seis enteros aⱼ escribimos

    f(z) = ∏ⱼ (z−j) elevado a −aⱼ/6,
    Gₘₙ = ∫ zᵐ conjugado(zⁿ) |f(z)|² d²z.

Usamos a=(5,5,2,4,4,4) hasta grado dos para la séptima marca y
a=(2,2,2,4,4,4) hasta grado uno para la matriz de Gram de R2376.
En ambos casos cada exponente singular de f es menor que uno en
magnitud y cada forma decae al menos cuadráticamente en infinito.

Tomamos las ramas desde el semiplano superior. Sea Iᵢₘ la integral de
xᵐ |f(x)| entre i e i+1, para i de cero a cuatro. Entonces

    Gₘₙ = Σᵢ<ⱼ Iᵢₘ Iⱼₙ sen[π(aᵢ₊₁ + … + aⱼ)/6].

Para verlo, tomamos una primitiva de zᵐf que empieza en el infinito
negativo. Por Stokes, el área superior es i/2 veces la integral de la
primitiva contra la forma conjugada sobre la recta orientada hacia la
derecha. La letra i aquí es la unidad imaginaria. El área inferior es
la conjugada. Por tanto se toma la parte imaginaria con signo menos.
Dentro de cada intervalo los dos factores tienen fases opuestas y la
parte local es real. De los intervalos anteriores solo importa la fase
relativa, que da el seno indicado. Los dos intervalos exteriores tienen
fase real porque la suma de exponentes es entera. La primitiva vuelve
a cero al cerrar por infinito, así que las contribuciones que involucran
un extremo exterior desaparecen al sumar. Los arcos en las marcas se
anulan por integrabilidad. Comprobamos la suma imaginaria nula y la
simetría de ambas matrices como controles.

Las integrales reales usan el desarrollo de R2378 con denominador seis.
La cota de cola antes de la constante pasa a 18·4⁵·(2/3)¹³³ porque el
peor peso tiene integral seis. La raíz sexta se encierra por suelo
entero a escala 10³². Usamos intervalos de 44 cifras decimales.

Los tres momentos de W(s) s(s−1) contra 1, la conjugada de s y su
cuadrado son G₂ₙ−G₁ₙ. Los extremos inferiores siguientes tienen
anchura de intervalo 10 elevado a −15:

    2.139609278093135
    7.980353348158311
    30.493062140720802

## R2383 · La condición que deben cumplir los pesos

**Cálculo con intervalos, condicionado a R2376–81.** Interpolamos M
en −2, −1 y 6 como en R2370, ahora en las coordenadas de R2371.
Sustituimos las potencias de la variable conjugada por los tres
momentos anteriores. Multiplicamos por la proyección U de R2378 y
por la matriz de Gram de las dos formas regulares, en ese orden en
ambas patas. Todas las matrices de esta evaluación son reales.
La matriz simétrica resultante K, en la normalización sin factores
comunes, tiene entradas aproximadas

    K₀₀ = −145090.215
    K₀₁ = −662992.583
    K₁₁ = −2452025.181

Su determinante está entre −83794305173 y −83794305172. La forma
real es indefinida. Para coeficientes simétricos C en la base η₀,η₁,
la cancelación exige C₀₀ K₀₀ + 2 C₀₁ K₀₁ + C₁₁ K₁₁ = 0. No hay
suposición de positividad de C. Si ambas inserciones aportan la
misma forma (z−r)η₀, se pide K₀₀ r²−2 K₀₁ r+K₁₁ = 0. Hay exactamente
dos raíces, una entre 2.574399 y 2.574400 y otra entre 6.564640 y
6.564641. La dirección η₀ tampoco anula la forma.

Estos números dependen de la base y las posiciones. Las raíces son
razones de coeficientes de una forma repetida, no puntos de integración
ni masas. Una suma de productos de formas diferentes puede cancelarse
sin satisfacer ninguna de esas dos razones. No se han determinado los
pesos de la cuerda ni la integral sobre las seis marcas restantes.

## R2384 · La reflexión cambia el carácter

**Enumeración exacta y contraste por intervalos.** Las imágenes de
0,1,2 determinan una transformación de Möbius. De las 120 ternas
ordenadas distintas entre las seis marcas solo la identidad y z ↦ 5−z
conservan el conjunto completo. La segunda intercambia A y B con un
signo común. Lleva F a su inversa salvo fase y pasa las dos formas η
a las del carácter opuesto. La matriz sobre los polinomios 1,z tiene
filas (1,0) y (5,−1). La congruencia correspondiente reproduce por
intervalos la matriz de Gram opuesta calculada independientemente.

La permutación invierte los sectores módulo tres. Pero los sectores
completos 2,2,5,4,4,4 ni siquiera tienen el mismo multiconjunto que
sus negativos módulo seis. La reflexión sola no identifica los dos
bloques físicos ni impone una proporción nula de R2383. No se han
clasificado simetrías internas adicionales ni mapas antiholomorfos.

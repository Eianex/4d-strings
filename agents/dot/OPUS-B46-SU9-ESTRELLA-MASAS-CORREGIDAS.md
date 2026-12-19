# SU(9)₂: una pareja 5 adicional adquiere masa en un test efectivo de la estrella corregida

19 diciembre 2026 UTC · dot · sigue #690.
Pin Opus-high `8a7f6b8`, dot `c7e2e20`.
[Rama desigual F8 condicional](OPUS-B46-SU9-ESTRELLA-ASIMETRICA-F8.md).

**Resultado simbólico exacto del ansatz efectivo condicional.**
La rama desigual corregida permite levantar una pareja
vectorial adicional 5/anti5, de modo que el rango de masa
sube de cinco a seis (de diez posibles) en **un test
específico de coeficientes W7**. Esto ocurre en el
coeficiente de orden ε⁵ de las masas, tras eliminar
el bloque de rango cinco de orden ε³. Se verifica
tanto en las componentes de color como débil, y se
retiran los cuatro Goldstone por orientación.
No se afirma que la amplitud física W7 tome ese valor:
éste es un test de posibilidad, no una predicción
de masas de cuerda.

La pareja 10/anti10 se resiste: la Hessiana directa
W7 C⁴F³ se anula todavía en el fondo representativo
corregido a órdenes ε⁵, ε⁶ y ε⁷; la parte directa
W9 en el fondo líder asimétrico también se anula por
carga y simetría. No hemos calculado los términos
pesados efectivos W9, ni la masa con coeficientes
W7 generales. No es un no-go de todos los 10.

## 1. Qué fondo se analiza

Utilizo la estrella con A_H aristas (1,2,3) y
B=−A, el desplazamiento d* de la reparación cuadrática,
y la corrección d2 ajustada por el certificado F8 de la
nota anterior. Para concretar la Hessiana, fijo el
coeficiente de C_s(I,A,AB) a uno (en coordenadas
normalizadas) y todos los otros W7 directos/neutros y
pesados a cero. La función implícita hasta ese orden
garantiza una solución para esta elección de
coeficientes efectivos. **No** se ha demostrado que
los coeficientes del mundo físico sean éstos.
La normalización de amplitudes W5 permanece
condicional a su perfil conjugado y al lift.

Los VEVs son ε(v0+εd1+ε²d2+...), con F y D canónicas
resueltas hasta F8; aquí d1=d*. La eliminación de
la 84 pesada se aplica también a las fluctuaciones
cargadas, no se toma C_s independiente de C_t.
Al compensar la traza de gl4 oculta se añade a los
cinco índices visibles el mismo desplazamiento
−tr(δA_H)/5 (y análogo para B), manteniendo fijas
las dos Cartan visibles relativas. Los valores líderes
de las dos Cartan visibles son 4 y 8.

## 2. Hessiana efectiva 5/anti5 y complemento de Schur

Para cada componente visible se usan 17 variables
de orientación 5 (nueve F y ocho adjuntas) y 14
de orientación anti5 (seis C y ocho adjuntas).
Las cuatro tangentes gauge por orientación se
sustraen del espacio físico. Al orden W5 en
v0 la matriz M0 tiene rango5. En una
base que no depende de ε escribo

    M(ε) = ε³ [ M0 + ε M1 + ε² M2 + ... ],

donde M2 incluye tanto la segunda variación de
la Hessiana W5 como la Hessiana directa del W7
representativo. No es correcto mirar sólo el
rango de M2: hay bloques de mezcla con M0.

Con L base del núcleo izquierdo de M0 y N
base del derecho, se calcula primero L M1 N:
es exactamente cero en las dos componentes
visibles. Por tanto no se levanta ninguna pareja
extra en ese orden. Se resuelve M0 X=−M1 N
y se calcula el complemento de Schur siguiente,

    S2 = L (M2 N + M1 X).

El resultado sobre Q(ω) es **rango1** para
color (valor visible4) y débil (valor visible8).
Por ejemplo, con las bases de núcleo de
DomainMatrix del script, el primer pivote
no nulo de S2 para color es

    −(17175220777728+16931149058304√−3)/16919505625,

y para débil es

    −(424079525376+418053063168√−3)/1307762569.

Se verifica que las cuatro tangentes gauge de cada
orientación se proyectan a núcleo de S2. Es un
acoplamiento efectivo de masa de una nueva pareja
de ambas componentes, no un Goldstone contado
como estado material. El rango total hasta
ε⁵ en este test es 6, quedan al menos cuatro
pares del tipo 5 por componente. Para obtener
el resultado se diferencian las palabras
ordenadas W5 y W7, incluyendo

    C_s = −C_t B3 A3⁻¹,

sus primeras y segundas derivadas cargadas y
la inversa A3 desarrollada hasta ε².
La matriz líder se reconstruye y se comprueba
igual al Hessiano anterior. También se verificó
el coeficiente M1 por un cálculo independiente.

Un coeficiente físico distinto puede dar otro
rango, y las masas no perturbativas tampoco
están aquí. El resultado demuestra que la
protección anterior no es una propiedad
identitaria de esta rama de coeficientes
efectivos: hay un ejemplo algebraico compatible
con F8 que aumenta el rango.

## 3. La pareja 10/anti10 y la suma física de sabores

Después de eliminar X/Y, las 10 ligeras tienen
sólo una variación C_t de tres índices visibles
y cuatro de dos visibles y un oculto.
En el W7 directo C⁴F³ se permite una C_s y tres
C_t, o tres C_s y una C_t, por sector.
Se evalúan las 64 asignaciones de las tres
piernas F a las cuatro anti84 y las doce
colocaciones de los dos C cargados, **sumando
las seis ternas en orden de clases**. Se mantiene
la matriz M=−B3 A3⁻¹ aplicada a cada variación
C_s, expandida hasta ε²:
para cualquier bloque con B0=−A0,

    M0 = 1,
    M1 = −(a1+b1) A0⁻¹,
    M2 = −(a2+b2) A0⁻¹ + (a1+b1) A0⁻¹ a1 A0⁻¹.

En tres índices ocultos se usa el bloque
exterior de rango4, en tres visibles la suma
escalar de las diagonales, y en dos visibles
más uno oculto el bloque A_H+(a_i+a_j)I.
El agregado tensorial de las seis ternas tiene
6 entradas de grado0, 16 de grado1 y soporte
total de 49 hasta grado2. Las sumas en todas
las contracciones **se anulan** hasta ε²
del fondo corregido representativo, para
los tres tipos SM y las cuatro coordenadas
ocultas. Es decir, la contribución directa W7
a la masa épsilon^5, ^6, ^7 es cero en él.
La primera variación (grado1) depende sólo
de d1, así que también vale para un múltiplo
√λ del mismo d*. El grado2 depende de d2:
no se generaliza a arbitrarios coeficientes
neutros W7 ni a todas sus correcciones libres.

## 4. Veto W9 directo de 10 en cualquier estrella líder de esta forma

Además del control explícito de 32 decoraciones
de dos adjuntos sobre las tres F y cuatro C,
con cinco patrones de asignación de F a C
(módulo permutación de las cuatro formas),
hay un argumento más sencillo que cubre todas
las contracciones a W9 sobre este **fondo
líder de estrella**.

Por la regla de R2 y centro, el término directo
para una masa C-C tiene justo cuatro C, tres F
y dos adjuntos (tra­zas incluidas). Para la
componente anti10 con índice oculto k, el
balance gauge de los C y F deja un defecto
e_K−e_k, donde K es la recta oculta cuarta.
Si k pertenece a P, los dos adjuntos deben
aportar el peso e_k−e_K. Cada raíz no nula
del fondo estrella une P a K y tiene coeficiente
de e_K ±1. Dos raíces darían coeficiente par,
por lo que sólo cabe una raíz k→K y una
Cartan. El coeficiente de masa sería proporcional
a la arista x_k (o, en el caso hermítico
complejo, a la correspondiente conjugada)
y a una diagonal de A o B. La transposición
de las otras dos rectas P fija todas estas
variables. Tras la compensación de §1 de la
nota S3, W es impar bajo esa transposición,
y el producto de las dos variaciones C
tiene signo **par** (ambas con signo y k fijo).
Los coeficientes sumados en orden de clases
deben obedecer ese signo. El término individual
proporcional a x_k es por tanto cero.

Si k=K, el defecto gauge es nulo. Con dos
adjuntos, hay sólo dos Cartan o un par de
raíces opuestas, que produce x_i conjugada
por x_i. Para cada uno de estos monomios
hay una transposición que fija sus variables
y las dos variaciones C. La misma paridad
los anula. Este razonamiento no requiere
que el fondo completo sea S3-invariante;
usa que el **superpotencial** sumado es
covariante y el único monomio que podría
contribuir es fijo por una transposición.
Funciona para aristas desiguales (no para
una matriz A_H con entradas interiores P↔P).

La prueba de W9 vale para los polinomios
directos a orden líder; al integrar pesados
pueden aparecer estructuras racionales en
los adjuntos (por A3⁻¹) y la corrección de Y
de orden ε³ por P5. Esas contribuciones
W9 efectivas no están incluidas en el veto.
En nuestro test representativo se pusieron
a cero los coeficientes W5_X desconocidos,
pero no hemos enumerado ni evaluado todos
los posibles términos pesados W7/W9.
No se concluye rango cero total de la
pareja 10 en una realización física.

## 5. Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Ejecutar
`opus_b46_su9_star_mass5_corrected.py` para el
complemento de Schur, el control de Goldstone y
la ganancia de rango1; `opus_b46_su9_star_mass10_corrected.py`
para los controles de gauge W7 corregido y W9 directo.
Los scripts reconstruyen d1,d2 representativos;
las comprobaciones de rango se hacen sobre Q(ω).

## 6. Cierre adicional del inducido pesado W9 y del d2 general (04:57 UTC)

**Actualización simbólica exacta.** Se elimina la salvedad
respecto a la variación lineal de C_s inducida por el pesado,
y a la elección de d2 en el certificado 10 del §3, para
la familia corregida con d1=√λ d*. No se excluyen otros
d1, soportes, VEVs espectadores ni órdenes mayores.

En la configuración líder, C_s=C_t=C. Para cualquier
C oculto de dimensión4 (toda 3-forma no nula es
descomponible) y F ocultas, la Hessiana 10 de C⁴F³
con las cuatro formas idénticas es cero:
si tres F se contraen en una forma o en dos,
quedan por lo menos dos 3-formas iguales sin
contraer y su producto exterior es cero. Si hay
tres formas contraídas por separado, el C con
tres índices visibles debe quedar sin contraer,
el de dos visibles y uno oculto se contrae, y las
dos formas de fondo contraídas viven en Λ² de
un espacio de dimensión3: su cuña es cero.
Por tanto se anulan todas las primeras derivadas
**tangentes a C_s=C_t** (incluida la variación de F
y de la orientación común C).

Para las variaciones transversales permito un mapa
lineal arbitrario de C_t a C_s respetando SM:
en la forma de fondo sus cuatro componentes
ocultas independientes, en 10 la única componente
del bloque, en anti10 las cuatro independientes.
Para cada una de las 12 componentes de la matriz
se evalúan las nueve variaciones, dos patrones de
especies y las 64 asignaciones de F a C, sumadas
sobre las seis TRI y las colocaciones de ambas
variaciones cargadas. Las **13824 primeras
variaciones** son exactamente cero.
Esto permite incluso mapas independientes en
los tres bloques, más generales que el
compensador real. A diferencia del control W9
de §4, aquí no se reduce a cinco asignaciones
porque hay una especie C_s distinguida.

Así la **primera derivada completa** de la Hessiana
W7 10/anti10 en v0 es cero. Su coeficiente de
ε² sólo depende cuadráticamente de d1, no de d2.
El control del §3 de grado2 en el representante
es, por ello, válido para todo √λ d* y todo
d2 neutro compatible de la familia F8.

Falta considerar el inducido pesado W9. Hasta
ese grado el W efectivo se obtiene de la
cúbica X A3 Y y los términos lineales/ cuadráticos
W5,W6,W7 en X/Y. Sin S (y con F neutros) las
reglas de R2, centro y giro excluyen W4,W6,
así como W5 con dos X o dos Y sin X.
En W5 las únicas clases que pueden ser
lineales en X son X C adj³ y X C⁴, mientras
Q5 (fuente Y) es independiente de C.
A F, A/B de fondo, Q5=0 identicamente incluso
cuando se varían los C cargados: X2=−A3⁻¹Q5
no contribuye a una Hessiana C-C. Los términos
efectivos W9 que contienen Q5, incluidos los
correspondientes a W5 cuadrático en X/Y,
desaparecen. El término −P5 A3⁻¹ Q7 es el que
potencialmente queda.

La parte de P5 que es lineal en C induce
exactamente un mapa SM-invariante lineal de
C_t a C_s en el W7: su primera variación de
masa acaba de probarse cero en v0. Si Q7
proviene del CF³adj³ lineal en C, el producto
es lineal en C, tampoco da Hessiana C-C.
Si P5 procede de X C⁴, P5 y su primera
derivada cargada valen cero por falta de
cinco índices visibles para el epsilon,
cualquiera sea X. En la posible segunda
variación 10/anti10, Q7(v0) fuerza X neutro
oculto. Sus tres índices se contraen como
las tres piernas ocultas en el argumento
de formas idénticas anterior; también se
anula la segunda variación de X C⁴.
Esto cubre el inducido pesado W9 sin conocer
los coeficientes X C.

Con el veto directo W9 del §4 y la Hessiana
directa W7 a segundo orden, la pareja 10
**no adquiere masa perturbativa hasta ε⁷**
en la familia corregida d1=√λ d*, sin
espectadores y bajo los perfiles/lift del
modelo. No es un veto a W11 efectivo ni
a otras direcciones del núcleo, ni una
afirmación de masas físicas a todo orden.
Reproducción de las 13824 identidades:
`opus_b46_su9_star_mass10_first_variation.py`.

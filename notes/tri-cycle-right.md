# R2315–R2319 · Cuatro inserciones y un determinante

**Espectros comprobados con el código modular, sumas de raíces exactas y
determinantes simbólicos.** La interpretación de los factores quirales
usa la supercorriente bosonizada de
[Kakushadze, Shiu y Tye, ecuaciones 17–27](https://arxiv.org/abs/hep-th/9704113).
El primer cálculo vale para la deformación mixta. El último requiere
volver al punto de simetría ampliada. La continuación entre ambos para
el acoplamiento sigue abierta.

Usamos las [filas y los sectores de la interacción](tri-cycle-family.md)
en el orden $Q,U,C,H,V,V,S$, números 51, 60, 105, 94, 90, 90, 80.
Solo en esta nota $H_i$ con subíndice de plano representa momento
fermiónico del escalar. Las cargas escalares de los tres planos suman
$(3,3,1)$, así que los cuatro cambios de imagen deben retirar dos unidades
del primer plano y dos del segundo. En una amplitud de superpotencial de
esfera con dos fermiones y cinco escalares cada inserción puede retirar
a lo sumo una unidad. Por tanto usamos en cada una la parte interna de la
supercorriente, con momento fermiónico negativo.

## 1. Dos planos que siguen admitiendo momentos separados (R2315)

La deformación de [R2309](tri-cycle-vacua.md) mezcla el segundo plano con
corrientes izquierdas. Los planos primero y tercero conservan la red
derecha de raíces $D_4$. En coordenadas ortonormales el giro envía los
cuatro vectores de base respectivamente a $e_2,e_3,-e_1,-e_4$. Es una
permutación con dos cambios de signo, interna al grupo de Weyl. En los
ocho pesos vectoriales hay un ciclo de seis y otro de dos. Los ángulos
del correspondiente elemento del toro se pueden tomar como

$$
\delta=(0,1,2,3)/6.
$$

La acción sobre los ocho pesos sola no fija el levantamiento a los
espinores. Usamos el desplazamiento escrito y comprobamos explícitamente
las trazas con el pegado de la red completa. La conjugación se hace en
las corrientes bosónicas. Se conserva el giro de los fermiones y se
transforma también la supercorriente.

Sea $R$ la proyección a esas cuatro coordenadas en la base de la red,
$G$ su forma con signo y $D=-R^t G^{-1}$. Entonces $DR=1$ y $P=RD$ es
el proyector del bloque derecho. El giro $A$ y desplazamiento $h$ pasan a

$$
A'=A(1-P)+P,\qquad h'=h+\delta D .
$$

El nuevo giro es integral, de orden tres, y conserva la forma. El conjunto
con desplazamiento y giro de espín sigue siendo de orden seis. La
[exportación](../agents/astra/scripts/export_tri_cycle_right.py) comprueba
los caracteres del levantamiento y las 36 trazas de masa cero, también
antes del promedio de proyección. Para comparar, se contraen las cuatro
etiquetas auxiliares. Error máximo menor que $2\,10^{-14}$ en la ejecución
de referencia, frente a la tolerancia $10^{-8}$. El defecto de cierre es
menor que $6\,10^{-14}$. Se recuperan las 83 filas y 190 componentes de
materia positiva. En cada fila el nuevo momento derecho agota la energía
bosónica de vacío de esos dos planos. Las etiquetas auxiliares no añaden
generadores gauge.

## 2. Cómo se descartan seis fuentes (R2316)

El [filtro](../src/strings4d/tri_cycle_right.py) enumera las 24 raíces
con dos entradas iguales a más o menos uno y las otras dos nulas.
Por el signo derecho de la forma, una raíz $r$ aporta la fase
$-\delta\cdot r$ en vueltas. Para el primer plano se pide un sexto,
para el tercero menos un medio. Hay cinco y seis raíces respectivamente.
En el tercero se incluyen todas como cota superior. El segundo plano no
aporta momento en este bloque. Se pide que las raíces compensen exactamente
la suma de los momentos de los campos.

En las ocho fuentes de [R2312](tri-cycle-vacua.md) ya fallan por la fase
las filas 0, 65, 69, 73 y 77. La fila 4 pasa esa prueba pero necesita la
suma $(0,2,0,-2)$ con una raíz de cada plano. Exigir simultáneamente
segunda componente uno y cuarta componente menos uno en ambas raíces
lo impide. Las filas 2 y 3 admiten una asignación cada una.
De los dos operadores de tipo arriba solo sobrevive el de grado siete.

Aun si ambas fuentes tienen coeficientes no nulos, quedan libres las
direcciones de las ternas $V,C$. Fijadas ambas, la primera fuente es una
cuadrática homogénea en las tres componentes de la fila 117 y la segunda
lo es en las de la 111. Cada una admite un cero complejo no trivial,
incluso si es idénticamente nula. Las variables son disjuntas y se pueden
reescalar por separado para el balance canónico. Este refuerzo presupone
que se aplica la selección de esfera a los coeficientes efectivos. La
existencia de R2312 con ocho fuentes no depende de este refuerzo.

En las 64 bases de grado mínimo pasa siempre el operador de siete campos.
En 32 bases se pasa de seis fuentes a tres, en 24 de ocho a dos y en
ocho de nueve a tres. Es una condición necesaria.

## 3. La primera pareja de corrientes (R2317)

En sextos, los momentos de las siete patas son, por orden,

$$
(0,2,-2,0),\ (0,2,-2,0),\ (0,-1,-2,3),
(0,-2,2,0),\ (0,-2,2,0),\ (0,-2,2,0),\ (0,-3,0,3).
$$

Solo sirven $r=(0,0,1,-1)$ y $t=(0,1,-1,0)$ en cualquiera de los dos
órdenes. Los coeficientes de ambas raíces son no nulos. En efecto,
la corriente del primer plano procede de una corriente de Cartan y
conmuta con su adjunta en el álgebra de modos cero. Las diferencias entre
raíces distintas de la fase pedida nunca son raíces. Los módulos cuadrados
de los coeficientes deben sumar las cinco raíces con resultado cero. El
núcleo tiene dimensión uno, con peso dos para $t$ y uno para las demás,
salvo escala positiva.

Intercambiar las dos raíces en la correlación de exponenciales da, salvo
fase constante, el cociente de los valores en ambas posiciones de una
función con exponentes $(r-t)\cdot p_j=(-1,-1,-1,1,1,1,0)$.
Es una función no constante para posiciones externas distintas. Los dos
términos del bloque de estas corrientes no se anulan de manera idéntica.

## 4. El segundo plano en el punto sin deformar (R2318)

Solo ahora ponemos a cero el parámetro de la deformación. El segundo
plano recupera las corrientes de $A_2$. Escribimos
$\alpha_i=e_i-e_{i+1}$ con índices cíclicos de cero a dos. La rotación
cíclica de tres pesos se conjuga al desplazamiento $(1,0,-1)/3$.
La [segunda exportación](../agents/astra/scripts/export_tri_cycle_enhanced.py)
compara de nuevo las 36 trazas con error máximo menor que $3\,10^{-14}$.
Las tres copias de $Q,U,C$ se separan como $\alpha_i/3$ y las de $H,V$
como $-\alpha_i/3$. La pata $S$ lleva cero. Las raíces de cambio de
imagen son $-\alpha_i$. Las tres aparecen con el mismo módulo por la
única relación lineal entre ellas y la normalidad de la corriente.

Sea $d_i$ el número de patas positivas menos el de negativas con etiqueta
$i$. Sean $m_i$ las multiplicidades de las dos raíces insertadas. La suma
de momento exige que los tres números $d_i-3m_i$ sean iguales, pues las
tres raíces suman cero. Su suma es menos seis, de modo que

$$
d_i=3m_i-2 .
$$

Repetir una raíz requeriría cuatro patas positivas en una etiqueta y
solo hay tres en total. Quedan permutaciones de $(1,1,-2)$. De los 486
monomios de componentes, con las dos patas $V$ simetrizadas, pasan 54,
dieciocho por pareja de raíces. Forman 18 órbitas de tres bajo
permutación cíclica simultánea. Este 54 cuenta componentes en una base
especial. El 54 de R2314 cuenta tensores de un carácter fijo antes de
imponer los momentos adicionales. Son cuentas distintas.

## 5. Suma de los 24 órdenes (R2319)

Trabajamos en la esfera con posiciones externas distintas $x_j$ y cuatro
posiciones auxiliares distintas $z_a$. En cada corriente incluimos su
raíz bosónica $r_a$, el momento fermiónico menos uno del plano $i$ y
carga de superfantasma más uno. El exponente entre dos corrientes es el
producto escalar de las raíces más uno si son del mismo plano, menos
uno por el superfantasma. Vale menos uno para cada pareja. Al permutar
dos corrientes, la localidad de los operadores pares exige el signo
opuesto del cociclo para compensar el signo del polo. Cada orden usa
exactamente el mismo producto de cuatro coeficientes no nulos.

El exponente entre la corriente y la pata $j$ es
$1-H_{j,i}+r_a\cdot p_j$. Para un fermión el cambio de media unidad
en el momento interno se compensa con el del superfantasma. Los exponentes
son cero o uno. Para cada corriente hay tres unos. Denotemos por $f_a(z)$
el producto de los tres factores $z-x_j$ correspondientes. Las dos
primeras columnas tienen ceros en $H,V,V$ y $Q,U,C$ respectivamente.
Para una raíz del segundo plano con etiqueta $i$ los ceros son $S$, las
patas positivas de etiqueta distinta de $i$ y las negativas de etiqueta
$i$.

Retirando factores comunes independientes de la asignación, la suma es

$$
\frac{\det[f_b(z_a)]}{\prod_{a<b}(z_b-z_a)}
=\det M,\qquad f_b(z)=\sum_{j=0}^3 M_{jb}z^j .
$$

La igualdad resulta de multiplicar la matriz de potencias por la matriz
de coeficientes. Desaparecen las posiciones auxiliares. El
[test exacto](../tests/test_tri_cycle_block.py) pone las siete posiciones
externas en los enteros de cero a seis, las auxiliares de siete a diez,
y compara también la suma directa de los 24 órdenes. Los 54 determinantes
tienen valores absolutos entre 180 y 2736 en ese ejemplo. Así ninguno
es el polinomio cero. Esos números dependen de las posiciones y carecen
de interpretación como masas.

**Alcance.** Es un factor derecho con momentos específicos y la
prescripción de localidad indicada. Faltan los bloques izquierdos, las
fases relativas entre componentes, la integración y la separación de
intercambios de campos ligeros. Tampoco se ha probado que el resultado
continúe al punto deformado donde se resolvieron las condiciones de vacío.

## Reproducción

Preparar los dos códigos externos y el entorno de la
[primera exportación](tri-cycle-mixing.md#reproducción). Con las mismas
rutas de importación se ejecutan los dos generadores siguientes.

~~~bash
python agents/astra/scripts/export_tri_cycle_right.py local/right
python agents/astra/scripts/export_tri_cycle_enhanced.py local/right
for f in local/right/tri_cycle*.json
do
  cmp "$f" "tests/data/$(basename "$f")"
done
unset PYTHONPATH
python -m pytest -q tests/test_tri_cycle_{family,right,block}.py
~~~

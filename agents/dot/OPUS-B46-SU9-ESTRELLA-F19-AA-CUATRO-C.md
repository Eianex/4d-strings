# AA: los seis ordinarios y la forma a nueve ramas fijas

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
En el mismo testigo exterior que X/Y y CCAA
(ramas 3, 7, 11, 19, 29, 37, 43, 47, 53), el soporte
\(S=(0,2,5,16,17)\) no se anula después de los seis
ordinarios y toda la forma interna. Es una contribución
individual en parte finita, con la norma racional común;
no se combina aquí con los otros soportes ni se integra
ninguna de las nueve ramas exteriores.

## El piso izquierdo es el orden real en los 4 096 soportes

Para cada una de las 64 ternas que eligen un elemento de
cada familia de ramas, y cada una de las 64 máscaras de las
seis marcas ordinarias, se suma el vector de exponentes
del alternante confluente (624 monomios) en los pares
interiores. El mínimo, con los factores de carga y las
medidas, da exactamente el piso anterior de \(h_L\):
para \(k=0,\ldots,6\) ordinarios,
\((3/2,1,3/2,2,7/2,5,15/2)_k-1_{X\subset S}-1_{Y\subset S}\).
En cada fila se evalúa la suma de *todos* los monomios
que realizan el mínimo, con diferencias no nulas módulo
1009 y 1021 en dos especializaciones racionales distintas.
Al menos una evaluación no es cero en las 4 096 filas.
Así no hay cancelación idéntica en izquierda; el argumento
no dice que simultáneamente se alcance el piso derecho, ni
que la parte finita integrada de cada soporte sea no nula.

## Tensor físico de AA en los cuatro C exteriores

El histograma por potencia cruda izquierda para AA es
\((-10:216,-9:144,-8:120,-7:144)\). El nivel \(-10\)
deja 162 patrones exteriores tras proyectar el
coeficiente a las dos formas interiores ya identificadas.
Las bases interiores son \(x(a-x)\) y \((x-y)(b-x)\)
si \((0,x,y)\) son las ramas de la terna. Las dos
componentes izquierda son idénticas a lo largo de toda
la malla exacta, y la extrapolación se verifica en dos
puntos fuera de malla.

Para la reconstrucción se retira la medida universal de cada
C con los nueve puntos exteriores y el nodo 0. En cada
variable la caída de una inserción de peso uno da grado
regular a lo sumo seis: la suma de exponentes retirados en
infinito es ocho. Los pisos en los pares rama–C y C–C
quitan otros polos. Al pegar un C al nodo, sólo C₃ y C₇
a izquierda pueden tener polo simple (activan X o Y).
El piso en la colisión simultánea de C₃ y C₇ excluye
el polo doble. C₁₁ y C₁₅ tienen intercambio simétrico
tras retirar las potencias; la base de bidegrado seis
simétrica tiene 28 coeficientes. Con esto se interpola
a izquierda con \(8^2\cdot28=1792\) valores racionales
más dos controles, y se obtienen 1 592 coeficientes
no cero. La matriz inversa se calcula sobre Q.

A derecha se usa el líder de grado 2. El DAG de cargas
tiene 3 110 400 hojas antes de filtrar; 478 818 en el
grado líder. Se agrupan los prefijos por el mismo estado
del DAG **y** todos los factores cruzados con todas las
opciones de las marcas exteriores. Esto deja nueve grupos
en el control. El evaluador directo GMP da exactamente
las mismas tres formas internas \(y=3,4,6\) con \(x=9\),
antes de proyectar. La interpolación en \(t=y/9\) y
la división por \(9^2\) recuperan los dos coeficientes
\(r_0,r_1+2r_2\) para la unidad \(x=1\). A derecha
los C no tienen los polos de izquierda en X/Y: la
reconstrucción es \(7^2\cdot28=1372\) valores,
cada uno con las dos coordenadas en Q(√−3) de ambas
proyecciones. Los cuatro controles racionales son fuera
de la malla usada por derecha.

## Contracción completa y no anulación de la forma

Para los cuatro C se emplea el Gram de Cauchy con las
diez raíces (nodo y ramas exteriores). Los dos polos
simples de izquierda usan el momento asimétrico del
nodo en vez de un Gram de monomios regulares. Las
entradas regulares se verifican por el cierre de los
periodos y por simetría. Conjugamos la parte derecha.
El cálculo con bolas da, en la unidad reducida,

- \(V_0\simeq(-3.44869505-2.14019587i)\,10^{26}\),
- \(V_1\simeq(6.91826294+3.88428221i)\,10^{26}\),
- \(\Im(\overline V_0 V_1)\in(1.4107,1.4108)\,10^{52}\).

Los dos momentos de forma son reales y, por la
[identidad de norma racional](OPUS-B46-SU9-ESTRELLA-F19-DOBLES-NORMA-RACIONAL.md),
\(J_0+J_1<0\). Por independencia real de \(V_0,V_1\),
\(J_0V_0+J_1V_1\ne0\): no se necesita elegir el
signo o valor de cada \(J_i\). La no anulación
no fija la fase relativa de AA en el libro mayor de
los cuatro soportes, ni los coeficientes de empalme.

Reproducción desde las mallas exactas archivadas en
`data/w18-aa-exterior`, con python-flint 0.9.0;
el control derecho requiere g++ y GMP:

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
python "${base}left_valuation_census.py" --out /tmp/left-census.jsonl
python "${base}double_a_exterior_left.py" --verify
python "${base}double_a_exterior_right.py" --probe
python "${base}double_a_exterior_complete.py"
~~~

# Orden 6: el límite de seis radios impide la pata de \(1/2\) en esta familia \(A_{24}\)

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** obstrucción racional de norma y de red para la familia
de desplazamientos enteros \(b/6\) del mismo padre \(A_{24}\),
con la misma rotación derecha. Vale en Cartan toroidales del
padre mejorado y para límites de Narain que preserven ese giro.
No es una afirmación contra toda descripción dual posible.

La [variante que usa \(1/6\) y \(1/3\)](MIXED-SIX-A24-SPECTATOR-SHIFT.md)
no podía ocupar \(1/2\) en la tercera pata cuando se usaban
ocho intercambios. Ese argumento todavía dejaba probar otra
Cartan. El nuevo límite de norma no usa el número de
intercambios efectivamente elegidos. Basta saber cuántas
fases pares e impares hay en la descripción inicial.

## 1. El modo \(1/2\) exige una separación de \(3/2\)

En \(g^3\), en la Cartan diagonal los 19 sitios ordinarios
tienen momentos
\[
            p_i\in\mathbb Z+j/5+b_i/2,\qquad j=0,1,2,3,4
\]
con el **mismo** \(j\). La proyección de Niemeier fuera de
los pares no cambia esta fórmula. Todo estado izquierdo
sin masa satisface \(\|p_L\|^2\le2\). Esta cota sirve
incluso antes de proyectar por \(g\).

Un intercambio de \(g^3\) en los 19 sitios mezcla una línea
de fase par y una impar. En una Cartan estable por \(g^3\),
el representante en la forma monomial tiene esas dos
líneas propias. Se las puede identificar con los sitios de
esas paridades en la Cartan diagonal por una unitaria
que conmuta con \(g^3\). En ese bloque la energía relativa
de Sugawara de \(SU(2)_1\) es \((p_i-p_j)^2/4\);
se conserva en el cambio de Cartan. El suelo del intercambio
es \(1/16\). Para ocupar un cuanto \(1/2\), la energía
relativa debe ser al menos \(9/16\), es decir,
\(\lvert p_i-p_j\rvert\ge3/2\). Las diferencias
posibles son semienteras impares, de modo que no hay
un salto menor entre el suelo y ese cuanto. Una
distancia \(5/2\) ni siquiera cabe en dos coordenadas
de un vector de norma cuadrada dos.

## 2. Cotas para todas las Cartan del padre

Supongamos que en los 19 sitios hay al menos seis fases
pares y seis impares. Tomemos un par de paridades opuestas.
Para cada \(j\) minimizamos los cuadrados de sus dos
entradas con separación \(3/2\). Fuera del par quedan al
menos cinco de cada paridad y siete libres. La cota es:

| \(j\) | Mínimo del par | Mínimo para el vector entero, contando sólo sitios ordinarios |
|---|---:|---:|
| 0 | \(5/4\) | \(5/2\) |
| 1,4 | \(113/100\) | \(103/50\) |
| 2,3 | \(117/100\) | \(209/100\) |

Las cifras son racionales (por ejemplo, para \(j=1\)
las dos entradas óptimas son \(-4/5,7/10\),
y quedan cinco pares de mínimo \(1/25\), cinco impares
de mínimo \(9/100\) y siete de mínimo \(1/25\)).
En todos los casos se supera 2 **sin** contar los
pares \(P,Q,R\).

Si el intercambio está en uno de esos tres pares
\(A_1\) separados, una diferencia \(3/2\) le cuesta
por sí sola al menos \(9/8\) de norma. Se suma el
mínimo de los 19 sitios, al menos \(3/2,53/50,109/100\)
en las tres filas de la tabla. Vuelve a superarse 2.
La parte central no proporciona un intercambio. Así
**ninguna** Cartan del padre normalizada por \(g^3\)
puede tener una excitación \(1/2\) sin masa cuando
hay al menos seis fases de cada paridad. La conclusión
incluye Cartan que no llegan a seis radios grandes.

El mismo cálculo da un filtro para buscar otros
desplazamientos. Sea \(O\) el número de fases impares
entre los 19 sitios y \(E=19-O\). Para un intercambio
entre sitios ordinarios se necesita \(O\le4\) en
\(j=0,1,4\), o \(E\le5\) en \(j=2,3\).
Para un intercambio en \(P,Q,R\) las condiciones
son \(O\le3\), \(O\le2\) y \(E\le4\), respectivamente.
Son condiciones **necesarias**, no un cómputo
de estados proyectados.

Con un ciclo primitivo de seis, ya hay \(O,E\ge3\).
Si la suma común de cada par \(P,Q,R\) fuera impar,
cada par contiene exactamente una fase impar y la
condición modular \(b^2=0\bmod12\) obliga a
\(O+3=0\bmod4\). Ninguno de los valores posibles
\(5,9,13\) de \(O\) pasa los filtros. Por tanto
la suma común debe ser par para seguir buscando
los dos cuantos extremos. En ese caso \(P,Q,R\)
no pueden ser los intercambios marcados de \(g^3\):
cada par tiene paridades iguales. Para un intercambio
ordinario sólo quedan \(O=4,14,16\).

## 3. Qué relación hay con agrandar los seis radios

Hace falta que el subespacio racional isotrópico
de una cúspide geométrica de Narain se proyecte
equivariantemente sobre las seis direcciones
derechas. La proyección es inyectiva porque la
parte izquierda es definida positiva; en rango
seis sería una isometría de la forma derecha
hacia un subespacio izquierdo. Véase la
[construcción explícita de una cúspide](MIXED-SIX-A24-CUSP.md)
cuando ese emparejamiento existe.

El componente derecho de autovalores primitivos
de orden seis es el plano del ciclo de tres
firmado perpendicular al eje \((1,-1,1)\);
es un plano racional de dimensión dos. En la
izquierda sólo los ciclos de seis de \(A_{18}\)
pueden aportar ese componente: en \(A_1^3\)
una simetría interna no intercambia los factores.
Con **un solo** ciclo de seis, el componente
izquierdo se obtiene duplicando con signo
\((y,-y)\) el vector derecho \(y\).
Su forma cuadrática es el doble. Esta relación
de formas no depende de la orientación de la
permutación: el ciclo inverso se conjuga por
invertir el índice del ciclo, que es isometría.

Una identificación equivariante de dos
componentes primitivos de orden seis es lineal
sobre \(\mathbb Q(\omega)\),
\(\omega=e^{2\pi i/3}\). La corrección de la
norma por un endomorfismo de esa clase tiene
que ser una norma del campo. Pero 2 no es
una norma racional de ese campo: si
\(a^2-ab+b^2=2c^2\) con \(a,b,c\) enteros
primitivos, la reducción módulo dos obliga
a que \(a,b\) sean pares y luego a que \(c\)
también lo sea, contradicción. La norma
\(1/2\) tampoco es posible por inversión.
Así un solo ciclo, o ninguno, no puede
emparejar ese plano derecho. Como el plano
es irreducible sobre \(\mathbb Q\), un
subespacio racional equivariantemente nulo
en esos marcos tiene rango a lo sumo cuatro.

Por tanto, en esta familia, un límite
invariante de seis radios necesita **al
menos dos ciclos primitivos de seis** en
alguna Cartan de partida. Dos ciclos exigen
al menos seis fases pares y seis impares en
el desplazamiento, justo el caso excluido
para el modo \(1/2\) por el presupuesto de
norma. Esto junta un criterio físico y otro
aritmético: si una variante de esta familia
llega a usar \(1/6,1/3,1/2\) sin masa, no
lo hará en una teoría con la cúspide de seis
radios aquí examinada. No basta para decir
que sea 4D intrínseca: la prueba se restringe
al padre toroidal y a deformaciones que
conservan este generador.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_parity_bound.

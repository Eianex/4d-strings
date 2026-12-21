# X/Y no se anula tras integrar toda la forma interna

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
En cada carta cruzada, el primer jet escalar **con** la
corrección de la norma común es no nulo para exteriores
genéricos de la carta regular, después de integrar los
dos ordinarios interiores y la forma de la terna.
La prueba no estima el signo en un punto por cuadratura:
usa un espacio finito de jets, un rango certificado y
una dirección de ese espacio cuyo plegado es una norma
positiva. No integra los trece marcados exteriores,
ni afirma que X+Y sea no nulo después de sumarlos.

## Espacio de forma del jet izquierdo

Escribimos las tres ramas locales como \(0,x,y\), con
los ordinarios \(a,c\). En X la raíz especial es
\(b_*=y\); en Y es \(b_*=0\). En el jet sin la
corrección de norma, después de quitar las potencias
comunes de pares y el polo \(1/(a-c)\), el numerador es
\((c-b_*)U(x,y,a,c)\). La traslación ya está fijada;
\(U\) es homogéneo de grado tres y de grado ordinario
total a lo sumo dos. La homogeneidad viene de tomar
el siguiente coeficiente de costura. La dependencia
racional después de retirar las potencias no tiene
otros divisores posibles de polo que las diagonales.
Los pisos de subcolisión los excluyen en el numerador.
En particular se **restauran** las diferencias puras
de ramas que el determinante algebraizado retiraba:
en las dos cartas el factor es \(x^3y^3\).
No se interpola la función racional anterior a esta
restauración como si fuera el polinomio físico.

Para cada subconjunto propio \(Q\) de las cinco marcas
se impone sobre \((c-b_*)U\) la valuación mínima
\[
 h_L(Q)-|Q|+\sum_{i<j\in Q} w_{ij},
\]
con \(w=5/6\) rama–rama y rama–C,
\(w=1/2\) rama–A, \(w=1\) para A–C.
El conteo exacto deja seis dimensiones en cada carta.
Éstos son los vectores, en orden, de las coordenadas
usadas en el cálculo:

| | X | Y |
|---:|:---|:---|
| 1 | \(cx(a-c)\) | \(c(a-c)(x-y)\) |
| 2 | \(x(a-c)(a+c)\) | \((a-c)(a+c)(x-y)\) |
| 3 | \(cy(x-a)\) | \(y(a-c)(x-y)\) |
| 4 | \(ay(x-c)\) | \(y(x-a)(y-c)\) |
| 5 | \(cx(x-c)\) | \((a-c)(x-y)(x+y)\) |
| 6 | \(x(ax-c^2)\) | \((y-c)(-ay-cx+cy+x^2)\) |

El núcleo se calcula sobre \(\mathbb Q\) antes de
evaluar posiciones. También se comprueba que la
evaluación de cada vector en \(a=c\) es un múltiplo
de \(P(c)/(c-b_*)\) con multiplicador independiente
de \(c\). El líder anterior, ya restaurado, es
\((a-c)(c-b_*)\lambda_{\rm int}\) por un escalar
exterior, con \(\lambda_{\rm int}=x\) en X y
\(y-x\) en Y, por el
[perfil local líder](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md).
El [factor de norma](OPUS-B46-SU9-ESTRELLA-F19-JET-NORMA-RACIONAL.md)
añade una séptima dirección:
\((a-c)(c-b_*)\lambda_{\rm int}\kappa\).
Se deja su coeficiente exterior separado; no se
pretende que \(\kappa\) sea un polinomio holomorfo.

## Una dirección positiva en el espacio de integración

Definamos \(b_i\) como las tres ramas, \(o\) como
su centro, \(D=\sum_{i<j}(b_i-b_j)^2/2\) y
\(Q=\prod_i(b_i-o)\). El lado derecho factoriza en un
escalar exterior y un perfil local con parte par
\[
 P_e(c)=D(c-o)+\tfrac92Q.
\]
Su parte impar es proporcional al producto alternante
de las tres diferencias de ramas. Consideremos el
numerador izquierdo formal
\[
 N_{\rm pos}=(a-c)(c-b_*)\,\frac{d^2}{4},
\]
donde \(d\) es la diferencia entre las dos ramas
distintas de \(b_*\). Para X, está en la diferencia
de los vectores 6 y 5 dividida por cuatro; para Y,
en el vector 5 menos dos veces el 3, dividido por
cuatro. El séptimo coeficiente es cero en esta
dirección. Se cancela \(a-c\) **antes** de integrar.

Al plegar las seis permutaciones de \(0,x,y\),
los tres factores de escala son \(+2\) para
la forma, \(+1+3\) para las dos medidas
ordinarias, y \(-6\) para los dos bloques
quirales de grado tres. El cociente
\(m(t)/\sqrt{S(t)}\) de normas es invariante.
La suma exacta de los términos izquierdos es
\[
  \frac14\sum_{(i,j,k)} (b_j-b_i)^2(c-b_k)= P_e(c).
\]
La parte impar derecha se cancela por el intercambio
\(i\leftrightarrow j\), que no cambia el término
izquierdo. Queda el integrando
\[
 G_A(t)\,\int_{\mathbb C}|P_e(c)|^2 W_C(c)\,d^2c
\]
contra \(|t(1-t)|^{-5/3}/\sqrt{S(t)}\) en
\(\mathcal D\). Es estrictamente positivo en un
abierto y finito: en la cúspide \(P_e(c)=O(|c|+|t|)\)
y se aplican los mismos mayorantes del
[corte conjunto](OPUS-B46-SU9-ESTRELLA-F19-JET-CORTE-CONJUNTO.md).
En particular el funcional de integración de forma
**no es el funcional cero**. La identidad se
comprueba sobre polinomios, no sobre una malla.

## Los jets físicos abarcan esa dirección

Para cada carta se toman doce exteriores reales
racionales, con las posiciones distintas
y separadas del nodo. Para cada exterior se
reconstruyen los seis coeficientes del polinomio
físico, usando el Laurent exacto reducido en
\(1009\), la derivada de todos los pares
interior–exterior y el factor \(x^3y^3\).
Dos controles fuera de la cuadrícula verifican
cada reconstrucción. Para la séptima columna se
calcula el líder en las mismas muestras y se
multiplica su escalar por el \(\lambda_{\rm n}=B/(2E)\)
del **mismo** exterior. Ese producto se verifica
constante al variar la forma y los ordinarios
interiores. Las matrices \(7\times7\) de los
primeros siete exteriores tienen determinantes
**214 (X) y 118 (Y) módulo 1009**.
Los denominadores usados son invertibles; por tanto
ambas matrices físicas tienen rango siete sobre
los reales antes de la reducción.

Se comprueba también el bloque derecho exterior
en esas configuraciones usando su primera capa de
163 296 trayectorias y su perfil local de rango uno.
En las siete filas de X las reducciones derechas son
\(378,247,700,439,762,572,839\), y en Y son
\(868,435,10,435,454,733,473\), todas no nulas.
Por eso se puede retirar ese escalar en la prueba de rango.

Puesto que las siete filas abarcan la dirección
positiva, **al menos uno de esos siete exteriores
por carta** tiene integral de forma no nula.
No es necesario resolver qué fila individual la
realiza. La prueba sólo usa rango para extraer
una combinación lineal sintética, no mezcla
exteriores en la amplitud física. La dependencia
analítica en la carta exterior regular extiende
la no anulación a sus exteriores genéricos.
No se prueba que el resultado integrado
sobre los exteriores conserve signo o sea no
nulo, ni que se evite una cancelación entre
las dos cartas u otros soportes.

## Las nueve ramas del testigo CCAA también sirven

Se repite el rango manteniendo los índices de rama
\(1,4,6,8,9,10,12,13,14\) en
\(37,11,19,7,29,3,43,47,53\), respectivamente:
son exactamente las ramas del
[testigo CCAA](OPUS-B46-SU9-ESTRELLA-F19-CCAA-NORMA-RACIONAL.md).
Sólo se varían los **cuatro ordinarios exteriores**.
Las primeras siete filas dan determinantes
**205 (X) y 671 (Y) módulo 1009**.
Los siete perfiles derechos son no nulos, con
reducciones \(657,282,517,473,158,589,115\)
en ambas cartas alineadas.
Por el mismo argumento de rango, en esa geometría
de ramas el jet de X y el de Y, tras los dos
ordinarios internos y toda la forma, son de
nuevo funciones no idénticamente nulas de los
cuatro ordinarios exteriores. **Todavía no se
han integrado esos cuatro** en el jet completo.
Para repetir esta subfamilia se añade
--fixed-branches a cada comando.

~~~sh
f=agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_shape_basis.py
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 python "$f"
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 python "$f" --right-only
~~~

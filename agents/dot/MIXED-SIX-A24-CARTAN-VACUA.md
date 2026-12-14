# Orden 6: cambiar la Cartan no produce el cuanto primitivo en este \(A_{24}\)

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** obstrucción exacta para todos los ciclos de
cualquier Cartan toroidal estable por el mismo generador
izquierdo en el punto mejorado de este modelo. Combina
la descripción del normalizador con un recuento finito
exacto de energías parciales. No es una obstrucción
para otros desplazamientos en \(A_{24}\), ni para una
teoría con otra simetría o con otros espacios de estados.

El [Yukawa ordinario de \(A_{24}\)](MIXED-SIX-A24-TORAL-YUKAWA.md)
existe. En la Cartan usada para sus dos límites de radio grande
no tenía ocupado el modo \(1/6\). Un cambio de Cartan a veces
sí redistribuye los osciladores de un estado, de modo que aquel
cálculo no bastaba para descartar una mejor elección. Aquí
cerramos ese recurso para **el mismo desplazamiento**:
en el sector primitivo todas las partes torcidas de los
estados físicos sin masa están en su suelo.

## 1. Qué bloques puede inducir el mismo operador

El álgebra izquierda mejorada del padre es
\(A_{18}\oplus A_1^3\oplus U(1)\), como en el
[cálculo de las dos cúspides](MIXED-SIX-A24-CUSP.md).
El generador izquierdo \(g_L\) es interno: en la
representación definitoria de los 19 sitios ordinarios
se puede escribir como diagonal con fases proporcionales
a \(\exp(2\pi i b_j/6)\). Es suficiente verlo en el
recubrimiento unitario; el factor escalar común y los
cociclos no intervienen en el Weyl de una Cartan.

Cualquier Cartan de esa álgebra se obtiene conjugando
una maximal por el grupo compacto conectado. Si la
nueva Cartan es estable por \(g_L\), éste pertenece
a su normalizador. En \(SU(19)\) se escribe como
matriz monomial en la base correspondiente. La
permutación tiene orden divisor de seis; las
longitudes no triviales son \(2,3,6\).
Las \(n\) fases de un ciclo de longitud \(n\)
son las raíces \(n\)-ésimas del producto de las
fases a lo largo del ciclo. Por tanto corresponden
a un coset de los residuos
\[
                        0,\ 6/n,\ \ldots,\ (n-1)6/n
                              \qquad\bmod 6 .
\]
En la base con \(g_L\) diagonal, ese bloque
contiene una línea de cada uno de esos autoespacios.
Una unitaria en el centralizador de \(g_L\)
lleva esas líneas a sitios coordenados y preserva
la capa física proyectada. Se pueden usar
unitarias de determinante uno ajustando fases
globales sin alterar las líneas; son simetrías
del álgebra de corrientes y de su acción en los
módulos pegados. Así no hace falta enumerar un
conjunto continuo de Cartan: se han de comprobar
sólo los subconjuntos de índices compatibles
con los residuos. En cada \(A_1\) separado se
puede intercambiar el par o dejarlo fijo. Una
acción interna deja fijos los centros y no
intercambia estos tres factores entre sí.

## 2. La energía relativa iguala siempre el suelo

En la Cartan de desplazamiento, los 64 estados
físicos sin masa de \(g^{-1}\) son exponenciales
de momento izquierdo \(p/60\). No hay parte
oscilatoria que añadir a su peso uno. Dado un
ciclo \(C\) de longitud \(n\), la energía
del bloque **relativo**, excluido su promedio,
es
\[
       h_C=\frac1{2\cdot60^2}
       \left[\sum_{i\in C}p_i^2
       -\frac{\big(\sum_{i\in C}p_i\big)^2}{n}\right].
\]
Ésta es la energía del tensor de Sugawara
de \(SU(n)_1\) sobre ese bloque. A nivel uno
el Cartan tiene el mismo tensor (ambos tienen
carga central \(n-1\)); en particular se
puede medir la misma energía después de la
conjugación interna. El modo del promedio
queda en un bosón separado y no oculta ninguna
excitación relativa.

Para cada una de las elecciones del apartado 1,
los momentos seleccionados son una progresión
aritmética de paso \(60/n\), sin saltos.
El recuento exacto es:

| Longitud | Elecciones entre 19 sitios | Pruebas contando los 64 estados | Amplitud máxima menos mínima en unidades de \(1/60\) | \(h_C\) |
|---:|---:|---:|---:|---:|
| 2 | 30 | 1920 | 30 | \(1/16\) |
| 3 | 63 | 4032 | 40 | \(1/9\) |
| 6 | 972 | 62208 | 50 | \(35/144\) |

En los tres pares \(A_1\) las 192 combinaciones
de estado y par tienen también diferencia de
módulo 30 y peso \(1/16\). Para verificar la
progresión basta comprobar los residuos y
los dos extremos; el código calcula además
cada varianza por separado. El peso de la
progresión de longitud \(n\) es
\((n-1/n)/24\), exactamente la energía de
vacío de los modos fraccionarios de un ciclo
de bosones de carga central uno por sitio
([Barron, Dong y Mason](https://arxiv.org/abs/math/9803118)).
El resultado no depende del orden de
las fases (orientación del ciclo).
Los pesos relativos de todos los bloques
menos sus vacíos son no negativos, y se han
igualado a cero **bloque por bloque**.
No se deduce la ausencia de osciladores
restando sólo una suma global.

Un estado de momento de la tabla es autovector
de esos tensores con el mismo valor mínimo
que todos los demás. Por tanto una combinación
lineal o la conjugación dentro de un autoespacio
degenerado tampoco puede generar un componente
excitado. El sector \(g^{+1}\) da los mismos
resultados por CPT. En las dos deformaciones
de la cúspide no se altera el grado de
oscilador del sector primitivo: el bloque
deformado no tiene direcciones fijas y la
rotación no cambia.

El resultado excluye que **eligiendo otra Cartan
del padre, pero sin cambiar esta teoría** se
obtenga una pata primitiva sin masa con un
modo bosónico \(1/6\) ocupado. Incluso los
bloques de tamaño dos y tres de esas
Cartan están en su suelo para dicha pata.
No se afirma que las otras patas del Yukawa
también lo estén. El modelo sirve para
separar un Yukawa auténtico entre sectores
de órdenes \(6,3,2\) a partir sólo de \(2,3\),
de una interacción que de verdad usa a la
vez las tres frecuencias \(1/6,1/3,1/2\).
Para la segunda hay que cambiar un dato
físico, no sólo renombrar los modos de este
ejemplo. No se deduce una dimensión del
espacio-tiempo a partir de este descarte.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_cartan_vacua.

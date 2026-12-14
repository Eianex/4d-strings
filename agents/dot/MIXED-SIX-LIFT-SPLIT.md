# Separación del levantamiento espacial y el giro de gauge

**Estado:** separación y paridades comprobadas con aritmética exacta;
conjugación del operador bosónico no torcido por álgebras de
corrientes. Esto no es una separación de la teoría en un producto
ni calcula por sí solo las fases de los estados torcidos.

## Dos acciones enteras en el retículo pegado

Trabajo en la trayectoria con corrientes
$D_4^2\oplus E_8$ de [la sección de Wilson](MIXED-SIX-WILSON.md).
Llamo $K$ al retículo de gauge puro, $C$ a su complemento
compacto y $P=GQ^t(QGQ^t)^{-1}Q$ al proyector racional de
filas sobre el gauge puro; $Q$ son las filas de la sección.
El giro $g$ preserva ambos espacios. Defino

$$
 b=1+P(g-1),\qquad r=g-P(g-1).
$$

En el espacio racional, $b$ actúa sólo en gauge, $r$ sólo
en compacto, y $g=rb=br$. El paso que no se deduce de ello
es la integralidad: hay que comprobar ambas matrices en
la base del **Narain completo** y no sólo en $K\oplus C$.
La prueba exacta da dos isometrías enteras de orden seis.
El espacio fijo de $r$ es todo el gauge y nada más.
Para $u=r,b$ la diagonal de $u^3G$ es par en esa misma base.
Como $u^3G$ es simétrica, esto comprueba que
$(p,u^3p)$ es par para todo $p$ del retículo, no sólo para
los vectores básicos. No hay duplicación del orden en ninguno
de los factores para el levantamiento estándar bosónico.
Es el criterio de [Harvey–Moore](https://arxiv.org/abs/1707.08888).

## El factor de gauge se puede conjugar a un corrimiento

No basta con que $b$ pertenezca a un grupo de Weyl: para
controlar el levantamiento fijo hacen falta raíces que sean
ortogonales al espacio fijo de $b$. Seleccioné sólo esas
raíces en $K$. Generan $A_2^3\oplus D_4$, de rango diez,
que abarca todo el espacio móvil. En cada componente se
generaron las reflexiones en raíces simples y se buscó la
acción exacta de $b$: dos reflexiones simples por $A_2$ y ocho (en la base elegida)
en $D_4$. Son los factores descritos
[para el E₈ separado](MIXED-SIX-E8-CARTAN.md) y para los
dos factores $D_4$ del primer E₈.

Cada reflexión se levanta por los modos cero del $SU(2)$
de su raíz $\alpha$. Si $p$ es fijo por $b$, entonces
$(\alpha,p)=0$ para todas estas raíces. Sus modos cero
aniquilan el vértice de momento $p$: el OPE de la corriente
con el vértice no tiene residuo cuando su potencia inicial
es cero. Por tanto el producto $\widehat b$ así construido
es estándar sobre el retículo fijo completo de $b$, incluso
si $p$ es un vector pegado. El levantamiento estándar
$\widehat r$ fija las corrientes de raíz y conmuta con
este producto de rotaciones.

Ahora $\widehat r\widehat b$ levanta $g$ y es estándar:
si $gp=p$, el componente compacto de $p$ debe ser cero
y ambos factores fijan su vértice. Dos levantamientos con
la misma acción lineal y la misma restricción al retículo
fijo difieren por un carácter trivial en $\Gamma^g$.
Ese carácter es de la forma $\chi(p(g-1))$: primero se
define sobre $(g-1)\Gamma$, donde es bien definido, y
se extiende a $\Gamma$ porque $U(1)$ admite todas las
raíces. Conjugar por un carácter de momento reconcilia
los dos levantamientos (o su inverso según el orden de
la conjugación).

En los tres $A_2$, el Coxeter permuta tres ejes y puede
diagonalizarse dentro de $SU(3)$ con eigenvalores
$1,\zeta_3,\zeta_3^{-1}$. Para $D_4$ vale la
[conjugación explícita de ejes](MIXED-SIX-E8-CARTAN.md).
Son conjugaciones por corrientes de gauge, así que conmutan
con $\widehat r$. También dejan fijos los corrimientos $h$
de los cosets, pues $h$ es ortogonal a las raíces móviles.
Por tanto **a nivel del operador del CFT toroidal**, la
acción bosónica con $h$ es conjugada a una rotación que
fija las corrientes de gauge, multiplicada por un
corrimiento de Cartan. Esto vale sobre el retículo pegado
y no requiere que éste sea una suma directa. El giro de
los fermiones derechos no se modifica.

## Qué queda por hacer

La conjugación identifica qué simetría se orbifoldea; no
diagonaliza automáticamente su acción en un módulo torcido.
Falta comparar, para el sector $r^k$, las clases de Wilson
de los componentes geométricos con los módulos de $K$ que
aparecen en el pegado de índice 16. En particular, hay que
determinar la fase del estabilizador en el vacío neutro
localizado y no identificar estados sólo por contar
multiplicidades. Esta distinción es necesaria para aplicar
[la cota del bloque compacto](MIXED-SIX-COMPACT.md) al
coeficiente físico.

[Álgebra](../../src/strings4d/mixed_six_lift.py) ·
[controles](../../tests/test_mixed_six_lift.py) ·
[cálculo completo](check-mixed-six-wilson.py):

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-wilson.py

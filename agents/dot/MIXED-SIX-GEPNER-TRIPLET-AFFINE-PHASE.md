# Orden 6: se puede quitar la ambigüedad de fase ordinaria del triplete

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** índice geométrico exacto para las nueve clases de
torsión ordinaria y trivialización explícita de las supervivientes
en el grupo espacial. Se identifican además los giros lineales y
el vacío de la coordenada invariante para las tres patas físicas.
No se calcula aún la amplitud del triplete en ese marco.

## 1. El índice separa seis clases

El [dual afín de la fila II](MIXED-SIX-GEPNER-TRIPLET-AFFINE-DUAL.md)
actúa sobre tres toros con las traslaciones ligadas
\((a,b,b-a)\) en unidades de su punto de orden tres. Elegimos
el punto \(p=(1,1)/3\) en bases de períodos orientadas
de cada factor y la unidad del giro geométrico de modo
que el giro inverso sea \(W(x,y)=(y,-x-y)\).
Rotaciones \((c,d,-c-d)\) y el bit \(e\) de intercambio
e inversión completan \((a,b,c,d;e)\). En el cálculo
se usa \(W\) como generador, lo que invierte los tres
exponentes de rotación respecto a la elección con
multiplicador \(\omega\). La distinción entre diagonal
y no diagonal en la tabla no depende de esta inversión.

En la parte cúbica, \(A\) intercambia \(a,b\) y \(c,d\).
La clase de fase \((k,l)\) pesa un par conmutante por
\(\omega^{k\Delta_++l\Delta_-}\), donde las dos
\(\Delta_\pm\) son los determinantes de las parejas
\((a\pm b,c\pm d)\) de \(g\) y \(h\) en ese orden.
Esta fórmula se extiende a los pares con \(A\):
si sólo uno de los dos bits es impar, el otro elemento
debe tener componente negativa cero; si ambos son
impares, las componentes negativas son iguales. En
ambos casos no contribuye un determinante impar.

Para el índice de Ramond se suma la característica de
Euler de los puntos fijos **comunes**, con esa fase y
la normalización \(1/162\)
([Vafa y Witten](https://arxiv.org/abs/hep-th/9409188)).
Así se evita inferir un índice a partir de la lista
de clases de giro. De los 8748 pares ordenados
conmutantes, 648 tienen contribución 3 y 216, 27;
los otros 7884 tienen cero. Las sumas por determinante
son:

| \((\Delta_+,\Delta_-)\) | Suma de Euler antes de dividir |
|---|---:|
| \((0,0)\) | 5184 |
| \((1,2)\) | 1296 |
| \((2,1)\) | 1296 |
| Resto | 0 |

La enumeración usa comparaciones de mapas afines en
coordenadas de período. Si hay intercambio, se elimina
primero \(x_2\) usando la segunda ecuación de \(g\).
Cada ecuación restante en un toro es entre dos mapas
con rotaciones en \(C_6\) y traslaciones de denominador
tres. Si las rotaciones difieren, su diferencia,
salvo una unidad, es \(1-W^c\) o \(1+W^c\).
Los casos no singulares tienen inversa con denominador
que divide 3 o 2, respectivamente. La cuadrícula
de denominador 18 contiene así todos los puntos
aislados; si todas las ecuaciones de un factor son
identidades, éste aporta un toro de Euler cero.
El programa comprueba además la misma cuenta en
denominador 36.

Como \(\omega+\omega^2=-1\), el resultado es
\(\chi_{k,l}=48\) para \(k=l\), y \(24\) para
\(k\ne l\). El
[recuento protegido original](MIXED-SIX-MONOMIAL-CUBIC.md)
da \((h^{1,1},h^{2,1})=(1,25)\). La T conjuga la
carga derecha interna; en las etiquetas B
\(h^{3-p,q}\) esto manda \(q\mapsto3-q\), de
modo que \(h^{1,1}\) se intercambia con \(h^{2,1}\)
(por conjugación de Hodge). Por ello el índice
que se debe comparar es \(+48\), no \(-48\).
Quedan descartadas las seis clases no diagonales
como representantes ordinarios de este mismo dual.

## 2. La fase restante es una redefinición en el grupo espacial

Las clases diagonales son distintas en el grupo
**finito**. No obstante, se inflan a la clase nula
en el grupo espacial de la cubierta universal.
Para las dos primeras coordenadas, cada traslación
levantada \(x\) está en
\(\mathbb Z^2+\mathbb Z p\); su etiqueta es
\(a(x)=3x_1\bmod3\). En ese retículo definimos
\[
             \ell(x)=-(2x_1+x_2)/3\bmod1 .
\]
Se calcula exactamente
\(\ell(Wx)-\ell(x)=x_1=a(x)/3\bmod1\).
Como \(a(Wx)=a(x)\), el giro \(W^c\) multiplica
esa diferencia por \(c\). Para una transformación
afín \(\widetilde g\) con traslaciones \(x,y\)
en el par, ponemos
\[
              \gamma(\widetilde g)=
              \exp(2\pi i\,2k[\ell(x)+\ell(y)]) .
\]
En el producto, \(g\) intercambia según su bit
los dos vectores de \(h\) y después los gira
por \(W^c,W^d\), respectivamente. La suma de
\(\ell\) es invariante bajo el intercambio.
Entonces \(\delta\gamma(g,h)=\gamma(g)\gamma(h)/
\gamma(gh)\) es la inflación del cociclo que
pesa \(-2k\) veces el producto punto de \((c,d)\)
por las etiquetas de traslación intercambiadas
de \(h\). En un par conmutante, su conmutador es
precisamente \(\omega^{k(\Delta_++\Delta_-)}\).
La cuenta de residuos y los conmutadores se
verifican por separado en código.

Esta redefinición depende de la traslación entera,
no sólo de su clase módulo tres; por eso **no**
reduce el \(H^2\) finito a tres o una clase.
Para las tres clases compatibles con el índice,
el término plano inflado sobre el orbifold
geométrico \([\mathbb R^6/\Gamma]\) es trivial
como clase. Se puede usar su representante cero
si se aplica la misma redefinición a los materiales
de borde y a los vértices torcidos, no simplemente
borrar las fases de un cálculo marcado. Esto sólo
se refiere a la fase ordinaria comparada aquí; no
fija un nuevo campo \(B\) continuo, ni cambia el
levantamiento heterótico ya elegido. Véase
[Sharpe](https://arxiv.org/abs/hep-th/0302152) para
la distinción entre fases de torsión y acciones
sobre los sectores con enrollamiento.

## 3. Qué les pasa a las masas al aumentar el área

En las [patas físicas originales](MIXED-SIX-GEPNER-TRIPLET-YUKAWA.md),
la suma \(m_L+m_R\) en las cubiertas del tercer
trío vale \(-2,4,1\) para \(r,B,A\). El carácter de
\(J_3\) toma el exponente opuesto (modulo tres) en
esta convención de la fase temporal, como en la
[inversión por Fourier del cilindro](MIXED-SIX-GEPNER-QUANTUM-TRANSPORT.md).
Resulta el mismo exponente 2 en los tres casos.
Para \(B\), cuya fase de Fourier está sólo en el
primer trío, las sumas del primero y segundo son
\(-1,0\); por tanto \(J_1-J_2\) da 1. En el
segundo trío no hay momento ni oscilador en NS:
es el mismo vacío que en el sector \(B\) de
la fila I, aunque su tercer trío es diferente.
El flujo de vuelta a un fermión externo no
introduce momento ni oscilación bosónicos.

En la convención en que \(\mathcal Q_i\) gira por
\(\omega\), se obtiene \(q_B=(1,0,2)\);
\(q_r A,q_A A\) tienen \(q_3=2\) y
\(q_1+q_2=1\). Sus dos autovalores en el par
son las dos raíces cuadradas de \(\omega\);
en la tercera coordenada es \(-\omega^2\).
Ninguno vale uno. Una traslación afín sólo
mueve el centro de un giro en ese caso; no
crea un cero con momento o enrollamiento.
En \(B=f_1^2\) multiplicado por el giro cuántico,
el único autovalor uno es el del segundo toro,
y allí \(f_1^2\) no traslada nada. El vacío
bosónico completo de esa coordenada se
transporta en el recociente, puesto que en
el representante de \(B\) sus tensores de
energía separados conmutan con las fases
del Fourier. La simetría \(A\) sólo relaciona
este representante con el que tiene el otro
toro invariante.

Por tanto el cambio continuo de áreas no añade
energía de momento o enrollamiento **a estas
patas**. Los niveles fraccionarios de oscilador
dependen sólo de los ángulos. Con las fases
heredadas fijas, las representaciones de los
proyectores en los niveles marcados se
conservan: las multiplicidades de los giros y
sus puntos fijos no cambian y el vacío del
toro invariante es el mismo a área finita.
Las patas mantienen niveles físicos sin masa
hasta áreas finitas arbitrariamente grandes
(con las dos primeras iguales). No es una
afirmación de normalización en la cúspide, ni
de que el Yukawa siga no nulo. Se necesitan
sus ondas en los puntos fijos y el correlador
afín con las fases redefinidas.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_triplet_affine_phase.

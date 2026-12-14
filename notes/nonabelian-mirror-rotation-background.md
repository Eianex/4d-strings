# Prueba de la rotación del espejo con holonomía discreta

**Estado `symbolic`** para el censo de cargas, **`literature`** para
los índices y la clasificación de las anomalías, y **`heuristic`**
para su alcance en el vacío de cuerda. Convenciones de
[CONVENTIONS.md](../docs/CONVENTIONS.md). Se considera la medida de
los campos sin masa en el punto orbifold con fondo de producto
$\operatorname{Spin}\times\mathbb Z_{36}\times G$, con $G$ el grupo
de gauge conexo. La rotación geométrica es $\rho$. En el testigo de
seis campos se combina con un elemento de $G$ para preservar los
valores de vacío. Los fondos que se levantan al producto permiten
evaluar ambos sobre el mismo sistema.

## Fondo discreto y gravedad

**`symbolic` y `literature`.** La carga fermiónica geométrica $q$ se
mide en treintaiseisavos de vuelta. Se obtiene sumando tres a la
carga del escalar que acompaña al fermión. Los 111 gauginos tienen
$q=-3$, y el dilatino y los dos compañeros de los módulos geométricos
tienen $q=3$. Para una colección de fermiones izquierdos de espín
$1/2$, el índice de dimensión seis tiene un término proporcional a
$A_3=\sum q^3$ para el cubo de la curvatura del giro y otro proporcional
a $A_1=\sum q$ que mezcla esa curvatura con la del espacio-tiempo.
En el gravitino se usa el carácter de un vector-espinor menos su
fantasma espinorial, $\mathrm{ch}(T_{\mathbb C})-1=3+p_1+\cdots$ en
dimensión física cuatro, con $p_1$ la primera clase de Pontryagin.
Al multiplicarlo por $\widehat A=1-p_1/24+\cdots$ los factores del
índice de espín $1/2$ son $3$ en $A_3$ y $-21$ en $A_1$. El gravitino
de carga $-3$ suma por tanto $-81$ a $A_3$ y $63$ a $A_1$.
[Censo de la rotación](nonabelian-mirror-quantum.md) ·
[Índice gravitatorio, arXiv:1308.5669, §4](https://arxiv.org/abs/1308.5669).

Para usar el índice también en la parte finita, se extiende solo el
fondo del giro a un círculo $U(1)_\rho$. El cálculo local del gravitino
coincide con el de 111 espinores izquierdos de carga uno menos 24 de
carga dos: $111-24\cdot2=63$ y $111-24\cdot8=-81$. Como
$\Omega^{\mathrm{Spin}}_5(BU(1)_\rho)=0$, la diferencia de índices
locales cero tiene también anomalía global cero para el círculo.
La igualdad se restringe a su subgrupo discreto. Con $n=36$, las dos
condiciones de Hsieh son
$(n^2+3n+2) A_3\equiv0\pmod{6n}$ y $2A_1\equiv0\pmod n$.
La primera pide que $A_3$ sea múltiplo de $108$ y la segunda que
$A_1$ sea múltiplo de $18$. El cálculo exacto da $A_3=1452492$ y
$A_1=3492$, que satisfacen ambas.
[Hsieh, arXiv:1808.02881, ec. 2.31–2.32](https://arxiv.org/abs/1808.02881) ·
[Reducción del círculo a un subgrupo finito, arXiv:2506.19710](https://arxiv.org/abs/2506.19710) ·
[Bordismo del círculo, arXiv:1910.11277, §3.3](https://arxiv.org/abs/1910.11277).

## Fondos simultáneos de la rotación y de gauge

**`symbolic`.** Si $F$ denota el peso eléctrico como clase de
curvatura sobre el Cartan y $c$ la primera clase de Chern del fondo
$U(1)_\rho$, los términos cruzados del índice continuo son
$c\sum q F^2/2$ y $c^2\sum q^2F/2$. Los gauginos contribuyen al
primero, y su contribución al segundo se cancela entre raíces
opuestas. La traza $\sum q^2 F$ vale cero en las 15 componentes.
Para el primer término, la [forma en cocaracteres](nonabelian-mirror-quantum.md)
prueba que $\sum q F^2/2=36\Lambda_G$ para una clase integral
$\Lambda_G$ de grado cuatro de $G$. La acción de Chern–Simons
asociada se escribe con el producto de clases diferenciales
$36\widehat c\,\widehat\Lambda_G$. En un fondo plano que venga de
$\mathbb Z_{36}$ valen $36\widehat c=0$ y, por ello, el producto
es trivial aun cuando la conexión de gauge tenga curvatura.
[Censo exacto](../tests/test_heterotic_mirror_rotation_anomaly.py) ·
[Clases de grado cuatro, arXiv:1602.02968, teorema 6](https://arxiv.org/abs/1602.02968).

**`literature` y cálculo de bordismo.** La parte cruzada del
bordismo continuo de grado cinco también se anula. Sean
$X=BU(1)_\rho$ e $Y=BG$. La descomposición estable de $X\times Y$
vista por una teoría de homología separa las contribuciones de
$X$, $Y$ y el producto reducido $X\wedge Y$. Los dos espacios
empiezan en grado dos en homología reducida. Como $G$ es conexo,
$Y$ es simplemente conexo. Además $\pi_3(Y)=\pi_2(G)=0$ y
$\pi_3(Y)\to H_3(Y,\mathbb Z)$ es sobreyectivo, así que
$H_3(Y,\mathbb Z)=0$. En el producto reducido no hay término de
bigrado $(5,0)$ en la sucesión espectral de Atiyah–Hirzebruch
para bordismo Spin. En grado total cinco solo queda el de
bigrado $(4,1)$, $H_4(X\wedge Y,\mathbb F_2)$.

El diferencial $d_2$ hacia ese término es dual al cuadrado de
Steenrod $\mathrm{Sq}^2$ con reducción módulo dos. Sea $x$ la
clase de grado dos de $X$ módulo dos y sea $y$ una clase de
$H^2(Y,\mathbb F_2)$. El término $x^2 y$ aparece en
$\mathrm{Sq}^2(x y)=x^2 y+x\,\mathrm{Sq}^2(y)$, pues
$\mathrm{Sq}^1(x)=0$. La primera componente se empareja con
$H_4(X,\mathbb Z)\otimes H_2(Y,\mathbb Z)$ en el origen de
$d_2$. La reducción de $H_2(Y,\mathbb Z)$ sobre
$H_2(Y,\mathbb F_2)$ es sobreyectiva porque $H_1(Y,\mathbb Z)=0$.
Así $d_2$ cubre todo $H_4(X\wedge Y,\mathbb F_2)$. La parte
cruzada tiene por tanto bordismo de grado cinco cero. Esto permite
usar el producto diferencial del índice continuo para la anomalía
mixta de esta medida sin añadir una ambigüedad de torsión que se
extienda al círculo. La restricción a un fondo finito hereda esa
conclusión. Los términos independientes de la rotación pertenecen a
la anomalía de $G$ solo y salen de esta comparación de medidas.
[Diferenciales del bordismo Spin, arXiv:1910.11277, ec. 3.14–3.15](https://arxiv.org/abs/1910.11277).

## Representante del giro con la paridad fermiónica identificada

**`symbolic`.** Las fases prueban también una relación con el
centro del grupo de gauge. Denoto por $(c_0,c_1)$ los pesos de Dynkin
de color, $(l_0,l_1)$ los del factor izquierdo y $(s_0,s_1)$ los del
espectador. La carga de Cartan
$$f(w)=2(c_0-c_1-l_0-2l_1-s_0-2s_1)+T$$
satisface $f(w)\equiv q_B\pmod 6$, con $q_B$ la carga escalar
geométrica y $T$ la carga abeliana del censo. Para probarlo en los
módulos de red, se escribe $f(w)/6=P_1\cdot v_1+P_2\cdot v_2$,
con $P_i$ el momento de gauge de cada factor y
$v_1=(2,2,4,0,0,0,0,0)$, $v_2=(-2,0,0,0,0,0,0,-2)$.
Ambos vectores están en la red $E_8$. Los momentos sin corrimiento
aportan enteros. Sobre cada par de corrimientos de gauge, incluso
con la traslación de Wilson, la congruencia es $f(w)=-h$ módulo seis,
donde $h$ es el ángulo del giro del tercer toro en sextos. En el
levantamiento geométrico del giro, la parte orbital de $q_B$
es múltiplo de seis. La congruencia separa el ángulo torcido de
esa parte, sin un corte en el nivel de momentos de gauge.
[Comprobación de los módulos de red](../tests/test_heterotic_mirror_rotation_anomaly.py).

Sea $\rho_*$ la rotación geométrica seguida por el giro de Cartan
de fase $-f(w)/36$ vueltas. Al actuar seis veces sobre los
escalares da uno y sobre los fermiones da menos uno. En
particular, el gravitino tiene fase $-3$ en treintaiseisavos.
Así $\rho_*$ genera un subgrupo de orden doce cuyo elemento de
orden dos actúa como la paridad fermiónica. La prueba de anomalía
de este subgrupo permite fondos donde se identifica ese elemento
con el de orden dos de Spin. Las cargas del fermión en la nueva
unidad son $(q-f)/3$, enteras e impares. Para los gauginos, se
suman las 96 raíces con su compensación y los 15 gauginos de
Cartan sin ella. El gravitino tiene carga $-1$.

**`symbolic` y `literature`.** Se extiende ahora el fondo a
$\operatorname{Spin}^c$, que usa cargas impares. El gravitino
equivale en la anomalía a 24 fermiones de carga uno menos uno
de carga tres: el índice lineal es $24-3=21$ y el cúbico es
$24-27=-3$. La igualdad local implica igualdad global porque
$\Omega_5^{\operatorname{Spin}^c}=0$. Los índices totales son
$A_1=1164$ y $A_3=60084$. Para $m=6$, las condiciones
$(2m^2+m+1)A_3-(m+3)A_1\equiv0\pmod{48m}$ y
$mA_3+A_1\equiv0\pmod{2m}$ se satisfacen. Este cálculo incluye
los fondos del subgrupo que mezclan el giro y la paridad.
[Hsieh, arXiv:1808.02881, ec. 2.50](https://arxiv.org/abs/1808.02881) ·
[Bordismo Spin-c, arXiv:2011.10102, apéndice A.4](https://arxiv.org/abs/2011.10102).

Quedan por caracterizar los fondos del cociente completo que
mezclan además el giro con el centro de gauge, y el levantamiento
de la simetría sobre los axiones y el vacío fuerte.

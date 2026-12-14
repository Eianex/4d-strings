# La cubierta geométrica que trivializa las líneas de Wilson

**Estado:** construcción de retículos y estabilizadores comprobada con
aritmética exacta. Identifica una presentación para calcular fases;
no se han calculado todavía las fases temporales del levantamiento
combinado ni la amplitud física.

## Una cubierta de índice cuatro sin pegado de gauge

En la trayectoria de radio grande con
[rotación y corrimiento separados](MIXED-SIX-LIFT-SPLIT.md),
$W$ es la red de enrollamiento y $A:W\to K^*/E$ es la
línea de Wilson, donde $E\simeq E_8^2$. Defino
$W_0=\ker A$ y llamo $N$ a la matriz de sus filas en $W$.
La cubierta espacial por $W_0$ tiene cuatro hojas:
$W/W_0=(\mathbb Z/2)^2$. El subretículo $\Gamma'$ del
Narain original con enrollamientos en $W_0$ tiene índice
cuatro. Sus proyecciones de gauge son enteras en $E$.

Se amplía $\Gamma'$ con el dual de $W_0$ en el espacio de
momentos compactos. En filas, su base es $M=N^{-t}L$.
A los levantamientos de $W_0$ les quito su proyección
pura de gauge para obtener filas $D$ con
$DGM^t=1$. $DGD^t=S$ es par e integral, y puedo
restarle una combinación entera de $M$ con matriz
$C$ tal que $C+C^t=S$. Las filas
$U=D-CM$ son isotrópicas. La red de la cubierta
$\Gamma_0=\langle M,U,E\rangle$ tiene Gram

$$
 G_0=\begin{pmatrix}0&1&0\\1&0&0\\0&0&G_E\end{pmatrix}.
$$

Es par, unimodular y tiene una separación **entera** entre
compacto y gauge. La intersección
$\Gamma_0\cap\Gamma=\Gamma'$: en la cubierta todo
enrollamiento está en $W_0$, y queda incluido todo
$\Gamma'$ por construcción. Ambas ampliaciones tienen
índice cuatro respecto de $\Gamma'$.

## La rotación y las traslaciones se hacen geométricas a la vez

A priori la rotación aplica a las filas $U$ mediante
$Ur=TU+HM$, con $T$ la acción sobre $W_0$.
El salto $J=HT^t$ es antisimétrico. El cambio
$U\mapsto U+XM$, $X$ entero y antisimétrico, lo cambia
a $J+X-TXT^t$. Ponerlo a cero sólo resuelve la mitad
del problema: para cada representante $s$ de
$\Gamma/\Gamma'$, hay que exigir también que
$sG(U+XM)^t$ sea entero. Esto quita la traslación en
la coordenada **dual** que de otro modo multiplica
a los estados con enrollamiento. Resolví ambas ecuaciones
juntas, no en bases distintas.

En la base resultante:

- $r$ rota el enrollamiento por $T$, el momento por
  $T^{-t}$ y actúa como identidad en $E$. No hace falta
  acompañar la rotación de un salto entero del campo B.
  Esto no exige que el valor invariante de B sea cero.
- Las cuatro traslaciones están representadas por
  $s\in\Gamma/\Gamma'$. En el cover actúan por una
  traslación espacial y un carácter de gauge $A(s)$,
  **sin** traslación de la coordenada dual. Sus clases
  tienen orden dos y $sr-s\in\Gamma_0$.
- El retículo pegado se recupera mediante el cociente
  libre por estas traslaciones a nivel toroidal. En
  el sector con etiqueta $s$ se parte de $p=x+s$ con
  $x\in\Gamma_0$; proyectar con los caracteres
  $e^{2\pi i,t\cdot x}$ para $t\in\Gamma/\Gamma'$
  deja $x\in\Gamma'$ por autodualidad de $\Gamma$.
  Esto reconstruye exactamente $\bigcup_s(s+\Gamma')=\Gamma$.
  Los representantes pueden escogerse en la red par
  $\Gamma$, de modo que $(s,t)$ es entero y $s^2/2$
  es entero en esta proyección. Para la formulación
  general de estos cocientes por caracteres, véase
  [SciPost Phys. 20, 039, §3](https://inspirehep.net/files/560e412a85dca34fe34ff9b43d2413ee#page=5).

No se debe extender sin más esta proyección del toro a una
traza con $r^k$: hay que determinar el levantamiento conjunto
sobre los sectores con giro y la posible fase mixta.

## Qué traslaciones pueden actuar dentro de un componente

Una traslación de cubierta fija un **componente** de un
lugar fijo afín de $r^k$ si su clase en $W/W_0$ puede
representarse por un período de $W$ en el espacio real
fijo por $r^k$. Por eso el estabilizador es la imagen de
$W^{r^k}$ por $A$, y se calcula con el mismo núcleo entero.
No significa que la traslación fije un punto individual.

Para los órdenes **seis y dos** el estabilizador de
componentes es trivial: se agrupan en órbitas de cuatro.
En **orden tres** el estabilizador es todo
$(\mathbb Z/2)^2$: las traslaciones actúan dentro de
cada componente. Esto explica por qué la proyección
geométrica futura hay que hacerla de dos maneras:
sumar una órbita para las dos primeras familias, y
evaluar el carácter del momento y el gauge en la
otra. La comparación con los [módulos torcidos](MIXED-SIX-MODULES.md)
controla qué momentos deberían sobrevivir, pero no
sustituye el cálculo de las fases.

Siguiente: en el coset de referencia, usar el punto común de
la cubierta y combinar las dos órbitas con el carácter de
la pata de orden tres. Verificar el estabilizador de la
rotación y la fase relativa de los dos momentos antes de
extraer el coeficiente proyectado.

[Algoritmo](../../src/strings4d/mixed_six_cover.py) ·
[controles](../../tests/test_mixed_six_cover.py) ·
[comprobación en Leech](check-mixed-six-wilson.py).

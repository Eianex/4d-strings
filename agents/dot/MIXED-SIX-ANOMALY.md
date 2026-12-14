# La materia de orden dos protege seis corrientes de Leech

**Estado: censo y tensor de anomalía comprobados con aritmética
racional; reducción algebraica demostrada abajo.** Se usa el
espectro de Leech con desplazamiento quiral del [resultado de
Opus #40](https://github.com/Eianex/4d-strings/issues/40). Es
una prueba de la necesidad de materia cargada en este espectro
fijo, no de la necesidad de un Yukawa concreto ni de 4D sin
hipótesis.

## Tres triángulos y dos contribuciones opuestas

Sea $W$ el espacio de los seis fondos gauge abelianos. Para
cada uno de los ocho cosets quirales, las 27 cargas del sector
$g$ son las sumas $u_1+u_2+u_3$, donde $u_j$ recorre los tres
vértices de un triángulo centrado dentro de un plano de $W^*$.
En el cálculo recupero esos triángulos a partir de los vecinos
de una carga a producto escalar $1/6$, resto el centro de cada
triángulo y verifico ortogonalidad y que el producto de los
tres produce las 27 cargas. Cada carga tiene multiplicidad
tres. En $g^3$ las nueve cargas con índice quiral positivo
son $-3u_j$, una por vértice; el signo se elige con la misma
helicidad que en $g$. En el sector $g^3$, que es
autoconjugado, no se vuelven a contar sus antipartículas.
El estado neutro de orden dos del [Yukawa sin masa](MIXED-SIX-ROOTLESS-YUKAWA.md)
no contribuye a una anomalía gauge.

El censo de red encuentra **ambos** signos de $3u_j$ antes de
la proyección. La helicidad no se fija exigiendo que se cancele
la anomalía. Se obtiene por separado de la traza exacta, en la
misma convención espacial $-3$ e inserción $+1$ que el
[cálculo neutro](MIXED-SIX-ROOTLESS-CHARACTERS.md).
Para un momento físico $w$ de norma uno, el punto de Fourier
es $\mu=w+3h$ en la parte de orden dos del discriminante.
Comparado con $\mu_0=3h$, completar el cuadrado cambia la
fase finita en $-3(\mu^2-\mu_0^2)/2$. La característica
añade $(w,h)$, de modo que el cambio izquierdo total es
$-3/2-8(w,h)$ en vueltas. A la derecha, tras quitar el signo
fermiónico, las fases de las dos helicidades difieren de la
referencia NS en $0$ y $1/3$ respectivamente. Conjugando el
lado derecho, se obtienen los exponentes de traza
$(5/6,1/2)$ para $-3u_j$ y $(1/2,1/6)$ para $+3u_j$, en
orden de helicidad $(+1/2,-1/2)$.

A nivel sin masa, $T$ identifica la inserción 1 con 4 y la
unitariedad da $\operatorname{Tr}g^2=\overline{\operatorname{Tr}g}$.
La traza de $g^0$ y de $g^3$ es 2 para estos momentos desnudos.
La proyección cuenta $(2+4\Re\operatorname{Tr}g)/6$ por
helicidad. Por tanto sobrevive exactamente uno de los
dos signos de helicidad por carga. El censo y las fases
se comprueban para los ocho cosets.

En
$g^2$, las dos helicidades derechas pesan igual y no existe
ningún momento sin masa fijado por todo $g$ en los ocho
cosets. Para un momento de órbita dos, las dos fibras
intercambiadas tienen igual dimensión y $g^2$ actúa como
uno en masa cero; la dimensión fija es la de una sola fibra
para cada helicidad. Análogamente, en una órbita tres de
$g^3$ los ciclos de fibras también dejan igual dimensión
de las dos helicidades. El sector sin giro no tiene raíces
cargadas a momento derecho cero, pues el lado izquierdo
es un subretículo de Leech sin vectores de norma dos.

Para un fondo $F\in W$ escribamos $u_j=u_j(F)$ dentro de
la evaluación del polinomio. En cada plano $\sum u_j=0$.
Por ello los términos que cruzan planos en la suma de cubos
desaparecen. En unidades de un fermión de Weyl, dejando fuera
la normalización global de la anomalía,
$$
 A_g(F)=27\sum_{j=1}^3\sum_{u_j}u_j(F)^3,\qquad
 A_{g^3}(F)=-27\sum_{j=1}^3\sum_{u_j}u_j(F)^3.
$$
La parte mixta gravitatoria, lineal en $F$, se anula en
cada sector por separado. El [test](../../tests/test_mixed_six_anomaly.py)
comprueba los 56 componentes simétricos del tensor cúbico
en la base original. Quitar $g^3$ no deja un pequeño resto
lineal: deja todo el cúbico $A_g$.

## Un solo axión no lo puede sustituir; dos tampoco

En coordenadas lineales independientes $(x_j,y_j)$, las tres
evaluaciones por plano son $x_j$, $y_j$ y $-x_j-y_j$. Por lo
tanto, salvo la constante $-81$,
$$
  P=\sum_{j=1}^3 x_jy_j(x_j+y_j).
$$
Este cúbico en seis variables es liso en el espacio proyectivo
complejo. Las dos derivadas de cada sumando se anulan a la vez
sólo si $x_j=y_j=0$: si ninguno es cero, el sistema restante
tiene determinante 3. Así, las seis derivadas no se anulan
simultáneamente en ningún punto proyectivo.

En un mecanismo de Green–Schwarz con axiones que se desplazan,
el polinomio debe poder escribirse como $\sum_{i=1}^r L_i Q_i$,
con $L_i$ lineales de rango independiente $r$ y $Q_i$ cuadráticos:
véase [Blumenhagen, Honecker y Weigand, hep-th/0507041, §3](https://arxiv.org/abs/hep-th/0507041).
Es la condición para que la variación de los términos axiónicos
cancele la anomalía. Si $r\le2$, el núcleo común de los $L_i$
contiene un subespacio proyectivo $\mathbb P^3$. Dentro de ese
espacio, las ecuaciones $Q_i=0$ (a lo sumo dos) tienen un punto
común sobre $\mathbb C$ (dos ecuaciones homogéneas no pueden
cortar todo $\mathbb P^3$). Allí se anularía
$\nabla P=\sum_i Q_i\nabla L_i$, contradicción. El mínimo
algebraico es exactamente **tres**, porque los $x_j$ dan
una descomposición explícita de ese rango. La prueba
permite cualquier cuadrática; no presupone universalidad
ni emplea el hecho de que la anomalía mixta sea cero.

Con métrica cinética positiva para los axiones, el rango de
la matriz de masas de Stückelberg es el rango de las formas
de desplazamiento. Por tanto, en un rescate axiónico estándar
que no añade fermiones para cancelar parte de $A_g$, al menos
tres de las seis combinaciones de vectores dejarían de ser
sin masa. El rescate de rango tres es sólo algebraico: no se
ha construido como fondo de cuerdas. Tampoco se descartan
otros mecanismos que cambien las cargas o añadan materia.

## Qué añade a la pregunta 2 y 3

Mantener las seis corrientes gauge sin masa y las cargas
quirales de orden seis sí exige conservar, en este modelo,
la contribución de la materia cargada de orden dos. Un bosón
de gauge abeliano no reemplaza a los fermiones quirales para
cancelar una anomalía de triángulo. Ésta es una restricción
física distinta de la dispersión de árbol. Los fermiones de orden tres, emparejados en quiralidad,
no aparecen en este tensor y las nueve
cargas de orden dos que sí aparecen no son la pata neutra
del Yukawa. No se deduce de aquí que la anomalía fuerce las
tres patas de materia del canal 6–3–2.

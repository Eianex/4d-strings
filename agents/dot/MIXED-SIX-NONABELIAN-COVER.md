# La cubierta 6–3–2 con giros no conmutantes conserva un solo plano clásico en el espejo

**Estado.** Clasificación de cubiertas regulares y filtro exacto de
mapas armónicos para el encuentro 6–3–2. La aplicación al espejo se
refiere a su acción geométrica lineal en el toro plano, sin inserciones
de momento o enrollamiento. No calcula su Yukawa proyectado.

## 1. La parte no conmutante actúa por traslaciones en la cubierta

Sean \(r,b,a\) las monodromías de órdenes exactos 6, 3 y 2, con
\(rba=1\), y \(G=\langle r,b,a\rangle\) finito. No se supone que
conmuten. La cubierta regular conexa de la esfera de tres puntos,
de grado \(|G|\), tiene género uno por
\[
  2g-2=|G|(1-1/6-1/3-1/2)=0 .
\]
Cada uno de los tres ramificadores tiene puntos fijos en la cubierta.
Elijo uno de \(r\) como origen de la elíptica. En el recubrimiento
universal complejo cada automorfismo actúa afínmente. El cociente
lineal tiene orden seis: la pendiente de \(r\) retiene su orden
exacto (un automorfismo con punto fijo y pendiente uno es la
identidad), y una red plana que admite la rotación de un sexto
es hexagonal. Con \(\zeta=e^{2\pi i/6}\), el origen y la
orientación se pueden elegir de modo que \(r\) multiplique por
\(\zeta\). Es la pendiente o su conjugada la que actúa en las
formas armónicas, no el orden del grupo de todas las hojas.

El núcleo \(T\) de la pendiente actúa por traslaciones libres,
y \(G=T\rtimes C_6\), con la acción de \(\zeta\) sobre \(T\).
En realidad \([G,G]=T\): el conmutador de \(r\) y una traslación
\(t\) es \((\zeta-1)t\), y \(\zeta-1=\zeta^2\) es una unidad.
El cociente por \(T\) es una isogenia no ramificada cuyo blanco
es la [cubierta cíclica](MIXED-SIX-ELLIPTIC-COVER.md), con las
mismas tres pendientes. Véase
[Radosevich y Voight, §2](https://doi.org/10.5802/jtnb.1256)
para la geometría de grupos triangulares euclídeos.

## 2. Qué grupos puede generar ese encuentro con sólo 2 y 3

\(T\) se describe por el cociente de dos redes planas
invariantes bajo \(\zeta\). El anillo
\(\mathcal E=\mathbb Z[\zeta]\) es euclídeo con la norma
hexagonal (en el plano, todo punto se puede aproximar por
un entero de Eisenstein a distancia menor que uno).
Al escalar la red grande a \(\mathcal E\), la pequeña es un
ideal \(I\) y \(T\simeq\mathcal E/I\). En la aritmética que
sólo usa 2 y 3, \(I=(2)^i(1-\zeta^2)^j\). En efecto,
\(X^2-X+1\) es irreducible módulo dos, y
\((1-\zeta^2)^2\) es tres veces una unidad. Así
\(|G|=6\cdot4^i3^j\). Si se pide además que **cada** elemento
de \(G\) tenga orden divisor de seis, las traslaciones quedan
aniquiladas por seis, o sea \((6)\subset I\). Esto limita
\(i=0,1\), \(j=0,1,2\), seis casos:

| \((i,j)\) | Orden total \(|G|\) | Grupo aditivo de traslaciones |
|---|---:|---|
| (0,0) | 6 | trivial |
| (0,1) | 18 | \(C_3\) |
| (0,2) | 54 | \(C_3^2\) |
| (1,0) | 24 | \(C_2^2\) |
| (1,1) | 72 | \(C_2^2\times C_3\) |
| (1,2) | 216 | \(C_2^2\times C_3^2\) |

En cada fila se puede tomar \(r:z\mapsto\zeta z\),
\(a:z\mapsto -z+t\), donde \(t\) genera el módulo \(T\),
y \(b=r^{-1}a\). Cumplen \(rba=1\) y sus pendientes tienen
órdenes 6, 3 y 2 en el orden de las patas. Generan todas
las traslaciones porque contienen \(t=a r^{-3}\) y sus
rotaciones. En el grupo no conmutante más pequeño,
\(T=C_3\), \(\zeta\) actúa como \(-1\) sobre él. La parte de
orden tres de las rotaciones conmuta con todo, de donde
\(G\simeq S_3\times C_3\). En la cubierta, la isogenia al caso
cíclico tiene grado tres. Esto clasifica **grupos de
monodromía**, no seis teorías de cuerdas consistentes.

## 3. El espejo: dos modos de un sexto, pero un solo plano para períodos

Para un blanco geométrico plano, el diferencial de un mapa
clásico levantado a la cubierta es una forma armónica
equivariante. \(T\) actúa trivialmente en todas las formas
armónicas, por ser traslaciones; por tanto la imagen del
diferencial queda en el subespacio fijo de \(T\) en el blanco.
Dentro de éste sólo se permiten las pendientes primitivas
\(\zeta,\bar\zeta\). No basta un autovalor de un sexto de
\(r\): el vector tiene que ser fijo bajo los conmutadores.

En el [espejo no conmutante](MIXED-SIX-PRIME-PLANE.md),
\(A\) de orden dos intercambia las primeras dos coordenadas
y cambia el signo de la tercera, y
\(B=\operatorname{diag}(1,\omega,\omega^2)\),
\(\omega=\zeta^2\). El conmutador \(ABA^{-1}B^{-1}\)
es \(\operatorname{diag}(\omega,\omega^2,1)\). Sólo
la **tercera** recta compleja queda fija. En ella,
\(AB\) tiene autovalor \(-\omega^2=\zeta\). En las
dos primeras coordenadas, por separado, \(AB\) aporta
otro autovalor \(\zeta\), y uno \(\zeta^4\), pero el
conmutador impide que ese bloque lleve períodos clásicos.
Esto separa dos preguntas que el espectro de \(AB\)
por sí solo no distingue.

**Límite:** no se prueba que existan períodos no triviales
para cualquier elección de etiquetas en la recta permitida.
Las componentes sin períodos pueden contribuir mediante
fluctuaciones cuánticas. No se deduce 4D ni se afirma
la existencia o anulación del cúbico físico del espejo:
faltan sus proyecciones y su cálculo de cuerdas.
[Control exacto de las seis filas y del espejo](../../tests/test_mixed_six_nonabelian_cover.py).

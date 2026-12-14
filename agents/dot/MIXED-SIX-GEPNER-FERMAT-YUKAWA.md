# Orden 6: un Yukawa físico no nulo al final del camino de Hesse

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** amplitud de esfera no nula en el punto de Fermat
para las tres marcas derechas del canal de singletes.
Cálculo en cubiertas libres, con pesos y sumas de momento
exactos. Queda sólo el oscilador \(1/2\): los otros dos
factores provienen de momentos de la red. No es una
prueba de constancia del Yukawa bajo la deformación.

En la [realización de partida](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md)
hay un Yukawa físico con tres cuantos \(1/6,1/3,1/2\).
Tras la deformación de Hesse, la
[pata de orden seis en Fermat](MIXED-SIX-GEPNER-FERMAT-R.md)
tiene tres reemplazos sin oscilador en su imagen de flujo
marcada. Esto no implica que al sustituir las patas se
anule la interacción. Exhibimos un reemplazo concreto
también para \(B\), con la misma pata derecha y ningún
oscilador \(1/3\), que sí da un Yukawa con \(r,A\).

## 1. Selección de los tres vértices

Usamos \(B=D_1^2\), \(A=(14)(25)(36)(78)\),
\(r=(BA)^{-1}\). En la terna se fija la fase de \(r\)
como \(-AB_{\rm fase}\), con sumas de fase
\((0,1,2,0,0)\) en sus ciclos; su representante de
fase positiva sería \(2(D_1+D_2)A\).
Las marcas derechas son la unidad del sector \(r\),
\(X_7 X_9\) en \(B\), y la variable fija simétrica
\(U_1=U_2\) en \(A\). La última es la suma invariante
de las tres marcas de par del modelo anterior a Fourier.
La marca \(B\) no pone un factor adicional en sus seis
primeras coordenadas: el \(1/3\) que se veía en la carga
de su ciclo de tres venía ya del giro.
Sean \(X,Y\) los momentos **doblados** izquierdos y
derechos (la carga de cada entrada es \(X/6\) o \(Y/6\)).
Para \(r,A\) usamos las cinco cubiertas
\((14),(25),(36),(78),(9)\); para \(B\), las nueve
entradas simples, ordenadas por trío:

| Pata | \(Y\) derecho NS | \(X\) izquierdo físico | Osciladores izquierdos |
|---|---|---|---|
| \(rJ^{-1}\) | \((1,1,3,1,0)\) | \((3,-1,3,-3,-2)\) | ninguno |
| \(B\) | \((0,2,0;\,0,0,0;\,2,0,2)\) | \((0,0,-4;\,0,0,0;\,2,0,2)\) | ninguno |
| \(A\) | \((3,1,1,1,0)\) | \((-3,1,1,1,0)\) | \(j_{-1}\) en \((78)\), peso \(1/2\) |

En la tabla \(rJ^{-1}\) indica **sólo** el flujo relativo
izquierdo; las tres marcas derechas siguen en \(r,B,A\).
Para \(B\), el estado izquierdo quiral tiene
\(X=(0,0,2;\,0,0,0;\,2,0,2)\). Aplicamos \(G^-\)
en la tercera coordenada para mandar momento \(+1\)
a \(-2\). El aumento \(1/2\) de peso interno y el
cambio de paridad se compensan sustituyendo el vector
Spin(10) por el vacío. No hay rotación de permutación
en \(B\); sus proyecciones cúbicas no cambian porque
la diferencia de momento es múltiplo de tres. Para
\(A\) se aplica \(G_0^-\) de la primera cubierta par
a \(x=3/2\) para obtener \(-3/2\), y se crea
\(j_{-1}\) en \((78)\). El signo impar de \(G_0^-\)
y el signo por el peso nuevo \(1/2\) del oscilador
se cancelan bajo el intercambio \(A\), tal como en el
[cálculo de la fase relativa de rotación](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md#2-proyección-del-estado-no-sólo-de-su-peso).
La variación de peso y paridad acompaña también el
cambio de vector a vacío Spin(10). El caso \(r\) es
uno de los tres estados ya proyectados en el
[cálculo de la pata](MIXED-SIX-GEPNER-FERMAT-R.md).

El peso y carga izquierdos de las tres patas son
\((1,0)\). Los pesos y cargas derechos NS son
\((1/2,1)\); el medio flujo derecho en \(r,B\) da
las dos patas de fermión. Las patas izquierdas son
primarias y no tienen polo con la extensión de
\(E_6\), pues ni su momento ni sus osciladores
tienen componente en la corriente total acoplada
a Spin(10). Se trata de tres singletes genuinos.

## 2. La amplitud en las cinco componentes

La permutación en \(B\) ya es la identidad: las cuatro
componentes de grado dos son esferas con ramificación
en \(r=0,A=\infty\), y tienen dos preimágenes simples
de \(B=1\). En cada una podemos tomar \(s=u^2\).
Cada fase interna cúbica es una traslación nula; el
exponencial de momento de la tabla es el estado de
su módulo trasladado en la cubierta. Se usa el
[método de cubiertas de Lunin y Mathur](https://arxiv.org/abs/hep-th/0006196)
y la normalización \(j(z)j(w)\sim(z-w)^{-2}\).
Las ramas y los cociclos multiplican por factores
no nulos para un vector de momentos dado.

Con el medio flujo de los dos fermiones, en la
cubierta \(c\) de longitud \(\ell_c\) se cambian
\(Y_r\mapsto Y_r-\ell_c\) y \(Y_{B,i}\mapsto Y_{B,i}-1\).
Los pesos y fases globales no bastan como prueba:
para **cada** cubierta las dos sumas son exactamente
\[
  X_{r,c}+X_{A,c}+\sum_{i\in c}X_{B,i}=0,\qquad
  Y_{r,c}-\ell_c+Y_{A,c}+\sum_{i\in c}(Y_{B,i}-1)=0 .
\]
Por tanto los productos de exponenciales no se anulan.
Sólo queda la inserción de corriente en \((78)\).
En la coordenada local \(w=1/u\) cerca de \(A\),
\(r\) está en infinito y las dos hojas de \(B\)
en \(w=\pm1\). La hoja \(X_7\) tiene momento
izquierdo \(+1/\sqrt3\); la otra tiene cero.
Tras sustraer el polo propio en \(A\), el
valor regular es \(-1/(\sqrt3\,b)\), con
\(b=w(X_7)=\pm1\). Es no nulo para cualquier elección
de coordenada de las hojas. El parámetro ramificado
en \(A\) es precisamente \(w\) hasta una escala
no nula, así que no hay término de cambio de
coordenada que lo cancele.

Para ver que la suma de orbifold no cancela ese
resultado, con \(B=D_1^2\) fijo hay tres conjugados de
\(A\) bajo \(H\), y \(r\) queda fijado una vez elegido
\(A\). El conjugado de \(B\) por \(A\) da las otras
tres ternas. Es una sola órbita: su estabilizador
es \(H^+=\langle J,D_1+D_2\rangle\), de orden nueve.
Los estados, incluyendo el oscilador, se transportan
con su acción graduada, no se hace una suma con
signos independientes de las hojas \(X_7,X_8\).
Los seis términos son el mismo correlador de los
estados conjugados. Así el Yukawa físico en Fermat
es no nulo para la terna exhibida.

**Qué establece.** Hay una interacción de los mismos
sectores de partida en los dos extremos, pero la
descomposición en tres osciladores no es invariante:
en Fermat bastan dos momentos de red y una excitación
de orden dos. No se ha identificado una sección del
espacio de estados que dé estas dos amplitudes en
todo \(0\le\lambda\le6\), ni su valor en el sigma
modelo geométrico. Tampoco es una deducción de
4D intrínseca. El espejo de espectros no sustituye
por sí solo estas comprobaciones.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_fermat_yukawa.

# Orden 6: serie exacta de mapas del cúbico geométrico del origen

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: cálculo geométrico y topológico de género cero,
con certificado entero. Se fija un modelo geométrico
factorizado y tres clases localizadas. El resultado
no sustituye la identificación de los vértices
heteróticos ni su normalización física.

## Qué añade al espejo geométrico conocido

El [espejo geométrico identificado por GPT](https://github.com/Eianex/4d-strings/issues/58#issuecomment-7500564523)
permite el encuentro no conmutante 6–3–2. Aquí no se
repite el espectro ni se resuelve su
[comprobación heterótica](https://github.com/Eianex/4d-strings/issues/61).
Se calcula, para las **tres componentes del origen**,
la dependencia de la amplitud topológica con el área:
el término constante no es el único, pero no hay una
sola corrección de área inferior al doble del área
del tercer toro. Se obtiene la serie completa:
\[
 {\cal C}^{A}_{r,B,A}(q)=
 \frac13\sum_{a,b\in\mathbb Z} q^{\,2(a^2-ab+b^2)} .
\]
Aquí \(q\) es el peso formal de un mapa de área igual a
la del tercer toro antes del cociente, según la convención
de integración que explicamos abajo. El \(1/3\) es un
peso de integración orbifold, no la normalización por
la métrica de las partículas.

## Realización y tres clases de entrada

Sea \({\cal E}=\mathbb Z[\omega]\), con
\(\omega=e^{2\pi i/3}\), y \(E=\mathbb C/{\cal E}\).
El blanco es \(X=E^3\) antes del cociente, sin
traslaciones en el blanco ni torsión discreta. La
métrica puede tener igual área en los dos primeros
factores y área independiente en el tercero, y se
puede tomar \(B_{\rm fondo}=0\). Usamos
\[
 t=\operatorname{diag}(\omega,\omega^{-1},1),\qquad
 z=\omega I,\qquad A(x_1,x_2,x_3)=(x_2,x_1,-x_3),
 \qquad B=tz,\quad r=(BA)^{-1}.
\]
Estas matrices preservan la red y son especiales
unitarias. Generan \(G=S_3\times C_3\) con \(r^2=z\),
\(rBA=1\). Sus exponentes de fase en sextos, sin
signo de conjugación adicional, son:
\[
 r:(1,1,4),\qquad B:(0,2,4),\qquad A:(0,3,3).
\]
Cada uno tiene **edad uno**, la suma de las tres
fracciones de fase elegidas en \([0,1)\). Tomamos
en cada lugar fijo la unidad de su componente
conexa que contiene al origen. Es invariante bajo
el centralizador, que no puede mover esa componente
porque actúa linealmente y fija el origen. Con el
desplazamiento por edad, son tres clases de tipo
\((1,1)\) del orbifold. En la notación de la
[cubierta no abeliana](MIXED-SIX-NONABELIAN-COVER.md),
el conjunto fijo común de la terna es discreto; en
las componentes elegidas, es sólo el origen.
En efecto, \(X^A_0\) es \(x_1=x_2,x_3=0\),
y \(X^B_0\) es \(x_1=x_3=0\).

## La aritmética que restringe los mapas no constantes

La cubierta regular de la esfera etiquetada tiene
grado 18 y es otro \(E\). Escribimos \(\pi=1-\omega\)
y \(\zeta=1+\omega=e^{\pi i/3}\). Con origen elegido
en el punto fijo de \(r\), las transformaciones en
esa cubierta pueden escribirse
\[
 r:u\mapsto\zeta u,\quad z:u\mapsto\omega u,\quad
 t:u\mapsto u+p,\quad B:u\mapsto\omega u+p,\quad
 A:u\mapsto-u-p,\qquad p=1/\pi\bmod{\cal E}.
\]
La última igualdad usa \(\omega p=p\) en \(E\). Esto
realiza exactamente los mismos rótulos positivos de
orden \(6,3,2\): las pendientes respectivas son
\(\zeta,\omega,-1\), con la misma red de traslaciones.
La elección de signo de \(p\) puede hacerse por un
isomorfismo del toro. Para los tres puntos marcados
elegimos sus levantamientos \(0\), \(u_B=1/\pi^2\)
y \(u_A=p+u_2\), donde \(u_2\) es cualquier punto no
nulo de \(E[2]\), por ejemplo \(1/2\).

El \(u_2\ne0\) es esencial. El punto \(p\) por sí
solo es fijo tanto por \(A\) como por \(z\); es un
levantamiento de la rama de orden **seis**, no de la
rama de orden dos. Los otros tres puntos fijos de
\(A\) tienen estabilizador exactamente \(C_2\) y se
permutan por \(z\). Análogamente, en
\(\pi u_B=p\ne0\) ningún levantamiento de esa
rama es a la vez fijo de \(z\), así que el
estabilizador de la rama de \(B\) es exactamente
\(C_3\).

Un mapa holomorfo de un toro a otro es afín. En las
dos primeras componentes del blanco, \(t\) rota con
fase no trivial, mientras en la fuente es traslación,
de modo que la equivariancia de la derivada fuerza
que ambas sean constantes. Nuestras tres
inserciones obligan a que esas constantes sean
cero, y \(r\) en el origen fija a cero también
la constante de la tercera componente. Así
\[
 f(u)=(0,0,\lambda u),\qquad \lambda\in{\cal E}.
\]
El tercer multiplicador de \(r\) en el blanco es
\(\zeta\), así que la forma lineal compleja admitida
coincide con la de la fuente. La equivariancia por
\(t\) exige \(\lambda p=0\). Además:

- En la rama de \(B\), la componente fija del origen
  exige \(\lambda u_B=0\); eso equivale a
  \(\lambda\in\pi^2{\cal E}=3{\cal E}\) porque
  \(u_B=1/\pi^2\). Esta condición ya implica
  \(\lambda p=0\).
- En la rama de \(A\), la del origen exige
  \(\lambda u_A=0\); después de matar \(p\), queda
  \(\lambda u_2=0\). Para \(u_2=1/2\) esto es
  \(\lambda\in2{\cal E}\). Cualquier otro punto
  no nulo de \(E[2]\) da lo mismo:
  \({\cal E}/(2)\) es un cuerpo de cuatro elementos.

La intersección exacta es \(6{\cal E}\). Cada
\(\lambda\) de esa red define de vuelta un mapa
holomorfo con las tres evaluaciones requeridas:
la forma afín satisface los tres generadores y
los valores caen en las componentes correctas.
Si \(\lambda=6(a+b\omega)\ne0\), el grado de su
tercer componente en el toro de cubierta es
\(36(a^2-ab+b^2)\); el mapa constante tiene grado
cero. La integral de área sobre la esfera orbifold
es la integral superior dividida por 18, no el
área superior completa. Si \({\cal A}_3\) es
el área del tercer toro de \(X\), el área de un
mapa es \(2(a^2-ab+b^2){\cal A}_3\). En el peso
cinético usual a \(B_{\rm fondo}=0\),
\(q=\exp[-{\cal A}_3/(2\pi\alpha')]\), con
\(\alpha'\) la inversa de la tensión en esa
normalización. En el anillo topológico se puede
leer \(q\) simplemente como la variable de peso
unitario.

## Obstrucciones, proyección y conteo

Hay seis ternas ordenadas de representantes de
\([r],[B],[A]\) con producto uno: para cada
uno de los dos \(B\) y los tres \(A\) hay
un único \(r=(BA)^{-1}\) en la clase pedida.
Forman una sola órbita por conjugación simultánea,
pues generan todo \(G\) y su centralizador común
es \(\langle z\rangle\), de orden 3. Esto fija
los datos de la cubierta regular, salvo ese
grupo residual.

Para un mapa admisible, el tangente holomorfo
tirado a la cubierta es trivial con la misma
acción lineal \(\mathbb C^3\), incluso si el
mapa no es constante. Su \(H^0\) equivarante
es cero: no hay vector común fijo por \(r,B,A\).
En la esfera, el índice orbital del complejo
de deformaciones es \(3-(1+1+1)=0\), por las
tres edades de las inserciones. Entonces el
\(H^1\) equivarante también es cero. Así los
mapas son puntos regulares de dimensión virtual
cero y tienen orientación compleja positiva.
En grado cero esto reproduce
[Fantechi–Göttsche, §§1–2](https://arxiv.org/abs/math/0104207);
la interpretación de grado arbitrario para un
cociente global usa los
[recubrimientos admisibles de Jarvis–Kaufmann–Kimura](https://arxiv.org/abs/math/0302316).

No hay contribución de dominios nodales. Un
árbol de esferas con tres marcas y más de un
componente tiene algún componente con no más
de dos puntos especiales (marcas o nodos),
porque la suma es \(2(V-1)+3\) para \(V\)
componentes. Su cubierta se ramifica a lo
sumo en esos dos puntos; cada componente
conexa de tal cubierta es una esfera. Un
mapa holomorfo desde ella a \(E^3\) es constante.
El componente habría sido inestable como
componente contraído con menos de tres puntos
especiales. Por tanto el conteo anterior no
omite una frontera con mapas positivos.

En el grupo residual, \(z\) actúa sobre
\(\lambda\) multiplicando por \(\omega\) o por
su inverso según la convención de la cubierta.
La órbita de \(\lambda=0\) tiene peso \(1/3\);
para \(\lambda\ne0\) hay órbitas de tres con
estabilizador trivial. Por eso se puede sumar
sobre todos los \(\lambda\) y dividir por tres:
\[
 {\cal C}^{A}_{r,B,A}(q)=
 \frac13+2q^2+2q^6+2q^8+\cdots.
\]
El signo de las contribuciones no se alterna,
y no hay torsión discreta en el caso escogido.
Para \(0<q<1\) la serie theta converge y es
positiva. Esta positividad es del tensor
topológico en la convención de unidades de
los lugares fijos, no un número de Yukawa
canónicamente normalizado.

## Qué se puede extrapolar

Esto es una comprobación del cúbico **topológico**
del espejo convencional y calcula todos sus mapas
para las tres clases concretas del origen. En
un encaje estándar \((2,2)\), los tensores de
tipo Kähler son los candidatos pertinentes para
el Yukawa holomorfo de materia
([Dixon–Kaplunovsky–Louis](https://inspirehep.net/literature/278366)).
No hacemos aquí la identificación de las cargas
y de los vértices físicos de
[la tarea heterótica del espejo](https://github.com/Eianex/4d-strings/issues/61),
la normalización a radio finito, ni la
demostración de que el estado físico use un
oscilador \(1/6\) concreto en vez de simplemente
pertenecer al sector de orden 6.
Tampoco es un mecanismo de cuatro dimensiones
intrínsecas: ya se ha escogido un toro interno
de tres dimensiones complejas.
[Certificados de fases, rótulos y coeficientes](../../tests/test_mixed_six_mirror_origin_theta.py).

# Orden 6: cuatro ternas de cargas y una región sin discos alternativos

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** enumeración exhaustiva de cargas necesarias con
aritmética racional; fibras de momentos y radios de exclusión
exactos. Se identifican puntos que pasan el presupuesto de
momentos y la neutralidad de cargas, no otros Yukawas ya
calculados. Todo se refiere al marco toroidal marcado,
antes del reajuste FI.

El [resultado anterior](MIXED-SIX-A24-ONE-CYCLE-LOCUS.md)
determina cómo la interacción sin masa con las ocupaciones
\(1/6,1/3,1/2\) deja libres sólo las deformaciones de
orden 6, y permite en principio otros discos aislados en las
direcciones transversales. Ahora buscamos esos discos
sin restringirnos a los estados que eran sin masa al
principio. El recuento reduce el conjunto de cargas
posibles a **cuatro ternas** y da un radio de exclusión
explícito alrededor del disco original.

## 1. Censo global de las cargas

Escribimos \(P_d\) para el proyector del bloque de orden
\(d\), \(E_k=P_1+P_k\) para \(k=2,3\) y \(B\) para
la forma de Narain. Como se dedujo por Poisson en la
[prueba de la cota espectral](MIXED-SIX-A24-ONE-CYCLE-GAP.md#2-sectores-torcidos-y-significado-en-el-espectro),
los momentos del sector \(g^{-k}\) pertenecen a
un coset de \(E_k\Gamma\). La proyección del orbifold puede
quitar estados, no añadir otros momentos. Para encontrar
el desplazamiento sin adivinar fases, tomamos en cada
sector un estado de grado cero ya verificado que no
tiene momento en el bloque transversal \(P_k\).
Su momento está enteramente en \(P_1\) y se reconstruye
de su carga \(q\): suma en el ciclo, trece sitios ordinarios
fuera de él y diferencias en las tres parejas restantes.
Este vector es un representante del coset completo. Es
lícito usar un estado de otro grado para identificar el
coset de los posibles momentos del mismo sector.
Para el método general de cosets por Poisson, véase
[Tan, arXiv:1508.04807](https://arxiv.org/abs/1508.04807).

En el lado derecho, una pata sin masa debe estar en su
suelo sin momento fijo derecho. Por tanto los presupuestos
de **norma cuadrada** izquierda fija son
\(T_2=8/9\) para la pata \(g^{-2}\) (suelo \(2/9\) y
cuanto \(1/3\)) y \(T_3=5/8\) para \(g^{-3}\) (suelo
\(3/16\) y cuanto \(1/2\)). Para una carga \(q\), la
parte \(P_1\) es positiva y no cambia con la métrica.
La norma que queda, si la pata es física, debe satisfacer
\[
  B(P_kp,P_kp)=T_k-\|P_1p\|^2\ge 0.
\]
El algoritmo proyecta el coset a \(P_1\), obtiene
una base integral del grupo proyectado mediante Hermite
y reduce la base para la enumeración. La matriz
positiva \(L D L^T\) permite recorrer los enteros
de la elipsoide afín de radio cuadrado \(T_k\) con
límites exactos por raíces cuadradas enteras, sin tolerancias
ni corte arbitrario en coordenadas ascendentes.
Así aparecen **ocho cargas** para \(g^{-2}\) y **dos** para
\(g^{-3}\). Contienen todas las cargas ya verificadas de
estas patas en la capa inicial, y pueden incluir cargas que
no den ningún estado proyectado con el grado buscado.

Las 19 cargas físicas de grado \(1/6\) del sector
\(g^{-1}\) son constantes en toda la familia: su único
bloque fijo es \(P_1\). Se cruzan con las dos listas
anteriores y la suma a cero en \(P_1\) deja justamente
cuatro ternas. Todas usan **la misma carga** para
la pata de grado \(1/2\): en las unidades habituales
\(1/60\), suma \(30\) en el ciclo, \((-30,0)\)
en los últimos dos sitios ordinarios y cero en todo el resto.
La pata de grado \(1/3\) tiene siempre \((-20,20)\) en
esos dos sitios y cero en los once sitios intermedios;
la tabla muestra los componentes que la distinguen.
La carga primitiva queda determinada por las otras dos.

| Suma cíclica de \(g^{-2}\) | Diferencias en las parejas | \(B(P_2p,P_2p)\) | \(B(P_3p,P_3p)\) |
|---:|---|---:|---:|
| \(-60\) | \((20,20,-20)\) | \(1/6\) | \(1/3\) |
| \(0\) | \((-40,20,-20)\) | \(1/3\) | \(1/3\) |
| \(0\) | \((20,-40,-20)\) | \(1/3\) | \(1/3\) |
| \(0\) | \((20,20,40)\) | \(1/3\) | \(1/3\) |

La primera fila corresponde a la interacción ya demostrada.
Las otras tres sólo pasan las condiciones necesarias.

## 2. Fibras exactas y distancia al primer candidato distinto

La forma normal de Smith de la matriz de cargas resuelve
exactamente la parte entera de cada fibra. Damos aquí sus
coordenadas en unidades **físicas**, ya no en \(1/60\).
En el bloque de orden 2 usamos un vector alternante de
amplitud izquierda \(x\) y un vector derecho
\((u,-u,u,v)\) de \(D_4\); la norma es
\(6x^2-3u^2-v^2\). Las fibras tienen la forma
\[
 (x,u,v)=(x_0,u_0,v_0)+
 \left(\tfrac{a}{3},\tfrac{2b+c}{3},c\right),
 \qquad a,b,c\in\mathbb Z .
\]
En el orden de las filas de la tabla, los orígenes son
\[
 (1/6,0,0),\quad (0,1/6,1/2),\quad
 (0,1/2,1/2),\quad (0,1/3,0).
\]
En la primera fila, \(x=\pm1/6\) agota la norma requerida
\(1/6\) justo con \(u=v=0\). Si se mueve la línea positiva
en esa fila, el siguiente \(|x|\) es al menos \(1/2\),
y \(\cosh^2 r_2=6x^2/B\ge9\). En las otras tres, \(x\)
es un múltiplo no nulo de \(1/3\), de donde
\(\cosh^2 r_2\ge2\). El límite menor sí se alcanza en la
aritmética: respectivamente, se pueden tomar
\((1/3,1/6,1/2)\), \((1/3,-1/6,1/2)\) y \((1/3,1/3,0)\).
Son líneas positivas de norma \(1/3\). Una isometría
racional que conmute con \(g\) no puede enviar una de
ellas a la línea marcada de norma \(1/6\): eso exigiría
que el cociente \(2\) fuera un cuadrado racional. Esto
distingue estos **datos de métrica y giro**, no descarta
una dualidad que cambie de marco o de generador.

En el bloque de orden 3 escribimos las dos primeras
entradas izquierdas como \(x,y\), con la tercera
\(-x-y\) y la copia repetida del ciclo; las dos primeras
derechas son \(u,v\) en \(A_2\). La fibra común es
\[
 x,y\in\tfrac16+\tfrac12\mathbb Z,\qquad
 u,v\in\mathbb Z,\qquad
 4(x^2+xy+y^2)-2(u^2+uv+v^2)=\tfrac13.
\]
Si la línea positiva compleja se mueve, \(u,v\)
no pueden ser ambos cero, pues el momento sería de
nuevo puro izquierdo en el punto mejorado. Luego
\(u^2+uv+v^2\ge1\) y
\(\cosh^2 r_3=1+6(u^2+uv+v^2)\ge7\).
El ejemplo \((-5/6,1/6,-1,0)\) alcanza ese valor al
nivel de momentos. Con \(X=6x,Y=6y\) se obtiene la
ecuación \(X^2+XY+Y^2-18(u^2+uv+v^2)=3\), con
\(X,Y\equiv1\bmod3\). Si \(\omega=e^{2\pi i/3}\),
dividir \(X-Y\omega\) por \(1-\omega\) la convierte en
\(N(\alpha)-6N(\beta)=1\) en los enteros de Eisenstein,
\(\alpha\equiv1\bmod(1-\omega)\), \(\beta=u-v\omega\).
Da una descripción de todas las soluciones aritméticas
de esa fibra, útil para clasificar órbitas.

Por tanto, en la región explícita
\[
       \cosh^2 r_2 < 2,\qquad \cosh^2 r_3 < 7
\]
no hay otro valor transversal que permita
la interacción buscada: sólo pueden funcionar
\(r_2=r_3=0\), con ambas direcciones de orden 6 libres
para el análisis. Es un resultado de exclusión global
en esa región, no un argumento infinitesimal que suponga
que ningún estado nuevo puede aparecer.

## 3. Un control independiente en los primeros puntos alternativos

En los tres ejemplos con \(\cosh^2 r_2=2\), dejamos
los otros dos factores en el punto marcado. Calculamos
el subretículo del padre de momento puramente derecho
por núcleo integral en la red pegada: se anulan todos
los momentos izquierdos ortogonales al signo original
y se impone ortogonalidad de \(B\) a la nueva línea de
signo. Enumerar sus vectores de norma derecha dos da
dos componentes de seis raíces de rango dos, es decir
\(A_2\oplus A_2\), con dos direcciones abelianas
derechas adicionales. En el punto marcado da
\(A_2\oplus D_4\), de rango de raíces seis. Los
determinantes de los retículos derechos son 216 y 12,
respectivamente. Al menos en esos puntos concretos,
ni siquiera es el mismo espectro de corrientes del
padre: no se ha repetido el punto mejorado con otro
nombre. Las doce raíces se identifican explícitamente:
seis son las del antiguo \(A_2\), y seis están en el
plano derecho \(x_1-x_2+x_3=0,\ x_4=0\) de \(D_4\),
la parte de orden 6. El nuevo subespacio derecho de
autovalor \(-1\) queda sin raíces y es el centro abeliano
de las corrientes derechas. Como el giro lo refleja,
no puede ser conjugado ahí a una traslación por una
simetría interior de esas corrientes (una simetría
interior fija el centro). Por eso el truco toral con
el que se evaluó el correlador en el punto mejorado
no lo resuelve en estos puntos nuevos.

Hay, sin embargo, una reducción a los dos primos que
sí funciona aquí. \(g^2\) fija el plano de signo y
actúa por un Coxeter en cada \(A_2\) derecho (en el
segundo es el cuadrado de la rotación de orden seis).
A la izquierda, sus únicas rotaciones lineales
son los dos ciclos de tres posiciones de igual
paridad. Las diferencias de coordenadas dentro de un
trío tienen norma dos y son ortogonales al vector
alternante; por eso siguen siendo corrientes de raíz
puramente izquierdas al hacer el boost de signo. Cada
ciclo de tres es un elemento de Weyl interior de su
\(SU(3)\). Se pueden diagonalizar esas acciones
en ambos lados y presentar el **levantamiento bosónico
de la parte de orden tres** como un carácter de red.
No elimina la acción en los fermiones ni el giro de
orden dos. Ofrece un siguiente cálculo concreto:
cocientar primero por \(g^2\) con esa descripción y
evaluar el acoplamiento restante con dos patas
torcidas por \(g^3\), pues \(g^{-1}=g^2g^3\),
\(g^{-2}=(g^2)^2\) y \(g^{-3}=g^3\).

Estos puntos pasan las pruebas aritméticas de momentos
y carga; no se ha calculado allí un correlador. Las
restricciones que faltan incluyen el levantamiento
completo sobre los vacíos torcidos, las fases del
acoplamiento y posibles cancelaciones entre componentes.
Ninguna de las cuentas fija los módulos mediante un
potencial, se extiende automáticamente al vacío FI o
deduce \(D=4\).

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_one_cycle_discs.

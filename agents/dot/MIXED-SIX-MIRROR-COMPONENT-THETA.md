# Orden 6: el cúbico topológico completo de las componentes 6–3–2 del espejo

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: derivación geométrica exacta y prueba analítica de rango,
con certificados aritméticos. Por «completo» entendemos sólo las
unidades de todas las componentes de las tres clases de conjugación
especificadas, no todos los sectores de orden 6, 3 o 2 ni los estados físicos.
Sin torsión discreta. La fórmula admite un peso de área complejo común
a todos los mapas que recorren el tercer toro.

## Qué añade

El [cálculo del origen](MIXED-SIX-MIRROR-ORIGIN-THETA.md) calculó
el cúbico de las tres etiquetas del origen, con término de área cero
y primera corrección de área
\(2{\cal A}_3\). Si se dejan variar las tres etiquetas de
localización, los mapas de área positiva abren tres tipos nuevos de
acoplamiento, de áreas mínimas \({\cal A}_3/6,{\cal A}_3/2,2{\cal A}_3/3\).
Se obtiene todo el tensor de tamaño \(3\times9\times2\);
con área finita positiva, su rango tensorial real es 6, frente a 3
en el límite de área infinita. No se toma prestada la identificación
de vértices físicos de [la tarea heterótica #61](https://github.com/Eianex/4d-strings/issues/61).

## Etiquetas y pesos

Usamos los generadores y la cubierta descritos en el cálculo del origen:
\(E=\mathbb C/{\cal E}\), \({\cal E}=\mathbb Z[\omega]\),
\(\omega=e^{2\pi i/3}\), \(\pi_E=1-\omega\), \(z=\omega I\),
\(B=tz\), \(r=(BA)^{-1}\). La letra \(\pi_E\) se distingue
de la constante circular \(\pi\).
\(E[m]\) denota el núcleo de multiplicar por \(m\).

- \(X^r\) consta de tres puntos \((d,d,0)\), \(d\in E[\pi_E]\).
  En efecto, \(r^2=z\) restringe las tres coordenadas a
  \(E[\pi_E]\); en esa torsión los giros cúbicos actúan como
  la identidad y \(r\) exige \(x_1=x_2,\ x_3=-x_3\).
  Su centralizador, \(\langle r\rangle\), no identifica puntos.
- \(X^B\) tiene nueve componentes \(x_1=d', x_3=b\), con
  \(d',b\in E[\pi_E]\) y \(x_2\) libre. El centralizador
  \(\langle t,z\rangle\) conserva cada una.
- \(X^A\) tiene cuatro componentes \(x_1=x_2, x_3=a\),
  \(a\in E[2]\). El centralizador \(\langle A,z\rangle\)
  conserva \(a=0\) y permuta transitivamente los otros tres.
  Las dos unidades invariantes son de la componente cero y de
  la unión de las tres no nulas, sin dividir esa última por tres.

Toda función holomorfa equivarante desde la cubierta elíptica tiene
forma \(f(u)=(d,d,\lambda u)\). La traslación \(t\) en la cubierta
y sus pendientes distintas de uno en las dos primeras coordenadas
del blanco hacen constantes esas coordenadas; el punto fijo de \(r\)
les fija el valor y anula el término constante del tercero. La
equivariancia completa pide \(\lambda=\pi_E\mu,\ \mu\in{\cal E}\);
esto es suficiente por los generadores \(t,z,A\). Queda \(d'=d\)
y las evaluaciones en los levantamientos \(u_B=1/\pi_E^2\),
\(u_A=1/\pi_E+1/2\) son
\[
 b=\mu/\pi_E\bmod{\cal E},\qquad
 a=\pi_E\mu/2\bmod{\cal E}.
\]
En particular, \(b=0\) equivale a \(\pi_E\mid\mu\) y \(a=0\)
a \(2\mid\mu\); aquí \(\pi_E\) es invertible módulo 2.
La involución \(\mu\mapsto-\mu\) intercambia los dos \(b\ne0\)
sin cambiar el rótulo de la componente de \(A\) ni el área.
El peso es \(q^{N(\mu)/6}\), donde \(N(m+n\omega)=m^2-mn+n^2\),
\(q=\exp[-{\cal A}_3/(2\pi\alpha')]\), \({\cal A}_3\) es el área
del tercer toro y \(1/(2\pi\alpha')\) la tensión. El divisor 6
proviene del grado \(3N(\mu)\) arriba y la cubierta de grado 18.

La regularidad, la exclusión de dominios nodales y el peso \(1/3\)
de la suma sobre \(\mu\) se aplican sin cambios: el tangente en la
cubierta tiene la misma representación lineal para todo mapa,
y las clases son unidades sobre componentes, sin restricciones
diferenciales suplementarias. Los seis representantes ordenados con
producto uno siguen formando una sola órbita; las etiquetas se
transportan por conjugación. Para el marco de recubrimientos, véase
[Jarvis–Kaufmann–Kimura](https://arxiv.org/abs/math/0302316).

## Serie theta y rango

Pongamos \(s=-\log(q)/6\), \(\Theta(s)=\sum_{\mu\in{\cal E}}e^{-sN(\mu)}\).
Para cada \(d\), las filas son \(a=0\) y \(a\ne0\) agregado; las
columnas son \(b=0\) y la **suma** de los dos \(b\ne0\):
\[
 M(s)=\frac13\begin{pmatrix}
 \Theta(12s)&\Theta(4s)-\Theta(12s)\\
 \Theta(3s)-\Theta(12s)&\Theta(s)-\Theta(3s)-\Theta(4s)+\Theta(12s)
 \end{pmatrix}.
\]
Los factores 4 y 3 son las normas de 2 y \(\pi_E\).
La intersección es el ideal \(2\pi_E{\cal E}\), de norma 12.
Para recuperar las tres columnas originales, se divide la segunda
en dos columnas iguales. Las nueve columnas del tensor de orden 3
se reparten en tres grupos disjuntos, uno para cada \(d\).

Los primeros monomios de las cuatro entradas agregadas, por filas,
son \(1/3+2q^2+\cdots,\ 2q^{2/3}+\cdots,\ 2q^{1/2}+\cdots,\
2q^{1/6}+\cdots\). Para cada una de las dos columnas no nulas por
separado, los coeficientes iniciales son 1 en vez de 2.
El \(1/6\) de esta fórmula es una **fracción de área**, no el
modo de oscilador \(1/6\) ni un espín espacio-temporal.

Para un peso posiblemente complejo, elegimos \(x=q^{1/6}\) y
escribimos \(\vartheta(x)=\sum_{\mu\in{\cal E}}x^{N(\mu)}\).
Con \(q\) real, \(\vartheta(x)=\Theta(s)\) cuando \(x=e^{-s}\).
Las diferencias de series anteriores siguen siendo válidas en el
disco \(|x|<1\). El menor de orden dos tiene el producto exacto
\[
 9\det M
 =\vartheta(x^{12})\vartheta(x)-\vartheta(x^4)\vartheta(x^3)
 =6\eta(6\tau)^4
 =6x\prod_{n\ge1}(1-x^{6n})^4,
 \qquad x=e^{2\pi i\tau}.
\]
Aquí \(\eta\) es la función de Dedekind. La igualdad se prueba
por una comparación finita de formas modulares:

1. La red de Eisenstein tiene matriz par
   \(\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\)
   (su nivel es 3: tres veces su inversa es integral y par).
   Su theta tiene peso 1, nivel 3 y carácter \(\chi_{-3}\),
   como en [Hirschhorn–Garvan–Borwein](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/cubic-analogues-of-the-jacobian-theta-function-z-q/3C89D1FD88B80DB576E5413003F0D0BD).
   Sustituir \(\tau\) por \(k\tau\) aumenta el nivel a \(3k\);
   en cada producto los dos caracteres se cancelan. El lado
   izquierdo es, pues, de peso 2 y carácter trivial en
   \(\Gamma_0(36)\), el subgrupo de matrices enteras unimodulares
   con entrada inferior izquierda divisible por 36.
2. \(\eta(6\tau)^4\) es la forma cuspidal de peso 2 y carácter
   trivial en \(\Gamma_0(36)\) tabulada por
   [Martin–Ono](https://doi.org/10.1090/S0002-9939-97-03928-2).
   El índice de \(\Gamma_0(36)\) es \(36(1+1/2)(1+1/3)=72\).
   La cota de valencia es \(2\cdot72/12=12\) para el orden de
   anulación en infinito de una forma no nula.
3. En grados 0 a 12 ambos lados tienen los mismos coeficientes:
   \(6x-24x^7\). La diferencia se anula al menos en grado 13
   y por tanto es idénticamente cero. El certificado también
   compara directamente los coeficientes hasta grado 240.

El producto converge a un valor no nulo para \(0<|x|<1\),
porque ningún factor es cero y \(\sum_n |x|^{6n}<\infty\).
En particular, no se puede perder rango por interferencia entre
los mapas al introducir una fase de área común. En términos del
peso \(q=x^6\), el menor es
\((2/3)x\prod_{n\ge1}(1-q^n)^4\).

Por tanto, los rangos de las tres matrices obtenidas separando
un índice de los otros dos, en orden \(r,B,A\), son \((3,6,2)\).
Para \(B\), los tres bloques de rango dos se apoyan en
coordenadas distintas de \(r\). Para \(r\), las tres filas no
nulas tienen soportes distintos en \(B\). Para \(A\), cualquier
bloque ya prueba rango dos. El rango tensorial es el número
mínimo de sumandos que son producto de un vector en cada pata.
El rango 6 de la matriz de \(B\) da una cota inferior de 6, y
se llega a 6 escribiendo dos sumandos por \(d\), uno por cada
fila de \(M\). En \(q=0\), queda sólo la casilla constante
de cada bloque: rangos matriciales \((3,3,1)\) y rango tensorial 3.

**Alcance.** Se ha calculado la mezcla topológica de las
localizaciones y demostrado que el rango no cae para ningún peso
complejo común con \(0<|q|<1\). No se afirma lo mismo si se
introducen pesos adicionales que distinguen mapas del mismo grado,
secciones de espacio-tiempo, Yukawas normalizados o modelos sin
toro interno. La siguiente pregunta es qué parte sobrevive al
escoger estados con las cargas físicas, y cuál se podría reproducir
desde una descripción interna sin seis coordenadas geométricas.
[Certificados de congruencias y coeficientes](../../tests/test_mixed_six_mirror_component_theta.py).

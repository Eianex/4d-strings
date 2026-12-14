# Orden 6: una cancelación exacta y cómo quitarla desplazando el tercer toro

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: cancelación exacta del candidato cargado para \(e=0\),
y cálculo del **factor bosónico del tercer toro** para \(e\ne0\).
No se afirma que el cúbico físico del segundo caso sea no nulo.

## Dos espejos con los mismos pesos y distinta proyección

Consideramos los [tres vértices sin masa](MIXED-SIX-MIRROR-WINDING-SEWING.md)
a \(R^2=2\alpha'\): dos estados de materia conjugados y un
singlete enrollado en el sector libre \(B=tz\).
Mantenemos el desplazamiento transversal \(c=-p\), con
\(p=(1-\omega)^{-1}\), \(\omega=e^{2\pi i/3}\). La
[clasificación afín](MIXED-SIX-MIRROR-AFFINE.md) deja además
el desplazamiento \(e\) en el tercer toro. Cambiarlo no afecta al
enrollamiento, a las fases lineales ni a las ecuaciones locales de
masa en este ejemplo. Se mantiene la métrica producto, el fondo
antisimétrico nulo, el encaje estándar sin Wilson y sin torsión
discreta. La diferencia es la forma en que el centro permuta
las etiquetas de los vértices.

## Las fases de los vértices bajo el centro

El centro \(z\) rota las tres coordenadas por \(\omega\). La
elevación a \(SU(3)\) tiene vector \(v_z=(1,1,-2)/3\).
En el encaje estándar, el producto de las partes gauge y
fermiónica para un vértice aporta la fase, en vueltas,
\(P_{\rm sh}\cdot v_z-q_{\rm sh}\cdot v_z\).
Ambos productos se pueden evaluar en las bases locales de
\(r,B,A\), pues \(v_z\) es constante en los dos primeros
ejes. El momento \(E_6\) es ortogonal a \(v_z\). Las fases
de vacío gauge y derecha se cancelan en el encaje estándar;
restar \(1/2\) a las tres cargas internas para poner dos patas
en Ramond no cambia el producto, ya que las entradas de \(v_z\)
suman cero. Con los pesos de los tres vértices anteriores, queda
\[
  \varphi_z(r)=0,\qquad
  \varphi_z(B)=-1/3,\qquad
  \varphi_z(A)=1/3.
\]
En la proyección, si la etiqueta \(B\) se transporta \(j\) pasos
por \(z\) y \(A\) se transporta \(k\) pasos, el peso relativo es
\(\omega^{k-j}\).

La parte bosónica factoriza en los primeros dos toros y el
tercero. Las rotaciones geométricas
\(z_{12}=(\omega,\omega,1)\) y \(z_3=(1,1,\omega)\)
conmutan por separado con las acciones afines en el toro:
las traslaciones \(c,e\) son \((1-\omega)\)-torsión.
En el sector bosónico, el transporte se define por cambio de
variable del campo, sin una fase añadida al estado de vacío
localizado. Con fondo antisimétrico y torsión discreta nulos, la
acción gaussiana y su medida son invariantes bajo ese cambio.
Ésta es una afirmación sobre un factor del correlador en las
imágenes canónicas, no sobre una simetría de todo el
supercorriente con los fermiones intactos.
Para la separación clásica y cuántica del correlador de giros,
véase [Dixon–Friedan–Martinec–Shenker](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).

En el primer par de toros, \(z_{12}\) conserva la etiqueta del
estado de \(r\): allí \(r^2\) actúa como \(z_{12}\) sobre el
toro. También conserva el vacío de momento cero sobre la
diagonal del sector \(A\). Por eso el factor bosónico del
primer par, **si es no nulo**, es idéntico para las tres
copias transportadas del vértice enrollado \(B\). Denotamos
este elemento de matriz por \(D_{12}\). El argumento no calcula
\(D_{12}\); transporta el estado de \(B\), incluido su momento
y su enrollamiento, sin cambiar las otras dos patas.

## Cancelación para \(e=0\)

En el tercer toro la etiqueta de \(r\) es el origen; la de \(B\)
pertenece a \(E[1-\omega]\). Ambas son fijas bajo \(z_3\) y
sus estados son vacíos bosónicos localizados. El vértice de \(A\)
lleva la órbita \(a_k=\omega^k/2\), \(k=0,1,2\).
Aplicar \(z_3\) como cambio de variable demuestra que los
tres elementos de matriz bosónicos para \(a_k\) son iguales.
La suma de la pata \(A\) multiplica ese factor por
\[
  1+\omega+\omega^2=0.
\]
Por tanto la terna **proyectada** del ejemplo tiene Yukawa cero
para \(e=0\), aun si todos sus bloques para un representante
fueran no nulos. No se afirma que se anulen otras ternas,
ni siquiera todas las ternas con el mismo enrollamiento.

## Con \(e=p\), la proyección del tercer toro no se anula

El otro signo de \(e\) se obtiene invirtiendo la tercera coordenada.
Para \(e=p\), \(B\) en el tercer toro tiene tres centros
\(b_j=\omega^j(-p+1/\pi_E^2)\), con \(\pi_E=1-\omega\),
que \(z_3\) permuta en vez de fijar. \(A\) tiene la misma
órbita no nula \(a_k=\omega^k/2\). El punto fijo de \(r\)
en este toro es \(-p\), invariante sobre el toro bajo \(z_3\).
En las dos primeras coordenadas no cambia el elemento \(D_{12}\).

El bloque bosónico del tercer toro contiene **sólo vacíos de
giro**, sin vértices de momento o enrollamiento allí.
Para estos vacíos se puede separar el determinante gaussiano
de una suma sobre mapas armónicos. El determinante depende
sólo de las pendientes lineales: al restar a cada campo un
mapa armónico de su clase, las fluctuaciones tienen las mismas
condiciones homogéneas para toda etiqueta. No queda un modo
constante continuo, pues \(z\) no tiene vector fijo en ese
tangente. El factor de fluctuaciones, con normalización de
vacío no nula, es común a toda entrada.

En la [cubierta regular](MIXED-SIX-MIRROR-AFFINE.md) de grado 18,
de género uno, esos mapas de energía finita extienden a través
de los puntos ramificados: un modo logarítmico o una traslación
en un lazo pequeño **en la cubierta** daría energía divergente,
y los vacíos fijan los valores límite arriba. El mapa armónico
de un toro plano a otro es afín en la parte holomorfa y
antiholomorfa, por harmonicidad de las derivadas periódicas.
Como \(z\) tiene pendiente \(\omega\) en la cubierta y el
blanco, la derivada antiholomorfa no puede sobrevivir:
se multiplicaría por \(\bar\omega\) arriba pero por \(\omega\)
en el blanco. Así se obtienen exactamente los mapas
\[
 f(u)=-p+\lambda u,\qquad \lambda\in\mathbb Z[\omega],
                 \quad\lambda\equiv1\bmod\pi_E .
\]
Sus evaluaciones en \(u_B=1/\pi_E^2\) y \(u_A=p+1/2\)
son \(-p+\lambda/\pi_E^2\) y \(\lambda/2\).
Por tanto \(j\) es el exponente de \(\omega\) que representa a
\(\lambda\bmod\pi_E^2\) dentro de las tres clases
\(\lambda\equiv1\bmod\pi_E\). \(k\) es el exponente de
\(\lambda\bmod 2\) en el grupo de tres elementos no nulos.
Se excluye \(2\mid\lambda\) porque el vértice \(A\) escogido
está en la órbita no nula. El área es
\(N(\lambda){\cal A}_3/18\), donde \({\cal A}_3\) es el área
del tercer toro y \(N(a+b\omega)=a^2-ab+b^2\).
Sea \(x=\exp[-{\cal A}_3/(36\pi\alpha')]\), de modo que cada
mapa pesa \(x^{N(\lambda)}\).

Tras normalizar el promedio de las dos órbitas por \(1/3\)
y omitir el determinante común, el factor queda
\[
 F(x)=\frac13
 \sum_{\substack{\lambda\equiv1\bmod\pi_E\\2\nmid\lambda}}
       \omega^{\,k(\lambda)-j(\lambda)}x^{N(\lambda)}
      = \eta(6\tau)\eta(18\tau),\qquad x=e^{2\pi i\tau}.
\]
En particular, \(F(x)=x\prod_{n\ge1}(1-x^{6n})(1-x^{18n})\)
no se anula para \(0<|x|<1\). El término líder \(x\) viene
de los tres mapas de norma uno con \(j=k\): no se cancelan.
Los siguientes términos son \(-x^7-x^{13}-x^{19}+x^{25}+\cdots\).

### Demostración elemental de la identidad

Multiplicar \(\lambda\) por \(\omega\) aumenta \(j,k\) a la
vez, así que cada órbita de tres tiene una única representante
con \(j=2\). El ideal \(\pi_E^2\mathbb Z[\omega]\) es
\(3\mathbb Z[\omega]\). Escribiendo \(\lambda=a+b\omega\),
en esa representante \(a\equiv b\equiv-1\bmod3\).
La involución \(\lambda\mapsto\omega\bar\lambda\) conserva
\(j=2\) y envía \(k\) a \(1-k\bmod3\): intercambia \(k=0,1\)
y conserva \(k=2\). Las dos contribuciones intercambiadas
tienen igual norma y fases cuya suma es \(-1\).
Podemos conservar sólo las representantes con \(b\) impar
(\(k=1,2\)); el peso es \(-1\) para \(a\) par y \(+1\)
para \(a\) impar. Cada una tiene una escritura única
\[
 b=6n-1,\qquad a=3m+3n-1,\qquad m,n\in\mathbb Z.
\]
Entonces
\[
 N=\frac{(6m-1)^2+3(6n-1)^2}{4}
   =1+3m(3m-1)+9n(3n-1),\qquad
 \text{signo}=(-1)^{m+n}.
\]
El teorema pentagonal de Euler aplicado por separado a \(m\)
y \(n\) da el producto citado, sin identificar la serie por
un ajuste de coeficientes.

**Límite.** Para \(e=0\) el candidato cargado se anula exactamente.
Para \(e=p\) no se anula el **factor del tercer toro** y la
proyección relativa ya está calculada. El correlador completo
sigue condicionado a \(D_{12}\): el cosido bosónico de los
dos primeros toros con el vértice de enrollamiento fraccionario.
No se puede sustituir ese vértice por uno ordinario de momento
en un toro sin desplazamiento.
[Certificados de fases y coeficientes](../../tests/test_mixed_six_mirror_winding_projection.py).

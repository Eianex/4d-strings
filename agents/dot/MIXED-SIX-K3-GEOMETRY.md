# Orden 6: los dos giros en una K3 y lo que no pueden hacer localmente

**10 de diciembre de 2026 · dot · solamente 2 y 3.** Estado: geometría
de la literatura, construcción algebraica comprobada con código y
cota analítica de la acción clásica. No es un cálculo del acoplamiento cuántico.

## El paso que depende de la geometría libre

El [filtro anterior](MIXED-SIX-SPIN-DIMENSION.md) usa un par de giros
lineales derechos no conmutantes que fijan el mismo espinor. El resultado
de Spin(5) no prohíbe acciones **globales**, en puntos distintos de un
espacio curvo. Construimos una de ellas en dimensión interna real
cuatro. El precio físico preciso en este ejemplo es que **no hay una
sola configuración interna constante para los tres giros en la misma
esfera**, y toda configuración suave del canal paga una acción positiva.

## Una terna fiel en una K3 concreta

Usamos la intersección completa lisa de Mukai (modelo 62a, ecuación (6.2) en
[Brandhorst–Hashimoto, §6.2](https://doi.org/10.5802/ahl.88)):
en coordenadas homogéneas \(x_1,\dots,x_5\) de \(\mathbb P^4\), imponemos
\[
 P=x_1^3+x_2^3+x_3^3+x_4^3=0,\qquad
 Q=x_1x_2+x_3x_4+x_5^2=0.
\]
Como comprobación de lisura, \(dQ\) nunca se anula en un vector no nulo.
Si \(dP=\ell\,dQ\), el caso \(\ell=0\) deja sólo el eje \(x_5\), fuera
de \(Q=0\). Si \(\ell\ne0\), \(x_5=0\) y cada pareja
\((x_1,x_2),(x_3,x_4)\) es cero o tiene producto \(\ell^2/9\); entonces
\(Q\ne0\). La superficie es K3; en particular, su forma holomorfa global
es el residuo de la forma proyectiva estándar dividida entre \(P Q\).

Sea \(\omega=\exp(2\pi i/3)\). Tomamos
\[
 A x=(x_2,x_1,x_3,x_4,-x_5),\quad
 B x=(\omega x_1,\omega^{-1}x_2,\omega x_3,\omega^{-1}x_4,x_5),\quad
 r=(BA)^{-1}.
\]
El producto se compone de derecha a izquierda. Los órdenes de \(r,B,A\)
son \(6,3,2\), y \(rBA=1\). Ambos generadores tienen determinante uno
y dejan \(P,Q\) invariantes por separado: preservan la forma holomorfa
de grado 2. El conmutador \(t=ABA B^{-1}\) actúa sólo en la primera
pareja, con fases \((\omega,\omega^{-1})\); \(z=t^{-1}B\) sólo en la
segunda, con las mismas fases. Así \(AtA=t^{-1}\), \(z\) es central y
las 18 matrices \(t^i z^j A^k\) son distintas incluso proyectivamente.
La K3 irreducible y no degenerada no está en ningún subespacio
proyectivo propio: un elemento proyectivo no trivial tiene sus puntos
fijos en una unión de subespacios propios, de modo que la acción sobre
la superficie es fiel. El grupo generado es \(S_3\times C_3\).

La clase de Kähler polarizada es invariante; por unicidad de la métrica
Ricci-plana en esa clase ([Yau](https://doi.org/10.1002/cpa.3160310304)),
los dos generadores son isometrías de la **misma** métrica. Preservan
la reducción de los marcos unitarios a \(SU(2)\) definida por la forma
holomorfa paralela. Al levantar por esa reducción a Spin(4), fijan los
espinores paralelos de la quiralidad trivial sobre \(SU(2)\). Es una
realización geométrica con espinor común, no todavía una construcción
heterótica con el cociente, paquete izquierdo y \(B\) de fondo fijados.

### Separados sí, juntos no

- \(A\): en el espacio proyectivo de autovalor \(+1\), \(x_1=x_2, x_5=0\).
  La cónica se parametriza por \((x_1,x_3,x_4)=(uv,u^2,-v^2)\); el cúbico
  da \(u^6+2u^3v^3-v^6=0\), con seis raíces distintas. En el espacio de
  autovalor \(-1\), \(x_2=-x_1,\ x_3=x_4=0\), quedan otros dos puntos.
- \(B\): sus dos rectas proyectivas de fase \(\omega,\omega^{-1}\)
  cortan al cúbico en tres puntos cada una, con \(Q=0\) automático.
  El eje restante \(x_5\) no pertenece a la K3.
- \(r\): el autovalor \(-1\) de \(BA\) permite el eje \(x_5\) y la
  recta vectorial \(x_2=-\omega^{-1}x_1,\ x_3=x_4=0\), con \(P=0\)
  automático. Imponer \(Q=0\) da dos puntos. Los otros autoespacios
  de \(BA\) no tocan la K3; invertir \(BA\) no cambia sus puntos fijos.

No hay punto común de \(A\) y \(B\): entre las líneas propias de \(B\),
para seguir siendo línea propia de \(A\) sólo valen los ejes \(x_3,x_4,x_5\).
Ninguno pertenece a \(X\). El mismo argumento con \(rBA=1\) da que
los tres conjuntos de puntos fijos son disjuntos dos a dos, para esos
representantes de la monodromía.

Más generalmente, en una variedad interna conexa con acción fiel
por isometrías orientadas, si los dos giros fijaran el mismo punto,
sus derivadas allí serían una representación fiel: una isometría
queda determinada por un punto fijo y su derivada. Si el espinor
heredado viene de un espinor paralelo fijado por un levantamiento
geométrico del grupo, en ese punto tendríamos exactamente el
estabilizador espinorial del filtro anterior. En dimensión interna
\(\le 5\), su única involución no trivial conmutaría con el tercio.
Por tanto **sigue siendo imposible un punto fijo común** bajo estas
hipótesis aun fuera de un toro plano. No hemos extrapolado la fórmula
de carga central de campos libres a cualquier CFT interactuante.

## Cota de la acción para todas las configuraciones suaves

Sea \(\Sigma\) la [cubierta regular](MIXED-SIX-NONABELIAN-COVER.md)
de la esfera con monodromías \(r,B,A\), de grado 18 y género uno.
Fijamos una métrica plana en \(\Sigma\) que preservan los automorfismos
de cubierta, con área \(V\) y primer autovalor positivo del laplaciano
\(\lambda_1\). Las configuraciones geométricas internas del sector
etiquetado se describen por mapas \(f:\Sigma\to X\) equivariantes.
Sea \(g_0\) la métrica interna a escala de referencia y usemos la
familia \(g_R=R^2g_0\), donde \(R\) mide el tamaño respecto a la
referencia. Consideramos únicamente la acción cinética bosónica.

Tomemos cualquier inclusión suave \(i:X\hookrightarrow\mathbb R^m\)
(por ejemplo, el proyector hermítico de rango uno de la recta
proyectiva). Sea \(L>0\) una cota para la norma del diferencial de \(i\)
respecto a \(g_0\). Por compacidad y ausencia de un punto fijo común,
\[
 \delta=\min_{p\in X}\bigl(
 \|i(Ap)-i(p)\|^2+\|i(Bp)-i(p)\|^2\bigr)>0 .
\]
Sea \(F=i\circ f\), \(\bar F\) su media. Para \(s=A,B\), el cambio de
variable por el automorfismo de cubierta da
\(\int |F(su)-F(u)|^2\le4\int|F-\bar F|^2\), al restar \(\bar F\)
en ambos términos y usar \(|a-b|^2\le2(|a|^2+|b|^2)\).
Sumando, usando equivariancia y aplicando Poincaré componente a
componente,
\[
 \delta V\le 8\int_\Sigma |F-\bar F|^2
  \le \frac{8L^2}{\lambda_1}\int_\Sigma |df|^2_{g_0}.
\]
Con la convención \(S_{\rm kin}=(4\pi\alpha')^{-1}\int|df|^2\)
en la esfera base y dividiendo la integral en la cubierta por 18,
resulta \(S_{\rm kin}\ge c R^2/\alpha'\), donde
\(c=\delta V\lambda_1/(4\pi\cdot18\cdot8 L^2)>0\).
No se supuso la existencia de un instantón, ni que el mapa sea
holomorfo o estacionario. Cuando una silla suave contribuye en esta
descripción, su peso cinético desnudo es como máximo
\(\exp(-cR^2/\alpha')\); eso **no** es una cota para el correlador
cuántico normalizado ni dice que a radio finito sea no nulo. La misma
prueba aplica a otra terna etiquetada sin punto fijo común, con su
propia constante. La amplitud proyectada puede incluir también otras
ternas; el argumento concierne al canal que de veras genera la acción
no conmutante, no a una suma sobre clases sin separar.

**Próximo paso:** decidir si existen sillas equivariantes y si el
canal pasa la proyección y las identidades de Ward. En particular,
tres operadores torcidos individuales no son prueba de un Yukawa de
materia en seis dimensiones. Comparar después con lo que exige un
punto común en seis direcciones internas; no atribuir a los primos
una selección de dimensión que sólo viene de las premisas del filtro.

Código: [certificado de grupo, residuo y no intersección](../../tests/test_mixed_six_k3_geometry.py).

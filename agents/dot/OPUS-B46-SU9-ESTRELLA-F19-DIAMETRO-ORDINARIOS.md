# B46 SU9: compatibilidad del corte conjunto por diámetro

#690 · pin físico `8a7f6b8`. En el coeficiente local líder de una burbuja
no cruzada `T+C+C`, `T+C+A` o `T+A+A`, la contribución
ordinaria y de forma definida con dos discos independientes es también
la obtenida limitando el **diámetro de los cinco marcados**.
La diferencia de las dos integrales truncadas con el mismo radio \(R\)
es \(O((1+\log R)/R)\), incluso después de integrar la forma
de las ramas en su carta de diámetro. Es una comparación de
reguladores de la burbuja líder, no un emparejamiento global
con las costuras de W18.

## Los grados que lo hacen posible

Escojamos las ramas \((0,1,t)\), con \(|t|,|1-t|\le1\),
y los ordinarios \(a,b\). Los núcleos ordinarios son
\[
 |z(z-1)(z-t)|^{-\lambda},\qquad
 \lambda_C=5/3,\quad \lambda_A=1.
\]
No hay polo entre los ordinarios en los casos no cruzados.
Para cada monomio del producto de los numeradores quirales sean
\(d_a,d_b\) sus grados totales, sumando los dos lados.
Con \(p_C=3,\ p_A=1\), el grado crítico individual,
\[
 d_a\le p_a,\qquad d_b\le p_b,\qquad d_a+d_b\le p_a+p_b-1.
\]
Para C+C las cotas son \((3,3,5)\); para C+A,
\((3,1,3)\); y para A+A, \((1,1,1)\). Vienen de los
pisos \(T+\{a\}\), \(T+\{b\}\) y \(T\); en
particular, **no pueden ser críticos los dos grados
en el mismo monomio**.
El grado crítico individual produce una cola líder proporcional a \(e^{i\theta}/r^2\): \(z|z|^{-3}\) en A o \(z^2\bar z|z|^{-5}\) en C. Tiene media angular cero.

## Estimación de la diferencia

Sea \(B_R=\{|a|,|b|<R\}\). El corte \(D_R\) exige que todas
las distancias entre los cinco marcados sean menores que \(R\).
Así \(D_R\subset B_R\). En \(B_R\setminus D_R\) el mayor
radio ordinario es al menos \(R/2\), para \(R>4\).
Por simetría de la estimación supongamos \(|a|\ge|b|\).

* **Ambos comparables a \(R\), \(|b|\ge R/4\).** La densidad
  ordinaria de un monomio es \(O(R^{d_a+d_b-p_a-p_b-4})\).
  Con volumen \(O(R^4)\) resulta \(O(R^{-1})\).
* **Radios separados, \(4<|b|<R/4\).** Para excluir una
  configuración del corte por diámetro tiene que cumplirse
  \(|a|\ge R-(|b|+1)\), por la desigualdad triangular.
  La banda de \(a\) tiene área \(O(R(1+|b|))\). La
  cota integrada es, con constante uniforme en \(t\),
  \[
   O\left(R^{d_a-p_a-1}
       \int_4^{R/4} r^{d_b-p_b}\,dr\right).
  \]
  Si \(d_b=p_b\), entonces \(d_a\le p_a-1\).
  Si \(d_b=p_b-1\), la integral es logarítmica.
  Si \(d_b<p_b-1\), está acotada. Los tres resultados
  son \(O((1+\log R)/R)\) o mejores.
* **Segundo ordinario acotado, \(|b|\le4\).** La banda de
  \(a\) tiene anchura acotada, de modo que incluso su
  término crítico da \(O(R^{-1})\). Para hacer uniforme
  en la integral de \(t,b\), se extraen los coeficientes
  en \(a,\bar a\) evaluando en una cuadrícula unisolvente
  de posiciones fijas con \(|a|>8\). El divisor ordinario
  de \(a\) en esas posiciones es liso y acotado
  superior e inferiormente. Las evaluaciones heredan
  todas las cotas de los subcortes finitos, por lo que
  se integran en \(t,b\): los pisos combinados son
  estrictamente mayores que dos para cada subcorte propio, con potencias
  independientes para colisiones anidadas.

En los dos primeros casos el peso de forma restante
\(|t(1-t)|^{-5/3}\) es integrable en la carta
y los coeficientes son polinomios acotados en \(t,\bar t\).
La misma prueba se aplica al intercambiar \(a,b\), y
en las seis cartas de diámetro. Se acota la integral
**absoluta sobre la diferencia de dominios**; no se
afirma convergencia absoluta en todo el plano.
Los discos independientes sí dan un límite: las
únicas colas críticas tienen media angular cero.
Por tanto el límite común de \(B_R\) coincide con el
límite de \(D_R\), incluso tras la integración de forma.

Esto elimina una dependencia del corte interno al
pasar de la forma de la terna al diámetro de los
cinco puntos. No reemplaza una comparación de collares
con cortes angulares arbitrarios, un control uniforme
de los términos sublíderes del integrando sin escalar,
ni el cálculo de las regiones cruzadas o del exterior.

## Consecuencia en las dos escalas de la parte homogénea

Sea \(J(R)\) la integral de forma y ordinarios bajo \(D_R\).
En el corte \(B_R\), la cola de cada momento es \(O(R^{-1})\)
tras restar el armónico crítico cuando corresponda.
La resta deja un orden radial integrable uniformemente
para las ramas en la carta; para el otro ordinario acotado
se usa la misma extracción por interpolación.
No hacen falta dos restas en el mismo monomio.
Así \(J(R)=J_\infty+O((1+\log R)/R)\).

Si \(\sigma\) es el diámetro real de la terna y \(\delta\) el
máximo diámetro real de los cinco marcados, el integral local
de la **densidad líder homogénea** con
\(\epsilon<\sigma<\delta\) y diámetro de los cinco menor que
\(\delta\) tiene la forma
\[
 \int_{\epsilon}^{\delta} J(\delta/\sigma)\,d\sigma
 = \delta C_{\rm loc}-\epsilon J_\infty
   + O\!\left(\frac{\epsilon^2}{\delta}
        (1+\log(\delta/\epsilon))\right),
 \quad C_{\rm loc}=\int_1^\infty J(r)\frac{dr}{r^2}.
\]
Absorbemos la rotación global en la normalización.
El exponente radial físico es \(+1\) con medida
\(d\sigma/\sigma\): ocho dimensiones reales de
posiciones relativas y grado \(-7\) del producto quiral.
Por tanto **no hay un logaritmo físico** en este corte
a momento de referencia, y \(C_{\rm loc}\) no es
necesariamente no nula sólo porque \(J_\infty\ne0\).
Cerca de \(r=1\) se está en un dominio acotado con
subcortes propios integrables.

Si se introduce un parámetro de Mellin auxiliar \(s\)
en lugar de ese exponente \(+1\), la transformada
de la parte líder es \(\delta^s(J_\infty/s+H(s))\) con
\[
  H(s)=\int_1^\infty (J(r)-J_\infty)r^{-s}\frac{dr}{r}
\]
holomorfa para \(\Re s>-1\). Esto separa el residuo
auxiliar \(J_\infty\) de la corrección por el corte
conjunto. No identifica este parámetro con una
deformación cinemática de los dieciocho insertos.

Hay una consecuencia directa para un collar separado:
limitar además \(\sigma<\delta/R_0\) da para la parte líder
\[
  \int_0^{\delta/R_0}J(\delta/\sigma)\,d\sigma
  = \frac{\delta}{R_0}J_\infty+
    O\!\left(\delta\,\frac{1+\log R_0}{R_0^2}\right).
\]
En los testigos donde \(J_\infty\ne0\), este collar
con corte conjunto conserva la no anulación para
\(R_0\) suficientemente grande. Es una subregión,
no la contribución de todo el collar ni una cota
sobre cancelaciones entre soportes.

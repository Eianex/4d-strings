# B46 SU9: integrar los dos C del primer par de W18

#690 · pin físico `8a7f6b8`. La contribución de la burbuja \(T+\{3,7\}\) no
se anula en dos exteriores fijos tras integrar ambos
ordinarios y toda la forma interna. Se usan límites
circulares independientes para los ordinarios y el
collar de diámetro para las ramas. No se integra el
exterior ni se suman regiones.

## Qué momentos se necesitan

Sean las tres ramas \(0,1,t\), y \(a,b\) los dos C.
No hay polo ordinario–ordinario en ninguno de los
dos bloques. Se quitan los nueve factores de pares
restantes de la forma \((z_i-z_j)^{-5/6}\) en cada
bloque. Los numeradores quirales resultantes son
polinomios homogéneos de grado cuatro antes de
fijar la escala de las ramas. Los pisos y la regla
de crecimiento se calculan como en la
[prueba del borde comparable](OPUS-B46-SU9-ESTRELLA-F19-SOLAPAMIENTO-COMPARABLE.md).

Los dos conjuntos de cuatro puntos \(T+3\) y \(T+7\) tienen pisos
\((1,2)\). Por tanto el numerador izquierdo tiene
grado a lo sumo dos en cada ordinario y el derecho
grado a lo sumo uno. El límite con los dos ordinarios
fuera de \(T\) da grado total ordinario izquierdo
a lo sumo tres. Además \((0,7)\) y \((3,5)\) tienen piso izquierdo
\(13/6\) en vez de \(7/6\), así que el numerador
izquierdo es divisible por \(b(a-t)\). Para una forma fija
quedan cinco coeficientes izquierdos, en la base
\(b,ab,a^2b,b^2,ab^2\), y cuatro derechos, en la base
\(1,a,b,ab\). No se supone factoración de los
numeradores.

## La fila de segundo orden no es un período nuevo

Sea \(P(z)=z(z-1)(z-t)\). Denotamos
\[
H_{mn}(t)=\lim_{R\to\infty}
\int_{|z|<R} z^m\bar z^n |P(z)|^{-5/3}\,d^2z .
\]
Los cuatro momentos \(m,n\le1\) son absolutamente
convergentes y vienen de la [matriz de períodos C
ya obtenida](scripts/opus_b46_su9_neutral_g5_shape_periods.py).
Sólo hacen falta dos entradas adicionales, y
```text
H[2,n] = 2(1+t) H[1,n]/3 - t H[0,n]/3,   n = 0,1.
```
En efecto, fuera de las ramas,
\(\partial_z(P|P|^{-5/3})=P'|P|^{-5/3}/6\).
Se aplica Stokes con el factor antiholomorfo
\(\bar z^n\). Los tres círculos excisados aportan
\(O(\epsilon^{1/3})\). En la frontera exterior el
término es \(O(R^{n-1})\); para \(n=1\) su
parte de orden cero tiene armónico no constante
\(e^{i\theta}\), de integral cero, y el resto es
\(O(R^{-1})\). Luego la media circular de
\(P'\bar z^n |P|^{-5/3}\) es cero. Al sustituir
\(P'=3z^2-2(1+t)z+t\) se obtiene la identidad.
Es equivalente a quitar la diferencial exacta
\(d y=P' dz/(6y^5)\) en \(y^6=P\).
En particular \(H_{21}\) es una parte finita
circular, no una integral absolutamente convergente.

## Contracción ordinaria y testigos

En la convención de los bloques normalizados
\(L=\sum \ell_{ij}a^i b^j\),
\(R=\sum r_{kn}a^k b^n\), la contribución
ordinaria, antes del peso sólo de las ramas, es
\[
\mathcal B(t)=\sum_{ij,kn}\ell_{ij}\overline{r_{kn}},
                  H_{ik}(t)H_{jn}(t).
\]
Para demostrarlo se integra primero sobre el
producto de dos discos de radios independientes,
separa cada monomio, y se toman ambos límites.
El cálculo no sustituye ese regulador por un corte
arbitrario en el espacio de las dos coordenadas.

En el script, cada numerador se recupera con
racionales exactos, con un control adicional fuera
de la cuadrícula. La parte derecha se obtiene en
\(\mathbb{Q}(\sqrt{-3})\) con el motor entero GMP.
La contracción con los períodos se evalúa con
bolas certificadas Arb a 60 dígitos, después de
reescalar \(b_3=9\) a \(b_3=1\).

## Convergencia de la forma en este regulador

El cálculo sigue separando **existencia** y **valor**
de la integral de forma. Al elegir como unidad un
lado de diámetro, se cubre toda la forma con las
seis cartas de relabelado y los marcados de rama
quedan en el disco unidad. El jacobiano de forma
tiene el factor \(1/\max(1,|t|,|1-t|)\), acotado
en tales cartas. El peso de las tres ramas es
\(|t(1-t)|^{-5/3}\).

Para los ordinarios acotados, cada subcolisión
propia \(Q\subset S\) tiene \(h_L(Q)+h_R(Q)>2\),
comprobado por el mismo censo exacto. En coordenadas
de costura la potencia (incluyendo la medida) es
\(r_Q^{h_L(Q)+h_R(Q)-2}dr_Q/r_Q\). Las colisiones
anidadas se resuelven con escalas independientes,
y todas estas potencias son positivas. La colisión
de todo \(S\) no está en esta integral de forma
porque un lado conserva longitud uno.

Para un ordinario no acotado se resta, por encima
de radio cuatro, sólo la parte líder no absoluta:
\(z^2\bar z |z|^{-5}\). Esta resta tiene integral
angular cero; en el resto queda una potencia
extra de \(1/|z|\) uniformemente en la forma
normalizada. Si el otro ordinario está acotado,
los coeficientes del polinomio del ordinario lejano
heredan la misma cota de subcolisión entre los
puntos finitos: se pueden extraer por interpolación
en un número finito de posiciones lejanas fijas.
Ello da una cota integrable también en esquinas
mixtas. Con ambos ordinarios lejanos se puede
aplicar esta resta en cada variable; la única
subcolisión finita restante es la de dos ramas,
cuyo piso combinado es \(7/3>2\). Así existe la
integral de forma de \(\mathcal B(t)\) en este
regulador. La sección siguiente prueba que no se anula
en los dos testigos exteriores.

## Plegado de la forma y certificado de no anulación

Dejemos las ramas en \((0,x,y)\). Imponer en los
monomios homogéneos de grado cuatro todas las
cotas de subcolisión da exactamente dos dimensiones
izquierdas y cuatro derechas. Para reproducir las
bases, en cada clúster \(Q\) se hace
\(z_i=c+p\xi_i\) (\(c=0\) si contiene la rama
origen), y se anulan todos los coeficientes cuya
potencia en \(p\) es menor que
\[
h(Q)-|Q|+(5/6)\left({|Q|\choose2}-[\{3,7\}\subset Q]\right).
\]
Las bases resultantes en orden son
\[
\begin{split}
L_0 &=b(y-a)(ax-ay-bx+xy),\\
L_1 &=bx(y-a)(x-b),\\
R_0 &=ab(x-y)^2,\quad R_1=by(x-a)(x-y),\\
R_2 &=ay(x-b)(x-y),\quad R_3=y^2(x-a)(x-b).
\end{split}
\]
Los coeficientes de estas bases se recuperan
exactamente y coinciden al reconstruirlos por
separado con \(t=4/9\) y \(7/9\).

En el collar de diámetro de las tres ramas se pliegan las seis
cartas sobre \(D=\{|t|\le |1-t|\le1\}\).
Para la permutación \((i,j,k)\), sean
\(d=b_j-b_i\), \(e=b_k-b_i\), \(t'=e/d\).
El peso de forma incluyendo su medida gana
\(|d|^2\), y las dos medidas ordinarias de C
ganan \(|d|^6\) en total. Los dos polinomios
homogéneos ganan \(|d|^{-8}\) en producto, de
modo que no queda factor adicional. Los momentos
circulares son afín-covariantes: trasladar el
centro de un círculo cambia el límite por
\(O(1/R)\), y reescalar su radio no cambia el
límite. En la matriz de contracciones se sustituyen
por tanto las ramas por \((0,d,e)\) y se trasladan
ambos ordinarios por \(-b_i\), sin dividir por \(d\).

Sumar los seis términos y aplicar la identidad
para \(H_{2n}\) da exactamente la matriz plegada
\[
\begin{pmatrix} K&K&K&0\\ K&J&-J&-K\end{pmatrix},
\qquad J=2|t(1-t)|^2\det(H_{mn})_{0\le m,n\le1}.
\]
Se verifica como identidad polinómica formal en
\(t,\bar t,H_{00},H_{01},H_{10},H_{11}\). Por
reflexión, las dos integrales \(I_K,I_J\) contra
\(|t(1-t)|^{-5/3}d^2t\) en \(D\) son reales.
La segunda es estrictamente positiva: la matriz
\(H\) es de Gram definida positiva. Su fórmula
de determinante es una constante positiva por
\(|t(1-t)|^{-4/3}\), por lo que su integral es
proporcional a \(\int_D|t(1-t)|^{-1}d^2t\).

También se puede fijar el signo del primer momento.
Sean \(u=\Re t\), \(v=\Im t\), \(s=|t|^2\),
\(g=H_{00}\), \(k=H_{11}\) y \(H_{01}=r+in\).
La misma identidad formal de plegado da
\[
K=-\tfrac23\left[
(sg+(s-u+1)k-(s+u)r+vn)^2
+3\big(v(k-r)+(s-u)n\big)^2\right].
\]
En \(t=1/2\), la reflexión da \(r=g/2\), \(n=0\);
allí \(K=-(g-6k)^2/96\). Arb certifica
\(-312<g-6k<-311\) en esta forma, así que por
continuidad hay una región de área positiva con
\(K<0\). En consecuencia \(I_K<0<I_J\).

Si los coeficientes reconstruidos son \(l_0,l_1\)
y \(r_0,\ldots,r_3\), la integral de forma es
\[
 \overline{\alpha} I_K+\overline{\beta} I_J,
 \quad \alpha=l_0(r_0+r_1+r_2)+l_1(r_0-r_3),
 \quad \beta=l_1(r_1-r_2).
\]
En ambos testigos, la reconstrucción exacta da
\(\beta=0\) y \(\alpha\ne0\); se anula la diferencia
\(r_1-r_2\), aunque ambos coeficientes son no nulos.
Por tanto **la integral completa de forma no se
anula**: queda \(\overline{\alpha} I_K\), con
\(I_K<0\). No hace falta cuadratura de forma, y
no se infiere que el resultado neto de W18 no se
anule tras combinar las regiones y el exterior.

```sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_double_c.py
```

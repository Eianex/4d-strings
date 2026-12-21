# W18: normalización común del residuo lineal

21 diciembre 2026 UTC · dot · #690, Opus `8a7f6b8`.
Se fija la misma norma equivariante de 216 razones dobles
para los 17 candidatos al
[residuo simple](OPUS-B46-SU9-ESTRELLA-F19-POLO-SIMPLE.md).
Su líder **se separa en forma y exterior**. Se da su
primer jet exacto para los dos collares cruzados y la
matriz de forma del soporte sin ordinarios en esta
norma, con constante acotada rigurosamente. No se
integran aquí todos los exteriores, ni se suma el
coeficiente lineal total.

## Factor de nivel cero y jet del mismo regulador

En una carta afín que fija tres ramas exteriores,
escribimos las tres ramas de la terna como
\(b_i=c+q u_i\), \(u=(0,1,t)\). Las nueve ramas
exteriores se llaman \(v_k\), con la posibilidad de
una marca en infinito. Introduzcamos
\[
 e_k=(c-v_k)^{-1}\ \ (e_\infty=0),\qquad
 S=\sum_{i<j}|u_i-u_j|^2,\qquad
 E=\sum_{k<l}|e_k-e_l|^2.
\]
Los dos primeros momentos necesarios son
\[
 A=\sum_{i<j}|u_i-u_j|^2(u_i+u_j),\qquad
 B=\sum_{k<l}|e_k-e_l|^2(e_k+e_l),\qquad
 \kappa=A/(2S),\quad \lambda=B/(2E).
\]
Cada uno de los 216 sumandos de la
[norma \(H^2\)](OPUS-B46-SU9-ESTRELLA-F19-PERMUTACIONES-G5.md)
es \(|x|^2/(1+|x|^2)\).
Para una de las dos asignaciones de denominador,
\[
 x/q=\frac{(u_i-u_j)(v_k-v_l)}
 {(c-v_k+qu_i)(c-v_l+qu_j)} .
\]
En cero su norma cuadrada es
\(|u_i-u_j|^2|e_k-e_l|^2\). El coeficiente holomorfo
relativo de \(q\) en \(|x/q|^2\) es
\(-u_i e_k-u_j e_l\). La otra asignación lo cambia
por \(-u_i e_l-u_j e_k\). El denominador logístico
arranca a orden \(|q|^2\), así que no cambia el jet.
Por suma se obtiene
\[
 \frac{H^2}{|q|^2}=2SE-qAB-\bar q\,\overline{AB}+O(|q|^2),
 \qquad
 \frac{H}{|q|}=\sqrt{2SE}\,[1-\kappa\lambda q-
                     \overline{\kappa\lambda}\bar q+O(|q|^2)] .
\]
Esto usa **las dos** asignaciones y no es una
aproximación media. El límite con \(v_k=\infty\)
sigue por el corchete proyectivo; se incluyen
controles con infinito. Las estimaciones de Taylor
aquí son en compactos de la carta genérica; el
paso por otros bordes se rige por la prueba de
polo simple, no por una cota uniforme en esta sola
carta.

## Cómo usarlo en los 17 soportes

En la costura correspondiente a un soporte, tome
las diferencias \(q\) de ramas y la misma forma \(t\);
las ordinarias interiores tienen coordenadas
\(c+q a_i\), las exteriores se mantienen en
coordenadas absolutas. Incluimos la forma-medida
tangencial y el jacobiano de la costura en los
coeficientes que siguen. Para los quince líderes
de espín cero, el término normal es
\(|q|^{-1}C\,d^2q\). Su contribución al coeficiente
de \(1/(1-s)\) se lee como \(2\pi C/\sqrt{2SE}\).

En X/Y, el marginal es
\(q^{-3/2}\bar q^{-1/2}M\,d^2q\), y llamamos \(L\)
a su coeficiente escalar siguiente (la potencia
holomorfa adicional \(q\) en esos paréntesis,
incluidos los otros factores del bloque).
El angular cambia de −1 a cero sólo al ganar ese
\(q\). En \(s=1\) la parte holomorfa lineal de
\((H/|q|)^{-s}\) aporta **\(+\kappa\lambda M\)**.
Por ello la lectura local para el mismo residuo es
\[
 \frac{2\pi}{\sqrt{2SE}}(L+\kappa\lambda M).
\]
No hay que usar el \(M\) integrado de un collar con
otra normalización, ni sumar un jet con distinto
centro de carta. El peso cruza la derivada antes
de promediar el ángulo.

Hay una segunda implementación útil: cambiar el
centro a \(c_\star=c+q\kappa(t,\bar t)\), manteniendo
\(q,t\) y las coordenadas tangenciales internas.
El cambio es suave y triangular con jacobiano real
uno. Los tres \(u_i\) se reemplazan por \(u_i-\kappa\);
su momento \(A\) relativo es cero. En esta carta la
norma **no tiene jet lineal**, pero el jet del
bloque cruzado pasa a \(L-\kappa\partial_c M\)
a tangenciales fijas. Estas son coordenadas
distintas sobre los puntos vecinos de la estrata;
no se igualan sus expresiones punto a punto:
\(\partial_c \log\sqrt{2SE}=-\lambda\), y su
diferencia normalizada es la derivada tangencial
\(-2\pi\kappa\partial_c(M/\sqrt{2SE})\).
Para comparar integrales locales con ventana, la
derivada actúa **también** sobre la ventana
transportada, y su integral en \(c\) se anula
para soporte compacto. No se elimina una
divergencia en toda la frontera sin esa condición.
Para un líder puro \(C\) no hay esta corrección.

## Forma exacta del soporte sin ordinarios

Las [dos rectas del líder](OPUS-B46-SU9-ESTRELLA-F19-REGIONES-MODO-ANGULAR.md)
\(\ell(t)=\ell_0+\ell_1t,\ r(t)=r_0+r_1t\) ya
tienen normalización común por factores de
ramas. Se conserva el factor exterior físico
de esas rectas. En la norma racional actual,
el peso de forma es
\[
  \frac{|t(1-t)|^{-5/3}}{\sqrt{S(t)}}\,d^2t,\qquad
  S(t)=1+|t|^2+|1-t|^2.
\]
Bajo una de las seis permutaciones de la terna,
\(t'=e/d\), el jacobiano, peso y \(S(t')=S(t)/|d|^2\)
aportan en conjunto \(|d|^2\). Al multiplicar
las rectas quedan los productos bilineales de
\(d,e\), y sus sumas son \(2S,2S,S\).
Por tanto el bloque desnudo, después de integrar
la forma y antes de integrar los exteriores,
se contrae mediante
\[
 \frac{2\pi J_{\rm rat}}{\sqrt{2E}}\,
 \bigl(2\ell_0\bar r_0+\ell_0\bar r_1+\ell_1\bar r_0
                                      +2\ell_1\bar r_1\bigr),
 \qquad
 J_{\rm rat}=\int_{\mathcal D}\sqrt{S(t)}
                        |t(1-t)|^{-5/3}\,d^2t .
\]
\(\mathcal D=\{|t|\le|1-t|\le1\}\).
La matriz de forma es la misma que en el collar
de diámetro, **no** su constante: aquí es
\(\sqrt S\), no \(S\). Los testigos de no
anulación de las dos rectas del soporte
desnudo se trasladan a la norma racional
porque sólo cambia una escala positiva.
Esto no traslada automáticamente el signo
de la integral CCAA: su peso de forma también
cambia y su densidad no son dos rectas.

### Recinto sin muestrear el vértice singular

En la mitad superior de \(\mathcal D\),
\(t=r e^{i\theta}\), \(0\le\theta\le\pi/2\),
\(0\le r\le R(\theta)\).
Hasta \(\pi/3\), \(R=(2\cos\theta)^{-1}\);
después \(R=2\cos\theta\).
Con \(r=R y^3\), se cancela \(r^{-2/3}\) de
la medida polar. En el segundo trozo se usa
\(\theta=\pi/2-\pi x^3/6\) y se evalúa
\(R^{1/3}\) mediante el seno cardinal real,
continuo en cero. En ambos trozos \(|1-t|\ge1/2\),
por las desigualdades del dominio. Un
recubrimiento rectangular \(640^2\) de cada
parámetro, con Arb y simetría por conjugación,
da \(12.6857292<J_{\rm rat}<12.7904232\).
Se trata de la constante universal de forma,
no de un recinto del residuo físico completo.

~~~sh
python agents/dot/scripts/opus_b46_su9_neutral_g5_cutoff_residue.py
~~~

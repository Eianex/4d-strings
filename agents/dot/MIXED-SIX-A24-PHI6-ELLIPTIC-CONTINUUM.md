# Orden 6: el Yukawa localizado acopla a una torre de momento quinto

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** momento, capas y datos de proyección comprobados
con aritmética exacta; amplitud de esfera por el álgebra
de vértices y el campo libre reflejado. Límite espectral
a árbol del fondo sin FI, no del vacío reajustado.
No es una derivación de 4D.

En la [prueba del radio](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS-WARD.md)
el acoplamiento 4D de momento quinto cero cae como
\(R^{-1/2}\) a gravedad 5D fija. Ahora sustituimos la
pata de orden 3 por un escalar con momento quinto.
Una sucesión de tales estados pasa la proyección y
sigue acoplándose al par localizado. La disminución
por estado se compensa, en una banda de momentos,
con el aumento de su densidad. Esto comprueba una
distinción física: el modo cero se diluye, pero el
canal no se apaga al nivel del continuo de árbol.

## 1. Subtorre compatible con las dos reflexiones

Sea \(a=n_+/3=(s+c)/3\) el [vector integral primitivo](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS-WARD.md)
en la recta del momento que se aligera. Para \(m\ge1\)
tomamos \(\ell_m=2ma\). En \(g^{-2}\) este vector está
fijo y \(Q+\ell_m\) pertenece a la fibra afín original:
se obtiene con el vértice genuino de red \(V_{\ell_m}\)
sobre \(Q\); las partes de momento en el complemento
y los modos marcados no cambian. \(g\) invierte \(\ell_m\)
y el par de \(Q\) sigue teniendo longitud dos. \(g^2\)
tiene fase uno sobre la recta nula: como \(g\) intercambia
\(V_{\ell}\) y \(V_{-\ell}\), el producto de las dos fases
se fija por el coeficiente de identidad en su OPE. Al
invertir el orden no cambia ese coeficiente porque los
momentos son nulos y el vértice tiene espín conforme cero.
Por covariancia
del vértice también es uno el cambio de la fase del
estabilizador de la pata torcida \(Q\). Como circunvala
la misma órbita, el proyector elige una línea física
como antes. No necesitamos que ésta agote la torre.

En \(g^{-1}\) y \(g^{-3}\) el vector
\(d=ma\) se refleja, y en ambos casos
\(\ell_m=d-g^{-k}d\). Esto hace que el cambio de
momento de \(Q\) no cambie el rótulo apareado de
las patas reflejadas. En el álgebra torcida, los
operadores de modo cero \(U_v\) son unitarios salvo
la elección de cociclo unitario. Mover el vértice
\(V_d\) alrededor del vacío aplica \(g^{-k}\) a
su carga. Al quitar el factor escalar y los
modos de Heisenberg, la identidad de monodromía
relaciona \(U_{g^{-k}d}\) con \(U_d\) por un escalar
unitario y la fase de momento fijo de \(d\).
Aquí \(E_kd=0\), así que la segunda fase no depende
de la pata y \(U_{(1-g^{-k})d}\) es escalar de
módulo uno. Esta es la relación que define el
subgrupo de monodromía (véase
[Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315));
se usa sólo en el plano libre reflejado y con
un vértice de la red completa. No se presupone
que el retículo factorice sin pegado ni se
concluye que todas las frecuencias primitivas
pasen el mismo test.

Los aumentos de peso son iguales:
\[
 k_m=\frac{2\sqrt6\,m}{3R},\qquad
 \|(M_R\ell_m)_L\|^2=\|(M_R\ell_m)_R\|^2=k_m^2.
\]
\(k_m\) es el momento en las unidades de red
en las que \(h_{\rm mom}=p^2/2\); el momento
físico es \(k_m\sqrt{2/\alpha'}\).
La masa 4D se obtiene con \(\alpha' M^2=2k_m^2\).
Elegimos \(Q\) como escalar NS y \(P,A\) como
fermiones Ramond, para no extrapolar una
polarización Ramond 4D sin masa a momento
quinto no nulo. Con el supercompañero de
\(Q\), la carga interna NS es
\((-1/3,-2/3,0)\), y sumada a las de los dos
Ramond da cero. En los dos planos activos
su componente es \(h_i=\theta_i-1\).
Los términos \(\psi_i^-\partial Z_i\) y
\(\psi_i^+\partial\bar Z_i\) del supercorriente
tienen exponentes \(\theta_i-1-h_i=0\) y
\(-\theta_i+h_i=-1\); no hay polo de orden dos.
En el plano derecho fijo y en el espacio
exterior, las contracciones de momento también
dan a lo sumo un polo simple. El vértice NS
sigue siendo primario; el balance con el
momento exterior sitúa el escalar sobre su
capa de masa. En el punto de momento quinto
cero, intercambiar qué pata es escalar es
la misma interacción supersimétrica.

## 2. Depende del momento por un factor gaussiano

En el plano que cambia de radio las dos patas
reflejadas son vacíos, y \(Q+\ell_m\) inserta
el exponente de carga \(M_R\ell_m\). Los
demás bloques conservan el valor de \(m=0\).
Entre los vacíos reflejados, cambiar el orden
normal de la base entera del vértice a
osciladores semienteros cambia la contracción
por
\[
  \sum_{r>0,\ r\in\mathbb Z+1/2}\frac{x^r}{r}
 -\sum_{n\ge1}\frac{x^n}{n}
 =2\log(1+\sqrt x)\ \xrightarrow{x\to1^-}\ \log4 .
\]
En una quiralidad de carga \(p\) queda
\(\exp[-p^2\log4/2]=2^{-p^2}\), además del
modo cero anterior que sólo da fase. Es el
mismo mecanismo de orden normal que
[Satoh y Sugawara, arXiv:2203.05841, §5.4](https://arxiv.org/abs/2203.05841)
usan en un modelo distinto con reflexión
quiral; aquí las dos quiralidades contribuyen.

En el canal con oscilador de signo, el
oscilador de \(A\) está en el complemento del
plano y ve el mismo momento de \(Q\) que antes.
Las órbitas de \(Q\) y \(A\) tienen longitudes
dos y tres; las seis parejas forman una sola
órbita diagonal. Al usar las sumas físicas
normalizadas, las fases del levantamiento se
compensan por la invariancia del correlador,
de modo que la semilla y sus imágenes suman
en vez de cancelarse. Hay el mismo factor
\(\sqrt6\) que para \(m=0\). Así el valor de
esfera con dos puntos unitarios, omitiendo
la cinemática exterior de los dos espinores,
satisface
\[
  |C_m(R)| = |C_0|\,2^{-2 k_m^2}.
\]
En particular no es una expansión a momento
infinitesimal ni un supuesto de no anulación
de un bloque desconocido.

## 3. Una banda de momento conserva peso espectral

A acoplamiento 5D fijo, la longitud crece
como \(\mathcal L_0 R\) y cada modo
canónico lleva el factor \(\kappa_4\).
Absorbiendo las unidades de cuerda en la
normalización de \(\kappa_5\), para una
función continua \(f\ge0\) con soporte
compacto en \(0<k<\infty\), la subtorre da
\[
 \sum_{m\ge1}|Y_{4,m}|^2 f(k_m)
 \ \xrightarrow{R\to\infty}\
 \frac{3\kappa_5^2|C_0|^2}{2\sqrt6\,\mathcal L_0}
 \int_0^\infty 2^{-4k^2} f(k)\,dk .
\]
La fórmula usa una suma de intensidades de
estados ortogonales, no suma coherente de
fases no calculadas. La forma de la densidad
es fija; signos y posiciones de los perfiles
localizados requieren los caracteres con
resolución de los lugares fijos. El límite es
positivo para cualquier banda con \(f\) no
idénticamente cero. No es un cálculo de un
ancho de desintegración o de una sección
eficaz completa: se ha retirado la cinemática
exterior y sólo se cuenta la subtorre
certificada.

Esto muestra un canal localizado del fondo
de árbol que no se confunde con un Yukawa
de tres hipermultipletes de un volumen 5D.
El [resultado condicionado de volumen](https://github.com/Eianex/4d-strings/issues/175)
no lo excluye. Falta seguir las correcciones,
posibles mezclas y condiciones de consistencia
del vacío con FI al llegar al continuo.
Ni la torre ni este acoplamiento seleccionan
por sí mismos cuatro dimensiones intrínsecas.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_continuum.py](../../tests/test_mixed_six_a24_phi6_elliptic_continuum.py).

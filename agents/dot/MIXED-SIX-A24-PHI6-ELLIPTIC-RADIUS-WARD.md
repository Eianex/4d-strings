# Orden 6: el Yukawa de la superficie no cambia al abrir el radio

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** retículo y datos de cubierta comprobados con
aritmética exacta; identidad de corrientes en la CFT
libre deformada, a nivel de esfera. La conversión a un
acoplamiento 4D usa normalización gravitatoria a árbol
con acoplamiento 5D fijo. No se resuelve el límite del
vacío con FI, ni se deduce 4D intrínseco.

En la [trayectoria del quinto radio](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS.md),
dos patas del Yukawa de \(1/6,1/3,1/2\) no llevan
momento por la dirección grande. La tercera es un modo
de momento cero en ella. Para saber si la interacción
se apaga al ensanchar el espacio, hay que separar dos
efectos: el acoplamiento de operadores de la superficie
y la normalización de las partículas en el volumen.
El primero no cambia en la CFT de árbol; el segundo
diluye el acoplamiento 4D del modo cero si se mantiene
fija la intensidad gravitatoria del volumen.

## 1. Datos exactos del plano del radio

Sea \(H=\Gamma\cap\operatorname{span}_{\mathbb Q}(c,s)\).
Con \(a=(s+c)/3,\ b=s-c,\ t=(a+b)/2\), una base
integral saturada es \(a,t\), de Gram
\(\left(\begin{smallmatrix}0&-2\\-2&-2\end{smallmatrix}\right)\).
Las dos rectas nulas tienen generadores primitivos \(a,b\),
pero juntos generan sólo un subretículo de índice dos.
El discriminante de \(H\) es \(\mathbb Z_2^2\), el
pegado con el complemento ortogonal tiene índice cuatro.
En una cubierta hiperbólica unimodular de base \(a/2,b/2\),
\(H\) es la condición \(m+n=0\bmod2\). Por eso no
identificamos todos los estados del orbifold con un
producto de un círculo independiente y espectadores.

La perturbación de Narain en la trayectoria es,
salvo un factor constante, \(\mathcal O=J_c(z)\bar J_s(\bar z)\),
la componente bosónica del operador marginal en cuadro
cero, con corrientes de norma unitaria. Cada corriente es
impar por \(g\) y su producto es invariante. En los dos
Yukawas marcados \(PQA\), \(P,A\) son vacíos **en este
plano** de la reflexión \(g^{-1},g^{-3}\); pueden
contener un oscilador en el complemento. En particular,
la creación de signo en \(A\) va en la dirección
\(\operatorname{signvec}(1,1,0)\), ortogonal a \(c,s\).
La otra \(A\) lleva un exponente en \(b_{\rm Cartan}\),
no en este plano. La pata \(Q\) está sin giro en el
plano y no lleva ni momento ni oscilador en él; en el
segundo canal su creación está en \(B_3\). En la masa
marcada \(S_1 X A_-\) hay la misma distribución de
giros y tampoco hay excitaciones del plano.

## 2. La inserción marginal tiene correlador cero

Consideramos primero una componente no proyectada y
fijamos tres posiciones distintas finitas. Si se
inserta una corriente \(J_c(z)\), su correlador es
meromorfo en \(z\) salvo por cambio de signo al
rodear \(P\) o \(A\). La corriente no tiene polo en
\(Q\), porque \(Q\) es el vacío de su álgebra de
osciladores y no tiene carga. En \(P,A\) la singularidad
máxima es de orden \(1/2\): los modos positivos
semienteros matan al vacío reflejado. En el infinito
la corriente, de peso uno, decae como \(z^{-2}\).
Multiplicar el correlador por
\(\sqrt{(z-z_P)(z-z_A)}\) cancela ambas monodromías;
queda una función entera que decae como \(1/z\).
Por tanto el correlador es cero.

De forma equivalente, la diferencial de una corriente
es holomorfa en la cubierta doble con dos ramificaciones
(toda ella de género cero) y se anula. Este argumento
no requiere que los caracteres de pegado se puedan
separar como un producto: para cada componente de la
unión del orbifold se usa sólo el OPE local de la
corriente, que no cambia esa etiqueta. La misma
conclusión vale con \(\bar J_s\) insertada: no hay OPE
singular izquierda–derecha. También vale para el
correlador de dos puntos de cada pata, con dos
reflexiones o dos identidades del plano. Es el uso
de una sola corriente sobre la cubierta, no una
afirmación de que toda correlación torcida sea
independiente del radio. Como contraste, si \(Q\)
tuviera carga de \(J_c\), el polo en \(Q\) permitiría
un numerador proporcional a \(1/(z-z_Q)\).

La derivada del valor de tres puntos se calcula
integrando la inserción marginal. No hay divergencia
logarítmica al tocar las patas: en una pata reflejada
el producto singular máximo es \(|z-z_i|^{-1}\),
integrable, y en la pata neutra es regular. Usamos
transporte de los mismos rótulos abstractos de red y
vacíos, con normalización unitaria de dos puntos:
no se añade una rotación arbitraria dentro de un
espacio degenerado. Los contactos de normalización
no aportan variación del módulo. En la formulación RNS
se usan dos vértices Ramond en cuadro \(-1/2\) y uno
NS en cuadro \(-1\); no hay que añadir un operador de
cambio de cuadro dependiente del radio. Los fermiones
libres se identifican en un marco ortonormal de
supercompañeros con los mismos giros; la componente
de cuadro cero de la deformación es la bosónica
usada arriba. Véase [Kutasov, DOI 10.1016/0370-2693(89)90028-2](https://doi.org/10.1016/0370-2693(89)90028-2)
para derivadas de CFT y contactos, y
[Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6)
para el método de corrientes en fondos de giro.

El argumento vale en cada punto finito de la línea
de Narain, incluso si hay estados adicionales que
no son las patas transportadas. La proyección
cíclica suma las componentes con los mismos
caracteres transportados. En consecuencia el módulo
de cada coeficiente de esfera, con dos puntos
unitarios, es constante y no nulo para todo \(R>0\).
Esto prolonga los [dos valores relativos del punto
elíptico](MIXED-SIX-A24-PHI6-ELLIPTIC-RATIO.md)
y el [cúbico que da masa al par marcado](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md)
a primer orden en la inserción \(S_1\).
No fija su valor absoluto.

## 3. El límite físico depende de la normalización

El resultado anterior elimina una posible supresión de
la **CFT** a árbol, no el factor global de la amplitud
de cuerda. En unidades de cuerda y a acoplamiento
gravitatorio 5D fijo, la longitud física \(\mathcal L\)
crece como \(R\). A árbol \(\kappa_4^2=\kappa_5^2/\mathcal L\)
por integración del modo gravitatorio cero; el
acoplamiento 4D canónico de tres estados unitarios
de cuerda cerrada lleva un factor \(\kappa_4\) (con
la escala de cuerda fija), de modo que
\[
 |Y_{4,\rm árbol}|\ \propto\ R^{-1/2},\qquad
 |Y_{4,\rm árbol}|/\kappa_4\ \text{constante en unidades de cuerda}.
\]
En lenguaje de partículas es el factor de normalizar el
modo cero de \(Q\) sobre toda la longitud. No son dos
factores independientes: no se vuelve a multiplicar
por \(R^{-1/2}\). Este límite no afirma desacoplo
de una interacción local en cinco dimensiones,
pues los modos con momento quinto se vuelven una
torre continua. Tampoco justifica extrapolar el
vacío FI reajustado: las correcciones con varias
inserciones de los valores esperados tienen otra
cantidad de campos de giro y la prueba de dos
ramificaciones ya no se aplica. Quedan por medir
las amplitudes del continuo y controlar FI de forma
uniforme al abrir la quinta dirección.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_radius_ward.py](../../tests/test_mixed_six_a24_phi6_elliptic_radius_ward.py).

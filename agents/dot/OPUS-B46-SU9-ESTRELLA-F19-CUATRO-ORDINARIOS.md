# B46 SU9: integrar los cuatro ordinarios y reducir la forma de C+C+A+A

#690 · pin físico `8a7f6b8`. En el soporte
\(S=(0,2,3,5,7,16,17)\), la integral del coeficiente
líder sobre **los cuatro ordinarios** es no nula en
la forma equilátera en dos exteriores exactos.
Para la forma móvil se elimina el polo doble y
se reduce la proyección par a una norma positiva
y un solo momento de Cauchy. Ese momento
permanece pendiente: la norma positiva no basta
para la integral sobre **toda** la forma.
Se usan momentos circulares en los ordinarios y el
plegado por diámetro de la terna. No se sustituyen
estos cortes por el diámetro de los siete marcados
ni se calcula W18 completo.

## Numeradores y control exacto

Sean las ramas \((0,x,y)\); \(c,d\) son los dos C
(3,7) y \(a,b\) los dos A (16,17).
Los pisos del soporte completo son
\((3/2,3/2)\). Los únicos subcortes propios con
piso combinado no superior a dos son
\((0,2,3,5,17)\) y \((0,2,5,7,16)\), con
\((1/2,3/2)\). Los dos polos holomorfos se
orientan como \(1/(a-d)\) y \(1/(b-c)\).
A derecha no hay polos entre ordinarios.

Quitados el divisor común de ramas y los pares
rama–ordinario y, a izquierda, los dos polos
simples, quedan numeradores de grados homogéneos
\(7,5\). Imponer todas las cotas de crecimiento
y colisión da dimensiones **12 y 8**, respectivamente.
Para comprobarlas se toma cada subconjunto \(q\)
y se anulan los coeficientes del ansatz por debajo
del orden
\[
  h(q)-|q|+\sum_{i<j\in q}w_{ij},
\]
con \(w_{ij}\) los pesos de los factores retirados
en el lado correspondiente. Se usan los 120
subconjuntos de tamaño al menos dos, incluido
\(S\) donde se fija la homogeneidad.
Los caps de escape, que también se imponen, se
leen al contraer el complemento de los que escapan.

En el primer shell derecho hay **97200** caminos:
30 asignaciones internas, 3240 complementos por
asignación, una sola clave de carga/PCO y firma
cruzada. Así todo el exterior sólo escala el perfil
derecho que sigue. En lo sucesivo las coordenadas
ordinarias de las fórmulas se entienden centradas
en \(o=(x+y)/3\); sean \(D=x^2-xy+y^2\),
\(Q=\prod_i(b_i-o)\), \(\Delta=xy(x-y)\), y
\(P(z)=z^3-Dz/3-Q\). El perfil exacto es
\[
 R=R_e+\sqrt{-3}R_o,\qquad
 R_e=\frac{27}4 Qcd+\frac{D^2}{6}(c+d)+\frac34 DQ,\qquad
 R_o=\frac{\Delta}4(9cd-D).
\]
\(R_e\) es simétrico y \(R_o\) alternante en las
ramas. Ambos son simétricos al cambiar \(c\leftrightarrow d\).
La suma exacta de las 30 hojas se divide por
el denominador común en \(\mathbb Q[\ldots]\),
por separado para las dos partes del campo
\(\mathbb Q(\sqrt{-3})\). El shell y perfil se
cotejan de forma independiente con el motor GMP
en los dos exteriores usados abajo.

## Plegado de los polos y fuerte reducción de la parte par

Se reconstruye el numerador izquierdo exactamente
en los dos exteriores, en la base de arriba,
usando dos evaluaciones adicionales fuera de la
cuadrícula de interpolación. Ambos vectores de
coordenadas caen en la familia
\[
 (U,W,-U,Z,-U,-W-Z,0,-W,W,W,U,U).
\]
No se afirma aquí que toda geometría exterior
dé un vector en esa familia.

Para plegar se permutan las tres ramas y se
transportan afínmente los cuatro ordinarios.
Ganan \(|d_0|^2\) la medida de forma,
\(|d_0|^8\) los cuatro núcleos ordinarios
y \(|d_0|^{-10}\) los dos perfiles racionales,
donde \(d_0\) es la diferencia usada como nueva
unidad. No queda factor. Se promedia además por
el intercambio de las dos parejas \((a,d)\) y
\((b,c)\), que preserva los pesos y ambos cortes.
El residuo doble, después de quitar \(P(c)P(d)\),
es lineal en las ramas. Se anula en la media
cíclica, antes de hacer ninguna integral. Las
reglas de paridad de \(R\) separan los términos
pares e impares. Para los exteriores reales,
la parte par integrada es real por conjugación;
la impar, con su factor \(\sqrt{-3}\), es
puramente imaginaria. Se ha retirado el escalar
exterior derecho común.

Sean \(p=3U+Z\), \(q=-(U-2W+Z)/6\).
El promedio par izquierdo satisface dos identidades:

1. Su parte sin polos, después de contraer los
   momentos C, equivale a \((2p/9)R_e\).
   La reducción es \(c^2\mapsto D/9\),
   \(d^2\mapsto D/9\) dentro de la contracción:
   la identidad de Stokes para \(P'\) da esta fila
   de momentos para exponentes antiholomorfos \(0,1\).
2. Sus polos sencillos son exactamente
\[
  q\left[\frac{P(d)}{a-d}\left(Dc+\frac92Q\right)
        +\frac{P(c)}{b-c}\left(Dd+\frac92Q\right)\right].
\]
   Hay un solo momento de forma desconocido en
   **toda la parte par**, además de una norma positiva.
   No se supone cero el término de Cauchy sencillo.

La prueba es una identidad polinómica exacta tras
dividir sucesivamente por \(a-d\) y \(b-c\).
En la parte impar la expresión correspondiente,
antes de multiplicar por \(\overline{R_o}\), es
\[
 \frac{\Delta}{12}\left[
 (c-d)\{4(U-W)(a-b)-(U+Z)(c-d)\}
 +(U-2W-Z)\left(\frac{P(d)}{a-d}+\frac{P(c)}{b-c}\right)
 \right].
\]
El término regular \(a-b\) se anula con medidas
A idénticas. La parte impar no interviene en
el certificado de no anulación de abajo.

## Existencia de los momentos en el regulador circular

Para \(t\) fijo no degenerado, cada residuo de Cauchy
se reduce a productos de momentos simples y del par
\[
 B_m(t)=
 \iint\frac{P(d)\bar d^m}{a-d}
   |P(a)|^{-1}|P(d)|^{-5/3}\,d^2a\,d^2d,\qquad m=0,1.
\]
Se pueden usar coordenadas centradas o las ramas
\((0,1,t)\); el cambio triangular de momentos y la
covariancia afín se aplican antes del plegado.
Los dos pares cruzados son disjuntos, así que las
integrales truncadas se separan por monomio, también
para los términos de dos polos que luego desaparecen.

La diagonal finita es integrable. Cerca de una rama
común la pérdida es \(1+2/3+1<4\) en dos variables
complejas. En radios grandes comparables \(R\), la
masa por anillo es \(O(R^{m-2})\): se integra el
factor \(|a-d|^{-1}\) en ese anillo. En la región
\(|d|\ge2(1+|a|)\), la única cola crítica (\(m=1\))
se resta por su armónico de orden \(+1\), que
integra exactamente cero. El resto está acotado
por \(O((1+|a|)|d|^{-3})|P(a)|^{-1}\), que integra
en ambas variables. El escape dominante de \(a\)
es absolutamente integrable. Trasladar centros de
los discos delimita coronas de anchura acotada;
sus contribuciones tienden a cero, también para
el término crítico. Dilatar los radios no cambia
sus límites independientes. Nada de esto autoriza
un corte angular arbitrario.

En la carta compacta \(D_0=\{|t|\le|1-t|\le1\}\)
sólo hay que controlar \(r=|t|\to0\).
Volvamos aquí a coordenadas no centradas \(0,1,t\).
Los pesos C son \(H_{00}=O(r^{-4/3})\),
\(H_{10},H_{01}=O(r^{-1/3})\) y los demás
momentos C requeridos de grado total al menos dos
son \(O(1)\). El momento crítico \(H_{21}\) se
entiende circularmente. Los momentos A son
\(O(1+|\log r|)\). Para \(B_0,B_1\) se obtiene
\(O(r^{-1/3})\), \(O(1+|\log r|)\) respectivamente:
en un anillo \(R\ge2r\) alrededor del choque,
los dos ordinarios comparables dan \(O(R^{m-1/3})\);
si domina \(d\), integrar el A pequeño cuesta
a lo sumo \(1+\log(R/r)\); si domina \(a\),
el C pequeño aporta \(O(R^{m+2/3})\) antes
del factor \(R^{-1}\) del polo. El disco \(O(r)\)
se reescala con las dos ramas a distancia uno.
Lejos del choque sólo queda como máximo el
logaritmo A, con las colas controladas como arriba.

En estas coordenadas, cada \(R_e,R_o\) tiene
coeficiente \(O(1)\) para \(cd\),
\(O(r)\) para \(c,d\) y \(O(r^2)\) constante.
La norma de \(R_e\) en los dos Gram C queda
acotada. En el residuo par, el factor
\(D c+(9/2)Q\) **centrado** se vuelve
\(D(c-t/2)+O(t^2)\) **no centrado**.
Dentro de un disco en \(t/2\), el término impar
se cancela frente a \(|c(c-t)|^{-5/3}\);
sustraer el valor central del factor liso restante
da una potencia extra. Sus dos momentos C
son acotados, como en el
[cálculo de X/Y](OPUS-B46-SU9-ESTRELLA-F19-CAUCHY-CICLICO.md).
Todo \(B_0\) sin barra en la variable de Cauchy
queda entonces multiplicado por \(O(r)\).
En la parte impar hay un factor izquierdo
\(\Delta=O(r)\); el residuo simple tiene
además los mismos órdenes del lado derecho
y como mucho \(H_{00}=O(r^{-4/3})\)
del C que no está en el polo. En el peor caso
de polo impar con \(B_0H_{00}\), el
coeficiente derecho sin barra es \(O(r^2)\);
si lleva la barra de \(d\), entra \(B_1\)
en lugar de \(B_0\). Las partes regulares
impares tienen además \((c-d)^2\).
Estas cotas dejan a lo sumo logaritmos
multiplicando el peso integrable \(r^{-5/3}\)
de las ramas. Así las proyecciones pares e
impares existen en el orden de integración
indicado.

## Qué se puede certificar sin cuadrar el momento restante

Dividiendo por el escalar derecho y por \(p\ne0\)
en cada exterior, la parte real del resultado de
**toda la forma** sería, con factor común 6,
\[
  \frac29 I+\frac16 J .
\]
Aquí \(I\) es la integral de forma de
\(G_A^2\|R_e\|^2_{C\otimes C}\) con el peso
positivo de ramas; es finita y estrictamente
positiva porque el Gram C es positivo definido.
\(J\) es una única integral real de los dos
residuos sencillos, común a ambos exteriores.
Las reconstrucciones dan **\(W=Z+2U\)**
exactamente en los dos exteriores, y
\(\eta=q/p=1/6\) en ambos. Por tanto **no** se
puede usar un determinante de los dos testigos
para excluir una cancelación entre \(I\) y \(J\).
Tampoco se ha probado que la parte impar
integrada de toda la forma sea no nula.

En la forma equilátera \(D=0\) y el perfil
derecho se reduce a un múltiplo no nulo de
\(cd\) en coordenadas centradas: \(Q\ne0\)
y \(\Delta^2=-27Q^2\). En cada pareja cruzada
el término \(P(d)\bar d/(a-d)\) tiene carácter
no trivial bajo la rotación simultánea de
orden tres alrededor del centro. Por tanto
cada polo se anula en los discos centrados,
con independencia de la otra pareja. En la
parte regular, los grados máximos son uno
en cada A y dos en cada C. La misma rotación
selecciona el coeficiente de \(cd\) y deja
\(G_A^2 H_{11}^2>0\).

En los dos exteriores el coeficiente izquierdo
de \(cd\) tras dividir por el primer coeficiente
no nulo de su numerador, en \(t=(1+\sqrt{-3})/2\),
tiene reducciones \((237,168)\) y \((799,168)\)
módulo 1009 (parte real y coeficiente de
\(\sqrt{-3}\)). Ambas son no nulas. Las
conjugadas se verifican también, y los
residuos modulares independientes del shell
derecho son 429 y 665. Así el testigo
equilátero es no nulo, incluso antes de plegar.
Después de plegar, su proyección par proviene
sólo de la norma estrictamente positiva;
por continuidad, lo mismo da un aporte no
nulo en un entorno de forma suficientemente
pequeño, no en toda la forma.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_four_witness.py
~~~

## Reducir el momento de Cauchy a una integral compleja

Para calcular lo que queda, fijemos una forma regular
y escribamos
\[
 F_A(z)=\int_{\mathbb C}\frac{|P(a)|^{-1}}{a-z}\,d^2a,\qquad
 G_A=\int |P(a)|^{-1}d^2a,\qquad
 M_A=\lim_{R\to\infty}\int_{|a|<R} a|P(a)|^{-1}d^2a.
\]
\(F_A\) es absoluto para \(z\) fuera de las ramas;
\(M_A\) tiene la parte circular habitual. El cálculo
de distribución da \(\partial_{\bar z}F_A=-\pi/|\!P(z)\!|\).
Para la otra derivada se integra por partes
\(\partial_a[P(a)|P(a)|^{-1}/(a-z)]\).
Las ramas tienen borde que tiende a cero. En \(a=z\)
la contribución de orden cero tiene armónico no
constante; la derivada de polo se toma en valor
principal. El círculo exterior tiene también
un armónico no constante en su término líder,
con resto \(O(R^{-1})\). Al expandir el cúbico
alrededor de \(z\),
\[
 \frac{P'(a)}{2(a-z)}-\frac{P(a)}{(a-z)^2}
 = -\frac{P(z)}{(a-z)^2}
   -\frac{P'(z)}{2(a-z)}+\frac{a-z}2.
\]
Por tanto
\[
 P(z)\partial_zF_A+\tfrac12P'(z)F_A
   = \tfrac12(M_A-zG_A).
\]
En una carta simplemente conexa, sean \(U_0,U_1\) las
primitivas de \(dz/\sqrt{P(z)}\), \(z\,dz/\sqrt{P(z)}\)
desde una misma rama \(z_0\), con la misma hoja local.
Las dos derivadas y el límite
\(\sqrt P F_A\to0\) al acercarse a \(z_0\)
(fácil por la cota logarítmica local del Cauchy)
fijan
\[
 \sqrt{P(z)}F_A(z)
  =\tfrac12 M_A U_0(z)-\tfrac12 G_A U_1(z)
   -\pi\overline{U_0(z)}.
\]
Se continúa todo el miembro derecho de manera
coherente; no se escogen por separado hojas
principales de las primitivas. Así
\(B_m=\int P(z)\bar z^m|P(z)|^{-5/3}F_A(z)\,d^2z\)
requiere **una** integral compleja sobre \(z\), no
una cuadratura conjunta de \(a,z\). La identidad
no fija el signo de \(J\).

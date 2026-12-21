# B46 SU9: la proyección cíclica elimina el término de Cauchy de X/Y

#690 · pin físico `8a7f6b8`. En el primer jet holomorfo
de cada burbuja cruzada, \(X=(3,17)\), \(Y=(7,16)\),
hay un polo ordinario \(1/(a-c)\) no nulo a forma fija.
Su **proyección sobre toda la forma interna se anula**,
por separado en X e Y, con un corte de diámetro de los
cinco puntos. El jet polinómico restante **no se anula**
en dos exteriores por carta: su alternante deja un
momento estrictamente positivo por un escalar no nulo.

## Separación homogénea

Las ramas se sitúan en \((0,x,y)\); \(a\) es el
ordinario A y \(c\) es C. Tras quitar el divisor
común absoluto de las tres ramas y los seis pares
rama–ordinario, los perfiles de interés son
\[
 L=\frac{N_1(a,c;x,y)}{a-c},\qquad R=R(c;x,y).
\]
Cada uno tiene grado homogéneo tres. En efecto el jet
tiene exponente \(-7/2\) antes de retirar potencias;
los pesos de referencia sin el par ordinario suman
\(3(5/6)+3(1/2)+3(5/6)=13/2\) en cada lado.
Como \(N_1\) tiene un factor adicional homogéneo
\(a-c\), su grado es cuatro. Esto también vale para
la derivada de los factores con los marcados exteriores:
sus coeficientes exteriores se fijan al escalar las
coordenadas interiores.

La [diagonal exacta](OPUS-B46-SU9-ESTRELLA-F19-PRIMER-MODO-ANGULAR.md)
es \(N_1(c,c)=K(x,y)c(c-x)(c-y)\): tiene los
tres ceros de rama por los pisos propios y
grado ordinario a lo sumo tres. Por homogeneidad,
\(K(x,y)\) es **lineal** en \(x,y\), con
coeficientes que sólo dependen del exterior fijo.
La división en \(a\) separa
\[
 L=V(a,c;x,y)+K(x,y)\frac{c(c-x)(c-y)}{a-c}.
\]
En la normalización quiral común, el
[perfil derecho](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md)
es, salvo un escalar exterior, \(D_h(c-o)+(9/2)Q+(3/2)\sqrt{-3}\,\Delta\),
con \(o\) el centro de las ramas, \(D_h\) su
cuadrática simétrica, \(Q=\prod_i(b_i-o)\) y
\(\Delta=(b_3-b_0)(b_6-b_0)(b_3-b_6)\).
El perfil es invariante al ciclar las tres ramas,
incluida su parte de Vandermonde. No se transforma
ni se promedia el escalar exterior.

## Cancelación en el dominio plegado

Para una permutación \((i,j,k)\) de \(b=(0,1,t)\)
escribimos \(d=b_j-b_i,\ e=b_k-b_i\).
En el plegado se evalúan los numeradores en
\((x,y)=(d,e)\), \(a'=a-b_i,\ c'=c-b_i\).
El peso de forma con su medida gana \(|d|^2\);
los núcleos ordinarios A y C con sus medidas ganan
\(|d|\) y \(|d|^3\). Los numeradores aportan
\(|d|^{-6}\), así que no queda factor de escala.
El producto de diferencias
\(c'(c'-d)(c'-e)=\prod_m(c-b_m)\), la diferencia
\(a'-c'=a-c\) y el divisor común son independientes
del orden de las ramas.

Se impone, en cada carta transformada, un límite \(R\)
para el diámetro de los cinco marcados medido en
unidades del diámetro de las ramas. Es el mismo
dominio en las seis imágenes; ninguna traslación
de disco produce términos de borde. Se pueden
agrupar las permutaciones en las dos órbitas de tres
de la acción cíclica. En cada órbita \(R(c;x,y)\)
es constante al ciclar los tres índices, y
\[
  \sum_{\rm ciclos}(b_j-b_i)=
  \sum_{\rm ciclos}(b_k-b_i)=0.
\]
Luego la suma de \(K(d,e)\) es cero. El integrando
de la parte de Cauchy se anula **punto a punto**
en el dominio plegado. El argumento no identifica
X e Y ni supone que sus coeficientes exteriores
coincidan.

Con \(R\) finito, la diagonal \(a=c\) es integrable.
En una colisión de ambos ordinarios con una rama
los exponentes de pérdida suman \(1+1+2/3<4\);
el numerador \(P(c)\) ha reducido a \(2/3\)
el exponente de C. Al colisionar dos ramas, la carta
\(D=\{|t|\le |1-t|\le1\}\) sólo tiene \(t\to0\)
como borde singular. Para \(t,a,c\to0\) las
pérdidas \(5/3+2+4/3+1=6\) se quiebran por
\(R(c;1,t)=O(|t|+|c|)\), que se verifica
en el cúbico anterior. Los clústeres propios
restantes de esa esquina son estrictos:
\(t,a\) pierde \(11/3<4\), \(t,c\) pierde \(3<4\),
la diagonal sola pierde \(1<2\), y una sola
rama con ambos ordinarios pierde \(8/3<4\).
Estas potencias se multiplican en escalas
anidadas. Por ello la proyección y la anulación
no requieren sustraer una divergencia de forma.

## Separar el término polinómico

El término polinómico \(V\) no necesita un período de Cauchy: a forma fija
se contrae con el período de orden cero y el primer
momento de A, y con los momentos C de órdenes
holomorfos \(\le2\) y antiholomorfos \(\le1\).
La fila C de orden dos se reduce por Stokes.
Una fase de costura regular puede cambiar
el jet polinómico; no puede crear un residuo
a partir del líder regular en \(a=c\).
La cancelación probada no es una cancelación
de W18, de los jets completos ni de los collares
sumados con exteriores móviles.

## El término polinómico tiene una dirección de signo fijo

Escribamos \(a'=a-o,\ c'=c-o\). La división del jet
da \(V=(c'-v_*)(A a'+B c'+C)\), con \(v_*=b_*-o\);
\(A,B\) son lineales en diferencias de rama y \(C\)
es cuadrático. Al ciclar las ramas, los términos
\(A a'c'\) y \(B c'^2\) se anulan. La media cíclica
que queda es
\[
  D_h(\mu a'+\nu c')+\eta Q+\xi\Delta .
\]
En efecto, la cuadrática invariante en
las diferencias es un múltiplo de \(D_h\), y
los cúbicos invariantes son las dos direcciones
\(Q,\Delta\). La parte impar bajo una transposición
es \(\xi\Delta\); se puede extraer alternando seis
evaluaciones de \(V(o,o)\) y dividiendo por
\(6\Delta\). No es necesario reconstruir \(\mu,\nu,\eta\).

Este plegado también es válido para la parte finita
circular a forma fija. Trasladar el centro de los discos
produce una corona de anchura acotada; en un escape
ordinario el término crítico es \(O(r^{-2})\).
Cuando ambos radios son comparables, el término de
Cauchy está acotado por \(O(r^{-4}|a-c|^{-1})\),
integrable en anillos con masa \(O(r^{-1})\).
Para radios separados el segundo ordinario en la
cola dominante queda integrable; la comparación de
coronas da a lo sumo \(O((1+\log r)/r)\).
Una dilatación sólo reparametriza los radios en
los límites independientes. No se asigna un valor a
cortes que dependan arbitrariamente del ángulo.

Al sumar las seis cartas, una parte par izquierda
se contrae sólo con el perfil derecho par
\(R_e=D_h c'+9Q/2\), y una parte impar sólo con
\(R_o=(3/2)\sqrt{-3}\,\Delta\).
A exteriores racionales reales el numerador izquierdo
es racional tras quitar las potencias comunes.
En particular, \(\mu,\nu,\eta,\xi\) son reales.
La integral del producto par es real por conjugación
simultánea de forma y ordinarios. La parte impar,
tras dividir por el escalar exterior derecho común,
es en cambio
\[
  -9\sqrt{-3}\,\xi\int_D
       |\Delta|^2\,G_A(t) H_{00}(t)\,
       |t(1-t)|^{-5/3}d^2t.
\]
El peso es positivo y la integral es finita.
En \(t\to0\), \(G_A=O(1+|\log|t||)\),
\(H_{00}=O(|t|^{-4/3})\) por la escala local de dos
ramas, y \(\Delta=O(t)\). El producto con
el peso de ramas es \(O(|t|^{-1}(1+|\log|t||))\).
Por tanto un \(\xi\ne0\) basta para probar que
el jet completo tiene integral interna no nula
en ese exterior, sin cuadratura de forma.

La parte par también tiene límite en el orden de
integrar ordinarios circularmente y después toda
la forma plegada. Cerca de \(t=0\),
\[
   R_e(c;1,t)=D_h(c-t/2)+O(t^2).
\]
En un disco fijo centrado en \(t/2\),
el factor singular \(|c(c-t)|^{-5/3}\) es par
bajo \(c\mapsto t-c\). Al integrar el primer
término se resta el valor en \(t/2\) del factor
liso \(|1-c|^{-5/3}\), con un posible factor \(c'\).
Se gana \(|c-t/2|\), y
\(\int |c-t/2|^2|c(c-t)|^{-5/3}d^2c=O(1)\)
en ese disco. El término \(O(t^2)\) multiplicado por
\(H_{00}\) también es acotado. Lejos de ese
disco las integrales C son uniformes; al infinito
los grados combinados son a lo sumo dos.
Los momentos A de orden cero y uno son
\(O(1+|\log|t||)\): en el compacto se usa
\(|a(a-t)|^{-1}\), y al infinito se resta el
armónico crítico de orden uno con media circular
cero, uniformemente en la carta. Puesto que
\(|t|^{-5/3}(1+|\log|t||)\) es integrable, las cuatro
proyecciones integradas quedan bien definidas.

También se puede tomar el límite por diámetro conjunto
después de plegar \(V\). Si los dos ordinarios son grandes,
la diferencia con el producto de discos obedece a la
misma cota de grados del C+A no cruzado: grados críticos
\(1,3\) y grado combinado como máximo 3. Si \(c\) está
acotado y \(a\) queda en la banda de diferencia de cortes,
se trata aparte \(t\to0\). Para \(R>8\), cambiar \(c\) a
\(t-c\) cambia sólo el disco \(|a-c|<R\) de las
restricciones que definen el dominio en \(a\). La
diferencia de bandas tiene área \(O(R|2c-t|)\)
y el término A de grado uno tiene densidad
\(O(R^{-2})\) allí. Así la sustracción par que
integra \(R_e\) gana \(|c-t/2|\) también en el
error del corte. El término constante \(O(t^2)\)
no es singular en la forma. Si \(a\) está acotado y
\(c\) está en la banda grande, sólo aparece la
singularidad logarítmica integrable de A.
Esto da el mismo límite para el polinomio y
conserva la cancelación exacta del polo antes
de tomar \(R\to\infty\).

## Testigos del alternante

Se evalúa \(\partial_a N_1(a,c)|_{a=c=o}=V(o,o)\).
El valor no necesita evaluar en la diagonal singular:
se reconstruye el polinomio de grado dos en \(a\)
con tres puntos y se coteja un cuarto. El jet incluye
la derivada logarítmica de los factores con los
marcados exteriores. Se repiten las seis permutaciones
en dos configuraciones de rama no equivalentes por
traslación y escala, \((0,9,6)\) y \((0,12,3)\),
y ambas dan exactamente el mismo \(\xi\) racional
en cada exterior. Las reducciones son:

| Carta | Exterior 0, \(\xi\bmod1009\) | Exterior 1, \(\xi\bmod1009\) |
| --- | ---: | ---: |
| X | 58 | 844 |
| Y | 320 | 811 |

La proyección alternante es no nula en los
cuatro testigos. El shell derecho, de peso \(3/2\),
tiene 163296 caminos en los mismos exteriores. Sus
sumas en el primo separado 1009 son 83 y 2 para
exteriores 0 y 1 en ambas cartas, respectivamente.
Como el perfil derecho local tiene rango uno, el
escalar exterior es no nulo. La parte imaginaria de
signo fijo prueba así la no anulación del jet completo
**tras integrar ordinarios y forma** en los cuatro casos.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_alternant.py
~~~

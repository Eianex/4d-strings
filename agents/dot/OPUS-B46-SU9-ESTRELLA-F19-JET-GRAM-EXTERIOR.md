# X/Y: reducir los polos exteriores a filas de Gram

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
La [parte finita exterior](OPUS-B46-SU9-ESTRELLA-F19-JET-COLLARES-EXTERIORES.md)
se puede preparar sin una nueva integración acoplada
para cada polo del nodo. Se obtienen las once
entradas escalares nuevas, con recintos Arb y un
cálculo independiente para las siete C. Falta
reconstruir el tensor izquierdo dinámico y evaluar
las anclas mixtas de grado \(m+n=0\).

## Polos simples separados en el tensor físico

Sean \(a,c,z,w\) las cuatro posiciones exteriores
ordinarias: A, C y los dos axiales. Se fijan las
nueve ramas exteriores y el nodo 0. Se extraen
en cada quiralidad los factores con exponentes
\(-1/2\) en el nodo, \(-1/2\) en rama–A y
\(-5/6\) en rama–C y rama–axial (ambos son de tipo C). A la izquierda se extrae
además \(1/(a-c)\), el polo cruzado **exterior**.
Los pisos de pares rama–ordinario y entre
ordinarios impiden otros polos. En particular
se comprobaron a \((7/6,7/6)\) los 24 pares
rama–axial, y a \((2,2)\) las diez parejas que
incluyen un axial y otro ordinario.

En el jet izquierdo del soporte \(S\) ya
extraído, el subcorte \(S+j\) permite
\(h_L=1\) frente a \(h_L^{\rm jet}(S)=3/2\):
el exponente exterior mínimo es \(-3/2\),
así que tras quitar el peso \(-1/2\)
sólo queda un polo simple en la coordenada
de \(j\). La derecha no tiene ese polo
(\(h_R(S+j)=2,\ h_R(S)=3/2\)).
El cociente restante es racional, como en la
algebraización original; el coeficiente de
Taylor conserva esa propiedad. La única
posible línea de polo en cada ordinario es
su nodo después de las extracciones de arriba.
Los pesos de vértice uno en infinito dan
grados máximos \((4,7,6,6)\) para la parte
polinómica izquierda y \((3,6,6,6)\) para la
derecha, incluyendo el \(1/(a-c)\)
extraído sólo a izquierda.

Al llevar dos exteriores cualesquiera al nodo
a escala común, el numerador izquierdo
restante no tiene potencia de escala negativa.
Para A y C juntos, el piso izquierdo exterior
es \(3/2\): las dos potencias de nodo y
\(1/(a-c)\) ya aportan \(-2\), exactamente
\(3/2-3/2-2\). Para cualquier otra pareja,
el piso es al menos \(5/2\), y los dos pesos
de nodo extraídos aportan \(-1\), que es
\(5/2-3/2-2\). Estas cotas son anidadas,
en la misma extracción del jet.
Por independencia de los monomios de un
Laurent bivariado, no puede haber un
producto de dos polos del nodo. Además,
el residuo de cada polo es divisible por
las otras tres coordenadas ordinarias.
En efecto, la potencia \(-1\) en un
marcado requiere al menos potencia \(+1\)
en cualquier otro si ambos se acercan
a escala comparable. Al quitar el otro
marcado mediante una evaluación en cero
se anula por tanto el residuo.

Así el numerador racional izquierdo es un
polinomio más cuatro residuos polinómicos
divididos, respectivamente, por \(a,c,z,w\).
La simetría axial reduce los dos últimos
a una misma familia. Un techo de dimensión
para parametrizarlo, sin imponer ceros
extras, es \(1120+147+84+168=1519\)
coeficientes por coordenada de forma:
la parte regular tiene \(5\cdot8\cdot28\);
los residuos de A y C tienen \(7\cdot21\)
y \(4\cdot21\); el primer axial tiene
\(4\cdot7\cdot6\), y el segundo se
transporta por intercambio. Se conservan
los datos de forma en la base física
del [jet móvil](OPUS-B46-SU9-ESTRELLA-F19-JET-FORMA-MOVIL.md).

## Los dos polos del par cruzado se separan

En el residuo con polo en \(c=0\) se extrae
el factor \(a\); análogamente el del polo
en \(a=0\) contiene \(c\). Con el
denominador exterior se usan
\[
 \frac a{c(a-c)}=\frac1c+\frac1{a-c},
 \qquad
 \frac c{a(a-c)}=\frac1{a-c}-\frac1a .
\]
Por ello las contribuciones nuevas son
momentos de un solo ordinario con polo en
el nodo y momentos mixtos **de la misma
familia de Cauchy** ya empleada en G4.
La parte de Cauchy tras separar no tiene
un polo adicional en el nodo, y
\(|a|^{-1}|c|^{-1}|a-c|^{-1}\) es
integrable en el choque doble.
Los dos residuos axiales usan la misma
fila C y dejan \(1/(a-c)\) intacto.
Con la prescripción angular anterior,
las separaciones son lineales en la
parte finita; no requieren una integral
absoluta sobre el polo sin sustraer.

Los grados mixtos quedan
\(m\le4,n\le7,p\le3,q\le6\), los mismos del
[banco G4](OPUS-B46-SU9-ESTRELLA-F19-SEIS-MARGINAL-G4.md).
El banco G4 exigía cero constante
izquierda y comienza en \(m+n=1\).
Para el jet cruzado ese cero ya no vale.
El límite doble exterior A/C a escala común
deja exactamente tres monomios de grado cero:
\(r_0+\alpha a/c+\beta c/a\).
Dos pendientes formales, 3 y 4, extraen el
primer jet interno con el término correcto
de la expansión de Koba–Nielsen.
Tres razones \(a/c\) determinan los
coeficientes módulo 1009; una cuarta razón
ajena a la interpolación verifica el resultado.
En la normalización del script resultan
\((842,676,595)\) para X y \((263,348,381)\) para Y.
Al separar los polos, la constante de Cauchy
es \(r_0+\alpha+\beta\): queda 95 para X y 992
para Y módulo 1009. Luego no puede descartarse
la familia de las 28 anclas \(m=n=0\) por
un cero de la parte izquierda dinámica.
Esto no demuestra que las 28 contribuyan al
producto físico ni que sobreviva su suma.

Una ruta sin borde singular para esas anclas
es invertir simultáneamente \(a=\kappa/u\),
\(c=\kappa/v\), con \(\kappa>0\). El nuevo banco
tiene nueve ramas \(b_j=\kappa/v_j\), sin nodo,
con los mismos exponentes A y C. Escribiendo
\(B_{mnpq}\) con numerador \(a^m c^n\bar a^p\bar c^q\)
y denominador \(a-c\), el jacobiano da
\[
 B_{00pq}=-\kappa^{1+p+q}\prod_j v_j^{-8/3}
                 \widetilde B_{4,7,3-p,6-q}.
\]
Los pesos del nodo y el jacobiano producen
\(|u|^6|v|^{12}\), y el denominador produce
\(-uv/[\kappa(u-v)]\). La igualdad se aplica
a integrales absolutas y lleva las anclas
al grado holomorfo 11. No se evalúan aquí
los veintiocho momentos invertidos.

## Filas separables: once momentos certificados

Para \(Q(z)=\prod_{\rm ext\ ramas}(z-v_j)\),
sea \(W_\alpha(z)=|z|^{-1}|Q(z)|^{-2\alpha}\).
Las entradas nuevas son
\[
 G_{-1,n}^{\alpha}=
 \operatorname{fp}\int_{\mathbb C}
             z^{-1}\bar z^n W_\alpha(z)\,d^2z,
\]
con \(\alpha=1/2,\ 0\le n\le3\), o
\(\alpha=5/6,\ 0\le n\le6\). Sólo \(n=0\)
requiere una parte finita en el nodo.
Para C damos una reducción adicional:
\(g(z)=Q(z)/Q(0)\) y Stokes implican
\[
 G_{-1,n}^{5/6}=
 \int \bar z^n W_{5/6}(z)
       \left[\frac{1-g(z)}z+\tfrac13g'(z)\right]d^2z .
\]
En el nodo el borde crítico tiene un armónico
no constante; en las otras ramas \(gW\)
es \(O(|z-v|^{-2/3})\). En infinito,
sólo \(n=6\) tiene borde nominal de orden cero
y su armónico es \(+2\), de media nula.
Los grados son \(m\le8\); sólo el momento
intermedio \((8,6)\) usa una parte finita
circular en infinito. La fórmula no se usa
para altos grados de A.

También calculamos **directamente** las once
entradas en los diez nodos reales del testigo.
Sea \(F_m=z^m\prod(z-v)^{-\alpha_v}\), con
\(\alpha_0=1/2\), y \(U_n\) la primitiva de
\(F_n\) anclada en 0. Al aplicar Stokes por
semiplanos a \(F_{-1}\overline{U_n}\), las dos
secciones adyacentes al nodo no aportan:
en cada banco su producto tiene fase real.
El término crítico del pequeño círculo en 0
es el armónico −1, con el mismo coeficiente
en ambos semicírculos. En las demás secciones,
la media se expresa como sumas de
períodos y senos de las diferencias de fase.
El arco grande se anula porque \(F_{-1}\)
decae y \(U_n\) es acotada para estos \(n\).
Esto evita integrar un período divergente
de \(F_{-1}\) junto al nodo.

La ruta directa en C concuerda en Arb con
la reducción de Stokes en las siete entradas;
su Gram ordinario también concuerda con la
referencia por inversión. Por ejemplo, las
entradas en \(n=0\), divididas por \(G_{00}\),
son \(0{,}08256781706805761164\) (A)
y \(0{,}07375384922948088639\) (C),
con radios inferiores a \(2{,}2\cdot10^{-26}\).
Los recintos no son valores del jet exterior:
son las filas que faltaban para sus polos
separables.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_axial_node_moment.py
~~~

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_neutral_g5_axial_crossed_d0.py
~~~

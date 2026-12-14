# Orden 6: un segundo cúbico protegido, ahora en un modelo de Gepner

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** demostración exacta del producto del anillo B orbifold de
Landau–Ginzburg y del rango de su bloque proyectado. No se afirma un
Yukawa BRST de tres osciladores ni una demostración de 4D intrínseca.

Después de [identificar los radios duales](MIXED-SIX-MIRROR-MARKED-DUALITY.md),
cambiamos el sector interno en vez de contar copias del mismo toro.
Consideramos nueve factores mínimos \(\mathcal N=(2,2)\) de nivel uno,
el modelo de Gepner \(1^9\). En Landau–Ginzburg se presenta como
\(W=\sum_{i=1}^{9}X_i^3\), cada campo de peso \(1/3\), y el
cociente diagonal \(J=\omega\,{\bf1}\), \(\omega^3=1\)
([Becker et al., §2.1](https://arxiv.org/abs/hep-th/0611001)).
Tiene \(c_L=c_R=9\).
Lo que calculamos es el álgebra B del cociente adicional por
\(G=S_3\times C_3=\langle t,A,z\rangle\), con la acción abajo y
sin torsión discreta para \(G\times\langle J\rangle\).

## 1. La acción, las tres cargas y la proyección

Sobre los primeros seis campos, \(G\) actúa sobre
\(G/\langle t z^{-1}\rangle\) a izquierda; etiquetamos las
clases por \(1,z,z^2,A,Az,Az^2\). En dos campos más actúa
el signo de \(S_3\) por intercambio; el noveno queda fijo.
Una permutación impar de la acción de seis letras, como
\(A\), se compensa con el último intercambio, de modo que
todos los elementos preservan el volumen. Esto importa
para conservar la graduación del anillo B. El grupo
conmuta con \(J\). Poniendo \(B=tz\), \(r=(BA)^{-1}\),
los ciclos concretos son
\[
 r=(1\,5\,2\,6\,3\,4)(7\,8),\quad
 B=(1\,3\,2),\quad A=(1\,4)(2\,5)(3\,6)(7\,8).
\]
Tienen exactamente los órdenes 6, 3 y 2, y \(rBA=1\).
En particular hay un ciclo de longitud seis genuino,
no sólo órdenes dos y tres en factores disjuntos.

Usamos el álgebra B orbifold en la formulación
[Basalaev–Ionov, §4 y §6.1](https://arxiv.org/abs/2011.05937).
Para una permutación \(g\) del grupo, sean \(d_g\)
la codimensión fija y \(m\) el grado del monomio en
\(\mathrm{Jac}(W|_{\mathrm{Fix}(g)})\,\xi_g\).
Cada ciclo de longitud \(\ell\) aporta
\(\sum_{j=1}^{\ell-1} j/\ell=(\ell-1)/2\)
a la edad, y una coordenada fija con potencial \(\ell x^3\).
Así ambos grados de carga son
\[
 q_L=q_R=\tfrac12d_g-\tfrac13d_g+\tfrac13 m
             =\tfrac16d_g+\tfrac13m .
\]
Cada variable fija tiene cuadrado cero en su anillo de Jacobi.
La fase de \(J\) vale \(\omega^{m-d_g}\), incluyendo la
línea del sector torcido, no sólo el monomio.

| Clase | Ciclos en nueve campos | \(d_g\) | Carga del suelo | \(m\) para carga uno | Dimensión después de proyección |
|---|---|---:|---:|---:|---:|
| \([r]\) | \(6,2,1\) | 6 | \(1\) | 0 | 1 |
| \([B]\) | \(3,1^6\) | 2 | \(1/3\) | 2 | 11 |
| \([A]\) | \(2^4,1\) | 4 | \(2/3\) | 1 | 3 |

Todos esos grados cumplen \(m-d_g=0\bmod3\). En \(r\),
su centralizador \(C_G(r)\) es cíclico generado por \(r\),
por lo que fija las tres líneas fijas. Para \(B\), el
centralizador \(\langle t,z\rangle\) rota \(X_4,X_5,X_6\)
y deja fijas las otras cuatro coordenadas en
\(\mathrm{Fix}(B)\). Para \(A\), \(\langle A,z\rangle\)
rota las tres primeras coordenadas correspondientes a
pares y deja dos restantes. En esos centralizadores, el
determinante de la acción en \(\mathrm{Fix}(g)\) vale \(+1\)
y, como el determinante total es \(+1\), no hay un signo
residual en \(\xi_g\). Por eso se cuentan órbitas de monomios
libres de cuadrados. Para \(B\), son
\((\binom72+2\binom42)/3=11\). Para \(A\), son
tres órbitas lineales. Estos cálculos tratan el bloque
de las tres clases de permutación puras; no cuentan el
espectro de las clases que contienen \(J\) no trivial.

## 2. Producto exacto y no cancelación

Multiplicamos en orden \(B,A\) para obtener el sector
\(r^{-1}=BA\). Sus espacios fijos son de intersección exacta:
\[
 \mathrm{Fix}(BA)=\mathrm{Fix}(B)\cap\mathrm{Fix}(A)
     =\{(x,x,x,x,x,x,y,y,s)\}.
\]
En la fórmula del producto (Basalaev–Ionov, ec. 22 y
proposiciones de §5.5) se tiene
\(d_B+d_A-d_{BA}=2+4-6=0\). Por tanto sólo cuenta el
producto exterior de los generadores normales, sin
contracciones de Hessianos. Los dos espacios normales
tienen suma directa de dimensión seis, la normal de
\(BA\). Así el coeficiente del producto es no nulo.
También se comprueba descomponiendo
\(A=(1\,4)(2\,5)(3\,6)(7\,8)\): sus tres primeros factores
se unen al 3-ciclo de \(B\) en un solo vértice cada vez,
dando ciclos de longitudes 4, 5 y 6; el cuarto es disjunto.
El producto de dos ciclos que se tocan en un vértice o son
disjuntos no se anula (Basalaev–Ionov, props. 12–13 y 16).

Sobre este producto fijo, el anillo es
\(\mathbb C[x,y,s]/(x^2,y^2,s^2)\).
Los polinomios se restringen a \(\mathrm{Fix}(BA)\)
antes de multiplicar. Las inserciones concretas
\[
 \xi_r,\qquad
 (X_4+X_5+X_6)(X_7+X_8)\,\xi_B,\qquad
 X_9\,\xi_A
\]
son invariantes bajo sus respectivos centralizadores y \(J\).
Al multiplicar las dos últimas, restringen a \(6xy s\) por
un escalar estructural no nulo. Este monomio es la clase
superior de Jacobi. Empareja con el estado constante de
\(r\). En la fórmula de producto con la inversa (prop. 17),
el 6-ciclo aporta una suma de monomios de grado cinco
y el 2-ciclo una suma de grado uno; multiplicar por un
representante de \(xy s\) da un múltiplo no nulo de
\(X_1\cdots X_9\). El residuo de este monomio en \(W\)
es no nulo.

Para pasar de componentes a estados invariantes, se
transporta cada inserción por conjugación a los demás
elementos de su clase. Sólo hay seis ternas ordenadas en
las clases \([r],[B],[A]\) con producto identidad: hay dos
opciones para \(B=t^{\pm1}z\), tres para \(A=t^jA\) y
cada par fija el \(r\). El estabilizador simultáneo es
\(\langle z\rangle\), así que forman una sola órbita.
La traza del producto es invariante bajo conjugación
(incluidas sus líneas normales). Las seis contribuciones
son por tanto iguales, no seis términos de signo
independiente. La proyección deja el cúbico no nulo.

## 3. Rango de todo ese bloque de carga uno

El mapa de restricción de los tres invariantes lineales
de \(A\) cubre el espacio generado por \(x,y,s\). El de
los once invariantes cuadráticos de \(B\) cubre
\(xy,xs,ys\): se obtienen multiplicando sumas lineales
en dos grupos de coordenadas distintos. El coeficiente
de \(xy s\) empareja esos dos espacios sin núcleo.
Como \(r\) aporta una sola dirección, el rango del bloque
es **3** (matriz \(3\times 11\); núcleo de dimensión 8
en la pata \(B\)). El argumento de conjugación vale para
todo el bloque, con el mismo factor de normalización.
Las [pruebas exactas](../../tests/test_mixed_six_gepner_nine.py)
enumeran las órbitas, las restricciones y la matriz entera
antes de multiplicar por ese factor.

## Qué añade y qué queda pendiente

El canal de tres clases no sólo aparece en la realización
afín toroidal de partida: aquí hay un producto B protegido
en un modelo interno de nueve factores mínimos. No se
ha demostrado que el cociente carezca de una descripción
geométrica o dual. Tampoco se confunde el giro de un
ciclo con una vibración ocupada: la pata \(r\) es un
suelo quiral y este cálculo no insertó un oscilador de
frecuencia \(1/6\). Resta seguir el flujo espectral y los
estados físicos del nuevo modelo, y averiguar qué
interacciones sobreviven al exigir los tres modos
efectivamente ocupados y qué dice eso sobre cuatro
dimensiones.

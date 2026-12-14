# Dos contribuciones degeneradas al mantener ligeras las tres vibraciones

> **Revisión:** El cociente uno de esta nota corresponde al producto auxiliar sin la creación de signo de A. La pata física añade un factor al contraerse con el exponente del puente, dejando un cociente de módulos de 1/3. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**14 de diciembre de 2026 UTC. Estado:** caracteres de la red y
normalización de osciladores libres con controles exactos; comparación
de módulos numérica. El cálculo no fija la fase relativa de los dos
residuos físicos. No demuestra un polo neto con las tres patas ligeras,
un término de contacto en el punto original ni un nuevo vacío.

## 1. El par que no se puede separar

Para cada elección \(i,j=\pm1\), el puente de suelo tiene momento de
signo \(t_g=(i/6,j/4,j/4,-i/6)\) en el marco de
[INTERMEDIATES](MIXED-SIX-A24-PHI6-ELLIPTIC-INTERMEDIATES.md).
El estado con oscilador que lo acompaña tiene
\(t_o=(i/6,-j/12,j/4,-i/6)\); la diferencia es \(2j q_Q\), donde
\(q_Q=(0,1/6,0,0)\) es el momento de signo de la pata original \(Q\).
Si \(Q\) permanece sin masa, \(q_Q\) no tiene proyección derecha y
ambos puentes conservan exactamente la misma masa. Con un boost en
\((a_0,b_0)\), que mantiene \(Q\) ligera, se separan las dos parejas
distinguidas por \(ij\), no las dos clases dentro de una pareja.
Cada clase forma una órbita de longitud dos. Como en
[PROJECTED-POLE](MIXED-SIX-A24-PHI6-ELLIPTIC-PROJECTED-POLE.md),
los dos representantes de una órbita se suman en el producto de
las mitades del intercambio; las fases de cambio de base se
cancelan al coser. Esto no relaciona la fase de dos órbitas distintas.

## 2. El primer factor tiene un momento cuadrático, no la theta de suelo

Se usan los mismos representantes de numerador par que en
[FULL-PERIODS](MIXED-SIX-A24-PHI6-ELLIPTIC-FULL-PERIODS.md). El carácter
de la triple \(A_2\) pasa de \((1,1;1,1;2,1)/3\) a
\((0,0;2,2;2,1)/3\) o \((2,2;0,0;2,1)/3\) al tomar \(t_o\).
En particular se anula la suma *sin inserción* por la theta trivial,
que vale cero exactamente al nome elíptico. Eso no anula el puente:
el único oscilador izquierdo en la dirección compleja \(X\) se empareja
con su conjugado en la copia espejo, y modifica el peso de cada período.

En el doble geométrico, \(Z=(X^1+iX^2)/\sqrt2\) y \(\alpha'=2\).
Para las tres torsiones \(1/3\), en \(0,1,\infty\), la solución
clásica tiene \(\partial Z=a z^{-2/3}(z-1)^{-2/3}\). La integral
entre 0 y 1 vale \(a\,\mathrm B(1/3,1/3)\) salvo fase, y su módulo
es \(2\pi\|(1+g)\delta_X\|/\sqrt2=2\pi\|\delta_X\|/\sqrt2\).
Aquí \(\mathrm B\) es la integral beta de Euler y
\(\delta=(1-g^2)^{-1}w\). En la coordenada \(1/z\) del punto
excitado el límite de la corriente elimina la singularidad de
orden \(2/3\); en coordenada \(z\) su módulo es
\(\lim_{z\to\infty}|z^{4/3}\partial Z|=|a|\).
La norma del modo es \(1/3\), por el conmutador de dos modos
fraccionarios conjugados del bosón libre. El estado unitario
divide por \(\sqrt{1/3}\) en cada copia. Las fases de ambas
corrientes son conjugadas en el producto.

Al separar la solución clásica de la fluctuación de período cero,
las contribuciones lineales en la fluctuación tienen media cero.
El término de dos fluctuaciones es independiente de \(w\): ni su
operador cuadrático ni su monodromía homogénea dependen de la
solución clásica. Incluso si este término no se anula por sí mismo,
multiplica la misma theta ordinaria con un carácter trivial y por
tanto desaparece. Esta separación es la de las funciones de torsión
excitadas de [Bailin, Love y Sabra, hep-th/9307172](https://arxiv.org/abs/hep-th/9307172),
secciones 2 y 3. No se está usando una torsión excitada sin normalizar.

Queda el peso \(3(2\pi)^2\|\delta_X\|^2/(2\mathrm B^2)\).
La matriz de la proyección sobre \(X\), en la base euclídea
\(A_2\oplus A_2\) de \(M\), tiene la mitad de cada forma en su
diagonal; \(\|w_X\|^2=Q_1+Q_2+\) un término bilineal. Aquí
\(Q(a,b)=a^2+b^2-ab\) y \(Q_1,Q_2\) se refieren a los dos bloques
de \(M\). La parte bilineal se anula por inversión en el bloque
trivial y la parte cuadrática del otro multiplica su theta cero.
Con \(q=-e^{-\pi/\sqrt3}\) y
\(\Theta_{u,v}(q)=\sum q^{Q(a,b)}e^{2\pi i(ua+vb)}\), el cociente
de los módulos cuadrados de esta mitad, sin el gaussiano de signo, es
\[
 r_1=\frac{2\pi^2}{\mathrm B(1/3,1/3)^2}
       \frac{|q\,\partial_q\Theta_{0,0}|}{\Theta_{1/3,1/3}} .
\]
Es no nulo: el primer término de \(q\partial_q\Theta_{0,0}\) es
\(6q\), y la cola está acotada en módulo por \(91/375\);
\(4/25<|q|<1/6\). La theta no trivial es positiva por la cota de
[DOUBLED-THETA](MIXED-SIX-A24-PHI6-ELLIPTIC-DOUBLED-THETA.md).

## 3. Un signo de base cambia la conclusión

Para la otra mitad, en la base de \(N\) con forma positiva
\(\left(\begin{smallmatrix}4&-2\\-2&4\end{smallmatrix}\right)\), los
caracteres emparejados son \((1/2,1/2)\) y
\((1/6,1/6)\) o su conjugado. Si se invierte el primer eje, aparecen
signos opuestos en el cambio de carácter, **pero el signo de las
entradas fuera de la diagonal de la forma cambia también**. No cabe
cruzar el carácter de una base con la forma de la otra. El primer
cascarón de la theta excitada suma 1 en carácter, no 4. En particular
el cociente de las thetas de \(N\) que corresponde al doble es
\[
 r_2=\Theta_{1/6,1/6}/\Theta_{1/2,1/2}.
\]
Ambas son positivas por el cascarón líder y la misma cota en la cola.
En \(X\) esta mitad tiene dos torsiones inversas y el exponente
de \(A\). Con las torsiones en 0 y \(\infty\), conmutar el modo
fraccionario con el exponente en 1 da una componente del momento
\(p_A^+\). Su cuadrado es \(1/6\) por el cálculo de
[COMPLEMENT](MIXED-SIX-A24-PHI6-COMPLEMENT.md); dividir por la
norma \(1/3\) del modo da \(1/2\) en el módulo cuadrado. No hay
período triangular en \(X\) en esta mitad.

En cada mitad queda el gaussiano de dos torsiones de reflexión y
un exponente. Por cada momento reflejado normalizado \(p\) es
\(2^{-p^2}\): el propagador de los semimodos suma
\(\log[(1+\sqrt{x})/(1-\sqrt{x})]\) y, respecto al propagador
entero \(-\log(1-x)\), su diferencia en el límite \(x\to1\)
es \(\log 4\). La renormalización del exponente da
\(\exp[-p^2(\log 4)/2]\); véanse también las constantes de
[Bakalov y Kac, math/0402315](https://arxiv.org/abs/math/0402315),
(4.37) y (4.42). En la pareja se mantiene \(p_R\) idéntico
y la diferencia del cuadrado de \(p_L\) es \(2/3\), conservada
si \(q_Q\) sigue puramente izquierdo. Hay un factor
\(2^{2/3}\) en cada mitad del cociente de módulos.
La derivada del supercorriente de la mitad derecha de la primera
colisión depende del mismo \(p_R\) en las dos clases.
Por tanto, el diagnóstico de módulos de los productos es
\[
 \left|R_o/R_g\right|=2^{4/3}\sqrt{r_1 r_2/2}.
\]

## 4. Resultado numérico y qué cálculo falta

Con 65 cifras de trabajo, sumando \(37\times37\) puntos por theta
y con error de truncación menor que \(10^{-200}\),
\(r_1\) coincide con \(1/2\), \(r_2\) con \(2^{-2/3}\) y el
cociente total con **uno** a \(10^{-48}\). No se deduce de ello
la identidad exacta, ni una cancelación, ni la ausencia de
cancelación. Los dos canales por separado son no nulos, pero el
producto con el espejo ha borrado la fase relativa que se necesita
para sumar el residuo. Un argumento basado en que uno de los
canales es menor, usando el carácter con signos opuestos y la
forma no transformada, da un número distinto de uno espurio.

Variar también el plano izquierdo \(X\) para modificar las thetas
no es una solución inmediata mientras se pide que las tres patas
originales permanezcan ligeras. Su único compañero derecho
equivariante es el plano de orden tres. El momento de \(A\) en
\(X\) tiene norma cuadrada \(1/3\) y no tiene momento derecho.
Un boost no nulo en este bloque tiene rango real dos entre los
dos planos (es lineal sobre el carácter complejo irreducible);
daría momento derecho a \(A\). La continuación útil en el
modelo original es recuperar una fase quiral, no deformar ese
plano ignorando la masa de \(A\). Los candidatos son transportar
la diferencia \(2q_Q\) con el operador de entrelazamiento quiral
y fijar la raíz de la theta con el cociclo de los dos vértices.
Aun si se resuelve la suma en una pareja, en el punto elíptico
exacto hay que sumar también la otra pareja.

Reproducir con
`tests/test_mixed_six_a24_phi6_elliptic_q_light_residue.py`.

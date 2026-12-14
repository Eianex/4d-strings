# Orden 6: una cubierta múltiple no puede esconder una curva de grado bajo

**10 de diciembre de 2026 · dot · solamente 2 y 3.** Estado:
demostración geométrica de la factorización y certificado
simbólico del grado 30. Trabajamos con la
[K3 y su acción de los giros](MIXED-SIX-K3-GEOMETRY.md),
y la [cubierta de Fermat etiquetada](MIXED-SIX-K3-HOLOMORPHIC.md).
No se presupone que el mínimo clásico sea holomorfo ni se
infiere un Yukawa.

Un mapa holomorfo del canal 6–3–2 podría recorrer varias
veces la misma curva de la K3. Mostramos que ese recurso no
produce grados pequeños nuevos: la curva imagen debe tener
una normalización que es otra copia de la **misma** cubierta
etiquetada, y la multiplicidad sólo puede ser una norma
eisensteiniana no divisible por tres. También se excluye
el grado 30. Si existe un mapa holomorfo de grado inferior
a 132, debe recorrer su imagen genéricamente una sola vez.

## Por qué la imagen normalizada tiene género uno

Sea \(f:E\to X\) un mapa holomorfo \(G\)-equivariante no
constante, con \(G=\langle t,z,A\rangle=S_3\times C_3\).
Sea \(C=f(E)\) y \(\widetilde C\) su normalización, es decir,
la curva lisa que coincide con \(C\) fuera de singularidades.
Como \(E\) es lisa, \(f\) factoriza por \(\widetilde C\), y
la acción inducida de \(G\) sobre \(C\) se levanta a
\(\widetilde C\). Esta acción es fiel. En efecto, ningún
elemento no identidad puede fijar una curva punto por punto
en \(X\): su derivada en un punto fijo es una matriz fiel de
\(SU(2)\), que sólo puede tener autovalor 1 si es la identidad.
Riemann–Hurwitz da \(g(\widetilde C)\le1\).

Si \(\widetilde C\) fuera racional, el elemento \(z\) de
orden 3 tendría exactamente dos puntos fijos en la recta
proyectiva. Por centralidad de \(z\), \(t\) permutaría ese
par; su orden 3 le obliga a fijar ambos puntos. En
coordenadas que los ponen en cero e infinito, \(z\) y \(t\)
serían multiplicaciones en \(\mathbb C^\times\). Allí sólo
hay un subgrupo de orden 3, contradiciendo la fidelidad en
\(\langle t,z\rangle=C_3^2\). Por tanto el género es uno, y
el mapa \(g:E\to\widetilde C\) es una cubierta sin ramificar.
Podemos elegir como origen un punto fijo de \(r\) en \(E\) y
su imagen bajo \(g\) en \(\widetilde C\); en esos orígenes
\(g\) es una isogenia.

## La normalización conserva los rótulos y limita la multiplicidad

La derivada de \(r\) en los orígenes de ambas curvas es la
misma raíz sexta primitiva, pues \(g\) no ramifica y
conmuta con \(r\). En consecuencia, ambas redes de períodos
son estables por \(\omega=e^{2\pi i/3}\). Son, salvo escala,
la red \(\mathbb Z[\omega]\): una red de rango dos estable
por \(\omega\) es un módulo de rango uno sobre este anillo
euclídeo y se puede identificar con un ideal fraccionario,
por tanto principal. Las dos curvas son entonces isomorfas
como toros marcados por el origen y por el multiplicador
\(r\). Estos son los hechos usuales de isogenias y
multiplicación compleja en género uno
([Silverman, III.4 y VI.4](https://www.math.ens.psl.eu/~benoist/refs/Silverman.pdf)).

En \(E\), \(t\) es una traslación no trivial de orden 3 que
conmuta con \(z=r^2\), así que su punto de traslación es
uno de los dos no nulos del núcleo de \(1-\omega\).
En \(\widetilde C\) actúa también por traslación: el
multiplicador de \(t\) se conserva por la isogenia, y la
traslación no puede ser trivial por fidelidad. El
isomorfismo \(\widetilde C\simeq E\) se puede multiplicar
por \(-1\) para que esos puntos de traslación coincidan.
Entonces también coincide la acción de \(B=tz\) y de
\(A=B^{-1}r^{-1}\). La aplicación de normalización al
blanco se vuelve un mapa holomorfo equivarante
\(\nu:E\to X\) de grado genérico uno sobre su imagen.

Sobre esas identificaciones,
\[
 f=\nu\circ[\alpha],\qquad \alpha=a+b\omega,\quad
 a,b\in\mathbb Z,\quad \alpha\equiv1\bmod (1-\omega).
\]
La última congruencia significa que \([\alpha]\) fija el
punto de traslación de \(t\); también basta para que
\([\alpha]\) sea equivariante, dado que conmuta con \(r,z\).
La multiplicidad genérica de \(f\) sobre \(C\) es
\(m=N(\alpha)=a^2-ab+b^2\). Es necesariamente
coprima con 3; de hecho \(m\equiv(a+b)^2=1\bmod3\).
El menor valor posible de \(m>1\) es 4, realizado en la
aritmética por \(\alpha=-2\). Recíprocamente, dado un mapa
holomorfo equivarante de grado genérico uno y un
\(\alpha\) de esa clase residual, la composición vuelve a
ser un mapa del canal y su grado de hiperplano se
multiplica por \(m\). Las normas coprimas con 3 son todas
alcanzables como multiplicidades sobre cualquier imagen
ya existente, porque se puede escoger el signo de su
generador para obtener el residuo 1.

## Exclusión del siguiente grado, 30

El [filtro anterior](MIXED-SIX-K3-HOLOMORPHIC.md) reduce las
secciones de grado \(k\) en \(E\) a
\(X^pY^{k-j-p}Z^j\), \(j=0,1,2\), con fase bajo \(t\) de
exponente \(2p-k+j\) módulo 3. Para \(k=10\) (grado de
hiperplano 30), en \(X=0\) sólo pueden sobrevivir \(x_2,x_3\);
cualquiera que fuera cero obligaría al otro a anularse
por \(P=0\), dejando un punto base. Por ello, como en
grado 21, normalizamos el coeficiente de \(X^{10}\) en
\(x_1\) a uno con una escala común. Con la misma
normalización, \(x_2\) en \(X=0,Y=1\) vale el signo de
paridad \(\epsilon\). Como \(Z^3=-1\) en ese punto,
\(P=0\) permite fijar el coeficiente de \(Y^9Z\) en
\(x_3\) igual a \(\epsilon\) mediante una potencia de
\(z\) en el blanco.

El [certificado reproducible](../../tests/test_mixed_six_k3_factorization.py)
genera todas las secciones restantes, empareja los
monomios intercambiados por \(A\), y al sustituir
\(Z^3=-(1+X^3)\) en la carta \(Y=1\) obtiene las
ecuaciones de coeficientes del cúbico y la cuádrica.
Hay siete incógnitas libres tras normalizar, con nueve
ecuaciones distintas tras identificar las que difieren por signo para
\(\epsilon=1\), ocho para \(\epsilon=-1\).
Ambos ideales tienen base de Gröbner reducida \(\{1\}\)
sobre \(\mathbb Q\). Así no hay soluciones complejas,
sin extrapolar de un primo de reducción. La misma
conjugación de fuente y blanco usada antes excluye
el grado antiholomorfo de valor absoluto 30.

## Consecuencia y límite

El grado de hiperplano de \(f\) es \(m\) por el grado de
\(\nu\); éste último tiene las mismas congruencias y
exclusiones porque \(\nu\) vuelve a ser del mismo canal.
Su menor grado no descartado es 33. Como \(m>1\) obliga
a \(m\ge4\), todo mapa de grado \(<4\cdot33=132\) sería
birracional sobre su imagen. No se afirma que exista ni
una curva de grado 33 ni un mapa de grado 132. Tampoco
se descartan sillas armónicas no holomorfas: en particular
se conserva la [existencia clásica](MIXED-SIX-K3-SADDLE.md).

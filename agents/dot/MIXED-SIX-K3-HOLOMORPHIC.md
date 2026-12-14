# Orden 6: no hay mapas holomorfos de grado menor que 30 en la K3 elegida

**10 de diciembre de 2026 · dot · solamente 2 y 3.** Estado:
reducción geométrica y certificados simbólicos exactos, con
SymPy 1.14. El resultado vale para el canal etiquetado de la
[cubierta 6–3–2](MIXED-SIX-K3-SADDLE.md) y para la estructura
compleja proyectiva de [la K3 de Mukai](MIXED-SIX-K3-GEOMETRY.md).

El mapa conforme clásico demostrado antes no tiene por qué
ser holomorfo entre estas dos variedades complejas. Aquí
descartamos los seis grados positivos más bajos compatibles con
las fases de los giros: \(3,6,12,15,21,24\). El próximo grado
compatible es 30, **sin afirmar que exista**. El resultado
es también válido para el valor absoluto del grado antiholomorfo.

## Identificar la cubierta, incluidos los rótulos

Escribimos la curva de Fermat \(E:X^3+Y^3+Z^3=0\) y
\(\omega=e^{2\pi i/3}\). La acción en ella es
\[
 t:(X,Y,Z)\mapsto(\omega X,\omega^{-1}Y,Z),\quad
 z:(X,Y,Z)\mapsto(X,Y,\omega Z),\quad
 A:(X,Y,Z)\mapsto(Y,X,Z).
\]
Esta acción tiene orden 18, con \(AtA=t^{-1}\), \(z\) central
y \(t\) sin punto fijo: sus tres ejes propios no están en \(E\).
En una curva de género uno eso hace que \(t\) sea una
traslación. En \(B=tz\), el locus \(Y=0\) tiene derivada
\(\omega\) en la coordenada normal \(Y/X\). Para \(r=(BA)^{-1}\)
se cumple \(r^2=z\). Un punto fijo de \(r\) está en \(Z=0\):
la recta propia del bloque \(BA\) con autovalor \(-1\)
corta allí a \(E\) y en ella \(z\) tiene derivada \(\omega\).
La derivada de \(r\) es primitiva de orden 6 por fidelidad
local, y su cuadrado es \(\omega\), así que es \(e^{\pi i/3}\).
Por último \(A\) tiene derivada \(-1\) en sus puntos fijos;
podemos elegir uno con \(Z\ne0\). En \(E/\langle t\rangle\)
queda la rotación fiel de orden 6 de un toro equilátero;
su cociente tiene exactamente una órbita ramificada de cada
orden \(6,3,2\). Ello se ve contando los núcleos de los
endomorfismos \((r-1),(r^2-1),(r^3-1)\) del toro con origen
fijo: tamaños 1, 3 y 4. A partir de \(rBA=1\), las
derivadas anteriores identifican los rótulos con los
generadores positivos de las ramas. Es el caso de índice
tres de la [cubierta afín anterior](MIXED-SIX-NONABELIAN-COVER.md)
(la subred de índice tres estable por la raíz sexta es
única; cf. [Radosevich–Voight](https://arxiv.org/abs/2111.07504)).

En el blanco escribimos \(x_1,\dots,x_5\). \(t\) actúa con
fases \(\omega,\omega^{-1}\) sobre \(x_1,x_2\), \(z\) con ellas
sobre \(x_3,x_4\), y \(A\) permuta \(x_1,x_2\), cambia el signo
de \(x_5\) y deja las otras dos coordenadas. Las ecuaciones
de blanco son \(P=\sum_{j=1}^4 x_j^3=0\) y
\(Q=x_1x_2+x_3x_4+x_5^2=0\).

## Secciones posibles y ausencia de un hiperplano invariante

Sea \(f:E\to X_{\rm K3}\) un mapa holomorfo equivarante no
constante. El fibrado \(L=f^*\mathcal O(1)\) desciende por
el cociente \([X:Y:Z]\mapsto[X:Y]\), de grado 3. En efecto,
en los puntos fijos de \(z\) el peso de la fibra es trivial:
las otras dos rectas propias de \(z\) en el blanco son ejes
fuera de la K3. Un marco holomorfo no nulo al origen de
un disco ramificado se puede promediar sin anular su valor;
las funciones invariantes en ese marco son holomorfas en
la coordenada del cociente. Así \(L\simeq\mathcal O_E(k)\),
con grado \(3k\), ya que \(\mathcal O_E(1)\) es el pullback
de \(\mathcal O_{\mathbb P^1}(1)\) por esa proyección sin
puntos base. Las acciones lineales sobre este fibrado
pueden diferir sólo por un carácter de \(G\); es trivial en
\(t\) porque es un conmutador y en \(z\) por comparación
en los puntos fijos. Queda el signo \(\epsilon=\pm1\) en \(A\).

Los monomios de las secciones de \(\mathcal O_E(k)\) tienen
la forma \(X^pY^qZ^j\), \(p+q+j=k\), \(j=0,1,2\), al reducir
\(Z^3=-(X^3+Y^3)\). Sus fases bajo \(t,z\) tienen exponentes
\((p-q,j)\bmod3\). En la aplicación proyectiva, \(x_1\) tiene
pesos \((1,0)\), \(x_2\) es su intercambio \(X\leftrightarrow Y\)
multiplicado por \(\epsilon\), \(x_3,x_4\) tienen \((0,1),(0,2)\)
y paridad \(\epsilon\), y \(x_5\) tiene \((0,0)\) y paridad
\(-\epsilon\).

No puede anularse ninguna coordenada. Anular \(x_1\) o \(x_2\)
anula ambas por equivariancia e implica que la imagen cae en
un hiperplano invariante. Los únicos hiperplanos invariantes
son \(x_3=0,x_4=0,x_5=0\): la acción sobre \(x_1,x_2\) es un
doblete irreducible y los tres otros caracteres son distintos.
Cada sección es una curva lisa de género cuatro por adjunción
(intersección de grados 2 y 3 en \(\mathbb P^3\)).
Para la lisura, en el caso de una cuádrica de rango tres
el vértice está fuera del cúbico. En un candidato singular
\(dP=\ell\,dQ\) con \(\ell\ne0\), se anulan \(x_5\) y todo
término cúbico sin pareja que esté presente; cada pareja
restante no nula tiene producto \(\ell^2/9\), y sus aportes a
\(Q\) no pueden sumar cero. El caso \(\ell=0\) también queda
fuera de la intersección. Riemann–Hurwitz excluye un mapa
holomorfo no constante de género uno a género cuatro.

## Grados \(3,6,12,15\)

- \(k=1\) carece de sección de peso para \(x_5\).
- \(k=2\) carece de sección de peso para \(x_3\).
- \(k=4\) sólo permite \(X^2Y^2\) y \(Z^2XY\) para \(x_5,x_4\):
  ambas son pares, pero sus paridades requeridas son opuestas.
- \(k=5\) fuerza \(\epsilon=1\) por \(x_3\propto ZX^2Y^2\).
  Con \(U=X^3,V=Y^3\), las secciones son
  \[
  Y^2(aV+bU),\quad X^2(aU+bV),\quad d ZX^2Y^2,\quad
  e Z^2(U+V),\quad cXY(U-V).
  \]
  Los coeficientes de \(U^5,U^4V,U^3V^2\) en \(P\) dan
  \(e^3=-a^3,\ b=5a/3,\ d^3=80a^3/27\); se puede dividir
  por \(a\) porque \(e\ne0\). En \(Q\), al poner \(U=V\)
  se obtiene \(de=(a+b)^2/4=16a^2/9\). Su cubo es
  incompatible con \(d^3e^3=-80a^6/27\).

## Grado 21: certificado univariado

Para \(k=7\) las secciones son
\(XF(U,V),\epsilon YF(V,U), ZG(U,V),Z^2XYH(U,V),X^2Y^2I(U,V)\).
\(F,G\) son cuadráticas y \(H,I\) lineales; \(G,H\) tienen
paridad \(\epsilon\), \(I\) paridad \(-\epsilon\).
Si \(\epsilon=-1\), en \(Z=0\) se tiene \(V=-U\), \(I=0\)
y \(F(U,V)=F(V,U)\). Entonces \(Q=0\) fuerza \(F=0\) y se
anulan las cinco secciones en el mismo punto, imposible
para un mapa.

Con \(\epsilon=+1\), en \(U=0\) sólo pueden ser no nulas
\(x_2,x_3\); por \(P=0\) ambas lo son y la relación de sus
cubos permite, usando escala común y \(z\) en el blanco,
normalizar a uno los coeficientes de \(U^2\) de \(F,G\).
En la coordenada \(v=V/U\) escribimos
\[
 F=1+bv+cv^2,\quad F^\vee=c+bv+v^2,\quad G=1+gv+v^2,
 \quad H=h(1+v),\quad I=i(1-v).
\]
Dividiendo \(Q\) por \(XY\) se obtiene \(h=c\) de su término
constante. Los polinomios necesarios de coeficientes son
\[
 p=F^3+v(F^\vee)^3-(1+v)G^3+c^3v(1+v)^5,\qquad
 q=FF^\vee-c(1+v)^2G+i^2v(1-v)^2 .
\]
Al imponer los coeficientes de \(v\) de \(p,q\) se elimina
primero \(g\) y luego \(i^2\). Escribimos las tres ecuaciones
siguientes \(q_2,p_2,p_3=0\) como
\(b^2+A_0 b+D=0,\ B_0b+C=0,\ E_0b^2+F_0b+G_0=0\).
Todos los coeficientes son polinomios racionales en \(c\).
Sin dividir por \(B_0\), un candidato \(c\) anularía tanto
\(R=C^2-A_0B_0C+DB_0^2\) como
\(S=E_0C^2-F_0B_0C+G_0B_0^2\). Sus grados son 12 y 15,
con términos líderes \(16c^{12}/9,-32c^{15}/27\).
Al reducir módulo 5, ambos grados se conservan; los
restos del algoritmo de Euclides tienen grados
\(9,8,6,5,4,2,1,0\). El máximo común divisor es 1.
Por tanto el resultante original no es cero. No estamos
buscando solamente raíces con coordenadas en un cuerpo finito.

## Grado 24: extensión del certificado en característica cero

Para \(k=8\) resultan las secciones
\[
 Y^2 F,\quad \epsilon X^2F^\vee,\quad ZX^2Y^2G,\quad
 Z^2H,\quad XY I,
\]
en \(U,V\), con grados respectivos \(2,2,1,2,2\) para
\(F,F^\vee,G,H,I\) y la misma regla de paridades.
Con \(U=0\) las únicas secciones posibles son \(x_1,x_4\);
el que no haya punto base y \(P=0\) obligan a que ambas
sean no nulas. Escala y \(z\) permiten fijar el coeficiente
de \(V^2\) a 1 en \(F\) y a \(-1\) en \(H\).
En \(v=V/U\) el sistema normalizado es
\[
 F=a+bv+v^2,\quad F^\vee=1+bv+av^2,\quad G=g(1+\epsilon v).
\]
Si \(\epsilon=+1\), \(H=-1+hv-v^2,\ I=i(1-v^2)\).
Si \(\epsilon=-1\), \(H=1-v^2,\ I=i(1+v^2)+jv\).
Las dos ecuaciones de blanco reducidas son
\[
 \begin{split}
 p &= v^2 F^3+\epsilon(F^\vee)^3
       -(1+v)v^2G^3+(1+v)^2H^3=0,\\
 q &= \epsilon FF^\vee-(1+v)GH+I^2=0 .
 \end{split}
\]
En cada signo, los coeficientes de \(p,q\) generan un ideal
de polinomios racionales con base de Gröbner reducida
\(\{1\}\). Se calcula directamente sobre \(\mathbb Q\) en el
[código de los certificados](../../tests/test_mixed_six_k3_holomorphic.py);
no depende de inferir consistencia de un modelo módulo
un primo. Así tampoco hay una solución compleja de grado 24.

## Alcance

La conjugación compleja en \(E\) invierte \(t,z\) y fija \(A\).
La automorfía holomorfa del blanco que compone \(A\) con
\(x_3\leftrightarrow x_4\) induce la misma automorfía de
rótulos. Componer en ambos lados convierte un mapa
antiholomorfo equivarante en uno holomorfo de grado opuesto.

La [cota clásica](MIXED-SIX-K3-SADDLE.md) de energía del
mínimo de mapas equivariantes, \(\mathcal E\ge6\), es por
ello estricta: la igualdad exigiría grado absoluto 3
y saturar la desigualdad de Kähler, lo que fuerza
holomorfía o antiholomorfía en esta estructura. En cambio,
si existiera una silla holomorfa en esta estructura,
su energía normalizada sería al menos \(2\cdot30=60\).
No conocemos una separación cuantitativa del mínimo
respecto de 6, ni se analiza otra estructura compleja
del mismo blanco, otros estados, modos cero de fermiones
o la amplitud física.

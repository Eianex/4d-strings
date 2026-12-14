# Orden 6: un padre elíptico para toda la familia de Hesse

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** identidad exacta de doble cociente discreto en
la familia de Landau–Ginzburg, compatible con el intercambio
de orden dos; cámara geométrica explícita del modelo padre.
No se identifica el cociente cuántico restante con una
acción geométrica, ni se ha transportado el Yukawa.

Los cálculos del [tensor de Fermat](MIXED-SIX-GEPNER-FERMAT-TENSOR.md)
dieron una terna candidata para seguir desde Hesse,
pero no controlan la masa de cada pata entre los dos
extremos. Hay una segunda manera de describir toda la
familia: añadir provisionalmente dos graduaciones
cúbicas independientes. El modelo que resulta tiene
una cámara con tres curvas elípticas calculables.
Para recuperar el modelo físico de partida hay que
deshacer esas dos graduaciones mediante su simetría
cuántica, no ignorarlas.

## 1. Añadir y deshacer dos fases sin perder el orden dos

Sea \(\mathcal T_\lambda\) el sistema sin cociente de
tres grupos de tres campos, con lápiz \(x^3+y^3+z^3+
\lambda xyz\) en los dos primeros y Fermat en el
tercero. \(J_i\) es la fase escalar en el trío \(i\),
y \(D_i\) actúa por exponentes \((0,1,2)\) en el
trío \(i=1,2\). El modelo que seguimos usa
\[
 H=\langle J_1+J_2+J_3,D_1,D_2\rangle,\qquad
 A:\ J_1\leftrightarrow J_2,\quad D_1\leftrightarrow D_2.
\]
El intercambio \(A\) actúa también en el tercer trío
como antes. Ampliamos a
\[
 P=\langle J_1,J_2,J_3,D_1,D_2\rangle
   =H\oplus L,\qquad
 L=\langle J_3,J_1-J_2\rangle\simeq C_3^2 .
\]
La última igualdad es una descomposición que respeta
\(A\); sus dos rectas tienen signo positivo y negativo,
respectivamente. Así, \(\mathcal T_\lambda/P\) es el
resultado de cocientar \(\mathcal T_\lambda/H\) por \(L\).
Su simetría cuántica \(\widehat L\) es el grupo de
caracteres que pesan los sectores de \(L\), no una
nueva fase en los nueve campos. Por equivalencia de
orbifold abeliano sin torsión,
\[
           \mathcal T_\lambda/(H\rtimes A)
       \simeq (\mathcal T_\lambda/P)/(\widehat L\rtimes A).
\]
La acción de \(A\) sobre los caracteres es la dual
de la que actúa en \(L\). El complemento explícito
permite usar el levantamiento de intercambio sin
añadir una fase mixta. Véanse
[Giaccari y Volpato](https://arxiv.org/abs/2210.10034)
para el marco de recocientes por simetrías cuánticas.

Para comprobar que la inversión no pierde una
holonomía de \(A\), fijamos un fondo \(a\) para \(A\)
sobre una superficie cerrada orientada \(\Sigma_g\).
Una conexión de \(L\) está en \(H^1(\Sigma_g,L_a)\),
donde el subíndice indica el sistema local con el
signo de \(A\); una conexión dual está en
\(H^1(\Sigma_g,\widehat L_a)\). Su fase de acoplamiento
es la evaluación del cup producto. La dualidad de
Poincaré con coeficientes locales hace que la
suma de Fourier sobre la segunda anule todas las
clases de la primera excepto cero. Con la
normalización de grupoide, la magnitud restante es
\[
 \frac{|H^1(\Sigma_g,\widehat L_a)|}
      {|H^0(\Sigma_g,L_a)|\,|H^0(\Sigma_g,\widehat L_a)|}
       = |L|^{\,2g-2}.
\]
En la última igualdad se usa \(H^2\) dual de \(H^0\)
y la característica de Euler de un sistema local
de rango dos sobre \(\mathbb F_3\). En el toro
el factor es exactamente uno en **cada** fondo de
\(A\); en otro género es sólo un factor de Euler
independiente del fondo, absorbible en la
normalización o el dilatón constante. La suma
actúa sobre holonomías cúbicas y no sobre los bits
de espín: la cancelación vale con un espín fijo,
siempre que se use el mismo cociente sin torsión.
No se ha calculado con esto un correlador con
defectos cuánticos insertados en puntos marcados.

## 2. Cálculo de los toros del padre

En \(\mathcal T_\lambda/P\) los tres \(J_i\) se
pueden realizar mediante tres GLSM con cargas
\(1,1,1,-3\) y un campo multiplicador por trío.
En la cámara positiva obtenemos \(E_\lambda/D\),
\(E_\lambda/D\), y \(E_0\), respectivamente.
El parámetro de las dos primeras cámaras se
puede mantener igual para conservar \(A\).
Ésta es la construcción de fases de
[Witten](https://arxiv.org/abs/hep-th/9301042);
no presupone un valor del área o del campo B
del toro en el punto LG. El grupo
\(D=\langle\operatorname{diag}(1,\omega,\omega^2)\rangle\)
actúa libremente: sus puntos fijos proyectivos
son los ejes, que no pertenecen a la cúbica.
Su determinante y el carácter del potencial valen
uno, así que conserva la forma holomorfa. En
una curva lisa de género uno eso lo hace una
traslación de orden tres. Sobre el lápiz véase
[Artebani y Dolgachev](https://arxiv.org/abs/math/0611590).

La aplicación
\((x:y:z)\mapsto(a:b:w)=(x^3:y^3:xyz)\)
identifica el cociente con
\[
                   -ab(a+b+\lambda w)=w^3 .
\]
En efecto, \(c=z^3=-a-b-\lambda w\) y \(abc=w^3\).
En el abierto de coordenadas no nulas, las tres
preimágenes proyectivas son exactamente la órbita
de \(D\): de las nueve elecciones de cocientes de
raíces cúbicas se retienen las tres con el producto
fijado por \(w\). Con \(X=-w,Y=a,Z=b\), la cúbica
es
\[
             Y^2Z-\lambda XYZ+YZ^2=X^3.
\]
Sus invariantes de Weierstrass son
\(c_4=\lambda(\lambda^3+24)\) y
\(\Delta=-(\lambda^3+27)\). En particular, el cociente
es liso durante \(0\le\lambda\le6\), y
\[
             j(E_\lambda/D)=
             -\frac{\lambda^3(\lambda^3+24)^3}{\lambda^3+27}.
\]
Para \(\lambda=0\) da 0; para \(\lambda=6\) da
\(-12\,288\,000\). Las curvas **sin cocientar**
en ambos extremos son la misma cúbica de Fermat
por la transformación de Fourier. Sus cocientes
difieren porque la transformación no deja fija
la misma traslación marcada de orden tres. Las tres
isogenias de Fermat por líneas no estables bajo
\(\omega\) se identifican mediante las unidades de
\(\mathbb Z[\omega]\); la curva cociente se puede
representar con período \(3\omega\), equivalente
a \(1/2+3i\sqrt3/2\). La línea estable corresponde
al cociente con \(j=0\). Esto especifica la
estructura compleja de los toros pertinentes,
no todo su módulo de Narain.

## 3. Por qué el paso cuántico aún importa

Para el padre de un trío con \(J_i,D_i\), los dos
sectores de \(J_i,J_i^2\) sin coordenadas fijas
aportan un fundamental Ramond cada uno al anillo
protegido; la proyección por \(D_i\) conserva ambos
porque su determinante es uno. Los otros dos
fundamentales provienen del sector identidad.
El carácter cuántico que toma \(J_i\) a \(\omega\)
pesa a los dos primeros por \(\omega,\omega^2\).
Es posible escoger ese carácter en los tres tríos
simultáneamente: \(1+1+1=0\bmod3\), así que es
trivial en \(H\) y conmuta con \(A\).

Para \(0<\lambda\le6\), la curva \(E_\lambda/D\)
tiene \(j<0\), distinto de \(0,1728\).
Un automorfismo holomorfo de orden tres de esa
curva sólo puede ser una traslación: las unidades
del retículo que fijan el origen son \(\pm1\).
Una traslación es trivial sobre sus estados de
cohomología, y no reproduce los dos caracteres
distintos del cálculo LG en ese factor. Por tanto
no podemos sustituir el generador cuántico
por una traslación geométrica **factor a factor**
si queremos conservar la misma acción protegida.
Esto no decide si se puede transportar el
generador al variar Kähler, ni descarta otra
descripción geométrica tras una dualidad o
con otra descomposición de los toros.

El resultado da un padre controlado para revisar
el transporte del acoplamiento: queda hallar cómo
actúa \(\widehat L\) sobre su red de momentos y
espines y cuáles son allí los tres vértices marcados.
No convierte la interacción en un Yukawa geométrico
ordinario ni demuestra cuatro dimensiones intrínsecas.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_hesse_parent.

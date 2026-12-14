# Orden 6: el espejo de Fermat conserva la traza de espín completa

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** isometría de redes impares y de los productos
locales NS antes del último cociente, equivarante para
la permutación residual; identidad de funciones de
partición en el toro de espín común, con su signo de Arf.
No es aún una identificación de todos los bloques
heteróticos de espín separado ni del Yukawa no protegido.

En el [camino de Hesse](MIXED-SIX-GEPNER-MIRROR.md),
la fila I se deforma a un punto de Fermat con grupo
\(H\rtimes\langle A\rangle\). Se había comprobado un
espejo de los estados protegidos con \(H^\perp\),
y que el candidato dual admite un GLSM con cámara
geométrica. Aquí se comparan todos los pesos que
entran en la traza, no sólo los fundamentales
protegidos. La diferencia de signo en la traza
periódica-periódica se puede calcular, no suponer.

## 1. Los cocientes de fase son redes explícitas

Cada mínimo \(k=1\) se escribe como un bosón
de carga central uno: \(J=i\partial H/\sqrt3\)
y \(G^\pm\) son exponenciales de momento
\(\pm\sqrt3\). En el invariante diagonal
de Neveu–Schwarz (NS), los momentos
izquierdo y derecho \(x/\sqrt3,y/\sqrt3\)
tienen \(x,y\) enteros y \(x-y=0\bmod3\).
En Ramond común se añade \((1/2,1/2)\):
la red de un factor tiene forma
\[
 b((x,y),(x',y'))=(xx'-yy')/3,\quad
 \mathrm{Gram}_{(1,1),(3,0)}
   =\begin{pmatrix}0&1\\1&3\end{pmatrix}.
\]
Es impar y unimodular, con vector característico
\(w=(1,1)\). El espín del estado se obtiene
de la norma de la red, no imponiendo paridades
por separado a cada vértice. Para la construcción
por red impar y la clase de Ramond, véase
[Gaiotto–Johnson-Freyd](https://arxiv.org/abs/1811.00589).

La fase cúbica \(a\in\mathbb Z/3\) se
escribe como el desplazamiento nulo
\(v(a)=(-a,+a)\). Su carácter es
\(\exp[-2\pi i a(x+y)/3]\); en los módulos
NS diagonales coincide con
\(\exp[2\pi i ax/3]\), la fase que actúa
sobre la variable quiral. También tiene
orden tres en Ramond común porque
\(x+y\) es entero. Los desplazamientos de
fase son mutuamente nulos, de modo que
en el cociente sin torsión no aparece
una fase bilineal adicional de vacío.
En el sector de fase \(a\),
\(x-y=-2a=a\bmod3\).
El proyector de fases exige que
la suma sea ortogonal al grupo.

Para los nueve pares de momentos, definimos
\(\mathbf X=\mathbf x+\mathbf y\),
\(\mathbf Y=\mathbf x-\mathbf y\).
En NS el cociente por \(H\) tiene, exactamente,
\[
 \Lambda_H=\{(\mathbf x,\mathbf y)\in\mathbb Z^{18}:
           \mathbf Y\bmod3\in H,\ \
           \mathbf X\bmod3\in H^\perp\}.
\]
Los osciladores de corriente no se retuercen por
un desplazamiento. La red de momentos anterior
es integral: el producto entre dos vectores es
\((\mathbf X\cdot\mathbf Y'+
  \mathbf X'\cdot\mathbf Y)/6\), y su numerador
es divisible por tres por ortogonalidad y por
dos por las paridades coordenada a coordenada.
Tiene índice \(3^9\) dentro de las coordenadas
enteras, porque se retienen \(3^9\) de los
\(3^{18}\) residuos. Con la forma de signo
\((9,9)\) de escala \(1/3\) esto da
determinante de valor absoluto uno.
El vector \(w=(\mathbf1,\mathbf1)\) vuelve a
ser característico. En Ramond común se usa
\(\Lambda_H+w/2\): las restricciones para
\(\mathbf X,\mathbf Y\bmod3\) no cambian porque
la escala \(J=\mathbf1\) pertenece tanto a
\(H\) como a \(H^\perp\).

La reflexión
\[
          (\mathbf x,\mathbf y)\longmapsto
          (\mathbf x,-\mathbf y)
\]
intercambia \(\mathbf X\) y \(\mathbf Y\),
transforma \(\Lambda_H\) en
\(\Lambda_{H^\perp}\), preserva todos los
pesos y revierte la carga derecha. Es una
isometría de redes, no una comparación de
unos pocos coeficientes. El vector \(w/2\)
se transforma a la misma clase Ramond:
la diferencia \((0,-\mathbf1)\) cae en
la red dual y tiene norma impar \(-3\).
Ésta es una forma global de ver el
cambio de paridad Ramond.

## 2. El signo y el intercambio residual

Para comprobar el signo por cada copia,
sea \(s=0,1\) según la condición espacial
NS o Ramond. Antes de desplazar la red,
la paridad del estado semilla es
\[
       (-1)^{(X-s)(Y+2a)/3},\qquad a=Y\bmod3 .
\]
Es la norma del representante entero
\((x+a-s/2,\ y-a-s/2)\) de la red semilla.
Cambiar \(a\) por \(a+3\) no modifica el signo.
Tras reflejar la derecha, el exponente
pasa a \((Y-s)(X+2a')/3\), \(a'=X\bmod3\).
La diferencia de exponentes módulo dos
es \(s(X-Y)\); para \(s=1\), \(X-Y=2y\)
es impar. Por copia, por tanto, se
preserva la paridad NS y se invierte
la Ramond. En las nueve copias el total
se invierte de nuevo sólo en Ramond.

Para la inserción temporal de \(A\)
se toma la permutación graduada del
producto de módulos. Sólo contribuyen
estados fijos por la permutación. En
cada par intercambiado el estado de
cada copia es el mismo y la
transposición da \((-1)^F\), con la
paridad semilla anterior. Los rótulos
de desplazamiento también quedan
fijos y se pueden elegir con el mismo
representante en las copias del par;
la acción sin torsión es el transporte
de los módulos por permutación.
Hay **cuatro** pares, así que los
cuatro cambios Ramond se compensan.
La copia fija no da signo de
intercambio. El factor total en
la traza es, tanto sin como con
inserción de \(A\),
\[
             (-1)^{s t},
\]
donde \(t=1\) significa inserción
temporal de la paridad fermiónica,
o tiempo periódico. Es el signo
de Arf del toro; véase
[Karch–Tong–Turner](https://arxiv.org/abs/1902.05550).
La reflexión actúa también sobre
los osciladores derechos, preservando
sus pesos y sus trazas.

En espín común, modular \(S\) intercambia
las dos condiciones de contorno y
las dos holonomías. Modular \(T\)
manda \((s,t;e,f)\) a
\((s,t+s+1;e,f+e)\), donde \(e,f\)
son los rótulos espacial y temporal
de \(A\), todo módulo dos. Si \((e,f)\)
no es trivial siempre se puede
llevar a una inserción puramente
temporal. El signo \(st\) no se
altera. Con la covariancia modular
usual del cociente de permutación
torsión-cero
([Borisov–Halpern–Schweigert](https://arxiv.org/abs/hep-th/9701061)),
queda la igualdad de las trazas
en los cuatro bloques de \(A\) y
los cuatro espines comunes,
invirtiendo la carga derecha y
multiplicando por el signo de Arf.
El promedio final en \(A\) conserva
la identidad. Las pruebas enumeran
los residuos de momentos, reconstruyen
las dos bases enteras y verifican
coeficientes con signo, no sólo
los grados del anillo B.

## 3. Producto local y límite de la identificación

Antes de cocientar por \(A\), la
isometría lleva el producto de
exponenciales al producto de
exponenciales, con el mismo exponente
bilineal. La razón de los dos
cociclos de la red tiene conmutador
trivial: la isometría conserva el
emparejamiento entero y la paridad.
En una red libre, un cociclo
simétrico se absorbe en las fases
de los vectores; basta escindir
su extensión abeliana sobre una
base. Se obtiene un isomorfismo
del álgebra de operadores locales
NS, no sólo de su espacio de estados.

La elección del isomorfismo puede
hacerse compatible con \(A\). Dos
levantamientos de la misma acción
sobre momentos y corrientes
difieren en un carácter \(\chi\)
de la red, por la multiplicación
de exponenciales. Para un momento
fijo por \(A\), las fases de los
dos levantamientos de permutación
en NS son iguales, por el signo
por par calculado arriba. Luego
\(\chi=1\) en \(\ker(1-A)\).
El carácter que sobre
\(\mathrm{im}(1-A)\) vale
\(\chi(p)\) en \((1-A)p\) está
bien definido. Se extiende a la
red entera (se pueden tomar raíces
de fases en \(U(1)\)) y conjugando
por ese carácter se igualan los
levantamientos. Esto compara
también el producto en el sector
NS no torcido por \(A\) que sobrevive
a su proyección.

La identificación de las trazas
de espín común **no** se usa como
prueba por sí sola de los productos
entre sectores torcidos por \(A\),
de una GSO heterótica distinguida
por espines izquierdo y derecho,
ni del transporte del Yukawa de
tres osciladores. Sí acerca la teoría
de Fermat al [dual con cámara de sigma
modelo toroidal](MIXED-SIX-GEPNER-MIRROR.md):
ya hay una comparación de pesos en
todo el toro de espín común, en un
punto y con una elección de espejo
explícitos. Sigue sin quedar decidida
la pregunta de si la rama del
acoplamiento es intrínsecamente 4D.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_spin_mirror.

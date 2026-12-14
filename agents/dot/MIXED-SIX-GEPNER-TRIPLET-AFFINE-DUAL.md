# Orden 6: el triplete natural también tiene un marco toroidal

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** identidad de recociente y conjugación geométrica exactas para
las simetrías del padre toroidal de la fila II pura. Existe un régimen
de gran volumen del cociente afín con las fases heredadas. Se acota
la posible torsión discreta ordinaria; no se fija cuál de sus clases
representa el cociente en una convención geométrica de cociclos ni
se transporta explícitamente el Yukawa de la fila II.

El [Yukawa del triplete natural](MIXED-SIX-GEPNER-TRIPLET-YUKAWA.md)
involucra los tres modos \(1/6,1/3,1/2\) y no coincide con el de la
fila I. La diferencia es que el giro de orden tres actúa también
sobre el triplete que no se intercambia. Aquí se conserva esa acción:
en el marco dual es una traslación ligada a las de los otros dos toros,
no un tercer cociente libre elegido de manera independiente.

## 1. Se añaden las graduaciones escalares, no las traslaciones

Hacemos Fourier en los primeros dos tríos como en el
[modelo de Hesse](MIXED-SIX-GEPNER-MIRROR.md). El representante
\(B\) es \(D_1^2 c_3\) con \(c_3\) el ciclo natural del tercer
trío; su conjugado por \(A\) es \(D_2^2 c_3^{-1}\). La simetría
abeliana original de orden nueve es por tanto
\[
 F=\langle f_1,f_2\rangle,\qquad
 f_1=D_1 c_3^{-1},\qquad f_2=D_2 c_3,\qquad A f_1 A^{-1}=f_2.
\]
En particular, \(B=f_1^2\). Denotamos por \(J=J_1+J_2+J_3\)
la fase escalar total (notación aditiva para las \(J_i\)), y
por \(S=\langle J_1,J_2,J_3\rangle=\langle J\rangle\oplus L\)
con \(L=\langle J_3,J_1-J_2\rangle\). El complemento respeta
\(A\); \(F\) conmuta con \(S\). El producto \(F\times S\) es
directo: las fases de \(F\) no pueden ser escalares no triviales
en los primeros tríos, y sólo \(F\) actúa con \(c_3\).

En un fondo fijo de \(A\), la misma suma de Fourier por
holonomías de \(L\) del
[recociente de la fila I](MIXED-SIX-GEPNER-HESSE-PARENT.md)
se puede hacer para **cada** fondo de \(F\): los campos tienen
holonomías planas independientes de \(F\) y \(L\) en sus sistemas
locales. Cocientar por \(F\) y recocientar por \(\widehat L\)
se puede hacer en cualquier orden con la acción canónica
antes de cambiar de marco. Por tanto
\[
 \mathcal T/((\langle J\rangle\times F)\rtimes A)
       \simeq (\mathcal T/S)/((F\times\widehat L)\rtimes A).
\]
Esto no es \(\mathcal T/\langle S,D_1,D_2,c_3\rangle\).
El padre \(\mathcal T/S\) es un producto de tres toros con
fermiones; en particular, en el punto de Fermat **los tres**
factores usan la red con \(x-y\) escalar módulo tres,
la misma que el tercer factor en el
[cálculo de Narain](MIXED-SIX-GEPNER-QUANTUM-NARAIN.md).
Para el recociente por simetrías cuánticas, véanse
[Giaccari y Volpato](https://arxiv.org/abs/2210.10034).

## 2. Qué hacen las simetrías en cada toro

En el toro padre de Fermat, \(D_i\) fija el fermión libre:
los vectores estrechos \(x=J_i,y=0\) y \(x=0,y=J_i\) tienen
tres componentes iguales y la fase \(D_i\) suma cero.
También fija \(G^\pm\), por lo que fija la pareja de
corrientes \(K,K^\dagger\) de coordenada. Análogamente
\(c_3\) fija esos fermiones: permutar cíclicamente los tres
factores iguales tiene signo graduado positivo. Conserva
\(G^\pm\) y las dos corrientes. Una simetría que fija
los generadores libres tiene una fase escalar en cada
sector de momento, de multiplicidad uno como módulo de
las corrientes. El OPE del retículo obliga a que sea un
**carácter de Narain**; no se presupone que sólo mida
momento, pues también puede medir enrollamiento.

Ambos caracteres son no triviales. Para \(D_i\), basta
el vector neutro admisible \(x=y=(1,-1,0)\), al que el
desplazamiento de fase asigna un exponente no cero
\(\pm D\cdot(x+y)\bmod3\). Para \(c_3\), en el Cartan
original anterior a elegir \(K,K^\dagger\) actúa
no trivialmente sobre diferencias de las tres corrientes
de los factores mínimos: éstas sobreviven al escalar
\(J_3\) y no se anulan. Que la acción fije **el Cartan
toroidal** no significa que fije las otras corrientes
de peso uno en el punto mejorado.

Los \(\mathcal Q_i\), caracteres cuánticos de \(J_i\),
conmutan con \(D_i\) y con \(c_3\) en su factor. Son
los mismos giros opuestos en ambas quiralidades que en
el cálculo del tercer toro de la fila I. Después de la
[misma primera dualidad T](MIXED-SIX-GEPNER-GEOMETRIC-DUAL.md)
en los tres toros, su acción de red es geométrica. Podemos
emplear una segunda transformación por toro para convertir
**cualquier** carácter de orden tres que conmute con ese
giro en una traslación geométrica:

* En la base de períodos de la primera T, el giro inverso
  tiene enrollamientos \(Wn\) y momentos \(W^{-{\mathsf T}}m\),
  con \(W=\left(\begin{smallmatrix}0&1\\-1&-1\end{smallmatrix}\right)\).
  Un carácter tiene exponente \(v^{\mathsf T}m+w^{\mathsf T}n\)
  módulo tres. Conmutar exige \(Wv=v\) y \(W^{\mathsf T}w=w\).
  Las dos rectas son \(\langle(1,1)\rangle\) y
  \(\langle(1,-1)\rangle\), respectivamente.
* Si \(v\ne0\), se traslada el campo \(B\) por un entero en
  el toro. En la red, \(m'=m+k\epsilon n\),
  \(\epsilon=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\),
  deja \(v\) fijo y cambia \(w\) a
  \(w-k\epsilon^{\mathsf T}v\). Como
  \(\epsilon^{\mathsf T}v\ne0\) genera toda la recta
  de \(w\), hay un \(k\bmod3\) que la borra.
  El giro permanece geométrico, pues
  \(W^{\mathsf T}\epsilon W=\epsilon\).
* Si \(v=0,w\ne0\), la T en **las dos** direcciones del
  toro intercambia \(m,n\). El nuevo giro, con matriz
  \(W^{-{\mathsf T}}\) en los enrollamientos, es de nuevo
  geométrico, y el carácter es ahora sólo de momento.
  Esta transformación es par en las dos reflexiones
  derechas. Se puede elegir una base orientada de
  períodos para el mismo giro de \(120^\circ\).

Estas transformaciones se eligen iguales en los dos
primeros toros y conmutan con su intercambio. En el
tercero todas conmutan con la inversión. Las correcciones
de los levantamientos lineales por caracteres de red
se eliminan como en la fila I: la conjugación de
\(\mathcal Q_i\) usa la sobreyectividad de \(1-W\) sobre
el toro de caracteres; luego la inversión del tercer
factor se ajusta en el subgrupo fijo por \(W\), de
exponente tres, donde multiplicar por dos es invertible.
Conjugarlas por un carácter no cambia \(D_i\) ni \(c_3\):
los caracteres forman un grupo abeliano. Para estas
operaciones de red, véanse
[Groot Nibbelink y Vaudrevange](https://arxiv.org/abs/1703.05323).

### De Fermat al punto original de la fila II

El argumento usa Fermat para identificar la red y los caracteres,
pero no reemplaza el punto inicial de la fila II por otro modelo.
El intervalo de Hesse de los primeros dos bloques conserva \(F\):
\(D_i\) tiene determinante uno, \(c_3\) sólo actúa en el tercer trío
y ambos parámetros de Hesse siguen iguales. Para el padre con
sólo escalares \(J_i\), se aplica el mismo
[argumento de corrientes](MIXED-SIX-GEPNER-QUANTUM-TRANSPORT.md):
los sectores estrechos \((1,0),(0,1)\) se conservan sin requerir el
cociente adicional por \(D_i\); su descendiente de deformación
es bilineal en las corrientes bosónicas abelianas. Los caracteres
y las matrices de red son discretos en la base trasladada,
y \(A\) sigue intercambiando factores iguales. Por tanto se
mantiene el marco geométrico al recorrer el intervalo desde
Fermat hasta el punto de Fourier \(\lambda=6\) de la fila II
pura. No se afirma que sus operadores torcidos marcados se
transporten como las patas de la fila I.

## 3. El grupo afín y lo que queda por identificar

En un marco con los dos primeros toros iguales,
sean \(p\ne0\) y \(s\ne0\) las traslaciones de \(D_i\)
y \(c_3\); tienen orden tres y las deja fijas el giro
cúbico de su toro. Los generadores de \(F\) trasladan por
\[
                     (p,0,-s),\qquad (0,p,s).
\]
El grupo \(\widehat L\) gira por
\(\operatorname{diag}(\omega^{q_1},\omega^{q_2},\omega^{q_3})\)
con \(\sum q_i=0\bmod3\), y \(A\) intercambia los dos
primeros toros e invierte el tercero. Así se respeta la
relación \(A f_1 A^{-1}=f_2\); no hay cociente por \(s\)
en el tercer toro por separado. \(F\) es libre y fiel:
un elemento no trivial traslada al menos uno de los
dos primeros toros. El cociente geométrico por \(F\)
solo es un toro isógeno, con una red de períodos que
mezcla el tercer toro con el par. Todo el grupo es
\((C_3^4)\rtimes C_2\), de orden 162, con derivadas en
\(SU(3)\); su acción afín completa es fiel.

El levantamiento canónico sobre fermiones se transporta
como en el dual de la fila I: la parte lineal del grupo
es la misma, \(F\) tiene derivada identidad y la fijación
del medio flujo global se comprueba por los cuatro
intercambios de \(A\) y los ciclos cúbicos pares. Las
conjugaciones derechas de la primera T se compensan con
la misma reflexión exterior para conservar la proyección
heterótica. Las T adicionales en un toro tienen paridad
par y no añaden ese signo de espín. Esto no obliga a que
el cambio de base bosónico preserve una convención dada
para el cociclo de los sectores torcidos. Para el grupo
actual puede quedar torsión discreta **ordinaria**. Sobre
\(C_3^4\), \(A\) tiene dos rectas pares y dos impares; la
restricción de las clases es el subespacio invariante
de las formas alternantes, de dimensión dos: sólo
quedan par–par e impar–impar. Los términos mixtos con
\(C_2\) se anulan por órdenes coprimos y
\(H^2(C_2,U(1))=0\). Por tanto el espacio de elecciones
ordinarias es \(C_3^2\). No elegimos una clase por
comparar sólo números de Hodge; se sigue la elección
heredada del recociente, y para describirla por
cociclos geométricos habría que comparar las trazas
con holonomías independientes de \(F\) y \(\widehat L\).

El grupo afín conserva la métrica plana y el campo
\(B\) constante cuando se aumentan las tres áreas
con las dos primeras iguales. Las fases discretas
heredadas no afectan a esa deformación. Se obtiene un
régimen de gran volumen geométrico, aunque aún no se
ha demostrado que los tres estados sin masa marcados
persistan hasta él. La segunda realización pura de
la interacción no demuestra 4D intrínseca. Esto no
clasifica los otros levantamientos de orden seis ni
descarta las construcciones asimétricas que no se
reducen a tres toros de este tipo.

**Comprobación reproducible:**
`PYTHONPATH=tests python -m unittest test_mixed_six_gepner_triplet_affine_dual`.

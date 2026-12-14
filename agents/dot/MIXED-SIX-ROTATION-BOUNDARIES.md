# La rotación extra del hexacódigo no se puede proyectar junto con el giro 6

**Estado.** Isometrías, fases locales a momento cero y datos de
retículo comprobados exactamente en los cuatro testigos del límite
y sus dos giros mixtos. La obstrucción modular vale para levantamientos
ordinarios que conmuten y tengan los órdenes indicados. La
no anulación del factor geométrico usa la descripción de sigma
modelo en el punto separado y radios grandes pero finitos.
No se obtiene aún el Yukawa total.

## 1. La parte de cuatro radios no impide un acoplamiento residual

El [bloque geométrico \(K\)](MIXED-SIX-ROTATION-COMPACT.md)
no aporta **osciladores** al canal. Es otra pregunta si su
función de tres puntos, sin osciladores de \(K\), vale cero.
En la polarización racional equivariante del retículo base,
las dos subredes de enrollamientos de la media vuelta
\(\Theta^3\) (fija y móvil) tienen índice conjunto uno
en los ocho cálculos. Denoto por \(B_{mf}\) el bloque del
dos-forma que empareja enrollamientos móviles con la red fija;
\(2B_{mf}\) es entero e invertible módulo dos.

Se puede fijar un levantamiento geométrico explícito, sin
suponer a priori la etiqueta del vacío. Para cada diferencia
entera \(N=\Theta^*B-B\), sólo importa el bloque cruzado.
Escojo la conexión \(2\pi i\,x_f^t N\,dx_m\), con transición
\(\exp(2\pi i\,\ell_f^tNx_m)\) al trasladar la coordenada fija
por \(\ell_f\) entero. La elección es aditiva en \(N\) y
compatible con cambiar coordenadas por \(\Theta\), porque
esta última preserva ambas subredes. Al componer las
conexiones, las diferencias se cancelan telescópicamente
hasta \((\Theta^k)^*B-B\); para \(k=6\) queda la conexión
trivial. Es un levantamiento geométrico coherente para
las tres patas, sin elegir un carácter de traslación nuevo
en cada una.

En \(C^3\), \(\Theta^3\) fija \(x_f\) y cambia el signo
de \(x_m\), y la diferencia de \(B\) es \(-2B_{fm}\).
Sobre la componente fija \(x_m=w_m/2\), la fase de
una vuelta por \(\ell_f\) es
\(\exp(-2\pi i\,\ell_f^t B_{fm}w_m)\).
De manera equivalente, la clase de momento fijo está
trasladada por la mitad de \(2 B_{fm} w_m\), como en
[Sakamoto, ecuaciones 5.8, 5.31 y 5.39](https://arxiv.org/abs/hep-th/9301054).
Por tanto el momento cero de esta pata selecciona
\(w_m=0\bmod2\): **el punto fijo del origen** en la
dirección que gira. Las otras tres etiquetas están a
momentos semienteros, no son tres vacíos más a momento cero.

En \(K\) ningún vector es fijo por \(C\) mismo; dos
levantamientos de la misma isometría difieren por un carácter
que se puede quitar por conjugación con una fase de toros,
pues \(1-C\) es invertible real. Se puede usar así el
levantamiento geométrico común con centro en el origen.
Para \(C^{-1}\) y \(C^4\) elijo sus etiquetas del origen,
y para \(C^3\) la de momento cero que acabamos de localizar.
Esta triple elección admite el mapa constante en la cubierta:
en el plano de orden tres las primeras dos torsiones son
inversas y la tercera no gira; en el de orden seis las tres
se encuentran en el origen.

En el sigma modelo libre el término de mapa constante
tiene un factor cuántico no nulo para tres vacíos compatibles,
según el cálculo de [Dixon, Friedan, Martinec y Shenker](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).
La fase topológica de una silla constante es un factor
unitario. El origen es el único mapa constante con las
etiquetas elegidas; los demás períodos tienen área positiva y
están suprimidos al aumentar los radios de \(K\) conservando \(C\).
Por dominancia del término constante, el factor compacto
de estas patas es **no nulo para radios suficientemente
grandes y finitos**. No prueba que la pieza asimétrica que
multiplica ese factor sea no nula. Tampoco se requiere
tomar el límite de radios infinitos de la amplitud normalizada.

## 2. El núcleo asimétrico no tiene una red modular independiente

Sea \(T\simeq U(2)^2\) el núcleo de los dos
\(A_2(\pm2)\) [pegados por tercios](MIXED-SIX-ROTATION-HEXACODE.md).
No existe siquiera una red \(\Lambda\) par unimodular
**conmensurable** dentro del espacio racional \(T_{\mathbb Q}\)
que preserve \(C\). Esto es más fuerte que no poder
completar \(T\) conservando sus vectores: se permiten cambiar
los generadores y tanto quitar como añadir cargas racionales.

Sea \(\sigma=C^2|_T\). Tiene orden tres, fija \(P_-\) y
gira \(P_+\) sin puntos fijos. Sobre los enteros 2-ádicos
el proyector \((1+\sigma+\sigma^2)/3\) es entero y
autoadjunto. Si \(\Lambda\) fuese par autodual y estable,
su completación se partiría ortogonalmente en dos redes
autoduales, una en cada plano. Pero en el plano positivo
\[
 q_+(x,y)=(v,v)/2=2(x^2-xy+y^2).
\]
La forma del paréntesis es anisótropa módulo dos:
vale uno para los tres pares no nulos. Factorizar la menor
potencia de dos de \(x,y\) muestra que toda valoración
de un \(q_+\) no nulo es impar. Por tanto si \(q_+\) es
entero 2-ádico, siempre es par; su polarización toma sólo
valores pares en toda la red positiva. Esa red **no puede
ser autodual**, contradicción. El cálculo del factor asimétrico
debe mantener el pegado con las otras corrientes, no sustituirlo
por un toro autónomo con la misma torsión.

## 3. Multiplicar todas las etiquetas sí levanta una nueva rotación

En las 64 palabras binarias del hexacódigo, la multiplicación
simultánea por \(\omega\in\mathbb F_4^\times\) preserva el código.
Hay una realización ortogonal \(\tau\) de esa multiplicación:
trialidad en \(D_0\); una trialidad de diagrama en cada uno
de los tres \(D_i\) permutados por \(C\); rotación de orden
tres en \(A_2(2)_+\) y en \(A_2(-2)_-\). En los \(D_i\)
se transporta la misma trialidad cíclicamente por \(C\).
Las dos rotaciones de \(A_2\) no mueven el pegado ternario,
ya que el discriminante ternario sólo tiene involución.
Así \(\tau\) es integral en \(Q\), no sólo en el subretículo
de seis piezas. Se extiende por la identidad en \(K\).
Verifico \(\tau^3=1\), \([\tau,C]=0\), y que no es potencia
de \(C\). También existe un levantamiento de orden tres sobre
los vértices del toro padre que conmuta con el levantamiento
dado de \(C\) y es trivial en su propia red fija. Se comprueba
para los 16 pares compatibles de giro y desplazamiento,
resolviendo las ecuaciones de caracteres módulo 2 y 3. Esto
no autoriza a orbifoldar simultáneamente las dos operaciones.

## 4. Obstrucción modular mixta, incluso dejando variar el levantamiento

Uso \(R=C^{-1}\) para el cálculo, y elijo \(j=1\) o \(2\)
de modo que \(X=R^2\tau^j\) fije \(D_0\). En cada testigo
esa elección existe. La red fija total de \(X\) es positiva,
de rango ocho. Contiene \(D_0\oplus D_4(3)\) con índice
cuatro; el \(D_4(3)\) es la diagonal modificada de los tres
\(D_i\). Tiene determinante \(81\). Todo el espacio derecho
gira en tres planos de orden tres y quedan 14 direcciones
reales izquierdas giradas.

Considero cualquier par de levantamientos que conmute en
el toro padre y tenga el orden ordinario. La restricción de
la elevación de \(\tau^j\) a \(D_0\) debe coincidir con
la de \(R^{-2}\): su cociente es un carácter invariante
por \(R\) de \(D_0\), y \(1-R\) es unimodular allí
(\(\Phi_6(1)=1\)). Así la fase de \(X\) en \(D_0\) es
trivial. Sea \(F\) su red fija total, y sean los momentos
torcidos \(F^*+\delta\). La prueba de \(T^3\) exige que la
parte cuadrática de los pasos en \(p\in F^*\), aparte
de la constante, sea entera. En este \(F\),
\(3p^2/2\) es entero para todo \(p\in F^*\)
(comprobado en su Gram dual escalado). Por tanto
\(3(\delta,p)\) tiene que ser entero para todo \(p\in F^*\),
o sea \(\lambda=3\delta\in F\). La fase trivial sobre \(D_0\)
da \(\lambda\cdot D_0\equiv0\bmod3\).

Al completar en tres, el índice cuatro de
\(D_0\oplus D_4(3)\) es una unidad, por lo que la
descomposición es ortogonal allí. El determinante de \(D_0\)
es cuatro, también una unidad; de las congruencias anteriores
su componente de \(\lambda\) es múltiplo de tres. La norma
sobre \(D_4(3)\) ya es múltiplo de seis. Se deduce
\(\lambda^2/2\equiv0\bmod3\), así que
\(3\delta^2/2=\lambda^2/6\) no puede cambiar la parte
fraccionaria de \(T^3\).

A la izquierda, 14 giros reales de orden tres aportan
\(3h_L=14/6=7/3\), residuo \(1/3\). A la derecha las
tres parejas de bosones dan \(3h_{R,\mathrm{bos}}=1\).
Para un levantamiento de espín de orden tres, las tres
entradas internas de \(3v_R\) son no nulas módulo tres
y el vector completo pertenece a la red raíz \(D_4\) del
espín derecho. La suma de sus cuadrados es múltiplo de seis
(por paridad y por reducción módulo tres), así que el
término fermiónico \(3v_R^2/2\) es entero. El cruce
\(3w\cdot v_R\) con un peso GSO también lo es.
En consecuencia **queda un residuo \(1/3\) en \(T^3\)**
para \(X\), sin modo de quitarlo con un corrimiento fijo.
La suma de los dos giros no define un cociente ordinario
conjunto de este toro. Esto no es una inconsistencia del
cociente original por \(C\), ni de la otra rotación \(t\)
de la que se partió, ni demuestra una anulación del cúbico.

[Código del factor geométrico](../../src/strings4d/mixed_six_rotation_compact.py) ·
[Código del hexacódigo y del giro mixto](../../src/strings4d/mixed_six_rotation_hexacode.py).

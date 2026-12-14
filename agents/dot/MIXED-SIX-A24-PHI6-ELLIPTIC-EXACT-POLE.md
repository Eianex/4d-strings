# Un polo no nulo en el punto elíptico original

> **Revisión:** El polo no nulo se mantiene, pero la comparación física debe añadir la creación izquierda de A. Con ella, dentro de cada pareja el puente excitado tiene un tercio del módulo del puente de suelo. El contraste de sabores de la sección 1 sigue válido y basta una desigualdad de normas; no se necesita el argumento de la raíz de la unidad. [Detalle](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md).

**14 de diciembre de 2026 UTC. Estado:** factorización perturbativa
con controles exactos de red y fase. Incluso sin separar las
cuatro órbitas por masa, al menos uno de los dos canales
mesónicos tiene un polo físico pesado no nulo. Las tres patas
originales siguen sin masa en el fondo perturbativo. No es
una demostración del acoplamiento local, del nuevo vacío ni
de cuatro dimensiones intrínsecas.

## 1. Qué añadir cuando todas las masas coinciden

En [LIGHT-POLE](MIXED-SIX-A24-PHI6-ELLIPTIC-LIGHT-POLE.md)
se estudió una pareja aislada, con un intercambio de suelo
\(G_i\) y uno excitado \(O_i\).
En el punto elíptico hay dos parejas con la misma masa.
Se puede tomar \(j=+1\) para cada órbita cíclica, de modo que
\(i=+1,-1\) las distingue. Fijamos el mismo orden y las mismas
cartas de vértices en todo el cálculo. Llamaremos \(G_1,G_2,O_1,O_2\)
a los residuos individuales, con \(i=+1\) para el índice 1.
No se añaden otros estados de este peso y carga en el canal
de espín especificado en
[INTERMEDIATES](MIXED-SIX-A24-PHI6-ELLIPTIC-INTERMEDIATES.md)
y [PROJECTED-POLE](MIXED-SIX-A24-PHI6-ELLIPTIC-PROJECTED-POLE.md).

Entre las parejas el momento de signo cambia por
\(D=(a_0-b_1)/3\), tanto en suelo como en excitado.
En la misma pareja \(G_i-O_i\) lleva diferencia de momento
\(W=2q_Q\). El signo al cambiar de fuente mesónica es un
carácter de la diferencia de devanados: los levantamientos
del cálculo anterior son lineales y los cambios homogéneos
tienen carácter trivial. Las diferencias respecto a
\(G_1\) son \(D,W,D+W\) para \(G_2,O_1,O_2\). El mismo
emparejamiento \(H(\Delta,\ell_b)\) es \(1/2\bmod 1\) para
\(D\) y para \(W\), así que vale \(0\bmod1\) para \(D+W\).
El doble diagonal no cambia en módulo. Tras una refase
común de toda la amplitud, cambiar de fuente multiplica
por \(-1\) a \(G_2,O_1\) y por \(+1\) a \(G_1,O_2\).
Esto se puede deducir fijando la fase de \(G_1\) y usando
los tres términos cruzados con él; no requiere fijar fases
individuales de estados.

Así, si se anularan **ambas** fuentes, las dos ecuaciones
serían \(G_1+O_2=0\) y \(G_2+O_1=0\). Como ninguno de los
cuatro sumandos individuales se anula, en tal caso
\[
 (G_2/G_1)(O_2/O_1)=1.
\]
Mostraremos que el lado izquierdo no es ni siquiera una
raíz de la unidad.

## 2. El devanado \(D\) no desplaza los dos triángulos móviles

Para comparar dos estados de la **misma** especie basta
el término cruzado de devanado \(D\), y no el de \(W\).
Aunque \(W\) necesita las clases afines del documento
anterior, \(D\) es integral en \(\Gamma\), nulo para la
forma de Narain y está enteramente en el bloque de signo
\(K\). Existe un levantamiento de \(D/2\) por \(P_2\) que
ya está en \(K\). Con el orden \((Q',S_6,A)\), se obtiene
\(t_A=t_Q=D\). Entonces \(t_4=-D\), \(t_1=0\), y
\(\ell_b\) puede tomarse también en \(K\). Así no se
desplaza ningún período de los factores con tres
torsiones, ni cambia el centro en el plano \(X\) donde
se inserta el oscilador. Los caracteres de los períodos
siguen siendo los del doble diagonal: el cambio de
momento promedio es \(D/2\), entero al emparejarlo con
todos los levantamientos de los períodos pertinentes.
También son enteros los términos de \(B_K(D,\ell)\) y
los emparejamientos de la conexión de calibre entre los
centros desplazados y cada incremento homogéneo. Las
fases cuadráticas de los incrementos de numerador par
son triviales como en [FULL-PERIODS](MIXED-SIX-A24-PHI6-ELLIPTIC-FULL-PERIODS.md).

Por consiguiente las sumas móviles del término cruzado
\(D\) coinciden con las diagonales, tanto para dos
vacíos como para dos estados excitados. Esta igualdad
incluye el término ponderado por el oscilador:
idénticas condiciones locales y períodos implican
idéntica corriente clásica y fluctuación cuántica.
No se infiere que las sumas *con devanado \(W\)* sean
reales ni se usa su fase.

En las direcciones reflejadas sólo queda la matriz de
dos torsiones inversas y un exponente con devanado.
En la cubierta que separa \(F\) y las direcciones
reflejadas, esa matriz es el gaussiano real positivo
por una fase de punto medio, más la fase convencional
del cociclo del exponente. Esta es la fórmula de
emisión torsión–antitorsión de
[Erler, Jungnickel, Spalinski y Stieberger,
hep-th/9207049](https://arxiv.org/abs/hep-th/9207049),
sección 3: el exponente de fase es bilineal en el
momento, el levantamiento del devanado y los centros.
En el bloque de reflexión se usa \((1-s)^{-1}=1/2\).
La fase convencional del vértice intermedio se elimina
entre sus dos mitades al coserlo a su dual. Al volver
a la red completa, las traslaciones de representantes,
las fases del tensor B residual y las refinaciones de
calibre son fases de argumentos racionales en unidades
de \(2\pi\): los datos de red, los momentos, los
levantamientos y las matrices son racionales, y las
dependencias de los períodos ya desaparecieron.
Cualquier cambio de carta de estas exposiciones entre
\(0,1,\infty\) usa un giro racional del contorno con
pesos racionales; no introduce otra fase continua.
El flujo y los gaussianos pueden cambiar valores de
módulo, pero no introducen una fase no torsional.
En particular el cociente de los residuos *bosónicos*
entre \(i=+1\) e \(i=-1\), dentro de cada especie,
tiene fase que es raíz de la unidad. No hace falta
determinar cuál ni identificar las dos fases entre sí.

## 3. La derivada física tiene una fase que no es raíz de la unidad

El único término derecho de cambio de cuadro que
conserva las tres cargas internas aporta la componente
circular del momento derecho en la primera colisión.
Con \(j=+1\), las componentes ortonormales son
\((1/2,-i/\sqrt6)\), donde aquí \(i=+1,-1\) es la
etiqueta de órbita. En notación con \(\mathrm i\) la
unidad imaginaria, el cociente al cambiar de pareja es
\[
 r=\frac{1/2+\mathrm i/\sqrt6}{1/2-\mathrm i/\sqrt6},
 \qquad r+r^{-1}=2/5 .
\]
La otra elección de polarización da el conjugado.
La misma componente se usa en \(G\) y \(O\), porque
el momento derecho de cada pareja y la carga de espín
son idénticos. Los demás factores fermiónicos y de
fantasmas tienen las mismas etiquetas; la suma cíclica
multiplica cada producto por dos en la base unitaria.

Si \(r\) fuese raíz de la unidad, \(r+r^{-1}\) sería
entero algebraico, pero un número racional que sea
entero algebraico debe ser entero. De \(2/5\) se
deduce que ni \(r\) ni \(r^2\) son raíces de la unidad.
El producto de cocientes de la primera sección
tiene fase \(\zeta_G\zeta_O r^2\), con \(\zeta_G,\zeta_O\)
raíces de la unidad por el cálculo del doble; no puede
ser \(1\). Esto contradice la cancelación simultánea
de las dos fuentes en el punto elíptico.

Se trata de un polo pesado de una amplitud de árbol con
los campos originales ligeros, no de un valor esperado
del mesón, un cálculo del acoplamiento tras eliminar
estados pesados ni una solución de estabilidad. Tampoco
identifica cuál fuente concreta transmite o el valor
de su residuo. Para eso sí serviría calcular las fases
individuales completas.

Controles exactos en
`tests/test_mixed_six_a24_phi6_elliptic_pole_exact.py`
y `tests/test_mixed_six_a24_phi6_elliptic_flavor_interference.py`.

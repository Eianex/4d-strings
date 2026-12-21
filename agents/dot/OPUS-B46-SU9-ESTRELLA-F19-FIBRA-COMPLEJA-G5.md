# W18: traslado proyectivo de períodos y una fibra con ramas complejas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
El control de este documento ha sido
[certificado posteriormente](OPUS-B46-SU9-ESTRELLA-F19-SIGNOS-RAMAS-G5.md).
Los cocientes de [la reflexión](OPUS-B46-SU9-ESTRELLA-F19-REFLEXION-G5.md)
se pueden usar en configuraciones realmente no reales,
sin sustituir una fibra por la integral de ramas.
Se mantienen las dos parejas cruzadas y las dos C
axiales de [la contracción conjunta](OPUS-B46-SU9-ESTRELLA-F19-RECINTOS-FACTORIZADOS-G5.md).

## Covarianza proyectiva de los períodos

Sea $P_B(z)=\prod_j(z-b_j)$, $x=f(u)=(A u+B)/(C u+D)$,
$\Delta=AD-BC$ y $V=\left|\prod_j(Cb_j+D)\right|$.
Las ramas que no se envían a infinito permanecen
marcadas individualmente. Se usa

    f(u)−f(b) = Δ(u−b)/[(Cu+D)(Cb+D)]
    d²f(u) = |Δ|² |Cu+D|⁻⁴ d²u.

Un Gram de peso $|P|^{-2λ}$ y grados a lo sumo
$d=12λ-2$ en cada lado se transforma por la matriz
que asigna a $u^k$ el polinomio
$(Au+B)^k(Cu+D)^{d-k}$, aplicando la conjugada
a los grados antiholomorfos. Escala además por
$|\Delta|^{2-24λ}V^{2λ}$. Los dos casos son
$d=4$ para A ($λ=1/2$) y $d=8$ para C ($λ=5/6$).

El núcleo cruzado tiene además $(a-c)^{-1}$.
Ese polo agrega un grado holomorfo permitido a
cada variable (5 y 9), y agrega el factor
$\Delta^{-1}$. Los otros dos grados siguen
siendo 4 y 8. El prefactor completo resulta
$\Delta^{-1}|\Delta|^{-28}V^{8/3}$.
Por tanto se transportan los 2700 momentos
por cuatro matrices polinomiales finitas.
Fubini en la fibra con ramas distintas justifica
el cambio de coordenadas; no se usa un término
de borde de la integral total de ramas.
Esta identidad permite elegir una proyección
con mejor separación de nodos antes de
evaluar los períodos, y transportar después
las matrices, sin volver a estimarlos.

El control numérico usa dos transformaciones
con C no nulo, recalcula en la nueva geometría y
compara también la recurrencia de Cauchy–Gram.
La prueba de la ley es el cambio de variable, no
la concordancia de dos mallas.

Las dos comparaciones no afines dan error relativo
menor que $7.49\cdot10^{-13}$ en la tabla de Cauchy
y menor que $2.28\cdot10^{-15}$ en los Grams.
La recurrencia transportada tiene defecto relativo
menor que $8.64\cdot10^{-16}$. Son comprobaciones
numéricas, no radios de recinto.

Reproducción:
```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_mobius.py
```
## Fijar una fibra no real y usar la conjugación

Para los primeros seis nodos se toman partes
reales $(-118,-96,-70,-52,-28,-9)/200$
e imaginarias $(2,9,-6,2,5,-4)/100$.
Los otros seis son sus imágenes $-\bar b$ en
orden inverso. Como no son colineales y tampoco
concíclicos, no son la imagen proyectiva de
doce ramas reales. Para comprobar conciclicidad
bastan las tres parejas reflejadas con
imaginarias distintas: el centro de un círculo
común tendría parte real cero y sus primeras
dos parejas fijan la parte imaginaria; la
tercera no satisface la ecuación del círculo.

En esta fibra $b_j=-\overline b_{11-j}$. La
reflexión ordinaria permite rotar $x=i u$:
los Grams y los dos núcleos transportados a u
son reales. Se multiplica la parte izquierda
que es par al intercambiar los dos cruces por
$1/g$; la derecha se multiplica por
$\exp(iπ/6)$ después de sustituir $x=i u$.
Ambas tienen entonces coeficientes reales.
En la integral vuelven dos factores $1/i$,
uno de cada polo cruzado. Esto da el signo
menos en la contracción real de las matrices
de coeficientes transformadas.

El signo de $J=\exp(-iπ/6)I_6/g$ es el de la
densidad física rotada en esta fibra. En efecto,
$Wg$ es positivo: quitado el producto de módulos,
queda el cubo de cuatro diferencias entre las
dos primeras ramas y las dos últimas. Dos son
conjugadas y las otras dos son reales negativas.
Esto no establece el signo lejos de esta fibra
ni en todos los puntos del locus de reflexión.

En el cálculo derecho las diferencias entre
ramas fijadas y las dinámicas entre ordinarios
se construyen con **la misma** geometría: no se
puede retener la cabecera de productos de la
curva uniforme al cambiar las ramas. Las
potencias de los 492 perfiles C se reconstruyen
en los nodos complejos. En el izquierdo se
mantienen las simetrías axiales pero no la
conjugación sola; por eso se usa la malla
completa al formar el tensor complejo.

La prueba de no conciclicidad da residuo
exacto $1523/4375$ en la ecuación del tercer
par, tras ajustar las dos primeras parejas.
En el bloque derecho se conservan las
3 110 400 hojas y 492 máscaras. Los 135
nodos de Fourier dan las 164 025 bolas del
numerador derecho, con radio por componente
menor que $7.70\cdot10^{-29}$. Todas admiten
exactamente la fase corregida. En el
izquierdo, la malla numérica completa
reproduce dos controles fuera de malla
con errores relativos menores que
$1.49\cdot 10^{-14}$.

Tres cuadraturas de los períodos ordinarios,
la última con otra proyección de las ramas,
dan la misma **estimación, aún no recinto**:

    I₆ ≈ 0.0715651808 − 3.5862878614 i
    J  ≈ −3.9183312533 × 10⁻⁶.

El resto imaginario en J es menor que
$7.4\cdot10^{-16}$ en las tres mallas. Es una
indicación de signo opuesto a la fibra
uniforme real, no una prueba del signo.
El signo debe certificarse con **los dos**
tensores y la tabla de Cauchy en bolas, antes
de descartar la positividad de la densidad.
Como control separado, la entrada (0,0;0,0)
de Cauchy tiene parte imaginaria cerca de
$-6.4628484697128834\cdot10^{16}$ con radio
0.402 en la evaluación directa Arb.

La segunda configuración que ofrece el
programa (`--interleaved`) usa los mismos
doce puntos **con distinto etiquetado**.
Los núcleos no cambian porque sólo dependen
de $P_B$, pero ambos bloques sí. Para leer
el signo de $J$ en esa configuración,
el signo de $Wg$ es el de
$(b_0-b_{11})(b_1-b_{10})$; ya no es
positivo. No se puede comparar la fase de
los dos etiquetados ignorando ese producto.

### Reproducción del control numérico

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts
cd agents/dot/scripts
g++ -O3 -std=c++17 -ffp-contract=off opus_b46_su9_neutral_g5_right_profiles.cpp \
    -lquadmath -o /tmp/w18-profiles
python opus_b46_su9_neutral_g5_complex_fibre.py right /tmp/w18-probe --engine /tmp/w18-profiles
python opus_b46_su9_neutral_g5_complex_fibre.py left /tmp/w18-probe
python opus_b46_su9_neutral_g5_complex_fibre.py kernels /tmp/w18-probe
python opus_b46_su9_neutral_g5_complex_fibre.py combine /tmp/w18-probe
```

Usar rutas absolutas en PYTHONPATH antes
del `cd`, o ejecutar los scripts por su
ruta completa desde la raíz.

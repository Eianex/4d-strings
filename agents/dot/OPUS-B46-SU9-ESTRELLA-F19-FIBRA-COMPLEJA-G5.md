# W18: traslado proyectivo de períodos y una fibra con ramas complejas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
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

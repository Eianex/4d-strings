# W18: núcleo de Cauchy sin corte para ramas complejas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [identidad de borde sin regulador](OPUS-B46-SU9-ESTRELLA-F19-BORDE-CAUCHY-G5.md)
se puede evaluar en configuraciones complejas no colineales. Se
obtiene un límite numérico directo, no una extrapolación de tubos.
Se añaden un control exacto no colineal y cotas de bolas
para la proyección de Cauchy. La [cuadratura completa certificada](OPUS-B46-SU9-ESTRELLA-F19-RECINTO-CAUCHY-G5.md)
se obtiene después para una curva concreta.
Esto evalúa un núcleo universal de dos ordinarios, no el
coeficiente físico W18.

## Banco, fase y resta

Tras girar la carta para que las doce proyecciones sean
distintas, se orienta la poligonal de menor a mayor proyección.
Para una rama a la derecha del segmento $j$, sus logaritmos
en los dos bancos difieren por $2π i$. Se extraen los dos
factores de extremo con la dirección compleja del segmento;
los demás factores lineales tienen parte real positiva
con un signo fijo. En particular, sobre el segmento,

    F_- = μ_j F_+,       U_- = μ_j U_+ + K_j,       |μ_j|=1,
    J = −μ_j K̄_j F_+/(2i).

La primitiva puede anclarse en la última rama: las fórmulas
de Stokes no dependen de su constante. La identidad del salto
elimina su parte no algebraica. En el caso A, se escribe
$J\,dz = E_j(t)\,dt/\sqrt{t(1-t)}$; $E_j$ es analítica
en un entorno del segmento. Se interpola en nodos de
Chebyshev–Lobatto, incluidos los dos extremos. La
transformada interior del modo $T_k$ es el modo $U_{k-1}$
de segunda especie; exteriormente es una potencia de
$2w-1-2\sqrt{w(w-1)}$ con la raíz que se comporta como
$w$ en infinito, multiplicada por el peso de arcoseno.
Estas identidades sustituyen la integral singular por
recurrencias de una variable.

En un quiebro, la proyección del segmento vecino y el
promedio de los dos residuos en la pierna A tienen una
misma parte $t^{-1/2}$ con signos opuestos. La cancelación
es forzosa porque el transformado de área A es acotado
cerca de la rama. Se la comprueba también directamente
con las fases calculadas. Se resta su valor de extremo
antes de multiplicar por $t^{-1/2}$. La diferencia de
primitiva del mismo segmento es $O(\sqrt{t})$ y se
integra con $t=x^2$ antes de multiplicar por el peso.
Así no se restan dos números divergentes numéricamente.
El término restante de Hermite usa los dos bancos y
el peso mixto de exponentes 1/3 y 1/2.

## Controles sin regulador

Las ramas $b_j=(2j-11)/20+i\,(((3j+1)\bmod 7)-3)/125$
tienen extremos reales y usan $0≤j≤11$ (se anula la parte
imaginaria en los dos extremos). A cuadratura refinada:

    B[1,0;0,0] ≈  4.34876117083×10^17 − 1.87276227487×10^15 i,
    B[0,1;0,0] ≈ −2.34510918847×10^17 − 1.87276227487×10^15 i.

La diferencia concuerda con el producto independiente de
Gram a $2.4\cdot10^{-15}$ relativo. Otro orden no equivalente
de las ramas, con otra poligonal, reproduce la primera
entrada a $2.4\cdot10^{-11}$ relativo. Se usa una
cuadratura más fina en esa carta porque varios segmentos
pasan cerca de otras ramas.

En el dodecágono regular, la diferencia del control
$B_{1,0;0,0}-B_{0,1;0,0}$ concuerda con el producto beta
exacto a $2.3\cdot10^{-13}$ absoluto. La entrada central
$B_{3,4;2,4}$ concuerda con
$2.86530158125657388413830763\ldots$ a $6.1\cdot10^{-12}$,
y una entrada prohibida por la rotación es inferior
a $7.8\cdot10^{-12}$ en módulo. La suma de la entrada
$B_{1,0;0,0}$ y su inversa también da cero
a $5.5\cdot10^{-11}$. Estos errores son controles
numéricos, no intervalos certificados de la tabla.

## Qué se ha certificado

Para una elipse de Bernstein de parámetro $ρ$, se obtiene
un mayorante analítico $M$ de $E_j$ a partir de las
distancias a las ramas que no son extremos. Las dos
distancias focales de cada raíz dan una cota por el
carácter 2-Lipschitz de su suma. La cola de interpolación
de grado $N$ tiene error de derivada máximo

    δ_j ≤ 4 M Σ_(k>N) (k²+N²) ρ^(−k).

Esto usa la cota de coeficientes $2Mρ^{-k}$,
el alias de Chebyshev de grado como máximo $N$,
y la derivada de $T_k(2t-1)$ acotada por $2k²$.
La diferencia interpola exactamente el extremo de
cada segmento; el polinomio se evalúa con coeficientes
encerrados por bolas. Para una pierna en otro segmento,
$|z_j(t)-z|$ es al menos la distancia proyectada desde
ese extremo, por lo que su transformada queda
acotada por $πδ_j/\operatorname{Re}(b_{j+1}-b_j)$.
En el mismo segmento se resta el valor de la diferencia
en el polo de valor principal y vale la misma cota.

En la curva compleja concreta, a grado 64, Arb certifica
un error **sólo de proyección** inferior a
$6.94\cdot10^{-35}$ en el transformado A y
$1.04\cdot10^{-22}$ en $B_{1,0;0,0}$ suponiendo exactas
las restantes operaciones. Se certifican los coeficientes
por cuadraturas de los períodos de banco. Falta certificar
la cuadratura final y el resto de la suma en este script; no se atribuyen
esos errores de proyección al resultado numérico completo.

```sh
export PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_boundary.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_projection.py
```

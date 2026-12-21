# W18: tabla de Cauchy con el peso correcto en el nodo

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se evalúan los **1092 momentos de Cauchy** del
[exterior del marginal](OPUS-B46-SU9-ESTRELLA-F19-EXTERIOR-TERNA-G4.md)
en la geometría racional, en una carta que conserva
el nodo en cero. Son valores numéricos con varios
controles independientes; **no** son recintos
individuales. Se certifica por separado la
diferencia que dicta la recurrencia. Aún no se
han interpolado ni contraído los tensores físicos
de las dos burbujas.

## Transporte de la identidad de borde

Sea $P_9$ el polinomio de las nueve ramas ordinarias.
En el semiplano superior, usando los bancos de la
[carta compleja](OPUS-B46-SU9-ESTRELLA-F19-BORDE-COMPLEJO-CAUCHY-G5.md),
las formas de A y C usan

    F_A(t) = t^(-1/2) P₉(t)^(-1/2)
    F_C(t) = t^(-1/2) P₉(t)^(-5/6).

El producto $t^{m+n}F_A F_C$ que entra en la
corrección de Cauchy es $t^{m+n-1}P_9^{-4/3}$.
El jet izquierdo descarta $(m,n)=(0,0)$ para
cualquier par de grados derechos: la aparente
pérdida de un polo en el nodo se debe a ese jet,
no a una corrección impuesta a la cuadratura.
Por tanto se aplica Hermite exacto, en el campo
racional, a $t^{m+n-1}/P_9^{4/3}$. Las dos
piezas del primitivo son $S/P_9^{1/3}$ y el
primitivo de $R/P_9^{1/3}$. **Ninguna** lleva
una potencia singular en cero. Para evaluar
S y R se centran los polinomios antes de pasar
a coma flotante; el cambio reduce el deterioro
numérico de la carta proyectiva.

El corte finito une las diez ramas. Los exponentes
sumados de A, C y la raíz que entra en Hermite son
5, 8 y 3 respectivamente, todos enteros.
Se usan fases distintas por segmento: sobre el
banco superior la fase es la exponencial de
$-i\pi$ por la **suma** de exponentes a su derecha.
Para C se cuenta $1/2$ en cero y $5/6$ en
cada otra rama; para Hermite no se cuenta cero.
En la parametrización $u=s^6/(s^6+(1-s)^6)$,
si los exponentes de los extremos de una forma
son $e_0,e_1$, el jacobiano da factores
$s^{5-6e_0}(1-s)^{5-6e_1}$. Para la pieza
mixta, los $e_i$ son la suma de las potencias
de $P_9^{-1/3}$ y $\overline{F_A}$, y el
diferencial de borde es $d\bar z$.
En A el transformado sigue siendo de peso
arcoseno en todos los segmentos. Por eso se
puede usar la reducción de Chebyshev y la
cancelación del extremo compartido, pero
**no** las potencias de la antigua tabla de
doce ramas.

## Controles en la geometría física de ramas fijadas

Se emplea $(0,3,7,11,19,29,37,43,47,53)/64$,
las nueve posiciones externas del testigo
más el nodo. En la tabla $B[m,n;p,q]$ usamos
$a-c$ en el denominador, no $c-a$. Ejemplos:

| $(m,n;p,q)$ | Parte real aproximada |
|---|---:|
| (1,0;0,0) | 2.87427419753×10¹⁵ |
| (0,1;0,0) | −3.66768347753×10¹⁵ |
| (2,4;1,4) | −8.92316459043×10¹² |
| (4,7;3,6) | −8.00425731671×10¹⁰ |

Los controles en norma de Frobenius dan $1.9\cdot
10^{-12}$ al refinar la malla, $6.4\cdot10^{-12}$
al cambiar de escala, y $8.7\cdot10^{-12}$ al
aplicar $x=y/(1+ty)$ con $t=-0.18$, recomputar
la tabla en las raíces transportadas y reconstruir
sus 1092 valores. En ese último control, el mayor
error relativo **por entrada** es $1.5\cdot10^{-8}$.
Una rotación adicional de la carta da concordancia
a $1.8\cdot10^{-14}$ en norma. No son cotas
uniformes ni recintos de error.

El control proyectivo no usa las recurrencias de
antidiagonales. Después del cambio, la variable
A holomorfa transforma el monomio $x^m$ en
$y^m(1+ty)^{4-m}$; los otros tres grados que
revierten son 7 (C izquierda), 3 (A derecha) y
6 (C derecha). Estas potencias incluyen el
jacobiano y el Cauchy. El factor constante es
$\prod_j |1-tb_j|^{-2(\lambda_{A,j}+\lambda_{C,j})}$.
Se aplica la transformación binomial a los datos
de una cuadratura independiente en esa carta.

La recurrencia de Cauchy se contrasta además
con dos Grams **de Arb**, no con los Grams de
la misma malla. Para éstos, $x=(5/8)/u$ manda
el nodo a infinito, elimina el exponente
especial de entre las nueve ramas y permite
reusar los intervalos reales certificados.
Por ejemplo, la identidad exacta

    B[1,0;0,0] − B[0,1;0,0] = G_A[0,0] G_C[0,0]

tiene recinto **6541957675060281.5463768848661
± 3.12×10⁻¹⁴**. Esto certifica la diferencia,
no da un recinto separado para cada entrada.
La tabla concuerda con la matriz de diferencias
independiente a $8.3\cdot10^{-15}$ en norma.
Una contracción sintética de los cuatro
ordinarios, cuyo numerador cancela el Cauchy
de forma exacta, reproduce el producto de los
cuatro Grams con error relativo $2.7\cdot10^{-14}$.
El control verifica el orden de índices y la
conjugación, no sustituye los tensores físicos.

### Reproducción

```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_outer_cauchy.py --save exterior.npz
```

El archivo opcional lleva la tabla y los dos Grams
numéricos; la entrada $(0,0)$ se deja ausente
(NaN) y el contratador verifica que le corresponde
un cero exacto en L. La siguiente cuenta física
es recuperar L y las dos componentes de R de
cada costura, sometidas a los jets ya probados;
ni el margen de la cuadratura ni la positividad
del Gram aislado excluyen cancelaciones de W18.

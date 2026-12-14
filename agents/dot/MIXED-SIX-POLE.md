# Quitar un sector borra un polo físico del canal mixto

**Estado.** Consecuencia de la factorización a nivel árbol,
condicionada al Yukawa no nulo del candidato sin masa de Leech.
La cinemática de los polos se comprueba exactamente. No es
un cálculo absoluto del acoplamiento ni una selección de dimensión.

## Una prueba operacional de coexistencia

En el [canal sin masa calculado](MIXED-SIX-ROOTLESS-CHARACTERS.md)
las patas $g,g^2$ son fermiones de Weyl y la de $g^3$
es un escalar, con el medio oscilador en el lado izquierdo.
En una base de estados físicos el vértice tiene la forma
$$
Y\,\phi_3\,\psi_1^\alpha\psi_{2\alpha}+\mathrm{h.c.},\qquad Y\ne0.
$$
Los subíndices son las **potencias** de $g$; los órdenes
correspondientes son 6, 3 y 2. La suma de potencias es cero
módulo seis. Esa regla por sí sola permite escribir el término
pero no prueba que exista: para eso se necesitó el correlador.

Consideremos cuatro patas externas, dos de ese vértice y sus
dos conjugadas. Por factorización, la amplitud cerca de
$s=(p_1+p_2)^2=0$ suma un producto de dos amplitudes de tres
patas por cada estado físico sin masa que pueda propagarse.
La carga del estado intermedio, orientado como el par que
lo produce, es la suma de las cargas del par. La conjugación
en un extremo hace que la matriz interna del residuo sea
$Y G^{-1}Y^\dagger$, donde $G$ es el producto interno
positivo de los estados intermedios del mismo tipo y helicidad.
En base ortonormal el coeficiente diagonal es una suma
$\sum_A|Y_A|^2$. Por eso el $Y$ calculado no puede
cancelarse con otra copia física del intercambio. Los
factores cinemáticos de espín se sacan de esta matriz; no
se afirma una positividad de toda la amplitud a momento complejo.
Para la factorización de correladores torcidos véase
[Dixon, Friedan, Martinec y Shenker](https://doi.org/10.1016/0550-3213(87)90676-6).

| Potencias de las dos patas externas | Potencia que propaga | Orden omitido si se corta el intercambio |
|---|---:|---:|
| $1,2$ (dos fermiones) | $3$ | $2$ |
| $1,3$ (fermión y escalar) | $4$ | $3$ |
| $2,3$ (fermión y escalar) | $5$ | $6$ |

En la primera fila hay intercambio escalar, y en las otras dos
intercambio fermiónico. Una orientación opuesta conjuga las
potencias sin cambiar los órdenes. Al conservar cualquiera
de los pares como estados externos libres de interactuar,
se necesita al menos un estado físico del orden restante
para reproducir el polo. En particular no se puede conservar
la pata de orden seis y la de uno de los dos órdenes primos,
eliminar completamente el otro, y dejar intacta esa amplitud.
Un término local sin propagador es regular en $s=0$ y no
lo repara. Es el criterio de un truncamiento del mismo modelo,
no un teorema que obligue a que todo modelo tenga esos estados.

## El residuo no es sólo un producto formal

Con momentos **reales**, tres partículas sin masa que
conservan momento son colineales y el vértice de tres patas
puede parecer cero. Para detectar el polo se continúa la
amplitud y se usan momentos complejos,
$p_i=\lambda_i\tilde\lambda_i^t$ en notación de espinores.
La comprobación exacta toma
$$
\begin{aligned}
(\lambda_1,\lambda_2,\lambda_3,\lambda_4)&=
((1,1),(0,-1),(1,0),(1,0)),\\
(\tilde\lambda_1,\tilde\lambda_2,\tilde\lambda_3,\tilde\lambda_4)&=
((1,0),(1,0),(-1,1),(0,-1)).
\end{aligned}
$$
Los cuatro momentos suman cero. Sólo $P=p_1+p_2$ es nulo
entre los tres canales, con
$\lambda_P=\tilde\lambda_P=(1,0)$.
El factor escalar $\langle12\rangle[34]$ y el
factor fermiónico $\langle1P\rangle[P3]$ valen −1,
hasta las convenciones de signos del propagador.
Así hay un punto del polo donde cada numerador relevante
es no nulo; no se necesita su valor para todo momento.
Véase también la discusión de amplitudes de tres patas y
factorización a momento complejo de
[Britto, Cachazo, Feng y Witten](https://arxiv.org/abs/hep-th/0501052).

Esta es una prueba de consistencia dinámica **dentro** del
candidato, distinta del [pegado de cargas](MIXED-SIX-GLUE-CYCLE.md).
El mecanismo de factorización en sí es general; la
cinemática exhibida usa las cuatro dimensiones del modelo,
no demuestra que sean la única posibilidad.

[Comprobación de cinemática y órdenes](../../tests/test_mixed_six_tree_factorization.py).

# W18: un límite exacto de Cauchy y los dos primeros términos de corte

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Esto se refiere al [núcleo de las seis integraciones ordinarias](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-INTEGRALES-G5.md).
Se obtiene una familia de referencias exactas **sin corte** y, para
ramas reales separadas, se identifican y encierran los dos primeros
términos que hay que sumar a la integral a contorno finito. No se
calcula el coeficiente físico W18 ni una tabla sin corte genérica.

## Referencia exacta por inversión

Escríbase $B_{m,n;p,q}$ para el núcleo con denominador $a-c$,
medida plana $d^2z=(i/2)dz\wedge d\bar z$, y pesos
$|P(a)|^{-1}|P(c)|^{-5/3}$. Las cotas de grados son
$(m,n;p,q)\leq(5,9;4,8)$. Si las doce ramas se conservan
por conjugación e inversión, sin rama cero, entonces
$|z|^{12}|P(1/z)|=|P(z)|$. El cambio
$(a,c)\mapsto(1/a,1/c)$ en la integral absoluta da

    B[m,n;p,q] = −B[5−m,9−n;4−p,8−q].

Esta identidad no se usa a radios finitos. Con
$(p,q)=(2,4)$ y $m+n=7$, la inversión y la
recurrencia de producto de Gram determinan las seis entradas.
En particular

    B[3,4;2,4] = −B[2,5;2,4] = M_A[2,2] M_C[4,4] / 2 > 0.

Equivalentemente el peso de las dos integrales de Gram es
invariante bajo $z\mapsto1/\bar z$; el factor $a/(a-c)$
se convierte en $1-\overline{a/(a-c)}$. Es un valor del núcleo
universal, no el signo de su contracción con los bloques físicos.

* Para las ramas reales $\pm\{1/2,2/3,3/4,4/3,3/2,2\}$,
  la fórmula de períodos da
  $B_{3,4;2,4}=66.37002690109753387833\ \pm 3.33\cdot10^{-21}$
  por Arb. Las otras cuatro entradas se obtienen por la recurrencia.
* Para $P=z^{12}+1$, se obtiene
  $B_{3,4;2,4}=2.86530158125657388413830763\ \pm 4.97\cdot10^{-27}$.
  Con $u=-z^{12}$, $x=(j+1)/12$ e $y=1-\lambda$, la diagonal es

      M[j,j] = (π/12) Γ(x)Γ(y)Γ(1−x−y) / [Γ(1−x)Γ(1−y)Γ(x+y)].

  Es la [beta compleja](https://arxiv.org/abs/2212.09112), ec. (1.7);
  el $1/12$ ya cuenta todas las preimágenes. La rotación anula
  2462 de las 2700 entradas. En las 238 restantes la recurrencia
  deja 51 antidiagonales; la inversión las empareja salvo la central,
  que ya se ha resuelto. Quedan 25 datos no fijados por estas
  identidades. En la antidiagonal central, las tres entradas con
  $m\geq3$ tienen el valor positivo anterior y las otras tres su opuesto.

## Dos términos del error de corte para elipses reales

Se fijan focos más allá de las ramas extremas, en
$\mu\pm\ell$. Es importante no poner los focos en las
ramas extremas: allí la escala normal sería degenerada.
Con $\epsilon_a=1-r_a$, $\epsilon_c=1-r_c$,
$0<\epsilon_c<\epsilon_a$ comparables y $\epsilon=\epsilon_a$,
el semiancho cerca de la rama $b_j$ es
$h_j\epsilon_i+O(\epsilon_i|x-b_j|+\epsilon_i^2)$,
$h_j=\sqrt{\ell^2-(b_j-\mu)^2}$. Póngase

    f_j = b_j^(m+p)/|P′(b_j)|,       g_j = b_j^(n+q)/|P′(b_j)|^(5/3).

Los dos transformados de Cauchy sobre la esfera se definen
con denominador $z-w$ y densidades
$f(z)=z^m\bar z^p|P(z)|^{-1}$ o
$g(z)=z^n\bar z^q|P(z)|^{-5/3}$. Para
$w=b_j+\rho e^{i\theta}$:

    T_A(w) = H_A,j − 2π f_j e^(−iθ) + O(ρ(1+|log ρ|)),
    T_C(w) = H_C,j − 6π g_j e^(−iθ) ρ^(−2/3) + O(ρ^(1/3)).

Para verlo se separa en un disco la potencia radial
$f_j\rho^{-1}$ o $g_j\rho^{-5/3}$. Su promedio angular
contra el núcleo es $-1/(w-b_j)$ dentro de $|z-b_j|<\rho$
y cero fuera. La diferencia de la densidad es $O(1)$
o $O(\rho^{-2/3})$; restar el núcleo en $b_j$ fuera
de $2\rho$ y reescalar dentro de $2\rho$ da los errores
indicados. $H_A,H_C$ son reales en esta carta.

Para calcularlos, se toma la parte real de $T(b_j+i\eta)$
cuando $\eta\downarrow0$. La contribución radial explícita
es imaginaria allí. En la fórmula de borde de tercer tipo
el polo sustraído cancela el término divergente de los
intervalos vecinos; su parte local que queda es la
contribución radial anterior, sin parte real constante.
Por tanto se toman las partes finitas orientadas de los
intervalos. Una integral vecina tiene la forma

    ± [∫₀ᴸ (u(t)−u(0)) t^(−1−λ) dt − u(0) L^(−λ)/λ].

El signo corresponde al lado de la rama y $u(t)$ lleva
el exponente de la rama del otro extremo. Se usa
$t/L=s^d/[s^d+(1-s)^d]$ con $\lambda=(d-1)/d$,
y la diferencia de potencias se factoriza antes de
evaluar. Cada tramo suave se integra con bolas complejas,
incluyendo las pruebas analíticas de sus logaritmos.

Para pasar de $B_\mathrm{corte}$ a $B_\mathrm{total}$, se añaden
las dos franjas excluidas, restando su intersección.
En los discos se pueden enderezar a franjas simétricas
de semiancho $h_j\epsilon_i$. En efecto, incluso usando
valores absolutos, la densidad marginal se acota por
$O(\rho^{-5/3}(1+|\log\rho|))$: las potencias
$\rho^{-1}$ y $\rho^{-5/3}$ tienen potenciales
$O(1+|\log\rho|)$ y $O(\rho^{-2/3})$ respectivamente.
Sobre la franja modificada, el ancho de la modificación
es $O(\epsilon_i|x-b_j|+\epsilon_i^2)$, lo que cuesta $O(\epsilon)$.
También cuestan $O(\epsilon)$ las zonas lejos de las ramas.
Los dos términos angulares dominantes se anulan por
simetría. En la intersección, para la misma rama la
parte radial principal de la doble integral es impar
bajo $(a-b_j,c-b_j)\mapsto(b_j-a,b_j-c)$, de modo que
también se anula. Los restos de densidad de una pierna
dan una marginal $O(\rho^{-2/3}(1+|\log\rho|))$ en la
otra y por ello $O(\epsilon)$. En discos disjuntos el
núcleo es acotado y la intersección es
$O(\epsilon^{4/3}(1+|\log\epsilon|))$.

Quedan las integrales de $\rho^{-5/3}$ y $\rho^{-1}$
en las franjas, la primera sobre todo el eje con
error $O(\epsilon)$ y la segunda hasta el borde del
disco. Así, con el signo de $T_C$ invertido por
el orden $a-c$, se obtiene

    B_total = B_corte + C1 ε_c^(1/3) + C2 ε_a log(1/ε_a) + O(ε),
    C1 = 6√π Γ(1/3)/Γ(5/6) · Σ_j H_A,j g_j h_j^(1/3),
    C2 = −4 Σ_j H_C,j f_j h_j.

Para ramas $b_j=(2j-11)/20$ ($0≤j≤11$), focos $\pm4/5$
y $B_{1,0;0,0}$, los coeficientes certificados son
$C_1=1696831518593300335.434906\pm5.67\cdot10^{-7}$
y $C_2=3034021580371337744.93084\pm5.35\cdot10^{-6}$.
La cota $O(\epsilon)$ no tiene aquí una constante certificada,
por lo que una extrapolación genérica no es un recinto.
El método no se extrapola sin prueba a quiebros en cortes complejos.

Reproducción (requiere `python-flint` y NumPy;
`--fft` añade el control numérico frente al valor recíproco):

```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_tail.py --fft
```

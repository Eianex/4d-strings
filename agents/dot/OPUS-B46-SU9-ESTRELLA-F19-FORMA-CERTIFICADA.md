# B46 SU9: valor certificado de las dos formas locales W18

Continuación del [cálculo de períodos](OPUS-B46-SU9-ESTRELLA-F19-PERIODOS-FORMA.md)
y de [la separación de la terna](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md),
#690, pin físico 8a7f6b8. Se encierran los dos integrales de forma
aislados X e Y incluyendo las ramas internas. No es el valor de W18:
quedan la variable normal, la geometría exterior y el promedio angular.

| Integral | Parte real | Parte imaginaria |
|---|---:|---:|
| X | [−588, −572] | [997, 1013] |
| Y | [−285, −269] | [−838, −822] |

Ambos recintos excluyen cero. La certificación usó 34 152
celdas con error analítico incluido; la cota de la cola es
menor que 6.219 por integral. No se combinan X e Y sin
restituir sus factores exteriores y la costura.

## Plegado de las seis cartas

Las permutaciones de $(b_0,b_1,b_2)=(0,1,t)$ actúan por
$t\mapsto (b_k-b_i)/(b_j-b_i)$, y análogamente en $a,c$.
Sea $d=b_j-b_i$. El dominio $|t|\le |1-t|\le 1$ ordena
las tres longitudes del triángulo. Sus seis imágenes cubren
el plano salvo fronteras de medida cero. Al cambiar las tres
coordenadas, la medida con pesos del cálculo anterior se
multiplica por $|d|^5$: los ordinarios aportan $|d|$ y $|d|^3$,
y la variable de forma más su peso, $|d|$.

El polinomio derecho en la carta transformada es $P_e(t,c)/d^3$,
donde $e$ es el signo de la permutación. En $P_e$ sólo cambia
el signo del término proporcional a $s\,t(1-t)$ dentro del
paréntesis; el prefactor $-(1+s)/72$ no cambia. Los factores
izquierdos tras incluir $|d|^5/\overline d^{\,3}$ son

    X: (d²/|d|)(c−b_k),   Y: [d(b_k−b_j)/|d|](c−b_i).

Se suman las seis contribuciones con el mismo $G_C(t)$ y
$G_A(t)$. Para X, permutar $i,j$ a $k$ fijo cancela el término
impar en $e$. Luego por conjugación de $t$ dentro del dominio
fundamental, X pertenece exactamente a $(1-s)\mathbb R$,
$s=i\sqrt3$. Para Y se mantienen las partes par e impar hasta
sumar las mitades conjugadas. Se contrasta el plegado en Arb
con la suma directa en cartas originales en cuatro puntos
(12 imágenes por punto, contando la reflexión).

## Certificado de cuadratura

En la mitad superior del dominio, $t=r e^{i\theta}$, se divide
en $0\le\theta\le \pi/3$ y $\pi/3\le\theta\le\pi/2$.
Se toman dos cartas rectangulares $0\le u,v\le1$ con
$r=r_{\max}u^3$. En la primera $\theta=\pi v/3$ y
$r_{\max}=1/(2\cos\theta)$; en la segunda
$\theta=\pi/2-\pi v/6$ y $r_{\max}=2\sin(\pi v/6)$.
El peso $r^{-5/3}$ cancela $u^5$ en el factor de área.
Para continuar el integrando se usan $t_{\pm}=r e^{\pm i\theta}$
como funciones holomorfas de $u,v$, incluso en los Grams.
La raíz de $(1-t_+)(1-t_-)$ representa $|1-t|$ en el
rectángulo real. Se usa la identidad estable

    D S = t^(1/3) (−f/3−2(t−1)f'),    S=t^(−2/3) f.

En cada celda de semianchos $h_u,h_v$ se verifica que en
los discos complejos de radio doble $\Re t_\pm\le q<1$,
$|\arg t_\pm|<3\pi/4$, $|t_\pm|\ge m>0$ y $\Re r_{\max}>0$.
Las potencias y los períodos no cruzan los cortes. Si una
cota no se verifica, se subdivide la celda.

La cota $M$ de la forma analítica en los discos usa la
integral de Euler, no la evaluación de un intervalo grueso.
Para la función hipergeométrica con $c>b>0$ se usa
$(1-q)^{-a}$; las derivadas usan los parámetros desplazados.
Para Legendre en $1-t_\pm$ se usa
$|1-w+w t_\pm|\ge \cos(3\pi/8)(1-w+w |t_\pm|)$
para $0\le w\le1$. Con el cambio cotangente en el período
real resulta $|F(1-t_\pm)|\le 2(5+\log_+(1/m))$.
Así se mayoran los Grams, los factores lineales y el peso.

Cada disco de radio doble contiene la elipse de Bernstein
de parámetro $\rho=2+\sqrt3$ en la variable reescalada.
Por la [cota de Chebyshev](https://people.maths.ox.ac.uk/~trefethen/trefethen_sample.pdf)
la cola desde grado $2n$ se acota por
$2M\rho^{-2n}/(1-\rho^{-1})$. Gauss–Legendre de $n$
puntos integra exactamente el polinomio de grado menor
que $2n$ y tiene pesos positivos de suma 2.
Los dos errores sucesivos quedan acotados por
$32M h_u h_v\rho^{-2n}/(1-\rho^{-1})$.
Las raíces aisladas, pesos y valores se encierran en Arb.

## Colas omitidas

Se integran $u\ge 2^{-12}$ y, sólo en la segunda carta,
$v\ge2^{-16}$. Para $r\le2^{-15}$ la serie de Gauss de
coeficientes positivos acota períodos y derivadas por
sus valores en $2^{-15}$. De ahí

    |G_00| ≤ 41 r^(−4/3),   |G_10| ≤ 81 r^(−1/3),   |G_11| ≤ 41.

La suma de los módulos de los pesos de las seis cartas,
excepto el factor $(c-b)$, es $\le4.01$ en X e Y.
Ponderada por $|b|$ es $\le4.01r$: para $b=1$ el peso
ya tiene un factor $r$; para $b=t$, lo aporta $|b|$.
El término constante del derecho (sin el prefactor)
es $\le4r$, el lineal es $\le1+r+r^2$.
Ambas densidades plegadas quedan acotadas por
$41r^{-5/3}(5+\log(1/r))$, usando
$G_A\le 8(5+\log(1/r))$ por la integral real de Legendre
y $\Re t\ge0$. Es esencial conservar la anulación anterior
en vez de mayorar el Gram singular sin sus factores.

La omisión radial está en $r<2^{-36}$. La angular está en
dos cuñas de anchura conjunta $\pi/(3\cdot 2^{16})$ y
$r\le2^{-15}$. Integrar la cota con área $r\,dr\,d\theta$
da error total estrictamente menor que 7 para cada integral
compleja. Este error se añade a los recintos de cuadratura.

El script usa python-flint 0.9.0. Los controles cruzados
importan el pin físico como en el cálculo anterior:

    PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests OPENBLAS_NUM_THREADS=1 \
      python agents/dot/scripts/opus_b46_su9_neutral_g5_shape_certificate.py

Los recintos certifican los factores de forma, no un residuo
físico ni la supervivencia del líder al promedio angular.

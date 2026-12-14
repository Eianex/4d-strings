# Cuándo el balance de masa obliga a un ciclo por divisor

Convenciones del repositorio. El modelo es una permutación de 24
bosones transversales con peso crítico izquierdo uno.
Se usa el convenio de [permutation-twist-mechanism.md](permutation-twist-mechanism.md)
para los modos y la energía de vacío.

## Condiciones físicas y resultado aritmético

**`literature` y `formal` (energía).** Si $m_d$ es la multiplicidad
del ciclo de longitud $d$ en un giro de orden $N$, hay
$\sum_{d\mid N}d m_d=24$ hebras. Con el corrimiento normal del
intercepto bosónico, la energía torcida es
$$E_0=-\frac1{24}\sum_{d\mid N}\frac{m_d}{d}.$$
La energía sale de sumar las frecuencias sobre el retículo
fraccionado de cada ciclo. En Lean se usa `cycle_zero_point`.
[Dijkgraaf–Moore–Verlinde–Verlinde](https://arxiv.org/abs/hep-th/9608096).

**`heuristic` (criterio).** Se exige un ciclo de longitud $N$,
al menos una hebra fija y que el primer modo $1/N$ lleve el vacío
al nivel sin masa. Un giro de orden $N$ puede carecer de ciclo
de longitud $N$, así que esta exigencia tiene contenido.
La condición de masa es exactamente
$$\sum_{d\mid N}\frac{N}{d}m_d=24.$$
Para vincularlo con la interacción de los órdenes seis, tres y
dos, se pide que el orden tenga al menos dos primos distintos.
Esto orienta la búsqueda hacia un giro que admita sectores
de órdenes propios coprimos. La existencia de tales grados por
sí sola no comprueba una amplitud física.

**`formal` (clasificación).** Estas condiciones fuerzan
exactamente las tres formas siguientes, sin imponer que $N$ sea
libre de cuadrados ni que las multiplicidades sean iguales.

| Orden | Ciclos | Hebras fijas | $D$ bajo la identificación $D-2=m_1$ |
|---:|---|---:|---:|
| 6 | $1^2 2^2 3^2 6^2$ | 2 | 4 |
| 14 | $1^1 2^1 7^1 14^1$ | 1 | 3 |
| 15 | $1^1 3^1 5^1 15^1$ | 1 | 3 |

El ciclo completo y la hebra fija ocupan al menos $N+1$ hebras,
así que $N\le23$. Los órdenes con dos primos distintos bajo
esa cota son $6,10,12,14,15,18,20,21,22$.
Las dos sumas pesadas dejan las tres filas indicadas.
Para $N=6$, restarlas da $5(m_1-m_6)=m_3-m_2$.
Si $m_1>m_6$, una diferencia mínima de uno obliga a poner al
menos dos hebras fijas, un ciclo completo y cinco ciclos de
longitud tres, que ocupan 23 hebras. Los incrementos permitidos
en esa solución conservan el balance en paquetes de al menos
cinco hebras. Una diferencia mayor rebasa 24 de entrada.
El intercambio $d\mapsto6/d$ descarta análogamente $m_1<m_6$.
Queda $7m_1+5m_2=24$, cuya solución es $m_1=m_2=2$.

Por ejemplo, para $N=12$ los dos extremos aparecen una vez.
Las dos sumas para los demás ciclos implican
$8(m_2+m_6)+7(m_3+m_4)=22$. La única partición de este total
requiere $m_2+m_6=1$ y $m_3+m_4=2$. Su diferencia exigiría
$4(m_2-m_6)+(m_3-m_4)=0$, imposible con esas cotas.
Lean prueba la clasificación en `all_mixed_prime_frames`.

**`formal` (regla de divisores en esta clase).** Las tres
soluciones tienen todos sus divisores y una multiplicidad común
$m=m_1$. La identidad de hebras se reduce a $m\sigma(N)=24$.
El orden seis maximiza $m$, y por tanto $D$ dentro de la
identificación de la tabla, como verifica `maximal_mixed_dimension`.
Para ese orden, la igualdad de las
cuatro multiplicidades sale del balance de masa y hebras.

## Alcance

**`heuristic` (interpretación).** El criterio se refiere a
vacíos de permutación y su primera excitación. Aún hay que
derivar por qué exigir un acoplamiento que seleccione ese tipo
de orden y por qué las hebras fijas cuentan las direcciones
físicas no compactas. En la construcción de Leech, el plano
no compacto puede inclinarse dentro de un espacio fijo mayor.
Para extender la conclusión hay que controlar proyección,
amplitudes, cargas y el levantamiento de Lorentz de cada modelo.

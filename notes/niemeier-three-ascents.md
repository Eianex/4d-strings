# En el plano diagonal se cancela el cúbico con los tres ascensos

**Estado.** Proyección y soporte comprobados con aritmética exacta
(`numerical`). El signo relativo se deduce de la localidad de los
vértices de red y de sus corrientes de raíz (`literature` y deducción).
Tarea #130. Convenciones de [la red pegada](leech-spacetime-plane.md).

En el [plano diagonal](niemeier-a5d4-yukawa.md) hay un Yukawa que
contiene un estado elevado por el oscilador de energía $1/6$.
Aquí exigimos que las otras dos patas también provengan del
primer oscilador de sus sectores, de energías $1/3$ y $1/2$.
Cada sector tiene doce estados de este tipo después de proyectar.
Solo doce triples cumplen la conservación de momento. Cada
triple tiene dos contribuciones de signos opuestos. El
subtensor con los tres ascensos es cero en el punto estudiado.

## Los modos aparecen como sumas de corrientes de raíz

En una copia $A_5$ con ciclo de seis, escribimos $E_{ij}$ para
la corriente de la raíz $e_i-e_j$ en la Cartan donde el
levantamiento actúa por fase. El modo de la Cartan original con
índice de Fourier $s$ se transforma, salvo un factor común, en
$$J_s=\sum_{j=0}^5 E_{j+s,j},$$
con los índices módulo seis. En efecto, conjugar una matriz
diagonal ponderada por raíces sextas con la matriz de Fourier
produce la matriz de desplazamiento de índices por $s$.
El giro de exponente $k$ asigna a $J_s$ la fase de
$ks/6$ vueltas. Las frecuencias más bajas se obtienen
con $s=1$ para $k=1$, con $s=1,4$ para $k=2$ y con
$s=1,3,5$ para $k=3$. En los otros dos $A_5$ los
ciclos de tres dan un modo cada uno para $k=2$.
Las dos reflexiones ortogonales de $D_4$ dan
sendas sumas de corrientes de raíces opuestas en $k=3$.

Para un momento de vacío $w$ y una raíz $\alpha$ de norma
cuadrada dos, la corriente crea el momento $w+\alpha$ y
sube el peso izquierdo en $1+w\cdot\alpha$. El código guarda
los términos que suben exactamente $k/6$. Al añadir una
raíz no cambia la clase de pegado derecha. En un modo dado,
todas las raíces tienen la misma fase bajo el generador,
así que proyectar conserva toda la combinación o la elimina.
El control compara esas combinaciones con el espectro en
la [Cartan doble de fase](niemeier-a5d4-yukawa.md).

| Sector | Vacíos izquierdos de peso mínimo | Estados con ascenso tras proyectar | Número de exponenciales por estado |
|---|---:|---:|---|
| $g$ | 6 | 12 | 12 de un término |
| $g^2$ | 3 | 12 | 6 de un término y 6 de dos |
| $g^3$ | 2 | 12 | 4 de un término y 8 de tres |

Al imponer las dos sumas bosónicas y la suma $H$, los
doce triples admisibles tienen la primera pata en un
ciclo $A_5$ y las otras dos en el otro. En este último
bloque participan $J_4$ y $J_3$. Cada triple tiene
dos caminos en los productos de unidades de matriz.
[Enumeración](../tests/test_niemeier_a5d4_ascents.py).

## El signo relativo se reduce al de las corrientes

Sea $w_2$ el momento de vacío de la segunda pata. Un
término usa raíces $\alpha,\gamma$ en la segunda y la
tercera, con momento $p_2=w_2+\alpha$ en la segunda.
El otro usa $\alpha'=\alpha+\beta$ y
$\gamma'=\gamma-\beta$. La diferencia $\beta$
conserva la fase de gauge porque $\alpha$ y $\alpha'$
son partes del mismo modo de Fourier. Por tanto su
vértice de red es invariante en el orbifold.

Sean $\epsilon(x,y)$ las fases de producto de los
exponenciales en un convenio bimultiplicativo. Para
momentos de red enteros, la localidad da
$\epsilon(x,y)/\epsilon(y,x)=(-1)^{x\cdot y}$.
Usamos esa regla también para mover el vértice
invariante $\beta$ entre las dos patas proyectadas.
No hace falta extender arbitrariamente el cociclo
de las raíces a todos los momentos fraccionarios.
[Localidad y cociclos de red, Harvey–Moore, arXiv:1707.08888, §2](https://arxiv.org/abs/1707.08888).

La identidad de producto en el módulo torcido
permite reemplazar la acción de la raíz $\alpha'$
por dos acciones sucesivas, primero $\alpha$ y
después $\beta$, divididas por $\epsilon(\beta,\alpha)$.
En la tercera pata se hace el mismo reemplazo con
$-\beta$. Así, sin contar las normalizaciones de
las corrientes, el cociente entre los dos términos
de esfera es
$$
\frac{(-1)^{\beta\cdot p_2}\epsilon(\beta,-\beta)}
     {\epsilon(\beta,\alpha)\epsilon(-\beta,\gamma)}.
$$
El numerador resulta de trasladar $\beta$ entre
los exponenciales de la segunda y tercera patas
y usar que el primer exponencial es el mismo.
La bimultiplicatividad permite reescribir el
cociente como
$$
(-1)^{\beta\cdot(p_2+\alpha)}
\frac{\epsilon(\alpha',\gamma')}{\epsilon(\alpha,\gamma)}.
$$
Las dos raíces de ascenso tienen el mismo peso,
así que $\beta\cdot w_2=0$. En los términos
del censo, las dos raíces son ortogonales entre
sí y se obtiene $\beta\cdot p_2=-2$.
El primer factor vale uno. Después de incluir
las normalizaciones de las corrientes, queda
exactamente el signo relativo de los productos
de raíz en la base de unidades de matriz.

Para un extremo fijo, hay dos caminos, uno
con $E_{ij}E_{jk}$ y otro con $E_{jk}E_{ij}$
en la posición correspondiente de los dos
modos de Fourier. Son las dos contribuciones
opuestas del conmutador $[J_4,J_3]=0$.
El cálculo exacto verifica el patrón y el
cociente menos uno para cada uno de los
doce triples. Los términos tienen el mismo módulo:
con momentos totales cero y pesos de las tres
patas fijados, los factores de coordenadas de
esfera no los distinguen. Por tanto se
cancelan al formar los estados de oscilador.
El [Yukawa de rango doce](niemeier-a5d4-yukawa.md)
con solo el ascenso de $1/6$ marcado conserva sus
entradas porque las otras dos patas recorren una
base más grande de estados sin masa.

La cancelación se ha probado para este
levantamiento y este punto de la red. Una
deformación marginal que conserve los giros
permite preguntar si el cero persiste al salir
del punto de corrientes ampliadas.

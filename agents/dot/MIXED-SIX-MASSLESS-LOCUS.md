# Cuánto hay que ajustar para conservar el cúbico 6–3–2 sin masa

**Resultado.** En el modelo quiral de Leech, el presupuesto de orden tres
ofrece seis pares de momentos candidatos para el canal 6–3–2 con pata
neutra de orden dos. Los seis se reparten en dos triángulos. La misma
configuración aparece en las ocho elecciones del desplazamiento quiral.
Conservar uno de esos pares sin masa exige dos condiciones reales sobre
los parámetros continuos que preservan el giro. Los tres cúbicos
previamente verificados corresponden a un triángulo entero: imponer
cuatro condiciones conserva los tres, y conservar dos de ellos basta
para conservar el tercero cerca del punto calculado.

**Alcance.** Censo exacto por código y argumento de masa y continuidad
a nivel árbol. Es local en el espacio de parametrizaciones del toro
anterior al cociente, con la red, el giro y su levantamiento fijos.
No es un conteo de todas las interacciones o de todas las ramas
del espacio de vacíos.

## 1. Los dos presupuestos que no se mueven y el que sí

Llamo $g$ al giro de orden seis, $I$ al espacio real fijo por $g$
y $W_d$ al subespacio de autovalores primitivos de orden $d$.
La firma $(l,r)$ cuenta direcciones de norma positiva y negativa,
respectivamente. Dado un plano negativo $N$ de dimensión seis, la
proyección ortogonal sobre él da el momento derecho $p_R$, cuya norma
física es positiva. Para la parametrización mediante la métrica
generalizada invariante véase [Groot Nibbelink y Vaudrevange, §4,
arXiv:1703.05323](https://arxiv.org/abs/1703.05323).

Los cuatro subespacios son mutuamente ortogonales y tienen firmas
$(6,0),(4,2),(8,2),(4,2)$ para $d=1,2,3,6$. Así $I$ siempre es
puramente izquierdo. La pata de orden seis con $p^2=1/3$
sigue aportando $p^2/2=1/6$. La pata neutra de orden dos
con $p=0$ y un semioscilador sigue aportando $1/2$.
Las frecuencias no cambian porque el plano sigue siendo
$g$-invariante. En orden tres, $g^2$ fija $I\oplus W_2$.
Para los candidatos que acoplan con esa pata neutra, la
conservación de momento en $I$ fija la proyección a $-p_1$.
Los dos representantes de cada órbita son
$p_3=-p_1\pm v$, con $v\in W_2$ y $v^2=1/3$.
En el punto de referencia su energía izquierda es
$(1/3+1/3)/2=1/3$. Fuera de él, la norma con signo de la
red es la misma, pero la norma izquierda sube en $p_R^2$.

Más explícitamente, en $W_2$ tomo coordenadas ortonormales
en el espacio positivo de dimensión cuatro y el negativo
de dimensión dos del punto de referencia. El nuevo plano
negativo se escribe $(By,y)$, con $B$ una matriz real $4\times2$
y $C=1-B^{\mathsf T}B>0$. Para un vector previo $(v,0)$,
la proyección derecha tiene norma física
$$p_R^2=(B^{\mathsf T}v)^{\mathsf T} C^{-1}(B^{\mathsf T}v).$$
En efecto, el producto con $(By,y)$ es $v^{\mathsf T}By$ y la
métrica en ese plano es $-C$. La energía derecha sin momento
ya satura la condición de masa nula en orden tres. Por tanto
ese estado sigue sin masa exactamente cuando
$B^{\mathsf T}v=0$. En la región donde eso sucede, la
proyección por $g$ sigue intercambiando los dos momentos; sus
fases discretas y el espectro derecho no cambian al variar $B$.
Fuera de allí ambos representantes ganan masa, con masa al
cuadrado proporcional a $p_R^2$.

Las otras dos rotaciones actúan en espacios complejos de
firmas $(4,1)$ y $(2,1)$. Sus planos derechos son líneas
complejas negativas, de dimensiones reales 8 y 4 como
espacios de parámetros. Junto con las ocho entradas libres
de $B$, son 20 parámetros reales locales antes de dualidades
discretas. Los dos espacios complejos no intervienen en
$B^{\mathsf T}v$.

## 2. Dos triángulos, no seis ajustes independientes

El censo exacto [del sector de orden tres](MIXED-SIX-NEUTRAL.md)
da doce momentos, que se agrupan en seis órbitas de tamaño dos.
Los vectores impares, identificados bajo $v\mapsto -v$, forman
el mismo conjunto de seis rectas en las ocho clases quirales.
La matriz de productos entre representantes, multiplicada
por seis, es diagonal por bloques de tamaño tres. Cada bloque
tiene diagonal 2, productos cruzados de valor absoluto 1 y
rango dos. Es la configuración de las tres rectas de raíces
de tipo $A_2$; aquí no implica que existan nuevos bosones de
gauge. Los dos planos de rango dos son ortogonales y abarcan
las cuatro direcciones positivas de $W_2$.

Si $r$ vectores independientes deben seguir sin masa,
$B^{\mathsf T}$ tiene que anular su espacio generado.
Eso impone $2r$ condiciones lineales reales. En cada triángulo,
el número de rectas anuladas puede ser 0, 1 o 3. No puede ser
2: dos rectas del mismo plano lo generan. Los planos son
independientes, y cualquier par de estas posibilidades se
realiza con matrices arbitrariamente pequeñas. Por tanto:

| Pares candidatos que siguen sin masa | Codimensión real local de la condición |
|---:|---:|
| 0 | 0 |
| 1 | 2 |
| 2, uno de cada triángulo | 4 |
| 3, un triángulo entero | 4 |
| 4, un triángulo y una recta del otro | 6 |
| 6, ambos triángulos | 8 |

El número cuenta pares de momentos, no familias de fermiones. En
un entorno suficientemente pequeño no entran nuevos momentos de
orden tres que satisfagan esos presupuestos. En efecto, la fórmula
de masa acota la norma euclídea $p_L^2+p_R^2$. Esta norma es
uniformemente comparable a la de referencia para deformaciones
pequeñas. Queda así un conjunto finito de la red afín; los
candidatos que no pasan la condición en el punto de referencia
tienen una brecha positiva. No se afirma lo mismo lejos de él.

## 3. Los tres acoplamientos que ya conocemos

El cálculo del [recubrimiento sin raíces](MIXED-SIX-ROOTLESS-YUKAWA.md)
usa los seis momentos de orden tres cuya proyección al bloque
compacto de ese recubrimiento es cero. Como $p_1$ también está
en el bloque puro, esta condición equivale a que la parte impar
$v$ pertenezca a ese bloque. La reconstrucción racional en la
segunda prueba identifica sus tres rectas con **uno de los dos
triángulos enteros**.

Para cada uno de estos canales el tensor de esfera es no nulo
en el punto de referencia. Si se conservan sus estados sin masa,
se pueden prolongar bases locales de las fibras. La continuidad
del tensor en la familia de teorías del toro con el mismo cociente
implica que sigue siendo no nulo suficientemente cerca, sobre
ese lugar geométrico. Esto no requiere que el cálculo por
recubrimiento conserve su forma simple al salir del punto.
No asegura que los canales del otro triángulo sean no nulos, ni
que no haya ceros lejos del punto. Tampoco es la deformación
por el escalar torcido descrita en
[la nota sobre la rama neutra](MIXED-SIX-NEUTRAL-DEFORMATION.md).

Así, el giro preserva el patrón de frecuencias, pero no protege
por sí solo que los tres presupuestos se alcancen simultáneamente
con estas partículas. Falta un principio que seleccione una
subfamilia donde esto sea necesario, en vez de permitido por
el ajuste. Mucho menos se deriva una dimensión externa de aquí.

**Reproducción:** $\mathrm{SymPy}$, aritmética racional sin
tolerancia. Véase
[test_mixed_six_massless_locus.py](../../tests/test_mixed_six_massless_locus.py).

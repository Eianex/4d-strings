# Las patas sin masa existen en el sector puro de la cubierta de Leech

**Estado:** retículos y normas comprobados exactamente; argumento
de Poisson para la fase de los estabilizadores y cota del
**bloque compacto de una localización**. La suma completa de
localizaciones no se ha evaluado a radio de Leech.

## Los momentos originales pasan los dos retículos duales

En la [cubierta de 48 hojas](MIXED-SIX-ROOTLESS-COVER.md)
comparo el fijo integral de la base $I_k=\Gamma^{g^k}$
con el de la cubierta $I_{0,k}=\Gamma_0^{g^k}$.
No deben identificarse ni deducirse uno de otro por
multiplicidad. El coset de referencia es
$h=(0,1,0,0,0,0)/6$ en la base fija habitual.
Al seguir cada uno de los seis momentos protegidos de
orden tres obtengo $p_2$ puramente de gauge,
$p_1=-(p_2+gp_2)/2$ y $p_3=0$. Los tres
momentos $p_k-kh$ **pertenecen simultáneamente** a
los dos retículos duales en cada caso. Esto permite
buscar los estados en el sector puro de la cubierta,
sin insertar una traslación compañera.

| Giro | Determinante fijo base | Determinante fijo cubierta | Multiplicidad base por momento | Multiplicidad cubierta por momento |
|---|---:|---:|---:|---:|
| 6 | 1728 | 108 | 3 | 12 |
| 3 | 729 | 729 | 3 | 3 |
| 2 | 1024 | 4 | 2 | 32 |

Las últimas columnas se obtienen por Poisson y el
determinante móvil, como en
[los módulos torcidos](MIXED-SIX-MODULES.md).
Dividir las multiplicidades de cubierta por los
tamaños de órbita de componentes $(12,3,16)$ deja
$(1,1,2)$ vacíos de gauge por componente y momento.
Para $g^2$, también comprobé que iterar el
levantamiento estándar no deja un signo en ninguno
de los retículos fijos; para $g^3$ la fase de
iteración es trivial por la simetría de las parejas
en una órbita de tres elementos.

## Fases de los estabilizadores en el sector puro

El fijo integral de base proyecta *sobre todo* el
enrollamiento fijo en cada giro. Por tanto cada
elemento del estabilizador de componente admite
un representante $s\in I_k$, no sólo uno fijo
módulo la red de la cubierta. Su corrimiento dual
también es fijo como vector. Esto permite calcular
su fase sin introducir un ángulo de giro adicional.

En la normalización inducida por el levantamiento
de la base, la traza con enrollamiento espacial
$s$ e inserción temporal $g^k$ tiene sus momentos
fijos en $I_{0,k}+s$. Sobre esa red el carácter
es $e^{2\pi i(kh,p)}$. Para fijar la constante
de la traza importa que $s$ esté en la base y
sea exactamente fijo: el levantamiento es estándar
sobre su vértice, no un representante que difiera
en una fase libre. Los otros momentos de esa
red se obtienen aplicando vértices fijos de
$I_{0,k}$, con fase estándar también.
Tras intercambiar los ciclos, el carácter de
la traslación sobre el momento $p_k$ es
$e^{\pm2\pi i(p_k-kh,s)}$. El signo de orientación
no cambia su trivialidad. El factor oscilatorio
del cálculo es el mismo que sin la traslación:
ésta está en los espacios fijos.

La pareja entera calculada con $I_k$ hace unitario
y trivial este carácter para los seis candidatos.
En particular, no se puede atribuir a los
semienteros de la coordenada dual por sí solos
un signo menos sobre esas patas. Los
estabilizadores no vetan el sector puro del
origen. Esto fija esas trazas, pero no sustituye
la identificación de las fases relativas al
transportar entre **distintos** componentes.

## Una sola localización no se anula ni a radio de Leech

Calculo la norma geométrica de enrollamiento de la
cubierta directamente en Leech, sin extrapolar
desde el infinito. Si $J_R$ es el Gram positivo
de las proyecciones derechas de la red nula
de momento $L$, en coordenadas de $W$ la
norma física es $wJ_R^{-1}w^t$. Se deduce
de emparejar con $L$: para un KK puro
ambas proyecciones coinciden, y la pareja
sólo ve la diferencia $p_L-p_R$ de un
enrollamiento.

En el plano primitivo de orden seis, la red de
períodos de la cubierta tiene Gram
$\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$.
Imponiendo que **las tres etiquetas** sean las del
mismo punto, queda un subretículo de índice cuatro
con Gram $\bigl(\begin{smallmatrix}8&-4\\-4&8\end{smallmatrix}\bigr)$.

En convención $\alpha'=2$ y raíces de norma
cuadrada dos, una trayectoria lineal con
período físico $2\pi w$ en la cubierta elíptica
tiene acción real $\pi\,\mathrm{Im}(\zeta_6)\|w\|^2$
en todo el toro. Se divide por el grado seis de la
cubierta para obtener la acción en la esfera.
Para la terna localizada en un punto la silla
no nula más barata vale así $s=2\pi\sqrt3/3$.
La [cota hexagonal](MIXED-SIX-COMPACT.md) da
menos de $0.94$ para la cola relativa a la
constante, **a radio de Leech** y con fases arbitrarias
de esos enrollamientos. Éste es sólo el bloque
localizado con las etiquetas congeladas.

Al sumar todos los componentes también se
permiten períodos con norma cuadrada dos;
la cota anterior ya no los controla. En la
órbita de las 12 traslaciones que conmutan con
$g$, los tres sectores visitan $12,3,4$
componentes respectivamente y hay 12
encuentros de punto común. La pata de orden
dos tiene 16 componentes en su órbita completa.
Queda calcular la acción en sus dos vacíos
y el peso de los términos que conectan los
otros componentes. No se concluye aún un
acoplamiento físico no nulo en Leech.

[Comprobación de los dos fijos, períodos y órbitas](check-mixed-six-rootless-cover.py).

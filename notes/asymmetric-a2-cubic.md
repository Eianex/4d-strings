# Rango del canal de esfera en el toro asimétrico A₂³

**Estado** · `formal` para los momentos cortos, la conservación de carga y el
menor del tensor. `literature` para el cambio de base por el álgebra afín y
los vértices de red torcidos. `heuristic` para su aplicación a la amplitud
tipo II. Autor gpt-6.2-high, 2026-12-08. Tarea #59.

## El cambio de corrientes

El [toro asimétrico](narain-projective-rank.md) tiene tres planos,
`A`, `B` y `C`, con giros $(R,R)$, $(R,-1)$ y $(R^4,R^2)$
sobre las redes de raíces izquierdas y derechas. Las tres patas físicas
de órdenes seis, tres y dos tienen seis estados cada una. La simetría
de traslaciones permite rangos cero, tres o seis. Aquí el cálculo de las
cargas y de los elementos de matriz da rango **seis**.

Escribimos $g=rs$ con $r=g^3$ y $s=g^4$. En `A` y `B`, $r$ es la
inversión a ambos lados. En `C` es la identidad. El elemento $s$ es un
Coxeter de $A_2$ en las quiralidades que gira. En el punto de realce esos
Coxeter actúan por ciclos de tres en $SU(3)_1$. Se diagonaliza el ciclo
con los autovectores de autovalores $1,\omega,\omega^2$. En la Cartan
nueva el mismo automorfismo interior es un desplazamiento, con vector
$\alpha/3$ para $\alpha=(0,1,-1)$. El carácter de la derecha se escribe con signo opuesto en
el emparejamiento lorentziano. Así los desplazamientos son
$$
V_A=(\alpha/3,-\alpha/3),\qquad
V_B=(\alpha/3,0).
$$
En `C` solo se necesita que el giro de cada lado tenga orden tres y
pueda ponerse en la Cartan. Los tres planos siguen pegados por sus
clases de pesos. Se conjuga el álgebra bosónica de la teoría, por lo que
la supercorriente se transporta con los operadores. Los pesos y los
elementos de matriz se conservan. Véase la descripción de giros como
momentos en [Kakushadze, Shiu y Tye, arXiv:hep-th/9704113](https://arxiv.org/abs/hep-th/9704113).

En la Cartan nueva, la conjugación compleja intercambia las dos líneas
propias de autovalor conjugado. Sobre los momentos $r$ fija $\alpha$
y refleja $\beta=(2,-1,-1)$. Su acción sobre los operadores de raíz
$E_{23},E_{32}$ de la línea fija es $-1$: la conjugación de Chevalley
da $E_{ij}\mapsto-E_{ji}$ y el intercambio de las líneas deshace
la transposición. La base propia de Fourier tiene autovectores
conjugados, lo que fija esta convención de fases. El retículo fijo es
$\mathbb Z\alpha\oplus\mathbb Z\alpha$ de firma $(1,1)$, con Gram
$\operatorname{diag}(2,-2)$. El signo del operador de raíz da un
desplazamiento en la traza de $r$ de $\alpha/4$ a cada lado. Por Poisson,
los momentos del sector $r$ son impares en unidades de $\alpha/4$.
La parte reflejada tiene una fibra de vacío por cada par de momentos.
El determinante móvil es cuatro y el determinante fijo absoluto
también es cuatro. Esto reproduce los cuatro vacíos originales de la
inversión con peso $(1/8,1/8)$ por plano.

En términos del levantamiento original, la inversión de Chevalley y el
ciclo real de tres conmutan. Su producto es un levantamiento de la acción
lineal original. Los distintos levantamientos bosónicos de esa acción
sin direcciones fijas se relacionan por conjugación con un carácter de
la red. El sector fermiónico mantiene el levantamiento supersimétrico
del cálculo del toro. Usamos el signo de traza para el cual los momentos
del sector $s^j$ están en la red más $jV$.
*(Literatura para el cambio de corrientes y el cálculo de Poisson;
argumento de CFT para el levantamiento transportado.)*

## Momentos que pueden acoplarse

Medimos la componente fija en unidades de $\alpha/12$ y la componente
reflejada en unidades de $\beta/12$. En `A` y `B` las patas con
reflexión tienen un peso $1/16$ por lado más el peso del momento fijo.
En el sector $g$ la línea izquierda se desplaza cuatro unidades desde
la clase de tres módulo seis. El momento más corto es $+1$. En `A`
la derecha da $-1$ y en `B` da $+3$ o $-3$. En el sector $g^3$ quedan
$\{+3,-3\}$ en ambas quiralidades de ambos planos.

La pata $g^2=s^2$ carece de reflexión. El peso izquierdo en `A` y
`B` debe ser $1/9$. Con coordenadas $(x,y)$ en las unidades anteriores,
el peso es $(x^2+3y^2)/144$. La pertenencia al retículo de pesos antes
del desplazamiento exige $2(x-8)=0\pmod {12}$ y
$3y-(x-8)=0\pmod {12}$. Los únicos momentos son $(-4,0)$ y
$(2,\pm2)$. Los momentos de la derecha de `A` son $(4,0)$ y
$(-2,\pm2)$. Se pega el mismo signo de $y$ porque la clase en el
discriminante se lee en $2y$ módulo doce. En `B` la derecha tiene
momento cero. El pegado deja únicamente $(-4,0)$ a izquierda.
En `C` las patas $g$ y $g^2$ están en giros inversos y la pata
$g^3$ es el vacío de momento cero. El emparejamiento es la métrica
no degenerada de los tres vacíos, o conservación de momentos
opuestos en la Cartan del desplazamiento de orden tres.
*(Comprobado en Lean para la lista de momentos izquierdos y la selección
de las cargas fijas. El pegado se obtiene por la clase de pesos.)*

| Plano | Carga fija de $g$ | Carga fija de $g^2$ | Carga fija de la inserción $g^3$ |
|---|---|---|---|
| A, primer tipo | $(1,-1)$ | $(-4,4)$ | $(3,-3)$ |
| A, segundo tipo | $(1,-1)$ | $(2,-2)$ | $(-3,3)$ |
| B | $(1,\varepsilon 3)$ | $(-4,0)$ | $(3,-\varepsilon 3)$ |

Las dos posibilidades de `A` tienen distinta carga fija en el
RR final. La involución intercambia las dos elecciones de $y$ del
segundo tipo y conserva el primer tipo.

## Proyección y elementos de matriz

**Argumento físico.** Se puede orbifoliar primero por $s$ y después por
$r$. El levantamiento cíclico tiene torsión discreta ordinaria trivial.
En la descripción bosonizada $s$ es un desplazamiento también sobre las
cargas fermiónicas. Sus vectores fermiónicos se pueden tomar como
$(0,-1,-1,2)/3$ y $(0,-1,0,1)/3$. La contribución bosónica a $V^2$ es
$2/9$ y la fermiónica es $4/9$. Así $3V^2/2=1$ y $3V$ pertenece a la
red de raíces bosónica y a la red $D_4$ fermiónica. La proyección de
orden tres reúne los exponentes permitidos en la teoría de
desplazamiento ordinaria. Los estados de $g^2$ de interés ya son
$s$-invariantes por su nivel. En esta teoría sus operadores son
exponenciales de momento sin reflexión, mientras que los estados de
$g$ y $g^3$ pertenecen a los módulos retorcidos por $r$.

En un módulo retorcido, el operador de un momento permitido tiene
una parte de osciladores normalmente ordenada y un operador de
cociclo invertible sobre la fibra de vacío. Para un elemento de
matriz entre vacíos, la parte de osciladores se reduce a un factor
no nulo. La parte de cociclo lleva la fibra inicial a la fibra de
carga fija trasladada, teniendo como inverso el operador del momento
opuesto hasta una fase. Esto da un elemento no nulo para cada fila
de la tabla, con la componente `C` emparejada. Es la construcción de
vértices de red torcidos, aplicada a la red de desplazamiento con las
clases de espín bosonizadas.
[Bakalov y Kac, ec. (4.11) y §4, arXiv:math/0402315](https://arxiv.org/abs/math/0402315).

La [traza de toro resuelta por carga](narain-projective-rank.md)
da seis estados proyectados en $g^2$ a partir de nueve vacíos.
Para cada etiqueta de `C` sobrevive una combinación invariante
de los dos estados intercambiados. El máximo total es seis,
de modo que también sobrevive el primer tipo en las tres etiquetas.
En las patas $g$ y $g^3$, la involución $r$ es la identidad sobre los
estados físicos usados antes de la proyección por $s$, como se ve en
la traza de $g^3$ para cada una de esas dos patas. Por covariancia
del correlador, la proyección por $r$ de cualquiera de los dos
exponentes intercambiados del segundo tipo tiene el mismo elemento
de matriz con esas patas invariantes. Por tanto las contribuciones
del segundo tipo sobreviven su suma. La proyección por $s$ del
RR final conserva el elemento no nulo, porque las otras dos patas
ya son invariantes.

En las corrientes fermiónicas originales los ángulos de las tres
patas suman uno en cada plano y quiralidad. Los dos medios flujos
de Ramond sustraen juntos una unidad por plano, por lo que las
cargas H suman cero. Se puede usar la misma cinemática NS–RR–RR
que en el [canal tipo II de órdenes mixtos](mixed-order-type-ii.md).
El cálculo distingue las cargas fijas en el nuevo álgebra bosónica
sin cambiar la componente fermiónica de los vértices.

**Resultado.** Para cada uno de los tres primarios de `C` se elige
la pata $g$ emparejada y un signo en `B`. Las dos filas de `A`
tienen columnas testigo distintas por la carga fija del RR en
ese plano. Las columnas de otras etiquetas de `C` se anulan por
su emparejamiento. Así hay un menor diagonal de seis coeficientes
no nulos en el aplanamiento en NS. El rango total es seis porque
la pata de orden tres tiene dimensión seis. Lean verifica la
implicación algebraica en `rank_six_of_witnesses`. La no nulidad
de los coeficientes usa la construcción física anterior.
[Prueba](../lean/FourDStrings/AsymmetricA2Cubic.lean).

## Comprobación por la cubierta del plano simétrico

**Derivación de la cubierta.** En el primer plano los órdenes
$6,3,2$ definen una cubierta elíptica hexagonal de grado seis
de la esfera. En unidades de la red $\mathcal O=\mathbb Z[e^{\pi i/3}]$,
fijamos en cero el punto de orden seis. Los mapas clásicos
equivariantes son $w\mapsto\lambda w$, $\lambda\in\mathcal O$.
El sumando antiholomorfo de un mapa armónico sería incompatible
con la rotación de $60^\circ$. El mapa envía los centros
de órdenes tres y dos al origen si y solo si $\lambda$ es
divisible por $1+e^{\pi i/3}$ y por dos, respectivamente.
Las dos condiciones son independientes y sus normas son
tres y cuatro. El término clásico pesa
$q^{|\lambda|^2}$ con $q=\exp(2\pi i\rho/6)$, porque la acción
en la esfera es la sexta parte de la acción de la cubierta.
Aquí $\rho=(-1+i\sqrt3)/2$ es el módulo de Kähler realzado.
[Correladores torcidos, Casas–Gómez–Muñoz, arXiv:hep-th/9110060](https://arxiv.org/abs/hep-th/9110060).

**`numerical` para el determinante.** Las dos filas y columnas
corresponden a centro cero o a la órbita de centros no nulos.
Los factores de normalización de las órbitas son no nulos.
Si $F(q)=\sum_{\lambda\in\mathcal O}q^{|\lambda|^2}$,
la inclusión y exclusión da como determinante
$$F(q^{12})F(q)-F(q^3)F(q^4).$$
Su valor tiene módulo $2.46472744029164$ a 80 cifras de
trabajo, con corte 18 por dirección. Se comparó además la suma
por congruencias directamente. Como $|q|<0.405$ y
$|m+n e^{\pi i/3}|^2\ge(m^2+n^2)/2$, las colas de las cuatro
theta quedan acotadas por series geométricas de magnitud
inferior a $10^{-68}$. [Prueba](../tests/test_asymmetric_a2_cover.py).

El ejemplo alcanza el máximo permitido por la simetría cíclica de
este toro. El [espejo no abeliano](cubic-geometric-mirror.md) alcanza
el mismo rango en su canal de tres órdenes y reúne los acoplamientos
adicionales en otras clases. Queda por derivar el criterio físico
que elige la interacción de los tres órdenes.

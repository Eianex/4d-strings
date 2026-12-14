# Modos fraccionarios de orden seis y cota de ocupación

Estado: `formal` para las contracciones exactas y la aritmética de pesos, con las hipótesis
físicas indicadas por separado. Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).
Se usa $\omega$ para la fase de intercambio de los modos.

## Alcance

**`literature`.** Rausch de Traubenberg y Simon construyen una simetría fraccionaria de orden
$F$ con paso de peso $1/F$, corriente de peso $1+1/F$ y una relación cuyo paso $F$ es una
traslación. En $F=6$ las potencias segunda y tercera del generador tienen orden tres y dos.
El modelo ofrece una manera de estudiar conjuntamente esos sectores sobre la hoja de
mundo. La proyección GSO queda por definir en §5.1.
Referencia: [arXiv:hep-th/9606188v2](https://arxiv.org/abs/hep-th/9606188v2), §§2, 5 y 6.

## Dos modos excluyen la cota separada

**`literature`.** En (4.6) las contracciones diagonales de las dos familias de $F=3$ valen
$-q$ y $q^2$. La extensión que sigue a (4.11) usa la fase $\omega=e^{2\pi i a/F}$
para la familia de $\psi_F^a$. Al dividir el aniquilador por su contracción diagonal
no nula, las relaciones de dos modos distintos $r,s$ de una familia son
$$d_i C_j = \omega C_j d_i+\delta_{ij},\qquad d_i|0\rangle=0.$$
La cota del punto 2 de §4.2 se aplica a creadores intercalados por productos de otros
modos. Para la familia $a=1$, en orden $p=F$ exige $W=0$ con
$W=C_r C_s C_r^{p-1}|0\rangle$.
Referencia: [arXiv:hep-th/9606188v2](https://arxiv.org/abs/hep-th/9606188v2), (3.6), (4.6) y §4.2.

**`formal`.** Al pasar $d_i$ hacia la derecha, eliminar un $C_i$ en la posición $j$
contando desde cero aporta $\omega^j$. La suma sobre todos los caminos de eliminación
calcula $d_r d_s d_r^{p-1}W$ como un múltiplo del vacío. Estos son los resultados:

| Orden $p$ | Relación satisfecha por $\omega$ | Múltiplo del vacío |
|---:|---|---|
| 2 | $\omega=-1$ | $0$ |
| 3 | $\omega^2+\omega+1=0$ | $-1-2\omega$ |
| 6 | $\omega^2-\omega+1=0$ | $6-12\omega$ |

Para orden seis, los 720 caminos tienen las siguientes multiplicidades por exponente
módulo seis: $(120,117,117,120,123,123)$. La relación ciclotómica reduce la suma
a $6-12\omega$. En característica cero, anular esa expresión y el polinomio
ciclotómico implicaría $36=0$. El caso de orden tres análogamente implicaría $3=0$.
Lean comprueba la enumeración y las dos contradicciones en
`six_separated_nonzero` y `three_separated_nonzero` de
[FractionalModes.lean](../lean/FourDStrings/FractionalModes.lean).

**`heuristic` (aplicación de la prueba).** Las relaciones de modos, el vacío no nulo
y la cota separada son incompatibles en $F=6$. También ocurre en el ejemplo explícito
$F=3$ de §4.2. En la familia $a=2$ de $F=6$, el resultado de orden tres se aplica si
se traslada la nilpotencia de §6.1 a la cota **separada** de los modos. El argumento
deja abierta una formulación con la potencia contigua $C_r^p=0$ y un cociente diferente.

## La fórmula de carga central admite orden seis

**`formal` (evaluación de la fórmula publicada).** La expresión de §6.1 para $F$ par
da en orden seis una contribución bosónica $1$, una fermiónica $1/2$ y dos de
$1/6$ y $1/3$. La suma es $c_6=2$ por multiplete. Lean verifica la evaluación en
`six_even_stress_tensor`.

**`heuristic` (deducción algebraica).** Las expresiones publicadas en (5.7) y
§6.1 se pueden escribir juntas como
$$c_F=-\frac{6}{F^2}\sum_{a=1}^{F-1}a(F-a)\cos(2\pi a/F)
     =\frac{3}{F\sin^2(\pi/F)}.$$
Para la primera igualdad se agrupan los términos $a$ y $F-a$ y se usa la suma de
las raíces de unidad. El término central para $F$ par reproduce la contribución
fermiónica. Para la segunda, si $z=e^{2\pi i/F}$, las segundas diferencias del
polinomio $a(F-a)$ dan
$(1-z)^2\sum_{a=1}^{F-1} a(F-a)z^a=2Fz$.
Si $c_F$ es racional, entonces $2\cos(2\pi/F)$ también lo es. Como suma de raíces
de unidad es un entero algebraico, así que debe ser un entero. Para $F\ge2$ los
valores admisibles son $-2,-1,0,1$, que dan respectivamente $F=2,3,4,6$.
La lista del resumen y de §6.1 omite $F=6$. Esta derivación evalúa las fórmulas
impresas y la existencia de un espacio de estados queda sujeta al problema anterior.
Referencia: [arXiv:hep-th/9606188v2](https://arxiv.org/abs/hep-th/9606188v2), (5.7) y §6.1.

## Prueba adicional en una esfera sin marcas

**`heuristic` (prueba de Ward con las hipótesis indicadas).** Para dos primarios de
pesos $h,1-h$, el núcleo plano $C/(z-w)$ de (3.6) tiene variación bajo $L_1$
$$
\left(z^2\partial_z+w^2\partial_w+2hz+2(1-h)w\right)\frac{C}{z-w}
=(2h-1)C.
$$
Para $h=1/6$ y $h=1/3$ los factores son $-2/3$ y $-1/3$.
La identidad de Ward de un vacío conforme ordinario exige que se anulen.
La aritmética está en `six_unequal_pair_residues`. Una mejora $T+\partial J$
cambia $L_0$ por $L_0-J_0$ y conserva $L_{-1}$. Si el mismo operador $Q$ sigue
homogéneo y $Q^6=L_{-1}$, su incremento sigue siendo $1/6$. Por tanto los pares
conservan sus diferencias de peso, como verifica `homogeneous_chain_weight_difference`.
Un estado de salida cargado ofrece otro tipo de correlador. Por ejemplo, una
inserción de peso cero en $x$ permite el factor
$[(x-z)/(x-w)]^{1-2h}$ que compensa la variación antes de $x\to\infty$.
La prueba se limita a interpretar el núcleo plano como correlador de dos puntos de
primarios en la esfera con vacío invariante.
Referencia: [arXiv:hep-th/9606188v2](https://arxiv.org/abs/hep-th/9606188v2), (3.6), (4.5) y (5.5).

## Pregunta abierta

**`conjecture`.** Un cociente con productos trenzados puede preservar el paso de peso
y cambiar el espacio de estados. Para comprobarlo hay que construir el cociente, la
adjunción y las trazas por holonomía. Para conectarlo al objetivo de $D=4$ hace falta
además una proyección física y una derivación dimensional desde esa estructura.

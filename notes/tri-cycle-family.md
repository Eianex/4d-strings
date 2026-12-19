# R2313–R2314 · Tres familias y una interacción de siete campos

**Cálculo entero en R2313. Álgebra simbólica en R2314.** La interpretación
en términos de operadores físicos supone que las traslaciones del toro se
elevan de forma compatible a los sectores de la cuerda. Distinguimos el
espacio de tensores permitidos del tensor concreto seleccionado por la
amplitud.

## 1. Qué grupos actúan sobre las copias

Usamos la [segunda deformación de A29](tri-cycle-vacua.md#5-una-opción-de-grado-siete-sin-ajustar-el-determinante-r2311-y-r2312)
y las filas de la tabla de referencia allí definida. El candidato de grado
siete contiene, en este orden, los campos

$$
Q_{51},\quad U_{60},\quad C_{105},\quad H_{94},\quad V_{90},\quad V_{90},
\quad S_{80}.
$$

Los subíndices indican filas. Aquí $Q,U$ son las dos patas de quark, $H$ el
doblete ligero y $C,V,S$ tres de los singletes con valor de vacío. Los
sectores son $2,2,5,4,4,4,3$. Hay tres copias por pata salvo en $S$, que
tiene una. En cada pata el momento fijo izquierdo agota la energía de
momento izquierda. Las etiquetas son las de helicidad positiva.

Sea $\Gamma$ la red unimodular de firma $(22,6)$, con vectores fila,
matriz de Gram $G$ y giro $A$. El desplazamiento fijo no cambia el
conmutador de traslaciones. Una traslación $\mu$ actúa sobre el estado de
momento $\lambda$ del padre por la fase de ángulo
$\langle\mu,\lambda\rangle=\mu G\lambda^t$ en vueltas. Conmuta con el
giro en el padre si $\mu(1-A)$ está en $\Gamma$. Al dividir por las
traslaciones continuas del plano fijo queda un grupo de componentes con
los factores de torsión de $1-A$. Se ve poniendo esa matriz en forma de
Smith en el toro de caracteres. En las potencias uno, dos y tres los
factores son respectivamente $(3,3),(3,3),(2,2)$. El último par pertenece
al subgrupo generado por el cubo. No añade dos traslaciones de orden dos
al grupo de componentes del giro original.

Para $\mu=r/3$ y $\nu=s/3$ el código usa la forma alternante, con la
orientación fijada por el orden de los operadores,

$$
B_k(r,s)=\frac{r(1-A^k)}{3}\,G\,s^t \pmod 3 .
$$

Es tres veces el conmutador en vueltas. Se obtiene aplicando la fórmula
(4.44) de [Bakalov y Kac](https://arxiv.org/abs/math/0402315) a
$\alpha=\nu(1-A^k)$ y $\beta=\mu(1-A^k)$ en la red par. En el subespacio
móvil el inverso de $1-A^k$ aplicado a $\alpha$ da la proyección móvil
de $\nu$. La parte fija es ortogonal a $\beta$. Invertir el orden cambia
todos los signos a la vez. Usamos el álgebra de modos cero de la red,
sin identificar toda la teoría heterótica con un álgebra quiral.

La cuenta con [la matriz integral](../tests/data/tri_cycle_lattice.json)
da doce caracteres independientes de orden divisor de tres. La forma
$B_1$ tiene rango dos y su núcleo lo generan las diez direcciones fijas
reducidas módulo tres. Para cada $k$ se comprueba $B_k=kB_1$ módulo tres.
También se pueden tomar representantes fijos por $A^3$ reemplazando
$r$ por $-r(1+A^3)$, que es igual a $r$ módulo tres.

En la realización usual de los sectores torcidos, las traslaciones
compatibles con la proyección actúan en cada espacio de carga por un par
de operadores unitarios. Si el conmutador es una raíz cúbica primitiva,
el segundo operador permuta los tres autoespacios del primero. Cada uno
tiene por tanto la misma dimensión. Cuando hay tres copias la
representación es irreducible. Este argumento requiere que ambos
operadores sobrevivan a la proyección. Para las patas de los sectores
dos y cuatro, el conmutador escalar entre el giro y una traslación en el
módulo torcido tiene orden divisor de dos, porque la potencia que define
el sector se realiza por una vuelta de la hoja de mundo. También divide
tres por el orden de la traslación. Es trivial. En el sector cinco basta
que la potencia sea prima con seis. En el sector tres se pueden usar los
representantes fijos por $A^3$ y el desplazamiento fijo. El cambio de
representante al girar es un vector integral fijo por $A^3$, ortogonal al
desplazamiento, y da fase trivial en el momento dual trasladado.

## 2. Qué permite ese par de operadores

Fijemos una raíz cúbica primitiva $\omega$. Tomamos una base $e_j$ con
$j=0,1,2$ y etiquetas cíclicas. El desplazamiento $X$ lleva $e_j$ a
$e_{j+1}$ y el reloj $Z$ lo multiplica por $\omega^j$. Elegimos la
orientación para que $Q,U,C$ se transformen por $X,Z$ y $V,H$ por
$X,Z^{-1}$. Para no fijar fases individuales desconocidas admitimos
cualquiera de los nueve caracteres totales del producto. Esto cubre las
fases escalares si la elevación es compatible con los productos de
sectores y el producto total es ordinario. La carga continua y el sector
total ya se anulan. No se presupone que cualquier elección independiente
de cociclos sea física.

Las dos inserciones de $V$ son el mismo campo. Hay seis monomios
cuadráticos en sus tres componentes. Con las otras cuatro ternas quedan
$6\times3^4=486$ monomios de familia. Cada carga de reloj se presenta el
mismo número de veces, pues se puede variar libremente la componente de
$C$. El desplazamiento simultáneo los agrupa en órbitas de tres, sin
órbitas cortas por esa misma pata. Cada carácter recibe
$486/3/3=54$ tensores. Si además se simetrizan $Q,U$, los nueve productos
se reducen a seis y quedan 36 tensores por carácter.

### Una construcción válida para todas las direcciones no nulas

Para una etiqueta $a=(a_1,a_2)$ escribamos $W_a=X^{a_1}Z^{a_2}$.
Las nueve matrices son ortogonales bajo la traza hermítica y forman una
base de las matrices complejas de tres por tres. El producto bilineal
$Q^tW_a V$ adquiere las fases $\omega^{a_1}$ y $\omega^{a_2}$ bajo reloj y
desplazamiento. Para el carácter deseado $d$, se pueden tomar

$$
(Q^tW_a V)(U^tW_b V)(C^tW_{d-a-b}H) S .
$$

Se restan las etiquetas componente a componente módulo tres. Si $V$ no
es cero, las nueve columnas $W_a V$ generan todo el espacio, pues una
matriz arbitraria puede enviar $V$ a cualquier vector. Elegimos tres
columnas independientes. Si $C$ no es cero, cada uno de los nueve
funcionales $C^tW_c$ es distinto de cero. Se puede escoger $H$ fuera
de la unión finita de sus núcleos. Entonces los nueve productos exteriores
de las tres columnas, con $a,b$ independientes, siguen formando una base
después de multiplicarlos por los correspondientes escalares. Para $a=b$
y una, dos o tres columnas con coeficientes no nulos se obtienen matrices
simétricas de esos rangos.

Por tanto **estas traslaciones por sí solas no fuerzan una masa nula ni
dos masas iguales**. El argumento vale aun si las ecuaciones del vacío
fijan las direcciones de $V,C$. No selecciona el valor de los 54
coeficientes, la dirección física del Higgs ni los términos de la métrica.
La [selección de los otros dos planos](tri-cycle-right.md) es un control
independiente.

## Reproducción

Los [tests](../tests/test_tri_cycle_family.py) reutilizan
[el conmutador de traslaciones](../src/strings4d/mixed_six_translations.py)
y comprueban [los tensores](../src/strings4d/tri_cycle_family.py) en el
anillo definido por $z^2+z+1=0$. También generan cada unidad matricial
salvo fase para $V=C=e_0$ y $H=(1,1,1)$, en los nueve caracteres. La
exportación de la red se explica en [la nota siguiente](tri-cycle-right.md).

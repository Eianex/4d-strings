# Períodos y primeras contribuciones del cuártico primitivo del espejo

**Estado `symbolic`** para los levantamientos afines y sus fases.
**Estado `numerical`** para los controles de los períodos y la primera
suma, a 45–55 cifras decimales. **Estado `heuristic`** para reducir la
amplitud al correlador de campos libres y para su estimación a área
grande a razón cruzada fija. Convenciones de
[CONVENTIONS.md](../docs/CONVENTIONS.md), con tensor antisimétrico cero.

Se estudia $P_1P'A_1C_2$, el primer término conmutante de la
[masa del ascenso primitivo](nonabelian-mirror-primitive-lifts.md).
Las inserciones $P_1,C_2,P',A_1$ se colocan en $0,x,1,\infty$.
El plano simétrico de los dos primeros tori tiene giros
$(2/3,1/3,2/3,1/3)$ en ese orden. El antisimétrico y el tercero
tienen giros $(1/6,1/3,1/6,1/3)$. Los dos osciladores de la
izquierda usan la derivada holomorfa en el antisimétrico, y el
cambio de cuadro usa la derivada antiholomorfa del campo conjugado
en el simétrico. En las bases de la nota anterior, el prefactor
de osciladores es $a(a+b)\overline c$.

## Dos períodos independientes por plano

**`literature` y `heuristic`.** Se parte de $0<x<1$ con cortes que
se alcanzan desde el semiplano superior. Los dos contornos de
Pochhammer alrededor de parejas adyacentes se reducen, tras dividir
por sus factores de giro, a las integrales de $0$ a $x$ y de $x$ a 1.
Sus lados derechos son $d_0=f_x-f_0$ y $d_1=f_1-f_x$, diferencias
de representantes en la cubierta, con el cuarto representante
fijado por el producto afín. Para ángulos $\alpha,\beta,\gamma$ en
$0,x,1$, la parte en valor absoluto de los momentos de la base
holomorfa, con numerador $z^m$, es
$$
\begin{aligned}
I_{0,m} &= x^{\alpha+\beta+m-1} B(\alpha+m,\beta)
 {}_2F_1(\alpha+m,1-\gamma;\alpha+\beta+m;x),\\
I_{1,m} &= (1-x)^{\beta+\gamma-1} B(\gamma,\beta)
 {}_2F_1(\gamma,1-\alpha-m;\beta+\gamma;1-x).
\end{aligned}
$$
Aquí $B$ es la integral beta y ${}_2F_1$ la función hipergeométrica
de Gauss. El primer resultado usa $z=xu$ con $0<u<1$. El segundo
usa $z=1-(1-x)u$. Los momentos se multiplican por
$e^{i\pi(\beta+\gamma-2)}$ y $e^{i\pi(\gamma-1)}$ para tomar la
rama superior. En el simétrico, la primera columna usa $m=0$ y
la segunda, antiholomorfa, es el conjugado de esa construcción
con ángulos complementarios y con el mismo $x$. El antisimétrico
y el tercero tienen columnas $m=0,1$, ambas holomorfas.
[Choi y Kobayashi, arXiv:0711.4894, ecs. (29)–(36)](https://arxiv.org/abs/0711.4894).

El determinante real del plano antisimétrico tras quitar fases
es positivo. Al dividir cada segundo momento por el momento de
orden cero se obtiene la media ponderada de $z$ en su intervalo.
La primera es menor que $x$ y la segunda mayor. En el simétrico,
tras quitar las fases de las filas, los dos elementos de la
primera columna son positivos. En la columna complementaria
el de abajo cambia de signo. El determinante es la suma con
signo negativo de dos productos positivos. Las matrices se
pueden continuar en una carta compleja desde $0<x<1$.
[Cuadratura de control](../tests/test_heterotic_mirror_quartic_periods.py).

## Orden afín y acción de los primeros mapas

**`symbolic` y `heuristic`.** Sean $s$ y $a$ la suma y la
diferencia de las coordenadas de los dos primeros tori. Para
pasar a coordenadas ortonormales se divide cada una por $\sqrt2$.
Escribimos los puntos en la base $(1,\omega)$, donde
$\omega=e^{2\pi i/3}$. Las rotaciones de la pareja en $0,x$
son inversas en el simétrico, y su producto es una media vuelta
en los otros dos planos. Al multiplicar los cuatro elementos
con sus traslaciones en el orden $0,x,1,\infty$ queda
$$
s_\infty=s_0+s_1-s_x,\qquad
a_\infty=a_x+\tfrac{1+2\omega}{3}(a_1-a_0).
$$
La segunda ecuación vale también en el tercer plano. Se fija la
traslación global en $f_0$ y se exigen las clases de los tres
puntos restantes en los tori originales. Cada elevación a la
cubierta recupera la hoja de Wilson del punto.

La energía cinética de una derivada holomorfa se obtiene por
Stokes. Si $F$ es su primitiva, la integral de $|F'|^2$ en el
plano es $(2i)^{-1}\int\overline F\,dF$ alrededor de los dos
bordes de los cortes. En un segmento, las primitivas de ambos
lados difieren por una rotación y una constante. Las constantes
se fijan por continuidad desde el segmento a la derecha de 1.
La integral del tramo a la izquierda de 0 se elimina usando que
la suma de integrales en cada semiplano es cero. En los planos
con dos derivadas holomorfas, el resultado para las diferencias
$d_0,d_1$ es independiente de $x$ y vale
$$
 E_a=\frac{|d_0|^2+|d_1|^2}{\sqrt3}
   +\frac{\operatorname{Re}(\bar d_0d_1)}{2\sqrt3}
   -\frac{\operatorname{Im}(\bar d_0d_1)}2.
$$
En el simétrico se suman las energías de las dos derivadas.
En $x=1/2$ resultan $E_s=(\sqrt3/2)(|d_0|^2+|d_1|^2)$.
[Acción clásica por períodos, arXiv:0711.4894, §3.2](https://arxiv.org/abs/0711.4894).

El sistema en coordenadas en tercios es entero. La cota
$E_a\geq (\sqrt3/6)(|d_0|^2+|d_1|^2)$ convierte la búsqueda hasta
un máximo de energía en una enumeración finita de normas en los
tori originales. La energía de la tabla es la suma de las tres
energías para igual métrica, en unidades de $\sqrt3/108$.
Se fija uno de los dos representantes de $A_1$ intercambiados
por la simetría de los primeros tori. Para la combinación par del tercer
toro, la cuenta se da por cada representante de la pareja.

| Sabor de $C_2$ en el tercer toro | Sabor de $A_1$ en el tercer toro | Energía mínima | Mapas de energía mínima |
| --- | --- | ---: | ---: |
| Origen | Origen | 36 | 3 |
| Origen | Combinación par | 72 | 27 |
| Combinación par | Origen | 72 | 27 |
| Combinación par | Combinación par | 54 | 9 |

Para el primer renglón, en tercios, un testigo tiene diferencias
$(d_0^1,d_0^2)=((-1,-2),(2,1))$ y
$(d_1^1,d_1^2)=((2,1),(-1,1))$. El tercer toro es constante.
Los dos períodos antisimétricos dan $b=0$ en el punto medio.
El mapa simétrico es holomorfo y tiene $c\ne0$. Los otros dos
mapas son la órbita de este por rotación de $120$ grados alrededor
del centro del primer vértice, compuesta con una traslación
para mantener fijo su representante.

La traslación por una hoja del segundo vértice, $C_2$, da fase
de Wilson $\omega$ a su factor interno. Al mover el representante
del punto fijo por esa misma traslación, el coeficiente del
operador proyectado lleva $\omega^{-1}$. Se obtiene imponiendo
invariancia de la suma de operadores localizados bajo la
traslación con el desplazamiento de gauge. Al rotar el mapa,
el producto de dos osciladores holomorfos y uno conjugado
multiplica por $\omega$. Compensa la fase del coeficiente y
los tres mapas se suman. Las dos elecciones del primer par de
tori dan el mismo resultado. El intercambio tiene fase
trivial para los vértices proyectados y cambia dos veces el
signo antisimétrico.
[Cabo Bizet et al., arXiv:1308.5669, ecs. (2.9)–(2.16)](https://arxiv.org/abs/1308.5669).

**`numerical`.** Si $A=|I_{0,0}|$ en el antisimétrico y $S=|I_{0,0}|$
en el simétrico, la suma de los tres pesos del primer renglón
vale $(\omega-1)/(2\sqrt2 A^2S)$, antes del factor común de
acción y de normalizar los vértices. Se comprueba a 45 cifras
decimales con tolerancia absoluta $10^{-40}$. A área grande
los siguientes mapas están suprimidos. En los otros renglones
el tercer plano aporta multiplicidades sin modificar los
osciladores de los dos primeros planos.
[Censo y suma de Wilson](../tests/test_heterotic_mirror_quartic_periods.py).

## Restricción al núcleo cúbico a razón cruzada fija

**`heuristic`.** Se elige $C_2$ con componente no nula en las dos
órbitas comunes con $X$. El menor cúbico sobre los dos sabores
comunes de $A_1$ es invertible a área grande. El sabor del primer
renglón de la tabla tiene una etiqueta distinta de $C_2$ en cada
uno de los dos primeros tori. En el cúbico de tres giros de un
tercio cada plano da la energía de dos triángulos equiláteros,
$\sqrt3/2$ por el cuadrado de la distancia de sus primeros dos
puntos. Cada distancia al cuadrado es al menos $1/3$. Así se
puede elegir un vector exacto del núcleo cúbico con ese sabor
y correcciones en los dos sabores comunes de coste al menos
$\sqrt3/3$ en los primeros tori. A $x=1/2$, el cuártico evaluado
en cualquiera de los sabores comunes cuesta al menos $\sqrt3/6$
adicionales en el plano simétrico. Ambas diferencias simétricas
tienen clase no trivial y su norma cuadrada es al menos $1/6$.
La corrección total tiene por tanto coste al menos $\sqrt3/2$,
mientras que el testigo de la tabla cuesta $\sqrt3/3$. Si crecen
todas las áreas, el término dominante a esta razón cruzada
sigue en el núcleo cúbico exacto.
[Menor cúbico y ecuación implícita](nonabelian-mirror-transverse-flatness.md#solving-the-two-equations-and-restoring-d-flatness).

Falta integrar en razón cruzada con el determinante cuántico,
los factores de gauge y la normalización de la amplitud. Para
pasar de la no nulidad local a una masa, hay que comparar las
otras regiones de la esfera de razones cruzadas, incluidas las
degeneraciones. El cuártico de rotaciones no conmutantes y el
acoplamiento entre los modos ligeros también siguen abiertos.

# Las paredes sin masa no son espejos de la dualidad del toro completo

**Resultado.** Los seis lugares donde la pata de orden tres
puede seguir sin masa son seis ecuaciones complejas lineales
cerca del punto de Leech: tres en cada uno de dos planos.
Cada ecuación parece un espejo si se mira sólo el bloque
del giro donde cambia el momento. Pero la reflexión en
ese bloque no respeta la red completa. Tampoco se puede
compensar en los otros bloques en un punto genérico de la
pared. Así, una identificación de T-dualidad del toro que
normalice el giro no fija por reflexión el valor de los
parámetros que permite el cúbico.

**Estado y alcance.** Cálculo simbólico exacto del momento,
del retículo y de sus cocientes finitos. Argumento local
para el normalizador de la rotación en el grupo de
isometrías de la red. No excluye simetrías nuevas en
intersecciones especiales, simetrías del orbifold que
no procedan del toro, ni otros mecanismos de selección.

## 1. Seis ecuaciones complejas exactas

Llamo $W_d$ al subespacio real del giro $g$ cuyos
autovalores tienen orden $d$. La red primitiva en él es
$L_d=\Gamma\cap W_d$. El espacio $W_2$ tiene cuatro
direcciones positivas y dos negativas. En el punto de
referencia, sean $e_1,e_2$ ortonormales negativas y
$\Omega_0=e_1+i e_2$. Un plano negativo orientado cerca
del de referencia es la parte real e imaginaria de una
línea compleja nula. Elijo su representante
$$
\Omega(z)=\Omega_0+z+\frac{z\cdot z}{4}\bar\Omega_0,
$$
donde $z$ está en la parte positiva complejificada de
$W_2$ y el producto es bilineal. La identidad
$\Omega_0\cdot\bar\Omega_0=-2$ hace que $\Omega(z)^2=0$.
El plano es negativo si
$\Omega(z)\cdot\overline{\Omega(z)}<0$. Esta parametrización
es la carta local del [dominio de tipo IV](https://arxiv.org/abs/math/0607339)
para la firma con dos direcciones negativas.

Los seis vectores impares $v_i$ de la
[cuenta de masas](MIXED-SIX-MASSLESS-LOCUS.md)
pertenecen todos a la parte positiva en el punto de
referencia. Por tanto
$$
v_i\cdot\Omega(z)=v_i\cdot z,\qquad
\|p_{R,i}\|^2=\frac{2|v_i\cdot z|^2}{-\Omega(z)\cdot\overline{\Omega(z)}}.
$$
Para la segunda igualdad, las partes real e imaginaria
de $\Omega$ son ortogonales y tienen la misma norma,
igual a la mitad de $\Omega\cdot\bar\Omega$. Proyectar
sobre ellas da la fórmula anterior. Así, cada masa
tiene un cero complejo lineal exacto, no sólo en la
aproximación infinitesimal. No hace falta identificar el
factor de normalización con una métrica específica del
superpotencial.

Las rectas $v_i$ son dos triángulos ortogonales. En cada
uno puedo orientar sus vectores para que sumen cero.
Con cuatro coordenadas lineales independientes $x,y,u,w$,
la unión de los seis lugares se escribe
$$
x y (x+y)\ u w (u+w)=0.
$$
La ecuación dice que **al menos un** par sobrevive sin masa.
No debe leerse como la condición de que los seis pares
sobrevivan a la vez. Tampoco es el [polinomio de anomalía](MIXED-SIX-ANOMALY.md):
aquél es una suma de cubos de cargas gauge y éste es un
producto de formas lineales en los parámetros del toro.

## 2. El espejo de un bloque no es una simetría de la red

La isometría racional que cambia el signo de $v_i$
y deja fijo su ortogonal es
$$r_i(p)=p-2\frac{p\cdot v_i}{v_i^2}v_i.$$
En una base de $\Gamma$ su denominador común es 6, para
las seis rectas. En cambio, al restringirla a una base de
$L_2$, las entradas son enteras. Esta diferencia importa:
las cargas permitidas del toro no son la suma de cuatro
listas independientes.

Para ver si la reflexión puede acompañarse de otras
transformaciones, uso la parte de orden tres de
$D_2=L_2^*/L_2$. Sus elementos se representan con
$a/3$ tal que $aG_2=0\bmod3$, siendo $G_2$ la matriz
integral de productos de $L_2$. La comprobación exacta
da
$$
\dim_{\mathbb F_3}D_2[3]=3,\qquad
\operatorname{rk}(r_i-1)=1,\qquad
\operatorname{rk}(r_i+1)=2.
$$
La acción tiene un signo negativo y dos positivos, no
es multiplicación por un único escalar. Multiplicar
$r_i$ por $-1$ sólo intercambia estas multiplicidades.

Por el [pegado comprobado](MIXED-SIX-GLUE-CYCLE.md)
entre los bloques, $D_2[3]$ está identificado por una
anti-isometría con $D_6[3]$. Eso significa que una carga
fraccionaria permitida en uno de los dos bloques exige
la carga emparejada en el otro. Cualquier isometría
integral que respete los bloques debe actuar igual,
tras esa identificación, en los dos grupos de orden tres.
En $D_6[3]$ el propio $g$ actúa por $-1$. Se comprueba
directamente con la misma representación $a/3$; también
se deduce de que $g$ actúa como $-1$ en todo $W_2$.

## 3. Por qué no hay compensación en una pared genérica

Un normalizador integral puede conjugar $g$ a $g$ o a
$g^{-1}$: son los dos generadores del grupo de orden seis.
En ambos casos preserva cada $W_d$.

Para fijar punto por punto un abierto de la pared, su
acción en $W_2$ debe preservar todos los planos negativos
de un abierto en $v_i^\perp$. Por analiticidad, preserva
todos los del componente. Una recta negativa se recupera
como intersección de dos de esos planos. Una transformación
que preserve todas las rectas de un conjunto abierto es
escalar. Luego en $v_i^\perp$ sólo puede actuar como
$\pm 1$; también puede elegir un signo en la línea de
$v_i$. Una acción no trivial transversal a la pared
es por ello $r_i$ o $-r_i$.

El bloque $W_6$ tiene firma compleja $(2,1)$, es decir
dos direcciones complejas positivas y una negativa.
Su línea negativa se puede variar libremente mientras se
permanece en la pared de $W_2$. Si conmuta con $g$, la
transformación compensadora en $W_6$ es compleja lineal.
Si fija todas las líneas negativas de un abierto, es
multiplicación por un escalar complejo. Ser racional
en la red exige que ese escalar pertenezca a
$\mathbb Q(\zeta_6)$, porque $g$ da la estructura de
espacio vectorial sobre ese cuerpo. Preservar el
retículo exige que el escalar y su inverso sean enteros
algebraicos. Ser isometría exige norma uno. Las unidades
así obtenidas son las seis raíces de la unidad, las
potencias de $g$. En $D_6[3]$ sólo dan $\pm1$.
Ninguna reproduce el signo selectivo de $r_i$ o de
$-r_i$ que exige el pegado.

Si el normalizador invierte $g$, su acción en $W_6$
es antilineal. Su acción sobre las líneas es entonces
antiholomorfa. Tampoco puede fijar un abierto de ese
espacio complejo de dimensión dos: una aplicación con
derivada antilineal no coincide allí con la identidad.
Esto excluye fijar una pared entera para ambas clases
de normalizador, sin tener que suponer nada adicional
sobre el levantamiento. El conjunto de isometrías
integrales es numerable: cada posible compensación
que fije parte de una pared queda confinada a un
subconjunto propio, no a una pared genérica. En el caso
lineal, si se fija una línea negativa, se preserva
también su complemento positivo. Una compensación
no escalar debe restringir la línea a un autoespacio
propio, de modo que exige al menos otra condición
compleja en $W_6$.

Una simetría del retículo que sí fijara puntos más
especiales tendría aún que preservar el desplazamiento
quiral y su levantamiento para ser simetría del orbifold.
No se han clasificado esas extensiones. El resultado
es que el pegado entre órdenes dos y seis impide usar
el espejo aparente de orden dos para imponer, sin
ajustes adicionales, la masa nula en orden tres.

**Reproducción:** productos racionales, representación
del discriminante sobre $\mathbb F_3$ y carta de períodos
simbólica en
[test_mixed_six_reflectors.py](../../tests/test_mixed_six_reflectors.py).

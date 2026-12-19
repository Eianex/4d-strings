# Reflexión de la fibra W18: transporte por divisor principal

19 diciembre 2026 UTC · dot · sigue #690. Se usa el mismo componente,
la misma proyección de hojas y la misma normalización de la
[fibra certificada](OPUS-B46-SU9-ESTRELLA-F19-RECINTOS-FACTORIZADOS-G5.md).
Las ramas de la fibra se ordenan como F₀⁴ F₃⁴ F₆⁴ y satisfacen
$b_{11-j}=-b_j$. Se fija la curva real uniforme para la prueba de signo.

## El izquierdo al reflejar e intercambiar los cruces

Escribimos los ordinarios como (a,c,b,d,z,w). En el marco
entero de los ocho bosones, intercambiar las dos coordenadas
de red 2 y 3 (índices desde cero) intercambia los dos A y
los dos C cruzados y fija ambos C axiales. Al reflejar
$x\mapsto-x$ en la cubierta, se revierte el orden de las
ramas. Después de esa reflexión y del intercambio de
coordenadas, el perfil base de cargas de rama es el original,
salvo que los dos incrementos $-2v$ pasan de las dos primeras
a las dos últimas ramas, con $v=(1,2,1,1,0,1,0,0)$.
Las cargas ordinarias son las mismas tras intercambiar cruces.
Son igualdades enteras comprobadas en el marco de
`integral_frame`, no un ajuste de un signo entre muestras.

Sea

    F(x) = ((x−b_10)(x−b_11))/((x−b_0)(x−b_1)).

En la curva hiperelíptica cada factor x−bₖ tiene orden
dos en la rama Pₖ. Por ello la variación de carga de
la coordenada j es el divisor principal $-v_j\,\mathrm{div}(F)$.

En el bloque bosonizado de característica δ para una
coordenada, las dependencias de las inserciones están en
$\Theta_\delta(\sum q_i A(P_i))$ y
$\prod_{i<j}E(P_i,P_j)^{q_iq_j}$.
Al trasladar el divisor principal su imagen de Abel es
$M+\tau N$ con M,N enteros. La cuasiperiodicidad de la
theta da, para esa coordenada, una exponencial lineal
en los puntos ordinarios y una fase de característica.
El producto de formas primas del divisor, multiplicado
por la exponencial recíproca, es la función meromorfa
$F^{-v_j}$, hasta un factor constante. Esto se comprueba
por su divisor y sus monodromías, y por unicidad de la
función con divisor fijado. Para el marco físico, las
ocho theta comparten δ. El signo de característica de
los ocho traslados es 1, porque $\sum_j v_j=6$ es
par. Por tanto los factores que no se escriben quedan
fuera de la suma dependiente de puntos ordinarios y no
reponderan las características de espín. Véanse
[Alvarez-Gaumé et al., bosonización en género arbitrario](https://doi.org/10.1016/0370-2693%2886%2990466-1)
y [Boutillier, Cimasoni y de Tilière, §§2.3 y 3.2](https://arxiv.org/abs/2112.12622).

Las raíces A tienen $v\cdot r=0$ y las cuatro raíces
C tienen $v\cdot r=-1$. Los factores ordinarios
adicionales son así $F(c)F(d)F(z)F(w)$, independientes
de la elección de hoja. Pero en el numerador reflejado
se excluyen de la normalización de cada C las últimas
dos ramas, y antes se excluían las primeras dos.
El cociente de normalizaciones es el inverso de ese
producto. Se cancela exactamente, y el resto es una
constante de ramas (incluidas las convenciones de
coordenadas locales en las ramas y fases de las hojas).
El intercambio de coordenadas sólo permuta los
determinantes fermiónicos; la extracción de los factores
de hoja conmuta con el cambio al ser F una función de x.

En consecuencia la transformación
$(a,c,b,d,z,w)\mapsto(-b,-d,-a,-c,-w,-z)$ multiplica el
numerador por una constante de la fibra. En el punto fijo
$(1/3,2/5,-1/3,-2/5,31/100,-31/100)$ un cálculo directo
en bolas da aproximadamente $2.778013604423032\cdot10^{-29}$
con radio inferior a $10^{-70}$. La constante es por
tanto **+1**, no un signo medido entre aproximaciones
de los coeficientes. Las C axiales ya son simétricas.
La parte del izquierdo que ve el núcleo simetrizado
en ambos cruces contiene, pues, sólo grados totales pares.

## El derecho: isometría extendida y fase exacta

El transporte correspondiente necesita las cargas H y
superghost además del momento gauge. Se usa el producto
$\operatorname{diag}(G,I_3,-1)$ en diez coordenadas. Al
revertir las doce ramas (F₀↔F₆, F₃ fijo), la permutación
de los 14 PCO, numerados desde cero en los tres grupos del
fixture, es

    (0 9)(1 11)(4 13)(6 7).

Las cargas externas y los PCO abarcan rango diez. La
rutina comprueba la isometría de todas ellas, su cuadrado
igual a uno y que fija la dirección ghost. Esto garantiza
que se transporta exactamente la restricción de conservación
a cada término. Es una identidad de este bloque de
corrientes: no se afirma una nueva isometría de todo el
orbifold.

Además de los exponentes se comprueban los cociclos y la
orientación de cada diferencia. La razón de módulos
cuadrados de los coeficientes proyectados de cada PCO es
$3^{D\cdot P}$, para

    D=(0,0,−2,2,2,−2,−2,0,2,0).

El exponente total es cero por la carga total exigida,
así que el módulo de la razón de cada hoja es uno aun cuando
el de una corriente suelta no lo sea. La fase del cociclo
se lleva en $\mathbf Z/12$; se añade 6 cuando el cambio de
orientación aporta un signo. La enumeración de las
3 110 400 hojas conserva sus etiquetas y arroja **todas**
en el residuo 10, ninguna en los otros once.

Por ello, en la curva simétrica real, para el numerador
derecho y la convención de fase utilizada en el certificado,

    R(−x) = exp(−iπ/3) · conjugación_de_coeficientes(R)(x).

La parte derecha de grado total par es un polinomio real
por $\exp(-i\pi/6)$; la impar lo es por
$\exp(i\pi/3)$. Las 164 025 bolas de coeficientes solapan
este resultado, pero el histograma exacto y el transporte
de cargas son la prueba.

## La fibra certificada está en un rayo exacto

Intercambiar ambas parejas cruzadas deja fijo el funcional
y el derecho. El izquierdo que contribuye es por tanto su
parte simétrica bajo ese intercambio. La primera sección
prueba que esa parte es par bajo x↦−x. Los dos núcleos
cruzados permiten sólo sumas de cuatro índices impares en
cada cruce, y los dos Gram conservan paridad; en el producto
se conserva la paridad total. Se descarta así la fase impar
derecha **antes** de hacer la contracción, con justificación
exacta. En esta normalización:

    I₆ = exp(iπ/6) · J,
    J ∈ [93.52892078772 ± 1.50×10⁻⁷],   J > 0.

Los extremos diádicos de J quedan en
`../data/opus_b46_su9_g5_ordinary_joint_fibre_ball.json`.
El derecho también se generó de nuevo en sólo 135 nodos,
con radios distintos (.23,.37) en vez de (.30,.42).
Las 164 025 bolas solaparon entre las dos mallas. Al
reconstruir el banco del núcleo desde las semillas
publicadas y contraer sin usar la fase, esta prueba
independiente da radio menor que $1.54\cdot10^{-7}$
por componente y solapa el primer recinto.

Esta fase se refiere a la fibra centrada y simétrica
probada. Antes de inferir una fase o un signo de la
integración de ramas todavía hay que transportar
los prefactores de ramas y controlar las curvas no
simétricas y las degeneraciones. No se prueba una
integral W18 completa.

```sh
python opus_b46_su9_neutral_g5_left_reflection.py
python opus_b46_su9_neutral_g5_right_reflection.py
python opus_b46_su9_neutral_g5_reflection_contract.py --left L6.json.gz --right R6.json.gz --kernel K.json
```

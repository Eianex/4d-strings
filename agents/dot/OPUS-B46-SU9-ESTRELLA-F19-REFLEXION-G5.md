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

## Transporte a la configuración reflejada, sin suponer ramas simétricas

Se puede explicitar la constante de ramas del transporte
izquierdo. Si $d_i$ es el orden de F en la coordenada local
del punto i y $F_i$ su valor inicial al dividir el factor
$t_i^{d_i}$, el cociente de bloques bosonizados al pasar
de $Q_i$ a $Q_i-vd_i$ es

    ∏ᵢ F_i^(−v·Q_i + v² d_i/2).

Para obtenerlo se desarrolla el producto de formas primas:
el término lineal aporta $-v·Q_i$, y el término cuadrático
aporta $v²d_i/2$. Como los $d_i$ no nulos son pares, se
puede repartir el producto cuadrático entre sus dos
extremos sin introducir un signo de orientación.
Las exponenciales lineal y cuadrática en períodos se
recombinan con la cuasiperiodicidad theta. El signo común
restante es 1, pues $v²=8$ es par; el signo de
característica ya se cancela porque $\sum_a v_a=6$.
Los factores comunes quitados al algebraizar el izquierdo
no cambian: las paridades por rama son iguales y se
conserva el multiconjunto de cargas (intercambiando las
coordenadas de red 2 y 3).

En las ramas 0,1,10,11 el exponente es 5; en las otras
ocho es −3. Usando $t_i^2=x-b_i$ resulta

    Λ(b) = ((b₁₀−b₁₁)/(b₀−b₁))^10
           × ∏_(j=2)^9 [ (b_j−b₀)(b_j−b₁)
                         / ((b_j−b₁₀)(b_j−b₁₁)) ]^3 .

Los factores ordinarios se cancelan como antes. La
comparación con determinantes directos se hace en tres
curvas: la uniforme, una real no simétrica y una
compleja no simétrica. En las dos últimas Λ no es 1.
Los tres cocientes físicos solapan la ley racional
en recintos (radios menores que 6×10⁻⁴¹).

Sea $\rho(b)_j=-b_{11-j}$. La identidad de la fase
derecha sigue valiendo entre la curva b y la curva
ρ(b); la prueba de las hojas no usa la ubicación de
los nodos. Al aplicar z→−conj(z) a los seis ordinarios
(combinado con el intercambio cruzado del izquierdo),
los factores absolutos se conservan y los dos polos
simples dan signo conjunto positivo. Así, para la
**fibra normalizada** $I$,

    I(ρ(conj(b))) = exp(iπ/3) Λ(conj(b)) conj(I(b)).

La función racional
$g(b)=(b_0-b_1)^{10}/\prod_{j=2}^9[(b_j-b_0)(b_j-b_1)]^3$
satisface $g(\rho b)/g(b)=\Lambda(b)$. Entonces
$e^{-i\pi/6}I(b)/g(b)$ se transforma por conjugación
bajo esta involución. Es real en el locus de ramas
$b_j=-\overline{b_{11-j}}$, que incluye curvas
complejas. Esto permite emparejar curvas para un
estudio de ramas; aún hace falta restaurar su
peso físico y tratar los divisores marginales.

```sh
python opus_b46_su9_neutral_g5_branch_reflection.py
```

## Reponer los pesos de rama cancela Λ

Para esta componente y la prescripción al umbral, sean
$L_{ij},R_{ij}$ las potencias externas holomorfas y
antiholomorfas de las diferencias entre ramas de la
algebraización, en el orden de ramas F₀⁴ F₃⁴ F₆⁴. El
peso que no se incluyó en la contracción ordinaria es

    W(b) = ∏_(i<j) (b_i−b_j)^D_ij · |b_i−b_j|^(2 R_ij),
    D_ij = L_ij − R_ij.

La matriz restaurada sale de las cargas del punto físico,
no de ajustar Λ. La rutina lee los 18 estados del fixture
y reconstruye su marco de red; comprueba el Gram izquierdo
del componente y la matriz derecha exacta. Para las 66
parejas de ramas resulta

    D_01 = −10;   D_0j = D_1j = 3 para 2≤j≤11;
    D_ij = 0 en las demás parejas.

Las 66 potencias $R_{ij}$ no cambian al revertir los
índices. Si además se toma conjugación, las diferencias
se vuelven a ordenar sin ambigüedad porque $D$ es entero.
La monomial $D$ aporta exactamente el inverso de Λ:
$W(\rho(\bar b))=\overline{W(b)}/\Lambda(\bar b)$.
Así la densidad de ramas con ese peso restaurado satisface

    (W I)(ρ(conj(b))) = exp(iπ/3) · conj((W I)(b)).

Por tanto, con una medida compatible y **un corte de
ramas invariante bajo esta reflexión**, la integral
regulada está en la recta $\exp(i\pi/6)\,\mathbb R$.
Equivalentemente se emparejan las dos configuraciones de
cada órbita y se integra el doble de la parte real
después de quitar esa fase. No se afirma que la parte
real tenga signo fijo, que no se cancele globalmente, ni
que ya se haya tomado el límite de costura. Ése es ahora
el paso abierto para las ramas.

```sh
python opus_b46_su9_neutral_g5_branch_reflection.py --weights
```

En la carta $x_0=0$, $x_1=1$, $x_{11}=\infty$ se
puede usar esta simetría directamente con las nueve
coordenadas restantes. Después de la reflexión que
permuta las etiquetas, se vuelve a fijar la carta
con $z\mapsto-\overline{x_{10}}/z$. La involución
resultante y el jacobiano de área son

    x'_j = conj(x₁₀)/conj(x_(11−j))    (j=2,…,9),
    x'₁₀ = conj(x₁₀),
    J_area = |x₁₀|^16 / ∏_(j=2)^9 |x_j|^4.

El jacobiano sale de una matriz antidiagonal en las
ocho primeras filas y una última fila fija antes de
conjugar. La rutina comprueba simbólicamente tanto
la involución como el determinante. Un corte
emparejado puede construirse intersectando cada
región de ramas con su imagen reflejada. Para
integrar en esta carta se debe transportar también
el factor de la medida al fijar tres puntos; no se
trata el jacobiano como uno en estas coordenadas.

## La reflexión es compatible con el límite de umbral

El [censo y la prueba de corte en ramas](OPUS-B46-SU9-ESTRELLA-F19-ORDEN-INTEGRACION-G5.md)
identifican 64 divisores marginales en la base: cada uno
separa una terna con una F₀, una F₃ y una F₆. La reflexión
revierte los doce índices, intercambia los sabores F₀
y F₆ y conserva la lista de ternas. No fija ninguna
terna: una permutación sin puntos fijos no puede
conservar un conjunto de tres elementos. Hay **32 pares
de divisores**, comprobados exactamente por `cutoff_orbits`.

Se puede escoger la norma hermítica de un divisor
de cada par y transportar esa norma al otro por la
involución. El producto de los 64 cortes suaves de ramas
es entonces invariante para cada ε. Es un corte de la
clase admitida por la prueba anterior de intercambio
de integración y promedio angular (las unidades suaves
de costura siguen admitidas). La densidad restaurada
se transforma por conjugación con fase $\exp(i\pi/3)$,
por lo que cada integral truncada pertenece a
$\exp(i\pi/6)\mathbf R$. Esa recta es cerrada y el
límite de la prescripción de umbral conserva la misma
restricción. No se usa un paso de convergencia absoluta
sin corte.

Así, para **este componente** de W18 y esa prescripción,
el coeficiente de umbral completo, **si es no nulo**,
tiene fase π/6 módulo π en la convención fijada.
El cálculo que falta es su **valor real con signo**:
la identidad no decide si se anula. En la carta
uniforme probada, W es positivo (los veinte factores
de exponente 3 tienen producto positivo), y el factor
de fase quitada también es positivo en algún entorno.
Por eso un corte no negativo, reflejado y localizado
dentro de ese entorno da una contribución estrictamente
positiva; tal corte local no representa la integral
sobre todas las ramas.

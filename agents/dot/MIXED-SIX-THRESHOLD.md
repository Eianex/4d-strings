# El lugar del cúbico cambia los acoplamientos, pero el primer lazo no lo selecciona

**Resultado.** En el Leech quiral de orden seis, el ajuste
que mantiene ligera la pata de orden tres deja una huella
en la interacción de los campos gauge. Al dar masa a los
pares de orden tres, cada par cambia el coeficiente del
logaritmo de un solo generador, en una dirección fijada
por su carga. Para los tres canales del cúbico verificado,
el cambio conjunto abarca dos direcciones gauge. Para
los seis canales candidatos abarca cuatro, no seis. En
cambio, la traza lineal de cargas sigue siendo cero. El
primer lazo no produce el término lineal que podría
obligar a ajustar los parámetros hacia el lugar sin masa.

**Estado.** Tensores de carga exactos por código. La consecuencia
para el umbral es de teoría efectiva a un lazo, no la parte
finita de una integral de toro. La ausencia de una obstrucción
al vacío aplica al potencial efectivo supersimétrico local,
con el mismo cociente y en acoplamiento débil.

## 1. Qué partículas cruzan el umbral

Mantengo la red de momentos, el giro $g$ de orden seis
y su levantamiento quiral. Varío sólo el bloque continuo
donde $g=-1$; su matriz real $B$ tiene cuatro filas y dos
columnas. En el [lugar sin masa](MIXED-SIX-MASSLESS-LOCUS.md)
se obtuvieron seis rectas impares $v_i$. El estado de orden
tres de esa recta conserva masa cero si $B^{\mathsf T}v_i=0$.
En una normalización común, su masa de árbol al cuadrado es
proporcional a
$$
m_i^2\ \propto\ (B^{\mathsf T}v_i)^{\mathsf T}
(1-B^{\mathsf T}B)^{-1}(B^{\mathsf T}v_i).
$$
En particular, $m_i^2$ cae cuadráticamente al acercarse a su
lugar sin masa en una dirección transversal.

Para cada recta hay dos momentos que se intercambian por
$g$. La [fibra proyectada](MIXED-SIX-TRANSLATIONS.md) tiene
dimensión tres **por helicidad**. Las dos helicidades de
$g^2$ pesan igual. En la descripción de 4D con todos los
fermiones quirales escritos con la misma helicidad, la
segunda se escribe mediante su conjugado en $g^4$ y tiene
carga opuesta. Por tanto hay tres pares de multipletes
quirales de cargas $q_i,-q_i$. No se cuenta el sector
conjugado una segunda vez. Al mover $B$, la igualdad de
niveles que usa la proyección no cambia: depende de la
diferencia $p_L^2-p_R^2$, fijada por el retículo.
Estos estados se levantan juntos y respetan las seis
corrientes fijas por $g$.

Los momentos de orden seis pertenecen al espacio
completamente fijo. Los de orden dos pertenecen a los
bloques de autovalores de órdenes uno y tres. Ninguno
adquiere $p_R$ al variar $B$. Las frecuencias y las fases
discretas de ambos tampoco cambian. Cerca del Leech de
referencia, los otros estados que no eran sin masa tienen
una brecha local: para masas por debajo de un corte
pequeño, las normas de momento quedan acotadas
uniformemente y sólo hay finitos candidatos de red
y osciladores. Así no se ha extrapolado el censo a un
punto con nuevas raíces.

## 2. Qué combinaciones gauge ven el logaritmo

Sea $F$ una combinación de los seis fondos gauge.
$q_i(F)$ es la carga del estado bajo esa combinación.
Uso unidades en las que un multiplete quiral de carga
$q$ aporta $q(F)^2$ al coeficiente beta abeliano. Obtengo
para la recta $i$ el peso
$$ b_i(F)=3\big(q_i(F)^2+(-q_i(F))^2\big)=6q_i(F)^2. $$
Si se toma una escala de referencia $M$ por encima de
$m_i$, pero por debajo de las demás escalas pesadas, al
integrar esos estados aparece en el inverso del acoplamiento
el término $b_i(F)\log(M^2/m_i^2)/(16\pi^2)$ en esta
convención de beta. La afirmación es el coeficiente del
logaritmo de baja energía; las contribuciones regulares
y la normalización de referencia no se calculan aquí.
Véase [Dixon, Kaplunovsky y Louis, DOI 10.1016/0550-3213(91)90490-O](https://doi.org/10.1016/0550-3213(91)90490-O).
A escala de observación fija no se integra un estado cuyo
$m_i$ ha pasado por debajo de esa escala: se vuelve a
incluir como ligero. El logaritmo del modelo sin ese
estado no señala una inconsistencia de la teoría completa.

La proyección de los momentos a las seis corrientes
produce un segundo par de triángulos, ahora de **cargas**.
El cálculo exacto identifica las mismas dos ternas de
índices que en las rectas impares. Sus vectores tienen
norma cuadrada $1/3$, producto $-1/6$ dentro del triángulo
y 0 entre triángulos. La suma de los tres vectores de cada
triángulo es cero. Los ocho desplazamientos sólo introducen
reflexiones en tres planos de carga, por lo que conservan
esa matriz de productos.

Identifico cargas y vectores con la métrica positiva del
retículo fijo. Un solo peso tiene rango uno y autovalor
no nulo 2. La suma de los tres pesos de un triángulo es
$3P$, con $P$ el proyector ortogonal sobre su plano de cargas. Para
los dos triángulos, la suma es tres veces la proyección
sobre un espacio de dimensión cuatro. Estas sumas dan
el coeficiente de un logaritmo común cuando las masas de
los estados considerados se acercan a cero en proporción
a un mismo parámetro. Para masas desiguales se conserva
la suma de logaritmos individuales con sus pesos. En el
triángulo del [cúbico probado](MIXED-SIX-ROOTLESS-YUKAWA.md),
esto afecta dos combinaciones de las seis corrientes.

## 3. Por qué el logaritmo no fija el punto

El término de Fayet–Iliopoulos es lineal en la carga y no
cuadrático. En cada pareja pasa algo distinto:
$q_i+(-q_i)=0$ aunque $q_i^2+(-q_i)^2\ne0$. Dar masa a
cualquier subconjunto de estos pares no cambia la traza
lineal. Las contribuciones de orden seis y orden dos se
anulan por separado en el
[censo exacto](MIXED-SIX-ANOMALY.md). Por tanto, en la
vecindad considerada, la traza total sigue siendo cero a
ambos lados de cada umbral y en el propio umbral.

La variación invariante de $B$ se realiza cambiando la
métrica generalizada del toro libre manteniendo su cociente,
no dando un valor de fondo a un campo torcido.
Véase [Groot Nibbelink, arXiv:2012.02778](https://arxiv.org/abs/2012.02778).
La parte derecha preserva su corriente R, sus supercorrientes
y el espinor invariante: las fases de los pares conjugados
se cancelan y los ángulos de las tres rotaciones suman cero.
La hipótesis del resultado de
[Atick, Dixon y Sen](https://doi.org/10.1016/0550-3213(87)90639-0)
sigue cumpliéndose. Este resultado da un término FI de
toro proporcional a la traza sobre los fermiones quirales
ligeros: es cero también fuera del lugar del cúbico. No
requiere que cada bloque del toro se anule por separado.

A árbol la familia toroidal es una familia de vacíos
supersimétricos de Minkowski, con $W=\partial W=0$ en el
fondo sin valores de campos cargados. El superpotencial
wilsoniano heterótico no recibe una corrección perturbativa
que levante estos vacíos, por la misma holomorfía y simetría
del axión del dilatón usadas en la
[prueba del escalar neutro](MIXED-SIX-ONE-LOOP-STABILITY.md).
La corrección a los términos cinéticos gauge puede medirse,
pero multiplica un auxiliar D que es cero en el vacío
considerado. No genera por sí sola una fuerza en $B$. En la teoría
efectiva se ve la diferencia también en el logaritmo
del potencial de vacío: una partícula escalar compleja
y un fermión de Weyl con la misma masa pesan con signos
opuestos y con dos grados de libertad cada uno. Sus
términos $m^4\log m^2$ se cancelan dentro de cada
multiplete. Esa cancelación de baja energía no sustituye
el argumento del toro para el término FI.
Este argumento no excluye efectos no perturbativos,
fuentes de campos internos pesados ni otro mecanismo que
rompa supersimetría o cambie el fondo.

La diferencia es física: el lugar donde encajan $1/6$,
$1/3$ y $1/2$ en tres partículas sin masa tiene una señal
en la evolución de los acoplamientos de gauge. Esa señal
no es una explicación dinámica de por qué el vacío debería
situarse allí.

**Reproducción:** productos escalares, rangos y autovalores
mediante identidades matriciales racionales exactas en
[test_mixed_six_gauge_threshold.py](../../tests/test_mixed_six_gauge_threshold.py).

# Cuatro es la dimensión máxima del canal cíclico tipo II de órdenes mixtos

Estado: `formal` para la obstrucción de cargas y la aritmética de
discriminantes. `literature` para el pegado de retículos y los estabilizadores
de espinores. `heuristic` para la aplicación al correlador físico.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## Hipótesis y resultado

Consideramos un orbifold cíclico de una teoría toroidal tipo II en
$D$ dimensiones no compactas, con retículo de Narain par unimodular de
firma $(10-D,10-D)$. El giro lineal $g$ tiene orden seis y su levantamiento
preserva un espinor en cada lado. El canal es la esfera con una pata
NS–NS y dos RR de masa cero, en los sectores de órdenes seis, tres y dos.
El ejemplo de 4D tiene un acoplamiento no nulo. Para $D\ge5$ la selección
de cargas o el pegado integral excluyen el canal. La prueba permite
que ninguna de las dos acciones quirales tenga por sí sola el orden
del giro completo. [Ejemplo en 4D](mixed-order-type-ii.md).

## Un giro quiral fiel anula la amplitud

**`literature` (representaciones).** Con cuatro o cinco direcciones
internas reales, el estabilizador de un espinor en el grupo de giro
es un $SU(2)$. En cuatro direcciones se obtiene de una de las dos
componentes de $\operatorname{Spin}(4)$, y en cinco del estabilizador
$\operatorname{Sp}(1)\subset\operatorname{Sp}(2)$. En la representación
vectorial actúa en dos planos con ángulos opuestos. En cinco direcciones
deja además una recta fija. Con tres o menos direcciones internas no hay
un giro no trivial que fije un espinor.
[Representaciones de espín, Meinrenken, cap. 3, §7.6](https://bleyer.org/dw/lib/exe/fetch.php?media=ga%3Aclif_mein.pdf).

**`formal` para la carga y `heuristic` para el correlador.** Si un lado
tiene orden seis, podemos orientar sus planos para que sus giros sean
$\pm1/6$. En el sector $k=1,2,3$ la diferencia entre las dos cargas
$H$ activas de un estado sin masa es
$$r_1-r_2=2k/6-1.$$
La fórmula vale para la clase vectorial NS y las clases espinoriales R.
En NS la carga en cada componente espectadora es entera y su excitación
agotaría el presupuesto de peso antes del corrimiento del vacío. En
R los dos componentes espectadores son semienteros, y su contribución
mínima deja solo la diferencia de cargas indicada en los planos activos.
Las excitaciones de bosones y el momento fijo consumen peso adicional.
Los teoremas `ns_internal_difference` y `r_internal_difference`
comprueban la deducción para el mismo presupuesto de $SO(8)$ que en
el lado supersimétrico heterótico. En las imágenes canónicas las
tres patas suman una diferencia $-1$. El correlador exige cero.
Lean combina las diferencias en `faithful_chirality_forbids_sphere`.
[Pruebas de cargas](../lean/FourDStrings/HeteroticRightCharges.lean) ·
[Prueba de la suma](../lean/FourDStrings/MixedOrderDimension.lean).

El argumento usa los ángulos quirales y el peso de los vértices.
Es independiente de la red de momentos, del campo B y de que
los planos de rotación sean subtoros. El triple conjugado
$g^5,g^4,g^3$ da la misma obstrucción con la orientación invertida.

## El orden tres a un lado y el dos al otro son incompatibles con la red

Si ninguno de los dos giros quirales tiene orden seis y el giro lineal
conjunto sí lo tiene, uno debe tener orden tres y el otro dos. Supongamos
que el lado de orden tres es el positivo. Los dos planos activos de
esa quiralidad forman el subespacio $V_3$ y los dos de la otra forman
$V_2$. Sean $L_j=\Gamma\cap V_j$ y $K=\Gamma^g$. Los $L_j$ son retículos
definidos de rango cuatro, con signos opuestos. Se intercambian sus
signos si se invierten las dos quiralidades.

**Derivación de retículos.** Como $L_2$ es primitivo, su forma
discriminante y la de su complemento son anti-isométricas en la red
unimodular, con acciones de $g$ conjugadas. En $L_2$ el giro es $-1$
y en el complemento satisface $g^3=1$. Por tanto $A_{L_2}$ queda
anulado por dos. En $L_3$ el giro satisface $1+g+g^2=0$ y en el
complemento $g^2=1$. Las dos identidades en el discriminante dan
$g=-2$ y $3A_{L_3}=0$. Así, $g$ actúa trivialmente en los dos
discriminantes. La suma $L_2\oplus L_3$ es primitiva. Un vector de la
saturación tiene componentes en los dos duales y al multiplicar por
dos se elimina la clase de su componente en $L_2^*$. Por primitividad
de $L_3$ y al ser dos invertible en su discriminante, la componente
de $L_3$ también era integral. El resto del vector pertenece a $L_2$.
Se deduce que $A_K$ es anti-isométrico a $A_{L_2}\oplus A_{L_3}$.
[Nikulin, §1.4 y proposición 1.6.1, DOI 10.1070/IM1980v014n01ABEH001060](https://doi.org/10.1070/IM1980v014n01ABEH001060).

- En **6D** $K$ tiene rango cero, así que los $L_j$ serían pares
  unimodulares definidos de rango cuatro. Su signatura contradice
  la congruencia módulo ocho de los retículos pares unimodulares.
- En **5D** $K$ tiene firma $(1,1)$. Sus dos discriminantes primarios
  se generan con a lo sumo dos elementos. Para $j=2,3$, el grupo
  $L_j/(1-g)L_j^*$ tiene una forma alternante perfecta, dada por
  $\langle x,(1-g)^{-1}y\rangle$ módulo enteros. Su orden es un
  cuadrado y vale $2^4/|A_{L_2}|$ o $3^2/|A_{L_3}|$ respectivamente.
  La unimodularidad definida de rango cuatro queda excluida como
  antes. Por tanto $|A_{L_2}|=4$ y $|A_{L_3}|=9$.

**`formal` para la aritmética binaria.** En 5D la matriz Gram de
$K$ tiene determinante $-36$ y todos sus coeficientes son divisibles
por tres, pues su discriminante tiene dos generadores de orden tres.
La forma racional de determinante $-36$ tiene un vector integral
isótropo $v$ que podemos dividir por tres hasta que no sea múltiplo de
tres. Entonces $v/3$ está en $K^*$ y representa una clase isótropa
de orden tres. La anti-isometría la transporta a $A_{L_3}$. Su
subgrupo isótropo da un sobre-retículo par de índice tres de $L_3$,
unimodular y definido de rango cuatro, otra contradicción. Lean
comprueba el cálculo del determinante y del vector en
`discriminants_in_signature_five` e `isotropic_not_divisible_by_three`.
[Comprobaciones](../lean/FourDStrings/MixedOrderDimension.lean).

## La misma cota para el grupo del espejo de las nueve cúbicas

**Derivación por representaciones.** El espejo tiene grupo
$S_3\times C_3$. Su generador no central de orden tres se invierte
al conjugarlo por una involución. Cualquier acción sobre un lado
con a lo sumo cinco direcciones internas y un espinor fijo pasa
por un $SU(2)$ o un subgrupo suyo. En $SU(2)$ toda involución es
central, por lo que mata la imagen del orden tres no central.
Ambos lados matan ese mismo generador. El giro lineal conjunto
deja de ser fiel. En seis direcciones internas la representación
geométrica explícita en $SU(3)$ sí es fiel. Así, para ese grupo,
su propia acción fiel preservando espinores obliga a al menos seis
direcciones internas. Lean verifica la implicación de la inversión
en `central_reflection_kills_order_three`.
[Grupo y acoplamientos del espejo](cubic-geometric-mirror.md).

El resultado establece la dimensión máxima en estas familias cuando
se exige el canal indicado o, para el grupo del espejo, una acción
lineal fiel. Un desplazamiento puede dar orden seis a una acción
con parte lineal de orden menor. Esa posibilidad requiere otra
prueba. También queda abierta una explicación que imponga cualquiera
de los dos criterios en una teoría intrínsecamente cuatridimensional.

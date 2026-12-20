# W18: reducción del exterior de la burbuja a nueve ramas finitas

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [contracción anterior](OPUS-B46-SU9-ESTRELLA-F19-CONTRACCION-TERNA-G5.md)
integró los dos ordinarios internos del marginal
$(h_L,h_R)=(1/2,3/2)$.
Ahora se obtiene una contracción **absolutamente
convergente** de momentos para los cuatro exteriores,
para ramas fijas y distintas. No se asigna un valor a
esa contracción física ni se integra sobre las ramas.

## Pesos efectivos en el nodo

Sea S el corte de cinco marcas. Escribimos
$(a,c,z,w)$ para el A exterior, el C cruzado restante
y los dos C axiales. Denotamos por P₉ el producto de
las nueve ramas que no colapsan y colocamos el nodo
en cero. El divisor $x=0$ de una coordenada exterior
tiene exponente separado por bloque

    exponente ≥ h(S ∪ {x}) − h(S) − 1.

Se obtiene comparando la homogeneidad de ambas
escalas en una carta anidada: con $x=v$ y las
coordenadas internas proporcionales a $qv$, se
retira el mismo coeficiente de q. La fórmula vale
para un subconjunto V que escala homogéneamente
si se sustituye el 1 por $|V|$. No se intercambian
integrales ni se necesita positividad de cada
bloque.

En ambas cartas marginales, el censo exacto da
$(h_L,h_R)\ge(1,2)$ para cada $S\cup\{x\}$;
el lado derecho se minimiza en el picture fijo
con conservación de momento/H y los dos Ramond.
En el izquierdo se redondea la cota de la red
a la clase fraccionaria que fija la monodromía.
Así los **cuatro** ordinarios admiten peso
$|x|^{-1}$ en el nodo, incluso los C. Reusar allí
$|x|^{-5/3}$ como en las otras ramas daría la
fracción incorrecta. Para las nueve ramas
restantes conservamos los exponentes holomorfos
$-1/2$ para A y $-5/6$ para C. No aparecen
polos entre ordinarios salvo $(a-c)^{-1}$ a
la izquierda, por la regularidad y el análisis
de OPE de la [fibra separada](OPUS-B46-SU9-ESTRELLA-F19-SEIS-ORDINARIOS-G5.md).
Los divisores que no contienen el nodo son
heredados de la fibra separada.

Una vez retirados estos factores, los coeficientes
de costura son polinomios en los cuatro exteriores.
Se puede ver directamente tomando el coeficiente
de la parte racional después de retirar las
fracciones: sus únicos posibles divisores polares
son los anteriores, y los órdenes probados los
limpian todos. Cada ordinario tiene caída $x^{-2}$
en ambos bloques antes de limpiar pesos y polo.
Esta condición de la fibra separada se hereda en
la costura: infinito es una carta distinta del
nodo, y los términos del desarrollo de q son
regulares allí después de poner el jacobiano de
peso uno. El producto retirado tiene grado
$1/2+9/2=5$ para A y $1/2+45/6=8$ para C.
Por tanto los grados izquierdo/derecho son

    L: (4,7,6,6),       R: (3,6,6,6).

Se mantienen el factor de rama interior, el
coeficiente izquierdo y las dos componentes
derechas que se contraen con los dos momentos
del polinomio local. Las restricciones sobre
ordinarios exteriores valen coeficiente a
coeficiente en las variables locales.

## Jets exteriores y tres ceros adicionales

Para todo V de tamaño 2, 3 o 4, la cota izquierda
del censo es

    h_L(S∪V) ≥ 2( |V| − 1 ) + 1/2 − |V|/2 − [a,c ∈ V] + [|V|=4].

Equivalente: al restaurar las medias potencias
y el polo cruzado cuando ambos caen en V, el
numerador izquierdo se anula con orden al
menos $|V|-1$ al mandar V al nodo (y 4 para los cuatro). Los casos
con y sin pareja cruzada **no** poseen el mismo
peso bruto. Para $|V|=2$, por ejemplo, los
pesos son $3/2$ y $5/2$ respectivamente.

Además, la colisión del C restante con cada
una de tres ramas externas de un solo sabor
tiene a la izquierda piso $13/6$ y fracción
$1/6$. Al quitar el exponente habitual
$-5/6$ queda un cero simple como mínimo.
En índices de la cinemática fijada son
$(1,8,12)$, tres F₀, en X; y $(6,10,14)$,
tres F₆, en Y. Se puede quitar ese cúbico
entero de L, para dejar grado ≤4 en c.
El cúbico no se anula en el nodo, por lo
que no pierde ninguna de las cotas del jet.

## Carta con el nodo en infinito y contracción

Aplicamos $x=\sigma/u$ a los cuatro ordinarios
**exteriores**, sin tocar la burbuja interior.
El jacobiano holomorfo de cada ordinario es
$-\sigma/u^2$, y el polo cambia por un factor
$uv/\sigma$ al cambiar $x_a-x_c$ por $v-u$.
La media potencia del nodo, junto con las
nueve ramas finitas, da grado entero 5 u 8
antes del jacobiano. Revertir los coeficientes
con los grados de arriba deja nuevamente los
mismos grados y un único Cauchy, ahora sobre

    |P̃₉(u_a)|^(-1) · |P̃₉(u_c) P̃₉(u_z) P̃₉(u_w)|^(-5/3).

Los factores constantes de fase y escala y el
signo de la orientación se conservan al montar
el coeficiente físico. Se define la tabla con
denominador $u_a-u_c$, absorbiendo el signo
del cambio de carta en el prefactor. Llamemos
Q al cúbico de los tres ceros, ahora en $u_c$.
El nodo en infinito no es una décima raíz finita.
Las nueve raíces y el punto en infinito son
las diez ramas de la cubierta exterior de género 4.

Para cada monomio, la deficiencia del grado
revertido en V es ≥$|V|-1$. Esto elimina en
particular el monomio simultáneamente máximo
en a y c. Los dos axiales comparten el mismo
Gram $G_C$ de 7×7. El exterior se reduce a dos
factores de este Gram y una tabla

    B_Q[m,n;p,q] = ∫ a^m c^n ā^p c̄^q Q(c)
                   |P̃₉(a)|⁻¹ |P̃₉(c)|⁻⁵/³ /(a−c) d²a d²c .

La contracción conjuga sólo el tensor derecho.
El peso axial es idéntico en z y w; el bloque
derecho también es simétrico en ese intercambio
(no hay que suponer simetría izquierda).

Cada entrada permitida de estos funcionales es
absolutamente integrable. En una rama finita
común, el peor cruce tiene exponente total
$1+5/3+1=11/3<4$, y cada divisor simple también
es integrable. En el nodo, en la carta original,
el cruce tiene $1+1+1=3<4$ y cada axial sólo
$|x|^{-1}$. En esa carta infinito queda cubierto
por los grados y la caída $x^{-2}$. Estas cotas
justifican Fubini entre los cuatro ordinarios
en esta fibra del **coeficiente**. No justifican
Fubini con todas las ramas en W18 antes de
las sustracciones o promedios angulares.

## Cuántos momentos independientes hacen falta

Sin aprovechar Q, la tabla usa 39 pares de
grados izquierdos (40 menos el máximo doble)
por 28 derechos. Después de separar Q, usa
24 por 28. La identidad

    B_Q[m+1,n;p,q] − B_Q[m,n+1;p,q]
       = G_A[m,p] · ∫ c^n c̄^q Q(c) |P̃₉(c)|⁻⁵/³ d²c

reduce cada antidiagonal a un ancla y a
productos de Grams. Son **224 anclas** (8×28)
para una carta con su Q, o **308** (11×28) para
la tabla no ponderada, común a ambas cartas
cuando se alinean sus posiciones. Para las
recurrencias basta $G_A$ 4×4 y el mismo
$G_C$ 7×7 ya usado para los axiales. Al
desplegar Q, el grado conjunto de la parte
holomorfa cruzada es ≤10; así el diferencial
de Hermite $t^d\tilde P_9(t)^{-4/3}dt$
no tiene el término logarítmico de infinito
que podría aparecer a d=11. Esto reduce el
problema de períodos, no evalúa las anclas.

Los Grams reales sí se han calculado con
recintos de Arb en las nueve ramas del
testigo racional anterior, mediante diez
intervalos (ocho entre ramas y las dos colas)
y la fórmula de Stokes con sextas potencias.
Se comprueba que las bolas son lo bastante
estrechas para certificar pivotes positivos.
Los valores corresponden a $\sigma=40$.
Las anclas de Cauchy físicas y los tensores
de la costura no se han contraído aquí; la
no anulación del coeficiente integrado en
el exterior sigue abierta.

### Reproducción

Setear `PYTHONPATH=<pin Opus>/src:<pin Opus>/tests:agents/dot/scripts` y
ejecutar `python agents/dot/scripts/opus_b46_su9_neutral_g5_outer_pair.py`.
El modo `--gram-only` sólo calcula los recintos.

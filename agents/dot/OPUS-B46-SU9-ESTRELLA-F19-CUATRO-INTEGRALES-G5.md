# Cuatro integraciones en W18 g5 se reducen a períodos

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: <code>8a7f6b8</code>.
Se usa la [misma componente Cartan con bloque izquierdo
algebraizado](OPUS-B46-SU9-ESTRELLA-F19-IZQUIERDA-G5.md)
y con los dos fermiones en los C axiales. En la
densidad al umbral, con las demás posiciones
separadas, se pueden integrar **A₀, A₂, C₃ y C₄**
por una contracción finita. Los dos A llevan
formas en la cubierta doble; los dos C axiales,
en la cubierta cíclica de seis hojas. Quedan once
coordenadas complejas de la esfera después de fijar
tres F. **No se ha hecho esa integral restante** ni
el empalme de la densidad reducida en todas sus
degeneraciones.

## Factores polinómicos derechos, sin escoger una foto global

En la parte que satura H, el cruce de un PCO con una
pierna es el mismo antes del límite local tanto
si ésta es NS como si es Ramond: al sumar ½ a H se
quita ½ al efecto del superghost. Por eso la suma
racional normalizada, para una terna dada de piernas
no elevadas, no depende de cuáles dos sean fermiones.
Dos ternas con dos piernas en común se comparan
tomando esas dos como Ramond y moviendo el último
PCO, cuya [independencia de posición está
probada](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md).
El grafo de las 816 ternas con estos intercambios
es conexo. La misma función racional puede
acotarse usando cualquiera de ellas.

Para cualquier par se puede dejar sin elevar
a ambas piernas, con lo que no tiene denominador
racional. El bloque derecho normalizado es, por
tanto, un polinomio. El censo de las quince clases
de par, extendiendo exactamente las asignaciones
a las otras piernas, da un cero adicional por
cada uno de los ocho pares A–C. Tras quitarlos
queda un polinomio homogéneo de **grado 74**.
En cada A su grado individual es a lo sumo 4;
en cada C axial a lo sumo 8. Son las cotas del
peso conforme en infinito, después de quitar
las potencias de las ramas.

Sea $P(z)=\prod_j(z-b_j)$ para las doce ramas. Para
cada A, las potencias derechas restantes con las
ramas son −½; con los ordinarios son 0. Para cada
C axial son −5/6 y 0. Las formas derechas en
las cuatro variables son por consiguiente
holomorfas, en los espacios

    z^m dz / √P(z)    (0 ≤ m ≤ 4)  para A,
    z^m dz / P(z)^(5/6) (0 ≤ m ≤ 8) para C axial.

La fórmula se aplica a la parte derecha antes de
conjugar para integrar en la esfera.

## El lado izquierdo sólo añade dos formas de tercer tipo

Cuando un ordinario de raíz $r$ toca una rama de
semilla $p$, el menor exponente izquierdo posible
es $-1/2+p·r/2$. Se aumenta hasta el siguiente
exponente con la monodromía física de ese par.
Para las dos A la cota queda −½ en las doce ramas;
para los dos C axiales, −5/6. Entre ordinarios el
exponente mínimo es el menor entre 0 (hojas
distintas) y el producto de las dos raíces. Sólo
hay un posible polo por A: A₀–C₂ y A₂–C₁.
Ningún C axial lo tiene. Las cuatro formas son
regulares en los puntos sobre infinito.

Los C axiales tienen a la izquierda la misma
base de nueve formas que a la derecha. Para A₀ y A₂
se agrega a la base de cinco, respectivamente,

    dz / [(z−z_C₂) √P(z)],    dz / [(z−z_C₁) √P(z)].

Son diferenciales de tercer tipo, con residuos
opuestos en las dos preimágenes. Su producto con
una forma antiholomorfa es localmente integrable;
los dos centros C quedan fijos y separados.

## Contracción y control numérico

Considérese la medida $(i/2)dz\wedge d\bar z$.
Los productos se levantan a la cubierta y se
divide por 2 para A o por 6 para C. Para dos
formas holomorfas, la integral es su
emparejamiento de períodos de Riemann. Para el
tercer tipo se añade el término de residuos
con el Abel conjugado. En base A-normalizada
de la cubierta doble, el bloque holomorfo es
$\operatorname{Im}\Omega/2$. La fila de
$dz/[(z-c)\sqrt P]$ es

    (A_row · Im Ω)/2 + π i · (1/√P(c)) · Im (U(P₊)−U(P₋)).

Se obtiene aplicando Stokes en el polígono
fundamental y quitando discos en los dos polos;
la fórmula de períodos B de tercer tipo es
la de [Bobenko, §1.7](https://page.math.tu-berlin.de/~bobenko/papers/2011_Bob.pdf).
Esto produce, para las cuatro variables, una
contracción de dos matrices 6×5 y dos de 9×9
con los coeficientes del integrando.

En la carta real de ramas ordenadas ni siquiera
es necesario construir el homólogo de la cubierta
de género 25. Si $I_{mj}$ es la integral real
sin fase de $x^m|P(x)|^{-λ}$ en el intervalo j,
la matriz en la esfera es

    M_mn = Σ_(j<k) sin[πλ(k−j)] I_(m,k) I_(n,j).

En el borde superior e inferior del corte, la
fase es conjugada. Dentro de cada intervalo,
la parte de la primitiva que nace en ese mismo
intervalo se multiplica por la fase inversa y
no aporta a Stokes. Da la suma explícita sólo
sobre intervalos distintos. Para la fila de
tercer tipo se inserta $1/(x-c)$ en el intervalo
j y se resta el término del disco alrededor
de c. Se verifica la matriz de A tanto por
esta fórmula como por los períodos ordinarios,
incluidas las dos filas polares. La de C tiene
nueve direcciones positivas.

La operación está demostrada sobre la **densidad
interior**, donde los otros puntos son separados
y estas cuatro integraciones son absolutas.
No se intercambia sin más con un límite no
absoluto en el borde de las once variables
restantes; para eso sirve el
[control de umbral por costura angular](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md).

Reproducción:
<code>PYTHONPATH=&lt;Opus pin&gt;/src:&lt;Opus pin&gt;/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_neutral_g5_four_integrals.py</code>.

## Alternativa: precalcular dos núcleos de Cauchy en cada curva de ramas

Los dos C no axiales tienen la misma base derecha
de nueve formas y, a la izquierda, sólo un polo
simple con el A cruzado. Esto permite separar
también **los seis ordinarios como grupo**. Tras
quitar sus potencias comunes de rama, la parte
izquierda es un polinomio dividido por
$(A₀-C₂)(A₂-C₁)$. No tiene otros polos ordinarios.
Su multigrado máximo es 5 para cada A, 9 para cada
C no axial y 8 para cada C axial. La derecha tiene
grados máximos 4 y 8, respectivamente para A y C.
Los grados de la izquierda son los de infinito
después de multiplicar por los dos posibles
denominadores cruzados.

En vez de incluir C₁ y C₂ en la integración global,
se puede precalcular para cada configuración
de las doce ramas el mismo núcleo universal dos veces:

    B_(m,n;p,q) = ∫∫ a^m c^n ā^p c̄^q d²a d²c
                  / [(a−c) |P(a)| |P(c)|^(5/3)].

Aquí $m≤5,n≤9,p≤4,q≤8$ y la medida es la indicada
antes. Cerca de una rama compartida, los tres
factores singulares tienen peso radial total
$1+5/3+1=11/3<4$. En la diagonal fuera de las
ramas sólo hay el polo simple integrable.
También en infinito la forma es regular en cada
coordenada o tiene el mismo polo diagonal simple
en las dos coordenadas inversas. Por eso cada
elemento de esta tabla es absolutamente integrable
con ramas fijas y distintas. No depende de los
otros ordinarios.

Hay un control y una reducción del coste de la tabla:

    B_(m+1,n;p,q) − B_(m,n+1;p,q) = M^A_(m,p) M^C_(n,q)
    (0 ≤ m ≤ 4, 0 ≤ n ≤ 8).

Sale de cancelar el denominador $a-c$ antes de
integrar. Con $p,q$ fijos quedan sólo quince datos
independientes (uno por cada suma $m+n$) de los
sesenta de la tabla; el resto son productos de las
matrices de períodos ya calculadas. El problema
puede organizarse como nueve coordenadas de ramas,
dos llamadas al mismo núcleo y dos contracciones
axiales. Queda evaluar esos quince datos y cerrar la
integración sobre las ramas. No se afirma haber
calculado esos núcleos ni el coeficiente W18.

### Representación de los núcleos por dos contornos

Sea $D$ la esfera cortada por un árbol que conecta
las doce ramas. Allí se fijan las ramas de $y,Y$.
Para una entrada de $B$, sean $U$ y $V$ primitivas
en $D$ de $a^p da/y(a)$ y $c^q dc/Y(c)^5$.
Sea $W$ una primitiva de $U(c) c^q dc/Y(c)^5$.
La entrada se representa como el límite de

    −1/4 ∮_a ∮_c [a^m c^n da dc / ((a−c)y(a)Y(c)^5)]
         · { Ū(a)[V̄(c)−V̄(a)] − [W̄(c)−W̄(a)] }.

Los dos contornos son los bordes de tubos anidados
del árbol, con el tubo de a más grueso que el de c
y la orientación de borde del dominio exterior.
La primera aplicación de Stokes usa
$\overline{U(a)-U(c)}$ como primitiva en a; quita
la contribución del disco $a=c$. La segunda usa
la llave escrita arriba como primitiva en c:
su derivada es
$\overline{[U(a)-U(c)]\,c^q/Y(c)^5}\,dar c$
y se anula en $c=a$. Por tanto tampoco deja un
término circular allí. Cada paso aporta $-i/2$
para la medida de área, dando el signo $-1/4$.
Los contornos no se cruzan en el regulador. Se
toma el límite **del producto completo** por la
integrabilidad absoluta anterior, no de términos
separados que pueden ser singulares al tocar
una rama. La tabla de Cauchy queda así en
integrales de contorno y primitivas iteradas,
sin cuadratura sobre cuatro dimensiones reales.

### Prototipo rápido en la carta real

Para ramas reales, el corte es el intervalo entre
las dos extremas. Con centro $m$ y semilongitud $L$,
se parametriza su exterior con
$z(t)=m+L(t+t^{-1})/2$, $|t|<1$.
Cada rama $b_j$ corresponde a $\xi_j,\bar\xi_j$ en
el círculo unidad. Los factores de seis hojas se
evalúan por
$(1-\xi_j t)^{-λ}(1-\bar\xi_j t)^{-λ}$, y las
primitivas dividiendo los coeficientes de Taylor
por su grado incrementado en uno. Para
$|t_a|<|t_c|$ el núcleo es exactamente

    1/(a−c) = (2/L) t_a / [(1−t_a/t_c)(1−t_a t_c)].

La proyección de Cauchy se calcula con una
recurrencia de dos pasos en grado, sin formar una
matriz densa de dos contornos. El término sin
primitiva en el contorno interior se reduce a su
residuo. El prototipo
<code>opus_b46_su9_neutral_g5_cauchy_fft.py</code>
evalúa las 2700 entradas a radios **fijos**
($6·10·5·9$); en la carta uniforme probada,
la recurrencia de Cauchy tiene error relativo
de Frobenius menor que $2·10^{-15}$. También se
compara una entrada con la doble cuadratura
directa al mismo regulador.

Esto no certifica el límite numérico de los
radios. Para ramas fijas y distintas, el trozo
excluido por elipse de grosor $ε$ tiene cota
$O(ε^{1/3}(1+|\log ε|))$ en cada entrada:
la convolución de $|a-c|^{-1}$ con el peso C
crece a lo sumo como $|a-b_j|^{-2/3}$ cerca
de una rama; con el peso A, a lo sumo como
$1+|\log|c-b_j||$. Se obtiene separando la
distancia al polo y la distancia a la rama
en dos discos de radio comparable y su
exterior. Multiplicando por el otro peso
queda como máximo $r^{-5/3}(1+|\log r|)$.
Integrar esto en una franja de grosor $ε$
da la cota. Las constantes dependen de la
separación de ramas; aún hacen falta cotas
cuantitativas para certificar el valor al
límite, y otra carta para ramas complejas.

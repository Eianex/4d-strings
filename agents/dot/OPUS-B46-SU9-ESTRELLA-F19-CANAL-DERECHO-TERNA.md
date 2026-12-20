# W18: un solo canal derecho para la terna móvil

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [contracción anterior](OPUS-B46-SU9-ESTRELLA-F19-SEIS-MARGINAL-G4.md)
verificó el rango uno del derecho en una geometría
de ramas fija. El rango uno ahora se demuestra
para **cualquier posición genérica de la terna y
del exterior** en este corte líder. También se
construyen los Grams de la burbuja cuando la forma
de la terna es compleja. No se integra la forma
de la terna ni el resto de las ramas.

## Factorización por carga, con signos

Se deja en picture −1 el C escalar de la
burbuja que colapsa. El cociente derecho está
compuesto por la suma de las inserciones PCO
con etiquetas de plano y raíces $(j_i,r_i)$.
Para ordenar la parte entera de un par con el
interior primero hay que invertir a la vez el
signo del factor ordenado y la diferencia de
posiciones. Si se invierte el orden, la razón
de los cociclos es $(-1)^{r_i\cdot r_j}$,
la inversión de los planos distintos aporta
otro signo y se intercambian los términos
cruzados del supercorriente. La razón total
es $(-1)^{e_{ij}}$, justo la potencia entera
de la diferencia. Los factores de referencia
fraccionarios son comunes a las recetas y no
se reordenan en esta operación.

Luego, al colapsar las cinco posiciones S a
cero, el producto cruzado hacia cada opción
exterior sólo ve

    d = (n₁,n₂,n₃),      R = Σ_(i∈S) r_i .

La potencia cruzada usa $R\cdot p_j$,
$R\cdot r_j$ y los conteos de plano. El
producto de cociclos usa $\epsilon(R,r_j)$
por bilinealidad; los signos de orden en H
también son conteos. La otra potencia cruzada
sólo ve la suma de las cargas **de referencia**
de las posiciones internas. Así, para cada
clave $(d,R)$, la dependencia en las
coordenadas internas se suma antes de la
dependencia exterior. El programa comprueba
esta igualdad de exponentes y signos para
cada opción exterior, receta por receta, en
cada clave.

El nivel $h_R=3/2$ deja exactamente **una
clave compatible** en ambos levantamientos:

    (d,R) = ((2,0,2),(0,0,1,0,1,0)).
    P = (0,0,1/2,0,1/2,0),    H = (0,−1,0),    qφ = −1.

En la métrica del marco derecho $P^2=1$
y $H^2=1$, de modo que la carga fantasma
aporta la otra media unidad. No se identifica
aquí un propagador físico: la costura está
emparejada con $h_L=1/2$.

La enumeración divide las 163 296 hojas
líderes en **21 opciones interiores ×
7 776 opciones exteriores**, en las dos
cartas. Un contador recursivo de complementos
impone conservación global; no se cuenta como
alternativa exterior una clave que no pueda
completar las cargas.

El exterior puede reescribirse con **14 marcas**:
las trece que no colapsan y un vértice
exponencial fusionado en el nodo, de cargas
$(P,H,-1)$ y peso $3/2$. Se verifica
opción por opción que la potencia total
hacia un vértice exterior vestido
$(p',H',q')$ es $P\cdot p'+H\cdot H'+q'$.
Si lleva un PCO $(\ell,r)$, el signo
restante del par orientado es
$\epsilon(R,r)(-1)^{(3,4,3)_\ell-P\cdot r}$;
sin PCO es +1. Esto conserva la fase del
canal, no sólo su ventana de cargas.
La [independencia de picture](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md#independencia-de-la-posici%C3%B3n-de-los-pco)
permite recuperar la elección anterior:
en Y se contrasta también con dejar el
C exterior en picture −1.

## El perfil local como polinomio, no como un cociente de datos

Se colocan las ramas internas F₀, F₃ y F₆ en
$(0,1,t)$ con el nodo en infinito. Después de
retirar las potencias de las ramas que pesan
sobre A y C, la suma local es independiente
de A. Es el polinomio en el C interior $c$:

    P(t,c) = −(1+√−3)/72 ·
             [ (1−t+t²)c − (t(1+t)−3√−3·t(1−t))/2 ].

Se verifica sobre el anillo racional de
polinomios en $(a,c,t)$, por separado en
las dos componentes de $\mathbf Q(\sqrt{-3})$.
Se pone un denominador común a las 21
recetas, y se comprueba que se divide
exactamente para producir el perfil.
No se ajusta una recta en $t$ a partir
de puntos. En la carta de la prueba
anterior, $t=4/9$ y $c_{\mathrm{antiguo}}=9c-7$,
su raíz vuelve a ser $(-193-270\sqrt{-3})/61$.
En las formas equiláteras $1-t+t^2=0$,
el **polinomio** sigue siendo regular:
se anula la pendiente, no el perfil.
Por eso no se usa un cociente que divida
por la pendiente para calcular la integral.

La homogeneidad es tres. En una carta afín
arbitraria, sea $o$ el centro de las tres ramas,
$D_h=\tfrac12\sum_{i<j}(b_i-b_j)^2$,
$Q=\prod_i(b_i-o)$ y
$V=(b_3-b_0)(b_6-b_0)(b_3-b_6)$.
El corchete homogéneo es

    D_h(c−o) + (9/2) Q + (3/2) √−3 V.

Esta forma se verifica como identidad de
polinomios. Es invariante al ciclar las tres
raíces: sólo la parte con V cambia de signo
cuando se invierte su orden. Si $D_h=0$,
el discriminante $V^2=4(D_h/3)^3-27Q^2$
hace que la constante sea $18Q$ o $-9Q$,
ambas no nulas para raíces distintas.
Este enunciado controla el perfil local;
no fija el cociclo o el signo de la
amplitud de ramas completa.

La factorización recupera por separado
la suma GMP de 163 296 productos en
controles con dos geometrías interiores
racionales, una de ellas invertida,
y con posiciones exteriores trasladadas.
Se comparan las dos cartas y se conserva la
homogeneidad al deshacer el cambio afín.

## También se separa el izquierdo líder

Escribimos el numerador izquierdo de la
[prueba del par local](OPUS-B46-SU9-ESTRELLA-F19-CONTRACCION-TERNA-G5.md)
como $\lambda(a-c)(c-b_*)$. Nos basta
determinar $\lambda(t)$ a exterior fijo;
por lo ya probado no depende de A ni C locales.
Es racional y, en la carta $(0,1,t)$, sólo
puede tener polos en $0,1,\infty$: en el
coeficiente de Laurent las diferencias
interior–exterior se expanden con término
principal exterior, y los otros divisores
ordinarios se han retirado. Su homogeneidad
interior es −5: el coeficiente racional tiene
orden −9 en la costura, quitar los pesos
ordinarios aporta grados 3 y 2, y retirar
el cero $c-b_*$ resta uno.

Para los tres límites de t se pueden reunir
A y C junto al par de ramas que choca.
En la carta anidada, si $Q$ es ese par
y $Q_4$ el grupo que incluye A y C, el
exponente mínimo de $\lambda$ en la nueva
escala $s$ está acotado por

    h_L(Q₄) − 4/3 − L_Q − [b*∈Q].

La potencia $h_L(Q_4)-4$ del grupo se
corrige por $1+5/3$ de los dos pesos
holomorfos ordinarios, por el exponente
puro de rama $L_Q$, y por el cero $c-b_*$
cuando éste acompaña al colapso. Este
argumento se hace en cruces normales y
extrae primero el mismo coeficiente de
la costura de cinco marcas. No intercambia
integrales. La cota del par solo es
$h_L(Q)-2-L_Q$. El cálculo exacto, con
redondeo por monodromía, da $h_L(Q)=7/6$
y $h_L(Q_4)=3/2$ en estas seis cuaternas.
Los exponentes puros de las ramas son
$13/6,-5/6,13/6$ en el orden de la tabla.

| Límite | Par | X: orden mínimo | Y: orden mínimo |
|---|---|---:|---:|
| $t\to0$ | F₀,F₆ | −3 | −3 |
| $t\to1$ | F₃,F₆ | 0 | 1 |
| $u=1/t\to0$, imagen reescalada | F₀,F₃ | −2 | −3 |

En el último renglón se recupera la
homogeneidad $t^{-5}$ y queda caída
$t^{-3}$ para X, $t^{-2}$ para Y.
Por tanto $t^3\lambda_X$ es constante y
$t^3\lambda_Y$ tiene grado ≤1 y se
anula en 1. Para **todo** exterior
genérico (sus coeficientes pueden
depender de él),

    λ_X(t) = K_X / t³,
    λ_Y(t) = K_Y (t−1) / t³.

Es una consecuencia de las cotas, no un
ajuste: se contrasta además con 32
evaluaciones racionales en ocho formas
y dos exteriores para cada carta.
Con el perfil derecho, esto separa el
coeficiente líder entero en forma de
burbuja y datos exteriores, carta por
carta, salvo los factores comunes
explicados y el parámetro normal.

## Grams certificados en formas complejas

En vez de dejar una rama en infinito,
se usa $z=u/(1-\lambda u)$ para llevar
la terna y el nodo a cuatro puntos finitos.
Para los pesos $|P_3(z)|^{-2\alpha}$,
la forma holomorfa $z^mP_3(z)^{-\alpha}dz$
se convierte, salvo una constante común, en

    u^m(1−λu)^(D−m) · producto de las cuatro ramas,
    D = 3α−3/2.

Las tres ramas tienen exponente $\alpha$
y la del nodo exponente $1/2$. En A,
$\alpha=1/2$ y $D=0$; en C,
$\alpha=5/6$ y $D=1$. El factor de área
constante es
$|\lambda|^{-1}\prod_b|1+\lambda b|^{-2\alpha}$.
Una rotación separa las proyecciones de
las cuatro raíces. Se integran períodos
en los segmentos ordenados, con ambos
bancos; la fase en cada uno usa la suma
de exponentes de las raíces a su derecha.
Los Grams son formas hermíticas
definidas positivas. Se verifican con
dos cambios de Möbius diferentes y con
los Grams de la terna real de referencia.

Por ejemplo, en $t=(4+2i)/9$, los factores
locales ya integrados, **antes del
coeficiente izquierdo y de la amplitud
exterior**, son

| Perfil local | Valor aproximado |
| --- | ---: |
| X: izquierda $c-t$ | $-4.58389082993+5.20859623292i$ |
| Y: izquierda $c$ | $21.62184585321+39.23375737574i$ |

Los dos intervalos excluyen cero. No se
combinan sin restaurar los coeficientes
izquierdos de las dos cartas.

### Control equilátero independiente

Para $t=(1+i\sqrt3)/2$, se centra la
terna en $o=(1+t)/3$. Entonces
$P_3(z)=(z-o)^3-\zeta$ y $|\zeta|^2=1/27$.
El cambio triple $w=(z-o)^3/\zeta$
reduce el momento radial $k$ a

    (27^(α-a)/3) · ∫ℂ |w|^(2a−2) |1−w|^(2b−2) d²w,
    a=(k+1)/3, b=1−α.

La integral beta se obtiene introduciendo
dos parámetros gamma, integrando la
gaussiana compleja y usando la beta real.
La simetría triple mata el primer momento
centrado. Este cálculo independiente
verifica los Grams complejos; incluso da
$G_C(0,0)=3G_A$. Como la pendiente del
perfil derecho se anula aquí, los dos
factores locales son exactamente
$G_A G_C(0,0)(1\mp i\sqrt3)/72$, con el
signo − para X. No se deduce una
no anulación de la suma global de ramas.

## La integral de forma aislada es absoluta

Al restituir los factores puros de las ramas
en el par izquierda–derecha, las potencias
comunes de forma son $|t(1-t)|^{-5/3}$.
En la parte X se conserva el factor $(c-t)$;
en Y, $(t-1)c$. Quedan el polinomio derecho
conjugado y los pesos
$|a(a-1)(a-t)|^{-1}|c(c-1)(c-t)|^{-5/3}$.
Aquí se considera la forma aislada, con
medida $d^2t\,d^2a\,d^2c$, no el parámetro
normal de la costura ni las ramas externas. Al elegir
$q=b_3-b_0$ y $b_6=b_0+qt$, el jacobiano
holomorfo de $(b_3,b_6)$ a partir de $(q,t)$
es $q$, sin dependencia adicional en la forma.

Las posibles colisiones finitas se cuentan
por subconjuntos de ordinarios que siguen a
$t$. Cuando C sigue a $t$ hacia 0 o 1,
el derecho tiene al menos un cero y el
izquierdo aporta otro, del factor indicado.
Al invertir las tres variables para estudiar
infinito, la densidad pierde en el nuevo
origen sólo $|tac|^{-1}|a-t|^{-1}|c-t|^{-5/3}$
en el peor de los dos casos; las otras
potencias quedan regulares allí. El polinomio
derecho invertido está limpio de sus
denominadores, y X tiene además un cero
cuando también cae C.

Las ganancias radiales mínimas entre X e Y,
tras incluir la dimensión de integración,
son:

| Límite de t | Ninguno sigue | Sólo A | Sólo C | Ambos |
|---|---:|---:|---:|---:|
| 0 o 1 | 1/3 | 1/3 | 1 | 1 |
| ∞ | 1 | 1 | 1/3 | 1/3 |

Sin un ancla fija, un choque genérico de los
tres tiene dimensión relativa 4 y pierde
como máximo $1+5/3$; los pares son aún
estrictos. Si t permanece separado de 0,1,∞,
cada ordinario tiene los pesos ya integrables
de la prueba local. Estas ganancias siguen
válidas en las colisiones anidadas al
aplicarlas en sus respectivos parámetros
de escala. Por tanto el factor de forma
universal admite su propia integral absoluta.
No se calcula aquí su valor ni se deduce
convergencia absoluta en el parámetro
normal antes del promedio angular.

### Reproducción

```sh
export PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests:agents/dot/scripts
export OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_local_rank.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_cubic_complex.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_left_shape.py
```

El pin físico es `8a7f6b8`. Faltan
el valor de la integral de forma y el
cálculo sobre las ramas tras el promedio
angular.

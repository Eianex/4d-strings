# W18: compresión de los seis ordinarios en una fibra

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
En esta nota las doce ramas son distintas y se fijan en una curva.
Se usa la [tabla del núcleo de Cauchy](OPUS-B46-SU9-ESTRELLA-F19-TABLA-CAUCHY-G5.md)
para las dos parejas cruzadas y Gram para C₃ y C₄.
No se integra aquí sobre las ramas.

**Resultado de la fibra real uniforme.** Para
$b_j=(2j−11)/20$ (j=0,…,11), la integral
normalizada de los seis ordinarios da
aproximadamente **80.99842 + 46.76446 i**.
Dos cartas izquierdas de precisión extendida,
una con rotaciones independientes, y dos mallas
derechas reproducen el resultado. No hay un
recinto conjunto y no es la amplitud W18
completa: las doce ramas siguen fijas.

## Simetría de las cuatro piernas cruzadas del derecho

Los dos A tienen las mismas etiquetas **derechas**, al igual
que los dos C escalares. Para ver su simetría polinómica se
puede fijar el escalar en picture −1 en una F, dejando los
dos Ramond axiales fijos. Al permutar dos etiquetas junto
con sus corrientes, la orientación del factor $(z_i-z_j)^e$
compensa las fases de par. El cociclo satisface
$\epsilon(r,s)\epsilon(s,r)=(-1)^{r·s}$ por paridad de la red.
Con dos PCO, el resto de la fase es
$(-1)^{[j=\ell]-1+[j\ne\ell]}=1$ después de cancelar
los dos exponentes cruzados H–momento. Con una pierna
sin PCO queda sólo ese último cruce, que también
se cancela. Los ocho factores A–C se orientan como
$z_A-z_C$ y su producto es invariante en cada pareja
de etiquetas iguales. Así el polinomio derecho es
simétrico en $(A_2,A_0)$ y en $(C_1,C_2)$ por separado.
En el cálculo numérico se verifica también el cambio
de picture con el escalar C₁ sin elevar, que requiere
menos asignaciones.

Un polinomio simétrico de grados individuales ≤d en
dos variables queda determinado por las evaluaciones
en pares distintos de d+2 nodos. Fijada la primera
coordenada, las d+1 evaluaciones con la segunda
distinta determinan toda esa fila. En raíces de
unidad, el modo de Fourier d+1 es cero y da el
valor diagonal ausente. Con d=4 para los A y d=8
para los C se necesitan $15\cdot45=675$ muestras
en vez de $5^2 9^2=2025$, sin evaluar correladores
brutos en puntos que coinciden.

### Regularidad y grados exactos del derecho

Antes de sumar, una elección fija de picture
puede tener polos intermedios que impiden
deducir polinomialidad término a término.
Se mantienen los Ramond axiales y se deja el
escalar en picture −1 en uno de los índices
3, 16 o 17. El [argumento de independencia de
picture](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md#independencia-de-la-posición-de-los-pco)
identifica las tres sumas. Los mínimos de los
exponentes normalizados se calculan sobre
**todos** los pares de opciones locales, incluso
los que no se pueden completar conservando carga.
Las tres elecciones cubren respectivamente
60, 70 y 70 divisores regulares de los 87
divisores que tocan un ordinario. La unión
cubre los 87. En cada divisor existe una
representación regular sin cancelar términos
ni aproximar residuos. Como el cociente
derecho es racional en cada ordinario tras
quitar sus potencias de las ramas, y no tiene
otros posibles polos finitos, es polinómico.

En infinito, si P=(p,H,q) es el vértice derecho
después del PCO, el exponente total antes de
extraer los pesos de rama es 2q−P² por
conservación de p y H y carga ghost total −2.
En los dos Ramond hay además −1/2 por el
par de espines externos. En las tres
pictures, todas las opciones locales de
cada ordinario dan exactamente −2 incluyendo
esa corrección. Reponer los pesos de rama
de grados 6 (A) o 10 (C) da así los grados
máximos 4 u 8. La rutina
`exact_right_degree` verifica identidades y
cobertura sin muestrear posiciones.

## Factorización axial del derecho antes de muestrear

Los dos C axiales van sin PCO y tienen idénticos
momentos y H en el bloque derecho. No hay un
factor racional de PCO entre ellos. Los exponentes
con una F son 0 ó 1; con los dos A son 1 y con
los otros C son 0. Por conservación, la suma
es $r_{\rm total}·p_C+6/2+3+6/2=1+9=10$.
Al quitar los dos ceros A–C queda, **en cada
asignación**, el mismo producto de ocho ramas
en cada axial:

    R(a,c,b,d; z,w) = Σ_S R_S(a,c,b,d) · v_S(z) v_S(w),
    v_S(z) = ∏_(j∈S) (z−b_j),          |S|=8.

Así no se repite el inventario de corrientes en
cuadrículas de las dos axiales. Con el escalar C₁
sin elevar se obtienen 492 máscaras de las 495
posibles. Las tres ausentes son precisamente
aquellas en que las cuatro F excluidas tienen
un solo sabor. Un certificado lineal simple de
estas ausencias usa las nueve coordenadas de
conservación (tres conteos, seis componentes
de momento multiplicadas por 6). Al restringir
las opciones de cada pierna al patrón de
máscara, se obtienen las cotas siguientes:

| Cuatro ramas excluidas | Vector lineal | Valor objetivo | Suma de máximos locales |
|---|---|---:|---:|
| F₀ | (−6,6,−6,6,−3,−1,1,−1,−1) | −66 | −120 |
| F₃ | (1,1,1,−1,−1,−1,1,−1,−1) | 3 | −15 |
| F₆ | (−6,6,−6,−3,6,−1,1,−1,−1) | −66 | −120 |

La proyección conserva las contribuciones complejas
por máscara, no sólo el número de asignaciones.
En la foto alternativa con una F₀ sin elevar
resultan 164 de 165 y la única ausente es la de
cuatro F₀ excluidas. Se reproduce una evaluación
directa al multiplicar por los productos $v_S$
y restaurar los factores de A–C.

## Menores axiales del izquierdo

En el marco entero, las dos raíces axiales idénticas
ocupan dos filas al final de un determinante y dos
columnas al final de otro. En ambos casos las
entradas opuestas son sólo ramas. Los vectores
axiales para los coeficientes del signo de hoja
dependen de las ramas y del espín, no de las otras
cuatro posiciones ordinarias.

Para cada determinante se retiran primero sus dos
filas axiales (se transpone en el caso de las
columnas). Sea $M$ la matriz fija con dos columnas
más que filas. La forma alternante $W_{ij}$ de
menores máximos satisface $MW=0$ y, en rango
completo, es proporcional a la cuña de una base
del núcleo de dimensión dos. Se normaliza con
un menor elegido por el mayor módulo de esa
cuña; se calcula la cuña en numérico por SVD.
Si el rango cae, todos los menores exactos se
anulan. Después la contribución axial del
determinante es simplemente $r(z)^T W r(w)$.
Los dos coeficientes de signo se extraen en
las filas axiales; se aplica Walsh sólo a los
signos ordinarios restantes en cada determinante.
Se recupera la normalización de la suma de
hojas contando los cuatro signos eliminados
en cada uno de los dos determinantes.

El evaluador batched concuerda con la suma
directa de hojas en puntos separados.
Dos juegos de radios permiten interpolar el
tensor izquierdo completo de forma independiente.
Su restricción a las axiales fijadas reproduce
el tensor de cuatro ordinarios al reponer el
producto fijo de los pesos de rama de las C
axiales.

### Regularidad y grados exactos del izquierdo

En una rama, la coordenada en la cubierta es
t con z−b=t². El OPE del corriente de raíz r
con una carga de rama Q empieza en t^(r·Q).
El jacobiano añade t⁻¹; para un A impar se
extrae además y∼t, y queda una potencia
entera en z−b por la proyección de hojas.
Por tanto se redondea hacia arriba
(r·Q−1−1_A)/2. Las cargas exactas del marco
entero dan polos a lo sumo simples y, para
los C en las dos primeras ramas, no dan polo.
Los factores P(A) y ∏_(j=2)^11(C−b_j)
retiran esos polos. En un divisor sin rama,
los dos ordinarios pueden estar en hojas
diferentes (sin polo) o en la misma (potencia
r·s). Sólo A₂–C₁ y A₀–C₂ dan −1: sus
diferencias limpian los últimos polos.

En infinito cada ordinario ocupa exactamente
dos extremos de determinante, por lo que su
producto decae al menos como z⁻². Para A,
ambos pesos de la proyección de hojas
decaen además como z⁻⁶. Reponer el factor
de rama (grado 12 para A, 10 para C) y una
diferencia para cada extremo cruzado da
los grados (5,9,5,9,8,8). La rutina
`exact_left_degree` comprueba las cargas
y las cotas enteras. No se infieren del
ajuste de interpolación.

## Ceros exactos, precisión y contracción

Para un subconjunto S de ordinarios que colisiona
fuera de las ramas, los momentos izquierdos en
las dos hojas son P₊ y P₋. El OPE de raíces de
norma 2 da como potencia mínima
`(|P₊|²+|P₋|²)/2 − |S|` sobre sus
asignaciones a las hojas. Al limpiar los polos
cruzados se agrega uno por cada pareja interna a S.
Resultan 29 cotas positivas (máxima 4 al reunir los
seis ordinarios) y **4 138 ceros exactos** en el
tensor izquierdo de 291 600 coeficientes. Más
generalmente, al trasladar la colisión a un punto
genérico, los jets diagonales de grado menor a la
cota se anulan. Esto no es un corte ni una
estimación de coeficientes pequeños.

El tensor se interpola con grados individuales
(5,9,5,9,8,8) a la izquierda y (4,8,4,8,8,8)
a la derecha, en el orden A₂,C₁,A₀,C₂,C₃,C₄.
Se aplican dos tablas de Cauchy y dos matrices de
Gram. Se comprueba la contracción con un segundo
orden de multiplicación. El izquierdo es real y
simétrico en C₃ y C₄ para esta configuración
real; los núcleos son reales por reflexión de las
posiciones integradas. Las restricciones del
tensor a C₃=−1.30, C₄=−1.60 se comparan con los
cálculos directos de cuatro posiciones. Se
reproduce asimismo la restricción a una pareja
ya certificada.

Una primera cuenta en binary64 era poco fiable:
variar los radios izquierdos alteraba incluso
el signo de la integral. Los términos absolutos
de la contracción monomial suman ≈5.3×10¹⁴.
Las evaluaciones derechas en radios (.30,.42) y
(.23,.37) no explican esa inestabilidad: con el
mismo bloque izquierdo fiable dan el mismo valor
a pocas partes en 10⁹. La evaluación izquierda
extendida usa SVD sólo como selector de columnas;
los menores y resoluciones se recalculan con
pivoteo en precisión extendida. La DFT respeta
la precisión y los desplazamientos angulares.
Esto es un **control numérico**, no aritmética
de intervalos.

La comprobación clave es sobre el escalar
contraído, no sólo sobre un error relativo de
coeficientes o dos evaluaciones fuera de malla.
Una tolerancia modesta de coeficientes no
justifica por sí sola el valor final.

También se transporta el funcional a las muestras
en vez de sumar primero los coeficientes monomiales.
Si el funcional de coeficientes tiene pesos Wₖ y el
radio de la variable j es rⱼ, se aplica a cada peso
rⱼ⁻ᵏʲ y se transpone la DFT. Para errores absolutos
de muestra εₛ, el presupuesto se vuelve
Σₛ |Wₛ| εₛ. En los círculos izquierdos pequeños
la suma absoluta ponderada de muestras es de
orden 1.8×10¹⁰, frente a 5.3×10¹⁴ en el contraste
monomial; el resultado todavía no tiene recinto.
Esta formulación permite certificar el producto
sin exigir el mismo error relativo a cada
coeficiente casi nulo.

En las ramas simétricas, la rotación z→−z cambia
el signo de (A−C)⁻¹. Por eso se anulan exactamente
1 350 de las 2 700 entradas de Cauchy (suma par de
los cuatro índices) y 40 de las 81 entradas del
Gram axial (suma impar). El producto de los dos
núcleos de cruce tampoco cambia si se permutan
las dos parejas enteras. Junto con la simetría
derecha, esto permite usar sólo la parte del
izquierdo que es simétrica bajo ese intercambio,
sin afirmar que el bloque izquierdo entero la
tenga.

### Controles del valor

| Regla izquierda | Radios derechos | Valor normalizado |
|---|---|---|
| Extendida interior | (.30,.42) | 80.9984213791 + 46.7644604328 i |
| Extendida interior | (.23,.37) | 80.9984213850 + 46.7644603019 i |
| Extendida rotada | (.30,.42) | 80.9984222638 + 46.7644591942 i |
| Extendida rotada | (.23,.37) | 80.9984222696 + 46.7644590633 i |

La separación observada de los cuatro valores es
menor que 1.7×10⁻⁶; no es una cota demostrada.
La comparación de los dos órdenes de contracción
dentro de cada corrida da diferencias relativas
menores que 9×10⁻¹⁴. Aplicar primero las simetrías
exactas reduce la suma monomial absoluta a
2.23×10¹⁴. El control de restricción a cuatro
ordinarios da errores relativos de coeficientes
<1.3×10⁻¹³ a la izquierda y <7.4×10⁻¹² a la
derecha; no debe interpretarse como el error del
valor integrado en esa fibra.

## Actualización: recinto de la integral

La [contracción certificada posterior](OPUS-B46-SU9-ESTRELLA-F19-RECINTOS-FACTORIZADOS-G5.md#resultado-certificado-cuatro-y-seis-ordinarios)
encierra el valor de los seis ordinarios en esta misma
fibra. La limitación numérica de las secciones anteriores
queda resuelta para las ramas fijadas, no para su integral.

## Reproducción

Desde `agents/dot/scripts`, con las dependencias
científicas y el árbol fuente del pin físico
visibles en `PYTHONPATH`:

```sh
python opus_b46_su9_neutral_g5_left_axial.py --extended --workers 6 \
  --radii .185 .27 .225 .32 .40 .40 --save L.npy
python opus_b46_su9_neutral_g5_left_axial.py --extended --workers 6 \
  --radii .31 .38 .28 .46 .49 .49 --offsets .17 .39 .61 .27 .43 .43 --save Lrot.npy
python opus_b46_su9_neutral_g5_right_axial.py --workers 6 --right R.npy
python opus_b46_su9_neutral_g5_right_axial.py --workers 6 --alternate --right Rin.npy
python opus_b46_su9_neutral_g5_right_axial.py --left L.npy --right R.npy
python opus_b46_su9_neutral_g5_right_axial.py --left Lrot.npy --right Rin.npy
```

## Primer control con recinto de una muestra izquierda

En una muestra de los círculos izquierdos pequeños
(índices 1,2,2,4,0,4 de los nodos de órdenes
6,10,6,10,9,9), el determinante de intervalos
ordinario puede dar un recinto muy ancho al
encontrar un pivote singular. Subir de 192 a
384 bits no mejoraba ese recinto. Al entrar
cero en el recinto no exacto del determinante,
se usa en su lugar el coeficiente constante
del polinomio característico con su signo.

La muestra izquierda normalizada queda cerca de
−2.762894183291507×10⁻²² + 4.103053669900426×10⁻²² i.
Con el centro completo que emite el programa,
el recinto de 160 bits tiene radios menores que
6×10⁻⁶¹ por componente y solapa el de 192 bits.
Es **una muestra**, no un recinto de la
interpolación ni de la integral de seis.

```sh
python opus_b46_su9_neutral_g5_left_point_ball.py
```

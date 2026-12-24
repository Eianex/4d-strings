# W18: el término marginal de costura no es sólo una cota

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se examina el bloque físico fijado antes de integrar
las posiciones ordinarias. En el [censo de umbral](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md),
los choques de terna de ramas y pareja cruzada
podían alcanzar $(h_L,h_R)=(1/2,3/2)$.
Los dos bloques en una misma degeneración
alcanzan ese par en ambas familias. Por simetría
los 128 cortes potenciales son genéricamente
marginales; no es una holgura del censo.
No se identifica un polo de espín cero ni un
coeficiente propagador. Tampoco se calcula
el coeficiente después de integrar ordinarios.

## Dos cortes y una misma carta racional

En índices de la cinemática fijada se toma
la terna de sabores distintos (0,2,5).
Las piernas que se colapsan son
$S_X=\{0,2,3,5,17\}$ y
$S_Y=\{0,2,5,7,16\}$, de una pareja cruzada
cada una. Si $i\in S$, su posición es $x_i=q\xi_i$;
si $i\notin S$ es $x_i=\xi_i$.
El vector racional usado en ambos lados es

    ξ = (−7,37,2,5,11,−3,19,17,7,29,3,31,43,47,53,59,61,23).

Todos los factores principales de las diferencias
son distintos de cero. Para ordenar potencias
se usa la normalización de peso de vértice uno:
en estas cinco piernas escalares $h=5+\sum e_{ij}$
si $\sum e_{ij}$ es la potencia del correlador.
La corrección de los espines axiales no entra
en estos cortes. Las diez potencias base de cada
corte suman $9/2$ a la izquierda y $-15/2$ a la
derecha. La ruta `--verify-frame` reconstruye
el marco de cargas de Opus y contrasta también
los 153 exponentes de referencia derechos.

## Certificación separada de cada bloque

* **Izquierda.** Se usa el correlador algebraico
  proyectado de los 210 determinantes no triviales,
  con su suma de hojas C par y A impar. Se sustituye
  cada diferencia por su serie de Laurent en q,
  sobre un campo residual. Cada valor lleva una
  precisión absoluta exclusiva. Al sumar se toma
  el mínimo de precisiones; al multiplicar se
  desplazan las precisiones por las valuaciones.
  Sólo se divide por datos exactos (constantes y
  productos de diferencias), y se usa un determinante
  sin divisiones. De este modo no se confunde un
  truncamiento cancelado con un cero exacto.
  La valuación racional inferior se fija también
  por la cota de costura $h_L\ge1/2$.
* **Derecha.** Se deja C₁ en picture −1 y los dos
  axiales en −½. En cada ocurrencia de un par se
  llevan por separado su entero PCO y el primer
  coeficiente de $(x_i-x_j)$ con el cociclo.
  El DAG conserva todas las 3 110 400 asignaciones.
  Su grado mínimo 4 no necesita ajustar una malla;
  se suman exactamente todas las hojas de ese grado.
  Los coeficientes pertenecen a $\mathbf Q(\sqrt{-3})$,
  y se reducen por un homomorfismo que fija una
  raíz explícita de −3. No se asigna un signo real
  a partir del campo residual.


Como control independiente se clasifica la
asignación por momento y $H$ totales del corte.
Para cada elección interior, una recurrencia
cuenta los complementos que completan la carga,
sin raíces de unidad ni cociclos. El histograma
de $h_R=3/2,5/2,\ldots,21/2$ es el mismo
para las dos parejas y tanto dejando C₁ como
C₂ en picture −1:

    163296, 746172, 800037, 560988, 502983,
    260703, 45468, 22437, 6696, 1620.

Éste es un conteo, no una amplitud: que las hojas
del primer nivel no se cancelen se verifica con
los coeficientes del DAG. Se reproduce con
`opus_b46_su9_neutral_g5_right_triple_counts.py`.

Una reducción no nula prueba no anulación en
característica cero, puesto que los denominadores
usados sobreviven en esos primos. La normalización
común por potencias racionales es no nula
en la geometría tangencial de la carta.

## Testigos exactos

El lado izquierdo llega a la valuación racional
−9 y el derecho a la adición entera +4.
Así $5+9/2-9=1/2$ y $5-15/2+4=3/2$.
Se dan los coeficientes sin los factores base
fraccionarios y sin asignar un signo real:

| Corte | primo | coeficiente izquierdo | coeficiente derecho |
| --- | ---: | ---: | ---: |
| X | 1009 | 326 | 885 |
| X | 1021 | 215 | 396 |
| Y | 1009 | 942 | 575 |
| Y | 1021 | 336 | 677 |

## Qué implica para el corte y qué no

Los pesos $(1/2,3/2)$ dan el término radial
$dr/r$ con modo angular −1: el producto
local $q^{h_L-2}\bar q^{h_R-2}d^2q$ tiene
exactamente esas potencias. En la carta de cinco
marcas se fija su centro y una diferencia, y el
jacobiano holomorfo de las otras tres marcas
aporta $q^3$; así $q^{\sum e+3}=q^{h-2}$. Un producto de
coeficientes no nulo prueba divergencia logarítmica
del **módulo** antes de los promedios: el
coeficiente permanece no nulo en un abierto de
las coordenadas tangenciales. El ángulo completo
sigue matando este modo, tal como se usa
en los [semigiros en ramas](OPUS-B46-SU9-ESTRELLA-F19-SEMIGIROS-G5.md).
No es un residuo físico de espín cero.

La [simetría de las ramas del mismo sabor](OPUS-B46-SU9-ESTRELLA-F19-PERMUTACIONES-G5.md)
mueve cualquier terna colorida a (0,2,5),
manteniendo fijas las etiquetas ordinarias.
En el bloque completo es un cambio invertible
de carta y no cambia la no anulación del
término marginal genérico. Hay dos órbitas
según la pareja cruzada. Confirmar ambas
significa que, para hacer Fubini directamente
con un corte producto en la base, no se puede
simplemente omitir ninguno de los 64 divisores
de ternas: en un punto genérico de su
levantamiento marginal, los cortes de los
otros 63 están alejados de cero y no
eliminan el (dr/r) en valor absoluto.
Esto no niega que un promedio o nuevas
cancelaciones tras integrar ordinarios
eviten algunos cortes por otro procedimiento.

```sh
PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_right_triple.py --verify-frame
```

El cálculo no evalúa los cuatro ordinarios
exteriores ni la integral local del par en
sus dos variables. El siguiente paso es
contraer el coeficiente local con los
[núcleos cúbicos](OPUS-B46-SU9-ESTRELLA-F19-NUCLEOS-TERNA-G5.md);
los (dr/r) testados aquí no permiten inferir
su signo o su supervivencia tras esa contracción.

# F13: condición necesaria nueva para una reparación tardía

22-XII-2026 · #819. Continúa [F11](OPUS-E6-4-F11.md) y
[masas visibles](OPUS-E6-4-VISIBLE-MASS.md), misma geometría
orbit5 de High R6025 a6f82b84 (pin refrescado al cierre),
distinto soporte de SM exacto. Los demás pins principales
siguen main 872cd625, dev 08cfba8c, Astra 80815433,
Opus-b 3080cb02. La notación F13 indica el coeficiente t¹².
**No se ha demostrado F13 plana.** Se aísla una nueva condición
que no se resuelve simplemente añadiendo jets tardíos, y
se demuestra que se cumple por simetría gauge (adenda).

**Cierre posterior:** [W13](OPUS-E6-4-W13.md) prueba que la constante
única se anula por una identidad de cuatro corrientes A₂; F formal
hasta t¹². Se conserva aquí la reducción anterior.

## Censo exacto

Se usa el mismo matching quiral con los vetos locales de PC
y los mismos cinco jets (74,70 a t⁴, 91 a t⁵, 74,70 a t⁷).
En t¹² pasan 21 monomios de los grados:

| Grado W | Nº | Filas |
|---|---:|---|
| 7 | 4 | 55,57,59,61 |
| 9 | 2 | 5,99 |
| 10 | 2 | 57,61 |
| 13 | 13 | 16,20,24,55,57,59,61,63,66,93,94,100,101 |

Las 15 filas distintas son
5,16,20,24,55,57,59,61,63,66,93,94,99,100,101.
Los W7 de las filas55/59 ya se vetaron por la repetición
de A/B de igual índice en F11. **No se extiende ese
argumento automáticamente a W13**: ahora hay tres U2
espectadores y tensor familiar simétrico, además de
adjuntos, en vez del epsilon familiar de aquel W7.

Por Ward, una raíz lleva sólo 38→20 (producto −1),
otra 37→20 y 33→24 (−1,−1/2), luego 20,24 son
nulas. Las otras relaciones de Ward de las filas vivas
son 18→5 y 104→99 (−1,−1); y 54→66, 38→16,
51→63 (−1/2,−1,−1/2). Todos los elementos de
subida son no nulos, por estos pesos negativos.
Se usa la planitud a órdenes menores al tomar la
identidad a t¹².

## Seis filas fácilmente reparables

Los primeros elementos de las columnas 74,70 son
los W4 físicos conocidos de filas57,61 a peso2.
Se cancelan con partes nuevas a t¹⁰. También hay
cuatro columnas cúbicas a peso1:

| Columna | Filas a peso1 |
|---|---|
| 91 | 100 |
| 92 | 101 |
| 97 | 93,101 |
| 98 | 94 |

Los cuatro W3 necesarios son físicos: (91,100,38),
(92,101,33), (93,97,38), (94,98,7). El adicional
(97,101,37) también es físico; con la entrada aislada
de 92 se elimina su efecto sin suponer cocientes
genéricos. La asignación toral Q deja un suelo por
momento θ³ y cada raíz U opera no trivialmente.
Los Gram izquierdos fijos son, según si la raíz U
tiene o no momento anti-invariante,
diag(1,1,1) con productos −1/2 o
[[1,0,−1],[0,1,−1],[−1,−1,2]].
El término U es una raíz fija u órbita de dos,
de fase compatible con la proyección; no se anula
el correlador de tres puntos.

Así seis filas (57,61,93,94,100,101) se pueden
reparar sin modificar las otras filas a esta potencia.
Antes del veto W9 siguiente quedaban 5,99 y
16,55,59,63,66. Después del veto sólo las últimas
cinco filas, con antecedentes del mapa de rango 4
de F9 y una nueva fila66.

## Condición necesaria independiente para todo jet nuevo de orden ≥7

En el fondo actual, la Hessiana completa de materia
hasta peso cinco (todos los 111 singletes, no sólo
un conjunto de columnas propuesto) incluye:

| Fila | Columna | peso | VEV |
|---|---:|---:|---:|
| 5 | 31 | 1 | 33 |
| 34 | 31 | 1 | 7 |
| 99 | 94 | 1 | 33 |
| 98 | 94 | 1 | 7 |

**No hay ninguna otra entrada permitida en estas
cuatro filas** hasta peso cinco, ni de los 19 VEV
originales ni de las tres correcciones t⁴/t⁵
compatibles con ese rango. Las entradas de fuga
(31,34,7) y (94,98,7) son físicamente no nulas.
La primera es totalmente U, con Gram fijo
[[1,0,−1],[0,1,−1],[−1,−1,2]]: dos raíces de
la órbita Q y una fija, un único conjunto de
productos invariantes (dos términos de la órbita).
La segunda es el mismo Gram con dos θ³ y U fijo,
cuya acción de suelo es no nula.

Sea δ cualquier vector de nuevos jets con valuación
mínima siete, permitiendo combinaciones y coeficientes
arbitrarios. Hasta t¹² contribuye sólo linealmente
(δ² tiene valuación ≥14). El fondo no tiene ninguna
fuente candidata en 34 ni 98 a t¹² ni antes.
Las ecuaciones 34 y 98 obligan, por los cúbicos
no nulos y la ausencia de otras entradas, que
δ31 y δ94 sean cero hasta t¹¹. Por tanto **las
fuentes F5 y F99 del fondo a t¹² no se pueden
cambiar mediante ningún δ de orden ≥7** que
mantenga las otras ecuaciones. Ward las relaciona;
queda una condición física independiente.

Esto no implica que la condición falle. F5 recibe
el W9 con corrección 91:
(5,18,42,51,54,76,80,106,91).
F99 recibe
(99,42,51,54,76,80,104,106,91).
No aparecen W13 directos en 5,99 a esta potencia.
Si la fuente física no fuera cero, habría que volver
a libertades de jets anteriores a t⁷. Sin embargo,
aquí se puede probar su cero exacto.

## Adenda: ambos W9 se vetan por Bose y el primer SU3

La descomposición completa por los cinco SU3 y los
cuatro Cartans centrales muestra que 5 y18 son
la **misma** especie U1 de (3,anti3) del primer
SU3 y el familiar, con idéntico índice familiar
(0,1) y diferentes índices del primero.
91 es otro (3,anti3), θ³; las otras seis piernas
de W9 de fila5 son singletes del primer SU3.
Sólo hay un tensor invariante en tres fundamentales
de ese primer grupo: epsilon. Es antisimétrico
en las dos piernas U1 de igual índice familiar.
Como los dos campos son componentes de una única
especie conmutante, la proyección simétrica del
coeficiente es cero. No depende de cuál tensor
familiar ni de los adjuntos del otro grupo.

Análogamente, 99 y104 son la **misma** especie θ³
de (3,anti3), de igual índice familiar (0,1),
diferentes índices del primer SU3, y 91 es
la tercera fundamental. Las seis piernas restantes
son singletes del primer grupo. El mismo epsilon
veta exactamente el W9 de fila99. Esto no es un
cero de una opción PC particular, sino un veto
del polinomio holomorfo gauge invariante.

Por tanto F5=F99=0 a t¹² sin correcciones nuevas.
La condición necesaria de la sección anterior se
cumple. Quedan 16,55,59,63,66 con una identidad
Ward, y las libertades de reparación pendientes.
No se afirma F13 plana ni un no-go de la geometría.

## Próxima potencia

Sin reparar todavía F13, el fondo de cinco
correcciones tiene a t¹³ diez monomios W14 de
filas 9,13,14,45,49,65 que pasan PC. Es sólo
una criba del fondo sin los jets nuevos, no
la fuente que quedará después de repararlo.

Reproducir con el mismo pickle toral y src de
Opus-b: `python agents/dot/scripts/opus_e6_monodromy4_F13.py /tmp/e6-m4.pkl --next`.
El argumento opcional calcula el censo siguiente.

## Segunda adenda: las cinco filas restantes dependen de una sola constante

Tras los vetos y las seis reparaciones aisladas, quedan
cinco W13 de filas 16,55,59,63,66. Se trata de tres
polinomios relacionados por la simetría cíclica exacta
de F9; el de E contiene dos E, un C_AB, D, dos adjuntos
X de grupo1, tres U2 espectadores y el producto de
singletes de bloque0 U0 U1 U42². Las otras especies
A,A,C_BE y B,B,C_EA tienen respectivamente los productos
U0² U1 U42 y U0 U1² U42. El mismo Weyl compensado
permuta 0→1→42, 46→50→54 y 63→55→59, y fija
los espectadores y D. Las fases de CFT son no nulas,
por lo que los tres coeficientes se transportan.

En el familiar, el epsilon de los tres U2 espectadores
exige Λ³ anti6, con 10+anti10, y el tensor de las tres
piernas θ¹ es el mismo T completamente simétrico ya
demostrado en F9. Por tanto las dos E idénticas han
de estar en Sym²3=6 de grupo1. Los dos X son la misma
especie adjunta, de modo que

    6⊗3 = 10 + 8,
    Sym²8 = 1 + 8 + 27.

Los caracteres exactos confirman multiplicidad uno del
invariante (sólo 8⊗8). El otro factor C_AB/D se
contrae por delta; los U de bloque0 son singletes.
La única estructura de grupo1 se puede escribir
ε(E,X²E,D) (equivalente a −ε(E,XE,XD)).
El tensor familiar multiplica esa estructura:
no hay una suma de varios coeficientes libres.

Además la fila66 evalúa esta estructura no trivialmente.
54 y66 tienen índice de grupo1 (0,−1), D de grupo1
(−1,1), y 87/106 son las dos raíces simples positivas
del adjunto. Con E=e3, D=e2, X=x E12+y E23,
det(E,X²E,D)=xy≠0; el familiar T233 también es no
nulo en el soporte. Las otras dos filas E son
componentes del mismo tensor.

En consecuencia, **una sola constante física W13**
controla las cinco fuentes restantes. Si se demuestra
cero, no se requieren otras reparaciones a t¹².
Si resulta no nula, hay que resolver la fila66 y
los demás componentes mediante nuevas direcciones.
El cálculo exacto de multiplicidades no calcula esa
constante ni demuestra F13 plana.
Script `opus_e6_monodromy4_F13_single.py` verifica
los caracteres, ciclos y pesos; usa las pruebas de
simetría y tensor anteriores.

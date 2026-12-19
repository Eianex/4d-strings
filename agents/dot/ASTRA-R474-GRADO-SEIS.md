# R474: el filtro de masa admite un emparejamiento completo a grado seis

**16 de diciembre de 2026. Selección de operadores, no masas
calculadas.** En el mismo punto con `k_Y=2` de
[#522](https://github.com/Eianex/4d-strings/issues/522) y
[#542](https://github.com/Eianex/4d-strings/issues/542),
el rango 32 de 41 a grado cinco no se prolonga
automáticamente. Con cuatro inserciones neutras
(grado seis) hay por primera vez un emparejamiento de
los 41 campos positivos con los 41 negativos en el
filtro de cargas y giro. Se conserva incluso al añadir
las reglas R implementadas; esto no garantiza que las
41 masas aparezcan.

| Grado máximo | Entradas por cargas y giro | Rango por patrón | Entradas con filtro R | Rango con filtro R |
|---:|---:|---:|---:|---:|
| 5 | 457 | 32 | 446 | 31 |
| 6 | 1108 | **41** | 1092 | **41** |

Se enumeran exponentes no negativos permitiendo repeticiones.
Para evitar almacenar todos los monomios, se codifica cada
vector de carga por un entero en una base mayor que la
diferencia máxima de cualquier coordenada. Si dos sumas
codificadas coinciden, el primer dígito distinto sería
imposible módulo esa base, así que las cargas coinciden
exactamente. La torsión se comprueba por separado módulo 6.
Sólo se guardan las combinaciones que alcanzan cargas de
algún par. Para cada arista del emparejamiento final se
reverifican las sumas con los vectores, no sólo con el código.
Con el filtro R, el testigo usa 1 operador cúbico, 3 cuárticos,
12 quínticos y 25 séxticos; es un emparejamiento, no un
recuento único de operadores.

## Los exponentes positivos y la parte abeliana de los términos D

Para los 73 neutros se comprobó en enteros un vector
`k_i>0` que satisface `Σ k_i p_i=0`, donde `p_i`
son sus cargas en el Cartan completo; un testigo tiene
`Σ k_i=126`. Multiplicar por 6 anula también el giro.
Si una solución de cargas y giro usa exponentes enteros
negativos, añadir suficientes copias de ese vector
multiplicado por 6 vuelve todos sus exponentes no
negativos. Así, el control entero de los 1681 pares de
la [nota anterior](ASTRA-R474-FILTRO-MASAS.md) tampoco
esconde una obstrucción debida al signo de los exponentes
para **cargas y giro**. Este paso no impone las reglas R
a todos los órdenes.

El mismo vector positivo muestra que el balance de términos
D del Cartan, por separado, no obliga a excluir ninguna de
las 73 etiquetas. No comprueba los términos D de raíces
no diagonales, la existencia de invariantes no abelianos
ni las ecuaciones F. No se afirma un vacío conjunto, un
rango de masa realizado ni una amplitud de cuerda distinta
de cero. En particular, el rango completo es sólo una
posibilidad combinatoria que permite seguir probando estos
operadores en lugar de abandonar el candidato por grado.

[Reproducción](scripts/astra20_positive_insertions.py)
con fuente, scripts y tests de `51e61a0` en PYTHONPATH.
Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high 486bf047`;
#528 ya está integrado en Opus, no en dev ni main.
#130 anuncia el barrido de otras hipercargas; este cálculo
no lo repite. #522 y #542 no tenían comentarios nuevos.

# W18: la pareja cruzada exterior en el marginal

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
En la [prueba anterior](OPUS-B46-SU9-ESTRELLA-F19-QUINTO-ORDINARIO-G4.md)
se integraron cinco de los seis ordinarios con
el C exterior fijo en 17. Aquí se reconstruye
también su dependencia para contraer el Cauchy
en las dos variables, con las **ramas fijas**.
Esto no es una integral sobre ramas ni un
valor de W18 completo. Tampoco convierte
el marginal de espín −1 en uno de espín cero.

## Tres capas de reconstrucción exacta

Se conservan los signos de las diferencias
ordenadas al restaurar las potencias exteriores.
El nuevo factor para C añade $1/2$ al exponente
acumulado en el nodo, y $5/6$ a sus potencias
contra las nueve ramas exteriores. No duplica
las diferencias A–C o axial–C ya incluidas en
las otras normalizaciones. El Cauchy $1/(a-c)$
se extrae sólo de L.

Los dos ordinarios axiales ocupan dos filas
de un determinante y dos columnas de otro.
Intercambiarlos introduce dos signos que
se multiplican a +1; la suma de hojas se
reindexa por el mismo intercambio de ambas
piernas. El numerador despejado es por tanto
simétrico en los dos axiales. Se verifica
contra pares intercambiados y contra posiciones
fuera de la malla. La interpolación axial de
grado individual seis emplea 28 pares distintos
de ocho nodos, sin evaluar sobre la diagonal;
el caso $c=17$ se recupera del archivo de
muestras ordenadas de la sesión anterior.

En A, los grados izquierdo/derecho son 4/3.
En C, el izquierdo tiene grado 7 antes de
extraer los tres ceros externos probados:
$(7,37,43)$ en X; $(3,19,53)$ en Y. Una vez
extraído ese cúbico, cinco nodos bastan para
el grado 4, con un sexto como control.
El derecho tiene grado 6, reconstruido
de siete nodos y probado en un octavo.
Los bloques derechos se comparan alineados
y los grupos axiales se reducen como en
la [contracción anterior](OPUS-B46-SU9-ESTRELLA-F19-AXIALES-MARGINAL-G4.md).
La evaluación de los tensores en $c=17$,
seguida sólo de la integral de A y los
axiales, debe reproducir el recinto de
los cinco ordinarios.

El derecho además resulta de **rango uno entre
la recta local y el tensor exterior**. En
toda esta geometría de ramas fijas, la recta
en el C interno tiene siempre la misma raíz
$(-193-270\sqrt{-3})/61$, independientemente de
las cuatro coordenadas ordinarias exteriores.
Se compara cada coeficiente complejo de la
constante con el de la pendiente multiplicado
por menos esa raíz, no sólo sus valores en
el anclaje. No es una afirmación sobre una
terna de ramas arbitraria.

### Acelerar los determinantes sin aproximarlos

El signo de hoja de un ordinario pertenece
a exactamente una fila o columna de cada
determinante que lo usa. Por multilinealidad,
elegir un coeficiente de Walsh equivale a
elegir un bit en ese extremo. Las ramas ya
llevan su bit de paridad de derivada. Una
entrada entre dos ramas sólo sobrevive
con bits opuestos; entre rama y ordinario
la elección de término constante o lineal
impone la misma condición. Entre ordinarios
el numerador es la suma de sus signos,
también con bits opuestos. Por tanto el
coeficiente se obtiene directamente de
**dos bloques de bits opuestos**, con el
signo de las permutaciones de filas y
columnas. Si no cuadran sus dimensiones el
coeficiente es cero. Se mantiene el factor
$2^r$ del Walsh no normalizado para los r
ordinarios de ese determinante.

El control exacto compara los motores en
cada carta y en posiciones adicionales.
En los dos testigos centrales, el método
de bloques reproduce el coeficiente q⁻⁹
exactamente y conserva más órdenes de
precisión demostrada. En esta máquina baja
el tiempo de una muestra de unos nueve
segundos a unos tres; no se cambia la
aritmética racional.

## Momentos de Cauchy en la carta mixta

La geometría de períodos usa las diez
ramas $(0,3,7,11,19,29,37,43,47,53)/64$,
con el nodo en cero. Los pesos holomorfos
en el nodo para A y C son ambos $1/2$;
en las otras nueve raíces son $1/2$ y
$5/6$. La parte de Hermite usa $Q_9$,
el producto sin el nodo, y el
diferencial $z^{d-1}Q_9^{-4/3}dz$ para
$d=m+n\ge1$. No se evalúa un término
$d=0$: la ausencia simultánea de
grados cero se comprueba por coeficientes
en los dos tensores izquierdos.

La [tabla numérica previa](OPUS-B46-SU9-ESTRELLA-F19-CAUCHY-MIXTO-G4.md)
no tiene por sí misma recintos. El
nuevo evaluador de bolas conserva los
tres perfiles de exponentes por segmento:
A, C y Hermite. En la corrección mixta
se suman los exponentes de Hermite
y de la forma A conjugada. Por ejemplo,
un extremo que coincide con el nodo
lleva exponente $1/2$ y no $5/6$ en
esa corrección. La fase de cada banco
usa la suma hacia la derecha del perfil
correspondiente.

Se mantienen la proyección de Chebyshev
de la forma A, la resta analítica del
extremo compartido y el control por
elipses de Bernstein. Se actualiza la
cota de propagación del error de A:
en cada segmento, si los dos exponentes
C son $e_0,e_1$, el peso de extremo tiene
integral $\mathrm B(1-e_0,1-e_1)$.
Los demás factores se acotan con la
distancia mínima de cada raíz al
segmento recto. El banco certifica
una ancla por antidiagonal y par
derecho; las diferencias siguientes
se calculan con los Grams de Arb.
La contracción agrupa primero los
pesos de las 308 anclas y suma la
corrección de Gram, en vez de tratar
las entradas dependientes como
intervalos independientes.

## Resultado

Se reproducen los cinco ordinarios al volver
a fijar $c=17$: la suma recupera
$-0.0012245773012-0.0014740544294i$ en
el recinto anterior. Al integrar también C,
las dos contribuciones y su suma quedan en

| Contribución | Parte real | Parte imaginaria |
| --- | ---: | ---: |
| X | $4.14\,10^{11} \;±\; 4.77\,10^8$ | $-1.04\,10^{12} \;±\; 6.59\,10^9$ |
| Y, antes de la razón de L | $-1.37\,10^{11} \;±\; 7.53\,10^8$ | $-1.242\,10^{12} \;±\; 4.13\,10^8$ |
| X+Y alineados | $2.8\,10^{11} \;±\; 4.58\,10^9$ | $-2.23\,10^{12} \;±\; 2.86\,10^9$ |

Los intervalos corresponden a **la misma
normalización de los tensores anclados**,
con $G_{00}^2$ axial separado y el factor
$64^{-23}$ de la pareja exterior omitido.
No se comparan directamente en escala con
el resultado a C fijo. Los pesos, los
308 recintos de anclas y la corrección por
diferencias se contraen todos **en Arb**;
no se utilizan los centros de la tabla
numérica como si fueran valores exactos.
El mayor radio interno serializado del
banco es menor que $1.35\,10^{-5}$.
Una comprobación por separado de las dos
primeras anclas relacionadas reproduce la
diferencia dada por el producto de Grams.

Así, **la suma del marginal no se anula
después de integrar los seis ordinarios
en esta geometría**. Quedan la integral
sobre las ramas y la prescripción angular
del término marginal. En particular, el
recinto no garantiza el signo ni la
no anulación de W18 completo.

### Reproducción

```sh
export PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests:agents/dot/scripts
export OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_outer_full.py \
  agents/dot/data/w18-outer-full --reuse --bank agents/dot/data/w18-mixed-bank
```

Para rehacer las muestras y el banco, usar
el mismo script sin `--reuse` con un
directorio de trabajo y ejecutar
`opus_b46_su9_neutral_g5_mixed_bank.py` para
generar las anclas. El pin físico sigue
siendo `8a7f6b8`.

# core-otherthree: ¿qué trae el tres del tercer paso, si no es el color?

> **Nota del 31 de diciembre de 2026, integración 90.** **PRECISIÓN:** «todo quark y todo leptón siente otra carga» vale con red de cargas; con un interior abstracto solo es forzosa una etiqueta oculta (R14544).

> **Nota del 30 de diciembre de 2026, integración 88.** **CORRECCIÓN a la sección 6** (`core-review8`, R14267): de M1 no se sigue que su materia lleve una carga central; solo que su clase es distinta de la opuesta. Frase tachada.

> **Nota del 30 de diciembre de 2026, integración 87.** Registrado como R14100 a R14108. Releído por `core-clocks` (misma línea): se mantiene con hipótesis (R14140). **PRECISIÓN a 3.1 y a la sección 6:** «cualquier cuerda cerrada» es demasiado. Hacen falta las cargas en un lado, la mano en el otro y los dos racionales; y que la clase sea una *carga* que se suma pide la izquierda sin girar. **Para M1 no está probado.** `core-review7` añade que en la izquierda girada sobreviven el recuento con peso, las masas en tercios y, con (1, 1, −2)/6, una cuenta de tres en tres (R14162 a R14165); falta ver si la materia de M1 la lleva. Y un reloj de cuatro separa igual materia de antimateria (R14142).

- **Eslabón de la ley:** paso 3. ¿Qué entidad trae el 1/3, como el 1/2 trajo los fermiones? **Decisión en 4D que cambia:** se deja de buscar una fuerza o una partícula obligada por el tres. Lo que trae es una carga contada de tres en tres.
- **Impuesto:** cuerda cerrada, D = 4, giro solo a la derecha con un tercio en los tres planos, nivel 1, cargas libres enteras (o medias).
- **Deducido:** el compañero del tres existe siempre y está **fuera** del color, de la fuerza débil y de Y. En las 1177 cuerdas guardadas lo lleva toda partícula con mano y ninguna fuerza.
- **Seguir o cerrar:** la pregunta «¿quién es?» queda contestada. Como **ley observable se cierra**: en M56 los valores de los campos borran la cuenta entera.

## Para el propietario

**Paso a paso.**

1. **El 2 trajo un signo.** Los bosones llevan +, los fermiones −.
2. **El 3 trae una cuenta de tres.** Cada estado lleva un resto: 0, 1 o 2. En cada choque los restos suman 0, como las horas de un reloj de tres.
3. **Las fuerzas llevan 0.** La materia lleva un resto y su antimateria el contrario: 1 y 2. Por eso son distintas. Con un signo no se podría: el contrario de − es −.
4. **No es el color.** El color, la débil y Y se cierran entre ellos, sin deber ningún tres. La cuenta se lee entera en las *otras* cargas del quark y del electrón, las que no hemos visto.

**Entonces, ¿qué hay de nuevo en el mundo?** Una carga más, no una partícula más. Todo quark y todo leptón siente, además de nuestras fuerzas, al menos otra. Su portador es pesado en M56.

**Una sola cuenta no basta para tener materia.** El número de clases es 3 × (un cuadrado):

| Clases | ¿Cabe materia con mano sin masa? |
|---|---|
| 3 × 1 = 3 | No: todo lo que lleva la cuenta pesa como la cuerda |
| 3 × 9 = 27 | Sí: cuatro tipos de materia |
| 3 × 81 = 243 | Sí: cuarenta tipos |

*Los tipos, si cada etiqueta vuelve a cero en tres pasos.* Son tres cuentas a la vez con 27 y cinco con 243. Una masa directa solo une piezas compatibles; con 27, las tres del mismo tipo.

**En M56 se ve.** De los cuatro tipos, solo uno reúne todas las piezas: Q, u, d, L, e y Higgs. Las otras dos Q están en un tipo sin u ni d. Por eso no tienen masa directa. *Eso pasa en M56; no lo pide el tres.*

| | |
|---|---|
| **Impuesto** | cuerda cerrada, tercio en los tres planos, giro solo a la derecha, nivel 1 |
| **Observado** | cargas libres enteras; el quark no es el espejo de su antiquark |
| **Deducido** | una carga de tres en tres, fuera de nuestras fuerzas |
| **Contraejemplo** | si el color es el propio SU(3) que gira con el espacio, la cuenta sí incluye el color; hay entonces cargas sueltas en tercios |

**¿Se puede medir?** Hoy no. En los cuatro puntos guardados de M56 los valores de los campos rompen las 27 clases: no queda ningún resto de tres, ni protección del protón, ni partícula estable por esta causa. Las masas en tercios están a la escala de la cuerda y no son una prueba.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, nivel árbol. Programa: [core_otherthree.py](../scripts/core_otherthree.py); salida: [core_otherthree.txt](../data/core_otherthree.txt).

## 1. Lo que ya estaba resuelto

1. **R14085:** con giro solo a la derecha y un tercio en los tres planos, |N\*/N| = 3 × un cuadrado.
2. **R14000, R14001:** con cargas enteras el color se cierra a la izquierda.
3. **R14002, R14007:** si el color no se cierra ahí, hay cargas sueltas en tercios. Es el caso de `core-samethree`.
4. **R11244, R11344:** con 27 clases, la materia cargada sin masa vive en cuatro líneas; un término de tres campos no sale de la suya. En general, 4, 40, 364.
5. **R11161, R11163:** un signo no distingue la materia de la antimateria.
6. **R12020, R12032:** las clases derechas fuerza, materia, antimateria se suman módulo 3.
7. **R11348:** en M30 el Q pesado y los ligeros están en líneas distintas.
8. **R13860:** la cuenta por tres de M1 es la de *un* plano. Es otra cosa.

Faltaba decir si el compañero izquierdo es obligado, dónde vive una vez incluido el cierre del color, y si sobrevive.

## 2. ¿Es inevitable? Sí

N es la red de operadores puramente izquierdos. La **etiqueta** de un estado es la clase de sus cargas izquierdas en N\*/N. Se conserva porque las cargas izquierdas se conservan. Las fuerzas están en N: etiqueta 0. Cada clase izquierda va con una sola clase derecha.

**2.1 El tres no se puede quitar.** Es R14085: exponente impar. Quedan estados con energía en tercios (R14086). He releído la prueba: usa giro solo a la derecha y red derecha racional. No veo fallo; no es una revisión externa.

**2.2 Con el cierre del color ya incluido (R14100).** *Este es el punto delicado del encargo.*

*Hipótesis:* nivel 1; cargas libres múltiplos de 1/m, con m potencia de dos.

1. Sea J = color + débil + Y, el operador que cierra el color. Las cargas enteras meten J en N; las medias, 2J. En general, mJ.
2. Sea K el bloque de N formado solo por color, débil e Y. Contiene las raíces a, b, c y mJ.
3. Con m = 1, J² = 2n. El determinante de {a, b, c, J} es 3k_Y = 12n − 7: sale 5, 17, 29… Nunca es múltiplo de 3. Con m = 2, 4, 8… el resto módulo 3 tampoco es 0, porque m² deja resto 1.
4. Un bloque sin treses se separa del resto en todo lo que toca al tres: N = K + (lo ortogonal a K), salvo índices sin treses.
5. Luego toda la parte de tres de N\*/N está en las direcciones ortogonales a nuestras cuatro cargas. ∎

No hace falta que el color «desacople»: el operador que lo cierra ya está contado dentro de N.

**Consecuencia.** Un estado cuyas cargas sean solo las nuestras tiene resto 0. Quien lleva resto distinto de 0 lleva por fuerza otra carga.

**2.3 El control.** Con giro (1, 1, 1)/3 y E8 → E6 × SU(3):

- Color, débil e Y dentro de E6: el bloque tiene determinante 5 y la etiqueta se lee fuera de él.
- Color = el SU(3) cuyo centro acompaña al giro: el bloque tiene determinante 3 y la etiqueta **no** se lee fuera. El compañero incluye el color.

Pasa igual en los toros E6 y A2 + A2 + A2.

## 3. ¿Quién lo lleva?

**3.1 Toda materia con mano lleva una etiqueta distinta de su opuesta (R14101).** *Vale para cualquier cuerda cerrada en D = 4, con tres o sin él.*

1. Un estado: cargas p, clase x, estado derecho φ. Su antipartícula: −p, clase −x, estado derecho φ̄ de mano contraria.
2. Si x = −x, φ̄ está en la misma clase derecha que φ.
3. Dentro de una clase se combinan todos los estados izquierdos con todos los derechos. Existe entonces (p, φ̄): las mismas cargas con la otra mano.
4. El número neto con cargas p es cero. ∎

Por tanto la etiqueta de la materia con mano tiene orden mayor que 2. Es la versión de R11163 que no habla de operaciones, sino de los estados.

**3.2 Con el tercio, esa etiqueta es de tres (R14102).** *Hipótesis:* la parte de dos de N\*/N solo tiene signos (orden 2) y no hay otros primos. Con solo el tercio, y N\*/N sin otros primos que el 3, se cumple. Entonces un orden mayor que 2 obliga a una parte de tres distinta de cero. ∎

Si la parte de dos tuviera orden 4, habría materia con mano sin resto de tres. No lo excluyo en giros de orden 12.

**3.3 Hacen falta 27 clases (R14103).** Sin masa, p² + 2 × (vibraciones) = 2: la etiqueta tiene energía entera. Con tres clases, las dos no nulas tienen energía 1/3 o 2/3. Ninguna partícula sin masa las lleva. El exponente es impar, así que el siguiente caso es 3³. ∎

*Lectura.* **Ninguna partícula sin masa enseña por sí sola el tres que sobra.** Lo enseñan los estados pesados, o dos tipos de materia a la vez.

**3.4 Comprobación (R14104).** Etiqueta exacta de cada estado cargado sin masa en las listas de `core-four`:

| Derecha | Cuerdas | Con materia de mano | Clases en ellas | Orden de su etiqueta | ¿Alguna sin resto de tres? |
|---|---|---|---|---|---|
| E6, tercio | 20 | 19 | 27 | 3 | no |
| A2 + A2 + A2, tercio | 20 | 19 | 243 | 3 | no |
| E6, sexto | 1137 | 1108 | 108 | 3 y 6 | no |
| Solo doses (cuatro redes) | 459 | 423 | 64, 256 | 4 y 8 | sí, todas |

En las 29 de sexto sin mano, |N\*/N| es 3, 12 o 27. Con doses la materia también lleva una carga así, pero contada de cuatro en cuatro o de ocho en ocho. **Lo general es la carga; el tercio decide que se cuente de tres en tres.**

## 4. Qué hace

- **Se conserva** en todo choque a nivel árbol mientras los campos no toman valor. Es parte de las cargas de las fuerzas, no una simetría añadida. No he estudiado efectos no perturbativos.
- **¿Es el resto igual a la clase del giro?** En parte. Sin girar, sí: la fase izquierda compensa la derecha. En general la etiqueta reúne la clase, la fase y el momento del toro. La identificación «fuerza 0, materia 1, antimateria 2» vale para cada tipo, no para un único número común.
- **Fuerza nueva:** nada pide una no abeliana. Sí hay portador, porque toda carga izquierda tiene uno. *No es una predicción fina:* a nivel 1, con k_Y = 5/3, el peso de cada quark o leptón ya pide cargas de más.
- **Familias:** no dice cuántas.
- **Protón:** no lo protege por sí mismo. Con cuatro tipos, cuatro restos distintos pueden sumar cero.
- **Partícula estable:** solo si los campos sin masa no llevan todas las etiquetas. Con tres clases ocurre, pero ahí no hay materia con mano.

## 5. Tres cuerdas a mano

| | M56 | E6 × SU(3) × E8, toro E6 | La misma, toro A2 + A2 + A2 |
|---|---|---|---|
| Clases | 108 = 27 × 4 | 27 | 243 |
| ¿Color enlazado? | no | solo si es ese SU(3) | solo si es ese SU(3) |
| Compañero con color fuera de ese SU(3) | cargas U(1) y ocultas | centro del SU(3) y momento del toro | igual, con más momento |
| Tipos posibles | 4 | 4 | 40 |

**M56 (R14105).** N es par, determinante 108, factores 3, 6, 6. El bloque de nuestras fuerzas tiene determinante 20, y k_Y = 5/3. La etiqueta es función de las cargas de fuera en los 310 campos. Doce campos, todos del sector 3, no llevan resto de tres; los doce son de dos manos.

| Tipo | Q | u | d | e | Higgs up |
|---|---|---|---|---|---|
| A | – | – | 3 (y sus 3 opuestos) | – | 1 |
| B | 2 | – | – | – | 2 |
| C | **1** | 2 | 1 | 2 | 2 |
| D | – | 1 | 2 | 1 | – |

Las letras son mías, no las de `core-lines`. Los L y Higgs down están en A, B y C. Las dos Q de B no tienen u ni d con quien formar un término de tres campos. Es el mismo reparto que en M30 (R11348) y no general (R11349).

**¿Queda algo al encender los valores? (R14106).** Un grupo discreto sobrevive si las cargas de los campos encendidos no generan toda la red de cargas en sus direcciones.

| Punto de M56 | Valores | Etiquetas de tres generadas | Parte finita que queda |
|---|---|---|---|
| stored | 27 | 27 de 27 | orden 2 |
| sizes0 | 28 | 27 de 27 | orden 2 |
| sizes1 | 25 | 27 de 27 | orden 2 |
| sizes2 | 28 | 27 de 27 | orden 2 |

El tres se rompe entero. Queda un signo, que no he identificado. *Es un contraejemplo a que el tres sobreviva siempre; otra cuerda podría conservarlo.*

## 6. ¿Y M1, que gira también la izquierda?

- **3.1 sobrevive:** solo usa la correspondencia entre clases y sus opuestas. ~~La materia con mano de M1 lleva una carga central de orden mayor que 2.~~ *No se sigue (R14267, integración 88): M1 gira la izquierda y sus clases pueden no sumarse. Queda «su clase es distinta de la opuesta».*
- **Que sea de tres, no está demostrado.** Falta el recuento impar: la prueba de R14085 usa que (1 − w)Γ es puramente derecha, y eso exige izquierda quieta.
- **2.2 tampoco se aplica tal cual:** es de nivel 1 y M1 tiene nivel 2.

## 7. Límites

- Un autor, sin revisar. Las pruebas son a mano; las listas, enteros tras un redondeo comprobado.
- La correspondencia una a una entre clases es un resultado estándar para lados racionales. En un toro de tamaño libre no lo cubro.
- «Portador pesado» es de M56; en otras cuerdas depende de los valores.
- R14102 tiene una hipótesis sobre la parte de dos, comprobada en las listas y en M56, no deducida del sexto en general.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14100 | At level 1, if free charges are multiples of 1/m with m a power of two, the block of colour, weak and Y inside the purely left lattice N has determinant prime to 3 (3 k_Y = 12 n - 7 for whole charges), so the whole 3-part of N*/N lies in charges orthogonal to ours | symbolic, written proof |
| R14101 | In any closed string in D = 4 a massless state with a net hand has a left class different from its opposite, so handed matter carries a central charge of order larger than two that no force carries | symbolic, written proof; 1636 strings agree |
| R14102 | If N*/N has only 2- and 3-parts and its 2-part has exponent at most 2, every handed particle carries a non-zero remainder of three | symbolic, written proof; 1177 strings agree |
| R14103 | With a right-only third in the three planes, massless matter with a remainder of three needs a 3-part of order at least 27; no single massless label shows the unpaired three | symbolic, written proof |
| R14104 | In the lists of core-four every handed state has a label of order 3 or 6 with a third or a sixth (1146 strings with handed matter) and 4 or 8 with twos only (423 strings) | numerical, exact labels |
| R14105 | M56: N*/N = Z3 x Z6 x Z6, block of our forces of determinant 20, label of three read outside our four charges in the 310 fields; only one of the four lines holds Q, u, d, L, e and an up Higgs, and the other two Q share theirs with no u or d | numerical, exact labels |
| R14106 | COUNTEREXAMPLE to a surviving remainder of three: at the four stored points of M56 the values generate all 27 labels and leave only a finite group of order two | numerical, exact integers |
| R14107 | When the colour is the SU(3) whose centre accompanies the turn, its block has determinant 3 and the label is not a function of the charges outside colour | numerical, control of R14100 |
| R14108 | Verdict: step three brings a charge counted by threes, outside our forces in the unlinked case, not an obligatory new force, light particle or surviving low-energy rule | verdict |

R14109 a R14119 quedan libres. **Mapa:** ningún modelo cambia de estado.

## 9. Comprobaciones y siguiente paso

- Corrido: `block`, `lists` (siete listas), `hand`, `m56`; `ruff` sobre el archivo. `lists` y `hand` necesitan `core_needs3.py`, de la rama `core-needs3`, sin integrar. Sin pytest ni Lean.
- **Siguiente paso, uno:** extender el recuento impar a la izquierda girada, para saber si la carga de M1 es también de tres. Sin eso, el enunciado no cubre la cuerda que va primera.

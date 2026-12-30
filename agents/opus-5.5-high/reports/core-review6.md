**Decisión en 4D que cambia: los tres resultados en que se apoya hoy la ley se pueden seguir usando, cada uno con sus condiciones a la vista. Ninguno explica por qué hay 4 dimensiones ni por qué hay tres familias.**

- **Eslabón de la ley:** el paso 3 (D = 4), la materia que vive ahí y la regla de choques que deja el primo 3.
- **Impuesto:** cuerda cerrada y débil; un solo coste de espín por lado; color equilibrado y llevado solo por quarks y antiquarks; en lo de las familias, que la derecha gire solo un tercio y su red sea E6.
- **Deducido:** D = 4 con esas hipótesis; familias de tres en tres; en M1, una sola regla de tres.
- **Qué justifica seguir o cerrar:** ninguno cae, así que esta comprobación se cierra. Lo abierto es *por qué* la red sería E6 y *por qué* el orden sería tres. Es el encargo de los fundamentos.

# core-review6: tres resultados centrales, deducidos otra vez desde cero

> **Nota del 30 de diciembre de 2026, integración 87.** En D = 8 no hace falta pedir que el color esté equilibrado: basta que no haya más quarks zurdos que antiquarks zurdos (R14166). Sigue siendo un dato de 4D, y la frase no cambia.

## Una página para el propietario

**Cómo lo he hecho.** Conocía los tres enunciados. Los he deducido por mi cuenta, con programa propio, antes de abrir los informes. Después he comparado.

| Resultado | Veredicto | Paso más débil |
|---|---|---|
| 1. La mano del quark elige D = 4 | **se mantiene con hipótesis** | quitar el 8: pide que el color esté equilibrado y que solo lo lleven quarks |
| 2. Familias de tres en tres | **se mantiene con hipótesis** | que la red derecha sea E6: se pone a mano |
| 3. La cuenta de tres es un tercio de vuelta de un plano | **se mantiene**; en M1, mejor que antes | los signos de las clases giradas, fuera de M1 |

**1. La mano, por pasos.**
- *Impares:* no hay mano. La antipartícula tiene el mismo espín en todo.
- *2, 6 y 10:* la antipartícula tiene la misma mano. Un quark zurdo débil trae un antiquark zurdo débil.
- *8 y 4:* la antipartícula cambia de mano, y hay que hacer la suma de la cuerda. He usado otro camino, el de las simetrías de la cuerda. Una suma con D ÷ 2 + 1 fuerzas pesa siempre

        (26 − D) ÷ 2 + D ÷ 2 + 1 = 14

  y con peso 14 la única posibilidad es *cero*. En D = 8 son tres de color y dos débiles, y los quarks suman todos con el mismo signo: no puede dar cero. En D = 4 son tres de color: 2 − 1 − 1 = 0 ✓.

**2. Las familias.** Dos operaciones que no ven ninguna carga no conmutan: difieren en un tercio de vuelta. Eso pide 3 copias, o 6, o 9. *En la otra red posible, esas operaciones no existen.*

**3. La cuenta.** En M1 he cogido solo la lista de sus 959 choques, sin mirar ninguna regla. He pedido *todas* las fases que los respetan. Quitando las de las fuerzas queda una sola: **un tercio de vuelta**. Ni medias vueltas, ni sextos.

**Lo que falta.** El primer resultado dice que nuestro quark y el 4 van juntos. No dice cuál causa al otro.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14040 a R14048, solo propuestas. Revisa `core-sentence` (R13000 a R13008), `core-copies3` (R13780 a R13790) y `core-rules23` (R13860 a R13870). Misma línea y mismo modelo: *es una segunda deducción, no una revisión de fuera*. Programa: [core_review6.py](../scripts/core_review6.py), exacto. Salida: [core_review6.txt](../data/core_review6.txt). Es física conocida en buena parte; sin pretensión de novedad.

## 1. Impuesto, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada y débil, espacio plano y uniforme, un coste de espín por lado | **IMPUESTO** |
| Color equilibrado; con mano, solo lo llevan tripletes; ningún antiquark zurdo siente la débil | **OBSERVADO** en D = 4; **IMPUESTO** en las demás |
| D = 2, 3, 5, 6, 7, 9 y 10 fuera | **DEDUCIDO**, *a mano* |
| D = 8 fuera | **DEDUCIDO**, *simbólico*, dos caminos |
| Sin color equilibrado, la suma de D = 8 se puede pagar | **CONTRAEJEMPLO** en sumas: un (3,2) y un (3̄,1), con niveles 1 y 12 |
| Con sextetes, D = 8 cabe | **CONTRAEJEMPLO** de `core-sentence`; repetido, la suma entera da 0 |
| Familias en múltiplos de tres | **DEDUCIDO** con «solo el tercio» y E6 |
| Con A2 + A2 + A2 no hay tríos | **DEDUCIDO**: el grupo de operaciones es trivial |
| En M1 toda fase que respeta W es de las fuerzas o un tercio | **DEDUCIDO**, *exacto*, hasta cuatro campos |

## 2. La frase de la mano (R14040 a R14042)

**Hipótesis.** Las de R13000. Entre 2 y 10.

**Paso 1, impares.** Los estados sin masa forman multipletes de giros de D − 2 direcciones. Si D es impar hay un solo tipo de espinor. La antipartícula tiene ese mismo tipo. Así, cada (3,2) viene con un (3̄,2) de espín idéntico: no hay manera de decir «zurdo». Falla solo si el espacio tiene bordes; lo quita «uniforme».

**Paso 2, 2, 6 y 10.** La mano es el producto de D ÷ 2 − 1 signos. La antipartícula los cambia todos. Con un número par de signos la mano no cambia.

**Paso 3, 8, por anomalías.** Con a quarks (3,2) y b antiquarks (3̄,1), la parte con color impar es

        tr C³ × [ (2a − b)(tr C² − p₁) ÷ 144 + a · tr W² ÷ 12 ]

La cuerda paga solo c × (p₁ − k₃ tr C² − k₂ tr W²). Sale k₃ = 1 y k₂ = 12a ÷ (2a − b). Con color equilibrado, 2a = b, no hay pago: a = 0.

**Paso 3 bis, 8, por la cuerda.** El número neto de fermiones, multiplicado por η elevado a 26 − D, es una forma modular de peso (26 − D) ÷ 2. Cada fuerza insertada suma 1.

| D | Suma | Peso | ¿Hay forma sin polo del vacío? | Entonces |
|---|---|---|---|---|
| 4 | color³ | 11 + 3 = 14 | no | **es cero**: el color se equilibra solo |
| 8 | color³ | 9 + 3 = 12 | sí, una | es libre: el equilibrio hay que *pedirlo* |
| 8 | color³ × débil² | 9 + 5 = 14 | no | es cero, si color³ ya lo es |

*El segundo camino no usa el argumento de «quién paga». Da lo mismo.* El peso 14 es conocido (Schellekens y Warner); no he abierto ese artículo, así que lo doy como deducción propia a mano. Los términos de corrección de la débil llevan delante la suma color³, y por eso hace falta que sea cero.

**Paso más débil.** El 8. En D = 4 el color equilibrado es consecuencia. En D = 8 no lo es: ahí se *añade*. Sin él quedan soluciones en sumas con niveles enteros, como (a, b, k₂) = (1, 0, 6), (1, 1, 12) o (2, 1, 8). `core-sentence` lo dice y da un ejemplo; coincido.

**Matiz que falta en el registro.** «D = 4» se elige entre 2 y 10. La frase no mira 12 o más; las quita el tope de la supercuerda (R13082).

**Veredicto: se mantiene con hipótesis.** Coincide con R13000 a R13003 y R13007. No he repetido R13005, R13006 ni R13008.

## 3. Las familias de tres en tres (R14043 a R14045)

**Mi deducción.**

1. La red derecha es N, sin las clases; sus momentos posibles forman la red dual, N*. El tercio es z.
2. Un desplazamiento u conmuta con z si (1 − z)u está en N. Si u está en N*, solo lee la clase de la carga. Los que quedan:

| N | Desplazamientos que no ven cargas | Rango de la forma de conmutación | Copias por estado |
|---|---|---|---|
| E6 | **3 × 3** | 2 | **3** |
| A2 + A2 + A2 | ninguno | 0 | 1 |

3. En la clase girada, dos de ellos no conmutan: difieren en un tercio de vuelta. Un espacio donde actúan tiene dimensión múltiplo de 3.
4. En la clase sin girar, los cuatro estados de espín internos son 3 + 1. El 1 tiene la misma fase con las dos manos: suma cero.

**El punto que ataqué.** ¿Y si otra operación, que a la derecha no gira, *desplaza*? Actuaría sobre el trío como una de esas operaciones, con fases 0, 1/3 y 2/3, y podría dejar una sola copia. **El informe lo evita:** pide que la red sea E6 *después* de dividir por esas operaciones. Entonces el desplazamiento no puede quedar. **El título de R13780 no lo dice y deja el hueco abierto.** De hecho, A2 + A2 + A2 sale de E6 dividiendo por una operación así, y el trío se pierde. Hay que añadirlo.

**Otra comprobación.** Al dividir por todas ellas queda solo el grupo cíclico del tercio. En su clase, esa operación mide el espín, y los desplazamientos no lo cambian. Por eso conservan los estados que sobreviven. *Sin este paso la prueba estaría incompleta; no lo he visto escrito.*

**Paso más débil.** La elección de E6. Con la media vuelta el trío se parte (la media vuelta invierte los nueve: solo queda la identidad). *Ninguna cuerda de trabajo cumple las dos condiciones.*

**Veredicto: se mantiene con hipótesis.** No he vuelto a contar las cuerdas guardadas (R13782, R13784 a R13786, R13789).

## 4. La cuenta de tres en tres (R14046 a R14048)

**General.** En A2 + A2 + A2, girar un plano un tercio lleva la red a sí misma y no mueve ninguna clase que la una con la izquierda. *Exacto.* Las dos supercargas de D = 4 giran ± 1/6, así que W gira 1/3.

**La hipótesis que falta.** Si una operación además *desplaza* la derecha en ese plano, al girar el plano cambia en una traslación. Solo da igual si el desplazamiento es de los permitidos: de orden dos, ninguno salvo el cero; de orden tres, 3 de 9. **R13860 debe decir «sin desplazamiento a la derecha, o con uno de N*».**

**En M1, sin suponer ninguna regla.** De los 959 coeficientes distintos de cero de tres y cuatro campos, 272 estados:

1. Las combinaciones neutras de campos forman una red de rango 254.
2. Las fases que dejan W *quieta*, quitadas las de las fuerzas: **ninguna**.
3. Las fases que giran W *entera*, quitadas las de las fuerzas: **un grupo de orden 3**. W gira un tercio.

Esto prueba, por otro camino, R13861, R13862, R13863 y la primera mitad de R13864: no hay sitio para una simetría de orden 4, y la paridad de materia tiene que ser de las fuerzas. *Además es más fuerte:* vale para los 272 estados y no solo para los 128 neutros, y no usa etiquetas de la derecha. `core-rules23` reconocía que su control de los 959 era circular; este no lo es.

**Con E6 hay un detalle.** Girar un plano solo también es simetría si gira solo el tercio. Pero **mezcla las operaciones que hacen los tríos**. La cuenta de tres y las tres copias no son independientes: en E6 las tres copias no llevan todas la misma clase, si se eligen con clase definida. *Exacto para la red; no he sacado masas de ahí.*

**Paso más débil.** Fuera de M1, los signos de los operadores de las clases giradas. El informe lo avisa.

**Veredicto: se mantiene.** No he repetido las anomalías (R13866, R13867) ni la exclusión del Higgs (R13868).

## 5. Correcciones al registro

| ID | Cambio |
|---|---|
| R13780 | «If, **after dividing by every operation that does not turn the right side**, the right lattice is E6 and the rest acts on the six right directions as a power of the scalar third…» |
| R13860 | añadir: «**with no right shift, or one in the dual lattice**» |
| R13861, R13863 | añadir evidencia independiente: todo sale de los 959 coeficientes, sin etiquetas (R14047) |

## 6. Límites

- Mismo modelo que los autores. Lo que se nos escape a los dos sigue escapando.
- Conocía los enunciados antes de deducirlos, y para el tercero la palabra «tercio».
- Lo de M1 usa coeficientes hasta cuatro campos, de una tabla guardada que no he recalculado. Con más campos el grupo solo puede encoger; que el tercio sobrevive a todo orden lo dice el argumento general.
- Los pesos modulares piden una supercarga en el lado derecho. Es la hipótesis de la supercuerda.

## 7. Títulos propuestos

| ID | Título | Estado |
|---|---|---|
| R14040 | Second derivation of the hand sentence: holds with the hypotheses of R13000; odd D fall because the antiparticle has the same spin state by state, D = 2, 6, 10 by CPT, D = 8 by the sum | symbolic |
| R14041 | A sum with D/2 + 1 forces has modular weight 14 in every D and so vanishes; in D = 4 this balances colour, in D = 8 balance (weight 12) is an extra hypothesis | symbolic, by hand |
| R14042 | Without balanced colour the D = 8 sum is paid at k3 = 1, k2 = 12a/(2a - b), whole for example at (a, b) = (1, 1) | symbolic |
| R14043 | Second derivation of families by threes: 3 x 3 translations on E6 with commutator of rank 2, none on A2 + A2 + A2 | symbolic |
| R14044 | The hypothesis E6 must be read after dividing by every operation that leaves the right side unturned; with a leftover right shift the triple can be cut to one | symbolic |
| R14045 | The translations keep the surviving states because the only operation left measures the spin in its own class | symbolic, by hand |
| R14046 | One plane of A2 + A2 + A2 turned by a third is a symmetry only if right shifts in that plane lie in the dual lattice | symbolic |
| R14047 | From its 959 non-zero cubic and quartic coefficients alone, the phases of the 272 states of M1 that respect W are gauge phases times a group of order three that turns W by a third | symbolic |
| R14048 | On E6 the third of a turn of one plane does not commute with the translations that make the triples | symbolic |

**Mapa.** Ley 26 → 10 → 4: sin cambio; la frase del paso 3, con hipótesis. M1: candidato, sin cambio.

**Siguiente paso:** en el puesto de fundamentos, usar R14048: en E6, ver qué clase de tres lleva cada una de las tres copias, y si eso obliga a que las masas de una familia sean distintas. Es una cuenta de una matriz 3 × 3, sin cuerdas nuevas.

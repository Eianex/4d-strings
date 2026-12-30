**Decisión en 4D que cambia: los tres pasos NO se pueden contar como «añade una simetría más en la superficie». La regla vale para 26 y 10. En el tercer paso da otra cuerda, no la versión B. El 4 coincide solo como número.**

**Veredicto: regla parcial. El hueco exacto está en el tercer paso: la superficie dice 4 = 4 + 0 y nuestro mundo dice 4 = 2 + 2.** Queda algo útil para la versión B: la carga que trae la segunda simetría explica por qué hacen falta tres planos internos.

> **Nota del 30 de diciembre de 2026, integración 70.** Límite de R12009 y del apartado 8: «la carga interna fija la mano» vale solo con supersimetría en el espacio. En M50 hace falta además el signo de la cuerda (R12025, `core-classes`). Por lo mismo, el 3 hace falta como primer número que separa materia de antimateria solo con supersimetría: sin ella, media vuelta en los tres planos también las separa (R12026).

> **Nota del 30 de diciembre de 2026, integración 72.** «Identifica» se lee como igualdad de la carga interna, no de estados físicos: el flujo espectral cambia también el peso ([revisión independiente de Astra, R8391](https://github.com/Eianex/4d-strings/issues/1118)).

# core-gauge2d: ¿una sola regla en la superficie de la cuerda?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12000 a R12012, solo propuestas. Rama `opus-5.5-high/core-gauge2d`. Un autor, sin revisar, a nivel árbol. Programa: [core_gauge2d.py](../scripts/core_gauge2d.py), dos segundos; salida en [core_gauge2d.txt](../data/core_gauge2d.txt). Casi todo son hechos conocidos, puestos juntos. No presento nada como nuevo.

## 1. En una página

La «superficie» es la lámina que dibuja la cuerda al moverse. Puede tener simetrías que cambian vibraciones de posición por vibraciones de espín. Se llaman supersimetrías de la superficie. No son las del espacio: no piden supercompañeros.

**La regla que se quería probar.** Cada simetría de la superficie cobra un precio, que la materia tiene que pagar justo. Ese precio se mide en unidades de «una vibración de posición».

1. **Ninguna simetría extra.** El precio es 26. Cada dirección paga 1. Salen 26 ÷ 1 = **26**.
2. **Una.** El precio es 15. Cada dirección paga 1 y su compañero de espín 1/2. Salen 15 ÷ (3/2) = **10**.
3. **Dos.** El precio es 6. Cada dirección paga lo mismo que antes. Salen 6 ÷ (3/2) = **4**.
4. **Tres.** El precio es 0. No queda sitio. **La lista se acaba.**

La cuenta es correcta. *Hecho conocido, rehecho con fracciones.*

**Por qué no es nuestra ley.** Falta contar cuántas direcciones vibran de verdad. La simetría quita algunas.

| Paso | La superficie quita | Quedan libres | Energía más baja | Lo que pide la ley del propietario |
|---|---|---|---|---|
| 1 | 2 | 26 − 2 = **24** | −1 | 24 y −1. **Igual** |
| 2 | 2 | 10 − 2 = **8** | −1/2 | 8 y −1/2. **Igual** |
| 3 | 4 | 4 − 4 = **0** | 0 | 2 y −1/6. **Distinto** |

La segunda simetría trae además una carga en la superficie, y esa carga quita dos direcciones más. No queda ninguna vibración. Esa cuerda tiene una sola partícula, sin masa. Tiene dos tiempos o ninguno. No es nuestro mundo.

**Dónde aparece el segundo «dos» en nuestra versión B.** La versión B conserva supersimetría en el espacio. Eso exige que el lado derecho tenga dos simetrías de superficie, con cargas enteras. Pero hay una diferencia:

- En la cuerda del paso 3 de la superficie, la segunda simetría **se impone**: cobra precio y quita direcciones.
- En la versión B **solo está ahí**. El precio sigue siendo 15, el del paso 2. Sobra 15 − 6 = 9 para el interior: tres planos, a 3 cada uno.

**Tener dos no escoge D = 4.** También las tienen D = 10, 8 y 6. Lo que escoge 4 es la carga. Llamo n al número de planos internos, así que D = 10 − 2 × n. La materia lleva carga +1 y la antimateria −1. Y en una cuerda supersimétrica, un estado con carga q aparece también con carga q − n.

1. **n = 1, D = 8.** +1 se convierte en 0. La materia es lo mismo que los compañeros de las fuerzas.
2. **n = 2, D = 6.** +1 se convierte en −1. La materia tiene las mismas cargas que la antimateria.
3. **n = 3, D = 4.** +1 se convierte en −2, que no es ni 0 ni −1. **Por primera vez las tres clases son distintas: fuerza, materia y antimateria.**
4. **n = 4, D = 2.** También son distintas, pero ya no queda ninguna dirección transversal.

**Este es el papel del 3 en la superficie: tres es el primer número en que +1 y −1 no son el mismo resto.** Con 2 sí lo son. Es la frase «la materia no es el espejo de la antimateria» de `core-audit`, vista desde la superficie. *Demostrado a mano a partir de hechos conocidos; comprobado por código en 11 giros.*

**Lo primero que falla.** La energía −1/6 y los términos 1/72 y 1/144 no salen de ninguna de las dos cosas.

| Enunciado | Tipo | Contraejemplo o límite |
|---|---|---|
| Se impone una simetría más en la superficie en cada paso | IMPUESTO | – |
| 26, 10 y 4 dimensiones; después, nada | **DEDUCIDO** de los precios | el 4 trae dos tiempos o ninguno |
| Vibran 24, 8 y 0 | **DEDUCIDO** | la ley del propietario pide 24, 8 y 2 |
| Supercuerda a la derecha y supersimetría en el espacio | IMPUESTO | – |
| Entonces hay dos simetrías a la derecha, con cargas enteras | **DEDUCIDO** (literatura) | también en D = 6 y 8: no escoge D |
| A igual mano, quark y antiquark llevan cargas distintas | OBSERVADO | – |
| Entonces n = 3 y D = 4 | **DEDUCIDO**, pidiendo que quede una dirección transversal | sin supersimetría en el espacio este camino no vale; `core-audit` tiene otro |

## 2. Los precios, paso a paso (R12000, R12001)

Al fijar una simetría de la superficie aparecen campos auxiliares, los «fantasmas». Cada corriente de espín s aporta −2 × (6 s² − 6 s + 1), con el signo cambiado si s es semientero. La materia tiene que sumar lo contrario.

1. Espín 2, la energía: −26.
2. Espín 3/2, una supersimetría: +11.
3. Espín 1, una carga: −2.
4. Espín 1/2: −1. Espín 0: −2.

Con N supersimetrías hay 1 corriente de espín 2, N de 3/2, las parejas de 1, los tríos de 1/2, y así.

| N | Suma | Pide |
|---|---|---|
| 0 | −26 | 26 |
| 1 | −26 + 11 | 15 |
| 2 | −26 + 22 − 2 | 6 |
| 3 | −26 + 33 − 6 − 1 | **0** |
| 4 | −26 + 44 − 12 − 4 − 2 | **0** |

**Por qué se para justo ahí.** El aporte es un polinomio de grado 2 en s. Sumar con los signos y pesos de arriba es restar N veces seguidas valores consecutivos. Un polinomio de grado 2 da cero en cuanto se resta tres veces. Por eso los tres primeros valores son distintos de cero, y los demás son cero. *Simbólico, a mano.* La fuente [Berkovits y Vafa](https://arxiv.org/abs/hep-th/9310170) da 26, 15 y 6 y dice que con cuatro la dimensión crítica es cero.

**La otra versión con cuatro.** Hay una con solo tres cargas. Pide −12, que serían D = −8. [Siegel](https://arxiv.org/abs/hep-th/9204005) muestra que esa cuenta ignora ligaduras repetidas. Bien contada, es otra vez la cuerda de dos: D = 4. Lo dice su resumen. **Subir otro peldaño devuelve al mismo.**

**Aviso sobre el 4.** Sus autores originales contaron 2 dimensiones, no 4. Son 2 coordenadas complejas. Dos o cuatro reales depende de si se aceptan las partes imaginarias como espacio ([Marcus](https://arxiv.org/abs/hep-th/9211059), apartado 1.3). La signatura es (2, 2) o (4, 0).

## 3. La cuerda del tercer peldaño no es la nuestra (R12002 a R12004)

1. **No vibra.** 6 = 4 posiciones + 4 compañeros a 1/2. La simetría los cancela todos. Queda una partícula de masa cero en cada sector (Marcus, apartado 1.4). Sin infinitos niveles no hay torre de cuerda.
2. **No deja poner un lado izquierdo normal.** El lado derecho necesita dos tiempos y el izquierdo solo admite uno. Hay que quitar uno a mano. Quedan 2 + 1 o 1 + 1 dimensiones, no 3 + 1 ([Kutasov y Martinec](https://arxiv.org/abs/hep-th/9602049), introducción; Marcus, apartado 2.5). **Este es el primer fallo físico:** la cuerda heterótica con ese lado derecho no tiene D = 4.
3. **Adónde lleva.** Con dos supersimetrías a un lado y una al otro, y 1 + 1 dimensiones, el mundo que resulta es la superficie de otra cuerda. Según las proyecciones, lleva 24 bosones, u 8 bosones con sus fermiones (Kutasov y Martinec, apartado 3). Son las vibraciones de los pasos 1 y 2. **El tercer peldaño vuelve a los dos primeros.** Es sugerente, pero no da nuestro espacio.

## 4. El puente con la versión B (R12005, R12006)

**Dos simetrías a la derecha.** En D = 4, supersimetría en el espacio equivale a dos en el interior, de tamaño 9, con cargas enteras. [Banks, Dixon, Friedan y Martinec](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B299_613-626_1988.pdf) prueban que son necesarias. [Melnikov, Minasian y Sethi](https://arxiv.org/abs/1707.04613) dan la tabla en otras dimensiones:

| D | Tamaño interior | Simetrías de superficie en el interior |
|---|---|---|
| 8 | 3 | dos; es un toro |
| 6 | 6 | cuatro, o dos toros |
| 4 | 9 | **dos** si queda la supersimetría mínima; más si queda más |
| 2 | 12 | dos, cuatro, o solo una con una estructura especial |

«Exactamente dos, y ni una más» casi señala D = 4. No lo decide: D = 8 y D = 2 también tienen ese caso.

**Tener dos sin cargas enteras no cuesta nada.** Cualquier giro de planos conserva las dos: basta emparejar las coordenadas en números complejos. También la cuerda plana de D = 10. Lo que añade la supersimetría del espacio es que las cargas sean **enteras**. M50 y M52 no la tienen, así que este apartado no se les aplica.

**La descripción de Berkovits y Vafa.** Toda supercuerda se puede reescribir como una cuerda del tercer peldaño. El paso es este: a la materia, de tamaño 15, se le añaden los fantasmas del paso 2 con el espín corrido en 1/2. El conjunto tiene dos simetrías y tamaño 6, que es el precio justo. Las amplitudes son las mismas. En D = 4, con variables de espinor ([Berkovits](https://arxiv.org/abs/hep-th/9604123), ecuación 3.21):

        6 = −3 + 9

- **−3 son las cuatro dimensiones.** 4 posiciones, cuatro parejas de espinores a −2 y un campo más: 4 − 8 + 1.
- **9 es el interior.** Tres planos, y cada plano vale 2 × (1 + 1/2) = 3.

**¿Escoge esto D = 4? No.** La misma cuenta vale en otras dimensiones ([Berkovits, Gukov y Vallilo](https://arxiv.org/abs/hep-th/0107140), introducción): 3 × (D − 6) ÷ 2 fuera y 3 × (10 − D) ÷ 2 dentro. Suman 6 siempre: −6 + 12 en D = 2, −3 + 9 en D = 4, 0 + 6 en D = 6.

**Respuesta a la duda que dejó `core-mode`, apartado 5.** El tercer escalón publicado no tiene relación con el nuestro. Es un cambio de lenguaje que admite toda supercuerda, con cualquier D. Ahí el 6 lo completan los fantasmas y el interior. No son cuatro coordenadas.

**Un detalle bonito que no prueba nada.** Las mismas cuatro posiciones valen 6 con compañeros vectores y −3 con compañeros espinores. La diferencia es 9. En D = 4, y solo ahí, el 9 es también lo que ocupa el interior. Es una igualdad de números: 15 − 6 = 9.

## 5. Por qué tres planos (R12007 a R12009)

**La herramienta.** Se llama flujo espectral. Mueve la carga de todos los estados a la vez. Medio paso cambia un bosón por su compañero fermión en el espacio: es la supersimetría. Un paso entero devuelve bosones a bosones. Baja la carga en n, porque cada plano aporta 1 (Melnikov y otros, página 4: carga c ÷ 3 y peso c ÷ 6, con c = 3 n).

**La cuenta.** Un escalar de materia sin masa tiene peso 1/2 y carga +1. Tras un paso entero, su peso es 1/2 − 1 + n/2 y su carga es 1 − n.

| n | D | Carga nueva | Peso nuevo | Qué significa |
|---|---|---|---|---|
| 1 | 8 | 0 | 0 | es el estado de las fuerzas |
| 2 | 6 | −1 | 1/2 | **sigue sin masa: es la antimateria, con las mismas cargas del lado izquierdo** |
| 3 | 4 | −2 | 1 | es un estado con masa; no hay gemelo |
| 4 | 2 | −3 | 3/2 | es un estado con masa |

El argumento **no necesita que el interior sean campos libres**. Eso quita un límite de `core-audit`, apartado 2.2, cuando hay supersimetría en el espacio. Sin ella no lo quita.

*Comprobado por código:* 7 giros con n = 3 (los de orden 3, 4, 6, 6, 7, 8 y 12) y 4 con n = 2. Con n = 2, los 22 escalares tienen imagen sin masa. Con n = 3, ninguno de los 30. Son estados sin osciladores, en los sectores sin plano quieto, antes de proyectar.

**Permitir no es obligar.** Con n = 3 puede quedar un plano interno quieto. Entonces vuelven los gemelos de las dos manos. Ese es el otro argumento publicado (Banks y otros, apartado 2): basta una corriente derecha suelta para perder la mano.

**Qué son aquí los primos.**

- **El 2 es el signo de los fermiones.** Es el del paso 2. La corriente de espín 3/2 cambia de signo al dar la vuelta.
- **El 3 es el número de planos internos.** Una fase de un tercio en los tres planos es exp(2πi × carga ÷ 3). Respeta el flujo, porque mover la carga en 3 no la cambia. Da 1, ω y ω² a fuerza, materia y antimateria. Son las tres clases W, A y Ā de `core-mode`. Con n = 2 la misma fase es un signo: es su propio inverso, y no separa.
- **Un límite.** Esa fase clasifica los estados sin masa. No es una ley de conservación general: las simetrías de la superficie cambian la carga en 1.
- **La interacción.** En D = 4, tres campos de materia tienen carga 1 + 1 + 1 = 3 = n y cierran. Es el término de masas de primer orden. En D = 6 cierran ya dos.

Esto da un motivo para el 3 distinto de «la operación más corta» (`core-join`, `core-short`). El 3 no es aquí el orden de una operación escogida. Es el número de planos, y el orden 4 también lo cumple: (1, 1, 2)/4 gira tres planos. **Por eso explica D = 4 y no explica el 3 de 2 × 3.**

## 6. La aritmética, lado a lado (R12010)

**Donde las dos reglas son la misma.** En los pasos 1 y 2, precio y vacío son dos formas de contar lo mismo: el primer vector no tiene masa y la simetría quita justo dos direcciones.

1. 26 − 2 = 24 = 24 ÷ 1.
2. 10 − 2 = 8 = 24 ÷ (1 + 2). El 1 + 2 sale así: la posición vale dos mitades y su compañero, una. Son tres mitades.

**Donde se separan.** En el paso 3 la ley del propietario pide que cada dirección valga 1 + 1/2 + 1/3 + 1/6 = 2. La segunda simetría no añade nada a cada dirección: sigue en 3/2. Falta 1/2, y falta una corriente que quite solo dos direcciones.

| | Vibraciones libres, contadas en bosones | Energía | Primera excitación |
|---|---|---|---|
| Superficie: 0, 1, 2 simetrías | 24, 12, **0** | −1, −1/2, **0** | 1, 1/2, **0** |
| Ley del propietario | 24, 12, **4** | −1, −1/2, **−1/6** | 1, 1/2, **1/6** |

La superficie resta 1/2 cada vez. La ley del propietario divide, primero entre 2 y luego entre 3. **Coinciden en los dos primeros valores y se separan en el tercero.** No he encontrado una razón común que los una en el 4.

**El 1 + 3.** Con n = 3 planos internos y uno de espacio hay 1 + 3 = 4 planos, y 8 ÷ (1 + 3) = 2 direcciones. Es cierto, y es la lectura de `core-top`. Pero no añade nada: es otra forma de escribir 8 − 6 = 2.

## 7. El rival publicado: simetrías fraccionarias (R12011)

Hay una familia de superficies que sí llega a 4 con dos direcciones libres. En vez de otra simetría de espín 3/2, se usa una corriente de espín 1 + 2/(K + 2). [Argyres y Tye](https://arxiv.org/abs/hep-th/9109001), ecuación 7: D = 2 + 16 ÷ K.

1. K = 2: 2 + 8 = **10**, la supercuerda.
2. K = 4: 2 + 4 = **6**.
3. K = 8: 2 + 2 = **4**.
4. K = 16: 2 + 1 = **3**.

Es la misma forma que la ley del propietario: D = 2 + primera excitación ÷ energía por dirección. Pero se sube **doblando**, solo con el primo 2, y pasa por el 6. En D = 4 la primera excitación es 1/5, no 1/6.

**Y tampoco cierra.** El balance de 1993 ([Tye](https://arxiv.org/abs/hep-th/9311021), nota b) dice que el caso K = 8 admite como mucho tres dimensiones con la simetría de Lorentz completa, y el K = 4, cuatro.

**Una pista con números, sin física detrás.** La misma fuente, ecuación 6, da el precio de toda la familia. Con K = 1 y K = 2 salen 26 y 15. La parte que vibra es 24 ÷ K: 24, luego 24 ÷ 2 = 12. En K = 2 × 3 queda 4, que es la energía −1/6 del propietario. El fallo es que allí cada dirección vale 9/4, no 2, y solo caben 16/9 direcciones. *Coincidencia, por ahora.* La conversación de origen ya vio el 1/6 desajustado por otro camino, con K = 10.

## 8. Qué trae cada paso en partículas (R12012)

| Simetrías de la superficie | Qué trae | Partículas |
|---|---|---|
| 0 | posiciones | gravitón y fuerzas, con espín entero |
| 1 | un compañero con signo; sin signo quedan modos de energía cero | **espín 1/2** |
| 2, presentes y con cargas enteras | una carga y el flujo que la mueve | compañeros del espacio; y en D = 4, **la mano atada a la carga** |
| 2, impuestas | quitan dos direcciones más | una sola partícula sin masa |

En D = 4, los fermiones de materia tienen carga interna −1/2 en una mano y +1/2 en la otra. *Comprobado en los 7 giros.* Así la carga de la superficie sí distingue partícula de antipartícula, como pedía el encargo. La mano por sí sola ya existe con una simetría. Lo nuevo es que **mano, carga interna y cargas del lado izquierdo van juntas**.

## 9. Respuestas y correcciones

- **Al encargo, observación inicial:** los números 26, 15 y 6 son correctos. «Con 4 la suma cambia de signo o se cierra» es cierto y tiene causa (apartado 2). «La misma ley» no lo es.
- **Al encargo, punto 2:** «exactamente dos» no escoge D = 4. En D = 6 son cuatro con la supersimetría mínima; en D = 8 y D = 2 pueden ser dos.
- **A `core-mode`, apartado 5:** su duda queda respondida: no hay relación.
- **A `core-steps`:** no hace falta cambiar nada. Se añade una frase única más que falla, esta vez en el paso 3 y no en el 10.
- **La forma recomendada de la ley no cambia:** 24 + 2; 8 + 2; 8 − 6 + 2 (`core-lineas`, `core-audit`). Si se acepta supersimetría en el espacio, el tercer paso se puede contar así: *hacen falta tres planos internos, porque con uno o con dos la materia se confunde con las fuerzas o con su antimateria.*

## 10. Límites

- No es una demostración nueva de D = 4: usa la misma observación que `core-audit`, medida en cuatro dimensiones. Une dos hechos, no explica el primero.
- El argumento de las cargas pide D par y supersimetría en el espacio. En D impar no hay manos.
- De las fuentes he leído los apartados citados, no los artículos enteros. De Siegel, el resumen y las dos primeras páginas. El artículo de Ooguri y Vafa sobre la cuerda heterótica de dos simetrías no lo he abierto: lo cito a través de Kutasov y Martinec y de Marcus.
- No he comprobado la equivalencia de Berkovits y Vafa. Sus autores señalan dudas en los lazos.
- El programa rehace aritmética y estados derechos libres. No construye ninguna cuerda.
- Ejecutado: `core_gauge2d.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12000 | O(N) surface supersymmetry asks 26, 15, 6 from matter for N = 0, 1, 2 and exactly 0 from N = 3 on, because the ghost charge is quadratic in the spin and its third difference vanishes | symbolic; literature hep-th/9310170 for 26, 15, 6 |
| R12001 | The small N = 4 count gives -12 (D = -8) only if redundant constraints are ignored; counted properly it is the N = 2 string again | literature, hep-th/9204005 |
| R12002 | The rule 'one more surface supersymmetry' leaves 24, 8, 0 free directions and lowest energies -1, -1/2, 0; the owner's law needs 24, 8, 2 and -1, -1/2, -1/6 | symbolic; literature hep-th/9211059 |
| R12003 | A heterotic string whose right side gauges two surface supersymmetries has 2 + 1 or 1 + 1 dimensions, not 3 + 1 | literature, hep-th/9602049, hep-th/9211059 |
| R12004 | The 1 + 1 world of the (2,1) heterotic string carries the 24, or 8 + 8, transverse fields of the strings of steps 1 and 2 | literature, hep-th/9602049 |
| R12005 | Two right surface supersymmetries do not select D = 4: any turn of planes keeps them; spacetime supersymmetry adds whole charges, in D = 8, 6, 4 and 2 | symbolic and literature, Nucl. Phys. B299 (1988) 613 and 1707.04613 |
| R12006 | The critical N = 2 form of the superstring splits as 6 = 3(D - 6)/2 + 3(10 - D)/2, that is -3 + 9 in D = 4, for every even D up to 10: it does not select D = 4 | literature hep-th/0107140, hep-th/9604123; arithmetic by code |
| R12007 | With spacetime supersymmetry and n inner planes one unit of spectral flow identifies matter charge +1 with 1 - n: with the forces for n = 1, with antimatter for n = 2, with neither for n = 3 | symbolic, inner theory not assumed free |
| R12008 | n = 3, D = 4 is the only case with a transverse direction left where force, matter and antimatter are three different classes; superstring and spacetime supersymmetry imposed, difference of charges observed | symbolic, from R12007 |
| R12009 | In 7 turns with n = 3 no massless scalar without oscillators has a massless flow image and the inner charge fixes the hand; in 4 turns with n = 2 every one has it | numerical, exact fractions; core_gauge2d.py |
| R12010 | In step 3 the owner's law needs size 2 per direction and two directions removed; two surface supersymmetries give 3/2 and four removed | symbolic |
| R12011 | Published fractional surface symmetries give D = 2 + 16/K = 10, 6, 4, 3 by doubling K, with first excitation 1/5 at D = 4, and a later review finds at most three Lorentz dimensions for K = 8 | literature, hep-th/9109001, hep-th/9311021 |
| R12012 | Verdict: partial rule; 26 and 10 share one cause, the 4 of the N = 2 string and the 4 of version B are the same number for different reasons (4 + 0 against 2 + 2) | verdict |

R12013 a R12019 quedan libres.

**Mapa.** Ningún modelo cambia de estado. Vía «una simetría más en la superficie»: **apartada** como ley de los tres pasos; queda como causa común de 26 y 10. «Tres planos, tres clases»: **abierta**, como forma de contar el tercer paso de la versión B.

**Siguiente paso.** Quitar la supersimetría del argumento de las tres clases. Pregunta concreta: en M50, con giro (1, 1, 1)/3 y sin supersimetría en el espacio, ¿sigue valiendo que cada estado derecho sin masa cae en una sola de las clases 0, +1, −1 y que ningún estado de materia tiene gemelo de carga opuesta con el mismo lado izquierdo? Se decide con la lista de estados derechos por sector y estructura de espín. Si vale, las versiones A y B compartirían el mismo tercer paso.

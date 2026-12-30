**Decisión en 4D que cambia: no se lanza un cuarto intento de causa del mismo tipo que los tres caídos. Ninguna propiedad hecha solo de «cuerda cerrada, débil, plana y que dura» puede elegir el 4. Solo queda abierta una clase de causa, una historia del universo, y la bibliografía va en contra.**

# core-weakest: la flecha más débil de 26 → 10 → 4

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13640 a R13645; un autor. Repetido el programa, misma salida. Las correcciones del §4 están puestas con fecha en los textos que nombra.

## Una página para el propietario

**La pregunta.** Leo la cadena entera como si quisiera tumbarla. ¿Qué flecha es la más débil?

**Lo que aguanta.**

1. Una cuerda. Cada dirección paga 1/24 y la primera vibración cuesta 1. Hacen falta 24. **24 + 2 = 26.**
2. Un quark tiene espín 1/2. Cada dirección paga 1/24 + 1/48 = 1/16 y la vibración cuesta 1/2. Hacen falta 8. **8 + 2 = 10.**
3. El quark zurdo siente la fuerza débil y el antiquark zurdo no. Bajamos de dos en dos: 10 no, 8 no, 6 no, **4 sí**.

**Dónde está el hueco.** En los pasos 1 y 2 una cuenta *obliga*. En el paso 3 no obliga nadie: *miramos* un quark, medido en 4 dimensiones, y tachamos los mundos donde no cabe. Falta decir **por qué el mundo se queda en 4 y no en 10**.

**Por qué fallaron los tres intentos.** Hay un mundo que los tumba a todos, y es de manual: la supercuerda de 10 dimensiones, plana y con supercompañeras.

- ¿Es cerrada? Sí.
- ¿Interactúa poco? Tan poco como se quiera.
- ¿Dura? Sí, no rueda.
- Si cierro una dirección en un círculo pequeño, sigue siendo todo eso en 9. *Sigue tú:* 8, 7, 6, 5, 4…

Así que ninguna regla hecha con esas palabras puede dar solo el 4. Hay que añadir algo, y solo veo cuatro cosas:

| qué se añade | qué pasó |
|---|---|
| un hecho observado | da el 4, pero es elegir, no explicar |
| que la intensidad esté sujeta | cayó: hay mundos sujetos de 3 y de 7 |
| romper las supercompañeras en un mundo plano | pide los mismos dos ajustes a mano en cualquier dimensión |
| **una historia: cómo empezó el universo** | **sin cerrar en nuestras cuerdas** |

**Los números 1/6, 1/72 y 1/144.** Astra trae una cuerda de 4 dimensiones, con mano, que gira en octavos: 1/8, 2/8 y 3/8. No tiene ningún sexto. Su energía es −1/8, y con el pago *del paso 2*, 1/16, sale (1/8) ÷ (1/16) = **2**. El 4 sale sin pago nuevo. El 1/72 y el 1/144 describen algunas cuerdas nuestras; no son la razón del 4.

**¿Cuántos hechos hay detrás del 4?** Parecían cuatro. Son **dos**: la mano del quark, y un protón ligero cuyo peso no viene de sus quarks. Van por caminos distintos y señalan el mismo número. Ninguno basta solo: cada uno necesita frases puestas a mano.

**Qué haría yo.** Dejar de buscar causas quietas. Mirar una sola vez la historia, con una condición de muerte escrita antes.

*Un autor y a mano, con una hoja de sumas exactas. El argumento de la cuerda de 10 es lógica sobre un hecho conocido, no un descubrimiento.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13640 a R13645, solo propuestas. Sumas: [core_weakest.py](../scripts/core_weakest.py), salida en [core_weakest.txt](../data/core_weakest.txt). Continúa `core-chain`, `core-audit`, `core-trunk` y `core-review2`. Desde ellos han cambiado tres cosas: las hipótesis se han reducido (R13140, R13240), han caído tres causas y ha llegado R8397.

## 1. La cadena en once flechas

«Mismo modelo» quiere decir otra derivación o programa de esta línea, no una revisión de fuera.

| # | Enunciado | Tipo | Quién lo comprobó | Premisa más débil |
|---:|---|---|---|---|
| 1 | Las fuerzas y la materia son vibraciones de una cuerda cerrada | **IMPUESTO** | – | no hay prueba experimental |
| 2 | Interactúa poco | fuera, observado; dentro, **IMPUESTO** | mismo modelo (R13240) | la parte de dentro |
| 3 | 1 ÷ (1/24) = 24, D = 26 | DEDUCIDO | manual; rehecho | ninguna propia |
| 4 | Hay fermiones, luego un lado lleva compañeros de espín | DEDUCIDO de un hecho | manual | un solo juego por lado (deducido en R13140) |
| 5 | (1/2) ÷ (1/16) = 8, D ≤ 10 | DEDUCIDO | manual; rehecho | sin este techo, D = 12 pasa la suma (R13082) |
| 6 | Las direcciones que no vemos forman un interior de energías separadas | DEDUCIDO de 2 | mismo modelo (R13141, R13225) | hereda la 2 |
| 7 | El quark zurdo siente la fuerza débil y el antiquark zurdo no | **OBSERVADO en 4D** | experimento | se lleva a otras D como pregunta |
| 8 | D impar no tiene mano; en 2, 6 y 10 partícula y antipartícula comparten mano | DEDUCIDO | manual; rehecho (R13080) | ninguna |
| 9 | D = 8 no: cinco sitios, 3 de color y 2 débiles, y nadie paga esa suma | DEDUCIDO | mismo modelo, dos veces (`core-d8check`, `core-review2`) | color equilibrado: sin él hay un contraejemplo (R13007) |
| 10 | D = 4 sí: tres sitios, 2 − 1 − 1 = 0 | DEDUCIDO | manual; rehecho | – |
| 11 | **Algo hace que el mundo baje de 10 y se quede en 4** | **FALTA** | tres intentos, los tres caídos | **no hay enunciado** |

**Sumas rehechas.** 24; 8; 1/24 + 1/48 = 1/16; 1/24 + 1/48 + 1/72 + 1/144 = 1/12; (1/6) ÷ (1/12) = 2. En un plano que gira 1/6, cada dirección aporta −1/144 (posición) y −1/72 (compañero). En el que gira 1/3, *+1/72* y *+1/144*. En D = 8 cada quark deja 1/(3!·2!) = 1/12. En D = 4, 2 − 1 − 1 = 0. *Exacto.*

## 2. La flecha más débil es la 11

**El argumento.** Sea P una propiedad que se cumple en la supercuerda cerrada plana de 10 dimensiones y en sus círculos pequeños (D de 9 a 3). Entonces P no implica D = 4. «Cerrada», «débil a toda distancia», «plana», «igual en todas partes» y «que dura» son de ese tipo. *Lógica a mano sobre teoría de manual. Es la conocida falta de un criterio que elija vacío, puesta en nuestra cadena.*

**Ordena los tres fallos.**

| Intento | Qué añadía | Por qué cae |
|---|---|---|
| Una fuerza que empuja a 4 (`core-cause4`, R13560 a R13569) | dinámica sin supersimetría | la intensidad común se escapa antes de empujar |
| Intensidad sujeta (`core-held`, rama sin integrar) | «sujeta» | hay mundos sujetos en 7 y en 3; queda un techo con condiciones. Y nada obliga a sujetarla |
| Átomos ligeros (`core-light`, `core-review4`) | un hecho | era falso en 2 y 3 (R13460, R13528); el protón que lo sustituye es una selección |

**Lo que no digo.** No digo que no exista una causa. Digo que tiene que nombrar algo que la supercuerda plana de 10 *no* cumple. La mano del quark lo cumple, y por eso funciona, pero es un dato.

**Las otras candidatas a más débil.**

- *La 2.* Es impuesta, pero la frase solo necesita una versión floja. Repararla no da el 4.
- *La 9.* Tiene la premisa menos natural. Con supersimetría en el espacio se puede quitar el equilibrio de color (R12283). Repararla mejora la selección, no la convierte en causa.
- *La fórmula del tercer paso.* Es una identidad. Repararla no da el 4 (sección 3).

## 3. Qué cambia R8397

**Lo que dice (Astra, #1169; revisado en `core-review5`, que lo da por cierto).** Tomemos la imagen finita de los giros derechos, con una supercarga, que conserva una red de rango seis y tiene orden par. Contiene el giro (1, 1, −2)/6 si y solo si su parte impar no deja quieta ninguna dirección. Ya no se usa la red de M1. *Presupone cuatro dimensiones: no puede dar el 4.*

**Flechas que usaban la red de M1.** Ninguna de las once. La usaba solo una rama lateral, «dos copias que se intercambian y un saldo de cargas obligan al sexto» (R8395, R8396). Ahora vale sin esa red, con dos condiciones: orden igual a dos veces un impar, y contar solo los estados de las copias intercambiadas.

**El control Z8-I.** Giro (1, 2, 3)/8, D = 4, índice 24, sin sextos.

| giro | vacío derecho | pago por dirección quieta | deuda ÷ 1/16 (pago del paso 2) |
|---|---:|---:|---|
| (1, 1, 1)/3 | 0 | 0 | 0 |
| (1, 1, 2)/6 | −1/6 | 1/12 | 8/3, no cierra |
| **(1, 2, 3)/8** | **−1/8** | **1/16** | **2, cierra con el pago del paso 2** |
| (1, 2, 3)/7 | −1/14 | 1/28 | 8/7, no cierra |

La tercera columna es el vacío dividido entre dos direcciones, así que con ella «sale 2» siempre. Es contabilidad (coincide con R11520). El índice 24 es de Astra; no lo he recalculado.

**Frases nuestras que pierden apoyo.** Líneas de la rama tras la integración 83.

| Dónde | Qué dice | Qué queda |
|---|---|---|
| `reports/core-mode.md:21` | «El 1/3 y el 1/6 juntos traen materia de una sola mano» | traen mano en nuestras cuerdas; no hacen falta. Su línea 33 ya lo admite |
| `DIVULGACION.md:2558` | «Un peldaño de 1/6 paga. Y tenemos 4 dimensiones» | describe un giro; no es una deducción |
| `DIVULGACION.md:2693` | 1/144 «es materia, con color y con fuerza débil» | solo en esa cuerda |
| `DIVULGACION.md:2804` | «en la ley aparece también un coste de 1/6» | aparece en la fórmula, no en la ley |
| `DIVULGACION.md:2519` | «El sexto es la semilla» | cierto en ese bloque E₈; `PROGRESS.md:1757` ya avisa de que no se prueba que sea el único |
| `DIVULGACION.md:439`, `PROGRESS.md:267` | «dos quarks que nacen pagando el mismo 1/6» | paga el compañero sin espín, no el quark (`core-m1law`, `core-steps1`) |
| `PROGRESS.md:1815` | la lista 1, 1/2, 1/3, 1/6 da el 4 | es una de dos listas, con condiciones puestas a mano. Lo dice, pero no trae el caso sin sextos |
| `PROGRESS.md:2093` | el quark siente los dos primos «y por eso su hipercarga es 1/6» | es otro 1/6, una carga; no apoya al de la energía |

*Ya estaban bien:* `DIVULGACION.md:1280` y `:1522`, `PROGRESS.md:903` y `:1054`, `core-statement.md:38` y `:150`, `core-trunk.md:38` y `:205`. `README.md:43` y `CONSTRUCCION.md:11` enuncian el programa del propietario como hipótesis; no los toco.

**Tres sextos distintos.** (a) La energía del giro (1, 1, 2)/6: es la que falta en Z8-I. (b) El coste de la materia en la carga común, (1/2) ÷ 3 (R10848): *sí* vale en Z8-I, porque sale de tener tres planos y supersimetría. (c) La hipercarga del quark. Mezclarlos es la fuente de casi todas las frases de la tabla.

## 4. Contradicciones entre nuestros informes

1. **«Causa».** `core-statement.md:156` y `DIVULGACION.md:1280` dicen «la causa que tenemos es 8 − 6 = 2». `core-free` (R12520) muestra que el 4 no necesita seis direcciones libres; es la lectura de un caso. Y 8 − 6 usa el 6 que habría que explicar. *Debe decir «la cuenta», no «la causa».*
2. **«Débil» significa cuatro cosas.**
   - la fuerza débil, SU(2): flechas 7 y 9;
   - que el primer orden valga: basta para el 4;
   - floja a toda distancia, también dentro: `core-hyp.md:39` y `:60`, `core-trunk.md:87` y `:129`, `PROGRESS.md:247`, `:555`, `:569`, `DIVULGACION.md:453` y `:895`. R13240 lo parte en dos y dice que la frase pide menos;
   - el número *a* en la longitud de la cuerda, 1/25 eléctrico o 1/50 de color: argumento del protón. No tiene un sentido común a todas las D (R13547).
3. **D = 2 y D = 3.**
   - `core-chain.md:71`: una D impar deja una dirección interna quieta. Vale con una operación. Con varias se llega a D = 3 (R11822, `core-halves.md:45`).
   - R12520 cubre D de 3 a 10. D = 2 solo cae por mano y antimano (`core-review2`). Hay que decir las dos cosas juntas.
   - `core-light.md` decía que lo ligero quita 2 y 3. **Ya corregido** en la integración 83; el título de R13460 se lee aún como afirmación si no se mira su estado.
4. **Supersimetría en el espacio.**
   - *Se supone* en la versión B, `core-classes`, `core-second2` («tres planos, deducido»), `core-gauge2d`, R8397 y las cuatro cuerdas guardadas.
   - *Está ausente* en la versión A de `core-chain`, y en todo mundo de D = 8 con quarks de una mano.
   - *No se usa* en la frase congelada (R8340, R13084).
   - Choque: «el 3 es el primero que separa materia de antimateria» es falso sin ella (`core-classes.md:44` y siguientes, media vuelta en tres planos).
   - Choque numérico: el argumento del protón usa 1/50 *sin* supercompañeras. Con ellas, 1/25, y casi la mitad del camino la pone m_S (R13524).
5. **Color equilibrado.** La frase lo pone como dato. En D = 4, si solo quarks y antiquarks llevan color con mano, sale de la suma cúbica. `core-statement.md:106` lo tacha como resultado por circular. Las dos cosas son ciertas: *entra* para quitar D = 8 y *no se puede* contar después como acierto.
6. **El tronco.** La página para el propietario de `core-trunk.md` sigue diciendo «cuatro frases a mano». La nota de arriba dice una, y R13140 dice dos palabras.

## 5. ¿Son independientes los hechos?

| Hecho | ¿Basta solo? | ¿Independiente? |
|---|---|---|
| H1. Mano del quark bajo la fuerza débil | **No.** Con el techo 10 deja 4 y 8 | sí |
| H2. Color equilibrado | **No.** No quita ninguna D | **no es prueba nueva**: en D = 4 sale solo. Ayuda a H1 contra D = 8 |
| H3. Protón ligero, con peso que no es de sus quarks | **No.** Pide color débil en la cuerda, seis quarks y estimaciones de 8 a 10 | sí como mecanismo: mira cómo crece una fuerza, no la mano |
| H4. Momento constante sin gastar | **No es un hecho detrás del 4: es el 4** | es la definición de D dicha de otro modo |

- **H1 sin H2.** H1 y supersimetría en el espacio dan D = 4 sin equilibrio de color (R8226, R12283). Cambia un dato por una hipótesis no observada.
- **H4.** Leo «momento constante sin gastar» como el momento libre de las direcciones que ningún lado gira (`core-large`, R10860 a R10862). Contarlas y sumar 2 es contar D.
- **H1 y H3 no son del todo ajenos.** Los quarks son ligeros por tener mano. Pero H3 solo pide que lo sean, no por qué.

**Balance:** dos selecciones por caminos distintos, una ayuda y una repetición. Que dos coincidan da confianza en que la descripción es coherente. No la da en que haya causa: las dos se midieron en el mismo mundo de 4.

## 6. Cálculos que propongo

**Ninguno convertiría hoy la selección en causa con lo que tenemos.** Propongo dos, y el tercero lo dejo vacío.

**A. La historia, una sola vez.** *Qué:* todas las direcciones empiezan cerradas y pequeñas, con cuerdas enrolladas que las frenan. Dos cuerdas se encuentran si 2 + 2 ≥ D (Brandenberger y Vafa). Calcular el cociente entre encuentros y expansión para 1, 2, 3… direcciones abiertas, con nuestra intensidad.
- *Cuánto:* una página a mano y un programa corto, menos de una hora mía.
- *Qué lo mata:* que el cociente sea menor que 1 también con 3 direcciones; o que un giro solo a la derecha deje sin círculo donde enrollar a las seis internas, como en nuestras cuerdas.
- *Pronóstico:* probablemente muere. `core-large` §4 ya recogió dos trabajos en contra: los encuentros son demasiado raros (Danos, Frey y Mazumdar, hep-th/0409162) y tres direcciones grandes no es lo más probable (Easther y otros, hep-th/0409121).
- *Si vive:* da «4 como mucho». La mano cierra por abajo sin usar el color equilibrado, porque 8 queda fuera por el techo. Sería media causa.
- *Por qué no es uno de los caídos:* añade un comienzo. La supercuerda plana de 10 no es contraejemplo, porque ahí la pregunta es a cuál se llega.

**B. El signo que falta en M56.** *Qué:* si la fuerza oculta empuja hacia dentro o hacia fuera al par 289 + 297, que abre una quinta dirección (`core-cause4` lo dejó abierto).
- *Cuánto:* no doy tiempo; depende de sacar los umbrales del par.
- *Qué lo mata:* que empuje hacia fuera.
- *Si vive:* M56 se quedaría en 4 con la intensidad fija a mano. **No es una causa del 4**: decide si M56 puede contarse como mundo que dura.

**C. Nada.** Cambiar «color equilibrado» por «dura» pediría estudiar mundos de 8, que está aparcado, y seguiría siendo una selección.

**Qué entrada falta.** Una de dos: un estado inicial con su dinámica, o un principio que prohíba la supercuerda plana de 10 dimensiones. No tenemos ninguno. Si A muere, lo honrado es escribir «el 4 se selecciona» y dedicar el esfuerzo a la viabilidad de las cuerdas.

## 7. Registro, solo correcciones

| ID | Texto | Estado |
|---|---|---|
| R13640 | No property shared by the flat supersymmetric 10D closed string and its small circles (closed, weak, flat, uniform, lasting) can imply D = 4; a cause must add an observed fact, a held coupling, broken supersymmetry or a history | heuristic, by hand; known vacuum degeneracy |
| R13641 | Control: the Z8-I turn has right vacuum −1/8 = −2 × 1/16, so the step 2 cost already gives 2; 1/72 and 1/144 are not needed for D = 4 with hand | symbolic; index 24 from R8397 |
| R13642 | Correction to the texts "the cause we have is 8 − 6 = 2": it is a count for a free interior, not a cause (R12520) | symbolic |
| R13643 | Balanced colour is an input against D = 8 and automatic in D = 4 when only 3 and 3bar carry handed colour; it must not be counted as separate evidence | symbolic |
| R13644 | The facts behind D = 4 are two independent selectors (hand, light proton), one auxiliary and one restatement; none suffices alone | heuristic |
| R13645 | Three different 1/6: energy of (1,1,2)/6, common-charge cost with three planes, hypercharge; only the first is absent in Z8-I | symbolic, uses R10848 |

## 8. Límites

- Un autor, el mismo modelo que escribió casi toda la cadena. Una lectura hostil mía no sustituye a una de fuera.
- He leído informes y registro. No he repetido los programas de otros ni abierto los artículos que citan; de los dos de la sección 6 leí ahora el resumen.
- La lista de cuatro añadidos de la sección 2 es la que veo, no un teorema.
- La lista de frases sobre 1/6 sale de una búsqueda por texto en `PROGRESS.md`, `DIVULGACION.md` y los informes `core-*`; puede faltar alguna.
- `core-held` y `core-review5` estaban sin integrar al leerlos.
- No se ha construido ninguna cuerda ni calculado nada nuevo fuera de D = 4. Pasados: el programa y `ruff`. Sin pytest ni Lean.

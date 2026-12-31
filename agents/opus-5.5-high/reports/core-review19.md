**Decisión en 4D que cambia: el borrador de la ley sin la premisa 3 está listo con siete cambios de palabras. Para sustituir a la tercera edición falta solo que Astra lea el paso 1.**

- **Eslabón de la ley:** la cadena entera, del 24 y el 12 al 4.
- **Impuesto:** 9 condiciones; otras 3 se miden en 4D y se extrapolan. No añado ninguna.
- **Deducido:** que la gravedad no lee un segundo giro (sí se deduce; una prueba retocada), y la regla de los compañeros en un lado de 12.
- **Seguir o cerrar:** se cierra la lectura interna. Otra ronda de la misma línea ya no decide nada.

# core-review19: el borrador entero, leído como enemigo

> **Nota del 31 de diciembre de 2026, integración 98.** Los pasos R15322 y R15323 tienen segundo lector de la misma línea ([core-review27](core-review27.md)): {G, G} = 2T vale en todo D ≥ 4 (R15941), y para 12 + 12 no hacen falta ni el lema de Astra ni el signo común (R15944). El tope 10 no usa esa regla (R15940).

> **Nota del 31 de diciembre de 2026, integración 96.** La ley en vigor es ya la cuarta edición, [core-law](core-law.md) (R15200); la tercera está entera en [core-law3](core-law3.md). El borrador se ha adoptado. Su última frase pedía que otro modelo leyera R15080 a R15082 y R15180: Astra ha leído una parte, no la ley entera.

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15320 a R15327. Programa repetido, misma salida. *R15320 a R15323 entran como heurísticos, por debajo de lo propuesto:* son a mano y descansan en R15241, R15081 y R15180. Los siete cambios de palabras están en [core-law4](core-law4.md). La objeción que queda en la sección 4 tiene respuesta: la igualdad sale de que todos los quarks pesan (R15405, [core-balance](core-balance.md)). Astra ha leído después el mecanismo del paso 1 y pide escribir unas juntas; la nota está en core-law4.

## Una página para el propietario

**La pregunta.** Las piezas del borrador se habían leído una a una. ¿Aguanta la cadena entera usando *solo* las 12 condiciones escritas?

**Respuesta: sí, con siete cambios de palabras.** No he encontrado ningún mundo que cumpla la lista y no tenga 4 dimensiones.

**Lo que se usaba sin estar escrito:**

1. *Finitas cuerdas de cada masa.* «Energías separadas» no lo dice. Con infinitas cabe un segundo giro.
2. *La relatividad, también en el paso de la mano.* Que el antiquark tenga la mano de su quark en 10, 6 y 2 dimensiones es relatividad.
3. *Los choques, a orden más bajo, no tienen saltos raros:* solo polos.

**Lo que sobra:**

4. *La frase especial para 12 + 12* («toda la regla vuelve con un mismo signo»). Sale de lo demás.
5. *«Un solo vacío».* Con dos hay dos mundos que no se tocan. Basta mirar el nuestro.

**¿«4 dimensiones o más» es hacer trampa?** *Como condición, sí. Como aviso, no.* El paso 1 compara dos direcciones a lo ancho, y con menos de 4 dimensiones no las hay. Los mundos de 2 y 3 los quita la mano del quark, sin cuerdas.

**¿Se deduce de verdad que no hay un segundo giro?** *Sí.* Un paso fallaba en un caso: dos mundos, cada uno con su gravedad. Entre ellos el choque es 1 − 1 = 0. La conclusión se salva, porque cada mundo choca consigo mismo: 1 + 1 = 2.

**La objeción que queda.** «Tantos quarks como antiquarks zurdos» se mide aquí. En 4 dimensiones, además, las cuentas lo obligan. En 8 no lo obligan: allí se lleva como dato. *La ley compara mundos con nuestros quarks; no explica por qué son así.*

**Confianza:** *a mano, con pequeñas comprobaciones por código. Misma línea que los autores: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15320 a R15327, propuestas. [Derivación propia](core-review19-derivation.md), en un commit anterior a la lectura. *No es ciega del todo:* el cuaderno de prioridades, que leí antes, resume las pruebas. Programa: [core_review19.py](../scripts/core_review19.py); salida: [core_review19.txt](../data/core_review19.txt).

Leídos sin fusionar: core-law4 (84fc42ce), core-lasttwo (39cd1ba3), core-review18 (35dbbd70), core-split12 (48cfec43), core-attack2 (8d20081d). Integrados: core-partner, core-d8join, core-review17 y la sección 5 de core-review11.

**Notación.** Números = condiciones de core-law4 (la 10 ya no está). A lo ancho hay D − 2 direcciones. ψ = pareja de una posición. G = regla de los compañeros del interior, de peso 3/2. T′ = segundo giro.

## 1. La cadena, línea a línea

| Línea | Condiciones que usa | ¿Algo fuera de la lista? |
|---|---|---|
| Lados de 24 y 12 | 1, 2, 3, 4, 5, 7, 9, 11, 12 | «solo polos» y «finitas por masa» |
| Tope 26 | las de arriba | no |
| Tope 10 | las de arriba, 8, F1 | no |
| No impares (incluye 3) | 3, **9**, F2 | la 9 no constaba |
| No 10, 6, 2 | 3, 6, **9**, F2 | la 9 no constaba |
| No 8, con 24 + 12 | todo lo anterior, 13, F3, F4 | no |
| No 8, con 12 + 12 | como el tope 10, y F3 | la frase especial de la 12 sobra (sección 3) |
| Queda 4 | – | «queda» no es «existe». Que exista lo dicen las cuerdas conocidas |

**Dónde mi derivación falló y el borrador no.** Yo saqué 24 y 12 del peso del punto de unión, sin usar cuerdas pesadas. *Es un atajo falso.* Supuse que la unión lleva la pareja del gravitón sin nada encima. Con un nivel encima entra 6 + 6: 6/16 + 9/8 = 3/2 por lado, igual que 24 y 12. **Hacen falta las cuerdas pesadas**, como dice core-partner. La 9 tiene que decir «con cualquier masa».

**Lo que no he rehecho:** la lista de 69 operadores de core-review18. *Es el sitio donde el paso 1 puede caer.*

### 1.1 Los cinco sospechosos

| | Sospecha | Veredicto |
|---|---|---|
| a | ¿Sale de la lista que exista un quark de giro 1/2 en el lado de 12? | **Sale de F1 y la 8, no de la lista sola.** Un lado de 24 no tiene giro propio y sus posiciones giran en enteros. En el de 12 el giro es ψψ. Un giro 1/2 *es* el sector R. No hay círculo |
| b | {G, G} = 2T | **Se deduce** (sección 3). La cadena no lo necesita para el 24, el 12, el 26 ni el 10. Con él, el 8 se acorta |
| c | Nivel positivo y un solo campo de dos índices | **Bien.** Basta nivel de color distinto de cero. La suma solo se usa en 24 + 12, y allí un campo de dos índices solo puede ser ψ por posición, con un vacío. Los campos con espín en los dos lados solo existen en 12 + 12, donde el color ya no cabe |
| d | La carga y ψχ vuelven con el mismo signo | **Se deduce o no hace falta** (sección 3) |
| e | Relatividad completa en D = 8 y 10 | **Supuesta, no deducida:** es la 9. «Un observador rápido» no la da. Contraejemplo: la cuerda de Mandelstam por debajo de 26, que cumple la 11 y no la 9 |

## 2. ¿Se deduce P5′? Sí, con el paso 1 retocado

**¿Es invertible la matriz del choque?** Cerca de t = 0 el choque es (s²/t) × K. K es la suma, sobre todo lo que tira a distancia, de tirón × tirón.

| Caso | K en AA, AB, BA, BB | ¿Invertible? |
|---|---|---|
| Dos sectores que *solo* se ven por la misma gravedad | 1, 1, 1, 1 | **sí** |
| Dos sectores, cada uno con su gravitón | 1 + 1, 1 − 1, 1 − 1, 1 + 1 | **no** |

**El conjunto más pequeño donde el paso falla:** dos partículas, A y B, y dos gravitones. La suma de los dos tira igual de A y de B, así que la frase «la gravedad tira de toda cuerda según su momento» *se cumple con ese gravitón*. Pero la diferencia resta, y A no choca con B. core-lasttwo pedía «un solo gravitón» y daba por bueno que ya estaba en la lista. *Antes de saber qué lados hay, no lo está.*

**La reparación no pide nada nuevo.**

1. Un tirón extra de giro 2 tiene su propia carga: Σ g p se conserva. Si A y B tienen g distintos y chocan cambiando de dirección, (g_A − g_B)(p − p′) = 0. No puede ser. *O tienen los mismos tirones, o no chocan entre sí.*
2. Los estados se separan en sectores. Dentro de uno, K = 1 + Σ g² ≥ 1: invertible.
3. T′ no puede llevar de un sector a otro. Llevaría un par AA, que choca, a un par AB, que no choca.
4. En cada sector vale la prueba de core-lasttwo, pasos 2 a 5. *Mi cuenta independiente da lo mismo:* cambiar el ángulo quita el término (ωp)², y las normas positivas quitan ω², que no tiene signo fijo. **T′ = 0.** ∎

*El paso 1 usa que los tirones de giro 2 se pueden medir a la vez.* Lo escribe con sus hipótesis [hep-th/0007220](https://arxiv.org/abs/hep-th/0007220), que solo he abierto en el resumen.

**Otro hueco, cerrado.** core-lasttwo *da por bueno* que nada sin masa tenga giro 3 o más. Se deduce para lo que tira de H a orden cero. Su carga sería Σ g p p. Tomo una cuerda con g ≠ 0 y otra igual. Se ven por ese tirón, luego chocan. Pero en un choque que cambia el ángulo los cuatro p p son independientes, y todos los g son cero: contradicción. *El programa comprueba el rango en D = 4, 6, 8 y 10.*

**Lo que sí hace falta escribir:** un número *finito* de cuerdas de cada masa. «Separadas» no basta: con infinitas copias que giran, T′ vive.

### 2.1 ¿Depende de q el operador del punto, en el lado de 12?

- *Como lo dice la 12* («un operador local fijo»), **no, por hipótesis.** Un número que dependiera de q no sería un operador del punto. El momento entra solo a través de ∂X.
- *Deducirlo de 2b y 2c* es un argumento, no una prueba. He leído la sección del vértice de [hep-th/9703030](https://arxiv.org/abs/hep-th/9703030): el operador es ψ·∂X en el punto, uno por lado, sin q escrito. Atribuye a Mandelstam que sin él no hay relatividad.
- **Consecuencia:** quitar del texto que la 12 «es 2b y 2c» como si fuera un hecho. Con la 12 impuesta, nada depende de ello.
- *Aviso:* la fuente nombra vértices de más cuerdas, que salen de términos de contacto. La 12 debe hablar solo de la unión de *tres* cuerdas. La ley no pide más.

## 3. {G, G} = 2T sale de la lista, y la frase del signo sobra

**Ya estaba casi hecho.** core-review11, sección 5 (R14463 a R14466), sacó G en D = 4 del cierre de los empujones, *imponiendo* que fueran locales por lados. R15081 y R15180 ahora deducen eso. *Luego vale con la lista nueva,* si esos dos aguantan.

**Paso a D = 8, a mano.** El trozo propio del empujón es Rⁱ, de peso 2 y con un índice.

1. Con seis direcciones y nivel 1, solo cabe ψⁱ por algo de peso 3/2, o ∂ψⁱ por un fermión neutro. Lo segundo cae por los términos con un α, como en R14465. Queda Rⁱ = ψⁱG.
2. Al comparar dos empujones sobre un estado interior de peso h sale ψ¹ψ²{G, G}. La relatividad pide 2h × giro. Luego **{G, G} = 2T**. *Por código en cuatro estados con h = 1/2, 1, 3/2 y 2: con G cuadra; con 2G y con G/2, no.*

**El signo.** Si al rodear una cuerda una parte de G volviera con ψ y otra con el signo contrario, solo la primera entraría en el empujón de esa cuerda. Ella sola tendría que dar 2T entero. A la otra le quedaría norma cero: no existe. *G vuelve como ψ. Y la pareja χ de una corriente J sale de J y G, así que vuelve con el signo de J por el de G.*

**El 8 con 12 + 12, en tres líneas,** sin la frase especial, ni paridad de uniones, ni lema 2:

1. El lado que da el giro 1/2 al quark no lleva ninguna fuerza no abeliana (R15260).
2. Color en el otro lado: ocupa 4 y caben 3.
3. Color en parte con portadores de espín en los dos lados: su parte par es SU(2) × U(1) o SO(3), que no es abeliana y ocupa un lado. En ese lado no quedan estados de giro 1/2 sin masa, y esos portadores los necesitan. No existen. ∎

*La 3 usa el lema de Astra (R14666) para la parte par.* No sustituyo ese lema; sobran los demás.

## 4. Los hechos: ¿suponen la respuesta?

| | ¿Se puede decir en otra D sin suponer 4? | Objeción |
|---|---|---|
| **F1** | sí: «cambia de signo al dar una vuelta» | ninguna |
| **F2** | sí: «zurdo» es una de las dos manos a lo ancho, si D es par. En D impar la frase no se puede cumplir | no supone 4: sirve igual en 8, 12, 16… Pide que D cuente las direcciones donde el quark *vuela libre*. Un mundo de 10 con 6 enrolladas cuenta como 4 |
| **F3** | sí | **la más seria.** En 4D la igualdad quark–antiquark la exigen las cuentas. En D = 8 la suma color⁵ se puede pagar, y la igualdad es un dato traído. Hay que decirlo |
| **F4** | sí | se extrapola: que quarks y W sigan ligeros en un mundo de 8 |

*Ninguno supone el 4.* Juntos dicen «nuestros quarks, tal como son», y la ley pregunta dónde caben.

## 5. ¿Qué condición se puede quitar?

| | ¿Se puede quitar? | Mundo que entra |
|---|---|---|
| 1, cerrada | no | quarks como cuerdas abiertas entre membranas: vuelve el 8 |
| 1, **orientada** | **parece que sí** | ninguno. Sin orientar, los dos lados son iguales: 24 + 24 no tiene quarks, y en 12 + 12 cada copia del color pide 4 > 3. *A mano, sin segundo lector: hoy no la quitaría* |
| 2 | no | cuerdas fuertes: la prueba no se aplica |
| 3 | no | con paredes, partículas de una mano también en D impar; con una fuerza que cambia de un sitio a otro, la garganta SU(16) en D = 8 (core-attack2, clase 6) |
| 4, separadas | no | un interior sin cerrar: otra dirección donde se vuela libre, y D deja de contarlas todas |
| 4, **finitas por masa** | *hay que añadirla* | infinitas copias que giran, con T′ ≠ 0 |
| 4, **un vacío** | **sí** | dos mundos que no se tocan. Con normas positivas y finitos estados, los de peso cero se separan en proyectores, y cada cuerda vive en uno. *Basta decir «miramos el mundo de nuestro quark»* |
| 5 | no | sobre el papel, 18 + 6 con el gravitón 3/2 + 1/2 |
| 6 | quizá | no conozco ninguno. En una superficie local cada estado trae su conjugado, con carga y giros opuestos: es la antipartícula. *Idea, sin probar tras los descartes* |
| 7 | no | tubos de color con gravedad añadida, contenido 2 |
| 8 | no | quarks pegados a una pared o en cuerdas abiertas |
| 9 | no | la cuerda de Mandelstam por debajo de 26 |
| 11 | no se sabe | ninguno conocido; la prueba la usa |
| 12, un punto | no se sabe | ninguna cuerda completa; sí el espectro 6 + 6 |
| 12, **mismo signo** | **sí** | ninguno (sección 3) |
| 13, F3, F4 | no | el 8, sobre el papel. No conozco una cuerda real de 8 con esos quarks |

*Uso de core-attack2:* que la 11, la 12 y P5′ no echen solas a ninguna cuerda publicada no permite quitarlas. *P5′ sale porque se deduce; las otras dos sostienen la prueba.* Quitarlas dejaría una ley creíble por ejemplos, no demostrada.

### 5.1 «D ≥ 4» y «de esa misma cuerda»

- **«D ≥ 4».** *Como condición de la ley sería pedir parte de la respuesta:* quitaría el 2 y el 3 a mano. No hace falta. Es el alcance del paso 1, que compara dos direcciones a lo ancho, y de T′ = 0. El 2 y el 3 los quita F2 con 3, 6 y 9, sin cuerda. **Aceptada como aviso, no como fila.**
- **«De esa misma cuerda».** **Aceptada** en la 7. La 8 ya lo dice.

## 6. Veredicto

**Listo con estas palabras cambiadas.** El borrador es coherente como texto condicional. *Para sustituir a la tercera edición falta lo que ya se sabía:* que Astra lea core-partner 1.2 y la lista de core-review18. Todo el paso 1 cuelga de ahí. Si cae, no se salva con nada de este informe.

| Dónde | Poner |
|---|---|
| Condición 2 | «interactúa poco: orden más bajo, también por dentro; *los choques, a ese orden, solo tienen polos*» |
| Condición 4 | «X y un resto ajeno a X; *por debajo de cada energía el resto tiene un número finito de estados*. Si hay varios vacíos, se mira el mundo de nuestro quark» |
| Condición 7 | «el gravitón es un estado *de esa misma cuerda*» |
| Condición 9 | el texto de core-lasttwo, sección 5, añadiendo «*con cualquier masa y en cualquier D*» |
| Condición 12 | «*tres* cuerdas se unen en un punto: un operador local fijo, sin marca, también con una cuerda corta de p⁺ pequeño no nulo». **Quitar** la frase «Solo en 12 + 12…». La nota «es 2b y 2c» pasa a «*parece* ser 2b y 2c» |
| Debajo de la tabla | «El paso 1 habla de D ≥ 4, donde hay dos direcciones a lo ancho. *No es una condición:* el 2 y el 3 los quita F2» |
| F3 | «en 4D las cuentas obligan a esa igualdad; en D = 8 se lleva como dato» |

**Y tres arreglos en el resto del texto:**

1. Tabla 1.3: la 9 pasa a la fila de la 3 («la mano deja de servir: desde 2»). En 3, punto 2: «relatividad (9), localidad y energía positiva (6)».
2. Página del propietario: la frase de la ley debe decir «una cuerda cerrada *que interactúa poco*». La última de las cuatro frases (segundo giro) se quita: quedan tres. En la tabla, 9 y no 10.
3. Sección 2.2, 12 + 12: sustituir por las tres líneas de la sección 3 de aquí, si se integra R15260.

**Cuenta final: 12 condiciones, 9 impuestas y 3 extrapoladas.** *Igual que en core-lasttwo; cambian los trozos de dentro.*

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15320 | Step 1 of the proof of R15241 needs a repair: with one graviton per sector the leading collision matrix is singular between sectors (1 - 1 = 0) although a common graviton pulls equally on all; inside each sector it is at least 1, and a conserved T' cannot link sectors, so P5' still follows; two sectors that meet only through one gravity do not break it | symbolic, by hand; small checks by code |
| R15321 | A massless particle of spin 3 or more with zero-order pull on heavy strings is excluded by the same collisions, so R15241 need not assume it; finitely many states of each mass must be written as a condition | symbolic, by hand; rank by code |
| R15322 | On the new list the interior rule G with {G, G} = 2T follows on a side of 12: in D = 4 from R14463 to R14466 once R15081 and R15180 give local pushes; for D = 8 by the same closure | symbolic, by hand, conditional; four states by code |
| R15323 | The common sign of R15162 follows from that closure and positive norms, so the extra sentence for 12 + 12 can leave condition 12; D = 8 with 12 + 12 falls by R15260, the room 4 against 3 and Astra's lemma R14666 | symbolic, by hand; conditional on R15260 and R15322 |
| R15324 | The weight of the joining point alone does not give 24 and 12: 6 + 6 with the graviton's partner one level up also has 3/2 per side, so heavy strings are needed | symbolic |
| R15325 | The hand step (odd D and D = 2, 6, 10) uses relativity, condition 9; without it no dimension from 2 upwards is excluded; D >= 4 is the range of step 1 and not a condition, since D = 2 and 3 fall by the hand | symbolic, bookkeeping by code |
| R15326 | None of the facts F1 to F4 assumes D = 4, but the equality of left quarks and antiquarks, forced by anomalies in D = 4, is an imported datum in D = 8 | heuristic |
| R15327 | VERDICT: the conditional draft of the law read whole holds with twelve conditions, nine imposed, after seven changes of wording; it replaces the third edition only when another model has read R15080 to R15082 and R15180 | heuristic |

**Dependencias:** R15320 y R15321 de R15240 y R15241; R15322 de R14466, R15081 y R15180; R15323 de R15322, R15260 y R14666; R15324 de R15246; R15325 de R13001; R15327 de R15200, R15247 y R15320 a R15326. Libres: R15328 a R15339.

**Correcciones a otros:**

- **R15241:** «un solo gravitón» no está en la lista antes de saber los lados; ver R15320. Añadir «finitas de cada masa».
- **R15162, R15163:** la hipótesis del signo se deduce; ver R15323.
- **R15201:** «hand» usa también la 9.
- **R15244:** sigue heurístico; no usarlo para decir que la 12 «no es nueva».
- **core-split12, sección 8,** preguntaba si {G, G} = 2T sale de la lista: *sí, con R15322.*

## 8. Límites

1. Misma línea y mismo modelo que los autores. **No cuenta como revisión de fuera.**
2. No he rehecho los 69 operadores, los exponentes de la unión de core-partner ni el valor 1/12 de la suma de D = 8.
3. La extensión de G a D = 8 y el argumento del signo son míos y a mano, sin segundo lector. El programa prueba cuatro estados de un interior libre, no el caso general.
4. La tabla de la sección 4 del programa es contabilidad escrita a mano.
5. *Fuentes abiertas:* hep-th/9703030 (sección del vértice); hep-th/0007220, hep-th/9605147 y 1007.0435, solo resúmenes. Las dos últimas no sostienen nada aquí. La cuerda de Mandelstam por debajo de 26, la garganta SU(16) y los tubos de color los cito por core-attack2.
6. **Ejecutado:** `core_review19.py` y `ruff` sobre él. Ni pytest ni Lean.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*; la tercera edición sigue en vigor.

## 9. Siguiente paso

Una sola cosa: que Astra lea core-partner 1.2 y la lista de core-review18, 2.1. Si aguantan, quien coordine escribe la cuarta edición con la tabla de la sección 6. *No hace falta otra lectura de esta línea.*

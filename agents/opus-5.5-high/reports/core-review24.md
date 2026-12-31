**SE SOSTIENE CON ESTAS PALABRAS. No encuentro un mundo de otra D que cumpla lo que la ley quiere decir. Sí encuentro frases que, leídas al pie de la letra, fallan: F2 no la cumple ninguna cuerda, y F4, leída a la energía de la W, ya lleva el 4 dentro.**

- **Eslabón de la ley:** 10 → 4, y la frase entera. **Decisión en 4D que cambia:** las palabras de F2 y F4, y una fila de la tabla 1.3.
- **Impuesto:** las 12 condiciones de la cuarta edición, sin tocar. **Deducido:** nada nuevo en la cadena. La masa de la cuerda sale de la lista, con una frase que faltaba.
- **Seguir o cerrar:** se cierra. La tabla de la sección 6 está lista para la integración 97. *Queda una pista (sección 4): un camino corto al 4 que no usa la 13.*

# core-review24: la cuarta edición leída entera por un enemigo

> **Nota del 31 de diciembre de 2026, integración 98.** El camino corto (R15765) está recogido y corregido en [core-far](core-far.md): usa las condiciones 1 a 9, también la 4 y la 5; *cuenta dimensiones disfrazadas* y se queda como control del «no 8» (R15800 a R15807).

## Una página para el propietario

**La pregunta.** ¿Se puede leer la ley de principio a fin y colar un mundo que no tenga 4 dimensiones?

**Respuesta.** No, si se escriben bien dos hechos de los quarks.

**1. La mano, sin la palabra «mano».** Una antipartícula gira al revés en todos los planos. ¿Puedo deshacer eso dando la vuelta al aparato?

> Dar la vuelta a un plano solo es un reflejo en un espejo, no un giro. Dar la vuelta a dos planos a la vez sí es un giro.

- 6 dimensiones: 2 planos, una pareja. Se deshace.
- 8 dimensiones: 3 planos, una pareja y uno suelto. No se deshace.
- 10 dimensiones: 4 planos, dos parejas. Se deshace.
- 5, 7 y 9: sobra una dirección, que sirve para deshacerlo siempre.

Donde se deshace, hay un antiquark que gira igual que el quark y siente la débil igual. *Aquí no pasa.* Quedan el 4 y el 8.

**2. «Fuerzas parecidas a las nuestras».** Por encima de 4, toda fuerza se debilita al bajar la energía. En 8 dimensiones, si es como la nuestra en la cuerda, en la W es 10⁶⁷ veces menor que 1. *Hay que decir dónde se compara: en la cuerda.*

**3. Una pista.** Si se compara en la W, el 5, el 6, el 7… caen todos a la vez, y la cuenta de cargas del 8 sobra. *Es bonito, pero es medir que la fuerza no se apaga, o sea, contar dimensiones por otro lado.* Idea por revisar.

**Confianza.** *Signos y números, por código. El resto, a mano. Un autor, de la misma línea. Nada de esto explica por qué hay 4.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15760 a R15767, solo propuestas. Programa: [core_review24.py](../scripts/core_review24.py), menos de un segundo; salida: [core_review24.txt](../data/core_review24.txt). La lista a ciegas (apéndice A) está en el commit 7b03c250, anterior a abrir los informes. No reclamo novedad.

## 1. F2: qué hace la antipartícula

**Derivación propia (R15760).** Un estado rápido de giro 1/2 es una lista de signos, uno por plano a lo ancho.

1. La antipartícula, con el mismo vuelo, tiene todos los signos cambiados (condiciones 6 y 9).
2. La débil no distingue direcciones (3 y 9). Si siente un estado, siente todos los que salen de él al girar.
3. Girar permite permutar planos y cambiar los signos *de dos en dos*. Si sobra una dirección, también de uno en uno.
4. Luego con D par hay dos clases, y las separa el producto. *Es la única función de los signos que no cambia, salvo darle otro nombre.* Con D impar hay una sola clase.

| D | Planos | Dirección suelta | Clases | ¿El antiquark puede girar como el quark? |
|---:|---:|---:|---:|---|
| 4 | 1 | 0 | 2 | **no** |
| 5 | 1 | 1 | 1 | sí |
| 6 | 2 | 0 | 2 | sí |
| 7 | 2 | 1 | 1 | sí |
| 8 | 3 | 0 | 2 | **no** |
| 9 | 3 | 1 | 1 | sí |
| 10 | 4 | 0 | 2 | sí |
| 11 | 4 | 1 | 1 | sí |
| 12 | 5 | 0 | 2 | **no** |

Coincide con R14960 y R15680. En D = 2 y 3 no hay planos: un solo estado, y el antiquark lo comparte.

**Otras definiciones razonables.**

| Definición | D = 6 | D = 8 | D = 10 | Qué da |
|---|---|---|---|---|
| signo en un plano | depende de cómo se gire el aparato | igual | igual | solo 4; *cuenta direcciones* |
| cuál de las dos clases de estados | los dos giros independientes de sus 4 direcciones | dos clases, y una es la antipartícula de la otra | dos clases, cada una consigo misma | lo mismo que el producto |
| la del espacio entero (Weyl) | igual | igual | igual | para algo sin masa coincide con el producto |
| en reposo | no hay mano | no hay | no hay | *vuelven 5 y 9* (R14961) |
| solo «distingue el espejo» | sí se ve | sí | sí | todos los pares |
| **mismo vuelo y mismo giro: quark sí, antiquark no** | imposible | posible | imposible | **4, 8 y 12, sin definir mano** |

**La última es la mejor (R15761).** No nombra planos, productos ni paridad de D. Vale igual en D impar y en 2, donde el texto de core-facts no se puede leer: allí no hay producto que no cambie. Tampoco nombra el 1/2, y así se puede quitar F1 sin quitar F2, que es lo que hace la tabla 1.3.

**El agujero de verdad (R15762).** core-facts escribe que la débil no siente «a los de *ninguna* otra clase con color». ¿De qué lista de partículas?

- *De todas:* falso en toda cuerda. Entre las vibraciones pesadas hay quarks de los dos giros que sienten la débil, con sus antiquarks. También M50-26 fallaría.
- *De las que se han visto:* corto. Un antiquark «espejo» sin descubrir pagaría la suma de D = 8.
- *Lo que la prueba usa:* **las que no pesan antes de que la débil se rompa.** Las otras vienen en parejas y suman cero.

*¿Está medido eso?* En nuestro mundo, algo así pesaría por el mismo camino que el top, y cambiaría cuánto se produce el Higgs. core-facts lo cuenta para un sextete, a orden más bajo. *Para un doblete espejo no he hecho la cuenta ni he abierto un límite directo.*

## 2. Un intento de mundo en cada D

| D | El mejor intento | Qué frase lo mata |
|---:|---|---|
| **5** | quarks en una pared de 4 y gravedad en 5 | **3:** «igual en todas partes, sin paredes». Sin pared, F2: el quark rápido siente la débil con todos los giros. En reposo sí tendría mano: por eso F2 dice «a gran velocidad» |
| **6** | cuerda publicada con quarks de una mano (R8382) | **F2,** mitad del antiquark |
| **7** | como en 5; aquí ni en reposo | **F2** |
| **8** | cinco variantes, abajo | **13,** con F2, F3 y F4 |
| **9** | como en 5 | **F2** |
| **10** | cuerda con quarks de una mano (R8383) | **F2,** mitad del antiquark. *Además no cabe el color:* 12 − 8 × 3/2 = 0 en un lado, y no hace falta decirlo |

**D = 8, variante por variante:**

| Intento | Lo mata |
|---|---|
| quarks sin masa propia, que pesan porque el color los encierra | F3: «masa *propia*». Sin esa palabra, el 8 entra. *Un color flojo en la cuerda tampoco parece encerrar en 8* (R14983) |
| sextetes que sienten la débil: 7 (3,2) + 14 (3̄,1) + (6̄,2) + 2 (6,1) | F2 nueva: «ni a otra cosa con color». La vieja no: un sextete no es un antiquark |
| antiquark espejo que pesa como la W | F2, *solo* si dice de qué lista habla (sección 1) |
| cuerda ligera, y el campo que da masa a la W paga | F4, primera mitad |
| cuerda pesada y fuerza muy floja en ella | F4, segunda mitad. Con nuestra m_W frente a la cuerda, el margen se acaba por debajo de 1/α ≈ 10⁶ |
| dos campos de dos índices | los lados 24 + 12: hay uno (R15203) |
| los dos lados de 12 | el color entero no cabe en ninguno: pide 4 y hay 3. Repartido, R15260 |

**Ninguno pasa.**

## 3. La escala: ¿sale de la lista? (R15763, R15764)

**Sí, con una frase que no estaba escrita.** El paso del 8 pide m_W por debajo de 3 · 10⁻⁵ masas de cuerda, o sea una cuerda por encima de 3 · 10⁶ GeV.

1. Gravedad y fuerza débil son vibraciones de la misma cuerda cerrada (1, 7 y 8) y floja (2).
2. A orden más bajo, 8πG/α′ = g²k ([hep-th/9602045](https://arxiv.org/abs/hep-th/9602045), ecuación de la sección 2, texto abierto; allí en D = 4). k es un número entero que dice cuántas veces cuenta esa fuerza: 1, 2, 3…
3. *En otra D vale igual, a mano:* G y g² llevan delante el mismo factor, la fuerza de unión de tres cuerdas en D dimensiones. Al dividir se va.
4. Luego **(m_W / masa de cuerda)² es, salvo un número pequeño, la gravedad entre dos W dividida por su fuerza débil.** *Es un número puro. Un físico de cualquier D lo mide sin ver la cuerda.*

| | gravedad ÷ débil, entre dos W |
|---|---:|
| lo que pide el paso del 8 | menos de unas 4 · 10⁻¹⁰, *incierto en unas cien veces* |
| lo medido aquí | 1,3 · 10⁻³³ |

*k mayor hace la cuerda más pesada: no molesta.*

**¿De qué mundo son las fuerzas?** Del mundo de 8, medidas por su físico. *Pero ese cociente no basta.* El margen es c g⁵, con g la fuerza **a la energía de la cuerda** (core-review22 usa ahí 1/25). Si es muy floja, se acaba. Hacen falta dos frases:

> *Entre dos W, la gravedad tira muchísimo menos que la débil* (medido: 10³³ veces menos). *A la energía de la cuerda, la débil no es mucho más floja que la nuestra allí, 1/25* (extrapolado).

**Por qué hay que decir «a la energía de la cuerda» (R15764).** Una fuerza en D dimensiones va como E^(D−4). Con M_cuerda/m_W ≈ 2 · 10¹⁶:

| D | Si vale 1/25 en la cuerda, en la W vale | Si vale 1/30 en la W, en la cuerda vale |
|---:|---:|---:|
| 5 | 10⁻¹⁸ | 10¹⁵ |
| 6 | 10⁻³⁴ | 10³¹ |
| 8 | 10⁻⁶⁷ | 10⁶⁴ |
| 10 | 10⁻⁹⁹ | 10⁹⁷ |

La segunda columna choca con la condición 2 en *toda* D > 4. **Con «fuerzas parecidas a las nuestras» sin más, un lector toma la de la W, y F4 elige el 4 ella sola.** core-facts decía que F4 se puede cumplir en 6, 8 y 10: es verdad solo con la lectura de la cuerda.

## 4. La pista: el camino corto (R15765, heurístico, sin revisar)

Lo que hace peligrosa a F4 puede decirse a la cara:

1. La W se desintegra deprisa: anchura entre masa = 2,085 / 80,4 = **0,026** ([PDG](https://pdg.lbl.gov/2024/tables/rpp2024-sum-gauge-higgs-bosons.pdf)). Es un número puro, y no nombra D.
2. A orden más bajo ese número va con la fuerza débil a la energía de la W: como mucho (m_W/M_cuerda)^(D−4), si en la cuerda no pasa de 1 (condición 2).
3. Por la sección 3, eso es (gravedad ÷ débil)^((D−4)/2) = 10^(−16,5 × (D−4)).

> D = 5 daría 10⁻¹⁶. *Sigue tú:* D = 6, 10⁻³³. Se ve 0,026. **Luego D ≤ 4,** con unas 15 potencias de margen.

Con F2, que quita el 2 y el 3, queda el **4**. *Usa la 1, 2, 3, 6, 7, 8 y 9. No usa la 13, ni F1, ni F3, ni cuánto cabe en cada lado.* Mejora «mano + protón» (R14986) en un punto: no hay que suponer que el color no encierra lejos.

**En contra, y pesa:**
- Es la misma física que R13461: una fuerza solo conserva su intensidad en 4. Aquí se compara en dos energías, y la segunda la pone la cuerda. *Se parece a contar dimensiones con la ley de Coulomb.*
- Selecciona, no causa. Y no une el 26, el 10 y el 4.
- Supone la misma D grande desde la W hasta la cuerda, y un número corriente de partículas.

*No la propongo para la ley.* Sirve de control: el «no 8» no depende solo de la 13.

## 5. Las juntas

| Paso | ¿Usa lo que dice la tabla? |
|---|---|
| 12 = 9 + 3 | **sí.** 9: la 1, 2, 4, 5, 7, 8, 11, 12 y 13. 3: la 3, 6 y 9 |
| 26, 10 y el 3 que sobra | sí: 24 + 2; 12 ÷ 3/2 = 8; 12 − 9 = 3 < 4 |
| Quitar F2 | **no cuadra (R15766).** La tabla dice «desde 2» sin tope. F2 no toca los topes: queda de 2 a 10. *El programa pone «2, 3, 4, 5, 6, 7…» porque corta la lista a seis* |
| Quitar la 3 o la 9 | sí: caen también los topes |
| Quitar F1 | sale 4, 8, 12…, usando F2. *Solo se puede si F2 no nombra el 1/2:* con el texto de la sección 6, sí |
| F4 | la tabla la marca «extrapolado». Son dos cosas: la primera mitad medida, la segunda extrapolada. *Y deducir la escala usa la 1, 2, 7 y 8.* No cambia las dimensiones que vuelven |
| La suma de D = 8 | bien, pero la cadena está en trozos. Una línea: *color⁵ suma cero porque todos pesan; el campo lee el color, luego no puede pagar nada con color³; y color³ × débil² no es cero* |
| «Orden más bajo» contra la 13 | la explicación falla: *un choque a un lazo también se apaga con la fuerza.* La buena es R15586: el empujón del vacío cumple la relatividad por sí solo; la cuenta que no cierra, no |
| M50-26 con F2 y F3 nuevas | **la cumple.** 48 estados con color = (8 + 8) × 3: solo quarks y antiquarks. Los dobletes son 3, todos de quarks. *Cuenta mía sobre números de core-exists; los repite core-review23* |
| Numeración | la 10 falta a propósito, y se dice. Correcto |

**De la lista a ciegas,** resueltas al abrir los informes: 7 y 8 (sección 3), 10, 11, 12 y 13 (la razón está en el cuerpo o en core-d8join, no en la página). Siguen en pie, y van a la tabla: 1 a 6, 9, 14 a 17 y 19. La 18 queda contestada arriba.

## 6. Tabla para la integración 97

*No he tocado core-law.md. Donde core-facts, core-lean2 @ 357edf82 y yo decimos algo de la misma frase, esta es la versión junta.*

| Sitio | Frase de ahora | Frase propuesta |
|---|---|---|
| **F1** | «los quarks giran 1/2» | «los quarks giran 1/2: en cada plano, +1/2 o −1/2» *(core-facts)* |
| **F2** | «la W siente al quark zurdo rápido y a ningún antiquark zurdo rápido» | «A gran velocidad hay giros con los que la débil siente a algún quark, y giros con los que no. Con los primeros no siente a ningún antiquark que vuele y gire igual, ni a otra cosa con color. *Se mira lo que no pesa antes de que la débil se rompa*» |
| Debajo de F2 | – | «*Mano* es el nombre de esa clase de giros. En D par hay dos, y las separa el producto de los signos de todos los planos. En D impar hay una. La mitad del antiquark se toma del antiquark top, no de "la antipartícula cambia de mano", que es falso en 6 y 10» |
| **F3** | «Todos los quarks pesan, y el color sigue entero. Color con mano, solo 3 y 3̄» | «Todo lo que tiene color, salvo los gluones, tiene masa propia, y el color sigue entero» *(core-facts; recoge lo que pide core-lean2)* |
| **F4** | «quarks y W pesan poco, pero no cero, frente a la cuerda; F2 y F3 se leen con la débil sin romper» | «Quarks y W pesan, pero muchísimo menos que la cuerda: entre dos W la gravedad tira 10³³ veces menos que la débil. *A la energía de la cuerda,* la débil no es mucho más floja que la nuestra allí. F2 y la cuenta de quarks se leen antes de que la débil se rompa; las masas, después» |
| Marca de F4 | «extrapolado» | «el cociente, medido; la fuerza en la cuerda, extrapolada» |
| Debajo de F4 | «eso pide una W por encima de unas 3 · 10⁻⁵ masas de cuerda» | añadir: «La cuerda no se ha visto. Su masa sale de la 1, 2, 7 y 8: (m_W/M)² es la gravedad entre dos W dividida por su fuerza débil, en cualquier D (R15763). *No se compara la fuerza a la energía de la W:* en D > 4 sería minúscula, y esa frase daría el 4 sola (R15764)» |
| 1.2, «Ninguno de los cuatro supone el 4» | igual | añadir: «*leídos con estas palabras*» |
| 1.3, fila «3, 9 o F2» | «desde 2» | dos filas: «3 o 9: todas desde 2» y «F2: de 2 a 10» |
| Orden de lectura, 1.1 | «la energía del vacío va con g² y se apaga con la fuerza; una cuenta de cargas que no cierra no se apaga nunca» | «el empujón del vacío cumple la relatividad por sí solo y no toca la cuenta (R15586). Una cuenta que no cierra la incumple por floja que sea la fuerza» |
| 1.4, punto 3 | «vale 1/12 por familia y nadie lo paga (R15126)» | añadir: «porque pagar algo con color³ estropearía color⁵, que ya suma cero» |
| Frase grande | «…solo puede tener 4 dimensiones» | «…solo puede tener 4 dimensiones *grandes*», y detrás: «*Con las condiciones de la lista, 1.1*» |
| Página, línea 1 | «solo quedan dos clases: sitio 24 o sitio 12» | añadir: «*Las reglas son dos: sitio = 24 × coste, y 2 × coste + giro propio = 2. Giro propio 0: coste 1, sitio 24. Giro propio 1: coste 1/2, sitio 12*» |
| Página, línea 3 | «El color tiene 8 portadores y pide 8 ÷ 2 = 4. *No cabe.* Va entero al otro lado» | «Allí cada portador ocupa 1/2: caben 6, y el color tiene 8. *No cabe.* Va entero al otro lado, si es de 24. Si es de 12, tampoco cabe allí» |
| Página, línea 4 | «En dimensiones impares no hay zurdos rápidos. En 10, 6 y 2 el antiquark tiene la misma mano que su quark» | «En 10, 6, 2 y en todas las impares, hay un antiquark que gira igual que el quark y la sentiría igual» |
| Sección 7, fila F1 a F4 | «otra materia de color de una mano» | «otra materia con color que sienta la débil con ese giro» |

*La cuenta 12 = 9 + 3 no cambia.*

## 7. La frase que un lector con carrera no creería

> **«Caben 24», y «solo quedan dos clases de lado: 24 o 12».**

1. Todo lo demás cuelga de ella, y en la página llega sin razón.
2. *Qué lo convencería:* las dos reglas de la sección 6 en la página, y ver que con ellas salen 24 y 12 en dos restas.
3. *De dónde sale el 24:* de pedir que un empujón de lado valga para todas las vibraciones de la cuerda. Es una cuenta de libro para la cuerda de posiciones sueltas; aquí se extiende a cualquier interior (R15082).
4. *Lo que aún faltaría:* que alguien de fuera repita ese paso. Hoy es heurístico, a mano.

## 8. Límites

- Mismo modelo y misma línea que el texto. **No es una revisión de fuera.**
- No he repetido R15080 a R15082, R15500 a R15510, R15241, R15260 ni R15580 a R15583. Los he usado como cajas cerradas.
- El límite 3 · 10⁻⁵ es de core-review22. He rehecho el número y sus unidades, no el coeficiente.
- El paso «en otra D vale igual» de la sección 3 es a mano, para una cuerda con las fuerzas en corrientes de un lado.
- Que ningún intento pase quiere decir que *no lo he encontrado*.
- Ejecutado: `core_review24.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15760 | Own derivation: rotations across the flight change the signs of turn two at a time in even D and one at a time in odd D, so the product over all planes is the only invariant in even D and none exists in odd D; an antiparticle can share the spin state of its particle in every D from 2 to 12 except 4, 8 and 12 | symbolic, orbits by code; agrees with R14960 and R15680 |
| R15761 | F2 needs no definition of hand: 'with the same flight and the same turn the weak force feels the quark and no antiquark' gives D = 4, 8, 12, is readable in odd D and in D = 2, and does not name spin 1/2 | symbolic, by hand |
| R15762 | F2 must say which particles it speaks of: read on every state it is false in any string, whose heavy levels hold quark doublets of both hands; read on the seen ones it leaves out an undiscovered mirror that would pay the D = 8 sum; the proof uses the states without mass before the weak force breaks | heuristic, by hand |
| R15763 | The string scale of the D = 8 step follows from conditions 1, 2, 7 and 8: at lowest order the square of m_W over the string mass is, up to a small number, the ratio of gravity to weak force between two W in any D, measured 1.3e-33 against a needed 4e-10 or less | literature in D = 4 (hep-th/9602045), other D by hand; order of magnitude |
| R15764 | 'Forces like ours' in F4 must be read at the string: at the W mass, with a string 2e16 times heavier, it would ask a strength of 1e15 or more at the string for every D above 4, against condition 2, and F4 alone would select D at most 4 | symbolic power counting, numbers by code |
| R15765 | Short road, a control: the width of the W over its mass (0.026) against the ratio of gravity to weak force to the power (D-4)/2 gives D at most 4, and F2 then leaves 4, without condition 13, F1, F3, the room of the sides or an assumption on confinement; same physics as R13461, a selection and not a cause | heuristic, one author, not reviewed |
| R15766 | Table 1.3 of the fourth edition: without F2 the ceilings stay and D = 2 to 10 return, not every D from 2; the count 12 = 9 + 3 and the other rows hold | bookkeeping by code of core_law4.py |
| R15767 | VERDICT: the fourth edition holds with the words of section 6; no attempt in D = 5 to 10 meets all its conditions and facts; same line as the author, not an outside review | heuristic |

**Dependencias:** R15761 y R15762 de R15760; R15764 de R15763 y R15584; R15765 de R15760, R15763 y R13461; R15766 de R15201; R15767 de R15760 a R15766, R15200 y R15688. Libres: R15768 a R15779.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 10. Siguiente paso

La integración 97 pone la tabla de la sección 6. Después, *una sola cosa:* que otro lector ataque R15765.

---

## A. Lista a ciegas

*Escrita después de leer SOLO core-law.md (dc762bb5) y la sección 6 de core-facts (1c9b2cdd), y antes de abrir ningún otro informe. No se corrige después; las respuestas van en otra sección.*

**Sobre F2**

1. La mano se define como un producto de signos. No se dice por qué ese producto y no otro. Tampoco se dice qué es «mano» en D impar, donde sobra una dirección sin plano: la definición nueva ahí no vale tal cual.
2. En D = 2 no hay planos. «La misma mano» es un producto vacío.
3. F2 habla de «ninguna otra clase con color». ¿De todas las partículas, también las pesadas que nadie ha visto? Una pareja quark-antiquark pesada que sienta la W la incumple, y no estorba en D = 4. Una familia espejo que pese por la débil es otra cosa: esa sí pagaría la suma de D = 8. La frase no las separa.
4. ¿Hace falta la palabra mano? «Con el mismo vuelo y el mismo giro, el quark siente la W y el antiquark no» parece decir lo mismo en cualquier D.

**Sobre F4 y la escala**

5. «Con fuerzas parecidas a las nuestras»: en D = 8 la fuerza de una carga tiene unidades, y cambia con la energía como E⁴. No se dice a qué energía se compara.
6. Peor: si se compara a la energía de la W, y la cuerda está muy por encima, la fuerza a la energía de la cuerda sería enorme y falla la condición 2. Leída así, F4 quita *sola* el 5, el 6, el 7… Lleva el 4 dentro. Hay que ver si alguien lo ha visto.
7. «Extrapolado» o «medido el peso, deducido el cociente»: la deducción de la masa de la cuerda no está escrita en ninguna parte del texto.
8. El margen «3 · 10⁻⁵» usa «la fuerza que medimos», que es la de D = 4.

**Sobre las juntas**

9. La frase grande no nombra el espacio plano, la probabilidad positiva, el antiquark, el interior aparte, el observador rápido ni las cuentas de la 13. Leída sola, no se sigue.
10. La línea 3 de la página no dice qué pasa si los dos lados son de 12. «Va entero al otro lado» supone que el otro es de 24.
11. La línea 3 no dice por qué un portador ocupa 1/2.
12. La línea 1 no dice por qué no hay un lado de 6, de 8 o de 18.
13. La línea 2 no dice por qué un lado de 24 no puede dar giro 1/2. Está en 3.1, no en la página.
14. Tabla 1.3, fila «3, 9 o F2: desde 2». Quitar F2 no toca los topes: debería quedar 2 a 10. Quitar la 3 o la 9 sí los quita.
15. F2 habla del giro ±1/2 del quark. Sin F1 no se puede leer. La tabla 1.3 quita F1 y sigue usando F2 para quedarse con 4, 8, 12…
16. «Se apaga con la fuerza» contra «no se apaga nunca»: un choque a un lazo también se apaga con la fuerza. Lo que no se apaga es el número de la cuenta. Dicho así, la frase no distingue las dos cosas.
17. 1.4, punto 3: «lo paga nadie» necesita dos cosas, que la cuenta color⁵ dé cero y que el color lea nivel distinto de cero. El texto las da en sitios distintos y no escribe la cadena.
18. M50-26 cumple F1 a F4 *antiguos*. Con F2 y F3 nuevos hay que volver a mirarlo: tiene «dos parejas de quarks» de más.
19. F3 nuevo pierde «solo 3 y 3̄» y F2 nuevo lo recoge. Pero la fila «F1 a F4» de la sección 7 y la lista 1.4 siguen con las palabras viejas.

**Cuentas que sí salen.** 12 filas: impuestas la 1, 2, 4, 5, 7, 8, 11, 12 y 13 (9); extrapoladas la 3, 6 y 9 (3). 24 + 2 = 26. 8 × 3/2 = 12. 6 × 3/2 = 9. 8 ÷ 2 = 4 > 3.

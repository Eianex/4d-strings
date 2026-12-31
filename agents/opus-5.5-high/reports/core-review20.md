- **Eslabón de la ley:** la cadena entera, en su versión de Lean, y dentro de ella el paso «no 8». **Decisión en 4D que cambia:** el paso «4 > 3» se queda en el borrador, pero en nuestra cuerda (24 + 12) tiene un recambio que no pregunta dónde vive el color.
- **Impuesto:** las condiciones de core-law4, sin añadir ninguna.
- **Deducido:** los niveles de los dos lados se *restan*; con 24 + 12, D = 8 cae también leyendo la curvatura.
- **Seguir o cerrar:** se cierra. De las once hipótesis de Lean, una pedía más que su informe; está corregida y el archivo compila.

# core-review20: ¿dice Lean lo mismo que la ley?

> **Nota del 31 de diciembre de 2026, integración 97.** La comparación con las once hipótesis es la del archivo anterior. La de hoy está en [core-lean2](core-lean2.md), sección 1; R15383 y R15386 quedan sustituidas. Las tres frases en los tipos (R15387) siguen.

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15380 a R15387. Programa repetido, misma salida. *R15382, R15384, R15385 y R15387 entran como heurísticos:* a mano o por lectura. `CoreLaw.lean` compilado otra vez, en local, un archivo. Las palabras de la sección 4 están en [core-law4](core-law4.md), salvo F3, que lleva las de [core-balance](core-balance.md), más recientes.

## Una página para el propietario

**La pregunta.** Una máquina comprobó que once frases llevan al 4. ¿Son esas once frases *las de la ley*?

**Respuesta.** *Diez sí. Una pedía de más.* La he rebajado, y la prueba sigue cerrando. Ninguna da por hecho el 4.

**Además quedaba un signo sin escribir.** En 8 dimensiones, un campo de la cuerda tiene que pagar las cuentas de cargas. Ese campo nota el color de cada lado. ¿Suma los dos lados o los resta?

**Los resta.** La razón cabe en un paso: *si cambio un lado por el otro, ese campo cambia de signo.* La gravedad no cambia. Por eso, en la fuerza los lados se suman, y en ese campo se restan.

**Para qué sirve entonces «4 > 3».**

1. Si el color viviera igual en los dos lados, el campo notaría 1 − 1 = 0.
2. Con un cero ahí, el campo podría pagar la otra cuenta, y el 8 volvería.
3. «El color pide 4 y hay 3» lo prohíbe. *El paso trabaja.*

**Un segundo camino.** Ese campo también nota el giro propio de cada lado: 0 en el de 24, 1 en el de 12.

> 0 − 1 = −1, que no es cero.

En nuestra cuerda esto basta para quitar el 8, *viva donde viva el color*. Si los dos lados son de 12 sale 1 − 1 = 0, y ahí hace falta «4 > 3».

**Las otras dos dudas.**

- *«Una vibración de la posición cuesta 1 y gira 1».* No es una frase nueva: sale de que el espacio es plano. Pero hay que escribirla.
- *¿Y un mundo de 0 o 1 dimensiones?* Hablamos de un quark que corre. Hace falta un tiempo y un sitio por donde correr: 2 como mínimo.

**Lo que no dice.** No prueba que las frases sean ciertas, ni por qué hay 4 dimensiones.

**Confianza:** *el signo, a mano, con tres controles por código y dos fuentes abiertas. La lógica, en Lean, en local, un archivo. Misma línea que los autores.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15380 a R15387, solo propuestas. Lee [core-lean1 @ c88519b4](https://github.com/Eianex/4d-strings/blob/c88519b479301888a0509f5d8f79df3b38945e90/agents/opus-5.5-high/reports/core-lean1.md), fusionado aquí por encargo, y sin fusionar core-law4 (84fc42ce), core-lasttwo (39cd1ba3), core-review18 (35dbbd70), core-review19 (257c495f) y core-split12 (48cfec43). Programa: [core_review20.py](../scripts/core_review20.py), menos de un segundo, exacto; salida: [core_review20.txt](../data/core_review20.txt). *Comprueba números y signos, no los lemas.* No es una lectura ciega.

**Notación.** B = campo de dos índices. k_izq, k_der = nivel del color en cada lado. C, W = campos del color y de la débil; p₁ = curvatura; α = número con que B paga tr C³. *Nivel* mide cuánta carga cabe.

## 1. El signo relativo (R15380)

### 1.1 Tres deducciones

1. **Cambio de lados.** Un gluón del lado izquierdo da, al unirse con B o con el gravitón, (nivel) × ζ_{μν} p^μ T^ν. T es lo que pone el lado que lleva el índice. Uno del lado derecho da lo mismo con μ y ν cambiados. *B es la parte antisimétrica de ζ: cambia de signo. El gravitón es la simétrica: no cambia.*
2. **Corrientes.** Una corriente que va a la izquierda y otra que va a la derecha fallan con signos opuestos cuando el campo de fuerza cambia. B tiene que compensar la diferencia:

       dH ∝ k_izq tr F_izq² − k_der tr F_der²

   Si las dos fuerzas son la misma, queda (k_izq − k_der) tr F².
3. **Una cuenta sin cuerda.** En la circunferencia, un campo viene de la métrica (A₁) y otro de B (A₂). Sale H = dB − ½(A₁dA₂ + A₂dA₁). Con A₁ = (L + R)/√2 y A₂ = (L − R)/√2: **½(L dL − R dR)** en lugar de una suma.

### 1.2 Controles

| Control | Resultado |
|---|---|
| Tres cuerdas, con números | gravitón: 2 y 2. **B: 2 y −2** |
| Circunferencia de radio especial, SU(2) en cada lado | coeficientes +1 y −1, sin término cruzado; girar los dos lados a la vez da 0 |
| Cuerda conocida, SO(32) con flujo de color (R13007) | color +1/6, débil +1/6, curvatura −1/6. *Las fuerzas van en un lado y el giro propio en el otro: signos opuestos* |
| Publicado, [hep-th/9207016](https://arxiv.org/abs/hep-th/9207016) | la misma fórmula de H, con una métrica de tantos signos + como −; las fuerzas añadidas en un lado entran con + |
| Publicado, [1507.00652](https://arxiv.org/abs/1507.00652) | el cambio de B al girar es ∝ (a − b), con un parámetro por lado: cero en la bosónica y en tipo II, no en la heterótica |

*En la fuerza se suman:* 1/g² ∝ k_izq + k_der, porque ahí trabaja la parte simétrica. **Las dos reglas son ciertas a la vez,** y es fácil confundirlas.

### 1.3 Dónde lo usan los informes

| Informe | Qué usa | ¿Bien? |
|---|---|---|
| core-joints3 4.4, core-law, core-d8join 3 | color entero en el lado de 24, k₃ > 0 | sí. *El signo no aparece porque «4 > 3» ya puso el color en un lado* |
| core-joints 4, core-joints3 4.4 punto 5 | con más antiquarks que quarks «sí cuenta el signo de k₂»; ponen la débil en el lado de 24 | sí. *Es la resta, sin decir de dónde sale* |
| core-joints3 4.4 | curvatura con nivel fijo 1 y signo − | sí: es 0 − 1 |
| core-d8check (R12782) | «los niveles son positivos», para el término con hipercarga | **solo si W e hipercarga viven en el mismo lado.** La conclusión principal no lo usa |
| CoreLaw.lean | `gL - gR` | sí |

### 1.4 Qué trabajo hace «4 > 3» (R15381)

- **24 + 12.** Solo impide k_izq = k_der. Un octeto ligero en el lado de 12 pide nivel 3 o más, así que la cancelación sería 3 − 3, 4 − 4… *El lado de 24 tiene sitio, 18; es el de 12, con 3, el que dice no.* Si todo el color viviera en el lado de 12, la suma tampoco saldría.
- **12 + 12.** Hace todo: no queda sitio para el color y la suma no se usa.
- *Qué mundo prohíbe.* Uno con dieciséis gluones ligeros a orden más bajo, ocho por lado, del que a baja energía se vieran ocho. **No vale decir «se ven ocho»:** los otros podrían pesar mucho para nosotros y poco para la cuerda.

### 1.5 El recambio: leer la curvatura (R15382)

La misma regla vale para el giro propio. Su nivel es 0 en un lado de 24 y 1 en uno de 12.

1. La suma tr C³ × p₁ vale −(tripletes netos)/144. Con tantos quarks como antiquarks zurdos, cero.
2. B paga (k_izq − k_der del *giro*) × α = (0 − 1) α. Luego α = 0.
3. tr C³ × tr W² pide 1/12 y recibe k₂ × 0. **No sale. D = 8 fuera.** ∎

- *No usa* 4 > 3, ni dónde viven los gluones, ni el lado de la débil.
- *Usa* que la suma con curvatura también cierra. Está en la condición 13, pero hay que decirlo.
- *No es nuevo del todo.* core-d8check cerraba así, y core-weakall ya avisó de que «la curvatura no sobra». Lo nuevo es ver que el 1 es una resta, y que falla en 12 + 12.
- *Hay otro recambio:* R15260 dice que el quark no siente ninguna fuerza no abeliana en el lado que le da el giro.

**Recomiendo** dejar «4 > 3» como prueba principal, porque sirve para las dos parejas, y poner esta como segunda en 24 + 12.

## 2. Las once hipótesis (R15383, R15386)

| | Lean, en palabras | Frase del informe | Veredicto |
|---|---|---|---|
| 1 | D no es 0 | condición 3, «un tiempo» | **más débil.** Las palabras dan D ≥ 2 |
| 2 `Anti` | impar: no hay zurdos rápidos; 2, 6, 10…: cada quark trae un antiquark zurdo con el mismo índice débil | R14960, R14963: vale para toda partícula y fuerza | **más débil** |
| 3 `HandFact` | algún quark zurdo siente la W, y ningún antiquark zurdo | F2 | **igual** |
| 4 `HNorms` | k ≥ 0 y κ ≥ 0 | condición 5; core-review18 2.1 y 2.3 | **igual** |
| 5 `HCloses` | la ecuación de R14460 en n = 1 y n = 2 | la misma, para todo n | **más débil, y basta** |
| 6 `HGraviton` | dos mitades que gastan justo el coste y giran 2 en total | core-partner 1.2, paso 10 | **igual**, con la sección 3 |
| 7 `HRoom` | lo que queda para el interior no es negativo | core-law4, 3 | **igual.** No lleva dentro D ≤ 10 |
| 8 `HQuark` | alguna cuerda gira 1/2 | F1 y 8 | **más débil:** no pide que sea ligera |
| 9 `HGluons` | octeto ligero que cabe; o, con medio giro en los dos lados, tres portadores que caben | R15160; R15163 con R14666 | **igual.** La segunda mitad trae *un lema dentro*, no la conclusión |
| 10 `HPays` | un solo α paga las dos sumas | R15126, core-joints3 4.4 | **era MÁS FUERTE. Corregida: igual** |
| 11 `HBalance` | tantos quarks como antiquarks zurdos | F3 | **igual**, dato traído de 4D |

**Ninguna supone la conclusión.**

### 2.1 La que pedía de más

«Un solo campo de dos índices» se cuenta en 24 + 12: posición por un lado, pareja por el otro. core-joints3 lo dice: *«solo en 24 + 12: con dos lados de 12 podría haber otro».* Lean lo pedía también en 12 + 12. Allí, medio giro por medio giro puede dar un segundo campo (el programa cuenta sus 15 estados).

**Arreglo.** `HPays` se pide solo si no son los dos de 12. En 12 + 12 el lema nuevo `no_twelve_twelve` acaba sin sumas. *No cambia la ley: la prueba de los informes ya iba en ese orden.*

### 2.2 Los sospechosos

- **«Todo cabe» y D ≤ 10.** No lo contiene. Con la 7 puesta, y sin la 4, la 5 o la 6, D = 12 pasa (`need_norms`, `need_closure`, `need_graviton`); sin la 8, pasa D = 24. El 10 sale de juntar cinco.
- **«Para D ≥ 4».** Bien, y hace la hipótesis más *débil*. El paso 1 compara dos direcciones a lo ancho, y con D = 3 solo hay una. D = 2 cae porque la mano es el sentido del vuelo y el antiquark vuela igual. D = 3 cae por impar. *Ninguna usa la cuerda.* Coincide con core-review19.
- **Vibraciones 1 y 2.** Restando ocho veces la primera ecuación de la segunda queda 6 × (c/12 − 2a) = 0. Luego c = 24a y 2a + k + κ = 2, los números de R14460. *Lo que hay que atacar no es esto,* sino cómo la gravedad da la ecuación. Lean no lo ve.
- **Color equilibrado.** En 4D las cuentas lo obligan; en 8 es un dato traído. No supone el 4.

### 2.3 Lo que se esconde en los tipos (R15387)

Lean también acepta frases *al declarar qué es un mundo*. No están entre las once:

1. **La materia de color con mano es solo 3 y 3̄.** Es la segunda mitad de F3 y trabaja de verdad: un sextete abriría D = 8 (R13003). *Un sextete ni se puede escribir.*
2. **Hay dos lados, con las mismas D − 2 posiciones.** «Cerrada» y «plano».
3. **El nivel del giro propio es el mismo número** en el cierre, en el peso y en el sitio. Ya lo avisaba core-lean1.

Las he escrito en los comentarios del archivo. *Se debe decir «once hipótesis y tres en los tipos», no «once y nada más».*

### 2.4 Unidades

El índice débil del ejemplo valía 1/2 por doblete, y en los informes vale 1. *No afectaba a ningún teorema,* porque k₂ es libre. Ahora coincide: 1/12 por familia.

## 3. «Una vibración de la posición cuesta 1 y gira 1» (R15384)

**Es consecuencia, no condición nueva.**

1. Espacio plano (3): X es una onda libre, y al dar la vuelta vuelve a ser la misma. Sus vibraciones son 1, 2, 3…
2. La vibración n cuesta n, en las unidades en que el lado cuesta a.
3. X lleva un solo índice (11): cada vibración gira a lo sumo 1.
4. Con N unidades se gira N como mucho, y solo con vibraciones de n = 1. *Es el |m| ≤ N de Lean.*
5. En el lado de coste 1 la mitad del gravitón gasta 1 y gira 1. No le queda nada para el giro propio.

*Si X volviera girada, n podría ser 1/3 o 1/2. Eso pasa en direcciones pequeñas, no en las que cuenta D.*

## 4. Palabras exactas para core-law4

**Condición 3:**

> espacio plano, igual en todas partes, con *un tiempo y al menos una dirección de espacio, por la que el quark corre*

**Debajo de la tabla:**

> *Consecuencia de la 3 y la 11, no condición aparte:* la vibración n de una posición cuesta n y gira como mucho 1. Por eso, en un lado de coste 1, la mitad del gravitón puede ser la vibración 1 de una posición: cuesta 1 y gira 1.

> D = 0 y D = 1 no entran: sin una dirección por la que correr no hay quark rápido, y F2 no se puede leer.

**Condición 13:**

> las sumas de cargas con un lazo son cero, *también las que llevan curvatura*

**Paso «no 8»:**

> El campo de dos índices lee el nivel del lado izquierdo *menos* el del derecho, porque cambia de signo al cambiar los lados. «4 > 3» hace falta para que el color de un lado no se reste del color del otro. *Con 24 + 12 hay una segunda prueba:* el giro propio tiene nivel 0 en un lado y 1 en el otro, la resta no es cero y la suma no se paga, viva donde viva el color.

**F3 (tabla de hechos):** poner «solo 3 y 3̄» en la primera línea. *En Lean es parte del tipo, no una hipótesis con nombre.*

## 5. El archivo de Lean

[CoreLaw.lean](../../../lean/FourDStrings/CoreLaw.lean) ha cambiado y **compila sin errores ni avisos**. Lean 4.37.0-rc2, Mathlib ya compilado y solo lectura, 11 segundos, 1,8 GB. *Comprobado en local, un archivo.*

| Cambio | Teorema |
|---|---|
| `HPays` más débil | `law_four` sigue; `no_twelve_twelve` nuevo |
| Segundo camino de 1.5 | `PaysWithGravity`, `unpaid_by_gravity`, **`law_four_gravity`** nuevos |
| Unidades del índice débil | `family_weak`, `need_gluons`, `need_balance` |
| Comentarios: signo, tipos | – |

`#print axioms` de `law_four`, `law_four_gravity`, `consistent`, `need_gluons` y `need_balance`: solo `propext`, `Classical.choice` y `Quot.sound`. Los once ejemplos siguen valiendo con la `HPays` nueva.

*En `law_four_gravity` los gluones solo se piden si los dos lados son de 12.*

## 6. Fuentes abiertas

| Fuente | Leído |
|---|---|
| [hep-th/9207016](https://arxiv.org/abs/hep-th/9207016), Maharana y Schwarz | fórmulas de H en las secciones 2 y 4, y la métrica de O(d, d + n) |
| [1507.00652](https://arxiv.org/abs/1507.00652), Marqués y Núñez | introducción y sección de la acción: a y b en cada cuerda, y el cambio de B |

La regla general para corrientes de los dos lados (1.1, punto 2) la escribo como conocida, *sin fuente propia abierta*. Los controles no dependen de ella.

## 7. Límites

1. Misma línea y mismo modelo que los autores: **no es una revisión de fuera.**
2. Los controles del signo son a orden más bajo, con fuerzas de un solo lado cada una. El color en diagonal lo obtengo poniendo los dos campos iguales.
3. No he rehecho la física de core-partner, ni la lista de core-review18, ni el lema de Astra.
4. En 1.5, que el nivel del giro propio entre con ese signo para *cualquier* interior es a mano. Lo comprueban una cuerda de 24 + 12 y el patrón de 1507.00652.
5. Los números son condiciones. No prueban que exista una cuerda.
6. **Ejecutado:** `core_review20.py`, `ruff` sobre él, y `lean` sobre un archivo. Ni pytest ni compilación completa.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15380 | The two-index field of a closed string reads the current level of the left side minus that of the right side, because exchanging the sides changes its sign; in the strength of the force the levels add | symbolic; three-string amplitude and circle exact by code; literature for tori (hep-th/9207016) |
| R15381 | In D = 8 with 24 + 12 the bound 4 > 3 does real work: it only forbids equal colour levels (at least 3) on the two sides, which would let the sum be paid; with 12 + 12 it leaves no colour and no sum is needed | symbolic; logic formal: `CoreLaw.need_gluons`, `no_twelve_twelve` |
| R15382 | Second road through D = 8 for 24 + 12: the own spin levels 0 and 1 do not cancel, so balanced colour leaves the weak sum unpaid wherever the gluons live; it says nothing for 12 + 12 | formal for the logic: `CoreLaw.law_four_gravity`; heuristic that the own spin enters so for every interior |
| R15383 | CORRECTION to R15340: the hypothesis on the sums asked one two-index field also for 12 + 12, more than the reports prove; asked only when some side is not of 12, `law_four` still holds | formal: `CoreLaw.law_four` |
| R15384 | "A vibration of the positions costs 1 and turns by 1" follows from flat space and one light-front observer; it must be written but is not a new condition | symbolic, by hand |
| R15385 | D = 0 and 1 are excluded by words: a fast quark needs one time and one direction to run along; D = 2 and 3 fall by the hand without the string | symbolic, by hand |
| R15386 | VERDICT: of the eleven Lean hypotheses four are weaker than the reports, six equal and one was stronger and is corrected; none assumes the conclusion, and the ceiling 10 is not inside "everything fits" | heuristic, by reading; `need_norms`, `need_closure`, `need_graviton`, `need_quark` formal |
| R15387 | Three statements sit in the Lean types and not among the eleven: handed colour only as 3 and 3bar, two sides with the same positions, one single level of own spin | symbolic, by reading |

**Dependencias:** R15381 de R15380 y R15160; R15382 de R15380, R15126 y R15341; R15383 de R15340; R15384 de R15342; R15386 de R15383 a R15385 y R15340. Libres: R15388 a R15399.

**Correcciones a otros:**

- **R15347:** el signo ya no es heurístico: *se restan* (R15380). Añadir «con 24 + 12».
- **R15340:** «once hipótesis» más tres en los tipos (R15387); `HPays` rebajada (R15383).
- **R15348:** F4 sigue sin número propio. F3 entra en parte por el tipo.
- **R15126:** «only a positive colour level» → «only a nonzero colour level, left minus right».
- **R12782:** «positive levels» vale si W e hipercarga viven en el mismo lado.
- **R12781, R12522:** k₂ es nivel izquierdo menos derecho.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Llevar las palabras de la sección 4 a core-law4, con las siete de core-review19. *En Lean no hace falta más.* Lo que decide sigue siendo que otro modelo lea cómo la gravedad da la ecuación del cierre (core-partner 1.2 y core-review18 2.1).

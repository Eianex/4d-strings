> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17197 a R17209. Un autor, sin lector.

**Qué se ha construido:** una cuerda en la que la familia número i vive en el plano número i. Una operación de orden tres gira los tres planos y marca la SU(3) de familia de E8. Otra gira los planos de forma distinta, ata cada plano a una familia y separa el color de la fuerza débil.
**Qué cambia en la elección de modelo:** «tres planos = tres familias» sirve como regla de *construcción* y da un solo quark up pesado a primer orden. No sirve para llegar a nuestro mundo en esta clase: con cargas enteras obliga a k_Y = 17/3 y no trae parejas Q de más, y así las fuerzas medidas no casan.
**Qué es nuevo y qué es comprobación:** nuevo aquí, que *la misma operación que separa color y débil deja un solo top pesado*; sin separarlos salen dos iguales. También las cuerdas del candado, con D = 0 y F = 0 a tres campos. Conocido: el acoplo «tres planos distintos y tres familias distintas», el precio 17/3 y la regla de las fuerzas (R10980).

# build-planefam: los tres planos atados a las tres familias

> **NOTA, 31 de diciembre de 2026 (integración 105).** La salida por dos copias existe: k_Y/k₂ = 5/3 con la misma regla del top (R17212 a R17215, `build-onetop`).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17197 a R17209, solo propuestas. Un autor, sin lector, nivel árbol, con supersimetría. Programa: [build_planefam.py](../scripts/build_planefam.py). Salida: [build_planefam.txt](../data/build_planefam.txt). Puntos con D = 0 y F = 0: [build_planefam.json](../data/build_planefam.json). Sin sorteos de modelos y sin ajustar masas.

## 1. Una página para el propietario

**Paso 1. La cuenta.** Hay 3 planos y cada quark trae 3 etiquetas de familia. Un campo sin girar elige un plano *y* una etiqueta:

- 3 planos × 3 etiquetas = 9 familias.
- Si la segunda operación solo mira la etiqueta, deja una de las tres: 3 planos × 1 = 3.
- Si mira el plano y la etiqueta a la vez, deja las parejas que casan: (1,1), (2,2), (3,3). También son 3.

La segunda forma es **el candado**: plano i = familia i.

**Paso 2. ¿Es real el candado?** Sí. Es una operación de la cuerda: no gira el plano 1, gira el 2 un tercio y el 3 dos tercios, y da a las familias las mismas fases al revés. Sobrevive lo que suma cero.

**Paso 3. Un regalo del candado.** Las piezas de una familia (Q, u, d, L, e) pueden ir corridas. Por ejemplo, Q en el plano «etiqueta + 2», u en el «etiqueta + 1» y el Higgs en el «etiqueta + 0». Cada pieza sigue teniendo tres copias, pase lo que pase con el corrimiento. Por eso *la misma operación puede separar el color de la débil sin perder ninguna familia*.

**Paso 4. La masa.** Un término de masa une Q, u y Higgs. Pide dos cosas: tres planos distintos y tres etiquetas distintas. Enciendo el Higgs de etiqueta 3. Quedan dos repartos, (1, 2, 3) y (2, 1, 3):

| | Reparto (1, 2, 3) | Reparto (2, 1, 3) | Masas |
|---|---|---|---|
| Sin corrimiento | planos distintos: vale | planos distintos: vale | m, m, 0 |
| Corrimientos 2, 1, 0 | planos 3, 3, 3: no vale | planos 1, 2, 3: **vale** | **m, 0, 0** |

**Paso 5. Lo que une.** Los corrimientos de Q y u son distintos *exactamente cuando* la operación separa el color de la débil. Luego:

- color y débil juntos en un SU(5): dos quarks up iguales;
- color y débil separados: **un solo quark up pesado**.

Es la respuesta a la pregunta del encargo. El candado no choca con un solo top. Lo da, y por la misma razón por la que existen dos fuerzas y no una.

**Paso 6. Las cuerdas.** He recorrido todas las formas de completar el candado dentro de una clase escrita en la sección 3. Cuando color y débil se separan y salen tres familias, *las tres vienen siempre de los planos*: 6588 casos de 6588. Los puntos fijos no añaden ninguna neta. Pero la clase también da 0, 4, 6 y otros números. **El candado explica cómo se reparten tres familias, no por qué son tres.**

**Paso 7. ¿Se llega a nuestras fuerzas?**

- Con la hipercarga de costumbre, no. Queda SU(3) × SU(3) × SU(3), y hay partículas de carga suelta en tercios.
- Si la hipercarga toma un trozo de una fuerza oculta, sí, en 16 de los 42 contenidos distintos. Todas las cargas pasan a ser enteras, quedan tres familias limpias y solo SU(3) × SU(2) × U(1).
- El precio: k_Y = 17/3 en lugar de 5/3.

**Paso 8. Lo primero que falla.** Con 17/3 las tres fuerzas medidas solo pueden encontrarse si hay parejas de más del quark doble Q. Aquí no hay *ninguna*, en ninguna de las cuerdas. Así que no es nuestro mundo.

**Veredicto.** Ni coincidencia ni ley. Es una *regla de construcción* que ata dos hechos observados, color distinto de débil y un top solo, pero en su forma más simple tiene mal las fuerzas.

| | |
|---|---|
| **Impuesto** | las dos operaciones; que la marca sea la SU(3) de familia; el candado; el trozo oculto de la hipercarga; los valores encendidos |
| **Observado y usado** | tres familias; cargas enteras; color separado de la débil |
| **Deducido** | un solo up pesado por Higgs; ninguna pareja Q; k_Y = 17/3 |
| **Primer fallo** | las fuerzas no casan con 17/3 sin parejas Q |

*Confianza: pasos 1 a 5, a mano y comprobados por código. Pasos 6 y 7, por código, con cuentas de control. Paso 8, regla de otro informe de la línea.*

---

## 2. Las cuatro formas de tener familias en los planos (R17197, R17198)

*Symbolic.* El acoplo de tres campos sin girar es ε(planos) × ε(familias). Pongo un Higgs encendido.

| Segunda operación | Familias | Masas con un Higgs | ¿Un top? |
|---|---:|---|---|
| ninguna | 9 | cuatro iguales y cinco cero | no |
| solo desplaza a la izquierda, no gira | 3 | (m, m, 0), con cualquier mezcla de Higgs | no |
| candado sin corrimiento | 3 | (m, m, 0); con mezcla, **la mayor es la suma de las otras dos** | no |
| **candado con corrimientos distintos** | 3 | **(m, 0, 0)**; con mezcla, las tres partes h₁, h₂, h₃ del Higgs | **sí** |

- *Segunda fila.* La regla es la de R9542 y `core-second2`. No la repito.
- *Tercera fila.* M_ab = h_c con a, b, c distintos. Con tres fases de campos se hace real; su traza es cero. De ahí m₃ = m₁ + m₂. Con lo medido, top = charm + up es falso por un factor de más de cien. **Descarta el candado sin corrimiento**, si esos son los quarks y el Higgs ligeros.
- *Cuarta fila.* La matriz tiene un solo lugar lleno en cada fila y columna. Es el caso (0, 0, m) de `build-triplet`, sin necesitar dos fuerzas ocultas distintas.
- Los tres corrimientos suman cero. Por eso son todos iguales o todos distintos: no hay caso intermedio.

**La regla «separar = un top» (R17198).** *Symbolic, y las 27 formas del candado por código.* Sea a el corrimiento de e. Por R17090, una operación de orden tres que separa color y débil da a (Q, u, e) los corrimientos (a ± 1, a ∓ 1, a): distintos. Si no los separa, son iguales.

| Lo que queda del primer E8 | Up | Down | Leptón |
|---|---|---|---|
| E6 (juntos) | dos iguales | dos iguales | dos iguales |
| SU(6) (juntos) | dos iguales | uno | uno |
| SU(3)³ (**separados de verdad**) | **uno** | **uno** | dos iguales |
| SU(6), otro reparto | uno | uno o dos, según qué d | uno |

- *Aviso sobre la última fila.* Ahí color y débil dejan el SU(5) de costumbre, pero siguen juntos en *otro* SU(5) («volteado»). No vale como separación; lo confirma la sección 5.
- **Leptones de SU(3)³:** L, e y Higgs down van en el mismo multiplete, sin corrimiento. A primer orden saldrían dos iguales. *Va contra tau y muon.* Las mezclas con campos de más pueden cambiarlo; no lo he calculado.
- **Top y bottom:** el Higgs de etiqueta c elige la misma Q para up y para down. Salen en el mismo doblete solo si el Higgs up y el down tienen la misma etiqueta. Si el Higgs up es casi de un solo plano, charm / top es la fracción que tiene en otro. *Permitido, no deducido.*

**¿Hay una corriente de orden tres, como en `build-lock`?** No. Los planos giran solo a la derecha. Lo que se desplaza en la izquierda son las cargas de E8 y E6, no las vibraciones de los planos. No quedan, pues, los tres compañeros neutros. El candado es la operación (0, 1, 2)/3 entera, no esa corriente.

## 3. La construcción (R17199, R17200)

**Datos.**
- Izquierda E8 × E8 × E6, la de `build-one31`. Derecha E6. Los giros actúan solo a la derecha.
- Primera operación t: giro (1, 1, 1)/3; en el primer E8, el centro de la SU(3) de familia. En los otros dos bloques, cualquier desplazamiento de orden tres.
- Segunda operación w: giro (0, 1, 2)/3; en el primer E8, (0, 1, 2)/3 sobre la etiqueta de familia, por una parte que respeta color y débil. En los otros dos bloques, cualquiera de orden tres.
- Los dos giros conservan una misma supercarga.

**La lista es completa en esa clase.** 27 candados. En los otros bloques, 95 pares de desplazamientos en E8 y 208 en E6, uno por órbita del grupo de Weyl. El 208 sale también de la fórmula de Burnside. Con las tres fases libres entre t y w: 62 748 casos que cierran, *con repeticiones*. No es un recuento de cuerdas distintas.

**Cómo se cuenta la materia.**
1. Sin girar: raíces con fase 1/3 bajo t. Cada una casa con un solo plano bajo w.
2. Clase de t: tres copias. Los vectores de clase no nula de E6 dan una cada uno. Los de clase nula dan las tres o ninguna, según su fase bajo w.
3. Clases de w, t·w y t²·w: dejan un plano quieto. Dan +1, −1 o 0 según la fase bajo t.

Las constantes salen de recorrer el toro de todas las maneras. Queda una fase libre de tres valores.

**Controles.** *Numerical.*
- Las sumas cúbicas de las 22 cargas se anulan, salvo a lo sumo una U(1) anómala con la proporción debida. En una prueba con signos y fases libres, *solo* las tres elecciones del paso anterior pasan.
- En la lista final: 46 cuerdas, error menor de 10⁻¹³.
- La misma cuerda escrita con t·w en lugar de w da los mismos campos: 16 de 16.
- La primera versión de la lista usaba etiquetas que confundían órbitas en E6 (151 de 208) y en E8 (90 de 95). Está corregida y todo lo de aquí es posterior.

**Un cero útil (R17200).** Si la primera operación t solo actúa en el primer E8, el neto de familias es cero, haga w lo que haga: 1134 casos de 1134. Las tres familias de los planos encuentran tres espejos en los puntos fijos. **El giro de los tres planos tiene que tocar también otro bloque.** *Numerical; no tengo demostración.* (Una razón a mano que escribí primero era falsa y la he quitado.)

## 4. Qué sale (R17201)

*Numerical.* Números netos (Q, u, d, L, e) cuando color y débil se separan, por cada uno de los dos sentidos, 20 916 casos:

| Neto | Casos |
|---|---:|
| (3, 3, 3, 3, 3) | 6588 |
| (4, 4, 4, 4, 4) | 4482 |
| (6, 6, 6, 6, 6) | 2151 |
| (0, 0, 0, 0, 0) | 1134 |
| no son familias completas, y otros | el resto |

En los 6588 el neto de cada una de las cuatro clases giradas es cero. *No tengo una demostración de por qué.* Cuando color y débil siguen juntos no es así: 2118 de 6144.

**¿Estaba ya guardada alguna de estas cuerdas?** No como tal.

| Guardada | ¿Es el caso? |
|---|---|
| Las 14 de orden tres con tres familias (M60 entre ellas) | no: ninguna saca una familia entera de los planos (`core-equal3`) |
| M50 | en parte: los tres Q son los tres planos, pero w no existe; es la segunda fila de la tabla de la sección 2 |
| M49 | no: el tres es el tamaño de una SU(3) oculta |
| M48 | no: 2 + 1 en cuatro lecturas y un triplete oculto en otras ocho |
| Cuerda 7 + 7 + 4 | no: familias en los puntos fijos |
| Lista Z3 × Z3 de `order6` | mismos giros, pero en los dos lados y en otra red. **No la he comparado una a una** |

## 5. ¿Se llega a nuestras fuerzas? (R17202 a R17205)

Tomo los 780 casos de tres familias con SU(3)³ en el primer E8, salvo un cambio de etiquetas y de sentido. Dan 42 contenidos distintos.

**Con la hipercarga de costumbre, k_Y = 5/3.** *Numerical, los 42.*
- Tres familias netas. En 30 hay además campos con mano y carga suelta en tercios.
- D = 0 deja SU(3)³ entera. *Razón:* todo campo neutro sin girar empuja en el mismo sentido en una carga de SU(3) izquierda, y ningún otro neutro lo compensa.
- Con SU(6) en el primer E8 tampoco se llega. De 48 contenidos mirados con la lista antigua, 40 se quedan en la fuerza grande y 8 no tienen D = 0. Al añadir un trozo oculto, toda lectura con tres familias limpias deja un SU(5). *Color y débil no se separan.*

**Con un trozo oculto en la hipercarga.** Sumo a Y una raíz h de otro bloque, elegida para que toda carga sea entera. Lista completa de raíces:
- En **16 de los 42** contenidos hay una h que da **tres familias limpias**: cargas enteras y nada más neto. Son 27 espectros distintos. En los otros 26 no la hay.
- En los 27, D = 0 para las 22 cargas conmutantes deja solo SU(3) × SU(2) × U(1).
- k_Y = 17/3, como pide R10823.

*¿Un trozo más barato?* He mirado las hipercargas que hacen neutros uno o dos campos de la cuerda, con la lista antigua. Ninguna da tres familias limpias, con cargas enteras o no. No cubre tres campos o más.

**D = 0 de todo el grupo y F = 0 a tres campos.** Busco conjuntos de valores en los que ningún par esté unido por una fuerza dentro de la misma copia, y ningún término de tres campos lleve dos de ellos.

| Resultado | Espectros |
|---|---:|
| existe, y deja solo nuestras fuerzas | **15** |
| imposible en esa forma | 7 |
| sin decidir en el tiempo dado | 5 |

Usan de 27 a 38 campos encendidos y el error de D es menor de 10⁻¹³. *F con cuatro campos o más no está mirado.*

**El espectro más limpio** es el número 0: SU(3)³ × SU(6) × U(1)¹¹. Tres Q y tres u, **sin espejo de ninguno**. Además, 12 parejas de d, 27 de e y 12 de dobletes. Ahí el (m, 0, 0) de los up es exacto a primer orden si el Higgs ligero vive en los planos. Tiene D = 0 completo, pero F = 0 a tres campos queda *sin decidir*.

**Los términos de masa.** *Numerical, reglas de selección.* En los 15, cada Higgs up de los planos da masa a **una** Q con **una** u de los planos. Cada Higgs down, a una Q con una d. Los leptones de los planos entran de dos en dos. Si el Higgs ligero es de un punto fijo, a veces no hay masa a primer orden. *Qué Higgs queda ligero no está calculado.*

## 6. Lo que falla (R17206)

1. Cargas enteras a nivel 1 sin SU(5) dan k_Y = 17/3 como poco (R10823).
2. Con 17/3, solo las parejas Q de más pueden juntar las tres fuerzas por encima de 2 × 10¹⁶ GeV (R10980, un lazo, sin umbrales).
3. **En los 27 espectros hay cero parejas Q.**

Por tanto, no son nuestro mundo. *Usa R10980 tal como está; no lo he rehecho.*

## 7. Veredicto (R17207)

- **Principio para elegir cuerdas: no por sí solo.** La clase da 0, 3, 4 y 6 familias. El tres se elige.
- **Coincidencia: tampoco.** Con tres familias y fuerzas separadas, el reparto «una por plano» no falla nunca en la clase, y el top único sale de la separación.
- **Muerto: solo a nivel 1 con cargas enteras**, por las fuerzas.

La frase que merece llevarse a otras cuerdas: *si las familias están atadas a los planos, lo que separa color y débil es lo que deja un top solo.*

## 8. Límites

- Un autor y un programa. Ninguna cuerda se ha rehecho con otro motor.
- Solo un primer E8 a nivel 1, órdenes tres y giros a la derecha.
- Los acoplos son reglas de selección. No hay ningún coeficiente calculado.
- Con los puntos fijos, las reglas usadas son necesarias. Puede haber más ceros de los contados. Para F = 0 eso va a favor; para las masas, en contra.
- «Imposible en esa forma» no excluye soluciones con cancelaciones.
- Los 48 contenidos con SU(6) y las hipercargas baratas usan la lista anterior a la corrección. No los he repetido.
- No se ha hecho búsqueda bibliográfica. La trinificación SU(3)³ y los giros Z3 × Z3 son conocidos; *nuevo* quiere decir nuevo en este repositorio.

**Ejecutado:** `lock`, `scan`, `control`, `simple` y `vacuum` de `build_planefam.py`, y `ruff`. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17197 | Planes tied to the family SU(3) by a second right turn (0,1,2)/3 with the opposite phases on the family label: a genuine operation that leaves exactly three unturned copies of every member of a family, whatever the member's offset | symbolic; checked on the 27 locks |
| R17198 | With the lock the unturned coupling gives one Higgs the masses (m, 0, 0) when Q, u and Higgs have different offsets and (m, m, 0) when equal (then the heaviest mass is the sum of the other two for any mixed Higgs); offsets of Q and u differ exactly when the operation takes colour and weak out of the common SU(5) | symbolic; uses R17090 |
| R17199 | Net spectrum of the right-only Z3 x Z3 string on E8 x E8 x E6 with one free phase of order three; cubic sums of the 22 charges vanish up to one anomalous U(1) | numerical |
| R17200 | If the first operation, the third of a turn of the three planes, acts on the left only in the first E8, the net number of families is zero whatever the second does | numerical, 1134 of 1134; no proof |
| R17201 | In the full list of the class (27 locks, 95 and 208 hidden pairs, three phases) every case with colour and weak apart and three net families has zero net matter in each turned class: 6588 of 6588 in each sense; 0, 4 and 6 families also occur | numerical |
| R17202 | With the usual hypercharge D = 0 never breaks SU(3)^3 in the 42 contents, and third-integer loose charges remain | numerical |
| R17203 | With a hidden root added to Y, 16 of the 42 contents reach SU(3) x SU(2) x U(1) with D = 0 for the commuting charges, whole charges and three clean families: 27 spectra, all with k_Y = 17/3 | numerical |
| R17204 | In 15 of the 27 there is a point with D = 0 for the whole group and no cubic F that leaves only the known forces; 7 have none of this form, 5 undecided | numerical |
| R17205 | In the 15 every unturned up Higgs component couples one unturned Q to one unturned u | numerical, selection rules |
| R17206 | None of the 27 has extra Q pairs, so by R10980 the measured couplings cannot meet | numerical, uses R10980 |
| R17207 | Verdict: three planes = three families is a construction rule that ties one heavy top to the separation of colour and weak force; it does not select three and fails at level one with whole charges | verdict |
| R17208 | No order-three current of the kind of R17158 is conserved here: the planes turn only on the right, so there are no three neutral partners | symbolic, uses build-lock |
| R17209 | One spectrum, SU(3)^3 x SU(6) x U(1)^11, has three Q and three u without any mirror; full D = 0 reached, cubic F undecided | numerical |

R17210 a R17216 quedan libres. **Mapa:** «candado planos–familias a nivel 1», *apartado*: k_Y = 17/3 sin parejas Q. «Separar color y débil deja un top solo», *abierto* como regla para otras cuerdas.

## 10. Siguiente paso

Uno: **el mismo candado con dos copias de nuestras fuerzas** (niveles 2, 2 y 10/3). Es la única salida conocida que da a la vez cargas enteras y k_Y/k₂ = 5/3 (R10823). Pregunta que decide: si el primer E8 lleva el candado con un sentido y el segundo con el contrario, ¿hay un campo sin masa que junte las dos copias y conserve los corrimientos distintos de Q, u y Higgs? Basta la lista de esta nota con otra lectura. Si no existe, el candado se cierra.

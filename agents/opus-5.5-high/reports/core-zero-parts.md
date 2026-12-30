**Decisión en 4D que cambia: la energía casi cero NO da una razón para preferir las cuerdas que giran un tercio los dos lados. Siguen permitidas (`core-side`), pero no suben en la lista. «Espacio que dura» sigue siendo un hueco de la ley.**

**Lo que falla primero: la materia. Si los tres tamaños ponen las tres partes, todo escalar que viva en un punto fijo tiene masa² = −(masa del gravitino)². El cero se cae antes de llegar a los lazos.**

# core-zero-parts: ¿«tres partes pedidas, tres planos» explica el 4?

> **Nota del 30 de diciembre de 2026, integración 77.** Registrado como R12760 a R12771; un autor. Repetido al integrar, con la misma salida.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12760 a R12771, solo propuestas. Rama `opus-5.5-high/core-zero`. Un autor, sin revisar, nivel árbol salvo donde lo digo. Programa: [core_zero_parts.py](../scripts/core_zero_parts.py), unos segundos; salida: [core_zero_parts.txt](../data/core_zero_parts.txt). *El archivo no se llama `core-zero.md` porque ese ya existe y trata de otra cosa (R11280 a R11290).*

## 1. Una página para el propietario

**Veredicto: contabilidad.** Las cuentas son correctas en D = 4, pero no eligen ni el 4 ni el 3.

**La pregunta.** Romper la supersimetría cuesta energía, y la gravedad resta. En D = 4 resta 3 partes. Tres planos con tamaño libre ponen 1 + 1 + 1 = 3. ¿Es una casualidad del 4?

**Paso 1. Cuánto se pide en cada dimensión.** Uso como unidad lo que pone el dilatón en D = 4.

- Lo que se pide: 2 × (D − 1) ÷ (D − 2). *Ejemplo, D = 4:* 2 × 3 ÷ 2 = 3.
- Lo que pone el dilatón: 2 ÷ (D − 2). *Ejemplo, D = 4:* 2 ÷ 2 = 1.
- La diferencia es siempre **2**. Lo pedido es «2 más el dilatón», en toda dimensión.

**Paso 2. Un círculo pone justo 2.** Si las partículas cambian de fase al dar la vuelta a un círculo, su masa es 1 ÷ tamaño, y ese tamaño pone 2 partes. Con el dilatón se llega a lo pedido, exacto. **Pasa en D = 9, 8, 7, 6, 5, 4 y 3.** Es un mecanismo conocido (Scherk y Schwarz). Así que la energía cero a primer orden no elige el 4.

**Paso 3. ¿Y los tres planos?** Ahí el dilatón se aparta y cada dirección interna pone 1/2, es decir, 1 por plano. Si esa regla valiera en toda dimensión:

| D | Direcciones internas, 10 − D | Se piden | Ponen, a 1/2 cada una | Faltan |
|---:|---:|---:|---:|---:|
| 10 | 0 | 9/4 | 0 | 9/4 |
| 8 | 2 | 7/3 | 1 | 4/3 |
| 6 | 4 | 5/2 | 2 | 1/2 |
| **4** | **6** | **3** | **3** | **0** |

Lo que falta es (D − 4)² ÷ [2 × (D − 2)]. *Ejemplo, D = 6:* 4 ÷ 8 = 1/2. Solo se anula en D = 4.

**Es llamativo, y no es una razón.** El «1/2 por dirección» sale de cómo pesa el gravitino en D = 4 con tres planos: masa = 1 ÷ (tamaño × tamaño × tamaño), con seis direcciones a partes iguales. En D = 6 y 8 no conozco ningún mecanismo que dé ese 1/2: lo he puesto a mano. Donde sí hay mecanismo, el círculo, todas las dimensiones valen.

**Paso 4. ¿Elige el tercio?** Tampoco. En D = 4 los tres planos ponen 3 con cualquier giro que actúe igual en los dos lados. El tercio tiene una ventaja más modesta:

1. No deja libre la *forma* de ningún plano. Una forma libre pondría su propia parte, y habría que quitarla.
2. Ninguna repetición del giro deja un plano quieto. Por eso la fuerza oculta no nota los tamaños a un lazo.

De los nueve giros posibles, solo dos cumplen ambas cosas: el de orden 3 y el de orden 7. Con los primos 2 y 3 queda el 3. *Pero nadie obliga a pedirlas.*

**Paso 5. ¿Dura ese espacio? No.** Tres razones, de la más fuerte a la más débil:

1. **La materia de los puntos fijos se enciende.** Su masa² es −1, en unidades del gravitino. Tenemos nueve cuerdas de esta clase que podrían llegar a nuestras fuerzas, y **en las nueve** alguna pieza de las familias vive ahí.
2. **Nada sujeta los tamaños.** Quedan 9 tamaños (18 números) sin masa. Es una llanura, no un valle.
3. **El primer lazo ya no da cero,** y empuja hacia dentro.

**Paso 6. ¿Se arregla si el dilatón ayuda?** Sea p su parte del total, y el resto a tres planos iguales.

- La materia de los puntos fijos pide 2p − 1 ≥ 0: **p al menos 1/2**.
- La dirección que rompe pide 4p × (1 − 2p) ≥ 0: **p como mucho 1/2**.

Solo queda p = 1/2, con las dos masas en cero. **No hay ningún reparto que sujete las dos cosas a la vez.** Repartir desigual entre planos lo empeora.

**Qué añade a la ley 26 → 10 → 4.** La cuenta no cambia y no gana una razón. El hueco se dice mejor: *la energía cero a primer orden es fácil y existe en toda dimensión; lo difícil es que dure, y girar igual los dos lados no lo da.*

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda débil, supersimetría en 4D, métricas de primer orden | **IMPUESTO** | – |
| W no depende de los tamaños; el dilatón está sujeto; W es muy pequeño | **IMPUESTO** | – |
| 1/2 parte por dirección fuera de D = 4 | **IMPUESTO** | sin mecanismo conocido |
| Energía del vacío casi cero; color y electromagnetismo sin romper | **OBSERVADO** | – |
| Lo pedido es 2 más el dilatón, y un círculo pone 2, en todo D | **DEDUCIDO** | *simbólico* |
| Con 1/2 por dirección, solo D = 4 cierra | **DEDUCIDO** de lo impuesto | *simbólico* |
| Los nueve tamaños del tercio suman 3, no 9 | **DEDUCIDO** | *simbólico y literatura* |
| Masa² = −1 en los puntos fijos | **DEDUCIDO** | *literatura, rehecho a mano* |
| En las 9 guardadas que podrían servir, parte de las familias vive en puntos fijos | **DEDUCIDO** | *numérico, lista completa de `w-minus`* |
| Ningún reparto dilatón + tres planos es estable | **DEDUCIDO** | *simbólico, primer orden* |
| Qué hace que el espacio dure | **CAUSA DESCONOCIDA** | – |

**Contraejemplo que tumbaría el veredicto:** un mecanismo en D = 6 u 8 que obligue a 1/2 por dirección, o una razón por la que el círculo no valga. No lo he encontrado; no lo he buscado a fondo.

## 2. De dónde salen los números (R12760 a R12763)

*Simbólico.*

1. En D dimensiones, un W real con pendientes da V = (pendiente)²/2 − (D − 1) ÷ [2 (D − 2)] × W². Es la ecuación de [Freedman, Núñez, Schnabl y Skenderis](https://arxiv.org/abs/hep-th/0312055); su d es D − 1. No necesita supersimetría.
2. El dilatón tiene métrica 4 ÷ (D − 2), y la masa medida en unidades de Planck lleva exp[2 φ ÷ (D − 2)]. Pone (D − 2) ÷ 4 × [2 ÷ (D − 2)]² = 1 ÷ (D − 2). Multiplico todo por 2 para que en D = 4 valga 1.
3. Una dirección de tamaño R, con masa proporcional a 1 ÷ R elevado a x, pone 2x². Círculo: x = 1, pone 2. Tres planos: x = 1/2, pone 1/2 por dirección.

**En D ≠ 4 la primera fórmula solo sirve para contar.** Que el cero del círculo sea cierto no depende de ella: un toro plano con un cambio de fase es una solución exacta a nivel árbol. *Argumento físico conocido.* En D = 4 el caso está escrito en [esta revisión](https://arxiv.org/abs/2611.25014), sección sobre «no-scale».

**Otros números de partida.** Con la regla del 1/2 y C dimensiones en total, hay solución entera para C = 10 (D = 4) y C = 11 (D = 3 y 6), y ninguna más entre 5 y 26. En general aparece (C − 2) × (C − 10). El 10 es el menor C con solución, y su solución es el 4. *Coincidencia algebraica curiosa. La apunto como tal: descansa en el 1/2 puesto a mano.*

**Variante.** Un campo con q patas repartidas por igual en las seis direcciones da x = q ÷ 6. Con las tres patas del campo H sale 1/2. Haciendo lo mismo en cada D, solo cierra D = 4 con q = 3. El motivo es el mismo de antes y tampoco excluye el círculo.

## 3. Las hipótesis del cero, una a una (R12764 a R12769)

| Hipótesis | ¿Se cumple con el tercio en los dos lados? | Qué la rompe |
|---|---|---|
| W no depende de los tamaños | **a un lazo, sí**: ningún plano queda quieto | acoplos entre puntos fijos lejanos, que caen con el tamaño, si sus campos están encendidos |
| Los nueve tamaños suman 3 | **sí**, exacto a primer orden | mezcla del dilatón con los tamaños a un lazo: 3 + e ÷ Y |
| Sin partes de más | **sí**: no hay formas libres | con (1,1,2)/4 o (1,2,3)/6 hay una forma, que añade 1 si W no la fija |
| Dilatón sujeto con su parte en cero | **no demostrado** | una sola fuerza oculta lo suelta; con una constante c se sujeta, pero c tiene que ser diminuta |
| Primer orden | **no basta** | el lazo de abajo |

- **W y los tamaños.** Que las órdenes 3 y 7 no tienen correcciones a un lazo que dependan de los tamaños lo dicen [esta revisión](https://arxiv.org/abs/1812.06520) y [este trabajo](https://arxiv.org/abs/hep-th/9611149). La lista de nueve giros, con tamaños y formas, la he recontado.
- **Formas.** [Ferrara, Kounnas y Zwirner](https://arxiv.org/abs/hep-th/9405188) dicen lo mismo en general: sin formas, basta sujetar el dilatón; con formas, la energía queda estrictamente positiva si W no depende también de ellas.
- **La mezcla a un lazo.** Con K = −ln(Y) − 3 ln t e Y = s + e ln t, y el dilatón quieto, la suma es exactamente 3 + e ÷ Y. No es 3. *Simbólico; no doy el signo de e.*
- **La constante pequeña.** Nada en la cuenta explica por qué W sería tan pequeño. Es un ajuste escondido.

**La materia (R12766).** [Brignole, Ibáñez y Muñoz](https://arxiv.org/abs/hep-ph/9707209) dan la masa² de cada escalar según cuánto rompe cada campo. Para el tercio:

1. Un escalar de un punto fijo tiene peso −2/3 en cada plano. Masa² = 1 − 3 × (2/3) × (p₁ + p₂ + p₃) = 1 − 2 × (1 − p) = 2p − 1.
2. Con p = 0, que es la propuesta: **−1**. No depende de cómo se reparta entre planos. Con osciladores sale aún más negativa.
3. Un escalar sin girar del plano i: 1 − 3pᵢ. Con tres planos iguales y p = 0, sale 0.

*Alcance:* vale si el escalar no recibe masa de otro sitio. Una pareja que ya sea pesada no peligra. Los quarks y leptones conocidos no pueden tener esa masa. Sus fuerzas de tipo D podrían ayudar a algunos campos; no lo he mirado. Si toda la materia conocida fuera de la parte sin girar, este fallo no la tocaría.

**El choque (R12767).** La media de masa² de la dirección que rompe es 2 − 6 × (p² + p₁² + p₂² + p₃²). Con planos iguales es 4p × (1 − 2p). Junto con 2p − 1 ≥ 0 solo deja p = 1/2. Ahí las dos masas son cero y decide un lazo, que no calculo. *Hipótesis:* solo rompen dilatón y tamaños, métricas de primer orden, cualquier W.

**¿Durar? (R12768).** Con el dilatón sujeto y solo tamaños, la suma es 3 justo. La regla de [Gómez-Reino y Scrucca](https://arxiv.org/abs/hep-th/0606273) pide **más de 3**, y dice expresamente que los tamaños cruzados del tercio no cuentan aparte. [Covi y otros](https://arxiv.org/abs/0804.1073) lo confirman para esta clase de métricas: la dirección que rompe es, en el mejor caso, plana.

**El primer lazo (R12769).**

1. La suma de masas², con signo por espín, es 2 × Q × gravitino². Con la fórmula de Ferrara, Kounnas y Zwirner sale **Q = −9 − n**, con n el número de campos de los puntos fijos.
2. Nunca es cero, y siempre es negativo. No hay ningún n que lo arregle.
3. Como el gravitino pesa más cuanto menor es el tamaño, la energía baja hacia dentro. *Heurístico: el corte del lazo no es un cálculo de cuerdas.*
4. Orden de magnitud: con compañeros a 1000 GeV, un lazo natural da unos 10¹⁰ GeV⁴. Lo observado es unos 10⁻⁴⁷. Faltan 57 órdenes.

**Los tamaños quietos.** Mientras no pesen, tiran como la gravedad. `core-side` da el mínimo: unas 5 milésimas de electronvoltio. *No calculo si un lazo se lo da.*

## 4. El tercio en los dos lados frente a M56 (R12770)

Hablo de la clase con supersimetría. M50 y M57 giran también un tercio a los dos lados, pero no la tienen: allí la cuenta de partes no se aplica.

| | Tercio igual en los dos lados | M56 (gira solo la derecha) |
|---|---|---|
| 26 y 10 | sí | sí |
| 4 | sí, tres planos | sí |
| Materia con mano | sí | sí |
| Nuestras cuatro cargas | caben: quedan 16 de 22 | sí |
| Techo del espacio | no se llena: orden 3 permite 24 ÷ 4 = 6, y hay 2 | no se llena |
| Familias | 27 puntos: 36 sin líneas en el caso de los libros; **múltiplos de 3** con dos líneas o menos (R8346) | tres |
| Suma a energía cero | 3 justo, con el dilatón aparte | el dilatón más un segmento, 1 + 2 = 3 |
| Tamaños neutros | 9, sin sujetar | 0 neutros, un segmento con carga |
| Escalares con masa² −1 si rompen los tamaños | **los de los puntos fijos** | no calculado aquí |
| U(1) anómalo | en 168 de 175 cuerdas publicadas; 7 sin él | sí tiene (`core-push15`) |
| Cargas sueltas fraccionarias | generales con dos líneas | tiene de carga 1/2 |
| k_Y = 5/3 | posible en algunas; 38 guardadas | sí |

**La diferencia que buscaba el encargo existe, pero no ayuda.** Esta clase conserva los tamaños y M56 no. Conservarlos da el cero de primer orden. También da escalares sin masa, materia que se enciende y un lazo del signo malo.

## 5. ¿Tenemos una guardada? (R12771)

**Sí, nueve, y ninguna terminada.** Vienen de [w-minus](w-minus.md) (R8565 y R8566), datos en `wminus_types.json`:

1. La lista tiene **38** cuerdas con el tercio en los dos lados, dos líneas, exactamente tres familias netas, k_Y = 5/3 y top permitido a primer orden.
2. En todas, el color o la fuerza débil viven dentro de una fuerza mayor. En **29** no se puede romper sin gastar energía. Quedan **9**.
3. A las nueve les falta casi todo: F = 0, masas ligeras, protón, fuerzas y dilatón. No tienen nombre corto ni ficha propia. En el mapa están dentro de una clase cerrada, porque se buscaba otra cosa: una simetría que protegiera el Higgs.

**He pasado las 38 por el fallo del §3.** *Numérico, un segundo.* Pregunto si alguna familia ligera tiene que vivir en un punto fijo, porque sin girar hay menos de tres copias:

| | Alguna pieza de las familias, en puntos fijos | Toda la familia puede estar sin girar |
|---|---:|---:|
| Pueden llegar a nuestras fuerzas | **9** | **0** |
| Bloqueadas | 15 | 14 |

- En cuatro de las nueve son Q, u y e. En las otras cinco, d y L.
- **Las que se salvarían del fallo son justo cuerdas que no pueden dar nuestras fuerzas.** En esta lista no hay ninguna que cumpla las dos cosas. *No es un teorema: es esta lista, con hipercarga de tipo SU(5).*

Lo demás que hay:

- **Sorteo de 6000 cuerdas de esta clase** (R8348). 1095 tienen tres dobletes de quark netos. En el registro no encuentro estudiados su Higgs, su protón ni su equilibrio.
- **Cuatro modelos de `origin-8`** (R8549). Conservan un SU(5) entero: no son nuestro mundo.
- **M57.** Tercio a los dos lados y tres familias, sin supersimetría. **En reserva**: sus tripletes de color se encienden.

**Lo que hay en los libros.** [Giedt](https://arxiv.org/abs/hep-th/0108244) estudia 175 cuerdas de esta clase con dos líneas, tres familias, SU(3) × SU(2) × U(1)⁵ y un sector oculto. Salen 20 listas de partículas. Una sola lista, con siete cuerdas, no tiene U(1) anómalo; su k_Y mínimo es 5/3 y su fuerza oculta es SO(10) sin materia. El propio autor avisa de que ahí **los tamaños se quedan sin masa** al romper con esa fuerza oculta, y lo llama un problema. Coincide con el paso 5. El primer ejemplo es de Ibáñez, Kim, Nilles y Quevedo, 1987, citado ahí; no lo he abierto.

**Lo que necesitaría la primera completa,** en este orden:

1. F = 0 y D = 0 en una de las nueve, con nuestras fuerzas solas.
2. Toda la familia ligera sin girar, o una rotura que no venga de los tamaños. Hoy ninguna de las nueve lo cumple.
3. Algo que sujete el dilatón con W diminuto.

**No recomiendo seguirlas por la energía cero.** Si algún día se miran, que sea por sus familias y su top.

## 6. Correcciones y límites

- **Al encargo:** «tres planos dan 3 sin ajustar nada» es cierto solo a primer orden y con W ya pequeño. Ese W es un ajuste.
- **A la lectura de `core-share42`:** «dilatón más un segmento, 1 + 2 = 3» no es propio de D = 4 ni de M56. Es la versión en D = 4 de una igualdad que vale en toda dimensión.
- No distingue el 3 del 7 salvo porque la ley usa los primos 2 y 3.
- Todo con métricas de primer orden, sin campos con carga encendidos y a cuerda débil.
- **Corrección mía por el camino:** primero escribí que no teníamos ninguna guardada. Era falso; el registro (R8565) lo desmintió.
- Fuentes: he abierto el TeX de las nueve enlazadas y he leído las partes que uso, no los textos enteros.
- **Ejecutado:** `core_zero_parts.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna cuerda nueva.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12760 | In D dimensions the zero-energy balance asks for 2(D-1)/(D-2) parts, always the dilaton part 2/(D-2) plus 2; one circle with a phase gives exactly 2, so a tree-level zero exists for every D from 3 to 9 | symbolic + known mechanism |
| R12761 | If the dilaton is apart and every inner direction gave half a part, the missing part would be (D-4)^2 / (2(D-2)), zero only at D = 4; the half is imposed away from D = 4 | symbolic, conditional |
| R12762 | With C total dimensions the same rule has integer solutions between C = 5 and 26 only for C = 10 (D = 4) and C = 11 (D = 3, 6): an algebraic coincidence, not a reason | symbolic |
| R12763 | 'Three asked, three planes' does not choose D = 4 nor order 3: verdict bookkeeping | verdict |
| R12764 | Among the nine supersymmetric cyclic turns acting alike on both sides only orders 3 and 7 leave no free shape and no power with a still plane | symbolic; known list, recounted |
| R12765 | The nine sizes of the third count as 3 parts, not 9; a one-loop mixing e of dilaton and sizes makes the sum 3 + e/Y | symbolic |
| R12766 | If only the sizes break supersymmetry every fixed-point scalar of the Z3 class without other mass has mass squared -1 in gravitino units; with dilaton share p it is 2p - 1 | literature hep-ph/9707209, redone by hand |
| R12767 | Dilaton share p plus three planes: fixed-point scalars need p >= 1/2 and the breaking direction p <= 1/2, so no share makes both positive at leading order | symbolic |
| R12768 | Sizes alone reach exactly 3 where a vacuum at rest needs more than 3: at best a flat direction | literature hep-th/0606273, 0804.1073 |
| R12769 | In the Z3 class with breaking by the sizes Str M^2 = -2 (9 + n) m_{3/2}^2, n the fixed-point fields: never zero, energy falls inwards | symbolic; the push is heuristic |
| R12770 | The supersymmetric class with a third on both sides keeps 26, 10, 4, handed matter and our four charges, does not fill the ceiling, and has no advantage over M56 for a lasting space | comparison |
| R12771 | Of the 38 stored models with a third on both sides, two lines, three net families and k_Y = 5/3, the 9 whose larger forces can be broken with D = 0 all need family members at fixed points; the 14 that do not are blocked | numerical, stored list; rests on R8565, R8566 |

R12772 a R12779 quedan libres.

**Mapa.** M56: **candidato**, sin cambio. M57: **en reserva**, sin cambio. Las 9 cuerdas con el tercio igual en los dos lados, supersimetría y tres familias: **en reserva**; motivo: sin equilibrio estudiado, y la energía cero por tamaños enciende parte de sus familias. Las otras 29 de la lista: **descartadas** como nuestro mundo (R8566).

## 8. Siguiente paso

Ninguno en este tema. Se reabre solo si aparece un motivo para que cada dirección interna ponga 1/2 en cualquier dimensión, o una cuerda de esta clase con toda la materia ligera fuera de los puntos fijos.

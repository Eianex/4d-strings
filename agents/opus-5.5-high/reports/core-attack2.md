**Decisión en 4D que cambia: ninguna cuerda publicada tumba el camino nuevo al 24 y al 12. Diez clases más dieciocho, sin contraejemplo. Eso no es una prueba.**

- **Eslabón de la ley:** el paso 1, con las premisas nuevas de core-partner y core-review18.
- **Impuesto:** nada nuevo. Se ponen a prueba P1 a P5 y P5′.
- **Deducido:** qué premisa echa a cada cuerda real, y cuáles no echan a ninguna.
- **Seguir o cerrar:** el camino sigue. Tres retoques de redacción (sección 5). No hace falta otra ronda.

# core-attack2: cuerdas reales contra las premisas nuevas

> **Nota del 31 de diciembre de 2026, integración 95.** 6 + 6 sale de la lista de lo más cercano sin la unión en un punto: cae por sus propios choques, con hipótesis (R15363). Queda el espectro 18 + 6, que pasa esa misma prueba (R15444). R15286, con el título corregido.

> **Nota del 31 de diciembre de 2026, integración 94.** Registrado como R15280 a R15289. Programa repetido, misma salida. *Aguantar veintiocho clases no es una prueba,* y las lecturas de qué premisa falla son de un solo autor. Los tres retoques de la sección 5 están ya en el borrador [core-law4](core-law4.md).

## Una página para el propietario

**La pregunta.** El camino nuevo dice: *si la gravedad es una vibración de la cuerda y tira igual de todas, cada lado es de 24 con coste 1 o de 12 con coste 1/2.* ¿Hay alguna cuerda publicada que cumpla lo primero y no lo segundo?

**Respuesta.** *No la he encontrado.* He mirado dieciocho clases nuevas. Tres cumplen todas las premisas, y las tres dan 24 o 12. A las otras quince les falla alguna.

**La más peligrosa: una cuerda en 4 dimensiones, sin nada más.** Si no se piden cuentas con lazos, existe, y tiene gravedad. Parece un lado con solo 2 vibraciones. Pero aparece una vibración extra, a lo largo de la cuerda:

> en 4 dimensiones: 2 + 22 = 24
>
> en 10 dimensiones: 8 + 16 = 24
>
> en 25 dimensiones: 23 + 1 = 24

*Lo que falta siempre lo pone la vibración extra.* El 24 sale también donde nadie lo había metido.

**Una segunda buena señal.** La supercuerda se puede escribir en 3, 4, 6 y 10 dimensiones. Nuestra regla pide que una suma valga 2, y esa suma es (dimensiones − 2) ÷ 4:

| Dimensiones | 4 | 6 | 10 |
|---|---:|---:|---:|
| Suma | 1/2 | 1 | **2** |

*Solo pasa la de 10, que es lo que dicen los artículos.* La de 3 se escapa: con una sola dirección a lo ancho no hay giro que comprobar. Por eso hace falta decir «4 dimensiones o más».

**Qué premisas trabajan de verdad.** Misma fuerza en todas partes; 4 dimensiones o más; la gravedad es vibración *de esa misma* cuerda; y tira igual de todas.

**Cuáles no echan a ninguna cuerda real.** «Un observador muy rápido», «se unen en un punto» y «no hay un segundo giro». *Las dos primeras hacen falta para la demostración. La tercera sobra:* core-lasttwo la deduce, y mis casos están de acuerdo.

**Confianza:** *fuentes abiertas; las cuentas, por código exacto; las lecturas, a mano y de un solo autor.* No explica el 4 ni el 1/6.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15280 a R15289, solo propuestas. Programa: [core_attack2.py](../scripts/core_attack2.py), menos de un segundo, fracciones exactas; salida: [core_attack2.txt](../data/core_attack2.txt). Leídos: [core-attack](core-attack.md), [core-partner](core-partner.md); sin fusionar, core-review18 (35dbbd70), core-law4 (84fc42ce) y el principio de core-lasttwo (39cd1ba3). No reclamo novedad.

**Notación** de core-partner: a = coste, c = contenido, k = nivel del giro propio. La regla es c = 24a y 2a + k = 2. «Defecto» = lo que sale menos lo que pide la relatividad al comparar dos empujones sobre una cuerda pesada.

**Premisas.** P1 cerrada, débil, plana, misma fuerza siempre, un vacío, energías del resto separadas, normas positivas. P2 un observador muy rápido ve una superficie local que se puede girar a lo ancho. P3 unión en un punto. P4 el gravitón es una vibración suya. P5 la gravedad tira igual, a órdenes 0 y 1, también de las pesadas. P5′ ningún segundo tensor conservado. Además, *D ≥ 4*.

## 1. Las diez clases de core-attack, con las premisas nuevas

| Clase vieja | ¿Cambia algo? |
|---|---|
| 1. D = 10 | no: cumple, 24 o 12 |
| 2. Heteróticas de menos fuerzas, D = 9 y 8 | no: cumple, 24 y 12 |
| 3. Fuerzas en un lado de 12 | no: cumple, 12 y 12 |
| 4. Garganta S³ | no: falla P1, la fuerza cambia con el lugar |
| 5. Fuerza que cambia con el tiempo | no: *sigue haciendo falta «misma fuerza en todo momento»*. Falla P1, y también P5: con contenido 30 el defecto es 3/2 en el segundo modo |
| 6. Garganta SU(16), D = 8 | no: falla P1 |
| 7. Reglas de peso 4/3, D = 3 | **sí.** Ya no hacen falta «reglas locales» ni «lazos». La quita D ≥ 4. Una versión con D ≥ 4, coste 1/3 y k = 2 local cae por P5: 2/3 + 2 no es 2 |
| 8. Espinores puros; bosónica escrita como supercuerda | **sí, a mejor.** Las premisas hablan de vibraciones físicas, no de escrituras: ahora cumplen, 12 y 24 |
| 9. Sin vibraciones pesadas | no: no hay cuerdas pesadas. Falla P2, que pide una superficie con longitud |
| 10. Abiertas entre membranas, D = 8 | no toca el paso 1: su parte cerrada es 12 y 12 |

## 2. Las dieciocho clases nuevas

| # | Clase | Premisa que falla | Contenido y coste | Fuente |
|---|---|---|---|---|
| 1 | Por debajo de la dimensión crítica, con vibración longitudinal, a orden árbol | **ninguna** | (D − 2) + (26 − D) = 24, coste 1; con giro, 12 y 1/2 | Brower, [PRD 6, 1655](https://doi.org/10.1103/PhysRevD.6.1655) y [PRD 7, 535](https://doi.org/10.1103/PhysRevD.7.535) |
| 2 | La misma, sin la vibración longitudinal | **P5, orden 1** | 2, con coste 1 puesto a mano | Mandelstam, [NPB 64, 205](https://doi.org/10.1016/0550-3213(73)90622-6) |
| 3 | Cuerdas de D = 3 en el cono de luz | **D ≥ 4** | 1, coste libre; o 3/2 | [1106.1374](https://arxiv.org/abs/1106.1374) |
| 4 | Green-Schwarz en D = 4 y 6 | P5 orden 1; y P4 | 3 y 1/8; 6 y 1/4 | misma fuente |
| 5 | Cuerdas largas efectivas; tubos de color | **P4** | D − 2, coste (D − 2)/24 | [PRL 67, 1681](https://doi.org/10.1103/PhysRevLett.67.1681), [1203.1054](https://arxiv.org/abs/1203.1054), [1302.6257](https://arxiv.org/abs/1302.6257) |
| 6 | Dos supersimetrías de superficie, (2,2) y (2,1) | D ≥ 4 con un tiempo; P4: un solo escalar | 0, coste 0 | [hep-th/9211059](https://arxiv.org/abs/hep-th/9211059), [hep-th/9602049](https://arxiv.org/abs/hep-th/9602049) |
| 7 | Cuerdas W | P1: una dirección lleva dilatón lineal | en total 24, coste 1 (R14468) | [hep-th/9204093](https://arxiv.org/abs/hep-th/9204093) |
| 8 | Fraccionarias críticas propuestas, D = 6 y 4 | P2: giro propio no local por lado; P5 | 8 y 1/3; 24/5 y 1/5 | [hep-th/9112015](https://arxiv.org/abs/hep-th/9112015) |
| 9 | De una sola mano (quirales) | P2: sin vibraciones pesadas | los de siempre, truncados | [1512.02569](https://arxiv.org/abs/1512.02569), [1306.2970](https://arxiv.org/abs/1306.2970) |
| 10 | De twistores, D = 4 | P1: normas negativas; y no es la cuerda cerrada de P2 | no aplica | [hep-th/0402045](https://arxiv.org/abs/hep-th/0402045), [hep-th/0406051](https://arxiv.org/abs/hep-th/0406051) |
| 11 | Cuerdas pequeñas, D = 6 | P4: sin gravedad; P1: no hay orden débil | no se conoce | [hep-th/9911147](https://arxiv.org/abs/hep-th/9911147) |
| 12 | Cerradas no relativistas | P4, P5 | 24 y 12, heredados | [hep-th/0009181](https://arxiv.org/abs/hep-th/0009181) |
| 13 | Dos tensiones en el mismo espacio | «una sola cuerda»; dos métricas | 24 cada una | [2512.16941](https://arxiv.org/abs/2512.16941) |
| 14 | Tensión que cambia con una dirección extra | P1: esa dirección no va aparte | D cuatro más una; crítica | [hep-th/9711002](https://arxiv.org/abs/hep-th/9711002) |
| 15 | Dilatón lineal de tipo luz | P1: fuerza variable | 12 y 12: *la conclusión aguanta* | [hep-th/0506180](https://arxiv.org/abs/hep-th/0506180) |
| 16 | Interiores asimétricos sin geometría | **ninguna** | 24 y 12, o 12 y 12 | [hep-th/9809122](https://arxiv.org/abs/hep-th/9809122); M1, M56 |
| 17 | Sin supersimetría y sin taquión | ninguna a orden árbol; el dilatón se mueve a un lazo | 12 y 12; 24 y 12 | [hep-th/9807076](https://arxiv.org/abs/hep-th/9807076); M50 |
| 18 | Dos mundos que no se tocan | P1 (dos vacíos), P5 y **P5′** | cada uno, 24 o 12 | [hep-th/0007220](https://arxiv.org/abs/hep-th/0007220) |

*La cuenta:* 1, 16 y 17 cumplen; 7, 15 y 18 fallan una premisa pero dan 24 o 12 en cada cuerda. En 9, 12 y 13 la conclusión tampoco se rompe. De 10, 11 y 14 no puedo decirlo. *La rompen de verdad 2, 3, 4, 5, 6 y 8.*

## 3. Las que más se acercan

### 3.1 Clase 1: cuatro dimensiones y nada más (R15280)

1. Se toma la cuerda de 26 a orden árbol. Se guardan solo las vibraciones hechas con 4 de las direcciones.
2. Al unirse, esas cuerdas dan otras del mismo tipo. De las otras 22 solo puede aparecer su energía total. *Por eso las uniones y el tirón de la gravedad son los de la cuerda de 26:* P3, P4 y P5 se heredan.
3. No hay normas negativas para D ≤ 26 (Brower). Argyres y Tye lo repiten: «unitary tree amplitudes exist for c ≤ 26 and c ≤ 15» ([hep-th/9310131](https://arxiv.org/abs/hep-th/9310131), p. 4).
4. Las vibraciones a lo ancho son 2. La longitudinal es *una* torre con contenido 26 − 4 = 22.
5. **Total 24, coste 1.** Defecto 0 en los tres primeros modos.

El programa comprueba además el recuento de estados hasta el nivel 12 en D = 4, 10 y 25, y hasta el nivel 6 con giro en D = 4 y 8, donde sale 3 + 9 y 9 + 3 = 12.

- *Brower ya lo tenía escrito.* Sus generadores longitudinales cierran con 2n³, y 2 = 24/12, para cualquier D. Es la misma cuenta.
- **Consecuencia:** «24» es contenido, no número de direcciones. *El tope D ≤ 26 no cambia.*
- **Consecuencia:** el paso 1 no usa lazos. Con lazos, esta cuerda no cierra.
- *La clase 2 es su control:* sin la torre longitudinal, el primer modo pasa y el segundo da defecto −11/2. **Solo la echa P5.** El artículo de Mandelstam dice lo mismo: relativista solo en 26.

### 3.2 Clases 3 y 4: la supercuerda en 3, 4, 6 y 10 (R15281, R15282)

A lo ancho hay D − 2 posiciones y D − 2 espinores reales. Paso a paso:

1. Contenido: (D − 2) × 3/2.
2. Coste: (D − 2)/16. *Cumple c = 24a en toda D.*
3. Nivel del giro propio: (D − 2)/8.
4. Suma 2a + k: (D − 2)/8 + (D − 2)/8 = **(D − 2)/4.**

Vale 2 solo en D = 10. Los autores: la relatividad se rompe «unless either D = 10 […] or D = 3» (1106.1374, resumen). *La regla da su 10 sin conocerlo.* También falla P4: cada mitad gira como mucho 1/4 en D = 4 y 1/2 en D = 6; no se llega a 2.

**D = 3 no es un fallo de la regla.** El paso 9 de core-partner compara dos direcciones a lo ancho, y allí hay una. La cuerda bosónica de D = 3 pasa con coste libre y con giros que no son enteros ni mitades. *Tampoco tiene ondas de gravedad:* solo dilatón y compañía. Luego **D ≥ 4 es una premisa, y trabaja.**

### 3.3 Clase 5: la cuerda real más cercana (R15283)

Los tubos de color de una teoría de gluones con muchos colores son cuerdas cerradas, débiles, en espacio plano y con normas positivas. En D = 4, contenido 2 y coste 2/24: la fórmula de esa cuerda describe bien casi todos los estados más ligeros calculados en ordenador ([1007.4720](https://arxiv.org/abs/1007.4720)). *No tienen gravitón.* Si se les añade gravedad, esta tira de ellos como de todo. **Entonces se cumplen todas las frases, salvo que el gravitón no es vibración *de esa* cuerda.**

- La redacción tiene que decir «de esa misma cuerda». Con «hay una cuerda cuyo gravitón…» y «toda cuerda cumple…», este caso sería un contraejemplo.
- Polchinski y Strominger cierran su teoría con «four bosons and c = 26». *Hasta ahí vuelve a salir el 24.* Esto es una lectura mía.

### 3.4 Clase 18: ¿falla P5′? (R15284)

**Sí, y no pasa nada.** Con dos mundos separados se conservan por separado el giro de cada uno. J₁ − J₂ es un segundo tensor conservado. Pero:

- la gravedad del mundo 1 no tira del mundo 2: falla P5;
- la superficie es la suma de dos: dos vacíos, falla P1;
- por dentro, cada mundo cumple todo y da 24 o 12.

Boulanger y otros prueban, con sus hipótesis (dos derivadas, normas positivas), que varios gravitones solo pueden vivir en mundos paralelos. Encaja con core-lasttwo, que deduce P5′ usando que la gravedad tira de todas.

**El segundo tensor que toda cuerda trae de fábrica** sería girar los dos lados al revés, S − S̄. *No se conserva:* los dos lados comparten el mismo momento. El programa da un ejemplo de tres cuerdas sin masa donde no es cero.

## 4. Premisas: cuáles trabajan (R15285)

| Premisa | Teoría honesta que solo ella echa | Veredicto |
|---|---|---|
| Misma fuerza siempre (P1) | dilatón lineal en el tiempo, *casi:* también caen los empujones | **trabaja** |
| Normas positivas (P1) | ninguna de mis casos ella sola | la usa la prueba: sin ella vuelve 3/2 + 1/2 |
| **D ≥ 4** | cuerdas de D = 3 | **trabaja** |
| P2 | ninguna en D ≥ 4 | la usa la prueba |
| P3 | ninguna teoría completa; sí los *espectros* 6 + 6 y 18 + 6 | la usa la prueba |
| **P4** | tubos de color | **trabaja** |
| **P5** | cono de luz por debajo de 26 | **trabaja** |
| P5′ | ninguna | **sobra**, según core-lasttwo |
| Lazos | ninguna en el paso 1 | **sobra en el paso 1**; D = 8 los usa |

**(1) ¿Hay alguna que no se use nunca?** *P5′.* Donde falla, fallan también P1 y P5. P2 y P3 tampoco echan a nadie solas, pero la demostración se apoya en ellas: *que no las rompa un caso conocido no permite quitarlas.*

**(2) La teoría honesta más pequeña que escapa si se quita una** (R15286):

| Se quita | Lo que hay |
|---|---|
| P2 | **ninguna conocida en D ≥ 4.** La más cercana es la de peso 4/3 en D = 3: coste 1/3, k = 2. Cae de todos modos por D ≥ 4. Sus autores dejaban abierta la de cuatro dimensiones |
| P3 | **ninguna completa.** La más pequeña sobre el papel es 6 + 6 en D = 4, con lazo y giros completos (R15005). Nadie conoce sus choques: *es un espectro, no una teoría* |
| P5′ | **ninguna.** Dos mundos separados la rompen y siguen en 24 y 12. El ejemplo formal de core-review18 cae con cuatro cuerdas, según core-lasttwo |

## 5. Redacción propuesta (R15287)

Tres retoques a core-law4, que yo no toco:

1. **«D ≥ 4», a la vista en el paso 1.** *Con una sola dirección a lo ancho no hay nada que comprobar.*
2. **«El gravitón es una vibración *de esa misma* cuerda».**
3. **El paso 1 no usa lazos.** La condición 13 de core-law4 ya los deja solo para D = 8: *correcto.* Y donde se diga «caben 24», aclarar que es contenido.

## 6. Límites

1. Dieciocho clases elegidas por mí y por el encargo. *Aguantar veintiocho no demuestra nada.*
2. Un autor, misma línea que core-partner. Las lecturas de qué premisa falla son mías, no de los artículos.
3. De casi todas las fuentes he leído el resumen y los pasajes citados. *Solo resumen:* Brower, Mandelstam, Polchinski-Strominger, 1306.2970, 1007.4720, hep-th/9602049, hep-th/0402045, hep-th/9809122 y hep-th/9807076. **De Marnelius no encontré ficha y no lo cito;** Kaku y Kikkawa, resumen, no añade una clase.
4. 3.1, paso 2, es un argumento a mano. La versión con giro la doy por igual.
5. El motor usa un giro propio abeliano, momento transversal cero y un estado con giro propio 0. Modos 1, 2 y 3.
6. Clase 11: no sé su contenido. Clase 14: Polyakov la presenta como programa, no como cuerda resuelta.
7. *Ejecutado:* el programa y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15280 | Tree-level strings below the critical dimension meet P1 to P5 with D >= 4 and still have sides of content 24 and cost 1 (12 and 1/2 when spinning): D - 2 transverse plus one longitudinal tower of 26 - D | symbolic for counting and closure; heuristic for the inheritance of P3 and P5 |
| R15281 | For Green-Schwarz strings in D = 4, 6, 10 the light-cone side has c = 24a always and 2a + k = (D - 2)/4, so the rule of R15183 selects D = 10, as the literature does | symbolic |
| R15282 | D >= 4 is a working premise of step 1: the published D = 3 light-cone strings close with free cost because there is only one transverse direction | literature; reading by hand |
| R15283 | Large-N colour flux tubes coupled to gravity meet every premise except that the graviton is a vibration of that same string (content 2, cost 1/12 in D = 4) | heuristic |
| R15284 | Two decoupled worlds break P5', but also one vacuum and universal pull, and each world keeps sides of 24 or 12; the opposite turn S - Sbar is not conserved | literature; explicit example by code |
| R15285 | Over 28 classes the premises that alone exclude an honest theory are D >= 4, P4 and P5; constant strength excludes the time-like dilaton together with the boosts; P2, P3 and P5' exclude none alone | heuristic |
| R15286 | No honest interacting theory in D >= 4 is known that escapes when P2, P3 or P5' is dropped; the nearest are the D = 3 weight 4/3 string, the 6 + 6 spectrum and two decoupled worlds | heuristic |
| R15287 | Step 1 in its new form needs neither loop closure nor local surface rules, unlike the wording of R14760 | heuristic |
| R15288 | Independent engine (two oscillators, generic interior Virasoro algebra, own spin of level k): the defect of the transverse boosts on alpha_-n u is (c/12 + k - 2) n^2 - (c/12 - 2a), with no other piece, for n = 1, 2, 3 | symbolic |
| R15289 | VERDICT: ten plus eighteen classes of published strings, no counterexample to step 1 with the new premises; not a proof | heuristic |

Dependencias: R15280 y R15281 de R15183 y R15288; R15284 de R15181; R15285 y R15289 de R15280 a R15284, R14760 y R15187; R15286 de R15005; R15287 de R15280 y R14763. Libres: R15290 a R15299.

**Enmiendas propuestas.** R14760: «las tres palabras» se quedan en una, «misma fuerza», con las premisas nuevas. R15082: escribir D ≥ 4 en el título. R14763: añadir «falla D ≥ 4; el nivel 2 rompe además 2a + k = 2».

**Mapa:** ninguna cuerda cambia de estado.

## 8. Siguiente paso

Una sola comprobación para otro modelo: *3.1, pasos 2 y 3.* Si alguien encuentra ahí un lado que no sume 24, el camino cae. Si aguanta, no hacen falta más rondas de cuerdas publicadas. Lo que queda es que Astra lea la lista de operadores de core-review18.

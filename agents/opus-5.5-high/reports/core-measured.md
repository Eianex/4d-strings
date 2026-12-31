**Decisión en 4D que cambia: ninguna de las 12 condiciones de la ley está medida donde la ley la usa, y la 9 queda más corta: basta pedir relatividad en los choques. Que la gravedad tire igual del giro *propio* de una partícula no lo ha medido nadie; se deduce.**

- **Eslabón de la ley:** la lista de premisas de [core-law4](core-law4.md), con los cambios de core-review19 (257c495f).
- **Impuesto:** 9 condiciones, las mismas. Aquí no se convierte ninguna en medida.
- **Deducido:** la mitad de la condición 9 («la gravedad tira de toda cuerda según su momento») sale de la otra mitad, por un teorema de Weinberg.
- **Seguir o cerrar:** se cierra. Los datos no van a decidir la ley a corto plazo. Hay que corregir dos filas de core-law4, sección 7.

# core-measured: ¿qué premisas de la ley están medidas?

> **Nota del 31 de diciembre de 2026, integración 98.** El tirón sobre cuerdas pesadas (1.1, R15421) tiene segundo lector de la misma línea: se sostiene. *La excepción es más pequeña:* solo lo que ni se puede hacer con lo nuestro ni siente nuestra gravedad (R15942, R15943).

> **Nota del 31 de diciembre de 2026, integración 97.** La escala de F4 no está medida: se ha visto hasta unos 8 · 10³ GeV y el paso del 8 pide más de 3 · 10⁶. Lo demás se deduce (R15685, R15763).

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15420 a R15426. Programa repetido, misma salida. *R15421 entra como heurístico:* el teorema es conocido, pero se ha leído solo el resumen y el paso a cuerdas pesadas es a mano. R15425 y R15426, órdenes de magnitud, también. Los cinco cambios de la sección 7 están en [core-law4](core-law4.md).

## Una página para el propietario

**La pregunta.** La ley se apoya en un hecho físico: la gravedad tira igual de todo, primero de la masa y después del giro. ¿Está medido?

**1. De la masa: sí, y muy bien.** Titanio y platino caen igual con un error de unas 3 partes en 10¹⁵. Sus núcleos guardan distinta energía eléctrica y nuclear, así que la gravedad también tira de esas energías. De la energía de la propia gravedad, el error es de unas 2 partes en 100.000.

**2. Del giro de un cuerpo que rueda: sí, con menos precisión.** Cuatro bolas de cuarzo en órbita giraron su eje como se esperaba. Un efecto se midió al 0,3 % y el otro al 18 %.

**3. Del giro propio de una partícula: no.** El electrón no es una bola que rueda, y su giro es suyo. Hay medidas cercanas, pero son otra cosa:

- Se ha visto que el giro propio nota la *rotación de la Tierra*, al 3 % en núcleos y al 18 % en electrones. Eso es inercia, no gravedad.
- Se ha visto que un átomo cae igual con el giro hacia arriba o hacia abajo. Pero el efecto esperado es unas 10²² veces menor que ese error.

*Hoy es una deducción:* si los choques cumplen la relatividad, tiene que ser así.

**4. La relatividad en los choques: medida, pero lejos.** El mayor acelerador llega a 13.000 GeV. La cuerda está cerca de 10¹⁸ GeV. Faltan casi 14 ceros. *Ahí está el salto más grande de la ley.*

**5. Lo que hace que una cuerda sea una cuerda: sin medir.** Que se una en un punto, que interactúe poco por dentro o que sea cerrada no deja huella a nuestro alcance. La huella esperada es de 2 partes en 10²⁸.

| Las 12 condiciones | Cuántas |
|---|---:|
| Medidas donde la ley las usa | 0 |
| Medidas en nuestro mundo y llevadas más lejos | 3 |
| Puestas a mano | 9 |

**¿Puede un experimento tumbar la ley en los próximos años?** *Tres resultados le harían daño de verdad:*

1. que la velocidad de la luz dependa de su energía (se mide ya con rayos cósmicos y destellos lejanos);
2. que una partícula y su antipartícula pesen distinto (se mide ya en el CERN);
3. que la gravedad resulte no ser cuántica (hay propuestas, sin fecha).

**Ver que dos cuerpos caen distinto no bastaría.** Podría ser otra fuerza débil añadida, y la ley no la prohíbe.

*No espero ninguno de los tres.* Y no verlos no confirma la ley: otras muchas teorías dicen lo mismo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15420 a R15426, solo propuestas. Un autor, sin revisar. Programa: [core_measured.py](../scripts/core_measured.py), menos de un segundo; salida: [core_measured.txt](../data/core_measured.txt). *El programa solo hace cuentas con los números de las fuentes.*

**Escala de la cuerda:** 2,3 · 10⁻³⁴ m, la de [core-hyp](core-hyp.md), que son 8,6 · 10¹⁷ GeV. *Es una suposición:* sin ella no hay «ceros que faltan». «Potencias» = potencias de diez que faltan hasta ahí.

**Cómo leo las fuentes:** [T] = he buscado y leído el pasaje en el texto; [R] = solo el resumen; [N] = no abierta.

## 1. Tirón igual sobre la masa

| Clase de energía | Mejor límite que he abierto | Fuente |
|---|---|---|
| cuerpo entero, Ti y Pt | (−1,5 ± 2,3 ± 1,5) · 10⁻¹⁵ | MICROSCOPE, [2209.15487](https://arxiv.org/abs/2209.15487) [R] |
| eléctrica del núcleo | 1,4 · 10⁻¹² | *cuenta mía* con la fila de arriba: difiere en 2,0 · 10⁻³ de la masa |
| enlace nuclear total | 3 · 10⁻¹² | *cuenta mía:* difiere en 8,5 · 10⁻⁴ |
| gravedad propia, débil (Luna y Tierra) | Δ = (−2,1 ± 2,4) · 10⁻¹⁴, o sea 5 · 10⁻⁵ de esa energía | [2012.12032](https://arxiv.org/abs/2012.12032) [R]; la división es mía |
| gravedad propia, fuerte (estrella de neutrones) | Δ = (0,5 ± 1,8) · 10⁻⁶, al 95 % | [2005.01388](https://arxiv.org/abs/2005.01388) [R]; esa energía ronda el 10 % de la masa ([1807.02059](https://arxiv.org/abs/1807.02059) [R]), luego 2 · 10⁻⁵ |
| excitación interna, por caída | 2,7 · 10⁻¹⁰ del átomo entero | [1805.07758](https://arxiv.org/abs/1805.07758) [R] |
| excitación interna, por relojes | (0,19 ± 2,48) · 10⁻⁵ | satélites Galileo, [1812.03711](https://arxiv.org/abs/1812.03711) [R] |
| luz | 10⁻⁵ en (1 + γ)/2 | Cassini, por la revisión de Will, [1403.7377](https://arxiv.org/abs/1403.7377) [T] |
| ondas de gravedad frente a luz | velocidades iguales entre −3 · 10⁻¹⁵ y 7 · 10⁻¹⁶ | [1710.05834](https://arxiv.org/abs/1710.05834) [R] |
| antimateria | 0,75 ± 0,13 ± 0,16 veces g | ALPHA-g, [CERN Courier](https://cerncourier.com/alpha-g-clocks-the-freefall-of-antihydrogen/) [T] |

**Tres avisos.**

1. *Las dos cuentas mías* suponen que falla una sola clase de energía y que las demás caen bien.
2. **La caída de átomos excitados no mide el peso de la excitación.** Esa energía es 3,5 · 10⁻¹⁶ de la masa, y el error es 2,7 · 10⁻¹⁰: faltan casi seis potencias. *Lo que sí lo mide son los relojes,* si la energía se conserva: un reloj que sube va deprisa justo lo que cuesta subir su excitación.
3. **Nadie ha pesado una vibración pesada de una sola partícula.** Lo más pesado probado es un núcleo de platino, 182 GeV: 15,7 potencias por debajo. *El problema no es el peso:* la cuerda pesaría 1,5 microgramos, y se ha medido la gravedad entre bolas de 90 mg ([2009.09546](https://arxiv.org/abs/2009.09546) [R]). Es que toda esa energía esté en *una* vibración.

### 1.1 La condición 9 se puede acortar (R15421)

Hoy dice dos cosas: (a) los choques cumplen la relatividad con cualquier masa; (b) la gravedad tira de toda cuerda según su momento. **La (b) sale de la (a).** Es el teorema de Weinberg, [Phys. Rev. 135, B1049](https://doi.org/10.1103/PhysRev.135.B1049), del que he abierto solo el resumen: supone relatividad, choques con polos y un gravitón sin masa de giro 2, y saca que la masa que cae y la que se resiste son iguales. En cualquier D y a orden más bajo está el argumento de [1406.6987](https://arxiv.org/abs/1406.6987) [R].

1. Un gravitón muy blando tira de cada cuerda con una fuerza g. La relatividad pide que la suma de g × momento sea igual antes y después de *todo* choque.
2. Dos cuerdas ligeras A chocan y dan dos pesadas H: g_A (p₁ + p₂) = g_H (p₃ + p₄). El momento se conserva, luego **g_H = g_A.**
3. Vale para H de cualquier masa, y prohíbe también g_H = 0.
4. *Excepción:* una H que no se pueda hacer nunca a partir de lo nuestro. Es otro mundo, y la ley ya mira solo el de nuestro quark.

*Si A tiene tirones distintos de varios gravitones, vale para cada uno;* es la misma reparación que hizo core-review19 (R15320).

**Qué cambia.** El tirón medido en cosas ligeras no se *extrapola* a cuerdas pesadas. Lo que se extrapola es una sola cosa, la relatividad de los choques. *La cuenta de 12 no cambia; la 9 pesa menos.*

## 2. Tirón igual sobre el giro

### 2.1 Qué se ha medido

| | Qué gira | Resultado | ¿Gravedad o inercia? | Fuente |
|---|---|---|---|---|
| Gravity Probe B, espacio curvo | bolas de cuarzo | −6601,8 ± 18,3 frente a −6606,1 mas/año: 0,28 % | **gravedad** | [1105.3456](https://arxiv.org/abs/1105.3456) [R] |
| Gravity Probe B, arrastre | bolas de cuarzo | −37,2 ± 7,2 frente a −39,2: 18 % | **gravedad** | la misma |
| órbita de la Luna | giro orbital | −0,0019 ± 0,0064 | **gravedad** | [gr-qc/0411113](https://arxiv.org/abs/gr-qc/0411113) [R] |
| satélites LAGEOS y LARES | giro orbital | 0,991 ± 0,02 | **gravedad** | [1910.09908](https://arxiv.org/abs/1910.09908) [R] |
| púlsar doble | una estrella que rueda | 4,77 ± 0,66 grados/año; 13 % | **gravedad** | [0807.2644](https://arxiv.org/abs/0807.2644) [R] |
| núcleos polarizados y rotación de la Tierra | **giro propio** (con parte orbital en los núcleos) | 3 % | *inercia* | Kornack y otros, por la revisión de Ni, [0912.5057](https://arxiv.org/abs/0912.5057) [T] |
| péndulo con 10²³ electrones polarizados | **giro propio** y orbital | 18 % | *inercia* | [0808.2673](https://arxiv.org/abs/0808.2673) [T], y Ni [T] |
| mercurio 199 y 201 | giro del núcleo | menor que 0,042 | *inercia* | [gr-qc/0612103](https://arxiv.org/abs/gr-qc/0612103) [T] |
| neutrones | **giro propio** | de acuerdo; el resumen no da número | *inercia:* gira un campo magnético | [1904.07085](https://arxiv.org/abs/1904.07085) [R] |
| caída, giro arriba o abajo | rubidio 87 | (0,2 ± 1,2) · 10⁻⁷ | gravedad, *otra pregunta* | [1602.06377](https://arxiv.org/abs/1602.06377) [R] |
| caída, con espín y sin él | estroncio 87 y 88 | (0,2 ± 1,6) · 10⁻⁷ | gravedad, *otra pregunta* | [1403.1161](https://arxiv.org/abs/1403.1161) [R] |
| giro del neutrón a favor o en contra de g | **giro propio** | menos de 5,3 · 10⁻²² eV | gravedad, *otra pregunta* | [2303.10352](https://arxiv.org/abs/2303.10352) [R] |

**Por qué las tres últimas son otra pregunta.** Buscan una fuerza proporcional a «giro × g», que la relatividad dice que *vale cero.* La revisión [2408.15691](https://arxiv.org/abs/2408.15691) [T] añade que ese límite aún no llega a la fuerza de la gravedad normal: le falta un factor de unas diez veces. *Lo que pide la ley es que el eje del giro se tuerza con el movimiento y con la rotación de la fuente.*

### 2.2 Veredicto estricto (R15422)

**«La gravedad lee el giro total, también el propio»: no está medido.** Lo dicen las propias fuentes:

- [2006.09334](https://arxiv.org/abs/2006.09334) [T], que propone el experimento: el comportamiento del giro propio cerca de un cuerpo que gira es «an experimentally open question».
- Ni [T] propone medirlo cambiando las bolas de Gravity Probe B por helio polarizado, y lo llama una tarea muy difícil.
- He buscado resultados de 2025 y 2026, y no he encontrado ninguno. *No es prueba de que no existan.*

**Lo que hay a favor es una cadena:**

1. El giro propio nota la rotación del laboratorio como cualquier giro (*medido, 3 %*).
2. En caída libre, la gravedad desaparece cerca de uno (*medido para la caída y los relojes, no para el eje de un giro propio*).
3. Luego el giro propio se tuerce como una bola que rueda (*deducido*).

El paso 2 para giros es justo lo que falta. La otra vía es R15241: la relatividad de los choques no deja otra salida. *Las dos son deducciones.*

### 2.3 ¿A qué distancia está medirlo? (*órdenes de magnitud, a mano*)

| | Radianes por segundo |
|---|---:|
| efecto en órbita baja, espacio curvo | 1,0 · 10⁻¹² |
| efecto en órbita baja, arrastre | 6 · 10⁻¹⁵ |
| efecto en un laboratorio en el suelo | del orden de 10⁻¹³ |
| lo que se distingue hoy en el giro del neutrón ([1006.5425](https://arxiv.org/abs/1006.5425) [R]) | 5 · 10⁻⁹ |

Faltan cinco potencias en el suelo. *Mirando la caída no se llega:* en el rubidio el efecto es 2 · 10⁻³⁰ de g, 22 potencias por debajo del mejor error. La propuesta con imanes en órbita dice que podría ver los dos efectos. No tiene fecha.

**La luz.** Que las dos manos de la luz sigan el mismo camino es la misma pregunta con giro 1. *No he abierto un límite sobre la desviación por el Sol:* queda sin número.

## 3. Relatividad y probabilidades positivas

| Prueba | Hasta dónde | Potencias que faltan | Fuente |
|---|---|---:|---|
| choques en el LHC | 1,3 · 10⁴ GeV | 13,8 | [1812.04732](https://arxiv.org/abs/1812.04732) [R] |
| choques de rayos cósmicos | 5,7 · 10⁴ GeV por nucleón | 13,2 | Auger, [1208.1520](https://arxiv.org/abs/1208.1520) [R] |
| velocidad de la luz que cambia como E² | 6 · 10⁻⁸ de Planck | 6,1 | LHAASO, [2402.06009](https://arxiv.org/abs/2402.06009) [R] |
| velocidad de la luz que cambia como E | 10 veces Planck | *ninguna:* pasa la cuerda en 2,2 | la misma |
| tres caminos de la luz a la vez | menos de 10⁻² | *energías de la luz visible:* unas 27 | [1007.4193](https://arxiv.org/abs/1007.4193) [R] |

- Las dos primeras filas dicen a qué energía hay choques medidos que se describen bien con la teoría relativista. *No son pruebas con un número propio de error.*
- Las de LHAASO miran luz que *viaja*, no que choca. La ley usa choques.
- **Probabilidades positivas:** ninguna medida las prueba en vibraciones pesadas. La condición 5 pide además que sean positivas «en el interior», que nadie ve.

## 4. Unión en un punto e intensidad floja

**A nuestro alcance los datos no dicen nada.** Lo que la cuerda cambia en un choque del LHC es del orden de (E/M)² = 2 · 10⁻²⁸. Una cuerda que se une en un punto y una que se une en una zona del tamaño de la cuerda se ven iguales.

*Única excepción:* que la escala de la cuerda fuera muchísimo más baja. CMS ha buscado vibraciones pesadas de quarks y gluones y no ve nada por debajo de 7,9 TeV ([1911.03947](https://arxiv.org/abs/1911.03947) [T]). Eso quita cuerdas grandes de cierto tipo; no prueba nada sobre la nuestra.

**Floja:** por fuera, las tres fuerzas medidas son flojas a energía alta (core-hyp: 1/α de 12 a 50, *con hipótesis* sobre las partículas que faltan). Por dentro, nada.

## 5. La tabla (R15420)

| | Condición | Marca | Número | Lo que la refutaría |
|---|---|---|---|---|
| **1** | cerrada y orientada | IMPUESTO, sin prueba hoy | – | un quark que sea el extremo de una cuerda abierta |
| **2** | interactúa poco | IMPUESTO; por fuera, medido hasta 10⁴ GeV | faltan 13,8 | que las fuerzas crezcan sin límite antes de la escala de la cuerda |
| **3** | espacio plano, igual en todas partes, un tiempo | **EXTRAPOLADO** | curvatura 3 · 10⁻¹²⁰; cambio de α 5 · 10⁻⁶⁸ por tiempo de cuerda (core-hyp); gravedad normal hasta 0,04 mm ([2002.11761](https://arxiv.org/abs/2002.11761) [R]) | una dirección privilegiada en el vacío, o una dirección más donde se vuela libre |
| **4** | lo pequeño aparte, finitos estados bajo cada energía | IMPUESTO | – | infinitas copias de una partícula, sin peldaños entre ellas |
| **5** | probabilidades positivas, también dentro | IMPUESTO; la regla general, medida a baja energía | 10⁻² | probabilidades que no sumen 1 |
| **6** | cada partícula trae su antipartícula | **EXTRAPOLADO** | K⁰: 6 · 10⁻¹⁹ ([PDG](https://pdg.lbl.gov/2025/tables/rpp2025-tab-mesons-strange.pdf) [T]); protón: 1,6 · 10⁻¹¹ ([BASE](https://doi.org/10.1038/s41586-021-04203-w) [R]); faltan 18 en masa | una pareja con masas distintas |
| **7** | la gravedad es una vibración de esa cuerda | IMPUESTO; ni siquiera se ha visto un gravitón suelto | – | que la gravedad no sea cuántica |
| **8** | fuerzas y quarks también | IMPUESTO | nada bajo 7,9 TeV; faltan 14 | un quark o un gluón que no vibre en la escala de la cuerda |
| **9a** | los choques cumplen la relatividad con cualquier masa | **EXTRAPOLADO** | faltan 13,8 | una velocidad máxima distinta para dos partículas, o que dependa de la energía |
| **9b** | la gravedad tira según el momento | **DEDUCIDO** de 9a, 2 y 7 (1.1); medido en cosas ligeras | 3 · 10⁻¹⁵ | un tirón de giro 2 distinto; *ver la sección 6* |
| – | tira igual del giro *(ya no es condición)* | **DEDUCIDO** (R15241); medido solo en cuerpos que ruedan | 0,28 % y 18 % | el eje de un giro propio que se tuerza distinto |
| **11** | un observador rápido ve una suma de trozos | IMPUESTO, sin prueba hoy | – | solo teoría |
| **12** | tres cuerdas se unen en un punto | IMPUESTO, sin prueba hoy | efecto 2 · 10⁻²⁸ en el LHC | solo teoría, o vibraciones pesadas a nuestro alcance |
| **13** | las cuentas de cargas cierran a un lazo | IMPUESTO en D = 8, que es donde trabaja; en 4D las cargas medidas lo cumplen | protón y electrón, iguales a 10⁻²¹ ([1102.2766](https://arxiv.org/abs/1102.2766) [R]) | en 4D, cargas que no cuadren sin partículas nuevas |

**Cuenta: 0 medidas donde se usan, 3 extrapoladas, 9 impuestas.** *No cambia respecto a core-review19.* La número 10 ya no existe. Para la 3, además, «nuestro mundo» quiere decir D = 4: llevarla a otra D es comparar, no medir.

## 6. Qué puede refutar la ley, y cuándo (R15423, R15424)

**Corrección a core-law4, sección 7.** Dos filas prometen demasiado:

- **Fila 9: «que dos cuerpos caigan distinto».** *No basta.* Un campo ligero de giro 0 o 1 haría lo mismo, y las doce condiciones no lo prohíben. Muchas cuerdas traen uno, el dilatón. Habría que demostrar que la diferencia viene del tirón de giro 2.
- **Fila 9: «que tire distinto de un giro que de otro».** *Tampoco basta sola.* El campo B de la cuerda lee la diferencia de giros entre los lados (core-lasttwo, 1.6) y podría torcer un giro propio.
- **Fila 3: «ver que la fuerza cambia con el momento».** Va contra la frase tal como está escrita, pero *no contra el número 4:* core-hyp ya calculó que haría falta un cambio de orden 1 por tiempo de cuerda.

| Observación | Condición | ¿Refuta? | Estado |
|---|---|---|---|
| velocidad que depende de la energía o de la partícula | 9a o 3 | **sí** | se mide ya; ningún indicio en LHAASO |
| masas distintas de partícula y antipartícula | 6 | **sí** | se mide ya (BASE, ALPHA) |
| que la gravedad no pueda enlazar cuánticamente dos masas | 7 | **sí**, si el experimento es limpio | propuesta, [1707.06050](https://arxiv.org/abs/1707.06050) [R]; hay ya límites a teorías de gravedad clásica, [2203.01982](https://arxiv.org/abs/2203.01982) [R]; sin fecha |
| cuerpos que caen distinto | 9b | *no sola* | 10⁻¹⁷ propuesto en [2211.15412](https://arxiv.org/abs/2211.15412) [R]; no he encontrado misión aprobada |
| relojes que no siguen la gravedad | 9b | *no sola* | reloj ACES, en la estación espacial desde abril de 2025 y en marcha ([CNES](https://cnes.fr/en/projects/pharao) [T]); meta de 2 a 3 · 10⁻⁶ ([1907.12320](https://arxiv.org/abs/1907.12320) [R]); no he encontrado resultado |
| antihidrógeno que cae distinto | 9b | *no sola* | meta del 1 % «en los próximos años» (CERN Courier [T]) |
| giro propio que se tuerce distinto | deducción R15241 | *no sola*, pero sería lo más cercano al paso 1 | propuesta, sin fecha |

**Qué tocaría cada una.** Si cae la 9a, cae todo: el paso 1 y también la mano del quark. Si cae la 7, cae el paso 1. Si cae la 6, vuelven 2, 6 y 10 (core-law4, 1.3).

**Ninguna de estas pruebas distingue esta ley de otras.** La relatividad, las antipartículas y la gravedad cuántica las comparte cualquier teoría de cuerdas, y muchas que no lo son. *No hay hoy una predicción propia de la ley que un experimento pueda mirar.* Es lo mismo que encontró core-rules (R10940 a R10953) para una cuerda concreta.

## 7. Texto que propongo para core-law4

- **Condición 9:** «los choques cumplen la relatividad, con cualquier masa y en cualquier D. *Que la gravedad tire de toda cuerda según su momento, y por igual del giro, se deduce.*»
- **Debajo de la tabla:** «El tirón igual está medido en la masa (3 · 10⁻¹⁵) y en el giro de cuerpos que ruedan (0,28 % y 18 %). *En el giro propio de una partícula no está medido.*»
- **Sección 7, fila 9:** «una velocidad máxima distinta para dos partículas, o que dependa de la energía. *Que dos cuerpos caigan distinto no basta: puede ser otra fuerza.*»
- **Sección 7, fila 3:** «una dirección privilegiada en el vacío, o una dirección más donde se vuele libre».
- **Página del propietario:** donde dice «la gravedad tira de la masa y del giro de toda cuerda», añadir «*medido en cosas ligeras; en las pesadas se deduce de la relatividad*».

También en core-partner, tabla 1.1: P5 pone «OBSERVADO en 4D». *Es cierto para la masa y para cuerpos que ruedan, no para el giro propio.*

## 8. Límites

1. De la mayoría de las fuentes he leído solo el resumen. El de Weinberg también: el paso 2 de 1.1 es mío, a mano, y sin segundo lector.
2. «Mejor límite» quiere decir el mejor que he abierto. Puede haber otros más nuevos.
3. Las filas de Kornack y del péndulo las tomo con el número que da Ni. De Kornack he abierto solo el resumen ([physics/0505089](https://arxiv.org/abs/physics/0505089)), que no lo trae.
4. Las cuentas de las secciones 1, 2.3 y 4 son órdenes de magnitud.
5. No he mirado los hechos F1 a F4 sobre los quarks: el encargo pedía las 12 condiciones.
6. No he comprobado si la 13 se puede deducir de la 5 y la 9. *Idea:* unas cuentas que no cierran suelen romper las probabilidades. Queda anotado.
7. **Ejecutado:** `core_measured.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15420 | Of the twelve conditions of the draft law none is measured where the law uses it: three (flat space, antiparticles, relativity of collisions) are measured in our world and extrapolated, by about 14 powers of ten for collisions, and nine are imposed | literature, abstracts for most sources; the string scale is assumed |
| R15421 | In condition 9 the leading pull of gravity on every string follows from the relativity of collisions, the pole structure and a massless spin 2 graviton: if light strings can make a heavy one, both have the same pull; only the relativity of collisions is extrapolated | literature, Phys. Rev. 135 B1049 (abstract), with the step to heavy strings by hand |
| R15422 | The equal pull of gravity on turn is measured for rolling bodies and orbits (0.28 and 18 per cent in Gravity Probe B) but not for the own spin of a particle: there only the coupling to rotation, an inertial effect, is seen, at 3 per cent for nuclei and 18 per cent for electrons | literature, 1105.3456, 0912.5057, 2006.09334 |
| R15423 | Bodies falling differently would not refute the law by itself, since a light field of spin 0 or 1 does the same and the twelve conditions allow it; core-law4 section 7, rows 3 and 9, need new wording | heuristic |
| R15424 | Observations that would refute a condition cleanly: a speed that depends on energy or species, unequal masses of particle and antiparticle, or gravity shown not to be quantum; none is special to this law, and seeing none does not confirm it | heuristic |
| R15425 | Free fall of excited atoms does not test the weight of the excitation, short by almost six powers of ten; clocks do, at 2.5e-5, if energy is conserved | order of magnitude; 1805.07758, 1812.03711 (abstracts) |
| R15426 | The precession of a neutron spin by gravity in a ground laboratory is of order 1e-13 rad/s, about five powers of ten below present spin tests, and spin dependent free fall is 22 powers short | order of magnitude, by hand; 1006.5425 (abstract) |

**Dependencias:** R15420 de R15200 y R13145. R15421 de R15320. R15422 de ninguna. R15423 de R15200. R15424 de R15420 y R15423. R15425 y R15426 de ninguna. Libres: R15427 a R15439.

**Enmiendas propuestas:** R15080, en las hipótesis: «measured in 4D for light things» pasa a «measured in 4D for mass and for rolling bodies, not for own spin». R15200: la condición 9, con el texto de la sección 7.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*; la tercera edición sigue en vigor.

## 10. Siguiente paso

Ninguno en datos. Quien escriba la cuarta edición aplica los cinco cambios de la sección 7. *Lo que decide sigue siendo la lectura de Astra del paso 1;* puede añadir 1.1, que son cuatro líneas.

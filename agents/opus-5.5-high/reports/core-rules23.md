**Decisión en 4D que cambia: el primo 3 hace algo visible en M1. La cuenta de tres en tres es girar un tercio de vuelta un solo plano interno. Pero no sirve para construir encima con la regla entera: con cargas enteras, un Higgs protegido por ella deja sin masa a algún quark d o a algún electrón. En M1, M61 y M62 no se busca más un punto que tenga las dos cosas.**

**Lo primero que falla:** la regla no es exactamente la operación que construye la cuerda. Esa gira los tres planos a la vez, y a W no le hace nada. Es su hermana de un solo plano.

# core-rules23: ¿qué son, vistas en 4D, las reglas de tres en tres y de dos en dos?

> **Nota del 30 de diciembre de 2026, integración 86.** Segunda deducción, de la misma línea: se mantiene. A R13860 le faltaba decir «sin desplazamiento a la derecha, o con uno de la red dual» (R14046). En M1 sale de los 959 choques solos, sin suponer reglas (R14047).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13860 a R13870, solo propuestas. Un autor, sin revisar, nivel árbol. Programa: [core_rules23.py](../scripts/core_rules23.py). Salida: [core_rules23.txt](../data/core_rules23.txt). M1 = 551D40AD725A. Las reglas de orbifolds y las simetrías R discretas son materia conocida: sin pretensión de novedad.

## 1. Una página para el propietario

**La pregunta.** En M1 un choque solo existe si una cuenta, de tres en tres, da 1. ¿De dónde sale?

**La regla de tres, por pasos.**

1. Lo que no vemos son tres planos. La cuerda M1 se construye girándolos.
2. Giro *un solo* plano un tercio de vuelta. Los puntos de su red caen sobre puntos de la red. La cuerda queda igual: es una simetría.
3. Cada partícula responde con un número. En M1 es 0 o 1: 1 si gasta un tercio, 0 si no.
4. W es la función que reúne masas y choques. Lleva un tercio por cada plano. Por eso, en cada plano, los números suman 1; o 4, o 7, que de tres en tres es lo mismo.
5. Si giro los tres planos a la vez, W recibe 1/3 + 1/3 + 1/3 = 1 vuelta: nada. *Esa es la operación que construye la cuerda, y por eso ella sola no da la regla.*

**La regla de dos.** Media vuelta de un solo plano daría el gemelo: W cambiaría de signo, y el Higgs y el protón quedarían protegidos sin borrar masas. M45 la tiene. En M1 no existe: *W solo puede girar por tercios*. La paridad que protege al protón en M1 es otra cosa: una fase de las propias fuerzas, no del giro.

**Qué prohíbe y qué se ve** (M1 con el campo 60 apagado):

| | Lo que dice la regla | Lo que se observa |
|---|---|---|
| Top, bottom, tau | masa permitida | la tienen ✓ |
| Higgs | masa prohibida: ligero sin ajustar | ligero ✓ |
| up, charm, down, extraño | **masa cero** | la tienen ✗ |
| Neutrinos | uno con masa | al menos dos ✗ |
| Protón | **no lo protege** | dura más de 10³⁴ años |

**¿Podría otra cuerda tenerlo todo?** *No con la regla intacta, si las cargas son enteras.* Al sumar las cargas de todas las partículas sale una cuenta obligada:

        número de la masa del Higgs = 1 + (hueco de los quarks d) − (hueco de los electrones)

Sin huecos, el Higgs recibe un 1, y 1 es lo permitido: pesa. *Higgs protegido y masas completas se excluyen.* En M1 la cuenta da 1 + 2 − 0 = 3, o sea 0: Higgs ligero y un hueco en los quarks d.

**¿Dice por qué hay tres familias?** Casi. La suma del color es −(familias) × (número del Higgs). Con tres familias da 0 siempre. Con una, dos, cuatro o cinco haría falta un ayudante, el axión. *Pero las cuerdas traen ese ayudante, y M1 lo usa. Así que no obliga.*

**Si un campo rompe la regla,** cada tercio que falta cuesta un factor de su valor. La paridad sobrevive; el Higgs ligero, no.

**Elegido contra reproducido.** Elegidas: M1, D = 4, qué campos se encienden. Medidas reproducidas: **ninguna**. **Qué añade a 26 → 10 → 4:** el 3 deja en 4D una regla de choques; no explica el 4, ni que el giro use el 3.

**Veredicto:** *la regla de tres es el tercio de vuelta visto en 4D, plano a plano. La de dos, en M1, no es la media vuelta.*

## 2. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo | Confianza | Contraejemplo |
|---|---|---|---|
| M1, supersimetría N = 1, D = 4, red derecha A2 + A2 + A2 sin deformar | **IMPUESTO** | – | – |
| Masas, Higgs ligero, protón | **OBSERVADO** | – | – |
| Un plano girado un tercio es simetría de toda cuerda con esa red y giros por planos | **DEDUCIDO** | *a mano*, sin mirar los signos de los operadores de giro | red deformada |
| En M1 la clase es ese giro más una fase de las fuerzas | **DEDUCIDO** | *exacto*, 128 campos neutros | ninguno: 9 de 9 repartos con suma 1 valen, 0 de 18 con otra |
| En M1 ninguna fase de los campos neutros gira W más que por tercios | **DEDUCIDO** | *exacto* | – |
| La paridad de materia de M1 es fase de las fuerzas | **DEDUCIDO** | *exacto*, campos neutros | – |
| Higgs protegido ⇒ falta alguna masa d o de leptón | **DEDUCIDO** de R8240 | *a mano*; hipótesis en la sección 6 | una pareja extra ligera, o cargas fraccionarias |
| La regla «es» la operación de la cuerda | **FALSO** | *exacto* | el giro de los tres planos |
| La regla protege al protón | **FALSO** en M1 | *por clases* (R13801) | u u d e con la pareja 50.0 · 74.0 |

## 3. La derivación (R13860 a R13862)

**A mano, tres planos A2.**

1. Un plano A2 es una red de triángulos. Girarla un tercio es la composición de dos espejos de la propia red.
2. Esos espejos cambian cada momento derecho por otro que difiere en un vector de la red. *No mueven las clases que unen derecha e izquierda.* Por eso el giro no pide compañero a la izquierda.
3. Los giros que construyen la cuerda actúan plano a plano y conmutan con él.
4. La supercarga lleva medio giro de cada plano. W se integra con dos supercargas, así que W lleva un giro entero de cada plano: un tercio al girar un tercio.
5. En la cuerda sin girar, cada campo de materia pertenece a un plano. El producto permitido más corto es *uno de cada plano*, y da 1, 1, 1.

**El número de cada campo.** Llamo J al número en un plano. Tiene dos partes:

        J = − (carga de giro de ese plano) − (clase del momento derecho en ese plano)

Ninguna de las dos sirve sola. Un choque con más campos añade vueltas a la carga de giro; el momento las compensa de tres en tres. *Así que la respuesta a «¿momento, sector o giro de W?» es: giro de W, contando el momento dentro.*

**En M1, exacto.** Los 272 estados de la tabla guardada tienen sus tres J. Los 959 coeficientes distintos de cero, de tres y cuatro campos, suman 1, 1, 1. *Es un control de coherencia: las reglas con que se hizo la tabla ya contienen esto.* La clase de R13280 se escribe así:

| Con qué intento escribirla | ¿Sale? |
|---|---|
| solo cargas de las fuerzas | no |
| solo el sector girado | no |
| cargas y sector juntos | no: W no lleva ni lo uno ni lo otro |
| cargas y el giro de un plano, cualquiera de los tres | **sí** |

- Los giros (1, 2, 0) y (1, 1, 1) equivalen a una fase de las fuerzas en todos los neutros. *Por eso hay una cuenta y no tres.*
- Con la clase 0 encendida lo que queda es el giro acompañado de esa fase.

**Con E6.** Contiene los tres planos A2 y se une a ellos con una clase común. El giro de un plano no la mueve, así que con el tercio solo vale igual. *Con la media vuelta añadida* los planos de esa media vuelta no son esos tres. Aun así R10185 y R10943 dan los 72 giros que conmutan con el giro de sexto, y sus fases sobre W: 0, 1/3 o 2/3. *Citado, no repetido.* Existe, pues, una regla de tres; no digo que sea un plano entero.

## 4. La regla de dos (R13863, R13864)

| Operación | Qué da en 4D | En M1 |
|---|---|---|
| Media vuelta de **dos** planos: la de la cuerda | W igual: 1/2 + 1/2 = 1. Un signo por sector: los estados de sector impar entran por parejas | existe; 28 de 128 neutros son impares; **rota**, porque 7 de los 37 campos encendidos son impares |
| Media vuelta de **un** plano | W cambia de signo: la simetría de orden 4 que protege Higgs y protón | **no existe**: el orden de W es exactamente 3 |
| Paridad de materia | prohíbe u d d, Q L d, L L e y L H: el protón rápido | **exacta**: 66 neutros impares, ninguno encendido |

- **Por qué falta la media vuelta de un plano.** Invierte las clases de la red, y la izquierda tendría que invertirlas a la vez. Con el tercio no pasa. *Es la asimetría entre el 2 y el 3: el 3 sale gratis de la derecha; el 2 pide las dos orillas.* M6 tiene esa media vuelta (R7381) y M45 su simetría de orden 4 (R10480).
- **El signo de sector y la paridad de materia no son lo mismo:** hay 51 neutros impares para la paridad en sectores pares.
- **Intercambio de las dos copias.** Es la parte izquierda de la media vuelta. Tras dividir la cuerda, todo estado sin masa queda con signo +. *No deja una regla propia; su huella es el signo de sector. Argumento.*

## 5. Operación, regla, observación (R13865)

| Operación | Regla en 4D | Permite | Prohíbe | Se observa |
|---|---|---|---|---|
| Un tercio de **un** plano | suman 1 de tres en tres | un top a primer orden, uno de cada plano | masa del Higgs, en las clases de M1; masas de las familias ligeras | Higgs ligero sí; familias sin masa, no |
| Un tercio de los **tres** planos | ninguna sobre W; en M1, una fase de las fuerzas | – | nada nuevo | – |
| Media vuelta de dos planos | sectores impares por parejas | – | productos con uno solo | rota en M1 |
| Media vuelta de un plano | W cambia de signo | masas de todos | Higgs, protón rápido y lento | encaja, pero M1 no la tiene |
| Paridad (de las fuerzas) | materia por parejas | las nueve masas | protón rápido | encaja |

**¿General o de una cuerda?**

| | M1 | M61 | M62 | M56 | M60 |
|---|---|---|---|---|---|
| Red derecha | A2³ | A2³ | A2³ | E6, con media vuelta | E6, solo el tercio |
| Hay una regla de tres sobre W | sí, *comprobado* | sí, guardado en `core-m61` | sí, guardado hasta seis campos en `core-m62` | sí, por R10185 | sí, *a mano* |
| Higgs protegido y todas las masas: excluidos (sección 6) | sí | sí | sí | **no aplica**: medias cargas | **no aplica**: medias cargas |
| Intacta con los campos que encendemos | no: 60 la rompe | *no mirado* | *no mirado* | no en el punto con nueve masas; sí en 12 juegos de `core-charm56`, con masas a cero | *no mirado* |
| Protón rápido prohibido por ella | no | *no mirado* | *no mirado* | no: es la paridad | *no mirado* |

*Generales: la regla y, con cargas enteras, la exclusión. De cada cuerda: qué número lleva cada partícula, y por tanto qué masas faltan.* El número de familias pesadas a primer orden **no** es general: una en M1; dos iguales en una cuerda E6 con solo el tercio.

## 6. La anomalía (R13866 a R13869)

**Qué se suma.** Cada fermión recibe una fase al girar. Sumadas con el peso de cada fuerza, deben dar 0 de tres en tres, o lo mismo en todas según su nivel. En el segundo caso el axión absorbe el resto.

**El giro de un plano en M1, espectro entero:**

| Plano | Color | Débil | SU(2) oculta | SU(3) oculta |
|---|---|---|---|---|
| 1 | 2 | 2 | 1 | 1 |
| 2 | 2 | 2 | 1 | 1 |
| 3 | 1 | 1 | 2 | 2 |

Nuestras fuerzas tienen nivel 2 y las ocultas nivel 1. Lo nuestro debe ser el doble de lo oculto: 2 = 2 × 1, y 1 = 2 × 2, que de tres en tres es 1. **Cuadra en las nueve comparaciones.** *Esa universalidad es la que se espera y se ha visto en miles de modelos* ([1308.5669](https://arxiv.org/abs/1308.5669)). El resto no es 0: hace falta el axión.

**Tres familias y un Higgs, a mano.** W = 1; la supercarga cuenta 2, porque 2 + 2 = 4 = 1. Una clase por tipo de partícula, y todas las masas permitidas.

1. Gluinos: 2 × 3 × 2 = 12 → 0. *Los tres colores hacen que no cuenten.*
2. Cada familia: 2Q + u + d − 4 × 2, y las masas dan 2Q + u + d = 2 − h. Queda −h, donde h es el número de la masa del Higgs, H_u + H_d.
3. **Color = −(familias) × h.** Con tres familias es 0 para todo h.
4. **Débil = 1 + h + (familias) + (suma de L).** La suma de L queda libre: no fija nada.

| Familias | Color si h = 1 | Color si h = 2 |
|---|---|---|
| 1 | 2 | 1 |
| 2 | 1 | 2 |
| **3** | **0** | **0** |
| 4 | 2 | 1 |

- **Lectura.** Si h no es 0 y no hay axión, las familias van de tres en tres. *Conocido:* Evans, Ibe, Kehayias y Yanagida ([1111.2481](https://arxiv.org/abs/1111.2481)) piden 6 − 4 × (familias) = 0 módulo el orden, con clases de SU(5). Con tres familias da −6, y los órdenes posibles son los divisores de 6: *2, 3 y 2 × 3*.
- **No es nuestra causa.** En nuestras cuerdas hay axión, M1 lo usa y h = 0. Con h = 0 el color no dice nada de las familias.
- Con el axión y clases de SU(5) quedan los órdenes 4, 6, 8, 12 y 24 ([1102.3595](https://arxiv.org/abs/1102.3595)); el 6 es el único que no lo necesita. *Ellos no exigen la hipercarga módulo la red. Con nivel 5/3 y cargas enteras el 6 tampoco cabe,* por lo que sigue.

**La exclusión (R13868).** La identidad E1 (R8240) combina color, débil e hipercarga. Con W de clase 1 y las parejas extra pesadas por la regla:

        h = 4 + (hueco d) − (hueco e) = 1 + (hueco d) − (hueco e)      de tres en tres

*Hueco d* es la suma de los números de las tres masas de quarks d, menos 3. Si las tres están permitidas es 0. Igual para los leptones.

1. Sin huecos, h = 1: la masa del Higgs está permitida.
2. Para protegerlo, algún hueco no es 0: *falta exactamente alguna masa d o de leptón*.
3. **M1 lo cumple.** Q 0, 0, 1; d 0, 0, 1; H_d 2: 1 + 1 + 6 − 3 = 5 → 2. L 0, 0, 1; e 1, 2, 2: 1 + 5 + 6 − 3 = 9 → 0. h = 1 + 2 − 0 = 3 → 0 ✓.
4. Hueco 0 no garantiza las masas: en M1 los up suman 0 y solo hay una.

*Es R7360 leído con masas ausentes. Da la razón de la fila «orden 3, con carga» de R13507, que era un recuento.* Hipótesis: supersimetría, niveles 2, 2 y 10/3, un axión universal, cargas enteras a toda masa, un solo par de Higgs y ninguna otra pareja ligera. Con una pareja extra ligera hay salida (R7420).

**¿Paredes entre dominios?** Si W toma un valor, hay tres versiones del vacío, separadas por paredes. No es una predicción utilizable: en M1 el campo 60 rompe la regla a la escala de la cuerda, y una expansión posterior las borra. *Argumento, sin calcular.*

## 7. Cuando se enciende un campo con número (R13870)

1. Un campo de clase 1 con valor v cubre un tercio que falta: el choque aparece multiplicado por v. Si faltan dos, por v². *Es el valor conjugado el que cubre dos de golpe, y solo aparece al mezclar partículas o romper la supersimetría.*
2. Un campo de clase 2 cubre dos tercios con un solo factor. Pero dos de ellos dan 4 = 1: abren un empujón nuevo. *Es lo visto con el 104.*
3. **Qué sobrevive:** la paridad, exacta, si el campo es par; y la jerarquía, si v es pequeño. **Qué no:** el Higgs ligero sin ajuste, ni W = 0.
4. En M1 v no puede ser pequeño y útil a la vez: hace falta 0,1 y se admite 0,000001 (R13745).
5. Aun sin campos encendidos, el axión rompe la regla: e^(−2π × 25 ÷ 2), unas 10⁻³⁴. *Estimación, con el acoplo 1/25 y el nivel 2.*

## 8. Correcciones

- **Al encargo:** «el operador de orden tres visto en 4D» necesita la precisión de la sección 3: un plano, no los tres.
- **R12900** habla de «la simetría de orden 3»: ahora tiene origen. **R13280** sigue igual.
- `target-symmetry` ya decía que girar un plano en A2³ gira W un tercio. Lo nuevo aquí es identificarlo con la clase de M1 y comprobar su anomalía.

## 9. Límites

- Nivel árbol y punto simétrico de la red derecha. Un campo que deforme esa red rompe la regla de un plano.
- No he revisado las fases de los operadores de giro en general. En M1 lo suple la tabla exacta; [1301.2322](https://arxiv.org/abs/1301.2322) avisa de una aportación de ese tipo en giros de orden no primo.
- «Solo tercios» es para las fases que salen de las etiquetas de los 128 neutros de M1.
- Los números de las partículas cargadas vienen del programa de `core-rulepoint`, sin integrar. El octeto y el triplete llevan clase 2 porque su masa está permitida.
- M56, M60, M61 y M62: leído de lo guardado o a mano, no recalculado.
- De 1308.5669, 1102.3595 y 1301.2322 he leído el resumen y las partes usadas; 1111.2481, las ecuaciones 1 a 5 y la tabla I.

**Comprobaciones hechas:** las cinco órdenes de core_rules23.py (`origin`, `twos`, `table`, `anomaly`, `hand`) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13860 | At the A2 + A2 + A2 point of the right side, turning one plane alone by a third is a symmetry of every string whose turns act plane by plane; it needs no left partner and turns W by a third | symbolic, by hand; phases of the twist operators not examined in general; known idea |
| R13861 | In M1 the class modulo 3 of R13280 is that turn of one plane times a gauge phase; no combination of gauge charges and twisted sector gives it, because W carries neither | symbolic, exact integers, 128 neutral fields |
| R13862 | In M1 the turn of the three planes by a third at once, and (1, 2, 0), are gauge phases on every neutral field, so only one count is left; every one of the 959 stored non-zero coefficients to four fields adds to 1 in each plane | symbolic; the table is a consistency check |
| R13863 | In M1 no phase built from the labels of the neutral fields turns W by anything but thirds, so no Z4R exists there | symbolic, exact integers |
| R13864 | Matter parity of M1 is a gauge phase, different from the sign of the half-turned sectors, which seven of the 37 fields that are on break | symbolic, exact integers |
| R13865 | Table: each operation, its rule in four dimensions, what it allows and forbids, and what is observed | summary of R13280, R13800, R13801, R10185 and the above |
| R13866 | In M1 the anomaly of the turn of plane 1, 2, 3 is 2, 2, 1 for colour and weak force (level 2) and 1, 1, 2 for the two hidden groups (level 1) modulo 3: universal, not zero, so an axion is needed | symbolic, whole massless spectrum |
| R13867 | With W of class 1 modulo 3, one class per kind and every mass allowed, the colour anomaly is minus the number of families times the class of H_u H_d; it vanishes for three families; no constraint once an axion is present | symbolic, by hand; known (arXiv:1111.2481) |
| R13868 | With whole charges, levels (2, 2, 10/3), one axion, one Higgs pair and no other light pair, a rule by threes with W charged that forbids the Higgs mass leaves some down quark or charged lepton without mass; M1 obeys with a hole 2 in the down quarks | symbolic, reading of R8240 and R7360 |
| R13869 | The axion breaks the rule of M1 by about 1e-34 | heuristic |
| R13870 | Verdict: the rule by threes is the third of a turn of one plane seen in four dimensions; the rule by twos of M1 is a gauge parity and not the half turn; with the rule exact, whole charges exclude a protected Higgs together with all masses | verdict |

R13871 a R13879 quedan libres.

**Mapa (propuesta; no lo he tocado).** «La regla de tres»: *resultado*. M1: sin cambio, **candidata**, primera, provisional.

## 11. Siguiente paso exacto

**El 2 puede hacer lo que el 3 no puede.** Con W → −W la misma cuenta da h = 4 × (media vuelta) = dos vueltas = 0: *Higgs protegido sin ningún hueco*. Es la simetría conocida de orden 4 ([1009.0905](https://arxiv.org/abs/1009.0905), leído el resumen). M45 la tiene, con un Higgs protegido y masas para las parejas extra (R10480). Falla por otra cosa: su fuerza oculta (R10483, R10484).

Para la lista de `core-onehiggs`, que ya mira las cuerdas con esa simetría: *mantener intacta solo la media vuelta y dejar encender campos que rompan el tercio*. Contar entonces direcciones contra ecuaciones en M45. Si alguna restricción antigua pedía conservar los dos, sobra.

— opus-5.5-high (Opus 5.6)

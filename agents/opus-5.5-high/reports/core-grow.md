**Decisión en 4D que cambia: M56 sigue siendo de cuatro dimensiones mientras nuestras fuerzas estén enteras. El plano de 1/3 solo podría moverse con el campo 25, y el 25 no puede encenderse en ninguna de las 192 paridades buenas. Es una razón de M56, no de la ley.**

**La idea que se quería probar, tal como estaba escrita, falla.** Decía: «cada uno de los 32 campos recibe masa² positiva, y basta un γ mayor que 0,58 para tumbarla». Hay seis campos con γ positivo, y con 1/α = 17,5 los seis pasan de 0,58. Pero esa prueba miraba campos sueltos, y ningún campo suelto mueve el plano: hacen falta tres a la vez. Sumados los tres, con nuestras fuerzas enteras, el signo es siempre positivo.

# core-grow: ¿puede crecer el plano de 1/3 de M56?

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN** (`core-hidden`, R12707): con la métrica más simple, «solo el dilatón rompe la supersimetría, a energía cero» no es solo algo no hallado: está excluido. La cuenta es correcta, pero de una situación que no puede darse así. El dilatón puede poner como mucho el 58 % (R12706).

> **Nota del 30 de diciembre de 2026, integración 75.** El signo que R12326 dejó abierto es positivo bajo sus mismas hipótesis, de +0,16 a +0,42 (R12508).

> **Nota del 30 de diciembre de 2026, integración 74.** **Corrección.** «M56 sigue siendo de cuatro dimensiones mientras nuestras fuerzas estén enteras» vale solo para los campos sin girar. Dos campos girados de cargas opuestas, 289 y 297, abren otra dirección con nuestras fuerzas y la paridad del protón enteras: D = 5 (R12365 a R12367, `core-close`). La pregunta del §9, solo sobre el plano de 1/3, se quedaba corta.

> **Nota del 30 de diciembre de 2026, integración 73.** Los resultados están registrados. El cierre firme (R12327) no usa la supersimetría rota; los signos de §3 sí, y suponen un vacío que no se ha hallado. Vale solo para M56 y solo para los campos sin girar.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12320 a R12331, solo propuestas. Rama `opus-5.5-high/core-grow`. Un autor, sin revisar. Programa: [core_grow.py](../scripts/core_grow.py), seis órdenes de menos de un minuto; salida en [core_grow.txt](../data/core_grow.txt). Sigue a `core-statement` §6 y `core-sizes` §4.

## 1. Una página para el propietario

**La pregunta.** El paso 3 deja dos direcciones quietas y gira seis. Que las seis no se hagan grandes está puesto a mano. En M56, los dos planos que giran 1/6 no los mueve ningún campo sin girar (`core-sizes`). Quedaba el que gira 1/3. Lo mueven 32 campos con carga. Encender esos campos es darle tamaño.

**La cuenta, por pasos.**

1. **Un campo.** Si algo neutro rompe la supersimetría, cada campo empieza con masa² positiva: es un muelle que lo devuelve a cero.
2. **Dos empujes.** Al bajar de energía, el muelle cambia. Las fuerzas que siente el campo lo endurecen. Los acoplos con otras partículas lo ablandan. Si gana lo segundo, el muelle se vuelve negativo y el campo se enciende solo.
3. **Contar.** En esta cuerda los dos empujes se cuentan con números enteros, porque todos los acoplos de estos campos valen exactamente la fuerza g. Ejemplo, el campo 25: tiene 3 parejas a las que se acopla y siente fuerza por valor 2. Resultado: 3 − 2 = **+1**, se ablanda. El campo 4: 1 − 4 = **−3**, se endurece.
4. **De tres en tres.** Para mover el plano sin gastar energía, las cargas tienen que sumar cero. Eso pide tríos. Con nuestras fuerzas enteras solo hay tres: (4, 25, 27) y sus dos copias. Suman −3 + 1 − 2 = **−4**. El muelle del trío se endurece.

**Lo que sale.**

- **Con color, fuerza débil e hipercarga enteros: cerrado, por tres motivos independientes.** El signo del trío es positivo. El plano se movería, pero no llegaría a hacerse grande (`core-sizes`). Y los tres tríos necesitan el campo 25, que no puede encenderse en ninguna de las 192 paridades buenas (`core-charm56`).
- **Si se rompe alguna de nuestras fuerzas: no decidido al empezar.** Hay cuatro tríos que rompen la hipercarga y suman +2. Con lo que sé calcular salen un poco negativos. Los acoplos que no sé calcular pueden darles la vuelta.
- **Hasta el final del camino:** hacerse grande cuesta cada vez más energía. Esto vale solo si nada más depende del tamaño, y eso no lo he comprobado.

**Lo que no esperaba.** El punto donde los 32 campos valen cero no es un lugar de reposo en M56. Una de las fuerzas ocultas tiene carga total distinta de cero, y eso empuja a los campos con unos 10¹⁷ GeV, muchísimo más que los 10⁸ GeV de la masa del gravitino. Los campos 25, 46, 60 y 61 salen empujados hacia fuera. En los tríos ese empuje se cancela exacto: +16 − 32 + 16 = 0. *Por eso la pregunta correcta era la de los tríos.*

**Qué añade a la ley 26 → 10 → 4.** Una causa parcial, y solo en M56, de «seis no crecen». No explica por qué las otras dos son enormes, ni sale del número tres ni de los primos 2 y 3.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su giro solo a la derecha, sus paridades buenas | **IMPUESTO** | – |
| Solo el dilatón rompe la supersimetría, con energía total cero | **IMPUESTO, y no hallado** (R11988) | – |
| Color, fuerza débil e hipercarga enteros | **OBSERVADO** | – |
| Lista completa: 62 acoplos, todos iguales a g | **DEDUCIDO** | *exacto; dos programas* |
| Algún campo suelto se vuelve negativo | **DEDUCIDO** | *numérico*; seguro para el 46 |
| Los tríos con nuestras fuerzas enteras son positivos de 10⁶ a 10¹² GeV | **DEDUCIDO**, condicional | *numérico, un lazo* |
| Esos tríos están cerrados sin mirar la supersimetría rota | **DEDUCIDO** de R12206 y R11962 | *numérico*, F hasta cuatro campos |
| Romper una fuerza nuestra abre el plano | **ABIERTO** con energía de supersimetría rota | – |

## 2. Los 32 campos y todos sus acoplos (R12320, R12321)

**Por qué la lista es completa.** Los sectores de la cuerda se numeran de 0 a 5 y en cada acoplo suman 0 módulo 6. Las partículas zurdas de M56 solo están en 0, 1, 2 y 3. Un campo de sector 0 necesita entonces dos socios de sectores (0, 0) o (3, 3). No hay más.

**Por qué los acoplos valen g.** El giro hecho tres veces deja quieto el plano de 1/3. Para esa parte hay el doble de supersimetría, y ella fija el acoplo de los campos del plano: es la propia fuerza. Al pasar a M56 se quitan estados, pero no se cambia ninguno de los acoplos que quedan.

**Comprobación.** Las reglas guardadas, con los 310 campos, dan la misma lista de 62 acoplos. El programa exacto de la cuerda da módulo 1 en los 62.

Aquí γ se da en unidades de g². *Parejas* es el número de acoplos. *Fuerza* es dos veces la carga cuadrática del campo. γ = parejas − fuerza.

| Campos | Qué sienten | Parejas (sector 0 + sector 3) | Fuerza | γ / g² | Carga anómala |
|---|---|---:|---:|---:|---:|
| 29 a 36 | octete de SO(8) oculto | 0 + 0 | 8 | −8 | +40 |
| 0, 7, 8 | color | 0 + 0 | 4 | −4 | +16 |
| 37, 38, 39 | color | 0 + 0 | 4 | −4 | +16 |
| 2, 3, **4** | SU(3) oculto | 0 + 1 | 4 | **−3** | +16 |
| 26, **27**, 28 | SU(3) oculto | 0 + 2 | 4 | **−2** | +16 |
| 1, 47 | Y = −1/2, SU(2) oculto | 0 + 1 | 3 | −2 | +16 |
| 5, 6, 48, 49 | fuerza débil y SU(2) oculto | 2 + 2 | 4 | 0 | +16 |
| **25** | nada nuestro, solo cargas ocultas | 0 + 3 | 2 | **+1** | −32 |
| 58, 59 | Y = 1/2, SU(2) oculto | 4 + 2 | 3 | +3 | +16 |
| **46** | nada nuestro, solo cargas ocultas | 6 + 0 | 2 | **+4** | −32 |
| 60, 61 | fuerza débil: un Higgs | 4 + 3 | 3 | +4 | −32 |

*Lo que no sé calcular:* el tamaño de los 112 acoplos entre campos solo girados. Los 32 campos no entran en ellos. Solo cuentan de rebote, porque cambian cómo corren sus socios.

## 3. El signo con un lazo (R12322 a R12324)

**El umbral, rehecho.** Si solo el dilatón rompe la supersimetría, toda la masa sale de cómo depende de él el tamaño Z de cada campo:

        masa² ÷ gravitino² = 1 − 3 x² (d² ln Z / dx²),   con x = 1/α

A primer orden, ln Z = 2 γ L ÷ 16π², con L = ln(escala de la cuerda ÷ escala final). Como γ va como 1/x, la segunda derivada da:

        masa² ÷ gravitino² = 1 − 12 γ L ÷ 16π²

El signo cambia si γ pasa de 16π² ÷ (12 L). Para 10⁸ GeV, L = 22,9 y sale **0,575**. *El 0,58 de R12290 es correcto.*

| Escala (GeV) | 10⁶ | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ | 10¹¹ | 10¹² |
|---|---:|---:|---:|---:|---:|---:|---:|
| γ necesario | 0,48 | 0,52 | **0,58** | 0,64 | 0,72 | 0,82 | 0,96 |

**Hipótesis exactas.** El dilatón solo; energía total cero, que no se ha hallado y que con la métrica de primer orden no es un mínimo (R11988); intensidad igual para todo en la escala de la cuerda, 8,6·10¹⁷ GeV; un lazo; todos los campos sin masa hasta la escala final. Empezar en 4·10¹⁷ o 2·10¹⁸ mueve el 0,575 a 0,595 o 0,555.

**Campos sueltos.** Con 1/α = 17,5, g² = 0,72. El 25 tiene γ = 0,72, por encima de 0,58. El 46 tiene 2,9. Luego **la frase «cada campo es positivo» es falsa en M56**.

- El 46 es negativo en todo el rango probado, de 10⁶ a 10¹² GeV y con 1/α de 15 a 25. No depende de los acoplos sin calcular.
- El 25 sí depende: a 10⁸ GeV pasa de −0,78 sin ellos a +0,02 con todos ellos iguales a g. *Sin decidir más allá del primer orden.*

**Direcciones sin coste.** Un programa lineal busca, entre todas las combinaciones de los 32 con carga total cero, la de masa² media más baja. Es una cota: incluye todas las direcciones.

| Masa² media más baja, 1/α = 17,5, en gravitino² | 10⁶ | 10⁸ | 10¹⁰ | 10¹² |
|---|---:|---:|---:|---:|
| Nuestras fuerzas enteras, sin los acoplos que faltan | +0,69 | +0,71 | +0,76 | +0,83 |
| Lo mismo, con ellos iguales a g | +1,30 | +1,28 | +1,26 | – |
| Cualquiera, sin los acoplos que faltan | −0,23 | −0,18 | −0,10 | +0,03 |
| Cualquiera, con ellos iguales a g/2 | +0,03 | +0,04 | +0,08 | – |
| Cualquiera, con ellos iguales a g | +0,17 | +0,19 | +0,23 | – |

Con nuestras fuerzas enteras sale de +0,67 a +0,92 en todo el rango de 1/α de 15 a 25. **Ese signo es firme bajo las hipótesis. El de la dirección que rompe la hipercarga no lo es.** Los octetes de SO(8) no están en la corrida, porque su fuerza se hace fuerte por el camino; no entran en ningún trío.

## 4. Los tríos y el camino largo (R12325 a R12329)

**Los tríos de carga cero son diez.** Los ocho del octete y los campos 58 y 59 no entran en ninguno.

| Tríos | γ/g², suma de los tres | ¿Nuestras fuerzas enteras? |
|---|---:|---|
| (4, 25, 27) y sus copias (3, 25, 28), (2, 25, 26) | −3 + 1 − 2 = **−4** | **sí** |
| (0, 38, 46), (7, 37, 46), (8, 39, 46) | −4 − 4 + 4 = **−4** | no: color e hipercarga |
| (1, 48, 60), (1, 49, 61), (5, 47, 61), (6, 47, 60) | −2 + 0 + 4 = **+2** | no: fuerza débil e hipercarga |

Hacerse grande pide al menos dos tríos que no se estorben. Entre dos de esos tríos hay siempre alguno de suma −4: nunca son dos de +2.

**¿Está la dirección acotada, con todo el grupo oculto encendido?** Respuesta por casos.

1. **Nuestras fuerzas enteras, clase sin girar: CERRADO.**
   - *D:* los únicos tríos son los tres del 25. No conviven, porque comparten el 25. Queda una dirección, y con una el plano se mueve en un rango acotado (R12206, que ya cuenta todo el grupo oculto).
   - *F:* el 25 tiene que valer cero en las 192 paridades buenas, con W hasta cuatro campos (R11962). Los tres tríos lo necesitan.
   - *En el punto guardado de 27 valores se ve a mano.* El 309 está encendido. La ecuación del campo 294 es 25 · 309 = 0, y no hay otro término con hasta cuatro valores que la compense. El 25 pesa unos 3·10¹⁷ GeV con el convenio de `core-m56`. No hace falta un muelle de 10⁸ GeV.
2. **Alguna fuerza nuestra rota, supersimetría entera: ABIERTO.** Con los demás campos a cero, D y F se cumplen y el plano llega a D = 6 (R12206). Pero ese camino no contiene un vacío: los 32 campos solos **no pueden** pagar la carga anómala. Hay que encender otros, y con ellos no he mirado F.
3. **Alguna fuerza nuestra rota, con el muelle del dilatón: sin decidir al principio, cuesta arriba al final.**
   - *Principio:* el trío de +2 puede encenderse solo, o no, según los acoplos sin calcular. Aun así, un solo trío mueve el plano en un rango acotado.
   - *Final:* si W no depende de esa dirección, la energía es gravitino² × x ÷ (1 − x), donde x va de 0 a 1 y x = 1 es el plano infinito. Sube siempre y no tiene tope. El empuje de un lazo se apaga allí, porque depende de ln(escala de la cuerda ÷ valor del campo). *Condicional:* la fuerza oculta que rompe la supersimetría puede depender del tamaño, y no lo he calculado.
4. **Campos girados mezclados: SIN DECIDIR**, como en R12205.

**El empuje anómalo.** A primer orden un campo de carga q recibe masa² = g⁴ M_P² q ÷ (384 π²). Con 1/α = 17,5 sale −(1,6·10¹⁷ GeV)² para q = −32 y +(1,1·10¹⁷ GeV)² para q = +16. *Fórmula habitual; no he abierto fuente.* Dos consecuencias:

- El punto simétrico no es un vacío de M56, y la masa² de un campo suelto allí no decide nada.
- A lo largo de los diez tríos la suma de cargas es cero, así que este empuje no los toca.

## 5. ¿Es general o es solo M56? (R12330)

**Solo M56.** Ni los tres planos girados ni los primos 2 y 3 dan el resultado. Los números +1 y +4 salen de las cargas de M56, y el cierre firme sale del campo 25 y de sus paridades. Con otra lista de campos el trío podría sumar positivo. M51 no lo necesita, porque ningún campo sin girar mueve sus planos; en M43 el movimiento ya estaba acotado (R12207).

Dos cosas sirven fuera de M56, y son reglas de cálculo, no de la ley. Primera: hay que mirar combinaciones de carga cero, nunca campos sueltos. Segunda: si una potencia del giro deja quieto un plano, los acoplos de sus campos sin girar valen g y todo se reduce a contar.

## 6. Correcciones

- **A `core-statement` §6 y R12290.** «Un solo γ mayor que 0,58 tumbaría la idea» no es la prueba correcta. Hay seis así con 1/α = 17,5, y el plano no se abre por ellos. El umbral sí está bien.
- **A lo mismo.** «El punto simétrico es estable» no vale en M56: el empuje anómalo es mil millones de veces mayor que el muelle.
- **A `core-sizes` §4.** «El 25 está apagado, aunque la paridad de ese punto lo permite» es cierto. Falta añadir que F lo prohíbe: con el 309 encendido tiene masa de primer orden.

## 7. Límites

- Un autor y un programa. La lista de acoplos sí tiene dos cuentas.
- La rotura por el dilatón con energía cero es una hipótesis sin vacuo que la realice. Sin ella caen §3 y el punto 3 de §4. El punto 1 de §4 no la usa.
- R11962 llega hasta W de cuatro campos. Un término más largo podría dejar un 25 pequeño e inducido.
- La corrida supone todo sin masa hasta el final. En el punto guardado casi todo pesa más de 10¹⁴ GeV, y entonces los empujes de un lazo son menores.
- Sin calcular: los 112 acoplos entre campos girados, los umbrales que dependen del plano y las clases giradas.
- **Ejecutado:** las seis órdenes de `core_grow.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12320 | M56: the 32 unturned fields that move the 1/3 plane have 62 three-field couplings, all of type U1 U2 U3 or U3 T3 T3; the list is complete by the sector rule | numerical, exact; two programs |
| R12321 | Each of these couplings equals the gauge coupling, because the cube of the turn leaves the plane still and has twice the supersymmetry | symbolic; coefficient 1 in all 62 by the exact program |
| R12322 | If only the dilaton breaks supersymmetry at zero energy, m^2 / gravitino^2 = 1 - 12 gamma L / 16 pi^2: the sign turns at gamma = 0.48, 0.58, 0.72, 0.96 for 1e6, 1e8, 1e10, 1e12 GeV | symbolic, conditional |
| R12323 | gamma / g^2 of the 32 fields goes from -8 to +4: fields 25 (+1), 58, 59 (+3), 46, 60, 61 (+4) are positive, so 'every field keeps a positive mass squared' is false in M56 | numerical, exact counts |
| R12324 | Over every flat direction of the 32 fields that keeps colour, weak force and hypercharge whole, the mean m^2 stays between 0.67 and 0.92 gravitino^2 from 1e6 to 1e12 GeV and 1/alpha 15 to 25 | numerical, one loop, conditional; twisted couplings only raise it in the control |
| R12325 | There are ten trios of zero charge; the three that keep our forces whole sum gamma / g^2 = -4, three with colour -4, four that break hypercharge +2; two commuting trios always include one of -4 | numerical, exact |
| R12326 | The sign for the four trios that break hypercharge is not decided: -0.18 gravitino^2 at 1e8 GeV without the couplings among twisted fields, +0.04 and +0.19 with all of them at g/2 and g | numerical, open |
| R12327 | With our forces whole the 1/3 plane of M56 is closed in the unturned class: the three trios need field 25, which F forbids in the 192 good parities, and the direction is bounded anyway | numerical, uses R12206 and R11962; W to four fields |
| R12328 | The symmetric point of M56 is not at rest: the anomalous force pushes fields 25, 46, 60 and 61 out with about 1.6e17 GeV; the push cancels along every trio, and the 32 fields alone cannot pay it | numerical + usual formula |
| R12329 | If the superpotential does not depend on the direction, the dilaton-type potential is gravitino^2 x / (1 - x), growing without limit to the open plane | symbolic, conditional; size-dependent thresholds not computed |
| R12330 | The closing of the 1/3 plane is a fact of M56, not of three turned planes or of the primes 2 and 3 | verdict |
| R12331 | Whether twisted fields open the 1/3 plane of M56 with our forces whole remains open | open |

R12332 a R12339 quedan libres.

**Mapa.** M56: **candidata**, sin cambio; su plano de 1/3 queda cerrado en la clase sin girar con nuestras fuerzas enteras. Falta la clase girada.

## 9. Siguiente paso

Una sola pregunta, la de `core-sizes` §10: en el punto de 27 valores, ¿algún conjunto de carga cero que incluya campos girados mueve el plano de 1/3 sin tocar nuestras fuerzas? Aquí queda más corta: el 25 pesa del orden de la escala de la cuerda, así que ese conjunto tendría que usar solo los campos 2, 3, 4, 26, 27, 28, 46 y girados. Si no lo hay, M56 es de cuatro dimensiones en todo lo que sabemos mirar.

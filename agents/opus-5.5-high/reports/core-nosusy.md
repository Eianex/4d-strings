**Decisión en 4D que cambia: la ley se puede escribir para un universo sin supercompañeros. La línea puede usar cuerdas sin supersimetría. El 1/6 se lee entonces en el Higgs que da masa, no en «toda la materia».**

# core-nosusy: qué queda de la ley 26 → 10 → 4 sin supersimetría en el espacio

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10900 a R10912, solo propuestas. Rama `opus-5.5-high/core-nosusy`. Un autor, sin revisar. Programa: [core_nosusy.py](../scripts/core_nosusy.py), menos de un minuto; salida en [core_nosusy.txt](../data/core_nosusy.txt).

## 1. En una página

**Resultado.** D = 4 no usa la supersimetría. El 1/6 tampoco la necesita, pero cambia de sitio: es lo que paga el Higgs cuando une dos partículas de la misma mitad de la cuerda. El fermión sin masa, él solo, **no** fija el número de direcciones.

**Palabras.** *Supersimetría en el espacio*: cada partícula tiene un compañero de otro espín. No se ha visto. *Compañeros en la superficie*: cada vibración del lado derecho tiene un fermión en la superficie de la cuerda. Eso se mantiene. *Mitades*: al romper la supersimetría con un signo, los estados quedan repartidos en dos mitades, la 0 (sin el signo) y la 1 (creada por él). *Carga común, q*: cuánto giran a la vez los tres planos internos.

**El fermión, por pasos.** Un fermión sin masa vibra en el sector de Ramond, donde los compañeros tienen las mismas frecuencias que los bosones.

1. Un bosón cuesta −1/24 y su compañero +1/24. Suman 0, y pasa en cada dirección, gire o no gire.
2. Por eso ese vacío es 0 en cualquier dimensión. No hay nada que compensar, y **no sale ningún 2 = 24/12**.
3. Medido desde el vacío del interior, el peso del fermión depende de D: 0 en D = 10, 1/8 en D = 8, 1/4 en D = 6 y 3/8 en D = 4. El 3/8 = 9/24 es D = 4 dicho de otro modo. Usarlo para deducir D sería circular.
4. Dentro del 3/8 sí hay un 3. La carga común gasta q² ÷ 6. Un fermión de materia tiene q = ±1/2: gasta (1/4) ÷ 6 = **1/24**, justo el vacío de un bosón.
5. Con m planos internos ese gasto es (m − 2)² ÷ (8m). Solo vale 1/24 si m = 3 (o 4/3, que no es entero). Quedan 8 − 2 × 3 = 2 direcciones.

**El Higgs, por pasos.** Una masa une dos fermiones y un escalar.

1. En la interacción más simple la carga común se conserva: q₁ + q₂ + q del Higgs = 0.
2. Si los dos fermiones son de la misma mitad, sus q son −1/2 y −1/2. El Higgs lleva q = 1 y gasta 1 ÷ 6 = **1/6**.
3. El espacio, sus compañeros y la carga común dan −1/6. La cuenta vuelve: (1/6) ÷ (1/24 + 1/48 + 1/48) = 2, y D = 4.
4. Si son de mitades distintas, q = −1/2 y +1/2. El Higgs lleva q = 0 y gasta 0. Aquí la cuenta **no** aparece. Con supersimetría este caso no existe.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda cerrada con compañeros en la superficie del lado derecho | IMPUESTO | – |
| D = 4 | DEDUCIDO de los quarks observados, sin supersimetría (hipótesis de R8220) | *simbólico, ya registrado* |
| El sector del fermión no fija el número de direcciones | DEDUCIDO | *simbólico* |
| Los giros de los tres planos suman una vuelta entera | IMPUESTO en general | – |
| Entonces la materia lleva q = ±1/2 y gasta 1/24 | DEDUCIDO | *simbólico; visto en los espectros guardados* |
| El Higgs une dos fermiones de la misma mitad, con un acoplo directo | IMPUESTO | – |
| Entonces el Higgs gasta 1/6 y sale el 2 | DEDUCIDO | *simbólico* |
| En el sector girado, la primera vibración fermiónica paga el vacío (Astra) | IMPUESTO, la hipótesis más débil | – |
| Entonces a + b = c; con orden 6 y sin medias vueltas, (0, 1/6, 1/6, 1/3) y vacío −1/6 | DEDUCIDO | *simbólico y código* |
| Otra vía: solo gira el lado derecho, y el giro es el de vacío más bajo | IMPUESTO | – |
| Entonces el giro es (0, 1/6, 1/6, 1/3), **sin pedir supersimetría** | DEDUCIDO | *lista completa, código* |

**Lo primero que falla.** «Toda materia cuesta 1/6» es falso sin supersimetría. En el modelo 610 hay 668 estados escalares sin masa con q = 0, y 7 de los 8 acoplos directos del quark up usan un Higgs de esa clase.

## 2. Qué parte de la ley usa supersimetría

| Parte | ¿La usa? | Por qué |
|---|---|---|
| 26, y 10 al pedir electrones | no | el vector sin masa fija la cuenta; los fermiones vienen de los compañeros en la superficie |
| El lado izquierdo se queda con 24 | no | es una cuenta de unidades de cada fuerza en la superficie: 10 no caben en 9 (R10844). Vale para todo D ≥ 4, donde hay 9 unidades o menos, así que no usa D = 4 (Astra) |
| D = 4 por los quarks (R8220) | no | usa CPT y la anomalía del color |
| D = 4 por un solo giro (R10729) | la pide al **giro**, no al espacio | su hipótesis 2 ya admite el signo que rompe la supersimetría |
| Interior de 9 unidades, tres planos | no | 15 − 6 = 9; que sean planos supone vibraciones libres |
| Carga común | no | basta que los planos giren; todo giro la conserva |
| Que q sea semientera | en parte | exige que los giros sumen una vuelta entera |
| Coste 1/6 de **toda** la materia | **sí** | sin ella hay escalares con q = 0 |

En nuestras cuerdas la supersimetría la rompe un signo h: cambia el signo de los fermiones y mira las cargas izquierdas. No toca los giros. Por eso la carga común sobrevive intacta.

## 3. El fermión sin masa

**Energía.** Un plano girado t tiene bosones con vacío −1/12 + t(1 − t)/2. Sus compañeros de Ramond dan lo mismo con el signo cambiado. La suma es 0 para todo t. En general, para un interior cualquiera con compañeros, el peso mínimo es c/24, y con c = 9 es 3/8. Es un hecho conocido; no he abierto una referencia.

**Consecuencia.** Los términos 1/72 y 1/144 se cancelan en el fermión con otros dos iguales. Un fermión sin masa no distingue el giro (1/6, 1/6, 1/3) de ningún otro. El reparto en cuatro términos es una propiedad de los bosones del espacio, no de los quarks y leptones.

**La carga común en un sector girado.** El estado fundamental tiene q = suma de (1/2 − t) en los tres planos.

- q es ±1/2, y el gasto 1/24, **si y solo si** los tres giros suman un entero. Lo comprobé con todos los giros en pasos de 1/12.
- Con (1/6, 1/6, 1/6), q = 1. Con (1/2, 1/2, 1/2), q = 0.

**Las dos mitades.** Miro siempre el fermión de mano izquierda.

| | Fermiones: q | Escalares: q | Gasto del escalar |
|---|---|---|---|
| Mitad 0 | −1/2 (materia) o 3/2 | ±1 | 1/6 |
| Mitad 1 | +1/2 (materia) o −3/2 | 0 | 0 |

Los de q = ±3/2 gastan los 9/24 enteros en la carga común. Son del tipo que con supersimetría acompaña a las fuerzas. Aquí llevan cargas izquierdas y son partículas corrientes. *Simbólico; la tabla se cumple sin excepción en 610, en M27 y en los 43 espectros guardados de la órbita 5.*

**El 3 que queda.** Siguen existiendo las tres clases (fuerzas, materia, antimateria). Lo que se pierde es la regla fija entre clase y mano: en la mitad 1 van al revés que en la mitad 0.

## 4. Las cuerdas de prueba

**Corrección al encargo.** Los modelos de R6048 a R6050 no llevan el giro (0, 1, 1, 2)/6. Llevan (0, 1, 2, 3)/6. La cuerda sin supersimetría con (0, 1, 1, 2)/6 y tres familias es M27. Uso las dos.

| Potencia del giro | M27: giros, vacío | 610: giros, vacío |
|---|---|---|
| 0 | 0, 0, 0 : −1/2 | 0, 0, 0 : −1/2 |
| 1 | 1/6, 1/6, 1/3 : **−1/6** | 1/6, 1/3, 1/2 : 0 |
| 2 | 1/3, 1/3, 1/3 : 0 | 1/3, 1/3, 0 : **−1/6** |
| 3 | 1/2, 1/2, 0 : 0 | 1/2, 0, 1/2 : 0 |

Son los vacíos derechos de Neveu–Schwarz. El de Ramond es 0 en todas las casillas. El signo h no cambia ninguno: solo cambia qué estados sobreviven.

**El giro (0, 1, 1, 2)/6 con el signo de más.** Las cuatro energías, 1/24, 1/48, 1/72 y 1/144, son las mismas. Lo que cambia es quién paga el 1/6:

1. Mitad 0: lo paga el fermión del plano de 1/3. Es el caso con supersimetría.
2. Mitad 1: lo pagan los dos **bosones** de los planos de 1/6. Con supersimetría esos dos estados están prohibidos. Tienen q = 0.
3. En la mitad 1 también queda permitido el vacío de −1/6. Es un posible taquión, y solo el lado izquierdo puede quitarlo.

*Simbólico, a mano.*

**Las tres familias.**

| | M27 | 610 |
|---|---|---|
| Familias netas en la mitad 0 / mitad 1 | **3 / 0** | **0 / 3** |
| Escalares sin masa con q = ±1 / q = 0 | 740 / 0 | 416 / 668 |
| Acoplos directos permitidos, up: Higgs de 1/6 / de 0 | 2 / 0 | 1 / 7 |
| Lo mismo, down | 8 / 0 | 6 / 14 |
| Lo mismo, electrón | 4 / 0 | 2 / 16 |

*Numérico.* «Permitido» es una regla de cargas: el coeficiente no está calculado. Los números cuentan parejas por componente.

- **M27 cumple el paso del 1/6 entero, sin supersimetría.** Todos sus escalares sin masa gastan 1/6.
- En 610 las tres familias también están juntas, en la mitad 1. Pero su quark up solo tiene acoplos directos con compañeros de la otra mitad.
- Que las tres familias caigan en una sola mitad **no es una ley**: en la cuerda (105, 121, 183) quedan repartidas −3 y +3 ([nosusy-sixth](nosusy-sixth.md)).

**Contraejemplo a «los giros suman un entero».** La cuerda de R9591 lleva la media vuelta de los tres planos, que suma 3/2, y tiene tres familias netas. Sus fermiones girados tienen q = 0. Es también una cuerda donde los acoplos de los quarks están prohibidos: sin carga ±1/2 no hay pareja para un Higgs de q = ±1.

## 5. El giro, sin pedir supersimetría

core-left escogía el giro de vacío más bajo entre nueve. Esos nueve suponían supersimetría. Sin ella son **40**, y el más bajo pasa a ser (1/6, 1/6, 1/6), con vacío −1/4. El criterio solo ya no da los cuatro términos.

Con una condición más, vuelve. Si **gira solo el lado derecho**, los dos lados comparten un número de clases que divide a det(1 − g) (core-complete).

| Vacío | Giro | det(1 − g) | ¿Hay red? |
|---|---|---|---|
| −1/4 | 1/6, 1/6, 1/6 | 1 | no |
| −13/60 | 1/10, 1/6, 3/10 | 1 | no |
| −5/24 | 1/6, 1/6, 1/4 | 2 | no |
| −5/28 | 1/14, 3/14, 5/14 | 1 | no |
| −7/40 | 1/10, 1/4, 3/10 | 2 | no |
| −1/6 | 1/12, 1/6, 5/12 | 1 | no |
| −1/6 | 1/8, 1/6, 3/8 | 2 | no |
| −1/6 | 1/6, 1/4, 1/4 | 4 | no |
| **−1/6** | **1/6, 1/6, 1/3** | **3** | **sí, E6** |
| −2/15 | 1/10, 3/10, 1/3 | 3 | no se excluye |

1. Con 1 o 2 clases no hay red de rango 6: lo prohíbe la regla de la signatura módulo 8.
2. Con 4 clases la única red es D6. Sus giros son permutaciones con signos, y ninguno tiene ángulos (1/6, 1/4, 1/4).
3. Con 3 clases la red es E6, y el giro existe: es el de M30 y M27.

**Lo nuevo.** El giro ganador suma una vuelta entera. Así que la carga común semientera, el 1/24 y el 1/6 **salen**, sin poner la supersimetría. *Simbólico, con lista completa por código.* El precio son dos condiciones impuestas: que la izquierda no gire, que M1 no cumple, y el vacío más bajo, que no tiene todavía una razón física.

### Otras dos entradas al mismo giro, de Astra

Son de Astra (#130, 29 de diciembre; la segunda es su R2454, [nota](https://github.com/Eianex/4d-strings/blob/model/astra/notes/astra-positive-level.md)). Las he comprobado a mano y con `core_nosusy.py astra`. No piden que la izquierda esté quieta, así que M1 no las contradice por ese lado. Sí piden un giro único, y M1 usa dos.

1. **Se supone el vacío −1/6 en un sector.** Los cuatro giros suman 2/3 y ninguno pasa de 1/2. Giran al menos dos planos: D ≤ 6. Si a igual mano partícula y antipartícula se distinguen (R8380), queda D = 4. R2451 excluye dos planos quietos si solo actúa ese giro. Con orden divisor de 6 y un plano quieto solo cabe (1, 1, 2)/6.
2. **Se supone un estado sin masa con excitación positiva** en el sector del propio generador, de orden 6 y sin momento interno (R2454). El presupuesto y todos los modos son doceavos pares, y solo cabe la suma 4/6. Aquí el vacío −1/6 **sale**. M27 tiene ese estado: 54 escalares en la potencia 1. En 610 ese presupuesto es 0.

En los dos casos la suma entera de los giros sale también, porque 1 + 1 − 2 = 0.

### La hipótesis más débil encontrada (Astra, forma preliminar de R2454)

No hace falta suponer el vacío −1/6, ni el orden, ni la supersimetría en el espacio. Se pide una sola cosa: *en un sector girado, sin otros costes, la **primera** vibración fermiónica positiva paga el vacío.* S es la suma de los giros y M el mayor.

1. El vacío es −1/2 + S/2. La primera vibración fermiónica cuesta 1/2 − M. Se pagan si **S = 2M**: el giro mayor es la suma de los demás.
2. Un plano girado: M = 2M, imposible. Cae D = 8.
3. Dos planos: ángulos iguales, D = 6.
4. Tres planos: a + b = c, D = 4.
5. Con cargas distintas a igual mano y D par queda D = 4. Con un solo giro y R2451 giran tres planos.
6. De a + b = c **sale** un espinor que el giro deja quieto. Es una consecuencia. No dice que los estados que sobreviven sean los de ese espinor.
7. Si el orden divide a 6 y c < 1/2, solo cabe (1, 1, 2)/6. Ahí el vacío −1/6 y el coste 1/6 son resultados. El orden 6 sigue impuesto: (1, 2, 3)/7 también cumple S = 2M.

**El caso de media vuelta, M = 1/2.** Un plano de media vuelta tiene una vibración de coste cero, y la siguiente cuesta 1.

- La primera **positiva** nunca paga el vacío. Con otros dos giros a ≤ b < 1/2 haría falta b − a = 1/2, imposible si a > 0. Con dos medias vueltas o más el vacío no es negativo.
- S = 2M significa entonces que el vacío ya es 0. Es el caso (1, 2, 3)/6 de 610: la materia sale del propio vacío.

*Simbólico; comprobado con giros en pasos de 1/24, 1/30 y 1/42.*

**¿Qué hecho físico haría sin masa esa primera vibración?** Ninguno observado lo obliga. He mirado tres.

| Hecho | ¿Obliga? | Por qué |
|---|---|---|
| Hay quarks y leptones ligeros | no | su sector tiene energía 0 con cualquier giro (sección 3) |
| Las cargas distinguen partícula y antipartícula a igual mano | no | obliga a que giren tres planos, no a S = 2M: R9591 tiene S = 3/2, M = 1/2 y tres familias |
| Hay un Higgs ligero | **casi** | ver abajo |

La vibración es un **escalar** de carga común 1. El candidato natural es el Higgs:

> Si un sector con los tres planos girados tiene un escalar sin masa, sin momento interno y sin vibraciones de bosón, entonces S = 2M o S = 1.

Prueba. Cada plano puede quedarse en su vacío o encender su primer fermión, que cuesta 1/2 − t. Encender ninguno pide S = 1. Encender uno pide S = 2t, y ese plano es el mayor. Encender dos pide que dos giros sumen 1 más el tercero, imposible. Encender tres pide S = 2, imposible. Los demás modos ya cuestan demasiado.

En los dos casos hay un espinor quieto y una lectura con carga común 1, es decir, **gasto 1/6**. Con orden exactamente 6 y sin medias vueltas S = 1 no cabe, y queda (1, 1, 2)/6. Así que un Higgs ligero de ese tipo da la suma entera, el 1/6 y los cuatro términos, sin supersimetría en el espacio. *Simbólico.*

**Por qué solo «casi».**

- El Higgs puede venir del sector sin girar. Allí es una vibración de coste 1/2 contra un vacío de −1/2: no tiene masa con ningún giro, y no obliga a nada.
- Puede llevar momento interno o una vibración de bosón. El giro (1/6, 1/4, 1/4) paga con un bosón y no tiene espinor quieto.
- Puede venir de una potencia con solo dos planos girados. En M27 los Higgs que más bajan están en la potencia 3, que gira dos; en la potencia 1 hay uno.
- «Ligero» es un dato a baja energía. «Sin masa a nivel árbol» es una suposición: sin supersimetría un lazo le da una masa del tamaño de la cuerda.

**El orden del giro sobre los espinores.** Un solo plano girado 1/6 da −1 a la sexta potencia. Si el giro es de orden 6 en vectores **y** en espinores, un solo plano no vale, y cae D = 8 (Astra). Con orden 12 en espinores, u orden 3 en vectores, la pregunta se reabre. Añado un límite: ese doble orden 6 no obliga a la suma entera. El giro (0, 2, 3, 3)/6 lo cumple y no la tiene.

**Qué es independiente y qué no.**

| Punto de partida | ¿El vacío −1/6 es un resultado? | ¿Y el coste 1/6? |
|---|---|---|
| Solo gira la derecha y vacío más bajo (sección 5) | sí | sí, el del oscilador |
| Vacío −1/6 en un sector (Astra) | **no, es la hipótesis** | **no es una deducción independiente**: es la misma cifra con otro signo |
| La primera vibración fermiónica paga el vacío, y orden 6 (Astra) | **sí** | **sí** |
| Nivel positivo en el generador (Astra, R2454) | sí | sí, pero se ha pedido que haya un coste positivo |
| Higgs de la misma mitad (sección 1) | no usa el vacío de un sector | sí: q² ÷ 6 con q = 1 y tres planos |

La última fila es otra cosa. Allí −1/6 es la suma de dos direcciones, sus compañeros y la carga común, y vale porque **ya** hay dos direcciones y tres planos. Con D = 4 puesto, «(1/6) ÷ (1/12) = 2» comprueba que todo encaja. No deduce D.

## 6. Los escalares: qué se pierde

- **Total.** Un escalar sin masa a nivel árbol tiene peso derecho 1/2. Eso se supone al decir «sin masa»; no se deduce.
- **Reparto.** Es 1/6 + 1/3 si q = ±1, y 0 + 1/2 si q = 0. Con supersimetría solo existe el primero.
- **Qué fija el 1/6.** Solo la conservación de la carga en el acoplo que da masa. Vale para el acoplo directo de dos fermiones y un escalar. Con más escalares la carga común puede cambiar en unidades enteras.
- **Compañeros.** Ya no hay un escalar por cada fermión con sus mismas cargas.
- **Masa cero.** Nada la protege. A un lazo el Higgs de M27 recibe una masa² negativa del tamaño de la cuerda ([nosusy-sixth](nosusy-sixth.md)). La ley no explica un Higgs ligero.

## 7. La energía del vacío del espacio

La ley habla de energías de la superficie de la cuerda, sector por sector y a nivel árbol. Dice qué estados tienen masa cero y dónde puede haber un taquión. No habla de la energía del vacío del espacio, que aparece a un lazo y suma los estados de toda masa, los fermiones con signo menos. Con supersimetría esa suma es cero. Sin ella no: las guardadas son −0,032 M_s⁴ en 610 (punto racional) y +0,028 M_s⁴ en M27, con M_s la escala de la cuerda. Son enormes frente a la observada, y dejan suelto el campo que fija la intensidad de las fuerzas. Los números 26, 10 y 4 no cambian por eso, porque salen del nivel árbol. Pero la ley no da ninguna razón para que esa suma sea pequeña, y −1/6 no es una energía del vacío del universo.

## 8. La ley, en cinco pasos, sin supercompañeros

1. **Cuerda cerrada.** 24 vibraciones a cada lado, D = 26. *Impuesto.*
2. **Hay electrones.** Un lado recibe compañeros en la superficie y baja a 8 direcciones, D = 10. *Deducido, si el espín 1/2 viene de ahí.*
3. **Hay quarks.** No caben en un lado así, en ningún D ≥ 4: el otro sigue con 24. A igual mano, quark y antiquark se distinguen: quedan 2 direcciones y 9 unidades internas, D = 4. *Deducido con las hipótesis de R10844 y R8220.* Contraejemplo si solo se pide que las dos manos sean distintas: D = 6 y D = 10 (R8382, R8383).
4. **En el sector girado la primera vibración fermiónica paga el vacío** (Astra). Entonces el giro mayor es la suma de los otros: a + b = c. La suma de los giros es entera, la materia gasta 1/24 y ese escalar gasta 1/6: (1/6) ÷ (1/24 + 1/48 + 1/48) = 2. *La condición se impone; es la hipótesis más débil encontrada, y un Higgs sin masa en ese sector casi la daría. El resto se deduce.* Contraejemplos: R9591 no la cumple y tiene tres familias. En 610, además, hay Higgs de gasto 0.
5. **El giro usa el 2 y el 3, orden 6, sin medias vueltas.** Solo cabe (0, 1/6, 1/6, 1/3), y el último 1/48 se ve como 1/72 + 1/144. *El orden se impone; el giro y el vacío −1/6 se deducen.* Contraejemplo: (1, 2, 3)/7. Otra vía da los pasos 4 y 5 a la vez, sin pedir el orden: que gire solo la derecha, con el vacío más bajo (sección 5). M1 no la cumple.

**Qué añade.** Los pasos 4 y 5 ya no piden supercompañeros. Su mejor apoyo observado es el Higgs, y ese apoyo es incompleto.

## 9. Correcciones y límites

- **Corrige a core-left, R10848:** «supersimetría a la derecha» se cambia por «los giros suman un entero y el Higgs une fermiones de la misma mitad». Para *toda* la materia sigue haciendo falta la supersimetría.
- **Corrige a core-left, R10847:** la lista de nueve giros suponía supersimetría. Sin ella, el de vacío más bajo es otro si no se exige que gire solo la derecha.
- **Matiza a core-complete, sección 7:** decía que al romper la supersimetría el giro deja de sumar cero y las clases se mezclan. En nuestras cuerdas no pasa: la suma sigue, y lo que se invierte es la mano en la mitad 1.
- **Amplía core-left, sección 3.** Tampoco sirve pasar solo la hipercarga al lado con compañeros: una carga abeliana de fuerza no nula sube el peso por encima del mínimo de Ramond, y el fermión deja de tener masa cero (Astra, comprobado). La carga común no hace eso, porque no es la carga de una fuerza: su corriente está hecha de los propios compañeros.
- El paso 4 sigue sin decir por qué D = 4. La cuenta con el Higgs usa que quedan tres planos; es una comprobación coherente, no una segunda deducción independiente de D.
- M27 está apartada como universo (R10005, R10008), y 610 es una silla en ese punto (R6061). Aquí sirven solo como laboratorio.
- Todo supone vibraciones internas libres. En un interior general puede no haber carga común; queda solo el 3/8.
- De R9591 leí el informe y calculé q a mano; no rehíce su espectro. Los 43 espectros de la órbita 5 están en una memoria local, no en el repositorio.
- Ejecutado: `core_nosusy.py` (fermion, turns, sectors, s610, m27, astra, balance, cache) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10900 | The Ramond side of a massless fermion has zero energy plane by plane for every turn, so it fixes no number of directions; its inner weight (10 - D)/16 is 3/8 only because D = 4 | symbolic |
| R10901 | A matter fermion spends (m - 2)^2/(8m) in the common charge of m inner planes; it equals 1/24 only for m = 3 | symbolic |
| R10902 | In turned sectors the common charge of the massless fermion is +-1/2 if and only if the three turns add to a whole number; the string of R9591 (sum 3/2) is a three-family counterexample to that condition | symbolic |
| R10903 | Without spacetime supersymmetry a Higgs with a direct tree coupling to two fermions spends 1/6 in the common charge if both are in the same half of h, and 0 if they are in different halves | symbolic, for turns with whole sum and h a sign on fermions and left charges |
| R10904 | In 610, M27 and 43 stored spectra of orbit 5 half 0 has left-handed q = -1/2, 3/2 and scalars q = +-1; half 1 has q = 1/2, -3/2 and scalars q = 0 | numerical |
| R10905 | The three net families sit in one half: half 0 in M27, half 1 in 610; all 740 massless scalar states of M27 spend 1/6; not a law, (105,121,183) splits them | numerical |
| R10906 | In 610 seven of the eight direct up couplings allowed by the charges use a Higgs of common charge zero, so "matter costs 1/6" fails there | numerical |
| R10907 | Among the 40 lattice turns with one still plane, supersymmetry not asked, (1/6,1/6,1/3) has the lowest vacuum of those that can act on the right side only; without that condition (1/6,1/6,1/6) is lower, -1/4 | symbolic, complete list by code |
| R10908 | With the turn (0,1,1,2)/6 and the extra sign the four energies stay; the 1/6 is paid by the two bosons of the 1/6 planes, forbidden with supersymmetry, and the vacuum -1/6 is allowed on the right | symbolic |
| R10909 | Steps 26, 10, D = 4 and the still left side use no spacetime supersymmetry; only "all matter costs 1/6" does | symbolic, uses R8220, R10844 |

| R10910 | Vector order 6 and spinor order 6 exclude a single turned plane (Astra) but do not force the turns to add to a whole number: (0,2,3,3)/6 | symbolic, complete list by code |
| R10911 | A sector with three turned planes has a massless scalar without lattice momentum or boson oscillators if and only if the largest turn is the sum of the other two or the three add to 1; both leave a still spinor and allow common charge 1, cost 1/6 | symbolic |
| R10912 | With a half turn the first positive NS fermion mode never pays the vacuum; S = 2M then means a zero vacuum (completes the half-turn case of Astra's preliminary R2454) | symbolic |

R10913 a R10919 quedan libres. Las entradas de Astra de la sección 5 son suyas (R2454 y #130) y no llevan ID mío.

**Siguiente paso.** Ver si el Higgs puede dejar de ser «casi». Pregunta concreta: en una cuerda con cargas distintas a igual mano, ¿un Higgs del sector sin girar puede dar masa directa a tres familias que vengan de sectores girados? Si la suma de potencias lo impide, el Higgs tiene que ser girado y la condición del paso 4 tendría un hecho físico detrás.

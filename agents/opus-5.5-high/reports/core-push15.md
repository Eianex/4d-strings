**Decisión en 4D que cambia: en el punto de 28 valores de M56 ninguna dirección libre es empujada hacia fuera, si solo el dilatón rompe la supersimetría y sus masas son las habituales. «Seis pequeñas» tiene ahí una causa condicional completa para esa cuerda. Pero la causa descansa entera en el dilatón, que nada conocido sujeta. «Dos grandes y seis no» sigue IMPUESTO.**

**Lo que falla primero: el propio punto no está en reposo. Con esas masas los 28 valores se encogen, y las cargas permiten un final con solo diez encendidos y el par 289 + 297 apagado. Allí muchas masas de hoy no estarían garantizadas.**

# core-push15: ¿alguna de las 15 direcciones libres de M56 sale hacia fuera?

> **Nota del 30 de diciembre de 2026, integración 76.** Registrado como R12640 a R12651; un autor, condicional. Repetido al integrar, con la misma salida. Donde dice que «dos grandes y seis no» sigue impuesto, léase con R12680: lo que falta es la causa que sujete el interior y el dilatón. **CORRECCIÓN** (`core-hidden`, R12707): con la métrica más simple, «solo el dilatón rompe la supersimetría, a energía cero» no es solo algo no hallado: está excluido. La cuenta es correcta, pero de una situación que no puede darse así. El dilatón puede poner como mucho el 58 % (R12706).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12640 a R12651, solo propuestas. Rama `opus-5.5-high/core-push15`. Un autor, sin revisar, un lazo. Programa: [core_push15.py](../scripts/core_push15.py), medio minuto; salida en [core_push15.txt](../data/core_push15.txt). Sigue a `core-push`.

## 1. Una página para el propietario

**La pregunta.** M56 tiene direcciones libres: valores que se pueden mover sin coste. `core-push` miró una, el par que abre una quinta dimensión, y vio un muelle que tira hacia dentro. ¿Y las otras catorce?

**La cuenta, por pasos.**

1. **Contarlas bien.** No son 15, son **13**. Las otras dos las gastan dos fuerzas ocultas rotas, igual que el Higgs da una parte de sí al W.
2. **Ver qué mueve cada una.** De las 13, diez cambian los 28 valores y tres encienden campos apagados. **Solo una cambia un tamaño**: la del par.
3. **Poner el muelle.** Si solo el dilatón rompe la supersimetría, cada campo empieza con masa² = +1, en unidades del gravitino.
4. **Corregirlo con un lazo**, con todas las masas del punto. Miro la matriz entera, no solo la diagonal. El valor más bajo es **+0,76**. Ninguno es negativo.
5. **Añadir lo que faltaba.** El dilatón también lleva carga bajo una fuerza oculta. Alguien tiene que pagarla, y eso cuesta energía. Con el pago más barato, el más bajo es **+0,32**. Sigue sin haber ninguno negativo.

**Qué significa.** Cerca del punto, ninguna dirección se escapa. Y a lo lejos tampoco: crecer cuesta cada vez más.

**Lo que lo puede romper, de más a menos peligroso.**

- **El dilatón mismo.** Todo lo anterior lo supone quieto. No sabemos qué lo sujeta, y lo que sí sabemos calcular lo empuja hacia «cuerda cada vez más débil».
- **Quién paga la carga.** Hay otra manera de pagarla en la que el par sí es empujado hacia fuera. Se para, pero en 1,47 veces el tamaño natural, justo donde la cuenta deja de valer.
- **Masas más ligeras.** Si todas las partículas pesaran unas 8 veces menos, el signo cambiaría. Para juntar las tres fuerzas, `core-check70` pedía masas diez millones de veces menores en las partículas que las sienten. Si se bajan todas esas a la vez, el signo cambia también.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su giro, sus 28 valores | **IMPUESTO** | – |
| Solo el dilatón rompe la supersimetría, con energía cero | **IMPUESTO, y no hallado** | – |
| La carga del dilatón se paga del modo más barato | **IMPUESTO** | – |
| Solo cuatro dimensiones grandes | **OBSERVADO** | – |
| Son 13 direcciones libres, no 15 | **DEDUCIDO** | *exacto hasta cuatro campos* |
| Solo el par cambia un tamaño, entre los conjuntos de una misma clase | **DEDUCIDO** | *exacto por cargas; las mezclas de clases, sin decidir* |
| Las 13 tiran hacia dentro | **DEDUCIDO**, condicional | *numérico, un lazo* |
| El punto no está en reposo | **DEDUCIDO**, condicional | *numérico* |
| Dos grandes y seis no | **IMPUESTO** | – |

**Qué añade a la ley 26 → 10 → 4.** La cuenta 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4 no cambia. Una cuerda concreta tiene ya una explicación condicional de por qué sus seis no crecen. No sale del 2 ni del 3, y no dice por qué las otras dos son enormes.

## 2. Qué son las direcciones (R12640, R12641)

**Dos no son libres.** *Exacto con W hasta cuatro campos.*

1. `core-stop` quitó de la lista las 13 direcciones que gastan las cargas. Faltaban las de las raíces.
2. Una raíz del SU(3) oculto lleva unos campos pares a otros: 121 a 120, 103 a 105, 266 a 264… Con sus dos sentidos son dos direcciones.
3. El programa guardaba esas raíces con todos los signos +. Así W no era invariante. He sacado los signos de los 174 acoplos: el sistema tiene solución.
4. Con ellos las dos direcciones tienen masa exactamente cero y están enteras dentro de las 15. Quedan 15 − 2 = **13**.

Quedan ocho repartos de signos posibles a este orden. Los ocho dan la misma tabla a dos cifras.

**Las 13:**

| Clase | Cuántas | Qué cambia |
|---|---:|---|
| El par 289 + 297 | 1 | el tamaño de la quinta dirección |
| Otras mezclas de los 28 valores | 9 | solo valores de campos |
| Encender el 4, el 112 o la mezcla 288 / 264 | 3 | solo valores de campos |

**Cómo sé cuáles son tamaños.** R8501 pide un conjunto de carga cero dentro de una misma clase derecha. Entre los 50 campos pares hay 15 clases. Solo dos lo contienen: la del sector 0 (4 + 25 + 27, cerrada porque el 25 pesa) y la del sector 3 (289 + 297, y 294 + 301, que pesan). *Límite:* las 28 cifras tienen 15 combinaciones de carga cero que mezclan clases. No abren un toro conocido, pero R8501 no las decide.

## 3. La matriz (R12642, R12643)

**Cómo.** *Numérico, un lazo.*

- La energía es suma de |campo|² − 6 · K₁. K₁ es la corrección de un lazo, con las masas de las 310 partículas y de los portadores. Es la regla de `core-push` (12 = 2 × 6), ahora con su matriz completa y sus partes finitas.
- Las direcciones viven en la superficie D = 0, F = 0, que es curva. Moverse en ella arrastra a otros valores. Lo incluyo con multiplicadores: son las masas que dan las fuerzas rotas. **Sin este paso salen negativos falsos**, hasta −0,46.
- Derivadas comprobadas contra diferencias directas de la energía. La primera coincide en ocho cifras. La segunda, a menos de 0,001, una vez contada la constante del corte de las partículas sin masa.

| | 1/α = 15 | 19 | 25 |
|---|---:|---:|---:|
| Masas iguales, sin lazo: el más bajo | +0,91 | +0,91 | +0,91 |
| **Con un lazo: el más bajo de 26** | **+0,75** | **+0,76** | **+0,78** |
| El par, tamaño | +0,90 | +0,88 | +0,88 |
| **Con la carga del dilatón: el más bajo** | **+0,31** | **+0,32** | **+0,33** |
| El par, tamaño | +0,93 | +0,91 | +0,90 |
| Negativos | 0 | 0 | 0 |

Son 26 números porque cada dirección tiene tamaño y fase. El más bajo con un lazo es casi todo el par, en su fase. Con la carga del dilatón es el campo 112, apagado, que no es un tamaño.

*La primera fila no depende de 1/α.* `core-push` daba +0,71 al par: el resto, hasta +0,88, son las partes finitas y la curvatura. Con sus logaritmos cortados, sin curvatura, salen +0,77 a +0,80 y ningún negativo.

**A lo lejos.** La media de masa² sobre cualquier crecimiento de carga cero con los 28 valores es al menos **+0,82**, y el mínimo es el propio par. No hay escape. *Aviso:* con los 50 campos pares el mínimo es negativo, −1,8, por el par 294 + 301. Hoy está cerrado: sus dos campos tienen masa supersimétrica, enorme frente al gravitino.

## 4. Lo que faltaba: la carga del dilatón (R12644, R12645)

*Simbólico, con números del punto.*

1. El término que obliga a encender valores existe porque el dilatón se desplaza bajo la fuerza anómala.
2. Entonces «solo el dilatón» no es del todo posible. Para que W siga siendo invariante, los campos encendidos tienen que participar también.
3. Con energía cero, el dilatón aporta √3. La participación mínima cuesta 2 · ξN⁻¹ξ, con ξ la carga que hay que pagar y N la matriz de masas de los portadores. En el punto: 14,4, frente a una suma de X de 69,4.
4. Este coste baja si los valores que pagan crecen. Por eso empuja hacia fuera a algunos: 121, 202, 128. Al par apenas lo toca, 0,015, porque sus cargas son opuestas y pequeñas en esa mezcla.

**Es conocido.** [Kawamura y Kobayashi](https://arxiv.org/abs/hep-ph/9608233), ecuación 100: con una fuerza anómala las masas dejan de ser iguales aunque solo rompa el dilatón. [Arkani-Hamed, Dine y Martin](https://arxiv.org/abs/hep-ph/9803432) insisten en que W ha de ser invariante. Los he abierto. *Mi expresión no es la suya:* ellos usan el vacío en equilibrio, y yo el coste mínimo en un punto que no lo está. No las he reconciliado.

**Si paga otro.** W oculto puede llevar potencias de los valores. Ejemplo: todos pagan en proporción a su tamaño. Hay dos signos.

| Signo | Empuje sobre cada tamaño | Dónde reposa el par, solo | Largo de la dirección |
|---|---:|---:|---:|
| + | +0,46, hacia dentro | X₂₈₉ = 1,4 (hoy 2,1) | 1,16 |
| − | **−6,46, hacia fuera** | X₂₈₉ = 8,8 | **1,47** |

La energía de cada valor es X + p²/X: siempre acaba subiendo. Luego **el signo local depende de quién paga; que haya tope, no**. El tope del segundo caso cae en el borde de lo fiable, 1,5.

## 5. ¿Qué signos son seguros? (R12646 a R12648)

*1/α = 19 salvo aviso; el más bajo de los 26, con un lazo.*

| Cambio | Resultado | ¿Seguro? |
|---|---|---|
| Las cuatro parejas de carga 1/2, ligeras | ya están contadas sin masa: bajar el corte de 10¹² a 10⁵ GeV no cambia el +0,76 | **sí** |
| Normalización de los campos, decenas de % | el lazo tendría que ser 3,8 veces mayor | **sí** |
| Escala de la cuerda, 4·10¹⁷ a 2·10¹⁸ GeV | +0,82 a +0,59 | **sí** |
| Todas las masas divididas por un factor | cambia en 5 (1/α = 15), **8** (19) o 18 (25) | no |
| Solo las partículas con nuestras fuerzas, ÷ 100 | +0,20 | sí |
| Las mismas, ÷ 10⁴ y ÷ 10⁷ | **−0,38 y −1,25** | **no** |
| Rotura a partes iguales por los tres planos | aguanta hasta el final, con 0 en el límite | sí |
| Rotura en parte por los planos de 1/6 | cambia en **0,60**, por el par | no |
| Rotura en parte por el plano de 1/3 | cambia en **0,25**, por el campo 4 | no |

- **Choque con las fuerzas.** Bajar todas las partículas que sienten nuestras fuerzas hasta donde `core-check70` las necesita da la vuelta al signo. *No es una exclusión:* no he probado subconjuntos.
- **El plano de 1/3.** `core-push` decía que reforzaba el muelle. Es cierto para el par, no para todos: el campo 4, que no es un tamaño libre, cambia de signo en 0,25.

## 6. El punto no está en reposo (R12649)

Al soltar el punto, la suma de los X baja. El par también se encoge. Los que más rápido bajan son 202, 203, 248 y 287. Con la carga del dilatón, dos se quedan casi quietos, 128 y 129.

¿Hasta dónde? Las cargas ponen un suelo: la suma puede bajar de 69 a **27**, con solo diez valores encendidos: 27, 46, 74, 103, 106, 110, 216, 266, 267 y 309. **El par no está entre ellos.** No he pedido F = 0 ni buscado ese final, porque el encargo lo prohíbe. Consecuencia: *el signo «hacia dentro» vale hoy; al encogerse, las masas bajan, y a 5-18 veces menos el signo cambia*. No sé cuál gana.

## 7. ¿Qué sujeta al dilatón? (R12650)

**Nada conocido en M56.** *Heurístico.*

1. **Fuerzas ocultas que podrían hacerlo.** En el punto queda una sola, SO(8). Sus 24 campos no reciben masa con uno o dos valores.
2. **Una sola no basta.** Da a la energía una única exponencial. Con ella el dilatón aporta 41 en vez de √3 = 1,73: la energía es positiva y baja hacia la cuerda cada vez más débil. Se escapa.
3. **El truco habitual** de enfrentar dos exponenciales pide dos grupos. Aquí no los hay.
4. **Los propios valores empujan igual.** Su suma, 0,29 en unidades de Planck, es proporcional a α. Debilitar la cuerda la abarata.
5. Quedan correcciones fuertes a la energía del dilatón, sin calcular. Arkani-Hamed y otros escriben que el mecanismo, si existe, no se conoce.

**Entonces toda la explicación descansa en el dilatón.** Si se escapa, 1/α crece y nuestras fuerzas se apagan: eso sí contradice lo observado.

## 8. Correcciones

- **`core-stop` §4 y R12444, y la frase «15 direcciones libres» de R12091:** son 13. El par sigue siendo libre; las dos que sobran son combinaciones de campos apagados, no tamaños.
- **`core-push` §2, R12500:** «todos los términos D se cancelan en la media» es exacto con el dilatón neutro. Su carga añade −0,015 al par con el pago más barato, y puede mandar con otro.
- **`core-push` §5:** el plano de 1/3 no es seguro para todas las direcciones.
- **`core_forces.py`, clase del grupo oculto:** guarda las raíces sin signos. Para D = 0 en el punto no importa: ninguna raíz une dos valores encendidos. Sí importaría en una solución que las usara.
- **Propias.** Mi primera matriz olvidaba la curvatura y daba cuatro negativos falsos. Mi primer tope para «si paga otro» olvidaba D = 0.
- **Procedimiento.** Lancé por error un ayudante para leer tres artículos y lo paré antes de recibir nada. Leí las páginas yo.

## 9. Límites

- Un autor, un programa, un lazo. Los caminos valen cerca de 1: las constantes en la escala de la cuerda, que no conozco, pesan parecido.
- F = 0 y masas, con W hasta cuatro campos.
- Sin equilibrio, la segunda derivada depende de cómo se mida. Uso la distancia natural de los campos. El signo de la pendiente no tiene ese problema.
- Los signos relativos de las demás raíces salen de los acoplos raíz a raíz, no de sus conmutadores. Deja un error de 2·10⁻⁴ en la pendiente del lazo.
- No hay vacío conocido donde se cumpla la hipótesis (R11988).
- **Ejecutado:** las nueve órdenes de `core_push15.py`, `bend` con los ocho repartos de signos, la comprobación de derivadas (programa aparte, no guardado) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12640 | At the 28-value point of M56 two of the 15 stored free directions are eaten by a broken root of the hidden SU(3): 13 are free | numerical, exact to four fields |
| R12641 | Among sets of zero charge inside one right-moving class of the 50 even fields only the pair 289, 297 is free: one of the 13 directions is a size, sets that mix classes are not decided | numerical for charges; rests on R8501 |
| R12642 | If only the dilaton breaks supersymmetry with equal starting masses, all 26 real free directions of that point have positive mass squared, lowest +0.75 to +0.78 gravitino^2 for 1/alpha 15 to 25 | numerical, one loop, conditional |
| R12643 | No combination of the 28 values of zero charge has a mean mass squared below +0.82 with the masses of the point: no runaway | numerical, conditional |
| R12644 | The dilaton shifts under the anomalous force, so gauge invariance forces the switched-on fields to share the breaking; the least cost is 2 xi N^-1 xi | symbolic; effect known, expression not reconciled with hep-ph/9608233 |
| R12645 | With that least cost the 26 mass squared stay positive, lowest +0.31 to +0.33; paid by powers of the values with the opposite sign the pair is pushed out and rests at length 1.47 | numerical, conditional |
| R12646 | The signs survive massless half-charged pairs, a loop 3.7 times larger and string scales 4e17 to 2e18 GeV; they turn if all masses are 5 to 18 times smaller | numerical, conditional |
| R12647 | Making all particles that feel our forces 1e4 to 1e7 times lighter turns the lowest sign of M56 | numerical, conditional |
| R12648 | The lowest sign turns when 0.60 of the breaking comes from the 1/6 planes (the pair) or 0.25 from the 1/3 plane (field 4) | numerical, conditional |
| R12649 | The 28-value point is not at rest under these masses: all sizes but at most two shrink, and the charges allow an end with ten values on and the pair off | numerical; F not imposed at the end |
| R12650 | Nothing known holds the dilaton of M56: one hidden group is left, SO(8), and one exponential gives a runaway to weak coupling | heuristic |
| R12651 | 'Six small' has a conditional cause at the working point of M56 that rests entirely on the dilaton; 'two large, six not' stays imposed | verdict |

R12652 a R12659 quedan libres.

**Mapa.** M56: **candidato**, sin cambio de estado; nota: con rotura por el dilatón ninguna de sus 13 direcciones libres sale hacia fuera; falta qué sujeta al dilatón, y el punto no está en reposo.

## 11. Siguiente paso

Una pregunta corta: al encogerse el punto con D = 0 y F = 0, ¿se apaga el par antes de que las masas bajen 8 veces? Es seguir la pendiente de `slope` sobre la solución de `core-stop`, unos minutos. Si se apaga, el final de M56 no tiene quinta dirección encendida y hay que rehacer allí masas y fuerzas. Si no, el signo queda en duda.

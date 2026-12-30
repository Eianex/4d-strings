**Decisión en 4D que cambia: se deja de usar «el dilatón solo rompe la supersimetría a energía cero» como apoyo de M56. Las fuerzas ocultas de M56 no lo consiguen, y con la métrica más simple ninguna fuerza lo conseguiría. Hace falta otro campo que cargue con al menos el 42 % de la rotura, o una corrección de la métrica que hoy no sabemos calcular.**

**Lo que falla primero:** el dilatón se escapa. En el punto de trabajo de M56 queda una sola fuerza oculta que se hace fuerte, y una sola no lo frena.

# core-hidden: ¿pueden las fuerzas ocultas de M56 sujetar su mundo?

> **Nota del 30 de diciembre de 2026, integración 76.** Registrado como R12700 a R12709; un autor. La fórmula 2 − 6p² es un criterio conocido: aquí p es la parte de |F|². R12701 queda como pregunta abierta. **CORRECCIÓN** (`core-share42`, R12750): el límite del 58 % vale si el acompañante tiene la métrica más simple. Con el tamaño de un segmento solo cabe el reparto 1/3 y 2/3, sin margen; con un solo plano, ninguno.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12700 a R12709, solo propuestas. Rama `opus-5.5-high/core-hidden`. Un autor, sin revisar. Programa: [core_hidden.py](../scripts/core_hidden.py). Salida: [core_hidden.txt](../data/core_hidden.txt). La mayor parte de la pregunta ya estaba respondida en [core-hidden56](core-hidden56.md) (R11980 a R11996); aquí se aplica al punto de 28 valores y se añaden dos cosas nuevas (§3 y §5).

## 1. Una página para el propietario

**Palabras.** *Dilatón*: el campo cuyo valor fija la intensidad de todas las fuerzas. *Fuerza oculta*: una fuerza como la del color, que ninguna partícula nuestra siente. *Gravitino*: el compañero del gravitón; su masa mide cuánto se rompe la supersimetría. *x*: la inversa de la intensidad, 1/α, cerca de 25. *Valor*: campo neutro encendido en el vacío.

**Qué hace una fuerza oculta.**

1. A la distancia de la cuerda es débil. Al alejarse crece, como el color.
2. A cierta energía se hace fuerte. Esa energía es Λ = M × e^(−2πx ÷ b). Aquí M es la escala de la cuerda y b cuenta cuánto crece la fuerza: b = 18 para la de M56 con su materia pesada. Con x = 25 sale e^(−8,7) = 0,00016.
3. Al hacerse fuerte deja una energía en el vacío. Si x sube, Λ baja y esa energía también baja.
4. Todo rueda hacia donde hay menos energía. Aquí es x cada vez mayor: fuerzas cada vez más débiles, hasta apagarse. **Con una sola fuerza no hay mundo que dure.**

**Qué harían dos.** Cada una empuja con su propio ritmo. Si sus efectos se restan, puede haber un sitio donde se igualan y x se queda quieto. Para eso, la que ganaría siempre tiene que estar muy rebajada por su propia materia.

**Qué tiene M56 en su punto de trabajo.**

1. Una sola fuerza oculta fuerte, SO(8), con poca materia: tres octetes.
2. ¿Una segunda? Había tres más, SU(3) y dos SU(2). **Ninguna puede quedar entera** con la paridad que protege al protón: las cargas de los valores no se pueden compensar. Tampoco un trozo SU(2) del SU(3).
3. Y si quedara, no bastaría: SO(8) tiene poca materia para dejarse frenar (R11987).

**¿Da la escala buena?** Queremos supercompañeras entre 10⁷ y 10⁹ GeV.

| x = 1/α | Gravitino, los tres octetes con masa | Gravitino, el tercero sin masa |
|---:|---|---|
| 17,5 | 5·10⁸ a 2·10¹⁰ GeV | 3·10⁷ a 10⁹ GeV |
| 20 | 3·10⁷ a 10⁹ | 8·10⁵ a 4·10⁷ |
| **25** | **8·10⁴ a 4·10⁶** | **9·10² a 5·10⁴** |

*A 25 se queda corta. Entre 17,5 y 20 encaja.* El número menor es el del dilatón rodando; el mayor, el que tendría si algo lo frenara. Son órdenes de magnitud.

**¿Y la energía cero?** No sale sola en ningún caso.

- *Rodando:* la energía es positiva y cae.
- *Frenado a mano con una constante:* es negativa, −3 × (gravitino × M_P)². Hay que añadir otra cosa que sume lo mismo.
- *Cuánto se ajusta:* para llegar a la energía medida del vacío, las dos partes deben coincidir en unas **100 cifras decimales**. Ese ajuste es el problema conocido de la energía del vacío. No es propio de M56, pero M56 no lo alivia.

**Lo nuevo y más fuerte.** Pongamos que alguien arregla la energía a mano. ¿Puede el dilatón cargar él solo con la rotura? **No.** El vacío no sería un valle, sino una cresta. Da igual qué fuerzas haya: depende solo de cómo se mide la distancia en el dilatón. Si carga una parte p de la rotura y otro campo simple el resto, el promedio de masa² es:

        masa² ÷ gravitino² = 2 − 6 p²

1. p = 1, todo el dilatón: 2 − 6 = **−4**. Se cae.
2. p = 0,7: 2 − 2,94 = **−0,94**. Se cae.
3. p = 0,577: **0**. Justo el límite.
4. p = 0,5: 2 − 1,5 = **+0,5**. Puede aguantar.

**El dilatón puede poner como mucho el 58 %. El 42 % restante tiene que venir de otro campo.** No conocemos en M56 ninguno que lo haga.

**Veredicto: necesita un ingrediente de fuera.** No es que M56 sea imposible. Lo excluido, con la métrica simple, es la frase «el dilatón solo».

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su paridad, sus 28 valores, qué x | **IMPUESTO** | – |
| Métrica más simple del dilatón | **IMPUESTO** | cierta a primer orden; correcciones no calculadas |
| El vacío dura y tiene energía casi cero | **OBSERVADO** | – |
| En ese punto solo una fuerza oculta se hace fuerte | **DEDUCIDO** | *numérico, cargas* |
| Ninguna segunda cabe con esa paridad | **DEDUCIDO** | *numérico, programa lineal* |
| La escala de las supercompañeras, dado x | **DEDUCIDO** | *heurístico, orden de magnitud* |
| El dilatón no puede poner más del 58 % | **DEDUCIDO** | *simbólico; resultado conocido en su forma general* |
| Qué pone el resto | **CAUSA DESCONOCIDA** | – |

**Qué añade a la ley 26 → 10 → 4.** La cuenta no cambia. La frase impuesta «espacio que dura» sigue impuesta, y ahora se sabe algo de lo que falta: el mismo paso que deja la gravedad deja el dilatón (R11989), y él solo no puede sostener el vacío. El 2 y el 3 no intervienen aquí.

## 2. La fuerza que queda (R12700, R12701)

- Quedan SO(8) y un U(1) (R12400). El U(1) no se hace fuerte. SO(8) tiene nivel 1 y tres octetes: b = 18 − 3 = 15; con los tres pesados, 18.
- **El octete 0 se une a los octetes 1 y 2** con un término de ocho valores: 27, 46, 103, 106, 110, 266, 267 o 268, 309. *Prueba exacta: no es cero.* Eso da masa a dos: de 10¹⁵ (x = 25) a 7·10¹⁵ GeV (x = 17,5).
- **El tercero** no tiene término hasta diez valores. Con once hay cuatro que las reglas de ceros permiten. Si no son cero, pesa 7·10¹³ GeV (x = 25) o 5·10¹⁴ (x = 17,5), unas 1 a 3 veces Λ. **No he podido decidir si son cero**: la prueba exacta pide de 29 a 50 millones de sumandos, por encima de mi límite. Por eso llevo los dos casos.

| Caso | Exponente C | Rebaja P, x = 17,5 | x = 25 |
|---|---:|---|---|
| Los tres con masa | 6 | 0,08 (0,05 a 0,13) | 0,03 (0,02 a 0,06) |
| El tercero sin masa, su valor puesto en 1 | 5 | 0,17 (0,08 a 0,24) | 0,09 (0,05 a 0,14) |

El condensado cae como P × e^(−2πx ÷ C). Coeficientes sorteados de tamaño 1, de 4 a 6 sorteos. En el segundo caso el octete sin masa tampoco está quieto: el condensado lo empuja hacia fuera.

## 3. ¿Una segunda fuerza? (R12702, R12703)

**Prueba.** Se exige que la fuerza quede entera, así que solo se encienden campos que no la sienten. Se busca si esos campos neutros pares pueden cumplir D = 0, es decir, compensar todas las cargas. Con la paridad del punto hay 74 componentes neutras pares.

| Fuerza entera | ¿D = 0 posible? | Con SO(8) a la vez |
|---|---|---|
| SO(8) | **sí** | – |
| SU(2) primera | no | no |
| SU(2) segunda | no | no |
| SU(3) | no (ya en R11981) | no |
| cualquiera de los tres SU(2) por raíces de SU(3) | no | no |

Los «no» valen para todos los juegos de valores con esa paridad, no solo para los vecinos del punto. No he mirado SU(2) diagonales. Aunque alguno existiera, R11987 pide que la materia de SO(8), que es 3, sea mayor que la diferencia de exponentes, 6 − C₁. Con cualquier SU(2) o SU(3) la diferencia es 3 o más. **No pasa.** Sin la paridad sí caben SO(8) y SU(3) juntos (R11981), pero el protón pierde su protección y la carrera sigue sin salir (3 contra 3).

**Repaso de lo guardado:** ya se había mirado en otras cuerdas, y en ninguna guardada salió un dilatón sujeto: R1477, R6397, R10300 a R10309.

## 4. La energía (R12704, R12705)

| Situación | Energía, en (gravitino × M_P)² | ¿Quieto? |
|---|---|---|
| SO(8) sola | de +1400 a +4100, según x y el caso | no, rueda |
| SO(8) y una constante en W puesta a mano | −3 | sí, con la supersimetría entera |
| Lo anterior y +3 puesto a mano | 0 | posible; se ajustan de 93 a 107 decimales |

- *Constante:* ningún juego guardado de M56 la da (R11992). En el punto de 28 valores no la he buscado.
- *¿Puede ayudar la energía D del U(1) anómalo?* Muy poco, por estimación: con ese bosón en 10¹⁷ GeV y gravitino de 10⁸, vale unas 10⁻¹⁵ de lo que falta. *Heurístico.*
- *¿Puede romper la supersimetría la materia oculta por sí sola?* El mecanismo de [hep-th/0602239](https://arxiv.org/abs/hep-th/0602239) (abierto solo el resumen) usa muchas parejas de materia ligera. Para SO(8) recuerdo más de 4 octetes; hay 3. *Sin comprobar en la fuente.*

## 5. Cuánto puede cargar el dilatón (R12706 a R12708)

**Cuenta.** K = −ln(S + S*) + |φ|², cualquier W(S, φ). Se pide energía cero y pendiente cero. El promedio de masa² en la dirección que rompe la supersimetría es 2 − 6 p², con p la parte de |F|² que lleva S. Comprobado con álgebra en seis valores de p, con dos W al azar para cada uno. Para p = 1 da el −4 de R11988.

- **Amplía R11988,** que solo tenía el dilatón. Aquí hay otro campo presente, y si F va solo por S sale −4 igual.
- El criterio general es conocido: [hep-th/0602246](https://arxiv.org/abs/hep-th/0602246) y [arXiv:0804.1073](https://arxiv.org/abs/0804.1073), abiertos solo los resúmenes. No reclamo novedad.
- Es condición **necesaria**. Con p menor que 0,577 aún hay que encontrar el W.
- *Escapes:* que el otro campo tenga una métrica de curvatura negativa, o que la del dilatón cambie mucho: su curvatura tendría que bajar de 2 a menos de 2/3, tres veces. Con correcciones no perturbativas se ha propuesto ([hep-th/9605170](https://arxiv.org/abs/hep-th/9605170), resumen). En M56 no están calculadas.

**Qué le pasa a `core-push`.** Allí el par 289 + 297 era empujado hacia dentro si mandaba el dilatón. Con dilatón y tamaños de planos, y métrica logarítmica en cada uno, la condición es: la suma de los cuadrados de las cuatro partes, menor que 1/3.

| Reparto de `core-push` | ¿Permitido? | Masa² del par en el punto de trabajo |
|---|---|---|
| Dilatón solo | **no** (1) | +0,71, sin valor |
| Dilatón y plano de 1/3 | **no** (nunca baja de 1/2) | – |
| Dilatón y los dos planos de 1/6 iguales | **no** (como poco, 1/3 justo) | – |
| Dilatón y los tres planos iguales | sí, si los planos ponen entre 1/2 y 1 | de +0,36 a 0: **hacia dentro** |
| Caso extremo permitido | en el borde | −0,21: hacia fuera |
| Dilatón y un campo con métrica simple | sí, dilatón por debajo de 0,58 | *no decidido: depende de cómo se acople al par* |

El signo favorable **sobrevive en el reparto parejo**, pero no en todos. M56 no tiene esos tamaños como campos neutros; es un modelo de masas.

## 6. M60, con lo guardado (R12709)

En su punto A queda un solo SU(2) oculto (C = 2), que se hace fuerte mucho más tarde. Con x = 12 da un gravitino de 10 a 800 GeV, y su punto pide 10¹¹. **Le faltan ocho órdenes de magnitud o más, y también se escapa.** M60 necesita el ingrediente de fuera todavía más. *Heurístico; nivel 1 y materia oculta pesada, supuestos.*

## 7. Correcciones y límites

- **A `core-push`:** la hipótesis «solo el dilatón, energía cero» no es solo «no hallada»: con la métrica simple está excluida. R12505 sigue siendo una cuenta correcta de una situación que no puede darse así.
- **Al encargo:** con x = 25 la escala no cae en 10⁷ a 10⁹ GeV; hace falta x entre 17,5 y 20.
- **A `core-hidden56`:** su «rebaja típica 0,004» no vale en el punto de 28 valores: aquí es 0,03 a 0,08.
- El punto ya falla en las tres fuerzas (R12407). No he buscado si algún x de esta tabla lo arregla.
- Λ y el gravitino llevan factores de orden uno, y no hay umbrales de la cuerda.
- No he calculado si los 28 valores aguantan quietos frente al empuje del condensado: hay 15 direcciones libres.
- La cuenta de D = 0 usa todas las cargas que conmutan y es de coma flotante, no racional exacta.

**Ejecutado:** `octets`, `high`, `third`, `exact`, `second`, `scale` y `share` de `core_hidden.py`, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12700 | At the 28-value point of M56 the only hidden force that grows strong is SO(8) with three octets; an eight-value term, exactly nonzero, gives mass to two of them | numerical |
| R12701 | The third octet has no term up to ten values and four terms with eleven values allowed by the known rules of zeros; whether they vanish is not decided | numerical, open |
| R12702 | With the matter parity of that point no set of even neutral values has D = 0 with either hidden SU(2), the SU(3) or a root SU(2) of it whole | numerical, linear programme on the charges |
| R12703 | Hence no race of two hidden forces in M56 with that parity; diagonal SU(2)s are not searched, but R11987 already excludes them against SO(8) | verdict, uses R11987 |
| R12704 | At that point SO(8) gives a gravitino of 8e4 to 4e6 GeV at 1/alpha = 25 (9e2 to 5e4 if the third octet is massless) and reaches 1e7 to 1e9 GeV only near 1/alpha 17.5 to 20 | heuristic |
| R12705 | Neither one condensate nor one with a constant has zero energy: positive and running, or -3 (gravitino M_P)^2; a term added by hand must match about 100 decimals | symbolic + heuristic |
| R12706 | With K = -ln(S + S*) + abs(phi)^2 and any W, at V = V' = 0 the mean mass squared along the breaking direction is 2 - 6 p^2 gravitino masses squared, p the share of the dilaton: p below 0.577 is necessary | symbolic; known criterion |
| R12707 | 'Only the dilaton breaks supersymmetry at zero energy', the hypothesis of R12500 to R12508, is excluded with the leading metric for any W and any hidden force | symbolic |
| R12708 | With the leading metrics of dilaton and three planes the shares must have a sum of squares below 1/3; with equal planes the pair 289, 297 is still pulled inwards (0 to +0.36), but other allowed shares push it outwards (to -0.21) | symbolic + numerical B, conditional |
| R12709 | The one hidden SU(2) left in M60 gives a gravitino of 1e1 to 8e2 GeV at 1/alpha = 12, against 1e11 GeV asked there | heuristic |

R12710 a R12719 quedan libres.

**Mapa.** M56: **candidato**, sin cambio; nota: sus fuerzas ocultas no sujetan el dilatón, falta un ingrediente de fuera. M60: **abierto**, misma nota.

## 9. Siguiente paso

Una pregunta corta: ¿puede uno de los campos neutros de M56, encendido o en una de las 15 direcciones libres, poner el 42 % que falta? A mano: tomar los 39 términos de W hasta seis campos de `core_point56.json`, ver cuál no puede cumplir F = 0 y si su tamaño puede ser gravitino × M_P. Si ninguno puede, el ingrediente no está en M56 a cuerda débil hasta ese orden, y así se escribe en la frase (c) de la ley.

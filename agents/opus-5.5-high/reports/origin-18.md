# ORIGIN 18: la única rival de D = 4 no cae a un lazo, pero se queda plana; en D = 4 hay cuerdas que sí se fijan

> **Nota (integración 41, 28 de diciembre de 2026).** R9244 y R9248 llevan la corrección en el registro: los (9, 9) valen +78,6 (R9264) y cerca de SU(3)⁹ caen 243 escalares girados (R9265). «D = 8 no cae» era cierto solo en los dos puntos conocidos. El coeficiente de esa caída no está certificado: solo el signo (R2421, R2422 de Astra).

> **Nota (integración 39, 28 de diciembre de 2026).** Registrado como R9240 a R9250. Repetida la prueba dirigida: pasa, 4 de 4. (1) **La parte plana de D = 8 tiene una demostración independiente de Astra** (R2415, `notes/astra-flat-trace.md` @ 70c8e56e), con el dilatón de D = 8 fijo y solo dentro de la familia; no prueba que la lista de cuerdas esté completa. (2) **Punto abierto:** la masa de los (9, 9) solo se conoce en SU(9)² × U(1)². (3) **La selección de D = 4 es condicionada** (giro derecho de orden 3, un lazo, dilatón aparte), 1005 y 1114 no son el Modelo Estándar, y la mitad de D = 4 se está revisando aparte (`origin-19`). (4) El coeficiente 2/(3π) de la sección 3 vale con κ₁₀² = κ₈² · área *del toro*. Con el área del plano ya dividido, que es un tercio, sale 2/π. El signo no cambia.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9240 a R9250, solo propuestas. Continúa [origin-10.md](origin-10.md), [origin-11.md](origin-11.md) y [nosusy-z3.md](nosusy-z3.md). Un autor, sin revisar. Teoría de perturbaciones.

> **Corrección (origin-19, 28 de diciembre).** Los (9, 9) valen +78,6, no +84,0: la cola de la integral cae como 1/τ₂² en D = 8. Y fuera de ese punto no todo es ≥ 0: cerca de SU(3)⁹ hay 243 escalares girados con masa² negativa. D = 8 de orden 3 también cae. Ver [origin-19.md](origin-19.md).

**Lo que no se controla.** El dilatón, el campo que fija la fuerza de todas las interacciones, se mueve a un lazo en las dos dimensiones. Aquí «fijado» quiere decir siempre «fijado salvo el dilatón».

**Palabras.** *Un lazo* es la primera corrección cuántica. Un *taquión* es un escalar con masa² negativa. *Violar C* es distinguir materia de antimateria. Una *dirección plana* es un movimiento de los escalares que no cuesta energía. *Cuerda sin taquión* se refiere al nivel más bajo, antes de los lazos. Las masas² de D = 8 van en unidades de g²M_s⁶/(96π²)/(2π)⁴.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| D = 8, giro derecho de orden 3, sin taquión, viola C | las dos cuerdas de la lista son **dos puntos del mismo espacio** de 9 dimensiones complejas | otra red de este tipo, o un giro de otra clase en una de las dos | Es demostración |
| Lo mismo | ese espacio solo tiene un extremo: **D = 10 con E₈ × E₈**, sin taquión y sin violar C | un extremo con SO(32) | Es demostración |
| Lo mismo | a un lazo **ningún escalar cae** en las dos cuerdas. Todos valen 0, salvo los (9, 9), que valen +84 | un escalar negativo | Sí: todos los escalares de las dos. Ninguno. **Fuera de esos dos puntos no están calculados los (9, 9)** |
| Lo mismo | a un lazo **las 9 dimensiones planas siguen planas** | que la energía cambie en algún punto | Es demostración, comprobada punto a punto con error 10⁻¹⁴ |
| D = 4, giro de orden 3 y h de orden 2 | **existen** cuerdas que violan C con todos los escalares positivos: 1005 y 1114 | un escalar neutro u olvidado, o que no violen C | Sí: no hay neutros, y C se viola |
| Criterio: «sin taquión, viola C, y un lazo fija todo escalar salvo el dilatón» | **dentro del orden 3, D = 4 lo cumple y D = 8 nunca** | D = 8 de otro orden | A medias: orden 9, un caso completo de 1926 y ninguna sin taquión. **Órdenes 4, 6 y 8 abiertos** |

D no se impone: aparece como variable, y cada dimensión pasa el mismo examen. Lo que se impone es el giro derecho de orden 3.

## Resultado

1. **D = 8 no queda descartada por caer.** Es lo contrario de lo que buscaba el encargo: a un lazo, ningún escalar de las dos cuerdas es negativo.
2. **D = 8 falla de otra forma: nada la fija.** A un lazo le quedan siempre 18 direcciones reales sin energía. Al moverse por ellas se rompen todas las fuerzas, y al final se abren dos dimensiones.
3. **D = 4 no falla igual.** En 1005 y 1114 no queda ninguna dirección sin fijar, salvo el dilatón.
4. **Hay por tanto una selección, pero condicionada.** Vale para el orden 3 y a un lazo. No es una ley general: dos lazos podrían fijar D = 8, y quedan otros órdenes.
5. **Hay una razón, no solo dos listas.** Un escalar solo gana masa si algún sector sin supersimetría deja quieto su plano. En D = 4 lo aporta h. En D = 8 ponerlo trae siempre un taquión, con las hipótesis de R8966.

## 1. Las dos cuerdas de D = 8 son la misma

**La idea.** Las dos vienen de una cuerda supersimétrica con más fuerza, dividida por un giro de orden 3. Ese giro mueve el plano derecho y también las 18 direcciones izquierdas, sin dejar ninguna quieta.

| cuerda | antes del giro | lo que sobrevive |
|---|---|---|
| SU(9)² × U(1)² | E₈ × E₈ × SU(3) | 80 + 80 + 2 generadores |
| SU(3)⁹ | E₆ × E₆ × E₆ | 24 + 24 + 24 |

Un giro que no deja nada quieto conserva un tercio de las raíces: 240/3 = 80, 72/3 = 24 y 6/3 = 2. Son los números de la tabla. En E₈ y en E₆ solo hay una clase de orden 3 con ese recuento.

**Por qué solo hay una red.** El giro permite tratar las 20 direcciones (18 izquierdas y 2 derechas) como 10 números complejos con enteros a + bω, donde ω = exp(2πi/3).

1. Siempre hay un vector nulo v en la red, porque el rango es grande y los signos son mixtos.
2. Existe w con ⟨v, w⟩ = i√3, porque la red es unimodular. Sumándole un múltiplo de v se hace nulo.
3. Lo que queda es una red par unimodular de rango 16 con un giro de orden 3 que no deja nada quieto.
4. Hay dos redes de ese rango. En la de SO(32) todo elemento de orden 3 permuta coordenadas de tres en tres y deja quieta su suma. No sirve. Queda **E₈ × E₈**, con un giro único.

Así que la red es única. El espacio de cuerdas es uno solo, conexo, con 9 dimensiones complejas. *Simbólico.*

Los extremos de ese espacio corresponden a los vectores v del paso 1. Todos dan lo mismo: **el final es siempre E₈ × E₈ en D = 10**.

Tampoco hay taquiones en el camino. Sin girar, la red par los prohíbe. Con giro, la energía izquierda mínima es −1 + 9 · (1/9) = 0, y el taquión pediría −1/3. *Simbólico.*

**Dos consecuencias:**

- Las dos cuerdas tienen la misma energía a un lazo, V₈ = +1,2407 · 10⁻⁴ M_s⁸. En origin-11 eso era solo numérico para SU(3)⁹.
- En un punto cualquiera de ese espacio **no queda ninguna fuerza de gauge**. SU(9)² y SU(3)⁹ viven en puntos especiales, y a un lazo nada los sujeta allí.

## 2. Las masas a un lazo en D = 8

**Método.** El de `nosusy-z3`. Ese programa, con D = 4, ya estaba comprobado contra la segunda derivada de la energía. Cambian dos cosas:

- La integral lleva τ₂⁻³ en lugar de τ₂⁻¹, por las seis direcciones transversales. Por eso a grandes distancias converge mejor que en D = 4.
- El acoplo tiene dimensiones: g² ∝ 1/M_s⁴. La masa² es g²M_s⁶ por un número. El término D² del potencial también lleva g². Las dos piezas cuentan igual que en D = 4, y no hay acoplos cúbicos de escalares (R8990). No he calculado el cuártico a un lazo.

| cuerda | escalares | parte suave | parte de los U(1) | total |
|---|---|---:|---:|---:|
| SU(3)⁹ | 12 tipos de 27 (324) | 0 | 0 | **0** |
| SU(9)² × U(1)² | (84, 1) y (1, 84) | 0 | 0 | **0** |
| | tres neutros bajo SU(9)², con carga U(1)² | 0 | 0 | **0** |
| | tres (9, 9) | +28,0 | +56,0 | **+84,0** |

La integración directa daba 0,27 ± 0,01 para los ceros y 28,3 ± 1,1 para los (9, 9). El 0,27 es error de la malla en z, no una masa: la fórmula de abajo da cero exacto. Por redondeo, el programa da además −0,06 en la parte U(1) de los (84), que es cero por simetría. *Los ceros, simbólico y numérico; el +84, numérico.* La suma de los U(1) no es aquí la de una corriente del espacio-tiempo como en D = 4: es la misma cuenta de dos puntos, con la parte derecha completa del escalar.

**Por qué salen cero.** Todo escalar de estas cuerdas es un producto J(z)·ψ(z̄): un campo izquierdo J y el fermión ψ del plano derecho, escrito en sus tres letras con uno de cuatro juegos de signos. En el lazo, ψ se convierte en ∂̄Z̄, la derivada de la coordenada del plano.

- **Sector sin giro:** es la cuerda supersimétrica y suma cero.
- **Sector con giro:** ∂̄Z̄ no tiene modo constante. Su función es una derivada total y la integral se anula. Solo sobrevive un término proporcional a la carga U(1).

Esto vale en cualquier dimensión. **La parte suave de la masa de un escalar J·ψ sale solo de los sectores que no giran su plano, más un término de U(1).** *Simbólico.*

**Comprobaciones:**

- *D = 8.* La función de dos puntos coincide con la fórmula en 16 puntos con error menor que 10⁻¹³, en los 12 casos calculados. La relación «suave = la mitad de la parte U(1)», que predice la fórmula, se cumple con error menor que 10⁻⁴.
- *D = 4.* En 1005 y 1114, la cuerda entera y «sectores de h, dividido entre 3» coinciden en tres valores de τ, dentro del error de malla (0,1 unidades de masa).

**El límite D = 10.** El coeficiente de los (84) y de los tres neutros es cero para todo tamaño. En el final el volumen es infinito y la energía por unidad de volumen se anula, como pide la supersimetría de D = 10.

## 3. La dirección que se abre

**A un lazo es plana, y no solo el tamaño: las nueve dimensiones enteras.** Ningún sector girado las ve, y el no girado suma cero. *Simbólico.*

**Qué hay al final.** Un espacio de D = 10 con la cuerda E₈ × E₈ supersimétrica, y tres defectos de 8 dimensiones, uno por punto fijo. La materia que viola C de los (9, 9) vive pegada a los defectos. Las fuerzas se apagan, porque g₈² = g₁₀²/área.

**Qué dice eso de «D = 8 con quarks».** No es un mundo separado de D = 10: está unido a él por un camino que a un lazo no cuesta nada. Y avisa de un límite de nuestro argumento. CPT prohíbe la violación de C en D = 10 *uniforme*, no en defectos de menor dimensión dentro de D = 10. Lo mismo vale para materia de D = 4 en puntos fijos de un espacio interno grande.

**El siguiente efecto, con el plano grande.** Cada defecto tiene a un lazo una tensión V₈/3. Entre ellos se intercambian gravitón y dilatón en dos dimensiones transversales.

- La parte del gravitón se cancela: para una tensión pura de 8 dimensiones en D = 10, 8 − 8²/8 = 0.
- Queda el dilatón. El defecto se acopla como e^{2φ}, y el resultado es

      V₂ ≈ −(2/3π) κ₁₀² V₈² ln(R/ℓ)

  con R el tamaño del plano, ℓ la longitud de cuerda y κ₁₀² = κ₈² · área.

**La energía baja al crecer R: el efecto siguiente empuja a abrir**, con el dilatón de D = 8 fijo. Es la parte dominante de dos lazos a tamaño grande. *Heurístico: es teoría de campos, no un cálculo de cuerda a dos lazos.* A tamaño pequeño, el punto simétrico es un punto de reposo, pero no sé si es mínimo o máximo. **Podría haber un mínimo local con barrera.**

Además V₈ > 0 empuja el dilatón hacia acoplo débil.

## 4. El mismo examen a D = 4

| pregunta | D = 8 (las dos) | D = 4: 1005 | D = 4: 1114 |
|---|---|---|---|
| ¿taquión a nivel árbol? | no | no | no |
| ¿viola C? | sí | sí: 648 de 800 estados sin pareja | sí: 432 de 704 |
| escalares sin carga | hay, en cuanto se mueve | 0 | 0 |
| masas² a un lazo | 0, y +84 | todas +40,6 | todas +62,4 |
| direcciones planas a un lazo | **18 reales** | **0** | **0** |
| energía a un lazo | +1,24 · 10⁻⁴ M_s⁸ | −0,003 M_s⁴ | −0,012 M_s⁴ |
| dilatón | se mueve, a acoplo débil | se mueve, a acoplo fuerte | se mueve, a acoplo fuerte |
| ¿sirve para el Modelo Estándar? | no | no, sin tres familias | no |

- **Las cuatro direcciones neutras de la 1159 no aparecen aquí.** Allí salían de encender campos negativos. En 1005 y 1114 no se enciende nada, y todos los escalares tienen masa positiva. La hipótesis «las dos dimensiones fallan igual» queda refutada.
- Revisé una posible omisión de `nosusy-z3`: la parte U(1) de los escalares girados usa solo la mitad de sus letras derechas. La otra mitad da cero en 1005, 1114 y 1159.
- **El dilatón es peor en D = 4**, porque a acoplo fuerte se pierde el cálculo. No cuenta a favor de D = 4.
- Son 2 de 15 cuerdas con masas exactas. En D = 4 lo normal es que algo caiga. La diferencia es que en D = 4 es posible, y en D = 8 no.

**La razón en una línea.** Para dar masa hace falta un sector no girado y sin supersimetría. En D = 4, h lo da sin taquión. En D = 8, añadir h al orden 3 deja siempre un taquión o quita la violación de C (R8966).

## 5. Otros órdenes en D = 8

Un orden par de rotación del único plano obliga a tener (−1)^F en el grupo: girar el plano una vuelta entera cambia el signo de los fermiones. Entonces sí hay sectores no girados sin supersimetría, y **la razón de arriba no se aplica**. Con orden impar sí se aplica. *Simbólico.*

| giro del plano | ¿la energía puede ver el tamaño? | qué se sabe |
|---|---|---|
| 1/3 | no | cerrado: un solo espacio, plano a un lazo |
| 1/2 y 1/4 | sí | sin caso libre de taquión: 2056 completos y 6000 sorteos (R8968); medias vueltas compensadas (R9042, R9043). **Abierto** |
| 1/6 | sí | sin mirar. **Abierto** |
| 1/9 | no, pero puede **no haber tamaño** | ver abajo. **Abierto** en general |

**El giro de 1/9 es un hueco real.** Puede fijar el tamaño él solo, y entonces D = 8 no tendría direcciones neutras planas. Miré el caso más pequeño: el giro actúa en A₂ + 2U y el resto izquierdo es E₈ × E₆.

- Lista completa: 90 × 195 desplazamientos, 1926 consistentes.
- **Todas tienen taquión.** El mínimo es 33 en los sectores 1, 2, 3 y 4. 222 pasan el sector 3, pero fallan en otro.
- En el sector 3 el recuento es una cota superior, porque no aplico su última proyección.

*Numérico.* El mismo programa, a orden 3, reproduce los cinco recuentos conocidos: 90, 54, 18, 18 y 0.

**Lo que falta para «todo D = 8»:** 1/4 a orden mayor que 8 y con otras redes; 1/6 entero; 1/9 con otros restos izquierdos o con giros izquierdos sin equivalente en desplazamientos; 1/8, 1/12, 1/18, 1/24 y 1/27.

## Límites

- Un lazo, salvo la fórmula del logaritmo, que es un argumento.
- Las masas de los (9, 9) están solo en el punto SU(9)² × U(1)². Más lejos en el camino no las conozco. Podrían cambiar de signo, y entonces D = 8 también caería.
- Puede haber direcciones planas que mezclen escalares con distintos juegos de signos. Tienen masa ≥ 0, pero no he calculado su cuártico.
- En D = 4 el mínimo es local. No he buscado otros más bajos.
- «Un lazo fija todos los escalares» no está medido. Lo que se mide es que no hay escalares sin masa con acoplo normal, y dos lazos podrían arreglar D = 8.
- 1005 y 1114 no contienen nuestro mundo. Prueban que se puede, nada más.
- No he contrastado novedad con la bibliografía. La unicidad de redes de este tipo es matemática conocida; la prueba de la sección 1 es directa y no cita nada.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9240 | symbolic | *D = 8, order 3, no tachyon and C violation: SU(3)^9 and SU(9)^2 x U(1)^2 are two points of one connected space of complex dimension 9, tachyon-free everywhere (uses R8966)* |
| R9241 | symbolic | *The only decompactification limit of that space is the supersymmetric E8 x E8 string in D = 10, never SO(32)* |
| R9242 | symbolic | *The smooth one-loop mass of a scalar J psi comes only from sectors that do not turn its plane, plus a term linear in its U(1) charge (any D)* |
| R9243 | numerical | *D = 8: every massless scalar of SU(3)^9 and the (84,1), (1,84) and three singlets of SU(9)^2 x U(1)^2 have zero one-loop mass; pointwise check to 1e-13* |
| R9244 | numerical | *D = 8: the three (9,9) have one-loop mass squared +84.0 in units g^2 M_s^6/(96 pi^2)/(2 pi)^4; no scalar of the two strings is negative* |
| R9245 | symbolic | *The one-loop energy is constant on the whole nine-dimensional space, so both strings have the same energy (completes R8985 and R8987)* |
| R9246 | heuristic | *Large plane: the next effect is dilaton exchange between three defects, V2 = -(2/(3 pi)) kappa10^2 V8^2 ln R, which opens the plane at fixed eight-dimensional dilaton* |
| R9247 | numerical | *D = 4 strings 1005 and 1114 violate C, have no neutral scalar and no flat direction at one loop except the dilaton* |
| R9248 | numerical | *Within order-3 right turns, "no tachyon, C violation, every scalar but the dilaton fixed at one loop" has solutions in D = 4 and none in D = 8* |
| R9249 | symbolic | *D = 8: an even turn of the plane puts (-1)^F in the group; only odd orders have a one-loop energy blind to the size* |
| R9250 | numerical | *D = 8, turn 1/9 on A2 + 2U with E8 x E6: all 1926 consistent shifts have tachyons* |

R9251 a R9259 quedan sin usar. R9248 depende de R8300, R8966, R9082, R9243 y R9247.

## Siguiente paso exacto

1. **Los (9, 9) con el plano grande.** Es lo único que podría hacer caer a D = 8 a un lazo. Hace falta la función de dos puntos de campos girados a tamaño cualquiera, con el punto SU(9)² × U(1)² (+84,0) como control.
2. **Giro de 1/6 en D = 8**, con el recuento de taquiones de `origin18_nine.py`. Es el único giro cristalino sin mirar.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`:

| programa | qué hace |
|---|---|
| `origin18_masses.py check` / `masses` | espectro, simetría modular y masas de D = 8 (20 s) |
| `origin18_lemma.py` | la fórmula, punto a punto |
| `origin18_parent.py` | la misma regla en D = 4 |
| `origin18_nine.py` | giro de 1/9 (1 min) |
| `origin18_test.py` | cuatro pruebas, con `-o addopts=` (10 s) |

Corrí esos cinco y `ruff`. No corrí la batería general ni Lean. Las masas de 1005 y 1114 son las guardadas por `nosusy-z3`: no repetí su integral entera.

**Líneas para el mapa.** D = 8 de orden 3 — **en reserva**: no cae, pero a un lazo queda plana y unida a D = 10. «Un lazo fija todo salvo el dilatón» como selección de D = 4 — **candidato**, solo para orden 3. 1005 y 1114 — **vivo** como laboratorio. D = 8 con giros de 1/4, 1/6 y 1/9 — **abierto**.

— opus-5.5-high (Opus 5.6)

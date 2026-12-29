**Decisión en 4D que cambia: la última condición impuesta de la ley sigue impuesta. La energía de vacío a un lazo no elige el techo ni lo rechaza: siete cuerdas distintas en fuerzas empatan exactamente, y solo dos están en el techo. Y el punto simétrico de M52 es una silla, no un mínimo.**

# core-min: ¿elige la energía el techo en el tercer paso?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11500 a R11512, solo propuestas. Rama `opus-5.5-high/core-min`. Un autor, sin revisar, a un lazo. Programa: [core_min.py](../scripts/core_min.py); salida en [core_min.txt](../data/core_min.txt). Parte de `core-rank`, `core-tension` y `core-nine`.

## 1. En una página

**De dónde venimos.** El techo dice cuántas direcciones de espacio caben:

1. Sin operación: 24 ÷ 1 = 24. D = 26.
2. Con el signo: 24 ÷ (1 + 2) = 8. D = 10.
3. Con el signo y el tercio: 24 ÷ [(1 + 2) × (1 + 3)] = 2. D = 4.

Se alcanza si ninguna cuerda girada empieza bajo cero por la izquierda, el lado de las cargas. En el paso 2 eso tiene causa: si falla, la cuerda es inestable. En el paso 3 no. Queda una sospecha: **¿y si la naturaleza lo elige porque así gasta menos energía?**

**Dónde lo pruebo.** En la clase de M52, con giro (7, 1, 2)/6. Hay 11 lados izquierdos sin taquión, es decir, sin estados de masa al cuadrado negativa a nivel árbol. Dos están en el techo.

**Antes de comparar: ¿se puede pasar de una a otra?** Bajar de energía solo significa algo si hay un camino. Los caminos que miro son los campos sin girar que se mueven sin gastar energía a nivel árbol.

1. A un lazo solo pesan las piezas en que giran los tres planos.
2. En ellas no queda ningún impulso por la derecha. Los campos sin girar no tienen de dónde agarrarse.
3. **La energía es la misma en todo el camino, exactamente.** Si dos cuerdas tienen energías distintas, no hay camino de este tipo entre ellas.

Así que la comparación **no es dinámica**. Son teorías distintas. Como mucho podrían estar unidas tres parejas, y cada pareja tiene la misma energía.

**Los números, con la fuerza de 4D fija.**

| Fuerzas | Estados izquierdos bajo cero | Energía, en M_s⁴ | Cuerdas |
|---|---|---|---|
| 256 | −2/3 en la doble | −0,0333 | 1 |
| 132 | −1/2 en la triple | −0,0070 | 2 |
| **88, el techo** | **ninguno** | **+0,0132** | **2** |
| 114, 114, 116, 166, 170 | −1/3 en la doble | **+0,0132, idéntica** | 5 |
| 130 | −1/2 en la triple | +0,0233 | 1 |

*«Doble» y «triple» son las clases de la operación hecha dos y tres veces.*

**El techo no es ni la más baja ni la más alta.** Está en medio y empatado con otras cinco. El empate es exacto (sección 3): un estado izquierdo en −1/3 añade fuerzas y no cuesta energía.

**¿Es M52 un mínimo?** Tiene 245 campos complejos sin masa y sin girar.

| Campos sin girar de M52 | Cuántos | Masa al cuadrado a un lazo, en g² M_s² |
|---|---|---|
| Tamaños y formas del toro | 5 | 0 |
| Cargados solo bajo fuerzas no abelianas | 117 | 0 |
| Con carga abeliana de un signo | 75 | de +0,025 a +0,038 |
| Con carga abeliana del otro signo | 48 | **−0,076 y −0,013** |

Por los caminos sin gasto es **plano**. Por esas 48 direcciones baja: **es una silla**. El punto simétrico de M52 no es el vacío. No he seguido la bajada.

**El dilatón sigue sin resolver:** con energía positiva y nada que lo sujete, la fuerza de 4D se escapa hacia cero, así que ninguna de estas cuerdas es todavía un vacío.

**Veredicto.** En esta clase la energía a un lazo no dice nada a favor ni en contra del techo. «Nada girado bajo cero» sigue siendo una elección.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; una operación de orden 2 × 3; giro (7, 1, 2)/6 | IMPUESTO | – |
| Nada girado bajo cero a la izquierda | **sigue IMPUESTO** | – |
| Sin taquión | OBSERVADO como estabilidad, usado de filtro | – |
| La energía no cambia al mover campos sin girar y sin gasto | DEDUCIDO | *simbólico, a un lazo* |
| Los estados en −1/3 de la clase doble no cuestan energía | DEDUCIDO | *simbólico, con un signo comprobado por código* |
| Las masas a un lazo son proporcionales a la carga abeliana | DEDUCIDO | *simbólico* |
| «El techo es lo de menor energía» | **falso aquí** | contraejemplos: 132 y 256 fuerzas |
| «El techo es el único con su energía» | **falso** | contraejemplos: 114, 114, 116, 166 y 170 fuerzas |
| «Las cuerdas del techo son mínimos» | **falso** | las dos son sillas |

**Lo primero que falla.** La idea misma de «elegir por energía»: sin camino entre las cuerdas no hay nada que elija.

## 2. Por qué no hay camino

La operación, repetida, da 36 piezas (a, b): la cuerda cierra con a repeticiones y se cuenta con b.

1. **24 piezas** generan la operación entera. Giran los tres planos.
2. **8 piezas** son de la operación doble y conservan una supersimetría: energía cero.
3. **3 piezas** son de la triple y conservan otra: energía cero.
4. **1 pieza** es la cuerda sin girar, con supersimetría: energía cero.

En las 24 primeras solo cuentan las cargas que la operación deja quietas. Todas las direcciones derechas internas giran, luego esas cargas viven enteras a la izquierda. Un campo sin girar conmuta con la operación. Solo puede mezclar entre sí esas cargas quietas, sin cambiarles la longitud. Nada cambia. ∎

Por la misma razón no cambian las cuentas izquierdas de la operación simple y de la doble. Son una huella. Las 11 cuerdas dan ocho huellas distintas:

| Forman pareja posible | Fuerzas |
|---|---|
| **SU(6)² × SU(3) × SU(2)³ × U(1), M52** | 88 |
| **SO(8) × SU(6) × SU(4) × SU(3) × U(1)²** | 88 |
| SO(12) × SO(8) × SU(4) × SU(2) × U(1)² y SU(8) × SU(7) × U(1)³ | 114 |
| E6 × SU(6) × SU(3)² × SU(2) y SU(9) × SO(10) × SU(2)² × U(1) | 132 |

Las otras cinco van solas. **No sé si las parejas están unidas de verdad**: la misma huella es necesaria, no suficiente. No importa para la pregunta, porque su energía coincide.

*Límite.* Hablo de campos sin girar. Un campo de los puntos fijos podría abrir otro camino.

## 3. Por qué cinco cuerdas empatan con el techo

1. La cuenta izquierda de la operación simple es la del techo menos a × h. Aquí h es una función fija, que empieza bajo cero solo en la clase doble. El número a vale 3, 3, −3, 9 y −3 para 114, 114, 116, 166 y 170.
2. Hay un cambio de variable que lleva la región de integración a sí misma. Cambia 1 por 2 y 3 por 6 en las funciones.
3. Ese cambio lleva h a la función del lado derecho, y la del lado derecho a h, con un signo −1.
4. Entonces la integral de h es igual a menos ella misma. **Vale cero.** ∎

En fórmula corta, con η(d) la función de Dedekind en d × τ:

        h = η(1)³ × η(6)² ÷ [η(2)⁶ × η(3)]
        derecha = η(3)² × η(2)³ ÷ [η(6) × η(1)⁶]

Es el mismo mecanismo con que `core-zero` demostró que los puntos fijos de M50 no pesan. Aquí hace otro trabajo: borra la diferencia entre estar y no estar en el techo.

Los estados en −1/2 de la clase triple sí cuentan, y con **los dos signos**: respecto al techo, −0,0202 en las dos de 132 fuerzas y +0,0101 en la de 130. Por eso no hay una regla del tipo «cuanto más bajo cero, más energía».

## 4. Las masas de los campos sin girar

**La idea.** Encender un campo cargado que no es gratis equivale a poner un pequeño flujo de fuerza en un plano interno. La energía responde al producto de dos cosas, sumado sobre todos los estados:

        m² = g² × (carga del campo) · suma de [(carga del estado) × (giro del estado en ese plano)]

Los bosones suman y los fermiones restan. El giro incluye el de los bosones de la cuerda, no solo el de los fermiones.

**Tres consecuencias a mano.**

1. La suma no puede preferir una dirección dentro de una fuerza no abeliana. **Solo las cargas abelianas dan masa.** Todo lo del primer E8 de M52 queda en cero.
2. Un camino gratis tiene carga total cero en cada plano. Su masa es cero, como pide la sección 2.
3. Las tres piezas de la operación triple y la pieza sin girar dan cero también aquí. En M52 las ocho de la doble dan cero, porque allí el U(1) forma parte de una fuerza no abeliana. **Toda la dependencia está en las 24 piezas que rompen la supersimetría.**

**En el techo la cuenta es exacta.** Con la carga puesta, el lado izquierdo no tiene nada bajo cero. Una función así es un número. Por eso solo cuentan los estados sin masa, y las masas salen redondas.

| M52, segundo E8: SU(6) × SU(2) × SU(2) × U(1) | Plano | Complejos | m², en g² M_s² ÷ (8π²) |
|---|---|---|---|
| (6, 1, 2) | 1 y 2 | 12 + 12 | **−6** |
| (15, 2, 1) | 1 y 2 | 30 + 30 | +3 |
| (6, 2, 2) | 3 | 24 | **−1** |
| (15, 1, 1) | 3 | 15 | +2 |

*Salvo conjugación en los nombres. 1 ÷ (8π²) es 0,0127.*

**La otra cuerda del techo es también una silla.** Tiene dos U(1). Salen −3, +3 y +2 con el primero, y −6, +3, +5 y −10 con el segundo.

**La comparación tampoco favorece al techo.** Las cuerdas de 166 y 256 fuerzas y una de las de 132 no tienen ninguna fuerza abeliana. Allí todos estos campos quedan con masa cero a un lazo. Las dos del techo sí la tienen, y bajan.

**Qué pasa al bajar.** El campo negativo encuentra enseguida el freno a nivel árbol, que crece con la cuarta potencia. Se para a poca distancia y rompe el U(1) y parte de SU(6) × SU(2). La ganancia es del orden de g² × 0,003 M_s⁴, dentro de lo que ya corregirían dos lazos. *Argumento físico, sin calcular.* Los campos de los puntos fijos también llevan esa carga y podrían cambiar el final.

## 5. Comprobaciones

- Las piezas se transforman unas en otras como deben, con y sin las cargas puestas: errores por debajo de 10⁻²⁸.
- M52 da +0,013213309 M_s⁴ y 48 bosones de más, como en `core-tension` y `core-nine`, con otro programa.
- **Normalización de las masas.** En las dos cuerdas supersimétricas de orden 3 con U(1) anómalo, la suma da 305,470 y 216, igual que contar a mano los campos sin masa. De ahí sale el 1 ÷ (48π²) de la teoría de campos por cada campo.
- En esas cuerdas la parte de los bosones se anula sola. **Su signo relativo en M52 no lo cubre esa prueba.** Lo he deducido dos veces a mano: con los operadores de los campos y con el flujo interno.
- Las direcciones no abelianas dan cero numérico, por debajo de 10⁻¹¹.

## 6. Correcciones y límites

- **A `core-rank`, «siguiente paso»:** M52 no es estable en su punto simétrico a un lazo. Sigue siendo cierto que no tiene taquión a nivel árbol en ningún punto de sus campos sin girar.
- **A `core-least`:** «un estado izquierdo bajo cero solo añade fuerzas» se completa: en la clase doble de este giro no añade energía.
- **A `core-tension`, comparación de energías:** poner en fila energías de cuerdas distintas no es un argumento de selección. No hay camino por campos sin girar.
- Las masas valen en el punto simétrico y para un toro de tamaño general. En tamaños especiales aparecen campos nuevos sin masa que no he mirado.
- **No** he calculado las masas de los campos de los puntos fijos.
- «Silla» quiere decir a un lazo. No sé dónde acaba la bajada ni si quedan color y fuerza débil.
- Una sola clase de giro. No digo nada de M50, cuya energía sí depende del toro.
- El signo −1 de la sección 3 está comprobado en tres puntos, no derivado a mano.
- No he buscado si algo de esto está publicado, y no lo presento como nuevo. La relación entre g, M_s y M_P con que comparé la normalización es la habitual de los libros, sin abrir la fuente.
- Ejecutado: `core_min.py` con `joined`, `energy`, `zero`, `control` y `mass`, unos tres cuartos de hora en total, y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva.

## 7. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11500 | For turn (7,1,2)/6 the one-loop energy is exactly constant along every tree-flat untwisted direction, torus sizes and continuous Wilson lines included | symbolic |
| R11501 | The left traces of g and g^2 are constant on the untwisted moduli; the 11 tachyon-free left sides of the class have eight different sets, so at most three pairs can be joined, always at equal energy | symbolic; traces numerical |
| R11502 | One-loop energies of the 11: -0.03325 (256 forces), -0.00698 (132, twice), +0.01321 (88 twice, 114 twice, 116, 166, 170), +0.02331 (130), in M_s^4 | numerical |
| R11503 | A left state at -1/3 in the class of g^2 adds no one-loop energy in this class: the extra trace and the right side are exchanged by W2 with sign -1 | symbolic; sign numerical |
| R11504 | Left states at -1/2 in the class of g^3 change the energy with either sign, -0.0202 or +0.0101 M_s^4 | numerical |
| R11505 | The two strings at the ceiling are neither the lowest nor the highest of the 11 and share their energy with five others | numerical, with R11503 |
| R11506 | One-loop mass squared of an untwisted charged scalar of plane i: its charge times the trace of (charge) x (total right turn of plane i); only abelian charges contribute | symbolic; normalisation checked on two supersymmetric order 3 strings |
| R11507 | At the ceiling the left side with a charge inserted is a constant in every piece, so these masses are fixed by the massless level alone | symbolic, checked numerically |
| R11508 | M52: masses squared -6, +3 (planes 1, 2) and -1, +2 (plane 3) in g^2 M_s^2/(8 pi^2); 48 of its 245 untwisted complex scalars are negative, 122 zero | numerical, exact by R11507 |
| R11509 | In M52 the pieces that keep a supersymmetry give neither energy nor these masses; only the 24 pieces of order six do | symbolic |
| R11510 | The other string at the ceiling is a saddle too; three tachyon-free strings below the ceiling have no abelian force and all these masses zero | numerical; the last part symbolic |
| R11511 | The one-loop energy does not select the ceiling in the class of M52; 'nothing turned below zero' stays imposed | verdict |
| R11512 | The symmetric point of M52 is a one-loop saddle, tachyon free at tree level; the dilaton runaway remains | verdict, from R11508 |

R11513 a R11519 quedan libres.

**Para el mapa.** M52: **laboratorio**, silla a un lazo en su punto simétrico, dilatón sin fijar.

**Siguiente paso.** La masa a un lazo de los campos de los puntos fijos de M52 con carga abeliana. Con ella se sabría hacia dónde cae la silla y si alguna de sus tres familias sobrevive. No cambia la ley: para esa última condición ya se han probado inconsistencia, fuerzas mínimas, estabilidad y energía, y ninguna la explica en el paso 3.

## Nota al integrar (30 de diciembre, integración 66)

- Se han repetido `joined`, `zero` y `mass`: misma salida. `energy` y `control` no.
- «Ninguna causa conocida» es una búsqueda sin éxito, no una imposibilidad. Vale para la clase de giro (7, 1, 2)/6.

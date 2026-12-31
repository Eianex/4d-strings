**Resultado: la condición 13 queda DEDUCIDA CON UNA HIPÓTESIS MÁS: que la relatividad, las antipartículas y las probabilidades de las condiciones 5, 6 y 9 valgan también con un lazo.** *Leídas solo a orden más bajo, no se deduce: hay un contraejemplo.*

- **Eslabón de la ley:** la condición 13 de core-law4, «las sumas de cargas con un lazo son cero». Solo trabaja al quitar D = 8. **Decisión en 4D que cambia:** esa frase técnica puede salir de la lista.
- **Impuesto:** lo que ya estaba, más leer 5, 6 y 9 también al orden siguiente.
- **Deducido:** las dos sumas que el paso del 8 necesita, y que solo un campo de dos índices las puede pagar.
- **Seguir o cerrar:** se cierra. Por filas, de 9 impuestas a **8**. *Por contenido no se ahorra nada:* se cambia una frase por otra más general y más fácil de creer.

# core-thirteen: ¿hay que imponer que las cuentas cierran?

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15520 a R15526, con las correcciones de [core-review22](core-review22.md). **La condición 13 se cambia, no se quita:** siguen siendo 12 condiciones, 9 impuestas (R15526 entra ya sustituido por R15587). El mundo de D = 8 cumple las condiciones, pero no el hecho F3 (R15585). La 5, la 6 y la 9 no se leen enteras a un lazo. Programa repetido, misma salida.

## Una página para el propietario

**La pregunta.** Para descartar un mundo de 8 dimensiones decimos: «las cuentas de cargas cierran». ¿Es una regla aparte, o sale de otras que ya teníamos?

**Respuesta.** *Sale de otras, si esas otras se toman en serio un paso más.*

**Paso 1. Qué es la cuenta.** Cinco partículas de fuerza chocan. Entre ellas da una vuelta un quark. Cada quark zurdo aporta un número, y cada antiquark zurdo lo resta en unas cuentas y no en otras.

**Paso 2. Qué pasa si no da cero.** Un gluón solo puede vibrar a lo ancho. Si la cuenta no da cero, el choque depende de cómo describas esa vibración. *Dos observadores calcularían probabilidades distintas.* Eso va contra la relatividad.

**Paso 3. Quién puede pagar.** Solo otra partícula sin masa que recoja la diferencia. En 8 dimensiones sobran

> 8 − 6 = **2** índices.

Es justo el campo de dos índices de la cuerda. Es uno, y no puede pagar dos cuentas distintas a la vez.

**Paso 4. La trampa.** La cuenta aparece *cuando algo da una vuelta*. Nuestras condiciones se leían sin vueltas. Así leídas, no bastan. He escrito un mundo de 8 dimensiones que las cumple todas sin vueltas:

> 1 pareja de quarks zurdos y 2 antiquarks zurdos: 1 × 2 − 2 = **0**. El color cuadra.

Tiene color, fuerza débil y gravedad, y todos sus quarks pueden pesar. *Pero falla en la primera vuelta:* deja 1/12 sin pagar.

**La frase nueva.** *La relatividad y las probabilidades valen también cuando algo da una vuelta.* En los choques que medimos, los cálculos con vueltas se usan a diario y funcionan.

**¿Es más corta la ley?** Una fila menos: 11 en vez de 12, y 8 impuestas en vez de 9. *Pero no es gratis:* tres frases dicen ahora un poco más.

**Lo que no dice.** No explica por qué hay 4 dimensiones.

**Confianza.** *La deducción, a mano. El mundo de ejemplo, por código exacto a partir de una cuerda ya calculada. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15520 a R15526, solo propuestas. Programa: [core_thirteen.py](../scripts/core_thirteen.py), menos de un segundo; salida: [core_thirteen.txt](../data/core_thirteen.txt). *Comprueba números, no los lemas.* No reclamo novedad en las secciones 2 y 4. «Q² = 0» (las reglas de superficie cierran) es otra frase y aquí no aparece.

**Notación.** C, W = color y débil; p₁ = curvatura; N = dobletes de quarks zurdos netos; b = tripletes menos antitripletes zurdos; B = campo de dos índices; k₃, k₂ = nivel del lado izquierdo menos el del derecho; α = número con que B paga tr C³.

## 1. Qué sumas necesita el paso del 8 (R15520)

De core-joints3 4.4, core-balance y core-review20:

| | Suma | Partículas que chocan | Lo que hay | Lo que paga B | ¿Hace falta? |
|---|---|---|---:|---:|---|
| S1 | tr C³ tr C² | 5 gluones | b/144 | k₃ α | sí, en la prueba principal |
| S2 | tr C³ tr W² | 3 gluones, 2 W | N/12 | k₂ α | **sí, siempre** |
| S3 | tr C³ p₁ | 3 gluones, 2 gravitones | −b/144 | −α en 24 + 12 | solo en la segunda prueba (R15382) |

Con b = 0 y k₃ ≠ 0, S1 da α = 0, y S2 pide N/12 = 0. *Contradicción.* tr C⁵ no es otra suma: en SU(3) es proporcional a S1. No se usan sumas de gravedad sola ni con hipercarga.

**Premisas de este paso:** color solo en el lado de 24 («4 > 3»), un solo B, F3 y F4. *La prueba principal no necesita curvatura.* Con 12 + 12 no se usa ninguna suma.

## 2. La deducción (R15522, R15523)

**Hipótesis H.** *Los choques de partículas sin masa son relativistas, tienen solo los polos de partículas reales y sus probabilidades suman uno, también con un lazo.* Son la 9, la 6 y la 5, leídas un orden más allá.

1. *Relatividad para un gluón.* Su vibración e es a lo ancho. Cambiar de observador la cambia en e → e + (número) × k. El resultado no puede cambiar (9).
2. *Los cortes no se pueden tocar.* Con probabilidades que suman uno, lo que tiene cortes sale de choques sin lazo, que ya cumplen 1. Solo queda libre una parte racional: términos de contacto y polos.
3. *Lo que falla.* Con un fermión de una mano dando la vuelta, el cambio e₁ → k₁ deja

       (traza simétrica de las cinco cargas) × F₂∧F₃∧F₄∧F₅

   No es cero con partículas reales: el programa pone cinco momentos sin masa, reales y a lo ancho, y da 4,3.
4. *Contacto solo, no.* Un término de contacto con traza simétrica se anula: cambia de signo al permutar dos gluones. Si la traza se parte en tr(2) × tr(3), existe uno, pero corrige las dos partes con signos opuestos (−3 y +2). La falta es igual en todas. *No puede con ambas.*
5. *Hace falta un polo.* Entre dos fuerzas y tres. Lo que viaja no tiene color ni débil. Con tr(3 fuerzas) ocupando seis índices, le quedan 8 − 6 = 2, antisimétricos. **Es B.** Un gravitón los tiene simétricos y un escalar no los tiene.
6. *El pago es un producto.* En S2 el único reparto es (W W) con (C C C), porque la traza de C W W es cero. Da k₂ α. En S1, k₃ α, con el mismo α. **Son las dos sumas de la sección 1.** ∎

**Qué usa de la lista:** 5, 6 y 9 con H; 7 y 8, porque B, gluones y W son sin masa y vibraciones de la misma cuerda; 3, porque sin paredes no hay otro sitio por donde se escape la carga; y F4.

**Qué no usa:** choques con la gravedad dando vueltas, ni la energía del vacío con un lazo.

### Para S3

El mismo razonamiento, con e₁ → k₁ en un gluón y dos gravitones fuera, da S3. *No he hecho a mano la parte de contacto ni la del cambio de un gravitón.* La doy como **heurística**. En la cuerda sí está demostrada (sección 4). Por eso la prueba principal debe seguir siendo «4 > 3».

## 3. Qué prueban de verdad los dos artículos

| | Abierto | Lo que prueba | Lo que no |
|---|---|---|---|
| [1307.4065](https://arxiv.org/abs/1307.4065), Huang y McGady | entero | D = 4: probabilidades y localidad obligan a d_abc = 0. D = 6: o la suma es cero, o se parte y aparece el campo de dos índices | no calcula D = 8; para D par general lo dice en una frase |
| [1402.7062](https://arxiv.org/abs/1402.7062), Chen, Huang y McGady | resumen, secciones 1, 4.3, 5 en parte, 6.3 y 7 | lo mismo con detalle en D = 6; y que B a orden árbol *solo* es consistente junto con el lazo. **En D = 8** da la falta, el intercambio de B y el término de contacto, y dice que juntos cuadran | en D = 8 no deduce la suma solo desde los cortes: lo deja como extensión. Con gravedad, solo cuatro gravitones en D = 6, mirados en un plano de 4 dimensiones. *Gluones con gravitones, no* |

*Los pasos 4 a 6 de arriba son míos, con las piezas de su sección 5.* Los signos −3 y +2 son suyos; no los he recalculado.

## 4. ¿Sale también de «es una cuerda con un lazo»? (R15524)

**Sí, y es literatura.** Lerche, Schellekens y Warner, [Lattices and strings](https://lerche.web.cern.ch/papers/latticesNstrings.pdf), sección 9, leída:

1. La cuenta de estados de una mano, con sus cargas y su curvatura, es una función del lazo que respeta sus dos maneras de cortarlo.
2. Cada suma sin pagar sería el término constante de una función modular de peso 2. *Ese término es siempre cero.*
3. Queda (tr F² − tr R²) × X (su 9.32). Y la cuerda da el término de pago con el coeficiente justo (9.35 a 9.42).

Vale en toda D par, con cualquier interior unitario y corrientes de peso 1, **solo para 24 + 12**. No pide supersimetría en el espacio. [2103.12211](https://arxiv.org/abs/2103.12211) y [2108.13542](https://arxiv.org/abs/2108.13542) (introducciones leídas) lo citan así para interiores arbitrarios. Incluye la curvatura.

**Lo que pide no está en la lista:** que *el lazo de la cuerda esté completo,* es decir, que dé lo mismo cortarlo de una manera o de otra. La sección 5 enseña que las demás condiciones no lo dan.

| Frase que sustituye a la 13 | A favor | En contra |
|---|---|---|
| **H:** relatividad y probabilidades también con un lazo | no añade tema nuevo; a baja energía se comprueba a diario; vale para cualquier mundo | S3, heurística |
| **Lazo completo** | da S1, S2 y S3 de golpe, exactas | frase nueva sobre la superficie, que nadie ve; solo 24 + 12 |

**H es más barata.** *Sospecho que son la misma:* para un observador rápido, qué cortes del lazo suma depende de cómo vuela, y pedir que no dependa es pedir el lazo completo. **Conjetura; no la uso.**

## 5. Prueba hostil: un mundo que cumple todo menos la 13 (R15521)

**Construcción.** Parto de la cuerda SU(9)² × U(1)² de D = 8 (R8224, arXiv:2406.00185): 24 + 12, sin taquión, con (84,1) + (1,84) + 3 (9,9) zurdos. Elijo dos giros genéricos α, β dentro del primer SU(9), con estos valores en sus nueve índices:

    c c c     w w     a          b b        s
    α         β       −α − β     −2α        2α − β        (suma: 0)

**Me quedo solo con los estados que no cambian, y no añado nada.** Hago lo mismo en el segundo SU(9).

| Queda | Contenido |
|---|---|
| fuerzas del primer lado | SU(3) × SU(2)_w × SU(2)_b × U(1)⁴ |
| fermiones zurdos | c w a = **(3,2,1)**; c c b = **(3̄,1,2)**; w b s = (1,2,2) |
| masa de los quarks | (c w a)(c c b)(w b s) usa los nueve índices una vez: *permitida,* con un escalar w b s |

**Por qué cumple la lista sin lazos.** Unir dos estados que no cambian da otro que no cambia. Luego los choques sin lazo son los de la cuerda buena, y solo pasan por estados que quedan.

| Condición | ¿La cumple? |
|---|---|
| 1, 3, 4, 7, 11, 12 | sí: X, ψ, el gravitón y el punto de unión no se tocan |
| 2, 8 | sí: gluones y W quedan |
| 5 | sí: es un trozo de un espacio de normas positivas |
| 6 | sí: si un estado no cambia, su antipartícula tampoco |
| 9 | sí, *sin lazos* |
| F1 a F4 | sí: un quark zurdo siente la W y ningún antiquark zurdo; b = 2 − 2 = 0; solo 3 y 3̄. *Que la masa sea pequeña y no cero, permitido por las cargas, no calculado* |
| **13** | **no** |

La suma entera, sin U(1), es tr C³ (tr W² − tr W_b²)/12. S1 pide α = 0 y S2 pide α = 1/12. *Imposible.*

**Consecuencias.**

1. *A orden más bajo, la 13 no se deduce.* Sin ella, D = 8 vuelve, y no solo «sobre el papel»: hay un ejemplo.
2. *Con H, el ejemplo cae* por la sección 2. También por la 4: le faltan las cuerdas que cierran salvo un giro.
3. **No he sabido escribir un mundo que cumpla H y deje una suma sin pagar.** Las salidas que he mirado:

| Salida | Por qué no |
|---|---|
| otro campo que pague | paso 5: solo dos índices; y en 24 + 12 hay uno (R15203) |
| un escalar que absorba el cambio | da masa al gluón o a la W; o pide una carga suelta (R13006) |
| fermiones pesados que cuadren | si pesan por romper la débil, son ligeros frente a la cuerda (F4) y ya están en la cuenta |
| que la carga se vaya a otra dimensión | condición 3: sin paredes |

*La prueba no es un caso raro:* cualquier cuerda recortada así vale sin lazos.

## 6. ¿A qué orden se lee cada condición? (R15525)

> **La 2 dice cómo se calcula: una serie en un número pequeño. Las condiciones 1, 3, 4, 7, 8, 11 y 12, y los topes 24 y 12, se leen en el primer término. La 5, la 6 y la 9 hablan del mundo, y se leen también en el segundo.**

- *Por qué es natural.* Si algo es exacto para todo valor pequeño del número, vale término a término. A orden más bajo ese número es libre.
- *Por qué no se contradice con «espacio plano».* Sin supersimetría, el lazo da una energía del vacío y el espacio plano deja de ser solución exacta. *Las sumas no la notan:* son números puros que multiplican un término con mano, y no dependen de esa energía. **A mano.**
- *Qué no se pide:* que la energía del vacío sea cero, ni que el campo que fija la fuerza esté quieto.
- *Efecto en el resto.* Ninguno: las partes que usaban 5, 6 y 9 sin lazo siguen igual.

*core-exists no estaba en el servidor al cerrar (31 de diciembre). Debe leer la lista con esta frase.*

## 7. Texto para core-law4 (no editado)

**Quitar la fila 13 y poner debajo de la tabla:**

> **Condición 13, fuera de la lista.** *Deducido, antes impuesto (R15522):* las sumas de cargas con un lazo se pagan. Si no, el choque de cinco partículas de fuerza dependería de quién lo mira. Pide leer la 5, la 6 y la 9 también con un lazo. *Sin lazos no sale: hay un contraejemplo (R15521).* Solo se usa en D = 8.

**Fila 2:** «interactúa poco | *se calcula como una serie en un número pequeño;* orden más bajo, también por dentro, *salvo donde se diga*».

**Fila 5, añadir:** «*y las probabilidades de un choque suman uno, también con un lazo*».

**Fila 6, añadir:** «*también con un lazo: los únicos polos son partículas*».

**Fila 9, añadir:** «*también con un lazo, para las partículas sin masa*».

**Tabla 1.3:** la fila «13, F3 o F4» pasa a «**5, 6 o 9 con un lazo**, F3 o F4: 4 y 8». **Sección 7, fila 13:** quitar; en la 9, añadir «un mundo relativista con cargas que no se pagan». **Sección 9:** «Todo a orden más bajo, salvo las sumas de D = 8, que usan 5, 6 y 9 con un lazo».

**En la segunda prueba de 24 + 12 (curvatura):** añadir «*la suma con curvatura se toma de la literatura, con el lazo de la cuerda completo*».

### Recuento

| | Hoy | Nuevo |
|---|---:|---:|
| Condiciones | 12 | **11** |
| Impuestas | 9 | **8** |
| Extrapoladas | 3 | 3 |

**Hay que decirlo con esto al lado:** *la 5, la 6 y la 9 piden más que antes.* H es más fuerte que la 13, no más débil. Contado por trozos, sale uno y entra uno. Lo que mejora es la clase de frase: una regla técnica por la misma relatividad que ya se usaba.

## 8. Límites

1. La deducción es a mano. Pasos sin segundo lector: el 4 (contacto) y el 5 (quién viaja).
2. S3 sin cuerda, heurística.
3. F4 se usa como límite: W y quarks mucho más ligeros que la cuerda. No doy el margen.
4. El mundo de la sección 5 toma de registros anteriores el contenido y los escalares 84. No he calculado el acoplo de masa ni el potencial. *Fuera quedan U(1) y un sector oculto que no he estudiado.*
5. El original de Schellekens y Warner no lo he abierto: solo su resumen largo de 1989, y en texto extraído de un PDF, con fórmulas borrosas.
6. Un lazo. Con más lazos no digo nada.
7. **Ejecutado:** `core_thirteen.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15520 | The main removal of D = 8 needs exactly two one-loop sums, tr C^3 tr C^2 and tr C^3 tr W^2, both without curvature; tr C^3 p1 enters only the second proof for 24 + 12 | symbolic, by reading R14706, R15382 and R15400 |
| R15521 | COUNTEREXAMPLE: the states of the D = 8 string SU(9)^2 neutral under two generic turns, with nothing added, meet every condition of the draft law without loops, with (3,2,1) + (3bar,1,2) + (1,2,2) left-handed and balanced colour, and leave tr C^3 tr W^2 / 12 unpaid; so condition 13 does not follow at lowest order | symbolic by code for content and sums, given R8224; closure by hand |
| R15522 | If collisions of massless particles are relativistic, have only particle poles and conserve probability also at one loop, the two sums of R15520 must be paid; condition 13 is then a consequence of conditions 5, 6 and 9 | symbolic, by hand; D = 4 and 6 in arXiv:1307.4065 |
| R15523 | In D = 8 only a neutral massless two-index field can pay them: contact terms correct the two trace factors with opposite signs, and the pole between two and three gauge fields leaves 8 - 6 = 2 antisymmetric indices | symbolic, by hand; pieces from arXiv:1402.7062 |
| R15524 | For sides 24 + 12 in any even D the sums, curvature included, also follow from a complete string loop, without spacetime supersymmetry; that completeness is not in the list and does not follow from it | literature (Lerche, Schellekens, Warner, Lattices and strings, section 9), with R15521 |
| R15525 | Order of reading: conditions 1, 3, 4, 7, 8, 11 and 12 at lowest order, 5, 6 and 9 also at one loop; the vacuum energy does not enter the sums | heuristic |
| R15526 | VERDICT: condition 13 is deduced with one more hypothesis; the draft has 11 conditions, 8 imposed and 3 extrapolated, but 5, 6 and 9 ask for more, so nothing is gained in content | heuristic; symbolic pieces |

**Dependencias:** R15520 de R14706, R15382 y R15400; R15521 de R8224 y R15400; R15522 de R15520 y R15523; R15523 de R15203 y R13006; R15524 de R15521; R15526 de R15521, R15522 y R15525. Libres: R15527 a R15539.

**Notas para otros:** R15200, «twelve conditions (nine imposed)» → «eleven (eight imposed), with 5, 6 and 9 also at one loop». R15382, «its curvature sum rests on R15524». El límite 6 de core-measured queda contestado.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 10. Siguiente paso

Que otro modelo ataque los pasos 4 y 5 de la sección 2. *Nada más en D = 8.*

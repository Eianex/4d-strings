**Decisión en 4D que cambia: M56 no puede tener, con sus propios grupos ocultos, un mundo en reposo con la intensidad de las fuerzas fijada. Comparte la huida de las demás cuerdas. En cambio sí da la escala de la supersimetría en cuanto se conoce esa intensidad: de 10⁷ a 4·10⁸ GeV, no 10¹⁰.**

> **Nota del 30 de diciembre de 2026, integración 70.** **«Las fuerzas se juntan en 10 de los 12 juegos» no se sostiene** (R11993, sustituido por R11808). Usaba las masas de `core-forces`, con un tope para las parejas sin ningún término. Con las masas de verdad no pasa ninguno: el error es 6,5 o más (`core-m56`). El «0 de 12» con gauginos a m_S/100 usaba las mismas masas y no se ha rehecho (R11994, sustituido también). La relación entre la intensidad y la masa del gravitino (R11985) no cambia. El juego nuevo de 27 valores sí pasa, con 1/α = 17,5 a 10⁸ GeV.

# core-hidden56: qué fija la intensidad de todas las fuerzas en M56

> **Nota del 30 de diciembre de 2026, integración 76.** R11988 se amplía con un segundo campo: 2 − 6p² (R12706). La rebaja típica 0,004 no vale en el punto de 28 valores: allí es de 0,03 a 0,08 (`core-hidden`).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-65. IDs R11980 a R11996, solo propuestas. Rama `opus-5.5-high/core-hidden56`. Un autor, sin revisar. Programa: [core_hidden56.py](../scripts/core_hidden56.py). Salida: [core_hidden56.txt](../data/core_hidden56.txt).

**Palabras.** x: inversa de la intensidad común de las fuerzas en la escala de la cuerda, x = 1/α. Dilatón: el campo cuyo valor es x. W: la función de los campos que da masas y acoplos con supersimetría. Condensado: energía que aparece cuando una fuerza oculta se hace fuerte y ata sus partículas. Gravitino: compañero del gravitón; su masa mide cuánto se rompe la supersimetría. m_S: masa de los compañeros escalares. M_s: escala de la cuerda. C: número propio de cada grupo (N en SU(N), 6 en SO(8)). Valor: campo neutro encendido en el vacío.

## 1. En una página

**Qué número queda libre después del paso 3, y por qué.**

1. Una partícula sin masa junta una vibración de la izquierda y otra de la derecha.
2. El paso 3 deja quietas dos direcciones. A la derecha sobreviven 2 vibraciones; a la izquierda, 24, de las que 2 son espacio.
3. Las cuatro combinaciones «espacio × espacio», 2 × 2 = 4, son: el gravitón con sus dos giros, y dos campos sin espín. Uno de esos dos es el dilatón, el otro es su compañero, el axión.
4. La operación no toca las direcciones quietas. Por eso no puede quitar el dilatón y dejar el gravitón. **El mismo paso que conserva la gravedad deja libre la intensidad de las fuerzas.**

En M56 las seis direcciones giradas no tienen tamaño que elegir. El dilatón es el único número universal que queda. La ley 26 → 10 → 4 no lo fija: vale para cualquier intensidad. Si algo lo fija, tiene que ser una fuerza oculta.

**Qué puede hacer M56 con él.**

1. *Un grupo.* M56 tiene ocultos SO(8), SU(3) y dos SU(2). Con las paridades que protegen el protón, SU(3) no puede quedar entero. Solo SO(8) condensa.
2. *Siempre condensa algo.* La única materia de SO(8) son tres octetes. Encenderlos lo rompe como mucho hasta SO(5), que también se hace fuerte. **En M56 el dilatón siempre siente un empuje.**
3. *Hacia dónde.* Un solo condensado cae como e^(−2πx/6). La energía baja al crecer x: las fuerzas se apagan. No hay reposo.
4. *Dos condensados.* Podrían frenarse, pero SO(8) gana siempre a los demás. Haría falta que su materia lo rebajara e^(−πx/3) veces. Para eso los octetes tendrían que valer lo mismo que la escala de la cuerda. Ahí SO(8) ya se ha roto a SO(5), con el mismo exponente que SU(3), y tampoco hay freno.
5. *Una constante añadida a mano.* Frena, pero con energía negativa. En los 12 juegos de valores guardados no aparece ninguna que sirva.
6. *Energía cero o positiva.* Imposible si solo se mueve el dilatón, sea cual sea W (§5).

**La escala que sale.** Si se da x, SO(8) da el gravitino sin más elección que factores de orden uno.

| x = 1/α | Gravitino, octetes con masa M_s | Con las masas de octete de los 12 juegos |
|---|---|---|
| 20 | 5·10⁸ a 2·10¹⁰ GeV | 2·10⁶ a 8·10⁷ |
| 25 | 2·10⁶ a 10⁸ | 9·10³ a 5·10⁵ |
| 30 | 10⁴ a 7·10⁵ | menos de 3·10³ |

El número menor es el valor instantáneo durante la huida; el mayor, el del mínimo con constante. La tercera columna usa la rebaja típica, 0,004.

**Un encuentro que no se había pedido.** En los 12 juegos las masas ya estaban calculadas. He puesto m_S igual al gravitino de su SO(8), en vez de elegirla. Con gauginos a 3 TeV las fuerzas se juntan (error menor que 0,5) en 10 de los 12 con constante. Sale x entre 17,5 y 18,5 y m_S de 8·10⁷ a 4·10⁸ GeV. *Es una condición necesaria y generosa, no una predicción:* los 3 TeV están elegidos, x no está fijado y la constante no existe.

**Lo primero que falla.** Nada para el dilatón. Después, los gauginos: con el tamaño que cabría esperar, una centésima de m_S, y con el mínimo, fallan los 12.

## 2. La materia oculta (R11980, R11981)

Todos los grupos tienen nivel 1. T cuenta la materia: una pareja 3 + 3̄, dos dobletes o un octete valen 1. b = 3C − T; positivo quiere decir que la fuerza crece a baja energía.

| Grupo | C | T | b con todo sin masa | Materia |
|---|---:|---:|---:|---|
| SO(8) | 6 | 3 | **+15** | tres octetes de la misma clase, sin ninguna carga nuestra: uno sin girar y dos en g² |
| SU(3) | 3 | 11 | −2 | 11 tripletes y 11 antitripletes; 2 + 2 llevan carga eléctrica ±1/2 |
| SU(2) | 2 | 14 | −8 | 28 dobletes; varios llevan fuerza débil o hipercarga |
| SU(2)′ | 2 | 14 | −8 | 28 dobletes; igual |

**Control.** La anomalía de cada grupo oculto, del color y de la fuerza débil con cada U(1) es la misma fracción, 1/12, de la suma total de cargas. Es lo que pide la consistencia. *Exacto.*

**Con las parejas pesadas.** Caso más favorable: se encienden todos los neutros que respetan el grupo.

| Grupo entero | Sin paridad: b máximo | Con una de las 512 paridades que hacen impares los tres pares extra de d |
|---|---|---|
| SO(8) | +18, sin materia ligera | +18; 192 de ellas pasan lo demás (dato de `core-forces`) |
| SU(3) | +9, sin materia ligera | **no hay D = 0 en ninguna** |
| SO(8) y SU(3) | +18 y +9 | **no hay D = 0 en ninguna** |
| SU(2) o SU(2)′ | +4: queda T = 2 sin masa | no mirado con estas 512 |

- D = 0 es la condición de que las cargas de los valores encendidos se compensen. El «no hay» es un programa lineal exacto sobre las cargas.
- Con T = 2, un SU(2) no genera W por sí solo en el origen. Además, conservarlo deja 4 o 5 parejas visibles sin masa.
- **SO(8) y SU(3) a la vez solo caben renunciando a la protección del protón.**

## 3. Un condensado: SO(8) (R11982 a R11985)

**Nunca se puede apagar** (*a mano*).

1. Solo los tres octetes llevan carga de SO(8), y los tres son de la misma clase: tres vectores.
2. D = 0 para SO(8) descarta los valores que romperían más: los que quedan equivalen a flechas ordinarias. Cada flecha independiente quita una dimensión: SO(8) → SO(7) → SO(6) → SO(5). (Órbitas cerradas de vectores: el resto es SO(8 − rango).)
3. Con tres octetes no se pasa de SO(5). Es una fuerza sin materia ligera y C = 3. Condensa.

Así que el exponente está entre C = 6 y C = 3: e^(−2πx/C). Si los octetes tienen masa, C = 6. Por cada octete sin masa o encendido, C baja una unidad. *Límite:* vale cerca del punto simétrico, con valores menores que M_s.

**Masa de los octetes en los 12 juegos** de `core-forces` (SO(8) entero, W hasta cuatro campos):

- La primera pareja pide 8 o 10 valores. El tercer octete, de 13 a 26.
- El determinante rebaja el condensado P veces, con P = (producto de las tres masas en M_s)^(1/6). Sale **P = 0,004 en siete juegos** y 0,0003 a 0,003 en otros tres.
- En los juegos 5 y 10 un octete queda sin masa hasta 30 valores. Ahí C = 5.
- Que P se repita tiene una razón: las cargas del producto de las tres masas son −A/12, con A la suma de todas las cargas. Son **las mismas que pide D = 0**. *Exacto.*

**Frente a lo que piden fuerzas y protón** (guardado: de 10⁹ a 10¹⁰ GeV, o pocos TeV):

| Gravitino | x necesario, P = 1 | x necesario, P = 0,01 |
|---|---|---|
| 10¹⁰ GeV | 17,1 a 20,7 | 12,9 a 16,1 |
| 10⁹ GeV | 19,3 a 22,9 | 15,0 a 18,4 |
| 3 TeV | 31,2 a 35,3 | 26,9 a 30,8 |

**¿Se juntan las fuerzas en ese x?** Un lazo, sin umbrales de la cuerda, error permitido 0,5 en cada 1/α.

| Prueba | Resultado |
|---|---|
| Todas las parejas extra libres, m_S = gravitino, P = 1, todos los compañeros iguales | sí, x de 21 a 24, m_S de 10⁷ a 9·10⁸ |
| Lo mismo a m_S = 10¹⁰ GeV | nunca |
| Los 12 juegos con sus masas (margen 3), gauginos a 3 TeV, con constante | **10 de 12**, x de 17,5 a 18,5 |
| Lo mismo durante la huida | 12 de 12, x de 16 a 17, m_S de 10⁷ a 5·10⁷; no es un mundo en reposo |
| Gauginos a una centésima de m_S, con constante | **0 de 12**, error mínimo 0,87; durante la huida, 8 de 12 |
| Todos los compañeros a m_S | 0 de 12, error mínimo 0,69 |

La intensidad que piden las fuerzas, x de 16 a 18,5, queda **por debajo** de la ventana 20 a 30 del encargo. Un factor desconocido c = m_S / gravitino entre 0,01 y 100 mueve x unas 2 unidades a cada lado en la prueba con parejas libres.

## 4. Dos condensados (R11986, R11987)

**Teoremas que ya había** ([dilaton-target](dilaton-target.md)): dos grupos iguales no frenan; el grupo de C mayor tiene que quedar rebajado por su propia materia; el mínimo de una carrera tiene energía −3 × (gravitino)². Su filtro pide T ≥ 3 × (C₂ − C₁) para el mayor.

**Aplicado a M56:** SO(8) contra SU(3) pide T = 3 × (6 − 3) = 9, contra SU(2) pide 12. **SO(8) tiene 3.** No pasa.

**Sin suponer los octetes pesados.** Aquel filtro exige que la materia pese más que la escala fuerte. Aquí quito esa condición.

1. El equilibrio con SU(3) pide rebajar SO(8) en P₂ ≈ e^(−πx/3).
2. Con los tres octetes a masa m, P₂ = m^(1/2) en unidades de la cuerda.
3. El propio condensado da a los octetes un valor: octete² = e^(−πx/3) / m^(1/2) = e^(−πx/3) / P₂.
4. En el equilibrio ese valor es **1**, la escala de la cuerda. Con SU(2) sale mucho mayor: 10⁹ para x = 20.
5. Las masas de la materia de SU(3) lo empeoran: rebajan a SU(3) y piden más a SO(8).

Con valor 1, SO(8) queda en SO(5). Tiene C = 3, igual que SU(3). Dos exponentes iguales no frenan nada (R6712).

**Regla corta** (*a mano, para materia vectorial*): cada octete puede restar como mucho una unidad a C. Hace falta **T₂ > C₂ − C₁**. En M56 es 3 > 3, que es falso. Es más débil que el filtro anterior, pero no supone materia pesada.

*Alcance:* métrica más simple del dilatón, factores de orden uno, masas ocultas puestas por valores fijos. Correcciones no calculadas a esa métrica podrían cambiarlo; sería añadir algo.

## 5. ¿Un mínimo con energía cero o positiva? (R11988)

**No, si solo se mueve el dilatón y su métrica es la de primer orden, sea cual sea W(S).** La cuenta, con álgebra por ordenador:

1. V = |F|² − 3 × (gravitino)², en unidades de Planck.
2. Se pide V = 0 y pendiente cero, con supersimetría rota.
3. La media de los dos cuadrados de masa del dilatón sale **−4 × (gravitino)²**, para cualquier W.
4. Alguno es negativo: no es un mínimo. Con V un poco mayor que cero pasa lo mismo por continuidad.

Queda el caso V = 0 con supersimetría entera. Pide W = 0 y W′ = 0 a la vez, y un condensado con una constante no puede darlo.

Es el caso más simple de un resultado conocido: la condición depende solo de la métrica ([Covi y otros, arXiv:0804.1073](https://arxiv.org/abs/0804.1073), leído solo el resumen). Escapes: que otro campo aporte energía, o una métrica distinta. Los dos hay que calcularlos; ninguno sale de los condensados de M56.

## 6. Simetrías R y W = 0 (R11989 a R11992)

Una simetría R gira W. Si queda entera, W vale cero con los valores encendidos, a todo orden.

**Lo que da la ley.** El giro solo a la derecha trae rotaciones exactas que giran W un tercio de vuelta (`core-rules`). En el punto simétrico, por tanto, W = 0. Ninguna simetría **obliga** a que W sea distinta de cero. Que W siga valiendo cero al encender campos depende de cuáles.

**Los 12 juegos.** Se busca un término de W hecho solo con los valores encendidos.

| Juegos | Resultado | Confianza |
|---|---|---|
| 6 | W = 0: las cargas no dejan formar ninguno | *exacto, todos los órdenes* |
| 5 y 10 | W = 0: queda entera una simetría R de orden 3 | *exacto, todos los órdenes* |
| 0, 1 y 4 | ninguno hasta 24 campos | *exacto hasta ahí* |
| 2, 9 y 11 | un término de 7 campos, tamaño 3·10⁻⁷ a 2·10⁻⁶ | *numérico* |
| 3 y 8 | de 9 y 11 campos, 2·10⁻⁹ y 10⁻⁷ | *numérico* |
| 7 | de 22 campos, 8·10⁻¹⁵ | *numérico* |

**Dos consecuencias.**

- **La constante no aparece.** Con P = 0,004 haría falta W ≈ 2·10⁻¹⁰ en x = 20 y 10⁻¹² en x = 25, en unidades de la cuerda. Los juegos sin término dan cero. Los otros seis dan un término, pero ese mismo término empuja a los campos: F ≠ 0. En el juego 9 es seguro mientras los valores sean pequeños, porque solo hay una combinación neutra. En los otros cinco no he buscado compensaciones.
- **Aviso para `core-m56`.** «W hasta cuatro campos» no basta en esos seis juegos: el primer término peligroso llega a 7, 7, 9, 7, 11 y 22 campos (juegos 2, 9, 3, 11, 8 y 7).

**Un canje.** Los juegos 5 y 10 son los únicos con simetría R entera y también los únicos con un octete sin masa. Lo que garantiza W = 0 quita la constante que frenaría el dilatón. *Observado en 12 juegos; no demostrado en general.* La simetría de orden 4 que protege al Higgs, Z4R, no la he buscado en M56: pide además un movimiento del lado izquierdo.

## 7. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| Supercuerda a la derecha, giro 2 × 3, la red y la fase de M56 | IMPUESTO | – | el 3 sigue sin razón |
| Métrica de primer orden, un lazo, factores de orden uno | IMPUESTO | – | correcciones no calculadas |
| Las 512 paridades con los pares de d impares | IMPUESTO, por el protón | – | otra protección |
| Gauginos a 3 TeV | IMPUESTO | – | el dilatón daría cerca de una centésima de m_S |
| Las tres fuerzas medidas, la vida del protón | OBSERVADO | – | – |
| El paso que conserva el gravitón conserva el dilatón | DEDUCIDO | *a mano* | – |
| SO(8) deja siempre un grupo que condensa | DEDUCIDO | *a mano* | valores de tamaño M_s |
| SU(3) no puede quedar entero con esas paridades | DEDUCIDO | *exacto por cargas* | sin paridad sí puede |
| Dos condensados no fijan el dilatón en M56 | DEDUCIDO | *a mano y numérico* | métrica corregida |
| Energía cero o positiva con el dilatón solo | **imposible** | *simbólico* | otro campo que aporte energía |
| m_S sale de x | DEDUCIDO | *heurístico, factores de orden uno* | c desconocido |
| **Primer fallo: el dilatón se escapa** | – | – | – |

**La cuenta de números.** Elegidos: los gauginos, la constante de W, el juego de valores y los factores de orden uno. Reproducidos: ninguno; las tres fuerzas entran como dato. Lo que mejora: **m_S deja de ser libre** y pasa a depender de x.

**Qué añade a la ley 26 → 10 → 4.** La ley deja libre un número universal, y ahora se ve de dónde sale: del mismo 2 × 2 que da la gravedad. La ley no lo fija y los grupos ocultos de M56 tampoco.

## 8. Correcciones y límites

- `m43-shift` dejó pendiente si la escala del SO(8) coincide con la m_S que piden las fuerzas. Respuesta: sí en 10 de 12 juegos, si los gauginos pesan 3 TeV; no si pesan una centésima de m_S.
- `core-forces` contó que toda la materia de SO(8) puede tener masa. Es cierto por cargas con todos los neutros encendidos. En los juegos 5 y 10 un octete no la tiene hasta 30 valores.
- El filtro T₂ ≥ 3 (C₂ − C₁) de `dilaton-target` supone materia pesada. Sin esa hipótesis queda T₂ > C₂ − C₁. No cambia ninguna conclusión anterior que yo conozca.
- Las masas de orden alto suponen coeficientes de orden uno. Un factor 10 por octete mueve P unas 3 veces y x en 1 unidad.
- No he mirado todos los juegos posibles, solo los 12 guardados. F = 0 completo es de `core-m56`.
- D = 0 con SU(3) entero lo he mirado solo por cargas; el «no» es seguro, el «sí» sin paridad es condición necesaria.
- Los umbrales de la cuerda no están calculados.

**Comprobaciones ejecutadas:** los nueve mandatos de `core_hidden56.py` (`matter`, `keep`, `octet`, `sets`, `race`, `scale`, `joint`, `together`, `flat`) y `ruff` sobre ese archivo. Controles internos: anomalía universal 1/12 en los seis grupos; cargas de los octetes igual a A/12; condensado y equilibrio con las funciones ya probadas de `hidden_condense_min` y `dilaton_target`. Sin pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R11980 | Hidden matter of M56: SO(8) with three octets of one class (b = 15), SU(3) with 11 flavours (b = -2), two SU(2) with 28 doublets each (b = -8), all at level one | numerical, exact lists |
| R11981 | With any of the 512 matter parities that make the three extra d pairs odd, M56 has no D = 0 with its hidden SU(3) whole; without parity SO(8) and SU(3) can both be whole with all their matter massive by charges | numerical, exact charges |
| R11982 | Near the symmetric point the hidden SO(8) of M56 is never broken below SO(5), so some hidden group always condenses, with exponent C between 3 and 6 | symbolic |
| R11983 | The product of the three octet masses of M56 carries the charges -A/12, those that D = 0 asks | numerical, exact |
| R11984 | In the 12 stored sets the octets get mass only with 8 or more values: the SO(8) condensate is reduced by 0.004 in seven sets and 0.0003 to 0.003 in three; two sets leave one octet massless up to 30 values | numerical, order-one coefficients |
| R11985 | One SO(8) condensate in M56 gives a gravitino of 5e8 to 2e10 GeV at 1/alpha = 20 and 1e4 to 7e5 GeV at 30 with octets at the string scale, and about 250 times less with the stored octet masses | heuristic |
| R11986 | No race of two condensates fixes the dilaton in M56: balance with SU(3) asks octet values of string size, where SO(8) is SO(5) with the same exponent as SU(3) | symbolic + heuristic |
| R11987 | For a slow group with vector matter, massive or not, a race needs T2 > C2 - C1; M56 has 3 against 3 | symbolic |
| R11988 | With K = -ln(S + S*) and only S moving, any W gives a mean mass squared of -4 m_3/2^2 at V = 0 with broken supersymmetry: no minimum of zero energy | symbolic |
| R11989 | The operation of step three acts trivially on the still plane, so it cannot remove the dilaton and keep the graviton: the common strength is the one universal number left in M56 | symbolic |
| R11990 | W vanishes to all orders on the values of three of the 12 stored sets of M56 (sets 5, 6, 10), in two of them by an unbroken R symmetry of order three | numerical, exact |
| R11991 | Six of the 12 stored sets of M56 have a term of W made of their own values, with 7, 7, 7, 9, 11 and 22 fields; none is found up to 24 fields in three more | numerical |
| R11992 | No stored set of M56 gives the constant that would hold the dilaton with one condensate: it is zero or comes with a nonzero F term (cancellations not searched in five sets) | heuristic |
| R11993 | With scalars at the gravitino mass of the SO(8) at a minimum made by a constant and gauginos at 3 TeV, the forces meet within 0.5 in 10 of the 12 stored sets, at 1/alpha 17.5 to 18.5 and 8e7 to 4e8 GeV | heuristic, necessary condition |
| R11994 | With gauginos at a hundredth of that mass none of the 12 sets passes at the minimum | heuristic |
| R11995 | With every superpartner at one mass and every extra pair free the forces of M56 cannot meet at 1e10 GeV | numerical, one loop |
| R11996 | M56 shares the dilaton runaway of the other strings; its hidden groups fix the supersymmetry scale only once the strength is given | verdict |

R11997 a R11999 quedan libres.

**Mapa.** M56: **candidata**, con el dilatón sin fijar como las demás; m_S ligada a la intensidad por su SO(8).

## 10. Siguiente paso

Para `core-m56`: repetir la prueba de fuerzas y protón con m_S = gravitino del SO(8), de 10⁷ a 4·10⁸ GeV, en lugar de 10⁹ a 10¹⁰, y quitar los seis juegos con término propio de W o completarlos.

Para fijar el dilatón, la única vía con números propios de M56 es que otro campo aporte energía. La pregunta corta: en un juego con W = 0 a todo orden (5, 6 o 10), ¿los valores que pide D = 0 cambian con x lo bastante como para que la masa de los octetes frene la caída? Hay un signo que se puede calcular a mano. R7006 sugiere que no.

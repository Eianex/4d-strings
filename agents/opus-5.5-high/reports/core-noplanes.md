- **Eslabón de la ley:** paso 3. ¿El precio 1/6 de la materia es de la materia, o de nuestra forma de escribirla con planos? **Decisión en 4D que cambia:** el 1/6 deja de ser el paso 3 de la ley. Pasa a ser un caso particular.
- **Impuesto:** cuerda cerrada débil, D = 4, lado con espín del paso 2 (contenido 12, coste 1/2), un solo vacío.
- **Deducido:** la mano de la materia pide un *signo*, no una carga. El 1/6 sale si además hay una carga común con valores enteros. Entonces no hacen falta planos ni supersimetría en el espacio.
- **Seguir o cerrar: se cierra.** Hay dos contraejemplos explícitos sin esa carga, uno de ellos sin planos.

# core-noplanes: ¿cuesta 1/6 la materia si no hay planos?

> **Nota del 31 de diciembre de 2026, integración 91.** **R14684 está sustituida por R14741**, con otra prueba e hipótesis escritas ([core-price](core-price.md)). La cuerda B se mantiene con otro programa: basta radio² ≥ 8 α′, y con radio₄² < 2 α′ tiene taquión.

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14680 a R14687. Programa repetido, misma salida. **HUECO (Astra, suyo) en el paso 3 de la sección 5:** que exp(3iH) empareje las dos manos no está demostrado. R14684 entra como conjetura; lo repara `core-price`. La cuerda B pasa una comprobación mínima suya; faltan la subida a espinores y el índice. Con la A basta para el veredicto.

## Una página para el propietario

**La pregunta.** Decíamos: un quark paga 1/8 por el espín y 1/24 por una *carga común*, y 1/8 + 1/24 = 1/6. Esa carga es girar a la vez los tres planos internos. ¿Y si por dentro no hay planos?

**Paso 1. Lo que paga siempre.** El lado con espín tiene contenido 12: el espacio lleva 3 y el interior 9. Cada unidad de contenido paga 1/24.

    3/24 (espín) + 9/24 (interior) = 12/24 = 1/2

Vale para todo quark o leptón sin masa, *con planos o sin ellos*. En otra D cambia el reparto, no la suma.

**Paso 2. Qué distingue una mano de la otra.** Solo un signo, + o −, en el interior. Contar los + y restar los − da el número neto de familias. *No hace falta ninguna carga.*

**Paso 3. Cuándo aparece el 1/6.** Hacen falta dos cosas a la vez:

1. que el interior tenga la carga común;
2. que en las fuerzas y en el Higgs esa carga valga un número *entero*.

Entonces un quark lleva media unidad y paga 1/24. Los otros 8/24 son el resto. *Los planos no hacen falta. La supersimetría en el espacio tampoco, pero si la hay, las dos cosas vienen solas.*

**Las pruebas, de más a menos carga.**

| Interior | ¿Planos? | ¿Carga común? | ¿Entera? | ¿Materia de una mano? | Precio |
|---|---|---|---|---|---|
| Quíntica (cinco piezas iguales) | no | sí | sí | sí | **1/6** |
| Media vuelta de tres planos (R9591) | sí | sí | no | sí | 1/8 |
| Cuerda B: solo espejos y pasos | sí | **no** | – | sí, 12 familias | sin definir |
| Cuerda A: ocho piezas sin giro | **no** | **no** | – | sí, **1 familia** | sin definir |

«Sin definir»: pagan 1/8 + 3/8, y no hay una carga con la que separar el 1/24.

**El paso 3 de la ley, en la forma que resiste.** *La materia son los estados de energía cero del interior, contados con signo.* No dice «24 × 1/6».

**Una consecuencia que no cambia.** Mover poco a poco la cuerda no cambia esa cuenta. Con ella queda fija la relación entre hipercarga y fuerza débil a la escala de la cuerda (k_Y ÷ k₂). *Dos cuerdas con relaciones distintas, como 5/3 y 7/5, no se unen sin perder por el camino la hipercarga o la mano de la materia.*

**Lo que no sale.** Ni el 4, ni el tercio. Las cuerdas A y B son contraejemplos, no candidatas: A tiene un estado inestable, y B, doce familias.

**Confianza.** *Demostrado a mano y comprobado con código en los ejemplos. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14680 a R14689, solo propuestas. Orden más bajo en la fuerza de la cuerda, estados sin masa. Programa: [core_noplanes.py](../scripts/core_noplanes.py), un segundo. Salida: [core_noplanes.txt](../data/core_noplanes.txt). Sin pretensión de novedad.

**Palabras técnicas.** *Lado con espín*: el derecho. *Interior*: su teoría de superficie, c = 9, con una supercorriente G. *Carga común*: corriente J de peso 1 que completa G a N = 2. *Energía cero*: sector de Ramond con G₀² = h − 9/24 = 0.

## 1. La mano es un signo (R14680)

1. Fermión sin masa: peso ½ = 1/8 (espinor de dos direcciones) + 3/8 (interior). Luego G₀ = 0.
2. La proyección une la mano con el signo (−1)^F del interior. Mano neta = Tr (−1)^F sobre los estados interiores con h = 3/8.
3. G₀ empareja + y − en todo h > 3/8 y conmuta con todo el lado izquierdo. La cuenta es un índice, separado por representaciones izquierdas. ∎

Solo se usan G y el signo. No se usan J, planos ni supersimetría en el espacio. Es el índice de Witten de siempre.

**Qué sí prohíbe la mano.** Un fermión libre interior de peso ½: su modo cero cambia el signo y no toca las cargas. El índice es cero. Es R11820 («ninguna dirección quieta») dicho sin planos, y ya estaba en R12521: *si hay mano, ninguna fuerza nace en el lado del espín.*

## 2. Cuerda A: sin planos y sin carga (R14681)

**Construcción.** Interior = 4 modelos mínimos N = 1 con m = 4 y 4 con m = 6. En lenguaje de campos, W = Φ₁⁴ + … + Φ₄⁴ + Φ₅⁶ + … + Φ₈⁶.

1. Contenido: 4 × 1 + 4 × 5/4 = 9.
2. *Sin planos ni corriente.* Los campos solo derechos de cada pieza son 1, T, G y sus descendientes. No hay ninguno de peso ½ ni 1. **No hay J posible.** Tampoco grupo continuo que venga del interior.
3. *Un vacío.*
4. *Un estado de energía cero por pieza,* sin pareja: 1/24 con m = 4 y 5/96 con m = 6. Total 4/24 + 4 × 5/96 = 9/24. El índice es ±1.
5. A la izquierda, el mismo interior, diez fermiones y E₈: 9 + 5 + 8 = 22. Una sola suma de condiciones de contorno para todos los fermiones.
6. Materia: h izquierdo 5/8 + 3/8 = 1; h derecho 1/8 + 3/8 = ½. **Exactamente un 16 de SO(10) de una mano**, y su antipartícula. Es una familia con neutrino derecho.

*Código:* la función de partición completa es invariante bajo las dos operaciones del toro, con error menor que 1e-13 en dos puntos.

**Defecto.** Tiene taquiones: el 10 de SO(10) está en −½. No afecta a la pregunta, que es lógica: contenido, vacío único y mano no obligan a J. Por si alguien sospecha del taquión, está la cuerda B.

## 3. Cuerda B: sin carga y sin taquión (R14682)

**Construcción.** E₈ × E₈ sobre T⁶/Γ, con el mismo giro a la izquierda (inclusión estándar). Γ se genera con pasos de una vuelta y cuatro operaciones:

| Operación | Signos en las seis direcciones | Pasos, en vueltas |
|---|---|---|
| θ₁ | − − − − + + | 0 |
| θ₂ | + + − − − − | 0 |
| g₁ | + − + − + + | ½ ½ 0 0 ½ 0 |
| g₂ | + + + − + − | 0 0 ½ ½ ½ 0 |

Un espinor cambia de signo al dar una vuelta en las direcciones 4 y 5.

1. *Existe:* el grupo cerrado tiene 1024 elementos (contando vueltas dobles) y 1024 movimientos. A cada movimiento le toca un solo signo de espinor. Izquierda y derecha llevan el mismo giro: las anomalías de la superficie se cancelan.
2. *Sin J:* ninguna forma de grado 2 es invariante. Los cuatro espinores interiores forman una sola representación (norma 1), así que no hay supersimetría ni «salvo signo». Con radios genéricos y grandes tampoco hay corrientes de otro sector.
3. *Mano:* fuera de Z₂ × Z₂ ninguna operación tiene puntos fijos. Número de Euler 96 ÷ 4 = 24, y la cuenta directa por parejas que conmutan da 24. **Netos: 24 ÷ 2 = 12 copias del 16.**
4. *Sin taquión* con radio² ≥ 16 α′. Un taquión necesita energía de momento y arrollamiento menor que 1 + ½. Todo sector con comienzo derecho negativo y permitido lleva al menos media vuelta de arrollamiento, y eso suma 2 o más.

**Matiz honesto.** Mirando *un* sector girado de B, se puede escribir 1/8 + 1/24 con los planos de ese sector. Pero g₁ y g₂ cambian el signo de unos planos y no de otros. No hay una carga común de la cuerda; el 1/24 es de la escritura local. En A no hay ni eso.

*B no fija sus radios ni su energía a un lazo. No la propongo como mundo.*

## 4. Cuándo está forzada J (R14683)

| Hipótesis | ¿Obliga a J? |
|---|---|
| Mano + energía cero + un vacío + contenido 9 | **no** (A) |
| Lo mismo, sin taquión | **no** (B) |
| Supersimetría en el espacio | **sí**, y con cargas enteras: Banks, Dixon, Friedan y Martinec |
| Un giro cíclico de planos | sí, cada plano conserva la suya; entera solo con V |

[1710.09237](https://arxiv.org/abs/1710.09237) (resumen) añade un dato: en orbifolds geométricos de seis dimensiones no hay ninguno sin supersimetría en el que cada sector conserve un espinor. *Exigir V sector a sector, sin el signo de más, ya lleva a un espinor común.* B no lo contradice: g₁ y g₂ incumplen V.

## 5. Con J, qué fija el 1/6 (R14684, R14685)

**Nivel.** N = 2 da J(z)J(0) ~ (c/3)/z². Con c = 9 el nivel es 3 y una carga q cuesta q² ÷ (2 × 3) = q²/6, en toda presentación. ∎

**El nivel no basta.** Falta cuánto vale q. R9591 tiene J, y sus fermiones girados llevan q = 0. En la quíntica sin proyectar, q recorre −3/2, −13/10, … y el precio va de 19/150 a 1/2.

**Teorema.** *Interior con N = 2, c = 9 y cargas enteras en el sector de bosones. Entonces todo fermión sin masa con mano neta tiene |q| = ½ y paga 1/8 + 1/24 = 1/6.*

1. En Ramond q es semientera, y |q| ≤ 3/2 porque q²/6 ≤ 3/8. Quedan ±½ y ±3/2.
2. Con ±3/2 la carga gasta los 3/8 enteros. El estado es exp(±3iH/2) por un campo izquierdo O.
3. exp(3iH) tiene q = 3 y peso 9/6 = 3/2. Con cargas enteras es local con todo, luego está en la teoría. Su signo es −1 y no toca la izquierda.
4. Lleva q = −3/2 a q = +3/2 con el mismo O y la otra mano. Neto cero. Quedan ±½. ∎

No usa planos ni supersimetría en el espacio. **R14441 es el caso de los planos.** *Precisión:* su hipótesis V hay que leerla con los mismos signos en todas las operaciones, porque es la carga entera de *una* J.

*Comprobado en la quíntica 3⁵, sin planos:* 1024 estados sin girar. Con cargas enteras quedan 1, 101, 101 y 1, con q = −3/2, −½, ½ y 3/2. Los de ±½ pagan 1/6.

## 6. El paso 3 que sobrevive (R14686, R14687)

| Enunciado | ¿Supersimetría en el espacio? | ¿Planos? | ¿Carga entera? |
|---|---|---|---|
| Fermión sin masa: 3/24 + 9/24 | no | no | no |
| Materia = energía cero contada con signo | no | no | no |
| Si hay mano, las fuerzas nacen del lado de 22 | no | no | no |
| Un quark paga 1/6 | no | no | **sí** |
| *Toda* la materia, con escalares, paga 1/6 | **sí** (o caso por caso) | no | sí |
| Tres planos, tres clases (R14442) | no | **sí** | sí |

**Atado al otro lado.** Con la carga izquierda Q encendida, el índice es una función I(τ, z). El lado derecho aporta un número, así que solo depende de los 22 de la izquierda. Bajo la operación del toro, I(−1/τ, z/τ) lleva el factor exp(2πi k z²/τ), con k el nivel de Q. Las reglas de anomalías que salen de ahí están en R14303 y R14304; no las repito.

**La consecuencia (R14687).** *Q sin romper, cargas múltiplos de una unidad fija, e I distinto de cero.*

1. Los coeficientes de I son enteros. Un cambio continuo no los mueve.
2. Si la misma I admitiera k y k′, sería exp(2πi (k − k′) z²/τ) = 1 para todo z. Luego k = k′.
3. k_Y no cambia. k₂ es entero y tampoco. **k_Y/k₂ es constante** en toda región conectada donde sobrevivan Q y la mano. ∎

Es el resultado de Banks, Dixon, Friedan y Martinec (1988, resumen): el ángulo débil es el mismo en vacíos clásicos conectados con fermiones de una mano. Aquí la prueba usa el índice y no necesita planos, J ni supersimetría en el espacio.

*En nuestras cuerdas:* M43 (5/3) y M39 (7/5) no se unen por cambios continuos que conserven hipercarga y mano. *Límite:* es la relación a la escala de la cuerda y a orden más bajo; no predice cuál de los valores toca.

## 7. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda débil, D = 4, lado (T, G), un vacío | IMPUESTO |
| Quarks y leptones de una mano | OBSERVADO |
| La mano es un signo; el precio total es 3/24 + 9/24 | DEDUCIDO |
| Con carga común entera, 1/6 | DEDUCIDO |
| k_Y/k₂ no cambia en una región conectada | DEDUCIDO; conocido |
| «La mano obliga a una carga común» | **FALSO**: A y B |
| «La carga común obliga a 1/6» | **FALSO**: R9591 |
| «El 1/6 necesita planos» | **FALSO**: quíntica |
| «24 × 1/6 = 4 es el paso 3» | **sin base general**: en A no existe ese 1/6 |

Coincide con el veredicto R14447 (la flecha va de los planos al coste) y lo refuerza.

## 8. Límites

- Orden más bajo y sin masa. A no es estable; en B no he mirado qué pasa con los radios a un lazo.
- En B no he escrito la función de partición. Existencia: grupo de espinores cerrado e izquierda igual a derecha. Mano: fórmula del número de Euler, comprobada por parejas. *Es el punto que debe atacar un revisor.*
- El paso 3 del teorema usa que la teoría contiene todo campo derecho local con el resto (invariancia modular).
- Quíntica: solo los estados sin girar. Los de tipo h¹¹ vienen de otros sectores.
- No digo que toda cuerda *estable* y realista carezca de J. M1, M43, M56 y M60 tienen planos girados y J; en ellas el 1/6 del fermión sigue en pie donde valga V.
- De las fuentes solo he leído los resúmenes.
- Corrido: `core_noplanes.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14680 | In D = 4 the net hand of massless fermions is the index of the inner side with one surface supercharge, graded by a sign only; every massless fermion pays 3/24 (spin) + 9/24 (inner content), with no planes, no common current and no spacetime supersymmetry | symbolic; standard |
| R14681 | COUNTEREXAMPLE: the inner side made of four N = 1 minimal models m = 4 and four m = 6 (content 9, one vacuum) has no right current of weight 1/2 or 1, and with SO(10) x E8 on the left gives exactly one net 16; tachyonic | symbolic; modular invariance numerical, 1e-13 |
| R14682 | COUNTEREXAMPLE without tachyon at tree level: E8 x E8 on T6/Gamma with point group Z2^4 of signs, no invariant 2-form, irreducible inner spinor, Euler number 24 and 12 net 16 of SO(10), for radius squared at least 16 alpha' | symbolic; exact group count by code |
| R14683 | Hand, zero energy, one vacuum and content 9 do not force the level 3 current; spacetime supersymmetry does | symbolic, literature |
| R14684 | With an N = 2 current of integer charge on the bosonic sector and content 9, every massless fermion with a net hand has common charge 1/2 in size and pays 1/8 + 1/24 = 1/6, without planes and without spacetime supersymmetry; generalises R14441 | symbolic, written proof; checked on the untwisted states of the quintic |
| R14685 | The level of the common charge is content/3 = 3 in every presentation, but level alone does not fix the price: the charge must be integer on bosons (R9591 pays 1/8) | symbolic |
| R14686 | VERDICT: 1/6 is not universal for handed matter; what survives of step 3 is 'matter = zero energy states of the inner side counted with a sign', which does not select D = 4 or a third | verdict |
| R14687 | With a non-zero net hand and an unbroken quantised hypercharge, k_Y/k_2 is constant under continuous deformation, by the index alone; Banks, Dixon, Friedan and Martinec 1988 | literature; symbolic |

R14688 a R14699 quedan libres.

**Dependencias:** R14682 y R14683 de R14680; R14684 de R14685; R14686 de R14681 a R14685; R14687 de R14680.

**Enmiendas propuestas:**
- R14441: V se lee con los mismos signos en todas las operaciones; es un caso de R14684.
- R14447: añadir que el coste 1/6 no existe como cantidad definida en R14681.

**Fuentes (resúmenes abiertos en INSPIRE y arXiv):**
- Banks, Dixon, Friedan y Martinec, *Phenomenology and Conformal Field Theory*, [Nucl. Phys. B 299 (1988)](https://inspirehep.net/literature/249342): los dos enunciados que uso, el ángulo débil y N = 2.
- Kastor, Martinec y Shenker, *RG Flow in N=1 Discrete Series*, [Nucl. Phys. B 316 (1989)](https://inspirehep.net/literature/262676): campos Φ y el índice en los modelos mínimos.
- Kastor, *Modular invariance in superconformal models*, [Nucl. Phys. B 280 (1987)](https://inspirehep.net/literature/230228), y Cappelli, [Phys. Lett. B 185 (1987)](https://inspirehep.net/literature/234689).
- Schellekens y Warner, [Nucl. Phys. B 287 (1987)](https://inspirehep.net/literature/234987): índice y anomalías.
- Groot Nibbelink y otros, [1710.09237](https://arxiv.org/abs/1710.09237).

**Mapa:** ninguna cuerda cambia de estado. Vía «24 × 1/6 = 4 como paso 3 universal»: *descartada*. A y B: *descartadas* como mundo, solo contraejemplos.

## 10. Siguiente paso

Cerrar aquí el 1/6. Una sola tarea para otro modelo: **atacar la cuerda B** (existencia y las 12 familias). El paso 3 necesita un dato nuevo: qué propiedad observable elige *cuántos* estados de energía cero y con qué relación k_Y/k₂.

**Decisión en 4D que cambia: ninguna cuerda nuestra gana una causa para el 4. El mecanismo de Yin no pasa a una cuerda cerrada. El 4 sigue siendo una selección, y se deja de buscar su causa en el empuje de una fuerza de color.**

# core-cause4: ¿puede una fuerza preferir cuatro dimensiones grandes?

> **Nota del 30 de diciembre de 2026, integración 84.** R13569 queda contestada con condiciones (R13689, `core-leave`): con la intensidad sujeta a mano, la fuerza oculta de M56 empuja hacia dentro a energía cero y nunca abre una quinta dirección grande. En el punto de 28 valores sigue abierta (R13690). Van cuatro intentos de causa y ninguno la da.

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13560 a R13569; un autor. Repetido entero, misma salida. Alcance: solo cuerdas cerradas débiles con la intensidad libre.

## Una página para el propietario

**La idea de Yin (julio de 2026).** Una fuerza como el color deja energía en el vacío. Esa energía depende del tamaño de las direcciones, así que puede empujarlas.

1. Mundo de partida: tiempo, dos direcciones grandes *ya puestas* y dos cerradas, una corta y una larga.
2. **La corta se queda quieta.** Dos fuerzas ocultas empujan en contra y se equilibran.
3. **La larga quiere encoger**, porque la energía que queda es negativa.
4. **Si encoge demasiado, algo la frena.** Con 3 dimensiones la fuerza es violenta y su energía, positiva. Se para donde se cruzan: tiempo + dos + la larga = **4**.

**Recalculado: sus números salen**, con menos de un 1 % de diferencia. La larga mide 35 000 veces la corta. Pero:

| de dónde salen esos 35 000 | factor |
|---|---:|
| un número muy pequeño puesto a mano (una millonésima de millonésima) | 10 000 |
| lo que aporta la fuerza al crecer con la distancia | 2,5 |
| el sitio donde se empalman las dos fórmulas | 1,4 |

*Con un número normal en vez del puesto a mano, la larga queda solo 2 veces mayor que la corta.*

**¿Pasa a nuestras cuerdas? No. Falla en este orden:**

1. **La intensidad también se mueve.** Yin la deja fija y mueve el tamaño. En una cuerda cerrada, un mismo campo, el dilatón, manda sobre todas las fuerzas y la gravedad. La energía cae mucho más deprisa apagando la fuerza que moviendo un tamaño.
2. **El freno necesita bordes.** La energía positiva del paso 4 sale en un segmento con dos extremos. Nuestro espacio no tiene extremos: cerrado en círculo, ese freno no aparece.
3. **Con una sola fuerza no hay 4.** En el propio modelo de Yin, una sola lo abre todo: sale 5. M56 tiene una sola.
4. **Sin supersimetría la fuerza ni se nota.** Entre dimensiones cerradas hay otra energía, la de Casimir. Le gana a nuestro color por un 1 seguido de 36 ceros.

**Lo que sí queda, con condiciones.** Si algo sujetara la intensidad, una fuerza oculta *cerraría* algunos planos interiores en vez de abrirlos, cerca de una longitud de cuerda. Eso iría contra 5 o 6 dimensiones. Es física conocida desde los años 90, y M56 no tiene ningún tamaño neutro sobre el que aplicarla.

**¿Y 4 contra 3 o 2?** Una dirección cerrada crece si la energía del vacío es positiva y encoge si es negativa. La nuestra es positiva: una cuarta dirección que ya mida más de 0,1 milímetros sigue creciendo. Pero eso vale igual en 5 o en 10: *no elige el 4*. Entre 3 y 2 la comparación no se puede ni escribir. **Veredicto: NO PASA A NUESTRAS CUERDAS.** En el modelo de Yin es una causa *con hipótesis puestas*.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13560 a R13569, solo propuestas. Un autor, sin revisar. Programa: [core_cause4.py](../scripts/core_cause4.py), 4 segundos, 19 comprobaciones; salida en [core_cause4.txt](../data/core_cause4.txt). No construye cuerdas.

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Yin: supersimetría; tiempo y dos direcciones ya grandes; los dos tamaños en segmentos, con bordes; intensidad fija en unidades de la gravedad; dos fuerzas de signo contrario; una simetría de inversión del tiempo; energía positiva en 3 dimensiones (*creída, no demostrada*) | IMPUESTO por él |
| Yin: hay un mínimo con una dirección larga y otra corta | DEDUCIDO de lo anterior; *numérico, reproducido* |
| Yin: que la razón sea grande | **IMPUESTO** en su ejemplo: sale del prefactor 10⁻¹² |
| Cuerda: la fuerza y la gravedad en 4D dependen del mismo campo, no del tamaño, a primer orden | DEDUCIDO; *conocido* |
| Cuerda: una sola fuerza oculta lleva la intensidad a cero | DEDUCIDO; *conocido* (R11980 a R11996, R12700) |
| Cuerda: a intensidad 4D fija, los planos que sienten la fuerza se quedan cerca de R² = 1/p | DEDUCIDO; *numérico; conocido para p = 1* |
| La energía de nuestro vacío es positiva | OBSERVADO |
| Una sola fuerza en el modelo de Yin | **CONTRAEJEMPLO**: todo se abre, D = 5 |
| Espacio en círculo, sin bordes | **CONTRAEJEMPLO** al freno de 4 contra 3 |

## 2. La desigualdad central de Yin, rehecha (*simbólica y numérica*)

L es la dirección larga, t la corta, Λ la energía a la que la fuerza se hace fuerte. Se mide con la gravedad de 3 dimensiones fija. Las dos energías son

    larga,  L > 1/Λ :   V = − v(t) / L²            v > 0 en el equilibrio de dos fuerzas
    corta,  L < 1/Λ :   V = + (N g²)³ / L⁶

Los exponentes se comprueban con una regla. Al cerrar un círculo L y quedar d dimensiones, una energía constante pasa a ir como L^(−2/(d−2)), y la de Casimir como L^(−d(d−1)/(d−2)). Para d = 3 dan 2 y 6.

**Por qué hay mínimo.** V es negativa en un lado, positiva en el otro y tiende a cero lejos. Eso es robusto si se aceptan los dos signos. **El sitio exacto no lo es**: la fórmula de abajo se usa en L Λ = 35 a 38, donde no vale, multiplicada por un empalme e^(−LΛ) elegido para dibujar. Yin avisa de que esa zona no está controlada.

| empalme | L / t | L Λ₁ |
|---|---:|---:|
| e^(−x), el suyo | 3,5 · 10⁴ | 38 |
| e^(−x²) | 6,5 · 10³ | 7 |
| 1/(1 + x⁸) | 5,8 · 10⁴ | 64 |

**De dónde sale la razón grande.** Subo los dos prefactores a la vez. El equilibrio de t apenas cambia:

| prefactor de Yin × | 1 | 10³ | 10⁶ | 10⁹ | 10¹² |
|---|---:|---:|---:|---:|---:|
| L / t | 35 000 | 3 000 | 265 | 22 | 1,9 |

Cada factor 1000 en el prefactor divide la razón por unos 12. El exponencial solo aporta 2,5 o 3,9, porque con sus números la fuerza ya es intensa a la distancia corta: N g² = 29 y 19. Yin dice que deja libre una jerarquía común. También se puede agrandar la razón acercando los dos exponentes, que es otra elección.

**Qué mundo es ese.** Su mínimo tiene energía negativa y la dirección larga mide unas 38 veces 1/Λ, 10¹¹ veces menos que la curvatura. A las distancias mayores ese mundo tiene **3** dimensiones; tiene 4 solo entre t y L. Si se añade energía para llevarla a cero, L deja de estar sujeta y crece sin fin: es una **pendiente**, no un mínimo. Entonces el mundo con todo abierto empata a energía cero. Yin lo dice; depende de cómo empiece el universo.

*Detalle.* Para recuperar su −1,63 · 10⁻⁴⁶ hay que dividir la parte negativa por t, que es el cambio de unidades de la gravedad de 4 a 5 dimensiones, y usar N g² sin su variación con la distancia. Con eso: L = 9,51 · 10⁵ (él 9,52), t = 27,42 (él 27,47), V = −1,64 · 10⁻⁴⁶.

## 3. Lo mismo en una cuerda cerrada

**Qué se deja fijo cambia el sentido.** Sea R una dirección interior. Al bajar de 5 a 4 dimensiones, 1/g₄² = 2πR/g₅². La gravedad de 4D cambia con el *mismo* factor 2πR. Por eso, en unidades de la cuerda:

1. *Intensidad de 5D fija, como Yin.* R crece, la fuerza en 4D se debilita, Λ cae, la energía positiva baja: **empuja hacia fuera**.
2. *Intensidad de 4D fija.* A primer orden R no aparece: **no empuja**.
3. *Intensidad de 4D fija, con un lazo.* R mayor mete más copias pesadas de los gluones; la fuerza llega antes a ser intensa; la energía sube: **empuja hacia dentro**.

Ninguna de las dos está fija en la cuerda. Con 1/α = 25 y b = 18, la fuerza oculta SO(8) de M56:

| hacia dónde | cambio de ln V |
|---|---:|
| intensidad más débil (por paso de ln 1/α) | −51 |
| R² mayor, a intensidad 4D fija, en R² = 2; 4; 8 | +1,1; +3,2; +7,4 |

**Gana el dilatón.** La fuerza se apaga; el tamaño es un pasajero. Aquí la carrera de dos fuerzas de Yin sujetaría la *intensidad*, no el tamaño.

**Los planos interiores, a intensidad fija.** Con W = e^(−cS) / η(T)^(2p) y R² = T:

| cuánto siente el plano la fuerza | qué hace |
|---|---|
| p = 1 | se queda en R² = 1; 1,23 en el caso publicado donde el término del dilatón se anula |
| p = 1/2 | se queda en R² = 1,9 |
| p = 1/4 | se queda en R² = 3,8 |
| p = 0 | se abre |
| p < 0, demasiada materia oculta | se abre |

La regla es R² = 3/(πp). *Sigue tú:* p = 1/8 da 7,6. El caso p = 0 es el de un plano que ninguna potencia del giro deja quieto ([de Carlos, Casas y Muñoz](https://arxiv.org/abs/hep-th/9204012), leído en las partes citadas). Ahí la fuerza oculta preferiría **más** dimensiones.

**Sin supersimetría.** Color y Casimir van con la misma potencia, 1/R⁴ a intensidad fija y 1/R⁶ a intensidad de 5D fija. Su razón es (ΛR)⁴ = e^(−8π/(bα)) por números de orden uno:

| fuerza | color / Casimir con 1/α = 25 | empate con 1/α = |
|---|---:|---:|
| nuestro color, b = 7 | 10⁻³⁶ | 2 |
| SO(8) sola, b = 22 | 10⁻¹⁰ | 5 |
| E8 sola, b = 110 | 0,1 | 16 |

A intensidad de 5D fija la razón solo baja al crecer R. Así que una fuerza débil en la cuerda nunca toma el mando creciendo. Con supersimetría Casimir se cancela y la fuerza oculta sí manda: por eso Yin la necesita.

## 4. ¿Qué direcciones nuestras se pueden mover?

- **Planos girados solo a la derecha:** 0 tamaños neutros (R12200). No hay nada que empujar. No los cierra la dinámica: están fijos por construcción.
- **Planos girados igual en los dos lados:** tienen tamaño. Se les aplica la tabla de p; no he calculado p en ninguna cuerda nuestra.
- **Aperturas por campos cargados** (M56, 289 + 297: D = 5 en un segmento): la variable no es T y su p no se conoce. El signo queda **abierto**. core-push15 da «hacia dentro» solo si la supersimetría la rompe el dilatón.
- **El plano quieto, el espacio:** se puede cerrar siempre, a cualquier tamaño.

**Qué contaría como «prefiere 4».** Una energía de *todos* los tamaños, espacio incluido, cuyo destino tenga justo tres direcciones de espacio grandes sin decirlo antes. Partido en dos:

1. **Contra 5 o 6.** Hace falta que los tamaños interiores estén sujetos. En las cuerdas de giro derecho neutro es rigidez, no preferencia.
2. **Contra 3.** Hace falta que una dirección del espacio cerrada quiera crecer. Con supersimetría exacta, 3 y 4 empatan a energía cero. Con energía V₄, el empuje es V₄/L²: decide su signo.
3. **Contra 2.** El exponente 2/(d−2) se hace infinito en d = 2: no hay gravedad con la que medir. **No se puede decir nada.**

**Por qué falla el freno en un círculo.** Yin cierra un segmento, que deja la mitad de las supersimetrías; en 3 dimensiones la fuerza sola la rompe. Un círculo las conserva todas y el vacío supersimétrico sobrevive a cualquier radio ([Aharony y otros](https://arxiv.org/abs/hep-th/9703110), para SU(2)). Con energía negativa, L encoge sin ese freno, al menos hasta el tamaño de la cuerda.

**Nuestro mundo.** Con la energía medida y solo fotón y gravitón, el cambio de sentido está en un radio de 14 micras, una vuelta de 0,09 milímetros ([Arkani-Hamed y otros](https://arxiv.org/abs/hep-th/0703067), rehecho). Por encima crece; por debajo deciden Casimir y los neutrinos. El color no interviene en esa zona.

## 5. Mínimo, pendiente o tiempo

| caso | qué es | números elegidos |
|---|---|---|
| Yin sin añadir energía | mínimo verdadero, energía negativa, D = 3 a lo lejos | dos exponentes, dos prefactores |
| Yin con energía llevada a cero | pendiente a L infinito; empata con todo abierto | uno más, ajustado |
| Cuerda, una fuerza oculta | pendiente hacia intensidad cero | 1/α de partida |
| Cuerda con intensidad sujeta a mano | mínimo en R² = 1/p si p > 0 | la sujeción |
| Espacio con energía positiva | crece siempre, en cualquier D | ninguno, pero no elige 4 |

## 6. Primer fallo y límites

- **Primer fallo: el paso 2 de Yin.** Sujeta el tamaño con la intensidad fija; en la cuerda cerrada la intensidad es un campo y se escapa.
- No es una prueba de imposibilidad. Haría falta una cuerda con la intensidad sujeta por otra causa *y* bordes u otro freno. No conozco ninguna.
- Los coeficientes de orden uno del color y de Casimir se ponen a 1 o al estado libre. El veredicto no depende de ellos para el color; para E8, sí.
- La tabla de p usa la métrica más simple, sin materia oculta y sin la corrección de Green-Schwarz del dilatón. Es la aproximación de un lazo.
- Yin menciona otra ruta, (b): solo la rama de 4 no recae sobre sí misma. *Supone* los signos de la energía en cada dimensión; no los calcula. No la he probado.
- Una observación sin calcular: si hubiera dos direcciones cortas, la fuerza solo vería su *área*, y una podría crecer mientras la otra encoge. El paso 2 está mostrado para una sola.
- De Yin he leído todo el texto; de las otras tres referencias, las partes citadas.
- **Ejecutado:** `core_cause4.py` (19 de 19) y `ruff`. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13560 | Verdict: the gauge-criticality mechanism of arXiv:2607.28615 is a cause of D = 4 with imposed hypotheses, and does not carry over to a weakly coupled closed string whose common strength is a field | verdict, uses R13561 to R13567 |
| R13561 | The published minimum is reproduced within 1 % (L4 = 9.51e5, L5 = 27.42, V3 = -1.64e-46) with the tree-level 4D coupling and the condensate energy divided by L5 | numerical |
| R13562 | In that example L4/L5 = 3.5e4 comes from the chosen prefactor 1e-12; with prefactors of order one it is 1.9, and it moves between 6.5e3 and 5.8e4 with the interpolation | numerical |
| R13563 | One condensate alone in the same model gives a positive energy that falls with both sizes: everything opens, D = 5 | symbolic, checked numerically; counterexample |
| R13564 | One hidden force pushes a size outwards at fixed 5D strength, not at all at tree level and inwards at one loop at fixed 4D strength; in a closed string the slope towards weak coupling wins, -51 against +1 to +7 at 1/alpha = 25, b = 18 | numerical, one loop, simplest metric |
| R13565 | At fixed 4D strength a plane with W = eta(T)^(-2p) is held at R^2 = 3/(pi p) for p = 1/4 and 1/2, at 1 for p = 1, and opens for p <= 0 | numerical; p = 1 literature (hep-th/9204012) |
| R13566 | Without supersymmetry colour over Casimir energy is exp(-8 pi/(b alpha)) up to order-one factors, about 1e-36 for b = 7 and 1/alpha = 25, and falls as the circle grows at fixed 5D strength | numerical, order of magnitude |
| R13567 | The positive 3D energy that stops the fourth direction needs an interval; on a circle the supersymmetric vacuum survives at every radius, so that brake is absent | literature (hep-th/9703110, for SU(2)) and heuristic |
| R13568 | A closed direction of a D-dimensional world grows if its vacuum energy is positive and shrinks if negative, for every D from 4 up; the sign does not select 4, and D = 3 against 2 cannot be compared in the Einstein frame | symbolic |
| R13569 | OPEN: sign of the hidden-force push on openings by charged fields (M56, pair 289 + 297) | open |

R13570 a R13579 quedan libres.

**Correcciones.** A [core-lowmass](core-lowmass.md) §8: «obtiene un mundo 4D con un tamaño 3 · 10⁴ veces mayor» debe añadir que ese número sale de un prefactor puesto a mano y que a lo lejos ese mundo tiene 3 dimensiones. R13530 no cambia.

**Mapa.** «Una fuerza prefiere 4»: *descartado* para cuerdas cerradas débiles con dilatón libre. «Protón ligero → 4»: *vivo* como selección. Ninguna cuerda cambia de estado.

## 8. Siguiente paso

Cerrar esta vía. Solo se reabre si aparece una cuerda nuestra con la intensidad sujeta. En ese caso, la cuenta que falta es una: el p de cada plano con tamaño, que se lee de la materia oculta.

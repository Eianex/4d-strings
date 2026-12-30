**Decisión en 4D que cambia: «la supersimetría de la superficie» deja de elegirse a mano, dentro de una clase de reglas bien delimitada. El 4 no sale de aquí.**

- **Eslabón de la ley:** la raíz del paso 1: por qué cada lado es de 24 con coste 1 o de 12 con coste 1/2.
- **Impuesto:** la cuerda es una superficie igual para todos los observadores, con una sola energía y ninguna regla de peso mayor que 2.
- **Deducido:** el tiempo obliga a dos casos: ninguna regla más, o *una* supersimetría de superficie.
- **Seguir o cerrar:** se cierra. Forzado con hipótesis. Queda una alternativa con nombre: reglas de peso 5/2 o más.

# core-timelike: ¿obliga el tiempo a la supersimetría de la superficie?

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14600 a R14608. Programa repetido, misma salida. **UN PASO EN REPARACIÓN:** Astra (suyo) no acepta el paso 3 de 1.2 tal como está escrito: que la pareja χχ sobreviva a las proyecciones, a la igualdad de niveles y a la cohomología no está demostrado. R14601, R14602 y R14606 entran como conjetura. Donde este informe dice «forzado», «deducido» o «se cierra», léase así. Lo repara `core-timelike2`.

## Una página para el propietario

**La pregunta.** Había dos caminos hacia el 24 y el 12, y cada uno ponía una cosa a mano. ¿Sobra alguna?

**Palabras.** Una *regla de superficie* dice qué vibraciones cuentan como reales. Su *peso* mide lo complicada que es: la energía pesa 2.

**Paso a paso.**

1. **El tiempo trae problemas.** Una vibración en la dirección del tiempo tiene probabilidad *negativa*. Eso no puede ser real: una regla tiene que quitarla.
2. **La energía quita una.** Basta si la cuerda solo tiene posiciones. *Sale el lado de 24.*
3. **Si la cuerda lleva giro propio, hay más.** Quien gira en el espacio también se inclina hacia el tiempo, y eso da probabilidades negativas nuevas. La energía no las toca. *Hace falta otra regla.*
4. **Solo una sirve.** Tiene que unir la velocidad (peso 1) con algo de peso 1/2: 1 + 1/2 = 3/2. Es la supersimetría de la superficie. *Sale el lado de 12.*
5. **Y no cabe una segunda.** Dos supersimetrías darían dos energías distintas, y la superficie solo tiene una.

| Giro propio | Reglas | Probabilidades negativas, hasta el nivel 3/2 (2 en la primera) |
|---|---|---|
| no | energía | **0** |
| sí | solo energía | 11 |
| sí | energía y una supersimetría | **0** |
| doble | energía y una supersimetría | 25 |

**¿Qué ganamos?** La supersimetría no se elige: la pide el tiempo. Con ella, el empujón punto a punto que faltaba también sale solo.

**¿Qué sigue puesto a mano?** Que no haya reglas más complicadas, de peso 5/2 o más. *No sé excluirlas por este camino.* Una regla más de peso entero, si actúa con libertad, pediría probabilidades negativas en el giro.

**¿Se notaría?** Sí, en principio. Otra lista de reglas daría otro contenido, otro tope de dimensiones y otra temperatura máxima para un gas de cuerdas.

**Una advertencia.** Lo forzado es el *contenido*, no la escritura: la misma cuerda se puede escribir con más o menos reglas.

**Confianza:** *demostrado a mano con hipótesis; los recuentos, por código. Un autor, sin revisar.* Las piezas son conocidas y no digo que el conjunto sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14600 a R14608, solo propuestas. Programa: [core_timelike.py](../scripts/core_timelike.py), un segundo. Salida: [core_timelike.txt](../data/core_timelike.txt).

## 1. El teorema

**Hipótesis, un lado.**

- **T1.** Posiciones Xᵘ libres, D ≥ 4, un tiempo. El resto, M, no se mezcla con ellas: normas positivas al girar el tiempo a espacio, energías separadas, un vacío.
- **T2.** El giro propio es una corriente local S^{μν} de peso 1 y nivel k, *también en las componentes 0i*.
- **T3.** Las ligaduras son corrientes sin índices del espacio, de peso 1/2, 1, 3/2 o 2. Cierran entre sí y sin anomalía. *De peso 2 solo hay una: la energía T.*
- **T4.** Ningún estado físico tiene norma negativa. Existe un estado físico u que no usa M' (sección 1.2). *El gravitón lo da: su acoplo universal pide ∂Xᵘ, sin nada de M.*

**Conclusión (R14600 a R14602).** Solo hay dos casos:

| Nivel | Ligaduras | Contenido | Tope |
|---|---|---|---|
| k = 0 | T | D + c = 26 | D = 26 |
| k = 1 | T y G = ψ·∂X + G_int, con G_int G_int ~ 2T_int | D + D/2 + c = 15 | D = 10 |

En los dos, las vibraciones físicas son 24 con coste 1 o 12 con coste 1/2.

### 1.1 Virasoro solo no basta (R14600)

S⁰ⁱ₋₁|p⟩ es primario, luego Lₙ lo anula para n > 0. Su norma es −k. No es nulo y vale para cualquier p y cualquier coste. Si k > 0 hace falta otra ligadura. Si k = 0, S = 0 por norma positiva.

### 1.2 Qué ligadura puede tocarlo (R14601)

Uso [Sₘ, Φᵣ] = (S₀Φ)ₘ₊ᵣ + m (S₁Φ)ₘ₊ᵣ.

1. **Peso 1 o 1/2: no sirve.** Sin índices, solo puede estar hecha de M (ψ·ψ = 0). Es invariante bajo S₀, y S₁Φ sería un tensor de peso 0 o negativo: cero. Conmuta con S.
2. **Peso 3/2.** Lo general es G = Ψ·∂X + G_M, con Ψᵘ de peso 1/2 en M.
3. **G_M no ayuda.** Es invariante bajo S₀. Queda χ^{μν} = S₁G_M, de peso 1/2. Si no fuera cero, χ⁰¹₋₁/₂ χ²³₋₁/₂ |p⟩ sería físico y de norma negativa. *Aquí se usa D ≥ 4: hacen falta dos parejas sin índice común.* Luego χ = 0.
4. **Ψ no puede faltar.** Un campo de peso 1/2 con norma positiva es un fermión libre. Entonces M = ψ ⊗ M' y S = ψψ + S', con S' de nivel k − 1.
5. **El cierre acaba el trabajo.** GG tiene que dar 2T, con T = T_X + T_ψ + T_{M'}. Un término ψ·V' daría ∂X·V', que no está en T: V' = 0. Por el paso 3 tampoco hay ψᵘψᵛχ_{μν}, y ψψψ no tiene escalar si D ≥ 4. Queda G = ψ·∂X + G', con G' de M' y G'G' ~ 2T_{M'}.
6. **S' = 0.** S' tiene producto regular con G' (pasos 1 y 3), luego también con T_{M'}. Pero T_{M'} mueve S': ∂S' = 0. Así **k = 1 exacto**.

*La norma negativa pide G; el cierre fija el nivel.* Si no se exige el cierre, S'⁰ⁱ₋₁u sigue siendo físico, con norma −(k − 1)‖u‖².

### 1.3 No hay una segunda (R14602)

1. Otra ligadura de peso 3/2 tiene Ψ₂ proporcional a ψ, porque M' es invariante. Resto un múltiplo de G y queda G'' interior.
2. G''G'' ~ 2λT y es interior, luego λ = 0. Por norma positiva, λ es proporcional a ‖G''‖²: G'' = 0.
3. De peso 1 y 1/2 quedan corrientes interiores. Sin anomalía necesitan nivel cero o negativo; con normas positivas, son cero.
4. Los totales 26 y 15 salen de la suma con los fantasmas (libro).

## 2. Los casos del encargo

| Caso | Veredicto | Tipo |
|---|---|---|
| k = 0 | solo T | deducido |
| k = 1 | T y una G, única | deducido |
| **k = 2 o más** | cae. Con dos copias de ψ, G₁² − G₂² = T_ψ₁ − T_ψ₂: *dos energías* | deducido; ejemplo por código |
| Peso 1/2 o 1 | no tocan S⁰ⁱ, y en M positivo son cero. S mismo como ligadura pide nivel negativo | deducido |
| **N = 2** | pide emparejar posiciones: dos tiempos. Fuera de T1. Coste 0, contenido 0 | conocido |
| **Tipo W, peso 5/2 o más** | *no excluido por este camino* | abierto, sección 3 |

**Contraejemplos a «la ligadura es G» como frase literal (R14603).**

- *Berkovits y Vafa* ([hep-th/9310170](https://arxiv.org/abs/hep-th/9310170), resumen): la cuerda bosónica se escribe como caso particular de la de N = 1, y esta como caso de la de N = 2.
- *Espinores puros* ([hep-th/0001035](https://arxiv.org/abs/hep-th/0001035), resumen): la supercuerda de D = 10 sin G. Las ligaduras llevan índice de espinor y hay campos de norma no positiva (lectura mía).

Las dos rompen T1 o T3 y no cambian la cuerda. *El número de ligaduras no es físico. Lo son el coste, el nivel y el contenido.*

## 3. Lo que sobrevive, con nombre

**Falta demostrar (R14604):** *con k > 0 no hay un álgebra cerrada de ligaduras escalares, con alguna de peso 5/2 o más, que quite las normas negativas y dé otro lado.*

- Una ligadura de peso entero toca S⁰ⁱ₋₁|p⟩ con su modo cero, y tiene que llevarlo a un vector. Si solo hay X y S, la primera es S_{μν}∂Xᵘ∂²Xᵛ, **de peso 4**.
- Podría elegir un solo valor propio y descartar la combinación negativa. No tengo prueba en contra.
- También quedan fuera por hipótesis las de peso fraccionario (R14385 las quita con giros locales y gravitón), las que llevan índices y dos energías en una superficie.

**Regla de cuenta para cualquier lista que actúe con libertad (R14605).** *Aritmética exacta; la lectura física es heurística.* Cada ligadura de peso h suma al coste h(h − 1)/2 si es de peso entero y resta (2h − 1)²/8 si es semientero. Sale siempre contenido = 24 × coste. Con la regla transversal (R14460), 2 × coste + k + κ = 2:

| Ligaduras | Coste | Contenido | Sitio para k + κ | ¿Gravitón? |
|---|---:|---:|---:|---|
| T | 1 | 24 | 0 | sí |
| T, G | 1/2 | 12 | 1 | sí |
| T, dos G, J | 0 | 0 | 2 | no |
| T, peso 3 | 4 | 96 | **−6** | no |
| T, peso 4 | 7 | 168 | **−12** | no |
| T, peso 5/2 | −1 | −24 | 4 | no |

1. *Añadir a T solo ligaduras de peso entero mayor que 1 pide un nivel negativo.*
2. La regla es necesaria, no suficiente: mezclas de pesos enteros y semienteros pueden volver a 1 o a 1/2. No las he recorrido.
3. **Las cuerdas W reales no actúan con libertad.** Usan un campo con carga de fondo, que rompe T1. [hep-th/9309125](https://arxiv.org/abs/hep-th/9309125) (texto): la W₃ equivale a cuerdas de Virasoro con costes 1, 15/16 y 1/2. Con sus acompañantes vuelven a contenido 24 (R14468). *No son un tercer lado.*

## 4. ¿Sobra el empujón local?

**Sí, si se aceptan T2 y T3 (R14606).** En los dos casos la parte propia del empujón es explícita: S^{ij}∂Xʲ + ψⁱG_int, de peso 2 y local. La *densidad* de core-local sale; no se pone.

**No es gratis.** Se cambia una frase por otra:

| Camino | Frase propia que queda impuesta | Qué excluye |
|---|---|---|
| Transversal | la parte propia del empujón tiene densidad | cualquier lado, sin mirar las ligaduras |
| Covariante | giro local para todo observador, y ligaduras de peso 2 como mucho con una sola energía | los lados con esas ligaduras |

*Basta una de las dos.* Son independientes en lo escrito aquí. Puente posible, sin demostrar: S^{i−} ya es local y usar X⁺ como reloj de la superficie no la extiende. Falla si al despejar las componentes sobrantes hay que integrar.

**De S^{ij} a S⁰ⁱ.** Un observador en movimiento llama giro a una mezcla: J¹² pasa a J¹² cosh η + J⁰² senh η. Si el giro es local para todos, el empujón también. Hace falta que todos usen *la misma superficie*. Eso es T2, y está impuesto.

## 5. El paso 1 con una sola lista

1. *Cuerda cerrada que interactúa poco, en espacio plano de al menos 4 dimensiones, con energías interiores separadas, un vacío y probabilidades positivas.*
2. *El gravitón es una de sus vibraciones y la toca en un punto.*
3. *La cuerda es una superficie, la misma para todos los observadores.*
4. *La superficie tiene una sola energía y ninguna regla de peso mayor que 2.*

**Entonces** cada lado es (coste 1, espín 0, contenido 24) o (1/2, 1, 12), y el segundo lleva una supersimetría de superficie, la única. Topes: 26 y 10.

*Alternativa:* quitar 3 y 4 y poner «cada lado se empuja punto a punto». Da la misma lista (R14463), y la supersimetría solo en D = 4 (R14466).

## 6. Qué cambiaría si hubiera otra ligadura (R14607)

Lo que no depende de la escritura es (coste, nivel, contenido) de cada lado. De ahí:

- **Tope de dimensiones:** 2 + contenido ÷ (1 + k/2). Con 24 y k = 0, 26. Con 12 y k = 1, 12 ÷ 3/2 = 8, y 8 + 2 = 10.
- **Gas de cuerdas a orden más bajo:** 1/T máxima = 2π√α′ × (√coste izquierdo + √coste derecho).

| Lados | 1/T máxima, en √α′ |
|---|---:|
| 24 y 24 | 4π = 12,57 |
| **24 y 12** | 2π(1 + 1/√2) = 10,73 |
| 12 y 12 | 2π√2 = 8,89 |

Otra lista daría otro número. *No es medible hoy.* Un lado de coste 0, como el de N = 2, no tiene torre de vibraciones.

## 7. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las cuatro frases de la sección 5 | IMPUESTO | – |
| Gravedad, relatividad | OBSERVADO | – |
| Con giro propio hace falta otra ligadura | DEDUCIDO | *a mano; código* |
| Es G, una sola, con k = 1 | DEDUCIDO bajo T1 a T4 | *a mano* |
| Densidad del empujón | DEDUCIDO bajo T1 a T4 | *a mano* |
| Peso 5/2 o más | NO EXCLUIDO | cuenta parcial |
| «Toda escritura lleva G» | FALSO | Berkovits–Vafa, espinores puros |
| Un álgebra cerrada con peso mayor que 2, k > 0 y otro lado | CONTRAEJEMPLO que lo tumbaría | no buscado en listas |
| D = 4, 1/6, primos 2 y 3 | NO SALE | – |

## 8. Comprobado y límites

- *Código (R14608):* estados físicos por nivel, con momento en la capa de masas. Sin normas negativas: 26 posiciones hasta nivel 2, y diez parejas con G hasta nivel 3/2. Con ellas: k = 1 solo con T (0, 1, 3, 7 en los niveles 0, 1/2, 1, 3/2); segunda copia (0, 1, 6, 18); parejas de los giros con término cúbico (0, 3, 18 hasta nivel 1). La comprobación es numérica, con tolerancia 1e-8; las cuentas de la sección 3 son exactas.
- Hasta nivel 3/2 el contenido total no interviene. *El código comprueba qué ligadura hace falta, no el 15.*
- *A mano, sin segunda derivación:* 1.1 a 1.3.
- El caso k = 1 solo está mirado en el sector con ψ de modos semienteros. Orden más bajo en la fuerza de la cuerda.
- Con proyecciones, los estados negativos de prueba son pares (χχ, S'u) y no se van con el signo.
- *Fuentes:* resúmenes, salvo fragmentos de texto de hep-th/9309125. Ramond y Schwarz, [Phys. Lett. B 64 (1976) 75](https://inspirehep.net/literature/3875) (resumen), clasificaron las álgebras con pesos 1/2, 1 y 3/2: es el antecedente natural. Búsqueda corta; no he encontrado publicada la forma con S⁰ⁱ, lo que no prueba nada.
- No se han ejecutado pruebas generales.

## 9. Propuestas para el registro

- **R14600** (symbolic): On one side with a local own spin of level k > 0, S^{0i}_{-1}|p> is a physical state of norm -k under the stress tensor alone, so a further constraint is needed
- **R14601** (symbolic): Among closed scalar constraints of weight at most 2 with one weight-2 current, D at least 4 and Euclidean-positive matter, only G = psi.dX + G_int removes it, and closure forces k = 1
- **R14602** (symbolic): Under the same hypotheses a second supercurrent, weight-1 and weight-1/2 constraints vanish: the sides are (T; 26) and (T, G; 15), that is content 24 with cost 1 or 12 with cost 1/2
- **R14603** (literature): The constraint algebra is not physical (bosonic in N=1 in N=2 strings; pure spinors); cost, level and content are
- **R14604** (conjecture): No closed scalar constraint algebra with a current of weight 5/2 or more gives another side with a graviton; with X and S alone the first bosonic candidate is S_{mu nu} dX^mu d^2X^nu, weight 4
- **R14605** (symbolic arithmetic, heuristic reading): Constraints acting freely give a = sum h(h-1)/2 (integer h) - sum (2h-1)^2/8 (half-integer h) and content 24a; adding only integer weights above 1 to T would need k + kappa < 0
- **R14606** (symbolic): Under R14602 the own part of the boost is the explicit weight-2 density S^{ij} dX^j + psi^i G_int, so its locality is deduced
- **R14607** (literature, symbolic): The presentation-independent consequences of the sides are the ceiling 2 + c/(1 + k/2) and the limiting temperature 1/T = 2 pi sqrt(alpha') (sqrt a_L + sqrt a_R)
- **R14608** (numerical): Count of negative-norm physical states up to level 3/2 (2 for the bosonic side) for six choices of fields and constraints

Dependencias: R14601 de R14600; R14602 de R14601; R14605 de R14460; R14606 de R14602; R14607 de R14463. Enmienda propuesta a R14525 y R14528: la densidad del empujón se deduce por el camino covariante con ligaduras de peso 2 como mucho. Quedan libres R14609 a R14619.

## 10. Siguiente paso

Cerrar la raíz del paso 1 con la lista de la sección 5. Para otro modelo, una sola cosa: *atacar 1.2, pasos 3 a 6.* No abrir una búsqueda de álgebras W. El 4 se decide en el interior, no aquí.

**Mapa:** ninguna cuerda cambia de estado.

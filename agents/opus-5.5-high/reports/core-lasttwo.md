**Decisión en 4D que cambia: una de las dos últimas frases del paso 1 se deduce. «La gravedad no lee un segundo giro» ya no se impone. «Las cuerdas se unen en un punto» se queda como premisa, y no es nueva: es la premisa 2 de core-law, pero su parte 2b y 2c, no la 2a.**

- **Eslabón de la ley:** el paso 1, el 24 y el 12 sin la premisa 3.
- **Impuesto:** siete frases sobre la cuerda (sección 4). Dos más se extrapolan de lo medido.
- **Deducido, con esas hipótesis:** P5′, y también el tirón igual sobre el giro. El peso 6 − 3A de la unión, confirmado por otra vía.
- **Seguir o cerrar:** se cierra. No hay más pasadas sobre el paso 1, salvo una lectura de Astra.

# core-lasttwo: ¿se pueden deducir las dos últimas frases del paso 1?

> **Nota del 31 de diciembre de 2026, integración 96.** La ley en vigor es ya la cuarta edición, [core-law](core-law.md) (R15200); la tercera está entera en [core-law3](core-law3.md). El paso 1 de 1.2 es ahora R15506, con R15505 como condición suficiente; lo de la sección 5 está en esa edición.

> **Nota del 31 de diciembre de 2026, integración 95.** **Correcciones:** el paso 1 de 1.2 falla entre dos sectores con un gravitón cada uno, 1 − 1 = 0, y se repara dentro de cada uno (R15320). Que nada sin masa gire 3 o más no hace falta suponerlo (R15321). Astra ha leído 1.2: que el residuo del choque de frente se pueda invertir es una condición suficiente, aún sin deducir. *Sección 4:* sin la 9 la prueba no excluye 6 + 6, pero lo excluye su propio giro 3/2 (R15363). No usar R15244 para decir que la 12 «no es nueva».

> **Nota del 31 de diciembre de 2026, integración 94.** Registrado como R15240 a R15247. Programa repetido, misma salida. *R15240 y R15241 entran como heurísticos, por debajo de lo propuesto:* el programa no comprueba 1.1 ni 1.2, pasos 1 a 3, y nadie más los ha leído. **Los dos pasos más débiles:** que la matriz del choque se pueda invertir (1.2, paso 1) y que lo que hay en el punto de unión no dependa del momento (2.2, paso 4). El texto de la sección 5 está ya en [core-law4](core-law4.md).

## Una página para el propietario

**La pregunta.** El 24 y el 12 salen de cómo tira la gravedad de las cuerdas pesadas. Quedaban dos frases puestas a mano. ¿Sobran?

**Frase 1: «la gravedad no lee un segundo giro». Sobra.** Supón que hay otro giro T que se conserva en los choques.

1. Dos cuerdas pesadas iguales chocan de frente y salen en otra dirección. El total de T no puede cambiar.
2. Pero un T de esa clase *depende de la dirección de vuelo*. En el ejemplo más pequeño, con momento igual a la masa, el total vale 2 si vuelan por un eje y 2 × √2 = 2,83 si vuelan por otro.
3. Para no depender, tendría que valer lo mismo visto por todos. La relatividad obliga entonces a que un cuadrado sea negativo. *Solo queda T = 0.*

La gravedad pone lo que falta: toda pareja de cuerdas choca, porque la gravedad tira de todas. *Y basta que haya un número finito de cuerdas de cada masa;* da igual que haya infinitas masas.

**Frase 2: «las cuerdas se unen en un punto». Se queda.** Decir que la gravedad *quieta* toca en puntos no basta. La cuerda 6 + 6 lo cumple y no se une así. Hace falta decirlo para cualquier velocidad. *Eso ya estaba en la ley:* cada cuerda se representa en un punto de la superficie, y el camino no importa.

**Una cuenta que nadie había repetido.** Cuánto pesa el punto de unión:

> peso = 6 − (sitio izquierdo + sitio derecho) ÷ 8

| Lados | Cuenta | Peso |
|---|---|---:|
| 24 + 24 | 6 − 48/8 | 0 |
| 24 + 12 | 6 − 36/8 | 3/2 |
| 12 + 12 | 6 − 24/8 | 3 |

*Sale igual con cadenas de bolas y muelles,* sin usar ninguna fórmula de cuerdas.

**¿Se ha ido la premisa 3?** *No del todo.* El giro y el empujón ya no se ponen a mano. Lo que queda de ella está en dos frases: un observador rápido ve la cuerda como una suma de trozos, y las cuerdas se unen en un punto. *Eso es lo que quiere decir «cuerda»,* y nadie lo ha medido.

**Confianza:** *la frase 1, demostrada a mano con hipótesis; el peso, por código y a mano. Un autor, sin revisar.* No explica el 4 ni el 1/6.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15240 a R15247, propuestas. Programa: [core_lasttwo.py](../scripts/core_lasttwo.py), dos segundos; salida: [core_lasttwo.txt](../data/core_lasttwo.txt). Leídos sin fusionar: core-review18 (35dbbd70) y core-law4 (84fc42ce). No reclamo novedad: la sección 1 es el argumento de Coleman y Mandula, reducido a lo que hace falta aquí.

**Notación** de core-partner. J = giro total. H = todas las cuerdas de una misma masa M, N estados. A = suma de los dos costes. C = suma de los dos contenidos. a, b = lados.

## 1. P5′ se deduce (R15240 a R15242)

### 1.1 De dónde sale T′

El gravitón blando acopla como (ε·p)² + (ε·p) ε_μ q_ν T^{μν}, con T = J + T′. T′ no cambia el momento, mezcla solo cuerdas de igual masa, y gira como un tensor antisimétrico.

En un choque con un gravitón blando de más, el trozo sin polo N^{μν} es *simétrico*. Cambiar ε en ε + q no debe notarse. A primer orden:

    Σ (p^ν ∂^μ + ½ S^{νμ} + ½ T′^{νμ}) 𝒜 + N^{μν} = 0

La parte antisimétrica no contiene N. La parte de J es cero por relatividad. Queda **Σ T′ 𝒜 = 0: T′ se conserva en todo choque.** Es la cuenta de arXiv:1406.6987 con un T cualquiera; la extensión a cuerdas pesadas la hago yo.

### 1.2 Por qué es cero

Tomo dos cuerdas de H que chocan y dan otras dos de H. Sea B una componente de T′, por ejemplo la 12.

1. **El choque no pierde información.** Cerca de la dirección de salida igual a la de entrada, el choque es (tirón de la gravedad)/t × *la identidad* en H ⊗ H. Los demás intercambios sin masa crecen menos con la energía: s² la gravedad, s la luz, constante el dilatón. Luego el determinante de la matriz del choque no es cero ahí. A orden árbol es una función con solo polos: *no es cero en casi ningún ángulo.*
2. **Entonces B(p₁) + B(p₂) y B(p₁′) + B(p₂′) tienen los mismos valores propios,** y la misma suma de cuadrados.
3. La traza de B(p) es cero: con un solo vector p no se hace un tensor antisimétrico. Queda que *f(p₁) + f(p₂) se conserva*, con f(p) = traza de B(p)².
4. La relatividad solo permite f = α + β p_⊥², con p_⊥ la parte de p en el plano 12. De frente, 2α + 2β k² sen²θ no puede depender de θ: **β = 0.**
5. Queda α (η^{μμ} η^{νν}). Para la componente 12 da +α; para la 01 da −α. Las dos son trazas de un cuadrado hermítico con normas positivas: no son negativas. **α = 0 y T′ = 0.** ∎

| Hipótesis | ¿Está ya en la lista? |
|---|---|
| relatividad de los choques, orden árbol, D ≥ 4 | sí |
| normas positivas | sí |
| número finito de cuerdas *de esa masa* | sí: energías del resto separadas |
| la gravedad tira de H, a orden cero, según su momento | sí: 2a, o la 9 |
| un solo gravitón, y nada sin masa de giro mayor que 2 | lo primero sí; lo segundo lo doy por bueno: su intercambio crecería más que s² |

**No añade nada a la lista.** *Y quita algo:* P5 se queda en su orden cero. El tirón igual sobre el giro, que core-partner extrapolaba, es consecuencia.

### 1.3 Contraejemplos mínimos: qué hace cada hipótesis

| Si quito | Aparece un T′ |
|---|---|
| finitas por masa | infinitas cuerdas de igual masa con un índice de sobra, en una representación unitaria del grupo de Lorentz. T′ gira ese índice y se conserva: α ≠ 0 |
| normas positivas | cuatro copias con un índice de vector que no toca a nadie: α ≠ 0 |
| que haya choques | partículas libres: el giro propio de cada una se conserva por separado: β ≠ 0 |

**El de core-review18,** dos cuerdas pesadas con T′ fuera de la diagonal, *cae en cuatro cuerdas*. Con una cuerda sin giro y otra de dos índices, el valor propio de T′¹² es √(1 + p_⊥²/M²). Con k = M, el total pasa de 2 a 2√2 al cambiar la dirección.

**6 + 6 como control.** El lema dice que su segunda combinación de círculos, si se conserva, es una carga sin índices y no un segundo giro. *Sus choques no se conocen: no hay más control que ese.*

### 1.4 La otra vía del encargo: «si es cero en lo que no pesa, es cero en todo»

*No basta.* Si T′ = 0 en las cuerdas sin masa, T′ mata las combinaciones pesadas que se hacen *de una en una* con ellas. **Pero no toda cuerda pesada se hace así.** Contraejemplo: el espinor de SO(32) en la cuerda heterótica de 10 dimensiones, estable (Sen, hep-th/9808141). Solo se produce en pareja. El argumento de 1.2 no necesita esa frase.

### 1.5 Coleman y Mandula, y la infinidad de cuerdas

He abierto Pelc y Horwitz, hep-th/9605147, que lo escribe en cualquier D ≥ 4 con prueba. Sus hipótesis: Lorentz, partículas *con masa*, un número *finito* de tipos, generadores con núcleo, amplitudes analíticas en s y t, y choques elásticos no nulos. **Tal como está no vale para la cuerda:** excluye lo que no pesa y pide un número finito de tipos en total. Su sección 4 dice que lo segundo se pide sobre todo por la parte que trata cargas que *cambian* el momento, y que quizá se pueda quitar. *T′ no lo cambia,* y para eso basta 1.2.

### 1.6 ¿Y «la gravedad es geométrica»? (R15242)

arXiv:1706.00759, introducción y sección 2: cualquier masa y giro, orden árbol, cualquier D. El gravitón entra al cambiar derivadas por derivadas covariantes; a primer orden solo lleva el generador J de los giros locales.

| | |
|---|---|
| ¿Da P5′? | *Da lo que se usa:* la gravedad lee J. No dice que no exista un segundo T′; si existiera, J y J + T′ servirían igual para acoplar |
| ¿Más débil o más fuerte? | **Más fuerte como hipótesis.** Pide una acción que respete todo cambio de coordenadas. Aquí basta la relatividad de los choques |
| ¿Dilatón? | es un campo más; no cambia el primer orden del gravitón |
| ¿Campo B? | lee la diferencia de giros entre lados, S − S̄. *No es un segundo giro conservado:* su trozo sin polo es antisimétrico y paga la diferencia. En el gravitón es simétrico y no puede |

**Cierra el segundo hueco de core-law4:** el giro que lee la gravedad *es* el que medimos, porque no hay otro.

## 2. P3 es 2b y 2c, no 2a (R15243, R15244)

### 2.1 Qué añade q⁺ pequeño y no nulo

Con q⁺ = 0 el gravitón solo mide el momento. El primer orden en q⁺ mide el giro y el empujón. *¿Se puede llegar de uno a otro?*

| Herramienta | ¿Basta? |
|---|---|
| Empujar a lo largo del vuelo | **no.** Multiplica todas las p⁺ por lo mismo; q⁺/p⁺ no cambia, y 0 sigue siendo 0 |
| Relatividad completa | da el *valor* del primer orden, F·J, para cada cuerda. *No dice que se lea en un punto* |
| Analiticidad de tres cuerdas | **no.** El valor ya es un polinomio en q |

**Contraejemplo mínimo: 6 + 6** (R15005). Llena grupos de giro completos, así que sus choques gravitón + H + H, hasta primer orden, están fijados por la relatividad y son analíticos. Cumple 2a y P2. *Su empujón no está repartido punto a punto* (3 donde se pide 2, R15185). **P3 no sale de 2a.** *Sus choques de cuatro cuerdas no están comprobados:* es contraejemplo a la deducción, no una cuerda buena.

*Más allá del primer orden:* sumar a una sola masa un acoplo del gravitón con dos potencias de q es relativista, analítico y no toca 2a ni P5. Rompe la unión en un punto y solo lo nota un choque de cuatro.

### 2.2 De 2b y 2c a P3

core-law, 2b: *cada* cuerda tiene un representante local. No pone límite al momento, y el gravitón es una cuerda. 2c: el camino no importa. *core-review18 comparó P3 solo con 2a.*

1. La unión de tres cuerdas es la función de tres representantes en la esfera, y no depende de las coordenadas.
2. Uso ρ = Σ p⁺_r ln(z − z_r). La superficie son tres cilindros planos de longitud p⁺_r.
3. dρ tiene 3 polos en la esfera; luego tiene 3 − 2 = **1 cero**. *Ahí, y solo ahí, se unen.*
4. Fuera de ese punto los campos se propagan libres. Lo que se añade vive en el punto y no depende de q: nada en un lado de 24; la regla G, de peso 3/2, en uno de 12.

*Estado:* argumento a mano. Para la cuerda de 24 + 24 la equivalencia está en arXiv:0909.4675, sección 2. *Para el lado de 12 solo he abierto el resumen de arXiv:0911.3704.*

**Veredicto.** Con la superficie de core-law (1c, 1d, 2b, 2c y 4), P3 es consecuencia: *premisa 2, nada nuevo.* Con un solo observador rápido no hay representantes ni fantasmas, y P3 es la manera de escribir 2b y 2c. **Allí se queda como premisa.** *Al revés no vale:* P3 no da 2b entera. La frase aparte para 12 + 12, «con un mismo signo», no la he mirado.

### 2.3 Y con 2b, ¿qué pasa con la premisa 3? (R15245)

En la clase covariante, el representante del gravitón a primer orden en q es

    ε·∂X ε·∂̄X (1 + iq·X) + K ε·∂̄X + ε·∂X K̄

con K de peso (1, 0) y K̄ de peso (0, 1), campos locales del resto. Por P5, ahora deducido, K₀ + K̄₀ lee el giro propio, *con todas las componentes, también las 0i.* Es la parte central de la premisa 3. Ya lo decían R14521 y R14625; faltaba saber que T = J.

**Hueco:** la igualdad vale sobre las cuerdas físicas. La prueba antigua del paso 1 usa el álgebra de S sobre *todos* los campos. No lo cierro. *En el cono de luz el hueco no existe,* porque allí todo es físico: por eso el camino bueno es el de core-partner.

## 3. El peso de la unión, 6 − 3A, confirmado (R15246)

**A mano, sin el mapa de Mandelstam.** Llamo l₁, l₂, l₃ a las longitudes.

1. La relatividad a lo largo del vuelo pide que el elemento de la unión vaya como 1/√(l₁l₂l₃): grado −3/2.
2. La unión puede ocurrir en cualquier punto de la cuerda. Con estados normalizados eso da √(l₁l₂l₃): grado +3/2.
3. El operador del punto tiene que dar −3: **su peso total es 3.**
4. Unir es intercambiar dos trozos. Un intercambio de dos copias de contenido c pesa c/24 × (2 − 1/2) = c/16. Un operador extra de peso H en la superficie lisa cuenta H/2, porque el punto se rodea dos veces.
5. C/16 + H/2 = 3, luego **H = 6 − C/8**. Con C = 24A, **H = 6 − 3A.** ∎

*Control:* en hep-th/9703030 el operador de la supercuerda pesa (3/2, 3/2) en la superficie base: total 3.

**Por código, sin superficie.** Tres cadenas cerradas de bolas y muelles, una posición, solape de los estados más bajos:

| | Sale | Esperado |
|---|---:|---:|
| grado al doblar las longitudes | −0,125000 | −1/8 |
| 24 posiciones | −3,0000 | −3: no queda nada para el punto |
| potencia de l₁l₂l₃ con el total fijo | −0,04168 | −1/24 |

**Precisiones.** *La forma primitiva es 6 − C/8,* con contenidos; pasar a costes usa c = 24a. Solo sale la *suma* de los dos lados. Supone que el punto no sabe las longitudes. *El camino de core-partner, 1.2, no usa este peso:* solo lo usan R15083 y R15086.

## 4. La lista final del paso 1 (R15247)

| | Condición | Marca |
|---|---|---|
| 1 | cuerda cerrada | IMPUESTO |
| 2 | interactúa poco | IMPUESTO |
| 3 | espacio plano, igual en todas partes, un tiempo, D ≥ 4 | EXTRAPOLADO |
| 4 | lo pequeño va aparte, con energías separadas y un vacío | IMPUESTO |
| 5 | probabilidades positivas, también dentro | IMPUESTO |
| 6 | la gravedad es una vibración suya | IMPUESTO |
| 7 | los choques son relativistas, y la gravedad tira de toda cuerda según su momento | EXTRAPOLADO |
| 8 | P2: un observador rápido ve una suma de trozos, longitud = p⁺ | IMPUESTO |
| 9 | P3: se unen en un punto, para cualquier p⁺ | IMPUESTO |
| – | P5, primer orden: tirón igual del giro | *deducido*, 1.2 |
| – | P5′: sin segundo giro | *deducido*, 1.2 |
| – | giro y empujón repartidos por lados | *deducido*, R15080 a R15082 y R15180 |

**Cuenta: 0 observadas en la cuerda misma, 2 extrapoladas, 7 impuestas.** *La 3 y la 7 se observan en 4D a baja energía,* y se llevan a cuerdas pesadas y a otras D. Lo «orientado», la antipartícula, el lazo y los quarks trabajan después del paso 1.

**¿Se ha ido la premisa 3?** *Se ha ido lo que ponía a mano* sobre el giro. **Lo demás está escondido en la 8 y la 9:** «longitud = p⁺» es relatividad a lo largo del vuelo dentro de la superficie, y «un punto» es localidad. Las dos hacen falta: sin la 9 pasa 6 + 6; sin la 8 no hay superficie, y una partícula puntual cumple el resto. *No conozco nada más débil que siga siendo una cuerda.*

## 5. Texto para core-law4

**Condición 10.** Quitarla de la lista de impuestas y poner debajo de la tabla:

> *Deducido, antes impuesto (R15240, R15241):* la gravedad no lee un segundo giro. Un segundo tensor conservado tendría que ser cero, por la 2, la 3, la 5, la 7, la 9 y las energías separadas de la 4: basta un número finito de cuerdas de cada masa. No hace falta suponer que la gravedad es geométrica. A mano, un autor.

**Condición 9.** Su última parte pasa a ser consecuencia:

> los choques cumplen la relatividad con cualquier masa, y la gravedad tira de toda cuerda según su momento. *Que tire igual del giro se deduce.*

**Condición 12.** Marca: «impuesto». Quitar «en estudio» y añadir:

> No sale de que la gravedad quieta toque en puntos (2a): 6 + 6 lo cumple y no se une así. Es 2b y 2c de la tercera edición, vistas por el observador rápido. *No es una premisa nueva.*

**Recuento:** 12 condiciones, 9 impuestas y 3 extrapoladas. En su sección 1.1 «**La 12 pide más que la 2a de hoy**» es cierto, y se completa con «pero no más que 2b y 2c». R15206 queda contestada: *sí, y con menos que la covariancia general.* En su sección 2.2, donde dice «gracias a la condición 10», poner «gracias a R15241».

## 6. Fuentes abiertas

| Fuente | Leído |
|---|---|
| [hep-th/9605147](https://arxiv.org/abs/hep-th/9605147) | enunciado, parte de la prueba y sección 4 |
| [1406.6987](https://arxiv.org/abs/1406.6987) | sección del gravitón: N simétrico, y la conservación a cada orden |
| [1706.00759](https://arxiv.org/abs/1706.00759) | resumen, introducción y parte de la sección 2 |
| [hep-th/9808141](https://arxiv.org/abs/hep-th/9808141) | introducción |
| [hep-th/9703030](https://arxiv.org/abs/hep-th/9703030) | el peso del vértice |
| [0909.4675](https://arxiv.org/abs/0909.4675) | parte de la sección 2, caso crítico |
| [0911.3704](https://arxiv.org/abs/0911.3704) | *solo el resumen* |

*Coleman y Mandula, 1967, no lo he abierto.*

## 7. Límites

1. Un autor, misma línea. Nadie ha leído 1.2.
2. *Los pasos que hay que atacar:* 1.2, paso 1 (el determinante), y 2.2, paso 4 (que lo del punto no dependa de q).
3. Todo a orden árbol. D = 3 queda fuera: allí un vector sí da un tensor antisimétrico.
4. El programa comprueba la covariancia de los pasos 4 y 5 en D = 4, el ejemplo, la tabla de pesos y las cadenas. *No comprueba 1.1, ni 1.2 pasos 1 a 3, ni la sección 2.*
5. No he rehecho la lista de 69 operadores ni el cierre.
6. Ejecutado: `core_lasttwo.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

- **R15240** (symbolic, by hand): At tree level a first-order soft graviton coupling with J + T' on particles of any mass requires T' to be conserved in every collision, because the pole-free part is symmetric; for the B field that part is antisymmetric, so the difference of the two sides' spins is not conserved
- **R15241** (symbolic, by hand with hypotheses; covariance step by code): P5' is deduced: a conserved antisymmetric tensor charge that commutes with momentum vanishes on every mass level, given D >= 4, Lorentz invariant tree collisions, positive norms, finitely many states of that mass and the leading pull of gravity, which makes the collision matrix invertible; infinitely many masses do no harm
- **R15242** (heuristic): "Gravity is geometric" (arXiv:1706.00759) gives what step 1 uses but is a stronger hypothesis than the relativity of collisions; with R15241 the turn read by gravity is the measured one, which answers R15206
- **R15243** (heuristic): P3 does not follow from premise 2a, relativity and analyticity of three strings; the 6 + 6 spectrum of R15005 is the smallest counterexample to that deduction, its four-string collisions being unknown
- **R15244** (heuristic): In the covariant class P3 is the light-cone form of premises 2b and 2c of core-law at any momentum: the map with lengths p+ has exactly one joining point; with only one fast observer it stays a premise
- **R15245** (heuristic): In the covariant class the graviton's local representative at first order in momentum gives local own spin with all components on physical strings; equality on all surface fields is not shown
- **R15246** (symbolic; numerical check to 1e-6): Second derivation of R14940: the joining weighs H = 6 - C/8 = 6 - 3A in total, from the boost along the flight and the exchange weight c/16; overlaps of closed chains give degree -1/8 per position
- **R15247** (heuristic): VERDICT: step 1 rests on nine conditions, seven imposed and two observed in 4D and extrapolated; premise 3 is no longer put by hand for spin and boost, and what is left of it sits in "length = p+" and "strings join at one point"

Dependencias: R15241 de R15240; R15242 de R15241 y R15202; R15243 de R15005 y R15185; R15244 de R14792; R15245 de R15241, R14521 y R14625; R15247 de R15082, R15187, R15241 y R15244. Libres: R15248 a R15259.

**Correcciones propuestas**

- **R15181 y R15187:** quitar P5′ de las hipótesis; ver R15241.
- **R15080 a R15082:** de P5 basta el orden cero.
- **R15186 y core-review18, 2.5:** «P3 pide más que 2a» es cierto; añadir «y está en 2b y 2c».
- **R14940:** añadir «forma primitiva 6 − C/8», y segunda derivación en R15246.
- **R14521:** T = J ya no es un supuesto.

## 9. Siguiente paso

Que Astra lea 1.2, sobre todo el paso 1: *¿puede ser cero el determinante del choque en todos los ángulos aunque la gravedad tire de todos?* **Este es el último informe sobre el paso 1.** El sitio queda libre para otro eslabón de la ley.

**Mapa:** ninguna cuerda cambia de estado.

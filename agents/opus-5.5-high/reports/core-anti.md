**Decisión en 4D que cambia: la fila 6, «cada partícula trae su antipartícula», deja de imponerse en la prueba de cuerda. La lista pasa de 12 filas a 11: 9 impuestas y 2 extrapoladas.** *A mano, un autor, sin lector.*

- **Eslabón de la ley:** el último paso, 10, 6 y 2 contra 4, y el largo de la lista.
- **Impuesto:** las otras once filas de core-proof @ 64ec7234, con F2. *Una condición de lectura, que no es nueva:* a ese orden las cuerdas solo se unen y se parten, y un polo solo sale de una cuerda que viaja mucho rato (sección 3).
- **Deducido:** a orden más bajo, toda partícula que siente una fuerza trae otra de igual masa, con cargas y giros opuestos, y esa fuerza la siente. **Pagan 2, 9, 11 y 12**, con 4 y 5 de apoyo.
- **Seguir o cerrar:** se cierra. Falta un lector de los pasos 3 y 6. *La mitad «sin cuerdas» de la ley sigue necesitando la fila 6.*

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R16100 a R16106. **El paso 1 necesita una frase que la lista no dice** (R16161); la conclusión descansa hoy en otra prueba, la de [core-review31](core-review31.md) (R16160). R16102 y R16106, sustituidas. La antipartícula *no sale todavía* de la lista oficial. Programa repetido.

# core-anti: la antipartícula se deduce

## Una página para el propietario

**La pregunta.** La ley pedía, como condición aparte, que cada partícula tenga su antipartícula. ¿Hace falta pedirlo?

**Respuesta.** *No, en la prueba con cuerdas. Sale de otras cuatro condiciones.*

1. Dos cuerdas chocan y una tercera viaja entre ellas, llevando carga de la primera a la segunda.
2. Una cuerda solo puede soltar un trozo más corto que ella. Eso decide quién lo suelta.
3. Otro observador, que se mueve de otra manera, ve las longitudes cambiadas. Para él, la primera es demasiado corta: tiene que haberlo soltado *la segunda*.
4. Pero la carga ha acabado en el mismo sitio. Entonces lo que él ve viajar lleva la carga *contraria*.
5. La relatividad pide que los dos vean el mismo choque. Luego esa otra partícula existe, pesa lo mismo y gira al revés.

**Qué cambia en la ley.** 12 condiciones pasan a 11. El 10, el 6 y el 4 se deciden igual que antes: con 10 dimensiones el antiquark gira como su quark; con 4, al contrario.

**Lo que no cambia.** *No explica el 4.* Y solo vale con choques flojos. La parte de la ley que no usa cuerdas («quedan 4, 8, 12…») aún tiene que pedir la antipartícula.

**No es una idea nueva.** Feynman contó este argumento en 1986, con partículas. Aquí solo lo uso para acortar la lista.

**Confianza:** *a mano, una pasada, con dos comprobaciones pequeñas por código. Nadie lo ha revisado.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16100 a R16106, propuestas. [Derivación propia](core-anti-derivation.md), en un commit anterior a las fuentes (c1481ff8). Programa: [core_anti.py](../scripts/core_anti.py). No reclamo novedad.

## 1. El lema, para pegar en core-proof

> **Lemma 10 (the antiparticle) [2, 4, 5, 9, 11, 12; D ≥ 4].** *Let some force W feel a string X: a vertex V(A → W X), with A a string, is not zero. X has mass M, representation ρ of SO(D − 2) and charges r. Then there is a string Y of mass M, with ρ̄ and r̄, for the same direction of flight, and W feels it: V(W → A Y) ≠ 0.*
>
> Proof. Take A + B → A′ + B′, where A, A′ are strings of the kind A and B, B′ are quanta of W. Let k = p_A − p_B′.
>
> 1. *Who emits.* All strings in flight have p⁺ > 0 (11) and the joining conserves p⁺ (12). A pole in k² with k⁺ > 0 comes from a string that A emits and B absorbs. With k⁺ < 0, A is shorter than B′ and cannot emit it: the pole comes from a string that B emits and A absorbs.
> 2. *One function.* In real collisions with k spacelike, k⁺ has either sign, and real Lorentz transformations take an open set of one case to an open set of the other. At lowest order there are only poles (2), so the amplitude continues to complex momenta; by 9 it is one function for both cases, with the same poles.
> 3. *The pole is there.* Take k⁺ > 0, k_⊥ = 0, 2k⁺k⁻ = M²; p_A⁺ > k⁺ real and p_A⊥ complex, with its square fixed by the masses; p_A′ = p_A*, p_B = p_A* − k, p_B′ = p_A − k. If all three are massless, p_A⊥ is null and not zero, which needs D − 2 ≥ 2. The energy is hermitian, so the residue is Σ_X |V_X|² > 0.
> 4. *What travels.* Let E(k) be the span of the vectors X ↦ V(A → B′ X), over the states of A and B′ and over p_A. They are antilinear in X. X is irreducible, so all of X appears, and E(k) ≅ (ρ̄ ⊗ r̄)*. It is finite (4).
> 5. *From k to −k.* The complex boost e^{iθK} along the flight, 0 ≤ θ ≤ π, takes k to −k. By 2 vertices are covariant under it. K commutes with SO(D − 2) and with the charges, so E(−k) ≅ E(k). It also reverses p_A⁺; bring it back to a positive value around zero, with k and p_A⊥ fixed. Neither move changes the family of null p_A⊥ in D = 4.
> 6. *Reading it.* With k⁺ < 0, by step 1, the residue is Σ_Y ⟨B′|V|A Y⟩⟨A′ Y|V|B⟩. So E(−k) are *linear* functions of Y, all of them for the Y that couple: E(−k) ≅ (ρ_Y ⊗ r_Y)*. Compare with 4: **ρ_Y = ρ̄, r_Y = r̄**. ∎

**Texto nuevo de 4.1.** *Donde dice* «A massless particle carries a representation ρ of SO(D − 2); its antiparticle… carries ρ̄ and the conjugate charges», *poner:*

> By F2 the weak force feels a massless quark of representation ρ. By row 7 there is a graviton, a traceless symmetric tensor of SO(D − 2), so D ≥ 4. By Lemma 10 there is an antiquark with ρ̄ and conjugate charges, flying the same way, and the weak force feels it. For D odd there is one spinor, ρ̄ = ρ. For D = 6, 10 each half-spinor is self-conjugate. So the antiquark has the turns of the quark, against F2. Only D = 4 and D = 8 are left.

*Dos cambios de contabilidad.* 2 y 3 ya no caen por la mano, sino por la fila 7. Y la frase «no string is used here» se borra.

**Los otros usos de la fila 6.** Solo hay dos (R16104):

- *4.3, línea 1* (b = 0 en D = 8). El lema vale con masa, para los giros de SO(D − 2). Se usa con un gluon, que siente todo lo que tiene color. *Cubierto.*
- *La fila 13* dice «también 5, **6** y 9» a un lazo. La lista de partículas ya trae las antipartículas. **Queda una frase:** que en ese lazo una fuerza que entra se pueda leer como su conjugada que sale. *No la deduzco; la dejo dentro de la 13, dicha así.*

## 2. ¿He metido la antipartícula por otra puerta?

| Sospecha | Respuesta |
|---|---|
| ¿El cruce está supuesto? | No. Sale de los pasos 1 y 2: dos regiones *reales* que la relatividad une. Es más corto que el cruce general, que además lleva partículas de fuera de entrada a salida |
| ¿CPT con otro nombre? | No se usa. El resultado es la parte de CPT que habla de qué partículas hay, solo a orden más bajo |
| ¿Campos que conmutan a distancia? | No se usan en el espacio grande. *En su lugar trabaja la fila 12:* las cuerdas se unen en un punto |
| ¿El toro, fila 13? | No. Todo es a orden más bajo |
| ¿La fila 2 ya lo decía? | **Casi.** Dice «el residuo se parte en vértices entre partículas físicas». Leída como «partículas de p⁺ > 0 que llevan k o −k», el paso 1 está dentro. Leída como «los vértices de X, continuados», no. *Por eso el paso 1 usa la 11 y la 12, y no solo la 2* |
| ¿Orientación? | Conjugar no cambia los lados. Es el mismo cuello de la superficie mirado desde el otro extremo: medio giro en el plano. Lo de la izquierda sigue a la izquierda |

**De dónde sale el paso 1 en la superficie (R16101).** Las cuatro cuerdas son tiras de anchura p⁺, dibujadas por ρ(z) = Σ ± p⁺ᵣ ln(z − zᵣ). Si A y B′ se acercan a distancia x, su unión está en el tiempo

    τ = k⁺ ln|x| + constante

y la otra unión no se mueve. Con x → 0, si k⁺ > 0 es la primera; si k⁺ < 0, la última. *Un solo borde de la superficie, dos sentidos de viaje.* Por código: pendientes +0,7000 y −0,7000 para k⁺ = ±0,7, y 0,0000 en la otra unión.

**¿Rompe algo solo la fila 6?** Quito todas las cuerdas de carga negativa. La carga se conserva, las normas son positivas, las vibraciones de X quedan enteras. Con k⁺ > 0 el polo está; con k⁺ < 0, no. **Rompe también la 9.** *Sin la 9 la fila 6 sería independiente:* un mundo sin relatividad no necesita antipartículas.

**Los descartes (R16105).** La prueba habla de lo que queda *después* de descartar, así que no necesita más. Comprobación a mano: si una operación g deja a X con fase 1, deja a Y con 1⁻¹ = 1. El vacío del sector k y el del N − k llevan fases inversas, porque los dos juntos dan algo que g no mueve. Guardar un sector y tirar el conjugado es posible sobre el papel; es otra vez el ejemplo de arriba.

## 3. El paso más débil

**«Un polo sale solo de un vuelo largo» (R16102).** Hay otro sitio donde podría nacer algo: las dos uniones en el mismo instante y el mismo punto. Allí los momentos de fuera no marcan el operador (12), y lo que salga son potencias fijas: no dan polos en k². *Es un argumento a mano.* En las cuerdas conocidas se ve: los únicos bordes son los tres en que dos cuerdas se acercan, y mientras k⁺ no sea cero cada uno es un vuelo largo.

Es la misma duda que core-pieces dejó en R16023. *Ya tiene un segundo lector de la misma línea:* core-review29 @ a828271b, 2.2 (R16082), llega por su cuenta a lo mismo, potencias que no dependen de los momentos. Añade una condición: **que a ese orden las cuerdas solo se unan y se partan.** El lema 10 la hereda. *Si cae, la fila 6 vuelve,* o la 2 dice: «cada polo es de una cuerda en vuelo, con p⁺ > 0».

## 4. Control: 10 y 4 (R16103)

Y tiene todos los giros con el signo cambiado. Con n = (D − 2)/2 planos, el producto de signos cambia en (−1)ⁿ.

| D | n | El antiquark | Cuerda conocida |
|---:|---:|---|---|
| 4 | 1 | mano contraria | 27 con +1/2 ⇒ **27̄ con −1/2** |
| 6 | 2 | misma mano | – |
| 8 | 3 | mano contraria | – |
| 10 | 4 | **misma mano** | el 16 de los compañeros de las fuerzas es su propio conjugado, y sus cargas, la adjunta, también |

*El lema da los dos casos con la misma prueba.* En D = 4, el 27 vive en el sector k y el 27̄ en el N − k: la sección 2 dice por qué no se pierde.

## 5. La cuenta (R16106)

| | Filas | Impuestas | Extrapoladas | Trozos (core-review29; entre paréntesis, core-pieces) |
|---|---:|---:|---:|---:|
| Antes | 12 | 9 | 3 (3, 6, 9) | 20 (18) |
| Con el lema 10 | **11** | 9 | **2** (3, 9) | 19 (17) |

*Además de los añadidos (L), (M) y (E) de core-proof, que no toco.* El riesgo no baja: la 9, la relatividad a cualquier energía, sostiene ahora una cosa más.

**Dónde la fila 6 sigue haciendo falta.** El texto corto «la mano del quark deja 4, 8, 12… con cualquier fuerza y sin cuerdas» (R16000 a R16008) no tiene orden más bajo ni solo polos. Allí la antipartícula sale del teorema de siempre, con campos locales y energía positiva, *o se pone*.

## 6. Fuentes y límites

| Fuente | Qué da | Abierta |
|---|---|---|
| Feynman, *The reason for antiparticles*, conferencia Dirac de 1986, Cambridge, pp. 7 a 10 | energías positivas y relatividad obligan: el orden depende de quién mira | sí, esas páginas |
| [hep-th/9602026](https://arxiv.org/abs/hep-th/9602026) | CPT en la cuerda, *suponiendo* relatividad y espín–estadística; D par, plano | resumen e introducción |
| [2306.05395](https://arxiv.org/abs/2306.05395), sección de cruce | cruce como una función en dos regiones; a orden más bajo solo hay polos | esa sección, en parte |

1. Un autor, una pasada. *Lo menos vigilado:* el paso 1 (sección 3) y el camino complejo del paso 5.
2. El lema habla de lo que alguna fuerza siente. Para una cuerda que nada siente serviría la gravedad, con el lema 4 de core-proof; no hace falta en la ley.
3. Los factores √p⁺ y el signo de los fermiones al rodear p⁺ = 0 no cambian qué estados hay. *No los he seguido.*
4. Supongo, como core-proof, que F2 se lee antes de que se rompa la débil. No he abierto fuente para la fórmula de ρ(z); la comprueba el programa. Ni pytest ni Lean: en CoreLaw.lean el teorema de la antipartícula sigue siendo hipótesis.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16100 | Row 6 is deduced at lowest order: any string felt by a force comes with one of equal mass, conjugate SO(D-2) representation and conjugate charges, felt by the same force, for D >= 4; from rows 2, 9, 11, 12 with 4 and 5 | heuristic, by hand, no reader; known idea (Feynman 1986) |
| R16101 | In the strip picture the joining next to A and B' sits at k+ log\|x\| + const, so one boundary of the surface is a flight from A to B for k+ > 0 and from B to A for k+ < 0 | symbolic, by hand; numerical in core_anti.py |
| R16102 | Weakest step: a pole in k^2 comes only from a long flight, since coincident joinings give powers that do not depend on the outer momenta | heuristic |
| R16103 | Control: the lemma gives the same hand in D = 6, 10 and the opposite one in D = 4, 8; the 16 of D = 10 is its own conjugate and the 27 of D = 4 comes with the 27bar of the other hand | symbolic, signs by code |
| R16104 | Row 6 is used in the proof only in 4.1, in line 1 of 4.3 and inside row 13; the lemma covers the first two; crossing of outer forces at one loop stays stated in row 13; D = 2, 3 fall by row 7 | heuristic, bookkeeping |
| R16105 | Discards keep the conjugate of every kept string, since conjugate sectors carry inverse phases; dropping all negative charges breaks row 9 together with row 6, so no example breaks row 6 alone while 2, 9, 11, 12 hold | heuristic, by hand |
| R16106 | VERDICT: 12 rows become 11 = 9 imposed + 2 extrapolated in the string proof; the half of the law without strings still needs the antiparticle | heuristic; conditional on R16102 |

**Dependencias:** R16100 de R16102, R16101, R16023 y R16082; R16103 de R16100 y R14960; R16106 de R16100, R16104 y R16080. Libres: R16107 a R16119.

**Notas propuestas.** R16020: «el trozo 18 sale por R16100». R15786 y R16032: cuenta sustituida por R16106. **Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 8. Siguiente paso

Un lector de los pasos 1 y 5 del lema 10. Si aguantan, core-proof lleva el lema y once filas. *Pregunta exacta:* al devolver p_A⁺ a un valor positivo, ¿puede perderse algún estado de E(−k)?

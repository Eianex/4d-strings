**Decisión en 4D que cambia: la fila 6, «cada partícula trae su antipartícula», SALE de la lista de la prueba de cuerda. De 12 filas a 11: 9 impuestas y 2 extrapoladas.** *A mano, segundo lector de la misma línea, con otra prueba que usa menos. La idea es conocida desde los años sesenta.*

- **Eslabón de la ley:** 10, 6 y 2 contra 4, y el largo de la lista.
- **Impuesto:** las filas 2, 4, 5 y 9, como las escribe core-proof @ 64ec7234. *Ya no hacen falta la 11 ni la 12.*
- **Deducido:** la antipartícula de todo lo que siente una fuerza; y, de paso, que los vértices son covariantes con giros complejos.
- **Seguir o cerrar:** se cierra. La prueba de core-anti, *tal como está escrita*, necesita una frase que la fila 12 no dice; la de aquí, no.

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R16160 a R16166. Astra, leyendo este lema en `core-final` @ d4d6117f, encuentra plausible el argumento y pide arreglos: trabajar con todo el espacio de lo que se siente, y no con cada etiqueta; decir que ir y volver por una unión valen lo mismo; y tres palabras más finas. **Hasta entonces, 11 filas no es la cuenta oficial.** Programa repetido, misma salida.

# core-review31: ¿sale de verdad la fila 6?

## Una página para el propietario

**La pregunta.** Un informe decía que no hace falta pedir la antipartícula: se deduce. ¿Aguanta?

**Sí.** Pero una pieza de aquella prueba cojeaba, y la he cambiado por otra más sencilla.

1. Unas partículas chocan aquí, y otras allí. Algo viaja de un choque al otro: un quark. Lleva carga y energía de aquí hacia allí.
2. Cambio solo las velocidades. *Entran y salen las mismas partículas.* Ahora la energía sobra allí y falta aquí.
3. La relatividad y los choques flojos dicen que es la misma fórmula. Si antes algo volaba, ahora también.
4. Pero ahora vuela al revés, de allí hacia aquí, y la carga acaba en los mismos sitios. **Lo que vuela lleva la carga contraria: es el antiquark.** Pesa lo mismo.

**Qué giro lleva.** El contrario en cada plano de giro. Con 4 dimensiones hay un plano, y sale la otra mano. Con 10 hay cuatro planos, cuatro cambios se compensan, y sale la misma. Es lo que usa la ley para quitar el 10.

**Qué cambia.** La lista baja de 12 a 11 condiciones. *No explica el 4.* La parte de la ley sin cuerdas aún tiene que pedir la antipartícula.

**Confianza:** *a mano, con comprobaciones pequeñas por código. Los dos autores somos el mismo modelo.* David Olive ya dedujo antipartículas así en los años sesenta.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16160 a R16166, propuestas. [Derivación propia](core-review31-derivation.md), guardada antes del programa y de las fuentes (e5dcae74); *no es ciega*, había leído core-anti. Programa: [core_review31.py](../scripts/core_review31.py). No reclamo novedad.

## 1. El lema, para pegar en core-proof (R16160)

Va **antes del lema 4**: el 5 y el 6 lo usan sin decirlo (sección 5).

> **Lemma 10 (the antiparticle) [2, 4, 5, 9; D ≥ 4].** *Let a force W feel a string X: V(A → W X) ≠ 0 for some string A. Let X have mass M, representation ρ of Spin(D − 2) for a given flight, and charges r. Then there are strings Y of mass M with ρ̄ and r̄ for the same direction of flight, as many as the X, and W feels them.*
>
> Proof. Consider the lowest order of one collision,
> X₁ + W₁ + W₄ + W₂′ + W₃′ → W₂ + W₃ + X₁′ + W₁′ + W₄′, and q = p(X₁) + p(W₁) + p(W₄) − p(W₂) − p(W₃).
>
> 1. *Two real zones, the same particles in and out.* On q² = −M² with q⁰ > 0: X₁W₁W₄ → W₂W₃ x, then x W₂′W₃′ → X₁′W₁′W₄′. With q⁰ < 0: −q has mass M and positive energy. Both zones contain real momenta with enough energy.
> 2. *The left half is not zero.* X W → X W has the pole of A, with residue Σ|V|² > 0 at conjugate momenta (5). Do it twice, the second time reversed: X₁W₁ → X*W₂, X*W₄ → x W₃. The residue at X* is Σ|T|² > 0. So F_x = T(X₁W₁W₄ → W₂W₃ x) ≠ 0 for every state x that W feels.
> 3. *The pole.* For q⁰ > 0 the residue is R = Σ_x F_x G_x. Taking the right half as the left one reversed, R, as a kernel between left and right data at fixed q, has rank equal to the number of felt states x, finite by 4.
> 4. *One piece.* The complex set q² = −M² of this collision is connected: q runs over a connected quadric; in each half all momenta but two are free, and one of these two runs over a quadric of dimension D − 2 ≥ 2, connected for generic values of the rest. By 2 the amplitude is one meromorphic function. So R is holomorphic there, and not zero for q⁰ < 0.
> 5. *Who flies.* For q⁰ < 0 the momenta are real, and by 2 the residue splits between physical particles: R = Σ_y F′_y G′_y, with y of momentum −q *entering* the left half. So some y exists, with mass M.
> 6. *Turns and charges.* By 9, continued, R is covariant under complex Spin. Let Λ be −1 on the plane (time, flight) and 1 on the rest. It is joined to the identity, takes q to −q, and commutes with Spin(D − 2) and with the charges. So the left factors at q and at −q span the same representation. At q the state x *leaves*: they carry ρ̄ ⊗ r̄. At −q the state y *enters*: they carry ρ_Y ⊗ r_Y. **Hence ρ_Y ⊗ r_Y = ρ̄ ⊗ r̄, with multiplicities.**
> 7. *It is felt.* F has the pole A* → W₃ x. In F′ it is a pole whose residue contains V(Y → W₃ Ā), or V(Ā → W₃ Y) if Ā is heavier. ∎

*La fila 2 no cambia de contenido.* Conviene escribir qué es «física»: **«particles of the list, with positive energy when the momenta are real»**.

*Texto de 4.1:* sirve el que propone core-anti, sin cambios.

## 2. El paso 1 de core-anti: la segunda mitad está AÑADIDA (R16161)

**No está en la fila 12.** La 12 habla de *tres* cuerdas. Un choque directo de cuatro, en un instante, no la incumple. Y ese choque puede imitar un polo.

> *Ejemplo formal.* Quito del mundo la partícula Y. Donde Y volaba (k⁺ < 0) pongo un choque directo con coeficiente 1/(k² + M²). En los choques de dos a dos no se nota: misma amplitud, los mismos polos, y relativista.

- **core-anti no lo ve,** porque mira el polo con momentos complejos. Ahí «quién vuela» es solo una manera de leer.
- **La sección 1 sí.** Con momentos reales, algo ha volado mucho rato entre dos sitios lejanos. Si no está en la lista, la fila 2 se rompe.
- **¿Y los contactos conocidos cuando k⁺ cambia de signo?** Van como 1/k⁺ o 1/k⁺². A p⁺ fijas no tienen ninguna singularidad en p_⊥, y un polo en k² lo es. *No lo imitan.* En la superficie, las dos uniones se juntan al lado de A y B′ solo si k⁺ = 0: el discriminante vale (k⁺)² *(por álgebra)*. Mientras k⁺ no es cero, el contacto y el vuelo largo son sitios distintos.

**Una frase, y sirve dos veces.** Es la misma que pide R16082. Para la fila 12:

> *At that order strings do nothing else than join and split in this way. What happens at a single instant depends on the transverse momenta, at fixed lengths, without singularities.*

*Digo «sin singularidades» y no «como un polinomio», como decía core-review29:* con tiras, los coeficientes son exponenciales de p_⊥². **Se escribe en un solo sitio:** o la 2 sigue diciendo «solo polos», y entonces la 12 no necesita la frase; o la dice la 12, y la 2 pierde esas palabras. *Con el texto de hoy vale lo primero, y no hay que añadir nada.*

## 3. El paso 5 de core-anti: aguanta (R16162)

| Duda | Respuesta |
|---|---|
| Factores √p⁺ | En la sección 1 no aparecen. En la versión de core-anti tampoco hace falta rodear p_A⁺ = 0: dejo quietas p_A⁺ y p_B⁺, mayores que κ, y llevo k⁺ = κe^{iθ} de κ a −κ. Las cuatro p⁺ de fuera tienen siempre parte real positiva |
| √k⁺ | Es común a todos los estados de X. No cambia el rango |
| Signo de los fermiones | Al llevar q a −q, el residuo de un fermión cambia de signo, y lo compensa el orden de los fermiones. *Conocido; no lo uso ni lo deduzco.* Solo cuento estados |
| ¿ρ̄ en vez de ρ, o al revés? | Haría falta reflejar una dirección a lo ancho. Λ no las toca |
| ¿Se pierde algún estado de E(−k)? (la pregunta de core-anti) | No. Λ es invertible: el rango es el mismo en q y en −q |

**Controles, con mi derivación.** Residuo de un fermión, (q̸ + M) × (una mano), en q y en −q, leído por la izquierda:

| D | estados sin masa | Y frente a X | con masa |
|---:|---:|---|---|
| 4 | 1 | **giro contrario**: 27 con +1/2, 27̄ con −1/2 | 2, los mismos giros |
| 6 | 2 | mismos giros | 4, los mismos |
| 8 | 4 | giros contrarios | 8, los mismos |
| 10 | 8 | **mismos giros**: 16 con 16 | 16, los mismos |

## 4. ¿Es el cruce con otro nombre? (R16163)

**No. Entran y salen las mismas partículas en las dos zonas.** Solo cambian sus velocidades. En core-anti también: k es de tipo espacio y basta girar el laboratorio; ningún momento de fuera cambia de signo.

Lo que sí se supone, y ya estaba en las filas 2 y 9: que el choque es *una sola función* de los momentos, con solo polos. Eso es fuerte. **Es la fila 2 la que paga.** Si la función fuera otra al cambiar el signo de q⁰, la fila 6 volvería.

*Al revés, algo de cruce se deduce:* F′ es la continuación de F, salvo un cambio de base. Es cruce de una partícula, a orden más bajo.

## 5. Dónde más se usa la fila 6 (R16164)

| Sitio | ¿Lo cubre el lema? |
|---|---|
| 4.1, el antiquark que siente la débil | sí, paso 7 |
| 4.3, línea 1: quarks con masa, b = 0 | sí. El lema vale con masa, y *da el mismo número* de Y que de X, que es lo que pide la cuenta |
| F2, leído con antiquarks | sí. Es un hecho sobre la lista de partículas, y la lista ya los trae |
| **Lema 5, paso 2:** «las dos hélices» del gravitón, G₋ = G₊† | sí. *Este uso no estaba en core-anti.* En D = 4 el gravitón +2 necesita su −2. Por eso el lema va antes |
| **Lema 6, paso 3:** «las dos manos del gravitón» | sí, igual |
| Fila 13, a un lazo | **no.** Allí hay cortes, no solo polos |

No hay círculo: el lema 10 no usa los lemas 1 a 9.

**La fila 13 se queda con una frase suya.** *Donde dice* «also obey 5, 6, 9», *poner:* «also obey 5 and 9, *and an incoming force can be read as its conjugate going out*». Es lo que quedaba de la 6 a un lazo. **No se ahorra: se dice donde se usa.**

## 6. Otra pieza que sale: vértices covariantes (R16165)

La fila 2 pide que cada vértice sea «covariant under complex Spin in standard bases». **Se deduce por el mismo camino.**

1. En la zona real, la mitad F_A(… → A) es un choque de verdad. Por la 9 es covariante. Por continuación, lo es con giros complejos.
2. Pego la línea A de un vértice V a esa mitad. El residuo Σ_A F_A V_A es covariante.
3. F_A tiene rango completo: ningún estado sentido se pierde. Se quita por la izquierda. **V_A cambia con las matrices de siempre.** Se repite con las otras dos líneas. ∎

*Pide lo mismo que el lema 10:* una sola función, residuos partidos en estados finitos y normas positivas. Vale para partículas que alguna fuerza, o la gravedad, siente. **La fila 2 puede perder esas palabras.** *Un autor, a mano, sin lector: no lo cuento todavía en la cifra principal.*

## 7. La cuenta (R16166)

| | Filas | Impuestas | Extrapoladas | Trozos |
|---|---:|---:|---:|---:|
| Antes (core-review29) | 12 | 9 | 3 (3, 6, 9) | 20 |
| Con el lema 10 | **11** | 9 | **2** (3, 9) | **19** |
| Si un lector acepta la sección 6 | 11 | 9 | 2 | 18 |

Aparte siguen los añadidos de core-proof, que no toco. *Los trozos cuentan la 6 como uno; la frase del lazo ya estaba dentro de la 13.* La 9 y la 2 sostienen ahora más peso.

**La mitad sin cuerdas** (R16000 a R16008) sigue con la fila 6: allí no hay orden más bajo ni «solo polos».

## 8. Fuentes, comprobaciones y límites

| Fuente | Qué da | Abierta |
|---|---|---|
| Corrigan y Goddard, *David Olive: his life and work*, [2009.05849](https://arxiv.org/abs/2009.05849), pp. 29 y 30 | Olive, sobre ideas de Gunson, dedujo la antipartícula de «analyticity and unitarity»; *avisa* de que depende de conocer los caminos y las singularidades | sí, esas páginas. **El artículo de Olive de 1964, no** |
| [2310.12199](https://arxiv.org/abs/2310.12199) | con muchas partículas, el cruce puede dar otra cosa que la amplitud | introducción |

*El aviso de Olive es el punto que aquí paga la fila 2:* a orden más bajo solo hay polos. *Y 2310.12199 no nos toca:* cambia partículas de fuera de entrada a salida; yo no.

**Por código:** momentos reales en las dos zonas, D = 4 y 10, M = 0 y 1; los giros de la tabla; las p⁺ de fuera; el discriminante. *Con M > 0, además, que el giro complejo lleva un residuo al otro.*

**No comprobado.**
1. Que los choques de cinco a cinco se aproximen bien por el primer término. *Lo dice la fila 2; es más que pedirlo de dos a dos.*
2. El paso 4 para valores no genéricos.
3. La amplitud de cinco a cinco de una cuerda concreta. No la he calculado.
4. Los lemas 1 a 9, (L), (M) y (E). Ni pytest ni Lean: en CoreLaw.lean la antipartícula sigue siendo hipótesis.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16160 | Row 6 leaves the list: any string felt by a force comes with as many of equal mass, conjugate Spin(D-2) representation and conjugate charges, by one real pole of a five-to-five collision with the same particles in and out; from rows 2, 4, 5, 9 only, D >= 4 | heuristic, by hand, second reader of the same line; known idea (Olive, 1960s) |
| R16161 | In R16100 the premise 'at that order strings only join and split' is not in row 12: a direct four-string term with 1/(k^2+M^2) for k+ < 0 imitates the missing flight in two-to-two collisions; one sentence serves R16082 and R16100, and R16160 does not need it | heuristic, formal example |
| R16162 | Step 5 of R16100 holds: outer p+ need not circle zero, sqrt(p+) and fermion signs are common to all states, and no state is lost; controls 16 with 16 in D = 10 and 27 with 27bar in D = 4 | symbolic, by hand; numerical in core_review31.py |
| R16163 | R16100 and R16160 do not assume crossing: the outer particles are the same in both zones; what is assumed is one meromorphic function (row 2) | symbolic, by hand |
| R16164 | Row 6 was also used in Lemmas 5 and 6 of core-proof (two graviton hands); R16160 covers them and must come first; the one-loop crossing of outer forces stays as a sentence of row 13 | heuristic, bookkeeping |
| R16165 | 'Vertices covariant under complex Spin in standard bases' follows from relativistic collisions and factorised poles | heuristic, by hand, no reader |
| R16166 | VERDICT: 12 rows become 11 = 9 imposed + 2 extrapolated in the string proof, 20 pieces become 19 (18 with R16165); the half without strings keeps row 6 | heuristic |

**Dependencias:** R16160 de R15200 y R14960; R16161 de R16100 y R16082; R16162 y R16163 de R16100 y R16160; R16164 y R16165 de R16160; R16166 de R16160, R16164 y R16080. Libres: R16167 a R16179.

**Notas propuestas.** R16100: «la conclusión queda, por R16160; su prueba pide la frase de R16161». R16102: «ya no la necesita nadie». R16106: «sustituida por R16166». **Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 10. Siguiente paso

Poner el lema 10 en core-proof antes del 4, con las frases de la 2 y la 13, y dárselo a Astra. *Dónde atacar:* el paso 4, que la función es una sola en las dos zonas, y la sección 6.

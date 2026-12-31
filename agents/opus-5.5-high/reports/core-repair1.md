**Decisión en 4D que cambia: ninguna de las juntas que señaló Astra se rompe. El borrador core-law4 puede volver a ella con las pruebas escritas; la tercera edición sigue en vigor hasta que las lea.**

- **Eslabón de la ley:** 26 y 10. «El tirón de la gravedad sobre toda cuerda, más la unión en un punto, solo deja 24 y 12».
- **Impuesto:** las 12 condiciones de core-law4. *Una se escribe mejor:* lo que se descarta no toca las direcciones grandes.
- **Deducido, con ellas:** las torres quedan completas, ningún campo invisible vuelve, y el choque de frente se puede invertir.
- **Seguir o cerrar:** se cierra el encargo. Decide la lectura de Astra de las secciones 1 a 4.

# core-repair1: las juntas del paso 1, escritas

## Una página para el propietario

**La pregunta.** Astra leyó tres trozos del paso 1. Le gusta el mecanismo, pero faltaban pruebas en cuatro sitios. ¿Se pueden escribir, o hay que añadir condiciones?

**Respuesta.** *Se pueden escribir. Siguen siendo 12 condiciones.*

**1. ¿Quedan bastantes cuerdas para hacer la prueba?** Una teoría de cuerdas tira parte de sus vibraciones. Si tirase demasiadas, la gravedad no podría «ver» todo. *No pasa:* se tira según lo que ocurre en las direcciones pequeñas. Cada cuerda que queda puede vibrar a lo ancho de todas las maneras. Solo hay una regla: los dos lados deben pesar lo mismo. Y eso se arregla añadiendo a un lado una vibración pesada que no molesta.

**2. ¿Puede algo invisible volver después?** La gravedad se mira en dos pasos: primero la masa, luego el giro. Algo que no se nota en el primero podría aparecer en el segundo.

| Lo que no se nota al principio | ¿Vuelve? |
|---|---|
| un campo de peso 1 | no |
| la variación de una corriente, *el caso que vigilaba Astra* | vuelve como otro campo que ya estaba en la lista, y cae con él |
| otros dos casos que he encontrado | uno cae, y del otro no se nota nada |

**3. ¿Hay un segundo giro?** Para descartarlo, dos cuerdas que chocan casi de frente no deben perder información. *Sale de la gravedad:* a energía alta gana a las demás fuerzas de largo alcance. Si hubiera varias gravedades, separarían las cuerdas en mundos que no se tocan. Dentro del nuestro, la cuenta es la misma.

**4. Una lista mal nombrada.** Se decía que «69 operadores» eran todos. *Eran 69 casillas de una tabla.* La prueba nueva ya no usa la tabla.

**5. ¿Y con más de 4 dimensiones?** El programa viejo miraba un solo plano. Ahora la prueba vale para todas las direcciones a la vez.

**Lo que no digo.** No explica el 4 ni el 1/6. Que las cuerdas se unan en un punto sigue puesto a mano.

**Confianza:** *a mano, con los signos comprobados por código en ejemplos pequeños. Un autor. Astra ha leído tres secciones anteriores, no esto ni la ley entera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15500 a R15507, propuestas. Programa: [core_repair1.py](../scripts/core_repair1.py), cinco segundos, fracciones exactas; salida: [core_repair1.txt](../data/core_repair1.txt). *Las objeciones, la extracción por modos y el atajo de P5′ son de Astra.* Leídos: core-partner, core-review18, core-lasttwo, core-law4, core-review19 (257c495f) y core-measured (76ca07ab). Números entre paréntesis: condiciones de core-law4.

| Punto de Astra | Resultado |
|---|---|
| 1. Las 69 | **aceptado.** Son columnas; la prueba nueva no las usa |
| 2a. Torres tras la proyección | **demostrado,** con una frase que se hace explícita en la 4 |
| 2b. Símbolos Φ_nm y μ no independientes | **demostrado** por su camino |
| 2c. Peso 1 y peso 2 invisibles | **demostrado:** nada vuelve |
| 3. Polo frontal invertible | **demostrado,** con número finito de cuerdas de cada masa, incluida la masa cero |
| 4. P2 + P3 no son la premisa antigua | **aceptado.** Cambia el texto |

**Notación.** X^a: posiciones a lo ancho, a = +, −, m, con m las direcciones fuera del plano de giro. z = p⁺ en ese plano (no la longitud). ε = longitud del gravitón. Cuerda = estado con L₀ = L̄₀ = 0, costes incluidos. μ = M²/2, así que p⁻ = −(μ + p_m²/2)/z. K_nm = modo de un campo interior de pesos (h, b); baja el peso n a la izquierda y m a la derecha. Paréntesis (h, b): un campo «mixto» tiene los dos positivos.

## 1. La proyección deja torres completas (R15500)

**Lema.** Supongo:

- **T1.** ∂Xⁱ y ∂̄Xⁱ vuelven a sí mismos al rodear cualquier cuerda, y los descartes conmutan con ellos.
- **T2.** Las energías del resto tienen un mínimo.

Entonces el espacio, antes de igualar niveles, es *(todas las vibraciones de X) ⊗ H*, sector por sector. H lleva la acción completa de las L_n y L̄_n interiores. Un par interior aparece en alguna cuerda si y solo si su desajuste, (h − a_izq) − (b − a_der), es entero. Entonces aparece con cualquier vibración de X, salvo un número: el nivel de un lado respecto al otro.

**Prueba.**

1. Por T1 los modos α_n, ᾱ_n actúan en cada sector, con n entero, y respetan los descartes. Su álgebra es la de siempre.
2. Por T2, bajando con α_n, n > 0, se llega a un estado que todos anulan. Una representación así del álgebra es suma de copias de la torre completa. H es el conjunto de copias.
3. T_int = T − T_X se hace con campos que sobreviven. Conmuta con α. Luego sus modos actúan en H: *los descendientes interiores están.*
4. Solo queda L₀ = L̄₀ = 0. Dado un par con desajuste entero d, pongo un cuanto pesado a la izquierda, de modo N, y otro a la derecha, de modo N + d. Vale para todo N grande. ∎

**¿De dónde sale T1?** El momento a lo ancho es la suma de los trozos de la cuerda (11), y está definido en *toda* cuerda, con cualquier valor (3). Su densidad, por tanto, vuelve a sí misma. Un descarte que gire X dejaría cuerdas atadas a un sitio, y uno que gire solo un lado pediría p = −p. Los dos chocan con la 3. *La parte par, los giros interiores y sus sectores actúan solo en el resto:* los fermiones ψ a lo ancho cuentan aquí como «resto». **Lo escribo dentro de la 4;** no es una condición nueva, pero antes no se leía.

**Por qué el corte en modos hasta 2 no lo daba.** Con cuerdas sin vibraciones no hay ni una ecuación sobre un K mixto (control del programa, parte 3).

## 2. La extracción, sin tabla (R15501, R15502)

### 2.1 Las tres herramientas

**E1. Una ocupación por lado.** Tomo el coeficiente de α^a_r ᾱ^b_s, con r y s no nulos. Entre una cuerda y otra que se diferencian en un cuanto por lado, y con los mismos dos espectadores pesados, solo entra K_(−r,−s). *Comprobado en 252 casos, con desajustes de −3 a 3.*

**E2. Recuperar el cero.** Para K cuasiprimaria:

    [L₋₁, [L̄₋₁, K₁₁]] = + h b K₀₀        [L̄₋₁, R₀₁] = − b R₀₀

*Signos comprobados* con un campo (1/4, 3/4) en 16 parejas de estados. Fallan, como deben, con el signo cambiado y con h b = 1. Para αα en un mismo lado uso r + s ≠ 0 y luego E2. **Si b = 0 no hay nada que recuperar: por eso el giro propio, que va por un lado, sobrevive.**

**E3. Separar campos y μ.** Si Σ X_n = 0 para una familia de campos de pesos h, aplicar L_k y restar da Σ (h − 1) X_n = 0. Repetido, cada h cae solo. Los descendientes se separan igual: ∂Φ da −nΦ_n. Y μ se separa al subir N en los dos lados: cambia μ, y nada más.

### 2.2 Qué puede quedar a primer orden

La lista efectiva son *todos* los campos locales de peso total ≤ 3 y giro +2: productos de X por un campo interior *cualquiera*. Son un número finito por la 4. P5 pide que cada elemento lleve ε·p = z. Todo lo que no lleve z debe dar cero.

| Pieza | Ecuación sin z | Queda |
|---|---|---|
| ∂X^a ∂̄X^b K mixto | α^a_r ᾱ^b_s K_(−r,−s) = 0 | nada, por E1 y E2 |
| ∂X^a ∂X^b A con h > 0 | α_r α_s A_(−r−s,0) = 0 | nada |
| ∂X^a ∂X^b Ā, Ā solo derecho | cambios de un cuanto de a a b | la traza, junto a T_int: es L₀ Ā₀ = 0. No hace nada |
| ∂X^a ∂̄X^b K izquierda, b = − o m | p^b α^a_r K₋ᵣ = 0 | nada |
| ∂X^a ∂̄X⁺ K izquierda | – | **a primer orden, el giro propio o la fase**; ver 2.3 |
| ∂X^a R, con h > 0 | α^a_r R_(−r,0) = 0, también con ∂²X | nada |
| ∂̄X⁺ R izquierdo, ∂X⁺ R̄ derecho | – | **quedan**, sin α |
| solo interior | elemento sin z | nada que se note |

Lo mismo cambiando los lados. *Es la misma lista final de R15180, ahora sin suponer símbolos independientes ni cortar modos.*

### 2.3 El caso serio: ∂X⁻∂̄X⁺C, con C de giro +2

Sin z queda −μ (C₀ + C̄₀) más términos que no saben de μ. Subiendo los espectadores, C₀ = −C̄₀. Luego C₀ conmuta con todo lo izquierdo.

**No basta con esto:** una corriente sin carga lo cumple, y zα⁻C₋ₙ tiene la potencia permitida. *R15180 no lo veía.* Se cierra así:

1. El gravitón de giro +2 y el de giro −2 leen (giro + fase) y (−giro + fase). La resta da que *el giro solo* es Σ₀ + Σ̄₀, corrientes locales por lados.
2. C tiene giro 2 y no siente Σ̄. Luego [Σ₀, Cₙ] = 2Cₙ, y por ser corrientes [Σₙ, C₀] = 2Cₙ.
3. Pero C₀ conmuta con Σₙ. **C = 0.** ∎

El mismo argumento quita toda parte simétrica sin traza de K en D > 4. Queda la antisimétrica, que es el giro, y la traza, que es la fase.

## 3. Lo invisible a orden principal (R15503, R15504)

**La geometría.** A primer orden, un campo W de la lista de orden cero aporta

    G(W) = Σₙ>₀ (1/n) (W₋ₙ Lₙ − L₋ₙ Wₙ)     más lo mismo a la derecha

*Todo lo demás es local en el punto.* Llevar U y O por el cambio de coordenadas solo añade, a orden ε, campos de peso ≤ 2. Ya están en la lista efectiva de 2.2. Lo que hay que mirar es G. Sobre ∂X⁺∂̄X⁺ da solo z y z² *(575 cuerdas, hasta nivel 3; con el signo de salida cambiado aparece z⁰)*.

### 3.1 Peso 1: no vuelve

- **Mixto.** Vale el argumento de Astra: [Lₙ, K₀₀] = (h − 1) n Kₙ₀, y K = 0.
- **De un lado.** *Su argumento necesita un complemento.* Que C₀ conmute con las Lₙ es cierto, pero G no es un conmutador: contiene C₋ₙLₙ. Con C₀ = 0 y Cₙ ≠ 0 aparece z⁻¹ α⁺ₙ C₋ₙ/n. Ningún campo de peso 2 puede compensarlo: P5 a *orden cero* da Cₙ = 0. **Misma conclusión.**
- **Cuenta:** entra en ε⁻¹; con la geometría, en ε⁰. *Muere ahí, y no llega a ε¹.*
- **Pesos no enteros:** sus potencias de ε no son enteras y no se mezclan.

### 3.2 Peso 2: la lista de invisibles es más larga

| Campo invisible | A primer orden |
|---|---|
| ∂C, ∂K; ∂̄C̄, ∂̄K | **se absorbe:** G(∂C) = (T C)₀ − C₀. Es un campo local de peso 3 y otro de peso 1 |
| Φ de pesos (1, 1), con Φ₀₀ = 0 | z⁻¹ α⁺ₙ Φ₋ₙ,₀/n: se mueve como un campo de peso 0, y por E3 no lo compensa nadie. Φₙ₀ = Φ₀ₙ = 0. Lo que quede no se ve |
| ∂̄X^a S_a + ∂X^a S̄_a, con S₀ = −S̄₀ | −μ α⁺ₙ S₋ₙ/n: lleva μ, y lo local no. **S = 0** |

**La respuesta a Astra: absorber.** No hace falta transportar U y O aparte. En la suma, el término T C es ∂X⁺∂X⁻C + …, que es una fila de 2.2. *Su coeficiente total es cero.* La igualdad está comprobada por código entre las 575 cuerdas, con carga 1/2.

## 4. P5′ con el paso corto (R15505, R15506)

**Condición suficiente.** *Para cada masa, el residuo del polo en t = 0 es una matriz invertible en un abierto de s.* Con eso el choque A(s, t) es invertible en ángulos pequeños. Dos ángulos cercanos bastan: T(k′) = A T(k) A⁻¹ da la misma traza del cuadrado, 2α + 2β p_⊥², luego β = 0. *No uso el choque lejos del polo.* Los pasos 4 y 5 de core-lasttwo siguen igual.

**La intento deducir. Sale.** Primero t → 0 con s fijo, fuera de los polos en s. Después el coeficiente principal en s de ese residuo.

1. **A orden cero, una partícula sin masa de giro j tira como (ε·p)^j G**, con G una matriz hermítica en las cuerdas H de esa masa. Otra forma no aguanta ε → ε + q. En particular, el campo B y los giros mixtos no tiran a ese orden.
2. Hay un número finito de partículas sin masa (4). Las de giro entero dan un residuo que es un *polinomio* en x = p₁·p₂. Con J el giro mayor, su primer término es x^J Q, con Q = Σ_a G_a ⊗ G_a. *Las de giro semientero van aparte, en el punto 8.*
3. La relatividad pide que Σ G_a p^(J−1) se conserve. Si J ≥ 3, los tensores P k′ y k′k′ son independientes y dan G₁A = 0. Luego G_b G_a = 0 para todo a, G_a² = 0, y G_a = 0. **J ≤ 2.**
4. Si J = 2, P y k′ son independientes: (G_b ⊗ 1 − 1 ⊗ G_b) A = 0. En t → 0, (G_b ⊗ 1 − 1 ⊗ G_b) Q = 0.
5. De ahí G_b G_a = Σ c_ba^c G_c, con c_ba^c = c_bc^a. Con G hermíticas, *conmutan*. Se diagonalizan a la vez: cada cuerda i lleva un vector g_i, y g_i = g_j o g_i·g_j = 0.
6. **H se parte en mundos.** Nuestro gravitón tira de toda cuerda (9, por R15421; o por 7 y 12, porque a orden cero la unión es ∂X⁺∂̄X⁺ por la identidad), así que g_i ≠ 0. En cada mundo Q = |g|² × 1. El determinante es un polinomio en s con primer coeficiente no nulo: **invertible salvo en un número finito de s.**
7. Un T′ entre mundos haría pasar una pareja que choca a otra que no choca: es cero. Dentro de cada mundo vale lo de arriba.
8. **Giro semientero, esbozado.** Una de giro 3/2 crece como x^(3/2), menos que x²: no toca el primer coeficiente. Una de 5/2 o más daría una carga conservada q, y q q† sería un tirón como los del punto 3: (q q†)² = 0 y q = 0. *Es la parte menos escrita.* ∎

*No supongo un solo gravitón ni que falten los de giro mayor.* Esto mejora R15320 y R15321: allí se pedía que los tirones conmutaran.

**Qué usa:** choques con solo polos (2), D ≥ 4 (3), número finito de cuerdas de cada masa, *incluida la masa cero* (4), normas positivas (5), relatividad y tirón (9). **No añade condición.** La identidad de Ward de core-lasttwo 1.1 la concede Astra; no la he rehecho. Si P5 se impone con J completo, P5′ sobra.

## 5. Las 69 (R15507)

*18 = 3 + 3 × (4 + 1). 61 = 4 + 3 × (14 + 4 + 1), y 8 derivadas de corrientes de un lado: 69.* Confirmo la cuenta de Astra.

- Son **columnas del ansatz**, no operadores independientes ni un teorema de completitud.
- Faltaban ocho columnas: ∂Φ y ∂̄Φ mixtas por una ∂X. Por partes, ∂X ∂Φ = −∂²X Φ más una derivada total; si la derivada es del otro lado, su modo cero es cero. *No hay que sumarlas.*
- **Sin probar con aquella tabla:** independencia de los símbolos, más de un plano, modos mayores que 2, y el caso de 2.3. *La sección 2 cubre los cuatro.*

## 6. D > 4

| Lugar | ¿Un solo plano? | Qué se hace |
|---|---|---|
| La tabla de 69 | sí | sustituida |
| Secciones 1, 3 y 4 | no | valen para todo D ≥ 4 |
| Sección 2 | no | uso también p_m ≠ 0: ε·p sigue siendo z |
| Tres X y Φ = 1 | solo en D = 5 cabe, con el tensor de tres índices | da α⁺₋ᵣα⁺ᵣ p₅ sin z: cae |
| Cierre, 1.2 paso 9 | usa dos direcciones | basta un par; girar da los demás. S^{1k}, con k distinto de 1 y 2, no lleva α²₋ₙu a α¹₋ₙu |

*Plano por plano no bastaba:* no veía S^{+m} ni la parte simétrica. Con las rotaciones completas, sí.

## 7. Texto para core-law4

*No he tocado ese archivo. Los textos encajan en la edición limpia de la integración 95.*

**Tabla 1.1, condición 4, columna «Dicho exacto»:**

> X y un resto ajeno a X, *también después de los descartes: lo que se descarta y los sectores nuevos no tocan ∂X*. Por debajo de cada energía el resto tiene un número finito de estados; *así hay un número finito de cuerdas de cada masa, también de masa cero*. Si hay varios vacíos, se mira el mundo de nuestro quark

**Debajo de la tabla, punto «La 10, fuera de la lista». Texto entero:**

> **La 10, fuera de la lista.** *Deducido (R15240, R15241, R15505, R15506):* la gravedad no lee un segundo giro. Basta que el residuo del choque de frente se pueda invertir en un abierto de energías, para cada masa. Eso sale de la 2, la 3, la 4, la 5 y la 9, con la gravedad como vibración (7), y sin suponer un solo gravitón. Si hay varios mundos, la prueba se hace dentro de cada uno. A mano, un autor.

**Punto «Quién hace qué en el paso 1».** Añadir al final:

> *La extracción está en core-repair1 (R15500 a R15504): usa torres completas de X y cuenta lo que no se ve a orden cero. Vale para todo D ≥ 4.*

**Sección 5, punto «Las tres juntas devuelven…». Sustituir por:**

> **Las tres no son la premisa 3 escrita de otro modo.** La 12 pide una unión local y fija con una cuerda corta de p⁺ no nulo. La gravedad ve solo la suma de los lados. *Al añadir la extracción por modos y la conservación en los choques,* se reconstruyen el giro y el empujón de cada lado sobre las cuerdas físicas. Que valga para todos los observadores no está probado, y no se usa.

**Sección 6, fila «Cae la lista de operadores de core-review18, 2.1».** Poner «Cae la extracción de core-repair1, secciones 1 a 3».

**Nota de Astra, al principio.** Las cuatro juntas se quedan como están escritas, y se añade debajo:

> *Escritas en core-repair1, sin leer por ella:* la 1 y la 4, aceptadas; la 2 y la 3, deducidas a mano. Ninguna pasa a la lista.

**Sección 8, punto 1.** Sustituir por:

> **Falta que Astra lea core-repair1.** Hasta hoy ha leído core-partner 1.2, core-review18 sección 2 y core-lasttwo 1.2, *y solo eso.*

**Recuento: 12 condiciones, 9 impuestas y 3 extrapoladas.** *No pasa a 13.* La 4 tiene un trozo más a la vista. *La condición 13 se discute en otro informe; aquí no la toco.*

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15500 | If the discards and new sectors leave dX single valued and the inner energies are bounded below, the projected string space is (all oscillators of X) times an inner space with full inner Virasoro action; an inner pair appears in strings exactly when its level mismatch is an integer, and then with any oscillators up to one level condition | symbolic, by hand |
| R15501 | Extraction by one changed occupation on each side with heavy common spectators: mixed inner fields fall at power zero of eps.p, and [L_-1,[Lbar_-1,K_11]] = h hbar K_00 recovers the zero mode; inner modes and the mass need not be independent symbols | symbolic, by hand; signs and 252 transitions by code |
| R15502 | Among all local fields of total weight at most 3 and any D >= 4, a first-order pull proportional to eps.p leaves only (own spin or phase) times dX DX+ and one-sided pieces without oscillator; the current of own spin 2, without charge, needs both graviton helicities to be excluded | symbolic, by hand; replaces the proof of R15180 |
| R15503 | No field of weight 1 invisible at leading order returns at first order: a mixed one vanishes, and a one-sided one without charge would already give a pole in eps.p at leading order | symbolic, by hand; example by code |
| R15504 | Invisible fields of weight 2 are derivatives of weight 1 fields, (1,1) fields without zero mode, and pairs dX S with cancelling charges; the first are absorbed exactly as local fields T C and C, the second leave nothing visible, the third vanish by varying the mass | symbolic, by hand; identities on 575 strings by code |
| R15505 | Sufficient condition for P5': the residue of the forward pole is invertible on an open set of s for each mass; two nearby angles are enough | symbolic, by hand |
| R15506 | That condition follows from tree poles, finitely many strings of each mass including zero, positive norms, D >= 4, relativity and the pull of gravity on every string (half-integer spin exchange only sketched): leading pulls of spin 3 or more vanish, spin 2 pulls commute and split strings into worlds, and inside each world the leading residue is a positive number | symbolic, by hand; small matrices by code |
| R15507 | The 18 and 69 of R15180 are columns of an ansatz, 3 + 3 x 5 and 4 + 3 x 19 + 8, not independent operators nor a completeness theorem; eight columns with derivatives of mixed fields are redundant by parts | symbolic, count by code |

**Dependencias:** R15501 y R15502 de R15500; R15503 y R15504 de R15502; R15505 de R15240; R15506 de R15505. Libres: R15508 a R15519.

**Enmiendas propuestas**

- **R15180:** «69 local operators» pasa a «69 columns of an ansatz»; la prueba es ahora R15502.
- **R15181, R15187:** añadir R15505 y R15506. **R15241:** el paso 1 es R15506.
- **R15186, R15204:** matizar «returns premise 3 in light-cone form»; texto de la sección 7.
- **R15320, R15321:** «superseded in the proof by R15506».
- **R15080 a R15082:** dependen además de R15500, R15502 y R15504.

## 9. Límites

1. Un autor, y todo lo general está a mano. Nadie lo ha leído.
2. **Donde lo atacaría yo:** 2.3, punto 1 (que las dos manos del gravitón separen giro y fase), y 4, puntos 1 y 8 (que a orden cero solo haya (ε·p)^j G, y las de giro semientero).
3. *Tomado sin rehacer:* la expansión en ε y las coordenadas de core-partner, que P5 obliga a llevar ε·p a primer orden (R15181), la identidad de Ward, y el cierre de R14460 y R15183.
4. El programa usa un plano y bosones libres por dentro. *Comprueba signos y ejemplos, no los lemas.*
5. Orden más bajo, tres cuerdas. No he mirado el resto de core-law4.
6. Sin fuentes nuevas y sin reclamar novedad: el lema de la sección 1 es estándar, y el del punto 5 de la 4 se parece a resultados conocidos sobre varios gravitones, que no he abierto.
7. Ejecutado: `core_repair1.py` y `ruff` sobre él. Ni pytest ni Lean.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*; la tercera edición sigue en vigor.

## 10. Siguiente paso

Que Astra lea 1, 2.3, 3.2 y 4. Si aguantan, quien coordine aplica la sección 7 al borrador. *Nada más que hacer en el paso 1 desde esta línea.*

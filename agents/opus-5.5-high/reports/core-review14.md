- **Eslabón de la ley:** la línea 3a (las mitades exactas de los dos caminos al 4) y la premisa 3 de [core-law](core-law.md). **Decisión en 4D que cambia:** la frase de la mano necesita decir *vista a lo largo del vuelo*. Sin eso queda abierto D = 5.
- **Impuesto:** espacio plano, *un* tiempo, contacto local, energía positiva, cuerda *orientada*.
- **Deducido:** la mano deja 4, 8, 12…; las proyecciones que respetan los movimientos y giros del mundo cumplen 3′ entera; el cierre lineal.
- **Seguir o cerrar:** se cierra. Con las palabras nuevas, las tres piezas aguantan.

# core-review14: segunda lectura de las mitades exactas

> **Nota del 31 de diciembre de 2026, integración 93.** El espectro de K3 y las manos opuestas ya no van de memoria: fuentes abiertas en R15067. Para G hace falta además que cada simetría respete las reglas de la superficie (R15066).

> **Nota del 31 de diciembre de 2026, integración 92.** Registrado como R14960 a R14970. Programa repetido, misma salida. R14965 entra como heurístico: el teorema de la antipartícula se cita de memoria. Sus correcciones están en la tercera edición de [core-law](core-law.md).

## Una página para el propietario

**Veredicto.** Nada se cae del todo. Una frase nuestra es falsa como está escrita, y tiene arreglo corto.

**1. La mano del quark: aguanta con una precisión.**

- Decíamos: «en dimensiones impares no hay mano». *Es verdad para un quark sin masa. Para uno con masa propia, no.*
- En 5 dimensiones, un quark quieto puede girar de dos maneras distintas. Su antiquark gira de la otra. *Justo lo que vemos aquí.*
- No es un juego de papel: hay una cuerda conocida de 5 dimensiones cuyos quarks ligeros lo cumplen.
- **Arreglo:** la mano es el giro *visto a lo largo del vuelo, a velocidad casi de la luz*. Así la medimos. Con esa frase el 5 cae.

| dimensiones | quark casi a la velocidad de la luz | quark quieto con masa propia |
|---:|---|---|
| 3 | sin mano | el antiquark, la misma |
| **4** | **el antiquark, la contraria** | sin mano |
| 5 | sin mano | *el antiquark, la contraria* |
| 6 | el antiquark, la misma | sin mano |

*Sigue tú:* de cuatro en cuatro se repite. El 7 es como el 3, y el 8 como el 4.

**2. La luz: aguanta con otra precisión.** «Dos polarizaciones» no basta. En 3 dimensiones, con una cuarta muy pequeña, también hay dos ondas. Lo que pide 4 o más es que *una se convierta en la otra al girar el filtro*.

**3. Las premisas de la ley: mejoran.**

- *Sobra «linealmente».* Sale solo.
- *El giro propio sobrevive a los descartes* si estos respetan los movimientos y los giros del mundo. Antes lo poníamos a mano.
- *Falta decir «orientada»:* que la cuerda distinga sus dos lados.

**¿Explica esto el 4?** No. Sigue ligando el 4 a un hecho medido aquí.

**Confianza.** *A mano, con comprobaciones exactas por código. Misma línea y mismo modelo que los autores: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14960 a R14970, solo propuestas. Programa: [core_review14.py](../scripts/core_review14.py), segundos; salida: [core_review14.txt](../data/core_review14.txt). No reclamo novedad.

**Orden de lectura, dicho claro.** Mi derivación está en [core-review14-derivation.md](core-review14-derivation.md), commit 0a6c2245. Antes de escribirla ya había leído core-lightroad, core-law, core-review13 y core-joints3. *No* había abierto las pruebas de la mano (core-sentence, origin-review) ni core-timelike2. El paso de los giros totales, 3.3, es posterior a ese commit.

## 1. Veredictos

| Pieza | Veredicto | Contraejemplo más pequeño a la versión escrita |
|---|---|---|
| D = 2, 6, 10… fuera (R13001, R14865) | **aguanta**, para cualquier espín y grupo | – |
| «En los impares no hay mano» (core-lightroad, core-law 3a, core-joints3, core-sentence) | **cae como está escrito; aguanta** con «giro a lo largo del vuelo» | D = 5, masa propia (2.2 y 2.3) |
| La luz pide D ≥ 4 (R14860) | **aguanta con hipótesis** | D = 3 más una dirección pequeña (2.5) |
| 3′ para J (R14789) | **aguanta con hipótesis:** cuerda orientada; un paso reparado | cuerda cerrada sin orientación (3.1) |
| 3′ para las parejas de G | **aguanta**, y sin cierre lineal | – |
| «S no sale de aquí» | **cae: sí sale** (3.3) | – |
| «Linealmente» en core-law | **sobra en los tres usos** (3.4) | – |
| core-price 3.2.1, 3.3.4 a 3.3.6 | **aguanta con H1 y H2** (4) | – |

## 2. La mano y la luz

### 2.1 Pares (R14960)

1. Una partícula sin masa lleva una representación de SO(D − 2), los giros que dejan quieto su vuelo. Su antipartícula lleva la conjugada.
2. Si D − 2 es 0, 4, 8…, cada representación de espín es su propia conjugada. *Misma mano.* Vale para cualquier espín, no solo 1/2.
3. Si D − 2 es 2, 6, 10…, conjugar cambia una mano por la otra.
4. En D = 2 no hay giro: la mano es el sentido del vuelo, y la antipartícula vuela igual.

**Las objeciones del encargo, una a una.**

| Objeción | ¿Rompe D = 2, 6, 10? |
|---|---|
| El doblete débil es seudorreal | no. (3, 2) da (3̄, 2): otro doblete, y el color lo distingue |
| Parejas espejo | no. Añaden dobletes de la otra mano; no quitan el antiquark |
| Después del Higgs | no. La antipartícula existe con la misma masa y conjuga todas las cargas que quedan. El acoplo del W a un quark rápido de una mano obliga al de su antiquark de esa mano |

*En D = 4 las parejas espejo sí importan:* un quark espejo pesado tiene un antiquark zurdo que siente la débil. El hecho es sobre los quarks vistos.

### 2.2 Impares: con masa sí hay mano (R14961)

1. Un quark con masa se puede parar. Quieto, lleva una representación de SO(D − 1). *Si D es impar, D − 1 es par y hay dos espinores.*
2. En D impar la masa m ψ̄ψ respeta cualquier fuerza, también la débil. *Su signo elige el espinor.* En D = 4 esa masa está prohibida mientras la débil no se rompa.
3. La antipartícula sale del otro signo de energía y se conjuga. Con D − 1 = 4, 8… queda la mano contraria; con 2, 6, 10…, la misma.

Doblete con masa +m y singletes con masa −m, en D = 5:

| | siente la débil | no la siente |
|---|---|---|
| quark | una mano | la otra |
| antiquark | la otra | la primera |

**Es la tabla observada entera.** Sin romper la débil, sin bordes y sin parejas espejo. La nota de core-law «se mira sin romper la débil» no lo excluye. D = 9 hace lo mismo como teoría de campos.

### 2.3 Y cabe en una cuerda (R14962)

Heterótica E₈ × E₈ sobre K3 × S¹, con el encaje habitual: queda E₇ en D = 6. En el círculo se enciende un campo constante a lo largo de una carga c de E₇ que conserva SU(3) × SU(2) × SU(4).

- *Regla:* la masa es |c|, en unidades del campo. La mano en reposo es (mano en D = 6) × (signo de c). Es el momento a lo largo del círculo.
- *Materia, el 56:* (3, 2) con c = +2 y cuatro (3, 1) con c = −1, más sus conjugados.
- *Compañeras de las fuerzas, el 133:* tienen la otra mano en D = 6. Sus (3, 2) llevan c = −1. *Dos cambios de signo: la misma mano.*

**Todos los tripletes que sienten la débil tienen una mano, y todos los antitripletes que la sienten, la otra.** Exacto, por código, sobre los pesos del 56 y las raíces del 133.

*Alcance:* vale para los estados más ligeros que los peldaños del círculo; los peldaños traen las dos manos, como en cualquier dirección pequeña. Es una cuerda cerrada, débil, orientada, plana y supersimétrica a primer orden. No he calculado nada más de ella ni se parece a nuestro mundo. *Solo sirve para enseñar que las premisas de core-law, con F1 y F2 leídas en reposo, dejan pasar el 5.*

### 2.4 El arreglo, y cómo se traslada el hecho (R14963)

> **F2, bien dicha.** *A velocidad casi de la luz, los quarks que giran en un sentido visto a lo largo de su vuelo sienten la fuerza débil, y ningún antiquark que gira en ese sentido la siente.*

Entonces cuenta SO(D − 2), también con masa. En D impar ese grupo tiene un solo espinor: a gran velocidad los dos quarks de 2.2 giran igual. **El 5 y el 9 caen.**

**¿Se da por supuesto el 4 al llevar el hecho a otra D?** No, pero hay una elección a la vista. En D = 4 estas dos frases son la misma, por la antipartícula:

- (a) el quark zurdo siente y el *diestro* no;
- (b) el quark zurdo siente y el *antiquark zurdo* no.

En D = 6 y 10 se separan: (a) puede cumplirse y (b) no. Si se traslada solo (a), 6 y 10 vuelven (R8382, R8383, ya en el registro). *Lo limpio es trasladar la tabla de cuatro casillas,* porque en D = 4 se miran las cuatro. En D = 6 fallan las dos de los antiquarks. Es una comparación de hechos, no una causa del 4.

### 2.5 La luz (R14964)

- La luz sin masa tiene D − 2 ondas: 0, 1 y 2 en D = 2, 3 y 4. *Correcto.*
- **Pero contar ondas no mide D.** Con D = 3 y una dirección pequeña, la componente de la luz en ella es otra onda sin masa y toca las mismas cargas. Son dos. Un fotón *con* masa en D = 3 también tiene dos.
- **Arreglo:** «dos polarizaciones *que se convierten una en otra al girar alrededor del rayo*». En D = 3 no hay giro alrededor del rayo. Sale D ≥ 4, exacto.

### 2.6 Premisas que se usan sin decirlo (R14965)

| Premisa | Qué pasa sin ella |
|---|---|
| **Un solo tiempo** | con 4 de espacio y 2 de tiempo la mano se conjuga como en 3 + 1. La regla mira (espacio − tiempo): 2, 6, 10… |
| **Localidad y energía positiva** | son hipótesis del teorema de la antipartícula. La relatividad sola no obliga a que exista. P1 dice «cuántica y relativista»: añadir «local» |
| **Espacio orientable** | sin eso «zurdo» no significa lo mismo en todas partes. «Plano y uniforme» lo cubre si se entiende sin identificar puntos |
| **Mano a lo largo del vuelo** | vuelven 5 y 9 |
| **«Lo pequeño va aparte» sin bordes ni paredes** | la mano puede nacer en un borde (ya en core-sentence) |

*«Débil contando todas las especies»* no se usa para la mano, solo para el protón. *Dos precisiones de lógica en el cruce:*

1. «El color crece en algún tramo con D ≤ 4» no basta si la mano se midió a una distancia más corta que ese tramo: cabría 8 dentro y 4 fuera. Lo quita la cuenta Rⁿ < 50 del mismo informe. Hay que citarla *en* el cruce, no aparte.
2. El cruce da la dimensión donde viven los quarks y el color. La luz y la gravedad podrían tener más, como el informe ya dice de la gravedad.

## 3. El proyector de core-law

P es la media de unas simetrías g, unitarias, que respetan los productos locales.

### 3.1 Hueco: la cuerda sin orientación (R14969)

La operación Ω cambia un lado por el otro. Respeta las traslaciones (el momento es igual en los dos lados) y el conjunto de reglas, y lleva J a J̃, no a A·J + W. Con P = (1 + Ω)/2, **[P, J] no es cero.** El gravitón sobrevive.

*Arreglo 1:* escribir «orientada» en la premisa 1. *Arreglo 2, para el paso 1:* usar O + Õ, el operador de prueba en los dos lados a la vez, que sí conmuta con Ω. Sobre el gravitón h ⊗ h da χ ⊗ h + h ⊗ χ, de norma 2 × (negativa) × (positiva). La conclusión del paso 1 se mantiene. *A mano, un autor; no lo he llevado a D = 8.*

### 3.2 J: el paso «norma cero, luego W = 0» (R14966)

- *Falla como está escrito.* El resto incluye ψ⁰, y W = (ψ⁰ + ψ³)ψ² es real, no es cero y tiene norma cero.
- *La conclusión se salva.* De «el momento no cambia» sale W₀ = 0 en todo estado. Ese W no lo cumple: mueve a ψ.
- *Prueba limpia, si g respeta además los giros totales M.*
  1. Wᵘ = gJᵘg⁻¹ − Jᵘ gira con M como un vector. Es del resto y de este lado: solo lo gira S₀.
  2. W₀ = 0. Para dos corrientes, [S₀, W] = −[W₀, S] = 0: *no gira*.
  3. Un vector que no gira es cero. **W = 0.** ∎ *No usa normas ni que g conserve S.*

### 3.3 S sí sale (R14967)

**Lema.** *Si cada g respeta los dos lados, las traslaciones y los giros totales del espacio plano, entonces g deja fija la densidad S^{μν} de cada lado.*

1. Por 3.2, J y J̃ quedan fijas. Entonces X va a X + a, con a un número.
2. El giro total es M = (x ∧ p) + S₀ + S̃₀. Que no cambie da a ∧ p + W₀ + W̃₀ = 0, con W = gSg⁻¹ − S. Vale para todo p: a = 0 y **W₀ = −W̃₀**.
3. W̃₀ no toca los campos de este lado. Luego W₀ tampoco.
4. Para dos corrientes, [A₀, B] = −[B₀, A]. Escribo S′ = gSg⁻¹. Entonces
   - [S′₀ᵃ, S′ᵇ] = fᵃᵇᶜ S′ᶜ, porque g respeta los productos;
   - [S′₀ᵃ, S′ᵇ] = [S₀ᵃ, S′ᵇ] = −[S′₀ᵇ, Sᵃ] = −[S₀ᵇ, Sᵃ] = fᵃᵇᶜ Sᶜ, usando el punto 3 dos veces.
5. Luego fᵃᵇᶜ(S′ᶜ − Sᶜ) = 0. so(1, D − 1) es semisimple para D ≥ 3: **S′ = S.** ∎

*Más simple cuando hay G.* ψ es lo que queda al juntar J con G. Si g lleva G a ±G, lleva ψ a ±ψ, y ψψ no cambia. **El ejemplo de core-law, «una g puede girar unas direcciones», no cumple sus propias condiciones:** o mueve el momento o estropea G.

**Qué queda impuesto en la 3′:** que el descarte sea una media de simetrías que respetan el espacio plano y cada lado. *Qué sigue impuesto en la 3:* que el giro propio exista repartido punto a punto. El lema dice que sobrevive, no que existe.

*No cubierto:* descartes que no son medias de un grupo (simetrías sin inversa). Ahí 3′ se impone entera, como ya dice el texto.

### 3.4 «Linealmente» sobra (R14968)

1. n ≤ 1 sale del gravitón (R14721), sin usar el proyector ni el cierre lineal.
2. Con n ≤ 1 no hay reglas de peso 1/2 ni 1 (R14821, R14822).
3. Quedan T y G. Su producto más ligero, TG, pesa 2 + 3/2 = 7/2. Los polos llegan a peso 2 en GG, 5/2 en TG y 3 en TT. *No cabe ningún producto.* **El cierre es lineal porque no puede ser otra cosa.**

| Uso en core-law (R14784) | Sin «linealmente» |
|---|---|
| 3′, punto 2: G va a a·G | la única regla de peso 3/2 sigue siendo G |
| 2.2 a: no hay más reglas ni fantasmas | punto 2 |
| topes, y contenido 3 en D = 8 | totales 26 y 15, por R14822 |

*No hay círculo:* R14721, R14821 y R14822 no usan 3′. **El precio** son las hipótesis de R14822: Q polinómica y con Q² = 0, reglas independientes, fantasmas habituales. «Las cuentas cierran» se queda; «linealmente» se va.

## 4. core-price, 3.2.1 y 3.3.4 a 3.3.6 (R14970)

- **3.2.1 aguanta.** Con ω = −1 los espines del sector girado serían 1/4 más medios; j tiene espín 1. Como κ es de orden 2, j y j† salen de la misma línea, así que comparten ε, y ⟨j j†⟩ fija ε = +1.
- **3.3.5 aguanta.** He rehecho exponentes, intercambio y fusión. Por código, las 256 combinaciones de paridades de cuatro campos y las tres parejas vecinas: 768 casos.
- *Precisión:* un campo desplazado conjugado lleva carga −λ − w, no −λ + w. Es de la clase desplazada porque 2w está en L, y su signo se absorbe en la definición. El texto dice «unitaria» y se lo salta.
- *Uso esencial de E₆:* w² = 2. Con otra norma los exponentes no serían enteros.
- 3.3.4 y 3.3.6: sin objeción. No he vuelto a mirar H1 y H2, ni más de un lazo.

## 5. Correcciones propuestas

| Dónde | Debe decir |
|---|---|
| core-law, línea 3 y F2; core-lightroad, paso 1; core-joints3, fila 9, 7, 5; core-sentence, paso 1 | «los impares, donde un quark casi a la velocidad de la luz no tiene mano». F2 como en 2.4 |
| core-lightroad O1; R14860 | «dos polarizaciones que se convierten una en otra al girar alrededor del rayo» |
| core-lightroad P1 | añadir «local, con un solo tiempo» |
| core-lightroad, sección 4 | citar Rⁿ < 50 dentro del cruce |
| core-law 1a | «cerrada *y orientada*» |
| core-law 4c; premisa 4 | quitar «linealmente»; añadir las hipótesis de R14822 a 4d |
| core-law, 3′ | «los descartes son medias de simetrías que respetan cada lado, las traslaciones y los giros»; para ellas 3′ se deduce |
| R14789 | quitar «under linear closure»; añadir orientación y S |
| R14784 | sustituida por R14968 |
| R13001, R14865 | añadir «hand = transverse rotation, SO(D − 2)» |

**Lo que no cambia:** 10, 8, 6 y 2 fuera, igual que antes. El camino C aguanta el 5 y el 9 también por el protón, si se acepta su estimación.

## 6. Límites

- Misma línea y mismo modelo que los autores.
- El programa comprueba manos, pesos de E₇, un ejemplo de norma cero, un rango y signos. *No demuestra* los lemas de 3.
- La cuerda de 2.3 usa el espectro habitual de K3 (56 y 133 con manos opuestas en D = 6), *conocido, de memoria; no he abierto una fuente*. No he calculado su función de un lazo.
- Las premisas de localidad y energía positiva del teorema de la antipartícula son de libro; tampoco he abierto fuente.
- *No revisado:* la estimación del protón, core-observer, H1 y H2.
- *Ejecutado:* `core_review14.py` y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14960 | Second reading: in D = 2, 6, 10, ... every massless particle of any spin has an antiparticle of the same hand, because representations of SO(D-2) are self-conjugate there; pseudo-real doublets, mirror pairs and the Higgs do not change it | symbolic, known physics; numbers by code |
| R14961 | Correction: with a gauge-invariant real mass a quark at rest does have a hand in odd D, SO(D-1); in D = 5 and 9 its antiparticle has the opposite one, so doublets of mass +m and singlets of mass -m reproduce the whole observed table in D = 5 without breaking the weak force | symbolic; hands by code |
| R14962 | Closed string example in D = 5: E8 x E8 on K3 x S1, standard embedding, Wilson line along the U(1) of E7 commuting with SU(3) x SU(2) x SU(4); below the circle levels every weak-doublet triplet has one rest hand and every weak-doublet antitriplet the other, gaugini included | symbolic, exact charges by code; K3 spectrum from literature, not reopened |
| R14963 | The hand must be the turn seen along the flight of a fast quark, SO(D-2); then all odd D fall. The observed fact to carry to other D is the four-box table quark/antiquark by hand: its P half alone survives in D = 6 and 10 | symbolic |
| R14964 | Two massless waves of light do not give D >= 4 by counting: D = 3 with one small direction has two; two polarisations turned into each other around the ray do | symbolic |
| R14965 | Silent premises of the hand: one time (4 + 2 conjugates like 3 + 1), locality and positive energy for the antiparticle, orientable space without walls; crossing with the proton also needs the bound R^n < 50 | symbolic; the theorem on antiparticles from literature |
| R14966 | The deduction that averaging projectors commute with J holds for symmetries that keep each side; 'zero norm, hence W = 0' fails with timelike own spin, (psi0 + psi3) psi2, and is replaced by [S0, W] = -[W0, S] = 0 for a vector W | symbolic, by hand |
| R14967 | If every averaged symmetry keeps each side, translations and total rotations of flat space, the local own spin density of each side is fixed: S also survives, so 3' is deduced for such projectors; existence of the local own spin stays imposed | symbolic, by hand; semisimple step by code |
| R14968 | 'Linearly' is not needed anywhere in core-law: with at most one weight-3/2 rule and R14821, R14822 only T and G remain, and their products start at weight 7/2, above every pole, so linear closure is a consequence | symbolic |
| R14969 | 'Oriented' is a missing premise: worldsheet parity respects translations and rules but exchanges J and J~; step 1 still follows for unoriented strings with the test operator summed over both sides | symbolic, by hand |
| R14970 | Second reading of R14753 and R14754: the exchange sign and the explicit shifted products hold under H1 and H2, fusion and exchange checked for all parities of four fields | symbolic; signs by code |

**Dependencias:** R14961 de R14960; R14962 de R14961; R14963 de R14961, R8382 y R8383; R14966 de R14789; R14967 de R14966; R14968 de R14721, R14821 y R14822; R14969 de R14724 y R14730; R14970 de R14753 y R14754. **Pasan a depender:** R14780 de R14963, R14967 y R14968; R14865 y R13001 de R14963. R14971 a R14979 quedan libres.

**Mapa:** ninguna cuerda cambia de estado. Ley, línea 3a: *vivo*, con F2 reescrita.

## 8. Siguiente paso

Cambiar F2, «orientada» y «linealmente» en core-law. Después, un solo punto para otro modelo: el lema de 3.3, pasos 2 a 4. *De él depende decir que el giro propio sobrevive sin imponerlo.*

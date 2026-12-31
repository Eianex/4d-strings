- **Eslabón de la ley:** el último paso, leído hacia delante. Si D = 4, ¿qué hay en el mundo? **Decisión en 4D que cambia:** a *toda* candidata se le pueden exigir tres cosas sin elegir cuerda ni niveles: todas las fuerzas en el lado de 24; un compañero doble del gravitón; y una sola intensidad para la gravedad y las fuerzas. Las cargas sueltas y los monopolos *no* se pueden exigir con esta lista.
- **Impuesto:** las 11 filas de core-final @ 461cbfb6, seis de sus ocho suposiciones, F1 a F3 y la frase de las cargas. *No uso (U), ni (A0), ni la fila 13.*
- **Deducido:** lo de la tabla de la sección 1. *Casi todo está en los libros.* Lo que se gana es que pide menos.
- **Seguir o cerrar:** **se cumple la condición de seguir, por poco.** Hay consecuencias que no se metieron. *Ninguna es una prueba al alcance, y ninguna distingue esta ley de otra cuerda cerrada con quarks.* Aquí se cierra la búsqueda de consecuencias.

# core-musts: lo que tiene que contener cualquier mundo de la ley en 4 dimensiones

> **Nota del 31 de diciembre de 2026, integración 102.** Registrado como R16570 a R16576. Está hecho sobre 461cbfb6, con una lista de 29 frases; hoy son 30. Programa repetido: misma salida.

## Una página para el propietario

**La pregunta.** La ley da 4 dimensiones. Con esas mismas condiciones, sin elegir una cuerda, ¿qué más tiene que haber?

**Paso 1. El giro va en un lado y las cargas en el otro.**
- El quark gira 1/2. Ese medio solo cabe en un lado de 12.
- Supongamos una fuerza nacida en ese mismo lado. La gravedad tira de su portador. Mirada al revés, esa misma unión convierte un gravitón en un portador.
- La pieza que hace ese cambio también actúa sobre el quark: le da la vuelta al giro *sin tocar su peso*.
- Habría entonces dos quarks iguales, uno de cada mano, y la fuerza débil sentiría a los dos. *Eso no se ve.*
- **Luego el color, la débil, la electricidad y cualquier otra fuerza nacen en el lado de 24.** Y el otro lado es de 12: no puede haber dos de 12.

**Paso 2. El presupuesto.** De los 24 sitios, el espacio usa 2. Quedan 24 − 2 = 22 para todas las fuerzas. Las nuestras usan como mucho 8 + 3 + 1 = 12. **Sobran al menos 10**, para algo que no vemos. *Puede ser todo muy pesado.*

**Paso 3. El gravitón no viene solo.** Cada lado puede girar hacia una mano o hacia la otra: 2 × 2 = 4 estados. Dos son el gravitón. Los otros dos tienen giro 0: uno cambia la intensidad de las fuerzas, el *dilatón*; el otro es el *axión*. **Se unen a dos gluones exactamente con la misma fuerza que el gravitón.** Y lo mismo a dos W, o a dos portadores de una fuerza oculta.

**Paso 4. Una sola intensidad.** Un gluon y un gravitón llevan la misma mitad derecha. Solo cambia la izquierda. Por eso sus intensidades quedan atadas:

> k × α = 8 × G × (masa de la cuerda)²

G es la gravedad, α la intensidad de una fuerza y k su *nivel*, cuántas copias la forman. **No se había metido: sale.** Ya estaba en los libros, con más hipótesis.

**Paso 5. Copias que giran más.** Se añade una vibración a cada lado: el giro sube 1 + 1 = 2.
- quark: 1/2 + 2 = 5/2;
- gluon: 1 + 2 = 3;
- gravitón: 2 + 2 = 4.

Todas con la misma masa, el doble de la de la cuerda: G × masa² = k × α ÷ 2. Con k × α = 1/25 son 1,7 · 10¹⁸ GeV.

**Qué se puede medir.** Hoy, poco. Un dilatón sin masa ya está descartado, así que *algo* tiene que darle masa, y la ley no dice qué. Las copias pesan unas 10¹⁴ veces más de lo que alcanza el LHC. La relación del paso 4 no se comprueba sin conocer k y toda la materia hasta esa energía.

**Lo primero que falla.** Son consecuencias a primer orden, y descansan en suposiciones sin demostrar, sobre todo en que una cuerda corta actúa como un punto. *Ninguna explica por qué hay 4 dimensiones, ni las tres familias, ni las masas.* **Confianza:** *a mano, un autor, sin revisar; las cuentas, con programa exacto.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16570 a R16576, propuestas; R16577 a R16589 quedan libres. Programa: [core_musts.py](../scripts/core_musts.py), unos segundos; salida: [core_musts.txt](../data/core_musts.txt). No reclamo novedad.*

## 1. La tabla

«L1 a L8» son los lemas de core-final. Juntos piden las filas 1 a 5, 7, 9, 11 y 12, y (P), (W), (S′), (J), (R), (O).

| Consecuencia en D = 4 | Filas y suposiciones | ¿Se metió? | ¿Conocida? | ¿La puede contradecir un experimento? |
|---|---|---|---|---|
| Un lado de 24 y otro de 12; ninguna fuerza en el de 12, ni oculta | L1 a L8, 8, F1 a F3, la frase de las cargas; el antiquark con cargas opuestas, *medido* | no | sí: Dixon, Kaplunovsky y Vafa, 1987; aquí sin su regla de compañeros | no hoy |
| Nuestras fuerzas usan menos de 12 de 22; sobran más de 10 | lo anterior | no | sí; R14543 | no |
| Dilatón y axión, sin masa *a primer orden* | L1, 7, 24 + 12 | no | sí; R14540 | un dilatón sin masa: **ya excluido**. Pesado: no |
| Los dos se unen a dos portadores iguales con la fuerza del gravitón, en *toda* fuerza | L1 a L6, 8 | no | sí; R13190 da la f del axión | si apareciera un axión o un dilatón ligero, sí: *sus acoplos relativos*, corregidos hasta baja energía |
| k α = 8 G M_s², la misma para toda fuerza | L1 a L6, 8 | no | sí; R12540, R14120 | no directamente: pide k y la materia hasta 10¹⁷ GeV |
| Copias de giro 5/2, 3 y 4 en 2M_s; G M² = k α/2 | L1; la relación, además lo anterior | no | sí; R14541 | en principio, a unos 10¹⁸ GeV |
| Cargas fraccionarias sueltas; monopolos | **no sale** de las 11 filas | – | Schellekens 1990; R14545, R12227 | – |

**Lo que era contenido puesto, y no cuenta:** que hay gravitón, gluones, W y quarks; que los quarks tienen mano; que el contenido es 24 y 12.

**Qué cambia respecto a core-mustsee.** La lista es casi la misma. Allí el paso «ninguna fuerza en el lado de 12» usaba la regla de los compañeros de la superficie, {G, G} = 2T (R14466). *Aquí no aparece: basta que la gravedad tire del portador.* La relación de intensidades tampoco pide ya un círculo en su radio especial (R14120), ni la suma sobre el toro.

## 2. El presupuesto (R16570, R16571)

Notación de core-final. S: giro propio, corriente de nivel 1 del lado de 12. e, ē: polarizaciones de las dos manos, e·ē = 1. ε: longitud de la cuerda corta. |±1⟩: giro propio ±1, coste 1/2.

**2.1 Una fuerza en un lado de 12 trae una corriente que gira.** Sea A un lado de 12 y V un portador sin masa que allí es χ^r: coste 1/2 y giro 0. El otro lado pone el giro ±1.
1. *La unión existe.* La gravedad tira de V: gravitón + V → V, con coeficiente N ≠ 0 (fila 7 con (P), L4). Tres partículas sin masa con esas manos tienen un solo vértice covariante, y su constante es N (filas 2 y 9).
2. *Se lee dos veces, sin cruzar nada.* Es siempre el mismo proceso: entran las mismas dos y sale la misma. Solo cambia quién es la corta. Con el gravitón corto da N z² a orden ε⁰. Con V corta da N z² a orden ε¹ (programa).
3. *Qué campo lo hace.* El gravitón largo pasa de |+1⟩ a χ^r en el lado A. El otro lado no cambia. El campo tiene que bajar S en 1. Es lineal en la polarización e de V, luego gira +1 en total. Hacen falta dos X de giro +1.
   - Con peso 3, dos X dejan peso 1 para el resto.
   - Con peso 2, 𝒢 solo ayuda si el campo tiene una X; el giro no cuadra. Con peso 1, sin X, tampoco.
   - El resto no puede ser (1/2, 1/2): sería e^(−iφ) solo, y no llega a χ^r.
   - **Luego hay un campo local C⁻ʳ del lado A, de peso 1 y giro −1.** Su adjunto es C⁺ʳ.
4. *Su forma.* El giro ya cuesta 1/2, así que C^{±r} = e^{±iφ}χ^r, con χ^r de peso 1/2: un fermión libre. Tomo la base real del espacio de todos los χ^r de esas fuerzas. Entonces Σ_r [C₀⁺ʳ, C₀⁻ʳ] = n S₀, con n el número de portadores.

**2.2 Actúa sobre el quark.** Sea |q⟩ un quark sin masa con S = +1/2 en A. Coste: 1/8 + 3/8.
1. En las cuerdas físicas L₀ − L̄₀ es fijo. Por eso los modos de C son enteros, y C₀ no cambia la masa.
2. C₀⁺ʳ|q⟩ = 0: giro 3/2 cuesta 9/8. Luego Σ_r |C₀⁻ʳ q|² = n/2 > 0.
3. **Existe otra partícula sin masa, con S = −1/2 y las mismas cargas del otro lado.** Bajo la fuerza de A está en (adjunta) × (la del quark).

**2.3 Las nuestras no caben ahí.** Con quarks de F2:
- *Color en A:* los χ^r tienen modos enteros sobre el quark, y cuestan n/16. Con n = 8 es 1/2, más que 3/8. **No hay quark sin masa.** Ni siquiera hace falta la mano. *En general, en A caben seis portadores como mucho.*
- *Débil en A:* 3 × 2 = 4 + 2, sin singlete. La compañera de S = −1/2 siente la débil y tiene color. Su antipartícula gira +1/2: contra F2.
- *Hipercarga o cualquier fuerza oculta en A:* la compañera conserva color y débil. Contra F2 otra vez. *Vale para las fuerzas de nuestro mundo, las que la gravedad siente.*

*F2 habla del antiquark; que lleve las cargas opuestas está medido. En D = 4 core-final no lo deduce.*

**2.4 No hay 12 + 12.** Color y débil irían enteros en el lado B, donde el quark no pone giro.
1. Allí los modos de χ son semienteros. Un χ activo gasta el 1/2 entero y da la adjunta, no un quark. Las cargas del quark salen de corrientes *de más*, que conmutan con χ (los fermiones libres se separan; hecho conocido).
2. Sitio: 12 − 2 − 1 − 11/2 = 7/2. Caben los niveles (1, 1) y (1, 2). El quark cuesta 7/12 o 25/48. *Los dos pasan de 1/2.* ∎

Sale lo mismo que R11000 y R15260, por un camino sin {G, G} = 2T. Con F1, 24 + 24 está fuera. **Queda 24 + 12, con todas las fuerzas en el 24.**

**2.5 Lo que cabe.** Color de nivel k₃: 8k₃/(k₃ + 3) < 8. Débil: 3k₂/(k₂ + 2) < 3. Hipercarga: 1.

| Niveles (k₃, k₂) | Color | Débil | Hipercarga | Sobra de 22 |
|---|---:|---:|---:|---:|
| (1, 1) | 2 | 1 | 1 | 18 |
| (2, 2) | 16/5 | 3/2 | 1 | 16,3 |
| sin tope | 8 | 3 | 1 | 10 |

El máximo es 22 cargas que conmutan entre sí. *«Sobra» es sitio de vibraciones, no una lista de partículas ligeras.*

## 3. Los compañeros de la gravedad (R16572, R16573)

**Quién los obliga.** El gravitón es α₋₁^{±} ⊗ |±1⟩, con la misma mano en los dos lados. L1 dice que las vibraciones de X son libres. Luego también está α₋₁^{∓} ⊗ |±1⟩: dos estados de giro 0, con el mismo nivel y por tanto sin masa. *Filas 1, 3, 4, 5, 7 y 12.* El campo B es uno de los dos.

**Cómo se unen a las fuerzas.** Gluon corto de polarización e sobre un gluon largo w^a ⊗ |v⟩ del mismo color, con p_⊥ = zē:

> w^a ⊗ |v⟩ → −ε N z² (ē·α₋₁) ⊗ |v⟩, con el mismo número para v = −1 y v = +1.

- v = −1 da el gravitón. v = +1 da giro 0. **El lado derecho es un testigo: no se toca.**
- *Ningún otro campo entra.* Para dar z² con peso 3 harían falta dos X, y con la polarización son tres índices de giro ±1: no suman cero. ∂X^e J, de peso 2, cambiaría vibraciones de una cuerda pesada sin dar z; lo excluye L3.
- En campos: φ = (dilatón + i axión)/√2 se une a F² y F·F̃ con 2κ, κ² = 8πG. Es la misma para cada fuerza, con sus portadores bien normalizados. **El nivel desaparece.** Escrito con F sin normalizar, reaparece como k₃ : k₂.
- Equivale a f = α M_P/(2√2 π), con α la de la fuerza en la escala de la cuerda (R13190).

**Lo que el primer orden no dice.**
- *La masa.* Ni la del dilatón ni la del axión. Un axión puede ser comido por una fuerza anómala (R14540).
- *Si el axión es ligero, o si arregla la fuerza fuerte.* En M56 no lo hace (R12160).
- *Límites abiertos aquí:* una fuerza extra tan intensa como la gravedad no llega más allá de 38,6 μm ([arXiv:2002.11761](https://arxiv.org/abs/2002.11761), resumen). Titanio y platino caen igual hasta unas pocas partes en 10¹⁵ ([arXiv:2209.15487](https://arxiv.org/abs/2209.15487), resumen). *El registro traduce lo primero a unos 5 meV para el dilatón (R12230, estimación).*

## 4. La relación de intensidades (R16574)

1. *Gluon corto sobre gravitón largo.* El término J₋₁L₁ de 𝒢 da J₋₁ᵇ|0⟩ con (N₁/√2)√(k/2) z²/√2. Es el proceso de 2.1.2, con el gluon en el lado de 24, y tiene que valer lo mismo que el gravitón corto, N z²/2.
2. Por eso la mitad izquierda del gluon es justo J₋₁|0⟩, y **N₁ = N √(2/k)**.
3. En campos el gravitón tira con 2κ(e·p)² y el gluon con 2g(e·p)T. Sale

> g² k = 4κ²/α′ = 32πG/α′, es decir, **G M_s² = k α/8**, con M_s² = 1/α′.

4. *Vale para cada fuerza, oculta o no.* Para la hipercarga, k_Y es la norma de su corriente.

**De qué cuelga.** (P): sin tirón, N = 0. (J): la fuerza y el gravitón comparten la misma álgebra. (R): T_a hermítica, k > 0. (O): leer los dos primeros órdenes. *No usa (A0): los dos lados de la igualdad son el mismo proceso, así que no hay cruce.*

**Qué se mide y qué no.**
- Medidas: G y, a baja energía, α₃, α₂ y α_em.
- Sin medir: M_s, k₃, k₂, k_Y y la materia intermedia.
- *Queda una consecuencia sin M_s:* α₂/α₃ = k₃/k₂, cociente de enteros, en la escala de la cuerda. Con k libre no refuta nada.
- Vale a primer orden. Los lazos la corrigen.

## 5. Las copias pesadas (R16575)

L1 deja añadir una vibración a cada lado del mismo estado. Cada una cuesta 1, y M² = 4/α′ = 4M_s².

| | Giro en el lado de 24 | Giro en el lado de 12 | Total | Primera copia |
|---|---:|---:|---:|---:|
| quark, electrón | 0 | 1/2 | 1/2 | 1 + 3/2 = **5/2** |
| gluon, W, fotón | 0 | 1 | 1 | 1 + 2 = **3** |
| gravitón | 1 | 1 | 2 | 2 + 2 = **4** |

- *Relación sin el interior:* G M² = k α/2, igual para las tres.
- Una dimensión escondida también da copias, pero *con el mismo giro*. Que el giro suba 2 es la señal de la cuerda.
- Puede haber copias más ligeras hechas con el interior. Las de aquí son las obligadas.
- El electrón no está en las filas; entra si es una vibración sin masa de la misma cuerda.

## 6. La carga (R16576)

- **Fracciones y monopolos: nada.** La prueba de Schellekens usa la suma sobre el toro. De los lazos, la lista solo tiene la fila 13: el primer efecto que distingue las manos. *Para exigirlas hace falta una frase más: que el lazo de una cuerda sola sea coherente.* Con ella vuelve R14545. *No la añado.*
- **El signo del lado de 12**, (−1)^{2S}, separa fermiones de bosones. *Es la vuelta entera de siempre.* No separa materia de fuerza: el Higgs lleva el signo de los gluones.
- **Lo que sí separa** es 2.3: la fuerza de cualquier portador nace en el 24. Todo el giro 1/2 nace en el 12.

## 7. Límites

1. Un autor, a mano. El programa comprueba los tres vértices, la constante, las matrices de C y los niveles. *No comprueba que la lista de campos esté completa.*
2. Hereda todo lo de core-final: (O), (S′) y (J) no están demostradas, y ningún otro modelo ha leído ese texto entero.
3. El paso más débil es 2.1.3, la lista de campos con la cuerda corta cargada. El segundo, el vértice único con tres patas sin masa en D = 4: lo tomo de la covariancia compleja de las filas 2 y 9.
4. Dixon, Kaplunovsky y Vafa: no los he abierto en esta tarea; la cita es la de core-split12. Tampoco Schellekens; la de core-mustsee.
5. La propuesta de core-lesso de sustituir (O) está solo esbozada en D = 4. Por eso aquí sigue (O).
6. **Ejecutado:** `core_musts.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16570 | In D = 4, if gravity pulls a massless vector whose interior half sits on a side of content 12, the same vertex read with the vector short gives weight-one currents of own spin +-1; on a massless spin 1/2 string of that side they make its opposite hand at equal mass, so with F2 no force of our world, hidden or not, sits on the side of the quark's spin; no surface supersymmetry is used | symbolic, by hand; matrices by code; conditional on the rows and (P), (W), (S'), (J), (R), (O), and on the measured charges of the antiquark; result known (Dixon, Kaplunovsky, Vafa) |
| R16571 | Hence the sides are 24 + 12 in D = 4 (12 + 12 leaves room 7/2 for the extra currents and a quark doublet of cost 7/12 or 25/48), all forces share the 22 and more than 10 is left at any level | symbolic; second road to R11000, R15260 and R14543 |
| R16572 | Lemma 1 of core-final with sides 24 + 12 forces two helicity-zero partners of the graviton, massless at lowest order; their masses are not fixed | symbolic, by hand; known; fewer hypotheses than R14540 |
| R16573 | They join two equal force carriers with the same number as the graviton, for every force and any level, because the right half is a spectator | symbolic, exact vertex by code; conditional on the field list; known; agrees with R13190 |
| R16574 | g^2 k = 32 pi G / alpha' follows from the rows with (P), (J), (R), (O): graviton + gluon -> gluon read with either one short; no crossing, no (A0), no torus, no special circle | symbolic, by hand and code; known relation; third road to R12540, R14120 |
| R16575 | First copies with two more units of spin (5/2, 3, 4) at M^2 = 4/alpha', with G M^2 = k alpha / 2, need only Lemma 1 and R16574 | symbolic; known; fewer hypotheses than R14541 |
| R16576 | VERDICT: the 11 rows say nothing on loose fractional charges or monopoles, which need the closed loop of one string; no consequence found can be tested today against the law itself | verdict, by reading |

Dependencias: R16570 a R16575 de R16180; R16571 de R16570; R16573 de R16572; R16575 de R16574.

**Mapa:** ninguna cuerda cambia de estado. Ley: *vivo*.

## 9. Siguiente paso

1. *Para otro lector:* atacar 2.1.3. ¿Puede un campo distinto de C⁻ʳ llevar el gravitón largo al portador?
2. *Para la ley:* no buscar más consecuencias con estas filas. La pregunta que decide si hay más es la de core-twocuts, el lazo cerrado: con él entran las cargas fraccionarias.

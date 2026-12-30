- **Eslabón de la ley:** si tiene una consecuencia que la pueda tumbar y que no dependa del modelo. **Decisión en 4D que cambia:** queda *una* prueba, la dimensión solo para la gravedad, con frase más estrecha. El espín 3/2 deja de anunciarse como prueba.
- **Impuesto:** cuerda cerrada; fuerzas y quarks son *vibraciones* suyas; floja en todas partes, también dentro.
- **Deducido:** toda copia del gravitón trae una del gluon; un espín 3/2 elemental de carga 1 pesa al menos 8 · 10¹⁷ GeV.
- **Seguir o cerrar:** **se cierra.** Ninguna de las dos toca el camino 26 → 10 → 4. Buscar más prohibiciones de este tipo no lo arregla.

# core-forbid: intento de romper las dos prohibiciones

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14640 a R14647. Programa repetido, misma salida.

## Una página para el propietario

**Primera: «no hay una dimensión que solo sienta la gravedad».** *Aguanta en un régimen, y ya sé dónde cae.*

1. En nuestra cuerda, el gravitón y el gluon comparten media pieza. Si el gravitón tiene una copia pesada, cambio la otra media y sale una copia del gluon.
2. Una dimensión de 30 milésimas de milímetro traería unos 5 · 10¹⁴ gluones pesados al alcance del LHC. No están.
3. **Dónde falla.** Hay una cuerda *cerrada* y *floja* en la que una fuerza no es una vibración: nace en un punto donde un campo se encoge hasta tamaño cero. Witten lo encontró en 1995. Ahí la fuerza se queda pegada, y alrededor cabe una dimensión de una micra que ella no siente.
4. Luego «cerrada y floja» no basta. Hay que decir *vibraciones*.

> **Frase que sobrevive.** Ver en la gravedad la escalera de una dimensión escondida de micras tumba que nuestras fuerzas y los quarks sean vibraciones de una cuerda cerrada, floja también por dentro.

**Segunda: «no hay una partícula ligera y elemental de espín 3/2 con carga».** *Es más cierta de lo que se decía, pero no sirve de prueba.*

1. Girar 3/2 se reparte 1 + 1/2. El 1 gasta todo lo que hay en su lado.
2. Llevar carga cuesta más. Ese gasto extra es masa: **M² ≥ Q² × α ÷ (2G).** Para carga 1, unos 8 · 10¹⁷ GeV. No depende del interior ni de cuántas copias forman cada fuerza.
3. **Dónde falla como prueba.** Una partícula de espín 3/2 *compuesta* sí puede ser ligera: la Δ de la física nuclear lo es. Y la teoría de campos de siempre ya dice que una con carga deja de parecer un punto hacia los 2M. Si el LHC viera una, *lo natural sería pensar que es compuesta*, y nuestra ley seguiría en pie.

> **Frase que sobrevive.** En una cuerda cerrada floja, toda vibración de espín 3/2 y carga Q pesa al menos Q × √(α ÷ 2G). Encontrar una más ligera tumba la ley *solo si se demuestra que no es compuesta*, y no sabemos cómo se haría.

**Lo que hay medido.**

| Qué | Resultado | Fecha |
|---|---|---|
| La mayor dimensión circular | radio menor que 30 milésimas de milímetro | 2020 |
| Top excitado de espín 3/2 | si existe, pesa más de 1,7 TeV | 2024 |
| Fuerza del color hasta 1,6 TeV | sin rastro de copias | 2024 |

**¿Distinguen nuestra ley de otras ideas? No.**

- *De otra cuerda cerrada floja:* nada. Todas dicen lo mismo.
- *De la física de siempre con gravedad y cuatro dimensiones:* tampoco. No ver nada es lo que ella espera.
- *De los mundos donde nuestras fuerzas viven pegadas a una hoja o a un punto:* la primera sí, **pero solo si se ve la dimensión**, y entonces ganan ellos.

**Lo primero que falla.** Son pruebas para perder, no para ganar. *Ninguna usa que el camino sea 26 → 10 → 4.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14640 a R14647, solo propuestas. Lector distinto del autor de core-mustsee, misma línea y mismo modelo: no es una revisión de fuera. Programa: [core_forbid.py](../scripts/core_forbid.py), un segundo; salida: [core_forbid.txt](../data/core_forbid.txt). Las pruebas son a mano. Casi todo es física conocida; *no reclamo novedad*.

*Aviso sobre los números.* El encargo llama R14547 a la dimensión solo para la gravedad. En el informe original esa es **R13180 y R13181**; R14547 es «ninguna fuerza nace en el lado de 12». Reviso las tres y R14549.

**Símbolos.** M_s: masa de la cuerda. k: nivel. A = k × α, con G M_s² = A/8. *Coste sobrante* ε: lo que un estado gasta por encima de lo que tiene un estado sin masa; M² = 4 ε M_s².

## 1. Hipótesis, una a una

| Hipótesis | Dimensión solo de la gravedad | Espín 3/2 con carga |
|---|---|---|
| Los dos lados (24, coste 1) y (12, coste 1/2) | **no usa los números**; solo que gravitón y gluon comparten el lado de 12 | **sí**: costes 1 y 1/2, espín propio 0 y 1 |
| Fuerzas y quarks son vibraciones | **sí, es la que decide** | sí |
| Floja también por dentro | sí | sí, para tomar la masa a primer orden |
| Producto «espacio × interior» | sí | sí |
| Normas positivas, un vacío | sí | sí |
| Supersimetría de superficie | no | solo si la fuerza naciera en el lado de 12 |
| Volumen grande o pequeño | no importa | no importa |
| Quarks con mano | no | **no hace falta** (corrige R14549) |
| Red, planos, giros, supersimetría en el espacio | no | no |

## 2. La dimensión solo para la gravedad

**Mi deducción**, hecha antes de leer la suya. Un portador que un quark-vibración siente a momento cero es una corriente izquierda J de peso (1, 0). Copia del gravitón: ∂X ψ O. Entonces J₋₁O ψ existe, porque |J₋₁O|² = k|O|² + |J₁O|² > 0. *Coincide con R13220.*

**Ataques.**

| Ataque | Resultado |
|---|---|
| Fuerza en un sector torcido, pegada a un punto fijo de una dirección grande | **no se puede**: su portador pide coste interior derecho 0, y un campo torcido por un giro que toca los dos lados de esa dirección gasta más de 0 a la derecha |
| Interior sin geometría | incluido; la prueba solo usa pesos |
| 12 + 12, fuerzas en los dos lados | la copia χO tiene norma k × (norma de O) si O cuesta menos de 1/2: también existe. El quark no cabe ahí (R11000) |
| 12 + 12, fuerzas de Ramond y Ramond | **escapa**: pueden vivir en un punto, pero ninguna vibración lleva su carga |
| Acoplo minúsculo | con vibraciones no se puede: α medida pide volumen = g²/α, y no baja de una celda |
| Garganta con dilatón | la corriente J está en toda ella; una fuerza pegada al fondo no es vibración |
| Undécima dirección, cuerda fuerte | **escapa**; ya en R13247. Está fuera de «floja» |
| **Instantón pequeño** | **escapa siendo la cuerda cerrada y floja**; ver abajo |
| Imitarla sin dimensión, con muchas partículas ocultas ligeras | no llega: faltan 57 órdenes |

### 2.1 El contraejemplo (R14641)

[Witten](https://arxiv.org/abs/hep-th/9511030) (abierto el resumen, la introducción y el principio de la sección 2): cuando un instantón de SO(32) se encoge, aparece una fuerza Sp(k) pegada a su núcleo. Es un efecto que «no se puede apagar haciendo menor el acoplo». [Benakli y Oz](https://arxiv.org/abs/hep-th/9910090) (abiertos el resumen y las secciones 2 y 3) ponen ahí las fuerzas del Modelo Estándar:

        α = 2π² l² ÷ V(P¹)        no depende del acoplo de la cuerda

Las cuatro direcciones de K3 no las siente esa fuerza. Con sus fórmulas y 1/α = 10:

| Acoplo de la cuerda | M_s | Direcciones grandes | Radio |
|---:|---:|---:|---:|
| 1 | 5 · 10⁷ GeV | una | **0,9 μm** |
| 0,1 | 10⁷ GeV | una | **1,2 μm** |
| 1 | 10³ GeV | dos | 1,9 μm |

- *Mío, no suyo:* repartir el volumen en una o dos direcciones. Antoniadis y Pioline ([hep-th/9902055](https://arxiv.org/abs/hep-th/9902055), sección 2) hacen lo mismo en la cuerda II cerrada y también llegan a la micra.
- *Lo que le falta:* es un sector con fuerza y materia, con supersimetría. **No es un mundo con nuestros tres quarks con mano.** Tumba «cerrada y floja, luego no hay dimensión así»; no da un rival completo.
- *¿Floja en todas partes?* En el centro del instantón se abre un tubo donde el acoplo crece (Witten, introducción). Leída al pie de la letra, «floja a toda distancia» lo excluye. Leída como «el acoplo de la cuerda es pequeño», no.
- Las otras fuerzas, las de SO(32), sí sienten la dimensión, pero son casi tan débiles como la gravedad.

**Corrección a R13181 y R13223:** ver la escalera tumba «nuestras fuerzas y quarks son vibraciones de una cuerda cerrada floja por dentro». Una cuerda cerrada con acoplo pequeño podría seguir ahí.

### 2.2 ¿Se puede imitar? (R14642)

Muchas partículas ligeras ocultas también dan una corrección 1/r³: X G/(45π r²), con X = 12 N₁ + 3 N₁/₂ + N₀ ([Duff y Liu](https://arxiv.org/abs/hep-th/0003237)). A 30 μm y con X = 10⁵ es 2 · 10⁻⁵⁸. Harían falta 10³⁰ colores ocultos. *Una fuerza oculta de la cuerda no puede fingir la dimensión por esta vía.* Unas pocas partículas ligeras sí pueden fingir *una* desviación. Hace falta la escalera.

### 2.3 Sin fiarlo a un gluon de modelo

La cota de «ninguna copia por debajo de 3 TeV» venía de un modelo concreto. Hay otra vía: [CMS](https://arxiv.org/abs/2412.16665) ve la intensidad del color correr como se espera hasta 1,6 TeV. Con R = 30 μm habría 4,9 · 10¹⁴ copias por debajo. *El argumento no necesita saber cómo se rompen.*

## 3. El espín 3/2 con carga

**Mi deducción (R14643).**

1. Una partícula de espín 3/2 tiene un estado de giro 3/2. Se reparte entre los lados. En el de 24, una unidad cuesta 1. En el de 12, un giro s cuesta s²/2.
2. Repartos posibles, con lo que sobra (*exacto*):

| 24 + 12 | 1 + 1/2 | 0 + 3/2 | 2 − 1/2 |
|---|---:|---:|---:|
| ε mínimo | **0** | 5/8 | 1 |

3. Si ε < 5/8, el reparto es 1 + 1/2. El lado de 24 ya ha gastado su 1. *Todo lo que cueste la carga va a ε.*
4. Una carga Q cuesta al menos Q²/(k₂ + k_Y) = Q² α/A. El color, C/(k₃ + 3).

        M² ≥ (1 ÷ 2G) × [ Q² α + C α₃ ÷ (1 + 3α₃/A) ]        si ε < 5/8; si no, M² ≥ (5/2) M_s²

5. Con solo carga, A desaparece: **M ≥ Q √(α/2G)**. No usa el interior ni la mano de los quarks. ∎

| Espín 3/2 elemental | Masa mínima, A de 1/48 a 1 |
|---|---:|
| carga 1, sin color | 8,4 · 10¹⁷ GeV |
| top excitado | de 9 · 10¹⁷ a 1,5 · 10¹⁸ GeV |
| octete de color | de 1 · 10¹⁸ a 2 · 10¹⁸ GeV |

*Intensidades llevadas a la cuerda a un lazo, solo con partículas conocidas.* Más partículas ligeras suben α y suben la cota. El LHC está 5 · 10¹⁴ veces por debajo.

**Ataques.**

| Ataque | Resultado |
|---|---|
| Fuerza en el lado de 12 | la carga p cuesta p²/2k también ahí, por la supersimetría de superficie. Misma cota |
| Fuerza mezcla de los dos lados | la cota baja a la mitad: M² ≥ Q² α/(4G) (R14644). La alcanza justa el gravitino que da vueltas a un círculo, conocido desde Kaluza y Klein |
| Supersimetría rota por una dirección grande | hay gravitinos ligeros, pero casi neutros: a 1,7 TeV, Q² α < 8 · 10⁻³² |
| Torres al crecer el interior | las copias del gluon giran 1; su compañero, 1/2. Las de giro 3/2 son del gravitino, y la cota las cubre |
| Supersimetría extendida rota | igual; el gravitino siente su fuerza tanto como la gravedad |
| Nivel k muy alto | abarata el color, pero A ≤ 1 lo frena: ya está en la tabla |
| Lazos | mueven la masa un tanto por ciento, no 10¹⁴ veces. *Argumento físico* |
| Cuerda abierta con M_s de TeV | **escapa**: su quark excitado tiene espín 3/2 ([0808.0497](https://arxiv.org/abs/0808.0497)). No es cerrada |
| Garganta curva con hojas | **escapa**: un top de espín 3/2 cerca del TeV ([0904.4108](https://arxiv.org/abs/0904.4108), resumen e introducción). No es floja, sin fuentes y producto |
| Estados que no son vibraciones | **no demostrado** |
| **Compuesto** | **escapa dentro de la ley**: la Δ⁺⁺, o un estado atado por una fuerza oculta |

**¿Choca «ligera» con los quarks con mano?** No. El argumento de la mano sirve para otra cosa: que no exista ninguna fuerza en el lado de 12.

### 3.1 Por qué no es una prueba (R14645)

1. CMS excluye un top excitado de espín 3/2 por debajo de 1,7 TeV, con 95 % de confianza ([2410.20601](https://arxiv.org/abs/2410.20601), abierto: resumen, introducción y resultados). El propio artículo lo motiva porque el top podría ser *compuesto*.
2. Porrati y Rahman ([0812.4254](https://arxiv.org/abs/0812.4254), ecuación 86): una partícula de espín 3/2 y carga e, *sin gravedad*, deja de tener descripción puntual hacia M/√e. Para carga 1 son 1,8 M. Con la intensidad del color, 1,0 M: *nunca parece un punto*.
3. Luego «elemental y mucho más ligera que su tamaño inverso» no se puede comprobar en un acelerador. Lo observado será compuesto, o mostrará estructura enseguida.

### 3.2 La teoría de campos ya decía casi lo mismo

Con gravedad, Deser y Waldron ([hep-th/0112182](https://arxiv.org/abs/hep-th/0112182), resumen y partes) encuentran que un espín 3/2 cargado solo se propaga sin pasar la luz si su masa es del orden de Planck. En la supergravedad N = 2: M > √(2/3) × e M_Pl, con e = M/M_Pl para el gravitino ([0906.1432](https://arxiv.org/abs/0906.1432)). Como e M_Pl = √(α/2G), **es nuestra cota salvo un factor 0,8.** [2606.17139](https://arxiv.org/abs/2606.17139) (resumen, julio de 2026) lo vuelve a decir sin supersimetría. *Es una propiedad de la gravedad con carga, no de nuestra ley.* Con acoplos no mínimos se evita el problema de la luz en campos constantes, no el límite del punto 2.

## 4. Correcciones a R14547 y R14549

**R14547.** Aguanta: ψχ empareja las dos manos. *Pero para nuestras fuerzas sobra la mano.* Un fermión sin masa con su espín en el lado de 12 ya gasta allí 1/8 + 3/8 = 1/2, todo. Una carga de ese lado costaría p²/2k más. **Luego un quark sin masa no puede sentir una fuerza de ese lado, tenga mano o no** (R14647; conocido en sustancia, no abierto el original). La mano solo hace falta para que no exista ninguna fuerza así, ni siquiera una que la materia no note.

**R14549.** «Ninguna de nuestras cargas, si es ligera» aguanta, con número. «Encontrar una tumbaría la ley» **cae** sin «vibración, demostrado que no es compuesta».

## 5. ¿Distinguen la ley de otra cosa? (R14646)

| Frente a | Dimensión solo de la gravedad | Espín 3/2 |
|---|---|---|
| Otra cuerda cerrada floja, con o sin paso 4 | no | no |
| Física conocida con gravedad en 4D | no | no: la cota es casi la misma |
| Hojas, undécima dirección, instantón pequeño | sí, si se ve; ganan ellos. Ninguno la *exige* | no |
| Cuerda abierta de TeV | en parte | sí en principio, con más señales: gluones de espín 2 a la misma masa |
| 26 → 10 → 4 | **nada** | usa los costes 1 y 1/2, comunes a toda heterótica |

## 6. Datos de hoy

| Dato | Valor | Fuente abierta |
|---|---|---|
| Mayor dimensión circular | radio < 30 μm; fuerza como la gravedad, alcance < 38,6 μm (95 %) | [2002.11761](https://arxiv.org/abs/2002.11761), resultados; PRL 2020 |
| ¿Algo mejor desde entonces? | la revisión de mayo de 2026 sigue citando la balanza hasta 52 μm; no he visto un radio mejor para una sola dimensión | [2605.18212](https://arxiv.org/abs/2605.18212), partes |
| Dimensión oscura propuesta | de 1 a 10 μm: **sin explorar** | [2403.12899](https://arxiv.org/abs/2403.12899), partes |
| Top excitado, espín 3/2 | > 1,7 TeV | 2410.20601, partes; octubre de 2024 |
| Carrera del color | normal de 0,1 a 1,6 TeV | 2412.16665, resumen y conclusión |

## 7. Impuesto, deducido, contraejemplo

| | |
|---|---|
| **Impuesto** | cerrada; fuerzas y quarks son vibraciones; floja por dentro; producto; un vacío |
| **Deducido** | la copia del gluon; M² ≥ Q² α/(2G) |
| **Contraejemplo a la primera sin «vibraciones»** | instantón pequeño; falta la materia real |
| **Contraejemplo a la segunda** | ninguno entre vibraciones; compuestos y cuerdas abiertas, fuera de ella |

**Límites.** Primer orden. Un autor, a mano. El programa comprueba el reparto del giro y los números, no las pruebas. El instantón se apoya en una dualidad, conjetura muy comprobada. De los artículos he leído lo que indico, no siempre todo. La búsqueda de límites nuevos fue corta.
**Ejecutado:** `core_forbid.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14640 | Review of R13180 and R13181 by another reader: no dimension felt by gravity alone, given that our forces and quarks are vibrations of a closed string weak also inside; neither 24 nor 12 is used; twisted, non-geometric and two-sided forces do not escape; normal running of colour to 1.6 TeV replaces the model-dependent heavy gluon | symbolic, by hand; literature for the data |
| R14641 | COUNTEREXAMPLE without 'vibrations': forces on small instantons of the closed SO(32) string at small string coupling leave room for a direction of about 1 micrometre they do not feel (M_s = 5e7 GeV, coupling 1); no handed three-family matter shown; coupling grows in the core | literature (hep-th/9511030, hep-th/9910090); numbers at leading order; amends R13181, R13223 |
| R14642 | Loops of light hidden particles cannot mimic that dimension: 2e-58 of gravity at 30 micrometres for X = 1e5 | numerical, formula of hep-th/0003237 |
| R14643 | Every vibration of spin 3/2 with charge Q and colour Casimir C has M^2 >= (1/2G) [Q^2 alpha + C alpha_3/(1 + 3 alpha_3/A)] below cost 5/8, for any interior, any level and without handed matter: 8e17 GeV for charge 1 | symbolic, tree level; strengthens R14549 |
| R14644 | If the force comes from both sides the floor is Q^2 alpha/(4G), saturated by the Kaluza-Klein gravitino; at 1.7 TeV a light gravitino has Q^2 alpha below 8e-32 | symbolic, tree level |
| R14645 | A light charged spin 3/2 particle at a collider would not refute the law: composites are allowed and field theory already ends its pointlike description near M/sqrt(e) | verdict, 0812.4254, 2410.20601; amends R14549 |
| R14646 | VERDICT: neither prohibition separates 26, 10, 4 from any other weak closed string; the first separates vibrations from forces stuck to branes or singular points only if the dimension is seen; the second nearly repeats the field theory bound m > sqrt(2/3) e M_Pl | verdict, 0906.1432, hep-th/0112182 |
| R14647 | A massless fermion whose spin lives on the side of content 12 carries no charge of any force of that side, handed or not; handedness is needed only to exclude forces that massless matter does not feel | symbolic, given surface supersymmetry; known in substance; amends R14547 |

Dependencias: R14640 de R13180 y R13220; R14641 de R14640; R14643 de R14463 y R12540; R14644 de R14643; R14645 y R14646 de R14643; R14647 de R14466. R14648 a R14659 quedan libres.

**Mapa:** ninguna cuerda cambia de estado. Ley: *vivo*, con una sola prueba para perder.

## 9. Siguiente paso

1. **Al integrar:** cambiar en la página de core-mustsee «encontrar uno elemental tumbaría la ley» por la frase de arriba, y poner «vibraciones» en la prueba de la balanza.
2. **Para la ley:** dejar de buscar prohibiciones. Una prueba propia tendría que salir de la operación del tercer paso, y hoy no hay ninguna.

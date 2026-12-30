**Decisión en 4D que cambia: la ley de dos palabras, «cerrada» y «poco», ya tiene una frase que un experimento de mesa puede tumbar. Si la gravedad muestra una dimensión de más y los gluones no la muestran, la ley cae. La lista de cargas grandes, que parecía la mejor prueba, casi no añade nada.**

# core-tests: ¿qué puede tumbar la ley de dos palabras?

> **Nota del 31 de diciembre de 2026, integración 90.** **CORRECCIÓN a R13181** (`core-forbid`, R14641): la prueba de la gravedad tumba que fuerzas y quarks sean *vibraciones* de una cuerda cerrada, floja también por dentro. «Cerrada y floja» no basta.

> **Nota del 30 de diciembre de 2026, integración 80.** Registrado como R13180 a R13191; un autor, casi todo física conocida. Repetido al integrar, con la misma salida. **REVISADO** en `core-review3` (R13220 a R13227), que corrige cuatro cosas. (1) También los quarks tienen que ser vibraciones de la cuerda. (2) «La misma masa» vale solo a primer orden. (3) «Al revés también vale», en la sección 3, es falso. (4) El límite que toca es un radio de 30 μm; 38,6 μm es el alcance de una fuerza tan intensa como la gravedad. La prueba tumba «cerrada y poco» juntas, no «cerrada» sola, y no es nueva. R13187 necesita además que ningún vector largo de anomalía rompa una carga.

## Una página para el propietario

**La ley, sin tocar:** hay una cuerda *cerrada* que interactúa *poco*. No fijo cuántas copias forman cada fuerza (el «nivel»). Pregunto qué prohíbe eso y nada más.

**La prueba más afilada, por pasos.**

1. En una cuerda cerrada, la gravedad y nuestras fuerzas viven en el *mismo* sitio.
2. Si hubiera una dirección escondida, el gravitón tendría copias pesadas: m, 2m, 3m…
3. El gluon y el fotón tendrían las suyas, *con las mismas masas*.
4. Los aceleradores no ven copias del gluon hasta unos pocos TeV.
5. *Luego la gravedad tampoco puede tener una dimensión escondida mayor que unos 10⁻¹⁹ metros.*

Hoy se busca una dimensión así, solo para la gravedad, a una milésima de milímetro. **Encontrarla tumbaría la ley.** Se ha mirado hasta 39 milésimas de milímetro y no hay nada.

**Las demás.**

| Lo que dice la ley | ¿Qué la tumba? | ¿Se puede mirar? |
|---|---|---|
| Ninguna dimensión solo para la gravedad | verla en una balanza | **sí, ahora** |
| La cuerda pesa entre 6 · 10¹⁷ y 4 · 10¹⁸ GeV | una vibración de la cuerda en un acelerador | sí; el LHC mira |
| Ninguna fuerza nueva ridículamente débil entre átomos, *si las cargas están congeladas como en M56* | que un satélite la vea | **sí, ahora** |
| Ninguna partícula ligera con carga eléctrica enorme | un fermión de carga 3 o más, o un escalar de carga 5 o más | sí; el LHC mira hasta 7 |
| El número de protones y neutrones no se conserva del todo, *con la misma condición* | nada práctico: no dice cuánto tarda | se busca, pero no ver nada no la tumba |
| Hay un axión que siente todas las fuerzas | nada: puede ser pesado | no |

**¿Cuántas copias tiene cada fuerza?** Entre 1 y unas 50. Antes no había tope. Sale así: *copias × intensidad medida* no pasa de 1, y la intensidad en la escala de la cuerda es como poco 1/50.

**¿Alguna prueba el camino 26 → 10 → 4? Ninguna que se pueda hacer.** En principio una sí toca el 10: si se abriera el interior, las copias crecerían como mucho en *seis* direcciones, 10 − 4 = 6. Contar siete tumbaría el paso 2. Pero la escalera más baja está a unos 2 · 10¹⁵ GeV, cien mil millones de veces más que los choques del LHC.

**Lo primero que falla.** Todo son prohibiciones. No ver nada no confirma la ley: sin cuerdas diríamos lo mismo. Y las pruebas son de «cerrada y poco», no de nuestra cuerda.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13180 a R13191, solo propuestas. Rama `opus-5.5-high/core-tests`. Un autor, sin revisar. Programa: [core_tests.py](../scripts/core_tests.py), tres segundos; salida en [core_tests.txt](../data/core_tests.txt). Ni cuerdas nuevas ni barridos. Casi todo es física conocida puesta en orden; no reclamo novedad.

**Símbolos.** α: intensidad de una fuerza. k: nivel, número de copias. A = k × α: intensidad común, la misma para todas las fuerzas en la escala de la cuerda. M_s = 1/√α′: masa de la cuerda. *Poco* se lee como A ≤ 1 (acoplo de la cuerda no mayor que 1 y al menos una «habitación» interna, R12542); es un orden de magnitud, no una frontera exacta.

## 1. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cerrada; poco a toda distancia | **IMPUESTO** | – |
| Gravedad y las tres intensidades medidas | **OBSERVADO** | – |
| Ninguna partícula nueva que porte fuerza por debajo de la cuerda | **IMPUESTO** aquí, donde uso 1/α ≤ 51 | materia nueva solo baja 1/α; portadores nuevos podrían subirla |
| Mismas copias para gravitón, gluon y fotón | **DEDUCIDO** | *simbólico*, nivel árbol |
| 1 ≤ k ≤ 50 y ventana de M_s | **DEDUCIDO** | *numérico*, un lazo |
| Tope de carga Q² ≤ A/α | **DEDUCIDO** | *exacto* a nivel árbol; el número, a un lazo |
| Fuerza nueva: cero o mayor que un mínimo | **DEDUCIDO** solo con cargas congeladas | *simbólico*; en general, *idea* |

## 2. La tabla completa

| # | Frase | Sale de | La refuta | Experimento y límite | ¿Común? |
|---|---|---|---|---|---|
| 1 | Toda copia del gravitón tiene una copia del gluon y otra del fotón con la misma masa | cerrada + poco | una escalera en la gravedad sin escalera de gluones | balanza: alcance < 38,6 µm a la intensidad de la gravedad ([2002.11761](https://arxiv.org/abs/2002.11761)); gluon pesado de un modelo concreto excluido de 0,5 a 5,5 TeV ([2603.23454](https://arxiv.org/abs/2603.23454)) | a las cuerdas débiles con las fuerzas en la cuerda cerrada. **No** a branas ni a la cuerda fuerte |
| 2 | 6 · 10¹⁷ ≤ M_s ≤ 4 · 10¹⁸ GeV | lo anterior + G y α medidas | una resonancia de cuerda por debajo de 10¹⁷ GeV | dos chorros, CMS ([1911.03947](https://arxiv.org/abs/1911.03947)) | igual que 1 |
| 3 | Una fuerza sin masa nueva entre átomos es cero o tiene intensidad mayor que unas 10⁻¹⁰ | cerrada + poco + **cargas izquierdas congeladas** | un vector acoplado a B − L o a B, con intensidad de 10⁻⁵² a 10⁻¹² | MICROSCOPE: g < 1,1 · 10⁻²⁵ para B − L ([2507.02723](https://arxiv.org/abs/2507.02723)) | a cuerdas como M56; no a branas en un interior grande |
| 4 | Carga libre de una partícula elemental ligera: Q² ≤ A/α_em(M_s) | cerrada + poco | elemental, a 1 TeV: fermión de carga 3, escalar de carga 5 | ATLAS, cargas 2 a 7 y espín 1/2: por encima de 1,06 a 1,6 TeV ([2303.13613](https://arxiv.org/abs/2303.13613)) | **casi todo es del Modelo Estándar**: ver sección 4 |
| 5 | B y B − L no son simetrías exactas y continuas | 3 + MICROSCOPE; que no haya simetrías globales exactas | ninguna medida posible | protón: > 2,4 · 10³⁴ años a e⁺π⁰ ([2010.16098](https://arxiv.org/abs/2010.16098)) | a casi toda teoría con gravedad ([1011.5120](https://arxiv.org/abs/1011.5120)) |
| 6 | Un axión siente cada fuerza con peso k | cerrada + D = 4 | nada | – | a toda cuerda cerrada débil |
| 7 | No hay partículas de espín continuo | cuerda | ver una | ninguno que yo haya abierto | a toda cuerda perturbativa ([1302.4771](https://arxiv.org/abs/1302.4771)) |
| 8 | El gravitón no pesa | cerrada, un solo vacío | una masa distinta de cero | < 2,42 · 10⁻²³ eV ([2112.06861](https://arxiv.org/abs/2112.06861)) | a la relatividad general |

**La más afilada es la 1.** Es exacta, no depende de niveles ni de cuántas partículas faltan, la gente la está midiendo, y distingue esta ley de otras cuerdas.

## 3. La 1 y la 2, a mano

**Mismas copias.**

1. Una copia del gravitón junta tres cosas: la vibración de nuestro espacio a cada lado y un campo neutro del interior, φ, que cuesta h por lado. Su masa es M² = 4h/α′.
2. Cambio la vibración izquierda por la corriente del color. Cuesta lo mismo, 1. Sale una copia del gluon con la misma M².
3. No se anula: su norma es la del gluon por la de φ. Y ninguna operación puede quitarla, porque φ ya era invariante y la corriente de una fuerza que vemos también lo es.
4. Vale para el fotón, para cualquier nivel y para cualquier interior con energías separadas. Al revés también vale.

Que cada copia se fabrique *de una en una* desde quarks depende del interior. *En parejas, no:* llevan color y dos gluones las producen. Por eso uso «unos pocos TeV» y no el 5,5 exacto.

**Con números.** Ninguna copia por debajo de 3 TeV quiere decir radio < 7 · 10⁻²⁰ m. La balanza mira a 4 · 10⁻⁵ m: *quince órdenes de magnitud* más grande. La propuesta de la «dimensión oscura» pone una de unos 10⁻⁶ m ([2205.12293](https://arxiv.org/abs/2205.12293)). Las dos ideas no pueden ser ciertas a la vez.

*Cuidado.* Una sola desviación de Newton no basta: puede ser el dilatón, que también tira. Hay que ver la fuerza de una dimensión. Con un círculo de radio R, la primera corrección es 8/3 de la gravedad con alcance R, igual para todos los materiales, y luego 1/r³.

**La ventana de M_s.**

1. G × M_s² = A ÷ 8, con A = k × α (R12540).
2. Color y débil son grupos enteros: k ≥ 1. Entonces A ≥ α. En la escala de la cuerda 1/α vale como mucho 48 para la más intensa: **A ≥ 1/48 y M_s ≥ 6,2 · 10¹⁷ GeV.**
3. «Poco»: A ≤ 1. **M_s ≤ 4,3 · 10¹⁸ GeV.** De ahí también k ≤ 49 (débil) y k ≤ 51 (color).
4. La copia más ligera: 1/A = V ÷ g². Con todo el sitio en una dirección y un giro de orden 6, **2 · 10¹⁵ GeV** como poco. Confirma R12689 sin fijar el nivel.

## 4. El tope de cargas: menos de lo que prometía

**La fórmula, por pasos.**

1. Una partícula ligera paga como mucho 1 en el lado de las cargas.
2. Para una partícula sin color, lo que paga es al menos Q² ÷ (k₂ + k_Y). *Comprobado sin excepciones; es una desigualdad exacta.*
3. Como k = A/α y 1/α_em = 1/α₂ + 1/α_Y, los niveles desaparecen: **Q² ≤ A ÷ α_em.** Con A = 1 y 1/α_em = 106: Q ≤ 10.
4. Lo mismo para cada fuerza: (carga cuadrática) ≤ A/α + 2 para la débil, y + 3 para el color.

**La trampa.** Una partícula de carga grande apantalla la fuerza y sube α_em antes de llegar a la cuerda. Con ese efecto, desde 1 TeV:

| A | Q máxima, masa muy cerca de la cuerda | escalar, 1 TeV | fermión de Dirac, 1 TeV |
|---:|---:|---:|---:|
| 1/25 | 2 | 1 | 1 |
| 1/10 | 3 | 2 | 1 |
| 1/4 | 5 | 3 | 2 |
| 1 | 10 | 4 | 2 |

**La lista a 1 TeV es finita y corta:** 66 clases de escalar y 21 de fermión, entre las de carga libre entera, contando una vez cada antipartícula. Colores posibles: 1, 3, 6, 8, 10, 15 y 27 para escalares; 1, 3, 6 y 8 para fermiones. Caras débiles: hasta 7 y hasta 5.

**Pero casi toda la lista sale sin cuerdas.** Basta pedir que ninguna fuerza se haga infinita antes de 4 · 10¹⁸ GeV: 72 clases de escalar y 21 de fermión. *La cuerda quita seis escalares y ningún fermión.* Lo que hace el trabajo es la palabra «poco», no «cerrada».

**Para qué sí sirve.** Cada partícula nueva pondría un suelo a la intensidad de la cuerda:

| Si se descubre, a 1 TeV | A mínima, escalar | A mínima, fermión |
|---|---:|---:|
| octete de color | 0,043 | 0,052 |
| triplete débil | 0,044 | 0,049 |
| carga 2, sin color ni débil | 0,079 | 0,145 |
| cinco caras débiles | 0,10 | 0,36 |
| carga 3 | 0,22 | **no cabe** |
| siete caras débiles | 0,45 | **no cabe** |

*Avisos.* «No cabe» supone que no hay fuerzas nuevas por el camino. Las partículas compuestas no cuentan: un núcleo de hierro tiene carga 26. A un lazo, las representaciones grandes son poco fiables. Cumplir el tope no quiere decir que exista la cuerda. Un octete y un triplete a nivel 1 son la propia fuerza o piden una dirección quieta (R12222): aquí se cuentan desde nivel 2.

## 5. Una fuerza nueva muy débil

**La idea.** En una cuerda cerrada débil todas las fuerzas nacen con la misma intensidad A. Una fuerza puede parecer débil solo si es una *mezcla torcida* de varias. Pero hay como mucho 22 cargas para mezclar y cada campo que rompe lleva carga pequeña. *La mezcla no puede torcerse tanto.*

**La cuenta** (*simbólica*).

1. Los campos encendidos tienen cargas p₂…p₂₂, con |p|² ≤ 2. Si no hay 21 independientes, añado vectores cortos: eso solo empeora la cota.
2. Lo que queda es la dirección v perpendicular a todos. La materia p₁ siente la intensidad A (p₁·v)²/2.
3. p₁·v = determinante(p₁…p₂₂) ÷ volumen(p₂…p₂₂). O es cero, o el de arriba no baja de la celda de la red de cargas y el de abajo no pasa de 2^(21/2).
4. En M56 la celda al cuadrado es al menos 1/108. Con A = 1/25: **la intensidad es cero o mayor que 9 · 10⁻¹¹.**

El satélite MICROSCOPE deja, para B − L, menos de 10⁻⁵¹. *Sobran cuarenta órdenes.* Luego en una cuerda así B, L y B − L no pueden quedar como cargas exactas de una fuerza de largo alcance: están rotas.

**Primer fallo.** Pide que las cargas de la izquierda formen una red fija, como en M56 (solo fases, sin tamaños). Si hay un tamaño libre que mueve las cargas de forma continua, la celda puede ser tan pequeña como se quiera. Ahí la frase es solo una *idea*. Tampoco cubre campos que se encienden con carga grande, ni una fuerza que llegue por mezcla cuántica pequeña con el fotón o el Z. Y un tirón débil de tipo escalar puede ser el dilatón: la prueba es para un *vector*, que repele cargas iguales.

**¿Entonces el protón se desintegra?** *No se deduce.* Romper B deja sitio a una regla de grupo, por ejemplo «B solo cambia de tres en tres», y con ella el protón es estable. La ley no da ni una vida media ni un sí. Que una cuerda no tenga simetrías globales continuas exactas es un teorema conocido, de Banks y Dixon; *no he abierto el original*, solo quien lo cuenta ([2610.31749](https://arxiv.org/abs/2610.31749), resumen y extracto).

## 6. El pagador, con nivel libre

`core-axion` fijó niveles iguales. Sin fijarlos (*simbólico, nivel árbol*):

- Siente cada fuerza con peso k = A/α. Es decir, con peso **1/α medida en la escala de la cuerda**. El nivel desaparece.
- Su escala respecto al gluon es f = α₃(M_s) × M_P ÷ (2√2 π): de 5 · 10¹⁵ a 2 · 10¹⁶ GeV para 1/α₃ de 51 a 12.
- Fotón entre gluon: E/N = α₃/α_em en la cuerda. Con solo lo conocido, 2,1 a 2,2; a nivel (1, 1, 5/3), 8/3.
- *Si nada más lo empujara*, pesaría de 0,25 a 1,1 neV.

**No es una prueba.** La ley no fija si una fuerza oculta lo empuja (en M56, sí: R12164), ni si una fuerza anómala se lo come. Encontrar un axión de otra masa solo diría que es *otro*.

## 7. Lo que descarto

- **Masa del fotón.** No sale en una línea: pide saber si un campo de carga diminuta puede encenderse.
- **Cargas fraccionarias y monopolos.** Con el nivel libre no hay regla (R12427).
- **«El protón se desintegra»**, por la sección 5.

## 8. Correcciones y límites

- *Al encargo, punto 4:* el tope de cargas no es lo más prometedor. Acotar k sí funciona; la lista resultante es casi la misma sin cuerda.
- *Al encargo, punto 5:* la relación es G M_s² = kα ÷ 8, no ÷ 4, con M_s = 1/√α′ (R12540).
- *A `core-axion`:* f y E/N ya no necesitan niveles iguales. Sus números valen para niveles (1, 1, 5/3).
- *A `core-trunk`, sección 5:* pone los cambios en la gravedad por debajo de 50 µm como duda con el dilatón. Se afina: una *escalera* solo gravitatoria tumba la ley por sí sola.
- *A `core-trunk`, «2 · 10⁻³⁴ m»:* con nivel libre la cuerda mide entre 5 · 10⁻³⁵ y 3 · 10⁻³⁴ m.
- Todo va a nivel árbol más un lazo sin umbrales. A = 1 es un límite blando.
- De los artículos he abierto solo los resúmenes. El de 1911.03947 lo tomo de `core-trunk`.
- **Ejecutado:** `core_tests.py` entero y `ruff` sobre él. La sección 3 y los pasos de la 5 son a mano; el programa solo prueba la desigualdad del determinante con 4000 casos al azar. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13180 | In a weakly coupled closed string every massive copy of the graviton comes with a copy of the gluon and of the photon of the same mass, at any level and for any interior of discrete energies | symbolic, by hand, tree level; known in substance |
| R13181 | Hence an extra dimension seen by gravity alone would refute 'closed and weak at every distance'; with no gluon copies below 3 TeV its radius is below 7e-20 m, against 38.6 micrometres tested directly; the dark dimension and this law exclude each other | verdict, uses R13180; 2002.11761, 2603.23454, 2205.12293 (abstracts) |
| R13182 | With the level free, G M_s^2 = k alpha/8 and 1/48 <= k alpha <= 1 give 6.2e17 <= M_s <= 4.3e18 GeV and levels of at most about 50 | numerical, one loop; no new force carriers; weak read as k alpha <= 1 |
| R13183 | The lightest possible rung of an inner ladder is about 2e15 GeV with one long direction and a turn of order 6, whatever the level | heuristic; extends R12689 |
| R13184 | An elementary field without colour much lighter than the string has Q^2 <= A / alpha_em(M_s), A = k alpha the common strength, with no level left in the formula: Q at most 10 for common strength 1 | symbolic at tree level, number at one loop |
| R13185 | With its own screening from 1 TeV, 66 kinds of complex scalar and 21 of Dirac fermion of whole free charge fit; asking only for no pole below 4e18 GeV leaves 72 and 21, so the string adds almost nothing | numerical, one loop |
| R13186 | A discovery sets a floor on the common strength: 0.043 for a scalar octet, 0.145 for a fermion of charge 2, 0.36 for a fermion weak quintet; fermions of charge 3 do not fit | numerical, one loop |
| R13187 | With a frozen left charge lattice of rank 22 an unbroken new force acts on given matter with strength zero or at least A vol^2/2^22, 9e-11 in M56 at A = 1/25 | symbolic, by hand; vevs of fields with p^2 <= 2 |
| R13188 | With R13187 the satellite limit g < 1.1e-25 says that B, L and B - L are not exact charges of a long-range force in such strings; an ultraweak vector force on neutral matter would refute them | verdict, uses R13187, 2507.02723 (abstract); open with continuous moduli |
| R13189 | The law does not imply that the proton decays: a discrete remnant of baryon number can forbid it | verdict |
| R13190 | The universal axion couples to each force as 1/alpha at the string scale: f = alpha_3 M_P/(2 sqrt2 pi) and E/N = alpha_3/alpha_em, without the levels; not a test | symbolic, tree level; extends the formulas of core-axion beyond equal levels |
| R13191 | None of the eight consequences tests the path 26, 10, 4 in practice; in principle a ladder growing in seven or more directions would refute the 10 | verdict |

R13192 a R13199 quedan libres.

**Mapa.** Ley, paso 3: *vivo*, con una prueba experimental en marcha. Ninguna cuerda cambia de estado.

## 10. Siguiente paso

Que otro modelo ataque R13180 y R13187. *¿Hay una cuerda cerrada, débil a toda distancia, con una copia ligera del gravitón y ninguna del gluon?* Un ejemplo tumbaría la prueba más afilada. Para la segunda: decidir si un tamaño libre puede de verdad dejar una fuerza entre átomos de intensidad 10⁻⁵¹ sin salir del techo de unas cien longitudes.

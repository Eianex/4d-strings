- **Eslabón de la ley:** «el quark deja solo 24 + 12», la parte que faltaba: el color en un lado y la débil en el otro. **Decisión en 4D que cambia:** ninguna cuerda 12 + 12 puede ser nuestro mundo, se repartan como se repartan las fuerzas. *El 4, en cambio, no lo necesita.*
- **Impuesto:** cuerda cerrada que interactúa poco; dos lados de 12, cada uno con su regla de compañeros y con normas positivas; las fuerzas y los quarks son vibraciones suyas.
- **Deducido:** el lado que da el espín al quark no puede llevar ni color ni débil. En ese lado no hay reparto posible.
- **Seguir o cerrar:** se cierra. La prueba está publicada desde 1987 para D = 4; aquí se comprueba y se pasa a toda D.

# core-split12: el quark no se puede repartir entre dos lados de 12

> **Nota del 31 de diciembre de 2026, integración 95.** La regla {G, G} = 2T de cada lado de 12 sale de la lista del borrador, a mano, si aguantan R15081 y R15180 (R15322).

> **Nota del 31 de diciembre de 2026, integración 94.** Registrado como R15260 a R15266. Programa repetido, misma salida. Un autor, sin revisar; la parte de 4 dimensiones es de una fuente publicada (Dixon, Kaplunovsky y Vafa, SLAC-PUB-4282). *Queda sin comprobar* que {G, G} = 2T salga en la versión de la ley sin la premisa 3.

## Una página para el propietario

**La pregunta.** Decimos que el quark exige una cuerda con un lado de 24 y otro de 12. Eso pide descartar 12 + 12. Teníamos la prueba cuando el color y la fuerza débil van en el *mismo* lado. ¿Y si se reparten?

**Respuesta.** *Tampoco vale, y la prueba completa ya existía.* Es de Dixon, Kaplunovsky y Vafa, 1987. La citábamos sin escribirla.

**Paso 1. El quark gasta un lado en girar.** Gira 1/2. Ese medio giro lo pone un solo lado, el lado A. El otro es el B.

**Paso 2. En A, no pesar significa estar en el fondo.** Allí la energía es el cuadrado de una cantidad, la regla de los compañeros. Un cuadrado no baja de cero. El quark sin masa está justo en cero.

**Paso 3. Una fuerza en A lo saca del fondo.** Cada portador trae en A un compañero, y el compañero también vibra. Si los portadores se sienten entre sí, como los del color y los de la débil, el cuadrado ya no puede ser cero. *No queda ningún quark sin masa, sienta esa fuerza o no.*

**Paso 4. Luego color y débil van los dos en B.** Ese caso ya estaba cerrado: el quark pesaría 7/12 o 25/48, y el tope es 1/2.

| Reparto, en 4 dimensiones | ¿Lo quita el peso? | ¿Qué lo quita? |
|---|---|---|
| Los dos en B | sí, por 1/48 | el peso |
| Color en A | sí | el peso y el paso 3 |
| **Débil en A, color en B** | **no** | **solo el paso 3** |
| Una fuerza en los dos lados a la vez | la débil, no | el paso 3 |

**¿Y si el quark pesara un poco?** No llega. Pesaría unos 6 × 10¹⁷ GeV, una fracción fija de la masa de Planck.

**¿Hace falta 24 + 12 para el 4?** *No.* El 4 sale de la mano del quark y del tope 10, y en 8 dimensiones de una suma. Los dos repartos de lados dan 4. Lo que 24 + 12 sí decide es *el dibujo*: el giro en un lado y las cargas en el otro.

**Confianza.** *Publicado para 4 dimensiones, y abierto y comprobado aquí. El paso a otras dimensiones, a mano, un autor.* No explica por qué hay cuatro.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15260 a R15266, solo propuestas. Programa: [core_split12.py](../scripts/core_split12.py), menos de un segundo, fracciones exactas; salida: [core_split12.txt](../data/core_split12.txt). *Comprueba números, no demuestra el lema.* No reclamo novedad.

## 1. ¿Había ya una prueba?

| Dónde | Qué dice | ¿Completa? |
|---|---|---|
| core-left, §3 punto 4 | una fuerza no abeliana en un lado sube sus espinores en \|ρ\|²/2k | una línea, con la fórmula comprobada hasta nivel 39 |
| core-check, §2 punto 2 | lo mismo, y lo usa antes de la cuenta de R11000 | una línea; *el texto cubría el reparto, el título de R11000 no* |
| core-free, R12521 | cita a DKV, y rehace la energía en toda D | cita; sin escribir las hipótesis |
| core-newidea 5.2, core-loop12 | «literatura» | cita |
| core-trunk §4, punto 2 | solo el caso del mismo lado | no |
| core-review17, R15164 | en D = 8 un reparto pasa *por pesos* | cierto, y no es un hueco: sección 3 |
| **[SLAC-PUB-4282](https://www.slac.stanford.edu/pubs/slacpubs/4250/slac-pub-4282.pdf), 2.2 a 2.4** | **el reparto deja cero fermiones sin masa** | **sí, en D = 4** |

**Lo que dice la fuente, abierta** (Dixon, Kaplunovsky y Vafa, 1987):

- *2.4, ecuaciones 2.15 y 2.16.* Un estado de Ramond sin masa cumple G_int|s⟩ = 0. Con una fuerza no abeliana en ese lado, ⟨G²⟩ > 0. *«If both left-moving and right-moving non-abelian SKM algebras are present, then there are no massless fermions at all!»*
- *2.4, final.* Con una fuerza abeliana en ese lado, el fermión es neutro para ella y sale con las dos manos.
- *2.2.* Los bosones con espín en los dos lados no cargan ninguna partícula sin masa.
- *Sus hipótesis:* solución clásica de la cuerda de tipo II, D = 4 plano, interior superconforme unitario en cada lado, orden árbol.
- *Lo que no cierra:* color y débil en el mismo lado sin U(1), con niveles (1, 2). Eso es R11000.

## 2. Comprobación en una página (R15260, R15261)

**Notación.** A = lado donde el quark es Ramond. G = regla de los compañeros del interior de A, de peso 3/2, hermítica, con G₀² = L₀ − c/24. χ^a = compañero interior del portador a, de peso 1/2; J^a = su corriente. k = nivel total. f = constantes de la fuerza.

1. *Fondo.* La masa² es α′m²/4 = (G₀ del espacio)² + G₀². En reposo a lo ancho y sin masa, **G₀|s⟩ = 0**. Lo cumple *todo* estado de A con ese peso interior, (10 − D)/16 = c/24.
2. *Neutro.* {G₀, χ₀^a} = J₀^a. χ₀^a no cambia el peso, luego χ₀^a|s⟩ sigue en el fondo. **J₀^a|s⟩ = 0.**
3. *No abeliana.* Ahora [J₀^a, χ₀^b]|s⟩ = 0, porque los dos términos son cero por 2. Pero es i f^{abc} χ₀^c|s⟩. En una fuerza simple sale todo c: χ₀^c|s⟩ = 0. Y (χ₀^c)² es un número positivo, proporcional a k. **No hay |s⟩.** ∎
4. *Abeliana.* χ₀|s⟩ no es cero: es el mismo estado con la otra mano del espacio y las mismas cargas de B. La débil sentiría al quark zurdo *y* al antiquark zurdo. Contra F2.

**Consecuencia.** Con un solo quark sin masa, Ramond en A: ninguna fuerza no abeliana en A. *Color y débil, enteros en B.* Luego vale R11000. *No uso ninguna lista de niveles, ni D = 4, ni supersimetría en el espacio.*

**¿Puede tener mano una partícula cargada bajo una fuerza de su lado R?** Ni siquiera puede estar cargada: punto 2.

**La fuerza en diagonal.** Tres maneras, y las tres caen.

- *Color visto = suma de una copia en A y otra en B.* La copia de A ya mata al quark.
- *Portadores en B y parte de la carga en A* (el «término cruzado» de R15124). Supongamos una corriente J en A que respeta G. Entonces |G₁⸝₂J|² + |G₋₁⸝₂J|² = 2|J|² > 0. Si G₁⸝₂J fuera cero, que J₀ conmute con G daría G₋₁⸝₂J = 0: contradicción. **Toda corriente que respeta la regla de su lado tiene compañero χ = G₁⸝₂J,** y vale el lema. *El rincón se cierra en toda D.*
- *Portadores con espín en los dos lados (g′).* No dan cargas (DKV 2.2). *Segundo camino:* g′ cambia fermiones R en A por fermiones R en B. Al quitar g′ queda la parte par del color: SU(3), SU(2) × U(1) o SO(3), nunca abeliana. Vive en algún lado, y ahí no quedan fermiones sin masa. Entonces g′ da cero sobre los quarks, y lo que anula al quark es una parte normal de una fuerza simple: la fuerza entera. *Lo mismo si W⁺ y W⁻ fueran g′ y W³ no: basta que el color ocupe un lado.*

## 3. Los rincones, por pesos y por lema (R15262, R15263)

Sitio interior de cada lado: 15 − 3D/2. Tope en A: (10 − D)/16. En B: 1/2. El color con tripletes ocupa al menos 6, la débil con dobletes 5/2, la débil sin ellos 3/2. *Niveles recorridos hasta 400 en A y B; 60 en el mismo lado, donde la lista es finita.*

| Caso | D = 4 | D = 5 | D = 6 | D = 7 | D = 8 | D = 9, 10 |
|---|---|---|---|---|---|---|
| **Mismo lado, B** | **peso:** 7/12 o 25/48 > 1/2 | sitio: 8½ > 7½ | sitio: 8½ > 6 | sitio | sitio | sitio |
| **Mismo lado, A** | lema; peso 1/2 > 3/8 | igual | igual | igual | igual | igual |
| **Color en A, débil en B** | lema; peso 1/2 > 3/8 | lema; peso | lema; peso | lema; peso | lema; peso | lema; peso |
| **Débil en A, color en B** | **solo lema:** 3/16 ≤ 3/8 | **solo lema** | **solo lema** | sitio: 6 > 4½ | peso 3/16 > 1/8; sitio | peso; sitio |
| **Débil en los dos, color en B** | **solo lema** | **solo lema** | sitio: 7½ > 6 | sitio | peso; sitio | peso; sitio |
| **Color en los dos** | lema; peso 1/2 > 3/8 | lema; peso | lema; peso | lema; peso | lema; peso | lema; peso |
| **Con g′** | DKV 2.2 o lema | igual | igual | igual | igual | igual |

*La suma de D = 8 no hace falta en ninguna casilla.* Los niveles del color en B que caben con la débil en A son 1 a 5 en D = 4, 1 y 2 en D = 5, y 1 en D = 6 (niveles restantes, sin contar los compañeros).

**Bajo qué hipótesis.**

| Quien excluye | Hipótesis |
|---|---|
| Sitio y peso | un compañero libre por portador, normas positivas, quark sin masa |
| Lema | además: regla G propia de cada lado, {G, G} = 2T, que conmuta con la carga; cada J de vuelta igual al rodear al quark |
| Abeliana en A | además F2: la débil siente al quark zurdo y a ningún antiquark zurdo |

**El rincón de core-review17.** Color de nivel 1 en un lado y débil de nivel 4 en el otro, D = 8. Pasaba por pesos porque era una débil *sin compañeros* en A. No puede: con G, los trae. Y con ellos cuesta 3/16 > 1/8.

**El hueco más pequeño.**

- *Del teorema:* **1/48**, el caso del mismo lado con niveles (1, 2) en D = 4.
- *Del lema:* el exceso es (C + ¼)/k con SU(2) y (C + 1)/k con SU(3). Tiende a cero si k crece. *Pero entonces la fuerza se apaga al mismo ritmo.* Con g² k = 32πG/α′ (R14120) el nivel se va de la cuenta:

> masa mínima = g M_Planck ÷ √(32π) con la débil, y el doble con el color

Con 1/α = 45 son 6,4 × 10¹⁷ y 1,3 × 10¹⁸ GeV. *Orden árbol; el 45 es un valor de ejemplo.* **Un quark «casi sin masa» tampoco escapa** (R15264).

**Controles.** La cuerda de tipo II enrollada en un toro tiene fuerzas abelianas en los dos lados y fermiones neutros: el lema lo permite. En la heterótica, el lado de 24 no tiene regla G y el lema no habla de él. *No hay contraejemplo con las hipótesis puestas.*

**Lo que lo abriría:** fuerzas en branas; una cuerda fuerte; un lado sin regla G; o renunciar a que el quark sea una vibración de esta cuerda.

## 4. ¿Necesita el tronco «24 + 12»? (R15265)

**Para el 4, no.** Se recorre bajando desde el tope:

| Dónde | Qué lo quita | ¿Usa 24 + 12? |
|---|---|---|
| D > 10 | el quark pide *un* lado de 12: tope 10 | no: basta un lado |
| 10, 6, 2 y los impares | la mano | no |
| 8, con 12 + 12 | color en B pide 6 y hay 3 | no: cae sin sumas |
| 8, con 24 + 12 | el quark deja A sin fuerzas: color en el lado de 24; un solo campo compensa y la suma no cierra | es el caso que queda |
| **4** | queda | **no: vale con 12 + 12 y con 24 + 12** |

En D = 4 el caso 12 + 12 no estorba. *Quitarlo no cambia el número: dice qué cuerda es.*

**Dónde sí se usa.**

| Texto | Uso | ¿Imprescindible? |
|---|---|---|
| core-trunk, fila «un solo lado con espín, y las fuerzas en el otro» | el dibujo de nuestra cuerda | sí, para el dibujo; no para el 4 |
| core-loop12, core-onecharge | paso final del paso 1: queda 24 + 12 | sí, para esa frase |
| core-newidea (R15142) | sin quitar 12 + 12 no sale D ≤ 4 | sí; línea ya cerrada por core-oneway |
| core-d8join, core-review17 | D = 8 con 12 + 12 | se acorta: lema más sitio |
| core-weakall | avisa de que no vale con cuerdas abiertas o fuertes | sigue igual |
| core-law, tercera edición | no usa R11000 en la cadena | nada que cambiar en la cadena |

**Una simplificación que propongo.** *Una sola frase* sirve en los dos casos y en toda D: **el lado que da el giro al quark no lleva fuerzas no abelianas.** En D = 8 sustituye al lema 2, a la paridad, al lema de álgebra y a la cuenta de octetes. *Precio:* pide la regla G de ese lado, que en core-law ya sale del paso 1.

## 5. Veredicto y registro propuesto

**Se sostiene con hipótesis.** 12 + 12 cae para todo reparto y toda D de 4 en adelante.

| ID | Title | Status |
|---|---|---|
| R15260 | A massless state with own spin 1/2 on a side with world-sheet partners is neutral under every charge of that side, and exists only if that side has no non-abelian force; two-line proof from G_0 = 0 at the bottom, for every D and level | literature in D = 4 (SLAC-PUB-4282, 2.15 and 2.16); symbolic for every D |
| R15261 | Hence colour and weak force cannot be shared between two sides of 12 in any way (split, diagonal, carriers with half spin on both sides): both must sit on the side where the quark is a boson, where R11000 excludes it; closed strings, tree level, D >= 4 | symbolic, with hypotheses; uses R15260 and R11000 |
| R15262 | By weights alone the split with the weak force on the quark's spin side passes in D = 4, 5 and 6, and the weak force on both sides in D = 4 and 5; colour on the spin side never passes (1/2 against (10 - D)/16) | numerical, exact scan |
| R15263 | A current of a side that commutes with that side's rule G has a weight-1/2 partner, by abs(G_1/2 J)^2 + abs(G_-1/2 J)^2 = 2 abs(J)^2; so carriers on one side with charge on the other do not escape R15260 | symbolic, by hand |
| R15264 | The excess is at least 1/(4k) for SU(2) and 1/k for SU(3), and with g^2 k = 32 pi G / alpha' the least tree mass is g M_Planck / sqrt(32 pi) and twice that, at any level: a nearly massless quark does not escape | symbolic, tree level, uses R14120 |
| R15265 | The number 4 does not need 24 + 12: the hand, the ceiling 10 from one side of 12 and the exclusion of D = 8 give it with either pair; removing 12 + 12 only fixes which string is ours | verdict |
| R15266 | In D = 8 with 12 + 12 R15260 plus the room (6 against 3) replaces lemma 2, the parity, the algebra lemma and the common sign of R15162 | symbolic, with R15260's hypotheses |

**Dependencias:** R15261 de R15260, R11000 y R15263; R15264 de R15260 y R14120; R15265 de R15261 y R11821; R15266 de R15260. Libres: R15267 a R15279.

## 6. Correcciones que propongo

1. **R11000:** añadir «para el caso repartido, ver R15261».
2. **R12521:** pasar la fuente de «conclusiones» a «sección 2.4, ecuaciones 2.15 y 2.16; y 2.2 para g′», y sumar R15260 como prueba en toda D.
3. **R15164:** sigue cierto por pesos. Añadir: *no es un hueco; esa débil trae compañeros (R15263)*.
4. **R15162 y R15163:** el «mismo signo» de J y ψχ se deduce donde hay regla G: [Jₙ, G_r] es n χₙ₊ᵣ, así que χ vuelve con el signo de J por el de G.
5. **R15124:** estaba superada; ahora también lo está su rincón, en toda D.
6. **core-trunk, §4, punto 2:** «no los dos» cubría solo el mismo lado. Citar R15261.
7. **core-newidea 5.2 y core-loop12:** «argumento mío, corto» y «literatura» → R15261.

## 7. Límites

- Orden árbol, cuerda cerrada, acoplo débil. Sin branas.
- Quark y portadores sin masa a la escala de la cuerda. La sección 3 dice cuánto pesaría si no.
- Uso {G, G} = 2T en el interior. En core-law sale del paso 1. *En la versión sin premisa 3 (core-partner, core-law4) hay que citarlo; no lo he comprobado allí.*
- Que 24 y 12 sean los únicos lados no se toca aquí.
- La relación de R14120 está escrita para fuerzas del lado izquierdo. La uso para cualquiera de los dos lados, porque J entra igual en el operador. *No lo he comprobado con un ejemplo.*
- Un autor, misma línea. La parte D = 4 es de una fuente publicada.
- **Fuentes abiertas:** solo SLAC-PUB-4282, secciones 2.2 a 2.4 y 4. No he abierto a Kac y Todorov, que ella cita.
- **Ejecutado:** el programa y `ruff` sobre él. Ni pytest ni Lean.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 8. Siguiente paso

Ninguno en esta línea. Al integrar, citar R15261 donde se decía «literatura». *Una pregunta para core-law4:* ¿sale {G, G} = 2T en el interior solo con un observador rápido y unión en un punto? Si sale, R15266 acorta también allí el 8.

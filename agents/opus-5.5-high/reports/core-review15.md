- **Eslabón de la ley:** el paso 1 (24 y 12) por la vía de los choques y el lazo, y la lista entera de core-law. **Decisión en 4D que cambia:** la lista necesita dos frases más; el 4 no se mueve.
- **Impuesto:** lo que imponen core-loop12, core-joining y core-law. No añado premisas a la física; saco a la vista tres que estaban calladas.
- **Deducido:** la resta 0 o 12, el 6 + 6 y el sitio del color aguantan. Con los choques queda solo 18 + 6, *sin usar la luz*.
- **Seguir o cerrar:** se sigue. El punto 1 aguanta con hipótesis; no aparece el contraejemplo que cerraría.

# core-review15: segunda lectura de core-loop12 y de la ley en su tercera edición

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15060 a R15068. Programa repetido, misma salida. *Corrección de [core-partner](core-partner.md) (R15085):* que la luz gire mitad y mitad en 18 + 6 no sale obligado; solo saldría si cada mitad del gravitón girara 1, y allí es falso. Las tres frases están ya en [core-law](core-law.md). La objeción a los círculos libres del 6 + 6 entra como nota heurística en R15062.

## Una página para el propietario

**Qué he hecho.** He rehecho a mano, antes de leer las pruebas, las cuentas del lazo y las de los descartes. Luego he leído la ley línea a línea buscando trampas.

| Pieza | Veredicto |
|---|---|
| La resta de los dos lados es 0 o 12 | **aguanta con hipótesis** |
| La cuerda 6 + 6 | **la cuenta aguanta**; como mundo, tiene un fallo nuevo |
| El color pide un lado de 8,33 o más | **aguanta con hipótesis** |
| «Solo queda 18 + 6» | **solo si se usan los choques**; con el lazo solo, no |
| La ley, tercera edición | **aguanta; faltan dos frases en la lista** |
| El giro sobrevive a los descartes | **aguanta**; para su pareja G falta una palabra |

**1. ¿Es 18 + 6 la única que queda?** Con el lazo y el color, *no*: también pasan, por sitio, 20 + 8 o 9,6 + 9,6. Al añadir la regla de los choques, *sí*. Se ve por pasos, con los dos costes menores que 1:

1. Los choques fijan un número entero: m = 6 − 4 × (suma de costes).
2. La gravedad necesita m = 2 o más. Con el lazo quedan 3 + 3, 6 + 6, 9 + 9, 12 + 12, 15 + 3 y 18 + 6.
3. La relatividad pide que 2 × (suma de costes) sea entero. Quedan 6 + 6, 12 + 12 y 18 + 6.
4. El color no cabe en 6 + 6. Quedan la conocida, **12 + 12**, y **18 + 6**.

*Novedad útil:* no he usado la luz. Y que la luz gire mitad y mitad en 18 + 6 no es un permiso especial: sale obligado.

**2. Lo que faltaba en la ley.**

- *La fuerza débil se mira «antes de romperse».* La cuenta que quita 8 dimensiones trata a los quarks y a la W como partículas sin masa. Un texto anterior lo decía; la lista nueva lo perdió.
- *Los descartes deben respetar también las reglas de la superficie.* Sin eso, uno puede estropear la regla G.
- *«Fuerza débil» quiere decir la W.* La Z sí la sienten los quarks diestros.

**3. ¿Se da el 4 por supuesto?** No. La tabla de los quarks se puede enunciar en cualquier dimensión y es falsa en 6 y en 10. Pero se midió en 4: *la ley compara, no explica.*

**Confianza.** *Rehecho a mano y con otro programa. Mismo modelo que los autores: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15060 a R15068, solo propuestas. Programa: [core_review15.py](../scripts/core_review15.py), menos de un segundo, exacto, escrito sin mirar `core_loop12.py`. Salida: [core_review15.txt](../data/core_review15.txt). Leído sin fusionar: core-loop12 (49b085df). Leídos además core-joining, core-law y core-review14.

**Orden real.** Vi los veredictos (página y sección 1.1 de core-loop12) al abrir el informe para saber qué se afirmaba. Mis cuentas de 1.1, 1.3, 2 y 3 las hice antes de leer el resto. El lema de descartes lo tenía delante cuando lo rehíce.

## 1. core-loop12

### 1.1 Δ = 0 o ±12 (R15060): aguanta con hipótesis

- *Normalización.* Contenido es menos 24 veces la energía más baja de un lado en el cono de luz. El estado sin masa pesa entonces contenido/24, o sea el coste. **Es el mismo contenido de core-joining.** Las D − 2 posiciones entran igual a izquierda y derecha y se van al restar; los fantasmas y las dos coordenadas del cono se cancelan entre sí en cada lado.
- *Fases.* T da al sector del vacío exp(−2πiΔ/24). Si el vacío sin proyectar entra en la suma con peso 1 y solo hay un signo, w² = 1. Rehecho: Δ = −12, 0 o 12.
- *Atajo, y es todo el contenido:* el gravitón pesa Δ/24 en la superficie. «Bosón o fermión» dice que eso es entero o semientero. El informe lo reconoce. **El lazo no aporta nada nuevo.**
- *Lo que no se puede quitar.* Los estados físicos solos piden que *todos* tengan el mismo peso Δ/24 módulo 1, sea cual sea Δ. Lo que fija 12 es la teoría local sin proyectar (L2). Contraejemplos sin ella: 24 + 8 y 24 + 4,8, los de core-loop12; no he reabierto sus fuentes.
- *Cocientes de orden n:* aguanta. El término sin girar y sin insertar vuelve a sí mismo bajo T.

### 1.2 Las parejas conocidas

| Pareja | Δ | Signo x | Conocido |
|---|---:|---:|---|
| 24 + 24 | 0 | +1 | bosónica, con su taquión |
| 24 + 12 | 12 | −1 | heterótica: el signo quita el estado más bajo y da fermiones |
| 12 + 12 | 0 | +1 | tipo 0 con el signo común; tipo II pide un signo por lado |

Las tres salen. La paridad de k también: 0 − 1 es impar en 24 + 12, y 1 − 1 par en 12 + 12.

### 1.3 «4a entero» (R15061): falta una hipótesis

Rehecho con un solo canal. Alrededor de sí mismo, el gravitón de giro +2 solo da **a_izq − a_der en mitades**. La *suma* aparece al comparar (+,+) con (+,−): la fase es exp(4πi(a_izq + a_der)). **Hace falta que (+,−), el dilatón y el axión, sea también una vibración de la cuerda.** En D = 4 la relatividad no lo une al gravitón. El informe no lo dice. Con esa frase, la lista de seis parejas es correcta.

### 1.4 El 6 + 6 (R15062)

Por lado, los dos productos de clases son los dos espinores de cuatro fermiones libres: es el sector R solo, sin NS. *Por eso el lazo cierra con tanta facilidad,* y vale cero mientras no se separen los giros.

| Comprobación, con otro programa | Resultado |
|---|---|
| sin masa | 2 (1); 3/2 (2); 1 (1); 1/2 (2); 0 (4) |
| lectura | gravedad con dos supersimetrías y un hipermultiplete |
| multiplicidades | enteras y positivas |
| bosones = fermiones, y giro entero o semientero según el signo | sí, todas las parejas de niveles de 0 a 10 |
| grupos completos de SO(3) | sí, todas; un lado solo falla en 0 y 2 |

**Objeción nueva (heurística).** Los dos círculos libres se pueden trasladar y su radio es libre. En una cuerda conocida, cada círculo trae un fotón y un campo que mide su radio, hechos con ∂X. Aquí ∂X pesa 1 y solo caben pesos de 1/4: **hay carga conservada sin fotón y radio sin campo.** Además, al crecer los círculos aparecen seis dimensiones, y el gravitón no trae polarizaciones en las nuevas. *Refuerza que 6 + 6 no es una cuerda completa; no lo demuestra.*

### 1.5 El sitio del color (R15063)

Mínimos rehechos: débil 16/3; débil e Y 25/4; **color 25/3**; los tres 363/35 = 10,37. *Coinciden.*

Premisas que trabajan en silencio:

1. **Giro propio en el lado del color.** Sin restar ese 1, el color cabe desde 7,6 y 8 + 8 volvería. *Se puede deducir:* si a < 1, ∂X pesa demasiado y el gravitón necesita giro propio en los dos lados.
2. D = 4, por las dos posiciones restadas.
3. La carga vive en un solo lado, con normas positivas y nivel entero.
4. **El nivel 1 no vale nunca.** La cota κ ≥ N(1/a − 1) deja pasar κ = 1 si a ≥ N/(N + 1), pero ahí la adjunta no existe como campo primario. Hay que pedir κ ≥ 2. *No cambia ningún mínimo de la tabla;* sí el sitio que se atribuye al color en lados grandes, como el 18.

**«24 + 24 no tiene quarks».** Usa que un lado de coste 1 no lleva giro propio. Eso viene del paso 1 (regla 2a + k + k′ = 2, R14460 y siguientes), no del lazo. Hay que citarlo: si no, girar con una carga interior daría medios giros. Con esa cita, aguanta. La salida de 12 + 12 descansa en R11000 y en la literatura que cita el informe; no la he rehecho.

### 1.6 ¿Solo 18 + 6? (R15064)

**Con lazo, color y quarks, no.** Quedan familias enteras: (c + 12) + c y lados iguales desde 25/3. *Son recuentos, sin cuerda.*

**Con core-joining, sí, y con menos premisas de las que se dijo.** Dos costes menores que 1, A = suma:

| Pareja | m = 6 − 4A | ¿2A entero? | ¿Color? |
|---|---:|---|---|
| 3 + 3 | 5 | no | no |
| 15 + 3 | 3 | no | sí |
| 6 + 6 | 4 | sí | **no** |
| 9 + 9 | 3 | no | sí |
| **12 + 12** | 2 | sí | sí |
| **18 + 6** | 2 | sí | sí |

- m sale de igualar el peso de la unión, 6 − 3A, con m + A: la pareja del gravitón, de peso A, y m niveles más. El tirón lleva dos momentos: m ≥ 2. Por eso 18 + 18, con m = 0, cae.
- *2A entero:* la potencia de y es 3 − 2A más enteros, y en las tres cuerdas conocidas es entera.
- **La luz sobra aquí.** Y en 18 + 6 su reparto se deduce: la potencia es 1/2 + s, entera solo con s = 1/2. No era «dentro de los que comparten el giro»: es el único resto, y *obliga* a compartirlo.
- **Lo que sigue puesto a mano:** con los dos costes menores que 1, que la unión lleve la pareja del gravitón (en core-joining solo está reparado si un lado cuesta 1), y un solo canal en 2A. Si cae lo segundo, vuelven 9 + 9 y 15 + 3 como recuento. *Por eso R15064 es heurístico.*

**Aritmética del posible paso 1 nuevo: correcta.** No he mirado el color ni la luz dentro de 18 + 6: es de otras fichas.

## 2. core-law, tercera edición

### 2.1 Línea a línea

| Línea | Veredicto | Lo que usa y no está en la lista |
|---|---|---|
| 1 | aguanta con hipótesis | nada nuevo; D ≥ 4 está en el texto, no en la tabla de la sección 4 |
| 2 | aguanta con hipótesis | nada: «gira 1/2» se traslada bien, es cambiar de signo con una vuelta entera |
| 3a, impares, 2, 6 y 10 | aguanta con hipótesis | nada |
| **3a, el 8** | aguanta **si se añade** la frase A | la débil sin romper, quarks y W ligeros frente a la cuerda |
| 3b | aguanta como elección | nada |
| **1.3, la regla G** | aguanta **si se añade** la frase B | que g respete las reglas |

**Frase A (R15065).** *F2 y F3 se leen con la fuerza débil sin romper, y las masas de los quarks y de la W son pequeñas frente a la de la cuerda.* La suma en D = 8 es N · tr C³ · tr W² / 12 sobre partículas de una mano y *sin masa*. Con la débil rota no hay ninguna mano que sumar. Estaba en core-review2 (H8) y en core-joints3 («con la débil sin romper»); en core-law queda solo «sin contar parejas espejo». *El primer trozo es lectura; el segundo se observa a las energías vistas y se extrapola.*

**Frase B (R15066).** Ver la sección 3.

**Frase C, de palabras.** La tabla F2 dice «fuerza débil». Los quarks diestros sienten la Z. *Escribir «la W»,* o «la parte SU(2)».

### 2.2 ¿Se da por hecho el 4?

He rehecho la mano sin la tabla del informe. La reflexión con tiempo invertido (CRT) voltea *una* dirección y conjuga.

- *Rápido,* SO(D − 2): la dirección volteada es la del vuelo, y solo queda conjugar. Contraria en 4 y 8, la misma en 6 y 10, sin mano en impares.
- *Quieto,* SO(D − 1): se voltea una dirección del propio grupo y además se conjuga. Contraria en 5 y 9, la misma en 3 y 7, sin mano en pares.

**Las dos tablas del informe son correctas.** El hecho se enuncia sin D y su verdad depende de D: *no hay círculo.* Hay una elección, ya escrita en R14963: trasladar las cuatro casillas. F3 es un recuento y se traslada igual.

### 2.3 El 8

Rehecha solo la parte de cargas. El término tr C³ tr W² tiene coeficiente 10/120 = 1/12 por doblete. Un solo campo de dos índices lo paga como (tr W²)(b tr C³), y eso trae k₃ b tr C² tr C³. Ese otro término es cero si hay tantos quarks como antiquarks zurdos. Con k₃ ≠ 0 queda b = 0, y el doblete no se paga. **Aguanta.** *No rehecho:* que haya un solo campo de dos índices (los lemas de 2.2 del informe).

## 3. El lema de los descartes (R15066)

**S sobrevive: aguanta.** Pasos rehechos:

1. gJ = A·J + W. El momento no cambia: A = 1 y W₀ = 0. Para corrientes, [S₀, W] = −[W₀, S] = 0. W gira como vector y no gira: W = 0.
2. X va a X + a. El giro total no cambia: a = 0 y W₀ = −W̃₀. El de la derecha no toca la izquierda, luego W₀ tampoco.
3. f S′ = [S′₀, S′] = [S₀, S′] = −[S′₀, S] = −[S₀, S] = f S. Con D ≥ 3, S′ = S.

*Usa* que lo único de peso 0 sea el vacío, para que el término central de dos corrientes sea un número. Está en 1d. **«Linealmente» no aparece: de acuerdo.**

**G no sale solo de 3′.** El paso dice «hay una sola regla de peso 3/2, luego G va a a·G». Vale si g lleva *reglas a reglas*. **Contraejemplo mínimo a la frase escrita:** en un interior con tres parejas (Xⁱ, ψⁱ), g gira ψ⁴ con ψ⁵ y no toca X. Respeta los productos, cada lado, las traslaciones y los giros del mundo; deja fijas J y S; y no lleva G a ±G. *Arreglo:* en 3′, «respeta los productos, cada lado, las traslaciones, los giros totales **y las reglas**». core-review14 ya usa esas palabras para la operación que cambia los lados. *Efecto:* si g no respeta las reglas tampoco conserva los estados físicos, así que nadie pierde nada.

## 4. Las dos piezas citadas de memoria: fuentes abiertas

| Pieza | Fuente | Qué dice |
|---|---|---|
| Espectro sobre K3 (R14962) | [hep-th/9603003](https://arxiv.org/abs/hep-th/9603003), página 8 | con el encaje habitual, E₇ × E₈, 10 hipermultipletes en (56, 1) y 65 neutros |
| Manos opuestas de 133 y 56 | [arXiv:1104.2051](https://arxiv.org/abs/1104.2051), tabla 2 | en D = 6: compañera de la fuerza λ⁻, fermión de materia ψ⁺ |
| Antipartícula, D = 4k y 4k + 2 | [arXiv:2211.06467](https://arxiv.org/abs/2211.06467), nota 6 | CPT cambia la mano en 4k y la conserva en 4k + 2 |
| Lo mismo, 4k + 2 | [arXiv:1104.2051](https://arxiv.org/abs/1104.2051), sección 2 | partículas y antipartículas con la misma mano |

**R14962 aguanta y deja de ser «de memoria».** He rehecho además sus cargas a mano, con E₇ ⊃ SU(4) × SU(4) × SU(2): en el 56 la (3, 2) lleva carga doble y signo opuesto a la del 133. Dos cambios de signo: la misma mano en reposo. *Los impares* no los cubren estas fuentes: salen de 2.2. Solo he leído los pasajes citados.

## 5. Correcciones propuestas

| Dónde | Cambio |
|---|---|
| core-law, 1.2 | añadir la frase A; «la débil (la W)» |
| core-law, 3′ y 1.3.2 | «y las reglas» |
| core-law, tabla de la sección 4, línea 1 | «para D ≥ 4» |
| core-law, sección 8 | el teorema de la antipartícula ya tiene fuente para D par |
| R14792, R14967, R14793 | en las hipótesis: frase A (solo R14792) y «respeta las reglas» para G |
| R14962 | quitar «from memory»; citar las dos fuentes |
| core-loop12, R15003 | añadir «el dilatón y el axión son vibraciones de la misma cuerda» |
| core-loop12, R15006 | «nivel al menos 2 y al menos N(1/a − 1)» |
| core-loop12, R15007 y 24 + 24 | escribir: giro propio en el lado del color; sin giro propio en coste 1 |
| core-loop12, R15008 | la suma 1 es un resultado, no una entrada; la luz no hace falta |

## 6. Límites

1. Mismo modelo y misma línea que los autores.
2. *No rehecho:* R14720, los lemas 1 y 2 de core-law, el peso 6 − 3A de core-joining (comprobado solo en las tres cuerdas conocidas), la salida de 12 + 12, la línea 3b.
3. El 6 + 6 está mirado hasta el nivel 10. Sus choques siguen sin hacer.
4. R15064 descansa en dos hipótesis de core-joining sin cerrar.
5. *Ejecutado:* `core_review15.py` y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15060 | Second derivation of R15000 to R15002: same content as the joining rules (24 x cost), positions cancel in the difference, c_L - c_R = 0 or +-12 if the unprojected surface theory is local with only bosons and fermions; equivalent to the graviton being one of them | symbolic, with hypotheses |
| R15061 | R15003 needs one more hypothesis: the opposite-helicity pair (dilaton, axion) is a state of the same string; the helicity-two graviton alone only gives a_L - a_R in halves | symbolic, by hand |
| R15062 | The 6 + 6 loop recomputed by another program up to level 10: positive multiplicities, one graviton, complete SO(3) groups; its free circles have a conserved charge without photon and a radius without field | symbolic; the last clause heuristic |
| R15063 | Least contents 16/3, 25/4, 25/3, 363/35 confirmed; the bound needs own spin on the colour side (else 38/5) and level at least 2 | symbolic, with hypotheses |
| R15064 | Loop, joining weight, whole powers and colour leave only 12 + 12 and 18 + 6 when both costs are below 1, without using light; equal sharing of light's spin in 18 + 6 is an output; the loop alone leaves continuous families | heuristic |
| R15065 | Third edition of the law: the D = 8 step uses the weak force unbroken and quark and W masses small against the string; not in the list, to be added | symbolic, by hand |
| R15066 | Discard lemma: S and J survive as stated; G survives only if each symmetry also respects the surface rules (counterexample: turning two inner fermions without their positions) | symbolic, by hand |
| R15067 | Hand of the antiparticle rederived for fast and resting quarks, D = 3 to 11; even D and the K3 spectrum with opposite hands now have opened sources | symbolic; literature |
| R15068 | VERDICT: core-loop12, the third edition and the discard lemma hold with hypotheses; no survivor other than 18 + 6 found once the joining rules are used | heuristic |

Dependencias: R15060 a R15063 de R15000 a R15007; R15064 de R15060, R15063 y R14940; R15065 de R14792; R15066 de R14967; R15067 de R14960 a R14962; R15068 de todas. Libres: R15069 a R15079.

## 8. Siguiente paso

Una pregunta: *con los dos costes menores que 1, ¿obliga la gravedad a que la unión lleve la pareja del gravitón?* Con un sí, el paso 1 queda en «24 + 12, o 18 + 6» sin usar la luz, y todo depende de core-onecharge.

**Mapa:** ninguna cuerda cambia de estado.

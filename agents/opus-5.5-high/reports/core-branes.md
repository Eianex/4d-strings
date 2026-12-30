**Decisión en 4D que cambia: la palabra «cerrada» se queda en la ley, pero ahora sabemos cuánto trabajo hace. En un plano interior plano, liso o doblado en punta, ya sobra: basta con pedir que el mundo dure. Solo hace falta para cuerdas abiertas cuyo interior no es un plano.**

# core-branes: ¿caben ocho dimensiones si la cuerda es abierta?

> **Nota del 31 de diciembre de 2026, integración 91.** **CORRECCIÓN:** el paso 6 de la sección 5 suponía B = 0; el mejor caso es −0,211, no −1/4, y la conclusión se mantiene (R14842). Con el espejo 0′ en Z₃ queda −1/3, no −1/6 (R14845). R14840 amplía el veredicto a todo interior con N = 2 de superficie que las hojas respeten.

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R13020 a R13028; un autor, sin revisión de fuera, a orden más bajo. Repetido al integrar, con la misma salida. «Cerrada» sigue en la frase.

**Veredicto: ABIERTO en general; «cerrada» no hace falta en un plano liso ni en uno doblado en punta.** No he encontrado ningún mundo de ocho dimensiones que dure.

## Una página para el propietario

**Paso 1. Qué es un quark con cuerdas abiertas.** Una cuerda abierta tiene dos extremos, y cada extremo se pega a una pila de hojas. En el quark, un extremo está en la pila del color y el otro en la pila de la fuerza débil. En el antiquark zurdo, el otro extremo está en una pila distinta.

**Paso 2. Quién paga la suma.** En ocho dimensiones entran 5 fuerzas: 3 de color + 2 débiles. La cuerda cerrada tiene *un* campo que paga, y no alcanza. Con hojas hay *dos*, y sí alcanza. La razón es simple: una hoja puede tenderse en dos direcciones del plano, y cada dirección trae su campo.

**Paso 3. Lo que nadie paga.** La carga total de las hojas tiene que ser cero. Si lo es, el color se equilibra solo y la suma sale. *Luego la suma no prohíbe el 8.* Lo tiene que prohibir otra cosa.

**Paso 4. Esa otra cosa es la estabilidad.** Dos hojas que se cruzan en un plano quieren unirse y enderezarse. La cuerda pequeña del cruce tiene energía negativa: un *taquión*, la señal de que ese mundo se deshace. El quark vive justo en ese cruce. He mirado tres maneras de evitarlo:

| Intento | ¿Quark sin taquión en las hojas? | ¿Qué falla? |
|---|---|---|
| 1. Hojas que se cruzan en un plano liso | no | el cruce es inestable |
| 2. Una cuerda en la que el cruce solo da partículas de materia | no | equilibrar el color obliga a no tener quark, o a un taquión de cuerda cerrada |
| 3. Hojas pegadas a la punta de un cono | **sí** | la punta misma es inestable |

El tercero es el mejor intento. Tres pilas de 3 hojas en la punta de un cono dan quarks (1 con 2) y antiquarks (3 con 1). Color: 3 − 3 = 0. Las sumas salen. En las hojas no hay taquión. Pero la punta tiene uno, y no depende de las hojas: el cono tiende a abrirse.

**Paso 5. Qué gana la ley.** La frase ya pide un mundo *que dure*. En un plano, liso o en punta, eso quita el 8 también con cuerdas abiertas. No puedo quitar «cerrada» del todo, porque hay interiores que no son planos y no los he cerrado.

*Regla para seguir en la cabeza:* con cuerda cerrada, el 8 cae porque **la suma no sale**. Con cuerda abierta en un plano, el 8 cae porque **el mundo no dura**.

**Lo que esto no dice.** No explica por qué hay cuatro dimensiones, ni qué son 1/72 y 1/144.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13020 a R13028, solo propuestas. Rama `opus-5.5-high/core-branes`. Un autor, sin revisar. Programa: [core_branes.py](../scripts/core_branes.py), un segundo, exacto; salida en [core_branes.txt](../data/core_branes.txt). Todo a orden más bajo en el acoplo. Casi todo es física conocida puesta en orden; no reclamo novedad.

Frase en vigor: la de `core-sentence` @ 370c235d (los quarks zurdos sienten la débil y ningún antiquark zurdo).

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda que interactúa poco; el mundo dura (sin taquiones) | IMPUESTO |
| Interior: un plano plano y compacto, o ese plano dividido por un giro | IMPUESTO, *es lo que limita el resultado* |
| Color equilibrado; quién siente la débil | OBSERVADO (en 4D) |
| Con hojas pagan dos campos de dos índices | **DEDUCIDO**, simbólico |
| Carga de hojas cero, luego color⁵ y tripletes netos cero | **DEDUCIDO**, simbólico; vale para hojas orientadas |
| Con supersimetría no hay quark con mano en D = 8 | **DEDUCIDO**, a mano |
| Plano liso, cruces de tipo II: siempre taquión | **DEDUCIDO**, a mano |
| Plano liso, cruces que solo dan fermiones: sin quark o con taquión | **DEDUCIDO**, a mano, hipótesis en la sección 5 |
| Plano dividido por un giro: taquión en la punta | literatura sin espejo; *argumento físico* con espejo |
| Tres pilas en un cono Z₃ | **CONTRAEJEMPLO** a «el taquión de las hojas es inevitable» |
| Hojas en un toro o en un cono | **CONTRAEJEMPLO** a «la suma prohíbe D = 8» si se quita «cerrada» |

## 2. Quién paga (*simbólico*)

En el toro cada pila tiene N hojas y dos números, (n, m). El número de cruces de a con b es n_a m_b − m_a n_b. Sea Xⁿ = Σ n_a tr e^F y Xᵐ = Σ m_a tr e^F, y el número pequeño el grado en F. La suma entera es exactamente

        suma de productos Xⁿ_k × Xᵐ_(5−k), con signos alternos, k de 0 a 5

| k y 5 − k | Quién paga | Ejemplo |
|---|---|---|
| 0 y 5 | **nadie**; hace falta Xⁿ₀ = Xᵐ₀ = 0 | tr C⁵ sola |
| 1 y 4 | formas de 0 índices (o sus duales, de 6) | tr F × tr C³ tr F |
| 2 y 3 | **dos** formas de 2 índices (o sus duales, de 4) | tr C³ × tr W² |

- Las formas de 1 y 3 índices no pagan: los grados no casan.
- La curvatura multiplica todo por un factor común par. No cambia quién paga.
- El término tr C³ × tr W² sale con 1/12 por quark, igual que en R12780.
- Las cargas sueltas que paga una forma de 0 índices ganan masa. Color y débil no.

Que la condición sin pagador equivale a la carga total es literatura: Bianchi y Morales, [hep-th/0002149](https://arxiv.org/abs/hep-th/0002149) (leído el resumen).

## 3. Con supersimetría

En D = 8 la supersimetría más pequeña tiene 16 cargas (ya en `core-d8check`, sección 3). La única familia de estados sin masa con carga es la de las fuerzas. Si hubiera un quark (3, 2) sin masa, habría también portadores de fuerza (3, 2): color y débil serían parte de una fuerza mayor, y el fermión vendría con las dos manos por igual. **No hay quark con mano.** Por eso todo lo que sigue va sin supersimetría.

## 4. Cruces de tipo II en un plano liso (*a mano*)

Sea θ el ángulo entre las dos hojas, en medias vueltas, con 0 < θ < 1.

1. La cuerda del cruce tiene dos estados de espín 0 bajos, con energías −(1 − θ)/2 y −θ/2.
2. La regla de signos guarda uno de los dos: uno para hoja con hoja, el otro para hoja con antihoja.
3. **Los dos son negativos.** No hay ángulo que lo evite.
4. El quark con mano pide que las hojas de color y débil no sean paralelas. Entonces se cruzan, y el taquión lleva color y débil.

Flujo magnético es lo mismo visto en el plano dual: el campo cargado gana −|diferencia de flujo|. Con tres planos los ángulos se compensan entre sí; con uno no hay con qué. Coincide con Rabadán, [hep-th/0107036](https://arxiv.org/abs/hep-th/0107036).

**Vale también** si el mundo se divide por desplazamientos, por el signo de los fermiones o por un espejo: el cruce es local y la cuerda del cruce no se entera. El espejo puede quitar el taquión de una hoja con *su propia* imagen si la pila es de 1, pero el quark está entre pilas distintas, o en una pila de color de 3, donde nunca se quita del todo.

## 5. Cruces que solo dan fermiones (*a mano*)

Este es el resquicio serio. En la cuerda de tipo 0 hay hojas de dos clases, e y m. Entre e y m la cuerda abierta *solo* tiene fermiones: no hay taquión en ese cruce. El taquión que queda es de cuerda cerrada, y hay un espejo que lo quita y cambia e por m (Sagnotti; Blumenhagen, Font y Lüst, [hep-th/9904069](https://arxiv.org/abs/hep-th/9904069), sección 3). Ellos construyen D = 10, 6 y 4, no 8.

1. Dos hojas e no paralelas sí tienen taquión (sección 4). Luego **todas las hojas e son paralelas**, en uno u otro sentido, con dirección v. Las m son sus imágenes, con dirección v′.
2. Hace falta v′ distinta de v; si no, no hay mano.
3. Carga cero: (hojas menos antihojas) × v′ + (carga del espejo) = 0. La carga del espejo apunta en su propia dirección, que el espejo no mueve.
4. Si hojas menos antihojas no es cero, v′ es esa dirección. Entonces v = v′: **no hay quark**.
5. Si es cero, el espejo no tiene carga. En un plano liso eso pide un espejo con medio paso, o dos líneas de carga opuesta. Son duales entre sí.
6. Con lado L, medido en unidades de 2π√α′, el taquión cerrado sobrevive de dos formas:
   - con una unidad de momento: energía 1/(4L²) − 1/2. Para quitarlo hace falta L ≤ 1/√2;
   - enrollado una vez: energía L²/4 − 1/2. Para quitarlo hace falta L ≥ √2.
7. **Las dos cosas a la vez son imposibles.** En el mejor caso, L = 1, queda −1/4.

Ejemplo con la cuerda 0′ y flujos q: tripletes netos = 24 q_color + S, quarks = q_color + q_débil, y S = 0 obligado. Color equilibrado da q_color = 0; quark da q_débil ≠ 0; dos flujos distintos dan taquión.

**Otras divisiones posibles.** Si otra operación cambia e por m *sin* mover la dirección, entre las e aparecen v y v′, y vuelve el taquión del paso 1. Si una cambia hojas por antihojas, cada pila contiene su contraria y el número neto de quarks es cero. Si lo que cambia e por m es un giro, y no un espejo, el quark y el antiquark de cada pila salen siempre juntos: la frase no se cumple.

*Hipótesis:* hojas planas y rectas; el toro torcido lo he tratado por su única línea de espejo, que tiene carga.

## 6. El cono: el mejor intento (*simbólico, y literatura*)

Hojas de tipo IIB pegadas a la punta de C/Z₃. Los campos son los de Adams, Polchinski y Silverstein, [hep-th/0108075](https://arxiv.org/abs/hep-th/0108075), sección 2. Con pilas N₁, N₂, N₃:

- fermiones zurdos (N₁, N̄₂) + (N₂, N̄₃) + (N₃, N̄₁), y escalares sin masa; **ningún taquión en las hojas**;
- la carga de la punta pide N₁ = N₂ = N₃. Con color en la primera, 3, 3, 3;
- quark = (3, 3̄, 1), antiquark zurdo = (3̄, 1, 3). La fuerza de la pila 2 la siente el quark y ningún antiquark. Color: 3 − 3 = 0. Solo tripletes llevan color;
- la suma entera se parte en productos otra vez, con dos pagadores, ahora pegados a la punta. tr C³ × tr F₂² sale con 1/12 y está pagado.

Para cerrar el plano, T²/Z₃ tiene tres puntas: hojas en una y antihojas en otra dan carga total cero, y si están lejos no hay taquión entre ellas.

**Lo que falla.** La cuerda cerrada enrollada en la punta tiene energía −1/3 por lado: un taquión. Su efecto es abrir el cono (misma referencia).

*Aviso:* aquí la «débil» es una fuerza de tres caras. No he construido el paso a dos caras.

**¿Hay algún cono sin ese taquión?** Un giro θ en un plano da a la cuerda cerrada los mismos dos estados, −(1 − θ)/2 y −θ/2. La regla de signos guarda al menos uno.

- Sin espejo, siempre queda. *Literatura* para giros impares; a mano para el resto.
- Si el espejo cambia un giro por su contrario, sobrevive una combinación. Lo dice Blumenhagen, Font y Lüst, sección 5.
- Si el espejo no los cambia, en la cuerda 0′ quita uno de los dos y deja el otro: para Z₃ queda −1/6. En tipo II, esa cuerda cerrada se comporta como la que une dos líneas de espejo a un ángulo, y su signo es el del caso sin ángulo: sobrevive. *Argumento físico, no demostrado.*

## 7. Qué queda abierto

- **Interiores que no son un plano**, ni liso ni dividido: los que solo se describen por su simetría en la superficie de la cuerda. Mi argumento usa ángulos, y ahí no los hay.
- **Divisiones que giran solo un lado** de la cuerda. En ellas una hoja y su imagen no son paralelas, lo que apunta a taquión. No lo he cerrado.
- Curvatura, o hojas que cambian el plano con acoplo fuerte: fuera, porque se pide cuerda débil y espacio plano.
- Estabilidad más allá del orden más bajo. El cono y la cuerda 0′ tienen además energía de vacío sin compensar.
- Anomalías globales: no comprobadas. Solo podrían quitar mundos, no añadirlos.

**Lo primero que falla** si alguien quiere quitar «cerrada»: no hay demostración fuera del plano.

## 8. Correcciones

- **A R12784** (no cambia su verdad): su taquión es el de las hojas en el toro. *En un cono las hojas no tienen taquión*; lo tiene la cuerda cerrada. No se puede decir «las cuerdas abiertas con quark en D = 8 siempre tienen un taquión abierto».
- **Al encargo:** una carga total cero no es solo una condición más. En hojas orientadas *ya implica* el color equilibrado. Con espejo no lo implica: ahí quedan 24 q_color tripletes, como en R12783.

## 9. Frase propuesta

No cambiar la frase en vigor. Se puede añadir una línea: *«Si la cuerda es abierta y su interior es un plano, liso o en punta, el 8 cae igual: la suma sale, pero el mundo no dura.»*

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13020 | Verdict: in D = 8 'closed' can be replaced by 'free of tachyons' when the inner space is a flat plane or its quotient by a rotation; for other open strings it stays imposed; no counterexample found | verdict, uses R13022 to R13026 |
| R13021 | With sheets on a two-torus the D = 8 sum is a sum of products of two total charges: two two-forms pay tr C^3 tr W^2, zero-forms pay degree 1 x 4, and only the total sheet charge has no payer | symbolic; literature hep-th/0002149 |
| R13022 | On a flat two-torus every type II crossing of non-parallel sheets has a tachyon, energies -(1-t)/2 or -t/2, so a handed quark there is always unstable | symbolic, by hand; literature hep-th/0107036; extends R12784 |
| R13023 | In type 0 strings with a mirror, crossings with only fermions give no tachyon-free handed quark on a flat two-torus: either all sheets are parallel to the mirror line, or the mirror has no charge and a closed tachyon survives | symbolic, by hand; straight sheets assumed |
| R13024 | A mirror without charge on a flat plane leaves a closed type 0 tachyon at every size: momentum asks L <= 1/sqrt 2 and winding L >= sqrt 2 in units 2 pi sqrt(alpha') | symbolic |
| R13025 | Three piles of three sheets at the tip of C/Z3 in D = 8 give a quark whose second force no left antiquark feels, balanced colour, paid sums and no open tachyon; the closed string at the tip has one, energy -1/3 per side | symbolic for the sums; spectrum and tachyon from hep-th/0108075 |
| R13026 | A plane divided by a rotation keeps a closed tachyon at the tip, with or without a mirror | literature without mirror; heuristic with mirror |
| R13027 | With 16 supercharges in D = 8 open strings have no handed quark | by hand, known |
| R13028 | For oriented sheets on a torus zero total charge implies balanced colour; with the 0' mirror 24 q triplets per unit of colour flux remain | symbolic; agrees with R12783 |

R13029 a R13039 quedan libres.

**Mapa.** Ley, paso 3 en D = 8 con cuerdas abiertas: *abierto*, cerrado en el plano. Ninguna cuerda cambia de estado.

**Ejecutado:** `core_branes.py` entero y `ruff` sobre él. Ni pytest ni Lean. El programa comprueba sumas, energías y el paso 6 de la sección 5 en toros rectangulares; los pasos 1 a 5 son a mano.

## 11. Siguiente paso

Ninguno urgente: la ley no lo necesita. Si se quiere quitar «cerrada» del todo, la pregunta exacta es: *en un interior de D = 8 sin taquiones cerrados, ¿un número neto de fermiones entre dos bordes obliga a un estado de espín 0 con peso menor que 1/2?*

- **Eslabón de la ley:** la cadena entera, 26 → 10 → 4. **Decisión en 4D que cambia:** la cadena de `core-chain` se puede seguir contando, pero como «cinco suposiciones dejan 10 o 4», no como explicación del 4.
- **Impuesto:** Espín, Una, Todo gira, Paso propio, Cero. Ninguna sobra.
- **Deducido:** D = 10 o D = 4; caen 8 y 6; tras el signo, el único primo nuevo que cabe es el 3.
- **Seguir o cerrar:** la cadena **se sostiene con hipótesis**. No hace falta repasarla más; falta una causa para Cero.

# core-review8: repaso de la cadena, del reloj de cuatro horas y de las clases

> **Nota del 30 de diciembre de 2026, integración 89.** **CORRECCIÓN a 1.3:** la hipótesis «toro girado igual en los dos lados» sobra (`core-review9`, R14343). La lista de R14261 queda como control.

> **Nota del 30 de diciembre de 2026, integración 88.** Registrado como R14260 a R14267. Programa repetido, misma salida. Sus tres correcciones están puestas en R11480, R14203 y R14209, y la frase sobre M1 de `core-otherthree`, tachada. Para la pregunta final hay una propuesta de Astra (R8399, suya), en lectura en `core-review9`, sin conclusión.

## Para el propietario

**La cuenta, por pasos.** Cada dirección de espacio gasta 1/24 en cada manera de cerrar la cuerda. Hay 1 para gastar.

1. **Sin operación:** 1 manera. Caben 24 ÷ 1 = 24. D = 24 + 2 = 26.
2. **Con un signo:** 1 + 2 = 3 maneras. Caben 24 ÷ 3 = 8. D = 8 + 2 = 10.
3. **Con el signo y un tercio de vuelta:** (1 + 2) × (1 + 3) = 12 maneras. Caben 24 ÷ 12 = 2. D = 2 + 2 = 4.

**Por qué el 3 y no el 5.** Un primo nuevo p multiplica las maneras por 1 + p. Con el 3 salen 12 y caben 2 direcciones. Con el 5 salen 18 y cabe solo 1. No hace falta suponer D = 4.

**Por qué caen 8 y 6.** Girar lo interior y conservar el signo pide 6 maneras o más. Entonces caben 4 direcciones como mucho, y D = 8 pide 6. En D = 6 hay sitio justo para medias vueltas en dos planos. Repetidas dan dos vueltas enteras: dos signos, que se anulan. El signo no aparece.

**Qué sostiene cada frase.** Las he quitado de una en una:

| Frase impuesta | Si se quita | ¿Hecho observado detrás? |
|---|---|---|
| **Espín:** un lado es el de la supercuerda | no hay signo ni 10 | sí, en parte: existen electrones |
| **Una** sola operación | vuelve D = 6 | no |
| **Todo gira** lo que no es espacio | vuelve cualquier D | no; solo que no vemos más dimensiones |
| **Paso propio:** al repetir, sale el signo solo | vuelven D = 8 y D = 6 | no |
| **Cero:** nada girado empieza bajo cero | desaparece la cuenta entera | no |

**La que más carga es Cero, y es también la más débil.** No tiene causa conocida en el paso 3, depende de cómo se escriba la cuerda y nuestras cuerdas de trabajo, M1 y M56, no la cumplen.

**La lista más corta.** Hay dos, y no dicen lo mismo:

- *Con la cuenta de maneras:* las cinco frases. El 4 sale, pero cuatro de ellas no tienen un hecho detrás.
- *Con un hecho observado:* dos frases impuestas, «cuerda cerrada que interactúa débilmente» y «un lado con espín». Dan 26 y 10 como máximos. El 4 lo pone el quark: el zurdo siente la fuerza débil y ningún antiquark zurdo la siente. Es más corta, pero ese hecho se midió en 4D: encaja, no explica. Esta lista viene de `core-review2`; aquí no se ha repetido.

**Los otros dos puntos.** El giro (1, 1, −2)/6 no trae un reloj de cuatro: **se sostiene**. El escape «quarks menos antiquarks» **se sostiene**, con un aviso: con tres horas, para los quarks ese reloj es el propio color. R14101 está bien registrado; le convienen dos aclaraciones.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Revisión de la misma línea y modelo, no externa. Mi derivación se guardó en el commit 89b364ea, **antes** de abrir las demostraciones; antes solo había leído resúmenes, títulos del registro y títulos de sección. Programa: [core_review8.py](../scripts/core_review8.py), exacto, un segundo. Salida: [core_review8.txt](../data/core_review8.txt).

## 1. La cadena (R11480 a R11492)

### 1.1 El techo, rehecho
1. Sea f el recuento izquierdo con la operación g insertada, de orden N. Todo lo interior derecho gira, luego los momentos fijos son puramente izquierdos y f es holomorfa, de peso −(D − 2)/2.
2. Multiplico todas sus imágenes. Las parejas son (gᵃ, gᵇ) con a, b, N sin factor común.
3. Ceros menos polos: suma de profundidades = (D − 2)·ψ(N)/24 + ceros, con ψ(N) = N × producto de (1 + 1/p).
4. Con Cero, la única profundidad es el 1 de la cuerda sin girar. Queda **(D − 2)·ψ(N) ≤ 24**. ∎

*Hipótesis:* los recuentos se cierran salvo fases finitas; la derecha gira con todo el orden. *Estado: simbólico.*

### 1.2 Los casos
Paso propio: gᵐ = signo, así que N = 2m.

| D | Condición | Resultado |
|---|---|---|
| 10 | m = 1: 8 × 3 = 24 | cabe, lleno |
| 8 | m ≥ 2 da ψ ≥ 6; caben 4 direcciones y se piden 6 | cae |
| 6 | ψ ≤ 6, luego N = 4: dos medias vueltas, cuyo cuadrado es +1 sobre espinores | cae |
| 4 | ψ ≤ 12: N = 4, 6 u 8 | N = 4 usa 1/2; N = 6 lo llena; N = 8: ver 1.3 |
| impar | un giro de dimensión impar deja un eje quieto | cae, con una sola operación |

Coincide con `core-chain`, sección 2.

### 1.3 El orden 8, el eslabón que el título no enseña
El orden 8, con (1,1,1)/4 o (1,2,2)/4, **pasa la cuenta con igualdad**: 2 × 12 = 24. `core-chain` lo quita con R11328, que supone el toro girado igual en los dos lados. Lo he comprobado por otra vía, listando todos los desplazamientos de orden 8 sobre E8 × E8 con ese toro: 252 y 254 parejas ajustan niveles y **ninguna cumple Cero**. *Numérico exacto.*

Para un lado izquierdo general no está demostrado aquí. **D no cambia:** el orden 8 también da D = 4. Lo que depende de él es «solo la mitad o el tercio» y «los tres planos iguales», porque (1,2,2)/4 no los tiene iguales.

Como control, la misma lista da una solución para el signo en D = 10, una para la mitad, dos para el tercio y cero para los tres giros de D = 8 y D = 6 probados.

### 1.4 Las frases, una a una
- **Sin Paso propio.** Un tercio en un plano, D = 8, con SU(9) × SU(9): empieza en 0 y llena el sitio (6 × 4 = 24). Media vuelta en dos planos, D = 6: empieza en 0.
- **Sin Una.** Contraejemplo en D = 6: el signo s y una media vuelta h de dos planos, como dos operaciones que conmutan. Las tres clases s, h y sh empiezan en 0 por la izquierda, luego no hay taquión. Es consistente a un lazo: para dos operaciones de orden 2 basta el ajuste de niveles de s, h y sh, y los tres se cumplen.
- **D = 8 no necesita Una.** En un plano, si el grupo contiene el signo y un giro h, entonces h o sh tiene orden par de 4 o más. Su ψ es 6 o más, y el techo pide 4 o menos. ∎ Una solo hace falta para quitar D = 6 (y D = 3, R11822).
- **Sin Todo gira.** SO(16) × SO(16) en un toro da cualquier D.
- **Sin Cero.** No hay techo. Los controles de D = 6 de R11484 no los he repetido.
- **Sin Espín.** No hay signo en el espacio, y el 10 tampoco aparece como tope derecho.

**No rehecho:** 84 pesos y 896 fermiones, R11486 y R11487 (líneas de Wilson), R11491 (17/3). Sí las fases de los espinores: 3/4 las cuatro con la mitad; 1/2, 5/6, 5/6, 5/6 con el tercio. Las dos manos son distintas en ambos casos.

## 2. core-fourhours

### 2.1 El escape (secciones 2.1 y 2.4; R14200, R14203)
**R14200 se sostiene.** Rehecho a mano: con 3 horas, 4 soluciones, todas con Higgs 0; con 4, 8 en total, 4 con Higgs no nulo y 2 uniformes; con 3 × 3, 64 + 336 = 400.

**Aviso.** Con tres horas, (Q, uᶜ, dᶜ) = (1, −1, −1) es la trialidad del color. No es un reloj nuevo: el color ya separa un quark zurdo de un antiquark zurdo. Lo nuevo del escape está en los leptones, o en los quarks si el número de horas no es 3.

**R14203 se sostiene, con un hueco pequeño que se cierra.** El paso «x, −x o 0 y suman 0: las tres son x» olvida x + (−x) + 0 = 0. Se arregla así: con un tercio en los tres planos la clase 0 solo tiene fuerzas y gravedad, porque la materia sin masa lleva fase 1/3 a la derecha. Sin el 0, solo quedan x + x + x o sus contrarias. Por otra vía: las clases con materia sin masa son isótropas en Z3³, y ahí no caben dos independientes ortogonales; luego x = y = z.

**Alcance de «se borra entera».** Vale para la cuenta de clases, y también si se combina con la hipercarga: Hu y Hd tienen Y contraria y la misma clase. Una mezcla con *otra* carga continua que valga lo mismo en Hu y Hd sí puede sobrevivir. Entonces las horas son (q, −q, −q): otra vez el reloj de especie.

### 2.2 El giro (1, 1, −2)/6 (sección 4.3; R14209)
**Se sostiene.**
1. El cubo da 0, 1/2, 1/2, 0 en una mano y lo mismo en la otra. El giro tiene orden 6 en los espinores. No hay orden 4.
2. La parte de 2 de N*/N tiene exponente 2. Mi camino usaba el ajuste de niveles; el del informe solo usa que N₀ es par, y es mejor.
3. Hipótesis que conviene escribir: 6V está en N₀, es decir, la operación no dobla su orden por fases. Lo he comprobado para E6: el cubo invierte un D4, y las proyecciones de E6* caen en D4*, de longitud² entera. No hay doblamiento. ∎

No excluye un reloj de cuatro hecho con cargas continuas; el informe ya lo dice.

## 3. R14101
**La redacción registrada es correcta, y la más ancha del informe no está probada.**

Prueba propia: el número M de parejas cumple M(a, b) = M(ā, b̄), y la antipartícula cambia la mano. Si a = ā, el número neto de la clase a es igual a su opuesto: cero. ∎ No hace falta que las clases se correspondan una a una, como pide el informe.

**La segunda mitad necesita que las clases se sumen.** Distinta de su opuesta no implica una carga central. Ejemplo algebraico: en SU(3) a nivel 4, las clases 10 y su conjugada son distintas, tienen las dos trialidad 0, y dentro de las clases de trialidad 0 no hay ninguna carga central. Por eso la frase de `core-otherthree` §6, «la materia con mano de M1 lleva una carga central de orden mayor que 2», **no se sigue**: M1 gira la izquierda. De M1 queda solo «clase distinta de su opuesta».

**Dos aclaraciones:**
1. «Con mano neta» se cuenta dentro de una clase. Otras copias con las mismas cargas pueden estar en clases iguales a su opuesta.
2. «Que ninguna fuerza lleva» quiere decir que los portadores tienen valor 0. No quiere decir ajena a nuestras fuerzas: puede ser el centro del color (R14107). Además N debe ser *toda* la red puramente izquierda.

## 4. Límites
- Misma línea y mismo modelo; hace falta un lector externo.
- Nivel árbol y un lazo. El techo supone recuentos escalares salvo fases.
- La lista de orden 8 cubre E8 × E8 con desplazamiento y toro girado igual en los dos lados. Nada más.
- El contraejemplo de D = 6 es un control. No he contado su materia ni digo que sea nuevo, y no se sigue estudiando.
- No entro en Cero más allá de quitarla (lo estudia `core-allzero`).

## 5. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14260 | REVIEW of R11480-R11481 by an independent derivation: with the five sentences only D = 10 and D = 4 remain; order 8 meets the bound with equality, and its exclusion needs the torus turned alike on both sides | symbolic; same line |
| R14261 | No shift of order 8 on E8 x E8 with (1,1,1)/4 or (1,2,2)/4 acting alike on both sides of the torus keeps every turned class at zero or above (252 and 254 level-matched pairs) | numerical, exact list |
| R14262 | None of the five sentences is redundant: without Own step, D = 8 (third, SU(9)^2) and D = 6 (half turn) return; without One, D = 6 with a sign and a half turn of two planes starts at 0, 0, 0 | symbolic, exact arithmetic |
| R14263 | D = 8 falls for any number of commuting operations that include the sign, if nothing turned starts below zero | symbolic, written proof |
| R14264 | After the sign a new prime p multiplies the ways by 1 + p, so (D - 2)(1 + p) <= 8 and p = 3 is the only one compatible with even D > 2, without assuming D = 4 | symbolic |
| R14265 | REVIEW of R14203 and R14209: both hold; R14203 needs that class 0 has no massless chiral matter, R14209 that the order is not doubled, checked for E6 | symbolic; same line |
| R14266 | A clock of three hours counting quarks minus antiquarks is colour triality on quarks, so it is not a new charge there | symbolic |
| R14267 | REVIEW of R14101: the registered wording holds; a class different from its opposite does not imply a central charge when classes do not add (SU(3) level 4, triality zero), so nothing follows for M1 beyond the class | symbolic; same line |

R14268 a R14279 quedan libres. **Correcciones a los registros:** R11480, añadir «torus turned alike on both sides for order 8» y «right order faithful»; R14203, añadir la hipótesis de la clase 0; R14209, «6V in N0»; `core-otherthree` §6, primera viñeta. **Mapa:** ningún modelo cambia de estado.

## 6. Comprobaciones y siguiente paso
- Corrido: `core_review8.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.
- **Siguiente paso:** que Astra, como lectora externa, revise 1.3: ¿hay una izquierda general de orden 8 que cumpla Cero? Solo decide «planos iguales», no D.

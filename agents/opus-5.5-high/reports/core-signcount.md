**Decisión en 4D que cambia: ninguna cuerda. El signo de «fermiones ligeros menos bosones ligeros» no decide qué direcciones se abren. La flecha «seis se cierran, tres crecen» sigue sin causa, y esta vía se cierra.**

- **Eslabón de la ley:** el más débil, qué mantiene cerradas seis direcciones y deja crecer tres.
- **Impuesto:** cuerda cerrada débil, sin supersimetría exacta; la intensidad sujeta a mano (nada la sujeta hoy); fermiones que vuelven iguales al dar la vuelta.
- **Observado:** tres direcciones grandes; las partículas ligeras conocidas; energía del vacío positiva.
- **Deducido:** la regla del signo, con sus condiciones, y que trata igual a todas las direcciones. *Eso cierra la vía.*

# core-signcount: ¿decide una cuenta qué direcciones se abren?

> **Nota del 30 de diciembre de 2026, integración 87.** Registrado como R14180 a R14188. Programa repetido, 16 de 16.

## Una página para el propietario

**La idea.** Una dirección cerrada tiene energía de vacío, la de Casimir. Los bosones la hacen negativa y los fermiones, positiva. Llamo s a los estados fermiónicos ligeros menos los bosónicos.

1. **La regla, cuando vale.** Con s positivo, la energía baja al crecer la dirección: *empuja a abrir*. Con s negativo, *empuja a cerrar*. Los signos de partida eran correctos.
2. **Nuestro mundo.** Fermiones: 72 de quarks + 12 de electrón, muon y tau + 6 de neutrinos = 90. Bosones: 2 + 2 + 16 + 6 + 3 + 1 = 30. Sale s = +60: abrir.
3. **El mundo de diez.** La cuerda sin supersimetría SO(16) × SO(16) tiene 4096 fermiones y 1984 bosones. Sale s = +2112: *también abrir*.

**Va en contra de la idea.** Por la cuenta, seis direcciones más se abrirían igual que las nuestras. Leída así, prefiere diez a cuatro.

| Mundo | s | ¿Qué dice la cuenta? |
|---|---:|---|
| 26, solo bosones | −576 | cerrar; pero es inestable y la cuenta no manda |
| 10, supercuerda | 0 | nada |
| 10, sin supersimetría | +2112 | abrir |
| 4, partículas conocidas | +60 (o +66) | abrir |

**Y además la cuenta casi nunca manda.** Falla en este orden:

1. **El mundo abierto tiene su propia energía**, que crece con el volumen. En M50, a tamaño 1,73, vale 1,21 frente a 0,20 del empuje de los fermiones. Al agrandar un poco más, 5,11 frente a 0,08.
2. **Esa energía empuja hacia un lado u otro según qué intensidad se sujete.** Con la de cuatro dimensiones fija, M50 se cierra. Con la de diez fija, se abre. Hoy nada sujeta ninguna.
3. **La materia con mano que vive en puntos no cuenta.** No da la vuelta a la dirección, así que no nota su tamaño. Era la esperanza de la idea, y no aporta nada.
4. **El signo depende de otra elección.** Si los fermiones cambian de signo al dar la vuelta, empujan como los bosones: nuestro mundo pasa de abrir a cerrar.

**¿Podrían ser distintas las seis y las tres?** Al abrir una dirección lisa, la cuenta no cambia: s = +60 en cuatro da +60 en cinco, y +60 en seis. Para que cambie hay que girar, y entonces decide la cuerda de partida, no nuestra materia.

**Tres cuerdas, tres respuestas:** 610 se cierra, M50 depende de lo que se sujete y M52 no siente ningún empuje.

**Las tres direcciones grandes** crecen por la expansión. Una energía positiva hace crecer todas las direcciones grandes por igual, sean 3 o 9. No elige el tres.

**Veredicto: VA EN CONTRA**, y donde no va en contra depende de la cuerda. Es el quinto intento de causa que falla. *El 4 sigue siendo seleccionado, no explicado.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14180 a R14188, solo propuestas. Un autor, sin revisar; un lazo. Programa: [core_signcount.py](../scripts/core_signcount.py), unos segundos, 16 comprobaciones; salida en [core_signcount.txt](../data/core_signcount.txt). No construye cuerdas.

## 1. Lo que ya estaba resuelto

1. La ley fija que dos direcciones transversales quedan quietas, no que las otras seis sean pequeñas (`core-close`).
2. M56 puede abrir una dirección, y M60 un plano, a nivel árbol (`core-open`, `core-close`).
3. Que las seis no crezcan tiene en M56 una causa condicional: hacia dentro si solo el dilatón rompe la supersimetría (`core-push`, `core-push15`); esa hipótesis no se sostiene (`core-hidden`).
4. Los planos girados solo a la derecha no tienen tamaño neutro (`core-sizes`). Ahí no hay nada que empujar.
5. Con energía V positiva, una dirección cerrada grande crece, en cualquier D (`core-cause4`, R13568).
6. M50: V es un tercio de la de su toro sin girar; la parte girada no ve el tamaño y suma cero (R11108; `core-m50`).
7. Su volumen empuja hacia dentro con la fuerza de 4D fija (`core-nine`, sección 6).
8. M52: la energía no depende del toro (R11440, R11445). 610: cerca del borde supersimétrico V es proporcional a −(N_b − N_f) y⁴ sin líneas de Wilson (R6058).

Lo nuevo aquí es juntar la cuenta con esos resultados, separar sus dos términos en M50 y el alcance de la regla.

## 2. La fórmula y su signo

Mundo plano de D dimensiones, una dirección de longitud L, campos sin masa que vuelven iguales. Energía por unidad de volumen:

    ρ = + s · c / L^D        c = Γ(D/2) ζ(D) / π^(D/2) > 0        s = N_f − N_b

*Conocido.* Es la misma regla de signos que [Arkani-Hamed, Dubovsky, Nicolis y Villadoro](https://arxiv.org/abs/hep-th/0703067), ecuación (2) y texto que sigue.

**Fases al dar la vuelta.** Peso relativo al de un bosón periódico, con a = 1 − 2^(1−D) y b = 1 − 3^(1−D):

| Fase | Peso | D = 2 | D = 5 |
|---|---|---:|---:|
| vuelta entera | 1 | 1 | 1 |
| 1/2 | −a | −1/2 | −0,94 |
| 1/3 | −b/2 | −1/3 | −0,49 |
| 1/6 | +ab/2 | +1/6 | +0,46 |

En D = 2, multiplicado por 1/24, salen los cuatro números de la ley: 1/24, 1/48, 1/72, 1/144. Son el Casimir de *la propia cuerda*. **El balance no pasa al espacio:** 1 − 2 × 1/2 y 1 − 3 × 1/3 valen cero en D = 2; en D = 5 quedan −0,87 y −0,48. No se puede usar el balance de la ley para una dirección del espacio.

**Qué se sujeta.** Con n direcciones cerradas de longitud L y d = D − n restantes, energía medida en unidades de Planck de d:

| Término | Intensidad de d fija | Intensidad de D fija |
|---|---|---|
| Casimir | s / L^d | s / L^(d(D−2)/(d−2)) |
| energía propia Λ del mundo abierto | Λ · L^n | Λ / L^(2n/(d−2)) |

El Casimir no cambia de sentido. El término de Λ, **sí**. En una teoría de campos sin dilatón solo existe la segunda columna.

**Sin sujetar nada**, el camino de máxima pendiente con Λ > 0 acorta la dirección en longitudes de cuerda (−1 por paso) y la alarga en longitudes de Planck de D, 2/(D − 2) por paso. Vale para todo reparto de D en d + n: solo aparece D. *Simbólico; es la pendiente del potencial, no la solución cosmológica.*

**Cuándo manda la cuenta.** Hace falta que L^D sea mucho menor que |s| c / |Λ|. En una cuerda sin supersimetría, Λ es normalmente del orden de la escala de cuerda, y eso obliga a tamaños de cuerda, donde contar solo lo ligero ya no vale.

**Supersimetría rota por la propia dirección.** El mundo abierto tiene s = 0 y Λ = 0. Entonces cuenta el mundo *cerrado*, con el mismo signo: V = ξ (n_F − n_B) m⁴ ([Kounnas y Partouche](https://arxiv.org/abs/1511.02709), ecuación 2.4; también [Abel, Dienes y Mavroudi](https://arxiv.org/abs/1502.03087)). O sea: la cuenta «del mundo que se abre» no es la que decide en el caso mejor controlado.

**Materia en puntos o en extremos.** Un campo que vive en un punto no puede dar la vuelta. Su lazo es una constante sin L. En una cuerda dividida por un giro que mueve las seis direcciones, las piezas giradas no tienen suma sobre momentos ni enrollamientos: V(tamaño) = V(cuerda sin girar)/N + constante. Los campos ligeros de los puntos no entran en el empuje. Si una potencia del giro deja quieto un plano, ese plano recibe además lo que vive en él. Una constante positiva sí empuja hacia fuera con la intensidad de D fija, pero la fijan todos los niveles de la cuerda, no la cuenta de los ligeros.

## 3. M50: la cuenta contra la energía exacta

Toro de tres planos iguales de área T (en unidades de 4π²α′), B = 0. V del toro sin girar en M_s⁴; para M50, dividir entre 3.

| T | volumen | Casimir de los 2112 | suma | integral exacta | diferencia |
|---:|---:|---:|---:|---:|---:|
| 1,126 | 0,332 | 0,474 | 0,806 | 0,691 | +17 % |
| 1,386 | 0,620 | 0,313 | 0,933 | 0,881 | +5,8 % |
| 1,732 | 1,210 | 0,200 | 1,411 | 1,393 | +1,2 % |
| 2,200 | 2,480 | 0,124 | 2,604 | 2,600 | +0,16 % |
| 2,800 | 5,113 | 0,077 | 5,189 | 5,189 | +0,01 % |

La cuenta de los 2112 está bien: sin ella el acuerdo se rompe. Pero su empuje solo gana por debajo de T = 1,11, donde la aproximación falla un 17 %. En la integral exacta, V sube con el tamaño en todos los puntos calculados. *Numérico.*

*Detalle:* la tabla guardada de `core-m50` corta la cola en τ₂ = 2,5 y suma ahí un valor constante. A B = 0 se desvía un 0,1 % en T = 1,39 y un 0,3 % en T = 1,73. No cambia ninguna conclusión.

## 4. De paso en paso

1. **26 → 10.** s = −576 diría «cerrar», pero la cuerda bosónica tiene un taquión y su energía a un lazo no está definida. No se puede afirmar nada.
2. **10 → 4.** Con supersimetría, s = 0 y Λ = 0: empate. Sin ella, s = +2112 y Λ > 0 (I = −725,967): a favor de abrir con la intensidad de 10 fija. **Diez queda favorecido.**
3. **4 → 5, 6 o 10 con lo conocido.** Una dirección lisa conserva s, porque cada estado sin masa de D + 1 deja los mismos estados en D. Nuestra materia con mano no tiene antecesor liso: vive en puntos o sale de un giro, y ahí manda la cuerda de partida.
4. **4 → 3, nuestro mundo con una dirección cerrada** (constante de Newton de 3D fija, lo más ligero, energía del vacío medida):

| Contenido | por debajo | cambia en (micras de vuelta) | por encima |
|---|---|---|---|
| gravitón y fotón | cierra | 93 | abre |
| + neutrinos de Majorana, el menor sin masa | abre | 19 y 72: entre ellas cierra | abre |
| + neutrinos de Dirac, el menor sin masa | abre | – | abre |
| + neutrinos con signo cambiado | cierra | 105 (Majorana), 115 (Dirac) | abre |

El primer sitio, unas 20 micras, coincide con el publicado. A tamaños grandes decide la energía medida, no la cuenta. Con esa energía puesta a cero deciden los que siguen sin masa: s = −4 sin neutrinos y −2 con el Majorana más ligero, que cierran; con el Dirac más ligero, s = 0, empate. En la última fila uso el peso entero en vez de 7/8: vale para el sentido, no para las micras exactas.

## 5. Tres cuerdas sin supersimetría

| Cuerda | N_b − N_f en 4D | V / M_s⁴ | Empuje sobre su tamaño |
|---|---:|---:|---|
| 610, punto racional | +352 | −0,032 | junto al borde supersimétrico, con +48 y sin líneas de Wilson: **cierra** |
| M50, punto SU(3)³ | −864 | +0,196 | cierra con la fuerza de 4D fija; abre con la de 10 fija |
| M52 | +48 | +0,013 | **ninguno**: las piezas que ven el toro conservan supersimetría |

M52 tiene más bosones que fermiones y energía *positiva*. 610 también tiene más bosones y energía negativa. **Ni el signo de V sale de la cuenta.** Con líneas de Wilson, V toma en 610 los dos signos. No hay una razón común; es coincidencia de cada cuerda.

## 6. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Más fermiones ligeros: empuja a abrir | DEDUCIDO si los campos son periódicos y Λ es despreciable; *conocido* |
| Vale igual para todas las direcciones y todo D | DEDUCIDO; *simbólico* |
| La materia en puntos no entra en el empuje | DEDUCIDO a un lazo, giro que mueve las seis; *simbólico* |
| Fermiones periódicos | IMPUESTO |
| Intensidad sujeta, y cuál | IMPUESTO; cambia el resultado |
| s = +60 o +66 | OBSERVADO |
| «La cuenta del mundo abierto decide» | **CONTRAEJEMPLOS**: M50 a intensidad de 4D fija; M52 |
| «Seis y tres salen distintas» | **CONTRAEJEMPLO**: +2112 y +60, mismo signo |

## 7. Límites

- Un lazo, campos libres, direcciones iguales y planas. Con Λ grande el fondo plano no es solución.
- En d = 2 no hay unidades de Planck: no se dice nada de 3 dimensiones frente a 2.
- Los signos de 610 y M52 se toman de informes anteriores; no los he recalculado. De M50 sí he rehecho la integral.
- No es una prueba de que ninguna energía de vacío pueda distinguir seis de tres. Es una respuesta a *esta* cuenta.
- Leídos: las partes citadas de los tres artículos. De [Dine y Seiberg](https://doi.org/10.1016/0370-2693(85)90927-X), solo el resumen: si la supercuerda describe nuestro mundo, probablemente está fuertemente acoplada. Es el mismo problema de la intensidad suelta.
- **Ejecutado:** `core_signcount.py` (16 de 16) y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14180 | Verdict: the sign of light fermions minus light bosons of the opened world does not decide which directions close; it has the same sign for SO(16) x SO(16) in D = 10 (+2112) and for the known particles in D = 4 (+60 or +66), so it favours ten over four | verdict |
| R14181 | One loop, periodic fields, negligible bulk energy: a closed direction is pushed open if N_f > N_b and closed if N_f < N_b, whether the strength is held in d or in D dimensions (d >= 3); the rule names no dimension | symbolic; known |
| R14182 | The bulk-energy term changes the direction of its push with the strength that is held: L^n at fixed d-dimensional strength, L^(-2n/(d-2)) at fixed D-dimensional strength; along steepest descent the length shrinks in string units and grows in Planck units of D at a rate that depends only on D | symbolic |
| R14183 | Fields confined to fixed points do not enter the size dependence at one loop: if every turned piece moves the six directions, V(size) = V(unturned string)/N + constant | symbolic |
| R14184 | M50's unturned energy is bulk term plus Casimir energy of the 2112 states, within 1.2 % at T = 1.73 and 0.01 % at T = 2.8; the fermion push would win only below T = 1.11, where the split misses by 17 % | numerical |
| R14185 | Opening a plain direction keeps N_f - N_b; only a turn or a phase changes it | symbolic |
| R14186 | Phases 1/2, 1/3, 1/6 round a circle weigh -a, -b/2, ab/2 with a = 1 - 2^(1-D), b = 1 - 3^(1-D); D = 2 gives 1/24, 1/48, 1/72, 1/144, and the balances 1 + 2 and 1 + 3 hold there and fail at D = 4, 5 and 10 | symbolic for the weights, numerical for the failures |
| R14187 | Three stored strings give three answers: 610 (+48 bosons near its supersymmetric boundary) closes, M50 depends on the held strength, M52 feels no push; M52 and 610 both have more light bosons and opposite signs of V | uses R6053, R6058, R11108, R11445 |
| R14188 | Our world with one closed periodic direction, lightest neutrino massless: Majorana opens below 19 micrometres, closes from 19 to 72 and opens above; Dirac always opens; reversing the fermion phase makes both close at short distance | numerical; first part known (hep-th/0703067) |

R14189 a R14199 quedan libres.

**Mapa.** «La cuenta fermiones menos bosones decide qué se abre»: *descartado*. Ninguna cuerda cambia de estado.

## 9. Siguiente paso

Cerrar la vía. Solo se reabre si aparece una cuerda sin supersimetría con la intensidad sujeta y Λ casi nula en el mundo abierto. Entonces la cuenta de ese mundo sí decidiría, y sería una línea.

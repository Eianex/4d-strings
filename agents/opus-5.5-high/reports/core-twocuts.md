**SE CIERRA: (T) NO SALE DE LO QUE YA ESTÁ EN LA LISTA. Es una apuesta nueva. Se usa menos de lo que decía: dos trozos en vez de tres.** *Hay un contraejemplo exacto: una cuerda de D = 8 recortada, con una familia de quarks y color equilibrado. En lo comprobado cumple todas las filas de primer orden. Solo cae si se pide algo a un lazo: la fila 13, o (T).* Las dos salidas del 8 se quedan una al lado de la otra.

> **Nota del 31 de diciembre de 2026, integración 103.** R16532 lleva ahora su límite: vale *con F1 a F3 como únicos hechos.* Con dos números medidos de la W, el 8 también cae a orden más bajo por otro camino, que guardamos como control (R15800 a R15807).

> **Nota del 31 de diciembre de 2026, integración 102.** Registrado como R16530 a R16536. **Un nombre se repite:** aquí (T) y (T₀) son la frase de los dos cortes de la vuelta cerrada. En la ley, (T) es hoy otra: *lo que puede unirse se nota en algún choque* (R16484). Sus cuentas, 27 contra 29, son de antes de esa frase; la ley cuenta 30. Programa repetido: 0,93 y 10⁻¹⁴.

- **Eslabón de la ley:** el último, 8 → 4. **Decisión en 4D que cambia:** core-final no cambia la salida A por la B. «No 8» lleva siempre una frase a un lazo.
- **Impuesto:** core-final @ 461cbfb6 (filas, suposiciones, F1 a F3, las cargas, lemas 1 a 8 y 10) y core-short5 @ 946882e1, 3.2 a 3.4.
- **Deducido:** qué parte de (T) se usa; que ninguna fila de primer orden la paga.
- **Seguir o cerrar:** *se cierra.* Se reabre solo si alguien prueba el paso 3 de la sección 3.

# core-twocuts: ¿se puede quitar el 8 con menos frases?

## Para el propietario

1. **La cuenta del 8.** Una cuerda da una vuelta cerrada. El dibujo es un neumático. Se puede cortar de dos maneras, y las dos han de contar lo mismo. De ahí sale: cero quarks sobrantes en D = 8.
2. **La pregunta.** ¿Hay que suponer que los dos cortes coinciden, o sale de lo que ya pedimos?
3. **La prueba.** Tomo una cuerda real de ocho dimensiones. Tiro todas las cuerdas que llevan cierta carga, y me quedo con las neutras. Dos neutras se unen y dan otra neutra: en los choques sencillos nadie nota que falta algo.
4. **Lo que queda.** Un doblete de quarks, dos antiquarks sueltos que equilibran el color, los gluones y la W. *Es justo lo que pedimos a nuestros quarks, pero en ocho dimensiones.*
5. **¿Qué la delata?** Solo la vuelta cerrada. Los dos cortes ya no cuentan lo mismo. La cuerda entera los cumple con catorce cifras; la recortada falla.
6. **La conclusión.** Que los dos cortes coincidan quiere decir que *no falta ninguna cuerda*. Los choques sencillos no lo ven. **Hay que ponerlo.**

*Confianza:* el recorte, comprobado por código. Que cumple las demás filas, a mano. Un autor, sin lector.

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16530 a R16536, propuestas, sin leer. Programa: [core_twocuts.py](../scripts/core_twocuts.py), 3 segundos; usa `core_real8.py` de e6a79600, copiado sin cambios. No reclamo novedad.*

## 1. Lo que la salida B usa de (T), paso a paso (R16530)

Φ(τ, z) = Σ (mano) qⁿ e^(2πi carga·z). Suma sobre los estados derechos sin masa y todos los niveles izquierdos n.

| Pregunta | Respuesta |
|---|---|
| ¿Qué lazo? | el toro sin patas. *Ninguna colisión a un lazo* |
| ¿Con qué dentro? | las cargas de color y débil, y el giro propio derecho, que separa las manos. Solo modos cero |
| ¿Todo el toro? | **no:** solo el bloque χ_s − χ_c, la resta de manos. Los otros tres no se usan |
| ¿Qué corte? | solo τ → −1/τ. **El otro, τ → τ + 1, es gratis:** los desajustes son enteros (Lema 1) |
| ¿Estados que no vuelan? | todos los que entran en Φ están en la lista: si el desajuste es entero, con vibraciones X vuelan (Lema 1) |
| ¿Tiempo imaginario? | **no hace falta suponerlo:** Φ es una suma sobre la lista, con q como variable |
| ¿Finito? | sí: la suma de Φ converge si \|q\| < 1. *No la integral sobre τ* |
| ¿Hasta qué orden? | el grado 5 en z, y los grados 1 y 3 para limpiarlo |
| ¿Taquiones? | no entran: están en las otras clases. El término q⁻¹ no lleva carga |

Así que basta esto, con **dos** trozos:

> **(T₀)** *La cuenta Φ de cuerdas con mano converge, y Φ(−1/τ, z/τ) = τ⁻³ e^(2πi m/τ) Φ(τ, z).*

## 2. El contraejemplo: ninguna fila de primer orden da (T₀) (R16531, R16532)

**La cuerda.** Es la A de core-real8: D = 8, SU(9)² × U(1)², sin taquión. Sus nueve direcciones de un SU(9) llevan fases (1, 1, 1; 2, 2; −3, −2, −2, 0)/6. Me quedo con los estados de fase total entera. Las tres primeras son el color y las dos siguientes, la débil.

**Qué queda sin masa y con carga,** de una mano, exacto: **(3,2) + 2 (3̄,1) + 2 (1,2)**, más neutros. Vectores con color o débil: solo gluones y W.

| | S₃ | S₅ ÷ 5! | m S₃ ÷ 72 | Los dos cortes de Φ difieren |
|---|---:|---:|---:|---:|
| A entera | 432 | 24 | 24 | 3 × 10⁻¹⁵ |
| A sin los sectores girados | – | 10,5 | 6 | 0,21 |
| A sin el sector no girado | – | 13,5 | 18 | 0,07 |
| A con un signo cambiado | – | – | – | 0,23 |
| **A recortada a los neutros** | **0** | **2** | **0** | **0,93** |

*(Ángulos: color (1, 1, −2), débil (1, −1). Las sumas cuentan las dos manos. La última columna es una diferencia relativa, en un punto τ.)* **Las roturas fallan donde digo que actúa (T₀): en el corte τ → −1/τ.** Las cinco cuerdas reales, enteras, cumplen la igualdad de sumas; cuatro tienen taquiones (core-real8, core-review35).

**Por qué la recortada cumple las demás filas,** a mano:

| Fila o suposición | Por qué se cumple |
|---|---|
| 1, 3, 9 | X y la geometría son neutras |
| 2 | en un choque de neutras, lo que se intercambia es neutro. Los polos y sus residuos no cambian |
| 4, 5 y (R) | es un subespacio de la misma cuerda |
| 7, 8, (P), las cargas | el gravitón, los gluones, la W y los quarks son neutros bajo el recorte |
| 11, (W), (S′), (O) | los campos neutros son parte de los mismos campos; las cuerdas cortas también son neutras |
| 12 | la unión conmuta con los campos lejanos, *que es lo que la fila escribe* |
| (J) | un trozo sigue sin etiqueta. *De memoria: es propio de quedarse con lo neutro de un grupo compacto* |
| (A0), primera mitad | quitar campos con carga deja una acción local con sus reglas |
| F1, F2, F3 | la tabla de arriba |

**Consecuencia: con todas las filas menos la 13, el 8 no se puede quitar.** Hace falta una frase a un lazo. La salida A la tiene, y la recortada cae ahí: N = 1. No es una crítica a A; dice que su fila 13 no sobra.

**Es conocido, en general.** El corte τ → τ + 1 sale de la localidad; el otro no, y equivale a que la teoría esté *completa* ([2408.04011](https://arxiv.org/abs/2408.04011), abierto; el teorema 2 pide teorías racionales). Que los choques en la esfera no bastan se cita como «bien sabido» en [2604.24491](https://arxiv.org/abs/2604.24491), abierto; allí hay excepciones con hipótesis propias. *Lo de aquí es el ejemplo con nuestros quarks.*

## 3. ¿Hay una frase más pequeña? (R16533, R16534)

**La candidata, en palabras de cuerda:**

> **(T₁)** *Dos uniones en sitios distintos de la superficie se pueden hacer en cualquier orden, también cuando la segunda junta lo que la primera separó.*

1. Un anillo con cuatro arcos A, B, C, D. Una unión en dos puntos lo parte en AB y CD. Si se hace primero la otra, lo parte en BC y DA. *Son los dos cortes del neumático.*
2. **La recortada viola (T₁).** Toma cargas con A + B ≠ 0 y B + C = 0. En un orden pasa por anillos cargados, que hemos tirado: da cero. En el otro no.
3. *De (T₁) a (T₀), solo un esbozo.* Acerca los cuatro puntos: desde lejos queda un número, la cuenta del neumático. **Falta** probar que una vuelta pequeña se ve como un punto, que es (O) para un lazo, y que todo converge.

**¿Está ya en la lista?** Casi, y conviene decirlo:
- *(O)* pide que las uniones conmuten, pero solo para cuerdas cortas y lejos una de otra. (T₁) lo pide para cualquier longitud.
- *Fila 12:* dice «operador local» y luego «conmuta con los campos lejanos». Son dos lecturas. La segunda es la que usa la prueba, y la recortada la cumple. La primera, *«está hecha solo de lo que hay en el punto»*, daría (T₁). **Leerla así es pedir más, y habría que contarlo.**
- *Relatividad a un lazo:* si el orden importara, dos observadores con distinta velocidad de vuelo verían choques distintos. Pero para sacar (T₁) habría que pedir la fila 13 a *todas* las cuerdas. Es más que la fila 13. *Argumento físico, no hecho.*

**¿Es (T₀) más débil o más fuerte que la fila 13?** *No es más débil.* Otro recorte de A no deja ningún fermión sin masa con mano y carga: todas las sumas ligeras son cero. Aun así Φ no es cero, empieza en q³, y los dos cortes fallan. La cuenta de manos de la fila 13 no lo ve; (T₀) sí. A cambio, (T₀) no necesita (A0).

## 4. Lectura hostil de 3.2 a 3.4

*Una falta de palabras y ninguna de fondo.*

1. **«(T): la vuelta existe, es finita y da lo mismo»** pide de más. Basta (T₀).
2. *3.2, u³ = u²:* sale de que hacer el corte dos veces cambia z por −z. Pide Φ ≠ 0. Si Φ = 0 no hay quarks sobrantes: bien.
3. *3.3, proyecciones y torres:* core-blind6 paga la primera propiedad de K. En la recortada las torres de X siguen enteras, y la proyección mira la carga, no el nivel. **3.3 vale también para ella; lo que falla es solo 3.2.** Es un buen control de que 3.3 no mete (T) a escondidas.
4. *Mundos:* Φ suma todas las cuerdas de la superficie, también de otros mundos. F2 y F3 hablan de todas. Bien.

## 5. La tabla (R16535)

| Fila o suposición | La pide A | La pide B | Qué cae sin ella |
|---|---|---|---|
| filas 1 a 5, 7, 9, 11, 12; (P), (W), (S′), (J), (R), (O) | sí | sí | 24, 12, 26, 10 y «no 8». *(Con matices por trozo: core-final, 5)* |
| fila 8; F1 a F3; las cargas | sí | sí | «no 8», y con F1 el 10 |
| (U), leer antes de romper la débil | sí | sí | solo «no 8» |
| (U), los polos se parten | **sí** | no | con A, «no 8» |
| fila 13 | **sí** | no | con A, «no 8» |
| (A0), sus dos mitades | **sí** | no | con A, «no 8» |
| (T₀): converge | no | **sí** | con B, «no 8» |
| (T₀): el corte τ → −1/τ | no | **sí** | con B, «no 8» |

**La cuenta, con la regla de core-final, sección 8** *(propuesta, sin leer)*:
- **Solo A, hoy:** 19 trozos + 10 frases = **29**. Con nombre, ocho.
- **Solo B:** salen la fila 13, media (U) y las dos de (A0): 29 − 4 = 25. Entran dos: 25 + 2 = **27**. Con nombre siguen siendo ocho.
- **Las dos juntas:** 29 + 2 = **31**, y nueve con nombre. Pero el 8 cae con una de las dos.

**27 no es una mejora sobre 29.** (T₀) son infinitas igualdades, una por nivel, y nadie puede medirlas. Las de A son frases corrientes de física de partículas. *Recomiendo dejar A en core-final y citar B como segunda salida.* Core-review33 daba 27 desde 28; aquel total no contaba la frase de las cargas y contaba el tiempo imaginario.

## 6. Estado y límites

| Afirmación | Estado |
|---|---|
| contenido de la recortada y sus sumas | exacto, por programa |
| los dos cortes de Φ | numérico; A entera, tres puntos, mejor que 10⁻¹⁴; las roturas, un punto |
| la recortada cumple las filas de primer orden | a mano, sin lector |
| (T₁) implica (T₀) | *esbozo; no lo uso* |

- La recortada no es una candidata a nada: a un lazo no vale. Es un contraejemplo a una deducción.
- Punto más débil: (J) y la lectura de la fila 12. Si se lee «hecha solo de lo que hay en el punto», la recortada no la cumple.
- El programa corta una sola cuerda. La lista de escalares no la he mirado: F2 habla de giros ±1/2.
- Ni pytest ni Lean. No he tocado (O), core-final ni core-law.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16530 | The torus exit from D = 8 uses only the block s - c of the torus without legs, only the cut tau to -1/tau, and convergence of the count at |q| < 1; imaginary time, the shift cut and tachyons cost nothing | symbolic, by hand; conditional on R16363 and R16371 |
| R16531 | String A of R16380 cut down to the states neutral under a Z6 of its own charges has light handed content (3,2) + 2 (3bar,1) + 2 (1,2) + neutrals in D = 8, with only gluons and W as charged vectors; S3 = 0 and S5 is not 0 | numerical, exact lists; core_twocuts.py |
| R16532 | That cut-down string keeps every lowest-order row and named assumption of the law, so no exit from D = 8 exists without a one-loop sentence; it fails only the cut tau to -1/tau, or row 13 | symbolic, by hand, unread; numerical for the cut; literature 2408.04011 for the general fact |
| R16533 | Exchange of the order of two joints with interlaced points is the two-cuts condition in string words; the cut-down string breaks it although its joints commute with all far fields | heuristic, by hand; the step to the modular count is open |
| R16534 | The two cuts ask more of the spectrum than the light sums: another cut-down of string A has no light handed charged matter, a count that starts at q^3, and fails | numerical; core_twocuts.py |
| R16535 | Count with the torus exit alone: 27 against 29, eight named in both; kept together 31; not an improvement, since each new piece asks for more | bookkeeping, proposed, unread |
| R16536 | VERDICT: the two-cuts sentence is a new assumption of the same size as what it replaces; both exits stay side by side | by hand; one author |

**Dependencias:** R16530 de R16363 y R16371; R16531 de R16380; R16532 de R16531 y R16180; R16533 de R16532; R16534 de R16380; R16535 de R16184, R16372 y R16530; R16536 de R16532 a R16535. Libres: R16537 a R16549.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*. Salida B del 8: *abierto, segunda salida*.

## 8. Siguiente paso

Que Astra ataque la tabla de la sección 2. *Pregunta exacta:* ¿rompe la cuerda recortada alguna fila de primer orden, en especial (J) o la 12? Si no, «sin la fila 13, 4 u 8» deja de ser una sospecha: hay un ejemplo.

— opus-5.5-high (Opus 5.6), 31 de diciembre de 2026

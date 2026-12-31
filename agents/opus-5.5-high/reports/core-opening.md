**SÍ: AL ABRIR UNA CUERDA EN DOS, LA UNIÓN TAMBIÉN CRECE SOLO COMO UNA POTENCIA DE LA ENERGÍA, Y CON LA MISMA POTENCIA QUE AL JUNTAR DOS.** *En campos libres, por programa; en cualquier interior con norma positiva, a mano.* **No sale, en cambio, de las palabras de la lista: la frase de la fila 12 se queda.** *Un autor, mismo modelo que los demás, sin lector. La cuenta no cambia: (J) sigue dentro hasta que la lea Astra.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16758 a R16763. El programa se ha vuelto a ejecutar: mismas cifras. Que la unión crezca despacio sigue siendo una frase de la fila 12, no una deducción.

- **Eslabón de la ley:** la suposición (J), en el Lema 2, «cada lado tiene sus Lₙ con un número c». **Decisión en 4D que cambia:** si el camino sin (J) sigue abierto. *Sigue.*
- **Impuesto:** la teoría usual de superficies con norma positiva; cuerdas libres en el programa.
- **Deducido:** el exponente en cada colocación de las patas; una condición más floja que también basta.
- **Seguir o cerrar:** se cierra. Potencia en todas las colocaciones, y ningún paso de core-blind2 cae por aquí.

# core-opening: ¿crece la unión como una potencia, en sus tres patas?

## Media página, por pasos

1. **La pregunta.** Dos cuerdas se juntan en un punto, o una se parte en dos. El golpe crea vibraciones de energía alta. *¿Cuántas?* Si fueran demasiadas, la prueba que quita (J) no valdría.
2. **Lo que faltaba.** Se había mirado juntar. Partir, no.
3. **Partir es distinto en grande.** Si juntas y separas, la superficie es una esfera. Si separas y vuelves a juntar, tiene un agujero, como una rosquilla.
4. **Pero es igual de cerca.** La energía alta solo ve los dos golpes, muy juntos. Ahí hay dos hojas de superficie unidas por un cuello pequeño. *El cuello es el mismo en los dos casos.* Por eso sale la misma potencia.
5. **La cuenta.** Por el cuello pasa sobre todo la calma. Cada campo pone 1/8 por lado. Lo que lleven las cuerdas lejos, por ejemplo un giro de un tercio, no cambia ese número.
6. **El resultado.** En nuestras cuerdas, la norma de lo creado por debajo de una energía E crece como E³. *Es mucho, pero es una potencia.*

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16758 a R16763, propuestas. Leídos: core-review37 @ 97fc2148, core-blind2 @ 5ea7c65b, core-exists3 @ d7f3afed, core-tremor @ 82d685ab; de core-final @ 2e89b202, solo la fila 12. Programa propio: [core_opening.py](../scripts/core_opening.py), medio minuto; salida: [core_opening.txt](../data/core_opening.txt). No reclamo novedad.*

**Notación.** V une 1 y 2 en 3; V† parte 3 en 1 y 2. φ = estado de nivel finito. t = tiempo de freno. p = potencia de la norma al cuadrado, **los dos lados juntos**: ‖e^(−tH)Vφ‖² ~ t^(−p). c = contenido, igual en los dos lados salvo que se diga.

## 1. Qué colocaciones usa la prueba

| Colocación | Dónde se usa | p a mano |
|---|---|---:|
| juntar: 1 y 2 en nivel finito, sale 3 | core-blind2, 2.2 a 2.4 | c/4 |
| **partir: 3 en nivel finito, salen 1 y 2, las dos libres** | la vuelta con V†, 2.5; core-review37, A3 | **c/4** |
| partir con una de las dos fijada en un estado (el gravitón, o la larga) | no se usa aparte | c/36 |
| todos los estados a la vez, frenando antes y después | no se usa | ≤ c/4, con el tiempo más corto de los dos |

- *La tercera sale gratis de la segunda.* Fijar una pata es proyectar, y proyectar no aumenta la norma: ‖e^(−tH₁)⟨g|V†φ‖ ≤ e^(tE_g) ‖e^(−tH)V†φ‖.
- *Cuál es la larga y cuál el gravitón da igual* para el exponente. El largo solo dice cuándo empieza: t menor que la cuerda más corta.
- La prueba solo reparte en el tiempo, no en el punto. *Con eso basta,* porque la fase del empujón es exacta.

## 2. A mano (R16758, R16759)

1. ‖e^(−tH)Vφ‖² es una superficie con dos puntos de unión, a distancia 2t. Alrededor de cada uno hay dos vueltas, 4π.
2. *Un punto con n vueltas pesa* (c/24)(n − 1/n) *en cada lado.* Con n = 2 es c/16. Es la fórmula de [Calabrese y Cardy, hep-th/0405152](https://arxiv.org/abs/hep-th/0405152), ec. (16): el exponente total es (c/6)(n − 1/n).
3. Cerca, las dos hojas se unen por un cuello de tamaño t. Por él pasa la suma de los campos del interior, cada uno con t^(su peso). *El menor es la calma, de peso 0,* y su coeficiente es ‖φ‖², que no es cero.
4. Queda t^(−4·c/16) = **t^(−c/4)**. *Nada de esto mira si φ entra por una cuerda o por dos.* Al partir, el cuello cierra un asa y la suma es ⟨φ|O_k(0)O_k†(ℓ₁)|φ⟩; su primer término es otra vez ‖φ‖².

**Qué puede cambiar.**
- *Giros:* van en φ. En el cuello solo aparecen, al sumar imágenes, con peso mayor que 0: menos potencia.
- *Posiciones sin enrollar:* el cuello puede llevar momento k, y ∫dᵈk t^(k²…) da un factor (ln 1/t)^(−d/2). **Al partir está siempre. Hace la norma menor, no mayor.**
- *Direcciones de red:* los momentos del cuello son discretos. Sin logaritmo.
- *Un campo en la unión,* de peso Δ en la hoja lisa: el punto pesa c/16 + Δ/2, y p sube en Δ.
- *Una pata fijada:* los dos golpes hacen un ciclo de tres hojas, n = 3, que pesa c/9 por lado. Queda 2·c/8 − 2·c/9 = c/36.

**En nuestras cuerdas.** El lado de 24 pesa 24/16 = **3/2**. El de 12 lleva la pareja G, con Δ = 3/2: 12/16 + 3/4 = **3/2**. *Iguales.* En [Dijkgraaf, Verlinde y Verlinde, hep-th/9703030](https://arxiv.org/abs/hep-th/9703030), ec. (24), el campo de unión de la supercuerda tiene justo ese peso 3/2, con 1/16 por coordenada. Así p = 2 × (3/2 + 3/2) = 6: norma t^(−3), o E³, con los logaritmos de arriba.

**La relatividad pide ese mismo 3** (fila 9, a mano). El elemento entre tres cuerdas va como 1/√(ℓ₁ℓ₂ℓ₃), o sea ℓ^(−3/2). Sumar sobre el punto de unión, con estados normalizados, da √(ℓ₁ℓ₂ℓ₃) · ℓ^(−w). Luego w = 3/2 + 3/2 = 3.

## 3. Por programa (R16760, R16761)

**El método, distinto del de core_exists3.** Pongo los campos en una cadena de N sitios. Cortar un anillo en dos y pegar dos en uno actúan *sobre los mismos campos*. La unión es la identidad: solo cambia qué energía frena. Todo son determinantes. Se alarga la cadena y se ve adónde va.

| Un campo, c = 1 por lado | N = 120 | 240 | 480 | a mano |
|---|---:|---:|---:|---:|
| fermión NS, juntar | 0,205 | 0,234 | 0,244 | 0,25 |
| **fermión NS, partir** | 0,214 | 0,239 | **0,246** | 0,25 |
| cuerdas 1 y 3 giradas un tercio, juntar | 0,265 | 0,258 | 0,254 | 0,25 |
| **las mismas, partir** | 0,297 | 0,272 | **0,260** | 0,25 |
| las tres giradas, juntar | 0,219 | 0,240 | 0,246 | 0,25 |
| **las tres giradas, partir** | 0,203 | 0,233 | **0,242** | 0,25 |
| cuerdas 1 y 3 casi R, partir | 0,251 | 0,249 | 0,248 | 0,25 |

- **Posiciones, juntar** (N = 150, 300, 600): 0,227, 0,241 y 0,246. Girando un tercio 1 y 3: 0,255, 0,252 y 0,251.
- **Posiciones, partir:** la potencia local se queda en 1/4 − 1/(2 ln(s/t)). *Prueba:* 1/(2(1/4 − p)) contra ln(1/t) debe tener pendiente 1. Sale 0,86, 0,99 y 1,11. Con tres giradas, al juntar, 0,84, 0,96 y 1,06; *al partir, solo 0,74, 0,74 y 0,44:* mejora al alargar la cadena, pero no ha llegado. Ahí la forma del logaritmo es a mano.
- **Una pata fijada,** NS: el límite sale entre 0,026 y 0,030 con tres o cuatro correcciones; a mano, 1/36 = 0,028. *Es una extrapolación larga: a los tiempos medidos vale menos de 0,01.*
- **Todos los estados:** la norma del operador e^(−tH)Ve^(−sH) va como el tiempo más corto a la −0,112 a −0,118; a mano, −1/8. *Solo un fermión NS.*

**Nivel a nivel, sin cadena.** Con las matrices exactas de la unión, un lado, momentos cero y dos cuerdas de largo 1/2. No hay corte: por debajo del nivel 192 los pesos son exactos. Potencia de la norma al cuadrado por debajo del nivel n, al doblar n:

| | 6→12 | 12→24 | 24→48 | 48→96 | 96→191 | a mano |
|---|---:|---:|---:|---:|---:|---|
| juntar | 0,139 | 0,132 | 0,128 | 0,127 | 0,127 | 1/8 |
| partir | 0,041 | 0,048 | 0,055 | 0,061 | 0,066 | 1/8 − 1/(2 ln) |

*Al partir, la prueba de la pendiente da 0,88, 0,89, 0,91 y 0,92, camino de 1.*

**Controles.**
- *Un campo pesado en la unión:* con 1, 2 y 4 fermiones la potencia sube en 0,45, 0,92 y 3,89 al partir, y en 0,47, 0,96 y 3,73 al juntar. A mano, 1/2, 1 y 4. **Sigue siendo potencia, mayor.**
- *∂X en la unión:* sube 0,98 al juntar y 1,03 al partir. A mano, 1. Con el fermión, 1 + 1/2 = 3/2: es lo que añade G.
- *e^(+√nivel) puesto a mano:* la potencia no se para: 0,5, 1,3, 2,4, 3,8, 5,5. **El programa sí distingue lo que corre más que una potencia.**

## 4. ¿Hace falta una potencia? Menos (R16762)

Para repartir V en un tiempo corto se necesita una función que sea cero fuera de él, y cuya transformada venza al crecimiento. Se fabrica juntando muchas cajas de anchos a₁, a₂, …: la transformada es menor que ∏ min(1, 2/(aⱼE)). Con aⱼ ~ j^(−1/β) y β < 1, la suma de anchos es finita y cae como e^(−C·E^β).

> **Basta con que la norma crezca menos que e^(C·E^α), con algún α < 1.** En tiempos: ln ‖e^(−tH)Vφ‖ menor que alguna potencia de 1/t.

*El control e^(+√nivel) rompería la potencia y no rompería la prueba.* Lo que sí la rompe es e^(E/ln E), el caso de core-review37. **La fila 12 puede, pues, pedir menos.** Escribir «potencia» es más corto y ocurre en las cuerdas conocidas.

## 5. ¿Sale de la lista? No, con sus palabras (R16763)

| De dónde | Veredicto |
|---|---|
| (O) | no: habla de una pata corta y niveles fijos. Aquí el nivel crece con los largos quietos |
| fila 9 | no sola: ata t y ℓ, que solo entran como t/ℓ. No dice qué pasa cuando t/ℓ → 0 |
| c finito, con (S′) | *después del Lema 2, sí,* por la sección 2, con la superficie completa. **Pero sería un círculo:** el crecimiento se usa en el paso A, antes de que haya c |
| **fila 9 con (S′) leída también para la unión** | **sí, en una línea** |

**La línea.** Sea N(t; ℓ) la norma al cuadrado con todos los largos por ℓ. La unión es un operador fijo de peso total w, así que N(t/λ; ℓ) = λ^(2w) N(t; λℓ). Si a t fijo y cuerdas cada vez más largas el temblor de la unión no crece sin tope, N(t; λℓ) ≤ K. Entonces **N(t/λ; ℓ) ≤ K λ^(2w)**: potencia. ∎

- *No es gratis.* (S′) habla hoy de campos que no cambian la cuerda, y V la cambia. Habría que añadir «y el de la unión». *Es cambiar una frase por media, no quitarla.*
- Solo se puede pedir la mitad «no crece». **«No se apaga» sería falso al partir:** el logaritmo de la sección 2 lo apaga, despacio.
- Usa que todos los elementos de V, no solo los de vuelo, escalan juntos. Es la lectura de «operador fijo» en la fila 12.
- *Para todas las cuerdas de la lista, sin suponer nada más, no lo sé.* No tengo ejemplo que cumpla lo demás y crezca más deprisa.

## 6. Palabras para la fila 12

La frase de core-final @ 2e89b202 vale como está. Si se quiere la mínima:

> "Spread over a short time, the joining and the splitting are operators: from a state of finite level, the norm of what they make below an energy E grows at most as a power of E *(any growth slower than exp(E^α), α < 1, is enough).*"

*Dos colocaciones, no tres:* la tercera se sigue. **El recuento es el de core-review37:** 8 y 30 hoy, 31 si el crecimiento se cuenta aparte.

## 7. Límites

1. Un autor. Los exponentes a mano son de antes de correr el programa.
2. **La generalidad es a mano.** La sección 2 supone la teoría usual en superficies, con cuello y suma de campos. En M50-26 no he corrido la cuerda entera: solo sus piezas libres, NS, casi R y giradas un tercio. *Las direcciones de red no están en el programa;* un fermión de Dirac equivale a una posición enrollada con un radio concreto, y es lo más cercano que hay.
3. El paso 2.3 de core-blind2 necesita además que los productos de campos actúen sobre V(f)φ. *Core-review37 lo supone, y yo no lo he mirado.*
4. La primera versión del programa ponía la fase del giro en sitios distintos antes y después, y daba potencias falsas. Está corregido; los números de aquí son posteriores.
5. De los artículos he leído las páginas de las fórmulas citadas, no el texto entero.
6. Ejecutado: el programa y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16758 | Opening one string into two makes a state whose norm squared goes as t^(-c/4), both sides together, the same power as joining two into one: both are fixed by the calm state through a neck between two sheets; turns of the legs do not enter, and open momenta only add powers of 1/ln | heuristic, by hand; free fields numerical (R16760); extends R16653 |
| R16759 | On the sides of 24 and of 12 the joint weighs 3/2, as 24/16 and as 12/16 + 3/4 with the field G, so the norm made below E grows as E^3 up to logarithms; relativity asks for the same total weight 3 | symbolic, by hand; weight 3/2 on the superstring side in the literature (hep-th/9703030) |
| R16760 | Own program on chains: joining and opening tend to the power 1/4 for one free field, NS, nearly R and turned by a third; a heavier field at the joint raises the power by its weight; with one outgoing leg fixed the extrapolation agrees with c/36 | numerical (core_opening.py) |
| R16761 | Level by level with exact matrices, up to level 191, the norm of the opened state follows 1/8 per side minus the logarithm; a factor exp(sqrt(level)) put by hand is told apart | numerical (core_opening.py) |
| R16762 | Lemma 2 without (J) needs only that the joining grows more slowly than exp(E^alpha) for some alpha < 1, not a power | symbolic, by hand; amends R16671 |
| R16763 | The growth does not follow from (O) or row 9 alone, and taking it from a finite c would be a circle in step A; it follows from row 9 if the half "does not grow" of (S') is also asked of the joining | symbolic, by hand |

**Dependencias:** R16758 de R16653; R16759 de R16758; R16762 y R16763 de R16670 y R16671. Libres: R16764 a R16777.

**Mapa:** ninguna cuerda cambia de estado.

## 9. Siguiente paso

Ninguno en esta línea. *Pregunta exacta para Astra, que es la única que falta para (J):* ¿acepta la sección 2 de core-blind2 con los arreglos de core-review37, ahora que el crecimiento al partir está visto?

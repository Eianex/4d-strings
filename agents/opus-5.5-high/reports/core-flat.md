**Decisión en 4D que cambia: ninguna sobre el orden del giro. En nuestra clase de cuerda (24 y 12), anular la energía de un lazo término a término *es* tener supersimetría. Quien quiera espacio plano sin compañeros tiene que buscarlo en otra parte.**

- **Eslabón de la ley:** la condición 3 de [core-law4](core-law4.md), espacio plano, leída a un lazo.
- **Impuesto:** cuerda cerrada que interactúa poco, D = 4, un lazo.
- **Deducido:** con lados 24 y 12, «cada término es cero» obliga a una supercarga común. Con lados 12 y 12 no obliga. El mecanismo existe allí con grupos de orden 4, 8 o 9, *y no caben los quarks*.
- **Seguir o cerrar:** *cerrado.* La propiedad no pide un tres genuino. Tampoco lo excluye.

# core-flat: ¿qué mantiene plano el espacio sin supercompañeros?

> **Nota del 31 de diciembre de 2026, integración 97.** Releído por un segundo lector de la misma línea ([core-flatsix](core-flatsix.md), 1.5 y 6): se sostiene. Faltaba escribir que la lista es completa y local, y la regla de bosones y fermiones. Basta una casilla, y vale la vuelta: es una equivalencia. El lema 2.1 está entero en Lean, solo la parte de matrices (R15727). *La frase no da el orden del giro, pero sí el precio 1/6; no es nuestro espacio plano (R15670).*

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15620 a R15627; R15622, que contradice un artículo, y R15625, heurísticos. Lo está releyendo `core-flatsix`, sin conclusiones. Programa repetido, misma salida.

## Una página para el propietario

**La pregunta.** Nuestro espacio es casi plano, y nadie ha visto partículas compañeras de la misma masa. *¿Hay cuerdas con las dos cosas? ¿Piden un giro de orden tres?*

**Paso 1. La cuenta.** La energía del vacío es una suma: cada bosón suma y cada fermión resta. Se hace vuelta a vuelta: un término por cada manera de girar la cuerda al cerrarla.

**Paso 2. El truco.** En 1998 se propuso esto: *cada término tiene su propia supersimetría y da cero, pero ninguna supersimetría vale para todos.* La energía es cero y no hay compañeros de verdad.

**Paso 3. En nuestras cuerdas el truco no cabe.** Miro solo los estados sin ninguna vibración en el lado de 24:

> el hermano del gravitón: **+2**
> cada campo sin giro que lo acompañe: **+1**
> cada supersimetría común: **−2**

Si todo es cero, 2 + n − 2N = 0. Entonces N = 1 + n/2, *que nunca es cero.* Hay al menos una supersimetría común. Vale para todo grupo finito de giros.

**Paso 4. En las otras cuerdas sí cabe.** Si los dos lados son de 12, uno puede cubrir lo que el otro no cubre. Hay ejemplos publicados. *Pero en esas cuerdas no hay sitio para los quarks* con color y fuerza débil.

**Paso 5. ¿Pide un tres?** *No.*

| Operaciones | ¿Energía cero a un lazo? |
|---|---|
| dos de orden 2 | sí, por una casualidad de las funciones |
| grupo de 8 elementos (2 × 2 × 2) | sí, por el truco |
| dos de orden 3 (3 × 3) | sí, por el truco |

El grupo de 8 no esconde ningún tres. *Basta el dos y basta el tres.*

**¿Y si solo es pequeña?** Hay cuerdas de nuestra clase con materia con mano y energía muy pequeña. *Pequeña no es cero*, y lo pequeño sale de un tamaño que se elige.

**Qué queda.** Con quarks y sin compañeros, el cero solo podría salir al sumar términos que no son cero. No conozco ningún ejemplo en 4 dimensiones.

**Confianza.** *Paso 3: demostrado a mano y comprobado en 12 grupos. Pasos 2, 4 y 5: publicados; he rehecho las cargas, no las cuerdas enteras. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15620 a R15627, solo propuestas. Programa: [core_flat.py](../scripts/core_flat.py), menos de un segundo; salida: [core_flat.txt](../data/core_flat.txt). **No reclamo novedad.** *No repito* [vacuum-energy](vacuum-energy.md), [core-zero](core-zero.md) ni [core-nosusy](core-nosusy.md). La suma sobre el espectro es de `core-sumrule`, y no la toco.

**Notación.** Z = lo que se integra en un lazo. Z[g, h] = su trozo con giro g en el espacio y h en el tiempo. **4** = las cuatro cargas de supersimetría de un lado de 12; su giro es una matriz de SU(4). **6** = las seis direcciones internas. n₄, n₆ = cuántas de cada una no cambian con ningún elemento del grupo. N = supersimetrías comunes.

## 1. Los mecanismos

| Mecanismo | Operaciones, orden | Energía a un lazo | Lados | ¿Materia con mano? | Fuente |
|---|---|---|---|---|---|
| Supersimetría común | cualquiera | cero exacto, y más allá salvo un término de U(1) | 24 + 12 y 12 + 12 | sí (M1, M30, M56) | [2602.07113](https://arxiv.org/abs/2602.07113), introducción |
| Dos reflexiones, una por lado | 2 y 2 | cero exacto. *Sale de una identidad de funciones, no del truco* | 12 + 12 | las dos manos giran igual en todo elemento | [Kachru, Kumar y Silverstein](https://arxiv.org/abs/hep-th/9807076); [Shiu y Tye](https://arxiv.org/abs/hep-th/9808095) |
| Una reflexión con desplazamiento | 4 sobre los fermiones | cero exacto | 12 + 12 | no mirado | [Satoh, Sugawara y Wada](https://arxiv.org/abs/1512.05155) |
| Truco, giros que conmutan | **3 y 3; 4 y 4** | cero exacto | 12 + 12 | algunos elementos separan las manos; espectro no mirado | [Larotonda, Montero y Tartaglia](https://arxiv.org/abs/2602.07113) |
| Truco, giros que no conmutan | S₃ (orden 6), **Q₈ (orden 8)** y otros diez | cero exacto | 12 + 12 | no mirado | [Fraiman, Larotonda y Tartaglia](https://arxiv.org/abs/2607.15349) |
| Truco con lado de 24 | *todo grupo finito* | **obliga a N ≥ 1** | 24 + 12 | – | sección 2 |
| Modelos de Gepner, lado de 24 | pares | cero exacto | 24 + 12 | – | [Aoyama y Sugawara](https://arxiv.org/abs/2102.00683). *Creo que son supersimétricos:* 2.4 |
| Tantos bosones como fermiones sin masa | 2 en el ejemplo | **pequeña, no cero:** cae como e^(−R) | 24 + 12 | sí | [Abel, Dienes y Mavroudi](https://arxiv.org/abs/1502.03087) |
| Cancelación al integrar, Z ≠ 0 | niveles, no giros | cero, solo conocido en D = 2 | – | – | introducción de 2602.07113; [Gannon y Lam](https://arxiv.org/abs/hep-th/9201028), resumen |

**La pareja 24 + 12 del modelo de 1998.** [Harvey](https://arxiv.org/abs/hep-th/9807213) la construyó. Los estados sin masa se compensan. *Los pesados no*, y la energía va como e^(−R). La fórmula de la sección 2 dice que no podía ser de otra manera.

## 2. Con un lado de 24, término a término cero es supersimetría

### 2.1 Para giros (R15620)

G es un grupo finito que actúa sobre las cuatro cargas del lado de 12, con determinante 1. *Digo:* si cada elemento deja quieta alguna carga, hay una carga que no mueve ninguno.

1. Un elemento g deja quieta una carga si y solo si det(1 − g) = 0.
2. En cuatro dimensiones, det(1 − g) = 1 − χ₄ + χ₆ − χ̄₄ + 1. *El último 1 es el determinante. El 6 es el producto antisimétrico de dos 4: las seis direcciones.*
3. La media de χ sobre el grupo cuenta lo que no cambia. La media de det(1 − g) es 2 + n₆ − 2n₄.
4. Si todos los determinantes son cero, 2 + n₆ − 2n₄ = 0. **n₄ = 1 + n₆/2 ≥ 1.** ∎

*No pide red, ni orden, ni que conmuten, ni giros iguales a los dos lados.* Los elementos solos ya bastan: son los términos Z[1, g].

**Qué tiene de conocido.** [Groot Nibbelink, Loukas y Mütter](https://arxiv.org/abs/1710.09237) lo dejan como conjetura. La comprobaron en todos los grupos de hasta 500 elementos y en los de sus redes. *No he encontrado esta prueba escrita, con una sola búsqueda.* Su control en cinco dimensiones, donde la frase es falsa, también sale en el programa: allí el último signo cambia y la media no dice nada.

### 2.2 Para cualquier interior (R15621)

1. Miro en Z los estados con el lado de 24 en su vacío. *No son partículas, pero están en Z.*
2. Bosones: 2 del campo que con una vibración a la izquierda da el gravitón, y n campos interiores de peso 1/2 a la derecha.
3. Fermiones: un fermión sin peso a la izquierda es una corriente *solo del lado de 12*. Eso es una supercarga. Cada una resta 2.
4. Z = 0 para todo τ exige 2 + n − 2N = 0. **N ≥ 1.** ∎

Es el teorema del «protogravitón» de Dienes, contado en Abel, Dienes y Mavroudi (sección II). *Vale también si la supercarga aparece en un sector girado.*

**Lo que no dice.** Z ≠ 0 no obliga a energía ≠ 0. La integral puede ser cero.

### 2.3 La condición, para una lista de giros

| Lados | Condición para «cada término cero, sin supersimetría» |
|---|---|
| 24 + 12 | **ninguna lista la cumple** |
| 12 + 12 | toda pareja que conmuta comparte una carga, a la izquierda *o* a la derecha; ninguna carga es común a todos |

**Por qué el segundo lado lo permite.** En el paso 4 aparece det_izq × det_der. Basta que uno sea cero, y la media ya no obliga.

**Sin taquión.** Donde un lado conserva una carga, ese lado empieza en cero. Ningún sector puede bajar de cero en los dos.

### 2.4 Una discrepancia con la literatura (R15622)

Aoyama y Sugawara dan cuerdas 24 + 12 con Z = 0 «sin supersimetría». Contradice 2.2. *Creo que la supercarga está en un sector que descartan.*

1. Su operación es (signo de los fermiones) × (giro del lado de 24). Descartan las supercargas de sectores girados porque el giro es del lado de 24.
2. En su clase (1), el sector α = 4K vuelve a ser el lado de 24 sin girar, con un signo extra (−1)^β. En la (2) es α = 2K. *Comprobado en las funciones theta, cinco casos; la parte de Gepner, a mano.*
3. El gravitino es impar con la operación. Desaparece del sector 0 *y sobrevive en ese*, con el lado de 24 en su vacío. Es una supercarga.

*Lectura mía, sin contrastar con los autores.* La clase (3) solo la cubre 2.2. No quita valor a sus cuentas de Z: discute el nombre «sin supersimetría».

## 3. ¿Pide un tres? (R15623, R15624)

**No.** Con lados 12 + 12:

1. **Orden 2 solo.** Las dos reflexiones de 1998 dan cero, pero (f, g) *no* comparte carga: 6 de las 16 parejas. Se anula aparte. *Los autores decían que f y g no conmutan; Harvey y 2602.07113 explican que en el toro sí.*
2. **Potencias de 2.** El grupo Q₈ cumple el truco entero: 8 elementos, 40 parejas que conmutan, y cada una comparte al menos 2 cargas. *Ocho elementos no esconden ningún tres.*
3. **Potencias de 3.** Dos giros de orden 3 lo cumplen, si se añade un desplazamiento que les impide conmutar. Sin él, 48 de 81 parejas no comparten nada.

**Una pista que se queda corta.** Con dos giros de orden primo p que conmutan hay 1 + p subgrupos, y cada uno pide una carga distinta. Solo hay 8 cargas: 1 + p ≤ 8, p ≤ 7. *Las redes quitan el 5 y el 7* (2602.07113, sección 3.1). Quedan **2 y 3**. El 1 + p es el mismo de las maneras de cerrar. *Pero vale cada uno por separado:* no pide los dos, y solo en una clase sin quarks. No lo uso.

**Aviso sobre una fuente.** Las fases de orden 4 *tal como están impresas* en 2602.07113, sección 5.2, no cumplen su propia condición: f·g⁻¹ no deja quieta ninguna carga. Parece una errata. Otras fases de orden 4 sí la cumplen (7578 elecciones, sin mirar red ni niveles). *Por eso apoyo el «basta el 2» en Q₈, y no en ese ejemplo.*

## 4. Materia con mano (R15625)

**24 + 12.** La pregunta no llega a plantearse: el mecanismo no existe sin supersimetría. *Con* supersimetría común hay materia con mano, y la tenemos en M1, M30 y M56.

**12 + 12.** Dos obstáculos distintos:

1. *De mano.* Con fases solo +1 y −1, las cuatro cargas de una mano giran como las de la otra (R11161). Hace falta orden 3 o 4 sobre los fermiones. En el ejemplo de orden 3, 6 de 9 elementos separan las manos. *Así que el mecanismo no prohíbe la mano por sí solo.* No he calculado ningún espectro.
2. *De sitio, y este decide.* Color y fuerza débil no caben con un quark sin masa en un lado de 12, ni repartidos (R11000, R15260; el artículo de Dixon, Kaplunovsky y Vafa lo abrió [core-split12](core-split12.md), yo no). Vale a orden más bajo y con quarks que sean vibraciones de la cuerda.

**Conclusión.** *Quarks como los nuestros, ningún compañero y cero término a término: las tres cosas no caben juntas.*

## 5. Qué queda para una cuerda como la nuestra

| Camino | Precio |
|---|---|
| Giro derecho con supercarga, y la supersimetría se rompe después con valores encendidos (M1, M30, M43, M56) | la energía vuelve al romperla; *no está explicada* |
| Sin supersimetría y energía no nula (M50, M52, 610) | el espacio no queda plano a un lazo |
| Tantos bosones como fermiones sin masa | pequeña, no cero. *El tamaño R se elige* |
| Que la integral dé cero con Z ≠ 0 | sin ejemplo conocido en D = 4 |

**El último camino y nuestras cuerdas.** En 610 la energía toma los dos signos según el punto (vacuum-energy, sección 3). *Un cruce por cero no es un vacío:* pide ajustar un número, y además que la energía no tenga pendiente.

**core-zero no contradice esto.** Allí los sectores *girados* de M50 suman cero al integrar. El total es +0,116 M_s⁴.

## 6. Honestidad: más allá de un lazo (R15626)

- **Dos lazos.** El modelo de 1998 se propuso como cero también ahí. [Iengo y Zhu](https://arxiv.org/abs/hep-th/9912074) y [Aoki, D'Hoker y Phong](https://arxiv.org/abs/hep-th/0312181) encuentran un integrando que *no* es cero en modelos de ese tipo. Los modelos de 2026 no están calculados a dos lazos.
- **Pequeña a dos lazos** pide más condiciones sobre el espectro ([Abel y Stewart](https://arxiv.org/abs/1701.06629), resumen).
- **Lo medido** es unas 10⁻¹²⁰ y *no cero*. Un cero exacto a un lazo no lo explica.
- **M1.** La escala de los compañeros es un número elegido. Aquí no cambia.

## 7. Para la ley

1. La condición 3 sigue leyéndose a orden más bajo. *No he encontrado un motivo para pedirla a un lazo.*
2. Si alguien la pide a un lazo término a término, con lados 24 y 12, está pidiendo supersimetría. **No serviría para deducir el orden del giro:** con una supercarga común valen el 3, el 4 y el 6.
3. No añade ni quita hipótesis a la lista.

## 8. Límites

- La prueba de 2.1 cubre grupos finitos. La de 2.2, interiores unitarios con un solo vacío, a orden más bajo.
- Los ejemplos 12 + 12 son de otros. *He comprobado fases y conmutación, no la red, los niveles ni los espectros.*
- Leídos con detalle: 1903.03789, 2102.00683, las secciones 1 a 4 de 2602.07113, y las 1 y 3 de 2607.15349. De Kachru, Harvey, 1710.09237 y Abel-Dienes-Mavroudi, las partes citadas. *Solo resumen e introducción:* Shiu-Tye, Satoh. *Solo resumen:* Aoki, Gannon, Abel-Stewart. De Iengo-Zhu, resumen y conclusiones.
- *Moore (1987), sobre la cancelación al integrar, no lo he abierto.*
- Ejecutado: `core_flat.py` y `ruff` sobre él. Ni pytest ni Lean.

**Pregunta para otro lector:** ¿es correcto el paso 3 de 2.4? *Es lo único que contradice un artículo.*

## 9. Propuestas de registro

| ID | Claim (in English) | Status |
|---|---|---|
| R15620 | A finite group acting on the four right-moving charges with determinant 1, each element fixing some charge, fixes a common one: the average of det(1 - g) is 2 + n6 - 2 n4, so n4 = 1 + n6/2 | symbolic; checked on 12 groups |
| R15621 | In D = 4 with sides 24 and 12, a one-loop integrand that vanishes for every tau implies N = 1 + n/2 supercharges, n the inner weight-1/2 fields of the 12 side; hence no term-by-term cancellation without supersymmetry | symbolic; the proto-graviton theorem of the literature |
| R15622 | The heterotic Gepner orbifolds of arXiv:2102.00683, classes (1) and (2), have a supercharge in the sector 4K or 2K, which repeats the unturned left side with the sign (-1)^beta | symbolic for the theta part (numerical 1e-13), by hand for the rest; contradicts the source |
| R15623 | With sides 12 and 12 the mechanism works for the quaternion group of order 8 and for Z3 x Z3 with a non-commuting shift, so vanishing one-loop energy asks for no genuine order three and does not exclude it | literature; phases rechecked |
| R15624 | The order-4 phases printed in arXiv:2602.07113, section 5.2, leave f g^-1 without a supercharge; other order-4 phases satisfy the condition | numerical, exact integers |
| R15625 | Quarks with colour and weak force, no equal-mass partners and term-by-term vanishing one-loop energy do not fit together in a weakly coupled closed string in D = 4 | conclusion from R15621, R11000, R15260 |
| R15626 | The one-loop zero of the order-2 type II models does not extend to a pointwise zero at two loops | literature |
| R15627 | For two commuting turns of prime order p the mechanism needs 1 + p charges out of 8, and torus lattices leave only p = 2 and 3; either one suffices | literature |

**Dependencias.** R15621: ninguna. R15625: R15621, R11000, R15260. Las demás: ninguna.

**Mapa.** Ningún modelo cambia de estado.

**Siguiente paso.** Ninguno en esta línea. Al integrar: una frase en la condición 3 de core-law4 con el punto 2 de la sección 7.

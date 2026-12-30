**Decisión en 4D que cambia: el paso 3, 4 = 2 + (8 − 6), se mantiene, y con menos frases puestas a mano. Sobran «una sola operación», «una carga supersimétrica de cada clase» y «lo quieto es espacio». A cambio hay que decir el hecho observado con precisión.**

**La supersimetría interna no se deduce de lo observado.** Tampoco tengo todavía una cuerda sin ella que pase todas las pruebas: hay dos casi-contraejemplos, y a cada uno le falta algo concreto.

**Una cosa dicha antes es falsa a nivel árbol:** que las clases 2, 6, 29 y 30 de la versión A «se quedan solo con nuestras fuerzas» (R11646). Solo pasa si se gasta energía. Sin gastarla les queda al menos una fuerza de más.

> **Nota del 30 de diciembre de 2026, integración 68.** La masa² de M57 ya está calculada (`core-m57`, R11842 a R11851). Es negativa en dos planos, pero la de los tripletes de color lo es más en el mismo punto. Por eso M57 no sirve hoy como contraejemplo, y donde aquí se lee «candidata condicional» vale «en reserva». Y `core-fzero` ha cerrado lo que aquí queda como búsqueda sin éxito (R11831): en M50 con cuatro débiles juntas **no existe** un punto con D = 0 y F = 0 y menos de 19 fuerzas, a nivel árbol y con interacciones de tres campos (R11862).

> **Nota del 30 de diciembre de 2026, integración 70.** Hay ya una razón para un 3, con supersimetría en el espacio: tres es el único número de planos internos que deja separadas fuerza, materia y antimateria, 8 = 2 + 3 + 3 (R12031, `core-classes`). Es una razón para tres planos, no para el giro de un tercio, que sigue impuesto.

> **Nota del 30 de diciembre de 2026, integración 72.** El apartado 2.2 tiene ya una [revisión independiente de Astra, R8391](https://github.com/Eianex/4d-strings/issues/1118): se sostiene, y con menos. Basta un eje quieto común a cada pareja de operaciones; no hace falta uno común a todas. Y la materia con mano no obliga al primo 3: queda la rama de las dos medias vueltas (R12190).

# core-audit: revisión del tercer paso de la ley

> **Nota del 30 de diciembre de 2026, integración 88.** R11833, afinado en `core-equal3` (R14280 a R14289).

> **Nota del 30 de diciembre de 2026, integración 77.** La frase en tres pasos se lee con sus condiciones: cuerda cerrada, color sin mano neta y nada más con mano que lleve a la vez color y fuerza débil (R12780, R12785).

> **Nota del 30 de diciembre de 2026, integración 75.** R11821 no necesita campos internos libres para D = 4; solo para «seis direcciones giran» (R12520). «Sin restos con mano» se puede pedir solo a lo que lleva color y fuerza débil a la vez (R12522).

> **Nota del 30 de diciembre de 2026, integración 73.** En el §6, «hay electrones» sobra como dato de entrada: el quark es de espín 1/2 y basta. El electrón pasa a ser un resultado (R12281, R12286). Y «el color no tiene mano neta» sí es un dato necesario para quitar D = 8 (R12283).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11820 a R11833, solo propuestas. Rama `opus-5.5-high/core-audit`. Un autor, de la misma línea que lo revisado: **no es una revisión externa**. Programa: [core_audit.py](../scripts/core_audit.py), unos tres minutos. Salidas: [core_audit.txt](../data/core_audit.txt) y [core_audit.json](../data/core_audit.json).

## 1. En una página

**La ley, en tres pasos.** Cada paso añade un hecho y cuenta las direcciones que quedan. Siempre se suman 2: el tiempo y la dirección en que avanza la cuerda.

1. **Hay una cuerda.** Vibra en 24 direcciones. 24 + 2 = **26**.
2. **Hay electrones.** Un lado de la cuerda lleva compañeros con espín, y ese lado solo admite 8. 8 + 2 = **10**.
3. **La materia no es el espejo de la antimateria.** Las 6 direcciones internas tienen que girar. 8 − 6 = 2, y 2 + 2 = **4**.

**De dónde sale el paso 3, otra vez y desde cero.** «Mano» es el sentido en que gira una partícula respecto a su avance.

1. Se cambia una partícula por su antipartícula. Con 4 dimensiones la mano se invierte. Con 6, se queda igual. Con 8, se invierte. Con 10, se queda igual. La regla: cambia una vez por cada dos dimensiones que se añaden.
2. Observamos que un quark de mano izquierda siente la fuerza débil y que ningún **antiquark de mano izquierda** la siente. Con 6 o 10 dimensiones eso es imposible: los dos tienen la misma mano, así que cada carga y su opuesta van juntas.
3. Con un número impar de dimensiones no hay manos, y con 2 pasa como con 6 y 10. Quedan 4 y 8. Con 8, los quarks dejan una inconsistencia cuántica que la cuerda no puede compensar (sección 2.3). **Queda 4.**
4. Con 4 dimensiones, si una sola dirección interna quedara quieta, cada partícula tendría un gemelo de la otra mano con las mismas cargas. No lo vemos. **Luego giran las 6.**

Este camino no dice cuántas operaciones hay, ni pide supersimetría, ni supone que lo quieto sea espacio. Eso último sale.

**El punto más débil está en la frase observada.** Se puede decir de dos formas:

| Forma | Frase | ¿Basta? |
|---|---|---|
| **Fuerte** | el quark izquierdo siente la débil y el *antiquark izquierdo* no | sí |
| Floja | el quark izquierdo siente la débil y el *quark derecho* no | no: hay cuerdas de 10 y de 6 dimensiones que la cumplen (R8382, R8383) |

En nuestro mundo de 4 dimensiones las dos dicen lo mismo. En 6 o 10, no. Aquí es donde la supersimetría sirve de algo: **con ella y solo nuestras fuerzas, también basta la forma floja** (sección 2.4).

**La pregunta nueva.** ¿Obligan tres hechos (materia con mano, solo nuestras fuerzas, un mundo que no se deshace) a que haya supersimetría interna?

| Cuerda sin supersimetría | Tres familias | ¿Taquión? | Solo nuestras 12 fuerzas | Qué le falta |
|---|---|---|---|---|
| Clases 2, 6, 29 y 30, k_Y = 17/3 | sí | no, con toro grande | solo pagando energía | gratis quedan 1 o 2 fuerzas de más |
| **M50 con cuatro débiles juntas** | sí | no, a ningún tamaño del toro | **sí, exactamente 12, con D = 0** | con F = 0 vuelve una fuerza tipo B − L |
| M57 (de `core-triple`), k_Y = 5/3 | sí | no, con toro grande | con 18 campos encendidos | 3 de los 18 piden masa² negativa a un lazo |

**Respuesta.** No hay ningún argumento que obligue, y no hay ningún contraejemplo completo. *Está abierto, y sé qué número lo decide:* la masa² de M57, que calcula `core-m57`.

## 2. El paso 3, atacado

### 2.1 La mano de la antipartícula (*simbólico; comprobado por código*)

El giro de una partícula sin masa vive en D − 2 direcciones, es decir, en (D − 2) ÷ 2 planos. Una mano es una lista de signos ± con producto fijo. La antipartícula cambia todos los signos. Son 1 plano en D = 4, 2 en D = 6, 3 en D = 8 y 4 en D = 10. El producto cambia si el número de planos es impar. **Confirmado** (en D = 2 hay 0 planos y no cambia). En D impar no hay manos.

### 2.2 Un gemelo por cada dirección quieta (*simbólico, a mano*)

Es una versión más corta y más general de R2451 (de Astra) y R10729.

1. A la derecha, cada dirección i lleva un compañero fermiónico ψᵢ. En los fermiones del espacio, ψᵢ tiene un modo de energía cero.
2. Sea i una dirección interna que **ninguna** operación mueve, y sea 1 una dirección del espacio. El producto ψ₁ψᵢ no cuesta energía. Conserva el filtro de la supercuerda, porque son dos fermiones.
3. Ese producto cambia la mano en cuatro dimensiones. No toca el lado izquierdo, así que no cambia ninguna carga.
4. Conmuta con todas las operaciones. Luego lo que sobrevive a los filtros viene en parejas de las dos manos. ∎

**Lo que resiste este argumento:**

- **Varias operaciones, conmuten o no.** Basta que i esté quieta para todas. Lo que hay que pedir es que no haya ninguna dirección quieta *común*. Dos medias vueltas distintas dejan 2 y sirven, aunque cada una deje 4.
- **Una operación izquierda que mueva cargas.** El producto solo actúa a la derecha.
- **Líneas de Wilson.** Una partícula sin masa no tiene momento derecho en i. Las dos gemelas llevan el mismo momento izquierdo y la misma fase.
- **Un signo (−1)^F añadido.** Da la misma fase a las dos.

**Lo que no cubre:** lados derechos en los que las direcciones internas no son campos libres.

### 2.3 Ocho dimensiones, sin supersimetría (*simbólico*)

He rehecho a mano la parte que quita D = 8 en R8220.

1. En D = 8 la inconsistencia es una suma de quintas potencias de las cargas.
2. N dobletes de quark y sus 2N antiquarks, sin exceso de color, dejan justo N × tr C³ × tr W² ÷ 12. C es el color y W la débil.
3. La cuerda tiene un solo campo que compensa, y compensa productos del tipo (k₃ tr C² + k₂ tr W² + …) × algo. Ese algo tendría que contener tr C³. Entonces aparece también k₃ × tr C² × tr C³, que nadie cancela, porque k₃ es positivo y no hay exceso de color. **Luego N = 0.** ∎

Hipótesis: cuerda heterótica débilmente acoplada; el color no distingue manos (observado); si las fuerzas son de nivel mayor que 1, ningún resto con color y tripletes débiles.

### 2.4 Para qué sirve entonces la supersimetría

**Primero, los números posibles.** Pido que un grupo cualquiera de operaciones derechas conserve una carga de cada clase (S y Q).

1. Ese grupo actúa sobre las 8 direcciones como simetrías de los octoniones (`core-two`, sección 3).
2. Lo que deja quieto es una parte cerrada para el producto. Solo puede tener dimensión 1, luego el doble, 2, luego el doble, 4, y luego el doble, 8.
3. Las D son 3, 4, 6 y 10.

R10729 daba 8, 4 y 2 para una sola operación. **Con varias aparece el 1**, por ejemplo con tres medias vueltas que conmutan. Es D = 3, donde no hay manos, así que el hecho observado también lo quita. El resultado no cambia, y «una sola operación» sobra.

**Segundo, la forma floja del hecho.** Con supersimetría y solo nuestras fuerzas sin masa:

| D | Fermiones con carga que hay | ¿Quark izquierdo con débil y derecho sin ella? |
|---|---|---|
| 10 y 8 | solo compañeros de las fuerzas | no hay quarks |
| 6 | materia de una mano; compañeros de las fuerzas, de la otra | no: todos los quarks tienen la misma mano |
| 4 | materia de las dos manos | **sí** |

Los contraejemplos R8382 y R8383 no son supersimétricos. **Hay que poner una de las dos cosas: la forma fuerte del hecho, o la supersimetría.** Las dos a la vez sobran. *Simbólico, a mano; supone que en esas D no queda ninguna fuerza mayor que contenga el color.*

### 2.5 El orden y los espinores

«Un signo no separa materia de antimateria» es cierto si se cuenta la fase **sobre los espinores**. Contando vueltas de las posiciones, es falso:

- Media vuelta en los tres planos tiene orden 2 sobre las posiciones. Sobre los espinores da 3/4 en una mano y 1/4 en la otra. **Las separa.** No conserva ninguna carga.
- Un tercio en los tres planos da 0, 1/3, 1/3, 1/3 en una mano y 0, 2/3, 2/3, 2/3 en la otra.

Entonces «el 3 es el primero que puede» necesita una de dos frases: que se cuente sobre los espinores, o que haya supersimetría. Con ella la media vuelta triple cae.

## 3. Por qué solo B − L: el argumento de `core-forces` 4.1

La idea era esta: una fuerza extra sobre la materia ordinaria solo puede ser B − L, y la supersimetría trae el escalar que la apaga. La he rehecho con cargas distintas para cada familia. Llamo qᵢ a la carga de los quarks y ℓᵢ a la de los leptones de la familia i, quitada la parte de hipercarga.

**La cuenta (*simbólico*).**

1. La fuerza débil pide 3 × (suma de q) + (suma de ℓ) = 0. La hipercarga pide lo mismo.
2. La gravedad deja la suma de ℓ, que vale −3 × (suma de q).
3. **Si la suma de q no es cero, faltan fermiones neutros con esa carga.** Con supersimetría traen escalares. El argumento funciona, sean iguales las familias o no. Por ejemplo, para B − 3 L_τ.
4. **Si la suma de q es cero, no falta nada y el argumento no dice nada.** Por ejemplo L_μ − L_τ: todas las cuentas dan cero sin campos nuevos.

| Hipótesis de 4.1 | Veredicto |
|---|---|
| La fuerza es igual en las tres familias | **Se puede cambiar por algo observado.** Los quarks de distinta familia se mezclan. Una fuerza que siga viva y permita sus masas y mezclas tiene que ser igual en los tres q. La mezcla de neutrinos hace lo mismo con los tres ℓ, si sus masas también la respetan |
| La materia extra puede ser pesada | **Necesaria.** Para B solo, la cuenta débil da 3 y hay que añadir materia que distinga la fuerza extra. Esa materia no puede ganar masa mientras la fuerza viva. Es lo que pasa en M55: quedan sin masa 3 parejas L y 3 parejas e (R11680 a R11685) |
| Hay supersimetría | Solo entra en el último paso: el fermión neutro hace falta con ella o sin ella |
| La paridad tiene que quedar | Entonces no vale cualquier escalar: hace falta uno con B − L **par**. El compañero del neutrino lleva 1 y rompe la paridad |

**Lo que no se sostiene es «supersimetría, luego se apaga».** Contraejemplo pequeño: las partículas conocidas, B − L y tres neutrinos diestros. Es consistente y supersimétrico. Los tres escalares empujan esa carga hacia el mismo lado, y encenderlos cuesta energía. **La supersimetría da el escalar, no el permiso.** `core-forces` ya avisaba de que D = 0 no estaba incluido; aquí se ve que no se puede quitar el aviso. Las diez cuerdas de la versión B pasan porque se comprobó una a una.

## 4. ¿Obligan los hechos a la supersimetría?

**Qué se pide.** Tres familias con mano; un punto donde encender campos no cueste energía a nivel árbol y queden solo nuestras fuerzas sobre la materia; ningún taquión. Encender es gratis si se anulan dos cosas: **D**, el empuje de las cargas, y **F**, las interacciones entre campos encendidos. En estas cuerdas todos los campos neutros son pares bajo el signo. A nivel árbol su energía es la de la cuerda supersimétrica de tercios, D² + F² (argumento de `core-diag`).

### 4.1 Las clases 2, 6, 29 y 30 (*numérico, dos programas para el espectro*)

Tienen casi todo: una línea de Wilson, tres familias netas, cargas enteras, 6 dobletes de Higgs y ninguna supersimetría. El segundo programa, con números enteros, da los mismos fermiones uno a uno: 456 en las clases 2 y 6, 448 en la 29 y la 30.

| Campos encendidos | Clases 2 y 6 | Clases 29 y 30 |
|---|---|---|
| Todos | 48 de 48; fuerzas de más: **0** | 36 de 36; **0** |
| Los que admite D = 0 | 42; **2**, una anómala | 24; **3**, una anómala |
| Contando con la anómala, el mejor signo | 45; **1** | 27; **2** |

Las que quedan actúan sobre Q, u, d, L y e. **No son contraejemplos a nivel árbol.** Pueden pasar si un lazo da masa² negativa a los campos que faltan. Es la misma dificultad de M57, que es la clase 2 con otra hipercarga.

### 4.2 M50 con cuatro débiles juntas (*numérico, un programa*)

Es M50 sin líneas. No tiene taquión a ningún tamaño del toro.

1. **Con D = 0 para el grupo entero quedan exactamente 12 fuerzas de 84: las nuestras.** Tres arranques, error 10⁻²⁷. R11591 lo daba con todos los campos encendidos, sin mirar la energía.
2. Es la misma prueba que pasaron las cuerdas de la versión B en `core-forces`. **En esa prueba, no tener supersimetría no estorba.**
3. **Con F = 0 además, falla.** He buscado ceros con todos los términos de tres campos permitidos y coeficientes al azar que respetan las simetrías. En los tres arranques quedan 19 fuerzas. Una actúa sobre la materia. Sus cargas en Q, u, d, L y e van como 1, 0, −2, −3 y 2: es 4 × (B − L) − 2 × (hipercarga).
4. No es que falte el escalar. Existe y D lo deja encender. Lo impide F. Tampoco es una demostración: puede haber otra rama de ceros que no he encontrado.

Dos defectos más, ya conocidos: no tiene Higgs y el color sale demasiado fuerte.

### 4.3 M57, según el signo que falta

M57 es la clase 2 con k_Y = 5/3 (`core-triple`, allí llamada M56). 15 de sus 18 campos se encienden gratis. Los otros 3 son un triplete oculto.

- **Si su masa² a un lazo es negativa:** hay una cuerda sin supersimetría con tres familias, solo nuestras fuerzas y sin taquión a nivel árbol. Entonces **la supersimetría interna no la fuerzan estos hechos**, y la versión A sigue en pie con M57. Quedaría por comprobar el mínimo completo.
- **Si es positiva:** M57 conserva un SU(3) oculto y una fuerza sobre los quarks, y deja de ser contraejemplo. De ahí **no** se sigue que la supersimetría sea obligatoria. Solo que ninguna cuerda mirada aquí la evita.

### 4.4 Qué se puede afirmar hoy

1. Con supersimetría hay al menos una cuerda guardada que pasa las tres pruebas con D = 0 y F = 0: M51 (R11140 y R11145; F = 0 en un punto, no en todas las direcciones).
2. Sin ella no conozco ninguna. No he mirado las demás guardadas sin supersimetría, como M27 o la 610.
3. En los tres casos el obstáculo es encender lo que falta sin gastar energía, no la mano ni el taquión.
4. **La supersimetría derecha sigue siendo una suposición de la versión B, no una consecuencia.**

## 5. ¿Una razón para el 3?

No he encontrado ninguna nueva. Lo más cercano ya está en `core-three`: con supersimetría, si los tres planos giran por igual, se reparten una vuelta entera, y a cada uno le toca 1 ÷ 3. Ahí el 3 es el número de planos, (8 − 2) ÷ 2. Es bonito, pero cambia una frase impuesta por otra: «los tres planos son iguales». Nada observado lo pide. De hecho, tres planos iguales dan dos quarks pesados iguales a primer orden, y se mide uno mucho mayor que los demás. Sin supersimetría ni eso vale, porque media vuelta en los tres planos también es igual en todos. Los órdenes 4, 7, 8 y 12 siguen dando D = 4. El 3 sigue impuesto.

## 6. Tabla

| Enunciado | Tipo | Veredicto | Contraejemplo si se quita algo |
|---|---|---|---|
| Hay una cuerda; un lado es supercuerda | IMPUESTO | es lo único que queda puesto a mano en los tres pasos | – |
| Electrones | OBSERVADO | lleva a la supercuerda si el espín viene de compañeros | – |
| Quark y antiquark de igual mano sienten distinta fuerza débil | OBSERVADO en 4D | la **forma fuerte** es necesaria sin supersimetría | R8382 (D = 10), R8383 (D = 6) |
| El color no distingue manos | OBSERVADO | hace falta para quitar D = 8 sin supersimetría | R8385: dos colores en D = 8 |
| D = 4 | **DEDUCIDO** | *confirmado, con menos hipótesis* | – |
| Las seis internas giran | **DEDUCIDO** | *confirmado y ampliado* a varias operaciones | – |
| Lo quieto es espacio | antes impuesto, ahora **DEDUCIDO** | *corregido* | – |
| Una sola operación | antes impuesto | *corregido: sobra* | dos medias vueltas: 8 − 6 = 2 |
| Una carga supersimétrica de cada clase | antes impuesto | *corregido: sobra* con la forma fuerte | clases 2 y 29, M50: D = 4 sin ella |
| Fuerza extra sobre la materia: solo B − L | DEDUCIDO | *corregido*: hacen falta las mezclas observadas o suponer familias iguales | L_μ − L_τ |
| Con supersimetría se apaga | se decía deducido | **falso sin D = 0** | B − L con tres neutrinos |
| La supersimetría sale de lo observado | – | **no demostrado, ni refutado** | condicional: M57 |
| El 3 | IMPUESTO | *confirmado* | órdenes 4, 7, 8 y 12 |

**La frase para el dueño, en tres pasos.** *Hay una cuerda: 24 + 2 = 26. Hay electrones: 8 + 2 = 10. Un quark no es el espejo de un antiquark: las seis direcciones internas tienen que girar, 8 − 6 + 2 = 4.*

Y al lado, siempre: *es un vínculo entre dos cosas medidas en nuestro mundo de cuatro dimensiones; no explica por qué hay cuatro.*

## 7. Correcciones

- **R11646 (`core-m53`):** cierto con todos los campos encendidos. Con D = 0 quedan de una a tres fuerzas de más.
- **`core-forces` 4.3 y R11726:** citan esas cuatro clases como ejemplos de la versión A que pasan. Pasan la cuenta de cargas, no D = 0. La conclusión no cambia: M54 sigue siendo contraejemplo.
- **R11724:** hay que añadir «si la suma de cargas de los quarks no es cero», o usar las mezclas observadas.
- **R10729 y R11790:** «una operación» y «una carga de cada clase» no son necesarias con la forma fuerte del hecho. R11086 y R8220 ya lo apuntaban para la supersimetría.
- **R10723:** «8, 4 o 2» vale para una operación. Para varias, 8, 4, 2 o 1.
- **R11161:** decir siempre «orden sobre los espinores».

## 8. Límites

- Las secciones 2 y 3 son demostraciones a mano de un solo autor. Nadie de fuera las ha revisado.
- La sección 2.3 vale para la cuerda heterótica débilmente acoplada. Otras cuerdas quedan fuera.
- D = 0 en las clases 2, 6, 29 y 30 se ha mirado en las fuerzas que conmutan. Da un máximo de lo que se puede encender, así que el fallo es firme a nivel árbol.
- F es solo de tres campos, con coeficientes al azar. En M50 una dirección continua lleva a un taquión (`core-rank`). No he comprobado si los puntos hallados están cerca.
- Sin supersimetría, los lazos dan masa a los escalares y el dilatón se escapa. «No se deshace a nivel árbol» es una condición débil.
- No he recalculado M51 ni M57. No cito fuentes externas nuevas. No presento nada como nuevo.
- Ejecutado: `core_audit.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva de cuerdas.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11820 | In D = 4, if one inner direction is still under every right operation (any group, any lines, any left action), a product of two fermion zero modes pairs the two hands with equal charges: handed matter needs all six inner directions turned by the group | symbolic, by hand; extends R2451 and R10729 |
| R11821 | Step 3 with fewer hypotheses: superstring on the right of a weakly coupled heterotic string, quark and antiquark different at equal hand, colour without net hand and no net exotics give D = 4 and six turned directions; one operation, supercharges and 'still = space' are not needed | symbolic, from R8220 and R11820 |
| R11822 | Any group of right operations that keeps one supercharge of each kind leaves 1, 2, 4 or 8 directions still (D = 3, 4, 6, 10); the observed fact removes 3, 6 and 10 | symbolic; the octonion step from R10722 |
| R11823 | With those supercharges and only our forces massless, the weaker fact (left quark feels the weak force, right quark does not) already excludes D = 10, 8 and 6; without them it does not (R8382, R8383) | symbolic, by hand |
| R11824 | Second derivation for D = 8: N quark doublets with balanced colour leave N tr C^3 tr W^2 / 12, which one B field with positive colour level cannot cancel | symbolic; confirms R8221 |
| R11825 | A half turn of the three planes has order two on positions and four on spinors and separates the two hands without a supercharge; 'the 3 is the first' needs spinor orders or a supercharge | symbolic |
| R11826 | An extra force allowed by the masses has gravitational anomaly -3 times the sum of the quark charges: neutral fermions are forced only if that sum is not zero; L_mu - L_tau needs none; observed mixings replace 'equal for the three families' | symbolic |
| R11827 | Supersymmetry supplies the neutral scalar but not a D = 0 direction: B - L with three right-handed neutrinos is the smallest counterexample; with parity kept the scalar needs even B - L | symbolic |
| R11828 | Classes 2, 6, 29, 30 at k_Y = 17/3: with D = 0 only 42 of 48 or 24 of 36 neutral fields can be on, and 2 or 3 commuting forces stay on ordinary matter, one anomalous; allowing the anomalous one, 1 or 2 stay | numerical; corrects the reading of R11646 |
| R11829 | Second route for the spectra of these four strings (whole numbers, one anomaly-free choice of phases): same 456 or 448 Weyl fermions | numerical, exact integers |
| R11830 | M50 without lines and with four weak forces joined has D = 0 points for the whole group where exactly the 12 known forces are left of 84, without supersymmetry and without tachyon at any torus size | numerical, three starts |
| R11831 | The same with F = 0 for a generic cubic W: the zeros found keep 19 forces, one of them 4(B - L) - 2Y on the matter; no proof that other zeros do not exist | numerical, bounded search |
| R11832 | Matter with a hand, only our forces and no tree tachyon are not shown to force the right supercharge: no argument does, and no stored string without it passes with D = F = 0; M57 is a counterexample only if its hidden triplet has negative one-loop mass squared | verdict, open |
| R11833 | No new reason for the 3: 'three equal planes share one turn' only replaces one imposed sentence by another | verdict |

R11834 a R11839 quedan libres.

**Mapa.** Clases 2, 6, 29 y 30 a 17/3: **apartadas** a nivel árbol. M50 con cuatro débiles: **laboratorio**, D = 0 con solo nuestras fuerzas; falla F = 0. M57: **candidata condicional**, pendiente de `core-m57`. M51: **en reserva**, sin cambio.

**Siguiente paso.** Esperar el signo de M57. Si es positivo, demostrar o romper el punto 3 de 4.2: en M50, la fuerza que queda con F = 0 depende de 20 campos neutros por plano y 5 por punto fijo. Es un sistema acotado. Si con F = 0 siempre queda, sería la primera razón concreta por la que quitar la supersimetría deja una fuerza de más.

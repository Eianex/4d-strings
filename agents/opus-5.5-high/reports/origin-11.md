# ORIGIN 11: el final del rayo es una dimensión más, y la materia no decide si se abre

> **Nota (integración 39, 28 de diciembre de 2026).** Las dos cuerdas de D = 8 son puntos de un mismo espacio de nueve dimensiones complejas, y la energía a un lazo es constante en todo él, no solo al cambiar el tamaño (R9240, R9245, [origin-18.md](origin-18.md); revisión de Astra, R2415).

> **Nota (integración 37, 28 de diciembre de 2026).** El caso que faltaba, los giros que intercambian planos, está cubierto (R9000, [origin-12.md](origin-12.md)). La pregunta de si la falta de supersimetría obliga a tener acoplos cúbicos tiene respuesta: **no** (R9064, [nosusy-cubic.md](nosusy-cubic.md)). Los 498 de la cuerda b son todos distintos de cero (R9063).

> **Nota (integración 36, 28 de diciembre de 2026).** Registrado como R8980 a R8991. R8963 sigue como *heuristic*: tiene apoyo numérico (R8981 a R8983), no una prueba. **Hipótesis completas de la sección 2 (R8984), que aquí estaban a medias:** orden de un lazo en perturbaciones; orbifold toroidal con fermiones derechos libres; giros que conmutan; cada uno actúa en el lado derecho como una rotación por plano, más desplazamientos y (−1)^F, sin intercambiar planos; el tamaño es un módulo cuya corriente derecha está en ese plano; el índice es la traza con (−1)^F en el sector de Ramond derecho. Con ellas la prueba es: si g o h gira el plano, ningún momento con componente en él contribuye y su tamaño no entra; si ninguno lo gira, su fermión derecho tiene modos cero y la traza se anula. **Alcance:** ningún sumando da las dos cosas. Los mismos giros y desplazamientos siguen fijando las dos sumas, así que «la materia no decide si se abre» se lee «no hay un término que las una», no «son independientes en cualquier lista». Los giros que intercambian planos quedan fuera.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R8980 a R8991, solo propuestas. Continúa [origin-10.md](origin-10.md). Un autor, sin revisar. Teoría de perturbaciones.

**Lo que no se controla:** a un lazo el dilatón, el campo que fija la fuerza de todas las interacciones, no tiene mínimo. Aquí «se queda» o «se abre» se refiere solo al plano, con el dilatón fijado a mano.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| El rayo de cuatro letras de origin-10, y que su región lejana tenga corrientes puras (cada una solo a un lado) | su final es una cuerda en **una dimensión más**, escrita entera como red | que la red final no fuera entera y unimodular, o que perdiera la supersimetría | Sí, en 14 finales de tres cuerdas. Ninguno |
| Dos rayos independientes en la cuerda a | D = 6 con 16 supercargas: la cuerda heterótica en un toro | que los estados no llenaran multipletes completos | Sí. Los llenan: 576 = 8 × 72 |
| Giros planos, cualquier dimensión | la fuerza a un lazo sobre un plano y la materia con mano salen de **sumandos distintos** | un sumando que dé las dos cosas | Es demostración |
| D = 8, orden 3, sin taquión | la energía a un lazo es **el mismo número** para todo tamaño del plano | una con otro N_b − N_f | Sí, 85 cuerdas. Ninguna |
| D = 4, cuerda b, sin supersimetría | el rayo da un taquión **desde el primer paso** | otra cuerda de su clase sin acoplos cúbicos | Sí, dos búsquedas de 8 minutos. El mínimo fue 258 acoplos. **Abierto** |

D no se impone en ningún enunciado.

## Resultado

1. **R8963 queda confirmada por dos caminos, sin llegar a teorema.** Al final del rayo hay una dimensión más, y sé qué cuerda vive en ella. Con ella cae del todo la lectura física del cierre por clase: la cuerda a llega a D = 6.
2. **La respuesta a la pregunta nueva es no.** A un lazo, lo que empuja el tamaño de un plano no sabe nada de las familias. No hay ahí un objeto que una familias y dimensión.
3. **D = 8 ni se abre ni se cierra a un lazo.** La energía es la misma para todo tamaño: V₈ = +1,2407 · 10⁻⁴ M_s⁸.
4. **La cuerda b de D = 4 no llega a hacerse la pregunta.** Es inestable antes, al nivel más bajo. Su final en D = 5 tampoco es sano: tiene 14 taquiones.
5. **Pista nueva, abierta.** Lo que separa D = 8 de las dimensiones menores, sin supersimetría, son los acoplos de tres escalares. Hacen falta al menos cuatro letras, y en D = 8 solo hay tres.

## 1. El final del rayo

**Qué había mal en origin-10.** Allí la región lejana era «línea × esfera × fermiones libres». Los siete números cuadraban, pero una de las corrientes quedaba repartida entre los dos lados. En la familia exacta esa corriente es solo izquierda para todo z. Corregido eso, la región es más simple:

- izquierda: línea + SU(2) + SU(2) + U(1)
- derecha: un círculo plano que acompaña a la línea, su fermión, y una letra de las de siempre

Las cuatro x siguen teniendo pesos (1/6, 1/6). El campo que cierra la línea sigue teniendo (1, 1/2). La pendiente sigue siendo cero. *Simbólico.*

**Primer camino: construir la cuerda del final.** Sustituyo las cuatro letras por esa región y pego lo demás con las mismas clases de carga. Si la identificación fuese falsa, la red no tendría por qué salir entera, ni con determinante 1. Sale siempre.

| | D = 4 | un rayo: D = 5 | dos rayos: D = 6 |
|---|---|---|---|
| a, gravitinos | 2 | 4 | 8 |
| a, fermiones | 640 | 496 a 608 | 576 |
| a, raíces de las fuerzas | 8 | 8 a 22 | 72 |
| c, gravitinos | 2 | 4 | – |
| b, gravitinos | 0 | 0 | – |
| b, taquiones | 0 | **14** | – |

- En D = 5 los gravitinos se doblan, como tiene que ser: allí la supersimetría mínima es el doble. Con el rayo cargado, 2 × raíces + escalares = fermiones en todos los casos.
- En D = 6 toda la materia cargada son multipletes de fuerza completos, 8 estados por raíz. Es la cuerda heterótica en un toro de cuatro dimensiones, y esa se puede abrir hasta D = 10.

*Numérico, con enteros exactos.* Que esa red sea el final de la familia sigue siendo una identificación física, ahora con muchas más comprobaciones.

**Segundo camino: seguir la familia desde el principio.** Diagonalizo la supercarga de la superficie de la cuerda en un espacio truncado, sin poner nada sobre líneas ni límites. El acoplo es g.

*Control.* Con tres letras la respuesta es un toro y se conoce. El programa da (1 − g)² y 1 − g + g², dividido por 1 − g², exacto con cualquier truncamiento.

*Con cuatro letras,* peso derecho del campo neutro más ligero (campos con pesos iguales a los dos lados):

| g | 0 | 0,2 | 0,4 | 0,6 | 0,8 |
|---|---|---|---|---|---|
| corte 1,4 | 0,667 | 0,587 | 0,399 | 0,226 | 0,115 |
| corte 2 | 0,667 | 0,584 | 0,392 | 0,225 | 0,124 |
| corte 2,7 | 0,667 | 0,585 | 0,398 | 0,237 | 0,152 |

Baja de 2/3 a 0,12–0,15 y nada lo frena. **No llego a ver la ley 1/L² ni las proporciones 1 : 4 : 9.** Más allá de g ≈ 0,8 el corte manda. Este camino apoya la caída, no el exponente. El exponente sale del primero: una dimensión plana da n²/L².

## 2. Quién empuja el tamaño de un plano

En una cuerda con giros, la energía a un lazo es una suma de términos (g, h): uno por cada pareja de giros, a lo largo de los dos ciclos del toro.

- El tamaño del plano i aparece solo si **ni g ni h** giran ese plano. Si alguno lo gira, sus ondas no contribuyen.
- El exceso de fermiones de una mano aparece solo si **ningún plano** queda quieto a la vez bajo g y h. Un plano quieto trae un fermión derecho libre, y ese fermión empareja izquierda con derecha.

Las dos condiciones se excluyen. *Simbólico, para giros que respetan los planos, en cualquier dimensión.* Es el mismo hecho de origin-10 visto por el otro lado: en el final abierto no queda mano.

Por tanto, el signo del empuje no está atado al índice quiral ni a la anomalía. Lo decide la teoría de más dimensiones, que no tiene mano.

**La cuenta N_b − N_f.** Es el número de bosones menos el de fermiones sin masa. Tampoco sigue a la materia:

| clase, orden 3 en cada plano | N_b − N_f sin taquiones | exceso de una mano |
|---|---|---|
| D = 8 | siempre −1476 | hay |
| D = 6 | 336 a 552 | 0 |
| D = 4 | 72 a 396 | 290 a 360 |

En D = 4, un mismo valor (180) convive con excesos de 312 a 344. *Numérico, 97 cuerdas.*

## 3. D = 8: el tamaño no pesa nada

Solo hay un plano, así que su tamaño entra en un único término: el que no lleva giros. Ese término es la cuerda supersimétrica de D = 10 y vale cero. La energía a un lazo no depende del tamaño. *Simbólico.*

**Comprobación.** Si es así, N_b − N_f no puede cambiar a lo largo del camino, aunque las fuerzas se rompan. Lo cuento por separado con plano grande y en el punto de simetría máxima, para los cinco desplazamientos de E₈ × E₈:

| taquiones | N_b y N_f, plano genérico | N_b − N_f | N_b − N_f, punto especial |
|---|---|---|---|
| 90 | 2720, 2576 | 144 | 144 |
| 54 | 1928, 2432 | −504 | −504 |
| 18 | 2576, 3728 | −1152 | −1152 |
| 18 | 1856, 3008 | −1152 | −1152 |
| **0** | 1820, 3296 | **−1476** | **−1476** |

En otras 80 redes al azar se cumple sin error **N_b − N_f = −1476 + 18 t**, con t el número de taquiones. Ni el grupo ni la materia aparecen.

**El valor.** Sin taquiones todo el lazo cabe en una fórmula, con η la función de Dedekind:

    término con un giro = 9 · [η(τ)³/η(3τ)⁹] · conj[η(3τ)³/η(τ)⁹]

Da −1476 y la simetría modular se cumple con error menor que 10⁻⁸. La integral es I = −602,77156 y V₈ = −(M⁸/2) I = +1,2407 · 10⁻⁴ M_s⁸, con M = M_s/2π. *Numérico.* La fórmula está deducida para E₈ × E₈ con SU(9)². Que SU(3)⁹ dé el mismo número se apoya en la identidad de arriba: *numérico*, no demostrado.

## 4. D = 4 sin supersimetría: el rayo es peligroso desde el principio

La energía a un lazo es una corrección. En la cuerda b hay algo mayor. Tres escalares pueden acoplarse directamente, φ₁φ₂φ₃, si sus cargas suman cero y sus partes derechas suman una letra completa (√3 en una sola). Al encender φ₁, los otros dos se mezclan y uno baja su masa² por debajo de cero.

- Cuerda b: **498** acoplos así, que tocan 614 de 720 escalares, incluidos los cuatro del rayo.
- Cuerdas a y c, con supersimetría: **ninguno**.

*Numérico.* Lo sigo en la familia exacta. Con peso total 1/2 el escalar no tiene masa, así que su parte de cuatro letras debe valer 1/3. Por debajo es taquión:

| g | 0 | 0,1 | 0,2 | 0,4 | 0,6 | 0,8 | final según la red |
|---|---|---|---|---|---|---|---|
| primer tipo | 0,333 | 0,305 | 0,284 | 0,251 | 0,210 | 0,178 | **0,125** |
| segundo tipo | 0,333 | 0,303 | 0,277 | 0,231 | 0,187 | 0,163 | **0,125** |

*Corte 2,7; hasta g = 0,4 cambia menos de 0,007 con el corte.* Los dos caminos de la sección 1 encajan aquí: los pesos bajan hacia el 1/8 que la red predice.

Así que b no es un vacío. Es un punto sin taquiones con pendiente cúbica, como le pasaba al 610, donde cualquier movimiento daba un taquión a primer orden. La pregunta «¿se queda el plano pequeño?» no tiene sentido en ella.

**Por qué D = 8 se libra.** Tres partes derechas de tres letras solo pueden sumar una letra completa si comparten una y las demás se cancelan por parejas. Con tres letras en total, no sale: la suma siempre toca las tres. Hacen falta al menos cuatro, es decir, dos planos. *Simbólico.*

| D | letras | acoplos cúbicos en cuerdas sin supersimetría ni taquión |
|---|---|---|
| 8 | 3 | 0, siempre |
| 6 | 6 | 6088 el que menos, en 7 |
| 4 | 9 | 258 el que menos, en 5728 pasos sin taquión de dos búsquedas de 8 minutos (puede haber cuerdas repetidas) |

Esto **no favorece D = 4**. Dentro de esta clase, lo que es estable sin supersimetría es D = 8, y se abre hasta D = 10 sin coste.

## Límites

- Supongo que la región lejana es la descrita. Lo apoyan las redes, los multipletes y los pesos numéricos. No es una demostración matemática.
- El método numérico tiene cortes pequeños. Después de g = 0,8 no me fío.
- El argumento de la sección 2 vale para giros que respetan los planos, no para intercambios como los de M1 y SU(3)⁷.
- Solo hay lados derechos de orden 3. La búsqueda de cuerdas sin acoplos cúbicos fue corta y guiada.
- No he calculado el tamaño de los acoplos cúbicos, solo que no están prohibidos. En los dos sectores que seguí, el efecto es real.
- La cuerda b puede tener otros caminos que no he mirado.
- No he contrastado novedad con la bibliografía. Que los términos con un plano quieto no dan mano, y que son los únicos que ven su tamaño, es conocimiento común en este campo; no cito una referencia porque no la he abierto.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8980 | symbolic | *Far region of the four-letter (0,2) family with pure currents: a flat line and circle on the right, one minimal model, SU(2) x SU(2) x U(1) on the left, zero slope; corrects the sphere of R8962* |
| R8981 | numerical | *Gluing that region gives an integral unimodular lattice of a D = 5 heterotic string for the rays of the three strings of origin-9; gravitini double for N = 1* |
| R8982 | numerical | *Two commuting rays of string a end in D = 6 with 16 supercharges, 72 roots and 576 = 8 x 72 charged fermions: the heterotic string on a four-torus (supports R8963, R8964)* |
| R8983 | numerical | *Supersymmetric truncation of the family: exact for three letters; for four letters the lightest neutral weight falls from 2/3 to about 0.12-0.15 at g = 0.8 (exponent not resolved)* |
| R8984 | symbolic | *Plane-diagonal twists, any D: one-loop size dependence of a plane and the chiral index come from disjoint sectors (g, h)* |
| R8985 | symbolic | *D = 8, order 3: the one-loop energy does not depend on the size of the plane* |
| R8986 | numerical | *D = 8, order 3: N_b - N_f = -1476 + 18 t with t tachyons, on 85 strings; the same at generic size and at the rational point* |
| R8987 | numerical | *Closed formula for the tachyon-free D = 8 loop: V_8 = +1.2407e-4 M_s^8* |
| R8988 | numerical | *The D = 4 string b has 498 cubic scalar couplings, strings a and c none* |
| R8989 | numerical | *Along the four-letter ray of string b massless scalars turn tachyonic at first order, and its D = 5 end has 14 tachyons* |
| R8990 | symbolic | *A cubic coupling of scalars with order 3 right sides needs at least four letters: none in D = 8* |
| R8991 | numerical | *D = 4, order 3 in each plane, no supersymmetry: N_b - N_f and the net number of fermions of one hand are not functions of each other* |

R8992 a R8999 quedan sin usar. R8963 y R8964 pueden subir su apoyo citando R8981 a R8983. Si se registran, siguen siendo `heuristic` en la identificación.

## Siguiente paso exacto

1. **La pregunta que queda viva, sin D:** ¿obliga la falta de supersimetría, con dos planos o más, a tener acoplos cúbicos? Buscar una identidad entre recuentos, como la de D = 8. Un solo ejemplo sin ellos la tumba.
2. Si cayera, seguir ese ejemplo: sería la primera cuerda sin supersimetría de esta clase donde la energía a un lazo decide algo.
3. Aplicar el recuento de acoplos cúbicos al 610 y al 607. Es barato y dice si son puntos de reposo.

## Cómo repetirlo

`scripts/origin11_test.py`, con `-o addopts=`: cinco pruebas. También `ruff`. No corrí nada más.

| programa | qué hace |
|---|---|
| `origin11_bulk.py` | la cuerda del final, uno o dos rayos |
| `origin11_truncated.py`, `origin11_susy.py` | espacio truncado (el primero es la base; su versión sin supersimetría converge mal) |
| `origin11_tower.py` | por simetría, con la supercarga corregida; no añade precisión |
| `origin11_ray_tachyon.py` | escalares de b a lo largo del rayo |
| `origin11_cubic.py` | acoplos cúbicos y búsqueda corta |
| `origin11_counts.py` | N_b − N_f, exceso de una mano, identidades |
| `origin11_eight.py`, `origin11_v8.py` | D = 8: comprobación y valor |

**Líneas para el mapa.** «Cerrada por clase» como selección de D = 4 — **descartado**, ahora con el final construido. «La energía a un lazo une familias y dimensión» — **descartado** para giros planos. Cuerda b sin supersimetría — **descartada** como vacío: acoplos cúbicos. «Sin supersimetría y con dos planos o más siempre hay acoplos cúbicos» — **abierto**.

**Decisión en 4D que cambia: la ley no puede decir «quieta, luego grande». Dice «quieta, luego libre de crecer». El tamaño del espacio queda fuera de la ley: es historia del universo, como su edad.**

> **Nota del 30 de diciembre de 2026, integración 72.** La sección 6 no cubre del todo a M56. Su plano girado 1/3 puede abrirse con campos con carga si se rompe alguna de nuestras fuerzas (R12206, `core-sizes`). La lista de cuerdas con cono es M30, M31, M42, M44 y M56.

# core-large: por qué crecen las dos direcciones quietas y no las otras seis

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10860 a R10871, solo propuestas. Rama `opus-5.5-high/core-large`. Un autor, sin revisar. Programa: [core_large.py](../scripts/core_large.py), unos segundos; salida en [core_large.txt](../data/core_large.txt).

## 1. En una página

**Resultado.** Las dos direcciones quietas *pueden* ser grandes porque su tamaño es un número libre. Las seis giradas no tienen ese número, si solo gira el lado derecho. Nada en la cuerda *obliga* a que las quietas sean grandes.

**Por pasos.**

1. **Moverse por el espacio pide los dos lados.** El centro de la cuerda es uno solo. Por eso una velocidad cualquiera a la izquierda tiene que ser la misma a la derecha.
2. **Un giro solo a la derecha rompe esa igualdad.** Gira la velocidad derecha y deja la izquierda. Solo siguen iguales si la velocidad es cero. En esa dirección no hay movimiento continuo.
3. **Lo que queda es a saltos.** El movimiento más pequeño en una dirección girada cuesta como el de un círculo de radio 0,61 veces la longitud de la cuerda. Ese número no se puede cambiar.
4. **En una dirección quieta no hay salto obligado.** Se puede cerrar en un círculo de cualquier tamaño, o no cerrar.
5. **El tamaño libre es el propio gravitón.** El gravitón es una onda en la forma del espacio. Si la onda es constante en todas partes, lo que cambia es el tamaño. Mientras el gravitón no tenga masa, ese tamaño no cuesta energía por sí mismo.

**La misma cuenta en los tres pasos.** Una vibración de cada lado da un estado sin masa y sin carga. Ese estado es también un tamaño libre. Se multiplica: izquierda × derecha.

| Paso | Cuenta | Qué son |
|---|---|---|
| 1, bosónica | 24 × 24 = 576 | todo forma del espacio |
| 2, supercuerda a la derecha | 24 × 8 = 192 | 8 × 8 del espacio, 16 × 8 de fotones |
| 3, con el giro | 24 × 2 = 48 | 2 × 2 del espacio (gravitón, dilatón, axión) y 22 × 2 de fotones |

En el paso 3 se pierden 192 − 48 = 144. Son justo los que llevan una dirección girada a la derecha. **Tamaños libres por plano: 48 el quieto, 0 cada uno de los girados.**

**¿Y por qué son grandes de hecho?** Porque algo las hizo crecer. Con energía dentro, un espacio que ya se expande no se queda con tamaño fijo: sigue creciendo. Las seis giradas no tienen tamaño que estirar. Que el universo empezara expandiéndose no lo da la ley.

**El argumento de los encuentros.** Brandenberger y Vafa notaron que dos cuerdas, al moverse, barren 2 + 2 = 4 dimensiones, y solo se encuentran si el espacio-tiempo tiene 4 o menos. Da 3 direcciones de espacio **sin usar el 24**. Nuestra cuenta da 2 + 24/12 = 4. Son dos cuentas independientes y hoy la coincidencia **no se deduce**.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha y giro (0, 1/6, 1/6, 1/3) | IMPUESTO | – |
| El giro actúa solo a la derecha | IMPUESTO; no es necesario para D = 4 (core-left) | – |
| Movimiento continuo y conservado = direcciones quietas en los dos lados | DEDUCIDO | *simbólico* |
| Las giradas solo a la derecha no pueden crecer cambiando los 48 números | DEDUCIDO | *demostrado a mano, comprobado con código* |
| Las quietas pueden tener cualquier tamaño | DEDUCIDO | *simbólico; consistencia comprobada a 10⁻¹⁶* |
| Las quietas **son** grandes | **IMPUESTO**: hace falta una expansión inicial | – |
| Tres direcciones por encuentros de cuerdas | independiente de la ley | *literatura, discutido* |
| Que las dos cuentas coincidan | **sin deducir** | – |

**Contraejemplos.**

- *A «quieta, luego grande»:* la misma cuerda con su plano quieto cerrado en un toro. Es consistente para todo tamaño.
- *A «grande, luego quieta»:* un plano que gira igual **en los dos lados** también puede ser enorme. Es un cono: tiene un punto especial. Pasa en M30, M31, M42 y M44 con el plano de 1/3.

**Lo primero que falla.** La ley fija cuántas direcciones *pueden* ser espacio. No fija su tamaño ni lo puede fijar sola.

## 2. Qué hace el giro con una dirección (R10860 a R10862)

Un lado derecho girado cambia tres cosas.

| | Dirección quieta | Dirección girada a la derecha |
|---|---|---|
| Posición del centro | cualquiera | en el sector girado, ninguna libre |
| Momento, sector sin girar | continuo si no está cerrada | existe, pero a saltos |
| Momento, sector girado | el mismo | cero |

**Regla exacta.** Momento continuo quiere decir p izquierdo = p derecho = p, con p cualquiera. El giro lo lleva a (p, g p). Para que siga siendo un movimiento permitido hace falta g p = p. Luego p está en el plano quieto. *Simbólico, una línea.*

**¿Y si el plano girado fuera pequeño y lo hacemos crecer?** Tampoco se puede.

1. Al crecer una dirección, sus momentos se hacen cada vez más ligeros. Son vectores de la red con norma cero.
2. Tomemos uno, v. Su imagen girada, g v, también es ligera. Su diferencia, v − g v, tiene parte izquierda nula, porque la izquierda no gira.
3. Un vector solo derecho tiene norma cero únicamente si es cero. Luego v = g v: es un movimiento del plano quieto.

Así que **como mucho pueden crecer tantas direcciones como quietas haya**. En nuestro giro, dos. *Simbólico; 4 000 vectores de E6 + II(2,2) de control.*

**El salto mínimo.** Los momentos girados forman siempre la misma red, el dual de E6. No depende de los 48 números libres. Su vector más corto tiene norma 4/3 (hay 54). La energía derecha es la mitad, 2/3:

- α′M²/4 = 2/3. Es 0,82 veces la masa del primer nivel de la cuerda.
- Estos estados llevan carga izquierda. Sin carga hace falta norma 2, y la masa es exactamente la del primer nivel.
- En un círculo de radio R el primer momento pesa 1/R. Igualando, R = √(3/8) √α′ = 0,61 √α′.

*Simbólico, para la red del giro (0, 1, 1, 2)/6 con la izquierda sin girar.*

**La excepción: el cono.** Si los dos lados giran igual, g lleva (p, p) a (g p, g p), que sí es un movimiento. El plano puede ser infinito. Pero el movimiento no se conserva y las cuerdas del sector girado se quedan en la punta. La suma de sectores lo admite: el par «sin girar, sin girar» no se mezcla con ningún otro al cambiar los ciclos del toro.

| Direcciones internas | ¿Pueden ser grandes? | ¿Son espacio uniforme? |
|---|---|---|
| quietas en los dos lados | sí | sí |
| giradas igual en los dos lados | sí | no: cono con punta |
| giradas en uno solo | no | – |

Lo exacto es, pues: **quieta en los dos lados = espacio donde da igual el punto en que estés**. «Grande» es otra propiedad.

**En nuestras cuerdas** la izquierda lleva además un desplazamiento. El resultado vale para los 48 números neutros. Los campos con carga pueden convertir el desplazamiento en un giro izquierdo y abrir el cono del plano de 1/3. Ocurre en M30, M31, M42 y M44; en M36 y M41 no hay dirección así entre los campos sin girar (R10726, R10727, citados, no rehechos).

## 3. ¿Prohíbe algo cerrar el plano quieto? (R10863, R10864)

**No.** He mirado cinco posibles obstáculos.

1. **Consistencia a un lazo.** La red se parte en dos trozos y el giro no toca el del plano quieto. La suma de ese trozo es invariante a todo tamaño. Comprobada en tres toros, error menor que 10⁻¹⁵.
2. **La regla de 1/6.** Los vacíos y las excitaciones de cada sector no cambian. Solo se añade la energía del momento.
3. **El gravitón.** A distancias menores que el toro sigue siendo el mismo.
4. **Un residuo a un lazo** que obligue a añadir cuerdas de fondo. Lo mide un índice con un factor 4 sen²(πkt) por plano. El plano quieto da un cero. No hay residuo.
5. **Energía del vacío.** Con supersimetría es cero en perturbación para todo tamaño. No prefiere ninguno.

**La cuenta de tamaños.** Cuatro del propio plano: dos longitudes, un ángulo y el campo B. Y 22 cargas × 2 direcciones = 44, los valores constantes de los fotones. Total, 48. Si la izquierda también gira y quedan r cargas que conmutan, son 2 × (2 + r). En M1, con r = 18, salen 40.

**Un matiz a core-two.** R10729 dice que la materia de una mano impide que un plano quieto sea *pequeño*. «Pequeño» es respecto a quien mira. En un toro de tamaño L, la mano se distingue a distancias menores que L. El dato excluye que L sea menor que lo ya explorado, no que el espacio esté cerrado.

**Lo observado.** El espacio cúbico cerrado más pequeño que admite [Planck 2015](https://arxiv.org/abs/1502.01593) (radio inscrito > 0,97 veces la distancia a la última dispersión) mide unos 8 × 10²⁶ m. La longitud de la cuerda ronda 2 × 10⁻³⁴ m. La razón es de unos 10⁶⁰. **Ese 10⁶⁰ no está en la ley.**

## 4. ¿Qué pudo hacerlas grandes? (R10865 a R10868)

### Lo calculable

Con supersimetría y sin nada dentro, todos los tamaños valen lo mismo. Con energía dentro ya no hay reposo. La ecuación de la expansión de un espacio plano es

    H² = (energía por volumen) ÷ (3 M²)

H es el ritmo de expansión y M la masa de Planck reducida. Si H empieza positivo y la energía es positiva, H no puede llegar a cero. El tamaño crece sin fin. Las diferencias entre direcciones se borran: la parte desigual cae como 1/a⁶ y la radiación como 1/a⁴, con a el tamaño. *Relatividad general habitual, con el dilatón quieto (impuesto).*

Entonces «grande» significa «viejo». Se impone el signo inicial de H y que la energía no se haga negativa.

### El argumento de los encuentros

[Brandenberger y Vafa (1989)](https://doi.org/10.1016/0550-3213(89)90037-0) parten de todas las direcciones cerradas y del tamaño de la cuerda. Cuerdas enrolladas frenan la expansión. Para soltarse, una enrollada debe encontrar a otra al revés. De este artículo solo he abierto el resumen; el argumento lo leo en los que siguen.

- *Cuenta:* dos cuerdas barren 2 + 2 = 4 dimensiones. En D > 4 se cruzan sin tocarse y falta acertar en D − 4 direcciones.
- *A favor:* [Sakellariadou](https://arxiv.org/abs/hep-th/9511075) (resumen) simula cuerdas clásicas y las enrolladas solo decaen con 3 direcciones de espacio. [Greene, Kabat y Marnerides](https://arxiv.org/abs/0908.0955) hallan que con cuerdas largas y diluidas la probabilidad cae como exp(−b²/(4 Y α′)) si hay más de 3; b es la distancia a la que fallan e Y crece con el logaritmo del tamaño.
- *En contra:* [Easther y otros](https://arxiv.org/abs/hep-th/0409121) hallan «todo o nada»: tres direcciones es posible, pero no lo más probable. [Danos, Frey y Mazumdar](https://arxiv.org/abs/hep-th/0409162) hallan que las cuerdas dejan de encontrarse enseguida, sin preferencia por el 3.
- *Debilidad de base:* en la gravedad de Einstein las cuerdas enrolladas **no frenan** hasta parar. Hace falta que el dilatón se mueva ([Tseytlin y Vafa](https://arxiv.org/abs/hep-th/9109048)). Además, los propios Greene, Kabat y Marnerides avisan de que el universo suele quedarse atrapado en la fase densa.

**Dos números nuestros.**

- Con el dilatón quieto y un gas de cuerdas enrolladas en d direcciones, la aceleración es proporcional a −(d − 3). Con d = 3 ni frena ni acelera. Es el mismo 4 = 2 + 2 por otro camino: una cuerda recta no pesa en D = 4. *Simbólico.*
- En D = 4, usando la amplitud de Greene, Kabat y Marnerides y el acoplo heterótico, la probabilidad de soltarse en cada cruce es g²/(16πv). Con g²/4π = 1/25 es un 1 % dividido por la velocidad v. **No depende del tamaño.** En D = 4 encontrarse es seguro; soltarse es lento. *Heurístico.*

### ¿Dice lo mismo que nuestra ley?

| Paso | Pueden ser grandes, según la ley | Se sueltan, según los encuentros | Sobran quietas y pequeñas |
|---|---|---|---|
| 1 | 25 | 3 | 22 |
| 2 | 9 | 3 | 6 |
| 3 | 3 | 3 | **0** |

1. La segunda columna viene del 24. La tercera, de que una cuerda barre una superficie. Una puede cambiar sin la otra: son **independientes**.
2. Solo coinciden en el paso 3. Es compatibilidad, no deducción. Haría falta una razón para que 24/12 sea «las dos dimensiones de la superficie».
3. No son intercambiables. Si la cuerda de 10 dimensiones se quedara con 3 grandes solo por los encuentros, sus otras 6 serían quietas y pequeñas. Cada partícula tendría un gemelo de la otra mano con las mismas cargas (R2451, R10729). No es lo que se ve. **El giro hace algo que los encuentros no hacen.**
4. Los encuentros no dicen nada de las seis giradas: no tienen tamaño que frenar.

## 5. El 2 de «2 + 24/12» (R10869)

**De dónde sale.** Una cuerda dibuja una superficie, con tiempo y longitud. Vibrar a lo largo de la propia cuerda no cambia la superficie: es cambiar las etiquetas de sus puntos. Lo mismo con el reloj. Quedan D − 2 vibraciones reales.

1. En la primera excitación hay D direcciones posibles.
2. La condición de masa cero quita una y las etiquetas, otra: D − 2.
3. En energías: los campos que quitan esas dos aportan +2/24 en la bosónica y +2/24 + 2/48 en la supercuerda. Es justo lo de dos direcciones, con sus fermiones, y signo contrario.

Por la relatividad, la dirección a lo largo de la cuerda es tan libre como las dos transversales. Por eso son **tres** las que pueden crecer: 1 + 2.

**Por qué la gravedad necesita los dos lados en el mismo plano.** La helicidad es cuánto gira el estado cuando giras el espacio alrededor de su marcha. Cada lado aporta +1 o −1, solo si vibra en el plano del espacio.

| Izquierda × derecha | Cuántos | Queda tras el giro | Qué es |
|---|---|---|---|
| espacio × espacio | 2 × 2 = 4 | 4 | gravitón (+2 y −2), dilatón, axión |
| interno × espacio | 22 × 2 = 44 | 44 | 22 fotones |
| espacio × girada | 2 × 6 = 12 | 0 | serían más fotones |
| interno × girada | 22 × 6 = 132 | 0 | serían tamaños internos |

Si la izquierda girase el plano que la derecha deja quieto, la primera fila daría 0: ni gravitón ni espacio común. *Simbólico.*

## 6. En qué se convierten las seis giradas (R10870, R10871)

**Aclaración.** «Las seis se convierten en cargas» es media verdad. Cada dirección tenía dos mitades y el giro las separa.

- **La mitad izquierda** es carga. Son 6 de las 22, junto a las 16 que ya no tenían pareja.
- **La mitad derecha** no da ninguna carga: ni un fotón, según la tabla. Da la mano de la materia y las reglas de qué tres partículas se pueden encontrar (1/6 + 1/3 + 1/2 = 1, R10707).

Para quien vive en 4D:

1. **No hay dimensión extra que medir.** El movimiento interno más ligero pesa √(2/3) del primer nivel de la cuerda. A nivel árbol ese nivel es g × 2,4 × 10¹⁸ GeV. Con g²/4π = 1/25, 1,7 × 10¹⁸ GeV; el movimiento interno, 1,4 × 10¹⁸ GeV. *Simbólico para la razón, heurístico para los GeV.*
2. **Predicción:** ni gravitones pesados en colisionadores ni fallo de la ley de Newton a corta distancia por dimensiones extra. Uno solo de esos hallazgos descartaría la clase sin tamaños internos. *Confianza alta dentro de la clase; la clase es una hipótesis.* No vale si se abre un cono.
3. **No hay partículas ligeras de «tamaño interno».** Quedan el dilatón, el axión y los campos con carga. *Simbólico, sin contar los campos girados.*

## 7. Correcciones y límites

- **Corrige a core-two, sección 1 y sección 4.** Dice que si el movimiento falta en un sector la dirección no puede ser espacio, y que la potencia de momentos continuos es la misma en todos los sectores. Solo es la misma dentro de cada grupo de sectores que se mezclan, y el par «sin girar» está solo. El cono es el contraejemplo. Su D = 4 no depende de eso. Su frase vale si «espacio» quiere decir espacio uniforme.
- **Matiza el encargo.** «Las que pueden llevar momento continuo son exactamente las quietas» es cierto con giro solo a la derecha. Con giro igual en los dos lados, no.
- El toro del apartado 3 se comprobó sin fotones constantes. Con ellos se sigue de que el giro no toca esa parte de la red.
- El salto mínimo es el del punto neutro. Con campos con carga encendidos cambia.
- Todo es a nivel árbol y un lazo, con supersimetría. Al romperla aparece una energía que sí depende del tamaño. No la he calculado.
- Fuentes: de Easther, Danos, Greene, Tseytlin–Vafa y Planck abrí el texto y leí las partes citadas. De Brandenberger–Vafa y Sakellariadou, solo el resumen.
- Ejecutado: `core_large.py` con sus comprobaciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10860 | Continuous conserved momentum exists exactly in the directions left unturned on both sides; a direction turned on one side only cannot have equal left and right continuous momentum | symbolic |
| R10861 | With a right-only turn, every direction that opens at infinite size within the neutral deformations is unturned: v - g v is purely right, so null vectors are fixed | symbolic |
| R10862 | A plane turned alike on both sides can be large but is a cone: the pair (0, 0) is its own modular orbit, so free motion there does not require it in the other sectors | symbolic |
| R10863 | Closing the unturned plane on a torus is consistent at every size: modular invariant, no change in the sector energies, no one-loop residue | symbolic, numerical (1e-15) for the torus sum |
| R10864 | Neutral free sizes are left directions x right unturned directions: 24 x 2 = 48 for the unturned plane and 0 for planes turned on the right only; they match the neutral massless states one to one | symbolic |
| R10865 | "Unturned" implies "can be large", not "is large": an initial expansion is an extra input | symbolic for the first half, heuristic for the second |
| R10866 | The meeting count 2 + 2 = 4 and 2 + 24/12 = 4 are independent; they allow 3 and 25, 9, 3 space directions at the three steps and agree only at the third | symbolic, with disputed literature on the dynamics |
| R10867 | With a fixed dilaton an isotropic gas of wound strings in d directions has acceleration proportional to -(d - 3) | symbolic |
| R10868 | At fixed heterotic coupling the unwinding probability per crossing in D = 4 is about g^2/(16 pi v), independent of size | heuristic |
| R10869 | Of the 192 neutral products left x right the turn keeps 4 (graviton, dilaton, axion) and 44 (22 photons), and none with a right turned index | symbolic |
| R10870 | The lightest motion in the turned directions has alpha' M^2/4 = 2/3 (norm 4/3 in the dual of E6), and 1 without left charge, at every value of the 48 sizes | symbolic |
| R10871 | The right halves of the six turned directions give no photon; the left halves are 6 of the 22 charges | symbolic |

**Siguiente paso exacto.** Buscar si las dos cuentas del 4 tienen una causa común. Pregunta concreta: en D = 4 el plano transversal a una cuerda tiene las mismas dimensiones que su superficie, 2 y 2. Ver si alguna condición de consistencia de la cuerda de R10804 (por ejemplo, el axión que la rodea o la carga de cruce de dos cuerdas enrolladas) exige esa igualdad y falla con 4 direcciones transversales. Si no falla, la coincidencia se queda en coincidencia.

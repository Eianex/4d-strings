# ORIGIN 9: ¿la materia con mano impide que crezcan los planos internos?

> **Nota (integración 36, 28 de diciembre de 2026).** Registrado como R8900 a R8915. **El criterio de este informe no elige D = 4.** «Cerrada» quiere decir solo **cerrada por clase**: mira una clase de campos cada vez. Astra lo objetó con un rayo propio (R2411, R2412), y [origin-10.md](origin-10.md) y [origin-11.md](origin-11.md) encuentran, en las tres cuerdas de la sección 4, caminos que mezclan clases y abren dimensiones (R8964, *heuristic*). R8913 entra como *numerical* y se lee junto a R8964. **Antecedente que faltaba:** la cuerda SU(9)² × U(1)² de D = 8 está publicada en arXiv:2406.00185 (R8970). Las 89 direcciones de R8914 son sin término FI; con él Astra excluye los 126 soportes de cinco letras.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R8900 a R8915, solo propuestas. Continúa [origin-7.md](origin-7.md) y `order6-hyper`. Un autor, sin revisar. Todo es a nivel de perturbaciones.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Cuerda heterótica cuyo lado derecho está hecho de bloques de orden 3 (sección 2); D cualquiera, par, de 2 a 10 | Un solo objeto: una red M de 4(14 − D) dimensiones con 3(10 − D)/2 copias de A₂ dentro | un modelo de ese tipo sin su red M | Es demostración |
| Lo anterior, D = 8, sin taquiones y con violación de C | **el plano se puede abrir siempre**, hasta D = 10 | una cuerda de D = 8 así con todas las clases cerradas | Sí: demostración con fermiones de orden 3; con orden 6 se apoya en dos cuentas exactas en 1868 redes. Ninguno |
| Lo mismo en D = 4 | **no** hay obligación: existen cerradas, con supersimetría y sin ella | – | Encontradas tres |
| «Cerrada» quiere decir «aislada» | **falso** | una cerrada con otra dirección plana | Sí, y **existe**: al menos 89 direcciones exactas en la primera |
| Cargas enteras y nivel de color impar | W → −W prohíbe μ, en cualquier red y con cualquier giro | color de nivel par | Sí, y **existe** a nivel 2 |

D = 4 no está en ninguna hipótesis. Sí está el tipo de lado derecho.

## Resultado

1. **Hay un criterio que separa D = 4 de D = 8 y que se enuncia sin mencionar D:** «la fuerza distingue partícula de antipartícula, no hay taquiones y ninguna clase de campos abre por sí sola un plano». Dentro de los bloques de orden 3, solo se cumple en D = 4.
2. **Es más débil que estar aislado.** Las cuerdas de D = 4 que lo cumplen tienen otras direcciones planas, que mezclan varias clases. No sé si llevan a más dimensiones.
3. **El enunciado fuerte, «materia con mano implica aislamiento», es falso** en D = 4 y en D = 8.
4. **En D = 8 la causa es falta de sitio.** La red M tiene ahí 24 dimensiones, y solo dos de las 24 redes pares de ese tamaño evitan el taquión. En D = 4 tiene 40 y hay de sobra.
5. **La relación del Higgs de order6-hyper no sabe de D.** Vale en toda red con color de nivel 1. Con color de nivel 2 falla.

Esto es una restricción, no un mecanismo que elija cuatro dimensiones.

## 1. Primer paso: la relación del Higgs en cualquier red

**La parte de las cargas enteras.** Llamo λ a la carga eléctrica sin su parte de color. Si λ vale un entero en todos los estados, la función que cuenta estados no cambia al sumar λ al potencial de carga. La simetría que intercambia los dos ciclos del toro convierte eso en otra cosa: el espectro no cambia al sumar λ a las cargas. Aplicado al fotón, la cuerda exige que L = λ² sea par. *Simbólico.* No hace falta red, ni dimensión, ni saber si el giro es simétrico.

**La parte de las anomalías.** Con color de nivel k₃ y fuerza débil de nivel k₂:

- L = k_Y/2 + k₂/2 + 2k₃/3
- con tres familias, **(3L − 5k₃) μ = (3L − 2k₃) t**. Con k₃ = 1 es la de order6-hyper.

Aquí t es la clase de W y μ la de la masa del Higgs. Para W → −W (N = 4, t = 2) y L par:

| nivel del color | clases de μ que quedan | |
|---|---|---|
| impar (1, 3) | 0 | la masa del Higgs está prohibida |
| par (2) | 0 y 2 | puede estar permitida |

*Simbólico; comprobado con todas las clases.* El caso par es el **contraejemplo**: M1 y los demás modelos con color a nivel 2 no heredan la protección. Vale para cualquier número de familias.

**¿Entra D?** No en la primera parte. En la segunda, solo porque W y las familias son de D = 4. No sirve de puente y seguí con la ruta 2.

**Por qué la ruta 2.** En la ruta 1 cada candidato tiene respuesta rápida, y ninguna señala D = 4:

| condición | ¿fuerza un giro distinto a cada lado? |
|---|---|
| cargas medidas y niveles exactos | no: hay modelos simétricos con ellas |
| ningún escalar sin masa aparte del dilatón | **sí, en toda D**: un giro igual en los dos lados deja siempre el volumen libre, porque la métrica es invariante. *Simbólico* |
| lo que dice el experimento | no llega a eso. MICROSCOPE (arXiv:2209.15487, leído el resumen) no ve violación del principio de equivalencia al nivel de 10⁻¹⁵. Limita escalares sin masa *acoplados de forma distinta a cada material*, no escalares en general. Y el dilatón queda siempre |
| tres familias y Higgs protegido | no: hay un vacío publicado con el espectro del Modelo Estándar y una simetría así (arXiv:1012.4574, leído el resumen; que su giro es simétrico lo digo de memoria) |

## 2. Un solo objeto para cada dimensión

**El lado derecho.** Tomo planos internos hexagonales con giros de 120°. En otros ejes, cada plano se convierte en tres piezas iguales. Una pieza admite cargas que son múltiplos de 1/√3. Con carga 1/√3 tiene peso 1/6. Con dos piezas cargadas el peso es 1/3, y con tres, 1/2:

- una pieza (1/6) o dos (1/3): taquión
- tres piezas (1/6 + 1/6 + 1/6 = 1/2): escalar sin masa

Son los mismos 1/6, 1/3 y 1/2 de la regla de partida. Aquí son pesos en la superficie de la cuerda, no espines.

**La red.** Las piezas son 3(10 − D)/2: nueve en D = 4, tres en D = 8. Cambio cada una por una red hexagonal A₂ del lado izquierdo. Sale una red M unimodular, con distancias positivas:

| D | 10 | 8 | 6 | 4 | 2 |
|---|---|---|---|---|---|
| dimensiones de M, 4(14 − D) | 16 | **24** | 32 | **40** | 48 |
| copias de A₂ dentro | 0 | 3 | 6 | 9 | 12 |

Fuerzas, materia y taquiones son vectores de M. M es par si el giro tiene orden 3 también sobre los fermiones, e impar si tiene orden 6. *Simbólico.* No conozco un estudio previo, pero tampoco lo he buscado: no afirmo novedad.

**Cuándo se abre un plano.** Una clase reúne los escalares con la misma parte derecha. Si contiene tres con cargas p₁ + p₂ + p₃ = 0, un *triángulo*, encenderlos por igual es una dirección plana. Es la prueba B de origin-7 a nivel 1, que tiene solución: el plano crece sin límite. Si no hay triángulos, ninguna combinación de esa clase es plana: existe un vector u con u·p = 1 para todos sus campos. Llamo **cerrada** a la cuerda sin triángulos en ninguna clase. *Simbólico.*

Una clase cerrada nunca contiene un campo y su carga opuesta (R8508). Cerrar pide materia con mano; el recíproco es lo que pruebo ahora.

## 3. D = 8: con mano y sin taquión, siempre se abre

**Orden 3 (M par, 24 dimensiones).** Hay 24 redes así, las de Niemeier. Un taquión es una raíz de M que toca una sola de las tres A₂.

1. Miro qué sistemas de raíces contienen A₂ sin esa raíz. Son A₂; A₅ y E₆ con dos dentro; A₈, E₆, E₇ y E₈ con tres.
2. Con E₆, E₇ y E₈ llenos, el plano derecho queda sin girar y no hay violación de C.
3. En la lista de Niemeier quedan **dos**: A₂¹² y A₈³. Dan SU(3)⁹ y SU(9)² × U(1)².
4. **Las dos tienen triángulos.** En la primera cada clase son 81 campos con 108 triángulos.

Los puntos 2 y 3 son *simbólicos*. El 1 está hecho por ordenador hasta A₁₂ y D₁₂; para rangos mayores uso que añadir raíces solo empeora. El recuento r = 54 + t + 15u + 81f (r raíces de las fuerzas, t taquiones, u y f dos tipos de vector) es la identidad que cumplen las raíces de esas redes, y coincide en todos los casos.

Hay algo más: en estas cuerdas los fermiones tienen las mismas cargas que los escalares. Por eso **cada acoplo de masa es un triángulo**. En D = 8, a orden 3, que la materia pueda tener masa y que el plano se abra son la misma cosa. *Simbólico y numérico.*

**Orden 6 (M impar).** No hay ninguna sin taquiones y con violación de C. El argumento compara dos números:

- sin taquiones, las raíces de M serían 110 como mucho
- la teoría de redes impares pide 128 como mínimo

Si M tuviera vectores de longitud 1, habría un taquión directamente.

El 128 es *simbólico*. El 110 sale de dos identidades entre recuentos que se cumplen, sin error, en 1868 redes de 120 tipos (*numérico*; la prueba dirigida repite doce). En un recorrido aparte de 7495 redes, ninguna carecía de taquiones.

**Los taquiones no son un detalle.** A orden 6 hay cuerdas de D = 8 cerradas, con mano y con acoplos de masa. Por ejemplo, con 180 escalares y 86 vectores taquiónicos. Sin la condición «no hay taquiones» el criterio falla.

**Otro lado derecho: media vuelta de un plano cuadrado.** Todo escalar viene con su carga opuesta en la misma clase, así que siempre se abre (*simbólico*). Solo escaparía una cuerda sin ningún escalar. No salió ninguna en 721.

## 4. D = 4: se puede cerrar

Aquí los planos giran con dos o tres giros de orden 3 independientes. Cambié solo el lado izquierdo, paso a paso. Todos los números son recuentos exactos.

| | a | b | c |
|---|---|---|---|
| supersimetría | N = 1 | **ninguna** | N = 1 |
| taquiones | 0 | 0 | 0 |
| clases, todas cerradas | 80 | 105 | 80 |
| fermiones de una mano | 320 | 352 | 318 |
| de ellos, sin pareja opuesta | 312 | 352 | 306 |
| acoplos de masa (con repeticiones) | 3904 | 4368 | 3656 |
| fuerzas no abelianas | SU(2)⁴ | SU(2)² | SU(3) × SU(2)³ |

- Las anomalías cumplen la ley de sumas en los tres (cociente 1/4 exacto).
- **c** tiene un doblete de quarks neto y color sin mano neta. No tiene tres familias y no busqué hipercarga. No es candidato a nada.
- **b** muestra que la supersimetría no es necesaria. Es la comparación justa con D = 8, donde nunca la hay.

*Numérico.*

**Los controles.**

| D | ¿violación de C? | ¿cerrada y sin taquiones? |
|---|---|---|
| 10 | no, por CPT | no hay planos |
| 8 | sí | **no** |
| 6 | no, por CPT | no la encontré en 5646 |
| **4** | sí | **sí** |
| 2 | no, por CPT | sí |

Las dos columnas a la vez, solo D = 4. La violación de C elimina 2, 6 y 10, y eso ya se sabía (R8300). **Lo nuevo es la casilla de D = 8**, que antes se descartaba por anomalías de los quarks. Ahora cae sin hablar de quarks.

## 5. Por qué eso no es estar aislado

En D = 4 con supersimetría, cada clase es un grupo de tres letras elegidas entre nueve. Un término de W tiene que cubrir cada letra una vez, o cuatro, o siete.

Tomo las clases escritas con solo cinco letras. Ningún término de W puede cubrir las nueve con ellas y un campo más. Entonces F = 0 a todo orden, sin calcular ningún coeficiente. Falta D = 0, que es una cuenta de cargas.

En el modelo **a** hay 126 grupos de cinco letras:

- en al menos 89 existe una dirección plana exacta
- en 31 no
- en el resto habría que mirar los generadores no abelianos

*Simbólico la regla, numérico el recuento.* En los otros dos modelos solo lo hice en **c**, que tiene al menos 72.

**Creo que es general con N = 1.** Quitando el giro de un plano queda una cuerda con el doble de supersimetría, y las 84 que salen de **a** tienen 74 grupos de campos de materia más que de fuerza. Sobran campos y siempre queda alguna dirección. *Argumento físico, no demostrado.*

Sin supersimetría (**b**) no lo sé: W no existe y no he calculado el potencial a segundo orden entre clases.

Además, **a** y **c** tienen una U(1) anómala. Su vacío real no es este punto. En **b** la suma de cargas tampoco es cero y habrá un potencial a un bucle.

## Lo que se cierra y lo que queda

- **Cerrado en negativo:** «mano implica aislamiento». No vale ni en D = 4.
- **Queda en pie, con sus hipótesis:** el criterio débil, que deja solo D = 4.
- **La causa es de tamaño.** La red de D = 8 es pequeña y su lista es finita. No veo en ello un principio que obligue a la naturaleza.

## Límites

- **Solo lados derechos de bloques de orden 3**, y la media vuelta del plano cuadrado en D = 8. Faltan los giros de 60° y 90° de un plano en D = 8: no son una red y este método no los toca. **Ahí está el contraejemplo que habría que buscar.**
- El lado izquierdo es una red. Los modelos con intercambio a la izquierda, como M1 y SU(3)⁷, no están cubiertos.
- «Abierta» usa la prueba de origin-7. En D = 8 el final es D = 10, porque la clase completa una red de D = 10 sobre un plano.
- Las direcciones de clases mezcladas en D = 8 no importan para el resultado: ya hay una de una sola clase.
- Los modelos de D = 4 salieron de una búsqueda guiada. Prueban que existen, no cuántos hay.
- No he usado ni recalculado lo de Astra (R2405, R2406).

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8900 | symbolic | *If every state has whole lambda charge, spectral flow by lambda is a symmetry of any modular invariant heterotic string, so L = lambda^2 is even: no lattice, twist or D is used* |
| R8901 | symbolic | *Any levels, three families: (3L - 5 k3) mu = (3L - 2 k3) t with L = k_Y/2 + k2/2 + 2 k3/3* |
| R8902 | symbolic | *Whole charges make W -> -W forbid mu when the colour level is odd; at colour level 2 the anomalies allow mu of the class of W* |
| R8903 | symbolic | *A twist equal on both sides always leaves the volume massless; no massless scalar except the dilaton forces an asymmetric twist in every D* |
| R8904 | symbolic | *Heterotic strings with right side made of 3(10 - D)/2 blocks of charge 1/sqrt3 are unimodular lattices of rank 4(14 - D) with A2^(3(10 - D)/2) inside* |
| R8905 | symbolic | *In such a string a scalar class is flat iff it contains p1 + p2 + p3 = 0 (or p, -p); otherwise u.p = 1 on the class for some u* |
| R8906 | symbolic | *D = 8, order 3: no tachyon and C violation leave only the Niemeier lattices A2^12 and A8^3 (SU(3)^9 and SU(9)^2 x U(1)^2), and both open to D = 10* |
| R8907 | symbolic | *D = 8, order 3: fermions and scalars have the same charges, so every mass coupling is a flat direction* |
| R8908 | numerical | *D = 8, order 6: no string without tachyons that violates C (at most 110 roots allowed, at least 128 needed; two count identities exact on 1868 lattices)* |
| R8909 | numerical | *D = 8, order 6: closed strings with C violation and mass couplings exist, all with tachyons* |
| R8910 | symbolic | *D = 8, half turn of a square plane: every massless scalar has its opposite charge in the same class* |
| R8911 | numerical | *D = 4: closed strings without tachyons and with C violation, one with N = 1 (312 net) and one without supersymmetry (352 net)* |
| R8912 | numerical | *D = 4: a closed N = 1 string with SU(3) x SU(2)^3, one net quark doublet and no net colour* |
| R8913 | symbolic | *C violation, no tachyon and no single class that opens a plane: within these right sides only D = 4 (uses R8908)* |
| R8914 | numerical | *Closed is not isolated: at least 89 of 126 sets of five letters of the first closed string have an exact flat direction (F = 0 to all orders by letters)* |
| R8915 | heuristic | *Every N = 1, D = 4 string of this type has a flat direction that mixes classes* |

R8913 debe quedar como `numerical`, porque depende de R8908. R8916 a R8919 quedan sin usar.

## Siguiente paso exacto

1. **Atacar R8913 en D = 8 con el giro de 90° o de 60° de un plano.** El lado derecho es fijo y pequeño, y el izquierdo pasa a ser una teoría de carga central 24 en vez de una red. Pregunta: ¿alguna sin taquiones, con violación de C y sin direcciones?
2. **Seguir una de las 89 direcciones mixtas** de **a** hasta lejos y ver si aparece una torre ligera. Decide si el criterio débil habla de verdad de dimensiones.
3. Demostrar las dos identidades de orden 6 con formas modulares, para que R8908 pase a `symbolic`.

## Cómo repetirlo

Prueba dirigida `scripts/origin9_test.py`: siete pruebas, medio minuto, con `-o addopts=`. Pasan. No corrí nada más, salvo `ruff`.

| programa | qué hace |
|---|---|
| `origin9_relation.py` | sección 1 |
| `origin9_frozen.py` | espectro por sectores a partir de giros y desplazamientos |
| `origin9_gamma.py` | la red completa, vecinos, recuentos |
| `origin9_eight.py` | la demostración de D = 8 |
| `origin9_half.py` | media vuelta en D = 8 |
| `origin9_walk.py` | la búsqueda en cualquier D |
| `origin9_mixed.py` | letras y direcciones mixtas en D = 4 |

Los dos motores dan los mismos números en D = 8. Datos: `data/origin9_models.json`, con las redes a (`D4_closed_a`), b (`D4_nosusy_closed`) y c (`D4_closed_quarks`).

**Líneas para el mapa.** Criterio «mano, sin taquiones y ninguna clase que abra un plano» — **abierto**: deja solo D = 4 entre los lados derechos de orden 3. «Mano implica aislamiento» — **descartado**: hay direcciones mixtas exactas. Relación del Higgs con color de nivel 2 — **descartada** como protección.

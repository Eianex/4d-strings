# ORIGIN 2: revisión del teorema «D = 4 desde los quarks» y de dónde sale

> **Nota de la integración 27 (27 de diciembre de 2026).** Corregido con [origin-review.md](origin-review.md) antes de registrar: con violación de P sola sobrevive también D = 10, no solo D = 6 (R8301), y los teoremas con color piden N_c ≥ 3 (R8300, R8302). D = 2, 6 y 10 caen por CPT, antes de hablar de formas modulares.

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8300 a R8313, solo propuestas. Revisa [origin.md](origin.md) (R8220 a R8230), que no escribí yo. Un autor, sin revisar.

## Veredicto

**El teorema se mantiene, con una hipótesis que hay que escribir y dos que sobran.** Es una restricción: dice en qué dimensiones caben nuestros quarks. **No es un mecanismo que elija cuatro dimensiones.**

- **Falta escribir:** si el color o la fuerza débil están a nivel 2 o más, hay que prohibir materia extra exótica de una sola mano, por ejemplo tripletes débiles con color. Sin eso hay un contraejemplo en D = 8, y sale de una cuerda sin taquiones. A nivel 1 la condición sale sola.
- **Sobran:** «nivel de color positivo» y «un solo campo B». En la cuerda heterótica perturbativa se deducen. También sobra «D par».
- **Punto débil:** el teorema usa que la fuerza débil distingue *partícula de antipartícula* (violación de C). Si solo se usara que distingue *izquierda de derecha* (violación de P), D = 6 no quedaría excluido. En D = 4 las dos cosas son la misma; en D = 6, no. Las dos están medidas, así que la conclusión vale.

**Hay una razón más honda, y es de teoría de números.** Las sumas de cargas de la materia sin masa son coeficientes de formas modulares cuspidales. Hay formas de peso 12 y de peso 16, y **no hay ninguna de peso 14**. De ahí sale:

1. En D = 8, cada doblete de quarks neto obliga a tener **doce tripletes de color netos**. En D = 4 obliga a que haya **cero**. Que el color no distinga manos es, en D = 4, una consecuencia, no un dato.
2. Un número neto de familias de SO(10), cinco planos de carga, **solo puede existir en D = 4**. No hace falta suponer el giro común.
3. El «+4» de «planos de carga = planos de espacio + 4» es 16 − 12: el salto entre esas dos formas.

**El 4 de μ = 4t no viene de la dimensión ni del intercambio de planos.** Es ((N_c + 1)/2)² con N_c = 3 colores. No depende del número de familias. Con cinco colores sería 9, también en D = 4.

## A. La revisión

Rehíce los pasos sin los programas de origin.md. Solo reutilicé sus listas de cargas en una comprobación, señalada abajo.

### A1. Partícula y antipartícula en cada D

Una partícula sin masa tiene D − 2 direcciones transversales. Su espín es una representación de las rotaciones de esas direcciones. CPT dice que cada partícula viene con otra de cargas y espín conjugados. Entonces las cargas de un espín dado pueden no ser iguales a sus conjugadas **solo si ese espín no es igual a su conjugado**. Eso pasa solo cuando D − 2 es 2, 6, 10…, o sea D = 4, 8, 12…

- **D impar entra en el mismo argumento.** Hay un solo espinor y es igual a su conjugado. Por tanto queda excluido. origin.md lo dejaba sin estudiar. *Symbolic*, para espacio plano sin bordes.
- **D = 2 y D = 10** quedan excluidos igual que D = 6.

**El ataque que más se acerca a romperlo.** «La fuerza débil no ve al quark derecho» y «no ve al antiquark izquierdo» son en D = 4 la misma frase, por CPT. En D = 6 se separan:

| | quark de mano + y de mano − distintos (P) | partícula y antipartícula de igual mano distintas (C) |
|---|---|---|
| D = 4, 8 | posible | posible |
| D = 6, 10, 2 | **posible** | imposible |

En D = 6 una familia con Q, L de una mano y u, d, e de la otra existe y su anomalía se cancela (lo confirmo a mano: niveles 3, 1, 3). Así que el teorema descansa en la forma C del dato. origin.md la usa, pero no avisaba de que elegir la otra cambia el resultado.

### A2. D = 8

Notación: k₂ es el nivel de la fuerza débil; N, el número neto de dobletes de quarks; A₃, el número neto de tripletes de color contando toda la materia; F₃ y F₂, los campos de color y débil; p₁, la parte de la gravedad.

La anomalía tiene grado 5. Su parte sin cargas U(1) y con un cubo de color es

    N · tr F₃³ tr F₂² / 12  −  (A₃/144) · p₁ tr F₃³  +  (A₃/144) · tr F₃² tr F₃³

(el último término, con color solo en tripletes). El campo B aporta (p₁ − k₃ tr F₃² − k₂ tr F₂²) · X. El término con p₁ fija X = −(A₃/144) tr F₃³. Comparando el otro:

    A₃ · k₂ = 12 · N

**Esto es más fuerte que R8221.** Vale con cualquier materia extra, neutra, oculta o con color, si N cuenta cada representación con su peso (cúbico del color por índice débil). Si el color no distingue manos, A₃ = 0 y entonces N = 0. *Symbolic.*

**¿Puede compensarlo otra materia?**

| intento | ¿funciona? |
|---|---|
| singletes, materia oculta, leptones | no: no llevan a la vez color y fuerza débil |
| más tripletes y dobletes de color | no: es la misma ley, 12 por cada uno |
| U(1) o axiones | no: el término no contiene ningún U(1) |
| **exóticos**: 4 (3,2) + (3̄,3) + 5 (3̄,1) | **sí**: N = 4 observable, tripletes netos 0, anomalía 0 (*symbolic*) |

El último es un contraejemplo de teoría de campos. **Y ese mismo conjunto está dentro de una cuerda:** la de D = 8 sin taquiones, SU(9) × SU(9) × U(1)². Se toma como color la diagonal del SU(3) de un SU(9) y el conjugado del otro, y como fuerza débil la diagonal de dos SU(2) del primero. El contenido neto con color es exactamente 4 (3,2) + (3̄,3) + 5 (3̄,1), salvo conjugar. *Numerical*, exacto en enteros.
**Los escalares sin masa de ese modelo permiten la ruptura.** Son 84, 84′ y tres (9,9). Con valores genéricos de los que respetan el grupo buscado, de SU(9)² queda exactamente SU(3) × SU(2), dimensión 11, con el color a nivel 2 y la fuerza débil a nivel 3, repartida entre los dos SU(9). El contenido neto con color sigue siendo el mismo conjunto. A nivel débil 2, con el reparto del párrafo anterior, no basta: queda un grupo mayor, de dimensión 18. *Numerical*, solo teoría de grupos.
Lo que falta es dinámico: no he calculado el potencial, así que no sé si esos valores son un mínimo.

Un (3̄,3) sin masa pide nivel débil 2 o más, y un sextete de color pide nivel de color 2 o más (cuenta de pesos conformes). **Nuestros modelos A₂³ tienen niveles 2 y 2, así que ahí la hipótesis hace falta.** No se ha observado materia así.

**¿Hay más campos que cancelen?** Repasé los que da un toro.

- *B con una pata dentro.* Son vectores de U(1). No producen un factor nuevo con tr F₂².
- *Vectores de la métrica interna.* Van con corrientes del lado derecho. Con una corriente así el recuento con signo es cero y no hay materia de una sola mano.
- *Un segundo B, o un campo de cuatro índices, que en D = 8 es su dual.* Sí bastaría. En la cuerda heterótica perturbativa no existe: el único B sin masa sale de una dirección izquierda y una derecha del espacio.
- **Resquicio real:** otras cuerdas (cinco-branas, F-teoría, orientifolds de tipo II) pueden tener varios. No están cubiertas.

La cancelación de anomalías con un solo factor está probada para cualquier teoría interna, no solo geométrica (Schellekens y Warner 1987, Lerche y otros 1988; lo he leído citado en arXiv:2108.13542, sección 1.2, no en los originales).

### A3. Comprobaciones

- En los modelos de D = 8 miré 10 800 parejas (SU(3), SU(2)) elegidas dentro del grupo gauge. **A₃/N = 12 en todas las que tienen N ≠ 0.** Son parejas dentro de diez clases de modelos, no modelos independientes. En D = 6, N = 0 siempre. En D = 4, A₃ = 0 siempre, con N hasta 36. *Numerical*; usa las cargas de `origin_strings.py`.
- El contraejemplo SU(9)² de D = 8 queda explicado. Tiene tres dobletes por los 3 (9,9), y 9 + 27 = 36 = 12 · 3 tripletes netos. **Es quiral justamente porque su color lo es.**

## B. La razón: qué formas modulares existen

**La idea.** El recuento de estados de la cuerda con signo, + para una mano y − para la otra, es una función φ(τ, z). Aquí τ describe el toro que barre la cuerda y z mide las cargas. La supersimetría de la superficie de la cuerda la hace holomorfa. Eso no exige supersimetría en el espacio.

Multiplico por Δ, la forma modular de peso 12, y desarrollo en potencias de z. El coeficiente de grado n contiene la suma de las n-ésimas potencias de las cargas de los estados sin masa. Es una forma de peso

    w = 13 − D/2 + n

salvo términos con E₂, que siempre vienen con el factor de los niveles. Esos términos *son* el mecanismo del campo B. Que el peso de φ sea −(D − 2)/2 está en arXiv:2005.10837, sección 4.1.

El único estado con el nivel más bajo es el vacío, sin carga. Por eso, para n > 0, la forma empieza en q: es **cuspidal**. Formas cuspidales hay en los pesos 12, 16, 18, 20… y en ninguno más bajo. **En el 14 no hay.**

| D | cargas complejas a igual mano | suma lineal (n = 1) | suma cúbica (n = 3) | suma quinta (n = 5) | ¿dobletes de quarks con color neutral en manos? | ¿familias netas de SO(10)? |
|---|---|---|---|---|---|---|
| 2 | no | peso 13: cero | peso 15: cero | peso 17: cero | no | no |
| **4** | **sí** | **peso 12: libre** | **peso 14: cero** | **peso 16: libre** | **sí** | **sí** |
| 6 | no | peso 11: cero | peso 13: cero | peso 15: cero | solo en el sentido P | no |
| 8 | sí | peso 10: cero | peso 12: libre | peso 14: cero | no: 12 tripletes por doblete | no |
| 10 | no | peso 9: cero | peso 11: cero | peso 13: cero | no | no |

«Cero» se refiere a la parte que no arregla el campo B. Los pesos impares se anulan por CPT.

**Cómo leerla.** En D dimensiones, la primera suma libre es la de grado D/2 − 1, el número de planos de espacio. En D = 4 es la lineal, que solo ven los U(1): por eso los grupos no abelianos quedan equilibrados. En D = 8 es la cúbica, y por eso el color se vuelve quiral.

**Dos enunciados sin mencionar datos de D = 4.**

- **Teorema 1.** En todo vacío heterótico perturbativo con 2 ≤ D ≤ 10: si un factor simple no distingue manos (A₃ = 0) y hay un número neto de bifundamentales suyas con otro factor (N ≠ 0), entonces D = 4. *Symbolic*, apoyado en los trabajos citados.
- **Teorema 2.** Si el número neto de **16** de SO(10), a nivel 1 o 2, no es cero, entonces D = 4. La suma quinta pide peso 18 − D/2, y de 13, 14, 15, 16 y 17 solo el 16 tiene forma cuspidal. Lo mismo vale para el **27** de E₆, a nivel 4 o menos. *Symbolic*. A niveles más altos hay otras representaciones que pueden compensar.

**Comprobado con código nuevo**, que calcula φ hasta orden q³ desde las redes: 13 modelos en D = 8, 6 y 4. Todos los coeficientes hasta grado 7 son las formas del peso previsto, con error relativo menor que 10⁻¹¹. En el modelo E₆ de D = 4 la suma quinta es q + 216 q² + …, la única forma de peso 16. *Numerical.*

**Qué no dice.** La inexistencia del peso 14 elige D = 4 *una vez que se pide esa materia*. No dice que la cuerda tenga que tener esa materia, ni prefiere D = 4 por energía o estabilidad.

## C. El giro común

**De dónde sale el 4.** Cada plano aporta ½ · (½)² = 1/8 a la energía de un espinor. Para no tener masa hay que llegar a 1 por la izquierda y a ½ por la derecha. Si la parte interna es la misma en los dos lados, los planos de carga menos los de espacio son

    8 · (1 − ½) = 4

El 1 y el ½ son las energías de vacío de la cuerda bosónica (24/24) y de la supercuerda (12/24). En rangos es 24 − 12 − 8 = 4: los 12 de diferencia menos los 8 planos de E₈, que no cuentan en la simetría modular. *Symbolic.*

**Una forma sin copiar el giro.** Sean m planos de carga con espinores netos a nivel 1 y n = D/2 − 1 planos de espacio. El peso es 12 + m − n, así que

    m − n puede ser 0, 4, 6, 8…, pero no 2

Con cinco planos de carga, n tiene que ser impar: n = 1 da 4, permitido, y n = 3 da 2, prohibido. **Cinco planos dan D = 4 sin giro común.** Esta regla contiene de una vez R8223, el valor +4 de R8230 y el teorema 2.

**¿Es natural la hipótesis?** Es una elección para el modelo entero, pero no para su recuento quiral. Con m = n + 4 la forma de peso 16 es única, así que el recuento es siempre N veces (espinor de carga) × (E₈), como si el giro se hubiera copiado. *Symbolic.* El espectro completo no tiene por qué parecerse.

**El número de familias no entra.** N es un coeficiente libre delante de esa forma.

**Pruebas.**

- **M1 (551D40AD725A), dos copias de cinco planos: no.** Intercambiar dos juegos de cinco planos necesita al menos cinco direcciones que cambien de signo. El giro izquierdo de M1 tiene **cuatro**. Además, 4/3 de los 5/3 de la hipercarga están en bloques que no se intercambian. *Symbolic* sobre los datos guardados.
- **Los 400 modelos A₂³ guardados:** 311 fallan por la hipercarga. Los otros 89 pasan los dos recuentos, que son necesarios y no suficientes; no los he mirado uno a uno.
- **Color a nivel 1:** los modelos de D = 4 con SU(9) tienen dobletes de quarks netos sin que su giro sea el copiado. Ahí manda el teorema 1.

## D. De dónde sale el 4 de μ = 4t

E1 está en `relations.md` (rama `m2-exact`, R8240): con tres familias masivas y sin parejas ligeras, la carga de μ = H_u + H_d es cuatro veces la de W, que se llama t. Repetí la cuenta con N_c colores, N_g familias y niveles libres. *Symbolic*, identidad exacta.

E1 es «anomalía eléctrica = r × (anomalía de color)», con r = (k₂ + k_Y)/(2k₃). Cada pieza:

| pieza | aporta |
|---|---|
| gluinos | N_c · t |
| gauginos W⁺, W⁻ | + t |
| Higgsinos cargados | μ − t: **la t cancela la de los W** |
| quarks up: N_c · q_u², con q_u = (1 + 1/N_c)/2 | r₀ = (N_c + 1)²/(4 N_c), que es 4/3 para tres colores |
| familias con masa | se cancelan si r = r₀ |

Queda μ = r₀ · N_c · t = ((N_c + 1)/2)² · t. **Para tres colores, 4 = 3 · 4/3:** tres por los gluinos y 4/3 por la carga del quark up con la unificación habitual, k_Y/k₂ = 5/3.

| cambio | factor |
|---|---|
| número de familias, con r = 4/3 | no cambia: 4 |
| N_c = 1, 2, 3, 4, 5 | 1, 9/4, **4**, 25/4, 9 |
| otros niveles, N_c = 3 | 3r / (1 + N_g (r − 4/3)): ya depende de las familias |
| normalizar de otro modo t o las raíces | μ/t no cambia |
| parejas extra ligeras | se suman sus términos ε |

El 4 es un cuadrado porque la carga del up entra al cuadrado: (N_c q_u)² = 2². Ese 2 es la carga de tres quarks up juntos. **No tiene relación conocida con 2 × 2 planos.**

**La dimensión.** t es la carga de W, y W es propio de D = 4 con supersimetría mínima. La anomalía de E1, dos fuerzas y una carga, es la de grado 3, también de D = 4. En D = 6 u 8 no hay E1 que comparar. El único puente es indirecto: cinco planos de carga son tres de color y dos débiles, y cinco planos netos piden D = 4. Pero el factor lee el 3, no D.

**¿Lo ata el intercambio de planos? No.** Controles:

- El intercambio no aparece en ninguna hipótesis de E1. Solo entran el espectro y los cocientes entre niveles. Con niveles (1, 1, 5/3), sin bloques intercambiados, la cuenta da el mismo 4 que con (2, 2, 10/3).
- La anomalía es universal también en los 20 modelos de D = 4 a nivel 1 de origin.md, que no intercambian nada. Eso comprueba la parte continua de la hipótesis. No he leído la carga t en ninguno de ellos, así que falta el control completo con espectro.
- La construcción que sí toca los planos es otra. Intercambiar dos planos internos derechos cambia el signo de W: entonces 2t = 0, y por tanto 4t = 0. Eso afecta al **orden de t**, no al coeficiente 4.
- Tampoco ahí el intercambio es necesario. En las listas de tres familias, W → −W sale de la **media vuelta de un solo plano**, y el intercambio nunca conserva el marco del Modelo Estándar (`local-plane-exchange.md`).
- 4t = 0 sigue siendo solo una condición: no protege por sí misma al Higgs.

**El 4 depende incluso de la pregunta.** Si las cargas de las familias respetan SU(5), comparar solo color y débil da μ = (N_c − 1) t = 2t. Es la ecuación 2.8a de arXiv:1102.3595, escrita allí como «4» porque W tiene carga 2.

## Impuesto y deducido

| se impone | se observa | se deduce |
|---|---|---|
| cuerda heterótica perturbativa, espacio plano, 2 ≤ D ≤ 10 | C violada por la fuerza débil; color igual en las dos manos; N ≠ 0 | D = 4, también frente a D impar |
| niveles 1, **o** ausencia de exóticos de una sola mano | ninguno visto | un solo B; el signo del nivel no importa |
| – | una familia como 16 de SO(10), si se quiere | D = 4 sin más datos ni giro común |
| – | tres colores, k_Y/k₂ = 5/3 | el 4 de μ = 4t |

## Correcciones a origin.md

| ID | veredicto |
|---|---|
| R8220 | se mantiene. Añadir la hipótesis de exóticos a nivel 2 o más; decir que usa C y no P; quitar k₃ > 0 y «D par» |
| R8221 | se mantiene; lo sustituye la ley A₃ k₂ = 12 N, válida con cualquier materia extra |
| R8222 | se mantiene; D = 6 rehecho a mano |
| R8223, R8230 | se mantienen; son casos de la regla de pesos 12 + m − n |
| R8224, R8225 | se mantienen; seis modelos de D = 8, incluido SU(9)², tres de D = 6 y cuatro de D = 4 rehechos con otro código |
| R8226 | no revisado |
| R8227 | en parte probado: la paridad de los pesos es CPT |
| R8228, R8229 | se mantienen. La hipótesis del giro común no hace falta para «cinco planos → D = 4» |

## Límites

- Es una restricción sobre qué materia cabe, no una selección dinámica de D = 4.
- La parte B usa que la función φ es holomorfa: teoría interna compacta y sin corrientes derechas. La cancelación general con un solo B la tomo de la bibliografía.
- No cubre cuerdas no perturbativas ni de tipo I o II, ni paredes o bordes donde vivan fermiones.
- Los pesos 12, 14 y 16 son matemática conocida, y el uso del género elíptico para anomalías es de 1987. **No afirmo que la lectura por dimensiones sea nueva**: no he hecho una búsqueda exhaustiva, y los originales de 1987 y 1988 no los he abierto.
- El contraejemplo de niveles altos sale de la cuerda SU(9)² de D = 8 por ruptura con sus propios escalares. Es teoría de grupos: el potencial, que sin supersimetría recibe correcciones, no está calculado. Tampoco he contado qué U(1) quedan.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8300 | symbolic | *Review of R8220: it stands for every D from 2 to 10, odd included, with one added hypothesis (no net chiral exotic coloured matter when the colour or weak level is 2 or more); one B field and a positive colour level are not needed as hypotheses* |
| R8301 | symbolic | *R8220 rests on C violation: with P violation alone D = 6 survives, where charges differ between hands but not between particle and antiparticle of one hand* |
| R8302 | symbolic | *In a perturbative heterotic vacuum in D = 8 the net cubic index of colour is A3 = 12 N / k2, N the net number of quark doublets, whatever the extra matter; in D = 4 A3 = 0* |
| R8303 | numerical | *A3 = 12 N in every colour and weak pair read in the ten Z3 classes of D = 8, N = 0 in D = 6 and A3 = 0 in D = 4* |
| R8304 | symbolic | *Field-theory counterexample in D = 8: 4 (3,2) + (3b,3) + 5 (3b,1) has no net triplet and no colour or weak anomaly* |
| R8313 | numerical | *The tachyon-free SU(9)^2 x U(1)^2 string in D = 8 has massless scalars whose generic invariant vevs leave exactly SU(3) x SU(2) of SU(9)^2, at levels 2 and 3, with net coloured matter 4 (3,2) + (3b,3) + 5 (3b,1): above level 1 the hypothesis on exotics is needed; the potential is not computed* |
| R8305 | symbolic | *The degree-n charge sum of massless chiral matter in D dimensions is, up to Green-Schwarz terms, a cusp form of weight 13 - D/2 + n; the missing weight 14 kills cubic sums in D = 4 and quintic sums in D = 8* |
| R8306 | numerical | *The index of 13 Z3 models in D = 8, 6 and 4 has the predicted weights through degree 7 and order q^3* |
| R8307 | symbolic | *A non-zero net number of 16 of SO(10) at level at most 2, or of 27 of E6 at level at most 4, exists in a perturbative heterotic vacuum with D <= 10 only for D = 4* |
| R8308 | symbolic | *Net spinors of m charge planes at level 1 need m - n = 0, 4, 6, 8, ... with n space planes, never 2; for m = n + 4 the chiral index is N times that of the copied turn* |
| R8309 | symbolic | *The 4 in charge planes = space planes + 4 is 8 (1 - 1/2), the difference of the left and right zero-point energies in units of a plane* |
| R8310 | symbolic | *551D40AD725A is not an exchange of two sets of five charge planes: its left twist has four eigenvalues -1, and 4/3 of y^2 = 5/3 lies in fixed blocks; 311 of 400 stored models fail the second count* |
| R8311 | symbolic | *The factor of mu = 4 t is ((N_c + 1)/2)^2, independent of the number of families when k_Y/k_2 has its unified value; it is 4 because there are three colours* |
| R8312 | heuristic | *Exchange of two right internal planes can give 4 t = 0 but does not set the factor 4; it is neither necessary nor found with the Standard Model frame in the three-family lists* |

## Siguiente paso exacto

El resquicio de los exóticos queda cerrado por observación, no por teoría: si el recuento neto de exóticos fuera cero, la ley daría N = 0. Por tanto en D = 8 siempre sobra alguno, y un exótico neto no puede tomar masa mientras se conserven el color y la fuerza débil. No se ve ninguno.

1. **El otro resquicio: varios campos B.** Buscar un vacío de D = 8 con dos campos B y materia de una sola mano, en orientifolds de tipo II con D-branas sobre un toro. Primera cuenta: escribir los acoplos de C₂, C₄ y C₆ a las branas y ver si I₁₀ admite dos factores con A₃ = 0 y N ≠ 0. Si existe, el teorema es propio de la cuerda heterótica perturbativa.
2. **Lo que ninguna anomalía contesta:** por qué la cuerda preferiría materia con N ≠ 0. Sin eso, D = 4 sigue siendo una condición de compatibilidad y no un resultado de la dinámica.

## Cómo repetirlo

`scripts/origin2_weights.py` (pesos y formas, unos 3 s), `scripts/origin2_checks.py` (ley del 12, contraejemplo, factor 4, planos, 17 s), `scripts/origin2_breaking.py` (la ruptura en D = 8, 15 s) y la prueba dirigida `scripts/origin2_test.py`: siete pruebas, pasan en unos 15 s con `-o addopts=`. No corrí nada más, salvo `ruff`.

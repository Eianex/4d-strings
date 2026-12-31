**Qué se ha construido:** nuestro mundo sobre tres-branas en un punto girado un tercio, y su ampliación con tres giros de un tercio (orden 27), donde cada familia tiene su propia fuerza débil derecha.
**Qué elección cambia:** ninguna de las cuatro plazas pasa todavía a esta construcción. En el punto de un tercio, las fuerzas piden supercompañeras y fuerza derecha a 300 GeV, y eso está excluido. En el de orden 27 se juntan con ambas a 2,5 × 10⁶ GeV, sin ajustar ninguna masa más. Pero el top sale a unos 260 GeV y el protón queda en peligro.
**Qué es nuevo y qué es comprobación:** no he encontrado publicados la regla que fija la escala sin saber la de la cuerda, los doce acoplos con un solo quark pesado, ni la versión de orden 27 con sus fuerzas y sus dos fallos (búsqueda corta). Conocido: el contenido del punto de un tercio, sus cocientes de fuerzas, las masas (m, m, 0), la carga bariónica y los flujos.

# build-brane3: nuestro mundo en tres-branas, en un punto girado un tercio

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17910 a R17929, solo propuestas. Un autor, sin lector. Programas (segundos cada uno): [fuerzas](../scripts/build_brane3_forces.py), [quarks](../scripts/build_brane3_quarks.py), [orden 27](../scripts/build_brane3_27.py), [flujos](../scripts/build_brane3_flux.py). Salidas: [fuerzas](../data/build_brane3_forces.txt), [quarks](../data/build_brane3_quarks.txt), [orden 27](../data/build_brane3_27.txt), [flujos](../data/build_brane3_flux.txt).

## 1. La página corta

**Paso 1. El objeto.** Una tres-brana es una hoja que llena nuestro espacio. La gravedad son cuerdas cerradas y va por todas partes. La materia son cuerdas abiertas, con los extremos en las hojas. Pongo las hojas en un punto en el que los tres planos interiores giran un tercio de vuelta. *Hay tres familias porque hay tres planos.*

**Paso 2. Lo que el punto fija.** La intensidad de una fuerza se mide con 1/α: cuanto mayor, más débil. En el punto, a la escala de la cuerda, 1/α vale X para el color, X para la fuerza débil y (11/3) X para la hipercarga. X es el único número libre.

**Paso 3. La prueba.** Tomo la combinación

  S = 1/α(hipercarga) − 3/α(débil) − (2/3)/α(color).

En la cuerda vale (11/3 − 3 − 2/3) X = 0. Hoy, con las fuerzas medidas, vale 3,96. Hay que ver si algo la lleva de 3,96 a 0.

- *Solo con nuestras fuerzas:* no hay solución con ninguna escala.
- *Con una fuerza débil derecha y tres familias:* por encima de las supercompañeras S no cambia nada, porque 7 − 9 + 2 = 0. Toda la bajada la hacen las partículas conocidas. *Por eso la escala m sale sola, sin saber dónde está la cuerda:* m = 300 GeV.

A 300 GeV no están: el LHC excluye gluinos hasta 2300 GeV y bosones derechos hasta 6400 GeV, en los casos que se buscan. Con todo por encima de esos límites, a S le sobra casi un 10 % de la hipercarga.

**Paso 4. Los quarks.** Los tres planos se acoplan con el producto antisimétrico ε. Una matriz antisimétrica de 3 × 3 da siempre dos masas iguales y una nula: top = charm. He buscado qué otros acoplos de los tres planos dejan *uno* solo. Son exactamente doce. En los doce el top puede ir solo, pero apenas se mezcla con las otras familias: 0,0002 frente al 0,041 medido.

**Paso 5. Un punto con más treses.** Un tercio de vuelta es un giro de orden 3. Añado otros dos: uno que gira los planos de forma desigual y otro que los permuta. Son 3 × 3 × 3 = 27 operaciones. Las tres familias siguen, los cocientes X, X y (11/3) X también. Cambia una cosa: *la fuerza derecha se parte en tres, una para cada familia,* y cada familia tiene su propio Higgs.

| | un tercio | orden 27 |
|---|---|---|
| Fuerza derecha | una | tres, una por familia |
| S por encima de m | quieta | baja: pendiente −12 |
| Escala m | 300 GeV, excluida | 2,5 × 10⁶ GeV |
| Escala de la cuerda | 4 × 10¹¹ GeV | 9 × 10¹² GeV |
| Quarks a primer orden | dos iguales y uno nulo | uno por cada Higgs que quede ligero |

*Si solo queda ligero el Higgs de una familia, solo esa familia pesa a primer orden: su top y su bottom.* Es una razón, no un ajuste. Falta explicar por qué queda uno solo.

**Paso 6. Dónde se rompe.** Tres sitios, del más firme al menos.

1. **El top pesa demasiado.** Su acoplo no es libre: es √2 veces el de la fuerza. Al bajar, la fuerza derecha, ya fuerte, lo agranda. Salen unos 260 GeV, no 173. Para arreglarlo habría que empezar con un cuadrado veinte veces menor.
2. **El protón.** En el punto de un tercio, los efectos que rompen el número bariónico lo cambian de tres en tres, porque actúan sobre las tres familias a la vez. El protón está a salvo. Con una fuerza por familia lo cambian de uno en uno. La fuerza de la primera familia tendría que romperse por encima de unos 10⁹ GeV.
3. **La mezcla** entre familias vuelve a salir casi nula en el punto exacto.

**Paso 7. La intensidad.** Unos flujos, que son números enteros, pueden sujetar X sin fuerza oculta. Pero X no sale: se elige el entero. En el seis-dónut que conserva el giro hacen falta 208 unidades de carga y caben 32.

*Regla que queda: el 3 que hace iguales las fuerzas de las tres familias hace iguales dos quarks y protege al protón. Al separar las familias se arregla lo primero y se pierde lo segundo.*

## 2. Impuesto, tomado y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Contenido en ℂ³/ℤ₃, cociente 1 : 1 : 11/3 | tomado | *literature* (hep-th/0005067) |
| Un solo m para supercompañeras y fuerza derecha | **impuesto** | – |
| S no corre; m sin M_s | deducido | *symbolic* a un lazo, *numerical* a dos |
| Masas (m, m, 0) | tomado | *literature* |
| Doce acoplos con rango uno | deducido | *symbolic* (bases de Gröbner) |
| V_cb ≤ 2 × 10⁻⁴ | deducido | *heuristic* a mano, *numerical* con búsquedas cortas |
| Rangos (3; 2; 2, 2, 2) en orden 27, siete-branas sobre los tres planos | **impuesto** | anomalías comprobadas; carga compacta no |
| Intensidad de cada nudo ∝ dimensión de su representación | tomado | *literature* (hep-th/9803015) |
| m = 2,5 × 10⁶, M_s = 9 × 10¹² GeV | deducido | *numerical*, dos lazos |
| Top de 260 GeV | deducido | *numerical*, corrida final a un lazo |
| Protón en peligro en orden 27 | deducido | *heuristic*: solo el exponente |

**Números que entran y salen.** Entran tres: m, M_s y X. Salen tres: las fuerzas medidas. *No es una predicción de las fuerzas.* La prueba es que m caiga donde puede estar. En un tercio falla; en orden 27 pasa. El top es la primera prueba de verdad de orden 27, y no la pasa.

## 3. Las fuerzas (R17910 a R17914)

Convenio: 1/α cambia en −b/2π por cada factor e de energía. S usa b_Y − 3 b₂ − (2/3) b₃.

| Contenido | pendiente de S | pendiente de 1/α₂ − 1/α₃ |
|---|---:|---:|
| Partículas conocidas | 21 | 23/6 |
| Nuestras fuerzas, supercompañeras, 3 parejas de Higgs | 6 | 6 |
| Lo mismo con una pareja de Higgs | 10 | 4 |
| Fuerza derecha, 3 bidobletes | **0** | 6 |
| … más 3 parejas de tripletes de las siete-branas | 0 | 3 |
| … más una pareja de dobletes derechos | 2 | 6 |
| … más una pareja de dobletes izquierdos | −2 | 7 |

- **Nuestras fuerzas:** todas las pendientes son positivas. S = 0 llegaría como mucho a 6 TeV, cuando 1/α₂ − 1/α₃ sigue cerca de 17.
- **Fuerza derecha:** 21 ln(m/M_Z) = 2π × 3,96, m = 298 GeV; M_s = 5,6 × 10¹¹ GeV, X = 20,0. A dos lazos, con el acoplo de los quarks igual a g en M_s: 297 GeV, 4,1 × 10¹¹ GeV y X = 20,0. Con α₃ = 0,1180 ± 0,0009: de 293 a 301 GeV.
- **Los tripletes** mueven M_s de 10¹¹ a 10¹⁹ GeV y m se queda entre 297 y 303.
- **Más alto no cabe:** con m = M_R = 1, 2 y 5 TeV a dos lazos, S acaba en −4,1, −6,4 y −9,4. Con m = 2 TeV y M_R = 5 TeV, a un lazo, −7,8.
- **Comparación con lo publicado.** El artículo de 2000 obtiene 0,231 con M_R ≈ 1 TeV y supercompañeras desde M_Z. Lo reproduzco: S = 0,15. En 1304.0022 M_R = 10 TeV con una pareja de Higgs: a un lazo me queda S = −3,5.
- **Qué lo arreglaría:** dobletes izquierdos de más sin sus parejas derechas. Con dos, m = 4,9 TeV; con tres, 11 TeV. Es elegir un entero.

## 4. Los quarks en el punto de un tercio (R17915 a R17919)

**4.1.** Con W = Σ f_abc Q_a H_b q_c, la forma compatible con las simetrías de orden 3 es f = p (123 + 231 + 312) + q (132 + 213 + 321) + r (111 + 222 + 333). En el punto, p = −q y r = 0. *Los otros siete acoplos cúbicos simétricos no los he mirado.*

**4.2. Doce puntos.** La matriz M(H) tiene rango uno para algún H solo en (1:0:0), (0:1:0), (0:0:1) y los nueve con p³ = q³ = r³. En cada uno hay tres direcciones del Higgs. Los programas lo comprueban con los nueve menores. Por lo que recuerdo, son los doce valores en los que el espacio no conmutativo asociado degenera; no lo he contrastado con la fuente.

**4.3. Remedios conocidos, uno a uno.**

| Efecto | ¿Un solo quark pesado? |
|---|---|
| Torsión discreta, con un Higgs en un plano | no: \|q/p\| = 1 da (m, m, 0) |
| Tamaños distintos de los planos, iguales para Q y q | no: A ε Aᵀ sigue siendo antisimétrica |
| Tamaños distintos, y distintos para Q y q | sí, apretando unas 17 veces cada uno en planos opuestos: elección |
| Versión no conmutativa | solo a menos de 0,004 de uno de los doce: elección, y con V_cb diminuta |
| Flujos que respetan el equilibrio de las tres-branas | no dan términos blandos a primer orden (hep-th/0311241) |
| Punto dP1 | (0, m, M), con m/M = valor de un campo. Publicado. Tiene cuatro nudos y no es un cociente por un giro: creo que otro cociente de fuerzas queda libre (*heuristic*) |

**4.4. Mezcla.** Cerca de (0:0:1), M es casi diagonal y sus tres masas son los tres Higgs. Fuera de la diagonal hay p y q, que m_c/m_t obliga a ser menores de 0,004. V_cb sale del orden de 0,004 × m_s/m_b ≈ 10⁻⁴. Dieciséis búsquedas dan 1 a 2 × 10⁻⁴, o bien familias cambiadas con V_ub = 1. El ángulo de Cabibbo sí cabe. 1304.0022 ya dice que la mezcla no sale porque up y down comparten acoplo.

## 5. El punto de orden 27 (R17920 a R17926)

**5.1. El grupo.** Δ(27): (1, w, w²) sobre los planos, su permutación, y su producto conmutado, que es el giro de un tercio. Tiene dos representaciones de dimensión 3 y nueve de dimensión 1. Berenstein, Jejjala y Leigh (hep-ph/0105042) y Verlinde y Wijnholt (hep-th/0508089) ya pusieron ahí el Modelo Estándar, con U(3) × U(3) × U(1)⁹ o una dual. Los primeros mueven las fuerzas con campos libres. Aquí uso otros rangos y me quedo en el punto.

**5.2. Contenido.** Color U(3) en una de dimensión 3, débil U(2) en la otra, y U(2) en tres de las nueve de dimensión 1.

| Campo | copias | (color, izquierda, derecha de la familia p) |
|---|---|---|
| Q_a | 3 | (3, 2, 1) |
| q_p | una por p | (3̄, 1, 2_p) |
| H_p | una por p | (1, 2, 2_p) |
| L | 3, de las siete-branas | (1, 2, 1) |
| R_p | una por p, de las siete-branas | (1, 1, 2_p) |

*No hay tripletes de color de más.* Los nueve nudos pequeños piden todos el mismo +1, también los seis vacíos. Es lo que da una órbita simétrica de siete-branas sobre los tres planos. Lo he razonado con las cargas, sin calcular el espectro completo.

**5.3. Intensidades.** 1/α de un nudo = dim/(27 g_s). Color y débil: X = 1/(9 g_s). Cada derecha: X/3, tres veces más fuerte. Suma de las tres derechas: X. La parte B − L da (8/3) X. Total, 11/3. La hipercarga incluye a los leptones de las siete-branas; quizá por eso no coincide con el ángulo pequeño que hep-ph/0105042 cita para su versión.

**5.4. Correr.** b = 4 (B − L), 3 (débil), −3 (cada derecha), −3 (color). S baja con pendiente 4 − 9 − 9 + 2 = −12.

| | un lazo | dos lazos |
|---|---:|---:|
| m = M_R | 2,3 × 10⁶ GeV | 2,5 × 10⁶ GeV |
| M_s | 1,4 × 10¹³ GeV | 9,4 × 10¹² GeV |
| X | 27,2 | 27,2 |
| 1/α de cada derecha en m | 1,6 | 1,5 |

Quitar o poner el acoplo de los quarks mueve m entre 2,5 y 3,1 × 10⁶. *Aviso:* la fuerza derecha llega a m con α ≈ 0,65. Dos lazos orientan, no garantizan.

**5.5. Quarks.** W = y Σ C_ap Q_a H_p q_p. C sale entera del ε de los planos. Son nueve vectores de longitud 1 con todos los solapes iguales a 1/2. y = √2 g es lo que hace finita la teoría completa.

- 72 de las 84 maneras de escoger tres familias dan una C sin ceros; las otras 12 dejan un quark sin masa.
- Masas de los up: y C diag(h₁, h₂, h₃). Las de los down, la misma C con los otros Higgs. V_tb ≈ 1 sale solo.
- V_cb va con el *cuadrado* de m_s/m_b: 1,5 × 10⁻⁴. Mover la forma del punto acerca los vectores C y podría arreglarlo: *idea por comprobar*.

**5.6. El top.** Con H₃ como Higgs ligero, y(m) = 1,44 y el top sale a 261 GeV. Con la mitad de y² al empezar, 251. Para 173 GeV hace falta y(m) = 0,66, es decir y² ≈ 0,1 g² en M_s y no 2 g². Que el Higgs ligero sea mezcla de los tres no sirve: daría masa parecida al charm.

**5.7. Dos fuerzas de más.** Las diferencias entre los U(1) de las familias no tienen anomalía. Quedan dos fotones sin masa salvo que el espacio compacto se la dé. Es posible y conocido, pero aquí está supuesto.

**5.8. Leptones.** Sin acoplo a primer orden en ninguno de los dos puntos. Lo prohíben las mismas cargas que protegen al protón. Puede venir de la rotura de la supersimetría (hep-ph/0105042). No lo he calculado.

## 6. El protón (R17923 y R17928)

| Operador | Carga bariónica | ¿Quién lo prohíbe? |
|---|---|---|
| u d d | −1 | número bariónico, el U(1) del color |
| Q Q Q L | +1 | número bariónico |
| Q L d | 0 | B − L, hasta que la rompe el neutrino derecho. No desintegra solo al protón |

- El número bariónico tiene anomalía con las fuerzas débiles izquierda y derecha. A todo orden en perturbaciones se conserva si el punto no se deforma. Conocido.
- **Lo rompen los instantones.** En el punto de un tercio actúan sobre las tres familias: 3 familias × 3 colores × 1/3 = 3. *Cambian el número bariónico de 3 en 3; el protón pide 1.* Su tamaño es e^(−2πX) ≈ 10⁻⁵⁵. Quedan los de otras superficies del espacio compacto, que no sé contar.
- **En orden 27** cada fuerza derecha ve una sola familia y cambia el número en 1. Da u u d e. Con todo roto en m, el exponente deja 8 × 10⁻¹⁸ GeV⁻², y se tolera cerca de 10⁻³². Con la primera derecha rota a 10⁹ GeV queda 10⁻³⁰; a 10¹⁰, 2 × 10⁻³⁵. Entonces m baja a unos 4 × 10⁵ GeV y las otras dos derechas llegan casi confinadas. *Solo he estimado el exponente.*

## 7. La intensidad y el coste (R17927, R17929)

- **Un entero elegido.** Con flujos, 1/g_s es un cociente de enteros por √3/2, si el espacio solo conserva la 3-forma del giro. X = 20 pide 1/g_s = 60 y un determinante de 69; orden 27 pide 245 y 283.
- **En T⁶/ℤ₃ no cabe:** hay que multiplicar por 3, y salen 208 y 848 de carga. Un seis-dónut con orientifolds admite 32: 1/g_s llega como mucho a 8,7. Hace falta otro espacio, con más carga negativa.
- **Existe un ejemplo compacto** del punto de un tercio con fuerza derecha y los tamaños sujetos: 1304.0022. Elige g_s ≈ 1/65 y W₀ ≈ 0,01 pidiendo energía de vacío nula y masas blandas de 1 TeV, y obtiene M_s ≈ 10¹² GeV y 1/α ≈ 20. Usa correcciones de volumen y efectos no perturbativos: los flujos solos no sujetan los tamaños.
- **¿Sale m?** Con su fórmula, m ≈ W₀ M_s²/M_P dividido por un logaritmo. Orden 27 pide W₀ ≈ 1,7, un número de tamaño uno. El punto de un tercio pide 0,14. *Heuristic:* si la materia queda aislada de la rotura, m sería mucho menor.
- **Gravedad.** Un punto no compacto no la tiene. Para orden 27 no he construido el espacio compacto: tendría que contener el punto, tres siete-branas y carga para g_s = 1/245.

## 8. Veredicto

| | M56 | M61 | M62 | Un tercio | Orden 27 |
|---|---|---|---|---|---|
| Tres familias | sí | sí | sí | sí, por los tres planos | sí, igual |
| Fuerzas | con masas elegidas | fallan por 1,7 a 2,2 con sus masas | con masas a un factor 3 | m = 300 GeV, **excluida** | **se juntan**, m = 2,5 × 10⁶ |
| Un solo top | sí, término directo | exigido de antemano | supuesto | **no**: top = charm | sí, si queda un Higgs; pero **260 GeV** |
| Protón | cabe | cabe | roza | a salvo en el punto | **en peligro** |
| Intensidad | fuerza oculta | – | – | flujos, un entero elegido | flujos, sin espacio compacto |
| Gravedad en la misma cuenta | sí | sí | sí | ejemplo publicado | no construida |

**No se mueve ninguna plaza.** *El punto de un tercio se aparta:* hay que elegir partículas de más para subir m, y sus quarks fallan. *El de orden 27 queda en reserva:* es el único de los dos en el que las fuerzas encajan sin masas elegidas, y su fallo principal es un solo número, el acoplo del top.

**Qué frase de la lista rompe:** la materia nace en extremos de cuerdas abiertas, no en un sector girado con vacío −1/6.

## 9. Límites

- Una sola escala para todas las supercompañeras. No he puesto correcciones en M_s. En orden 27 hay giros que dejan un plano quieto, y por ahí las fuerzas pueden moverse con campos libres.
- El top usa la misma corrida para las tres familias y un lazo por debajo de m. Puede moverse unos 10 GeV, no 90. No he mirado la masa del Higgs.
- V_cb: búsquedas cortas, no una prueba.
- No he estudiado otros rangos en orden 27, ni si la fuerza derecha confina antes de romperse.

## 10. Siguiente paso exacto

Una sola cuenta, a mano: el mismo punto de orden 27 con la fuerza derecha de la **primera** familia rota en la cuerda (rangos 1 + 1 en dos nudos en vez de un 2). Eso quita el instantón que amenaza al protón. Hay que recalcular la pendiente de S, m, y el acoplo del top con 1/α derecha mayor. Si el top sigue por encima de 200 GeV, orden 27 se aparta también.

## 11. Registros propuestos (en inglés)

- R17910 *At a C3/Z3 three-brane point the combination 1/alpha_Y - 3/alpha_2 - (2/3)/alpha_3 vanishes at the string scale and does not run in the left-right content* (symbolic, one loop)
- R17911 *Hence superpartners and right-handed force at one scale need 297 GeV for any string scale, which is excluded* (numerical, two loops)
- R17912 *Extra triplets from the seven-branes move the string scale and not that 297 GeV* (numerical)
- R17913 *With only our forces and three Higgs pairs no pair of scales joins the forces at that point* (symbolic, one loop)
- R17914 *Two or three unpaired extra weak doublets lift the scale to 4.9 or 11 TeV: a chosen integer* (numerical, one loop)
- R17915 *A Heisenberg-symmetric cubic coupling of three planes gives one heavy quark only at twelve parameter values* (symbolic)
- R17916 *Kahler metrics equal for left and right quarks keep (m, m, 0) for the epsilon coupling* (symbolic)
- R17917 *Discrete torsion with one Higgs plane keeps two equal heavy quarks* (symbolic)
- R17918 *Near the twelve points V_cb is about 2e-4 when up and down share the coupling* (numerical, short searches)
- R17919 *Known ways out of (m, m, 0) at the Z3 point each need a chosen parameter* (heuristic)
- R17920 *Ranks 3, 2 and 2, 2, 2 at C3/Delta(27) give three families with one right-handed weak force and one Higgs bidoublet per family* (symbolic)
- R17921 *There the coupling ratios are still 1 : 1 : 11/3* (symbolic, given the orbifold rule)
- R17922 *Its forces meet with one scale m = 2.5e6 GeV and M_s = 9e12 GeV and nothing else* (numerical, two loops)
- R17923 *Instantons of a single-family right-handed force change baryon number by one; the first must break above about 1e9 GeV* (heuristic)
- R17924 *The Delta(27) quark couplings are nine unit vectors with all overlaps 1/2* (numerical, exact values)
- R17925 *With one light Higgs only one family is massive at first order, and V_cb is about 1.5e-4 at the point* (numerical)
- R17926 *The fixed coupling sqrt 2 g makes the top about 260 GeV there* (numerical)
- R17927 *On T6/Z3 whole fluxes reach at most 1/g_s = 8.7; 60 or 245 are needed* (symbolic)
- R17928 *At the Z3 point fractional instantons change baryon number by three, so they cannot decay the proton* (symbolic)
- R17929 *The published compact left-right Z3 model fixes its strength by chosen fluxes* (literature)

## 12. Referencias abiertas

- G. Aldazabal, L. Ibáñez, F. Quevedo, A. Uranga, hep-th/0005067 (secciones 3 y 5).
- S. Giddings, S. Kachru, J. Polchinski, hep-th/0105097 (pasajes sobre flujos y escalas).
- J. Conlon, A. Maharana, F. Quevedo, 0810.5660 (sección 2).
- S. Krippendorf, M. Dolan, A. Maharana, F. Quevedo, 1002.1790 (sección 4).
- M. Dolan, S. Krippendorf, F. Quevedo, 1106.6039 (introducción y sección 3.7).
- M. Cicoli y otros, 1304.0022 (introducción y secciones 3.2 y 3.3).
- P. Cámara, L. Ibáñez, A. Uranga, hep-th/0311241 (sección 3.1.1).
- J. Conlon, E. Palti, 0906.1920 (introducción).
- D. Berenstein, V. Jejjala, R. Leigh, hep-ph/0105042.
- H. Verlinde, M. Wijnholt, hep-th/0508089 (secciones 2 y 3).
- A. Lawrence, N. Nekrasov, C. Vafa, hep-th/9803015 (regla de las intensidades).
- ATLAS, 2304.09553 y 2010.14293 (resúmenes).

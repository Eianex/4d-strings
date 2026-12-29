**Decisión en 4D que cambia: sobre qué cuerda construye la línea a partir de ahora. Propuesta: la clase Z3 × Z3 que recorre en ciclo tres bloques E6, y dentro de ella la cuerda M26 (unificación SO(10), tres familias).**

> **Nota (integración 49, 29 de diciembre de 2026). La decisión de arriba y las masas a primer orden de M26 son FALSAS.** Los términos F1F2H3, F1F3H2 y F2F3H1 valen cero: faltaban dos reglas de conservación, la del momento derecho en cada plano y la del momento bloque a bloque en los tres E6. Lo encontró Astra (R2441) y lo confirma [m26-vacuum.md](m26-vacuum.md) (R9970). R9915 y R9916 entran en el registro como **refutados**. No se construye sobre M26. Sigue en pie el resto: las 891 cuerdas, el espectro, los niveles, las cargas y las anomalías. Repetido al integrar: `four_planes_check.py`, pasa.

# four-planes: intercambiar bloques a la izquierda y planos a la derecha a la vez

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R9910–R9929, solo propuestas. Rama `opus-5.5-high/four-planes`. Sitio 1. Un autor, sin revisar.

**Resultado.** En una sola cuerda de cuatro dimensiones salen a la vez cargas eléctricas enteras, k_Y = 5/3 con las tres fuerzas al mismo nivel, tres familias netas y nada más quiral, y los tres campos (45) que hacen falta para romper la unificación. Con uno de esos campos encendido en una dirección concreta, solo el top, el bottom y el tau reciben masa a primer orden. **Esa dirección se elige; la cuerda la permite, no la impone.** Quedan parejas y tripletes ligeros de más: no es todavía nuestro universo.

| Afirmación | Impuesto | Deducido | Contraejemplo que la tumbaría, y si se buscó |
|---|---|---|---|
| Existe una cuerda SO(10) de nivel 3 con 7 familias y 4 antifamilias, neto tres (M26) | D = 4, la red E6³A2² \| A2³, el grupo Z3 × Z3, los desplazamientos y la torsión | sí, numérico: modular, multiplicidades enteras, anomalías cero | una fase o una multiplicidad no entera. Mirado: ninguna |
| k_Y/k_2 = 5/3, niveles (3, 3, 5) y cargas enteras | que las fuerzas vivan en la diagonal de los tres E6, dentro de SO(10) | el nivel 3 sale del ciclo; **el 5/3 sale de SO(10), no del intercambio** | un estado sin color con carga fraccionaria. Con SO(10) entero no puede haberlo |
| El número neto de dobletes de quark es múltiplo de tres en toda la clase | el ciclo de orden 3 y el segundo giro de orden 3 | sí, numérico, 891 cuerdas | una con 1, 2, 4… Buscada en las 891: ninguna |
| Que sean **tres** y no cero, seis, nueve o doce | desplazamientos y torsión | **no** | — |
| Con SO(10) entero, m_c = m_t a primer orden | un solo Higgs, primer orden | sí, simbólico | un término diagonal F_i F_i H. No hay ninguno permitido |
| Con el 45 llamado S1 a lo largo de T3R, **solo t, b y tau** tienen masa a primer orden | **la dirección de S1**, el singlete N8 apagado, el Higgs en H2, H3 o H7 | sí, por cargas; comprobado con 5 juegos de coeficientes | una segunda masa a orden cúbico. No sale |
| El grupo ⟨tercio de vuelta⟩ × (medias vueltas) con intercambio de dos E6 nunca da tres familias | color y fuerza débil a nivel 2 | sí, numérico (sección 4) | un número impar de Q. Buscado en las 3820 clases |

«Primer orden» = términos de tres campos. T3R es la carga que vale 0 en Q y L, −1/2 en uᶜ y νᶜ, +1/2 en dᶜ y eᶜ.

## 1. La estructura en una página

Una cuerda heterótica en cuatro dimensiones tiene a la derecha ocho direcciones transversas: **cuatro planos**, el del espacio-tiempo y tres internos. A la izquierda tiene 24: el mismo plano del espacio-tiempo y 22 internas, donde viven las cargas.

| paso | ecuación | qué usa | qué da | qué NO da |
|---|---|---|---|---|
| Intercambiar k bloques iguales a la izquierda | corriente diagonal J = J₁ + … + J_k | k copias de un bloque | las fuerzas de la diagonal quedan a nivel k | no dice quién es el color |
| Dos E6 intercambiados y un peso z de otro bloque (R5032–R5036) | F = (x, x) + z, \|F\|² = 4 | el pegado de los bloques | k_Y/k_2 = 5/3 sin SU(5) | el 5/3 sale de elegir ese marco; en M1 se impuso (R7690–R7695) |
| Tres E6 en ciclo | Y a lo largo de y, con 6\|y\|² = 5 | el E6 diagonal, de nivel 3 | (k_3, k_2, k_Y) = (3, 3, 5) | aquí el 5/3 es el de la unificación corriente |
| Giro derecho común ω = (1, 1, 1)/3 | W ∝ ε_ijk Φ_i Φ_j Φ_k | los tres planos equivalentes | tres copias por plano | **m_c = m_t** (R9540–R9556) |
| Intercambio de planos con el resto fijo | — | — | — | **no fija D = 4** (R7695) **ni el número de familias** (R7910–R7929) |

## 2. Lo que ya teníamos

«Sí (i)» = sale del intercambio. «No» = sale de otra cosa.

| cuerda | k_Y/k_2 | cargas | familias y origen | masas a primer orden | ¿se juntan las fuerzas? | elegido a mano |
|---|---|---|---|---|---|---|
| **M1** (551D40AD725A), dos pares de A2 intercambiados | 5/3, niveles (2, 2, 10/3). Niveles: sí (i); 5/3: impuesto | enteras | tres; no salen del intercambio | top cúbico permitido en unos vacíos y ausente en otros (R7902, R7903) | sí, con dos masas de parejas elegidas (R6892) | marco, vacío, esas dos masas |
| Parientes de M1 (400 contenidos A2³) | 5/3 en todos; 7 sin intercambio ni pegado | enteras en los usados | tres, igual que M1 | según el vacío | según el vacío | igual |
| Clase (1,1,1)/3 en el punto E6: **M20, M21** | 8/3 y 5/3, nivel 1; no hay intercambio a la izquierda | enteras o confinables | tres; sí, son los tres planos | m_c = m_t; en M20 también m_μ = m_τ | 42 de 222 hipercargas (13 cuerdas); M20, solo con masas de parejas libres | hipercarga y vacío |
| La misma clase: **M25** | 11/3, nivel 1 | enteras o confinables | tres, los planos | permite un top solo con Higgs ligero de los puntos (R9621) | sí en las cuentas por cargas | hipercarga y vacío |
| **SU(3)⁷**, permutación 2·3·6 | 5/3, niveles (2, 2, 10/3); niveles: sí (i) | sin fracciones | tres, triplete de un SU(3) | ninguna: el top no es cúbico; cociente D1D3 1 : 1 : 0 | no resuelto | lectura y vacío |
| **Nueva: M26**, ciclo de tres E6 | 5/3, niveles (3, 3, 5); nivel: sí (i); 5/3: SO(10) | enteras | tres netas; múltiplo de tres por el ciclo y el segundo giro; el tres, elegido | t, b y tau solos, **con S1 a lo largo de T3R** | al nivel de la unificación, automático; ver límites | desplazamientos, torsión, direcciones de los 45 |

## 3. La construcción

**Punto de partida.** Red izquierda E6³ (pegada con la palabra 111) más dos A2, red derecha A2³. La elección de esta red es nuestra.

**Dos giros de orden 3:**

    ω: derecha (1, 1, −2)/3;  izquierda, desplazamiento (s0, s0, s0; s2; s3)
    φ: derecha (0, 1, −1)/3;  izquierda, ciclo E6₁ → E6₂ → E6₃ con desplazamiento u

Los ángulos (0, 1, −1)/3 son los valores propios de una permutación cíclica de tres planos. Así φ hace lo mismo a los dos lados: recorre tres bloques de cargas y tres planos. φ, φω y φω² dejan quieto un plano cada uno, y los tres son distintos. Es una igualdad como giro del espacio de seis dimensiones; no permuta los tres A2 de la red derecha.

**Lista completa.** 297 desplazamientos admisibles con SU(3) × SU(2) a nivel 3, tres torsiones cada uno: **891 cuerdas**. En todas las fases S y T cierran, las multiplicidades son enteras y las anomalías se cancelan. Leídas con una hipercarga fija:

| grupo visible (nivel 3) | cuerdas | con tres familias completas y nada más quiral | espectros distintos entre estas |
|---|---|---|---|
| E6 | 27 | 16 | 2 (conjugados) |
| SO(10) | 216 | 112 | 24 |
| SU(5) × SU(2) | 432 | 112 | 24 |
| SU(6) | 162 | 0 | — |
| SU(3)³ | 54 | 0 | — |

Las 240 con tres familias tienen siempre al menos un campo adjunto y un SU(3) oculto de nivel 1. Los dos últimos grupos solo se han leído con esa hipercarga: con otra podrían dar familias.

**El caso más simple, E6.** Con s = 0 y u₀ ≠ 0 las ocho elecciones de u dan el mismo espectro, y las tres torsiones dan 4 − 4, 4 − 7 y 7 − 4 familias 27, más un 78. O sea **0, −3 o +3**. Pero 27·27·27 no está permitido a orden cúbico: el top no tendría masa a primer orden. Por eso no es la elegida.

**M26.** Grupo SO(10)₃ × SU(3)₁ × U(1)³. Desplazamientos y torsión en [four_planes_best.py](../scripts/four_planes_best.py). Contenido de una mano:

| campo | número | papel |
|---|---|---|
| 16bar (familias, F1 a F6; F5 doble) | 7 | tres netas |
| 16 (G1 a G4) | 4 | parejas |
| 10 (H1 a H7) | 11 | Higgs y tripletes |
| 45 (S1; S2 doble) | 3 | rompen SO(10) |
| singletes | 23 | |
| con carga del SU(3) oculto | 0 | SU(3) oculto sin materia |

No hay U(1) anómalo, así que nada obliga a encender campos. Se eligió M26 por ser, de los SO(10) con tres familias, el que menos parejas tiene.

**Masas a primer orden.** Los términos que importan son:

    W ∋ F1 F2 H3 + F1 F3 H2 + F2 F3 H1 + G4 (S2 + N14) F1 + G4 (S1 + N8) F4 + …

1. F1, F2 y F3 son tres copias que se distinguen por su carga, y se acoplan siempre dos distintas. Con SO(10) entero la matriz tiene la diagonal cero: con un Higgs salen dos masas iguales y una nula. Es la misma obstrucción m_c = m_t de la otra clase.
2. G4 toma una combinación de F1 y F4 y la hace pesada. La familia ligera es la otra: su parte F1 es proporcional a ⟨S1⟩ + ⟨N8⟩.
3. ⟨S1⟩ actúa sobre cada parte según su carga. A lo largo de T3R vale **cero en Q y L** y no es cero en uᶜ, dᶜ, eᶜ. Entonces Q ligero no contiene F1 y uᶜ ligero sí.
4. Con el Higgs en H2 queda un solo término, Q(F3)·uᶜ(F1). **La matriz tiene rango uno**: masa para una familia y cero para las otras dos, en up, down y leptones cargados.

Con ⟨S1⟩ general, m_c/m_t = (parte F1 de Q)/(parte F1 de uᶜ) en el caso más simple: el charm pequeño pide que S1 esté cerca de T3R. S1 es una dirección plana a este orden, porque no hay términos cúbicos solo de 45 y singletes neutros. No se ha comprobado a órdenes superiores.

## 4. Las otras dos construcciones

- **Primera: el tercio de vuelta y las tres medias vueltas.** Cada media vuelta deja quieto un plano, y a la izquierda intercambia dos E6. Es la más literal: cuatro caracteres, cuatro planos, el trivial para las fuerzas y tres para la materia. Las tres copias aparecen en el sector sin girar. Pero los sectores con media vuelta traen los estados de dos en dos o de cuatro en cuatro, y sumando el del tercio de vuelta el número neto de Q sale **par** en las 3820 clases de desplazamientos, con sus dos torsiones: 7640 cuerdas, todas sin anomalías, de 0 a 16. Ninguna tiene un número no nulo de familias completas con hipercarga de razón 5/3. *Numérico; la paridad no está demostrada.* Descartada para tres familias.
- **Segunda: las medias vueltas permutando cuatro A2.** El color queda a nivel 4 y el resto a nivel 1. O las fuerzas no encajan o vuelve SU(5) de nivel 1, sin adjunto. *Argumento en papel*, no construida.

## 5. Qué se conocía

- Kakushadze y Tye construyeron en 1996 unificaciones de nivel 3 con tres familias, SO(10) y E6 con 5 y 2 (hep-th/9605221, hep-th/9610106). Sostienen que hace falta un grupo Z6.
- Ito y otros mostraron que esa lista era incompleta, con dos modelos E6 nuevos en Z12, de 4 − 1 y 5 − 2 (arXiv:1012.1690, 1104.0765).
- Nuestra línea ya tenía SU(6)₃ × SU(2)₃ con tres familias (R2240–R2248).
- Los espectros E6 de aquí (7 − 4, con SU(3) oculto, en Z3 × Z3) no están en las tablas de esos trabajos que he abierto. **No afirmo que sean nuevos**: no he hecho una búsqueda completa. La idea de unificar a nivel 3 con tres bloques en ciclo no es nuestra.

## 6. Veredicto

**Construir sobre M26.** Es la primera de la línea que reúne en un mismo punto cargas enteras, 5/3 a niveles iguales, tres familias, adjuntos y un top solo a primer orden.

Lo que le falta:

1. **Sobran campos ligeros.** Con los campos neutros encendidos quedan ligeros tres 10 completos y dos parejas 16 + 16bar. Una U(1) prohíbe la masa de los tres 10. Hay que encender singletes con esa carga (N4, N10, N11, N17), y ese término aparece a orden mayor.
2. **Separar el doblete de Higgs de su triplete**, que afecta al protón. No resuelto. Con S1 a lo largo de T3R, los tripletes de H1 y H7 no reciben masa de S1: es una tensión real, porque la dirección buena para el top deja más tripletes.
3. **Romper B − L** y llegar al grupo exacto. No hecho.
4. **La escala.** SO(10) se rompe donde se juntan las fuerzas, unos 2·10¹⁶ GeV si por debajo solo hay el contenido supersimétrico mínimo (supuesto). La cuerda está hacia 6·10¹⁷ GeV. Con todos los campos de M26 ligeros en medio, 1/α baja de 24 a 6: acoplo fuerte, aún finito. *Un bucle, estimación.*
5. Masas de las dos primeras familias, mezclas y ruptura de supersimetría: sin mirar.

**Siguiente cálculo.** Buscar en M26 un vacío con D = 0 y F = 0, S1 a lo largo de T3R, y singletes de carga U(1) encendidos. Contar en él, orden a orden, los rangos de las matrices de dobletes, tripletes y parejas 16. Pregunta concreta: ¿puede quedar un solo par de dobletes ligero sin ningún triplete, manteniendo el top? Si no, pasar a los otros tres espectros SO(10) o SU(5) × SU(2) sin U(1) anómalo de la lista.

## 7. Límites

- D = 4, la red de partida y el grupo Z3 × Z3 están puestos.
- Hay supersimetría en esta clase porque los ángulos derechos suman cero. No se pidió, viene con la elección.
- Los acoplos cúbicos se han filtrado por grupo, cargas y giros de los planos. Es condición necesaria. **Los coeficientes no están calculados**: el rango uno vale para coeficientes cualesquiera, pero supone que el que da masa al top no es cero.
- «Tres familias» es el número neto. Que las parejas se vayan todas no está demostrado.
- El criterio de familias usa una hipercarga fija por cuerda.
- Un solo programa. La consistencia modular, las anomalías y el agrupamiento exacto en multipletes son controles fuertes, pero no una segunda reconstrucción.

## 8. Comprobaciones hechas

| comprobación | resultado |
|---|---|
| S y T de la clase Z3 × Z3, 112 relaciones | error 8·10⁻⁸, módulos 1 |
| Tabla de fases igual para dos desplazamientos distintos | sí |
| Control con un desplazamiento malo | falla, como debe |
| 891 cuerdas: enteros y anomalías | todas |
| Cada carga tiene su antipartícula en el sector inverso | sí, en las 891 |
| M26: SO(10)²U(1), gravedad y cúbica de U(1) | cero |
| M26: masas con 5 juegos de coeficientes | iguales con SO(10) entero; rango uno con T3R |
| S y T de la primera construcción, 268 relaciones | error por debajo de 10⁻⁵ |

**Corregido durante el trabajo:** la primera lectura contaba como exóticos campos reales; se arregló y se repitió todo lo citado. No corrige ningún resultado registrado.

**Para repetir** (desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=.`):

    python four_planes_check.py                 # controles, medio minuto
    python four_planes_best.py salida.json      # M26
    python four_planes_cycle_scan.py salida.json  # las 891, cuatro minutos
    python four_planes_scan.py salida.json      # primera construcción, unos 12 minutos

Datos: [four_planes_cycle.json](../data/four_planes_cycle.json), [four_planes_best.json](../data/four_planes_best.json), [four_planes_parity.json](../data/four_planes_parity.json), [four_planes_links.json](../data/four_planes_links.json).

## 9. Propuestas de registro (no registradas)

| ID | estado | título |
|---|---|---|
| R9910 | numerical | The Z3 x Z3 orbifold of E6^3 A2^2 \| A2^3 whose second generator cycles the three E6 and turns the right planes by (0,1,-1)/3 is modular consistent: 297 shifts, 891 strings, all anomalies cancel |
| R9911 | numerical | In all 891 strings the net number of quark doublets is a multiple of three |
| R9912 | numerical | 240 of the 891 have exactly three net families and nothing else chiral at levels (3,3,5), inside E6, SO(10) or SU(5) x SU(2) at level 3, always with an adjoint |
| R9913 | numerical | With zero shift in the common turn the string is E6 at level 3 with 4 and 4, 4 and 7 or 7 and 4 families for the three discrete torsions, one 78 and no cubic 27^3 |
| R9914 | numerical | M26: SO(10)_3 x SU(3)_1 x U(1)^3, 7 + 4 families, eleven 10, three 45, 23 singlets, no anomalous U(1) |
| R9915 | symbolic | M26 with SO(10) unbroken has two equal first-order masses for any single Higgs |
| R9916 | symbolic | M26 with the adjoint S1 along T3R and the Higgs in H2, H3 or H7 gives first-order mass to one up quark, one down quark and one charged lepton only; the direction is chosen |
| R9917 | symbolic | A U(1) of M26 keeps three 10 massless until singlets of charge 12 have vevs |
| R9918 | numerical | The third turn with three half turns and an exchange of two E6 always has an even net number of quark doublets (3820 shift classes) |
| R9919 | heuristic | Half turns permuting four A2 put colour at level 4 and the rest at level 1 |
| R9920 | heuristic | One loop, M26: with every field light above 2e16 GeV, 1/alpha falls from 24 to about 6 at the string scale |

R9921–R9929 libres.

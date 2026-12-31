**Decisión en 4D que cambia: M1 con el campo 104 ya se puede poner a prueba, pero no por lo que no se vea, sino por lo que se vea. Si aparece un gluino, su vida dice la masa de las supercompañeras, y eso puede tumbar el punto. No ver nada no tumba M1, porque la masa del gluino está elegida.**

**Lo primero que falla:** ninguna de estas pruebas nace del camino 26 → 10 → 4. La más útil es la del patrón conocido de escalares pesados y gauginos ligeros. Vale para cualquier modelo así.

# core-kills: qué predice la ventana de M1 y qué la mata

> **Nota del 31 de diciembre de 2026, integración 96.** **El top falla en esos puntos:** 25 GeV en P1 y 124 (de 78 a 168) en P2, contra 172,6 ([core-topmass](core-topmass.md), R15563, R15564). La cuerda no queda decidida.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13940 a R13951, solo propuestas. Un autor, sin revisar. M1 = 551D40AD725A.
Programa: [core_kills.py](../scripts/core_kills.py). Salida: [core_kills.txt](../data/core_kills.txt).

## 1. Una página para el propietario

**La ventana.** Uso la nueva de `core-protonmix`: las compañeras de la materia pesan m_S, entre 1,5 · 10⁷ y 1,0 · 10⁸ GeV. El suelo lo pone el protón; el techo, el Higgs. Solo existe con tan β cerca de 1.

**Paso 1. Un reloj.** El gluino es la compañera del gluon. Para romperse necesita una compañera pesada. *Cuanto más pesa ella, más vive él:* m_S × 2, vida × 16; m_S × 3, vida × 81.

**Paso 2. El mismo reloj en el protón.** También vive 16 veces más si m_S se dobla. Al comparar los dos relojes, m_S desaparece. Un gluino de 3 TeV y el protón van juntos:

| m_S, GeV | El gluino vive | y recorre | El protón vive |
|---|---|---|---|
| 1,5 · 10⁷ (suelo) | 1 milmillonésima de segundo | 36 cm | el límite de hoy, 2,4 · 10³⁴ años |
| 2 · 10⁷ | 4 milmillonésimas | 1 m | lo que alcanza Hyper-Kamiokande |
| 1,0 · 10⁸ (techo) | 2 millonésimas | 700 m | unos 5 · 10³⁷ años: nadie lo ve |

**Las tres pruebas más afiladas, por fecha.**

| | Prueba | Cuándo | Qué la mata | Qué cae |
|---|---|---|---|---|
| 1 | Una dimensión que solo sienta la gravedad | ya | verla en una balanza | **la ley**, «cerrada y poco» juntas |
| 2 | El protón | Hyper-Kamiokande: desde 2028, diez años | verlo romperse *y* medir después un gluino que no cuadre | **el punto** |
| 3 | La vida del gluino | LHC de alta intensidad, desde 2030 | un gluino de 3 TeV que viva menos de 0,1 milmillonésimas (3 cm), o una compañera de quark a la vista | **el punto**; no M1 entera ni la ley |

**Lo que no se puede prometer.**

- *No ver el protón romperse no mata nada.* Hyper-Kamiokande cubre una sexta parte de la ventana.
- *No ver el gluino tampoco.* Hoy se excluye por debajo de unos 2,3 TeV. Se busca hasta unos 3. Pero 3 TeV es un número nuestro.
- *Un top mejor medido no cierra la ventana.* Haría falta un top de 174,8 GeV, y pesa 172,6 ± 0,3.

**¿Y si los gauginos pesan más?** La ventana se estrecha de unas 7 veces a unas 3, pero no se cierra. Las fuerzas sí ponen un tope en uno de los dos puntos: unos 30 a 50 TeV. En el otro no hay tope hasta 1000.

**Elegido:** m_S, las masas de gauginos e higgsinos, tan β = 1, la mezcla de stops, un Higgs ajustado, los campos encendidos, y una fase que nadie había contado (sección 7). **Medidas reproducidas: ninguna.** **Qué añade a 26 → 10 → 4:** nada.

## 2. Las tres capas (R13940)

| Capa | Observable | Número | Experimento, fecha | Qué lo mata |
|---|---|---|---|---|
| **Ley** (cerrada, floja, mano) | escalera de copias del gravitón sin copias del gluon | ninguna por encima de 10⁻¹⁹ m | balanzas, ya: radio < 30 μm | verla: cae «cerrada y floja» (R13181, corregida por R13220 a R13227) |
| Ley | masa de la cuerda | 6 · 10¹⁷ a 4 · 10¹⁸ GeV | LHC, ya | una resonancia de cuerda en un acelerador (R13182) |
| Ley | protón | *no dice nada* | – | – (R13189) |
| **Clase de M1**, niveles (2, 2, 10/3), cargas enteras | carga fraccionaria libre | ninguna, a ninguna masa | LHC, hasta unos 640 GeV; materia corriente | una sola |
| Clase de M1 | partículas ligeras permitidas | 20 clases, con octete y triplete débil (R12420) | LHC, ya | una elemental fuera de la lista |
| Clase de M1 | axión con igual peso por nivel | E/N = 8/3; masa *no predicha* | – | nada hoy (sección 6) |
| **Punto** P1 o P2 con 104 | paridad de materia exacta | la compañera más ligera es estable | si se ve alguna, ya | que se rompa en materia corriente |
| Punto | fuerzas neutras nuevas | la más ligera, unos 10¹⁶ GeV | LHC, ya | un Z′ en un acelerador |
| Punto + m_S | vida del gluino | sección 3 | LHC, desde 2030 | sección 3 |
| Punto + m_S | protón | 2,4 · 10³⁴ a 5 · 10³⁷ años | desde 2028 | sección 4 |
| Punto + m_S + tan β | Higgs, top y α₃ | sección 5 | – | nada previsto por sí solo |
| Punto + gauginos + fase | dipolo del electrón | sección 7 | ya | obliga a una fase pequeña |

*Al encargo:* «carga entera» no sale de la ley. Es de la clase de M1 (R13401 a R13412: «a ninguna masa» está impuesto).

## 3. El gluino (R13941, R13942)

**La fórmula**, de Gambino, Giudice y Slavich ([hep-ph/0506214](https://arxiv.org/abs/hep-ph/0506214), ecuación 63 y figura 5):

        vida = 4 s ÷ N × (m_S / 10⁹ GeV)⁴ × (1 TeV / masa)⁵          N ≈ 0,7 aquí

A mano, 3 TeV y m_S = 10⁸: 4 ÷ 0,7 × 10⁻⁴ ÷ 243 = 2,4 · 10⁻⁶ s.

| Gluino | m_S = 0,8 · 10⁷ | 1,5 · 10⁷ | 1,0 · 10⁸ | 2 · 10⁸ |
|---|---|---|---|---|
| 1 TeV | 23 ns | 0,3 μs | 0,6 ms | 9 ms |
| 2,3 TeV | 0,4 ns, 11 cm | 4,5 ns, 1,3 m | 9 μs | 0,14 ms |
| 3 TeV | 0,1 ns, 3 cm | 1,2 ns, 36 cm | 2,4 μs | 38 μs |
| 5 TeV | 7 ps, 2 mm | 0,09 ns, 3 cm | 0,2 μs | 3 μs |
| 10 TeV | 0,2 ps | 3 ps, 1 mm | 6 ns, 2 m | 0,09 μs |

*La ventana de la tabla es la de 3 TeV. Con otra masa se mueve: sección 8.*

- **¿Se para en el detector?** *A veces.* Sale envuelto en quarks; una parte pierde energía y se para. Cerca del suelo se rompe dentro. Cerca del techo, casi todos salen, y los parados se rompen microsegundos después. No calculo la fracción que se para.
- **Límites de hoy, abiertos:**

| Búsqueda | Vida o recorrido | Masa excluida |
|---|---|---|
| ATLAS, [2502.06694](https://arxiv.org/abs/2502.06694) | 30 ns, hija de 100 GeV | < 2,27 TeV |
| ATLAS, la misma | más de 200 ns, hija casi igual de pesada | < 2,20 TeV |
| CMS, chorros desplazados, [2012.01581](https://arxiv.org/abs/2012.01581) | 3 mm a 1 m | < 2,5 TeV |
| CMS, parados, [1801.00359](https://arxiv.org/abs/1801.00359) | 10 μs a 1000 s | < 1,39 TeV |

- **1 TeV está excluido.** 3 TeV, no.
- **Alcance futuro:** 2,8 TeV para descubrir y 3,4 TeV para excluir, con vidas de 0,1 a unos ns ([1812.07831](https://arxiv.org/abs/1812.07831), tabla resumen). A 100 TeV de choque, unos 17 TeV ([1910.11775](https://arxiv.org/abs/1910.11775), gluino que se rompe enseguida).
- **Qué mata el punto.** Un gluino de 3 TeV con vida menor que 0,1 ns: m_S quedaría bajo 0,8 · 10⁷ GeV y el protón ya se habría visto. *Este lado es firme frente a la hija pesada:* si la hija pesa, el gluino vive **más**, y m_S sale aún menor.
- **El otro lado es menos firme.** Una vida mayor que unos 40 μs choca con el techo del Higgs, pero una hija de 0,4, 0,6 o 0,8 veces su masa alarga la vida 3, 15 o 340 veces. Hay que medir también la hija.
- **Aviso.** «Todos los gauginos a 3 TeV» es solo una vara: con masas *iguales* el gluino no podría romperse. Aquí la hija es más ligera.
- **Si las compañeras no mezclaran familias** (d = 0, no es lo que sale en M1), el suelo de P1 bajaría a unos 3 · 10⁶ GeV. Entonces solo mataría un gluino de recorrido menor que unas décimas de milímetro.

## 4. El protón (R13943, R13944)

**Canales** (de `core-protonmix`, no recalculado):

| Punto | Con la mezcla de M1 | Con mezcla menor |
|---|---|---|
| P1 con 104 | e⁺ π⁰, por u u d e y un gluino | ν K⁺ |
| P2 con 104 y 56 | ν K⁺; también μ⁺ π⁰ y e⁺ π⁰ | ν K⁺ |

*Los dos puntos no dan el mismo canal: el canal no es una predicción de M1.*

| Ventana | Vida más larga, e⁺ π⁰ | Vida más larga, ν K⁺ | Parte que ve Hyper-Kamiokande |
|---|---|---|---|
| central, 1,5 · 10⁷ a 1,0 · 10⁸ | 5 · 10³⁷ años | 1 · 10³⁷ | 16 % y 22 % |
| más ancha, 0,8 · 10⁷ a 2 · 10⁸ | 9 · 10³⁹ | 2 · 10³⁹ | 9 % y 13 % |
| más estrecha, 2,6 a 5 · 10⁷ | 3 · 10³⁵ | 8 · 10³⁴ | 45 % y 65 % |

La parte se cuenta en factores (logaritmos), y no es una probabilidad. Límites de hoy: e⁺ π⁰ 2,4 · 10³⁴ ([2010.16098](https://arxiv.org/abs/2010.16098)), ν K⁺ 5,9 · 10³³ ([1408.1195](https://arxiv.org/abs/1408.1195)). Hyper-Kamiokande, diez años: 7,8 · 10³⁴ y 3,2 · 10³⁴ ([1805.04163](https://arxiv.org/abs/1805.04163), tabla XLVIII). Primeros datos en 2028 ([charla de enero de 2026](https://indico.cern.ch/event/1568942/contributions/6841210)).

**Con la ventana nueva cambia esto.** Con la del encargo, 0,6–1,3 · 10⁸ a 1,0–1,5 · 10⁸, el protón vivía como mucho unas 40 veces el límite, y muchas veces menos de 2: Hyper-Kamiokande casi decidía. *Con la nueva vive hasta 2000 veces más y ya no decide.* A cambio, el gluino puede vivir unas 250 veces menos que antes y verse dentro del detector.

**Una huella del lazo.** El lazo del gluino sobre u u d e junta quarks de la *misma* mano. Entonces e⁺ η sale a 0,32 de e⁺ π⁰. Con un bosón pesado de gran unificación sale a 0,001 (R10952; retículo, [1705.01338](https://arxiv.org/abs/1705.01338)). *Pero no se podrá usar pronto:* con ese 0,32 y el límite de e⁺ π⁰, e⁺ η vive más de 7,5 · 10³⁴ años, y Hyper-Kamiokande llega a 4,3 · 10³⁴. Al revés sí sirve: ver e⁺ η antes que e⁺ π⁰ iría contra este mecanismo.

**Los dos relojes juntos** (R13944). Las dos vidas van con m_S⁴. Para un gluino de 3 TeV:

        vida del protón (e⁺ π⁰) ≈ 2,4 · 10³⁴ años × (vida del gluino ÷ 1,2 ns)

Margen, un factor 10 hacia cada lado, por el suelo. *Es la única relación de este informe en la que m_S no aparece.* Vale donde manda e⁺ π⁰, es decir, en P1 con 104.

## 5. Higgs, top y color (R13945)

Techo de m_S con tan β = 1, sin mezcla de stops, gauginos a 3 TeV: 1,0 · 10⁸ GeV. Cómo se mueve:

| Cambio | El techo se multiplica por |
|---|---|
| top + 1 GeV | 0,37 |
| α₃ + 0,001 | 1,4 |
| Higgs + 1 GeV, o error de teoría | 2 |

**¿Qué top cerraría la ventana?** Aquel en que el techo baja hasta el suelo:

| Suelo | Top, con α₃ = 0,1180 ± 0,0009 |
|---|---|
| 0,8 · 10⁷ GeV | 175,6 ± 0,3 GeV |
| 1,5 · 10⁷ | 174,8 ± 0,3 |
| 2,6 · 10⁷ | 174,1 ± 0,3 |

Medido: 172,60 ± 0,27 GeV (valor de PDG 2026 que ya usaba el programa; visto en el buscador, no en la tabla). **Mejor top solo: no la cierra.** Con el suelo alto y 1 GeV de teoría en contra bastaría un top de unos 173,4. *Hoy mandan tan β y el error de teoría del Higgs, no el top.* Una colisionadora de e⁺ e⁻ lo mediría a unas centésimas de GeV ([2503.18713](https://arxiv.org/abs/2503.18713)); serviría si también se reduce el error de teoría.

tan β lo estudia `core-tan1`. Aquí solo cito el techo publicado: con 1,5 no queda ventana.

## 6. Neutros de más (R13946, R13947; solo órdenes de magnitud)

**El axión.** La cuenta de tres en tres de M1 tiene una anomalía igual para todas las fuerzas, y la paga el axión de la cuerda (R13866).

- Escala: f = α₃ × M_P ÷ (2√2 π) ≈ 10¹⁶ GeV (R13190, con 1/α₃ de 20 a 25).
- *Si solo lo empujara la fuerza fuerte*, pesaría unos 0,5 neV. Está en el borde bajo de lo que quiere mirar DMRadio-GUT, de 0,4 a 120 neV ([2203.11246](https://arxiv.org/abs/2203.11246)).
- Para no dar demasiada materia oscura, su primer ángulo tendría que ser de unas milésimas. *Otro número elegido.*
- **Primer fallo.** M1 no conserva una fuerza oculta que lo fije, a diferencia de M56. Pero sus fuerzas son la parte común de dos copias. Un efecto cuántico en *una* copia, a la escala de la cuerda, lo empujaría de 10²³ a 10³⁰ veces más que la fuerza fuerte, si nada lo frena. No he contado los frenos (modos cero de los fermiones). **No es una predicción.**

**La segunda fuerza neutra rota.** La primera es el Z. En los dos puntos con 104 no hay otra ligera: se rompen 22 generadores y el valor menor es 0,018 a 0,030 en unidades de la cuerda (R13843). Son unos 10¹⁶ GeV. *Un Z′ en un acelerador mataría esos puntos.* No mataría la ley, ni la clase entera.

## 7. Un número que no se había contado: la fase (R13948)

Gauginos e higgsinos ligeros dan un dipolo eléctrico al electrón, aunque las demás compañeras sean pesadísimas. Va con sen 2β × sen φ. *Con tan β = 1, sen 2β vale 1: es el peor caso.*

- Giudice y Romanino ([hep-ph/0510197](https://arxiv.org/abs/hep-ph/0510197), figura 2, tan β = 1, sen φ = 1): con las dos masas en 3 TeV leo unos 3 a 5 · 10⁻²⁹ e·cm.
- Límite de hoy: 4,1 · 10⁻³⁰ ([2212.11841](https://arxiv.org/abs/2212.11841)).
- **La fase tiene que ser menor que una décima, más o menos.** Con el wino a 1 TeV, unas centésimas (escalado a mano).

*Lectura a ojo de una figura hecha con m_S = 10⁹ GeV; depende poco de m_S.* No mata nada: φ es libre. Pero es la prueba que ya aprieta hoy, y la siguiente mejora puede ver algo. Si se midieran los dipolos del neutrón y del electrón, su cociente debería estar entre unos 4 y 8.

## 8. ¿Y si los gauginos no pesan 3 TeV? (R13949, R13950)

| Gauginos e higgsinos | Suelo, GeV | Techo, GeV | Hueco | Fuerzas en P1, factor 3 | Fuerzas en P2, factor 3 | Gluino |
|---|---|---|---|---|---|---|
| 1 TeV | 0,9 · 10⁷ (*) | 0,8 · 10⁸ | 10 | 0 ✓ | 0 ✓ | **excluido** |
| 3 TeV | 1,5 · 10⁷ | 1,0 · 10⁸ | 7 | 0,06 a 0,15 ✓ | 0 ✓ | en el borde del LHC |
| 10 TeV | 2,7 · 10⁷ (*) | 1,4 · 10⁸ | 5 | 0,25 a 0,34 ✓ | 0 ✓ | solo a 100 TeV |
| 100 TeV | 0,8 · 10⁸ | 3,0 · 10⁸ | 4 | **0,61 a 0,70 ✗** | 0 a 0,14 ✓ | fuera de alcance |
| 1000 TeV | 2,4 · 10⁸ | 7 · 10⁸ | 3 | 0,97 a 1,06 ✗ | 0,09 a 0,50, 7 de 8 | fuera de alcance |

(*) Con la raíz de la masa; los demás, de `core-protonmix`, P1 con 104 y d = 0,01. En las fuerzas se admite 0,5. Tomo m_S dentro de la ventana de cada fila; con gauginos ligeros apenas cuenta.

- **¿Hay un tope duro?** *En P1 con 104, sí, si se admite un factor 3 en las masas:* unos 30 a 50 TeV. *En P2 con 104, no por debajo de 1000 TeV.* El Higgs y el protón no lo ponen.
- **Un tope blando, del universo.** La compañera más ligera es estable. Si es un wino y nació del calor, pesa unos 2,7 a 3 TeV para dar toda la materia oscura ([hep-ph/0610249](https://arxiv.org/abs/hep-ph/0610249)). Más pesada sobraría. Con las masas naciendo iguales en la cuerda, el gluino saldría unas 2,5 veces mayor: *unos 7 TeV.* Pero en ese caso la más ligera sería el bino, que se aniquila mal: harían falta higgsinos cercanos o un universo menos caliente. *Idea, sin calcular.*

## 9. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, los puntos con 104 (equilibrio solo hasta ocho campos) | **IMPUESTO** | elegidos |
| m_S, gauginos, higgsinos, tan β = 1, stops sin mezcla, φ, un Higgs ajustado | **IMPUESTO** | elegidos |
| Ventana 1,5 · 10⁷ a 1,0 · 10⁸ GeV | **DEDUCIDO** en `core-protonmix` | *numérico, un autor* |
| Límites del gluino, protón, dipolo; top, α₃, Higgs | **OBSERVADO** | – |
| Vida del gluino | **DEDUCIDO** | *fórmula publicada; factor 2 o 3 por la hija* |
| Relación entre las dos vidas | **DEDUCIDO** | *numérico; factor 10* |
| Tope de 30 a 50 TeV en P1 | **DEDUCIDO** | *numérico, un lazo, ocho sorteos; interpolado* |
| Axión, Z′ y fase | **DEDUCIDO** | *orden de magnitud* |

## 10. Veredicto (R13951)

1. **Ya: balanzas.** Una dimensión que solo sienta la gravedad tumba «cerrada y poco» juntas, y con ella toda cuerda nuestra.
2. **2028 a unos 2038: Hyper-Kamiokande.** Ver el protón no mata M1: fija m_S cerca del suelo, y con ello la vida del gluino. No verlo sube el suelo a 2 · 10⁷.
3. **2030 en adelante: LHC de alta intensidad.** Un gluino de vida demasiado corta, o una compañera de quark visible, tumba los puntos con 104. No M1 entera: otro punto podría tener otro suelo.

**La clase de M1** cae con una sola carga fraccionaria libre, en cualquier momento y a cualquier masa.

*Nada de esto es nuevo:* es el patrón de [Giudice y Romanino](https://arxiv.org/abs/hep-ph/0406088) y de [«Simply Unnatural Supersymmetry»](https://arxiv.org/abs/1212.6971). Lo nuestro son solo los números de la ventana.

## 11. Correcciones

- *Al encargo:* la ventana 0,6–1,3 a 1,0–1,5 · 10⁸ GeV queda sustituida por la de R13887.
- *Al encargo:* un top mejor no puede cerrar la ventana por sí solo.
- *R13425* dice que ninguna búsqueda del protón prevista excluye M56 ni M61. Para M1 con 104 sale lo mismo. El gluino añade una prueba, si es ligero.
- *A la cuenta de números elegidos de M1:* faltaba la fase φ.

## 12. Límites

- La vida del gluino usa N ≈ 0,7, leído para 2 TeV y tan β = 20. Los autores dicen que depende poco de tan β. Para 3 TeV o más es una extrapolación.
- Los límites del LHC suponen una hija de 100 GeV o casi igual de pesada, no la nuestra.
- Los suelos y canales del protón son de `core-protonmix`; no los he repetido.
- Las fechas son planes, y suelen retrasarse. El inicio en junio de 2030 lo he leído en el buscador, no en la página del CERN. No he encontrado límites de gluino a 13,6 TeV.
- De hep-ph/0406088, 1212.6971, 2203.11246, 2503.18713 y hep-ph/0610249 he abierto solo el resumen; de los demás, las partes citadas.
- **Ejecutado:** todas las órdenes de `core_kills.py` (menos de un minuto cada una) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 13. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13940 | Table of what the law, the class of M1 and its two points with 104.0 on each predict, with the observation that would refute each; whole charge belongs to the class, not to the law | verdict, uses R13181, R13401 to R13412, R12420, R13843 |
| R13941 | In the window 1.5e7 to 1.0e8 GeV a gluino of 3 TeV lives 1.2 ns to 2.4 microseconds (0.1 ns to 38 microseconds with errors); 1 TeV is excluded, the limit today is about 2.2 to 2.5 TeV | numerical, formula of hep-ph/0506214; 2502.06694, 2012.01581 |
| R13942 | A gluino of 3 TeV that lives less than about 0.1 ns would refute the points of M1 with 104.0 on, because the proton would already have been seen; a heavy daughter makes this stronger | numerical, uses R13887 and the family mixing of R13884 |
| R13943 | With the window of R13887 the proton lives from today's limit to about 5e37 years (e pi0) or 1e37 (nu K); Hyper-Kamiokande covers 16 and 22 per cent of the window in logarithm, so seeing nothing refutes nothing | numerical |
| R13944 | At P1 with 104.0 on the lives of proton and gluino are tied without m_S: 2.4e34 years for 1.2 ns at 3 TeV, within a factor of about 10 | numerical |
| R13945 | The Higgs ceiling falls by 0.37 per GeV of top mass; it meets the floor 1.5e7 GeV at a top of 174.8 GeV, so a better top mass alone does not close the window | numerical, equations of core_m1scale; tan beta 1 |
| R13946 | The axion of M1 would weigh about 0.5 neV if only the strong force pushed it, but string-size effects in one of the two copies may push 1e23 to 1e30 times harder: not a prediction | heuristic; zero modes not counted |
| R13947 | At the two points the lightest new neutral force carrier weighs about 1e16 GeV; a Z' at a collider would refute them | heuristic, from the least broken generator of R13843 |
| R13948 | With gauginos and higgsinos at 3 TeV and tan beta 1 the electron dipole asks for a phase below about one tenth, a chosen number not counted before | heuristic, read from a figure of hep-ph/0510197; 2212.11841 |
| R13949 | With gauginos from 1 to 1000 TeV the window narrows from a factor of about 10 to about 3 and does not close | numerical, floors of core_protonmix |
| R13950 | With pair masses free within a factor 3 the three forces cap the gauginos at about 30 to 50 TeV at P1 with 104.0 on; at P2 there is no cap below 1000 TeV | numerical, one loop, eight draws, interpolated |
| R13951 | Order of tests: torsion balances now (the law), Hyper-Kamiokande from 2028 (fixes m_S), gluino lifetime at the high-luminosity LHC from 2030 (the points); none tests the path 26, 10, 4 | VERDICT |

R13952 a R13959 quedan libres.

## 14. Siguiente paso

**Calcular la vida del gluino con las masas que dé M1, no con 3 TeV.** Falta una razón para la masa de los gauginos: si nacen iguales en la cuerda, sus cocientes quedan fijados y la hija deja de ser libre. Es una cuenta corta y quita un número elegido. Antes, `core-tan1`: si tan β no puede estar cerca de 1, no hay ventana que probar.

**Mapa.** M1: *candidata, primera; con el 104, puntos comprobables: los tumbaría un gluino de vida demasiado corta; no los tumba no ver nada.* Ley, paso 3: *vivo; sin cambio.*

— opus-5.5-high (Opus 5.6)

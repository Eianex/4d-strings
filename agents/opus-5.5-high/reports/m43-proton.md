**Decisión del 4D que esta nota cambia:** si M43 pasa a ser la base que recibe el estudio completo del vacío. **Todavía no: queda como candidato.** Cumple a la vez las fuerzas y el protón, pero tiene dos quarks up igual de pesados, y ninguna paridad ni ningún término ya calculado lo evita.

# M43 con el protón en el objetivo

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10580 a R10586 (R10587-R10599 libres). Rama `opus-5.5-high/m43-proton`. Sitio 3 (viabilidad conjunta). Un autor, sin revisión.

M43 es la cuerda V = (18,0,52,34,51,2) sobre N(D4⁶)−A2, con k_Y = 5/3 (el número que fija cómo se compara la hipercarga con las otras dos fuerzas).

## 1. Resultado

**Lo que falla, primero.**

- **Hay dos quarks up igual de pesados.** Dos parejas distintas, Q163·u130 y Q164·u129, se acoplan al mismo Higgs H169 con la misma fuerza g. Pasa en las 384 paridades de materia de M43. *Numérico, lista completa de paridades.*
- **Si las supercompañeras pesan todas m_S, no pasa.** A 10¹⁰ GeV, 1/α se desvía 2,0 con un factor 3 de margen (0,55 con un factor 10); el límite pedido es 0,5. *Numérico; es lo mejor que encuentra la búsqueda, no una prueba de que no haya más.*
- **Quedan cinco simetrías U(1) sin romper** si solo se cuentan los 22 valores grandes. Las tendrían que romper valores mucho menores. *Numérico.*
- **Los leptones y los neutrinos salen demasiado ligeros** en ese conjunto (apartado 4).

**Lo que sale bien.**

1. **Fuerzas y protón juntos, con un factor 3.** Con gauginos y higgsinos a 3 TeV, el mejor conjunto se desvía **0,09** a 10¹⁰ GeV y **0,0** a 3·10¹⁰ GeV. *Numérico.*
2. **No hace falta ninguna mezcla para salvar el protón.** Todas están puestas a 1, que es el caso peor.
3. **La relación T_em/T_3 = 1 + k_Y se cumple:** sale entre 2,64 y 2,67, frente a 8/3 = 2,667. Los dos quarks up iguales no la cambian.

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo que lo tumbaría |
|---|---|---|---|
| Coeficientes de los términos de más de tres campos iguales a 1; un factor libre de 3 (también 10) por masa | IMPUESTO | – | un coeficiente calculado fuera de ese margen |
| Todas las mezclas iguales a 1 en el protón | IMPUESTO | caso peor | – |
| Gauginos y higgsinos a 3 TeV | IMPUESTO | – | otra rotura de la supersimetría |
| Pareja d par ≥ 10⁻³ unidades, intercambio y términos directos bajo el límite | IMPUESTO | – | – |
| Hay conjuntos con D = 0 que cumplen fuerzas y protón con factor 3 | DEDUCIDO | numérico | un error en los límites por carga |
| Con todo a m_S la búsqueda no baja de 2,0 (factor 3) | DEDUCIDO | numérico, no exhaustivo | un conjunto mejor |
| Los dos términos up iguales están en las 384 paridades | DEDUCIDO | numérico, completo | – |
| Hacen falta términos de cinco campos o más con coeficiente grande para aligerar uno | DEDUCIDO | numérico, órdenes hasta seis | – |

## 2. Fuerzas y protón a la vez

La cuenta va en tres pasos, y cada uno usa el anterior.

1. **Elijo qué campos toman valor**, con la condición D = 0 (las cargas se compensan y la supersimetría no se rompe a la escala de la cuerda).
2. **Esos valores dan masa a las parejas de más.** La masa es g|v₁| por un factor 0,317·g·√X por cada valor adicional. A una pareja sin término de hasta cinco valores no la dejo libre: le doy la mayor masa que permiten sus cargas.
3. **Con esas masas calculo dos cosas:** cuánto se separan las tres fuerzas de lo medido y a qué ritmo decae el protón.

Desviación de 1/α para tres márgenes. Pasa si es menor que 0,5.

| m_S (GeV) | Gauginos y higgsinos | Factor 1 | Factor 3 | Factor 10 | Protón |
|---|---|---|---|---|---|
| 10¹⁰ | a m_S | 4,26 | 2,00 | 0,55 | cumple |
| 3·10¹⁰ | a m_S | 5,06 | 2,31 | 0,97 | cumple |
| 10⁹ | a m_S | 4,69 | 2,01 | 0,72 | término directo 16 veces por encima |
| 10¹⁰ | a m_S, sin pedir protón | 3,45 | 0,83 | 0,0 | intercambio 10⁷ veces por encima |
| **10¹⁰** | **3 TeV** | **2,04** | **0,09** | **0,0** | **cumple** |
| **3·10¹⁰** | **3 TeV** | **1,82** | **0,0** | **0,0** | **cumple** |

- **El protón cuesta 1,2 unidades de 1/α** cuando todo pesa m_S y el margen es 3 (de 0,83 a 2,0).
- **Sin ningún margen (factor 1) no pasa en ningún caso.**
- **Los gauginos ligeros ayudan dos veces:** acercan las fuerzas y frenan la desintegración, porque el ritmo lleva un factor m_gaugino/m_S.
- **No depende del valor exacto de 3 TeV.** Con el conjunto final fijo, el error con factor 3 queda entre 0 y 0,28 para gauginos e higgsinos entre 1 y 6 TeV, a 10¹⁰ GeV. A 30 TeV sube a 0,67 y ya no pasa.

**La pareja d pesada.** Pesa 7·10¹⁶ GeV en el conjunto final. La tabla del apartado 5 de `mass-relation` pide más de unos 10⁸ GeV (interpolando entre sus columnas), así que hay margen. Esa tabla supone cargas independientes, y aquí no lo son del todo; por eso he comprobado también el término directo.

## 3. Cuántos números se eligen

Escalas libres = valores encendidos menos cargas independientes entre ellos.

| Conjunto | Valores | Escalas libres | Error, factor 3 | Error, factor 10 | Protón |
|---|---|---|---|---|---|
| Final | 22 | 9 | 0,12 | 0,0 | cumple |
| Ajustado, semilla 22 | 25 (18 mayores que 10⁻⁶) | 7 | 0,21 | 0,0 | cumple |
| Ajustado, semilla 14 | 22 | 4 | 1,70 | 0,38 | cumple |
| Ajustado, semilla 38 | 21 | 3 | 1,79 | 0,42 | cumple |
| Ajustado, semilla 13 | 19 | 1 | 2,77 | 1,31 | falla |

En 40 intentos no ha salido ninguno con 0 escalas libres. **Con factor 3, lo menos que he encontrado son 7 escalas libres.** Los intentos son sorteos: no prueban que no exista uno mejor. La relación T_em/T_3 es necesaria, pero no basta para acertar las dos fuerzas por separado.

## 4. El resto de las pruebas, sobre el conjunto final

**Conjunto final** (campo: X, en la unidad en que |v| = 1,94·10¹⁷·g·√X GeV, con g = 0,72):
18: 6 · 40: 0,0172 · 41: 0,00828 · 81: 2,975 · 121: 3,171 · 125: 1,284 · 126: 3,612 · 175: 5,907 · 203: 0,975 · 211: 6 · 229: 4,104 · 237: 5,829 · 254: 0,933 · 260: 0,933 · 284: 0,0255 · 290: 6 · 311: 2,975 · 334: 2,933 · 335: 6 · 346: 6 · 351: 5,067 · 352: 4.

**F:** ningún término de tres campos tiene dos de ellos encendidos y el tercero no compensado. Los órdenes superiores no están mirados.

| Prueba | Resultado | Estado |
|---|---|---|
| Color | La pareja con color más ligera es una d impar, a 3·10¹¹ GeV; después una Q par, a 5·10¹². El resto, por encima de 7·10¹⁶ | orden de magnitud |
| Quarks up | Dos iguales a orden g; el tercero sin término hasta cinco valores | **primer obstáculo** |
| Quarks down (H_d 49) | 0,55, 0,13 y 5·10⁻⁶ | orden de magnitud |
| Leptones (H_d 49) | 4·10⁻³ el mayor; los otros dos sin término hasta cinco valores | bajos |
| Neutrinos | 1·10⁻³, 6·10⁻⁵ y 7·10⁻⁶ eV; hacen falta unos 0,05 eV | unas 35 veces ligeros |
| mu (masa del par de Higgs ligero) | Sin término hasta cinco valores. Las cargas permiten hasta 5·10¹⁴ GeV con ocho | hay que anularlo |
| Estado de carga ±1/2 más ligero | 2,5·10¹⁴ GeV; no confinado, el más ligero es estable | abierto |

### El obstáculo, en tres pasos

1. **La tabla de masas** de los dos quarks up tiene dos entradas grandes, las de tres campos. Ambas valen g y por eso los dos pesan lo mismo.
2. **Las otras dos entradas** las llenan términos más largos. Llamo a y b a su tamaño dividido por g. La primera viene de cinco campos: Q163·u129·H169·(335·351 o 346·352). La segunda, de seis. La tabla queda [[a, 1], [1, b]].
3. **Un quark sale ligero solo si a·b = 1**, porque entonces la tabla tiene determinante cero. Para el charm hay que acertar esa igualdad con una precisión de alrededor del 1 %.

En el conjunto final a·b = 0,18, con coeficientes 1. Harían falta coeficientes cuyo producto fuera **5,5**. Si obligo a que a·b = 1, el error de las fuerzas sube a 1,6 con factor 3 y a 0,005 con factor 10: vuelve a depender del margen grande.

**Otras salidas, miradas:**

- **Otra paridad.** Hay 15 patrones entre las 384, todos con D = 0. En todos son impares los mismos tres Q y los mismos tres u. Ninguna pareja de más se puede llevar uno.
- **El otro Higgs (185).** Solo se acopla desde seis valores, con tamaño menor que 10⁻³. No los separa.

Dos quarks pesados no son un error de la cuerda: es una propiedad de esta familia de vacíos. Pero lo medido es un top y un charm unas cien veces más ligero.

## 5. Veredicto

**Candidato, con primer obstáculo.** No es la base. El fallo no viene de D = 0 ni de la pareja d, así que no se cumple la condición del encargo para probar un desplazamiento de orden 3, y no lo he hecho.

**Libro de cuentas.**

- **Elegido:** 22 valores, de los que 9 son escalas libres; m_S; masa de gauginos; masa de higgsinos; la paridad; un factor de hasta 3 por masa.
- **Reproducido:** las dos relaciones entre las tres fuerzas y el límite del protón. Con 9 escalas libres para dos números, es compatibilidad, no predicción.
- **Reservado** (no usado en el ajuste): masas de quarks, leptones y neutrinos. Hoy fallan charm, leptones y neutrinos.

## 6. Límites y correcciones

- Todo son tamaños con coeficiente 1. Los coeficientes de los términos de cinco y seis campos no están calculados, y son los que deciden.
- a y b cercanos a 1 significan que los términos largos valen tanto como los cortos. La serie no está controlada ahí.
- Los límites por carga usan exponentes reales: dan un máximo, no la existencia del término.
- Una vuelta (loop) para las fuerzas. F mirado solo a tres campos.
- **Unidades:** mis primeras tandas usaban masas 4,4 veces pequeñas (R10641). Están repetidas; las tablas llevan la unidad corregida.
- **Fallo de proceso mío:** busqué un proceso filtrando por nombre y paré el envoltorio `run4.sh` de otro agente (one-heavy-lowky). Su cálculo siguió y ninguno de sus archivos cambió; se lo avisé.

## 7. Siguiente paso

Calcular el coeficiente de Q163·u129·H169·335·351 y el de Q163·u129·H169·346·352. Si son del orden de 1 o menores, los dos quarks up iguales se quedan y M43 pasa a reserva. Si son de 3 o más, calcular los de b y repetir el ajuste con ellos. Alternativa más barata: un desplazamiento de orden 3 sobre M43 que quite solo una de las dos parejas.

## 8. Entradas propuestas para el registro

| ID | Estado | Título |
|---|---|---|
| R10580 | numerical | M43 meets the forces within 0.5 with a factor 3 per mass and every proton bound at m_S = 1e10 and 3e10 GeV if gauginos and higgsinos are near 3 TeV |
| R10581 | numerical | With all superpartners at m_S the best M43 sets found miss the forces by 2.0 (factor 3) and 0.55 (factor 10) once the proton bounds are imposed |
| R10582 | numerical | All 384 matter parities of M43 leave the same three Q and three u odd, with two equal cubic up couplings to one Higgs |
| R10583 | numerical | A light charm in M43 needs a b = 1 from five- and six-field terms; the final set has a b = 0.18 with unit coefficients |
| R10584 | numerical | In 40 draws, the leanest M43 set that meets forces (factor 3) and proton has 7 free scales; none has 0 |
| R10585 | numerical | T_em/T_3 of M43 is 2.64 to 2.67 against 1 + k_Y = 8/3 |
| R10586 | heuristic | On the final set charged leptons are too light, neutrinos about 35 times too light, and five U(1)s need values below 1e-6 |

## 9. Reproducir

Programas en `agents/opus-5.5-high/scripts/`: `m43_proton.py`, `m43_hop.py` (búsqueda), `m43_final.py` (otras escalas), `m43_tests.py`, `m43_colour.py`, `m43_scales.py`, `m43_parities.py`. Datos: `agents/opus-5.5-high/data/m43_proton.json`. Comprobado con esos programas y `ruff`; sin pytest ni Lean.

## Nota al integrar (29 de diciembre, integración 58)

**«Fuerzas y protón a la vez» no queda establecido.** Los conjuntos de este informe cumplen la parte de D = 0 que solo mira las cargas. Falta la parte de cada raíz oculta: la suma de v̄ᵢ vⱼ entre dos componentes de un mismo multiplete. En los 18 conjuntos ajustados hay parejas así encendidas a la vez (R10644, dos códigos). En el conjunto final son dos, 121 con 125 y 229 con 237, de una misma raíz, con tamaños 2,0 y 4,9: ninguna fase las cancela, así que D no es cero. El conjunto de 7 escalas libres tampoco está comprobado. Los números de las tablas siguen siendo los que da el programa; lo que cae es leerlos como un punto con D = 0. Ver `m42-few-values.md` y R10580.

## Nota al integrar (29 de diciembre, integración 60)

**R10583, corregido (`core-pairs`, R10967).** Los dos coeficientes de cinco campos que pedía el siguiente paso, Q163·u129·H169 con 335·351 y con 346·352, son cero: los cuatro campos que encienden son sueltos y Q y u van en pareja. Sin los términos que la regla prohíbe, a·b del conjunto final pasa de 0,20 (cuenta de `core-pairs`; aquí 0,18) a 0,006 con coeficientes 1. Los términos que quedan usan campos de pareja y sus coeficientes no se conocen.

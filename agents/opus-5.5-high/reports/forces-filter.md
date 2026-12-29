**Decisión del 4D que esta nota cambia:** qué cuerda del giro 1/6 merece el próximo vacío. **Ninguna cuerda nueva lo merece todavía.** M33 sigue delante; hay tres cuerdas de reserva ordenadas, cada una con un obstáculo conocido. Y cambia lo que hay que pedir al próximo desplazamiento: las parejas que juntan las fuerzas no deben llevar carga del sector oculto que condensa.

# FORCES-FILTER: dos filtros rápidos antes de abrir un vacío

> **Nota (integración 57, 29 de diciembre de 2026).** **Corregido por [colour-24.md](colour-24.md).** Las 24 cuerdas pasaban con masas libres. Con las masas por órdenes no se ha hallado ninguna que pase con holgura (R10460). M36 y M37, además, no tienen solución con los grupos que confinan enteros (R10463); pasan de abiertas a en reserva. La búsqueda es parcial.

> **Nota (integración 56, 29 de diciembre de 2026).** **M37:** que u u d e y Q Q Q L directos estén prohibidos no protege al protón; el intercambio de una pareja d crece al bajar el valor que rompe la simetría (R10444). M33, el control, pasa a la reserva (R10406).

> **Nota (integración 55, 29 de diciembre de 2026).** Registrado como R10380 a R10392. Las candidatas 1, 2 y 3 se llaman **M36, M37 y M38**. **Corregido al integrar (R10392):** el «de regalo» del apartado 3 es falso cuando hay un U(1) anómalo. No quedar ninguna U(1) sin masa no implica que se permitan masas de Majorana: en M37, 4 de las 128 paridades que pasan la prueba las prohíben a todo orden, porque D = 0 deja compensar la carga anómala con un signo y no con el otro (`forces_filter_majorana.py`). Las listas no cambian: el programa mira los neutrinos aparte. **En el mapa:** M33 y M30 son *candidatas*, no «vivas»; M36 y M37 quedan *abiertas* hasta que cierre `colour-24`, y M38, en reserva. La regla de las fuerzas supone masas libres.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10380 a R10399. Rama `opus-5.5-high/forces-filter`. Una sola persona autora, sin revisar. No he resuelto ningún vacío ni construido cuerdas nuevas.

**Palabras.** x = 1/α en la escala de la cuerda. m_S = masa común de las supercompañeras. M = 5,27·10¹⁷·g GeV, escala de la cuerda. k_Y = normalización de la hipercarga (5/3 es la de SU(5)). «Pareja extra» = materia de más, fuera de las tres familias, que puede tener masa. Q, u, d, e, H = parejas con los números de esas partículas. «Pareja fraccionaria» = pareja con carga eléctrica fraccionaria. «Oculto» = grupo que no actúa sobre las partículas conocidas. A₁, A₂, A₃ = 1/α de hipercarga, fuerza débil y fuerte, llevadas a M sin parejas extra. V = desplazamiento, en las coordenadas de `sixth-lattices`. «Orden n» = el término pide n campos neutros encendidos.

## 1. Resultado

**Primero, lo que falla.**

1. **Las dos cuerdas con dos grupos ocultos no sirven para fijar el dilatón con m_S alto.** Pasan los dos filtros y conservan enteros SU(4) × SO(8). Pero sus ocho dobletes de ayuda llevan carga de SO(8). Las fuerzas los quieren ligeros; la condensación los quiere pesados. Con las mismas masas para las dos cosas solo caben con m_S de unos 10⁶ GeV, o 10⁷ si se relaja la condición (*heuristic*).
2. **M33 tiene ese mismo problema.** Sus fuerzas piden x ≥ 19,75 para m_S ≥ 10⁹ GeV. Un grupo oculto con C = 3, 4 o 5 pide bastante menos. Con SU(4) cuadra solo para m_S ≲ 10^7,4 GeV (*heuristic*).
3. **La mejor cuerda nueva tiene el top y el bottom en dobletes Q distintos** a tres campos. La mezcla medida V_tb ≈ 1 no sale a primer orden.
4. **Pasar el filtro de fuerzas es necesario, no suficiente.** Aquí las masas de las parejas son libres. `m34-base` acaba de ver que en M34 no lo son, y el máximo de m_S baja de 7·10¹⁰ a 1,3·10⁹ GeV. Lo mismo puede pasar con cualquiera de esta lista.

**Lo que sale.**

5. Una **regla cerrada** dice, antes de calcular nada, qué parejas juntan las fuerzas (sección 2).
6. Una **prueba de una línea** dice si queda una fuerza U(1) de más y si los neutrinos pueden tener masa de Majorana (sección 3).
7. Pasan los dos filtros **15 cuerdas de `sixth-shifts`** (M30 entre ellas) y **9 de `sixth-lattices`**, no dos como decía R10286.

| Enunciado | Tipo | Estado |
|---|---|---|
| Un lazo, sin umbrales de la cuerda, tolerancia 0,5 en cada 1/α | IMPUESTO | – |
| Masas de las parejas extra libres entre m_S y M | IMPUESTO | – |
| Cuerdas, hipercarga y paridades: las de las dos listas | IMPUESTO | – |
| Top a tres campos; pareja oculta C ≥ 2 pedida entera donde se dice | IMPUESTO | – |
| Regla de las fuerzas con la «ayuda» p | DEDUCIDO | *symbolic* (sección 2) |
| Tabla del mayor x por k_Y, número de Q y m_S | DEDUCIDO | *numerical* |
| Prueba de una línea para U(1) y Majorana | DEDUCIDO | *symbolic*, solo D = 0 |
| 15 + 9 cuerdas pasan las dos pruebas | DEDUCIDO | *numerical*, búsqueda parcial (sección 7) |
| x de M33 no casa con su oculto a m_S ≥ 10⁹ GeV | DEDUCIDO con supuestos | *heuristic* |
| **Contraejemplo** a «hacen falta parejas Q» (lectura de R9187 y R9189) | | *numerical*: la candidata 1 no tiene ninguna |
| **Contraejemplo** a «solo M33 y M34 pasan» (R10286) | | *numerical*: V = (17,0,9,54,26,1) |

## 2. La regla de las fuerzas

Cada pareja extra de masa m aporta l = ln(M/m)/2π. Va de 0, si pesa como la cuerda, a T = ln(M/m_S)/2π, si pesa como las supercompañeras. Sean y, w, c lo que suma a la hipercarga, a la fuerza débil y a la fuerte. Las tres fuerzas se juntan cuando:

- fuerte: Σ c·l = A₃ − x
- débil: Σ w·l = A₂ − x
- hipercarga: Σ y·l = A₁ − k_Y·x

Se combinan las tres para quitar lo que da una familia completa. Llamo **ayuda** a p = w + ⅔c − y. Queda una sola condición:

**Σ p·l = D(x) = A₂ + ⅔A₃ − A₁ + (k_Y − 5/3)·x**

| Pareja | Q | d | H | u | e | doblete Y = 0 | triplete Y = 1/6 | singlete de carga q |
|---|---|---|---|---|---|---|---|---|
| Ayuda p | **+4** | 0 | 0 | −2 | −2 | **+1** | **+1/2** | −2q² |

D es siempre positivo en esta ventana. Con k_Y = 5/3 vale 13,9 a m_S = 10⁹ GeV y 15,9 a 10¹¹. De ahí:

- **Ayudan** las parejas Q y las fraccionarias de hipercarga pequeña. **Estorban** u, e y los singletes con carga. d y H no cambian la ayuda; sirven para ajustar la fuerte y la débil.
- **Cada unidad de k_Y por encima de 5/3 pide x unidades más de ayuda.** Por eso k_Y grande obliga a un acoplo fuerte.
- **Pocas parejas a m_S no basta.** Si ninguna pesa menos de ε·M, hace falta Σp·n ≥ 2πD/ln(1/ε), con n el número de parejas de cada clase. Con ε = 10⁻³, k_Y = 5/3 y m_S = 10⁹ GeV: ayuda ≥ 11 a 12. La fuerte y la débil dependen de x: 10 y 9 con x = 25, 24 y 22 con x = 10.

Mayor x posible con solo parejas Q, d y H y sin tolerancia. Un guion es «imposible»; los u y e empeoran estos números.

| k_Y | m_S = 10⁹: 1 / 2 / 3 Q | m_S = 10¹¹: 1 / 2 / 3 Q |
|---|---|---|
| 5/3 | 25,25 / 25,25 / 25,25 | – / 26,75 / 26,75 |
| 2 | – / 20 / 20 | – / 14,25 / 21,25 |
| 7/3 | – / 16,5 / 16,5 | – / 6,75 / 17,75 |
| 8/3 | – / 12,5 / 14 | – / 4,25 / 14,5 |
| 3 | – / 9,25 / 12,25 | – / 3 / 10,75 |
| 11/3 | – / 6 / 9,75 | – / 2 / 7,25 |

Las tablas de 10¹⁰ y 5·10¹¹ GeV y otras k_Y están en `data/forces_filter_rule.json`.

## 3. La prueba de la U(1) de más

**Una U(1) queda sin masa si, y solo si, todos los campos neutros que la paridad deja encender con D = 0 tienen carga cero bajo ella.** En la práctica: se juntan las cargas de esos campos, la hipercarga y las raíces de los grupos sin romper. Si el rango es completo, no queda ninguna U(1) de más.

Y de regalo: si no queda ninguna, la carga de dos neutrinos derechos se puede compensar con campos encendidos. La masa de Majorana está **permitida** por las cargas a algún orden. No dice a qué orden ni con qué tamaño.

M32 falla con todas sus paridades con top: siempre queda una U(1). Coincide con R10363.

## 4. Cuántas pasan

| Lista | Cuerdas distintas | Fuerzas a 10⁹ | Fuerzas a 10¹¹ | Fuerzas a 5·10¹¹ | Pasan las dos |
|---|---|---|---|---|---|
| `sixth-shifts`, hijas de M30 | 427 | 133 | 69 | 45 | 15 en total |
| `sixth-shifts`, hijas de M31 | 335 | 92 | 55 | 38 | (incluidas arriba) |
| N(D4⁶) − A2 | 6 214 | 331 | 118 | 93 | 8 |
| N(A5⁴D4) − A2 | 7 427 | 248 | 53 | 30 | 1 (M34) |
| N(A2¹²) − A2 | 800 de 5 956 | 2 | 0 | 0 | 0 |

**De `sixth-shifts`.** M30 pasa ella misma: 4 de sus 40 paridades. Casi todas las demás tienen k_Y = 3, dos parejas Q y E6 oculto entero. Son estrechas: x ≤ 4,25 a m_S = 10¹¹ GeV y alguna pareja por debajo de 10⁻⁶ M. La más holgada es una hija de M31 con k_Y = 2, sobrante [1 Q, 2 u, 9 d, 16 H, 3 e]: x de 1 a 23,5, pero con dos up iguales, sin bottom a tres campos y un solo E6. **Ninguna pasa con dos grupos ocultos.**

**M33 y M34, comprobadas con mi código.** Salen igual que en `sixth-lattices`: ninguna U(1) de más, todas las parejas con masa permitida y neutrinos de Majorana.

| | M33 | M34 |
|---|---|---|
| Mayor m_S con masas libres | 10¹¹ GeV | 8·10¹⁰ GeV |
| x a 10⁹ / 10¹⁰ GeV | 19,75–26,25 / 23,25–26,25 | 10–18,5 / 14,75–18,5 |
| u u d e | no hasta orden 10 | orden 1 |
| Q Q Q L | orden 4 | orden 3 |
| μ | orden 2 | orden 2 |
| Oculto y x a la vez (*heuristic*) | C = 4: m_S ≲ 10^7,4 GeV; C = 5: ≲ 10^8,1 | C = 5: m_S de 1 a 4·10⁹ GeV |

Los órdenes son el mínimo entre todas las elecciones de campos, no los de un vacío. En M34, `m34-base` ya los hizo con conjuntos concretos y su número manda.

## 5. Las tres de la lista, en orden

Todas son del retículo N(D4⁶) − A2 con k_Y = 5/3. Detrás de M33.

| | Candidata 1 | Candidata 2 | Candidata 3 |
|---|---|---|---|
| V | (17,0,9,54,26,1) | (17,0,33,25,24,3) | (18,0,37,63,110,3) |
| Sobrante [Q,u,d,H,e] | [0,0,5,7,0] | [0,1,4,5,1] | [0,0,9,9,0] |
| Dobletes Y=0 / tripletes Y=1/6 | 4 / 4 | 6 / 2 | 8 / 0 |
| Mayor m_S, masas libres | 2,8·10¹¹ GeV | 5,6·10¹¹ GeV | 4·10¹² GeV |
| x a 10⁹ / 10¹¹ GeV | 6,75–27,25 / 16,75–29 | 13,5–26,25 / 22–26,5 | 6,75–22,75 / 16,75–24 |
| Familias con masa a tres campos (up, down, leptón) | (1,1,1) | (1,0,1) | dos up |
| u u d e | orden 5 | no hasta orden 10 | orden 4 |
| Q Q Q L | orden 6 | orden 10 | orden 3 |
| μ | orden 1 | orden 5 | orden 1 |
| Oculto entero | SO(8) × SU(2)² | SO(8) × SU(2)² | **SU(4) × SO(8)** |
| **Primer obstáculo** | top y bottom en Q distintos; un solo grupo oculto grande | sin bottom a tres campos; un solo grupo oculto grande | fuerzas y condensación piden masas opuestas; dos up pesados |

Notas:

- **Candidata 1.** Bottom y tau comparten el mismo Higgs, el campo 313. Es la única de las 9 con una familia pesada, u u d e a orden 5 y ventana ancha. El Q del top (253 o 254) está en un sector y el del bottom (87) en otro. V_tb tendría que venir de mezclas a orden superior; no las he calculado. El intercambio de tripletes d para el protón queda abierto.
- **Candidata 2.** De las tres, la mejor en protón directo. En 128 paridades conserva SO(8) entero, da masa a todas las parejas y deja Majorana a seis neutrinos. La paridad de la tabla de órdenes (u u d e, Q Q Q L, μ) es otra que rompe SO(8): hay que repetirlos. El intercambio de tripletes d también queda abierto.
- **Candidata 3.** Tiene una casi gemela, V = (18,0,37,78,56,3), con sobrante [0,0,9,7,0] y el mismo problema.

## 6. Qué debe cambiar el próximo desplazamiento

1. k_Y cerca de 5/3, como mucho 2.
2. Ayuda total de 11 a 13 o más, con dobletes o tripletes de hipercarga pequeña o con tres parejas Q. Pocos u y e.
3. **Que las parejas que ayudan no lleven carga de los dos grupos que condensan.** Es la condición nueva y la que falla en la candidata 3.
4. Que top y bottom vivan en el mismo Q.

## 7. Límites

- Un lazo, sin umbrales de la cuerda. Un umbral de unas pocas unidades mueve las fronteras.
- Masas libres. D = 0 y F = 0 pueden fijarlas, como en M34. F = 0 no se ha tocado.
- La relación entre x, m_S y el grupo oculto es un ajuste a la tabla de `dilaton-target`, *heuristic*.
- Hasta 400 paridades por cuerda y 80 intentos por combinación. Una cuerda que «falla» aquí puede tener una paridad que no miré. Un «pasa» sí es firme dentro de lo dicho.
- En los retículos solo probé paridades si las fuerzas pasaban a 10¹⁰ GeV. Del retículo A2¹² solo hay 800 de 5 956. Excluí cuerdas con cargas fraccionarias sueltas.
- Ninguna masa, mezcla ni cociente bottom/tau calculados.

**Contabilidad.** *Elegido:* giro, retículo, V, hipercarga y paridad. *Reproducido:* tres familias; que las fuerzas **pueden** juntarse; masas de Majorana permitidas. *Reservado y sin abrir:* masas y mezclas, V_tb, bottom/tau, vida del protón, F = 0.

## 8. Correcciones

- **R10286** («exactamente dos»). La búsqueda miró las 400 paridades con más campos pares y pedía además un solo up pesado y como mucho un down y un leptón. Entre las de menos campos pares hay más. Las 9 cuerdas pasan también con las funciones de `sixth_lattices_*.py`: cero U(1) de más, cero parejas sin masa, mismos rangos.
- **R9187 y R9189** siguen bien para parejas ordinarias. Se amplían: las fraccionarias de hipercarga pequeña también ayudan.

## 9. Comprobaciones

- La fórmula frente a la optimización lineal de `m32_forces.py`: iguales en 4 contenidos × 3 valores de m_S. Reproduce M32 (8·10⁶ GeV) y M30 (8·10¹¹ GeV).
- La prueba de paridades frente a R10363 (M32) y a M33, M34 y M35.
- Las 9 cuerdas de retículo, con el segundo código citado arriba.
- `ruff` limpio. Sin pytest ni Lean.

Programas en `agents/opus-5.5-high/scripts/`: `forces_filter_rule.py`, `forces_filter_lists.py`, `forces_filter_parity.py`, `forces_filter_columns.py`, `forces_filter_joint.py`. Datos en `agents/opus-5.5-high/data/`: `forces_filter_rule.json`, `forces_filter.json` (las 30 filas, con repeticiones, que pasan), `forces_filter_joint.json`. Las listas completas intermedias no se guardan; se rehacen con `forces_filter_lists.py` y las listas de las dos ramas.

## 10. Registro propuesto

| ID | Status | Title |
|---|---|---|
| R10380 | symbolic | One-loop unification reduces to Σ p l = A₂ + ⅔A₃ − A_Y + (k_Y − 5/3)x; Q pairs and small-hypercharge exotics help, u and e pairs hurt |
| R10381 | numerical | Largest 1/α at the string scale by k_Y, number of Q pairs and m_S |
| R10382 | symbolic | Least help, colour and weak content for no extra pair below εM |
| R10383 | symbolic | At D = 0 a U(1) stays massless iff all allowed even neutral fields are neutral under it; if none is left, charges allow every Majorana mass |
| R10384 | numerical | 15 distinct sixth-shifts strings, M30 included, pass both filters; none with two hidden groups |
| R10385 | numerical | 9 strings of the scanned lattices pass both filters (corrects R10286) |
| R10386 | numerical | V = (17,0,9,54,26,1): one heavy family, bottom and tau with one Higgs, but top and bottom in different Q |
| R10387 | numerical | V = (17,0,33,25,24,3): no uude up to order 10, no cubic bottom |
| R10388 | numerical | Two strings pass both filters with SU(4) × SO(8) unbroken |
| R10389 | heuristic | Those two cannot use one set of masses for forces and condensates at m_S ≥ 1e9 GeV |
| R10390 | numerical | Second code confirms the forces window and parity result of M33 and M34 |
| R10391 | heuristic | The 1/α that M33 needs does not match hidden C = 3 to 5 at m_S ≥ 1e9 GeV |

Libres: R10392 a R10399.

## 11. Mapa y siguiente paso

- M33: **vivo**, con el aviso del punto 2. M30: **vivo**. M34, M32: **en reserva**.
- Candidatas 1 y 2: **candidato**. Candidata 3 y su gemela: **en reserva**. Etiqueta corta, a cargo de la coordinación.

**Siguiente paso exacto.** Si M33 cae en `m33-base`, tomar la candidata 1 y calcular dos cosas antes de buscar vacío: el orden al que se mezclan los Q 253/254 y 87, y si D = 0 y F cúbica obligan a que pese una pareja con color (`m34_colour.py`). Si alguna falla, lo mismo con la candidata 2.

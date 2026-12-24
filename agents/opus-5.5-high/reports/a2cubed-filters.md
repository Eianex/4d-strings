# Los 78 contenidos de a2cubed por cuatro filtros baratos

`opus-5.5-high` (Opus 5.6), tarea a2cubed-filters, 24 de diciembre de 2026. IDs R7098 a R7107, solo propuestas. El criterio, escrito antes de calcular, va al final.
Palabras: «vev» es el valor de un campo en el vacío; «orden n», que un término lleva n vevs; «copia elegida», un par extra cuya masa se pone a mano para que encajen las fuerzas.

## Resultado

1. **Sí hay contenidos que pasan fuerzas, top y protón a la vez: 7 de 78.** Son 27, 37, 40, 47, 51, 55 y 65. El 28 no está: pasa fuerzas y top, pero solo tiene paridad de materia, que permite QQQL.
2. **No hay ninguna pareja de condiciones que se excluya.** Pasan 50 las fuerzas, 43 el top y 18 el protón; las tres parejas tienen 27, 16 y 10 contenidos. Top y protón coinciden en 10, y por azar tocarían 9,9.
3. **Los dos que probé a fondo, 47 y 37, no llegan al final.** Lo que choca es otra pareja: **F = 0 y masa para los pares extra**. Al minimizar V sale V = 0, pero en el 47 quedan sin masa de 15 a 22 pares a seis vevs.
   En el 37 el mejor mínimo deja solo dos pares sin masa, y ahí el H_u que queda ligero no es el del top. Es una búsqueda, no una prueba de imposibilidad.
4. **Dos correcciones a los datos de entrada.** El 26 no tiene D = 0 con su simetría (pasaba porque solo se miraba la parte de Cartan). El 55 sí lo tiene, y los barridos con una componente por multiplete daban «no encontrado».
5. **De la lista ancha, B8CDD4279DA2 es el mejor de los cuatro que revisé:** 17 pares, B + L − 2Y exacta con justo 3 neutrinos N, top cúbico y fuerzas con 2 copias elegidas. Tampoco tiene todavía un vacío completo.

## 1. Los siete que pasan

| contenido | pares | simetría con D = 0 (caracteres) | singletes netos | y_t / g | ¿bottom cúbico con el Q del top, dentro de la simetría? | fuerzas (copias elegidas) |
|---|---|---|---|---|---|---|
| **47** | 29 | trialidad bariónica (24) | 0 | 1,26 y 1,12 | sí | 2: d, Q |
| **37** | 26, más uno que se come un vector | B + L − 2Y (2 con 3 N; hay otros con −6, 12 y 21) | 3 | 1,26 | no | 2: d, Q |
| 27 (hermana) | 26 | trialidad bariónica (6) | 0 o 9 | 1,26 | sí | 2: d, Q |
| 51 (hermana) | 29 | B + L − 2Y (2) | 3 | 1,26 | no, orden 1 | 3: dos d, W |
| 65 | 36 | trialidad bariónica (12) | 9 | 1,12 y 1,0 | no | 2: d, Q |
| 40 | 26 | trialidad bariónica (6) | 9 | 1,12 | no | 3: dos d, W; m_S hasta 10⁶ GeV |
| 55 | 30 | trialidad bariónica (1 de 3) | 9 | 1,26 y 1,12 | no | 2: d, Q |

- «Q» es un par de dobletes de quarks y «W» un triplete débil. Las fuerzas valen con todas las demás masas en la escala de cuerda y con **tripletes de color ligeros**, lo que solo se permite porque la simetría prohíbe también su intercambio.
- **Trialidad bariónica** hace estable al protón a todo orden, pero deja QLd, LLe y L H_u. Esos términos tienen que salir pequeños por el orden en vevs. No lo he comprobado.
- **El top tiene que cuadrar dentro de la simetría.** El 31 pasa los filtros por separado, pero su acoplo cúbico no usa los Q, u y H_u que quedan ligeros. En el 51 solo vale con B + L − 2Y. En el 40, B + L − 2Y deja −6 singletes netos, o sea neutrinos sin masa: solo cuenta su trialidad.
- **Hexalidad:** ninguno de los 78 (`local-hexality`, R6981).

## 2. Qué deja fuera a los otros 71

| condición | pasan | por qué |
|---|---|---|
| fuerzas, tripletes ligeros permitidos | 60 | hace falta un par de peso positivo en (2, 3, −3): Q, W, octete o sextete. 57 lo tienen y 56 encajan (el 30 se queda en 0,66). De los 21 sin él, solo encajan 0, 9, 25 y 71, con un vector ligero de tipo e |
| fuerzas, d y u ≥ 10¹⁶ GeV | 42 | |
| lo mismo, con ≤ 4 copias y sin vector ligero | 6 | 28, 46, 57, 60, 62 y 66: **justo los que tienen octete o sextete**, menos el 30. Con top cúbico solo quedan 28 y 66 |
| top cúbico con una familia pesada | 43 | |
| protón, con D = 0 en la parte de Cartan | 18 | con todos los generadores son 17 (cae el 26) |

- **La razón de fondo es la segunda y tercera fila.** Con paridad sola, los tripletes de color deben pesar 10¹⁶ GeV y las fuerzas piden octete o sextete. Con una Z₃ que proteja al protón, los tripletes pueden ser ligeros y basta un par Q o W.
- Ningún contenido con octete o sextete tiene Z₃ protectora (0 de 7). Por azar tocarían 1,6, así que no es una regla demostrada.
- **66** es el único parecido al 28 dentro de los 78: octete y W elegidos, m_S hasta 10¹⁴ GeV, y_t = 1,0, bottom de orden 1. Solo tiene paridad de materia.

## 3. Pruebas 3 a 5 en 47 y 37

Los elegí por el recuento de singletes: 47 no fuerza ninguno sin masa y 37 da justo 3 neutrinos. El segundo código (reglas de a2cubed-51-check) hace todo salvo la elección de los conjuntos.

**Contenido 47 con trialidad bariónica, 38 vevs, D = 0 exacto, F sin imponer:**

| | órdenes | tamaño con todos los vevs a 0,3 |
|---|---|---|
| up | 0, 2, 2 | 1,0; 0,09; 0,04 |
| down | 0, 1, 6 | 0,64; 0,19; 2·10⁻⁴ |
| leptones | 1, 3, 5 | 0,23; 0,007; 0,001 |
| μ | 4 | 0,01 en unidades de cuerda: 10¹⁶ GeV, demasiado |

Los tres rangos son 3 y la jerarquía tiene buen aspecto. Quedan abiertos a siete vevs un Q y dos e. Las fuerzas encajan (0,18) con cuatro copias elegidas y un vev de 0,5.
Con H_u protegido a todo orden siempre quedaron al menos tres pares sin masa (búsqueda en 15 o más de los 24 caracteres).

**Mínimo de V** (W hasta grado 6, coeficientes al azar, todos los campos invariantes libres):

| contenido | V | U(1) rotos | pares sin masa a 6 vevs, además del Higgs | top |
|---|---|---|---|---|
| 47, 10 sorteos | 0 (10⁻³²) | 12 a 14 de 14 | 15 a 22 | sigue: 0,8 a 1,5 |
| 37, 3 sorteos | 0 | 14 de 14 | 16, 13 y 2 | se pierde: el H_u cúbico pesa |
| B8CDD4279DA2, 10 sorteos | 0 | 14 de 14 | 8 a 12 | sigue en la mayoría |

- **Por qué pasa.** En el conjunto con muchos vevs, casi todos los términos cúbicos de W tienen sus tres campos encendidos. F = 0 apaga uno de cada término, y con menos campos encendidos hay menos productos que den masa.
- V = 0 es el mínimo absoluto, así que la supersimetría queda sin romper a este grado. No he buscado mínimos con V > 0.
- Con F = 0 impuesto término a término (W hasta grado 6) **sí** existen conjuntos en 47 y en B8CDD con D = 0, todos los U(1) rotos y todas las masas permitidas por las cargas. Pero muchas llegan después de siete vevs.

## 4. Segundo código para cuatro contenidos anchos

Ya está en #857. No usa `a2cubed_proton_*` ni `wide_*`; comparte la definición, la torsión y la función de partición.

| contenido | lo que se afirmaba | mi resultado |
|---|---|---|
| B8CDD4279DA2 | simetría exacta y fuerzas | **de acuerdo**: B + L − 2Y plana en 32 caracteres, siempre con 3 N; trialidad en 16 |
| 2AD64AE1B09D | B + L − 2Y y fuerzas | **de acuerdo**: 8 caracteres planos. Proteger H_u deja un U(1), y en los dos conjuntos mirados el H_u ligero no es el del top |
| ADE85C047396 | simetría contra udd, QQQL y uude | **en desacuerdo** si μ está permitido: B + L − 2Y pasa D = 0 en Cartan, pero el grupo extra nunca se rompe del todo. No hay R-simetría de orden 3 con tres familias iguales y Yukawas |
| 551D40AD725A | H_u protegido y 2 copias | **de acuerdo** en eso, con octete y W; pero con H_u protegido siempre quedó algún par sin masa a todo orden (60 sorteos). Con un solo d sin masa, el rango up es 1 o 2 |

La diferencia de una componente en 551D es el peso cero del octete, que es doble y la segunda lista cuenta una vez.

## 5. Qué es calculado, qué es supuesto

- *Numérico, reglas exactas:* acoplos cúbicos, caracteres, D = 0 «sí». *Simbólico:* los pesos (2, 3, −3). *Numérico, a un lazo y sin umbrales:* fuerzas.
- **El «no» de D = 0** (26, dos de los tres caracteres del 55 y ADE85) sale de mínimos cuadrados desde muchos arranques, que dan siempre el mismo valor. No hay certificado exacto.
- Los órdenes son cotas inferiores. Los coeficientes de W son al azar, también los cúbicos en el mínimo de V.
- Los conjuntos de vevs son una búsqueda: «no encontrado» no es «imposible». En B8CDD el fallo con H_u protegido solo se probó con pocos caracteres.
- **Corrección a mi primer aviso en #857:** dije que H_u protegido y rango up 3 nunca salían juntos. Sí salen, en B8CDD y en 551D, pero siempre con dos o más pares sin masa a todo orden. Lo que no apareció es H_u protegido, rango 3 **y** todos los pares con masa. El rango es una cota superior: cuenta también los Q y u extra.
- 27, 51 y 28 no los toqué. 40, 55 y 65 pasan los filtros, pero no tienen pruebas 3 a 5.
- **Comprobado:** 16, 18, 28 y 51 dan los números publicados; los caracteres de orden 3 coinciden con `a2cubed-51-neutrinos` en los contenidos comunes que comparé. `ruff` limpio. No ejecuté pytest, Lean ni Actions.
- **Aviso sobre `a2cubed_proton_scan.jsonl`:** los caracteres guardados de 1, 19, 25, 32, 36, 37, 42, 55, 65 y 68 están escritos en otra base y no se reproducen con el código actual. Los repetí a orden 3 (`a2cubed_filters_rescan.jsonl`), con los mismos recuentos. Los conjuntos guardados de 47 y 37 en `a2cubed_proton_vacua.jsonl` usan otra numeración.

## 6. Cómo usarlo con los 91 contenidos nuevos

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=$PWD:<repo>/src`:

- `python a2cubed_filters.py wide SALIDA.json open` hace los 55 abiertos; con claves separadas por comas, solo esos. De 1 a 3 s y 110 MB por contenido. Un tercer argumento con las líneas de `a2cubed_proton_sym.py` añade la columna del protón.
- `python a2cubed_filters.py table SALIDA.json` escribe la tabla.
- `python a2cubed_filters_second.py wide CLAVES SALIDA.jsonl` hace todos los caracteres de orden 3, con W neutro y cargado: 3 a 4 minutos por contenido.
- `python a2cubed_filters_second.py protective CLAVE` comprueba D = 0 con todos los generadores ocultos.

## Títulos propuestos

- **R7098** (numerical): *Seven of the 78 a2cubed contents (27, 37, 40, 47, 51, 55, 65) pass at once the one-loop force fit, a cubic top with the light phases, and a D-flat W-neutral Z3 that forbids udd, QQQL and uude.*
- **R7099** (numerical): *No two of the three conditions exclude each other in the 78 contents: 27, 16 and 10 contents pass each pair.*
- **R7100** (numerical, one loop): *With triplets allowed below 1e16 GeV the forces fit in 56 of the 57 contents that have a Q, W, octet or sextet pair, and otherwise only with a light e-type vector.*
- **R7101** (numerical, one loop): *With d and u above 1e16 GeV and no light vector, at most four chosen masses suffice only in contents 28, 46, 57, 60, 62 and 66.*
- **R7102** (numerical, search): *Content 26 has no D-flat point with its Z3 once all hidden generators are included; content 55 has one with two components of one hidden multiplet.*
- **R7103** (numerical): *Content 47 with baryon triality has a D-flat set with up, down and lepton matrices of rank 3 and orders (0,2,2), (0,1,6), (1,3,5), and mu at order 4.*
- **R7104** (numerical, search, random coefficients): *Minimising the tree potential of content 47 gives V = 0 with 15 to 22 extra pairs massless up to six vevs.*
- **R7105** (numerical, complete at order 3): *B8CDD4279DA2 has 32 D-flat B + L - 2Y characters, all with exactly three net neutrinos.*
- **R7106** (numerical, search): *ADE85C047396 has no D-flat point that breaks the whole extra group with a Z3 that forbids udd, QQQL and uude and allows mu.*
- **R7107** (numerical, search): *In B8CDD4279DA2 and 551D40AD725A no set was found with H_u protected at all orders, an up matrix of rank 3 and every extra pair allowed a mass.*

R7108 y R7109 quedan sin usar.

## Siguiente paso exacto

**B8CDD4279DA2**, no otro de los 78. Un solo programa entero que imponga a la vez F = 0 término a término, B + L − 2Y y masa hasta seis vevs para el par Q, el par u y los cinco d, y deje μ libre.
Mis programas imponían F = 0 y miraban las masas después; ese orden es lo que hay que cambiar. Si sale imposible en los 32 caracteres, el contenido cae con prueba. Después, lo mismo con 551D40AD725A y paridad.

## Tabla de los 78

(G): el Modelo Estándar no es un factor aparte, un vector extra se come pares. «2; 1e+12»: copias elegidas a m_S = 3 TeV y la mayor m_S que encaja; un número solo es el fallo mínimo a 1 TeV. «*»: hay Q o u extra y el top ligero depende del vacío. «R»: solo caracteres que cargan W.
F T B P: fuerzas (con el suelo que permite la simetría), top, bottom, protón. Es la tabla de los filtros por separado: **26 y 31 salen con F, T y P y caen al exigirlos juntos**.

| content | extra pairs | forces, protected | parity | strict | with light vector (protected / parity) | y_t / g | bottom | proton symmetry | F T B P |
|---|---|---|---|---|---|---|---|---|---|
| 0 (G) | 5L 2e 7d 1u | 2.7 | 2.7 | 2.7 | 2; 1e+12 / 3; 1e+12 | 0.891* | cubic, same Q | parity | + + + - |
| 1 (G) | 3e 1u 8d 6L 1Q | 2; 1e+12 | 6; 1e+12 | 1.8 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | no cubic | R | + - + - |
| 2 | 8d 7L 3e | 2.7 | 2.7 | 2.7 | - | 0.891 | cubic, same Q | parity | - + + - |
| 3 (G) | 5e 1u 6d 4L 1Q | 2; 1e+12 | 6; 1e+10 | 1.8 | 2; 1e+12 / 2; 1e+12 | no (0 cubic) | no cubic | parity | + - + - |
| 4 (G) | 6e 6d 3L 1Q | 2; 1e+12 | 6; 1e+08 | 1.8 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | no cubic | parity | + - + - |
| 5 (G) | 3Q 5L 1e 9d | 2; 1e+14 | 6; 1e+14 | 8; 1e+04 | 2; 1e+14 / 3; 1e+14 | 1.0* | cubic, same Q | none | + + + - |
| 6 (G) | 2e 9d 7L | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | cubic, other Q | parity | - - - - |
| 7 | 3L 11e 3d 1W 2u | 3; 1e+06 | 2.7 | 2.7 | - | no (0 cubic) | no cubic | Z3 B+L-2Y, Z3 baryon triality | + - + + |
| 8 (G) | 3e 8d 1u 6L 1Q | 2; 1e+12 | 6; 1e+12 | 1.8 | 2; 1e+12 / 2; 1e+12 | no (16 cubic) | cubic, other Q | none | + - - - |
| 9 (G) | 12d 3u 6L | 2.7 | 2.7 | 2.7 | 2; 1e+12 / 3; 1e+12 | 0.794* | cubic, same Q | parity | + + + - |
| 10 | 8d 7L 6e 2W | 3; 1e+12 | 1.6 | 1.6 | - | no (2 cubic) | cubic, other Q | parity | - - - - |
| 11 | 8e 5L 8d 2u 1W | 3; 1e+06 | 1.6 | 1.6 | - | no (0 cubic) | no cubic | Z3 B+L-2Y | + - + + |
| 12 | 3e 12L 5d 2u | 2.7 | 2.7 | 2.7 | - | no (4 cubic) | cubic, other Q | parity | - - - - |
| 13 (G) | 8e 8d 6L | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | no cubic | parity | - - + - |
| 14 (G) | 8e 6L 6d 2u | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | cubic, other Q | parity | - - - - |
| 15 | 8e 1u 6d 6L 2W | 3; 1e+12 | 2.1 | 2.1 | - | 1.26* | cubic, same Q | R | - + + - |
| 16 | 10L 5e 9d | 2.7 | 2.7 | 2.7 | - | 1.122, 1.0 | cubic, same Q | Z3 B+L-2Y, Z4 splits leptons | - + + + |
| 17 | 6L 1W 9e 8d 1u | 3; 1e+06 | 1.6 | 1.6 | - | no (0 cubic) | cubic, other Q | parity | - - - - |
| 18 | 7e 9L 6d 1W | 3; 1e+06 | 2.1 | 2.1 | - | no (0 cubic) | cubic, other Q | Z3 baryon triality, R, Z4 splits leptons | + - - + |
| 19 (G) | 9L 5e 1Q 6d 1W | 2; 1e+14 | 6; 1e+08 | 1.3 | 2; 1e+14 / 3; 1e+14 | 1.122, 0.891* | cubic, same Q | R | + + + - |
| 20 | 9e 4d 2Q 7L 2W | 2; 1e+14 | 0.6 | 1.1 | - | 1.122* | cubic, same Q | R | - + + - |
| 21 | 9d 6L 8e 1W | 3; 1e+06 | 1.3 | 1.3 | - | no (0 cubic) | no cubic | Z3 B+L-2Y, Z3 baryon triality | + - + + |
| 22 (G) | 8e 9d 7L | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | no cubic | Z3 B+L-2Y, R, Z3 baryon triality | - - + + |
| 23 | 9L 9e 5d 1W | 3; 1e+06 | 2.3 | 2.3 | - | no (0 cubic) | cubic, other Q | Z3 B+L-2Y, R | + - - + |
| 24 | 8L 11d 3e 2W | 3; 1e+12 | 0.9 | 0.9 | - | 1.122, 1.0 | cubic, same Q | parity | - + + - |
| 25 (G) | 16L 3e 5d | 2.7 | 2.7 | 2.7 | 2; 1e+12 / 3; 1e+12 | no (6 cubic) | cubic, other Q | R | + - - - |
| 26 | 9e 5L 3Q 7d 2u 1W | 2; 1e+14 | 6; 1e+14 | 8; 1e+05 | - | 1.122, 1.0* | cubic, same Q | Z3 B+L-2Y | + + + + |
| 27 | 12e 7d 4L 1u 1Q 1W | 2; 1e+14 | 6; 1e+12 | 1.1 | - | 1.26* | cubic, same Q | Z3 baryon triality, Z4 splits leptons | + + + + |
| 28 | 9d 8L 7e 1(2, 0, 0, -2) 1W | 2; 1e+12 | 2; 1e+12 | 9; 1e+05 | - | 1.122 | cubic, same Q | parity | + + + - |
| 29 | 10L 7e 1Q 5d 1u 1W | 2; 1e+14 | 6; 1e+06 | 1.6 | - | 1.122, 0.891* | cubic, same Q | Z4 splits leptons | + + + - |
| 30 (G) | 5e 1(2, 0, 0, -2) 6L 11d 2u | 0.7 | 0.7 | 2.3 | 0.7 / 0.7 | 1.122, 0.891* | cubic, other Q | parity | - + - - |
| 31 | 14e 8L 1u 2d 1W | 3; 1e+05 | 3.0 | 3.0 | - | 1.122* | cubic, other Q | Z3 B+L-2Y, R | + + - + |
| 32 | 10e 10L 5d 2W | 3; 1e+12 | 2.3 | 2.3 | - | no (0 cubic) | cubic, other Q | Z3 B+L-2Y, Z3 baryon triality | + - - + |
| 33 | 13L 5e 8d | 2.7 | 2.7 | 2.7 | - | no (6 cubic) | cubic, other Q | parity | - - - - |
| 34 | 1W 1u 10e 7L 8d | 3; 1e+06 | 1.6 | 1.6 | - | no (0 cubic) | cubic, other Q | parity | - - - - |
| 35 (G) | 1Q 6e 7L 9d 3W | 2; 1e+14 | 6; 1e+12 | 0.6 | 2; 1e+14 / 3; 1e+14 | 1.0* | cubic, same Q | parity | + + + - |
| 36 (G) | 10e 8L 1Q 3d 2u 2W | 2; 1e+14 | 0.6 | 2.0 | 2; 1e+14 / 3; 1e+14 | 1.26* | cubic, same Q | R | + + + - |
| 37 (G) | 6L 12e 2u 5d 1Q | 2; 1e+12 | 6; 1e+08 | 1.8 | 2; 1e+14 / 3; 1e+14 | 1.26* | cubic, other Q | Z3 B+L-2Y, R, Z3 baryon triality | + + - + |
| 38 | 10d 9L 3u 5e | 2.7 | 2.7 | 2.7 | - | 1.0, 0.794* | cubic, same Q | parity | - + + - |
| 39 (G) | 11L 6e 6d 2Q 1W | 2; 1e+14 | 6; 1e+08 | 0.6 | 2; 1e+14 / 3; 1e+14 | 1.26* | cubic, same Q | parity | + + + - |
| 40 (G) | 7e 11L 6d 1u 1W | 3; 1e+06 | 2.1 | 2.1 | 2; 1e+06 / 2; 1e+06 | 1.122* | cubic, other Q | Z3 B+L-2Y, R, Z3 baryon triality | + + - + |
| 41 (G) | 2e 13d 11L | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | cubic, other Q | none | - - - - |
| 42 (G) | 7L 8d 10e 1W 1u | 3; 1e+06 | 1.6 | 1.6 | 2; 1e+14 / 3; 1e+14 | no (0 cubic) | cubic, other Q | R | + - - - |
| 43 | 8L 9e 2W 2u 6d 1Q | 2; 1e+14 | 6; 1e+10 | 1.3 | - | 0.891* | cubic, other Q | parity | + + - - |
| 44 (G) | 1Q 11e 8d 1u 6L | 2; 1e+12 | 6; 1e+12 | 1.8 | 2; 1e+12 / 2; 1e+12 | no (0 cubic) | cubic, other Q | parity | + - - - |
| 45 (G) | 5e 2Q 10d 7L 1u | 2; 1e+14 | 6; 1e+14 | 0.8 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | cubic, other Q | parity | + - - - |
| 46 (G) | 10e 2L 3u 1Q 7d 18 2W | 2; 1e+14 | 2; 1e+14 | 9; 1e+04 | 2; 1e+14 / 2; 1e+14 | no (2 cubic) | cubic, other Q | parity | + - - - |
| 47 | 10e 2u 5d 10L 2Q | 2; 1e+14 | 6; 1e+08 | 0.8 | - | 1.26, 1.122* | cubic, same Q | R, Z3 baryon triality | + + + + |
| 48 | 8L 2u 7d 8e 2Q 1W | 2; 1e+14 | 6; 1e+14 | > all; 1e+03 | - | 1.122, 1.0* | cubic, other Q | R | + + - - |
| 49 (G) | 8e 8d 2u 6L 2Q | 2; 1e+14 | 6; 1e+14 | 0.8 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | no cubic | parity | + - + - |
| 50 (G) | 5e 1u 8L 2Q 8d 4W | 2; 1e+14 | 6; 1e+14 | 11; 1e+04 | 2; 1e+14 / 3; 1e+14 | 1.26* | cubic, same Q | parity | + + + - |
| 51 | 11e 10L 1u 5d 2W | 3; 1e+12 | 2.3 | 2.3 | - | 1.26* | order 1 | Z3 B+L-2Y, R, Z3 baryon triality | + + + + |
| 52 (G) | 6e 10d 10L 2u | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | 1.0* | cubic, same Q | none | - + + - |
| 53 (G) | 9e 1Q 6L 10d 1u | 2; 1e+12 | 6; 1e+12 | 1.8 | 2; 1e+14 / 2; 1e+14 | 1.122* | order 2 | parity | + + + - |
| 54 (G) | 7e 10d 7L 2Q 1u | 2; 1e+14 | 6; 1e+14 | 0.8 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | no cubic | parity | + - + - |
| 55 | 10e 5d 1W 2Q 11L 1u | 2; 1e+14 | 6; 1e+06 | 0.8 | - | 1.26, 1.122* | cubic, same Q | Z3 baryon triality | + + + + |
| 56 (G) | 10e 8d 2u 3Q 5L | 2; 1e+14 | 6; 1e+14 | 8; 1e+04 | 2; 1e+14 / 3; 1e+14 | 1.26, 1.122* | cubic, same Q | parity | + + + - |
| 57 (G) | 12e 7d 6L 1Q 1(1, 0, 1, 5) 1u 18 1W | 2; 1e+14 | 2; 1e+14 | 9; 1e+04 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | no cubic | parity | + - + - |
| 58 | 10e 7L 10d 1u 4W | 3; 1e+14 | 1.1 | 1.1 | - | 1.0* | cubic, same Q | parity | - + + - |
| 59 | 15e 10L 4d 3u 1(1, 0, 1, 5) 2W | 3; 1e+12 | 2.5 | 2.5 | - | 1.122* | order 2 | parity | - + + - |
| 60 (G) | 6e 9L 2u 2Q 10d 18 1W | 2; 1e+14 | 2; 1e+14 | 7; 1e+08 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | cubic, other Q | parity | + - - - |
| 61 | 9d 16L 2W 5e | 3; 1e+12 | 1.3 | 1.3 | - | 1.0 | cubic, same Q | none | - + + - |
| 62 (G) | 2u 6e 10d 9L 2Q 18 1W | 2; 1e+14 | 2; 1e+14 | 7; 1e+08 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | cubic, other Q | parity | + - - - |
| 63 (G) | 10e 9d 2Q 7L 2u | 2; 1e+14 | 6; 1e+14 | 0.8 | 2; 1e+14 / 2; 1e+14 | no (0 cubic) | no cubic | parity | + - + - |
| 64 (G) | 8e 1Q 8d 12L 1W | 2; 1e+14 | 6; 1e+12 | 0.9 | 2; 1e+14 / 2; 1e+14 | 1.0* | order 1 | parity | + + + - |
| 65 (G) | 12e 15L 6d 2Q 1u | 2; 1e+14 | 6; 1e+10 | 0.8 | 2; 1e+14 / 3; 1e+14 | 1.122, 1.0* | cubic, same Q | Z3 baryon triality | + + + + |
| 66 (G) | 8e 11d 11L 1u 1Q 2W 18 | 2; 1e+14 | 2; 1e+14 | 9; 1e+06 | 2; 1e+14 / 2; 1e+14 | 1.0* | order 1 | parity | + + + - |
| 67 (G) | 2u 12d 5e 2Q 10L 1W | 2; 1e+14 | 6; 1e+14 | 11; 1e+06 | 2; 1e+14 / 3; 1e+14 | no (0 cubic) | no cubic | parity | + - + - |
| 68 (G) | 17e 9d 1u 5L 1W | 3; 1e+06 | 1.3 | 1.3 | 2; 1e+14 / 3; 1e+14 | no (0 cubic) | no cubic | Z3 baryon triality | + - + + |
| 69 | 16L 9e 2W 1u 9d | 3; 1e+12 | 1.3 | 1.3 | - | 1.122, 1.0* | cubic, same Q | parity | - + + - |
| 70 | 1Q 8e 9d 15L 3u 5W | 2; 1e+14 | 6; 1e+12 | 0.6 | - | 1.122, 1.0, 0.891* | cubic, same Q | parity | + + + - |
| 71 (G) | 12d 6L 3u | 2.7 | 2.7 | 2.7 | 2; 1e+12 / 3; 1e+12 | 0.794* | cubic, same Q | parity | + + + - |
| 72 | 8d 7L 3e | 2.7 | 2.7 | 2.7 | - | 0.891 | cubic, same Q | parity | - + + - |
| 73 | 10d 3u 5e 9L | 2.7 | 2.7 | 2.7 | - | 1.0, 0.794* | cubic, same Q | parity | - + + - |
| 74 (G) | 2e 13d 11L | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | cubic, other Q | none | - - - - |
| 75 (G) | 6e 10L 10d 2u | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | 1.0* | cubic, same Q | none | - + + - |
| 76 (G) | 13d 11L 2e | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | no (0 cubic) | cubic, other Q | none | - - - - |
| 77 (G) | 2u 10d 10L 6e | 2.7 | 2.7 | 2.7 | 2.7 / 2.7 | 1.0* | cubic, same Q | none | - + + - |

## Cambios respecto al criterio

- Los elegidos para las pruebas 3 a 5 (47 y 37) se tomaron por singletes netos y no por el número de copias, porque cinco candidatos empataban.
- La prueba conjunta dentro de cada simetría (sección 1) no estaba en el criterio. Se añadió porque los filtros por separado dejaban pasar al 26 y al 31.
- La sección 4 fue un encargo posterior.

---

# Criterios, escritos antes de calcular

**Entrada.** Los 78 contenidos con la torsión de diferencia 0, la misma de `data/a2cubed_proton_scan.jsonl`. No repito los barridos de simetrías: tomo sus caracteres guardados y solo clasifico qué son.

* **(a) Fuerzas**, un lazo, k = (2, 2, 10/3), sin umbrales de cuerda (movieron el fallo menos de 0,1 en 16, 18, 28 y 51). Los pares que se come un vector roto se descuentan. Tres suelos: *protegido* (todo color ≥ 2,5 TeV), *paridad* (d y u ≥ 10¹⁶ GeV, el resto del color ≥ 2,5 TeV), *estricto* (todo color ≥ 10¹⁶ GeV).
  *Pasa* si el fallo mínimo en 1/α es ≤ 0,5 para alguna m_S ≥ 1 TeV. Número de copias con masa elegida para ≤ 0,5 con m_S = 3 TeV y las demás en M_s. «Pasa con pocas» es ≤ 4.
  **Vector ligero:** un vector extra de tipo t por debajo de M_s cuenta −2 veces su par (`local-skeptic-3`). Solo se admite si D = 0 con Fayet–Iliopoulos se cumple con campos que no lo rompen (programa lineal). Cuenta como una masa elegida y se da aparte.
* **(b) Top.** Q u H_u cúbico con todas las reglas y un H_u que da rango 1; y_t con la fórmula de R6741. Con Q o u extra el estado ligero depende del vacío: se marca.
* **(c) Bottom.** Q d L cúbico o no, y si usa el Q del top. *Pasa* si no es cúbico o si comparte Q con el top. Orden más bajo si no es cúbico.
* **(d) Protón.** De los caracteres planos guardados: Z₃ B+L−2Y, trialidad bariónica, los que cargan W (R-simetría: la rompe la masa del gravitino, no cuentan como exactos), Z₄ (no cuenta si separa una familia de leptones). *Pasa* con al menos uno que prohíba udd, QQQL y uude, W neutro y las tres familias de leptones conectables. Hexalidad: lo que publique la hermana; aquí solo para supervivientes.

**Superviviente:** pasa (a) con el suelo que permite su simetría, (b) y (d). (c) ordena, no elimina. Como mucho dos siguen a las pruebas 3 a 5 de `a2cubed-16-18`, sin contar 27, 51 y 28.
**Si no hay ninguno**, digo qué par de condiciones choca, con el recuento de cada par, y si hay una razón o es solo estadística de 78 casos.

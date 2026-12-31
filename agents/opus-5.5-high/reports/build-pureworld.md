# build-pureworld: el mundo de baja energía de las 27 cuerdas con SO(10) oculta sola

*En curso. La sección A se ha escrito y subido antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18003 a R18009 y R18030 a R18039, solo propuestas. Un autor, sin lector, nivel árbol. Viene de build-pure (rama build-pure, 0d0d2645).

## A. A mano, antes de calcular

### A1. Qué entra y qué sale

**Entran, medidos:** las tres fuerzas a baja energía y, cuando lo diga, el top.
**Entran, de la cuerda:** k_Y, tamaño 8 de SO(10), y el top a primer orden con fuerza g si es un choque de tres campos sin girar.
**Entran, supuestos:** una sola masa m para todas las supercompañeras, igual a la que da el freno; la constante del freno, que sigue *elegida*; valores iguales de los dos Higgs, tan β = 1.
**Salen:** m, la masa del Higgs, el top y si las tres fuerzas se encuentran.

### A2. La escala (de build-pure, con error de un factor 5)

| k_Y | m, GeV | banda |
|---|---|---|
| 2,04 | 5 · 10¹⁰ | 10¹⁰ a 2 · 10¹¹ |
| 2,17 | 10¹¹ | 3 · 10¹⁰ a 4 · 10¹¹ |
| 2,67 | unos 2 · 10¹² | por interpolar |
| 3 a 3,17 | unos 10¹³ | 3 · 10¹² a 5 · 10¹³ |
| 3,67 | 5 · 10¹³ | 10¹³ a 2 · 10¹⁴ |

*Dónde podría encoger.* m es un mínimo si lo que manda es la hipercarga. Baja solo si la intensidad en la cuerda es menor que la que da la hipercarga, y eso no puede ser: la materia extra solo la sube. O si las compañeras pesan menos que el gravitino, por un reparto que aquí no se calcula.

### A3. El Higgs con valores iguales

Con tan β = 1 el freno del Higgs vale cero en m, salvo una corrección de un lazo. En el repositorio (high-scale): los 125,13 GeV medidos piden m = 9 · 10¹⁰ GeV, con un error de 2 · 10¹⁰ a 5 · 10¹¹. Media década de m por cada 0,7 GeV, más o menos: 1,4 GeV por década. *A mano:*

| k_Y | m_h esperada |
|---|---|
| 2,04 | 124,8 (123,8 a 125,6) |
| 2,17 | 125,2 |
| 2,67 | 127 |
| 3 a 3,17 | 128 |
| 3,67 | 129 |

**Cuánto prueba.** Poco por sí solo: cinco décadas de m caben en unos 7 GeV. Un acierto con error de 1 GeV tiene una probabilidad casual de un cuarto o un tercio.
Con tan β libre y mayor que 1, m_h solo puede subir. *La medida es entonces una cota: con tan β = 1, m no puede pasar de unos 5 · 10¹¹ GeV.* Las de k_Y 2,67 o más quedarían fuera sin tocar nada más.

### A4. El top

Tres campos sin girar chocan con fuerza g (build-rule6). El Higgs ligero lleva una parte 1 ÷ √2 si los valores son iguales. En la cuerda, 1/α = 23,6, luego g = 0,73 y el top ligero nace con 0,52. Al bajar hasta m, el color lo sube y él mismo se frena: unos 0,6. El top medido vale en esa escala unos 0,53. *Espero un top de unos 180 a 190 GeV, algo pesado, y con √2 g más todavía.* Un top más pesado empuja la masa del Higgs: 1,7 GeV por GeV, y el acierto de A3 se perdería si el top se dedujera también.

### A5. Las tres fuerzas

Con m = 5 · 10¹⁰, ln(m ÷ M_Z) = 20,1 y ln(M ÷ m) = 16,1. A un lazo, en la cuerda:

- color: 8,5 + 22,4 + 7,7 = 38,6
- débil: 29,6 + 10,1 − 2,6 = 37,2
- hipercarga: 48,3 ÷ 2,04 = 23,6

**Fallo a mano: 14 a 15 unidades.** Es enorme. La escala de build-pure usa el 23,6, pero nuestras otras dos fuerzas piden 37. Para cerrar hace falta materia con color y con fuerza débil y *casi sin hipercarga*: a la escala m, unas 5,5 a 6 unidades de coeficiente en cada una. No hay octetos ni tripletes. Una pareja Q da 2 y 3. Solo las cargas sueltas podrían, si son tripletes y dobletes con hipercarga pequeña. *Las cargas fraccionarias, que parecían el defecto, serían lo único que une las fuerzas.* Las cuerdas de cargas enteras fallarían.

### A6. Por qué serían iguales los dos valores

Una simetría que iguale los dos Higgs pide que H_u y H_d sean opuestos y vivan en el mismo plano. En el giro (1, 1, 2)/6 el plano da la fase: 1/6, 1/6 o 1/3. Si H_u tiene la fase de un plano, su opuesto tiene la contraria, y ninguna fase es igual a su contraria. **Entonces no puede haber pareja opuesta sin girar en un mismo plano, en ninguna de las 27** (a mano, exacto). Queda el sector de media vuelta: ahí el tercer plano no gira y H_u y H_d pueden ser las dos mitades de un mismo objeto, con igual masa en la cuerda. Hay que contar si existe. Aun así, el top separa las dos masas al bajar.

### A7. Márgenes, puestos ahora

- *Escala:* la banda del factor 5, sin tocarla.
- *Higgs:* acierta si 125,13 cae en la banda de m más 1 GeV de error propio (top, color, un lazo). Falla si queda a más de 2 GeV.
- *Top:* error admitido, 10 por ciento (umbrales de la cuerda y tamaño del campo del Higgs). Falla si sale por debajo de 155 o por encima de 190.
- *Fuerzas:* cierra si las tres coinciden con menos de 0,5 unidades y masas extra entre m y la cuerda. Las masas extra son *números elegidos*, y los cuento.
- *Una cuerda sobrevive* solo si tiene a la vez: m dentro de la cota del Higgs, fuerzas que cierran con su propia materia, y un top.

**Predicción.** Ninguna de las 27 lo tiene todo: las de m bien no tienen top, y las que tienen top tienen m mal.

### A8. M72, añadida después (a mano, antes de su cuenta)

M72 viene de build-pure8 (8efec505): SO(8) oculta pura, k_Y = 13/6, un solo top, sector de un tercio. *La escribo con las 27 ya calculadas, pero antes de calcular nada de M72.*

- **Escala:** 2 · 10¹⁰ GeV (8 · 10⁹ a 4 · 10¹⁰), con 1/α = 18.
- **Higgs con valores iguales:** 124,4 GeV (123,8 a 124,8). *Debe acertar dentro de 1 GeV.*
- **Top:** el choque es de primer orden, así que vale g como mucho, y g = 0,83. Con valores iguales nace con 0,59 y llega a m con unos 0,64. El medido es 0,53. *Espero un top de 185 a 190 GeV: demasiado pesado.* Para bajarlo a 172,6, el Higgs ligero solo puede llevar un 80 por ciento, más o menos, de los dos Higgs que tocan al top.
- **Plano:** los dos Higgs que dan el top son del sector de un tercio. No hay plano sin girar común. *La igualdad es un número elegido.*

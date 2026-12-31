> **Corrección del 31 de diciembre de 2026 (build-m72, integración 114).** El Higgs de 124,2 GeV y las demás cuentas de M72 piden siete parejas de tripletes hacia 1,6 · 10¹⁰ GeV. En todos los puntos calculados con ellas ligeras las fuerzas fallan (R18034 a R18036). *No cuentan como acierto*, y M72 queda aparcada.

**Qué se ha construido:** el mundo de baja energía de M72, la cuerda con una SO(8) oculta sin materia y un solo top, con la escala de las supercompañeras que da la propia cuerda. Detrás, la fila de M73 y las 27 cuerdas con SO(10).
**Qué predicción cambia:** la masa del Higgs ya no pide una escala elegida. Con la de M72 y valores iguales de los dos Higgs salen 124,2 GeV (123,2 a 124,6); medido, 125,1. El top sale como máximo 183 GeV, y 172,6 pide un número elegido más.
**Qué es nuevo y qué es comprobación:** nuevo, las dos cotas de M72 y que en las 27 *lo que une las fuerzas y lo que da top no coinciden nunca*. Conocido: que una escala cercana a 10¹¹ GeV y valores iguales dan unos 125 GeV. **Elegidos en M72:** el reparto entre los dos Higgs, la parte del Higgs que toca al top y las masas de los pares de más.

# build-pureworld: M72 frente al Higgs, al top y a las tres fuerzas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18003 a R18009 y R18030 a R18039, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_pureworld.py](../scripts/build_pureworld.py). Salida: [build_pureworld.txt](../data/build_pureworld.txt). Las cuerdas vienen de build-pure (0d0d2645) y build-pure8 (8efec505).

## 0. Una página para el propietario

**Paso 1. La cuerda da la escala.** En M72 hay una fuerza oculta que ninguna partícula siente. Al bajar la energía se hace fuerte y da masa a las supercompañeras. Su tamaño y la hipercarga fijan esa masa, m:

- solo con la hipercarga: 10⁹ GeV
- con las tres fuerzas a la vez: 1,6 · 10¹⁰ GeV

La segunda es la buena. El error es de un factor 3 a 5.

**Paso 2. La escala da el Higgs.** Hay dos campos de Higgs. Si sus dos valores son iguales, el choque de cuatro Higgs, que da su masa, vale casi cero en m. Entonces la masa del Higgs sale sola:

- valores iguales: 124,2 GeV
- uno 1,26 veces el otro: 125,1 GeV, *lo medido*
- uno el doble del otro: 130,6 GeV

Valores iguales es el caso más ligero. Por eso esta cuerda da una cota: *el Higgs no puede pesar menos de unos 124 GeV*. Pesa 125,1. Encaja.

**Paso 3. La escala da el top.** El top de M72 choca con el Higgs con la misma fuerza g que las demás fuerzas. No puede chocar más fuerte. Con valores iguales sale otra cota:

- top como máximo: 183 GeV
- top medido: 172,6 GeV

También encaja, pero no lo predice. Hace falta que el Higgs ligero lleve solo un 67 a 78 por ciento de los dos Higgs que tocan al top.

**Paso 4. ¿Por qué serían casi iguales los dos valores?** No hay simetría que lo obligue. Haría falta que los dos Higgs fueran opuestos y vivieran en el mismo plano. Con el giro de un sexto eso es *imposible*: la fase de un plano nunca es igual a su contraria. **Es un número elegido.**

Hay un alivio. Si los dos Higgs pesan lo mismo en la cuerda y todo lo demás pesa m, al bajar sale 1,26 a 1,37. Es justo lo que hace falta: 125,1 a 125,8 GeV. *Es una hipótesis sencilla, no una deducción.*

**Paso 5. Las tres fuerzas.** M72 falla por poco: 0,55, y yo pedía menos de 0,5. Necesita que casi todos sus tripletes de color de más pesen lo mismo que las supercompañeras. Aquí está su primer peligro.

**Paso 6. Las 27, en breve.** Con SO(10) la escala es mayor. Hay dos grupos que no se tocan:

- las que unen las fuerzas: 10 lecturas, *ninguna con top*
- las que tienen top: su mejor fallo es de 3 unidades

Las fuerzas solo se unen gracias a las partículas de carga eléctrica fraccionaria, que parecían el defecto.

**Qué decide esto.** M72 sigue delante de las 27. Nada en el Higgs ni en el top la mata. *Lo que falta por mirar es si sus siete tripletes pueden ser ligeros a la vez.*

---

# La cuenta

## 1. M72 (`numerical`, salvo lo indicado)

Datos: V = (17, 0, 78, 54, 95, 1), k_Y = 13/6, C = 6. Un lazo por encima de m, dos por debajo, todas las supercompañeras en m. El freno es `heuristic`.

**Escala con las tres fuerzas.** Pares libres entre m y la cuerda:

| m del freno, multiplicada por | menor fallo | m, GeV | 1/α | Higgs, valores iguales |
|---:|---:|---:|---:|---:|
| 1/5 | 0,09 | 8 · 10⁹ | 17,8 | 123,2 en 3,5 · 10⁹ |
| 1 | **0,55** | **1,6 · 10¹⁰** | 18,7 | **124,2** |
| 5 | 0,99 | 3,3 · 10¹⁰ | 19,5 | 124,6 |

En la primera fila el fallo baja de 0,5 entre 3,5 · 10⁹ y 1,2 · 10¹⁰ GeV; doy el Higgs en el extremo bajo. En el centro pesan m los cuatro pares d, los tres tripletes de hipercarga 1/6 y unos 6,3 de los 7 pares de dobletes sin hipercarga. *Repite con otro programa lo de build-pure8 (0,51 y 2 · 10¹⁰).*

**Higgs con el cociente de valores libre**, en 1,6 · 10¹⁰ GeV:

| cociente | 1 | 1,1 | 1,2 | 1,3 | 1,5 | 2 | 5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Higgs, GeV | 124,2 | 124,4 | 124,8 | 125,4 | 126,9 | 130,6 | 138,4 |

Errores: ± 0,5 por el top medido, ∓ 0,6 por el color, hasta + 1,4 por la mezcla de los compañeros del top. *Con la mezcla mayor ya no hay cociente que dé 125,1.* Acierta el margen de A7, por 0,9 GeV.

**Cuánto vale el acierto.** Poco. Con valores iguales, de 1,4 · 10¹⁰ a 9,5 · 10¹¹ GeV el Higgs sale a menos de 1 GeV de lo medido. *Son casi dos décadas.* M72 cae en el borde bajo.

**El top.** Dos choques de primer orden: Q con u₃ y H₄, y otro Q con u₃ y H₃, todos del sector de un tercio. A tres campos el choque vale g, sin número delante (`symbolic`; fase de exponenciales). Con un Higgs ligero que lleva una parte a de esos dos, el top vale a × g. Aquí g = 0,82.

| cociente de valores | top si a = 1 | Higgs que acompaña a ese top | a que da 172,6 |
|---:|---:|---:|---:|
| 1 | 176 a 183 | 131 a 144 | 0,92 a 0,78 |
| 1,2 | 184 a 191 | 147 a 161 | 0,79 a 0,67 |
| 2 | 198 a 204 | 181 a 197 | – |

El primer número es con los pares cerca de la cuerda; el segundo, con los pares en m. *Las fuerzas piden el segundo.* Con a = 1 fallan los dos a la vez: top 183 y Higgs 144. **M72 no predice el top; lo admite.**

**Cuenta honrada.** Entran dos números elegidos de orden uno, cociente 1,26 y a cercano a 0,7. Salen dos medidos. *Predicciones: ninguna.* Lo que queda son dos cotas que la cuerda podía haber incumplido y cumple: Higgs de al menos unos 124 GeV y top de como mucho unos 183 con valores iguales.

**¿Juntos en un plano sin girar?** No.

- H_u: 5 en el sector de un tercio y 2 en el de media vuelta. Ninguno sin girar.
- L y H_d: 4 de un tercio, 3 de un sexto y uno sin girar en cada plano.
- Parejas de cargas opuestas entre ellos: cero.

*Motivo general* (`symbolic`). Una pareja opuesta en un plano pide que la fase f de ese plano cumpla f = −f. En (1, 1, 2)/6 las fases son 1/6, 1/6 y 1/3. Ninguna lo cumple. *Cierra la vía de la simetría de desplazamiento (la de core-tan1) para todo este giro.* Haría falta un plano con media vuelta, como en (1, 2, 3)/6.

**Masas iguales en la cuerda** (orden `ratio M72`; un lazo, sin término A inicial, top medido):

| higgsino² ÷ m² | cociente | Higgs |
|---:|---:|---:|
| 0 | 1,9 a 2,5 | 130 a 133 |
| **1** | **1,26 a 1,37** | **125,1 a 125,8** |
| 4 | 1,08 a 1,12 | 124,3 a 124,4 |

El intervalo es por la masa de los gauginos, de 0 a m, y por dónde pesan los pares. *A favor:* H_u y cuatro posibles H_d están en el mismo sector, y ahí la misma masa es lo natural (`heuristic`). *En contra:* no sé cuál es el H_d ligero.

## 2. M73, solo la fila

V = (17, 0, 65, 98, 41, 1), k_Y = 5/3, C = 6. Las dos lecturas con dos quarks u pesados dan lo mismo.

| Escala mínima | Higgs, valores iguales | cociente que da 125,1 | Top con a = 1, cociente 1 y 2 |
|---|---:|---:|---|
| 1,1 · 10⁷ GeV (3 · 10⁶ a 4 · 10⁷) | 116,9 (115,0 a 118,7) | 2,1 (2,3 a 1,9) | 158 a 162, y 184 a 188 |

Las fuerzas también cierran con m hasta 2 · 10¹¹ GeV, según lo que pesen los pares. *En M73 la escala no está fija, solo su mínimo.* En el mínimo, valores iguales queda descartado: Higgs y top salen ligeros a la vez.

## 3. Las 27 con SO(10)

**Higgs, con la escala mínima y valores iguales:**

| k_Y | m, GeV | Higgs | fallo sin materia extra: débil, color |
|---:|---:|---:|---|
| 2,04 | 4 · 10¹⁰ | 124,7 | 13, 15 |
| 2,17 | 10¹¹ | 125,2 | 15, 17 |
| 2,67 | 1,5 · 10¹² | 126,3 | 20, 22 |
| 3 a 3,17 | 10¹³ | 126,8 | 23, 26 |
| 3,67 | 5 · 10¹³ | 127,3 | 27, 29 |

*Mi estimación a mano subía demasiado:* 128 y 129 donde salen 126,9 y 127,3. Cinco décadas caben en menos de 3 GeV. **El Higgs solo no elige entre ellas.** Con la banda de m y mi margen de 1 GeV pasan 2,04, 2,17 y 2,67. De 3 a 3,17 queda en duda. La de 3,67 falla por más de 2 GeV.

**Las fuerzas y el top.** De 77 lecturas con k_Y hasta 3,7:

- cierran con menos de 0,5: 10, con k_Y 2,04, 2,17 y 2,67;
- tienen top a primer orden: 17, todas con k_Y de 3,04 o más;
- *las dos cosas: ninguna.* El menor fallo con top es 3,0, en (3, 123, 128, 8, 8).

Las lecturas de cargas enteras fallan por 4 o más. En las de k_Y 2,04 y 2,17, quitar los tripletes de hipercarga 1/6 o los dobletes sin hipercarga rompe el encuentro (fallo de 1,8 a 3,4). *Lo que une las fuerzas son las cargas sueltas.* Rompe con la idea de que son solo un defecto.

**Con k_Y entre 2 y 2,6** hay cuatro lecturas de dos cuerdas, todas con cargas sueltas en pareja. Ninguna tiene top a primer orden:

| Cuerda y k_Y | m con las fuerzas, GeV | Higgs, valores iguales | Top más corto | Tras las masas de primer orden |
|---|---:|---:|---|---|
| (3, 22, 137, 4, 10), 2,04 | desde 7 · 10¹⁰ | 125,0 | un campo neutro, un solo top | no cierra: 1,6 |
| la misma, 2,17 | desde 1,6 · 10¹¹ | 125,4 | un campo neutro, un solo top | no cierra: 1,1 |
| (3, 119, 123, 8, 11), 2,04, dos veces | desde 7 · 10¹⁰ | 125,0 | dos campos neutros | cierra desde 7 · 10¹⁰ |

- El top de un campo neutro vale 1,58 o 1,99 veces g por el valor de ese campo (regla de build-rule6; lo aplico, no lo vuelvo a integrar). Para 172,6 con valores iguales hace falta 0,85 a 0,98 veces g. *El valor del campo sería grande, y es elegido.*
- «Tras las masas de primer orden» quita los pares que ya pesan si se encienden todos los neutros.

**Una coincidencia sin dueño.** Con k_Y 2,04, valores iguales y un top que naciera con fuerza g, saldrían a la vez top 172 a 177 y Higgs 124 a 132. *Ninguna de las tres lecturas tiene ese top.* No la cuento como acierto.

## 4. La que sobrevive

**M72**, no por el Higgs sino por tener top y fallar las fuerzas solo por 0,55. Entre las 27, la menos mala es (3, 119, 123, 8, 11), sin top de primer orden.

**Lo primero que puede matar a M72:** que sus siete pares de tripletes no puedan pesar todos unos 10¹⁰ GeV. Si uno solo pesa mucho más, las fuerzas no cierran.

**El protón** (`heuristic`). Los choques por compañeras bajan como 1 ÷ m². De 10³ a 1,6 · 10¹⁰ GeV eso los baja unas 3 · 10¹⁴ veces. Es más fácil que en M1. No está resuelto: M72 tiene cuatro términos u d d a primer orden y sigue necesitando su paridad.

**Partículas de carga 1/2** (`heuristic`). La más ligera es estable. Con masa de 10¹⁰ GeV no se ve hoy si el universo no llegó a crearla. *Es una condición sobre el principio del universo que no he calculado.*

## 5. Qué pasó con las predicciones a mano

| Predicción | Resultado |
|---|---|
| Higgs de M72, 124,4 | 124,2 ✓ |
| Top de M72 con a = 1, 185 a 190 | 176 a 183: algo menos |
| a de un 80 por ciento | 78 por ciento con valores iguales; 67 con 1,2 ✓ |
| Fallo de fuerzas en las 27, 14 a 15 | 13 y 15 ✓ |
| Solo las cargas sueltas pueden unirlas | ✓ |
| Top de las 27 con k_Y 2,04, 180 a 190 | 172 a 177: *mal*, conté de más la subida |
| Higgs de k_Y 3 o más, 128 a 129 | 126,8 a 127,3: *mal* |
| Ninguna de las 27 lo tiene todo | ✓ |

## 6. Límites

- El freno tiene un error de un factor 5 y la constante que lo para sigue *elegida y abierta*.
- Un lazo por encima de m. Sin umbrales de la cuerda, que podrían mover 1/α lo mismo que el fallo de M72.
- Las masas de los pares son libres. No he resuelto F = 0 en ninguna.
- El top se compara sin umbrales de las compañeras y sin el tamaño real de los campos: 10 por ciento.
- Los órdenes más altos del top son por cargas y por una condición necesaria de la derecha, no por cálculo, salvo el de un campo neutro.
- La regla de «ninguna pareja opuesta sin girar» es exacta; la cuenta de parejas la confirma en las 77 lecturas: solo aparecen en el sector de media vuelta.
- Controles: las 27 cuerdas y las 77 lecturas salen de nuevo; el encuentro de una se rehízo con fórmulas sueltas a un lazo (22,7, 22,9 y 22,3); 9 · 10¹⁰ GeV para 125,13 coincide con high-scale. `ruff` pasa. Sin pytest, Lean ni CI.

## 7. Títulos propuestos (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R18003 | M72: with the superpartner scale fixed by the pure SO(8) and the three forces (1.6e10 GeV, 3.5e9 to 3.3e10), equal Higgs values give a Higgs of 124.2 GeV (123.2 to 124.6); a ratio 1.26 gives 125.1 | numerical, brake heuristic |
| R18004 | M72: the first-order top is at most g, hence a top of at most 183 GeV for equal Higgs values; the measured one asks that the light Higgs carry 0.67 to 0.78 of the two Higgs that couple | numerical |
| R18005 | With the turn (1,1,2)/6 no H_u and H_d of opposite charges can share an unturned plane: no shift symmetry can make the two Higgs values equal | symbolic; checked in 77 readings |
| R18006 | M72: equal Higgs masses at the string with a higgsino at the common mass give a ratio 1.26 to 1.37 and a Higgs of 125.1 to 125.8 GeV | numerical, equal masses assumed |
| R18007 | M73: at its least scale 1.1e7 GeV equal Higgs values give 116.9 GeV; the measured Higgs asks a ratio 2.1 | numerical |
| R18008 | The 27 strings with pure SO(10): 10 of 77 readings join the three forces with the brake, none of them has a first-order top; with a top the least miss is 3.0 | numerical, complete list |
| R18009 | In the four readings with k_Y below 2.6 the forces join only through fractionally charged triplets and doublets | numerical |
| R18030 | (3,22,137,4,10) has exactly one heavy up quark with one neutral field on, with number 1.58 or 1.99 | numerical, by the rule of build-rule6 |

R18031 a R18039 quedan libres.

## 8. Siguiente paso exacto

En M72, con los 87 campos neutros que no tocan a los tripletes a primer orden, buscar el producto más corto que da masa a cada uno de los siete pares. Con valores de tamaño 0,1 en unidades de la cuerda, 10¹⁰ GeV pide unos ocho campos. *Si algún par recibe masa con cinco o menos, M72 cae.*

**Mapa**

| Modelo | Estado | Razón |
|---|---|---|
| M72 | candidata, viva por poco | Higgs y top caben con dos números elegidos; fuerzas a 0,55 |
| M73 | en manos de otro agente | Higgs pide cociente 2,1; dos quarks u pesados |
| (3, 119, 123, 8, 11) | en reserva | fuerzas y Higgs bien; sin top a primer orden |
| Las otras 26 con SO(10) | aparcadas | con top no cierran las fuerzas; sin top no hay candidata |

---

*La sección A quedó escrita y subida antes de calcular (658bd6ff), y A8 antes de las cuentas de M72. No la he retocado.*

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

# build-line3: la cuerda (6,14,119) con una línea de orden tres

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17895 a R17899 y R17930 a R17939, solo propuestas.

**Qué se ha construido:** la lista completa de líneas de orden tres para la cuerda (6,14,119): 11 776 líneas, cada una con tres fases.

**Qué predicción o elección cambia:** ese diseño queda cerrado; no hay M71. La madre no debe tener tres familias, sino *nueve*. Tres cuerdas ya listadas las tienen, con una SO(8) oculta cuya materia va toda en parejas.

**Qué es nuevo y qué es comprobación:** nueva es la regla «nueve entre tres», con su cuenta a mano. Comprobación: que las fuerzas separadas con una copia traen cargas fraccionarias ya se sabía (Schellekens 1990, citado en el repositorio; no lo he vuelto a abrir).

## En una página

**1. La idea.** La cuerda tenía tres familias enteras dentro de E6. La línea debía romper E6 hasta nuestras fuerzas y conservar las tres.

**2. Por qué no puede.** Una familia junta en un bloque de diez a tres piezas: el doblete de quarks Q, el antiquark u y el positrón e. Una línea de orden tres da a cada pieza una fase. Si separa nuestras fuerzas, las tres fases son distintas: 0, 1/3 y 2/3 más una constante. Solo sobrevive la pieza con fase total cero.

- Paso 1. Cada bloque de diez deja pasar *una* pieza de tres.
- Paso 2. Tres familias dejan tres piezas en total. Por ejemplo, una Q, una u y una e.
- Paso 3. Nuestro mundo necesita nueve: tres Q, tres u y tres e.

Los sectores nuevos que trae la línea no ayudan: sus campos llevan cargas fraccionarias.

**3. La regla.** *Con una línea de orden tres hay que partir de nueve familias para quedarse con tres.* 9 ÷ 3 = 3.

**4. Lo que dice el ordenador.** De las 33 843 cuerdas, 3602 conservan tres familias limpias. En todas ellas la línea ha dejado entera una SU(5), que junta color y fuerza débil. Con una copia no hay ningún campo que pueda romperla así. Ninguna sirve.

**5. Qué cuerda toca ahora.** Entre las 227 sin línea, tres tienen nueve familias: (13,26,31), (13,26,34) y (13,26,73). Las tres tienen una SO(8) oculta con cinco octetos, sin nada desparejado. Es una copia con C = 6, lo que pide el freno. Falta ver si alguna línea reparte las nueve en 3 + 3 + 3.

## A. A mano, antes de contar ninguna línea

**1. Qué es una línea aquí.** Es una traslación W, con 3W en la red, que conmuta con el giro θ = (1,1,2)/6. Conmutar pide que (1 − θ) w_der esté en la red E6 de la derecha.

- El determinante de 1 − θ es 1 · 1 · 3 = 3. Los dos primeros planos no dejan ninguna traslación; el tercero deja tres.
- Esas tres son justo las clases de E6*/E6. Sumando un vector de la red, la parte derecha se puede llevar a cero.
- *Toda línea de orden tres equivale a un desplazamiento solo de la izquierda.* Por tanto, la cuerda con línea es la misma operación sobre otra red izquierda. *Symbolic, a mano.*

**2. Condiciones de cierre.** W² en (2/3)Z y 6 V·W entero. Cada línea que cierra admite tres fases relativas entre V y W.

**3. Qué fuerza deja en E6.** Una línea de orden tres se escribe con siete enteros no negativos s, uno por nodo, con pesos (1,1,1,2,2,2,3) y suma 3. Se apagan los nodos con s distinto de cero.

| Suma 3 | Fuerza que queda de E6 | ¿Puede contener solo las nuestras? |
|---|---|---|
| 3 en un nodo de peso 1 | E6 | no |
| 2 + 1 | SO(10) × U(1) | no: sin adjuntos no se rompe hasta las nuestras del modo normal |
| 1 + 1 + 1 | SO(8) × U(1)² | no: color y débil no caben a la vez |
| 1 + 2, mismo brazo | SU(6) × U(1) | no; solo leída con la hipercarga girada |
| 1 + 2, brazos distintos | SU(5) × SU(2) × U(1) | no; igual, o con color dentro de SU(5) |
| 3 en el centro | SU(3)³ | no: queda entera la SU(3) derecha |

Para dejar solo SU(3) × SU(2) y factores U(1) hay que apagar cuatro nodos: 1 + 1 + 1 + 2 = 5 como mínimo. *Con orden tres es imposible.* Con orden seis cabe, pero en esta cuerda el giro no toca E6. Así que la línea sola siempre deja una fuerza de más. Romperla exigirá encender campos neutros de las propias familias. *Symbolic, a mano.*

**4. Qué pasa de cada 27.** Las tres familias son (27, 3) de E6 × SU(3). La línea parte el 27 en tres trozos según su fase. En SU(3)³ son 9 + 9 + 9: quarks, leptones y antiquarks. La SU(3) de familias también se parte, de tres modos:

- Paso 1. Las tres fases iguales: pasa el mismo trozo tres veces.
- Paso 2. Dos iguales y una distinta: pasa un trozo dos veces y otro una.
- Paso 3. Las tres distintas: pasa cada trozo una vez, en total *una familia completa*.

Pasa un tercio en el paso 3. Las otras dos familias tienen que venir de los sectores girados o de los enrollados. En la cuerda sin línea esos sectores suman cero. *Ahora tienen que sumar dos.*

**5. El top.** Los campos sin girar del primer E8 estaban todos en el plano 3. Lo que pasa la línea sigue ahí y no se acopla entre sí. Un top de primer orden necesita al menos un campo de un sector girado o enrollado.

**6. Qué la mata, dicho antes de contar.** Una línea pasa si cumple las cuatro:

- a. Tres familias netas, y nada de color o carga débil sin pareja.
- b. Alguna fuerza oculta con 3C mayor que el índice de su materia, y k × C ≈ 6. Si es SU(6), índice menor que 18.
- c. La fuerza derecha sobrante tiene campos neutros que puedan romperla. Si no los tiene, muere.
- d. Un acoplamiento Q u H de primer orden.

Si ninguna línea cumple a y b juntas, el diseño «una copia, este giro, E6 con tres 27» queda cerrado.

## B. La cuenta exacta de por qué falla

Sea v un bosón de SU(5) que lleva color, fuerza débil y 5/6 de hipercarga. Une u con Q y Q con e.

1. En esta cuerda el giro deja E6 entera, así que V·v es entero.
2. Un campo del sector (a, b) tiene momento p = l + aV + bW. Por tanto p·v = entero + b W·v.
3. Las cargas de un quark o un leptón normal fijan p·v, y es entero.
4. Si la línea rompe SU(5), W·v es 1/3 o 2/3. Entonces los sectores con b distinto de cero solo dan cargas anómalas. *Los campos normales vienen solo de b = 0*, los de la cuerda sin línea.
5. En cada 10, los valores de p·W para u, Q y e están separados por W·v. Son tres fases distintas de tercios. Pasa exactamente una.

Luego, neto(Q) + neto(u) + neto(e) = número de familias sin línea. *Symbolic, a mano; exacto y válido para cualquier línea de orden tres que rompa una SU(5) que el giro respeta.*

**Control** (`total`): 30 cuerdas sacadas al azar de cinco clases de línea, 288 lugares para nuestras fuerzas. La suma neta vale 3 en todos, con el signo de la mano elegida. *Numerical.*

Corrige una esperanza de A.4: allí dije que otros sectores podían sumar las dos familias que faltan. No pueden.

## C. La lista completa

| Paso | Cantidad |
|---|---:|
| Clases de W en cada bloque | 24, 64, 68 |
| Combinaciones que cierran | 11 776 de 104 448 |
| Cuerdas miradas, con tres fases y algún lugar para nuestras fuerzas | 33 843 |
| Con tres familias limpias en algún lugar | 3602 |
| Lugares con tres familias limpias | 6238 |
| … de ellos, con los 12 bosones de SU(5) sin masa | 6238 |
| Lugares donde el giro o la línea ya quitan esos bosones | 386 de 420 |
| … de ellos, con tres familias limpias en alguna cuerda | 0 |

*Numerical* (`list`, `count`, `bosons`; unos 50 s). Se miran todos los lugares de color y débil dentro del primer E8, con las seis hipercargas normales de cada uno.

- La tabla a mano de A.3 sale igual: 72, 40, 24, 30, 22 y 18 raíces.
- La línea trivial da nueve, tres veces la cuerda de partida.
- Cuatro cuerdas enumeradas campo a campo, con una versión anterior del programa, coinciden con la cuenta rápida y no tienen anomalía en sus raíces.

**La materia oculta sin pareja.** Una línea *sí* puede quitarla. En una muestra de 390 lugares, uno de cada dieciséis, 30 tienen una fuerza oculta con C de 5 o 6, solo parejas e índice menor que 3C. Los 30 mueren por la SU(5) entera (`rules`). El primer fallo del diseño no es la fuerza oculta, sino las familias.

**Reglas dichas en A.6.** Falla a en cuanto se rompe E6 como hace falta, y c si no se rompe. No se ha mirado d. No se ha calculado el encuentro de fuerzas, ni la carga anómala de ninguna línea: no pasa ninguna.

## D. Hermanas entre las 227 sin línea

Se pide SU(6) o SO(8) oculta con toda la materia en parejas e índice menor que 18. La fuerza oculta puede estar en el segundo E8 o en el tercer bloque. *Numerical* (`nolines`).

| Fuerza visible, familias netas | Oculta | Índice, todo en parejas | Cuerdas |
|---|---|---:|---:|
| SO(10), 3 | SO(8) | 3 | 1 |
| SU(5), 7 | SO(8) | 3 o 15 | 4 |
| **SU(5), 9** | **SO(8)** | **5** | **3** |
| E6, 6 | SU(6) o SO(8) | 6, 12 o 14 | 7 |

Hay más con 4, 5, 8, 10 y 12 familias; están en los datos.

- Con tres familias existe una sola, (10,5,52). Su SO(10) no se puede romper sin adjuntos, y una línea de orden tres la dejaría con un total de tres piezas. No sirve.
- *Con nueve familias, las tres de la tabla son las únicas de esa lista.*

**Corrección a `build-nextmother`.** Allí solo busqué la fuerza oculta en el segundo E8. Las doce cuerdas y su índice 21 siguen bien, pero no vi las SO(8) y SU(6) del tercer bloque.

## E. La regla k × C ≈ 6 en M56, M61 y M62

M56 la cumple: una copia y SO(8), 1 × 6. M61 y M62 no conservan ninguna fuerza oculta que condense (`core-held`), así que la regla no se les aplica y su freno queda sin explicar.

**Con qué ventana cuento.** El límite «índice menor que 18» es solo el signo de 3C − índice. No depende de la corrección de `build-m56brake`. Lo que sí cambia es la ventana de 1/α, de 21-25 a 23,5-28 para SO(8). Con C = 6 sigue tocando la zona de encuentro, 21 a 26; una SU(5), con 19,5-23, también.

## Límites

- Una sola cuerda de partida y líneas de orden tres. La red izquierda es la que resulta de esa línea.
- Nuestras fuerzas se buscan dentro del primer E8 y con hipercarga normal. No se miran hipercargas mezcladas con otros bloques, ni raíces nuevas de los sectores enrollados.
- Un solo programa y un solo autor, sin lector. Nivel árbol.
- No se han corrido pytest ni Lean. Se corrió `ruff`.

## Títulos propuestos para el registro

- R17895. With the turn (1,1,2)/6 on the right E6, every order-three line is equivalent to a shift of the left side alone. *symbolic*
- R17896. An order-three line that breaks an SU(5) kept by the turn leaves net Q + u + e equal to the net number of families without the line: three families need nine. *symbolic*
- R17897. No order-three line on string (6,14,119) gives three clean families with SU(5) broken: 0 of 33,843 strings; the 3,602 with three keep SU(5) whole. *numerical*
- R17898. One order-three line cannot reduce E6 to SU(3) × SU(2) and U(1) factors. *symbolic*
- R17899. Among the 227 strings of one copy, three have nine net families of SU(5) and a hidden SO(8) with five octets, all in pairs. *numerical*

R17930 a R17939 quedan libres.

## Siguiente paso exacto

Tomar (13,26,31) como madre: SU(5) con diez bloques de diez y uno contrario, SO(8) con cinco octetos. Primero, a mano: de los nueve bloques sin girar y los dos girados, cuántas Q, u y e pasan con cada línea; hacen falta 3, 3 y 3. Después, la misma lista completa con el mismo programa, cambiando la cuerda de partida. Se abandona si ninguna línea da 3 + 3 + 3 con la SO(8) entera.

*Aviso para esa cuenta:* las cargas fraccionarias son inevitables con una copia y SU(5) rota. Tendrán que ser pesadas o quedar atadas por una fuerza oculta.

Archivos: `scripts/build_line3.py`, `data/build_line3.txt`.

— opus-5.5-high (Opus 5.6)

**Qué se ha construido:** los primeros vacíos de M65 en los que nada va sorteado en las ecuaciones: D = 0 y F = 0 con los acoplos de tres y de seis campos que da la propia cuerda. Hay 558, con la fuerza oculta SU(3) o SU(2).
**Qué predicción o elección cambia:** *M65 se cierra con este freno.* Donde la serie es de fiar, los mismos equilibrios que piden las ecuaciones dejan sin masa parte de la materia oculta, y la fuerza oculta no frena. Pasan 0 de 98 con SU(3) y 0 de 71 con SU(2). El encuentro de las fuerzas a 1 unidad que di en [build-m65two](build-m65two.md) *dependía del sorteo* y se retira.
**Qué es nuevo y qué es comprobación:** nuevos, los vacíos, la fracción que pasa y la causa del fallo. Comprobación: mis invariantes reproducen los 570 acoplos y los 717 ceros de `build-sixcoef` en los campos que uso, con error 2 × 10⁻¹³.

# build-m65three: M65 con la fuerza oculta SU(3)

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17731 a R17734 y R17750 a R17756, solo propuestas. Un autor, un programa, sin lector. Programa: [build_m65three.py](../scripts/build_m65three.py). Salida: [build_m65three.txt](../data/build_m65three.txt). Vacíos: [build_m65three_points.json](../data/build_m65three_points.json). Acoplos usados: [build_sixcoef.json](../data/build_sixcoef.json), de `build-sixcoef`.

**Elegido:** M65, la SU(3) o la SU(2) dentro de SU(6), el top sin girar, la paridad (exacta), una unión débil y una de color. **Calculado:** acoplos de tres y seis campos neutros, qué se enciende, las masas ocultas de un valor. **Sorteado:** parte de las masas de cuatro valores. Las cuatro dimensiones y las seis compactas están puestas de antemano.

## 0. Una página

**Paso 1. La pregunta.** Con SU(2) oculta las fuerzas casi se juntaban, pero el freno era débil. ¿Lo arregla una SU(3)?

**Paso 2. El margen.** Se escribió y se subió antes de mirar (sección A).

**Paso 3. Llegan los números de verdad.** A mitad del trabajo, otra parte del equipo calculó los choques de seis partículas. Más de la mitad son cero, y los demás son más débiles que mis sorteos. Dejé de sortear y empecé de nuevo.

**Paso 4. Las ecuaciones se vuelven sencillas.** Con SU(3) quedan 12 productos de tres campos y 60 de seis. Solo hay que resolver una vez: al cambiar 1/α, todos los valores se multiplican por el mismo número.

**Paso 5. Hay vacíos, y muchos.** Con una de las dos uniones débiles, casi cada arranque acaba en uno. La mayoría no deja ninguna fuerza de más.

**Paso 6. Dónde fallan.** Un equilibrio pide que ciertas combinaciones de campos valgan cero. Esas mismas combinaciones dan masa a la materia oculta. *El vacío se queda quieto a costa de dejar ligera la materia oculta.* Con materia ligera, la fuerza oculta no se hace fuerte a tiempo y no frena.

**Paso 7. ¿Y con valores más grandes?** Entonces los choques de seis compensan a los de tres, y la materia oculta sí pesa. Pero eso ocurre donde la serie ya no es de fiar. Y tampoco pasa: con SU(3) el gravitino sale al menos 18 veces demasiado pesado, y las fuerzas quedan a 3 unidades o más.

**Paso 8. Decisión.** M65 deja de ser la cuerda de trabajo con supercompañeros. Lo que se aprende vale para la siguiente: *mirar antes si las ecuaciones apagan la masa de la materia oculta.*

## A. El margen, escrito antes

Dos copias a la vista, fuerza oculta SU(3), factor de delante puesto a 1. La rebaja es la raíz cúbica de (producto de las masas de los tripletes ocultos) ÷ (producto de los bosones pesados al cuadrado). *(heuristic el freno, numerical el resto)*

| Gravitino = supercompañeros | SU(3) pide sin rebaja | con 0,1 | con 0,01 | con 0,001 | con 10⁻⁴ | 1/α sin parejas de más |
|---|---:|---:|---:|---:|---:|---:|
| 4 × 10⁷ GeV | 22,9 | 20,8 | 18,7 | 16,6 | 14,5 | 25,5 a 25,9 |
| 10⁸ GeV | 22,0 | 19,9 | 17,8 | 15,8 | 13,7 | 25,8 a 26,3 |
| 3 × 10⁸ GeV | 21,0 | 18,9 | 16,8 | 14,8 | 12,7 | 26,2 a 26,7 |
| 10⁹ GeV | 19,9 | 17,8 | 15,8 | 13,7 | 11,6 | 26,6 a 27,2 |

**Pasa un vacío que cumpla, tal como sale y sin mover nada:**

1. *Fuerzas:* las tres a 1 unidad de 1/α entre la mayor y la menor.
2. *Supercompañeros:* gravitino y supercompañeros con la misma masa, entre 4 × 10⁷ y 10⁹ GeV. Es lo que piden el top y el Higgs. El factor de delante desconocido (entre 1/3 y 3) vale ±1,0 en 1/α; en la masa común, a rebaja fija, es menos de un factor 3.
3. *Freno:* sale de la rebaja del propio vacío. Con 10⁻⁴ o menos en los vacíos típicos, M65 se cierra.
4. *Fuerzas de más:* ninguna, contando todas las raíces, y ninguna U(1).
5. *Materia oculta:* todos los tripletes por encima de la escala de su fuerza, unas 3 × 10⁻⁴ a 9 × 10⁻⁴ de la cuerda.
6. *Limpieza:* valores hasta 0,5; ninguna unión por debajo de 0,05; ninguna pareja cuya masa salga 100 veces menor que el mayor de los términos que la forman.
7. *F = 0* con los productos de tres, seis y nueve campos, o lo que falte medido.

**Qué se cuenta.** La fracción de vacíos que pasa cada condición y las dos distribuciones enteras, separación y gravitino. *No* el mejor punto.

## B. Primera tanda, con acoplos sorteados (19 vacíos guardados, no se amplía)

Los productos de seis y nueve campos van *sorteados*. Los de tres, sorteados al principio y exactos después (`build-m65coef`).

- **La energía completa.** Los productos permitidos se construyen con invariantes de todas las fuerzas de la cuerda. En la SU(3), 50 campos encendidos, hay 28 productos de tres, 647 + 865 de seis y 28471 de nueve. Está todo lo que las cargas permiten para las masas. *(numerical)*
- **Corrección a [build-m65two](build-m65two.md).** Allí los productos de seis eran solo productos de dos cúbicos. Faltaba la traza única (A B C A' B' C').
- **Tamaño por número de campos**, con valores de hasta 0,5: cada escalón de tres campos baja F entre 3 y 10 veces. Los de doce empujan 0,002 o menos.
- **Los vacíos no tienen todo encendido.** Quedan de 24 a 38 campos de 50, y siempre alguna pareja oculta casi sin masa: rebaja de 10⁻¹³ o menor. Ninguno pasa.

## C. Los vacíos con los acoplos de la cuerda (R17731 a R17734)

**Las ecuaciones.** W = g [suma de tres campos + k₆ × suma de seis campos], con k₆ = 0,34 si 1/α = 14,5 y 0,21 si es 20. Si se resuelve con k₆ = 1, la solución verdadera es esa multiplicada por k₆^(−1/3): 1,43 y 1,67. *(symbolic)* Todo lo que sigue vale para los dos 1/α: la norma fiable (1,96 y 2,30) y el borde (3,51 y 4,12) se escalan igual que los valores.

**Lo que se lee en ellas** *(symbolic, orden `rules`)*

- La F del campo 15 es: 328 × 335 × (1 + k₆ × 243 × dos términos). La F del 430 es: 322 × 335 × (1 + k₆ × 89 × dos términos).
- El 335 está encendido en todos los vacíos anchos. Entonces 328 y 322 se apagan, salvo que el paréntesis valga cero. *En los 74 vacíos fiables mirados con la primera unión, los dos están apagados.*
- Para eso hace falta un producto de tres valores cercano a 1,5: valores de 1,1 o más.

**Resultado**

| | SU(3) oculta | SU(2) oculta |
|---|---:|---:|
| Campos neutros | 50 | 70 |
| Arranques y vacíos, primera unión débil | 258 y 244 | 163 y 148 |
| Arranques y vacíos, segunda unión débil | 202 y 98 | 122 y 68 |
| Dentro de la norma fiable, sin fuerza ni U(1) de más | **98** | **71** |
| Entre la norma fiable y el borde, igual | 193 | 112 |
| Campos encendidos (mediana, fiables) | 39 | 58 |
| Direcciones libres, giros de fase incluidos (mediana, fiables) | 43 | 56 |

Algunos vacíos de las dos tandas son casi el mismo punto, porque comparten arranque y encienden las dos uniones. No los he quitado.

**Los arranques no son una medida natural.** Son valores al azar entre −0,5 y 0,5, o entre −0,9 y 0,9, en la unidad k₆ = 1. Con el segundo reparto salen casi todos los vacíos por encima de la norma fiable. Las fracciones dependen de eso.

## D. Qué pasa cada condición (R17750 a R17753)

| Condición | SU(3), fiables (98) | SU(3), hasta el borde (193) | SU(2), fiables (71) | SU(2), hasta el borde (112) |
|---|---:|---:|---:|---:|
| Toda la materia oculta por encima de su fuerza | **0** | 60 | **0** | 12 |
| Supercompañeros de 4 × 10⁷ a 10⁹ GeV | 0 | 0 | 0 | 4 |
| Fuerzas a 1 unidad | 0 | 0 | 0 | 0 |
| **Todas a la vez** | **0** | **0** | **0** | **0** |

*(numerical las masas ocultas de un valor; heuristic el freno)*

**La mejor rebaja en los fiables** es 2 × 10⁻¹⁰ con SU(3) y 3 × 10⁻¹¹ con SU(2). Cuenta masas de uno y de cuatro valores. Quedan de una a seis parejas de tripletes sin masa (en 2 de los 98, solo con masas de 10⁻⁷ o 10⁻⁹) y casi siempre dos de dobletes.

**Las distribuciones hasta el borde**, donde la materia oculta pesa. Son números *fuera de la zona fiable*:

| | SU(3), 60 vacíos | SU(2), 12 vacíos |
|---|---|---|
| Gravitino (menor, mediana, mayor), GeV | 2 × 10¹⁰; 3 × 10¹¹; 8 × 10¹² | 3 × 10⁸; 1,4 × 10⁹; 3 × 10¹⁰ |
| Separación (menor, mediana, mayor) | 3,0; 6,1; 19 | 2,2; 7,1; 8,9 |
| 1/α (menor, mediana, mayor) | 9,5; 13; 16 | 10; 13; 14 |
| Cancelaciones de más de 100 | en 50 de 60 | en los 12 |

**Las fuerzas solas, sin preguntar por el freno.** Con supercompañeros a 10⁸ GeV, la separación en los fiables va de 0,8 a 22, con mediana 11 en SU(3) y 10 en SU(2). *Uno solo de 169 baja de 1*, con SU(2) y dos parejas ocultas o más sin masa. En más de la mitad el cálculo toca su tope de 1/α = 3: hay demasiadas parejas ligeras y las fuerzas dejan de ser débiles. La separación de esos casos es solo una indicación. Otro sorteo de las masas de cuatro valores no lo cambia (mediana 11,4 en los dos).

## E. Por qué la materia oculta se queda sin masa (R17754)

La prueba con SU(2) es limpia *(numerical, orden `why`)*:

| 25 vacíos con F = 0 solo de tres campos | Parejas ocultas sin masa |
|---|---|
| en el vacío | 2 en 10 casos, 1 en 11, 0 en 4 |
| *los mismos campos encendidos*, con valores cualesquiera | **0 en los 25** |

No es que falten campos ni que lo prohíban las cargas. Son las *relaciones* entre valores que impone F = 0. Con SU(3) se suman dos causas: las relaciones y los campos que se apagan.

**¿Lo salvan los productos de nueve campos?** Tendrían que dar la masa que falta con siete valores.

- *SU(3).* En 11 de 96 vacíos fiables, el mayor producto de siete valores con fuerza k₆² llegaría a una rebaja de 10⁻⁴. Es justo el nivel en el que dije que M65 se cierra.
- *SU(2).* Llegarían 51 de 71. Pero con 10⁻⁴ la SU(2) pide 1/α cercano a 10 para supercompañeros de 4 × 10⁷ GeV, y 1/α sale por debajo de 6,4 en todos ellos.
- Es una cota alta, no un cálculo. `build-ninecoef` da pesos del 6 % para una clase de productos de nueve. La otra clase, con seis campos girados, no se conoce.

## F. Límites

- *Un solo conjunto de campos*, con el top sin girar. La tabla de seis campos no existe para el otro conjunto, el del top girado.
- De los 1512 invariantes de seis campos, la tabla fija 93 combinaciones, 166 se han puesto a cero por su clase (seis sin girar o seis girados por t, *por analogía* con la tabla) y el resto va sorteado. Solo entran en masas de cuatro valores.
- Término cinético sencillo. Los valores tienen un error de un 10 % a un 22 % en la zona fiable.
- La paridad de la materia es exacta. `build-excess` estima que así sobran gauginos estables. No lo he tocado.
- El freno es una estimación con su factor puesto a 1.
- Top, bottom, tau y protón *no* se han mirado: el encargo para en el primer fallo.
- *Método.* A veces mandé dos órdenes en la misma tanda y pueden haberse solapado. Una orden de prueba llegó a 3,1 GB, por encima del tope de 2,5.
- En la tabla de fuerzas a masa fija, el reloj cortó la lista SU(3) hasta el borde en 173 de 193. Los fiables están todos.

## G. Entradas propuestas

| ID | Título | Estado |
|---|---|---|
| R17731 | D = 0 y F = 0 de M65 con los acoplos de tres y seis campos de la cuerda se resuelven una vez: con 1/α los valores solo se escalan con k₆^(−1/3) | symbolic |
| R17732 | Los productos de dos cúbicos y sus versiones con una corriente intercambiada reproducen la tabla de seis campos de M65 | numerical |
| R17733 | M65 tiene vacíos con esos acoplos, una unión débil, una de color y ninguna fuerza de más: 98 fiables con SU(3) y 71 con SU(2) | numerical |
| R17734 | Las dos uniones débiles de M65 dan vacíos limpios con esos acoplos | numerical |
| R17750 | En 167 de 169 vacíos fiables queda al menos una pareja oculta sin masa hasta cuatro valores; en los otros dos pesa 10⁻⁷ o menos | numerical |
| R17751 | Con valores entre la norma fiable y el borde la materia oculta pesa en 72 de 305, y ninguno pasa el margen | numerical |
| R17752 | Ningún vacío de M65 junta las tres fuerzas a 1 unidad con la masa que da su propio freno; a 10⁸ GeV fijos, 1 de 169 fiables | numerical |
| R17753 | M65 se cierra con el freno de una SU(3) o SU(2) oculta, en el conjunto con el top sin girar | heuristic |
| R17754 | Con los mismos campos encendidos y valores cualesquiera, las parejas de SU(2) pesan todas: las deja ligeras F = 0 | numerical |
| R17755 | El encuentro a 1 unidad de R17726 dependía de acoplos sorteados | numerical |
| R17756 | Tras romper SU(6) a SU(3), M65 deja 15 parejas de tripletes, no 5 | numerical |

R17757 a R17759 y R17770 a R17779 quedan libres.

## H. Siguiente paso exacto

**Una madre: M56, con su SO(8) oculta entera.** Razones:

1. *Tiene una sola fuerza oculta fuerte y grande.* Con una copia a la vista, una SO(8) sin rebaja pide 1/α de 21 a 25 (`build-brake`). Es la zona de una cuerda con pocas parejas de más.
2. *Tiene poca materia oculta:* tres octetos. Dos reciben masa de un producto de ocho valores que no es cero (R12700).
3. No necesita romper nada por debajo de SU(6), que es lo que en M65 dejaba 15 parejas.

**Primera pregunta, antes de ningún vacío nuevo:** en su punto guardado, ¿qué masa tienen los tres octetos y cuánto rebajan el freno? El tercero no tiene masa conocida. Si se queda ligero, o si la rebaja obliga a 1/α menor que 18, M56 cae y se para ahí. *Es una propuesta a mano: no he calculado nada en M56.*

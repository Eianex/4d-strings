# build-count74: las fuerzas de M74 y sus hermanas no se juntan

**Qué se ha construido:** la cuenta de las tres fuerzas para las 38 cuerdas limpias del giro (1,2,3)/6, con cada masa en su menor número de campos. Incluye una regla nueva en nuestro contador, el momento derecho.
**Qué cambia:** M74 *no es una cuerda de trabajo*, y sus hermanas tampoco. No se busca su vacío. Queda el diseño y un número claro para la siguiente cuerda.
**Qué es nuevo y qué es comprobación:** nuevo, el motivo común del fallo: las parejas que deberían quedar ligeras ganan masa demasiado pronto. Comprobación: que mucha carga suelta estorba ya se sabía por M72.

IDs R18096 a R18099 y R18130 a R18139. Las cuatro dimensiones se pusieron de antemano.

## En una página

**Paso 1. La cuerda.** M74 tiene un buen diseño. Una sola línea divide nueve familias entre tres y separa las fuerzas. Tiene un top fuerte y una paridad exacta que protege al protón a primer orden. Le quedan 117 parejas de partículas de más, contando la del Higgs ligero.

**Paso 2. La prueba.** Las tres fuerzas deben valer lo mismo en la escala de la cuerda. Las parejas de más cambian ese encuentro según lo que pesan. Una pareja que gana masa con un campo pesa M · x. Con dos, M · x². Con tres, M · x³.

**Paso 3. Lo que haría falta.** Las 79 parejas con carga y sin color deben pesar mucho: un campo. Las de color y fuerza débil deben esperar: unos dos y medio de media. Lo escribí antes de contar.

**Paso 4. Lo que hay.** Es casi al revés. De las 79 sueltas, 43 pesan con un campo y 36 esperan. De las 37 con color o fuerza débil, 27 pesan ya con un campo.

**Paso 5. El resultado.** Las fuerzas de M74 fallan por 5,6 unidades de 1/α, y por 6,0 si se respeta su paridad. El margen era 0,5. *Ninguna de las 38 baja de 3,4.*

**Paso 6. ¿Se arregla apagando campos?** Apagué uno a uno los que dan masa pronto a lo que debe esperar. M74 mejora a 4,9 y la mejor de cinco, (49,29,5), a 2,8. No basta, porque lo suelto también se queda sin masas.

**Paso 7. Qué la curaría.** Si en M74 lo suelto pesara con un campo y lo demás esperara dos más, el fallo sería 0,09. Si solo hubiera la mitad de sueltas y con un campo, 0,49. *El contenido no es el problema: lo es el orden en que las masas aparecen.* Una regla que proteja a la vez lo coloreado y lo débil lo cambiaría. En estas 38 no hay ninguna: con todos los campos encendidos, ninguna pareja tiene la masa prohibida.

## A. Márgenes, antes de la cuenta

**1. Lo que piden las fuerzas.** Con supercompañeros a m = 10⁷ GeV y nada más, 1/α en la escala de la cuerda (5 · 10¹⁷ GeV) sale 25,6 para la hipercarga dividida por 5/3, 31,4 para la débil y 33,5 para el color. *Numerical, un lazo.* La materia de más baja cada número. Hace falta que baje el color 7,8 y la débil 5,8 *más* que la hipercarga.

**2. Lo que trae M74.** Una pareja de masa M · xⁿ baja 1/α en (su peso) · n · ln(1/x) ÷ 2π. Sumo los pesos de las 117 parejas con n = 1:

| | hipercarga ÷ 5/3 | débil | color |
|---|---:|---:|---:|
| 79 sueltas | 19,6 | 0 | 0 |
| las demás, sin el Higgs ligero | 9,1 | 20 | 21 |
| total | 28,7 | 20 | 21 |

*Van en contra:* bajan más la hipercarga, justo la que debía bajar menos.

**3. El margen.** Con x = 0,1 el factor es 0,37. Las fuerzas piden color − hipercarga = +21 y débil − hipercarga = +16. M74 da −8 y −9 si todo gasta un campo. **Solo sale si lo suelto pesa con un campo y lo coloreado y lo débil esperan a unos dos y medio de media.** Pasa si el fallo es menor de 0,5 con x entre 0,03 y 0,2. Muere si es mayor en todo ese tramo. Más de 40 sueltas con dos campos lo matan ya.

**4. Qué cuenta como «menor número de campos».** El giro (1,2,3)/6 actúa solo a la derecha, y sus tres planos son distintos. Un producto de n + 2 campos necesita n − 1 cambios de imagen. Cada uno quita una unidad de momento a un plano. A la vez añade un vector de la red derecha D4 + A2: en el plano 1, uno de cinco; en el 2, uno de tres; en el 3, uno de seis. Exijo tres cosas: carga cero, momento entero y al menos uno en cada plano, y momento derecho cero tras sumar esos vectores. La tercera separa las copias de un mismo sector. *Symbolic; condición necesaria.*

**5. La paridad de M74** quita campos: quedan 40 o 42 encendidos de 79. Con menos campos los números n solo pueden subir, para lo pesado y para lo ligero.

## B. El contador

*Numerical*, `scripts/build_count74.py check`. Antes de contar:

- Doce uniones escritas campo a campo: tres Q u H de primer orden y nueve masas con uno, dos y tres campos. En todas, los momentos suman lo que pide A.4. Salen los tres tops de build-turn123.
- En las 125 masas con dos campos que carga y planos permiten, la fase del giro es entera. *Es una consecuencia, no se impone.* Solo 15 pasan la regla del momento derecho. **Sin ella se contarían ocho veces más.**
- 131 parejas giradas con las fuerzas que quedan enteras: el mismo número de campos en todas.

*Aviso sobre pases anteriores.* En el giro (1,1,2)/6 no usé esa regla. Los números de campos de build-m72vac y build-fewloose pueden ser mayores que los escritos. He comprobado que las dos uniones u e D y los dos tops de primer orden de (69,31,24,2,3) la cumplen. Su descarte sigue: aunque Q Q D pidiera cinco campos, el protón duraría demasiado poco.

## C. La cuenta estricta

*Numerical*, un lazo; freno *heuristic*, con factor de 1/5 a 5. Una cuerda por cada uno de los once contenidos; las demás tienen la misma tabla de partículas y las supongo iguales. SO(8) de tamaño 6, con sus octetos con masa dentro del freno. Sin paridad, que es el caso favorable.

| Cuerda | sueltas | con 1, 2, 3, 4 y más campos | fallo con x = 0,1 | 0,2 | 0,3 |
|---|---:|---|---:|---:|---:|
| **M74** (49,38,2) | 79 | 43, 17, 12, 1, 6 | 7,7 | 6,3 | 5,6 |
| M74 con su paridad | 79 | 29, 19, 8, 4, 19 | 8,6 | 6,9 | 6,0 |
| (49,29,5) | 87 | 54, 18, 3, 12, 0 | 5,5 | 4,5 | 4,0 |
| **(75,29,8)** | 112 | 60, 0, 34, 18, 0 | 4,3 | 3,7 | **3,4** |
| (16,47,5) | 81 | 54, 6, 18, 3, 0 | 4,9 | 4,2 | 3,7 |
| (37,2,7) | 88 | 61, 19, 8, 0, 0 | 5,7 | 4,7 | 4,3 |
| (51,47,8) | 93 | 66, 9, 15, 3, 0 | 6,0 | 4,9 | 4,3 |
| (51,29,4) | 114 | 72, 21, 12, 9, 0 | 6,2 | 5,1 | 4,4 |
| (78,20,2) | 81 | 46, 11, 9, 15, 0 | 7,0 | 5,6 | 4,8 |
| (46,56,5) | 86 | 19, 12, 29, 26, 0 | 7,3 | 6,0 | 5,3 |
| (73,20,6) | 96 | 51, 14, 7, 18, 6 | 7,3 | 6,0 | 5,3 |
| (16,20,3) | 86 | 54, 5, 13, 14, 0 | 8,2 | 6,7 | 5,8 |

- **Parejas protegidas: ninguna en ninguna.** Todas las masas las paga la carga de los campos encendidos.
- El fallo baja al subir x, pero no llega a cero. Con x cerca de 1 todas las parejas están en la escala de la cuerda, y las fuerzas de siempre ya fallan solas por unos 3,5 a 4 (A.1).
- En M74 con paridad, un grupo de los 18, el de 42 campos que da build-turn123.

**Cota.** Dejo libre la masa de lo coloreado y lo débil, y lo suelto con sus campos. *Así sí pasa*, con x de 0,16 o más en M74 y de 0,05 en (49,29,5) y (16,47,5). Lo coloreado y lo débil esperarían entonces de tres a cinco campos de media, o más. Por eso una regla que los protegiera no queda excluida por la cota.

**La relajación.** Apago el campo que da más masas de un campo a lo coloreado y lo débil, si D = 0 lo permite, y repito. Las U(1) pueden quedar enteras. Lo hice en cinco cuerdas:

| Cuerda | sin apagar | mejor al apagar | encendidos |
|---|---:|---:|---:|
| M74 | 5,6 | 4,9 | 57 de 79 |
| (49,29,5) | 4,0 | **2,8** | 49 de 77 |
| (16,47,5) | 3,7 | 2,9 | 73 de 77 |
| (75,29,8) | 3,4 | 3,4 | 59 de 69 |
| (51,29,4) | 4,4 | 4,0 | 67 de 77 |

El mejor conjunto de cada una no deja ninguna U(1) entera. *No es una búsqueda completa de las U(1) posibles*, y las otras seis no las he apagado. Como la cota no excluye una U(1) buena, esto cierra las cuerdas en la práctica, no por demostración.

**Curas** (*numerical*, cambiando la tabla a mano; no son cuerdas):

| Cambio | M74 | (16,47,5) | (75,29,8) |
|---|---:|---:|---:|
| ninguno | 5,6 | 3,7 | 3,4 |
| todo lo suelto con un campo | 2,6 | 2,7 | 1,2 |
| la mitad de sueltas, con un campo | 0,49 | 1,9 | 0,8 |
| ninguna suelta | 0,7 | 1,2 | 1,5 |
| lo suelto con un campo y el resto espera dos más | **0,09** | **0,25** | 2,0 |

*Quitar todo lo suelto no es lo mejor.* Hace falta algo de hipercarga que acompañe al color y a la fuerza débil.

## D. El protón en M74

*Numerical*, con la paridad del grupo de 42 campos.

- **u d d, Q L d y L L e entre materia ligera: prohibidos**, con hasta cuatro campos. Los de primer orden llevan siempre un campo par, que es pesado. Confirma build-turn123.
- **Tripletes.** Hay cuatro D. No hay Q Q D de primer orden; sí un u e D, con el D impar 23. Contando todas: Q Q D aparece con dos campos en seis uniones, y u e D con uno de dos campos y cuatro de tres o cuatro. Esos D ganan masa con un campo en la cuenta estricta, así que pesan cerca de M · x.
- **Términos de cuatro partículas.** La paridad no los toca. **u u d e existe sin ningún campo neutro**, con las u 67 y 179, no con la del top; con uno, en dos más. Q Q Q L aparece con dos campos en 18. *Es un peligro abierto.* Con masa M de la cuerda y supercompañeros pesados puede aguantar o no; depende de mezclas que no conozco.

Con las fuerzas ya fuera, no sigo. No he mirado los signos de F = 0 ni el b: la cuerda cae antes.

## E. Límites

- Un solo x, un lazo, coeficiente 1 y sin umbrales de la cuerda. Valores distintos para cada campo podrían juntar las fuerzas, pero serían números elegidos.
- La regla del momento derecho es necesaria; no asegura que el coeficiente no sea cero.
- Lo que espera más de cuatro campos se cuenta con cinco.
- Un lugar por contenido. No he mirado las madres SO(10) y E6 de build-turn123.

## F. Títulos propuestos para el registro

- **R18096** (*symbolic*) For the turn (1,2,3)/6 on the right alone, a coupling of n + 3 fields needs the total right momentum to be a sum of H_i − 1 roots of phase s_i for each plane; this is a necessary rule besides charge and plane momentum.
- **R18097** (*numerical*) With one size x and every mass at its least number of fields, the three forces of M74 miss by 5.6 or more for x up to 0.3, and by 6.0 with its matter parity.
- **R18098** (*numerical*) The eleven contents of the 38 clean places of (9,5) miss by 3.4 or more, with no protected pair.
- **R18099** (*numerical*) In M74 the content would pass (0.09) if loose pairs took one field and the others two more than they do.
- **R18130** (*numerical*) The matter parity of M74 forbids u d d, Q L d and L L e among light matter up to four fields; u u d e is allowed with no neutral field.
- R18131 a R18139: libres.

Mapa: M74, *descartada como cuerda, viva como diseño*; las fuerzas fallan por 5,6. (49,29,5) y (75,29,8), *descartadas*, por 4,0 y 3,4.

## G. Archivos y siguiente paso

Código: `scripts/build_count74.py`; necesita `build_turn123.py` y `build_line3.py` de la rama build-excess. Salidas: `data/build_count74.txt`.

**Siguiente paso exacto.** Antes de otra lista, pedir a mano una carga que tengan todas las parejas con color o fuerza débil y ninguna suelta, y que los campos neutros de D = 0 no tengan. Las familias protegidas de build-m72vac eran eso para seis parejas. Aquí haría falta para unas treinta. Las madres SO(10) y E6 de este mismo giro se pueden pasar por `strict` en unos diez segundos por cuerda, si build-turn123 las examina.

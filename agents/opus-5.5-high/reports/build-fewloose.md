# build-fewloose: familias protegidas y pocas cargas sueltas, a la vez

**Qué se ha construido:** la cuenta que cruza dos rasgos en las 904 cuerdas guardadas, y la búsqueda de una regla que salve al protón en la mejor. No sale ninguna cuerda viva.
**Qué cambia:** la cuerda (69,31,24,2,3) *se descarta*, y con ella los supercompañeros cerca de 10⁷ GeV con tripletes ligeros. La próxima cuerda debe separar color y fuerza débil con media vuelta, o esconder la separación en un sector sin partículas.
**Qué es nuevo y qué es comprobación:** nuevo, el reparto exacto de la lista: *media vuelta da pocas cargas sueltas y ninguna familia protegida; el tres da lo contrario.* Comprobación: que un triplete ligero con dos uniones mata al protón es conocido.

IDs R18090 a R18099 y R18130 a R18139. Se parte de cuerdas con cuatro dimensiones; aquí no se deduce ese cuatro.

## En una página

**Paso 1. Qué buscaba.** La cuerda anterior tenía tres familias completas. Sus propias cargas impedían pesar a tres parejas de tripletes y tres de Higgs. Eso ayuda a que las fuerzas se junten. Le sobraban 45 parejas de partículas con carga de un tercio o dos tercios sin color. Quería una con el mismo esqueleto y siete sueltas o menos.

**Paso 2. De dónde salen las sueltas.** Color y fuerza débil nacen juntos dentro de una fuerza mayor, SU(5). Algo los separa: el giro, la línea o los dos. Un campo que da la vuelta que los separa recoge una fracción de carga. Hay doce tipos de vuelta que cuentan.

**Paso 3. Dos formas de separar.** El ordenador ordena las 904 cuerdas por esa fase:

- Con fase de *media vuelta*: 6 de los 12 tipos dan fracciones. Son 776 cuerdas. La mejor tiene 10 parejas sueltas. **Ninguna protege una familia.**
- Con fase de *un tercio o un sexto*: 8 o 10 de los 12. Son 128 cuerdas. La mejor tiene 35. **Todas las protegidas están aquí**, con 39 sueltas o más.

Así que en esta lista las dos cosas buenas no van juntas. No es una prohibición general.

**Paso 4. Un acompañante.** Hay 40 cuerdas con un solo top por Higgs a primer orden. Son *las mismas* 40 que protegen justo tres parejas de cada clase. Las demás tienen dos tops o ninguno. No tengo una razón.

**Paso 5. El protón.** En la mejor protegida, el triplete ligero D se une a un quark y un electrón con toda la fuerza (u e D). También se une a dos quarks (Q Q D) a través de tres campos. Con las dos uniones el protón se rompe. A mano, unas trece potencias de diez más de lo permitido en la amplitud.

**Paso 6. ¿Una regla lo evita?** La primera unión no se puede quitar: es de primer orden y nada la apaga. La segunda sí se puede prohibir con una regla de orden dos o tres. Pero esa regla obliga a apagar campos neutros. Entonces, *en el mejor caso, 17 de las 45 parejas sueltas no ganan masa nunca*. **Muere ahí.** No sigo con su vacío.

## A. A mano

1. **Dónde viven las cargas sueltas** (*symbolic*). Sea x un bosón que une color y fuerza débil. Un campo del sector (a, b), con a giros V y b líneas W, lleva la fracción a V·x + b W·x. Es la regla de build-noexo con una línea más. En (69,31,24,2,3), V·x = 1/3 y W·x = 2/3: solo son sanos los sectores con a = b módulo 3. El giro V + W deja x quieto. *Contado así, la línea sola separa, y toda fracción viene de sectores de línea.*
2. **Por qué 39 de 45 llevan 1/3** (*heuristic*). La carga de 1/3 gasta 1/15 de la norma; la de 2/3 gasta 4/15. El total es 2, y a la primera le queda más sitio.
3. **Por qué hay protección.** Las dos cargas de las familias, vistas en el primer E8, son las de un **E6 de verdad**: 72 raíces en el plano que forman con nuestras fuerzas (*numerical*). Una de las dos está mezclada a partes iguales con el segundo E8. Hay tres neutros de cada una de las dos clases del 27, y ninguno contrario. D = 0 pide que la suma de cargas sea cero, y con cargas de un lado no sale. Quedan apagados y las cargas, enteras. *La asimetría entre izquierda y derecha de las familias las protege.* El argumento es *symbolic*; que baste en otras cuerdas no está probado.
4. **¿Es cosa de la madre?** No. Con la misma madre, 860 de 904 lugares no tienen las dos protecciones.
5. **¿Se contradicen protección y vaciado?** No por principio: son sectores distintos. En la lista, sin embargo, no van juntos.
6. **Vaciar un sector** pide estados izquierdos muy ligeros (regla de build-noexo, citada). Ese camino es de build-noexo y no lo sigo.

## B. La cuenta en los 904 lugares

*Numerical*, a partir de los exámenes ya guardados de build-nine31.

| Fase de x: giro, línea | tipos con fracción | lugares | sueltas, mínimo y media | tops por Higgs | tripletes y Higgs protegidos |
|---|---:|---:|---|---|---|
| 1/2, 0 | 6 de 12 | 776 | 10 y 20,8 | 0 en 280, 2 en 496 | ninguno |
| 0, 1/3 | 8 de 12 | 20 | 52 y 60,4 | 2 | ninguno |
| 1/3, 1/3 o 2/3 | 8 de 12 | 76 | 35 y 39,9 | 1 en 8, 2 en 68 | los dos en 12, uno en 48, nada en 16 |
| 1/6, 1/3 o 2/3 | 10 de 12 | 32 | 39 y 45,2 | 1 | tres y tres en los 32 |

- Tres y tres, con sueltas: 39, 43, 44, 45, 48. Con 56 hay un caso de cuatro y tres. **Con siete o menos: ninguno.**
- De esos contenidos, solo el de 45 puede dar masa a todo lo suelto. En los otros quedan 12 o 16 parejas sin masa por cargas.
- No es que más tipos con fracción den siempre más sueltas: la segunda fila tiene 8 y es la peor.

**Fallo estricto de las fuerzas**, sin nada libre (*numerical*, un lazo; freno *heuristic*). Se comparan x = 0,03, 0,1 y 0,2:

| Lugar | sueltas | fallo | nota |
|---|---:|---|---|
| (34,83,49,1,3) | 10 | 3,5 / 3,4 / 3,4 | dos tops iguales |
| (19,10,52,0,7) | 11 | **2,7** / 2,8 / 3,0 | dos tops iguales |
| (22,4,52,0,4) | 12 | 4,3 / 3,7 / 3,3 | dos tops iguales |
| (69,31,24,2,3) | 45 | 4,5 / 4,0 / 3,8 | un top, tres y tres |

*Pocas sueltas no bastan.* La mejor sin protección falla por 2,7. En las tres primeras el Higgs ligero se deja ligero a mano.

**¿Y un top único con par extra, como en M71, con 15 sueltas o menos?** No hay ninguna. La mínima es 17: (38,62,20,2,21), con dos pares extra de Q y uno de u. Su fallo estricto es 5,2 o más. La siguiente, (94,31,49,1,0), tiene 19 y falla por 6,7 o más. *Numerical.*

*Corrección de programa.* `strict` restaba mal el Higgs ligero cuando ninguna ley lo protege. Está arreglado. Los números ya publicados de (69,31,24,2,3) no cambian.

**build-turn123:** no repito nada. Su informe da de 117 a 163 parejas exóticas por contenido, y dice que en los 11 contenidos con top todas pueden pesar. Por eso esos 11 tampoco tienen la protección. Lo leo en su texto; no lo he calculado.

## C. El protón en (69,31,24,2,3)

Menor número de campos neutros, con los 49 encendidos (*numerical*, por cargas, sectores y momento de los planos):

| Unión | cuántas y con cuántos campos |
|---|---|
| u e D | 2 a primer orden, 11 con uno, 14 con tres |
| Q Q D | las 27 con tres |
| u d D̄ | las 27 con tres |
| Q L D̄ y Q d H_d | 20 con uno, 7 con tres |
| L e H_d | las 27 con tres |

1. **Sin regla.** Con los 49 encendidos no queda ninguna regla discreta aparte de las tres U(1), y ellas permiten las dos uniones. Con masa de D de 10⁷ GeV y x = 0,03, la amplitud es x³ ÷ m² = 3 · 10⁻⁵ ÷ 10¹⁴, unos 3 · 10⁻¹⁹ GeV⁻². Hace falta del orden de 10⁻³² (*heuristic*, sin mezclas de familias).
2. **Regla que quita u e D y Q L D̄:** *imposible*, de orden dos o tres. Los dos términos u e D de primer orden están siempre.
3. **Regla que quita Q Q D y u d D̄.** Existe por cargas. Pido masas para las tres familias con un H_u y un H_d, y que no toque nuestras fuerzas ni la oculta. Incluyo fases por sector.
   - Orden dos: 256 conjuntos de campos permitidos, 13 que no están dentro de otro. En el mejor quedan 38 encendidos. Ganan masa **28 de 45** sueltas, con cualquier número de campos.
   - Orden tres: 2618 conjuntos, 25 que no están dentro de otro. El mejor es el mismo: **28 de 45**.
   - Además quedan enteras cuatro U(1) más que antes.
4. Esas 17 parejas empujan la hipercarga durante todo el camino. El fallo, que ya era de 2,4 a 4, solo puede crecer (*heuristic*: no lo he recalculado).

**Muere en el paso 3 del encargo.** No calculo la rotura de las dos cargas ni el vacío.

## D. Límites

- *Añadido tras build-count74:* el contador no usa aquí la regla del momento derecho. Los números de campos de Q Q D y de las masas pueden ser mayores que los escritos. Las dos uniones u e D de primer orden sí la cumplen, comprobado; el descarte sigue.
- En las cinco cuerdas sin protección, el programa agrupa mal algunos multipletes ocultos. Eso solo mueve la escala m de los supercompañeros en el freno; el fallo puede cambiar algo. En (69,31,24,2,3) el agrupado es correcto.
- Solo la lista de una madre, (13,26,31), con una línea de orden tres. El reparto de la tabla no es un teorema.
- Reglas de orden dos y tres hechas con cargas y sectores. No he mirado reglas que giren también los planos, ni otros órdenes.
- Las reglas se exigen exactas. Una rota muy débilmente pediría Q Q D menor que 10⁻¹⁸ aproximadamente, frente al x³ = 3 · 10⁻⁵ de aquí.
- La cuenta de sueltas de B viene de pares por cargas, sin F = 0.
- Si los neutros del 27 se encienden cerca de la escala de los supercompañeros, algunas de las 17 podrían pesar como mucho eso. No arregla las fuerzas.

## E. Títulos propuestos para el registro

- **R18090** (*numerical*) In the 904 stored places of (13,26,31), colour and weak split by a half turn in 776; these have at least 10 loose pairs and none protects triplet or Higgs pairs.
- **R18091** (*numerical*) All 44 places that protect at least three triplet and three Higgs pairs split them with a phase of order three or six, and have 39 loose pairs or more.
- **R18092** (*numerical*) The 40 places with exactly one top per Higgs at first order are the 40 with exactly three protected triplet pairs and three Higgs pairs.
- **R18093** (*numerical*) The protecting charges of (69,31,24,2,3) span, with ours, the plane of an E6 of the first E8; one of them is mixed with the second E8.
- **R18094** (*numerical*) In (69,31,24,2,3), u e D exists at first order and Q Q D with three neutral fields; no discrete rule is left with 49 fields on.
- **R18095** (*numerical*) In that place no rule of order two or three made of charges and sectors forbids Q Q D and keeps the masses of the families, without leaving at least 17 loose pairs massless.
- R18096 a R18099 y R18130 a R18139: libres.

Mapa: (69,31,24,2,3), *descartado*; el protón y las cargas sueltas no se arreglan a la vez.

## F. Archivos y siguiente paso

Código: `scripts/build_fewloose.py` (órdenes `count`, `phase`, `root`, `terms`, `rule`) y `scripts/build_onesize.py`. Salidas: `data/build_fewloose.txt`.

**Siguiente paso exacto.** Con esta madre, ninguno para este fin. El diseño que pide la cuenta es a mano: separar color y fuerza débil con media vuelta (6 tipos con fracción en vez de 8 o 10), y que los sectores sanos no traigan ningún neutro del 27 contrario. No sé si existe. El otro camino, vaciar del todo los sectores fraccionarios, es de build-noexo.

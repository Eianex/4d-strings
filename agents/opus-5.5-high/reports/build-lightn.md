**Qué se ha construido:** la razón que dejaría ligero a *un solo* neutrino derecho, puesta a prueba en M65 y en las otras tres cuerdas guardadas con fuerza oculta útil.
**Qué predicción o elección cambia:** ninguna de las cuatro da la grieta con un neutrino ligero. La paridad de materia vuelve a ser *exacta*, y lo que se suelta es que el dilatón (con sus gravitinos) sea lo último en desintegrarse.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, la cuenta de qué reglas dejan un N solo, su precio en M65 (una familia de quarks que no se mezcla) y las listas de orden 3 y 4. Conocidos: las condiciones de anomalía de las reglas discretas y los modelos con neutrino derecho ligero ([hep-ph/9911327](https://arxiv.org/abs/hep-ph/9911327), [hep-ph/0508297](https://arxiv.org/abs/hep-ph/0508297), resúmenes leídos). Corrige dos puntos de [build-crack](build-crack.md).

# build-lightn: ¿quién mantiene ligero un neutrino derecho?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17815 a R17819 y R17830 a R17839, solo propuestas. Un autor, un programa, sin lector. Programa: [build_lightn.py](../scripts/build_lightn.py). Salida: [build_lightn.txt](../data/build_lightn.txt).

## 0. Una página

**Paso 1. La pregunta.** En nuestro freno sobran gauginos. Un neutrino derecho N ligero les daría una salida. Pero en la cuerda los N pesan muchísimo. ¿Qué dejaría ligero a *uno solo*?

**Paso 2. Qué hace falta para no tener masa.** Un N puede formar masa consigo mismo, N N. La paridad de materia no lo impide: impar por impar es par. Hace falta una regla más fina, con tres o cuatro clases en vez de dos. Cada N solo hace pareja con uno de la clase opuesta. *Si hay uno de más en una clase, ese se queda sin masa.* Es como un baile con tres chicos y dos chicas.

**Paso 3. Con tres clases, a mano.** Las anomalías obligan a que los neutros que sobran sean 0, 3, 6…, si la pareja de Higgs también puede formar masa. *Uno solo es imposible.*

**Paso 4. Con cuatro clases, en M65.** Aquí sí aparece: en una parte de la lista mirada, *exactamente un N sin masa* en todos los casos que pasan. Pero trae un precio. La regla pone a una familia de quarks en otra clase, y esa familia no puede mezclarse con las demás. En la naturaleza se mezclan. *Falla.*

**Paso 5. Si pido que los quarks se mezclen.** No sobra ningún N. Ni en M65 ni en las otras tres cuerdas, con tres o cuatro clases. La lista es completa.

**Paso 6. ¿Y por longitud?** Los productos van de tres en tres: 1, 4, 7, 10 valores. En M65 hay un N especial: le hacen falta *siete*, y consigo mismo más de diez. Aun así pesa entre 10⁻⁶ y 10⁻² de la escala de la cuerda, y debería pesar 10⁻⁹ o menos. Bastaría con que todos los valores fueran de 0,02 a 0,05. En los vacíos de M65 llegan a 0,8.

**Paso 7. Qué se suelta.** De las tres hipótesis del freno, la más barata es *que el dilatón sea lo último*. Un escalar que pese menos que dos gauginos no puede producirlos. Si ese escalar decae el último, diluye los que había. Entonces la paridad puede ser exacta.

| Con m = 10⁷ GeV | |
|---|---|
| Masa del último escalar | 5 × 10⁵ GeV |
| Temperatura al decaer | 22 MeV (hacen falta más de 4) |
| Inflación más fría que | 0,06 m |
| Dirección plana que guarda el exceso | 0,16 M_P |

**No es gratis.** Pide un escalar nuevo, una inflación más fría y una dirección plana mucho más larga que la que daba (u d d)². Con m = 10⁶ el escalar decae demasiado tarde, y con 10⁸ o 10⁹ la inflación debe ser aún más fría. *Solo 10⁷ queda cómodo.*

*Confianza: pasos 2 y 3, a mano. Pasos 4 y 5, comprobado por código, con las cargas exactas. Paso 6, código con acoplos sorteados. Paso 7, estimación.*

## A. La prueba, escrita antes de mirar ninguna cuerda

m es la masa de las supercompañeras, de 10⁷ a 10⁹ GeV. x es el tamaño de un valor, de 0,05 a 0,5. *(heuristic, factores de orden uno puestos a 1)*

1. **Masa de N ≤ m.** Por longitud: x^n ≤ m/M_s = 2 × 10⁻¹¹ (m = 10⁷). Con x = 0,05 son 9 valores; con 0,37, 25; con 0,5, 36. O una regla que la prohíba a todo orden.
2. **Mezcla L H_u:** ξ = μ'/μ entre 10⁻¹³ y 8 × 10⁻⁵ (m = 10⁷), de `build-crack`. Si N vale √(m M_s), el acoplo debe ser 5 × 10⁻¹⁰ o menos; si N vale m, 10⁻⁴ o menos.
3. **Neutrinos medidos.** Tres ligeros, al menos dos con masa. |Δm²| con precisión del 6 al 15 % ([NuFIT 6.0](https://arxiv.org/abs/2410.05380), resumen leído); de ahí 0,009 y 0,05 eV como mínimo. Masa directa menor de 0,45 eV ([KATRIN](https://arxiv.org/abs/2406.13516), resumen leído). *Un N sin masa propia con acoplo de 10⁻⁴ daría 10 MeV: no vale.* N tiene que ganar masa, o no tocar a L H_u en W.
4. **Quién empuja N fuera de cero:** decir si el signo de su masa² es elegido, obligado o desconocido.
5. **La cuerda:** tres familias sin espejos ligeros, D = 0 con solo nuestras fuerzas y la oculta, las dos fusiones, un top a primer orden.

**Lista.** De las 25 cuerdas guardadas de dos copias, solo cuatro tienen una fuerza oculta que no ata materia nuestra: los contenidos 23 (M65), 24, 15 y 16 (tabla de `build-sisters`). Las cuatro, y ninguna más. El gasto de R17682 solo está medido en M65. Paro en las dos primeras que pasen.
**Falla** el mecanismo si ninguna de las cuatro deja un número neto de N.

## B. Los mecanismos, a mano

**(a) Un número neto de N (R17815, R17816).** La matriz de masas de N es simétrica. Una regla de orden p da a cada N una clase c, y la masa solo une c con p − c. Sobran |n(c) − n(p−c)|. Los campos que se comen las fuerzas rotas van por parejas ±c y no cambian la cuenta.

Reglas de anomalía. a y h son las clases de H_d y H_u; todos los quarks y leptones cargados tienen masa. Los campos pesados van por parejas y no cuentan.

- *Orden 3.* Fuerza débil: Σℓ + a + h = 0. Gravedad: Σℓ + 2(a+h) + k = 0, con k el neto de neutros. Restando, **k = −(a+h) módulo 3**. Si H_u H_d está permitido, k es 0, 3, 6… Si no, puede sobrar uno, y es justo el que puede multiplicar a H_u H_d. *Symbolic.*
- *Orden 4.* Color: 3(a+h) = 0, así que **H_u H_d siempre está permitido**. La gravedad solo pide una paridad: un N solo es posible. *Symbolic.* Las listas del programa cumplen las dos.

Un N solo con clase de orden 4 frena en N⁴/M_s, vale √(m M_s) y gana él mismo una masa de orden m. Su valor sería 4,5 × 10⁻⁶ M_s con m = 10⁷. *Heuristic.*

**(b) Longitud (R17817).** N N lleva 1, 4, 7, 10… valores. Para bajar de m = 10⁷ GeV: 7 si x ≤ 0,03; 10 si x ≤ 0,085; 25 si x = 0,37.

**(c) Dirección plana impar.** Escalar y fermión tienen la misma paridad, así que es otra vez un N ligero. No añade nada.

**(d) Otra salida para el gaugino.** Una partícula oculta impar más ligera *hereda el sobrante*: con el mismo número, solo cabe si pesa unos MeV o menos. Un neutro par sin masa por una regla lo evitaría, pero en las cuatro cuerdas el neto de neutros pares también es cero. Una fuerza oculta con todos sus quarks pesados no rompe la paridad: sus pares condensados heredan la paridad de su masa. *Argumento físico.*

**Quién empuja N fuera de cero: desconocido.** Haría falta masa² negativa, y ninguna cuerda la da calculada. Como no hay N ligero, no se llega a esa pregunta.

## C. Las cuatro cuerdas (R17818, R17819, R17830, R17831)

Se piden: tres familias, ninguna carga sin pareja, masa para todos los quarks y leptones cargados, quarks que se mezclan, las dos fusiones y D = 0 con solo nuestras fuerzas y la oculta. La lista recorre *todas* las reglas de cada orden. D = 0 se decide con un programa lineal exacto.

| Cuerda, fuerza oculta | Orden 3: reglas, y las que dejan D = 0 | Orden 4: distintas con D = 0 | N neto |
|---|---:|---:|---:|
| 23 (M65), SU(2) | 14 348 907 → solo la trivial | 1 802 | **0** |
| 23 (M65), SU(3) | 4 782 969 → solo la trivial | 362 | **0** |
| 24, SU(3) | 4 782 969 → solo la trivial | 506 | **0** |
| 15, SU(3) | 4 782 969 → solo la trivial | 464 | **0** |
| 16, SU(3) | 4 782 969 → solo la trivial | 464 | **0** |

- «Trivial» es la que no distingue ningún campo neutro. «0» vale para todas las paridades de materia de cada cuerda (de 240 a 896) y también para los neutros pares.
- **Sin pedir mezcla, M65 con orden 4.** En la cuadragésima parte de la lista pasan 176 reglas con paridad, y las 176 dejan *exactamente un N* y ningún neutro par. Los tres leptones se parten en 2 + 1, y los quarks también. *Numerical, muestra de 1 en 40.*
- *Por qué no se arregla.* Para mezclar la familia suelta (4 %) habría que romper la regla con N² ≈ 0,04, o sea N ≈ 0,2 M_s. Entonces N ya no es pequeño y la grieta es enorme. *Argumento físico.*
- De 24, 15 y 16 no hay ningún vacío guardado. Aquí solo hablan sus cargas. El gasto de R17682 no se ha mirado, porque ninguna llega a ese punto.

## D. M65 por longitud (R17832, R17833)

- Un campo, 177 en t(0,2,1), no entra en ninguna masa con hasta cuatro valores, *sean cuales sean los acoplos*. No lo come ninguna fuerza (97 a 100 % libre). Su primera masa lleva siete valores y va con otro N. N N consigo mismo no sale ni con diez.
- Con todos los productos hasta siete, el N más ligero pesa, en unidades de la cuerda:

| Vacío | Más ligero | Tope para m = 10⁷ / 10⁹ GeV |
|---|---:|---:|
| 18 0 11 | 2 × 10⁻³ a 10⁻² | 2 × 10⁻¹¹ / 2 × 10⁻⁹ |
| 18 0 45 | 10⁻⁶ a 2 × 10⁻⁴ | igual |
| 18 2 33 | 4 × 10⁻³ a 2 × 10⁻² | igual |

- Con todos los valores iguales a 0,02, 0,05 y 0,1 pesaría unos 5 × 10⁻¹², 3 × 10⁻⁹ y 4 × 10⁻⁷. Es contar potencias, no un vacío.
- Además L H_u N sale *sin ningún valor* para ese campo. El acoplo sería de orden uno, no 10⁻⁴, salvo que los L y H_u ligeros apenas lo contengan. No mirado.
- **Aviso de una cuenta a medias.** Con los siete valores puestos solo en ese campo salía 10⁻¹⁸ en el segundo vacío. Al ponerlos en todos los N, sube a 10⁻⁶ o más. La cifra pequeña no era real.

**Correcciones a build-crack.** (1) R17805 daba 3 × 10⁻³ como N más ligero, sin quitar bien los campos comidos. Es 10⁻⁶ en el mejor vacío; la conclusión no cambia. (2) Las raíces de la segunda copia estaban mal escritas. Repetido: M65 sigue sin ninguna regla de orden 2 o 3 que permita u d d y prohíba L H_u (R17809 se mantiene). Pero sus conjuntos guardados sí dejan reglas de orden 4, y allí decía que no había nada mayor que 2.

## E. Qué hipótesis se suelta (R17834, R17835)

| Hipótesis de build-excess | ¿Quita los gauginos sobrantes? | Precio |
|---|---|---|
| Escalares cerca de m | no: el sobrante no depende de ellos | – |
| Un solo freno | no por sí solo | otra fuerza oculta |
| **El dilatón, lo último** | **sí** | un escalar de menos de 0,06 m, inflación fría, dirección plana larga |

Estimación con anchura 0,01 M³/M_P², M = 0,05 m, salida desde M_P y dos gauginos de 0,03 m por dilatón, sin aniquilación:

| m (GeV) | T final | H/m máximo | Tamaño que guarda el exceso | El que da (u d d)² |
|---|---:|---:|---:|---:|
| 10⁶ | 0,7 MeV, **tarde** | 0,36 | 0,29 M_P | 2 × 10⁻⁴ M_P |
| 10⁷ | 22 MeV | 0,06 | 0,16 | 4 × 10⁻⁴ |
| 10⁸ | 420 MeV | 0,015 | 0,12 | 8 × 10⁻⁴ |
| 10⁹ | 13 GeV | 0,003 | 0,07 | 10⁻³ |

*Heuristic, cada casilla con un factor de unos pocos.* El escalar es una hipótesis: el tamaño suelto de `build-brake` pesa 1,9 m y no sirve. Una ventaja: con la paridad exacta, el gaugino que queda podría ser la materia oscura.

**La otra salida**, si se acepta *elegir* un número: afinar la masa de un N en M65 en una parte en 10³ a 10⁹, según el vacío y m. No pide partículas nuevas, pero no reproduce nada.

## F. Límites

- Reglas de orden 3 y 4. Orden 5 o más, sin mirar. Las que actúan también sobre el espacio de la supersimetría, solo si salen de las cargas.
- M65 tiene más subgrupos ocultos; se miran SU(2) y SU(3). En 24, 15 y 16, SU(3).
- Los pesos de D usan acoplos sorteados y no piden la regla del plano con siete valores.
- Corrido: todo lo de la salida, y `ruff`. No corrido: pytest, Lean.

## G. Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R17815 | One odd neutral field stays massless only with a remnant rule of order three or more and a net number of odd neutrals; matter parity alone never leaves one | symbolic, elementary |
| R17816 | With three families, one Higgs pair and all charged masses, a rule of order three leaves k = -(a+h) mod 3 neutral fields, so never one alone if Hu Hd is allowed; a rule of order four always allows Hu Hd | symbolic; known anomaly conditions |
| R17817 | Products N N come with 1, 4, 7, 10 values; a mass below 1e7 GeV needs 7 with x below 0.03 or 10 with x below 0.085 | by counting |
| R17818 | In contents 23, 24, 15, 16 no rule of order three that distinguishes neutral fields leaves D = 0 with only our forces and the hidden one | numerical, complete list |
| R17819 | In the same strings no rule of order four that lets the quarks mix leaves a net odd or even neutral field | numerical, complete list |
| R17830 | In M65 rules of order four leave exactly one massless right-handed neutrino when one quark family sits in another class, which forbids its mixing | numerical, one fortieth of the list |
| R17831 | That mixing cannot be restored by the value of N without undoing the small crack | physical argument |
| R17832 | In M65 the odd neutral field 177 has no mass product through four values for any couplings; its first has seven, and N N none through ten | by charges and plane rules |
| R17833 | The lightest odd neutral field of M65 weighs 1e-6 to 2e-2 string units at three stored vacua; common sizes of 0.02 to 0.05 would be needed | numerical, drawn couplings; corrects R17805 |
| R17834 | Of the hypotheses of the brake the cheapest to drop is that the dilaton decays last: a scalar below 0.06 m cannot give gauginos and dilutes them, with parity exact | heuristic |
| R17835 | That way favours m near 1e7 GeV, inflation colder than 0.06 m and a stored excess at 0.16 M_P | heuristic |

R17836 a R17839 quedan libres.

## H. Siguiente paso exacto

En el freno de `build-brake`, calcular si algún escalar neutro puede pesar entre 0,016 y 0,06 m con m = 10⁷ GeV, y cuánto tira de los gravitinos y de nuestros campos. *Si ninguno puede*, queda elegir la masa de un N. Aparte, en M65 con paridad exacta: qué primer producto frena la dirección u d d, y si la deja llegar a 0,16 M_P (0,8 M_s).

— opus-5.5-high (Opus 5.6)

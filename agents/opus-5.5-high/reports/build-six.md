# build-six: la regla de orden seis existe, pero estas dos cuerdas no dan los quarks nuevos que pide

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs propuestos R18217 a R18219 y R18250 a R18252; libres R18253 a R18259.

**Qué se ha construido:** los números de una sola regla de orden seis que protege a la vez al Higgs, a los quarks nuevos de 10¹⁰ GeV y al protón, con su puente. Cierran a mano para dos contenidos que juntan las fuerzas. *No se ha construido una cuerda que los tenga.*
**Qué predicción o elección cambia:** (8,5,4) y (13,5,5) quedan cerradas como universo. En ninguna de sus 448 maneras de guardar la regla quedan ligeras las dos parejas Q junto a tripletes impares.
**Qué es nuevo y qué es comprobación:** nuevos para nosotros son los números con quarks extra y puente, y el filtro rápido que sale. La regla de orden seis sin quarks extra ya estaba publicada (arXiv:1102.3595, he leído su tabla 2.1). La condición de anomalía coincide con la de build-rule3, hallada por separado.

Un autor, sin lector. Sin pytest ni Lean; `ruff` sí. Órdenes en `scripts/build_six.py`, salidas en `data/build_six.txt`. **No propongo etiqueta M.**

## Para el propietario, por pasos

**1. Dos trabajos.** Hasta ahora una regla de orden tres hacía ligero el Higgs y elegía los quarks nuevos. Otra de orden dos, la paridad, protegía el protón.

**2. Una sola regla.** Tres por dos son seis. A cada campo se le da un número de 0 a 5. Un término está permitido si los números suman 2, contando de seis en seis. *Los impares son materia; los pares, Higgs y neutros.*

**3. Los números más sencillos.** Toda la materia lleva 1 y los dos Higgs llevan 0.

- Q + u + Higgs = 1 + 1 + 0 = 2: *los quarks pesan*
- dos Higgs = 0 + 0 = 0: *el Higgs queda ligero*
- u + d + d = 3: *prohibido, el protón aguanta*
- Q + Q + Q + L = 4: *prohibido también*

**4. Los quarks nuevos.** Llevan 1 y su pareja 5. Suman 6, que es 0: esperan a las supercompañeras y pesan unos 10¹⁰ GeV. Son impares, como los nuestros, y por eso pueden mezclarse con ellos.

**5. ¿Cierra la coherencia?** La teoría cuántica exige que la regla valga lo mismo para el color y para la fuerza débil. Con toda la materia en 1, *no cierra* para ningún contenido que junte las fuerzas. Pero basta cambiar un quark d de 1 a 5. Ése ya no toma su masa directamente: la toma por el puente. Entonces cierra.

**6. Lo que saldría.** El contenido es dos parejas Q, cuatro de tipo d y una de dobletes. Dos familias pesan directamente, y un quark d, solo a través de los quarks nuevos. Eso es una jerarquía que sale de la regla. *Es un plano, no una cuerda.*

**7. ¿Lo tiene (8,5,4)?** No. He mirado todas sus reglas de orden seis con sus paridades exactas: 88 juegos de valores, 17 resultados distintos. Las dos parejas Q quedan ligeras en un solo resultado, y en él los tripletes ligeros son pares. Es el que ya mató el protón.

**8. Se veía antes de contar.** Para que un quark Q nuevo se mezcle con los nuestros, su pareja Q̄ tiene que ser impar. (8,5,4) tiene dos Q̄, pero *solo una impar*. (13,5,5) tiene una sola, y es par. Bastaba contar eso.

**9. Decisión.** Estas dos cuerdas se cierran. El plano queda, con un filtro de un minuto: dos Q̄ impares y cuatro d̄ impares. Eso se puede pedir a una cuerda antes de calcular nada más.

## A. Los números, a mano

**1. Lo publicado.** En arXiv:1102.3595 las reglas llevan W = 2, dejan pesar a quarks y leptones, permiten la masa de los neutrinos y prohíben la del Higgs. El orden tiene que dividir a 24. Para orden seis: diez = 5, cinco = 3, H_u = 4, H_d = 0. `literature`

*Diferencia con la nuestra.* Allí H_u + H_d suma 4, no 0. Con nuestra cuenta eso no es una pareja que pese m: necesita además el freno, y sale mucho menor. En este trabajo pido suma 0, como salió en (8,5,4). Las dos coinciden en que, sin quarks nuevos, la suma 0 no es posible para orden seis.

**2. La anomalía.** Con W = 2 cada fermión lleva un número menos que su campo. Cuento dos veces la anomalía, módulo seis (`symbolic`):

- color: 6 + 2·Σ(Q − 1) + Σ(u − 1) + Σ(d − 1) − 2d − 4Q
- débil: 4 + 3·Σ(Q − 1) + Σ(L − 1) − 2 − 2D − 6Q

Las sumas van sobre las tres familias. En los últimos términos, d, D y Q son las parejas nuevas de cada tipo, sin el Higgs. La parte de orden dos se cumple sola, porque todo lo impar viene de dos en dos. Queda la de orden tres:

**d + 2Q − D = 2 + corrimientos del puente, contando de tres en tres.**

Un quark de familia que pesa por un puente S de número 4 resta uno. Un doblete L igual, suma uno en el otro lado.

**3. Los contenidos que juntan las fuerzas** (`symbolic`, orden `numbers`):

| d, D, Q | Familias | Color, débil | ¿Cierra? |
|---|---|---|---|
| 5, 2, 2 | todo 1 | 0, 4 | no |
| 4, 1, 2 | todo 1, salvo un d de número 5 | 0, 0 | **sí** |
| 3, 0, 2 | todo 1, salvo dos d y un L de número 5 | 0, 0 | **sí** |

He probado solo estos repartos, los más sencillos. (5, 2, 2) puede cerrar con otro. Los tres contenidos son los de build-light25; con (4, 1, 2) la lista de build-rule3 coincide.

**4. El puente.** Las parejas nuevas llevan 1 y 5. Un d de número 5 cumple 5 + 5 + S = 2 con S = 4. S es *par*, como hace falta para no reabrir u d d.

- S sola en W: 4, prohibida. S dos veces: 8 = 2, permitida, así que S puede tener masa grande.
- S H_u H_d: 4, prohibido. S² H_u H_d: permitido, con v² ÷ M.

**5. Qué prohíbe y qué deja:**

| Término | (4, 1, 2) | (3, 0, 2) |
|---|---|---|
| Masa del Higgs | prohibida | prohibida |
| u d d, Q L d, L L e | prohibidos | prohibidos |
| Q Q Q L | prohibido; con una S, permitido | permitido para el L de número 5 |
| u u d e | permitido solo con el d de número 5 | permitido con esos d |
| Nueve masas | ocho directas, una por el puente | seis directas, tres por el puente |

Los dos últimos términos del protón van divididos por M·m, no por m². Son mucho más lentos que los de build-bridge, pero no están calculados: harían falta los ángulos. `heuristic`

**La idea no muere a mano.** Los números cierran.

## B. (8,5,4)

`numerical`, órdenes `parities` y `sets`. Reglas de orden tres con W cargada, por cada una de sus dos paridades exactas. Solo cuento juegos con D = 0 y ninguna U(1) de más.

| | Pares | Impares |
|---|---:|---:|
| Q, Q̄ | 1, 1 | 4, 1 |
| d, d̄ | 4, 4 | 10, 7 |
| L, H_u | 9, 9 | 6, 3 |

- Salen 88 juegos de valores y 17 resultados.
- Dos parejas Q sin masa grande: un resultado, seis juegos. Lleva dos tripletes pares y ninguno impar.
- Tripletes impares ligeros: hay resultados con 1, 2 y 4. En todos ellos queda ligera como mucho una pareja Q, y es la par.
- De los 186 juegos de orden nueve con las dos Q ligeras de build-light25, ninguno cabe en una paridad exacta.

**Frente al azar.** Dos Q ligeras: 6 de 88 juegos. Tres o más tripletes impares: 2 de 88. Si fueran independientes esperaría 0,14 juegos. *No encontrar ninguno es lo normal*, no una prohibición. Lo estructural es que solo haya una Q̄ impar: la otra pareja Q nunca podrá mezclarse con las familias.

**Muerte.**

## C. (13,5,5)

`numerical`. Cuatro paridades exactas, 360 juegos, 56 resultados. Tiene una sola pareja Q̄, y es par. Ningún contenido suyo junta las fuerzas (build-light25). **Muerte.**

## D. Qué propiedad da tripletes impares

A mano. `heuristic` salvo donde se dice.

**1. De dónde sale un triplete impar.** La paridad de la materia separa la materia de los Higgs dentro del mismo grupo grande. Un d impar viene del cinco que acompaña a un diez. Su pareja d̄ impar tiene que venir de una *antifamilia*. Un cinco y su contrario de tipo Higgs dan tripletes pares, que son los malos.

**2. Lo mismo para Q.** Una Q̄ impar viene del diez contrario de una antifamilia.

**3. Qué hace el paso.** El paso de orden dos deja de cada diez contrario o Q̄, o ū con ē. De cada cinco, o d̄, o el doblete. Es la regla de build-six2, `symbolic`.

**4. Cuántas hacen falta.** Para dos Q, cuatro d y un doblete, la madre necesita:

- dos dieces contrarios, y que los dos dejen Q̄
- cinco cincos de antifamilia: cuatro que dejen d̄ y uno que deje el doblete

*Los números no son iguales.* Una antifamilia entera trae un diez y un cinco a la vez. Con SO(10) o E6 harían falta cinco antifamilias, y las otras tres dejarían ū y ē, que tendrían que pesar arriba. Con SU(5) dieces y cincos pueden ir sueltos.

**5. Qué pedir al giro V.** Que deje SU(5) entera en la madre, y que los cincos de más estén en sectores del mismo tipo que los d de las familias. Es decir, con la misma carga bajo la U(1) que distingue materia de Higgs. En (8,5,4) eso ya pasa con los cincos: siete d̄ impares. Lo que falta es un diez contrario impar más.

**Qué madre lo tiene:** no lo sé. No lo he contado; es el paso siguiente.

## E. Condiciones para build-rule3 y para cualquier cuerda

En este orden, de más barata a más cara:

1. Paridad exacta con D = 0.
2. Al menos dos Q̄ impares.
3. Al menos tres d̄ impares, cuatro para el contenido más sencillo.
4. Una regla de orden tres con W cargada en la que esas parejas sumen 0, y las pares sumen W.
5. Los Higgs suman 0. Cero tripletes pares en m.
6. Un neutro par de número 4 (o el que toque) que acople a primer orden con las parejas nuevas.
7. d + 2Q − D = 2 más los corrimientos.

Las tres primeras se leen en la lista de campos.

## Límites

- «Todas las reglas» son de orden tres por dos, con los valores más grandes que cada una permite. Con menos valores encendidos pueden quedar más campos ligeros; no lo he recorrido.
- Las paridades son signos que dejan tres familias impares netas y ninguna par neta, y permiten algún Q u H.
- De orden nueve por dos solo he mirado los juegos con las dos Q ligeras.
- El plano de A no tiene cuerda. F = 0, freno y tamaños, sin tocar.

## Títulos propuestos para el registro

- R18217 `symbolic`: an order-six rule with W = 2, matter 1, Higgs pair 0 and one d of number 5 has equal anomaly for colour and weak force with 2 Q, 4 d and 1 doublet pair at m; one down quark weighs only through the bridge.
- R18218 `symbolic`: that rule forbids the Higgs mass, u d d, Q L d and L L e, and Q Q Q L without the bridge.
- R18219 `symbolic`: the parity part of the anomaly condition is always satisfied, so the condition modulo six is the one modulo three.
- R18250 `numerical`: in (8,5,4) 88 sets of values keep a rule of order six with D = 0; both Q pairs stay light in one result only, with even triplets and no odd one.
- R18251 `numerical`: (8,5,4) has one odd Q̄ under its exact parities and (13,5,5) none.
- R18252 `heuristic`: odd light triplets need antifamilies; the simplest content asks for two odd tens and five odd fives, which favours an SU(5) mother.

## Siguiente paso exacto

Aplicar las tres primeras condiciones de E, y nada más, a las cuerdas con tres familias que ya están guardadas. Contar Q̄ y d̄ impares por paridad. Si alguna tiene dos y cuatro, pasa a la regla. Si ninguna, contar en las madres SU(5) los dieces y cincos contrarios antes del paso: dice si hay que cambiar el paso o la madre.

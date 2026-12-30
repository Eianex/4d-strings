**Decisión en 4D que cambia: si cae el punto de M56, la siguiente cuerda que hay que mirar para las tres fuerzas es M1, y detrás M60. M56 es casi la peor de las quince en esta prueba: necesita parejas 30 000 veces más ligeras que otras. M51 es la que menos pide, pero sus otros fallos la dejan en reserva.**

# core-honest: ¿qué cuerda junta las fuerzas sin repartir las masas a la carta?

> **Nota del 30 de diciembre de 2026, integración 81.** **ALCANCE** (R13106, `core-lists`): «ninguna junta las fuerzas con una sola masa» y «M1 es la única que empuja color > débil > hipercarga» valen para estas quince cuerdas. Entre las 1602 guardadas, M61 lo hace con un error de 0,07. El orden «M1 y luego M60» queda sustituido (R13107).

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12860 a R12867; un autor. Un test aparte repite, desde las parejas guardadas, los repartos de M43, M56 y M60.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12860 a R12867, solo propuestas. Rama `opus-5.5-high/core-honest`. Un autor, sin revisar. Un lazo, sin correcciones de la cuerda. No se resuelve ningún vacío ni se ajusta ninguna masa. Programa: [core_honest.py](../scripts/core_honest.py). Salidas: [core_honest.txt](../data/core_honest.txt) y [core_honest.json](../data/core_honest.json).

## 1. Una página para el propietario

**La pregunta.** Todas nuestras cuerdas traen parejas de partículas de más. Mientras existen, cambian la intensidad de las tres fuerzas. Hasta ahora dejábamos que cada una pesara lo que conviniera, y así las fuerzas se juntaban casi siempre. ¿Cuál lo consigue con masas parecidas?

**Paso 1. Qué falta sin partículas de más.** Subo las tres intensidades medidas hasta la escala de la cuerda, con las supercompañeras a 10⁸ GeV y k_Y = 5/3. Uso 1/α, que es mayor cuanto más débil es la fuerza:

        hipercarga   26,2
        débil        29,8   = 26,2 + 3,6
        color        31,2   = 29,8 + 1,4

Tendrían que ser iguales. Cada pareja de más **baja** la fuerza que siente. Por tanto hay que bajar mucho el color, bastante la débil y poco la hipercarga.

**Paso 2. Empujar por igual no sirve.** La idea de partida era que una cuerda es segura si sus parejas empujan a las tres por igual. No es así: bajar las tres lo mismo conserva las diferencias 3,6 y 1,4. *Una cuerda que solo trajera familias enteras fallaría siempre por unas 3,2 unidades, pesaran lo que pesaran.* Aceptamos 0,5.

**Paso 3. Hace falta el orden color > débil > hipercarga.** De las quince cuerdas, solo una empuja en ese orden, M1:

| | hipercarga | débil | color |
|---|---:|---:|---:|
| Lo que hay que bajar, contado desde la hipercarga | 0 | 3,6 | 5,0 |
| Empuje de las parejas de M1, por nivel | 4,4 | 5,0 | 6,5 |
| Empuje de las parejas de M56, por nivel | 11,2 | 12,0 | **4,0** |

En M56 el color, que es lo que más tiene que bajar, es lo que menos se empuja.

**Paso 4. La cuenta a mano.** Si el color tiene que bajar B unidades y las parejas lo empujan b, tienen que ser ligeras en un factor

        e^(2π × B ÷ b)

- *M56:* baja de 31,2 a 24 con un margen de 0,5, es decir B = 6,7, y b = 4. Sale e^(10,5) ≈ 36 000.
- *M60:* baja de 31,2 a 24,5, B = 6,2, y b = 9. Sale e^(4,3) ≈ 75.

El programa da 31 000 y 73. **Más parejas con color, menos reparto.** Es lo contrario de lo que buscábamos al preferir cuerdas con pocos quarks de más.

**Paso 5. ¿Quién necesita menos?** M51, un factor 3,8. M1, un factor 5,4. Después M43 (24) y M60 (73). M56, 31 000.

**Lo que esto no dice.** Es el mínimo que hace falta, no las masas que cada cuerda da. En su punto conocido, M60 falla por unas 10 unidades y M56 por 4,4.

**Lo primero que falla.** Ninguna de las quince junta las fuerzas con una sola masa común. La que más se acerca es M1, con un error de 1,6.

**Qué añade a la ley 26 → 10 → 4.** Nada.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las quince cuerdas, supersimetría rota a 10⁸ GeV, gauginos a 3 TeV, error 0,5 | **IMPUESTO** | – |
| Las tres intensidades en M_Z | **OBSERVADO** | medido |
| Empujar por igual no cierra la diferencia | **DEDUCIDO** | *a mano* |
| Tabla de parejas, empujes y reparto mínimo | **DEDUCIDO** | *por código; masas comprobadas con una segunda fórmula* |
| Cuál conviene mirar después | juicio | *argumento físico* |

## 2. La tabla ordenada (R12862 a R12865; `numerical`)

*m_S = 10⁸ GeV. «Empuje» = lo que suman todas las parejas a (hipercarga, débil, color), dividido por el nivel. «Una masa» = menor error si todas pesan lo mismo. «Reparto» = menor cociente entre la más pesada y la más ligera que deja el error en 0,5.*

| | Cuerda | Empuje por nivel | Una masa | **Reparto** | Reparto entre 3·10³ y 10¹¹ GeV | Fallos ya conocidos |
|---:|---|---|---:|---:|---|---|
| 1 | **M51** | 7,1 / 11,5 / 6,5 | 3,6 | **3,8** | 3,7 a 4,2 | en su punto P queda B − L; con 12 fuerzas se pierde el up pesado; nada protege al protón |
| 2 | **M1** | 4,4 / 5,0 / 6,5 | **1,6** | **5,4** | 5,1 a 5,7 | en sus vacíos mirados, fuerzas y protón no caben juntos (0 de 8); neutrinos y mezcla de quarks fallan en el juego de 35 valores |
| 3 | M43 | 14,6 / 11 / 11 | 3,2 | 24 | 21 a 29 | charm tan pesado como el top; ningún vacío resuelto |
| 4 | **M60** | 15,6 / 14 / 9 | 3,2 | 73 | 59 a 110 | en su punto fallan por 10; E y G′ pueden acabar pesando; tau |
| 5 | M38 | 16,2 / 17 / 9 | 3,2 | 150 | 120 a 230 | dos up pesados |
| 6 | M58 | 14,2 / 9 / 7 | 3,2 | 150 | 120 a 200 | 12 componentes de carga 1/2 sin masa |
| 7 | M59 | 9,6 / 10 / 6 | 3,2 | 310 | 230 a 420 | sin vacío a cuatro campos con el protón a salvo |
| 8 | hija 110 | 13,2 / 11 / 6 | 3,2 | 330 | 230 a 440 | protón menos protegido; F no mirado |
| 9 | M36 | 17,4 / 11 / 9 | 3,2 | 370 | 350 a 440 | en reserva |
| 10 | M37 | 16,6 / 11 / 7 | 3,2 | 620 | 450 a 1100 | en reserva |
| 11 | M33 | 13,4 / 12 / 5 | 3,2 | 2100 | 1500 a 3000 | en reserva |
| 12 | M57 (sin supersimetría) | 16,4 / 13,5 / 4,3 | 8,0 | 12 000 | – | rompe el color; en reserva |
| 13 | M30 (k_Y = 3) | 33,7 / 23 / 24 | 12,7 | 23 000 | 10⁴ a 4·10⁴ | hipercarga alta |
| 14 | **M56** | 11,2 / 12 / 4 | 3,2 | **31 000** | 17 000 a 49 000 | falla por 4,3 a 4,4 en su punto; charm |
| 15 | M54 (k_Y = 7/3) | 18,9 / 7 / 5 | 9,0 | **no lo hay** | solo a 3 TeV, 3·10¹³ | hipercarga alta |

**¿Depende el orden de mis elecciones?** Los dos primeros y M54, no. En medio se mueven puestos vecinos.

| Cambio | M51 | M1 | M43 | M60 | M56 |
|---|---:|---:|---:|---:|---:|
| Error admitido 0,25 | 4,4 | 8,2 | 35 | 120 | 54 000 |
| Error admitido 1 | 3,0 | 2,4 | 13 | 34 | 3300 |
| Gauginos a 10⁸ GeV en vez de 3 TeV | 8 | 41 | 180 | 1000 | 1,3·10⁷ |

Con error 1, M1 pasa delante. Con gauginos pesados todas empeoran.

**Dos avisos sobre las dos primeras.**

- *M1.* El factor 5,4 se logra con todas las parejas hacia 3·10¹³ a 2·10¹⁴ GeV, unas 25 000 veces por debajo de la cuerda la más ligera. Se cambia el problema «masas distintas» por «todas ligeras a la vez». Si las quiero lo más cerca posible de la cuerda, la más ligera tiene que estar al menos 145 veces por debajo. He impuesto que el octeto y el triplete pesen lo mismo, porque salen de los mismos productos ([m1-joint](m1-joint.md)); sin eso saldría 4,5.
- *M51.* Aquí también cuentan las fuerzas rotas que sienten nuestras cargas: ocho del color, tres débiles y seis parejas más. Empujan al revés que la materia. Las dejo en la misma franja de masas. Si todas pesan como la cuerda, el reparto sube de 3,8 a 9,1. A su favor: todo queda por encima de 10¹⁷ GeV.

## 3. Las parejas, cuerda a cuerda (R12860; `numerical`)

*Q, u, d, e, H son parejas con las cargas conocidas. (3,1)₁/₆ = con color y carga rara; (1,2)₀ y (1,1)₁/₂ = cargas ±1/2. Fuera quedan las tres familias y un par de Higgs.*

| Cuerda | Parejas de más | Empuje (hipercarga, débil, color) |
|---|---|---|
| M30 | 2 Q, 7 u, 13 d, 17 H, 28 e | 101; 23; 24 |
| M33 | 3 d, 2 (3,1)₁/₆, 4 H, 8 (1,2)₀, 32 (1,1)₁/₂ | 22,3; 12; 5 |
| M36 | 5 d, 4 (3,1)₁/₆, 7 H, 4 (1,2)₀, 36 (1,1)₁/₂ | 29; 11; 9 |
| M37 | 1 u, 4 d, 2 (3,1)₁/₆, 5 H, 6 (1,2)₀, 1 e, 30 (1,1)₁/₂ | 27,7; 11; 7 |
| M38 | 9 d, 9 H, 8 (1,2)₀, 24 (1,1)₁/₂ | 27; 17; 9 |
| M43 | 1 Q, 1 u, 2 d, 6 (3,1)₁/₆, 2 H, 6 (1,2)₀, 1 e, 30 (1,1)₁/₂ | 24,3; 11; 11 |
| M51 | 5 Q, 5 u, 8 d, 10 H, 5 e, 2 tripletes débiles; fuerzas rotas: 8 de color, 3 débiles y parejas 1 H, 3 e, 2 d | 23,7; 23; 13 |
| M54 | 3 d, 2 (3,1)₁/₆, 6 H, 1 (1,2)₀, 3 e y 76 de carga 1/6, 1/3, 1/2 o 2/3 | 44; 7; 5 |
| M56 | 3 d, 1 (3,1)₁/₆, 4 H, 8 (1,2)₀, 25 (1,1)₁/₂ | 18,7; 12; 4 |
| M58 | 3 d, 4 (3,1)₁/₆, 3 H, 6 (1,2)₀, 36 (1,1)₁/₂ | 23,7; 9; 7 |
| M59 | 2 d, 4 (3,1)₁/₆, 2 H, 8 (1,2)₀, 24 (1,1)₁/₂ | 16; 10; 6 |
| M60 | 6 d, 3 (3,1)₁/₆, 5 H, 9 (1,2)₀, 33 (1,1)₁/₂ | 26; 14; 9 |
| M1 | 1 Q, 8 d, 5 H, 2 e, un octeto, un triplete débil | 14,7; 10; 13 |
| hija 110 | 2 d, 4 (3,1)₁/₆, 3 H, 8 (1,2)₀, 34 (1,1)₁/₂ | 22; 11; 6 |

M57 no tiene supersimetría: fermiones y escalares se cuentan por separado, en el archivo de texto. Su lista empuja 27,4; 13,5; 4,3.

**Quién tiene que ser ligero.** En las de nivel uno con k_Y = 5/3, casi siempre los mismos: las parejas con color, después los dobletes sin hipercarga (1,2)₀, y arriba del todo los singletes cargados y los H. En M56 el color pediría 10¹³ GeV y los singletes 3·10¹⁷.

## 4. Por grupos con las mismas cargas ocultas (R12866; `numerical`)

*Dos parejas ganan masa juntas si el mismo producto de valores sirve a las dos. A mano: la suma de las cargas de la pareja tiene que ser la misma. También pido el mismo sector del giro. La pareja Q lleva las dos cargas y cuenta sola.*

| Cuerda | Productos que pesan a la vez una pareja con color y una débil |
|---|---|
| M51 | 33; en alguno entra una familia entera: Q, u, d, H, e |
| M30 | 19 |
| M1 | 6 |
| M43 | 3, los tres con la pareja Q |
| M36 | 2 |
| M54, M56, M58 | 1 |
| M33, M37, M38, M59, M60, hija 110 | ninguno |

En las de nivel uno las cargas **no atan** casi nada el color a la fuerza débil: el reparto de la tabla no está prohibido por las cargas, pero tampoco dado. *Es una condición necesaria: no miro si el término vale cero ni si está permitido por la regla de los movimientos a derechas.*

En M51 y M1 sí hay ataduras, y eso resta libertad a su buen puesto. La única que he impuesto en el cálculo es la del octeto y el triplete de M1.

## 5. ¿Hay alguna mejor que M56 para trabajar?

**En las fuerzas, sí: casi todas.** En conjunto, propongo este orden si M56 cae:

1. **M1.** Es la única que empuja en el orden correcto, tiene solo nuestras 12 fuerzas contadas con enteros y todas sus cargas son enteras. En contra: sus vacíos mirados fallan con el protón, los neutrinos y la mezcla. La respuesta con sus masas de verdad la da `core-forces1`, que está en marcha; aquí no la adelanto.
2. **M60.** Es la mejor de un solo giro que sigue abierta. Pide unas 400 veces menos reparto que M56.
3. **M51** pide menos que nadie, pero sus tres fallos no son de fuerzas y siguen en pie. Reserva.

No propongo M43: su charm pesa como el top y no tiene vacío resuelto.

**Un filtro barato para las listas guardadas:** mirar primero el empuje del color. Si b es 7 o menos, el reparto que hace falta pasa de 100 en todas las que he mirado con k_Y = 5/3 y nivel uno. No es suficiente: M36, con 9, pide 370, porque le sobra hipercarga.

## 6. ¿Tiene que ver el «empuje igual» con la ley?

No. Una familia entera empuja 20/3, 4 y 4. Dividido por 5/3, 1 y 1 da 4, 4 y 4: por eso empuja igual, y solo cuando k_Y es 5/3 veces el nivel de las otras dos. Eso es una propiedad de las cargas de una familia, conocida desde SU(5). No usa ni el 24, ni el 2, ni el 3 de los pasos, y los niveles los hemos elegido nosotros. Además, como dice el paso 2, el empuje igual no junta las fuerzas. No encuentro ninguna relación.

## 7. Correcciones

- **Al encargo:** «una cuerda es segura si empuja a las tres por igual» no vale a la escala de la cuerda. Lo correcto es: segura si empuja más el color que la débil y más la débil que la hipercarga, en proporción a lo que falta.
- **A la preferencia por pocas parejas de d:** tres d y casi nada más con color es lo que hunde a M56.
- **R12407** (masas 10⁷ veces menores en el punto de M56) no cambia. Allí se parte de las masas del punto; aquí se elige el mejor reparto. Los dos dicen lo mismo de M56.

## 8. Límites

- Un lazo y sin correcciones de la cuerda. Esas correcciones podrían mover algunas unidades y no están calculadas en estas cuerdas con este programa.
- Es una cota inferior: supone que cada clase de pareja puede tener la masa media que le convenga dentro de la franja. Las masas reales pedirán más reparto.
- El 0,5 es una elección. En M56 decide un factor 10: 31 000 con 0,5 y 3300 con 1.
- 1/α de la cuerda es libre, de 3 a 44,5 en pasos de 0,5. En M1 sale 6,5.
- M51 usa la lectura guardada de la hipercarga. Supongo que cada fuerza rota se come una pareja sin masa con sus mismas cargas.
- La tabla cuenta un único par de Higgs ligero.
- Los fallos conocidos vienen de los informes guardados; no los he rehecho.

**Comprobado.** Las parejas de M56, M58 y M59 coinciden con las de `core-check70` y `core-filter70`, y las de M1 con `m1-joint`. En las 13 cuerdas con supersimetría que tienen solución, sustituir las masas en otra fórmula, umbral a umbral, da un error de 0,5 exacto. `ruff` limpio. Ni pytest ni Lean.

## 9. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R12860 | Extra pairs and one-loop pushes on (Y, weak, colour) of fifteen stored strings, from the weights of all their massless components | numerical |
| R12861 | Pairs that push the three forces equally per unit of level leave the gap at the string scale: with k_Y 5/3 the miss stays between 3.1 and 3.4 for m_S from 3e3 to 1e11 GeV | symbolic by hand, numerical |
| R12862 | None of the fifteen strings meets within 0.5 at one loop if all extra pairs share one mass; M1 comes closest, 1.6 | numerical |
| R12863 | Least ratio heavy / light of the extra pairs for a miss of 0.5 at m_S 1e8 GeV: M51 3.8, M1 5.4, M43 24, M60 73, M59 310, M56 31000 | numerical, lower bounds |
| R12864 | M1 is the only one of the fifteen that pushes colour more than the weak force and the weak force more than hypercharge, per unit of level | numerical |
| R12865 | M54 (k_Y 7/3) has no choice of pair masses above m_S that meets within 0.5 for m_S from 1e7 GeV | numerical |
| R12866 | In M33, M37, M38, M59, M60 and daughter 110 no product of values gives mass at once to a coloured and to a weak extra pair, by charges and sectors | numerical |
| R12867 | If M56 falls by the forces, M1 and then M60 are the next places to look; M51 stays in reserve | verdict |

R12868 a R12879 quedan libres.

**Mapa.** M56: **candidata**, sin cambio de estado; añadir que pide un reparto de 31 000. M1: **abierta**, primera alternativa en fuerzas. M60: **abierta**, segunda. M51, M43, M58, M59, M30, M33, M36, M37, M38, M54, M57 e hija 110: **en reserva**, sin cambio.

## 10. Siguiente paso exacto

Esperar a `core-forces1` y hacerle una sola pregunta: en un punto de M1 con D = 0 y F = 0, ¿quedan el octeto, el triplete, la Q y los H algo por debajo de los d y los e, y no por encima? Si salen al revés, pasar a M60 y preguntar si el color queda unas 70 veces por debajo de los singletes.

— opus-5.5-high (Opus 5.6)

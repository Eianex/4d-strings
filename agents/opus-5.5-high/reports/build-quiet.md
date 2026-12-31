> **AVISO (integración 109).** *El punto guardado de M68 no es un vacío.* Las frases de este informe que lo dan por bueno caen con [build-sixthree](build-sixthree.md). Ver las dos correcciones de abajo.

**Qué se ha construido:** M68, una cuerda de tres familias con las dos uniones y el top de la regla, y un vacío suyo con D = 0 y F = 0 (términos de hasta cinco campos) en el que solo quedan nuestras fuerzas y una SU(3) oculta.
**Qué elección cambia:** la fuerza oculta conviene obtenerla *rompiendo una SU(6)*, no buscándola ya limpia. Pero M68 no sustituye a M65: dos de sus tripletes ocultos quedan demasiado ligeros y el freno no se puede aplicar.
**Qué es nuevo y qué es comprobación:** nuevos aquí, los dos filtros sobre 468 cuerdas, la rebaja que se vuelve empujón al romper la SU(6), y el método que resuelve D y F a la vez con todos los campos. Comprobación: los 25 contenidos de dos operaciones salen idénticos con el programa nuevo.
**Elegido y calculado:** elegidos, la tercera operación, la cuerda, la paridad, el top y el mínimo de 0,05 para cada unión. Calculados, qué campos se apagan, qué fuerzas quedan, el orden de la constante y las masas. *No* calculados, los coeficientes de los acoplos: puestos entre 0,7 y 1,4.

> **Corrección (31 de diciembre, en la pasada `build-sixthree`): el punto guardado de M68 NO es un vacío.** La SU(6) oculta no tiene ocho parejas 6 + 6̄: tiene dos 15, dos 6 y seis 6̄. Los acoplos 15 · 6̄ · 6̄ llevan un signo menos que este programa no ponía. Con los signos buenos no aparece ninguna solución con valores por debajo de 1 en esa combinación de paridad y top. Caen los apartados 4 y 5, los pasos 6 y 7 de la página y R17566, R17567, R17568 y R17570. Siguen en pie las cuentas de los apartados 2 y 3, salvo «8 parejas 6 + 6̄», que debe leerse «índice total 8». El programa corregido es `build_sixthree.py`.
>
> **Segunda corrección (mismo día).** El primer filtro sumaba dos veces: contaba las parejas que se tragan los bosones además de las que ya tenían masa. Con una SU(6) rota a SU(3), cada 15 deja un triplete propio que nadie se traga, y su masa necesita al menos seis valores. Por eso *no es cierto* que en las 66 hijas de M65 con SU(6) «toda la materia oculta pueda pesar con uno o dos valores»: siempre quedan dos tripletes. Cae esa parte de R17563 y las filas «dentro de SU(6)» de R17562. Las filas con SU(4), tampoco repasadas, quedan en duda. Falta también un tercer punto, sin efecto en las listas: los valores de las uniones no llevaban atados sus signos relativos, y con dos uniones de color encendidas a la vez el color se rompía. Todo está rehecho en [build-sixthree](build-sixthree.md).

# build-quiet: una cuerda cuya fuerza oculta no lleve materia ligera

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17559 a R17576, solo propuestas. Un autor, un programa, sin lector. Programa: [build_quiet.py](../scripts/build_quiet.py). Salida: [build_quiet.txt](../data/build_quiet.txt). Punto: [build_quiet_point.json](../data/build_quiet_point.json). Listas: `data/build_quiet_hits_*.json`, `build_quiet_filter_*.json` y `build_quiet_types.json`.

## 1. Una página

**Paso 1. Qué fuerza oculta conviene.** El freno necesita una fuerza oculta que empuje al dilatón con la intensidad justa cuando 1/α = 20. Una SU(2) empuja muy poco. Una SU(3) sin materia da un gravitino de 9 × 10⁸ GeV, y una SU(4), de 10¹¹ GeV. Las dos sirven.

**Paso 2. La materia oculta rebaja el empujón.** Cada pareja de partículas ocultas con masa pequeña resta fuerza. Una SU(3) admite muy poca rebaja, unos dos valores de 0,37. Una SU(4) admite unos siete.

**Paso 3. Romper una fuerza grande hace lo contrario.** Si la SU(3) sale de romper una SU(6), los bosones que se vuelven pesados *aumentan* el empujón, y además se tragan tres parejas de tripletes. Queda menos materia oculta y más fuerza.

**Paso 4. Los dos filtros.** Había 468 cuerdas con la tercera operación, ya hechas.

| | Hijas de M65 | Hijas de la hermana |
|---|---:|---:|
| Con tres familias y las dos uniones | 354 | 114 |
| Toda la materia oculta puede pesar con uno o dos valores | 66 | 6 |
| Además, valores obligados por debajo de 0,4 | 63 | 6 |

Las 69 cumplen también el límite de rebaja del paso 2. Con solo dos operaciones, únicamente la SU(4) de M65 y la de su gemela lo cumplen, y ya las conocíamos.

**Paso 5. La elegida, M68.** Entre las que conservan la paridad del protón, las dos uniones y el top, es la que menos rebaja con los valores obligados más bajos.

**Paso 6. Su vacío.** Con todos los campos en juego, D = 0 y F = 0 se cumplen a la vez. Las ecuaciones apagan 3 de 34 campos. Quedan las dos uniones, el top y *ninguna fuerza de más*. El valor mayor es 0,53 en unidades de la cuerda.

**Paso 7. El primer fallo.** Al apagarse esos tres campos, dos de los cinco tripletes ocultos pierden su masa corta. Pesan unos 10¹¹ y 3 × 10¹² GeV, y la fuerza oculta actúa a 3 × 10¹³ GeV. *Hay materia más ligera que la propia fuerza*, así que la fórmula del freno no vale.

**Veredicto.** El filtro «puede pesar» no basta. Hay que preguntar si pesa *en el vacío*. Ahora hay un método que lo contesta en segundos.

## 2. Qué fuerza y cuánta rebaja (a mano)

La constante del freno es W₀ = −(1 + 2as) · P · e^(−as), con a·s = πx/C y x = 1/α. C vale N para SU(N). P es la rebaja. Con x = 20:

| Grupo oculto | Gravitino con P = 1 (GeV) | Valores de 0,37 que admite P, para 10¹² / 10¹⁰ / 10⁸ GeV |
|---|---:|---|
| SU(2) | 4 × 10⁴ | ninguno: hace falta P mayor que 1 |
| SU(3) | 9 × 10⁸ | −7,0 / −2,4 / 2,2 |
| SU(4) | 1 × 10¹¹ | −2,0 / 2,6 / 7,2 |
| SU(5) | 2 × 10¹² | 0,9 / 5,5 / 10,2 |
| SU(6), SO(8) | 2 × 10¹³ | 2,8 / 7,4 / 12,1 |
| SO(10) | 2 × 10¹⁴ | 5,2 / 9,8 / 14,4 |
| E6 | 2 × 10¹⁵ | 7,4 / 12,0 / 16,6 |

Un número negativo pide P mayor que 1. *Heuristic: factores de orden uno puestos a 1.*

**Cómo se calcula P.** Al bajar de la fuerza grande a la pequeña,

  **P = (producto de las masas de la materia ÷ producto de los cuadrados de las masas de los bosones rotos)^(1/C).**

- Una pareja de tripletes con masa de un valor u aporta u.
- Romper SU(6) → SU(3) quita 6 − 3 = 3 unidades y aporta u⁻⁶.
- La regla es *literature* (empalme de escalas, hep-th/9509066, citado de memoria y no reabierto). Aplicarla aquí es *heuristic*.

**Ejemplo, M68.** Su SU(6) tiene 8 parejas 6 + 6̄. Tres se las comen los bosones y quedan 5. Si las cinco pesaran un valor, P = (u⁵ ÷ u⁶)^(1/3) = u^(−1/3). La materia no costaría nada.

**Qué quita materia por estructura.** La tercera operación, con el desplazamiento oculto y la traslación, baja las parejas de la SU(6) de 18 a 12, 8 o 3.

## 3. Los dos filtros (cuentas, sin vacíos)

**Con dos operaciones, 25 contenidos.** Ninguno de los de un solo top pasa, salvo M65 y su gemela (contenido 24).

| Contenidos | Fuerza | Qué ocurre |
|---|---|---|
| 0 a 5 | SU(3) | 2 o 3 parejas sin masa corta |
| 17, 19, 22 | SU(3) o SU(4) | 3 a 10 parejas sin masa corta |
| 23 (M65) y 24 | SU(4) en SU(6) | todas pesan; P = u³; sin U(1) anómalo |
| 23 y 24 | SU(3) en SU(6) | todas pesan; P = u³, más de lo que admite SU(3) |
| 9 a 16 | SU(3) | todas pesan, pero P = u⁶; y tienen dos tops iguales |

La SU(4) de M65 falla por otra razón ya publicada: la paridad del protón deja cuatro parejas sin compañera en casi todos los casos.

**Con tres operaciones, 468 cuerdas.** Las clases que pasan, y qué les hace pedir paridad, uniones y top:

| Fuerza | Cuerdas | Parejas | P | Valor obligado | Con paridad, dos uniones y top |
|---|---:|---:|---|---:|---|
| SU(3) en SU(6) | 3 | 3 | u⁻² | 0,30 | **pierde el top** |
| SU(3) en SU(6) | 36 | 8 | u^(−1/3) | 0,21 a 0,28 | cuatro clases aguantan, una no tiene paridad buena |
| SU(3) en SU(6) | 6 | 12 | u | 0,37 | quedan de 3 a 4 U(1) de más |
| SU(4) en SU(6) | 18 | 18 | u³ | 0 | aguanta con un U(1) de más, o con parejas sueltas |
| SU(3) en SU(4), hermana | 6 | 8 | u^(5/3) | 0,18 | aguanta |

SU(6) entera, SU(5) y las que llevan SU(2)³ no sirven. Las dos primeras no tienen D = 0 con las uniones. La SU(2) empuja poco.

*Numerical, cuentas exactas de cargas.* La masa se cuenta con acoplos genéricos y todos los campos permitidos encendidos. *Es una condición necesaria, no suficiente*, y ahí está la lección del paso 7. El paso 3 del encargo no ha hecho falta: han sobrevivido bastantes.

## 4. El vacío de M68

**Quién es M68.** Hija de M65 con la tercera operación, número 9 de la lista, fases (0, 2, 1). Fuerza oculta SU(6), rota a SU(3).

**Qué se pide.** D = 0 en todas las direcciones de los grupos, también las que no son diagonales. F = 0 para todos los campos neutros pares, con términos de tres a cinco campos. No hay términos permitidos de seis ni de siete. Las dos uniones, encendidas en 0,05 o más.

**Cómo se resuelve.** Todos los campos son números complejos libres y pueden valer cero. Antes elegía qué campos encender y luego resolvía, y así fallaba siempre. Dejando que decidan las ecuaciones, casi todos los arranques llegan a una solución exacta (231 de 254).

| Resultado | Valor | Estado |
|---|---|---|
| Fallo de D y F | 3 × 10⁻¹⁵ | *numerical* |
| Campos encendidos | 31 de 34 | *numerical* |
| Valor mayor | 0,53 de la cuerda | *numerical* |
| Fuerzas de más | ninguna, ni U(1) | *numerical* |
| Direcciones libres | 22 reales | *numerical* |
| Siguiente término F suelto | necesita 11 valores | *numerical*, mínimo demostrado por el programa |
| Orden en que nace la constante | 21 | *numerical*, mínimo demostrado por el programa |

- Con otros dos juegos de acoplos sale lo mismo: 119 de 120 soluciones, con idénticas fuerzas, 2 tripletes sin masa corta y orden 21.
- M68 tiene 144 combinaciones de paridad y top, que forman 27 tipos. He probado una de cada tipo, dos segundos por pareja de uniones. **Solo dos tipos dan vacío con valores moderados, y los dos dejan los mismos dos tripletes.** En dos combinaciones más hay solución con valores algo mayores, y dejan tres o cuatro. En el resto, «no encontrado» no es una demostración.

## 5. Las masas y el freno en ese punto

**Los cinco tripletes ocultos**, en unidades de la cuerda: 0,3; 0,02; 4 × 10⁻⁴; 6 × 10⁻⁶; 2 × 10⁻⁷. La rebaja es P = 4 × 10⁻⁶.

**La constante.** Es de orden 21 y vale unos 4 × 10⁻¹².

| | 1/α donde pararía | Gravitino (GeV) |
|---|---:|---:|
| Este punto | 16,6 | 2 × 10⁵ |
| Con la constante 100 veces mayor | 11,9 | 3 × 10⁷ |
| Con los cinco tripletes pesados (P = 1) | 28,9 | 6 × 10⁴ |

*Heuristic, y solo orientativo*: la fórmula supone que toda la materia oculta pesa más que la fuerza, y aquí no se cumple. Aun así dice algo útil. **Con P = 1, parar en 1/α = 20 pide una constante de 3 × 10⁻⁸, y la de este vacío es unas diez mil veces menor.**

**Nuestras tres fuerzas no se juntan.** La de color se separa unas 14 unidades de 1/α de las otras dos. La causa son los octetes de color, cuya masa necesita de 9 a 22 valores. *Numerical, con acoplos de orden uno.*

**Lista de 32.** No la he cotejado con M68. Lo que falla es la petición de este encargo.

## 6. Errores propios corregidos en esta pasada

- La primera columna de rebaja dividía por dos y olvidaba los bosones rotos. Ninguna tabla publicada la usó.
- Una primera «solución» sumaba con el mismo signo las corrientes del 6 y del 6̄. La delató que los bosones se comieran 2 tripletes por un lado y 3 por el otro. No cuenta, y todo lo de arriba está hecho con el signo bueno: ahora son 3 y 3.

## 7. Límites

- F se comprueba hasta cinco campos. Los términos más largos mueven el punto muy poco, pero no he recalculado la solución con ellos.
- Los coeficientes de los acoplos no están calculados. Las masas valen como órdenes de magnitud.
- Un solo vacío guardado, el de menor valor mayor. Con 22 direcciones libres habrá otros en la misma familia.
- Parar en el primer fallo deja sin mirar las otras cuatro clases que aguantan.
- El vacío tendría energía negativa, como en `build-su4`. La subida a cero no está mirada.

## 8. Títulos propuestos

| ID | Título | Estado |
|---|---|---|
| R17559 | Con 1/α = 20 sirven SU(3) y SU(4) ocultas; una SU(2) no llega | heuristic |
| R17560 | La rebaja que admite cada grupo: 2 valores SU(3), 7 SU(4), para 10⁸ GeV | heuristic |
| R17561 | Romper SU(6) → SU(3) aumenta el empujón: aporta u⁻² a P | literature + heuristic |
| R17562 | Con dos operaciones y un top, solo la SU(4) de M65 y su gemela pasa los filtros | numerical |
| R17563 | De 468 cuerdas con tercera operación, 69 pasan los dos filtros | numerical |
| R17564 | La clase con menos materia oculta (3 parejas) pierde el top | numerical |
| R17565 | M68: tres familias, dos uniones, top y SU(6) oculta con 8 parejas | numerical |
| R17566 | M68 tiene un vacío con D = 0, F = 0 hasta cinco campos y ninguna fuerza de más | numerical |
| R17567 | En ese vacío la constante no puede nacer antes del orden 21 | numerical |
| R17568 | En él, dos de los cinco tripletes ocultos pesan menos que la fuerza oculta | numerical |
| R17569 | «Puede pesar» con todos los campos encendidos no implica que pese en el vacío | numerical |
| R17570 | Las tres fuerzas no se juntan en ese punto: faltan masas de octetes | numerical |

R17571 a R17576 quedan libres.

## 9. Siguiente paso exacto

Usar el método nuevo *como filtro*, no como remate. En cada una de las otras cuatro clases que aguantan (tres hijas de M65 con 8 parejas y la de la hermana), resolver D y F con las dos uniones y preguntar solo una cosa: ¿pesan los cinco tripletes en el vacío con tres valores o menos? Es cosa de minutos. Si ninguna pasa, la operación que hay que cambiar es la que decide los singletes que dan masa a la SU(6), es decir, las fases entre desplazamientos.

**Decisión de la construcción en 4D que cambia:** la igualdad charm = top de M43 deja de cerrar esta familia. Un solo desplazamiento de orden 3 la quita en 19 hijas sin perder la rotura de B−L. **Ninguna es todavía una base:** fuerzas, protón y masas ligeras no se han calculado en ellas.

# M43 con un desplazamiento de orden 3 (R10660–R10679)

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. Rama `opus-5.5-high/m43-shift`. Un autor, sin revisión. **Trabajo cerrado a medias por la redirección del propietario (ley 26 → 10 → 4).** Estas cuerdas quedan como laboratorio, con sus datos guardados.

## 1. Resultado, empezando por lo que falta

- **Falta casi toda la viabilidad.** No se han calculado en ninguna hija las fuerzas, el protón, bottom, tau, charm, el tamaño de los neutrinos, mu ni el estado de carga ±1/2 más ligero.
- **La lista está incompleta.** De 9 187 filas (cuerda con su hipercarga) se cribaron las primeras 1 894, el 21 %. Los números de abajo son de esa parte.
- **Lo que sí sale** (*numérico*): de 225 contenidos distintos, 21 tienen a la vez regla de familias, paridad de materia con D = 0, B−L roto, dos o más neutrinos con masa de Majorana permitida y masa permitida para toda pareja extra. En 19 hay un Higgs con **un solo** quark up pesado a tres campos. Las otras 2 dependen de un anti-Q o un anti-u impar.
- **En 8 de 16 probadas, un grupo oculto SO(8) o SO(10) queda entero** con todo lo anterior, y su materia puede recibir masa. *Numérico, por cargas.*

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| Un desplazamiento de orden 3; color, fuerza débil y el SO(8) oculto de M43 conservados; k_Y ≤ 1,70 | IMPUESTO | – | romper el SO(8) no se ha mirado |
| Q163/Q164 son copias, y u129/u130 también | DEDUCIDO | numérico | – |
| Ningún desplazamiento separa dos copias | DEDUCIDO antes (R10562) | simbólico | – |
| Hay hijas con un solo up pesado a tres campos y B−L roto | DEDUCIDO | numérico, por cargas | F = 0 sin resolver |
| «B−L roto va siempre con dos up iguales» (observación de `one-heavy-lowky`) | **CAE** | numérico | las 19 hijas |

## 2. Por qué los dos acoplos eran iguales

1. Q163 y Q164 están en el mismo sector (1/3, 1/3, 1/3) y tienen el mismo momento izquierdo. Solo cambia el derecho. Con u129 y u130 pasa lo mismo.
2. Un desplazamiento añadido solo mira el sector y el momento izquierdo. Por eso conserva las dos copias o quita las dos.
3. Las fases de Q, u y H169 suman cero. Si sobreviven los dos pares, sobrevive H169 y vuelve la igualdad. Si se va exactamente uno de los pares, H169 se va también: la hija necesita otro Higgs y campos nuevos en el lugar del par perdido.

La regla de la criba sale de ahí: en el término de tres campos, Q o u tiene que estar solo; o bien un anti-Q o anti-u impar se lleva una copia.

## 3. La lista

| Paso | Quedan |
|---|---|
| Clases de desplazamiento, contando d y −d una vez | 109 957 |
| Cuerdas, con tres torsiones cada una | 329 868 |
| Color y fuerza débil sin ampliar | 120 313 |
| Tres Q netos | 22 165 |
| Filas con tres familias y k_Y ≤ 1,70 | 9 187 (9 181 con 5/3 y 6 con 19/12) |
| Filas cribadas; contenidos distintos | 1 894; 225 |
| Cumplen la regla de familias | 76 (66 con uno solo, 10 con anti-Q o anti-u) |
| Además, todo lo del apartado 1 | **21** (19 y 2) |

67 búsquedas de hipercarga quedaron cortadas. Se construyeron como mucho dos filas por firma y se miraron 40 paridades por contenido, así que un contenido que falla no queda excluido.

## 4. Las hijas con el grupo oculto entero

Extra = parejas de más [Q, u, d, e] y número de Higgs up. Todas tienen k_Y = 5/3 y, con ese grupo entero, una paridad que cumple todo por cargas.

| Hija | Grupo oculto | Grupo entero | Extra [Q, u, d, e], H_u |
|---|---|---|---|
| **164** | SU(2)³ × SU(4) × SO(8) | SO(8) | [1, 0, 3, 0], 3 |
| 172 | igual | SO(8) | [1, 0, 3, 0], 3 |
| 156 | SU(2)² × SU(4) × SO(8) | SO(8) | [1, 1, 6, 1], 7 |
| 51 | SU(2)² × SU(3) × SO(8) | SO(8) | [0, 0, 3, 0], 5 |
| 110 | SU(2)³ × SO(8) | SO(8) | [0, 0, 2, 0], 4 |
| 43 | SU(2)⁴ × SO(8) | SO(8) | [0, 1, 5, 1], 5 |
| 122 | SU(2)⁴ × SO(8) | SO(8) | [0, 1, 4, 1], 6 |
| 37 | SU(2)² × SU(4) × SO(10) | SO(10) | [0, 0, 11, 0], 8 |

**Las tres que miraría primero:**

1. **164:** conserva la pareja Q, que en M43 ayudaba a las fuerzas. Un solo Q se acopla a tres u distintos con tres Higgs, así que cualquier Higgs ligero da un solo up pesado a tres campos.
2. **110:** la que menos materia extra tiene, sin pareja Q.
3. **51:** también un solo Q en el término. Su hipercarga tiene una dirección libre; se usa el punto más corto.

**Primer obstáculo de las tres: sin determinar.** El primer punto por mirar es si fuerzas (factor 3) y protón se cumplen a la vez. Las tres tienen estados de carga fraccionaria; su masa está permitida, pero su tamaño no se conoce.

## 5. Libro de cuentas

- **Elegido:** retículo, V, desplazamiento, torsión, dirección de Y y paridad. Ningún valor de campo.
- **Reproducido:** ninguna medida. Tres familias se exige en la búsqueda, no se predice.
- **Reservado:** todas las masas y las fuerzas.

## 6. Correcciones y límites

- La observación de `one-heavy-lowky` (R10564) sigue siendo cierta en sus listas, que no incluían N(D4⁶). No es una regla general.
- «Un solo up pesado» es una cuenta de términos de tres campos. El tamaño del segundo up (charm) no se ha mirado.
- No he comprobado que el Higgs del top quede ligero en el mismo vacío con D = 0.
- D = 0 y las masas permitidas se miran por cargas, con todos los valores que caben. No es un vacío y F = 0 no se ha resuelto.
- El coeficiente de Q163·u129·H169·335·351 (paso 5 del encargo) no se ha calculado.
- **Comprobaciones hechas:** las 225 cuerdas se construyeron con dos programas distintos y dan el mismo número de campos; anomalía máxima 2·10⁻¹²; `ruff` limpio. Sin pytest ni Lean.

## 7. Entradas propuestas para el registro

| ID | Estado | Título |
|---|---|---|
| R10660 | numerical | In M43 Q163/Q164 and u129/u130 are copies (same sector and left momentum), so no added shift that commutes with the turn separates the two equal up couplings |
| R10661 | numerical | One order-3 shift on M43 that keeps colour, weak and the hidden SO(8) gives 9187 three-family rows with k_Y <= 1.70, all but six at 5/3 (67 searches cut) |
| R10662 | numerical | In the first 1894 rows (225 contents), 19 daughters have one cubic heavy up quark for some Higgs, a matter parity with D = 0, B - L broken, two Majorana masses and every extra pair massive by charges; two more rely on an odd anti-Q or anti-u |
| R10663 | numerical | Eight of 16 daughters tested keep a hidden SO(8) or SO(10) whole with the same conditions and all its matter massive by charges |

Libres: R10664–R10679.

## 8. Siguiente paso exacto, si se retoma

1. Terminar la criba: `m43_shift_screen.py` sobre las 7 293 filas que faltan (unas cuantas decenas de minutos).
2. En la hija 164 y después en la 110, generalizar `m43_proton.py` a varias parejas d pares (hoy exige una) y pedir fuerzas con factor 3 y protón en el mismo conjunto de valores, con el SO(8) entero.
3. Ver si la escala a la que se hace fuerte ese SO(8) coincide con el m_S que piden las fuerzas. No está calculado. *(30 de diciembre, integración 69: para la 51, sí en 10 de 12 conjuntos con gauginos a 3 TeV y una constante en W que ninguno da; no con gauginos a una centésima de m_S. R11993, R11994. Integración 70: ese 10 de 12 cae con las masas de verdad, ninguno pasa; un juego nuevo de 27 valores sí, R11805 y R11808.)*

## 9. Estados para el mapa

- **M43:** en reserva como laboratorio; el obstáculo charm = top se quita con un desplazamiento.
- **Hijas de M43 (164, 110, 51):** abiertas; fuerzas y protón sin calcular.

## 10. Reproducir

Desde `agents/opus-5.5-high/scripts/`: `one_heavy_children.py table` (tabla), `m43_shift_signs.py` (clases que conservan el SO(8)), `one_heavy_child.cpp` (lista; el sexto argumento es nuevo y opcional), `m43_shift_screen.py` (criba) y `m43_shift_hidden.py` (grupo oculto entero). Datos: `agents/opus-5.5-high/data/m43_shift.json`, con desplazamiento, torsión, Y y paridad de cada hija. La tabla intermedia de 29 MB está borrada; se rehace en 12 segundos.

## Nota al integrar (29 de diciembre, integración 58)

D = 0 y «B−L roto» se miraron aquí solo por cargas. Ese mismo atajo dio por roto en M41 y M42 un U(1) que sigue entero (R10642). En las hijas 164, 110 y 51 es lo primero que hay que comprobar, antes que las fuerzas. Corregido en la integración 59: son 19 y 2, como marca el archivo, y no 18 y 3. La diferencia es la hija 156. Con la paridad que se guardó como mejor depende de un anti-Q; con la que conserva entera su SO(8) tiene un solo quark up pesado.

## Nota al integrar (30 de diciembre, integración 67)

- **CORRECCIÓN (`core-forces`, R11729).** «B − L roto» valía contando cargas. Con D = 0 del grupo entero y la paridad guardada queda algo vivo sobre la materia en 128, 164, 172, 203 y 205, y en 72 y 122 no se ha hallado solución. Pasan las otras 14.
- La hija 51 es la nueva cuerda de trabajo, **M56**. Su primer fallo son las fuerzas: 10⁹ GeV en una prueba generosa.

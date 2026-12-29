**Decisión de la construcción en 4D:** M33 **no** es la base de nuestro universo. Pierde el top con la paridad guardada, y con las paridades que lo conservan las tres fuerzas no se encuentran a partir de m_S ≈ 10⁹ GeV. M34 ya había caído por otra vía (tarea m34-base). La base queda abierta, y toda cuerda nueva debe pasar antes las dos pruebas baratas del apartado 7.

# M33 como base: qué falla y qué lo quitaría (R10400–R10419)

> **Nota (integración 57, 29 de diciembre de 2026).** **Corregido.** El primer valor de cada masa llevaba un factor 0,317·g que no le toca, y **todas las masas salían 4,4 veces pequeñas** (R10641, `first_value.py`). Los fallos pasan a 5,4–10,6 a 10¹⁰ GeV y a 4,5–10,2 a 10⁹ (`colour-24`). La cota de R10407 pasa de 2,5·10¹⁶ a **1,1·10¹⁷ GeV** (R10466): basta a 10⁹ y queda al borde a 10¹⁰. M33 sigue sin juntar las fuerzas; pasa de en reserva a apartada.

> **Nota (integración 56, 29 de diciembre de 2026).** Registrado como R10400 a R10407. Repetidos `m33_checks.py`, `m33_half.py`, `m33_colour.py` y `m33_forces.py`: mismos datos. **En el mapa M33 pasa a la reserva, no a «descartada»:** la cota de las parejas ±1/2 es *heuristic*, todo es a un lazo y los 22 conjuntos son hallados, no todos. La primera de reserva ya no es otra cuerda con k_Y = 5/3: véase [low-ky-2.md](low-ky-2.md).

M33 es la cuerda A de `sixth-lattices.md`: giro supersimétrico de orden 6 sobre N(D4⁶) menos A2, V = (18,15,22,45,56,3), k_Y = 5/3. Comentario de inicio en #857. Fecha: 29-12-2026.

## 1. Resultado

1. **Espectro y acoplos: pasan.** El segundo código da los mismos 334 campos y los mismos 212 términos cúbicos (numerical).
2. **Con la paridad guardada en `sixth-lattices` el top se pierde.** D = 0 obliga a encender los campos 59 y 94 (con los cuatro SU(2) que confinan enteros). Su producto da masa del orden de la escala de cuerda a los dos dobletes que hacen pesado al top. Si se rompen esos SU(2), 59 puede apagarse, pero entonces falla una ecuación F = 0 cúbica de un solo término (numerical, programa entero).
3. **Se miraron las 896 paridades con top cúbico.** Con los cuatro SU(2) enteros y todas las parejas masivas, ninguna conserva el top. Con esos SU(2) rotos quedan **88**, que caen en 12 clases (numerical).
4. **En esas 88 las fuerzas no se encuentran para m_S ≥ 10⁹ GeV.** La causa son las 32 parejas de carga eléctrica ±1/2. Para m_S = 10¹⁰ GeV las fuerzas piden que su masa media sea ≥ 1,2·10¹⁷ GeV. El orden de sus términos de masa da como mucho ≈ 2,5·10¹⁶ GeV, incluso con todos los valores encendidos al máximo (cota heurística, apartado 4).
5. En los vacíos concretos (22 conjuntos de valores distintos, que cubren las 12 clases) el desajuste es de 6,3 a 11,9 en 1/α para m_S = 10¹⁰ GeV. El límite es 0,5, y ya se dejó a cada masa moverse un factor 10 (numerical).

El fallo estructural llega en el paso 1 para la paridad guardada y en el paso 4 para el resto. El paso 6 (resolver F = 0) no se ha hecho: el encargo lo condiciona a que 1–4 se cumplan. No se ha hecho ningún sorteo, y por eso no hay lista de reservados.

## 2. Impuesto, deducido, contraejemplo

| Pieza | Estado | Contraejemplo o límite |
|---|---|---|
| Cuerda, giro, V, k_Y = 5/3 | IMPUESTO (elegidos en `sixth-lattices`) | – |
| Paridad de materia y campos encendidos | IMPUESTO (lista completa de 896 con top cúbico) | – |
| D = 0 con el U(1) anómalo incluido (ΣX p = −A/12) | exacto a este orden | – |
| Top fuera del par de Higgs ligero con la paridad guardada | DEDUCIDO | 88 paridades distintas lo conservan |
| Parejas de color a la fuerza pesadas (como en M34) | NO ocurre: mínimo 0 en las 12 clases | M34 |
| 32 parejas de carga ±1/2 demasiado ligeras | DEDUCIDO (órdenes) para X ≤ 6 | m_S ≲ 10⁸ GeV pasa la cota, no los conjuntos hallados |
| Primera y segunda familia de quarks d iguales a primer orden | DEDUCIDO | valores 53–56 pequeños |

## 3. Paso 1: valores encendidos

**Acoplos de masa a orden cero.** Solo hay dos para quarks u: 190·173·185 y 191·173·184, con acoplo g. El top necesita que 184 o 185 esté en el Higgs ligero.

**Paridad guardada.** Los mínimos exactos de D = 0 son X51 ≥ 5, X54 ≥ 1, X59 ≥ 3, X68 ≥ 4, X89 ≥ 1, X94 ≥ 3. El producto 59·94 da masa a 184·237 y a 185·236 con el mismo coeficiente, 12,51.

**Las 896 paridades con top cúbico:**

| | Cuatro SU(2) enteros | Rotos |
|---|---|---|
| Sin solución de D = 0 | 184 | 184 |
| Queda un U(1) de más, sin masa de Majorana | 328 | 304 |
| Sin U(1), top ligero posible, parejas sin masa nunca | 256 (8 parejas) | 192 (4 parejas) |
| Sin U(1), todas las parejas masivas | 128: **ninguna conserva el top** | 216: **88 lo conservan** |

Las 88 forman dos familias. En la α el Higgs que baja contiene 75 o 77 y 234, 236, 237 (64 paridades). En la β contiene 280, 282 y 283 (24 paridades). Se han hallado conjuntos con D = 0, sin términos F cúbicos solitarios y sin U(1) de más.

**El término μ.** En la α, la pareja más ligera sale entre 5·10⁻⁶ y 10⁻³ de la unidad (10¹⁷ GeV), sin separación clara de la siguiente; en un conjunto no tiene término hasta ocho valores. Que quede en la escala débil es un ajuste elegido. En la β, los tres dobletes que suben no tienen masa hasta el orden explorado: quedan tres pares ligeros, no uno.

**Las cargas fraccionarias quedan sueltas.** El único juego de grupos que confina todas las cargas ±1/2 son los cuatro SU(2) A1:0, 3, 5, 7. En los conjuntos hallados solo quedan enteros uno o dos. La partícula cargada ±1/2 más ligera sería estable, así que haría falta que no se produjera en el universo temprano.

## 4. Paso 4: las fuerzas con las masas que dan los órdenes

Con todas las masas **libres** las fuerzas sí se encuentran: 1/α entre 20 y 26 para m_S = 10⁹ GeV y entre 23,5 y 26 para 10¹⁰. En 10¹¹ el desajuste es 0,42, justo en el borde. Aquí ya entran las dos parejas de color con hipercarga 1/6, que faltaban en la fila de `sixth-lattices`.

Con las masas de los órdenes no se encuentran:

| Clases (paridad) | Desajuste en 1/α a m_S = 10⁹ | 10¹⁰ | 10¹¹ |
|---|---|---|---|
| α, Higgs con 77 o equivalente (1, 3, 6, 10) | 7,0–8,4 | 8,0–8,8 | 8,7–9,0 |
| α, Higgs con 75 o equivalente (0, 4, 7, 9) | 9,6–11,4 | 10,1–11,7 | 10,4–12,1 |
| β (2, 8) | 5,4–11,3 | 6,3–11,9 | 7,0–12,6 |
| β (5, 11) | 7,2–10,0 | 7,9–10,7 | 8,7–11,3 |

**Qué pareja lo causa.** Al liberar un solo tipo de pareja en m_S = 10¹⁰, el desajuste baja sobre todo con las de carga ±1/2 (queda en 2,5–5,5). Liberar las de color, los dobletes de Higgs o los dobletes sin hipercarga deja más de 4. Aun liberando a la vez las de carga ±1/2 y los dobletes sin hipercarga queda 1,9 o más: hay un segundo problema en las parejas de color y de Higgs.

**La cota.** Se compara lo que piden las fuerzas (todo lo demás libre) con lo máximo que permiten los órdenes:

| m_S (GeV) | Masa media mínima de las 32 parejas ±1/2 | Máxima según los órdenes |
|---|---|---|
| 10⁷ | 4,6·10¹⁵ | 2,0–2,5·10¹⁶ |
| 10⁸ | 1,3·10¹⁶ | igual |
| 10⁹ | 3,6·10¹⁶ | igual (falla por 1,4) |
| 10¹⁰ | 1,2·10¹⁷ | igual (falla por 5) |
| 10¹¹ | 3,4·10¹⁷ | igual (falla por 14) |

El máximo se obtiene con todos los campos neutros pares encendidos en X = 6, sin exigir D = 0 ni F = 0. Entonces 3 u 8 de las 32 parejas tienen masa con un valor, 14–17 con dos, 0–3 con tres y 9–13 necesitan cuatro o más. Los conjuntos reales dan mucho menos: 6·10¹² a 1,2·10¹⁵ GeV. La cota usa el término mayor de cada elemento y un tamaño por valor de 0,56, por eso es **heuristic**. En 10⁹ el margen de 1,4 no es decisivo por sí solo; en 10¹⁰ y 10¹¹ sí lo es.

## 5. Pasos 2, 3 y 5: lo que se sabe

**Protón (paso 2).**
- El intercambio de quarks d extra **no se puede evitar**: D = 0 enciende un valor que da QLd con tamaño ≈ 0,24, y QQd̃ existe ya sin valores para 151 y 152. La inversa de una matriz de masas 3×3 no puede tener nulo ese bloque 2×2 (symbolic).
- El operador QQQL resultante pide m_S ≳ 6·10⁹ GeV si el d relevante pesa 10¹⁷ GeV (heuristic, factor de sabor 0,2). Las fuerzas, con lo demás libre, admiten una pareja de color de 10¹⁷ GeV solo si m_S ≤ 1,9·10¹⁰ GeV, y dos solo si m_S ≤ 1,7·10⁹ GeV. La ventana es estrecha, y el paso 4 la cierra.
- **Simetría tipo B+L.** Con la paridad guardada ningún valor solo, ni ninguna pareja de valores, protege el protón. En la familia α hay un U(1) que solo rompen dos valores (por ejemplo 55 y 68), pero D = 0 enciende justo esos. No hay protección.
- No se han calculado udd, uude ni QQQL para los estados propios de masa. El paso 4 falla antes.

**Familias (paso 3).**
- Neutrinos: hay al menos 4 combinaciones con masa de Majorana. El rango no se ha calculado en un vacío resuelto.
- Quarks d y leptones: cada masa con un solo valor aparece en dos copias iguales, con el mismo valor y el mismo coeficiente (12,51). A primer orden m_b = m_s. Se rompe solo si los valores 53–56 son pequeños y mandan los términos de tres valores. Eso es un número elegido.
- Quarks u: el top sale a orden cero y el charm a orden uno en la familia α.

**Parte oculta (paso 5, heuristic).** El SU(4) queda roto en todos los conjuntos hallados y solo sobreviven uno o dos SU(2) enteros. Las fuerzas se encontrarían en 1/α = 20–26, donde R10302 pide un grupo oculto con número de Coxeter ≥ 7. SU(2) tiene 2 y SU(4) tiene 4. Nada de M33 fija el acoplo ni m_S. Esto ordena, no descarta.

## 6. Correcciones y límites

- **`sixth-lattices` (R10286).** «A pasa las dos pruebas» no se sostiene para esa paridad: la prueba no miraba si D = 0 da masa a los dobletes del top. La fila de A tampoco contaba las dos parejas de color con hipercarga 1/6.
- **Dos códigos heredados** suponían 33 coordenadas (`m30_values.py`, `m30_quartic.py`). Ahora leen el tamaño del modelo. No se han vuelto a ejecutar sobre M30.
- **Un error propio, corregido:** el orden mínimo de un término de tres campos salía mal cuando era cero. Solo afectó a una primera versión de `m33_sets`, que se repitió.
- Las 12 clases agrupan las 88 paridades por su contenido de dobletes y campos pares. Se ha mirado un representante de cada una, y los números se repiten de cuatro en cuatro o de dos en dos.
- Los 22 conjuntos son hallados, no todos los posibles: el programa entero tuvo límite de tiempo.
- Fuerzas a un bucle y **sin correcciones de umbral de la cuerda**, que no se han calculado. Tendrían que valer 6 o más unidades de 1/α en los vacíos hallados.
- Las masas usan el mayor término, sin coeficientes exactos más allá de cuatro campos. Las parejas sin término hasta ocho valores (cinco en los conjuntos densos) se dejaron moverse desde m_S.
- «Paridad que conserva el top» significa que ni D = 0 ni los términos F cúbicos se lo quitan. F = 0 a órdenes superiores no se ha comprobado.

## 7. Qué lo quitaría y siguiente paso

**Qué quitaría el fallo:** un vacío en que casi las 32 parejas ±1/2 tengan masa con un solo valor (M33 da 8 como mucho), o correcciones de umbral grandes y del signo adecuado, o una cuerda con menos parejas de carga fraccionaria.

**Siguiente paso exacto:** antes de aceptar otra cuerda como base, aplicar en este orden las dos pruebas a su lista de campos, sin sorteos:
1. `m33_top.py`: D = 0 más F cúbico no dan masa a los dobletes del top.
2. `m33_half.py`: la masa media que piden las fuerzas para las parejas fraccionarias cabe en el orden de sus términos.

Las otras cuerdas que quedaron en `sixth-lattices` son las primeras candidatas.

**Mapa.** «M33 como base»: descartada como está (causa: top con la paridad guardada; parejas ±1/2 en las demás). «Fuerzas con masas por órdenes»: en curso, prueba barata nueva. «Hipercarga normal 5/3 con retículas de orden 6»: abierta.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10400 | M33: a second engine gives the same 334 fields and 212 cubic terms | numerical |
| R10401 | M33 with the stored parity: D = 0 forces the product that removes the top from the light Higgs | numerical |
| R10402 | M33: of 896 parities with a cubic top, 88 (all with the confining SU(2)^4 broken) keep the top with every pair massive and no extra U(1) | numerical |
| R10403 | M33: D = 0 and the cubic F equations force no coloured pair to be heavy | numerical |
| R10404 | M33: the exchange of the extra d quarks gives QQQL in every surviving parity | symbolic (tamaños: heuristic) |
| R10405 | M33: one-value down and lepton masses come in equal pairs, so m_b = m_s at leading order | numerical |
| R10406 | M33: in 22 sets of values covering the 12 classes the forces miss by 6.3 to 11.9 at m_S = 1e10 GeV | numerical |
| R10407 | M33: the 32 pairs of charge 1/2 cannot be as heavy as the forces ask for m_S >= 1e10 GeV | heuristic |

R10408–R10419 quedan libres.

**Comprobaciones ejecutadas:** `m33_checks.py`, `m33_parities.py`, `m33_top.py`, `m33_bl.py`, `m33_colour.py`, `m33_sets.py`, `m33_forces.py`, `m33_masses.py` (dos veces: 4 clases con varios conjuntos y 12 clases dirigidas), `m33_half.py` y `ruff`. Datos en `agents/opus-5.5-high/data/m33_*.json`. Sin pytest ni Lean.

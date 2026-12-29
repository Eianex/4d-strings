**Decisión de la construcción en 4D:** la base no sale de aquí. M42 y M41 **dejan de ser candidatas a base**: en las dos, charm y top reciben la misma masa y D = 0 no deja apagar el valor que la da. No hay ninguna cuerda en las listas nuevas con k_Y ≤ 1,665 que tenga a la vez una sola familia pesada y neutrinos de Majorana. La siguiente búsqueda debe exigir primero que B−L se rompa y contar después las copias.

# ¿Hay una cuerda con k_Y bajo y una sola familia pesada? (R10560–R10579)

Fecha: 29-12-2026. Comentario de inicio en #857. k_Y dice cuánto pesa la hipercarga frente a las otras dos fuerzas en la cuerda (en SU(5) vale 5/3). Un «valor» es el de un campo neutro en el vacío. «Copias» son dos campos con las mismas cargas bajo todas las fuerzas. «Desajuste» es el mayor error en 1/α de las tres fuerzas; el límite que usamos es 0,5.

## 1. Resultado, empezando por lo que falla

1. **Ninguna cuerda pasa.** De 1 784 filas (tres listas) y de los hijos de M42 y M41 (de M41, la mitad), solo tres contenidos rompen B−L con D = 0 y paridad de materia: M41, M42 y uno nuevo, N1. En los tres, los dos quarks u más pesados son copias y pesan lo mismo.
2. **En M41 y M42 la igualdad es obligatoria.** El valor que da masa a los dos u no puede bajar de 0,23, frente al máximo de 0,56 que usamos. Es una cota exacta de D = 0, no un ajuste.
3. **El remedio de colour-24 no se puede aplicar a M42 ni a M41.** Haría falta un anti-u o un anti-Q impar que se llevara una copia. No tienen ninguno, ni par ni impar.
4. **Un desplazamiento añadido no separa dos copias.** Las conserva juntas o las quita juntas (apartado 3).
5. **Lo que sí aparece:** dos cuerdas con k_Y = 3/2, N2 y N3, con una familia pesada sola, todas las parejas con masa permitida y ninguna carga fraccionaria suelta. Fallan porque B−L queda sin romper. Las fuerzas ya no las descartan con un factor 10 por masa.

## 2. Impuesto, deducido, contraejemplo

| Pieza | Estado | Contraejemplo o límite |
|---|---|---|
| Giro supersimétrico (1/6,1/6,1/3), retículo Niemeier menos A2, tres familias | IMPUESTO | – |
| k_Y ≤ 1,665 y paridad de materia con D = 0 | IMPUESTO | el carácter de orden 3 es la alternativa (apartado 6) |
| Grupo oculto SU(5) o SU(4) entero en el segundo A4 | IMPUESTO en N(A4⁶) | otras colocaciones, sin recorrer |
| Dos copias de Q con dos copias de u y un solo H dan dos masas iguales | DEDUCIDO | una copia sola, o un anti-u que se lleve otra |
| Un desplazamiento izquierdo trata igual a dos copias | DEDUCIDO | ninguno buscado |
| Charm = top en M41 y M42 para todo vacío con D = 0 y esa paridad | DEDUCIDO | correcciones de más valores, estimadas en un 4 % en `low-ky-2` |
| B−L roto va siempre con dos u iguales | OBSERVADO en 3 contenidos | sin demostración; tres casos son pocos |

## 3. Paso 1: la regla

El giro reparte los campos en sectores. Las copias solo salen de dos sitios:

1. **De los dos planos iguales.** Un campo sin torcer puede estar en el plano 1 o en el 2. Son dos copias.
2. **Del sector (1/3, 1/3, 1/3).** Tiene varios puntos fijos, y la proyección deja una o dos copias.

Un término de masa une Q, u y H. Con un solo H ligero, el número de masas que da el término es:

| Copias de Q | Copias de u | Masas iguales |
|---|---|---|
| 1 | 1 o 2 | 1 |
| 2 | 1 | 1 |
| 2 | 2 | 2 |

- **Exactamente una familia pesada:** en el término que necesita menos valores, Q o u tiene que estar solo.
- **Las dos copias siguen ligeras:** ningún término con pocos valores une una pareja de copias de Q con una pareja de copias de u. Si lo hay, un anti-u o anti-Q impar debe llevarse una copia.

**M30** cumple la primera línea: su Q pesado es único (sector (1/3, 1/3, 1/3)). Los otros dos Q son la copia de los dos planos y no encuentran con quién unirse. **M42** cae en la última: los Q 199 y 200 y los u 91 y 90 son copias, con el mismo H 232 y el mismo valor 4. **M41** hace lo mismo con el H 7 y el valor 174 (numerical).

**Por qué no se puede evitar en M41 y M42.** Cada valor contribuye a D = 0 con un número X positivo. El menor X posible, por programación lineal, es:

| Cuerda | Masa | Campo | X mínimo | Tamaño mínimo |
|---|---|---|---|---|
| M41 | quarks u | 174 | 1 | 0,23 |
| M41 | leptones | 4 | 1 | 0,23 |
| M41 | quarks d | 209 | 0 | 0 (al apagarlo quedan 34 parejas sin masa y no hay Majorana) |
| M42 | quarks u | 4 | 1 | 0,23 |
| M42 | leptones | 11 | 1 | 0,23 |
| M42 | quarks d | ninguno: término cúbico | – | – |

**Por qué un desplazamiento no separa copias** (symbolic). Todo desplazamiento que respeta el giro equivale a uno que actúa solo en el lado izquierdo (`sixth-shifts`). La condición para que un campo sobreviva depende entonces solo de su momento izquierdo y de su sector. Dos copias tienen los dos iguales. Un hijo solo puede cambiar las dos copias por campos nuevos.

## 4. Paso 2: las listas

| Lista | Filas | Contenidos | Con D = 0 | B−L roto | Una u pesada sola y B−L roto |
|---|---|---|---|---|---|
| N(A4⁶), SU(5) oculto (las 449 guardadas) | 438 | 273 | 93 | 2 | 0 |
| N(A4⁶), SU(4) oculto, nueva | 1 129 | 576 | 150 | 1 | 0 |
| N(A5⁴D4), lo que faltaba, nueva | 217 | 174 | 16 | 0 | 0 |

- **De dónde salen.** La lista nueva de N(A4⁶) parte de 2 916 973 desplazamientos no equivalentes; la de N(A5⁴D4), de 1 091 475. Ninguna búsqueda de hipercarga quedó cortada.
- **La familia sola no es rara; lo raro es romper B−L.** Con el conjunto máximo de campos encendidos de una paridad por contenido, 97 de 259 contenidos tienen un H con una u sola arriba. En todos ellos queda un U(1) sin romper.

**Hijos con un desplazamiento de orden 3**, conservando color y fuerza débil:

| Madre | Cuerdas miradas | Hipercargas | Contenidos | Con D = 0 | B−L roto |
|---|---|---|---|---|---|
| M42 | 4 124 673 (todas) | 44 786 | 2 470 | 175 | 0 |
| M41 | 2 062 338 (la mitad) | 22 035 | 873 | 141 | 1, con charm = top a orden cero |
| M39 | 0: no se ha mirado | – | – | – | – |

De cada grupo de hijos con los mismos números (k_Y, campos sin masa, bosones) se construyeron como mucho dos en M42 y uno en M41. El hijo de M41 que rompe B−L tiene los mismos números que N1. Los que coinciden con la madre en campos y bosones no se construyeron. Por eso la última columna es «no encontrado», no «no existe».

## 5. Paso 3: las tres más cercanas y su primer obstáculo

| | N1 | N2 | N3 |
|---|---|---|---|
| V en N(A4⁶) menos A2 | (14,5,162,80,30,6) | (7,2,88,125,105,5) | (7,4,196,38,97,6) |
| k_Y | 3/2 | 3/2 | 3/2 |
| Grupo oculto | SU(4)×SU(3)×SU(2)³ | SU(4)×SU(3)² | SU(4)×SU(3)²×SU(2) |
| Parejas extra de tipo d | 1 | 5 | 3 |
| Cargas fraccionarias sueltas | 30 estados | ninguna | ninguna |
| Parejas sin masa permitida | 0 | 0 | 0 |
| Valores para la 1.ª y la 2.ª masa de u | 0 y 0, copias | 1 y 3 (H 80) | 1 y 3 (H 94) |
| Lo mismo para d | 0 y 1 | 1 y más de 3 (H 294) | 1 y más de 3 (H 284) |
| Primera masa de leptón, con ese mismo H | 0 | más de 3 | 3 |
| B−L | **roto**, tres Majorana | sin romper | sin romper |
| Desajuste, m_S = 10⁹ y gauginos 3 TeV (factor 10 / 3 por masa) | 0,45 / 1,29 | 0,33 / 1,05 | 0,55 / 1,23 |
| Lo mismo con m_S = 10¹² | 0,23 / 0,96 | 0,11 / 0,76 | 0,31 / 1,05 |
| **Primer obstáculo** | charm = top, a orden cero | B−L y neutrinos | B−L y neutrinos |

- **N1** no tiene remedio: el término es cúbico y no lleva ningún valor que apagar. Tampoco tiene anti-u.
- **N2 y N3** tienen la estructura de familias de M30 con k_Y = 3/2. Los únicos neutros con B−L son impares, y encender uno rompe la paridad de materia. Es la misma situación que en M39, donde los neutrinos salían con masa de GeV (R10540). No he rehecho esa cuenta aquí.
- **Fuerzas con las masas corregidas (R10641).** El primer valor de cada masa ya no lleva el factor de más. Con factor 10, N1 y N2 bajan de 0,5 y N3 queda en el borde. Con factor 3 no baja ninguna. Para comparar, M42 da 0 / 0,14 en la misma casilla (`first_value.json`).

Como ninguna pasa la primera línea, no he calculado para ellas uude, QQQL, el intercambio de d, el test del color ni las masas de neutrinos por orden. Tampoco he respondido qué bajaría los neutrinos de M42: ya no decide nada.

## 6. Carácter de orden 3

Se buscó en las dos listas nuevas la carga discreta que prohíbe udd y permite los Yukawas y Majorana, con D = 0. Aparece en 4 de 750 contenidos y siempre deja sin masa 15 parejas o más. No sirve en ninguno (numerical; hasta 60 caracteres por contenido). En los hijos no se ha buscado.

## 7. Libro de cuentas

- **Elegidos:** retículo, V, dirección de Y y paridad en cada cuerda. No hay ningún sorteo ni ajuste en los resultados.
- **Reproducidos:** ninguna medida.
- **Reservados:** ninguno.

## 8. Correcciones

- **A R10544 y `low-ky-2`:** decían que tres cuerdas tienen paridad con al menos dos neutrinos de Majorana. Son **dos**, M41 y M42. En la tercera, (9,0,17,160,54,6), B−L queda sin romper. El rango de (L H_u)² contaba un L emparejado con otro doblete impar.
- **Al filtro recomendado en `low-ky-2` y en #857:** «que las cargas permitan (L H_u)²» no basta. Hay que pedir además que no quede ningún U(1) sobre la materia conocida.
- **Propia, dentro de esta tarea:** ese mismo error me dio seis filas falsas en la lista nueva, entre ellas N2 y N3. Se ve al mirar las cargas del U(1) que queda.
- **Aviso sobre un programa:** `sixth_shifts_engine.py` redondea los desplazamientos a 1/216, y en retículos con A4 da espectros equivocados. Aquí se usa otra versión. Sus resultados sobre N(E6⁴) no tienen quintos y no cambian por esto.

- **Masas 4,4 veces pequeñas (R10641):** afectaban aquí solo al desajuste de las fuerzas. Rehecho: con factor 10, N1 pasa de 0,99 a 0,45, N2 de 0,59 a 0,33 y N3 de 1,07 a 0,55. Copias, B−L y las cotas de D = 0 no usan masas y no cambian.

## 9. Límites

- Los órdenes suponen encendidos todos los neutros pares que D = 0 permite, y se miran hasta tres valores. Son cotas optimistas.
- D = 0 se exige en las cargas de Cartan. F = 0 no se ha resuelto. No hay vacío.
- La igualdad de coeficientes entre copias se apoya en que los productos de momentos y las cargas derechas coinciden (heuristic, como R10547).
- Se probaron como mucho 200 paridades por fila; solo once filas tienen más. En los hijos, 60.
- En las familias de hipercargas con dirección libre solo se mira el punto más corto.
- M39 tiene nueve veces más clases que M42 y está apartada por otro motivo: paré el muestreo antes de empezar. En las hipercargas de los hijos quedaron cortadas 46 búsquedas en M42 y 85 en M41.
- Sin recorrer: N(A4⁶) sin SU(4) ni SU(5) oculto en ningún A4, k_Y > 1,665, y dos desplazamientos a la vez.

**Comprobaciones hechas:** la lista nueva de N(A4⁶) contiene 200 de 200 desplazamientos elegidos al azar. El programa en C++ de los hijos coincide con otro en Python en seis cuerdas de M42 y en el número de campos de todas las construidas. Anomalías ≤ 10⁻¹¹ en todos los hijos construidos. M41 y M42 se recuperan de la lista vieja. `ruff` limpio. No se ha ejecutado pytest ni Lean.

## 10. Títulos propuestos para el registro

- **R10560** (numerical): In M30, M41 and M42 the leading Q u H_u term gives one heavy up family when Q or u is a single state, and two equal ones when both Q and u come in two copies with one H_u.
- **R10561** (numerical): In M41 and M42 D = 0 forces the value in front of the equal up masses (fields 174 and 4) to X >= 1, size 0.23 or more; charm = top at leading order in every such vacuum.
- **R10562** (symbolic): An added shift that commutes with the (1/6,1/6,1/3) turn keeps or removes two copies with the same left momentum together.
- **R10563** (numerical): M41 and M42 have no anti-u and no anti-Q, so the cure of R10465 is not available.
- **R10564** (numerical): Among 1784 rows with k_Y <= 1.665 on N(A4^6) - A2 (hidden SU(5) or SU(4)) and N(A5^4 D4) - A2, three contents break B - L with D = 0 and a matter parity (M41, M42, N1); all have two equal heavy up families.
- **R10565** (numerical): N2 and N3 (k_Y = 3/2) have one heavy up family, all extra pairs massive by charges and no loose fractional charge, but B - L is unbroken; with the masses of R10641 the forces miss by 0.33 and 0.55 with a factor 10 per mass (1.05 and 1.23 with 3) at m_S = 1e9 GeV and gauginos at 3 TeV.
- **R10566** (numerical): No child of M42 with one order-3 shift that keeps colour and weak, among 2470 contents built, breaks B - L with D = 0 and a matter parity at k_Y <= 1.665. Among 873 contents from half of the children of M41 one does, with the same numbers as N1 and two equal up masses at zeroth order.
- **R10567** (numerical): An order-3 character that forbids udd and allows Yukawa and Majorana terms exists with D = 0 in 4 of 750 new contents and always leaves at least 15 pairs massless.
- **Corregir R10544:** «three» pasa a «two».

Quedan libres R10568–R10579.

## 11. Estados para el mapa

- **M42:** en reserva (antes candidato): charm = top obligado por D = 0.
- **M41:** apartado: lo mismo, y neutrinos más pesados.
- **N1:** descartado: charm = top a orden cero.
- **N2, N3:** en reserva: una familia pesada, B−L sin romper.

## 12. Siguiente paso exacto

1. **Ordenar los filtros así:** primero, que no quede ningún U(1) sobre la materia conocida; segundo, que Q o u esté solo en el término principal, o que haya un anti-u o anti-Q impar que se lleve una copia. El primero y la cuenta de copias están en `one_heavy_screen.py`; el efecto del anti-u está sin programar aquí.
2. **Probar el truco de R10465 en M43** (k_Y = 5/3, dos u iguales). Tiene una pareja extra de Q, así que hay un anti-Q que podría llevarse una copia. Hay que ver si es impar, si algún valor lo une solo a una de las dos copias y si D = 0 lo permite. Si falla, mirar un desplazamiento de orden 3 que baje k_Y. `one_heavy_child.cpp` recorre todos los hijos de una madre en cerca de una hora.
3. No resolver F = 0 en M41, M42 ni N1.

**Datos** (en `agents/opus-5.5-high/data/`): `one_heavy_lists.json` (filas de entrada y veredicto), `one_heavy_rule.json`, `one_heavy_bound.json`, `one_heavy_off.json`, `one_heavy_parents.json`. **Programas:** `one_heavy_*.py` y `one_heavy_child.cpp`.

## Nota al integrar (29 de diciembre, integración 58)

«B−L roto» en M41, M42 y N1 se dedujo con la parte de D = 0 que solo mira las cargas. Con D = 0 entero, M41 y M42 **no** rompen su último U(1) (R10642, dos códigos). N1 no se ha comprobado. La cota X ≥ 1 de los quarks up se mantiene, porque la parte de cargas es una condición necesaria. N1 queda apartado, no descartado. N2 y N3 se llaman M46 y M47.

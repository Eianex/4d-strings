**Decisión de la construcción en 4D:** M39 **no** pasa a ser la base, ni siquiera dando valor a un neutrino derecho. Hay dos cuerdas nuevas con k_Y = 67/45 ≈ 1,489 (L1 y L2) que sí rompen B−L y dan masa a los neutrinos. **L2 pasa a ser la candidata de este grupo, no la base:** sus dos familias pesadas tienen la misma masa. La próxima búsqueda debe exigir desde el principio que solo una familia sea pesada.

# ¿Hay una cuerda con k_Y bajo que rompa B−L? (R10540–R10559)

> **Nota (integración 57, 29 de diciembre de 2026).** **Corregido.** El primer valor de cada masa llevaba un factor 0,317·g que no le toca, y **todas las masas salían 4,4 veces pequeñas** (R10641, `first_value.py`). Con las masas buenas, a m_S = 10¹⁰ GeV y gauginos a 3 TeV, el fallo con factor 3 baja de 0,44 a 0,04 en M41 y de 0,77 a 0,00 en M42. Con todo a 10⁹ GeV y factor 10, de 0,59 a 0,57 y de 1,04 a 0,71. Neutrinos medianos: 1200 y 67 eV en M41, 29 y 2,7 eV en M42, todavía demasiado. Protón: m_S²/m_f por encima de 5,5·10¹⁰ y 9,6·10¹⁰ GeV. Los conjuntos de valores son los guardados. M42 sigue primera. Para sus dos quarks up iguales hay un truco por probar (R10465).

> **Nota (integración 56, 29 de diciembre de 2026).** Registrado como R10540 a R10549. L1 y L2 se llaman **M41 y M42**. M42 es la candidata que va primera; M41 queda en reserva y M39, apartada. Ninguna tiene vacío. Repetidos `low_ky2_best.py`, `low_ky2_masses.py` y `low_ky2_m39.py`: mismos datos; de `low_ky2_split.py`, la parte sin parejas. **Visto al integrar (R10549, `low_ky2_planes.py`):** en las dos cuerdas los dos Q y los dos u de las familias iguales viven en el mismo sector torcido, el de cargas derechas (1/3, 1/3, 1/3), con un solo H_u; la tercera copia está en otro. Es la hermana de R10283, y mirar el sector de cada copia puede servir de filtro aún más barato que contar términos. **Aviso:** 31 de las 80 parejas de M42 no tienen término de masa con tres valores o menos, y se supuso que aparece con cuatro. El apartado 4 no recoge R2446 a R2448 (Astra, posterior): M40 sí lleva la parte de orden 3, con 15 valores y D = 0, a costa de tres dobletes sin masa.

Fecha: 29-12-2026. Comentario de inicio en #857. k_Y dice cuánto pesa la hipercarga frente a las otras dos fuerzas en la cuerda (en SU(5) vale 5/3). m_S es la masa de squarks y sleptones; m_f, la de gauginos y higgsinos. «Orden n» quiere decir que un término necesita al menos n valores de campos neutros delante. «Desajuste» es el mayor error en 1/α de las tres fuerzas; el límite que usamos es 0,5.

## 1. Resultado, empezando por lo que falla

1. **Ninguna cuerda pasa todas las pruebas.** Orden: L2, L1, M39.
2. **En L1 y L2 las dos familias más pesadas salen iguales.** Encanto y top reciben su masa del mismo campo, con los mismos productos de momentos. Ocurre lo mismo con extraño y fondo, y con muon y tau. Cambiar los tamaños no lo arregla. En la naturaleza el encanto pesa unas cien veces menos que el top. Es el primer obstáculo real de ambas (numerical; la igualdad de coeficientes es un argumento de simetría, heuristic).
3. **M39 con un neutrino derecho a m_S falla por los neutrinos**, no por el protón: saldrían con masas de GeV.
4. **M39, L1 y L2 necesitan gauginos ligeros.** El protón pide m_S²/m_f por encima de 10¹¹–10¹² GeV. Si todas las supercompañeras pesan lo mismo, eso contradice a las fuerzas, que piden m_S ≲ 10⁷ GeV. Con gauginos a 3 TeV y m_S entre 10⁸ y 10¹⁰ GeV se cumplen las dos cosas.
5. **Lo que mejora.** L1 y L2 tienen, cada una, un conjunto concreto de 32 valores que cumple a la vez: D = 0, ningún U(1) sobrante sobre la materia conocida, tres neutrinos de Majorana permitidos, todas las parejas con masa permitida, SU(5) oculto entero y las tres fuerzas dentro del límite con gauginos a 3 TeV.

## 2. Impuesto, deducido, contraejemplo

| Pieza | Estado | Contraejemplo o límite |
|---|---|---|
| Giro supersimétrico (1/6,1/6,1/3), retículo Niemeier menos A2, tres familias | IMPUESTO | – |
| Paridad de materia, con D = 0 | IMPUESTO | el carácter de orden 3 es la alternativa (apartado 4) |
| k_Y ≤ 1,665 en la búsqueda | IMPUESTO | el encargo pedía ≤ 1,45; ahí no sale ninguna con Majorana |
| Gauginos y higgsinos a 3 TeV, escalares a 10⁸–10¹⁰ GeV | IMPUESTO | con todo a la misma escala falla el protón o fallan las fuerzas |
| Un solo par de Higgs ligero | IMPUESTO | el término μ sale a unos 10¹³–10¹⁴ GeV y hay que cancelarlo |
| k_Y ≈ 1,44–1,46 con gauginos a 3 TeV, sin parejas | DEDUCIDO (un bucle) | – |
| k_Y = 67/45 y rotura completa de B−L | DEDUCIDO de V, Y y paridad | – |
| Dos familias pesadas iguales | DEDUCIDO en L1 y L2 | no demostrado para otras cuerdas |

## 3. Paso 1: M39 con un neutrino derecho a m_S

Se usa el conjunto X ≥ 2 de 28 campos de `low-ky`, con el tamaño propio de cada valor. X es el cuadrado del valor en las unidades de D = 0. Los coeficientes desconocidos se toman entre 1/3 y 3 (200 sorteos, semilla fija). Todo el apartado es numerical sobre estimaciones por orden.

1. **Términos que se abren.** Hay ocho N con B−L = +1. Con uno de ellos encendido, QLd aparece desde orden 0, LLe desde orden 2 y udd desde orden 2–3. No queda ningún número bariónico de reserva.
2. **Protón por esa vía: a salvo.** |C| va de 2·10⁻³⁵ a 1,1·10⁻³³ GeV⁻², frente a un límite de 3,0·10⁻³². No depende de m_S, porque el valor y el propagador se compensan. La vida media queda entre 730 y 2·10⁶ veces por encima del límite.
3. **Neutrinos: falla.** Las masas de Dirac son 45, 20 y 2,6 GeV. La de Majorana llega como mucho a m_S²/M: 3·10⁻⁸ GeV si m_S = 10⁵, y 3·10⁻⁴ GeV si m_S = 10⁷. Los neutrinos quedan con masa de GeV.
4. **Protón por la otra vía.** Las parejas extra de tipo d también generan QQQL, con o sin neutrino derecho. Hace falta m_S²/m_f ≥ 2,3·10¹¹ GeV (entre 4·10¹⁰ y 1,8·10¹² en el 90 % de los sorteos). `low-ky` no lo había mirado.
5. **Fuerzas con gauginos a 3 TeV.** El desajuste de M39 es 0 hasta m_S = 10¹⁰ GeV con un factor 10 por masa, y 0,5–0,8 con un factor 3.

**Materia fraccionaria de M39.** Los 62 estados sueltos reciben masa por orden, cerca de la escala de la cuerda. El más ligero es estable porque su carga no se puede repartir entre partículas conocidas. No se ha comparado con ningún límite experimental, porque no se ha abierto ninguna fuente.

## 4. El carácter de orden 3 o 6 (mensaje sobre R2443–R2445 de Astra)

La idea es buscar una carga discreta que prohíba udd, permita los Yukawas y deje dar masa a los neutrinos. Se razona así:

1. A orden 3, si no distingue familias, solo hay una: la que asigna al triplete de quarks 0, a u −1, a d +1, a L −1 y a e −1. Es la parte de orden 3 de la carga 3B−9L de Astra (symbolic).
2. Un carácter de orden 6 o 18 contiene siempre uno de orden 3 o 9. Si no hay de orden 3 ni 9, tampoco los hay de orden 6 ni 18.
3. **M39 no tiene ninguno**, ni de orden 3 ni de orden 9 (numerical, enumeración completa de las cargas del retículo).
4. En las listas guardadas con k_Y bajo solo aparece, con D = 0, en M40 y en (32,3,273,289,2). Deja 9 y 54 parejas sin masa. En el retículo nuevo sale en 4 de 309 contenidos, también con parejas sin masa. No sirve en ninguna.

**Comparación con R2445 en una línea:** la solución de Astra con 7/5 usa dos parejas de tipo Q. M39 no tiene ninguna: tiene 4 de tipo d, 3 tripletes neutros, 1 triplete de carga 1/3, 3 dobletes de carga 1/6 y muchos singletes fraccionarios.

## 5. Paso 2: la búsqueda

**Qué k_Y conviene** (numerical, un bucle, sin parejas):

| m_S, m_f (GeV) | 10⁷, 10⁷ | 10⁹, 10⁹ | 10⁹, 10⁶ | 10⁸, 3·10³ | 10⁹, 3·10³ | 10¹⁰, 3·10³ |
|---|---|---|---|---|---|---|
| k_Y | 1,344 | 1,319 | 1,383 | 1,437 | 1,443 | 1,450 |

Con gauginos ligeros el valor sube a 1,44–1,46 y casi no depende de m_S. Las parejas lo bajan.

**Listas guardadas.** En las de k_Y bajo sigue sin haber ninguna paridad con D = 0 y Majorana. Las nueve cuerdas con k_Y ≥ 5/3 que sí la tienen fallan en las fuerzas también con gauginos ligeros: la mejor es M38, con 1,12.

**Retículo nuevo: N(A4⁶) menos A2**, con el color en el primer A4 y el SU(5) oculto entero en el segundo:

| Paso | Quedan |
|---|---|
| V no equivalentes | 634 316 |
| Hipercargas con k_Y ≤ 1,665 y tres familias | 449 |
| Filas estudiadas / contenidos distintos | 438 / 309 |
| Con D = 0 | 173 |
| Con paridad, D = 0 y al menos dos neutrinos de Majorana | 3 |

De las 31 con k_Y < 1,45, 26 admiten D = 0 y ninguna tiene Majorana. Algunas no tienen fracciones sueltas; por ejemplo (8,0,49,70,100,8), con k_Y = 1,381.

Las tres que quedan:

- **L1:** V = (10,0,108,24,162,1), k_Y = 67/45.
- **L2:** V = (15,0,175,112,102,6), k_Y = 67/45.
- (9,0,17,160,54,6), k_Y = 47/30: ocho parejas no reciben masa. Descartada.

L1 y L2 tienen grupo oculto SU(2)×SU(5)×SU(4). Sus parejas son una de tipo d, siete tripletes neutros, un triplete de carga 1/3, dobletes de carga 1/6 y singletes fraccionarios.

## 6. Paso 3: pruebas de L1 y L2

**Romper el último U(1).** Solo lo rompen campos con carga del SU(4) oculto. Con términos del superpotencial hasta grado 5 no hay ningún conjunto válido, porque siempre queda una ecuación F con un solo término. Con grado 6 sí lo hay: los términos de seis campos la equilibran. Eso exige una cancelación entre un término cúbico y uno de grado 6 que no se ha resuelto (numerical, programa entero).

**Con ese conjunto de 32 valores** (X ≥ 1,5 en L1 y X ≥ 2 en L2). Yukawas en la escala de la cuerda, medianas de 400 sorteos de coeficientes entre 1/3 y 3:

| Prueba | L1 | L2 |
|---|---|---|
| U(1) sobrante sobre la materia conocida | ninguno | ninguno |
| Parejas con masa permitida | todas | todas |
| Desajuste con todo a 10⁷ / 10⁹ GeV (factor 10) | 0,04 / 0,59 | 0,51 / 1,04 |
| Desajuste con m_S = 10⁹, m_f = 3 TeV (factor 10 / 3) | 0 / 0,55 | 0 / 0,84 |
| m_S²/m_f mínimo por el protón (GeV), mediana | 4·10¹¹ | 1,1·10¹² |
| m_S que resulta si m_f = 3 TeV | ≳ 3·10⁷ GeV | ≳ 6·10⁷ GeV |
| Yukawas de los tres quarks u | 0,55 / **0,23** / 0,001 | 0,59 / **0,23** / 0,0008 |
| Yukawas de los tres quarks d | 0,60 / **0,24** / 0,0002 | 1,0 / **0,41** / 0,0005 |
| Yukawas de los tres leptones | 0,58 / **0,22** / 0,001 | 0,56 / **0,22** / 0,001 |
| Masas de neutrinos (eV) | 5300, 290, 0,007 | 120, 12, 10⁻⁵ |

- **Neutrinos.** Hay Majorana, pero demasiado pequeña: entre 10⁸ y 10¹⁰ GeV en L1, y entre 10¹¹ y 10¹² en L2. En L2, si todos los exponentes bajan un 30 % (valores algo mayores), salen 1,4 y 0,09 eV, con un factor de unas 15 arriba y abajo. Eso queda cerca de lo medido, pero no se ha comprobado que D = 0 permita esos tamaños. En L1 no basta: 34 eV.
- **Por qué dos familias iguales.** Regla: se toma cada término que da masa y se comparan los productos de momentos de sus campos. En los seis casos hay exactamente dos términos, con el mismo campo delante y los mismos productos. La primera corrección que los separa es del orden del 4 %. La diferencia 0,55 frente a 0,23 de la tabla viene solo del sorteo de coeficientes.
- **Mezclas.** Por la misma razón, el ángulo entre las dos familias pesadas sale grande (0,7) en vez de 0,04.

## 7. Orden final y primer obstáculo

1. **L2:** dos familias pesadas iguales. Después, la escala de neutrinos y F = 0.
2. **L1:** dos familias pesadas iguales. Además, neutrinos unas 10⁵ veces demasiado pesados.
3. **M39:** B−L solo se rompe con un neutrino derecho, y los neutrinos salen con masa de GeV.

## 8. Libro de cuentas (L2)

- **Elegidos:** retículo, V, dirección de Y, paridad, m_S, m_f, un Higgs ligero, 32 tamaños (ligados por D = 0) y un factor por grupo de parejas.
- **Reproducidos:** ninguno como predicción. Las tres fuerzas dentro de 0,5 no cuentan, porque hay más números elegidos que medidos.
- **Reservados:** ninguno.

## 9. Correcciones y límites

- **Corrección a `low-ky`:** su frase «las fuerzas solo se encuentran si m_S ≲ 10⁷ GeV» vale únicamente si todas las supercompañeras pesan lo mismo.
- **Corrección a `low-ky`:** pedir un campo neutro con |B−L| = 2 es demasiado estricto. Bastan varios campos con B−L fraccionario que sumen 2, y así ocurre en la mayoría de las cuerdas con Majorana. El filtro correcto es si las cargas permiten (L H_u)².
- **Corrección propia, dentro de esta tarea:** el redondeo de momentos a 1/72 no sirve para retículos con A4, porque aparecen quintos. Se pasó a 1/360 y se repitió la búsqueda entera, con los mismos resultados.
- **Corrección propia:** primero di por imposible romper el último U(1) en L1 y L2. Era cierto solo hasta grado 5.
- Se estudió una cuerda por contenido (309 de 438 filas) y como mucho 40 paridades en cada una.
- Solo se recorrió N(A4⁶) con el SU(5) oculto en el segundo A4. **No** se recorrieron otras colocaciones, ni el color dentro de un A5 distinto en N(A5⁴D4), ni se añadieron giros de orden 3 a M39 o M40.
- Un bucle, sin umbrales de la cuerda. Los Yukawas no se llevan a baja energía. D = 0 se exige en las cargas de Cartan. F = 0 no se ha resuelto: **no hay vacío**.
- Límite del protón: vida mayor que 2,4·10³⁴ años, usada para todos los canales; vale dentro de un factor de unas pocas unidades. La cifra viene de tareas anteriores y no se ha vuelto a abrir la fuente.

**Comprobaciones hechas:** anomalías ≤ 10⁻¹² en las cuerdas nuevas; lista de V contrastada en 200 de 200 casos; ninguna elección cortada en la búsqueda; momentos de cada término con enteros exactos; `ruff` sobre la carpeta. No se ha ejecutado pytest ni Lean.

## 10. Títulos propuestos para el registro

- **R10540** (numerical): In M39 a right-handed sneutrino value of order m_S keeps proton decay by that channel 700 or more times below the limit, but leaves GeV-scale neutrino masses; M39 fails as a base.
- **R10541** (numerical): In M39 exchange of the extra d pairs generates QQQL and needs m_S^2/m_f above about 2e11 GeV; only gauginos much lighter than scalars reconcile this with the forces.
- **R10542** (numerical): M39 has no family-blind discrete character of order 3 or 9 that allows Yukawa and Majorana terms and forbids udd, hence none of order 6 or 18.
- **R10543** (numerical): With gauginos and higgsinos at 3 TeV the one-loop k_Y without extra pairs is 1.44-1.46 for scalars from 1e8 to 1e11 GeV.
- **R10544** (numerical): On N(A4^6) minus A2 with a whole hidden SU(5) in the second A4, 309 contents with k_Y <= 1.665 are studied; 173 have D = 0 and three have a matter parity with at least two Majorana neutrinos, none below k_Y = 67/45.
- **R10545** (numerical): L1 = (10,0,108,24,162,1) and L2 = (15,0,175,112,102,6), k_Y = 67/45, each have a 32-field set with D = 0, no U(1) left on known matter, three Majorana neutrinos and all pairs massive by charges, hidden SU(5) whole.
- **R10546** (numerical): In L1 and L2 no set breaks the last U(1) without a lonely F term when W is kept to degree 5; degree 6 allows it.
- **R10547** (heuristic): In L1 and L2 the two heaviest families of up quarks, down quarks and leptons get equal Yukawa couplings at leading order, whatever the sizes of the values.
- **R10548** (numerical): On those sets the median neutrino masses are 5300 and 290 eV (L1) and 120 and 12 eV (L2), and proton decay needs m_S^2/m_f above 4e11 and 1.1e12 GeV.

Quedan libres R10549–R10559.

## 11. Siguiente paso exacto

1. **Añadir un filtro barato antes que los demás:** contar los términos de menor orden que dan masa a los quarks u y rechazar la cuerda si hay dos con los mismos productos. Se hace con `equal_families` de `low_ky2_masses.py`.
2. **Aplicarlo a las 449 filas ya guardadas y a las otras colocaciones de N(A4⁶).** Solo después, D = 0 y Majorana.
3. Resolver F = 0 en L2 no compensa mientras las dos familias pesadas sean iguales.

**Datos** (en `agents/opus-5.5-high/data/`): `low_ky2_m39.json`, `low_ky2_split.json`, `low_ky2_base.json`, `low_ky2_a4_screen.json`, `low_ky2_hits.json`, `low_ky2_best.json`, `low_ky2_masses.json`, `low_ky2_triality.json`. **Programas:** `low_ky2_*.py`.

## Nota al integrar (29 de diciembre, integración 58)

**M41 y M42 quedan apartadas.** R10545 y R10546 caen: solo se había comprobado la parte de D = 0 de las cargas. Con las condiciones de todos los generadores ocultos, el último U(1) sigue entero y prohíbe las masas de Majorana (R10642, dos códigos de la misma línea). Además D = 0 obliga a que charm y top pesen lo mismo (R10561). Las cuerdas con dos neutrinos de Majorana por cargas eran dos, no tres.

**Decisión del 4D que esta nota cambia:** ninguna de las 24 cuerdas de `forces-filter` (k_Y ≥ 5/3) se gana el próximo vacío. La nota da el motivo común en una fórmula, y esa fórmula dice que la próxima cuerda debe tener k_Y menor que 5/3. Apoya por otro camino el paso a M42 (k_Y = 67/45).

# COLOUR-24: las 24 cuerdas, con las masas que la cuerda manda

> **Nota (integración 57, 29 de diciembre de 2026).** Registrado como R10460 a R10466. **Corregido por [mass-relation.md](mass-relation.md):** (1) la relación no necesita D = 0, y las parejas de más se cancelan solo salvo sus coeficientes; (2) la tabla de μ y el consejo de bajar k_Y valen si gauginos y higgsinos pesan como squarks y sleptones; con gauginos a 3 TeV la relación pide k_Y de 1,60 a 1,70 (R10602). **Precisión:** ningún conjunto guardado tiene cargas independientes (R10640). El factor 4,4 de la sección 6 estaba también en otros informes (R10641). Repetido `colour24_identity.py`: mismos números. V (18,0,52,34,51,2) es **M43**.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10460 a R10479. Rama `opus-5.5-high/colour-24`. Una sola persona autora, sin revisar. No he resuelto ningún vacío ni construido cuerdas nuevas. **Cerrado antes de terminar**, por orden de la coordinación: lo que falta se llama «sin decidir».

**Palabras.** «Valor» = campo neutro encendido. X = tamaño al cuadrado de un valor, en unidades de la cuerda. «Orden n» = el término pide n valores. «Pareja extra» = materia de más, que puede pesar. m_S = masa común de las supercompañeras. x = 1/α en la escala de la cuerda. k_Y = peso de la hipercarga frente a las otras dos fuerzas (5/3 en SU(5)). «Fallo» = mayor error en 1/α de las tres fuerzas; se tolera 0,5. «Carga» de una masa pequeña m: l = ln(M/m)/2π, con M la escala de la cuerda; vale 0 para lo que pesa como la cuerda y crece al bajar la masa. μ = masa de la pareja de Higgs ligera. «Confinar» = que un grupo oculto encierre las partículas de carga ±1/2. M36 = V (17,0,9,54,26,1), M37 = V (17,0,33,25,24,3), M38 = V (18,0,37,63,110,3), M33 = V (18,15,22,45,56,3), M34 = V (34,3,419,254,12). «Fila n» = número en `colour24_test.py`.

## 1. Resultado

**Primero, lo que falla.**

1. **Ninguna de las 24 pasa con holgura.** Con las masas que dan los órdenes, y un factor 10 de libertad en cada una, solo una entra en el límite a m_S = 10⁹ GeV: la fila 39, hija de M31 con k_Y = 2.
2. **Esa entrada es débil.** En los puntos con un solo quark pesado, bajar el factor de 10 a 3 devuelve el fallo a entre 1,4 y 4,3. Se salvan tres puntos, pero solo porque unas parejas sin término hasta seis valores se dejaban libres. La cota de sus cargas los quita: 4,8 o más en los dos que se comprobaron.
3. **M36 y M37 no tienen solución con los grupos que confinan enteros.** D = 0 enciende valores que los términos F cúbicos prohíben. No depende de las fuerzas.
4. **Con esos grupos rotos** siguen sin pasar. M37 se queda en 0,61 y M36 en 1,82, a 10⁹ GeV. Y quedan sueltas partículas de carga ±1/2, como en M33.

**Lo que sale.**

5. **El motivo es común y cabe en una línea** (sección 2): D = 0 ata las masas de las parejas a la del Higgs. Con k_Y ≥ 5/3 y m_S ≥ 10⁹ GeV, las fuerzas piden μ por debajo de 10⁻⁴ GeV.
6. **La fila 39 enseña un truco útil.** Tiene dos quarks u con acoplo g, dos tops. Un solo valor encendido se lleva uno de ellos a una pareja pesada y queda **un** quark pesado. Conviene probarlo en M42, cuyo primer obstáculo es ese mismo.

| Enunciado | Tipo | Estado |
|---|---|---|
| Un lazo, sin umbrales de la cuerda, tolerancia 0,5; todas las supercompañeras a m_S | IMPUESTO | – |
| D = 0, hipercarga y paridad de materia enteras, ninguna U(1) de más, top cúbico | IMPUESTO | – |
| Términos F cúbicos: ninguno queda solo | IMPUESTO | necesario, no es resolver F = 0 |
| Tamaño de una masa de n valores, y factor 10 o 3 de libertad | IMPUESTO | *heuristic* desde cinco campos |
| Relación entre μ y las fuerzas (sección 2) | DEDUCIDO, con cargas independientes | *symbolic*; hipótesis de anomalías, *numerical* en las 24 |
| M36 y M37: D = 0 contra F cúbica, con los grupos que confinan enteros | DEDUCIDO | *numerical*; M37 lista completa, M36 cortada |
| Fallos de las secciones 3 y 4 | DEDUCIDO para los conjuntos hallados | *numerical* con tamaños *heuristic*; no son mínimos demostrados |
| Quitar un top con un valor en la fila 39 | DEDUCIDO | *numerical* (términos de tres campos) |
| **Contraejemplo** a «D = 0 fuerza siempre una pareja con color pesada» (lectura de M34) | | *numerical*: en M38 y en la fila 7 ninguna clase de pareja tiene que pesar por sí sola |
| **Contraejemplo** a «M36 y M37 pasan los dos filtros» | | *numerical*: pasaban con masas libres |

## 2. El motivo común

**Paso 1: qué ata D = 0.** Una masa m(a, b) = Π vᵢ respeta todas las cargas: p_a + p_b + Σ pᵢ = 0. Si las cargas de los valores encendidos son independientes, existe una función lineal λ con λ(pᵢ) = ln|vᵢ|. Entonces ln m(a, b) = −λ(p_a) − λ(p_b).

**Paso 2: sumar.** Al sumar los logaritmos de todas las masas de un grupo aparece λ aplicada a la suma de cargas de sus campos. Esa suma es la anomalía. La cuerda obliga a que sea la misma para las tres fuerzas, dividida por k: S₃ = S₂ = S_Y/k_Y = A/12. Lo he comprobado en las 24 cuerdas. (La parte exacta es de R8240; aquí se escribe en 1/α.)

**Paso 3: restar.** En la combinación en la que se cancela S desaparecen λ y los tamaños de los valores. Queda

**Σ_extra (w + y − (1 + k_Y)c)·l = −3(k_Y − 1)·l_μ + (1 + k_Y)(L_u + L_d) − (8/3 L_u + 2/3 L_d + 2 L_e)**

con y, w, c lo que suma cada pareja a las tres fuerzas y L_f la carga del producto de los tres Yukawas.

**Paso 4: comparar con lo que piden las fuerzas.** Piden que esa misma suma valga A₂ + A_Y − (1 + k_Y)A₃, sin depender de x. Las parejas extra se van y queda μ:

| k_Y | m_S = 3 TeV | 10⁷ GeV | 10⁹ GeV | 10¹¹ GeV | μ = m_S en |
|---|---|---|---|---|---|
| 7/5 | μ = 1·10¹³ GeV | 2·10⁹ | 2·10⁷ | 1·10⁵ | 1·10⁸ GeV |
| 67/45 (M42) | 2·10⁸ | 2·10⁴ | **130** | 0,8 | 6·10⁵ GeV |
| 5/3 | 280 | 0,02 | **1·10⁻⁴** | 5·10⁻⁷ | 1,1 TeV |
| 2 | 1·10⁻³ | 7·10⁻⁸ | 3·10⁻¹⁰ | 9·10⁻¹³ | 1 TeV o menos |
| 3 | 7·10⁻⁹ | 2·10⁻¹³ | 6·10⁻¹⁶ | 2·10⁻¹⁸ | 1 TeV o menos |

Los números llevan incertidumbre: con 0,5 en cada 1/α, l_μ se mueve ±1,1 para k_Y = 5/3, un factor 1000 en μ. No están los umbrales.

**Qué dice.** Una pareja de Higgs con μ ≪ m_S es posible, pero la masa de los higgsinos sería μ. Por debajo de unos 100 GeV ya se habrían visto. Así que con k_Y ≥ 5/3 un conjunto de cargas independientes no llega a m_S = 10⁹ GeV.

**Las tres salidas,** y lo que pasa con cada una:

- **Valores con una combinación neutra** (más valores que cargas). Entonces λ no existe y hay una escala libre. Tiene que alimentar parejas con color y no a las que estorban. Es lo que intenta M36: con una escala libre para cada tabla de masas el fallo baja a 0,13; con una sola escala, 1,82.
- **Coeficientes lejos de 1.** Un factor 10 a la vez en todas las masas mueve l_μ hasta 10 en M36, 8 en M37 y 12 en la fila 39. Con un factor 3 son 5, 4 y 6. Por eso todo pasa con 10 y nada con 3. **Ese factor no es prueba de nada.** Los acoplos de tres campos son exactos y no tienen esa libertad.
- **k_Y más bajo.** El factor 3(k_Y − 1) se hace pequeño y μ sube.

**Aplicado a M42,** solo como aviso: `low-ky-2` encuentra μ de 10¹³ a 10¹⁴ GeV. Con supercompañeras a la misma masa de 10⁹ GeV la relación pide unos 130 GeV; con gauginos a 3 TeV el número cambia y no lo he calculado. La cuenta se puede hacer antes de buscar valores.

## 3. Las 24 cuerdas

Controles: M34 falla para m_S ≥ 10¹⁰ con la prueba floja y ya en 10⁹ con la estricta, como en `m34-base`. M33 con su paridad guardada pierde el top, como en `m33-base`.

La prueba «floja» solo pide lo necesario; la «estricta» trata F cúbica con cuidado. Los fallos son a m_S = 10⁹ GeV con factor 10. Donde no digo más, es el mejor de los conjuntos hallados con la paridad guardada.

| Cuerda (fila) | k_Y | D = 0, F cúbica, top ligero | Prueba floja / estricta, hasta | Fallo a 10⁹ | Estado |
|---|---|---|---|---|---|
| M36 (0) | 5/3 | **no**, en las 74 paridades miradas (cortada) | – | rotos los SU(2): 1,82 | falla con confinamiento; sin decidir sin él |
| M37 (1) | 5/3 | **no**, en las 64 (completa) | – | rotos los SU(2): **0,61** | igual |
| V (18,0,42,3,123,0) (2) | 11/3 | sí | 10¹⁰ / 10¹⁰ | 8,3 | falla en lo hallado |
| M38 (3, 4) | 5/3 | sí | 10¹¹ / 10⁹; otra clase, no | 3,5 | falla en lo hallado |
| Gemela de M38, V (18,0,37,78,56,3) (5) | 5/3 | sí | no | – | falla con la paridad guardada |
| V (18,12,72,15,52,3) (6, 7) | 5/3 | sí | 10¹⁰ / 10⁹ | 3,9 | falla en lo hallado |
| M33 (8) | 5/3 | **no** | – | – | ver `m33-base` |
| V (18,15,37,30,56,3) (9) | 5/3 | **no**, 2 paridades (cortada) | – | – | falla |
| M34 (10) | 31/15 | sí | 10⁹ / no | 4,6 | ver `m34-base` |
| Hija de M30 (11) | 8/3 | sí | 10¹⁰ / 10¹⁰ | 2,6 | falla en lo hallado |
| Hija de M31 (39) | 2 | sí, en las 6 paridades | sin pasar | **0,0**, frágil | sin decidir |
| Fila 26 | 3 | sí | sin pasar | 1,1, con x = 2 | sin decidir |
| Fila 40 | 3 | sí | sin pasar | 1,4, con x = 2 | sin decidir |
| Fila 38 | 3 | sí | sin pasar | 2,0, con x = 2 | sin decidir |
| Filas 15 y 31 | 3 | sí | sin pasar | 3,0 y 3,3 | sin decidir |
| Filas 12, 13, 14, 29, 34, 37 | 8/3 a 11/3 | sí | sin pasar | 5,2 a 9,1 | sin decidir |
| Filas 20 y 42 | 3 | ningún conjunto hallado | sin pasar | – | sin decidir |

De las filas 12 a 42 solo hay una pasada corta, salvo la 39: una paridad por cuerda y de uno a tres conjuntos. Con x = 2 la cuerda está en acoplo fuerte (α = 1/2) y la cuenta a un lazo no vale.

**Por qué caen M36 y M37 con confinamiento.**

- **M36:** en la paridad guardada D = 0 obliga a encender 190 y 319, cada uno con X = 2. Uno de los términos F es justo g·v190·v319, solo, y nada hasta cinco campos lo compensa. La misma situación se da en las 74 paridades.
- **M37:** en la paridad guardada D = 0 obliga a encender 207 y 312. Los términos 72·237·312 y 73·236·312 apagan entonces 72, 73, 236 y 237. Sin ellos D = 0 no tiene solución. Las 64 paridades fallan en la misma prueba.

**Qué parejas pesan a la fuerza.** En M38 y en la fila 7, con masas de uno o dos valores: ninguna clase de pareja está obligada. Lo que falla es el conjunto. En M38 las parejas d salen demasiado pesadas; al liberar solo las d pares el fallo baja de 3,5 a 0.

## 4. Lista ordenada

**1. Fila 39, hija de M31 con k_Y = 2.** Desplazamiento (2,0) de la lista S3 de `sixth-shifts`, con 1 Q, 2 u, 9 d, 16 H y 3 e extra. Sin U(1) anómala, así que el tamaño común de los valores es libre. Oculto entero: el SU(2) que confina y un E₆. Un punto con 25 valores y x = 8:

- Fallo 0 con factor 10 y **3,4 con factor 3**. *Primer obstáculo: las fuerzas.*
- Un quark pesado: up 1, 0,008 y 4·10⁻⁵ (en unidades de g). Top y bottom en el mismo Q.
- Bottom 7·10⁻⁴ frente a tau 0,03: el bottom sale demasiado ligero.
- μ ≈ 2·10¹¹ GeV. La relación de la sección 2 pide 3·10⁻¹⁰ GeV: ahí se ve la fuerza que hace el factor 10.
- uude a orden 2 y QQQL a orden 4: protón sin proteger.

*Cómo se quita un top.* Los términos son 383·396·H359, 384·395·H359, 383·402·H357 y 384·401·H357. Hay cuatro u impares y un antiu, el 373, que toma masa con uno de los cuatro valores 368 a 371. Con el 369 encendido se va el u 401. Si el Higgs ligero es el 357, queda solo 383·402·H357.

**2. M37 con los dos SU(2) que confinan rotos.** *Primer obstáculo:* las fuerzas, 0,61 a 10⁹ GeV y 2,5 a 10¹⁰ con factor 10, y 1,7 a 10⁹ con factor 3. Si las parejas sin término conocido pesan lo que permiten sus cargas, 2,9. Después: cargas ±1/2 sueltas, QQQL a orden 3, uude a orden 4 y segundo quark u a 0,36 del top. `b-plus-l` ya vio abierto su intercambio de una pareja d. Sus 320 paridades con top cúbico están miradas; 64 pasan D = 0, F cúbica y top, en 5 clases.

**3. M36 con los SU(2) rotos.** *Primer obstáculo:* las fuerzas con una sola escala libre, 1,82. Con escalas independientes baja a 0,13, y eso es más de lo que da la cuerda. Después: top y bottom en Q distintos (V_tb casi cero) y cargas ±1/2 sueltas. A favor, uude y QQQL no aparecen hasta seis valores en el mejor conjunto.

**No propongo abrir ningún vacío con estas tres.**

## 5. Qué debe tener la próxima cuerda

1. **k_Y por debajo de 5/3.** Para supercompañeras a una sola masa, la μ de la sección 2 coincide con m_S a 6·10⁵ GeV con k_Y = 67/45 y a 1·10⁸ GeV con 7/5.
2. **La relación de la sección 2, antes que nada.** Se calcula sin valores y sin parejas: basta k_Y, m_S y μ.
3. **Un solo quark pesado, o un antiu impar que se lleve el sobrante** con un valor.
4. **Juzgar las fuerzas con factor 3, no con 10,** y poner a cada pareja la cota de sus cargas en vez de dejarla libre.

## 6. Correcciones a otras notas

- **`forces-filter`:** M36 y M37 «pasan» solo con masas libres. Con D = 0, F cúbica y confinamiento, no.
- **`m33-base`:** `m33_masses.py` y `m33_half.py` ponen a cada valor el factor 0,317·g, también al primero, que no lo lleva. Todas las masas salen 4,4 veces pequeñas a x = 24. Rehecho con sus datos: a 10⁹ GeV el fallo pasa de 5,4–11,4 a 4,5–10,2; a 10¹⁰, de 6,3–11,9 a 5,4–10,6. El veredicto sobre M33 aguanta. **La cota de R10407 no:** 2,5·10¹⁶ GeV pasa a 1,1·10¹⁷, que cumple a 10⁹ y queda al borde a 10¹⁰.
- **`m34-base`:** en `m34_colour.py` a la masa pesada le falta un factor g, próximo a 1 a x = 15. No cambia nada.

## 7. Cuentas

| | |
|---|---|
| **Elegido** | cuerda y paridad; en la fila 39, 25 valores encendidos y su tamaño común; m_S; hasta un factor 10 en cada masa |
| **Reproducido** | tres familias y las cargas (de la cuerda). Las tres fuerzas **no** cuentan: hay más libertad que datos |
| **Reservado** | masas de fermiones, protón y neutrinos: solo órdenes, sin ajustar |

## 8. Límites

- F = 0 no está resuelto. Solo exijo que ningún término cúbico quede solo.
- Los conjuntos vienen de un programa lineal entero con límite de tiempo. Que no aparezca uno mejor no demuestra que no exista.
- Los tamaños desde cinco campos son una extrapolación.
- La prueba de clases de paridad es gruesa: solo la primera de cada clase sigue adelante. En M36 he visto 400 paridades con top cúbico y la lista está cortada.
- En la relación de la sección 2, los Yukawas se toman con tan β = 10, y los conjuntos de la fila 39 tienen 25 valores para 11 cargas: ahí la relación orienta, no obliga.
- La cota por cargas es un programa real, no entero: puede dar una masa mayor que la verdadera, nunca menor, salvo coeficientes.
- En la fila 39 hay más puntos con las fuerzas dentro del límite, también con factor 3 y también a 10¹⁰ GeV, pero con dos tops iguales. Al mejor de 10¹⁰ la cota por cargas lo lleva a 7,4 con factor 10; los demás no están comprobados con ella.
- No mirado: rango de los neutrinos con masas, ni la fila 39 con factor 3 y un solo quark pesado en más paridades.

Comprobado: `ruff` limpio en los scripts nuevos; controles M33 y M34; anomalías en las 24. Sin pytest ni Lean. Scripts: `colour24_test.py`, `_parities`, `_classes`, `_sets`, `_joint`, `_high`, `_forced`, `_columns`, `_identity`. Datos: `data/colour24_*.json`.

## 9. Registro propuesto

- R10460 (*numerical*): With masses by orders, none of the 24 strings of forces-filter unifies at m_S ≥ 1e9 GeV robustly; row 39 passes with a factor 10 per mass and fails with a factor 3 when one up quark is heavy (partial search)
- R10461 (*symbolic*): D = 0 and equal anomalies tie the forces to the light Higgs mass term, independently of the extra pairs, when the values have independent charges
- R10462 (*numerical*): Higgs mass term required by R10461 against k_Y and m_S: 1e-4 GeV at k_Y = 5/3, 130 GeV at 67/45, for m_S = 1e9 GeV
- R10463 (*numerical*): M36 and M37 have no D = 0 set compatible with the cubic F terms while the groups that confine half charges stay whole (M37 complete, M36 cut)
- R10464 (*numerical*): M36 and M37 with those groups broken miss by 1.8 and 0.6 in 1/alpha at 1e9 GeV
- R10465 (*numerical*): One value removes the second heavy up quark of the k_Y = 2 daughter of M31
- R10466 (*heuristic*): Correction to R10407: the order bound on the 32 half-charged pairs of M33 is about 1.1e17 GeV
- R10467 a R10479 quedan libres.

## 10. Estados y siguiente paso

M33: descartada como base. M34: en reserva. Fila 39, M37 y M36: en reserva, en ese orden. M38, su gemela, V (18,12,72,15,52,3), V (18,0,42,3,123,0) y la fila 11: apartadas. V (18,15,37,30,56,3): apartada. El resto de filas: abiertas, sin decidir y sin prioridad.

**Siguiente paso exacto:** en M42, (a) evaluar la relación de la sección 2 con gauginos a 3 TeV y comparar con su μ; (b) mirar si un antiu impar puede llevarse uno de los dos u iguales, como el 373 en la fila 39.

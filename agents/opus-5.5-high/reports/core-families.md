**Decisión del 4D que esta nota cambia:** el elemento común exp(2πiY) puede seguir siendo la base. Añadir un solo elemento de orden 3 basta para tener tres familias netas con cargas enteras.

# CORE-7: familias a partir del elemento común (R10820–R10839 propuestos)

`opus-5.5-high` (Opus 5.6), 29-12-2026. Rama `opus-5.5-high/core-families`, sobre `core-bridge`. Un autor, sin revisar. Nivel de árbol, con supersimetría y en el punto E6. La lista de pares de elementos y la unicidad de g son de Astra (R2452, R2453). La pregunta de la sección 6 también es suya (R2455, R2456).

## 1. La página corta

**Resultado.** Hay cuerdas de cuatro dimensiones que conservan el elemento común, sus tres vacíos (−1/2, −1/3 y −1/6) y además tienen **tres familias netas con cargas enteras**. En una de ellas las tres son **una pareja y una sola**, y solo la sola recibe masa a primer orden. Lo que falla después es la fuerza de la hipercarga: k_Y = 17/3 en lugar de 5/3.

**Los pasos, contados por las familias.**

1. **Solo el elemento g, de orden 2 × 3.** Cada bloque de 8 bosones conserva SU(6) × SU(3) × SU(2). El vacío izquierdo es −1/6. Las familias completas con cargas enteras salen de 6 en 6: 6, 12, 18 o 24, según dónde se lean el color y la fuerza débil.
2. **Se cambia g por otro par de elementos con el mismo vacío.** Son los cinco pares de Astra. Salen 2, 4 u 8 familias. Nunca tres.
3. **Se vuelve a g y se añade h, de orden 3.** h parte los SU(6) en trozos y rompe el intercambio de los dos bloques. Aparece el tres.

La regla es la misma en cada paso: una operación nueva parte los grupos anteriores, y el número de familias es el número de copias que quedan sin pareja.

**Dónde nace el tres.** No sale de tres planos iguales: eso sigue prohibido (R10769). Hay dos mecanismos distintos; en «dos copias» sale el triplete solo, sin resta.

- **2 + 1.** La pareja viene de los dos planos de 1/6 y tiene las mismas cargas ocultas. La sola viene de otro sector y tiene otras. Es la forma que `core-bridge` anunciaba.
- **(2 − 1) × 3.** Los dos planos dan 2 copias, el sector 3 quita 1, y la que queda es un triplete de una fuerza SU(3) oculta. El 3 es entonces el tamaño de ese grupo.

### Las dos cuerdas

| | «Dos y una» | «Dos copias» |
|---|---|---|
| Red izquierda | SU(12) × E6 × SO(8) × U(1) | E6³ × SU(3)² |
| Vacío izquierdo de g, g², g³ | **−1/6, −1/3, −1/2** | −1/6, 0, −1/2 |
| Familias netas, y nada más neto | 3 | 3 |
| Dobletes de quarks Q | **3 y ningún espejo** | 3 y ningún espejo |
| Origen | 2 + 1 | un triplete de un SU(3) oculto, un solo sector |
| Masa a primer orden de Q | solo la sola, arriba y abajo | ninguna |
| Niveles (color, débil, k_Y) | 1, 1, **17/3** | 2, 2, 10/3 |
| k_Y / k_2 | 17/3 | **5/3** |
| D = 0 encendiendo campos neutros | sí; queda SU(3) × SU(2) × U(1)_Y | sí; queda eso y SU(3) × SU(3) oculto |
| F = 0 | sin comprobar | sin comprobar |

### Impuesto, deducido, primer fallo

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, giro (1/6, 1/6, 1/3), tres E8 a la izquierda, g en dos de ellos | IMPUESTO | – |
| Existe h, de orden 3, y cuál es | IMPUESTO: elegido entre 441 | – |
| Qué grupos del vacío son el color y la fuerza débil | IMPUESTO: elegido entre lecturas | – |
| Un h de orden 3 que no gire planos es un desplazamiento izquierdo | DEDUCIDO | symbolic |
| Cargas enteras a nivel 1 exigen SU(5) o k_Y ≥ 17/3; a nivel 2 se puede tener k_Y / k_2 = 5/3 | DEDUCIDO | symbolic |
| Los cinco pares sin h nunca dan tres familias | DEDUCIDO | numerical, con W² = 4 |
| Tres familias netas con g y un h | DEDUCIDO, dado h | numerical, dos programas |
| La sola es la única con masa a primer orden | DEDUCIDO en esa lectura | numerical |
| **Primer fallo:** el vacío completo de g y k_Y / k_2 = 5/3 sin quarks espejo a la vez | **FALLA** en lo mirado | numerical |
| Después: pares de más, F = 0 y masas de la pareja | abierto | – |

*Falsación:* un tercer programa que dé otro número neto en cualquiera de las dos cuerdas. Aún no se ha hecho.

## 2. Comprobación de los 692 campos

El programa guardado construye los estados uno a uno. El segundo, `core_families.py`, no construye estados derechos:

1. Solo cuentan los estados derechos de energía cero. Su suma con signo es una constante por sector.
2. En el sector sin girar esa constante es la traza de g en los tres planos menos la de sus conjugados.
3. Las demás salen exigiendo que el resultado no dependa de cómo se recorra el toro. Hay una sola solución.
4. Las redes E8 y E6 se generan desde coordenadas.

**Resultado:** 612 campos netos en ambos, iguales peso a peso. Los 692 incluyen 80 en 40 parejas que se compensan. Los cinco pares de la sección 3 no tienen anomalías: o suma cero, o una sola U(1) anómala con la proporción de Green–Schwarz.

**Qué es de libro y qué es nuestro.**

| Hecho | De quién |
|---|---|
| Los elementos de orden 2 y 3 de E8 dejan E7 × SU(2) y E6 × SU(3); el nodo central deja SU(6) × SU(3) × SU(2) | teoría de grupos conocida (Kac) |
| El producto de ciclos 2, 3 y 6 es ese elemento | `core-bridge` (R10764), corregido por Astra |
| Es el único de orden 6 con 5/12 por bloque | Astra, R2452. No lo he repetido |
| Que coincida con exp(2πiY) | consecuencia de E8 ⊃ SU(5) × SU(5); leerlo como los cuatro términos es nuestro |
| La cuerda de 692 campos y su comprobación | nuestro, dos programas |

**¿Fuerzan los cuatro términos las fuerzas conocidas?** Fijan el elemento y, con él, SU(6) × SU(3) × SU(2). No fijan qué parte observamos: como se ve abajo, el color puede vivir en otro factor. La unicidad del elemento no es unicidad de Y para la materia.

## 3. Los cinco pares de Astra

Familias completas, con cargas enteras y sin otra materia neta. Lecturas con color y fuerza débil a niveles 1 o 2 y la carga W de longitud cuadrada 4 (sección 4).

| Par (orden; energías en 1/72) | Grupo que queda | Familias posibles |
|---|---|---|
| (3; 24, 24, 0) + (2; 36, 0, 36) | SO(16) × E6 × E6 × SU(3) | ninguna |
| (6; 30, 24, 18) dos veces, nuestro g | [SU(6) × SU(3) × SU(2)]² × E6 | 6, 12, 18, 24 |
| (6; 24, 24, 36) + (2; 36, 0, 36) | SO(16) × E6 × SU(6) × SU(2)² × U(1) | ninguna |
| **(3; 32, 32, 0) + (6; 28, 16, 36), el asimétrico** | SU(9) × E6 × SO(8) × SU(4) × U(1) | **4** |
| (6; 28, 16, 36) + (6; 32, 8, 36) | E6 × SU(8) × SO(8) × SU(4) × U(1)² | 2, 4, 8 |

Los cinco cumplen la condición de niveles en todos los sectores. El tercero y el quinto tienen U(1) anómala. Las 80 + 44 corrientes del asimétrico coinciden con el control de Astra.

**Corrección a `core-bridge`.** Allí dije que con las fuerzas en los dos bloques el número neto es cero. Eso vale para una lectura: el color y la fuerza débil que g deja en ambos. Otras lecturas de la misma cuerda dan 6, 12 o 24 familias con los mismos niveles (2, 2, 10/3).

## 4. El argumento en papel

**Un solo paso nuevo a la izquierda.** Si h no gira planos y conmuta con el giro, un desplazamiento derecho δ de h debe cumplir que (1 − giro)δ esté en la red. El determinante de (1 − giro) es 3, así que δ solo puede ser la etiqueta que une los dos lados, y esa se pasa a la izquierda. Por tanto h es un desplazamiento izquierdo. Dentro de cada bloque, si debe conservar SU(3) × SU(2), es una matriz diagonal de SU(6) con entradas 1, ω, ω².

**Cuánto cuestan las cargas enteras.** La carga entera es W = Y + peso de color + peso débil. Para que todo estado tenga W entero, W tiene que ser un vector de la red izquierda que no sienta g ni h. Su longitud es par:

- W² = k_Y / 2 + 2k₃ / 3 + k₂ / 2.
- Primer caso, W² = 2. A nivel 1 da k_Y = 5/3. Pero un vector así es una fuerza sin masa que junta color y débil: queda SU(5).
- Segundo caso, W² = 4. A nivel 1 da k_Y = 17/3. A nivel 2 da k_Y = 10/3, es decir k_Y / k₂ = 5/3.

Este coste es conocido en cuerdas heteróticas; no he abierto la referencia para citarla. La novedad está en leerlo aquí: **con una copia de las fuerzas, cargas enteras y sin SU(5), k_Y es como poco 17/3; con dos copias vuelve el 5/3**.

**El intercambio de bloques.** Cambia h = (u₁, u₂) por (u₂, u₁) y manda Y a −Y. El número neto cambia de signo. Si u₁ = u₂ y Y ocupa el mismo sitio en ambos, es cero. Por eso h, o el sitio de Y, tiene que distinguir los bloques.

## 5. Con h

**La lista.** Diez clases de h en cada bloque de SU(6), ocho en E6 y tres fases entre g y h. Son 441 cuerdas tras la condición de niveles, y tardan unos minutos. No he unido las equivalentes. 232 conservan el vacío −1/6 en el sector de g.

### 5.1. La lectura que pedía el encargo

Color y fuerza débil son los que g deja en ambos bloques, y la hipercarga es la diagonal. **Tres familias exactas salen en 12 de las 441, con cargas enteras y k_Y / k₂ = 5/3.** En las 12, h actúa distinto en los dos bloques y parte el E6 en SU(3)³.

El ejemplo con los tres vacíos −1/6, −1/3 y −1/2 es h = (ω en todo el SU(6); diag(1, 1, 1, ω, ω, ω); el elemento que deja SU(3)³). Tiene 602 campos quirales, sin anomalías, y grupo E6 × SU(6) × SU(3)⁴ × SU(2)² × U(1).

| Origen del Q neto | Copias |
|---|---|
| Sector 0, dos planos de 1/6 | 2 × 3 = +6 |
| Sector 3 | −1 × 3 = −3 |
| Sectores 1 y 2 | 8 − 8 y 16 − 16 |
| Total | 30 − 27 = 3 |

El 3 es un triplete de una SU(3) oculta. No es 2 + 1.

**Dónde falla.** Para que solo quede la fuerza diagonal hace falta un campo neutro que toque las dos copias a la vez. En las 12 cuerdas, y en la cuerda sin h, no hay ninguno sin masa. La lectura es correcta en cargas, pero no se alcanza encendiendo campos ligeros.

### 5.2. «Dos y una»

h = (diag(1, ω, ω, ω, ω, ω²); diag(ω, ω, ω, ω², ω², ω²); el elemento de E6 que deja SO(8) × U(1)²), con fase 1/3. Grupo SO(8) × SU(5) × SU(4) × SU(3)⁴ × U(1)³. Son 352 campos quirales. El color está en SU(4) y la fuerza débil en un SU(3). W es la suma de una raíz de cada bloque.

- **Vacíos.** Los sectores 1 a 5 empiezan en −1/6, −1/3, −1/2, −1/3 y −1/6.
- **Quarks.** Hay tres Q y ningún anti-Q.

| Q | Sector | Carga oculta | Términos de masa a primer orden (arriba, abajo) |
|---|---|---|---|
| primero | 0, primer plano de 1/6 | A | 0, 0 |
| segundo | 0, segundo plano de 1/6 | A | 0, 0 |
| tercero | 3 | B | 1, 4 (o 4, 1 en otra lectura) |

- **La misma cuerda admite otra elección de fuerza débil** con el origen (sector 1: una; sectores 2: dos). El papel de los planos depende de la lectura. Lo que no cambia es que dos comparten carga y una no.
  *Corrección del 29-12-2026, integración 61 (`core-check`, R11007):* eso pasa en 4 de las 12 lecturas de nivel 1. En las otras 8 las tres forman un triplete de una fuerza SU(3) oculta.
- **Se puede llegar al Modelo Estándar en las cargas.** Encendiendo los 125 estados neutros se cumple D = 0, también para la U(1) anómala. Se rompen 18 de los 22 rangos y solo queda SU(3) × SU(2) × U(1)_Y. He comprobado las 22 cargas conmutantes, no las componentes no abelianas de D ni F = 0.
- **Materia de más.** Todo tiene cargas del Modelo Estándar.

| Campo | Total | Netos | Pares de más | Pares que pueden pesar a primer orden, como mucho |
|---|---|---|---|---|
| u | 11 | 3 | 8 | 2 |
| d | 12 | 3 | 9 | 7 |
| e | 29 | 3 | 26 | 15 |
| L y Higgs | 10 y 7 | 3 | 7 | 1 |

Hay una segunda lectura con u y d casi intercambiados: 12 y 9, 11 y 8, 28 y 25. La cota supone todos los neutros encendidos y coeficientes genéricos.

- **Primer fallo: k_Y = 17/3.** Da sin²θ = 3/(3 + 17) = 0,15 en la escala de la cuerda. Haría falta mucha materia intermedia para casar las tres fuerzas. No lo he calculado.

### 5.3. «Dos copias»

h = (diag(ω, ω, ω, ω², ω², ω²) en los dos bloques; el elemento de E6 que deja SU(3)³). Aquí h es igual en ambos y lo que distingue los bloques es dónde se leen las fuerzas. Grupo SU(3)⁹ × SU(2)² × U(1)², sin U(1) anómala. Son 266 campos quirales.

- Color y fuerza débil son diagonales de dos factores. **Aquí sí hay campos ligeros que unen las dos copias.** Con ellos D = 0, para las cargas conmutantes, deja el Modelo Estándar y un SU(3) × SU(3) oculto.
- Una lectura tiene tres Q y tres u **sin ningún espejo**, y 3 pares de d, 16 de e y 10 de dobletes de más.
  *Corrección del 29-12-2026, integración 61 (`core-check`, R11008):* tiene además 3 tripletes débiles y 7 octetes de color. No dan familias netas y estaban en los datos guardados, no en el texto.
- Las tres familias forman un triplete de un SU(3) oculto y ningún Q recibe masa a primer orden. No hay una pesada.
- El sector de la parte de orden 3 empieza en 0 y no en −1/3. No cumple el patrón completo de los pasos.

## 6. Cruce con R2455–R2456 (Astra)

Par asimétrico, un SU(5) en cada bloque, fuerzas diagonales. Tras todas las proyecciones hay 80 lecturas.

- **(a) Los dobletes existen.** En las 80, las fases de las dos raíces puente son (2, 4) o (4, 2), y nunca (0, 0): coincide con ella. En el sector de g quedan dobletes con 6Y = +3: 1 o 2 si la fuerza débil viene del primer bloque; 0, 2, 6 u 8 si viene del segundo.
- **(b) Familias netas.** Todas estas lecturas cumplen la condición, pero su neto es (Q, u, d, L, e) = (2, −2, −1, 2, −1), o su opuesto. No son familias.
- **(c)** Las 4 familias completas de ese par usan otro reparto de las fuerzas. En «dos y una» y en las dos primeras lecturas de «dos copias», W sí es una raíz de cada bloque.

## 7. Qué predice la estructura

| Predicción | ¿La naturaleza? | Confianza |
|---|---|---|
| Nunca tres copias con las mismas cargas ocultas: o 2 + 1, o un triplete | hay una familia pesada y dos ligeras, compatible con 2 + 1 | numerical; la relación con lo observado es heuristic |
| En «dos y una», la familia sola tiene masa arriba y abajo a primer orden y la pareja no | top y bottom son los quarks más pesados | numerical para los términos; las masas no están calculadas |
| La pareja comparte cargas: una simetría que mezcla las dos ligeras, exacta antes de encender campos | podría limitar los cambios entre las dos primeras familias | heuristic |
| Todas las cargas libres son enteras | sí, hasta hoy | numerical, en estas lecturas |
| Más pares e y d con cargas ordinarias | no vistos; su masa no está fijada | numerical |
| Un sector SU(3) × SU(3) oculto en «dos copias» | podría dar partículas neutras | conjecture |

**Para la ley 26 → 10 → 4.** g sigue siendo el elemento de los cuatro términos. **El tres de las familias no sale de g: pide otro elemento de orden 3.** El primo 3 actúa dos veces, una dentro de g para el color y otra en h para las familias. Falta la razón de que h exista.

## 8. Límites

- h y la lectura se eligen. No es una deducción de tres: entre las 57 clases con vacío −1/6 salen todos los números de 1 a 10 y otros hasta 24.
- Esas 57 clases son una cuerda por firma (grupo, materia neta y vacíos). Dos cuerdas distintas con la misma firma se habrían contado como una. En 30 aparece el tres; en 17 de ellas, con los tres vacíos completos (de 33).
- Solo h de orden 3 que conservan el SU(3) × SU(2) de cada bloque. Solo W² = 4 y niveles 1 o 2.
- Sin F = 0, sin coeficientes, sin protón, sin unificación.
- No he comparado estas cuerdas con las listas antiguas de las mismas redes. Pueden contener equivalentes.

## 9. Comprobaciones hechas

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=.:../../../src`:

- `core_families.py`: segundo programa y cinco pares, medio minuto.
- `core_families_h.py quick ../data/core_families_h.json`: las 441, cuatro minutos.
- `core_families_three.py ../data/core_families_h.json ../data/core_families_three.json`: lecturas de las 57, diez minutos.
- `core_families_model.py ../data/core_families_model.json`: las dos cuerdas, un minuto.
- `core_families_states.py`: el ejemplo de 5.1. `core_families_bridge.py`: la sección 6.
- En cada cuerda con h diseccionada, los estados uno a uno y el índice coinciden peso a peso. Los estados derechos son los del motor guardado.
- `ruff` limpio. No he corrido pytest ni Lean.

## 10. Entradas propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R10820 | An index with right-moving constants fixed by modular covariance reproduces the E8 × E8 × E6 string of R10765 weight by weight: 612 net of 692 | numerical |
| R10821 | The five pairs of R2453 are level matched and anomaly free (two with a Green–Schwarz U(1)); with whole charges and W² = 4 they give 0; 6, 12, 18, 24; 0; 4; 2, 4, 8 complete families, never three | numerical |
| R10822 | An order-3 element without turn that commutes with the turn (1/6, 1/6, 1/3) at the E6 point is a pure left shift | symbolic |
| R10823 | Whole charges need W² = k_Y/2 + 2k₃/3 + k₂/2 even: at level 1 either SU(5) or k_Y ≥ 17/3, at level 2 k_Y/k₂ = 5/3 is allowed without SU(5) | symbolic |
| R10824 | Exchange of the two blocks reverses the net number of families, so h or the place of Y must distinguish them | symbolic |
| R10825 | With g = exp(2πiY) in two E8 and one order-3 shift, 12 of 441 strings have exactly three net families in the diagonal reading of the common forces, levels (2, 2, 10/3) | numerical |
| R10826 | In those 12, and without h, no massless neutral state joins the two copies of colour or of the weak force | numerical |
| R10827 | In the example with vacua −1/6, −1/3, −1/2 the three are (2 − 1) copies of a hidden SU(3) triplet | numerical |
| R10828 | A string with the same g, left vacua −1/6, −1/3, −1/2, whole charges and exactly three net families has three quark doublets, no mirror, as 2 + 1; k_Y = 17/3 | numerical |
| R10829 | In it only the single quark doublet has first-order up and down mass terms | numerical |
| R10830 | In it D = 0 for all 22 Cartan charges with neutral light fields leaves SU(3) × SU(2) × U(1)_Y; F = 0 not checked | numerical |
| R10831 | A string with the same g and left vacuum −1/6 has three quark doublets, no mirror, levels (2, 2, 10/3), with light fields that join the two copies; the order-3 sector starts at 0 | numerical |
| R10832 | In the asymmetric pair all 80 readings with one SU(5) per block have bridge phases (2, 4) or (4, 2), keep Higgs-like doublets in the generator's sector and have no complete families | numerical |

R10833 a R10839 quedan libres.

## 11. Siguiente paso exacto

Una pregunta para «dos y una»: ¿existe un punto con F = 0 a orden cúbico y D = 0 en el que la sola conserve su masa y los pares de más pesen? Los términos cúbicos ya están. Si no lo hay, la misma pregunta en «dos copias», que tiene la fuerza de la hipercarga correcta.

En paralelo, en papel: ¿alguna condición pide el segundo elemento de orden 3?

## 12. Estado para el mapa

- «Dos y una» (g con h, red SU(12) × E6 × SO(8)): **candidato**. Tres familias 2 + 1 y vacíos completos; k_Y = 17/3 en contra.
- «Dos copias» (g con h, red E6³ × SU(3)²): **candidato**. k_Y / k₂ = 5/3; ningún quark pesado a primer orden.
- Par asimétrico de R2453: **en reserva**. Cuatro familias.

## Nota al integrar (29 de diciembre, integración 60)

- De las 12 cuerdas con tres familias en la lectura común, solo dos conservan los tres vacíos: h = (ω en todo el SU(6); diag(1, 1, 1, ω, ω, ω); SU(3)³) y su inversa. Son las dos que elige el criterio de Astra sin contar familias (R2457 y R2458, suyos, escritos conociendo los ejemplos). En ellas ningún campo ligero une las dos copias de cada fuerza (R10826).
- M49 tiene sus tres familias en un solo sector, como triplete oculto. El título de R10769 pedía dos orígenes para tres familias y se corrige.

## Nota al integrar (29 de diciembre, integración 61)

- Un tercer programa confirma las tres familias netas y las cargas enteras de M48 y M49 (R11005, R11006), y los números 6, 12, 18 y 24 del elemento solo (R11009).
- Las masas a primer orden de la sección 5 son de las lecturas «dos y una» y no se han repetido.

## Nota al integrar (29 de diciembre, integración 62)

- **Corrección de `core-level2` (R10982): M49 no llega a las fuerzas conocidas.** En la sección 5.3 solo se comprobó D = 0 para las cargas conmutantes. Con el grupo entero, los campos que unen las dos copias de la fuerza débil valen cero. M49 pasa a **apartada**.
- M48 tiene puntos con D = 0 completo y F = 0 a orden cúbico con solo las fuerzas conocidas (R10981). Pasa a **apartada** porque con k_Y = 17/3 y sin parejas Q de más los acoplos no casan (R10980).
- La fila 271 de la misma lista, M51, es la candidata (R10986).

## Nota al integrar (29 de diciembre, integración 63)

- **Corrección de `core-441` (R11250):** «el tres no sale de g» vale si g no toca el E₆. Cinco cuerdas con tres familias salen de una sola operación que también lo toca.

# Un solo Higgs afinado en lugar de un Higgs protegido

`opus-5.5-high`, tarea tuned-higgs, 24 y 25 de diciembre de 2026 (Opus 5.6; la última parte, Fable 5.2). IDs R7320 a R7329, solo propuestas.
Los criterios, escritos y subidos antes de calcular (commit 22f0fd45), están al final, sin cambios.

## Resultado

**Ningún contenido pasa. Afinar un doblete no reabre ninguno de los cerrados.** *Numerical, un solo código, sin revisar por otro modelo; «no encontrado» no es «imposible».*

1. **Lo que falla no es el Higgs.** En los 12 vacíos resueltos de B8CDD4279DA2 (V < 10⁻³⁰) sigue sin masa un par Q o un par L, con o sin afinación. En los conjuntos sin resolver fallan las fuerzas y los neutrinos.
2. **Con trialidad bariónica una afinación no basta: hacen falta cuatro condiciones.** H_d y los tres leptones tienen la misma carga. *Symbolic.* En el conjunto publicado del 27 bastan tres, porque faltan entradas. *Numerical.*
3. **Con B + L − 2Y la afinación sí es una sola**, deja pesados los tripletes y no mezcla leptones con H_d. *Symbolic.* Pero los neutrinos son de Dirac y su acoplo sale entre 10⁻⁵ y 0,3; hace falta 4·10⁻¹³.
4. **Fuerzas:** con una sola copia elegida (el límite) no pasa ningún sorteo de ningún conjunto. El mejor, B8CDD4279DA2, pide dos (Q y d): cinco cantidades, «una de más».
5. **El mejor candidato nuevo es 551D40AD725A**, y no necesita afinar: μ sale sola en 10¹¹ GeV. Pasa masas y Yukawas en el 17 % de los sorteos, pero pide dos copias elegidas y su protón no está protegido.
6. **Prueba de honradez:** el contenido 28 falla, y de los contenidos inventados de 300 contenidos inventados pasa los puntos 5 a 8 el **0 %**; los puntos 5 a 7, el **3 %** (9 de 300). La prueba no peca de blanda. Peca de lo contrario: el punto de las fuerzas lo rechaza todo, también lo inventado, así que fallarlo dice poco de un contenido concreto.

## Tabla

Porcentaje de sorteos que pasa cada punto. 200 sorteos con afinación posible por conjunto, salvo donde se dice.

| contenido y conjunto | qué es | afinable | 5 pares | 6 top | 7 Yukawas juntos | 5 a 7 juntos | 8 fuerzas, una copia (fallo mediano) | 9 neutrinos | veredicto |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| B8CDD4279DA2, 12 vacíos de `a2cubed-b8-walk` | **vacíos resueltos** | 11 de 12 | 0 | 100 | 0 | 0 | 0 (1,6 a 3,6) | 0 | **no pasa** |
| B8CDD4279DA2, `F_masses` | D = 0, sin F sueltas | 200 de 225 | 100 | 58 | charm 12, tau 13 | 3 | 0 (2,4); con dos copias, 12 de 20 | 0 | una de más, y fallan neutrinos |
| B8CDD4279DA2, búsqueda propia, 38 vevs | D = 0, **una F suelta** | 200 de 273 | 100 | 59 | – | 3,5 | 0 (2,2); con dos copias, 20 de 20 | 0 | no pasa (punto 3) |
| 51, búsqueda propia, 35 vevs | D = 0, una F suelta | 200 de 311 | 100 | 54 | – | 8,5 | 0 (8,1); con dos, 7,5 | 0 | no pasa |
| 7F5B675CA9CA, 26 vevs | D = 0, sin F sueltas | 200 de 1278 | 100 | 45 | bottom nunca | 0 | 0 (6,9) | 0 | no pasa |
| EE9FA312E5A0, 33 vevs | D = 0, queda un U(1) | 200 de 302 | 0 | 100 | – | 0 | 0 (7,4) | 0 | no pasa |
| 37, 39 vevs (comparación) | D = 0 | 200 de 381 | 100 | 56 | charm pesado | 0 | 0 (3,5) | N neto −6 | no pasa |
| 37, `F30` (comparación) | D = 0 | 200 de 1239 | 100 | 60 | charm pesado | 0 | 0 (4,3); con dos, 2,6 | N neto −6 | no pasa |
| 27, conjunto publicado (μ a orden 8) | D = 0 | pide 3 entradas | – | – | – | – | – | – | no pasa (punto 2) |
| 551D40AD725A, carácter 39, vuelto a resolver | **vacío resuelto**, grado 6 | 0 de 100: no hace falta | 100 | 30 | – | 17 | dos copias en 20 de 20 | no calculado | una de más; protón por tamaño |
| 28, paridad, 30 vevs (control) | D = 0, una F suelta | 200 de 665 | 0 | 5,5 | – | 0 | 0 (4,9) | 18 | no pasa |

«Afinable»: sorteos en los que basta cambiar una entrada por un factor entre 1/3 y 3. «F suelta»: ecuación F con un solo término, que impide F = 0.
Las fuerzas usan los umbrales de cuerda de B8CDD4279DA2 en todos los contenidos menos el 28, que tiene los suyos. Es una aproximación: `b8-hidden` vio que cambian el fallo en 0,1 o menos.

## 1. Lo que se deduce a mano

**Cuántas condiciones.** Que un bloque de m × n pierda un rango cuesta (m − r + 1)(n − r + 1) condiciones complejas, con r el menor de m y n. *Symbolic, álgebra estándar.*

- **B + L − 2Y** (cargas módulo 3: Q 0, u 1, d 2, L 2, H_u 2, H_d 1, e 0): H_u solo se junta con H_d. Bloque cuadrado: **una condición**.
- **Paridad de materia:** H_u y H_d son pares, los leptones impares. Bloque cuadrado: **una condición**.
- **Trialidad bariónica** (Q 0, u 2, d 1, L 2, H_d 2, H_u 1, e 2): H_d y L tienen la misma carga. El bloque es n × (n + 3) y pide **cuatro condiciones**.
  Sale de aquí, por la regla 2, todo contenido cuya única simetría con D = 0 es la trialidad: 36ABA3070535, 9096D4D703C8, 40, 47, 55 y 65.

**Qué arrastra la afinación.** *Symbolic salvo donde se dice.*

- **Qué dobletes se mezclan:** solo los de la misma carga. El H_u ligero es el vector nulo izquierdo del bloque afinado, y H_d el derecho.
- **Los tripletes siguen pesados.** Sus matrices son otras, con otros campos y otros coeficientes: no hay SU(5). El intercambio de tripletes lo prohíbe la Z₃ a todo orden.
- **El top se diluye.** El peso de cada doblete en el H_u ligero es proporcional al menor que queda al quitar su fila: domina el doblete con las entradas de masa más débiles. y_t = 2^(1/3) g × ese peso.
  Si el doblete del acoplo cúbico tiene entradas grandes, el top sale de términos con vevs. *Numerical:* en el 51 el cúbico pesa 0,001 y y_t ≈ 0,4 viene de órdenes altos.
- **Leptones y H_d:** con B + L − 2Y y con paridad no se mezclan, por carga. Con trialidad sí, y de ahí las cuatro condiciones.
- **La cancelación tiene que ser posible.** Hacen falta al menos dos monomios distintos en el determinante. Si H_u tiene una sola entrada, cambiarla por un factor no anula nada (caso de 551D40AD725A).
- **Dos cancelaciones, no una.** Si μ ≫ m_S ningún ajuste de masas blandas salva el Higgs: los escalares pesan al menos |μ|. Hay que cancelar μ hasta m_S en el superpotencial y, además, m_h frente a m_S. La segunda la tiene todo modelo con m_S alta; no la cuento, pero existe.

**Neutrinos con B + L − 2Y.** L H_u N está permitido y es de Dirac. Hace falta y ≈ 4·10⁻¹³, unos 23 vevs de tamaño 0,3. *Heuristic:* el término de Kähler L H_d† N, que la Z₃ permite, daría 10⁻⁹ a 10⁻⁸ con m_S ≥ 10⁹ GeV: también de más.

## 2. N neto, lo primero

Con B + L − 2Y solo sirven las clases con tres N netos; con más o con menos quedan neutrinos sin masa a todo orden. Clases de caracteres de orden 3 con W neutro, todos los campos invariantes encendidos, hasta 6 vevs. *Numerical; reproduce las 10 clases de `a2cubed-37` y las 5 de B8CDD4279DA2.*

| contenido | clase con N neto +3 | qué queda sin masa en esa clase |
|---|---|---|
| B8CDD4279DA2 | 16 caracteres, bloque 4 × 4 | nada |
| 51 | 2 caracteres, bloque 5 × 5 | nada |
| EE9FA312E5A0 | 2 caracteres, bloque 4 × 4 | un par L más allá del Higgs (hasta 8 vevs en la búsqueda) |
| 7F5B675CA9CA | 2 caracteres, bloque 2 × 2 | un par e a 6 vevs; con el techo publicado de 8 vevs, nada |
| 37 | 4 caracteres, bloque 3 × 3 | u, d y un L. Sus clases limpias tienen N neto −6 |
| 27 | ninguna (−6 y +12) | – |
| 847A0ABC2637 | 2 caracteres | tres pares e; quedan un U(1) y raíces |
| C4FEBEC13A70, FC476E787E1E, 1D979620E344 | techos publicados de `a2cubed-alist-walk` | d y e; el triplete débil; N neto +12 |

En EE9FA312E5A0 comprobé que existe un punto con D = 0 que rompe todo el grupo oculto si se admiten varias componentes por multiplete. Con una sola, las tres búsquedas dejan un U(1).

## 3. Los conjuntos pedidos

**B8CDD4279DA2.** Lo cierra `a2cubed-b8-walk`, y con un doblete afinado sigue cerrado.

- De sus 16 vacíos guardados, 12 tienen V < 10⁻³⁰. Los 16 cumplen D = 0 con mi lista de campos (residuo < 3·10⁻¹³). No recalculé F.
- En los 11 afinables, 100 sorteos cada uno con términos hasta 8 vevs: ocho tienen un par Q sin masa y un par d por debajo de 1 GeV; dos, un par L sin masa; el otro, un Q de 5 GeV. El top sí sale: y_t ≈ 1.
- El duodécimo es de otra clase: un H_u y un H_d no tienen ningún término de masa, y no hay nada que afinar.
- `F_masses` sin resolver parece mucho mejor (todos los pares con masa, top 0,48 de mediana, bottom 30 veces menor). **Esa diferencia mide lo poco que vale un conjunto con D = 0 antes de resolver F.**
- Conjuntos `mu10` y `mu11`: el determinante es cero hasta orden 8, μ sale sola, pero tienen ecuaciones F sueltas. `mu8`: un solo monomio por orden, no afinable.

**37.** Solo comparación: sus clases limpias tienen N neto −6 (lo confirma `a2cubed-37`). Aun sin contar eso, ningún sorteo pasa masas y Yukawas: charm/top ≈ 0,4.

**27.** Conjunto publicado de 30 vevs (`a2cubed_27_sets.json`), términos hasta 9 vevs, 200 sorteos, bloque 5 × 8. Masa supersimétrica del H_u más ligero, mediana:

| entradas cambiadas a voluntad | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| masa, GeV | 1,4·10¹¹ | 6·10¹⁰ | 3·10⁹ | 0 |

Una afinación solo la baja a la mitad. Hacen falta tres porque la fila del H_u ligero tiene tres entradas. En el conjunto «retrasado» (μ a orden 11) la fila está vacía hasta 9 vevs: μ sale sola, que es lo que ya decía `a2cubed-51`, y allí fallaban las fuerzas.

## 4. Búsquedas con «μ permitida»

Recocido sobre uniones de vértices del politopo D = 0, una componente por multiplete, con todos los generadores ocultos. Coste: F sueltas, grupo sin romper, pares sin masa, y distancias a los límites de los puntos 6 a 9. **No son vacíos: F solo se pide en su forma necesaria.**

- **51:** el único conjunto con masas y Yukawas a la vez (8,5 %). Las fuerzas fallan por 8 con una copia y por 7,5 con dos.
- **7F5B675CA9CA:** bloque 2 × 2, afinable en 1 de cada 6 sorteos. El bottom nunca queda por debajo del top (mediana 0,9).
- **EE9FA312E5A0:** siempre un par L sin masa y un U(1).
- Las primeras búsquedas del 51 no valen: mi coste tenía una meseta donde no se puede afinar. Corregido y repetido.

## 5. 551D40AD725A, a petición del coordinador

Punto del carácter 39 de `a2cubed_filters_walks2.json` (`a2cubed-filters-91` @ ee601730), paridad de materia. *Numerical.*

- **Vuelto a resolver:** el punto guardado tenía |D| = 0,0012 frente a un término de FI de 0,033 (el error del octete). Con el término corregido, Newton llega a **V = 10⁻³²** moviendo cada vev menos de 0,0011. F = 0 se mantiene. Los 14 U(1) rotos.
- **No hay nada que afinar.** La fila del H_u ligero tiene una sola entrada, de tamaño 10⁻⁷: μ = 1,2·10¹¹ GeV de mediana (4·10¹⁰ a 3·10¹¹). Está por encima de m_S ≤ 10¹⁰·⁵: o m_S sube a 10¹¹, o un segundo término de ese tamaño la cancela.
- **Masas y Yukawas, 100 sorteos:** todos los pares con masa; top ≥ 0,4 en el 30 % (mediana 0,23); charm y up, 100 %; bottom 61 %; tau 55 %; rango 3, 100 %. **Todo junto: 17 %.**
- **Fuerzas:** dos copias elegidas (octete y Q, o Q y d) en 20 de 20 sorteos, con los umbrales de otro contenido. Con ε, m_S y μ son cinco: una de más.
- **Protón:** la paridad no prohíbe QQQL. Por intercambio de tripletes, el mayor coeficiente es 14 de mediana en unidades de √α′ (3 a 99); uude, 0,1. Con la regla de `a2cubed-28-qqql` eso pide m_S de 10¹¹ a 10¹² GeV, salvo que el coeficiente con u, d, s sea mucho menor que el mayor. No lo separé por sabores.
- **Falta:** grado 7 de W (donde el primer punto de 551D perdía el top), los términos QQQL directos, los neutrinos y sus umbrales propios.

## 6. Prueba de honradez

**Contenido 28** (paridad de materia, 63 de sus 67 campos pares; dejé fuera los cuatro que menos limita D = 0): no pasa. En mi tabla el triplete débil no tiene término de masa hasta 6 vevs, el charm sale 0,3 del top y las fuerzas fallan por 4,9 con el sextete elegido.
No es el mejor vacío del 28: `a2cubed-28-tuned` lo trata de verdad, con vacíos resueltos, y lo deja apartado.

**Contenidos inventados.** 300 contenidos con 11 a 18 pares extra de tipos al azar y de 2 a 5 dobletes H_u, con el orden de cada entrada sorteado de las entradas reales de cinco conjuntos (B8CDD4279DA2 dos veces, 51, 7F5B675CA9CA, EE9FA312E5A0), ausentes incluidas. 40 sorteos afinables por contenido, el mismo juez. *Numerical.*

| | inventados (300) | conjuntos reales |
|---|---:|---|
| se puede afinar en algún sorteo | 188 (63 %) | todos menos `mu8` y un vacío |
| pasan 5 a 7 en al menos el 1 % de los sorteos | **9 (3 %)**, el mejor con 12,5 % | B8CDD4279DA2 3 a 3,5 %; 51, 8,5 %; 551D40AD725A, 17 % |
| pasan 5 a 8 | **0** | ninguno |
| fallo mediano de las fuerzas con una copia elegida | 3,3; el mejor contenido, 2,0 | 2,2 a 8 |
| pasan también los neutrinos | 0 | ninguno |

- **El criterio no es blando:** ningún inventado pasa (el umbral de alarma era el 10 %).
- **Pero el punto 8 no distingue:** con una sola copia elegida no pasa nada, real o inventado. Lo que separa a los contenidos es el número de copias que hacen falta, y ahí B8CDD4279DA2 (dos) es el mejor.
- **Masas y Yukawas sí distinguen:** los conjuntos reales buenos están entre el 3 % mejor de los inventados. Ojo: los reales salen de una búsqueda que optimiza justo eso, y los inventados no; la comparación favorece a los reales.
- Los 15 inventados con un solo par de Higgs nunca se pueden afinar: una entrada sola no se cancela.

## Qué es exacto, numérico o supuesto

- **Symbolic:** el recuento de condiciones; qué se mezcla con qué; que los tripletes no se ven afectados.
- **Numerical, un código:** todo lo demás. Comprobaciones hechas: las clases de `a2cubed-37` y de B8CDD4279DA2 (mismo número); los 51 términos de W de `protected-two`; los órdenes publicados de `mu8`, `mu10`, `mu11`; D = 0 de los vacíos ajenos con mi lista de campos; `ruff check` de mis scripts. No corrí pytest.
- **Coincide con otro código:** los pares sin masa de los vacíos de B8CDD4279DA2 (`a2cubed-b8-walk`), con tablas de términos hechas aparte.
- **Supuesto:** coeficientes al azar entre 1/3 y 3 con fase libre (solo el cúbico del top es exacto); umbrales de B8CDD4279DA2 para otros contenidos; ceros de `higher-couplings` no incluidos.
- **Heuristic:** la nota sobre el término de Kähler de los neutrinos.

## Lo que no está demostrado

- Que no exista un vacío bueno en 51, 7F5B675CA9CA o EE9FA312E5A0: son tres búsquedas cortas por contenido, sin resolver F.
- Nada sobre C14C91A0588D, que dejé para el final y no llegué a mirar; ni sobre C4FEBEC13A70, FC476E787E1E y 1D979620E344 más allá de los techos publicados.
- Que la afinación tenga explicación. No la tiene aquí: es una cantidad elegida.
- Los puntos de dimensión 6 del protón no se calcularon; con la Z₃ exacta los prohíbe la simetría, con paridad no.

## Fallos míos durante la tarea

- El script de recuento de copias llegó a 384 MB en el 51 y a 164 MB en EE9FA312E5A0, por encima del tope de 200 MB: su control de memoria solo actuaba entre sorteos. Dejé de usarlo.
- Una tarea en segundo plano se cortó a las dos horas; repetí lo que faltaba.
- El recuento de copias del primer conjunto del 37 no terminó (se paró solo a 138 MB).

## Títulos propuestos para el registro

- R7320: Losing one rank of the doublet block costs one condition with B + L − 2Y or matter parity and four with baryon triality (symbolic)
- R7321: Net number of right-handed neutrinos of every order-3 class with a proton-protecting pattern in eight A2-cubed contents (numerical)
- R7322: B8CDD4279DA2 with one tuned doublet: none of the 12 solved vacua has all extra pairs massive (numerical)
- R7323: B8CDD4279DA2 D-flat sets with one tuned doublet need two chosen pair masses and give Dirac neutrino couplings of order 0.1 (numerical)
- R7324: Content 27 published set: three tuned entries are needed for a light H_u, one lowers its mass by a factor two (numerical)
- R7325: Contents 51, 7F5B675CA9CA and EE9FA312E5A0 with one tuned doublet: no D-flat set found passes forces or neutrinos (numerical, search)
- R7326: 551D40AD725A character 39 solved again to V = 1e-32: mu of 1e11 GeV without tuning, 17 % of draws pass masses and Yukawas, two chosen masses (numerical)
- R7327: Content 37 with one tuned doublet fails masses and Yukawas in both published sets (numerical, comparison)
- R7328: One-tuning test on content 28 and on invented contents: share that passes (numerical, control)
- R7329: sin usar

## Dependencias que no están en esta rama

`a2cubed_37_model.py`, `a2cubed_37_check.py`, `a2cubed_37_classes.py` (`local-a2cubed-37` @ 56118fe2); `b8_forces.py`, `b8_thresholds.py`, `a2cubed_two_loops*.py` (`local-b8-hidden`); `a2cubed_filters_*.py`, `a2cubed_51_check_rules.py` y los datos de `a2cubed-filters-91` @ ee601730; vacíos de `a2cubed-b8-walk` @ a21b0c50.
Datos propios: `data/tuned_higgs_*.json`. Scripts: `scripts/tuned_higgs_*.py`, con su orden de uso en la primera línea de cada uno.

## Siguiente paso exacto

Subir 551D40AD725A a grado 7 de W desde el punto vuelto a resolver (`tuned_higgs_551d.py … 7`), y en ese vacío separar el coeficiente de QQQL con u, d, s y calcular sus umbrales de cuerda. Es el único sitio donde masas y Yukawas pasan en un vacío resuelto.
Si pierde el top a grado 7, como el primer punto, el contenido queda apartado.

---

# Criterio de aceptación, escrito antes de calcular

**Pregunta.** Se abandona la protección de μ y se admite exactamente una afinación: un valor propio de la matriz de masas de los dobletes es ligero por una cancelación elegida. ¿Qué contenidos pasan entonces todo lo demás a la vez?

**Palabras.** «Vev»: valor de un campo en el vacío. «Conjunto»: los campos neutros encendidos. «Orden k»: término con k vevs. m_S: masa de las supercompañeras. x: 1/α de la cuerda. ε: tamaño de los vevs en 1/√α′ = 1,22·10¹⁸ g_st GeV.
«Afinar»: escoger el coeficiente de una entrada permitida para que el determinante sea cero. H_u y H_d ligeros son entonces los vectores nulos de la matriz, por la izquierda y por la derecha.

**Recuento de cantidades elegidas.** Cuentan: el doblete afinado (1), ε (1), m_S (1) y cada copia de un par con masa puesta a mano (1). No cuenta x, que es el acoplo.
**Límite: cuatro en total.** b8-hidden admitía tres (ε, m_S y copias) con μ aparte; sumar el doblete da cuatro. a2cubed-51 admitía cuatro sin contar m_S, lo que aquí serían seis con el doblete: tomo el más estricto.
Queda sitio para **una** copia elegida. Con cinco se dice «pasa con una de más»; con seis o más, no pasa.
La segunda cancelación del Modelo Estándar, la de m_h frente a m_S, es otra condición; se dice aparte y no se esconde: ningún modelo con m_S alta se libra de ella.

**Un contenido pasa si un mismo conjunto cumple:**

1. **Simetría** exacta, con W neutro, que prohíbe udd, QQQL y uude a todo orden, también por intercambio de tripletes, y los operadores de dimensión 6 por intercambio de escalares.
2. **Una sola afinación.** El número de condiciones complejas para que el bloque de dobletes pierda un rango es 1. Si la simetría deja mezclar L y H_d, se cuenta cuántas condiciones hacen falta de verdad.
3. **D = 0** con todos los generadores ocultos, solo el Modelo Estándar sin romper, y **ninguna ecuación F con un solo término**, con W hasta grado 6 al menos (se dice cuál). Es necesario, no suficiente.
4. **La cancelación es posible:** el determinante tiene al menos dos monomios distintos, y basta cambiar una entrada permitida por un factor entre 1/3 y 3.
5. **Todos los demás pares con masa** tras afinar. Color por encima de 2,5 TeV; el resto, de 1 TeV.
6. **Top de la mezcla:** y_t(M_s) ≥ 0,4 con el peso real del H_u ligero y la mezcla de los quarks con los pares pesados.
7. **Yukawas de rango 3:** charm/top ≤ 0,03, up/top ≤ 10⁻³, y tau/bottom entre 0,1 y 10. Bottom/top entre 10⁻³ y 0,1, que es lo que pide m_S alta con tan β cerca de 1; si no, se da el tan β necesario.
8. **Fuerzas** a dos lazos: fallo ≤ 0,5 en 1/α con m_S entre 10⁹ y 10¹⁰,⁵ GeV (lo que piden m_t y m_h según b8-hidden) y el límite de copias de arriba.
9. **Neutrinos:** el más pesado entre 0,03 y 0,5 eV. Con B + L − 2Y han de ser de Dirac, y el número neto de N ha de ser +3.

**Sorteos.** Coeficientes al azar, módulo entre 1/3 y 3 y fase libre; vevs en un punto D = 0 con su tamaño de Fayet–Iliopoulos. Al menos 200 por conjunto. Se dan mediana, cuartiles y la fracción que pasa cada punto y todos juntos.
*Pasa* si 1 a 5 se cumplen y al menos el 1 % de los sorteos cumple 6 a 9 a la vez. Se da también sin el punto 9.
**Órdenes:** los que alcance la búsqueda, que se dicen. Una entrada ausente hasta el orden K se trata como cero y se marca.

**Prueba de honradez.** La misma regla para el contenido 28 (solo paridad de materia: en el punto 1 se juzga por tamaño) y para al menos 300 contenidos inventados con órdenes sorteadas de las listas reales.
Más del 10 % de inventados que pasan 5 a 8: la prueba no distingue. Más de la mitad: no tiene fuerza y se dice así.

**Orden.** Primero, a mano, los puntos 2 y 4 para todos los contenidos de la lista (a). Luego 27, 37 y B8CDD4279DA2 con conjuntos ya publicados. Después los demás de (a), del más barato al más caro.
**Fuera:** resolver F = D = 0, pasear por vacíos, explicar la afinación. De los contenidos de otras tareas uso solo lo publicado.
**Aviso.** Escrito después de leer los informes de protected-two, a2cubed-51, wide-proton, b8-hidden y a2cubed-37: ya sé que en 37 los neutrinos quedan sin masa en la clase buena y que en B8 falta un rango en down y leptones con F.

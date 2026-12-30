- **Eslabón de la ley:** la cota que sostiene los tres pasos, D − 2 ≤ 24 ÷ (maneras de cerrar), y cuándo se alcanza. **Decisión en 4D que cambia:** la cota se puede usar sin más repasos, pero «D = 4» solo sale de ella si se impone que nada girado empiece bajo cero.
- **Impuesto:** una operación que gira toda dirección interna del lado del espín; nada girado empieza bajo cero en el lado de las cargas (*Cero*).
- **Deducido:** la cota para cualquier orden y cualquier lado de cargas de vibraciones libres; la igualdad fija por completo el recuento de estados.
- **Seguir o cerrar:** la cota **se sostiene con hipótesis**. Punto cerrado. Lo que falta sigue siendo una causa para Cero.

# core-review10: la cota, rehecha desde cero

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14420 a R14426. Programa repetido, misma salida.

## Para el propietario

**La idea.** El vacío de la cuerda tiene energía −1. Cada dirección grande gasta 1/24 de esa energía en cada manera de cerrar la cuerda. Lo que se gasta no puede pasar de lo que hay.

**La cuenta, por pasos.**

1. **Sin operación:** 1 manera. Caben 24 ÷ 1 = 24. D llega como mucho a 24 + 2 = 26.
2. **Con un signo:** 1 + 2 = 3 maneras. Caben 24 ÷ 3 = 8. Como mucho 8 + 2 = 10.
3. **Con el signo y un tercio de vuelta:** (1 + 2) × (1 + 3) = 12 maneras. Caben 24 ÷ 12 = 2. Como mucho 2 + 2 = 4.

**La regla para continuar.** Un primo nuevo p multiplica las maneras por 1 + p. Repetir un primo que ya estaba las multiplica solo por p.

**El balance completo.** La cota sale de una igualdad con tres gastos:

    energía disponible = gasto del espacio + clases que empiezan por encima de cero + ceros interiores

- *Ceros interiores:* formas del tiempo cerrado de la cuerda en las que los estados, contados con sus fases, se cancelan del todo. Nunca son negativos.
- Si una clase girada empieza bajo cero, hay más energía disponible y el techo **sube**.

**Cuándo se llena.** Solo si toda clase girada empieza en cero *y además* no hay ceros interiores. Entonces el recuento queda fijado. En el primer nivel vale 24 en el paso 1, −8 en el paso 2 y +1 en el paso 3. Lo he comprobado con tres cuerdas conocidas: salen los tres números.

**Qué no dice.**

- *No elige el 3.* Las operaciones de orden 8 y 9 también caben en D = 4. Al 8 lo quita otro argumento; al 9, pedir el signo.
- *No basta con «sin taquión».* Hay una cuerda estable con operación de orden 2 × 3 que vive en D = 6, cuando la lectura rápida permite 4. Sus clases giradas empiezan bajo cero en el lado de las cargas.
- *No vale para varias operaciones a la vez* multiplicando maneras. Un signo y dos medias vueltas darían 3 × 3 × 3 = 27 maneras y ni una dirección. Esa cuerda existe y tiene dos.

**¿Da por sí sola 26 y 10?** Como techos, sí, una vez fijado que el vacío vale −1 de un lado y −1/2 del otro. Esos dos números entran de fuera.

**Confianza.** *Deducción a mano, guardada antes de abrir las otras dos demostraciones. Coincide con ellas. Fracciones exactas comprobadas por código. Mismo modelo que uno de los autores: no es una revisión externa.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14420 a R14426, solo propuestas. [Derivación previa](core-review10-derivation.md), commit c3b22152. Antes de escribirla había visto el encargo y PRIORITY.md hasta su parte 24, que cita la cota sin demostrarla. Programa: [core_review10.py](../scripts/core_review10.py), pocos segundos. Salida: [core_review10.txt](../data/core_review10.txt). Comparado con R2462 y R2463 (Astra), R11285, R11322, R11381 y R14220.

## 1. La cota: se sostiene con hipótesis

**H1.** 24 bosones transversales libres a la izquierda; g gira toda dirección interna *derecha*. Los momentos fijos son entonces solo izquierdos.

**H2 (Cero).** En las clases g^c, con c no múltiplo de N, ningún estado izquierdo está bajo 0, *antes* de emparejar con la derecha.

**Prueba.**

1. f = traza izquierda de g en la clase sin girar = 1/q + t + … Es holomorfa y no nula.
2. Su peso es (cargas fijas)/2 − (D − 2 + cargas fijas)/2 = −(D − 2)/2. No depende de si la izquierda gira o solo se desplaza.
3. El bloque derecho de los bosones no es cero, por H1. La invariancia del total obliga a que f cambie solo por constantes. *Con bosones libres y H1, el cierre que Astra pone como hipótesis se deduce.*
4. Se cuentan ceros y polos de f, multiplicando sobre las potencias g^d con d sin factores comunes con N.

**Fórmula general exacta.** Con ψ(N) = N × producto de (1 + 1/p) sobre los primos p que dividen N, φ(n) = cuántos números de 1 a n no comparten factores con n, m = mcd(c, N/c) y w_c = N/(c·m):

    (D − 2) ψ(N)/24 = 1 − Σ φ(m) w_c E_c − Z        (c divide a N, c < N; Z ≥ 0)

| Orden | Fórmula |
|---|---|
| 1 | (D − 2)/24 = 1 − Z |
| 2 | 3(D − 2)/24 = 1 − 2E₁ − Z |
| 3 | 4(D − 2)/24 = 1 − 3E₁ − Z |
| 2 × 3 | 12(D − 2)/24 = 1 − 6E₁ − 3E₂ − 2E₃ − Z |

E_c es la energía izquierda más baja de la clase g^c *cuya traza con fases no es cero*, promediada sobre las d. Sin H2: D − 2 ≤ (24/ψ) × (1 + Σ φ(m) w_c × profundidad de c).

**Qué son las «maneras», caso a caso.**

| Caso | Maneras |
|---|---|
| Orden N cualquiera, también con primos repetidos | ψ(N) |
| La red o los espinores doblan el orden | N es el orden sobre los *estados*. Usar el orden del giro solo da un techo más flojo, no falso |
| Izquierda girada o solo desplazada, con parte fija | lo mismo: ψ(N) |
| Izquierda sin tocar, derecha girada | **no es 1**: los momentos ven el giro. Un tercio solo a la derecha en el toro E₆ da 4 maneras y E₁ = −1/3 |
| Varias operaciones que conmutan | la cota vale para *cada* g con H1, y manda la menor. Una pareja que no cabe en un solo g no se alcanza y no cuenta |
| Queda una dirección interna derecha quieta | f deja de ser holomorfa: **no demostrado** |

## 2. La igualdad

Fuerza a la vez E_c = 0 en todas las clases y Z = 0. Todas las clases en cero no bastan (coincide con R14220).

**Es única.** Dos soluciones tienen un cociente sin ceros ni polos y con fases de orden finito: es constante. Requisitos: vacío único, fijo por g, contado una vez.

| N | f | Primer nivel | D |
|---|---|---|---|
| 1 | η(τ)⁻²⁴ | 24 | 26 |
| 2 | η(τ)⁸ / η(2τ)¹⁶ | −8 | 10 |
| 2 × 3 | η(2τ)² η(3τ)³ / [η(τ) η(6τ)⁶] | +1 | 4 |
| 8 | η(4τ)² / η(8τ)⁴ | 0 | 4 |
| 9 | η(3τ) / η(9τ)³ | 0 | 4 |
| 7 y 11 | – | −1/2 y −1/5 | imposibles como traza |

El 24, −8, +1 es una consecuencia, no una comprobación independiente de que haya que llenar el techo. En D = 4, el +1 incluye las dos direcciones del espacio: el interior da −1.

**Control directo**, contando vectores de E8 × E8 y osciladores hasta tercer orden:

| Cuerda | Traza | Clases | Z |
|---|---|---|---|
| E8 × E8, D = 10, sin operación | 1, 504, 73764 | – | 2/3 |
| SO(16) × SO(16), D = 10 | 1, −8, 36 | 0 | 0 |
| Signo y tercios, D = 4 (datos de M50) | 1, 1, 0 | 0, 0, 0 | 0 |
| Un tercio, inclusión estándar, D = 4 | 1, 252, 5103 | −1/3 | 5/3 |
| Un sexto, inclusión estándar, D = 6 | 1, 443, 56341 | −5/6, −2/3, −1/2 | 7 |

*Z sale de la fórmula; no se ha medido aparte.* En la primera fila se reconoce: el recuento de cada E8 se anula una vez en el toro hexagonal, y cada una cuenta 1/3.

## 3. ¿26 y 10? ¿Es lo mismo que core-seen24?

**Son dos enunciados con una pieza común, el 1/24 por vibración.** `core-seen24` dice contenido = 24 × coste: mira *una* clase, la sin girar, y cuenta todo lo que vibra, espacio y cargas. La cota suma *todas* las maneras de cerrar y cuenta solo el espacio. Coinciden cuando no hay cargas ni operación: 24 = 24 × 1. Con cargas se separan: E8 × E8 en D = 10 tiene contenido 24 y solo 8 direcciones, y la diferencia son los ceros interiores, 24 × 2/3 = 16. En el lado del espín las tres maneras son las tres formas de cerrar los fermiones. Allí el polo es 2 × 1/2 = 1 y D − 2 ≤ 24/3 = 8, si la clase de Ramond no baja de cero, cosa que asegura la supersimetría de la hoja. Pero con n parejas libres la igualdad dice n/8 = n/8 para *cualquier* n. El 26 y el 10 los fija el coste, 1 y 1/2, que es una entrada de la cota y justo lo que `core-seen24` intenta deducir de la gravedad. Se complementan. El paso 3 no cambia el contenido, así que `core-seen24` no puede dar el 4; la cota sí, pagando Cero.

## 4. Lecturas ingenuas que fallan

1. **«Sin taquión, D − 2 ≤ 24/ψ».** Un sexto de vuelta en dos planos, inclusión estándar, D = 6: 4 frente a 2. *Ya estaba en R11322; rehecho.* El balance cuadra: 12 × 4/24 = 2 = 1 + 5 + 2 + 1 − 7.
2. **«Cada operación multiplica las maneras».** Signo y dos medias vueltas, D = 4, con las siete clases en 0 (R14223): saldría 24/27. Ninguna de sus operaciones cumple H1, porque todas dejan algún plano interno quieto.
3. **«Todo empieza en cero, luego se llena».** Falla por Z (R14221).
4. **«La izquierda no se toca, luego hay 1 manera».** Ver la tabla de la sección 1.

## 5. Qué depende de la cota y sigue en pie

- **R11286, R11290, R11322, R11367, R11381, R14264:** siguen, con H1 y H2 donde ya las citan.
- **R14263 (D = 8 cae):** sigue; su prueba usa una sola operación cada vez, que es lo permitido.
- **R11480 y R8399:** la parte que toma la cota y la igualdad queda cubierta. Lo propio del orden 8 no se ha repetido.
- **R2462, R2463 (Astra):** se sostienen tal como están escritas. Mi prueba llega por el recuento de ceros; la suya, por el producto de bloques.

## 6. Correcciones propuestas al registro

- **R11285:** la frase «la operación debe actuar a la derecha con su orden completo» **sobra para la cota**. Hace falta en R11480, para excluir potencias que solo actúan a la izquierda.
- **R11285:** «los bloques cierran como números» se deduce con bosones libres y H1; sigue siendo hipótesis en un interior general.
- **R11290:** añadir que el 7 tampoco puede llenar su techo (−1/2).
- **R11367:** decir que la escalera multiplica maneras de *una* operación de orden compuesto, no de varias.

## 7. Límites

- Un lazo, cuerda débil, bosones libres. Con un interior general, el paso 3 de la prueba es hipótesis.
- Dirección interna derecha quieta: sin demostrar y sin contraejemplo.
- Cero sigue sin causa y depende de la pareja cuerda y operación.
- El programa comprueba ejemplos y potencias; la prueba general es a mano.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14420 | REVIEW of R11285 and R2462 by an independent derivation: for free left bosons and one operation of order N turning every inner right direction, (D-2) psi(N)/24 = 1 - sum phi(gcd(c,N/c)) w_c E_c - Z with Z >= 0; the ceiling follows if no turned left class starts below zero | symbolic |
| R14421 | The bound does not need the operation to act on the right with its full order, and scalar closure of the blocks follows for free bosons when every inner right direction turns | symbolic |
| R14422 | At the ceiling the left trace is unique: first-level traces 24, -8, +1 for orders 1, 2 and 2 x 3; orders 7 and 11 cannot reach their ceilings | symbolic |
| R14423 | Exact counts on E8 x E8, SO(16) x SO(16), sign and thirds in D = 4 and two standard embeddings agree with the balance and with the saturating series to third order | symbolic |
| R14424 | Ways multiply for one operation of composite order, not for several: the sign and two half turns of R14223 would give 24/27 and has two directions; pairs outside one cyclic operation are not reached | symbolic |
| R14425 | The bound and 'content = 24 x cost' are two statements: the first sums over ways and counts space, the second reads one class and counts everything; they agree without charges or operation | symbolic |
| R14426 | 26 and 10 are ceilings of the bound only after the vacuum depths 1 and 1/2 are given; for free fields alone the balance is an identity in D | symbolic |

**Siguiente paso.** Ninguno sobre la cota. La plaza vuelve al cimiento: una causa para Cero, o una deducción del 4 que no lo use.

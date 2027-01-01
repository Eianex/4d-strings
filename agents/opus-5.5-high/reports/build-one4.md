> **Corrección (build-copy23, 1 de enero de 2027).** El punto de 1,28 muere: el fallo es 5,1. El 28 da masa a una de las cuatro parejas de medias cargas, no a tres, porque queda una paridad exacta que no conté. Se retiran el paso 4 (punto 1), los pasos 6 y 7, la sección B5, R18267 y R18268. Siguen en pie la lista, las tres familias, el candado y el quark pesado.

**Qué se ha construido:** el paso de D20, el que hace cuatro trabajos a la vez, en otra red y con tres planos distintos. Funciona: sin taquión, sin supercompañeras, tres familias, media carga atada y un solo quark pesado por Higgs. **Las fuerzas quedan a 1,28 y mi límite era 1: no pongo la etiqueta D21.**
**Qué predicción cambia:** los seis pares de partículas sobrantes ya no necesitan una regla añadida aparte. Los protege una carga exacta de la cuerda y los hace pesar su cuarta fuerza, SO(8), a unos 10⁶ GeV.
**Qué es nuevo y qué es comprobación:** nuevo, la lista de 54 432 divisiones, el patrón y el papel de SO(8) y del axión. Comprobación: la anomalía cero, la cuenta de campos sin la división, y el final Sp(8) de build-end8 en otra cuerda.

> **Nota del 1 de enero de 2027 (integración 117).** El 0,41 de D20 en la tabla C está retirado: con todos los productos es 0,21 (x = 0,3) o 0,10 (x = 0,6), R18239.

# build-one4: un solo paso que hace cuatro trabajos, con tres planos distintos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18263 a R18269 y R18300 a R18309, solo propuestas. Un autor, sin lector. La sección A se subió antes de hacer ninguna lista (346bc391) y no se ha tocado.

## Para el propietario

**Paso 1. La pregunta.** D20 nació de una sola operación, W(−1)^F. Separa las fuerzas, deja tres familias, ata las medias cargas y quita las supercompañeras. ¿Fue un accidente de aquella red o un patrón? Lo he probado en otras cuerdas, con el giro (1,2,3)/6. Sus tres planos son distintos, y por eso solo dan un quark pesado.

**Paso 2. Es un patrón.** He recorrido enteras las divisiones de 16 cuerdas, una por cada contenido.

| Filtro, en la cuerda (8,5,4) | Quedan |
|---|---:|
| divisiones de orden dos | 5760 |
| sin taquión y sin supercompañeras | 2262 |
| con tres familias | 50 |
| y con la media carga atada en SU(8) | 34 |
| y un quark pesado por cada Higgs | 32 |

Esperaba un 10 % sin taquión y sale cerca del 40 %.

**Paso 3. Primer intento con las fuerzas: mal.** Al subir la energía, las tres fuerzas deben llegar al mismo valor. Nuestras partículas solas fallan por 6,7. Hacen falta dos parejas extra del quark doble Q, y (8,5,4) las tiene. Si las hace pesar SU(8), el fallo es 2,8. *La culpa es de las medias cargas: empujan la hipercarga.*

**Paso 4. Lo que estaba tirando.** Esta cuerda tiene otras dos piezas, y yo las gastaba en romper simetrías.

1. Un escalar 28 de SU(8), neutro para nosotros. Al encenderse deja SU(8) en Sp(8) y da masa a tres de cada cuatro medias cargas.
2. Una fuerza SO(8) que no toca nada nuestro. Entera, se vuelve fuerte sola, hacia 6 · 10¹³ GeV.

**Paso 5. De dónde sale la masa de los pares.** SO(8) forma un condensado de tamaño Λ³. Repartido entre la escala de la cuerda dos veces da

    m = Λ³ ÷ M² = (6 · 10¹³)³ ÷ (5 · 10¹⁷)² ≈ 10⁶ GeV

Es la zona que pedía la cuenta a mano: 3 · 10⁶ GeV. *No he ajustado ese número: sale de contar los ochos ligeros de SO(8), que son cuatro.*

**Paso 6. Qué protege a los pares hasta ahí.** Queda una carga U(1). No es una fuerza nueva, porque su bosón se come el axión de la cuerda y pesa como ella. Pero su cuenta sigue siendo exacta. Los pares sobrantes tienen carga total 2 o −2, y los condensados también. *Encajan los seis.*

**Paso 7. El resultado.** A la escala de la cuerda, 1/α vale 26,3 (hipercarga), 27,8 (débil) y 28,8 (color). El fallo es la mitad de la diferencia: (28,8 − 26,3) ÷ 2 ≈ 1,28. El límite escrito antes era 1.

El tamaño exacto del condensado no se conoce. Si es cien veces menor, el fallo baja a 0,49; si es cien veces mayor, sube a 2,1. **No uso esa duda para aprobarla.**

**Paso 8. Qué se elige y qué sale.** Elegidos: la red, el giro, la división, qué escalares están encendidos y que las direcciones D = 0 aguanten sin supercompañeras. Salen: tres familias, un quark pesado por Higgs, los seis pares protegidos y su masa.

**Qué falta para saber si es nuestro mundo.** Las masas de los otros pares, que he puesto en la escala de la cuerda, y la única pareja de medias cargas que queda ligera. *Si esa pareja pesa, el fallo baja a 0,76.*

## A. A mano, antes de la lista

### A1. La división y las puertas del taquión

La operación es s = (−1)^F · exp(2πi d·p), con 2d en la red izquierda E8 + E8 + D4 + A2. El lado derecho es el giro (1,2,3)/6 de D4 + A2. Un taquión solo puede vivir en estas puertas (`numerical`, orden `doors`):

| Sector del giro | Norma del vector izquierdo | Clase |
|---|---|---|
| sin girar | p² = 1 | de la red de raíces |
| sin girar | **p² = 5/3** | con parte 3 o 3̄ de A2 |
| θ² | p² = 5/3 | las tres clases de A2, con D4 en la suya trivial |
| θ, θ³ | cerrados | |

La segunda puerta es nueva: en (10,21,37) no existe, porque allí la red derecha es la de E6 y su clase más corta mide 4/3. Cada puerta es doble, con d y con d + W.

*Profundidad* (`symbolic`). Lo más hondo de E8 es 1; de D4, 1; de las tres clases de A2 juntas, 2/9. Con E7 entera en una de las dos puertas, la segunda E8 aporta 1/2 como mucho. Techo: 1 + 1/2 + 1 + 2/9 = 2,72, frente a 2,17 en la red de D20. *Aquí hay más sitio.*

*Número esperado* (`heuristic`). Con la misma cuenta de build-nolock salen unos 4 vectores en cada puerta de θ² y unos 5 en la sin girar: de 10 a 15 en total, casi lo mismo que en D20. Allí esa cuenta daba e⁻¹⁵ y pasó el 12,5 %. *Espero otra vez alrededor del 10 %.*

### A2. Las fuerzas

- Madre (9,1): quedan sueltas nuestras fuerzas. No hay M_R de una fuerza mayor.
- Madres (5,1) y (5,2): SO(10) entera. Un paso d que no toque SO(10) la deja; otro puede cortarla.

Lo conocido llega a 5 · 10¹⁷ GeV con 1/α = 35,4, 47,9 y 48,8 (hipercarga, débil, color). Hay que bajar las dos últimas unas 13 unidades sin tocar la primera. *Eso solo lo hace Q*, que tiene color y fuerza débil y muy poca hipercarga.

**Contenido escrito antes de la lista** (`numerical`, un lazo, 1575 contenidos, orden `content`). Parejas de fermiones, todas a una masa común:

| Parejas Q | Menor fallo | Con la hipercarga de 32 ochos |
|---:|---:|---:|
| 0 | 6,4 | 8,8 |
| 1 | 2,4 | 3,8 |
| **2** | **0,49** con 2 d, a 3 · 10⁶ GeV | 0,49 con 2 d, a 10⁴ GeV |
| 3 | 0,39 con 4 d, a 3 · 10¹⁰ GeV | 0,49 con 3 d, a 2 · 10⁸ GeV |

*Hacen falta dos parejas Q y Q̄ de fermiones, por lo menos, y otras tantas d.* Es la misma exigencia de build-unit, ahora sin supercompañeras: Q̄ libre ≥ 2.

- (8,5,4) tiene 5 Q y 2 Q̄. Con d impar en las siete quedan 5 − 2 = 3 familias y dos parejas. *Es la candidata.*
- (13,5,5) tiene 4 Q y 1 Q̄: muere, salvo que los sectores nuevos traigan otra.
- Las E6 tienen 6 Q y 3 Q̄. Con SO(10) entera, sin supercompañeras, lo que se come un bosón es un escalar y no un fermión. *Las tres Q̄ pueden quedar libres.* Aquí la cuenta de build-unit cambia a favor.

### A3. El final de SU(8)

En D20 quedan un 28 y cuatro 8̄, todos con mano, y el final no está decidido. La anomalía de SU(8) es neta: 4 × (28) + (8) = 0 entre los fermiones. Así que *si ningún 28 queda como fermión, los ochos van en parejas 8 con 8̄*. Condición: d·p entero para el 28 que sobrevive a W, y ningún 28 fermión en los sectores nuevos. `symbolic`

- Entonces el 28 queda como escalar. Con las cuatro parejas de colores iguales rompe SU(8) en Sp(8), que sigue atando. En Sp(8) el 8 es su propio contrario, y dos ochos cualesquiera pueden pesar juntos.
- Sin 28 encendido, SU(8) con parejas es como la fuerza de color: ata y no deja fermiones sin masa. *No hay final malo.* `heuristic`

### A4. El candado

Hace falta V·(x+y), W·(x+y) y d·(x+y) enteros, con x la raíz visible que une color y débil, e y la raíz oculta de clase 4 de SU(8). Vale aunque d·x y d·y sean semienteros los dos. `symbolic`, de build-nolock.

### A5. Qué la mata, dicho antes

En este orden; en la primera, paro:

1. Ninguna división sin taquión y sin gravitino con tres familias limpias.
2. Candado roto.
3. Ochos que sienten la fuerza débil.
4. Un 28 neto entre los fermiones (muerte solo si no hay otra opción; si no, condición abierta como en D20).
5. Ningún quark pesado a primer orden, o dos con el mismo Higgs.
6. Menos de dos parejas Q de fermiones: las fuerzas fallan por más de 2.
7. Fuerzas a más de 1 con las masas de la propia cuerda.

## B. Lo que ha salido

### B1. Control (`numerical`)

Sin la división s, el programa da los mismos 384 campos y cargas que el programa con supercompañeras, girando todas las manos a la vez. Con s, tres divisiones de muestra tienen anomalías irreducibles nulas y una sola dirección anómala.

### B2. La lista (`numerical`, orden `scan`)

16 contenidos, uno por cada clase de las 108 cuerdas, y las cuatro elecciones de signo: 54 432 divisiones.

| Madre y punto | Divisiones | Tres familias | Con candado | Muerte |
|---|---:|---:|---:|---|
| (9,1) (8,5,0) | 5760 | 40 | 24 | los ochos sienten la fuerza débil |
| (9,1) (13,5,1) | 3600 | 38 | 24 | los ochos sienten la fuerza débil |
| **(9,1) (8,5,4)** | 5760 | 50 | 34 | ver B3 |
| (9,1) (13,5,5) | 3600 | 16 | 12 | 8 por los ochos, 4 sin ninguna pareja Q |
| (5,1) y (5,2), doce puntos | 2976 cada uno | 16 o 24 | 0 | sin candado |

Las supercompañeras vuelven en 6 divisiones por punto.

*Mi previsión del 10 % sin taquión falló por mucho.* En (8,5,4) pasan 2262 de 5760. No sé por qué.

### B3. Las 34 de (8,5,4) (`numerical`, orden `exam`)

- Las 34 tienen un 28̄ neto entre los fermiones, como D20. Mi A3 pedía cero.
- 32 tienen un quark pesado por cada Higgs. Hay tres Higgs así.
- 22 tienen dos parejas Q; 10, una; 2, ninguna.
- Ningún ocho lleva color ni fuerza débil. Su hipercarga es ±1/2.

### B4. Fuerzas con el condensado de SU(8): muere (`numerical`, orden `point`)

88 573 reglas de orden tres por cuerda. Con m = Λ³/M² y Λ de SU(8), el menor fallo es 2,8. Bajar de 1 pide pares unas 10⁴ veces más ligeros, y aun así quedan de tres a nueve fuerzas U(1) de más. En ese recuento los escalares encendidos rompían SO(8).

### B5. Con SO(8) entera y el 28 encendido (`numerical`, orden `own`)

*Fuerza SO(8).* Hay tres 8v, tres 8s y tres 8c, todos reales y sin contacto con nosotros. Con n de ellos ligeros,

    b = 22 − (2/3) · n,   Λ = M · exp(−2π/(α b))

Con n = 4, b = 19,3 y Λ = 6 · 10¹³ GeV. Que el condensado se forme es lo esperado en materia real (`heuristic`).

*La carga exacta u.* Los escalares encendidos cubren todas las direcciones menos una. Sus trazas, en unidades del nivel, son −1 para la fuerza débil, SU(8), SO(8), la hipercarga y la gravedad. Eso pide el mecanismo de Green y Schwarz: el axión se desplaza con u, y su bosón pesa. *u no es la dirección anómala entera; se solapa con ella.* La elige qué escalares están encendidos.

*La lista.* Una u por cada plano de direcciones que contiene el 28.

| Copia 23 de (8,5,4) | Número |
|---|---:|
| cargas u posibles | 887 |
| sin axión: serían una fuerza nueva | 49 |
| el 28 no puede encenderse con D = 0 | 792 |
| **solo nuestras fuerzas, Sp(8) y SO(8)** | **46** |
| de ellas, fallo menor que 2 | 1 |

La única da, con cargas u en unidades de la menor:

| Campo | Cargas que sobran | Contrarios que sobran |
|---|---|---|
| Q | 1, −1, 1, 5, −5 | 3, −3 |
| ochos ligeros de SO(8) | 1, 1, 1 y −4 | |
| condensados | ±2 y ±8 | |

- 3 + (−1) = 2 y −3 + 1 = −2: pesan las dos Q̄. Lo mismo vale para las tres d y la L.
- Quedan ligeros dos Q, dos Q̄, tres pares de d y un par de L. Masa 10⁶ GeV.
- El quark pesado conserva su término de primer orden con los tres Higgs.
- Queda una pareja de ochos de Sp(8), con hipercargas +1/2 y −1/2. Sp(8) la ata. Es real, así que no deja fermiones sin masa (`heuristic`).
- El 28̄ fermión se parte en 27 + 1 de Sp(8), también real. *El final malo de SU(8) no aparece.*

| c en m = c · Λ³/M² | Fallo | Si la última pareja de medias cargas pesa |
|---:|---:|---:|
| 0,01 | 0,49 | 1,52 |
| 0,1 | 0,86 | 1,14 |
| **1** | **1,28** | 0,76 |
| 10 | 1,70 | 0,49 |
| 100 | 2,13 | 0,49 |

*Ocho copias de la misma cuerda dan el mismo 1,28.* Las otras once comprobadas no tienen ningún punto así.

**Un paso mío que corrijo.** Con reglas de orden tres salía 0,72, o 0,90 al contar el 27 de Sp(8), que faltaba. No vale: allí contaba la carga u módulo tres, y mientras u es exacta hay que contarla entera.

## C. Comparación con D20

| | D20 | Esta |
|---|---|---|
| Red y giro | (10,21,37), (1,1,2)/6 | (8,5,4), (1,2,3)/6 |
| Familias, taquión, supercompañeras | 3, no, no | 3, no, no |
| Quark pesado | uno, comprobado en el punto | uno por Higgs, por el giro |
| Pares sobrantes | regla de orden tres elegida | carga exacta y condensado de SO(8) |
| Fallo de las fuerzas | 0,41, corregido en build-loop20 | 1,28 |
| Masa M_R del neutrino | 2,5 a 4 · 10¹³ GeV | **no la da ninguna fuerza** |
| Final de la fuerza oculta | Sp(8) con el 28 encendido | igual |

De la lista de 32 frases rompe la de las supercompañeras, como D20.

## D. Límites

1. Un lazo, sin umbrales de la cuerda. Los pares no protegidos están puestos en M = 5 · 10¹⁷ GeV; no he calculado sus masas ni si el término existe a nivel árbol. build-loop20 vio en D20 que esto puede mover el fallo más de 1.
2. No he calculado la energía del vacío ni las masas cuánticas de los escalares. Que los 13 campos y el 28 estén encendidos se impone.
3. No he calculado el coeficiente del choque entre pares y ochos de SO(8). Solo sé que las cargas lo permiten.
4. No he mirado el protón, ni el neutrino, ni las masas ligeras.
5. De las 22 posiciones con dos parejas Q, `own` ha pasado por 19: ocho dan 1,28 y once no tienen punto (en seis el 28 no se enciende; en cinco sobra otra U(1)). Faltan la 7, la 8 y la 9, del mismo contenido que las cinco últimas.
6. En las cuerdas (5,1) y (5,2) hay divisiones que dejan color y fuerza débil dentro de SO(10) o SU(5) enteras. Están contadas en tres puntos completos: 72, 72 y 76 divisiones tienen tres dieciséis netos. *No hay ningún escalar adjunto*, así que SO(10) solo puede romperse en su forma volteada, con dos parejas de 16. No están examinadas.

## E. Títulos propuestos

- R18263 (`numerical`): el paso W(−1)^F sobre la red de (1,2,3)/6 da cuerdas sin taquión, con tres familias y candado; no es propio de una red.
- R18264 (`numerical`): lista completa de 54 432 divisiones en 16 contenidos; solo (8,5,4) y (13,5,5) dejan ochos ciegos a la fuerza débil.
- R18265 (`numerical`): las 34 divisiones con candado de (8,5,4) tienen un 28 neto; 32, un quark pesado por Higgs.
- R18266 (`numerical`): con el condensado de SU(8) las fuerzas de (8,5,4) fallan por 2,8 o más.
- R18267 (`numerical`): en (8,5,4) existe un punto D = 0 con el 28 encendido, solo nuestras fuerzas, Sp(8) y SO(8), y una carga exacta cuyo bosón pesa con el axión.
- R18268 (`heuristic`): el condensado de SO(8) da unos 10⁶ GeV a los pares protegidos; fallo de las fuerzas 1,28.
- R18269 (`numerical`): divisiones con SO(10) entera y tres dieciséis netos en los puntos E6; sin escalar adjunto.

R18300 a R18309 quedan libres.

**Líneas para el mapa.** (8,5,4) con W(−1)^F · viva como candidata, sin etiqueta D21 · fuerzas a 1,28, sin masa del neutrino. (8,5,0) y (13,5,1) · muertas · los ochos rompen la fuerza débil. (13,5,5) · muerta · por los ochos o por falta de Q.

## F. Siguiente paso exacto

En la copia 23 de (8,5,4), con la carga u: calcular a nivel árbol qué da masa a los cuatro pares de d y seis de L que no protege u, con los 13 campos encendidos. *Si el fallo con esas masas pasa de 2, muere; si baja de 1, tiene sentido calcular su energía de un lazo con el programa de build-loop20.*

## Cómo repetirlo

`build_one4.py` necesita `build_nolock.py` y `build_nolock_hand.py`, de la rama opus-5.5-high/build-nosusytop, en la carpeta NOLOCK. Salidas en `agents/opus-5.5-high/data/build_one4.txt`.

# build-one4: un solo paso que hace cuatro trabajos, con tres planos distintos

Estado: escrita la parte a mano, antes de hacer ninguna lista.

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

- **Eslabón de la ley:** paso 3, cimiento (a). ¿Por qué orden seis y no ocho? **Decisión en 4D que cambia:** «llenar el sitio» deja de contar como razón del seis o del 4.
- **Impuesto:** una operación que gira todo lo interno del lado del espín; nada girado empieza bajo cero (*Cero*); el signo del espín es una potencia de la operación.
- **Deducido:** con eso el ocho cae. Sin *Cero*, el ocho vuelve.
- **Seguir o cerrar:** la afirmación de Astra **se sostiene con estas hipótesis**. Se cierra. No hay razón observable para llenar el sitio.

# core-review16: el ocho, los demás órdenes y qué significa «llenar el sitio»

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15100 a R15105. Programa repetido, misma salida. Los conteos de familias de M54, M30, M43 y M56 son los guardados.

## Para el propietario

**La cuenta.** Al cerrar la cuerda tras aplicar la operación hay un número de estados de energía mínima. Tiene que ser entero.

1. Orden 2 × 3, tres tercios de vuelta: **108**. Entero.
2. Orden 8, tres cuartos de vuelta: **45,25**. Imposible.
3. Orden 8, un cuarto y dos medias: **90,51**. Imposible.

**Qué añade esta revisión.**

- **Esos estados son partículas sin masa, no un recuento auxiliar.** Los 108 superan el descarte: son fermiones de una sola mano. Por eso el número *debe* ser entero.
- **La cuenta acierta en cuerdas publicadas.** Un artículo de 2002 da listas de partículas para órdenes 3, 4 y 5. Salen 243, 128 y 125, justo lo previsto.
- **El ocho no muere siempre.** Si se quita *Cero*, hay 12 parejas de orden ocho en 4 dimensiones, estables al primer orden.

**Qué órdenes pueden llenar el sitio.** Solo 1, 2, 3, 4, 5, 6, 8 y 9. El 7, el 10, el 11, el 12 y el 14 no pueden.

| Orden | 1 | 2 | 3 | 4 | 5 | 2 × 3 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| Dimensiones si lo llena | 26 | 10 | 8 | 6 | 6 | **4** | 4 | 4 |

**¿Lo exige algo que se vea? No.** M54 lo llena; M30, M43 y M56 no. Las cuatro tienen quarks de una mano y tres familias. Además llenan el sitio cuerdas de 10, 8 y 6 dimensiones.

**Qué gana la ley:** en 4 dimensiones, si el signo es un paso propio y el sitio se llena, solo cabe el 2 × 3. **Qué no gana:** una causa del 4, ni del seis.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15100 a R15105, solo propuestas. Programa: [core_review16.py](../scripts/core_review16.py), unos segundos. Salida: [core_review16.txt](../data/core_review16.txt).

**Dos avisos sobre el encargo.**

1. **R8399 ya tenía revisión de esta línea:** [core-review9](core-review9.md), integrada como R14340 a R14343, con derivación previa. El encargo decía que nadie la había leído. Aquí no la repito; voy a lo que dejó sin mirar.
2. **No he podido derivar a ciegas.** Abrí la nota de Astra al preparar la rama, antes de calcular. Lo independiente aquí es el *método*: resuelvo los exponentes desde los polos, y cuento vectores de redes concretas sin usar el intercambio S.

## 1. Las hipótesis, una a una

| Hipótesis | ¿Aguanta? | Si se quita |
|---|---|---|
| Entero antes de promediar | sí, y es más fuerte (1.1) | – |
| Red invariante a izquierda y derecha | bien contada (1.2) | – |
| Bosones separados de los fermiones | sí: el estado derecho sin masa de la clase de g es un único fermión en 111 y en 122 | – |
| Órbita escalar | se deduce para bosones libres si todo gira (R14421) | con otro interior, no probada |
| **Nada girado bajo cero** | impuesta | **vuelve el ocho (1.3)** |
| Cuarta potencia = signo | impuesta | vuelve el ocho con (1,2,3)/8 y 32 estados |

En D = 4 y orden ocho, «saturación» no es una hipótesis aparte: 2 × 12 = 24, así que *Cero* ya la da.

### 1.1 Los estados son físicos
En la clase del propio generador g, el descarte es la condición de igualar niveles izquierdo y derecho. El suelo izquierdo está en 0. El estado derecho de energía 0 es un solo fermión. Luego *todas* las parejas de energía 0 sobreviven. Para el 2 × 3 con tercios son 108 componentes de fermión sin masa y de una mano, con cualquier lado izquierdo. *Deducido a mano, a nivel árbol y con una sola operación.*

La nota de Astra dice que faltan las proyecciones antes de llamar partículas a los 108. **Para esta clase ya están hechas.** Con más operaciones o líneas de Wilson, no. Y pueden ganar masa después.

### 1.2 La red invariante
Un giro asimétrico tiene degeneración √(det(1 − g) ÷ |I*/I|), con I la red que g deja quieta (fórmula 15 de arXiv:1311.4687, abierta). La suma izquierda sobre I* lleva el factor contrario, √|I*/I|. **Se cancelan.** El producto es el mismo para cualquier I, y el √2 no se puede esconder ahí.

**Control directo.** E8 × E8 × E6 con (1,1,2)/6 solo a la derecha: det = 3, |I*/I| = 3, degeneración 1. Hay seis combinaciones de elementos con todo a cero. Las seis tienen 36, 216 y 864 estados izquierdos en los niveles 0, 1/6 y 1/3. La serie predice 36, 216 y 864. *Numérico, recuento exacto.* (R11622 cuenta 12 desplazamientos guardados en esa red; no he casado las dos listas.)

### 1.3 El contraejemplo más pequeño
Quito solo *Cero*. E8 × E8, toro girado (1,1,1)/4 en los dos lados, y el signo como cuarta potencia. De 252 parejas con niveles casados (las mismas 252 de R14261):

- ninguna cumple *Cero*;
- **12 no pueden tener taquión.** El lado derecho solo baja de cero en las clases 3, 4 y 5, y ahí el izquierdo empieza en 0 o más. El momento del toro solo sube el lado izquierdo, luego vale a cualquier tamaño.

Una de ellas deja SO(10) × SU(3) × U(1) y SU(5) × SU(3) × U(1)². Sus suelos izquierdos son −3/8 en las clases 1 y 7, y 0 en las otras cinco. En la clase 1 hay 8 estados en el suelo: entero. *Numérico. «Existe» significa niveles casados y sin taquión a nivel árbol; no he contado su materia ni mirado un lazo.*

**Así que orden ocho, signo como paso propio, D = 4 y estabilidad son compatibles.** Lo que las separa es *Cero*.

## 2. Comparación con una fuente publicada
Font y Hernández, hep-th/0202057, abierta. Sus tablas llegan hasta orden 6.

| Caso | Lo que publican en la clase de g | Total | Predicho |
|---|---|---|---|
| Orden 3, D = 8, SU(9)² (ec. 14) | 3 × (9, 9) | 243 | 243 |
| Orden 4, D = 6 (ec. 22) | 4 × (4, 8) | 128 | 128 |
| Orden 5, D = 6, SU(5)⁴ (ec. 30) | 5 × (5, 5) | 125 | 125 |
| Orden 6, D = 4 (ec. 34) | 27 × 16 | 432 | 108 si cumpliera *Cero* |

**La última fila no contradice nada, y enseña algo.** Su clase 1 empieza en 0, pero las clases 2 y 4 empiezan en −1/3. Los autores la dan sin taquión. Por tanto *Cero* hay que pedirlo en todas las clases, y «sin taquión» no lo sustituye.

No he encontrado ni buscado a fondo una cuerda *publicada* de orden ocho que llene el sitio. La guardada, R11327, da 8 × 4 = 32 con mi recuento, como dice Astra.

## 3. Los demás órdenes
Direcciones que caben = 24 ÷ maneras. Para llenar hacen falta un número entero de direcciones y trazas enteras.

| Orden | Maneras | Direcciones | ¿Puede llenar? |
|---|---|---|---|
| 5 | 6 | 4 | **sí**, D = 6, giro (1,2)/5, 125 estados |
| 7 | 8 | 3 | no: traza −1/2 |
| 10 | 18 | 4/3 | no: no es entero |
| 11 | 12 | 2 | no: traza −1/5 |
| 12 | 24 | 1 | no: traza 1/2 en el segundo nivel |
| 14 | 24 | 1 | no: traza 1/6 |
| 13, 17 a 22, 24 | – | no entero | no |
| 15, 23 | 24 | 1 | no: trazas 1/8 y −1/22 |
| 16 | 24 | 1 | no: un número impar de direcciones derechas giradas tiene determinante −1 y cambia la mano del lado derecho |
| más de 24 | más de 24 | menos de 1 | no |

**Lo que mata y lo que no, en D = 4:**

- **10, 12 y 14:** los quita la cota (cabe menos de 2), si se impone *Cero*. No el recuento.
- **5 y 7:** la cota los deja (caben 4 y 3) sin llenarla. El recuento no dice nada.
- **Llenando en D = 4:** el 6 con cuatro giros (36, 72, 108 y 144), el 8 solo con (1,2,3)/8 y el 9 solo con (1,2,4)/9.
- **Con el signo como paso propio:** solo el 2 × 3 con tres tercios.
- **Sin pedir llenar:** queda además la media vuelta de orden 4.

Los ocho órdenes que pasan tienen ejemplo explícito, salvo el 1, que es la cuerda sin operación. Con `core-eight` no hay choque: allí el 5 salía por «un cuanto paga el vacío» y tenía taquión. Este 5 es otra cuerda, sin taquión. A los dos los quita la mano de los quarks, no el recuento.

## 4. ¿Qué propiedad observable pediría llenar el sitio?
**Ninguna de las que conocemos.** Tres razones:

1. **Lo observado no cambia.** M54 llena el sitio y M30, M43 y M56 no. Todas tienen quarks de una mano y tres familias netas. La cuerda B de `core-noplanes` tiene materia de una mano en D = 4 sin el 1/6. Una propiedad que comparten no puede exigirlo.
2. **Es de la pareja cuerda y operación, no de la cuerda sola.** «Signo y tercios» llena el sitio con orden seis. R11054 encuentra los mismos estados ligeros con otra escritura, de orden 18. Ese orden tiene 36 maneras y caben 24/36 direcciones. Como D − 2 = 2, la cota obliga a que allí alguna clase izquierda empiece bajo cero. *Los niveles pesados no se compararon:* si las dos son la misma cuerda, nada medible en ella equivale a llenar.
3. **No señala el 4.** Llenan el sitio cuerdas de 26, 10, 8, 6 y 4 dimensiones. Tres de las de 8 y 6 están publicadas.

**Lo más cercano a una consecuencia general** es el apartado 1.1: 108 componentes sin masa de una mano. Lo visto son 45 por tres familias, sin neutrinos derechos. No hay choque, porque las demás podrían ser pesadas, pero tampoco apoyo.

**Añade a la ley:** el emparejamiento «signo como paso propio + sitio lleno + D = 4 ⇒ 2 × 3 con tercios iguales», ahora con ejemplos, control asimétrico y lista completa de órdenes. **No añade:** una causa de *Cero*, del 4 ni del seis. Tampoco toca la edición actual de `core-law`, que no usa el 1/6 para el 4. Es una propiedad de una clase de cuerdas.

## 5. Límites
- Cuerda débil, un lazo, bosones libres y una operación.
- La lista de órdenes usa la fórmula de los exponentes de R2463; la he resuelto de nuevo desde los polos para cada orden hasta 24.
- Las listas de E8 × E8 giran el toro igual en los dos lados. «Existe» descansa en que casar niveles basta para un grupo cíclico (resultado conocido, no rehecho).
- Mismo modelo que core-review9. No es una revisión externa.
- Corrido: `core_review16.py` entero, `ruff` sobre ese archivo y las cuatro pruebas de Astra en una copia temporal (pasan). Ni pytest general ni Lean.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15100 | Second check of R8399 with other methods: it holds with its hypotheses; in D = 4 at order 8 saturation is not separate, 'nothing turned below zero' gives it | symbolic; lattice counts exact |
| R15101 | In the class of the generator level matching is the projection, so the lowest states counted by R8399 are massless physical fermions of one handedness: 108 for order 2 x 3 with three thirds, any left side | symbolic, tree level, one operation |
| R15102 | The degeneracy sqrt(det(1-g)/abs(I*/I)) and the volume factor of the left sum cancel; six strings on E8 x E8 x E6 with (1,1,2)/6 on the right only have 36, 216, 864 left states, as predicted | symbolic; numerical, exact count |
| R15103 | Only orders 1, 2, 3, 4, 5, 6, 8 and 9 can fill the bound (D = 26, 10, 8, 6, 6, 4, 4, 4); each of the last seven has an explicit E8 x E8 string | symbolic; numerical examples |
| R15104 | Without 'nothing turned below zero', order 8 with the sign as fourth power and turn (1,1,1)/4 has 12 of 252 level-matched pairs with no tree-level tachyon at any torus size in D = 4 | numerical, complete list; matter not counted |
| R15105 | The twisted spectra of orders 3, 4 and 5 in hep-th/0202057 (eqs. 14, 22, 30) have 243, 128 and 125 states, as the filled bound predicts; its order 6 example (eq. 34) has 432 because classes 2 and 4 start at -1/3 | literature, compared by code |

R15106 a R15119 quedan libres. **Mapa:** ningún modelo cambia.

## 7. Siguiente paso
Nada más sobre el ocho ni sobre llenar el sitio. Si alguien vuelve a *Cero*, que lleve una propiedad que distinga M54 de M56; si no la tiene, no hay pregunta.

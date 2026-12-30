# core-allzero: ¿empieza cada manera de cerrar la cuerda justo en cero?

> **Nota del 30 de diciembre de 2026, integración 88.** Registrado como R14220 a R14225. Programa repetido, misma salida. En 3.3 la cuenta «lineal cero» es la del reparto AAA AAA | BBB BBB.

- **Eslabón de la ley:** la flecha que falta, de «como mucho 24 ÷ maneras» a «exactamente», y con ella el 2 × 3. **Decisión en 4D que cambia:** esa frase no sustituye a «el sitio se llena» ni elige el 2 × 3; no se añade a la ley.
- **Impuesto:** P = «cada clase girada empieza justo en cero por el lado de las cargas»; supercuerda a la derecha.
- **Deducido:** P no fija ni D ni el orden. La cumplen cuerdas de D = 6 con un 2, de D = 4 con un 3 solo, y de D = 4 con solo doses.
- **Seguir o cerrar:** **se cierra**, por contraejemplo.

## Para el propietario

**La idea.** Hay 1 de energía para gastar. Cada dirección del espacio gasta 1/24 en cada manera de cerrar la cuerda. Si ninguna manera girada empieza por encima ni por debajo de cero, parecía que el gasto tenía que cuadrar:

1. Sin operación: 24 × 1 ÷ 24 = 1. D = 26.
2. Con el signo: 8 × (1 + 2) ÷ 24 = 1. D = 10.
3. Con el signo y el tercio: 2 × (1 + 2) × (1 + 3) ÷ 24 = 1. D = 4.

**Qué falla.** Falta un término. La cuenta completa es

        1 = espacio + lo que empieza por encima de cero + ceros interiores

Los *ceros interiores* son formas de la cuerda en el tiempo donde los estados, contados con sus signos, se cancelan. Todas las maneras pueden empezar en cero y, aun así, sobrar sitio.

**Cuatro cuerdas que cumplen la frase y no son el 2 × 3:**

| Operación | D | Espacio gasta | Lo que falta hasta 1 |
|---|---|---|---|
| media vuelta de dos planos | 6 | 4 × 3 ÷ 24 = 1/2 | 1/2 |
| un tercio, sin signo | **4** | 2 × 4 ÷ 24 = 1/3 | 2/3 |
| signo y media vuelta de tres planos (orden 4) | **4** | 2 × 6 ÷ 24 = 1/2 | 1/2 |
| signo y dos medias vueltas: **solo doses** | **4** | esta cuenta es para una sola operación | – |

Las tres de D = 4 tienen materia distinta de su antimateria. La última no tiene supersimetría ni taquión, y sus siete clases giradas empiezan en cero. *Comprobado con fracciones exactas; sus anomalías se cancelan.*

**¿Es una propiedad de la cuerda?** No. La misma cuerda E8 × E8 de D = 10 se escribe de tres maneras: sin girar nada; con lo girado en cero; y con lo girado en −1/2.

**¿Se vería?** No. Dice que cada clase girada trae alguna partícula sin masa, pero no cuál. En la mejor cuerda de tres familias de M50 los quarks ni siquiera están en las clases giradas. M1, M30, M43, M51 y M56 no la cumplen, y nada observado lo delata.

| | |
|---|---|
| **Impuesto** | la frase P, la supercuerda y qué operación se usa |
| **Observado** | nada que apoye ni contradiga P |
| **Deducido** | P no implica que el sitio se llene |
| **Contraejemplo** | las cuatro cuerdas de la tabla |

**Queda como estaba:** el techo es un máximo, y no hay razón conocida para que se llene.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, nivel árbol. Programa: [core_allzero.py](../scripts/core_allzero.py), unos 12 segundos; salida: [core_allzero.txt](../data/core_allzero.txt).

## 1. Lo que ya estaba

1. **R11381** (core-share): suma de profundidades = (D − 2) × maneras ÷ 24 + ceros. El término que falta en el encargo **ya estaba escrito ahí**.
2. **R11386:** para la igualdad hacen falta *dos* cosas: clases en cero y ningún cero interior. La segunda se había perdido.
3. **R11282:** en signo por tercio (1,1,1)/3, «nada bajo cero» hace que los puntos fijos no pesen a un lazo.
4. **R11480** (core-chain): con «nada bajo cero» y el signo como paso propio quedan D = 10, y D = 4 con orden 4 o 2 × 3.
5. **R11511** (core-min): la energía a un lazo no elige el techo.
6. **R14082, R14088** (core-allways): «ninguna manera es especial» no elige el 2 × 3.
7. **R14147** (core-clocks): el techo no tiene razón conocida para llenarse.
8. **R2463** (Astra): trazas 24, −8, +1 en el techo; cero en los órdenes 8 y 9.
9. **R12181:** la cuenta del techo no se aplica a un grupo de medias vueltas.
10. No he encontrado registros de Astra posteriores a R2463 en los archivos que he mirado. De R2465 solo sé lo que dice el encargo.

## 2. El paso 1 del razonamiento, corregido (R14220)

Sea F la función izquierda con la operación insertada. Tiene peso −(D − 2)/2. Con una sola operación y bloques que se cierran salvo fases, y nada bajo cero salvo la cuerda sin girar:

        1 = (D − 2) ψ/24  +  Σ (comienzos de la traza sobre cero, por sus maneras)  +  ceros interiores

Dos huecos separan P de la igualdad:

- **Ceros interiores.** En orden 2 pueden valer 1/2, y en orden 3, 1/3 o 2/3, en las formas especiales del toro de la hoja. *Comprobado:* F se anula en (1 + i)/2 para la cuerda de orden 2 y en 1/2 + i√3/6 para la de orden 3.
- **Comienzo de la clase y comienzo de la traza no son lo mismo.** Una clase puede tener estados en cero y que sus fases sumen cero.

Al revés sí vale. Si nada empieza bajo cero, «lleno» implica que todas las trazas empiezan en cero y que no hay ceros interiores. **Lleno es más fuerte que P.**

## 3. Los contraejemplos

### 3.1 Un 2 en D = 6 y un 3 en D = 4 (R14221)

| | Orden 2, D = 6 | Orden 3, D = 4 |
|---|---|---|
| Elementos de los dos E8 | E7 × SU(2) en uno, SO(16) en el otro | E6 × SU(3) en los dos |
| Comienzo girado | −1 + 1/4 + 3/4 = **0** | −1 + 1/3 + 2/3 = **0** |
| Ajuste de niveles | 2 (3/2 − 1/2) = 2 | 3 (4/3 − 2/3) = 2 |

Ambas son supersimétricas. En la de orden 3 cada uno de los 27 puntos fijos trae 3 × 3 estados cargados bajo los dos SU(3). La anomalía cierra: 81 − 27 × 3 = 0. Hay materia con mano y **ningún 2**. Ya estaban en la lista de core-tension como parejas sin nada bajo cero; aquí se leen contra P. La de D = 6 es solo un control.

### 3.2 El orden 4 cumple P (R14222)

El encargo decía que ahí P falla, porque faltan 1/2. No es así:

1. Clase de g: −1 + 3/8 + (1/2 + 3/4)/2 = **0**.
2. Clase del signo: −1 + (1 + 1)/2 = **0**, con 256 estados izquierdos en cero.
3. La operación reparte esos 256 por igual entre sus fases y la traza da cero. El 1/2 que falta está en la *traza*, no en el comienzo.

Es la cuerda de R11480 y R11327. No tiene supersimetría, el signo es un paso propio, D = 4 y tiene materia con mano (R11482). **Cumple todo lo que se pedía y no tiene ningún 3.**

### 3.3 Signo y dos medias vueltas (R14223)

Grupo Z2 × Z2 × Z2. En cada clase con media vuelta, un E8 lleva el elemento de E7 × SU(2) y el otro el de SO(16). El signo lleva SO(16) en los dos.

1. Media vuelta de dos planos: −1 + 1/4 + (1/2 + 1)/2 = 0. Signo: −1 + (1 + 1)/2 = 0. **Las siete clases empiezan en 0.**
2. **Sin taquión a ningún tamaño del toro:** solo la clase sin girar baja de cero por la izquierda, y ahí la derecha no baja.
3. **Sin gravitino:** el signo lo quita, y las clases giradas no llegan al nivel izquierdo que necesitaría.
4. **Con mano:** hay 96 cargas con número neto ±16.
5. **Control:** he resuelto dos repartos distintos, los dos con 72 fuerzas. En uno la anomalía lineal no es cero (543 en norma), y la cúbica cumple la relación que permite cancelarla con error 10⁻¹². En el otro la lineal es cero.

No la presento como nueva y no la sigo.

## 4. ¿Depende de la escritura? (R14224)

**Sí.** P habla de la pareja «cuerda de partida y operación». Ejemplo exacto, con interacciones, porque solo cambia la red:

| Escritura de E8 × E8, D = 10 | Clase girada | Espacio |
|---|---|---|
| ninguna operación | no hay; P se cumple en vacío | 8 × 1 ÷ 24 = 1/3 |
| desde Spin(32)/Z2, media vuelta de 16 cargas | 0; P se cumple | 8 × 3 ÷ 24 = 1 |
| desde E8 × E8, desplazamiento de E7 × SU(2) en los dos | **−1/2; P falla** | – |

En la tercera quedan 272 fuerzas y vuelven 224: 496, otra vez E8 × E8. También cambia si el sitio está «lleno».

*Límite:* las dos operaciones actúan solo a la izquierda. Si se exige que actúen en la derecha con su orden completo, este ejemplo no vale. En las tres escrituras de R11003 la izquierda es la misma, y ahí P no cambia.

**Paso 1 de la ley.** E8 × E8 sin operación cumple P con D = 10. P tampoco da el 26.

## 5. Qué significa P y si tiene una razón

**Significado.** A la derecha, un fermión puede tener energía cero con cualquier giro (`core-nosusy`, parte 16 del LEAD). Si la izquierda también está en cero, la clase de g trae un fermión sin masa a nivel árbol. Es decir: *cada clase girada trae alguna partícula ligera.*

**¿Es materia que vemos?** No necesariamente. En la mejor cuerda de tres familias de M50 (core-m50, §3), Q, u y d vienen de la clase **sin girar**, uno por plano. L y e se reparten entre la clase sin girar, la del signo y los puntos fijos. P no dice nada de los quarks.

**¿Se notaría lo contrario?** Una clase con todo pesado solo tendría partículas a la escala de la cuerda. Ningún experimento distingue «no existe» de «es pesada», ni ve de qué clase viene una partícula.

**Razones buscadas:**

- *Energía a un lazo:* no. Los órdenes 4, 8 y 9 cumplen P y pesan +0,028, +0,028 y +0,027 M_s⁴ (R11329). M52, en el techo, es una silla (R11512).
- *Estabilidad:* no. Un comienzo izquierdo bajo cero no es un taquión si la derecha no baja (R11485).
- *Una simetría que intercambie las maneras:* choca con que solo la primera esté bajo cero (R14082).

**P es una elección.** No fuerzo una razón.

## 6. Órdenes 8 y 9

Existen y cumplen P: con 12 maneras y nada bajo cero, el sitio se llena solo. Lo que las separa del 2 × 3:

| | Orden 8 | Orden 9 | ¿Física o aritmética? |
|---|---|---|---|
| Energía girada | +0,028 | +0,027 | física, pero no la pide nada observado: solo cuenta el total |
| Signo como paso propio | imposible (R11328) | imposible, es impar | elección |
| Traza en el primer nivel | 0 | 0 | aritmética |
| Tres familias a nivel 1, sin líneas | no, número par (R11364) | no (R11362, R11363) | **materia, pero solo de esas dos cuerdas** |

No están enfermas. La única diferencia que toca lo observado son las familias, y M50 también necesita líneas para separar color y débil con tres familias.

## 7. ¿Cumplen P nuestras cuerdas?

| Cumplen «nada bajo cero» | No la cumplen |
|---|---|
| M53 (apartada), M54 (laboratorio, k_Y = 7/3), 112 hijas de M50 con dos líneas | M1, M30, M43, M51, M56 |

- Lo leo en los informes guardados; no lo he recalculado. En las hijas con líneas la condición se leyó en los puntos fijos, y la clase del signo *con enrollamiento* sí baja (R11106).
- **Las dos que más se trabajan, M1 y M56, la rompen.** En M56 las clases de g y g² empiezan bajo cero.
- **Dos medias vueltas:** con la inclusión estándar cada clase empieza en −1 + 1/4 + 1/4 = −1/2, y P falla. Con el reparto de §3.3 se cumple. El camino de los doses no decide P.

## 8. Qué deja P en cada paso

| Paso | Lo que P permite | ¿Sale el número? |
|---|---|---|
| 1 | cualquier cuerda sin operación; por ejemplo D = 26 y D = 10 | no |
| 2 | el signo en D = 10; media vuelta en D = 6 | no |
| 3 | en D = 4: órdenes 3, 4, 2 × 3, 8, 9, y grupos de solo doses | no |

**Veredicto: cae, por contraejemplo.** Con las otras frases de core-chain (una operación, signo como paso propio, todo gira), P deja lo mismo que «nada bajo cero»: D = 10, y D = 4 con orden 4 o 2 × 3. Allí no añade nada. Para quitar el orden 4 sigue haciendo falta pedir que el sitio se llene, o un número impar de copias (R11488).

## 9. Límites

- Un autor, sin revisar.
- La fórmula de §2 vale para una operación. Para grupos solo afirmo los comienzos, no una cuenta de maneras.
- §3.3: fermiones cargados sin masa con toro de tamaño genérico y una elección de fases. No he calculado escalares ni energía a un lazo.
- §7 se apoya en informes de esta misma línea.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14220 | 'Every turned way starts exactly at zero on the left' (P) does not imply D - 2 = 24/ways: the balance also has inner zeros, and a class can start at zero while its trace does not; filling the ceiling is strictly stronger than P | symbolic, from R11381; zeros checked numerically |
| R14221 | P holds with one half turn in D = 6 (E7 x SU2 and SO16) and with one third alone in D = 4 ((E6 x SU3)^2, handed matter, anomaly 81 - 81): the balance lacks 1/2 and 2/3 | symbolic, exact fractions |
| R14222 | The order 4 string of R11480 (sign and half turn of three planes, D = 4) meets P: both turned classes start at zero, with 256 left states in the sign class whose phases cancel in the trace; the missing 1/2 is in the trace, not in a start | symbolic, exact fractions; trace numerical |
| R14223 | Sign and two commuting half turns with E7 x SU2 and SO16 elements alternated: D = 4, no supersymmetry, no tree-level tachyon, handed matter, all seven turned classes start at zero and no order three | exact enumeration; anomalies numerical, 1e-12 |
| R14224 | P is not a property of the string: E8 x E8 in D = 10 has writings with no turned class, with turned classes at 0 and at -1/2 (left-only operations) | symbolic |
| R14225 | Verdict: P gives neither 26, 10, 4 nor 2 x 3; within the sentences of R11480 it leaves the same cases as 'nothing turned below zero'; no physical reason or observable for it was found | verdict |

R14226 a R14239 quedan libres. **Mapa:** ningún modelo cambia de estado.

## 11. Comprobaciones y siguiente paso

- Corrido: `core_allzero.py` completo y `ruff` sobre ese archivo. Ni pytest ni Lean.
- **Siguiente paso, uno:** dejar de buscar una frase sobre comienzos de energía. Si se sigue con el techo, la única condición que quita el orden 4 sin pedir que se llene es la traza impar o un número impar de copias. La pregunta es si alguna de las dos tiene una causa física.

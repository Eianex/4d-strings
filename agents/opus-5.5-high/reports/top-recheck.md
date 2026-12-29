**Decisión de la construcción en 4D que cambia: ninguna cuerda de trabajo se cae por el top. El fallo de M26 no estaba en la clase A2³, así que la línea puede volver a M14, M1 y M2. Lo que sí se cierra es una salida de M14: una Z₃ exacta no le arregla el protón.**

# El top de las cuerdas A2³ resiste el filtro completo; lo que les falta es protón, fuerzas y familias ligeras

> **Nota (integración 50, 29 de diciembre de 2026).** Registrado como R10060 a R10066. Repetido al integrar el primer programa en el contenido 27 y en M14: 190 y 221 cúbicos, los mismos tops. El contenido 27 pasa a **en reserva** en el mapa por no tener vacío, no por el top. Los supuestos «no calculado» de R8191 y R8262 se han quitado.

> **Nota (integración 51, 29 de diciembre de 2026).** El orden M14, M1, M2 ya no vale: M1 pasa a **en reserva** (R10164 a R10166, [m1-joint.md](m1-joint.md)). Su top sigue en pie.

Tarea `top-recheck`, `opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10060 a R10066, solo propuestas (R10067 a R10079 libres). Un autor, sin revisar.

Nombres: M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M4 = C14C91A0588D, M5 = E62FC0CF2572, M6 = E16B8B00F3E2, M14 = 40658D881442, M15 = 3D9BBDB6B447, M18 = 774B35277CC6. «Cúbico» = término de tres campos. «Vev» = campo neutro encendido. y_t se da en unidades de g, el acoplo de la fuerza de color en la escala de la cuerda.

| Impuesto | Deducido | Contraejemplo |
|---|---|---|
| Clase A2³ (niveles 2, 2 y 10/3), supersimetría, N = 1, D = 4, tres familias; 43 cuerdas de las listas guardadas | De 10 730 cúbicos permitidos por el filtro débil quedan 9468. 42 de 43 cuerdas conservan un top cúbico | 07068F5DE5B3: el filtro débil le da un top y el momento derecho lo anula |
| Z₃ exacta que protege el protón y D = 0 en las direcciones que conmutan | **No** obliga a dejar materia cargada sin masa. Al revés que en `relations-17` | El contenido 27 es el contraejemplo a aquella relación |
| Lo mismo, y además μ prohibido a todo orden | Queda un U(1) de más **y** al menos una pareja e sin masa, en los 25 casos vistos | Buscado en 72 clases de 21 cuerdas: ninguno |
| Lo mismo en M14 | Quedan siempre dos U(1) de más | Mirados sus 8 caracteres con 0 o 3 singletes netos: ninguno |

## Resultado

1. **Contenido 27: sus dos tops cúbicos existen**, y_t = 2^(1/3) g = 1,26 g. Tampoco cambia su mejor conjunto de campos, que ya estaba hecho con el filtro completo. Sigue sin vacío. *(numerical, dos programas)*
2. **M1, M2 y M14 conservan todos sus tops cúbicos** (1, 1 y 3). Ojo con M1: el top de su mejor vacío nunca fue cúbico, sale con tres vevs o más. *(numerical)*
3. **Los 17 contenidos de R7200 conservan el top.** Solo el 40 pierde entradas (de 3 a 1) y dos de sus tres H_u.
4. **M14 queda más firme y más condenado a la vez.** Sus dos cúbicos de F(89.0) no son cero: el vacío de 21 campos ya no depende de ese supuesto. Pero el cúbico u d d tampoco es cero con los d ligeros: el fallo del protón es real.
5. **La relación de `relations-17` no pasa a esta clase.** Allí cada campo venía en tres copias con las mismas cargas. Aquí cada copia tiene cargas distintas.

## 1. Qué filtro usó la clase

| trabajo | qué comprobaba | ¿faltaba algo? |
|---|---|---|
| Primeras listas: R6665 (filtro «F4»), «top cúbico por cargas» | cargas, sectores, momento H | **sí**: momento derecho e imágenes. Corregido ya en R7173: 17 de 85 cambiaban |
| R7200 (`a2cubed_filters.py`, `a2cubed_rank_tests.py`) | eso, más el momento derecho plano a plano con las raíces del cambio de imagen, más la parte que el intercambio invierte, sumando sobre imágenes, más invariantes ocultos | para los cúbicos, no |
| R6892 (M1) | cargas, D = 0 y protección; el top se toma del filtro anterior | no cambia nada |
| R7902 y R7903 (M1) | reglas G, S, H, P y N, contrastadas en 3854 productos | no para cúbicos |

Lo que falló en M26 se traduce aquí en tres piezas:

- **Clases del retículo izquierdo, bloque a bloque.** Con cargas de 22 componentes las clases van incluidas, salvo la parte que el intercambio invierte. Esa la mira la regla N, y solo tiene sentido si ningún campo está en un sector con intercambio.
- **Momento derecho en cada plano.** Es la regla P. En los planos 1 y 2 solo se conserva la parte que el intercambio deja fija cuando hay un campo de un sector con intercambio.
- **Intercambio de bloques.** Es la suma sobre imágenes de cada campo.

Hay una regla más, hallada después (R7381: media vuelta con W → −W). Cambia términos largos en los casos 5, 6, 12, 20 y 21. No afecta aquí: un cúbico con amplitud calculada distinta de cero la cumple.

## 2. El filtro completo

**Cómo.** Dos programas.

1. El primero filtra por etapas y calcula la amplitud con todas las fases, y la compara con la forma cerrada.
2. El segundo parte de otro motor. Usa el momento entero de 28 componentes, elige las raíces del cambio de imagen por integralidad del retículo y suma sobre imágenes.

**Controles.**

- *Positivo:* el top del contenido 28, conocido, 2^(1/6) g. Sale igual.
- *Negativo:* 07068F5DE5B3 pasa de 1 a 0.
- *Identidades de gauge (Ward):* se cumplen en las 43 cuerdas con error máximo 1,5·10⁻¹⁶. Quitar una componente de un cúbico verdadero las rompería.
- *Entre programas:* mismos estados y mismos cúbicos, uno a uno, en las 43 y en el control. Cero diferencias.
- **Ningún cúbico que pasa el filtro completo vale cero**, entre los 9412 calculados. Los otros 56, todos de M3, llevan un oscilador y no los calculé; su top no está entre ellos.

| cuerda | cúbicos antes → ahora | top antes → ahora | y_t / g | qué cambia |
|---|---:|---:|---|---|
| **27** | 226 → 190 | 2 → 2 | 1,26 (dos) | nada: H_u ligero = 166.0, con su top |
| **M1** | 420 → 371 | 1 → 1 | 1,26 | nada: su mejor vacío ya usaba un top de tres vevs |
| **M2** | 254 → 123 | 1 → 1 | 1,0 | nada: el H_u ligero (5.0) es el del top |
| **M14** | 222 → 221 | 3 → 3 | 1,12 y 1,0 (dos) | dos supuestos pasan a calculados (sección 3) |
| M4 | 174 → 174 | 3 → 3 | 1,12 y 1,0 (dos) | nada |
| B8CDD4279DA2 | 253 → 249 | 3 → 3 | 1,26 (tres) | nada |
| 36ABA3070535 | 167 → 160 | 3 → 3 | 1,12 y 1,0 (dos) | nada |
| 9096D4D703C8 | 175 → 168 | 2 → 2 | 1,26 (dos) | nada |
| EE9FA312E5A0 | 140 → 132 | 1 → 1 | 1,0 | nada |
| C4FEBEC13A70 | 202 → 194 | 1 → 1 | 1,26 | nada |
| 37 | 175 → 171 | 1 → 1 | 1,26 | nada |
| **40** | 341 → 319 | **3 → 1** | 1,12 | se quedan sin top dos de sus tres H_u |
| 47 | 287 → 269 | 4 → 4 | 1,12 (tres), 1,26 | nada |
| 51 | 222 → 214 | 1 → 1 | 1,26 | nada |
| 55 | 257 → 235 | 2 → 2 | 1,12 y 1,26 | nada |
| 65 | 319 → 305 | 4 → 4 | 1,12 (tres), 1,0 | nada |
| 7F5B675CA9CA | 95 → 92 | 1 → 1 | 1,12 | nada |
| FC476E787E1E | 184 → 175 | 1 → 1 | 1,12 | nada |
| 1D979620E344 | 166 → 152 | 1 → 1 | 1,12 | nada |
| 847A0ABC2637 | 181 → 166 | 1 → 1 | 1,12 | nada |
| M15 | 183 → 180 | 1 → 1 | 1,26 | nada |
| **66** | 473 → 329 | **5 → 3** | 1,0 | conserva top en sus tres H_u |
| **M6** | 223 → 206 | **3 → 2** | 1,12 y 1,0 | un H_u de dos se queda sin top |
| **M18** | 207 → 195 | **2 → 1** | 1,12 | un H_u de dos se queda sin top |
| **18** | 277 → 228 | **2 → 0** | – | ya se sabía (R7091): sin top cúbico |

Las otras 18 cuerdas (28, M3, M5, M7, M10, M11, M12, M16, M17, M19, 2, 5, 10, 16, 56, 1DA63C5D8ADB, CAE4CEBD2AE1 y BA989B046878) no pierden ningún top. Todo está en `data/top_recheck_cubic.json`. M27 no tiene supersimetría y su top lo comprueba otra tarea en curso.

## 3. Los mejores conjuntos de campos

Rehice con el segundo programa las ecuaciones F = 0 y las masas de los conjuntos guardados.

| conjunto | grado de W | ecuaciones F, débil → completo | con un solo término, débil → completo |
|---|---:|---:|---:|
| 27, 33 vevs | 8 | 37 → 35 | 2 → 0 |
| 27, 26 vevs | 7 | 33 → 32 | 9 → 11 |
| 27, 30 vevs | 7 | 41 → 37 | 6 → 12 |
| M1, 35 vevs | 7 | 55 → 18 | 14 → 1 |
| M2, 32 vevs | 8 | 26 → 6 | 5 → 0 |
| M14, 21 vevs | 8 | 13 → 1 | 11 → 0 |

Una ecuación con un solo término no se puede anular con todos los campos encendidos.

- **Perder términos ayudó.** Los equilibrios de M1, M2 y M14 existen *gracias* al filtro completo: con el débil, muchas de sus ecuaciones no tendrían solución. Nada de lo publicado en ellos se apoyaba en un término perdido.
- **Coincide con lo guardado.**
  - *27:* 35 términos de W hasta grado 8, y los mismos órdenes de masa que en R7343.
  - *M14:* una sola ecuación, con dos cúbicos y dos términos de grado 8.
  - *M1:* mismo recuento a grados 3, 4 y 7. A grados 5 y 6 yo cuento más (17 y 49 frente a 8 y 16). La tabla de `m1-exact` quitó además los coeficientes que valen cero; no he repetido esa parte. La ecuación suelta de M1 tiene más términos a grado mayor.
- **27 sigue sin poder dar F = 0** en ese conjunto (R7344). Los conjuntos de 26 y 30 vevs siguen fallando.

**M14, los dos supuestos que quedaban** *(numerical)*:

1. *Las dos cúbicas de F(89.0)*, 16.1·41.2 y 57.0·80.1, no son cero. El equilibrio a todo grado de R8191 ya no depende de ello.
2. *El cúbico u d d* existe y no se va al pasar a los d ligeros (con masas hasta 7 vevs; el peso en los ligeros es de un 9 %). Q d L tampoco se va. Los 22 órdenes que le sobran al protón en R8262 no se arreglan con un cero escondido.

**Dependientes** (`scripts/results.py impact`): R7200 tiene 139 dependientes, R6892 uno, R7902 uno, R7903 dos, R8191 tres y R8262 ninguno. **No hay que cambiar el estado de ninguno**, porque ninguno de los seis cae. Conviene quitar el supuesto de coeficientes no calculados en R8191 y R8262.

## 4. ¿Se paga la protección del protón con materia ligera?

**La identidad se cumple.** Para las 22 cargas de cada una de las 43 cuerdas, la suma sobre los estados con color, la de los dobletes y la de hipercarga, divididas por 2, 2 y 10/3, coinciden. *(numerical, error cero en coma flotante)*

**La consecuencia de `relations-17` no.** Allí todo venía en tres copias iguales y la cuenta se dividía por 3. Aquí:

- los campos con carga del Modelo Estándar tienen cargas distintas uno a uno (en 37 de 43 cuerdas todos; en las otras 6 hay de 1 a 9 parejas repetidas, nunca tríos);
- no hay estados de carga eléctrica fraccionaria.

Entonces 3·b(QQQL) = suma de cargas de los vevs, y una carga neta de 3 basta para dejar una Z₃.

**Contraejemplo en una línea:** el contenido 27 tiene tres caracteres de trialidad bariónica con D = 0, sin ningún U(1) de más, con top cúbico y con masa permitida para todas las parejas. Su conjunto de 33 vevs da esas masas hasta orden 8.

**Lo que sí cuesta es proteger el Higgs.** Miré 72 clases de caracteres en 21 cuerdas, con todos los campos permitidos encendidos. Para cada entrada de las matrices de masa, un programa lineal dice si algún número de vevs, a cualquier orden, puede cancelar las cargas.

| | μ permitido a algún orden | μ prohibido a todo orden |
|---|---:|---:|
| sin U(1) de más | 30, todas con masa permitida para todas las parejas | **0** |
| con uno o más U(1) de más | 17; en 4 falta alguna pareja | 25, **y en todas falta al menos una pareja e** |

*Por qué (symbolic, para cargas que los vevs no rompen):* la identidad de anomalías se puede escribir como

    carga de μ = (Yukawas de abajo) − (Yukawas de leptones) + Q + d − L − e,

donde cada letra es la suma de cargas de sus parejas extra (más octetes y tripletes débiles, si los hay). Si todas las masas y Yukawas son neutras, μ también lo es. Para que un U(1) prohíba μ, alguna de ellas tiene que llevar carga, y entonces no aparece nunca. Es de la misma familia que R8244 y R8440; lo nuevo es la lista.

**Precio en las fuerzas** *(numerical, un lazo)*. Con las parejas que faltan entre 1 y 100 TeV y las demás entre 0,001 y 1 veces la escala de la cuerda, el error mínimo de 1/α va de 1,8 a 7,5 según la cuerda (se tolera 0,5). Donde no falta ninguna pareja baja a 0–0,3 en 27, 47, B8CDD4279DA2 y C4FEBEC13A70. Son masas elegidas, no calculadas.

**M14 no escapa.** Tiene 8 caracteres protectores con 0 o 3 singletes netos y D = 0, en dos clases:

| Z₃ | campos encendidos | U(1) de más | parejas sin masa a ningún orden |
|---|---:|---:|---|
| trialidad bariónica | 31 | 2 | ninguna por cargas |
| B + L − 2Y, tres N | 48 | 2 | dos d y una e |

- En la segunda, el Higgs del top sale protegido a todo orden y las tres familias de arriba pueden pesar. Pero las fuerzas fallan por 1,8 o más si esas parejas pesan hasta 100 TeV; pasarían con 10¹¹ GeV, y W no da esa masa.
- **Dos fotones de más** que actúan sobre la materia bastan para apartar las dos.
- Quedan las clases de simetría R 61 y 69 (R8261), que no he tocado.

## 5. Las tres mejores cuerdas supersimétricas hoy

Ninguna da nuestro universo. El orden es un juicio mío: pesa primero que el equilibrio sea verdadero, después el top y las fuerzas.

| | cuerda | qué tiene | qué le falta | elegido / reproducido |
|---|---|---|---|---|
| 1 | **M14** | F = D = 0 a todo grado, ya sin suponer sus dos cúbicos; top cúbico; las fuerzas se juntan con 0,27 | protón (22 órdenes); charm, up, s, d, μ y e sin masa hasta 7 vevs; sobra un par de Higgs; tres parejas sin masa en W; queda un SU(2) oculto | 14 direcciones planas y las supercompañeras, para 3 fuerzas |
| 2 | **M1** | equilibrio que no depende de los números sorteados hasta grado 10; todas las parejas pesan; un par de Higgs | top de tres vevs; fuerzas (3,1 a 3,5); neutrinos (≤ 10⁻¹¹ eV); protón; quedan un quark up, uno down y dos leptones sin masa | nada medido reproducido a la vez |
| 3 | **M2** | top cúbico en su vacío; las tres masas de arriba permitidas; un par de Higgs | equilibrio solo hasta grado 8; a grado 9 se rompe salvo una coincidencia; fuerzas (fallan por 1,1 como mínimo); tres masas de pareja puestas a mano | 7 elegidos, 7 fijos |

**Reserva:** M15 (top cúbico, 28 ecuaciones; las fuerzas fallan por 4 en su punto ordenado). M4 con 25 vevs (solo tres familias y un Higgs, pero las fuerzas fallan por 8). El contenido 27 es el mejor ejemplo de protón protegido con top, pero no tiene vacío: propongo pasarlo de vivo a en reserva.

## Límites

- El filtro es completo para cúbicos. Para términos más largos las reglas son necesarias, no suficientes: los rangos usan un número al azar por término y no miran los invariantes ocultos.
- No busqué vacíos nuevos. Las clases de la sección 4 no son vacíos: F = 0 no se ha mirado y D = 0 es en las direcciones que conmutan.
- La sección 4 toma como mucho 24 caracteres por tipo y cuerda, y solo 0 o 3 singletes netos. En M14 y 27 están todos. Los programas lineales son de coma flotante, sin certificado racional.
- La identidad de μ explica los U(1) que quedan sin romper. No prueba que con todos rotos μ aparezca a orden bajo.
- Dos programas distintos, un solo autor.

## Títulos propuestos para el registro

- **R10060** *(numerical)* In 43 stored A2^3 contents the complete cubic rule keeps 9468 of 10730 cubics, none of the 9412 calculated ones is zero, and only content 18 has no cubic top; 40, 66, M6 and M18 lose part of theirs. *Depende de R7200, R7173, R7091.*
- **R10061** *(numerical)* Content 27 keeps its two cubic Q u H_u, of 2^(1/3) g, and its stored 33-vev set was already built with the complete rule. *R7343, R7344.*
- **R10062** *(numerical)* In M14 the two cubics of F(89.0) and the cubic u d d of the light d quarks are different from zero. *R8191, R8262.*
- **R10063** *(numerical)* In M14 every protecting Z3 with 0 or 3 net odd singlets and Cartan D = 0 leaves two extra U(1); with B + L - 2Y two d pairs and one e pair have no mass term at any order.
- **R10064** *(numerical)* The payment of relations-17 does not hold in A2^3: copies have different charges, and content 27 keeps an exact baryon triality with every charged pair allowed to weigh.
- **R10065** *(numerical; the charge identity symbolic)* In 72 classes of protecting Z3 of 21 A2^3 contents, mu is absent at every order only with an extra unbroken U(1), and then at least one e pair is massless.
- **R10066** *(numerical)* The stored zeros of M1, M2 and M14 need the complete rule: with charges, sectors and H-momentum only, 14, 5 and 11 of their F equations have a single term.

## Siguiente paso exacto

En M14, clases R 61 y 69 de R8261: son las únicas conocidas que permiten las tres matrices de masa y prohíben el intercambio del triplete d. Con `top_recheck_vacua.Set` y sus campos invariantes, comprobar en este orden: (1) cuántos U(1) quedan con D = 0; (2) con el programa lineal, qué parejas no pesan a ningún orden; (3) solo si quedan cero U(1) y ninguna pareja, contar ecuaciones F contra direcciones planas. Son minutos y decide si M14 sigue la primera de la lista.

## Reproducir

Desde `scripts/`, con `PYTHONPATH=../../../src:.`: `top_recheck_cubic.py`, `top_recheck_second.py`, `top_recheck_vacua.py`, `top_recheck_udd.py`, `top_recheck_z3.py`, `top_recheck_pay.py`, `top_recheck_m14z3.py`, `top_recheck_m14_late.py` y `top_recheck_m14_forces.py`; la orden de cada uno está en su cabecera. Datos en `data/top_recheck_*.json`.

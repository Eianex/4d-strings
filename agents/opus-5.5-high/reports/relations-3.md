# Por qué ningún vacío realiza la protección automática, y el caso que sí sale

Tarea `relations-3`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8440 a R8453; solo propuestas. Continúa [relations-2.md](relations-2.md) y corrige una frase suya (sección 1).

# Resultado

**1. La protección automática (R8284, todas las parejas con masa de W) es imposible en toda la construcción A2³ sin media vuelta.** La razón cabe en una línea. En esos retículos la clase de W cumple 3t = 0. El Higgs protegido exige 4t = 0. Las dos juntas dan t = 0, y entonces nada distingue a W y el Higgs queda sin protección.

**2. Hay otro modo de cumplirla, y sale en una construcción completa.** Si una sola pareja extra recibe su masa de K, como el Higgs, la cuenta cierra con t de orden 3. De los 205 contenidos guardados, 34 pasan por cargas y con D = 0. La simetría es siempre la misma: **ninguna partícula del Modelo Estándar la siente**. Solo cambia a las supercompañeras.

**3. Un contenido la realiza con F = 0 y D = 0: M15 = DC325ED092F7.** En ese punto quedan ligeros exactamente tres familias, un H_u, un H_d y una pareja de quarks dobles Q. Las otras 21 parejas extra pesan. Los cinco operadores peligrosos del protón están prohibidos a todo orden.

Lo que falla o limita, primero:

* **Las fuerzas no encajan.** En el punto encontrado fallan por 5,4 en 1/α con las compañeras a 3 TeV. Moviéndose por las direcciones libres bajan a 4,4, no a cero. La causa está localizada (sección 5).
* Los términos cúbicos llevan su tamaño exacto, pero **sus fases y todo lo de grado 4 en adelante son sorteados**. Es un cero de la forma que permiten las cargas, no un vacío demostrado de la cuerda.
* El cero está comprobado hasta @@GRADO@@.
* El contenido 10, con masas por debajo de 20 vevs, @@C10@@.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Por qué no se realiza R8284? | 3t = 0 y 4t = 0 no caben juntas | *symbolic*; que t tiene orden 3 en los 205, *numerical* con enteros |
| ¿Hay alguna salida en A2³? | sí: una pareja {Q}, o {L,e}, {u,d}, {W,W}, con masa de K | *numerical*, enteros exactos |
| ¿Se realiza con F = D = 0? | sí, en M15, con coeficientes sorteados desde grado 4 | *numerical* |
| ¿Tercera relación entre fuerzas? | sí entre enteros: los mismos k y l de E1 y E2 son los cambios de pendiente | *symbolic* |
| ¿Fuerzas de M15? | no | *numerical*, un lazo |

**Elegido y reproducido.** Se eligen el contenido, el conjunto de 53 vevs, el punto en sus 13 direcciones libres y la escala de las compañeras. Se reproduce el tipo de materia, no una cantidad medida. **Predicho si el modelo es bueno:** una pareja de quarks dobles a la escala de las compañeras, y ninguna desintegración del protón por los cinco operadores.

## 1. Por qué no sale: una línea

**Notación.** La clase de un campo son sus cargas módulo las de los vevs. Un término cabe en W si sus clases suman t, y en K si suman 0. μ es la clase de H_uH_d.

* E1, con todas las parejas masivas desde W, da μ = 4t. Que el Higgs sea ligero por simetría pide μ = 0.
* En los 205 contenidos A2³ el grupo de etiquetas es Zʳ × Z₃ y t es el generador del Z₃. Por eso 3t = 0, sea cual sea el conjunto de vevs.
* Luego t = 4t − 3t = 0.

*Hipótesis:* una clase por tipo de materia (lo pide la mezcla medida, R8283), Yukawas y LLH_uH_u en W, un axión universal, vevs cualesquiera. No usa coeficientes, ni el tamaño de los vevs, ni la ecuación F.

**¿Y si μ está en W?** Con t de orden 3 la única solución usa un elemento de orden 9. He recorrido todos los caracteres: 34 contenidos tienen la trialidad bariónica que saldría al reducirla, y ninguno la solución completa. **0 de 205.** Esto no es una identidad: con tres o cuatro parejas de K sí aparecen elementos de orden 9 (contenidos 15, 20 y 51). Corrige la frase de `relations-2` que decía que en A2³ faltan esos elementos.

**Qué construcciones quedan.** Hace falta un factor 2 en la clase de W. En A2³ solo lo da el intercambio de planos con W → −W. Los 98 contenidos con esa media vuelta ya se miraron (R7471, R7493): solo M6 y el contenido 10 tienen una Z₄ᴿ limpia, y M6 cae con coeficientes genéricos (R7442).

## 2. La salida: una simetría que el Modelo Estándar no ve

Con parejas que toman su masa de K, E1 y E2 cambian en dos números enteros:

k = n_Q + n_d + 4n₈ − n_L − n_e − n_W,  l = n_Q − n_u − n_d + n_L − 3n₈ + 2n_W

μ = (4 − k)t,  3(3Q + L) = (8 + l)t − 4μ.

**El Higgs queda protegido con t de orden 3 si y solo si k es 1 más un múltiplo de 3.** Entonces hay dos casos:

| k, l módulo 3 | orden de la simetría | ejemplos | ¿en los 205 contenidos? |
|---|---|---|---|
| 1, 0 o 1, 2 | 9 | {d}, {Q,u}, {8} | nunca, con dos parejas de K o menos |
| 1, 1 | 3 | {Q}, {L,e}, {u,d}, {W,W} | sí, en 76 contenidos por clases |

En el segundo caso la solución segura es única, salvo hipercarga: **toda la materia lleva la clase de θ, la mitad de t, y los Higgs clase 0.** Sus consecuencias son inmediatas:

* Quarks, leptones, bosones y Higgs son neutros. La simetría solo gira gauginos, higgsinos, squarks y sleptones.
* Las Yukawas y LLH_uH_u suman 2θ = t: permitidas.
* QQQL y uude suman 4θ, udd y QdL suman 3θ, LH_u suma θ. Ninguna es 2θ: **prohibidos para cualquier orden mayor que 2.**
* La anomalía viene solo de gauginos e higgsinos. Se cancela si las parejas de K cumplen k = 4 y l = −2, módulo el orden de t. **Esa es la razón de la pareja extra**: con t de orden 2 no hace falta ninguna; con orden 3 hace falta al menos {Q}, {L,e}, {u,d} o {W,W}.

*Symbolic.* La Z₄ᴿ conocida es el caso de orden 2 (Lee y otros, 1009.0905, tal como se cita en `relations-2`). No he buscado si el caso de orden 3 está publicado, y no afirmo que sea nuevo.

**Límite.** Cuando W toma valor en el vacío, la simetría se rompe del todo. Los operadores udd y QdL reaparecen multiplicados por la masa del gravitino sobre la de la cuerda, unas 10⁻¹⁴ o menos. El protón aguanta con ese tamaño, pero la compañera más ligera deja de ser estable: no hay materia oscura automática. *Heuristic; no he calculado las vidas medias.*

## 3. El filtro de los 205 contenidos

Solo números enteros, sin coeficientes. A lo sumo dos parejas con masa de K.

| primera condición que falla | contenidos |
|---|---|
| todas las parejas desde W (R8284) | 205 de 205 |
| una clase por tipo, con dos parejas de K o menos | 77 |
| μ siempre en W | 20 |
| un operador peligroso siempre en W | 32 |
| D = 0 por cargas | 5 |
| más ecuaciones F que direcciones libres | 36 |
| D = 0 con todos los generadores ocultos | 1 (contenido 26) |
| **pasan** | **34** |

La regla k ≡ 1 se cumple en todas las soluciones encontradas con μ de K, sin haberla impuesto. Es una comprobación de E1 en datos independientes.

De los 34, solo el patrón {Q} puede acercar las fuerzas, y en siete contenidos llega a cero con masas libres sobre 10⁻⁴: M15, D5399B351EE1, B33DCE8B5871, A2875013B181, 3D9BBDB6B447, 3992656066ED y B5D572C08D8E. M1 pasa con {L,e}, pero sus fuerzas fallan al menos por 2,7. M4 pasa con {L,e} y le ocurre lo mismo (sección 4).

*Límites:* en 48 contenidos no recorrí los caracteres que además giran campos ocultos; en los otros nunca dieron una solución con todas las cargas rotas. Tres o más parejas de K, fuera.

**El contenido 10.** @@C10LARGO@@

## 4. Las fuerzas antes de elegir masas: la tercera relación

Dos combinaciones no dependen del acoplo común: 1/α₂ + 1/α_Y − (8/3)/α₃ y 1/α₂ − 1/α₃. Una pareja cambia la pendiente de la primera en −2k y la de la segunda en l. **Son los mismos k y l de arriba.** *Symbolic, comprobado con fracciones para las siete clases de pareja.*

Por eso la simetría decide parte de las fuerzas antes de conocer ninguna masa. Con las compañeras a 3 TeV, lo ligero cierra las fuerzas solo si (k, l) ≈ (1,2; −0,4). Los enteros que permite la simetría:

| ligeras | (k, l) | parejas pesadas a 0,01 que hacen falta | ¿permitido en A2³? |
|---|---|---|---|
| {Q,u} | (1, 0) | 1,9 | no aparece |
| {d} | (1, −1) | 3,3 | no aparece |
| ninguna | (0, 0) | 3,3 | exige t de orden 2 o 4 |
| **{Q}** | (1, 1) | 8,8 | sí |
| {u,d} | (1, −2) | 8,0 | sí |
| {L,e} | (−2, 1) | 8,8 | sí |
| {W,W} | (−2, 4) | 19,4 | sí |
| {Q,Q}, {8,8} | — | nunca | — |

**Lectura.** Las clases que A2³ realiza son justo las que piden más ayuda de las parejas pesadas. Los patrones favorables, {d} y {Q,u}, necesitan orden 9 y no aparecen. Es una tensión real entre proteger el protón y unir las fuerzas en esta construcción. No es una prohibición: con muchas parejas a 10⁻³ o 10⁻⁴ se puede.

**Qué decide además t.** El número e^(−2πS) tiene clase −b₃t, con b₃ la pendiente de color de lo ligero. Un término con n de esos factores cabe en W solo si −n·b₃ ≡ 1 módulo el orden de t:

| caso | b₃ | primer n |
|---|---|---|
| sin parejas, orden 2 | −3 | 1 |
| {Q} o {u,d}, orden 3 | −1 | 1 |
| {L,e} o {W,W}, orden 3 | −3 | nunca |

Con n = 1 la escala de rotura sería M_s·e^(−2π/α), con 1/α común cerca de 5,2: unos 5 TeV. Ligaría la escala de las compañeras con el acoplo común y quitaría un número elegido. *Heuristic:* supone que ese término existe con coeficiente uno y que el dilatón se queda ahí. No lo he comprobado.

J1 y J2 de M3 son de Astra; no los toco.

## 5. M15: el cero y lo que contiene

@@M15@@

## 6. Otros contenidos que pasan

@@OTROS@@

## 7. Límites

* La lista de términos sale de las reglas de selección. Un coeficiente permitido puede ser cero en la cuerda exacta.
* Masas y Yukawas: órdenes de magnitud, con el mayor producto de vevs y crecimiento 2,5 por grado.
* Fuerzas a un lazo, sin umbrales de la cuerda.
* Quedan 13 direcciones complejas sin masa a grado 9: módulos ligeros, no estudiados.
* D = 0 con todos los generadores ocultos es numérico; el «no» del contenido 26 sale igual desde arranques distintos, sin certificado exacto.

## 8. Siguiente paso exacto

@@NEXT@@

## Títulos propuestos para el registro

@@TITULOS@@

## Archivos

Desde `agents/opus-5.5-high/scripts`. Prueba dirigida: `M13_SIZES=DC325ED092F7 python relations3_test.py` (enteros k y l, simetría invisible, tabla de 205 y el cero guardado). Pasa.

* [relations3_order9.py](../scripts/relations3_order9.py): caracteres de los 205 contenidos. [relations3_hidden.py](../scripts/relations3_hidden.py): D = 0 con todos los generadores. [relations3_table.py](../scripts/relations3_table.py): la tabla.
* [relations3_forces.py](../scripts/relations3_forces.py) y [relations3_follow.py](../scripts/relations3_follow.py): fuerzas y masas por grados.
* [relations3_labels.py](../scripts/relations3_labels.py), [relations3_sets.py](../scripts/relations3_sets.py), [relations3_tune.py](../scripts/relations3_tune.py), [relations3_point.py](../scripts/relations3_point.py), [relations3_light.py](../scripts/relations3_light.py): conjuntos, ceros, fuerzas y contenido ligero. [relations3_c10.py](../scripts/relations3_c10.py): contenido 10.
* Datos: `data/relations3_*.json`.

Referencias: ninguna abierta en esta tarea; las citadas son las que abrió `relations-2`.

**Decisión del 4D que esta nota cambia:** qué giro debe llevar la próxima cuerda. No basta con que el giro tenga una parte de orden 2. Hace falta, además del giro, **una simetría exacta que gire W y trate igual a las tres familias**. Solo hay dos caminos: una media vuelta que actúa a la vez a izquierda y derecha, o un tercio de vuelta de un plano donde no vivan las familias, y este solo con k_Y = 2 o 3 si no se aceptan parejas extra ligeras.

# TARGET-SYMMETRY: la simetría que debe sobrevivir, y de dónde puede salir

> **Nota (integración 55, 29 de diciembre de 2026).** **Corregido.** El «punto A2³ sin construir» de los apartados 4 y 6 es la clase A2³ ya registrada (R6475, R6520, R7380) sin su segundo giro. La izquierda que casa existe, y también la media vuelta con W → −W; ninguna de las 207 cuerdas examinadas tiene la simetría limpia (R10240 a R10244, [z4r-build.md](z4r-build.md)).

> **Nota (integración 53, 29 de diciembre de 2026).** R10184 miraba solo grupos ocultos de nivel 1 con color de nivel 1. La regla para los demás niveles es R10305: con color de nivel 2, ningún grupo oculto puro de nivel 1 convive con la simetría exacta ([dilaton-target.md](dilaton-target.md)).

> **Nota (integración 52, 29 de diciembre de 2026).** Registrado como R10180 a R10192. La simetría A es un **resultado**, no un modelo «vivo». M6 sigue **apartado** con ella, porque le sobra una ecuación (R7442). S1 y S3 se llaman ahora M30 y M31. Repetidos al integrar `target_symmetry_algebra.py` y `target_symmetry_right.py`: mismos números. `sixth-susy` ya está integrada.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10180 a R10192. Rama `opus-5.5-high/target-symmetry`. Sitios 1 y 2.

## 1. Resultado

**Lo que falla, primero.** Ninguna cuerda guardada que he probado tiene la simetría buscada de forma exacta:

- en las 113 cuerdas del giro 1/6 que tienen la media vuelta adecuada, **0 de 217** medias vueltas dan las clases correctas;
- en los modelos de orden 3 con k_Y = 2 o 3, **0 de 47** hipercargas dan la versión de orden 9.

**Lo que sale bien.**

1. **La simetría mínima es la misma en los siete niveles de Y mirados.** Es de orden 4: la materia tiene clase 1/4, los Higgs 0 y W cambia de signo. Pido que el par de Higgs sea neutro, para que μ falte en W y reaparezca pequeño. Los demás casos así, sin parejas ligeras, tienen orden 8, 9 o 12. *Numérico, órdenes 2, 3, 4, 6, 8, 9 y 12.* Si μ puede tener otra carga hay más, por ejemplo uno de orden 6 con k_Y = 3; ahí μ necesita un campo encendido con la carga exacta.
2. **Hay una versión solo de orden 3**, que no esperaba: orden 9, con W de clase 1/3. Existe sin parejas ligeras **solo si k_Y = 2 o 3**. *Simbólico.*
3. **La parte de orden 2 del giro 1/6 no sirve para esto.** Deja a W quieto. *Numérico, grupo completo.*
4. **Hay un filtro de segundos para el grupo oculto.** Con W → −W, un grupo oculto puro y sin romper debe tener número de Coxeter impar: SU(3) o SU(5) valen; E6, SO(10), SU(2) y SU(4) no. Con W de clase 1/3 debe ser múltiplo de 3: E6 y SU(3) valen. *Simbólico.*

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| QuH_u, QdH_d, LeH_d y LLH_uH_u caben en W | IMPUESTO | – | Neutrinos de Dirac no mirados |
| Un solo axión; niveles k₃ = k₂ = 1; k_Y libre | IMPUESTO | – | Con dos axiones la lista crece |
| Tres familias, un par de Higgs, las demás parejas con masa de W | IMPUESTO | – | También con una pareja, o {L, e}, con masa de K |
| Una clase por tipo de materia | DEDUCIDO (R8283) | simbólico | Solo para la simetría exacta |
| Cargas de tipo SU(5) en el caso de orden 4 | DEDUCIDO | numérico, orden ≤ 12 | Los casos de orden 8, 9 y 12 no lo son |
| Orden 3 con μ neutro y sin parejas ligeras ⇔ k_Y = 2 o 3 | DEDUCIDO | simbólico | De los niveles 5/3, 2, 8/3, 3, 11/3, 14/3, 17/3 |
| Una media vuelta en el giro basta | **CONTRAEJEMPLO** | numérico | (1/6, 1/6, −1/3) al cubo es (−1, −1, 1): W no cambia |
| Las cuerdas 1/6 guardadas la tienen | **CONTRAEJEMPLO** | numérico | 0 de 217 |

## 2. Las cuentas, desde el principio

**Qué es una clase.** Una simetría discreta multiplica cada campo por una fase. La fase se da en fracciones de vuelta: 1/4 es un cuarto de vuelta. Llamo t a la clase de W, el superpotencial, que es la función que da las masas y los acoplos. Un término cabe en W si sus clases suman t. Si t = 0 la simetría es ordinaria; si no, es una simetría R.

**Qué pide nuestro mundo.** Las cuatro masas de la tabla dan u = t − Q − H_u, d = t − Q − H_d, e = t − L − H_d y 2L + 2H_u = t. Quedan pocas incógnitas.

**La anomalía.** La simetría debe sobrevivir a los instantones. Con un axión, eso pide que color, fuerza débil e hipercarga den el mismo desfase, cada uno por su nivel. Lo he puesto en su forma más fuerte: para cada dos flujos magnéticos permitidos m y m′,

> Σ (fase del fermión) · (r·m)(r·m′) = δ · F(m, m′), módulo 1, con F = m₃·m₃′ + m₂·m₂′ + (3k_Y/5) m_Y·m_Y′.

La suma recorre los fermiones, r es la carga y δ es el giro del axión. Los flujos permitidos dependen de k_Y: con k_Y = 3 los estados de la cuerda tienen cargas en tercios, y solo valen los flujos múltiplos de 3.

**La consecuencia.** Eliminando Q, L y δ queda una sola relación entre el par de Higgs, μ = H_u + H_d, y W:

| k_Y | sin parejas ligeras | t = 1/2 con μ = 0 | t = 1/3 con μ = 0 |
|---|---|---|---|
| 5/3 | μ = 4t | sí | no |
| 2 | 54 μ = 162 t | sí | **sí** |
| 8/3 | 10 μ = 22 t | sí | no |
| 3 | 27 μ = 54 t | sí | **sí** |
| 11/3 | 16 μ = 28 t | sí | no |
| 14/3 | 22 μ = 34 t | sí | no |
| 17/3 | 7 μ = 10 t | sí | no |

Por ejemplo, con k_Y = 3 y t = 1/3: 54/3 = 18, que es entero, y μ puede ser 0. Con k_Y = 5/3: 4/3 no es entero. La primera fila es R7360, ya conocida aquí.

## 3. Las simetrías mínimas

Clases módulo hipercarga, sin parejas ligeras y con u d d, Q L d y L L e fuera de W.

| Nombre | Orden | t | Q, u, d, L, e | H_u, H_d | μ | QQQL, u u d e | k_Y |
|---|---|---|---|---|---|---|---|
| **A: cuarto de vuelta** | 4 | 1/2 | todas 1/4 | 0, 0 | prohibido en W, permitido en K | prohibidos en W, permitidos en K | todos |
| **A × trialidad** | 12 | 1/2 | no SU(5) | suma 0 | igual | prohibidos en los dos | todos |
| **B: noveno de vuelta** | 9 | 1/3 | 0, 2/9, 4/9, 5/9, 8/9 | 1/9, 8/9 | igual | prohibidos en los dos | 2 y 3 |
| **C: hexalidad** | 6 | 0 | – | – | **permitido** | prohibidos | todos |

- "Permitido en K" quiere decir que aparece con un tamaño parecido a la masa de los gravitinos dividida por la de la cuerda. Para μ es lo que se quiere. Para el protón es una supresión de unas 10¹⁵ veces si los supercompañeros pesan unos TeV. *Heurístico.*
- En B, Q L d y L L e también están permitidos en K, pero u d d no. El protón necesita los dos.
- En A el Higgs lleva cargas de SU(5) sin haberlas impuesto. B **no** es de tipo SU(5).
- Con una pareja Q con masa de K hay además una solución de orden 3 a k_Y = 5/3, 2, 3 y 14/3; con {L}, a 2 y 3. Es la regla de R8442, escrita para otros niveles.

**Una corrección a R8573.** Decía que con k_Y = 3 y t = 1/2 μ puede ser 0 o t. Con los flujos enteros sale 27 μ = 54 t, y si la simetría es de orden 2ᵃ entonces μ = 2t. Para t = 1/2, μ es neutro. El Higgs sí queda protegido, si los estados de carga fraccionaria pesan. R8440 vale para k_Y = 5/3: su "4t = 0" es la primera fila de la tabla.

**Con lo publicado.** He abierto cinco artículos. A es la Z₄ᴿ que [1009.0905](https://arxiv.org/abs/1009.0905) da como única compatible con SO(10). [1102.3595](https://arxiv.org/abs/1102.3595) da los órdenes 4, 6, 8, 12 y 24 con cargas de SU(5) sin fijar k_Y como aquí. C es la hexalidad de [hep-ph/0512163](https://arxiv.org/abs/hep-ph/0512163), que también da la trialidad. [1012.4574](https://arxiv.org/abs/1012.4574) obtiene A en una cuerda a partir de un plano con giro de orden 2. No afirmo novedad para nada de esto, tampoco para B: no la he buscado a fondo.

**Las familias.** La simetría exacta no puede distinguirlas, porque pondría ceros en la mezcla de quarks. Las masas pequeñas piden un segundo factor, **roto** por un campo de valor ε. Con coeficientes de tamaño uno, el peor cociente falla por un factor 285 con Z₂, 14 con Z₃ (ε = 0,01), 5 con Z₄ y 3 con Z₆ (ε = 0,1). *Heurístico: las masas medidas están puestas de memoria, a un factor 2.*

## 4. De dónde puede salir

**Regla.** W gira según el determinante del giro en los tres planos de la derecha. En el punto E6 los giros se dividen en dos clases:

| Giro de la derecha | Fases posibles de W | ¿Trata igual los planos que deben ser iguales? |
|---|---|---|
| dentro del grupo de Weyl, conmuta con (1/3, 1/3, 1/3): 648 | 0, 1/3, 2/3 | solo las 3 potencias del propio giro, con fase 0 |
| dentro del grupo de Weyl, conmuta con (1/6, 1/6, −1/3): 72 | 0, 1/3, 2/3 | solo las 6 potencias del propio giro, con fase 0 |
| los anteriores por −1 | se suma 1/2 | sí, −1 trata igual a los tres |

*Numérico, los dos grupos completos.* De aquí salen tres respuestas.

1. **¿Basta con giros de orden 3 para la simetría A?** Con W → −W hace falta un elemento de orden par, eso es aritmética. Pero no hace falta que esté en el giro que define la cuerda: puede ser una simetría que sobra. Al revés, un giro con parte de orden 2 no la garantiza.
2. **¿De dónde sale entonces A?** En el punto E6, de −1 en la derecha acompañado de una transformación de orden 2 en la izquierda que intercambie las clases de la red. Es una propiedad de la red izquierda y de V, no del ángulo.
3. **¿Y B?** De girar 1/3 un solo plano. En el punto E6 eso distingue los planos 1 y 2, así que falla si dos Q ligeras son esos dos planos, como en S1. Hace falta un punto donde los planos giren por separado (A2³) y que las familias no sean copias del plano que gira.

**Regla de las parejas sueltas.** Extiende R8570, que era para la media vuelta. Un trío sin torcer tiene, al girar un plano, clases c + 3, c, c en novenos. Los tríos torcidos quedan enteros. Si un tipo de campo tiene un solo trío sin torcer y nada lo compensa, en la clase c quedan 2 campos módulo 3, y no pueden quedar tres familias iguales. *Simbólico.* Con los dobletes pasa lo contrario: un trío suelto deja justo un par de Higgs con μ protegido.

**Hipótesis de esta sección.** Simetría exacta; heterótica perturbativa; un axión; las parejas extra pesan por W; punto E6 en la tabla; familias iguales que son copias del mismo tipo.

## 5. Las cuerdas guardadas

**Giro 1/6 (rama sixth-susy).** De 1 225 soluciones, 405 tienen una transformación izquierda que intercambia clases y deja quietos color, fuerza débil e Y. Con D = 0 y fuerzas posibles quedan 193, en 113 cuerdas.

- S1 no tiene ninguna. En S2 y S4 mueve Y. En S3 conjuga el color. **Ninguna de las cuatro sirve para A.**
- Para cada media vuelta he recorrido todos los elementos de orden 4 posibles, buscando materia 1/4, Higgs 0 y masa para las demás parejas. **0 de 217.**
- S1 y S3 tienen un E6 oculto puro, de número 12. Eso prohíbe A con una cuenta de una línea.

**Orden 3 con líneas (w-minus).** Hay modelos con k_Y = 3, tres familias, top a primer orden y E6 oculto, que es justo lo que pide B. R8572 los cerró buscando solo W → −W, en octavos. He repetido la cuenta para B, en novenos, en los siete modelos con k_Y = 2 o 3 que encontré: 47 hipercargas, **0 soluciones**. En 14 de ellas basta la regla del trío suelto, y ahí coincide con el programa.

### Lo que puede llevar la simetría

| Candidato | Qué simetría | Prueba barata que decide |
|---|---|---|
| **M6** (E16B8B00F3E2) | A, ya la tiene limpia (R7381, R7471) | ninguna nueva: le sobra una ecuación (R7442). Es el único punto de partida real |
| Mismo giro (1/6, 1/6, −1/3), otra red izquierda | A | en orden: ¿hay media vuelta que deje quietos color, débil e Y?; ¿son impares los grupos ocultos puros?; ¿salen las clases? Segundos por cuerda |
| **Punto A2³ de la derecha con ángulos (1/6, 1/6, −1/3)** | B, girando el plano 3 | ¿existe una izquierda que case con los giros de 1/6?; ¿k_Y = 2 o 3?; ¿ningún tipo de quark o e con un trío suelto? |

La tercera es una *conjetura*. En ella el plano distinto es a la vez el que gira W, y los planos 1 y 2 quedan iguales. En A2³ un giro de 1/6 intercambia clases, así que la izquierda tiene que girar también: no es gratis.

**Mejor versión aproximada, si no aparece ninguna exacta.** Paridad de materia exacta (la tiene S1) y la simetría A rota por valores pequeños. No da el tamaño de μ: habría que calcularlo.

## 6. Libro de cuentas

| Tipo | Contenido |
|---|---|
| Elegido | un axión, tres familias, un par de Higgs, neutrinos por LLH_uH_u, órdenes hasta 12 |
| Reproducido | ninguna medida. La tabla de familias dice qué falta, no lo ajusta |
| Reservado | masas de quarks y leptones, mezcla, vida del protón |

**Estados del mapa.**

- Simetría A: **vivo**, como objetivo de la próxima cuerda.
- Simetría B con k_Y = 2 o 3: **abierto**. Existe en el papel; ninguna cuerda la tiene.
- S1 a S4 para A exacta: **apartado**. Siguen en su estado para lo demás.
- Los siete modelos w-minus para B: **descartado** solo para B exacta sin parejas ligeras, en las hipercargas probadas.
- Punto A2³ con ángulos 1/6: **abierto**, sin construir.

## 7. Comprobaciones y límites

Comprobado:

- Los flujos dan F entera en los siete niveles.
- La lista de órdenes 2 a 6 coincide con un segundo programa que no usa el atajo Q = 0.
- El espectro es simétrico bajo las 217 medias vueltas.
- Las anomalías mixtas de la media vuelta coinciden entre todos los grupos simples que deja quietos: 117 de 117. Las del tercio de vuelta, 33 de 33.
- Control del buscador: en 15 de 15 casos encuentra un elemento plantado al azar.

Límites:

- Un autor, sin revisar. Es el mismo autor para programa y control.
- Las 193 soluciones vienen de una lista que sixth-susy declara incompleta en tres sitios.
- La cuenta de A exige que **todas** las parejas extra pesen por W. Con parejas de masa K no la he hecho en las cuerdas.
- En w-minus hay modelos cuya lista de hipercargas quedó cortada (0 a 3 y 17). El 1 tiene k_Y = 3, pero cae por la regla del 27. No he revisado si otros tienen k_Y = 2 o 3 fuera de las líneas impresas.
- He usado D = 0 donde ya estaba calculado. F = 0 no está mirado. No hay ningún vacío resuelto.
- El signo de los osciladores en B se fija con el giro total de los tres planos, no con las anomalías, que no lo ven.
- No es un cierre de ninguna clase.

## 8. Títulos propuestos

| ID | estado | título |
|---|---|---|
| R10180 | symbolic | *With one axion and k3 = k2 = 1 the anomalies leave one relation A (Hu + Hd) = B t; (A, B) = (1, 4), (54, 162), (10, 22), (27, 54), (16, 28), (22, 34), (7, 10) at k_Y = 5/3, 2, 8/3, 3, 11/3, 14/3, 17/3* |
| R10181 | numerical | *Up to order 6 the only symmetry with a neutral mu, no light extra pair and udd, QdL, LLe outside W is Z4R with matter 1/4 and Higgs 0, at all seven levels; its SU(5) form is not imposed* |
| R10182 | symbolic | *Without light extra pairs W can have a class of order 3 with a neutral mu only at k_Y = 2 and 3, of the seven levels; the symmetry has order 9 and is not of SU(5) form* |
| R10183 | symbolic | *At k_Y = 3 a symmetry of order 2^a has Hu + Hd = 2t when the anomaly is taken with whole fluxes: corrects R8573* |
| R10184 | symbolic | *An unbroken hidden simple group without charged matter needs an odd Coxeter number for Z4R, and a multiple of 3 for W of class 1/3 with neutral mu and no light pairs* |
| R10185 | numerical | *At the E6 point the Weyl turns that commute with (1/3,1/3,1/3) or (1/6,1/6,-1/3) turn W only by thirds; W -> -W needs -1 on the right with a left involution that exchanges the classes* |
| R10186 | numerical | *The turns that treat alike the equal planes are the powers of the twist, with W fixed: at the E6 point an order 3 R symmetry always tells planes 1 and 2 apart* |
| R10187 | numerical | *405 of 1225 stored solutions of the 1/6 twist have a class-exchanging left automorphism that fixes colour, weak force and Y; S1 to S4 have none* |
| R10188 | numerical | *The half turn of these strings has equal mixed anomalies with every simple factor it leaves alone: 117 of 117* |
| R10189 | numerical | *None of the 217 half turns of the 193 solutions with D = 0 and possible forces gives the classes of Z4R with every extra pair massive from W* |
| R10190 | symbolic | *The rule of two plus one (R8570) holds for the 1/3 turn of one plane* |
| R10191 | numerical | *None of 47 hypercharges with k_Y = 2 or 3 in seven order 3 models has the order 9 symmetry* |
| R10192 | heuristic | *A broken family factor with one field needs order 6 to come within a factor 3 of all mass ratios and mixings; order 3 misses by 14* |

R10193 a R10199 quedan sin usar. **Para integrar:** nota en R8573 (R10183), en R8440 (vale para k_Y = 5/3) y en R8572 (buscaba solo orden 2; ver R10191).

## 9. Siguiente paso exacto

Buscar primero el álgebra de la izquierda, sin espectro. Para el punto derecho A2³ con ángulos (1/6, 1/6, −1/3), listar los giros izquierdos que casan con las clases y dejan rango bastante para color, débil e Y. Si no hay ninguno, B queda sin origen en este giro y la próxima cuerda debe buscar A con el filtro de la tabla: media vuelta, grupos ocultos impares, clases. Las dos listas son finitas y cortas.

## 10. Cómo repetirlo

| Programa | Qué hace |
|---|---|
| `scripts/target_symmetry_algebra.py` | relaciones y lista de simetrías hasta orden 12 |
| `scripts/target_symmetry_right.py` | giros de la derecha en el punto E6 |
| `scripts/target_symmetry_flip.py`, `target_symmetry_count.cpp` | la media vuelta en las cuerdas 1/6: anomalías y búsqueda |
| `scripts/target_symmetry_order9.py` | B en los modelos de orden 3 |
| `scripts/target_symmetry_flavour.py` | el factor de familias |

`target_symmetry_flip.py` necesita `sixth_susy_engine.py` y `sixth_susy_parity.py` de la rama `opus-5.5-high/sixth-susy`, que aún no está integrada. Datos en `data/target_symmetry_*.json`. Corrido: estos cinco programas y `ruff`. No he corrido pytest.

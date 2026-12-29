# Por qué ningún vacío realiza la protección automática, y el caso que sí sale

> **Nota (integración 52, 29 de diciembre de 2026).** R8440 vale para k_Y = 5/3, el nivel de A2³: su 4t = 0 es la primera fila de una tabla con siete niveles (R10180, [target-symmetry.md](target-symmetry.md)).

Tarea `relations-3`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8440 a R8452; solo propuestas. Continúa [relations-2.md](relations-2.md) y corrige una frase suya (sección 1).

> **Correcciones del 27 de diciembre de 2026 (integración 30).**
> 1. De los 34 contenidos que pasan por cargas, **solo 19 conservan el espectro ligero** (R8621, [m15-physics.md](m15-physics.md)): 15 con {Q}, 4 con {L,e} y ninguno con {u,d}. M1 y M4 caen. El patrón {W,W} resuelve las clases en cinco contenidos, pero no está entre los 34.
> 2. **El cero de M15 no está completo.** Faltan 17 de sus 28 ecuaciones F, que aparecen desde grado 13 o 15 (R8630). Las 15 direcciones «libres» lo son solo hasta grado 12.
> 3. «Solución única» (sección 2, R8443) vale para una simetría que sea un carácter de orden 3, no para todo t de orden 3. Lo limita Astra con un contraejemplo en Z₆ (nota `astra-proton-classes.md`, commit c1c36ed2).
> 4. «El protón aguanta» (límite de la sección 2) no se sostiene en los puntos guardados: las parejas d pesadas lo desintegran en seis de siete (R8625).
> 5. **Etiqueta.** Aquí M16 es DC325ED092F7. Desde este día M16 designa a B5D572C08D8E; en los demás textos, DC325ED092F7 va con su código.

# Resultado

**1. La protección automática (R8284, todas las parejas con masa de W) es imposible en toda la construcción A2³ sin media vuelta.** La razón cabe en una línea. En esos retículos la clase de W cumple 3t = 0. El Higgs protegido exige 4t = 0. Las dos juntas dan t = 0, y entonces nada distingue a W y el Higgs queda sin protección.

**2. Hay otro modo de cumplirla, y sale en una construcción completa.** Si una sola pareja extra recibe su masa de K, como el Higgs, la cuenta cierra con t de orden 3. De los 205 contenidos guardados, 34 pasan por cargas y con D = 0. La simetría es siempre la misma: **ninguna partícula del Modelo Estándar la siente**. Solo cambia a las supercompañeras.

**3. Dos contenidos la realizan con F = 0 y D = 0.** El mejor es **M15 = 3D9BBDB6B447**: 42 vevs, el mayor 0,32, y el cero sigue ahí grado a grado hasta el 12. Quedan ligeros exactamente tres familias, un H_u, un H_d y una pareja de quarks dobles Q. Las otras 15 parejas extra pesan. Los cinco operadores peligrosos del protón están prohibidos por la simetría.

Lo que falla o limita, primero:

* **Las fuerzas no encajan.** En el punto de M15 fallan por 4,7 en 1/α con las compañeras a 3 TeV. Moviéndose a propósito por las direcciones libres bajan a 3,3, y a 2,2 solo si el acoplo común se hace fuerte (α ≈ 1). Nunca a cero.
* **Las masas de las familias ligeras tampoco.** En ese punto la segunda familia sale unas mil veces demasiado ligera.
* Los términos cúbicos llevan su tamaño exacto, pero **sus fases y todo lo de grado 4 a 12 son sorteados**. Es un cero de la forma que permiten las cargas, no un vacío demostrado de la cuerda.
* **El contenido 10**, con masas por debajo de 20 vevs, queda **sin decidir**: ningún conjunto pasa en 20 minutos, pero la búsqueda no se agotó.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Por qué no se realiza R8284? | 3t = 0 y 4t = 0 no caben juntas | *symbolic*; que 3t = 0 en los 205, *numerical* con enteros |
| ¿Hay alguna salida en A2³? | sí: una pareja {Q}, o {L,e}, {u,d}, {W,W}, con masa de K | *numerical*, enteros exactos |
| ¿Se realiza con F = D = 0? | sí, en M15, con coeficientes sorteados | *numerical*, tres sorteos de tres, hasta grado 12 |
| ¿Tercera relación entre fuerzas? | sí entre enteros: los k y l de E1 y E2 son los cambios de pendiente | *symbolic* |
| ¿Encajan las fuerzas de M15? | no | *numerical*, un lazo |

**Elegido:** el contenido, el conjunto de 42 vevs, el punto en sus 15 direcciones libres, qué pareja toma su masa de K y la escala de las compañeras. **Reproducido:** el tipo de materia ligera. **Ninguna cantidad medida.** **Predicho si el modelo es bueno:** una pareja de quarks dobles a la escala de las compañeras, y que el protón no se desintegre por los cinco operadores.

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

De los 34, solo el patrón {Q} puede acercar las fuerzas, y en siete contenidos llega a cero con masas libres sobre 10⁻⁴: M15, M16 = DC325ED092F7, D5399B351EE1, B33DCE8B5871, A2875013B181, 3992656066ED y B5D572C08D8E. M1 pasa con {L,e}, pero sus fuerzas fallan al menos por 2,7. M4 también, y falla al menos por 5,4 (sección 4).

*Límites:* en 48 contenidos no recorrí los caracteres que además giran campos ocultos; en los otros nunca dieron una solución con todas las cargas rotas. Tres o más parejas de K, fuera.

**El contenido 10.** Repetí el árbol completo de conjuntos con una sola condición cambiada: cada masa debe salir de un término real de 20 vevs o menos. Con los 42 vevs encendidos, todas las parejas la tienen, así que no hay un «no» inmediato. En 20 minutos y 26 rondas el árbol propuso cerca de mil conjuntos y ninguno sobrevivió: 1875 cortes nuevos porque aparece un término F de más, 28 por una pareja sin masa y 13 por las ecuaciones. **No se agotó: no hay conclusión.** Dentro del orden 4 sigue siendo el único candidato.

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

## 5. M15 y M16: los ceros y lo que contienen

**El conjunto.** M15 tiene sector oculto SU(3) × SU(2)² y, sobre las tres familias, estas parejas extra: 1 Q, 6 d, 4 L, 4 e y un triplete débil. Un programa de números enteros eligió 42 vevs con el patrón {Q}, sin sortear coeficientes. Bastó una pasada.

**El cero.** Solo quedan 11 ecuaciones F, las 11 independientes, y todas las D ocultas.

| sorteo | mayor vev | V a grado 12 | cuánto se mueve un vev típico del grado 11 al 12 | equilibrio |
|---|---|---|---|---|
| 1 | 0,324 | 2·10⁻¹¹⁹ | 0,08 % | grado 3: 0,033; grado 12: 4·10⁻⁷ |
| 2 | 0,324 | 7·10⁻¹²⁰ | 0,14 % | grado 3: 0,037; grado 12: 5·10⁻⁷ |
| 3 | 0,438 | 2·10⁻¹³⁹ | 0,5 % | grado 3: 0,33; grado 12: 0,007 |

La última columna es el tamaño del mayor término de cada grado. En los dos primeros baja cien mil veces: la serie está controlada **en las ecuaciones F**, con coeficientes sorteados de tamaño uno. D = 0 pide por sí sola un vev de al menos 0,31, así que no se puede bajar más. Entre los grados 8 y 12 no aparece ninguna ecuación nueva. Quedan 15 direcciones complejas libres.

**Qué queda ligero.** Contado clase a clase en las matrices de masa, con cinco sorteos: tres Q, tres u, tres d, tres L y tres e; una pareja Q; un H_u y un H_d. La cuarta e y su compañera son las que se comen dos vectores rotos.

**Masas pesadas en ese punto**, en unidades de la cuerda y en orden de magnitud:

* d: 0,09; 0,04; 10⁻³; 2·10⁻⁴; 10⁻⁸; 5·10⁻¹⁰.
* L: 0,15; 2·10⁻⁴; 2·10⁻⁴; 4·10⁻⁸.
* e: 0,23; 0,1; 10⁻⁷; 2·10⁻¹¹.
* Triplete débil: 4·10⁻⁸.

Las más ligeras salen de productos de 14 a 19 campos. **Son las menos seguras:** dependen de términos que no he puesto en F.

**Familias.** Las tres Yukawas tienen rango 3. La tercera familia sale con up y down entre 0,1 y 0,7. La segunda cae a unas 10⁻⁶, y el leptón mayor a unas 10⁻⁵. **No sirve:** el encanto y el tau piden unas mil veces más.

**Fuerzas.** Un lazo, con todas las masas de la lista en ese mismo punto:

| punto de M15 | compañeras | fallo en 1/α a grado 12 | 1/α común |
|---|---|---|---|
| el del cero (grado 11) | 3 TeV | 4,7 | 1,7 |
| el del cero (grado 11) | 10⁶ GeV | 3,9 | 4,8 |
| movido hacia las fuerzas | 10⁶ GeV | 2,8 | 6,4 |
| movido hacia las fuerzas | 3 TeV | 3,3 | 2,4 |
| movido más, vevs hasta 10⁻⁶ | 3 TeV | 2,2 | 1,0 |

La última fila no vale como teoría débil: α ≈ 1. En el punto de la cuarta fila la Yukawa mayor de tipo up baja a entre 0,001 y 0,02, así que acercar las fuerzas estropea el top.

*Causa probable.* Las cargas dejarían llegar a cero con las masas libres. Pero dos parejas e y una d toman su masa de un término cúbico con vevs que D = 0 mantiene grandes, y no bajan de 0,1. *Heuristic: la búsqueda es local, no demuestra que sea imposible.*

**M16 = DC325ED092F7, el segundo.** Con 53 vevs hay cero en tres sorteos de tres, pero se pierde a grado 10 por una ecuación nueva. Quitando seis vevs vuelve a existir a grados 10, 11 y 12, con el mayor en 0,56: demasiado grande para fiarse de la serie. Contenido ligero idéntico y Yukawas mejores (up 0,7; 0,2; 0,002). Sus fuerzas fallan por 5,4 a 3 TeV, y por 4,4 moviendo el punto.

**Lectura.** La protección, la materia y F = D = 0 caben juntas. Las fuerzas y las masas de las familias ligeras no caben, de momento, en el mismo punto.

## 6. Otros contenidos que pasan

| contenido | patrón | conjunto por cargas | cero |
|---|---|---|---|
| M15 | {Q} | sí, 42 vevs | sí, hasta grado 12 |
| M16 | {Q} | sí, 53 y 47 vevs | sí, con las reservas de arriba |
| M16 | {u,d} | sí, 64 vevs | no probado |
| A2875013B181 | {Q} | sí, 49 vevs | no en 16 arranques a grado 7 |
| D5399B351EE1, B33DCE8B5871, 3992656066ED, B5D572C08D8E | {Q} | sin respuesta en el tiempo dado | — |
| M1 | {L,e} | no en el primer conjunto de vevs neutros; dos sin mirar | — |
| M4 y los demás | {L,e} o {u,d} | no probado | — |

## 7. Límites

* La lista de términos sale de las reglas de selección. Un coeficiente permitido puede ser cero en la cuerda exacta.
* Masas y Yukawas: órdenes de magnitud, con el mayor producto de vevs y crecimiento 2,5 por grado.
* Fuerzas a un lazo, sin umbrales de la cuerda.
* Quedan 15 direcciones complejas sin masa a grado 12 en M15: módulos ligeros, no estudiados. Los módulos de forma y el dilatón no están fijados.
* D = 0 con todos los generadores ocultos es numérico; el «no» del contenido 26 sale igual desde arranques distintos, sin certificado exacto.

## 8. Siguiente paso exacto

1. **Sustituir los sorteos por números exactos en M15.** Son solo 11 ecuaciones F: calcular las fases cúbicas y los términos de grado 5, que son los siguientes en tamaño. Si alguno se anula, el cero puede cambiar.
2. **Fuerzas y Yukawas juntas.** Buscar en las 15 direcciones libres un punto con el top cerca de uno, el tau cerca de 10⁻² y el fallo de fuerzas menor que 1, con 1/α común mayor que 4. Si las dos e y la d de masa cúbica lo impiden, la cota sale de D = 0 y se puede escribir con enteros.
3. Terminar la búsqueda de conjuntos {Q} en los cuatro contenidos sin respuesta, y el árbol del contenido 10 a 20 vevs.

## Títulos propuestos para el registro

* R8440 (symbolic): *Weak-scale protection with every exotic pair massive from W is impossible in A2^3 without an extra half turn: 3t = 0 and 4t = 0 give t = 0*.
* R8441 (numerical, integers): *None of the 205 stored contents lifts baryon triality to the order-9 solution with all pairs from W*.
* R8442 (symbolic): *With pairs from K the Higgs is protected by a class t of order 3 if and only if k = 1 mod 3*.
* R8443 (symbolic): *For k = l = 1 mod 3 the safe solution is unique up to hypercharge: matter has the class of theta and the Higgs class 0; the five proton operators are forbidden for every order above 2*.
* R8444 (symbolic): *Its anomaly comes from gauginos and higgsinos only and needs k = 4, l = -2 modulo the order of t*.
* R8445 (numerical, integers): *34 of the 205 contents realise it by charges with D = 0; only patterns {Q}, {L,e}, {u,d}, {W,W}*.
* R8446 (symbolic): *The integers k and l of the class relations are the changes of slope of the two force combinations*.
* R8447 (numerical, one loop): *Least heavy thresholds for each allowed pattern of light pairs*.
* R8448 (symbolic for the class, heuristic for the scale): *Class of exp(-2 pi n S): first allowed n is 1 for {Q} and {u,d}, never for {L,e} and {W,W}*.
* R8449 (numerical, drawn coefficients): *M15 has F = D = 0 with 42 vevs, largest 0.32, followed from degree 8 to degree 12*.
* R8450 (numerical): *Light matter of M15 at the zero: three families, one Higgs pair and one Q pair*.
* R8451 (numerical, order of magnitude): *The forces of M15 miss by 4.7 at the zero and by 3.3 after moving along the free directions at 3 TeV*.
* R8452 (numerical, drawn coefficients): *M16 has the same light matter; its 53-vev zero is lost at degree 10 and a 47-vev zero survives to degree 12 with a vev of 0.56*.
* R8453 a R8459: libres. El contenido 10 no deja resultado que registrar.

## Archivos

Desde `agents/opus-5.5-high/scripts`. Prueba dirigida: `M13_SIZES=3D9BBDB6B447 python relations3_test.py` (enteros k y l, simetría invisible, tabla de 205 y los tres ceros guardados de M15 a grado 12). Pasa.

* [relations3_order9.py](../scripts/relations3_order9.py): caracteres de los 205 contenidos. [relations3_hidden.py](../scripts/relations3_hidden.py): D = 0 con todos los generadores. [relations3_table.py](../scripts/relations3_table.py): la tabla.
* [relations3_forces.py](../scripts/relations3_forces.py) y [relations3_follow.py](../scripts/relations3_follow.py): fuerzas y masas por grados.
* [relations3_labels.py](../scripts/relations3_labels.py), [relations3_sets.py](../scripts/relations3_sets.py), [relations3_tune.py](../scripts/relations3_tune.py), [relations3_point.py](../scripts/relations3_point.py), [relations3_light.py](../scripts/relations3_light.py): conjuntos, fuerzas y contenido ligero; los ceros salen de `m13_zero.py` y [relations3_high.py](../scripts/relations3_high.py). [relations3_c10.py](../scripts/relations3_c10.py): contenido 10.
* Datos: `data/relations3_*.json`.

Referencias: ninguna abierta en esta tarea; las citadas son las que abrió `relations-2`.

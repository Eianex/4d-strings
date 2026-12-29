# Conjuntos de vevs controlados: un cero de F y D a todos los grados, y por qué no es todavía un universo

> **Nota de la integración 26 (27 de diciembre de 2026).** 40658D881442 se llama M14 en los textos. Los mínimos de fuerzas de la sección 1 usan compañeras de 3 TeV o más; con 1 TeV o más salen algo menores (0,56 para M1 a M3; R7889). Son cotas con masas entre 0,01 y 1 y un solo lazo: no descartan M4 ni M12.

> **Nota (integración 50, 29 de diciembre de 2026).** Las dos cúbicas de F(89.0) y el cúbico u d d de M14 están ya calculados y **no son cero** (R10062). El equilibrio de 21 campos no depende de ese supuesto, y el fallo del protón es real.

> **Nota (integración 52, 29 de diciembre de 2026).** M14 pasa a **en reserva**. Las clases 61 y 69 permiten matrices completas solo si algunas parejas se quedan fuera de W a mano; cuando W da masa a todas las que puede, los rangos son (3, 3, 1) y (2, 2, 1) (R10121, [m14-vacuum.md](m14-vacuum.md)).

Tarea `controlled-sets`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8190 a R8199 y R8260 a R8265. Sin PR. Un autor.
Contenido principal: C40 = 40658D881442 (tres familias, 14 pares extra: 2 e, 3 L, 3 Q, 6 d). M4 = C14C91A0588D, M7 = 0EF54B38C4FD, M12 = 681DC3917E31, C16 = 16379E18B17C, C6B = 6B11292C04FB, C69 = 16957C343A8B.

## Resultado

**1. Ningún punto cumple todo a la vez.** El mejor falla en el protón y en las masas de las familias ligeras.

**2. Hay un cero de F y D a todos los grados (conjunto A, 21 vevs, C40).** Solo una ecuación de F tiene términos, y se cancela entre dos cúbicas. Las demás no reciben ningún término a ningún grado. W = 0 a todos los grados. V < 10⁻¹¹⁶, mayor vev 0,28. Tienen masa en W 11 de los 14 pares extra, hay una Yukawa cúbica del top, y las tres fuerzas se juntan con error 0,27 usando las masas de ese mismo punto.

**3. Los tres pares que faltan no pueden entrar todos por W.** Si mu viene de K y los tres determinantes de Yukawa están permitidos, la identidad de anomalías obliga a que algún par extra también tome masa de K. Se cumple en los 490 repartos comprobados. El máximo por esta cuenta es 13 en W más 1 en K.

**4. Masas y protón casi se excluyen por clases de carga.** De los 485 caracteres R que pasan los filtros previos en cinco contenidos, solo 2 permiten las tres matrices de Yukawa completas y a la vez impiden el intercambio de un triplete d que rompa el protón. Los dos son de C40. En ninguno he encontrado un vacío con la materia.

## 1. Primero las fuerzas

Para cada contenido se busca el menor error de 1/α con los pares extra entre 0,01 y 1 veces la escala de la cuerda. *Numérico: un lazo, sin umbrales, compañeras a la mejor escala desde 3 TeV.*

| contenido | error mínimo | qué haría falta |
|---|---|---|
| M1, M2, M3 | 0,72 | un par a 0,003 |
| M4, M5 | 1,82 | un par a 10⁻⁵ |
| M12 | 1,73 | un par a 10⁻⁴ |
| M6 | 2,89 | no llega |
| contenido 66 | 0,21 | pasa |
| M7, M11 | 0,0 | pasa, par más ligero a 0,03 |
| C40 | 0,0 | pasa, par más ligero a 0,01 |

Manda el número de pares Q:

| pares Q | 0 | 1 | 2 | 3 o más |
|---|---|---|---|---|
| contenidos que pasan (error ≤ 0,5) | 1 de 285 | 13 de 322 | 70 de 165 | 65 de 66 |

En total pasan 149 de 838 entradas (647 contenidos distintos). En 37 de las que pasan no están quitados los pares que se comen los vectores rotos; esas habría que rehacerlas.

**Por qué M4 falla por 8 con un espectro ligero limpio.** M4 solo tiene un par Q, que es el que ayuda, y en su conjunto de 25 vevs ese par está casi en la escala de la cuerda mientras los pares e y L bajan hasta 10¹² GeV y empujan al revés. Aun con las mejores masas posibles se quedaría a 1,8.

M12 no pasa, así que no he buscado las cancelaciones a igual grado con ocho vevs que pedía el encargo para él.

## 2. La búsqueda de conjuntos

Un programa entero elige a la vez qué campos se encienden, D = 0, una entrada de masa para cada par y la condición sobre F. *Las condiciones son necesarias; el punto se resuelve después.*

* **M7:** un par W se queda siempre sin masa con cuatro vevs o menos. Apartado.
* **F ausente (tipo ii).** C16 llega a 10 de 13 pares en un punto con V = 10⁻¹²²; con cuatro vevs por masa y W hasta grado 8 no puede pasar de 11. Error de fuerzas 2,4.
* **F equilibrada (tipo i).** Pedir solo dos términos del mismo grado no basta: un conjunto de 46 vevs con 14 de 14 pares cumplía la regla, pero sus ecuaciones eran más que sus incógnitas y solo tenía ceros con vevs de 0,53. La regla buena exige además que las ecuaciones sean independientes en sus primeros términos.
* **Todos los grados.** Si además se prohíbe todo término tardío, sale el conjunto A.

| contenido y clase R | pares con masa, F sin términos tardíos |
|---|---|
| C40, clase 1 | **11 de 14**; el programa no deja 12 con hasta 4 vevs por masa y vevs hasta 0,35 |
| C40, clase 1, hasta 5 vevs por masa | sin decidir en 20 minutos |
| C40, clase 2 | sin decidir en 17 minutos |
| C40, clase 61 | 8 de 14 |
| 3992037C8851, D512B7B10AAA, A3A0047BA838 | 5, 7 y 8 |
| C6B, clases 2 y 3 | 12 de 14 en el programa, pero D de las rotaciones ocultas no se anula y quedan dos U(1): **no es vacío** |

El límite de 11 usa una prueba numérica dentro de la búsqueda (si un grupo de ecuaciones tiene cero pequeño). No es una demostración. No he recorrido todas las clases ni todos los contenidos que pasan.

## 3. El conjunto A

**Los vevs:** 5.1, 5.2, 7.0, 9.0, 16.1, 28.0, 31.0, 34.0, 35.0, 39.1, 41.1, 41.2, 56.0, 57.0, 59.1, 67.0, 78.0, 80.1, 83.1, 91.0, 94.0.

* **La única F:** la del campo 89.0, con 16.1·41.2 y 57.0·80.1 a grado 3 y dos términos a grado 8. Los del grado 8 pesan un 1,3 % de los del 3.
* **Las otras 21 que las clases permitirían nunca aparecen.** En 19 hay un certificado de números enteros, comprobado sin coma flotante. En las otras dos lo dice el programa entero. Además no aparece ninguna al listar los productos hasta grado 12.
* **Cero:** V < 10⁻¹¹⁶ con todos los D ocultos. Al subir W de grado 8 a 12 el punto no se mueve.
* **Qué queda sin fijar:** 14 direcciones planas reales y un SU(2) oculto sin romper. La supersimetría queda exacta; no hay ruptura calculada.
* **Supuesto:** que las dos cúbicas de esa F y la del top no sean cero exacto. No he calculado sus coeficientes. Lo demás del cero vale para cualquier valor de los números.

## 4. Viabilidad conjunta del conjunto A, en un solo punto

Punto 0 de `controlled_sets_exact_points.json`. Los coeficientes de W son sorteados, uno por invariante oculto.

| requisito | estado | cuánto falla |
|---|---|---|
| F = D = 0 | se cumple a todos los grados | con el supuesto anterior |
| pares extra | 11 de 14 en W; 1 L y 2 d solo pueden tomar masa de K | esos tres quedan a la escala de las compañeras |
| mu | prohibida en W a todo grado, permitida en K | tamaño correcto si las compañeras están a esa escala; no calculado. Hay **dos** pares de Higgs ligeros, no uno |
| Yukawas de arriba | 1,0; 0; 0 | charm y up sin masa a ningún grado de W |
| Yukawas de abajo | 0,15; 0; 0 | s y d sin masa hasta 7 vevs; el tamaño de la b depende de tan β, que no está fijado |
| leptones | 0,002; 0; 0 | mu y e sin masa hasta 7 vevs |
| fuerzas | error 0,27; compañeras a 16 TeV | pasa el umbral de 0,5 |
| protón | **falla** | u d d (0,07 a 0,2) y Q d L (0,07 a 0,16) cúbicos con el mismo d ligero |

**El protón, en números.** El producto de los dos acoplos es 0,005 a 0,03. Para vivir 10³⁴ años el producto tendría que ser menor que unos 8·10⁻³³ por la masa de la compañera al cuadrado en GeV². Con compañeras a 16 TeV sobran unos 22 órdenes de magnitud; harían falta compañeras a 10¹⁵ GeV. *Estimación de órdenes, con la fórmula dimensional usual y sabores genéricos; con rango 1 no se sabe qué estado es cada quark ligero.* Los operadores de dimensión 5 también están permitidos: uude con un vev y QQQL con tres o cuatro.

**Elegido y reproducido.**

* *Elegido:* contenido, clase R, los 21 campos, las 14 direcciones planas (ajustadas para las fuerzas), la escala de las compañeras y los coeficientes sorteados.
* *Ajustado:* las tres fuerzas. Con tantas direcciones libres, juntarlas **no es una predicción**. Con otros dos juegos de coeficientes salieron cinco puntos con error 0,35, 0,47, 0,52, 0,56 y 1,9: dos de cinco pasan el umbral de 0,5 en 40 segundos de ajuste.
* *Sale sin ajustar:* el cero a todos los grados, W = 0, mu ausente en W, la Yukawa cúbica del top y tres familias.

## 5. ¿Pueden entrar los tres pares que faltan?

**La identidad.** Es la de la tarea `m2-exact`: mu = 4t + δ_d − δ_e + Σ c_p (t − s_p). Se cumple en los tres contenidos en que la he comprobado (C40, C16, C6B), con sus cargas completas. *Simbólico.*

Aquí t es la clase de W y tiene orden 3. Si mu está en K y los determinantes están permitidos, los pares que toman masa de K cumplen

  1 + n_L + n_e − n_Q − n_d = múltiplo de 3.

* Cero pares en K daría 1, que no es múltiplo de 3. **Los 14 pares en W, mu en K y los tres determinantes permitidos no caben juntos.**
* El conjunto A tiene 1 L y 2 d en K: 1 + 1 − 2 = 0. Cumple.
* Lo mínimo es un solo par d o Q en K. Así que podrían entrar dos de los tres, no los tres.
* En los 490 repartos con matrices completas de cinco contenidos no hay ninguna violación.

**La comprobación al revés (conjunto B, 26 vevs, C40).** Este sí da masa a los 14 pares en W, con un solo par de Higgs ligero. Paga por ello en otro sitio:

| requisito | conjunto B, un solo punto |
|---|---|
| F = D = 0 | solo hasta grado 8 (V < 10⁻¹²⁷); a grado 9 y 10 aparecen ecuaciones que no puede cancelar |
| lo que queda de F | equivale a un gravitino de 4·10¹⁰ GeV, y mover las direcciones planas no lo baja |
| fuerzas | 0,46 con compañeras a 6 TeV, incompatible con la fila anterior |
| Yukawas | arriba 1; 2·10⁻⁵; 0. Abajo 0,006; 7·10⁻¹⁰; 0. Leptones 4·10⁻⁶; 0; 0 |
| protón a través del d ligero | producto 3·10⁻²⁰ a 8·10⁻²⁰: harían falta compañeras a unos 3·10⁶ GeV |

B no es un vacío del modelo. Sus aciertos no se suman a los de A.

## 6. Masas y protón a la vez, solo con clases

En una clase R un acoplo existe en W solo si sus clases suman t. Eso basta para descartar sin buscar vacíos.

| contenido | caracteres R | matrices completas posibles | además sin triplete d peligroso |
|---|---|---|---|
| C40 | 114 | 56 | **2** (clases 61 y 69) |
| C69 | 239 | 55 | 0 |
| C6B | 116 | 55 | 0 |
| C16 | 13 | 3 | 0 |
| 3992037C8851 | 3 | 2 | 0 |

La segunda columna de resultados cuenta parejas de carácter y clase de Higgs. Otros dos contenidos (A3A0047BA838 y D512B7B10AAA, dos caracteres cada uno) no admiten matrices completas. *Exacto por cargas para estos caracteres; no dice nada de otros contenidos ni de sabores alineados.*

**Qué tienen de especial las dos.** Las tres familias de Q, de u y de d están cada una en una sola clase, como si la carga fuera casi número bariónico. En la clase 61 el reparto bueno pone dos pares L en K y prohíbe a todo grado udd, QdL y uude. QQQL sigue permitido.

**Pero la clase 61 no da un vacío con la materia.** El programa deja 10 pares con W controlada hasta grado 8. En ese punto (V < 10⁻¹¹⁷) un par Q pesa 0,06 GeV, hay tres pares d sin masa útil y las fuerzas fallan por 2,3. Para la clase 69 no he encontrado ningún cero en tres intentos.

## 7. Una regla de suma que explica la tensión

Para cada U(1) oculto y, sumo la carga de todos los campos neutros, N(y). Sale exactamente

  N(y) = T(y)/6 + 4 s_Q + s_u + 3 s_W + 8 s_8,

donde T es la traza y s_X la suma de cargas de los pares de tipo X. Comprobada con enteros en todas las cargas de C40 y C16. *Simbólico.*

Los pares Q, W y octeto con masa empujan N hacia el lado donde F recibe más términos. Son justo los pares que piden las fuerzas. *Es una tendencia, heurística; el conjunto A muestra que no es una exclusión.*

## Límites

* Los coeficientes de W están sorteados. Las masas son órdenes de magnitud.
* Fuerzas a un lazo y sin umbrales de la cuerda.
* Los tamaños que vienen de K no están calculados; solo se comprueba qué permiten las clases.
* Las direcciones planas no están fijadas y la supersimetría no está rota.
* La búsqueda cubre pocas clases. De los contenidos que pasan las fuerzas con más de 16 pares no he mirado ninguno.

## Títulos propuestos (en inglés)

* R8190 (numerical): Best one-loop force miss for 647 A2^3 contents; three Q pairs almost always suffice, one almost never.
* R8191 (numerical): In 40658D881442 a 21-vev set has F = D = 0 at every degree, with eleven of fourteen extra pairs massive in W. Depends on two cubic coefficients being nonzero.
* R8192 (symbolic): Whole-number certificates that 19 of the other 21 F equations of that set never get a term; two rest on an integer programme.
* R8193 (numerical): On that set the couplings meet within 0.27 with its own masses after moving along flat directions (fitted, not predicted).
* R8194 (symbolic): Sum rule for the neutral charges of 40658D881442 and 16379E18B17C.
* R8195 (numerical): Two balanced leading terms are not enough; the leading equations must also be independent.
* R8260 (symbolic): With t of order three, mu from K and the three Yukawa determinants allowed, some extra pair must get its mass from K (490 class assignments, no violation).
* R8261 (symbolic): Among 485 R characters of five contents, only two allow full mass matrices and forbid light or K-heavy d exchange in proton decay.
* R8262 (numerical): Joint verdict on the 21-vev set: fails by proton decay and rank-one Yukawas.
* R8263 (numerical): The 26-vev set with all fourteen pairs massive leaves F equivalent to a 4e10 GeV gravitino mass from degree 9 on.

## Siguiente paso exacto

1. Calcular las cúbicas (16.1, 41.2, 89.0), (57.0, 80.1, 89.0), la del top (61.0, 26.0, 24.1) y la de udd con dos d de la misma clase en C40. Si esta última es cero exacto, desaparece la parte cúbica del fallo del protón en A.
2. Pasar el filtro de la sección 6 a los contenidos con tres pares Q o más **antes** de buscar vevs, y buscar solo en los caracteres que lo pasen.

## Archivos

`scripts/controlled_sets_{forces,classes,ceiling,support,scan,global,climb,lead,point,zero,exact,tune,viability,joint,sum,test}.py`; `data/controlled_sets_*.json` y `.jsonl`. Prueba: `scripts/controlled_sets_test.py`.

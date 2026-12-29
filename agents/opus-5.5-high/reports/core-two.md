**Decisión del 4D que cambia:** qué hay que pedir a la tercera cuerda para que queden dos direcciones. No hace falta poner el 2. Sale de dos peticiones: que sobrevivan las **dos clases** de carga supersimétrica, y que la materia de una mano lleve cargas distintas de las de su antipartícula. La segunda es un hecho observado, no una ley deducida.

# CORE-2: por qué solo dos traslaciones

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10720 a R10729. Rama `opus-5.5-high/core-two`. Un autor, nadie lo ha revisado. Los criterios de selección previos (dos mínimos; R2449) son de Astra; la pista de la trialidad, del coordinador.

## 1. Una página

### Qué se mueve en cada paso

Una dirección es «grande» si el centro de la cuerda puede moverse por ella con cualquier velocidad. Para eso el movimiento tiene que existir **en los dos lados** de la cuerda (izquierdo y derecho) y **en todos los sectores**. Si un sector no lo tiene, la dirección no puede ser espacio.

1. **Bosónica.** 24 vibraciones, ninguna girada. Se mueven las 24. D = 2 + 24 = 26.
2. **Supercuerda.** El lado derecho solo tiene 8 bosones. Se mueven 8. D = 2 + 8 = 10.
3. **Con el giro (0, 1/6, 1/6, 1/3).** De esas 8 direcciones, 6 giran. Una coordenada que gira no puede tener centro fuera del punto fijo: pierde su traslación. Quedan 8 − 6 = 2. D = 2 + 2 = 4.

### Dónde van los otros seis movimientos de la permutación

En los ciclos 1, 2, 3 y 6 (dos de cada) hay 8 movimientos de conjunto y solo 2 hebras sueltas.

1. **Si la permutación actúa en los dos lados,** los 8 son traslaciones en todos los sectores. Nada impide que las 8 direcciones sean grandes: hasta D = 10. El 2 no sale.
2. **Si actúa solo a la izquierda y el giro actúa a la derecha,** quedan 8 movimientos a la izquierda y 2 a la derecha. Dos hacen pareja: son el espacio. Los otros seis se quedan sin pareja: **son cargas**. En la cuerda ya construida sobre A₂¹¹ (R7921) son las seis cargas de SU(3) × SU(3) × SU(3), a niveles 2, 3 y 6, los tres ciclos.

Así que 8 y 2 no se contradicen. El 8 es lo que la izquierda no gira; el 2, lo que no gira ninguno de los dos lados.

### Qué puede elegir el 2

La supercuerda de Green y Schwarz tiene dos clases de carga supersimétrica: 8 **cinemáticas** (S) y 8 **dinámicas** (Q). Su producto es una traslación: {S, Q} = p, el momento transversal. De ahí sale lo siguiente.

1. Si un giro deja quieta una carga S y una carga Q, deja quieta también la dirección que dan juntas. **Tiene que haber un plano sin girar.**
2. Los tres números son iguales: direcciones quietas = cargas S quietas = cargas Q quietas.
3. Con un solo giro ese número solo puede ser **8, 4 o 2**. El 6 y el 0 son imposibles. El más pequeño es **2**.

El 2 es entonces la menor cantidad de supersimetría completa. Es la propuesta de la trialidad del coordinador, demostrada, con su significado físico.

4. Para elegir el 2 entre 8, 4 y 2 basta un hecho observado: **a igual mano, partícula y antipartícula llevan cargas distintas**. Con 8 o 4 direcciones quietas eso no puede pasar (apartado 6). Con 2, sí.

### Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Partir de la supercuerda (8 a la derecha) y de un solo giro | IMPUESTO | – |
| Que sobreviva una carga de cada clase | IMPUESTO | – |
| Partícula y antipartícula de igual mano llevan cargas distintas | IMPUESTO, observado | – |
| Quedan 2 direcciones y no 4 u 8, y esas 2 son grandes | DEDUCIDO de lo anterior | *demostrado a mano, sin revisar* |
| Existe un plano sin girar, el mismo en todos los sectores | DEDUCIDO | *demostrado a mano y comprobado con código* |
| Direcciones quietas: 8, 4 o 2; nunca 6 ni 0 | DEDUCIDO | ídem |
| Con orden 6, dos direcciones y vacío −1/6 (dentro de esa clase): solo (0, 1, 1, 2)/6 | DEDUCIDO | *comprobado con código* |
| Las otras seis no son traslaciones en el sector girado | DEDUCIDO del giro | *comprobado con código* |
| Las otras seis no pueden crecer nunca | **FALSO en general** | *comprobado con código*: ver 5 |

### Lo primero que falla

**El motivo que obliga a la masa cero cambia de un paso al siguiente.** En los pasos 1 y 2 la primera excitación lleva un índice de espacio: es un vector con D − 2 componentes. Un vector con D − 2 componentes, y no D − 1, solo puede tener masa cero, y por eso la cuenta fija D. En el paso 3 la excitación de 1/6 a la derecha **no lleva índice de espacio**. La relatividad no le pide nada, así que igualar 1/6 con el vacío no fija D por el mismo argumento. La masa cero la da ahora la supersimetría que queda.

## 2. Dónde está el gravitón (R10721)

Tiene que llevar índice de espacio en los dos lados. A la derecha, el estado más ligero con índice de espacio cuesta 1/2 sobre el vacío del sector:

| Sector | Vacío derecho | Con índice de espacio | Quietas: izquierda (ciclos 1, 2, 3, 6), derecha |
|---|---|---|---|
| 0, sin girar | −1/2 | **0** | 24, 8 |
| 1 y 5 | −1/6 | 1/3 | 8, 2 |
| 2 y 4 | 0 | 1/2 | 12, 2 |
| 3 | 0 | 1/2 | 16, 4 |

1. **Sale solo del sector sin girar.** Coste 1 a la izquierda y 1/2 a la derecha. Son 2 × 2 = 4 estados: el gravitón (2), el dilatón y el axión. *Exacto.*
2. **Es único:** pide momento interno cero en los dos lados, y ese estado es uno. En los sectores girados el nivel ya es demasiado alto.
3. **Es compatible con el 1/6:** son sectores distintos de la misma cuerda. En la cuerda de A₂¹¹ ambos aparecen con partición modular (R7921).
4. **Se acopla a toda la energía,** también a los estados del sector 1/6: es el teorema del gravitón blando, demostrado para la cuerda heterótica compactificada a nivel árbol (Sen, arXiv:1702.03934, leído el resumen).

El paso 3 no cambia el gravitón. La excitación de 1/6 da materia, con espín total 0 o 1/2 en los multipletes quirales. El peso de las tres cuentas queda así: 1 y 1/2 siguen en la teoría y dan la gravedad; el 1/6 se añade.

En el sector 3 el plano de 1/3 no gira (3 × 1/3 = 1). Hay cuatro direcciones quietas a la derecha, y dos de ellas dan momentos discretos, no espacio. **Es inevitable en orden 6:** pedir a + b = c con a, b y c impares (en sextos) no se puede, porque impar + impar = par. «Sin traslaciones sobrantes en ningún sector» no sirve de criterio; en cambio el control D = 6 con (1, 1)/6 sí lo cumple.

## 3. La trialidad, demostrada (R10722, R10723)

**Enunciado.** Sea g un giro de Spin(8), con vector V y espinores S y C. Son equivalentes:

1. g tiene la misma traza en V, S y C;
2. g es conjugado de un giro del toro de G₂: ángulos (0, a, b, a + b) salvo signos;
3. g deja quieto algún elemento de S y alguno de C.

**Prueba de 1 ⇔ 2.** La clase de un elemento de Spin(8) la fijan cuatro caracteres: V, S, C y el adjunto. La trialidad permuta los tres primeros y conserva el cuarto. Con trazas iguales, g y su imagen son la misma clase. Cada clase es un solo punto de la alcoba de D₄, con marcas 1, 1, 1, 1 y 2. La trialidad permuta tres de los nodos de marca 1, así que esas tres etiquetas son iguales. Esos puntos son el toro fijo por la trialidad, de rango 2, el de G₂. El recíproco es inmediato: en G₂ las tres representaciones son 8 = 1 + 7.

**Prueba de 2 ⇔ 3.** Si g fija s en S y c en C, fija su producto v = s·c en V, y |v| = |s||c| no es cero (octoniones: Baez, math/0105155, apartado 4.1). El grupo que fija dos de ellos es G₂. El recíproco sale de 1 + 7.

**Consecuencia.** Los ángulos vienen en parejas ±, así que el 1 de «1 + 7» arrastra otro: al menos dos direcciones quietas. Son dos si a, b y a + b no son enteros, cuatro si lo es uno, ocho si no hay giro.

**Comprobación exacta** sobre todas las clases con pasos de 1/6, 1/8, 1/12 y 1/24 (hasta 11 011). Con las dos clases de carga: 7, 10, 19 y 61 clases, todas con 8, 4 o 2 quietas. Con una clase de carga sola: 46, 90, 242 y 1516, **todas sin ninguna dirección quieta**.

**¿Es más que «una supersimetría en 4D» leída al revés?**

- Si ya se supone un plano quieto, es lo mismo: (0, a, b, a + b) es la condición conocida.
- Si no se supone, dice algo más. Una carga de una sola clase admite cero planos quietos, por ejemplo (1, 1, 1, 3)/8. Pedir las dos **obliga** a que haya plano. El plano se deduce.
- La condición física es pues que el álgebra {S, S} ~ p⁺, {S, Q} ~ pⁱ, {Q, Q} ~ p⁻ quede completa. Es el álgebra del cono de luz (Metsaev y Tseytlin, hep-th/0202109, ecs. 2.56 a 2.59, límite plano). Con una clase sola no hay pⁱ que conservar. La trialidad en sí no es una simetría de la supercuerda RNS que haya que respetar: es la forma algebraica de esa petición.
- El propietario no exige supercompañeros. Aquí la supersimetría se pide al giro del lado derecho; un segundo elemento puede romperla después sin girar el plano quieto.

**Lo que no dice.** No distingue 2 de 4 de 8. Con varios giros que no conmutan la cuenta cambia: un subgrupo de G₂ puede fijar una sola dirección (D = 3). «Exactamente dos» necesita un solo giro.

## 4. El criterio de Astra (R2449) y la trialidad (R10724)

«La primera excitación fermiónica compensa el vacío» significa: suma de los giros = 2 × el mayor. Es decir, el mayor es la suma de los otros tres. **Eso fija una sola clase de carga.** Son condiciones emparentadas: la trialidad es la de Astra más la segunda clase.

1. **Con orden 6** coinciden: solo (0, 1, 1, 2)/6. El plano quieto sale allí de la aritmética pequeña del 6.
2. **Con otros órdenes** no: (1, 1, 1, 3)/8, (1, 1, 3, 5)/12 y (1, 2, 2, 5)/12 cumplen todo lo de Astra, sin medias vueltas, y no dejan ningún plano quieto. En los tres hasta los dos mínimos son iguales (1/8 o 1/12).
3. **«Ningún bosón más barato» no sale de la consistencia.** El giro (0, 0, 1, 1)/6 lo incumple: el bosón cuesta 1/6 y el fermión 1/3. Y es una cuerda conocida, supersimétrica, en seis dimensiones: T⁴/Z₆ (Honecker y Trapletti, hep-th/0612030). El estado del bosón solo, que tendría energía negativa, lo elimina la proyección GSO, igual que elimina el vacío: los dos tienen la misma paridad fermiónica.
4. **Se puede quitar.** Dentro de la clase de trialidad, orden 6 y vacío −1/6 dejan (0, 1, 1, 2)/6 y nada más. Hay otro giro con el mismo vacío, (0, 0, 2, 2)/6, pero es de orden 3 y deja cuatro direcciones.
5. **«Mínimos iguales» depende del lenguaje.** En Green–Schwarz bosones y fermiones derechos tienen los mismos ángulos con cualquier giro de trialidad: los mínimos son siempre iguales y el vacío es 0. Los términos 1/72 y 1/144 son de la descripción NS. Las masas físicas coinciden en ambas.

### Qué condición elige qué

| Condición | 24 | 8 | 6 | 4 | 2 |
|---|---|---|---|---|---|
| Vector sin masa por relatividad | sí (paso 1) | sí (paso 2) | – | – | no se aplica al 1/6 |
| Ajuste de niveles, orden 6 | sí | sí | sí | sí | sí: no elige (R7914) |
| Mismo número de momentos continuos en todos los sectores | sí | sí | – | sí | sí: da un máximo, no un valor |
| Una carga de cada clase | – | sí | **no** | sí | sí |
| Y además el mínimo | – | no | no | **no** | **sí** |
| Gravitón que se propaga | sí | sí | sí | sí | sí, y es el menor: con 1 dirección no hay |
| Las dos manos distintas | – | sí | – | sí | sí: no separa 4 de 2 |
| Cargas distintas a igual mano (apartado 6) | – | **no** | – | **no** | **sí** |
| Sin traslación sobrante en todos los sectores, orden 6 | – | sin giro | – | sí, (1, 1)/6 | **no** |

La última fila es el control que más cuesta: esa regla elegiría D = 6. La tercera fila sale de la función de partición: los momentos continuos dan una potencia de Im τ, y el intercambio de los dos ciclos del toro mezcla sectores, así que la potencia es la misma en todos. Por eso D − 2 no pasa del menor número de quietas comunes a los dos lados.

## 5. ¿Pueden crecer las otras seis? (R10725 a R10727)

**Regla conocida.** Hay movimiento libre del toro si un mismo ángulo aparece a la izquierda y a la derecha (Cardoso, Lüst y Mohaupt, hep-th/9405002, apartado 3). Si la izquierda no gira nada, no hay ninguno.

**La permutación 1, 2, 3, 6 a la izquierda tiene todos los ángulos del giro.** Comparte 1/6 y 1/3 con la derecha: 16 movimientos libres reales. En la red de A₂¹¹ calculé qué direcciones pueden llegar a tamaño infinito (vectores nulos invariantes): dos del bloque de 1/6 y dos del de 1/3. **Cuatro de las seis pueden crecer; D = 4 está unido a D = 8.** El ciclo 6 y la rigidez se estorban.

**En las cuerdas con desplazamiento la izquierda parece no girar, pero depende de la descripción.** Un desplazamiento es también un giro en otras coordenadas (R173). La pregunta correcta es si, entre los campos sin torcer de un plano, hay un conjunto con D = 0 exacto: raíces que suman cero y con productos no positivos. Sus términos de tres campos no estorban, porque U1 U2 U3 usa los tres planos.

| Cuerda | Planos de 1/6 | Plano de 1/3 |
|---|---|---|
| M30, M31 | fijos | **puede crecer** (tres conjuntos independientes) |
| M44, M42 | fijos | **puede crecer** (dos) |
| M43 | fijos | se mueve (uno); con ese solo no llega a tamaño infinito |
| M36, M41 | fijos | fijo |

- «Fijo» quiere decir que no hay dirección plana entre los campos sin torcer. Es exacto en las cargas (programa lineal sin solución). No dice nada de los campos girados, que pueden dar otras direcciones planas.
- Con dos o más conjuntos independientes la parte de orden 3 de la red tiene signo (4 o más, 2). Una forma entera indefinida de cinco o más variables siempre tiene un vector nulo, y ese vector y su imagen dan un plano que crece (D = 6).
- Con uno, el signo es (2, 2) y haría falta que 2 fuese de la forma x² + 3y² con x, y racionales. No lo es. En M43 no busqué otros conjuntos que no fueran ternas.

**Corrección a la pista del encargo.** «El giro asimétrico impide crecer a las internas» es cierto en M36 y M41 entre las siete miradas, y falso en M30, M31, M42 y M44. En las siete, los dos planos de 1/6 no crecen.

**¿Está forzada la asimetría?** No por la consistencia: la versión simétrica existe y crece. La fuerza exigir que nada interno se mueva, y eso es una petición, no una ley. Falta una razón dinámica.

## 6. Veredicto

### El principio (R10729)

**Hipótesis.**

1. Cuerda heterótica, con la supercuerda a la derecha.
2. A la derecha actúan solo las potencias de un giro (y, si se quiere, el signo (−1)^F, que no gira planos).
3. Ese giro conserva una carga S y una carga Q.
4. Hay materia que, a igual mano, lleva cargas distintas de las de su antipartícula.

**Conclusión.** Hay exactamente dos direcciones transversales quietas y las dos son grandes: **D = 4**.

**Prueba, por pasos.**

1. Por 3, las direcciones quietas son 8, 4 o 2.
2. **Ningún plano quieto puede ser pequeño.** Si lo fuera, se podría cambiar a la vez el signo del espín en ese plano y el de la mano en el espacio. El número de signos cambiados es par, así que GSO lo admite. La masa, las cargas izquierdas y la fase del giro no cambian, porque el giro no actúa en ese plano. Cada estado tendría un gemelo de la otra mano con las mismas cargas, en contra de 4. Astra lo probó con (0, 0, 1, 1)/6 (R2451); aquí se usa para cualquier plano quieto, y esa extensión es mía.
3. Quedan D = 10, 6 o 4, según sean 8, 4 o 2.
4. En D = 10 y D = 6 la antipartícula tiene la **misma** mano, por CPT (R8380, `origin.md`). Las cargas de una mano son entonces iguales a sus conjugadas, en contra de 4. Queda D = 4. Hacer pequeño el único plano quieto (D = 2) cae por la misma razón.

El paso 4 es necesario. «Materia de una sola helicidad» se dice mirando desde cuatro dimensiones. En D = 6, con el segundo plano grande, (0, 0, 1, 1)/6 sí tiene materia con mano. Lo que no tiene es partícula y antipartícula distintas a igual mano.

**Qué no hace falta.** Ni el mínimo ni «lo que puede ser grande es grande»: los dos salen de 4.

**Qué papel tiene el 2 × 3.** No elige las dos direcciones: (0, 1, 1, 1)/3, de orden 3, también las deja y también admite materia con mano. Elige **los ángulos**. Con dos direcciones quietas y orden 6 quedan (0, 1, 1, 2)/6 y (0, 1, 2, 3)/6. El vacío −1/6 se queda con el primero, y con él vienen los cuatro términos.

**Es necesario, no suficiente.** Que quede un solo plano permite la materia con mano; no la garantiza. La cuerda de A₂¹¹ sin desplazar tiene ese giro y sus dos manos llevan las mismas cargas (R7922).

### Comparación de candidatos

| Candidato | ¿Descarta D = 6? | ¿Descarta cero planos quietos? | Qué le falta |
|---|---|---|---|
| Los cuatro términos solos (R10742) | no: (0, 0, 1, 1)/6 | – | elegir entre 4 y 6 |
| Compensación y ningún bosón más barato (R2449) | sí, en orden 6 | solo en orden 6 | un motivo físico: no es de consistencia |
| Dos mínimos iguales (Astra) | sí, con 1/6 | solo con 1/6 | depende del lenguaje |
| Trialidad, o una carga de cada clase | no | sí | elegir el menor |
| Rigidez: nada interno crece | no | no | no elige, y no siempre se cumple |
| **Una carga de cada clase + cargas distintas a igual mano** | **sí** | **sí** | el segundo punto es un dato |

Con el teorema anterior (R8220) comparte el hecho observado y la conclusión. Allí D = 8 caía por una anomalía y hacía falta suponer materia de quarks. Aquí cae sola, porque un giro que conserva las dos clases no puede dejar seis direcciones quietas. A cambio se pide supersimetría al giro; R8220 no la pedía.

### Dónde el 2 sigue siendo una entrada

- **En la hipótesis 4.** La materia con mano es un dato del mundo, medido ya en cuatro dimensiones. El principio dice que ese dato y D = 4 van juntos, no por qué el mundo es así. R7914 sigue en pie: ninguna condición de consistencia elige D = 4 por sí sola.
- **En la hipótesis 3.** Nada obliga a que el giro conserve las dos clases de carga. Un segundo elemento puede romper la supersimetría después.
- **La izquierda no participa.** Son 24 bosones sin espinores: la trialidad no le dice nada. Solo necesita no girar el mismo plano. Que su permutación deje 2 hebras sueltas es compatible, pero nada lo exige.

**Qué añade a la ley.** El paso 2 → 3 no es «el vector sin masa» otra vez. Es 8 → 2: el único número de direcciones quietas que mantiene las dos clases de carga y permite distinguir materia de antimateria a igual mano.

**Prueba que lo tumbaría.** Una cuerda con las hipótesis 1 a 3, D distinta de 4 y cargas distintas a igual mano. En los 12 472 giros mirados ninguno conserva las dos clases con 0 o 6 direcciones quietas; el resto lo excluye la prueba de arriba.

## 7. Límites

- El principio de R10729 es una prueba a mano, de un autor. R2451, R8380 y R10742 se citan, no se han rehecho.
- Un solo generador; vacíos a nivel árbol; puntos racionales.
- El apartado 5 usa solo campos sin torcer. El tamaño infinito se decide con ternas, en siete cuerdas elegidas.
- El producto de octoniones y el álgebra del cono de luz son literatura; la equivalencia con «una carga de cada clase» es deducción mía, sin revisar. No sé si está publicada en esta forma.
- De Cardoso–Lüst–Mohaupt, Baez, Metsaev–Tseytlin y Honecker–Trapletti se abrieron las páginas citadas; de Sen, el resumen. Las lecturas las hizo un agente lector de páginas web.

## 8. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10720 | numerical | *With the 6A permutation on the left and the right turn (0,1,1,2)/6, two of the eight collective left motions pair with the right plane as spacetime and the other six are charges (levels 2, 3, 6 on A2^11); with 6A on both sides all eight are translations and D can reach 10* |
| R10721 | symbolic | *The graviton of the third step comes only from the untwisted sector; the 1/6 excitation carries no right spacetime index, so Lorentz invariance does not force it to be massless as it does in steps 1 and 2* |
| R10722 | symbolic | *A turn of Spin(8) has equal characters on the vector and both spinors iff it lies in the torus of G2, iff it fixes a vector in each spinor; it then leaves 8, 4 or 2 directions still, never 6 or 0* |
| R10723 | symbolic | *If a single right turn keeps one kinematical and one dynamical light-cone supercharge, a still transverse plane is forced by {S, Q} = p, common to all sectors; which of 8, 4 or 2 is not fixed by this* |
| R10724 | symbolic | *The balance rule of R2449 fixes one kind of supercharge only: (1,1,1,3)/8 passes it with no still plane. "No cheaper boson" is not a consistency condition (T4/Z6); triality with order 6 and vacuum −1/6 replaces it* |
| R10725 | numerical | *The left 6A and the right turn (0,1,1,2)/6 share the angles 1/6 and 1/3: 16 real untwisted flat directions, and on the Z6-I model of A2^11 four of the six inner directions can decompactify* |
| R10726 | numerical | *In M30, M31, M42 and M44 the untwisted fields of the 1/3 plane have commuting flat directions that decompactify it; in M43 one direction exists and that one alone has no infinite-size limit* |
| R10727 | numerical | *In M36 and M41 no untwisted field gives a flat direction; in all seven strings looked at the two 1/6 planes have none* |
| R10728 | symbolic | *No supersymmetric turn of order 6 with one still plane keeps all three inner planes moving in every twisted sector (odd + odd is even)* |

| R10729 | symbolic | *Heterotic string, right side acted on by the powers of one turn that keeps one light-cone supercharge of each kind, and matter whose charges differ from those of its antiparticle at equal handedness: exactly two still directions, both large, D = 4. The last hypothesis is an observed input (uses R2451, R8380)* |

R10730 a R10739 quedan libres.

## 9. Siguiente paso exacto

Quitar la hipótesis 4 como dato. Pregunta concreta: en la cuerda de A₂¹¹ con el giro (0, 1, 1, 2)/6, qué condición sobre el lado izquierdo obliga a que las dos manos lleven cargas distintas. Sin desplazamiento no ocurre, y el primer desplazamiento que lo permite es de orden 18 (R7922, R7923). Si alguna condición de consistencia exigiera ese desplazamiento, D = 4 saldría sin mirar la materia.

## 10. Comprobaciones hechas

`scripts/core_two.py` (turns, sectors, lattice, labs), salida en `data/core_two.txt`; `ruff` limpio. No ejecuté pytest ni Lean. En la red de A₂¹¹ se comprueba que es entera, par, de determinante 1 y que el giro la conserva.

## Nota al integrar (29 de diciembre, integración 59)

- Secciones 1 y 4, corregidas por `core-large`: no hace falta que el movimiento exista en todos los sectores para que una dirección pueda ser grande. Un plano que gira igual en los dos lados puede serlo, como un cono con punta (R10862). La frase vale para espacio uniforme. El D = 4 de este informe no depende de eso.
- «Grandes» quiere decir que pueden serlo. El tamaño pide una expansión inicial (R10863, R10865).

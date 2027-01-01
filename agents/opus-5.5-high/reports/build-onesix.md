# build-onesix: el paso de orden seis, y trece cuerdas SU(5) volteadas sin compañeras

1. **Qué se ha construido.** Dos cosas. (a) D20 dividida además por un paso de orden tres, o sea un paso total de orden seis: unas decenas de cuerdas nuevas. (b) La otra puerta: **trece cuerdas con SU(5) volteada**, hechas con *un solo* paso de orden dos sobre la madre de D20. Sin compañeras, sin taquión, tres familias y medias cargas encerradas.
2. **Qué cambia.** En el camino de SU(5) volteada, los quarks nuevos que piden las fuerzas son *pares enteros 10 + 10b, dos como mínimo*. Las cuerdas que sirven tienen justo dos, y entonces pesan entre 10³ y 3 · 10⁵ GeV. En D20 eran tres parientes del down. La escala donde se rompe la fuerza unida sube a 10¹⁷ GeV.
3. **Nuevo:** las trece cuerdas; que la regla de tres de un paso de orden seis no es una carga nueva; que **11:0, la que tiene las mejores fuerzas, es una cuerda de seis familias que un paso de orden tres deja en tres.** **Comprobación:** anomalías, taquiones y gravitinos de cada cuerda. **No hay D21 todavía:** ninguna regla de orden dos ni tres protege los dos pares. Queda *una* cuerda abierta, S0; las otras doce fallan.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18355 a R18366, solo propuestas. Un autor, sin lector. Código: `scripts/build_onesix.py`. Salidas: `data/build_onesix.txt`.

---

## Página para el propietario

**Paso 1. Qué es un paso de orden seis.** La cuerda se mueve en un espacio que se repite. Un *paso* es un pequeño desplazamiento que la cuerda trata como "no me he movido". Orden dos: a las dos veces vuelves al principio. Orden tres: a las tres. Orden seis: las dos cosas a la vez.

**Paso 2. Qué hace cada parte.**

- La parte de dos separa las fuerzas y quita las compañeras supersimétricas.
- La parte de tres reparte las partículas en tres cajones: 0, 1 y 2. En cada choque los cajones suman 0, 3, 6…

La idea era bonita: *tres cajones, tres familias*.

**Paso 3. Qué sale a mano.** El cajón no es una carga nueva. Es una combinación de las cargas eléctricas ocultas que la cuerda ya tenía. El paso de tres no añade una ley: *elige* una de las que había.

**Paso 4. Una familia en cada cajón, ¿vale?** La he encontrado: una cuerda entre 140 tiene exactamente una familia en cada cajón. Pero entonces cada quark up solo puede mezclarse con su propio down. El ángulo de Cabibbo, que mide esa mezcla, sale casi cero. El medido es 0,22. *No vale.* Las tres familias tienen que ir en el mismo cajón.

**Paso 5. Con dos, con tres y con los dos.**

| la misma madre con | fuerzas separadas | compañeras | familias |
|---|---|---|---|
| solo el paso de dos (D20) | sí | no | 3 |
| los dos pasos | sí | no | 0, 3, 6 o 9, según el paso de tres |
| solo el paso de tres | no | sí | no da nuestro mundo |

Con los dos, uno de cada cuatro pasos de tres da tres familias. *Es fácil conseguirlo, así que no es una señal.*

**Lo más limpio está en la hermana 11:0**, la de mejores fuerzas. Su regla de tres sí es la huella de un paso:

- solo el paso de dos: 6 familias;
- los dos pasos: 3 familias, las tres en el cajón 0.

**Paso 6. La otra puerta.** En vez de separar las fuerzas del todo, se deja una fuerza unida, SU(5), en su versión *volteada*: el neutrino derecho viaja junto a los quarks y es él quien la rompe. Hay un número pequeño de pasos de orden dos que lo hacen: 240 cuerdas. Resultado:

- 42 no tienen taquión ni compañeras;
- de ellas, 26 dan tres familias enteras con las medias cargas encerradas. Vistas en el espejo son las mismas de dos en dos: **13 cuerdas distintas**;
- 12 de las 13 tienen los dos campos que hacen falta para romper SU(5), y al romperla quedan solo nuestras fuerzas y la oculta.

**Paso 7. ¿Y las fuerzas?** En el Modelo Estándar, la débil y la fuerte se cruzan solas a 10¹⁷ GeV. Es justo donde SU(5) volteada pide que se junten. Falta la tercera. Le falta una cosa precisa: quarks nuevos en grupos enteros de diez.

| pares nuevos de diez | mejor fallo | a qué energía |
|---|---|---|
| 0 | 6,3 | — |
| 1 | 2,0 | 1 TeV |
| 2 | 0,01 | 3 · 10⁵ GeV |
| 3 | 0,04 | 4 · 10⁹ GeV |
| 4 | 0,02 | 3 · 10¹¹ GeV |

De las doce cuerdas que rompen bien, siete tienen dos pares de verdad y cinco tienen uno o ninguno. Quedan siete.

El fallo casi cero no es un acierto: la masa de los pares la pongo yo, y con un número libre se arregla un fallo. Lo que sí dice es **cuántos hacen falta: dos o más.**

**Paso 8. Dónde se para.** Las cuerdas tienen esos pares. Lo difícil es que pesen poco. Busqué una regla de tres, y también un signo, que los protegiera y dejara en paz a los dos campos que rompen SU(5). En las trece cuerdas, ninguno lo hace.

Sin regla, queda elegir bien qué campos se encienden. Lo he buscado en las siete cuerdas, con todas las elecciones posibles a la vez:

- en seis, *todo* vacío que rompe SU(5) sin gastar energía da masa a algún par con tres campos o menos. Cerradas;
- en una, **S0**, hay un vacío de 76 campos que no lo hace, y deja solo nuestras fuerzas y la oculta.

S0 es la candidata. No le pongo el nombre D21 porque no sé aún cuánto pesan sus pares: solo que no reciben masa con uno, dos ni tres campos.

**Paso 9. Qué viene.** Medir en S0 con cuántos campos multiplicados aparece por fin la masa de los pares, y si las tres familias conservan las suyas.

---

## B. La parte de orden tres sobre D20

### B1. Qué reglas pueden venir de un paso

D20 tiene 10 cargas libres y 29524 reglas de orden tres que respetan SU(4) × SU(2)² × SU(8). Cada una es un vector u. Un paso T = u exige (3u)² = 0 módulo 6.

- Un tercio cumple: 9841. Los otros dos tercios dan 2 o 4. `numerical`
- Mover u por la red dual no cambia el resto: 4000 pruebas, ni una. `numerical`
- El resto *no depende* de la suma de anomalía A. `numerical`

**Qué puntos conocidos vienen de un paso:**

| punto | resto de (3u)² | ¿puede venir de un paso? |
|---|---|---|
| 10:0 (D20): N43, N43c | 4 | no |
| 10:0 (D20): N46, N46c | 2 | no |
| 10:0 (D20): P28 | 4 | no |
| 9:0, 35 campos | 2 | no |
| **11:0: E11 y E46** | **0** | **sí** |

Los puntos de D20 tienen una regla *de la cuerda*, pero no es la huella de un paso. Los de 11:0 sí. `numerical`

**11:0, dividida por el paso de su propia regla.** E11 y E46 tienen la misma forma:

| | solo la parte de dos (11:0 ÷ T) | con las dos (11:0) |
|---|---|---|
| familias netas | **6** | **3** |
| de qué sectores | 3, 1 y 2 (Q); 3, 2 y 1 (u) | las tres con etiqueta 0 |
| taquión, gravitino | ninguno | ninguno |
| cierre en SU(8) | sí | sí |

Las cargas de E46: F (0,0,0) más un par suelto de carga 2, Fᶜ (0,0,0), cuatro (6,1,1) de carga 1, y los dos que rompen 0 y 1. *Cumple la regla de build-sister* (2s + b + b′ = 3) con dos campos que rompen distintos. Las fuerzas de E46 ya estaban calculadas en build-point20 (fallo 0,06 a 0,10) y también su defecto: la tercera familia sale 10⁻⁸. Dividir no cambia nada de eso: es la misma cuerda leída de otra forma. `numerical`

### B2. Las compañeras no vuelven

*Argumento.* Un gravitino tiene p = 0. Si naciera en el sector k del paso T, su etiqueta k ÷ 3 = p·u sería 0, luego k = 0. Y en k = 0 ya no estaba en D20. Así que **ningún paso de orden tres devuelve las compañeras.** `symbolic`; comprobado en todas las cuerdas que siguen. Para el taquión no hay argumento así: 1 de 60 lo tiene. `numerical`

### B3. D20 ÷ T, contado

| pasos T mirados | con tres familias enteras | nota |
|---|---|---|
| 48: los que en D20 dan familias de carga igual y no nula, tres (6,1,1), ningún (1,2,2) | 0 | familias netas 0, o rotas 2 y −2 |
| 52: los que dejan neutras las tres familias de D20 | 4 | las otras 48 dan 6. Las 4 tienen los mismos números que D20 (444, 764, 78): quizá son D20 otra vez, no lo he comprobado |
| 140 al azar | 38 | las 38 con cierre y sin taquión; 44 dan 0, 9 dan 6, 4 dan 9, 45 rotas |

`numerical`. El azar da 27 de cada 100: *tres familias no es una señal del paso de tres*.

**D20 leída como cuerda de orden seis.** Dividir es reversible. Las 48 primeras dicen esto: se parte de una cuerda con *cero* familias netas, se divide por el paso de tres contrario, y sale D20, con sus tres familias nacidas todas en sectores desplazados, con la misma carga. Así se ve que el número de familias no es propiedad del paso de dos solo. `symbolic` la vuelta, `numerical` las familias.

**Una familia en cada cajón.** Una de las 140 (regla 0011010112) tiene F (0,1,2), Fᶜ (0,1,2), ningún (6,1,1) ni (1,2,2) ligero por carga, y cierre. Además del ángulo de Cabibbo (A5), falla otra cosa: sus escalares (4,1,2) no tienen espejo, y no hay forma de romper la fuerza de la derecha con D = 0. `numerical`

## C. SU(5) volteada con un solo paso de orden dos

### C1. Qué se impone y qué se deduce

- *Impuesto:* cuatro dimensiones, el giro derecho (1,1,2)/6, la madre de D20 con V = (10,21,37) y sin W, un paso d de orden dos unido a (−1)^F, y que quede SU(5) y no más en el primer E8.
- *Deducido:* todo lo demás.

Los pasos: 6 clases en el primer E8, 6 en el segundo, 14 en E6, y dos signos. Son 1008; 240 cierran.

| condición | cuántas |
|---|---|
| cierran | 240 |
| sin taquión | 42 |
| sin gravitino | 42 |
| tres familias enteras con cierre en SU(8) | 26 = 13 y sus espejos |
| además, 10 y 10b que rompen, D = 0, y solo SU(3) × SU(2) × U(1) y SU(8) | 12 de 13 |

`numerical`

**Una regla que no esperaba.** En las 42, (Q + u) ÷ 2 = ±3, contando familias netas. El paso puede repartirlas mal entre Q y u (1 y 5, 7 y −1…), pero la media no cambia. *El 3 viene de la madre; el paso solo decide si salen enteras.* `numerical`, 42 de 42. Que salgan enteras ocurre en 26 de 42, así que tampoco es una señal.

**Error mío, corregido.** La primera pasada decía seis familias. Sin W, el programa recorría dos veces el mismo sector y lo doblaba todo. Lo vi porque las fuerzas ocultas salían repetidas.

### C2. Las trece cuerdas

Todas tienen SU(5) × SU(8) × U(1)s, un (1;28b), un (1;70) y nada con medias cargas fuera de SU(8). Las anomalías cúbicas dan cero con un solo axión, y la hipercarga no es anómala. Solo cambian las fuerzas ocultas pequeñas y los pares.

| cuerda | fuerzas ocultas pequeñas | fermiones 10 y 10b con nuestras cargas | escalares 10 y 10b de la misma mano | ¿rompe bien? | ¿dos pares para las fuerzas? |
|---|---|---|---|---|---|
| S0 | SU(2) × SU(3) | 5 y 2 | 4 y 1 | sí | sí |
| S1 | SU(2)³ | 4 y 1 | 5 y 2 | sí | no |
| S2 | SU(2)³ | 5 y 2 | 4 y 1 | sí | sí |
| S3 | SU(2) × SU(3) | 4 y 1 | 5 y 2 | sí | no |
| S4 | SU(2) × SU(4) | 5 y 2 | 4 y 1 | sí | sí |
| S5 | SU(3) | 5 y 2 | 4 y 1 | sí | sí |
| S6 | SU(2)² | 6 y 3 | 3 y 0 | **no** | sí |
| S7 | SU(3) | 5 y 2 | 4 y 1 | sí | sí |
| S8 | SU(3) | 4 y 1 | 5 y 2 | sí | no |
| S9 | SU(4) | 3 y 0 | 6 y 3 | sí | no |
| S10 | SU(2) × SU(4) | 4 y 1 | 5 y 2 | sí | no |
| S11 | SU(2) × SU(4) | 5 y 2 | 4 y 1 | sí | sí |
| S12 | SU(2)³ | 5 y 2 | 4 y 1 | sí | sí |

`numerical`

- **Siete cuerdas cumplen las dos columnas:** S0, S2, S4, S5, S7, S11 y S12.
- **Hay además un par 10 + 10b raro, igual en las trece.** Es el compañero fermiónico de los bosones que se separaron, los de SO(10) fuera de SU(5). Sus quarks llevan 1/3, 2/3 y 4/3, y leptones de carga 1. *No es un par de los que piden las fuerzas.* Con los campos neutros, de una sola mano y hasta cuatro, no recibe masa.
- **Quedan escalares de sobra:** tres familias escalares netas, como en D20. Es el mismo problema de siempre y aquí no mejora.
- **Quarks pesados a primer orden:** de 6 a 11 Higgs distintos dan masa a un solo quark cada uno. Cuál es el Higgs ligero sigue siendo elección.
- **Diferencia con nosusy-flipped.** Allí ocho cuerdas SU(5) fallaban porque el 10 no tenía un 10b de la misma mano. *Aquí lo tienen doce de trece.*

### C3. Las fuerzas

Un lazo, con M5 (donde se rompe SU(5)) y las masas libres, y α₅ = α_X en la escala de cuerda 3 · 10¹⁷ GeV. El fallo es la mitad de la diferencia mayor entre los 1/α.

- Un par entero 10 + 10b suma lo mismo a la débil y a la fuerte (2 y 2) y poco a la tercera (0,4). *Por eso no estropea el cruce a 10¹⁷.*
- Un par 5 + 5b del tipo (D, H) suma 2/3 a las tres. No hace nada.
- Hacen falta dos pares de diez o más. Los números están en el paso 7 de la página. `numerical`, sobre una estimación a un lazo.
- El par raro empuja en contra (suma 5,2 a la tercera). Tiene que pesar:

| masa del par raro | dos pares de verdad: fallo y masa | tres pares: fallo y masa |
|---|---|---|
| 10¹⁴ GeV | 0,23; 10³ GeV | 0,01; 10⁷ GeV |
| 7 · 10¹⁴ GeV | 0,07; 10³ GeV | 0,02; 4 · 10⁷ GeV |
| 10¹⁶ GeV | 0,02; 8 · 10³ GeV | 0,01; 3 · 10⁸ GeV |
| muy pesado | 0,01; 3 · 10⁵ GeV | 0,04; 4 · 10⁹ GeV |

*Como las siete cuerdas tienen justo dos pares, la predicción es: dos familias de quarks nuevos completas (Q, d) entre 10³ y 3 · 10⁵ GeV.* Con 7 · 10¹⁴ me refiero al tamaño de un lazo, 0,0023 · 3 · 10¹⁷.

Consecuencias: 1/α₅ baja a 25 o 32; M5 = 10¹⁷ GeV aleja el protón por bosones de SU(5). Pero los que rompen valen v ≈ M5 ÷ M_s ≈ 0,3. *Ya no son un número pequeño*: en D20 la protección de los quarks nuevos descansaba en v pequeña, y aquí no sirve. `heuristic`

### C4. La regla de orden tres, a mano y contada

Con 10 de carga f, el Yukawa 10·10·5_H da h = −2f = f, y 10·5b·5b_H da carga 0 para la 5b. **En SU(5) volteada el Higgs puede llevar carga**: no hace falta que sea 0, como en D20. `symbolic`

Las 88573 reglas de cada cuerda, 1151449 en total:

- Entre 553 y 3253 por cuerda casan las tres familias con los tres Yukawas.
- Dejan ligeros de 2 a 4 pares 10 + 10b, sin pares (u, L): **solo S0 y S6, 243 reglas cada una.** (Aquí solo cuentan los pares con nuestras cargas.)
- En S0, de las 243, *ninguna* deja neutros a la vez un 10 y el único 10b. S6 no tiene 10b.

Lo mismo con un signo (orden dos), 4095 reglas por cuerda: 32 en S0 y 32 en S6, y ninguna con los dos que rompen neutros.

**Resultado: en las trece cuerdas ninguna regla de orden dos ni tres protege los pares que piden las fuerzas sin que la rompan los campos que rompen SU(5).** `numerical`, cuenta completa. Como v ≈ 0,3, una regla rota ahí no protege nada.

### C5. SU(5) volteada y además un paso de orden tres

Es la cuerda del encargo, literal: el cubo del paso separa y quita compañeras, el cuadrado es T. 250 pasos T al azar, 50 sobre cada una de cinco cuerdas (S0, S1, S4, S8 y S10):

- 236 dan familias rotas, 7 dan 0, 4 dan 1, 1 da 2 y **2 dan tres enteras**;
- de las dos, una agranda la fuerza a SO(10) y no sirve;
- la otra es la más limpia que he visto: **solo SU(5) × SU(8) y U(1)s, 277 fermiones** (D20 tiene 444), tres familias en el cajón 0, *ningún par 10 + 10b con nuestras cargas*, cierre, sin taquión ni compañeras. Pero no tiene 10b escalar y no se rompe con D = 0, y sin pares las fuerzas fallan por 6,3. **Apartada.**

`numerical`. Aquí el azar da tres familias 2 veces de 250: mucho más raro que sobre D20, porque T suele partir el 10.

### C6. Cuánto pesan los pares

Con todos los campos neutros que pueden encenderse con D = 0 (de 82 a 148), productos de una sola mano:

- los pares de verdad se casan *a primer o segundo orden* en las siete cuerdas que sirven;
- en S0 todas las entradas son de orden dos o tres; en las otras seis hay entradas de orden uno.

Para bajarlos a 10³–10⁵ GeV hay que apagar campos. `numerical`

### C7. Apagar campos: seis cerradas y una abierta

Un programa entero busca entre *todos* los conjuntos de campos neutros a la vez. Pide: D = 0, al menos un 10 y el 10b encendidos, y ningún producto de hasta n campos con la carga de una masa 10 × 10b. Mira solo cargas, no tamaños.

| cuerda | productos prohibidos | n | ¿hay vacío? |
|---|---|---|---|
| **S0** | campos y conjugados | 3 | **sí: 76 campos, quedan 8 raíces nuestras, ninguna U(1) de más** |
| S0 | solo campos | 4 | sí: 97 campos, lo mismo |
| S2 | solo campos | 3 | sí: 96 campos, lo mismo |
| S2, S4, S5, S7, S11, S12 | campos y conjugados | 3 | **no hay ninguno** |

`numerical`. El programa devuelve "imposible", no "no encontrado". Hipótesis: el menor φ² encendido es al menos 1/50 del mayor posible.

**Qué decide.** En esas seis, algún par recibe una masa de 0,0023 · x² · 3 · 10¹⁷ GeV o mayor. Con x = 0,1 son 7 · 10¹² GeV. Las fuerzas piden que la media (en logaritmo) de los dos pares sea 3 · 10⁵ GeV como mucho: el otro tendría que pesar menos de 1 GeV. *Cerradas*, salvo que un coeficiente sea cero por algo que las cargas no ven. `heuristic` en el tamaño.

**S0 sigue abierta.** Con n = 3 la masa empieza como pronto en x⁴. Falta mucho hasta 10⁻¹²: con un conjugado haría falta x⁹ a x = 0,1.

*Error mío, corregido:* la primera vez puse al revés el signo de la carga del escalar. Lo vi porque en S2 no salía una masa de un campo que C6 sí tenía. Las cifras de la tabla son las buenas; las de "campos y conjugados" no dependían del signo.

## D. El teorema, con sus hipótesis

*Hipótesis.* (1) El paso T de orden tres desplaza solo la parte izquierda y conmuta con el giro V. (2) El giro derecho es (1,1,2)/6 sobre la red de E6. (3) Las fuerzas que se ven no son tres copias barajadas.

*Enunciado.* (i) La etiqueta del sector de T es p·u, con u en las U(1) que la cuerda ya tiene: es exacta y es de gauge, pero no es nueva. (ii) Una regla elegida u viene de un paso si y solo si (3u)² = 0 módulo 6. (iii) T no devuelve las compañeras. (iv) Si la etiqueta se conserva al romper la fuerza de la derecha y el Higgs ligero lleva 0, una familia en cada sector da ángulo de Cabibbo cero.

`symbolic`. *Única salida:* un T que baraje tres fuerzas iguales. No lo he mirado.

## E. Correcciones a la sección A, abiertas

La sección A se subió antes de calcular y queda como estaba. Dos cosas eran falsas:

1. **A3, "D20 con su regla ya es una cuerda con un paso de orden seis".** Solo si (3u)² = 0 módulo 6. Los puntos N43c, N46c y P28 de D20 no lo cumplen; los de 11:0, sí.
2. **A3, "3u² par es lo mismo que no tener anomalía".** Falso: las dos cosas son independientes.

Una se quedó corta: A4 decía que los sectores "reponen" las familias que se van. Pueden reponer de más, de menos o rotas.

## F. Límites

- F = 0 no está mirado en las trece cuerdas. D = 0, sí.
- Las masas de un lazo de los escalares y la energía del vacío, tampoco.
- Las fuerzas son de un lazo, con masas puestas a mano; los escalares extra no cuentan.
- Solo una madre para la puerta volteada, la de V = (10,21,37), que es la de D20, 9:0 y 11:0. La de más madres no está mirada.
- "Solo el paso de tres" no se ha calculado: sin la parte de dos la cuerda tiene compañeras y la fuerza unida entera, por construcción.
- En B3 los pasos respetan SU(4) × SU(2)² × SU(8). Uno que rompa más no está en la cuenta.

## G. Registro propuesto

- **R18355** La etiqueta de sector de un paso izquierdo de orden tres es un elemento de las U(1) de la cuerda. `symbolic`
- **R18356** Una regla de orden tres viene de un paso si (3u)² = 0 mod 6: 9841 de 29524 en 10:0, 9:0 y 11:0; las de E11 y E46 lo cumplen, las de N43c, N46c y P28 no. `numerical`
- **R18357** Un paso izquierdo de orden tres no devuelve los gravitinos. `symbolic`
- **R18358** De 140 pasos al azar sobre D20, 38 dan tres familias enteras, con cierre y sin taquión. `numerical`
- **R18359** Si la regla protege los quarks nuevos, las tres familias llevan la misma carga (Cabibbo). `symbolic` con tamaño `heuristic`
- **R18360** Trece cuerdas SU(5) volteada × SU(8), un solo paso de orden dos, sin compañeras ni taquión, tres familias y cierre. `numerical`
- **R18361** Doce de ellas tienen 10 y 10b de la misma mano que rompen con D = 0 a SU(3) × SU(2) × U(1) × SU(8). `numerical`
- **R18362** En las 42 cuerdas sin taquión, (Q + u) ÷ 2 = ±3. `numerical`
- **R18363** SU(5) volteada con M5 cerca de 10¹⁷ GeV pide dos o más pares 10 + 10b; con dos, entre 10³ y 3 · 10⁵ GeV. `numerical` a un lazo
- **R18364** Ninguna regla de orden dos ni tres de las trece protege esos pares con 10 y 10b neutros. `numerical`, completa
- **R18366** En S2, S4, S5, S7, S11 y S12 no hay vacío con D = 0 que rompa SU(5) y evite los productos de hasta tres campos (conjugados incluidos) en la masa de los pares; en S0 sí, con 76 campos. `numerical`
- **R18365** 11:0 con la regla de E11 o E46 es una cuerda de seis familias dividida por un paso de orden tres: 6 → 3. `numerical`

## H. Siguiente paso exacto

En S0, con el conjunto de 76 campos (está en los datos):

1. Subir n a 4, 5… con conjugados hasta que el programa diga "imposible". Eso da el orden más alto al que se puede retrasar la masa de los pares. Si es menor de 9, S0 se cierra y con ella esta puerta en la madre V = (10,21,37).
2. Si no se cierra, añadir F = 0, los tres Yukawas de las familias y que los pares (u, L) sí pesen. Luego, las fuerzas con el espectro de verdad. *Solo ahí se decide D21.*

Lo otro que vale la pena: 11:0 leída como 6 → 3. Su defecto es la tercera familia, 10⁻⁸. La madre de seis familias es nueva y da otro punto de partida para corregirla.

---

## A. A mano

Notación: V es el giro (orden 6, a la derecha), W el paso de orden dos con (−1)^F, T el de orden tres, k = 0, 1, 2 el sector de T, p el vector de cargas de la izquierda, I* la red de la madre.

### A1. (a) Las fases

2 y 3 no tienen factor común: un paso S de orden seis es lo mismo que W y T juntos. Las condiciones se separan:

- W: la de siempre, con (−1)^F. No cambia.
- T: 3T en la red de las raíces, **3T² par**, 6V·T y 2W·T enteros.

*(−1)^F no toca a T.* No hay condición cruzada. `symbolic`

### A2. (e) Qué es la carga del sector

Un estado del sector k tiene p en I* + kT (más lo que pongan V y W). En un choque la suma de p es 0. Entonces la suma de kT está en la red, y eso solo pasa si **la suma de k es 0, 3, 6…** La regla es exacta a cualquier orden.

Pero sale *solo de p*. El sector es una función de p que respeta las sumas, y toda función así se escribe k ÷ 3 = p·u, con u un vector fijo de la izquierda. Por tanto:

**La etiqueta del sector es un elemento de las U(1) que la cuerda ya tiene. No es una carga nueva.** `symbolic`

Hipótesis: T conmuta con V y es una traslación de la izquierda. ¿Y si T mueve también la derecha? La red derecha es E6 y el giro (1,1,2)/6 deja quietos 1 × 1 × 3 puntos: los tres del centro de E6. Ese centro está pegado al de la izquierda, así que mover la derecha equivale a mover la izquierda. *No escapa.* Solo escapa un T que baraje tres fuerzas iguales, que no es una traslación.

### A3. La consecuencia: ida y vuelta

Dividir por T y dividir después por u devuelve la cuerda de partida. Así que:

- una cuerda con una regla de tres *elegida*, u, con 3u² par, es la misma cosa que
- una cuerda con un paso de orden tres cuya etiqueta *es* esa regla.

**D20 con su regla ya es una cuerda con un paso de orden seis, vista desde otra red.** Lo que se elige no es la regla: es qué campos se encienden, que pueden romperla o no. Eso sigue siendo elección en las dos descripciones.

Lo que sí se gana es una condición: 3u² par es lo mismo que pedir que la regla no tenga anomalía. Espero que coincida con A = 0 de build-point20, o sea *quarks nuevos de tres en tres*. Lo comprobaré.

### A4. (b) Las familias

Sea n₀ + n₁ + n₂ el reparto de las familias de la cuerda sin T según su carga bajo T. Al dividir quedan n₀, más las que nazcan en los sectores 1 y 2.

- *T divide* (18 → 6, 9 → 3) si los sectores 1 y 2 no traen familias netas.
- *T no divide* si cada sector repone las que se van. Con 6 → W → 3 hace falta que el total siga en 6 antes de W. Es la ida y vuelta de A3: siempre hay cuerdas así.

Así que (b) no mata nada. La madre de D20, con seis, vale.

### A5. (c) Qué cargas tienen que llevar las familias

El Higgs ligero lleva 0 y F y Fᶜ son opuestas (build-point20).

*Con (0,1,2)*, cada F solo casa con un Fᶜ, y con el mismo para u y para d, porque H y su conjugado llevan 0. Las dos matrices son la misma permutación. **Ángulo de Cabibbo exactamente cero** mientras la regla viva.

¿Qué la rompe? Los campos que rompen la fuerza de la derecha, de tamaño v = M_R ÷ M_s. El ángulo sale de v²: con M_R entre 10¹² y 10¹⁴ GeV, de 10⁻¹¹ a 10⁻⁷. El medido es 0,22. *Falla por seis órdenes o más.* Si la rompe un campo grande, sale bien el ángulo, pero los quarks nuevos dejan de estar protegidos y las fuerzas pierden sus tres ligeros.

*Lo mismo para cualquier familia suelta:* si una lleva otra carga, sus ángulos salen de v². V_cb = 0,04 y V_ub = 0,004 lo impiden.

**Resultado: si la regla de tres protege los quarks nuevos, las tres familias llevan la misma carga**, (1,1,1) o (0,0,0), y Fᶜ la opuesta. La suma es 3f = 0 módulo 3: sin anomalía, sin pedirlo. `symbolic`, con el tamaño `heuristic`. Es lo que tiene N46c, sin haberlo buscado por esto.

*Lectura:* las tres familias nacen en el mismo sector del paso, no una en cada uno. La idea bonita de "tres sectores, tres familias" choca con el ángulo de Cabibbo.

### A6. (d) Los que rompen

S6 · S6 · B · B′ pide 2s + b + b′ = 0, con B y B′ una pareja con su espejo (no dos gemelos). Con s = 1, b + b′ = 1: los dos llevan 2, o uno 0 y otro 1.

### A7. Qué se decide, y qué haré

1. Comprobar A3 con números: dividir D20 por su propia regla, ver qué cuerda sale "sin el tres", y volver.
2. Comprobar que 3u² par equivale a A = 0 en todas las reglas.
3. Las cuerdas vecinas D20 ÷ T y 9:0 ÷ T no están en nuestras listas. Mirar un número fijo de ellas, contado: tres familias, sin taquión, y familias escalares de sobra.
4. Si no dan nada mejor, pasar a la otra puerta: SU(5) volteada en la madre de D20.

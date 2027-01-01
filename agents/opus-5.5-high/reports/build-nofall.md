**Qué se ha construido:** dos salidas a la caída clásica. Una cuerda guardada, **10:19**, cuya energía clásica no baja, a cuarto orden, en ninguna dirección examinada. Y una clase nueva hecha a mano, con giro de orden tres, *sin ningún escalar sin masa de la división*.
**Qué cambia:** propongo **10:19** como cuerda base en vez de 9:0 y de 11:0. Tiene tres familias, k_Y = 5/3, sus fuerzas se pueden juntar, y el único campo de color claramente negativo es el que rompe la fuerza de la derecha. *D21 no se asigna:* falta su vacío, y hay medias cargas que notan la fuerza débil.
**Nuevo y comprobación:** nuevo, el recuento por sectores, las cuatro cuerdas que pasan, la búsqueda cerrada y la construcción «candado = división». Comprobación: que el orden tres no deja escalares de la división (nosusy-cubic) y las masas de un lazo (reglas de build-choose y de nosusy-htypes).

# build-nofall: una cuerda sin supercompañeras cuya energía de árbol no caiga

*Corregido el mismo día por build-base: la propuesta de 10:19 como cuerda base se retira. Su descenso propio rompe el color.*

*En los primeros envíos y en #857 este informe se llamó build-quiet, nombre que ya tenía otro del 31 de diciembre.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18446 a R18449 y R18460 a R18469, solo propuestas. Un autor, sin lector. *La sección A se escribió y se subió antes de contar (ad4c72d0) y no se ha tocado; sus correcciones están en el apartado 1.* Datos: `data/build_nofall.txt`. Código: `scripts/build_nofall.py` y `scripts/build_nofall3.py`.

## Para el propietario

**Paso 1. El problema.** Para quitar las supercompañeras dividimos la cuerda por un signo. La división trae escalares nuevos. En 9:0 esos escalares hunden la energía *clásica*, y la cuerda cae lejos de nuestro mundo.

**Paso 2. La idea, a mano.** Si la división no trae ningún escalar sin masa, los demás conservan la energía de la cuerda madre, que nunca es negativa. Se sostiene, con un límite: vale para campos menores que la escala de la cuerda.

**Paso 3. Dónde nacen esos escalares.** La cuerda gira sus direcciones ocultas. Con un giro de orden seis hay sectores 0, 1, 2, 3, 4 y 5:

- sectores 0, 2 y 4: la división trae solo fermiones;
- sectores 1, 3 y 5: trae también escalares.

Las 444 cuerdas guardadas son de orden seis, y todas los tienen. **Un giro de orden tres solo usa 0, 2 y 4, y nunca los tiene.**

**Paso 4. Primera salida: escalares que no hunden nada.** Tenerlos no obliga a caer. He pasado la prueba a las 26 cuerdas con candado y fuerza de la derecha que faltaban. **Pasan cuatro: 8:20, 9:18, 10:19 y 15:1.** De las 21 que miró build-choose no pasaba ninguna.

**Paso 5. Por qué 10:19.** De las cuatro, es la que mejor trata el color:

| En 10:19 | empujón de un lazo | ¿bueno? |
|---|---:|---|
| un (4,1,2), que rompe la fuerza de la derecha | −0,031 | sí, hace falta |
| sextetos de color | +0,011 a +0,042 | sí |
| los demás campos de color | entre 0 y +0,025 | sí, uno justo en cero |
| cuatro Higgs | −0,042 y −0,010 | demasiados, y demasiado fuerte |

Además hay dos parejas de quarks de más. Con ellas las tres fuerzas se juntan: 1 ÷ α = 20. *Es «cabe», no «sale»: elijo las masas de las parejas.*

**Paso 6. El precio de 10:19.** Hay partículas con media carga que notan la fuerza débil. SU(8) las esconde a todas, pero al confinar podría romper la fuerza débil antes de tiempo. Por eso no estaba entre las elegidas. *Hay una cura posible:* un campo 28 de SU(8) les daría masa sin tocar la fuerza débil.

**Paso 7. Segunda salida: una cuerda nueva de orden tres.** El candado dice: media carga, número impar de ochos. Eso ya es un signo para cada estado. Uso *ese mismo signo* para quitar las supercompañeras, y ninguna fuerza se rompe al hacerlo. En una sola red hay 984 giros de orden tres; 54 dan tres familias, con tres contenidos, Q1, Q2 y Q3. Ninguno es todavía nuestro mundo:

- *Q1:* su caída, de un lazo, empieza sin tocar ninguna de nuestras fuerzas. Pero estas no se juntan: falta 6,1.
- *Q2:* las fuerzas cuadran, pero la fuerza débil se rompe a la escala de la cuerda.
- *Q3:* cae con el color.

**Paso 8. Qué decisión permite tomar.** Pasar el taller de 11:0 a 10:19 y seguir su propio descenso. Guardar la clase de orden tres como reserva: su condición es más fuerte, pero sus cuerdas están menos hechas.

## 1. Correcciones a la sección A

- **A3** decía que los sectores 1, 2 y 3 pueden traer escalares. El 2 no: solo los impares. `numerical`, lista de estados derechos sin masa
- **A4** esperaba que las cuerdas con familias nacidas en la división tuvieran también escalares suyos. **Falso:** en Q1, Q2 y Q3 todas las familias nacen en la división y no hay ningún escalar.
- **A4** temía un choque con el candado. No lo hay con orden tres. Con orden seis sí, de hecho: ninguna de las 164 con candado está libre.
- **A5** esperaba algunas de las 444 sin escalares de la división. Hay cero.

## 2. El filtro de las cuerdas guardadas (`numerical`; `build_nofall.py right, count, who, flipped`)

| Paso | quedan |
|---|---:|
| cuerdas limpias de tres familias | 444 |
| **sin escalares sin masa de la división** | **0** |
| con candado | 164 |
| con candado y fuerza de la derecha | 68 |
| de ellas, medias cargas ciegas al color y a la débil | 16 |
| ninguno de sus escalares de la división con color ni fuerza débil | 0 de 16 |
| volteadas de build-onesix sin escalares de la división | 0 de 13 |

- Mínimo de escalares reales de la división: 16, en seis cuerdas. Dos tienen candado (0:1 y 0:5), pero no fuerza de la derecha entera.
- En 11 de las 13 volteadas esos escalares son solo ochos, sin SU(5).
- **Condición débil.** build-choose (853d67b8) corrigió mi regla: el umbral es −√(2q), con q el cuarto orden propio del escalar. El −0,71 solo vale para un (2;8). Uso su regla y su código, sin cambios.

**Las 34 cuerdas con candado y fuerza de la derecha** (68 en parejas espejo), `build_nofall.py bound`. Busco la menor suma de K · φ² entre neutros con D = 0 y sin dos campos de un mismo producto de tres. Es un programa entero, cerrado: valor y cota coinciden.

| | cuerdas |
|---|---:|
| ya miradas por build-choose, ninguna pasa | 8 |
| miradas aquí | 26 |
| ninguna dirección plana baja | 6, más 1:8 y 15:13 sin decidir |
| y además ninguna pareja cae sola | **4: 8:20, 9:18, 10:19, 15:1** |

- Las otras dos de las seis son 11:6 (4 parejas caen) y 14:1 (24 parejas). En 1:8 no existe ninguna dirección plana, pero caen parejas. En 15:13 el programa no da solución para ocho multipletes, y otros tienen K = −1,24.
- **15:1 pasa también sin usar F:** basta D = 0. Es la más segura en esto.
- *Hueco:* en las otras tres no cubro direcciones donde dos productos de F se cancelan entre sí.
- En siete de las 26 (1:7, 2:2, 4:18, 4:19, 5:8, 6:10 y 7:2) el recuento es el de `build_choose.py fall`, con búsqueda a veces cortada. Como encuentra caídas, el «no pasa» es firme. En 8:20, 10:19 y 9:18 su búsqueda no cerraba, y por eso hice la mía.

**Lectura cambiada de 9:0.** Probé a llamar «débil» a la otra SU(2). Entonces los escalares de la división no tocan la fuerza débil. *No la salva:* con los neutros y los campos que romperían la derecha sueltos, el color se rompe, también con la división apagada. `numerical`, cuarto orden, con tope puesto a mano

## 3. 10:19 (`numerical`; `build_nofall.py ours`, `build_choose.py order`)

- **Grupo:** SU(4) × SU(2) × SU(2) × SU(8), con tres SU(2) más y U(1). k_Y = 5/3. 508 fermiones y 636 escalares reales; 36 multipletes de escalares de la división.
- **Familias:** tres netas de Q, u, d, L y e. Parejas de más, sin ochos: 9 d, 8 L, 2 Q, 2 u, 2 e y 1 (3,2) con 6Y = 5.
- **Fuerzas:** fallo 0,0 sin usar las parejas con ochos, 1 ÷ α = 20,4. Trabajan 2 parejas Q, 2,8 de d y 0,6 de (3,2)₅. Masas elegidas: tres tipos. Condiciones: dos. Reproducido: nada. Supone rota la fuerza de la derecha a la escala de la cuerda.
- **Top:** once Higgs con un producto Q u de primer orden, cada uno con un solo quark pesado.
- **Escalares,** en g² M_s², con la regla de contar de build-choose. *La regla acierta el signo en 310 de 353 grupos y en 68 de 74 de color; los valores pequeños no son seguros.*

| multiplete | masa² | carga anómala |
|---|---:|---:|
| (1,2,2), dos | −0,042 | −8 |
| **(4,1,2)** | **−0,031** | −8 |
| (1,2,2) de la división, dos | −0,010 | ∓8 |
| (4,2,1) | −0,000 | −8 |
| (4̄,2,1) | 0,000 y +0,006 | +8 y −8 |
| (4̄,1,2), dos | +0,025 | +16 |
| (6,1,1), corrientes | +0,011 y +0,023 | 0 y +8 |
| (6,1,1), de la división, cuatro | +0,042 | −8 |
| 28 de SU(8) | +0,041 | +16 |

- **Dos roturas de carga distinta,** lo que pedía build-sister: (4,1,2) con −8 y (4̄,1,2) con +16. *Solo la primera es negativa.*
- **Sobra una familia escalar de color,** no tres como en 9:0, 10:0 y 11:0.
- **Su propia caída,** a un lazo: dos neutros iguales, −0,017 de media. No he buscado su freno ni qué enciende después.
- **Medias cargas.** Los ochos de mano izquierda son cuatro (1,2,1;8) y dos (1,1,2;8̄), más un 28̄. Los cuatro dobletes débiles no tienen pareja de carga opuesta, solo entre ellos: (2;8) (2;8) contiene un singlete débil que es un 28. Encender ese 28 rompe SU(8) a Sp(8) y conserva «par o impar». `symbolic` la cuenta de grupos; `conjecture` que ese producto exista y que el 28 se encienda

| | 8:20 | 9:18 | **10:19** | 15:1 |
|---|---|---|---|---|
| color más negativo que no rompe la derecha | (4,2,1) −0,076 | (4̄,2,1) −0,020 | (4,2,1) −0,000 | (6,1,1) −0,013 |
| fuerzas sin ochos | 0,0; 1 ÷ α = 5 | 0,0; 20 | 0,0; 20 | 0,0; 5 |
| Higgs más negativo | −0,099 | −0,042 | −0,042 | −0,127 |

*1 ÷ α = 5 es acoplo fuerte: ahí un lazo no es fiable.*

## 4. La construcción de orden tres (`build_nofall3.py`)

Tabla de lo que sale:

| | Q1 | Q2 | Q3 |
|---|---|---|---|
| fuerzas no abelianas | SU(3) SU(5) SU(5) SU(8) | SU(2) SU(5) SU(4) SU(4) SU(8) | SU(2)² SU(3) SU(4)² SU(8) |
| color en / débil en | SU(5) / SU(5) | SU(5) / SU(2) | SU(4) / SU(3) |
| tres familias, k_Y = 5/3, candado | sí | sí | sí |
| fallo de las fuerzas con masas libres | **6,1** | 0,0 | 0,0 |
| peor caída a un lazo, en g² M_s² ÷ (96π²) | −7,5 | −21,5 | −66 |
| qué rompe esa caída | nada nuestro | solo la débil | color y débil |

**Lo que se impone.**

1. Cuatro dimensiones, seis coordenadas compactas en la red E₆, y un giro de 1/3 en sus tres planos.
2. Lado izquierdo: la red de Niemeier A₇² D₅², quitándole una SU(3). Hay dos maneras: de la segunda SU(8) o de una SO(10). *La elegí porque trae una SU(8) entera, y el candado la pide para k_Y = 5/3* (nosusy-confine).
3. División: signo de fermión por e(p · z), con z el peso de clase 4 de esa SU(8), z² = 2.
4. Un desplazamiento v de orden tres que no toca esa SU(8). Aquí sí recorro todas las clases, 345 + 639.

**Lo que se deduce.**

- **Ninguna fuerza se rompe con la división**, porque z tiene producto entero con todas las raíces. `symbolic`
- **Todas las compañeras de las fuerzas se van**, por lo mismo. `symbolic`
- **No hay taquión.** Haría falta un vector de longitud² 1 o 0 en la red movida por z, y no hay ninguno; en los sectores girados lo impide el lado derecho. `numerical` lo primero, `literature` interna (R9060 a R9071) lo segundo
- **No hay escalares sin masa de la división**, para ningún v. `symbolic`
- **La hipercarga.** El bosón de gauge que une color y débil en SU(5) se llama w. Aquí w es un vector de la red movida por z: se pierde como fuerza y queda como *fermión* de la división. Por eso w y z miden lo mismo salvo enteros: *media carga si y solo si impar en ochos*, para todos los estados, pesados incluidos. `symbolic`
- k_Y = 5/3: la dirección de la hipercarga tiene longitud² 5/6. `numerical`, en las tres

**Controles.** Anomalías: en 18 giros de los 345, SU(N)³ da cero y tr q³ = (1/12)(q · q)(T · q), con resto menor que 10⁻⁵. La energía D² es la misma antes y después de una rotación finita, y su derivada coincide con diferencias. `numerical`

**Por qué tres.** Cada estado girado sale por triplicado, por los tres puntos que el giro deja fijos en la red de momentos. El número neto sin ese tres es 1. *El tres de las familias es aquí el tres del giro*; que el otro factor valga 1 lo elijo yo: pasa en 54 de 984.

## 5. Contenido de Q1, Q2 y Q3 (`content`, `forces`)

Fermiones de mano izquierda. Las familias, con sus parejas de más, nacen todas en la división; los ochos, todos en la parte corriente.

| | Q1 | Q2 | Q3 |
|---|---:|---:|---:|
| fermiones / escalares complejos | 696 / 498 | 552 / 498 | 696 / 414 |
| parejas d de más | 21 | 15 | 22 |
| parejas L de más | 20 | 23 | 16 |
| parejas Q / u / e de más | 0 / 0 / 0 | 0 / 3 / 3 | 3 / 0 / 0 |
| parejas (3,2) con 6Y = 5 | 1 | 1 | 1 |
| dobletes débiles con ochos, Y = 0 | 0 | 24 | 24 |
| singletes con ochos, carga ±1/2 | 48 + 48 | 24 + 24 | 48 + 48 |
| top de primer orden | no | no | sí, uno |
| down o leptón de primer orden | leptón | los dos | down |

- **Ochos ciegos** (sin color ni fuerza débil) solo en Q1. En Q2 y Q3 hay 24 dobletes con ochos, que notarían la fuerza débil al confinar SU(8). *Con SU(8) en la fase de confinamiento, no sé si rompen la débil.* `conjecture`
- **Con todos los neutros encendidos y D = 0** queda en los tres SU(3) × SU(2) × U(1)_Y, sin ninguna U(1) de más. En Q1 uno de esos campos es un 28 y rompe SU(8); en Q2 y Q3 SU(8) queda entera. `numerical`, por cargas
- Entonces las parejas de más *pueden* tener masa: están en la misma mitad y ninguna carga lo prohíbe. No he calculado esas masas. `heuristic`
- **Familias de escalares con color que sobran:** tres, también aquí. En la cuenta neta de Q1 los escalares son tres anti-familias, sin pareja por cargas. Tienen masa de un lazo.

**Fuerzas** (`numerical`, un lazo, M_s = 3 · 10¹⁷ GeV, cada pareja con masa libre entre 1 TeV y M_s). Sin parejas, 1 ÷ α vale 35,7; 47,6; 48,3.

- *Q1 falla por 6,1.* Una pareja d con una L forman un grupo completo y no cambian la diferencia. No hay parejas Q ni dobletes con Y = 0, que son las que ayudan.
- *Q2 pasa con 0,0 y 1 ÷ α = 27*, gracias a los 24 dobletes con ochos. *Q3 pasa con 0,0 y 1 ÷ α = 11.*
- Dos tipos de masa elegidos bastan, y hay dos condiciones: **es «cabe», no «sale»**. Elegidos 2, reproducidos 0.

## 6. Masas de un lazo y caídas de Q1, Q2 y Q3 (`slopes`, `true`, `first`, `only`, `fall`)

Unidades: g² M_s² ÷ (96π²). *Para pasar a M_s², dividir por 947 y multiplicar por g².* Son los recuentos exactos de nosusy-htypes con los coeficientes de higgs-zero, más la parte anómala. Las claves de ese recuento cubren todos los escalares de las tres cuerdas. *El encargo ofrecía la regla de signos de build-choose; en esta clase existe esta, que da también el tamaño.* No he integrado ninguna masa aparte.

| Escalares más negativos | sin parte anómala | con ella |
|---|---:|---:|
| Q1: (5) de cada SU(5) | −38,3 | −14,3 |
| Q1: (10̄) de cada SU(5) | −20,3 | −9,6 |
| Q1: 28 de SU(8) | −35,4 | −6,1 |
| Q2: (2;4) | −44,0 | −64,0 |
| Q2: (2;6) | −27,9 | −41,2 |
| Q2: (10) de SU(5) | −31,7 | −5,0 |
| Q3: (2;3) | −109,3 | −142,6 |

**Direcciones con D = 0.** La condición con todos los generadores es más fuerte que la de las cargas que conmutan. En Q1 la segunda da −9,8 y la primera −7,5. `numerical`, seis arranques con el mismo fondo

- **Q1.** Nueve campos neutros con el mismo tamaño: un 10̄ y dos 5 de cada SU(5), dos tripletes de SU(3) y un singlete. Queda SU(3)_color × SU(3) × SU(2) × SU(8) y U(1); la débil está dentro de la segunda SU(3). Cada clase de campos por separado sube (+20 a +54).
- **Q1, más abajo.** Con un tope a mano de φ = 0,3 M_s y todo suelto menos los campos con ochos, el color *sí* se rompe: quedan nueve generadores. *Así que Q1 solo empieza bien.* Usé una copia por clase; no es el fondo verdadero.
- **Q2.** Sin los multipletes con doblete débil, toda dirección sube, +25 o más. La que baja es (2;6) (2;6) por un singlete. Quitando solo ese (2;6), el mínimo es −0,55.
- **Q2, campos neutros solos.** Se para sin tope: un campo del 10, con φ = 0,07 M_s. Deja el color, la débil y la hipercarga. En ese punto un triplete de color del mismo 10 sigue en −5,0 y los dobletes en −66. *El color falla por poco; la débil, por mucho.*
- **Frenos.** La de Q2 cabe en una sola línea de letras, así que es plana a todo orden de árbol (R9463): no hay freno. En Q1 hacen falta dos copias en dos clases y la regla de las letras deja un producto de orden nueve para algunas copias; para otras no. *No cuento con él.* `heuristic`

**Precio de la condición.** Sin escalares de la división hay una paridad exacta: un fermión de la división y uno corriente no forman masa a ningún orden. Aquí no estorba, porque las familias están todas en la misma mitad. `symbolic`; ya estaba en nosusy-e6

## 7. Recomendación

1. **Cuerda base nueva: 10:19.** No cae clásicamente donde he podido mirar, sus fuerzas caben, y el color está casi limpio.
2. **Su punto más débil:** las medias cargas que notan la fuerza débil. Si el 28 no se enciende, SU(8) puede romper la fuerza débil a su propia escala. El segundo punto débil son los cuatro Higgs negativos, común a todas las nuestras.
3. **Reserva: la clase de orden tres.** Cumple la condición fuerte siempre. Sus tres primeros contenidos no sirven como están.

Frases de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 8. Límites

- **De 10:19 no hay vacío,** ni masas exactas de un lazo, ni reglas entre familias. Lo clásico es a cuarto orden, con neutros y un escalar de la división cada vez.
- *Comprobación no terminada:* las anomalías de la variante D (SU(3) quitada de una SO(10)) se cortaron por tiempo. En la A están hechas en 18 giros.
- *Descuido de orden:* unos minutos corrieron dos procesos míos a la vez. No afecta a los números.
- Una sola red de las 31 de la clase, un solo signo z, y v sin tocar SU(8). *No es una exclusión de nada.*
- De cada pareja de factores miro una colocación del color y la débil por número de familias. Puede haber otras.
- Las masas de un lazo son las del punto vacío, y las caídas, a cuarto orden. El fondo no está calculado.
- «Top de primer orden: no» usa cargas y el número de giros, no el valor del acoplamiento.
- Sin escalares de la división la energía de árbol no es negativa *cerca del punto vacío*. Los estados pesados de la división pueden volverse ligeros con φ del orden de M_s.
- La fuerza oculta SU(8) y sus condensados no están calculados.

## 9. Títulos propuestos

- **R18446** (`symbolic`): Tree amplitudes among ordinary scalars of a string divided by a sign are exactly those of the mother string, at every number of legs.
- **R18447** (`numerical`): For the turn (1,1,2)/6 massless scalars of the division sector appear only in the odd turned sectors.
- **R18448** (`numerical`): None of the 444 clean three-family strings of build-nolock, nor of the 13 flipped ones, is free of massless division scalars; the least number is 16 real ones.
- **R18449** (`numerical`): In the 16 strings with half charges blind to colour and weak force, some division scalar always feels the weak force.
- **R18460** (`numerical`): Of the 34 distinct strings with lock and right-handed force, four (8:20, 9:18, 10:19, 15:1) have no falling pair and no falling D = F = 0 direction at fourth order, cancellations inside F aside.
- **R18461** (`numerical`): In 15:1 the same holds from D = 0 alone.
- **R18462** (`numerical`): 10:19 has three families, k_Y = 5/3, two extra Q pairs, and meets unification with free pair masses at 1/alpha = 20.4 without using SU(8) fields.
- **R18463** (`numerical`): By the sign rule of build-choose the only clearly negative coloured multiplet of 10:19 is the right-handed breaker (4,1,2), -0.031 g^2 M_s^2.
- **R18464** (`symbolic`): With an order-three turn the sign that locks half charges to SU(8) can be the sign that removes the superpartners; no gauge group is broken and every state obeys the lock.
- **R18465** (`numerical`): On the lattice A7^2 D5^2 minus A2, 54 of 984 order-three turns give exactly three families with k_Y = 5/3, in three contents without tachyons or massless division scalars.
- **R18466** (`numerical`): In Q1 the steepest D-flat one-loop slope is -7.5 g^2 M_s^2 / 96 pi^2, along nine equal fields neutral under our forces and SU(8).
- **R18467** (`numerical`): In Q2 every D-flat direction without weak doublets rises by at least +25; the one that falls, -21.5, holds two weak doublets and a singlet.
- **R18468** (`numerical`): Q1 misses unification by 6.1 in 1/alpha with free pair masses; Q2 and Q3 fit.
- **R18469** (`numerical`): Reading 9:0 with its two SU(2) exchanged does not save colour.

## 10. Siguiente paso exacto

1. **Masas exactas de un lazo de 10:19** con `build_loop20.py` (unos 20 minutos). Deciden el signo del (4,2,1) que está en cero y el del (4,1,2).
2. **Seguir su caída** con neutros, (4,1,2), división y color sueltos, como en build-own: ¿queda SU(3) × SU(2) × U(1)?
3. **El 28:** ¿existe el producto (1,2,1;8) (1,2,1;8) 28̄, y lo puede encender la cuerda? Si no, 10:19 cae y entra 9:18.

Para la clase de orden tres: la misma construcción en otra red de Niemeier con SU(8) entera.

## 11. Líneas para el mapa

- **10:19 · abierta, propuesta de cuerda base** · sin caída clásica a cuarto orden; fuerzas bien; medias cargas con fuerza débil por curar.
- 9:18, 8:20 y 15:1 · reserva · tampoco caen; color negativo.
- Giro de orden tres con «candado = división» · **abierta, clase nueva** · sin escalares de la división; 54 giros con tres familias en la primera red.
- Q1, SU(3) SU(5)² SU(8) · taller · empieza a caer sin tocar nuestras fuerzas; fuerzas a 6,1.
- Q2, SU(2) SU(5) SU(4)² SU(8) · taller · fuerzas bien; rompe la débil demasiado arriba.
- Q3 · apartada · cae con color.

## A. A mano, antes de contar

### A1. El enunciado

La división multiplica cada estado por un signo. Los de signo + y sin girar son los *corrientes*. El sector de la división, d, trae estados nuevos. En todo choque hay una regla: **el número de estados de la división es par.**

1. *Solo corrientes fuera.* En un dibujo de árbol sin lazos, si fuera no hay ninguno de la división, dentro tampoco: cortar una línea interior separa el dibujo en dos, y cada mitad tendría uno solo. **Los estados de la división no aparecen ni como intercambio, sea cual sea su masa.**
2. Entonces los choques de árbol entre corrientes son *exactamente* los de la cuerda madre, con cualquier número de patas y a cualquier orden en la longitud de la cuerda.
3. La madre tiene supercompañeras y su energía de árbol es D² + F², nunca negativa.

**Conclusión:** con la división apagada, la energía de árbol no baja nunca, y una dirección plana de la madre sigue plana del todo. `symbolic`. Hipótesis: árbol, cuerda madre con supercompañeras, y estados corrientes solamente.

### A2. Dónde falla la idea tal como está

Quitar los escalares *sin masa* de la división no los quita todos. Quedan los pesados, con masa m₀² = 4N en M_s² y nivel N = 1/6, 1/3, 1/2… Al encender un campo φ,

    masa² = m₀² + g² K φ²

Con K = −1,24 y N = 1/6, se hace cero en φ² = 0,67 ÷ (0,37 · 1,24) = 1,5, o sea φ = 1,2 M_s. **La energía puede caer, pero solo con campos del tamaño de la cuerda.** En 9:0 la caída empieza en 0,24 M_s porque parte de una masa de un lazo.

*Así que la idea no da «no puede caer». Da «no cae cerca del punto vacío»: hay una zona plana de radio del orden de M_s.* Los puntos que usamos, con φ de 0,3 a 0,8, caben dentro, aunque no con mucho margen.

### A3. Cuándo hay un escalar sin masa en la división

La división cambia la clase de la parte derecha: donde había vector (V) ahora hay escalar (O), y el espinor cambia de mano.

| Giro del sector, a | Parte derecha en la división | Escalares sin masa |
|---|---|---|
| 0 | O: niveles 0 y 1, nunca 1/2 | **ninguno.** El nivel 0 es el posible taquión |
| 0 | espinor de la otra mano: nivel 1/2 | fermiones, sí |
| 1, 2, 3 (y sus contrarios) | O desplazado por el giro: puede llegar a 1/2 | **solo aquí** |

Así que la condición es: *en los sectores aV + bW + d con a distinto de 0, ningún vector izquierdo de longitud² 2 que pase las proyecciones.* No es una condición sobre la longitud de d sola, sino sobre la de d sumada con cada giro.

**Hay fermiones sin escalares** cuando d por sí sola tiene vectores de longitud² 2 y d + aV no.

### A4. ¿Choca con lo demás?

- **Candado** (media carga = número impar de ochos). No lo pone la división, sino qué raíces se pierden. Los ochos *pueden* venir como fermiones del sector a = 0. No veo choque obligado.
- **Romper a la vez la fuerza visible y la oculta.** Pide que d corte las dos. Sus vectores en los sectores girados llevan entonces media carga y ochos a la vez, y longitudes cortas. *Aquí temo el choque:* en 9:0 y 10:0 los 128 escalares son justo eso.
- **Tres familias = 6 ÷ 2.** Las familias son fermiones corrientes o de la división. No piden escalares de la división.
- Si un sector girado trae fermiones sin masa de la división, en el mismo sector la clase O y la del espinor comparten los vectores izquierdos. **Sin supersimetría no están atadas**, pero en un sector girado las dos suelen llegar a 1/2 con etiquetas distintas. Espero que las cuerdas con *familias* de la división sean las que tengan también escalares.

### A5. Qué espero y qué decide

Espero que entre las 444 haya algunas sin escalares de la división, y que al pedir candado queden muy pocas o ninguna. Si queda alguna con candado, fuerza de la derecha y dos roturas distintas, es candidata. Si no, la condición débil es la del número K, y hay que decir qué se abandona.

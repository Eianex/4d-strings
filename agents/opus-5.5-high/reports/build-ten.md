**Qué se ha construido:** una cuerda sin supercompañeras en la que *todos los dieces se abren igual*. La llamo **D19**. Tiene tres familias exactas, cuatro sextetes (6) de materia, cuatro Higgs, ningún (2, 1, 2) sobrante y ningún (6) escalar. Con D = 0 bajan solo nuestras fuerzas y un SU(2) oculto, y toda partícula sobrante puede tener masa. También un programa nuevo para el giro de orden seis.
**Qué elección cambia:** *la división que quita las supercompañeras puede quitar a la vez los (2, 1, 2) y los (6) escalares.* Estas cuerdas estaban por debajo de la profundidad 26, donde build-deep había puesto su corte. Las fuerzas *no* cierran: por contenido D19 cae en el blanco (de +0,9 a 0,0), pero con el orden exacto de cada masa se separan 7,7.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la condición en una línea, los bloques que la cumplen, D19 y el espectro del giro de orden seis con esta división. Conocido: la unificación SU(4) × SU(2) × SU(2) y las reglas de selección. **Elegido:** la red, los giros, la división y D19 entre 18. **Calculado:** espectros, D = 0, órdenes y fuerzas. **Estimado:** el tamaño v de los escalares.

# build-ten: una sola operación que abre todos los dieces igual

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17691 a R17699 y R17710 a R17713, solo propuestas. Un autor, sin lector, nivel árbol salvo las fuerzas (un lazo). Programa: [build_ten.py](../scripts/build_ten.py). Salidas: [build_ten.txt](../data/build_ten.txt) y [D19](../data/build_ten.json). Viene de [build-few2](build-few2.md).

## 1. Una página para el propietario

**Paso 1. El problema.** Un diez es un grupo de campos que se parte en dos mitades: un (6), con color, y un (2, 2), que es un Higgs. La división que quita las supercompañeras deja una mitad como materia y la otra como escalar. En D17 y D18 unos dieces se abrían de una forma y otros de la contraria. De ahí salían dos males: partículas débiles de sobra, y escalares (6) que ponen en peligro el protón.

**Paso 2. La condición.** Cada diez lleva una etiqueta h, sus cargas fuera de SO(10). La división mide un ángulo con ella, d·h. *Todos se abren igual si d·h = 1/2 para todos.* Entonces cada (6) de materia trae un Higgs, y no hay (6) escalares.

**Paso 3. ¿Cabe?** Sí. En nuestra red hay dos bloques visibles que lo permiten, y con el giro de orden seis hay uno. En los tres falta que las cargas ocultas acompañen.

**Paso 4. Lo que sale.**

| Operación | Cuerdas miradas | Tres familias y dieces iguales |
|---|---|---|
| giro de orden seis | 1601, con dos signos | con 2, 6 o 20 dieces |
| dos giros de orden tres | 2174, con tres fases | con 1, 4, 10, 14, 16 o 18 dieces |

No hay ningún taquión en ellas.

**Paso 5. El número escrito antes.** Mis ventanas de build-few2 decían cuántos (6) ligeros juntan las fuerzas según el peso débil W de los sobrantes. Con cuatro, W debe estar entre −10,8 y 3,8, según lo que pese el cuarto triplete. *Solo una de las 18 cuerdas de nuestra red cumple: D19, con cuatro (6) y W = −2,7.* Con la regla de la entrega anterior las fuerzas quedan entre +0,9 y 0,0.

**Paso 6. La prueba dura.** Enciendo todos los escalares neutros, sin elegir ninguno. Todo lo que sobra gana masa, y eso no pasaba en D17. Pero las masas no son iguales:

| Partículas | Escalares que hacen falta | Masa con ε = 0,17 |
|---|---|---|
| sobrantes con color (4) | 1 | 5 × 10¹⁶ GeV |
| los (6) | 3, 3, 5, 5 | 10¹⁵ y 4 × 10¹³ GeV |
| dobletes débiles con media carga | 4 o más | 2 × 10¹⁴ GeV o menos |

Sale al revés de lo que hace falta. Los débiles quedan ligeros y separan las fuerzas; los de color quedan pesados y no ayudan. *La distancia es 7,7 y el margen era 1. D19 no pasa.*

**Qué decide esto.** La idea de abrir todos los dieces igual funciona y limpia el espectro. No basta para las fuerzas. El camino descansa con una causa clara: *el orden de la masa de los dobletes de media carga*, no el número de sextetes.

## 2. El cálculo

**La condición** (simbólico). Escribo SO(16) = SO(10) × SO(6) en el primer E8. Los desplazamientos son (0⁵; a) y la división d = (1/2, 1/2, 0, 0, 0; d₆, d₇, d₈). Un estado queda como escalar si d·P es entero, y como fermión si es semientero. El (6) tiene fase d·h, y el (2, 2), d·h + 1/2.

- Cambian la fase el vector oculto y las tres coordenadas de SO(6). El punto fijo no la cambia.
- Familias: la mitad izquierda de un dieciséis es fermión con fase 0, y la derecha con fase 1/2. Por eso *no es la misma fase* la que da las familias: ahí hacen falta las dos por igual, y en los dieces solo una.
- El producto de una izquierda, una derecha y un diez de fase 1/2 suma cero: las masas por Higgs siguen permitidas.

**Los bloques** (numérico, lista completa dentro de esta forma).

| Giro | Bloques sin diez contrario en la clase sin girar | Con SO(10) sin crecer a E6 | Profundidad visible |
|---|---|---|---|
| dos de orden tres | 11 | 6, dos salvo el nombre de las puertas | (32, 24, 24) y (28, 24, 24) |
| orden seis | 1 | 1 | 28 en su única puerta |

El del giro de orden seis es a = (2, 3, 3) ÷ 6. Con una puerta la condición *no* es automática: la parte visible queda fijada, y la clase girada dos veces depende aún de la carga oculta.

**El giro de orden seis** (numérico). Ángulos (1, 1, −2) ÷ 6 solo en la derecha, con su desplazamiento equivalente de E6. Control: las anomalías se cancelan en todas las cuerdas comprobadas.

- Solo un contenido tiene tres familias y seis dieces iguales, con grupo oculto SU(6) × SU(3) × SU(2)². Por contenido pasaría: +0,2 y −0,5 con el cuarto, quinto y sexto triplete a orden 0 y 1.
- *Tres parejas de dobletes de media carga, (2L; 2) y (2R; 2), no tienen masa a ningún orden*, ni con el campo que rompe. Ya se habrían visto, y con ellas a 1000 GeV las fuerzas se separan 12,5. Queda apartada.
- La de dos dieces no deja nada sin masa en una de sus versiones, pero sus fuerzas fallan por 6,3.

**D19** (numérico). Es la cuerda 393 del bloque (32, 24, 24), fase 0. Grupo: SU(4) × SU(2) × SU(2) × SU(6) × SU(3) × SU(2)⁴ y varios U(1).

- Tres familias en equilibrio de etiquetas; anomalías a cero; sin taquión.
- 124 escalares neutros bajo SU(4) × SU(2) × SU(2). Con todos encendidos hay solución de D = 0.
- El campo que rompe está con su espejo: tres campos, de los dos signos. Quedan 8 raíces nuestras y 2 ocultas, y rango 5. *No sobra ninguna fuerza U(1).*
- Todos los sobrantes tienen masa a algún orden: (6), (6, 2, 2), los dobletes de media carga y los (4). Lo dice la red entera exacta.
- Tres componentes de Higgs dan masa a primer orden a *tres* quarks up a la vez. No sale un solo quark pesado, que era lo que tenía D17.

**La compuerta** (numérico, un lazo, ε = 0,17). Tres (6) casados en M_R, los demás con dos campos que rompen, y el resto a la altura v. Distancia para n = 0, 1, 2, 3 y 5 escalares extra:

| Cuerda | (6) | W | Distancia |
|---|---|---|---|
| D19 | 4 | −2,7 | +0,9, +0,7, +0,6, +0,4, 0,0 |
| 441 | 4 | 2,7 | de +2,5 a +1,5 |
| las otras ocho con cuatro | 4 | de 8,0 a 10,7 | de +4,8 a +3,0 |
| las de 10 o más | 10 a 18 | de 9,3 a 14,7 | −12 o peor, o sin solución |
| la de uno | 1 | 3,3 | +5,8 |

**Las masas exactas** (numérico). La compuerta suponía todo lo demás a la altura v. En D19 no es así.

| ε | Todo encendido | Con los cuatro (6) protegidos a mano |
|---|---|---|
| 0,06 | +6,8 | +6,3 a +5,6 |
| 0,17 | +7,7 | +6,7 a +6,1 |
| 0,5 | +5,7 | +2,9 a +2,7 |

- Si los dobletes de media carga tuvieran masa con un solo escalar, la distancia sería +2,5.
- Coeficientes 3 y 1/3: +8,1 y +6,6.
- Los de la derecha necesitan más de tres escalares; su orden exacto no lo he calculado y uso 4. Un orden mayor empeoraría el resultado.

**Protón** (simbólico). Desaparece el peligro de los (6) escalares, porque no hay ninguno. Pueden quedar otros tripletes escalares, dentro de los (4, 1, 2), que no he estudiado.

## 3. Elegido y reproducido

| Elegido | Reproducido |
|---|---|
| la red, los dos giros y la división alineada | todos los dieces iguales, sin (2, 1, 2) ni (6) escalar |
| una fase de tres | tres familias exactas |
| D19, una entre 18, *por el contenido que acerca las fuerzas* | D = 0 hasta nuestras fuerzas y un SU(2) oculto |
| M_R, con la hipercarga | masa posible para todos los sobrantes |

No reproducido: que las fuerzas se junten; un solo quark up pesado.

## 4. Límites

- La lista supone que los dieces vienen de un SO(10) que rompe solo la división. Otras formas de llegar a SU(4) × SU(2) × SU(2) no están miradas.
- En nuestra red he mirado las partes ocultas que caben por profundidad, no las que cierran un taquión por fase.
- El tamaño de v es estimado, con coeficiente prestado de cuerdas supersimétricas, igual para todos los escalares.
- D = 0 no dice que el potencial prefiera ese punto. Los escalares cargados se suponen pesados a un lazo.
- Las dos ventanas de cuatro y seis (6) estaban publicadas antes. El borrador de esta entrega nombraba solo cinco y seis.
- *Aviso para build-few2:* su compuerta también suponía los sobrantes a la altura v. Allí las fuerzas finales ya usaban los órdenes exactos.

## 5. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17691 | All SO(10) tens open the same way if and only if d.h = 1/2 for every ten; then no spare (2,1,2) and no scalar sextet | symbolic |
| R17692 | The families need both phases of d.h and the tens only one: the alignment is not the family phase | symbolic |
| R17693 | Visible blocks without a misaligned unturned ten: two (up to the names of the doors) for the two order-three turns, one for the order-six turn | numerical |
| R17694 | With one door the condition is not automatic: the visible phase is fixed, the hidden phase of the class turned twice is free | numerical |
| R17695 | Order-six turn, aligned block: 1601 hidden parts closed by depth, no tachyon; one content with three families and six aligned tens | numerical |
| R17696 | In that content three (2L;2) and three (2R;2) half-charged doublets have no mass at any order, with or without the breaker | numerical |
| R17697 | Today's lattice, aligned blocks of depth 24 to 32: 2174 hidden parts; aligned three-family strings with 1, 4, 10, 14, 16 or 18 tens | numerical |
| R17698 | String D19: no superpartners, three exact families, four sextets and four Higgs from aligned tens, no scalar sextet, no tachyon | numerical |
| R17699 | D19 with every neutral scalar and the breaker on: D = 0, our forces and one hidden SU(2), rank 5, every spare massive at some order | numerical |
| R17710 | By content D19 is the only one of 18 aligned strings inside the window published before (off +0.9 to 0.0) | numerical |
| R17711 | Exact orders in D19: colour spares 1, sextets 3, 3, 5, 5, half-charged weak doublets 4 | numerical |
| R17712 | With those masses the forces of D19 miss by 7.7 at e = 0.17 and by 5.2 or more for every e computed | numerical |
| R17713 | In D19 one Higgs component gives first-order mass to three ups | numerical |

R17714 a R17724 quedan libres.

## 6. Siguiente paso exacto

Una pregunta a mano: *¿qué hace que un doblete de media carga gane masa con un escalar y no con cuatro?* Vive en las clases que añade la división. Hay que escribir la regla de momento derecho para dos campos de la clase wtt y ver qué escalar la completa. Si esa regla lo prohíbe siempre en los bloques alineados, el camino se cierra por las fuerzas con su razón. Si no, dice qué vector oculto pedir, y sería una construcción y no una lista.

**Mapa**

| Modelo | Estado |
|---|---|
| D19 | abierto: el más limpio sin supercompañeras; sus fuerzas fallan por 7,7 y un Higgs hace pesados tres up |
| D17 y D18 | en reserva: dieces de las dos clases |
| Giro de orden seis con seis dieces | apartado: dobletes de media carga sin masa |
| Giro de orden seis con dos dieces | en reserva: todo con masa, fuerzas a 6,3 |

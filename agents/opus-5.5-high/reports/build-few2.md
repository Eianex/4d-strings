**Qué se ha construido:** la condición que deben cumplir las partículas sobrantes para que las fuerzas se junten, escrita antes de mirar, y la cuerda que más margen tiene de las guardadas. La llamo **D18**: sin supercompañeras, tres familias, un quark up pesado por Higgs, 13 sextetes (6) y solo 7 dobletes dobles (2, 1, 2). Le he dado un vacío elegido por una carga suya.
**Qué predicción cambia:** *D18 tampoco junta las fuerzas, y falla por el lado contrario a D17.* A D17 le faltan 3,4 unidades; D18 se pasa entre 3,7 y 9,8, según el vacío, con un margen de 1. La causa es que los tripletes de color protegidos por la carga quedan *demasiado* ligeros, muchos por debajo de lo que ya se habría visto.
**Qué es nuevo y qué es comprobación:** nuevo aquí, el origen común de los (6), los Higgs y los (2, 1, 2), y la regla «un campo que rompe casa como mucho tres (6)». Conocido: la unificación SU(4) × SU(2) × SU(2) y las ecuaciones de un lazo. **Elegido:** la cuerda, la carga y qué escalares se encienden. **Calculado:** el orden de cada masa, M_R y la distancia entre fuerzas. **Estimado:** el tamaño v de los escalares.

# build-few2: ¿cuántas partículas con fuerza débil pueden sobrar?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17672 y R17683 a R17690, solo propuestas. Un autor, sin lector, nivel árbol salvo las fuerzas (un lazo). Programa: [build_few2.py](../scripts/build_few2.py). Salidas: [build_few2.txt](../data/build_few2.txt), [vacíos](../data/build_few2.json) y [órdenes](../data/build_few2_orders.json). Viene de [build-tie6](build-tie6.md).

## 1. Una página para el propietario

**Paso 1. El número, antes de mirar.** Las intensidades de las fuerzas cambian con la energía. Cada partícula sobrante las empuja: las que sienten el color acercan las fuerzas de D17, y las que sienten la débil las separan. Sin sobrantes quedan a 5,7 unidades. Cada (6) ligero acerca 0,7; cada (2, 1, 2) separa 0,2. Con eso escribí cuánto peso débil W puede sobrar, y lo guardé antes de abrir la lista.

**Paso 2. De dónde salen los (2, 1, 2).** Cada diez del grupo SO(10) se parte en dos mitades: un (6) y un (2, 1, 2). La división que quita las supercompañeras deja una mitad como materia y la otra como escalar. Hay dos orientaciones:

| Orientación | Materia | Escalar | Efecto |
|---|---|---|---|
| A | (6) | (2, 1, 2), es decir, un Higgs | acerca las fuerzas |
| B | (2, 1, 2) | (6) | separa las fuerzas y pone en peligro el protón |

*Un Higgs trae siempre un (6) de materia.* D17 tiene 9 dieces de tipo A y 11 de tipo B. Ese reparto lo fijan los vectores ocultos, no las tres familias.

**Paso 3. La compuerta.** De los 25 contenidos guardados con SU(4) × SU(2) × SU(2), cinco caen dentro del margen y otros cinco lo superan por el lado bueno. D18 es el que más lo supera: 13 de tipo A y 7 de tipo B.

**Paso 4. La prueba.** El vacío lo elige una carga de D18, con una regla fijada antes de calcular las fuerzas: la que protege más (6). Todo lo cargado puede tener masa, y quedan solo nuestras fuerzas y Sp(8). Con el tamaño natural de v, ε = 0,17:

| Vacío | (6) protegidos | M_R | Distancia (debe ser menor que 1) | Triplete más ligero |
|---|---|---|---|---|
| el de la regla | 9 | 1 × 10¹¹ GeV | −9,8 | casi cero |
| el que menos falla | 4 | 7 × 10¹¹ GeV | −3,7 | 0,6 GeV |
| el único sin tripletes ya excluidos | 4 | 2 × 10¹¹ GeV | −5,2 | 3000 GeV |

*Ninguno pasa.* Al vacío de la regla, además, le quedan dos parejas de tripletes prácticamente sin masa.

**Paso 5. Por qué.** El campo que rompe la fuerza derecha puede dar masa a un triplete solo si lo casa con un miembro de las tres familias. Por eso casa *como mucho tres* (6). Los demás necesitan dos campos que rompen y varios escalares, y su masa cae de 10¹² GeV a miles de GeV o a casi nada. Con D17 faltaba color. Con D18 sobra.

**Qué decide esto.** D17 y D18 quedan a los dos lados del blanco. Rehaciendo la cuenta del paso 1 con la regla de tres, el blanco está en *cinco o seis* (6) ligeros. Es un objetivo que no conocía al empezar. No cierro el camino: he probado ocho clases de vacío de D18, no todas las cuerdas.

## 2. El cálculo

**El número del paso 1** (numérico, un lazo; guardado en el commit 8be030f5 antes de la compuerta). ε = v ÷ escala de la cuerda = 0,17; el (6, 2, 2) a ε³; error permitido 1 en 1/α. W es el coeficiente débil menos el de SU(4) de lo que queda a la altura v.

| (6) ligeros | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| W máximo | −5,6 | −1,9 | 1,5 | 4,5 | 7,3 | 9,8 |

- Por unidad de coeficiente a la altura v: débil +0,19; SU(4) −0,24; derecha +0,06.
- Una pareja (2; 8 + 8̄) vale +1,0. El vacío protegido de D17 tiene 7 ligeros y W = 10,7: falla, como ya se sabía.
- Deben ser pesados a un lazo todos los escalares con carga nuestra salvo un Higgs y el campo que rompe con su espejo. Lo supongo, no lo he calculado. Con ellos a 0,1 de la escala de la cuerda el resultado cambia entre 1 y 2,5.

**El origen común** (numérico, comprobado clase por clase en D17). (6) y (2, 2) piden los mismos vectores ocultos en cada clase. Copias en D17: 9 (6) de materia y 9 (2, 2) escalares, en t, wt y wtt; 11 (2, 1, 2) de materia y 11 (6) escalares, en U, t, w y wtt.

**La compuerta** (numérico). Con todos los (6) ligeros y lo demás a la altura v:

| Resultado | Contenidos | Distancia |
|---|---|---|
| se pasan de color | 5 | −7,8 (D18), −4,1, y tres con −3,0 |
| dentro de 1 | 5 | −0,9, −0,5, 0,0, +0,9, +1,0 |
| no llegan | 15 | de +1,2 a +7,1; D17 tiene +1,4 |

Solo sirve de filtro: ninguna cuerda conserva ligeros todos sus (6). Por eso elegí la de más margen, y no una de las cinco del centro. *Esas cinco y las otras cuatro que se pasan no tienen vacío calculado.* Los demás contenidos de build-deep, con SU(6) × SU(2), no entran: el número del paso 1 no vale para ellos, y ya estaban apartados por la hipercarga.

**D18** es la cuerda (B, 16, 77, 2329, 2, 0), lectura 5, con SU(8) × SU(2) × SU(2) oculto. Conserva las etiquetas en equilibrio, el espejo del campo que rompe y la regla de profundidad, heredados de build-deep y build-color.

**Los vacíos** (numérico). Hay 5359 cargas y 3751 conjuntos distintos de escalares neutros. He mirado algo más de la mitad, empezando por los más grandes: 1689 protegen menos de cuatro (6) y 374 dejan alguna pareja d o L sin masa. Quedan 51 vacíos buenos, con 4 a 9 (6) protegidos; doy un representante de cada clase por sus cuentas de masas. Unos 1500 conjuntos pequeños no se han mirado, y una D = 0 quedó sin decidir.

**Las masas** (numérico). El orden de cada masa sale de un programa lineal entero; si no lo hay a ningún orden, lo dice la red entera exacta. Una masa con n escalares y k campos que rompen vale M × εⁿ × (v_B ÷ M)ᵏ, con v_B = M_R ÷ 0,55. En el vacío de la regla:

- los (2, 1, 2) salen a órdenes 1, 1, 3, 3, 6, 10, 10;
- los (6), a 1, 1, 3, 3 y nueve nunca;
- de 16 parejas d, siete tienen masa sin el campo que rompe, dos con uno, cinco con dos y *dos con cuatro*. Estas últimas pesan unos 10⁻¹⁶ GeV: ese vacío no es nuestro mundo.

El programa entero tiene un límite de 20 segundos por masa. Si lo alcanza, el orden dado sería una cota superior.

**Las fuerzas, sin ajustar nada** (numérico, un lazo). La distancia es 1/α de SU(4) menos 1/α débil. Negativa quiere decir que sobra color.

| Vacío | (6) protegidos | M_R (GeV) | ε = 0,06 | ε = 0,17 | ε = 0,5 | 0,17 con escalares a 0,1 | 0,17 con las parejas d en M_R | Triplete más ligero (GeV) |
|---|---|---|---|---|---|---|---|---|
| 0 | 9 | 1 × 10¹¹ | −4,2 | −9,8 | −15,2 | −8,3 | +5,3 | 2 × 10⁻¹⁶ |
| 2 | 8 | 6 × 10¹⁰ | −6,7 | −9,4 | −12,2 | −8,3 | +2,1 | 2 × 10⁻⁵ |
| 10 | 8 | 5 × 10¹¹ | −3,0 | −7,3 | −11,0 | −6,0 | +6,3 | 2 × 10⁻⁴ |
| 18 | 7 | 6 × 10¹¹ | −0,8 | −4,3 | −7,0 | −2,9 | +6,0 | 0,07 |
| 26 | 6 | 1 × 10¹² | −4,1 | −5,0 | −4,2 | −3,2 | +2,8 | 2000 |
| 34 | 5 | 4 × 10¹¹ | −3,9 | −5,5 | −6,8 | −4,2 | +3,3 | 4 × 10⁻¹⁴ |
| 35 | 4 | 7 × 10¹¹ | −2,0 | −3,7 | −3,2 | −2,1 | +3,2 | 0,6 |
| 37 | 4 | 2 × 10¹¹ | −6,6 | −5,2 | −2,2 | −3,7 | −0,1 | 3000 |

Multiplicar todos los coeficientes por 3 o por 1/3 mueve la distancia en 1 como mucho. Con todas las parejas d puestas *a mano* en M_R, la distancia pasa a ser positiva en siete de los ocho y casi cero en el último. El fallo viene, por tanto, de los tripletes por debajo de M_R. Ese −0,1 *no es un acierto*: ahí la masa la pongo yo.

El vacío 18 con ε = 0,06 da −0,8, dentro del margen. Tampoco cuenta como acierto: no es el ε previsto y le quedan tres tripletes por debajo de 1 GeV.

**La regla de tres** (simbólico a orden más bajo). Un campo que rompe, (4, 1, 2), une un (6) con un (4̄, 1, 2) de familia: el triplete del (6) toma como pareja al antiquark d de la familia. Solo hay tres familias netas, así que el rango es tres como mucho. Los otros usan parejas (6)(6), que piden dos campos que rompen. Con n (6) ligeros quedan n − 3 parejas d por debajo de M_R, de masa m. La ventana de W pasa a ser:

| m | 4 ligeros | 5 ligeros | 6 ligeros | 7 ligeros |
|---|---|---|---|---|
| 10¹⁰ GeV | −10,8 a −2,6 | −3,8 a 4,5 | 3,4 a 11,6 | 10,5 a 18,8 |
| 10⁸ GeV | −8,9 a −0,7 | 0,1 a 8,3 | 9,0 a 17,1 | 18,1 a 26,4 |
| 2000 GeV | −4,5 a 3,8 | 9,0 a 17,3 | 22,5 a 30,8 | 36,1 a 44,4 |

El W de las cuerdas de la lista va de 2 a 18 (numérico), así que el blanco natural es 5 o 6. Esto corrige mi tabla del paso 1, que suponía todos los (6) casados en M_R y era demasiado favorable a tener muchos. Los vacíos 26 y 34 de D18, con 6 y 5 protegidos, no bastan: el resto de sus (6) y sus (2, 1, 2) también bajan por orden alto.

**Protón** (numérico, solo selección; dos vacíos). D18 tiene 7 (6) escalares. Uno de la clase t toca QQ y también QL de las familias ligeras a primer orden. No hay regla que lo prohíba, igual que en D17. Ese escalar debe ser muy pesado.

**El giro de orden seis, a mano** (heurístico). ¿Traería menos sobrantes?

1. El número de dieces lo fijan los vectores ocultos de la cuerda de partida. Tener menos puertas no lo reduce por sí mismo.
2. Lo que sí importa es la orientación. Una cuerda con todos los dieces de tipo A no tendría ni (2, 1, 2) sobrantes ni (6) escalares: se irían a la vez el problema de las fuerzas y el del protón.
3. En el giro actual cada clase mezcla las dos orientaciones, porque la división actúa sobre los vectores ocultos con signos distintos. Con una sola puerta que cerrar en vez de tres, la división tiene más libertad para actuar igual sobre todos.
4. Harían falta entonces 5 o 6 dieces, todos de tipo A. Eso daría también 5 o 6 Higgs, y habría que hacer pesados a los demás. *No sé si existe.* Es una idea por comprobar.

## 3. Elegido y reproducido

| Elegido | Reproducido |
|---|---|
| la cuerda D18, entre 25 | tres familias, un up pesado por Higgs |
| una carga, con una regla fijada antes | solo nuestras fuerzas y Sp(8); qué (6) quedan ligeros |
| el campo que rompe, y M_R con la hipercarga | el orden de cada masa |
| ninguna masa | – |

No reproducido: que las fuerzas se junten; en el vacío de la regla, que todos los tripletes sean pesados.

## 4. Límites

- El tamaño de v usa un coeficiente prestado de cuerdas supersimétricas. Con ε entre 0,06 y 0,5 solo un vacío entra en el margen, el 18 en el extremo 0,06, y tiene tripletes excluidos.
- Todos los escalares tienen el mismo tamaño y los coeficientes valen uno.
- Los vacíos distintos del de la regla son información, no una elección por el resultado.
- No he calculado la masa del neutrino derecho en D18, ni la masa a un lazo de los escalares, ni si el potencial prefiere estos vacíos.
- El peso de los tripletes por debajo de unos 1000 GeV lo tomo como excluido por los aceleradores, sin citar un límite preciso; en las fuerzas les pongo 1000 GeV como mínimo.

## 5. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17672 | Condition written before the gate: allowed weak minus SU(4) coefficient of the spares at v, by number of light sextets, for the forces to meet within 1 | numerical |
| R17683 | In D17 fermion (6) and scalar (2,2), and fermion (2,1,2) and scalar (6), come from the same hidden vectors: a Higgs always brings a sextet fermion | numerical |
| R17684 | Gate on the 25 stored contents with SU(4) x SU(2) x SU(2): five within 1, five beyond it on the colour side, fifteen short | numerical |
| R17685 | D18: 13 sextets and 7 (2,1,2), hidden SU(8) x SU(2) x SU(2), three families, one heavy up per Higgs | numerical |
| R17686 | 51 vacua of D18 kept by a charge, D = 0, with 4 to 9 sextets protected and every other charged field massive at some order | numerical |
| R17687 | With no mass chosen the forces of D18 miss on the colour side in every class of vacuum computed; the vacuum of the rule by -9.8 | numerical |
| R17688 | At lowest order one breaker marries at most three sextets, one per family; the others need two breakers | symbolic |
| R17689 | Corrected window: with the rule of three the forces ask for five or six light sextets for the W that these strings have | numerical |
| R17690 | A string whose tens all have the fermion sextet orientation would have neither spare (2,1,2) nor scalar sextets | heuristic |

R17691 a R17699 quedan libres.

## 6. Siguiente paso exacto

Buscar *por construcción* una división que actúe igual sobre todos los vectores ocultos que dan un diez, con 5 o 6 dieces. Primero a mano, en esta red: escribir el signo de la división sobre esos vectores en las clases t, w, wt y wtt, y ver si la regla de profundidad permite que todos coincidan. Si no lo permite, la misma pregunta con el giro de orden seis, que solo tiene una puerta.

**Mapa**

| Modelo | Estado |
|---|---|
| D18 | abierto: sus fuerzas se pasan de color y le sobran tripletes ligeros |
| D17 | abierto: no llega por 3,4; tres parejas (d, L) sin masa en su vacío protegido |
| Cinco contenidos en el centro de la compuerta | candidato, sin vacío calculado |
| Giro de orden seis, una sola puerta | en reserva, con una pregunta concreta |
| D16 | apartado |

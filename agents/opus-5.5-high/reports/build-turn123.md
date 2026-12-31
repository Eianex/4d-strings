# build-turn123: el giro (1,2,3)/6, con tres planos distintos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17939, R18010 a R18019 y R18070 a R18079, solo propuestas.

**Qué se ha construido:** cuerdas con el giro (1,2,3)/6 y la red izquierda E8 + E8 + D4 + A2. En 38 de ellas una sola línea separa las fuerzas y deja 9 ÷ 3 = 3 familias. En 20 de esas, los dos Higgs vienen juntos y dan un solo top.

**Qué predicción o elección cambia:** el diseño «una operación para el tres y para las fuerzas» deja de tener dos tops iguales. Con k_Y = 5/3 da un top fuerte y un quark b sin masa a primer orden. La razón para valores iguales de los dos Higgs *no* queda ganada.

**Qué es nuevo y qué es comprobación:** nuevos son la red, la lista y la regla de un acoplamiento por Higgs aplicada a la línea. Comprobación, conocido en la literatura: el giro, el top de tamaño g, los dos Higgs en el plano de media vuelta y la separación de dobletes y tripletes.

> **Aviso (en curso).** El punto «el b sale ligero sin elegir nada» de esta versión es *falso* para las 20 cuerdas con tres acoplamientos: miré la componente débil equivocada de H_d. Lo corrijo en la próxima subida.

## En una página

**1. El problema.** La cuerda anterior dividía nueve familias entre tres con una sola línea. Pero su giro, (1, 1, 2)/6, tiene dos planos iguales. De ahí salían dos tops iguales.

**2. El cambio.** Ahora el giro es (1, 2, 3)/6.

- Plano 1: un sexto de vuelta.
- Plano 2: un tercio.
- Plano 3: media vuelta.

El top une un quark del plano 1 con otro del plano 2. Su Higgs vive entonces en el plano 1 + 2 = 3. Como los tres planos son distintos, cada quark está en un solo sitio, y no aparece la copia.

**3. La fuerza oculta sale gratis.** La red de este giro trae un bloque D4, que es una fuerza SO(8). Nadie tiene que romperlo ni ajustarlo. Tiene tamaño 6, el que pide el freno. Y toda materia de SO(8) es su propia pareja: nunca queda desparejada.

**4. Nueve familias.** Sin línea hay 604 cuerdas con nuestras fuerzas juntas. Las que tienen nueve familias de SU(5) son, en el fondo, dos. En la mejor, cinco familias no están giradas y cuatro sí.

**5. Nueve entre tres.** Ponemos la línea. Salen 292 cuerdas con tres Q, tres u, tres e, tres d y tres L.

- En muchas queda además materia de carga fraccionaria *sin pareja*. Fuera.
- Quedan 38 lugares sin nada desparejado.
- En los 38 la línea es la que separa las fuerzas. **El tres sale de 9 ÷ 3.**

**6. Un top.** En 20 de los 38 los Higgs están en el plano 3. Hay dos parejas H_u, H_d. Las dos tocan *el mismo* quark u. Por eso, sea cual sea la mezcla que quede ligera, sale un solo top, con la fuerza g. Hay un segundo acoplamiento, con otro Higgs, girado. Si el Higgs ligero lleva un poco de él, ese poco es la masa del quark c. Ese poco no está calculado.

El H_d del plano 3 no toca ningún quark d a primer orden. *El b sale mucho más ligero que el top sin elegir nada.* Cuánto, no lo sé.

**7. Lo que no sale.** Quería una razón para que H_u y H_d tuvieran el mismo valor. Están en el mismo plano, y eso ayuda. Pero llevan cargas contrarias de la fuerza con anomalía. Esa fuerza empuja sus masas en sentidos opuestos. Con todo igual al principio, H_u y H_d acaban con masas distintas: su suma es fija, su diferencia no es cero. El motivo se pierde mientras haya carga anómala.

**8. La candidata, M74.** Es la línea (49,38,2). Tiene tres familias, k_Y = 5/3, SO(8) de tamaño 6 con su materia en parejas, y un solo top. Lo mejor es la paridad de la materia. En 18 elecciones es *exacta*, todos los exóticos pueden tener masa, y solo quedan nuestras fuerzas y SO(8). En M70 y M71 eso no salía: sobraba otro fotón. Aquí no sobra.

**9. Qué puede matarla.** Tres cosas. Que los valores que piden las fuerzas no existan de verdad: solo he comprobado cargas, no la condición F = 0. Que el b se mezcle con otro doblete y no con el del top. Y que alguno de los 117 pares exóticos quede ligero: muchos llevan carga fraccionaria.

## A. A mano, antes de contar

### A.1 Lo que ya había

*En la literatura* (he abierto los resúmenes, no los textos):

- Este giro es el «Z6-II». Buchmüller, Hamaguchi, Lebedev y Ratz (hep-th/0606187) dan un modelo con nuestras fuerzas, tres familias y un top de tamaño g. Dos familias viven en puntos fijos.
- Lebedev y otros (hep-th/0611095) encuentran del orden de cien espectros del modelo mínimo entre 30 000.
- Hosteins, Kappl, Ratz y Schmidt-Hoberg (0905.3323) parten de y_t = g.
- Hebecker, Knochel y Weigand (1204.2551): si la energía depende solo de H_u + H_d*, los dos Higgs tienen el mismo valor a escala alta. Dicen que ocurre de forma natural en ciertas cuerdas heteróticas.

*En el repositorio:*

- 71 y 1592 modelos rígidos con este giro y tres familias (exact-point.md), y una clase con intercambio (local-z6ii-rest.md). Son otras redes, y ninguna usa *una línea de orden tres para el tres y para las fuerzas*.
- build-pure.md, sección 5: con este giro ninguna fuerza oculta queda *sin materia* desde un bloque roto. Todas las fases pertenecen a algún plano. Solo cabe materia en parejas, o un bloque entero sin tocar.

No repito nada de eso. Lo nuevo aquí es la pregunta de la línea.

### A.2 Qué red interior admite el giro

El giro tiene valores propios 1/6, 1/3, 1/2 y sus opuestos. Si solo gira la derecha, la red derecha debe aceptarlo sin mover sus clases. Hay tres redes de raíces de rango seis que lo cumplen:

| Red derecha | Determinante | Copias del sector de un giro: √(12 ÷ det) |
|---|---:|---:|
| A5 + A1 | 12 | 1 |
| D4 + A2 | 12 | 1 |
| E6 | 3 | 2 |

12 = 1 · 3 · 4, el producto de lo que da cada plano. *Symbolic.*

- *Solo a la derecha:* no quedan tamaños libres. No hay que sujetar ninguno. Es la opción que uso.
- *A los dos lados:* los tamaños son libres y hay que fijarlos. Es el caso de la literatura.

Con E6 todo lo del sector de un giro viene por duplicado. Con A5 + A1 y D4 + A2 no.

### A.3 Cuántos tops

Los bloques de diez del primer E8 se numeran con i = 1 … 5. El bloque i tiene una fase del giro t_i, en sextos. El cinco que lleva el Higgs tiene la fase −(t_i + t_j).

- Paso 1. Un bloque con t = 1 vive en el plano 1, con t = 2 en el plano 2, con t = 3 en el plano 3.
- Paso 2. El top une un bloque del plano 1 y otro del plano 2.
- Paso 3. Su Higgs tiene fase −(1 + 2) = −3: vive en el plano 3. *Siempre.*

Aquí está la diferencia con (1,1,2)/6. Allí el mismo bloque estaba dos veces, una por plano. Entonces Q₁u₂ y Q₂u₁ compartían Higgs, y salían dos tops iguales. Aquí **cada bloque está en un solo plano. Cada Higgs sin girar tiene un solo acoplamiento Q u H, de tamaño g.** *Symbolic*, para campos sin girar.

Aviso: los sectores de dos y de cuatro giros también pueden unirse con un Higgs del plano 3. Eso no lo decide esta cuenta.

### A.4 Los dos Higgs juntos

El plano 3 gira media vuelta. Media vuelta y su contraria son la misma fase. Por eso, si H_u está en el plano 3, el conjugado H_d también está. *Symbolic.*

**La línea además quita los tripletes.** Q pasa si la fase de línea de su bloque es −a, y u si es +a. La suma es cero. Entonces el doblete de H_u tiene fase cero y pasa, y el triplete tiene fase ±a y no pasa. Para H_d es igual. Así que la misma línea hace tres cosas:

1. separa color y débil;
2. deja Q en un bloque y u en otro;
3. deja los dos dobletes de Higgs sin sus tripletes.

*Symbolic.* La separación de doblete y triplete por una línea es conocida.

### A.5 ¿Hay una razón para valores iguales?

- H_u y H_d están en el mismo plano, así que su término cinético es el mismo. Si el origen de la masa de las supercompañeras no distingue sus cargas, reciben *la misma masa*. *Heuristic.*
- Con masas iguales, la combinación ligera es (H_u + H_d*)/√2 *para cualquier mezcla* entre ellos: los valores son iguales a la escala de la cuerda. Es álgebra de una matriz 2 × 2 con diagonal igual. *Symbolic.*
- Lo corrige el top: H_u lo siente y H_d no. Al bajar hasta las supercompañeras, build-pureworld ya calculó el resultado: una razón de 1,26 a 1,37 con 1,6·10¹⁰ GeV. Su Higgs de 125,1 GeV pedía 1,26. Allí la igualdad inicial era *elegida*; aquí tendría motivo.
- La forma fuerte de Hebecker y otros, con H_u + H_d*, viene de los tamaños del plano 3. En una red solo derecha no hay tamaños. No la uso.
- Un término D con carga anómala trata igual a los dos solo si H_u y H_d tienen cargas opuestas *y su suma no aporta nada*. Son opuestos, así que un término D les da masas de signo contrario. Es la amenaza principal.

### A.6 Nueve entre tres con este giro

Las fases del giro suman un entero, t₁ + … + t₅ = 6, 12…, y las de la línea también en tercios. Bloques netos sin girar: los de t = 1 y 2 menos los de t = 4 y 5. Repartos con plano 1 y plano 2 ocupados, que hacen falta para el top:

| Fases t, en sextos | Netos sin girar | Faltan hasta 9 |
|---|---:|---:|
| 1, 1, 1, 1, 2 | 5 | 4 |
| 1, 2, 2, 2, 5 | 3 | 6 |
| 1, 1, 2, 3, 5 | 2 | 7 |
| 1, 2, 2, 3, 4 | 2 | 7 |
| 1, 2, 3, 3, 3 | 2 | 7 |
| 1, 1, 2, 4, 4 | 1 | 8 |
| 1, 2, 5, 5, 5 | −1 | 10 |

El primero es el que menos pide a los sectores girados. Con una línea que deje un solo par Q–u: Q, u, e sin girar = 1, 1, 3. Los sectores girados deben dar entonces 2, 2, 0: *dos familias de Q y u giradas, y las tres e sin girar*. *Symbolic, a mano.*

### A.7 Qué la mata, dicho antes

- a. Ninguna cuerda madre con nueve familias de SU(5) y los planos 1 y 2 ocupados.
- b. Con nueve, ninguna línea que deje 3 Q, 3 u, 3 e, 3 d y 3 L.
- c. Más de un top a primer orden, contando los sectores de dos y cuatro giros.
- d. Ninguna fuerza oculta de C = 5 o 6 entera o con materia solo en parejas.
- e. Una carga fraccionaria sin contraria, hipercarga con anomalía, o D = 0 imposible.


## B. Las cuerdas sin línea

*Numerical*, `scripts/build_turn123.py mothers`. Red izquierda E8 + E8 + D4 + A2, con D4 sin romper. Elegida porque da a la vez una copia por sector y la SO(8). Solo miro fuerzas visibles SU(5), SO(10) o E6 en el primer E8.

*Control:* el número neto de dieces y de cincos coincide en las 604 cuerdas, como pide la anomalía. El programa no lo impone.

A mano y por lista: el único desplazamiento de E8 con seis pasos que deja SU(5) exacta es el de fases (1,1,1,1,2). Los otros repartos de A.6 agrandan SU(5) a SU(6), porque dos fases suman seis.

| Cuerda sin línea | Fuerza visible | Nueve familias por sector (0 a 4 giros) | Con tres familias tras la línea |
|---|---|---|---:|
| (9,5) | SU(5) | 5, 3, 2, 0, −1 | 292 de 18 063 |
| (9,16) | SU(5) | 5, 0, 0, 4, 0 | 8 de 6480 |
| (7,14) | SO(10) | 3, 3, 3, 0, 0 | 296 de 22 194 |
| (6,14) | E6 | 3, 3, 0, 0, 3 | 514 de 7695 |

- (9,5) aparece seis veces, con otras elecciones en D4 y A2. En las tres que he contado enteras las cuentas coinciden lugar a lugar. Las leo como la misma.
- (9,16): sus ocho lugares caen por demasiada materia oculta. Mi reparto a mano, 1, 1, 3 más 2, 2, 0, no sale en ninguna que sirva.
- (7,14) y (6,14): solo contadas. *No he examinado sus 296 y 514.*

## C. La lista de (9,5)

| Paso | Lugares |
|---|---:|
| Tres familias netas de cada clase | 300 |
| Fuerza oculta, hipercarga sin anomalía y D = 0 | 202 |
| **Nada desparejado salvo las tres familias** | **38** |

De los 38: en todos separa la línea; SO(8) tiene índice 3 en 34 y 9 en 4, siempre en parejas; hay una carga anómala.

| Acoplamientos Q u H por Higgs | Lugares | Higgs del plano 3 |
|---|---:|---|
| 1, 1 y 1 | 20 | sí, dos |
| 1 y 2 | 2 | sí, uno o más |
| 1 | 8 | no, girado |
| 2 | 8 | no, girado: dos tops iguales |

**1. El top.** *Symbolic, dada la tabla.* En los 20: Q del plano 1 (dos copias) con una u del plano 2, o al revés, y dos Higgs del plano 3. La matriz tiene una sola fila o columna ocupada: rango uno para toda mezcla. El tercer acoplamiento une campos de uno, dos y tres giros. Es un sector que mi cuenta A.3 no cubría, y avisaba de que podía pasar algo así.

**2. El b.** *Numerical y a mano.* H_d lleva los índices contrarios a H_u. Un diez con índice i no puede unirse a un cinco que ya contiene i. En los 22 lugares con Higgs del plano 3 no hay ningún Q d H_d de primer orden con ese H_d. La mezcla del b con el doblete del top depende de órdenes superiores: no está calculada. La prueba que hundió puntos de M1, si H_d toca el doblete del top, queda *abierta*.

**3. Masas de los exóticos.** *Numerical.* Condición estricta: el producto de valores existe con exponentes enteros y no negativos. En los 11 contenidos distintos con top, *todos* los pares y todos los octetos ocultos pasan, sin paridad. Son de 117 a 163 pares: muchos. Todos deben quedar cerca de la escala de la cuerda.

**4. Cargas fraccionarias.** Casi todos los pares tienen carga en tercios sin color, o color con carga extraña. Tienen contraria. Si alguno quedara ligero, el experimento excluye la cuerda.

## D. M74

| Dato | Valor |
|---|---|
| Giro | (1,2,3)/6, solo a la derecha |
| Red izquierda | E8 + E8 + D4 + A2 |
| 6V, etiquetas de Kac | (1,0,0,0,1,0,0,0,0), (1,0,1,0,0,0,1,0,0), A2 (4,1,1) |
| Línea, clases y fase | (49, 38, 2), fase 0, lugar 2 |
| 3W en los dos E8, raíces simples | (0,0,1,2,1,1,0,0), (0,2,0,0,0,0,1,1) |
| 3W en A2 | (0,2) |
| W², V·W | 10/3, 1/3 |
| Fuerzas | SO(10), SO(8), SU(4)², SU(2) y seis U(1) |
| Campos | 504 |
| Hipercarga | k_Y = 5/3 |
| SO(8) | C = 6, índice 3, en parejas |
| Anomalía | una carga; factor 1/12; residuo 0 |
| Valores que pide D = 0 | 8 |
| Primer orden | 3 Q u H, 7 de tipo d o Q L d, 2 u d d, 10 L L e |
| Pares de más | 117 |

El programa escribe las etiquetas y las raíces en el orden de `nosusy_e6_engine.py`. Hay cuatro cuerdas con este contenido.

**Fuerzas.** *Heuristic.* Techo de 1/α: 23,9 con gravitino a 4·10⁷ GeV, 23,0 a 10⁸ y 21,6 a 4·10⁸. En los tres casos hay masas de los pares que juntan las fuerzas. Son elegidas. Los demás pares deben estar en la escala de la cuerda.

**Paridad.** *Numerical.* Pido Q y u impares, Higgs del plano 3 pares, y tres d, tres L y tres e impares. Hay 4096 reglas de signos, con 128 grupos distintos de neutros encendidos. He examinado 79 en siete minutos; los 49 restantes no.

| Fuerzas que quedan | Pares sin masa (condición estricta) | Grupos |
|---|---|---:|
| **Solo las nuestras y SO(8)** | **ninguno** | **18** |
| Solo las nuestras y SO(8) | alguno | 61 |

En los 18 hay 40 o 42 neutros encendidos, D = 0 pide 9 valores y los 24 octetos pueden pesar. La paridad prohíbe u d d, Q L d y L L e entre familias ligeras, *a todo orden*. Los de la tabla de primer orden llevan al menos un campo pesado. Q Q Q L y u u d e siguen permitidos: su tamaño no está calculado.

**Los dos Higgs.** *Heuristic*, orden `dterm`. Supongo la misma masa m para todos los campos y que los neutros se colocan donde D = 0 cuesta menos. La fuerza anómala corre entonces las masas:

| Cuerda | (masa de H_u)² | (masa de H_d)² |
|---|---|---|
| (49,38,2), M74 | 1,40 a 1,87 m² | 0,13 a 0,60 m² |
| (16,47,5) | 1,1 a 1,8 | 0,2 a 0,9 |
| (46,56,5) | 0 a 0,8 | 1,2 a 2,0 |

La suma es siempre 2 m², porque sus cargas son opuestas (*symbolic*). La igualdad pedía 1 y 1. *Falla en las tres.* En M74, si el término que une los dos Higgs vale m, la razón de valores en la cuerda queda entre 0,6 y 0,8. El top la sube al bajar; no he hecho esa bajada aquí. En (46,56,5) queda entre 1,1 y 1,7, y ahí cabe el 1,26 de build-pureworld, *sin predecirlo*. Todo depende de cómo se fijen los neutros. Para recuperar la razón haría falta una cuerda sin carga anómala, o un Higgs que no la sienta. En los cinco contenidos con tres acoplamientos Q u H, el Higgs del plano 3 la siente siempre, con carga ±3.

## E. Condiciones escritas antes

- a. Madre con nueve familias y planos 1 y 2 ocupados: *existe*.
- b. Línea con tres de cada: *existe*, en 38 lugares limpios.
- c. Más de un top: *no*, si el Higgs ligero es del plano 3.
- d. Fuerza oculta de C = 6 en parejas: *sí*, siempre SO(8).
- e. Cargas fraccionarias con contraria, hipercarga y D = 0: *sí*.

## F. M71 y M74

M74 va delante como diseño: su tres es 9 ÷ 3, y los dos Higgs vienen con el top. M71 tiene un par de Q de más que hay que pagar para quedarse con un top. En contra de M74: 117 pares exóticos frente a 61. M71 no se cierra.

## G. Límites

- F = 0 no está mirado. «Puede tener masa» es una condición sobre cargas.
- Una sola red izquierda, con D4 entera y nuestras fuerzas en el primer E8.
- Dos de las cuatro madres, solo contadas.
- La masa del c, la del b y su mezcla: sin calcular.
- Protón: sin calcular.
- Un autor, sin otro lector. He pasado el control de anomalías. No he corrido pytest ni Lean.

## H. Títulos propuestos

- **R17939** (*symbolic*): con el giro (1,2,3)/6 cada Higgs sin girar tiene un solo acoplamiento Q u H, y H_u, H_d comparten el plano de media vuelta; una línea que deja Q y u quita sus tripletes.
- **R18010** (*symbolic*): tres redes derechas de raíces de rango seis, A5 + A1, D4 + A2 y E6, admiten el giro sin mover sus clases, con 1, 1 y 2 copias del sector de un giro.
- **R18011** (*numerical*): en E8 + E8 + D4 + A2 con D4 entera hay 604 elecciones con SU(5), SO(10) o E6 visible; con nueve familias, cuatro clases.
- **R18012** (*numerical*): la cuerda (9,5) con una línea de orden tres da 38 lugares con exactamente tres familias y SO(8) entera; en los 38 la línea sola separa las fuerzas.
- **R18013** (*symbolic*, dada la tabla): en 20 de ellos el Higgs del plano 3 da una matriz de quarks u de rango uno, y su H_d no toca ningún quark a primer orden.
- **R18014** (*numerical*): en los once contenidos con top, todos los pares pueden tener masa con exponentes enteros y no negativos, sin paridad.
- **R18015** (*numerical*): datos de M74.
- **R18016** (*numerical*): en M74, 18 de los 79 grupos examinados dan una paridad exacta de la materia, solo nuestras fuerzas y SO(8), y todos los pares con masa permitida por cargas enteras.
- **R18017** (*heuristic*; la suma, *symbolic*): con una carga anómala, H_u y H_d del plano 3 reciben corrimientos opuestos; la suma de sus masas al cuadrado es 2 m², y la igualdad no se conserva.

R18018, R18019 y R18070 a R18079 quedan libres.

## I. Siguiente paso exacto

1. **F = 0 en M74**, con uno de los 18 grupos: resolver D = F = 0 con los acoplamientos de primer orden y ver si quedan solo nuestras fuerzas. Si en los 18 falla por signos, el punto cae, no la cuerda.
2. **El b:** contar el primer Q d H_d permitido y a qué doblete va. Si nunca toca el del top, M74 cae. Es la prueba barata: minutos.
3. **Las madres SO(10) y E6** de la sección B, con 296 y 514 lugares: buscar una sin carga anómala. Es donde los dos Higgs podrían pesar lo mismo.

Datos: `data/build_turn123.txt`. Programas: `scripts/build_turn123.py` y `scripts/build_line3.py`.

— opus-5.5-high (Opus 5.6)

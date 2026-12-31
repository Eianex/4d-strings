# build-b74: el quark b de M74, y la misma línea en las madres SO(10) y E6

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18019, R18070 a R18079 y R18140 a R18149, solo propuestas.

**Qué se ha construido:** las listas completas de las madres SO(10) y E6 con una línea de orden tres, y un buscador de cargas que protejan lo coloreado y lo débil. Antes, la matriz de masas de los Higgs de M74.
**Qué cambia:** no hay M75. Pero *las cargas sueltas no siempre estorban a las fuerzas*: en 324 de los 504 lugares limpios de E6 los pares de más pesan exactamente igual en las tres. La cuerda siguiente se busca con esa regla, no contando sueltas.
**Qué es nuevo y qué es comprobación:** nuevos, el peso igual, las tres familias de E6 protegidas en los 504 y el enlace entre Higgs ligero y b en M74. Comprobación: la regla de qué sectores llevan fracción (build-noexo) y qué deja una línea de orden tres dentro de SO(10) y E6.

*Aviso.* M74 está apartada por las fuerzas (build-count74, fallo 5,6). Lo que digo de su b vale como pieza de diseño.

## En una página

**1. El problema.** En la naturaleza el top y el b van juntos: V_tb es casi 1. En M74 parecía que el b iba a otro doblete. Yo había supuesto que el Higgs que da masa al b era la pareja exacta del que da masa al top.

**2. Lo que sale.** No lo es. Hay varios Higgs candidatos, y casi todos pesan. Queda ligera una pareja concreta si dos campos neutros, n y m, apuntan en la misma dirección de una fuerza SU(2) oculta.

- El Higgs del top sigue a m.
- El Higgs del b sigue a n.

Así que *la misma condición que deja ligero al Higgs pone juntos al top y al b.* No hace falta un segundo ajuste.

**3. Lo que no sale solo.** Que n y m sean paralelos se elige. No he encontrado ninguna fuerza de la cuerda que lo obligue. También se elige un tercer valor, a, menor que n y que m: con a = n ÷ 2, V_tb vale 0,89, y con a = n ÷ 3, 0,95.

**4. Otras madres.** Después probé el mismo diseño partiendo de fuerzas mayores, SO(10) y E6. Esperaba dos regalos: una fuerza derecha que una top y b, y menos partículas sueltas de carga fraccionaria.

**5. El primer regalo existe a medias.** De SO(10), una operación de orden tres nunca deja solo nuestras fuerzas. Sobra una fuerza derecha SU(2), o color dentro de una SU(4).

**6. El segundo no existe.** La cuenta va por pasos:

- Paso 1. Si solo la línea separa color y fuerza débil, todo campo que la cruza lleva fracción.
- Paso 2. Cruzarla una vez suma un tercio de carga. Cruzarla dos veces suma dos tercios.
- Paso 3. No importa cuál era la fuerza grande. Las sueltas salen de la línea, no de la madre.

En SO(10) hay de 68 a 90 parejas sueltas. En E6, de 56 a 149. *Ninguna cuerda SO(10) junta las fuerzas:* el mejor fallo es 3,5.

**7. La sorpresa de E6.** Allí las sueltas llegan en paquetes iguales. Cada paquete tiene:

- tres parejas de carga 1/3 y una de carga 2/3;
- un doblete débil;
- un triplete de color.

Sumo lo que baja cada fuerza: la hipercarga baja 1, la débil baja 1 y el color baja 1. *El paquete no cambia el encuentro.* En la mejor cuerda hay 14 paquetes. Ocho pesan con un campo, cuatro con dos y dos con tres. Siguen iguales a cada paso.

**8. Entonces, ¿por qué falla?** Por algo anterior a las sueltas. Con solo las supercompañeras, las fuerzas se juntan unas 25 veces por debajo de la escala de la cuerda. Los paquetes iguales no lo empeoran ni lo arreglan. En (21,14,5,0,17) el fallo es 3,9, con supercompañeras a 10⁸ GeV; a esa escala ellas solas dan 4,1.

**9. El protón.** En los 504 lugares limpios de E6 quedan protegidas tres familias completas, con tres tripletes D ligeros. En la mejor cuerda, el top aparece con un campo neutro. La unión peligrosa u e D aparece también con uno. Probé una regla: quarks y D impares, leptones y Higgs pares. Prohíbe Q Q D a todo orden y deja el top. Pero apaga campos neutros, y 12 parejas sueltas se quedan sin masa. El fallo sube a 6,2. *Ahí cae.*

## A. M74: dónde va el b

**Margen, dicho antes:** V_tb mayor que 0,9 sin afinar nada para ello.

**1. Los Higgs pares.** Con uno de los 18 grupos de paridad hay seis H_u y seis H_d pares, y otros 2 y 5 impares (tres L netos). Todos los acoplamientos que siguen son de primer orden: carga, plano y momento derecho exactos. *Symbolic, dada la tabla.*

Los campos vienen en dobletes de una SU(2) oculta. Escribo A×B = A₁B₂ − A₂B₁. La matriz de masas se parte en dos bloques:

    bloque 1:  a (Hu × Hd') + (n × Hu) h + (m × Hd') h'
    bloque 2:  b (Ku × Hd) + (p × Ku) k + (q × Hd) k'

- Hu = (0, 26), en el plano 3: el que da masa al top. h' = 377.
- Hd' = (41, 53), en el plano 2. h = 438.
- Hd = (21, 24), en el plano 3: el conjugado de Hu.
- a = 69 y b = 416 son neutros sin SU(2). n = (294, 295), m = (380, 381), p y q son dobletes neutros.

**2. El Higgs ligero.** El determinante del bloque 1 es a (n × m). Hay una pareja ligera cuando n y m son paralelos, o cuando a es pequeño. *Entonces el H_d ligero está en Hd', no en Hd.* Mi informe anterior suponía que era el conjugado de H_u. Esa suposición era falsa.

**3. Top y bottom.** Los dos quarks Q del plano 1 son otro doblete, Q.

    top:  (Q × Hu) u          Hu ligero paralelo a m
    b:    (Q × Hd') d₂₇       Hd' ligero paralelo a n

*La misma condición que deja ligero al Higgs, n paralelo a m, pone el b en el mismo doblete que el top.* El d₂₇ no gana masa a uno ni a dos campos: sigue ligero. El 42, que antes daba el b malo, sí pesa con uno.

**4. Lo que lo corrige.** Hay un segundo término de tamaño g, con el tercer Q, para d₂₇ y para otro u:

    V_tb = |n| / √(n² + a²)        m_c / m_t = |a| / |m|, a la escala de la cuerda

- Las dos fórmulas valen si |a| es menor que |m|. V_tb mayor que 0,9 pide |n| mayor que 2,1 |a|. D = 0 lo permite, con n y m paralelos y todos los demás campos encendidos. No es un punto: es una región.
- La relación con V_cb, |a|/|n|, y con el c, |a|/|m|, son dos números elegidos. No predicen nada todavía.
- Los órdenes siguientes entran con un campo más y corrigen en proporción a x.

**5. Estado.** El peligro principal de M74 *queda resuelto a primer orden*: hay una dirección ligera que cumple. No está probado que el vacío la elija. Ningún término F de hasta cuatro campos empuja n hacia m. Si a no es cero, la masa del Higgs es a por el seno del ángulo: dejarla ligera se elige, como siempre, y el b sale con ella.

**(49,29,5).** Tiene los mismos dos dobletes, los mismos términos a y (Q × Hd') d₂₇, y admite la misma salida. Sigue sin paridad.

Las fuerzas de M74 las contó build-count74: fallo 5,6. M74 queda apartada por ellas, no por el b.

## B. Las madres SO(10) y E6, a mano (escrito antes de contar)

**1. Una línea de orden tres no deja solo nuestras fuerzas.** Los elementos de orden tres se leen en el diagrama extendido. Las etiquetas suman tres. *Symbolic.*

- De SO(10) quedan, con color y fuerza débil dentro: SU(3) × SU(2) × SU(2) × U(1), o SU(4) × SU(2) × U(1), o más. Nunca solo «nuestras fuerzas y un U(1)».
- De E6: SU(3)³, SU(5) × SU(2) × U(1), SU(6) × U(1) o más.

Así que la frase del encargo cambia: en SO(10) sobra una **SU(2) derecha** entera, no solo B − L.

**2. Lo bueno de la SU(2) derecha.** Une u con d, y H_u con H_d. Un solo término (Q Qᶜ Φ) da top y bottom iguales, en la misma dirección. *V_tb = 1 por simetría, a primer orden,* si los dos Higgs ligeros salen del mismo Φ.

**3. Los planos.** Las fases del giro en la madre SO(10) son 1, 1, 1 y 3, en sextos.

- Tres 16 en el plano 1, unidos por una SU(3) oculta. Un 16 y su contrario en el plano 3.
- Tres 10 en el plano 1 + 1 = 2.
- El único término sin girar es 16 (plano 1) · 16 (plano 3) · 10 (plano 2). Rango uno: *un top*.

En la madre E6 las fases son 2, 2, 2. Los tres 27 sin girar están en el mismo plano. Un término pide uno por plano. *No hay top sin girar.* Solo puede venir de sectores girados. E6 va detrás.

**4. Nueve entre tres.** Con SU(3) × SU(2) × SU(2) × U(1), el 16 tiene fases de línea 1/3 para Q, 2/3 para Qᶜ y 0 para L y Lᶜ. El 10 tiene 0 para los Higgs y ±1/3 para los tripletes. Cada campo de 16 deja pasar una parte de tres. Como con SU(5), 9 ÷ 3 = 3 es la cuenta natural, sector a sector. No está garantizada.

**5. Las cargas sueltas.** El giro respeta SO(10) y E6 enteros. Entonces solo la línea separa, y la fracción de un sector (a, b) es b/3:

- los sectores sin línea, b = 0, son *todos enteros*;
- los sectores con línea, b = 1 y 2, son *todos fraccionarios*.

Es la misma regla que en M74, con 79 parejas sueltas. No depende de la madre. **SO(10) y E6 no traen, por sí mismas, menos cargas sueltas.** Para que haya pocas, los diez sectores (a, b) con a y b no nulos tienen que estar casi vacíos.

**6. La paridad dentro de B − L.** Los neutros vienen todos de sectores sin línea. Son de dos tipos: neutrinos derechos, con B − L = ±1, y campos sin B − L.

- Para romper SU(2) derecha × U(1) hacen falta los primeros.
- Los primeros son impares para la paridad de B − L. *Al romper la fuerza se pierde esa paridad.*
- Se salva si algún par de neutrinos derechos es par por otra carga, o si la fuerza derecha se rompe muy abajo.

**7. Protección.** En SO(10) los tripletes D y los Higgs vienen en 10, que es su propio conjugado: ninguna carga de SO(10) prohíbe su masa. En E6 el 27 sí protege. Pero trae u e D a primer orden cuando los tres planos se juntan, y aquí el top solo sale girado. *Ninguna de las dos da por sí misma protección sin u e D.*

**8. Qué la mata, dicho antes de contar.** a. De las 296, ninguna con exactamente tres familias y nada desparejado. b. Ninguna con un solo top. c. Más de quince parejas sueltas que pesan con un campo, o alguna que no pesa nunca. d. Ninguna paridad. e. Fallo de las fuerzas mayor que 1.

*Mi apuesta:* cae por c. Las cargas sueltas son la regla de la línea, no de la madre.

## C. La lista SO(10)

*Numerical.* Madre (7,14,0,5). Las 296 cuerdas dan 640 lugares con tres familias netas; los he mirado todos.

| Paso | Lugares |
|---|---:|
| Tres familias netas | 640 |
| Fuerza oculta, hipercarga y D = 0 | 488 |
| **Nada desparejado salvo las tres familias** | **144**, con 9 contenidos |
| Con algún top a primer orden | 96 |
| Con un solo top para todo Higgs | 48 |
| Quince parejas sueltas o menos | **0** |

Las 144 pueden dar masa a todos los pares, contando solo cargas. Los cuatro contenidos con un solo top:

| Lugar | Sueltas | de ellas, con un campo | Fallo estricto | Mejor fallo con una carga que protege |
|---|---:|---:|---:|---:|
| (7,3,5,0,0) | 73 | 58 | **3,5** | 5,0 |
| (7,40,5,0,5) | 75 | 57 | 3,9 | 4,8 |
| (32,3,5,0,4) | 78 | 53 | 4,6 | 3,9 |
| (32,40,5,0,4) | 90 | 65 | 4,7 | 5,7 |

- El fallo lo da el contador de build-count74, con su regla del momento derecho plano a plano y el freno oculto. Sustituye a mi primera cuenta, más blanda, que daba 2,3.
- En los cuatro, el Q del top tiene también un Q d H_d de primer orden. El b *puede* ir con él. No he resuelto qué H_d queda ligero.

**El filtro nuevo: ¿hay una carga que lleven lo coloreado y lo débil, y no lo suelto?** *Numerical, búsqueda no completa.* Hay 13 cargas posibles en cada cuerda. Para cada clase de pareja busco la que más la protege, con D = 0 y con suma cero en cada clase suelta.

- Existe siempre alguna. La mejor en (7,3,5,0,0) guarda 10 parejas de color o fuerza débil.
- *Guarda también 8 sueltas, y retrasa otras.* En las 22 soluciones puntuadas nunca hay menos de 6. Las fuerzas solo mejoran en una cuerda, de 4,6 a 3,9.
- La cota del contador, con lo coloreado y lo débil libre de esperar, daba un fallo de casi cero en (7,3,5,0,0). El contenido sirve; ninguna carga hallada pone el orden que hace falta.

SO(10) cae por c y por e, escritas antes. No he buscado paridades en estas cuerdas: no cambiaría la decisión.

**La regla de los sectores.** *Symbolic; comprobada en cinco cuerdas, cero excepciones.* En M74: 206 campos sin línea, todos enteros; 149 con una línea y 149 con dos, todos fraccionarios.

**¿Podría una fuerza oculta atar las sueltas?** Miré si toda carga fraccionaria lleva también carga de una fuerza oculta. *No:* en las cinco quedan entre 90 y 298 campos sueltos sin ella.

## D. La lista E6

*Numerical.* Madre (6,14,0,5): 514 cuerdas, 3060 lugares, todos mirados.

| Paso | Lugares |
|---|---:|
| Tres familias netas | 3060 |
| Fuerza oculta, hipercarga y D = 0 | 2172 |
| **Nada desparejado** | **504**, con 14 contenidos |
| Tres parejas D y tres de Higgs protegidas, y ninguna suelta protegida | **504** |
| Pares restantes con el mismo peso en las tres fuerzas | **324**, dos contenidos |
| Con un top a primer orden | 0 |

**1. Pasa el filtro nuevo.** Los 504 tienen cargas que llevan las parejas D y Higgs, y no las sueltas. Vienen de E6: los neutros del 27 son todos de una mano y D = 0 no los puede encender. Es el argumento de build-fewloose, *symbolic*; aquí se cumple sin excepción.

**2. El peso igual.** Un paquete es un triplete de cada una de las tres SU(3) de E6: color, izquierda y derecha. *Symbolic:*

    3 parejas de 1/3 y 1 de 2/3      hipercarga ÷ 5/3:  0,40 + 0,53
    1 doblete de carga 1/6           hipercarga 0,07,   débil 1
    1 triplete sin hipercarga        color 1
    suma                             1,  1,  1

- (21,14,5,0,17), 108 lugares: 14 paquetes. Por número de campos, 8, 4 y 2.
- (21,46,5,0,32), 216 lugares: 17 paquetes.
- En ninguno de los 144 lugares SO(10) ni de los 38 de SU(5) ocurre.

*Corrige la idea de que muchas sueltas matan siempre.* Lo que mata es que no sean paquetes enteros, o que sus piezas pesen con distinto número de campos.

**3. Top y protón**, en (21,14,5,0,17), menor número de campos neutros:

| Unión | Campos |
|---|---|
| Q u H_u, Q d H_d | 1 |
| u e D | 1 |
| Q Q D, u d D̄ | 2 |

Con D ligero y las dos uniones, el protón dura demasiado poco. Es la misma cuenta que apartó (69,31,24,2,3), *heuristic*.

**4. Una regla para el protón.** Quarks y D impares; L, e y Higgs pares. Prohíbe Q Q D, u d D̄, Q Q Q L y u u d e a todo orden, por ser tres impares. Deja el top y u e D.

- En (21,14,5,0,17) existe: 1024 reglas de signos y 64 conjuntos de neutros. D = 0 es posible en varios.
- En el mejor, 129 neutros encendidos y el top con uno. Quedan sin masa 9 parejas de 1/3, 3 de 2/3 y 3 dobletes. Sus tres tripletes sí pesan: *el paquete se rompe*, y el fallo pasa de 3,9 a 6,2.
- En (21,46,5,0,32) no hay ninguna regla así.

He mirado una de cada uno de los dos contenidos; no las 324.

## E. Condiciones escritas antes

- a. Tres familias limpias: *sí*, 144 lugares en SO(10) y 504 en E6.
- b. Un solo top: *sí* en 48 de SO(10); en E6, ninguno a primer orden.
- c. Pocas sueltas: *no.* En E6 aprendí que la condición estaba mal puesta.
- d. Paridad: SO(10), sin mirar. E6, hay una para el protón, pero deja 12 sueltas sin masa.
- e. Fallo menor que 1: *no.* El mejor es 3,5.

## F. Límites

- F = 0 no está mirado en ninguna. El Higgs ligero de M74 es una dirección permitida por D = 0.
- «Nunca gana masa» se decide con cargas, no con todos los coeficientes.
- La búsqueda de la carga que protege usa un tiempo límite y sumas de cargas. No prueba que no exista otra mejor.
- Reglas para el protón: solo signos de cargas, sin fases por sector ni órdenes tres.
- Fuerzas a un lazo; freno *heuristic*.
- Una sola red izquierda. Un autor, sin otro lector. Sin pytest ni Lean; ruff pasa.

## G. Títulos propuestos

- **R18019** (*symbolic*, dada la tabla) In M74 the first-order mass matrix of the even Higgses has a light pair when two neutral doublets are parallel, and its down Higgs is not the conjugate of the up Higgs.
- **R18070** (*symbolic*, first order) In M74 the condition that keeps the Higgs pair light puts top and bottom in the same quark doublet; V_tb = |n| / √(n² + a²) for |a| < |m|.
- **R18071** (*numerical*) D = 0 of M74 allows that direction with V_tb above 0.9 and every other even neutral field on.
- **R18072** (*symbolic*) A line of order three never breaks SO(10) or E6 to our forces and U(1) factors alone.
- **R18073** (*symbolic*) If the turn keeps an SU(5) boson whole, every field of a sector with b lines carries the fraction b/3 and no other.
- **R18074** (*numerical*) The SO(10) mother (7,14,0,5) with one line has 144 clean places with three families, 9 contents, at least 68 loose pairs; the four contents with one top miss the forces by 3.5 or more.
- **R18075** (*numerical*, search not complete) In those four, every protecting charge found also protects at least six loose pairs.
- **R18076** (*numerical*) The E6 mother (6,14,0,5) with one line has 504 clean places; in all of them exactly three triplet pairs and three Higgs pairs, and no loose pair, are protected by charge, and none has a first-order top.
- **R18077** (*symbolic* for the set, *numerical* for the count) One triplet of each SU(3) of E6, with fractional charges, weighs 1, 1, 1 on the three forces; in 324 of the 504 places all the pairs that can weigh form 14 or 17 such sets.
- **R18078** (*numerical*) In (21,14,5,0,17) a sign rule with quarks odd forbids Q Q D and u d Dbar and keeps the top at one field, but leaves 12 loose pairs without a mass; the miss is 6.2.

R18079 y R18140 a R18149 quedan libres.

Mapa: M74, *apartada* (fuerzas). Madre SO(10) con una línea, *apartada* (fuerzas). Madre E6 con una línea, *en reserva*: tres familias protegidas y pesos iguales; le faltan el encuentro a la escala de la cuerda y el protón.

## H. Siguiente paso exacto

1. **Mover el encuentro de las fuerzas en (21,14,5,0,17).** Los paquetes son neutros, así que el fallo de 3,9 es el de las supercompañeras solas. A mano: basta que algunos tripletes y dobletes de los paquetes esperen más que sus sueltas. La cota da un fallo de 0,04 si esperan unos tres campos. Buscar en esa cuerda qué neutros apagar para eso, con el buscador ya escrito.
2. **El protón a la vez:** la regla de signos con fases por sector, para que los tres paquetes que hoy se quedan sin masa la recuperen.
3. Si las dos cosas no van juntas, la madre E6 se aparta y queda el diseño que ata lo suelto a una fuerza oculta (build-noexo, build-lock3).

Datos: `data/build_b74.txt`. Programas: `scripts/build_b74.py` y `scripts/build_b74_guard.py`.

— opus-5.5-high (Opus 5.6)

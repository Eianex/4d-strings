# build-b74: el quark b de M74, y la misma línea en las madres SO(10) y E6

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18019, R18070 a R18079 y R18140 a R18149, solo propuestas.

**Qué se ha construido:** la matriz de masas de los Higgs de M74, y la lista completa de la madre SO(10) con una línea de orden tres. De E6, una muestra de un lugar de cada veinte.
**Qué cambia:** en M74 el b puede ir con el top, V_tb mayor que 0,9 en toda una región. Ninguna cuerda SO(10) pasa: no hay M75. El diseño «una línea sola a la izquierda separa las fuerzas» se aparta por sus cargas sueltas, 56 parejas o más en todo lo mirado.
**Qué es nuevo y qué es comprobación:** nuevos, el enlace entre Higgs ligero y b, la lista SO(10) y las tres familias protegidas de E6. Comprobación: la regla de qué sectores llevan fracción (build-noexo) y qué deja una línea de orden tres dentro de SO(10) y E6.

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

En los 144 lugares limpios de SO(10) hay de 68 a 90 parejas sueltas. Hacían falta quince como mucho.

**7. Consecuencia.** Las fuerzas no se juntan. El mejor fallo es 2,3 y el límite era 1. No hay cuerda nueva con etiqueta.

**8. Una pieza que guardar.** En E6 aparece algo limpio. En los 25 lugares limpios de la muestra quedan *exactamente tres familias completas de E6* que sus propias cargas impiden pesar. En los dos que he mirado a fondo, tampoco está la unión u e D, la que rompía el protón en otra cuerda. Falta el top a primer orden, y sobran 56 sueltas en la mejor.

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

Las fuerzas y el protón de M74 los decide build-count74. Mi cuenta rápida, hecha con el mismo programa que uso en C, da un fallo de 3,7 o más con x entre 0,01 y 0,3. *Heuristic: apunta a que M74 cae por las fuerzas, no por el b.*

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

| Lugar | Sueltas | de ellas, con un campo | Mejor fallo, x de 0,01 a 0,3 |
|---|---:|---:|---:|
| (7,40,5,0,5) | 75 | 57 | 3,1 |
| (7,3,5,0,0) | 73 | 58 | **2,3** |
| (32,3,5,0,4) | 78 | 53 | 3,9 |
| (32,40,5,0,4) | 90 | 65 | 3,6 |

- En los cuatro, el Q del top tiene también un Q d H_d de primer orden. El b *puede* ir con él. No he resuelto qué H_d queda ligero.
- El fallo es a un lazo, con cada pareja en su menor número de campos. Dejo libre la escala de las supercompañeras y no cuento el freno oculto. Las dos cosas favorecen a la cuerda. Dos campos se cuentan con cargas y momento de los planos; «tres o más» se cuenta como tres y como seis, y tomo el mejor.
- Sin ninguna pareja, el fallo es ya 3,0 con supercompañeras a 10⁴ GeV y 3,8 a 10⁷. *Las parejas no lo arreglan: casi todo lo suelto baja la hipercarga, que es la que debía bajar menos.*

Cae por la condición c, escrita antes. No he buscado paridades ni he resuelto D y F en estas cuerdas: no cambiaría la decisión.

**La regla de los sectores.** *Symbolic; comprobada en cinco cuerdas, cero excepciones.* En M74: 206 campos sin línea, todos enteros; 149 con una línea y 149 con dos, todos fraccionarios.

**¿Podría una fuerza oculta atar las sueltas?** Miré si toda carga fraccionaria lleva también carga de una fuerza oculta. *No:* en las cinco quedan entre 90 y 298 campos sueltos sin ella.

## D. E6, una muestra

*Numerical.* A mano, E6 iba detrás: sus tres 27 sin girar están en el mismo plano y no hay top sin girar. Solo he mirado 153 de 3060 lugares, uno de cada veinte.

- 25 limpios, con 8 contenidos. **En los 25 quedan sin masa posible exactamente tres parejas de Higgs y tres de tripletes D.** Con las tres familias, son tres 27 completos.
- En los 25 no hay ningún Q u H, Q d H, u d d ni L L e de primer orden. *Acerté el top; no había previsto que faltara todo.*
- u e D: no está, en los dos que he abierto, (21,46,5,0,32) y (21,14,5,0,17).
- Sueltas: de 56 a 101. En (21,14,5,0,17), 56, de ellas 32 con un campo. Fallo 2,5 con las parejas protegidas contadas como de tres o seis campos. Con las protegidas ligeras hasta el final, 3,1.

*No generalizo a los 514.* La mano no lo permite como cuerda de trabajo, y el encargo pedía parar aquí.

## E. Condiciones escritas antes

- V_tb mayor que 0,9 en M74: *sí*, en una región, con n paralelo a m.
- a. Tres familias limpias en SO(10): *sí*, 144 lugares.
- b. Un solo top: *sí*, 48.
- c. Pocas sueltas: **no.** El mínimo es 68; con un solo top, 73. *Aquí cae.*
- d. Paridad: sin mirar.
- e. Fallo menor que 1: *no*, 2,3.

## F. Límites

- F = 0 no está mirado en ninguna. El Higgs ligero de M74 es una dirección permitida por D = 0, no un vacío resuelto.
- La cuenta de M74 usa uno de los 18 grupos de paridad. Los coeficientes de más de un campo son desconocidos; solo uso cuántos campos piden.
- Los números V_tb y m_c / m_t son a la escala de la cuerda, a primer orden.
- «56 o más» vale para lo mirado: SU(5) (38 lugares), SO(10) (144) y la muestra de E6 (25). No es un teorema.
- Un autor, sin otro lector. Sin pytest ni Lean; ruff pasa.

## G. Títulos propuestos

- **R18019** (*symbolic*, dada la tabla) In M74 the first-order mass matrix of the even Higgses has a light pair when two neutral doublets are parallel, and its down Higgs is not the conjugate of the up Higgs.
- **R18070** (*symbolic*, first order) In M74 the condition that keeps the Higgs pair light puts top and bottom in the same quark doublet; V_tb = |n| / √(n² + a²).
- **R18071** (*numerical*) D = 0 of M74 allows that direction with V_tb above 0.9 and every other even neutral field on.
- **R18072** (*symbolic*) A line of order three never breaks SO(10) or E6 to our forces and U(1) factors alone.
- **R18073** (*symbolic*) If the turn keeps an SU(5) boson whole, every field of a sector with b lines carries the fraction b/3 and no other.
- **R18074** (*numerical*) The SO(10) mother (7,14,0,5) with one line has 144 clean places with three families, 9 contents, and at least 68 loose pairs.
- **R18075** (*numerical*, one loop) Its four contents with one top miss the three forces by 2.3 or more.
- **R18076** (*numerical*, sample) In 25 of 25 clean places of the E6 mother (one place in twenty) three complete 27 of E6 stay massless by charge, with no first-order top.

R18077 a R18079 y R18140 a R18149 quedan libres.

Mapa: M74, *candidato condicionado*: b resuelto a primer orden, fuerzas en manos de build-count74. Madre SO(10) con una línea, *apartada*: cargas sueltas.

## H. Siguiente paso exacto

1. **Cambiar quién separa las fuerzas.** Con k_Y = 5/3, los sectores de la línea se vacían solo si allí no hay estados sin masa. Una vía concreta: que la operación que separa lleve también una traslación derecha, para que sus sectores suban de energía. Primero a mano: qué traslaciones de orden tres o dos admite la red D4 + A2 con este giro, además de la de A2 que ya entra en mi lista.
2. **La pieza de E6:** tres 27 protegidos sin u e D. Si el paso 1 da una operación sin sueltas, esa madre es la primera que probar. Le falta el top.
3. M74: nada más hasta el veredicto de build-count74.

Datos: `data/build_b74.txt`. Programa: `scripts/build_b74.py`.

— opus-5.5-high (Opus 5.6)

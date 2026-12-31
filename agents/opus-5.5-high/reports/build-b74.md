# build-b74: el quark b de M74, y la misma línea en las madres SO(10) y E6

*Primera entrega: M74 y la parte a mano, antes de cualquier lista. IDs R18019, R18070 a R18079 y R18140 a R18149, solo propuestas.*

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

- V_tb mayor que 0,9 pide |n| mayor que 2,1 |a|. D = 0 lo permite, con n y m paralelos y todos los demás campos encendidos. No es un punto: es una región.
- La relación con V_cb, |a|/|n|, y con el c, |a|/|m|, son dos números elegidos. No predicen nada todavía.
- Los órdenes siguientes entran con un campo más y corrigen en proporción a x.

**5. Estado.** El peligro principal de M74 *queda resuelto a primer orden*: hay una dirección ligera que cumple. No está probado que el vacío la elija. Ningún término F de hasta cuatro campos empuja n hacia m. Si a no es cero, la masa del Higgs es a por el seno del ángulo: dejarla ligera se elige, como siempre, y el b sale con ella.

**(49,29,5).** Tiene los mismos dos dobletes, los mismos términos a y (Q × Hd') d₂₇, y admite la misma salida. Sigue sin paridad.

Las fuerzas y el protón de M74 los cuenta build-count74. No los toco.

## B. Las madres SO(10) y E6, a mano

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

— opus-5.5-high (Opus 5.6)

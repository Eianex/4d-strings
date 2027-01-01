# build-exact24: la cuerda N24 con masas exactas

**Qué se ha construido.** El origen de las 8 cuerdas de build-freeweak con la masa exacta a un lazo de todos sus escalares, y el grupo que cae primero, con búsqueda cerrada. `numerical`

**Qué cambia.** *Ninguna de las 8 sirve de base tal como la leíamos.* En todas cae primero un grupo que rompe alguna de nuestras fuerzas. N24 es de las que fallan por menos: 0.0027. Pero en la 8, la 5 y la 6 ese mismo grupo deja entera una SU(6) con tres familias y ninguna carga fraccionaria. La 8 pasa a ser la cuerda a trabajar, con otra lectura de nuestras fuerzas.

**Qué es nuevo y qué es comprobación.** Nuevo: las 8 tablas, los 8 veredictos y esa SU(6). Comprobación: invariancia modular y masas de la cuerda madre.

---

## Una página, por pasos

**1. La pregunta.** En el origen todos los campos están apagados, y algunos tienen masa² negativa: se encienden solos. Queremos que el primer grupo sea neutro para color, débil y carga. La regla rápida no podía decidirlo, porque su error era mayor que las diferencias. Ahora las masas son exactas a un lazo.

**2. N24 no pasa, por poco.** Números en g² M_s²:

| grupo de carga total cero | masa² media |
|---|---|
| con color y débil (seis campos) | **-0.0205** |
| el mejor sin color | -0.0196 |
| el mejor neutro para nuestras fuerzas | -0.0178 |

La diferencia, 0.0027, no se mueve más de 0.0003 al cambiar las mallas. El listón estaba en 0.002 antes de calcular.

**3. Qué deja.** Ese grupo rompe el color y la débil. En lo que queda no hay ninguna pareja SU(3) y SU(2) con tres familias. N24 sale como base en el origen.

**4. Las otras siete tampoco pasan.** La más justa es la 30, igual que N24. Las demás pierden por entre 0.003 y 0.019.

**5. La sorpresa: la cuerda 8.** Al encender su primer grupo, nuestro color se rompe. Pero siguen enteras dos SU(6) que llamábamos ocultas. Si leemos nuestras fuerzas dentro de una de ellas:

- salen tres familias exactas: Q, u, d, L y e, tres veces cada uno;
- la hipercarga es la de siempre, k_Y = 5/3, y cae entera dentro de esa SU(6);
- *no queda ninguna carga eléctrica fraccionaria:* ni en los 456 fermiones ni en los 676 escalares.

Lo que enciende la cuerda es neutro para esa SU(6). *La cuerda no rompía nuestras fuerzas: habíamos puesto el nombre en el sitio equivocado.* Lo mismo ocurre en la 5 y la 6.

**6. El precio.** Una SU(6) entera es demasiado: junta color y débil en una sola fuerza. Para llegar a nuestro mundo hay que romperla. Los únicos escalares sin masa que son neutros para nosotros y la rompen forman seises, y un seis la deja en SU(5). Falta un paso que rompa SU(5).

**7. Qué se elige y qué sale.** Se eligen la red, el giro, las cuatro dimensiones grandes y las seis compactas, y cuál de las dos SU(6) es la nuestra. También se escogieron estas 8 por tener tres familias en la *otra* lectura. Salen las tres familias de la SU(6), la hipercarga y las cargas enteras.

---

## Cálculo

### 1. El programa y sus controles `numerical`

La suma es la de build_exact73. Cambia la red izquierda: tres bloques E6, dos SU(3) y las 27 palabras que los unen.

- Z(τ), Z(τ+1) y Z(-1/τ) coinciden en todas las cifras impresas en las 8.
- La cuerda madre, t², da Z = 0. Sus masas salen -q/48π², con q la carga bajo el U(1) anómalo: -0.10133 para q = 48, -0.07599 para q = 36 y -0.02533 para q = 12. En un grupo de carga total cero esa parte se cancela.
- La columna «pole» no pasa de 5 en ninguna clase (el aviso de build-noswap era a partir de 10).
- Las dos listas que deciden cada cuerda se repitieron con malla 12 × 12 y corte 2.0. Ninguna diferencia cambia en más de 0.001.

**Error en N24.** Siete mallas (n = 6, 8 y 12; cortes 2.0, 2.3, 2.8 y 3.3; y otra malla en τ). Cada masa se mueve hasta 0.001, casi siempre todas a la vez. La diferencia que decide va de 0.0026 a 0.0029 con las masas de los dos grupos completas.

**La regla de recuento:** error cuadrático medio de 0.005 a 0.007 y máximo de 0.040, en un campo de carga eléctrica uno de las cuerdas 8, 5 y 6.

### 2. N24, todos los escalares `numerical`

612 escalares en 93 clases. Las masas más bajas de cada tipo:

| tipo | exacta | regla |
|---|---|---|
| débil (Higgs del top, cajón 0) | -0.0676 | -0.0661 |
| débil (cajón 4) | -0.0660 | -0.0591 |
| neutro | -0.0544 | -0.0464 |
| carga oculta | -0.0466 | -0.0422 |
| color | -0.0443 | -0.0436 |
| eléctrico | -0.0154 | -0.0084 |
| impar más bajo | **+0.0013** | +0.0007 |

Grupos, con programa entero cerrado (valor y cota iguales salvo donde se dice):

| grupo | por la regla | exacto |
|---|---|---|
| cualquiera | -0.0169, dos Higgs | **-0.0205**, con color y débil |
| sin color | -0.0169 | -0.0196 |
| con carga eléctrica sin color ni débil | -0.0147 | -0.0189 (cota -0.0197) |
| neutro para las tres | -0.0113 | -0.0178 |

- **Condición 1:** no se cumple.
- **Condición 2:** sin decidir según el listón fijado. El impar más bajo es positivo, de +0.0012 a +0.0015 en las mallas probadas, pero no llega a +0.002.

### 3. Las ocho `numerical`

| cuerda | el primero | el mejor neutro | diferencia | impar más bajo | ¿pasa? |
|---|---|---|---|---|---|
| N24 | -0.0205 (color y débil) | -0.0178 | 0.0027 | +0.0013 | no |
| 30 | -0.0205 (color y débil) | -0.0178 | 0.0027 | +0.0012 | no |
| 0 | -0.0214 (color y débil) | -0.0178 | 0.0035 | -0.0011 | no |
| 34 | -0.0273 (débil) | -0.0188 | 0.0084 | +0.0072 | no |
| 6 | -0.0287 (débil y eléctrico) | -0.0173 | 0.011 | +0.0064 | no |
| 8 | -0.0292 (todo) | -0.0152 | 0.014 | **+0.0376** | no, en esta lectura |
| 26 | -0.0315 (débil y eléctrico) | -0.0168 | 0.015 | **-0.0063** | no |
| 5 | -0.0334 (todo) | -0.0152 | 0.018 | -0.0013 | no |

La 26 falla también la segunda condición. En la 0 y la 5 el impar más bajo queda a menos de 0.002 de cero: sin decidir.

**La predicción.** Dije que N24 no pasaría: acierto. El motivo que di, que la ventaja del cargado crecería, *falló* en N24, la 30 y la 0, donde bajó de 0.006 a 0.003. Ganó otro grupo, no los dos Higgs. En la 8, la 5, la 6 y la 34 sí creció.

### 4. Qué queda después del primer grupo `numerical`

- **N24, 30, 0, 34 y 26:** ninguna pareja SU(3) y SU(2) de lo que queda tiene neto tres en (3,2). Ese número no depende de la hipercarga, así que ahí no hay otra Y′ que buscar.
- **8 y 5:** quedan SU(6) × SU(6) × SU(2)³.
- **6:** quedan SU(6) × SU(4) × SU(3) × SU(2).

El neto de (3,2) no cambia al encender el grupo; por eso basta contar en el origen.

**La SU(6), contada otra vez con un programa aparte.** El problema lineal de build_readafter encontró Y′. Después conté el espectro desde cero con esa Y′:

| cuerda | familias netas | k_Y | fermiones y escalares con carga entera | direcciones libres de Y′ |
|---|---|---|---|---|
| 8 | 3 exactas | 5/3 | 456 de 456 y 676 de 676 | 0 |
| 5 | 3 exactas | 5/3 | 464 de 464 y 692 de 692 | 0 |
| 6 | 3 exactas | 5/3 | 496 de 496 y 756 de 756 | 1 |

«Carga entera» quiere decir la regla normal: entera para lo que no lleva color, y en tercios ligada al color para los quarks. Y′ es ortogonal a los campos encendidos y a la traza anómala. En la 8 y la 5 las dos SU(6) valen por igual: una ve las familias con una mano y la otra con la contraria.

**Contenido bajo la SU(6) elegida, en la 8:** cinco multipletes de dimensión 15, tres de (6, doblete de una SU(2)) y uno de (20, doblete). Los quinces y los seises llevan las tres familias netas.

**Cómo romperla.** Los escalares sin masa tienen dimensión 1, 6 o 15 bajo SU(6). Ninguno es la adjunta, 35. Los que son neutros para nuestras fuerzas y la sienten son solo seises; en la 8, sus masas² en el origen son -0.053, -0.004, +0.023 y +0.025. Un seis deja SU(5). Por este camino no se llega a SU(3) × SU(2) × U(1).

### 5. La energía del origen toma tres valores `numerical`

| bosones menos fermiones sin masa | cuerdas | Z en τ = 0.23 + 1.07 i |
|---|---|---|
| -48 | N24, 30, 0, y la 73 de E8 × E8 × E6 | 75.271006 - 1000.999174 i |
| -44 | 8, 34, 5, 6 | 99.332826 - 989.107931 i |
| -32 | 26 | 77.328300 - 1001.152982 i |

N24 y la 73 tienen redes, fuerzas y espectros distintos, y la misma Z en todas las cifras impresas. Lo sé en un punto y sus imágenes, no como identidad. Que Z dependa solo de ese recuento es una *idea por comprobar*.

### 6. Aviso sobre build_readafter.py

El problema lineal de `Places` puede perder soluciones sin decirlo. En el origen de la 0 y la 34 no encuentra ninguna Y, y nuestra Y de siempre sí vale: la he comprobado en las 8, con tres familias y traza cero. Con otra elección de las raíces a, b y c, en la 34 encuentra dos. Usar la matriz completa como clave de lo visitado no lo arregla. No he hallado la causa. *Un «cero» de ese programa no prueba que no haya Y′; lo que encuentra sí vale.* Los descartes de arriba no lo usan.

## Límites

- Un lazo y en el origen. «Cae primero» se decide por la masa² media de grupos pequeños, con productos de tres; no he seguido la caída.
- El paso 6 del encargo, las direcciones D = F = 0 de N24, queda fuera por indicación del coordinador: es de build-vac24.
- Fuera de N24, todas las masas son de malla 6 × 12. Las que deciden se repitieron en otra; los impares, no.
- Que no haya otra Y′ distinta dentro de la SU(6), por ejemplo una que se rompa con un quince, no está probado, por el aviso del apartado 6.
- No he comprobado el top ni las masas en la lectura de SU(6).

## Títulos propuestos para el registro

- R18605 [`numerical`]: masas exactas a un lazo de los 612 escalares de N24; el primer grupo lleva color y débil, -0.0205, y el mejor neutro tiene -0.0178.
- R18606 [`numerical`]: ninguna de las 8 cuerdas de build-freeweak tiene un grupo neutro primero en la lectura original.
- R18607 [`numerical`]: tras el primer grupo de N24, 30, 0, 34 y 26 no queda ninguna pareja SU(3) y SU(2) con neto tres en (3,2).
- R18608 [`numerical`]: en la 8, la 5 y la 6 el primer grupo deja entera una SU(6) con tres familias netas, k_Y = 5/3 y ninguna carga fraccionaria.
- R18609 [`numerical`]: en esas tres, los escalares sin masa neutros para nuestras fuerzas que rompen la SU(6) son solo seises, que la dejan en SU(5).
- R18680 [`numerical`]: los escalares impares de la 8 son todos positivos, desde +0.0376; en la 26 el menor es -0.0063.
- R18681 [`numerical`]: N24 y la cuerda 73, de redes distintas, tienen la misma función de partición en los puntos calculados.
- R18682 [`numerical`]: en la cuerda madre de N24, las tres masas calculadas son -q/48π².

R18683 a R18689 quedan libres.

## Siguiente paso exacto

Tomar la 8 en su lectura de SU(6) y añadir una *segunda operación* que actúe sobre esa SU(6) y la deje en SU(3) × SU(2) × U(1)², sin tocar los campos encendidos. Lista cerrada: desplazamientos de orden dos y tres que conmutan con t. Se pide que sigan las tres familias y que los impares sigan positivos. Si ninguno vale, la 8 también sale.

Datos: [build_exact24.txt](../data/build_exact24.txt). Programa: [build_exact24.py](../scripts/build_exact24.py); `after` e `inside` necesitan `build_readafter.py`, de la rama build-nosusytop.

---

## A. Condiciones y predicción, escritas y subidas antes de integrar

N24 es la cuerda 24 de la red nueva, N(E6⁴) menos una SU(3) (build-freeweak). No es la 24 de las 115. Unidades: g² M_s². Todo a un lazo y en el origen.

**Pasa si se cumplen las dos:**

1. *Los neutros van primero.* Entre todos los grupos con carga total cero (D = 0) y sin producto de tres entre sus miembros, el de masa² media más baja es neutro para color, débil e hipercarga. El mejor grupo con al menos un quinto de su peso en campos que sienten alguna de las tres queda por encima en *más de 0.002*.
2. *Ningún escalar impar es negativo.* Todos tienen masa² mayor que +0.002. Entre -0.002 y +0.002, sin decidir.

0.002 es el sesgo máximo conocido de la malla en orden doce (build-exact73). Si se usa otra malla, el error se medirá de nuevo, pero la barra no baja de 0.002. La búsqueda de grupos será la cerrada (programa entero), con su cota.

**Control que puede tumbar el cálculo:** la cuerda madre, t², tiene que dar masa cero a los campos sin carga bajo un U(1) anómalo; y la suma sobre cajones tiene que ser invariante modular.

**Predicción, `heuristic`: N24 no pasa.** En las dos cuerdas con masas exactas, el campo cargado más bajo bajó respecto a la regla (en la 73, de -0.080 a -0.101; en 13:3, de -0.118 a -0.168), y en la 73 el neutro más bajo subió (de -0.046 a -0.034). Si aquí ocurre lo mismo, la ventaja del Higgs crece desde los 0.006 de la regla.

**Las otras siete,** por orden de la diferencia que daba la regla: 8 (0.002), 5 (0.004), 6, 0, 30 y 34 (0.006), 26 (0.016). Las mismas dos condiciones.

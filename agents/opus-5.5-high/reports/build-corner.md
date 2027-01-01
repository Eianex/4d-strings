# build-corner: la cuerda escrita en su mínimo exacto

**Qué se ha construido:** la cuerda 61 (y sus cinco gemelas) directamente en la esquina t = 4, con su red, su operación y todos sus estados sin masa.
**Qué cambia:** el color tiene salida. En el origen está encerrado en una SU(6). En la esquina aparecen los campos de la mano que faltaba, y con cuatro de ellos quedan SU(3) × SU(2) × hipercarga. La base pasa a ser la esquina de la 61; la 42 sigue encerrada.
**Nuevo y comprobación:** nuevo, los campos de la esquina, una fuerza SU(2) que solo existe allí y la dirección que abre SU(6). Comprobación: bosones menos fermiones da −8 contando estados, lo mismo que daba la energía.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18785 a R18794, solo propuestas. Un autor, sin lector. La parte A se subió antes de calcular y queda al final sin tocar. *Dos de sus afirmaciones eran falsas*; están en el apartado 7.

**Lo que falta, dicho antes que nada:** las masas a un lazo de los otros campos en la esquina. No las he calculado, y la regla de contar no sirve allí.

## Para el propietario, por pasos

**Paso 1. De dónde partimos.** La cuerda 61 tiene un campo neutro que se para solo en un punto: la esquina. Allí tiene tres familias, la SU(8) que confina y ningún taquión.

**Paso 2. El problema.** Su color vive dentro de una fuerza mayor, SU(6). Para abrirla hacen falta campos que tiren en sentidos opuestos y se equilibren. En el origen los tres que hay tiran *hacia el mismo lado*. Es la trampa que cerró la 70 y la N8.

**Paso 3. Lo que pasa en la esquina.** Al llegar allí, otros campos pierden su masa. Fuera de la esquina la tenían, y una masa siempre une una mano con la contraria. *Por eso los campos nuevos vienen en parejas de las dos manos.* En la 61 son dos 15 y dos 15-barra de SU(6): justo los que faltaban.

**Paso 4. La salida.** Se encienden cuatro de ellos, los cuatro del mismo tamaño:

| fuerza en la esquina | qué queda |
|---|---|
| SU(6) | **SU(3) de color** y una carga U(1) |
| SU(2) débil | SU(2) débil |
| SU(8) que confina | SU(8) |
| otra SU(2) oculta | sigue |

La hipercarga queda entera. De nuestro lado ya no sobra ninguna fuerza grande: *quedan las nuestras.*

**Paso 5. Una sorpresa.** En la esquina nace una fuerza SU(2) nueva. El campo que se ha parado es una de las tres piezas de un triplete suyo. Las otras dos piezas tienen la misma masa² positiva, +0,046.

**Paso 6. Qué es la operación allí.** Las dos redes, la izquierda y la derecha, contienen una SO(8). La operación hace lo mismo en las dos: girar entre sí las tres representaciones de dimensión ocho. Es la *trialidad*.

**Paso 7. Lo que falta.** Que la salida exista no quiere decir que la cuerda la tome. Eso lo decide la masa² de esos cuatro campos en la esquina, y no la tengo. Tampoco la del otro grupo neutro que caía en el origen.

**Paso 8. Qué decisión permite tomar.** Trabajar en la esquina de la 61, no en su origen. Y mirar el contenido de la esquina en las demás cuerdas con triángulo antes de apartarlas porque su color está encerrado.

## 1. Las condiciones

| condición (A0) | resultado en la 61 |
|---|---|
| 1. salida del color, con las dos manos | **sí**, a orden cúbico |
| 2. sin taquión ni impar negativo | sin taquión. Los 64 impares son los del origen; su masa en la esquina, sin calcular |
| 3. el primer grupo que cae es neutro | **sin decidir** |

## 2. La cuerda en la esquina

- **Derecha:** red de SO(8) × SU(3), giro (1, 7, 4)/12.
- **Izquierda:** rango 22. Raíces de la red: E8 + E8 + SU(3) + SO(8), con 240 + 240 + 6 + 24. `numerical`
- **La operación a la izquierda:** gira un plano un tercio. Ese plano está dentro de la SO(8) y no tiene raíces propias, así que el giro es la trialidad, que no se puede escribir como una suma. En las otras 20 direcciones suma V′ = V sin su parte en el plano. Niveles: V² = V′² + 2/9. `symbolic`
- **Fuerzas de la 61:** SU(6) × SU(8) × SU(2)² × **SU(2) de nivel 3** × U(1)⁵. El rango es 20. El nivel 3 sale de la norma de la raíz, 2/3. `numerical`

Estados sin masa nuevos en la 61, en 4D: `numerical`

| cajón | qué son | bajo la SU(2) nueva |
|---|---|---|
| 0, plano 3 | dos piezas, con el módulo forman un triplete | triplete |
| 0, planos 1 y 2 | dos en cada uno | dobletes |
| 6 | **15 y 15-barra** | un doblete de cada |
| 6 | (6, 2 débil) y (6-barra, 2 débil) | un doblete de cada |
| 6 | 28 sin SU(6), contando las dos manos | – |

**Controles:**

- el mismo programa en el origen repite los estados con momento en el plano que da el espectro conocido: 16 escalares y 16 fermiones del cajón 6, 20 fermiones del cajón 0. Los vectores y escalares del cajón 0 cuadran al sumar los dos osciladores del plano;
- bosones menos fermiones en la esquina: −48 en el origen, **−8** aquí. El informe anterior lo sacó de la energía, sin contar estados;
- las familias netas no cambian: todo lo que entra viene con las dos manos.

## 3. La salida del color

**En el origen, encerrado.** Hay seis casillas neutras de tipo 15, todas de la misma mano. El programa lineal da peso cero en todas. `numerical`

**En la esquina.** Hay ocho casillas más: cuatro de 15 y cuatro de 15-barra. Las escribo con dos índices, i = 1, 2 (las dos casillas neutras) y a = ± (la SU(2) nueva):

    15 :       (i = 1, +)  y  (i = 2, −)
    15-barra : (i = 1, −)  y  (i = 2, +)

Los cuatro con |φ| = x.

- **D = 0.** Las cuatro cargas suman cero. Ninguna diferencia es una raíz, así que tampoco hay D fuera de la diagonal. `numerical`
- **F = 0.** A orden cúbico, dos campos del cajón 6 solo se acoplan a uno del plano 3 del cajón 0. Con estas cargas, ese uno es el propio módulo. Su F es la suma de dos productos, el de i = 1 y el de i = 2. Se anulan escogiendo una fase. `symbolic`
- **Lo que queda de SU(6):** 6 raíces, las del color, y una U(1). Rango roto: 2. `numerical`

Se elige una fase y el tamaño x. Los productos de orden cuatro o más no están mirados.

**Las demás:**

Son las 17 cuerdas con un solo triángulo neutro que acaba en un mínimo. Solo por cargas: `numerical`

| cuerdas | color en | origen | esquina | pendiente del triángulo con H |
|---|---|---|---|---:|
| **48, 49, 61, 62, 71, 72** | SU(6) | encerrado | **abierto**: 2 × (15 + 15-barra) | no hay ninguno |
| 42, 65, 76, 86 | SU(6) | encerrado | encerrado: ningún 15 nuevo | −0,0110 |
| 43, 57, 67 | SU(4) | encerrado | encerrado | −0,0110 |
| 36, 45, 60 | SU(4) | ya abierto: un 4 y cuatro 4-barra | igual, nada nuevo | −0,0110 |
| 79 | SU(4) | ya abierto | abierto, y entran 4 y 4-barra | −0,0110 |

- «Abierto» quiere decir que hay cargas de suma cero que rompen la fuerza del color y dejan SU(3). Qué queda de la débil y de la derecha en las de SU(4) no lo he mirado. La solución con F = 0 solo está comprobada en la 61.
- En la 79, el 4 y el 4-barra nuevos no bastan solos. Con una sola casilla neutra de cada, la F del triplete no se anula. Hay que usar también los del origen.
- **Esto responde a build-rest35.** Lo que dice de las seis es cierto en el origen. En la esquina deja de serlo.

**El triángulo con el Higgs.** Build-rest35 propone una cuerda donde el triángulo H + (4, 2, 1) + (4-barra, 1, 2) tenga pendiente cero, para un Higgs ligero. He sacado la pendiente exacta en todas las clases de triángulos con carga débil de la tabla, 37 en total. *Da siempre lo mismo: −0,0110 g² M_s², y el camino acaba en un taquión.* No hay pendiente cero en ninguna. En las seis gemelas de la 61 ese triángulo no existe. `numerical`

## 4. Las masas a un lazo: no están

**Lo que sí se sabe** `numerical`: el triplete entero tiene +0,0462 g² M_s², por simetría y por la masa exacta del módulo.

**La regla de contar falla en la esquina.** Para el triángulo de la 61 da +0,0169, y la exacta es +0,0462. Error: 0,029. En la 36 da +0,0056 contra +0,0170. El grupo que caía en la 61 tenía −0,029 en el origen: el mismo tamaño que el error. *Con esa regla no se puede decir ni el signo*, así que no doy números.

**Qué haría falta.**

1. Para los campos 253, 337, 387, 367, 210, 231 y 214, de los cajones 2 y 4: son campos de torsión en el plano, a los dos lados. Su función de dos puntos en el toro vive en la cubierta triple, una superficie de género 3.
2. Para los 15 nuevos, del cajón 6: por la izquierda son exponenciales, con función de dos puntos conocida también cuando el plano gira. Por la derecha llevan una clase de SO(8) que la trialidad mueve. Esa pieza no la tengo.

La segunda es más corta y decide más: dice si la cuerda abre sola su SU(6).

## 5. ¿Cuántas cuerdas hay así? A mano

**La red izquierda.** Se toma una red par y autodual de rango 24 (Niemeier) y dos triángulos perpendiculares de raíces. Sus sumas forman un plano, que se quita. Sus diferencias forman otro, el que gira. `symbolic`

- dos triángulos dentro de la misma fuerza: 25 maneras;
- en dos fuerzas distintas: 27 maneras.

*Son 52 sitios, y como mucho el doble* si el signo relativo de los dos triángulos cuenta. La 61 es «los dos en la misma E8 de E8³». Luego se elige V′ en 20 direcciones. `heuristic`: recuento a mano, sin programa.

**Pero no es una lista nueva.** En toda cuerda de la esquina hay un vector de norma 2 con parte en los dos planos que giran: 4 a la izquierda y 2 a la derecha. Moviendo el módulo, ese vector se vuelve una raíz izquierda. Es decir, *toda cuerda de la esquina está unida a una del origen con triángulo*. `symbolic` Construir en la esquina es leer en otro punto las listas que ya tenemos.

**Qué pedir desde el principio:**

1. tres familias y candado, como siempre;
2. un triángulo neutro sin taquión;
3. en la esquina, cajón 6, un 15 o un 20 con norma izquierda 5/3 fuera del plano. Es la única norma en la que caben. `symbolic`

La tercera se mira en segundos por cuerda. Hay 76 cuerdas de las 115 con triángulo neutro sin taquión, y he mirado 17.

## 6. Límites

- Un lazo para la energía, nivel árbol para el espectro. El dilatón no está sujeto y la energía de la esquina es positiva, +0,0080 M_s⁴.
- La dirección que abre SU(6) está comprobada a orden cúbico. No sé si la cuerda la prefiere.
- Top, masas de quarks y solape de familias: sin mirar.
- **Impuesto:** cuatro dimensiones, el giro, las redes, V, y encender el triángulo y los cuatro campos. **Sale:** la posición de la esquina, la SU(2) nueva, las dos manos, y que del lado nuestro queden SU(3) × SU(2) × hipercarga. Ningún número medido se reproduce.
- **Se rompe de las 32:** la supersimetría en el espacio-tiempo.

## 7. Lo que falló de la parte A

- **A5, falsa.** Sí aparecen raíces nuevas: las de norma 2/3 fuera del plano. Olvidé las clases no triviales de E6. SU(6) y SU(8) no cambian, como decía.
- **A6, falsa.** Aposté a que no salía ningún 15 en ninguna de las siete. Sale en seis.
- **A3 y A4:** aciertan. El 15 está en R² = 5/3, cajón 6.

## 8. Títulos propuestos para el registro

- **R18785** `symbolic`: en la esquina t = 4 la operación es la trialidad de una SO(8) en los dos lados.
- **R18786** `symbolic`: los campos que pierden la masa en un punto especial de un módulo neutro vienen con las dos manos.
- **R18787** `numerical`: la 61 en la esquina tiene bosones menos fermiones −8, contado por estados.
- **R18788** `numerical`: en la esquina aparece una SU(2) de nivel 3, y el módulo es parte de su triplete.
- **R18789** `numerical`: la 48, 49, 61, 62, 71 y 72 ganan en la esquina dos 15 y dos 15-barra de la SU(6) del color.
- **R18790** `symbolic`: en la 61 cuatro campos iguales dan D = F = 0 a orden cúbico y rompen SU(6) a SU(3) × U(1), con la hipercarga entera.
- **R18791** `numerical`: de las 17 cuerdas con un solo triángulo neutro sano, siete siguen encerradas en la esquina (42, 65, 76, 86, 43, 57, 67), y todo triángulo con carga débil de la tabla tiene pendiente −0,0110.
- **R18792** `numerical`: la regla de contar yerra en 0,029 g² M_s² en la esquina de la 61.
- **R18793** `symbolic`: toda cuerda de la esquina está unida por el módulo a una del origen con triángulo.
- **R18794** `heuristic`: 52 sitios para la red izquierda, como mucho 104.

## 9. Siguiente paso exacto

La masa a un lazo de los dos 15 nuevos de la 61 en la esquina. Falta la función de dos puntos, en los sectores donde la operación mueve las clases de SO(8), de los campos del cajón 6 por la derecha. Control obligado: el mismo programa tiene que dar +0,0462 para las dos piezas nuevas del triplete. Mientras tanto, con lo que hay: pasar `way` a las otras 59 cuerdas con triángulo neutro sano, unos 15 segundos cada una.

**Líneas para el mapa:** «61 y gemelas en la esquina: *candidatas*, color abierto a nivel árbol; faltan las masas a un lazo»; «42, 65, 76, 86, 43, 57 y 67: *apartadas*, color encerrado también en la esquina»; «36, 45, 60 y 79: *en reserva*, color en SU(4) ya abierto por cargas»; «regla de contar en la esquina: *descartada*».

**Archivos:** `scripts/build_corner.py`, `data/build_corner.txt`. Referencias: ninguna abierta; las redes de Niemeier y la trialidad las cito de memoria.

## A. A mano, antes de calcular

**A0. Condiciones para pasar.** Una cuerda de la esquina sirve de base si:

1. su color tiene salida: entre los escalares sin masa de la esquina hay campos que rompen SU(6) hasta SU(3), neutros para nosotros, y *de las dos manos*;
2. no hay taquión ni escalar impar negativo;
3. el primer grupo neutro que cae en la esquina no toca color, débil ni hipercarga. Mejor si no cae ninguno.

Si la 1 falla en las siete, no hago las integrales.

**A1. La cuerda de la esquina.** Con el triángulo en t = 4:

- **derecha:** la red de SO(8) × SU(3), con el giro (1, 7, 4)/12;
- **izquierda:** rango 22, con un plano cuya red es A2 con normas dobles y sin raíces. t gira ese plano en 1/3. En las otras 20 direcciones t es la suma V′ = V sin su parte en el plano del triángulo;
- **niveles:** V² = V′² + 2/9. El 2/9 es justo el doble de la energía 1/9 de un plano girado un tercio. El ajuste de niveles del origen pasa entero a la esquina. `symbolic`

**A2. Qué cambia y qué no.** Parto cada carga izquierda en R (20 direcciones) y u (el plano), y llamo v a la parte derecha del plano 3.

- *Cajones 1, 2, 4, 5, 7, 8, 10, 11:* ninguno cambia. El plano gira y no tiene momento.
- *Cajones 0, 3, 6, 9 con u = v = 0:* no cambian.
- *Cajones 0, 3, 6, 9 con (u, v) distinto de cero:* cambian. Los del origen con u distinto de cero ganan masa. Entran los que tienen v′ = 0 en la esquina: allí u² = 2v², y quedan con norma izquierda q = u² − v² = u² ÷ 2.

Las q posibles por debajo de 2 son 1/3, 1 y 4/3. Un campo nuevo sin masa necesita R² = 2 − q: 5/3, 1 o 2/3. `symbolic`

**A3. Los campos nuevos vienen siempre con las dos manos.** Al salir de la esquina, los campos nuevos ganan masa a nivel de árbol, sin encender nada cargado bajo SU(6). Una masa así une siempre una mano con la contraria. *Por tanto, la esquina es el único sitio donde la mano que falta puede aparecer.* También se ve contando: t junta cada campo nuevo con dos imágenes giradas, y de las tres combinaciones una sobrevive siempre, para las dos manos. `symbolic`

**A4. Qué hace falta para abrir SU(6).** La casilla neutra está en un 15 (norma 4/3) o en un 20 (norma 3/2). Las dos caben solo en R² = 5/3, es decir, q = 1/3. Con R² = 1 o 2/3 solo caben seises (norma 5/6) y campos sin SU(6). *La pregunta entera es si hay un 15 o un 20 con R² = 5/3 en el cajón 6.* `symbolic`

**A5. El grupo grande no cambia.** Una raíz nueva pediría v′ = 0 en la red derecha entera y q = 2 − R². Con la clase trivial, q es múltiplo de 4. No hay. SU(6) y SU(8) quedan como están. `symbolic`

**A6. Apuesta.** En las seis gemelas (48, 49, 61, 62, 71, 72) y en la 42 no sale ningún 15. El triángulo está en el bloque E6 y la SU(6) en un E8: un 15 con norma 5/3 dejaría solo 1/3 para todo lo demás.

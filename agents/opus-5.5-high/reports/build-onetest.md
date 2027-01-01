# build-onetest: ¿aguantan las cuerdas de una sola operación?

*Entrega en curso. La parte A está escrita a mano y subida antes de contar.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18476 a R18479 y R18520 a R18529, solo propuestas. Un autor, sin lector.

## A. A mano: qué cambia en mis pruebas con un solo generador h

**A1. Qué escalares se heredan.** Los cajones pares, a = 0, 2, 4, son los de la cuerda de h², que tiene supercompañeras, recortados por h³. Entre ellos el potencial clásico sigue siendo D² + F²: un recorte no cambia las amplitudes de los que quedan. Los neutros con D = F = 0 siguen planos a ese nivel. `symbolic`

**A2. Cuáles nacen sueltos.** Los cajones impares, a = 1, 3, 5, llevan el signo. Sus escalares no tienen supercompañera en ninguna cuerda madre. No entran en W. Su choque con los neutros, K, sale de la amplitud de cuatro escalares, y puede ser negativo.

**A3. ¿Valen el criterio K y la regla de signos?** Sí, sin cambiar nada. Usan solo los operadores de los estados: vector izquierdo, vector derecho y corriente de supersimetría. Son los mismos en las dos clases. Cambia la lista de estados: antes había cajones con signo y vuelta independientes; ahora el signo es la paridad del cajón. `symbolic`

**A4. Lo que la ley de cargas dice de la caída.** La ley de build-oneturn es Q + color/3 = a · k/6 (mod 1). Con k = 3 y a impar da un medio. *Un escalar impar nunca es neutro:* siempre lleva carga eléctrica fraccionaria, sola o con color o fuerza débil. Por tanto:

- con k = 3, si un escalar impar cae, se rompe la electricidad. No hay caída inocente;
- con k = 1 pasa lo mismo: los cajones 1, 3 y 5 llevan 1/6, 1/2 y 5/6;
- con k = 2 el cajón 3 lleva carga entera. *Solo ahí* un escalar impar puede ser neutro y caer sin daño. Los cajones 1 y 5 llevan tercios.

`symbolic`. En las cuerdas de dos operaciones esto no ocurría: 10:19 y 9:20 tienen escalares de la división neutros.

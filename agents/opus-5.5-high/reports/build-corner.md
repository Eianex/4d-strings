# build-corner: la cuerda escrita en su mínimo exacto

*En curso. La parte A se escribe y se sube antes de calcular.*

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

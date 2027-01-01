# build-weakthree: ¿acaba la cuerda 73 en nuestro contenido?

*Entrega en curso. La parte A está escrita y subida antes de buscar direcciones.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18561 a R18579, solo propuestas. Un autor, sin lector; nivel árbol.

## A. A mano, antes de buscar

Los campos y los productos de tres salen de una lista (`build_weakthree.py fields 73:0`, `numerical`). Lo que sigue se deduce de ella.

**A1. Qué es cada cosa bajo la SU(3) débil.** Un triplete es un doblete débil más un singlete. Q es el doblete de un triplete de color; su tercera pieza es un quark de tipo d. Hay Q de las dos clases, en 3 y en 3̄. L y Higgs son dobletes de 3 o 3̄; su tercera pieza es neutra. *Esa pieza neutra, si es escalar, es la que rompe SU(3) a SU(2).*

**A2. Los que rompen.** Son 14 campos, no 38: los otros 24 no sienten la SU(3) débil o son conjugados contados dos veces.

| campo | clase | dónde | cuántos |
|---|---|---|---:|
| A | 3̄ | cajón 2 | 3 |
| B | 3̄ | cajón 6 | 1 |
| C | 3, doblete de la otra SU(2) | cajón 4 | 6 |
| D | 3, doblete de la otra SU(2) | planos 2 y 3 | 4 |

D = 0 pide tanto de 3 como de 3̄, y los C o D en sus dos componentes: la otra SU(2) se rompe a la vez.

**A3. Parejas de más, con un solo campo.**

| pareja | hace falta | campo | rango máximo a primer orden |
|---|---:|---|---:|
| Q | 3 | D del plano 3 (une Q del cajón 6), A (une los Q del cajón 8) | **2** |
| u | 1 | B | **1** |
| e | 1 | B | **1** |
| d | 10 | D | 1 |
| L | 7 | D | 2 |

Una pareja Q se queda sin masa a primer orden: las dos ~Q del doblete solo pueden unirse al *mismo* Q del cajón 6. Hará falta un producto más alto.

**A4. El top, dicho ya.** El campo B une la ~u del cajón 6 con *el u del plano 3*, no con el u del cajón 6. Entonces:

- con B encendido, el u del plano 3 se hace pesado como pareja, y queda ligero el u del cajón 6. Este tiene tres productos, con los Q del cajón 8 y tres Higgs del cajón 10. *Sigue habiendo una sola columna: un quark pesado. Pero ya no es el del plano 3.*
- con B apagado, la pareja u del cajón 6 pide un producto más alto.

*Mi frase «la familia pesada es la del plano 3» depende de que B esté apagado.* R18518 necesita esa condición.

**A5. Los compañeros.** Un campo del tipo 3 o 3̄ encendido da masa a la tercera pieza de Q con un d, y une dobletes L entre sí: el producto de tres tripletes. Los d y L de más deberían bajar por ahí, pero a primer orden solo 1 y 2. *Espero que queden muchos d y L ligeros.*

**A6. Qué lo mata.** (a) F: un producto de varios encendidos por uno apagado; (b) que la tercera pareja Q no salga hasta seis campos; (c) que la pareja de Higgs se haga pesada con las L.

# build-m1world: los dos mejores puntos de M1, llevados hasta el top y el bottom

> **Corrección del 31 de diciembre de 2026 (build-m1p76, integración 114).** Los «imposible» de las paridades 3, 12 y 79 valen solo con una condición demasiado fuerte (R17949 pasa a R17977). La paridad 76 se cierra por los signos de F = 0 y la 72 por cargas (R17973, R17976). M1 pasa a la reserva con este freno.

- **Construido:** la tabla de qué masas deciden el encuentro de fuerzas y freno, y la pareja de Higgs ligera de cada punto, con lo que da al top y al bottom.
- **Qué cambia:** mueren los doce puntos de M1 con la SU(3) oculta entera. Donde el top sale pesado, el quark pesado de abajo queda *en otro doblete* que el top. La cuerda no muere: tres paridades (2, 72 y 76) y las dos que son su reflejo no quedan prohibidas por cargas.
- **Nuevo y comprobación:** nuevos, la regla entre Higgs y dobletes, el programa de cargas con esa condición y 1225 partidas exactas. Se corrige además un error mío de build-m1su3.

## Página para el propietario

**Paso 1. Dónde estábamos.** Dos puntos de M1 parecían buenos. Las tres fuerzas y el freno no se encontraban por poco: 2.8 y 3.5 unidades de 1/α.

**Paso 2. ¿Qué masas lo arreglarían?** Tres: la pareja extra de quarks Q, el octeto y el triplete.

- Q tendría que bajar.
- El octeto tendría que subir.
- El triplete tendría que bajar.

Pero el octeto y el triplete salen aquí del mismo producto y llevan el mismo número delante. *No pueden ir uno hacia arriba y otro hacia abajo.* No basta corregir dos o tres coeficientes.

**Paso 3. La prueba rápida, el top.** El top es el quark más pesado. En M1 hay un solo choque directo que le da masa. Pide un Higgs concreto, el campo 51. Para tener ese Higgs ligero hay que ajustar un número a mano: la masa de su pareja. No hay regla que la anule.

**Paso 4. La pareja viene fijada.** En los puntos de la paridad 79, el campo 51 trae siempre consigo el campo 128. Y el 128 tiene otro choque directo: da masa a un quark de abajo.

1. El top está en el doblete de quarks 34.
2. Ese quark de abajo está en el doblete 41.
3. Los dos tienen la misma fuerza de choque.

**Paso 5. Lo observado.** El top se convierte casi siempre en bottom: están en el mismo doblete. Aquí esa mezcla sale 0.0001 o menos, y se mide cerca de 1. *Ningún coeficiente pendiente lo arregla*, porque los dos choques son directos. Además el bottom pesaría como el top si los dos Higgs valieran lo mismo; en la naturaleza pesa unas 60 veces menos.

**Paso 6. ¿Muere la cuerda?** No está demostrado. El top y el bottom comparten doblete si el compañero del 51 es otro campo. Mirando solo cargas:

- en las paridades 3, 12 y 79 no se puede, con masas de hasta seis valores;
- en las 2, 72 y 76 no está prohibido.

Lancé 1225 partidas exactas en la 2, la 76 y la 77, que es el reflejo de la 2. *Ninguna dio un punto completo.* Eso no prueba que no lo haya.

## A. Corrección de build-m1su3

La lectura "con los ceros" de aquel informe estaba mal. Un campo apagado entraba con un valor mínimo de 10⁻⁷ en vez de cero, y daba masa a parejas que no la tenían.

| Punto | Publicado | Corregido, hasta 8 valores | Con productos de 9 o más |
|---|---|---|---|
| 27 campos | 18.0, 19.2, 17.3, 16.4 | una pareja d sin masa | **17.8, 19.3, 16.8, 16.5** |
| 25 campos | 18.2, 19.7, 17.0, 16.8 | 17.9, 19.8, 16.1, 16.9 | **18.0, 19.8, 16.2, 16.9** |

Orden: hipercarga, débil, color y freno. La separación pasa a 2.8 y 3.5 (`heuristic`). La tabla sin ceros de aquel informe no cambia. La pareja d más ligera, 97–74, pesa 7·10¹¹ GeV en el punto de 27 y 8·10¹⁰ en el de 25, por un producto de diez valores.

## B. Qué masas deciden (paso 1 del encargo)

Cambio de cada petición cuando una masa sube un factor diez (`symbolic`, un lazo):

| Masa | Hipercarga | Débil | Color | Freno |
|---|---|---|---|---|
| Q | 0.07 | 1.10 | 0.73 | 0 |
| octeto | 0 | 0 | 1.10 | 0 |
| triplete | 0 | 0.73 | 0 | 0 |
| cada d | 0.15 | 0 | 0.37 | 0 |
| cada L | 0.22 | 0.37 | 0 | 0 |
| cada e | 0.44 | 0 | 0 | 0 |
| cada pareja oculta | 0 | 0 | 0 | 0.73 |

- **Margen fijado antes:** 1 unidad.
- Con factores de hasta 3, cuatro masas no bastan: 1.6 en el punto de 27 y 2.3 en el de 25.
- Con factores de hasta 10, el de 27 baja a 0.98 con una pareja oculta × 10, Q ÷ 10 y octeto × 10. El de 25 baja a 0.99 con cuatro masas.
- El octeto y el triplete salen del mismo producto, 16³ · 20³ · 57 · 94.1. En productos sin los campos 28, 100, 101 y 104 tienen el mismo integrando (R12880, core-octet; comprobado allí para nueve y diez valores, aquí supuesto para ocho). Subidos juntos un factor diez, color gana a débil solo 0.37.
- Las parejas d y L que comparten producto se compensan. La diferencia débil − color depende de Q × (masas L) ÷ [octeto × (masas d)], y cada factor diez vale 0.37.

**Decisión:** el coeficiente que más pesa es el de Q (33.1 · 35.0 · 57.0 · 67.0 · 70.1 · 94.1). Él solo no cierra 2.8. No se calculó ninguna integral: el punto muere antes, en C.

## C. El Higgs, el top y el bottom (paso 2)

**¿Ligero por regla o por ajuste?** Por ajuste (`numerical`). La paridad deja cuatro Higgs de tipo up (14, 51, 106, 125) y cuatro de tipo down (15, 53, 103, 128), y todas las parejas tienen productos. Ajustar una sola entrada de esa matriz deja una pareja ligera.

**Los choques directos** (`numerical`; permitidos por cargas, y la regla exacta no los da cero):

- único directo del top con esa paridad: Q 34 · u 98 · H 51;
- con el Higgs 128: Q 41 · d 22 · 128.

**Todas las maneras de ajustar una entrada** (`light`, siete sorteos de coeficientes de 0.5 a 1.5 con signo; medianas; los dos choques directos valen 1):

| Pareja ligera, punto de 27 | Top ÷ g | Bottom ÷ g | V_tb |
|---|---|---|---|
| **51–128** | **1.0** | 0.98 | 0.00001 |
| 14–15 | 0.012 | 0.14 | 0.08 |
| 106–103 | 0.002 | 0.01 | 0 |
| 125–53 | 0.0000005 | 0.0002 | 0.001 |

En el punto de 25, la 51–128 da top 1.0, bottom 1.0 y V_tb 0.0001. Los otros puntos:

- los siete de la paridad 79 dan lo mismo: con el top a 1, la pareja es 51–128 y V_tb ≤ 0.0001;
- paridad 2 con 28 y 25 campos, y paridad 77: el top no pasa de 0.02;
- paridad 2 con 24 y 30 campos: caben también las parejas 51–39 y 51–103. En el de 24 el bottom baja a 0.01, el tamaño bueno, pero V_tb es 0.

**Por qué no lo salva nada pendiente:** las dos masas vienen de choques sin valores delante. Un Higgs up dominante (tan β ≈ 60) bajaría el bottom, pero no toca V_tb, y se sale de la ventana de Higgs y protón, que pide valores casi iguales (core-protonmix).

**Protón.** La paridad prohíbe udd, QLd y LLe (`numerical`, por cargas). QQQL y uude no se calcularon: la muerte llega antes.

## D. ¿Punto, paridad o cuerda? (paso 6 del encargo)

`bottom`: para cada Higgs down que puede acompañar al 51, productos del bottom con el doblete del top (Q 34).

**Corrección (31 de diciembre, build-m1p76).** La condición "el 51 sin masa con otro Higgs hasta seis valores" es demasiado fuerte y además prohíbe la masa de la pareja extra Q hasta seis valores. Los "imposible" de esta tabla valen solo con ella; R17949 debe leerse así.

`way`: programa de números enteros. Pide D = 0 con solo nuestras fuerzas y la SU(3), ninguna ecuación F con un solo producto a cuatro campos, y masas de hasta seis valores para la materia oculta y las parejas de Higgs. Pide además que el 51 no tenga masa con otro Higgs hasta seis valores, y un bottom en Q 34 con tres valores o menos. Control: el punto guardado de 27 campos cumple el programa sin las dos últimas condiciones.

| Paridad (reflejo) | Higgs del bottom | Producto más corto | Programa |
|---|---|---|---|
| 79 | 53 | 35 · 65 | imposible |
| 3 (78) | 15 | 61 · 94 | imposible |
| 3 (78) | 53 | 35 · 65 | imposible |
| 12 (92) | 15 | 61 · 94 | imposible |
| 2 (77) | 39 | 2 · 20 · 112 | hay conjunto, 19 campos |
| 76 | 82 | directo, y 91 · 93 | hay conjunto, 25 campos |
| 72 | 82 | directo | hay conjunto, 22 campos |

- "Imposible" lo da el programa con sus condiciones (`numerical`). Una masa oculta o de Higgs de siete valores o más lo esquivaría.
- En la 72 y la 76 el directo es Q 34 · d 74 · 82: bottom y top en el mismo doblete, pero con la misma fuerza. Harían falta tan β ≈ 60 o que el d 74 sea casi todo pesado.
- En la 2 y la 77 el bottom lleva tres valores, el tamaño bueno. El doblete 41 tiene productos igual de cortos con el mismo Higgs, así que V_tb tampoco está asegurado.

`reach`: partidas exactas de D = F = 0 a cuatro campos con la condición puesta. En 469 (paridad 2), 400 (76) y 356 (77) ninguna deja masa para todas las parejas. En la 2 y la 77 ninguna conserva el producto del bottom. La 72 no se probó.

**Respuesta:** la muerte es de los puntos. En la paridad 79, además, no hay conjunto que la evite con masas de hasta seis valores.

## E. Lo que no se hizo

Pasos 3 a 5 del encargo: F con productos de seis, ocho y nueve campos, integrales y encuentro final. La orden era parar en la primera muerte. La constante del freno queda abierta y elegida; el tamaño de W a 12 y 16 campos está en build-m1su3. En el paso 6 solo se exigen masas a la materia oculta y a los Higgs, no a Q, d ni e.

## Títulos propuestos para el registro

- R17946 (`numerical`): corrige la lectura con ceros de build-m1su3; los dos mejores puntos separan 2.8 y 3.5.
- R17947 (`heuristic`): en esos puntos ninguna corrección de cuatro coeficientes por un factor 3 baja la separación de 1.
- R17948 (`numerical`): en los puntos de M1 con el top a primer orden y un solo número ajustado, V_tb es 0.0001 o menos.
- R17949 (`numerical`): en las paridades 3, 12 y 79 y los reflejos 78 y 92, top y bottom no comparten doblete con masas de Higgs y ocultas de hasta seis valores.
- R17970 (`numerical`): en las paridades 2, 72, 76 y 77 las cargas no lo prohíben; 1225 partidas exactas en la 2, 76 y 77 no dan ningún punto completo.

Libres: R17971 a R17979 y R18040 a R18049.

## Siguiente paso exacto

Paridad 76, Higgs 82: es la única con partidas exactas que conservan el producto del bottom. Pedir de entrada que el d 74 quede pesado y que el bottom salga de 91 · 93, y añadir al programa las masas de Q, d y e. Si es imposible, M1 con la SU(3) entera cierra por el bottom en las nueve paridades, salvo la 2 con su reflejo y la 72. Lección para cualquier cuerda: *mirar qué Higgs down acompaña al del top antes de contar masas*. Son segundos.

**Archivos.** `scripts/build_m1world.py`, `data/build_m1world.txt`.

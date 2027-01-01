**Qué se ha construido:** el vacío de la cuerda 73 en el que su SU(3) débil pasa a la SU(2) nuestra, con D = 0 y F = 0 a la vez. Quedan SU(3) × SU(2) × U(1) y el candado SU(8), y se hacen pesados todos los Q, u y e de más.
**Qué cambia:** *73 no acaba en exactamente nuestro contenido a nivel árbol.* Sobran, como mínimo hallado, 1 pareja d, 2 parejas L y los fermiones de las fuerzas perdidas. 73 queda como **modelo de estudio del Higgs**, no como base: sigue encendiendo antes Higgs o color que neutros (build-onetest).
**Nuevo:** la ley de los gemelos (cada escalar con color, fuerza débil o su U(1) repite un fermión, en las 115 cuerdas) y un Higgs ligero que nadie elige. **Comprobación:** el recuento de productos y un solo quark pesado a primer orden.

# build-weakthree: ¿acaba la cuerda 73 en nuestro contenido?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18561 a R18579, solo propuestas. Un autor, sin lector; nivel árbol salvo donde se dice. Código: `scripts/build_weakthree.py`. Datos: `data/build_weakthree.txt`. *La parte A se escribió y subió antes de buscar direcciones (e035b764); sus errores están corregidos en la sección 6.*

## Para el propietario, por pasos

**Paso 1. De dónde partimos.** La cuerda 73 nace de una sola operación de orden doce. Da tres familias, pero su fuerza débil es demasiado grande: SU(3) en vez de SU(2). Y trae parejas de más: 3 de Q, 1 de u, 1 de e, 10 de d y 7 de L.

**Paso 2. Cómo se arregla.** Se encienden campos neutros: toman un valor en todo el espacio, como hace el Higgs. Unos rompen SU(3) a SU(2). Otros dan masa a las parejas de más.

**Paso 3. Las dos condiciones.** No vale cualquier conjunto. Las cargas de los campos encendidos deben compensarse (D = 0) y ningún producto de ellos puede empujar a otro campo (F = 0). Aquí se cumplen las dos, con todos los productos de hasta seis campos.

**Paso 4. Qué sale.** Con 15 campos encendidos no queda ninguna fuerza de más, salvo el candado SU(8). Y quedan:

| | quedan ligeros |
|---|---|
| Q, u, e | 3, 3, 3: los nuestros y ninguno más |
| d y L | los tres nuestros, 1 pareja d y 2 parejas L |
| Higgs que da masa al top | **uno** |
| Higgs del otro tipo | 4; tres son gemelos de nuestros quarks d |
| quarks pesados a primer orden | **uno**, el u del cajón 6 |

Es la mejor de 31 direcciones miradas.

**Paso 5. Un Higgs que nadie elige.** Para dar masa a las parejas Q, u y e hacen falta *dos* campos que rompen SU(3), llamados A y B. Cada uno trae un doblete hermano.

- Dos hermanos.
- Romper SU(3) gasta uno: se lo quedan las fuerzas que se hacen pesadas.
- 2 − 1 = **1**. El que sobra no tiene masa a este nivel, y tiene las cargas del Higgs.

Visto así, el Higgs es *el giro de A respecto de B*. Nada a nivel árbol penaliza ese giro. Y este Higgs da masa a un solo quark.

**Paso 6. La ley de los gemelos.** En esta clase de cuerdas cada escalar con color o fuerza débil tiene un fermión gemelo, con las mismas cargas ocultas y el mismo lugar de nacimiento:

| escalar | fermión gemelo |
|---|---|
| Higgs | quark de tipo d |
| triplete de color | doblete L |
| u y e escalares | Q |
| Q escalar | u y e |

No son supercompañeros: el supercompañero de un Higgs es otro doblete. Aquí *cambia también color por fuerza débil*.

**Paso 7. Por qué pasa.** Hay un paso X que lleva una carga débil a una de color. La operación cuenta X como media vuelta. Y cambiar un bosón por un fermión es otra media vuelta. Media más media es una vuelta entera: como no hacer nada. Por eso la operación deja pasar a los dos o a ninguno. Lo he comprobado en las 115 cuerdas: 115 de 115.

**Paso 8. El precio.** El Higgs ligero arrastra su gemelo: una pareja de quarks de tipo d, también ligera a nivel árbol. *Un Higgs, una pareja d.* Por eso 73 no puede acabar en solo nuestro contenido a este nivel. Las correcciones cuánticas pueden separarlos, porque no hay supersimetría. Eso no está calculado.

Y queda una duda seria: algunos escalares con color tampoco tienen masa a este nivel. En la mejor dirección, el primer cálculo cuántico da a uno el signo malo, −0,043. Si se confirma, se encendería y rompería el color.

**Paso 9. Qué decisión permite tomar.** No hace falta cambiar 73 por 112 por culpa de F = 0: 73 pasa esa prueba. Lo que la deja fuera como base es lo que ya se sabía, quién se enciende primero. El mecanismo del Higgs, en cambio, se puede buscar en 13:3 y 4:1.

## 1. Las direcciones (`numerical`)

Cada pareja Q, u, e de más recibe un producto de hasta cuatro campos. Hay 2776 maneras; 192 no chocan consigo mismas, y en las 192 D = 0 es posible. *Las 192 usan B (campo 117) y al menos un A (275, 289 o 303).*

Cuántas he mirado:

- 20 de las 192 sin más condición: 18 acaban en D = F = 0; en 2 cortó el reloj.
- 39 de las 192, una de cada cinco, con la condición de que los sueltos no bajen: 28 llegan a D = F = 0 y en 11 cortó el reloj. En ninguna se ha demostrado que no exista.
- Desde tres de ellas, 95 añadidos para dar masa a más d y L: 3 sirvieron.

En total comparo 31 direcciones: las 28 y las 3 finales de los añadidos, que parten de caminos ya contados. **En las 31 quedan cero parejas Q, u y e.**

Dos direcciones, tamaños φ² relativos:

| | M1 | M2 |
|---|---|---|
| campos | 14 | 15 |
| φ² | 56: 3, 57: 3, 72: 3, 117: 4, 145: 1, 155: 2, 170: 2, 171: 5, 183: 1, 196: 1, 224: 1, 237: 1, 274: 1, 275: 1 | 45: 1,5; 46: 0,15; 51: 0,35; 53: 0,1; 117: 1; 143: 0,75; 180: 0,5; 197: 0,65; 226: 0,2; 227: 0,3; 239: 0,1; 245: 1,5; 252: 1; 280: 1; 289: 1 |
| U(1) de más; SU(2) oculta | 1; 1 | **0; 0** |
| parejas d; L | 1; 3 | 1; 2 |
| H_u; H_d ligeros | 1; 4 | 1; 4 |
| seis neutros que empujan a los sueltos | **ninguno** | tres (143, 197, 239), compensados por otros |

- La cuenta de parejas d ya descuenta la que se va con el gaugino perdido (sección 3). El listado del programa da 3 en los dos casos.
- *M2 es la mejor en contenido y fuerzas; M1, la mejor para los sueltos.* La dirección C de los datos es otra de 15 campos, con 2 parejas d y 4 L.
- Para romper solo la SU(3) bastan 6 campos. Es el menor hallado, sin demostración.

**Elegido:** la cuerda, la dirección, los tamaños sueltos y la escala común. D = 0 y F = 0 solo fijan proporciones. **Sale sin elegir:** un H_u ligero, un quark pesado y el gemelo.

## 2. Los tamaños contra el límite (0,13 M_s²)

Aviso recibido a mitad de pasada: los sueltos empiezan en +0,080 g² M_s² (0,031 M_s² con g² = 0,39), y el vacío dura si los neutros paran antes de φ² ≈ 0,13 M_s² (build-lifetime, f8b530af). Ese límite es para la dirección que más los baja.

| dirección | Σ K φ² ÷ Σ φ², el peor suelto | los sueltos cambian de signo en |
|---|---:|---|
| la que 73 prefiere (build-onetest) | −0,38 | 0,21 |
| la primera mía, sin condición | −0,037 | 2,2 |
| M2 y C | 0,000 | nunca por este término |
| M1 | **+0,006** | nunca: suben |

- *D = F = 0 no pide ningún tamaño mínimo.* Si aun así se para M1 en Σ φ² = 0,13, sus campos miden entre 0,07 y 0,15 M_s.
- Entonces la pareja Q que necesita dos campos tiene masa del orden de 0,01 M_s, y las demás del orden de 0,1. `heuristic`
- **No he calculado la vida de M1.** Que los sueltos suban en esa línea quita la causa conocida, no todas.
- *La cuerda no va sola hacia ellas.* La pendiente de un lazo por unidad de φ² está entre −0,0024 y +0,0023 en las cinco direcciones calculadas (M2 no), por debajo del error de la regla (0,025). La que 73 prefiere tiene −0,0113.

## 3. La ley de los gemelos

**Enunciado.** En los cajones pares, a cada escalar con cargas (p, z) le corresponde un fermión zurdo (p + X, z − ½(1,1,1)). X es una raíz con un extremo en el color y otro en la fuerza débil. `symbolic`, a mano:

1. X · V = 1/2. Es la condición k = 6 de build-threeplanes, que tienen todas.
2. Los tres giros suman una vuelta entera: (1 + 7 + 4) ÷ 12 = 1. Pasar de bosón a fermión resta media unidad a cada plano: cambia la fase en 1/2.
3. 1/2 + 1/2 = 1. La operación deja pasar a los dos o a ninguno.
4. La masa no cambia, porque p · X = −1 y (p + X)² = p².
5. Las cargas ocultas tampoco: X no toca la parte oculta.
6. En los cajones impares p · X no es entero y la ley no vale. Ahí están los sueltos.

**Comprobación** (`numerical`): las parejas de listas coinciden una a una en las 115 cuerdas, una colocación por cuerda. En 73: H_u = ~d, 9 de 9; H_d = d, 12 de 12; d escalar = L, 10 de 10; u y e escalares = Q, 6 de 6.

**Qué se sigue.**

- H_u y ~d admiten los mismos productos. Las masas a árbol son iguales si además coinciden los coeficientes, que es lo que da la SU(5) de la cuerda madre. Aquí solo he comprobado los productos.
- *En toda esta clase, doblete y triplete no se separan a nivel árbol.* Es el precio de quitar las supercompañeras y cortar las fuerzas con el mismo elemento.
- Las fuerzas perdidas dejan sus fermiones. En 73 son 18 con color y fuerza débil: (3, 3̄) y su conjugado. Al romper la SU(3) débil dan una pareja d y **una pareja (3, 2) de cargas 1/3 y 4/3**. La pareja d se junta con los gemelos de A y B y se hace pesada. La (3, 2) no tiene con quién a nivel árbol. `symbolic` Su masa por lazos no está calculada.

## 4. El Higgs que sobra

**Recuento** (`symbolic`, con F = 0). Sean n los campos encendidos de clase 3̄. Cada uno trae un H_u hermano. Un producto que le diera masa con el hermano de un neutro sería, girado, un producto de encendidos por uno apagado: F = 0 lo prohíbe. Queda una excepción posible, el producto ε(A, B, H_d) con un H_d cuyo singlete es un e. *No aparece en ninguna de las 31.*

| | por lo menos |
|---|---:|
| H_u sin masa | n |
| los que se queda la fuerza rota | 1 |
| **H_u ligeros** | **n − 1** |
| parejas d de más | n − 1 |
| parejas L de más | n |

La L no baja uno porque la SU(3) débil se queda sus bosones y no sus gauginos.

**Números.** n ≥ 2 en las 192. Ligeros tras la rotura, en las 31 direcciones:

| H_u | H_d | parejas d | direcciones |
|---:|---:|---:|---:|
| 1 | 4 | 1 | 6 |
| 2 | 5 | 2 | 7 |
| 3 | 6 | 3 | 11 |
| 4 | 7 | 4 | 6 |
| 5 | 8 | 5 | 1 |

Parejas L: 2 como mínimo, igual que la cuenta. Tres H_d sobran siempre: son los gemelos de nuestros tres d.

**Qué Higgs es.** Mezcla de los hermanos de B (cajón 6) y A (cajón 2). En M1, 37 % y 63 %; en M2, 59 % y 41 %. Son ejemplos con tamaños al azar.

**El top.** En 5 de las 6 direcciones con un solo H_u, este da masa a primer orden; en una no da ninguna. En cuatro de las cinco, un solo quark pesado. En la quinta hay un segundo valor, 0,028 contra 0,199. Siempre entra el u del cajón 6. Los coeficientes son números al azar: *el rango vale, los valores no*.

**La idea no es nuestra.** Un Higgs que es el giro sobrante de una simetría mayor es la idea de los modelos «little Higgs»; por ejemplo Kaplan y Schmaltz, arXiv:hep-ph/0302049 (abierto solo el resumen). Aquí lo nuevo es de dónde sale: los mismos campos que hacen pesados los Q, u y e de más.

**Bottom y tau.** Entran por los H_d. Con un H_d genérico, a primer orden hay un b y dos τ en M2, y dos b y dos τ en M1. *Que el bottom sea más ligero que el top no sale de aquí.*

## 5. Regla de las dos columnas, y signos

- Ningún campo que rompe la SU(3) débil lleva color.
- Ninguna pareja de ellos tiene un producto de tres que penalice su giro: 0 en todos los casos de la primera dirección. *Ese giro es justo el Higgs.* Lo que parecía un peligro es el mismo hecho.
- **Signos** (`numerical`, regla de recuento en el origen, error hasta 0,025; no en el vacío). El Q escalar gemelo del u pesado tiene −0,017 *en las 31*: lleva color y su masa a árbol es cero, porque su gemelo es un quark nuestro. Además, un u escalar tiene −0,043 en M2 y −0,028 en M1. El peor escalar ligero con color está entre −0,08 y −0,025; en 7 de las 31 no pasa de −0,03, casi dentro del error. **En M2 el signo apunta a que el color no aguanta; en M1 no está decidido.**

## 6. Correcciones

- **Corregido en build-twinlaw:** los singletes de SU(N), como los neutros que se encienden, no tienen gemelo: p · X = 0. El enunciado de la sección 3 y R18561 valen para p · X distinto de cero.
- A2: son 38 campos, 14 que sienten la SU(3) débil y 24 que solo sienten la SU(2) vecina. No hay conjugados contados dos veces.
- A3: la tercera pareja Q sí recibe masa, con productos de cuatro.
- R18518 decía que la familia pesada es la del plano 3. Con B encendido es la del cajón 6.
- Cajones: aquí cuento los escalares como build-onetest. Los «cajones 8 y 10» de la parte A son el 4 y el 2.
- **Fuerzas.** El ajuste de 73 en build-threeplanes usaba parejas Q a masa intermedia. Con las tres a la escala de la cuerda, el fallo en 1 ÷ α vuelve a ser unos 6, como en la 12. Estimado a mano, sin contar la pareja (3, 2) ni los escalares. `heuristic`

## 7. Las demás

73 no falla en 1 ni en 2, así que no he recorrido los otros sitios. De 112 solo esto: 7 campos hacen pesados sus Q, u y e, y dejan 5 U(1) de más. Sigue encendiendo campos eléctricos primero.

## 8. Límites

- F = 0 hasta seis campos. Un producto de siete puede estropear una dirección.
- Coeficientes de los productos: al azar. Solo valen rangos y ceros.
- Nada de este informe fija los tamaños ni demuestra que el vacío dure.
- «Ligero» quiere decir sin masa a nivel árbol.
- La ley se ha probado en una red y una clase, orden doce con k = 6.

## 9. Títulos propuestos

- R18561 `symbolic`: en los cajones pares de las cuerdas de orden doce con k = 6, cada escalar tiene un fermión con las mismas cargas ocultas y etiquetas, movido por una raíz X.
- R18562 `numerical`: la ley se cumple en las 115.
- R18563 `numerical`: 73 tiene direcciones D = F = 0 hasta seis campos con SU(3) débil rota a SU(2), SU(8) entera y todos los Q, u, e de más pesados.
- R18564 `symbolic`: con n campos de clase 3̄ encendidos quedan n − 1 H_u ligeros, salvo el producto ε; en 73, n ≥ 2.
- R18565 `numerical`: en 6 de 31 direcciones hay un solo H_u ligero y una sola pareja d; en cinco da masa al u del cajón 6.
- R18566 `numerical`: una dirección de 14 campos no baja los sueltos.
- R18567 `symbolic`: al romper la SU(3) débil queda una pareja fermiónica (3, 2) de cargas 1/3 y 4/3, sin masa a árbol.

## 10. Siguiente paso exacto

Buscar los dos hermanos en **13:3** y **4:1**: cuántos campos que rompen su SU(3) o SU(6) hacen falta para dar masa a las parejas de más, y si n − 1 = 1. Son de orden seis: antes hay que ver si cumplen X · V = 1/2. Después, la masa de un lazo del gemelo del Higgs, *en el vacío y no en el origen*.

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

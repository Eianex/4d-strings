# build-nextmother: ¿caben juntas las reglas de hoy, y qué cuerda piden?

> **Correcciones ([build-line3](build-line3.md) y [build-anombrake](build-anombrake.md), 31 de diciembre de 2026).** (1) Aquí solo se buscó la fuerza oculta en el segundo E₈: el tercer bloque también tiene SO(8) y SU(6) (R17899). (2) En las doce cuerdas la SU(6) conserva materia *sin pareja*, y no basta con bajar su índice de 18 (R17862). (3) La línea de orden tres propuesta para (6,14,119) queda cerrada: no deja tres familias con las fuerzas separadas (R17897). (4) k × C ≈ 6 se mantiene, como estimación, con el factor corregido del freno (R17861).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17836 a R17839 y R17890 a R17899, solo propuestas.

**Qué se ha construido:** la cuenta que une las reglas de hoy, y tres listas completas de cuerdas hechas para cumplirla: tres copias, dos copias dentro de un solo E8, y una copia con una SU(6) oculta.

**Qué predicción o elección cambia:** si caen M56 y la cuerda 0, la siguiente madre propuesta tiene *una* copia de nuestras fuerzas, no dos ni tres. Lleva el giro (1,1,2)/6, una SU(6) oculta y una línea de orden tres que aún falta construir.

**Qué es nuevo y qué es comprobación:** nuevos son la regla k × C ≈ 6, el reparto «el 3 funde el color, el 2 funde la débil» y las dos listas con giro de orden seis. Comprobación: los adjuntos al fundir copias y las ventanas del freno ya estaban en el repositorio.

## En una página

**1. Las reglas no se contradicen en la cuenta.** Una cuerda tiene 22 direcciones a la izquierda. Ahí caben nuestras fuerzas y la oculta con una, dos o tres copias. Lo que las une es un producto. Si k es el número de copias y C el tamaño de la fuerza oculta, el freno pide k × C ≈ 6:

- Paso 1. Una copia: C = 6, una SU(6) o una SO(8).
- Paso 2. Dos copias: C = 3, una SU(3).
- Paso 3. Tres copias: C = 2, una SU(2).

No hay paso 4: pediría C = 1,5.

**2. Tres copias: no sale.** De 7533 cuerdas, 54 tienen tres familias limpias, y en ninguna se funde el color. En las 1080 que funden todo no queda ningún octeto.

**3. Dos copias dentro de un E8: las fuerzas salen, las familias no.** Aquí el 2 y el 3 se reparten el trabajo. Un desplazamiento de orden tres funde el color. Uno de orden dos funde la fuerza débil. Para fundir ambas hace falta el de orden seis, la suma de los dos. Quedan octetos y tripletes de sobra. Pero las 215 cuerdas tienen al menos un octeto de color con carga débil y sin pareja. Un campo sin pareja no puede ganar masa sin romper nuestras fuerzas, y no se ha visto ninguno. Además, la fuerza oculta sin materia más pequeña es SU(6): k × C = 12, el doble de lo debido.

**4. Una copia: es la que más se acerca.** Con el mismo giro y una SU(6) o SO(8) oculta cierran 227 cuerdas. Doce tienen exactamente tres familias de E6, sin parejas sobrantes, y una SU(6) cuya materia no siente nuestras fuerzas. Aquí k × C = 6, lo que pide el freno. Fallan dos cosas:

- La SU(6) lleva demasiada materia para crecer. Hay que darle masa.
- Las tres familias están en el mismo plano. Un acoplamiento de primer orden pide un campo de cada plano. Así, el protón queda a salvo a ese orden, pero el top también se queda sin masa.

**5. Propuesta.** Añadir a esas cuerdas una línea de orden tres en el tercer plano. Tiene que hacer tres trabajos: romper E6 hasta nuestras fuerzas, separar una familia de las otras dos para que haya un top, y quitar materia a la SU(6). Es una idea por comprobar.

## A. La cuenta a mano, escrita antes de calcular ninguna cuerda

k es el número de copias de nuestras fuerzas que se funden en una. C mide la fuerza oculta: N para SU(N), 6 para SO(8).

**1. El freno fija k × C.** Fundir k copias multiplica 1/α por k. La fuerza oculta, sin fundir, tiene 1/α_h = (1/α)/k. La masa del gravitino solo depende de 1/(α_h C) = 1/(α k C). Las ventanas de `build-brake` caen todas en 1/α = (3,5 a 4,3) × k × C: 14-17 (k C = 4), 18-21 (5), 22-26 y 21-25 (6). Las fuerzas se encuentran con 1/α de 21 a 26. Así que *k × C ≈ 6*. *Heuristic.*

- Paso 1. Una copia: C = 6, SU(6) o SO(8).
- Paso 2. Dos copias: C = 3, SU(3).
- Paso 3. Tres copias: C = 2, SU(2).
- Paso 4. Cuatro copias: C = 1,5. No existe. Se acaba en tres.

**2. Octetos y tripletes.** Con una copia no hay adjuntos sin masa. Con k copias, cada fusión se come uno: quedan n − (k − 1), con n los campos que funden. Si solo ellos cierran el hueco (26,4, 32,5, 34,7 con supercompañeros a 10⁸ GeV), hacen falta 7,5 factores de diez entre todos los octetos y 8,3 entre todos los tripletes. *Un lazo, a mano.*

**3. Los 22 de la izquierda.**

| Copias | Nuestras | Oculta que pide el freno | Resto | Octetos que quedan | Cómo se encuentran las fuerzas |
|---|---:|---|---:|---|---|
| 1 | 4 | SU(6) o SO(8): 5 o 4 | 13 o 14 | ninguno | una pareja Q y dos d hacia 10¹⁰ GeV |
| 2 | 8 | SU(3): 2 | 12 | n − 1 | octetos y tripletes |
| 3 | 12 | SU(2): 1 | 9 | n − 2 | octetos y tripletes |

*Las reglas a y b no se contradicen por sitio.* Aprietan en otro lado: la oculta debe quedar sin materia.

**4. Cargas enteras.** Con giros de orden tres, el segundo separa color y débil con un sentido s = 1 o 2 en cada copia. Las cargas son enteras si los sentidos suman un múltiplo de tres. Dos copias: 1 + 2, opuestas. *Tres copias: 1 + 1 + 1, iguales.*

## B. Qué se mira ahora

Las cuerdas de tres copias de la misma clase que las guardadas: izquierda E8 × E8 × E6, una copia en cada bloque, giros derechos (1,1,1)/3 y (0,1,2)/3. Cierran 2511 combinaciones de desplazamientos. Se miran todas: tres familias, cargas enteras, fusiones, octetos y tripletes que quedan, y materia de una SU(2) oculta.

**Falla** el diseño de tres copias en esta clase si ninguna da tres familias con octeto, triplete y una SU(2) con menos materia de la que la frena (menos de 12 dobletes).

## C. Tres copias: resultado

7533 cuerdas, lista completa de esta clase, todas con cargas enteras. *Numerical* (`three`, resumen en los datos).

| Condición | Cuerdas |
|---|---:|
| Tres familias limpias | 54 |
| … y funden la débil en las tres copias | 54 |
| … y funden el color en las tres copias | 0 |
| Funden color y débil en las tres copias | 1080 |
| … y les queda un octeto | 0 |

Se cumple el criterio de fallo de B. El diseño de tres copias cae *en esta clase*, no en general.

La literatura tiene un caso cercano: Kakushadze y Tye (hep-th/9610106, solo resumen leído) obtienen tres familias a nivel tres, con un adjunto y una SU(2) oculta. Coincide con el paso 3.

## D. Dos copias dentro de un solo E8

**1. Quién funde qué.** SU(5) × SU(5) cabe en E8 y deja libres el otro E8 y el E6. Un campo que funde el color tiene norma izquierda 4/3; uno que funde la débil, norma 1. *Exacto, con los 26 641 vectores de E8 hasta norma 8* (`joins`).

| Orden del desplazamiento, con cargas enteras | Funde color | Funde la débil |
|---:|---|---|
| 2 | no | sí |
| 3 | sí | no |
| 6 = la suma de los dos | sí, en el sector doble | sí, en el sector triple |

Un desplazamiento de orden cuatro funde uno u otro, nunca ambos en su primer sector. *Una clase con todos los giros de orden tres no puede tener dos copias fundidas en un solo E8.*

**2. Los datos de la construcción.**

- Izquierda: E8 × E8 × E6. Giro derecho: (1,1,2)/6, el de M56.
- Desplazamiento del primer E8, en las coordenadas de `build_planefam`: (3, 3, 3, 9, 9, −15, −15, 15)/36. Norma 2/3.
- Deja SU(6) × SU(2) × SU(2) × U(1). Los dos colores van dentro de SU(6) y cada débil en su SU(2).

**3. La lista completa.** 27 × 139 desplazamientos para los otros dos bloques; cierran 215. *Numerical* (`six`, 12 s).

- Funden color y débil, y tienen octeto y triplete: 91 (antes de que los bosones pesados se coman uno de cada).
- Octetos con doblete débil sin pareja: 2 en 193 cuerdas, 4 en 12 y 1 en 10. *Nunca cero.*
- Número neto de Q: los mismos 2, 4 y 1. Nunca tres.
- Anomalías: en las cuatro cuerdas miradas, las sumas cúbicas y lineales de cada copia y de la suma dan cero (`e6`).
- Fuerzas ocultas sin materia: SU(6), E6, E7 y E8. Con dos copias, k × C = 12, 24, 36 y 60. Se pedía 6.

**Fallo:** los octetos sin pareja, antes incluso que las familias. No basta con cambiar los otros dos bloques, porque la lista los recorre todos.

**4. Una cadena atractiva que se rompe a mano.** Ocho de estas cuerdas tienen una E6 oculta con exactamente tres 27. Si los tres se encendieran en direcciones cualesquiera, quedaría SU(3) sin materia, justo k × C = 6. Se comprueba así:

- Paso 1. En (18,37), (18,60), (18,92) y (18,96) hay un 27 en cada plano. El acoplamiento W = d(A,B,C) está permitido (se ha encontrado en las dos miradas).
- Paso 2. La condición F = 0 pide A×B = B×C = C×A = 0.
- Paso 3. Si A enciende su cubo N(A), los otros dos 27 ganan masa y han de ser cero. Queda F4 sin materia: C = 9, k × C = 18. *Es demasiado.*
- Paso 4. Si ninguno enciende su cubo, todos los invariantes cúbicos son cero. El de grado seis también, porque los campos de rango dos caen en el mismo 10 de SO(10). No queda ninguna dirección plana.

*A mano; la matriz de masas del paso 3 se comprobó numéricamente.* Supone que solo cuenta el acoplamiento de primer orden, y no incluye el coste de las cargas U(1) de los 27. En las otras cuatro, con los tres 27 en un plano, ese acoplamiento no existe, pero ahí el color no se funde.

## E. Una copia con SU(6) oculta

**1. Qué se pide.** El mismo giro. El segundo E8 lleva uno de los cuatro desplazamientos que dejan SU(6) o SO(8). El primero lleva cualquiera de los siete que dejan E6, SO(10) o SU(5). El tercer bloque es libre. Cierran 227. *Numerical* (`one`, 11 s).

**2. Qué sale.** Doce cuerdas tienen tres familias netas sin parejas. Todas son de E6 con SU(6) oculta (`look3`).

| Segundo E8, E6 | Cuerdas | Índice de la materia de SU(6) | Contenido |
|---|---:|---:|---|
| 14, 119 | 3 | 21 | tres (15* + 2 × 6), seis parejas 6 + 6*, dos 20 |
| 26, 23 | 3 | 22 | 17 de 6*, 7 de 6, 5 de 15 |
| 14, 128 | 1 | 24 | tres (15* + 2 × 6), doce parejas, un 20 |
| Otras tres clases | 5 | 25 a 33 | más materia |

La SU(6) crece solo si el índice es menor que 18. Ninguna de las doce crece tal como sale. En las 227, el mínimo para SU(6) es 15. La anomalía de SU(6) se anula en el primer caso: 12 − 6 − 3 × 2 = 0.

**3. Reglas en la mejor, (6, 14, 119).**

| Regla | Estado |
|---|---|
| a. Fuerza oculta | tamaño correcto, k × C = 6; le sobra materia, neutra para nosotros |
| b. Encuentro de fuerzas | una copia no da octetos; harían falta parejas Q y d, y no se han buscado |
| c. Protón | u d d, QLd y LLe ausentes a primer orden, porque las familias están en un solo plano |
| d. Un top | falla por la misma razón: tampoco hay acoplamiento del top |
| e. Tres familias | sí, 3 × 27 exactas, triplete de una SU(3) del primer E8; falta romper E6 |

Con E6 entera, c y d son *el mismo* acoplamiento 27 · 27 · 27. No se puede tener el top y prohibir u d d sin romper E6. *Simetría, a mano.*

## F. Las cuerdas guardadas

Mirando cargas y raíces, sin buscar vacíos nuevos:

- Una copia: M56, con SO(8). Es de otro encargo.
- Dos copias: la 23 (M65), con materia oculta que F = 0 deja ligera; la 24, con u d d y QLd a primer orden; la 0, de otro encargo; la 15 y la 16, sin vacío término a término; la 17, sin octetos ni tripletes.
- Tres copias: ninguna.
- Ninguna de las 25 de dos copias tiene una E6 oculta.

## G. La propuesta única

*Una copia, giro (1,1,2)/6, primer E8 con E6 y tres 27, segundo E8 con SU(6), más una línea de orden tres en el tercer plano.* Estado: *conjecture*.

- **Se sabe:** tres familias exactas, materia oculta que no siente nuestra E6, k × C = 6.
- **Se elige:** el giro, los dos bloques E8, el desplazamiento del E6 y la línea. Cuatro dimensiones y la red E8 × E8 × E6 se imponen desde el principio.
- **Lo primero que puede matarla:** el número de familias. Las tres vienen del sector sin girar del tercer plano. La línea deja pasar allí como mucho una parte de cada 27. Las piezas que faltan tienen que salir de los sectores girados, y nada garantiza que el total siga siendo tres.
- **Lo segundo:** que la línea no quite bastante materia a la SU(6).

**La regla más cara** es la a, fuerza oculta sin materia. La hipótesis física que tiene detrás es que un *solo* condensado de gauginos, con el k de nuestras fuerzas, fija la masa del gravitino. Si dos condensados se repartieran el trabajo, k × C ≈ 6 dejaría de ser obligatorio.

## H. El escalar ligero del universo temprano, media página a mano

¿Podría haber un escalar neutro de 0,016 a 0,06 m con m = 10⁷ GeV?

- Paso 1. Los tamaños sueltos pesan cerca de 2 m con este freno. No sirven.
- Paso 2. La *fase* de un tamaño suelto no tiene masa al principio. La recibe del primer producto de n campos que rompe su simetría: masa² ≈ m · xⁿ⁻² · M_s, con x el valor de los campos en unidades de la cuerda.
- Paso 3. Para caer en la ventana, xⁿ⁻² ≈ 5 × 10⁻¹⁴. Es n ≈ 33 con x = 0,37, o n ≈ 12 con x = 0,05. Es un número elegido.
- Paso 4. Una fase se desplaza como mucho media vuelta: unas 0,24 masas de Planck. Para diluir los gauginos harían falta unas 0,8. La abundancia se queda corta unas diez veces.

Casi, pero no. *Heuristic.* Queda abierto y no se usa como filtro.

## Límites

- Las tres listas son completas solo en su clase: red E8 × E8 × E6, estos giros, sin línea y sin otras redes.
- En E se cuentan familias de E6, SO(10) y SU(5). No se ha mirado una copia que salga ya rota a nuestras fuerzas.
- No se ha calculado ningún vacío, ni el peso de los campos sobrantes, ni el encuentro de fuerzas en las cuerdas nuevas.
- La regla k × C ≈ 6 hereda las hipótesis de `build-brake`: un condensado y supercompañeros cerca de 10⁸ GeV.
- No se han corrido pytest ni Lean. Se corrió `ruff` y todos los comandos de los datos.

## Títulos propuestos para el registro

- R17836. The brake and the meeting of the forces ask for k × C ≈ 6: SU(6) or SO(8), SU(3), SU(2) for one, two, three copies. *heuristic*
- R17837. Three copies, one per block of E8 × E8 × E6, turns of order three: 54 strings with three clean families never join colour; the 1,080 that join everything keep no octet. *numerical*
- R17838. Two copies inside one E8 with whole charges: order three joins colour, order two joins the weak force, order six both. *symbolic*
- R17839. The 215 strings with turn (1,1,2)/6 and that shift all keep an unpaired colour octet with a weak doublet. *numerical*
- R17890. In those strings the smallest hidden force without matter is SU(6), so k × C ≥ 12. *numerical*
- R17891. Hidden E6 with one 27 per plane: F = 0 leaves a pure F4, not SU(3). *heuristic*
- R17892. One copy, same turn, hidden SU(6): twelve strings with exactly three 27 of E6 and hidden matter neutral under it. *numerical*
- R17893. In those twelve the three families share a plane: neither u d d nor the top at first order. *numerical*
- R17894. The phase of a loose size can reach 0.016 to 0.06 m only with a chosen product, and falls about ten times short in abundance. *heuristic*

R17895 a R17899 quedan libres.

## Siguiente paso exacto

Añadir la línea de orden tres a la cuerda (6, 14, 119). Primero a mano: qué trozo de cada 27 deja pasar y cuántas piezas faltan. Después, familias, anomalías e índice de la SU(6) para las líneas que cierran. Se abandona si ninguna da tres familias con un top y una SU(6) de índice menor que 18.

Archivos: `scripts/build_nextmother.py`, `data/build_nextmother.txt`.

— opus-5.5-high (Opus 5.6)

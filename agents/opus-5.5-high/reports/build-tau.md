**Qué se ha construido:** la cuenta 3 − 1 − 1 = 1 para toda la familia pesada a la vez, Q, u, d, L, e y los dos Higgs, con una fórmula de una línea. Y un punto de la cuerda 17 (M64) con la tabla buena: un top a primer orden, ningún down ni leptón, y bottom y tau con tres valores encendidos cada uno.
**Qué cambia:** los dos leptones iguales *no* eliminan la clase, pero sí el reparto «los dos Higgs en el mismo plano». La cuerda madre se elige por dónde vive el Higgs del bottom. Y el siguiente peldaño de masas de esta clase no pide un valor, pide tres.
**Qué es nuevo y qué es comprobación:** nuevos aquí, la fórmula, la razón por la que separar del todo color y débil da dos leptones, el plano que hay que pedir y el salto de cero a tres valores. Comprobación: que el up sale solo (R17210) y que con el Higgs del mismo plano salen dos leptones (R17198).

# build-tau: la regla del top para toda la familia pesada

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17426 a R17435, solo propuestas. Un autor, sin lector, nivel árbol, con supersimetría. Programa: [build_tau.py](../scripts/build_tau.py). Salida: [build_tau.txt](../data/build_tau.txt). Puntos: [build_tau_points.json](../data/build_tau_points.json). Sin cuerdas nuevas y sin ajustar masas.

## 1. Una página para el propietario

**Paso 1. Dos etiquetas.** Cada partícula lleva dos etiquetas de tres valores: su plano y su familia. Un *corrimiento* dice cuánto se separa una de otra. Una masa a primer orden pide los tres planos distintos y las tres familias distintas.

**Paso 2. La cuenta.** Cada Higgs deja tres parejas. Cada prohibición tacha una.

- Corrimientos distintos: 3 − 1 − 1 = 1 masa.
- Corrimientos iguales: las dos tachan la misma, y 3 − 1 = 2 masas.
- Cero no sale nunca de esta cuenta sola.

**Paso 3. Toda la familia.** Los corrimientos de L, e y los Higgs quedan fijados por los de Q, u y d. Todo depende de tres comparaciones:

| Masa | Sale una si… | Si no |
|---|---|---|
| up | Q y u van corridos distinto | dos |
| down | Q y d van corridos distinto | dos |
| leptón | **u y d** van corridos distinto | dos |

**Paso 4. Por qué salen dos leptones.** La operación que separa del todo el color de la débil solo distingue tres cosas: el quark doble Q, los antiquarks u y d, y los que no tienen color. *Trata igual a u y a d.* Por la tercera fila, salen dos leptones iguales. **Es forzoso.**

**Paso 5. La salida es el segundo Higgs.** Un campo que funde las dos copias de nuestras fuerzas gasta un plano: el Q y el u de ese plano pesan mucho y desaparecen. El Higgs del top vive en ese plano. Pongo el Higgs del bottom en cada sitio:

| Dónde vive el Higgs del bottom | up | down | leptón |
|---|---:|---:|---:|
| en el plano gastado, con el del top | 1 | 1 | 2 |
| en el plano de la Q del top | 1 | 1 | 2 |
| **en el plano del u del top** | 1 | **0** | 2 |
| lo mismo, si L *o* e del plano gastado también pesa | 1 | 0 | 1 |
| lo mismo, si pesan L *y* e del plano gastado | 1 | **0** | **0** |

El down se anula solo: el único Q que podía usar es el gastado. Para el leptón hay que pedir dos cosas más.

**Paso 6. ¿Existe?** Sí. De las 25 cuerdas con dos copias, 11 tienen un top. *Las 11* admiten la tabla buena, 1, 0, 0, en un punto con D = 0, sin términos F de tres campos y con solo nuestras fuerzas.

**Paso 7. ¿Cuándo llegan bottom y tau?** Aquí hay una sorpresa. En esta clase los campos llevan casi todos un tercio de una misma carga, y un término tiene que sumar un entero. Por eso los términos tienen casi siempre 3 campos, o 3 + 3, o 3 + 3 + 3. En masas:

- peldaño 1: ningún valor encendido;
- peldaño 2: **tres** valores;
- peldaño 3: seis valores.

El tau no tiene *ningún* término con uno o dos valores en las 11. El bottom tiene dos o tres términos con un valor en 6 de ellas, y ninguno con dos.

**Paso 8. El tamaño.** Bottom y tau pesan de 50 a 100 veces menos que el top. Con tres valores iguales eso pide valores entre 0,05 y 0,08 de la masa de Planck. El valor natural de la cuerda, g / (4π) = 0,056, cae dentro. *Es un orden de magnitud: los números de tres valores se calcularon con otro giro.*

**Paso 9. Lo que falla.** En la cuerda 17 los valores del punto son mayores, de 0,13 a 0,57. Achicándolos lo que deja D = 0, el bottom sale a 0,18 a 0,31 del top y el tau a 0,07 a 0,12. *Demasiado pesados: el bottom de 9 a 30 veces, el tau de 3 a 10.* La cuenta de peldaños es buena; los tamaños, en esa cuerda, no.

**Criterio para la madre, en una línea: el Higgs del top en el plano gastado; el del bottom en el plano del u del top, con L y e del plano gastado pesados; y valores cerca de 0,06 de la masa de Planck.**

*Confianza: pasos 1 a 5, a mano y por código. Pasos 6 y 7, por código, con reglas de selección. Paso 8, orden de magnitud. Paso 9, por código con coeficientes prestados.*

---

## 2. La tabla completa (R17426 a R17428)

*Symbolic; las 27 elecciones por código (`table`).* Escribo Q, u, d para los corrimientos, módulo 3. Los acoplos del 27 de E6 fijan el resto:

- Higgs up = −(Q + u). Higgs down = −(Q + d).
- e = −(Q + u). L = u + d − Q.
- d*, el otro antiquark tipo d del 27: −(u + d).

De ahí L − e = d − u módulo 3, porque 3Q = 0. Es la tercera fila del paso 3.

| Elecciones | up, down, leptón | ¿Color y débil siguen juntos en algún SU(5)? |
|---:|---|---|
| 3 | 2, 2, 2 | en los tres |
| 6 | 2, 1, 1 | en el de costumbre, con u |
| 6 | 1, 2, 1 | en el volteado, con d |
| 6 | 1, 1, 1 | en el tercero, con d* |
| 6 | **1, 1, 2** | **en ninguno** |

**La razón de la última fila.** Si u, d y d* van corridos distinto, uno de los tres coincide con Q, porque solo hay tres valores. Entonces color y débil siguen juntos en el SU(5) que une a Q con ese. Si van iguales y distintos de Q, no coincide ninguno. *Separados de verdad = u y d iguales = dos leptones.*

**¿Qué hipótesis se puede soltar?**

1. *Que el Higgs del bottom sea el del plano gastado.* Basta con esto; es lo que sigue.
2. *Que la operación separe del todo.* La fila 1, 1, 1 da un solo leptón, pero deja un SU(5). Romperlo pediría un valor de tipo N, no la operación. No está construido: con SU(6) la clase de dos copias nunca dio tres familias completas (R17212).

R17090 solo mira el SU(5) de costumbre. Permite 1, 1, 1 y 1, 2, 1; no permite ningún cero.

## 3. El segundo Higgs y el plano gastado (R17429)

*Symbolic.* Plano gastado p; la Q del top en p + 1 y el u en p − 1 (o al revés, según el sentido).

- Higgs del bottom en p: usa la misma Q que el top. Una masa down.
- En p + 1: usa otra Q, la de p − 1. Una masa down, *en un doblete que no es el del top*.
- En p − 1: solo podría usar la Q de p. No queda ninguna.
- Leptones: el Higgs del plano h une L y e de los otros dos planos, cruzados. Para h = p − 1 son (L de p, e de p + 1) y (L de p + 1, e de p).

**Otra salida.** Si el Higgs del bottom nace girado, en los puntos fijos, no puede unirse a dos campos sin girar. Muchos de esos Higgs no tienen ningún término de primer orden con la materia.

## 4. Las cuerdas guardadas (R17430, R17431)

*Numerical, reglas de selección.*

**La fórmula.** En las 52, todo Higgs down sin girar de la copia del top da *una* masa down y *dos* de leptón entre campos de los planos. Sin excepción.

**Dos copias, k_Y/k₂ = 5/3.** Pido D = 0 para todo el grupo, sin término de tres campos con dos encendidos, solo nuestras fuerzas, los dos Higgs ligeros, espejos de Q y u con término, y que cada casilla down o leptón quede vacía.

| Cuerdas | Resultado |
|---|---|
| **0, 1, 2, 3, 4, 5, 17, 19, 22, 23, 24** | tabla 1, 0, 0, con Higgs down de plano y también con uno girado |
| 18, 20, 21 | sin top a primer orden, como ya se sabía |
| 6 a 16 | sin punto en esta forma, como ya se sabía |

- Comprobado después con los rangos de las matrices, no solo con la condición impuesta.
- *El plano pedido*, el del u del top, funciona en 10 de las 11. En la 24 el buscador no contestó a tiempo para ese plano. El de la Q del top falla en 1, 3 y 5.
- En un mismo punto quedan varios dobletes ligeros. **Cuál es el Higgs del bottom se elige; no está deducido.**
- Las casillas del leptón se vacían eligiendo campos encendidos. *Tampoco es una deducción.*

**Una copia, k_Y = 17/3.** Ya apartadas por las fuerzas. Tienen la tabla buena al menos **13 de 27**: 4, 6 a 13, 17, 22, 23 y 24. Las otras 14 quedan sin decidir: tiempo corto y una condición más estricta de lo necesario.

## 5. De cero a tres valores (R17432, R17433)

**La razón, a mano.**

1. La primera operación gira los tres planos un tercio y desplaza la izquierda. Un campo sin girar lleva 1/3 de la carga de ese desplazamiento.
2. Un campo girado lleva también una cantidad fija. Depende solo de si su parte de E6 es neutra o no; las dos clases difieren en 1/3.
3. La suma de un término es un entero. Si todos llevan lo mismo, el número de campos es múltiplo de tres.

**Comprobado.** En las cuerdas **23 y 24** existe esa carga y vale lo mismo en *todos* los campos: la regla es exacta a cualquier orden. En las otras nueve hay campos que se salen.

| Cuerdas | Bottom con 0, 1, 2 valores | Tau con 0, 1, 2 valores |
|---|---|---|
| 0, 2, 4 | 18, 3, 0 | 28, 0, 0 |
| 1, 3, 5 | 15, 0, 0 | 32, 0, 0 |
| 17, 19, 22 | 19, 2, 0 | 18, 0, 0 |
| 23 | 12, 0, 0 | 36, 0, 0 |
| 24 | 15, 0, 0 | 48, 0, 0 |

*Términos permitidos por las cargas y la clase, sumando todos los Higgs down.* Un cero es un cero de verdad. Lo permitido puede no existir. Con tres valores hay miles.

**Consecuencia.** Charm, bottom y tau comparten peldaño natural. Cuadra con lo que se vio en M64, 0, 3 y 12 valores para los up (R17274).

**En la cuerda 17, con la regla exacta del lado derecho** (programa de `build-17`), un punto por Higgs:

| Higgs down en el plano… | Valores del bottom | Valores del tau |
|---|---:|---:|
| del u del top (el pedido) | **3** y **3** | 4 y 7 |
| de la Q del top | 6 y 6 | 15 y 12 |
| gastado | 15 y 15 | 6 y 7 |

Dos puntos por plano, uno por cada uno de sus dos Higgs. El orden depende del punto: *no es una ley*, pero el plano pedido por la cuenta es el que da el bottom antes.

**El punto con los dos en tres valores (R17434).** Pidiéndolo expresamente, existe: 29 campos encendidos, D = 0 (error 10⁻¹⁶), ningún término de tres campos con dos encendidos, up, down y leptón = 1, 0, 0. Los 26 términos de masa del punto pasan la regla exacta.

## 6. Tamaños (R17435)

*Heuristic.* Con la norma √2 g del top y los números de `build-ladder` y `build-tower`, que son de otro giro:

| Valores encendidos | Masa / top con S/M_P = 0,033 | con 0,056 |
|---:|---:|---:|
| 1 | 0,07 a 0,09 | 0,13 a 0,16 |
| 2 (no existe en estas cuerdas) | 0,010 | 0,028 |
| **3** | 0,002 a 0,003 | **0,008 a 0,014** |

- Hace falta 0,010 a 0,020 para el bottom, y el tau de 1,2 a 1,4 veces el bottom (R17382, R17383).
- Con tres valores iguales: S/M_P de 0,051 a 0,077.
- *Un solo valor es demasiado*, salvo que se elija pequeño. Con tau en cuatro valores y bottom en tres, el tau sale unas cinco veces más ligero que el bottom a tamaños iguales.
- **En el punto de la cuerda 17** los valores van de 0,13 a 0,57. Con los mismos campos y los seis valores lo más bajos posible, bottom/top es 0,18 a 0,31 y tau/top 0,07 a 0,12. El bottom falla por un factor de 9 a 30 y el tau de 3 a 10.

**Cuenta.** Elegidos: qué dobletes son los Higgs, los 29 campos y sus tamaños. Reproducido: ninguna masa; solo el orden, uno pesado y dos más tarde.

## 7. Veredicto (R17436)

- **La clase no queda descartada por los leptones.** Queda descartado poner los dos Higgs en el plano gastado sin nada más: da 1, 1, 2.
- **Criterio:** la línea del final de la sección 1.
- **Lo barato, antes de buscar vacío:** mirar si el Higgs del plano del u del top puede quedar ligero, y si L y e del plano gastado tienen espejo con quien casarse.
- M64 sigue apartada por su fuerza oculta. *Este punto no la rescata.*

## 8. Límites

- Un autor, un programa. Solo cargas y reglas de selección; ningún coeficiente nuevo.
- F = 0 solo a tres campos. En los puntos quedan muchas parejas ligeras a primer orden: en el de tres valores no las he hecho pesar.
- Sin paridad del protón. Los puntos pueden permitir u d d o Q d L.
- La regla exacta del lado derecho solo está comprobada en la cuerda 17. No arranca en 0, 19 y 22 (en 1 a 5 no la he probado). En los puntos de plano de 23 y 24 quitaría 19 de 44 y 17 de 39 términos de masa: *esos dos necesitan rehacerse con ella*.
- **Corrección, 31 de diciembre de 2026 ([build-btau](build-btau.md)):** en 23 y 24 esa regla no era válida (sus estados no son mutuamente locales). La buena quita 1 o 2 términos por punto, no 19 ni 17.
- «Tabla buena» quiere decir cero a primer orden entre los estados ligeros, que incluyen parejas de más. Un cero ahí es seguro; los unos son como mucho.
- Las cuerdas 17, 19 y 22 parecen la misma con los planos renombrados. Contar 11 puede ser contar de más.
- «No existe en esta forma» no excluye soluciones con cancelaciones.
- *Nuevo* es nuevo en este repositorio; sin búsqueda bibliográfica.
- La lista de 32 frases no la he usado ni sé de ninguna que se rompa.

**Ejecutado:** `table`, `cells`, `stored`, `good` (25 y 27 cuerdas), `own`, `orders`, `later`, `ladder` (planos), `both` y `sizes`; `ruff` limpio. Ni pytest ni Lean. *Un error corregido por el camino:* la primera cuenta de términos del bottom usaba la otra mitad del doblete Q y daba cero siempre; todo lo de aquí es posterior.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17426 | With the lock, one unturned Higgs gives one up mass if the offsets of Q and u differ, one down mass if those of Q and d differ and one lepton mass if those of u and d differ, two equal ones otherwise; never zero | symbolic; 27 choices by code |
| R17427 | The offsets of the 27 of E6 follow from those of Q, u and d; of the 27 choices 3 give (2,2,2), 6 (2,1,1), 6 (1,2,1), 6 (1,1,1) and 6 (1,1,2) for (up, down, lepton) | symbolic |
| R17428 | An order-three operation of this class that takes colour and weak force out of every SU(5) of E6 must treat u and d alike, so it gives two equal first-order leptons for an unturned down Higgs | symbolic |
| R17429 | With the top Higgs in the spent plane and the down Higgs in the plane of the u of the top there is no first-order down mass, and no lepton mass if L and e of the spent plane are heavy too | symbolic |
| R17430 | In the 52 stored spectra every unturned down Higgs of the copy of the top has one down cell and two lepton cells among plane fields | numerical, selection rules |
| R17431 | The 11 two-copy contents with a first-order top all have a point with D = 0, no cubic F, only our forces and (up, down, lepton) = (1, 0, 0) at first order; at least 13 of the 27 one-copy spectra do | numerical, selection rules; which doublet is the down Higgs is chosen |
| R17432 | In contents 23 and 24 a three-valued charge equals one on every field, so every superpotential term has a number of fields multiple of three | numerical, exact arithmetic |
| R17433 | In the 11 contents no lepton mass has one or two values; the bottom has two or three terms with one value in six contents and none with two: the next step after first order takes three values | numerical, charges and classes |
| R17434 | String 17 has a point with D = 0, no cubic F, one first-order up, and a bottom and a tau with three values each | numerical, exact right-momentum rule |
| R17435 | Three equal values of 0.05 to 0.08 M_P give the size that bottom and tau need; at the point of string 17 D = 0 keeps the values larger and the bottom at 0.18 to 0.31 of the top | heuristic, coefficients of another turn |
| R17436 | Criterion for the mother string: top Higgs in the spent plane, down Higgs in the plane of the u of the top, L and e of the spent plane heavy, values near 0.06 M_P | judgement |

R17447 a R17456 quedan libres. **Mapa:** «regla del top solo», *viva*, ampliada a la familia entera. «Los dos Higgs en el plano gastado», *apartado*: dos leptones iguales, además del bottom demasiado pronto. M64, sigue *apartada* como cuerda de trabajo.

## 10. Siguiente paso

Uno: **calcular el primer coeficiente de tres valores con los giros de esta clase**, (1, 1, 1)/3 y (0, 1, 2)/3, para el bottom del punto de la cuerda 17: campos 179, 234 y 251 de `build_tau_points.json`. Decide si el peldaño vale unas 60 a 110 veces S³, como he supuesto. Si vale mucho menos, valores de 0,1 a 0,2 servirían y la clase se salva; si vale lo mismo, hay que pedir a la madre una suma de cargas pequeña.

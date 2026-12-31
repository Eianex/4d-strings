> **Corrección, 31 de diciembre de 2026 ([build-phase3](build-phase3.md)).** El programa con el que se comparó la regla no miraba las copias. Las cuentas «con un escalar» son cotas superiores (R17766), y R17716 queda sustituida. Las prohibiciones siguen en pie. La propuesta del apartado 5 cae a primer orden (R17763).

**Qué se ha construido:** la regla que dice cuándo una partícula de carga suelta (medios o tercios) puede ganar masa con *un solo* escalar. Son dos condiciones que se comprueban a mano: una sobre los tres planos y otra sobre la carga oculta. En diez cuerdas guardadas acierta campo por campo. También una fórmula para el precio en unidades de 1/α.
**Qué elección cambia:** *no hay D20, y el camino sin supercompañeras de D17 a D19 descansa.* En ninguna de las 18 cuerdas con los dieces alineados pesan todos los medios con un escalar. En las cuerdas con supercompañeras la regla sí se cumple casi siempre: allí las cargas sueltas no obligan a masas bajas.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la tabla de etiquetas, el ángulo oculto en una línea, la causa de D19 y la fórmula del precio. Conocido: las reglas de selección, y que estas cargas son obligatorias con una copia de nuestras fuerzas (Schellekens, citado ya en informes anteriores). **Elegido:** qué cuerdas guardadas se miran y ε = 0,17. **Calculado:** todo lo demás. **Estimado:** el tamaño ε de los escalares.

# build-halfcharge: ¿cuándo pesa una carga suelta con un solo escalar?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17714 a R17723, solo propuestas. Un autor, sin lector, nivel árbol salvo las fuerzas (un lazo). Programa: [build_halfcharge.py](../scripts/build_halfcharge.py). Salida: [build_halfcharge.txt](../data/build_halfcharge.txt). Viene de [build-ten](build-ten.md).

## 1. Una página para el propietario

**Paso 1. Por qué importa.** Una cuerda con una sola copia de nuestras fuerzas trae siempre partículas de carga rara, medios o tercios. No se han visto, luego tienen que pesar mucho o estar encerradas. Su masa depende de cuántos escalares hacen falta: con uno pesan 0,17 de la escala de la cuerda, con cuatro unas 200 veces menos.

**Paso 2. Primera condición: los planos.** Cada partícula reparte una unidad entre los tres planos internos. Hay tres maneras:

1. toda en un plano: (1, 0, 0);
2. a partes iguales: (1/3, 1/3, 1/3);
3. desigual: (0, 1/3, 2/3), en cualquier orden.

Una masa junta dos partículas y un escalar, y *la suma tiene que ser (1, 1, 1)*. Dos ejemplos:

- tres iguales del tipo 2: 1/3 + 1/3 + 1/3 = 1 en cada plano. **Vale.**
- tres iguales del tipo 3: 0, 1 y 2. **No vale.**

Por eso dos partículas con la *misma* etiqueta solo pesan con un escalar si son del tipo 2. En los demás casos hacen falta tres o más; nunca bastan dos.

**Paso 3. Segunda condición: la carga oculta.** Toda partícula sin masa tiene longitud² total 2. Si nuestra parte gasta n, la oculta mide 2 − n. El escalar no lleva carga nuestra, así que su parte oculta mide 2 entera. De ahí sale el producto de las dos flechas ocultas: **h₁ · h₂ = n − 1**.

| Partícula | n | h₁ · h₂ |
|---|---|---|
| doblete débil de media carga | 1/2 | −1/2 |
| (4) de SU(4) | 3/4 | −1/4 |
| (6) | 1 | 0: flechas perpendiculares |
| (6, 2, 2) | 2 | nunca con un solo escalar |

**Paso 4. El papel del 2 y del 3.** Un tercio +1/3 se empareja con un −1/3, que vive en otra etiqueta: pasar la primera condición es fácil. Un doblete de media carga es *su propio contrario*. Si todos caen en la misma etiqueta, solo se tienen a sí mismos, y eso falla.

**Paso 5. Por qué D19 y no D17.** En D17, 8 dobletes de media carga están en una etiqueta y 8 en otra que la completa: todos tienen compañero con un escalar. En D19, los 20 izquierdos están en dos etiquetas que no se completan ni entre sí ni consigo mismas: ninguno pesa con uno. *La regla acierta en las diez cuerdas miradas.*

**Paso 6. El precio.** Con ε = 0,17, cada pareja de dobletes débiles sin supercompañeras separa las fuerzas entre 0,12 y 0,18 por cada escalar que necesite. Cada (6) las acerca otro tanto. Con un margen de 1 caben unas 6 a 8 «parejas × escalares». D19 tiene 10 × 4 = 40.

**Paso 7. ¿Hay D20?** No. En las 18 cuerdas con los dieces iguales, siempre queda un grupo de medios solitarios. Las mejores casan tres de cada cuatro. Y aunque todos pesaran con un escalar, D19 fallaría por 2,5.

**Qué decide esto.** Los medios no son el problema en general: lo son cuando caen todos en la misma etiqueta. Este camino descansa con su razón escrita. En el apartado 5 propongo otro objeto para el sitio 1.

## 2. El cálculo

**La tabla de los planos** (simbólico, orden `hand`). En tercios: U1 = (3, 0, 0), t = (1, 1, 1), w1 = (0, 1, 2) y sus giros w2, w3; v1 = (0, 2, 1) y sus giros. Una w y una v son de manos contrarias.

- Cada etiqueta w o v se completa con *seis* de las diez, incluida t. Con sí misma, no.
- t se completa con t y con las seis w y v. No se completa con U.
- U se completa con las otras dos U, y con una w y una v.
- Para el resto, el mínimo es tres, contando que los cambios de cuadro van de tres en tres en cada plano (regla ya usada en build-tie6). Es una cota inferior, no el orden real.
- Dos campos de la división toman el escalar conjugado; la suma es la misma.
- Falta en la tabla la etiqueta de los campos sin giro parecidos a gauginos. Esos piden un escalar con la etiqueta de su pareja.

**La prueba** (numérico, orden `test`). Cuento componentes: un doblete son dos. En cada una pregunto si tiene un compañero con un escalar, y si no, qué condición falla.

| Cuerda | Sueltos | Con un escalar | Fallan los planos | Falla el ángulo | Otro |
|---|---|---|---|---|---|
| D16 | 32 | 0 | 32 | 0 | |
| D17 | 64 | 32 | 0 | 32 | |
| D18 | 96 | 48 | 0 | 48 | |
| D19 | 192 | 114 | 42 | 0 | 36: uno u otro |
| N138 | 310 | 190 | 0 | 120 | |
| N759 | 144 | 102 | 0 | 42 | |
| N153 | 168 | 78 | 54 | 18 | 18 sin pareja |
| S0, S5, S12, con supercompañeras | 540 | 485 | 0 | 44 | 11 sin pareja |

- En las siete sin supercompañeras hay otro programa anterior, y coinciden en todas.
- *Nunca ocurre que las dos condiciones se cumplan y el escalar falte.* En estas diez cuerdas bastan las dos.
- S0, S5 y S12 son tres de las cuerdas de una copia de build-tau, leídas con la hipercarga de costumbre (k_Y = 5/3). No hay segundo programa para ellas.
- Órdenes mayores: en D19 la cota de los planos es 3 y el orden calculado en build-ten para los dobletes izquierdos es 4. La cota no predice el orden, solo lo limita.
- «Con un escalar» quiere decir que existe un compañero. No es el rango de la matriz de masas.

**Las 18 alineadas** (numérico, orden `aligned`, rango con tamaños libres).

- 14 cuerdas del primer bloque: en todas hay de 9 a 18 dobletes izquierdos en la etiqueta w3 o v3, que no se completa consigo misma.
- Las mejores son la 387 (24 de 32 dobletes de cada lado) y la 481 (42 de 56). Ninguna los casa todos.
- Cuatro del segundo bloque: en tres, 24 dobletes derechos sin ninguna masa a primer orden.
- La única dentro de la ventana de las fuerzas, D19, casa 0 de 20 de cada lado.

**El precio** (simbólico, con control por el programa completo de fuerzas). Una partícula de masa M_s ε^k cuesta en 1/α

  k · L · (p débil − p color), con L = ln(1/ε) ÷ 2π

donde p es su coeficiente de un lazo. L vale 0,28 con ε = 0,17; 0,19 con 0,3; 0,15 con 0,4. Esa es la cuenta rápida. La exacta corrige lo que se mueve la incógnita libre:

| Camino | Incógnita libre | Pesos de (Y o derecha, débil, color) |
|---|---|---|
| SU(4) × SU(2) × SU(2), sin (6) ligeros | M_R | 0,21; 0,66; −0,86 |
| lo mismo, con cuatro (6) ligeros | M_R | 0,04; 0,94; −0,98 |
| Modelo Estándar hasta la cuerda | la escala | −0,53; 1,53; −1 |
| con supercompañeras | la escala | −0,71; 1,71; −1 |

En las dos últimas filas, Y va en la normalización 5/3. Precio de *una* pareja por cada escalar, con ε = 0,17:

| Pareja | Sin supercompañeras | Con supercompañeras |
|---|---|---|
| doblete, Y = 0 | +0,29 | +0,48 |
| doblete, Y = 1/6 | +0,28 | +0,47 |
| singlete, Y = 1/2 | −0,03 | −0,06 |
| singlete, Y = 1/3 | −0,01 | −0,03 |
| triplete, Y = 1/6 | −0,20 | −0,30 |
| triplete, Y = 0 | −0,19 | −0,28 |

- *Los singletes sueltos casi no cuestan.* Los dobletes son los caros, y los tripletes los compensan.
- Control: subir los dobletes de D19 de uno a cuatro escalares cuesta 4,9 a 5,5 con la fórmula. El programa completo dio 5,2.
- Dejar libre la escala no exige que coincida con la de la cuerda. Es una condición más, que la fórmula no mira.

## 3. Por qué no hay D20

1. La división alineada cabe en dos bloques de esta red, y sus cuerdas de tres familias son 18 (build-ten).
2. En ninguna pesan todos los medios con un escalar.
3. Solo D19 cae en la ventana de las fuerzas por contenido, y con los medios a primer orden aún fallaría por +2,5, porque sus (6) pesan demasiado.

*No es un teorema.* Vale para esta red, con dos giros de orden tres o con el de orden seis, y con SU(4) × SU(2) × SU(2) salida de SO(10) por la división. La pregunta «un solo up por Higgs» no llega a plantearse.

## 4. Elegido, límites

- Elegido: las diez cuerdas, el tamaño ε y la lectura de costumbre de Y en S0, S5 y S12.
- **M56 y M1 no están probadas.** Usan otra clase de giros y otros programas. La condición del ángulo vale igual en M56 a mano, pero la de los planos habría que escribirla para sus giros.
- Las condiciones son reglas de selección. No calculan el coeficiente.
- Tener un escalar que sirve no dice que esté encendido en el vacío. En las cuerdas con supercompañeras, las condiciones F y una paridad pueden apagarlo.

## 5. El siguiente objeto para el sitio 1 (propuesta a mano)

**La operación de orden tres como origen de la diferencia entre materia y antimateria en las masas de los quarks.** *Confianza: idea por comprobar.*

1. Se mide que las masas de los quarks llevan una fase que distingue materia y antimateria. En nuestros informes casi no se ha construido nada sobre ella.
2. Un giro de orden dos solo da signos, +1 y −1. El de orden tres da los números 1, w y w², con w = un tercio de vuelta, y w no es real.
3. La regla de aquí añade algo concreto. *El único campo girado que puede juntarse con otros dos iguales es el del tipo (1/3, 1/3, 1/3).* Su término φ³ puede clavar la fase de φ en un múltiplo de un tercio de vuelta. Con la operación de orden dos no hay término φ³ de campos girados: hay φ², cuyos mínimos caen en 0 o en un cuarto de vuelta.
4. **Prueba pequeña ya hecha** (numérico, orden `phase`, coeficientes inventados). Pongo quarks y Higgs en los tres puntos fijos. Con los tres tamaños del Higgs iguales y fases de un tercio, *la señal es cero*. Con tamaños desiguales y una fase w, no es cero. Con tamaños desiguales y sin fase, vuelve a ser cero. Luego hacen falta las dos cosas.

Qué se construiría: una cuerda con tres campos t en los tres puntos fijos, su energía con el término φ³, y el vacío que sale. Pregunta decisiva: *¿elige ese vacío tamaños desiguales con fase w?* Si solo da tamaños iguales, la idea cae en una página. El control es la misma cuerda sin el giro de orden tres.

Que tres puntos fijos con fases de un tercio pueden dar una fase calculable es una idea conocida en teoría de campos. Lo digo de memoria: no he abierto ninguna referencia, y habría que buscarla antes de empezar.

## 6. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17714 | One-scalar mass for the two order-three turns: plane momenta of the two fermions and the scalar add to (1,1,1); equal labels close only in the class (1,1,1)/3, otherwise at least three scalars | symbolic |
| R17715 | One-scalar mass: hidden vectors obey h1.h2 = n - 1, with n the norm of the visible weight; half-charged doublet -1/2, SU(4) quartet -1/4, sextet 0, (6,2,2) never | symbolic |
| R17716 | The two conditions reproduce every first-order pairing of the loose fields of D16-D19, N138, N759, N153; no scalar is missing when both hold | numerical |
| R17717 | In three one-copy strings with superpartners read at k_Y = 5/3, 485 of 540 loose fields have a one-scalar partner | numerical |
| R17718 | The half-charged weak doublets of D19 sit in labels U3 and w3 (left), U2 and v2 (right), which close neither with each other nor with themselves | numerical |
| R17719 | None of the 18 aligned three-family strings gives all its half-charged doublets a first-order mass; the best pair three in four | numerical |
| R17720 | Price of n spares at Ms e^k in 1/alpha: n k ln(1/e)/(2 pi) times (weak minus colour coefficient), with weights for each free scale; it matches the full one-loop program | symbolic |
| R17721 | Per scalar at e = 0.17 one half-charged doublet pair costs 0.29 without and 0.48 with superpartners; loose singlets at most 0.06 | numerical |
| R17722 | The road D17-D19 (SU(4) x SU(2) x SU(2) from a division of today's lattice, no superpartners) rests: no D20 in the aligned list | numerical |
| R17723 | Three fixed points of an order-three turn: with equal Higgs sizes and phases of one third the quark CP invariant vanishes; with unequal sizes and one phase it does not (invented coefficients) | numerical |

R17724 y R17760 a R17769 quedan libres.

## 7. Siguiente paso exacto

Una página a mano: la energía de tres campos t en los tres puntos fijos, con todos los términos φ³ que permiten la regla de los planos y la de los puntos fijos, y sus mínimos. Decide si el objeto del apartado 5 se construye o no.

**Mapa**

| Modelo | Estado |
|---|---|
| Camino D17, D18, D19 | *descansa*: medios en etiquetas que no se completan, o fuerzas fuera del margen |
| D19 | en reserva, el más limpio sin supercompañeras |
| D20 | no existe en la lista alineada |
| Fase w en las masas de los quarks | propuesta para el sitio 1 |

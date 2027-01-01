1. **Qué se ha construido.** Un programa cerrado que deja caer la cuerda y busca *todas* las cargas eléctricas posibles en lo que queda. Lo he pasado a cinco cuerdas elegidas y a 56 de la lista que caen.
2. **Qué cambia.** La idea **falla** en las cuatro que importaban (13:3, 73, 112 y 10:4, con las masas exactas que deciden). **Funciona en otra que no mirábamos: 15:2.** Cae y conserva color, fuerza débil y carga, con tres familias. La razón no depende de un número fino: *15:2 no tiene ningún escalar ordinario con color*.
3. **Nuevo:** 15:2; que el espejo obliga al color a caer junto con el Higgs; las masas exactas de 10:4 y 112. **Comprobación:** el programa reencuentra en el origen la carga conocida, k_Y = 5/3.

# build-readafter: dejar que la cuerda caiga, y leer después nuestras fuerzas

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18628, R18629 y R18640 a R18649, solo propuestas. Un autor, sin lector. Datos: `data/build_readafter.txt`. Código: `scripts/build_readafter.py`. *La sección A se subió antes de calcular y no se ha tocado; lo que falló de ella está en la sección 6.*

## Para el propietario, por pasos

**Paso 1. La idea.** Hasta ahora elegíamos en la cuerda dónde estaban el color, la fuerza débil y la carga. Después la cuerda encendía un campo y nos rompía algo. Ahora al revés: primero cae, y luego miramos qué fuerzas quedan.

**Paso 2. Qué hay que buscar.** Hace falta un SU(3), un SU(2) y una carga Y′. Las familias no se pierden al caer, porque un campo encendido solo da masa a parejas que se anulan. Así que basta contar en el punto de partida, con las fuerzas de llegada.

**Paso 3. Es un problema de sumas.** Y′ tiene que dar 1/6 a los dobletes de quarks, −2/3 y 1/3 a los antiquarks, −1/2 a los leptones y 1 al electrón. Y tiene que valer **cero en cada campo encendido**. Cada condición es una ecuación lineal, y el programa recorre todas las ramas sin sortear.

**Paso 4. Las cuatro que importaban dicen no.**

| cuerda | grupo que enciende primero | media de masa² | ¿queda Y′? |
|---|---|---:|---|
| 13:3 | un campo de carga 1, dos con color y un neutro | −0,037 | **no**, el color se rompe |
| 73 | un Higgs y diez campos más | −0,038 | **no**, caen las dos SU(3) |
| 112 | una pareja con color y fuerza débil | −0,018 | **no**, caen las dos SU(3) |
| 10:4 | una pareja de cargas +1 y −1 | −0,073 | **no**, no hay carga de repuesto |

**Paso 5. Dos culpables distintos.**

- *En 13:3 y 10:4, el compañero escalar del electrón derecho.* No siente ni el color ni la fuerza débil, que son las que suben la masa de un escalar. Por eso es de los primeros en caer. En 10:4 la regla aproximada le daba −0,101 y la cuenta exacta da **−0,137**.
- *En 73 y 112, el espejo.* Estas cuerdas tienen dos SU(3) iguales. Queremos que un campo rompa una y la convierta en la fuerza débil. Pero el espejo obliga a que exista **el mismo campo, con la misma masa², para el color**. Al soltar 112, se encienden los dos. *El espejo no elige: rompe las dos.*

**Paso 6. Una que dice sí: 15:2.** Le he hecho la misma pregunta a la lista, y 15:2 destaca. Por qué, en tres pasos:

1. Sus escalares ordinarios son neutros, dobletes de Higgs o medias cargas ocultas. **Con color no hay ninguno.** El color no puede caer primero si no hay nada de color que encender.
2. Con masas exactas, los neutros están en −0,121 y los Higgs en −0,102. Van primero los neutros.
3. Enciende cuatro campos neutros, con media −0,075. Quedan una SU(4) que contiene el color, la fuerza débil, la derecha y la SU(8) oculta. La carga tiene k_Y = 5/3, y sen² = 0,375.

**Paso 7. Qué materia deja ligera.** Tres dobletes de quarks y tres de leptones, *ni uno de más*. Por la derecha sobran parejas: dos de tipo u, dos de tipo e y veinte de tipo d. Las medias cargas están todas bajo SU(8), que las encierra.

**Paso 8. Lo que le falta a 15:2.** Dos cosas.

- *El Higgs sigue siendo negativo.* Va segundo, pero va. Si nada lo frena, la fuerza débil se rompe demasiado arriba.
- *El color es todavía SU(4)*, que trata a los leptones como un cuarto color. Hay cuatro campos que la bajarían a SU(3), pero su masa² es positiva.

**Paso 9. ¿Es suerte?** En general, sí. De 56 cuerdas que caen, 22 conservan una carga. Si reparto las mismas masas al azar, la conservan 19. *La caída no busca nuestras fuerzas.* Por eso 15:2 vale: no por el recuento, sino porque no tiene con qué romper el color.

**Paso 10. La decisión.** Leer después pasa a ser una prueba obligatoria. 15:2 pasa a candidata. Las cuerdas con espejo entre color y débil quedan en mala posición, salvo que aparezca un freno entre los dos campos.

## 1. El método (`symbolic`)

1. **Primer grupo.** El grupo de carga total cero, sin productos de tres ni raíces entre dos encendidos, con la menor masa² media. Programa entero, cerrado. Aparte miro *el campo suelto más negativo*, que es el que manda cuando los campos son pequeños.
2. **Sitios.** Cada pareja SU(3) y SU(2) de lo que queda con neto total de (3,2) igual a ±3.
3. **Carga.** Todas las Y′ con k_Y ≤ 5 que cumplen A3. Búsqueda por ramas, sin sorteo.
4. **Y′ dentro de un SU(2).** La primera versión pedía que Y′ fuera ajena a todas las demás fuerzas. Eso deja fuera el caso corriente en que Y′ contiene parte de la fuerza derecha. La versión final lo permite. *Todas las cifras de arriba son de la versión final.*
5. **Fuerzas mezcladas.** Dos campos del mismo múltiplo pueden dejar una mezcla de dos fuerzas. En 73 queda una: un SU(2) mezcla de tres. Su neto con los quarks es 0. No sirve.

**Control.** En el origen salen las cargas conocidas: k_Y = 5/3 en 13:3, 73, 112 y 10:4.

## 2. Nuestra lista de sitios no es todo (`numerical`)

En el origen hay cargas con tres familias que nuestra lista de sitios no contenía:

| cuerda | k_Y posibles en el origen |
|---|---|
| 73 | 5/3 |
| 112 | 5/3 y 8/3 |
| 13:3 | 5/3, 8/3, 11/3 y 14/3 |
| cuerda 12 de orden seis, versión estricta | 7/3 y 11/3 |

Los valores van de uno en uno porque cada paso añade la parte T₃ de otro SU(2), que suma 1 a k_Y:

    k_Y = 5/3,  5/3 + 1 = 8/3,  5/3 + 2 = 11/3,  5/3 + 3 = 14/3
    sen² = 3/8,  3/11,  3/14,  3/17

Con más k_Y, menos sen². Los valores altos necesitan parejas de más para encajar con lo medido. `heuristic`

**La cuerda 12.** Su grupo propio, −0,0253 por la regla, no deja ningún sitio. Comprobado en la versión estricta; el filtro sin carga ya da cero.

## 3. El espejo, 73 y 112 (`numerical`)

- **73, masas exactas.** El grupo que respeta una SU(3) vale −0,0351. Su gemelo, lo mismo. El que elige la cuerda, −0,0379 (cota −0,041, sin cerrar), toca las dos: peso 0,08 en una, 0,78 en la otra, 0,13 en ambas.
- **Freno.** Dentro de cada grupo no hay freno, a = 0. Entre el grupo y su gemelo, en la orientación hallada, c = 0,086 > 0. *Entre ellos dos ganaría uno solo.* Pero no compiten solos: gana el tercero, que rompe las dos.
- **112, seis masas exactas** (las copias por simetría, iguales). La pareja eléctrica sube de −0,034 a −0,015. Un múltiplo que la regla ponía en 0,000 baja a −0,018: lleva color y fuerza débil a la vez, y pasa a ser el primero.
- **112, el campo suelto.** El más bajo es un triplete de la SU(3) débil, −0,027. Solo, dejaría SU(3) × SU(2) con k_Y = 5/3: justo lo buscado. *Su gemelo, triplete de color, tiene la misma masa².* Bajando con todos los campos, desde cuatro arranques, con Σφ² hasta 0,4 M_s²: se encienden los dos, siempre.

**Frase corta:** para una cuerda con espejo, el Higgs de la fuerza débil grande trae un hermano con color, idéntico.

## 4. La cuerda 10:4 (`numerical`)

| campo | regla | exacta |
|---|---:|---:|
| carga 1, sin color ni débil | −0,101 | **−0,137** |
| con color, carga 2/3 | −0,076 | **−0,111** |
| neutro más negativo | −0,080 | −0,088 |
| su compañero de grupo neutro | −0,004 | −0,012 |
| compañero del cargado | – | −0,010 |

- Cargado: (−0,137 − 0,010) ÷ 2 = **−0,073**. Neutro: (−0,088 − 0,012) ÷ 2 = −0,050.
- He calculado 38 de sus 194 escalares ordinarios. Si los que faltan bajaran 0,05, el mayor error visto, el mejor neutro llegaría a −0,0727. *Sigue ganando el cargado, por poco.*
- Con la regla sola habría dicho «sí». **La regla falla justo en los singletes: los da demasiado altos.** Van tres: −0,118 a −0,168, −0,101 a −0,137 y, en 15:2, −0,084 a −0,121.

## 5. Las demás cuerdas de dos operaciones (`numerical`, masas por la regla)

Miradas: 108 de las 444 de la lista, todas con candado. Quitando espejos son 61, y 56 tienen un grupo que baja.

| de 56 | conservan una carga con tres familias |
|---|---:|
| tras su primer grupo | 22 |
| tras las mismas masas repartidas al azar | 19 |
| tras encender solo el campo más negativo | 48 |
| tras las dos pruebas | 20 |

- **22 contra 19 es lo mismo.** La caída no tiene preferencia por nuestras fuerzas.
- Seis búsquedas se cortaron. En 19 cuerdas queda alguna fuerza mezclada; en 17 de ellas no hay carga, y *esas mezclas no las he mirado*. El 22 puede subir.
- **Las de tipo SU(5)** (0:0, 2:0, 3:1): la carga vive dentro de SU(5). Ningún campo que respete Y′ puede romper SU(5), como ya decía R1864. Se quedan atascadas.
- **Los escalares de la división** que arrastra el primer grupo, en las ocho que no son de ese tipo:

| cuerda | arrastra | con carga o color |
|---|---:|---|
| **15:2** | 48 | **ninguno** |
| **19:5** | 64 | **ninguno** |
| **13:4** | 0 | – |
| 7:6, 10:1, 11:2, 13:2 | 52 a 112 | sí |
| 13:3 | 0 | falla antes, con masas exactas |

## 6. La cuerda 15:2

En el origen: SU(4) × SU(4) × SU(8) × SU(2) × SU(2). Una SU(4) lleva el color. La otra se parte al caer, y de ella salen las dos SU(2) ocultas.

**Masas exactas de un lazo** (`numerical`; 16 de sus 54 múltiplos, contando copias por simetría):

| campo | regla | exacta |
|---|---:|---:|
| ocho neutros | −0,084 | **−0,1206** |
| dobletes de Higgs, los más bajos | −0,076 | **−0,1018** |
| neutro del grupo, sexteto oculto | −0,062 | −0,063 |
| su compañero, sexteto oculto | −0,023 | +0,005 |
| media carga bajo SU(8) | +0,052 | no calculada |
| **con color, ordinarios** | **no hay** | **no hay** |
| con color, de la división | +0,039 | no calculada |

**El orden, con ellas** (programa cerrado):

1. Cuatro neutros: **−0,0746**. Dejan k_Y = 5/3 y tres familias.
2. El mejor grupo con un Higgs: −0,0709. Pierde por 0,0038; el error de la integral es 0,0005.
3. El segundo grupo neutro, −0,0746, tampoco toca nada nuestro. Con los dos encendidos siguen el color, la débil y la carga.

**El campo suelto más bajo** es también neutro. *Es la primera cuerda que pasa las dos pruebas con masas exactas en los campos que deciden.*

**El color está protegido dos veces.** No hay escalares ordinarios con color. Y a los de la división el propio grupo les *sube* la masa² en el árbol, +0,12 Σφ². No depende del error de la regla en lo ordinario.

**Lo que queda ligero** (copias, antes → después del primer grupo):

| | antes | después | sobra |
|---|---:|---:|---|
| doblete de quarks (3,2) 1/6, y su opuesto | 5 y 2 | **3 y 0** | nada |
| leptones (1,2) −1/2, y su opuesto | 5 y 2 | **3 y 0** | nada |
| u derecho, y su opuesto | 5 y 2 | 5 y 2 | 2 parejas |
| e derecho, y su opuesto | 5 y 2 | 5 y 2 | 2 parejas |
| d derecho, y su opuesto | 31 y 28 | 23 y 20 | 20 parejas |
| medias cargas bajo SU(8), cada signo | 56 | 24 | todas confinadas |

**¿Un solo quark pesado?** No lo sé. Hay cuatro componentes de Higgs con producto Q u H, y cada una da *dos* productos por color, no uno. Uno puede ser de una copia que luego pesa. Sin mirar.

**La carga y el candado.** k_Y = 5/3, sen² = 0,375 a la escala de la cuerda. De 984 estados, 288 tienen carga fuera de la red. Los 288 están bajo SU(8).

**Lo que no está resuelto:**

- **El Higgs.** Sigue en −0,10 y los neutros no lo frenan en el árbol. Si nada lo sube, la fuerza débil se rompe a la escala de la cuerda. *Es su problema principal.*
- **SU(4) → SU(3).** Hay cuatro escalares neutros de la división que lo harían. Están en +0,039 y el primer grupo los sube. Falta quien los encienda.
- **Dónde para.** El grupo arrastra 48 escalares neutros de la división. En el árbol bajan con −0,41 Σφ² contra +0,023: desde Σφ² ≈ 0,06 M_s².

## 7. Qué falló de la sección A

- **A8.** Esperaba que el grupo de −0,035 de la 73 sirviera. No sirve: el SU(2) que queda no es el de los quarks.
- **A9.** El choque de un grupo con su gemelo no decide. Gana un tercero que rompe las dos.

## 8. Límites

- Un lazo en el punto sin campos. Dice quién va primero, no dónde para.
- La tabla de 56 usa la regla, que falla hasta 0,05 y siempre en contra de los singletes. *Hay que leerla como lista de dónde mirar.*
- «Las copias, iguales»: di la misma masa exacta a los múltiplos con la misma regla, el mismo tamaño y la misma traza. En 73 está comprobado con el gemelo; en 112 y 15:2, en los dos o tres casos que calculé.
- k_Y hasta 5. Y′ ajena a las fuerzas enteras mayores que SU(2). Las mezclas de fuerzas, miradas solo en 73.
- No he mirado 336 cuerdas de las 444.

**Elegido:** la cuerda, entre 61. **Reproducido:** nada nuevo medido. Tres familias era el filtro de la lista.

*Un fallo mío corregido.* La primera búsqueda redondeaba los valores y perdía cargas buenas. Lo vi porque en 13:3 desaparecía la conocida. Todo lo que se cita de 13:3, 112, 10:4 y las 56 está repetido. De 73 y la cuerda 12 no hace falta: tras caer no tienen ningún sitio, ni con carga ni sin ella.

**Comprobación del 1 de enero, por aviso de build-exact24.** Esa entrega vio que el programa no encontraba la Y conocida en el origen de N0 y N34.

- *Causa.* Usó la versión anterior al arreglo del redondeo (b7e78272). Con ella reproduzco sus dos ceros, en 4 de 4 ordenaciones. Con la corregida, la Y conocida sale en las dos, en 6 de 6. `numerical`
- *Los negativos de aquí siguen en pie.* Repetí cada caída con otras proyecciones y otro orden de los estados. En 13:3 y 73, y en las 34 de las 56 que no conservan carga, **no queda ningún sitio con tres familias**: eso es un recuento, no usa el problema lineal. `numerical`
- Solo la 10:4 depende de la búsqueda: un sitio, sin Y′ hasta k_Y = 5. Sale igual en 4 de 4, con búsqueda completa. `numerical`
- La 112 conserva una carga con parte en un SU(2), como ya decía la tabla. Sale en 4 de 4.
- *Límite nuevo.* En cuerdas con muchas clases la búsqueda llega a su tope de 4000 ramas. Entonces avisa («search cut») y no cuenta como un cero. Pasa en el origen de algunas.
- *Prueba amplia.* En cuerdas de las tres listas, en el origen y tras la caída neutra, la Y conocida sale en 275 de 306; en las otras 31 el programa avisa de que se cortó. **Ninguna se pierde en silencio.** `numerical`
- La prueba queda en el programa: `control` exige la Y conocida en el origen y tras el grupo neutro; `sure` repite los negativos.

## 9. Títulos propuestos

- **R18628** Las cargas con tres familias tras encender un grupo son las soluciones de un sistema lineal con las cargas netas del origen y Y′ · p = 0. `symbolic`
- **R18629** Tras su primer grupo, 13:3, 73 y 112 no tienen ningún SU(3) × SU(2) con tres familias netas. `numerical`
- **R18640** En 10:4 el primer grupo es una pareja de cargas ±1, −0,073, contra −0,050 de los neutros; no queda Y′ con k_Y ≤ 5. `numerical`; 38 de 194 escalares exactos
- **R18641** En 112 los tripletes de las dos SU(3) tienen la misma masa², −0,027, y la bajada enciende los dos hasta Σφ² = 0,4. `numerical`
- **R18642** En 73 el mejor grupo que respeta una SU(3) vale −0,0351 y hay otro, que rompe las dos, con −0,0379. `numerical`
- **R18643** 15:2 no tiene escalares ordinarios con color. `numerical`, lista completa
- **R18644** 15:2 enciende primero cuatro neutros, −0,0746, contra −0,0709 del mejor grupo con Higgs, y conserva una carga con tres familias y k_Y = 5/3. `numerical`; 16 de 54 múltiplos exactos
- **R18645** Tras ese grupo quedan tres (3,2) y tres (1,2) de leptones sin parejas opuestas. `numerical`, productos de tres con coeficientes sorteados
- **R18646** De 56 cuerdas que caen, 22 conservan una carga con tres familias; con las masas repartidas al azar, 19. `numerical`, regla
- **R18647** La regla de signos da demasiado altos los singletes más negativos: 0,050, 0,035 y 0,036 en 13:3, 10:4 y 15:2. `numerical`

R18648 y R18649 quedan libres.

## 10. Siguiente paso exacto

En 15:2, con los cuatro neutros encendidos a Σφ² = 0,05 y 0,1 M_s²: **la masa² del Higgs**. Es lo que decide si la fuerza débil sobrevive. Junto a eso, las masas exactas de los 38 múltiplos que faltan y de los de la división, sobre todo los cuatro neutros que rompen SU(4). Después, lo mismo con 19:5 y 13:4, que tampoco arrastran nada nuestro.

## 11. Líneas para el mapa

- **15:2** · candidata nueva · no tiene escalares ordinarios con color; cae por neutros y conserva la carga; falta frenar el Higgs y romper SU(4)
- 10:4 · descartada como vacío propio · enciende primero el compañero del electrón derecho, −0,137
- 112 · descartada como vacío propio · el espejo enciende color y débil a la vez
- 73 · descartada como vacío propio · su primer grupo rompe las dos SU(3)
- 13:3 · sigue descartada · tras caer no queda ningún SU(3) con familias
- 19:5 y 13:4 · por mirar · con la regla, conservan la carga y no arrastran nada nuestro

## A. A mano, antes de calcular

**A1. Qué queda tras la caída.** El primer grupo enciende campos de cargas p₁, …, pₙ con suma pesada cero. Las fuerzas que quedan son:

- las raíces r con r · pᵢ = 0 para todo i. Hay una excepción: dos campos encendidos del mismo múltiplo pueden dejar además una mezcla de dos fuerzas; la marco aparte;
- las direcciones U(1), Y, con Y · pᵢ = 0. Una de ellas, la de traza no nula, la quita el axión: Y · t = 0, con t la suma de las cargas de todos los fermiones zurdos. `symbolic`

**A2. El contenido neto no cambia.** Un campo encendido solo da masa a parejas que juntas son neutras bajo lo que queda. El número neto de cada representación de lo que queda es el mismo antes y después. *Basta contar en el origen*, con las fuerzas de después. `symbolic`

**A3. El problema lineal.** Elijo un SU(3) y un SU(2) de los que quedan. Cada fermión tiene una carga w fuera de ellos, y cada clase w un número neto m(w). Y′ ha de cumplir:

    (3,2):  neto 3 con Y′ = 1/6, y cero con cualquier otro valor
    (3̄,1):  neto 3 con −2/3, neto 3 con 1/3, y cero con otro
    (1,2):  neto 3 con −1/2, y cero con otro
    (1,1):  neto 3 con 1, y cero con otro valor no nulo
    Y′ · pᵢ = 0,   Y′ · t = 0

Cada condición es lineal en Y′ una vez dicho qué clase recibe qué valor, o con qué clase contraria se cancela. Las opciones son finitas: se cierra por ramas. *No hay que sortear nada.*

**A4. Un filtro sin Y′.** El total neto de (3,2) no depende de Y′. Si no es ±3, no hay nada que buscar. Como los encendidos no cambian los netos, **ese filtro se decide en el origen, para cada pareja SU(3) y SU(2)**. Es la prueba en una línea que podía matar la idea.

**A5. Las anomalías salen solas.** Las cuatro anomalías mixtas de un U(1) son iguales entre sí, y proporcionales a Y′ · t. Con Y′ · t = 0 son cero. La cúbica también. `literature` en el mecanismo general; aquí la compruebo en cada Y′ hallado.

**A6. ¿Nuestra lista de sitios es todo?** No. Nuestra lista pide una cadena de raíces a, b, x, c dentro de *un solo bloque*, con V · x = 1/2. Eso fuerza la dirección de SU(5): k_Y = 5/3. El problema de A3 permite que Y′ tenga parte en los otros bloques, o que el color y la débil estén en bloques distintos. Entonces k_Y = 2 |Y′|² es otro. Cota de abajo: un electrón derecho tiene p² ≤ 2 y Y′ · p = 1, luego **k_Y ≥ 1**.

**A7. Qué hace k_Y.** A la escala de la cuerda, sen² del ángulo débil = 1/(1 + k_Y):

| k_Y | sen² |
|---:|---:|
| 1 | 0,500 |
| 5/3 | 0,375 |
| 7/3 | 0,300 |
| 3 | 0,250 |

Con solo el contenido del Modelo Estándar, las tres fuerzas medidas se acercan entre 10¹⁶ y 10¹⁷ GeV para k_Y algo menor que 5/3, entre 1,2 y 1,4. Con parejas de más, otros valores pueden valer. `heuristic`

**A8. La cuerda 73, antes de mirar.** Su simetría cambia el color por la débil grande, las dos SU(3). Si el primer grupo rompe una y deja la otra, da igual cuál: la entera se llama color y la rota deja el SU(2) débil. *Un grupo sin nada de una de las dos SU(3) no rompe nuestro color: lo elige.* Espero que el grupo de −0,035 sirva, con la Y de siempre o con su gemela. El de −0,038 lleva peso en las dos SU(3). Si las rompe a las dos, no queda SU(3) nuestra, y solo podría servir otra.

**A9. El choque del espejo.** Sea h el grupo y h′ su gemelo, con la misma masa² −m. Energía: −m(X + X′) + a(X² + X′²) + c X X′. Si c > 2a gana uno solo; si c < 2a, los dos a la vez. En grupos sin freno, a = 0: *gana uno solo si c > 0.* `symbolic`

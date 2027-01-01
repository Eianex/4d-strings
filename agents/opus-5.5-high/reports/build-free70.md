# build-free70: la cuerda 70 no llega a nuestras fuerzas; la 34 pone al top con el bottom

- **Qué se ha construido:** el argumento que cierra la 70, la regla que dice con quién se empareja el bottom del top, y direcciones de la cuerda 34 con D = 0 y F = 0 que la cumplen.
- **Qué cambia:** la *70 se aparta*: su SU(6) no se puede romper. N24 también pierde: no puede tener a la vez charm y el top con el bottom. La **34** pasa a ser la cuerda para el cálculo siguiente, a nivel árbol.
- **Nuevo:** la regla de los dos gemelos ligeros, la carga que lo impide en N24 y la dirección de la 34. **Comprobación:** el argumento de la 70 es el de la 4:1, aplicado a otra lista de campos.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18693 a R18699 y R18710 a R18714, solo propuestas. Un autor, sin lector; nivel árbol salvo donde se dice. Las partes A y B se escribieron a mano y se subieron antes de buscar direcciones (d8c94d71); después solo he añadido en A3 los valores de X.

La 70 es de la lista de las 115 (red E8 + E8 + E6). La 34, la 30, la 26 y N24 son de la lista de build-freeweak (red N(E6⁴) menos una SU(3)).

## Para el propietario, por pasos

**Paso 1. La pregunta.** La cuerda 70 era la única en la que, con masas exactas, se enciende primero un campo neutro. Pero su color está dentro de una fuerza mayor, SU(6). ¿Puede romperse hasta la nuestra?

**Paso 2. No puede.** Para romper SU(6) hacen falta campos que tiren en sentidos opuestos, y que se equilibren. La 70 tiene tres campos capaces, y los tres tiran *hacia el mismo lado*. No hay equilibrio posible. Su color está a salvo porque está encerrado.

**Paso 3. La segunda pregunta.** En N24 el top salía emparejado con el strange. En la naturaleza va con el bottom en el 99,9 % de los casos. ¿Por qué se cruzaban?

**Paso 4. La regla.** Cada Higgs H_d tiene un gemelo con color, un quark d. Llamo F a la pareja de gemelos. Para que el quark doble Q del top tenga también su bottom:

- hace falta un F que ponga el bottom;
- hace falta *otro* F distinto que ponga el Higgs;
- los dos tienen que quedar ligeros.

La operación de la cuerda fija cuáles dos valen: los números de sus cajones deben sumar 12 con el de Q.

**Paso 5. N24 no lo cumple.** Solo valen dos F, el 0 y el 1. Se pueden dejar libres, y entonces el top va con el bottom si el Higgs es el gemelo número 0. Pero se pierde el charm. Los campos que dan masa al charm llevan una carga que solo compensan cuatro campos, y esos cuatro hacen pesado al F número 1.

**Paso 6. La 34 sí.** Para la Q de su top valen tres parejas de F, no una. Con 11 campos encendidos, un solo H_u y un solo H_d:

| | tercera | segunda | primera |
|---|---:|---:|---:|
| arriba | top 1 | charm e | 0 |
| abajo | bottom 1 | strange e | 0 |

El top va con el bottom y el charm con el strange. Es el orden de la naturaleza. e es el tamaño de los campos encendidos.

**Paso 7. Lo que falta en la 34.**

- Sobran dos parejas d, una pareja L y un H_u.
- Con ese Higgs el tau sale a orden e, y el muon no sale. Con un H_d mezcla de dos salen los dos, iguales en orden.
- Un escalar con color, gemelo de la Q del top, es *negativo* en el origen: −0,046. Es el peligro más serio.

**Paso 8. Qué decisión permite tomar.** Apartar la 70. Poner la 34 por delante de N24. Antes de gastar más en ella, integrar la masa exacta de ese escalar.

## A. La 70: a mano

**A1. Sus fuerzas en el origen.** SU(6) con el color dentro, SU(2) débil, dos SU(2) más, SU(8) que confina y siete U(1). La fuerza derecha no va aparte: está *dentro de SU(6)*. Romper una es romper la otra.

**A2. Quién siente SU(6).** Contando campos quirales pares (`numerical`):

| campo de SU(6) | carga débil | cuántos | componentes neutras para nosotros |
|---|---|---:|---:|
| **15** | no | 3: plano 2, cajón 2, cajón 4 | 2 cada uno |
| 6 o su conjugado | doblete | 7 | 0: rompen la débil |
| conjugado de 15, o 20 | | **0** | |

Los 64 escalares impares son dobletes débiles. Tampoco sirven.

**A3. El argumento.** Es el que cerró la 4:1.

1. SU(6) tiene el generador X = diag(1, 1, 1, −1, −1, −1): los tres primeros índices son el color.
2. El 15 es un par de índices distintos. Una componente sin color tiene los dos entre los tres últimos: X = −2 (o +2, según el signo que se dé a X).
3. Los tres campos son 15, ninguno conjugado. *Todas* las componentes neutras tienen el mismo X. El programa da +2 en las seis, y 0 en los otros 107 campos neutros.
4. D = 0 pide que la suma de X por φ² sea cero. Una suma de términos del mismo signo solo es cero si todos son cero.

**Ningún conjunto de campos ordinarios ni impares rompe SU(6) con D = 0 sin romper la fuerza débil.** `symbolic`, con la lista de A2 contada por código.

La 70 cae en la trampa de la 4:1: su color está a salvo *porque* está encerrado. El contenido y el solape top-bottom de la 70 no se calculan.

## B. ¿Por qué se cruzan las familias en N24? A mano

**B1. El número de cajón se suma.** La operación tiene orden doce. Cada campo nace en un cajón k, y en un producto de tres los cajones suman 0 o 12. Los campos quirales están en los cajones 0, 2, 4 y 6. Los del cajón 0 llevan además un plano: 1, 2 o 3. Solo hay cuatro formas:

| producto | condición |
|---|---|
| 0 + 0 + 0 | los tres planos, *distintos* |
| 0 + 6 + 6 | el del cajón 0 tiene que ser del *plano 3* |
| 2 + 4 + 6 | |
| 4 + 4 + 4 | |

¿Por qué el plano 3? Seis veces el giro (1, 7, 4)/12 es (½, ½, 0): el plano 3 es el único que no gira en el cajón 6. `symbolic`

**B2. El top y el bottom de la misma Q.** El top es Q · u · H_u. El bottom es Q · d · H_d. Según dónde nazca la Q del top:

| Q del top | el bottom pide que d y H_d estén en |
|---|---|
| plano 1 o plano 2 | los otros dos planos |
| plano 3 | los planos 1 y 2, o **los dos en el cajón 6** |
| cajón 6 | uno en el plano 3 y otro en el 6, o uno en el 2 y otro en el 4 |
| cajón 4 | los dos en el 4, o uno en el 2 y otro en el 6 |
| cajón 2 | uno en el 4 y otro en el 6 |

**B3. La ley de los gemelos añade otra condición.** Cada H_d es el gemelo de un d. Los dos juntos forman algo con cinco componentes, F = (d, H_d). El producto es antisimétrico:

Q · (d_i H_j − d_j H_i), con *i distinto de j*.

Entonces un solo F no basta. **Hacen falta dos F distintos, i y j, y los dos ligeros**: d_i es el bottom y H_j es el Higgs.

**B4. Lo que pasó en N24.** La Q del top es del plano 3. No hay F en los planos. Hay exactamente dos en el cajón 6: los números 0 y 1. El bottom del top necesita *los dos*. Mi dirección casó el 1 con una pareja de más. Con eso el término murió, y el bottom lo dio la Q del cajón 4.

*No lo prohíbe el giro: lo decidí yo al elegir a quién casar.* En build-vac24 pedí casar más parejas, y nunca pedí dejar libres la 0 y la 1.

**B5. Condición de paso, escrita antes de mirar.** Una dirección pasa si:

1. queda un H_u ligero que da un solo top a orden 1, con una Q concreta;
2. esa misma Q tiene un producto de tres con dos F distintos, i y j, que quedan ligeros los dos;
3. con *un solo* H_d, el solape entre el doblete del top y el del bottom es 1 salvo correcciones de orden e. Medido: 0,999.

Si 3 falla, la dirección cae aunque las masas salgan bien.

**B6. Apuestas.**

- N24 tiene una dirección que pasa: los F números 0 y 1 libres.
- En el origen, el H_d número 1 es el más bajo de los once (−0,055 por la regla). Sería también el preferido por las masas.
- La 34 tiene tres parejas (i, j) para la Q del top, todas del tipo 2 + 4 + 6. Es la que más margen tiene.

## C. N24: charm o bottom, no los dos

**C1. Dejar libres F0 y F1.** Pido que ningún producto les dé masa, y que se casen las dos Q.

| | casadas | quedan de más | arriba | top con bottom, con un H_d de los dos |
|---|---:|---|---|---|
| sin pedir charm | 8 como máximo | 4 d, 3 L | 1, nada, nada | con H_d 0, sí; con H_d 1, salen dos bottom de orden 1 |
| pidiendo charm a un campo | | **no existe** | | |

- El 8 es el máximo con productos de hasta cuatro campos. En build-vac24 eran 13: *dejar libres los dos gemelos cuesta cinco parejas*.
- «No existe» está demostrado por el programa, con F = 0 sin cancelaciones y productos de hasta cuatro. También si solo prohíbo los productos de tres que casan F0 y F1. `numerical`

**C2. La razón, en una carga.** Hay una combinación X de las U(1) con estos valores:

| campos | X |
|---|---:|
| los cuatro del charm (143, 144, 164, 191) | +1 |
| **23, 24, 27, 28**: los que casan F1 | −1 |
| 130 y 131 | −2 |
| 236 a 239 y 254 a 257 | −1 |
| el resto | 0 o positivo |

1. D = 0 pide que la suma de X por φ² sea cero. Si se enciende un campo del charm, hace falta uno negativo.
2. Los de las filas tercera y cuarta chocan con 75, 76 o con el propio campo del charm: dan F distinto de cero. Y 75 y 76 son los que casan las dos Q.
3. Quedan solo los cuatro que matan F1.

Un producto más largo que dé masa al charm lleva también X = +1 en total. *Con F1 libre y las dos Q casadas, el charm no tiene masa a ningún orden en los campos.* `numerical`, con las prohibiciones contadas hasta cuatro escalares y sin cancelaciones entre productos.

**No mirado:** dejar una pareja Q sin casar. El programa no decidió en su tiempo.

## D. La regla en las ocho cuerdas

Productos de tres, con cada H_u. Comando `pairs`. `numerical`

| cuerda | H_u | Q del top | parejas de F para su bottom | tops con ese H_u |
|---|---|---|---|---:|
| **34** | 2 (cajón 6) | 1, cajón 6 | **tres**: (0, 6), (4, 8), (5, 7), cajones 4 + 2 | 1 |
| **34** | 3 (cajón 4) | 1, cajón 6 | las mismas tres | 1 |
| 30 | 2 (cajón 4) | 3, cajón 4 | una: (1, 10), cajones 6 + 2 | 1 |
| 26 | 3 (cajón 2) | 4, cajón 4 | una: (4, 5), cajones 4 + 4 | 1 |
| 26 | 4 (cajón 2) | 3, cajón 4 | una: (4, 6), cajones 4 + 4 | 1 |
| 26 | 0 y 1 | 1, cajón 4 | ninguna | 1 |
| N24 | 0 (plano 2) | 1, plano 3 | una: (0, 1), cajones 6 + 6 | 1 |
| 6 | 1 (cajón 6) | 2 y 3 | una cada una | 2 |
| 8 y 5 | 1 (cajón 6) | 2 y 3 | **ninguna** | 2 |
| 0 | | sin top de tres campos | | 0 |

Todas las parejas cumplen las sumas de B1. Segunda prueba, direcciones con los dos F libres, las Q casadas y charm a un campo:

| cuerda | resultado |
|---|---|
| **34, con H_u 3** | sí, con cada una de las tres parejas |
| 30 | con charm, *no existe*; sin charm, sí |
| 26, con H_u 3 o 4 | no hay ningún producto de charm con un solo campo |
| N24 | con charm, no existe |

**Criterio para elegir cuerda,** en orden:

1. hay un H_u con un solo top de tres campos;
2. la Q de ese top tiene al menos dos parejas distintas de F;
3. los campos del charm pueden encenderse sin casar esos F.

De las ocho solo la 34 cumple los tres.

## E. La dirección de la 34

`0, 3, 12, 14, 40, 102, 105, 155, 187, 202, 226`. Once campos, D = 0, F = 0 con todos los productos de hasta seis escalares y el candado entero. `numerical`

**Lo que queda:** tres Q, tres u, tres e; d 5 − 2; L 4 − 1; H_u 1 y 3; H_d 0, 1, 3, 5 y 7. El programa casa 8 parejas de 9, y no hay más con productos de hasta cuatro.

**Masas.** Un tamaño común e; acoplos al azar entre 1/2 y 3/2; dos elecciones. Un solo H_u, el 3, y un solo H_d:

| H_d | arriba | abajo | leptones | V |
|---|---|---|---|---|
| **5** | 1, e, nada | **1, e, nada** | e, nada, nada | top–bottom 1, charm–strange 1 |
| 7 | 1, e, nada | 1, nada, nada | e, nada, nada | top–bottom 1 |
| 5 + 7 | 1, e, nada | 1, e, nada | e, e, nada | top–bottom 1, charm–strange 1 |
| 7 + 3 | 1, e, nada | 1, nada, nada | e, nada, nada | top–bottom 0,98 a 0,999; charm–bottom de orden e |

- **La condición de paso se cumple**: el solape top–bottom es 1 con un solo H_d.
- Con H_d 5 puro, charm–bottom es cero. Una parte de H_d 3 lo hace de orden e. Medido, unas cuatro centésimas: compatible en orden, *sin ajustar nada*.
- En otra de las direcciones, con 12 campos, sale lo mismo.
- La primera familia no tiene masa hasta siete campos.
- H_d 5 + 7 es una elección mía. Nada calculado dice que el Higgs ligero sea esa mezcla.

**Signos en el origen, con la regla.** Margen 0,017 y fallos sueltos de 0,04, en g²M_s²:

| escalar | gemelo de | masa² |
|---|---|---|
| tipo u | Q del plano 3, del cajón 6 y de los otros dos | +0,021; **−0,046**; +0,006 y +0,008 |
| tipo Q | los tres u | +0,021, +0,020, +0,008 |
| tipo d | las L | de +0,004 a +0,042 |
| H_u 0 y H_u 3 | | −0,059 y +0,021 |
| H_d 3, 5 y 7 | | −0,035, +0,013 y 0,000 |
| neutro más bajo | | −0,083 |

- **El −0,046 es el gemelo de la Q del top**, que tiene que quedar ligera. Está casi tres márgenes por debajo de cero. Si la masa exacta lo confirma y los campos encendidos no lo levantan, la 34 rompe el color.
- El neutro más bajo gana a ese escalar y al Higgs más bajo. Con cargas a cero puede cambiar; lo decide build-exact24, que aún no ha publicado resultado.
- La masa² media de los once campos es +0,004. *La dirección no cae sola desde el origen.*

**Tamaños.** El primer escalar impar se hace negativo con suma de φ² = 0,89 M_s² en la dirección de 11 campos. En la de 12 campos, 0,058. El 0,13 buscado cabe en la primera. `numerical`, con la regla.

## F. Las otras cuerdas con el color en SU(6)

En las 115, el color está en una SU(6) en 63 sitios. En **55** los campos ordinarios con D = 0 no la llevan a SU(3). En 8 sí: 24, 25, 84, 85, 92, 93, 113 y 114. Es la columna «left_by_D» de build-twelve, leída ahora.

Comprobado en la 24 de las 115: tiene cuatro campos 15 y uno conjugado, y X toma los dos signos. `numerical`

Pero en esas ocho la regla pone delante un grupo con carga nuestra, −0,017 contra −0,007 (build-noswap). La diferencia es de 1,2 errores típicos: *probablemente fallan, sin decidir*. Es la misma lección que en build-coloursafe: el color seguro y el color que se puede liberar casi se excluyen.

## G. Apuestas de B6

| apuesta | resultado |
|---|---|
| N24 tiene una dirección que pasa | **a medias**: pasa el bottom, pero pierde el charm |
| el H_d número 1 de N24 es el más bajo de los once | sí, por la regla, pero da dos bottom iguales; el que sirve es el número 0 (+0,004) |
| la 34 es la que más margen tiene | sí: es la única que pasa |

## H. Límites

- F = 0 sin cancelaciones entre productos y hasta seis escalares.
- Los acoplos permitidos por cargas se toman distintos de cero.
- D = 0 en la parte no abeliana se comprueba prohibiendo encender dos componentes unidas por una fuerza.
- Las direcciones de la 34 son las primeras que dio el programa, no las mejores.
- El argumento de la 70 no usa ruptura por campos que confinan. Los campos de SU(8) no sienten SU(6), así que tampoco ayudarían a primer orden.
- Con D distinto de cero, un 15 podría encenderse a costa de energía. No lo he calculado.
- Frases de las 32: a la 34 le falla "exactamente nuestro contenido".

## I. Títulos propuestos

- **R18693** `symbolic`: en la cuerda 70 ningún conjunto de escalares neutros rompe SU(6) con D = 0, porque los tres campos 15 tienen la misma orientación.
- **R18694** `symbolic`: en el giro (1, 7, 4)/12 los productos de tres son 0+0+0 con tres planos distintos, 0+6+6 con el plano 3, 2+4+6 y 4+4+4.
- **R18695** `symbolic`: con la ley de los gemelos, el bottom de una Q pide dos F distintos, ligeros los dos: uno da el quark y otro el Higgs.
- **R18696** `numerical`: en N24, con las dos Q casadas y F0, F1 libres, una carga U(1) impide encender los campos del charm.
- **R18697** `numerical`: de las ocho cuerdas de build-freeweak, solo la 34 admite a la vez un top, charm a orden e y su bottom en la misma Q.
- **R18698** `numerical`: dirección de 11 campos en la 34 con D = F = 0 hasta seis escalares y el candado entero; un H_u y un H_d dan top 1, charm e, bottom 1, strange e y solape top–bottom 1.
- **R18699** `numerical`: en la 34 el escalar gemelo de la Q del top tiene masa² −0,046 en el origen por la regla.
- **R18710** `numerical`: de 63 sitios de las 115 con el color en SU(6), 55 no lo liberan con D = 0 y campos ordinarios.

R18711 a R18714 quedan libres.

## J. Siguiente paso exacto

Masa exacta a un lazo en el origen de la 34 para tres campos: el escalar tipo u del cajón 6, el neutro más bajo y el H_u 3. Con malla 12 × 12 y corte 2,0. Si el primero sigue por debajo de −0,02, mirar si los once campos encendidos lo levantan. Si no, la 34 cae y hay que buscar cuerda con el criterio de D.

**Líneas para el mapa:** 70, *apartada*: color encerrado en SU(6). N24, *en reserva*: charm o bottom, no los dos. 34 de build-freeweak, *candidata*: familias en su orden a nivel árbol; un escalar con color negativo por la regla.

Datos: `agents/opus-5.5-high/data/build_free70.txt`. Cálculo: `agents/opus-5.5-high/scripts/build_free70.py`, que usa `build_vac24.py`.

# build-free70: la cuerda 70 no llega a nuestras fuerzas, y por qué las familias salen cruzadas

*Entrega en curso. Las partes A y B están escritas a mano y subidas antes de buscar direcciones.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18693 a R18699 y R18710 a R18714, solo propuestas. Un autor, sin lector; nivel árbol salvo donde se dice.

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
2. El 15 es un par de índices distintos. Una componente sin color tiene los dos entre los tres últimos: X = −2.
3. Los tres campos son 15, ninguno conjugado. *Todas* las componentes neutras tienen X = −2.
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

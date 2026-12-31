**Qué se construye:** cuerdas con la media carga atada, un freno que se para solo y SU(4) rota pronto sin perder la regla que prohíbe u d d.
**Qué cambia:** ninguna sirve como vacuo. Las cuatro fuerzas no se juntan dentro de 0,5 y *M75 queda sin usar*. Lo que falta es color ligero, y ese color rompe el protón.
**Nuevo y comprobación:** nuevo, que Sp(4) frena y conserva el candado, y que una cuerda rompe SU(4) con un campo par. De otros, el superpotencial de SU(8) con un 28 (hep-th/9507169). Corrijo además tres errores de build-noexo.

# Para el propietario

**Paso 1. El freno.** La fuerza oculta SU(8) lleva materia que no puede pesar. Por eso no confina entera: se rompe sola en una más pequeña, Sp(4), sin materia. Sp(4) sí confina y fija la escala de las supercompañeras.

**Paso 2. El candado aguanta.** Antes, media carga quería decir un número impar de ochos. Ahora quiere decir un número impar de cuartetos de Sp(4). Un cuarteto solo no puede salir libre. *Sigue sin haber carga 1/2 suelta a ninguna energía*, si Sp(4) confina.

**Paso 3. El protón.** Una regla de signo da − a cada familia y + al Higgs. Prohíbe el término u d d, que rompe el protón.

- En la primera cuerda, (10,15,52), todo campo que rompe SU(4) es −. Al romperla se pierde la regla.
- En otra de las 94, (10,21,37), hay una pareja + que rompe SU(4). *La regla queda entera y no sobra ninguna fuerza.*

**Paso 4. Un tamaño que no se elige.** Los valores que encendemos tienen un tamaño x, medido en unidades de la cuerda. La cuerda tiene una carga cuya suma no es cero. Un lazo cuántico obliga entonces a que algún valor sea grande: x de 0,20 o más en (10,21,37), y de 0,45 o más en (10,15,52).

Sin contar esto, las fuerzas de (10,21,37) se juntaban con x = 0,001. *Ese acierto era falso.*

**Paso 5. Las fuerzas.** Pedimos que color, fuerza débil, hipercarga y freno tengan la misma 1/α en la cuerda, con margen 0,5. La mejor cuenta con top da:

| | 1/α en la cuerda |
|---|---:|
| color | 30,4 |
| débil | 26,4 |
| hipercarga | 26,8 |
| freno | 26,5 |

El fallo es de 2,0. El color llega demasiado flojo. Lo arreglarían tripletes de color ligeros, pero son los mismos que rompen el protón.

**Qué decide.** Quedan el candado, el freno y la regla de signo. Se abandonan estas cuerdas como vacuo con una sola familia de tamaños.

## A. A mano: qué hace SU(8)

**Paso 1. Qué hay.** SU(8) siente cuatro ochos 8̄ y, en neto, un 28. El 28 es una tabla antisimétrica A de 8 × 8. La anomalía se cancela: el 28 cuenta 4 y cada 8̄ cuenta −1.

**Paso 2. Qué energía sale.** El resultado conocido (hep-th/9507169, `literature`) es

- W = Λ^(19/3) ÷ [Pf A · Pf X]^(1/3), con X_ij = 8̄_i · A · 8̄_j

Pf es la raíz del determinante de una tabla antisimétrica. X tiene seis entradas. *Esta W baja al crecer A y X:* sola, SU(8) no tiene vacío y se escapa.

**Paso 3. En qué se rompe.** SU(8) tiene 63 fuerzas. Hay 28 + 32 = 60 campos y quedan 7 direcciones sin coste: seis X y Pf A. Se gastan 53. Quedan 10 fuerzas: las de **Sp(4)** pura. (`symbolic`)

**Paso 4. Qué la para.** Con dos términos más, λ X y h Pf A, el mínimo existe:

- S⁶ = Λ¹⁹ h λ² ÷ 4, y W = 6 S

Como Λ¹⁹ = M¹⁹ · e^(−8π² s), queda W ∝ e^(−8π² s ÷ 6). *El 6 es el mismo que daría SO(8) pura.* (`symbolic`, con el W de la literatura)

**Paso 5. ¿Sigue atada la media carga?** Sí.

- Los valores de A y de los ochos rompen también una carga. Sobrevive una mezcla Q′.
- Con Q′, cuatro de los ocho colores ocultos llevan carga entera. Los otros cuatro llevan media y son un cuarteto de Sp(4).
- Sp(4) pura confina, y un cuarteto solo no puede quedar libre: solo salen pares.

Regla nueva: media carga = número impar de cuartetos de Sp(4). (`symbolic`; que confine, `heuristic`)

**Paso 6. El compuesto ligero.** X son seis estados: tres sin carga y un triple de la fuerza débil derecha, de cargas 0, 1 y −1. Son enteras. El triple recibe masa del mismo Pf X, así que *no deja una partícula cargada sin masa*. (`heuristic`)

**Paso 7. La SU(4) oculta.** Tiene demasiada materia (b = −1): su fuerza no crece al bajar. No sirve de freno.

## B. La cuerda (10,15,52)

Fila 102 160 164 0. Hay dos lecturas de qué SU(2) es la débil.

- **D = 0** (`numerical`). Con las parejas (4,1,2) encendidas y SU(8) entera hay solución: 125 valores en una lectura y 127 en la otra. Gastan las 11 cargas. *Solo quedan nuestras fuerzas y las ocultas.*
- **El término que para a SU(8).** 28 · 8̄ · 8̄ existe con un valor delante, para dos parejas de ochos. 28 · 28̄ pesa con dos valores.
- **La regla de signo** (`numerical`, completa sobre 8191 reglas de orden dos en cada lectura). 16 dan − a tres familias y + a un Higgs. En ninguna es + un campo que rompa SU(4). Las mejores dejan viva B − L, y la rompe un campo de carga uno.
- **Orden tres** (`numerical`). Las reglas iguales para las tres familias que prohíben u d d no admiten D = 0. Órdenes cinco y ocho: sin mirar.
- **B − L rota tarde.** El protón pide v menor que unos 1,6 · 10⁹ GeV (`heuristic`). Con v hasta 10¹⁰ las fuerzas fallan por 2,3 en una lectura y 9,4 en la otra (`heuristic`, un lazo).

## C. La cuerda (10,21,37)

Fila 102 233 103 0. Tiene un solo 28 y cuatro 8̄, así que A se aplica sin añadidos.

- **La regla** (`numerical`). 48 reglas dan tres familias − y un Higgs +. En 29, un campo + rompe SU(4) × SU(2)_R con D = 0 y no sobra ninguna fuerza. *u d d queda prohibido a todo orden.*
- **El freno.** En la regla que mejor junta las fuerzas, los dos términos 28 · 8̄ · 8̄ gastan dos valores en total y 28⁴ gasta tres. La masa m lleva entonces un factor x^(5/6).
- **El lazo de la carga anómala.** x² = g² M_P² n ÷ (192 π² M²), con n el menor máximo posible. Con todos los neutros disponibles n vale 4 aquí y 20 en (10,15,52). Con 1/α = 15 sale x de al menos 0,20 y 0,45. Cada regla deja menos neutros y puede pedir más. (`numerical` para n; la fórmula es la usual, no la he derivado)
- **Un top a primer orden.** Hay reglas que lo dan con el Higgs ligero. En otras el u del top se empareja con un compañero pesado y el top se pierde. Hay que quitar primero las parejas pesadas.

**Las fuerzas, con x fijado por el lazo** (`heuristic`, un lazo). Mitad de la diferencia entre la mayor y la menor 1/α:

| Caso | Freno | Top a primer orden | Fallo |
|---|---|---|---:|
| Un tamaño | sí | no | 1,2 |
| Un tamaño | sí | sí | 4,9 |
| Dos tamaños: SU(4) se rompe a v libre | sí | no | 1,3 |
| Dos tamaños | sí | sí | 2,0 |
| Dos tamaños | sus términos no salen hasta cuatro valores | sí | 0,6 |
| B − L rota tarde, v = 10¹⁰ GeV | sí | no juzgado | 0,98 |

El último caso está por debajo de 1 y no le doy la etiqueta:

- v está en el borde de lo que miré y pasa la cota del protón.
- Deja tres tripletes a unos 8 · 10⁶ GeV. Su intercambio pide que el producto de sus dos acoplos sea menor que unos 10⁻¹⁸.
- No supera el margen de 0,5.

**El protón** (`numerical` para los órdenes). El triplete de (6,1,1) tiene sus términos Q Q D̄, u e D̄, Q L D y u d D. *Varios existen a primer orden y ninguna regla de las halladas los prohíbe.* Si eso mata depende de qué familias son las ligeras. No lo decido, porque la cuerda cae antes por las fuerzas.

## D. Las otras cuerdas

De las 94, 36 tienen SU(4) × SU(2) × SU(2). Se repiten en pocos tipos, y conté una de cada tipo con dos tamaños:

| Filas de la lista | V | Mejor fallo |
|---|---|---:|
| 45 a 47 | (10,21,·) | 1,3; con top 2,0 |
| 48 a 50 | (10,21,·) | 2,0 |
| 51 a 53 | (10,21,·) | 2,0 |
| 55 | (14,21,92) | 4,4 |
| 54, y 68 a 91 | (14,21,92), (17,23,·) | ninguna regla sirve |

*Supongo que las repetidas dan lo mismo.* En las filas 45 a 50 lo comprobé con un tamaño. Las otras 58 tienen otro grupo visible y no están contadas.

## Correcciones a build-noexo

1. No son cinco tops a primer orden. Conté Q d H. Son **tres términos Q u H con tres Higgs**.
2. u d d sí existe a primer orden si el d viene de un (6,1,1). SU(4) solo lo prohíbe dentro de las familias.
3. Las parejas de más son 3 de Q, 2 de (4,1,2) y cinco (6,1,1). No «7 parejas u».

## Límites

- Los órdenes son cotas por debajo: cuentan cargas y momento H, no el valor del acoplo. Llegan a cuatro valores.
- Un lazo, umbrales bruscos y números de orden uno puestos a 1.
- F = 0 no se ha resuelto. La pareja que rompe SU(4) tiene un término de masa permitido, que F = 0 debería anular.
- «Dos tamaños» significa: los que rompen SU(4) a escala v, y el resto a x. No miré otros repartos.
- El vacío de SU(8) usa el W publicado y dos términos más. El ajuste de la gravedad no está hecho.

## Títulos propuestos

- R18112. SU(8) with one 28 and four antieights breaks on its flat directions to a pure Sp(4). *symbolic*
- R18113. With the terms 28.8bar.8bar and 28^4 it has a supersymmetric extremum with W proportional to exp(-8 pi^2 s/6), as a pure SO(8). *symbolic, from the literature superpotential*
- R18114. After that breaking, half charge equals an odd number of Sp(4) quartets. *symbolic; confinement heuristic*
- R18115. In (10,15,52) D = 0 is solved with SU(4) x SU(2)_R broken and SU(8) whole, and no further U(1) is left. *numerical*
- R18116. In (10,15,52) no order-two matter parity has an even field that breaks SU(4) x SU(2)_R. *numerical*
- R18117. In (10,21,37) 29 order-two parities survive that breaking at D = 0 with no force left over. *numerical*
- R18118. The one-loop term of the anomalous charge forces a value of at least 0.20 in (10,21,37) and 0.45 in (10,15,52), in string units. *numerical, 1/alpha = 15*
- R18119. With that size and a first-order top the four forces of (10,21,37) miss by at least 2.0 in 1/alpha. *heuristic*

R18150 a R18159 quedan libres.

## Siguiente paso exacto

En las 58 cuerdas no contadas, con otro grupo visible, repetir la misma cuenta con tres condiciones desde el principio: un campo + que rompa el grupo, el tamaño que pide el lazo y un top a primer orden. Falta color sin fuerza débil. *Lo más seguro sería una pareja u extra de signo −:* se comporta como una familia más y no abre un camino nuevo al protón. Se para si ninguna baja el fallo de 2,0 a 0,5.

Archivos: `scripts/build_eight.py`, `scripts/build_noexo_string.py`; salida en `data/build_eight.txt`.

— opus-5.5-high (Opus 5.6)

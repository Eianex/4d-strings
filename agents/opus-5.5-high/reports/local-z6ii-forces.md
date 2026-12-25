# Z2 × Z6-II: ¿alguno de los 18 contenidos rivaliza con el contenido 28?

`opus-5.5-high`, tarea z6ii-forces, 24 de diciembre de 2026. IDs propuestos R6920 a R6927.
Entrada: `local-z6ii-rest` @ 451ea959 (datos de los 18), `local-z6ii-check` @ 0adcd77f (motor propio y contenido 3), `local-a2cubed-rank` @ 712eb02b,
`local-a2cubed-flat` @ 36ff1d13, `local-skeptic-3` @ efe1599c.

## Veredicto

**No hay ningún rival serio.** El contenido 16, el mejor candidato, no pasa el punto 3 del criterio.

* Cae en el top y en las fuerzas. Con todos los pares extra pesados y un H_u protegido, la segunda familia up no sale en cero (hasta 0,05 veces la primera en el mejor conjunto).
* En esos conjuntos queda además un SU(2) oculto puro. No lo cuento como fallo, porque podría condensar. Aceptarlo no cambia el veredicto.
* Si se pide que quede solo el Modelo Estándar, en todas las simetrías exactas miradas sobra al menos un par ligero más.
* En fuerzas pierde: con masas naturales falla por 4,7 o más (el 28, por 3,4) y necesita 3 o 4 masas elegidas (el 28, 2).
* El par (3, 2, −5/6) no molesta: coge masa a orden 3 y las fuerzas lo quieren pesado, en M_s.
* Lo único que estos contenidos hacen mejor que el 28: siete de ellos (0, 3, 4, 5, 9, 13, 17) casan las fuerzas con supercompañeras a 10¹⁰ GeV y d, u ≥ 10¹⁶, a cambio de 9 masas elegidas (5 en el 4, 5 y 17 si se deja libre un vector). El 16 no está entre ellos.

## Tabla frente al contenido 28

| | 28 (a2cubed) | 16 (Z2 × Z6-II) | 3 (Z2 × Z6-II) |
|---|---|---|---|
| Pares extra | 26 | 38 | 35 |
| Par (3, 2, −5/6) | no | sí, uno | sí, uno |
| D = 0 con solo el Modelo Estándar | sí | sí | no, queda un SU(2) oculto (z6ii-check) |
| H_u del top protegido a todo orden y todos los pares pesados | sí, vector exacto | solo con un Z2 y con un SU(2) oculto puro | no en 258 conjuntos (z6ii-check) |
| Una sola familia up pesada | sí | casi: segunda/primera ≤ 0,05 en 1 de 66 conjuntos | no con lo anterior |
| Fallo con masas naturales, 1 TeV | 3,4 | 6,1 a 8,0; 4,7 a 5,9 si se deja un d ligero | 4,3 o más |
| Masas elegidas en conjuntos concretos | 2 (sextete, triplete) | 3; 4 en el que tiene un solo top; 2 más un d ligero | — |
| Copias bajadas, resto en M_s, color libre | 2 | 2 (un Q, un d) | 2 (un Q, un d) |
| Igual, d y u ≥ 10¹⁶ GeV | 2 | 6 | 6 |
| Igual, todo el color ≥ 10¹⁶ GeV | 8 | no casa (1,40) | 10 |
| Supercompañeras a 10¹⁰ GeV, color libre | no casa (1,05) | 5 copias | 4 copias |
| Supercompañeras a 10¹⁰ GeV, d y u ≥ 10¹⁶ | no casa (1,05) | no casa (1,23) | 9 copias |

La columna del 28 mezcla mi cuenta de copias (misma rutina que los demás) con lo publicado por `a2cubed-flat` (vacío, masas naturales y las dos masas elegidas).
El fallo se mide en 1/α; el límite es 0,5. Según su nota de estado, `a2cubed-5` tiene ahora un contenido 5 con fallo natural 0,3 a 0,5. No lo he comprobado, pero sube el listón por encima del 28.

## 1. Fuerzas de los 18

*Numerical*, un lazo, sin umbrales de cuerda. El fallo mínimo se comprueba dentro del programa con la cota dual.

* **Espectros.** Los 18 pasan el motor de `z6ii-check`, que no comparte código con z6ii-rest: N = 1, sin taquiones, Green–Schwarz con error ≤ 6·10⁻¹⁴, tres familias netas y los mismos pares.
* **A 1 TeV casan 15 de 18.** Los contenidos 2, 6 y 7 fallan por 2,74 con cualquier masa: no tienen par Q ni triplete débil.
* **Vectores extra.** Son de tipo L (4, 5, 6, 7, 17) o d (8 a 13). Nunca tienen las cargas de e, u o (3, 2, 5/6), así que la corrección de `skeptic-3` no rescata a ninguno.
* **Color libre:** 2 copias (Q cerca de 6·10¹² GeV, d cerca de 9·10⁷ GeV) en 14 contenidos y 3 en el 10. El 28 también pide 2.
* **d y u ≥ 10¹⁶ GeV:** 6 copias en casi todos y 14 en el 10. Con el vector L libre bajan a 2 en 4, 5 y 17. El 28 pide 2.
* **Todo el color ≥ 10¹⁶ GeV:** 8 copias en 4, 8, 9 y 17; 10 en 3 y 13; 14 en 10; los demás no casan. El 28 pide 8. Con el vector L libre, 4 y 17 bajan a 4 copias.
  Eso gana al 28 en esta cuenta y los hace «rivales por fuerzas» según el criterio. No son rivales serios: ninguno de los dos tiene top cúbico ni SU(3) × SU(2) separado.
* **10¹² GeV:** con d, u ≥ 10¹⁶ casan 0, 3, 4, 5, 9, 13 y 17 con 10 copias. El 28 falla por 2,83.

## 2. El par (3, 2, −5/6)

* **Orden.** En el 16 el término X X̄ φ³ está permitido en 86 de los 88 conjuntos buenos; en los otros dos hacen falta 4 y 5 vevs. Cuentan las cargas, la paridad de x y el momento derecho con cambios de cuadro. *Numerical*, condición necesaria: el coeficiente no se ha calculado.
  En el 3 el orden también es 3 (`z6ii-check`). **En los otros 16 contenidos no he mirado el orden.**
* **Masa que piden las fuerzas.** Su peso en la regla (2, 3, −3) es −12, el signo contrario al que hace falta (*symbolic*, un lazo). Lo mejor es dejarlo en M_s.
  Con todo lo demás libre puede bajar como mucho a 2,3·10¹³ GeV (6·10¹⁴ en el contenido 10).
* **Coste de bajarlo.** A 10¹⁶ GeV cuesta 3 copias en total, y a 10¹⁴, 4. A 10¹⁰ no hay solución.

## 3. Contenido 16

**a) Espectro: pasa.** Pares tras la ruptura: 1 Q, 4 u, 6 d, 14 L, 10 e, 1 X y 2 tripletes débiles.

**b) Top: no pasa en sentido estricto.** Hay 6 términos cúbicos Q uᶜ H_u y cada H_u puro daría dos familias pesadas. Mezclas de pares lo pueden arreglar. De 66 conjuntos con todos los pares pesados:

* 2 tienen un top mediano ≥ 0,1 en 12 sorteos de coeficientes y dos modelos de coeficientes;
* en uno de ellos (semilla 140, 19 vevs) la segunda familia queda siempre por debajo de 0,05 veces la primera; en el otro (331, 21 vevs) llega a 0,25;
* ninguno cumple «segundo valor < 10⁻⁶».

**c) D = 0: pasa.** El SU(4) oculto se puede romper del todo, al revés que en el 3. Hay puntos con |v|² racionales exactos, Fayet–Iliopoulos incluido, que dejan solo SU(3) × SU(2) × U(1).
Pero no son los puntos que cumplen d) y e): en esos queda un SU(2) oculto puro, cuyos 6 pares de dobletes tienen masa.

**d) H_u protegido.** Aquí está el choque.

* *Symbolic, dado el espectro.* Un vector de cargas y que proteja al H_u cumple y·T = 0, donde T es la suma de todas las cargas. Entonces y se anula en todos los vevs y queda un U(1) de más. El método del 28 no sirve con solo el Modelo Estándar.
* *Symbolic, dado el espectro.* q(u) + q(ū) = q(H_u) + q(L) para cuatro de los siete uᶜ. Proteger un H_u puro del top deja al menos un par u sin masa a todo orden.
* *Numerical, exhaustivo en su alcance.* Todas las simetrías Z_N con N de 2 a 8, más Z2×Z2, Z2×Z3, Z3×Z3 y Z2×Z4, compatibles con romper el SU(4) del todo: un H_u protegido viene siempre con al menos otro par ligero (Q, d, e o un segundo par de dobletes).
* Sin exigir esa ruptura, 48 simetrías Z2 protegen un solo H_u y dejan coger masa a todos los pares. El precio es el SU(2) oculto.
* Sin ninguna protección, en 400 intentos ningún conjunto conserva un H_u ligero hasta orden 5. Es una muestra, no una prueba.

**e) Masas: pasa** en los 66 conjuntos con SU(2) oculto. Rango completo con k ≤ 5 y los mismos resultados con coeficientes libres o ligados por los grupos ocultos. Al subir a k = 8 el H_u sigue ligero.

**f) Fuerzas: no pasa** con masas M_s εᵏ. Con supercompañeras a 1 TeV el fallo va de 6,1 a 8,0, y a 10¹⁰ GeV es de 8,3 o más.
El mejor conjunto por fuerzas pide 3 masas: Q a 4·10⁸ GeV, un d a 3 TeV y otro d a 2·10¹² GeV. El conjunto 140 pide 4. He contado las masas elegidas solo en estos y en los de menor fallo natural.

La alternativa que deja solo el Modelo Estándar y un d ligero tiene 22 conjuntos. Todos con top ≥ 0,1, pero con **dos familias up pesadas e iguales**. Fallo natural de 4,7 a 5,9 y 2 masas elegidas además del d ligero.

## Qué no está demostrado

* No hay F = 0, protón ni condensados: no eran parte de la tarea.
* Las masas usan reglas de selección y coeficientes al azar. Un término permitido puede tener coeficiente cero.
* La búsqueda de conjuntos es una muestra al azar (400 intentos por tipo en tres tipos y 40 en los otros tres). «Ninguno tiene un solo top exacto» vale para la muestra.
* No he mirado simetrías Z_N con N > 8, otros productos ni simetrías R. Los vevs tienen un solo peso por multipleto oculto.
* No he calculado umbrales de cuerda. Pueden cambiar cualquier fallo de unas pocas unidades.
* D = 0, top y masas solo se han hecho en el 16. En los otros 16 contenidos (aparte del 3) el «no» sale de que les falta un top cúbico o un SU(3) × SU(2) separado, y de las fuerzas.

## Desviaciones y correcciones

* El SU(2) oculto que queda se informa y no se usa para rechazar, por indicación del coordinador al acabar la tarea. El criterio solo pedía decir qué queda. El 16 sigue sin pasar por b) y por las fuerzas.
* En b) añadí los 12 sorteos, porque un solo sorteo daba 4 conjuntos buenos donde solo 2 lo son de forma estable. El umbral del criterio no se ha movido.
* En los vectores de tipo L añadí tres pares d a su escala: el SU(3) débil sin romper los obliga a existir. La primera cuenta era demasiado optimista. Estas filas siguen siendo algo optimistas.
* **Aviso sobre `z6ii_check_flat.py`:** su etiqueta parte en dos un multipleto oculto cuando la raíz está en el sector de x. En el contenido 3, dos conjuntos máximos de 35 vevs tienen 2 y 1 posibles términos D fuera de la diagonal. Los conjuntos pequeños no tienen ninguno, así que su conclusión no cambia.

## Títulos propuestos para el registro

* **R6920** (`numerical`) All 18 three-family contents of z6ii-rest have the same spectrum with the independent engine of z6ii-check.
* **R6921** (`numerical`, one loop, no thresholds) With 1 TeV superpartners 15 of the 18 contents can fit the three forces with free masses; 2, 6 and 7 miss by at least 2.74.
* **R6922** (`numerical`, one loop) With superpartners at 1e10 GeV and d, u pairs above 1e16 GeV, contents 0, 3, 4, 5, 9, 13 and 17 fit with nine lowered copies, while content 28 misses by 1.05.
* **R6923** (`numerical`, one loop) The (3,2,-5/6) pair never helps the forces and cannot lie below 2.3e13 GeV with 1 TeV superpartners.
* **R6924** (`symbolic` from the spectrum) In content 16 a charge vector that protects an H_u of the cubic top leaves an extra U(1) unbroken once SU(4) is completely broken by single-weight vevs.
* **R6925** (`numerical`, exact integers) In content 16, with SU(4) completely broken, every Z_N with N up to 8 (and four products) that protects an H_u of the top leaves at least one more light pair.
* **R6926** (`numerical`, generic coefficients) Content 16 has exact D-flat points with one protected H_u and all extra pairs massive, but a pure hidden SU(2) stays.
* **R6927** (`numerical`, sample) In the 66 sampled points of that kind no point has an exactly rank-one up matrix with a top of order one, and natural masses miss the forces by at least 6.1.

## Siguiente paso exacto

No seguir con el 16. Si se quieren supercompañeras pesadas, mirar el contenido 9: es el único de los siete que casan a 10¹⁰ GeV que, junto con el 3 y el 5, tiene top cúbico, y además casa con 8 copias con todo el color ≥ 10¹⁶.
Primero su D = 0 con `z6ii_forces_search.py` y su H_u con `z6ii_forces_parity.py`. Problema conocido: su SU(3) × SU(2) no está separado.

## Cómo repetirlo

`z6ii_forces_loop.py` (fuerzas), `z6ii_forces_contents.py` y `z6ii_forces_fields.py` (espectros), `z6ii_forces_parity.py` (simetrías), `z6ii_forces_16.py` (muestra, con `z6ii_forces_search.py` y `z6ii_forces_masses.py`) y `z6ii_forces_best.py` (masas de X y conjuntos buenos).
Números en `data/z6ii_forces_*.json`; los 88 conjuntos con sus |v|² exactos, en [z6ii_forces_16.json](../data/z6ii_forces_16.json). `ruff check` pasa. No hay tests nuevos.
Los scripts necesitan en el `PYTHONPATH` los de `local-z6ii-rest` y `local-z6ii-check`.

---

# Criterio de aceptación, escrito antes de calcular

**Contenido 3:** ya lo cerró `z6ii-check`. Uso sus números, no los repito. **Contenido 16:** ya tiene espectro con un motor independiente del de z6ii-rest; uso ese motor, vuelvo a pasarlo y lo digo.

1. **Fuerzas de los 18, un lazo, sin umbrales.** k = (2, 2, 10/3), M_s = 5,27·10¹⁷ g_st GeV, 1/α_st entre 5 y 25. Datos de `a2cubed_rank`. El par de Higgs no cuenta como extra. El par (3, 2, −5/6) es materia.
   - Supercompañeras a una escala fija: 10³, 10¹⁰ y 10¹² GeV. Los extras entre esa escala y M_s. Los pares por debajo de la escala de supercompañeras no se consideran.
   - Se da (a) el fallo sin bajar nada, (b) el menor fallo con todas las copias libres, (c) el menor número de copias bajadas con fallo ≤ 0,5 en 1/α. Dos veces: color libre y todo el color ≥ 10¹⁶ GeV.
   - Donde hay raíces de más con carga del Modelo Estándar, cada vector se come un par: se descuenta. Se dice la carga de esos vectores. Si es la de e, u o (3, 2, 5/6), se repite con la masa del
     vector libre (cuenta −2 veces un par). Si no, basta ponerlo en M_s, y se comprueba también con masa libre.
   - Un contenido **sigue vivo** si (b) ≤ 0,5 a 10³ GeV. Es **rival por fuerzas** si además (c) ≤ 2 con color libre, o (c) menor que el 28 con todo el color ≥ 10¹⁶, con la misma cuenta aplicada al 28.
   - Programa entero, y comprobación de los fallos por un segundo camino (vértices exactos o la regla de pesos (2, 3, −3)).
2. **Par (3, 2, −5/6).** Orden mínimo k del término X X̄ φ^k por cargas, paridad de x, clase de η, momento derecho completo y cambios de cuadro (con esto entra el momento H). Son condiciones necesarias. Se da en el 16
   y, si el motor lo permite, en los demás con definición. Se da también la masa que piden las fuerzas: el intervalo de masas de X compatible con fallo ≤ 0,5 y el coste de bajarlo.
3. **Contenido 16.**
   a) espectro: tres familias netas, sin taquiones, Green–Schwarz, mismos pares que z6ii-rest;
   b) top: tras las masas de los pares, para el H_u ligero la matriz up cúbica de los estados ligeros tiene un valor singular ≥ 0,1 y el segundo cero (< 10⁻⁶);
   c) D = 0 con |v|² racionales exactos y Fayet–Iliopoulos, una componente por multipleto o los D fuera de la diagonal a cero comprobados, y álgebra que queda de dimensión 12, contada entera. Si no llega a 12, se dice qué queda y por qué;
   d) H_u: vector entero y con y·q ≥ 0 en los vevs e y·(H_u + L) > 0 en todos los L. Un «no» solo vale si el programa entero lo demuestra, y con el alcance que tenga;
   e) masas: rango completo de todos los pares hasta k = 8, con coeficientes al azar; se dice si respetan o no los grupos ocultos;
   f) fuerzas con masas M_s ε^k (ε de 0,05 a 0,5) y el menor número de copias ajustadas.
   *Pasa* si b) a e) se cumplen en el mismo conjunto.
4. **Veredicto.** «Rival serio» exige pasar 3 entero y no pedir más masas elegidas más ligeras que el 28 (1 + 1), o pedir las mismas con menos pares; o ganar al 28 con todo el color ≥ 10¹⁶ GeV pasando 3.
   Todo lo demás es «no rival», con la prueba en que cae.

No se tocan F = 0, protón ni condensados ocultos.

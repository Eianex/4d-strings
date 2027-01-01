# build-readafter: dejar que la cuerda caiga, y leer después nuestras fuerzas

*Entrega en curso. La sección A se sube antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18628, R18629 y R18640 a R18649, solo propuestas. Un autor, sin lector.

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

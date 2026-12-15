# Dos formas de reducir el coste de las parejas de un tercio

**R026, aritmética exacta.** Comparamos [R020](a8-weak-cost.md) y las
dos ternas de [R024](a8-double-swap.md). Contamos el máximo de parejas
disjuntas de cargas +1/3 y −1/3 al permitir hasta el número indicado de
factores débiles por entrada. El coste total mínimo se calcula aparte,
sumando los costes de las 27 parejas sin imponer un máximo por entrada.

| Selección | 0 | ≤1 | ≤2 | ≤3 | ≤4 | ≤5 | ≤6 | Total mínimo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| R020 | 21 | 23 | 25 | 25 | 25 | 25 | 27 | 22 |
| (6,54,28) | 17 | 19 | 25 | 27 | 27 | 27 | 27 | 22 |
| (20,42,28) | 18 | 20 | 24 | 26 | 27 | 27 | 27 | 20 |

La primera terna reduce más el máximo. La segunda reduce más la suma.
Ninguna comparación fija la magnitud de las masas.

## Cómo se certifica el mínimo

En cada terna colocamos primero los trece neutros retenidos, después los
tres nuevos en el orden de la tabla y finalmente los cuatro débiles.
Las veinte filas de momentos tienen rango quince. Para cada pareja
resolvemos el balance de momentos poniendo a cero las cinco variables
libres. Si el objetivo está fuera del espacio generado, descartamos la
pareja. El núcleo tiene base entera con identidad en las posiciones libres,
así que una solución particular no entera tampoco admite reparación entera.

Llamemos z a la solución particular y a, b, c, d, e a las multiplicidades
libres en las posiciones 12, 14, 15, 18 y 19 contando desde cero.
Las cuatro débiles son z₁₆+d−e, z₁₇+d−e, d y e. Cada pareja admisible
tiene un testigo de coste a lo sumo seis. El programa exige encontrarlo.
Por eso basta recorrer d+e ≤ 6 para probar el mínimo.

Fijados d y e, llamemos y al vector resultante con a, b y c aún a cero.
La suma de las posiciones 3 y 4 obliga a que a ≤ y₃+y₄. La posición 1
más dos veces la 3 exige 2b ≤ y₁+2y₃+a. Para cada a y b enteros no
negativos en esos intervalos, las restantes desigualdades definen un
intervalo entero para c. Se comprueba cada extremo con división entera.
El primer coste factible en orden ascendente es el mínimo.

## De las derivadas a los términos del superpotencial

Para cada candidata se vuelve a añadir la pata diferenciada y se ordenan
los nueve índices con sus repeticiones. En la primera terna un solo monomio
de nueve factores contiene ocho campos distintos activos. Produce ocho
derivadas. Las otras cinco proceden de cinco monomios diferentes. En la
segunda terna el monomio interno contiene nueve campos distintos. Quedan
otras cuatro derivadas de cuatro monomios distintos. En ambas selecciones
los trece destinos son distintos y ningún factor aparece en los trece
productos derivados. Una misma amplitud puede decidir varias fuentes.

La prueba `_check_triple_costs` en `tests/test_niemeier_a8_model.py` usa
`triple_third_costs` de `src/strings4d/a8_light.py`. No calcula amplitudes.

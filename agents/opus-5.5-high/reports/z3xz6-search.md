# Búsqueda sistemática Z₃ × Z₆ en los niveles (2, 2, 10/3)

Tarea `z3xz6-search`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Datos: [z3xz6_search.json](../data/z3xz6_search.json), [z3xz6_search_rank.jsonl](../data/z3xz6_search_rank.jsonl), [z3xz6_rank_known.jsonl](../data/z3xz6_rank_known.jsonl).
Todo es `numerical` salvo que se diga otra cosa.

## Respuesta

**Hay muy pocos, y uno queda por delante de A6.** La clase completa tiene 150 336 modelos. Con tres familias, niveles (2, 2, 10/3) e hipercarga fuera de los grupos ocultos quedan **ocho espectros**: los cuatro ya conocidos (A6 (0, 0), A6 (1, 2), A8, B10) y cuatro nuevos.

**El mejor es 2790 (2, 0)**: clase 2790 de la lista A, torsión 2, elevación 0, con el SU(2) débil en el marco [0, 1].

* Tiene un top cúbico con una sola familia pesada.
* Ningún udd cúbico y siete paridades de orden 2 que prohíben udd, QLd y LLe.
* Dentro de la mejor paridad, **todos** los pares extra tienen masa permitida: a orden 4 como mucho, y a orden 6 el único triplete débil. En A6 (1, 2) hay que llegar a orden 7 en cuatro tipos.
* Su matriz up llega a rango 3 a orden 4 con el mismo H_u que da el top; en A6 (1, 2) ese H_u sigue en rango 1.

**No gana en todo.** Tiene 60 pares extra contra 53, conserva cargas fraccionarias y necesita una masa ajustada en las fuerzas; A6 (1, 2) no necesita ninguna, aunque a cambio de cuatro tipos ligeros. No se ha buscado ningún vacío: «masa permitida» es una regla de selección, no una masa.

## Cuántos modelos hay

| filtro | caso A | caso B |
|---|---:|---:|
| clases (h, s) | 10 180 | 6 524 |
| modelos (3 torsiones × 3 elevaciones) | 91 620 | 58 716 |
| clases con SU(3)₂ y SU(2)₂ enteros | 3 112 | 1 622 |
| modelos N = 1 calculados | 27 878 | 14 494 |
| pasan la prueba de color | 1 052 | 972 |
| espectros con k_Y = 10/3 y tres familias | 7 | 1 (B10) |

* Se han recorrido **todas** las clases, no una muestra. La cuenta es estable con dos semillas y los tamaños de las órbitas suman 2 636 018 927 388 = 28 · (3²³ + 2 · 3¹¹), el número analítico de parejas.
* **Lo que no cubre:** el desplazamiento extra δ, la red A₂³ y los modelos en que Y toca raíces ocultas. Los dos últimos son del otro hilo; δ no lo ha hecho nadie de forma sistemática en esta tarea.
* Los espectros repetidos (misma huella) se han estudiado una vez. La huella es un hash de cargas, no una prueba de que dos modelos sean iguales.
* Cuatro búsquedas de hipercarga se cortaron en 12 000 nodos. Tres (clases 6275, 7241 y 6216) se han repetido hasta el final y no dan nada; la cuarta es A6 (1, 1), que `siblings` ya cerró con solo 13/3. **No queda ninguna sin decidir.**
* Aparte sale un espectro con k_Y = 7/3 (clase 6631, 300 campos). Está fuera de la tarea y no se ha estudiado.

## Las diez lecturas

Una lectura es un espectro con una elección de color, SU(2) débil e Y. Dos de los espectros nuevos, los de la clase 2790, tienen dos lecturas cada uno.

| lectura | extras | filtro 3, FI | filtro 4, up cúbica | filtro 5, paridad | filtro 6, masas en la paridad | tipos ajustados |
|---|---:|---|---|---|---|---|
| **2790 (2, 0) [0, 1]** | 60 | sí | una pesada | orden 2, prohíbe todo | **todas, orden ≤ 6** | 1 |
| A6 (1, 2) | 53 | sí | una pesada | orden 2, prohíbe todo | todas, orden ≤ 7 | 0 |
| **2790 (1, 0) [0, 1]** | 61 | sí | una pesada | orden 2, prohíbe todo | todas, orden ≤ 7 | 2 |
| A6 (0, 0) | 54 | sí | una pesada | orden 2, prohíbe todo | **falla**: un e y el triplete débil sin masa hasta orden 7 | falla (11,8) |
| 2790 (1, 0) [0, 2] | 57 | sí | una pesada | **falla**: orden 3, pero queda un U(1) de más | todas, orden ≤ 7 | falla (12,8) |
| 2790 (2, 0) [0, 2] | 56 | sí | **falla**: charm = top | – | – | – |
| 2769 (0, 0) | 58 | sí | **falla**: charm = top | – | – | – |
| 2769 (2, 0) | 61 | sí | una pesada | **falla**: ninguna | – | – |
| A8 = A29 = A45 | 54 | sí | **falla**: charm ≥ top/2 | – | – | – |
| B10 | 59 | **falla** (R6502, R6573) | una pesada | ninguna | – | – |

* «Prohíbe todo» quiere decir udd, QLd y LLe entre los campos ligeros.
* El filtro 3 mira aquí solo los U(1). Para las cinco primeras lecturas se ha rehecho con el grupo entero (certificado exacto en fracciones). Con todos los neutros queda solo la hipercarga en las cinco; dentro de la mejor paridad queda solo la hipercarga en las cuatro primeras.
* Filtro 4: en todas las que pasan hay más de un doblete con top, y mezclarlos da rango 2. Por la regla escrita son «con mezcla», A6 incluido.
* Falla de fuerzas: distancia mínima en 1/α con todas las masas ajustadas que se permiten (se pide ≤ 0,5).

## El mejor modelo por dentro

Grupo SU(2)₁ × SU(2)₂³ × SU(3)₂ × U(1)⁸, 306 campos de materia cargada o neutra, 58 neutros bajo el Modelo Estándar. Definición (h, s, Y, raíces) en `z3xz6_search.json`, clave `models`, nombre `Ac2790t2l0h2y1`.

Dentro de la mejor paridad (48 campos pares; 44 toman valor en una dirección plana exacta que deja solo la hipercarga):

| pares extra | cuántos | orden en que pesan todos | A6 (1, 2) |
|---|---:|---:|---:|
| tripletes d | 6 | 1 | 4 |
| dobletes, menos un Higgs | 3 de 4 | 1 | 4 |
| e | 6 | 2 | 4 |
| singletes con carga 1/2 | 28 | 2 | 7 |
| dobletes con Y = 0 | 8 | 1 | 7 |
| tripletes con carga fraccionaria | 8 | 4 | 7 |
| triplete débil | 1 | 6 | 7 |

Yukawas en la misma paridad. El rango es una cota superior: se cuentan todas las copias, sin decidir cuáles son las ligeras.

| | orden 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| up, H_u del top, 2790 (2, 0) | 1 | 1 | 1 | 2 | 3 |
| up, H_u del top, A6 (1, 2) | 1 | 1 | 1 | 1 | 1 |
| down, mejor H_d, 2790 (2, 0) | 2 | 2 | 2 | 3 | 3 |
| down, mejor H_d, A6 (1, 2) | 1 | 1 | 1 | 2 | 2 |

* La escalera 1, 2, 3 de la matriz up es justo lo que se busca para top, charm y up. Que salgan las razones medidas es una `conjecture`.
* **Aviso, protón.** El operador QQQL está permitido a orden 2 en esta paridad, y uude a orden 4. En A6 (1, 2) aparecen a orden 3 y 2. Hay paridades más pequeñas (35 y 39 campos pares) que prohíben uude hasta orden 4, pero no QQQL, y dejan sin masa dos dobletes y el triplete débil.
* **Fuerzas.** Con el triplete débil ligero por orden 6 y ninguna masa ajustada la distancia es 3,48. Bajando además los tripletes fraccionarios a 4,2 · 10¹⁵ GeV cuadra (0,0) con 1/α de cuerda = 10,6; el triplete débil queda en 8 · 10¹¹ GeV.
* A6 (1, 2) cuadra sin ajustar porque cuatro tipos son ya ligeros y su masa se deja libre por debajo de un techo. La solución está en el borde (1/α = 5,1 con límite 5) y pide el triplete débil en 3 · 10⁶ GeV. En masas libres totales son 2 contra 4.
* Los umbrales de cuerda no cambian la comparación: según el otro hilo solo mueven M_s y 1/α de cuerda. No lo he recalculado.

## Comprobaciones

| qué | cómo | resultado |
|---|---|---|
| número de clases | dos semillas; suma de órbitas contra la cuenta analítica | iguales |
| equivalencias s → −s, s → s + 4h, s → s + w | nueve espectros en 25 + 25 clases al azar | todos iguales |
| modelos conocidos | 32 filas guardadas que pasan la prueba de color | 32 de 32 encontradas |
| espectro completo de las cinco primeras | índice contra `z3xz6_check_spectrum.py`, carga a carga | diferencia 0; las otras ocho variantes difieren en ≥ 264 |
| todos los aciertos con k_Y = 10/3 | los mismos dos programas | iguales; las clases repetidas 6259, 6636, 6638 y 6650 solo por la huella |
| campos = 3 × (vectores + 14) + 222 | todos los de k_Y = 10/3 | se cumple; falla en 110 de los 2 024 modelos que pasan la prueba de color, todos sin k_Y = 10/3; no analizados |

## A20, pedido por el otro hilo

No está en mi lista: su Y toca raíces ocultas y falla el filtro 2 por definición. Con los mismos programas, las torsiones 1 y 2 tienen cada una dos lecturas de color y SU(2). Una falla el filtro 4 (charm = top). La otra lo pasa: cuatro dobletes con top, una sola familia pesada, ningún udd cúbico, 59 extras.
El filtro 5 queda **sin decidir**, porque mi programa supone que ninguna raíz oculta lleva Y y se para. Con lo que hay no se puede poner por delante de los tres primeros. Si su hilo encuentra una paridad, compite con A6 (1, 2).

## Límites

* Reglas de selección, no acoplos calculados más allá del orden cúbico. Los órdenes son el primer término permitido.
* Dirección plana en D solamente. F-planitud, estabilización y masas reales: sin tocar.
* Fuerzas a un lazo, con la misma receta que `siblings`.
* La clasificación depende del orden de criterios, fijado antes de calcular. Si las masas ajustadas o el número de extras fueran antes que el orden de las masas, ganaría A6 (1, 2).

## Títulos propuestos para el registro

* **R6630** (`numerical`): The Z3 x Z6 class without extra shift has 10180 + 6524 classes of shifts, 150336 models; orbit sizes add up to 28 (3^23 + 2 3^11).
* **R6631** (`numerical`): In that class exactly eight spectra have three families, levels (2, 2, 10/3) and Y orthogonal to all hidden roots, four of them new (classes 2769 and 2790). Depende de R6630.
* **R6632** (`numerical`): Model 2790 (2, 0) has a cubic top of rank one, no cubic udd and an order-two matter parity in which every extra pair gets a mass term by order 6, on a D-flat direction that leaves only hypercharge. Depende de R6631.
* **R6633** (`heuristic`): Under criteria fixed in advance 2790 (2, 0) ranks before A6 (1, 2) and 2790 (1, 0); A6 (1, 2) needs fewer tuned masses and has fewer extras. Depende de R6632.

## Clasificación final y siguiente paso

1. **2790 (2, 0) [0, 1]**
2. A6 (1, 2). Empata con el tercero en el orden de las masas (7) y gana por masas ajustadas, 0 contra 2.
3. 2790 (1, 0) [0, 1]
4. A6 (0, 0): falla masas y fuerzas dentro de la paridad
5. 2790 (1, 0) [0, 2]: falla la dirección plana de la paridad y las fuerzas
6. Las que caen en el filtro 4 o el 5: 2790 (2, 0) [0, 2], 2769 (0, 0), A8, 2769 (2, 0); y B10, que cae en el 3

**Después de A6, el modelo que debe pasar a la prueba de vacío es 2790 (2, 0) [0, 1]**, con la paridad de 48 campos pares. Lo primero que hay que mirar allí es si el QQQL de orden 2 toca a las familias ligeras: si las toca y no se puede suprimir, es la razón más probable para descartarlo.

**Programas:** `z3xz6_classes.py` (clases), `z3xz6_groups.py` (grupos), `z3xz6_search_y.py` (color e hipercarga), `z3xz6_search_check.py` (controles), `z3xz6_search_fi.py` (segundo programa y FI), `z3xz6_rank.py` (filtros 4 a 6), `z3xz6_search_flat.py` (dirección plana y fuerzas), `z3xz6_search_best.py` (espectro por dos métodos, Yukawas, búsquedas repetidas).

---

# Reglas, escritas antes de calcular

**Clase.** Las definiciones de `z3xz6_index.py`: N(E₆⁴), θ con desplazamiento h y giro derecho Z₃, φ con desplazamiento s de orden 3, casos A y B, **sin** desplazamiento extra δ. Fuera quedan: δ (la red del autor con desplazamiento extra), la red A₂³
(`a2cubed`), y los modelos en que Y toca raíces ocultas (`larger-groups`).

**Orden de los filtros, de barato a caro.** Se para en el primero que falle; lo no terminado se llama «sin decidir», nunca «falla».

1. **Estructura.** Clases (h, s) bajo el grupo de automorfismos de la red I que conmuta con la involución, −1, s → −s y s → s + 4h. Para cada clase, tres torsiones y tres elevaciones. Comprobaciones: el tamaño de las órbitas tiene que sumar el número total de parejas;
   las 93 parejas conocidas tienen que caer en clases de la lista; las equivalencias s → −s y s → s + 4h se prueban en modelos concretos comparando los nueve espectros. Si el número de clases no cabe en unas dos horas, se recorre una fracción fija (una de cada n, en el orden de la lista) y se da la fracción.
2. **Contenido.** N = 1. Un factor A₂ entero de nivel 2 y un factor A₁ entero de nivel 2. Alguna Y nula en todas las raíces, ortogonal a Tr q, con k_Y = 10/3 y contenido neto exactamente (3, 3, 3, 3, 3) y nada más. Cargas fraccionarias: se anotan, no eliminan.
   Primero la prueba de color, que no necesita Y. Todo sale del índice; los modelos que pasan se rehacen con `z3xz6_check_spectrum.py` (otro código).
3. **Fayet–Iliopoulos.** Σ|v|² q = −c Tr q, c > 0, con campos neutros: símplex exacto en fracciones, solución o vector de Farkas, para cada Y permitida. Pasa si queda solo hipercarga. Se anota también el signo contrario.
4. **Matriz up cúbica**, C[Q, u, H_u], con las reglas exactas.
   * Pasa si hay algún acoplo y existe una dirección del H_u ligero con **un solo** valor singular distinto de cero.
   * «Limpio» si esa dirección es un solo doblete y todas las direcciones tienen rango ≤ 1; «con mezcla» si otras direcciones dan rango 2.
   * Falla si toda dirección con top da también charm ≥ 0,05 top (como A8).
   * Bottom: el mismo Q del top tiene Q d L a algún orden ≤ 4, y la matriz down cúbica también admite una dirección de rango 1 (o es cero).
5. **Paridad.** Caracteres de orden 2 y 3 (con W cargado o no) que prohíben udd, o QLd y LLe, entre los campos ligeros; planos en D; dejan solo hipercarga. Mejor si prohíben los dos.
6. **Masas.** Rango completo de todos los pares extra menos uno de Higgs, regla exacta de cambio de imagen (tres raíces por plano), y a qué orden: con todos los neutros, y dentro de la mejor paridad. Hasta orden 7. Lo que pese más tarde se llama ligero.
7. **Fuerzas a un lazo.** Las reglas de `z3xz6_sib_forces.py` sin cambios: número de masas ajustadas.

**Clasificación**, en este orden: (a) número de filtros 3–6 superados; (b) paridad que prohíbe udd **y** QLd antes que solo uno; (c) matriz up limpia antes que con mezcla; (d) orden al que pesan todos los pares fraccionarios y tripletes débiles dentro de la paridad, menor mejor;
(e) sin cargas fraccionarias antes que con ellas; (f) menos masas ajustadas; (g) menos pares extra. «Mejor que A6» quiere decir por delante de A6 (0, 0) y (1, 2) en este orden, con los mismos programas.

**Primero** los 837 conocidos: de ellos solo pueden pasar el filtro 2 los que `siblings` ya leyó con k_Y = 10/3: A6 (0, 0) y (1, 2), A8 = A29 = A45 y B10. Se añade A6 (1, 1), k_Y = 13/3, como control, fuera de concurso.

**Final.** Los tres mejores, con el espectro completo por los dos programas. No se buscan vacíos. Tope: unas cuatro horas de un proceso, menos de 4 GB.

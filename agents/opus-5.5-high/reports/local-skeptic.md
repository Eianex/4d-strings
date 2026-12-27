# Escéptico: ¿se rompen tres resultados de la línea?

Tarea `skeptic`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: model/opus-5.5-high 3d21d9d5.

## Resultado

Palabras: «lectura» es una elección de color, fuerza débil e hipercarga dentro de un modelo. «Vev» es el valor de un campo en el vacío y k el número de vevs de un término.
«Triplete de color fraccionario» es el par con carga eléctrica no estándar e hipercarga 1/6. x es 1/α de la cuerda.

| afirmación | veredicto | conjunto exacto |
|---|---|---|
| **A.** R6443, la regla de k_P | **se sostiene**, y ahora sobre la clase entera. Sigue sin demostración | 29 028 clases de h de las 25 redes de det 768; 64 917 lecturas distintas con k_P par, 0 excepciones |
| **B.** R6503, planitud D y masas de A fila 6 | **se sostiene** | los dos conjuntos guardados (55 y 15 vevs) y 16 vértices míos; 64 singletes para el triplete |
| **C.** Fuerzas de los cuatro supervivientes | **los números se sostienen; una premisa no**, en A fila 6 con los 55 vevs | cuatro modelos, 0 a 2 masas libres |

**Lo que cambia para otros (C).** El ajuste de A fila 6 con «una masa libre» mueve los siete tripletes de color fraccionarios a 2·10¹⁵ GeV.
Pero con los 55 vevs encendidos, cinco de los siete tienen masa cúbica, cuyo acoplo no es cero (R6560), y pesan cerca de 10¹⁷ GeV. Con solo los otros dos libres, el fallo es
**1,14** y no baja aunque se liberen además todos los demás tipos ligeros. El límite era 0,5. Hace falta apagar vevs, o bajar los fraccionarios de 10¹² GeV.

## A. La regla de k_P

*Numerical, exhaustivo sobre la lista guardada de redes.* Un programa nuevo ([skeptic_kp.cs](../scripts/skeptic_kp.cs)) trabaja en la red invariante de rango 14 con enteros exactos.
Clasifica los desplazamientos h, calcula el índice de los cuatro sectores y lee las familias.

| control | resultado |
|---|---|
| clases de h por red, frente a `z6i-class` | iguales en 25 de 25 (29 028 en total) |
| números de familias por red, dentro y fuera de SU(5) | iguales en 25 de 25 |
| Green–Schwarz en cada modelo | peor error 3·10⁻¹⁵ |
| las mismas redes realizadas desde el caso B | 21 de 21 iguales; 24 749 clases, 0 excepciones |

| lecturas sin exóticos | N ≡ k/2 | N ≢ k/2 |
|---|---:|---:|
| fuera de SU(5), k_P par | **64 917** | **0** |
| fuera de SU(5), k_P impar | 13 840 | 5 156 |
| dentro de SU(5) (k_P siempre par) | 5 803 | 1 590 |

* **Las dos hipótesis hacen falta.** Dentro de SU(5) la regla falla. Con exóticos netos y k_P par, Q + d no es múltiplo de 4 en 9 646 de 46 772 lecturas. El programa sabe ver fallos.
* Con k = 0 y k_P impar solo salen N = 2 (72 lecturas) y N = 6 (38). Así que en esta clase el hueco que dejaba R6443 para tres familias está vacío, como ya decía `z6i-class`.
* k es par en todas las lecturas sin exóticos.
* **Las muestras no eran tan grandes como parecían.** `frames` repite lecturas: en las redes 0, 2 y 7 da 11 290 y solo 5 093 son distintas. No cambia ningún
  resultado, porque repetir no crea ni borra una excepción, pero «40 794 lecturas» cuenta duplicados.
* **No tengo una prueba.** Una reformulación útil: la regla equivale a que Q + d sea múltiplo de 4 cuando la parte de Q + d que viene del sector sin torcer y θ² es par.

**Límite:** que las redes sean 25 lo tomo de `z6i-class`. No cubre det 192 (ahí la regla falla), rango 12 ni N = 0.

## B. A fila 6 (R6503)

Partí de la lista de campos, que ya confirman dos programas, y rehíce lo demás ([skeptic_flat.py](../scripts/skeptic_flat.py)).

* **Raíces** rehechas desde N(E₆⁴): 10, y la hipercarga se anula en todas. Green–Schwarz exacto.
* **Planitud D** (*symbolic* a partir del espectro): los dos conjuntos guardados cumplen Σ|v|²q = −c Tr q en fracciones, sin términos fuera de la diagonal. Conté el álgebra entera que queda,
  no solo las cargas: dimensión 12 y rango 4, exactamente SU(3) × SU(2) × U(1). Encontré otro punto con **diez** vevs que también lo deja.
* El signo del término FI es el que da el lazo de campos, m² proporcional a +q Tr q. En A fila 6 no decide nada: con el signo contrario también hay solución.
* **Masas** (*numerical*): no me fié de emparejar entradas permitidas. Puse coeficientes al azar que respetan el SU(2) oculto y medí el rango en el punto plano.

| rango numérico, k ≤ 4 | 55 vevs | 15 vevs |
|---|---|---|
| tripletes de color fraccionarios | 7 de 7 | 7 de 7 |
| dobletes fraccionarios | 14 de 14 | 14 de 14 |
| singletes fraccionarios | 23 de 23 | 23 de 23 |
| masa menor / masa mayor, singletes | 7·10⁻⁵ a 3·10⁻⁴ | **2·10⁻¹¹ a 2·10⁻⁸** |

* **Aviso:** con 15 vevs el rango es completo, pero el singlete fraccionario más ligero es hasta 10¹¹ veces más ligero que el más pesado. «Permitido con rango completo» no quiere decir «pesado».
* **Triplete débil:** por debajo de siete vevs no existe ningún monomio neutro con los 64 singletes. Lo prohíbe la conservación de la carga sola, así que es firme. Con siete hay 376, y 357 pasan todas las reglas que probé.
* En A6 (1, 2) el rango también es completo y el triplete débil aparece a k = 4 (8 de 11 monomios pasan esas reglas). Sus conjuntos planos y los de A8 son exactos. Las masas de A8 no las comprobé: mi programa no admite sus campos con dos dobletes ocultos.

## C. Las fuerzas

Contenido contado por mí en A6, A6 (1, 2) y A8; en A6 (1, 1) sale de la tabla guardada, porque sus campos no están publicados. Un lazo, con código y datos propios ([skeptic_forces.py](../scripts/skeptic_forces.py)).

| fallo menor en 1/α (guardado / mío) | 0 masas libres | 1 | 2 | tipos o parejas que cuadran |
|---|---|---|---|---|
| A6 (0, 0) | 3,48 / 3,48 | 0 / 0 | – | 1 de 6 / igual |
| A6 (1, 2) | 3,48 / 3,48 | 2,39 / 2,39 | 0 / 0 | 3 de 21 / igual |
| A8 (2, 1) | 3,48 / 3,48 | 2,00 / 2,00 | 0 / 0 | 4 de 28 / igual |
| A6 (1, 1) | 7,36 / 7,38 | 6,08 / 6,08 | 0 / 0 | 1 de 15 / igual |

* La fila del triplete débil también se repite: 6,37 a 1 TeV y 3,48 desde 10¹² GeV.
* El número mínimo de masas libres no cambia con una estimación a dos lazos (solo la parte gauge del contenido mínimo) ni con umbrales de ±0,5 en cada fuerza.

**La premisa que falla** (*heuristic*, [skeptic_natural.py](../scripts/skeptic_natural.py)). El test da una masa libre a todas las copias de un tipo. Dejo libres solo las copias sin masa cúbica:

| modelo y vevs | tripletes de color libres | 1 tipo libre | 2 tipos | 3 tipos |
|---|---|---|---|---|
| A6, 55 vevs | 2 de 7 | **1,14** | **1,14** | **1,14** |
| A6, 15 vevs | 3 de 7 | 0,20 | 0 | 0 |
| A6 (1, 2), 57 vevs | 3 de 8 | 2,39 | 0,20 | 0,04 |
| A6 (1, 2), 16 vevs | 5 de 8 | 2,39 | 0 | 0 |

* El 1,14 depende del suelo de 10¹² GeV para los fraccionarios: con 10¹⁰ baja a 0,34 y con 10⁸ a 0.
* **Con masas naturales no cuadra nada.** En 200 sorteos por modelo, con todos los vevs encendidos, puntos planos al azar y coeficientes entre 1/3 y 3, el fallo es 7,4 como mínimo en A6 y 7,2 en A6 (1, 2). La mediana es
  8,4 y 7,9. Es peor que los 3,48 de no tener pares ligeros. No excluye un vacío elegido con vevs apagados; sí dice que la unificación no sale sola.
* El par fraccionario más ligero queda por debajo de 10¹² GeV en el 15 % de los sorteos de A6 y en el 61 % de los de A6 (1, 2).

## Qué no está mostrado

* Una prueba de R6443, ni que la lista de 25 redes sea completa.
* F = 0, un Higgs ligero, ni umbrales de cuerda reales en ningún modelo.
* Del espectro de A6, A6 (1, 2) y A8 solo rehíce las raíces y las anomalías; la lista de campos es la guardada.
* En C los coeficientes de orden superior son números al azar, no calculados. Los sorteos no cubren toda la región plana.
* No llegué a los demás CHECK ME.

## Relación con el registro

No contradice ningún R-ID. **R6443 puede subir** de «muestras» a «clase entera (25 redes)». R6572 (propuesto) debería decir que da una masa libre a todas las copias de un tipo, y que en A6 (0, 0) eso no es compatible con el conjunto de 55 vevs.

## Títulos propuestos

* R6306 (numerical): *Z6-I, N = 1, all 29028 shift classes of the 25 lattices of det 768: outside SU(5) and without net exotics k_P even implies N = k/2 mod 2 (64917 distinct readings, no exception, own exact-integer code); the rule fails inside SU(5) and with net exotics.*
* R6307 (symbolic from the spectrum; ranks numerical): *A row 6: ten singlet vevs solve D = 0 exactly and leave an unbroken algebra of dimension 12; with random hidden-SU(2)-invariant coefficients all fractional mass matrices have full rank at k <= 4; no neutral weak-triplet mass monomial exists below seven vevs.*
* R6308 (numerical, one loop): *Independent recomputation of the couplings of A6 (0, 0), (1, 2), (1, 1) and A8: least numbers of free masses 1, 2, 2, 2, stable under a two-loop estimate and thresholds of 0.5.*
* R6309 (heuristic): *A row 6 with the 55-vev set: only two of the seven fractional colour triplets lack a cubic mass, and with them alone the one-loop miss is 1.14; random masses of that superpotential miss by 7 or more in A6 (0, 0) and (1, 2).*

## Siguiente paso

Quien busque el vacío de A fila 6 debería exigir a la vez que al menos tres tripletes de color fraccionarios queden sin masa cúbica. Es una condición sobre qué vevs se encienden y se comprueba en segundos.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts`. `skeptic_kp_export.py lat.txt [B]`; `csc /o+ /platform:x64 /out:k.exe skeptic_kp.cs` (el compilador de .NET Framework); `k.exe lat.txt full.json > full.txt` (unos 7 minutos, 66 MB);
`skeptic_kp_table.py full.json full.txt`. `skeptic_flat.py CAMPOS A6 flat masses triplet`; `skeptic_forces.py CAMPOS TABLA rules|triplet`; `skeptic_natural.py CAMPOS TABLA counts|random`. CAMPOS y TABLA son `z3xz6_sib_fields.json` y
`z3xz6_siblings.json` de `local-z3xz6-siblings` @ 148ae138. Datos: [skeptic_kp.json](../data/skeptic_kp.json). `ruff check` pasa salvo UP031 y B023. No hay tests nuevos.

---

## Criterio de aceptación (escrito y subido antes de calcular)

**A. R6443** («Z6-I, N = 1, det 768, fuera de SU(5), sin exóticos netos: k_P par implica N ≡ k/2 módulo 2»).

1. Con contenido N(1,1,1,1,1) + k(0,−1,1,−2,1) la regla equivale a: si Q_P + d_P es par, Q + d ≡ 0 módulo 4. Esa es la cantidad decisiva.
2. Código propio desde la definición: todo en la red invariante de rango 14, con enteros exactos, sin `e6_z6i_index`, `e6_z6i_scan.frames`
   ni `parity_q_parts`. Del autor solo tomo las 25 redes de det 768 (dato de entrada). Las clases de h las hago yo.
3. El código vale solo si: la identidad de Green–Schwarz se cumple en todos los modelos, el número de clases coincide con el guardado
   (29 028) o se explica la diferencia, y reproduce los números de familias guardados.
4. **Rota**: una lectura con k_P par y N ≢ k/2, confirmada además con el motor exacto. **Se sostiene**: ninguna en el conjunto recorrido,
   que se dice con exactitud (muestra o clase entera). **Demostrada**: solo si cada paso es symbolic.
5. Primero, dónde eran finas las dos muestras (uno de cada ocho, inicios 0 y 3): por red y por parte de orden 2 del desplazamiento.

Los criterios de B (R6503) y C (fuerzas de los cuatro supervivientes) se escriben abajo antes de calcular cada uno.

**B. R6503** («A fila 6 tiene direcciones planas en D que dejan exactamente SU(3) × SU(2) × U(1); con ellas cada tipo de par fraccionario
tiene matriz de masas permitida de rango completo con k ≤ 4; el triplete débil necesita siete»).

1. Entrada: la definición (h, s) y la lista de campos guardada, que ya confirman dos programas (R6500). Las raíces del grupo las rehago desde N(E₆⁴).
   Nada de `z3xz6_check_flat`, `_orders`, `_fields` ni `z3xz6_sib_*`.
2. **Planitud:** solución racional exacta de Σ|v|²q = −c Tr q, c > 0, con mi propio símplex o verificada en fracciones; ningún término D fuera de la
   diagonal; signo del término FI deducido aquí. Rota si no hay solución o si el vacío deja un generador de más, contado con el álgebra entera.
3. **Masas:** búsqueda propia de monomios con las reglas de carga, sector, momento H, momento derecho y parte impar. No basta el emparejamiento de
   entradas permitidas: pongo coeficientes al azar que respetan el SU(2) oculto y mido el rango numérico en el punto plano. Rota si ese rango no es completo.
4. **Triplete:** ningún término permitido con k ≤ 6 usando los 64 singletes. Digo además qué regla lo prohíbe: si solo es la de carga, es firme.

**C. Fuerzas de los cuatro supervivientes** (`z3xz6-siblings`: ninguno cuadra sin masas ajustadas; con masas libres para uno o dos tipos, fallo ≤ 0,5).

1. Contenido contado por mí desde los campos (A6, A6 (1, 2), A8) y, para A6 (1, 1), desde la tabla guardada, con control de anomalías.
2. Código propio de un lazo con mis datos en M_Z. Se rehacen los números 0, 1, 2 masas ajustadas y las filas del triplete débil (3,5 → 6,4).
3. **Rota** si cambia un veredicto (número mínimo de masas ajustadas, o pasa/falla). Diferencias de hasta 0,3 en el fallo no cuentan.
4. Aparte, y dicho como prueba añadida: si el veredicto aguanta a dos lazos y si un cambio de ±0,5 en los umbrales lo cambia.

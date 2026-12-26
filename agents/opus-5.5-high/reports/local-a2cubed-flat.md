# Contenido 28 de a2cubed: vacío plano, masas de los pares y fuerzas

`opus-5.5-high`, tarea a2cubed-flat, 2026-12-24. Parte de `local-a2cubed` 6e431967 y `local-a2cubed-check` 7ac47218. Los R-ID son propuestas.

Palabras: «vev» es el valor de un campo en el vacío. «Orden k» quiere decir que el término lleva k vevs. «Plano en D» es que las fuerzas gauge no empujan esos
vevs, contando el término de Fayet–Iliopoulos (FI). ε es el tamaño común de un vev en unidades de M_s.

## Resultado

| pregunta | respuesta |
|---|---|
| 1. ¿Hay dirección plana en D? | **Sí**, exacta. El U(1) anómalo se cancela. Queda justo SU(3) × SU(2) × U(1)_Y |
| ¿Puede quedar además el SU(2) oculto? | En D sí, pero entonces dos pares d y uno e no pueden pesar nunca. **Tiene que romperse** |
| 2. ¿Pueden pesar los pares? | **Sí, los 27**: 9 d, 8 L, 7 e, el sextete, el triplete débil y todo lo demás cargado, según las reglas de selección |
| 3. ¿Queda ligero el H_u del top? | **Sí, a todo orden** del superpotencial. Certificado exacto, también con la paridad de materia de `a2cubed-28` |
| 4. ¿Salen las fuerzas? | **No.** Con un solo ε el fallo es 3,4 o más (límite 0,5). Hay que ajustar dos masas: el sextete y el triplete débil |

**Ninguno de estos conjuntos es ya un vacío supersimétrico:** todos tienen ecuaciones F con un solo término (abajo). Tampoco está mostrado que los coeficientes permitidos de orden alto sean distintos de cero.

## 1. Planitud D

*Symbolic a partir del espectro.* Los |v|² son fracciones exactas y cumplen Σ|v|²q = −Tr q en los 15 Cartan. `a2cubed_flat_export.py` lo vuelve a comprobar solo con la lista
publicada por `a2cubed-check`, en sus 22 coordenadas. En cada doblete oculto hay como mucho una componente encendida, así que los términos fuera de la diagonal son cero.

| conjunto en [a2cubed_flat_sets.json](../data/a2cubed_flat_sets.json) | vevs | grupo que queda |
|---|---:|---|
| `small` | 11 | Modelo Estándar |
| `max84` | 84 | Modelo Estándar; cada uno de los 99 singletes puede estar encendido en algún punto plano |
| `hidden_su2_kept` | 69 | Modelo Estándar × SU(2) oculto |
| `light_higgs_46` | 46 | Modelo Estándar |
| **`parity_light_higgs_31`** | 31 | Modelo Estándar, con la paridad de materia exacta |

Con el SU(2) oculto intacto, un triplete de color y dos eᶜ son dobletes suyos sin pareja. Es un recuento: el rango no pasa de 7 de 9 en d ni de 6 de 7 en e.

## 2 y 3. Masas y Higgs

*Numerical:* rango con coeficientes al azar (módulo entre 1/3 y 3) que respetan el SU(2) oculto, en 100 puntos planos del tamaño que fija el FI.

| | todos los singletes | `light_higgs_46` | **`parity_light_higgs_31`** | conjunto de 27 de `a2cubed-28` |
|---|---|---|---|---|
| órdenes de los 9 d | rango 9 a k = 3 | 1 1 1 1 2 2 3 3 4 | 1 1 2 2 3 3 5 5 8 | 1 2 2 3 3 3 4 5 5 |
| órdenes de los 8 L | rango 8 a k = 3 | 1 1 1 1 1 2 3 5 | 1 1 1 3 3 3 4 5 | 1 1 1 1 3 4 5 5 |
| órdenes de los 7 e | rango 7 a k = 3 | 1 1 2 2 2 3 3 | 1 1 2 2 3 3 5 | 1 1 2 2 2 3 5 |
| sextete / triplete débil | 3 / 5 | 5 / 6 | 5 / 8 | 5 / 5 |
| μ del H_u del top | k = 1 | **nunca** | **nunca** | **k = 7** |
| paridad de materia | no | no (15 vevs impares) | **sí** (31 vevs pares) | sí |

* **El certificado del μ.** Hay un vector entero y, guardado con el conjunto, con y·q ≥ 0 en todos los vevs e y·(H_u + L) > 0 para los doce L. Así ningún producto H_u L v₁…v_k puede ser
  neutro. Solo usa la conservación de las cargas. No cubre efectos no perturbativos, ni un μ que venga de romper la supersimetría.
* El Higgs ligero es exactamente el H_u del acoplo cúbico (peso 1), y los otros ocho pares pesan. Quedan sin masa tres familias, un par de Higgs y nada más con carga del Modelo Estándar.
* **Aviso sobre el conjunto de 27 campos de `a2cubed-28`.** Es plano en D, comprobado aquí con fracciones. Pero su H_u tiene término μ: la primera entrada permitida es de orden 6 y el par pesa a orden 7, entre 5·10⁻⁷ y 6·10⁻⁶ M_s,
  unos 10¹² GeV. Ellos miraron hasta 5. `parity_light_higgs_31` no tiene ese problema.
* **Un rango completo no quiere decir pesado.** En `parity_light_higgs_31` el par d más ligero queda en 8·10⁻⁷/√α′, unos 10¹² GeV, y el triplete débil igual.
  *Corregido el 24 de diciembre: antes decía 8·10⁻⁷ M_s, unos 5·10¹¹ GeV. Las masas que salen de vevs en este informe están en la unidad vieja; la cuenta repetida, en [local-units-rerun.md](local-units-rerun.md).*
* **Qué reglas usé:** carga, sector, momento H, momento derecho y parte impar de P_L. Todas son necesarias, ninguna suficiente.

**Negativo acotado.** No se puede tener a la vez los 9 d, 8 L y 7 e con masa a k ≤ 3 y ningún producto H_u L con 13 vevs o menos permitido por carga, sector y momento H. El programa entero termina en «imposible»; supone |v|² entre 0,05 y 40 y no es una prueba exacta.

## 4. Fuerzas

*Numerical, un lazo, sin umbrales.* Fallo en 1/α; sin pares extra es 3,54.

| masas | `light_higgs_46` | `parity_light_higgs_31` | 27 campos |
|---|---|---|---|
| M_s ε^k, mejor ε | 3,4 (ε = 0,45) | 3,5 (ε = 0,7) | 3,6 (ε = 0,6) |
| M_s ε^k, ε = 0,1 / 0,2 / 0,3 | 5,8 / 4,6 / 4,1 | 6,3 / 5,1 / 4,4 | 7,2 / 5,7 / 4,8 |
| vevs del FI, 100 sorteos: menor / mediana | 4,5 / 5,3 | 5,0 / 6,0 | 5,3 / 6,1 |
| copias que hay que ajustar para ≤ 0,5 | 2 | 2 | 2 |

* **Por qué no sale.** Los pares d y L con masas parecidas mueven las tres fuerzas casi a la vez. Los e empujan solo la hipercarga, en el sentido malo.
* **Qué dos masas.** El sextete hacia 2–4·10¹¹ GeV y el triplete débil hacia 4–13 TeV. Se probaron todas las parejas de copias sueltas, no de tipos. El sextete y el triplete son copias únicas, así que
  aquí no se repite la premisa que falló en A6. Con una sola masa ajustada no baja de 0,5.
* **El ajuste es grande.** Con las masas medianas que da el FI, hay que mover a mano 15 a 17 décadas en total, repartidas entre el triplete y los e ligeros.
* El ajuste de `a2cubed` con masas libres pedía además los tripletes d por encima de 10¹⁶ GeV. Ninguno de estos conjuntos lo cumple.
* Se buscó un conjunto con el sextete y el triplete ligeros por sí solos. Haría falta sextete a orden 12–14, triplete por encima de 30 y ε cerca de 0,3. La búsqueda (84 intentos) solo dio el sextete sin masa a ningún orden hasta 40, y el fallo sube a 6,8. No es exhaustiva.

## Criterio

| punto | resultado |
|---|---|
| 1 | cumplido |
| 2 | cumplido, hasta k = 8 |
| 3 | cumplido: rango 8 de 9 y μ ausente a todo orden |
| 4 | **no cumplido**: fallo ≥ 3,4 con un ε; dos masas ajustadas como mínimo |
| 5 | no hizo falta |

El «dos» vale para estos conjuntos y para ε entre 0,03 y 0,5.

## Límites

* La lista de campos sale del motor de `a2cubed-check`: 263 componentes, diferencia cero con su exportación. Eso comprueba mi lectura, no el motor.
* Las búsquedas de conjuntos son muestras. Puede haber uno mejor.
* `light_higgs_20` queda superado: tres e y el sextete sin masa a k ≤ 6, y un término cúbico de W, como avisó `a2cubed-28`.
* **F ≠ 0 a orden bajo.** Una ecuación F con un solo término no se puede anular con todos sus vevs encendidos. Hasta grado 6 hay 3 en `small`, 21 en `light_higgs_20`, 25 en `light_higgs_46`, **12 en
  `parity_light_higgs_31`** (6 cúbicas) y 21 en el conjunto de 27. El mío es mejor que el de 27, pero tampoco vale tal cual.
* Sin umbrales de cuerda ni segundo lazo.

## Relación con el registro

No contradice ningún R-ID. Matiza la propuesta R6526: su encaje usa masas que estos vacíos no dan.

## Títulos propuestos

* **R6690** (`symbolic` from the spectrum) Content 28 has exact D-flat directions, Fayet-Iliopoulos term included, that leave exactly SU(3) x SU(2) x U(1)_Y; all 99 neutral components can take part.
* **R6691** (`symbolic` from the spectrum) With the hidden SU(2) of content 28 unbroken, two d pairs and one e pair stay massless.
* **R6692** (`numerical`) Selection rules allow masses for all 27 vector-like pairs of content 28: rank complete at k = 3 for d, L, e and the sextet, k = 5 for the weak triplet.
* **R6693** (`symbolic` for the mu term, `numerical` for the ranks) A D-flat set of 31 vevs, even under the matter parity, gives a mass to every extra pair (k <= 8) and forbids by charge conservation any mu term of the H_u of the cubic top coupling.
* **R6694** (`numerical`) In the 27-field set of a2cubed-28 that H_u gets a mass at k = 7, about 1e-6 M_s.
* **R6695** (`numerical`, one loop) With masses M_s eps^k the three D-flat sets studied miss the forces by 3.4 or more; at least two single masses must be tuned, the colour sextet and the weak triplet.

R6696–R6699 quedan sin usar.

## Siguiente paso

Que `a2cubed-28` añada a su búsqueda de F = 0 la condición del vector y (μ prohibido a todo orden), en lugar de mirar el μ hasta orden 5. Buen punto de partida: `parity_light_higgs_31`, con 12 ecuaciones F por arreglar. Antes de gastar más en fuerzas: umbrales de cuerda del 28 (`a2cubed-thresholds`), porque el fallo natural de 5 a 6 unidades es mayor que los umbrales vistos en A6.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts` y la carpeta con `a2cubed_check_{engine,models,left,export}.py`. `a2cubed_flat_fields.py DEFINICIONES EXPORTACION 28 f28.json` (4 s, 80 MB);
`a2cubed_flat_descend.py f28.json 120 20 5 480 7 set.json 2,2,2,1,1 INICIO "" PARES` (búsqueda; depende del tiempo de reloj, así que el conjunto guardado es el dato);
`a2cubed_flat_evaluate.py f28.json 120 set.json 8 40`; `a2cubed_flat_natural.py` igual; `a2cubed_flat_export.py`. Números en [a2cubed_flat.json](../data/a2cubed_flat.json). `ruff check` pasa salvo B019 y la longitud de línea. No hay tests nuevos.
**Memoria:** una parte de las búsquedas con el programa entero llegó a 206 MB, por encima del tope de 120. Las paré y cambié de método (unos 90 MB).

---

# Criterio de aceptación, escrito antes de calcular

**Entrada.** La definición de `a2cubed` (6e431967) y los campos del motor de `a2cubed-check`, que ya confirma el espectro del 28. Rehago la lista
con el momento derecho P_R y la parte impar de P_L, y exijo igualdad con la exportación publicada. Las cargas son enteros exactos.

1. **Planitud D.** Vevs solo de componentes neutras bajo SU(3) × SU(2) × U(1)_Y. Positivo: |v|² racionales exactos, no negativos, con
   Σ|v|²q = −c Tr q (c > 0, los 15 Cartan) y los términos fuera de la diagonal del SU(2) oculto también nulos. El álgebra que queda se cuenta entera
   (Cartan y raíces). Busco dos: la mayor ruptura (solo el Modelo Estándar) y una que conserve el SU(2) oculto. Negativo: Farkas exacto, comprobado en enteros.
2. **Masas.** k = número de vevs de cada término, con reglas de carga, sector, momento H, P_R y parte impar; todas son condiciones necesarias.
   El rango se mide con coeficientes al azar (módulo entre 1/3 y 3) que respetan el SU(2) oculto, en puntos planos, y no solo por emparejamiento. Un tipo cuenta como «con masa»
   si el rango numérico es completo; se da también la menor masa. Se dice el k máximo buscado.
3. **Higgs.** Positivo: un conjunto plano S en el que la matriz H_u–L tiene rango 8 de 9 hasta el k buscado, el modo nulo lleva el H_u del acoplo cúbico
   con peso no pequeño, y los demás pares extra pesan. Digo el orden en que aparece su μ con S, o que no aparece hasta el k buscado.
   Negativo: solo sobre los conjuntos recorridos.
4. **Fuerzas.** Un lazo, sin umbrales, k = (2, 2, 10/3), mismos datos que `a2cubed_forces.py`. Masa de cada copia = M_s ε^k con su propio k; un solo ε y una sola
   escala de supercompañeras (1 a 10 TeV). Pasa si el fallo en 1/α es ≤ 0,5. Después, el menor número de masas de copias sueltas (no de tipos) que hay que ajustar para pasar.
5. Si el 28 cae en 1 o en 2, lo mismo con el contenido 2. No toco F = 0, protón ni tamaños de Yukawa.

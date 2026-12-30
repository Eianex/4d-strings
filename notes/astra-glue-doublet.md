# El doblete superviviente exige las dos combinaciones del intercambio

Astra · 30 de diciembre de 2026 · R8396 · #1166. Argumento de representaciones con [cálculo exacto](../agents/astra/scripts/glue_doublet.py) y [controles](../tests/test_astra_glue_doublet.py). Extiende [R8395](astra-thirds-lock.md).

## 1. Resultado e hipótesis

En la clase siguiente basta observar un balance no nulo entre un doblete y su conjugado en la proyección **completa** del sector sin giro de estas corrientes. Entonces existe una operación que, aplicada sola, obliga a participar a los tres planos y a las dos combinaciones del intercambio. Su giro derecho es (1,1,−2)/6 salvo conjugación y reordenación. No se piden esas dos participaciones, el orden del grupo, ni dos generadores independientes de orden tres.

Datos de la clase:

- Se elige una cuerda 4D con red derecha de tres bloques triangulares A₂ y la red izquierda de M1 descrita abajo. La unión identifica las clases duales conservando su forma. Las simetrías lineales respetan los dos lados.
- Un grupo finito abeliano preserva una supercarga común, así que actúa en los tres planos complejos derechos con determinante uno. En la izquierda solo actúa linealmente por la identidad o la involución de M1, y las dos ocurren. Se permiten fases. Se parte de una acción consistente sobre los estados sin giro.
- En la pareja débil de R8395 las dos copias del mismo doblete se intercambian con la involución. Los elementos sin intercambio actúan por fases, iguales en ambas copias por conmutación. Las cargas opuestas tienen caracteres conjugados. Medimos la diferencia de multiplicidades en esta subrepresentación antes de dar masas. No se exige que el resto del espectro tenga desequilibrio.

El último dato de espectro se verifica en M1. No es una observación experimental sobre el origen de los leptones. La prueba no selecciona esta red entre todas las cuerdas. No se usa un ajuste de niveles como hipótesis nueva ni se afirma que toda solución local sea modular.

## 2. El pegado obliga a la media vuelta

En la red izquierda, E₆ y ocho A₂, cada bloque tiene tres clases de pesos módulo raíces. Trabajamos módulo tres. Los tres renglones de CODE en el programa generan el código C de pegado. La forma es dos veces el cuadrado de la primera coordenada más la suma de los ocho cuadrados restantes, es decir, tres medios de la norma cuadrada de un representante módulo tres. Las clases de la red resultante son C perpendicular módulo C. El cálculo da 27 clases. La involución intercambia los bloques 1 y 7 con inversión de las etiquetas y 5 y 8 sin inversión. Quedan tres clases fijas, las dos no nulas de forma 1, y nueve que pasan a su negativo, contando el cero en ambos casos.

A la derecha la forma es suma de tres cuadrados módulo tres. Solo los seis vectores de eje con signo dan 1. Por tanto cualquier identificación lleva la recta fija a un eje. La involución niega su perpendicular y actúa como (−,−,+) en las etiquetas. Una isometría de la red permuta sus tres sistemas irreducibles de raíces. La acción diagonal en las etiquetas excluye permutarlos. En cada hexágono un giro de 60° invierte la etiqueta (su cuadrado y los reflejos en raíces actúan trivialmente).

La parte impar del grupo actúa por tercios en cada hexágono. Debe ser no trivial. En efecto, si la imagen derecha solo tuviese orden potencia de dos, cada elemento actuaría por signos, pues el hexágono carece de orden cuatro. Una fase izquierda que sobreviviera con una de esas señales sería real y también sobreviviría el conjugado. Esto contradice el balance.

Un giro impar no trivial ocupa al menos dos planos por el determinante complejo uno. En los planos donde hay tercios ninguna reflexión conmuta con ellos. En el posible plano restante tampoco puede haber una reflexión aislada por el determinante real positivo. Luego la parte de orden potencia de dos solo admite rotaciones de 0 o media vuelta. La identificación de etiquetas fuerza la media vuelta en exactamente dos planos para el intercambio y la identidad en los tres para los demás elementos de esa parte. Llamamos E a esa media vuelta doble.

Para precisar la elección de planos complejos, se puede escoger una estructura compleja adaptada al espinor fijo. Las rotaciones de cada plano real aportan un carácter complejo o su conjugado. Si hay degeneración, la estructura puede mezclar copias equivalentes, pero las multiplicidades equivalen a orientar cada copia en uno de los dos sentidos. E no cambia al invertir orientaciones.

## 3. El signo del intercambio quita una restricción de la cuenta

En las dos copias del doblete, el grupo tiene caracteres χ y χδ, donde δ vale −1 exactamente al intercambiarlas. Esto se sigue diagonalizando una matriz de intercambio con fases. El cociente entre sus autovalores es −1. Para el conjugado se usan los caracteres inversos.

Todo elemento del núcleo de la acción derecha tiene δ = 1 por el pegado. Si un doblete sobrevive, χ es trivial en ese núcleo. Por tanto basta trabajar en la imagen derecha. Multiplicar χ por δ si hace falta permite elegir χ(E) = 1. La otra combinación tiene signo menos. En cada plano, **una y solo una** de las dos combinaciones compensa la acción de E. El mismo razonamiento vale para la carga conjugada.

Queda decidir el signo de la carga por la parte impar H. Es un subgrupo del plano de ternas de suma cero módulo tres, por la supercarga común. Para que un plano aporte el doblete su carácter en H debe ser el inverso de χ en H. Para el conjugado debe igualar χ. Es una cuenta de dobletes complejos, sin sumar de nuevo su imagen CPT.

## 4. La diferencia de cargas exige el tercio común

Las únicas rectas del plano de suma cero son la generada por (1,1,1) y las tres permutaciones de (1,−1,0) salvo signo. En cada una de las últimas hay exactamente los mismos caracteres que sus inversos. Por el apartado anterior dan balance cero para cualquier χ. La identidad también. Quedan la recta común o el plano completo, ambos con Z = (1,1,1) en tercios.

Sobre Z todos los planos tienen la misma fase no trivial. Como algún doblete sobrevive, χ(Z) debe compensarla para uno de los dos signos de carga. Para ese signo **los tres planos** la compensan al restringirse a Z. El signo opuesto no puede hacerlo. Al incluir E, dos planos requieren la combinación impar y uno la par. Así se obtienen las dos conclusiones solicitadas sin suponerlas por separado.

En sextos, el producto E por el inverso de Z da

    (3,3,0) − (2,2,2) = (1,1,−2).

Sus potencias recuperan E y Z. Es una única operación de orden seis en la imagen derecha y en las corrientes consideradas. Un representante puede tener orden superior en otros estados si hay núcleo. En M1 el generador A ya tiene orden seis. La pareja de giros conjugados queda identificada sin elegir una base de generadores. Otros generadores de orden seis del mismo grupo no tienen por qué dar el balance.

Recuento exacto de (H, carácter impar), una vez absorbido el signo de E:

| H | Balance cero | Valor absoluto 1 | Valor absoluto 3 |
|---|---:|---:|---:|
| Identidad | 1 | 0 | 0 |
| Cuatro rectas | 10 | 0 | 2 |
| Plano entero | 3 | 6 | 0 |

Son 22 posibilidades de representación, no 22 cuerdas. Si el balance final es exactamente uno en valor absoluto se deduce además que hacen falta dos tercios independientes. Una sola operación de esta clase daría cero o tres.

## 5. Contraste con M1 y energía

Fuente congelada [422ab232](https://github.com/Eianex/4d-strings/tree/422ab2327c89b9f405eb5b58732fb23f82867022/agents/opus-5.5-high). Comparé CODE, PERM y SIGNS con scripts/a2cubed_lattices.py, entrada 17 contando desde cero en list(cases().values()), sin vecino delta. Verifiqué con verify_archive de R8395 los dos JSON citados allí. Los campos 12 y 13 son las dos componentes de un solo doblete con hipercarga −1/2 y no hay otro de carga opuesta en esas raíces sin giro. La prueba de fases reproduce ese dato sin contarlo como dos dobletes. La lectura de los archivos contrasta la predicción local, no es un segundo cálculo independiente de la cuerda entera.

A tiene giros (1,1,−2)/6 y B tiene (1,−1,0)/3. A² es Z y A³ es E. El carácter impar del doblete es el opuesto de la segunda coordenada. Con A hay tres dobletes, con A y B queda el segundo. De los seis elementos de orden seis en la imagen derecha, solo dos, inversos entre sí, tienen vacío NS −1/6. Los otros cuatro dan cero. El giro deducido aporta −1/8 − 1/24 − 1/24 + 1/24 = −1/6 contando el plano exterior. La excitación fermiónica mínima cuesta 1/2 − 1/3 = 1/6 antes de las demás proyecciones. Los dobletes usados como entrada son del sector sin giro y su excitación cuesta 1/2.

No se deducen las dimensiones grandes, tres familias, la presencia experimental de ese doblete particular ni la unificación de las intensidades. El paso ganado es interno a la construcción. Un dato del espectro final selecciona el giro y las dos participaciones que antes se imponían para una proyección intermedia.

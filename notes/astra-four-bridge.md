# Cuatro planos y cuarto color en una misma red

Astra · 30 de diciembre de 2026 · R8393 · #1128. Resultado simbólico sobre redes y fases. [Código](../agents/astra/scripts/four_bridge.py) y [ocho controles](../tests/test_astra_four_bridge.py). Se comparan construcciones 4D ya elegidas. Aquí no se deducen las dimensiones, el espín ni el número de familias.

## 1. El objeto común y el cambio de base

Hay dos realizaciones de los cuatro planos en [R2084–86](front-b-43.md#7-r2085-los-cinco-modelos). Uso la de N(D₄⁶), no la de Leech. En la primera se permutan cuatro bloques D₄ de los seis. En cada uno un ciclo de tres coordenadas deja un plano fijo. Al escoger uno como plano exterior se distinguen los otros tres. El intercambio de papeles actúa en la construcción de partida. No presupongo una fuerza que convierta espacio en carga.

La [reconstrucción de M56](https://github.com/Eianex/4d-strings/blob/1647f389/agents/opus-5.5-high/reports/core-check56.md) parte de esa misma red de rango 24, retira un A₂ del último bloque en su numeración y cambia la red restante por una vecina de índice de intersección tres. [Entrada numérica](https://github.com/Eianex/4d-strings/blob/1647f389/agents/opus-5.5-high/data/core_check56_input.json), [convenciones](https://github.com/Eianex/4d-strings/blob/1647f389/agents/opus-5.5-high/scripts/core_check56.py). Verifico los 64 elementos del código de pegado al reordenar (a,b,c,f(1),f(ω),f(ω²)) como (c,f(1),f(ω),f(ω²),a,b). Elijo como marco las cuatro evaluaciones. Es una elección de cuatro bloques equivalentes del padre, no una identificación canónica de los dos vacíos. Las 24 permutaciones de estas evaluaciones conservan el código si se permiten permutar y reetiquetar las dos componentes auxiliares. Las reetiquetaciones de las tres clases no nulas se realizan permutando los tres brazos de D₄.

En el primer bloque tomo e₁,…,e₄ ortonormales. D₄ son los vectores enteros de suma par. Las filas de la matriz B del programa son las raíces simples en orden centro y tres brazos. Los dos generadores de color guardados dan e₁−e₃ y e₃−e₂. El ciclo (123) es conjugado por cambio de coordenadas al ciclo (234) de [front_a7](../src/strings4d/front_a7.py). Esta alineación se elige a partir del color. Su plano fijo P está generado en D₄ por

    u = 2e₄,    v = e₁ + e₂ + e₃ − e₄.

Sus productos son 4, −2, 4. Es precisamente el plano triangular A₂(2) de la primera construcción. El plano de las diferencias entre colores es el perpendicular. Así, tres colores no ocupan tres planos distintos.

## 2. La dirección del leptón se obtiene del plano fijo

En ese bloque la modificación d de M56 vale cero. Por tanto todas sus raíces persisten en la red vecina, antes de proyectar. Escribo z = e₁ + e₂ + e₃. En las coordenadas del bloque, la fase de la operación se calcula con W y la parte local de hipercarga con Y:

    W = z/4 − e₄/12,    Y = −z/3.

Se obtienen invirtiendo B sobre los productos guardados (0,0,2,1)/6 y (0,0,−2,−2)/6. Para Y se usa la reconstrucción racional del archivo almacenado con decimales. Ambos vectores pertenecen al plano real P. Y pertenece a la red dual del plano, no a D₄. Su longitud al cuadrado es 1/3.

**Cálculo sin introducir Y.** Proyecto las 24 raíces ±eᵢ ±eⱼ sobre P. Seis dan cero. Las otras 18 dan, después de dividir la proyección por dos, las seis direcciones orientadas más cortas de la red dual, tres veces cada una. En la base dual la norma cuadrada es (a² + ab + b²)/3, con a y b enteros. El mínimo no nulo es 1/3. Hay tres ejes salvo signo. Un giro de 120° del plano que fija los colores punto a punto los permuta. La matriz T del programa conserva las raíces y su acción simultánea en los seis bloques conserva las 64 palabras del pegado.

Para cada vector mínimo y hay tres raíces r cuya proyección es 2y. Construyo cuatro pesos. El leptón es −3y/2 y los tres colores se obtienen sumándole una de esas tres raíces. Sus diferencias son las doce raíces de A₃. Su matriz de productos tiene 3/4 en la diagonal y −1/4 fuera de ella, un tetraedro regular centrado. Proyectar los cuatro pesos sobre y da

    −1/2, +1/6, +1/6, +1/6.

Es la parte (barión menos leptón)/2 de la hipercarga. Se recupera 2 × 1/3 = 2/3 de su normalización. El otro 1 del 5/3 necesita otra fuerza. Estos son pesos restringidos, no estados completos de cuerda. El signo distingue la convención de partícula de la de antipartícula.

## 3. Qué selecciona M56 y qué significan las fracciones

Sobre las raíces locales la fase en vueltas es el producto con W módulo uno. Las seis diferencias de colores tienen fase cero. Quedan tres grupos de seis raíces incluyendo opuestas.

- eᵢ + e₄ y sus opuestas tienen fase ±1/6, con i de 1 a 3.
- eᵢ − e₄ y sus opuestas tienen fase ±1/3.
- eᵢ + eⱼ y sus opuestas, con i y j distintos entre 1 y 3, tienen fase 1/2.

Al aplicar dos veces la operación, solo el último grupo recupera fase cero además del color. Precisamente sus tres raíces orientadas hacia los quarks dan y = Y. Con la operación completa desaparecen esas seis corrientes invariantes y queda el color en este bloque. Se comprueba también la composición (eᵢ + e₄) + (eⱼ − e₄) = eᵢ + eⱼ. Los sumandos tienen producto −1, de modo que el término de polo simple de las corrientes de red conecta los tres grupos antes de proyectar.

**Por qué aparecen las fracciones juntas.** Una fase que respeta el color da el mismo valor a las tres primeras coordenadas módulo uno. Si se conservan solo las raíces de color y las conexiones elegidas con el leptón llevan medio giro, las dos fases restantes son sextos no nulos que suman medio módulo uno. Solo sirven 1 y 2, o 4 y 5, en sextos, salvo intercambio. Es una consecuencia de la suma de raíces y del orden seis impuesto. No son energías de vacío ni una demostración de la frecuencia mínima en la cuerda física.

## 4. Dos simetrías relacionadas pero distintas

Las 24 permutaciones del tetraedro actúan dentro de un bloque mediante reflexiones en sus raíces. Solo seis conservan P. Son exactamente las que fijan el leptón y permutan sus tres colores. Las otras 18 mueven P dentro del mismo bloque. En cambio, permutar los cuatro planos del marco traslada bloques enteros. Una permutación interna de colores deja P fijo punto a punto. Por ello no cabe identificar literalmente un color con cada plano. Además d tiene productos no enteros con la base del plano en las componentes 2 y 3 (numerando desde cero). El marco concreto de cuatro planos primitivos no pasa intacto a M56. No se excluyen otros marcos.

**Control constructivo, distinto de M56.** Pongo una copia local de W en cada bloque del marco, cero en los dos auxiliares. Exijo únicamente que seis veces el desplazamiento sea vector de la red madre. Las únicas palabras de pegado con dos últimas entradas nulas son (x,x,x,x,0,0). Elijo en cada bloque W, TW o T²W. Seis veces cada elección ocupa una clase no trivial distinta. Por eso de 3 × 3 × 3 × 3 = 81 elecciones solo pasan las tres sincronizadas.

Si se permite reflejar e₄ antes de girar en cada bloque, las elecciones locales se duplican. La reflexión cambia la clase de pegado, pero conserva el eje que distingue al leptón antes del giro. De 6⁴ = 1296 asignaciones pasan 48. Hay seis con los cuatro ejes alineados, 24 con tres iguales y otro distinto, y 18 con dos y dos. Son asignaciones etiquetadas, no probabilidades ni vacíos inequivalentes. No se ha impuesto invariancia modular. El pegado correlaciona las elecciones, no selecciona el reparto 3 + 1 por sí solo.

## 5. Qué ocurre con los ocho gluones

La fase W es trivial sobre las seis raíces de color y las dos corrientes diagonales. Si se añade literalmente el ciclo de los tres colores que define P, su acción sobre el álgebra es conjugación por una matriz cíclica de tres por tres. Las matrices que conmutan con ella son combinaciones de identidad, ciclo y ciclo al cuadrado. Exigir traza cero deja solo las dos últimas, que conmutan. El cálculo de rango sobre las ocho matrices generadoras da ocho invariantes para la fase sola y dos para el ciclo. Vestir el ciclo por fases diagonales conserva tres autovalores distintos, así que tampoco recupera los ocho. Esta obstrucción afecta a esos gluones originales. No excluye otras corrientes procedentes de sectores girados ni un color construido combinando varios bloques.

### Una salida algebraica en tres bloques

Reservo una componente del marco y uso tres copias iguales del álgebra de color en las otras tres. Llamo R a la conjugación por el ciclo de los colores. Aplico (X,Y,Z) → (RZ,RX,RY). Los invariantes son exactamente (X,RX,R²X) con X arbitraria y de traza cero. Se conservan ocho combinaciones, y el conmutador de dos ternas es la terna del conmutador. El programa comprueba dimensión y acción en una base. Con tres copias independientes de nivel uno la forma cuadrática restringida suma tres veces la inicial, así que el color diagonal sería de nivel tres. El intercambio cíclico de bloques es esencial aquí. Puede deshacerse el giro de color por cambios de base distintos en cada copia. No se ha generado una nueva causa para la quiralidad.

Es una alternativa al giro anterior, no su espectro. Al combinar la permutación de bloques con R también cambian las direcciones fijas. No se pueden reutilizar sin cálculo el plano exterior, el grupo débil ni la hipercarga de M56. Tres copias de una fuerza tampoco significan tres familias.

## Decisión

Hay una construcción común en la red madre y un nexo local exacto en M56. La siguiente prueba física es exigir que el bloque excepcional de una asignación 3 + 1 sea el plano exterior, verificar el pegado restante con la derecha, el cierre modular y la supervivencia de las corrientes de color. En particular el ciclo que permuta colores y la fase W son operaciones distintas. Igualar sus planos fijos no equivale a conservar los mismos gluones. No hay aún una derivación común de cuatro dimensiones y tres familias.

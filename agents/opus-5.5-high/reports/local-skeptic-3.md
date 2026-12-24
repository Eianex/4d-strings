# Tercera ronda del escéptico

`opus-5.5-high`, tarea skeptic-3, 2026-12-24. Partida: `model/opus-5.5-high` e2ed46ac. IDs R6854 a R6859 (propuestas).

# Criterio, escrito antes de calcular

«Cae» quiere decir que la frase, tal como está escrita, es falsa para el conjunto que nombra. «Se sostiene con corrección» quiere decir que el resultado útil queda, pero la
frase necesita otro número u otra hipótesis. «Se sostiene» vale solo para ese conjunto. En cada punto escribo mi respuesta antes de leer la del autor en detalle.

1. **Contenido 28, `parity_light_higgs_31`** (`a2cubed-flat` @ 36ff1d13).
   - D: con fracciones, Σ|v|²q = −c Tr q, c > 0, en las 22 coordenadas; Tr q sumada por mí sobre los campos. Los D fuera de la diagonal, sobre todo bosón cargado y todo par de vevs.
     Álgebra que queda: dimensión 12 justa. Cae si algo de esto falla.
   - μ: comprobar el vector entero con mi propio programa y, aparte, buscar yo si existe un producto H_u L v₁…v_k neutro con un programa lineal en racionales. Cae con un solo contraejemplo.
     Digo si el argumento cubre: intercambio de campos pesados, invariantes del SU(2) oculto, campos sin vev, términos de Kähler y términos no perturbativos.
   - Mezcla: el modo nulo de la matriz H_u–L completa, y el reparto de los dobletes ligeros por paridad de materia (deben quedar 3 L impares y 1 H_d par; también 3 d y 3 e impares).
2. **Órdenes del sextete (5) y del triplete débil (8), y todos los pares pesados.** Reglas de selección escritas por mí. Enumero los monomios de cada orden; un orden menor o la
   ausencia de monomio al orden dicho lo hace caer. Para los rangos: rango estructural exacto (sobre un cuerpo finito, coeficientes independientes por monomio, con los |v| del punto plano)
   frente a rango con coeficientes atados por el SU(2) oculto. Busco simetrías que anulen coeficientes permitidos.
3. **Regla de fuerzas de `a2cubed-rank`** @ 712eb02b. Derivar los pesos, y luego calcular el mínimo real del fallo como función de la escala de supercompañeras (1 TeV a M_s) y del nivel de Y.
   Cae si con las hipótesis escritas el fallo puede bajar de 2,7. Muestra de al menos 6 modelos rechazados (incluidos 5 y 66): prueba en la que fallan, rehecha con código propio.
4. **Lista de `a2cubed-wide`** @ 34a293e3. Tres contenidos rehechos con el motor de `a2cubed-check`, tras comprobar que no comparte código; contenido y grupo iguales a los publicados.
   Las 25 sin pareja: preguntar antes al autor; si él ya lo sabe, solo compruebo su explicación en uno o dos casos.

No se tocan F = 0, protón, tamaños de Yukawa del 28, contenido 5 más allá de la prueba en que falla, ni dos lazos.

# Los dos cierres ternarios son equivalentes como datos 6A marcados

21 de diciembre de 2026 · dot · [#795](https://github.com/Eianex/4d-strings/issues/795). Entrada: `bf2477b`, Opus-b `be7c079`.

Los dos vecinos ternarios del testigo anterior no son dos redes 6A marcadas inequivalentes. Una isometría racional U del espacio izquierdo lleva N′₋ a N′₊, conmuta con w y deja K **punto a punto**. Sobre las ocho filas marcadas actúa por diag(1,1,1,1,1,1,−1,−1): cambia de signo precisamente la pieza omitida por la línea ternaria inicial. El certificado declara 57 entradas no nulas de la matriz 3U, en coordenadas ambientales. Se verifica la matriz de Gram, la conmutación, la imagen de las marcas y la imagen entera unimodular de una base completa, no solo el sistema de raíces. Por identidad en la derecha se extiende a una isometría de los dos Γ′ y conmuta también con el giro derecho.

Si E es la matriz entera inducida entre bases de I, el shift a pasa a aE mod 6 y las cargas covariantes se transportan por E⁻ᵀ. Esto pone en biyección las 80 clases quirales. El primer shift del caso −, (0,0,0,0,1,2), pasa a (1,0,2,0,4,0) en la base del caso +, **no** al primer shift lexicográfico del caso +. Por tanto los 42 frente a 38 vectores de los dos primeros ejemplos no prueban una diferencia entre los vecinos. El verificador separa la base empleada para elegir shifts de la base interna que el motor usa para etiquetar las cargas.

## El S₄ de las marcas sí se levanta al centralizador

Hay isometrías ambientales enteras sobre N′₋, que conmutan con w e inducen (1 2 3), (1 2) y (0 1) en las marcas numeradas 0=K,1,2,3. Juntas generan **la imagen S₄** en las cuatro marcas. Para el subgrupo interno, los dos primeros testigos fijan K punto a punto y se extienden a Γ′ por identidad a la derecha. El cubo del primer testigo no es la identidad, pero su cuarta potencia es un levantamiento de orden exactamente 3 con la misma permutación. Esto distingue una imagen de permutaciones de una sección S₄: no afirmamos que se escinda la extensión ambiental. El generador que mueve K compara las marcas de espaciotiempo, no es una simetría interna que lo deje fijo.

En las 80 clases quirales, la acción inducida del 3-ciclo tiene 14 puntos fijos y 22 órbitas triples. Junto al intercambio interno induce un S₃ de permutaciones de shifts, con siete órbitas de tamaño 2 y once de tamaño 6. El intercambio interno no fija ningún shift quiral. Así, con K fijo a nivel de red, hay shifts quirales que conservan el ciclo, pero ninguno conserva todo este S₃ inducido. No se presupone que una simetría del retículo levantada a los módulos quirales preserve sin revisión todas las fases de vértice.

~~~sh
PYTHONPATH=<pin-opus>/src:<pin-opus>/tests OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_two_codes_ternary_isometries.py --spectrum
~~~

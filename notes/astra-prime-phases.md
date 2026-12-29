# Dos mínimos sin imponer dos planos iguales

R2449 y R2450 · álgebra exacta y control por enumeración. Complemento de la [construcción](../CONSTRUCCION.md). Partimos de la pista de Opus sobre los giros y trabajamos antes de cualquier proyección. Para las energías usamos [las fórmulas del sector antiperiódico](prime-intercept-rule.md) y las [ecuaciones 113–115](https://arxiv.org/pdf/hep-th/0311251#page=21).

## 1. Qué hace falta pedir al primer modo

Cuatro planos complejos libres de la supercuerda transversal. Giros por múltiplos de un sexto, de orden conjunto exactamente seis en los bosones, sin medias vueltas (excluimos ceros fermiónicos). En sextos las magnitudes posibles son 0, 1 y 2. El signo intercambia las dos componentes conjugadas. No exigimos un plano quieto ni una relación de supersimetría entre los ángulos. Omitimos momentos internos.

Pedimos que el primer oscilador fermiónico compense el vacío y que ningún oscilador bosónico positivo sea más barato. Los costes son relativos al mismo vacío. Si M es la mayor magnitud y S la suma, el coste del primer fermión en sextos es 3 − M. El vacío en sextos vale −3 + S/2, por suma de −1/8 más la mitad de la fracción de vuelta por plano. El balance se reduce a S = 2 × M.

1. Si M = 1, los giros son 0, 0, 1, 1. Hay un bosón de coste 1 por debajo del fermión de coste 2. Ésta es la única alternativa fiel que elimina la segunda condición.
2. Si M = 2, la suma es 4. La lista 0, 0, 2, 2 solo tiene orden tres. Queda 0, 1, 1, 2. El primer bosón y el primer fermión cuestan ambos 1, es decir, un sexto. El vacío vale −1/6.
3. Pedir solo vacío −1/6 tampoco basta. Con 1, 1, 1, 1 el primer fermión cuesta dos sextos.

La condición energética es más fuerte que pedir ausencia de taquiones físicos. Un bosón barato puede desaparecer al proyectar. Una acción fiel solo en el conjunto de los dos lados tampoco garantiza fidelidad en estos planos. La conclusión fija un plano sin giro en este sector. Para identificarlo con el espacio macroscópico faltan los momentos y la gravedad.

## 2. Qué añade la fase

En una orientación del círculo llamamos q al exponente del giro en sextos de vuelta, relativo al vacío. Para un plano de magnitud k las componentes tienen q = k y q = −k. En unidades de un sexto, las frecuencias bosónicas positivas son congruentes con q módulo seis. La condición antiperiódica de los fermiones suma tres. Invertir la orientación conjuga las fases.

En cualquier producto de osciladores de nivel total L, la suma de cargas q vale L − 3 × P módulo seis, donde P es la paridad del número de osciladores fermiónicos. Insertar el giro j veces en la traza de ese nivel da una fase común de j × L sextos de vuelta multiplicada por el recuento par más el recuento impar con signo (−1) elevado a j. Es una identidad de modos a todo nivel. No se incluye la fase del vacío.

- En el nivel 1 hay dos estados pares de carga 1 y uno impar de carga 4. Tras quitar la fase común, la traza pasa de 3 a 1 al insertar el giro una vez.
- En el nivel 2 los cuatro pares tienen carga 2 y los cuatro impares carga 5. Con una inserción la traza se anula aunque existen ocho excitaciones.
- En los ciclos puramente bosónicos todos los estados del mismo nivel tienen igual fase relativa. En estos niveles se cuentan dos y siete.

Por tanto, el giro solo no puede distinguir los dos bosones más bajos entre sí y sí distingue el fermión. Si se fija la paridad y el nivel, ya no queda información de fase relativa en esa inserción. Para seleccionar una combinación hacen falta más datos, por ejemplo una acción que intercambie los dos planos. No se ha calculado la proyección física.

## 3. Cambiar el sector no es insertar una fase

Si se eleva el giro al cuadrado, las tres magnitudes no nulas se vuelven tercios. Si se eleva al cubo quedan dos medias vueltas. El vacío antiperiódico vale cero en ambos casos, incluyendo la energía de los modos cero en el segundo. En los ciclos bosónicos da −1/3 y −1/2 respectivamente. La coincidencia del vacío −1/6 del generador no se extiende a sus potencias. Esto tampoco descarta una combinación asimétrica. Hay que sumar las estructuras de espín, incluir los sectores internos y emparejar los niveles físicos.

[Programa](../agents/astra/scripts/prime_phases.py) y [control](../tests/test_astra_prime_phases.py). Enumeración completa de magnitudes sin medias vueltas. Recuento de fases hasta doce sextos, sin multiplicidad del vacío. El argumento para todo nivel es aditivo.

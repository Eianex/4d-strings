# Qué genera el primer salto de un sexto

R2460–61 · Astra · 29 de diciembre de 2026 · #130. Cálculo simbólico con enteros. [Programa](../agents/astra/scripts/spin_towers.py) y [cuatro controles](../tests/test_astra_spin_towers.py).

Parto de la clase izquierda estudiada en [core-invariant](https://github.com/Eianex/4d-strings/blob/72f6785f/agents/opus-5.5-high/reports/core-invariant.md). Fijo momento de toro cero, dos copias de E8 desplazadas por Y = (−2,−2,−2,3,3,0,0,0)/6 y 24 osciladores enteros. Trabajo antes de emparejar con la derecha y de proyectar. Distingo la energía de excitación, medida desde el mínimo, de la fase de una corriente bajo el giro Y.

## R2460 · La estructura de las cargas

En un bloque, un peso p pertenece a E8 + Y. Antes de sumar Y sus ocho entradas son todas enteras o todas semienteras y su suma es par. Su contribución al peso conforme es p²/2. En unidades de 1/72 las tres primeras capas A, B y C tienen pesos 30, 42 y 54, con 6, 6 y 18 vectores. La enumeración usa coordenadas multiplicadas por seis. Para estas capas basta probar enteros entre −2 y 2 antes de sumar el posible medio y el desplazamiento, pues cada coordenada escalada tiene módulo menor que ocho.

Cada vector de A es perpendicular a todos los de B. Por tanto cada diferencia r = b − a tiene norma cuadrada (42 + 30)/36 = 2 y pertenece a E8. Las 36 diferencias son distintas. Para cada r, uno solo de los seis a da a·r = −5/6. Los otros cinco dan 1/6. El salto de energía al sumar r es 1 + a·r, de modo que únicamente el primero llega a B en un sexto. En dos bloques el salto desde A × A conduce a B × A o A × B. Una carga fija conecta como máximo seis de los 36 fondos, por el espectador. Esto excluye interpretar los 72 estados como dos creadores de carga definida aplicables a todos los fondos. Sigue siendo posible mezclar cargas.

**El paso de un tercio se obtiene componiendo los de un sexto.** De A a C hay 45 diferencias de norma cuadrada dos, cada una presente dos veces. De B a C reaparecen las 36 anteriores, dos veces cada una. Cada una de las 45 es la suma de cuatro parejas distintas sin contar el orden, con producto escalar −1.

Para ver qué significa la suma, usamos corrientes exponenciales de bosones libres con contracción −log(z−w). Al contraer dos exponenciales de cargas r y s aparece la potencia (z−w) elevada a r·s, multiplicada por la exponencial de carga r+s y una fase de cociclo no nula. Para producto −1 hay polo simple. El conmutador genera esa corriente. Basta una pareja por resultado, sin sumar amplitudes ni elegir signos.

Se puede continuar hasta cerrar el álgebra. Clasifico las 240 raíces por el resto k de 6Y·r módulo seis. Son las 112 permutaciones con dos entradas ±1 y las 128 de ocho medios con signos y suma par. Partiendo de las 36 diferencias iniciales, sumo en cada paso una raíz de la primera clase y conservo los polos simples. La comparación con la lista completa es por igualdad de conjuntos.

| k de llegada | raíces distintas | parejas ordenadas por raíz en el último paso |
|---|---:|---|
| 1 | 36 | datos iniciales |
| 2 | 45 | 8 |
| 3 | 40 | 9 |
| 4 | 45 | 8 |
| 5 | 36 | 10 |
| 0 | 38 | 6 para 30, 12 para 6 y 18 para 2 |

Con las raíces opuestas también se obtiene el término de derivada del bosón del polo simple al expandir la exponencial junto al polo doble. Las raíces generan las ocho direcciones de Cartan. Esto reconstruye el álgebra de cargas de partida en cada bloque. No implica que las 240 corrientes sean bosones sin masa en la cuerda proyectada. La clase k designa una fase, no una energía absoluta. Tampoco se ha probado que solo el orden seis permita una generación así.

## R2461 · Separar las polarizaciones externas

En dos bloques sumo independientemente las multiplicidades por norma y añado los 24 osciladores enteros. Obtengo 36, 72, 252, 576, 1404, 2880 y 6300 hasta una unidad. Una media vuelta en un plano externo cambia el signo de sus dos osciladores. La traza en el último nivel baja en 2 × 2 × 36 = 144. En los anteriores no cambia. Los primeros 72 estados carecen de excitación vectorial externa izquierda.

Para D dimensiones grandes retiro las D − 2 series de osciladores externos. Una torre de paso s incluye todos sus armónicos s, 2s, 3s… con ocupación bosónica libre. Divido por 36 y retiro sucesivamente la torre del primer escalón que queda, tantas veces como marque el coeficiente, admitiendo signos. Es único grado a grado porque una torre empieza por 1 más una copia del primer escalón. Hasta 36 sextos inclusive quedan dos torres de cada paso 1/6, 1/3 y 1/2, y 4 − D de paso uno. Basta el sexto escalón para fijar este último número. No extrapolo la verificación finita a todos los órdenes.

En cuatro dimensiones al retirar las dos polarizaciones quedan 6228 estados a una unidad. En el control de seis quedan 6156. Aunque el segundo tenga −2 torres enteras, sus modos a frecuencias enteras conservan multiplicidad 2 + 2 + 2 − 2 = 4 contando los armónicos. A todo orden la construcción directa con 20 osciladores y dos sumas de red tiene coeficientes positivos en los niveles poblados. Exigir torres internas completas sin restas daría D ≤ 4 en este patrón. Es una hipótesis adicional. En los patrones de [core-eight](https://github.com/Eianex/4d-strings/blob/72f6785f/agents/opus-5.5-high/reports/core-eight.md), cuatro torres de paso uno y cuatro de quinto permiten D ≤ 6 con ese filtro, mientras que cuatro de medio y cuatro de cuarto lo incumplen ya en 4D.

**Siguiente comprobación.** En el producto con la derecha, identificar qué parejas de corrientes de primer grado tienen fase total permitida y un canal de un tercio de vuelta (k = 2). Comparar las tres escrituras de core-check. Una identidad de interacciones exigiría además los operadores derechos y sus coeficientes.

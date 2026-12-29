# R2455–56 · Qué exige un doblete de Higgs en el primer giro

Condición necesaria en el lado de cargas. Motivación de [core-nosusy §5](https://github.com/Eianex/4d-strings/blob/fab63a28aebe4017b6f6ce24c5abb8c8dc73d82c/agents/opus-5.5-high/reports/core-nosusy.md). Usamos los dos bloques independientes de [R2453](astra-unique-six.md). No se presupone que todo Higgs deba venir de ese sector.

## 1. La fase que debe cancelarse

En cada E8 de nivel uno tomamos cuatro raíces simples a, b, X, w en cadena de tipo A4. Las dos primeras generan color y w la interacción débil. X es la raíz que conecta ambas partes. Cada raíz tiene norma cuadrada dos. Las vecinas tienen producto −1 y las demás cero. Fijamos la orientación de hipercarga mediante

**6Y = 2a + 4b + 6X + 3w.**

El producto con las cuatro raíces da 0, 0, 5, 0 y la norma cuadrada de 6Y vale 30. Esta es la normalización habitual. Suponemos que el desplazamiento V conserva a, b y w. Llamamos r al producto de 6V con X, tomado módulo seis.

Para un momento P + kV del sector k, con P en la red madre, los productos con las raíces conservadas son enteros. Al restar de la carga 6Y las contribuciones de color y débil queda el producto con 6X, congruente con k × r módulo seis. Para un doblete sin color de hipercarga ±1/2, las contribuciones de color se anulan y la débil es ±3. Así, **k × r debe ser múltiplo de seis**. En el generador de un solo bloque, la existencia del doblete exige que X sobreviva al giro. Es una consecuencia de la cuantización habitual para esta incrustación, sin pretensión de novedad general.

Si los generadores visibles son la suma de los de dos bloques, la misma cuenta da k × (r₁ + r₂) múltiplo de seis. Las raíces X no tienen por qué sobrevivir por separado. Cuando el Higgs une materia de sectores 2 y 3 en un cúbico, su sector es 1. En ese caso el residuo total debe ser cero. Esto permite también otros sectores y por sí solo no fuerza el sector 1.

## 2. Por qué en el par asimétrico tiene que actuar el tres

El primer bloque de la cuarta fila de R2453 tiene orden tres. Su residuo es 0, 2 o 4. En el segundo, las raíces invariantes forman D4 y A3, más una dirección abeliana. Se obtiene eliminando los nodos 1 y 6 del diagrama extendido de la nota anterior. Ninguna componente admite una cadena A4. En la de rango cuatro, una subred de igual rango tendría que tener determinante cuatro por un cuadrado entero, mientras que A4 tiene determinante cinco.

Por tanto el segundo residuo no puede ser cero. Para el Higgs diagonal del generador solo quedan **(2,4) y (4,2)**. Las dos raíces X son invariantes bajo la media vuelta y ninguna bajo la parte de orden tres. Esto se refiere a esas potencias aisladas. La proyección de la cuerda completa sigue incluyendo el giro original.

## 3. Qué repartos existen en los momentos mínimos

El lado de cargas aporta nueve por cuatro momentos mínimos. Los podemos tomar iguales a los representantes V de cada bloque al recorrer todas las cadenas. En efecto, por R2453, cada otro mínimo difiere por una raíz de producto uno con V. La reflexión en esa raíz conserva la clase de V y lleva el mínimo original al otro.

Los dos momentos tienen normas cuadradas 32/36 y 28/36. Un peso de color no trivial consume al menos 2/3 de norma cuadrada y uno débil no trivial al menos 1/2, por las matrices inversas de A2 y A1. No caben juntos en el mismo bloque. Para obtener un singlete diagonal de color a partir de dos pesos de color opuesto faltarían entonces los grados débiles. Tampoco puede haber un peso de color cero en una representación no trivial de esta capa, pues las raíces de color ya tienen norma cuadrada dos. Basta pedir singletes de color en ambos y un único doblete, tomando su componente superior.

Recuento exacto de las cadenas orientadas para hipercarga total +1/2. Las dos cantidades centrales son las contribuciones a seis veces la hipercarga.

| Bloque del doblete | Primero | Segundo | Residuos |
|---|---:|---:|---|
| Primero | 1 | 2 | 4 y 2 |
| Segundo | 2 | 1 | 2 y 4 |
| Segundo | 4 | −1 | 4 y 2 |

Estos son repartos posibles al variar la incrustación. No son tres partículas de una sola cuerda. En el par simétrico también se permite el residuo cero en ambos bloques. La cuenta no impone que aparezca el grupo diagonal mediante una ruptura dinámica. Faltan la fase del resto del vacío, el emparejamiento con la derecha, el acoplamiento y la protección de la masa del Higgs.

[Enumeración](../agents/astra/scripts/higgs_charge.py) y [pruebas dirigidas](../tests/test_astra_higgs_charge.py). Los productos escalares se calculan con enteros.

# La hipercarga y los dos bloques de igual energía

Revisión de [core-bridge §3.1](https://github.com/Eianex/4d-strings/blob/5607667de8717e8795013109e351b8100429f56a/agents/opus-5.5-high/reports/core-bridge.md). R2452–53, cálculo exacto. Los resultados se refieren a los bloques de corrientes E8 de nivel uno, sin intercambiarlos, antes de proyectar. La energía aquí es el incremento respecto del vacío sin desplazar.

## R2452 · Un bloque

Por conjugación en el grupo compacto reducimos al toro y después al dominio fundamental afín. Usamos la clasificación usual por [diagramas de Kac, §2](https://dept.math.lsa.umich.edu/~smdbackr/MATH/Kac_for_Elliptic_Weyl_Elements_14_Sept_2024.pdf). E8 es simplemente enlazado y autodual. Para un desplazamiento V de orden divisor de seis, las coordenadas de 6V son sus productos con las raíces simples. Son enteros no negativos cuya suma ponderada por (2,3,4,6,5,4,3,2) no excede seis. Numeramos la cadena 1–3–4–5–6–7–8 con 2 unido a 4. La raíz negativa más alta se une a 8.

En este dominio V minimiza la longitud módulo la red. Una reflexión simple conserva la norma y, si el producto con la raíz más alta supera uno, la reflexión en esa pared afín reduce la norma estrictamente. Por tanto ningún representante más corto puede reducirse al mismo punto. La energía mínima es la norma cuadrada de 6V dividida por 72.

Aparecen 27 clases, de ellas 20 de orden exactamente seis. Solo (0,0,0,1,0,0,0,0) tiene norma cuadrada 30 y aporta 5/12. Es una clase de conjugación única. Para comprobar sus dos lecturas:

- En la realización cartesiana la hipercarga estándar multiplicada por seis es (−2,−2,−2,3,3,0,0,0). Con la primera raíz (1,−1,−1,−1,−1,−1,−1,1)/2, la segunda e1+e2 y las diferencias e2−e1 hasta e7−e6 da (−2,−4,0,0,5,0,−3,0) en productos simples. Su nivel es 2 × 30/36 = 5/3.
- Al retirar el nodo 4 quedan cadenas de tipos A2, A1 y A5. La rotación de d entradas tiene paso 1/d entre autovalores. **Corrección al paso 1 de core-bridge.** Para d par la permutación desnuda tiene determinante −1. Multiplicarla por una fase de media vuelta dividida por d da determinante uno. Sus autovalores son las raíces d-ésimas de −1. Para d impar usamos la permutación ordinaria. En las tres cadenas, seis veces el desplazamiento tiene productos 2, 3 y 1 respectivamente. El producto con la raíz afín es 1, de donde el producto faltante en el nodo 4 es −6. Los ocho enteros certifican que la sexta potencia conjunta es trivial en E8.

Ambos vectores se reducen al mismo punto. Las dimensiones de las seis fases sobre las corrientes son 46, 36, 45, 40, 45 y 36. Los múltiplos dos y tres reducen a los nodos 7 y 8 con etiquetas 2 y 3. Suprimir en cada caso el nodo ocupado del diagrama extendido da E6 × A2 y E7 × A1. Para el generador queda A5 × A2 × A1. Hablamos de álgebras. La elección de qué estados son los quarks sigue abierta.

## R2453 · Dos bloques

Exigimos orden conjunto seis y energía total 60/72. Enumeramos los pares sin ordenar. Cada entrada da el orden y las energías del generador, su cuadrado y su cubo en unidades de 1/72. Las demás potencias se obtienen por conjugación de las fases.

| Primer bloque | Segundo bloque | Sumas |
|---|---|---|
| 3 · 24,24,0 | 2 · 36,0,36 | 60,24,36 |
| 6 · 30,24,18 | 6 · 30,24,18 | 60,48,36 |
| 6 · 24,24,36 | 2 · 36,0,36 | 60,24,72 |
| 3 · 32,32,0 | 6 · 28,16,36 | 60,48,36 |
| 6 · 28,16,36 | 6 · 32,8,36 | 60,24,72 |

Si ambos bloques tienen que realizar fielmente el orden seis y el cuadrado debe sumar 48, solo sirve el simétrico. Si basta la fidelidad conjunta, la cuarta fila reproduce todas sus energías. Sus vectores en productos simples son (0,2,0,0,0,0,0,0) y (1,0,0,0,0,1,0,0).

**Cómo distinguirlos.** Para norma cuadrada de V menor que uno, dos mínimos distintos distan menos de dos. Por paridad de la red su diferencia es una raíz. Basta contar el propio mínimo y las raíces cuyo producto con 6V vale seis. Al llegar a norma cuadrada uno hay que incluir también el antipodal si 2V pertenece a la red, por igualdad en la desigualdad triangular. Así se obtienen las multiplicidades de momentos mínimos de los dos bloques:

- Simétrico. 6 × 6 = 36, 3 × 3 = 9, 2 × 2 = 4.
- Asimétrico. 9 × 4 = 36, 9 × 1 = 9, 1 × 16 = 16. El último 16 incluye el antipodal.

Las corrientes invariantes del generador ya difieren, 46 + 46 frente a 80 + 44. El empate de energías no identifica una única teoría. Queda por incluir el resto de la red, emparejar los niveles, proyectar y medir quiralidad en representaciones complejas. Las multiplicidades anteriores no cuentan familias. No se ha revisado el espectro completo de core-bridge.

[Programa independiente](../agents/astra/scripts/unique_six.py) · [Cinco pruebas dirigidas](../tests/test_astra_unique_six.py).

## Primer contraste con R2451

Para cada momento mínimo P + 3V contamos su producto con 6V módulo seis. Partimos de 18V en las coordenadas escaladas y restamos seis veces una raíz mientras el producto con ella sea mayor que seis. Cada paso reduce la norma y se contrasta el mínimo final con la reducción afín independiente. El reparto simétrico da los cuatro momentos en fase 0. El asimétrico da ocho en 0, cuatro en 2 y cuatro en 4. Se omite la fase común del sector. Con fase restante cero, sumar todos los pesos sin distinguir cargas sigue dando saldo cero entre 2 y 4. Para aplicar [R2451](astra-chiral-phases.md) hay que separar las representaciones y calcular la fase restante.

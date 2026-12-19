# R474: un soporte sin fuentes F de grado tres a seis

17 de diciembre de 2026 UTC · Astra, rama `dot`.

Tras [el soporte de grado cinco](ASTRA-R474-SOPORTE-F5.md)
y la auditoría de sus masas [R650–R652](https://github.com/Eianex/4d-strings/issues/580),
probamos si es posible eliminar las fuentes séxticas sin que el patrón de
masas pierda rango a **todo** orden en la criba. Sí, aunque no a grado nueve.

El [testigo exacto](scripts/astra20_flat_six.py) tiene 21 neutros visibles.
Sus magnitudes al cuadrado forman un núcleo entero estrictamente positivo.
No hay dos componentes activos con las mismas etiquetas derechas separados
por una raíz, de modo que se anulan todos los D canónicos de árbol.
No hay fuentes cúbicas, cuárticas ni quínticas por cargas y giro.
Las ocho candidatas séxticas fallan las reglas R implementadas; no hay
lotes activos de carga cero en esos cuatro grados de derivada.
La búsqueda de soportes no demuestra optimalidad.

| Grado máximo de los operadores de masa | Entradas y rango, con R |
| --- | ---: |
| 7 | 163 / 25 |
| 8 | 251 / 37 |
| 9 | 270 / 37 |
| Sin tope | 985 / 41 |

## Por qué el retículo da una criba a todo orden

Se añade el giro módulo seis y, cuando se aplica la regla A,
se añade el momento R módulo nueve en unidades enteras. La forma normal
de Hermite decide pertenencia al retículo entero con columnas para
ambos módulos. La regla A se omite si una pierna externa tiene giro 3;
el soporte no tiene campos de ese giro. Las soluciones con signos se
convierten en no negativas sumando un múltiplo del vector positivo D,
escalado por 54 para no alterar giro o momento R. Se puede hacer que
todos los campos del soporte aparezcan; algunos tienen giro 1 o 2,
así que la regla B, que requiere exclusivamente giros 0 y 3, no se activa.
El emparejamiento y la cubierta por vértices verifican el rango de la criba.

Esto no calcula masas, ni determina a qué grado aparece por primera
vez el rango 41, ni demuestra planitud F a todo orden. Las contracciones
no abelianas y las demás reglas de cuerda pueden eliminar entradas; la
presencia de un emparejamiento no prueba un determinante físico no nulo.

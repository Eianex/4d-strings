# Dos campos comunes y cuatro maneras de reemplazarlos

**R023, comprobado con aritmética exacta.** Las nueve fuentes candidatas
de [R022](a8-isolated.md) contienen las posiciones 0 y 14 del conjunto de
diecinueve campos. Al retirarlas quedan diecisiete campos de rango 14.
El filtro de esfera no deja fuentes elementales hasta grado nueve en esos
diecisiete, pero aún necesitamos equilibrar las cargas del vacío.

Conservamos los diecisiete campos activos. En la primera elección de
hipercarga hay 59 pesos que no estaban entre los diecinueve y son neutros
bajo las cargas visibles y el segundo peso débil. Los numeramos desde cero
por orden lexicográfico de los momentos izquierdos. Elegir dos distintos
da 59 × 58 / 2 = 1711 posibilidades.

## Por qué solo quedan cuatro

La ecuación de Cartan a métrica canónica pide que la suma de momentos
ponderada por los módulos cuadrados sea un múltiplo del vector que compensa
el término de Fayet–Iliopoulos (FI). Ese vector es proporcional a la suma de
los cuatro singletes originales, todos entre los diecisiete retenidos.

1. Proyectamos perpendicularmente al espacio de los diecisiete. La suma
   ponderada de las dos proyecciones nuevas debe ser cero con ambos pesos
   positivos. Solo sirven dos proyecciones nulas o dos rayos opuestos.
   Quedan 227 pares.
2. En coordenadas cartesianas numeradas desde cero, definimos dos funciones
   de un momento p. A(p) = p₅ + p₇ − p₄ − p₈ y B(p) = p₆ − p₃. Ambas se
   anulan sobre el vector FI. Para A, B y A + 2B se comprueba que los
   diecisiete momentos tienen valores no negativos y al menos uno positivo.
   Cada función exige por tanto algún valor negativo entre los dos nuevos.
   Los tres cortes sucesivos dejan 67, 8 y 4 pares.
3. Para cada uno de los cuatro, el test proporciona diecinueve enteros
   estrictamente positivos cuya suma ponderada de momentos es cero.
   Al añadir esta relación a la solución FI original se obtiene una
   solución con todos los campos activos. La prueba cubre también soluciones
   FI que no se buscaron como incrementos de la original, porque los dos
   primeros pasos solo usan la dirección del término FI.

| Posiciones nuevas | Rango | Primer grado con candidatas | Número a ese grado |
|---|---:|---:|---:|
| 26 y 37 | 14 | 3 | 2 |
| 28 y 37 | 14 | 8 | 3 |
| 34 y 37 | 14 | 3 | 2 |
| 35 y 37 | 14 | 3 | 2 |

En los cuatro casos, las clases de cargas opuestas tienen multiplicidades
iguales para toda la materia de carga eléctrica distinta de cero. Cada
fuente de la tabla tiene una pata externa diferente dentro de su caso.
Se cuentan derivadas y multiconjuntos tras el [filtro de esfera](a8-balance.md).
El recuento no determina los coeficientes de las interacciones.

## Qué cambia al permitir tres campos nuevos

**R024, dos ejemplos comprobados por código.** En el mismo orden, añadimos
(6, 54, 28) o (20, 42, 28) a los diecisiete. Ambos conjuntos de veinte
tienen rango 15, una relación positiva y déficit de emparejamiento cero.
No quedan candidatas hasta grado ocho. Hay trece a grado nueve en cada
ejemplo. La candidata de masa de la pareja de color a ese grado pasa la
prueba H y falla por momento derecho. No se clasifican todas las ternas.

**Reproducción.** La función `double_swaps` en `src/strings4d/a8_light.py`
implementa los cortes. La prueba `_check_double_swaps` en
`tests/test_niemeier_a8_model.py` verifica los certificados y recuentos
dentro de `test_hidden_abelian_chirality_without_three_plus_six`. No usa
optimizadores ni tolerancias. Quedan abiertas las amplitudes y las masas.

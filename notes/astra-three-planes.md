# R2457–58 · Tres planos de carga para construir el segundo elemento

**Resultado condicional con enteros.** Partimos de [core-families §§4–5](https://github.com/Eianex/4d-strings/blob/d82c450619ec788c5513d972dc96188f7dda8a03/agents/opus-5.5-high/reports/core-families.md) y de [R2452](astra-unique-six.md). La pregunta es si una propiedad de la red permite escoger el desplazamiento adicional h sin usar la lista de familias como filtro. Conocíamos los ejemplos antes de formular el criterio. No es una predicción a ciegas.

## 1. Construir la red antes de elegir el giro

En E8 se puede separar una pieza E6 y un plano triangular A2, con sus tres clases de pesos emparejadas. E6 admite a su vez tres A2 unidos por la palabra 111. Las clases no triviales de E6 y A2 tienen normas cuadradas mínimas 4/3 y 2/3. Usamos etiquetas módulo tres que sumamos componente a componente. Puede comprobarse el pegado por los determinantes y las raíces. El primero une 72 + 6 raíces con dos conjuntos de 27 × 3. El segundo une 18 con dos de 27.

Imponemos que h tome un peso mínimo de un plano de cada una de las tres piezas E8, E8, E6. Su norma al cuadrado es 3 × 2/3 = 2. Interesa porque es justo la norma de una corriente que puede enlazar las tres piezas. El coste igual es una hipótesis.

En el orden E6, A2, E6, A2, A2, A2, A2 las etiquetas iniciales son (x,x,y,y,z,z,z). Conservar los productos enteros con h pide x + y + z = 0. Añadir b veces h, con b = 0, 1, 2, da

**(x, x+b, y, y+b, z+b, z, z).**

Hay 27 palabras. El determinante es 3⁷ ÷ 27² = 3. Las únicas palabras no triviales de norma mínima dos son las de x = y = z = 0 y b no nulo. Sus 27 + 27 raíces, junto con las 18 de los tres planos elegidos, forman un tercer E6.

En las nuevas coordenadas E6, E6, E6, A2, A2 queda el código (−x, y, x−y, z, z). El tercer residuo es la diferencia entre las dos primeras etiquetas del trío, que elimina b. Cualquier permutación de las tres piezas E6 conserva el código si las impares invierten además ambos planos A2. Se trata de una simetría de red previa al giro g. La construcción antigua M26 tenía determinante izquierdo 27 y otro pegado.

**Cuenta inversa.** Si partimos de esas cinco piezas y pedimos determinante tres, la extensión debe tener índice nueve. Enumeramos los subespacios de dimensión dos de las cinco etiquetas ternarias sobre los que se anula la forma a²+b²+c²−d²−e² módulo tres, condición de paridad de la red. Con la acción de permutaciones indicada quedan cuatro códigos. Se obtienen del anterior invirtiendo por separado las dos últimas etiquetas. Así el pegado es único salvo orientación bajo estas premisas. Ni el tipo de piezas ni la acción se han deducido de la gravedad.

## 2. Qué orientación de h respeta las energías

En cada E8, g es el giro de hipercarga de R2452. Dentro del SU(6) que conmuta con g clasificamos h por las multiplicidades de las fases 0, 1/3 y 2/3. Por ejemplo 330 significa tres entradas quietas y tres giradas un tercio. El determinante debe ser uno. Fijamos en el tercer bloque el elemento de E6 de la sección anterior.

1. De las diez clases por E8, cinco tienen coste mínimo 1/3. Son 060, 006, 330, 303 y 033.
2. Exigimos que g conserve las 54 raíces nuevas. Para eso debe tener fase constante en los tres mínimos de h de cada pieza. En sextos, las fases para las primeras cuatro clases son respectivamente 0, 0, 2 y 4 con nuestra elección de raíces simples. En 033 aparecen 1 y 4. Una fase común no corrige esta diferencia. Para las demás hay una única fase relativa que cancela la suma. El nombre numérico de esa fase depende del representante.
3. Exigimos que las dos clases sean distintas incluso tras invertir una. De otro modo el intercambio de bloques sigue siendo posible en las etiquetas. Restan cuatro parejas, una clase central y otra que divide el bloque en dos tríos. Es una exigencia de asimetría, sin afirmar que sea suficiente para obtener materia quiral.

Calculamos los incrementos de energía de g, su cuadrado y su cubo, en unidades de 1/72. Para cada potencia a probamos las tres clases b. En cada E8 se minimiza aV + bU módulo la red original, donde V representa a g y U a h. La fase relativa elegida equivale a tomar un representante V con producto entero con U en la red total. El cambio por un vector de la red original conserva los conjuntos de momentos. Solo se acepta el mínimo si la suma de productos de los momentos con U es entera.

Para E6 se incluyen las tres clases duales como en el recuento de Opus. Con b no nulo el mínimo es un peso en cualquiera de los tres planos, de coste 1/3, con producto 0 o 2b/3 módulo uno. En efecto las etiquetas duales de A2³ que emparejan con 111 suman cero, y al añadir b en un plano pasan a sumar b. Con b cero se incluye el origen. En cada potencia se comprueba que la cota inferior entre las tres clases se alcanza tras imponer la proyección por h.

- 060 con 330 y 006 con 303 dan 60, 48, 36. Restando la unidad del vacío bosónico quedan −1/6, −1/3 y −1/2.
- 060 con 303 y 006 con 330 dan 48, 48, 36. El primer vacío cambia a −1/3.

La primera pareja y su inversa generan el mismo subgrupo. En el [registro de Opus](https://github.com/Eianex/4d-strings/blob/d82c450619ec788c5513d972dc96188f7dda8a03/agents/opus-5.5-high/data/core_families_h.json) las dos entradas seleccionadas corresponden a fase t = 0 en su convención. Ambas dan tres familias netas para la lectura diagonal común y conservan E6. Es un cruce de datos, no una réplica del espectro. Según ese informe no hay campos ligeros que unan ambas copias en esa lectura. No se identifica con M48 o M49 ni se demuestra un vacío físico.

[Programa independiente](../agents/astra/scripts/three_planes.py) y [cuatro pruebas](../tests/test_astra_three_planes.py). No leen el censo de materia.

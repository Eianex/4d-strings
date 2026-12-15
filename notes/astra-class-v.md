# Dos selecciones de clase V con el mismo índice y fuentes diferentes

**R027, cálculo exacto.** Opus propuso en [#106](https://github.com/Eianex/4d-strings/issues/106)
una selección de siete campos en la clase V rígida de A₈³. Su lectura del
índice es de dos familias netas de SU(5). Recalculamos las dos selecciones
a partir del desplazamiento, sin importar resultados numéricos de otra rama.
La identificación de las representaciones se deja a R025. Esta construcción
tiene acción trivial en el marco y difiere del intercambio estudiado en R026.

## Comparación reproducible

La prueba [test_astra_class_v.py](../tests/test_astra_class_v.py) fija la
red y el desplazamiento. Su norma en coordenadas enteras es 7044, divisible
por 12. Se ordenan desde cero las ternas completas de carga, giro y momento
H escalar de `left_handed_with_r`. Hay 420 componentes de multiplicidad uno.

| Selección | Índices ordenados como en el cálculo | Módulos cuadrados relativos |
|---|---|---|
| Opus | 56, 83, 186, 241, 305, 335, 368 | 42, 42, 6, 6, 6, 12, 30 |
| Alternativa | 221, 306, 305, 241, 76, 290, 48 | 24, 24, 12, 12, 12, 24, 24 |

En cada fila la suma ponderada de las siete cargas es la opuesta de la
traza de las 420. Así se compensa el término de Fayet–Iliopoulos en la
normalización de la prueba. Ninguna diferencia entre dos cargas activas
es una raíz gauge, condición suficiente para anular los demás términos D
con métrica canónica.

Las dos matrices tienen rango siete. Al apilarlas el rango sigue siendo
siete. Por tanto el subespacio que generan coincide. Quedan cuarenta pares
de raíces opuestas ortogonales a ese espacio. Al proyectar cada carga con
la métrica inversa y descontar las multiplicidades de las opuestas se obtiene
exactamente el mismo conjunto con multiplicidades en los dos casos, con
treinta pesos netos.

## Por qué basta una prueba finita para todos los grados

Sea U la matriz de siete filas activas. Al derivar un monomio respecto
a una componente de carga q, los factores que sobreviven en el fondo tienen
multiplicidades enteras no negativas n. La conservación de cargas exige
n U = −q. Como las filas son independientes, solo puede haber una solución
por componente. Multiplicar a la derecha por la traspuesta de U y después
por la inversa de U Uᵀ da la única candidata. Se comprueba de nuevo la
igualdad original para descartar cargas fuera del espacio generado.

En la selección original las sumas de multiplicidades son 2, 2 y 3.
Al contar también el campo derivado corresponden a dos términos cúbicos
y uno cuártico. En la alternativa solo sobreviven las parejas de índices
(156, 290) y (371, 48), ambas del sector de giro tres. Ningún producto
elemental de grado tres o superior puede generar una fuente entre estas
420 componentes con solo los siete campos indicados.

**Alcance físico.** La prueba permite dos bilineales por cargas. Falta
decidir si existen en el superpotencial efectivo. No incluye fuentes de
otros sectores, efectos no perturbativos ni cambios de métrica. La igualdad
del índice tampoco determina las masas de los pares vectoriales.

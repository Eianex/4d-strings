# Cuatro parejas en el espacio de Pati–Salam

**R037, comprobado por código.** Reproducimos en el orden de [R027](astra-class-v.md)
las siete cargas propuestas por Opus en [#124](https://github.com/Eianex/4d-strings/issues/124).
Usamos su espacio como dato de entrada. La búsqueda es independiente de la
interpretación de su índice como dos familias y de la segunda ruptura de simetría.

## Cambiar un campo sin cambiar el espacio

Los índices de partida son (2,33,109,222,289,373,406). Los módulos cuadrados
relativos son (1,1,2,1,3,1,1) en unidades de una doceava parte de la
traza de carga con signo opuesto. La suma ponderada compensa el término
de Fayet–Iliopoulos. Al juntar estas filas con las de R027 el rango sube
de siete a once. Por eso la restricción de hipercarga de R031, que exigía
conservar el espacio anterior, no se puede trasladar directamente.

Sustituir 406 por 414 y usar (2,2,2,2,4,2,2) en las mismas unidades
conserva el espacio nuevo. La proyección ortogonal sobre su complemento
es idéntica, así que también lo son el índice de cargas proyectadas y
las raíces ortogonales. Esto no determina las masas de los pares.

- Desaparece la pareja (13,406). Quedan (46,373), (157,289), (386,33)
  y (417,2), permitidas por cargas.
- Por cargas aparecen tres fuentes de grado seis con componentes externas
  6, 41 y 377, y una de grado ocho con componente 13. En las cuatro, la
  segunda carga interna total vale uno. Tras restar la unidad de los dos
  fermiones quedan cero cambios en el plano del tercio. El momento que
  falta en ese bloque es (−1,1,0) en unidades de raíz. Los cambios de
  los otros planos no pueden aportarlo bajo el supuesto de [R033](class-v-current.md).

La base original excluye todas las fuentes superiores solo por cargas.
La alternativa necesita además la separación de los bloques. No se asigna
una masa a una pareja por el mero hecho de tener cargas opuestas.

## Por qué cuatro es el mínimo bajo estas condiciones

De las 420 componentes torcidas, 32 están en el espacio elegido. Solo la
109 tiene tercera coordenada no nula en la base original. Toda base debe
incluirla. Recorremos las 736281 maneras de elegir otras seis entre 31.
Excluimos diferencias iguales a raíces gauge como condición suficiente
para anular los términos fuera de la diagonal. Tras los cortes necesarios
de positividad de [R028](class-v-bound.md) quedan 224 conjuntos y, al
exigir independencia y balance estrictamente positivo, 160 bases.

Para cada una, las coordenadas de la carga externa con signo opuesto
fijan las multiplicidades de los campos activos. Solo sirven enteros no
negativos. Una carga fuera del espacio nunca se compensa. Así se comprueban
todos los grados sin truncar la serie de términos elementales.

| Primera fuente de grado superior que pasa el filtro | Bases | Parejas por cargas |
|---|---:|---|
| Ninguna, ya por cargas | 4 | 5 |
| Ninguna, tras el filtro interno | 16 | 4 |
| Grado tres | 124 | De 2 a 5 |
| Grado siete | 16 | 5 |

En las 140 bases de las dos últimas filas solo sobrevive una fuente superior
por base, siempre con componente externa 255. En 62 bases el cúbico usa
84 y 289, en otras 62 usa 144 y 222. Es un criterio práctico para detectar
esas candidatas antes de calcular sus amplitudes.

[Prueba exacta](../tests/test_astra_class_v.py), función
`_check_ps_plane`. Quedan fuera las selecciones dependientes, las que
compensan entre sí términos fuera de la diagonal, otros sectores y el
cálculo del potencial efectivo. El resultado no prueba la estabilidad del
vacío ni su ruptura hasta el Modelo Estándar.

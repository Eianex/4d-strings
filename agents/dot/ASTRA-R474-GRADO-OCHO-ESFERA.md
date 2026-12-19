# R474: dos acoplamientos de grado ocho no se anulan

**Resultado de esfera, comprobado con aritmética exacta y una desigualdad
analítica.** En el soporte B, los términos que derivan respecto a los
campos 63 y 20 tienen coeficientes no nulos. No hace falta fijar la fase
relativa de las dos familias de bloques. No se resuelve aquí la fuente 7.

La [clasificación anterior](ASTRA-R474-GRADO-OCHO.md) dejó dos familias por
cada elección de imágenes relevante. Se fijan las piernas sin cambio de
imagen en el orden `(fermión, fermión, escalar)`: (63,8,18) para la fuente
63 y (20,8,35) para la 20. Quedan cinco escalares con cambio de imagen.
La conservación de los tres momentos H exige dos corrientes del plano 2
y tres del plano 3, todas del mismo signo; ningún término de momento
espaciotemporal contribuye a momento cero. El código vuelve a enumerar
los doce bloques candidatos de cada elección y comprueba que las
corrientes realmente aparecen en la conjugación de A₂ y D₄.

## Coeficientes y fases

Cada familia tiene seis permutaciones de las mismas tres raíces D₄,
con las dos raíces A₂ puestas en sitios fijos dentro de la familia.
En ambas familias aparecen exactamente las mismas raíces A₂ y D₄,
cada una una vez. Así, los productos de magnitudes locales son idénticos
y no nulos. Para una diferencia entre dos raíces D₄ de esa terna, el
emparejamiento con el corrimiento es entero, el emparejamiento con
cada peso desnudo es cero y con cada raíz de la terna es par. Las
permutaciones no cambian la fase relativa dentro de la familia diagonal
(por el mismo conmutador del cociclo que en la fuente 42). Por tanto el
coeficiente diagonal tiene magnitud seis veces la de un bloque y el
otro no la puede exceder. Esto no requiere saber la fase entre familias.

## La segunda integral es estrictamente menor en módulo

Sean L los exponentes izquierdos fuera de la diagonal. En la primera
familia los derechos son L; en la segunda son L con todas las etiquetas
permutadas. En el orden del monomio, las permutaciones son:

- 63: (63,8,10,18,22,35,37,70) → (63,18,22,8,10,35,37,70).
- 20: (20,8,10,18,35,37,64,70) → (8,20,18,10,35,37,64,70).

En cada caso la permutación permuta dos puntos fijos y deja el tercero
quieto. Se colocan los dos primeros en 0 y 1, y el restante en infinito.
Reflejar todos los puntos finitos con z → 1−z y relabelar las piernas
integradas conserva la medida y los módulos de las diferencias. Los
factores de la pierna al infinito se quitan de la misma forma en los dos
casos (cada fila de exponentes suma −2). Con la medida de los cinco
puntos integrados, las funciones de bloques f y g de exponentes L y L
permutados tienen entonces la misma norma L². La norma es finita y
positiva: la norma izquierda de cualquier canal no trivial es ≥8/3,
y el margen de convergencia de la integral diagonal es al menos 2/3.
Los productos f y g pueden tomarse con la misma elección local de ramas;
sus módulos no dependen de esa elección.

La razón g/f es un cociente no constante de diferencias (los exponentes
difieren en seis entradas no diagonales). Así que f y g no son
proporcionales casi por doquier y Cauchy–Schwarz es estricto:
`|∫ f conjugado(g)| < ∫ |f|²`. Aun con la fase más desfavorable, el
segundo grupo no puede cancelar el primero. El resultado previo excluye
los polos sin masa; el límite a momento cero mide un término local de
árbol, no el residuo de un intercambio.

## Consecuencia y límites

En B no hay otro monomio del mismo grado para las fuentes 63 ni 20.
Con magnitudes no nulas en proporciones fijas, las derivadas del
superpotencial respecto a esos campos tienen un término inicial no nulo
de séptimo grado en la escala de los VEV. El soporte B **no** es una
dirección recta F-plana cerca del origen. No se excluyen direcciones
curvas, un vacío aislado a mayor escala, otros soportes ni el punto R474
entero. La fuente 7 y el lote neutro del soporte A siguen abiertos.

Reproducción: `agents/dot/scripts/astra20_sphere_eight.py`, dependencias
Astra fijadas en `51e61a0` (véase la [criba F7](ASTRA-R474-SOPORTE-F7.md)).
Sincronización: main `1ddcafb6`, dev `1b08d524`, Astra `67d5654c`,
Opus `e18fa1a`, integración #601 `373b882` y core-53 `1acdd1c`.
Los cambios de #130 sobre P47 no duplican esta prueba de R474.

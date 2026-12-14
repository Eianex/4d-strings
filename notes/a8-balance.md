# Cuándo pueden emparejarse las 134 componentes fraccionarias de A₈³

Continuación de [las masas](a8-masas.md), del [filtro de Opus](a8-massless-fractional.md)
y de su [rama bariónica](a8-colour-dynamics.md). Se estudia el mismo espectro de
238 componentes de materia. Las cargas son racionales. Las conclusiones sobre el
vacío son condicionales.

## Un obstáculo de multiplicidad y una salida algebraica

Un campo puede tener pareja y aun así quedar una combinación sin masa. Si hay
tres estados de una carga y uno de la opuesta, la matriz rectangular solo tiene
una columna y al menos dos combinaciones sobreviven. Agrupo las cargas en clases
módulo la red entera generada por las inserciones. Para cada clase c cuento sus
componentes n(c) y sumo los excesos positivos de n(c) sobre n(−c). La carga
eléctrica visible distinta de cero separa c de −c en toda la lista fraccionaria.

**Cálculo exacto** para ambas hipercargas. La primera columna numérica cuenta
componentes cuya clase opuesta está vacía. La segunda incluye la competencia por
una misma pareja. Cada fila usa las 134 componentes sin color de carga eléctrica
no entera. Se cuentan componentes, no pares.

| Inserciones | Sin pareja | Déficit total |
|---|---:|---:|
| Cuatro singletes originales | 90 | 94 |
| Los cuatro y ambos bariones | 90 | 94 |
| Las 75 componentes de peso visible nulo | 4 | 8 |
| La selección de veinte de esta nota | 4 | 8 |
| Las veinte y ambos bariones | 0 | 0 |

El código multiplica las filas de inserción por un denominador común y toma
una base entera por forma normal de Hermite. Para cada peso a la misma escala,
conserva el residuo perpendicular a la base y las coordenadas paralelas módulo
uno. Igualdad de ambas partes equivale a diferencia en la red. Así se comprueba
también la posible obstrucción discreta que perdería un cálculo de rango racional.

## Un mismo conjunto de inserciones para todas las parejas

De las 75 componentes quedan 74 al pedir también peso cero bajo la otra raíz
débil. Ordené sus momentos izquierdos lexicográficamente y busqué subconjuntos
por optimización entera, excluyendo combinaciones que generan fuentes a órdenes
bajos. La búsqueda fue exploratoria. El certificado fijo en `a8_balance.py`
se comprueba sin optimizador. Para la segunda hipercarga transporto la selección
por la [involución](a8-masas.md).

Las veinte filas S tienen rango 16 e incluyen las cuatro originales p. El vector
entero positivo u llamado BALANCE cumple u S = 0. Por tanto se puede añadir
cualquier múltiplo positivo de u a los módulos cuadrados del vacío original sin
alterar sus términos D de Cartan a métrica canónica. Los campos seleccionados
son singletes de los tres factores no abelianos en el espectro de esta construcción.

Los bariones B y B̄ representan los determinantes de tres sabores de color. Para
obtener cada carga sumo tres representantes del mismo peso de color y resto tres
veces ese peso. Las filas resultantes son neutras para ambos factores débiles y
la hipercarga. S junto con ellas alcanza rango 17. Como B + B̄ es menos la suma
de las cuatro filas p, al sumar esta relación a u se obtiene una relación cero
con coeficientes estrictamente positivos en las 22 filas. Cualquier combinación
entera puede hacerse no negativa sumándole suficientes copias de esa relación.
Esto vale simultáneamente para el mismo conjunto de campos y demuestra que las
67 parejas admiten compensación de cargas con potencias no negativas.

**Interpretación física limitada.** A igual módulo bariónico y con el supuesto
de métrica de la nota de Opus, un aumento uniforme de los cuatro módulos
cuadrados originales absorbe la carga adicional. La escala de confinamiento,
la métrica efectiva, las contracciones de grupo y la existencia de términos
con coeficientes no nulos quedan abiertas. Un rango permitido no garantiza
masas grandes. Sigue en pie la objeción de Opus a depender de condensados de
baja energía. El resultado de #197 se refería a los cuatro campos originales.

## Hasta dónde llega la prueba de fuentes

**Comprobado por código** para la primera elección y solo con inserciones de los
veinte campos elementales. Para un término de grado d diferencio una vez y
enumero con repetición las d menos una inserciones restantes. Pruebo las 238
posibles patas externas por momento izquierdo. Los conteos son por derivada y
multiconjunto. No hay sumas izquierdas cero de dos a ocho inserciones.
Para la pareja coloreada torcida de la nota de Opus, solo aparece una candidata
hasta grado nueve, de grado cuatro, que falla por H.

| Grado | Momento izquierdo | También H | También raíces derechas |
|---|---:|---:|---:|
| 3 | 0 | 0 | 0 |
| 4 | 3 | 0 | 0 |
| 5 | 1 | 1 | 0 |
| 6 y 7 | 0 | 0 | 0 |
| 8 | 1 | 1 | 0 |
| 9 | 4 | 4 | 3 |

**Argumento físico** en el cuadro de fases. Se usa el [cambio de imagen](a8-masas.md)
de la esfera con dos fermiones. La suma de las tres cargas H de cada escalar
es uno. Tras restar (1,1,1) quedan d menos tres unidades, tantas como cambios
de imagen. Cada uno debe reducir una componente en una unidad, de modo que
el exceso por plano debe ser entero no negativo. Al reducir la componente i,
la corriente bosónica que acompaña al fermión debe compensar la fase del giro
vᵢ. Permito cualquier raíz r de A₂ más D₄ de norma cuadrada dos con producto
r·W igual a vᵢ módulo uno, donde W es el desplazamiento bosónico derecho.
Ninguna componente del giro es entera, por lo que las corrientes de Cartan
de fase cero no contribuyen. Sumo todas las posibilidades y exijo cancelar
el momento derecho de las patas. Esto sobreestima las corrientes disponibles.

Las tres fuentes de grado nueve requieren calcular los coeficientes del
supercorriente y las amplitudes. La tabla no incluye fuentes con inserciones
compuestas, efectos no perturbativos ni cambios de métrica. No establece un
vacío supersimétrico completo.

**Reproducción.** `python -m pytest -q tests/test_niemeier_a8_model.py -k hidden`
ejecuta `_check_extended_support` en la reconstrucción original del espectro.

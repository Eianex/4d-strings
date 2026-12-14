# Una familia neta y cuatro singletes en A₈³

**Estado.** `numerical` para el índice, los certificados racionales y las ternas
de momentos. `formal` para la desigualdad que excluye fuentes. `heuristic` para
la interpretación del vacío perturbativo y de los vértices. Usamos el
[contraejemplo de las seis cargas](niemeier-a8.md) con retornos
1³6 | 1,2,3² | 1,2,6 y el convenio de helicidad de [la nota de anomalías](z6ii-full-anomaly.md).
Tarea #186.

## Un índice y dos elecciones de subgrupo

Las 27 coordenadas ortonormales se numeran desde cero. Sea eᵢ el vector
unitario de la posición i. Cada diferencia i−j de la tabla representa la
corriente asociada a eᵢ−eⱼ. El orden de las dos primeras columnas orienta
el color. Y denota la hipercarga. Se compara con el Modelo Estándar con
carga eléctrica igual a la tercera componente de isospín más Y.

| Elección | Color 1 | Color 2 | Débil | 18Y en el código |
|---|---|---|---|---|
| 0 | 12−16 | 9−12 | 13−17 | FIRST |
| 1 | 9−12 | 12−16 | 14−15 | SECOND |

[Vectores completos](../src/strings4d/a8_family.py). En cada elección
6Y pertenece a la red izquierda L. Los productos de Y con las tres raíces
elegidas y con el vector de traza lineal son cero. El nivel, definido como
dos veces la longitud al cuadrado de Y en la métrica con raíces de norma
cuadrada dos, da 5/3. El otro factor de dos componentes tiene una raíz con
carga de módulo uno bajo Y. Por tanto Y contiene parte de su Cartan. El
vacío de abajo conserva ambos factores. Es una inclusión del grupo visible
a nivel de álgebra de Lie, sin afirmar ruptura al grupo exacto observado
ni determinar el cociente global.

Para buscar Y se impusieron las cargas del doblete de color y los singletes
débiles coloreados, junto con la ortogonalidad a la traza lineal. Se buscaron
vectores 6Y en la red L de norma cuadrada 30, que sale de multiplicar 5/3
por 36 y dividir por dos. Se eligieron los que dejaban también las cargas
leptónicas y permitían compensar el término de Fayet–Iliopoulos. La elección
es por búsqueda, no se deduce unicidad. El certificado reproduce directamente
los dos testigos sin depender del algoritmo que los encontró.

**Índice comprobado con código.** En cada elección proyectamos primero a las
dos etiquetas de color, la etiqueta débil y 6Y. Después restamos el recuento
de cada peso opuesto. La parte positiva da exactamente la tabla.

| Representación de SU(3) × SU(2) | 6Y | Pesos | Interpretación posible |
|---|---:|---:|---|
| (3,2) | 1 | 6 | doblete de quarks |
| (3̄,1) | −4 | 3 | conjugado del quark de tipo arriba |
| (3̄,1) | 2 | 3 | conjugado del quark de tipo abajo |
| (1,2) | −3 | 2 | doblete de leptones |
| (1,1) | 6 | 1 | conjugado del leptón cargado |

La prueba compara el diccionario firmado completo con estos pesos y sus
opuestos. El índice es insensible a pares conjugados y estados neutros.
No determina el número de partículas ligeras tras la ruptura ni sus masas.
Las dos columnas posibles de hipercarga describen alternativas dentro de
un solo espectro.

## Por qué bastan cuatro campos para el término D

Sea T la suma de las cargas de los fermiones de helicidad positiva y sean
p₁, …, p₄ los cuatro momentos de `singlet_momenta` en el código. Los cuatro
aparecen con exceso uno en el índice sin proyectar. Son ortogonales a las
raíces sin romper. Como tienen norma cuadrada dos, sumarles una raíz
ortogonal daría norma cuadrada cuatro, imposible al nivel sin masa.
Por ello son singletes, sin la ambigüedad de un peso cero dentro de una
representación mayor. También son neutros bajo ambas hipercargas. La prueba
verifica, componente a componente en las 22 corrientes,

$$12(p_1+p_2+p_3+p_4)=-T.$$

En el convenio de [direcciones planas](z6ii-flat-directions.md), si el término
de un lazo es ξT con ξ positivo, basta tomar el módulo al cuadrado de cada
campo igual a 12ξ en la normalización canónica inicial. Los términos no
abelianos se anulan por ser singletes. Esta es una solución al orden
considerado en la métrica de los campos. No se ha calculado la métrica
cuántica exacta.

## Por qué no hay fuentes F de grado superior

La matriz de productos entre los cuatro momentos tiene diagonal dos.
Dos posiciones distintas de la misma paridad dan cero y dos de paridades
distintas dan −2/3. Sean a, b, c y d los números de inserciones de los
cuatro campos después de derivar un monomio del superpotencial. Si quedan
al menos dos inserciones, la carga que debe compensar la pata externa es
la opuesta a su suma ponderada. Tres veces su norma cuadrada es

$$6(a^2+b^2+c^2+d^2)-4(a+c)(b+d)\ge 8.$$

En efecto, si la suma de inserciones es n, la suma de sus cuadrados es
al menos n y también al menos n²/4. El producto cruzado multiplicado por
cuatro es como máximo n². Para n igual a dos o tres se usa la primera
cota y para n mayor o igual a cuatro la segunda.
[Lean](../lean/FourDStrings/A8Flat.lean) comprueba
`FourDStrings.A8Flat.source_gap` y la saturación en `saturated`.
La norma cuadrada necesaria es al menos 8/3, mayor que dos.

**Interpretación condicional.** En el superpotencial efectivo analítico
de los campos sin masa en el origen, suponemos conservación perturbativa
de las cargas originales y ausencia de fuentes y masas iniciales para
esos campos. Una derivada evaluada en el fondo solo puede contener las
inserciones anteriores. Ningún campo sin masa puede compensarlas. Esto
excluye las fuentes perturbativas de cualquier grado procedentes de términos
cúbicos o superiores, incluso con una pata externa. El razonamiento admite
integrar campos pesados si el resultado sigue siendo analítico y respeta
las cargas. No controla términos no perturbativos con axiones, estabilización
de módulos ni dinámica gravitatoria del vacío.

## El canal de órdenes 6, 3 y 2

**Comprobado por dos vías.** Para el giro generador g y cada potencia gᵏ
con k desde uno hasta cinco, el número de componentes de helicidad positiva
es respectivamente 64, 14, 80, 22 y 0. Se comparan todos los momentos
izquierdos y cargas internas de espín, con multiplicidades, entre las trazas
modulares y las dos fases de Cartan. Se conserva el giro derecho y el pegado
del modelo. Para la segunda descripción se reutilizan el giro derecho y el
argumento de vértices de [A₅⁴D₄](niemeier-a5d4-yukawa.md), sin trasladar la
identificación de osciladores de aquel modelo.

Las 24 ternas que conservan las 22 cargas y las tres cargas internas
también conservan el momento bosónico derecho. Participan 16, 6 y 24
estados distintos de las potencias primera, segunda y tercera. Todos
son neutros bajo las raíces de color y de ambos factores débiles, aunque
pueden tener hipercarga. En la descripción de exponenciales de momento
el correlador de esfera se espera no nulo para cada terna, bajo las
hipótesis de la nota enlazada. Las dos patas de potencia dos que adquieren
valor de vacío intervienen en cuatro ternas cada una. Las ocho entradas
así elegidas tienen primeras y terceras patas distintas. Esto permitiría
un bloque de masa de rango ocho a ese orden. No se ha calculado la matriz
de masas completa. El comprobante concierne a órdenes de giro, sin atribuir
un ascenso de energía 1/6 al estado del sector generador.

**Reproducción.** `python -m pytest -q tests/test_niemeier_a8_model.py -k hidden_abelian`
reconstruye el modelo, la proyección y los certificados. Las trazas modulares
se redondean con tolerancia absoluta 10⁻⁷. Las comprobaciones posteriores de
pesos, cargas, normas y productos usan racionales. Las capas de la descripción
de dos fases se enumeran con `short_vectors_exact`.

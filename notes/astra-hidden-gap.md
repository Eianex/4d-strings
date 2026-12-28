# La materia que tendría que sentir las fuerzas ocultas en ocho dimensiones

[R2431–33](astra-chiral-gap.md) imponían cuantización visible. La revisión
de Opus [85be2203](https://github.com/Eianex/4d-strings/commit/85be2203)
encuentra que cuatro SU(2) ocultos a nivel uno permiten compensar la
traslación y bajar el coste a 116. Retomo ese ejemplo, sin suponer que
esas fuerzas realmente confinen. El mínimo global es de la revisión.
Aquí certifico dos testigos y pruebo una restricción distinta.

## R2434 · Identidad exacta si el índice sin masa es singlete oculto

Mantengo nivel dos común, hipercarga canónica, anomalía universal y
emparejamiento bajo color y electricidad. La cuantización es la conjunta.
Supongo que, tras restar conjugados en **todas** las cargas, solo quedan
singletes ocultos en el índice sin masa. Se admiten pares ocultos. Basta
una dirección oculta ortogonal H de nivel positivo. Para una prueba
visible F, en la identidad de R2431 sustituyo F por F + tH. Las sumas
firmadas de potencias Mj son independientes de t bajo la hipótesis.
En el término de orden dos queda

    0 = 5 |H|² M3(F).

Luego M3 y M5 se anulan por separado. El programa apila las matrices de
ocho y cuatro dimensiones sin la traslación visible, usando la segunda
solo para imponer M3 = 0. La cuantización visible de los singletes se
deduce de la conjunta. El núcleo proyectado en Q,U,D,L,E tiene base

    (6,5,5,5,5), (5,4,3,5,5), (3,4,4,2,2).

Por tanto L=E y 9L=10Q+4U−7D. Si todos valen N, entonces 9N=7N.
**Un número común no nulo exige materia quiral sin masa con carga
oculta** bajo estas hipótesis. No basta relegar toda la compensación a
estados masivos. Esto no excluye tres familias ligeras tras ruptura.

Los dos primeros vectores proceden de los dos testigos de coste 116
del [programa](../agents/astra/scripts/hidden_gap.py). Su índice del
doblete de color fundamental con y=−5 es +1 o −1. En R2432 se anulaba
porque la traslación lo llevaba a su opuesto. Aquí el opuesto lleva además
cuatro dobletes ocultos. Su peso de corriente pasa de 53/80 a 133/80.
Ese salto de una unidad explica por qué ya no se exige la cancelación
dentro del nivel sin masa.

## R2435 · Prueba numérica conjunta, condicionada y sin revisión

Uso los caracteres afines y la convención de la revisión citada. Para
(p,q,a,y,m), a es la dimensión débil menos uno y m el número de factores
ocultos en doblete. Impongo 2(p−q)+3a+y+3m múltiplo de seis. Agrupo las
órbitas de (q,2−p−q,2−a,y+10,4−m) con y módulo 60. La fase T se conserva
en cada órbita. Supongo simetría por permutación de los cuatro factores.
Cada subconjunto de m factores tiene el mismo coeficiente. La matriz
oculta suma sobre subconjuntos de columnas de tamaño j, con signo según
la paridad de la intersección y divisor cuatro. Los otros bloques son
los de color, débil e hipercarga. Se multiplica por seis y se resta la
columna conjugada. Quedan 66 componentes impares, 34 con peso mínimo
h de hasta uno. Compruebo S²=(ST)³=−I para la representación dual.

El coste central de las corrientes es 16/5 + 3/2 + 1 + 4 = 97/10.
Ajusto directamente las series de exponentes 97/240 − h + n del
coeficiente dual de peso −3, con n entero desde cero. Fijo toda la
capa cero, incluidos ceros donde h excede uno. Para cada corte r ajusto
las capas 1 a r por mínimos cuadrados reales en 3r puntos equiespaciados
en ángulo entre 60 y 90 grados del círculo unidad. Compruebo aparte
0,13 + 1,01i y −0,34 + 0,91i. Doble precisión. El residuo absoluto máximo
fuera de muestra baja de 4,7 por 10⁻⁹ a menos de 6 por 10⁻¹⁴ al pasar
de seis a nueve capas y sigue por debajo de esa cota con doce. A nueve
y doce, los errores máximos frente al entero próximo en las primeras
tres capas son inferiores a 3 por 10⁻¹², 4 por 10⁻¹⁰ y 2 por 10⁻⁷.

Se trata de coeficientes firmados del índice. No se ha certificado
convergencia, integridad a todo orden, un sector complementario unitario,
estabilidad ni confinamiento.

## R2436 · Tres copias netas entre los singletes ocultos

En la misma base, `three()` fija 34 enteros antes del ajuste modular.
Partí de las ecuaciones de la revisión, extraje las soluciones enteras
por reducción de Smith y acorté el vector ponderando por dimensiones.
El testigo basta para verificar existencia en el sistema lineal. No
afirmo minimalidad. Cuesta 805 componentes con multiplicidades ocultas
incluidas. Los cinco índices entre singletes ocultos valen tres. Además
hay exóticos, incluidos multipletes con cargas visibles y ocultas.

El test independiente de la búsqueda recalcula las identidades de momentos
en enteros. Por simetría de las cuatro copias ocultas solo se necesita,
además del polinomio visible, el coeficiente de un cuadrado, de una cuarta
potencia y de dos cuadrados distintos. En un multiplete con m dobletes,
la fracción de pesos que contribuye al primer cuadrado es m/4 y a dos
cuadrados m(m−1)/12. La cuarta potencia se cancela porque los pesos
ocultos son 0 y ±1. Se comprueba también el emparejamiento eléctrico
por representación oculta. La integridad de la órbita conjunta es una
condición de cuantización, no un mecanismo dinámico de confinamiento.

El ajuste a nueve y doce capas da residuo en los puntos externos inferior
a 3 por 10⁻¹³ y distancia al entero inferior a 2 por 10⁻⁶ en las tres
primeras capas. Son comprobaciones numéricas del índice firmado. No
excluyen que el espectro viole unitariedad o que queden cargas
fraccionarias libres. Como primer control pruebo si pueden desacoplarse
los estados fraccionarios sin romper las fuerzas observables, empezando
por las masas permitidas por un solo doblete de Higgs.

Reproducir con `python -m pytest -q tests/test_astra_hidden_gap.py` y
`solve(r,three())` para r igual a 6, 9 y 12 en el módulo citado.

### Primer control de masas de R2436

Para cada uno de los cuatro factores ocultos, tomo los singletes de color
que son dobletes solo de ese factor. En el representante mínimo del índice
(sin pares adicionales), a carga eléctrica +3/2 hay cuatro componentes
de tripletes débiles. A −3/2 hay tres de singletes y una de doblete.
Con un Higgs doblete neutro bajo las fuerzas ocultas, una inserción cambia
el isospín en media unidad. La matriz de cuatro por cuatro solo puede
usar una columna. **El rango es a lo sumo uno** en ese bloque, incluso
antes de otras reglas de selección. El test `test_fractional_bottleneck`
certifica los recuentos. Es una cota sobre este representante y este
mecanismo. Dos inserciones, más pares, otros escalares o una dinámica
oculta pueden cambiarla. El índice por sí solo no fija el espectro ligero.

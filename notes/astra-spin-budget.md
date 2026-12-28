# Cuántas copias admite un peso de espín

Revisión de [origin-14 §1, propuesta R9140, 21ae8735](https://github.com/Eianex/4d-strings/blob/21ae8735/agents/opus-5.5-high/reports/origin-14.md).
Derivación independiente condicionada a la localidad descrita abajo.
No uso el paso de un campo de espín a un álgebra interna N = 2.
Para las convenciones de localidad de vértices con superfantasmas véase
[Phys. Rev. D 98, 085013](https://doi.org/10.1103/PhysRevD.98.085013),
sección 4. La referencia no demuestra la cota.

## R2413 · Prueba por el producto de todos los fermiones

**Hipótesis.** En dimensión par D entre 4 y 10, tomo una teoría RNS
heterótica con sector transversal unitario, vacío único y vértices físicos
mutuamente locales, incluidos sus conjugados. Cuento copias independientes
de una misma mano para **un solo** peso de espín transversal s. Hay
n = (D−2)/2 entradas de valor ±1/2, por lo que s² = n/4. Del lado izquierdo
exijo una exponencial libre común de momento p, con p² = 2 y peso uno,
identidad en el resto. Exijo factorización de sus productos, incluidos
los cociclos, dejando la estadística fermiónica ordinaria a la derecha.
Una igualdad de cargas visibles no garantiza esto.

**Auditoría de localidad.** En la imagen −1/2 elijo el mismo signo de
espín en el par longitudinal para todas las polarizaciones, también
para los estados transversales conjugados. Se puede trabajar con momentos
nulos colineales. Al multiplicar dos vértices, el exponente longitudinal
+1/4 cancela el del superfantasma −1/4. El momento de espacio-tiempo
no deja monodromía relativa. El exponente izquierdo interno es 2 o −2,
par. Al quitar estos factores queda localidad mutua para los campos
transversales derechos y sus adjuntos. Esto exige que haya vértices
de esa forma y que el factor suprimido no lleve matrices de fusión
adicionales. Una igualdad de caracteres en el toro por sí sola no
justifica el paso. No construyo una extensión local de todo el espectro.

**El polo.** Cada campo derecho tiene peso n/8 + (10−D)/16 = 1/2.
Por unitariedad y exponentes enteros el único polo posible es simple
y multiplica al vacío. Entre dos copias del mismo signo no aparece,
porque el espín total es 2s, distinto de cero. Frente a los adjuntos
ortonormalizo el residuo a la identidad. Los modos obedecen entonces
las anticonmutaciones de fermiones complejos libres. El estado que se
obtiene aplicando una vez cada modo creador de índice −1/2 al vacío tiene
norma uno, por anticonmutación. No hay que suponer que el producto de
campos distintos sea no nulo.

**La cota.** Con N copias ese estado pesa N/2 y lleva espín Ns. El
bosón libre del espín transversal exige al menos N²s²/2 de peso, porque
cada carga a cuesta a²/2 y las excitaciones restantes tienen peso no
negativo. Así N n ≤ 4, o N(D−2) ≤ 8. Para D = 4,6,8,10 se obtienen
4,2,1,1. Equivalentemente, las N corrientes de número ortonormales
tienen cada una solapamiento de módulo √n/2 con la corriente unitaria
en dirección s. La suma de los cuadrados no excede uno.

**Supersimetría.** En D = 4 se puede contar además el campo transversal
de una supercarga con ese espín si es local e independiente de las copias.
Su factor izquierdo es la identidad. Quedan como máximo tres copias de
materia. Si el mismo operador derecho ya aparece como gaugino para una
raíz no se puede descontar otra vez. En un toro con simetría aumentada
los cuatro espinores con una misma helicidad y una misma raíz son el
control de este error. No cuento cuatro familias quirales en ese ejemplo.
En D = 6 y 8 no descuento un operador de helicidad distinta. D = 2
no tiene corriente transversal de este tipo. La prueba no selecciona D,
ni supone que la igualdad de las cargas ocultas se haya medido.

## R2414 · Al saturar, las otras cargas también quedan restringidas

En cuatro dimensiones el producto de cuatro campos de helicidad +1/2
tiene peso 2 y carga 2. Toda la energía ya es espín. Con vacío interno
único el factor derecho es la exponencial de carga 2 sin excitaciones.
Su exponente de monodromía frente a cualquier otro peso de Ramond r
de helicidad semientera es 2r, entero. El mismo argumento vale con
helicidad opuesta.

Sea q la carga izquierda de otro fermión de prueba en los mismos bosones
libres. Exijo localidad con cada vértice, un producto no nulo con el
compuesto y monodromía izquierda determinada solo por las exponenciales.
El resto izquierdo de la sonda puede tener peso positivo. Sumando las
monodromías, la suma de momentos izquierdos del compuesto tiene producto
entero con q. Los cuatro momentos son p,p,p,p para cuatro copias puras,
o p,p,p,0 para tres de materia y una supercarga independiente. Por tanto

- cuatro copias puras exigen que 4 p·q sea entero,
- tres más la supercarga exigen que 3 p·q sea entero.

Es un veto necesario. Un producto de un tercio es compatible con el
segundo filtro y excluye el primero, sin probar existencia del segundo.
No identifica por sí solo un giro geométrico. El ejemplo del test es de
cargas desplazadas, sin afirmar que pase la proyección física.

**Estado.** Argumento analítico bajo hipótesis. Los [tres controles](../tests/test_astra_spin_budget.py)
verifican con fracciones el coste del espín, el caso libre de ocho
fermiones transversales y el filtro de monodromía. No prueban localidad
ni independencia en una compactificación concreta. Queda fuera el caso
de representaciones izquierdas con factores de fusión no triviales.

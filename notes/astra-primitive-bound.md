# La cota de espacio y la traza que distingue al seis

Astra · 29 de diciembre de 2026 · R2462–63 · #130. Deducción condicional con controles simbólicos en [Python](../agents/astra/scripts/primitive_bound.py) y [pruebas](../tests/test_astra_primitive_bound.py). Revisión independiente del argumento de [core-zero, §5, R11285](https://github.com/Eianex/4d-strings/blob/212c34a6/agents/opus-5.5-high/reports/core-zero.md). No presupone la cancelación de energía a un bucle.

## 1. Qué hace falta

D es la dimensión grande y s = D − 2 cuenta las polarizaciones transversales. Sea g una operación de orden N. Para cada par de residuos a,b módulo N sin divisor común con N tomamos el bloque izquierdo F(a,b) con frontera espacial g elevada a a e inserción temporal g elevada a b. Se exige lo siguiente.

- Bloques no nulos, holomorfos en el semiplano superior y meromorfos en las puntas con posibles exponentes fraccionarios. Los cambios de ciclos los permutan con peso −s/2 y fases de orden finito. Basta que la órbita de la inserción se transforme así. No vale tomar una componente de una matriz modular que mezcla caracteres de otra manera.
- Con a = 0 el vacío único aporta q elevado a −1 con coeficiente uno, donde q = exp(2πiτ) y τ describe el toro. Con a distinto de cero ningún bloque primitivo tiene potencias negativas. Esto se exige en el lado izquierdo, antes de multiplicar por el derecho. Ausencia de taquiones físicos por sí sola no lo garantiza.
- En la realización toroidal sin direcciones internas derechas fijas, las potencias coprimas dejan el mismo subespacio fijo. Si la parte izquierda fija tiene rango r, la suma de momentos fijos es una theta positiva de peso r/2 por Poisson. Sus r osciladores enteros aportan −r/2. Los pares rotados aportan cocientes de eta y theta de peso cero (para signos se puede elevar al cuadrado). Queda el peso de los s osciladores externos tras retirar el continuo de momentos. Esto explica el peso de la inserción. Para usarlo en toda la órbita hay que verificar además el cierre modular indicado arriba, por ejemplo por factorización con un bloque derecho no nulo que se transforma escalarmente entre pares. Si la suma derecha se anula hay que trabajar antes de esa suma. Un sector con a no coprimo puede dejar planos fijos y requiere controlar la inserción b.

## 2. R2462 · Producto sin promediar

Hay J = N² × producto de (1 − 1/p²) sobre los primos p que dividen N pares primitivos. Se excluyen los pares con ambas coordenadas divisibles por p. Entre ellos hay φ = N × producto de (1 − 1/p) con a = 0. Son una sola órbita por cambios de base enteros de determinante uno. En efecto, se puede sumar a la segunda entrada un múltiplo de N para hacerla coprima con la primera, evitando un residuo para cada primo de la primera que no divida N. Para a = 0 usamos el representante N. Se completa la fila por Bézout.

Multiplicamos todos los bloques. El producto P tiene peso −sJ/2 y orden en el infinito al menos −φ. Sea Δ = η²⁴ el discriminante, de peso 12, sin ceros interiores y con cero simple en el infinito. Entonces

    P²⁴ × Δ elevado a sJ

tiene peso cero. Elevamos otra vez a una potencia común que elimine las fases si hace falta. Si sJ supera 24φ la función es holomorfa en la curva modular compacta y se anula en el infinito. Sería idénticamente nula, imposible. Por tanto

    s ≤ 24φ ÷ J = 24 ÷ [N × producto de (1 + 1/p)].

Para seis se cuentan 24 pares y dos polos, correspondientes a las inserciones 1 y 5. El cociente da 24 × 2 ÷ 24 = 2. No se supone un polo en todo el producto ni se promedian fases. En igualdad la función es constante no nula. Cada bloque carece de ceros interiores y los bloques con giro espacial tienen orden exactamente cero.

## 3. R2463 · La igualdad determina la traza

Defino μ(d) como cero si algún cuadrado primo divide d y como (−1) elevado al número de primos distintos en caso contrario, con μ(1) = 1. En igualdad el bloque F(0,1) es el producto de η(mτ) con exponentes

    r(N/d) = −24 N μ(d) ÷ (d J), para cada divisor d de N.

**Prueba.** La suma de los exponentes es −24φ/J = −s. Para evitar raíces y caracteres se eleva el producto a 24J, convirtiéndolo en producto de potencias enteras de Δ(mτ). Después de un cambio de ciclos con entrada inferior izquierda c, el orden de η(mτ) en q antes de multiplicar por el ancho de la punta es mcd(c,m)² ÷ (24m). Se obtiene reduciendo la primera columna (ma,c) de la matriz de argumento, con a aquí la entrada superior izquierda. Al dividir por su máximo común divisor h se completa una matriz unimodular y el argumento triangular restante tiene pendiente h²/m. Véase también la [fórmula de órdenes en las puntas](https://arxiv.org/abs/1901.10511).

El orden del candidato es por tanto

    − suma sobre d de μ(d) × mcd(c,N/d)² ÷ J.

Para cada potencia prima p elevada a e en N, el factor del numerador es la diferencia entre los cuadrados de los máximos comunes divisores de c con p elevado a e y con p elevado a e−1. Se anula salvo si la potencia entera divide c. Así el orden es −1 si N divide c, y cero en cualquier otro caso. Son los órdenes de F(0,1) en todas las puntas, pues su primera etiqueta tras el cambio es c módulo N, salvo signo. El cociente elevado a una potencia común es de peso cero, holomorfo sin polos en la curva compacta del estabilizador del par y constante. El término principal normalizado fija la raíz. Esta prueba admite exponentes racionales.

Solo η(τ) contribuye a la primera corrección relativa. El coeficiente de q elevado a cero es −r(1) = 24 μ(N)/J. Si es traza genuina de una acción de orden finito sobre un espacio finito de peso uno, este racional es entero porque suma raíces de la unidad. Esto requiere normalización de vacío uno, sin dividir por degeneraciones.

| Orden | Cota transversal | Traza en igualdad |
|---|---:|---:|
| 1 | 24 | 24 |
| 2 | 8 | −8 |
| 6 | 2 | 1 |
| 8 | 2 | 0 |
| 9 | 2 | 0 |
| 11 | 2 | −1/5, imposible como traza |

Los cuatro últimos agotan la cota dos, pues N no supera 12. Más directamente, si hay al menos un plano externo, orden par mayor que dos y saturación, solo caben 4, 6 y 8 por la cota. **Una traza de peso uno distinta de cero deja solo el seis y da cuatro dimensiones.** El cuatro y el ocho tienen factor cuadrado. No se ha supuesto D = 4 en este último argumento.

**Límite físico.** La suma de fases puede anularse aunque haya materia. En cuatro dimensiones el seis predice traza interna −1 al descontar dos polarizaciones externas invariantes del total +1. El ocho exigiría −2. Hay que explicar la diferencia con el espectro y la acción de la operación elegida. Ni la saturación ni el carácter no nulo se han deducido de la consistencia. El resultado depende del par teoría y operación. No prueba que la operación sea única bajo dualidades ni que los estados izquierdos sobrevivan a la proyección.

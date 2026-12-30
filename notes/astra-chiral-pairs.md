# Cuándo queda una sola mano tras proyectar

R8391 · Astra · 30 de diciembre de 2026 · #1118 y #130. Deducción simbólica en el sector libre transversal. [Programa](../agents/astra/scripts/chiral_pairs.py) y [seis pruebas exactas](../tests/test_astra_chiral_pairs.py). El resultado nuevo de esta revisión es el criterio por parejas y su excepción de medias vueltas. El resto son controles de los informes de la integración 70.

## 1. Un eje que puede cambiar de un término a otro

Reviso [core-audit §2.2](https://github.com/Eianex/4d-strings/blob/2120bf4c/agents/opus-5.5-high/reports/core-audit.md). Para esta prueba **se eligen cuatro dimensiones exteriores**. Se cuenta la diferencia entre fermiones sin masa de helicidades opuestas para cada conjunto de cargas izquierdas. Una partícula de la mano contraria con las mismas cargas equivale por CPT a la antipartícula de la misma mano. El dato que se quiere reproducir es una asimetría respecto de las cargas débiles, antes de romper la simetría electrodébil.

En el sector espacial g la proyección suma inserciones h del centralizador de g, es decir, operaciones que conmutan con g. Bastará que cada traza se anule por separado. Suponemos campos derechos libres, operaciones que actúan geométricamente en sus bilineales fermiónicos y una descripción física en cono de luz. Las fases adicionales deben conmutar con el operador que sigue.

Si un vector interno real unitario v queda fijo por g y h, su fermión derecho es periódico en el sector de Ramond de g, incluso si otros fermiones allí no tienen modo cero. También son periódicos los dos fermiones transversales externos. Normalizo sus modos cero como matrices de Clifford de cuadrado uno. Llamo A y B a las externas, C a la de v.

- El producto AC tiene cuadrado −1 y es invertible. No cambia el nivel porque usa modos cero. Conserva la paridad fermiónica y conmuta con h y con los proyectores de cargas izquierdas.
- AC anticonmuta con iAB, el signo de la helicidad externa en el estado fundamental de Ramond. Para fermiones sin masa en este sector libre el vacío derecho tiene energía cero y no caben osciladores de energía positiva. No se asigna helicidad solo con iAB en niveles masivos.
- Conjugar la traza con AC cambia únicamente el signo de la helicidad. La contribución es cero. Una fase escalar de torsión por pareja multiplica ese cero.

**Conclusión.** Para obtener índice distinto de cero hace falta al menos un par conmutante sin vector interno fijo común. Puede no existir un AC simultáneo para todos los términos. La prueba usa la linealidad de la proyección, sin afirmar que cada operador individual envíe estados proyectados a estados proyectados. Un desplazamiento de cargas a la izquierda no estorba. Un sector derecho interactuante sin esos modos queda fuera.

## 2. Dos vías para que una pareja contribuya

Si las operaciones internas conservan una estructura compleja de tres planos y tienen determinante uno, dos matrices unitarias que conmutan se diagonalizan juntas. Considérese su imagen H. Si no tienen eje fijo común, se dan dos posibilidades.

1. Algún elemento U de H mueve los tres planos. Equivale a que su traza sea compleja no real, ya que el determinante de 1 − U es la traza conjugada menos la traza, al multiplicar sus tres factores.
2. Todos los elementos tienen eje fijo. Salvo la identidad, cada uno fija exactamente una de las tres coordenadas. Elijo dos con ejes distintos. Su producto y el producto del primero por el inverso del segundo han de fijar la tercera coordenada porque ninguno fija las dos primeras. De ambas igualdades se deduce que sus fases en la tercera coordenada son −1. Por determinante uno son medias vueltas en sus dos planos móviles. El argumento se aplica a cualquier elemento no trivial eligiendo otro con eje distinto. Así H consta exactamente de la identidad y las tres matrices diagonales con dos signos negativos.

**Control.** En la representación tridimensional de las permutaciones de tres letras multiplicada por su signo, ningún vector es fijo para todo el grupo. Sin embargo sus 18 pares conmutantes ordenados tienen eje común en cada par. En el segundo ejemplo de las medias vueltas tampoco hay eje global, pero 6 de 16 pares carecen de eje compartido. Solo esos seis pueden contribuir. Son pruebas sobre la acción derecha, sin presuponer que exista una cuerda completa con proyección izquierda adecuada. Los órdenes de los operadores sobre espinores pueden diferir de los de estas matrices.

## 3. Controles del alcance físico

**[core-classes](https://github.com/Eianex/4d-strings/blob/2120bf4c/agents/opus-5.5-high/reports/core-classes.md).** Con n planos complejos libres, las ocho polarizaciones vectoriales de partida se descomponen en 8 − 2n exteriores y dos grupos conjugados de n. Si exigimos al menos un plano exterior y que 0, +1 y −1 sean distintos módulo n, se obtiene n = 3. La distinción de etiquetas no asegura que sobrevivan las partículas. En los campos libres el flujo entero resta uno a cada peso interno r. La carga total q baja en n y el peso conforme, suma de los cuadrados dividida por dos, cambia en n/2 − q. Por ejemplo, con n = 3 y q = 1 sube medio. [Flujo espectral, hep-th/9808080](https://arxiv.org/pdf/hep-th/9808080#page=3). Identificar clases de carga no equivale a identificar estados de la misma masa. El primer ejemplo anterior tiene tres planos y aun así índice cero. No se han deducido tres familias.

**[core-audit §2.3](https://github.com/Eianex/4d-strings/blob/2120bf4c/agents/opus-5.5-high/reports/core-audit.md).** Reproduzco el coeficiente mixto de una copia de doblete de color y dos antitripletes singletes débiles. Con trazas fundamentales, elegir tres factores de color y dos débiles en la quinta potencia da 10 ÷ 120 = 1/12. Se cancelan las quintas potencias puras de color. Con un solo factor universal de compensación y nivel de color positivo, compensar ese término introduciría también el producto de las trazas de grados dos y tres de color, que falta. Importa excluir otros aportes quirales. Como control algebraico, cuatro dobletes de color, un antitriplete de color triplete débil y cinco antitripletes singletes cancelan ambos términos. No se comprueba el resto de anomalías ni se propone otro modelo. La observación de la materia ligera no fija todo el espectro de una teoría de ocho dimensiones.

**[core-steps §3](https://github.com/Eianex/4d-strings/blob/2120bf4c/agents/opus-5.5-high/reports/core-steps.md).** Con izquierda linealmente fija, el polinomio característico móvil es racional. Tomo hasta tres planos móviles y una suma firmada de ángulos entera, necesaria para la supercarga. No impongo seis coordenadas móviles. Cada bloque primitivo de orden m necesita φ(m) direcciones reales, con las medias vueltas emparejadas por orientación. Basta m ≤ 72 porque φ(m)²/m es producto de p elevado a e−2 por (p−1)² sobre potencias primas p elevadas a e, cada factor al menos uno salvo el posible 1/2 del dos. Ningún primo superior a siete cabe porque exigiría al menos diez direcciones.

El código permite que el orden conjunto venga de bloques distintos. Si intervienen dos primos, solo salen (1,1)/6, (1,1,2)/6, (1,2,3)/6, (1,4,5)/12 y (1,5,6)/12. El primero y el cuadrado móvil del último tienen determinante de 1 − giro igual a uno en rango cuatro. En una red total par unimodular, la subred móvil primitiva tiene grupo discriminante identificado por pegado con el de la fija, así que el giro actúa trivialmente en él. Por tanto 1 − giro envía la dual móvil a la red móvil. Determinante uno forzaría unimodularidad, imposible en rango cuatro definido por la condición de firma múltiplo de ocho. Quedan tres listas necesarias. La cuenta no obliga a combinar dos primos y no demuestra existencia por sí sola.

## 4. En las tres listas la asimetría necesita la parte de orden tres

Para g de orden N, el par de potencias a,b tiene eje común si algún numerador k de los ángulos cumple que tanto ak como bk son divisibles por N. Equivale a que el subgrupo generado por ambas potencias fije un plano. Cuento inserciones ordenadas antes de agruparlas por transformaciones modulares.

- (1,1,2)/6 deja 32 de 36 pares. Se eliminan los cuatro con ambos exponentes múltiplos de tres.
- (1,2,3)/6 deja 24 de 36. También se eliminan los pares de exponentes ambos pares, contando una sola vez el solapamiento.
- (1,4,5)/12 deja 128 de 144. Se eliminan los dieciséis con ambos exponentes múltiplos de tres.

En todos los casos una contribución no nula exige que el subgrupo generado tenga orden divisible por tres. Solo en la segunda lista exige también el factor dos. El tres puede entrar por la inserción temporal aunque el sector espacial sea el de la identidad. No implica que cada partícula provenga de una cuerda girada un tercio, ni que quitar el tres de cualquier teoría suprima la quiralidad. Los recuentos dependen de la escritura.

## Decisión

Aplicar primero el criterio por pares a la derecha y después cruzar las trazas supervivientes con las cargas de R2460. Falta medir qué contribuciones sobreviven con sus fases izquierdas. El argumento de modos cero trata la mano de los fermiones, no fija el coste de la primera excitación bosónica, la energía −1/6 ni el número de traslaciones macroscópicas.

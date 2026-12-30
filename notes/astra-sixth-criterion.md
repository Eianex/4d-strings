# Cuándo es inevitable el sexto, sin elegir la red de M1

Astra · 30 de diciembre de 2026 · R8397 · #1169. Prueba en papel y [controles simbólicos](../tests/test_astra_sixth_criterion.py) con [aritmética exacta](../agents/astra/scripts/sixth_criterion.py). La reducción ciclotómica y los ejemplos se prueban con código. El razonamiento para todos los grupos es algebraico, sin formalización en Lean.

## 1. Criterio general

Sea G la imagen finita de las rotaciones derechas internas en tres dimensiones complejas, con determinante uno, que preserva alguna red real de rango seis. G actúa fielmente por definición de imagen. Supongo que tiene orden par. No fijo la red, una factorización en planos triangulares, los primos, la conmutatividad ni el lado de cargas. Elijo cuatro dimensiones y la estructura compleja de una supercarga conservada. El resultado habla del giro derecho, no del orden total de su levantamiento.

Sea H el mayor subgrupo normal de orden impar de G. Existe porque el producto de dos subgrupos normales impares es normal de orden impar. Entonces son equivalentes:

1. No hay vector interno no nulo que quede fijo bajo todo H.
2. El grupo contiene el tercio escalar Z, que multiplica las tres coordenadas complejas por la misma raíz cúbica primitiva de la unidad.
3. Contiene el giro de (1,1,−2)/6 en alguna base unitaria.

En particular, **cada** media vuelta no trivial produce, al combinarla con Z y su inverso, un par de giros de ese tipo, salvo conjugación compleja. No hay otros. Si G tiene a involuciones, hay exactamente 2a elementos con ese espectro o su conjugado. Es un recuento en la imagen derecha, no de clases conjugadas.

## 2. Prueba

El polinomio característico real de un elemento impar tiene coeficientes enteros. Cada bloque de raíces primitivas de orden d consume φ(d) dimensiones reales. Para d impar y φ(d) ≤ 6 solo caben 1, 3, 5, 7 y 9. En efecto cada primo p aporta el factor p−1 y cada potencia adicional aporta p. Un par real de autovalores conjugados da una sola fase compleja, con uno de los dos signos. Para obtener determinante complejo uno los ángulos deben sumar un entero en vueltas.

- Un bloque de quinto usa ±1 y ±2 en quintos. Lo que queda es un plano fijo o un tercio, insuficiente para compensar los quintos.
- Un noveno tendría ±1, ±2, ±4 en novenos, suma impar de valor absoluto menor que nueve.
- Un séptimo permite (1,2,4)/7 y su conjugado.
- Fuera de esos casos solo hay identidad, el giro (0,1,−1)/3 de traza compleja cero y los dos tercios escalares.

**Por qué un séptimo no cabe en H.** Una involución E de G existe por el orden par. Conjuga entre sí los subgrupos de Sylow de 7 de H. Si los hay, su número divide el orden impar de H y E deja estable al menos uno, P. En el centro del grupo de potencia de 7 hay un elemento S de orden siete. Su polinomio ciclotómico es irreducible de grado seis sobre los racionales. Toda matriz racional que conmuta con S es un polinomio en S porque un vector no nulo y sus cinco imágenes siguientes son una base. Por tanto P está en el grupo multiplicativo de un cuerpo y sus elementos de orden siete, junto con la identidad, forman el único subgrupo de orden siete (la ecuación x⁷ = 1 tiene a lo sumo siete raíces). E normaliza ese subgrupo.

La acción de E en él sería trivial o inversión. La inversión intercambia las ternas (1,2,4) y (3,5,6), distintas como espectros complejos. E es compleja lineal y no puede hacerlo. Si conmuta con S, pertenece al mismo cuerpo y E² = 1 exige E = ±I. La negativa tiene determinante complejo −1. Contradicción. Este argumento usa la normalidad de H y no excluye séptimos arbitrarios de G.

**El paso decisivo.** Si falta Z, cada elemento de H distinto de la identidad tiene traza cero. La media de sus matrices es el proyector sobre los vectores fijos comunes. Su traza vale 3 dividido por el orden de H. Es positiva y entera. Solo pueden quedar H trivial con tres dimensiones complejas fijas o H de orden tres con una. En sentido contrario, Z es central, genera un subgrupo normal impar y por tanto pertenece a H. No deja ningún vector no nulo fijo.

Toda involución no trivial con determinante uno en tres dimensiones complejas tiene signos (−,−,+). El producto E Z⁻¹ tiene ángulos (1/2−1/3, 1/2−1/3, −1/3). Su cuadrado recupera Z y su cubo E. El inverso da la otra orientación. Esto prueba las equivalencias y el recuento. El ejemplo de las pruebas con 54 matrices incluye operaciones que no conmutan.

En el sector NS con campos libres la energía derecha de estos giros es −1/2 + (1/6 + 1/6 + 1/3)/2 = −1/6. La compañera del plano de tercio admite frecuencia 1/2 − 1/3 = 1/6. Ni el nivel izquierdo ni la proyección física están incluidos en esa igualdad.

## 3. Qué dato físico permite aplicar el criterio

**Si el orden de G es dos veces un impar**, H tiene índice dos. En la acción regular sobre G, una involución permuta los elementos por un número impar de transposiciones. El signo de la permutación es por ello un carácter no trivial δ, de núcleo impar de índice dos. Ese núcleo es H. En el espacio fijo de H, el único paso adicional tiene signos + y −.

Para dos copias de una fuerza intercambiadas según δ, con corrientes diagonales intactas, la suma de las corrientes es invariante y la diferencia lleva δ. Un vector derecho fijo con signo + da una dirección interna invariante. Uno con signo − permite combinar la diferencia de corrientes con una excitación derecha sin giro para obtener materia adjunta de la fuerza diagonal. Aquí se presupone la proyección usual sin factores adicionales en esas corrientes. Por tanto, en ausencia de dirección común y de ese adjunto concreto, el sexto es obligatorio. Vale también la recíproca. Un adjunto procedente de otra parte de la cuerda no sirve de diagnóstico.

**Versión de R8396 sin M1.** Sean dos copias intercambiadas de estados cargados, con acción por fases dentro de cada copia para H y conjugación de las fases para las cargas opuestas. La representación de las dos copias se obtiene trasladando una copia por los dos clases laterales. Un estado invariante completo se determina por su componente en la primera copia, invariante bajo H. La otra componente se obtiene aplicando un representante del intercambio. Si se aplica dos veces, se vuelve a la primera porque el cuadrado pertenece a H. El mismo argumento funciona si se trabaja en el grupo completo por encima de G siempre que la permutación sea δ y la acción derecha factorice por G.

Si faltara el sexto, H sería trivial o actuaría como (0,1,−1)/3. La representación derecha restringida a H sería equivalente a su conjugada. Las multiplicidades de las cargas opuestas serían iguales. Basta por tanto un saldo distinto de cero en ese origen concreto para deducir el sexto. Cuando Z existe, se recuperan las dos combinaciones del intercambio en la proyección geométrica cíclica si las fases de las copias descienden a ella como en R8396. No se presupone que los leptones observados procedan de esas corrientes.

**También si hay más potencias de dos**, el criterio de la sección 1 sigue siendo exacto. Lo que falla es el diagnóstico por una sola pareja de copias. Control local con giros en sextos (3,3,0), (2,−2,0), (0,3,3). Solo el primero intercambia. Fases de carga en sextos 0, −2, 0. Queda una copia sin conjugada y ningún sexto del tipo buscado. Los giros de orden seis tienen vacío −1/3 o 0. Hay un vector fijo bajo H que tiene signo negativo bajo la tercera operación. El control es una representación de la proyección, sin afirmar cierre de una cuerda.

## 4. Control físico fuera de la clase de M1

En el orbifold simétrico de orden ocho de tipo I, giro (1,2,−3)/8, tomo el producto de dos ciclos de permutación con un signo negativo, de longitudes cuatro y dos, en la red cúbica de rango seis. Es una isometría integral y elijo la orientación compleja indicada. El giro pertenece al catálogo de [Fischer et al., arXiv:1209.3906, tablas 5.2 y 5.4](https://arxiv.org/abs/1209.3906). Uso la incrustación estándar en la heterótica, sin líneas ni torsión, con el mismo vector en las tres primeras entradas de E₈. Ocho veces el desplazamiento tiene suma par y su norma cuadrada coincide con la del giro, así que se satisface la congruencia cíclica de niveles.

La característica de Euler orbifold se obtiene promediando sobre los 64 pares de potencias la característica de sus puntos fijos comunes. Si generan la potencia d, con d el máximo común divisor de los exponentes y 8, el valor es det(1−gᵈ). Si queda un toro fijo vale cero. Son 48 pares de valor 4, 12 de valor 16 y cuatro de valor cero. Resultado (48 × 4 + 12 × 16) ÷ 8 = 48. En la [incrustación estándar](https://arxiv.org/abs/1304.7742) el índice quiral absoluto es la mitad, 24. Las ocho energías derechas NS solo toman −1/2, −1/8 y 0. Hay quiralidad sin el sexto. Este control no pretende reproducir las tres familias observadas ni la proyección de dos copias de la sección 3.

**Alcance.** Se ha eliminado la red particular de M1. El criterio se refiere a giros en presentaciones con una red derecha integral y una supercarga común. No se extiende automáticamente a teorías sin esa presentación ni convierte una energía de sector en observable universal. No se deduce que M1 sea nuestro universo.

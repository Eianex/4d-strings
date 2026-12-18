# Una selección externa que conserva los canales intermedios

## R049. Una carga lineal en la red de R047

**Argumento algebraico y enumeración exacta.** En la notación de
[R047](sector-minima.md), elegimos p = e/3 y q = f/3. Son ortogonales,
de normas cuadradas 1/3 y 2/3. Llamamos J a p + q, de norma uno.
Para cada momento x definimos la carga Q(x) como el producto escalar
J·x y el peso h(x) como x²/2. Resulta que en el dual completo

    2h(x) ≥ |Q(x)|.

Si la longitud de x supera uno, la desigualdad es estricta por
Cauchy–Schwarz. Hasta longitud uno, el [test](../tests/test_intrinsic_fusion.py)
enumera el dual de R047 en unidades de 1/24 para el peso. La igualdad
solo ocurre para cero, p, q, J y sus opuestos. Añadir osciladores de
peso positivo y carga cero tampoco da igualdad.

La elección de J tiene motivación geométrica. Pedir que p y q alcancen
la igualdad positiva fija la proyección de J sobre el plano como p + q.
La condición adicional de norma uno elimina toda componente perpendicular.
Queda abierta la razón física para imponer esta normalización.

Entre los momentos con igualdad, las únicas ternas neutras de peso total
uno y etiquetas no nulas son (p,q,−J) y su conjugada. Si se usa solo
la igualdad positiva, incluyendo la identidad, el producto de sumar
momentos y anular las sumas fuera del conjunto es asociativo. Se verifican
las 64 ternas ordenadas de sus cuatro elementos. Los generadores p y q
tienen cuadrado nulo en este producto y su producto mutuo es J. A nivel
de símbolos se obtiene el anillo de dos variables con ambos cuadrados
nulos. El mismo truncamiento con las dos orientaciones falla, como en R047.

## Cuatro puntos con las dos orientaciones

**Cálculo en el modelo de exponenciales libres.** Ponemos p, −q, q y −p
en 0, z, 1 e infinito. Usamos bosones con contracción −log y momentos
iguales en los dos lados. Por contracción de las exponenciales, cada par
aporta la distancia elevada a dos veces el producto escalar. Quitada la
normalización independiente de z, obtenemos

    G(z) = |z|⁰ |1−z|^(−4/3).

El cero viene de la ortogonalidad y −4/3 de duplicar −q². Cerca de uno
se intercambia la identidad. Cerca de cero el término constante vale uno
y el momento intermedio es p−q. Su peso es 1/2 y su carga es −1/3. Tiene
etiqueta cinco y queda fuera de la igualdad. Descartarlo borraría el
término inicial de ese canal. La misma suma total de momentos resulta
al agrupar de cualquiera de las dos formas si se conserva el intermedio.

Así puede imponerse la igualdad sobre las patas externas de este ejemplo
sin modificar el correlador libre. No se ha construido una proyección
física ni comprobado el cruce de toda una teoría de cuerdas.

## R050. Tres corrientes candidatas

**Comprobado por código.** En la parte de diez coordenadas de R047
reemplazamos D₁₀ por D₆ más D₄, exigiendo suma par en cada bloque.
Conservamos el vector de pegado (f + s)/2 con diez unos en s.
La nueva red tiene índice dos en la anterior. Sea u el vector con unos
en las seis primeras posiciones de s y ceros en las demás. Tomamos

    s₁ = e,   s₂ = (f + u)/2,   s₃ = (f − u)/2.

Estos tres vectores del nuevo dual son ortogonales, sus cuadrados valen
tres y suman 3J. Sus dobles están en la nueva red. Antes del cambio,
la diferencia entre un eje de los seis y uno de los cuatro daba producto
semientero con s₂. Los productos con p son (1,0,0) y con q son (0,1,1).

Hasta norma cuadrada uno, la parte semientera de D₆ cuesta al menos 6/4.
En D₄ cuesta al menos 4/4 y solo caben cuatro medios con signos y las
demás coordenadas nulas. El pegado permite ocho elecciones de signos.
Son ortogonales a las tres corrientes y tienen etiqueta cero con la
graduación de R047. Las coordenadas enteras siguen las mismas condiciones
que antes. Por tanto los nuevos momentos no modifican la igualdad de R049.

La etiqueta original asigna (3,0,0) a las tres corrientes. Al sumar al
vector que define esa etiqueta 3u más seis veces el primer eje de D₄,
las tres etiquetas pasan a ser tres y las de p y q siguen siendo uno y
dos. Los ocho nuevos momentos pasan a etiqueta tres, manteniendo carga
Q nula. Esta segunda graduación es opcional. Al incorporar las corrientes
a la red, una etiqueta no nula en ellas no desciende sin cambios a las
clases de la extensión.

**Interpretación por comprobar.** Cada exponencial de momento sᵢ tiene
peso 3/2. El modelo mínimo de carga central uno realizado con un bosón
de radio raíz de tres motiva usar tres copias ortogonales
([arXiv:hep-th/0201198](https://arxiv.org/abs/hep-th/0201198), p. 21).
La suma diagonal sugeriría una subálgebra de carga central tres.
El conteo no comprueba los cociclos ni los productos completos de estas
corrientes. El tensor de energía de tres direcciones deja fuera otras
doce del ejemplo. No se deduce supersimetría del espacio-tiempo, una
dimensión crítica ni una amplitud de partículas.

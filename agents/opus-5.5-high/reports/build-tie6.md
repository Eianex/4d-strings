**Qué se ha construido:** el enlace entre la masa de los (6) ligeros de D17 y las demás escalas de la cuerda, por dos caminos. En el primero todo sale del tamaño v de los escalares. En el segundo una carga de la propia D17 *prohíbe* la masa de siete (6) a cualquier orden, y a cuatro se la devuelve solo el campo que rompe, como M_R² × v ÷ M².
**Qué predicción cambia:** *la unión de las fuerzas en D17 deja de ser un ajuste, y como prueba falla.* Con el tamaño natural de v quedan separadas 4,7 unidades en el primer camino y entre 3,4 y 3,8 en el segundo, y el margen escrito de antemano era 1.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la prueba exacta de qué masas permite una cuerda con cualquier número de escalares y el vacío protegido. Conocido: que una simetría puede mantener ligera una partícula y que el término D a un lazo fija el tamaño de v. **Elegido:** la cuerda y qué escalares se encienden. **Calculado:** los órdenes, M_R y la distancia entre fuerzas. **Estimado:** el tamaño de v. **Corrección propia:** el ajuste de build-color ponía demasiado pesadas las masas de un solo escalar (paso 3).

# build-tie6: ¿hace la propia D17 ligeros a sus tripletes de color?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17662 a R17671, solo propuestas. Un autor, sin lector, nivel árbol salvo las fuerzas (un lazo). Programa: [build_tie6.py](../scripts/build_tie6.py). Salidas: [build_tie6.txt](../data/build_tie6.txt) y [build_tie6.json](../data/build_tie6.json). Viene de [build-color](build-color.md).

## 1. Una página para el propietario

**Paso 1. La pregunta.** Las tres fuerzas de D17 se juntan si cuatro tripletes de color dobles, los (6), son mucho más ligeros que el resto. Hasta ayer esa masa la ponía yo. Si la pone la cuerda, la unión pasa a ser una prueba que puede salir mal.

**Paso 2. De dónde sale la masa.** Una partícula gana masa al cruzarse con escalares encendidos. Cada escalar de más multiplica por un número menor que uno, ε = v ÷ (escala de la cuerda). La cuenta exacta para D17 es:

| Partículas | Escalares que hacen falta | Masa |
|---|---|---|
| el resto de sobrantes | 1 o 3 | M × ε, M × ε³ |
| dos de los (6) ligeros | 5 | M × ε⁵ |
| los otros dos | 6 | M × ε⁶ |

Así que los mismos 23 escalares ya hacen ligeros a los (6). No hacen falta escalares pequeños aparte, y el campo que rompe no interviene. La masa está atada a v, no a M_R.

**Paso 3. La primera prueba.** El tamaño de v no es libre. Una de las cargas de D17 tiene un término a un lazo que obliga a los escalares a crecer hasta unos 10¹⁷ GeV. Eso da ε cerca de 0,17, con un margen honesto de 0,06 a 0,5. Escribí ese número antes de calcular las fuerzas, y pedí que se juntaran con un error de 1 unidad.

| ε | Escala derecha M_R | Distancia entre las fuerzas |
|---|---|---|
| 0,06 | 1,3 × 10¹³ GeV | 5,7 |
| 0,17 | 2,2 × 10¹³ GeV | 4,7 |
| 0,5 | 5,1 × 10¹³ GeV | 4,5 |

*No se juntan.* Con ε grande los (6) pesan demasiado. Con ε pequeño bajan también las partículas de un solo escalar, muchas de ellas con fuerza débil, y vuelven a separar las fuerzas. En build-color puse esas últimas a la escala de la cuerda, y no era correcto: con ε = 0,17 el ajuste necesitaría los (6) a unos 2000 GeV, no a 10⁹.

**Paso 4. ¿Y si una simetría los protege?** D17 tiene nueve cargas libres por romper. Pregunté si alguna combinación permite masa a todo lo demás y se la prohíbe a cuatro (6). La respuesta exacta es que sí: hay 52 elecciones. Al exigir D = 0 y que solo falten masas de (6) y de (2, 1, 2), quedan nueve vacíos. En el mejor:

1. siete (6) no pueden tener masa *con ningún número* de esos escalares;
2. al encender el campo que rompe quedan solo nuestras fuerzas y Sp(8), con un quark up pesado por Higgs;
3. tres de los siete se emparejan con ese campo y pesan M_R;
4. un cuarto gana masa con *dos* campos que rompen: unos 10⁸ a 10¹⁰ GeV. Este es el enlace con M_R que se buscaba.

**Paso 5. La segunda prueba, y el primer fallo.** Con ese enlace y ninguna masa elegida, M_R sale entre 6 y 7 × 10¹³ GeV y la distancia entre 3,4 y 3,8. Mejora, pero sigue fuera del margen. Además quedan *tres parejas (d, L) sin masa con ningún número de los escalares encendidos ni de campos que rompen*. Partículas con carga y sin masa ya se habrían visto. Ese vacío no describe nuestro mundo tal como está.

**Qué decide esto.** D17 sigue siendo la mejor cuerda sin supercompañeras que tenemos, pero sus fuerzas no se juntan solas. Falta quitar peso débil a las partículas de un solo escalar: si estuvieran a la escala de la cuerda, la segunda prueba daría 0,6 y pasaría.

## 2. El cálculo

**Las ternas de los cuatro (6)** (numérico). Con todos los escalares encendidos sí hay productos de tres. Con los 23 no: el menor producto tiene 5 o 6. El campo que rompe solo entra en parejas de signo contrario, y su aportación, M_R² × v ÷ M², es menor que la de los 23 solos para ε ≥ 0,06.

**La regla para cualquier orden** (simbólico y numérico). Una masa con k escalares pide que sumen cero las 22 cargas y que el momento en los tres planos sea múltiplo de 3 y se cubra con k − 1 unidades. Sin límite de k, es preguntar si un vector entero está en la red que generan los escalares. Lo decido con eliminación entera exacta. El orden mínimo sale de un programa lineal entero. Los dos métodos coinciden en los 23 escalares: ninguna partícula queda protegida.

**El tamaño de v** (heurístico). Uso el coeficiente de una cuerda supersimétrica, (g M_P)² ÷ 192π² por la traza de las cargas, porque el propio de D17 no está calculado. La traza tiene longitud 58,8 y no toca nuestras fuerzas. La suma mínima de v² es 168 o 216 unidades de (3,1 × 10¹⁶ GeV)², según el signo; cada v sale entre 9 × 10¹⁶ y 2 × 10¹⁷ GeV. El paso de v a ε depende de por qué escala se divida, y de ahí el margen de 0,06 a 0,5.

**El error de la unión, escrito antes.** 1 unidad en 1/α, por los umbrales de la cuerda no calculados y los coeficientes de orden uno. Dividir por 100 la masa de los (6) ligeros no basta para que se junten en ningún ε.

**La simetría** (numérico, exacto dentro de lo que pregunta).

- Fuera de nuestras fuerzas y de SU(8) quedan 10 cargas; 9 no llevan término a un lazo.
- Recorro todas las formas de emparejar los sobrantes. Quedan 165 espacios de cargas; en 52 hay cuatro o más (6) sin pareja: 28 con cuatro, 20 con cinco y 4 con siete.
- En los nueve vacíos guardados quedan sin masa 6 o 7 (6) y 3 o 6 de los (2, 1, 2). No es una elección por orden de lista: los escalares encendidos son *los neutros bajo una carga*.
- Cuatro de los nueve tienen el mismo reparto, 7 y 3. Doy los números del primero.
- Esta cuenta solo ve cargas continuas. Una simetría discreta de otro tipo no está descartada.

**El vacío protegido con el campo que rompe** (numérico). 29 escalares encendidos con D = 0; rango 8, con 8 raíces nuestras y 8 de Sp(8). De las 11 parejas de tipo d, 4 tienen masa sin el campo que rompe, 3 con uno y 1 con dos. Sobran 3 parejas d y 3 parejas L.

| ε | n | Pareja d ligera | M_R | Distancia |
|---|---|---|---|---|
| 0,06 | 1 | 1,1 × 10¹⁰ GeV | 1,3 × 10¹⁴ GeV | 5,7 |
| 0,17 | 1 | 9,3 × 10⁹ GeV | 6,9 × 10¹³ GeV | 3,8 |
| 0,17 | 3 | 2,1 × 10⁸ GeV | 6,2 × 10¹³ GeV | 3,4 |
| 0,5 | 3 | 1,9 × 10⁹ GeV | 3,7 × 10¹³ GeV | 1,8 |

n es el número de escalares grandes que acompañan a los dos campos que rompen; no lo he calculado, doy 1 y 3. Las tres parejas (d, L) son multipletes completos y mover su masa cambia la distancia en 0,2 como mucho.

**Protón** (numérico, solo reglas de selección). Los escalares (6) contienen tripletes que tocan a primer orden QQ y QL de las familias ligeras, tanto con los 23 como en el vacío protegido. En este último solo lo hace uno, el de la clase w. No hay regla que lo impida, así que esos escalares deben ser muy pesados: del orden de 10¹⁵ GeV si tocan a la primera familia con fuerza g, y menos si solo tocan a la tercera (heurístico).

**La masa a un lazo de un escalar sin girar: ¿se puede calcular?** Sí en principio; *no lo he hecho*, porque la prueba falló antes.

- El programa de energía de vacío de build-lr10 ya da los 18 × 18 sectores de cuerdas como D17, con sus fases. Eso sirve de base.
- El escalar tiene una carga izquierda P y un plano derecho. Su masa al cuadrado es la integral, sobre la forma del toro y sobre la posición z, de dos factores.
  1. El izquierdo es la suma de la red con peso exp(2πi z P·p), dividida por el cuadrado de la función theta impar en z.
  2. El derecho es la correlación de dos corrientes del plano: distinta si el sector gira ese plano o no.
- No basta derivar dos veces la energía con el programa actual. El escalar lleva carga, y encenderlo no es mover un parámetro de los que el programa ya tiene. Hay que añadir la suma con peso y la integral en z.
- Dos controles posibles: que una fuerza no rota salga con masa cero, y que el resultado se anule sin la división que quita las supercompañeras. El signo de D17 sigue *sin calcular*.

## 3. Elegido y reproducido

| Elegido | Reproducido |
|---|---|
| la cuerda D17 | qué masas aparecen y a qué orden |
| una carga entre 52 (o los 23 escalares) | siete (6) ligeros y uno atado a M_R² |
| el campo que rompe, y M_R con la hipercarga | solo nuestras fuerzas y Sp(8), un up pesado por Higgs |
| ninguna masa | – |

No reproducido: que las fuerzas se junten; masa para tres parejas (d, L).

## 4. Límites

- El tamaño de v usa un coeficiente prestado. Si el de D17 fuera otro, cambiaría ε, pero ningún ε entre 0,003 y 0,9 junta las fuerzas en el primer camino con las masas de un escalar a v.
- Todos los escalares grandes tienen el mismo ε. Con D = 0 los tamaños pueden diferir; no lo he recorrido.
- «Permitido» no es un tamaño: los coeficientes no están calculados.
- El vacío protegido puede recibir masa de otros escalares con esa carga, encendidos a baja energía. No los he incluido, y volverían a añadir una escala a mano.
- Los escalares visibles se suponen a la escala de la cuerda.
- No he comprobado si el potencial prefiere estos escalares encendidos.

## 5. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17662 | In D17 the 23 large scalars give mass to the four light sextets at orders 5, 5, 6, 6; the breaker is not needed | numerical |
| R17663 | Whether a mass term exists at any order is an integer lattice membership problem (22 charges, 3 right-moving momenta, parity) | symbolic |
| R17664 | The one-loop D term of D17 asks for values near 1e17 GeV (coefficient borrowed from supersymmetric strings) | heuristic |
| R17665 | With one step e = v / M for all scalars the forces of D17 miss by 4.5 to 5.7 for e from 0.06 to 0.5; no e closes them | numerical |
| R17666 | Correction to R17660: spares with one-scalar masses sit at v, not at the string scale; at e = 0.17 the fit needs the four sextets near 2 TeV | numerical |
| R17667 | 52 of the 165 maximal pairing spaces of charges of D17 forbid the mass of four or more sextets while every other spare can pair | numerical |
| R17668 | Protected vacuum of D17: seven sextets and three (2,1,2) without mass at any order; four of the seven sextets get one with two breaker fields | numerical |
| R17669 | With the breaker on, D = 0, the protected vacuum has our forces and Sp(8), rank 8, one heavy up per Higgs, and three (d, L) pairs massless at any order in the scalars that are on | numerical |
| R17670 | Tied test in the protected vacuum: M_R 6e13 to 7e13 GeV, forces miss by 3.4 to 3.8 at e = 0.17, against a margin of 1 written before | numerical |
| R17671 | Scalar triplets of the sextets couple to QQ and QL of light families at first order in D17 | numerical |

R17672 y R17683 a R17690 quedan libres.

## 6. Siguiente paso exacto

Lo que separa las fuerzas son las partículas de un solo escalar con fuerza débil: los (2; 8 + 8̄) y ocho (2, 1, 2). La pregunta concreta es si hay una cuerda del mismo bloque visible sin esa pareja (2; 8 + 8̄) y con pocos (2, 1, 2) *antes* de encender nada. Es una cuenta sobre los 25 contenidos ya guardados, mirando el total y no solo lo que queda ligero. Si ninguno la cumple, el camino SU(4) × SU(2) × SU(2) con esta división se cierra por las fuerzas. Aparte, y útil para todo el camino, la masa a un lazo del escalar sin girar.

**Mapa**

| Modelo | Estado |
|---|---|
| D17 con los 23 escalares | abierto: sus fuerzas no se juntan sin ajustar una masa |
| D17 con la carga que protege | abierto: enlace con M_R², pero tres parejas (d, L) sin masa |
| D16 | apartado |
| N759 y sus hermanos | en reserva |

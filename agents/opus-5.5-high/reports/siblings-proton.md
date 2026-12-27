# Hermanos de S5c: ¿basta con un protón estable, sin paridad de materia?

Tarea `siblings-proton`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`siblings-top.md`](siblings-top.md). Las búsquedas de vacíos se cortaron por cambio de prioridad. Lo cortado está en «Qué queda abierto».

## Resultado

**No hay ningún superviviente.** Ninguno de los 23 contenidos sin gemelos ha dado un vacío que cumpla las siete reglas. Para 17 la respuesta es un no. Los otros 6 quedan abiertos sin simetría, y con simetría fallan.

1. **El protón pide poco si m_S es alto.** Con m_S = 10¹⁰ GeV, el producto B × L ha de ser menor que **3·10⁻¹²**: 17 vevs de tamaño 0,2 en total. La tabla y la función sirven para cualquier modelo.
2. **En 14 contenidos la paridad no era el problema.** Queda siempre una U(1) de más sin romper mientras D = 0. Es una U(1) de E6, y las familias forman tres 27 completos.
3. **En los otros 9 hay simetrías Z2 y Z3 que apagan u d d en seis, y en tres no hay ninguna.** Todas las que lo apagan dejan sin masa alguna familia y permiten Q Q Q L y u u d e.
4. **Tres de esos 9 no tienen vacío, con protón estable o sin él:** (3,13), (3,14) y (12,3), con índice 0.
5. **En los 6 restantes el obstáculo encontrado son las ecuaciones F, no el protón.** Sin ellas hay vacíos con el protón protegido a orden 9 o más y sin ninguna simetría.

## Paso 1: cuánto pide el protón

B es u d d, con acoplo λ''. L es Q L d, L L e o L H_u, con acoplo λ'. El protón solo se desintegra si están los dos, y el ritmo va con (λ'λ''/m_S²)². «Orden» es el número de vevs de tamaño v que hacen falta, con acoplos de coeficiente 1.

| m_S (GeV) | λ'λ'' menor que | orden total, v = 0,1 / 0,2 / 0,3 | Q Q Q L (unidades 1/M) menor que | su orden |
|---|---|---|---|---|
| 10³ | 3·10⁻²⁶ | 26 / 37 / 49 | 5,7·10⁻⁹ | 9 / 12 / 16 |
| 10⁴ | 3·10⁻²⁴ | 24 / 34 / 45 | 5,7·10⁻⁸ | 8 / 11 / 14 |
| 10⁵ | 3·10⁻²² | 22 / 31 / 42 | 5,7·10⁻⁷ | 7 / 9 / 12 |
| 10⁶ | 3·10⁻²⁰ | 20 / 28 / 38 | 5,7·10⁻⁶ | 6 / 8 / 11 |
| 10⁷ | 3·10⁻¹⁸ | 18 / 26 / 34 | 5,7·10⁻⁵ | 5 / 7 / 9 |
| 10⁸ | 3·10⁻¹⁶ | 16 / 23 / 30 | 5,7·10⁻⁴ | 4 / 5 / 7 |
| 10⁹ | 3·10⁻¹⁴ | 14 / 20 / 26 | 5,7·10⁻³ | 3 / 4 / 5 |
| **10¹⁰** | **3·10⁻¹²** | **12 / 17 / 23** | **0,057** | **2 / 2 / 3** |
| 10¹¹ | 3·10⁻¹⁰ | 10 / 14 / 19 | 0,57 | 1 / 1 / 1 |
| 10¹² | 3·10⁻⁸ | 8 / 11 / 15 | 5,7 | 0 |

**Para otros modelos:** `bounds(m_s)` da las dos cotas y `orders(cota, v)` da el orden, en [`e6_siblings_proton.py`](../scripts/e6_siblings_proton.py). El modo `limits` imprime la tabla.

**Regla práctica con m_S = 10¹⁰ y v = 0,2:** hacen falta 17 vevs entre los dos términos. Por tanto, uno de los dos tiene orden 9 o más. Basta con quitar solo B o solo L hasta orden 16. Quitar uno hasta orden 8 es necesario, no suficiente.

* *Calculado (numerical):* la anchura de dos cuerpos con los límites p → e⁺π⁰ mayor que 2,4·10³⁴ años ([arXiv:2010.16098](https://arxiv.org/abs/2010.16098)) y p → νK⁺ mayor que 5,9·10³³ años ([arXiv:1408.1195](https://arxiv.org/abs/1408.1195)), y los elementos de matriz de la red ([arXiv:1705.01338](https://arxiv.org/abs/1705.01338)). Comparación: [hep-ph/0406039](https://arxiv.org/abs/hep-ph/0406039), ec. (6.110), da |λ'λ''| menor que 2 a 3·10⁻²⁷ para 100 GeV. Mi fórmula da 3·10⁻²⁸ ahí: es unas 10 veces más estricta, en parte por usar límites más recientes.
* *Supuesto (heuristic):* un factor 2,5 de evolución de escala, α = 1/30 en el lazo de Q Q Q L, M = 5·10¹⁷ GeV, coeficientes de orden 1, y mezclas de sabor de orden 1.

## Paso 2: simetrías de los 23 contenidos

**14 contenidos con una U(1) que no se rompe.** Son (2,7)#0, (2,8)#0, (2,8)#1, (3,11)#0, (3,13)#1, (3,13)#2, (3,14)#1, (3,14)#2, (12,0)#0, (12,1)#0, (12,1)#1, (12,2)#0, (12,3)#1 y (12,3)#2.

Hay una U(1) con traza cero bajo la cual todos los campos neutros cargados tienen el mismo signo. D = 0 obliga a apagarlos, y entonces nadie la rompe. En la base con Q = 0, las cargas son u 2, d −1, L 1, H −2, e −2 y N +1. Es el patrón de tres 27 de E6. Por la regla 2 (solo hipercarga) los 14 fallan, con paridad o sin ella. *Symbolic, con todos los campos neutros encendidos, incluidos los que tienen carga oculta.*

Matiz: la U(1) puede romperse al romperse la supersimetría, a la escala m_S. Lo miré aparte. Los N que la rompen son los mismos que dan masa a los exóticos D y H–L, y con los acoplos cúbicos permitidos salen los operadores que desintegran el protón. Pasa sin simetría y con todos los caracteres D-planos probados de orden 2, 3, 4, 8 y 9. *Symbolic, incompleto:* en algunos contenidos no recorrí los órdenes 4, 8 o 9, y en ninguno las mezclas de orden 6.

**9 contenidos que sí dejan solo hipercarga.** Forman tres clases con los mismos números. No he probado que sean el mismo modelo.

| clase | simetrías que protegen el protón | qué falla |
|---|---|---|
| (3,12)#0, (3,15)#0, (12,4)#1 | 6 de tipo Z2, no R | alguna familia sin masa |
| (3,12)#1, (3,15)#1, (12,4)#0 | 16 Z3 no R y 64 Z3 R | alguna familia sin masa |
| (3,13)#0, (3,14)#0, (12,3)#0 | ninguna | — |

* Todas las que pasan prohíben B (u d d) y permiten L. Ninguna prohíbe solo L.
* Todas permiten Q Q Q L y u u d e. Con m_S = 10¹⁰ eso no elimina: Q Q Q L necesita coeficiente menor que 0,057, o sea orden 2.
* Ninguna deja matrices de Yukawa de rango 3. Con la regla estricta, **ninguna pasa**. Con la floja (solo top, bottom y tau) pasan las de la tabla.
* Recorrí los órdenes 2, 4, 8, 3, 6 y 12, simetrías R incluidas. *Symbolic, exhaustivo en esos órdenes, en el toro genérico.* Orden 9 no: hay demasiados levantamientos.
* Toros ajustados: no los recorrí aparte. En los que miré, ajustar solo añade o cambia dobletes H y L, y los campos neutros son los mismos. Por eso las listas de simetrías D-planas valen también ahí. Las masas y los Yukawas de los dobletes nuevos quedan sin comprobar.

## Paso 3: vacíos sin pedir simetría

Pregunta al resolutor lógico: W = 0 hasta orden 12, D = 0, solo hipercarga, ecuaciones F con solución genérica, exóticos con masa a orden 5 o menos y top de una sola familia.

| contenidos | resultado |
|---|---|
| (3,13)#0, (3,14)#0, (12,3)#0, top a orden 0 o 1 | **imposible**, sin pedir nada al protón ni a los Higgs |
| (3,12)#0, sin las ecuaciones F | hay soluciones, también con u d d prohibido hasta orden 8, y con L prohibido hasta orden 8 |
| (3,12)#0 y #1, exigiendo que no haya ninguna ecuación F hasta orden 8 | imposible |
| (3,12)#0 y #1, con ecuaciones F que tengan solución | **abierto**: 250 a 900 s sin respuesta |

«Imposible» es exhaustivo dentro de esas condiciones (*symbolic*). En (3,13) vale para cualquier toro con un doblete ajustado. En (3,14) y (12,3) lo comprobé con el prototipo, no con el guion final.

**Grupo A, los 21 abiertos.** Aquí el top se admite a orden 2, como en `siblings-top`, se deja venir de cualquier toro y no se pregunta por el Higgs.

| contenidos | resultado |
|---|---|
| (3,6), (2,3), (3,1) | hay vacíos con W = 0 hasta orden 12 y todos los exóticos pesados; el Higgs ligero no se ha pedido |
| (3,10), (6,1) | abiertos tras unos 10 minutos cada uno |
| los otros 16 | sin empezar |

(2,3) y (3,1) son nuevos: se suman a los cuatro de `siblings-top`. Los tops son de orden 2, así que no cumplen la regla 5 de esta tarea.

## Paso 4

No se hizo. No hay superviviente.

## Qué queda abierto

1. (3,12)#0 y #1, y con ellos (3,15)#0, (3,15)#1, (12,4)#0 y (12,4)#1: ¿hay un conjunto con las ecuaciones F resueltas?
2. Grupo A: 18 contenidos sin decidir, y el Higgs ligero en toros ajustados para (3,6), (2,3), (3,1), (7,3), (7,5) y (10,7).
3. Simetrías de orden 9 en los 9 contenidos, y las mezclas de orden 6 en los 14.

## Límites

* Coeficientes genéricos: los órdenes son cotas inferiores. Un acoplo permitido puede valer cero.
* W = 0 está comprobado hasta orden 12, no a todo orden.
* «Ecuaciones F con solución» es la condición de Bernstein para coeficientes genéricos, con términos hasta orden 6.
* Durante el trabajo corregí un error: una cláusula de las ecuaciones F podía dar «imposible» en falso. Los «imposible» de arriba se rehicieron o no la usan.
* Las cuentas de simetrías salen del prototipo. El modo `symmetries` del guion final es una versión limpia del mismo cálculo; en (3,12)#0 da exactamente las mismas cuentas, y en los otros 8 no se repitió por falta de tiempo. `limits`, `forced`, (3,13)#0 y (3,6) sí están repetidos con los guiones finales.
* Las mezclas de orden 6 y 12 de los 9 contenidos se hicieron solo con los caracteres que ya permitían las masas.

## Recomendación

**Cerrar los 23 contenidos sin gemelos como vía hacia el Modelo Estándar**, sin afirmar que los seis abiertos sean imposibles, y pasar a los modelos nuevos. Relajar la paridad no los rescata: 14 fallan por la U(1) y 3 no tienen vacío. En los otros 6 lo que falta son las ecuaciones F.

Para los modelos nuevos, tres pruebas baratas en este orden:

1. **¿Queda una U(1) de más?** Buscar una dirección en la que todos los campos neutros tengan el mismo signo (`Flat.certificate`, un segundo). Si existe, parar.
2. **¿Apagan las simetrías u d d y dejan los Yukawas con rango 3?** `Characters` y `matter`, unos minutos.
3. **Si no hay simetría, contar vevs:** pedir 17 en total con m_S = 10¹⁰ y v = 0,2.

**Siguiente paso exacto si se retoma:** `e6_siblings_proton_search.py` con `{"route":"B"}` en (3,12)#0, solo con los campos neutros del núcleo de una de sus 6 simetrías Z2 (28 campos, opción `on` de `Search`). Es pequeño y debería terminar. Regla de parada: si las 6 dan «infeasible», el caso con simetría queda cerrado también sin pedir rango 3.

## Títulos propuestos para el registro

Todos valen para los hermanos supersimétricos de S5c.

* R6217 (numerical): Proton lifetime needs lambda' lambda'' < 3e-12 at m_S = 1e10 GeV, seventeen vevs of size 0.2 in total
* R6218 (symbolic): Fourteen of the 23 sibling contents without SU(5) twins keep one extra E6 U(1) in every D-flat vacuum
* R6219 (symbolic): In the nine other contents no symmetry of order 2, 3, 4, 6, 8 or 12 protects the proton and allows rank-three Yukawas at the generic torus
* R6220 (symbolic): Contents (3,13), (3,14) and (12,3) with index 0 have no vacuum with W = 0 to order 12, heavy exotics, solvable F equations and a one-family top at order 0 or 1
* R6221 (symbolic): Contents (2,3) and (3,1) have D-flat sets with W = 0 to order 12, every exotic heavy and a one-family top at order 2

## Guiones y datos

* [`e6_siblings_proton.py`](../scripts/e6_siblings_proton.py): modos `limits`, `forced` y `symmetries`.
* [`e6_siblings_proton_search.py`](../scripts/e6_siblings_proton_search.py): la búsqueda de vacíos.
* [`e6_siblings_proton.json`](../data/e6_siblings_proton.json): cuentas de las simetrías y conjuntos de vevs.

## Reglas fijadas antes de calcular (24 de diciembre, primer commit)

«Orden n» es un término con n vevs. A es el conjunto de campos neutros con vev. «B» es u d d; «L» es Q L d, L L e y L H_u. w es la clase de W bajo una simetría; si w no es cero, la simetría es R.

**Paso 1, el protón.** Límites: Super-Kamiokande, p → e⁺π⁰ 2,4·10³⁴ años y p → νK⁺ 5,9·10³³ años. Elementos de matriz de la red. El producto B × L ha de quedar por debajo de c·m_S². Con acoplos v^n de coeficiente 1, eso pide un orden total N(m_S, v). **Umbral que uso: m_S = 10¹⁰ GeV y v = 0,2.** Los valores de v = 0,1 y 0,3 se anotan. Un modelo que solo pase con v = 0,1 queda como «dudoso».

**Paso 2, simetrías.** Para cada uno de los 23 contenidos y cada toro (genérico y con un doblete ajustado):

1. todos los caracteres de orden 2, 3, 4, 6, 8, 9, 12, 18, 24, 36…, R incluidos, módulo hipercarga, cuyo núcleo entre los neutros es D-plano y deja solo Y. La lista sale entera de los de orden 2 y 3 por levantamientos sucesivos;
2. un carácter, o un grupo de ellos, **pasa** si a la vez
   * permite masa para todos los pares exóticos y todos los H–L menos uno. Versión floja, que se cuenta aparte: masas permitidas solo en el potencial de Kähler (suma de cargas 0 en vez de w), que dan m_S;
   * permite el top y una matriz completa de rango 3 para up, down y leptones. Versión floja: solo top, bottom y tau;
   * prohíbe B entre los campos ligeros, **o** prohíbe L entre los campos ligeros.
   Q Q Q L y u u d e se anotan; no eliminan si m_S ≥ 10⁹ GeV y salen a orden suficiente según el paso 1.

**Paso 3, vacíos.** Con o sin simetría. A **pasa** si

1. W no tiene ningún monomio en A, a todo orden. Versión débil, aparte: ninguno hasta orden 12;
2. D = 0 con todo A encendido, y solo queda Y;
3. las ecuaciones F tienen solución genérica;
4. todos los exóticos pesan a orden 5 o menos, y queda ligero exactamente un par de Higgs;
5. el top de una sola familia sale a orden 0 o 1;
6. el bottom con el mismo Q y el tau salen más tarde que el top y a orden 4 o menos;
7. el producto B × L entre los campos ligeros es cero a todo orden, o su orden total llega a N del paso 1.

Un campo «ligero» es una combinación del núcleo de la matriz de masas. Se mezclan todos los que la matriz genérica mezcle.

**Un «no»** solo vale si la búsqueda recorre todos los casos. Las condiciones 2, 4 (pares pesados) y 5 mejoran al añadir vevs; 1 y 7 empeoran. Lo que se corte por tiempo se llama «abierto».

**Los 21 contenidos abiertos del grupo A.** Mismo criterio que en `siblings-top` (su paso 1), con un máximo de unos 15 minutos por contenido. En (3,6), (7,3), (7,5) y (10,7), además, toros ajustados. Si no sale un conjunto con (0, 0) pares de sobra, se cierran.

**Paso 4.** Solo si algo pasa 1 a 7: espectro por dos métodos, vectores neutros ocultos y fuerzas a un lazo. Pasa si las tres fuerzas encajan con menos de 2 unidades de fallo en cada 1/α para algún m_S entre 10⁴ y 10¹² GeV, y ese m_S da un protón estable.

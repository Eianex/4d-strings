# El mejor punto límite de 1968DD53FF16 conserva una dirección libre, y S varía a lo largo de ella: la relación sigue sin dar un α₃

> **Nota (integración 44, 28 de diciembre de 2026).** Registrado como R9500 a R9510; R9331 queda sustituido por R9501. Repetidas la reconstrucción independiente y la prueba dirigida: pasan. La cuenta de M5 no cambia (7); cambian las de 1968DD53FF16 (2 a 6) y 895B777C7EE3 (5 a 8). R9501 entra como *numerical*: solo el primer contenido está rehecho con un segundo programa y resuelto; los otros dos son cuentas. De las 15 soluciones del punto de 42 campos, tres están afinadas a 70 dígitos. **En el mapa,** 1968DD53FF16 sigue abierto y los otros dos pasan a reserva para esta relación.

Tarea `relations-10`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9500 a R9510, solo propuestas, sin revisar. Continúa [relations-9.md](relations-9.md) y corrige su R9331.

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| Cargas de 1968DD53FF16 y el conjunto de 42 campos de relations-9 | Las ecuaciones F no son independientes: la simetría oculta impone **4 identidades** entre ellas. Quedan **6** direcciones libres, no 2 | Una de las cuatro identidades con un término que falte. Comprobadas con cargas por un programa independiente y con el rango numérico |
| Lo mismo, cúbicos y cuárticos calculados, el resto sorteado | El punto **sobrevive**: F = D = 0 con V < 1e-50, y los seis cuárticos nulos no abren ni cierran direcciones | Una ecuación F que quede con un solo término. Buscada: al cortar W en grado 8 ocurre (F de 64.1); en grado 9 ya no |
| Lo mismo | **S no es constante** en las direcciones libres: en los paseos va de 7,5 a 26,4 | S igual en dos puntos lejanos de la familia. Buscado con cargas y con paseos: no ocurre |
| Un conjunto nuevo de 36 campos, elegido con la cuenta corregida | **Una sola dirección libre**, y en esa cámara no puede haber menos: la cota inferior también es 1. S crece entre 3,0 y 3,6 a lo largo del tramo recorrido | Un término que dé masa al campo 48.1 en ese punto. Excluido por cargas |
| 9 conjuntos con 0 direcciones libres según la cuenta | Ninguno tiene solución: uno es incompatible y en los otros ocho varios vevs se van juntos a cero | Un cero con todos los campos encendidos. **Buscado** con 8 arranques por conjunto, sin certificado |
| Los signos de las cargas y D = 0 | No hay obstrucción general solo por contar ecuaciones y campos | – (hay cámaras con cota negativa y todas las masas permitidas) |

# Resultado

**No hay predicción de α₃ ni se da ningún número.** Tampoco se ha predeclarado un intervalo: el encargo lo pedía solo si J quedaba fijo, y no queda fijo.

* **La dirección libre sí perjudica.** S, la parte de J que necesitan las fuerzas, cambia a lo largo de ella.
* **relations-9 contó mal las direcciones libres.** Faltaban las identidades entre ecuaciones F. Los mejores puntos de entonces conservan 6 direcciones (1968DD53FF16), 8 (895B777C7EE3) y 7 (M5 = E62FC0CF2572), no 2, 5 y 7.
* **Con la cuenta corregida hay un punto mejor**, con una sola dirección libre, y se ha resuelto numéricamente.
* **Hay un segundo problema, independiente del primero.** Aunque el punto estuviera aislado, S depende de coeficientes de grado 5 a 9 que nadie ha calculado. Multiplicarlos por e mueve S entre 3 y 17 unidades.

## 1. Los símbolos

* v: valor de un campo encendido (vev). Los campos se nombran con el número de componente, por ejemplo 48.1.
* W: el superpotencial. F y D son las dos familias de ecuaciones del vacío.
* Punto límite: vacío en el que ningún producto neutro de campos está encendido. Allí cada F es un polinomio finito.
* J: producto neutro de masas pesadas y determinantes de Yukawa que aparece en la relación exacta entre masas y fuerzas.
* S: la parte de J que viene de las parejas pesadas, S = Σ w ln m. Los pesos w son −1 para Q y d, +1 para L y e, y 0 para u. Las fuerzas solo necesitan S, porque los Yukawas de las partículas ligeras se miden.
* Según relations-8, una unidad de S mueve α₃ unas 0,0019.

## 2. Revisión de relations-9

**El argumento del límite es correcto.** Lo he rehecho sin encontrar fallos: los vevs quedan acotados, el punto límite no tiene productos neutros, y J es neutro, así que no arrastra la escala de los vevs.

**El punto está bien construido.** Lo he reconstruido solo a partir de las cargas, con otro programa que no importa nada de relations-3 a relations-9 (`relations10_review.py`):

* No hay ningún producto neutro, y D = 0 se cumple exactamente, en fracciones. Las 14 cargas quedan rotas.
* Contando clase y carga a la vez, reciben masa 1 pareja Q, 1 u, 7 d, 5 L y 2 e. Es el máximo que permite la clase.

**La cuenta de direcciones libres está mal.** Cada generador oculto que tiene la misma clase que W obliga a que una suma de ecuaciones F por campos sea cero. Por ejemplo:

    0 = F(92.0)·92.1 + F(99.2)·99.3

Hay cuatro identidades así, luego cuatro de las 28 ecuaciones F sobran. Quedan 4 direcciones dentro del conjunto y 2 de campos apagados que nada sujeta (35.1 y 48.1). En total son 6 complejas.

## 3. Coeficientes de 1968DD53FF16

* Se han calculado los 271 cúbicos y los 560 cuárticos que permite la simetría. Seis cuárticos son exactamente cero.
* El punto sobrevive. Resolver F = D = 0 da 12 direcciones reales, que son las 6 complejas de la cuenta. Los tres puntos afinados tienen V < 1e-115.
* Las direcciones que hay son las de la cuenta por cargas: los ceros exactos no cambian su número.

**S a lo largo de las direcciones libres**

* *Con cargas.* El campo 48.1 da masa directa a una pareja d y a una L, que sin él necesitan productos de varios vevs. El campo 35.1 entra en casi todas las masas.
* *Con números.* En 15 soluciones con 3 sorteos, S va de 15,2 a 24,5. Moviéndose con W fijo, va de 8,6 a 26,4 en el primer sorteo, de 9,7 a 22,1 en el segundo y de 7,5 a 24,0 en el tercero. En α₃ eso equivale a unas 0,03, mucho más que la precisión de la medida.

**J completo no es finito en ese punto.** La matriz de Yukawa de los quarks d tiene como mucho rango 2 contando cargas, así que su determinante es cero. No afecta a la relación con las fuerzas, que solo usa S, pero en el punto exacto al menos un quark d queda sin masa.

## 4. Un punto con una sola dirección libre

He repetido la búsqueda de conjuntos dentro de los mismos tres contenidos, con las identidades incluidas.

| Contenido | Menos direcciones libres con todas las masas, por cuenta | Resuelto con números |
|---|---|---|
| 1968DD53FF16 | 0 en 9 conjuntos; 1 en otros 36 de la lista guardada | Los de 0 no tienen solución. Al menos uno de los de 1 sí la tiene |
| 895B777C7EE3 | 6 (5 en una búsqueda anterior con una prueba menos estricta) | No |
| M5 | 7 | No |

**El conjunto resuelto** tiene 36 campos encendidos. Dentro del conjunto la solución está aislada. Fuera solo queda libre el campo 48.1; los demás campos apagados son gauge o tienen masa.

* Hay 7 soluciones distintas con V < 1e-50, contando los 3 sorteos. Una octava se queda en V ≈ 1e-44 y no se usa.
* Con 48.1 casi apagado, S vale entre 21,0 y 28,1 según el sorteo y la solución.
* Al encender 48.1 hasta 0,06, S sube entre 3,0 y 3,6. La variación empieza siendo cuadrática en |48.1|. El recorrido se detuvo por número de pasos, no por llegar al final de la familia.
* La pareja Q pesa solo entre 2e-6 y 9e-6, y el vev menor está entre 2e-9 y 6e-8. Es un punto muy jerárquico.

**Por qué fallan los conjuntos con 0 direcciones.** La cuenta supone coeficientes independientes, y no lo son del todo. En ocho de los nueve conjuntos, unos ocho vevs bajan juntos hacia cero mientras el error disminuye: la solución está en el borde, con esos campos apagados (seguido con miles de pasos en tres de ellos; en los demás el error tampoco llega a cero). En el noveno el error no baja de 0,6, porque varias ecuaciones F son lineales en las mismas tres cantidades.

## 5. ¿Hay una razón estructural?

Para cada elección de signos de carga (cámara y) hay una cota inferior del número de direcciones libres:

    I(y) = campos neutros con carga positiva − generadores rotos − ecuaciones F activas + identidades

* **En una cámara con I(y) > 0 no puede haber puntos aislados.** Es el caso del conjunto de 36 campos, con I = 1. Los mejores conjuntos de relations-9 tienen I ≥ 4.
* **La cota no basta para cerrar la vía.** Hay cámaras con I(y) negativo y todas las masas permitidas en 1968DD53FF16 (hasta −15) y en 895B777C7EE3 (hasta −10). Estos dos números salen de un cálculo auxiliar cuyos conjuntos no se han guardado; las cámaras con I = 0 de 1968DD53FF16 sí están en los datos.
* **La tensión que se observa** es que al bajar I(y) se pierden masas o soluciones de F. Es un hecho de esta búsqueda, no un teorema (`heuristic`).

La vía no queda cerrada: no hay ni un punto aislado resuelto ni una demostración de que no exista.

## 6. Aunque estuviera aislado, faltan coeficientes

En el conjunto de 42 campos, multiplicar por e todos los coeficientes sorteados mueve S entre 3,3 y 15,5 unidades, sumando en cuadratura. En el de 36 campos, entre 8 y 17. Los grados 7 a 9 pesan tanto como el 5 y el 6: los términos de F no disminuyen con el grado. Que la serie sea finita no la hace corta. Hoy no se podría dar un α₃ aunque el punto estuviera aislado.

## 7. Límites

* Búsqueda por recocido, con una sola elección de cargas por contenido y productos de hasta 8 vevs. No encontrar algo no prueba que no exista.
* Los coeficientes de grado 5 o más son sorteados; respetan la simetría oculta y los ceros exactos hasta grado 8. W se corta en grado 9.
* De los conjuntos con pocas direcciones libres se han intentado resolver 24: los 9 con 0 y 15 con 1. En 895B777C7EE3 y M5 no se ha resuelto ninguno.
* En los conjuntos que fallan solo se impusieron F y las 14 D abelianas. En los puntos con V < 1e-50 se impusieron también las D de los generadores ocultos.
* No se han estabilizado los módulos ni se ha calculado nada de protones.
* Cuenta de elecciones: contenido, carácter y conjunto de campos son elegidos; el resto de coeficientes, sorteados. Observables reproducidos: ninguno.
* Un solo autor, sin revisión externa.

## 8. IDs propuestos (no registrados)

| ID | Título | Estado |
|---|---|---|
| R9500 | Hidden roots of the class of W give identities between the F equations | symbolic |
| R9501 | The 42-field points of 1968DD53FF16 keep 6 free directions, not 2 (corrects R9331) | symbolic, numerical |
| R9502 | All 831 cubics and quartics of 1968DD53FF16; six quartics vanish | numerical |
| R9503 | The 42-field point survives with calculated cubics and quartics | numerical (degree 5 and up drawn) |
| R9504 | S is not constant along its free directions | numerical |
| R9505 | The down Yukawa determinant vanishes at that point; the forces need only S | symbolic |
| R9506 | Lower bound I(y) for the free directions in a charge chamber | symbolic |
| R9507 | The bound alone does not exclude isolated points in 1968DD53FF16 and 895B777C7EE3 | numerical |
| R9508 | A 36-field point of 1968DD53FF16 with exactly one free direction, and S varies along it | numerical |
| R9509 | Nine sets isolated by count have no zero found | numerical |
| R9510 | Uncalculated coefficients move S by 3 to 17 units | numerical |

R9331 debe pasar a corregido por R9501.

## 9. Comprobaciones

* `relations10_review.py`: reconstrucción independiente, segundos.
* `relations10_test.py`: prueba dirigida, segundos; pasa. No usa archivos temporales.
* `relations10_point.py`, `relations10_family.py`, `relations10_runaway.py`, `relations10_chamber.py`: cálculos de las secciones 3 a 5. Necesitan archivos temporales de esta máquina, indicados en cada uno.
* ruff limpio. No se ha ejecutado pytest completo ni Lean.
* Una corrección durante el trabajo: el afinado en 70 dígitos se atascaba en V ≈ 1e-38 porque mezclaba dos normalizaciones de las D ocultas. Corregido, llega a V < 1e-115 en los puntos usados.

## 10. Siguiente paso exacto

Buscar solo en cámaras con I(y) ≤ 0, e imponer en la cuenta los coeficientes compartidos por la simetría oculta: son los que hacen fallar a los nueve conjuntos. Si aparece un punto aislado, faltarán aún los coeficientes de grado 5 a 9 que dominan S. Si ese cálculo no es viable, conviene dejar esta vía en reserva y buscar relaciones que no dependan de S.

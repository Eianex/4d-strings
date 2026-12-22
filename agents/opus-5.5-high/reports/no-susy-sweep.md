# Los vecinos del modelo 610: equivalencias, hipercargas y parejas que pueden ganar masa

Tarea `no-susy-sweep`, 22 de diciembre de 2026. El coordinador redujo el alcance a mitad del trabajo: el censo de las órbitas 0, 2, 3, 4 y 6 no se ha terminado.

Dos afirmaciones que no hay que mezclar. **Lo que se calcula:** tres familias netas y ningún taquión a nivel árbol en un punto concreto del espacio de módulos. **Lo que no está demostrado:** tres familias ligeras en un vacío cuánticamente estable. "Neto" es el número de estados menos el de sus conjugados.

## 1. Resultado

1. **Los 40 representantes sin taquiones de la órbita 5 dan 9 espectros sin masa distintos.** El del 610 aparece 12 veces.
2. **Solo dos de los 9 tienen a la vez tres familias netas, k_Y/k_2 = 5/3 y ninguna carga eléctrica fraccionaria sin masa: 610 y 629.** El 629 no es una copia del 610.
3. **El 629 no tiene el grupo del Modelo Estándar de forma directa.** Su SU(2) débil está dentro de un SU(3) sin romper, y hay cuatro vectores sin masa con |6Y| = 3. En el 610 todos los vectores tienen Y = 0 y el SU(2) débil es un factor propio.
4. **El exótico (3,2) con |6Y| = 5 está en los dos:** una pareja en el 610 y tres en el 629. Las cargas gauge permiten darle masa solo con escalares neutros bajo las 14 cargas, no con un escalar cargado.
5. **Ninguno de los 9 modelos tiene direcciones seguras a primer orden entre los 16 módulos del toro.** Cualquier movimiento pequeño convierte en taquión algún escalar que en el punto no tiene masa (sección 3b). Esto corrige lo dicho para el 42 en la rama `yukawa-610`.
6. **Las demás parejas de 610 y 629 no están obstruidas por las cargas gauge.** Es una condición necesaria, no una masa calculada.

*Estado: numerical (los puntos 4 y 6, solo como recuento de cargas).*

## 2. Los 9 modelos de la órbita 5 (ε = +1)

N_b − N_f incluye los 4 estados de gravedad, dilatón y axión. "Lecturas" son las parejas (factor de color, factor débil) con tres dobletes de quarks netos, sin sextete neto y con hipercarga completa.

| modelo | copias entre los 40 | grupo gauge | fermiones de Weyl | N_b − N_f | lecturas con Y | k_Y = 10/3 sin fracciones | direcciones seguras a primer orden (solo sector h → con θ²h) |
|---|---|---|---:|---:|---|---|---|
| **610** | 599, 611, 622, 635, 656, 668, 678, 2988, 3039, 3076, 3092 y 610 | SU(3)₂ SU(3)₁ SU(2)₂³ U(1)⁷ | 400 | 352 | (2,1), (2,3) | sí, en (2,1) | 0 → **0** |
| **629** | 600, 629 | SU(3)₂³ SU(3)₁ SU(2)₂ U(1)⁵ | 392 | 508 | (1,2), (1,3), (2,1), (2,3) | sí, en (1,2) y (2,1) | 0 → **0** |
| 3099 | 623, 3011, 3099 | SU(3)₂² SU(3)₁ SU(2)₂² U(1)⁶ | 418 | 264 | (0,2), (0,3), (1,2), (1,3) | no | 2 → **0** |
| 607 | 607, 614, 624, 632, 646, 3149 | SU(3)₂ SU(3)₁ SU(2)₂³ U(1)⁷ | 394 | 376 | (0,3) | no | 0 → **0** |
| 42 | 10, 15, 42, 44 | SU(3)₂³ SU(3)₁ SU(2)₂ U(1)⁵ | 416 | 424 | (1,0), (1,2), (1,3) | no | 4 → **0** |
| 9 | 9, 13, 21, 53 | SU(3)₂² SU(3)₁ SU(2)₂² U(1)⁶ | 416 | 332 | ninguna | – | 4 → **0** |
| 14 | 2, 4, 14, 16, 23, 31 | SU(3)₂ SU(3)₁ SU(2)₂³ U(1)⁷ | 392 | 380 | ninguna | – | 4 → **0** |
| 28 | 28 | SU(3)₂³ SU(3)₁ SU(2)₂ U(1)⁵ | 398 | 496 | ninguna | – | 4 → **0** |
| 665 | 603, 665 | SU(3)₁ SU(2)₂⁴ U(1)⁸ | 416 | 204 | ninguna | – | 2 → **0** |

* 3099, 607 y 42 sí tienen soluciones con k_Y = 10/3, siempre con estados de carga fraccionaria. El mínimo de fermiones de ese tipo, entre todas las soluciones, es 140, 192 y 152 (lecturas (1,0) y (1,2) del 42).
* La lectura (1,3) del 42 tiene soluciones sin cargas fraccionarias, pero con k_Y = 58/3.
* La búsqueda de Y es completa salvo dos avisos: cubre un SU(2) débil por factor (no los diagonales), y en las familias con direcciones libres se ha mirado el punto de menor k_Y.
* La hipercarga 6Y = (0,0,0,0,−3,−4,1,−2,5,−1,−6,0,0,0) está comprobada en el 610. **En las mismas coordenadas solo vale también para el 622**, entre los 26 representantes con espectro propio calculado (los otros 14 se han tratado por su equivalente de Weyl). En el 624 da una sola familia neta. Las demás copias del 610 llevan la misma hipercarga, pero transformada por el mapa de la sección 4. En el 629 y el 3099 no sirve tal cual; tienen las suyas.

## 3. Qué parejas pueden ganar masa

Condición usada: existe un escalar sin masa S, neutro bajo SU(3) × SU(2) × U(1)_Y, tal que las 14 cargas de ψ ψ′ S suman cero. Cada casilla da el mayor número de parejas que se pueden emparejar a la vez.

| pareja (6Y) | 610: número + conjugados | con algún S | con S cargado | 629: número + conjugados | con algún S | con S cargado |
|---|---|---:|---:|---|---:|---:|
| Q (1) | 5 + 2 | 2 | 2 | 4 + 1 | 1 | 1 |
| uᶜ (−4) | 5 + 2 | 2 | 2 | 7 + 4 | 4 | 4 |
| dᶜ (2) | 17 + 14 | 14 | 14 | 15 + 12 | 12 | 12 |
| L (−3) | 23 + 20 | 20 | 20 | 16 + 13 | 13 | 13 |
| eᶜ (6) | 5 + 2 | 2 | 2 | 7 + 4 | 4 | 4 |
| **(3,2) (±5)** | **1 + 1** | **1** | **0** | **3 + 3** | **3** | **0** |

* **El (3,2)₅.** Cada pareja tiene las 14 cargas exactamente opuestas, así que S tiene que ser neutro. Hay 32 escalares reales así: 16 en el sector sin torcer y 16 en θ³. En el 610 los dos miembros están en θ³h, y en el 629 hay una pareja en θ³h y dos en h. Contando solo el orden de θ y h, S tendría que venir del sector sin torcer. La regla completa del grupo puntual corresponde al agente de masas; su informe (`yukawa-610`) dice que en el 610 esta pareja no recibe masa con uno ni con dos valores esperados. Las dos cosas son compatibles, porque la condición de aquí es más débil.
* **Octete (8,1)₀ y triplete (1,3)₀.** Hay uno de cada en los dos modelos, con las cargas restantes nulas. Una masa de Majorana también necesita un S neutro.
* **Que falte la condición no es lo mismo que tener la masa.** No se ha calculado ningún acoplamiento, ni si S puede tomar un valor sin crear un potencial, ni el efecto de los lazos.
* **3099 y 607** no tienen (3,2)₅ en las lecturas miradas. En el 3099, la solución mirada de (0,2) deja sin acoplar al menos 6 de las 31 parejas de singletes con 6Y = ±3. Para el 42 en (1,0) son 8 de 39. Es una sola solución por lectura, no todas.

Ningún modelo se descarta por tener más partículas; son preguntas abiertas.

## 3b. Módulos del toro: direcciones seguras a primer orden

La idea y el primer cálculo son de la rama `opus-5.5-high/yukawa-610`: un movimiento ε de los 16 módulos cambia la masa² de un escalar en proporción a t·ε, con t = p_L ⊗ p_R. Los vectores t suman cero, así que solo es segura una ε con t·ε = 0 para todos ellos. La dimensión segura es 16 menos el rango.

Aquí se añade el sector θ²h, que tiene escalares sin masa en el mismo borde (p_L² = 2, p_R² = 1/3).

* **Solo con el sector h** quedan 0 direcciones seguras en 610, 629 y 607, 2 en 3099 y 665, y 4 en 42, 9, 14 y 28.
* **Con los dos sectores quedan 0 en los 40 representantes.** Las 4 direcciones del 42 que da `yukawa-610` no son seguras: el sector θ²h las cierra.
* **Control:** en 610, 629, 42, 3099 y 9, todas las cargas usadas aparecen entre los escalares sin masa del motor exacto, en ambos sectores.

*Estado: numerical, a primer orden y a nivel árbol.* No dice nada de los otros escalares ni de regiones a distancia finita. La demostración y el potencial son de la rama `tree-stability`.

## 4. Equivalencias

**`classes` es un muestreo, no una equivalencia.** Agrupa desplazamientos por paridades y separa modelos iguales. Se proponen dos herramientas:

1. **Grupo de Weyl** del grupo gauge del modelo supersimétrico. Conjugar h por una transformación gauge da el mismo modelo, así que dos δ en la misma órbita de Weyl son equivalentes, salvo el signo ε. Los 40 representantes caen en 24 órbitas.
2. **Mapa explícito.** Una matriz X de 14 × 14 lleva todas las cargas sin masa de un modelo a las del otro, con las mismas multiplicidades de fermiones, escalares y vectores, salvo un cambio global de quiralidad. Las 24 órbitas quedan en 9 clases con 17 mapas. Cada X es entera con determinante ±1, conserva la matriz de Gram, conserva h_θ y lleva δ a δ′. Las 9 clases tienen invariantes distintos.

Los mapas no prueban del todo que las teorías sean iguales con masas incluidas: falta extender X a la red de Narain completa. *Estado: numerical para el espectro sin masa; conjecture para la teoría completa.*

**¿Faltaban representantes? Sí.** `admissible` solo prueba d en {0,1}¹⁴. Pero d y d + 2m no son equivalentes cuando m·h_θ no es múltiplo de 1/2, y con la m adecuada son admisibles 10239 clases, no unas 3400. Con color y débil sin romper y sin candidatos a taquión:

| órbita | órbitas de Weyl con SU(3) × SU(2) | sin candidatos a taquión | de ellas, fuera de `admissible` | sin decidir |
|---:|---:|---:|---:|---:|
| 0 | 1119 | no calculado | no calculado | no calculado |
| 2 | 123 | 24 | 9 | 51 |
| 3 | 251 | 38 | 8 | 80 |
| 4 | 447 | 13 | 1 | 96 |
| 5 | 243 | 31 | 7 | 75 |
| 6 | 123 | 24 | 3 | 51 |

"Sin decidir": los únicos candidatos no tienen momento derecho y θ podría eliminarlos; haría falta el cálculo exacto. **No se han calculado los espectros de las 7 órbitas nuevas de la órbita 5 ni las lecturas de las órbitas 0, 2, 3, 4 y 6.** Podrían contener otros modelos buenos.

En las 130 órbitas sin candidatos de la tabla, δ está en el dual de I y δ² es par. Es una observación, no una regla probada (en la órbita 0 no se cumple: véase ε).

## 5. Por qué fallaban algunas listas de fermiones, y ε = −1

* **El fallo.** El atajo de los sectores θᵏ usaba la carga sin la parte k·h_θ. Se equivoca justo cuando 2δ·h_θ es impar: coincide en las 222 listas guardadas. Con la carga completa, el resultado es igual al del motor exacto en los 43 modelos de `full.pkl`.
* **Lo recalculado.** Los 40 representantes de la órbita 5 quedan cubiertos para ε = +1, cada uno por cálculo directo o por su equivalente de Weyl. Quedan sin recalcular 13 entradas con ε = +1: cinco de la órbita 2 (120, 341, 358, 482, 494) y ocho de la órbita 6 (2, 3, 65, 74, 610, 651, 665, 2983).
* **ε = −1 es la imagen especular** en los 56 casos en que las dos listas eran correctas. Con el motor exacto se ha comprobado en 610 y 665, bosones incluidos. No vale siempre: en la órbita 0 los modelos 131, 1782, 1787 y 2528 tienen 274 y 250 fermiones según ε. En los datos hay una regla sin excepciones: en los 25 casos de la órbita 0 con δ en el dual de I también es la imagen especular, y esos cuatro son los únicos con δ fuera del dual. Demostrarla queda abierto.

## 6. El modelo bueno más simple

**El 610.** Tiene el grupo del Modelo Estándar como factores propios, el sector oculto no abeliano más pequeño de los dos (SU(3)₁ × SU(2)₂², frente a SU(3)₂ × SU(3)₁ × SU(2)₂ más el SU(3) que contiene al débil) y la diferencia N_b − N_f más cercana a cero de los dos (352 frente a 508). El 629 gana solo en el total de parejas: 37 frente a 41. El 3099 tiene N_b − N_f = 264, pero con cargas fraccionarias.

## 7. Límites

* Todo es a nivel árbol y en el punto racional, que es el borde de una región con taquiones en los 9 modelos.
* La comparación cubre los 40 representantes antiguos de la órbita 5, no la órbita entera.
* Las condiciones de masa usan solo las cargas gauge.

## 8. Para el registro

Títulos propuestos: *"The forty tachyon-free representatives of transposition orbit 5 without supersymmetry have nine massless spectra; only 610 and 629 combine three net families, k_Y/k_2 = 5/3 and no fractional massless charges, and their exotic (3,2) pairs with |6Y| = 5 can only couple to gauge-neutral scalars"*. Estado: `numerical`.

*"At the rational point of all forty representatives every first-order move of the 16 torus moduli makes a massless scalar of the sectors h or theta^2 h tachyonic"*. Estado: `numerical`.

Script: `agents/opus-5.5-high/scripts/e6_no_susy_sweep.py`. Datos: `agents/opus-5.5-high/data/e6_no_susy_sweep.json`. Sin argumentos comprueba los 17 mapas y repite las lecturas y las condiciones de masa.

## 9. Siguiente paso exacto

Decidir si hay un punto cercano sin taquiones (rama `tree-stability`), incluyendo los escalares de θ²h y no solo los de h. Sin eso, las masas de las parejas no tienen un vacío donde calcularse. Después, los espectros de las 7 órbitas de Weyl que faltan en la órbita 5 (alrededor de un minuto de cálculo por modelo).

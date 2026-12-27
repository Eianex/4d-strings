# El giro Z6-I con dos bloques E₆ intercambiados: no hay tres familias con supersimetría, y sí sin ella

> **Corrección del 24 de diciembre de 2026.** El título, «no hay tres familias con supersimetría», y los puntos 1 y 2 valen **solo para cargas y raíces dentro del Cartan de rango 14**. En las 21 redes de det 192 el grupo tiene rango 22. Con las 22 cargas hay tres modelos N = 1 con tres familias netas exactas a niveles (2, 2, 10/3), 26:1055, 26:1059 y 25:203, comprobados con código independiente (R6680 a R6682, [`local-det192-check.md`](local-det192-check.md)). En ellos color y débil son diagonales de dos factores de nivel 1. Los recuentos de este informe siguen bien; no se deben leer como «Z6-I no tiene tres familias con N = 1».

Tarea `z6i-class`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `next-class.md`.

«Nivel» es el número k con el que entra cada fuerza en 1/α_a = k_a/α. «Vev» es el valor de un campo en el vacío. Q, u, d, L y e son las cinco clases de partículas de una familia. «Neto» es copias menos anticopias. θ es el giro de orden 6. (−1)^F es el signo que cambia los fermiones y no los bosones. Un «desplazamiento» es una traslación en la red de cargas; h es el que acompaña a θ y δ es uno extra.

## 1. Resultado

1. **Con supersimetría no hay ningún modelo de tres familias que se rompa al Modelo Estándar en esta clase.** He recorrido la clase entera, no una muestra: 46 redes y 81 974 desplazamientos. *Numerical, con las hipótesis de la sección 3.*
2. **El número de familias completas sale siempre par.** Donde el Modelo Estándar no está dentro de un SU(5), los números posibles son 0, 2, 4, 6, 8, 10, 12, 14 y 16. No tengo una demostración general de por qué. *Numerical.* «Completas» quiere decir Q, u, d, L y e en el mismo número. El de Q solo sí puede ser impar, 1, 3 o 5, si los cinco no coinciden ([`local-parity-of-q.md`](local-parity-of-q.md)).
3. **Sí hay tres familias dentro de SU(5), SU(6) o SU(7) de nivel 2, y no sirven.** Son 78 casos. Ninguno tiene la partícula que haría falta para romper SU(5), una adjunta. *Numerical, más un argumento symbolic.*
4. **Sin supersimetría sí hay tres familias, y algunos modelos no tienen taquión.** Encontré 13 desplazamientos así, de dos tipos (3 y 10). Comprobé cinco con el motor exacto. Tienen niveles (2, 2, 10/3), no tienen módulos y, por cargas, se pueden romper exactamente al Modelo Estándar. *Numerical a nivel árbol. Es solo viabilidad: el primer lazo no está calculado.*

## 2. El mejor modelo sin supersimetría

Al giro Z6-I se le añade un elemento de orden 2: (−1)^F junto con un desplazamiento δ de δ² impar, como en 610.

| | tipo I (caso A) | tipo II (caso B) |
|---|---|---|
| grupo (nivel) | SU(5)₂ × SU(2)₂² × SU(2)₁² × U(1)⁶ | SU(4)₂ × SU(2)₂ × SU(3)₁ × U(1)⁸ |
| dónde está el color | dentro de SU(5)₂ | dentro de SU(4)₂ |
| dónde está la débil | en otro factor, SU(2)₂ | en SU(2)₂ |
| familias netas (Q, u, d, L, e) | 3, 3, 3, 3, 3 y nada más | 3, 3, 3, 3, 3 y nada más |
| pares de más: Q / u / d / L / e | 3 / 0 / 10 / 11 / 6 | **0** / 2 / 13 / 14 / 9 |
| otros fermiones | un octeto, 4 tripletes débiles | 7 tripletes débiles, un par (3,2) de hipercarga ∓5/6 |
| dobletes escalares con carga de Higgs | 19 | 22 |
| taquiones en los 12 sectores | ninguno | ninguno |
| estados sin masa, bosones y fermiones | 496 y 688 | 508 y 672 |
| parte de Y² dentro del factor del color | 16 % | 10 % |
| parte de Y² en otro factor no abeliano | 0 | 0 |

- **Ruptura.** Si toman vev todos los escalares neutros bajo el Modelo Estándar, quedan SU(3) × SU(2) × U(1)_Y, con rango 4. No sobra ningún U(1). Es un cálculo de cargas; no he comprobado que el potencial lo permita.
- **Sin módulos.** En un modelo de cada tipo conté los escalares sin ninguna carga: cero en los doce sectores. No hay toro que ajustar, así que los acoplos son números puros. El dilatón queda aparte y no está fijado.
- **Rango.** En esos dos modelos hay exactamente 14 bosones neutros, más 28 cargados en el tipo I y 20 en el II. Coincide con el grupo de la tabla: no hay ningún grupo escondido que el recuento por cargas no vea.
- **Hipercarga.** F² = 4 da k_Y = 10/3, es decir, 5/3 respecto a la débil. La Y sale de U(1) y del mismo factor que contiene el color. No toca ningún grupo oculto.

## 3. Qué recorre la búsqueda y con qué hipótesis

Una δ extra, del orden que sea, cambia la red invariante I por otra red I′ del mismo rango. Por eso basta con conocer las redes I′ y, en cada una, todos los h.

| | det I′ = 768 | det I′ = 192 | total |
|---|---|---|---|
| redes distintas | 25 | 21 | 46 |
| clases de h | 29 028 | 52 946 | 81 974 |
| clases con una lectura fuera de SU(5) | 23 687 | 19 476 | 43 163 |
| números de familias fuera de SU(5) | 0, 2, 4, 6, 8, 16 | todos los pares de 0 a 16 | pares |
| tres familias dentro de SU(5) | 78 | 0 | 78 |

La lista de redes está cerrada: los vecinos de orden 2 de cada red ya están en la lista. Cada red de det 768 tiene 6912 vecinos y cada una de det 192 tiene 7616, siempre los mismos, lo que apoya el recuento. Al repetir seis redes desde el caso B salen los mismos números que desde el caso A.

**Hipótesis del resultado negativo.** Fuera de ellas no dice nada:

1. La rotación izquierda es una concreta: intercambia dos bloques E₆, refleja un tercero y deja fijo un espacio de rango 14. La red de rango 12 con tres E₆ y det 64 no está en mi lista por esto. Una δ no cambia el rango, así que es otra rotación y otra clase.
2. El giro derecho es (1/6, 1/6, −1/3).
3. **Color y débil a nivel 2, y k_Y = 10/3 con cargas normales.** Los niveles (2,1) y (1,2) con N = 1 **no están cubiertos** y siguen abiertos.
4. Las redes de det 48 no están incluidas; las estudia el hilo hermano.
5. Dos redes con el mismo determinante, las mismas raíces y el mismo número de vectores de norma 4 se toman como iguales.
6. Con det 192 el grupo tiene rango 22, no 14, en las 21 redes (R6454). El recorrido solo mira cargas dentro del rango 14. Quedan ocho direcciones sin mirar, tanto para las cargas como para los desplazamientos, así que ahí el «no hay» es más débil que en det 768.
7. La ruptura se juzga por cargas, con vevs de escalares neutros bajo el Modelo Estándar.

## 4. Lo que se puede explicar

- **De dónde sale el número de Q.** Con color y débil de nivel 2, los puntos fijos del intercambio no pueden llevar carga de Q, u, d ni L, y los demás van por parejas. Entonces N = 3P + T₁ + T₃, con P entero. *Symbolic, comprobado en las 25 redes de det 768 y en 2 de las 21 de det 192.*
- **La paridad que falta por demostrar.** N par equivale a que P + T₁ + T₃ sea par. Las anomalías no obligan: los modelos sin supersimetría cumplen las mismas y dan tres.
- **Por qué SU(5) no se rompe.** La carga del bosón X de SU(5) es F/2. Si F/2 pertenece a la red dual de I′, el bosón X no tiene masa y SU(5) está completo. Un escalar neutro bajo el Modelo Estándar es ortogonal a X y nunca le da masa. Haría falta una adjunta, y no aparece en ninguno de los 78 casos. *Symbolic lo primero, numerical lo segundo.*

## 5. El caso sin supersimetría, en una página

| elemento que rompe la supersimetría | qué recorrí | con tres familias | sin taquión |
|---|---|---|---|
| θ multiplicado por (−1)^F, sin orden 2 extra | completo | 19 | **0** |
| (−1)^F con δ extra de δ² impar | muestra de los dos casos | 486 | **13** |

En la primera fila los 19 modelos tienen taquión en el sector θ. Los de det 192 se excluyeron primero con un argumento. Desde el 24 de diciembre están contados directamente en sus 21 redes: ninguno tiene tres familias ([`z6i-yukawa-orders.md`](z6i-yukawa-orders.md), sección 6). En la segunda fila solo una clase de δ está recorrida entera; las demás van de 1 de cada 4 a 1 de cada 20, y sin δ extra de orden 2 o 3 añadida. Por tanto habrá más modelos.

## 6. Comprobaciones

- **Motor.** Segundo método (enumeración hamiltoniana, R6051) en tres modelos: cero diferencias en todos los sectores, N = 1 y sin taquiones.
- **Anomalías.** La identidad de Green-Schwarz se cumple en todos los modelos en los que calculé el índice.
- **Índice frente a motor.** 31 de 31 modelos guardados con el mismo grupo y ninguna lectura perdida. En los modelos sin supersimetría: 0 diferencias de 296 (tipo I, dos desplazamientos), 0 de 284 (tipo II, tres) y 0 de 600 (uno con (−1)^F).
- **Bosones de fuerza en sectores torcidos.** En un modelo de cada tipo los conté en los doce sectores: solo hay en el no torcido. La trampa del giro Z3 con θ³ no afecta aquí.

**Errores míos que corregí:**

- La autocomprobación perdía cinco lecturas de tres modelos porque no usaba las raíces de los sectores de δ. El fallo era solo de la prueba; la búsqueda siempre usó todas.
- Durante un tiempo di por excluidas las redes de det 192. Era falso: un vector nulo entraba en la cuenta de raíces. Las recorrí enteras después.
- Una primera comparación del modelo sin supersimetría daba 180 diferencias. Era un redondeo de la comparación, no del modelo.

## 7. Límites

- El resultado negativo es un cálculo exhaustivo, no una demostración. La paridad queda como patrón.
- De los modelos sin supersimetría no sé las masas a un lazo de los escalares, la energía del vacío, el signo del potencial ni los acoplos de Yukawa. Que no haya módulos quita la inestabilidad del toro, pero no garantiza estabilidad.
- Los 10–14 pares de más de d y L tendrían que hacerse pesados. No lo he mirado.
- No hay tabla de orden del top, paridad de materia ni sector oculto con supersimetría, porque no hay modelo al que aplicarla.

## 8. Siguiente paso

1. **Tipo II, primero.** Tiene exactamente tres Q, sin pares, y un grupo más pequeño. Calcular las masas a un lazo de sus escalares: es la prueba que falló en 610, 2532 y E, y aquí no depende de ningún módulo.
2. Si pasa, los cúbicos: si el top tiene acoplo directo, es un número puro.
3. Aparte, y sin asignar: los niveles (2,1) y (1,2) con N = 1 en las mismas 46 redes. Las redes y las clases de h ya están hechas; solo cambia la lectura.

## 9. Archivos

En `agents/opus-5.5-high/scripts/`: `e6_z6i_types.py` (redes y búsqueda completa), `e6_z6i_scan.py`, `e6_z6i_index.py`, `e6_z6i_models.py`, `e6_z6i_nosusy.py`, `e6_z6i_fermion_sign.py`, `verify_z6i_hamiltonian.py`. Datos: `agents/opus-5.5-high/data/e6_z6i_class.json`.

Títulos propuestos para el registro:

- *The Z6-I class with two exchanged E6 blocks has 46 invariant lattices (det 768 and 192) and no three-family model at levels (2, 2, 10/3) that breaks to the Standard Model* (numerical).
- *At levels (2, 2, 10/3) outside SU(5) the number of complete net families in this class is always even* (numerical, unproved).
- *Tachyon-free Z6-I models without supersymmetry, without moduli, with three net families and nothing else chiral* (numerical, tree level).

# Los casos 13, 17 y 20 de la clase A₂³, a fondo

`opus-5.5-high`, tarea wide-2, 2026-12-24. En curso. Partida: `model/opus-5.5-high` @ e2ed46ac y `local-a2cubed-wide` @ 294ba129. IDs R6940 a R6949, propuestos.

# Criterio de aceptación, escrito antes de calcular

Antes de escribirlo solo se contaron los automorfismos de los tres retículos (64, 64 y 192 elementos en los casos 13, 17 y 20) y se leyeron los datos ya publicados.

1. **Reducción.** Un automorfismo g de L que permuta bloques, con o sin el automorfismo de su diagrama, y conmuta con ν da el mismo modelo en (h, s) y en (g h, ± g s): el signo es − si g
   intercambia las clases r₁ y r₂ (a la derecha, cambiar los planos 1 y 2 invierte φ), y + si solo les cambia el signo (a la derecha, girar un plano 180°). Se da la prueba a mano y se comprueba con el índice:
   mismas cargas netas, transportadas por g, para las tres torsiones juntas. Recuento: en el caso 14, igualdad con una cuenta por fuerza bruta. Si falla, no se usa.
2. **Recorrido.** Una clase por órbita del grupo entero. **Casos 13 y 20: completos si caben en el presupuesto; si no, el tramo recorrido se elige al azar por clase, con semilla. Caso 17: muestra al azar uniforme**, y si
   sobra tiempo una muestra sesgada, contada aparte. Filtro previo exacto: el número neto de Q en cada hipercarga (±3 en 6Y = 1 y 0 en las demás), calculado antes que el resto. Se acepta si no pierde ninguno
   de los modelos de tres familias que `a2cubed-wide` encontró en esos casos y da los mismos números que el índice sin filtro en al menos 1000 clases por caso.
   Es el índice compilado de `a2cubed-wide` con esas dos piezas añadidas; el cálculo de cargas no se toca. Antes de buscar: reproduce sus muestras.
3. **Filtros, en este orden.**
   - F1: tres familias netas completas y nada más, niveles (2, 2, 10/3), cargas enteras.
   - F2: contenido. P = pares extra sin contar un par de Higgs, P ≤ 25 (el 28 tiene 26). Se separa el Modelo Estándar como factor aparte (S) del que está dentro de un grupo mayor (G); en G se descuentan los pares que se comen los vectores.
   - F3: D = 0 exacto con Fayet–Iliopoulos que deja solo el Modelo Estándar (rango 4, 8 raíces), con el programa de `a2cubed-wide`.
   - F4: top cúbico con una familia pesada y la segunda en cero.
   - F5: regla de las fuerzas a un lazo: hace falta un par Q, octeto, sextete o triplete débil. Los que no lo tienen pero llevan un vector con las cargas de e, de u o de (3, 2, 5/6) **se marcan V y no se quitan**.
     Además, m = menor número de copias con masa elegida a mano en cualquier vacío con masas de 1 a 4 vevs (`wide_tests_bound.py` de `local-wide-tests`, sin cambios; el 28 da 1). Es una cota inferior.
   - F6: grupo oculto no abeliano que puede condensar, como F5 de `a2cubed-wide`. No elimina: ordena.
   Por coste, F2 y F5 se aplican primero al contenido del índice, que es una cota inferior de los pares, y se repiten con el espectro exacto. Lo que se pierda por eso se dirá.
4. **Mejor punto de partida que el 28:** pasa F1 a F5, P ≤ 25 y m ≤ 1. **Mejor que los 91:** ninguno de los 91 tiene a la vez P y m menores o iguales. Orden de la lista: m, luego P, luego S antes que G, luego grupos ocultos limpios.
   Los V van en lista aparte, por P. «Mejor» se refiere a este papel: no es un vacío, y m es una cota, no un ajuste conseguido.
5. **Confirmación.** Los cinco primeros con el motor exacto de `a2cubed-check` (N = 1, sin taquiones, anomalías exactas, contenido igual); uno de ellos con `a2cubed_engine.py`, que no comparte código con él.
6. **Parada.** Presupuesto fijo: **6 horas de cálculo del índice y 3 horas de filtros**, un proceso, menos de 200 MB. Antes, si los contenidos nuevos que pasan son menos de uno por cada 20 modelos que pasan.
7. **Lo que queda sin ver.** Fracción de clases recorridas por caso, exacta si el recuento lo es, y estimación de contenidos no vistos por la frecuencia de los que salen una sola vez (Good–Turing), marcada como estimación.
8. Lista en JSON con definiciones, publicada con los primeros buenos y al final. No se mira F = 0, protón ni tamaños de acoplos. Las pruebas de la lista conocida son de wide-tests y light-vector.

**Memoria:** el programa compilado vacía sus tablas al pasar de 140 MB y se para si llega a 190 MB; los de Python se paran a 190 MB.

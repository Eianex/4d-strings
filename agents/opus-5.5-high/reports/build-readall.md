# build-readall: elegir la cuerda por lo que ella misma deja

*Entrega en curso. La sección A se escribió y subió antes de contar.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18742 a R18749 y R18760 a R18764, solo propuestas. Un autor, sin lector.

## A. A mano, antes de contar

**A1. Por qué se puede leer en el origen.** Un campo encendido solo da masa a parejas que juntas son neutras bajo lo que queda. El contenido neto de un bloque que no se rompe es el mismo antes y después. Lo mismo vale para el SU(3) × SU(2) × Y del final si todos los campos encendidos son neutros para él. `symbolic` (build-readafter, A2)

**A2. Qué tiene que cumplir un campo encendido.** Sean a, b las raíces del color, c la de la débil. Su carga p cumple p·a = p·b = p·c = 0 y p·Y = 0. Y las cargas encendidas se compensan: suma de |φ|² p = 0.

**A3. Qué rompe.** Quedan las raíces r con r·p = 0 para todo p encendido. Cada p independiente quita uno al rango. Un bloque tiene salida si existen esos p y lo que queda es justo SU(3) × SU(2).

**A4. La tabla.** Nivel uno: no hay adjuntas, solo representaciones pequeñas. «Neutras» son las componentes sin color ni débil. `symbolic`

| bloque | escalares posibles | componentes neutras | qué hace falta encender | ¿salida? |
|---|---|---|---|---|
| SU(3) × SU(2) | | | nada | **ya está** |
| SU(4) × SU(2) | 4 | el cuarto índice | 4 y su conjugado | **sí** |
| SU(4) × SU(2) × SU(2) | (4,1,2); o (4,1,1) y (1,1,2) | una o dos | (4,1,2) y su conjugado | **sí**, con Y dentro |
| SU(5), Y dentro | 5, 10 | ninguna con Y = 0 | | **no** |
| SU(5) volteada | 10 | la (45) | 10 y 10-barra, con Y en parte fuera | **sí** |
| SU(5), solo 5 | 5 | ninguna | | **no** |
| SU(6) | 6, 15, 20 | 6: índice 6; 15: la (45); 20: la (123) y la (456) | dos direcciones distintas | **sí**, ver A5 |
| SU(6), solo seises | 6 | una | deja SU(5) | **no** |
| SO(10) | 10, 16 | 10: ninguna; 16: dos, ν y e | 16 con ν encendido deja SU(5); con los dos, SU(3) × SU(2) | **sí**, solo con dos dieciséis de carga Y exterior distinta |
| SU(3)³ | (1,3,3̄) | tres | dos de ellas | **sí** |
| E6 | 27 | tres | dos de ellas | **sí** |

**A5. SU(6) se equilibra sola.** Las tres componentes neutras, (45) del 15, (6) del 6 y (123) del 20, suman cero:

    (e4 + e5) + e6 + (e1 + e2 + e3) = 0

Un 15, un 6 y un 20 encendidos por igual dejan SU(3) × SU(2) sin necesitar conjugados. Es un producto 15 · 6 · 20 permitido por SU(6): si existe a primer orden en la cuerda, sube la energía.

**A6. Dónde vive Y.** El rango lo dice. SU(5) volteada, SU(6) y SO(10) se quedan sin sitio para Y dentro: necesitan una carga de fuera, sea U(1) o T₃ de otra SU(2). Todo bloque simple con salida es *volteado*. Solo SU(4) × SU(2) × SU(2), SU(3)³ y E6 llevan Y dentro.

**A7. El límite de la lista.** Las 9 402 no son todas las cuerdas limpias de la red. Se construyeron con *un bloque E6 que deja exactamente SU(3) × SU(2)*: 36 de sus desplazamientos. El filtro antiguo está también ahí. Leer las 9 402 quita la condición «tres familias en ese bloque», no la otra.

**A8. Condiciones de paso**, en orden:

1. Tres familias netas exactas para algún SU(3) × SU(2) × Y, en cualquier bloque o pareja, con k_Y ≤ 5.
2. Salida: escalares neutros para ese SU(3) × SU(2) × Y, con suma de cargas cero, que dejan SU(3) y SU(2) sueltas.
3. Toda carga fraccionaria siente una fuerza oculta que la salida no rompe.
4. El primer grupo, con la regla, es neutro para ese SU(3) × SU(2) × Y.
5. Gemelos escalares de los fermiones ligeros: masa² positiva sin la traza.
6. Top con bottom en la misma Q.

Después de la 4, comparar con las masas repartidas al azar entre los mismos campos.

**A9. Predicción, `heuristic`.** La mayoría de las lecturas nuevas serán SU(6) o SU(5) volteadas, y pocas tendrán los 10 o 15 con conjugado. Espero menos de 20 espectros nuevos con las tres primeras, y que la condición 4 no distinga del azar. La 5 es la que más cortará.

**Controles que pueden tumbar el programa.** Tiene que encontrar la lectura conocida en las 8 cuerdas de build-freeweak, y la SU(6) de N8, N5 y N6.

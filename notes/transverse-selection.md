# R081 · ¿Seleccionan la anomalía y el intercepto cuatro dimensiones?

Registro R081, reclamación #195.

Continúa la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`.
Comprobado por código con aritmética exacta en
`tests/test_orbit_index.py::test_transverse_selection`.

## Planteamiento sin padre de diez dimensiones

Trabajamos en el cono de luz con la parte derecha supersimétrica de la hoja de
mundo, como en R054–R067. No suponemos una teoría de diez dimensiones que se
compactifica. Solo imponemos:

1. **Anomalía.** La invariancia de Lorentz en el cono de luz exige carga
   central transversal 12 a la derecha. Con campos libres y supersimetría de
   hoja de mundo eso son 8 bosones (carga 1 cada uno) y 8 fermiones de
   Majorana (1/2 cada uno): 8 + 4 = 12. De ellos d son externos (D = d + 2)
   y 8 − d internos.
2. **Intercepto.** La energía del vacío de Ramond es 8·(−1/24) + 8·(1/24) = 0.
   Un gravitino sin masa exige un estado fundamental de Ramond invariante bajo
   el giro, es decir, para algún levantamiento espinorial una suma con signos
   de los ángulos del giro debe ser entera.
3. **Giro intrínseco.** El giro interno es una rotación entera de la red interna
   sin dirección fija: ninguna parte interna queda como toro sin girar. Su
   polinomio característico es producto de polinomios ciclotómicos Φₘ con m ≥ 2.

La izquierda simétrica solo añade la condición de nivel, que se cumple sola.

## Resultado

| d (D) | polinomios característicos sin dirección fija | con gravitino |
|---|---:|---:|
| 0 (2) | 106 | 35 |
| 2 (4) | 40 | 9 |
| 4 (6) | 14 | 4 |
| 6 (8) | 4 | 0 |
| 8 (10) | — | — |

Los d impares no admiten rotación sin dirección fija. Para D = 6 salen los
órdenes 2, 3, 4 y 6 de K3; para D = 4 salen exactamente los nueve Z_N
supersimétricos conocidos (Z₃, Z₄, Z₆-I, Z₆-II, Z₇, Z₈-I, Z₈-II, Z₁₂-I,
Z₁₂-II), lo que sirve de control (literatura: Dixon, Harvey, Vafa y Witten,
Nucl. Phys. B261 (1985) 678 y B274 (1986) 285; Bailin y Love, Phys. Rept. 315 (1999) 285).

**Conclusión negativa.** Anomalía e intercepto, junto con un giro intrínseco,
dejan D = 2, 4 y 6. No seleccionan cuatro dimensiones.

**Con una hipótesis más.** Si cada orden aparece en un solo plano complejo
(planos de órdenes distintos dos a dos, el canal 1/6, 1/3, 1/2 de #130), queda
una única solución: d = 2, D = 4, ángulos (1/2, 1/3, 1/6) y orden seis. Los
órdenes de los planos son exactamente los divisores de seis mayores que uno.
Coincide con la regla de los divisores de R001, D = 2 + 24/σ(6) = 2 + 24/12 = 4,
pero aquí la selección procede de la hipótesis de un plano por orden, que es
una entrada y no una consecuencia de la anomalía.

## Límites

La parte interna se realiza con campos libres y una rotación cristalográfica.
Esto incluye las redes asimétricas de Astra, pero deja fuera teorías internas
interactivas (modelos de Gepner, por ejemplo), giros asimétricos a izquierda y
derecha y desplazamientos sin rotación. El contenido transversal 8 + 8 coincide
con el del cono de luz en diez dimensiones aunque no se suponga esa teoría.
No probamos que la hipótesis de un plano por orden se siga de otra condición.

## Actualización (R082, R084)

[R082](plane-order-sources.md): la condición de un plano por orden no se sigue
ni de la etiqueta de R039 ni de una compleción izquierda por separado. Se sigue
de las dos juntas si la red interna es la E₆ de R056 y las etiquetas de a y b
son distintas. [R084](gepner-probe.md): con teorías internas de Gepner, la
anomalía y el intercepto admiten D = 2, 4, 6 y 8.

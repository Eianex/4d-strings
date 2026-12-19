# R095 · Romper la E₆ oculta con 6 × 27

Registro R095. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_hidden_e6_breaking.py`.

## La pregunta

[R091](left-untwisted-spectrum.md) encontró que, en la compleción sin giro
izquierdo y con el desplazamiento visible 000123, el sector visible no tiene
familias netas. Toda la quiralidad está en las dos E₆ ocultas: 6 × 27 netos en
la copia 2 y 6 × 27̄ en la copia 3. ¿Puede una ruptura de la E₆ oculta dejar
materia quiral parecida a la del Modelo Estándar? ¿Cuántas familias?

## (a) Teoría de grupos (literatura más comprobación)

Una familia del Modelo Estándar, con neutrino derecho, cabe en el 16 de SO(10).
En E₆, 27 = 16 + 10 + 1 bajo SO(10) × U(1). Bajo SU(5) queda 16 = 10 + 5̄ + 1 y
10 = 5 + 5̄. Por tanto un 27 entero es una familia más un par vectorial
(5 + 5̄) más dos singletes. **Seis 27 enteros son 6 familias, 6 pares vectoriales
y 12 singletes** (literatura: la GUT de E₆).

¿Qué rupturas permite un desplazamiento? El desplazamiento oculto y es un vector
de la red de raíces de la copia 2. Pedimos que su orden divida a 6 y que esté
emparejado en nivel junto con 000123 (y² ≡ 0 mod 12). Según la clasificación de
Kac quedan exactamente tres rupturas, además de la trivial. Descomponemos el 27
con la fórmula de caracteres de Weyl (comprobado por código):

| Ruptura | 27 se reparte en |
|---|---|
| SO(10) × U(1) | 16 + 10 + 1 |
| SU(3)³ | 9 + 9 + 9 (una familia de trinificación) |
| SU(3) × SU(2)² × U(1)² | 6 + 6 + 4 + 3 + 3 + 2 + 2 + 1 (una familia izquierda-derecha más piezas) |

## (b) La ruptura en el modelo

En una compleción asimétrica la izquierda no tiene un toro geométrico. El
análogo de una línea de Wilson discreta es un desplazamiento izquierdo y que
actúa junto con θ: el elemento del orbifold pasa a ser (h + y, θ), donde h es el
desplazamiento visible y y el oculto en la copia 2. Recalculamos el espectro
quiral sin masa completo para cada y.

**Resultados (numérico; trazas en coma flotante con tolerancia 1e-7):**

| y en la copia 2 | Grupo oculto de la copia 2 | Familias visibles (SU(2)_s, SU(2)_t) | Quiralidad oculta |
|---|---|---|---|
| ninguno (R091) | E₆ | 0, 0 | 6 × 27 |
| SO(10) × U(1) | SO(10) × U(1) | 0, 0 | **ninguna**: todo multiplete no singlete de SO(10) se cancela |
| SU(3)³ (000240) | SU(3)³ | **6, 6** | sí, con exóticos |
| SU(3) × SU(2)² × U(1)² (000123) | igual que el visible | 0, 6 | **0, 6 en el sector oculto** |

En todos los casos solo queda la forma universal de Green–Schwarz y la anomalía
cúbica de SU(3) se anula.

**Lectura.**

* **Sí:** una ruptura discreta deja materia quiral parecida a la del Modelo
  Estándar. Con la ruptura izquierda-derecha en la copia 2, el SU(3) × SU(2)²
  oculto tiene 6 dobletes de quarks netos de SU(2)_t y ninguno de SU(2)_s. El
  sector visible tiene lo mismo, porque el modelo es simétrico al cambiar las
  copias 1 y 2.
* **Cuántas familias: 6 o 0**, nunca 3 en estas rupturas. La ruptura a SO(10)
  borra toda la quiralidad. La de trinificación la pasa al sector visible:
  6 familias visibles con exóticos.
* El 6 vuelve a aparecer. Siguiendo la dirección del propietario, lo dejamos
  como pregunta abierta: puede ser un 6 = 2 × 3 (dos copias de algo con tres
  familias) o el orden del giro. No lo hemos derivado.

## Límites

* Solo probamos desplazamientos de clase cero en la copia 2. No probamos
  desplazamientos en la copia 3, con clases de pegado, ni rupturas por un giro
  oculto (IV² e IV³ rompen la copia 3 a SU(3)³ o la dejan entera, R092).
* No descomponemos el contenido oculto de SU(3)³ en familias de trinificación.
* Contamos «familias» como dobletes de quarks netos (convenio de R088). No hemos
  elegido una hipercarga ni comprobado el espectro de leptones.

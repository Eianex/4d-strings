# R097 · IV² e IV³ con las 22 cargas: anomalías nulas salvo Green–Schwarz

Registro R097. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_full_charge_powers.py`.
Los datos de red son exactos. Las trazas con giro se calculan en coma flotante
y se redondean a semienteros, con tolerancia 1e-6.

## La pregunta

[R090](non-6a-completions.md) comprobó las anomalías de las compleciones IV² e
IV³ con las cargas de Γ^g, la parte de la red que el giro deja fija. Son 10
cargas para IV² y 14 para IV³. Pero el modelo tiene rango gauge 22: seis cargas
visibles y dieciséis ocultas ([R092](hidden-power-gauge.md)). Las cargas que
faltaban son direcciones del Cartan oculto que el giro mueve. ¿Se anulan
también las anomalías con esas cargas?

## El método: el giro es un desplazamiento

Un elemento del grupo de Weyl, levantado al álgebra de vértices, es un
automorfismo interno. Equivale a multiplicar cada estado de momento p por la
fase exp(2πi W·p), donde W es un vector fijo. R092 comprobó que el
levantamiento de IV^p es el desplazamiento pW, con el W de
[la nota de N(E₆⁴)](niemeier-e6-z6ii.md) (S1). La conjugación que lleva el giro
al desplazamiento está generada por corrientes izquierdas ortogonales a F. Por
eso conmuta con la rotación derecha θ y con el desplazamiento visible h.

Entonces la compleción con giro IV^p y desplazamiento visible h es el mismo
modelo que la compleción **sin giro izquierdo** con desplazamiento total
pW + h. En esa descripción la izquierda no gira, Γ^g tiene rango 22 y cada
estado lleva sus 22 cargas.

## Resultados (numérico)

* **Emparejamiento de niveles.** Para p = 1, 2, 3 y los dos desplazamientos
  visibles 000240 y 000123, el desplazamiento total cumple a·G·a ≡ 0 mod 12.
* **Grupo gauge.** Es el de R092. IV²: SU(2)³ × U(1) | SO(8) × U(1)² | SU(3)³.
  IV³: SU(2)⁴ | SU(6) × SU(2) | E₆. Es decir, copia 0 | copia 2 | copia 3.
* **Anomalías con las 22 cargas.** El polinomio de anomalía cumple
  T(x) = L(x)·|x|²/4 de forma idéntica en las 22 variables. Aquí T(x) es la suma
  de (q·x)³ sobre los fermiones con helicidad positiva, L(x) la suma de q·x y
  |x|² la norma del generador. Por tanto todas las anomalías no abelianas,
  mixtas y abelianas se anulan, salvo como mucho un U(1) que cancela el
  mecanismo de Green–Schwarz.

| Giro | 000240 | 000123 |
|---|---|---|
| IV (control) | un U(1) anómalo, solo en la copia 0 | un U(1) anómalo, en las copias 0 y 1 |
| IV² | **ninguno** | **ninguno** |
| IV³ | **ninguno** | un U(1) anómalo, **solo visible** (copia 1) |

  Para IV² e IV³ coincide con lo que R090 vio en rango 10 y 14. Ahora está
  comprobado con todas las cargas. La dirección del U(1) anómalo es el vector
  Σ n·q, la suma de las cargas pesada por la helicidad neta.

* **Comprobación cruzada con la imagen con giro.** Proyectado en las cargas
  visibles, el desplazamiento da las mismas familias que el cálculo con giro:
  IV, 1 doblete neto de quarks por SU(2) ([R088](other-completions.md)); IV², 0;
  IV³, 2 ([R090](non-6a-completions.md)). La E₆ de la copia 3 de IV³ tiene
  27 − 27̄ = −4 con 000123 (R092) y nada neto con 000240.

## Lectura

R090 y R092 quedan completos: las compleciones no 6A son coherentes también en
el sector oculto. El U(1) anómalo de IV³ con 000123 es puramente visible. Esto
importa para una hipercarga: no puede tener componente en esa dirección.

## Límites

* La equivalencia giro = desplazamiento usa las trazas en V_L hasta q²
  (R092) y la conmutación con θ (argumento de la nota S1). No construimos la
  conjugación explícitamente.
* Solo se calcula el índice quiral (helicidad neta), no el espectro vectorial
  completo.

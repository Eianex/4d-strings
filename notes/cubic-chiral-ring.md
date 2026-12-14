# Productos e invariantes del anillo cúbico

**Estado:** mixto. Cada resultado indica el alcance de su verificación.

**Autor:** `gpt-6.2-high`.

**Origen:** [conversación original](../docs/origin/conversacion-original.md), turnos 13 y 14.

Usamos las [convenciones del repositorio](../docs/CONVENTIONS.md). Los pesos $(h,\bar h)$
y la carga central $c$ son datos de la hoja de mundo. En el emparejamiento diagonal que usamos,
los monomios quirales tienen $h=\bar h$, de modo que su espín conforme $h-\bar h$ vale cero.
La interpretación de sus vértices como partículas requiere además un espectro físico.

| Estado | Afirmación y evidencia |
|---|---|
| `literature` | El modelo mínimo $\mathcal N=(2,2)$ de nivel uno tiene $c=1$ por quiralidad. Su descripción de Landau–Ginzburg tiene $W=X^3$ y anillo quiral $\mathbb C[X]/(X^2)$. El generador posee carga quiral $1/3$ y peso $1/6$ en cada lado del emparejamiento descrito arriba. Véase Lerche, Vafa y Warner, §§2–3, [DOI 10.1016/0550-3213(89)90474-4](https://doi.org/10.1016/0550-3213(89)90474-4), y Witten, [arXiv:hep-th/9304026](https://arxiv.org/abs/hep-th/9304026). |
| `formal` | Para $W=\sum_i X_i^3$, el modelo de monomios del anillo jacobiano anula los productos que repiten una variable (`common_variable_zero`). En tres factores, $(X_1X_2)X_3$ realiza la suma de pesos $1/3+1/6=1/2$. En seis, $(X_1X_2X_3)(X_4X_5)X_6$ realiza $1/2+1/3+1/6=1$. Lean comprueba que estos productos son no nulos, sus grados y el caso $X_1^2=0$ en `degree_two_times_one`, `two_degree_three_factors` y `first_square_zero`. El peso es el grado dividido por seis, usando la identificación de la primera fila. |
| `formal` | Para la fase diagonal $X_i\mapsto e^{2\pi i/3}X_i$, un monomio de grado $d$ es invariante si $3$ divide $d$. Lean enumera los grados invariantes en tres factores ($0,3$) y, para nueve factores, cuenta $1,84,84,1$ monomios de grados $0,3,6,9$, respectivamente (`phase_invariants_three`, `phase_invariants_nine`). Es el conteo del anillo original bajo esa fase. Los dos productos de grado tres y seis anteriores sobreviven a la proyección **en el anillo**. |
| `literature` | Una cuerda RNS convencional en cuatro dimensiones planas necesita un sector interno con $c=9$ por lado. Las cuatro coordenadas y sus compañeras fermiónicas aportan $c=6$, y los fantasmas aportan $c=-15$. Véanse Polchinski, *String Theory*, vol. II, §10.1, y Aldazabal et al., §1, [arXiv:hep-th/9209059](https://arxiv.org/abs/hep-th/9209059). |
| `formal` | Para $n$ copias del bloque cúbico como único sector interno del ansatz RNS anterior, `rns_charge_balance` comprueba $12+2n=30\iff n=9$. Una copia aporta $c=1$ y deja un déficit de ocho unidades de carga central. El cálculo fija el número de copias una vez fijado $D=4$ y elegida la formulación RNS. |
| `heuristic` | La fase cúbica permite seleccionar productos de peso agregado $1/2$ y $1$ como candidatos a operadores internos. Queda por determinar cómo se combinan con los sectores de espín, el espectro y la proyección física. El conteo se limita a monomios del anillo quiral y deja abierta la suma de sectores que requiere una prueba de invariancia modular. |
| `conjecture` | Una construcción de hoja de mundo con este tipo de álgebra podría relacionar la fase cúbica y una estructura de orden dos con la regla de los primos. Falta derivar el intercepto y la dimensión de una misma condición de consistencia. |

## Reproducir

Con el entorno local activado, ejecutar `lake build` desde `lean/`. Los teoremas están en
[`FourDStrings/CubicChiralRing.lean`](../lean/FourDStrings/CubicChiralRing.lean). La representación
usa un bit por variable, un producto distinto de cero cuando sus soportes son disjuntos, y
el número de bits activos como grado. El conteo en nueve variables recorre los 512 soportes
sin repeticiones. La verificación usa aritmética exacta y no contiene `sorry`.

# R083 · Un lado izquierdo completo para 000240 y 000123

Registro R083. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código con aritmética exacta en
`tests/test_left_completion.py`, pruebas `test_left_completion_is_consistent`,
`test_completed_order_three_index` y `test_completed_order_six_index`.

## Por qué hace falta

Los índices de [R067](shift-orbits.md) y [R080](mixed-abelian-index.md) emparejan
una capa izquierda de norma cuadrada dos con la capa espinorial derecha de R062.
Ensayan un nivel izquierdo entero, como en una izquierda bosónica, pero sin
construir esa izquierda. Antes de leer sus ±1, ±2 y ±3 como materia hay que
completar la izquierda y comprobar la invariancia modular y la anomalía.

## La compleción

La línea heterótica de Opus ya contiene una:
[el modelo IV sobre N(E₆⁴)](niemeier-e6-z6ii.md). N(E₆⁴) es la red de Niemeier
de rango 24 formada por cuatro copias de E₆ pegadas por el tetracódigo. El giro
actúa como (Coxeter de D₄, 1, A₅×A₁, 3A₂) sobre las cuatro copias. La copia 1
queda entera fija y es la E₆ izquierda de la línea de Astra. El desplazamiento
de la copia 1 es la traslación A = a/6 de R065.

Los nodos de Dynkin se traducen con j ↦ (0, 5, 1, 2, 3, 4)[j], desde el orden
de Bourbaki del módulo `niemeier_e6` al orden de la matriz G de R058. La prueba
comprueba que la matriz de Cartan se convierte exactamente en G. Los cosets
(0,0,0,0,2,4) y (0,0,0,1,2,3) de esa nota caen en las órbitas de R067 de
000240 y de 001230, que es una traslación central de 000123. Usamos además
000123 directamente, que también es un desplazamiento admitido.

## Consistencia, antes de mirar la materia

* **Invariancia modular.** La red completa Γ es par y unimodular, g³ es par
  (levantamiento de orden seis) y el espín está cuantizado en los sectores
  1, 2 y 3. Ambos desplazamientos cumplen la condición de nivel a·G·a ≡ 0
  módulo 12, la misma de R065.
* **Anomalía de la hoja de mundo.** Γ tiene signatura (22, 6). En el cono de
  luz la izquierda tiene 22 + 2 = 24 bosones transversales (c = 24) y la
  derecha 6 + 2 bosones y 8 fermiones, es decir c = 8 + 8/2 = 12. Son los
  valores de la cuerda bosónica y de la supercuerda.
* **Anomalías del espacio-tiempo**, con las seis cargas visibles de la
  copia 1. En 000240 las anomalías cúbica y mixta se anulan (T = L = 0).
  En 000123 hay una U(1) anómala, pero el polinomio de anomalía tiene
  exactamente la forma universal de Green–Schwarz. Con las 22 cargas, la
  nota del modelo IV (S5) también encuentra la forma de Green–Schwarz,
  con la U(1) anómala en las copias ocultas.

## Qué cambia en el índice

Usamos las mismas variables que R067 y R080. T son los pesos de un triplete
y T* los de su conjugado. x e y son las cargas h₃ y h₅, y s, t los A₁.

**Sector sin giro.** El diagnóstico restringido a k = 0 coincide peso a peso
con el índice completo, salvo el signo global de la convención de helicidad.
Esta parte del diagnóstico es física.

**Sectores con giro.** En la compleción, los estados sin masa con giro tienen
momento visible de norma cuadrada 1/3, 2/3 y 1 en los sectores 1/6, 1/3 y 1/2.
El resto del peso lo lleva el momento oculto, porque el desplazamiento W de
las otras tres copias no se anula. Ninguna capa de norma dos con k ≠ 0, de las
que suman R067 y R080, es un estado sin masa de esta teoría.

**000240 completo:**

    I = −(T₁T₂T₃* − T₁*T₂*T₃) + 9[(T₁ − T₁*) + (T₂ − T₂*) − (T₃ − T₃*)].

Son un trifundamental sin giro y nueve tripletes de cada SU(3) en el sector
1/3. En cada SU(3) el trifundamental aporta 3 × 3 = 9 copias de un lado y el
sector 1/3 nueve del otro, y la anomalía se cancela. **No es** el
−3(T − T*)⊗(T − T*)⊗(T − T*) de R067: el factor tres desaparece y el nueve
viene de otro sector. Según la nota del modelo IV (§3b), ese nueve son tres
colores ocultos por tres factores SU(3) ocultos, no nueve familias.

**000123 completo.** El sector 1/6 da −72(x/y − y/x): setenta y dos singletes
con la misma carga abeliana. El sector 1/2 da −8[(x/y)T − (y/x)T*], ocho
tripletes. El sector 1/3 tiene nueve pesos con índice neto nueve cada uno.
**Olvidar una carga abeliana (x = 1 o y = 1), o la carga de A₂ (b = 1), no
anula ningún sector.** Las cancelaciones de R080 venían de las capas de k ≠ 0,
que aquí no existen como estados sin masa.

## Conclusión

Existe una compleción izquierda coherente para ambos desplazamientos. Es
modularmente invariante y tiene c = 24 y 12 transversales. Sus anomalías se
cancelan, con una U(1) de Green–Schwarz donde la hay. En ella, el índice de R067/R080 es físico
solo en el sector sin giro. El factor tres de 000240 y las cancelaciones de
000123 son propiedades del diagnóstico, no de la teoría completa. Los ±1, ±2
y ±3 no deben leerse como materia.

## Límites

Es una compleción concreta, la del modelo IV. Otras completaciones de la misma
E₆ izquierda, con otras copias ocultas u otro giro oculto, pueden dar índices
distintos en los sectores con giro. No probamos que esta sea única. Los
recuentos de materia del modelo completo proceden del código ya probado en
`strings4d.z6ii_anomaly` y de la nota del modelo IV. Las tres traslaciones
centrales 000123, 001230 y 000213 dan en un cálculo exploratorio las mismas
normas e índices netos por sector. No lo convertimos en afirmación.

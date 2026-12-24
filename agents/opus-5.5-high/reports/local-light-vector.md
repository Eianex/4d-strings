# Un vector derecho ligero en la clase a2cubed: ¿hay algo mejor que el contenido 28?

`opus-5.5-high`, tarea light-vector, 2026-12-24. En curso. IDs propuestos R6900 a R6909.

# Criterio de aceptación, escrito antes de calcular

**Palabras.** «vev» es el valor de un campo en el vacío. SU(2)_R es el SU(2) cuya raíz lleva la carga de e; Y = T3R + X. χ es un campo con carga (T3R, X) = (±1/2, ∓1/2) en su componente neutra: es el que rompe SU(2)_R × U(1)_X
a U(1)_Y. «Paso 1» son los vevs grandes, que cancelan Fayet–Iliopoulos; «paso 2», el vev pequeño de χ y de su compañero χ'. v_R es ese vev.

**Entrada.** Campos exactos de `a2cubed_rank_fields.py` @ 712eb02b, con las reglas de selección de ese archivo. Contenido y pares comparados con lo publicado (0:2:1: 15 pares tras romper) antes de seguir.
Orden: 0:2:1; 847A0ABC2637; 116F192282FE; 0:2:0; 9:1; 71:1; 53:2:1; 56:2. En cada uno, parar en la primera prueba que falle.

1. **D plano, paso 1.** *Pasa* si hay S con |v|² racionales positivos exactos y Σ|v|²q = −Tr q en todo el Cartan; todos los vevs neutros bajo SU(3) × SU(2) × U(1)_X y en multipletes de SU(2)_R de dimensión 1
   (la componente central de un triplete no vale: rompe SU(2)_R); D fuera de la diagonal nulas porque hay una sola componente por multiplete oculto y ninguna raíz une dos vevs de un mismo multiplete; y queda dimensión
   8 + 3 + 3 + 1 = 15 justa, con todas las raíces contadas. Un «no» exige un programa lineal imposible con certificado entero.
2. **Rotura en dos pasos.** Hace falta un par χ, χ' con T3R opuestos. Se decide, en este orden:
   (a) *¿sin masa tras el paso 1?* La matriz entre dobletes de SU(2)_R con X = +1/2 y −1/2, con los vevs de S, debe dejar al menos un χ' sin masa además de las tres familias: certificado a todo orden (vector entero, o todos los
   órdenes por programa entero), o masa por debajo de la escala de supercompañeras.
   (b) *¿qué fija v_R?* Tres respuestas posibles: **orden** (masa de orden k y cuártico de orden k' que dan v_R = M_s ε^((k−k')/2)); **raíz** (sin masa a ningún orden pero con término (χχ')² × vevs permitido de orden k', y entonces
   v_R² ≈ m_S M_s ε^(−k'), sin parámetro nuevo); **nada** (plano a todo orden: v_R se pone a mano). En los dos primeros casos se comprueba que el v_R que sale cae dentro de la ventana de las fuerzas para ε entre 0,05 y 0,5.
   (c) *Recuento.* **nada** cuenta una masa elegida. **orden** o **raíz** cuentan cero solo si caen en la ventana; si no, una.
   *Falla* si todo χ' gana masa mayor que la ventana de v_R en todos los S que cumplen 1.
3. **Top, Higgs y pares**, en un mismo S que cumpla 1 y 2.
   Top: acoplo cúbico Q uᶜ H_u, matriz de rango 1 en la dirección del H_u ligero (segunda familia en cero), con peso ≥ 0,3 en los estados ligeros. No comido: los únicos pares con carga del Modelo Estándar que se comen los vectores deben
   salir de χ, χ'. Si H_u y H_d, o uᶜ y dᶜ, van en el mismo multiplete de SU(2)_R se dice, con lo que implica.
   H_u: certificado exacto de que H_u L v₁…v_k no es neutro para ningún L (también el H_d de su mismo multiplete) y ningún k, con los vevs del paso 1. Los del paso 2 se miran aparte: o el mismo certificado los cubre, o se da el primer
   orden permitido y su tamaño; *falla* si ese μ pasa de la escala de supercompañeras en todos los S.
   Pares: rango completo por reglas con los vevs del paso 1 (o del 2, y entonces su masa se cuenta a la escala v_R). La búsqueda de S es un programa entero sobre todas las componentes; «no» vale solo si termina en imposible.
4. **Fuerzas a un lazo.** Datos y M_s de `a2cubed_rank_tests.py`. Dos umbrales: por debajo de v_R, el Modelo Estándar supersimétrico; por encima, SU(3) × SU(2) × SU(2)_R × U(1)_X con los dobletes completos, χ y χ' incluidos.
   El encaje es α_Y⁻¹ = combinación de α_R⁻¹ y α_X⁻¹ con niveles calculados de la red, no supuestos. Masas M_s ε^k por copia, ε común de 0,05 a 0,5. Supercompañeras a 10³, 10¹⁰ y 10¹² GeV. *Casa* si el fallo es ≤ 0,5 en 1/α.
   Se da la ventana de v_R y el menor número de masas elegidas (v_R incluida, según 2c). También el protón mediado por el vector: qué fermiones une y si viola número bariónico; si no puede, se dice por qué.
5. **Tabla contra el 28**, con el 28 recalculado con el mismo programa.

**Mejor que el 28** (26 pares, 1 + 1 masas): pasa 1 a 4 con supercompañeras a 10³ GeV, y necesita menos masas elegidas o ligeras, o las mismas con menos pares. Si para 10¹⁰ GeV cambia el orden, se dice.
Si gana en una cosa y pierde en otra, empate. No se miran F = 0 ni protón de dimensión 5; ningún resultado de aquí es un vacío.

# relations-13: declaración previa (borrador)

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9740 a R9759. Escrito antes de calcular ningún acoplo del top, ningún cociente de masas ni ninguna escala con los programas de esta tarea. Ya visto al escribir esto: la lista de términos de A5⁴D4 a 17, sus coeficientes, y que existen vacíos numéricos con F = 0 y D = 0; en uno de ellos los rangos de las matrices de masa son 6, 6 y 17 (tres familias y un par de Higgs). Ningún observable.

## Declarado A. ¿Hay una relación entre y_t/g, m_c/m_t y V_cb?

Sistema: A5⁴D4 a 17, k_Y = 11/3, terna (Q, u, H_u) de planos, W con todos los términos de 3 y 4 campos, coeficientes calculados, D = 0 para todos los generadores ocultos, orden árbol, escala de la cuerda. Número libre declarado: el tamaño de los vevs (K|v|).

- **Prueba A1.** En un vacío con residuo menor que 10⁻¹² y rangos (6, 6, 17), derivada de (y_t/g, m_c/m_t, |V_cb|) a lo largo de las direcciones planas (se mueve el punto y se vuelve a resolver F = D = 0, sin términos de primer orden solamente). Rango 3, con el menor valor singular mayor que 10⁻⁴ veces el mayor: **no existe ninguna igualdad f(y_t/g, m_c/m_t, V_cb) = 0**, ni sola ni con el tamaño de los vevs como coeficiente libre. Rango 2 o menos: hay relación, y se compara una sola vez con el intervalo de abajo.
- **Prueba A2 (desigualdad).** ¿Alcanza la clase la ventana y_t/g entre 0,4 y 0,78, m_c/m_t entre 0,0025 y 0,0036, |V_cb| entre 0,040 y 0,048 (valores a escala alta)? Si un vacío la alcanza, tampoco hay desigualdad que excluya los datos. Es un ajuste de tres números elegidos: no cuenta como acierto.
- **Reservados**, una sola evaluación en ese punto: m_u/m_c (0,002), m_s/m_b (0,019), m_d/m_s (0,05), |V_us| (0,225), |V_ub| (0,0037), m_b/m_t (0,006 a 0,02). Acierta quien quede dentro de un factor 2. Que salga bien uno de los seis se espera por azar.

## Declarado B. λ(M_s) ≥ 0, fuerzas e y_t ≤ g a la vez, sin supersimetría

Mismo Modelo Estándar a dos lazos, materia extra a un lazo y M_s = 5,27·10¹⁷ g GeV que en relations-12. Contenidos: todos los distintos de `nosusy_confine_survivors.json`, los de las cuatro cuerdas de relations-12 y el mejor de cargas enteras. Una masa libre por tipo, entre 1 TeV y M_s. Las fuerzas se juntan si fallan en menos de 0,4 en 1/α.

- **B1.** Para cada contenido: ¿hay masas con las tres condiciones? Mínimo y máximo de λ(M_s) sobre las masas que juntan las fuerzas. Un contenido queda excluido si el máximo es negativo; la cota es automática si el mínimo es positivo.
- **B2.** Para una sola pareja de cada tipo: masa por debajo de la cual λ(M_s) ≥ 0. Un tipo «no puede» si ni a 1 TeV llega.
- **B3.** Escala intermedia de vectores M_V, incógnita declarada: un U(1) de más que siente el Higgs, con acoplo g y parte r de su norma de carga. En M_V el salto es λ → λ + r g²/4 como mucho. Se da el r mínimo que hace λ(M_s) ≥ 0 en función de M_V, y si cabe en 0 ≤ r ≤ 3/2 − 1/(2k_Y).

Refuta la clase: un contenido con fuerzas juntas y λ(M_s) negativo para toda masa a más de 3 σ, sin vector intermedio.

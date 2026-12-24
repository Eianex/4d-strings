# Contenido 28 de a2cubed: las tres fuerzas a dos lazos

`opus-5.5-high`, tarea a2cubed-two-loops, 2026-12-24. Los R-ID son propuestas.

# Criterio de aceptación, escrito antes de calcular

Partida: 3d21d9d5, `local-a2cubed-thresholds` @ c855de88, `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ 7ac47218.
Palabras: x es 1/α de la cuerda; «fallo» es la mayor diferencia de 1/α entre lo que sube desde los datos y lo que pide la cuerda; «lazo» es el orden de la
aproximación cuántica. «Pareja» es un campo y su conjugado, que juntos admiten masa.

**Entradas** (abiertas hoy).

| dato | valor | fuente |
|---|---|---|
| α₃(M_Z) | 0,1180 ± 0,0009 | PDG 2026, tabla de constantes |
| sin²θ_W(M_Z), MS | 0,23122 ± 0,00006 | PDG 2026, ídem |
| M_t (polo) | 172,60 ± 0,27 GeV, más ± 0,5 por su definición | PDG 2026, revisión electrodébil, ec. 10.37 |
| M_W, M_Z | 80,3625(77), 91,1879(20) GeV | PDG 2026 |
| g₂, g_Y, g₃, y_t en μ = M_t | ecs. 57–60 de arXiv:1307.3536 con los valores de arriba | Buttazzo y otros |
| M_s = 5,27·10¹⁷ GeV · g_st, esquema DR | hep-th/9205070 | Kaplunovsky |

**Ecuación.** 1/α_a(M_s) en DR = k_a x + Δ_a/4π, con k = (2, 2, 10/3) y Δ_a de `a2cubed_thresholds.json`. Se sube con dos lazos desde M_t. Cada campo entra como escalón
en su masa. En la escala de supercompañeras: MS → DR, 1/α_a baja C_a/12π, y_t se divide por sen β y se corrige con 1 − α₃/3π. Yukawas del top, del bottom y del tau; tan β = 10.
Fuera: Yukawas de los campos extra, fuerzas ocultas y tres lazos; se estima su tamaño.

**Masas y límites**, los mismos de la prueba a un lazo. Seis masas libres: supercompañeras (una), sextete, pares d, triplete débil, pares L, pares e; más x. Variante C, la que decide:
color extra ≥ 10¹⁶ GeV, resto ≥ 1 TeV, supercompañeras entre 2,5 TeV y 10¹² GeV, ninguna masa por encima de M_s. Se dan también A (todo ≥ 1 TeV) y B (color ≥ 2,5 TeV).

## Controles. Si falla uno, no hay veredicto

1. Coeficientes de dos lazos del MSSM iguales a la ec. 4.5 de hep-ph/9311340, y los del Modelo Estándar a los conocidos. Los del contenido 28, por dos fórmulas
   (campo a campo sin supersimetría; fórmula supersimétrica sobre la lista exacta de campos): iguales a 10⁻⁹.
2. Caso publicado del Modelo Estándar: g₂, g₃, g₁ e y_t en 1,22·10¹⁹ GeV de la ec. 61 de 1307.3536 (tres lazos allí): diferencia ≤ 1 % en los g y ≤ 2 % en y_t.
3. Caso publicado con materia extra: escala donde α₁ = α₂ en arXiv:0910.2732 (tres lazos): 2,4·10¹⁶ (MSSM), 2,65·10¹⁶ (con 5 + 5̄) y 8,3·10¹⁶ GeV (con 10 + 10̄). Tolerancia 10 %, 10 % y 25 %.
4. Dos integraciones independientes (código, coeficientes e integrador distintos): ≤ 10⁻³ en 1/α en todo vértice publicado.
5. A un lazo y con las entradas viejas se recupera la ventana 10,02–10,45 (± 0,01).
6. Los extremos de la ventana, por programas lineales sucesivos y por otro optimizador no lineal con salidas al azar: ≤ 0,02 en x y ≤ 0,05 en log₁₀ M.

## Preguntas y decisiones

* **Sobrevive** si hay un punto con fallo ≤ 10⁻³ en la variante C con las entradas centrales. Si no, se da el fallo mínimo y qué límite habría que relajar, y cuánto.
* **Anchura**: extremos de x y de cada masa sobre todo el conjunto exacto, y fracción de la caja de logaritmos con fallo ≤ 0,5.
* **Sobrevive con holgura** si la ventana sigue abierta en cada una de estas variaciones, una a una: α₃ ± 2σ; M_t ± 0,6 GeV; tan β = 2 y 50; sin Yukawas; espectro de supercompañeras.
* **Supercompañeras**: (i) nueve masas distintas, con cocientes al azar uniformes en logaritmo entre 1/3 y 3 (300 sorteos, semilla 6810), coloreadas ≥ 2,5 TeV y las demás ≥ 1 TeV;
  (ii) nueve masas libres entre 1 y 10 TeV.
* **Copias**: masas propias para los 9 d, 8 L y 7 e. Qué masa puede tener una sola copia, y cuánto mueve el reparto a media geométrica fija.
* **Recuento honesto**: masas libres frente a los tres datos. Contenidos inventados, 1000 por lista, semilla 6810, umbrales del 28, misma prueba C a dos lazos:
  lista I, los cinco tipos del 28 con d, L, e entre 0 y 12, sextetes 0 o 1, tripletes débiles 0 a 2; lista II, además Q y u entre 0 y 3 y octetes 0 a 2.
  Se da la fracción que encaja exacta y con fallo ≤ 0,5. Aparte, la prueba de `orbit0-forces` (una sola masa común, supercompañeras a 2 TeV, fallo ≤ 2) para el 28 y para las dos listas.
  «Especial» si encaja menos del 10 % de la lista I.
* **Acoplo seguro**: g_st ≤ 1,5 en la ventana, |Δ/4π| ≤ 10 % del nivel árbol y ninguna α mayor de 0,3 por debajo de M_s.
* **Contenidos 26 y 66**: lo mismo, más corto. Contenido exacto y umbrales de `a2cubed_thresholds_scan.json`. El 66 tiene cuatro vectores extra con carga (un doblete L y su conjugado):
  al hacerse pesados en M_s se comen una pareja L, así que uso 11 pares L y no 12, y digo qué cambia con 12.

Nada de qué masas da un vacío (a2cubed-flat) ni de ordenar los demás modelos (a2cubed-rank).

## Añadido antes de calcular: supercompañeras pesadas (pregunta del hilo principal, por los operadores del protón de `a2cubed-28`)

**Pregunta.** ¿Hay ajuste a dos lazos con una escala de supercompañeras m_S ≥ 10⁹ GeV? Debajo de m_S, Modelo Estándar a dos lazos.

* Curva: fallo mínimo con m_S fija en 10³, 10³·⁵, 10⁴, …, 10¹³ GeV; nueve supercompañeras y el segundo Higgs en m_S. Masas libres de los cinco tipos, entre su suelo y M_s.
* Si un par pesa menos que m_S, su fermión entra en su masa M y sus escalares en m_S.
* Suelos: (C) color ≥ 10¹⁶; (D) d ≥ 10¹⁶ y sextete ≥ 2,5 TeV; (E) d ≥ 10¹⁵ y sextete ≥ 2,5 TeV; (B) color ≥ 2,5 TeV. L, e y triplete ≥ 1 TeV. «Hay ventana» si el fallo es ≤ 10⁻³; se da también ≤ 0,5.
* Una masa por copia y una por tipo: se mira si cambia la existencia, y el menor número de copias bajadas en m_S = 10⁹, 10¹⁰ y 10¹¹ GeV.
* Órdenes de masa (parcial, de `a2cubed-28`): d 4, L 4, e 3, sextete 3, triplete 5. Masa = c M_s ε^k, un ε común entre 0,05 y 1: (i) c = 1; (ii) c por tipo entre 1/3 y 3. Mismos suelos.
* y_t(M_s) = 1,12 g (parcial), con g = g₂(M_s) y también con g = g_st: tan β sale de ahí, entre 1 y 50. Se recalcula el fallo.
* Higgs, aparte: λ(m_S) en el Modelo Estándar (V = λ|H|⁴), que debe estar entre 0 y (g₂² + g_Y²)/8, y se compara con ese valor por cos²2β con el tan β anterior.
  Control: λ(1,22·10¹⁹) = −0,0143 ± 0,003 de la ec. 61 de 1307.3536. Se da el efecto de M_t ± 0,6 GeV.

**Segundo añadido antes de calcular** (afirmaciones de `a2cubed-28-challenge` @ a5ea5d0a, un lazo). m_S de 10⁹ a 10¹³ GeV cada media década; g_st ≤ 1,5; d ≥ 10¹⁶ o ≥ 10¹⁵ GeV,
sextete ≥ 2,5 TeV, triplete ≥ 1 TeV. (a) Solo dos copias ligeras, sextete y triplete, y lo demás en M_s. (b) Toda copia en M_s v^k o por debajo, con sus órdenes totales
(d 22 para 9 copias, L 17 para 8, e 14 para 7, sextete 3, triplete 5): para cada m_S, el menor v con fallo ≤ 10⁻³; y para v = 0,2; 0,25; 0,3; 0,4, qué m_S encajan y con qué masas.

## Respuesta adelantada (m_S = 10¹¹–10¹² GeV)

Los encajes con solo sextete y triplete ligeros acaban entre 3·10⁹ y 10¹⁰ GeV. Con masas ≤ M_s v^k el menor v es 0,45 (10¹¹), 0,53 (3·10¹¹) y 0,62 (10¹² GeV), con sextete y triplete en
su suelo. La diferencia con `a2cubed-28-challenge` no es el segundo lazo: allí los escalares de un par más ligero que m_S van a la masa de su fermión. Aquí van a m_S. *Numerical.*

## Tercer añadido, antes de calcular: ¿qué m_S sale de m_t y m_h?

**Regla.** Dos incógnitas, m_S y tan β; dos datos, m_t y m_h.
1. En M_s, y_t = 2^(1/6) g₂ cos θ, con θ = 0 si el H_u ligero es solo el del top. **Normalización comprobada en su informe:** es 2^(1/6) g con g = g_st/√2 la fuerza de nivel 2;
   en función de g_st es 2^(−1/3) g_st = 0,79 g_st, no 1,12 g_st.
2. Se baja a dos lazos en las fuerzas y uno en los Yukawas, con los pares extra en las masas de los encajes de esta tarea, hasta m_S. Allí y_t(ME) = y_t sen β. Debajo, dos lazos. Salida: tan β(m_S).
3. λ(m_S) del Modelo Estándar (dos lazos, partida NNLO) = (g₂² + g_Y²)/8 · cos²2β + umbral a un lazo de supercompañeras iguales a m_S, ecs. 8–11 de arXiv:1407.4081 sin los términos
   proporcionales a λ. La mezcla de stops entra por X̂ = X̃(1 − X̃/12), entre 0 y 3.

**Entradas y errores.** α₃ ± 0,0009; M_t ± 0,6 GeV; M_h = 125,20 ± 0,11 GeV; X̂ entre 0 y 3; y_t en M_s ± 1 %. tan β entre 0,3 y 50. m_S entre 10⁷ y 10¹³ GeV.
**Encajes usados.** (a) sextete y triplete ligeros y lo demás en M_s, en su punto de menor fallo; (b) todos los vértices de la ventana con d ≥ 10¹⁶, sextete libre y g_st ≤ 1,5.
**Decisión.** «Compatible con el protón» si el intervalo de m_S, con todos los errores a la vez, toca 2·10¹¹–2·10¹² GeV. Si hay θ, solo cota.
**Caso general** (tan β libre, sin usar y_t): qué m_S permite m_h para cada tan β.

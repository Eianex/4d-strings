# ¿Hay un giro geométrico exacto con W → −W en la clase a2cubed?

`opus-5.5-high`, tarea plane-exchange, 2026-12-25. IDs propuestos R7380-R7389.

# Criterio de aceptación, escrito y subido antes de calcular

**Qué cuenta como simetría.** Un automorfismo g = (g_L; g_R) de la red (22,6) que cumple a la vez:
1. g_R es un giro del toro derecho A₂³ que manda el grupo del orbifold en sí mismo y conserva la supercarga salvo una fase;
2. g_L es un automorfismo de L con la acción sobre L*/L que exige g_R;
3. g conjuga θ = (ν, h) en θ y φ = (1, s) en φ o φ⁻¹, salvo traslaciones y elementos del grupo gauge;
4. la torsión del modelo va a sí misma;
5. g actúa sobre SU(3) × SU(2) × U(1)_Y por un elemento interior: conserva Y y no conjuga el color.

W → −W se lee en la fase de la forma dz₁dz₂dz₃. Las raíces cúbicas de W ya se conocen y no cuentan.

**Orden del trabajo.**
- A mano: todos los g_R posibles, sus fases de W, y la condición 2 en cada una de las clases (red, ν).
- Prueba exacta: condiciones 2 y 3 en **todas** las definiciones publicadas (78 + 91 + 25, y la segunda lista de wide-2). Aritmética entera, sin tolerancia.
- **Control positivo obligatorio antes de creer un «no»:** un modelo con el intercambio puesto por construcción debe dar «sí» en la prueba exacta
  y «0 campos sin imagen» en la prueba del espectro de mu-nogo-check. Y un modelo vecino, con el desplazamiento cambiado, debe dar «no».
- Segundo método: la prueba del espectro, repetida en los 27 contenidos con lista de campos. No puede contradecir a la exacta.

**Decisiones.**
- «No» en un modelo: ningún g con determinante −1 cumple 2 y 3. Eso basta; 4 y 5 solo se miran si 2 y 3 se cumplen.
- «Sí» en un modelo: se cumplen las cinco. Entonces se calcula la acción sobre los campos, H_u + H_d = 4w, los operadores y un punto con D = 0 con
  todos los generadores ocultos.
- Si no hay ninguno: se busca un obstáculo. «Obstrucción» solo si hay prueba; si no, «los modelos conocidos no son simétricos», con la condición
  exacta sobre (h, s) y el recuento de clases simétricas por caso.
- Las otras familias (Z₃ × Z₆, det 192): solo a mano, marcado como tal.

No se buscan modelos nuevos, ni vacíos por caminos. Los modelos simétricos construidos como control no son candidatos.

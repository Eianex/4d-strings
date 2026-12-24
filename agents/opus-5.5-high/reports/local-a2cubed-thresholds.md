# Criterio de aceptación, escrito antes de calcular

`opus-5.5-high`, tarea a2cubed-thresholds, 2026-12-24. Partida: 3d21d9d5, `local-a2cubed` @ 6e431967, `local-a2cubed-check` @ ef3defe5.

**Modelos.** Contenidos 28, 2 y 7 de `a2cubed_definitions.json`, con los planos, la elevación y la torsión del motor de `a2cubed-check`
(las del espectro confirmado). Niveles (2, 2, 10/3).

**Fórmula** (hep-th/9205070, como en `local-z3xz6-thresholds.md`). 1/α_a(μ) = k_a x + (b_a/2π) ln(M_s/μ) + Δ_a/4π, x = 1/α de la cuerda,
M_s = 5,27·10¹⁷ GeV √(4π/x), Δ_a = ∫ d²τ/τ₂ (B_a − b_a), Q² → Q² − k/(8πτ₂).

## Controles. Si falla uno, no doy umbrales

1. Parte sin masa de B_a menos el b_a del espectro confirmado, en color, débil, Y, SU(2) oculto y U(1) ocultos: ≤ 10⁻⁶.
2. τ₂B_a invariante bajo T y S, cada familia de sectores (N = 1 y cada plano fijo) aparte: error relativo ≤ 10⁻⁸.
3. Dos mallas y dos cortes: cambio de Δ_a/k_a ≤ 10⁻⁵.
4. Caso Z₃ con encaje estándar: el mismo integrador debe dar b = 72, 72, −90 y Δ₃ − Δ₈ = 11 (dos cifras impresas).

## Fórmula cerrada

Se mide el espacio que generan las funciones de los movimientos derechos y se deduce de él qué datos fijan Δ_a. Se acepta si reproduce Δ_a/k_a
a ≤ 10⁻⁶ en todas las direcciones de al menos tres modelos con coeficientes que no se ajustan a esos modelos, o que se ajustan en unos y se
prueban en otros. Si hacen falta datos además de b_a y k_a, se dice cuáles y si se pueden contar sin la función de partición. Lo mismo para la
regla quirales–vectores: se da solo si se cumple en los tres, y se busca su excepción.

## Fuerzas

Las mismas masas libres y límites que `local-a2cubed.md` (`a2cubed_forces.py`, variantes A, B y C, una masa de supercompañeras, un lazo). Primero se
reproduce sin umbrales la ventana 9,45–9,9. Después, con Δ_a: ventana de x con fallo 0, menor fallo, y ventana con fallo ≤ 0,5 en los dos casos.
«Se ensancha», «se mueve» o «se cierra» se dice comparando los extremos con la misma malla de x (0,05). Los umbrales **cambian la conclusión** si
la ventana C del 28 desaparece, o si la de 2 o la de 7 aparece.

IDs: R6670–R6679. Nada de vacíos ni de masas de vacíos (a2cubed-flat).

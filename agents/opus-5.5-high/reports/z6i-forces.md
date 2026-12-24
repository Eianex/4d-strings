# ¿Salen las tres fuerzas en la clase Z6-I sin supersimetría?

Tarea `z6i-forces`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-yukawa-orders.md`.

## Reglas, escritas y subidas antes de calcular

**Entrada.** M_Z: 1/α = 127,93, sen²θ_W = 0,23122, α₃ = 0,118. Niveles (2, 2, 10/3). M_s = 5,27·10¹⁷ GeV × g_st con g_st² = 2 g² (R6128, `top-s5c`). Sin superpartículas. Hasta 1 TeV, solo el Modelo Estándar con un Higgs.

**Tipos.** Fermiones: pares Q, u, d, L, e, (3,2) de Y = 5/6; tripletes débiles T, octetes O, y todo otro multiplete cargado que salga. Escalares por tipo. Bosones de fuerza pesados con carga del Modelo Estándar. Cada masa está entre 1 TeV y M_s.

**Mismatch.** D₂ = 1/α₁ − 1/α₂ y D₃ = 1/α₁ − 1/α₃ en M_s. Un ajuste exige las dos a cero.

| prueba | falla si |
|---|---|
| A. Imposibilidad dura | con una masa libre por **cada copia**, escalares incluidos, no hay solución a un lazo ni con ±1 de tolerancia en D₂ y D₃ (diez veces el umbral de S5c) |
| B. Sin escalares ligeros | lo mismo, con todos los escalares en M_s salvo un Higgs. Es el caso natural sin supersimetría |
| C. Una masa por tipo | lo mismo que B, con todas las copias de un tipo a la misma masa. Si B pasa y C no, el modelo exige repartir masas dentro de pares con cargas iguales |
| D. Un número | cada masa vale εⁿ M_s, con n el orden de la tabla de masas y un solo ε. Un número libre y dos datos. Pasa si algún ε da \|D₂\| y \|D₃\| ≤ 2. Es heurística: los órdenes son cotas inferiores y los coeficientes se toman 1 |
| E. Fuerza | 1/α_a < 2 en algún punto por debajo de M_s. Se mira en las soluciones y, aparte, con todos los pares a 1 TeV |

**Cuenta honesta.** Datos: dos (D₂ y D₃), porque g_st absorbe el tercero. Un ajuste con dos masas libres o más no es una predicción. Lo que cuenta: imposibilidades, número mínimo de multipletes por debajo de M_s/10, y la prueba D.

**Umbrales.** Δ_a = ∫ d²τ/τ₂ (B_a − b_a), con Q² → Q² − k/4πτ₂. Se separa lo que es proporcional a k (universal: lo absorbe g_st) de lo que no. Controles que deben cumplirse antes de usar un número:

1. b_a del término constante de B_a igual al del espectro sin masa, error ≤ 10⁻⁶.
2. B_a invariante bajo τ → τ+1 y τ → −1/τ, error relativo ≤ 10⁻⁸.
3. dos mallas y dos cortes, diferencias ≤ 10⁻⁴.
4. el integrador da −8π para J y π/3 para 1.
5. el padre con supersimetría da energía de vacío cero.

Taquiones: si queda alguno con nivel igualado en cualquier sector, la integral diverge y no se da número. Los no físicos (q⁻¹ y similares) se anulan al integrar en τ₁ por encima de τ₂ = 1.

**Efecto.** δ_a = (Δ_a/k_a)/2π. El umbral *cambia la conclusión* si mueve D₂ o D₃ más de 1; si no, solo corrige las masas.

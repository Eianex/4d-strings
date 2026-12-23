# Umbrales de la cuerda de S5c: método y convenciones, fijados antes de comparar

Tarea `thresholds-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. **Esta primera versión se guarda antes de calcular ningún número.**

## Convenciones

* Fórmula de Kaplunovsky (hep-th/9205070, con la errata hep-th/9205068):
  16π²/g_a²(μ) = k_a 16π²/g² + b_a ln(M_s²/μ²) + Δ_a, Δ_a = ∫_F d²τ/τ₂ (B_a − b_a), M_s = 5,27·10¹⁷ g GeV, esquema DR-barra.
* b_a = −11/3 V + 2/3 F + 1/3 S, con índice 1/2 para el triplete: negativo para el color del Modelo Estándar.
* B_a = −2 str(Q_a² χ² q^H q̄^H̄). En una cuerda con supersimetría N = 1, str Q²/12 = 0.
* Niveles (2, 2, 10/3) para color, débil e Y. Con α₁ = (5/3) α_Y, **1/α_i(M_s) = común + δ_i, δ_i = (Δ_i/k_i)/(2π)**. Así un Δ₃/k₃ − Δ₂/k₂ negativo baja 1/α₃.
* Q_a²/k_a = (v_a·p)²/2, con v_a unitario. La parte universal es la que no distingue el grupo: se calcula con (v_a·p)²/2 − 1/(8πτ₂) para comprobar la invariancia modular de cada B_a, y se separa. Se absorbe en g, como hace Kaplunovsky. En la comparación solo entran las diferencias.

## Método

1. S5c es el orbifold Z6-II de la red vecina Γ_δ. Los 35 pares (a, b) forman tres órbitas de SL(2, Z): N = 1 (24 pares), θ² (8) y θ³ (3).
2. Las sumas sobre la red fija se hacen exactas, con productos de funciones theta de una variable sobre un marco ortogonal.
3. Los módulos del plano 3 solo entran en la órbita θ², como un boost de la red (8, 2).
4. Se resta en cada punto el b_a de los estados sin masa **de ese punto**.

## Comprobaciones decididas de antemano

* b_a del término constante contra b_a del espectro.
* B_a(−1/τ) = B_a(τ), para cada fuerza por separado.
* Orbifold Z3 con encaje estándar: b = −90 y 72, B₃ = B₆ y Δ₃ − Δ₈ ≈ 11 (hep-th/9205070).
* Fórmula de Dixon, Kaplunovsky y Louis para un toro (2, 2).

## Comparación decidida de antemano

1. Punto racional, sin ningún número libre: m_S sale de α₁ = α₂ y se lee α₃(M_Z).
2. Puntos genéricos del lugar del Higgs ligero con |z| ≤ 0,3, y el toro del plano 3 grande.
3. Los campos con masa por los vevs, aparte.
4. El caso de superpartículas a 1 TeV, con la masa de los adjuntos ajustada.

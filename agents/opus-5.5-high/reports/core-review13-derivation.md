# core-review13: derivación propia, escrita antes de abrir las pruebas

*Leído hasta aquí de core-timelike2: la página del propietario, 1.1 (hipótesis), 1.2 (dos hechos), sección 2 (premisas) y los títulos de la sección 8. No leídas: 1.3, 1.4, 1.5, 1.6.*

Notación: Q operación que identifica estados; reglas φ_i de peso w_i; fantasmas c^i (peso 1 − w_i) y b_i (peso w_i).

**D1. Coste.** Fundamental de fantasmas: −1 por T; +1/2 por cada G con modos semienteros (e^{−φ}, peso 1/2); 0 por peso 1 y 1/2. Coste 1 − n/2. A p² = 0 el estado en M tiene ese peso. Un índice pide peso ≥ 1/2. Luego n ≥ 2 no tiene vector sin masa, *a ningún nivel*: masa nula fija el nivel.
- Pide que G sea fermiónica: de peso 3/2 bosónica (bc 3/2) el coste SUBE 1/2. La positividad de T1 lo da (espín-estadística). Hay que decirlo.
- Otra periodicidad: si el gravitón cambiara la de una G, su emisión no podría dejar el estado igual. T4 lo excluye.
- Dos tiempos, n = 2: el escalar de la cuerda N = 2 en 2 + 2 ES un gravitón autodual con polarización (I·q)_μ. Cuela porque la regla lleva I_{μν}. Lo que lo excluye es «reglas sin índices», no el recuento de tiempos.

**D2. n = 0.** S^{0i}₋₁|p⟩: L₁ da S₀|p⟩ = 0; Φ y η conmutan con S. Norma −k. Se llega con S₋₁ (u·J₁). Luego k = 0 y S = 0.
- D = 4: so(4) admite dos niveles (izquierdo y derecho). El término extra es ε^{0i0i} = 0: no cambia la norma. Euclídeo positivo da |extra| ≤ k. Cubierto.

**D3. G.** Escalar de Poincaré (también sin X desnuda): G = V·J + G_M. V libre, norma a. V = 0 no puede dar J desde U en M. Polo simple de GG: JJ da λ = 2a. Lineal en J: J_μE^μ, con E^μ = V^μ₍₀₎G_M. Los productos de reglas solo aportan ηG, o sea E^μ = cηV^μ. Pero V^ν₍₀₎V^μ₍₀₎G_M es antisimétrico y V^ν₍₀₎(ηV^μ) = −a η^{μν}η es simétrico: c = 0. En D = 3 esto también mata ε ψψψ y ψ·S′.

**D4. Estado.** S = ψψ + S′. J₁ᵘ G₋₁/₂ e·U|p⟩ = ψ₁/₂ᵘ e·U|p⟩ = a|p⟩. S′₁G₋₃/₂|p⟩ = χ₋₁/₂|p⟩, χ = S′₁G′. Cerrado, norma ≤ 0. Φ₀χ = 0 porque Φ₀G no puede contener G (rotación real de una sola cosa) y S₁ mata ηΦ, ηηη.

**D5.** χ = 0 y S′₀G′ = 0: S′ conmuta con G′, luego con G′G′ = 2aT′ + productos de Φ, η, y S′ conmuta con Φ y η. Luego conmuta con T′: S′ = 0, k = 1.

**D6. Reglas de peso 1/2 y 1, SIN suponer cierre lineal.** Q tiene peso 1 y número 1. Un término con n+1 fantasmas c, n antifantasmas b y materia de peso w con d derivadas cumple Σw(c) − Σw(b) = n + w + d. En Q², todo término sin b ni materia sale de dos términos m, n con todos los b contraídos: Σw de los dos c que quedan = m + n + (w + d)₁ + (w + d)₂.
- c^ηc^η: suma 1. Un término n = 0 es c^iφ_i y aporta w_i ≥ 1/2. Solo cabe m = n = 0: el coeficiente es la norma de η. Q² = 0 pide η = 0.
- c^a∂c^b de peso 1: suma 2. Sin η solo caben (0,0), que da el nivel κ_ab, y (1,1) con constantes, que da la traza de Φ₀ sobre las reglas: positiva sobre Φ (fantasmas fermiónicos), negativa sobre G. Con n ≤ 1 no hay giro posible de G. κ + (≥ 0) = 0 pide Φ = 0.
- Control: N = 2, c = 6: κ = c/3 = 2, dos G de carga ±1 aportan −2. Suma 0.
Luego con n ≤ 1 NO hay reglas de peso 1/2 ni 1, con cierre lineal o no.

**D7. Gravitón blando.** T2 pone S^{μν} local como premisa y T4 usa momento cero covariante. No veo aún uso del camino A de core-local. Duda: en D = 3 no hay polarización sin traza (D − 2 = 1): la premisa 2 no da T4. «Basta D ≥ 3» sospechoso.

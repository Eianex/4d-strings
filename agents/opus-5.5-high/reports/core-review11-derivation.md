# core-review11: derivación propia, hecha antes de abrir core-spinrule

Notación, un lado: α⁺, α⁻ = dos direcciones del espacio; L_n = energía total del lado (contenido C, coste a, el
estado sin masa tiene L₀ = a); J = espín propio, corriente de peso 1 y nivel k (J_n J_-n ~ k n; el vector tiene J = ±1).
Λ = parte del impulso que no depende del centro de masas (p⁺ M^{i-}), a momento transverso cero.

**Forma general.** Λ^i = E^i + ∮W^i. E^i = Σ_{n≠0} (1/n) α^i_-n L_n viene de x⁻, y W es una densidad de peso 2 y helicidad ±1:
W⁺ = P α⁺ + c α⁻ C⁺⁺ + S⁺, con P = -iJ + A (A = corriente neutra cualquiera), S⁺ sin α. Términos ααw: w tendría
peso 0 y carga, imposible con un solo vacío. El cierre pide [Λ¹, Λ²] = 2i (L₀ - a)(espín).

1. **Términos α⁺α⁻ puros.** n (2 - C/12 - |P|²) + (1/n)(C/12 - 2a) = 0 para todo n. Con |P|² = k + κ, κ ≥ 0 el nivel de A:
   C = 24 a y **2a + k + κ = 2**. La regla sin κ NO es general.
2. **Contraejemplo a la regla sin κ.** k = 0, S = 0, A libre con κ = 1, C = 12, a = 1/2: cierra (los términos lineales en
   A se anulan por antisimetría). A hace de tercera componente de un vector de SO(3) en los niveles con masa. Programa exacto:
   `scripts/core_review11.py`. No tiene gravitón: α_-1 cuesta 1 > 1/2.
3. **C⁺⁺ queda fuera:** el término α⁺α⁺C⁻⁻ recibe +1 de E y -2 de la carga de J, no se anula. Luego c = 0.
4. **Helicidad.** Todo estado de carga s pesa al menos s²/(2k). Con m osciladores: m + s²/(2k) ≤ a = (2 - k - κ)/2.
   m = 0: s² ≤ k (2 - k - κ) ≤ 1, igualdad solo k = 1, κ = 0. m = 1: solo k = κ = 0. Por tanto **cada lado lleva como mucho
   helicidad 1**; el gravitón (2) es 1 + 1 y nada más: ni 2 + 0 ni 3/2 + 1/2. Además el lado queda en (1, 0, 24) o (1/2, 1, 12),
   y κ = 0 sale del gravitón, no del cierre.
5. **Supercorriente, k = 1, C = 12.** J = i∂H; S⁻ = e^{-iH} × (neutro), y lo neutro pesa 3/2 (G) o 1/2 (χ, con una derivada).
   Términos lineales en α: (1/n)[L_n, S⁻₀] = -[J_n, S⁻₀] para n ≠ 0. Con χ solo hay una carga módulo derivada total,
   Σ r ψ_r χ_-r: izquierda Σ (r + n/2) ψ_{r+n}χ_-r, derecha Σ r ψ_{r+n}χ_-r. No coinciden: **χ fuera, sin usar el gravitón**.
   La derivada total no cambia la carga.
6. **G es supercorriente.** [S⁺, S⁻] debe dar -2∮J T' más J³: en G(z)G†(0) ~ N/z³ + O₁/z² + O₂/z + O₃, J²O₁ obliga a O₁ = 0,
   J O₂ a O₂ = 2T', J³ a N = 6 = 2c'/3 (c' = 9 = 12 - 2 - 1), y O₃ sin parte antisimétrica. Si G = G₁ + iG₂, esa parte
   es :G₁G₂: = 0, y con normas positivas G₂ es proporcional a G₁ (una fase). Queda G G ~ 6/z³ + 2T'/z: supersimetría de superficie.
Hipótesis: densidad local de peso 2 en cada lado; espín propio como corriente; normas positivas; un vacío; D = 4 en 3 a 6.

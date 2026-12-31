# build-loop20: ¿aguanta D20 su primera corrección cuántica?

*En curso. La sección A se escribe y se sube antes de calcular nada.*

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18235 a R18249 y R18290 a R18299, solo propuestas. Un autor, sin lector, un lazo.

## A. A mano, antes de calcular

### A1. Qué se puede calcular exactamente

En el punto sin campos encendidos, D20 es una red. El giro (1,1,2)/6 equivale a un desplazamiento ρ/6 de la red E6 de la derecha. Entonces toda la cuerda es una suma sobre estados con dos vectores: λ a la izquierda (22 números) y Λ a la derecha (6 de E6 y 4 de los fermiones). `symbolic`

- **Energía del vacío.** Z(τ) = τ₂⁻¹ η⁻²⁴ η̄⁻¹² Σ ± q^(λ²/2) q̄^(Λ²/2), con signo − para los fermiones. I = ∫ d²τ/τ₂² Z sobre la región fundamental. V = −(M_s/2π)⁴ I/2, con M_s² = 1/α'.
- **Control 1:** Z(−1/τ) = Z(τ) = Z(τ + 1).
- **Control 2:** para τ₂ grande, τ₂ Z tiende a bosones menos fermiones sin masa. Bosones: 764 escalares + 2 · (78 + 22) vectores + 4 (gravitón, dilatón, axión) = 968. Fermiones: 2 · 444 = 888. **Tiene que salir +80.**
- **Control 3:** sin la división, Z = 0.

### A2. La masa de los escalares

Un escalar es e^(ip·X) a la izquierda, con p² = 2, y una suma Σ c_P e^(iP·Y) a la derecha, con P² = 2 y Σ|c_P|² = 1. Esto vale también para los escalares *girados*, porque el giro es un desplazamiento. *No hacen falta correladores nuevos.*

La masa es la segunda derivada de V al encender el campo. Con φ = M_P ε:

    m² = − g² M_s² ÷ (128 π⁴) · I'',     I'' = ∫ d²τ/τ₂² · (τ₂/π²) ∫ d²z ⟨O(z) O*(0)⟩

El correlador es |θ₁'(0)/θ₁(z)|⁴ por la misma suma, con el factor e^(2πi(z p·λ − z̄ P·Λ)). La divergencia 1/|z|⁴ se quita por continuación analítica: ∫|℘ + Ĝ₂|² = −π²/τ₂. He comprobado a mano que esta regla da la derivada exacta cuando el campo es un simple cambio de radio. `symbolic`

Queda un término de contacto, de los dos trozos k·ψ. Es −4π³ ⟨p·λ (K,r)·Λ⟩, con (K,r) el vector de la derecha del escalar. Es el término D de una U(1) anómala.

**Control 4, el decisivo:** en la cuerda con supercompañeras la suma de todo tiene que ser proporcional a la carga del escalar bajo la U(1) anómala, y a nada más.

### A3. Universal o no

En teoría de campos, m² = (Λ²/16π²) · (3 g² C + acoplamientos entre escalares − 2 y²). La parte de g² depende solo de la representación. La parte de y² depende del escalar. *Aquí el número exacto las contiene todas, con el corte que pone la cuerda.*

**Tamaño.** g² = 4π/34 = 0,37, luego g²/16π² = 2 · 10⁻³. Entonces |m| es unas pocas centésimas de M_s: de 10¹⁶ a 3 · 10¹⁶ GeV. *Espero que los escalares no pesen en la cuerda sino 20 a 50 veces menos.*

### A4. Qué cambia al encender los 48

- Las masas de A2 valen en el punto vacío. Con los 48 encendidos la red ya no es una red, y no hay fórmula exacta.
- Un escalar de color puede recibir masa a nivel árbol de los campos encendidos. Los que vienen del sector sin signo heredan el potencial de la cuerda con supercompañeras, que es una suma de cuadrados: *esa parte es siempre positiva o cero*. Con x ≈ 0,6 vale cerca de M_s² y gana a un lazo.
- Mueren solo los que no la reciben. **Regla puesta ahora: D20 muere si un escalar de color tiene m² < 0 a un lazo y ningún producto de campos encendidos puede darle masa a nivel árbol.** Un (6,1,1) negativo en el punto vacío, sin más, no la mata: dice que el punto vacío no es el bueno.

### A5. La elección de los 48

La regla de orden tres elige 48 escalares de los 124 neutros. Si el lazo la explica, los 48 deben tener m² negativa, y los otros positiva. *No lo espero: el lazo depende de la representación y no sabe nada de una regla de orden tres.* Si salen signos mezclados, la regla sigue siendo una elección.


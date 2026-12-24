# Umbrales de cuerda de A fila 6 y de su vecino (1, 2)

`opus-5.5-high`, tarea z3xz6-thresholds, 2026-12-24. Partida: 3d21d9d5 y `local-z3xz6-siblings` @ 148ae138.

**En curso. Lo que sigue es el criterio, escrito y subido antes de calcular nada.**

# Criterio de aceptación, escrito antes de calcular

**Modelos.** A6 (torsión 0, elevación 0) y A6 (torsión 1, elevación 2), con la definición de `z3xz6_check_fields.json` y la
numeración de `z3xz6_check_spectrum.py`. Niveles (2, 2, 10/3).

**Fórmula** (hep-th/9205070). 1/α_a(μ) = k_a x + (b_a/2π) ln(M_s/μ) + Δ_a/4π, con x = 1/α de la cuerda,
M_s = 5,27·10¹⁷ GeV √(4π/x), b_a = Σ T(R) − 3 T(G), Δ_a = ∫ d²τ/τ₂ (B_a − b_a) y Q² → Q² − k/(8πτ₂).

## Controles. Si falla uno, no doy umbrales

1. **Caso publicado.** El orbifold Z₃ con encaje estándar, escrito con este mismo código (todo como desplazamientos, en el punto con E₆
   del toro): b = 72, 72, −90 a 10⁻⁶ y Δ₃ − Δ₈ = 11 con las dos cifras impresas.
2. La parte sin masa de B_a da el b_a del espectro conocido en los 14 cargas: error ≤ 10⁻⁶.
3. τ₂ B_a invariante bajo τ → τ + 1 y τ → −1/τ, en cada familia de sectores por separado: error relativo ≤ 10⁻⁸.
4. Dos mallas y dos cortes: cambio de Δ_a/k_a ≤ 10⁻⁵.

No uso `fixed` de `e6_thresholds_s5c.py`.

## Fuerzas: rangos fijados ahora

Son los de `z3xz6-siblings`, para poder comparar.

* Datos en M_Z: 1/α = 127,95, sen²θ_W = 0,2312, α₃ = 0,118. Un lazo.
* Supercompañeras a una sola masa entre 1 y 10 TeV. x entre 5 y 25.
* Suelos: tripletes de color de carga ordinaria 10¹⁶ GeV; pares fraccionarios 10¹² GeV; los demás 1 TeV. Techo: M_s.
* Un par (L, L̄) es el de Higgs y queda ligero.
* **Obligado a ser ligero:** en A6 (0, 0) el triplete débil, con masa ≤ 0,3⁷ M_s. En A6 (1, 2) nada.
* **Fallo** = el mayor |1/α_a(medido, subido) − k_a x − Δ_a/4π| de las tres fuerzas, minimizado sobre x y sobre la masa de las supercompañeras.
* Una masa por tipo. A un lazo repartir dentro de un tipo no cambia nada (R6268).

**Número mínimo de masas elegidas.** Todas las combinaciones de 0, 1 y 2 tipos con masa libre; el resto en M_s. Doy también la cuenta total: el triplete ligero
obligado cuenta como masa si hace falta fijar su valor dentro del rango.

**Finura.** Para fallo < 0,5, 1 y 2: el intervalo de cada masa (en potencias de diez) con las otras reajustadas, y con las otras fijas en el mejor punto;
y la fracción del rectángulo permitido, en logaritmo de masas. Digo «ajuste fino» si el intervalo con las otras fijas es menor que un factor 10, y «ajuste
grueso» si es mayor.

**Los umbrales cambian la conclusión** si mueven el fallo de alguna combinación por encima o por debajo de 0,5, o si mueven alguna
diferencia en más de 1. Si no, solo corrigen las masas.

**Un solo número.** Cada copia pesa ε^k M_s, con k su orden en la tabla de rangos (el conjunto D plano más grande; el pequeño como variante) y un ε entre 0,001 y 1.
Coeficientes 1. Para L se quita del reparto el par de orden más alto, que es el Higgs. Pasa si el fallo es ≤ 2. Además, para ver el efecto de coeficientes que
no son 1: cada copia con un factor al azar entre 1/3 y 3 (logarítmico, semilla fija, 10 000 sorteos), y la fracción con fallo ≤ 0,5, 1 y 2.
Los órdenes son cotas inferiores: no es una predicción del modelo, es una prueba de esa hipótesis.

**Región controlada.** x ≥ 5; umbral |Δ_a|/(4π k_a) ≤ 0,2 x; ninguna fuerza del Modelo Estándar con 1/α < 2 por debajo de M_s. No incluyo la parte
universal gravitatoria, y lo digo.

IDs propuestos: R6580-R6589.

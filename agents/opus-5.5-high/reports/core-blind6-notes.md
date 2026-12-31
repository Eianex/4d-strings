# core-blind6: notas ciegas (escritas el 2026-12-31 04:54 UTC, antes de leer L6, L7, L8, core-review32 a 34 y las partes LEAD 256 a 345)

Leído: core-final @ 461cbfb6, secciones 0, 1 y 5, y los enunciados de L1 a L5 (y, en la misma lectura, la prueba de L2 y L3 y el
comienzo de las de L4, L5 y L10; la tabla de la sección 5 nombra L6 a L8 sin su contenido).

**Notación.** d = D − 2. z = e·p. El vértice de orden ε es, por (O), V₁ = C₃ + 𝒢(C₂) + λC₂, y por L3 + L5, en la base del frente de luz,
V₁ ∝ z (p_j J^{ej} + Λ^e), con J el giro total y Λ^e sin p. Así: **nada sin z, y nada con otro momento salvo p_j J^{ej}** ("prueba del momento").
Los campos con distinto número de vibraciones de X, ordenados, son independientes (L1): la prueba vale monomio a monomio.

## 1. Lista general
C₃ = polinomio en ∂ⁿX, ∂̄ⁿX por un campo R(h, b) del resto, lineal en e⊗e. Pesos: (h, b) enteros o medios enteros.
Es un polinomio porque cada conmutador con ∂X baja el peso al menos en 1 y no hay pesos negativos. Sin X sin derivar (fila 3) ni e^{ikX} (q_⊥ = 0).

| X en el campo | campos | qué pasa |
|---|---|---|
| 0 | R^{ee}, peso 3 | sin z: no visible |
| 1 | ∂X^j R^{jee}, peso 2 en total | α_n R₋ₙ no lleva z. Con R(2,0), (3/2,1/2), (1/2,3/2): todos los modos cero. Queda **∂X^e K̄^e(0,2)** y su espejo **∂̄X^e K^e(2,0)**. R(1,1): ver abajo |
| 1 | ∂²X R(1), ∂³X | derivadas o sin z |
| 2 | ∂X^i ∂X^j R | α^i₋ₙ α^j_n R₀ no lleva z: fuera, tambien con R(0,1) |
| 2 | ∂X^i ∂̄X^j R(1/2,1/2) | los conmutadores con Lₙ lo anulan |
| 2 | ∂X^i ∂̄X^j R(1,0) | el factor derecho ha de ser z: queda **∂X^i A^{ie} ∂̄X^e**, y su espejo |
| 3 | solo numeros: ε_{ije} ∂X^i ∂̄X^j ∂X^e (D = 5) | da p_j ε_{ije} Σ α^i₋ₙα^e_n: fuera |

- *ε.* Fuera del caso D = 5 no hay ε solo de X (en D = 6, ε_{ijee} = 0; en D = 4, ε e = ± i e). Dentro de A^{ie} un ε solo cambia de nombre la corriente
  (D = 5: vector ~ dos índices; D = 6: dual).
- *A^{ie}.* Parte cuadrática en p: z p_i A₀^{ie}. La parte antisimétrica, S, cumple **S₀ + S̄₀ = giro propio total**: que el giro propio es la
  suma de dos corrientes de peso 1 sale de aquí. Traza, U: U₀ + Ū₀ = número. Simétrica sin traza (en D = 4, ∂X⁻A⁺⁺): A₀ = 0; como S la gira,
  [Sₙ, A₀] ∝ Aₙ = 0. Fuera.
- *K(1,1).* La prueba deja K₀₀ con K_{n,0} = 0. K es vector, luego lo gira S o S̄. Si S: 0 = [Sₙ, K₋ₙ,₀] = (giro de K)₀₀ + nY₀ para todo n, luego K₀₀ = 0.
  Si S̄: [S̄ₙ, K_{m,0}] = K_{m,n} = 0 para m ≠ 0, luego ∂₊K = 0, que no puede ser con peso 1. Fuera.
- *Campos no visibles de orden ε⁰* (L4 los permite): su 𝒢 lleva p_j α^j_n R₋ₙ/n o z p_k R̄ₙ ᾱ^k_n/n, que no tienen la forma pedida: R = 0.

**Queda, a la izquierda (y su espejo):**
E^i = Σ_{n>0} (1/n)(α^i₋ₙLₙ − L₋ₙα^i_n) + i Σ_{m≠0} S^{ij}₋ₘ α^j_m + i Σ_{m≠0} U₋ₘ α^i_m + i K^i₀. Lo mismo para D = 4 y D ≥ 5.
Programa: core_blind6.py, parte 1 (D = 4): 109 campos, quedan 6, tres por lado, más ∂X⁻A⁺⁺∂̄X⁺ y su espejo que caen por el argumento de S
(estan entre los 6: 6 = 2 K + 2 (S, U) + 2 A⁺⁺).

## 2. Osciladores de X izquierda fuera de la geometría
Sí en su propio lado: S^{ij}α^j y Uα^i. Ninguno multiplica a un oscilador ni a un campo del resto de la derecha: solo a z. Así E y Ē conmutan.

## 3. Cierre, sin suponer a
La parte α^iα^j de [E^i, E^j] = −2(L₀ − a)J^{ij} no ve K. Exacto (parte 2, D = 4, 5, 6): **a = 1 − (k + κ)/2, c = 24 − 12(k + κ) = 24a.**
En D = 6 un nivel distinto para las dos mitades de so(4) daría ε^{ijkl}α^kα^l: niveles iguales.
- Lado sin giro propio: S = 0 y K = 0 (K es vector de S). (1, 24) si κ = 0; si κ > 0 es la familia de "dilatón lineal", a < 1.
- Lado con giro propio, U = 0, D = 4: el término de K⁺K⁻ cúbico en S y el de S T dan c = 12k. Con c = 24 − 12k: k = 1. Solo (1/2, 12).
- El gravitón, giro 2: en un lado, giro s de S cuesta al menos s²/2k; una vibración de X cuesta 1. Con coste a = 1 − (k + κ)/2, el giro de un lado es a lo más 1,
  y vale 1 solo con (k, κ) = (0, 0) o (1, 0). Hacen falta 1 + 1. **Da los dos valores a cada lado y quita U sin usar K.**
- Familias: f copias de ψ^i dan k = f, c = 12(2 − f): f = 0 → 24, f = 1 → 12, f = 2 → 0, menos que las propias X. No hay más.

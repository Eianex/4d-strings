# Prueba ciega de S5c: lo que queda fijado antes de calcular

Tarea `down-leptons-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Este archivo se guarda **antes** de calcular ningún acoplo down o de leptón en la dirección (−0,4x, −x), ni ninguno con el H_d de θ⁴. No se cambia después. Lo que se añada irá en `down-leptons-s5c.md`, marcado como añadido.

## 1. Números ajustados, tal como están

| | A = 22,6 | **A = 25 (central)** | A = 29,5 |
|---|---:|---:|---:|
| de dónde sale | α₃, sobrantes iguales | α₃, sobrantes iguales | α₃, una masa |
| m_S (GeV) | 5,66·10⁹ | 6,68·10⁹ | 7,57·10⁹ |
| g_st | 1,38 | 1,36 | 1,34 |
| tan β, de m_h | 1,26 | 1,25 | 1,23 |
| α′\|s s′\|, de m_t | 0,035–0,036 | 0,035–0,036 | 0,035–0,036 |

Son cinco: m_S, g_st, tan β, |s s′| y A. Dirección: clase (−0,4x, −x), plano 0 de la lista de `Kernel.planes` (covolumen 13,86), el mismo de `large-torus-s5c`. Punto: el más cercano con ℓ = 0 (`on_shell`), también para V21, para no elegir otro.

## 2. Los vevs

* **V:** los ocho campos de `e6_model_s5.json`, con las proporciones que fijan los términos D. El producto s₃₅ s′ se reescala para dar m_t; los demás vevs se quedan en el valor del término de Fayet–Iliopoulos.
* **V21:** los 21 campos de la rama s5-vacua, commit d9b57a34. Los términos D no fijan sus tamaños. Regla: 2000 sorteos (semilla 5); en cada uno, |v|² log-uniforme entre 0,05² y 1 y después el punto más cercano que cumple los términos D con el Fayet–Iliopoulos (mínimos cuadrados con |v|² ≥ 0). Se dan mediana y 5–95 %. El punto sin sorteo es el de |v|² con norma mínima. Todo se divide por el mayor valor propio up, así que solo cuentan los cocientes.

## 3. Fórmulas

* Orden 2: y = g_st³ α′ s s′ I / 4π², con I la integral de cinco campos (`Five`, H_d de θ⁴e(δ) en lugar de H_u).
* Orden 1: y = g_st² √α′ s I / 2π, con `Four`. Solo entra si el H_d ligero no es puro θ⁴; entonces se dice.
* Matrices sobre todos los Q, dᶜ, L y eᶜ del lugar del Higgs. y_b e y_τ son los mayores valores propios; y_s e y_μ, los segundos.
* Los dᶜ y L ligeros son lo que queda al quitar las combinaciones que pesan con D y H_u. Primero, sin quitar nada: es una cota superior. Después, quitándolas, con los coeficientes calculados si el orden es 1 o 2 y al azar de orden 1 si es mayor.
* Las cantidades que se comparan: y_b/y_t, y_τ/y_t, y_s/y_b, y_μ/y_τ, todas en M_s. El cociente b/τ se da también.

## 4. Medido, llevado a M_s

Yukawas del Modelo Estándar en M_Z de 1306.6879, tabla 1. Un lazo para los ligeros; gauge y top a dos lazos. Script `e6_down_frozen.py`, datos `e6_down_frozen.json`.

| en M_s | A = 22,6 | **A = 25** | A = 29,5 |
|---|---:|---:|---:|
| y_t | 0,500 | 0,509 | 0,518 |
| y_b | 0,00753 | 0,00757 | 0,00760 |
| y_τ | 0,0123 | 0,0123 | 0,0123 |
| y_b/y_t | 0,0151 | **0,0149** | 0,0147 |
| y_τ/y_t | 0,0246 | **0,0241** | 0,0237 |
| y_b/y_τ | 0,612 | 0,617 | 0,620 |
| y_s/y_b | 0,0198 | **0,0198** | 0,0198 |
| y_μ/y_τ | 0,0588 | **0,0588** | 0,0588 |

## 5. Qué cuenta como acierto

Para cada una de las cuatro cantidades (bottom, tau, extraño, muon), con el valor de A = 25:

* **sí:** a menos de un factor 3 del dato;
* **no:** fuera de ese factor, o cero al orden calculado;
* **dudoso:** fuera en A = 25 y dentro en otro punto del intervalo 22,6–29,5. Cuenta como no en el recuento.

En V21 se usa la mediana de los sorteos. Un sí con el intervalo 5–95 % más ancho que un factor 9 se marca como **sin poder de predicción**.

La prueba **se pasa** si salen bien al menos tres de cuatro en el mismo vacío. **Falla** si bottom o tau fallan. Si hace falta encender un vev que no está en la sección 2, es un número ajustado más y se cuenta.

## 6. Azar y control

* **Azar.** Para todos los planos de las nueve clases, el área se ajusta a α₃ = 0,118 con los sobrantes iguales en M_s. Se cuentan los que dan (menor/mayor) de Q124 u147 y Q195 u159 entre 0,0028/2,4 y 0,0028·2,4. Se cuentan tipos de plano, no copias. Los descartados por materia sin masa se dan aparte.
* **Control.** Los estados con masa menor que 1/√α′ en A = 25: qué cargas y sector tienen, con qué productos de V se acoplan, y cuánto cambia cada acoplo si se quita su intercambio. **El desarrollo falla** si (acoplo × vev / masa) del estado ligero, en los canales con vevs, es mayor que 1. En ese caso se dice primero y el resultado no se sostiene.

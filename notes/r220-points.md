# R300–R301 · Puntos especiales de los módulos de R220, y nueva comprobación del punto D6³ de R219

Registros R300–R301. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-h4.md](core-h4.md) (R219, R220) y [verify-h4.md](verify-h4.md) (R265–R269). Solo los primos
2 y 3. Código: [`src/strings4d/r220_points.py`](../src/strings4d/r220_points.py); pruebas:
[`tests/test_r220_points.py`](../tests/test_r220_points.py) (3 pruebas, unos 85 s). La red se toma de
`verify_h4.model()`.

## Veredicto

| Pregunta | Resultado | Confianza | Registro |
|---|---|---|---|
| ¿Dónde aparecen vectores sin masa extra en R220? | En dos familias de puntos: (a) en los módulos vectoriales, cuando raíces de M = Γ ∩ (P1 ⊕ P2) se vuelven nulas a la derecha; (b) en los módulos hiper, cuando lo hacen raíces con parte en P6. El **punto de construcción** de R220 es del tipo (b) | comprobado por código (exacto) | R300 |
| Grupos encontrados (módulos vectoriales, búsqueda, no clasificación) | SU(2), SU(3) con raíces de norma 1, Sp(4), SO(8), SO(9), Sp(6), y en rango máximo 6: **SO(8) × SU(3)′**, **SU(2)³ × Sp(6)** y **SU(2)⁶** | comprobado por código | R300 |
| ¿Cambia el espectro por pares de Higgs completos (n_H − n_V fijo)? | **En los módulos hiper, sí** (12 vectores + 12 hipers en el punto de construcción). **En los módulos vectoriales, no**: n_V sube en el número de raíces del grupo y n_H en el número de raíces cortas, así que n_H − n_V baja en el número de raíces largas | comprobado por código; la lectura física es estándar (rama de Coulomb) | R300 |
| R219: punto derecho A2(−1)² con izquierda de det 9 y raíces D6³ | **CONFIRMADO** en el modelo 6D: N saturado, N^⊥ de rango 20 y det 9, 180 raíces en tres D6 | comprobado por código (exacto) | R301 |

## 1. Qué buscamos, desde lo básico

Un estado de la cuerda heterótica sin torcer lleva un momento λ de la red Γ (par y autodual, de
signatura (22, 6): 22 direcciones izquierdas y 6 derechas). λ se parte en una parte izquierda p_L y
una derecha p_R, y λ·λ = p_L² − p_R². La masa es nula, con el bosón vectorial ψ^μ a la derecha, si
**p_R = 0 y p_L² = 2**, es decir si λ es una **raíz** (λ·λ = 2) que no tiene componente derecha. Qué
raíces cumplen p_R = 0 depende de dónde esté el plano derecho: eso son los **módulos**. En un punto
genérico ninguna lo cumple; en puntos especiales, sí, y aparecen bosones W extra (grupo gauge mayor).

En R220, g actúa en tres bloques: P1 = D4 ⊕ U(2)² (g = 1, signatura (6, 2)), P2 = A2⊗D4 ⊕ A2(2)
(g = −1, solo izquierdo) y P6 = A2³ ⊕ A2(−1)² (giro de 60°, signatura (6, 4)). El plano derecho debe
ser estable bajo g, así que tiene dos piezas que se mueven por separado:

* un **2-plano negativo N dentro de P1 ⊗ ℝ**: son los 6 módulos complejos de los multipletes
  vectoriales (el espacio O(6, 2)/O(6) × O(2));
* un **4-plano negativo, estable bajo g, dentro de P6 ⊗ ℝ**: son los módulos de los 3 hipermultipletes
  sin torcer (U(3, 2)/U(3) × U(2), dimensión real 12 = 3 × 4).

## 2. Módulos vectoriales (R300, parte a)

**Qué raíces cuentan.** Si N es genérico dentro de P6, una raíz con parte en P6 tiene p_R ≠ 0. Así
que basta mirar M = Γ ∩ (P1 ⊕ P2) ⊗ ℝ, de rango 18, signatura (16, 2) y det 243 = 3⁵. Una raíz es
λ = (a, b), con a en P1 ⊗ ℚ y b en P2 ⊗ ℚ, y p_R = 0 si y solo si a ⊥ N. g la manda a gλ = (a, −b).

* Si b = 0, λ es invariante y da **un** vector. Su raíz «doblada» es a, de norma 2 (**larga**).
* Si b ≠ 0, λ y gλ forman un par y la combinación invariante |λ⟩ + |gλ⟩ da **un** vector. Como
  λ·gλ = a² − b² = 2 − 2b² tiene que ser par (λ·g³λ es par, R220), solo cabe b² = 1, a² = 1: la raíz
  doblada a es **corta** (norma 1). El código lo confirma: todos los pares tienen b² = 1, y ninguna a
  aparece más de dos veces (una por cada miembro del par).

El grupo gauge extra es el álgebra invariante, con raíces largas (norma 2) y cortas (norma 1). Se
identifica por el número de raíces largas y cortas y el rango: por ejemplo Sp(6) (= C3) tiene 6 largas
y 12 cortas, y SO(9) (= B4) tiene 24 largas y 8 cortas.

**Estados torcidos.** Solo el sector θ² (y θ⁴) cambia. Su red de momentos es M*, con energía de
vacío −2/3: un momento p ⊥ N con p² = 4/3 da un estado sin masa, y con p² = 2/3 daría 3 (uno por cada
oscilador de nivel 1/3). Los momentos nuevos tienen a ≠ 0, así que g³ los empareja y no contribuyen
a Z(2, 3). Con la cuenta de R220 ((θ² + θ⁴)/2 estados bosónicos, 2 por hipermultiplete), cada
momento nuevo de θ² da **medio hipermultiplete**. Los sectores θ, θ³, θ⁵ no cambian: su red fija es
P1, cuyo dual tiene normas enteras (≥ 1), y harían falta p² = 1/3 (θ) o p = 0 (θ³).

**Resultados** (puntos encontrados por búsqueda aleatoria sobre planos N generados por raíces; no es
una clasificación):

| N (Gram) | grupo extra | raíces largas / cortas | Δn_V | momentos θ² nuevos (todos p² = 4/3) | Δn_H | Δ(n_H − n_V) |
|---|---|---|---|---|---|---|
| [[−2, 1], [1, −2]] | SU(3) con raíces de norma 1 | 0 / 6 | 6 | 12 | 6 | 0 |
| [[−2, 1], [1, −6]] | SU(2) con raíz de norma 1 | 0 / 2 | 2 | 4 | 2 | 0 |
| [[−2, 0], [0, −2]] | **SU(2)⁶** (rango 6) | 12 / 0 | 12 | 0 | 0 | −12 |
| [[−4, −2], [−2, −4]] | SO(9) | 24 / 8 | 32 | 16 | 8 | −24 |
| [[−2, −2], [−2, −4]] | **SU(2)³ × Sp(6)** (rango 6) | 12 / 12 | 24 | 24 | 12 | −12 |
| [[−4, 2], [2, −4]] | **SO(8) × SU(3)′** (rango 6) | 24 / 6 | 30 | 12 | 6 | −24 |
| [[−2, −4], [−4, −10]] | **SU(2)³ × Sp(6)** (rango 6) | 12 / 12 | 24 | 24 | 12 | −12 |

(Otros puntos vistos: SU(2)⁴ × Sp(4), SU(2)³ × Sp(4), SU(2)² × Sp(6), SU(2)⁵, SU(2)⁴ × SU(2)′, SU(2) × SU(2)′.
SU(3)′ y SU(2)′ son los que solo tienen raíces cortas.) Las bases de N de los puntos de la prueba
están en `r220_points.py`.

**La regla que sale en todos los puntos:** Δn_V = (raíces largas + cortas), Δn_H = raíces cortas.
Así que **n_H − n_V baja en el número de raíces largas**. Esto no es una inconsistencia: en 4D N = 2
no hay ninguna anomalía que fije n_H − n_V (eso pasa en 6D). Al moverse en los módulos vectoriales se
recorre la **rama de Coulomb**, donde los W ganan masa como multipletes vectoriales enteros sin comerse
ningún hiper. Lo nuevo es que cada raíz corta llega con su hiper: un W «corto» y un hiper de la misma
carga, como en un multiplete N = 4. En los puntos con solo raíces cortas (SU(3)′, SU(2)′), n_H − n_V
no cambia, pero por esa coincidencia, no por un mecanismo de Higgs.

Confianza: **comprobado por código** (raíces y momentos exactos, con LLL y enumeración en fracciones).
Que la combinación invariante de un par exista (sin fase del levantamiento) usa que λ·gλ es par, como
en R220: **argumento estándar** (NSV). El nivel de cada factor no lo hemos calculado.

## 3. Módulos hiper: el punto de construcción es especial (R300, parte b)

La red de R220 se construyó con el 4-plano derecho igual al sumando A2(−1)² de P6. Con N genérico,
las raíces de Γ ortogonales a ese plano viven en una red Λ de rango 16, positiva y det 576. El código
encuentra **72 raíces = D4³**. Cada D4 es estable bajo g, y g actúa en él con polinomio
(x + 1)²Φ₆: es el **elemento de Coxeter de D4** (exponentes 1, 3, 3, 5; número de Coxeter 6). Las 72
raíces forman **12 órbitas de 6**.

Cuenta de estados (levantamiento de orden 6, así que cada órbita lleva los seis autovalores ζ^k una
vez; ζ = e^{2πi/6}): a la derecha, los fermiones de masa nula tienen fase 1 (ψ^μ y los 2 escalares
del plano invariante) o ζ, ζ̄ (los 4 escalares de los planos girados). Cada órbita da:
fase 1 × fase 1 → **1 multiplete vectorial**; ζ̄ × ζ y ζ × ζ̄ → 4 escalares reales → **1 hiper**.
Total: **Δn_V = 12 y Δn_H = 12**, así que n_V = 19 y n_H = 92 en ese punto, con n_H − n_V = 73 igual
que en el punto genérico. **Aquí sí son pares de Higgs completos.**

Los 12 vectores nuevos no traen Cartan invariante nuevo de P1. Por Kostant, el levantamiento del
elemento de Coxeter fija solo una subálgebra de Cartan de cada so(8); así que el grupo extra es
**U(1)¹²** (abeliano), y los 12 hipers están cargados bajo él. Moverse en los módulos hiper los Higgsea
hasta el espectro genérico de R220 (n_V = 7, n_H = 80). La parte «abeliana» es un **argumento
estándar** (Kostant), no comprobada por código.

**Consecuencia para R220.** Los números n_V = 7, n_H = 80 valen en un punto genérico, como dice
core-h4.md, pero **no** en el punto exacto donde se escribió la red. Las trazas de R267 no lo notan
porque Z(0, l) con l ≠ 0 solo ve la red fija P1.

## 4. R219, otra vez (R301)

Afirmación de R219: en el modelo 6D (R197) hay un subretículo N ≅ A2(−1)² de la parte Φ₆, estable
bajo g, tal que con el 4-plano derecho igual a N ⊗ ℝ la red izquierda N^⊥ tiene det 9 y raíces D6³.

Comprobación (código propio para la búsqueda, las raíces y la saturación; la red viene de
`rootless_spectrum.model_6d`):

* El primer N de la caja de R219 tiene Gram de det 9 y es **saturado** (N^⊥⊥ ∩ Γ tiene det 9, igual
  que N, así que N es primitivo).
* N^⊥ ∩ Γ tiene **rango 20 y det 9** (como debe: Γ es autodual y N primitivo).
* Sus vectores de norma 2 son **180**, en tres componentes de 60 raíces y rango 6: **D6³**. E8² ⊕ A2²
  tendría 492. **CONFIRMADO.**
* R219 se quedaba con el primer N. Aquí recorrimos la misma caja (coordenadas en {−1, 0, 1} en la
  base de la parte Φ₆) hasta 402 elecciones de N estables bajo g con Gram de det 9: **las 402** son
  saturadas y dan N^⊥ de det 9 con raíces D6³. No apareció ninguna otra red izquierda. (Script de
  exploración, no en las pruebas; la prueba comprueba la primera.)
* En 4D (R188) la pregunta no es la misma: el plano derecho tiene además el 2-plano invariante, así
  que N^⊥ no es positivo y la red izquierda depende de ese otro módulo. Aquí solo comprobamos 6D, que es
  lo que R219 afirma con números.

Confianza: **comprobado por código** (exacto).

## 5. Qué falta

* Clasificar todos los puntos de rango 6 de los módulos vectoriales (aquí solo una búsqueda).
* Los niveles de los factores y la estructura del grupo invariante con cociclos.
* Puntos donde coinciden los dos tipos (vectorial y hiper).
* Comprobar la parte abeliana U(1)¹² del punto de construcción con el levantamiento explícito.

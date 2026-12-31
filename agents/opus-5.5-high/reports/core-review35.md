**CONFIRMADO. La materia sin masa de B y de D es la que decía core-real8, con otro programa y otro método. Las cinco cuerdas (A a E) pasan además una prueba nueva: el toro entero. Los tres arreglos son correctos y ninguno está ajustado; dos valen solo para su caso tal como están escritos.** *Aviso nuevo: en B, si la fuerza débil se hace juntando dos, aparecen dobletes de quarks con el color equilibrado. No rompe nada, pero enseña en una cuerda real que la condición «nada más con mano lleva las dos cargas» hace falta.*

> **Nota del 31 de diciembre de 2026, integración 101.** Registrado como R16440 a R16443. R16442, a mano con el toro como control, entra como heurístico. Los dos programas, repetidos: mismos números.

- **Eslabón de la ley:** paso 3, «no 8» (core-final, 4.3). **Decisión en 4D que cambia:** ninguna; se quita el aviso «un autor, sin revisar» de R16380 a R16383.
- **Impuesto:** nada nuevo. Las cuerdas son las de core-real8 @ e6a79600.
- **Deducido:** los estados, sus cargas y las sumas, desde la función del toro sin girar y el grupo modular.
- **Seguir o cerrar:** *se cierra.* Coinciden.

# core-review35: segundo programa para las cuerdas de ocho dimensiones

## Media página para el propietario

**Paso 1. Qué había que mirar.** Las dos salidas del 8 se apoyan en cinco cuerdas reales. Las hizo un solo autor. Sus primeras versiones fallaban y hubo que arreglarlas tres veces. ¿Eran arreglos de verdad, o retoques para que cuadrara?

**Paso 2. Cómo lo he mirado.** He escrito otro programa sin abrir el suyo. El suyo construye los estados uno a uno, con sus fases. El mío parte de una sola función, la del toro con un giro. Las demás salen de ella al deformar el toro.

**Paso 3. Qué sale.** Lo mismo. B tiene 280 fermiones cargados de cada mano; D tiene 304. La lista entera de cargas coincide, salvo un giro de los ejes. En D el campo B paga otra vez en proporción **2 a 1**; con 1 a 1, 3 a 1 y 4 a 1 no cuadra.

**Paso 4. Los tres arreglos.** Los he deducido por mi cuenta y salen los tres. Después los he quitado del programa de core-real8, uno a uno. Sin cualquiera de ellos, el toro ya no cuadra.

**Paso 5. Lo nuevo.** He mirado también fuerzas hechas juntando dos iguales. La regla «tripletes netos × nivel débil = 12 × dobletes netos» se cumple siempre. Pero en B hay lecturas con 4 dobletes de quarks y el color equilibrado: los compensa otra partícula con color y tres estados débiles. *En nuestro mundo no vemos esa partícula.* La exclusión del 8 usa ese dato, y aquí se ve que no sobra.

**Confianza:** *comprobado por código: enteros exactos en estados y sumas; diez u once cifras en el toro.* Es otro programa, pero del mismo modelo.

## 1. Método

Notación: V, desplazamiento a la izquierda; P, carga izquierda; I, momentos que el giro deja quietos; I*, su dual; e(x) = exp(2πi x); η, la función de las vibraciones libres.

1. En D = 8, contar estados sin masa por su mano da una función E(τ, z) que solo depende del lado izquierdo: el plano girado a la derecha y sus fermiones se cancelan. Tiene peso −3. La materia neta es su término q⁰.
2. Con un solo giro, F₍₀,₁₎ = 2i Σ_{p∈I} e(p·V + p·z) q^{p²/2} / (vibraciones). Las otras once salen con S y T² S. E es la suma de las doce entre 4.
3. Con la fórmula de Poisson, a mano:

| | Sector ±1 | Sector 2 |
|---|---|---|
| B | 1 × Σ sobre I* + V | −2i e(V² − P·V), P en I + clase (1, 1) + 2V |
| D | 2 × Σ sobre I* + V | −2 e(V² − P·V), P en I + 2V |

4. **Control que no usa el punto 3:** se suman numéricamente todas las parejas de sectores, cada una con su matriz modular, y se extrae q⁰.

Programa: [core_review35.py](../scripts/core_review35.py), un minuto. Comparación: [core_review35_compare.py](../scripts/core_review35_compare.py), 20 segundos; necesita `core_real8.py` de la otra rama. Datos: [core_review35.json](../data/core_review35.json) y [core_review35_compare.json](../data/core_review35_compare.json).

**Hasta dónde llega «a ciegas».** No abrí su programa hasta tener B y D. Sí había leído su informe hasta la sección 2, con los totales y los tres arreglos en palabras. *Mi primera D salió mal* (248 por mano): acortaba el desplazamiento una sola vez y se perdían estados. Lo delató mi prueba modular, y también las sumas. Era un error de búsqueda, no de fases. En el toro, mi primer producto de η era corto y C y E fallaban en 10⁻⁵ absoluto; con más términos, bajan a 10⁻¹⁰.

## 2. Comparación

| Cuerda | De cada mano, ellos | Nosotros | Toro entero contra sus estados (error relativo) |
|---|---|---|---|
| A | 414 | no rehecha | 3 × 10⁻¹² |
| **B** | 280 | **280** = 112 + 160 + 8 | 2 × 10⁻¹¹ |
| C | 288 | no rehecha | 3 × 10⁻¹⁰ |
| **D** | 304 | **304** = 56 + 192 + 56 | 5 × 10⁻¹² |
| E | 336 | no rehecha | 1 × 10⁻¹¹ |

(Sumandos: sector 0, sectores ±1, sector 2.)

- **Listas de B y D:** mismas 560 y 256 cargas netas distintas, y los cinco números Σ n(p) n(p′) (p·p′)^m, m = 1, 3, 5, 7, 9, son iguales exactos. *Es una prueba muy fuerte de que son la misma lista girada; no he escrito el giro.*
- **Fuerzas:** 188 y 52 raíces, los mismos grupos.
- **Sumas en B y D:** T₁ = 0 y 6 T₅ = 5 (Σ kᵢzᵢ²) T₃, exacto en 40 puntos de 40. En D, solo con 2 : 1.
- **b k₂ = 12 N:** 19 712 parejas en B y 450 en D, ninguna falla. Los casos de D son los suyos: (k₃, k₂, b, N) = (1,1,12,1), (1,2,12,2), (2,1,24,2), (2,2,24,4). *Sus 236 544 y 5400 son las mismas parejas contadas 12 veces.*

*El toro solo ve la diferencia entre manos.* Las parejas de D que se anulan (80 de 304) las confirman las dos cuentas de estados, no el toro.

## 3. Los tres arreglos

| Arreglo | Deducido | ¿General? | Si se quita |
|---|---|---|---|
| **Signo de Gauss** (A2, sector 2; C y E) | Σ_μ e(kμ²/2) sobre A2*/A2 vale i√3 si k = 1 y −i√3 si k = 2 | **Sí para A2:** el signo es + si k da resto 1 entre 3 y − si da resto 2. Otro retículo pide su propia suma | C: 288 y 360, las manos no cuadran |
| **Cambio de clase** (A1 + A1, media vuelta; B) | La media vuelta da ±i sobre un doblete, así que dos veces dan −1. En fórmula, Σ_λ e(λ² + m·λ) = 4 solo si m es de la clase (1, 1) | **Sí para A1 + A1,** con cualquier V. En general g² = e(p_R²) sobre los momentos; en A2 con el cambio de dos E6 no hay nada que mover | B: 272 por mano, el toro falla |
| **Factor 2** (D) | √(det(1 − g)/\|I*/I\|) = √(2⁶ × 2² / 2⁶) = 2 | **La fórmula, sí. El 2 es solo de esta cuerda** | D: 208 por mano, el toro falla |
| **… y el cuarto de fase** (D) | Al cambiar n vibraciones por otras n, la fase es e(n/8). Con n = 6, e(3/4) = e(−1/4) | **Regla general, n/8; el 1/4 es solo de n = 6.** Con n = 8, dos E8, no hay fase | su control se para; con el signo contrario, el toro falla |

Los signos de las fases dependen de cómo se orienta g; la regla es la misma.

## 4. Fuerzas hechas juntando dos

No he construido otra cuerda: la igualdad del punto 2 vale para toda dirección z, así que ya cubre cualquier fuerza dentro del grupo. Lo he leído en B y D juntando dos SU(2), dos SU(3) o ambos (niveles que se suman; todas las de color sencillo hasta 40 débiles por color; de color doble, 60 al azar). **b k₂ = 12 N no falla nunca.** (3, 2) quiere decir triplete de color y doblete débil.

- **B, débil de nivel 2:** 224 lecturas de 15 680 tienen b = 0, N = 0 y **4 (3, 2) + (3̄, 3)**. Cuenta: 4 × 1 − 1 × 4 = 0.
- **B, color de nivel 2:** algunas con 7 (3, 2) + (6̄, 2). Cuenta: 7 − 7 = 0.
- **D:** ninguna de este tipo en lo leído.

Es el mismo resquicio de R12785, ahora con el contenido completo de una cuerda. **Consecuencia para la frase de core-real8 «donde el color está equilibrado no queda ningún doblete»: vale para fuerzas hechas de raíces, no para las juntadas.** La de core-final sigue bien, porque F2 dice que solo los quarks llevan las dos cargas. *No está probado que B se rompa de verdad hasta esas fuerzas.*

## 5. Estado y límites

- Estados, sumas y comparación de listas: `numerical`, enteros exactos. Toro: `numerical`, 10 a 11 cifras. Tabla del apartado 3: `symbolic`, a mano, con el toro como control.
- *Mismo modelo que core-real8.* No es una revisión de otro modelo.
- No se prueba (A0), ni (U), ni la unión de B con cada fuerza. Tampoco he repetido la lista de taquiones.
- **Contraejemplo que lo tumbaría:** un estado de las listas que el toro no viera. Buscado en las cinco; no aparece.

## 6. Registro propuesto

| ID | Título (inglés) | Estado |
|---|---|---|
| R16440 | A second program, from the elliptic genus of weight -3 and its modular images, gives the same massless handed matter as core-real8 for the D = 8 strings B (280 of each hand) and D (304), the same sums and the same proportion 2 : 1 | numerical, exact integers |
| R16441 | The q^0 term of the whole torus, summed over all sectors straight from the untwisted traces, reproduces the net handed matter of the five D = 8 strings A to E of core-real8 | numerical, relative error below 1e-9 |
| R16442 | The three repairs of core-real8 follow from Poisson resummation: Gauss sign (k/3) for A2, class (1,1) for the half turn of A1 + A1, multiplicity sqrt(det(1-g)/\|I*/I\|) and phase n/8 for the exchange of n bosons; the values 2 and 1/4 are particular to string D | symbolic, checked numerically |
| R16443 | String B read with a weak force joined from two SU(2) has balanced colour with net 4 (3,2) + (3b,3), so 'nothing else handed carries both charges' is a needed hypothesis inside a real D = 8 spectrum; b k2 = 12 N still holds | numerical; the breaking itself not proved |

Dependencias: R16440 y R16441 de R16380; R16442 de R16380; R16443 de R16440 y R12785. Al registrar R16382, añadir «made of roots» a la segunda mitad. Libres: R16444 a R16459.

**Mapa.** «No 8» en cuerdas reales: *vivo*, comprobado por un segundo programa. Las cinco cuerdas: *apartadas*, son de laboratorio.

## 7. Siguiente paso

Ninguno en D = 8. La plaza de comprobación queda libre.

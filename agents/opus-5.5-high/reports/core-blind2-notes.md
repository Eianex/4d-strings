# core-blind2: notas ciegas (escritas el 2026-12-31 05:18 UTC, antes de abrir la prueba del Lema 2)

**Qué he visto antes de escribir.** core-final @ 461cbfb6: secciones 0, 1 y 5, el Lema 1 con su prueba y el enunciado del Lema 2. De la prueba del Lema 2,
solo los títulos de sus pasos A a G (las primeras 60 letras de cada uno). La sección 5 dice además que (J) entra en A, (S′) en B y (W) en C.
De PRIORITY.md, las partes 1 a 29. No he abierto core-review32, core-checkg, core-onecut, core-review34, core-road2 ni core-blind6 más allá de sus notas,
que no tocan el Lema 2. Todo a mano.

**Notación.** Trabajo en el resto. h, p = densidades de energía y de giro a lo largo de la cuerda. ∂₋ deriva en σ − t, ∂₊ en σ + t.
𝒫(I) = polinomios en densidades (y luego en campos de unión) repartidas en un trozo I más corto que el anillo. **Polinomios, no su cierre.**
V = unión de tres cuerdas; V(t, x) = la misma, trasladada.

## 0. Separar el resto de X, en densidades [3, 4, 12]
[h(x), ∂X(y)] solo vive en x = y. El campo h(x) es un polinomio en ∂ⁿX(x), ∂̄ⁿX(x) por campos del resto; el de grado mayor se saca con conmutadores repetidos,
luego es local; se resta y se sigue. El trozo sin X es la densidad del resto. (Grado finito: cada conmutador con ∂X baja el peso en 1. Usa (W) y pesos ≥ 0.)

## 1. El mismo polinomio vale en todas las cuerdas. **Sin (J).** [5, 11, 12, 4 + 7]
**Enunciado.** Sea P un polinomio en campos de un trozo I. Si P = 0 en una cuerda de nuestro mundo, P = 0 en todas, con cualquier largo mayor que I.
1. *Unir.* V O_a(x) = O_c(x) V para x lejos de la unión (12). Con una velocidad y H suma de densidades (11), vale en todo el rombo sobre ese trozo.
2. *Una cuerda y el gravitón.* Una cuerda r de nuestro mundo se une al gravitón g con V: r′ ⊗ g → r no nula: es la definición de nuestro mundo (4, 7).
   El trozo I puede ponerse en g o en r′, porque los largos son libres (12).
3. *P se anula en lo que sale de V.* P_c V φ = V P_a φ = 0. Además P_c conmuta con todo campo de fuera de I, **también con los que caen sobre la unión.**
   Luego P_c O₁(x₁)…Oₙ(xₙ) V(t, x) φ = 0 para xᵢ en un entorno J de la unión, disjunto de I, y (t, x) pequeño.
4. *Se extiende a todo el anillo (argumento de Reeh y Schlieder).* Para χ cualquiera, ⟨P*χ, O₁(x₁)…Oₙ(xₙ) V(t, x) φ⟩ es valor en el borde de una función
   analítica en las diferencias de los puntos, porque H ≥ |P| − const/ℓ (11). Es cero en un abierto real: es cero siempre.
   Luego P_c = 0 en todo lo que generan los campos del anillo entero a partir de V φ ≠ 0: una pieza irreducible entera, es decir, r.
5. *Al revés* con V*: P_r = 0 da P_g = 0. Todas tienen el mismo núcleo que el gravitón. ∎

*Usa:* energía acotada por abajo, normas positivas, unión local de largos libres, unión no nula con el gravitón. *No usa* que el álgebra del trozo carezca de centro.
*Tampoco usa (P) entera:* basta que la unión con el gravitón no sea nula; un tirón solo de curvatura sirve aquí.
*Suposición callada:* los elementos de V crecen con la energía menos que cualquier exponencial (V, repartida en t, es un operador). Lo leo en "operador local fijo".

## 2. La línea [11 con (S′), 9]
1. Fijo una cuerda r y su estado más bajo Ω (hay un número finito; elijo uno). ω_ℓ = su valor en 𝒫(I) cuando el anillo mide ℓ. Estirar lleva ω_ℓ en ω_λℓ (9: H ∝ 1/ℓ).
2. (S′), mitad de arriba: ω_ℓ(P*P) ≤ C(P). Existe la media en log ℓ, ω(P) = LIM ω_ℓ(P). Es positiva e invariante al trasladar en σ y t, y **al estirar** (por la media).
   Espectro: H ≥ |P|, porque const/ℓ → 0.
3. (S′), mitad de abajo: si P ≠ 0, ω_ℓ(P*P) ≥ c(P) > 0 para ℓ grande. Una media de números ≥ c es ≥ c. Luego **P|0⟩ = 0 ⇒ P = 0**, y por 1, en toda cuerda.
   *Orden:* primero P fijo, luego ℓ → ∞, luego la media. c(P) puede depender de P. **No vale para límites de polinomios** (proyectores, funciones de H): no usarlos.
   No hace falta que el vacío de la línea sea único ni puro.
4. **Aviso: los empujones (σ − t → λ(σ − t), σ + t → (σ + t)/λ).** La media en ℓ no da invariancia de ω bajo ellos. Promediar también sobre λ pide cotas (S′)
   uniformes en λ, y (S′) habla de un trozo *fijo*: un trozo empujado se vuelve arbitrariamente fino en una dirección. Hace falta leer (W) **en el estado**:

   > (W, lectura que uso) el campo de pesos (h, b) tiene en el vacío de la línea la función de dos puntos N (x⁻ − i0)^(−2h) (x⁺ − i0)^(−2b), N ≥ 0, y campos de pesos distintos son ortogonales.

   Si (W) solo dice "el álgebra tiene esos dos estiramientos", queda un hueco. Camino posible: Borchers (dos dimensiones, H ≥ |P|, vacío que separa la media línea)
   da empujones que sí dejan ω fijo. Sin comprobar.

## 3. Pesos ≥ 0 [5, (W)]
(x − i0)^(−2h) es de tipo positivo solo si h ≥ 0. Si h = 0 no depende de x⁻, luego ∂₋O|0⟩ = 0 y, por 2.3, ∂₋O = 0.

## 4. T y T̄ [11, 9, (W), (S′)]
1. *Corrientes locales.* [h(y), h(x)] = Σ δ⁽ˡ⁾(y − x) O_l(x). La antisimetría da 2O₀ = −Σ_{l≥1} ∂ˡO_l. Luego ∂ₜh = −∂ₓj con j **local**. Con [h, p] y P = ∫p, igual: ∂ₜp = −∂ₓk.
2. Peso total 2 (H, P ∝ 1/ℓ). A = h + j, B = h − j: ∂₊A + ∂₋B = 0. Por pesos: ∂₊A₍ₐ,₂₋ₐ₎ = −∂₋B₍ₐ₋₁,₃₋ₐ₎.
   - a = 2: ∂₊A₍₂,₀₎ = 0 (paso 3), luego ∂₋B₍₁,₁₎ = 0, y B₍₁,₁₎ = 0 porque su norma depende de x⁻.
   - a = 1: lo mismo del otro lado, A₍₁,₁₎ = 0.
   - 1 < a < 2 (y su espejo): pueden existir, por ejemplo ∂φ con φ de pesos (1/2, 1/2). Pero su carga tendría pesos (a − 1, 2 − a), y H = P₋ + P₊ solo tiene (1, 0) y (0, 1).
     Esa carga no mueve ningún campo: es una etiqueta de la cuerda entera, y la fila 4 la fija en un número. Se quita de la densidad.
3. T = parte (2, 0), T̄ = parte (0, 2). ∫T mueve los campos en σ − t y ∫T̄ en σ + t. Los dos son hermíticos.
4. [T, T̄] = 0: T(σ − t) es el mismo operador en todos los puntos con igual σ − t; se elige uno fuera del cono de T̄.

## 5. Virasoro [5, 4]
[T(x), T(y)] = Σ_{l=0}^{3} δ⁽ˡ⁾(x − y) O₃₋ₗ(y), O_j de pesos (j, 0); l ≤ 3 porque no hay pesos negativos.
O₀ es (0, 0): ∂O₀ = 0, constante en toda la cuerda; conmuta con cada campo, porque se puede leer en otro punto. **Es una etiqueta de la cuerda entera: un número por la fila 4, sin (J).**
Antisimetría: O₁ = 0 y O₃ = ∂O₂/2. Que ∫T mueva a T da O₂ ∝ 2T (una constante de peso 2 es cero). Queda Virasoro con c, y c ≥ 0 por ⟨TT⟩ ≥ 0.
*c es la misma en todas las cuerdas:* V c_a = c_c V, V ≠ 0.

*Peso puesto = peso de L₀.* D(T) − D(W) conmuta con las traslaciones, mata al vacío y es hermítico; si [iK, O] = κO con κ real, ‖O|0⟩‖ no cambiaría y crecería como e^(κs): κ = 0.

## 6. Campos de unión [12 con (O), 11 con (W), (S′), 4]
1. Existen, son suma finita y conmutan fuera del cono con las densidades y entre sí: (O). (W) los parte en un número finito de piezas (h, b).
2. h − b entero: fuera del cono ⟨O*(x)O(0)⟩ = ⟨O(0)O*(x)⟩, y los dos lados difieren en e^(2πi(h−b)). **Sale de conmutar, no de dar la vuelta al anillo.** Con campos que anticonmutan saldría medio entero.
3. (0, 0): constante y conmuta con todo: etiqueta de la cuerda entera, fila 4. Sin (J).
4. (h, 0): ∂₊O|0⟩ = 0. **Aquí el vacío ha de separar el álgebra grande**, con los campos de unión: lo da (S′), que habla de todos los campos locales, no solo de densidades. Luego O(σ − t), y conmuta con T̄ y con todo (0, b).
5. El paso 1 vale para el álgebra grande si V deja pasar a los campos de unión lejos de su punto (fila 12: "los campos de cualquier trozo").

## 7. Vuelta al anillo [paso 1]
Las identidades de 4, 5 y 6 son identidades locales de polinomios: por el paso 1 valen en cada trozo de cada anillo. Se cubre el anillo con trozos. T es una densidad, da la vuelta sin cambio: tiene modos Lₙ.

## 8. Qué usa cada paso
| paso | filas | con nombre |
|---|---|---|
| 1 un polinomio, todas las cuerdas | 4, 5, 7 (unión no nula), 11, 12 | ninguna; **ni (J) ni (P) entera** |
| 2 línea | 9, 11 | (S′); (W) para los empujones |
| 3 pesos ≥ 0 | 5 | (W) |
| 4 T, T̄ | 4, 9, 11 | (W), (S′) |
| 5 Virasoro | 4, 5 | (W), (S′) |
| 6 campos de unión | 4, 12 | (O), (W), (S′) |

**Diferencia con el enunciado: no encuentro dónde haga falta (J).** Un campo de un trozo que conmuta con todas las densidades cumple ∂O = 0: es una etiqueta de la cuerda entera, y de eso ya habla la fila 4.
(J) pide más: que ni siquiera un *límite* de polinomios sea central. Ese caso no aparece porque aquí solo se usan polinomios.

## 9. Ejemplos pensados a ciegas
- *Masa que baja como 1/ℓ en la superficie.* H ∝ 1/ℓ, normas positivas, una velocidad, sin etiqueta. No hay Virasoro. θ = m²φ² muere al alargar: rompe (S′). Pero también rompe la fila 12: la ecuación del campo sería distinta en a y en c.
- *Masa fija por unidad de largo.* Pasa la fila 12; rompe la 9 (H ∝ 1/ℓ) y (W).
- *Densidad constante Q/ℓ.* Muere al alargar y es central. La fila 12 pide Q_a/ℓ_a = Q_b/ℓ_b con largos libres: Q = 0.
- *Campo libre generalizado O y su compañero log(−□)O.* Positivos, locales, el estiramiento no es diagonal: rompe (W). No tiene densidad de energía: rompe la fila 11.

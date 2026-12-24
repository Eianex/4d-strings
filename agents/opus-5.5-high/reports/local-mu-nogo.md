# ¿Por qué un H_u protegido choca con las tres familias y los pares pesados?

`opus-5.5-high`, tarea mu-nogo, 2026-12-24. En curso. IDs R7110 a R7119, solo propuestas.

# Enunciado, escrito antes de calcular nada

**Palabras.** Un *vev* es el valor de un campo neutro en el vacío. X es una carga aditiva de los campos: X(F) = y·q_F + n·r_F, con q las cargas U(1), r los tres momentos H bosónicos y nᵢ ≥ 0. W tiene carga −w, con w = n₁ + n₂ + n₃.
Un término F₁F₂(F₃)·vevs solo existe si su carga suma −w. Si X(v) ≥ 0 en todos los vevs, ese término exige X(F₁) + X(F₂) (+ X(F₃)) = −w − δ, con δ ≥ 0. A δ lo llamo *profundidad* del término.
m = X(H_u) + X(H_d). El término μ está prohibido a todo orden si m > −w. Cada campo cuenta con su H_u o H_d ligero; si el ligero es mezcla, se toma la componente de menor X.

**La combinación.** Sea c_F = ½(A₂ + A₁ − (8/3)A₃) de cada campo, con A₃ y A₂ el doble de la suma de índices y A₁ = 2 Σ Y². Sale: Q −1, u 0, d −1, L +1, e +1, H_u +1 (lo mismo sus conjugados), octete −8, triplete débil +2, par (3,2,−5/6) +3.
Con niveles (2, 2, 10/3), Green-Schwarz pide A₃ : A₂ : A₁ = 1 : 1 : 5/3 para toda carga U(1), anómala o no, y 1 + 5/3 − 8/3 = 0. Luego Φ(X) = Σ_F c_F X(F) = 0 para n = 0.

**Regla de profundidades** (*symbolic*, dadas las hipótesis). Hipótesis: (H1) tres familias y pares que ganan masa, todos menos un par de Higgs; (H2) matrices down y de leptones de rango 3 con el H_d ligero; (H3) Green-Schwarz a niveles (2, 2, 10/3); (H4) n = 0. Entonces

> m = δ_e + p_L + p_e + p₃ − δ_d − p_d − p_Q − 4p₈

con δ_e, δ_d las profundidades de los determinantes de Yukawa y p las de los determinantes de masa de cada clase de pares. Los pares comidos por vectores rotos entran con su carga, que es una suma de vevs.
No usa la matriz up, ni que las familias sean iguales, ni cómo se emparejan los campos.
Demostración: se suma Φ campo a campo; cada determinante fija la suma de cargas de sus campos; Σd − ΣL − Σe + ΣQ no depende de H_d.

**Teorema A (simetría exacta).** Si todos los vevs son neutros bajo X (X(v) = 0, simetría exacta, continua) todas las profundidades son 0 y m = 0: **μ está permitido por X**. Vale también para todo Z_N que sea parte de los U(1), aunque sus cargas
dependan de la familia: las profundidades son múltiplos de N y m también. Para el caso continuo hay otra prueba con color solo: D = 0 obliga a A₃ = 0, y con up y down de rango 3 A₃ = −3m.

**Teorema B (qué queda).** Con n = 0, un H_u protegido a todo orden junto a H1–H3 exige un X con X(v) ≥ 0 en todos los vevs y X(v) > 0 en alguno. Con D = 0 eso solo pasa si X tiene parte en el U(1) anómalo, con y·Tr q < 0. No es una simetría:
es un *cero holomorfo*. Los términos leptónicos (Yukawas, pares L y e, triplete) tienen que ser más profundos que los de quark down, y la diferencia es exactamente m.
Con up de rango 3, A₃ = −3m − δ_u − δ_d − p_u − p_d − 2p_Q − … < 0, el signo que pide el término de Fayet-Iliopoulos: **no hay contradicción**, así que B no es un no-go.

**Consecuencias de B.** (1) K no es holomorfo: H_u H_d v̄ᵏ está permitido, y da μ del orden de m_{3/2} vᵏ. (2) e^(−8π²S) tiene carga A₃(X) < 0, así que un condensado con una fracción f del instantón puede dar μ solo si f ≥ m/|A₃| (y f ≤ 1/3 basta si no hay más profundidad).

**Lo que la simetría U(1) no cubre: R y torsión.** En el grupo de etiquetas G₀ (cargas, sectores, r, P_R, módulo cambios de imagen) sea ω la etiqueta de W y Φ_G = Σ c_F [F] ∈ G₀. Módulo el grupo V que generan los vevs, H1 y H2 dan
[H_u] + [H_d] = Φ_G − c ω, con c = suma de c_F sobre los pares pesados (uno por par, +1 por triplete, −4 por octete). μ está permitido por toda simetría exacta, R o no, si Φ_G = (c + 1) ω. Es un cálculo finito por contenido y no depende del vacío.

**Resultado previo.** Lee y otros, arXiv:1009.0905 (abierto), ec. (6)-(7): si la simetría conmuta con SU(5), q(H_u) + q(H_d) = 4R mod 2η, y sin R no puede prohibir μ; arXiv:1102.3595 (abierto), sección 2.1, lo dice también con cargas distintas por familia.
Aquí SU(5) se cambia por tres niveles y dos matrices de Yukawa de rango 3.

# Predicciones a ciegas y criterio

- **P1.** Φ(X) = 0 para toda carga U(1) en los 78 contenidos y en los de la búsqueda ancha que se lean. *Un solo fallo tumba H3 o el enunciado.*
- **P2.** Φ_G = (c + 1) ω en G₀ en todos los contenidos. Donde falle, la diferencia es torsión y ese contenido **sí** tiene una puerta: se da la lista.
- **P3.** Contenido 51 y 551D40AD725A, programa entero sobre todos los conjuntos, un H_u del top protegido, D = 0, todas las masas y las tres matrices de rango 3 por cargas: (a) *existe* conjunto; (b) *imposible* si se exige X(v) = 0 en los vevs;
  (c) *imposible* si las entradas leptónicas (leptones, L, e, triplete) tienen profundidad 0; (d) en toda solución se cumple la regla de profundidades, incluida la parte n con el coeficiente calculado.
  Para el 51, (a) ya lo dijo `local-a2cubed-51`; para 551D no se sabe. Si (b) o (c) salen posibles, el teorema está mal aplicado o es falso.
- **P4.** Los coeficientes de n en la regla no son positivos, de modo que la parte R del vector tampoco ayuda.
- **Tamaño de μ.** Se da m_{3/2} vᵏ (Kähler) con k mínimo leído del conjunto, y f con 1/α₃ = 2/α_st. Vevs en 1/√α′ = 1,22·10¹⁸ GeV g_st. «Alcanzable» = 10³ GeV, o 10⁹–10¹¹ GeV, con v entre 0,1 y 0,3 sin elegir coeficientes.

**Lo que no promete.** No explica por sí solo los fallos de 5 (solo up, L y Q) ni de det 192 28:684 (sin Yukawas down). «Permitido por cargas» no es «presente en W».

# Segunda predicción, escrita antes de leer los datos de `a2cubed-filters` @ e195485e

El encargo cuenta tres hechos de esa rama: en B8CDD4279DA2 y 551D40AD725A un H_u protegido y una up de rango 3 aparecen juntos, siempre con dos o más pares sin masa; en 2AD64AE1B09D proteger H_u deja un U(1). No he abierto sus datos ni sus comentarios.

- **El teorema no predice los pares sin masa de los dos primeros, ni un mínimo.** Con cargas solas el mínimo es 0: mi programa ya tenía en 551D conjuntos con D = 0, H_u protegido y todo «no prohibido por ese vector». Decir ahora que los predecía sería falso.
- **Lo que sí añado:** «no prohibido por un vector» es más débil que «hay un producto». En esos conjuntos los productos reales, con la regla del momento H (mᵢ ≥ 0), dan menos rango. La causa que propongo es esa regla, no las cargas.
  Prueba: programa con cortes exactos (cada entrada sin producto trae un vector que la prohíbe, y ese corte vale para todos los conjuntos). Si termina en «imposible» con los nᵢ y es posible sin ellos, la propuesta se confirma. Si hay conjunto completo, las búsquedas se quedaron cortas.
- **2AD64AE1B09D:** si el U(1) que queda es X y X(H_u) + X(H_d) ≠ 0, el teorema A obliga a que falle al menos un determinante: un par sin masa, o rango < 3 en down o leptones. Uno como mínimo; no predice más.
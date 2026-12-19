# R165–R168 · La rama D = 6 sin F: qué sobrevive, qué la mata y qué hipótesis mínima hace falta

Registros R165–R168 (reclamaciones #285–#288). Continúa [la nota de estado](intrinsic-core-status.md) (R134) y
[el principio para A2](intrinsic-core-principle.md) (R130–R133) de la línea de Astra (#130).
Autor `opus-5.5-high`, 15 de diciembre de 2026. Todo el cálculo es exacto (enteros y fracciones) en
[`src/strings4d/intrinsic_core_d6.py`](../src/strings4d/intrinsic_core_d6.py) y
[`tests/test_intrinsic_core_d6.py`](../tests/test_intrinsic_core_d6.py). Las demostraciones de
Lean están en [`lean/FourDStrings/IntrinsicD6.lean`](../lean/FourDStrings/IntrinsicD6.lean).
Solo usamos los primos 2 y 3.

## Respuesta corta

**La rama D = 6 sobrevive de verdad si se quita F.** Ni la quiralidad, ni la cancelación de
anomalías, ni la conservación del flujo espectral, ni A3 sobre W la eliminan. Lo que sí cambia es
el tamaño de la rama, que es mucho menor de lo que decía R132:

* **Derecha.** Con la condición correcta de supersimetría (det g = 1, no solo «etiqueta del
  elemento superior = 0»), de los seis Gepner de c = 6 quedan **cuatro**. Si además la simetría de
  etiquetas tiene orden 6 de verdad sobre la teoría física (la proyectada por la GSO), quedan
  **dos**: (1, 10, 10) y (4, 4, 4). En los dos, la simetría de etiquetas actúa sobre los 24
  estados fundamentales RR de K3 con la forma **6A = 1²2²3²6²**.
* **Izquierda.** Con P1 y A3 sobre W, D = 6 pide m₁ ≥ 4. Quedan cuatro formas: 1²⁴, 1⁸2⁸, 1⁶3⁶ y
  1⁴2²4⁴. Todas tienen sectores triviales a la izquierda, es decir, todas violan F.

Hay tres maneras de cerrar la rama. Cada una es una hipótesis con nombre, no una deducción:

1. **F** (como hasta ahora). No se puede debilitar a un solo primo: si solo se pide la parte de
   orden 2 o solo la de orden 3, D = 6 sigue viva.
2. **P1 para el giro completo.** P1 se lee con el orden de todo el giro, mcm(N_izq, 6), y no
   solo con el de la parte izquierda. Así solo queda 6A. Es F con otro nombre (exacto).
3. **A2′ aplicada a la K3 de la derecha.** En D = 6 la teoría interna derecha *es* una K3, y la
   simetría de etiquetas tiene índice torcido 2 sobre ella. A2′ (D − 2 = índice torcido, R143 y
   R147) da entonces D = 4, no 6. Es la ruta del cero en z = 1/6 de R147, y no usa F.

## 1. Lo básico: por qué D = 6 quiere decir K3 a la derecha

En el cono de luz, la carga central transversal derecha es 12. Cada dirección transversal del
espacio-tiempo se lleva un bosón (c = 1) y un fermión (c = 1/2), es decir, 3/2. Con D = 6 hay
D − 2 = 4 direcciones transversales, que se llevan 4 × 3/2 = 6. Quedan c_der = 12 − 6 = **6**
para la teoría interna.

La GSO por flujo espectral (hipótesis H3) usa el operador U que desplaza la carga U(1) del álgebra
N = 2 en c/3 unidades. Su peso es h = c/6. Para c = 6, h = 6/6 = **1**: U es una **corriente**,
como J. Las corrientes J, U y U† forman un SU(2) a nivel 1, y la supersimetría de la hoja de mundo
pasa de N = 2 a **N = 4**. Una teoría unitaria de c = 6 con N = 4 tiene un género elíptico que vale
2φ₀,₁ (K3) o 0 (T⁴). Esto es literatura estándar (el mismo argumento que en R149).

**Comprobado (exacto).** Los seis Gepner de R123 y R132 son K3. Su índice de Witten es 24, según
la fórmula de Vafa para orbifolds de Landau–Ginzburg (abajo). Ejemplo: el modelo (4, 4, 4) es el
potencial x⁶ + y⁶ + z⁶ + w², un plano doble ramificado sobre una séxtica, que es una K3.

## 2. R165: el lado izquierdo de la rama D = 6

**Recordatorio.** Una permutación g de los 24 bosones izquierdos tiene forma ∏ d^{m_d}, con m_d
ciclos de longitud d. Su vacío con giro vale E = −(1/24) Σ m_d/d. P1 pide E = −1/N, con N el orden.
A3 sobre W da la desigualdad D − 2 ≤ m₁ (R130). Para D = 6 hace falta m₁ ≥ 4.

**Censo (exacto, permutaciones 2,3-lisas).** P1 con m₁ ≥ 4 deja exactamente:

| Forma | N_izq | Orden total mcm(N_izq, 6) | Sectores g^k triviales a la izquierda |
|---|---|---|---|
| 1²⁴ | 1 | 6 | k = 1, 2, 3, 4, 5 |
| 1⁸2⁸ | 2 | 6 | k = 2, 4 |
| 1⁶3⁶ | 3 | 6 | k = 3 |
| 1⁴2²4⁴ | 4 | 12 | k = 4, 8 |

Ninguna cumple F, porque el orden 6 de las etiquetas no divide a N_izq. Con F, la única forma con
P1 y 6 | N es 6A, que tiene m₁ = 2 y obliga a D = 4.

**P1 para el giro completo (resultado nuevo).** El giro completo es g = (g_izq, g_der), y su orden
es N = mcm(N_izq, N_der). Si P1 se lee con *ese* orden, es decir, si se pide

    E(g_izq) = −1/mcm(N_izq, 6),

entonces, entre las 586 formas 2,3-lisas, **solo queda 6A**. Dos ejemplos de por qué fallan las
otras. Para 1⁸2⁸ el vacío vale −(1/24)(8/1 + 8/2) = −(1/24)·12 = −1/2, no −1/6. Para la familia
entera 1^{m₁}2^{m₂} hace falta m₁ + 2m₂ = 24 y m₁ + m₂/2 = 4, es decir 2m₁ + m₂ = 8. Restando
dos veces la segunda ecuación de la primera sale −3m₁ = 8, que no tiene solución natural. Lo mismo
pasa con los órdenes 3 y 4 (`p1_total_order_two`, `p1_total_order_three` y `p1_total_order_four`
en Lean).

Lectura: **F es exactamente la diferencia entre «P1 para la parte izquierda» y «P1 para el giro
entero»**. Pedir que el primer nivel con giro sin masa esté a 1/N, con N el orden de *todo* el
orbifold, ya contiene F. No es una deducción de F, sino una forma más natural de decir lo mismo.

Estado: **comprobado por código (exacto)** y **demostrado en Lean** para los tres órdenes que
violan F.

## 3. R166: el lado derecho de la rama D = 6, con la supersimetría bien impuesta

**El problema con la condición S de R132.** R132 pedía que la simetría de etiquetas dejase
invariante el elemento superior del anillo quiral, ∏ x_j^{k_j}. Su etiqueta vale
Σ χ_j k_j ≡ −2 Σ χ_j (mód 6), porque (k_j + 2)·χ_j ≡ 0. Pero el operador que da la supersimetría
del espacio-tiempo es el flujo espectral *derecho*, que se transforma como la 2-forma holomorfa
Ω de K3, es decir, con el **determinante** det g = e^{2πi Σ χ_j/6} (contando también las fases de
los factores triviales w²). La condición S solo pide det² = 1. La condición correcta es
**det g = 1**, la de un automorfismo simpléctico. Estado: **argumento físico** + literatura
estándar (para modelos de Landau–Ginzburg y de Calabi–Yau, simpléctico ⇔ det = 1).

**La fórmula de Vafa con una simetría insertada.** Sea el potencial Σ x_j^{K_j}, con K_j = k_j + 2,
y sea J la simetría x_j → e^{2πi/K_j} x_j (su orbifold es la GSO de Gepner). Para una simetría de
fases g, la traza sobre los estados fundamentales RR es

    Tr(g) = (1/|J|) Σ_{a, b} ∏_{j : J^a y J^b·g fijan x_j} (1 − K_j).

Para g = 1 da el índice de Witten. **Validación (exacta):** reproduce las trazas de los
automorfismos simplécticos de K3 (Nikulin, Mukai). La cuártica con x₁, x₂ → −x₁, −x₂ da 8 (orden
2). (1)⁶ con (ω, ω²) da 6 (orden 3). La cuártica con (i, −i) da 4 (orden 4). La séxtica doble con
(ζ₆, ζ₆⁻¹) da, en las potencias 1 a 6, **(2, 6, 8, 6, 2, 24)**, que es exactamente 6A.

**Censo (exacto).**

| Condición | c = 6 (D = 6) | c = 9 (D = 4, control) |
|---|---|---|
| canal débil con etiquetas Z₆ (R123) | 6 | 95 |
| + S: etiqueta(superior) = 0 (R132) | 6 | 94 |
| + det g = 1 (supersimetría derecha) | **4** | 82 |
| + g de orden 6 fiel sobre la teoría con GSO (g², g³ ∉ ⟨J⟩) | **2**: (1, 10, 10), (4, 4, 4) | 48 |

* (1, 1, 2, 10) y (1, 1, 4, 4) **no tienen ninguna** simetría de etiquetas con det = 1. Todas
  tienen Σ χ_j ≡ 3 (mód 6): conservan el elemento superior, pero cambian el signo de Ω.
* En (1, 6, 22) y (2, 4, 10), toda simetría de etiquetas con det = 1 tiene su parte de orden 3
  **dentro del grupo de la GSO** ⟨J⟩. Sobre la teoría física actúa con orden 2: su forma sobre
  los 24 estados RR es 1⁸2⁸ (trazas 8, 24, 8, 24, 8, 24). El «6» de las etiquetas solo se ve en el
  trío a, b, que no está en la teoría proyectada.
* En (1, 10, 10) y (4, 4, 4), las simetrías fieles con det = 1 actúan con forma **6A**, y las que no
  son fieles con 1⁸2⁸.
* D = 4 no se ve afectada: quedan 48 portadores fieles con det = 1.

Estado: **comprobado por código (exacto)**. La fórmula de Vafa con inserción es **literatura**
(Vafa 1989; Intriligator y Vafa 1990, no releídos aquí) validada con los casos de Nikulin y Mukai.
Las fases de los sectores con giro se toman triviales, la misma hipótesis que en R149.

**Una advertencia que vale en todas las D.** El trío a (h = 1/6) y b (h = 1/3) tiene carga U(1)
fraccionaria, q = 2h = 1/3 y 2/3. No es local respecto a U (la fase de monodromía es e^{2πi q}) y
la GSO lo elimina, tanto en c = 6 como en c = 9. Además J actúa sobre a con e^{2πi/3}, así que
cambiar g por g·J desplaza las etiquetas (1, 2) a (3, 0). La parte de orden 3 de las etiquetas del
trío *es* su carga R. El canal C vive en el producto sin proyectar, como en R123. Esto no distingue
D = 6 de D = 4, pero es una advertencia sobre C que conviene tener escrita.

## 4. R167: ¿qué mata la rama D = 6 sin F?

| Candidato | ¿Mata D = 6? | Por qué |
|---|---|---|
| F con un solo primo (solo la parte de orden 2, o solo la de orden 3) | **No** | 1⁸2⁸ (orden 2) y 1⁶3⁶ (orden 3) siguen dando D = 6 |
| Flujo espectral (S, o det = 1) + A3 sobre W | **No** | quedan (1, 10, 10) y (4, 4, 4) a la derecha y cuatro formas a la izquierda |
| Quiralidad del espacio-tiempo | **No** | la derecha N = 4 da supersimetría (1, 0) en 6D, que es quiral. Los sectores triviales a la izquierda podrían dar gravitinos de la otra quiralidad, como en R127, pero la proyección del orbifold puede quitarlos: **abierto** |
| Cancelación de anomalías / invariancia modular | **No** | una cuerda coherente en 6D cumple H − V + 29T = 273 automáticamente. El ajuste de niveles a la izquierda lo cumplen las formas con P1. No hemos construido el orbifold asimétrico completo, así que no hay contradicción a la vista |
| Canal fuerte con lado derecho libre (red de rango 4) | **Abierto** | R133: ninguna red de rango 4 con det N ≤ 192. El rango 4 general sigue abierto; además, un lado derecho libre de c = 6 es T⁴, de índice nulo |
| **P1 para el giro completo** | **Sí** | solo 6A (§2); equivale a F |
| **A2′ sobre la K3 derecha** (ruta de R147) | **Sí** | la simetría de etiquetas fiel con det = 1 es 6A sobre K3, con índice torcido 2; A2′ da D − 2 = 2, es decir D = 4 ≠ 6. La no fiel (1⁸2⁸) daría D = 10 ≠ 6 |
| Coincidencia de formas izquierda = derecha (24 bosones = H*(K3), R149) | **Sí** | la izquierda sería 6A, con m₁ = 2 < 4, y A3 sobre W prohíbe D = 6. Pero implica F |

**Veredicto honesto.** D = 6 no se cae sola. Para cerrarla hace falta **una** hipótesis más, y la
más débil que hemos encontrado que no es F con otro nombre es **A2′ aplicada a la teoría interna
derecha**. La ruta de R147 dice lo siguiente. En D = 6 la pieza K3 con el cero en z = 1/6 no está
dentro de una teoría de c = 9: es toda la teoría interna. Su simetría de etiquetas es forzosamente
6A (con det = 1 y orden fiel), así que su índice torcido es 2|1 − ζ₆|² = 2, mientras que D = 6
pediría 4. Con A2′, la dimensión que la K3 «quiere» es 4. Es decir, en esta clase **la propia
derecha de D = 6 apunta a D = 4**: ese es el contenido de R167.

Esto concuerda con R151 (#280). En D = 4, A2′ hay que leerla sobre el factor N = 4 de c = 6
dentro de la teoría de c = 9. En D = 6 ese factor es toda la teoría interna, así que la lectura
no es ambigua.

Estado: tabla **comprobada por código** en las filas de censo; las filas de quiralidad y de
anomalías son **argumento físico**. El veredicto es **heurístico**.

## 5. R168: Lean

En [`lean/FourDStrings/IntrinsicD6.lean`](../lean/FourDStrings/IntrinsicD6.lean), sin `sorry`:

* `internal_perm_iff`: bajar m₁ en D − 2 deja todas las multiplicidades ≥ 0 si y solo si
  D − 2 ≤ m₁ (el lema de R130, en su forma aritmética).
* `sixA_forces_four`: D − 2 ≤ 2, D par y D ≥ 3 dan D = 4 (R131).
* `p1_total_order_two`, `p1_total_order_three` y `p1_total_order_four`: P1 para el giro completo no
  tiene solución con N_izq = 2, 3 o 4 (R165).
* `rank3_two_adic` y `rank3_no_strong_channel`: no existen x, y ≠ 0 ni a, b impares con
  2a·y² = b·x². La valuación 2-ádica es impar a la izquierda (1 + 2v(y)) y par a la derecha
  (2v(x)). Esto es la obstrucción de rango 3 de R133.

Estado: **demostrado en Lean**.

## Lo que no está hecho

* No hemos construido el orbifold asimétrico completo de D = 6 (izquierda 1⁸2⁸, por ejemplo, con
  la derecha (4, 4, 4) y simetría 6A). Por eso no sabemos si los sectores triviales a la izquierda
  dan gravitinos extra. *Hecho después:* ver R180–R183 en
  [intrinsic-core-d6-orbifold.md](intrinsic-core-d6-orbifold.md) (no los dan; D = 6 sobrevive).
* Solo cubrimos Gepner de tipo A con simetrías de fase. R149 encontró en (1)⁶ simetrías de orden 6
  con permutaciones de campos y trazas de 6A, y también trazas (5, −3, 8, −3, 5, 24) que no
  vienen de una permutación. En D = 6 habría que repetir el censo con permutaciones.
* Las fases de los sectores con giro se toman triviales en la fórmula de Vafa (la hipótesis de
  R149). La validación con Nikulin y Mukai la apoya, pero no la demuestra.

## Siguiente paso

1. Construir el orbifold asimétrico mínimo de D = 6 (izquierda 1⁶3⁶ o 1⁸2⁸, derecha (4, 4, 4) con
   6A) y contar los gravitinos de los sectores triviales a la izquierda. Si sobrevive uno de la
   otra quiralidad, la quiralidad mata D = 6 sin F.
2. Escribir A2′ sobre la derecha como un enunciado de dualidad heterótica/IIA (Γ^{20,4} ≅ H*(K3))
   en 6D, donde la K3 es literalmente la teoría interna.
3. Repetir el censo con permutaciones de campos (σ ⋉ fases) en los seis portadores.

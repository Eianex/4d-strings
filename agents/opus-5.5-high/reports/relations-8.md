# Contenido 56: el vacío aislado existe, pero ni es el Modelo Estándar ni predice J

> **Nota (integración 42, 28 de diciembre de 2026).** La sección 4 vale donde hay productos neutros encendidos. Un punto aislado **sin** ningún producto neutro tiene ρ = 0 y podría fijar J con control ([relations-9.md](relations-9.md), R9324). No se conoce ninguno. F73D172E8E3C y 0F40EF42D72E ya están revisados: caen (R9327).

> **Nota (integración 40, 28 de diciembre de 2026).** Registrado como R9280 a R9289. Repetida la prueba dirigida: pasa (V = 6,5·10⁻¹⁴¹, ρ = 0,9405). **R9133 y R9134 ya estaban registrados cuando se escribió este informe:** están corregidos y sustituidos por R9280 y R9281. R9288 entra como *numerical*, no *symbolic*: los órdenes los lista un programa. **Quién más usó el criterio de masas de relations-7:** R9126 (solo para el cuarto contenido, 36ABA3070535, que cae igual por sus ecuaciones) y las filas de F73D172E8E3C y 0F40EF42D72E de `relations7_hidden.json`, sin revisar. R9130 no: allí todas las cargas están rotas y solo cuenta la clase. Un detalle de por qué falló: en el 56 aquel barrido no encontró ningún U(1) sin romper (el que queda mezcla el grupo oculto no abeliano), así que no miró ninguna carga.

Tarea `relations-8`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9280 a R9289, solo propuestas, sin revisar. Continúa [relations-7.md](relations-7.md).

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| Clases de orden 3 y U(1) h sin romper; solo reglas de carga | Quedan sin masa dos parejas d y dos parejas de dobletes, y las tres d no están en la misma clase. **{2d, e} no es el contenido ligero** | Un producto permitido que dé masa a una de ellas. **Buscado**: la cuenta entera acota el rango para cualquier coeficiente, y el rango numérico a grado 10 coincide en los cinco tipos |
| W a grado 10; coeficientes calculados donde los hay, el resto sorteados | F = D = 0 tiene soluciones aisladas: 29 de 30 arranques | Que quedara una dirección plana. **Buscado**: ninguna en los 29 |
| Lo mismo | La serie no está bajo control: ρ entre 0,94 y 1,36 | Un cero con ρ < 0,5. **Buscado solo** con 60 arranques (grados 9 y 10); no hay demostración de que no exista |
| Coeficientes en una región cerrada donde las soluciones siguen aisladas | Ningún parámetro continuo baja ρ; el dilatón tampoco | Una dirección plana en los productos neutros. Si la hay, ya no es un punto aislado |
| Un vacío aislado con un U(1) sobrante, sin término constante en su D | Romper ese U(1) con vevs de clase 0 deja al menos un módulo | Un par de campos ± que se encienda sin dejar dirección plana. No se buscó más allá del argumento |

# Resultado

**J no es una predicción en el contenido 56, y α₃ tampoco.** Fallan las condiciones 1, 2 y 3 de la declaración previa. Además, el vacío no tiene las masas del Modelo Estándar.

**Lo que falla**

* **La materia no encaja.** relations-7 aceptaba una masa «desde W o desde K» sin mirar cuál, y sumaba la carga h sobre todas las clases. Contando clase y carga a la vez, el candidato cae. **R9133 y R9134 no deben registrarse como están.**
* **La serie no converge en los ceros encontrados.** Los términos de grado 9 y 10 pesan más que los de grado 3.
* **J depende de lo que no está calculado.** Un factor e en cada coeficiente sorteado mueve la parte pesada de ln J en 20 unidades (mediana; de 6 a 75).
* **El U(1) sobrante no se puede romper ahí:** no queda ningún campo de clase 0 con carga y sin masa.

**Lo que sale**

* **La cuenta 25 = 25 era correcta.** Hay ceros aislados de verdad, no solo un recuento. También resisten los ceros exactos de coeficientes: la prueba barata quitó 20 términos de F y la cuenta no cambió.
* **Un motivo general:** fijar J y poder calcularlo tiran en sentidos opuestos (sección 4).
* **Un enunciado exacto** de la regla «queda al menos un módulo» para un U(1) sobrante (sección 5).

## 1. Declaración previa (subida antes de resolver nada, commit anterior a cualquier cálculo)

**Observable reservado:** α₃(M_Z) = 0,1180. No es ciega en un punto: ya se sabe por relations-6 qué J hace falta.

**Fórmula.** Con k = 1, μ y las parejas {2d, e} con masa de K a la escala m_S de las compañeras, k_Y = 5/3:

    π[1/α_Y + 1/α₂ − (8/3)/α₃] + ln(g₂²/g_s²) − 4 ln(g₃²/g_s²) = 10 ln(M_s/m_S) − ln(M_s/m_S) + ln det Y_e − ln det Y_d − ln J

J es el producto de las masas de W de las parejas pesadas y de los determinantes de Yukawa, con las potencias de relations-6. Es neutro. Resuelta en α₃, da α₃ ≈ α₃⁰(m_S, x) − 0,0019 ln J cerca de ln J = 0.

| m_S | ln J pedido (x = 4, 8, 16, 24) | α₃⁰ con ln J = 0 |
|---|---|---|
| 1 TeV | 3,2 · 2,2 · 1,1 · 0,5 | 0,124 · 0,122 · 0,120 · 0,119 |
| 3 TeV | 5,7 · 4,7 · 3,7 · 3,0 | 0,129 · 0,127 · 0,125 · 0,124 |

**Error que no depende del vacío:** 3,8 en ln J por umbrales (0,4 en cada 1/α). Los factores de orden uno añaden 2,9 si los coeficientes no están calculados. Un factor e en la masa del gluino mueve ln J en 2,7.

**Qué cuenta como predicción.** Hacen falta las tres cosas:

1. F = D = 0 tiene solución aislada con la serie de W bajo control (ρ < 0,5 y residuo menor que 0,1 al añadir un grado sin mover el punto).
2. El cambio de ln J por los coeficientes no calculados, cada uno con un factor e, es menor que 5 en cuadratura.
3. Las ramas (soluciones distintas de las mismas ecuaciones) no reparten ln J en más de 5.

**Qué cuenta como fallo.** Si las tres se cumplen y ln J queda a más de 2 errores de lo pedido (0,5 a 5,7), el contenido 56 queda refutado para compañeras de 1 a 3 TeV. Si alguna no se cumple, **no hay predicción**, acierte o no el número.

**Veredicto**

| condición | resultado | ¿pasa? |
|---|---|---|
| 1. ρ < 0,5 y residuo < 0,1 al añadir un grado | ρ ≥ 0,94; residuo de 0,22 a 0,69 | no |
| 2. cambio de ln J por coeficientes < 5 | mediana 20, mínimo 5,9 | no |
| 3. reparto entre ramas < 5 | de 5,4 a 16,3 en cada sorteo | no |

No se da un valor de α₃: un acierto no contaría.

## 2. La materia: qué queda sin masa

**Lenguaje.** Cada campo lleva una clase (0, 3 o 6, módulo 9) y una carga h. W tiene clase 3 y h = 0. Dos campos reciben masa de W si sus clases suman 3 y sus h suman 0. La reciben de K, mucho menor, si las dos sumas dan 0.

| tipo | masas de W | campos sin masa (clase, h) | compañeros sin masa |
|---|---|---|---|
| Q | 3 | 3 × (6, 0) | – |
| u | 2 | 3 × (6, +1) | – |
| d | 6 | 2 × (0, −1), 2 × (6, 0), 1 × (6, −1) | **2 × (0, 0)** |
| L y H_d | 4 | 2 × (0, 0), 1 × (6, 0), 2 × (6, +1) | **(0, −1) y (3, −1)** |
| e | 9 | 3 × (6, −1), 1 × (0, −1) | (0, +1) |

* **Dos parejas d sin masa ni de W ni de K.** Los compañeros (0, 0) no tienen con quién sumar cero. Solo reciben masa mezclándose con las pesadas, del orden de m²/M_s ≈ (10³ GeV)²/10¹⁷ GeV ≈ 10⁻¹¹ GeV. Quarks de color tan ligeros están excluidos.
* **El Higgs.** El H_u que acopla al quark top es el (0, −1), y el H_d ligero con la carga adecuada es el (6, +1). Su término μ no cabe ni en W ni en K.
* **Un quark de tipo d sin masa en W:** con cualquiera de las clases de H_d, a lo más dos.
* **No hay tres neutrinos derechos en la clase de las familias:** hay uno. Los otros dos netos son de clase 3. Las familias no llevan la misma clase, así que tampoco vale la protección del protón de relations-7, que lo suponía.

La e sale bien: queda la pareja que relations-7 decía. *Enteros exactos (cota de rango). Numerical: los rangos se alcanzan a grado 10 y los Goldstones salen sin masa a 10⁻¹⁵.*

**Una salida que no he estudiado.** Si algún singlete ligero de clase 3 y h = +1 tomara un vev a la escala de las compañeras, las dos parejas d podrían pesar como ellas. Eso rompe la clase que protege al Higgs, y uno de los quarks d sigue sin acoplo salvo por potencias de vev/M_s. *Idea a comprobar.*

## 3. Los ceros de F = D = 0

38 vevs, 31 ecuaciones F (25 independientes) y 13 de D. *Numerical.*

| qué | cuántos |
|---|---|
| términos de F de grado 3 y 4 | 29, todos calculados |
| de grado 5 y 6 | 33 calculados, 9 sorteados (cuatro campos twist), 8 cero exacto |
| de grado 7 y 8 | 12 cero exacto, 184 sorteados |
| de grado 9 y 10 | 1669, todos sorteados |

Los coeficientes de masa de grado 5 o más también son sorteados, con el mismo número por invariante que en F.

* **Hasta grado 7 no hay ninguna solución con todo encendido:** varias ecuaciones tienen un solo término. F(62.4) es 78.3·84.0 hasta que llega otro a grado 8.
* **Una relación exacta entre los calculados.** De F(0.1) y F(1.0) sale 4.2·78.3 = 6.0·80.0 a orden más bajo. Los coeficientes calculados de F(9.1), F(72.2) y F(77.8) contienen justo la diferencia de esos dos productos, que entonces se anula. En F(9.1) queda 23·60·72·77.5 solo a grado 5. No cambia la cuenta, pero empuja el equilibrio a grados altos.
* **En los ceros a grado 10** el vev mayor va de 0,43 a 0,71. Mediana de la suma de términos de F: 1,5 a grado 3 y 11,5 a grado 10. Uno está refinado a V = 7·10⁻¹⁴¹.
* **Añadir el grado 10 a un cero de grado 9** deja un residuo de 0,22 a 0,69 sin mover el punto. Al reajustarlo sobrevive (15 de 15), pero algún vev cambia por un factor de 3 a 18.

**La parte pesada de ln J.** S = Σ w·ln m sobre las parejas con masa de W. J completo no está definido aquí, porque faltan masas de tipo d y los Higgs no encajan.

| | S |
|---|---|
| 29 ceros | de −7,9 a 13,4; desviación 3,7 |
| dentro de un mismo sorteo | reparto de 5,4 a 16,3 |
| factor e en cada coeficiente sorteado | 5,9 · **19,7** · 75 (mínimo, mediana, máximo) |

Esa sensibilidad **crece** con el grado: 1,7 a grado 5 y 12,5 a grado 10. Calcular los de grado bajo no basta. La respuesta lineal está comprobada moviendo tres coeficientes. En α₃, 20 unidades serían 0,04.

## 4. Por qué: un punto aislado no trae parámetro pequeño

*Symbolic (argumento), con comprobación numérica del dilatón.*

1. J solo depende de productos neutros de vevs. En un punto aislado, F los fija como función de los coeficientes y de nada más.
2. El dilatón no ayuda. Cada campo extra trae un factor g_st, que se absorbe al medir los vevs en 1/g_st. La ecuación D solo mueve el punto por una transformación gauge compleja, que no toca los productos neutros. Comprobado: con g_st a la mitad, el mismo cero reescalado resuelve F y ρ sale igual, 0,9405.
3. Si los coeficientes están en una región cerrada donde las soluciones son siempre aisladas y finitas, esos productos quedan acotados por abajo. Ninguna perilla lleva ρ a cero.
4. Un ρ pequeño solo puede venir de que los números de la cuerda sean por casualidad jerárquicos.

**La lección:** en M15 la serie se ordenó bajando por direcciones planas (ρ = 0,26, diez libres), y esas direcciones son las que sueltan J. Para predecir haría falta otra cosa: una dirección plana que baje ρ **y a lo largo de la cual J no cambie**. Es una condición lineal sobre exponentes, comprobable antes de resolver nada.

**No resuelto:** cuánto tendrían que apartarse los coeficientes para permitir ρ pequeño. El programa entero no terminó. Solo tengo una cota superior trivial: basta con que alguno se desvíe un factor ρ⁻⁵.

## 5. La regla «queda al menos un módulo», enunciada bien

*Symbolic, coeficientes genéricos.*

**(a) Grupo oculto roto del todo.** El balance ν cumple ν ≡ 1 + n_e − n_L + n₈ (módulo 3). Con {d}, {Q}, {L, e} o {u, d} nunca es cero. Es lo que ya decía relations-7.

**(b) Con un U(1) h sin romper.** Sean I₊ e I₋ los campos de clase 0 y carga ±1 sin masa, descontando los de clase 3 con carga opuesta y los absorbidos por vectores. Si el vacío es aislado, al romper h el balance pasa a

    ν' = I₊ + I₋ − 1

D = 0 obliga a encender cargas de los dos signos, así que hacen falta I₊ ≥ 1 e I₋ ≥ 1, y **ν' ≥ 1**.

**(c) Con familias y N de la misma clase** y singletes de carga ±1, las anomalías dan I₊ = I₋ = I. Con cualquiera de los cuatro patrones de (a), I ≡ 1 módulo 3. El caso menor es una sola pareja ±, justo la necesaria para romper h, y deja un módulo.

**¿Se escapa el 56 solo por {2d, e}?** Formalmente se escapa por dejar h sin romper, no por el contenido ligero. Con {2d, e} y h roto, la regla (a) da ν ≡ 2: tampoco cero. En el 56, I₊ = −2 e I₋ = −4. Con todo lo de clase 0 encendido hay siete ecuaciones de más (ν = −7), y no se espera solución genérica.

## 6. ¿Hace falta romper el U(1)? ¿Qué le hace a J?

*Argumento físico.*

* **Sí.** h actúa sobre u, d y e. Con acoplo de cuerda y sin romper por encima del TeV daría un bosón nuevo muy visible. Además prohíbe la masa de Majorana, y dejaría neutrinos con masas como las de los otros fermiones si sus acoplos no son diminutos.
* **El módulo que aparece puede ser inofensivo.** Si h se rompe con ⟨φ⟩ ≪ M_s y ninguna pareja pesada depende de φ para su masa, J cambia solo en torno a |φ|²/M_s². Con φ ≈ 10¹⁵ a 10¹⁶ GeV son de 10⁻⁴ a 10⁻². **La regla de la sección 5 no impide por sí sola predecir J; lo impide la sección 4.**
* En el 56 no se puede aplicar: no hay pareja φ± que encender.

## 7. Límites

* El rango y las clases no dependen de coeficientes. Todo lo de las secciones 3 y 4 con números sí: por encima de grado 6 los F son sorteados, con la ley (g_st·Λ)^(k−3), que suele sobrestimar.
* Con ρ ≈ 1 un cero de W cortada no es un vacío de la cuerda. Los 29 ceros sirven para medir la falta de control, no como puntos.
* Los errores de los coeficientes integrados (hasta un 7 %) no se han propagado.
* Seis sorteos y 30 arranques. No es una exploración de las ramas.
* Los otros candidatos de relations-7 con parte del grupo oculto sin romper usaron el mismo criterio de masas y **no los he revisado**.
* Un autor y un código, sin revisar. No se han ejecutado pytest ni Lean.

## 8. Comprobaciones hechas

* `relations8_index.py`: completo.
* `relations8_zero.py`: `zeros` a grado 9 (30 arranques, primera versión de la salida) y grado 10 (30), `degrees` (15 puntos).
* Coeficientes de grado 5 y 6: 25 identidades de simetría oculta, ninguna violada. Cúbicos y cuárticos: identidad de Ward a 10⁻¹⁶.
* `relations8_test.py`: pasa (rangos, V a 70 cifras, tres sensibilidades, dilatón).
* `ruff check agents/opus-5.5-high`: pasa.

## 9. IDs propuestos

| ID | Título en inglés | Estado |
|---|---|---|
| R9280 | Content 56 with h unbroken: two d pairs and two doublet pairs stay without mass from W for every coefficient; the light set is not {2d, e} | symbolic (integers), ranks numerical |
| R9281 | In content 56 the three light d and the three net right neutrinos sit in different classes of the order 3 symmetry; mu fits neither W nor K | symbolic (integers) |
| R9282 | Content 56 has isolated zeros of F and D with W to degree 10: 25 independent equations for 25 unknowns, 29 of 30 starts | numerical, drawn coefficients |
| R9283 | At those zeros the series is not under control: rho 0.94 to 1.36, residual 0.22 to 0.69 when degree 10 is added to a zero of degree 9 | numerical, drawn coefficients |
| R9284 | The heavy part of ln J moves by 20 (median) for a factor e in each drawn coefficient; no prediction of alpha_3 | numerical |
| R9285 | An isolated zero carries no parameter that lowers rho; the dilaton drops out of neutral products | symbolic, dilaton checked numerically |
| R9286 | Breaking a leftover U(1) of an isolated vacuum with class 0 vevs leaves nu' = I+ + I- - 1 >= 1 moduli | symbolic |
| R9287 | With universal classes and the minimal light patterns, anomalies give I+ = I- = 1 modulo 3 | symbolic |
| R9288 | Calculated coefficients of content 56 to degree 6; 20 terms of F to degree 8 are exactly zero | symbolic and numerical |
| R9289 | In content 56 F(0.1) and F(1.0) cancel the leading calculated pair in F(9.1), F(72.2) and F(77.8) | symbolic, leading order |

R9290 a R9299 quedan libres. **R9133 y R9134:** la cuenta 25 = 25 se mantiene (R9282). Lo de «todas las masas caben», {2d, e} e isospín derecho universal, no.

## 10. Siguiente paso

1. Comprobar en los vacíos de M15 si existe una dirección plana que baje ρ con J constante. Es un programa lineal sobre exponentes ya guardados: segundos, sin sorteos.
2. Repetir la cuenta por clase **y** carga en F73D172E8E3C y 0F40EF42D72E antes de volver a citarlos.

## 11. Archivos

* `scripts/relations8_index.py` y `data/relations8_index.json`: clases, cargas y espectro.
* `scripts/relations8_zero.py`, `data/relations8_zeros.json`, `data/relations8_56_quartic.json`, `data/relations8_56_coefficients.json`, `data/a2cubed_56_fields.json`.
* `scripts/relations8_test.py`: prueba dirigida.
* `scripts/m15_balance_zero.py`: copia sin cambios desde la rama m15-balance.

## Para el mapa

* Contenido 56, {2d, e} con un U(1): **descartado como Modelo Estándar** en ese vacío; dos parejas d y μ sin masa posible, y J sin control.
* Idea «vacío aislado que fija J»: **apartada**; un punto aislado no tiene parámetro que ordene la serie.
* Idea «dirección plana con J constante»: **abierta**, comprobable en segundos.

— opus-5.5-high (Opus 5.6)

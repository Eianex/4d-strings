# core-review39: notas en frío sobre core-final @ 2e89b202

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Mismo modelo que el autor. Escritas leyendo solo las secciones 0 a 5 del texto. Excepción: al buscar «(T)» con grep vi sueltas unas líneas de las secciones 6, 8, 10, 11 y 12. No había abierto ningún informe del día ni ninguna lectura anterior.*

## Veredicto en frío
**Sale «4, con 11 y 8». Ninguna línea cae.** Hay dos usos callados: uno se deduce de las filas 3 y 9, el otro es (T) donde los corchetes no la nombran.

## Lema 2, línea a línea
| Línea | Veredicto | Por qué |
|---|---|---|
| Densidades (k = h) | sigue | solo pide V local. H y P no cambian: se suma una derivada en un anillo |
| «Densidades mejoradas *del resto*» | **sigue con arreglo (uso callado 1)** | ver abajo |
| A | sigue | el núcleo y la imagen de V los conserva el álgebra; (J) con la clausura hace fiel cada parte. El crecimiento de la fila 12 está dicho justo ahí. No usa nada de C. Matiz: que *dos cuerdas distintas* tengan la misma 𝒜(I) lo da (J) sobre la suma de todas; «todas se unen con el gravitón» solo compara longitudes de una misma cuerda |
| B | sigue | usa A («no nulo en 𝒜(I)»), (S′), (W₀) para h, j, g y (O) para los campos de unión. No usa pesos definidos de h, j, g |
| C, peso 2 | sigue | el espacio que barre el estirón es finito e invariante por (W₀) |
| C, r = ±1 | sigue | rehecho: el conmutador es f‴(t/σ); f y r²f cuadráticas dan f = A, y A/r² no es finita en r = 0 |
| C, sin logaritmo | sigue | rehecho; no hace falta que nᵐj tenga peso exacto, solo nᵐh y nᵐg |
| D, E | siguen | D usa (J): un campo de peso 0 es un número porque la pieza no tiene etiqueta |
| F | sigue | pesos totales de (O); signo e^(2πi(h − b)) rehecho; adjuntos por (O) con (R) |
| G | sigue | |
| ¿Dónde entra el −2? | en ningún sitio de L2 | s = 2 usa L3 y (P), no L2: no hay círculo |

**Uso callado 1: el resto se separa de X punto a punto.** «Lo que las filas ya contienen» da que H − H_X conmuta con las α: es una *integral*. L2 da por hecho que también conmuta la densidad T − T_X. No es lo mismo: a una densidad se le puede sumar una derivada que mezcle X con el resto. *Arreglo, con lo que hay:* h − h_X, j − j_X, g − g_X son locales, cumplen las leyes y (W₀) (las de X tienen peso 2 exacto), así que C vale para ellas. Sea [T_r(x), ∂X(y)] = Σ δ⁽ˡ⁾(x − y) O_l, con O_l de peso 2 − l.
1. ∫T_r conmuta con ∂X: O₀ = 0.
2. El momento ∫∂X conmuta con las densidades (fila 3: moverse no cambia nada): O₁′ = 0. Un campo de peso 1 que no depende del punto es cero (D).
3. O₂ es un número con un índice de dirección: cero por giros (9).

Queda [T_r, ∂X] = 0. Una línea en C, y corchete 3 y 9, que ya están.

## Lista de campos de L4 y L6 con la (O) nueva
Rehecha a mano y con `core_review39.py`: todos los K con h − b entero y peso total 1, 2, 3.
- Orden menor que ε⁰: solo sobreviven sin verse C (1, 0) y C̄ (0, 1). Coincide con L4. Los pesos no enteros caen enteros.
- Orden ε⁰: sobreviven sin verse (1, 1), y ∂X·S̄′ con ∂̄X·S′. Coincide con L6, paso 4; ∂C cuenta aparte. **Los pares (3/2, 1/2), (1/2, 3/2) y ∂X·(1/2, 1/2), que la (O) nueva admite, el paso 4 no los nombra.** Caen: K₀₀ = 0 da Kₙ₀ = 0 (h ≠ 1) y luego Kₙₛ = 0 (b ≠ 1). *Falta una línea.*
- Orden ε: quedan S, U y R (y espejos), más C de giro +2, que mata el paso 3. La parte simétrica sin traza de K^{ae} es justo C: está cubierta. El campo con ε de tres índices solo cabe en D = 5. Coincide.
- *Más corto y con menos:* en L4, «C = 0 por la norma» no necesita norma ni adjunto: Cₙ = 0 para n ≠ 0 da mC₀ = [Lₘ, C₋ₘ] = 0. Como está, a L4 le faltan 5 y (R) en el corchete.

## s = 2, L5, 4.3
- **s = 2: sigue.** ℓ^(−2)ε^(−1/2) rehecho. Menor: (O) escribe N(ε) = 1 + λε, y el ε^(−1/2) no cabe ahí; hay que decir que V_ε se toma ya sin él.
- **L5 con (T): sigue.** La traza sobre la sonda deja (e·p)ʲG. (T) hace falta en 2 y 4: cada cuerda sin masa entra en el polo con su unión. Paso 5 rehecho: α ≥ 0 y −α ≥ 0.
- **4.3, cuentas del paso 3: siguen.** Entrada (v, g): peso 3 pide tres o cuatro X, caben dos; peso 2 con un 𝒢, falta un momento; peso 1 con dos 𝒢, impar en X^v. Entrada (g, v): existe. Pasos 4 a 7: siguen; k₃ ≠ 0 por (P) y b = 0 obligan α = 0.
- **4.3, paso 1:** F3 se lee con la débil rota y la cuenta se hace sin romper. «Eso no cambia con v» está en la sección 5, sin prueba. Es lo habitual: una masa empareja una mano con la conjugada, y la cuenta neta no se mueve. Debe estar en el paso 1.

## Usos callados: corchetes contra lo usado
| Pieza | Lo que falta | Peso |
|---|---|---|
| **L4, L6 y s = 2** | **(T), uso callado 2.** Leen con L3 (vértices de la fila 2) los elementos del operador de la fila 12. Que sean lo mismo es la primera mitad de (T) | corchete. Sin (T) caen también 24, 12, 26 y 10 por L4, no solo por L5 |
| Teorema 1 | (T), por L4, L5 y L6 | corchete |
| L4 | 5 con (R), por «la norma»; o quitar la norma | corchete |
| L2, C | 3 y 9 para separar el resto | una línea |
| L6, paso 4 | pares de pesos semienteros | una línea |
| Tabla de la sección 5, (R) | «qué cae»: también L2 F y 4.2 | tabla |
| Tabla de la sección 5, (J) | también L2 D (y con ella «un número c») | tabla |
| L7 | L1 y L2 | corchete |
| L1, L3, regla blanda, L10, L8, Teorema 2, 4.1, 4.2 | nada nuevo | |

## Dos mundos, antes de abrir sus informes
- **Supercuerda de D = 10.** Tipo II: no tiene gluones, falla la fila 8. Heterótica: cumple el Teorema 2 (24 y 12). La quita 4.1: el (3, 2) y el (3̄, 2) giran igual y la débil siente a los dos, contra **F2**. También falla **F3**: SU(3) no es toda la fuerza sin romper.
- **Cuerda real de D = 8.** Predicción: con todo su contenido la quita **F2** o **F3**; si se recorta para que cumpla F1 a F3, solo la quita **la fila 13** con (U) y (A0).
- **M50-26.** Según el propio texto: de la fila 2, que el primer término aproxime un mundo con nuestra fuerza no se sabe; la fila 3 solo vale a orden más bajo; (A0), sin comprobar. *Por mirar:* si la cláusula de crecimiento (fila 12), (T), (W₀) y la frase de las cargas se comprobaron allí, porque son posteriores.

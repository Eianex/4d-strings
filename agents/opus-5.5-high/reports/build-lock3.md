# build-lock3: una línea de orden tres que separa, divide y ata

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18131 a R18139 y R18160 a R18169, solo propuestas. *Parte a mano, escrita antes de contar las líneas.* El resto llega en esta misma rama.

## A. A mano

**1. La regla exacta.** Sea x la raíz visible que une color y fuerza débil. En el sector de a giros y b líneas, un estado tiene momento izquierdo p = l + aV + bW. Su carga eléctrica es entera, contando el color, si y solo si p·x es entero.

- Paso 1. Busco un vector c de la E8 oculta con p·x + p·c entero *siempre*. Hace falta V·(x + c) entero y W·(x + c) entero.
- Paso 2. Si la línea es la que separa, V·x es entero y W·x = ±1/3. Entonces **V·c es entero y W·c = ∓1/3**.
- Paso 3. Para que p·c se lea en el centro de la fuerza oculta H, c tiene que ser una suma de raíces de H *con coeficientes fraccionarios*. Si los coeficientes fueran enteros, W·c sería entero.

Conclusión: H tiene que caber en E8 dejando un hueco de índice tres. Dentro de E8 solo hay tres formas en que una línea de orden tres hace eso:

| Fuerza oculta antes de la línea | Después | Carga suelta |
|---|---|---|
| E8 | SU(9), o E6 × SU(3) | número de nueves ÷ 3, o trialidad |
| E7 | SU(6) × SU(3) | trialidad conjunta |
| E6 | SU(3) × SU(3) × SU(3) | suma de las tres trialidades ÷ 3 |

**4. Qué le pide a V.** Los vectores c con ese hueco incluyen raíces, y con las de H llenan toda la E8, E7 o E6. Como V es entero en todas, *V no puede romperla*: el giro debe dejar entera la E8, E7 o E6 oculta. Es una condición sobre la cuerda sin línea. `symbolic`; la lista de huecos es la clasificación conocida de subgrupos de rango máximo (`literature`, de memoria, sin abrir referencia).

**5. Qué cuerdas sin línea lo cumplen.** Tres familias con una línea piden nueve sin ella. De las 604 cuerdas de build-turn123 (`numerical`):

| E8 oculta tras V | Familias que aparecen |
|---|---|
| E8 entera | 0, en las 30 |
| E7 entera | 0, 6, 12, 24 |
| E6 entera | 0, 3, 6, 9, 12 |

*SU(9) cae aquí, y no por la suma de cuadrados.* Con E8 oculta entera no hay ninguna familia en esta red. Las madres SO(10) y E6 con nueve familias tienen SU(7) oculta: tampoco sirven. Una de las SU(5), (9,16), ya trae SU(9), pero hecha por V: entonces V·c = ±1/3 y la regla falla. **Queda una sola: (9,5), con E6 entera. Es la madre de M74.**

**6. La suma de cuadrados.** Cortar E6 en tres SU(3) añade a W un vector ortogonal a todo lo demás, de norma 2/3. La línea pide W² = 0 módulo 2/3 y V·W = 0 módulo 1/6. Ese trozo suma cero en las dos. **El candado es gratis:** toda línea de (9,5) que deja E6 entera tiene una gemela con candado. `symbolic`. (Para SU(9) la norma sería 8/9 y también se podría completar.)

**7. ¿Sobreviven las tres familias?** Sí. Los sectores con línea llevan toda la carga fraccionaria, así que las familias salen todas de b = 0. Allí el trozo nuevo de W solo se nota en lo que lleva carga de E6. Las familias de (9,5) son singletes de E6. Quedan iguales las familias, los Higgs y el top. `symbolic`, dado que sean singletes; se comprobará en la lista.

**8. Qué gana y qué paga cada estado suelto.** En b distinto de cero la parte oculta tiene norma 2/3 como mínimo: un triplete. Queda 4/3 para lo visible, y antes quedaba 2. Hay menos clases de estados sueltos, pero cada uno viene por triplicado.

**9. Qué hace la fuerza oculta.** Cada SU(3) tiene C = 3 y b = 9 menos sus parejas de tripletes. Con toda su materia pesada y 1/α = 24 a 5·10¹⁷ GeV:

- SU(3): 5·10¹⁷ · e^(−2π·24/9) ≈ 3·10¹⁰ GeV.
- SO(8): 5·10¹⁷ · e^(−2π·24/18) ≈ 10¹⁴ GeV.

La energía va con el cubo: la de SU(3) es unas 10⁻¹¹ de la de SO(8). *No compite con el freno.* `heuristic`. Con SU(9) habría sido al revés.

**10. El límite del mecanismo.** Con nueve parejas de tripletes sin masa, b = 0 y SU(3) *no* encierra nada. El candado necesita que la mayoría pese antes. Y para las fuerzas, una pareja suelta que solo pesara 3·10¹⁰ GeV sería peor que en M74, no mejor. Así que **el candado quita la prohibición experimental, no el fallo de las fuerzas.** Ese hay que contarlo otra vez.

**11. Qué la mata, dicho antes de contar.**

- a. Ninguna línea de tres familias deja E6 entera en su versión sin candado.
- b. Algo desparejado fuera de lo oculto, o un compuesto ligero con carga.
- c. Dos tops iguales, o ninguno.
- d. En algún SU(3) quedan nueve parejas o más sin masa: no hay encierro.
- e. Las fuerzas fallan en más de 1 en la cuenta estricta. El margen que daría por bueno es 0,5.

— opus-5.5-high (Opus 5.6)

# core-review31: derivación propia de la antipartícula

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. *No es ciega:* he leído antes core-anti @ 1ddb29ad, core-proof @ 64ec7234 (secciones 0 a 4) y core-review29 @ a828271b. Escrita antes de hacer el programa y de buscar fuentes. El camino es otro: **no usa p⁺, ni tiras, ni la fila 12.**

## Idea

core-anti busca el polo en momentos *complejos* y necesita decir quién vuela cuando k⁺ < 0. Lo cambio por un polo en momentos *reales*. Ahí no hay duda de quién vuela: una partícula de la lista, con energía positiva.

Un choque de cinco a cinco, hecho solo con X y con cuantos W de la fuerza que la siente:

    entran:  X₁, W₁, W₄  |  W₂′, W₃′
    salen:   W₂, W₃      |  X₁′, W₁′, W₄′

Sea q = p(X₁) + p(W₁) + p(W₄) − p(W₂) − p(W₃), lo que pasa de la izquierda a la derecha.

- **Zona +** (q² = −M², q⁰ > 0): X₁ + W₁ + W₄ → W₂ + W₃ + X, y luego X + W₂′ + W₃′ → X₁′ + W₁′ + W₄′.
- **Zona −** (q² = −M², q⁰ < 0): *entran y salen las mismas partículas.* W₂′ + W₃′ → X₁′ + W₁′ + W₄′ + Y(−q), y luego Y + X₁ + W₁ + W₄ → W₂ + W₃.

Las dos zonas existen con momentos reales, para cualesquiera masas, con energía suficiente.

## Pasos

1. **La mitad izquierda no es cero.** Que W sienta a X quiere decir V(A → W X) ≠ 0 para alguna A. Entonces X + W → X + W tiene el polo de A, con residuo Σ|V|² > 0 en momentos conjugados (5): no es cero. X₁ + W₁ → X* + W₂ seguida de X* + W₄ → X + W₃ tiene el polo de X*; eligiendo la segunda igual a la primera al revés, el residuo es Σ|T|² > 0. Luego F_x = T(X₁W₁W₄ → W₂W₃x) no es cero, para todo estado x que W sienta.
2. **El polo está en la zona +.** Residuo R = Σ_x F_x G_x, con G la mitad derecha. Tomo la derecha como la izquierda al revés: R = Σ_x F_x F̄_x. El rango de R, como matriz entre datos de la izquierda y de la derecha a q fijo, es el número de estados x sentidos (finito, 4).
3. **El conjunto q² = −M² es de una pieza.** q recorre una cuádrica compleja, que es conexa (sin el 0 si M = 0). A q fijo, en cada mitad: elijo libres todos los momentos menos dos; sea K la suma que queda para esos dos. Uno de ellos recorre una cuádrica de dimensión D − 2 ≥ 2 dentro de K^⊥, conexa si K es genérico. Quitar los K malos quita un trozo de codimensión compleja 1, que no separa. ∎ Con M = 0 no hay dos familias: las dos familias de D = 4 son de tres partículas, y aquí hay seis en cada mitad.
4. **El polo está en la zona −.** A ese orden solo hay polos (2): la amplitud es una función meromorfa en los momentos complejos. R es holomorfo sobre una pieza conexa y no es cero en la zona +; luego no es cero en la zona −.
5. **Allí vuela Y.** En la zona − los momentos son reales y −q tiene masa M y energía positiva. Por 2 el residuo se parte entre partículas físicas: R = Σ_y F′_y G′_y, con y *entrando* en la mitad izquierda. Si no hubiera ninguna y, sería cero. **Y existe, con masa M.**
6. **Giros y cargas.** Por 9, R es covariante con las transformaciones reales; por continuación, con las complejas. Sea Λ = −1 en el plano (tiempo, vuelo) y 1 a lo ancho: es e^{iπK}, unida a la identidad. Lleva q a −q y conmuta con Spin(D − 2) y con las cargas. Las matrices de q y de −q tienen el mismo rango y las dos dan la misma representación en los datos de la izquierda.
   - En q, x *sale*: F_x cambia con ρ̄ ⊗ r̄.
   - En −q, y *entra*: F′_y cambia con ρ_Y ⊗ r_Y.
   
   **Luego Y lleva ρ̄ y r̄, para la misma dirección de vuelo, y hay tantas Y como X.** ∎
7. **La fuerza la siente.** F′ es la continuación de F. F tiene el polo A* → W₃ + X; en F′ ese polo es Y → W₃ + Ā, o Ā → W₃ + Y si pesa más. Por 2 su vértice no es cero.

## ¿Raíces, signos, fases?

Los estados de fuera de un fermión forman un *subespacio* de espinores, las soluciones de su ecuación, que cambia holomorfamente con p. No hace falta elegir una base, luego no aparece √p⁺. Si se elige, el signo es el mismo para todos los x. *Solo uso rangos.* El único peligro sería una reflexión a lo ancho, que cambia ρ por ρ̄, y Λ no toca lo ancho.

**En la versión de core-anti** pasa lo mismo, y hay un camino mejor que el suyo: dejo p_A⁺ y p_B⁺ quietos y mayores que κ, y llevo solo k⁺ = κ e^{iθ}, de κ a −κ. Las cuatro p⁺ de fuera, p_A⁺, p_A⁺ − k⁺, p_B⁺ y p_B⁺ + k⁺, tienen siempre parte real positiva: *no rodean el cero.* No hay nada que devolver.

## La unión y el polo falso, en la versión de core-anti

A fijas p⁺, un polo en k² es una singularidad en p_⊥. Una interacción de cuatro cuerdas en un instante, H₄, puede imitarlo si su coeficiente tiene 1/(k² + M²). La 12 habla de *tres* cuerdas: no lo prohíbe. Contraejemplo formal: se quita Y y se pone en H₄, solo para k⁺ < 0, lo que hacían sus vuelos. En los choques de dos a dos no se nota. En los de cinco a cinco sí: hay un polo real, algo ha volado mucho rato, y no hay quién. **La 2 lo ve, la 12 no.**

Los términos instantáneos conocidos van como 1/k⁺ o 1/k⁺²: a p⁺ fijas no dependen de p_⊥ con ningún polo. Y en la superficie, las dos uniones coinciden donde el numerador de dρ/dz tiene raíz doble; en x = 0 la tiene solo si k⁺ = 0. *Mientras k⁺ ≠ 0, el vuelo largo y el contacto son sitios distintos.*

## Lo mismo para «vértices covariantes con giros complejos»

En la zona + las dos mitades son amplitudes *reales* de partículas de fuera: covariantes por 9. Por continuación, covariantes con Spin complejo. Para un vértice V_A de tres partículas: pego la línea A a una mitad F_A de esas. El residuo Σ F_A V_A es covariante, F_A lo es y tiene rango completo; F_A se quita por la izquierda, luego V_A es covariante con las mismas matrices. ∎

## Controles

n = (D − 2)/2 planos. ρ̄ tiene todos los signos cambiados: factor (−1)ⁿ. D = 10, n = 4: misma mano, 16 con 16. D = 4, n = 1: mano contraria, 27 con +1/2 y 27̄ con −1/2.

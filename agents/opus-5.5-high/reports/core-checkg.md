**A: BIEN. La forma de 𝒢 es correcta en los dos lados; falta escribir tres condiciones de uso. B: BIEN. La compacidad sale de (S′), con cuatro líneas que faltaban.** *El 24 con coste 1 y el 12 con coste 1/2 no se mueven, y no aparece ninguna suposición nueva.* A: a mano y por programa. B: solo a mano. Un autor, del mismo modelo que escribió core-final.

- **Eslabón de la ley:** los lemas 4 y 2 B, de los que cuelgan 24, 12, 26 y 10. **Decisión en 4D que cambia:** se quitan dos puntos de la lista «no comprobado por nadie».
- **Impuesto:** las 11 filas y las 8 suposiciones con nombre de core-final. Aquí se usan (O), (W), (S′) y (J).
- **Deducido:** la fórmula de 𝒢, salvo un número común sin efecto, y la existencia del estado límite de L2 B.
- **Seguir o cerrar:** los dos puntos se cierran. *Las suposiciones siguen sin comprobar.*

> **Nota del 31 de diciembre de 2026, integración 100.** Registrado como R16320 a R16325. Sus frases están en `core-final`. Programa repetido, mismos números.

# core-checkg: los dos eslabones que nadie había comprobado

## Para el propietario

**Primera pregunta: ¿qué nota una cuerda larga cuando se le une una muy corta?**

1. *La cuerda larga crece un poco.* Medía 1 − ε y pasa a medir 1. El trozo nuevo, de longitud ε, entra justo en el punto de unión.
2. *Los demás puntos se corren.* Para comparar el antes y el después se estira el círculo pequeño hasta el tamaño del grande. El corrimiento cambia poco a poco al dar la vuelta, y salta de golpe en la unión: es un diente de sierra.
3. *Un diente de sierra es una suma de ondas.* La primera pesa 1, la segunda 1/2, la tercera 1/3, y así sigue. De ahí sale el 1/n de la fórmula.
4. *Lo he comparado con la cuerda libre, donde la unión se conoce exacta.* Coinciden los 260 casos del lado de 24 y los 340 del lado de 12. En el lado de 12 hace falta además la pieza del giro propio. *El texto ya la tenía.*

**Qué significa:** la cuenta «sitio = 24 × coste» parte de una fórmula correcta.

**Segunda pregunta: ¿existe de verdad la «cuerda infinitamente larga» que usa la prueba?**

1. Se toma una cuerda en calma y se alarga cada vez más, mirando siempre el mismo trozo.
2. La suposición (S′) dice que cada medida en ese trozo queda entre dos topes. Una lista de números con tope tiene siempre una parte que se acerca a un valor.
3. Se hace lo mismo con todas las medidas a la vez. Los valores a los que se acercan forman el estado de la cuerda infinita.

**Qué significa:** ese paso no esconde otra suposición. *Pero (S′) sigue siendo una suposición: aquí no se demuestra.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16320 a R16325, propuestas. Leído: core-final @ 9b4699c9 (secciones 0, 1, 2, 5 y 7), las líneas sobre 𝒢 y L2 B de fcc843cf, y core-review32 @ 223fc348. La derivación de la sección 1.1 se hizo antes de abrir core-final. El brief ya daba la fórmula, así que no fue a ciegas.*

## 1. A, la forma de 𝒢

### 1.1. Derivación por el mapa del corte

Longitudes: ε y 1 − ε entran, 1 sale. Con z = e^w en el plano, la banda cortada es

> ρ = (1 − ε) ln z + ε ln(z − 1).

1. **Cuerda que sale,** |z| > 1: ρ = w − ε Σₙ﹥₀ e^(−nw)/n. Su coordenada propia es z(1 − ε Σ z^(−n)/n). El estado que sale queda multiplicado, a su derecha, por 1 − ε Σ L₋ₙ/n.
2. **Cuerda larga que entra,** |z| < 1: ρ = (1 − ε)w − ε Σₙ﹥₀ e^(nw)/n + una constante. El estado que entra queda multiplicado por 1 + ε Σ Lₙ/n.
3. **Junto:** (1 − ε ΣL₋ₙ/n) W(1) (1 + ε ΣLₙ/n). El primer orden es W(1) ΣLₙ/n − ΣL₋ₙ/n W(1).
4. **Proyección.** Con q_⊥ = q⁻ = 0, los dos lados cumplen L₀ = a antes y después. *Solo queda la parte que no cambia el nivel:*

> 𝒢(W) = Σₙ﹥₀ (1/n)(W₋ₙLₙ − L₋ₙWₙ), y su espejo.

Los signos son los del texto. Para la cuerda corta que sale en vez de entrar, 𝒢 cambia de signo. *Es coherente con (R):* con Wₙ† = W₋ₙ, 𝒢 es antihermítico.

### 1.2. Derivación en tiempo real, sin seguir la superficie a tiempo imaginario

core-final advierte que ninguna fila da el tiempo imaginario. No hace falta:

1. Llevar el anillo de longitud 1 − ε al de longitud 1 mueve cada ángulo θ ∈ (0, 2π) en ε(π − θ) = 2ε Σₙ﹥₀ sin(nθ)/n, salvo una rotación constante. Ese movimiento lo genera, salvo el factor i, D₊ − D₋, con D₊ = Σ Lₙ/n y D₋ = Σ L₋ₙ/n.
2. La fila 12 pide que la unión conmute con todo campo K(θ) lejos de la unión, comparado punto a punto. A primer orden pide un operador V₁ con [K, V₁] = W [K, D₊ − D₋] para θ ≠ 0.
3. V₁ = W D₊ − D₋W lo cumple, porque W conmuta allí con K y con la variación de K. Entre estados de nivel finito es finito. *D₊W o WD₋ cumplirían lo mismo, pero dan sumas infinitas: por eso el orden es ese.*
4. Dos soluciones difieren en algo que conmuta con todo lo que está lejos de la unión. *Eso es justo lo que (O) llama suma de campos locales.*

**Luego 𝒢 no pide nada nuevo:** usa la fila 12, los Lₙ de L2 y (O).

### 1.3. Lo que preguntaba el brief, pieza por pieza

| Pieza | Resultado |
|---|---|
| Factor 1/n, rango n ≥ 1, orden | como en el texto |
| Término n = 0 | la rotación da L₀ − L̄₀, que es a − ā; el origen del tiempo y el cambio de longitud dan L₀ + L̄₀ − a − ā, que es 0. *Queda como mucho un número λ, el mismo para todos los estados* |
| Punto de unión | moverlo añade ∂W. *Su modo cero en la banda es nulo* |
| Longitud corta efectiva | cerca de la unión, w = ε̂y con ε̂ = ε/(1 − ε/2) y ρ/ε = ln y + y + constante + O(ε²). *Un campo de peso w lleva ε̂^(w−2): corrige en (w − 2)ε/2, y es cero en peso 2* |
| W que no es primario | la fórmula vale igual, con los modos de W en la banda. Por eso 𝒢(∂C) = (:TC:)₀ − C₀L₀ − C₀ (L6, paso 4) está bien; rehecho a mano |
| Segundo orden de 𝒢 | solo afectaría a campos de peso menor que 2, que L4 anula |

**λ no hace daño.** Multiplica el elemento de orden ε⁰, que lleva z². L3 y L5 dicen que en orden ε cada elemento lleva un solo z, así que λ se absorbe en la normalización del vértice.

### 1.4. Control independiente con la cuerda libre

Programa [core_checkg.py](../scripts/core_checkg.py), 4 segundos. Fracciones exactas, un lado, dos direcciones transversas, momento con p²/2 + N = a. El gravitón corto da W = i∂X^e.

| Prueba | Elementos | Resultado |
|---|---|---|
| Lado de 24, niveles 0 a 3: integrales de contorno frente a W₀ + ε𝒢(W) | 260, de ellos 100 con término de primer orden | iguales; λ = 0 |
| Los mismos, con la fórmula cerrada de los coeficientes de Neumann | 260 | valor y pendiente iguales hasta 1,4 × 10⁻¹⁴, *el error de interpolar en ε* |
| Lado de 12, clase NS, niveles 1/2 a 2 | 340, de ellos 130 con término de primer orden | iguales con 𝒢(W) + E; λ = 1 en todos |
| El mismo, *sin* E | 340 | falla en 68, como debe |

La fórmula cerrada, N^r_m = Γ(mγ)/(m! Γ(mγ + 1 − m)) / α_r con γ = −α_(r+1)/α_r, está escrita *de memoria*, no copiada de una fuente abierta. Coincide con los contornos, que se calculan aparte.

### 1.5. El lado de 12

Allí la unión lleva la supercorriente G en el punto donde se juntan las cuerdas, z = 1 − ε, y la cuerda corta es ψ^e en z = 1. Por pasos:

1. G(1 − ε)ψ^e(1) = −(1/ε)·[i∂X^e(1) − ε :Gψ^e:(1) + …]. *El primer término es el mismo W que en el lado de 24.*
2. El segundo es un campo local de peso 2, uno más que W. Su modo cero da E = Σᵣ﹥₀ (ψ^e₋ᵣGᵣ − G₋ᵣψ^eᵣ), más un múltiplo de W₀, que es λ.
3. A p_⊥ = 0, E es término a término el segundo sumando de L6, Σ(αʲ₋ₙSₙ + S₋ₙαʲₙ). *Comprobado en 76 casos.* Con una G que tenga parte interior, ψ^eG_int es la R de L6.
4. El factor que da la supercorriente por el punto de unión es un número común. 𝒢 usa los Lₙ totales, y estos ya mueven los campos de peso 1/2.

**No falta nada:** ni un factor del punto de unión, ni una derivada de otro campo. *El programa no cubre la clase R;* allí los Lₙ también tienen n entero, y el argumento de 1.2 es el mismo.

### 1.6. Consecuencia

𝒢 no cambia, así que la entrada de L7 no cambia. La ecuación (c/12 + k + κ − 2)n³ = (c/12 − 2a)n sigue dando (a, c, k) = (1, 24, 0) y (1/2, 12, 1). *No he rehecho aquí la tabla de L7.*

## 2. B, la compacidad de L2 B

**El conjunto.** Sea 𝒜₀ la *-álgebra de los polinomios en campos suavizados sobre trozos acotados. No se trata de su clausura. Para R grande,

> m_R(O) = (1/R) ∫ ω_{e^s}(O) ds, con s de R a 2R.

Lo compacto es la cola de estos m_R, como funcionales positivos sobre 𝒜₀, *en la topología de convergencia en cada O.* No hay compacidad en norma, ni el texto la necesita.

**La prueba que faltaba.**

1. *Son funcionales sobre la misma álgebra y se pueden promediar.* Por A, 𝒜₀ es la misma para todas las longitudes. Por (W), el estiramiento cambia cada campo en una potencia de ℓ y su función de prueba en otra estirada. Como ω₁ es una distribución, ω_ℓ(O) es continua en ℓ.
2. *Hay tope.* (S′) da un tope C_O para ω_ℓ(O†O) desde una longitud que depende de O. Por Cauchy–Schwarz, |ω_ℓ(O)|² ≤ C_O. En las longitudes anteriores, para una sucesión R_k, cada valor es finito. *Luego sup_k |m_{R_k}(O)| < ∞ para cada O.*
3. *Hay una sucesión que converge.* Los espacios de funciones de prueba sobre un compacto son de Fréchet y separables. Banach–Steinhaus hace equicontinuas las funciones de n puntos, primero por separado en cada función y después juntas. Una diagonal sobre un conjunto numerable denso da una subsucesión que converge en todo O, y el límite es una distribución. *Sin equicontinuidad, Tychonoff da el límite, pero solo por una red; el punto 5 necesita una sucesión.*
4. *Invariancias.* ω es positivo y normalizado. Al estirar por λ, m_R(O) cambia como mucho en (2|ln λ|/R)·sup|ω_ℓ(O)|, que tiende a 0. Para las traslaciones hay que elegir la calma como estado propio común de H y P, que conmutan.
5. *H ≥ |P| pasa al límite.* En el anillo, F_ℓ(x, t) = ω_ℓ(O†U_ℓ(x, t)O) tiene su espectro en H ≥ |P| − const/ℓ y cumple |F_ℓ| ≤ C_O. Para x, t fijos y ℓ grande es la función del trozo. Se integra contra una función de Schwartz de espectro fuera del cono: por convergencia dominada, la integral del límite es cero.
6. *Vuelta.* ω(O†O) ≥ lim inf ω_ℓ(O†O) > 0 si O ≠ 0 está en 𝒜₀. *No vale para elementos de la clausura.* L2 C y D solo lo aplican a campos suavizados, que están en 𝒜₀.

**Qué suposición lo contiene.** El tope de 2 es la mitad superior de (S′), y el punto 6 es la inferior. *Sin la mitad superior falla:* en un campo de tipo posición las fluctuaciones crecen como ln ℓ, y m_R no tiene límite en ese O. No hace falta ninguna frase nueva.

## 3. Palabras exactas para core-final

1. **L4,** tras la fórmula de 𝒢: *«Here Wₙ are the modes of W on the strip, Lₙ the total ones, and both sides stay at L₀ = a. Proof: (1 − ε)-ring → 1-ring is a sawtooth shift ε(π − θ) = 2ε Σ sin(nθ)/n; V₁ = W ΣLₙ/n − ΣL₋ₙ/n W is the finite solution of row 12 at first order, and any other differs by local fields at the joint, which (O) lists. The term n = 0 is a number λ, common to all states; L3 absorbs it in the normalisation (core-checkg, R16320).»*
2. **(O):** *«up to a common factor N(ε) = 1 + λε + …»*, delante de la suma.
3. **L2 B,** tras «Banach–Steinhaus»: *«The averages m_R are continuous in ℓ by (W) and bounded on each O by (S′) and Cauchy–Schwarz. The test spaces are separable, so a diagonal subsequence converges on every polynomial; dominated convergence carries H ≥ |P| to the limit. The calm state is taken with definite P. "O" is always a polynomial, never a limit of them.»*
4. **Sección 7:** *«The form of 𝒢 and the compactness in L2 B: checked in core-checkg, by hand; 𝒢 also by program on the free string. Same model.»*

## 4. Qué está comprobado y qué no

- **Por programa:** solo la tabla de 1.4 y los 76 casos de 1.5. Cuerda libre, un lado, clase NS, niveles bajos.
- **A mano, sin otro lector:** 1.1 a 1.3, 1.6 y toda la sección 2.
- **No comprobado:** que (O), (W), (S′) y (J) sean ciertas; el −2 de (O); la clase R por programa; la tabla de L7.
- **Se apoya en:** una fórmula escrita de memoria (1.4) y teoremas estándar de análisis, también de memoria. *No he abierto ninguna fuente externa.*
- *Pytest y Lean: nada ejecutado.*

## 5. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16320 | The first-order change of coordinates when a string of length eps joins a long one is G(W) = sum (1/n)(W_-n L_n - L_-n W_n) and its mirror, up to a common number and local fields at the joint; derived from the strip map and, in real time, from row 12 | symbolic, by hand |
| R16321 | Free string, side of 24: closed-form Neumann coefficients, contour integrals and W_0 + eps G(W) agree in 260 elements up to level 3 | numerical; core_checkg.py, exact except an interpolation error 1.4e-14 |
| R16322 | Free string, side of 12 (NS): with the supercurrent at the joining point, 340 elements agree with W_0 + eps(G(W) + E + W_0); without E 68 fail | symbolic; core_checkg.py, exact fractions |
| R16323 | At zero transverse momentum E is the spin term of Lemma 6, sum (alpha_-n S_n + S_-n alpha_n) | symbolic; core_checkg.py, 76 cases |
| R16324 | The limit state of Lemma 2 B exists: (S') and Cauchy-Schwarz bound the logarithmic averages on each polynomial, and a diagonal subsequence converges; the upper half of (S') is what gives compactness | symbolic, by hand |
| R16325 | Positivity, translation and stretch invariance and H >= abs(P) pass to that limit; faithfulness holds on polynomials, not on their closure | symbolic, by hand |

**Dependencias:** R16320 de R16199; R16321 y R16322 de R16320; R16323 de R16322; R16325 de R16324. Libres: R16326 a R16339. **Mapa:** ninguna cuerda cambia de estado; ley, tronco: *vivo*.

**Siguiente paso:** que el autor de core-final ponga las cuatro frases de la sección 3. Después, que otro modelo lea 1.2 y la sección 2.

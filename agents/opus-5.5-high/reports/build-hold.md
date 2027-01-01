# build-hold: qué puede sujetar los campos y la fuerza en 9:0

*En curso. La sección A se escribe y se sube antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18390 a R18409, solo propuestas. Un autor, sin lector.

## A. A mano, antes del cálculo

### A1. Las potencias de g

Llamo u = g². En la cuerda heterótica la masa de la cuerda no es fija si se mide en unidades de Planck: M_s = g M_P ÷ 2 (es la relación que ya usa build-loop20). Por eso M_s⁴ = u² M_P⁴ ÷ 16. Todo se mide en M_P⁴ ÷ 16.

Un campo encendido se puede medir de dos maneras: φ, en unidades de M_s, o **a = g φ**, que es el número que ve la cuerda. Las masas que da son a · M_s. *Con a fijo, cada lazo añade un factor u, y nada más.*

| Pieza | Con M_s = 1 | En M_P⁴ ÷ 16 | Signo |
|---|---|---|---|
| D y F, nivel árbol | λ a⁴ ÷ u | λ a⁴ · u | positivo o cero; cero en N30 |
| un lazo, punto vacío | −c₀ | −c₀ · u² | c₀ = 0,0247 |
| un lazo, campos encendidos | μ a² | μ a² · u² | μ = +0,008 de media |
| dos lazos | c₁ u | c₁ · u³ | **nadie lo ha calculado** |
| fuerza oculta | ε Λ⁴ | ε · u² · exp(−A ÷ u) | ver A2 |

*Corrección al encargo.* La escala de confinamiento es Λ = M_s exp(−8π² ÷ (b u)), con nivel k = 1. La **energía** va como Λ⁴, así que su exponente es cuatro veces mayor: A = 32π² ÷ b = 316 ÷ b. Y no hay factor extra de 1 ÷ M_P², que es lo que aparece con supercompañeras. `symbolic`

### A2. b, y el signo de la energía de confinamiento

Sin supercompañeras (T = 1/2 para un ocho):

    b = (11/3) · 8 − (2/3) · Σ T(fermiones de una mano) − (1/3) · Σ T(escalares complejos)

- SU(8) sola: 29,3, luego A = 10,8. Sp(8) sola: 18,3, luego A = 17,2.
- **La materia solo puede bajar la energía en valor absoluto.** Si una partícula pesa m y se retira, Λ es la de la fuerza sola multiplicada por una potencia positiva de m ÷ M_s, que es menor que 1. *SU(8) sin materia es la cota superior. No hace falta fiarse de ninguna masa.*

**Signo.** En una fuerza sin supercompañeras, la regla de la traza dice: energía = −(b ÷ 32) · ⟨α G² ÷ π⟩. El condensado de gluones del color es positivo en los ajustes y en la red, así que la energía es **negativa**, ε < 0. En el color, unos −0,003 a −0,004 GeV⁴, del tamaño de Λ⁴. *Lo que no se sabe:* el número exacto para SU(8), y el signo si queda materia de una sola mano sin masa. Referencias, al abrirlas.

### A3. El no-go

Sea V = u² F(u), con F = −c₀ + c₁ u + ε E y E = exp(−A ÷ u).

Punto parado: 2F + u F' = 0, luego **V = −u³ F' ÷ 2**. Mínimo: 3 F' + u F'' > 0.

**Un lazo más la fuerza oculta (c₁ = 0).** La condición es

    ε E · (1 + A ÷ 2u) = c₀

| c₀ | ε | Qué hay |
|---|---|---|
| positivo (9:0: V negativa) | negativo (confinamiento corriente) | nada: todo empuja a acoplamiento fuerte |
| positivo | positivo | un mínimo, con V negativa |
| negativo (V positiva, como 10:19) | negativo | un máximo |
| negativo | positivo | nada: todo empuja a acoplamiento débil |

**Con los tres términos.** Para que un mínimo tenga V ≥ 0 hace falta F' ≤ 0, y entonces F'' > 0. Pero

    F'' = ε E · A (A − 2u) ÷ u⁴

Si u < A ÷ 2, que es siempre nuestro caso, eso pide ε > 0. **Con ε negativo, ningún mínimo de un lazo, dos lazos y cualquier número de fuerzas que confinan tiene V ≥ 0.** Todo mínimo es anti-de Sitter: un espacio con energía negativa. Vale también para dos fuerzas ocultas a la vez, porque F'' es una suma de términos del mismo signo. `symbolic`

**El único mínimo posible** es entonces de lazos: c₀ > 0 y c₁ > 0, en u = 2c₀ ÷ 3c₁, con V = −c₀ u² ÷ 3. Para que caiga en u = 0,37 hace falta

    c₁ = 2 · 0,0247 ÷ (3 · 0,37) = +0,0445

### A4. Primera cuenta: ¿llega el tamaño?

Con u = 0,37, SU(8) sola y ε = 1: E = exp(−29,1) = 2 · 10⁻¹³, y el lado izquierdo de la condición es 3 · 10⁻¹². Hace falta 0,0247. **Faltan diez órdenes de magnitud**, aunque el signo fuera el bueno.

*¿Y otra fuerza oculta mayor?* El grupo más grande que cabe en la parte izquierda de una cuerda de 4D es SO(44), con b = 154: el lado izquierdo da 0,015. **Ni ese basta con ε = 1.** El número de ε puede ser mayor que 1, así que esto es una indicación de tamaño y no una prueba.

### A5. La ecuación en x

- La fuerza oculta **enciende** campos. Si un campo da masa a los ochos, Λ sube con esa masa, y con ε < 0 la energía baja. *El signo es el que queríamos.*
- Con ochos ligeros la energía es lineal: −y S Λ³. Contra + μ g² S² da S = y Λ³ ÷ (2 μ g²), con M_s = 1. Un término lineal siempre gana a uno cuadrado cerca de cero: **S se enciende seguro.**
- Pero su tamaño es Λ³. Con Λ del orden de 10⁻⁵ M_s sale S cerca de 10⁻¹⁴. Hacen falta 0,03 a 0,3.
- Al revés: para tener S = 0,03 hace falta Λ cerca de 0,1 M_s, y no 10⁻⁵.

### A6. Los radios

Un radio libre es un escalar sin masa y sin carga, hecho de una vibración de la izquierda y otra de la derecha. La derecha de 9:0 gira con (1, 1, 2) ÷ 6. Si la izquierda solo se desplaza y no gira, ninguna vibración de la izquierda compensa el giro. **Predicción: cero radios libres de los 6 × 22 = 132.** Señal para comprobarlo: el rango izquierdo tiene que ser 22 completo (5 + 7 + 10 = 22) y ningún escalar debe tener todas las cargas nulas.

### A7. Qué decide el resultado

- *Sale x, S o g* si alguna pieza con el signo de arriba alcanza el tamaño de un lazo.
- *No sale ninguno* si se confirma A4. Entonces la pieza que falta se nombra por su potencia de g y su signo, no por su nombre de moda.
- Una pieza de nivel árbol positiva, + t · u, cambia el cuadro: V = u (t − c₀ u + c₁ u²) puede tener un mínimo con V = 0 si c₀² = 4 t c₁. *Es la primera candidata.*

# core-review26: derivación propia, escrita antes de leer los argumentos de core-rows, core-repair1 y core-push

**Leído antes de escribir esto:** las condiciones de core-law (sección 1), la derivación y el veredicto de core-review25, y la tabla de 21 líneas de core-rows (me salió al listar los títulos). *Sabía, pues, la ecuación final. No había leído los argumentos.* Mismo modelo que los autores. No es ciega.

**Notación.** Un lado de la cuerda: vibraciones αⁱₙ a lo ancho, [αⁱₘ, αʲₙ] = m δⁱʲ si m + n = 0. Lₙ = energía local total del lado (X más interior), contenido c. Lado derecho con barra. Cuerda larga con p⁺ = 1; gravitón con q⁺ = ε, q a lo ancho del mismo tamaño que ε, polarización e (e·e = 0). Los dos momentos cumplen p·q = 0, así que q es complejo. Coste a: masa² ∝ L₀ − a = L̄₀ − ā.

## 1. Qué hay en la unión

1. El gravitón es una cuerda corta de longitud ε. Vista de lejos es un punto: Σ C ε^(w − 2) q^r O(σ₀), con O un campo local de peso w = h + h̄ y r potencias de q a lo ancho. **Orden = r + w − 2.**
2. La forma de la unión estira la cuerda larga. El plano de la unión es ρ = ln z + ε ln(z − 1). Cerca de la cuerda que entra, ln(1 − z) = −Σ zⁿ/n; cerca de la que sale, el mismo desarrollo en 1/z con signo contrario. A primer orden:

       O(σ₀) × ε Σ (1/n) Lₙ  a la derecha,   −ε Σ (1/n) L₋ₙ × O(σ₀)  a la izquierda,  n > 0.

   *El orden de los factores lo da la geometría: lo que baja, a la derecha.* El 1/n no es de ningún campo local: un campo local da polinomios en n.
3. Al sumar sobre tiempo y posición quedan solo las partes que no cambian L₀ ni L̄₀: el modo (0, 0) de cada campo.

## 2. Lo que no se ve a orden cero

**Lema A (h ≠ 1).** [Lₘ, O₍₀₎] = (h − 1) m O₍ₘ₎. Si O₍₀₎ = 0 en todas las cuerdas, O₍ₘ₎ = 0 para todo m. *Con peso (2, 0), el caso de Astra: el campo entero es cero.* Tampoco puede leer p·p: p conmuta con Lₘ, y sale lo mismo. Lₘ saca de «mismo nivel a los dos lados»; se arregla cambiando a la vez una vibración de X del otro lado. Eso cubre los niveles altos, que son los que uso.

**Lema B (h = 1, cargado).** Sea S la corriente local del giro del interior y R una corriente de giro s ≠ 0. [Sₘ, R₀] = s Rₘ. Si R₀ = 0, R = 0. *Una línea, en cualquier D.*

**Lema C (h = 1, neutro o con parte derecha).** La geometría da O₍₋ₙ,₀₎ Lₙ / n, y Lₙ contiene p·αₙ. Ningún campo local de orden uno da 1/n. Así que O₍₋ₙ,₀₎ p·αₙ / n tiene que ser justo lo que pide el giro de X, o cero.

**Lo que queda a orden cero.** Leer (e·p)² con p cualquiera: identidad con (e·q)², αⁱ + ᾱⁱ con e·q, y αⁱᾱʲ. *Peligro que hay que mirar:* αⁱ − ᾱⁱ tampoco se ve a orden cero (su modo cero es p − p). El lema C lo quita: el giro de X lee los dos lados con el mismo peso.

## 3. Orden uno

La gravedad lee (e·p) e_μ q_ν J^{μν}. Si leyera J + T′, al cambiar e por q queda Σ T′ = 0 en cada choque: T′ se conserva. T′ es un tensor que no mueve el momento. Dos cuerdas que se rozan (t → 0): el choque tiende a (número) × identidad en los giros, por el polo del gravitón. Luego se puede invertir, y T′(p) + T′(p₂) = T′(p′) + T′(p₂′) en un abierto de ángulos. Con un número finito de cuerdas en cada masa, es el argumento de Coleman y Mandula: solo valen el momento y números sin índices. T′ lleva índices: es cero.

- **Término con (e·q) qʲ eⁱ, peso 1:** el giro propio del interior es el modo cero de un campo local de peso 1. (½, ½) se va por el lema A. Queda S (izquierda) + S̄ (derecha).
- **Término con (e·q) eⁱ, peso 2:** Yⁱ. Con una α solo cabe αʲ Cⁱʲ, C de peso 1. C = Sⁱʲ + δⁱʲ U + simétrica sin traza. La parte lineal en p es p^j Jⁱʲ: las simétricas tienen modo cero nulo, y son cero (lema B). U tiene U₀ = 0 y **se queda**. αʲ S̄ⁱʲ no conserva los niveles salvo en p. Dos α: harían falta campos de peso 0, solo números, y no hay vector.
- **¿Y si S entra repartida, x en α S y 1 − x en ᾱ S?** Ver 4.4: x = 1.
- Lo que no lleva α (Yⁱ del interior) puede mezclar lados. No estorba en lo que sigue.

**El empujón (× i), en un lado, con p a lo ancho = 0:**

    Qⁱ = Σₙ (1/n) (αⁱ₋ₙ Lₙ − L₋ₙ αⁱₙ) + i Σₙ (αⁱ₋ₙ Uₙ + U₋ₙ αⁱₙ) + i Σₙ (αʲ₋ₙ Sⁱʲₙ + Sⁱʲ₋ₙ αʲₙ) + (sin α),   n > 0

[Sₙ, S₋ₙ] = n k; [Uₙ, U₋ₙ] = n κ; S = S¹².

## 4. El cierre, a mano

La relatividad pide [Q¹, Q²] = −(energía) × (giro), con energía ∝ L₀ − a. Tomo φ, el estado más bajo del lado izquierdo, L₀ φ = h φ. Miro ⟨α¹₋ₙ φ| [Q¹, Q²] |α²₋ₙ φ⟩. El otro lado lleva cualquier estado del mismo nivel; no entra, porque α¹₋ₙφ y α²₋ₙφ son perpendiculares.

### 4.1 Solo bosones

1. Q² α²₋ₙ φ = Σ_{m<n} (n/m) α²₋ₘ α²₋₍ₙ₋ₘ₎ φ − L₋ₙ φ.
2. ⟨Q¹Q²⟩ = −⟨φ|LₙL₋ₙ|φ⟩ + 2 Σ_{m<n} (n/m) m (n − m) = −2nh − (c/12)(n³ − n) + n²(n − 1).
3. Q¹ α²₋ₙ φ = Σ_{m<n} (n/m) α¹₋ₘ α²₋₍ₙ₋ₘ₎ φ. Luego −⟨Q²Q¹⟩ = + Σ_{m<n} n² = n²(n − 1).
4. Suma: −2nh − 2n² + 2n³ − (c/12)(n³ − n).
5. Pedido: −2n (h + n − a) = −2nh − 2n² + 2na. *El factor 2 no se pone: lo fija el término con h, que cambia de una cuerda a otra.*
6. Queda **(c/12 − 2) n³ = (c/12 − 2a) n**. Vale para todo n grande: los dos paréntesis son cero. c = 24, a = 1.

**De dónde sale el 24:** 2n³ son dos sumas iguales, n² × (n − 1) cada una, más 2n² del propio nivel. El 12 de c/12 es el de la energía local. 2 × 12 = 24.

### 4.2 Con giro propio y con U

- S: Q¹ α²₋ₙ φ gana i n S₋ₙ φ, y Q² α¹₋ₙ φ gana −i n S₋ₙ φ. Aportan −n² × nk = **−k n³**.
- U: Lₙ pasa a Lₙ + i n Uₙ. Los términos cruzados se van y queda **−κ n³**.

**(c/12 + k + κ − 2) n³ = (c/12 − 2a) n ⇒ c = 24 a y 2a + k + κ = 2.**

### 4.3 Qué n hacen falta

Basta con dos valores de n. Existen todos los n grandes: subo el otro lado con vibraciones de X hasta el mismo nivel.

### 4.4 x = 1

El término α¹₋ₙα¹ₙ S₀ sale con peso x; el pedido es (L₀ − a) S₀ con peso 1. Subo a la vez X izquierda y X derecha sin tocar el interior: x = 1. Para S con modos no nulos, los términos α¹α¹S se cancelan: 1 − ½ − ½ = 0. *Si a S se le suma una corriente N con N₀ = 0, nada la ve; pero S + N tiene la misma carga, y k es el nivel de S + N. No hay que quitarla.*

## 5. Los costes

1. k ≥ 0 y κ ≥ 0 (normas). Luego 2a + k ≤ 2.
2. Un estado de carga s pesa al menos s²/2k. Las vibraciones de X dan giro entero x y pesan al menos |x|.
3. Gravitón: las dos mitades pesan a y ā justos, y los giros suman 2.
4. x = 1 pide a ≥ 1: a = 1, k = κ = 0, giro 1.
5. x = 0: s² ≤ 2ka ≤ k(2 − k − κ) ≤ 1. El 1 solo con k = 1, κ = 0, a = 1/2.
6. Cada mitad gira como mucho 1. Suman 2: las dos giran 1. **Solo (a, k) = (1, 0) y (1/2, 1). Contenidos 24 y 12.**

*No hace falta que el nivel sea un número entero. Sale entero.*

## 6. D > 4

La cuenta usa el plano 1-2 y nada más. Otros planos no entran: Q² no tiene α² S²². Un plano basta; los demás dan lo mismo por el giro.

## 7. Del círculo a la línea

El peso de un campo no necesita la recta: se lee en el círculo, con [Lₙ, O(σ)]. Lo que sí hace falta: que a peso ≤ 3 haya un número finito de campos y ninguno de peso negativo. Un campo da un estado al actuar sobre el vacío **de la superficie**. *Ese vacío puede no ser una cuerda física.* La fila 4 cuenta «el resto», así que vale si el resto incluye su propio vacío. **Hipótesis que hay que decir.**

## 8. Pronóstico

La cadena aguanta. Dos cosas que decir: el vacío de la superficie (7), y que «nivel entero» no se usa. La comparación +2 con −2 no parece hacer falta para quitar la corriente simétrica: basta el lema B.

---

**Fe de erratas, después de comparar (el texto de arriba queda como estaba).** Tres cosas mal o a medias: la sección 2 deja leer «R₀ = 0», y solo se lee R₀ + R̄₀ = 0; el lema A vale para campos primarios, y falta ∂C; el pronóstico sobre las dos manos es falso. Ver [core-review26](core-review26.md), sección 2.

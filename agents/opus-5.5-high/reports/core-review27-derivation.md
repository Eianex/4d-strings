# core-review27: derivación propia, escrita antes de abrir las pruebas

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Guardada en un commit antes de abrir core-threepulls, core-partner, core-split12, core-measured o core-repair1.* **Lo que sí había visto:** el encargo, core-law.md entero, los avances del archivo de prioridades (que resumen algunos pasos) y los títulos del registro. *No es una lectura a ciegas de los enunciados; sí de las pruebas.* Todo a mano.

## 1. {G, G} = 2T en un lado de 12 (R15322)

**Punto de partida.** d = D − 2 ≥ 2 direcciones a lo ancho. En un lado: osciladores αⁱ, giro propio local Sⁱʲ de nivel k, y energía propia T′ de contenido c − d. El empujón de ese lado, salvo factores i y 1/p⁺, es

Mⁱ = Bⁱ + (αʲSⁱʲ)₀ + (αⁱK)₀ + Wⁱ₀, con Bⁱ = Σₙ﹥₀ (1/n)(αⁱ₋ₙLₙ − L₋ₙαⁱₙ).

K es una corriente neutra de nivel κ. Wⁱ es un campo local de peso 2, sin osciladores, vector de so(d). *Que el empujón tenga esta forma es R15081; no lo compruebo aquí.* Se pide [Mⁱ, Mʲ] = 0.

**1a. k = 1, y de aquí sale el tope 10.**

1. Los términos con dos α dan c = 24a y 2a + k + κ = 2 (R14460). En un lado de 12: a = 1/2 y k + κ = 1.
2. La mitad del gravitón en ese lado gira 1 y pesa 1/2. Una vibración α pesa 1: no puede ser. Tiene que ser un vector del giro propio.
3. Con normas positivas, un vector de so(d) de nivel k pesa al menos (d − 1)/[2(k + d − 2)]; en d = 2, 1/(2k). Que sea ≤ 1/2 da k ≥ 1.
4. Luego k = 1, κ = 0 y K = 0.
5. so(d) de nivel 1 ocupa d/2. Así d + d/2 ≤ 12: **d ≤ 8**.

*En d = 4, so(4) es su(2) × su(2) y los dos niveles podrían diferir. La diferencia daría un término ε^{ikjl} α^k α^l que nada cancela. Son iguales.*

**El tope 10 no usa G, ni {G, G} = 2T.** Doce posiciones sin pareja serían d = 12, k = 0, κ = 1: cumplen el cierre, pero no pueden dar el gravitón (punto 2). *Las excluye la condición 7, no la regla de compañeros.*

**1b. Wⁱ es un vector primario.** B y αS llevan un número impar de α; W, ninguno. Los términos con un W se cancelan solos entre sí:

- [Bⁱ, Wʲ₀] − (i↔j) da αⁱWʲ − αʲWⁱ, y el giro de W bajo Sⁱᵏ da lo contrario. Se cancelan.
- Un polo doble Sⁱᵏ Wʲ → Vⁱᵏ'ʲ dejaría Σ n αᵏ₋ₙ (Vⁱᵏ'ʲ − Vʲᵏ'ⁱ)ₙ = 0. V es simétrico al cambiar el primer índice por el tercero, y antisimétrico en los dos primeros: es cero. Vale también con d = 2.
- Si W no fuera primario bajo T′, L₁W = U sería un vector primario de peso 1. W − ½∂U sí es primario, y el modo cero sobre el cilindro no cambia.

**1c. Aparece G.** Con k = 1 y normas positivas, el resto se parte en so(d)₁ (contenido d/2) y un interior de contenido c_C = 12 − 3d/2. El vector primario de so(d)₁ pesa 1/2; es ψⁱ. Luego Wⁱ = ψⁱG con G interior de peso 3/2.

- En d ≥ 3 el vector es irreducible y real: hay un solo G, real.
- En d = 2 (D = 4) el vector se parte en giro +1 y −1: W⁺ = ψ⁺G⁺ y W⁻ = ψ⁻G⁻, con G⁻ = (G⁺)†. *Que G⁺ = G⁻ hay que demostrarlo.*

**1d. El lado derecho no hace falta calcularlo.** La parte sin α de [Mⁱ, Mʲ] es [Wⁱ₀, Wʲ₀] más algo que solo depende de S y T′. En la supercuerda de D = 10 todo cierra (literatura). Mirando solo i, j ≤ d, sus otras 8 − d parejas libres son un interior con el mismo c_C, G = Σψᵃαᵃ y {G, G} = 2T. *Eso fija ese algo para cualquier interior.* Se pide entonces que el polo simple de WⁱWʲ sea el de ese caso, salvo derivadas.

**1e. d ≥ 3.** GG ~ A/z³ + B/z² + C/z. Para i ≠ j el polo simple de WⁱWʲ es ½A ∂²ψⁱψʲ + B ∂ψⁱψʲ + C ψⁱψʲ. Los tres son independientes y ninguno es una derivada. Luego A = 2c_C/3, B = 0, C = 2T. **Demostrado.**

**1f. d = 2.** Escribo G⁺G⁻ ~ N/z³ + B/z² + C/z + E, y J el giro propio. El polo simple de W⁺W⁻ es N J³/6 + B J²/2 + J C + E, salvo derivadas. Luego N = 2c_C/3, B = 0, C = 2T y *E es una derivada*, E = ∂Φ.

*Sin la frase de E hay contraejemplo:* dos interiores independientes, G⁺ = G₁ + iG₂. Da N, B y C correctos, pero E contiene −2i G₁G₂, que no es una derivada.

Con ella:

1. s = G⁺₋₃⸝₂ G⁻₋₃⸝₂|0⟩ = L₋₁Φ. Aplicar L₁ da 4T = 4Φ + L₋₁b, con b = L₁Φ. Aplicarlo otra vez da b = −b/2: b = 0. Luego Φ = T y s = L₋₃|0⟩.
2. Norma de L₋₃|0⟩: 2c_C = 3N.
3. Norma de s: 3N + N² − |⟨G⁺₋₃⸝₂ G⁺₋₃⸝₂⟩|², donde el último es N²|ζ|², con ζ el solape entre los estados de G⁺ y G⁻, |ζ| ≤ 1.
4. Iguales solo si |ζ| = 1: G⁻ es G⁺ por una fase. La fase se absorbe en ψ. **Queda un solo G real, con {G, G} = 2T.**

**1g. ¿Hay dos supersimetrías de superficie escondidas?** No. Sale una por cada lado de 12, y de un cierre hecho en ese lado. En 24 + 12 hay una. Si c_C > 0, N no es cero: G existe por obligación. Si c_C = 0 (d = 8) no hay interior y G = 0.

**Lo que usa:** la forma del empujón por lados (R15081, que usa R15502), normas positivas, una sola vibración interior de peso cero, el gravitón. **Lo que se conserva tras los descartes es ψⁱG, no G suelto:** el signo de G puede cambiar junto con el de ψ.

## 2. El tirón igual sobre cuerdas pesadas (R15421)

1. A orden árbol una cuerda pesada H no se rompe sola: puede salir de un choque. Miro l₁ + l₂ → H + gravitón blando, con m_H > m₁ + m₂.
2. El primer término es Σ Kᵢ (e·pᵢ)²/(pᵢ·q) por el choque sin gravitón, M₃. Que no dependa del observador (cambiar e por e + q) pide K₁M₃ p₁ + K₂M₃ p₂ = K_H M₃ (p₁ + p₂).
3. p₁ y p₂ son independientes: K₁M₃ = K₂M₃ = K_H M₃. **Los tres tirones son iguales** en todo lo que M₃ une.
4. Con varios gravitones, vale para cada uno.

**¿Hace falta la cláusula de Astra?** El polo pᵢ·q = 0 con q ≠ 0 es complejo y su residuo es K·M₃, contraído. *Aquí el otro extremo es un choque real:* M₃ se mide con momentos reales, es covariante por la 9, y como es un polinomio en los momentos su continuación también lo es. Eso fija la base de H. Entonces K, sobre las cuerdas que M₃ alcanza, queda determinado y es covariante. *Una base que dependa de q y su inversa en el otro extremo quedaría a la vista en M₃.* **Para este paso la cláusula sale;** no hay que añadirla. Sí hace falta la 2: que el residuo se parta en K por M₃, con el mismo K para todos los choques. *La cláusula sigue haciendo falta donde los dos extremos son vértices con el gravitón, como en R15241.*

**La excepción es más pequeña de lo que dice la ley.** Si H no se puede hacer con lo nuestro pero la gravedad tira de ella, el choque l + H → l + H existe, por intercambio del gravitón. El mismo argumento da K_l (p₁ − p₃) + K_H (p₂ − p₄) = 0, y p₁ − p₃ = −(p₂ − p₄): K_l = K_H. *Con varios gravitones, los tirones de l y H son iguales o perpendiculares.* Solo quedan fuera las cuerdas que ni se hacen con lo nuestro ni comparten gravedad con ello.

## 3. D = 8 con lados 12 + 12 (R15323)

d = 6. Cada lado: 6 posiciones, so(6)₁ (3) y un interior de contenido 3, con su G (sección 1).

1. **Qué gluones caben.** Un vector sin masa pesa 1/2 por lado. Solo hay dos clases: *pares*, ψⁱ en un lado y un campo χᵃ de peso 1/2 sin giro propio en el otro; e *impares*, giro propio 1/2 en los dos lados (4 ⊗ 4 = 6 + 10). *Con giro propio 1/2 en un solo lado sería un fermión.*
2. **Pares.** Cada χᵃ es un fermión libre real y ocupa 1/2. Su carga es Jᵃ = G₋₁⸝₂χᵃ. Ocho piden 4 y hay 3.
3. **Los impares no tienen carga par.** Su peso interior es 1/2 − 6/16 = 1/8 = c_C/24, así que G₀ = 0 sobre ellos. Como Jᵃ₀ = {G₀, χᵃ₀}, la carga es cero. Vale para cada lado.
4. **Repartir.** Sea o la parte impar y e la par. El punto 3 dice [o, e] = 0. Tres impares no se unen (tres espinores de so(6)₁ no dan 1 ni v), así que [o, o] está en e. Pero ⟨[o, o′], e⟩ = ⟨o, [o′, e]⟩ = 0, y [o, o′] = 0. La parte impar es un ideal abeliano: el color, que es simple, no tiene. *Todo el color es par.*
5. Las corrientes pares de un lado conmutan con las del otro. Un su(3) dentro de la suma se proyecta entero en algún lado, y ahí no cabe. **D = 8 con 12 + 12 cae.**

**No uso** el signo común de R15162: si la carga fuera ±{G₀, χ₀} según la cuerda, el punto 3 sigue dando cero. **Ni el lema de Astra (R14666).** Uso la sección 1, F3 (ocho gluones sin masa), normas positivas y la 12. No uso la 13.

## 4. Lo que espero encontrar

- Que R15322 aguanta, y que la ley no apoya en ella el tope 10, sino en k = 1. *Donde más dudo de la prueba anterior: que G sea real en D = 4.*
- Que R15421 aguanta y su excepción se puede estrechar.
- Que R15323 aguanta con menos piezas.

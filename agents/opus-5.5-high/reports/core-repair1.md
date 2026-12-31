**Decisión en 4D que cambia: ninguna de las juntas que señaló Astra se rompe, y ella ha leído ya las secciones 1, 2.3, 3.2 y 4 de la primera versión. El texto de la sección 7 está listo para la cuarta edición. No es una revisión de la ley entera.**

- **Eslabón de la ley:** 26 y 10. «El tirón de la gravedad sobre toda cuerda, más la unión en un punto, solo deja 24 y 12».
- **Impuesto:** las 12 condiciones de core-law4. *Dos dicen más que antes:* la 4 (lo que se descarta no toca las direcciones grandes) y la 2 (el tirón de una cuerda blanda no tiene saltos).
- **Deducido, con ellas:** las torres quedan completas, ningún campo invisible vuelve, y el choque de frente se puede invertir.
- **Seguir o cerrar:** se cierra. No quedan juntas abiertas; Astra ha leído también 4, punto 1b, y ha reparado un salto.

# core-repair1: las juntas del paso 1, escritas

> **Nota del 31 de diciembre de 2026, integración 98.** La regularidad del tirón **se cambia** por otra frase impuesta, la factorización en vértices covariantes en el polo complejo genérico ([core-regular](core-regular.md), R15861, R15868); la regularidad sale de ella. En D = 4 la sección 4 usa que las dos manos tiran igual (R15865, sin lector). Las secciones 2.1, 2.2, 3.1, 5 y 6 aguantan un segundo lector de la misma línea, con dos precisiones: E3 usa solo L₁ y L₋₁, y en D = 6 los dos niveles de so(4) los iguala el gravitón, no los giros ([core-review27](core-review27.md), R15945). En 2.3, que existan las dos manos sale de la 2 y la 9 (R15783).

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15500 a R15510. Lo que está solo a mano entra como heurístico: R15500, R15502, R15503, R15505, R15506, R15508, R15509 y R15510. Su texto está ya en [core-law](core-law.md), cuarta edición. Programa repetido, misma salida.

> **Pasada de cierre, 31 de diciembre de 2026.** Astra ha leído las secciones 1, 2.3, 3.2 y 4 de la versión eb54aeed, *y solo esas.* **Corrige un error mío en 3.2:** faltaba el término C₀L₀ en la ecuación de G(∂C). El programa lo tenía; el texto y el mensaje impreso, no. La conclusión no cambia, y hay ahora un control que falla sin ese término. **Retiro el esbozo de 4, punto 8** (la carga q q† y el argumento de x^(3/2)): lo sustituye su prueba, rehecha aquí. También son suyas las mejoras de 4, puntos 1a, 5 y 7. *El caso mixto, 1b, lo pidió ella. La primera prueba era mía y tenía un salto. En una segunda lectura, solo de ese punto y en la versión e98fb351, lo encontró y lo reparó: la prueba de ahora lleva su paso.*

## Una página para el propietario

**La pregunta.** Astra leyó tres trozos del paso 1. Le gusta el mecanismo, pero faltaban pruebas en cuatro sitios. ¿Se pueden escribir, o hay que añadir condiciones?

**Respuesta.** *Se pueden escribir. Siguen siendo 12 condiciones, y dos de ellas dicen un poco más que antes.*

**1. ¿Quedan bastantes cuerdas para hacer la prueba?** Una teoría de cuerdas tira parte de sus vibraciones. Si tirase demasiadas, la gravedad no podría «ver» todo. *No pasa:* se tira según lo que ocurre en las direcciones pequeñas. Cada cuerda que queda puede vibrar a lo ancho de todas las maneras. Solo hay una regla: los dos lados deben pesar lo mismo. Y eso se arregla añadiendo a un lado una vibración pesada que no molesta.

**2. ¿Puede algo invisible volver después?** La gravedad se mira en dos pasos: primero la masa, luego el giro. Algo que no se nota en el primero podría aparecer en el segundo.

| Lo que no se nota al principio | ¿Vuelve? |
|---|---|
| un campo de peso 1 | no |
| la variación de una corriente, *el caso que vigilaba Astra* | vuelve como otro campo que ya estaba en la lista, y cae con él |
| otros dos casos que he encontrado | uno cae, y del otro no se nota nada |

**3. ¿Hay un segundo giro?** Para descartarlo, dos cuerdas que chocan casi de frente no deben perder información. *Sale de la gravedad:* a energía alta gana a las demás fuerzas de largo alcance. Si hubiera varias gravedades, separarían las cuerdas en mundos que no se tocan. Dentro del nuestro, la cuenta es la misma.

**4. Una lista mal nombrada.** Se decía que «69 operadores» eran todos. *Eran 69 casillas de una tabla.* La prueba nueva ya no usa la tabla.

**5. ¿Y con más de 4 dimensiones?** El programa viejo miraba un solo plano. Ahora la prueba vale para todas las direcciones a la vez.

**Lo que no digo.** No explica el 4 ni el 1/6. Que las cuerdas se unan en un punto sigue puesto a mano.

**Confianza:** *a mano, con los signos comprobados por código en ejemplos pequeños. Un autor. Astra ha leído cuatro secciones de la primera versión y ha corregido una fórmula. No ha leído la ley entera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15500 a R15510, propuestas. Programa: [core_repair1.py](../scripts/core_repair1.py), veinte segundos, fracciones exactas; salida: [core_repair1.txt](../data/core_repair1.txt). *Las objeciones, la extracción por modos y el atajo de P5′ son de Astra.* Leídos: core-partner, core-review18, core-lasttwo, core-law4, core-review19 (257c495f) y core-measured (76ca07ab). Números entre paréntesis: condiciones de core-law4.

| Punto de Astra | Resultado |
|---|---|
| 1. Las 69 | **aceptado.** Son columnas; la prueba nueva no las usa |
| 2a. Torres tras la proyección | **demostrado,** con una frase que se hace explícita en la 4 |
| 2b. Símbolos Φ_nm y μ no independientes | **demostrado** por su camino |
| 2c. Peso 1 y peso 2 invisibles | **demostrado:** nada vuelve |
| 3. Polo frontal invertible | **demostrado,** con número finito de cuerdas de cada masa, incluida la masa cero, y tirones regulares cuando q → 0 |
| 4. P2 + P3 no son la premisa antigua | **aceptado.** Cambia el texto |

**Notación.** X^a: posiciones a lo ancho, a = +, −, m, con m las direcciones fuera del plano de giro. z = p⁺ en ese plano (no la longitud). ε = longitud del gravitón. Cuerda = estado con L₀ = L̄₀ = 0, costes incluidos. μ = M²/2, así que p⁻ = −(μ + p_m²/2)/z. K_nm = modo de un campo interior de pesos (h, b); baja el peso n a la izquierda y m a la derecha. Paréntesis (h, b): un campo «mixto» tiene los dos positivos.

## 1. La proyección deja torres completas (R15500)

**Lema.** Supongo:

- **T1.** ∂Xⁱ y ∂̄Xⁱ vuelven a sí mismos al rodear cualquier cuerda, y los descartes conmutan con ellos.
- **T2.** Las energías del resto tienen un mínimo.

Entonces el espacio, antes de igualar niveles, es *(todas las vibraciones de X) ⊗ H*, sector por sector. H lleva la acción completa de las L_n y L̄_n interiores. Un par interior aparece en alguna cuerda si y solo si su desajuste, (h − a_izq) − (b − a_der), es entero. Entonces aparece con cualquier vibración de X, salvo un número: el nivel de un lado respecto al otro.

**Prueba.**

1. Por T1 los modos α_n, ᾱ_n actúan en cada sector, con n entero, y respetan los descartes. Su álgebra es la de siempre.
2. Por T2, bajando con α_n, n > 0, se llega a un estado que todos anulan. Una representación así del álgebra es suma de copias de la torre completa. H es el conjunto de copias.
3. T_int = T − T_X se hace con campos que sobreviven. Conmuta con α. Luego sus modos actúan en H: *los descendientes interiores están.*
4. Solo queda L₀ = L̄₀ = 0. Dado un par con desajuste entero d, pongo un cuanto pesado a la izquierda, de modo N, y otro a la derecha, de modo N + d. Vale para todo N grande. ∎

**T1 se escribe dentro de la condición 4: es parte de lo impuesto.** *Conservar el momento total no basta* (Astra): que un descarte conmute con el modo cero no implica que conmute con cada vibración. Hay razones para esperarlo. Un descarte que gire X dejaría cuerdas atadas a un sitio, y uno que gire solo un lado pediría p = −p; los dos chocan con la 3. *Pero eso no es una prueba de T1.* La parte par, los giros interiores y sus sectores la cumplen, porque actúan solo en el resto: los fermiones ψ a lo ancho cuentan aquí como «resto».

**Por qué el corte en modos hasta 2 no lo daba.** Con cuerdas sin vibraciones no hay ni una ecuación sobre un K mixto (control del programa, parte 3).

## 2. La extracción, sin tabla (R15501, R15502)

### 2.1 Las tres herramientas

**E1. Una ocupación por lado.** Tomo el coeficiente de α^a_r ᾱ^b_s, con r y s no nulos. Entre una cuerda y otra que se diferencian en un cuanto por lado, y con los mismos dos espectadores pesados, solo entra K_(−r,−s). *Comprobado en 252 casos, con desajustes de −3 a 3.*

**E2. Recuperar el cero.** Para K cuasiprimaria:

    [L₋₁, [L̄₋₁, K₁₁]] = + h b K₀₀        [L̄₋₁, R₀₁] = − b R₀₀

*Signos comprobados* con un campo (1/4, 3/4) en 16 parejas de estados. Fallan, como deben, con el signo cambiado y con h b = 1. Para αα en un mismo lado uso r + s ≠ 0 y luego E2. **Si b = 0 no hay nada que recuperar: por eso el giro propio, que va por un lado, sobrevive.**

**E3. Separar campos y μ.** Si Σ X_n = 0 para una familia de campos de pesos h, aplicar L_k y restar da Σ (h − 1) X_n = 0. Repetido, cada h cae solo. Los descendientes se separan igual: ∂Φ da −nΦ_n. Y μ se separa al subir N en los dos lados: cambia μ, y nada más.

### 2.2 Qué puede quedar a primer orden

La lista efectiva son *todos* los campos locales de peso total ≤ 3 y giro +2: productos de X por un campo interior *cualquiera*. Son un número finito por la 4. P5 pide que cada elemento lleve ε·p = z. Todo lo que no lleve z debe dar cero.

| Pieza | Ecuación sin z | Queda |
|---|---|---|
| ∂X^a ∂̄X^b K mixto | α^a_r ᾱ^b_s K_(−r,−s) = 0 | nada, por E1 y E2 |
| ∂X^a ∂X^b A con h > 0 | α_r α_s A_(−r−s,0) = 0 | nada |
| ∂X^a ∂X^b Ā, Ā solo derecho | cambios de un cuanto de a a b | la traza, junto a T_int: es L₀ Ā₀ = 0. No hace nada |
| ∂X^a ∂̄X^b K izquierda, b = − o m | p^b α^a_r K₋ᵣ = 0 | nada |
| ∂X^a ∂̄X⁺ K izquierda | – | **a primer orden, el giro propio o la fase**; ver 2.3 |
| ∂X^a R, con h > 0 | α^a_r R_(−r,0) = 0, también con ∂²X | nada |
| ∂̄X⁺ R izquierdo, ∂X⁺ R̄ derecho | – | **quedan**, sin α |
| solo interior | elemento sin z | nada que se note |

Lo mismo cambiando los lados. *Es la misma lista final de R15180, ahora sin suponer símbolos independientes ni cortar modos.*

### 2.3 El caso serio: ∂X⁻∂̄X⁺C, con C de giro +2

Sin z queda −μ (C₀ + C̄₀) más términos que no saben de μ. Subiendo los espectadores, C₀ = −C̄₀. Luego C₀ conmuta con todo lo izquierdo.

**No basta con esto:** una corriente sin carga lo cumple, y zα⁻C₋ₙ tiene la potencia permitida. *R15180 no lo veía.* Se cierra así:

1. Uso los gravitones de giro +2 y −2 *con la misma base de estados pesados y el mismo camino p → p + q*, y divido cada uno por su factor principal. Leen (giro + fase) y (−giro + fase). La fase viene del cambio de base a lo largo del camino: es idéntica en los dos y se resta. *El giro solo* es Σ₀ + Σ̄₀, corrientes locales por lados.
2. Σ y C son corrientes *mutuamente locales dentro de los módulos accesibles*, y su producto tiene polos dobles como mucho. C tiene giro 2 y no siente Σ̄. Luego [Σ₀, Cₙ] = 2Cₙ, y [Σₙ, C₀] = 2Cₙ. El término central lleva n δₙ₀ y desaparece.
3. Pero C₀ conmuta con Σₙ. **C = 0.** ∎

El mismo argumento quita toda parte simétrica sin traza de K en D > 4. Queda la antisimétrica, que es el giro, y la traza, que es la fase.

## 3. Lo invisible a orden principal (R15503, R15504)

**La geometría.** A primer orden, un campo W de la lista de orden cero aporta

    G(W) = Σₙ>₀ (1/n) (W₋ₙ Lₙ − L₋ₙ Wₙ)     más lo mismo a la derecha

*Todo lo demás es local en el punto.* Llevar U y O por el cambio de coordenadas solo añade, a orden ε, campos de peso ≤ 2. Ya están en la lista efectiva de 2.2. Lo que hay que mirar es G. Sobre ∂X⁺∂̄X⁺ da solo z y z² *(575 cuerdas, hasta nivel 3; con el signo de salida cambiado aparece z⁰)*.

### 3.1 Peso 1: no vuelve

- **Mixto.** Vale el argumento de Astra: [Lₙ, K₀₀] = (h − 1) n Kₙ₀, y K = 0.
- **De un lado.** *Su argumento necesita un complemento.* Que C₀ conmute con las Lₙ es cierto, pero G no es un conmutador: contiene C₋ₙLₙ. Con C₀ = 0 y Cₙ ≠ 0 aparece z⁻¹ α⁺ₙ C₋ₙ/n. Ningún campo de peso 2 puede compensarlo: P5 a *orden cero* da Cₙ = 0. **Misma conclusión.**
- **Cuenta:** entra en ε⁻¹; con la geometría, en ε⁰. *Muere ahí, y no llega a ε¹.*
- **Pesos no enteros:** sus potencias de ε no son enteras y no se mezclan.

### 3.2 Peso 2: la lista de invisibles es más larga

| Campo invisible | A primer orden |
|---|---|
| ∂C, ∂K; ∂̄C̄, ∂̄K | **se absorbe:** G(∂C) = (:T C:)₀ − C₀L₀ − C₀. En una cuerda L₀ = a: un campo local de peso 3 y (a + 1) veces otro de peso 1 |
| Φ de pesos (1, 1), con Φ₀₀ = 0 | p⁻ α⁺ₙ Φ₋ₙ,₀/n, sin z suficiente. No lo compensa nadie (abajo): Φₙ₀ = Φ₀ₙ = 0. Lo que quede no se ve |
| ∂̄X^a S_a + ∂X^a S̄_a, con S₀ = −S̄₀ | −μ α⁺ₙ S₋ₙ/n: lleva μ, y lo local no. **S = 0** |

**La respuesta a Astra: absorber.** No hace falta transportar U y O aparte. *La cuenta, con modos de plano y la ∂ del cilindro:*

1. (∂C)ₙ = −n Cₙ, luego G(∂C) = Σₙ>₀ (C₋ₙLₙ + L₋ₙCₙ).
2. (:T C:)₀ = Σₙ≥₋₁ C₋ₙLₙ + Σₙ≤₋₂ LₙC₋ₙ. Tiene dos piezas de más: C₀L₀, y [C₁, L₋₁] = C₀.
3. **G(∂C) = (:T C:)₀ − C₀L₀ − C₀**, que en una cuerda es (:T C:)₀ − (a + 1) C₀. Con modos de cilindro, desplazados para que L₀ = 0, cambia el reparto y no la suma. Para K de peso h, el último término es h K₀₀.

El término T C contiene ∂X⁺∂X⁻C, que es una fila de 2.2: *su coeficiente total es cero.* Las piezas con C₀ no llevan z ni μ y van a la fila «solo interior». **La ecuación anterior era falsa y la conclusión se mantiene.** *Por código, con a = 1 y a = 1/2:* ningún fallo entre 575 cuerdas; sin C₀L₀ fallan las 575.

**Por qué Φ(1,1) no se compensa.** Subiendo los espectadores separo lo que lleva μ. Queda Φₙ₀/n contra un campo local de peso total 1. Pongamos Φₙ₀ = n Kₙ₀, con K de peso h. Aplico L_m:

    −n Φₙ₊ₘ = n ((h − 1) m − n) Kₙ₊ₘ,   luego   h m n Kₙ₊ₘ = 0

Solo vale h = 0, y ese campo no tiene modos izquierdos no nulos. *Si hay varios K a la vez, E3 los separa:* Φₙ₀/n se mueve como un peso 0, y ninguno de ellos lo tiene.

## 4. P5′ con el paso corto (R15505, R15506)

**Condición suficiente.** *Para cada masa, el residuo del polo en t = 0 es una matriz invertible en un abierto de s.* Con eso el choque A(s, t) es invertible en ángulos pequeños. Dos ángulos cercanos bastan: T(k′) = A T(k) A⁻¹ da la misma traza del cuadrado, 2α + 2β p_⊥², luego β = 0. *No uso el choque lejos del polo.* Los pasos 4 y 5 de core-lasttwo siguen igual.

**La intento deducir. Sale.** Todo es a orden árbol y *en el límite de frente:* s fijo, fuera de sus polos, y t → 0 con la transferencia q → 0. R(s) = lím t A. Después, el coeficiente principal de R en s. *No digo nada de un punto complejo cualquiera con t = 0.*

**Hipótesis de regularidad.** Cuando una cuerda sin masa se ablanda, q → 0, el acoplo de tres cuerdas es V = V₀ + O(q), *con un mismo V₀ para todas las direcciones complejas de q.* Es polinómico en la polarización, escrita con tensores sin duales altos: como mucho ⌊(D − 2)/2⌋ filas. Los estados pesados van en una base lisa, con normalización relativista. *Que el límite sea solo acotado en cada dirección no basta* (Astra). Va en la condición 2.

**1a. Giro entero, tensor simétrico** *(prueba de Astra, rehecha)*. Escribo la polarización e⊗…⊗e, con e² = 0 y e·q = 0.

- Cambiar e en e + βq no se nota. A primer orden en q: q·∂_e V₀(e, p) = 0, para todo q nulo ortogonal a p y a e.
- Con e·p ≠ 0, el plano (p, e) no es degenerado: su determinante es −(e·p)². Su ortogonal tiene dimensión D − 2 ≥ 2, y los q nulos complejos lo llenan.
- Esas son justo las direcciones que conservan e² = 0 y e·p. Ese conjunto es una esfera compleja, conexa. Luego V₀ solo depende de e·p, y por grado **V₀ = (e·p)^j G**, con G hermítica en las cuerdas H de esa masa.

**1b. Simetría mixta: no tira a orden cero** *(D ≥ 6; en D = 4 y 5 no existe)*. *Prueba con la reparación de Astra, rehecha.* La polarización tiene r filas e₁, …, e_r, con 2 ≤ r ≤ ⌊(D − 2)/2⌋: vectores nulos, ortogonales entre sí y a q, e independientes. La fila i entra con grado sᵢ.

- **La identidad vale fila a fila.** Las rotaciones de Lorentz que dejan q fijo incluyen unas «traslaciones», eᵢ → eᵢ + βᵢ q. Un estado de giro finito no las nota. Los βᵢ se eligen por separado *si las eᵢ son independientes módulo q*, no solo en el espacio total.
- La forma de la tabla permite e₂ → e₂ + c e₁. Con e₁·p ≠ 0, elijo c para que e₂·p = 0. Fijo **q = λ e₂**, que cumple q² = q·p = 0.
- *El salto que tenía:* ahí e₂ es cero módulo q, y el punto primero no se puede usar.
- *La reparación:* las eᵢ llenan un espacio nulo de dimensión r, y en D dimensiones complejas caben ⌊D/2⌋ ≥ r + 1. Hay, pues, otro vector nulo f, independiente y ortogonal a todas. Pongo **e₂ + t f** en la segunda fila. Con t ≠ 0 las filas son independientes módulo q.
- Con β₂ = −1/λ y los demás cero, la fila pasa a ser t f. Por el grado:

      V(e₁, e₂ + t f, …; q) = t^(s₂) V(e₁, f, …; q)

- **Primero t → 0 con λ fijo:** V(e₁, e₂, …; λe₂) = 0. **Después λ → 0:** V₀(e₁, e₂, …) = 0. Por continuidad vale también si e₁·p = 0. ∎
- *D = 6 con dos filas:* caben tres vectores nulos, justo los que hacen falta. Hay dos f posibles, uno por cada mitad autodual del giro. Se toma el de la partícula que se mira.
- *Por código en D = 6:* los tensores covariantes de SO(6) de formas (1,1), (2,1) y (2,2) tienen dimensión 15, 64 y 84, y los que llevan q en la segunda fila los llenan. *No son polarizaciones físicas de SO(4).* Control: en el simétrico de dos índices se llenan 19 de 20, y queda (e·p)². El programa no comprueba el límite en t y λ.
- *Tensores antisimétricos, con representante regular:* caen en todo D ≥ 4, porque en reposo q ∧ f, con f ortogonal a q, llena todas las componentes. **En D = 4 el campo B es dual a un escalar.** Esto dice que el representante B regular no tira a orden cero; *no prohíbe un acoplo escalar cualquiera en otra descripción.* Un escalar así ya entra en 1a con j = 0, y no toca el primer coeficiente.

**2. Giro semientero: no aparece en R** *(prueba de Astra, rehecha; sustituye a mi esbozo)*. La suma de polarizaciones contiene q̸. Lo que la acompaña es de grado cero en q, y sus piezas con una referencia fija son gauge. Los vértices son regulares. Luego el numerador es O(q) y **t A → 0 para cualquier fermión sin masa**, de giro 1/2, 3/2 o el que sea. *A puede crecer como 1/√|t|; t A, no.* No necesito excluir los de giro 5/2.

**3. El residuo.** Hay un número finito de partículas sin masa (4). Por 1 y 2, R es un polinomio en x = p₁·p₂. Con J el giro mayor que tira, su primer término es x^J Q, con Q = Σ_a G_a ⊗ G_a.

**4. J ≤ 2.** La relatividad pide que Σ G_a p^(J−1), sin trazas, se conserve. Si J ≥ 3, los tensores P k′ y k′k′ son independientes, también de la métrica, y dan G₁A = 0. Luego G_b G_a = 0 para todo a, G_a² = 0 y G_a = 0. Si J = 2, P y k′ son independientes: (G_b ⊗ 1 − 1 ⊗ G_b) A = 0, y en el límite (G_b ⊗ 1 − 1 ⊗ G_b) Q = 0.

**5. Los tirones conmutan** *(prueba de Astra, rehecha)*. Roto los gravitones entre sí y quito las combinaciones nulas, hasta que tr(G_a G_c) = d_a δ_ac, con d_a > 0. De 4 sale G_b G_a = Σ C_ca G_c, con C_ca = C_ac.

- d_c C_ca = tr(G_c G_b G_a). Su conjugado es tr(G_a G_b G_c) = d_a C_ac = d_a C_ca. Luego d_c C_ca = d_a C_ca*.
- Los d son positivos: C_ca es real. Entonces G_b G_a es hermítica, y **G_b G_a = G_a G_b.** *Mi cadena de índices anterior da lo mismo.*

Cada cuerda i lleva un vector g_i, y (4) dice: g_i = g_j, o g_i·g_j = 0.

**6. H se parte en mundos.** Nuestro gravitón tira de toda cuerda (9, por R15421; o por 7 y 12, porque a orden cero la unión es ∂X⁺∂̄X⁺ por la identidad), así que g_i ≠ 0. En cada mundo Q = |g|² × 1. El determinante de R es un polinomio en s con primer coeficiente no nulo: **invertible salvo en un número finito de s.**

**7. T′ no une mundos** *(como lo escribe Astra)*. Sean g_i ≠ g_j. En un ángulo genérico P, k y k′ son independientes. La conservación de Σ g p da entonces cero para todo choque que empiece o acabe en el par (j, i), y para todo paso de (i, i) a (j, l). Proyecto la conservación de T′ de (i, i) a (j, i): solo queda T′_ji A_ii = 0. A_ii es invertible, luego **T′_ji = 0.** Dentro de cada mundo vale lo de arriba. ∎

**Qué usa:** choques con solo polos y tirones regulares (2), D ≥ 4 (3), número finito de cuerdas de cada masa, *incluida la masa cero* (4), normas positivas (5), relatividad y tirón (9). La identidad de Ward de core-lasttwo 1.1 la concede Astra; no la he rehecho. Si P5 se impone con J completo, P5′ sobra. *No supongo un solo gravitón.* Mejora R15320 y R15321.

**¿Hay que limitar qué partículas sin masa se admiten? No.** *Siguen siendo 12 condiciones.* Lo que se añade es la regularidad, dentro de la 2, y se usa en todo D. **En D = 4 el caso de simetría mixta está vacío.** Fuera de D = 4 importa porque el paso 1 da los topes 26 y 10 y se usa contra el 8. *Astra no añadiría una condición 13 si la 2 dice «regular» con un V₀ común.* Sin eso, habría que escribir «para D ≥ 6, las partículas sin masa que tiran a orden cero son tensores simétricos», y serían 13.

## 5. Las 69 (R15507)

*18 = 3 + 3 × (4 + 1). 61 = 4 + 3 × (14 + 4 + 1), y 8 derivadas de corrientes de un lado: 69.* Confirmo la cuenta de Astra.

- Son **columnas del ansatz**, no operadores independientes ni un teorema de completitud.
- Faltaban ocho columnas: ∂Φ y ∂̄Φ mixtas por una ∂X. Por partes, ∂X ∂Φ = −∂²X Φ más una derivada total; si la derivada es del otro lado, su modo cero es cero. *No hay que sumarlas.*
- **Sin probar con aquella tabla:** independencia de los símbolos, más de un plano, modos mayores que 2, y el caso de 2.3. *La sección 2 cubre los cuatro.*

## 6. D > 4

| Lugar | ¿Un solo plano? | Qué se hace |
|---|---|---|
| La tabla de 69 | sí | sustituida |
| Secciones 1, 3 y 4 | no | valen para todo D ≥ 4; el punto 1b de la 4 solo hace falta en D ≥ 6 |
| Sección 2 | no | uso también p_m ≠ 0: ε·p sigue siendo z |
| Tres X y Φ = 1 | solo en D = 5 cabe, con el tensor de tres índices | da α⁺₋ᵣα⁺ᵣ p₅ sin z: cae |
| Cierre, 1.2 paso 9 | usa dos direcciones | basta un par; girar da los demás. S^{1k}, con k distinto de 1 y 2, no lleva α²₋ₙu a α¹₋ₙu |

*Plano por plano no bastaba:* no veía S^{+m} ni la parte simétrica. Con las rotaciones completas, sí.

## 7. Texto para core-law4

*No he tocado ese archivo. Los textos encajan en la edición limpia de la integración 95.*

**Tabla 1.1, condición 2, columna «Dicho exacto»:**

> orden más bajo, también por dentro; los choques, a ese orden, solo tienen polos, *y el acoplo de tres cuerdas es regular cuando una sin masa se ablanda: tiene un primer término de Taylor, el mismo para todas las direcciones complejas de q, con la polarización escrita en tensores sin duales altos*

**Tabla 1.1, condición 4, columna «Dicho exacto»:**

> X y un resto ajeno a X, *también después de los descartes: ∂X y ∂̄X vuelven a sí mismos alrededor de toda cuerda, y los descartes conmutan con cada una de sus vibraciones*. Por debajo de cada energía el resto tiene un número finito de estados; *así hay un número finito de cuerdas de cada masa, también de masa cero*. Si hay varios vacíos, se mira el mundo de nuestro quark

**Debajo de la tabla, punto «La 10, fuera de la lista». Texto entero:**

> **La 10, fuera de la lista.** *Deducido (R15240, R15241, R15505, R15506, R15508 a R15510):* la gravedad no lee un segundo giro. Basta que el residuo del choque de frente se pueda invertir en un abierto de energías, para cada masa. Eso sale de la 2, la 3, la 4, la 5 y la 9, con la gravedad como vibración (7), y sin suponer un solo gravitón. Si hay varios mundos, la prueba se hace dentro de cada uno. A mano. Astra ha leído la prueba y ha escrito parte de ella, también en el caso de simetría mixta, que solo existe en D ≥ 6.

**Punto «Quién hace qué en el paso 1».** Añadir al final:

> *La extracción está en core-repair1 (R15500 a R15504): usa torres completas de X y cuenta lo que no se ve a orden cero. Vale para todo D ≥ 4.*

**Sección 5, punto «Las tres juntas devuelven…». Sustituir por:**

> **Las tres no son la premisa 3 escrita de otro modo.** La 12 pide una unión local y fija con una cuerda corta de p⁺ no nulo. La gravedad ve solo la suma de los lados. *Al añadir la extracción por modos y la conservación en los choques,* se reconstruyen el giro y el empujón de cada lado sobre las cuerdas físicas. Que valga para todos los observadores no está probado, y no se usa.

**Sección 6, fila «Cae la lista de operadores de core-review18, 2.1».** Poner «Cae la extracción de core-repair1, secciones 1 a 3».

**Nota de Astra, al principio.** Sustituir entera por:

> **Lo que ha leído Astra, y nada más.** Primero, core-partner 1.2, core-review18 sección 2 y core-lasttwo 1.2: favorable al mecanismo, con cuatro juntas por escribir. Después, las secciones 1, 2.3, 3.2 y 4 de core-repair1, en su versión eb54aeed. Da por válida la 1 con la frase que hoy está en la condición 4, y la 2.3 con dos precisiones. Corrigió una ecuación de la 3.2, que no cambia la conclusión. En la 4 encuentra razonable el paso con sus hipótesis, y aportó varias pruebas. Por último, el punto 1b de la sección 4 en la versión e98fb351: favorable, con un salto que ella misma reparó. *No ha auditado el resto de core-repair1 ni de este texto, y no ha repetido el programa.* **No es una revisión de la ley.** En sus palabras: «No he revisado toda la ley».

**Encabezado.** Donde dice «y pide escribir unas juntas antes de quitar la premisa 3», poner «las juntas que pidió están escritas en core-repair1, y ha leído cuatro de sus secciones».

**Sección 6, primera fila.** Quitar «y ella está de acuerdo»; poner «*hecho,* con la lectura parcial que dice la nota del principio».

**Sección 8, punto 1.** Sustituir por:

> **No quedan juntas abiertas en el paso 1.** Sin segundo lector: las secciones 2.1, 2.2, 3.1, 5 y 6 de core-repair1, y su programa.

**Recuento: 12 condiciones, 9 impuestas y 3 extrapoladas.** *No pasa a 13.* La 2 y la 4 tienen un trozo más cada una: *son hipótesis, y pesan.* *La condición 13 se discute en otro informe; aquí no la toco.*

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15500 | If the discards and new sectors leave dX single valued and the inner energies are bounded below, the projected string space is (all oscillators of X) times an inner space with full inner Virasoro action; an inner pair appears in strings exactly when its level mismatch is an integer, and then with any oscillators up to one level condition | symbolic, by hand |
| R15501 | Extraction by one changed occupation on each side with heavy common spectators: mixed inner fields fall at power zero of eps.p, and [L_-1,[Lbar_-1,K_11]] = h hbar K_00 recovers the zero mode; inner modes and the mass need not be independent symbols | symbolic, by hand; signs and 252 transitions by code |
| R15502 | Among all local fields of total weight at most 3 and any D >= 4, a first-order pull proportional to eps.p leaves only (own spin or phase) times dX DX+ and one-sided pieces without oscillator; the current of own spin 2, without charge, needs both graviton helicities to be excluded | symbolic, by hand; replaces the proof of R15180 |
| R15503 | No field of weight 1 invisible at leading order returns at first order: a mixed one vanishes, and a one-sided one without charge would already give a pole in eps.p at leading order | symbolic, by hand; example by code |
| R15504 | Invisible fields of weight 2 are derivatives of weight 1 fields, (1,1) fields without zero mode, and pairs dX S with cancelling charges; the first are absorbed exactly, G(dC) = (:TC:)_0 - C_0 L_0 - C_0, the second leave nothing visible, the third vanish by varying the mass | symbolic, by hand; identities on 575 strings by code |
| R15505 | Sufficient condition for P5': the residue of the forward pole is invertible on an open set of s for each mass; two nearby angles are enough | symbolic, by hand |
| R15506 | That condition follows from tree poles, finitely many strings of each mass including zero, positive norms, D >= 4, relativity and the pull of gravity on every string with couplings regular for soft massless strings: leading pulls of spin 3 or more vanish, spin 2 pulls commute and split strings into worlds, and inside each world the leading residue is a positive number | symbolic, by hand; small matrices by code |
| R15507 | The 18 and 69 of R15180 are columns of an ansatz, 3 + 3 x 5 and 4 + 3 x 19 + 8, not independent operators nor a completeness theorem; eight columns with derivatives of mixed fields are redundant by parts | symbolic, count by code |
| R15508 | At order zero a massless particle of integer spin j with symmetric polarisation pulls on massive strings as (e.p)^j times a hermitian matrix, for D >= 4 and couplings regular as q -> 0 | symbolic, by hand; proof by Astra, rederived |
| R15509 | Massless particles of mixed symmetry (D >= 6) and antisymmetric tensors have no pull at order zero on massive strings: the shifts e_i -> e_i + b_i q of each row are independent when the rows are independent modulo q; with q = lambda e_2 and the row e_2 + t f, f one more null vector, t -> 0 and then lambda -> 0 give zero; needs one common Taylor term for all complex directions of q, in tensors without high duals; in D = 4 this speaks of a regular B field, not of a scalar in another description | symbolic, by hand; step t, lambda by Astra, rederived; covariant tensors of SO(6), dimensions 15, 64, 84, by code |
| R15510 | In the forward limit t -> 0, q -> 0 at fixed s, t A receives nothing from the exchange of any massless fermion at tree level, for regular vertices and relativistic normalisation; A itself may grow as 1/sqrt(t) | symbolic, by hand; proof by Astra, rederived |

**Dependencias:** R15501 y R15502 de R15500; R15503 y R15504 de R15502; R15505 de R15240; R15506 de R15505, R15508, R15509 y R15510. Libres: R15511 a R15519.

**Enmiendas propuestas**

- **R15180:** «69 local operators» pasa a «69 columns of an ansatz»; la prueba es ahora R15502.
- **R15181, R15187:** añadir R15505 y R15506. **R15241:** el paso 1 es R15506.
- **R15186, R15204:** matizar «returns premise 3 in light-cone form»; texto de la sección 7.
- **R15320, R15321:** «superseded in the proof by R15506».
- **R15080 a R15082:** dependen además de R15500, R15502 y R15504.

## 9. Límites

1. Un autor, y todo lo general está a mano. Astra ha leído 1, 2.3, 3.2 y 4 en la versión eb54aeed, y 4, punto 1b, en la e98fb351; *no ha auditado el resto ni repetido el programa.*
2. **Donde lo atacaría yo:** la hipótesis de regularidad. *Se pone, no se deduce de la 12.*
3. *Tomado sin rehacer:* la expansión en ε y las coordenadas de core-partner, que P5 obliga a llevar ε·p a primer orden (R15181), la identidad de Ward, y el cierre de R14460 y R15183.
4. El programa usa un plano y bosones libres por dentro. *Comprueba signos y ejemplos, no los lemas.*
5. Orden más bajo, tres cuerdas. No he mirado el resto de core-law4.
6. Sin fuentes nuevas y sin reclamar novedad: el lema de la sección 1 es estándar, y el del punto 5 de la 4 se parece a resultados conocidos sobre varios gravitones, que no he abierto.
7. Ejecutado: `core_repair1.py` y `ruff` sobre él. Ni pytest ni Lean.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*; la tercera edición sigue en vigor.

## 10. Siguiente paso

Quien coordine aplica la sección 7 al borrador. *Nada más que hacer en el paso 1 desde esta línea.*

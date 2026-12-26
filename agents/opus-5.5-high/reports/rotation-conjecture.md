# La conjetura de la rotación (R7460): enunciado, prueba e intento de romperla

Tarea `rotation-conjecture`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs R7580 a R7589, solo propuestas. Sin PR. Código propio, no se reutiliza el de `local-hidden-invariants`. Los criterios, subidos antes de calcular (a5f4fd27), están al final sin cambios.

# Resultado

**Tal como está escrita, R7460 es falsa. Es verdadera, con prueba escrita, en tres casos que se pueden comprobar modelo a modelo.** Un solo código y una sola cabeza: nadie más lo ha revisado.

1. **Rotación unitaria (la que conserva D = 0): refutada cuando hay término de Fayet-Iliopoulos.** Juguete exacto: SU(2) × U(1) anómalo, cinco dobletes, regla Z₈. Hay un punto con W = 0, dW = 0 y D = 0 exactos, con 15 monomios encendidos que se compensan (W hasta grado 6), y ningún giro unitario los apaga todos. Vale para todos los coeficientes, no solo los genéricos. Un giro complejo sí los apaga. Lo mismo con SU(3) y tripletes. *Symbolic.*
2. **Rotación compleja: refutada cuando el grupo oculto tiene dos factores no abelianos y campos cargados bajo los dos.** Juguete exacto: SU(2) × SU(2) × U(1) anómalo con dos bidobletes. Hay un vacío exacto de W cortado a un grado fijo (4 y 6 calculados) y una base de Gröbner igual a 1 demuestra que ningún giro, unitario o complejo, apaga todos los monomios. También sin términos de masa en W. *Symbolic.* **Límite:** ese vacío cumple dos condiciones sobre dos números en cada grado de corte; no sobrevive si se exige W = dW = 0 en todos los cortes a la vez. El del punto 1 sí.
3. **Demostrada sin término de Fayet-Iliopoulos**, para cualquier grupo, con giro unitario (teorema A abajo), si W llega a grado suficiente (hipótesis H2; se cumple sola si se pide a todos los cortes). *Prueba escrita, no formalizada.*
4. **Demostrada con término de Fayet-Iliopoulos y giro complejo** si el grupo oculto que actúa es un toro por factores SU(2) y cada campo es singlete o doblete de un solo factor (teorema C). Es, según su informe, el caso de E62FC0CF2572 dentro de sus clases (14 U(1) y un SU(2) con dobletes). *Prueba escrita, no formalizada.*
5. **Exploración al azar** (60 modelos pequeños, 191 vacíos): ningún contraejemplo a los teoremas dentro de sus hipótesis (25 casos con compensación); fuera de H2 la regla falla. *Numerical, muestra pequeña.*
6. **Casos reales.** En los dos puntos certificados de la clase 18 de B565D9970A05 hay un giro **unitario** que deja 0 de 3595 monomios encendidos (antes: 1524 y 22). El segundo punto estaba «no concluyente»; aquí sale. *Numerical, doble precisión.* Los 15 puntos de E62FC0CF2572 no se han repetido: en la rama solo están sus resúmenes, no los vevs.

**Qué significa para los veredictos.** Un árbol de «monomios apagados» contiene todos los vacíos solo si (a) el grupo oculto está en el caso 4, (a') «a todo orden» significa todos los cortes a la vez, y (b) la poda por D usa una condición que valga en un marco complejo. He leído la poda de `e62f_set_tree.py`: es la condición de cono sobre las cargas de Cartan de los campos aún no apagados, que sí vale (sección 5). Con eso, los «no hay» de E62FC0CF2572 dejan de depender de una conjetura y pasan a depender de hipótesis concretas (sección 6). En modelos con bidobletes o sextetes (3,2), como B565D9970A05, la regla no sirve para cerrar nada.

# 1. Enunciado preciso

- **Campos y grupo.** V es el espacio de los campos que pueden tomar vev. G es el grupo gauge complejo que actúa en V (todos los U(1) y los factores no abelianos ocultos), K su parte unitaria, T un toro máximo. La base de campos es una base de pesos de T: los «monomios» son productos de componentes en esa base.
- **Reglas de selección.** F es un grupo finito abeliano que multiplica cada campo por una fase (diagonal en la base de campos, conmuta con G). W cambia con un carácter χ de F. «Invariante de tipo W»: polinomio invariante bajo G y de peso χ bajo F. «Monomio de W»: monomio que aparece en algún invariante de tipo W.
- **Hipótesis H1.** Los términos permitidos en W son todos los invariantes de tipo W. Una regla que no venga de una simetría, o un coeficiente que sea cero por otra razón, queda fuera.
- **Genérico.** W = Σ c_k I_k, con I_k una base de los invariantes de tipo W hasta el grado de corte N. «Genérico» = c fuera de un cerrado propio del espacio de los c. No es genérico entre monomios: los monomios de un mismo invariante llevan coeficientes ligados.
- **A todo orden**, tres sentidos que no son iguales. (a) *Corte fijo:* W = W_N para un grado N; es lo que cumplen los puntos numéricos de grado 8 a 10. (b) *Todos los cortes a la vez:* W_N = 0 y dW_N = 0 para cada N; es el más exigente y el que usan los árboles. (c) *Serie sumada:* hace falta convergencia y un Bertini analítico que no he probado.
- **Hipótesis H2 (grado suficiente).** Los invariantes de tipo W forman un módulo finitamente generado sobre los invariantes de peso trivial. Sea N₀ el mayor grado de sus generadores. Los teoremas piden N ≥ N₀ en el sentido (a); en el sentido (b) se cumple sola. Con N < N₀ un invariante de tipo W de grado mayor que N puede no anularse en el vacío y los teoremas no dicen nada (la exploración de la sección 3b encuentra esos casos).
- **D = 0.** Σ φ† T^a φ = 0 para todos los generadores, salvo el U(1) anómalo, donde vale −ξ. Supongo que la dirección de ξ en el espacio de cargas es racional.
- **Versión K.** Existe k en K con todos los monomios de W apagados en k·p. k·p sigue teniendo D = 0.
- **Versión G.** Existe g en G con todos los monomios apagados en g·p. g·p ya no tiene D = 0, pero conserva W, dW y los rangos de las matrices de masa.

# 2. Lo que se demuestra

Teoremas clásicos que uso y **no he abierto** (los nombro, no los cito como leídos): Bertini; Kempf-Ness (D = 0 sin ξ equivale a órbita cerrada, y los puntos con D = 0 de una órbita forman una sola órbita de K); Hilbert-Mumford y Birkes (un subgrupo de un parámetro lleva el punto a la órbita cerrada de su clausura); Matsushima (el estabilizador de un punto de órbita cerrada es reductivo); Luna (si un subgrupo reductivo H fija x y la órbita de x es cerrada, la del normalizador de H también); King (D = 0 con ξ equivale a poliestabilidad respecto al carácter de ξ). Abiertos, solo el resumen: Luty y Taylor, arXiv:hep-th/9506098 (el espacio de vacíos clásico descrito por los polinomios holomorfos invariantes y el grupo complejo); Thomas, arXiv:math/0512411 (introducción a la teoría geométrica de invariantes y la reducción simpléctica).

**Paso 1 (Bertini; aquí entra «genérico»).** Los I_k forman un sistema lineal de dimensión finita. Para c genérico, la hipersuperficie W = 0 es lisa fuera del lugar base B = {todos los I_k = 0}. Luego todo punto con W = 0 y dW = 0 está en B. Es el único sitio donde entra la genericidad. No dice nada de dW = 0 con W ≠ 0.

**Paso 1b.** Con H2, que se anulen los I_k hasta grado N equivale a que se anulen todos los invariantes de tipo W.

**Paso 2 (lema, prueba propia).** Sea π: V → V//G el cociente por invariantes; F actúa en él. *Todos los invariantes de peso χ se anulan en p si y solo si existe r en F con χ(r) ≠ 1 y r·π(p) = π(p).* Prueba: si r fija π(p), f(π(p)) = f(r π(p)) = χ(r) f(π(p)), así que f = 0. Al revés, si el estabilizador de π(p) en F está dentro del núcleo de χ, sobre la órbita finita de π(p) hay una función de peso χ que no se anula en π(p); se extiende al cociente (variedad afín, puntos cerrados) y se promedia sobre F sin cambiar sus valores en la órbita.

**Teorema A (versión K, sin ξ, cualquier G).** *H1, H2, c genérico, D = 0 con ξ = 0, W = dW = 0. Entonces hay k en K con todos los monomios de W apagados en k·p.*
Prueba. Por los pasos 1 y 2 hay r con χ(r) ≠ 1 y π(rp) = π(p). D = 0 da órbita cerrada para p, y también para rp, porque r es unitaria y conmuta con K. Dos órbitas cerradas con la misma imagen coinciden; por Kempf-Ness rp = k₀⁻¹p con k₀ en K. Entonces s = (k₀, r) fija p. k₀ es conjugado en K a un t del toro: s' = (t, r) fija p' = k₁p. s' es diagonal en la base de campos, así que cada componente encendida de p' tiene autovalor 1, y todo monomio encendido también. Pero un monomio de W tiene peso cero bajo T y peso χ bajo F: autovalor χ(r) ≠ 1 bajo s'. Ninguno está encendido. ∎
Es el argumento de `local-hidden-invariants`, con su hueco 1 convertido en hipótesis (F diagonal y conmutando con G).

**Teorema B (versión K, con ξ, dos casos límite).** *(i) Si todos los invariantes de G sin término constante se anulan en p, hay k en K con todos los monomios de peso cero apagados; no hace falta genericidad ni D = 0. (ii) Si la órbita de p bajo G es cerrada, vale la conclusión del teorema A.*
Prueba de (i). Hilbert-Mumford: hay g en G y un subgrupo de un parámetro μ del toro T tal que g·p solo tiene componentes de peso positivo bajo μ. Ese conjunto es estable bajo el parabólico de μ, y G = P·K, así que g = b·k y k·p = b⁻¹g·p también está en él. Un monomio de peso cero bajo T no puede tener todos sus factores de peso positivo. ∎
Prueba de (ii). Sea m el punto con D = 0 sin ξ de la órbita cerrada; por el teorema A, tras girar, s = (t, r) fija m. p = g₁·a·m con a en el U(1) anómalo complejo (central) y g₁ en G₁, el núcleo del carácter de ξ. a·m sigue en el espacio fijo V^s. Por Luna, la órbita de a·m bajo el centralizador de s es cerrada, y también bajo su parte Z₁ dentro de G₁ (subgrupo normal reductivo). Z₁ es estable bajo conjugación compleja, así que esa órbita contiene un m' en V^s con D de Z₁ nulo. La aplicación momento es equivariante bajo s, luego D_{G₁}(m') está en el álgebra de Z₁ y es cero entero. p y m' son dos puntos con D_{G₁} = 0 de la misma órbita cerrada de G₁: p = k·m' con k en K. m' está en V^s, y se termina como en A. ∎

**Teorema C (versión G, con ξ, dobletes).** *G = T₀ × SL(2)ⁿ con T₀ un toro; cada campo es singlete o doblete de un solo factor; F diagonal y conmutando con G; H1, H2 y c genérico; W = dW = 0. Entonces hay g en G con todos los monomios de W apagados en g·p. No se usa D = 0.*
Prueba (un factor; con varios se repite factor a factor). Pasos 1 y 2: r con χ(r) ≠ 1 fija π(p). Birkes: hay μ con q = lim μ(τ)p en la órbita cerrada; μ está en el estabilizador G_q. rq está en la misma órbita cerrada: h₀rq = q para algún h₀. Basta encontrar h semisimple con h·r·q = q que conmute con μ: entonces μ y h están en un toro máximo, que se conjuga a T; en ese marco g·p solo tiene pesos ≥ 0 bajo μ, un monomio de peso cero encendido solo usa componentes de peso 0, que son las de q', y q' está fijo por el diagonal (h, r): el monomio tendría autovalor 1 y χ(r) a la vez.
Casos según los dobletes encendidos en q. Tres o más direcciones distintas: la parte SL(2) de G_q y de h₀ es ±1 y todo conmuta. Dos direcciones u, d: G_q y h₀ son diagonales en la base (u, d), un toro. Una sola dirección: G_q contendría un subgrupo unipotente normal y no sería reductivo, contra Matsushima; no ocurre. Ninguno encendido: SL(2) entero está en G_q y se quita de h₀. ∎

**Dónde falla fuera de esos casos.** Con ξ, p no está en una órbita cerrada: p = q + n, con q el punto límite y n lo que compensa ξ. La simetría s fija q, no p. Versión K: el giro que alinea q con s no es unitario si n ha deformado los términos D (juguete 1). Versión G: si el grupo que deja fijo q es un toro mezclado entre dos factores y el giro que compensa r lo invierte (un elemento de Weyl), no hay toro común (juguete 2). El hueco 2 de `local-hidden-invariants` («el límite conserva un U(1) mezclado») es real y es justo este.

# 3. Los juguetes exactos

Los tres con `sympy`, números racionales o radicales exactos. Los invariantes de los dos primeros se calculan por álgebra lineal sobre monomios (peso cero y anulados por los operadores de subida), sin suponer su forma.

**Juguete 1** (`rotation_conjecture_toy.py`, salida en `data/rotation_conjecture_toy.txt`). SU(2) × U(1)_A con ξ < 0. Dobletes a1, a2, b1, b2 neutros y c de carga +1. Z₈: a → z·a, b → z⁻¹·b, W → −W.
- Invariantes de tipo W: 2 de grado 4, 8 de grado 6 y 20 de grado 8 (30 en total hasta grado 8). Ninguno contiene c. Todos están en el cuadrado del ideal (A, B), con A = [a1 a2] y B = [b1 b2] (comprobado con base de Gröbner hasta grado 8). Por eso W = dW = 0 donde A = B = 0, **a todo orden y con cualquier coeficiente**.
- Punto: a1, a2 paralelos a u = (1, 0); b1, b2 paralelos a d = (3/4, 1); c lo fija D = 0. D de SU(2) exactamente cero, ξ = −√2898457/576. 15 de 54 monomios encendidos con W hasta grado 6; 42 de 242 hasta grado 8.
- Ningún giro unitario: W contiene (a1₁a2₂)² y (b1₁b2₂)² con coeficiente no nulo. Apagarlos exige que u y d sean ejes del marco. Un marco unitario lo consigue solo si u y d son ortogonales; u†d = 3/4.
- Giro complejo h (h·u = e₁, h·d = e₂): 0 monomios encendidos. La versión G se cumple, como dice el teorema C.
- Sin c no hay contraejemplo: D = 0 obliga a u ⊥ d (teorema A). Con c neutro tampoco: c entraría en W (argumento, no calculado).
- Genericidad (criterio d): vale para todo coeficiente con los de A² y B² no nulos; dos sorteos (grado 8 con semilla 1, grado 6 con semilla 2).

**Juguete 2** (`rotation_conjecture_toy2.py`, `data/rotation_conjecture_toy2.txt`). SU(2)₁ × SU(2)₂ × U(1)_A. Bidobletes P, Q neutros; x en (2,1) carga +1; y en (2,1) carga −1; z en (1,2) carga +2. Z₂: Q → −Q, x → −x, W → −W.
- Invariantes de tipo W hasta grado 4: seis (M = ε ε P Q, [x y], y sus productos por det P y det Q). Sin los dos bilineales, 16 hasta grado 6.
- Punto racional: P antidiagonal (1, 3), Q antidiagonal (1, −3), x₁ = 12/5, y₁ = 16/5, z₂ = 4, ξ = −688/25. Los tres términos D son cero exactos. Todos los invariantes de tipo W se anulan.
- dW = 0 son 2 condiciones lineales sobre los coeficientes. El resto se sortea (semillas 1 y 2). Al revés: para coeficientes genéricos, esas dos condiciones fijan det P y det Q, y el punto existe (dos ecuaciones, dos incógnitas; a grado 4 son lineales).
- **Ningún giro, unitario o complejo:** el ideal «todos los monomios de grado más bajo apagados en g·p, det g₁ = det g₂ = 1» tiene base de Gröbner {1}. Con bilineales (6 monomios) y sin ellos (24 monomios de grado 4, W hasta grado 6).
- Por qué: apagar M exige P antidiagonal y Q diagonal (o al revés), y entonces la dirección común de x e y no puede ser un eje; quedan x₁y₂ y x₂y₁ encendidos y compensándose.
- **Alcance.** Todos los invariantes de tipo W de cualquier grado se anulan en el punto (los que no se anulan son funciones de det P y det Q, de peso trivial), así que H2 no es el problema. Pero dW = 0 pide que dos funciones de (det P, det Q) se anulen, y esas funciones cambian con el grado de corte. Es un contraejemplo para W cortado a cualquier grado fijo, sentido (a), y no para el sentido (b). No he encontrado una regla discreta que haga dW = 0 automático aquí: el invariante x·(PεQᵀ)·y tiene el mismo peso que M·[x y] y lo impide.

**Juguete 3** (`rotation_conjecture_toy3.py`, `data/rotation_conjecture_toy3.txt`). SU(3) × U(1)_A, tripletes a1..a3, antitripletes b1..b3, triplete c de carga +1, Z₁₂. La lista de invariantes se toma de la teoría clásica (determinantes y contracciones), no se recalcula: W está en el cuadrado de (B, B̃). Punto racional con los a en un plano de normal ν y los b anulando un vector n, ⟨ν, n⟩ = 4/5. D exacto. Sin marco unitario (ν y n tendrían que ser paralelos u ortogonales); con marco complejo. Mínimo numérico sobre marcos unitarios, solo como control: 0,22.

# 3b. Exploración al azar, para intentar romper los teoremas A y C

`rotation_conjecture_scan.py` (`data/rotation_conjecture_scan.json`). Modelos sorteados con un SU(2), un U(1)_A y una regla Z_m (m = 2, 3, 4, 6, 8): 3 o 4 dobletes, 1 o 2 singletes y, sin ξ, a veces un triplete. Todos los invariantes de tipo W de grado 2 a 5, coeficientes al azar, vacíos por mínimos cuadrados (doble precisión, residuo < 10⁻¹¹), y prueba de marco exacta por direcciones de los dobletes. *Numerical; búsqueda, no prueba.*

| Modo | Modelos | Vacíos | Sin nada que compensar | Con compensación y dentro de las hipótesis | de ellos, con marco | Fuera de H2 |
|---|---|---|---|---|---|---|
| con ξ (teorema C) | 30 | 84 | 54 | 21 | **21, todos con marco unitario** | 9 (los 9 con marco unitario) |
| sin ξ (teorema A) | 30 | 107 | 96 | 4 | **4, todos con marco unitario** | 7 (ninguno con marco encontrado) |

- Ningún contraejemplo a A ni a C. La muestra es pequeña (21 y 4 casos).
- «Fuera de H2» = algún invariante de tipo W de grado 6 o 7 no se anula en el vacío de W cortado a grado 5. Ahí la regla falla de verdad a grado fijo: 7 vacíos sin marco en el modo sin ξ. Una primera pasada con W de grado 3 y 4 dio otros 7 sin marco, todos fuera de H2. **H2 hace falta.**
- Un aviso de método: sin pulir, tres vacíos parecían no tener marco. Era un singlete con vev 10⁻⁴ que debía ser cero exacto (raíz múltiple). Con el vev puesto a cero y resuelto otra vez, desaparecen.
- El mecanismo del juguete 1 no apareció al azar: necesita un campo cargado que no entre en W.

# 4. Casos reales

`rotation_conjecture_points.py`: mínimos cuadrados sobre los 3595 monomios en el grupo compacto SU(3) × SU(2) × SU(2) (14 generadores, leídos de los operadores de raíz del certificado), y después Newton para hacer cero exacto las componentes pequeñas, primero con giros unitarios y luego complejos. Una componente cuenta como apagada por debajo de 10⁻¹³ del mayor vev.

| Punto (certificados de `b565-degree9`) | Monomios encendidos, guardado | Marco encontrado | Campos encendidos | Monomios encendidos |
|---|---|---|---|---|
| clase 18, semilla 1, grado 8 | 1524 | unitario, primer arranque | 58 | 0 de 3595 |
| clase 18, semilla 2, grado 8 | 22 | unitario, quinto arranque (dos anteriores dieron solo marco complejo) | 49 | 0 de 3595 |

- *Numerical*, doble precisión; los marcos están en `data/rotation_conjecture_b565_seed{1,2}.json`. No refinado a 10⁻⁵⁰: el criterio pedía soporte exacto tras el corte, y se cumple.
- B565D9970A05 tiene un bidoblete y dos sextetes (3,2): está fuera de los teoremas B y C. Que la regla se cumpla en estos dos puntos es un hecho de esos puntos, no una garantía para la clase.
- **E62FC0CF2572, 15 puntos: no repetido.** `data/e62f_check.json` guarda masas y rangos, no los vevs. R7462 se queda con la comprobación de su autora. Su observación de que un doblete toma la dirección conjugada es la que predice el teorema C con u ⊥ d.

# 5. La poda por D en un marco complejo

En un marco complejo el punto g·p no cumple D = 0, así que no se puede pedir D = 0 sobre su soporte. Lo que sí vale (*prueba escrita*, con King): p cumple D = 0 con ξ, luego hay un polinomio semiinvariante f, de peso un múltiplo del carácter de ξ, con f(p) ≠ 0. f(g·p) ≠ 0 también, y f es suma de monomios de ese peso bajo el toro. Alguno está encendido en g·p. Por tanto **el vector de ξ está en el cono cerrado generado por las cargas de Cartan (incluida T₃ del SU(2) oculto) de los campos encendidos en g·p**.
- Vale: «existe una combinación no negativa de las cargas de los campos no apagados que da −ξ».
- No vale en un marco complejo: pedir solución con todos los campos del soporte estrictamente encendidos, o los términos D no diagonales (los de las raíces). En el juguete 1 el soporte del marco complejo {a₁, b₂, c₁, c₂} no puede cumplir el D no diagonal, y el vacío existe.
- `e62f_set_tree.py` @ 17997f18, líneas 145 a 148 (leído, no ejecutado): `nnls` sobre las cargas de los campos aún no apagados. Es la condición que vale. Las pruebas de las hojas (`p.cost`) no las he auditado.

# 6. Qué se mantiene

| Resultado | Veredicto | Motivo |
|---|---|---|
| R7460, como está escrita | **cae como regla general**; sustituir por los teoremas A, B y C | juguetes 1 y 2 |
| R7461, R7465 (árboles de 58 y 50 campos) | se mantienen como recuento | no usan la regla |
| R7466 (ningún vacío a todo orden en E62FC0CF2572) | **se mantiene con hipótesis**: «a todo orden» en el sentido (b); el grupo que actúa en la clase es toro × SU(2) con singletes y dobletes; reglas = simetría diagonal que conmuta (H1); coeficientes genéricos por invariante; poda D de cono también en las hojas | teorema C y sección 5 |
| Hueco 1 de R7460 | sigue abierto, ahora como hipótesis explícita (F diagonal y conmutando con G) | sin contraejemplo ni prueba |
| Hueco 2 de R7460 | **resuelto para E62FC0CF2572** si se usa giro complejo; real para el giro unitario | teorema C, juguete 1 |
| R7462, R7463 (15 puntos; dos pares d sin masa en ese marco) | se mantienen (son medidas) | no repetidas aquí |
| R7464 (contenido 27, conjunto de 33 vevs) | se mantiene para el conjunto. Para sus clases enteras, solo si su grupo oculto está en el caso del teorema C; no lo he mirado | — |
| R7467 | superado: los puntos se reproducen (`b565-degree9`) y los dos pasan la prueba de marco | sección 4 |
| R7510-R7516, R7560-R7569 (vacíos de la clase 18 de B565D9970A05) | no dependen de la regla | — |
| Cualquier «no hay vacío» por monomios apagados en un modelo con campos cargados bajo dos factores no abelianos ocultos | **sin apoyo** para los vacíos que se compensan: refutado a grado de corte fijo, sin prueba a todos los cortes | juguete 2 |

No conozco otros veredictos nuestros que citen la regla; quien integre debe pasar esta tabla por `results.py impact R7460`.

# 7. Qué se calcula y qué se supone

- **Calculado, exacto:** los tres juguetes (invariantes, puntos, términos D, W y dW, marcos).
- **Calculado, numérico:** los marcos de los dos puntos de B565D9970A05; la exploración al azar de la sección 3b.
- **Demostrado en papel, no formalizado ni revisado:** lema del paso 2, teoremas A, B y C, condición de cono. Se apoyan en teoremas clásicos que no he abierto.
- **Supuesto:** H1; F abeliano, diagonal y conmutando con G; dirección racional de ξ; que la descripción del grupo oculto de E62FC0CF2572 en su informe es exacta.
- **Lean:** no hay enunciado. La prueba descansa en Kempf-Ness, Luna y Bertini, que no están disponibles para citarlos allí, y no puedo compilar un archivo sin una construcción completa, que está prohibida. No dejo un `sorry`.

# 8. Límites

- El contraejemplo de la versión G (juguete 2) vale a grado de corte fijo. **Con «todos los cortes a la vez» la versión G para grupos con bidobletes queda abierta**: ni prueba ni contraejemplo. Para la serie sumada falta un Bertini analítico.
- H2 no está comprobada en ningún modelo real: no he calculado N₀.
- Nada sobre dW = 0 con W ≠ 0, ni sobre coeficientes no genéricos. Los coeficientes de cuerdas son números concretos: «genérico» es una hipótesis sobre ellos.
- El teorema C no cubre tripletes de SU(2), SU(3), ni campos cargados bajo dos factores. No sé si la versión G vale para SU(3) con tripletes y antitripletes solos: en el juguete 3 sí.
- Los juguetes son contraejemplos al enunciado matemático. No dicen que algún modelo de cuerdas nuestro tenga un vacío así.
- En el juguete 1 existe además un vacío vecino con monomios apagados (c alineado). No he probado que ocurra siempre; si ocurriera, un árbol perdería puntos pero no familias.
- Un proceso, menos de 1 GB; los juguetes en segundos, la exploración en unos diez minutos. Nada borrado: no hay archivos intermedios mayores de 15 MB.

# 9. Títulos propuestos para el registro

- R7580 (symbolic): *The rotation rule R7460 fails for unitary rotations when a Fayet-Iliopoulos term is present: exact SU(2) x U(1) example with W = dW = 0 and D = 0 where no unitary frame switches off every monomial, for all coefficients.*
- R7581 (symbolic): *For W cut at a fixed degree the rotation rule fails even for complex rotations with two non-abelian factors and bidoublets: exact SU(2) x SU(2) x U(1) vacuum where a Groebner basis shows that no frame switches off every monomial; open when every cut is imposed at once.*
- R7582 (heuristic, written proof): *Without a Fayet-Iliopoulos term, for generic invariant coefficients and diagonal commuting selection rules, every point with D = 0 and W = dW = 0 has a unitary frame with every monomial of W off.*
- R7583 (heuristic, written proof): *With a Fayet-Iliopoulos term the unitary frame still exists when the orbit under the complex group is closed or when all gauge invariants vanish.*
- R7584 (heuristic, written proof): *For a torus times SU(2) factors with singlets and single-factor doublets, every point with W = dW = 0 has a complex frame with every monomial of W off, with or without a Fayet-Iliopoulos term.*
- R7585 (heuristic, written proof): *In a complex frame the only valid D test is that the Fayet-Iliopoulos vector lies in the closed cone of the Cartan charges of the fields that are on.*
- R7586 (numerical): *Both certified class-18 points of B565D9970A05 have a unitary hidden frame with none of the 3595 monomials of W on.*
- R7587 (symbolic): *Exact SU(3) x U(1) example with triplets: no unitary frame, a complex frame exists.*
- R7588, R7589: sin usar.

# 10. Siguiente paso exacto

1. Comprobar en E62FC0CF2572 las hipótesis del teorema C: listar, para cada una de las tres clases, las representaciones de los campos bajo el grupo que conserva la clase (¿solo singletes y dobletes del SU(2)?) y si alguna regla de selección no es diagonal.
2. Auditar las pruebas D de las hojas de `e62f_set_tree.py` (`p.cost`) contra la sección 5.
3. Para modelos con bidobletes: sustituir «monomios apagados» por el criterio que sí vale siempre (paso 2): buscar puntos cuyo cociente por invariantes queda fijo bajo una regla r con χ(r) ≠ 1, es decir, trabajar con invariantes ocultos y no con monomios.
4. Guardar los vevs de los 15 puntos de `e62f-check` con nombres de campo para poder repetir R7462 con `rotation_conjecture_points.py`.

# Archivos

`scripts/rotation_conjecture_toy.py`, `rotation_conjecture_toy2.py`, `rotation_conjecture_toy3.py`, `rotation_conjecture_points.py`, `rotation_conjecture_scan.py`; `data/rotation_conjecture_toy.txt`, `rotation_conjecture_toy2.txt`, `rotation_conjecture_toy3.txt`, `rotation_conjecture_b565_seed1.json`, `rotation_conjecture_b565_seed2.json`, `rotation_conjecture_scan.json`.

# Criterios, escritos y subidos antes de calcular

**Enunciado que se juzga.** V es el espacio de los campos, G el grupo gauge complejo (todos los U(1) y los factores no abelianos ocultos), K su forma compacta, T un toro máximo cuya base de pesos es la base de campos en la que se escriben los monomios. F es el grupo discreto de las reglas de selección, χ el carácter con que transforma W. «Invariantes de tipo W» = polinomios G-invariantes de peso χ bajo F. «Coeficientes genéricos» = W = Σ c_k I_k con c fuera de un cerrado propio del espacio de coeficientes de los invariantes (no de los monomios). «A todo orden» = para cada grado de corte N, el truncado W_N cumple W_N = 0 y dW_N = 0 en el punto. D = 0 incluye el término de Fayet-Iliopoulos ξ del U(1) anómalo.
Se juzgan por separado dos versiones:
- **Versión K (la que usan los árboles con poda por D):** existe k en K tal que en k·p todos los monomios de W están apagados. k·p sigue cumpliendo D = 0.
- **Versión G:** existe g en G (complejo) tal que en g·p todos los monomios están apagados. g·p ya no cumple D = 0.

**Veredictos posibles, para cada versión.**
- «Demostrada con hipótesis H»: prueba escrita completa en el informe, con cada paso etiquetado como propio o como teorema clásico citado (Bertini, Kempf-Ness, Hilbert-Mumford, Luna), y las hipótesis dichas. Los teoremas clásicos que no haya abierto se nombran como «clásico, no abierto».
- «Refutada»: un modelo de juguete exacto (aritmética racional o algebraica con sympy) con (a) W combinación de TODOS los invariantes de tipo W hasta el grado de corte, (b) el punto con W = dW = 0 y D = 0 exactos, (c) prueba de que ningún k (o g) apaga todos los monomios, y (d) prueba de que no es un accidente de los coeficientes: el fallo se da en un abierto del espacio de coeficientes (argumento, y además una comprobación con coeficientes racionales sorteados con semilla fija). Sin (d) el veredicto es «abierta».
- «Abierta»: lo demás.

**Juguetes, en este orden.** SU(2) con dobletes (sin ξ); SU(2) × U(1) con ξ; SU(3) con tripletes. Para cada uno: invariantes por la teoría clásica de corchetes, W genérica, puntos críticos con sympy (bases de Gröbner si es pequeño), y la prueba de marco.
**Prueba de marco en un punto numérico** (casos reales): mínimo de Σ|monomio|²/Σ|monomio|²(inicial) sobre K (versión K) y sobre G (versión G), con código propio. «Se cumple» si baja de 1e-20 con mpmath a 50 cifras o si el soporte final deja exactamente cero monomios encendidos tras poner a cero campos menores que 1e-12 del mayor y volver a comprobar F y D ahí no hace falta; «no concluyente» si no. Un mínimo numérico que no baja NO es una refutación: una refutación en un caso real necesita un invariante que lo impida, exacto o a 1e-50.
**Casos reales.** Los dos puntos certificados de la clase 18 de B565D9970A05 (`b565-degree9`, archivos con nombres de campo). Los 15 puntos de E62FC0CF2572 solo si sus datos están en la rama con nombres de campo; si no, se dice.
**Consecuencias.** Para cada uno de R7461 a R7467 y para los veredictos propios que citen la regla: «se mantiene», «se mantiene con la hipótesis H», o «pierde su apoyo», mirando qué prueba de D usa su árbol (leyendo, sin ejecutar ni reutilizar).
**Límite.** Cuatro horas. Un proceso, nice 10, menos de 2,5 GB.

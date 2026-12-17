# Frente B-12 · El ℤ₃ de las familias en Leech es la traslación de los 3 puntos fijos del plano ⅓, y lo que hace con los Yukawas

Registros R1310–R1316 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b12.py`](../src/strings4d/front_b12.py); pruebas:
[`tests/test_front_b12.py`](../tests/test_front_b12.py) (todas rápidas, unos 25 s con una CPU). Sin
Lean. Continúa [front-b-11.md](front-b-11.md) (R1300–R1306), [front-b-10.md](front-b-10.md) y
[front-b-7.md](front-b-7.md). No toca la red N(A₅⁴D₄) (la lleva otro agente).

## La idea en seis frases

1. **En el modelo de Leech (6A | Z6-II), el ℤ₃ de las familias es una traslación muy simple:**
   mover el toro derecho A₂ (el plano ⅓) por un vector w que lleva un punto fijo de la rotación ⅓ al
   siguiente. No toca nada del lado izquierdo. *(Comprobado con código.)*
2. **No hace falta resolver las fases de levantamiento (R1136).** Una traslación es diagonal en la base
   de momentos, así que conmuta con cualquier levantamiento de θ: las fases se cancelan. Y en los
   sectores ⅙ y ⅓ el propio θ actúa trivialmente sobre el grupo de estados fundamentales, así que la
   proyección guarda los tripletes enteros. *(Código + un argumento estándar.)*
3. **Criterio exacto:** la traslación T_δ no deja ningún estado quieto en el sector θᵏ si y solo si
   e^{2πi δ·q} ≠ 1 para algún vector q de la red que θᵏ mueve. Con este criterio, T_w es libre en los
   sectores k = 1, 2, 4, 5 y no en k = 0, 3, justo cuando los 3 puntos fijos del plano ⅓ sobreviven al
   pegado. Eso es exactamente lo que front-b-7 encontró como condición de quiralidad. *(Código.)*
4. **Yukawas con todas las reglas:** imponiendo la carga izquierda, la regla de giros y la regla de
   momento H de la derecha, las familias de Leech **sí** tienen Yukawas renormalizables: 24 pares de
   cargas a través de 6 cargas de Higgs del sector ⅓. *(Recuento con código.)*
5. **La estructura de familias es la de Δ(27):** en cada canal hay exactamente **tres** acoplamientos
   independientes. Si el Higgs se condensa en un solo punto fijo, cada familia recibe una masa igual a
   uno de los tres acoplamientos. Si se condensa igual en los tres, la matriz es circulante y solo tiene
   rango 1 si los tres acoplamientos son iguales (la textura «democrática»). *(Álgebra con código;
   lectura física.)*
6. **Un solo objeto:** el grupo de los 3 puntos fijos del plano ⅓ (A₂*/A₂ ≅ ℤ₃, con norma ⅓). El mismo
   plano da D = 4 (R1234), la quiralidad (R1263) y ahora el ℤ₃ de las familias (R1312). La traslación
   de ese ℤ₃ tiene «espín» −⅓. *(Las piezas, con código; la lectura unificada, argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1310 | T_w = traslación (0; w), w ∈ A₂*∖A₂: simetría de orden 3 que conmuta con θ para todo levantamiento y todo desplazamiento; sin anomalía | código (red) + argumento físico (anomalía) |
| R1311 | Conmutador de Heisenberg en cada sector; reproduce D_k² = 9, 9, 4; criterio de libertad; las fases de levantamiento no hacen falta | código + fórmula estándar |
| R1312 | La conjetura de R1302 en Leech: el ℤ₃ de familias es la permutación de los 3 puntos fijos del plano ⅓; libre ⇔ sobrevive el ℤ₃ de A₂ | código (las dos clases de Leech) + argumento físico (el cuadro geométrico) |
| R1313 | Canales de Yukawa con reglas izquierda + giros + momento H: 48 pares ordenados en (⅙, ⅙, ⅔); (2,2,2) prohibido | recuento con código |
| R1314 | Tres acoplamientos por canal (Δ(27)); texturas con Higgs localizado o simétrico | álgebra con código; el recuento de invariantes, argumento físico |
| R1315 | ¿Textura realista? Rango 1 en dos regímenes; qué falta | argumento físico |
| R1316 | El objeto único: el ℤ₃ de puntos fijos del plano ⅓ | argumento físico sobre piezas comprobadas |

## 1. Lo básico

* **El modelo.** Cuerda heterótica con una red par autodual Γ de signatura (22, 6): Γ pega la red de
  Leech sin el plano de espacio-tiempo (lado izquierdo, 22 direcciones) con (A₂ ⊕ D₄)(−1) (lado
  derecho, 6 direcciones). El orbifold es θ = 6A a la izquierda y Z6-II a la derecha. Z6-II gira tres
  planos derechos: el plano ⅓ es A₂, y los planos ⅙ y ½ viven en D₄ (notes/z6ii-chirality.md).
  En la clase quiral (det 1728) se añade un desplazamiento h de orden 3 en las direcciones izquierdas
  fijas, y sale 3 × 27 multipletes quirales en el sector ⅙.
* **Puntos fijos del plano ⅓.** El plano ⅓ es el toro ℝ²/A₂ con una rotación R de 120°. Sus puntos
  fijos son los x con x − Rx ∈ A₂: son exactamente las 3 clases de A₂*/A₂ (A₂* es la red dual, los
  vectores con producto entero con A₂). En coordenadas de las raíces simples, son 0, w y 2w con
  w = (⅔, ⅓). La norma de w es w² = ⅔, así que w²/2 = ⅓.
* **Traslaciones.** Una traslación T_δ multiplica un estado de momento p por e^{2πi δ·p}. Conmuta con
  θ si θδ − δ ∈ Γ: entonces e^{2πi δ·θp} = e^{2πi δ·p} para todo p ∈ Γ.
* **Sectores torcidos.** En el sector θᵏ los estados fundamentales vienen repetidos D_k veces (D₁ = 3,
  D₂ = 3, D₃ = 2 en la clase quiral). Forman el módulo irreducible de un grupo de Heisenberg finito
  construido sobre A_k = Γ_k / (1 − θᵏ)Γ, donde Γ_k son los vectores de Γ que θᵏ mueve (perpendiculares
  a los fijos) (front-b-7). Como en mecánica cuántica con un retículo finito, hay operadores de
  «posición» y de «momento» que no conmutan.

## 2. R1310: la traslación de los puntos fijos es una simetría

Sea δ_w = (0; w): cero en las 24 coordenadas izquierdas y w en el plano A₂. Entonces
(1 − θ)δ_w = (0; w − Rw), y w − Rw ∈ A₂ ⊂ Γ. **T_w conmuta con θ.** Además 3w ∈ A₂, así que T_w tiene
orden 3, y w ∉ Γ, así que no es trivial. *(Código, `test_r1310_…`, en las dos clases de Leech.)*

**Conmuta con cualquier levantamiento.** Un levantamiento de θ actúa sobre un estado de momento p
como η(p)·(estado de momento θp), con una fase η(p) que es justamente lo que R1136 dejó sin resolver.
Con T_δ delante o detrás:

    θ̂ T_δ |p⟩ = e^{2πi δ·p} η(p) |θp⟩,      T_δ θ̂ |p⟩ = η(p) e^{2πi δ·θp} |θp⟩.

Las dos coinciden si e^{2πi δ·(θp − p)} = 1, que es la condición anterior. **η(p) no interviene.**
Lo mismo vale para el desplazamiento h, que es otra traslación (las traslaciones conmutan entre sí).

**Sin anomalía** *(argumento físico)*. El grupo ⟨θ, T_w⟩ = ℤ₆ × ℤ₃ tiene tres posibles obstrucciones
(clasificación de los cociclos de tipo I y II de de Wild Propitius, hep-th/9511195):

* **T_w solo.** Su sector torcido tiene espín δ²/2 = −w²/2 = −⅓ (con el signo de Γ, la derecha cuenta
  negativa). 3 · (−⅓) = −1 es entero: sin anomalía. *(Código.)*
* **θ solo.** El modelo ya pasa invariancia modular (front-a-3).
* **La mezcla.** Para 3 ∤ k, θᵏ T_{jw} es conjugado de θᵏ por una traslación real T_μ: basta resolver
  (R^{−k} − 1)μ = jw en el plano A₂, y 1 − R^k es invertible allí. La misma cuenta de arriba da
  T_μ θ̂ T_μ⁻¹ = θ̂ T_{θ⁻¹μ−μ}, otra vez sin η. Así que el orbifold por ⟨θ² T_w⟩ es el mismo que por
  ⟨θ²⟩, y la parte mixta ℤ₃ × ℤ₃ es cero. Entre el ℤ₂ = ⟨θ³⟩ y el ℤ₃ no hay término mixto posible.

## 3. R1311: el conmutador de Heisenberg y el criterio de libertad

En el sector θᵏ (llamamos θᵏ = σ, de orden n), el vector q ∈ Γ_k actúa sobre los estados
fundamentales como un operador e_q, con la regla de conmutación de Lepowsky
e_q e_{q′} = C(q, q′) e_{q′} e_q, C(q, q′) = ∏ⱼ (−e^{2πij/n})^{⟨σʲq, q′⟩}. Para q, q′ ∈ Γ_k, usando
Σⱼ (j/n) σʲ = −(1 − σ)⁻¹ en las direcciones que σ mueve:

    C(q, q′) = exp(2πi c_k(q, q′)),     c_k(q, q′) = −⟨(1 − θᵏ)⁻¹ q, q′⟩  (mód 1).

**Comprobación** *(código, `test_r1311_heisenberg_commutator_…`)*. c_k es antisimétrica módulo 1 y el
cociente de Γ_k por su radical tiene orden

| clase | k = 1 | k = 2 | k = 3 |
|---|---|---|---|
| quiral (1728) | 9 = 3² | 9 = 3² | 4 = 2² |
| no quiral (15552) | 1 | 1 | 4 |

Son exactamente D_k² de Narain–Sarmadi–Vafa. El valor 4 en k = 3 confirma la normalización: con el
cociente C(q, q′)/C(q′, q) en vez de C saldría 1.

**Cómo actúa una traslación.** T_δ debe conjugar e_p en e^{2πi δ·p} e_p. Eso lo hace e_q con
q = −(1 − θᵏ)δ. Una traslación actúa en el sector torcido como un elemento del grupo de Heisenberg, y en
un módulo irreducible un elemento no central tiene traza 0. El elemento es no central si conmuta mal con
algún e_{q′}: c_k(q, q′) = ⟨δ, q′⟩. Por tanto:

> **Criterio.** T_δ tiene traza cero en todo el sector θᵏ (no fija ningún estado, a ninguna masa) si y
> solo si ⟨δ, q′⟩ ∉ ℤ para algún q′ ∈ Γ_k.

Es la versión en el «marco del giro» del criterio H¹ de R1300 (marco del desplazamiento). Allí θ era una
traslación y τ una rotación; aquí θ es una rotación y τ una traslación. Los papeles se intercambian.

**Las fases de levantamiento no hacen falta** *(código + argumento)*. En los sectores ⅙ y ⅓:

* θ actúa trivialmente sobre A_k (θq − q ∈ (1 − θᵏ)Γ para todo q ∈ Γ_k);
* las traslaciones que conmutan con θ generan todo A_k (índice 1).

Todas esas traslaciones son simetrías (R1310), así que conmutan con la acción de θ en el sector. Un
operador que conmuta con todo el grupo de Heisenberg es un escalar. **θ actúa como un número en cada
espacio de estados fundamentales, y la proyección guarda o quita tripletes enteros.** La fase concreta
(que sí depende del levantamiento) solo decide qué momentos sobreviven, no rompe los tripletes. En el
sector ½ (k = 3) ninguna de las dos cosas se cumple (θ actúa sobre (ℤ/2)², y las traslaciones dan
índice 4). Allí no hay ℤ₃ de familias, como ya decía R1300 (3 | k).

## 4. R1312: la conjetura de R1302, demostrada en Leech

Aplicamos el criterio a δ_w = (0; w). ⟨δ_w, q′⟩ = −w · (componente A₂ de q′). Como w está en A₂*, el
número es entero si esa componente está en A₂, y no lo es (vale ±⅓) si está en A₂*∖A₂. Así que:

> **T_w es libre en el sector k ⇔ la proyección de Γ_k sobre A₂ llega a A₂*∖A₂ ⇔ los 3 puntos fijos del
> plano ⅓ sobreviven al pegado** (la «imagen en A₂» de front-b-7).

*(Código, `test_r1312_…`.)*

* **Clase quiral:** libre en k = 1 y 2 (y por conjugación en 4 y 5), no en k = 3. T_w permuta
  cíclicamente los D₁ = 3 estados fundamentales del sector ⅙ y los D₂ = 3 del sector ⅓. Como no toca
  el lado izquierdo, conmuta con las cargas U(1)⁶. **Lleva cada copia del 27 a la siguiente, con las
  mismas cargas: es el ℤ₃ de las familias.**
* **Clase no quiral:** la imagen en A₂ es trivial (D₁ = 1) y T_w no es libre en ningún sector.
* **Cuadro geométrico (K3 × T²).** En el toro simétrico A₂ (el toro E de la K3 × T²), la traslación por
  w lleva el punto fijo j·w al (j + 1)·w de R y de R², un 3-ciclo sin puntos fijos. R³ = 1 deja quieto
  todo el plano. *(Código, `test_r1312_geometric_…`; es el ℤ₃ de Kobayashi y otros, hep-ph/0611020
  §3.2.)*

**Respuesta a la pregunta 1.** En Leech y en la geometría, **sí: el ℤ₃ de las familias es la permutación
de los 3 puntos fijos del plano ⅓**, y su libertad sale de la misma condición que la quiralidad (R1263,
ocho de ocho clases). Las fases de R1136 no hacen falta. Lo que **no** he comprobado: que el τ de tipo
gauge de N(A₅⁴D₄) se convierta en este T_w en el marco del giro de esa red (es la otra mitad de R1302, y
esa red la lleva otro agente). El criterio de R1311 se le puede aplicar tal cual: basta comprobar si la
imagen en A₂ de Γ₁ es ℤ₃ en el marco del giro de A₅⁴D₄.

## 5. R1313: los canales de Yukawa con todas las reglas

Un Yukawa ψψφ necesita (i) la suma de los k múltiplo de 6, (ii) carga U(1)⁶ conservada y (iii)
conservación del momento H de la derecha. Para (iii), los dos fermiones van en la imagen −½ (pesos de
Ramond q = r + kv), con la misma helicidad de cono de luz, y el bosón en la imagen −1 (peso NS). Las
tres componentes internas deben sumar cero. *(Código, `h_momentum_channels`.)*

**Regla derecha.** Permite los tipos de superpotencial (⅙, ⅙, ⅔) y (⅙, ⅓, ½), y prohíbe (⅓, ⅓, ⅓). Por
ejemplo, en (⅙, ⅙, ⅔): 2 · (−⅓, −⅙, 0) + (⅔, ⅓, 0) = 0, donde (⅔, ⅓, 0) es el peso del bosón del
multiplete quiral del sector ⅔.

**Regla izquierda.** En la clase quiral, las 27 cargas de las familias tienen producto ⅓ − d/6, con d
la distancia de Hamming en el patrón (3, 3, 3). Para el par ψ₁(p₁) ψ₁(p₂) hace falta un estado del
sector ⅔ con carga −(p₁ + p₂). Resultados:

* el sector ⅓ tiene 12 momentos sin masa (norma ⅔), **ninguno fijo por θ**: forman 6 órbitas de longitud
  2 y son vectoriales (salen las dos quiralidades). Así que el Higgs holomorfo existe;
* hay **48 pares ordenados (24 sin orden)** de cargas de familia con canal, todos con p₁·p₂ = −⅙ (d = 3:
  distintos en los tres planos), a través de **6 cargas de Higgs, con 4 pares cada una**;
* 24 de las 27 cargas de familia participan; 3 no tienen Yukawa renormalizable;
* (⅙, ⅓, ½): 42 canales, todos con compañeros vectoriales (36 órbitas del sector ½ y 6 con el estado
  neutro p = 0 del sector ½).

*(Recuentos con código, `test_r1313_…`.)* Esto corrige una impresión rápida: como el sector ⅓ no tiene
momentos fijos por θ (z6ii-chirality R4), parecía que no podía haber Higgs. Pero la carga U(1)⁶ solo ve
la proyección del momento sobre las direcciones fijas, y las órbitas de longitud 2 tienen proyección de
norma ⅓.

## 6. R1314: tres acoplamientos por canal (Δ(27))

Cada familia es un triplete del grupo de Heisenberg H(3) de orden 27 (con carácter central 1 en el
sector ⅙). El Higgs del sector ⅔ es otro triplete (carácter central 4 ≡ 1). El número de acoplamientos
invariantes en triplete ⊗ triplete ⊗ triplete, con caracteres centrales que suman 0 módulo 3, es **3**.
En triplete ⊗ antitriplete ⊗ singlete es 1. *(Código, `heisenberg_invariants`.)*

¿Por qué el grupo de verdad da lo mismo? Las traslaciones con imagen no central en A₁ tienen traza 0 en
el triplete de familia, y no cuentan. Las de imagen central son, módulo Γ, traslaciones por vectores
fijos por θ (porque |A₁| = 9 = |Γ₁/rad|). Esas actúan como la fase e^{2πi δ·(p₁+p₂+p₃)}, que vale 1 por
la conservación de carga. Así que el promedio da 27/9 = **3 acoplamientos exactos por canal de carga**
*(argumento físico con ingredientes comprobados con código)*.

Los tres invariantes son sumas sobre órbitas de T_w de las soluciones de una regla «tipo Z»:
f₁ + f₂ + f₃ ≡ s (mód 3), con f el índice de punto fijo. Llamamos y₀, y₁, y₂ a sus coeficientes. El
desfase s depende de la normalización de los operadores tipo Z (que tienen componentes izquierdas), y
**no lo he calculado**.

**Texturas** *(álgebra comprobada con código)*:

* **Higgs condensado en un punto fijo** (rompe T_w). M_{f₁f₂} = Y_{f₁f₂0} tiene exactamente una entrada
  por fila: M = permutación × diag(y₀, y₁, y₂). **Cada familia recibe la masa de uno de los tres
  acoplamientos.** La mezcla, a primer orden, es una permutación. Esto vale para cualquier s.
* **Higgs simétrico** (respeta T_w). M_{f₁f₂} = y_{f₂−f₁} es **circulante**. Sus masas son
  |y₀ + y₁ωʲ + y₂ω²ʲ| (j = 0, 1, 2, con ω = e^{2πi/3}). Tiene rango 1 solo si y₀ = y₁ = y₂: es la
  textura democrática (todas las entradas iguales), que da una familia pesada y dos sin masa.

**Comparación con R1305 (tipo gauge).** Allí había una sola órbita por trío: un «Higgs privado». Aquí hay
tres acoplamientos por canal. **Las dos formas del mismo ℤ₃ dan sabores distintos, y el modelo de Leech
es del tipo traslación.**

## 7. R1315: ¿sale una textura realista?

*(Argumento físico; separo lo contado de lo leído.)*

* **Contado:** hay Yukawas renormalizables entre familias (R1313), con tres acoplamientos por canal y la
  forma de R1314.
* **Leído:** una familia pesada y las otras ligeras (un término principal de rango 1, como el quark top)
  sale en dos regímenes:
  1. **Higgs en un punto fijo y un acoplamiento dominante.** Por ejemplo |y₀| ≫ |y₁|, |y₂|. En la
     geometría (toro E grande), el acoplamiento entre estados en el mismo punto fijo es de orden 1, y
     entre puntos distintos está suprimido por instantones de la hoja de mundo, ~e^{−área}. Esto es
     estándar en orbifolds simétricos (Hamidi y Vafa, Nucl. Phys. B 279 (1987) 465; Dixon, Friedan,
     Martinec y Shenker, Nucl. Phys. B 282 (1987) 13). Saldría m₁ ≈ |y₀|v y m₂, m₃ ~ e^{−área}·v. Dos
     avisos. Si una reflexión intercambia los órdenes cíclico y anticíclico, y₁ = y₂ y las dos familias
     ligeras salen degeneradas a primer orden. Y si el desfase s ≠ 0, no hay acoplamiento «los tres en
     el mismo punto», y la jerarquía no tiene por qué existir.
  2. **Higgs simétrico y acoplamientos casi iguales:** textura democrática, rango 1. Las masas ligeras
     miden la desviación de la igualdad.
* **En Leech** (asimétrico, sin módulo del toro E) los y_j son números fijos, que no he calculado. **No
  puedo decir aún si la textura es jerárquica.** Lo que sí está fijado: tres familias, tres
  acoplamientos, y las dos texturas posibles según dónde se condense el Higgs.

## 8. R1316: un solo objeto

**Enunciado** *(argumento físico sobre piezas comprobadas)*. El grupo de los puntos fijos del plano ⅓,
A₂*/A₂ ≅ ℤ₃ con forma cuadrática q(w) = w²/2 = ⅓, hace tres cosas a la vez en las cuerdas (6A | Z6-II):

| pieza | qué hace | estado |
|---|---|---|
| D = 4 | el ajuste de niveles permite exactamente un plano girado ⅓ (R1234) | código |
| quiralidad | el sector ⅙ es quiral ⇔ el ℤ₃ de A₂ sobrevive al pegado (R1263) | código, ocho de ocho clases; sin demostración general |
| familias | su traslación T_w es una simetría sin anomalía, libre exactamente cuando hay quiralidad (R1310–R1312) ⇒ la quiralidad neta del sector ⅙ es múltiplo de 3 y las familias se permutan | código (Leech) + argumento físico |
| sabor | el grupo de Heisenberg de esas traslaciones (Δ(27)) fija tres acoplamientos por canal (R1314) | álgebra con código; lectura, argumento físico |

**Idea por comprobar.** El defecto de T_w (su sector torcido) tiene espín −⅓, la misma fracción ⅓ de la
regla del mandato. Sería «⅓» como espín conforme interno de la cuerda que genera las familias, sin
partículas de espín ⅓ (indicación 2 del mandato). No he comprobado si esto es más que una coincidencia.

**Lo que no he mirado:** los datos de Mukai/M24 (la K3 con simetría 6A) como origen de este ℤ₃. En M24
el ℤ₃ no puede ser de tipo gauge (R1302); si hay una lectura de Mukai del tipo traslación, está abierta.

## 9. Callejones y avisos

* **Las traslaciones puramente derechas no bastan para Δ(27).** Conmutan entre sí (son la «posición»).
  Las de tipo Z tienen componentes izquierdas, y por eso el desfase s de la regla no sale gratis.
* **(⅓, ⅓, ⅓) está prohibido** por el momento H: el sector ⅓ no da masas por sí solo.
* **El sector ½ no tiene ℤ₃ de familias** (T_w no es libre allí). Sus 9 estados quirales no son
  familias, como ya sugería front-b-7.
* **Higgs fijo por θ en (⅙, ⅙, ⅔):** imposible (el sector ⅓ no tiene momentos fijos). El canal vive en
  órbitas vectoriales.

## 10. Siguiente paso concreto

1. **Calcular el desfase s y los y_j en Leech.** Hay que normalizar los operadores tipo Z con la regla de
   Lepowsky e_{(1−θ)p} = escalar, y después la función de tres puntos de los campos de giro de 6A sobre
   Leech. Con eso se sabe si hay un acoplamiento dominante.
2. **Para el agente de N(A₅⁴D₄):** aplicar `translation_free` en el marco del giro de esa red. Si la
   imagen en A₂ de Γ₁ es ℤ₃, la conjetura de R1302 queda cerrada también allí.
3. **Demostrar R1263 en general** con el criterio de R1311. La libertad de T_w ya es la parte «⇐»; falta
   ver que sin ella no hay cosets quirales.

## Referencias

* J. Lepowsky, *Calculus of twisted vertex operators*, Proc. Natl. Acad. Sci. USA 82 (1985) 8295,
  doi:10.1073/pnas.82.24.8295 (la regla de conmutación C(q, q′) de los módulos torcidos; la forma usada
  aquí la he comprobado con los D_k² de la tabla, no releyendo el artículo).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (ya citada).
* M. de Wild Propitius, *Topological interactions in broken gauge theories*, tesis,
  arXiv:hep-th/9511195 (cociclos de tipo I, II y III de grupos abelianos finitos).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020, §3.2 (ya citado).
* S. Hamidi, C. Vafa, *Interactions on orbifolds*, Nucl. Phys. B 279 (1987) 465; L. Dixon, D. Friedan,
  E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl. Phys. B 282 (1987) 13
  (supresión por instantones de los acoplamientos entre puntos fijos distintos; citados de memoria,
  no releídos).
* H. Harari, H. Haut, J. Weyers, *Quark masses and Cabibbo angles*, Phys. Lett. B 78 (1978) 459 (la
  textura democrática; citada de memoria).

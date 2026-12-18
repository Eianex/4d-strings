# Frente B-22 · ¿Por qué Leech? El plano sin raíces, Z6-I con D₁ = 3 y el ½ que protege el 3 neto

Registros R1440–R1445 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b22.py`](../src/strings4d/front_b22.py); pruebas:
[`tests/test_front_b22.py`](../tests/test_front_b22.py). Las rápidas tardan unos 10 s; el censo
completo de modelos Z6-I (unos 15 min) necesita `STRINGS4D_SLOW=1`. Sin Lean. Continúa
[front-b-19.md](front-b-19.md) (R1435–R1437), [front-b-18.md](front-b-18.md) (R1423),
[front-b-15.md](front-b-15.md) (R1416) y [front-a-7.md](front-a-7.md) (R1505). No toca N(A₅⁴D₄) ni
los Yukawas.

## La idea en seis frases

1. **Lo que obliga a ½ + ⅓ + ⅙ = 1 no es Leech, sino que el plano del espacio-tiempo no tenga raíces.**
   El argumento de R1423 solo usa que K = N ∩ F no tiene vectores de norma 2. Eso pasa en todos los
   planos de Leech, pero también en planos de redes con raíces (por ejemplo N(D₄⁶)). *(Papel + código.)*
2. **Fórmula nueva: en Z6-I, D₁ = 3 · D_L / i.** D_L mide los puntos fijos propios de la red izquierda
   e i ∈ {1, 3} mide cómo se pega el plano. D₁ = 3 exactamente cuando D_L = i. *(Papel + código.)*
3. **Sí hay modelos Z6-I con D₁ = 3 exactamente.** El censo de elementos de Weyl en las redes de
   Niemeier da 28 modelos consistentes, en N(E₆⁴) y N(D₁₀E₇²), con det I = 432 y el sector ⅙ quiral.
   *(Código.)*
4. **Pero en todos ellos el 3 neto se pierde.** En Z6-I el sector θ² también es quiral, y lleva las
   cargas opuestas con 9 estados cada una: el número neto por carga es 3 − 9 = −6, no 3. *(Código, con
   una hipótesis estándar sobre la proyección.)*
5. **El ½ es lo que protege el 3.** En Z6-II el ángulo ½, duplicado, da una vuelta entera: θ² deja un
   plano quieto y su sector es vectorial (las dos helicidades). Así el número neto de copias es D₁ = 3.
   Con Z6-I no hay ½ y θ² estropea la cuenta. **«Exactamente 3 netas» elige ½ + ⅓ + ⅙ = 1 en todo el
   censo.** *(Código + argumento físico.)*
6. **Ninguno de los criterios «estéticos» elige Leech de forma limpia.** El grupo gauge mínimo sí lo
   elige, pero choca con que el Modelo Estándar necesita SU(3) × SU(2). Los demás (simetría máxima,
   módulo de Conway, 6-modularidad) o no distinguen Leech o no tienen un vínculo con el modelo.

| Registro | Contenido | Confianza |
|---|---|---|
| R1440 | en Z6-I, D₁ = 3 D_L / i; D_L² = producto de los divisores elementales de w − 1 | papel + código |
| R1441 | plano K sin raíces ⇒ Z6-II (cualquier red, cualquier elemento); Z6-I ⇒ K = A₂ y M = E₆ | papel + código + teoremas estándar |
| R1442 | censo de Weyl: 28 modelos Z6-I consistentes con D₁ = 3 (E₆⁴: 24; D₁₀E₇²: 4) | código (censo lento) |
| R1443 | en los 28, el sector θ² cancela de más: neto −6 por carga, no 3 | código + hipótesis de proyección |
| R1444 | evaluación de los criterios para preferir Leech | mezcla: ver §6 |
| R1445 | síntesis en una frase | argumento físico sobre piezas comprobadas |

## 1. Lo básico

**El modelo.** Es la cuerda heterótica de los frentes anteriores. A la izquierda hay una red par
autodual N de dimensión 24 (Leech o una de las 23 redes de Niemeier con raíces) con un elemento w de
forma 6A, es decir, con ciclos 1²2²3²6². Dos direcciones izquierdas fijas por w, el plano F, son el
espacio-tiempo transversal (4 = 2 + 2). A la derecha hay 6 direcciones internas con una red M y un
giro θ_R de orden 6.

**Los dos giros derechos posibles.** R1505 dice que, con orden exactamente 6, sin plano quieto y sin
pasar a orden 12 en los espinores, el giro derecho es

* **Z6-II:** ángulos (⅙, ⅓, ½) de vuelta en tres planos. Suman 1: es la identidad ½ + ⅓ + ⅙ = 1.
* **Z6-I:** ángulos (⅙, ⅙, ⅓). Suman ⅔.

**Raíces.** Una raíz es un vector de norma 2. Leech no tiene ninguna; las otras 23 redes de Niemeier
sí, y sus raíces forman un sistema de rango 24 (por ejemplo E₆⁴: cuatro copias de E₆).

**K, L, I.** K = N ∩ F es la parte de la red que cae en el plano del espacio-tiempo. L = N ∩ F^⊥ es la
parte perpendicular, que se pega con M para dar la red interna Γ. I = Γ^θ son los vectores que el giro
deja quietos: las cargas U(1) del modelo.

**D₁.** El sector ⅙ tiene D₁ estados fundamentales («puntos fijos»): son las copias de cada familia.
Narain, Sarmadi y Vafa dan D₁² = det′(1 − θ)/det I, donde det′(1 − θ) es el producto de (1 − λ) sobre
los autovalores λ ≠ 1 del giro. Para la forma 6A, la parte izquierda vale 2² · 3² · 6² = 4 · 9 · 36 =
1296 (cada ciclo de longitud d aporta d). La parte derecha vale 12 para Z6-II y 3 para Z6-I.

**D_L.** Mide los puntos fijos «propios» de la red izquierda: D_L² = 1296 / det N^w, con N^w los
vectores fijos de N. En Leech D_L = 1.

## 2. R1441: lo que de verdad obliga a ½ + ⅓ + ⅙ = 1

**El lema de R1416, releído.** El giro derecho θ_R tiene que ser un elemento del grupo de Weyl de las
raíces R_M de M (Steinberg + O(E₈) = W(E₈)), y det R_M ≥ det M = det K. Lo único que R1423 usaba de
Leech es **que K no tiene raíces**. Entonces:

* **K sin raíces ⇒ det K ≥ 12.** Una forma binaria par reducida [[A, B], [B, C]] con 2|B| ≤ A ≤ C
  tiene mínimo A. Sin raíces, A ≥ 4, y det = AC − B² ≥ A² − A²/4 = 3A²/4 ≥ 12. *(Código: todas las
  formas pares con det ≤ 11 tienen A = 2; la de det 12 sin raíces es A₂(2) = [[4, 2], [2, 4]].)*
* Con det R_M ≥ 12, el censo de R1423 deja solo A₂ ⊕ D₄ (y A₅ ⊕ A₁, que no pega): **Z6-II**.
* **Z6-I necesita E₆** (det 3), luego det K = 3 y **K = A₂**: dos raíces en el plano del espacio-tiempo.

**Enunciado (R1441).** *Para cualquier red de Niemeier, cualquier elemento de forma 6A y cualquier
plano: si el plano del espacio-tiempo no contiene raíces, el giro derecho es Z6-II y vale ½ + ⅓ + ⅙ = 1.
Z6-I solo es posible si el plano contiene un A₂ de raíces, y entonces la red derecha es E₆.* (Con K = A₂
también cabe Z6-II, porque W(E₆) tiene las dos clases.)

**Consecuencia.** La pregunta «¿por qué Leech?» se afina: lo que hace falta es **un plano del
espacio-tiempo sin raíces**. Leech lo garantiza para todos los planos. N(D₄⁶) también tiene planos
así (R1501), con Z6-II y D₁ = 3.

## 3. R1440: la fórmula D₁ = 3 D_L / i

En Z6-I el plano es K = A₂ (det 3) y la red derecha es E₆. Las cargas son I = K′ = N^w ∩ F^⊥. El
pegado de N^w con K ⊕ K′ tiene índice i = [N^w : K ⊕ K′], que divide a |A₂*/A₂| = 3. Así i ∈ {1, 3} y

  3 · det K′ = det N^w · i²,  D₁² = 1296 · 3 / det K′ = 9 · D_L² / i²,

es decir, **D₁ = 3 D_L / i**. Por ejemplo, el elemento I de front-b-19 tiene det N^w = 81, D_L² =
1296/81 = 16, D_L = 4 e i = 1: D₁ = 12. El IV tiene det N^w = 36, D_L = 6 e i = 3: D₁ = 6.

**D₁ = 3 exactamente ⇔ D_L = i**: o bien D_L = i = 1 (N^w con det 1296, como Leech, y el A₂ es un
sumando ortogonal de N^w), o bien D_L = i = 3.

**Cómo se calcula D_L sin construir el modelo.** D_L² es el índice [N_w : (1 − w)N] (N_w la red
coinvariante), que es el producto de los divisores elementales no nulos de w − 1 en una base de N. Para
un elemento de Weyl w = (w_j) sobre las componentes Q_j del sistema de raíces,

  det N^w = ∏_j det(Q_j^{w_j}) / |G_w|²,

donde G_w son las palabras del código de pegado c tales que cada clase Q_j + c_j tiene un vector fijo.
Así el censo trabaja componente a componente. *(Código: la fórmula se comprueba contra el modelo
completo en las 10 combinaciones (D_L, i) de E₆⁴, y contra los elementos I y IV de front-b-19.)*

## 4. R1442: el censo de Z6-I con D₁ = 3

**Qué se recorre.** Todas las redes de Niemeier con raíces salvo N(A₅⁴D₄) (fuera de este encargo). Los
elementos son de Weyl: un elemento del grupo de Weyl en cada componente, sin permutar componentes ni
usar automorfismos del diagrama. Se busca la forma 6A total (Φ₁⁸Φ₂⁴Φ₃⁴Φ₆², con Φ_n los polinomios
ciclotómicos) con un A₂ de raíces fijo en una componente «anfitriona». Por Steinberg, el elemento de la
anfitriona está en W(A₂^⊥): A_{n−3} en A_n, D_{n−3} en D_n, 2A₂ en E₆, A₅ en E₇ y E₆ en E₈.

**Clases por componente.** Para A_n y D_n, por tipos de ciclos (con signo en D_n). Para E₆, todos
los 51 840 elementos. Para E₇ y E₈ (sin anfitrión), los subgrupos parabólicos maximales completos más
un muestreo con semilla de los elementos elípticos. Los elípticos de E₇ que salen, (A₅ + A₂) y
(D₆(a₂) + A₁), son los que espero de la tabla de Carter. **Aviso:** para E₇ y E₈ la lista de clases se
obtiene en parte por muestreo, así que el censo en A₁₇E₇, D₁₀E₇², D₁₆E₈ y E₈³ no está demostrado
completo.

**Resultado** *(código)*:

| red | combinaciones (anfitrión, clases) con D₁ = 3 | consistentes (H1 + cuantización del espín) |
|---|---|---|
| E₆⁴ | 336 | **24** (12 con D_L = i = 3, 12 con D_L = i = 1) |
| D₁₀E₇² | 100 | **4** (2 y 2) |
| A₁₁D₇E₆, A₈³, A₁₇E₇, D₁₆E₈, E₈³ | 25, 9, 6, 12, 147 | 0 |
| las demás (sin A₅⁴D₄) | 0 | — |

Ejemplo, en N(E₆⁴): w = (A₂ fijo + Coxeter del otro A₂, D₄, D₄, 3A₂), es decir, en cada componente
E₆: 4 direcciones fijas y un giro ⅓; Φ₁²Φ₂²Φ₆; Φ₁²Φ₂²Φ₆; Φ₃³. Da D_L = 3, i = 3, D = (3, 9, 8),
det I = 432 y un SU(3) en I. **Los 28 modelos tienen el mismo perfil:** 9 clases de desplazamiento h, 8
de ellas con el sector ⅙ quiral (9 cargas sin pareja, cada una con 3 copias).

**Respuesta a la primera parte de la pregunta 2.** Con Z6-I sí se consigue D₁ = 3 exactamente. Así que
½ + ⅓ + ⅙ = 1 **no** hace falta para que el sector ⅙ tenga 3 copias.

## 5. R1443: el 3 neto se pierde en Z6-I (y por qué el ½ lo protege)

**La pregunta física.** Lo que se observa es el número **neto** de familias quirales: zurdas menos
diestras con las mismas cargas. Hay que contar todos los sectores.

**Helicidades** *(código, `ramond_helicities`)*. En Z6-I, θ² gira los tres planos (⅓, ⅓, ⅔): ninguno
queda quieto, y los estados sin masa de su sector tienen **una sola helicidad, la misma que el sector
⅙**. En Z6-II, θ² gira (⅓, ⅔, 1): el ½ duplicado da una vuelta entera y deja un plano quieto, así que
su sector tiene **las dos helicidades** y es vectorial.

**El recuento.** Para cada carga q sin pareja del sector ⅙ (3 estados zurdos):

* los sectores 0 y 3 no llevan ni q ni −q *(código)*;
* el sector θ² no lleva q, pero lleva −q: un par de momentos −q ± y, con y en las direcciones donde w
  vale −1, de norma y² = ⅓ *(código)*. El elemento θ intercambia los dos (θy = −y). θ² actúa
  trivialmente sobre los estados del sector θ² que cumplen el ajuste de niveles (hipótesis estándar,
  la transformación T). Así que la combinación invariante conserva los D₂ = 9 estados: **9 estados
  zurdos de carga −q**;
* un estado zurdo de carga −q es, tras CPT, uno diestro de carga q. Neto: **3 − 9 = −6**.

En los 28 modelos y en todas sus clases quirales sale lo mismo: **−6 por carga**. *(Código; la prueba
lenta recorre los 28.)*

**Lectura.** Con Z6-I el número neto es D₁ − D₂·k, con D₁ = 3 y D₂ = 9 (una potencia de 3). Es 3 solo
si k = 0, es decir, si θ² no lleva −q. En el censo eso no pasa nunca con D₁ = 3. (En front-b-19, los
modelos con D₁ = 12 y 6 sí tenían k = 0 en muchas clases: allí el neto es 12 o 6, tampoco 3.)

**Respuesta a la segunda parte de la pregunta 2.** «Exactamente 3 familias netas» **sí** selecciona
Z6-II en todo el censo, y con él ½ + ⅓ + ⅙ = 1. El mecanismo es concreto: **el ángulo ½ hace vectorial
el sector θ²**, y así el número neto de copias es D₁.

## 6. R1444: los criterios para preferir la red sin raíces, uno por uno

| criterio | ¿elige Leech? | confianza |
|---|---|---|
| grupo gauge mínimo (solo U(1)⁶) | **sí**, pero el Modelo Estándar necesita SU(3) × SU(2) | papel + código |
| simetría discreta máxima | no con \|O(N)\|; sí con \|O(N)/W(R)\| | código (órdenes de la literatura) |
| módulo de Conway / SCFT N = 1 con c = 12 | sin vínculo directo con este modelo | estético |
| sin taquiones / sin módulos sin masa | no distingue | argumento físico |
| red fija A₂ ⊗ D₄ 6-modular solo en Leech | **no**: N(D₄⁶) tiene la misma red fija (recuentos) | código |
| acoplamiento fuerte / estabilidad | no lo he podido plantear | abierto |

**Grupo gauge mínimo.**

* Un elemento de Weyl es un automorfismo interno, y un automorfismo interno de orden finito fija una
  subálgebra de Cartan entera (Kac, *Infinite dimensional Lie algebras*, cap. 8). El grupo gauge
  tiene rango 22, no 6.
* Con raíces, una órbita de longitud 6 de raíces de L siempre da un bosón gauge sin masa (θ⁶ = 1 sobre
  ella, sea cual sea el desplazamiento). En el modelo Z6-I del ejemplo hay 20 órbitas así *(código)*.
* Leech no tiene raíces: el grupo gauge es exactamente U(1)⁶.

Así que «grupo gauge mínimo» elige Leech. Pero es un arma de doble filo: R1285 ya vio que por eso el
modelo de Leech no puede contener el SU(3) × SU(2) del Modelo Estándar. Como criterio de selección, va
contra un hecho experimental.

**Simetría máxima.** Las simetrías de las redes con raíces son |W(R)| · |G|. E₈³ y D₂₄ tienen grupos
mucho mayores que Co₀ (8,3 · 10¹⁸). Lo que Co₀ maximiza es la parte que no viene de reflexiones,
O(N)/W(R): 8,3 · 10¹⁸ frente a 2,4 · 10⁸ (M₂₄, en A₁²⁴). *(Código, con los órdenes de SPLAG, tabla
16.1.)* Es una preferencia estética, no física.

**Módulo de Conway.** El módulo de Conway es la única super álgebra de vértices N = 1 autodual de
c = 12 sin campos de peso ½, y su simetría es Co₀ (Duncan, arXiv:math/0502267; Duncan y Mack-Crane,
arXiv:1409.3829; su relación con K3, Taormina y Wendland, arXiv:1704.03813). Aquí el lado N = 1 es el
derecho, de c = 9 y con red A₂ ⊕ D₄. Leech está a la izquierda, sin supersimetría. No he encontrado
ningún vínculo que no sea el grupo Co₀. **Estético.**

**Taquiones y módulos.** El levantamiento supersimétrico no tiene taquiones en ninguna red. Los
módulos sin torcer, (oscilador izquierdo de autovalor λ) ⊗ (fermión derecho de autovalor λ⁻¹), existen
también en Leech, porque la forma 6A tiene autovalores e^{±2πi/6}, ω y −1, como θ_R. Con raíces hay
más, pero eso es lo mismo que el grupo gauge. **No distingue.**

**6-modularidad.** La red fija de 6A en Leech, A₂ ⊗ D₄, tiene det 1296 = 6⁴, mínimo 4, y su dual
reescalado por 6 tiene la misma serie theta (1, 72, 192, 504 vectores de normas 0, 4, 6, 8). La red
fija N^w del elemento 6A de Weyl de N(D₄⁶) da **exactamente los mismos recuentos** y la misma
propiedad *(código; la isometría no está demostrada, solo los recuentos hasta norma 8)*. **No es
exclusiva de Leech.**

**Lo que sí funciona (R1441, R1443).** Dos criterios con contenido físico:

* «**el plano del espacio-tiempo no tiene raíces**» ⇒ Z6-II;
* «**exactamente 3 familias netas**» ⇒ no Z6-I (en el censo) ⇒ Z6-II.

Ninguno de los dos exige Leech: N(D₄⁶) los cumple con Z6-II y D₁ = 3 (front-a-7). Leech es la red
donde el primero se cumple **en todos los planos**.

## 7. R1445: la frase

> **6A (elegido por D = 4 y el 3) más «exactamente tres familias netas» obliga al giro derecho a
> tener un ángulo ½, es decir, a Z6-II con ½ + ⅓ + ⅙ = 1, porque solo el ½ hace vectorial el sector
> θ²; la red sin raíces es la forma más fuerte de garantizarlo (ningún plano con raíces admite Z6-I),
> pero no es la única.**

| eslabón | de dónde sale | confianza |
|---|---|---|
| D = 4 y la forma 6A | Fricke / divisores (R1401) | código |
| el 3 de copias (D₁) | puntos fijos del plano ⅓, obligatorio (R1505, R1421) | papel + código |
| quiralidad | recta compleja (R1421) en Z6-II; también existe con Z6-I (R1436, R1442) | código |
| **3 neto ⇒ ángulo ½** | Z6-I: θ² quiral y neto −6 en los 28 modelos; Z6-II: θ² vectorial | código + hipótesis de proyección; censo de Weyl |
| ángulo ½ ⇒ ½ + ⅓ + ⅙ = 1 | R1505: con un ½, el giro es (⅙, ⅓, ½) | papel |
| plano sin raíces ⇒ Z6-II | lema de pegado (R1416, R1441) | papel + código |
| ¿por qué Leech? | «sin raíces en ningún plano»; los demás criterios son estéticos o no distinguen | argumento físico |

## Callejones sin salida (aviso temprano)

* **«½ + ⅓ + ⅙ = 1 hace falta para D₁ = 3»:** falso. Z6-I da D₁ = 3 en 28 modelos.
* **«La 6-modularidad de la red fija elige Leech»:** no; N(D₄⁶) tiene los mismos recuentos.
* **«Simetría máxima»:** solo si se cuentan las simetrías módulo reflexiones; con todas, no.
* **«Grupo gauge mínimo»:** elige Leech, pero va contra el SU(3) × SU(2) observado.
* **Módulo de Conway:** no he encontrado un vínculo concreto con el modelo.

## Qué queda abierto

* El censo solo usa elementos de Weyl. Faltan los elementos que permutan componentes o usan simetrías
  del diagrama (como el 6A de M₂₄ en A₁²⁴). Para E₇ y E₈ las clases se obtienen en parte por muestreo.
* La hipótesis «θ² actúa trivialmente sobre el sector θ² físico» es estándar, pero aquí no la he
  comprobado con la función de partición completa.
* N(A₅⁴D₄) tiene aciertos D₁ = 3 en el censo; no los he analizado (fuera del encargo).

## Siguiente paso más prometedor

**Comprobar el 3 neto en el modelo Z6-II de N(D₄⁶) y en Z6-II con K = A₂.** Si «3 netas» elige Z6-II,
hay que confirmar que el θ² vectorial deja el neto en D₁ = 3 en una red con raíces, y mirar Z6-II sobre
un plano con raíces (E₆ a la derecha con la clase A₅ × A₁). Así se separarían del todo los dos
criterios: «sin raíces en el plano» y «3 netas».

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* J. F. Duncan, *Super-moonshine for Conway's largest sporadic group*, arXiv:math/0502267.
* J. F. Duncan, S. Mack-Crane, *The moonshine module for Conway's group*, arXiv:1409.3829.
* A. Taormina, K. Wendland, *The Conway moonshine module is a reflected K3 theory*, arXiv:1704.03813.
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge 1990, cap. 8 (automorfismos de
  orden finito; citado de memoria).
* R. W. Carter, *Conjugacy classes in the Weyl group*, Compositio Math. 25 (1972) 1 (clases elípticas
  de E₇ y E₈; citado de memoria, solo como control del muestreo).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16, tabla 16.1 (redes
  de Niemeier y órdenes de sus grupos).
* Notas previas: front-b-15, front-b-18, front-b-19, front-a-7, z6ii-chirality.

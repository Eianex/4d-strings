# Frente B-19 · La simetría de sabor del modelo quiral de Leech, y un modelo Z6-I que funciona

Registros R1430–R1437 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b19.py`](../src/strings4d/front_b19.py); pruebas:
[`tests/test_front_b19.py`](../tests/test_front_b19.py). Las rápidas tardan unos 90 s con una CPU; el
recorrido completo de la quiralidad Z6-I (todas las clases de desplazamiento) necesita
`STRINGS4D_SLOW=1` (unos 10 min). Sin Lean. Continúa [front-b-18.md](front-b-18.md) (R1420–R1426),
[front-b-15.md](front-b-15.md) (R1410–R1417), [front-b-12.md](front-b-12.md),
[front-b-14.md](front-b-14.md) y [front-a-7.md](front-a-7.md) (R1502, R1505). No toca N(A₅⁴D₄) ni
los Yukawas.

## La idea en seis frases

1. **Todas las simetrías de la red fija que respetan la recta del espacio-tiempo pasan al modelo.**
   Son 576 elementos de O(A₂ ⊗ D₄), y cada uno se completa con un giro de los movimientos derechos
   (18 maneras). *(Comprobado con código, exacto.)*
2. **Las que respetan el desplazamiento h forman S₃ × S₃.** Un S₃ permuta las tres rectas complejas
   internas, es decir, los tres planos del patrón (3,3,3). El otro S₃ gira a la vez los tres
   triángulos de cargas y los refleja. Actúan de forma fiel sobre las 27 cargas. *(Código.)*
3. **La S₃ que permuta los planos no está en el grupo de Weyl de D₄: es trialidad.** En W(D₄), lo que
   fija una raíz solo cambia signos. La permutación necesita la simetría de orden 3 del diagrama de
   D₄. Como todo O(A₂ ⊗ D₄) pasa a Leech (R1410), está disponible. *(Código + teorema estándar.)*
4. **Hay tres clases de simetría.** La S₃ de permutación es puramente izquierda: un sabor «normal».
   El ℤ₃ que gira los triángulos necesita un giro derecho: es de tipo R. Las reflexiones necesitan una
   reflexión derecha, que invierte la helicidad: son **CP generalizadas**. *(Código; la lectura como
   CP, argumento físico.)*
5. **Sobre los 3 puntos fijos (las 3 copias de cada familia), la S₃ de permutación no hace nada, y la
   reflexión en la raíz del espacio-tiempo intercambia dos de ellos.** Con las traslaciones de
   front-b-12 sale Δ(27) × S₃, y con esa reflexión, **Δ(54)**: el grupo de sabor estándar de los
   orbifolds T²/ℤ₃ de la cuerda heterótica. *(Código; el nombre del grupo, lectura.)*
6. **½ + ⅓ + ⅙ = 1 no es necesaria para la física del sector ⅙.** Un giro derecho Z6-I (⅙ + ⅙ + ⅓)
   sobre N(E₆⁴), con el espacio-tiempo en un plano A₂ de raíces, da un modelo consistente, quiral y
   con el 3 (D₁ = 12 o 6). La identidad la elige Leech, por no tener raíces (R1423), no la quiralidad
   ni el 3. *(Código + lectura.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1430 | los 576 elementos que fijan K pasan a Γ (18 compañeros derechos cada uno); det ψ = det(a\|K) | código (exacto) |
| R1431 | los que fijan h: S₃_perm × S₃′ (36), fiel sobre las 27 cargas; S₃_perm = trialidad | código + teorema estándar |
| R1432 | S₃_perm puramente izquierda; ℤ₃_ω de tipo R; reflexiones = CP generalizada | código; lectura CP, argumento físico |
| R1433 | sobre los 3 puntos fijos: S₃_perm y ℤ₃_ω triviales; s_α y CP actúan como −1 (Δ(54)) | código |
| R1434 | el grupo de sabor completo y la comparación con la fenomenología | argumento físico |
| R1435 | modelo Z6-I en N(E₆⁴) con K = A₂: consistente; D₁ = 12 (I) y 6 (IV) | código |
| R1436 | el sector ⅙ del modelo Z6-I es quiral y nadie puede cancelarlo (I: todas las clases; IV: 72 de 80) | código (rápida: muestra; lenta: todo) |
| R1437 | respuesta: ½ + ⅓ + ⅙ = 1 la elige Leech, no la física del sector ⅙ | argumento físico sobre piezas comprobadas |

## 1. Lo básico

**El modelo.** Es el modelo quiral de Leech de front-b-7/12/18. A la izquierda, la red de Leech Λ
(24 dimensiones, sin vectores de norma 2) con el elemento g = 6A. A la derecha, la red N = A₂ ⊕ D₄
con el giro Z6-II, θ_R. El espacio-tiempo transversal es un plano F dentro de la red fija Λ^g ≅ A₂ ⊗ D₄,
y K = Λ ∩ F = A₂ ⊗ α es una **recta compleja** por una raíz α de D₄ (R1421). La red interna Γ pega
L = Λ ∩ F^⊥ con N (con signo negativo). Las cargas gauge U(1)⁶ viven en I = Γ^θ = A₂ ⊗ ⟨β₁, β₂, β₃⟩,
donde α, β₁, β₂, β₃ son cuatro raíces de D₄ perpendiculares entre sí (un «marco»).

**El desplazamiento h.** El modelo quiral necesita además una fase exp(2πi h·p), con h de orden 3. Solo
importa h módulo I* (I* es la red dual de I: los vectores con producto entero con todo I). Hay 8
clases quirales de h.

**El sector ⅙.** Tiene 27 cargas de norma ⅓, y cada una sale D₁ = 3 veces (los 3 puntos fijos):
3 × 27 = 81 estados quirales. front-b-18 vio que las 27 cargas forman el patrón (3,3,3): en cada una de
las tres rectas complejas internas A₂ ⊗ βᵢ, la carga cae en uno de los 3 vértices de un triángulo
equilátero. Una carga es, pues, un trío (a₁, a₂, a₃) con aᵢ ∈ {0, 1, 2}.

**Qué es aquí una simetría.** Un par φ = (c, ψ): c es una simetría de Leech que conmuta con g y lleva
F a F (así actúa sobre L), y ψ es una simetría de N que conmuta con θ_R. Tienen que cuadrar en el
pegado. Entonces φ conmuta con el giro θ. Para que sea una simetría del orbifold con desplazamiento
hace falta además que respete h (módulo I*).

**κ.** Es lo que hace c sobre K. Como F no es compacto, κ no mueve el espacio-tiempo. Solo sirve para
saber qué tiene que hacer ψ en el pegado.

## 2. R1430: todo lo que respeta la recta pasa al modelo

Los elementos a de O(A₂ ⊗ D₄) (6912 en total) con a(K) = K son **576**: (12 · 96)/2. Aquí 12 es el
orden de O(A₂), 96 el de los elementos de O(D₄) que llevan α a ±α, y el /2 viene de que −1 ⊗ −1 = 1.
Por R1410, cada uno es la restricción de un elemento de Co₀ que conmuta con 6A.

**Cálculo.** Para seis generadores construimos su levantamiento H a Leech (24 × 24, exacto). Después
recorremos los 216 elementos ψ de O(A₂ ⊕ D₄) que conmutan con θ_R, y probamos si diag(H, ψ) conserva Γ.
**Cada generador tiene exactamente 18 compañeros.** Son una clase lateral de C₀, las 18 simetrías
puramente derechas (las que conservan Γ con H = 1). Cerrando los pares sale un grupo de
576 × 18 = 10 368 pares. En todos ellos **det ψ = det κ**: si c refleja K, ψ tiene que reflejar algo a
la derecha. *(Código, exacto.)*

## 3. R1431: S₃ × S₃ sobre las 27 cargas

**Cuenta.** De los 576, los que dejan h fijo módulo I* son 72. Sobre I dan 36 matrices distintas: el
elemento s_α = 1 ⊗ (reflexión en α) actúa trivialmente sobre I. El grupo de 36 es un producto directo
**S₃_perm × S₃′**:

* **S₃_perm** = los que fijan K punto a punto (κ = ±1). Permutan las tres rectas internas A₂ ⊗ βᵢ de
  las seis maneras posibles. Sobre las cargas: (a₁, a₂, a₃) ↦ permutación de las tres entradas.
* **S₃′** = el centralizador de S₃_perm. Deja cada recta en su sitio. Contiene un ℤ₃_ω que gira los
  tres triángulos a la vez, (a₁, a₂, a₃) ↦ (a₁ + 1, a₂ + 1, a₃ + 1), y tres reflexiones. No es
  abeliano: es otro S₃.

El grupo de 36 es **fiel** sobre las 27 cargas (36 permutaciones distintas). Sus órbitas tienen tamaños
3, 6 y 18: los tríos (a, a, a), los tríos con las tres entradas distintas y los que tienen dos entradas
iguales. Con S₃_perm sola, las órbitas son 3 tríos fijos, 6 órbitas de 3 y una de 6. *(Código.)*

**¿Por qué no basta W(D₄)?** El encargo partía de «w ∈ W(D₄) que fija α». Pero, por el teorema de
Steinberg, lo que fija α dentro de W(D₄) lo generan las reflexiones que fijan α: s_β₁, s_β₂, s_β₃.
Eso solo cambia signos (ℤ₂³) y **no permuta** las βᵢ. La permutación sale de la **trialidad**, la
simetría de orden 3 del diagrama de D₄ (O(D₄) = W(D₄) ⋊ S₃). Así que la S₃ entre los tres planos del
patrón (3,3,3) es una simetría de trialidad de D₄, y existe porque R1410 sube todo O(A₂ ⊗ D₄) a Leech.

**Los cambios de signo no sirven.** s_βᵢ lleva el triángulo de la recta i a su opuesto: cambia la
clase de h en esa recta. Por eso de los 2³ · 6 = 48 elementos que fijan K punto a punto solo quedan 6:
para cada permutación hay una única elección de signos que respeta h.

## 4. R1432: tres clases de simetría

Para cada clase miramos qué tiene que hacer ψ sobre los tres planos propios de θ_R (los planos girados
⅙, ⅓ y ½). *(Código: `theta_eigenangles`.)*

* **S₃_perm se puede tomar con ψ = 1**: es puramente izquierda. Es una simetría de sabor ordinaria, sin
  carga R.
* **ℤ₃_ω** (κ de orden 3) necesita siempre un giro de ⅔ de vuelta en el plano ½ de θ_R (o de ⅙, que
  difiere en media vuelta, un elemento de C₀). Actúa
  sobre los fermiones de movimiento derecho: es de **tipo R**, como las simetrías R discretas de los
  orbifolds.
* **Las reflexiones** (κ con det = −1) necesitan det ψ = −1: una reflexión de las direcciones internas
  derechas. Por la proyección GSO, eso invierte la helicidad 4D. Un estado zurdo de carga q pasa a uno
  diestro de carga φ(q). Los estados diestros del modelo tienen cargas −(I* + h), así que la
  transformación es una simetría cuando φ lleva h a −h. Escrita como CP seguida de la automorfía −φ (que
  fija h), es una **CP generalizada**. Hay 18 clases sobre I, y completan ℤ₃_ω hasta S₃′.
  *(Los ángulos y determinantes, código; la lectura como CP, argumento físico.)*

## 5. R1433: qué pasa con los 3 puntos fijos

Los 3 estados fundamentales del sector ⅙ forman el módulo de un grupo de Heisenberg finito. Su cociente
A₁ = Γ₁/rad es ℤ₃² = F₃², con la forma c(u, v) = ⅓ (front-b-12). Una simetría que conmuta con θ actúa
sobre A₁ con una matriz de SL(2, F₃), y sobre los 3 estados con la representación de Weil de esa
matriz. Calculamos esas matrices para todos los compañeros ψ de cada clase:

| simetría | sobre A₁ | qué hace con los 3 puntos fijos |
|---|---|---|
| C₀ (solo derecha) | [[1, 0], [k, 1]] (cizallas) | fases, sin moverlos |
| S₃_perm | identidad (salvo cizallas de C₀) | nada: conmuta con Δ(27) |
| ℤ₃_ω | identidad (salvo cizallas) | nada |
| s_α (reflexión en la raíz α del espacio-tiempo) | −1 (salvo cizallas) | intercambia dos puntos fijos |
| CP | −1 (salvo cizallas) | intercambia dos puntos fijos |

*(Código, exacto.)* s_α no toca ninguna carga, y necesita un giro derecho (es de tipo R). En el toro
T²/ℤ₃ haría el papel del giro de 180° *(lectura)*. Con las traslaciones X y Z de front-b-12/14, que generan Δ(27), s_α da
**Δ(54) = Δ(27) ⋊ ℤ₂**. Solo aparece el subgrupo ⟨−1, cizalla⟩ ≅ ℤ₆ de SL(2, F₃). Ninguna simetría de
la red da el elemento de orden 4.

## 6. R1434: el grupo de sabor completo y la fenomenología

**Lo que está contado con código:** las matrices de cada pieza sobre I (las cargas) y sobre A₁ (los
puntos fijos). **Lo que es lectura:** su combinación en un solo grupo y su nombre.

Sobre los 81 = 3 × 27 estados del sector ⅙:

* **parte unitaria sin carga R:** Δ(27) (sobre las 3 copias de cada familia) × S₃_perm (sobre las
  cargas), de orden 27 · 6 = 162;
* **con las piezas de tipo R:** Δ(27) ⋊ ⟨−1, cizalla⟩, que contiene Δ(54), por S₃_perm × ℤ₃_ω;
* **con CP:** ℤ₃_ω se completa a S₃′.

**Comparación.**

* **Δ(54) y Δ(27)** son los grupos de sabor que la cuerda heterótica da en un orbifold T²/ℤ₃, con los
  3 puntos fijos como 3 familias: Kobayashi, Nilles, Plöger, Raby y Ratz, hep-ph/0611020. Su extensión
  por CP y por la simetría modular (el grupo «ecléctico») está en Baur, Nilles, Trautner y Vaudrevange,
  arXiv:1901.03251, y en Nilles, Ramos-Sánchez y Vaudrevange, arXiv:2001.01736. Δ(27) con CP
  («violación de CP geométrica») es un clásico de la fenomenología. Los grupos discretos de sabor
  están repasados en Ishimori et al., arXiv:1003.3552. Aquí ese Δ(54) sale del plano ⅓ de Z6-II, que
  es un T²/ℤ₃. **No es un grupo nuevo**, y eso es una buena noticia: es el que la fenomenología de
  neutrinos ya usa. Las CP generalizadas en grupos discretos de sabor se tratan en Holthausen, Lindner
  y Schmidt, arXiv:1211.6953, y en Feruglio, Hagedorn y Ziegler, arXiv:1211.5560. *(Referencias
  citadas de memoria.)*
* **La pieza nueva es S₃_perm**, que permuta los tres planos de las cargas. Se parece al ℤ₃ que
  permuta los tres factores SU(3) de la «trinificación» SU(3)³ ⊂ E₆. Aquí sale de la trialidad de D₄.
  Pero cuidado: S₃_perm permuta cargas U(1) distintas. Si los U(1)⁶ se rompen, es una simetría de sabor
  entre estados distintos. Si no, es una simetría «exterior» del grupo gauge, no un sabor en sentido
  estricto. *(Argumento físico; sin calcular.)*
* **La estructura 3⁴.** Las 81 = 3⁴ combinaciones (punto fijo, a₁, a₂, a₃) llevan un ℤ₃ por cada raíz
  del marco α, β₁, β₂, β₃ (R1422). Si el espacio-tiempo no eligiera α, las cuatro raíces estarían en pie
  de igualdad. Al elegir α, el índice de familia (α) queda con Δ(27)/Δ(54), y los tres índices de carga
  (βᵢ) con S₃. *(Lectura.)*

## 7. R1435–R1436: un modelo Z6-I que funciona

**La pregunta.** front-b-18 (R1423) probó que un giro derecho Z6-I (⅙, ⅙, ⅓) solo se pega a un plano K
**con raíces**: K tiene que ser A₂ (det 3), y la red derecha E₆. Leech no tiene raíces, así que en Leech
el giro es Z6-II, con ½ + ⅓ + ⅙ = 1. ¿Es Z6-I malo físicamente (sin quiralidad o sin el 3), o
simplemente no cabe en Leech?

**El modelo.** Red izquierda N(E₆⁴), con los elementos de Weyl de forma 6A de front-a-7:
I = (A₂, A₂, A₅×A₁, A₅×A₁) e IV = (D₄, 1, A₅×A₁, 3A₂). Buscamos los planos F de N^w con N ∩ F = A₂ (dos
raíces u, v con u·v = −1): hay 4 para I y 120 para IV. A la derecha, E₆ con el elemento de Weyl de la
clase C3C6C6 de niemeier_e6, cuyo polinomio característico es Φ₃Φ₆². Es decir, ángulos (⅙, ⅙, ⅓): Z6-I.
La red interna Γ pega N ∩ F^⊥ con E₆(−1). *(Código: `GeneralGluedModel`, que admite cualquier plano y
cualquier lado derecho.)*

**Consistencia** *(código)*. Para los dos elementos:

* Γ es par y unimodular, y θ la conserva;
* H1: p · θ³p es par (el levantamiento tiene orden 6, no 12);
* cuantización del espín en los sectores 1, 2 y 3 (los criterios de Vafa y Narain–Sarmadi–Vafa que usan
  todos los modelos anteriores);
* degeneraciones enteras, D_k² = det′(1 − θ^k)/|disc Γ^{θ^k}|. det′ es el producto de (1 − λ) sobre los
  autovalores λ ≠ 1. Para k = 1 vale 1296 · 3 = 3888: 1296 del lado izquierdo de forma 6A y 3 de Z6-I
  (frente a 12 para Z6-II).

| elemento | det I | raíces en I | D₁, D₂, D₃ | clases de h | clases quirales |
|---|---|---|---|---|---|
| I | 27 (I = A₂³) | 18 | 12, 9, 8 | 252 | 216, con 3 cargas sin pareja |
| IV | 108 | 12 | 6, 9, 8 | 90 | 80, con 6 o 9 cargas sin pareja |

Por ejemplo, para I: D₁² = 3888/27 = 144, así que D₁ = 12 = 3 · 4. Para IV: 3888/108 = 36, D₁ = 6 = 3 · 2.
**El 3 está en los dos**, como pide la regla «quiral ⇒ 3 | D₁» (R1271).

**Quiralidad (R1436).** En Z6-I hay una novedad: el sector 2 también es quiral (sus estados de Ramond
sin masa tienen una sola helicidad, mientras que en Z6-II tienen las dos). Así que, en principio, el
sector 2 podría cancelar la quiralidad del sector ⅙. Lo comprobamos directamente. Para cada clase quiral
calculamos las cargas invariantes de **todos** los estados sin masa de los sectores 0, 2 y 3, con
cualquier nivel de osciladores, y sus opuestas. **En las 216 clases de I y en las 72 clases de IV con 6 cargas sin
pareja, ninguna coincide con las cargas sin pareja del sector ⅙.** Así que la quiralidad neta en cada
una de esas cargas es D₁ (12 o 6), y nadie la cancela. En las 8 clases de IV con 9 cargas sin pareja,
las 9 aparecen también en otros sectores: esta prueba no decide si allí se cancelan (queda abierto).
*(Código: dos clases en la prueba rápida, todas en la lenta.)*

## 8. R1437: la respuesta a la pregunta 2

**½ + ⅓ + ⅙ = 1 no es necesaria para la física del sector ⅙.** Con Z6-I (⅙ + ⅙ + ⅓ = ⅔) salen modelos
modularmente invariantes, quirales y con 3 | D₁, en cuanto la red izquierda tiene raíces. La identidad
la elige **la red de Leech**, por no tener raíces (R1423). No la eligen la quiralidad ni el 3.

Lo que sí distingue los modelos Z6-I encontrados del de Leech:

* hay **raíces** en el plano del espacio-tiempo y en I (factores gauge no abelianos, como SU(3)³ en el
  elemento I);
* **D₁ = 12 o 6, no exactamente 3**. Para D₁ = 3 con Z6-I haría falta det I = 3888/9 = 432. No lo hemos
  encontrado, pero solo hemos mirado dos elementos de una red.

Así que la pregunta «¿por qué ½ + ⅓ + ⅙ = 1?» se convierte en **«¿por qué Leech?»**: por qué una red sin
raíces. Es la misma pregunta que deja abierta R1426. *(Argumento físico sobre piezas comprobadas.)*

## Callejones sin salida

* **«S₃ desde W(D₄)»:** no. En W(D₄), lo que fija α solo cambia signos. La permutación es trialidad.
* **Los cambios de signo de las βᵢ como simetrías:** no respetan h. Solo sobreviven combinados con una
  permutación (una elección de signos por cada permutación).
* **«Z6-I no es quiral» o «Z6-I no da el 3»:** falso en N(E₆⁴). Así que la quiralidad no selecciona
  ½ + ⅓ + ⅙ = 1.
* **El elemento de orden 4 de SL(2, F₃)** (la «S» modular sobre los puntos fijos): ninguna simetría de
  la red lo realiza en este modelo.

## Siguiente paso más prometedor

1. **¿Por qué Leech?** Buscar un principio físico que excluya las raíces. Por ejemplo: sin raíces, el
   sector sin giro no tiene bosones gauge no abelianos, y el grupo gauge es solo U(1)⁶. O mirar si un
   modelo Z6-I puede tener D₁ = 3 exactamente (det I = 432) en otra red de Niemeier.
2. **La S₃_perm en los Yukawas:** comprobar qué texturas permite S₃_perm × Δ(54) junto con CP
   generalizada. Se hace en el frente de Yukawas (front-b-17), con estas simetrías como entrada.
3. **¿S₃_perm es sabor o gauge?** Depende de cómo se rompan los U(1)⁶. Si se rompen a un U(1) diagonal,
   S₃_perm se vuelve un sabor de verdad sobre las 27 cargas.

## Referencias

* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, hep-ph/0611020 (Δ(54) en T²/ℤ₃; citado de memoria).
* A. Baur, H. P. Nilles, A. Trautner, P. K. S. Vaudrevange, *Unification of flavor, CP, and modular
  symmetries*, arXiv:1901.03251 (ya citado en front-b-14).
* H. P. Nilles, S. Ramos-Sánchez, P. K. S. Vaudrevange, *Eclectic flavor groups*, arXiv:2001.01736
  (citado de memoria).
* H. Ishimori, T. Kobayashi, H. Ohki, Y. Shimizu, H. Okada, M. Tanimoto, *Non-Abelian discrete
  symmetries in particle physics*, arXiv:1003.3552 (repaso; citado de memoria).
* M. Holthausen, M. Lindner, M. A. Schmidt, *CP and discrete flavour symmetries*, arXiv:1211.6953; F.
  Feruglio, C. Hagedorn, R. Ziegler, *Lepton mixing parameters from discrete and CP symmetries*,
  arXiv:1211.5560 (CP generalizada; citados de memoria).
* J. E. Humphreys, *Reflection Groups and Coxeter Groups*, Cambridge 1990, §1.12 (teorema de Steinberg:
  el estabilizador de un vector lo generan las reflexiones que lo fijan; citado de memoria).
* Notas previas: front-b-7, front-b-12 (R1311, R1314), front-b-14 (R1321), front-b-15 (R1410),
  front-b-18 (R1421–R1423), front-a-7 (R1502, R1505).

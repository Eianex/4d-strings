# Frente B-45 · Las cuatro rectas dentro de Co₀: la S₄ completa, el retículo de Leech complejo y la cuerda entera

Registros R2200–R2207 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b45.py`](../src/strings4d/front_b45.py) (datos:
[`front_b45_leech.json`](../src/strings4d/front_b45_leech.json)); pruebas:
[`tests/test_front_b45.py`](../tests/test_front_b45.py) (las rápidas, unos 80 s; las lentas, con
`STRINGS4D_SLOW=1`). Sin Lean. Continúa [front-b-43.md](front-b-43.md), donde en Leech solo se había
encontrado el intercambio K ↔ L₂ (subgrupo monomial de Co₀).

## La idea en cinco frases

1. **El centralizador entero (R2200).** C = C_{Co₀}(w), los automorfismos del retículo de Leech Λ
   que conmutan con el giro 6A w, tiene 41472 = 2⁹ · 3⁴ elementos. Solo las 6 potencias de w actúan
   trivialmente sobre S = Λ^w, y C/⟨w⟩ tiene 6912 elementos, exactamente |O(S)|: **toda simetría
   del retículo fijo S = A₂ ⊗ D₄ viene de Co₀.** *(Código.)*
2. **La S₄ completa (R2201).** C induce las 24 permutaciones de {K, L₁, L₂, L₃} (el plano del
   espacio-tiempo y las tres rectas de familias). Hay generadores explícitos: t (involución,
   K ↔ L₁), f (orden 4, K → L₁ → L₂ → L₃ → K) y s (orden 3, L₁ → L₂ → L₃). *(Código.)*
3. **El retículo de Leech complejo (R2202).** C contiene un elemento ω de orden 3 sin puntos fijos
   (traza −12) que fija cada uno de los cuatro planos (gira cada uno 120°). Con ω, Λ es un retículo
   sobre los enteros de Eisenstein ℤ[ω] de rango 12 (el retículo de Leech complejo), cuyo grupo de
   simetrías es C_{Co₀}(ω) = 6·Suz. w conmuta con ω, así que w ∈ 6·Suz; y C ∩ C(ω) (20736
   elementos) sigue dando la S₄ entera: **las cuatro rectas son cuatro rectas complejas del
   retículo de Leech complejo, y la S₄ es ℤ[ω]-lineal.** t, f y s conmutan con ω. *(Código +
   literatura.)*
4. **Es una simetría de la cuerda entera, no solo de la red (R2203–R2205).** t y f, completados con
   un giro ρ de la red derecha que conmuta con Z6-II, son isomorfismos de la red entera Γ_K → Γ_L₁
   (par y autodual, signatura (22, 6)) que conmutan con el giro g = (w, Z6-II) y llevan las 8 clases
   quirales de desplazamiento a las 8 clases quirales. Los elementos que fijan K permutan las 8 clases
   (±1, ±1, ±1) como las 48 simetrías de un cubo, transitivamente; y en cada vacío (plano y clase
   fijos) queda una S₃ exacta que permuta las tres rectas de familias. *(Código.)*
5. **La observación «S₄ ⇔ grupo gauge abeliano» es falsa (R2206).** N(D₄⁶) tiene la S₄ completa
   (R2086) y 18 bosones vectoriales cargados, 6 en cada recta de familias: grupo gauge no abeliano.
   La S₄ no la decide el grupo gauge sino el pegado de S (sin raíces ⇔ repetición ⇔ S₄, R2084). Lo
   que la S₄ sí impone es democracia: las tres rectas llevan el mismo contenido gauge. *(Código +
   argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2200 | \|C_{Co₀}(w)\| = 41472; núcleo sobre S = ⟨w⟩; C/⟨w⟩ ≅ O(S) (6912) | código |
| R2201 | C induce S₄ sobre {K, L₁, L₂, L₃}; generadores t, f, s explícitos | código |
| R2202 | ω sin puntos fijos en C fija los 4 planos; w ∈ C(ω) = 6·Suz; C ∩ C(ω) da S₄ | código + literatura |
| R2203 | t ⊕ ρ, f ⊕ ρ: isomorfismos Γ_K → Γ_L₁ que conmutan con g y respetan las clases quirales | código |
| R2204 | el estabilizador de K actúa sobre las 8 clases quirales como el grupo del cubo (48), transitivo | código |
| R2205 | en cada vacío, S₃ exacta sobre las tres rectas; las 4 × 8 = 32 elecciones (plano, clase) son una sola teoría | código |
| R2206 | refutada «S₄ ⇔ abeliano»: N(D₄⁶) tiene S₄ y bosones cargados 6 + 6 + 6; perfil de raíces igual en los 4 planos (también en M24) | código |
| R2207 | qué significa: el plano del espacio-tiempo es una etiqueta, no un dato físico | argumento físico |

## 1. Lo básico

* **Co₀** es el grupo de simetrías del retículo de Leech Λ (rotaciones de ℝ²⁴ que llevan Λ en sí
  mismo). **w** es nuestro elemento 6A: en las coordenadas estándar es una permutación con ciclos
  1² 2² 3² 6² (dos puntos fijos, dos ciclos de longitud 2, dos de 3 y dos de 6). Su red fija
  S = Λ^w tiene rango 8 (2 + 2 + 2 + 2 = 8, un vector fijo por ciclo) y es A₂ ⊗ D₄ (R2084).
* **El centralizador C_{Co₀}(w)** son los g ∈ Co₀ con g w = w g. Un tal g lleva vectores fijos por w
  a vectores fijos por w, así que actúa sobre S y puede permutar los cuatro planos.
* **Los enteros de Eisenstein** ℤ[ω] son los números a + b ω con a, b enteros y ω = e^{2πi/3} (una
  rotación de 120°: ω³ = 1, 1 + ω + ω² = 0). Un **retículo sobre ℤ[ω]** es un retículo real con una
  rotación ω de orden 3 sin vectores fijos que lo conserva; entonces «multiplicar por ω» tiene
  sentido y el retículo es un espacio «complejo». Λ admite esa estructura (el retículo de Leech
  complejo, de rango 12 sobre ℤ[ω]), y el grupo de las simetrías ℤ[ω]-lineales es 6·Suz, el
  centralizador en Co₀ de ese ω (Wilson 1983; Conway–Sloane, SPLAG cap. 7; *literatura, sin
  verificar aquí el número de sección*).
* **Por qué ω sin puntos fijos tiene traza −12.** Los autovalores de un elemento de orden 3 son 1
  (a veces), ω y ω² (b veces cada uno, por ser real). a + 2b = 24 y la traza es a + b(ω + ω²) =
  a − b. Con traza −12: a − b = −12 y a + 2b = 24 dan b = 12, a = 0: ningún vector fijo.

## 2. R2200: el centralizador

*Cálculo.* `qfauto` de PARI con la matriz de Gram G de Λ y la forma adicional x · w y (matriz G wᵀ):
los automorfismos que conservan las dos son exactamente los que conmutan con w. Salen tres
generadores (guardados en el JSON) y un grupo de orden 41472 = 2⁹ · 3⁴; la prueba lenta reconstruye
el grupo desde los generadores y comprueba que todos conmutan con w.

* **Núcleo sobre S.** Exactamente 6 elementos actúan como la identidad sobre S: las potencias de w.
* **Imagen.** C/⟨w⟩ tiene 41472/6 = 6912 elementos, y |O(S)| = 6912 (`qfauto` sobre S, A₂ ⊗ D₄:
  |Aut(A₂)| · |Aut(D₄)|/2 = 12 · 1152/2 = 6912). Así que **C → O(S) es sobreyectiva**: cualquier
  simetría del retículo fijo se extiende a todo Λ conmutando con w.

## 3. R2201: la S₄ completa, con generadores

De los 41472 elementos, 13824 conservan el conjunto {K, L₁, L₂, L₃}; dan las 24 permutaciones, 576
elementos cada una (576 = 6 · 96: las potencias de w por los 96 que fijan cada plano). Elegimos (en
coordenadas estándar, entradas 0, ±¼, ±½: no son monomiales, por eso front-b-43 no los veía):

| elemento | orden | permutación de (K, L₁, L₂, L₃) |
|---|---|---|
| t | 2 | K ↔ L₁ |
| f | 4 | K → L₁ → L₂ → L₃ → K |
| s | 3 | K fijo, L₁ → L₂ → L₃ → L₁ |
| u | 2 | K fijo, L₂ ↔ L₃ |
| e | 2 | fija los cuatro planos |

t, f y s generan S₄ sobre los planos.

## 4. R2202: el retículo de Leech complejo

* C contiene **exactamente 4** elementos de orden 3 con traza −12 que fijan cada plano (dos
  subgrupos de orden 3). Uno de ellos, ω, está guardado. Gira cada plano 120°: es la estructura de
  Eisenstein de S = D₄ ⊗ ℤ[ω] de R2084, extendida a todo Λ.
* **w ∈ 6·Suz.** w conmuta con ω, luego está en C_{Co₀}(ω), el grupo del retículo de Leech complejo.
* **La S₄ es compleja.** C ∩ C(ω) tiene 20736 elementos y realiza las 24 permutaciones; t, f, s, u,
  e conmutan con ω. En el lenguaje complejo: Λ es un ℤ[ω]-retículo de rango 12, S es un
  sub-ℤ[ω]-retículo de rango 4 (D₄ ⊗ ℤ[ω]), los cuatro planos son cuatro **rectas complejas**
  (sub-ℤ[ω]-módulos de rango 1) que forman un marco de D₄, y la S₄ que las permuta está formada por
  transformaciones ℤ[ω]-lineales de Λ.

## 5. R2203–R2205: la cuerda entera

**El escenario.** El modelo con el plano P como espacio-tiempo es la red Γ_P = {(λ − parte en P,
χ_P(parte en P)) + red derecha}, par y autodual de signatura (22, 6), con el giro g = (w, θ), θ el
giro Z6-II de la red derecha A₂ ⊕ D₄ (front_b43.plane_model). Un σ ∈ C con σ(K) = P y un ρ en
C(θ) (216 elementos) dan σ ⊕ ρ; si lleva Γ_K dentro de Γ_P, es un isomorfismo (las dos son
autoduales) que conmuta con g, y lleva el orbifold (Γ_K, g, h) al orbifold (Γ_P, g, σh): **la misma
teoría escrita con otro plano como espacio-tiempo.**

* **R2203.** t ⊕ ρ_t y f ⊕ ρ_f son isomorfismos Γ_K → Γ_L₁ que conmutan con g, y llevan las 8
  clases quirales de Γ_K a las 8 de Γ_L₁. *(Pruebas.)* En el cálculo de exploración (no en las
  pruebas, por coste) se comprobó más: **todo** σ ∈ C con σ(K) = P (3456 para cada P) se completa,
  con 18 elecciones de ρ cada uno.
* **R2204.** s, u, e (que fijan K) se completan a automorfismos de Γ_K y permutan las 8 clases
  quirales. Las clases son (±1, ±1, ±1): un signo por recta de familias. El grupo generado tiene 48
  elementos, conserva la estructura de cubo (dos clases son vecinas si difieren en una sola recta) y
  es transitivo: **las 8 clases quirales son el mismo vacío**. 48 = 3! · 2³: las 6 permutaciones de
  las rectas por los 8 cambios de signo.
* **R2205.** Para cada clase, los elementos que la fijan inducen las 6 permutaciones de las tres
  rectas. Así, **en cada vacío hay una S₃ exacta que permuta las tres rectas de familias** (y con ellas
  las 27 cargas u₁ + u₂ + u₃). Junto con R2201: las 4 · 8 = 32 elecciones (plano del espacio-tiempo,
  clase quiral) dan una sola teoría. *(Matiz: «exacta» quiere decir automorfismo de (Γ, g) que fija h
  módulo I\*; el espectro sin masa solo depende de h módulo I\*, como en z6ii_chirality.shift_cosets.)*

## 6. R2206: la observación «S₄ ⇔ grupo gauge abeliano», refutada

En front-b-43 se observó que M24 (con SU(2)_L × SU(2)_R) no tenía la S₄ y Leech (U(1)⁶) sí. Pero
**N(D₄⁶) es un contraejemplo**: tiene las 24 permutaciones (R2086, automorfismos de N(D₄⁶) que
conmutan con w) y, en la primera clase quiral, 40 bosones vectoriales sin masa: 22 neutros (6 de
Cartan de U(1)⁶ más 16 ocultos) y **18 cargados, 6 en cada recta de familias**, con cargas de norma
4/3 en forma de hexágono (el patrón de raíces de A₂). Bosones gauge cargados bajo U(1)⁶ quieren
decir grupo gauge no abeliano. *(Prueba lenta.)* Qué grupo exacto forman con los 16 ocultos queda
abierto (*idea por comprobar*: algo como un SU(3) por recta).

**Lo que sí es cierto.**

* *Perfil de raíces.* En los cuatro planos de N(D₄⁶) las raíces de N proyectan igual (126 con
  proyección nula, 18 con norma 4/3), y **también en M24** (32, 12 de norma ⅓, 4 de norma 1). Así que
  en M24 la S₄ no la rompen las raíces sino el pegado mixto de S (R2085).
* *La dicotomía correcta* es de red, ya demostrada en R2084: S sin raíces ⇔ pegado de repetición ⇔
  S ≅ A₂ ⊗ D₄ ⇔ O(S) permuta los planos como S₄. Que el grupo gauge sea abeliano depende de las raíces
  de N fuera de S (Leech no tiene ninguna; N(D₄⁶) tiene 144). Son cosas independientes.
* *Lo que la S₄ impone (argumento físico):* los elementos que fijan K y la clase quiral (R2205 en
  Leech) permutan las rectas y llevan los bosones cargados de una recta a los de otra. Así, con la S₃
  en el vacío, **las tres rectas llevan el mismo contenido gauge** (democracia de familias: 6 + 6 + 6
  en N(D₄⁶), 0 + 0 + 0 en Leech). Un grupo gauge que distingue rectas, como SU(2)_L en L₂, SU(2)_R
  en L₃ y nada en la recta de sabor (M24), es incompatible con esa S₃. Esto reemplaza a la
  observación.

## 7. R2207: qué significa

* **«Qué plano es el espacio-tiempo» es una etiqueta, no un dato físico.** En Leech, las cuatro
  maneras de elegirlo dan la misma teoría, relacionadas por un elemento explícito de Co₀ (ya en
  6·Suz) más un giro de la parte derecha. No es una simetría *dentro* de un vacío (no mezcla las
  direcciones del espacio-tiempo con las internas en un mismo vacío; eso rompería Lorentz), sino una
  **redundancia de la descripción**, como elegir el eje z.
* **Un solo objeto.** El retículo de Leech complejo contiene cuatro rectas complejas (un marco de
  D₄ sobre ℤ[ω]) que el grupo de simetrías permuta de todas las maneras. Una se pega a los modos
  derechos y se vuelve el espacio-tiempo; las otras tres son las rectas de familias. Las 8 clases
  quirales son el mismo vacío, y en cada vacío las tres familias-recta son intercambiables por una
  S₃ exacta. Es la versión más compacta hasta ahora de «espacio-tiempo + 3 familias = 4 copias de
  lo mismo».
* **Lo que no está.** Una razón dinámica para la elección (aquí se ve que no hace falta: todas las
  elecciones son la misma teoría). Que la S₃ de las rectas sobreviva a la ruptura que debe dar el
  Modelo Estándar (las tres familias observadas no son exactamente iguales: masas distintas). El
  grupo gauge completo de N(D₄⁶).

## Callejones sin salida (aviso temprano)

* **«S₄ de los planos ⇔ grupo gauge abeliano»:** falso (N(D₄⁶)). La versión correcta es la
  democracia de R2206.
* **«El perfil de raíces distingue el espacio-tiempo en M24»:** no; los cuatro planos de M24 tienen
  el mismo perfil. Lo que lo distingue es el pegado.
* **El subgrupo monomial de Co₀** (front-b-43) era demasiado pequeño: los generadores que faltaban
  tienen entradas ±¼, ±½.

## Qué queda abierto

* El grupo gauge exacto de N(D₄⁶) (los 16 bosones neutros ocultos y los 18 cargados) y si las 27
  cargas forman un multiplete de ese grupo.
* Repetir R2203–R2205 en N(D₄⁶): ¿la S₃ de las rectas fija una clase quiral también ahí?
* Leer el retículo de Leech complejo como ℤ[ω]-retículo de rango 12: S tiene rango 4; ¿el
  complemento (rango 8 sobre ℤ[ω]) explica las 8 clases quirales o los 16 bosones ocultos?

## Siguiente paso más prometedor

**N(D₄⁶) como el modelo «democrático no abeliano»:** identificar su grupo gauge (¿un SU(3) por recta
de familias, permutados por S₃?) y cómo se reparten las 27 cargas. Si fueran SU(3)³ con las familias
repartidas por recta, sería un modelo de tipo trinificación con el espacio-tiempo como cuarta copia.

## Referencias

* R. A. Wilson, *The complex Leech lattice and maximal subgroups of the Suzuki group*, J. Algebra 84
  (1983) 151–188 (6·Suz como grupo del retículo de Leech complejo).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3.ª ed., Springer 1999,
  cap. 7 (el retículo de Leech complejo; sección exacta sin verificar) y cap. 10 (Co₀).
* PARI/GP, `qfauto` (algoritmo de Plesken–Souvignier), usado para C_{Co₀}(w), C(θ) y O(S).
* Notas previas: front-b-43 (R2080–R2087), front-b-41 (R2020–R2027).

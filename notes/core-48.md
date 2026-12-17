# R830–R835 · El vacío de P47: planitud, masas de los pares vectoriales, Higgs y Yukawas

Registros R830–R835 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-47.md](core-47.md) (R820–R826). Código:
[`src/strings4d/core_fortyeight.py`](../src/strings4d/core_fortyeight.py); variantes:
[`scripts/core48_variants.py`](../scripts/core48_variants.py); pruebas rápidas (≈ 20 s):
[`tests/test_core_fortyeight.py`](../tests/test_core_fortyeight.py). Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R835).** **P47 no pasa el examen del vacío tal como está.**

* **El vacío mínimo funciona, pero deja demasiado ligero.** Es el vacío de la ruptura diagonal más
  el singlete que cancela el término FI, con o sin la dirección 24.
  * Es plano en D y plano en F **a todos los órdenes**: hay una regla de selección exacta que lo
    garantiza.
  * Pero esa misma regla impide que 9 pares (5 + 5̄), los 3 pares (10 + 1̄0) y el octete y el
    triplete del 24 adjunto ganen masa. Con ellos ligeros la unificación supersimétrica de R824
    se rompe.
* **Los vacíos extendidos dan masa a todos los pares, pero a un precio.** Añaden vevs de
  singletes del sector θ y del θ³.
  * **El mejor vacío encontrado, V9** (9 singletes), es plano en D y **plano en F hasta orden 7**.
    Los 20 pares (5 + 5̄) ganan masa hasta orden 6, y los 3 pares (10 + 1̄0) solo a orden 8, que
    es justo el orden en que aparecen los primeros términos F.
  * Con planitud F exigida hasta orden 6 y masas hasta orden 6, el óptimo está demostrado entre
    20 y 21 pares de 23.
  * Los últimos pares pesan ~ε⁴–ε⁶ M_cuerda, entre 10¹¹ y 10¹⁴ GeV: por debajo de M_X.
  * El adjunto sigue sin masa en todo vacío plano «término a término».
* **Doblete-triplete: no hay separación natural.** El doblete y el triplete de cada par reciben la
  misma función de los vevs, con v₂ o v₃. Un par de dobletes ligero exige un ajuste fino o
  v₂ ≪ v₃.
* **Top:** el coeficiente de θ³θ³U2 es g, sin dependencia de los módulos, e **idéntico en las dos
  copias del plano 1**.
  * En el vacío mínimo hay una **degeneración top-charm exacta**, como en R753.
  * En los vacíos extendidos el 10 de θ³ se lleva una combinación y queda **un solo top pesado**,
    con y_t = g.

* **Las 160 variantes de 3 familias** de core-47 dan exactamente el mismo vacío mínimo (12 pares
  ligeros, degeneración o/n del top): el fallo es de toda la clase.

Detalle de las etiquetas de confianza: §8.

## 1. Campos y reglas de selección

**Campos.** Cada estado sin masa de `core_fortyseven.spectrum` se agrupa en campos, es decir, en
irreps de SU(5)_a × SU(3) × SU(5)_b con sus cargas U(1). Una multiplicidad geométrica 2 (γ = 0 en
θ², θ³ y θ⁴) se separa en dos campos:

* **o:** el punto fijo del plano 1 en el origen;
* **n:** la combinación simétrica de la órbita no trivial.

En total hay 103 campos. Bajo la SU(5)₂ diagonal hay 23 × 5, 20 × 5̄, 3 × 10, 6 × 1̄0 y 2 × 24
(Φ y Φ̄), y el resto son singletes. Esto reproduce core-47.

**Reglas** para un término del superpotencial (todas son condiciones necesarias):

* **gauge:** los pesos de 16 componentes suman cero;
* **Z6:** los sectores suman 0 mod 6;
* **momento H:** la regla «H» del repositorio (`core_twentyeight.h_rule`, KPRZ
  arXiv:1107.2137). Con R = q_sh + ½ − osciladores y Δᵢ = Σ Rᵢ − 1:
  * Δ = 0 para cúbicos;
  * para n > 3, Δᵢ = 0 en todo plano con menos de 3 campos torcidos, y Σ|Δᵢ| ≤ n − 3;
  * la variante «R» añade Δᵢ ≡ 0 mod (6, 3, 2);
* **γ:** las fases γ suman cero;
* **grupo espacial**, plano por plano:
  * **plano 2** (orden 3, sin línea de Wilson en P47, así que el gauge no lo impone):
    Σ k·j ≡ 0 mod 3 sobre los campos torcidos en el plano 2;
  * **plano 3:** Σ (a₅, a₆) ≡ 0 mod 2 sobre los campos de k impar (también lo impone el gauge,
    por W₅ y W₆);
  * **plano 1:** es trivial si hay un campo θ, o si hay θ² o θ⁴ junto con θ³. Si solo hay θ³, o
    solo θ² y θ⁴, el número de campos de clase n no puede ser 1.

## 2. El vacío mínimo es plano a todos los órdenes (R830)

**Los vevs:**

* **la ruptura diagonal:** ⟨Φ⟩ = ⟨Φ̄⟩ = diag(v₃, v₃, v₃, v₂, v₂). Φ es el (5, 5̄) de U3 y Φ̄ su
  conjugado. Con v₃ = v₂ queda SU(5)₂; con v₃ ≠ v₂ (la dirección 24) queda
  SU(3) × SU(2) × U(1)_Y;
* **el singlete FI S0:** está en θ³, etiqueta (1, 1), con peso exactamente −T/12 (T es la
  dirección anómala). Tiene dos copias, o y n.

**Planitud D** (*comprobada por código*):

* el programa lineal de Cartan da n(S0) = 12 en unidades del término FI, con desequilibrio Φ/Φ̄
  nulo;
* los términos D fuera de Cartan se anulan, porque xᵢ − xⱼ no es una raíz y S0 es singlete de todo
  grupo no abeliano;
* la dirección 24 no cambia nada, porque solo importa |φᵢ|² − |φ̄ᵢ|².

**Planitud F a todos los órdenes** (*argumento de reglas de selección, comprobado por código*):

* los tres campos con vev tienen **R₂ = 0** (momento H del plano 2): U3 vale (0, 0, 1) y S0 vale
  (½, 0, ½);
* un monomio formado solo por vevs tiene, por tanto, Δ₂ = −1 sin ningún campo torcido en el
  plano 2. La regla H lo prohíbe, y la R también (−1 ≢ 0 mod 3);
* así que W y todas sus derivadas se anulan en el vacío, a cualquier orden;
* un término X·M, con M hecho de vevs, exige R₂(X) = 1 exactamente, es decir, X en U2. Las cargas
  de S0 tienen componentes en las coordenadas 5–8, 14 y 15 que ningún campo de U2 puede
  compensar. El código no encuentra ninguno;
* **consecuencia:** el cociente v₂/v₃ es un módulo plano. La dirección 24 está permitida, pero
  nada la fija.

## 3. Masas en el vacío mínimo (R831)

**Solo 11 de los 23 pares** (20 × (5 + 5̄) y 3 × (10 + 1̄0)) ganan masa, todos a orden cúbico.
*Comprobado por código:* rango 11 del emparejamiento máximo, igual con las reglas H y R.

| término | masa |
|---|---|
| U1 (5, 1) · U2 (1, 5̄) · Φ̄ | g φ̄ᵢ (triplete ∝ v₃, doblete ∝ v₂) |
| θ² (1, 5) · θ⁴ (5̄, 1) · Φ, por punto fijo j del plano 2 y por clase o/n | ∝ φᵢ |
| θ² (5, 1)_{γ=½} · θ⁴ (1, 5̄)_{γ=½} · Φ | ∝ φᵢ |
| θ² (1, 5) · θ (1, 5̄) · S0 (θθ²θ³) | ∝ ⟨S0⟩, universal |

**El resto no gana masa a ningún orden** en este vacío: 9 × (5 + 5̄) y 3 × (10 + 1̄0), todos del
sector θ³ (o emparejables solo con θ³). Es la misma regla de antes:

* un par A·B·M necesita R₂(A) + R₂(B) = 1 exactamente, porque el plano 2 tiene como mucho dos
  campos torcidos;
* los estados de θ³ tienen R₂ = 0 y solo podrían emparejarse con U2;
* U2 solo contiene (5, 1), (1, 5̄) y un triplete oculto, y el gauge cierra esa puerta.

**El adjunto.** El (8, 1, 0) + (1, 3, 0) físico de Φ y Φ̄ (los 14 quirales que no se come el
mecanismo de Higgs) **tampoco gana masa a ningún orden**: todo término de masa del adjunto es un
monomio de vevs, y esos están prohibidos.

**Consecuencia para R824** (*argumento físico*):

* con 9 + 9 = 18 unidades de Δb universales ligeras, α_GUT⁻¹ se vuelve negativo antes de M_X:
  polo de Landau;
* el octete y el triplete ligeros rompen además la unificación;
* a un lazo, la unificación supersimétrica con el adjunto a la escala M_A exige M_A ≈ 6 · 10¹⁵ GeV
  (y entonces M_U ≈ 4 · 10¹⁶ GeV).

## 4. Vacíos extendidos (R832)

**Qué singletes hacen falta.** Para romper la regla de R₂ hacen falta vevs de campos con R₂ ≠ 0
que sean singletes de SU(5)_a × SU(5)_b. Los únicos singletes completos con R₂ ≠ 0 son los **21
singletes de θ** (R₂ = ⅓; en θ², θ⁴ y U2 no hay singletes completos). Los tripletes ocultos de U2
también tienen R₂ = 1, pero no se han usado aquí.

**Monomios.** Se han catalogado todos los monomios de hasta 6 vevs de singletes (de θ, θ³ y U1),
más cualquier número de Φ:

* **invariantes puros:** aparecen a orden 5 si interviene el singlete de U1 (54 términos) y a orden
  6 con θ³·θ³³ (1467). No hay ningún Tr(ΦΦ̄)ᵖ·M que no sea también M solo, y det Φ · M₆ aparece a
  orden 11;
* **términos de masa:** con 4 vevs de singletes (orden 6) todos los pares tienen algún término
  disponible.

**Búsqueda del vacío.** Se plantea como programa lineal entero mixto (`vacuum_milp`), con tres
ingredientes:

* elegir qué singletes tienen vev;
* exigir planitud D con el FI (Cartan, n_f ≥ δ);
* prohibir todo término de orden ≤ N_F hecho solo de vevs, y todo término X·M con X sin vev.

El objetivo es maximizar el emparejamiento de pares con masa a orden ≤ N_M. Cada vacío propuesto
se verifica después, de forma independiente, con `check_vacuum`.

| N_F (planitud F hasta) | N_M (masas hasta) | pares con masa (de 23) | vevs de singletes | estado |
|---|---|---|---|---|
| todos (vacío mínimo) | todos | 11 | S0 | exacto |
| 6 | 4 | 14 | 6 | óptimo demostrado |
| 6 | 6 | **20** (cota dual: ≤ 21) | 9 (V9) | verificado: plano hasta orden 7, F a orden 8 |
| 5 (con fallo a 6) | 6 | **23** | 12 (V12) | verificado: invariantes y términos F a orden 6 |

**El vacío V9.** Sus vevs son los singletes de θ #10, #25, #26, #32 y #33, y los de θ³ #49, #53,
#75 y #90, además de Φ y Φ̄. *Comprobado por código* (`check_vacuum` con hasta 7 vevs de
singletes y cualquier número de Φ):

* es plano en D: n = (0,001; 0,001; 12; 6; 0,001; 6; 0,001; 18; 6) en unidades del FI;
* **no hay ningún invariante puro ni ningún término X·M hasta orden 7.** A orden 8 aparecen
  términos X·M para 18 campos;
* el rango del emparejamiento crece con el orden: 11 a orden 3, 14 a orden 4 y 5, **20 a orden 6**
  (los 20 pares 5 + 5̄) y **23 a orden 8** (los tres 10 + 1̄0).

**El vacío V12.** Sus vevs son los singletes de θ #11, #12, #13, #21, #30, #31 y #36, y los de θ³
#50, #53, #60, #74 y #84. *Comprobado por código:*

* es plano en D;
* no tiene ningún término F hasta orden 5;
* a orden 6 aparecen 3 invariantes puros y términos X·M para 27 campos sin vev;
* el rango es 11 a orden 3, 14 a orden 4 y 5, y **23 a orden 6**.

**Un patrón** (*conjetura*): en V9 y en V12, los pares (10 + 1̄0) de θ³ ganan masa justo al orden
en que deja de haber planitud F (8 y 6). La razón probable es que el 10 de θ³ (#54) y los 1̄0
(#47, #48) tienen pesos opuestos. Su término de masa necesita un monomio de vevs de peso cero con
R₂ = 1, que es casi un invariante puro.

**Las escalas.** Con ε = ⟨vev⟩/M_cuerda ≈ 0,1–0,3, que es lo típico del FI en Z6-II:

* los pares de orden 6 pesan ~ε⁴ M_cuerda ≈ 5 · 10¹³–4 · 10¹⁵ GeV, y los de orden 8
  ~ε⁶ M_cuerda ≈ 5 · 10¹¹–4 · 10¹⁴ GeV, por debajo de M_X ≈ 10¹⁶;
* como son multipletes completos, a un lazo solo bajan α_GUT⁻¹, desde unos 24:
  * los 3 (10 + 1̄0) a 10¹² GeV dan Δb = 9 durante unos 9 e-folds: unas 13 unidades menos;
  * los 6 (5 + 5̄) de orden 6 a 10¹⁴ GeV dan Δb = 6: unas 4 unidades menos;
  * queda α_GUT⁻¹ ≈ 7, todavía perturbativo, pero fuerte.

**La planitud F y la supersimetría** (*argumento físico*):

* un término F a orden 6 rompe la supersimetría a √F ~ ε^{5/2} M_cuerda ~ 10¹⁵ GeV, y entonces
  vuelve la evolución no supersimétrica, que falla (R824);
* por tanto, la masa de los últimos pares y la planitud F hasta orden 6 **compiten**;
* la única salida es un vacío que no sea plano término a término, sino que equilibre varios
  términos de W.

**El adjunto en los vacíos extendidos.** Su masa viene de Tr(ΦΦ̄)·M. Ese término solo está
permitido si M, el monomio puro, también lo está. Así que en un vacío plano término a término el
adjunto sigue sin masa hasta el orden comprobado.

## 5. Doblete-triplete (R833)

**La estructura** (*comprobada por código a nivel de reglas*: `component_structure` en el vacío
mínimo, 17 pares, y en V9, 58 pares con términos de hasta 4 singletes). En cada par, las cinco
componentes de SU(5)₂ reciben el mismo término mínimo (orden, singletes y número de Φ), con Φᵢ en
lugar de Φⱼ. Así que la matriz de dobletes es M(v₂) y la
de tripletes es M(v₃), con la misma matriz polinómica. Su rango genérico es el mismo.

**Lo que esto implica** (*argumento*): un par ligero de dobletes con los tripletes pesados exige una
de estas dos cosas:

* **un ajuste:** det M(v₂) = 0 con det M(v₃) ≠ 0. Es posible a lo largo del módulo plano v₂/v₃,
  pero no lo protege nada;
* **v₂ ≪ v₃:** las entradas lineales en Φ, U1U2U3 y θ²θ⁴U3, dan dobletes ∝ v₂. Pero entonces
  SU(2)_a × SU(2)_b se rompe a la escala v₂, con W' a esa escala y SU(2)_L de nivel 1 por encima
  de ella. Es otra física.

**Respuesta:** no queda exactamente un par de dobletes ligero de forma natural, a ningún orden
calculado.

## 6. Yukawas (R834)

**Tipo up (1̄0 · 1̄0 · 5̄, lectura conjugada).** A nivel renormalizable hay dos bloques disjuntos
(*comprobado por código*, con todas las reglas):

* **θ³θ³U2:**
  * los dos 1̄0 de θ³ en el punto (0, 0) del plano 3 son las copias o (#47) y n (#48), y
    acoplan con el 5̄ de U2 (#4);
  * las combinaciones o·o y n·n están permitidas; o·n está prohibida por la regla del plano 1;
  * el coeficiente (*argumento CFT*): θ³ no tuerce el plano 2, así que es un subsector N = 2 y
    U2 es la componente interna del vector 6D. El acoplamiento es local, g por el Clebsch, sin
    instantones ni dependencia de los módulos;
  * para la copia n, ⟨n n U⟩ = ⅓ Σᵢ ⟨fᵢ fᵢ U⟩ = g, igual que ⟨o o U⟩ = g;
  * **la matriz es g · 𝟙₂, exactamente degenerada.**
* **θθθ⁴:**
  * los tres 1̄0 de θ (j = 0, 1, 2 en el plano 2) con los 5̄ de θ⁴;
  * la regla Z3 j₁ + j₂ + j₃ ≡ 0 mod 3 deja la diagonal (j, j, j), sin supresión, y las
    combinaciones (0, 1, 2), suprimidas por e^{−c T₂} (*literatura*: las reglas Z3 de
    Casas–Gómez–Muñoz y Burwick–Kaiser–Müller; el coeficiente exacto no está calculado);
  * con un Higgs en un solo j₃, el bloque tiene autovalores A y ±B e^{−cT₂}.

**Qué pasa con el top:**

* **en el vacío mínimo,** #47 y #48 quedan ligeros, y si H_u contiene el 5̄ de U2, **m_t = m_c**
  a nivel árbol, como en R753;
* **en los vacíos extendidos,** el 10 de θ³ (#54) acopla con #47 y #48 (a orden 6 en V12 y a
  orden 8 en V9). Se lleva la combinación que acopla, y la otra conserva el acoplamiento g, porque g·𝟙 es
  invariante bajo rotaciones. Queda **un solo top pesado con y_t = g ≈ 0,7**, y el charm y el up
  salen de θθθ⁴ u órdenes superiores.

**Tipo down (1̄0 · 5 · 5):** θθ²θ³ acopla los 1̄0 de θ³ (#47, #48) con los 5 de θ (#9, #19, #29, la
familia) y los 5 de θ² (el Higgs). Por las reglas de los planos 2 y 3 tiene la textura diagonal
en j; el tamaño depende de las distancias en el plano 1 (o frente a n). Los 1̄0 de θ no tienen
Yukawa down renormalizable.

## 7. Variantes (R835)

**El cálculo** (*comprobado por código*). `scripts/core48_variants.py` rehace las 160 variantes
de 3 familias de core-47 (etapa w2sw2: 1739 modelos, 160 candidatos, igual que en core-47). Son
14 desplazamientos, siempre con A4 + A4 + A2. A cada variante se le aplica el informe del vacío
mínimo (`minimal_vacuum_report`, con hasta 3 singletes FI).

**El resultado es el mismo en las 160:**

* el FI se cancela con 2 campos (las copias o y n de un singlete de θ³);
* todos los vevs tienen R₂ = 0;
* no hay términos F ni invariantes de vevs;
* de los 23 pares vectoriales, 11 ganan masa y **12 quedan ligeros**;
* hay **una degeneración o/n** en el top θ³θ³U2.

Hay 152 variantes con familias +3 y 8 con −3 (la orientación conjugada; tienen 2 cúbicos up en
lugar de 14).

**Conclusión:** el problema del vacío mínimo (pares θ³ y adjunto sin masa, top-charm degenerado)
es **de toda la clase**, no de P47. Cambiar de variante dentro de la clase no ayuda.

## 8. Veredicto y confianza

**P47 no tiene, con lo calculado, un vacío que a la vez:**

1. sea plano en F hasta un orden alto;
2. dé masa a todos los pares vectoriales y al adjunto por encima de unos 10¹⁵ GeV;
3. deje exactamente un par de dobletes ligero.

**Lo que sí funciona:**

* el vacío mínimo es plano a todos los órdenes;
* V9 es plano hasta orden 7 y da masa a los 20 pares (5 + 5̄) a orden ≤ 6, y a los 3 (10 + 1̄0)
  a orden 8;
* el top puede ser único con y_t = g.

**Lo que falla:**

* el adjunto ligero;
* los pares por debajo de M_X;
* la ausencia de separación doblete-triplete natural;
* en el vacío mínimo, además, la degeneración top-charm.

**Confianza:**

* **alta** en el vacío mínimo (planitud a todos los órdenes y pares sin masa): es una regla de
  selección exacta (momento H y R del plano 2) y lo comprueba el código con las dos variantes de
  la regla;
* **media** en los vacíos extendidos:
  * los catálogos del MILP llegan a 6 vevs de singletes para la planitud y a 4 para las masas;
  * la verificación de V9 llega a 7;
  * el óptimo de (N_F, N_M) = (6, 6) está acotado entre 20 y 21;
* **media-baja** en los coeficientes de Yukawa: el argumento CFT para θ³θ³U2 es estándar y la
  igualdad de las copias o y n se deduce de la localidad, pero ninguno de los dos se ha calculado
  explícitamente con correladores;
* **física** en la conexión con la unificación: un lazo y estimaciones de ε.

**Siguiente paso:**

* buscar un vacío **no** plano término a término (equilibrio de varios términos de W, como el
  adjunto de SU(5) con W = m Tr Σ² + λ Tr Σ³) en el que el adjunto gane masa a M_A ≈ 6 · 10¹⁵ GeV;
* alternativamente, abandonar la supersimetría de tipo 2: el propietario no la exige, pero R824
  muestra que sin ella fallan los acoplamientos;
* o volver al barrido con un criterio nuevo: que el vacío mínimo tenga R₂ ≠ 0 en algún campo
  necesario.

## Referencias (leídas o usadas en esta sesión)

* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, *Revisiting coupling selection
  rules in heterotic orbifold models*, arXiv:1107.2137: la regla H (ya en `core_twentyeight`). La
  variante R (simetría R discreta de cada plano) se trata como condicional, igual que en el
  repositorio.
* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, *Building GUTs from strings*, hep-th/9508033:
  el problema del adjunto ligero en los GUT de nivel 2 por planos planos y la separación
  doblete-triplete.
* Reglas de los acoplamientos torcidos en Z_N: J. A. Casas, F. Gómez, C. Muñoz; T. T. Burwick,
  R. K. Kaiser, H. F. Müller (forma Z3 «iguales o todos distintos»). **No se han releído en esta
  sesión.** Se citan solo por la forma de la supresión e^{−cT}, no por coeficientes.

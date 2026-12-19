# R320–R323 · Fórmula de masa, una forma de D = 4 menos, otra reducida al pegado, y los espectros repetidos

Registros R320–R323. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-11.md](core-11.md) (R310–R314). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_thirteen.py`](../src/strings4d/core_thirteen.py); pruebas:
[`tests/test_core_thirteen.py`](../tests/test_core_thirteen.py) (7 pruebas, unos 25 s); datos de los
géneros en `tests/data/core13_g108.json`, `core13_g81.json` y `core13_g9.json`.

## Respuesta corta

1. **Fórmula de masa** (R320). Programamos la fórmula de masa de Smith–Minkowski–Siegel en la forma
   de Conway y Sloane para los géneros que salen aquí. La comprobamos con todos los géneros que ya
   conocíamos enteros. Con ella, una lista de clases distintas está completa cuando la suma de
   1/|Aut| da la masa.
2. **El género de E6 ⊕ A2² ⊕ D4** (rango 14, det 108) tiene **46 clases**. Todas tienen raíces (al
   menos 36) y todas contienen un A2 (R320).
3. **1⁻¹¹2¹³3¹6¹ queda excluida** en D = 4 con el giro del T⁴ (R321). La tabla de D = 4 pasa a
   11 construidas, **8 excluidas y 4 abiertas**.
4. **1⁻⁵2¹⁰3⁻¹6² sigue abierta, pero el bloque B2 ya no la mata** (R322). Los géneros que
   intervienen (det 81 y det 9) están completos (6 y 3 clases). Sí existen B2 sin raíces con el
   pegado (x, z) = (4, 4) y (6, 4): por ejemplo, una red de rango 12, det 1296 y mínimo 4. Lo que
   queda es construir el pegado con B1, B3 y B6.
5. **Los espectros repetidos** (R323). (3, 76) y (5, 252) salen de datos de orbifold distintos: el
   polinomio característico de g sobre la red de Narain es otro. Pero coinciden en todo lo
   protegido que hemos calculado: el espectro sin masa, la red invariante B1 y los vectores que
   aparecen en los puntos de simetría realzada. Si son la misma teoría sigue abierto.

| Registro | Contenido | Confianza |
|---|---|---|
| R320 | Fórmula de masa comprobada con 9 géneros conocidos; el género de E6 ⊕ A2² ⊕ D4 tiene 46 clases, todas con raíces y con un A2 | comprobado por código + literatura (fórmula de masa) |
| R321 | 1⁻¹¹2¹³3¹6¹ no tiene modelo sin raíces en D = 4 (giro del T⁴); tabla 11 / 8 / 4 | comprobado por código + literatura |
| R322 | 1⁻⁵2¹⁰3⁻¹6²: géneros de det 81 (6 clases) y det 9 (3 clases) completos; sin B2 sin raíces para x = 2 ni para z = 2; con B2 sin raíces para (x, z) = (4, 4) y (6, 4). Sigue abierta | comprobado por código |
| R323 | Los pares con el mismo espectro son datos de orbifold distintos con B1 isométrica y los mismos datos de realce. Equivalencia abierta | comprobado por código (lo calculado) + idea por comprobar (equivalencia) |

## 1. Lo básico: cuándo una lista de redes está completa

Una **red par positiva** es un conjunto de vectores con coordenadas enteras en una base, en el que
todos los productos escalares son enteros y todas las normas x·x son pares. Sus **raíces** son los
vectores de norma 2. «Sin raíces» quiere decir que la norma mínima es 4 o más.

Dos redes están en el mismo **género** si tienen el mismo rango, el mismo determinante y la misma
forma discriminante, es decir, el mismo «sobrante» L*/L (ver core-11, §1). Un género contiene un
número finito de **clases** (redes distintas salvo rotación). Para demostrar que una forma de
orbifold no existe sin raíces hay que mirar **todas** las clases del género.

La herramienta para saber si la lista está completa es la **fórmula de masa** (Smith, Minkowski,
Siegel). Cada clase L tiene un grupo de simetrías Aut(L), finito. La masa del género es

> masa = Σ sobre las clases L de 1/|Aut(L)|,

y la fórmula la da **sin conocer las clases**, solo con el rango, el determinante y los datos
locales en p = 2 y p = 3. Ejemplo: el género de D4 tiene una sola clase y |Aut(D4)| = 1152. La
fórmula da masa = 1/1152, así que no falta nada.

**La fórmula** (Conway y Sloane, *Low-dimensional lattices IV*, 1988; literatura). Para rango n
par se escribe como el producto de tres piezas.

* La **masa estándar**: 2 π^{−n(n+1)/4} Γ(1/2) Γ(1) ⋯ Γ(n/2) · ζ(2) ζ(4) ⋯ ζ(n − 2) · L(n/2, χ_D).
  Aquí ζ es la función zeta de Riemann. L(s, χ_D) es la serie de Dirichlet Σ χ_D(k)/k^s, con
  χ_D(k) = ±1 según si D = (−1)^{n/2}·det es un cuadrado módulo k (símbolo de Kronecker).
* Para p = 2 y p = 3, una corrección m_p/std_p. Se calcula con la descomposición de Jordan de la
  red en p, que se lee de la forma discriminante: la dimensión del trozo 𝔽_p y su índice de Gauss.
* Un factor global 2^{−n}, que viene de usar la norma x·x y no x·x/2.

El factor 2^{−n} y el signo del término cruzado los fijamos comprobando la fórmula con **nueve
géneros que ya conocíamos enteros**: A2, D4, E6 y E8 (una clase cada uno), las tres clases del
género de A2⁵ (R313) y las 2 + 3 clases de los dos géneros de det 36 (R310). En los nueve, la
fórmula y la suma de 1/|Aut| coinciden con un error relativo menor que 10⁻³⁰. Esta es la prueba
`test_mass_formula_reproduces_known_genera`.

**Cómo encontramos las clases.** Usamos los 5-vecinos de Kneser (core-11, §1): de una red se pasa a
otra del mismo género cambiando un vector isótropo módulo 5. Cada vecino nuevo se compara con las
clases ya conocidas con una prueba de isometría **exacta** de PARI (`qfisom`, con `qfauto` para
|Aut|). Los vecinos al azar encuentran pronto las clases con grupo pequeño, que pesan mucho en la
masa, pero tardan en llegar a las de grupo enorme. Para esas usamos dos trucos:

1. **Vecinos que conservan raíces**: se escoge el vector isótropo ortogonal a un trozo del sistema
   de raíces, y así el vecino conserva ese trozo.
2. **Sumas directas**: si E6 ⊕ N o D4 ⊕ N están en el género, N está en un género más pequeño, que
   se enumera en segundos.

La masa dice cuánto falta en cada momento. Por ejemplo, cuando faltaba exactamente
1/17836277760 = 1/(1152 · 15482880), la segunda clase del género de rango 10 de E6 ⊕ A2² tenía
|Aut| = 15482880. D4 ⊕ esa clase era la clase que faltaba.

## 2. R320–R321: el género de E6 ⊕ A2² ⊕ D4 y la forma 1⁻¹¹2¹³3¹6¹

**Qué pedía la forma** (core-11, R314). Los autovalores de g aparecen a = (4, 14, 2, 1) veces. El
bloque rígido B2 tiene rango 14, y los pegados posibles (R252) son (x, z) = (2, 3) y (4, 3), con
índice de Gauss k₂ = 4 en la parte 𝔽₂.

* Con x = 2, B2 es par, positiva, de det 2²·3³ = 108, con discriminante 𝔽₂² (par, índice 4) ⊕ 𝔽₃³
  (índice 2). Ese es el género de E6 ⊕ A2 ⊕ A2 ⊕ D4.
* Con x = 4, la parte 𝔽₂⁴ par de índice 4 es «plano hiperbólico ⊕ plano anisótropo». El plano
  hiperbólico tiene un vector isótropo, y al añadirlo sale una sobre-red par de det 108 del mismo
  género. Así B2 es una subred de índice 2 de una clase de ese género.

**El género tiene 46 clases.** La masa es 3,1050516816826913… × 10⁻⁶. La suma de 1/|Aut| de las 46
clases es exactamente 28197637/9081213419520, que coincide con la masa hasta 10⁻³⁰. Las clases van
desde |Aut| = 921600 (sistema de raíces A1² A4²) hasta 3,9 × 10¹² (sistema D11). Todas tienen
raíces: entre 36 y 252.

**Por qué ninguna subred de índice 2 sirve.** Una subred de índice 2 es {x : x·c par} para algún c.
Para que no tenga raíces, toda raíz r tiene que cumplir r·c impar. Pero si r₁ y r₂ son raíces con
r₁·r₂ = −1 (un A2), entonces r₁ + r₂ también es raíz y (r₁ + r₂)·c = r₁·c + r₂·c sería par. Las 46
clases contienen un A2, así que ninguna subred de índice 2 se queda sin raíces.

**Conclusión** (R321): 1⁻¹¹2¹³3¹6¹ no tiene modelo sin raíces en D = 4 con el giro del T⁴. Era la
reducción que core-11 no pudo terminar en 8 minutos. Con la masa y los dos trucos, se cierra en
unos 40 minutos de CPU.

Confianza: **comprobado por código** (`test_r320_*`, `test_r321_*`). Las pruebas no usan PARI:
comprueban que las 46 redes están en el género, que la suma de 1/|Aut| (con los |Aut| guardados)
da la masa, y las raíces. Que las 46 son distintas lo dio `qfisom` en el cálculo de borrador. Si
dos fueran la misma, la suma se pasaría de la masa. La fórmula de masa es literatura, comprobada en
nueve géneros conocidos.

## 3. R322: 1⁻⁵2¹⁰3⁻¹6² se reduce al pegado

Aquí a = (6, 12, 1, 2). B2 tiene rango 12 y los pegados posibles son (x, z) = (2, 4), (4, 4), (6, 2)
y (6, 4), todos con k₂ = 0 (R252).

**La reducción exacta.** La parte 𝔽₂^x par de índice 0 es una suma de planos hiperbólicos. Tiene
un subespacio isótropo I de dimensión x/2 con I^⊥ = I, y la sobre-red M = B2 + I es par con det
impar: 81 si z = 4, 9 si z = 2. Al revés, dada M, las B2 posibles son exactamente

> B2 = {x ∈ M : x·c par para todo c de C},

con C ⊂ M/2M un subespacio de dimensión k = x/2 **totalmente singular**: c·c ≡ 0 (mod 4) y
c·c′ par. Ser elemental pide c·c′ par, y ser par pide c·c ≡ 0 (mod 4). B2 no tiene raíces si y solo
si ninguna raíz de M es ortogonal (módulo 2) a todo C. El programa recorre todos los C con k ≤ 3.
Lo comprobamos con fuerza bruta en A2⁴ (648 pares, el mismo número).

**Los géneros**, completos por la masa:

| género | clases (sistema de raíces) | B2 sin raíces |
|---|---|---|
| E6 ⊕ A2³ (det 81, 𝔽₃⁴ de índice 4) | A5D4, A8, A2⁶ con pegado, A2D7, A2³E6, E7 | k = 1: ninguna. k = 2: sí, en la clase A2⁶ (23328 pares). k = 3: sí, en A5D4, A2⁶ y A2D7 |
| E6 ⊕ E6 (det 9, 𝔽₃² de índice 4) | E6², A2²E8, D10 | k = 3: ninguna |

* (x, z) = (2, 4) y (6, 2) **no** dan B2 sin raíces.
* (x, z) = (4, 4) **sí**. Ejemplo comprobado: rango 12, det 1296, mínimo 4 con 546 vectores de
  norma 4, discriminante 𝔽₂⁴ (par, índice 0) ⊕ 𝔽₃⁴ (índice 4).
* (x, z) = (6, 4) también.

Así que la forma **sigue abierta**. Ya no la mata el bloque rígido B2. Para decidirla hay que
construir el pegado completo de B2 con B1 (por 𝔽₂^x), B3 (rango 2) y B6 (por 𝔽₃^z), con g de
orden 6, como hace `core_nine.build`.

Confianza: **comprobado por código** (`test_r322_*`). La búsqueda con k = 3 (unos 30 s por clase) se
hizo en borrador. La prueba repite k = 1 en las seis clases y k = 2 en la clase A2⁶.

**Tabla de D = 4 (giro del T⁴)**: 11 construidas, 8 excluidas y 4 abiertas: 1⁻⁵2¹⁰3⁻¹6² (ahora
reducida al pegado), 1⁻⁴2⁵3⁴6¹, 1⁻⁷2²3⁵6² y 1⁻¹2⁻¹3³6³. En las tres últimas, lo que falta es un
bloque B3 de Eisenstein (una red con una rotación de orden 3 sin puntos fijos) sin raíces, de
rango 10, 14 y 12. Eso pide enumerar géneros hermíticos sobre ℤ[ω], que no hemos hecho. Las dos de
Z6-II siguen sin tocar.

## 4. R323: los pares con el mismo espectro

En core-11 (R312) dos pares de modelos daban el mismo espectro sin masa en 4D:

| par | modelos | rangos de B1, B2, B3, B6 |
|---|---|---|
| (3, 76) | 1⁷2⁻⁵3⁻⁵6⁷ y 1⁻²2⁴3⁻²6⁴ | 4, 2, 4, 14 y 4, 8, 4, 8 |
| (5, 252) | 1⁴2¹3⁻⁴6⁵ y 1¹³2⁻⁸3⁻⁷6⁸ | 6, 6, 2, 10 y 6, 0, 2, 16 |

**No son el mismo dato de orbifold.** El polinomio característico de g sobre la red de Narain
(rango 28) es distinto en cada par. Un cambio de base de la red no cambia ese polinomio, y los
únicos generadores de ⟨g⟩ son g y g⁻¹, que tienen el mismo polinomio. Así que ninguna isometría de
la red lleva un orbifold al otro. Los bloques rígidos tienen incluso rangos distintos.

**Pero coinciden en todo lo protegido que hemos medido:**

* **La red invariante B1 es la misma.** En (3, 76) los dos géneros coinciden (rango 4, signatura
  (2, 2), det 36, 𝔽₂² de índice 4 ⊕ 𝔽₃² de índice 4). En (5, 252) también (rango 6, signatura
  (4, 2), det 3). Una red indefinida con rango ≥ 2 + (número de generadores del discriminante) es
  única en su género (Nikulin 1980, 1.13.3; literatura). Así B1 = A2(−1) ⊕ A2(2) en el primer par
  y B1 = U ⊕ U ⊕ A2 en el segundo. B1 fija el espacio de módulos vectoriales y su retícula de
  cargas.
* **Los vectores sin masa en puntos especiales** son los mismos. Un vector del sector sin torcer
  sale de p = p₁ + p_rig, con p₁ en B1 y p_rig en los bloques rígidos, y se vuelve sin masa donde
  la parte derecha de p₁ se anula, si p² = 2. Contamos los pares (clase de p₁, p_rig²) con
  p_rig² < 2:
  * en (3, 76), los dos modelos dan {(0, 0): 1, (2/3, 4/3): 12, (1, 1): 6};
  * en (5, 252), los dos dan {(0, 0): 1, (2/3, 4/3): 6}.

  Otros modelos dan otra cosa: R220 da {(0, 0): 1, (1, 1): 6} y 1⁵2⁻⁴3¹6⁴ da
  {(0, 0): 1, (2/3, 4/3): 78}. Así que el invariante sí separa modelos, pero no estos pares.
* Los **estados masivos** del sector sin torcer sí difieren (con p_rig² = 4 hay 18 frente a 72 en
  el primer par). Pero no son un invariante: los sectores torcidos se mezclan con ellos al moverse
  por los módulos de hipermultipletes.

**Una lectura física del par (5, 252)** (*argumento físico*, no comprobado). B1 = U ⊕ U ⊕ A2
contiene U ⊕ U, así que los dos modelos se descompactifican a 6D. En ese límite, las raíces de A2
dan SU(3), y los 6 vectores con p₁² = 2/3 son las raíces cortas que lo amplían a G2. El conteo
n_H − n_V = 244 = 273 − 29 es el de la anomalía gravitatoria en 6D con un tensor. Los dos modelos
tendrían el mismo límite de 6D. Es una pista de que podrían ser la misma familia.

**Qué haría falta para decidir.** Comparar el índice supersimétrico nuevo, Z_new = Σ_λ Θ_λ Φ_λ(τ),
con las funciones Φ_λ de todos los sectores y todas las clases λ del discriminante de B1. Como Φ es
una forma modular vectorial de peso −2, la determina su parte polar. Si las partes polares
coinciden, ningún umbral a un lazo distingue los pares. Esto queda como siguiente paso.

Confianza: **comprobado por código** para los polinomios, los géneros de B1 y los datos de realce
(`test_r323_*`). La unicidad de B1 en su género es literatura. La equivalencia de los pares es una
**idea por comprobar**.

## 5. Qué es conocido y qué es nuestro

**Conocido (literatura):** la fórmula de masa (Conway y Sloane, Proc. R. Soc. A 419 (1988) 259; no
releído); los vecinos de Kneser; la unicidad en el género de redes indefinidas (Nikulin 1980,
1.13.3; no releído); PARI/GP (`qfisom`, `qfauto`, `qfrep`).

**Nuestro** (sin búsqueda en la literatura): la normalización de la fórmula fijada con nueve
géneros; las clasificaciones de los géneros de det 108 (rango 14), 81 y 9 (rango 12), 27 (rango 10)
y 108 (rango 6); la exclusión R321; la reducción exacta de R322 a subespacios totalmente singulares;
los invariantes de los pares.

## Siguiente paso

1. **1⁻⁵2¹⁰3⁻¹6²**: pegar el B2 sin raíces de det 1296 (o los de det 5184) con B1, B3 y B6 con la
   maquinaria de `core_nine.build`.
2. **Bloques B3 de Eisenstein** (rangos 10, 12 y 14) para las otras tres formas: enumerar géneros
   hermíticos sobre ℤ[ω] con la masa.
3. **Los pares**: comparar las partes polares del índice supersimétrico nuevo.

---

# R340–R343 · Extensión de 6A por flujo espectral

Registros R340–R343. Mismo autor y fecha. Pregunta del propietario (vía el agente padre): **¿una
extensión consistente del bloque 6A de 6D obliga a los ángulos de Z6-II?** Código en la segunda
parte de [`core_thirteen.py`](../src/strings4d/core_thirteen.py). Las pruebas `test_r340_*` a
`test_r342_*` están en el mismo archivo de pruebas. Los espectros de compactificaciones T²/Z_k los
calcula otra línea (core-15), así que aquí no hay tablas de espectro.

## Respuesta corta

**No.** Las condiciones pedidas dejan exactamente **dos** ángulos posibles, Z6-I y Z6-II, y el
bloque 6A vive sin raíces con **los dos**.

1. **Lado derecho** (R340). Pedimos orden 6, una fase sobre el operador de flujo espectral (h
   conserva U(1)_R, así que es una rotación de U(3)) y exactamente 4 supercargas. Salen solo
   Z6-I = (1, 1, −2)/6 y Z6-II = (1, 2, −3)/6, salvo permutación e inversión. Da igual que la
   realización sea geométrica o asimétrica: solo cuentan los autovalores. Los dos admiten el corte
   «toro con dz → e^{2πi/6} dz más K3 con la fase inversa»:
   * Z6-II: 1/6 | (1/3, −1/2), y es el único corte posible.
   * Z6-I: 1/6 | (1/6, −1/3), y hay dos (cualquiera de los dos planos de 1/6 puede ser el toro).
2. **Con el bloque izquierdo 6A** (R341). Z6-II ya estaba construido (R302). **Nuevo: 6A × Z6-I
   también existe sin raíces en D = 4.** Cumple el ajuste de niveles en todos los sectores,
   degeneraciones NSV enteras (1, 3, 2, 3, 1) y λ·g³λ par.
3. **La extensión en sentido de grupo** (R342). Si la extensión es literal, es decir el grupo
   ⟨g_6A, h⟩ con g_6A = (1/6, −1/6, 0) de 6D, el grupo puntual derecho es **el mismo** para todo
   h admisible: todos los v de (ℤ/6)³ con suma 0, un ℤ6 × ℤ6. Contiene elementos de tipo Z6-I y
   de tipo Z6-II, así que tampoco elige ángulos. Además, en el punto de Gepner un h solo derecho
   no puede girar 1/6 ni 1/2 un plano pegado a la izquierda: ese giro actúa como −1 sobre el
   pegado 𝔽₃. Así que h tiene que actuar también a la izquierda.
4. **Censo Z6-I** (R342). En D = 4 se realizan 7 formas (5 con P1, entre ellas 6A), 7 quedan
   excluidas por empaquetamiento y 9 abiertas. Con Z6-II: 18, 3 y 2.
5. **Lo que sí distinguiría** (R343). Con Z6-II, el bloque c = 3 queda determinado sin
   ambigüedad: es el único plano de ángulo ±1/6. Con Z6-I hay dos elecciones. Pedir que el corte
   K3 + toro sea único equivale a pedir que los tres planos tengan órdenes distintos (6, 3, 2).
   Eso es la hipótesis «un plano por peso» con otro nombre. **No hemos derivado Z6-II sin
   suponerla.**

| Registro | Contenido | Confianza |
|---|---|---|
| R340 | Giros derechos de orden 6 con N = 1 exacto y fase sobre el flujo espectral: solo Z6-I y Z6-II. Los dos admiten el corte toro (1/6) + K3 (fase −1/6); el corte es único solo en Z6-II | comprobado por código (enumeración exacta) |
| R341 | 6A × Z6-I existe sin raíces en D = 4 (D = 1, 3, 2, 3, 1); 6A × Z6-II también (R302) | comprobado por código |
| R342 | ⟨g_6A, h⟩ es el mismo ℤ6 × ℤ6 para todo h; un h solo derecho en el punto de Gepner tiene orden 3 en los planos pegados; censo Z6-I 7 / 7 / 9 | comprobado por código + argumento físico (pegado en Gepner) |
| R343 | Las condiciones pedidas no obligan a Z6-II. Lo hace la unicidad del corte K3 + toro, que equivale a «un plano por peso» | deducción a partir de R340–R342 |

## 1. Lo básico

**El flujo espectral.** En una teoría de cuerdas con supersimetría, la parte interna derecha tiene
una simetría U(1)_R. El operador de flujo espectral es el estado que corresponde a la forma
holomorfa Ω: Ω_K3 (una 2-forma) en la K3 de 6D, y Ω₃ = Ω_K3 ∧ dz al añadir un toro T² de
coordenada z. **Una supersimetría de 4D sobrevive si Ω₃ no cambia.** Por eso, si el toro gira
dz → e^{2πi/6} dz, la K3 tiene que dar a Ω_K3 la fase inversa e^{−2πi/6}.

**Ángulos.** Una rotación de tres planos se escribe v = (v₁, v₂, v₃): cada plano gira 2π v_j.
Sobre Ω₃ la fase es e^{2πi(v₁ + v₂ + v₃)}, así que hace falta v₁ + v₂ + v₃ = 0 (módulo 1). Las
supercargas de 4D son espinores con pesos s = (±½, ±½, ±½), cuatro por quiralidad. Uno sobrevive
si s·v es entero, y cada uno que sobrevive son 4 supercargas reales.

**Ejemplo, Z6-II**: v = (1/6, 1/3, −1/2). Sobrevive s = (½, ½, ½), porque s·v = 0. Con
s = (½, −½, −½), s·v = (1/6 − 1/3 + 1/2)/2 = 1/6, no entero. Así que solo hay un espinor: 4
supercargas, N = 1. La K3 son los planos 2 y 3, y 1/3 − 1/2 = −1/6 es la fase inversa del toro.
El modelo 6A de 6D, en cambio, gira (1/6, −1/6, 0): conserva dos espinores (8 supercargas, N = 2).

## 2. R340: solo hay dos ángulos

El programa recorre los 6³ = 216 vectores v con v_j ∈ {0, 1/6, …, 5/6} y se queda con los de
orden exactamente 6 que conservan exactamente 4 supercargas (con el levantamiento de suma 0). Salen
dos clases, salvo permutar planos y cambiar v por −v:

* **Z6-I** = (1/6, 1/6, −1/3);
* **Z6-II** = (1/6, 1/3, −1/2).

Esto vale para cualquier realización, geométrica o asimétrica. Que h dé una fase sobre el flujo
espectral obliga a conservar U(1)_R, es decir a vivir en U(3). Una acción en U(3) de orden 6 está
fijada por sus tres ángulos. Las traslaciones derechas no añaden nada: si la rotación no tiene
vectores fijos, rotación × traslación es conjugada a la rotación (R316).

**El corte K3 + toro.** Un plano puede ser el toro si su ángulo es ±1/6 y los otros dos dan la
fase inversa de orden 6:

* en Z6-II, solo el plano de 1/6 (K3 = (1/3, −1/2));
* en Z6-I, cualquiera de los dos planos de 1/6 (K3 = (1/6, −1/3)).

Confianza: **comprobado por código** (`test_r340_*`), enumeración exacta con fracciones.

## 3. R341: el bloque 6A vive con los dos

Recordatorio: 6A = 1²2²3²6² tiene autovalores 1, −1, ω, ζ₆ con multiplicidades a = (8, 4, 4, 2).
Con Z6-I en D = 4, los bloques tienen signaturas:

* B1 = (6, 0) y B2 = (4, 0), los dos rígidos (sin parte derecha);
* B3 = (8, 2), que lleva el plano de −1/3;
* B6 = (4, 4), que lleva los dos planos de 1/6.

Con Z6-II, B2 = (4, 2) lleva el plano de 1/2. La búsqueda en biblioteca de `core_nine` (ampliada
con el giro Z6-I) encuentra un modelo sin raíces:

* B1 = A2(2) ⊕ D4(3), B2 = A2(2)²;
* B3 = A2 ⊕ A2(−1) ⊕ A2(2)³, B6 = A2(−2)² ⊕ D4.

Pasa todas las comprobaciones de R253: la red es par y autodual, el polinomio característico es
el izquierdo (6A) por el derecho (Φ₃ Φ₆²), hay ajuste de niveles del vacío y de los momentos en
todos los sectores, las degeneraciones NSV son enteras, D = (1, 3, 2, 3, 1), y λ·g³λ es par.
Las dos partes rígidas (B1 y B2) no tienen raíces.

Así que **las condiciones de consistencia que sabemos comprobar no separan Z6-I de Z6-II**.
También las cumple 6A × Z6-I.

Confianza: **comprobado por código** (`test_r341_*`). La invariancia modular completa en los
sectores mixtos queda cubierta como en R253: ajuste de niveles en todos los sectores θ^k,
degeneraciones NSV enteras y la condición de Vafa λ·g³λ par.

## 4. R342: la extensión como grupo, el punto de Gepner y el censo Z6-I

**Si «extender» quiere decir añadir un h que conmuta con g_6A**, el orbifold de 4D es por el
grupo ⟨g_6A, h⟩. La parte derecha de g_6A es (1/6, −1/6, 0). Dos elecciones de h que difieran en
una potencia de g_6A dan el mismo grupo, y todos los h admisibles (tipo Z6-I, tipo Z6-II, o el de
N = 2 (0, −1/6, 1/6)) difieren así. El grupo es siempre

> {v ∈ ((1/6)ℤ/ℤ)³ : v₁ + v₂ + v₃ = 0} ≅ ℤ6 × ℤ6 (36 elementos),

que contiene elementos de los dos tipos. El grupo no elige ángulos. Que ese orbifold ℤ6 × ℤ6 sea
consistente no lo hemos comprobado.

**En el punto de Gepner** (R318), cada plano derecho es un A2(−1), pegado a la izquierda por su
grupo discriminante A2*/A2 ≅ 𝔽₃. Un h que solo actúa a la derecha (trivial a la izquierda) tiene
que dejar fijo ese pegado. Medimos la acción de los giros de A2 sobre 𝔽₃:

* 1/3 actúa como +1;
* 1/6 y 1/2 actúan como −1.

Así que **un h solo derecho tiene orden 3** en los planos pegados. Un h de orden 6 tiene que
actuar también sobre la red izquierda, y eso es lo que hacen los modelos 6A × Z6-I y 6A × Z6-II:
un solo generador con parte izquierda 6A.

**Censo Z6-I** (D = 4, las 23 formas con ajuste de niveles del vacío; son las mismas 23 que con
Z6-II y con T⁴, porque las energías derechas son siempre múltiplos de 1/6):

| giro | construidas | excluidas por empaquetamiento | abiertas |
|---|---|---|---|
| Z6-I | 7 (5 con P1: 1⁻¹2⁸3³, 6A, 1¹2⁷3⁻³6³, 1⁴2¹3⁻⁴6⁵, 1⁷2⁻⁵3⁻⁵6⁷) | 7 | 9 |
| Z6-II | 18 | 3 | 2 |

Con Z6-I hay más formas excluidas porque B2 es rígido (no lleva plano derecho), y un bloque rígido
grande necesita det grande para no tener raíces. Es una diferencia de «tamaño» entre las dos
familias, no una inconsistencia de Z6-I. Las 9 abiertas son búsquedas de biblioteca sin éxito, no
exclusiones.

Confianza: **comprobado por código** (`test_r342_*`). El grupo y la acción sobre 𝔽₃ son exactos;
el censo comprueba el filtro rígido y guarda las construcciones. Que el pegado de Gepner obligue a
fijar 𝔽₃ es un **argumento físico** (un h trivial a la izquierda fija los vectores pegados módulo
la red derecha).

## 5. R343: qué haría falta para obligar a Z6-II

**La condición de índice quiral no ayuda, por ahora.** En un punto genérico, el espectro de
6A × Z6-II es vectorial: índice quiral cero bajo U(1)⁶ (R317). El argumento de R317, que la
isometría −1 conmuta con g, se aplicaría igual a Z6-I. Así que «índice quiral no nulo» no se
cumple en el punto genérico para ninguno de los dos. Solo puede aparecer en puntos de simetría
ampliada (Gepner, R319), donde el cálculo de los sectores torcidos está abierto. No hemos
calculado el espectro de 6A × Z6-I: eso le toca a la línea de espectros.

**La única diferencia estructural que encontramos** es la unicidad del corte. En Z6-II, el
bloque c = 3 (el toro) es el único plano con ángulo ±1/6, así que la descomposición «K3 de 6D +
toro» queda fijada por el propio giro. En Z6-I hay dos planos con 1/6 y la descomposición es
ambigua. Si se exige que la extensión determine su propio toro, sale Z6-II. Pero esa exigencia
equivale a que los tres planos tengan órdenes distintos (6, 3 y 2), que es la hipótesis «un plano
por peso» de R304–R305. Así que **no hemos derivado Z6-II sin esa hipótesis.**

**Sobre el bloque c = 3.** Añadir un bloque de c = 3 ya es elegir D = 4. La carga central interna
derecha pasa de 6 (D = 6) a 9 (D = 4), y con ello se eligen los dos planos transversos que se
compactan. Para que el bloque saliera solo haría falta un principio que pidiera una fase de orden
6 sobre Ω, y no solo sobre Ω_K3. En D = 6 eso es imposible: con dos planos y suma 0, ninguna
rotación con N = 1 de 6D tiene esa fase sobre Ω_K3, porque N = (1, 0) en 6D pide que Ω_K3 sea
invariante. Esta parte es **argumento físico**, no un teorema del repositorio.

## Siguiente paso (extensión)

1. Espectro de 6A × Z6-I (genérico y en Gepner) con la maquinaria de core-12, para comparar el
   índice quiral con el de 6A × Z6-II.
2. Comprobar la consistencia del orbifold ℤ6 × ℤ6 = ⟨g_6A, h⟩ (sectores mixtos, torsión discreta).
3. Buscar una condición física que haga único el corte K3 + toro sin suponer «un plano por peso».

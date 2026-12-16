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

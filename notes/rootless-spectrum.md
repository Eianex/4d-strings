# R195–R198 · Espectro completo del modelo 6A sin raíces: 4D N = 2 y su padre en 6D con SO(8)₃

Registros R195–R198. Autor `opus-5.5-high`, 16 de diciembre de 2026. Completa R189 de
[rootless-6a.md](rootless-6a.md), que dejó sin proyectar los sectores θ², θ³ y θ⁴ del modelo de
R188. Solo usamos los primos 2 y 3. El código está en
[`src/strings4d/rootless_spectrum.py`](../src/strings4d/rootless_spectrum.py) y las pruebas en
[`tests/test_rootless_spectrum.py`](../tests/test_rootless_spectrum.py) (6 pruebas, unos 8 s).

## Resumen para quien tenga prisa

| Registro | Contenido | Confianza |
|---|---|---|
| R195 | Proyección completa en 4D, en un punto genérico: **n_V = 7** (U(1)⁶ izquierdo + S) y **n_H = 32** = 2 (sin torcer) + 4 (θ, θ⁵) + 14 (θ², θ⁴) + 12 (θ³). Todas las multiplicidades son enteras, bosones = fermiones en cada traza, y las trazas no dependen del camino S, T usado | comprobado por código |
| R196 | La parte invariante G1 = D4 ⊕ U(3)² es isomorfa a U ⊕ U ⊕ D4(3). El modelo es un modelo de 6D en T²: la red Γ^{20,4} con G1 sustituido por D4(3) es par, autodual, de signatura (20, 4) | comprobado por código + literatura (Nikulin) |
| R197 | En 6D (supersimetría (1, 0), un tensor): grupo gauge **SO(8) de nivel 3** (las 72 raíces rígidas forman 24 órbitas de 3 con fase trivial), **n_V = 28**, **n_H = 272** = 32 neutros + 10 × (8v + 8s + 8c). **n_H − n_V + 29 n_T = 272 − 28 + 29 = 273**: la anomalía gravitatoria se cancela. También se anula el término irreducible tr F⁴ y las condiciones de factorización tienen solución entera | comprobado por código; convenciones de KMT: literatura |
| R198 | No coincide con FHSV (n_V = 11, n_H = 12), ni con R172 (n_V = 219, n_H = 460), ni con los CHL N = 2 (que llevan desplazamiento en T² y no tienen U ⊕ U invariante sin desplazar). Parece nuevo, pero **no** hemos revisado tablas sistemáticas | idea por comprobar |

**En una frase.** El modelo de R188 es consistente hasta el final: en 4D da un espectro N = 2
pequeño (7 vectoriales y 32 hipermultipletes), y viene de un modelo de 6D con SO(8) de nivel 3 cuya
anomalía gravitatoria se cancela exactamente.

## 1. Lo básico: cómo se proyecta un sector torcido

**La traza Z(k, l).** En el sector torcido por g^k, Z(k, l) = Tr g^l q^{L₀} q̄^{L̄₀} suma los estados
pesados con su fase bajo g^l (q = e^{2πiτ}). Los estados que sobreviven son los invariantes bajo g, y
su número a cada nivel es la media (1/6) Σ_{l=0}^{5} Z(k, l). Para los estados sin masa basta el
coeficiente de q⁰ q̄⁰.

**De dónde salen las fases.** Z(0, l), el sector sin torcer, se calcula directamente. Los demás se
obtienen por transformaciones modulares (Vafa, prescripción estándar):

* T (τ → τ + 1) lleva Z(k, l) a Z(k, k + l), porque g^k actúa en el sector k como e^{2πi(L₀ − L̄₀)};
* S (τ → −1/τ) lleva Z(k, l) a Z(l, −k).

Por ejemplo, Z(0, 1) →S→ Z(1, 0) →T³→ Z(1, 3) →S→ Z(3, 5) →T→ Z(3, 2) →S→ Z(2, 3).

**Las piezas.** Cada dirección que g gira es un bosón complejo con fase e^{2πiθ}. En el sector
(k, l) aporta η/ϑ[½ + kθ, ½ + lθ]. Aquí ϑ[a, b] = Σ_n q^{(n+a)²/2} e^{2πi(n+a)b} es la función theta
con características, y η = q^{1/24} ∏(1 − qⁿ) es la eta de Dedekind. Las reglas exactas son
ϑ[a, b](τ + 1) = e^{−πia(a+1)} ϑ[a, a + b + ½](τ) y ϑ[a, b](−1/τ) = √(−iτ) e^{2πiab} ϑ[b, −a](τ).
Los cuatro fermiones derechos complejos llevan el giro v = (0, 1/6, −1/6, 0) y se suman sobre las
estructuras de espín. La parte invariante (la red G1) da sumas theta sobre las clases G1 + γ, que se
transforman con la representación de Weil del grupo discriminante de G1 (324 elementos). Con
mcd(k, l) = 1, que es el caso de todas las trazas que hacen falta, ningún otro momento queda fijo.

**Contar hipermultipletes.** En los sectores torcidos la parte derecha sin masa son 2 estados
bosónicos de NS con la misma fase. Un estado izquierdo de θ^k, junto con su conjugado en θ^{6−k},
da 4 escalares reales, es decir 1 hipermultiplete. θ³ es su propio conjugado, así que ahí cada
4 estados bosónicos invariantes forman un hipermultiplete.

## 2. R195: el espectro en 4D

**Trazas sin masa** (coeficiente q⁰ q̄⁰, parte NS; la parte R da exactamente lo opuesto, como pide
N = 2; `test_massless_traces_4d_and_supersymmetry`):

| traza | Z(0,1) | Z(1,0) = Z(1,3) | Z(3,1) = Z(3,5) = Z(3,2) | Z(2,3) |
|---|---|---|---|---|
| valor | 12 | 8 | 8 | −4 |

Z(0, 1) = 12 es una comprobación: la traza de g sobre los 24 osciladores izquierdos es m₁ = 2, y
sobre los 8 ψ derechos es 6 (2 · 6 = 12).

**Proyección, sector a sector.** N₀ es el número total de estados sin masa (izquierdos × 2 derechos):

* **θ, θ⁵:** 4 estados izquierdos (2 osciladores α_{−1/6} × degeneración 2). Todas las Z(1, l) son
  imágenes por T de Z(1, 0) y valen lo mismo, así que todo sobrevive: **4 hipermultipletes**.
* **θ², θ⁴:** N₀ = 30 · 2 = 60. Las trazas con l par valen N₀ (T), y las de l impar valen
  Z(2, 3) = −4. Invariantes: (60 − 4)/2 = 28 estados bosónicos, es decir 14 izquierdos:
  **14 hipermultipletes**. De los 24 momentos rígidos (raíces de D4 divididas por 3) sobrevive la
  mitad, 12 (g³ los cambia de signo). De los 6 osciladores α_{−1/3} sobreviven 2: los de la parte
  Φ₆, que tienen g³ = −1, porque el vacío torcido y la parte derecha juntos llevan fase −1 bajo g³.
* **θ³:** N₀ = 64 · 2 = 128. Las trazas son Z(3, 0) = Z(3, 3) = 128 y las otras cuatro valen 8.
  Invariantes: (1/6)(2 · 128 + 4 · 8) = 48 estados bosónicos: **12 hipermultipletes**. Comprobación
  de enteros: los autovalores e^{2πij/6} aparecen 48, 0, 40, 0, 40, 0 veces (j = 0, …, 5), y
  48 + 40 + 40 = 128.

**Resultado** (punto genérico de los módulos):

| | sin torcer | θ ⊕ θ⁵ | θ² ⊕ θ⁴ | θ³ | total |
|---|---|---|---|---|---|
| multipletes vectoriales | 6 + S = 7 | 0 | 0 | 0 | **7** |
| hipermultipletes | 2 | 4 | 14 | 12 | **32** |

Grupo gauge U(1)⁸ contando el gravifotón. Los sectores torcidos no pueden dar vectores, porque su
parte derecha está siempre girada.

**Cómo sabemos que las fases están bien** (`test_traces_do_not_depend_on_the_modular_word`):

* cada traza se ha calculado con varios caminos distintos de S y T (por ejemplo STTTS, StttS y
  StSTTS para Z(3, 5)), y todas las series coinciden término a término, en todas las clases de G1,
  hasta el orden comprobado (diferencia < 10⁻⁸);
* T deja invariante Z(0, 1);
* en cada traza la parte NS y la R se cancelan en el nivel sin masa;
* todas las multiplicidades salen enteras;
* y, sobre todo, la anomalía de 6D (R197).

## 3. R196: la parte invariante contiene U ⊕ U

G1 = D4 ⊕ U(3) ⊕ U(3) tiene signatura (6, 2) y grupo discriminante ℤ₂² ⊕ ℤ₃⁴ (orden 324).
U ⊕ U ⊕ D4(3) tiene la misma signatura y un grupo discriminante con el mismo número de elementos
para cada valor de la forma cuadrática: 33, 72, 24, 99, 24 y 72 para q = 0, 1/3, 2/3, 1, 4/3 y 5/3
(`test_g1_contains_two_hyperbolic_planes`). Para formas p-elementales de este tamaño, esos conteos
fijan la forma. Como el rango es 8 ≥ 2 + ℓ = 6, el teorema de unicidad de Nikulin (Math. USSR Izv.
14 (1980) 103, 1.13.3; literatura, no releído) da G1 ≅ U ⊕ U ⊕ D4(3). Por 1.14.2 (sobreyectividad
sobre el grupo discriminante), el pegado se puede elegir igual. Así que Γ^{22,6} = Γ^{20,4} ⊕ U ⊕ U
de forma compatible con g, donde Γ^{20,4} es la red de R188 con el bloque G1 cambiado por D4(3).
El código construye esa red directamente: es par, autodual y de signatura (20, 4), y g la conserva
(`test_6d_lattice_and_enhanced_so8`).

**Consecuencia:** el modelo de 4D es un modelo de 6D compactificado en T². La dimensión máxima es
**D = 6** (en 6D la parte invariante D4(3) es definida positiva y no queda ningún U).

## 4. R197: el modelo de 6D y su anomalía

En 6D la parte invariante D4(3) es rígida: no tiene módulos. Aparecen estados sin masa nuevos.

**Vectores.** La parte izquierda rígida sin torcer, Γ ∩ (autovalores Φ₁, Φ₂ y Φ₃), tiene rango 16 y
**72 raíces**. g las agrupa en 24 órbitas de 3, y con el levantamiento estándar (que construimos con
un cociclo explícito y comprobamos que es trivial sobre Γ^g) g³ actúa con fase +1 en cada órbita.
Cada órbita da una corriente invariante. Sus cargas bajo las 4 corrientes de D4(3) son 24 vectores de
norma 2/3 que forman el sistema de raíces D4. Norma 2/3 = 2/k significa **nivel k = 3**. Grupo gauge:
**SO(8) de nivel 3**, n_V = 4 + 24 = 28. Las órbitas de 3 dan autovalores 1, ω, ω², y ω no casa con las
fases e^{±2πi/6} de la derecha, así que no dan hipermultipletes.

**Hipermultipletes** (momentos rígidos contados con `short_with_charge`, trazas con las mismas
palabras S, T usando la representación de Weil de D4(3)):

| sector | estados izquierdos sin masa | trazas | hipermultipletes | neutros + cargados |
|---|---|---|---|---|
| sin torcer | 2 osciladores Φ₆ | — | 2 | 2 + 0 |
| θ ⊕ θ⁵ | (2 + 24 momentos de norma 1/3) × 2 = 52 | Z(1,0) = 104 | 52 | 4 + 48 |
| θ² ⊕ θ⁴ | 6 + 240 momentos de norma 2/3 = 246 | Z(2,0) = 492, Z(2,3) = −52 | 110 | 14 + 96 |
| θ³ | 8 × (8 + 72 momentos de norma 1) = 640 | Z(3,0) = 1280, Z(3,1) = 8 | 108 | 12 + 96 |
| **total** | | | **272** | **32 + 240** |

Los 24 momentos de θ² con carga de raíz (norma de carga 2/3) se proyectan todos: cada uno aporta
−2 a Z(2, 3) (−48 en total). Los cargados tienen todos carga de norma 1/3, es decir pesos de 8v, 8s
u 8c, y por peso hay 2 (θ) + 4 (θ²) + 4 (θ³) = 10. El contenido es **10 × (8v + 8s + 8c) + 32
singletes**.

**Anomalía.** La condición gravitatoria de 6D con un tensor es n_H − n_V + 29 n_T = 273 (Green,
Schwarz y West, Nucl. Phys. B 254 (1985) 327):

> 272 − 28 + 29 = 273. ✔

Es una comprobación fuerte de las fases: si Z(2, 3) tuviera el signo opuesto, θ² daría 136 y no
110, y el total fallaría. Además, con los valores tr F² y tr F⁴ de SO(8) y las convenciones de
Kumar, Morrison y Taylor (arXiv:1008.1062, λ = 2):

* el término irreducible se anula: B_adj − Σ x_R B_R = 0 − 10(2 − 1 − 1) = 0;
* a·b = −16 y b·b = 24, que con a = (−2, −2) en U tienen soluciones enteras b = (2, 6) o (6, 2).

Confianza: comprobado por código para los conteos; las identidades de trazas de SO(8) y las
convenciones de KMT son literatura que no hemos releído con detalle.

**Coherencia 4D ↔ 6D.** Al compactificar en T² con líneas de Wilson genéricas, SO(8) se rompe a
U(1)⁴ y los 240 hipermultipletes cargados se hacen masivos. Queda n_V = 4 + 3 (S, T, U) = 7 y n_H = 32
neutros. Es exactamente el resultado directo de R195.

## 5. R198: comparación con modelos conocidos

* **FHSV** (Ferrara, Harvey, Strominger y Vafa, arXiv:hep-th/9505162; comprobado): N = 2 con
  n_V = 11 y n_H = 12. No coincide.
* **R172** (nuestro modelo con desplazamiento): n_V = 219 y n_H = 460 en 4D, E7 × SU(2) × SU(9) en 6D.
  No coincide: allí el padre tiene raíces y aquí no.
* **CHL con N = 2** (Datta, David y Lüst, arXiv:1510.05425; Chattopadhyaya y David,
  arXiv:1611.01893; IDs comprobados, tablas no revisadas): son orbifolds de K3 × T² con un
  desplazamiento 1/N en un círculo de T². Nuestro modelo no tiene desplazamiento, y su red invariante
  contiene U ⊕ U sin desplazar, así que se descompactifica a 6D. Son construcciones distintas.
* **Dato del dual.** Si existe un dual de tipo IIA en un Calabi–Yau, tendría h^{1,1} = n_V = 7 y
  h^{2,1} = n_H − 1 = 31, es decir χ = 2(7 − 31) = −48. **No** lo hemos buscado en las listas de
  Kreuzer–Skarke: **idea por comprobar**.

**¿Es nuevo?** Que sepamos sí: un modelo de 6D con SO(8) de nivel 3, rango 4 y contenido simétrico
por trialidad 10 × (8v + 8s + 8c), obtenido de una red sin raíces. Pero no hemos revisado las
clasificaciones sistemáticas de vacíos heteróticos de 6D con niveles altos. Confianza: **idea por
comprobar**.

## 6. Lo que significa para el objetivo

* El modelo de R188 es **consistente de verdad**: invariancia modular en todos los sectores,
  multiplicidades enteras y anomalía de 6D cancelada.
* Pero **no fuerza D = 4**. Su parte invariante contiene U ⊕ U, así que el mismo g vive en 6D. Es
  la misma conclusión que R187 para CHL ℤ₆: m₁ = 2 es invariante, y D − 2 = 2 es una elección (A2).
* Detalle bonito para la intuición de 1/2, 1/3 y 1/6: en 6D los sectores θ, θ² y θ³ (vacíos −1/6,
  −1/3, −1/2) contribuyen igual por peso cargado de SO(8) (2, 4 y 4 hipermultipletes), y el SO(8)
  aparece porque la parte rígida D4(3) recupera las raíces de D4 «divididas por 3».

**Siguiente paso.** (i) Buscar en Kreuzer–Skarke un Calabi–Yau con (h^{1,1}, h^{2,1}) = (7, 31) y
grupo de Mordell–Weil o estructura de fibra K3 compatible. (ii) Comprobar con detalle la
factorización de Green–Schwarz (convenciones de KMT) y el significado de b = (2, 6) para un grupo de
nivel 3 perturbativo. (iii) Repetir la construcción con un G1 que **no** contenga U ⊕ U (por ejemplo,
con un desplazamiento CHL en el T²), para ver si así queda un modelo genuinamente 4D.

## Referencias (IDs comprobados el 16 de diciembre de 2026)

* S. Ferrara, J. A. Harvey, A. Strominger, C. Vafa, *Second-quantized mirror symmetry*,
  arXiv:hep-th/9505162.
* V. Kumar, D. R. Morrison, W. Taylor, *Global aspects of the space of 6D N = 1 supergravities*,
  arXiv:1008.1062 (JHEP 11 (2010) 118).
* Datta, David, Lüst, *Heterotic string on the CHL orbifold of K3*, arXiv:1510.05425.
* Chattopadhyaya, David, *N = 2 heterotic string compactifications on orbifolds of
  K3 × T²*, arXiv:1611.01893.
* V. V. Nikulin, Math. USSR Izv. 14 (1980) 103 (1.13.3 y 1.14.2; no releído).
* K. Narain, M. Sarmadi, C. Vafa, Nucl. Phys. B288 (1987) 551; C. Vafa, Nucl. Phys. B273 (1986)
  592 (prescripción de fases; no releídos).
* M. Green, J. Schwarz, P. West, Nucl. Phys. B254 (1985) 327 (anomalía de 6D; no releído).

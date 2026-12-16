# R118, R119, R175–R177 · Masas para los exóticos de P2, el SU(2) extra y el acoplamiento del top

Registros R118, R119, R175, R176 y R177. Continúan la línea de Astra (#130) mientras
Astra está desconectada (dirección del propietario, 15 de diciembre de 2026).
Autor `opus-5.5-high`. Issues: #301 (R118), #302 (R119), #303 (R175), #304 (R176), #305 (R177). Código: `src/strings4d/exotic_masses.py` y
`scripts/astra_line9_vacua.py`. Tests: `tests/test_astra_line9.py`. Datos:
`tests/data/r116_candidates.txt` (los 2436 registros de la etapa 2 de R116) y
`tests/data/astra_line9_p2_vacuum.json` (el vacío de P2). Sigue a
[hidden-neutral-scan.md](hidden-neutral-scan.md) (R114–R117).

## Resumen en una línea

* **R118 (numérico):** los recuentos de R116 (276 puntos, 312 lecturas, 48 puntos con
  k_Y = 5/3, 12 de ellos con la copia 0 sin desplazar) quedan fijados en un fichero de
  datos y se recalculan desde cero en un test (un subconjunto rápido; todo con
  `STRINGS4D_SLOW=1`). Corrección menor: en (s, t) = (−3, −3) hay **36 puntos** (72
  lecturas), no 72 puntos.
* **R119 (numérico, exacto):** en P2 no basta con dar vevs a singletes. Con todos los grupos
  intactos sobran estados quirales bajo el SU(2) extra (SU(2)_t), un SU(2) oculto y los dos
  SU(4) ocultos. **Para que queden exactamente 3 familias hay que romper esos cuatro grupos**;
  el SO(8) oculto puede quedarse. Las familias tienen estructura «horizontal» parcial: los Q
  son 1 + doblete de SU(2)_t; u^c y e^c son 1 + doblete del SU(2) oculto.
* **R175 (numérico):** un vacío de P2 con 33 vevs de singletes del Modelo Estándar
  (Y = 0, singletes de SO(8)): **D-plano exacto** con el término de Fayet–Iliopoulos cancelado,
  **sin fuentes F hasta grado 4** según las reglas de selección, y **todos los exóticos de
  carga fraccionaria ganan masa** (hasta grado 8). Quedan ligeros: las 3 familias, **un único
  par de Higgs** y un par vectorial extra de dobletes de quarks (cargas enteras).
* **R176 (numérico):** los 12 puntos k_Y = 5/3 con la copia 0 sin desplazar tienen la misma
  ruptura mínima obligatoria y el mismo patrón de familias que P2.
* **R177 (numérico):** sin romper nada no hay Yukawa de tipo «up» a orden 3 (ni siquiera por
  cargas); los de tipo «down» y leptón sí. En el vacío de R175 el Higgs ligero se acopla al top
  **a grado 4** (una inserción de vev).
* **Tarea R117 (s ≡ t mod 3):** no se intentó una demostración nueva en esta sesión.

## Las ideas, desde lo básico

**Par vectorial y masa.** Un estado X con carga Y y otro X̄ con la representación conjugada y
carga −Y pueden formar un término de masa m X X̄ sin romper el Modelo Estándar. En la cuerda
no hay masas «desnudas» para estados sin masa: el término aparece como X X̄ φ₁ φ₂ ⋯ φₙ, donde
las φ son campos que toman un valor de fondo (vev, ⟨φ⟩). Entonces m ∼ ⟨φ₁⟩⋯⟨φₙ⟩ / M^{n−1}
(M, la escala de cuerda). El **grado** del término es 2 + n: grado 3 es una masa sin
supresión, grado 8 es una masa suprimida por cinco potencias de ⟨φ⟩/M.

**Reglas de selección.** Un término del superpotencial W sólo puede aparecer si:

1. **es invariante gauge:** las 22 cargas de la red suman cero (cada campo lleva un vector de
   momento p de 24 componentes; la suma de las p, proyectada fuera de las raíces de los grupos
   que siguen intactos, es cero) y las representaciones no abelianas forman un singlete;
2. **conserva el «giro»:** cada campo vive en un sector g^t del orbifold Z6 (t = 0, …, 5); la
   suma de las t debe ser múltiplo de 6;
3. **conserva el momento H** (la carga R): cada campo lleva un vector r_B de tres componentes
   (una por plano complejo del espacio interno). Para términos cúbicos, Σ r_B = (1, 1, 1)
   exactamente. Para grado mayor usamos sólo las reglas que se deducen de simetrías de la red
   derecha (como en z6ii_flat, R075): la rotación de orden 3 del plano 2 da
   **Σ r_B[2] ≡ 1 (mód 3)**; la de orden 3 del bloque D4 da Σ(r_B[1]/3 − r_B[3]) ≡ 1/3
   (mód 1) si no hay campos de t = 3; la de orden 2 del bloque D4 da Σ(r_B[1] − 3 r_B[3])/2
   ≡ 0 (mód 1) si no hay campos de t = 2 ni t = 4. En este modelo hemos comprobado con
   `fibre_scalar` en qué sectores cada simetría actúa como un número:
   la del plano 2 en todos (en los modelos 6A sólo en g³), la segunda en g y g², la tercera en
   g y g³ (`test_right_symmetry_scalars_on_this_lattice`; calibración en
   `test_rules_calibration`).

«Permitido» quiere decir «no prohibido por estas reglas». No calculamos los coeficientes.

**D-planitud.** Los vevs no pueden ser arbitrarios: la energía de los términos D,
Σ_a (Σ_φ q_a(φ) |⟨φ⟩|² + ξ_a)², debe anularse. Aquí hay un U(1) anómalo, cuyo término de
Fayet–Iliopoulos ξ > 0 obliga a que algunos campos tomen vev. La condición es: existen pesos
w_φ = |⟨φ⟩|² > 0 con Σ w_φ p_φ = −λ · a (λ > 0, a el vector del U(1) anómalo, con
Tr Q_A = a·a > 0). Se resuelve con un programa lineal y se comprueba en aritmética exacta.

**F-planitud.** También deben anularse F_ψ = ∂W/∂ψ. Un término ψ φ₁⋯φₙ (ψ sin vev) o
φ₁⋯φₙ (todos con vev) permitido por las reglas da F ≠ 0. Pedimos que no haya ninguno hasta un
grado dado («F-plano hasta grado d₀»).

**Rango genérico.** Para cada clase (X, X̄) construimos la matriz de masas: la entrada (i, j)
es posible si hay algún término X_i X̄_j φ⋯ permitido de grado ≤ 8. Suponiendo coeficientes
genéricos, el número de pares que ganan masa es el **rango estructural**: el máximo número de
entradas posibles sin repetir fila ni columna (un emparejamiento máximo).

## R118 · Los recuentos de R116, reproducibles (numérico)

Los 2436 candidatos de R116 (puntos con 3 dobletes netos de quarks para algún SU(2)) y el
resultado de la búsqueda de hipercarga de la etapa 2 (`scripts/hidden_neutral_stage2.py`,
límite 20000 nudos) están en `tests/data/r116_candidates.txt`, una línea por punto.

* `test_r116_counts_from_records`: el fichero da exactamente 2436 candidatos, 276 puntos con
  hipercarga, 312 lecturas (264 con una solución, 48 con dos), k_Y ∈ {35/3 (144), 2 (72),
  3 (48), {5/3, 17/3} (48)}, 48 puntos con k_Y = 5/3 y 12 de ellos con y₀ = 0. Los (s, t) de
  los candidatos coinciden con la tabla del barrido completo de R116.
* `test_r116_records_recomputed`: tres registros recalculados desde cero con la función de
  búsqueda del script (P2, un punto con k_Y = 3 y uno sin hipercarga), unos 15 s.
* `test_r116_counts_recomputed` (`STRINGS4D_SLOW=1`, alrededor de 1 h en dos CPU compartidas):
  los 2436 registros recalculados y los mismos recuentos.

**Corrección.** La nota de R116 dice «72 en (−3, −3)». Son **36 puntos**: cada punto
(−3, −3) tiene dos lecturas (s débil y t débil), 72 lecturas. La suma por puntos es
36 + 72 + 72 + 48 + 48 = 276.

## R119 · En P2 hay que romper cuatro grupos (numérico, argumento exacto)

**El punto.** P2: copia 0 sin desplazar, copia 2 con Kac (0,0,2,0,0,1), copia 3 con
(0,1,0,0,1,1); (s, t) = (−3, 0), SU(2)_s débil. Grupo sin romper:

  SO(8) (copia 0) × [SU(2)_s × SU(3) × SU(2)_t] (copia 1) × SU(2)_h × SU(4) (copia 2)
  × SU(4)′ (copia 3) × U(1)'s.

Calculamos ahora el **espectro completo** sin masa, incluidos los estados vectoriales
(`niemeier_e6_shift.all_sectors`, unos 30 s), con el sector t y el momento r_B de cada
campo: 110 multipletes irreducibles del grupo completo.

**El argumento.** Mientras un grupo G siga intacto, un término de masa sólo puede emparejar
una representación R de G con su conjugada R̄. Así, para cada clase (R, Y) el exceso
n(R, Y) − n(R̄, −Y) no puede ganar masa con ningún vev que respete G, a ningún orden. Si
ese exceso no es exactamente «3 familias del Modelo Estándar, cada estado en una clase de su
tipo y con signo positivo», el espectro ligero nunca puede ser sólo el Modelo Estándar sin
romper algo de G.

**Con todo intacto** el exceso es (contando estados del Modelo Estándar; «2_t» es doblete de
SU(2)_t y «2_h» del SU(2) oculto):

| tipo | singlete | 2_t | 2_h | otros |
|---|---|---|---|---|
| Q (3,2)_{1/6} | 1 | 2 | – | – |
| u^c (3̄,1)_{−2/3} | 1 | – | 2 | – |
| d^c (3̄,1)_{1/3} | 1 | 4 | −2 | – |
| L (1,2)_{−1/2} | 1 | −2 | 4 | – |
| e^c (1,1)_{1} | 1 | – | 2 | – |
| exóticos | – | – | – | (1,1)_{±1/2}, (3,1)_{1/6}, (1,2)_{0}, … con carga de SU(4) o SU(4)′ |

Cada fila suma 3: es la cuenta de R116. Pero los signos negativos y los exóticos con carga
de SU(4) no pueden desaparecer con esos grupos intactos.

**Qué hay que romper (numérico, las 32 elecciones).** Para cada subconjunto B de
{SU(2)_t, SO(8), SU(2)_h, SU(4), SU(4)′} repetimos el exceso con G − B (`index_test`, con el
atajo de ramificación `excess_with_kept`, que coincide con el cálculo directo; test). Sólo dos
elecciones dan exactamente 3 familias: B = {SU(2)_t, SU(2)_h, SU(4), SU(4)′} y la misma con
SO(8). **La mínima es única: romper SU(2)_t, SU(2)_h y los dos SU(4); SO(8) puede quedarse.**

**El SU(2) extra (tarea 3).** SU(2)_t actúa como simetría de familia sobre los dobletes de
quarks: Q = 1 + 2_t (un doblete y un singlete). El SU(2)_h oculto hace lo mismo con u^c y
e^c. En d^c y L aparecen los dos SU(2) con piezas de signo opuesto. Por eso **ninguno de los
dos puede quedar intacto**: tienen que romperse en el vacío, y en el vacío de R175 se rompen.
Es una simetría horizontal sólo aproximada, rota a la escala de los vevs.

## R175 · Un vacío de P2 donde todos los exóticos ganan masa (numérico)

**Candidatos.** Con SO(8) × SU(2)_s × SU(3) intactos, los campos que pueden tomar vev sin
romper el Modelo Estándar ni SO(8) son los singletes de esos grupos con Y = 0: 123 campos
(componentes de multipletes de SU(2)_t, SU(2)_h, SU(4), SU(4)′ y singletes). Todos están en
el soporte D-plano. Entre ellos hay 89 términos invariantes permitidos de grado 3, 54 de
grado 4, 1226 de grado 5 y 2474 de grado 6.

**Con los 123 vevs a la vez** (sin pedir F-planitud) todos los pares vectoriales ganan masa
hasta grado 8: es la cota superior.

**Búsqueda.** Conjuntos aleatorios máximos de vevs sin ningún término de grado ≤ d₀ que dé
F ≠ 0, sin dos vevs en un mismo multiplete de un grupo roto, restringidos a su soporte
D-plano; después se cuenta el rango de cada matriz de masas hasta grado 8. Resultados (rango
total; el máximo posible es 127):

| d₀ (F-plano hasta grado) | intentos | mejor rango | ¿todos los exóticos con masa? |
|---|---|---|---|
| 3 | 1 | 127 | sí (también todos los pares vectoriales) |
| 4 | 8 | 125 | **sí** |
| 6 | 5 | 102 | no |

**El vacío elegido (d₀ = 4).** 33 vevs: 8 del sector sin giro, 10 de g, 8 de g², 3 de g³ y 4
de g⁴. Pesos |⟨φ⟩|² enteros y positivos (en el fichero de datos); D-plano exacto, sin
conflictos, ninguna fuente F permitida hasta grado 4 (`test_p2_vacuum_flat`). Es máximo: no
se le puede añadir ningún vev sin crear una fuente de grado ≤ 4.

| clase | X | X̄ | pares con masa | carga |
|---|---|---|---|---|
| (1,1)_{∓1/2} | 72 | 72 | **72** | fraccionaria |
| (3,1)_{1/6} | 8 | 8 | **8** | fraccionaria |
| (1,2)_{0} | 32 (clase autoconjugada) | – | **32** | fraccionaria |
| (3,1)_{−1/3} / (3̄,1)_{1/3} | 9 | 12 | 9 | entera (quedan 3 d^c) |
| (1,2)_{−1/2} / (1,2)_{1/2} | 8 | 5 | 4 | entera (quedan 3 L + 1 par de Higgs) |
| (3,2)_{1/6} / (3̄,2)_{−1/6} | 4 | 1 | 0 | entera (quedan 3 Q + 1 par vectorial) |

**Lectura.**

* **Todos los exóticos de carga fraccionaria ganan masa** (con coeficientes genéricos). Los
  grados van de 3 a 8, así que sus masas tienen jerarquías.
* **Queda exactamente un par de dobletes de Higgs ligero:** uno de los cinco H_u (sector g⁴)
  no aparece en ningún término de masa hasta grado 8. Es lo que pide un modelo
  supersimétrico mínimo (el MSSM), sin ajuste.
* **Queda un par vectorial extra de dobletes de quarks** (Q + Q̄, cargas enteras). No hay
  ningún término de masa para él hasta grado 8 en este vacío. Siguiendo la dirección del
  propietario, es una pregunta abierta, no un defecto: un quark vectorial ligero es
  buscable en el LHC.
* Lo que no se ha mirado: grados > 8, coeficientes, F-planitud a grado ≥ 5, términos D de los
  grupos rotos más allá de la condición «un vev por multiplete», efectos no perturbativos.

## R176 · Los 12 puntos k_Y = 5/3 con la copia 0 sin desplazar (numérico)

Para los 12 puntos (lista en `test_k53_points_at_y0_zero`; cada uno con su SU(2) débil)
se repite el cálculo de R119 con `scripts/astra_line9_vacua.py … index` (cerca de 1,5 min por
punto; resultados de una ejecución de prueba, no un test):

* en los 12 el grupo oculto es SO(8) × SU(2) × SU(4) × SU(4)′ (el SU(2) oculto está en la
  copia 2 en 6 puntos y en la copia 3 en los otros 6);
* en los 12 la **única ruptura mínima** es la misma: el otro SU(2) visible, el SU(2) oculto y
  los dos SU(4); SO(8) puede quedarse;
* en los 12 las familias tienen **el mismo patrón** que en P2 (Q = 1 + 2 del otro SU(2);
  u^c, e^c = 1 + 2 del SU(2) oculto; d^c = 1 + 4 − 2 y L = 1 + 4 − 2 mezclando los dos);
* en los 12 no hay Yukawa up cúbico y sí down y leptón cúbicos;
* el contenido exótico no es idéntico: hay cuatro variantes en el número de multipletes
  exóticos por tamaño. No se buscó vacío en los otros 11.

Lectura: P2 no es un caso aislado. Es el representante de una familia de 12 puntos con la
misma física de familias; probablemente imágenes unos de otros por simetrías del diagrama
(no comprobado).

## R177 · Yukawas (numérico)

**Sin romper nada** (todos los grupos de P2 intactos) no hay ningún término cúbico Q u^c H_u:
ninguna combinación de cargas suma cero. Sí hay Q d^c H_d cúbicos, tres: uno sin giro
(U₂ U₁ U₃, de tamaño la constante gauge), uno U₂ · g³ · g³ y uno g⁴ · g² · U₃; y también
L e^c H_d cúbicos.

**En el vacío de R175** el Higgs ligero H_u (sector g⁴) tiene un acoplamiento al top de
**grado 4**: Q(g³) u^c(g⁴) H_u(g⁴) φ(g¹), con t: 3 + 4 + 4 + 1 = 12 ≡ 0. El Yukawa del top
sale suprimido por un factor ⟨φ⟩/M. Si ⟨φ⟩/M ∼ 0,1–0,5, como suele ocurrir cuando los
vevs cancelan un término de Fayet–Iliopoulos (argumento físico, no calculado aquí), el Yukawa
del top es grande pero no de orden 1. Los de tipo down y
leptón aparecen a grado 3.

## Tarea R117 (s ≡ t mod 3)

No se intentó una demostración nueva en esta sesión. Las rutas evidentes ya descartadas en R117
siguen igual: la regla no vale sector a sector y la identidad de Green–Schwarz con las U(1)
visibles no la da.

## Límites

* Reglas de selección: gauge, giro, momento H (exacto a grado 3; sólo las tres reglas de
  simetría a grado mayor). No se usan las reglas de punto fijo ni los coeficientes; «permitido»
  no garantiza coeficiente distinto de cero.
* Rango genérico (estructural): supone coeficientes genéricos e independientes, también entre
  copias con los mismos números cuánticos.
* F-planitud sólo hasta grado 4; los vevs son sólo de singletes del Modelo Estándar y de SO(8).
* Sólo P2 tiene vacío; en los otros 11 puntos sólo se hace el test de índice.
* Sólo primos 2 y 3 (órdenes 2, 3, 6).

# R930–R936 · Qué regla de selección es la correcta en Z6-II, y qué queda de P47, P50a y P50b

Registros R930–R936 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-55.md](core-55.md) (R900–R907) y [core-51.md](core-51.md) (R860–R866). Código:
[`src/strings4d/core_fiftyeight.py`](../src/strings4d/core_fiftyeight.py); scripts:
[`scripts/core58_census.py`](../scripts/core58_census.py),
[`scripts/core58_search.py`](../scripts/core58_search.py) y
[`scripts/core58_summary.py`](../scripts/core58_summary.py); resumen de datos:
`tests/data/core58.json`; pruebas rápidas:
[`tests/test_core_fiftyeight.py`](../tests/test_core_fiftyeight.py). Datos crudos en
`local/core58/` (no versionados). Solo aparecen los primos 2 y 3.

## Respuesta corta

**La regla del repositorio no era la buena en ninguna de sus dos versiones** (R930, *literatura*):

* la regla **«H»** era **demasiado débil**: dejaba pasar términos con Δᵢ = ±1 o ±2 (Δᵢ es la
  suma de cargas R del plano i menos 1), que la invariancia de giro prohíbe;
* la regla **«R» estricta** era **demasiado fuerte**: pedía Δᵢ ≡ 0 módulo (6, 3, 2) sin las
  correcciones de las fases γ y además una regla separada «Σγ ≡ 0», que la literatura descarta.

La regla correcta es la conservación de la carga R **módulo el orden del giro en cada plano**,
(6, 3, 2), con unos términos extra que vienen de las fases γ y de las líneas de Wilson. En el
plano 2 esos términos solo aparecen si hay una línea de Wilson en ese plano. P47 no la tiene;
P50a y P50b sí.

**Con la regla correcta** (R932–R936, *comprobado por código*):

* **P47: el no-go sigue en pie.** La simetría R del plano 2 sigue siendo exacta hasta grado 7, y
  con ella la planitud término a término y el adjunto sin masa a vevs controlados (R860–R863).
* **P50a:** la simetría R se rompe **antes** que con la regla H (a grado 5 en vez de 6). Pero
  **ninguno de los vacíos por cancelación de core-55 sobrevive**, el vacío V_a deja de ser plano,
  y una búsqueda nueva (20 000 sorteos con el catálogo a grado 5, 6 y 7) **no encuentra ninguno**.
* **P50b:** la simetría R es exacta hasta grado 6 y solo se rompe a grado 7. El único vacío por
  cancelación que aparece tiene vevs de 1,35 M_cuerda, fuera de control.

**Veredicto (R936):** ninguno de los tres modelos tiene un vacío controlado con el adjunto
masivo. Las ventajas de P50a y P50b en core-55 venían de la regla equivocada.

**Confianza:**

* **alta** en la regla de la literatura: está escrita explícitamente en los tres artículos (abajo,
  con ecuaciones);
* **alta** en los signos de las correcciones: los fija una identidad de consistencia de NRRV,
  que solo se cumple con nuestros signos (R931);
* **alta** en el censo: es aritmética exacta;
* **media** en «P50a no tiene vacíos por cancelación»: la búsqueda es aleatoria y no exhaustiva.

## 1. Lo que dice la literatura (R930)

He leído las fuentes TeX de los tres artículos. Las ecuaciones se citan por su etiqueta en el TeX.

**KPRZ:** Kobayashi, Parameswaran, Ramos-Sánchez, Zavala, *Revisiting coupling selection rules
in heterotic orbifold models*, arXiv:1107.2137.

Una vez escogidos los «cuadros» (picture) de los operadores de vértice, cada término de L campos
lleva L − 3 osciladores derechos ∂̄X̄. Notación:

* q_sh: el momento H (carga del bosonizado de los fermiones del lado derecho);
* N_L y N̄_L: los osciladores izquierdos holomorfos y antiholomorfos de los propios estados;
* N̄_R: los osciladores ∂̄X̄ que aportan los cambios de cuadro.

Las reglas son:

* **invariancia gauge:** Σ p_sh = 0;
* **regla del grupo espacial** (eq. SGSR), que incluye la del grupo puntual Σ k ≡ 0 mod 6;
* **conservación del momento H** (eq. Hmomentum): Σ_α q_sh,α^i − N̄_R^i = 1, con N̄_R^i ≥ 0 y
  Σᵢ N̄_R^i = L − 3. Es decir, el momento H de cada plano debe sumar al menos 1;
* **invariancia de giro** (eq. twistinv y twistinvfin, sec. 3.3.2): N_L^i − N̄_L^i − N̄_R^i ≡ 0
  módulo N^i. Sale de que la suma sobre instantones del plano i lleva el factor
  1 + ω^n + ω^{2n} + … con ω = e^{2πi/N^i}, que se anula salvo si n ≡ 0 mod N^i;
* **juntando las dos últimas**, la conservación de la carga R (eq. Rconservation):
  Σ_α R_α^i ≡ 1 mod N^i, con R^i = q_sh^i − N_L^i + N̄_L^i.

Además están la **regla 4** y la **regla 5**:

* **regla 4:** si todos los campos torcidos están en el mismo punto fijo, la simetría de la red
  hace que valga módulo 6 en los planos A2;
* **regla 5:** depende de si existen instantones holomorfos o antiholomorfos.

Las dos solo quitan términos, y los acoplamientos efectivos que vienen del potencial de Kähler
pueden saltárselas; la carga R no (sec. 3.4).

**Bizet et al.:** Cabo Bizet, Kobayashi, Mayorga Peña, Parameswaran, Schmitz, Zavala,
arXiv:1301.2322, sec. 3.3.1.

* Rehacen la derivación con las simetrías de los instantones.
* Para Z6-II, sin líneas de Wilson, salen **tres leyes independientes**, módulo 6, 3 y 2 (el
  párrafo «T⁶/Z6-II» de la sec. 3.3.1).
* En el plano 1 (el único de orden no primo) aparece un término 6γ: γ es la fase con la que se
  combinan los puntos fijos equivalentes de los sectores θ², θ³ y θ⁴.
* En sus conclusiones dicen que **no existe una «regla γ» independiente**: la carga R conservada
  ya contiene γ, y la restricción que resulta sobre las γ es más débil.

**NRRV:** Nilles, Ramos-Sánchez, Ratz, Vaudrevange, *A note on discrete R symmetries in Z6-II
orbifolds with Wilson lines*, arXiv:1308.3435.

* Extienden lo anterior a modelos con líneas de Wilson (eq. Reff):
  R^j = q_sh^j + ΔÑ^j − N^j γ(g, θ^(j)).
* γ(g, θ^(j)) es la fase que adquiere el estado bajo la rotación del plano j sola:
  * **plano 2** (sec. 2.3.1): γ(g, θ^(2)) = −k (n₃ + n₄) γ(g, e₃), con γ(g, e₃) la fase bajo
    una traslación (no nula solo si hay línea de Wilson en el plano 2);
  * **plano 3** (sec. 2.3.2): n₅ γ(g, e₅) + n₆ γ(g, e₆);
  * **plano 1** (sec. 2.3.3): lo que queda.
* Comprobaron que con estas cargas las anomalías discretas son universales en miles de modelos.
* **El «Z₃₆^R × Z₁₈^R × Z₄^R»** (eq. ZNR) es solo la normalización entera de las mismas leyes
  módulo (6, 3, 2), multiplicadas por (−6, −6, −2); no añade restricciones.

**Comparación con el repositorio.** El repositorio definía Δᵢ = Σ Rᵢ − 1 con las cargas sin
corregir.

* **«H»** admitía Δᵢ ≠ 0 en planos con al menos tres campos torcidos, con Σ|Δᵢ| ≤ n − 3. Eso
  ignora la invariancia de giro: un Δ₂ = ±1 no es múltiplo de 3. **Demasiado débil.**
* **«R»** añadía Δᵢ ≡ 0 mod (6, 3, 2) sin correcciones γ, más la regla separada Σγ ≡ 0. Las dos
  juntas implican la ley correcta, pero son más fuertes. **Demasiado estricta.**
* **En el plano 2 sin línea de Wilson** (P47) la regla «R» coincide con la correcta.

## 2. Las cargas corregidas en nuestras convenciones (R931)

En el repositorio cada estado cumple Φ_h + γ ≡ 0 con
Φ_h = p_sh·V_h − (q_sh − osc)·v − ½(V_g·V_h − v_g·v). Es la misma forma que la eq.
orbifoldinvariance de NRRV, así que el papel de su q_sh + ΔÑ lo hace nuestro R. Por campo:

* **plano 1:** Rc¹ = R¹ − 6γ. La γ del repositorio es la fase bajo (θ, m); las piezas de los
  planos 2 y 3 se cancelan módulo 1;
* **plano 2:** Rc² = R² + 3·j·γ(e₃), para los sectores k = 1, 2, 4, 5, con j el punto fijo del
  plano 2;
* **plano 3:** Rc³ = R³ − 2(a₅ γ(e₅) + a₆ γ(e₆)), para k impar;
* **la fase de traslación:** γ(e_t) = −(p_sh·W_t − ½ V_g·W_t) mod 1. Es la condición de
  invariancia con h = una traslación, donde W_t es la línea de Wilson de esa dirección;
* **las leyes:** Σ Rc^i ≡ 1 mod (6, 3, 2).

**Cómo se fijan los signos.** NRRV muestran que la combinación R¹ + 2R² − 9R³ (en su
normalización entera) suma cero automáticamente en cualquier término gauge-invariante que cumpla
el grupo espacial. En nuestra normalización eso es Σ (Rc¹ + 2Rc² − 3Rc³) ≡ 0 mod 6. Lo he
comprobado sobre todos los monomios de singletes de grado ≤ 5 que pasan gauge y grupo espacial
(1885 en P50a, 744 en P50b, 290 en P47):

* **con nuestros signos se cumple siempre;**
* cambiando el signo del plano 1 o del plano 2 falla en entre 74 y 1234 monomios.

Es una comprobación fuerte de que las correcciones son las de NRRV.

**Un ejemplo.** El singlete #82 de P50a (sector θ⁴, punto fijo j = 2) tiene R² = 1/3 y
γ(e₃) = 2/3, así que Rc² = 1/3 + 3·2·(2/3) = 13/3 ≡ 1/3 + 1 mod 3. Su carga R del plano 2 cambia
en una unidad.

* En P47 ningún campo tiene corrección en el plano 2, porque no hay línea de Wilson ahí.
* En P50a la tienen 37 campos, y en P50b 30. En el plano 1 la tienen 31, 21 y 22 campos (P47, P50a, P50b), y en el plano 3, 28, 18 y 13.

*Estado:* comprobado por código (`corrections`, `identity_census`, prueba `test_r931`).

## 3. El censo de la simetría R (R932)

**El catálogo** son los monomios de singletes con peso total cero (invariancia gauge) que pasan
las reglas, hasta grado 7, igual que en core-55. Las reglas «lit» son: Z6, grupo espacial (sin la
regla γ separada), las tres leyes R corregidas y el momento H (N̄_R^i ≥ 0). «lit5» añade la
regla 5 y «lit45» las reglas 4 y 5.

| modelo, reglas | grado 3 | 4 | 5 | 6 | 7 | ¿carga R exacta? |
|---|---|---|---|---|---|---|
| P47, H (antigua) | 0 | 0 | 54 | 1467 | 342 | sí, hasta 7 |
| P47, lit | 0 | **54** | 54 | 1530 | 702 | **sí, hasta 7** |
| P50a, H (antigua) | 10 | 18 | 170 | 892 | 6028 | rota a grado 6 |
| P50a, R (antigua) | 10 | 0 | 90 | 205 | 572 | sí, hasta 7 |
| P50a, lit | 18 | 121 | 276 | 1358 | 6093 | **rota a grado 5** |
| P50b, H (antigua) | 4 | 0 | 34 | 21 | 1236 | rota a grado 6 |
| P50b, R (antigua) | 4 | 0 | 32 | 0 | 136 | sí, hasta 7 |
| P50b, lit | 4 | 28 | 68 | 232 | 1486 | **exacta hasta 6, rota a grado 7** |

Las reglas 4 y 5 no cambian ninguna de las tres conclusiones: quitan algunos términos (P50a lit45
tiene 262 a grado 5) pero las roturas ocurren en el mismo grado.

**Lo que se ve:**

* **P47 tiene ahora términos de grado 4**, de la forma θ·θ·θ·θ³. Son 54, y necesitan la
  corrección γ del plano 1 (el θ³ tiene γ = 2/3). Aun así, la suma de R₂ vale exactamente 1 en
  **todos** los términos hasta grado 7. La simetría R de R860 sobrevive (hasta grado 7: más allá
  no lo he comprobado con las reglas nuevas).
* **La regla H dejaba pasar términos prohibidos:** 398 en P50a y 21 en P50b (hasta grado 6).
  Todos violan una ley R corregida.
* **Todo término de la regla R está en el conjunto nuevo**, que es mucho mayor. Las correcciones
  γ abren muchos términos de grado bajo.
* **En P50a**, la rotura a grado 5 la provocan 18 términos (un conjunto mínimo), de tipo
  θ²·θ³·θ³·θ⁴ y θ·θ·θ³·θ³·θ⁴, entre otros. La regla R antigua los excluía por razones
  distintas: unos solo por la regla γ separada, otros porque, sin corregir, alguno de sus Δᵢ no
  era múltiplo de 6, 3 o 2 (en los tres planos hay casos). Con las cargas corregidas pasan las
  tres leyes.

*Estado:* comprobado por código (`catalogue`, `r_symmetry`, pruebas `test_r930` y `test_r932`).

## 4. ¿Sobreviven los vacíos por cancelación de core-55? (R933, R934)

**Los vacíos de core-55 no sobreviven** (R933). He repetido los cuatro filtros de core-55 sobre
los mismos soportes con el catálogo nuevo: colazos de Gale, un solo término lineal en F_X, el
conteo y la simetría R en el soporte.

* **P50a**, 11 soportes que convergían: 7 tienen ahora una simetría R exacta en el soporte (y por
  Nelson–Seiberg, hep-ph/9309299, solo admiten planitud término a término) y 4 tienen colazos.
* **P50b**, 5 soportes: los 5 tienen simetría R a grado 6.
* **Con el catálogo H** los 16 pasaban todos los filtros.

**Una búsqueda nueva con el catálogo correcto** (R934; el método de core-55: S0 más la unión de 1
a 4 términos, 20 000 sorteos, semilla 55):

| modelo, grado del catálogo | pasan los filtros | convergen | vevs |
|---|---|---|---|
| P50a, 5 | 0 (53 con simetría R) | — | — |
| P50a, 6 | 0 (3 con simetría R) | — | — |
| P50a, 7 | 0 (6 con simetría R) | — | — |
| P50b, 7 | 2 | 1 (residuo 1,5 · 10⁻¹⁴) | hasta **1,35 M_cuerda** |

**Por qué P50a no da vacíos aunque rompa la simetría R a grado 5** (*argumento físico*). El
catálogo nuevo es mucho más denso a grado bajo: 18 cúbicos y 121 cuárticos frente a 10 y 18. Con
tantos términos casi cualquier soporte pequeño tiene un campo con un solo término lineal en su F,
o un colazo, y eso impide la cancelación. Los pocos soportes que escapan a esos filtros tienen
todavía una simetría R propia.

**En P50b** la simetría R solo se rompe a grado 7. Para que un término de grado 7 compita con
los de grado ≤ 6 hacen falta vevs de orden 1 en unidades de la cuerda: es lo que sale. Es el
mismo mecanismo que en P47 (R863), donde la rotura llegaba a grado 10.

*Estado:* comprobado por código; búsqueda aleatoria, no exhaustiva.

## 5. Los vacíos término a término (R935)

* **V_a deja de ser plano.** Con el catálogo correcto hay 87 términos X·M con todos los campos de
  M con vev y X sin vev; el de grado más bajo es cúbico. El vacío V_a de core-55 (el que daba masa
  a los 11 pares) no es un vacío supersimétrico con las reglas correctas.
* **El vacío mínimo** (S0 + Φ, Φ̄) sigue siendo plano en los tres modelos hasta grado 7, y sus
  masas no cambian: 7 de 10 pares (5 + 5̄) en P50a, 13 de 17 en P50b, y los (10 + 1̄0) sin masa.
  R901 sobrevive.

*Estado:* comprobado por código (`minimal_vacuum_orders` repite `pair_orders` de core-55 con las
reglas nuevas; prueba `test_r935`).

## 6. Veredicto y qué cambia en el registro (R936)

**¿Qué regla es la correcta?** La conservación de la carga R módulo (6, 3, 2) por plano, con los
términos de γ y de las líneas de Wilson de NRRV, más el momento H, la regla del grupo espacial y
la invariancia gauge. Las reglas 4 y 5 son extras que no cambian nada aquí.

**¿Sobreviven los vacíos por cancelación de core-55 (R903–R904)?** No (R933), y no se encuentran
otros controlados (R934).

**¿Sobrevive el no-go de P47 (R860–R863)?** Sí, hasta grado 7, el grado de la búsqueda numérica
de R863. Cambia un detalle: hay invariantes de grado 4. Con ellos el término Tr(ΦΦ̄)³·M que
necesita la ruptura a SU(3) × SU(2) × U(1) aparece a orden 10 en vez de 11 (R861).

**En el registro:**

* **Sustituidos:**
  * R860 por R932 (su catálogo era el de la regla H);
  * R900 por R932;
  * R902 por R935;
  * R903 y R904 por R933;
  * R905, R906 y R907 por R936.
* **Siguen activos con una nota `survives`:** R861, R863, R866 y R881 (respecto a R860) y R901
  (respecto a R900).

**Consecuencia para la línea de investigación.** Los tres modelos de tres familias de nivel 2
(P47, P50a, P50b) tienen el mismo problema estructural. Sin vevs a la escala de la cuerda, el
adjunto se queda sin masa y no hay unificación. Además, P50a pierde el vacío V_a con todos los
pares masivos.

## 7. Siguiente paso

1. **Comprobar la simetría R de P47 a grado 8 y 9 con las reglas nuevas.** R860 la tenía hasta 9
   con la regla H. Hoy solo he llegado a 7.
2. **Revisar los resultados anteriores que usaban la regla H.** Cuarenta y tantos registros de
   core-35 a core-55 (Yukawa del top, masas de pares en P47, R830–R835) se calcularon con
   `core_fortyeight.rules_ok`. Lo más urgente:
   * el Yukawa del top de P47 (R823, R835), un término cúbico con campos no torcidos;
   * las matrices de masa de R831–R833.

   La herramienta es `core_fiftyeight.use_rules`, que cambia las reglas en el código antiguo sin
   tocarlo.
3. **Búsqueda más amplia de vacíos por cancelación en P50a**, con soportes mayores (5–8 términos)
   o con un programa entero que fuerce la ausencia de simetría R, para pasar de «no encontrado» a
   «no existe».
4. **Volver a la línea 6A (core-57, V\*)** con la regla correcta desde el principio.

## Referencias

* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, *Revisiting coupling selection
  rules in heterotic orbifold models*, arXiv:1107.2137 (JHEP 05 (2012) 008): ecs. Hmomentum,
  twistinv, Rconservation, twistinvfin; secs. 3.3–3.4 y 4. Leído.
* N. G. Cabo Bizet, T. Kobayashi, D. K. Mayorga Peña, S. L. Parameswaran, M. Schmitz, I. Zavala,
  *R-charge conservation and more in factorizable and non-factorizable orbifolds*,
  arXiv:1301.2322: ecs. Hmom, E:twistinv, E:Rfact, E:Rnonprime; sec. 3.3.1 (Z6-II); conclusiones
  (no hay regla γ). Leído. (En la nota core-55 la lista de autores estaba mal: no es
  Ramos-Sánchez, es Zavala.)
* H. P. Nilles, S. Ramos-Sánchez, M. Ratz, P. K. S. Vaudrevange, *A note on discrete R symmetries
  in Z6-II orbifolds with Wilson lines*, arXiv:1308.3435: ecs. orbifoldinvariance, Reff, ZNR;
  secs. 2.3.1–2.3.3. Leído.
* A. E. Nelson, N. Seiberg, *R-symmetry breaking versus supersymmetry breaking*, hep-ph/9309299.

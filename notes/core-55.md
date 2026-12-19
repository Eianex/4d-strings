# R900–R907 · El vacío de P50a y P50b: ¿funcionan donde P47 falla?

Registros R900–R907 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-50.md](core-50.md) (R850–R856), [core-48.md](core-48.md), [core-51.md](core-51.md) y
[core-53.md](core-53.md). Código: [`src/strings4d/core_fiftyfive.py`](../src/strings4d/core_fiftyfive.py);
búsquedas: [`scripts/core55_search.py`](../scripts/core55_search.py) y
[`scripts/core55_vacua.py`](../scripts/core55_vacua.py); resumen de datos:
`tests/data/core55.json`; pruebas rápidas (≈ 20 s):
[`tests/test_core_fiftyfive.py`](../tests/test_core_fiftyfive.py). Datos crudos en `local/core55/`
(no versionados). Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R907).** P50a y P50b arreglan **dos** de los fallos de P47, pero **ninguno tiene un
vacío que funcione entero**.

Lo que sí mejora:

* **La simetría R del plano 2 se rompe** (con la regla H del repositorio). En P47 todo término
  del superpotencial llevaba exactamente tres singletes de θ, y eso obligaba a la planitud término
  a término. En P50a y P50b hay términos cúbicos de singletes, la suma de cargas R del plano 2 deja
  de ser constante a grado 5, y a grado 6 no queda **ninguna** carga R (R900, *comprobado por
  código*).
* **Por eso existen vacíos por cancelación** (F = D = 0 con términos que no se anulan por
  separado): 11 soportes en P50a y 5 en P50b, con residuo < 10⁻¹⁴ (R903, *comprobado por código*).
  En ellos **el adjunto tiene masa**, cosa que en P47 nunca pasaba.
* **En P50a hay un vacío término a término, V_a, en el que los 11 pares vectoriales tienen masa**:
  los 10 (5 + 5̄) y el (10 + 1̄0). Es plano en F hasta grado 7 y plano en D con el término FI
  (R902, *comprobado por código*). En P47 quedaban siempre pares sin masa (20–21 de 23).

Lo que no se arregla:

* **En los vacíos término a término (V_a incluido) el adjunto sigue sin masa**: todos los monomios
  de vevs se anulan, como en P47. Sin un adjunto masivo no hay unificación ni con supersimetría.
  Además V_a deja de ser plano a grado 8: aparecen 61 términos X·M (R902).
* **En los vacíos por cancelación, romper SU(5)₂ → SU(3) × SU(2) × U(1) exige |Φ| ≈ 0,6–1,7 M_cuerda**,
  es decir, vevs a la escala de la cuerda, donde la expansión no está controlada. Los bosones X
  quedan a 4 · 10¹⁷–10¹⁸ GeV. Con esa M_X el adjunto debería estar a 10¹²–3 · 10¹³ GeV, y sale
  entre 20 y 4000 veces más pesado (R904, R906).
* **La separación doblete-triplete sigue necesitando un ajuste**, aunque más barato que en P47:
  una sola condición compleja en V_a, frente a 4 en P47 (R905).
* **Nada distingue Q de U y E**: la masa del par (10 + 1̄0) no lleva Φ, así que las tres
  componentes reciben la misma masa. No hay un Q ligero natural, igual que en P47 (R905).
* **Sin supersimetría no hay ventana**: a dos lazos el mejor caso falla un 8 % (R906).
* **Con la regla R estricta** (Δ ≡ 0 mod 3 en el plano 2), la simetría R vuelve a ser exacta hasta
  grado 7 en los dos modelos. Entonces P50a y P50b caen en el mismo caso término a término que P47
  (R900). **Todo lo bueno de esta nota depende de qué regla del momento H sea la correcta.**

**Confianza:**

* **alta** en los catálogos, el censo de cargas R y la planitud de V_a hasta grado 7: son reglas
  de selección exactas;
* **alta** en que existen vacíos por cancelación con coeficientes aleatorios de tamaño 1 (el
  residuo es de 10⁻¹⁵ y los términos valen hasta 0,04–1);
* **media** en las escalas de masa: son conteos de potencias con coeficientes de tamaño 1 y
  ε = |S0| = 0,2 puesto a mano;
* **media** en las cifras de unificación: un lazo con supersimetría y dos lazos sin ella;
* **baja** en la elección entre las reglas H y R: no se ha resuelto en esta sesión.

## 1. Los campos (R900)

Los representantes son los primeros aciertos de cada huella en `tests/data/core50_scan.json`.

* **P50a:** 87 campos. Bajo SU(5)₂ hay 13 × 5, 10 × 5̄, 1 × 10, 4 × 1̄0 y dos 24 (Φ, Φ̄). Hay 53
  singletes candidatos a vev y 4 dobletes del SU(2) oculto.
* **P50b:** 89 campos: 20 × 5, 17 × 5̄, 2 × 10, 5 × 1̄0, 37 singletes y 3 + 3 tripletes ocultos.
* **El singlete FI S0** está ahora en el sector θ (campo #4, carga R del plano 2 igual a 1/3), no en
  θ³ como en P47. El programa lineal de Cartan da n(S0) = 12 (en unidades del término FI), igual
  que en P47.
* **No hay singletes no torcidos.** Los singletes viven en θ, θ², θ³ y θ⁴, con R₂ = 1/3 (θ),
  2/3 o 5/3 (θ²), 0 (θ³) y 1/3 o −2/3 (θ⁴). En P47 solo había U1, θ y θ³.

## 2. La simetría R del plano 2 (R900)

**El catálogo** (`catalogue`): monomios de singletes con peso total cero que pasan todas las reglas
de `core_fortyeight.rules_ok` (gauge, Z6, momento H, γ, grupo espacial de los tres planos), cada
uno con la lista de p para los que M·(ΦΦ̄)^p está permitido.

| P50a, regla H | grado 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| términos | 10 | 18 | 170 | 892 | 6028 |
| sumas de R₂ que aparecen | 1 | 1 | 0, 1, 2 | 0–3 | 0–4 |
| residuo de N r = 1 (¿existe alguna carga R?) | 0 | 0 | 0 | **0,47** | 0,56 |

* **Hay cúbicos con S0**: los 10 de grado 3 son θ·θ·θ⁴, por ejemplo (4, 18, 83) = S0 · θ · θ⁴.
  Cada uno lleva **dos** singletes de θ, no tres.
* **La suma de R₂ deja de ser 1 a grado 5**: 44 términos suman 0 y 10 suman 2. La regla H lo
  permite, porque Δ₂ = ±1 se compensa con un oscilador ∂X si hay al menos tres campos torcidos en
  el plano 2.
* **A grado 6 ya no hay ninguna carga R**: el sistema N r = 1 sobre todos los singletes deja de
  tener solución (residuo 0,47).
* **P50b, regla H:** grados 3, 5, 6 y 7 con 4, 34, 21 y 1236 términos. A grado 5 hay 2 términos
  con suma 2, y a grado 6 no hay carga R (residuo 0,45).
* **Con los dobletes o tripletes ocultos** el panorama es el mismo: cúbicos a grado 3 y carga R
  rota a grado 6.
* **Con la regla R estricta** (Δ₂ ≡ 0 mod 3) la suma de R₂ vale 1 en **todos** los términos hasta
  grado 7, en los dos modelos. Por encima de grado 5, |Δ₂| ≤ n − 3 permitiría Δ₂ = ±3, pero no
  aparece ninguno.

*Estado:* comprobado por código (`r2_census`, `r_symmetry_by_degree`, prueba `test_r900`).

**Por qué importa.** En P47 la simetría R exacta obligaba a la planitud término a término (por el
teorema de Nelson–Seiberg, hep-ph/9309299). Sin ella pueden existir vacíos en los que varios
términos se cancelan, y en ellos los monomios de vevs no se anulan. Esa es la única vía para dar
masa al adjunto.

## 3. El vacío mínimo (R901)

**Vevs:** S0 (n = 12) más el par diagonal Φ, Φ̄.

* Es plano en D con el término FI, y en F: no hay invariantes ni términos X·M con hasta 4 copias
  de S0 (`core_fortyeight.minimal_vacuum_report`).
* Las masas cúbicas vienen solo de Φ (orden 3): **7 de 10** pares (5 + 5̄) en P50a y **13 de 17**
  en P50b. Los pares (10 + 1̄0) no tienen masa. Esto reproduce R855.
* El adjunto no tiene masa.

*Estado:* comprobado por código (`test_r901`).

## 4. Vacíos término a término: V_a (R902)

**El método** (`flat_milp`, `mass_milp`). Es un programa lineal entero:

* una variable binaria por singlete (vev sí o no);
* planitud D de Cartan con el término FI;
* planitud F término a término frente al catálogo: ningún término tiene todos sus campos con vev,
  y ningún término X·M tiene M entero con vev y X sin vev;
* maximizar el emparejamiento de pares vectoriales, donde un par puede emparejarse si todos los
  campos de alguno de sus conjuntos de masa (`mass_sets`, orden ≤ 8) tienen vev.

**P50a, el vacío V_a** (catálogo hasta grado 7):

* 23 singletes con vev: S0 y #10, 13, 15, 20, 29, 31, 43, 46–54, 60, 61, 65, 67, 68, 69;
* plano en F término a término hasta grado 7 y plano en D;
* **los 11 pares tienen masa:**

| orden | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|
| rango (5 + 5̄), de 10 | 7 | 7 | 8 | **10** | 10 |
| rango (10 + 1̄0), de 1 | 0 | 0 | 0 | 0 | **1** |

* Con ε ≈ 0,2, un término de orden n da una masa de unas ε^{n−2} M_cuerda: unos 8 · 10¹⁴ GeV a
  orden 6 y unos 3 · 10¹³ GeV a orden 8 (*heurístico*).
* **Pero a grado 8 aparecen 61 términos X·M** (por ejemplo X = #86 con M = (10, 15, 31, 43, 52, 54,
  67)): F_X ~ ε⁷ ≠ 0. Hay que corregir V_a a ese orden. Un programa entero con el catálogo de
  grado 8 sigue corriendo en `local/core55/Va8.log`; si existe, la versión plana a grado 8 queda
  para la siguiente sesión.
* **El adjunto no tiene masa**: en un vacío término a término todos los monomios de vevs se
  anulan, así que todos los f_p = Σ c M(s) también.

**P50b** (catálogo hasta grado 7): el mejor vacío término a término da masa a **15 de 17** pares
(5 + 5̄) y a **0 de 2** pares (10 + 1̄0). Incluso con los 37 singletes encendidos (sin pedir
planitud), un par (10 + 1̄0) sigue sin masa hasta 4 singletes (orden ≈ 10).

*Estado:* comprobado por código (`test_r902`, que repite la planitud hasta grado 6 y las masas).

## 5. Vacíos por cancelación (R903, R904)

**El método** (core-51 R863, ahora con el modelo como parámetro):

* **soportes:** S0 más la unión de 1 a 4 términos del catálogo, 20 000 sorteos;
* **filtros:**
  * planitud D;
  * Gale: ningún término es un colazo;
  * ningún X sin vev tiene un solo término lineal;
  * conteo: rango(N) + #X ≤ dimensión del toro de invariantes;
  * ninguna simetría R en el soporte;
* **resolución:** primero el sector de singletes sin Φ (p = 0), con mínimos cuadrados en
  coordenadas logarítmicas, residuos F normalizados (solo se anulan por cancelación), 4 arranques
  y semillas fijas, y ξ = ε²/12 con ε = 0,2;
* **el sector de Φ** (`phi_sector`): con los singletes fijos, W_Φ = Σ_k f_k p₁^{k₁} p₂^{k₂} p₃^{k₃}.
  Se buscan las raíces de Q_A = Q_B = 0 en la dirección 24, tanto simétricas (A = B) como
  separadas (A ≠ B);
* **el sistema completo** (`solve_from`): singletes, A y B juntos, con p ≤ 3, arrancando de cada
  raíz.

**Lo que sale** (*comprobado por código*):

| | P50a | P50b |
|---|---|---|
| soportes que pasan / convergen (singletes) | 12 / 11 | 9 / 5 |
| vevs de singletes máximos | ≤ 1,3 (la mayoría ≤ 0,8) | ≤ 1,4 |
| vacíos completos SU(5)₂ (A = B) | 21 | 10 |
| \|A\| = \|φ\|² en ellos | 0,03–0,27 | 0,06–0,20 |
| masa del adjunto en ellos | 1,9 · 10¹⁵–4,5 · 10¹⁷ GeV | 4,8 · 10¹³–4,2 · 10¹⁷ GeV |
| vacíos completos Modelo Estándar (A ≠ B) | 17 | 9 |
| \|Φ\| máx en ellos (unidades de M_cuerda) | 0,61–1,71 | 0,65–4,2 |
| M_X = √2 g \|√A − √B\| M_cuerda | 3,6 · 10¹⁷–1,2 · 10¹⁸ GeV | 4,5 · 10¹⁷–2,7 · 10¹⁸ GeV |
| masa del octete m₈ en ellos | 2,7 · 10¹⁵–3,4 · 10¹⁸ GeV | 1,6 · 10¹⁴–1,2 · 10¹⁸ GeV |
| pares ligeros (5 + 5̄) / (10 + 1̄0), hasta 3 singletes | 3 / 1 | 2–4 / 1–2 |

**Por qué Φ acaba a la escala de la cuerda** (*argumento físico*, confirmado por los números).
Casi todos los monomios M permitidos con p = 0 lo están también con p = 1, 2 y 3 (5588 de 7118
hasta grado 7 en P50a; el resto solo con p = 0). Así que las f_p son sumas de los mismos M(s) con
otros coeficientes de tamaño 1. La ecuación de Φ, Q(a) = f₁ + 2 f₂ a + … = 0,
da entonces a ~ f₁/f₂ = O(1), sea cual sea ε. La raíz simétrica pequeña (a ≈ 0,03–0,3) deja
SU(5)₂ intacto. Romper a SU(3) × SU(2) × U(1) necesita dos raíces distintas del polinomio
cuadrático de p₃, y salen con |A|, |B| ≈ 0,1–3.

**Los pares que quedan ligeros** son multipletes completos de SU(5)₂. No cambian α_s a un lazo,
pero los tripletes de color ligeros son un problema aparte. Estos soportes son pequeños (4–13
vevs); combinar un soporte por cancelación con los vevs de V_a no se ha intentado todavía.

## 6. Doblete-triplete y Q frente a U, E (R905)

* **Las reglas de selección no distinguen D de L ni Q de U y E.** Los patrones de órdenes de las
  matrices de masa son idénticos en el vacío mínimo, en V_a y con todos los singletes encendidos
  (`blind`, *comprobado por código*). Es lo mismo que R833 y R881 en P47.
* **Doblete-triplete en V_a.** La matriz de dobletes 5–5̄ (13 × 10, con 3 cincos quirales) tiene
  rango estructural 10 y **excedente de Hall σ = 0** (`core_fiftyone.hall_surplus`). Que baje de
  rango, es decir, que haya un par de Higgs ligero, es una condición de codimensión σ + 1 = 1: un
  solo ajuste complejo. En P47 hacían falta 4 (R864).
  * El ajuste no toca a los tripletes si afecta a entradas con Φ (proporcionales a √A en el
    triplete y a √B en el doblete) y A ≠ B. En V_a, A − B es una dirección plana.
  * **No hay mecanismo natural:** no hay 50 ni 75, y la simetría R ya no protege nada.
* **Q frente a U, E.** La masa del par (10 + 1̄0) viene de un monomio de singletes sin Φ: orden 5
  en el vacío con todos los singletes (#41 o #42, #68, #69) y orden 8 en V_a. Las tres componentes
  tienen exactamente el mismo término, así que no puede haber un Q ligero sin un ajuste (como
  R881). En P50b igual: (4, 17, 35) o (4, 14, 35), sin Φ.

*Estado:* comprobado por código los patrones; *heurístico* el conteo de codimensión.

## 7. Unificación (R906)

**Con supersimetría** (un lazo, SUSY a 1 TeV, `unify_susy`, `adjoint_for_mx`):

* **Adjunto sin masa** (vacíos término a término, V_a incluido): α₁ y α₂ no se cruzan antes de
  10¹⁹ GeV. No hay unificación.
* **Adjunto a la masa de los vacíos por cancelación** (≥ 2 · 10¹⁵ GeV): α_s = 0,110–0,112, con
  α₁ = α₂ en 1–2 · 10¹⁶ GeV. Pero en esos mismos vacíos los bosones X están a 4 · 10¹⁷ GeV o más:
  es incoherente.
* **Qué haría falta** para α₁ = α₂ = α₃ exactamente en la M_X de cada vacío del Modelo Estándar:

| M_X | m₃ necesaria | m₈ necesaria |
|---|---|---|
| 2,3 · 10¹⁷ GeV | 3,4 · 10¹³ GeV | 3,4 · 10¹³ GeV |
| 5 · 10¹⁷ GeV | 8 · 10¹² GeV | 6 · 10¹² GeV |
| 10¹⁸ GeV | 2 · 10¹² GeV | 1 · 10¹² GeV |

  Los vacíos dan un adjunto entre 10^1,3 y 10^3,6 veces más pesado. El mejor es uno de P50b, que
  pide un adjunto 20–50 veces más ligero: un ajuste de un 2–5 %. El mejor de P50a pide 300–1600
  veces. Es la ventana de core-51 (R865), ahora alcanzable con un ajuste moderado, pero en vacíos
  con |Φ| ≈ 0,8 M_cuerda.

**Sin supersimetría** (dos lazos, `core_fiftytwo.fit`):

| contenido ligero | desviación | M_X |
|---|---|---|
| solo el Modelo Estándar | 63 % | — |
| fermiones del adjunto G + T a 1 TeV | 8,0 % | 1,5 · 10¹⁷ GeV |
| G + T a 10⁸ GeV | 8,0 % | 9,6 · 10¹⁵ GeV |
| Q a 1,5 TeV | 8,3 % | 4,4 · 10¹⁵ GeV |
| Q + G + T | 7,9 % | 10¹⁹ GeV |

Los multipletes completos de V_a no cambian nada a un lazo. **No hay ventana sin supersimetría.**

*Estado:* comprobado por código (un lazo con SUSY, dos lazos sin ella; `test_r906`).

## 8. Veredicto y siguiente paso (R907)

**¿Tiene P50a o P50b un vacío que funcione donde P47 falla?** **No del todo, pero los dos fallos
estructurales de P47 desaparecen en P50a:**

1. **Los pares vectoriales:** P50a los hace todos masivos (V_a). P47 no podía.
2. **La simetría R que obligaba a un adjunto sin masa:** se rompe en P50a y P50b con la regla H, y
   hay vacíos con el adjunto masivo.

**Lo que sigue fallando** es que las dos cosas no ocurren a la vez en el mismo vacío. Además, el
paso al Modelo Estándar pide |Φ| ~ M_cuerda, el adjunto sale demasiado pesado para α_s = 0,118 (hace
falta un ajuste de entre el 2 % y 10⁻³·⁶), y doblete-triplete y Q siguen ajustados (aunque
doblete-triplete cuesta 1 condición en vez de 4).

**Siguientes pasos, por orden:**

1. **Decidir la regla del momento H** (H frente a R estricta), releyendo arXiv:1107.2137 y
   Bizet et al. (arXiv:1301.2322, sobre la conservación de la carga R en orbifolds). Si la regla
   correcta es la R estricta, la simetría R vuelve a ser exacta y P50a y P50b se comportan como
   P47.
2. **Combinar los dos sectores:** buscar vacíos por cancelación cuyo soporte contenga los vevs de
   V_a (todos los pares masivos y el adjunto masivo a la vez). La herramienta es `mass_milp` con
   las restricciones de planitud relajadas a los términos de un soporte por cancelación.
3. **V_a a grado 8:** terminar `local/core55/Va8.log`.
4. **P50b:** el par (10 + 1̄0) que no recibe masa con ningún singlete parece protegido. Buscar la
   regla.

## Referencias

* A. E. Nelson, N. Seiberg, *R-symmetry breaking versus supersymmetry breaking*, hep-ph/9309299.
* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137: la regla del
  momento H (las variantes H y R del repositorio son las de `core_twentyeight`).
* N. G. Cabo Bizet, T. Kobayashi, D. K. Mayorga Peña, S. L. Parameswaran, M. Schmitz,
  S. Ramos-Sánchez, arXiv:1301.2322: conservación de la carga R en orbifolds. Recordado, no
  releído en esta sesión; se cita solo como la referencia que hay que leer para el paso 1.
* El resto (selección de reglas, ajustes de acoplamientos) es el de core-48, core-49, core-51 y
  core-52.

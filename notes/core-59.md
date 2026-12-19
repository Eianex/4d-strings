# R940–R946 · Los resultados de P47 revisados con la regla de selección de la literatura

Registros R940–R946 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-58.md](core-58.md) (R930–R936). Código:
[`src/strings4d/core_fiftynine.py`](../src/strings4d/core_fiftynine.py); script de las partes lentas:
[`scripts/core59_recheck.py`](../scripts/core59_recheck.py); pruebas rápidas:
[`tests/test_core_fiftynine.py`](../tests/test_core_fiftynine.py). Datos crudos en `local/core59/`
(no versionados). Solo aparecen los primos 2 y 3.

## Respuesta corta

core-58 mostró que la regla «H» del repositorio era demasiado débil. La regla buena es la
conservación de la carga R módulo (6, 3, 2) en cada plano, con los términos de γ y de las líneas
de Wilson (arXiv:1107.2137, 1301.2322, 1308.3435; R930). Unos cuarenta resultados de core-35 a
core-55 se calcularon con la regla H. Aquí he repetido, con la regla buena, los que sostienen la
fenomenología de P47 (el modelo de tres familias Spin(32)/Z2 Z6-II con SU(5) de nivel 2).

| resultado antiguo | qué decía | con la regla de la literatura | registro nuevo |
|---|---|---|---|
| R825, R834 (parte cúbica), R841 (d) | Yukawa del top y_t = g (θ³θ³U2), down y leptones cúbicos | **sobrevive**: las mismas 14 ternas up y 24 down | R940 |
| R842 | rango 11 de las masas cúbicas de los pares | **sobrevive** (11 también con todos los singletes) | R940 |
| R830, R831 | vacío mínimo plano a todo orden, 12 pares ligeros, adjunto sin masa | **sobrevive**, también el argumento a todo orden | R941 |
| R832 | vacíos V9 (plano hasta orden 7, 20 pares) y V12 | **falla**: V9 y V12 no son planos (términos de orden 4) | R942 (sustituye) |
| R832 (nuevo vacío) | — | el mejor vacío plano, V16, da masa a 18 pares a orden 6 y a 20 a orden 9 | R942 |
| R860, R866 | simetría R exacta hasta grado 9, rota a grado 10 | **cambia a mejor para el no-go**: exacta hasta grado 15, rota a grado **16** | R943 (sustituye R866) |
| R833, R864, R881 | doblete-triplete necesita ajuste fino; Q no se separa de U, E | **sobrevive** | R944 |
| R834 (parte extendida), R882 | en V9/V12 el 10 de θ³ rompe la degeneración top–charm a orden 6–8 | **cambia**: en V16 eso solo pasa a orden 13, fuera de la zona plana | R945 (sustituye) |
| R835 | veredicto del vacío de P47 | **cambia en los detalles**, el veredicto empeora un poco | R946 (sustituye) |

**Veredicto (R946):** nada pasa de «falla» a «funciona». Lo que era bueno (el Yukawa del top, las
tres familias) sigue igual. Lo que era malo (el adjunto sin masa, el doblete-triplete) sigue igual
o un poco peor: hay menos pares vector-like con masa en los vacíos planos, y la simetría R que
protege al adjunto aguanta hasta grado 15.

**Confianza:**

* **alta** en R940, R941 y R943: aritmética exacta sobre la regla, y R943 es un programa entero
  resuelto hasta el óptimo (la cota dual coincide);
* **alta** en que V9 y V12 dejan de ser planos (el término de orden 4 se encuentra y se comprueba);
* **media** en el número de pares con masa de R942: el programa entero del vacío se paró por
  tiempo (150 s por semilla, 3 semillas), así que 18 es lo mejor encontrado, no el óptimo
  demostrado.

## 1. Cómo se ha hecho

core-58 dejó una herramienta, `core_fiftyeight.use_rules`, que cambia la regla dentro del código
antiguo sin tocarlo. Así cada función de core-48, core-49 y core-53 se puede ejecutar dos veces,
con la regla antigua «H» y con la nueva «lit», sobre los mismos campos. `core_fiftynine.rules_ctx`
es un atajo: `"H"` deja el código como estaba y `"lit"` aplica la regla de la literatura de P47.

**Por qué en P47 el cambio es pequeño en unos sitios y grande en otros.** En P47 no hay línea de
Wilson en el plano 2, así que la carga R corregida del plano 2 es la misma que la antigua
(R931). Lo que cambia es:

* **la forma de la ley:** antes se pedía Σ R₂ = 1 exacto (o con saltos de ±1, ±2), ahora
  Σ R₂ ≡ 1 módulo 3;
* **los planos 1 y 3**, con correcciones γ. Por eso aparecen términos nuevos de grado 4,
  θ·θ·θ·θ³ (R932), que la regla H prohibía.

## 2. Los Yukawas no cambian (R940)

Para un término cúbico la regla de la literatura pide momento H exacto en cada plano (N̄_R = 0,
porque L − 3 = 0) y la ley R módulo (6, 3, 2) con las correcciones. He comparado las ternas
permitidas con las dos reglas (`cubic_sets`):

* **up, 10̄ 10̄ 5̄** (lectura conjugada de las familias): las mismas 14 ternas. Son el acoplamiento
  θ³θ³U2, diagonal en las dos copias del plano 1 (#47, #48) con el 5̄ de U2 (#4), y 12 de tipo
  θθθ⁴ con la regla Z3 del plano 2;
* **down y leptón cargado, 10̄ 5 5**: las mismas 24 ternas;
* **las masas cúbicas de los pares vector-like**: rango 11 con las dos reglas, también dejando que
  todos los singletes tengan vev.

**Por tanto el Yukawa del top y_t = g sobrevive** (R825, R834 en su parte renormalizable,
R841 (d), R842). El coeficiente g sigue siendo el argumento de CFT de R834, no un correlador
calculado.

*Estado:* comprobado por código (prueba `test_r940_yukawa_cubics_unchanged`).

## 3. El vacío mínimo no cambia, a ningún orden (R941)

El vacío mínimo es Φ, Φ̄ diagonales más el singlete FI S0 (R830). Con la regla nueva:

* el informe de `minimal_vacuum_report` es **idéntico**: ningún término F, ningún invariante puro,
  rango 11 de 23 pares y 12 pares ligeros;
* **el argumento a todo orden se mantiene.** Todas las vevs tienen R₂ = 0, así que un monomio de
  vevs tiene Σ R₂ = 0, que no es ≡ 1 mod 3: está prohibido a cualquier orden. Para un término de
  masa A·B·M (M de vevs) hace falta R₂(A) + R₂(B) ≡ 1 mod 3. He comprobado que en P47 esa suma
  está siempre entre 0 y 2 para todos los pares 5–5̄ y 10–1̄0. Entre 0 y 2 el único valor ≡ 1
  mod 3 es el 1, así que la regla nueva elige **exactamente los mismos pares** que la antigua;
* **el adjunto** (en Φ, Φ̄, con R₂ = 0) sigue sin masa a todo orden en este vacío.

*Estado:* comprobado por código (`test_r941_minimal_vacuum_unchanged`); el argumento a todo orden
es la aritmética del plano 2.

## 4. Los vacíos extendidos sí cambian (R942)

**V9 y V12 dejan de ser planos.** core-48 había encontrado V9 (9 singletes con vev, plano hasta
orden 7) y V12 (plano hasta orden 5). Con la regla nueva:

* **V9** tiene un invariante puro de orden 4 y términos F_X de orden 4 para seis singletes de θ
  sin vev;
* **V12** también tiene un invariante puro y términos F_X de orden 4.

La causa son los términos θθθθ³ que la regla H prohibía.

**Una búsqueda nueva.** He repetido el programa entero de core-48/core-55 (`mass_milp`) con el
catálogo de la literatura. Las condiciones:

* planitud D de Cartan con el FI;
* planitud F término a término frente al catálogo hasta grado 6;
* masas hasta orden 6.

Resultados (3 semillas, 150 s cada una; ninguna llega a demostrar el óptimo):

| regla | pares con masa (de 23) |
|---|---|
| H (antigua, mismo código) | 20 |
| literatura | **18** |

**El mejor vacío, V16.** Sus vevs:

* singletes de θ: #13, #15, #16, #20, #21, #22, #32;
* singletes de θ³: #59, #67, #68, #69, #84, #85, #89;
* el FI: S0 (#82, #83);
* más Φ y Φ̄.

Comprobado con `check_vacuum` y la regla nueva, con monomios de hasta 10 singletes y cualquier
número de Φ:

* **es plano en D** con el FI;
* **es plano en F hasta orden 10**; los primeros invariantes puros y términos F_X aparecen a
  orden 11;
* **las masas de los 20 pares 5 + 5̄**: rango 11, 14, 18, 19 y 20 a órdenes 3, 4, 6, 8 y 9. Todos
  tienen masa a orden 9;
* **los 3 pares 10 + 1̄0**: solo uno tiene masa antes de orden 11 (sección 6);
* **el adjunto** sigue sin masa: el vacío es plano término a término y la simetría R₂ es exacta
  (R943).

*Estado:* comprobado por código (`test_r942_v9_v12_not_flat_v16_flat`;
`scripts/core59_recheck.py milp` y `v16`). La cifra de 18 pares es una cota inferior del óptimo.

## 5. La simetría R del plano 2, hasta grado 9 y más allá (R943)

**Grado 8 y 9.** El catálogo de singletes de P47 con la regla nueva (43 singletes, sin Φ) tiene:

| grado | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| términos | 54 | 54 | 1530 | 702 | 15 552 | 16 701 |
| Σ R₂ | 1 | 1 | 1 | 1 | 1 | 1 |

En todos los términos la suma de R₂ vale exactamente 1. El sistema N r = 1 (una carga R con
valor 1 en cada término) tiene solución con residuo menor que 10⁻¹¹. **La simetría R es exacta
hasta grado 9.** La regla H daba 11 142 términos a grado 8 y 6660 a grado 9. Ha tardado 40 s con
un proceso.

**Un argumento a todo orden.** En P47 los únicos singletes con carga en el plano 2 son los 21 de θ,
con R₂ = 1/3 cada uno (los otros 22 tienen R₂ = 0). Si un término tiene n_θ singletes de θ,
Σ R₂ = n_θ/3. La ley de la literatura pide n_θ/3 ≡ 1 mod 3, es decir n_θ = 3, 12, 21, … El valor
simétrico es n_θ = 3 (Σ R₂ = 1). **Romper la simetría exige al menos 12 singletes de θ.** Con la
regla H bastaban 6 (Σ R₂ = 2, que H dejaba pasar porque admitía Δ₂ = ±1).

**El grado exacto de la primera rotura.** Todas las reglas son lineales en las multiplicidades,
con variables enteras de holgura:

* invariancia gauge: peso total cero;
* Z6: Σ k = 6a;
* grupo espacial del plano 2: Σ k·j = 3b;
* grupo espacial del plano 3: Σ a₅ = 2c₅ y Σ a₆ = 2c₆;
* las tres leyes R corregidas;
* momento H: Σ q^i − 1 = s_i ≥ 0.

Un programa entero (`first_r_breaking`, HiGHS) minimiza el grado con Σ R₂ = 4. El resultado:

* **la primera rotura está a grado 16**, con 12 singletes de θ y 4 de θ³. El óptimo está
  demostrado (la cota dual es 16), y el monomio certificado pasa `rules_ok_lit`;
* permitir (ΦΦ̄)^p con p hasta 20 no lo cambia;
* la prueba de control con Σ R₂ = 1 da el grado 4 del catálogo;
* **con los tripletes ocultos** (solo la condición necesaria de peso cero; la contracción de SU(3)
  no se ha comprobado) la cota es grado ≥ 10. Con la regla H era 7.

**Qué significa.** Con la regla H la simetría R se rompía a grado 10 (R860, R863, R866). Ahora
aguanta hasta grado 15. Para que un término que la rompe compita con los de grado 4–6 hacen falta
vevs aún más cerca de la escala de la cuerda. **El no-go de P47 (R863: no hay vacío controlado con
adjunto masivo) sale reforzado.**

*Estado:* comprobado por código (`test_r943_first_r_breaking_degree`;
`scripts/core59_recheck.py catalogue`).

## 6. Doblete-triplete, el sector 10 + 1̄0 y el top (R944, R945)

**Doblete-triplete y la «ceguera» de las reglas** (R944). Las reglas solo ven los campos (sus
cargas corregidas), nunca la componente de SU(5)₂. Por eso los argumentos de R833, R864 y R881
pasan intactos a la regla nueva. Comprobado:

* en el vacío mínimo, los 17 pares 5–5̄ con masa tienen la misma estructura en todas sus
  componentes;
* en V16 las componentes de los pares 5–5̄ y 10–1̄0 son ciegas.

La separación doblete-triplete sigue necesitando un ajuste fino, y Q no se separa de U y E.

**El sector 10 + 1̄0 en V16** (R945), con hasta 7 singletes:

* el 10 de θ³ (#54) se empareja con el 1̄0 de θ #14 a orden 9 y con #61 a orden 11;
* con los 1̄0 de θ³ que llevan el top (#47, #48) solo a orden 13;
* los otros dos 10 (#55, #56) solo a orden 13.

Hasta orden 10, que es la zona plana de V16, **solo un par 10 + 1̄0 tiene masa**. Además:

* **la degeneración top–charm no se levanta.** El único término up-type (con hasta 6 singletes) es
  g·1₂ sobre #47 y #48. En V9/V12 el #54 se llevaba una combinación de #47 y #48 a orden 6–8, y
  quedaba un solo top pesado; en V16 eso no pasa antes de orden 13;
* **un Q ligero seguiría mezclándose con el top:** #54, #55 y #56 están en la misma clase que #47
  y #48 en el grafo de masas (la conclusión de R880 sobrevive). Los 1̄0 #24 y #34 quedan aislados.

*Estado:* comprobado por código (`test_r944_component_blindness_in_v16`, `ten_sector`). V16 es el
mejor vacío encontrado, no el óptimo demostrado.

## 7. Veredicto (R946) y cambios en el registro

**Sobrevive sin cambios:**

* el Yukawa del top y_t = g y los cúbicos down/leptón (R825, R834 cúbico, R841 (d), R842 → R940);
* el vacío mínimo y sus 12 pares ligeros (R830, R831 → R941);
* el adjunto sin masa a vevs controlados (R863);
* el doblete-triplete como ajuste fino, y Q no separado de U, E (R833, R864, R881 → R944).

**Cambia:**

* V9 y V12 no son vacíos. El mejor vacío plano da masa a los 20 pares 5 + 5̄, pero a lo sumo a uno
  de los tres pares 10 + 1̄0, y no levanta la degeneración top–charm (R942, R945);
* la simetría R aguanta hasta grado 15 en vez de 9 (R943).

**En el registro:**

* **sustituidos:** R832 por R942, R834 y R882 por R945, R835 y R866 por R946;
* **siguen activos con una nota `survives`:** R833 y R880 (respecto a R832; R880 también respecto a R834), R883 (R866) y R885
  (R882). R863 no necesita nota nueva: su rotura de R₂ «a grado 10» pasa a grado 16 (R943), lo que refuerza su conclusión.

**No revisado aquí:** los resultados del punto E8 × E8 con k_Y = 5/3 (core-35, R671–R673, y
core-40, R750–R755). Usan la regla H en otro modelo; los cúbicos con momento H exacto deberían
coincidir (como en P47), pero los términos de orden superior de R673 («grado 5 con la regla H») no
los he comprobado.

**Para la línea de investigación.** P47 queda un poco peor que con la regla H. Con supersimetría
espacio-temporal la unificación de un lazo sigue necesitando el adjunto a ~6 · 10¹⁵ GeV (R865), y
eso exige romper la simetría R a grado 16 con vevs del orden de M_cuerda. Sin supersimetría, la
ventana de un Q ligero (core-52/53) sigue siendo un ajuste fino. Además, los pares 10 + 1̄0 quedan
más ligeros: en el vacío plano dos de los tres pares no tienen masa hasta orden 13 o más, así que
pesarían como mucho ~ε¹¹ M_cuerda.

## 8. Siguiente paso

1. **Optimizar del todo el programa entero del vacío** (más tiempo, o una formulación más
   pequeña) para convertir «18 pares» en un óptimo demostrado.
2. **Revisar R671–R673 y R750–R755** (punto E8 × E8 5/3) con la regla nueva.
3. **Mirar las contracciones de SU(3) de los tripletes ocultos** a grado 10: si existen, rompen la
   simetría R antes que los singletes.
4. **Volver a la línea 6A (V\*)** con la regla correcta desde el principio.

## Referencias

* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137.
* N. G. Cabo Bizet, T. Kobayashi, D. K. Mayorga Peña, S. L. Parameswaran, M. Schmitz, I. Zavala,
  arXiv:1301.2322.
* H. P. Nilles, S. Ramos-Sánchez, M. Ratz, P. K. S. Vaudrevange, arXiv:1308.3435.
* A. E. Nelson, N. Seiberg, *R-symmetry breaking versus supersymmetry breaking*, hep-ph/9309299.

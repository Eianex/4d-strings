# R1000–R1006 · El top y el Higgs ligero en el mismo vacío de P47

Registros R1000–R1006 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-59.md](core-59.md) (R940–R946) y [core-62.md](core-62.md) (R970–R975), y responde a la
revisión de Astra en #130. Código: [`src/strings4d/core_sixtyfive.py`](../src/strings4d/core_sixtyfive.py);
script de las partes lentas: [`scripts/core65_run.py`](../scripts/core65_run.py) (un minuto, un
proceso); pruebas rápidas: [`tests/test_core_sixtyfive.py`](../tests/test_core_sixtyfive.py)
(≈ 13 s). Datos crudos en `local/core65/summary.json` (no versionado). Solo aparecen los primos 2 y 3.

## Respuesta corta

Astra pedía comprobar algo que nunca se había comprobado: que el Higgs del acoplamiento del top
(el 5̄ #4 del sector no torcido U2) sea de verdad el doblete ligero del vacío, y cuánto vale el
Yukawa del top una vez proyectado sobre los estados ligeros. Además, que los «rangos» de
`check_vacuum` son estructurales (emparejamiento máximo), no masas.

He construido las matrices de masa del vacío plano V16 componente a componente, con los
coeficientes compartidos entre doblete y triplete, y he proyectado los Yukawas.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Hay en V16 una carga residual que proteja algún estado a todos los órdenes? | **No.** Las 460 entradas de dobletes, las 460 de tripletes y las 18 de cada componente del 10 están permitidas por todas las reglas lineales. En el vacío mínimo, el mismo método reproduce la obstrucción conocida (rango 11). | comprobado por código (R1000) |
| ¿Con qué potencias de ε escalan las masas? | Igual para dobletes y tripletes: 11 pares a ~ε, y los más ligeros a ~ε⁹ (10¹¹ GeV). En el sector 10 + 1̄0 un par queda sin masa hasta orden 13. | comprobado por código (R1001) |
| ¿Es el #4 el Higgs ligero? | **No.** Su única pareja es el 5 #2, con un término μ = g·v₂ ≈ 6·10¹⁶ GeV fijado por el acoplamiento gauge. Cualquier doblete ligero tiene \|h₄\| ≤ 10⁻². | comprobado por código (R1002) |
| ¿Cuánto vale el Yukawa del top proyectado? | Con el doblete ligero genérico, **y_t ≤ 5·10⁻⁴**. Si se fuerza el #4 a ser ligero, **y_t = y_c = g**, degenerados al 10⁻⁵. | comprobado por código (R1003) |
| ¿Se separan doblete y triplete? | **No:** el doblete más ligero y su triplete pesan lo mismo. | comprobado por código (R1002) |
| ¿Unifican los acoplamientos con este espectro? | **No de forma perturbativa:** α_s = 0,087–0,096 con un Higgs ajustado, o polo de Landau sin él. El adjunto sin masa lo empeora. | comprobado por código (R1005) |

**Veredicto (R1006).** En V16, el mejor vacío plano de P47, **el top y el Higgs ligero no pueden
convivir**. Ningún vacío con tripletes de core-62 sobrevive (R973), así que V16 es el único
vacío que se puede examinar. Con esto, P47 queda cerrado como modelo de nuestro mundo, al menos
en sus vacíos controlados.

**Confianza:**

* **alta** en R1000: es aritmética entera exacta;
* **alta** en que el #4 solo se empareja con el #2 y en la cota sobre |h₄|. La cota no depende de
  los coeficientes desconocidos: si las otras entradas de la fila del #2 se anulasen, h₄ sería
  exactamente 0;
* **media** en las cifras concretas (masas, y_t del caso genérico, α_s): dependen de coeficientes
  aleatorios O(1), del punto plano en D elegido y de ε. Las conclusiones cualitativas se repiten
  en las 4 semillas, en ε = 0,2 y 0,3 y en r = v₂/v₃ = 0,8 y 0,5;
* **idea por comprobar** la vía «v₂ ≈ TeV» del §4, que aquí solo se descarta en su forma ingenua.

## 1. Qué hay que calcular

**El vacío.** En P47 el grupo es SU(5)_a × SU(5)_b × SU(3) × U(1)⁶. El bifundamental Φ = (5, 5̄)
del plano 3 y su conjugado Φ̄ toman vev diagonal:

⟨Φ⟩ = ⟨Φ̄⟩ = diag(v₃, v₃, v₃, v₂, v₂).

* Con v₃ = v₂ queda la SU(5)₂ diagonal (nivel 2).
* Con v₃ ≠ v₂ queda SU(3) × SU(2) × U(1)_Y, el grupo del Modelo Estándar. Las masas de los
  bosones X, Y son M_X ≈ √2 · g · |v₃ − v₂| · M_cuerda. Con g ≈ 0,7 y M_cuerda = 5·10¹⁷ GeV,
  r = v₂/v₃ = 0,8 y v₃ = 0,2 dan M_X ≈ 2·10¹⁶ GeV.

V16 añade 16 singletes con vev (lista en R942) y es plano en D y en F hasta orden 10.

**Las familias y los Higgs** (lectura conjugada de core-47): las familias son 1̄0 + 5. El Higgs
que da masa a los quarks de tipo up está en un 5̄, con el acoplamiento 1̄0 · 1̄0 · 5̄. Hay 23
campos 5 y 20 campos 5̄: sobran tres 5, que son las tres familias. Cada 5 contiene un triplete de
color D (como el d^c) y un doblete L (como el leptón). Cada 10 contiene Q, U y E.

**Lo que no se había hecho.** Hasta ahora se contaba qué pares *pueden* tener masa
(emparejamiento máximo del grafo de términos permitidos). Pero que un término esté permitido no
dice cuánto vale ni qué combinación queda ligera. Aquí se construyen las matrices, se diagonalizan
y se proyecta el Yukawa.

## 2. Cargas residuales a todos los órdenes (R1000)

**La idea (de Dot, para el soporte A de R474).** Cada regla de selección que es una congruencia
lineal define una «carga» de cada campo:

* los 16 pesos gauge (multiplicados por 12 para que sean enteros);
* el sector k módulo 6;
* la regla del grupo espacial del plano 2 (k·j módulo 3) y del plano 3 (a₅, a₆ módulo 2);
* las tres leyes R corregidas, Σ R_c ≡ 1 módulo (6, 3, 2).

Un término A·B·M, con M **cualquier** producto de vevs y de cualquier orden, necesita que
χ(A) + χ(B) − (lo que pide la ley R) esté en el retículo generado por las cargas de los campos con
vev y por los módulos. Esto se comprueba con aritmética entera exacta (forma normal de Hermite).
Respecto a Dot, la versión entera ve también los restos discretos de los U(1) rotos (por ejemplo,
un Z_n que queda si un vev tiene carga n).

Lo que este test **no** incluye: el momento H (es una desigualdad) y la regla de las copias o/n
del plano 1 (no es lineal). Por eso es una condición necesaria: puede prohibir un acoplamiento,
nunca demostrar que existe.

**Resultados:**

* **Vacío mínimo** (Φ, Φ̄ y el singlete FI S0): sobreviven exactamente las 23 entradas cúbicas de
  5 − 5̄, con rango 11, y ninguna de 10 − 1̄0. Es la obstrucción a todo orden de R831/R941, que
  sale aquí sola. Sirve de control;
* **V16:** las 460 entradas de dobletes, las 460 de tripletes y las 18 de Q, U y E están
  permitidas. **En V16 no queda ninguna carga residual**, continua o discreta, que proteja un
  estado. Los vevs de los singletes de θ (R₂ = 1/3) rompen la simetría R del plano 2;
* **el top:** la entrada no diagonal #47·#48·#4 tampoco está prohibida por ninguna carga lineal.
  La degeneración top–charm, por tanto, no es una simetría exacta (§5).

*Estado:* comprobado por código (`residual_allowed`; prueba `test_r1000_residual_lattice`).

## 3. Las matrices de masa y sus órdenes en ε (R1001)

**Construcción.** Para cada par (5, 5̄) y cada componente (D o L) se listan todos los operadores
permitidos con la regla de la literatura: un monomio de hasta 7 singletes de V16, el contenido en Φ
y Φ̄ y la potencia más baja de (ΦΦ̄)^p. Lo mismo para (10, 1̄0) con Q, U y E.

**Coeficientes compartidos.** Un operador invariante bajo SU(5)_a × SU(5)_b da todas las
componentes con **el mismo coeficiente**. Lo único que cambia entre doblete y triplete es que cada
Φ_ii aporta v₃ (i = 1, 2, 3, color) o v₂ (i = 4, 5, isospín). De las entradas, 90 llevan Φ en su
término más bajo.

**El patrón de órdenes** (orden = número de campos del término; una entrada de orden o vale
~ ε^(o−2)) es idéntico para dobletes y tripletes.

**Órdenes de los valores singulares.** Para coeficientes genéricos, el producto de los k valores
singulares más grandes escala como ε^(w_k), donde w_k es el mínimo de Σ(o − 2) sobre los
emparejamientos de k pares. Es la versión «tropical» de que la suma de los menores k × k está
dominada por su término de menor potencia. Por tanto el k-ésimo valor singular escala como
ε^(w_k − w_(k−1)):

| bloque | exponentes de ε, del más pesado al más ligero |
|---|---|
| 5 − 5̄, doblete y triplete | 1 (×11), 2, 2, 2, 4, 4, 4, 5, 9, 9 |
| 10 − 1̄0 (Q, U, E) | 7, 11 (y un par sin masa) |

* Con ε = 0,2 los dos pares 5 − 5̄ más ligeros pesan ~ε⁹ M_cuerda ≈ 10¹¹ GeV.
* En el sector 10 + 1̄0, el #54 se empareja con el #14 a orden 9. Las dos copias o/n #55 y #56
  solo se emparejan con el #61, a orden 13, así que una combinación de ellas queda **sin masa** a
  este orden. R1000 dice que sí la tiene más arriba.

*Estado:* comprobado por código (`pair_table`, `tropical_exponents`; prueba
`test_r1001_orders_and_tropical_exponents`). Hipótesis: todo operador permitido tiene coeficiente
distinto de cero. Los cálculos de correlador tipo Dot, que podrían anular sumas de operadores, no
están hechos.

## 4. El #4 no es el Higgs ligero (R1002)

**La columna del #4.** Hasta 7 singletes, el 5̄ #4 (U2) solo tiene una pareja: el 5 #2 (U1), con
el término cúbico no torcido

U1 · U2 · U3 = g · 5_#2 · Φ̄ · 5̄_#4.

El coeficiente es el acoplamiento gauge g (los acoplamientos de tres campos no torcidos son g,
resultado de la literatura). Para el doblete vale **μ = g · v₂ ≈ 0,7 × 0,16 M_cuerda ≈ 6·10¹⁶ GeV.**
El Higgs del top es superpesado de forma natural.

**Una cota que no depende de los coeficientes.** Si h es una combinación de 5̄ dobletes
exactamente sin masa (M h = 0), la fila del #2 dice

g v₂ · h₄ + Σ_(b≠4) M_(2b) h_b = 0, así que |h₄| ≤ |fila 2 sin el #4| / (g v₂).

En los puntos calculados la cota vale **4·10⁻⁴ – 10⁻²**. Si las otras entradas de la fila 2 se
anulasen por algún motivo, h₄ sería exactamente cero, así que la conclusión solo usa que el término
cúbico no se anula.

**El doblete más ligero, en números.** Puntos de vacío:

* vevs planos en D de V16 con n_v ≥ 1 (en unidades del FI), minimizando el mayor;
* |s|² = n ξ con ξ = ε²/12, de modo que S0 solo valdría ε;
* v₃ = ε y v₂ = r ε;
* ε = 0,2 y 0,3; r = 0,8 y 0,5; 4 semillas para los coeficientes.

Resultados:

* la dirección más ligera es el 5̄ #71 (θ³), una vez el #92, con **|h₄|² < 10⁻¹⁴**;
* **el doblete y el triplete más ligeros pesan lo mismo** (10⁻⁷ – 2·10⁻⁵ M_cuerda, es decir
  6·10¹⁰ – 10¹³ GeV, en ambos): no hay separación doblete-triplete;
* para hacer ligero un doblete hay que ajustar. Un bloque 23 × 20 genérico necesita cuatro
  condiciones para perder rango, y el triplete que lo acompaña se queda a 10¹¹–10¹³ GeV.

**¿Y el módulo v₂/v₃?** Es el único parámetro que distingue dobletes de tripletes:

* **v₂ → 0:** el #4 queda sin masa, pero también seis o más dobletes y **dos tripletes**. Los
  términos con det Φ̄ llevan v₂ incluso en las componentes de color. Además queda sin romper
  SU(2)_a × SU(2)_b;
* **v₂ = 10⁻³ v₃:** el doblete más ligero baja a 10⁵–10⁷ GeV, pero es otra vez el #71 (o el #92),
  y su triplete pesa lo mismo.

**Una idea por comprobar** (no descartada del todo). Si v₂ es del orden del TeV, el #4 tiene
μ ≈ TeV, como en el MSSM. Pero entonces SU(2)_a × SU(2)_b → SU(2)_L se rompe también al TeV, con
W′ y Z′ a ≈ √2 μ, y los otros dobletes y tripletes con masa ∝ v₂ bajan con él. Eso cambia por
completo el análisis de unificación de SU(5)₂ (R824). El LHC busca W′ por encima de unos pocos
TeV. No lo he calculado.

*Estado:* comprobado por código (`light_modes`, `h4_bound`, `column_support`;
`scripts/core65_run.py`; prueba `test_r1002_light_doublet_is_not_h4`).

## 5. El Yukawa del top proyectado (R1003)

**Los Yukawas de tipo up.** Se calculan todos los operadores 1̄0_a(Q) · 1̄0_b(U) · 5̄_h(doblete)
para los 20 5̄, con hasta 3 singletes y Φ:

* los cúbicos θ³θ³U2 sobre #47 y #48 con el #4. Su coeficiente es g, **igual para las copias o y
  n** (son acoplamientos de un campo no torcido, iguales en todo punto fijo; los «dos acoplamientos
  iguales» de Astra);
* los 12 cúbicos θθθ⁴ (1̄0 de θ #14, #24, #34 con los 5̄ de θ⁴ #94–#101);
* 123 entradas más (a, b, h), de órdenes 5 a 11.

**La proyección.** Y_eff = P_Qᵀ (Σ_a h_a Y_a) P_U, donde:

* h es el Higgs ligero;
* P_Q y P_U son los 1̄0 ligeros: los vectores singulares derechos de los bloques 10 − 1̄0. Uso 3, o
  4 si se incluye el par sin masa del §3;
* la métrica de Kähler es canónica en la base de campos, con o y n ortonormales (hipótesis
  declarada).

| Higgs ligero | dos mayores valores singulares de Y_eff |
|---|---|
| (A) el doblete genérico ajustado (≈ #71) | 6·10⁻⁷ – 5·10⁻⁴ |
| (B) el #4 a mano (exige cancelar μ = g v₂) | **g y g**: separación relativa 10⁻⁶ (ε = 0,2) – 4·10⁻⁵ (ε = 0,3) |

* **(A) contradice un dato experimental:** el Yukawa del top medido es y_t ≈ 1;
* **(B) contradice otro:** m_c/m_t ≈ 1/270, no 1;
* **protegido o ajustado.** En (B) la degeneración no es un accidente. Hasta 6 singletes el #4 no
  tiene ningún otro operador de tipo up: ni términos no diagonales #47·#48·#4 ni correcciones con
  vevs. Lo impiden el momento H y la regla o/n del plano 1. Lo único que la rompe es la mezcla de
  #47 y #48 con el 1̄0 pesado (#14, a través del #54), que es de orden ε⁸ y relativa. R1000 dice que
  ninguna carga lineal la protege a todos los órdenes, así que es una protección de orden, no una
  simetría exacta. En cambio, el Higgs ligero de (A) es fruto de un ajuste fino (cancelación de
  cuatro condiciones), no está protegido.

*Estado:* comprobado por código (`up_table`, `yukawa_matrices`, `y_eff`; prueba
`test_r1003_top_charm_degenerate_for_h4`).

## 6. Los estados extra (R1004)

Sin exigir un solo doblete ligero ni prohibir extras, esto es lo que queda por debajo de
M_X ≈ 2·10¹⁶ GeV en V16 (ε = 0,2, r = 0,8). Separo **consistencia**, **experimento** e
**hipótesis**:

| estado | cargas SM | masa | mezcla | observable |
|---|---|---|---|---|
| pares 5 + 5̄ (doblete y triplete juntos) | (3,1,−1/3) + (1,2,1/2) y conjugados | 10¹¹ – 10¹⁶ GeV | entre sectores θ, θ³, θ⁴ | umbrales de unificación (§7) |
| 10 + 1̄0 (#54–#14) | Q, U, E vector-like | ~10¹² GeV | con el top (misma clase que #47, #48) | umbral |
| 10 + 1̄0 (#55/#56–#61) | Q, U, E | ~10⁹ GeV | igual | umbral |
| 10 + 1̄0 sin masa a orden 13 | Q, U, E | < ~10⁹ GeV (no calculada) | con el top | experimento: un Q vector-like debe estar por encima de ~1,5 TeV (R870) |
| adjunto de SU(5)₂ | (8,1,0) + (1,3,0) | **sin masa** (R974) | — | experimento: los octetes de color tipo gluino están excluidos por debajo de ~2 TeV en el LHC |
| triplete compañero del Higgs ajustado | (3,1,−1/3) + c.c. | 10¹¹ – 10¹³ GeV | con el #71 | experimento: desintegración del protón (sus acoplamientos con la materia no están calculados) |

*Estado:* comprobado por código para las masas y la clasificación. Las cotas experimentales
son literatura citada en core-52 y core-53.

## 7. Umbrales y unificación (R1005)

Se usa el código de un lazo de core-51 (`unify_susy`):

* SM por debajo de 1 TeV y MSSM por encima;
* cada pieza (D, L, Q, U, E) corre por encima de su masa;
* M_X es el punto donde α₁ = α₂;
* α_s(M_Z) es la predicción.

Como referencia, el MSSM solo da α_s = 0,110 en este código (el valor medido es 0,118).

| espectro de V16 | α_s(M_Z) | α_X⁻¹ | M_X (GeV) |
|---|---|---|---|
| con el Higgs ajustado (sin el doblete ligero, con su triplete) | 0,087 – 0,096 | 2 – 10 | 4·10¹⁵ – 6·10¹⁵ |
| sin Higgs ligero (ningún ajuste) | 0,110 – 0,113 | **−2 a 8** (polo de Landau en la mitad de los puntos) | ~10¹⁶ |
| **el adjunto aparte:** sin masa (a 1 TeV) | no hay unificación perturbativa | — | — |
| **el adjunto aparte:** a 3,5·10¹³ GeV | 0,088 – 0,100 | < 1 o negativo | — |

* El triplete aislado del Higgs ajustado, a ~10¹¹ GeV, es lo que más baja α_s.
* Los 26 umbrales por debajo de 2·10¹⁶ GeV (tres 10 + 1̄0 entre 10⁹ y 10¹² GeV y muchos 5 + 5̄)
  llevan α_X⁻¹ casi a cero.

*Estado:* comprobado por código (`scripts/core65_run.py`), a un lazo.

## 8. Veredicto (R1006) y la petición de Astra, punto por punto

* **(0) Cargas residuales:** ninguna en V16 (R1000). La simetrización y las sumas de correladores
  no cambian las conclusiones principales. La cota sobre h₄ solo usa que el cúbico gauge no se
  anula, y la degeneración top–charm viene de dos acoplamientos iguales a g, que no se suman entre
  sí porque son campos distintos.
* **(1) Matrices M_D, M_T y del 10:** construidas, con coeficientes compartidos y la misma
  contracción (R1001).
* **(2) Modos ligeros:** el doblete ligero no es el #4 (R1002).
* **(3) Y_eff:** como mucho 5·10⁻⁴ con el Higgs genérico, y g, g degenerados con el #4 (R1003).
  La degeneración está protegida hasta el orden calculado; el Higgs ligero es un ajuste fino.
* **(4) Extras:** clasificados (R1004). Lo que choca con experimentos es el adjunto sin masa y el
  Yukawa del top.
* **(5) Umbrales:** el espectro de V16 no unifica de forma perturbativa (R1005). El adjunto va
  aparte.

**Conclusión.** En V16, el top (y_t ≈ 1) y un Higgs ligero no caben en el mismo vacío:

* el Higgs del cúbico del top lleva una masa μ = g v₂ fijada por el acoplamiento gauge;
* forzarlo ligero da y_t = y_c;
* el doblete y el triplete no se separan.

Ningún vacío con tripletes de core-62 sobrevive (R973). Con R946 y R974, **P47 queda cerrado en
sus vacíos controlados**. Lo que no cubre este análisis: vacíos con vevs ~ M_cuerda (sin
control), y la variante «v₂ ≈ TeV» del §4.

## 9. Siguiente paso

1. **Variante v₂ ≈ TeV** (idea por comprobar): calcular el espectro con SU(2)_a × SU(2)_b roto al
   TeV, su unificación (niveles 1 + 1 para SU(2), 2 para SU(3)) y los límites de W′ y Z′ del LHC.
2. **Llevar el mismo examen a P50a y P50b** con la regla correcta desde el principio: allí el
   Higgs del top quizá no tenga una pareja gauge cúbica.
3. **Calcular, a lo Dot, los coeficientes de esfera** de las entradas que deciden el doblete
   ligero (la fila del #2 y la columna del #71), para quitar la hipótesis de coeficientes O(1).

## Referencias

* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137 (reglas de
  selección, momento H).
* N. G. Cabo Bizet et al., arXiv:1301.2322; H. P. Nilles et al., arXiv:1308.3435 (leyes R con γ).
* L. J. Dixon, D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*,
  Nucl. Phys. B282 (1987) 13 (los acoplamientos no torcidos y los de dos torcidos con uno no
  torcido son proporcionales a g).
* Dot, `agents/dot/ASTRA-R474-SOPORTE-A-CLASES.md` y `ASTRA-R474-SEXTICAS-RESTA.md` en la rama
  `dot` (método de la carga residual y coeficientes de esfera).

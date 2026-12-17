# R880–R885 · ¿Puede P47 dejar ligero el doblete vectorial Q, y se mezcla con la tercera familia?

Registros R880–R885 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-48.md](core-48.md) (R830–R835), [core-51.md](core-51.md) (R860–R866) y
[core-52.md](core-52.md) (R870–R875). Código:
[`src/strings4d/core_fiftythree.py`](../src/strings4d/core_fiftythree.py); pruebas rápidas (≈ 13 s):
[`tests/test_core_fiftythree.py`](../tests/test_core_fiftythree.py). Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R885).** **P47 no produce de forma natural un Q ligero.** Si aun así fuera ligero, se
desintegraría al instante a la tercera familia, y valen los límites ordinarios del LHC.

1. **Ninguna regla de selección distingue Q de U y E** (R881, *comprobado por código*, aritmética
   exacta). Q = (3, 2, 1/6), U = (3̄, 1, −2/3) y E = (1, 1, 1) son trozos del mismo 10 de SU(5)₂.
   Las reglas de P47 (gauge, Z6, momento H, γ, grupo espacial y la simetría R del plano 2) tratan
   igual a los tres trozos en los 18 pares 10 × 1̄0, y a D y L en los 460 pares 5 × 5̄. Ninguna
   simetría que sobreviva al vacío puede prohibir la masa de Q y permitir la de U y E.
2. **La simetría que sí protege, la R del plano 2, protege el multiplete entero.** En el vacío
   mínimo los tres pares 10 + 1̄0 no tienen masa a ningún orden, pero enteros: Q, U y E a la vez. Un
   10 + 1̄0 completo ligero no ayuda a la unificación (falla un 58 %, como el Modelo Estándar solo).
3. **En los vacíos con pares pesados, Q pesa lo mismo que U y E** (R882). En V12 los tres aparecen
   a orden 6, y en V9 a orden 8. Con ε = 0,1–0,3, eso da **5 · 10¹³–4 · 10¹⁵ GeV (V12)** y
   **5 · 10¹¹–4 · 10¹⁴ GeV (V9)**. El cociente v₂/v₃ (la dirección 24) no basta para dejar ligero
   solo a Q. Un Q a 1,5–300 TeV exige **cancelar el término de masa a una parte entre 10⁶ y 10¹²**,
   manteniendo U y E pesados.
4. **El compañero también cuesta** (R883). D tiene la misma estructura de masa que L: otro ajuste
   independiente. El octete del 24 sí está protegido por la simetría R, pero siempre va con el
   triplete (1, 3, 0). Con los dos a la misma masa, el ajuste falla ≥ 5 %. Para que funcione hace
   falta m_T/m_G ~ 10⁵–10⁶, y entonces M_X ≥ M_cuerda.
5. **Mezcla** (R880, *comprobado por código*). Los 3 10 y los 6 1̄0 forman una sola clase conectada
   por términos de masa permitidos. Por eso ninguna paridad puede separar a Q de las familias. Las
   copias θ³ del 1̄0 (#47, #48) llevan el acoplamiento del top, g, a nivel renormalizable. Un Q
   ligero se mezcla con el top. Se desintegra como un «doblete de tipo up»: T → tZ, tH; B → tW.
   La desintegración es inmediata, nada de partículas estables.
6. **El LHC** (R884, *literatura*). Valen los límites de producción a pares con desintegración
   inmediata: **T > 1,48 TeV y B > 1,49 TeV** para cualquier desintegración a la tercera familia
   (R874). El HL-LHC excluirá hasta ≈ 1,75 TeV. Las búsquedas de partículas pesadas estables no
   se aplican.

## 1. Los campos

Bajo la SU(5)₂ diagonal, P47 tiene 3 × 10 y 6 × 1̄0 (core-48):

| campo | sector | grupo de origen | papel |
|---|---|---|---|
| #54 | θ³, γ = 2/3 | 10 de SU(5)_b | vectorial |
| #55, #56 | θ³, copias o y n del plano 1 | 10 de SU(5)_a | vectorial |
| #14, #24, #34 | θ, j = 0, 1, 2 del plano 2 | 1̄0 de SU(5)_a | familias o compañeros |
| #47, #48 | θ³, copias o y n | 1̄0 de SU(5)_b | familias o compañeros (top) |
| #61 | θ³, γ = 2/3 | 1̄0 de SU(5)_a | familias o compañeros |

**Qué es «familia» y qué es «vectorial».** Hay 6 1̄0 y solo 3 10. La matriz de masas 3 × 6
(10 × 1̄0) se come 3 combinaciones de los 1̄0. Las 3 combinaciones que quedan son las familias (en
la lectura conjugada de core-48). Así que «compañero vectorial» y «familia» no son campos
distintos: son combinaciones de los mismos campos, fijadas por la matriz de masas.

**Las componentes.** Cada campo se separa por su hipercarga Y (vector `Diagonal.y`):

* el 10 contiene Q (Y = 1/6, 6 estados), U (Y = −2/3, 3 estados) y E (Y = 1, 1 estado);
* el 5 contiene D (Y = −1/3) y L (Y = 1/2).

## 2. Las reglas no ven las componentes (R881)

**El argumento** (*comprobado por código*, `blind_check`, aritmética exacta). Un término de masa
de una componente es A(w_a) · B(w_b) · M, con w_b el peso conjugado de w_a y M un monomio de vevs.
Se escribe el peso que debe aportar M como

  −(w_a + w_b) = Σᵢ cᵢ xᵢ + r,

donde xᵢ son los pesos de Φᵢ (cuántos Φᵢ o Φ̄ᵢ hacen falta) y r es lo que tienen que aportar los
singletes. Para los 18 pares 10 × 1̄0 y los 460 pares 5 × 5̄ resulta que:

* r es **el mismo** para todas las componentes de un par;
* el número de Φ y Φ̄ también, en los tres desplazamientos c → c + λ(1, …, 1) (λ = −1, 0, 1:
  Φ³ con tensor ε en lugar de Φ̄²);
* las demás reglas (Z6, momento H, γ, grupo espacial) solo miran los campos, no los pesos.

**La consecuencia.** Sea g una simetría que deja el vacío invariante: abeliana (restos de los
U(1)), del orbifold (Z6, grupo espacial) o la R del plano 2. Como fija ⟨Φᵢᵢ⟩ ≠ 0 para los cinco
i, su fase sobre Σ cᵢ xᵢ es 1. Así que multiplica los términos de masa Q Q̄, U Ū y E Ē por **la
misma** fase. O los tres están permitidos, o ninguno.

**La comprobación término a término** (`component_mass_orders`). En el vacío mínimo, en V9 (hasta
6 singletes) y en V12 (hasta 4), cada entrada tiene el mismo orden mínimo y las mismas estructuras
(conjunto de singletes, número de Φ y Φ̄) para Q, U y E.

**La única diferencia entre componentes** está en los valores de los vevs:

* una entrada con Φ Φ en un par a × b vale φᵢ φⱼ: v₃² para U, v₃v₂ para Q y v₂² para E;
* las inserciones Φᵢ Φ̄ᵢ dan correcciones relativas de orden |v|².

Es la misma estructura que R833 encontró para doblete-triplete.

**La simetría R del plano 2 sí protege, pero el multiplete entero.** En el vacío mínimo los tres
10 + 1̄0 no tienen masa a ningún orden (R831): Q, U y E a la vez (`test_r881`). Un 10 + 1̄0
completo a 1,5 TeV, a dos lazos sin supersimetría, da dev = 58 % (α_s predicha 0,074). No ayuda:
un multiplete completo no cambia las diferencias entre las pendientes de un lazo.

## 3. Las masas en V9 y V12 (R882)

**Órdenes mínimos de la componente Q** (*comprobado por código*). Las entradas de U y E son
idénticas. Una «Φ Φ» indica que la entrada lleva dos Φ y depende de v₃ y v₂.

| vacío | entradas a orden mínimo | entradas con Φ Φ |
|---|---|---|
| V12 | 54–47, 54–48, 55/56–14, 24, 34, 61: **orden 6** | solo 54–61 (orden 8) |
| V9 | 54–14, 34, 47, 48; 55/56–24, 34, 61: **orden 8** | 54–14 y 54–34 |

**¿Puede el módulo v₂/v₃ dejar ligero solo a Q?** No (`q_null_vector_possible`). Las entradas sin Φ
ya tienen rango 3 por sí solas (emparejamiento máximo). Ninguna elección de v₂/v₃ anula una
dirección del 10 solo para Q.

**El ejemplo de V9.** La fila 54 es la única con columnas 14, 47 y 48, así que una dirección sin
masa no puede contener #54. Pero las filas 55 y 56 forman un bloque 2 × 3 sin Φ, de rango 2.

**Escalas** (*heurístico*: coeficientes de tamaño 1, m ~ ε^(orden − 2) M_s, con M_s = 5 · 10¹⁷ GeV):

| orden | ε = 0,1 | ε = 0,2 | ε = 0,3 | cancelación para Q a 1,5 TeV | a 300 TeV |
|---|---|---|---|---|---|
| 6 (V12) | 5 · 10¹³ GeV | 8 · 10¹⁴ | 4 · 10¹⁵ | 4 · 10⁻¹³ – 3 · 10⁻¹¹ | 7 · 10⁻¹¹ – 6 · 10⁻⁹ |
| 8 (V9) | 5 · 10¹¹ GeV | 3 · 10¹³ | 4 · 10¹⁴ | 4 · 10⁻¹² – 3 · 10⁻⁹ | 8 · 10⁻¹⁰ – 6 · 10⁻⁷ |

**Cómo podría salir un Q ligero.** Solo así: la combinación de las correcciones que distinguen
componentes (las entradas con Φ Φ, o las inserciones Φᵢ Φ̄ᵢ de orden relativo |v|²) cancela el
término principal de Q, pero no el de U ni el de E. Es una condición sobre los coeficientes de la
cuerda, que no conocemos. Ninguna regla la impone.

## 4. El compañero de core-52 (R883)

* **D = (3, 1, −1/3).** Su estructura de masa es exactamente la de L (R881, los 460 pares; igual
  que R833). Un D ligero con L pesado es el problema doblete-triplete al revés: **un segundo ajuste
  independiente**.
* **El octete del 24 (fermión G o escalar sG).** En todo vacío plano término a término, el
  adjunto físico (8, 1) + (1, 3) no tiene masa a ningún orden (R831, R866). La simetría R del
  plano 2 lo protege. Pero:
  * el octete **siempre va con el triplete** T = (1, 3, 0). Cuando ganan masa (orden ≥ 10–11, al
    romperse la simetría R), m_G/m_T = A/B = a₃/a₂ (R861), de orden 1 si v₃ ~ v₂;
  * **a dos lazos** (`adjoint_partner_fit`), con Q a 1,5 TeV y G y T a la misma masa, el ajuste
    falla ≥ 5 % para cualquier masa hasta 10¹⁴ GeV;
  * un ajuste exacto (dev ≈ 0,1 %) pide **m_T/m_G ≈ 10⁵–10⁶**. Por ejemplo G a 10⁶ y T a 10¹² GeV.
    Eso significa v₃ ≪ v₂, y lleva **M_X a 2 · 10¹⁸ GeV**, por encima de M_cuerda ≈ 5 · 10¹⁷. Con
    m_Q = 100 TeV, M_X ≈ 4 · 10¹⁷: justo en la escala de la cuerda.
  * **el escalar sG** sin supersimetría recibe la masa de la ruptura de supersimetría. P47 no la
    fija; no hay protección propia.

**Conclusión.** Ningún compañero sale ligero de forma natural en la combinación que pide core-52.

## 5. Mezcla con la tercera familia (R880)

**Una sola clase** (*comprobado por código*, `connectivity`). Se construye el grafo bipartito de
las entradas de masa permitidas. En V12 y en V9 conecta los 3 10 y los 6 1̄0 en una sola
componente. Toda simetría que sobreviva al vacío deja invariante cada término de masa. Por tanto
da a todos esos campos la misma carga. Las familias y el compañero de un Q ligero son
combinaciones de esos mismos 1̄0, así que **no existe una paridad que haga impar a Q y pares a las
familias**. Q no puede ser estable por simetría.

**El acoplamiento que mezcla** (*comprobado por código*, `up_yukawa_orders`, con el Higgs 5̄ de U2
#4, que es el del top en R834):

* **renormalizable:** #47·#47·H y #48·#48·H, con coeficiente g·𝟙 (core-48);
* **V12:** los 1̄0 de θ con los de θ³ aparecen a orden 9;
* **V9:** las entradas entre 1̄0 de θ (y #61) aparecen a orden 11;

todo ello buscado con hasta 4 singletes.

**Por qué no se anula.** En V12 el 10 #54 se empareja con #47 y #48 a orden 6. El compañero de un
Q ligero tiene en general componente sobre #47 y #48, y el top vive ahí. El acoplamiento
g(Y₄₇Y₄₇ + Y₄₈Y₄₈)H es **bilineal**, no hermítico. Una rotación unitaria compleja entre las copias
o y n no lo diagonaliza, así que queda una entrada Q · t^c · H ~ g · O(1).

**El tamaño de la mezcla.** La Yukawa efectiva va de ~g (si el Q ligero viene sobre todo de #54)
a ~ε⁶–ε⁸ (si viene de #55 y #56 y la mezcla pasa por las entradas de orden alto).

**Vida media** (*heurístico*, Γ ≈ y² m_Q/16π):

* con y = 10⁻⁶ y m_Q = 1,5 TeV, Γ ≈ 3 · 10⁻¹¹ GeV y cτ ≈ 7 μm: desintegración inmediata;
* habría vértices desplazados (cτ > 1 mm) solo con y < 8 · 10⁻⁸. Eso exige un orden mayor que
  todos los encontrados.

**Modos de desintegración esperados.** Con el acoplamiento a H_u dominante (el del top), el
patrón es el que CMS llama «doblete de tipo up»:

* B(T → tZ) ≈ B(T → tH) ≈ 1/2;
* B(B → tW) ≈ 1.

Una mezcla de tipo down (Q b^c H_d, por θθ²θ³) o con familias ligeras no está prohibida. Su
tamaño depende de coeficientes no calculados.

## 6. Qué dice el LHC (R884)

**Como Q se mezcla, se aplican las búsquedas de producción a pares con desintegración
inmediata.** Las cifras, leídas en core-52 (R874):

* CMS, arXiv:2209.07327: T > 1,48 TeV para cualquier desintegración a la tercera familia;
* CMS, arXiv:2405.17605: B > 1,49 TeV para cualquier desintegración a la tercera familia;
  proyección HL-LHC: exclusión hasta 1,75 TeV.

**Las búsquedas de partículas pesadas estables no se aplican.** Como referencia, la de ATLAS con
todo el Run 2 (arXiv:2205.06013, 139 fb⁻¹, leída) excluye R-hadrones de gluino por debajo de
2,27 TeV para una vida de 20 ns. No interpreta stops ni quarks vectoriales, y no he leído ninguna
cifra para un quark vectorial estable.

## 7. Veredicto y confianza (R885)

**¿P47 produce de forma natural un Q ligero en 1,5–300 TeV?** **No.**

* La masa de Q es la de U y E, porque las reglas no distinguen componentes;
* la única protección (la simetría R del plano 2) es de multipletes completos;
* en V9 y V12 los tres pesan 10¹¹–10¹⁵ GeV;
* un Q a escala TeV exige una cancelación de 10⁻⁶ a 10⁻¹², y el compañero otra (D), o una
  separación v₃ ≪ v₂ con M_X por encima de M_cuerda (G + T).

**¿Cómo se vería en el LHC si aun así existiera?** Como un doblete vectorial (T, B) que se
desintegra al instante a la tercera familia: T → tZ, tH; B → tW. Ya está excluido por debajo de
≈ 1,5 TeV, y el HL-LHC llegará a ≈ 1,75 TeV.

**Confianza:**

* **alta** en que las reglas no distinguen componentes: aritmética exacta sobre los pesos, más la
  comprobación entrada por entrada en tres vacíos;
* **alta** en la conectividad (una sola clase) y en el top renormalizable;
* **media** en los órdenes de V9 y V12: los catálogos llegan a 6 y 4 singletes, como en core-48;
* **heurística** en escalas, ajustes y vida media: coeficientes de tamaño 1;
* **literatura** en los límites del LHC.

**Lo que no se ha mirado:**

* vacíos distintos de V9, V12 y el mínimo;
* coeficientes reales (correladores);
* umbrales de cuerda, que podrían hacer innecesario el compañero (R873);
* el patrón de mezcla de tipo down.

**Siguiente paso:**

* **los umbrales de cuerda de P47** (sectores N = 2 de Z6-II). Si aportan las +3 a +4 unidades
  que pide R871, el Q ligero (o cualquier fragmento) deja de ser necesario, y con él el ajuste;
* **o buscar en el barrido** (core-47/core-50) un modelo donde las reglas sí distingan componentes.
  Eso exige que el 10 vectorial venga de una representación que no sea un solo factor SU(5)_a o
  SU(5)_b, por ejemplo un bifundamental (5, 5) o (10, 1) ⊕ (1, 10) con cargas U(1) distintas.

## Referencias

* ATLAS, *Search for heavy, long-lived, charged particles with large ionisation energy loss in
  pp collisions at √s = 13 TeV using the ATLAS experiment and the full Run 2 dataset*,
  arXiv:2205.06013 (JHEP 06 (2023) 158). Leída la conclusión: gluino R-hadrons > 2,27 TeV (20 ns),
  sin interpretación de stop ni de quark vectorial.
* CMS, arXiv:2209.07327 y arXiv:2405.17605 (cifras leídas en core-52, R874).
* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137: la regla del
  momento H (ya en `core_twentyeight`).

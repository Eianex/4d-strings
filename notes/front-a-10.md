# R1170–R1176 · Frente A-10: los quarks «abajo», la regla R comprobada y el ajuste de los acoplamientos

Registros R1170–R1176 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_a10.py`](../src/strings4d/front_a10.py), sobre [`front_a8.py`](../src/strings4d/front_a8.py)
y el motor cíclico de [`front_a3.py`](../src/strings4d/front_a3.py). Pruebas:
[`tests/test_front_a10.py`](../tests/test_front_a10.py) (las rápidas, unos segundos; las del modelo B con
`STRINGS4D_SLOW=1`, unos 8 minutos). Barrido reproducible:
[`scripts/front_a10_scan.py`](../scripts/front_a10_scan.py) (unos 25 minutos con una CPU). Continúa
[front-a-8.md](front-a-8.md) §8.

## La idea en un párrafo

Front-a-8 dejó el modelo B (N(A₅⁴D₄), k_Y = 3) con tres cabos sueltos: los quarks «abajo» ligeros
casi no tenían Yukawa, la regla R no tenía comprobación independiente y el ajuste de los
acoplamientos no se había rehecho con el contenido ligero real. Aquí: (1) Al buscarlos aparece un
**error en front-a-8**: dos de sus tres vacíos de referencia (B y C) **no son planos en D**. Ponen
valor en dos componentes de un mismo multiplete cuyos pesos difieren en una raíz, y eso deja un
término D fuera de la diagonal que nada cancela. Con esa condición incluida desde el principio
(un programa lineal entero), de 400 direcciones salen 327 vacíos planos a todos los órdenes. **8**
dan los nueve Yukawas (u, d, e para las tres familias) a orden bajo. El mejor, V*, da el top
cúbico y los quarks abajo también cúbicos. (2) La regla R **pasa** la comprobación independiente
en los sectores 0 y 3, los únicos que el motor cíclico puede calcular. (3) El ajuste de los
acoplamientos **falla** si los estados vectoriales que quedan sin masa están a la escala del TeV,
con o sin supercompañeros. k_Y = 3 solo encaja con supercompañeros y con los 4 pares tipo u y el par
(3, 2, ⅙) protegidos por R por encima de unos 3·10¹⁴ GeV. La imagen de front-a-8 («quarks
vectoriales protegidos por R, ligeros y visibles en el LHC») es **incompatible** con k_Y = 3.

| Registro | Contenido | Confianza |
|---|---|---|
| R1170 | Los vacíos B y C de R1163 no son planos en D; A sí. R1163 queda superado | comprobado con código |
| R1171 | Barrido con planitud D completa: 327 vacíos; 8 con los nueve Yukawas; el mejor, V* | comprobado con código (rango genérico) |
| R1172 | Por qué faltan los Yukawas abajo: una simetría discreta residual del vacío, no del modelo | comprobado con código |
| R1173 | La regla R, comprobada con el motor cíclico en los sectores 0 y 3 | comprobado con código |
| R1174 | Ajuste a un lazo con el contenido ligero real de V*: falla con extras ligeros | comprobado con código (un lazo) |
| R1175 | Los pares tipo u y (3, 2, ⅙) siguen protegidos por R en los 327 vacíos | comprobado con código |
| R1176 | Veredicto | argumento físico |

## 1. Lo básico: términos D, y por qué el de fuera de la diagonal importa

**Los términos D.** En una teoría gauge supersimétrica, cada generador T^a del grupo gauge da un
término de energía (D^a)², con D^a = Σ φ†T^aφ sumado sobre todos los campos escalares. Un vacío
supersimétrico necesita D^a = 0 para **todos** los generadores. Los generadores son de dos tipos:

* los de Cartan (diagonales, las «cargas»). Ahí D = Σ q·|φ|², que es lineal en los |φ|²: es el
  programa lineal de front-a-8;
* los de las raíces E_α (los que cambian una componente del multiplete por otra, como el W⁺ cambia
  un electrón en un neutrino). Ahí D_α = Σ φ*_{w+α} φ_w: solo es distinto de cero si **un mismo
  multiplete** tiene valor en dos componentes con pesos w y w + α.

**El error.** Front-a-8 suponía que cada campo toma valor en una sola componente. Pero sus campos
eran *componentes* (un estado por peso), no multipletes. En los vacíos B y C, dos de esas
componentes pertenecen al **mismo** multiplete: tienen el mismo sector y los mismos momentos del
fermión, aparecen una sola vez y sus pesos difieren en una raíz del SU(6) oculto o del SU(3) del
bloque 4. Entonces D_α = φ*_{w+α} φ_w ≠ 0, y ningún otro campo con valor tiene un par así que lo
cancele. **B y C no son vacíos.** A sí lo es. *(Comprobado con código: `offdiag_colourable`,
`root_conflicts`; prueba `test_r1170_vacua_b_and_c_not_d_flat`.)*

Que dos pesos de un mismo sector difieran en una raíz y estén en multipletes distintos es imposible
aquí. Las representaciones pequeñas del SU(6) (1, 6, 15, 20, 15̄, 6̄) tienen «clases» distintas módulo
6, y los pesos de clases distintas nunca difieren en una raíz. Igual pasa con 1, 3 y 3̄ del SU(3).
Cuando un peso aparece k veces (k copias), se puede repartir los valores entre las copias: el
código lo trata como un coloreado de un grafo con k colores.

**R1163 cae como estaba escrito.** Su recuento (288 de 400 direcciones) no comprobaba esta
condición. Al repetir su método (programa lineal con objetivos aleatorios, 400 objetivos, semilla
1), solo **30 de 400** direcciones cumplen la condición fuera de la diagonal. Por eso R1163 queda
**superado por R1171**. Lo que R1163 decía del vacío A (la ruptura del SU(6) a un SU(3), las
cargas fraccionarias confinables) sigue en pie, porque A sí es plano.

## 2. R1171: el barrido con la condición completa

**El método.** Variables: |φ_i|² = n_i ≥ 0 para los 75 singletes neutros, λ ≥ 1 para el término FI, y
una variable binaria z_i («el campo i tiene valor»). Restricciones: Σ n_i w_i = −λ t_A (planitud D
diagonal con el término FI, como en front-a-8); n_i ≤ 1000·z_i; z_i + z_j ≤ 1 para cada uno de los
**96 pares conflictivos** (componentes de un mismo multiplete separadas por una raíz). El campo del
20 que rompe el SU(6) es obligatorio. Con 400 objetivos aleatorios (semilla 1) salen 400
direcciones distintas. *(Código: `d_flat_directions_milp`; `scripts/front_a10_scan.py`.)*

**Planitud F a todos los órdenes, para cualquier núcleo.** Front-a-8 solo sabía hacerlo cuando los
pesos con valor tenían un núcleo de dimensión 1 (un segmento). Ahora vale para cualquier dimensión.
Si ningún monomio de los valores es invariante (el cono es «puntiagudo»), las soluciones enteras
m ≥ 0 de Σ m_i w_i = objetivo forman un politopo acotado. Se acota cada coordenada libre con un
programa lineal y se resuelven las demás exactamente. La prueba rápida lo compara con fuerza bruta en
un caso de núcleo 2. *(`Completer`; `test_completer_matches_brute_force_kernel_dim_two`.)*

| resultado de las 400 direcciones | número |
|---|---|
| planas en F a todos los órdenes (con la regla R) | **327** |
| no planas en F | 41 |
| cono no puntiagudo (un monomio de valores es invariante gauge; excluidas) | 32 |

**Qué Yukawas dan** (entre los campos ligeros; «orden» = número de campos del término, 3 = cúbico):

| entre los 327 vacíos | número |
|---|---|
| tipo arriba con tres familias | 317 |
| top cúbico (orden 3) | 217 |
| tipo abajo, al menos una familia | 35 |
| tipo abajo, tres familias | 10 |
| leptones, tres familias | 306 |
| **los nueve Yukawas** (u, d, e × 3 familias) | **8** |

**Cómo se cuentan las familias.** La matriz de Yukawa entre campos ligeros tiene entradas
ε^(orden − 3), con ε = ⟨φ⟩/M_cuerda < 1 y coeficientes genéricos. Su valor singular más grande va como
ε elevado al menor orden. El segundo, como ε elevado a (menor suma de dos entradas en filas y
columnas distintas) menos el primero. Y así con el tercero. Es la versión «tropical» de los valores
singulares. Ejemplo: la matriz de órdenes [[3, 5], [5, 9]] da 3 y luego min(3 + 9, 5 + 5) − 3 = 7.
Así que «(3, 6, 6)» quiere decir: una familia con Yukawa de orden 1 y dos suprimidas por ε³.
*(`tropical_orders`; `test_tropical_singular_values`.)*

**El mejor vacío, V*** (13 valores: los campos 128, 172, 206, 220, 272, 279, 307, 328, 342, 348, 378,
398 y 412 de `front_a8.model_b()`). Tiene un punto D-plano exacto con el término FI, es plano en F a
todos los órdenes con la regla R (sin ella hay 4 términos peligrosos) y cumple la condición fuera de
la diagonal. Rompe el SU(6) oculto a un SU(3), deja intacto el SU(3) del bloque 3, rompe SU(3)_F y
SU(3)_b4, y las 54 cargas fraccionarias quedan confinables. Rango 12, así que quedan 2 U(1) extra,
como en A. Sus Yukawas, según qué doblete ligero haga de Higgs:

| Yukawa | Higgs | órdenes de las 3 familias |
|---|---|---|
| arriba | H_u del sector 4 | **(3, 6, 6)**: top cúbico, las otras dos con ε³ |
| arriba | H_u del sector 2 | (5, 5, 5) |
| abajo | H_d del sector 0 (no torcido) | **(3, 3, 3)** |
| abajo | H_d del sector 3 | **(3, 6, 6)** |
| leptones | H_d del sector 0 | (5, 5, 5) |
| leptones | H_d del sector 3 | (8, 8, 8) |

*(Comprobado con código, rango genérico: `test_r1171_best_vacuum`.)*

**Qué significa.** Los quarks abajo, el punto débil de front-a-8 (orden 7 o ausentes), salen ahora
**cúbicos**: los términos (2, 4, 0) de R1162, con el triplete de familias Q_F, los d^c del sector 4 y
un Higgs no torcido. En V* esos d^c son ligeros, y en el vacío A no lo eran. Hay dos lecturas:

* Si el Higgs de tipo abajo es el doblete no torcido, las tres familias abajo tienen Yukawa de orden 1:
  no hay jerarquía abajo, y el quark d pesaría como el b. Eso no es lo que se mide.
* Si es el del sector 3, la jerarquía abajo copia la de arriba, (3, 6, 6), y los leptones van con ε⁵.

El Higgs físico es una combinación de los dobletes ligeros, y su composición la fija la ruptura de la
supersimetría, que aquí no calculamos. *(Idea por comprobar.)*

**Hipótesis.** Coeficientes genéricos (ninguna cancelación accidental). Campos ligeros = soporte de
las combinaciones sin masa (Dulmage–Mendelsohn). Se ignoran los términos que aparecerían al integrar
los campos pesados, y los efectos no holomorfos. Planitud estricta, peso a peso. Una componente de
SU(3) × SU(2) por clase.

## 3. R1172: por qué los quarks abajo faltan casi siempre

En 292 de los 327 vacíos no hay ningún Yukawa abajo, a ningún orden. ¿Es un defecto del modelo o del
vacío? Para cada término que falta hay dos razones posibles:

* **el cono**: existe una solución entera m del sistema (gauge + sectores + R), pero con alguna
  potencia negativa. No es un término del superpotencial. Más campos con valor pueden arreglarlo;
* **una simetría discreta**: ni siquiera hay solución entera. Entonces alguna combinación de los
  U(1), del Z₆ de los sectores y de la R sigue sin romper en el vacío, y prohíbe el término a todos
  los órdenes. La prueba es la forma normal de Smith de la matriz entera [gauge; sectores mód 6;
  R mód 3].

| vacío A, tripletes ligeros Q · d · H_d | número |
|---|---|
| prohibidos por una simetría discreta residual | **215** |
| prohibidos solo por el cono | 3 |
| permitidos (pero ligeros solo en parte; el Yukawa sale a orden 7) | 2 |

Con **los 75 singletes neutros** a la vez, ningún triplete está prohibido por la red: la simetría
discreta la deja el **vacío**, no el modelo. Elegir bien qué campos toman valor basta para romperla, y
eso es lo que hace V*. *(Comprobado con código: `Obstruction`, `lattice_allowed_all_singlets`;
`test_r1172_down_yukawas_discrete_obstruction`.)* La pregunta 1 del encargo proponía repartir los
valores entre varias componentes de un mismo multiplete. No hizo falta, y además está acotado: dos
componentes separadas por una raíz rompen la planitud D (§1), salvo que el peso tenga varias copias.

## 4. R1173: la regla R, comprobada en los sectores 0 y 3

**Por qué solo ahí.** La fase de ρ en el sector torcido por g^a no se puede sacar con el motor
cíclico cuando ⟨g^a, ρ⟩ no es cíclico, es decir, cuando 3 no divide a. Pero para a = 0 y a = 3 sí lo
es: g³ tiene orden 2 y ρ orden 3, y 2 y 3 son coprimos. Tomamos tres orbifolds cíclicos del motor,
por u = gρ, gρ² y g³ρ. Los tres cumplen u³ = g³, y sus inserciones cubren Tr_{g^a}(g^b ρ) para
b = 0, …, 5. Proyectando sobre g = 1 queda la fase de ρ en cada estado físico. *(`element_orbifold`,
`rho_traces`, `r_rule_check`.)* En el motor, ρ gira el plano A₂ de la red derecha un tercio de
vuelta y los fermiones del plano ⅓ en −⅔. Sobre los bosones es lo mismo que ⅓, y así ρ³ = 1 también
sobre los espinores.

**No hay libertad de convenio.** La única ambigüedad de un grupo Z₆ × Z₃ es la torsión discreta, que
multiplica la fase de ρ en el sector a por ω^{m·a} (ω = e^{2πi/3}). Para a = 3 eso es ω^{3m} = 1. Y
en general es lineal en a, así que la regla de los sectores (suma de sectores múltiplo de 6) la anula
en cualquier término. *(Argumento físico; Vafa, Nucl. Phys. B 273 (1986) 592,
doi:10.1016/0550-3213(86)90379-2.)*

| sector | escalares físicos | coinciden con R1160 | fase fundamental ⅓ o ⅔ |
|---|---|---|---|
| 3 | 236 (todos con q₂ = 0) | **236** | 0 y 0 (excluidas) |
| 0 | 44 (20 con q₂ = 0, 24 con q₂ = ±1) | **44**, con la orientación ρ⁻¹ | 0 y 0 |

**Cómo leerlo.** En el sector 3, la fase del estado fundamental torcido es 0, como predice R1160
(δ·P = 0 porque 3δ es un vector de A₂), y las alternativas uniformes ⅓ y ⅔ quedan excluidas. En el
sector 0, el motor da la fase +q₂/3 donde front-a-8 escribía −q₂/3. Es la conjugación global ρ ↔ ρ⁻¹,
que da **la misma regla**: si todas las fases cambian de signo, «suman ⅔» pasa a «suman ⅓», que es
exactamente lo que da el término U₁U₂U₃ con esa orientación. La regla R **pasa** la comprobación.

**Qué no comprueba.** Las fases que dependen de la clase de pegado en los sectores 1, 2, 4 y 5 (2/9
frente a 8/9, la parte cuadrática de R1160) siguen apoyadas solo en el argumento de Kac. Esa parte
es la que decide la mayoría de las planitudes F (R1163: sin la regla R solo 4 de 288). *(Comprobado
con código: `test_r1173_r_rule_sectors_0_and_3`.)*

## 5. R1174: el ajuste a un lazo con el contenido ligero real

**El contenido ligero de V*** (todos los órdenes, rango genérico): exactamente tres familias del
Modelo Estándar y estos pares vectoriales sin masa en el vacío supersimétrico:

| par vectorial | número |
|---|---|
| tipo u (3, 1, ⅔) | 4 (protegidos por R) |
| doblete de quarks (3, 2, ⅙) | 1 (protegido por R) |
| tipo d (3, 1, ⅓) | 8 |
| tipo e (1, 1, 1) | 8 |
| dobletes (1, 2, ½) | 5 (uno es el par de Higgs) |
| singletes con carga ⅓ y ⅔ (confinables por el SU(3) oculto) | 18 + 9 |

*(`test_r1174_light_content`.)* El vacío A tiene casi lo mismo: 7 pares d, 6 e y 2 dobletes.

**El método** (el de front-a-6 y core-64). α_a⁻¹(M_Z) = k_a·α_cuerda⁻¹ + b_a·L + Σ Δb_a·ℓ_i + d_a, con
k₂ = k₃ = 1, |d_a| ≤ 1 (umbrales y dos lazos), α_cuerda ≤ ¼ y M_cuerda = 5,27·10¹⁷·g (Kaplunovsky,
arXiv:hep-th/9205070). La novedad: cada copia extra tiene su masa en una **ventana** [2 TeV, m_max].
Un estado sin masa en el vacío supersimétrico la recibe de la ruptura de la supersimetría o de R, así
que no se puede mandar a la escala de la cuerda sin más. *(`ky_window`.)*

| escenario | ¿cabe k_Y = 3? |
|---|---|
| todos los extras por debajo de 10¹⁰ GeV, con o sin supercompañeros | **no**: no hay ajuste para ningún k_Y ≥ 1 |
| supercompañeros a 2 TeV, extras no protegidos libres hasta M_cuerda, protegidos ≤ 10¹⁴ GeV | no (k_Y ≤ 2,65) |
| ídem, protegidos ≤ 10¹⁵ GeV | **sí** (umbral: unos 3·10¹⁴ GeV) |
| todo libre hasta M_cuerda, con supercompañeros (R1153) | sí (k_Y ≤ 5,56) |
| sin supercompañeros, todo libre, con gluino y wino ligeros | **no** (k_Y ≤ 2,46) |
| solo los 4 pares u + el par Q, por debajo de 10¹⁶ GeV, con supercompañeros | no (k_Y ≤ 2,0) |

*(Comprobado con código: `test_r1174_running_with_the_real_light_content`, una prueba rápida con el
contenido de V* fijado; la prueba lenta comprueba ese contenido.)*

**Qué significa.** Las partículas con hipercarga empujan α_Y⁻¹ hacia abajo cuando la energía sube.
Muchas partículas ligeras con hipercarga obligan a un k_Y **pequeño**. Los 4 pares tipo u, con carga
⅔, son los que más pesan: (⅔)² × 3 colores × 2. Por eso k_Y = 3 y «quarks vectoriales protegidos por
R a la escala del TeV» (R1165) son **incompatibles**. Para salvar k_Y = 3 hace falta que R se rompa
cerca de la escala de unificación y que los demás extras sean pesados. Sin supercompañeros no hay
ajuste con este contenido. Front-a-6 (R1153) llegaba a 3,60 sin supercompañeros, pero con todos los
pares vectoriales del espectro sin masa, no con los que de verdad quedan ligeros en un vacío.

## 6. R1175: la protección R de los pares tipo u y (3, 2, ⅙)

R1165 decía que los 4 pares tipo u y el par (3, 2, ⅙) no reciben masa porque todos sus términos de
masa violan la regla R. Con los vacíos genuinos de R1171 se mantiene: en **los 327** vacíos el rango
genérico de las dos matrices de masa (7 × 4 y 4 × 1) es **0** a todos los órdenes. Sin la regla R, la
matriz tipo u tendría rango 3 en los 327: tres de los cuatro pares serían pesados. La protección es,
por tanto, un efecto de la simetría R, no un accidente del vacío. Por eso estos estados pesan lo que
pese la ruptura de R, y R1174 dice que eso tiene que estar por encima de unos 3·10¹⁴ GeV para que
k_Y = 3 encaje. *(Comprobado con código: `test_r1175_r_protection` en V* y en A; el recuento de los
327, con `scripts/front_a10_scan.py`.)*

## 7. R1176: veredicto

* **Prometedor.**
  * Hay vacíos genuinos (planos en D completos, en F a todos los órdenes) con los nueve Yukawas a
    orden bajo, el top cúbico y los quarks abajo cúbicos.
  * La regla R pasa la única comprobación independiente posible con el motor cíclico.
  * Que los Yukawas abajo falten se entiende: es una simetría discreta residual que elige el vacío.
* **No prometedor.**
  * k_Y = 3 solo encaja si los estados vectoriales ligeros (los protegidos por R incluidos) pesan más
    de unos 10¹⁴–10¹⁵ GeV, y solo con supercompañeros. Sin supercompañeros, con este contenido, no
    encaja.
  * En el mejor vacío, la jerarquía de los quarks abajo depende de qué doblete sea el Higgs. Con el
    doblete no torcido no hay jerarquía.
* **Callejones señalados.**
  * Los vacíos B y C de front-a-8 (no son planos en D).
  * El recuento de 288 de R1163 (no comprobaba la condición fuera de la diagonal).
  * «Quarks vectoriales protegidos por R a la escala del TeV con k_Y = 3».
  * Repartir los valores entre componentes de un mismo multiplete: casi siempre rompe la planitud D.

## 8. Siguiente paso concreto

1. **La masa de los estados protegidos por R.** Calcular qué rompe R en el modelo, por ejemplo el
   valor ⟨W⟩ o los condensados del SU(3) oculto, y a qué escala. Si un condensado oculto con carga R
   da masa a los 4 pares tipo u cerca de 10¹⁵ GeV, k_Y = 3 vuelve a encajar.
2. **El Higgs de V*.** Ver qué combinación de los dobletes ligeros queda sin masa tras el término μ
   efectivo, y si da la jerarquía (3, 6, 6) abajo o la (3, 3, 3).
3. **La parte cuadrática de la regla R** (sectores 1, 2, 4 y 5): buscar una comprobación que no use el
   motor cíclico, por ejemplo la factorización de amplitudes de cuatro puntos entre sectores torcidos.

## Referencias

* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592,
  doi:10.1016/0550-3213(86)90379-2 (la torsión discreta; referencia estándar, citada de memoria).
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070 (la
  escala de la cuerda; la usa core-64).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (el motor de front-a-3).
* A. L. Dulmage, N. S. Mendelsohn, *Coverings of bipartite graphs*, Canad. J. Math. 10 (1958) 517
  (la descomposición; citada de memoria).

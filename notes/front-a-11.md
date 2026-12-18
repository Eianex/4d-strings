# R1180–R1186 · Frente A-11: quién rompe la simetría R, el Higgs físico de V_B y las anomalías de la regla R

Registros R1180–R1186 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_a11.py`](../src/strings4d/front_a11.py), sobre [`front_a10.py`](../src/strings4d/front_a10.py)
y [`front_a8.py`](../src/strings4d/front_a8.py). Pruebas: [`tests/test_front_a11.py`](../tests/test_front_a11.py)
(las rápidas, unos 5 s; las del modelo B con `STRINGS4D_SLOW=1`, unos minutos). Continúa
[front-a-10.md](front-a-10.md) §8.

Aquí **V_B** es el mejor vacío de front-a-10, el que allí se llamaba V* (13 valores: los campos 128, 172,
206, 220, 272, 279, 307, 328, 342, 348, 378, 398 y 412 de `front_a8.model_b()`). Cambio el nombre para no
confundirlo con vacíos anteriores.

## La idea en un párrafo

Front-a-10 dejó k_Y = 3 colgando de una sola pregunta: ¿qué rompe la simetría R, y a qué escala? Los
4 pares vectoriales tipo u y el par (3, 2, ⅙) solo reciben masa cuando R se rompe, y el ajuste de
los acoplamientos necesita que pesen más de unos 3·10¹⁴ GeV. La respuesta de este frente es **negativa**.
En V_B, todo lo que puede dar masa a esos pares es proporcional al valor del superpotencial ⟨W⟩. En
un vacío sin energía del vacío, ⟨W⟩ fija la masa del gravitino: |⟨W⟩| = m_{3/2} M_P². Las masas
protegidas quedan entonces por debajo de unas 50 m_{3/2}. Los condensados de los dos SU(3) ocultos no ayudan: los
mesones no dan masa a los pares tipo u a ningún orden, y su escala es demasiado baja. Además, la
ruptura de R levanta a la vez los pares tipo d y tipo e. Con todos ellos a la escala de ruptura de R,
k_Y = 3 solo encaja si esa escala está cerca de la escala de la cuerda (≳ 10¹⁶–10¹⁷ GeV) y con
supercompañeros a 2 TeV: dos cosas incompatibles. **k_Y = 3 está en serios problemas en V_B.** De
paso aparecen dos correcciones y una comprobación nueva: (1) el patrón abajo «(3, 3, 3)» de R1171
contaba de más; en V_B la matriz de Yukawa abajo tiene **rango 1** (una sola familia). (2) El Higgs
físico (el par con el μ más pequeño tras romper R) es el doblete no torcido, y el top cúbico se pierde
cuando los pares protegidos se hacen pesados. (3) La regla R pasa una comprobación independiente: con
las fases de R1160, **las seis anomalías discretas no abelianas se anulan módulo 3**.

| Registro | Contenido | Confianza |
|---|---|---|
| R1180 | Las anomalías Z₃ de R se anulan con las fases de R1160; la prueba tiene poder 1/9 | comprobado con código |
| R1181 | Qué protege cada par ligero de V_B y qué lo levanta | comprobado con código |
| R1182 | El sector oculto de V_B: SU(3) con 3 sabores y SU(3) con 6, todos con carga fraccionaria | comprobado con código |
| R1183 | La escala de ruptura de R va con m_{3/2}; con ella, k_Y = 3 no encaja | argumento físico + código (un lazo) |
| R1184 | Corrección a R1171: la Yukawa abajo de V_B tiene rango 1 | comprobado con código |
| R1185 | El Higgs físico de V_B y lo que pasa con el top al romper R | comprobado con código (coeficientes genéricos) |
| R1186 | Veredicto | argumento físico |

## 1. Lo básico: la simetría R, ⟨W⟩ y el gravitino

**La simetría R.** ρ es una simetría Z₃ del modelo B (R1160): multiplica cada campo escalar por una fase
e^{2πiφ}, con φ en tercios, y el superpotencial W por e^{2πi·2/3}. Un término del superpotencial está
permitido solo si sus fases suman ⅔. Por eso un término de masa u·ū cuyas fases sumen 0 está prohibido,
y ese par queda sin masa en el vacío supersimétrico. Ese es el sentido de «protegido por R».

**Qué rompe R.** Una vez rota la supersimetría, el propio superpotencial tiene un valor ⟨W⟩ ≠ 0, con
fase ⅔. ⟨W⟩ es una «unidad» de ruptura de R. Un término de masa de fase 0 se vuelve posible con una unidad
de ⟨W⟩ (0 + ⅔ = ⅔), y uno de fase ⅓ necesita dos (⅓ + 2·⅔ = 5/3 ≡ ⅔). Hay dos maneras estándar de
hacerlo:

* **Giudice–Masiero.** Un término u·ū·f(φ, φ̄) en el potencial de Kähler, que es neutro bajo R (fase 0), da
  una masa m_{3/2}·f en cuanto ⟨W⟩ ≠ 0. Aquí pueden aparecer potencias de φ̄ (conjugados). La
  condición es entonces que exista un **entero** m_v de cualquier signo con Σ m_v w_v = −(pesos fijos),
  sectores que sumen 0 mod 6 y fases que sumen 0. La masa va como m_{3/2}·ε^{Σ|m_v|}, con ε = ⟨φ⟩/M_cuerda.
  *(Código: `LatticeOrders`, forma normal de Smith y mínimo exacto de Σ|m| sobre el núcleo entero, que
  en V_B tiene dimensión 1; `test_lattice_orders_l1_minimum_matches_brute_force`.)*
* **Un condensado.** Un condensado de gauginos S = ⟨λλ⟩ ~ Λ³ tiene la fase de W. El término
  S·u·ū/M³ da m ~ Λ³/M_cuerda². Y en ese caso ⟨W⟩ ~ Λ³.

**El gravitino.** En supergravedad, el potencial es V = e^K(|DW|² − 3|W|²/M_P²). Si la energía del vacío
es (casi) cero, como se observa, entonces |F|² = 3|W|²/M_P² y m_{3/2} = |⟨W⟩|/M_P² (M_P = 2,4·10¹⁸ GeV,
la masa de Planck reducida). Por eso, por cualquiera de las dos vías,

  m(par protegido) ≲ c · m_{3/2} · (M_P/M_cuerda)² · ε^n,  con (M_P/M_cuerda)² entre 7 y 43 para α_cuerda⁻¹ entre 4 y 25.

Y m_{3/2} fija las masas de los supercompañeros: en mediación por gravedad son del orden de m_{3/2},
y en mediación por anomalías unas 100 veces menores. *(Argumento físico estándar; Giudice–Masiero,
Phys. Lett. B 206 (1988) 480; véase también Kappl et al., arXiv:0812.2120, donde la simetría R protege
precisamente el término μ.)*

## 2. R1181: qué protege cada par ligero de V_B, y qué lo levanta

Para cada bloque de pares vectoriales ligeros de V_B, tres rangos (genéricos, a todos los órdenes):
el supersimétrico (todas las reglas), el que habría sin la regla R, y el que queda con una unidad de
⟨W⟩ (Giudice–Masiero):

| bloque | filas × columnas | rango SUSY | sin regla R | con una unidad de ⟨W⟩ | pares que quedan sin masa |
|---|---|---|---|---|---|
| tipo u (3, 1, ⅔) | 7 × 4 | 0 | 3 | **4** | 0 |
| (3, 2, ⅙) | 4 × 1 | 0 | 1 | **1** | 0 |
| tipo d (3, 1, ⅓) | 17 × 14 | 6 | 13 | **14** | 0 |
| tipo e (1, 1, 1) | 14 × 11 | 3 | 4 | 8 | **3** |
| dobletes (1, 2, ½) | 10 × 7 | 2 | 4 | 4 | **3** |

*(`test_r1181_protection`.)* Tres hechos:

1. **Todos los términos de masa prohibidos por R tienen fase 0.** Basta una unidad de ⟨W⟩ para
   levantarlos: tres de los pares u ya a orden 2 (sin supresión en ε), el par Q con ε⁶.
   Ninguno necesita dos unidades.
2. **Lo que no levanta ⟨W⟩ está protegido por dos U(1) extra sin romper.** V_B tiene rango 12, y quedan
   dos U(1) además del Modelo Estándar y de los dos SU(3) ocultos. Los seis dobletes del sector 5 (donde
   están los leptones L) tienen cargas no nulas bajo ellos, formando un hexágono de pesos; todos los
   dobletes de tipo H_u son neutros. Lo mismo pasa con seis e del sector 5. Así que 3 pares de dobletes y 3
   de tipo e no tienen masa mientras esos U(1) no se rompan. Ojo: si los L tienen carga bajo un U(1) sin
   masa, hay una fuerza nueva de largo alcance sobre los leptones, que los experimentos excluyen salvo con
   un acoplamiento minúsculo. V_B necesita valores adicionales que rompan esos dos U(1). *(Idea por
   comprobar: qué direcciones planas los rompen.)*
3. **La protección es del vacío, no del modelo.** Con los 75 singletes neutros a la vez, todos los pares
   tipo u están permitidos por la red (con cualquier fase objetivo). Pero en los 327 vacíos genuinos de
   front-a-10 el rango es 0 (R1175). Ningún vacío plano de los encontrados levanta los pares con valores de
   singletes.

## 3. R1182: el sector oculto de V_B

En V_B quedan dos SU(3) ocultos. Su contenido ligero, contando sabores (un sabor = un 3 más un 3̄):

| grupo | sabores | hipercarga | b₀ = 3N − N_f | comportamiento con sabores sin masa |
|---|---|---|---|---|
| SU(3)_b3 (intacto) | **3** | 3 con Y = −⅓, 3̄ con Y = +⅓ | 6 | N_f = N_c: espacio de móduli modificado (Seiberg) |
| SU(3) ⊂ SU(6)_b2 | **6** | 3 con Y = −⅓ y ⅔, y sus conjugados | 3 | ventana conforme (3N/2 < N_f < 3N): no confina |

*(`test_r1182_hidden_content`.)* Todos los quarks ocultos tienen carga fraccionaria. Son exactamente los
pares (1, 1, ⅓) y (1, 1, ⅔) de R1174. También están protegidos por R y los levanta una unidad de ⟨W⟩.

**SU(3)_b3, el caso interesante.** Con N_f = N_c = 3, la teoría confina y la restricción cuántica
det M − B·B̄ = Λ⁶ obliga a que los mesones M = q·q̄ (neutros, Y = 0) tomen valor ~Λ² **sin** que ⟨W⟩ sea
distinto de cero (Seiberg, arXiv:hep-th/9402044). Es la única vía que rompe R sin pasar por el gravitino.
Pero falla por dos razones:

* **Los mesones no dan masa a los pares tipo u ni al par Q, a ningún orden.** Se buscaron todos los
  términos u·ū·q·q̄·(valores)^m y Q·Q̄·q·q̄·(valores)^m, para los dos SU(3) ocultos: no hay ninguno. Solo
  aparecen términos para los tipo d (orden 5 con los mesones de b3, orden 7 con los del SU(6)).
* **La escala es baja.** Λ = M_cuerda·e^{−2π α⁻¹/b₀}. A acoplamiento débil (α⁻¹ ≈ 20–25) sale
  Λ_b3 ≈ 10⁶–10⁸ GeV. Solo en el borde fuerte (α⁻¹ = 4) llega a 1,4·10¹⁶ GeV, y aun así Λ²/M_cuerda ≈ 2·10¹⁴ GeV.
  Un condensado puro de gauginos de SU(3) (b₀ = 9, lo más rápido posible) da la misma cota:
  Λ³/M_cuerda² ≈ 2·10¹⁴ GeV a α⁻¹ = 4. *(`test_r1182_hidden_scales`.)*

## 4. R1183: la escala de ruptura de R y k_Y = 3

**Qué hace falta.** Se repite el ajuste a un lazo de front-a-10 (`ky_scan`, la misma lógica que
`ky_window`, con una ventana de masas por tipo de par), separando los pares de V_B según lo que los
levanta: R (4 u, 1 Q, 8 d, 5 e, 1 doblete), los U(1) extra (3 e, 3 dobletes) y los quarks ocultos (27).
Con supercompañeros a 2 TeV y los demás libres hasta la escala de la cuerda:

| escala máxima de los pares levantados por R | ¿cabe k_Y = 3? |
|---|---|
| 10¹⁵ GeV | **no** |
| 10¹⁶ GeV | **no** |
| 10¹⁷ GeV | sí, con α_cuerda⁻¹ entre 4 y 8 (acoplamiento fuerte) |
| 10¹⁵ GeV, pero dejando libres los 5 pares e | sí (α⁻¹ ≈ 4,0–4,4) |

Front-a-10 pedía «unos 3·10¹⁴ GeV» porque solo contaba como protegidos los pares u y Q. Al ver que la
ruptura de R también levanta los 8 pares d y 5 pares e (que pesan mucho en la hipercarga), el umbral
sube a ≳ 10¹⁶–10¹⁷ GeV. *(`test_r1183_running_with_r_breaking_tied_to_susy_breaking`.)*

**Qué se puede tener.** Con m(pares R) ≤ 50 m_{3/2} y supercompañeros a m_SUSY = m_{3/2}, no hay ajuste a
ninguna escala m_SUSY entre 2 TeV y 10¹⁵ GeV. Tampoco con secuestro tipo anomalías
(m(pares R) ≤ 5000 m_SUSY). Para tener pares R a 10¹⁷ GeV haría falta m_{3/2} ≳ 10¹⁵–10¹⁶ GeV, y entonces no
hay supercompañeros ligeros. Y sin supercompañeros ligeros, el ajuste ya fallaba (R1174).
*(Comprobado con código a un lazo; la relación m_{3/2}–⟨W⟩ es un argumento físico estándar.)*

**Conclusión, dicha claramente.** En V_B, k_Y = 3 está en serios problemas: la simetría R que protege los
pares vectoriales es la misma que, al romperse, los deja a la escala del gravitino. Hay tres salidas, todas
por comprobar: (a) otro vacío en el que esos pares tengan masa ya en el vacío supersimétrico (ninguno de
los 327 de front-a-10 lo consigue); (b) un mecanismo de ruptura de R a ~M_cuerda sin ⟨W⟩ grande, por
ejemplo los valores de campos cargados bajo R a lo largo de una dirección plana que también rompa los
U(1) extra; (c) otro k_Y. La supersimetría con supercompañeros no es un requisito del propietario. Pero
aquí el ajuste la **necesita** (ese es su coste) y, aun con ella, falla.

## 5. R1184: corrección a R1171, la Yukawa abajo tiene rango 1

R1171 contaba las familias con un atajo: trataba cada estado del **soporte** de una combinación sin
masa como un campo ligero independiente. Si dos estados comparten una única combinación sin masa,
cuenta dos familias donde hay una. Es lo que pasa con los quarks abajo de V_B:

* el patrón «(3, 3, 3)» con H_d no torcido usa los términos (101, 290), (104, 283) y (114, 271): tres d^c
  distintos del sector 4;
* pero 271, 283, 286 y 290 tienen masas supersimétricas con 231, 253 y 255, de rango 3: de esos cuatro
  estados solo **una** combinación queda sin masa.

Con los campos ligeros de verdad (el espacio nulo de la matriz de masas completa, con coeficientes
aleatorios O(1) y semilla fija), la Yukawa abajo tiene **rango ≤ 1 para cualquiera de los 10 dobletes
candidatos a H_d**: una familia abajo a orden 3 (con H_d no torcido) y dos sin masa a todos los órdenes.
El patrón arriba (3, 6, 6) y el de leptones (5, 5, 5) / (8, 8, 8) no cambian, porque allí los estados
del soporte sí son independientes. *(`test_r1184_down_yukawa_rank_one`; `family_orders`.)* R1171 queda
**superado por R1184**: sus recuentos de familias abajo («tres familias abajo en 10 vacíos, los nueve
Yukawas en 8») usaban el mismo atajo y no son fiables.

## 6. R1185: el Higgs físico de V_B

**La matriz μ.** Entre los 10 dobletes D (de tipo H_d o L) y los 7 D̄ (de tipo H_u), con ε = 0,1 y
δ = m_{3/2}/M_cuerda = 10⁻¹⁵, los valores singulares son:

| par | origen | masa |
|---|---|---|
| D 294 – D̄ 94 | supersimétrico | ε·M_cuerda |
| D 417 – D̄ 287 | supersimétrico | ε⁶·M_cuerda |
| D 203 (sector 3) – D̄ 189 (sector 3) | una unidad de ⟨W⟩ | m_{3/2} |
| **D 4 (no torcido) – D̄ del sector 4 (273, 275, 291)** | una unidad de ⟨W⟩ | **m_{3/2}·ε⁸** |
| 3 D̄ y 6 D del sector 5 | protegidos por los U(1) extra | 0 |

El par con el μ más pequeño, y el candidato natural a Higgs (su μ no compite con las masas blandas), es
**H_d = el doblete no torcido** (peso > 0,99) con **H_u en el sector 4**. *(`test_r1185_physical_higgs`;
`higgs_analysis`.)* Responde a la pregunta 2 de front-a-10: no es «(3, 3, 3) o (3, 6, 6)», porque la Yukawa
abajo tiene rango 1 (R1184). Con H_d no torcido, los leptones salen a orden 5 para los seis dobletes del
sector 5 (tres familias más tres pares extra), así que tampoco hay jerarquía entre leptones.

**El top y la ruptura de R.** Con R intacta, el H_u del sector 4 da arriba (3, 6, 6). Pero el término cúbico
del top, Q₃₆₅·u₁₅₇·H_u, usa justo los dos campos que forman pares vectoriales protegidos por R: Q₃₆₅ es
el compañero de Q̄ (orden ε⁶), y u₁₅₇ el de un ū (orden ε⁰). Si R se rompe lo bastante para que esos pares
sean más pesados que la escala electrodébil, el top cúbico desaparece de los campos ligeros. Las tres
familias arriba pasan a orden ≥ 12 con ese H_u. Con el H_u del sector 2 queda (5, 5, 5) en los dos
regímenes. Si en cambio R se rompe poco (m_{3/2} ~ TeV), esos quarks vectoriales quedan por debajo del TeV.
Por ejemplo, el par Q a m_{3/2}·ε⁶: con ε = 0,1 serían quarks de menos de un GeV, que no se han visto.
*(Comprobado con código, coeficientes genéricos; las masas de las cotas del LHC para quarks
vectoriales, del orden del TeV, no se citan aquí con referencia precisa.)*

## 7. R1180: la regla R pasa la comprobación de anomalías

**La idea.** Una simetría discreta que viene de la cuerda debe estar libre de anomalías, o tenerlas
canceladas de forma universal (Green–Schwarz). Para Z₃, la condición para cada factor gauge G es
A_G = Σ_fermiones q·2T(r) ≡ 0 (mód 3), o igual para todos los factores si hay Green–Schwarz.
Aquí q es la carga Z₃ del fermión, en tercios de vuelta, y 2T(r) es el índice de la representación
(1 para un triplete de SU(3), 3·2 = 6 para el adjunto). La carga del fermión es la fase del escalar menos
⅓, porque W tiene fase ⅔ = 2 × (fase de θ), y la de los gauginos es +⅓. 2T se lee de los pesos:
2T = Σ_w (w·α)²/2 para una raíz α. *(Ibáñez–Ross, Phys. Lett. B 260 (1991) 291, citada de memoria;
Araki et al., arXiv:0805.0207, para las anomalías discretas en orbifolds heteróticos.)*

**El resultado.** Con las fases de R1160, **A_G = 0 mod 3 para los seis factores no abelianos** (SU(3)_c,
SU(2)_L, SU(6) oculto, SU(3)_b3, SU(3)_b4, SU(3)_D4). Hay dos controles negativos. Las fases sin el término
del estado fundamental (las «ingenuas», en novenos) ni siquiera dan cargas enteras. Y mover la fase de θ una
unidad rompe SU(3)_c, SU(2)_L y SU(3)_D4. *(`test_r1180_r_anomalies`.)*

**Cuánto prueba.** El cambio de A_G al mover la fase del estado fundamental de una clase (sector a, clase
de pegado k) es lineal. Con la conjugación CPT, que liga los sectores 2 y 4, quedan 6 incógnitas en
tercios (sectores 2 y 5; el sector 1 no tiene estados): **81 de las 729 asignaciones** conservan todas
las anomalías. Una asignación equivocada al azar pasa con probabilidad 1/9.

| alternativa (la parte de R1173 que el motor no comprueba) | anomalías |
|---|---|
| R1160 (2/9 y 8/9 según la clase) | **todas 0** |
| intercambiar 2/9 ↔ 8/9 en los sectores 2 y 4 | SU(3)_c, SU(2)_L y SU(3)_D4 ≠ 0 |
| intercambiarlo solo en el sector 5 | ≠ 0 |
| intercambiarlo en 2, 4 y 5 a la vez | todas 0 (dirección ciega) |

*(`test_r1180_anomaly_power`.)* El intercambio global no es una torsión discreta ni un cambio de nombre:
en la clase 0 coincide con una torsión (m·a/3, m = 2), pero en las clases 1 y 2 añade −a·k²/3, que no es
lineal en la clase. Así que la comprobación confirma la regla de R1160 frente a cambios parciales, pero no
la distingue de ese intercambio global. Ver si el intercambio global cambia las planitudes F es el
siguiente paso de esta línea.

## 8. R1186: veredicto

* **Prometedor.**
  * La regla R de R1160 pasa una comprobación independiente nueva: todas las anomalías discretas no
    abelianas se anulan.
  * La estructura de masas tras romper R es limpia: todo lo prohibido por R tiene fase 0, y lo levanta una
    sola unidad de ⟨W⟩. Es el mecanismo conocido de «R protege el μ», y da μ ~ m_{3/2} de forma natural.
* **No prometedor.**
  * **k_Y = 3 en V_B.** La ruptura de R va con m_{3/2}. Con supercompañeros ligeros no hay ajuste, y con
    supercompañeros pesados tampoco.
  * **El sabor de V_B.** La Yukawa abajo tiene rango 1, y no hay jerarquía de leptones. El top cúbico se pierde
    si R se rompe por encima de la escala electrodébil, y si no, aparecen quarks vectoriales demasiado ligeros.
  * Dos U(1) sin romper con los dobletes de leptones cargados: V_B necesita valores adicionales.
* **Callejones señalados.**
  * Los condensados ocultos como origen de la ruptura de R a 10¹⁴–10¹⁶ GeV: los mesones no tocan los pares
    u y Q, y la escala no llega ni a acoplamiento fuerte.
  * El patrón abajo «(3, 3, 3)» de R1171.
  * El umbral «3·10¹⁴ GeV» de R1174, que solo valía contando como protegidos los pares u y Q.

## 9. Siguiente paso concreto

1. **Buscar vacíos donde los pares u y Q tengan masa sin romper R.** Reutilizar el barrido MILP de
   front-a-10 con una condición nueva: que algún entero del núcleo de los valores tenga fase R no nula
   (R residual rota por los propios valores). Ninguno de los 327 lo cumple, pero el barrido solo vio
   vértices.
2. **Romper los dos U(1) extra en V_B** con más valores planos, y ver si eso cambia las masas de los
   dobletes y de los e del sector 5.
3. **El intercambio global 2/9 ↔ 8/9**: rehacer la planitud F de R1171 con esas fases. Si cambia, hay que
   decidir con otra comprobación (por ejemplo, la factorización de amplitudes entre sectores torcidos).
4. **Dar k_Y = 3 por perdido para la familia de vacíos de V_B** y volver a mirar k_Y = 5/3 o 2 con el
   contenido ligero real y la misma separación de pares por mecanismo de masa.

## Referencias

* G. F. Giudice, A. Masiero, *A natural solution to the μ-problem in supergravity theories*, Phys. Lett.
  B 206 (1988) 480, doi:10.1016/0370-2693(88)91613-9 (citada de memoria).
* H. M. Lee, S. Raby, M. Ratz, G. G. Ross, R. Schieren, K. Schmidt-Hoberg, P. K. S. Vaudrevange, *A unique
  Z₄^R symmetry for the MSSM*, arXiv:1009.0905; R. Kappl, H. P. Nilles, S. Ramos-Sánchez, M. Ratz,
  K. Schmidt-Hoberg, P. K. S. Vaudrevange, *Large hierarchies from approximate R symmetries*,
  arXiv:0812.2120 (simetrías R discretas que protegen μ y dan μ ~ m_{3/2}).
* A. E. Nelson, N. Seiberg, *R symmetry breaking versus supersymmetry breaking*, arXiv:hep-ph/9309299.
* N. Seiberg, *Exact results on the space of vacua of four-dimensional SUSY gauge theories*,
  arXiv:hep-th/9402044 (N_f = N_c, espacio de móduli modificado); *Electric-magnetic duality in
  supersymmetric non-Abelian gauge theories*, arXiv:hep-th/9411149 (ventana conforme).
* L. E. Ibáñez, G. G. Ross, *Discrete gauge symmetry anomalies*, Phys. Lett. B 260 (1991) 291 (citada de
  memoria); T. Araki, T. Kobayashi, J. Kubo, S. Ramos-Sánchez, M. Ratz, P. K. S. Vaudrevange,
  *(Non-)Abelian discrete anomalies*, arXiv:0805.0207.
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070 (escala de la
  cuerda).

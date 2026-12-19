# R420–R423 · 6A × Z6-I en el punto B: término FI, vacío D/F-plano y prueba de Pati–Salam

Registros R420–R423 (issues #463–#466). Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-17.md](core-17.md) (R377: el punto B es quiral) con la maquinaria de vacíos de
[core-18.md](core-18.md) (R387–R389). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twenty.py`](../src/strings4d/core_twenty.py), con el espectro del punto B
congelado en `core_twenty_point_b.json`; pruebas:
[`tests/test_core_twenty.py`](../tests/test_core_twenty.py) (4 rápidas, unos 16 s; 2 lentas con
`STRINGS4D_SLOW=1`, unos 2 min).

## Respuesta corta

1. **El término FI** (R420). El U(1) anómalo del punto B es central, con |t_A|² = 2176. Su traza
   normalizada es Tr Q_A = |t_A| ≈ 46,6, y con g² = ½ sale √ξ / M_P ≈ 0,111.
2. **El vacío** (R421). **Bastan dos vevs en campos singletes de todo el grupo no abeliano**: un
   estado de θ² y un estado sin torcer E₃. Cancelan ξ exactamente y son F-planos por ausencia **a
   todos los órdenes** con nuestras reglas de selección. No se rompe ningún factor no abeliano:
   queda sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1) (dimensión 50 de 52), y ese u(1) no tiene anomalías.
   **La quiralidad sobrevive entera**: el contenido neto 2 × [(1,10̄,1,1) + (4,4,1,1) +
   (1,4,1,2) + 2(1,4,1,1)] de R377 es un índice del grupo no roto.
3. **El espectro ligero** (R422). Los vevs singletes casi no dan masas. De 61 representaciones
   irreducibles de g0, solo 8 se vuelven masivas. Quedan sin masa 53 (334 estados), y entre ellas
   hay varios pares vectoriales de su(4).
4. **Pati–Salam** (R423). **El grupo existe, las familias no.** su(4) × [su(2) × su(2) dentro de
   sp(4)] es un álgebra de Pati–Salam dentro del grupo no roto. Pero el contenido neto es
   2 (4,2,1) + 2 (4,1,2) + 8 (4,1,1) + 2 (10̄,1,1). Hay dos dobletes «izquierdos» (4,2,1), pero los
   compañeros «derechos» salen como (4,1,2) en vez de (4̄,1,2). Así que hay **cero familias del
   Modelo Estándar** de tipo Pati–Salam. La anomalía de su(4) la cancela el 10̄, no los 4̄.

| Registro | Contenido | Confianza |
|---|---|---|
| R420 (#463) | t_A central, \|t_A\|² = 2176 = 16 · 136 (t_A = 4 h_A); Tr Q_A ≈ 46,6; √ξ/M_P ≈ 0,111 (g² = ½); 102 de 273 estados con Q_A < 0; 4 singletes de g0, 2 con Q_A < 0 | comprobado por código + fórmula de la literatura |
| R421 (#464) | Vacío con 2 vevs singletes (θ², Q_A = −5/204; E₃, Q_A = −1/34; pesos 12 y 24): D-plano exacto, F-plano por ausencia a todos los órdenes; queda sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1) sin anomalías; la quiralidad semisimple de R377 sobrevive | comprobado por código (vacío) + argumento físico (índice) |
| R422 (#465) | Masas en ese vacío (todos los órdenes): 8 de 61 irreps masivas; 53 irreps (334 estados) sin masa, con pares vectoriales 2 (4 + 4̄), 3 [(4,2) + (4̄,2)], (4,4) + (4̄,4) | comprobado por código (cota: coeficientes genéricos) |
| R423 (#466) | Pati–Salam su(4)₂ × so(4)₁ ⊂ su(4) × sp(4): neto 2 (4,2,1) + 2 (4,1,2) + 8 (4,1,1) + 2 (10̄,1,1); n_L = 2, n_R = −2; ninguna familia del Modelo Estándar | comprobado por código |

## 1. Lo básico

**El punto B.** En core-16 y core-17 encontramos que el modelo 6A × Z6-I tiene, en un punto
especial de su espacio de módulos (el punto B), un grupo gauge grande:

  g0 = sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1)³.

Aquí su(n) es el álgebra de las matrices n × n (su(3) es el color del Modelo Estándar, su(2) el
isospín débil) y sp(2n) es el álgebra «simpléctica», que tiene una representación fundamental de
dimensión 2n (4 para sp(4), 6 para sp(6)). Las dimensiones de las representaciones que aparecen:
4 y 4̄ (fundamental y conjugada de su(4)), 6 y 15 de su(4), 10 = productos simétricos de dos 4;
5 de sp(4); 14 de sp(6); 2 y 3 de su(2).

Hay 374 multipletes quirales (cada uno es un fermión de Weyl izquierdo más su compañero escalar).
R377 vio que el espectro es **quiral**: no se puede emparejar cada representación R con su
conjugada R̄. Lo que sobra (el «contenido neto») es

  2 × [(1, 10̄, 1, 1) + (4, 4, 1, 1) + (1, 4, 1, 2) + 2 · (1, 4, 1, 1)]

bajo sp(4) × su(4) × sp(6) × su(2). Cada entrada da la dimensión bajo cada factor, en ese orden:
(4, 4, 1, 1) es un 4 de sp(4) por un 4 de su(4).

**El problema que deja R377.** Uno de los u(1) es *anómalo*: la suma de su carga sobre todos los
fermiones, Tr Q_A, no es cero. La anomalía se cancela por Green–Schwarz, pero deja a un lazo un
término de energía (Fayet–Iliopoulos, FI):

  V_D = (g²/2) · (Σ_φ Q_A(φ) |φ|² + ξ)²,  ξ = g² · Tr Q_A · M_P² / (192 π²).

g es la constante gauge (g² ≈ ½), M_P ≈ 2,4 × 10¹⁸ GeV la masa de Planck reducida, y
192 π² ≈ 1895. Para que la energía sea cero (vacío supersimétrico), algunos campos con Q_A < 0
deben tomar un valor esperado (vev). Un vev cargado rompe parte del grupo gauge, y podría romper
justo lo que hacía quiral al punto B. Esa es la primera pregunta de esta nota.

**Cómo buscamos el vacío** (igual que core-18, §1):

* *Condiciones D.* Para cada dirección H del Cartan de g0 (las 12 cargas diagonales), la suma
  Σ_φ (μ_φ · H) |φ|² más ξ (solo en la dirección anómala) debe anularse. μ_φ es el peso (vector de
  cargas) del campo. Con vevs en estados de peso único, con pesos w_φ = |φ|² > 0, la condición es

    Σ_φ w_φ μ_φ + λ t_A = 0,  λ > 0,

  donde t_A = Σ μ (sobre los 374 fermiones) es la dirección anómala. Es un programa lineal.
  Buscamos vértices con costes aleatorios y comprobamos la solución en aritmética exacta.
* *Condiciones F.* Un término del superpotencial ψ φ₁⋯φₙ con todos los φ con vev da F_ψ ≠ 0, y
  eso rompe la supersimetría. Usamos tres reglas necesarias para que un término exista: (1)
  invariancia gauge (los pesos suman cero); (2) el giro ℤ6 (las etiquetas de sector suman 0
  mód 6); (3) en los cúbicos, el momento H derecho suma exactamente (1, 1, 1). Con menos reglas
  hay más términos permitidos, así que «F-plano por ausencia» es una conclusión conservadora.
* *El índice.* Un término de masa empareja R con R̄ del grupo que no se rompe. Por eso
  N(R) − N(R̄) de un factor que no se rompe no cambia al encender vevs: es un índice. Esto es
  **argumento físico** estándar.

**Los datos.** El espectro completo del punto B (pesos bajo g0, sector y momento H de cada
estado) sale de `core_seventeen` en el marco candidato (0, 1). Tarda unos 2 minutos, así que lo
guardamos en `core_twenty_point_b.json`. Una prueba lenta lo recalcula y comprueba que coincide.
Otra prueba lenta repite el vacío y la prueba de Pati–Salam en otro marco candidato, el (3, 2), y
sale lo mismo.

## 2. R420: el término FI en el punto B

La dirección anómala t_A es la suma de los 374 pesos. Es **central**: ortogonal a todas las
raíces de g0, así que no tiene componente en los factores no abelianos. Su norma en la métrica de
la red es |t_A|² = 2176. Coincide con R377: allí el generador primitivo h_A tenía h_A² = 136 y
Tr q_A = 544, y t_A = (544/136) h_A = 4 h_A, así que |t_A|² = 16 × 136 = 2176.

Paso a paso: Tr Q_A = |t_A| = √2176 ≈ 46,6; ½ × 46,6 = 23,3; 23,3 / 1895 ≈ 0,0123;
√0,0123 ≈ 0,111. Es decir, √ξ ≈ 0,111 M_P ≈ 2,7 × 10¹⁷ GeV. Está entre los valores de 6A × Z6-II
(0,141) y de la forma equilibrada (0,100) de R387.

**Quién puede cancelarlo.** De los 273 estados de peso distintos, 102 tienen Q_A < 0. Solo 4 son
singletes de todo el grupo no abeliano (dos de θ² con Q_A = +1/204, uno de θ² con −5/204 y uno sin
torcer E₃ con −1/34; Q_A en unidades de |t_A|). Dos de ellos tienen Q_A < 0. En 6A × Z6-II y en
la forma equilibrada (R387) eso no bastaba. **Aquí sí.**

Confianza: **comprobado por código** (`test_r420_fi_term_point_b`); la fórmula de ξ es
**literatura** (Dine, Seiberg y Witten 1987).

## 3. R421: un vacío que no rompe nada no abeliano

**Búsqueda.** El programa lineal sobre los 273 estados, en cinco versiones: todos los estados;
solo singletes de su(4); de su(4) y sp(4); de su(4) y su(2); de su(4), sp(4) y su(2). Las cinco
dan el mismo mejor vértice.

**El vacío** (`VACUUM_B`): dos vevs, los dos singletes de todo g0 no abeliano.

| campo | sector | r_B | Q_A (unid. \|t_A\|) | w = \|φ\|² (relativo) | ⟨φ⟩ / M_P |
|---|---|---|---|---|---|
| — | θ² | (⅓, ⅓, ⅓) | −5/204 | 12 | 0,056 |
| E₃ | sin torcer | (0, 0, 1) | −1/34 | 24 | 0,080 |

* **D-plano exacto.** 12 μ₁ + 24 μ₂ + t_A = 0 en las 12 direcciones del Cartan. Comprobación
  sobre Q_A: 12 × (−5/204) + 24 × (−1/34) = −60/204 − 144/204 = −1. El tamaño sale de
  |φ_i|² = w_i g² M_P² / (192 π²); por ejemplo, w = 24 da ⟨φ⟩/M_P = √(24 × 0,5 / 1895) ≈ 0,080.
  Como los dos campos son singletes, no hay términos D no diagonales.
* **F-plano a todos los órdenes** (por ausencia, con las reglas 1–3). Los dos pesos son
  linealmente independientes, así que ningún monomio φ₁ᵃ φ₂ᵇ es invariante gauge. Para ψ φ₁ᵃ φ₂ᵇ
  hace falta |a μ₁ + b μ₂|² = |μ_ψ|² ≤ 2. Pero |a μ₁ + b μ₂|² ≥ λ_min (a² + b²), con
  λ_min ≈ 0,55 el menor autovalor de la matriz de Gram de los dos pesos. Eso acota el grado en 5
  (`all_orders_bound`). Hasta grado 8 no aparece ninguna fuente.
* **Lo que queda.** sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1), dimensión 10 + 15 + 21 + 3 + 1 = 50
  de 52. Solo se rompen dos u(1): el anómalo y otro. El u(1) que queda no tiene anomalías:
  Tr q = Tr q³ = 0 y todas las mixtas con el Cartan no roto son cero (`u1_anomalies_after`).
* **La quiralidad.** Como toda la parte semisimple sigue intacta, el contenido neto de R377 es un
  índice y **no cambia**. Incluyendo la carga del u(1) que queda, hay 10 entradas netas: los
  4 · (4) de su(4) se reparten en cargas ±⅓; los 10̄, (4,4) y (4,2) tienen carga 0.

**Otro vacío** (`VACUUM_B3`): tres singletes (dos de θ² con Q_A = +1/204 y el mismo E₃), con
pesos 6, 6 y 36. Rompe los tres u(1) y deja la misma parte semisimple (dimensión 49).

**Niveles de los factores.** El nivel k de un factor es 2 / |raíz larga|² en la métrica de la red
(con nivel 1, las raíces tienen norma 2). Salen su(4) en nivel 2, sp(4) y sp(6) en nivel 1 y su(2)
en nivel 3. Son coherentes con el espectro: el 10 de su(4) solo es posible en nivel ≥ 2, y el
triplete de su(2) en nivel ≥ 2.

Confianza: **comprobado por código** (`test_r421_vacuum_two_singlets`; lenta
`test_r421_r423_other_frame`): D-planitud exacta, ausencia de fuentes con las reglas 1–3, grupo no
roto. Que el índice se conserve es **argumento físico**.

## 4. R422: el espectro ligero

**Qué calculamos.** Términos de masa Φ_A Φ_B φⁿ en el vacío de R421: A y B son representaciones
irreducibles de g0 (61 en total, contando copias), φ son los dos vevs y n ≥ 1. Exigimos las mismas
reglas: etiquetas conjugadas en la parte semisimple, cargas u(1)³ que se cancelan, giro ℤ6 y, si
el término es cúbico, momento H. Con la misma cota de normas, cualquier término posible tiene
grado ≤ 7, así que la lista está **completa a todos los órdenes** con esas reglas. Ponemos
coeficientes aleatorios y calculamos el rango de la matriz de masas. Para una representación
pseudorreal (como el 2 de su(2)), el término de masa es antisimétrico, y no ponemos término
diagonal.

**Resultado.** Solo hay 6 acoplamientos. Rango 8: **8 de las 61 representaciones se vuelven
masivas**:

* 2 × (1,1,6,1): el 6 de sp(6) de E₁ con el de E₂, por E₁ E₂ φ_{E₃} (cúbico, grado 3);
* 4 × (1,1,1,2) y 2 × (1,5,1,2): dobletes de su(2) de θ² entre sí, por θ² θ² φ_{θ²}.

Quedan **53 representaciones sin masa (334 estados)** (dimensiones bajo su(4) × sp(4) × sp(6) ×
su(2)):

| representación | sin masa | parte neta (índice) | pares vectoriales |
|---|---|---|---|
| (4,1,1,1) | 6 R + 2 R̄ | 4 | 2 |
| (4,1,1,2) | 5 R + 3 R̄ | 2 | 3 |
| (4,4,1,1) | 3 R + 1 R̄ | 2 | 1 |
| (10̄,1,1,1) | 2 | 2 | 0 |
| reales: (6,1,1,1) 6, (15,1,1,1) 1, (1,5,1,1) 1, (1,4,1,2) 2, (1,1,6,1) 5, (1,1,14,1) 2, (1,1,1,3) 4, (1,1,1,2) 2, (1,1,1,1) 8 | — | — | — |

**Lectura.** Los vevs singletes solo mueven cargas u(1). Casi ningún par vectorial gana masa así.
Para que lo hagan hacen falta vevs no singletes (que romperían parte del grupo), los módulos del
toro, o acoplamientos que nuestras reglas no ven. Las reglas que faltan solo pueden **quitar**
términos. Por tanto, 8 masivas es una cota superior en este vacío y 53 una cota inferior de lo
que queda ligero.

Confianza: **comprobado por código** (`test_r422_light_spectrum`). Los coeficientes no están
calculados, y dejamos acoplarse a todas las copias de los puntos fijos.

## 5. R423: la prueba de Pati–Salam

**Qué es Pati–Salam.** Es el grupo SU(4) × SU(2)_L × SU(2)_R (Pati y Salam, 1974). El leptón es
el «cuarto color» de SU(4), y SU(2)_R es la versión derecha del isospín débil. Una familia del
Modelo Estándar, en fermiones izquierdos, es

  (4, 2, 1) + (4̄, 1, 2):

quarks y leptón izquierdos en un doblete de SU(2)_L, y los antiquarks y el antileptón (los
derechos, conjugados) en un 4̄ doblete de SU(2)_R. Al romper SU(4) → SU(3)_c × U(1)_{B−L}, el 4
da 3 + 1 (quark + leptón) y el 4̄ da 3̄ + 1. La anomalía de su(4) se cancela dentro de cada
familia: 4 con 4̄.

**¿Dónde está en el punto B?** SU(4)_PS solo puede ser el su(4) de g0: sp(6) no contiene su(4) y
sp(4) es demasiado pequeño. Para los dos su(2) hay varias opciones:

* **(a) los dos dentro de sp(4).** sp(4) ≅ so(5) contiene so(4) = su(2) × su(2) (las raíces
  largas). El 4 de sp(4) se parte en (2,1) + (1,2): el espinor de so(5) da los dos espinores de
  so(4). Niveles (2, 1, 1).
* **(b) SU(2)_L = el factor su(2)** (nivel 3) y SU(2)_R = un su(2) de raíces largas de sp(4)
  (nivel 1).
* **(c) SU(2)_R dentro de sp(6)** (sp(2) ⊂ sp(2) × sp(4) ⊂ sp(6)).

Todas están dentro del grupo no roto de R421, así que **sí hay un vacío con un grupo de tipo
Pati–Salam** (contenido en el grupo no roto, no igual a él).

**El contenido neto** bajo SU(4) × SU(2)_L × SU(2)_R (los demás factores, sumados con su
dimensión):

| inclusión | neto | n_L = N(4,2,1) − N(4̄,2,1) | n_R = N(4̄,1,2) − N(4,1,2) |
|---|---|---|---|
| (a) so(4) ⊂ sp(4) | 2 (4,2,1) + 2 (4,1,2) + 8 (4,1,1) + 2 (10̄,1,1) | 2 | −2 |
| (b) su(2) × [sp(2) ⊂ sp(4)] | lo mismo | 2 | −2 |
| (c) su(2) × [sp(2) ⊂ sp(6)] | 2 (4,2,1) + 12 (4,1,1) + 2 (10̄,1,1) | 2 | 0 |

De dónde sale (a), por copia: (4,4,1,1) → (4,2,1) + (4,1,2); (1,4,1,2) → 2 (4,1,1) (el doblete
del factor su(2) cuenta como 2 copias); 2 (1,4,1,1) → 2 (4,1,1); y el 10̄. La anomalía de su(4)
por copia: A(4) = 1 y A(10̄) = −8, con 2 + 2 + 4 = 8 fundamentales, así que 8 − 8 = 0.

**Lo que coincide.** Un SU(4) de Pati–Salam, sin romper, con **dos** dobletes izquierdos
(4, 2, 1) netos. Dos, no tres.

**Lo que no coincide.**

* Los compañeros derechos salen como (4, 1, 2), no como (4̄, 1, 2). Todos los fundamentales netos
  son el **mismo** 4. Así que n_R = −2: en lenguaje del Modelo Estándar, «quarks derechos» con
  color 3 en lugar de antiquarks 3̄. **No hay ninguna familia del Modelo Estándar** neta.
  Conjugar todo su(4) no lo arregla: cambia el signo de n_L y de n_R a la vez.
* La anomalía de su(4) la cancelan los **10̄**, no los 4̄. Bajo SU(3)_c × U(1)_{B−L},
  10̄ → 6̄ + 3̄ + 1. Por copia, el índice de color es 8 tripletes − 1 antitriplete = 7 tripletes
  netos + 1 6̄. Es el patrón que exige la anomalía con un sextete (A(6) = 7). Es también el
  índice de R389 (forma equilibrada, 7 3̄ + 1 6, conjugado). Allí y aquí, la anomalía de color la
  equilibra un sextete. No es una coincidencia profunda: con un solo sextete, la anomalía obliga
  al 7.
* Los niveles (2, 1, 1) o (2, 3, 1) no son los del Pati–Salam de libro (nivel 1). Con nivel 2,
  el 10 de su(4) es un estado sin masa permitido, y aparece.

Siguiendo la indicación del propietario, los 10̄, los 4 sueltos y los tripletes de su(2) son una
pregunta abierta, no un defecto. El punto crítico es otro: la quiralidad no tiene la forma
(4,2,1) + (4̄,1,2) de una familia.

Confianza: **comprobado por código** (`test_r423_pati_salam`; ramificación exacta del espectro
calculado).

## 6. Conclusión

En el punto B de 6A × Z6-I, el FI se cancela con **dos singletes**. Es la mejor situación posible:
no se rompe nada no abeliano, el vacío es F-plano a todos los órdenes con las reglas que tenemos,
y **la quiralidad de R377 sobrevive entera**. Es la primera vez en esta línea que un vacío
supersimétrico consistente conserva la quiralidad bajo **todo** el grupo semisimple (en R389 solo
sobrevivía la de un su(3)).

La prueba de Pati–Salam da un resultado mixto. El grupo está y hay dos dobletes (4, 2, 1), pero
los compañeros derechos tienen la quiralidad de su(4) equivocada, y el 10̄ ocupa el lugar de los
4̄. Hay cero familias del Modelo Estándar.

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):** el término FI a un lazo (Dine, Seiberg y Witten, Nucl. Phys. B289
(1987) 589; Atick, Dixon y Sen, Nucl. Phys. B292 (1987) 109); el método de direcciones D-planas y
reglas de selección (como en core-18); el modelo de Pati–Salam (J. C. Pati y A. Salam, Phys. Rev.
D 10 (1974) 275); los niveles de las corrientes y qué representaciones son sin masa (p. ej.
Font, Ibáñez y Quevedo, Nucl. Phys. B345 (1990) 389, para el nivel 2). No releídos.

**Nuestro** (sin búsqueda en la literatura): el vacío del punto B, el espectro ligero y la prueba
de Pati–Salam de este modelo.

## 8. Lo que no está hecho

* Reglas de selección completas para el orbifold asimétrico y coeficientes de Yukawa. Podrían
  quitar algunas de las 8 masas, pero nunca añadir masas.
* Vevs no singletes que rompan su(4) × sp(4) → Pati–Salam × … y den masa a los pares vectoriales,
  sin romper la quiralidad. Por el índice, la ausencia de familias de Pati–Salam no cambia con
  ningún vev que conserve SU(4)_PS × SU(2)_L × SU(2)_R.
* Los otros planos D4 de la clase B (R378) y los de mayorante > 16.
* Mover los módulos fuera de B: la quiralidad desaparece en el punto genérico (R345). La dirección
  de los módulos sigue libre, porque los singletes de R421 solo fijan una combinación.

## Siguiente paso

1. Buscar, en la familia de puntos especiales y formas de core-14/core-18, un punto con un
   (4̄, 1, 2) neto: un su(4) cuya anomalía se cancele con 4̄ y no con 10̄. Con su(4) de nivel 1
   no hay 10, así que la anomalía la tendrían que cancelar 4̄ (condición necesaria, no
   suficiente).
2. Calcular el espectro ligero en un vacío que rompa sp(4) → su(2) × su(2) con vevs de (1,5,1,1)
   o (1,1,1,3), y ver qué pares vectoriales de (4,2) se levantan.

## Referencias

* M. Dine, N. Seiberg y E. Witten, Nucl. Phys. B289 (1987) 589 (no releído).
* J. J. Atick, L. J. Dixon y A. Sen, Nucl. Phys. B292 (1987) 109 (no releído).
* J. C. Pati y A. Salam, Phys. Rev. D 10 (1974) 275 (no releído).
* A. Font, L. E. Ibáñez y F. Quevedo, Nucl. Phys. B345 (1990) 389 (no releído).
* Para R377 y R387–R389: [core-17.md](core-17.md), [core-18.md](core-18.md).

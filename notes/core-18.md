# R385–R389 · Comprobación cruzada de la forma equilibrada, término de Fayet–Iliopoulos y vacíos D/F-planos

Registros R385–R389 (issues #451–#455). Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-14.md](core-14.md) (R330–R334, R399). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_eighteen.py`](../src/strings4d/core_eighteen.py); pruebas:
[`tests/test_core_eighteen.py`](../tests/test_core_eighteen.py) (4 rápidas, ~1 min; 3 lentas con
`STRINGS4D_SLOW=1`).

## Respuesta corta

1. **El recuento de R399 sale igual por un camino independiente** (R385). Generalizamos
   `core_twelve` (trazas modulares del giro original σ, sin forma de Kac y sin el desplazamiento
   χ) a los osciladores de la forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷. Los cinco sectores torcidos coinciden
   **estado por estado** con el cálculo de Kac de R399, por (carga de B1, peso derecho r): θ 78,
   θ² 39, θ³ 42, θ⁴ 42, θ⁵ 0 fermiones izquierdos. Lo que **no** confirma es el su(3) quiral: B1
   solo tiene rango 2 y el su(3) quiral vive fuera de B1. Sí confirma, sin usar χ, que la materia
   sin torcer E₁ y E₂ no es autoconjugada bajo g0 y E₃ sí.
2. **La ambigüedad ℤ/3 de χ queda localizada, pero no resuelta** (R386). Usamos reflexiones de
   Weyl en las 168 raíces de I1 ortogonales a B1, que son simetrías internas. Con ellas, los 12
   candidatos se reducen a **una sola clase de etiquetas de Kac** sobre D4 + E6 + E6 (salvo el giro
   de diagrama de D4). Solo difieren en la componente de s a lo largo de B1. Ningún test
   distingue los 12: ni las identidades de trazas Tr σ'^m = Tr σ^m (m = 1, 2, hasta q²), ni el
   espectro torcido resuelto por B1, ni los invariantes de R399. **Corrección a R331:** esos dos
   tests tampoco detectan un cambio de orden 3 de χ en 6A, que no es Weyl-equivalente. Son
   condiciones necesarias, no «exigentes». El χ de 6A sigue fijado de forma única por las 252
   ecuaciones de raíces.
3. **Término FI** (R387). Tr Q_A = |t_A| para la carga anómala normalizada: √5760 ≈ 75,9 (6A) y
   √1440 ≈ 37,9 (forma equilibrada). Con ξ = g² Tr Q_A M_P² / (192 π²) y g² = ½ sale
   √ξ / M_P ≈ 0,141 (6A) y ≈ 0,100 (forma equilibrada).
4. **6A** (R388). El vacío **no tiene por qué irse al punto genérico**. Con cuatro vevs neutros
   bajo B1 (E₂ y E₃ sin torcer, uno de θ² y uno de θ) se cancela ξ exactamente. Es F-plano por
   ausencia a todos los órdenes con nuestras reglas. Quedan su(2) ⊕ su(4)² ⊕ sp(4) ⊕ sp(6) ⊕ u(1)²
   (dimensión 66 de 72), con B1 = U(1)⁶ dentro. El espectro de 6A ya era vectorial bajo el grupo
   no abeliano, así que aquí no hay quiralidad que perder.
5. **Forma equilibrada** (R389). **Hay un vacío D-plano y F-plano en el que el su(3) quiral
   sobrevive.** Bastan **dos vevs**, singletes de su(3)_B: uno sin torcer (E₃) y uno de θ³, con
   |⟨φ⟩|² iguales. Cancelan ξ exactamente. No existe ningún monomio permitido que dé F ≠ 0, **a
   ningún orden**. Queda su(2)⁶ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁶ (dimensión 40 de 44). Bajo
   su(3)_B × u(1)⁶ quedan **7 antitripletes netos y 1 sextete neto**. Ese índice no cambia con
   vevs que no rompen su(3)_B.

**Conclusión:** sí. En la forma equilibrada, la quiralidad no abeliana de su(3)_B sobrevive en un
vacío supersimétrico consistente: D-plano con el término FI cancelado y F-plano por ausencia a
todos los órdenes con las reglas de selección usadas. La salvedad es que esa quiralidad solo está
calculada en el marco de Kac, con el χ elegido. Los 12 candidatos dan lo mismo, pero no hay
comprobación independiente fuera de B1.

| Registro | Contenido | Confianza |
|---|---|---|
| R385 | Forma equilibrada en el marco original (core_twelve con osciladores 1⁷2⁻⁵3⁻⁵6⁷): idéntica a R399 estado por estado (carga de B1, r) en θ…θ⁵; E₁, E₂ no autoconjugadas y E₃ sí, sin χ | comprobado por código |
| R386 | Los 12 χ se reducen por Weyl (168 raíces de I1 ⊥ B1) a una clase de etiquetas de Kac; difieren solo a lo largo de B1; ningún test los separa; los tests de trazas y de B1 no ven un cambio de orden 3 de χ en 6A (corrige la lectura «exigente» de R331) | comprobado por código |
| R387 | Tr Q_A = √5760 (6A), √1440 (equilibrada); √ξ/M_P ≈ 0,141 y 0,100 con g² = ½ | comprobado por código (números) + fórmula de la literatura |
| R388 | 6A: vacío D-plano exacto con 4 vevs neutros bajo B1; F-plano por ausencia a todos los órdenes; queda su(2) ⊕ su(4)² ⊕ sp(4) ⊕ sp(6) ⊕ u(1)² ⊃ B1 | comprobado por código (reglas de selección: necesarias, no completas) |
| R389 | Forma equilibrada: vacío con 2 vevs, D-plano exacto, F-plano por ausencia a todos los órdenes; queda su(2)⁶ ⊕ su(3)² ⊕ u(1)⁶; su(3)_B conserva 7 3̄ + 1 6 netos | comprobado por código (vacío) + argumento físico (invariancia del índice) |

## 1. Lo básico

**Qué es el término de Fayet–Iliopoulos (FI).** Un U(1) es *anómalo* cuando la suma de su carga
sobre todos los fermiones quirales, Tr Q_A, no es cero. En la cuerda heterótica la anomalía se
cancela por el mecanismo de Green–Schwarz (R333, R399), pero a un lazo deja un término de energía
(Dine, Seiberg y Witten, 1987):

  V_D = (g²/2) · (Σ_φ Q_A(φ) |φ|² + ξ)²,  con ξ = g² · Tr Q_A · M_P² / (192 π²).

Aquí g es la constante gauge (g² ≈ ½), M_P = 2,4 × 10¹⁸ GeV es la masa de Planck reducida, y
192 π² ≈ 1895. Si ningún campo tiene valor esperado (vev), V_D = g² ξ² / 2 > 0: el punto de Gepner
**no** es un vacío supersimétrico. Para recuperar V_D = 0, algunos campos con Q_A < 0 tienen que
tomar vev. Eso rompe parte del grupo gauge. Es la pregunta de esta nota: ¿qué sobrevive?

**Condiciones D.** Para cada generador H del Cartan de g0, D_H = Σ_φ (μ_φ · H) |φ|² + ξ δ_{H,A} = 0,
donde μ_φ es el peso de g0 del campo. Si los vevs están en estados de peso único, con pesos
w_φ = |φ|² > 0, la condición sobre todo el Cartan es

  Σ_φ w_φ μ_φ + λ t_A = 0,  λ > 0,

con t_A = Σ μ (suma sobre todos los fermiones izquierdos) la dirección anómala. Las condiciones D
de las raíces (no diagonales) se anulan si no hay dos vevs del mismo multiplete cuyos pesos
difieran en una raíz de g0. Lo imponemos (`conflicts`). Es un programa lineal: buscamos vértices
con costes aleatorios (scipy, HiGHS) y después comprobamos la solución en aritmética exacta
(`exact_weights`, pesos enteros).

**Condiciones F.** Un monomio del superpotencial ψ φ₁⋯φₙ con todos los φ con vev y ψ sin vev da
F_ψ ≠ 0. Un monomio φ₁⋯φₙ solo con campos con vev da F ≠ 0 a cada uno. Decimos «F-plano por
ausencia hasta grado d» si ningún monomio de grado 3…d pasa las reglas de selección. Usamos tres
reglas necesarias:

1. **invariancia gauge**: los pesos de g0 suman cero (las 18 cargas del Cartan);
2. **giro ℤ6**: las etiquetas de sector (k del fermión, 0 sin torcer) suman 0 mód 6;
3. **momento H en los cúbicos**: Σ r_B = (1, 1, 1) exacto (sin operador de cambio de imagen), con
   r_B = r[1:] + (½, ½, ½) el momento H bosónico. La calibración es E₁E₂E₃: r_B = e₁ + e₂ + e₃.

A grado ≥ 4 usamos solo las reglas 1 y 2. Con menos reglas se permiten **más** términos, así que
ser F-plano así es **conservador**: sigue valiendo con cualquier regla adicional (las de
«simetrías solo derechas» de R175 o las de grupo espacial de los orbifolds geométricos). No
calculamos coeficientes.

**El índice quiral bajo el grupo que no se rompe.** Un término de masa empareja R con R̄ del grupo
que queda. Por eso, «número de R menos número de R̄» de un factor que no se rompe no cambia al
encender vevs que lo respetan: es un índice. Si su(3)_B no se rompe, sus 7 3̄ netos siguen sin
masa. Esto es **argumento físico** estándar.

## 2. R385: la forma equilibrada en el marco original

**Qué faltaba.** R399 calculó el espectro de 1⁷2⁻⁵3⁻⁵6⁷ en el marco de Kac, con un desplazamiento
χ leído de σ. No tenía cruce independiente, porque `core_twelve` lleva fijos los osciladores de 6A.

**Los osciladores.** En el punto de Gepner, el polinomio característico de g sobre Γ_L es
(x − 1)² (x + 1)² (x² + x + 1)² (x² − x + 1)⁷ (`left_charpoly`, test). Por tanto, sobre Γ_L hay
2 bosones reales sin girar (B1), 1 bosón complejo girado ½, 2 girados ⅓ y 7 girados ⅙ (6A: 6, 2,
4, 2). Cargamos una copia privada de `core_twelve` (`instance`, como `core_sixteen` hizo para Z6-I)
con LEFT_BOSONS = [½] + [⅓]² + [⅙]⁷ y NLF = 2 + 2. Todo lo demás es el método de R317–R319:

* trazas Z(k, l) = Tr_{θ^k} σ^l q^{L0} q̄^{L̄0} desde Z(0, 1) y Z(0, 5) con palabras en S y T,
  resueltas por (momento de B1, peso SO(8) r);
* recuento directo N0 para k = 2, 3, 4 (degeneraciones NSV del modelo: 6, 81, 128, 81, 6);
* los momentos que solo son sin masa en el punto de Gepner (R319), con 1/2 o 1/3 de los estados
  según la órbita.

**Resultado.** Fermiones izquierdos por sector: θ 78, θ² 39, θ³ 42, θ⁴ 42, θ⁵ 0, como en R399.
Comparamos los multiconjuntos con signo (carga de B1, r) con la proyección sobre B1 de los pesos
de Kac (`cross_check`): **coinciden exactamente en los cinco sectores** (14, 4, 4, 4 y 14 clases).
Las trazas pasan las comprobaciones de `core_twelve`: relaciones T y cocientes enteros.

**Sin torcer, sin χ.** `core_twelve.untwisted_weights` evalúa los pesos de E_j en un elemento
genérico del Cartan de g0 obtenido numéricamente de σ, sin χ. Sale: E₁ (43) y E₂ (38) **no
autoconjugadas**, E₃ (44) autoconjugada. En el marco de Kac: lo mismo, con 1 y 2 tripletes netos
de su(3)_B de signos opuestos en E₁ y E₂ (+1 neto, como en R399).

**Qué no confirma.** B1 tiene rango 2 y el su(3) quiral es ortogonal a B1. Ya R399 vio que el
espectro restringido a B1 es vectorial. Además (R386), la comparación resuelta por B1 no detecta
cambios de orden 3 de χ. Así que R385 confirma los recuentos y las cargas de B1, **no** los pesos
de g0 fuera de B1 ni, por tanto, los 7 3̄ + 1 6.

Confianza: **comprobado por código** (trazas en coma flotante redondeadas a enteros y
comprobadas; momentos exactos).

## 3. R386: la ambigüedad del desplazamiento

**El origen.** En la forma equilibrada, los datos de raíces fijan χ (el carácter e(s·p) sobre I1)
módulo 2 pero dejan una dirección libre módulo 3. Salen 12 candidatos (recalculados aquí: 96
emparejamientos, 32 compatibles, 4 soluciones × 3).

**Reducción por Weyl.** Sea r una raíz de I1 (norma 2) ortogonal a B1. Es una raíz de g_L fija por
g' y sin carga de B1. Conjugar σ' por un levantamiento de la reflexión s_r cambia s por
s_r(s) = s − (s·r) r (y quizá un signo de orden 2). Es una simetría interna, que no cambia el
modelo ni las cargas de B1. Hay 168 raíces así (D4 + E6 + E6). Llevamos cada s al alcoba
fundamental del grupo de Weyl afín (`alcove`). Resultado para los 12:

* las **etiquetas de Kac** (s·α_i y 1 − s·θ por componente) son las mismas:
  D4: (½, ⅙, 0, ⅙; ⅙) (en 4 de los 12 aparece (⅙, ⅙, 0, ½; ⅙), el giro de diagrama de D4);
  E6: (0, 0, ⅙, 0, ⅙, ⅙; ⅙) y (⅙, ⅙, 0, 0, ⅙, 0; ⅙);
* solo cambia la **componente de s a lo largo de B1**: s·b₁ ∈ {−2, −1, 0, 2, 3, 4}, s·b₂ = 0.
  Son enteros, así que χ sigue siendo trivial sobre B1. Quedan 5 χ reducidos distintos.

**Ningún test los separa.**

* Identidades de trazas Tr σ'^m = Tr σ^m sobre el álgebra de vértices de Γ_L, resueltas por la
  carga de B1 (`twining_power`). Para m = 2, la fase de σ'² sobre e^p es
  (−1)^{q'(p)+q'(pg')} χ(p + pg'); sobre I1 es χ(p)², que ve χ mód 3. Con m = 1 y m = 2, hasta q²,
  los 12 pasan (error < 10⁻¹²).
* Espectro θ resuelto por B1 con cada χ (copia privada de `core_fourteen`, `candidate_check`)
  frente al cálculo sin χ de R385: los 12 coinciden.
* Recuentos, g0, anomalías y representaciones netas (R399): idénticos.

**Corrección a R331.** Hicimos el mismo experimento en 6A, donde χ es único. Cambiamos χ en un
vector de la base por e(⅓) (`bad[0] + 2`). Ese χ **no** es Weyl-equivalente al bueno (su χ
reducido es otro). Aun así pasa las identidades de trazas con m = 1 y m = 2 hasta q², y su
espectro θ resuelto por B1 coincide con R317–R319. Por tanto, la frase de core-14 «la igualdad es
exigente» exagera: la identidad es una condición necesaria que no fija χ. El χ de 6A sigue siendo
correcto, porque lo fijan las 252 ecuaciones de raíces (rango 18 módulo 2 y módulo 3); la
identidad solo lo confirma.

**Lectura.** La ambigüedad de la forma equilibrada no se ha resuelto. Está localizada en un
desplazamiento de s a lo largo de B1, es decir, en un elemento del toro gauge U(1)² = B1 que
conmuta con todo. Que todos los observables calculados coincidan sugiere que los 12 dan el mismo
modelo, por ejemplo por un automorfismo de Γ que actúe sobre B1. Es **idea por comprobar**.

Confianza: **comprobado por código** (la reducción es exacta en racionales; las trazas, en coma
flotante con error < 10⁻¹²).

## 4. R387: el término de Fayet–Iliopoulos

Normalizamos la carga anómala con la métrica de la red, que es la métrica cinética de las
corrientes izquierdas: Q_A(μ) = μ·t_A / |t_A|. Entonces Tr Q_A = t_A·t_A / |t_A| = |t_A|. Esto
coincide con el convenio de R203. Hay un factor √2 de ambigüedad según el convenio de nivel, que
cambia √ξ en 2^{1/4}.

| modelo | \|t_A\|² | Tr Q_A | g² Tr Q_A / (192 π²) con g² = ½ | √ξ / M_P | √ξ |
|---|---|---|---|---|---|
| 6A × Z6-II | 5760 | 75,9 | 0,0200 | 0,141 | 3,4 × 10¹⁷ GeV |
| 1⁷2⁻⁵3⁻⁵6⁷ | 1440 | 37,9 | 0,0100 | 0,100 | 2,4 × 10¹⁷ GeV |

Paso a paso para 6A: √5760 = 24√10 ≈ 75,9; ½ × 75,9 = 37,9; 37,9 / 1895 ≈ 0,0200; √0,0200 ≈ 0,141.

**Qué campos pueden cancelarlo.** Hace falta Q_A < 0. En la forma equilibrada solo hay 5 estados
singletes de todo el grupo no abeliano, y **ninguno** tiene Q_A < 0. En 6A hay 6 (4 con Q_A < 0),
pero con ellos solos las demás condiciones D no se cumplen. En los dos modelos, **cancelar ξ
obliga a dar vev a campos con carga no abeliana**.

Confianza: los números son **comprobado por código**; la fórmula de ξ es **literatura** (Dine,
Seiberg y Witten 1987; Atick, Dixon y Sen 1987).

## 5. R388: 6A, un vacío cerca del punto de Gepner

**Búsqueda.** Programa lineal sobre los 324 estados de peso distintos (434 con multiplicidad).
Hicimos tres búsquedas:

* con todos los estados: 100 vértices; 2 sin fuentes F hasta grado 6; el resto con fuentes
  cúbicas;
* solo con estados neutros bajo B1 (84): 62 vértices; 4 sin fuentes hasta grado 6;
* solo con estados sin torcer neutros bajo B1 (49, los que contienen las direcciones de los
  módulos del toro): 67 vértices factibles, **todos con fuentes cúbicas**.

Lo último no dice que los módulos no sean planos. Los módulos verdaderos son combinaciones
concretas de estados de peso y son exactamente marginales (literatura: deformaciones de Narain).
Solo dice que los vevs de peso único en esas direcciones no lo son.

**El vacío** (`VACUUM_6A`). Cuatro vevs neutros bajo B1. Q_A está en unidades de |t_A|, es decir
q = μ·t_A/|t_A|²:

| campo | sector | r_B | q | w = \|φ\|² (unid. relativas) | ⟨φ⟩ / M_P |
|---|---|---|---|---|---|
| E₂ | sin torcer | (0, 1, 0) | −1/90 | 24 | 0,080 |
| — | θ² | (⅓, ⅔, 0) | −1/60 | 40 | 0,103 |
| E₃ | sin torcer | (0, 0, 1) | −1/240 | 16 | 0,065 |
| — | θ (mult. 2) | (⅙, ⅓, ½) | 0 | 16 | 0,065 |

Σ w μ + t_A = 0 exacto. El tamaño sale de Σ w_i q_i = −1, así que |φ_i|² = w_i g² M_P² / (192 π²):
por ejemplo, w = 24 da ⟨φ⟩/M_P = √(24 × 0,5 / 1895) ≈ 0,080. No hay conflictos de raíz y no hay
ninguna fuente F hasta **grado 10**. Los cuatro pesos son linealmente independientes (matriz de
Gram definida positiva, autovalor mínimo ≈ 0,78), así que ningún monomio puro es gauge invariante,
y un monomio ψ φⁿ necesita |n| pequeño: la cota (`all_orders_bound`) da grado 6. Por tanto el vacío
es **F-plano por ausencia a todos los órdenes** con las reglas 1–3.

**Lo que queda**: su(2) ⊕ su(4)² ⊕ sp(4) ⊕ sp(6) ⊕ u(1)², dimensión 66 (de 72) y rango 14. Se
rompen un su(2) y tres u(1), incluido el anómalo. B1 = U(1)⁶ no se rompe, porque los vevs son
neutros. Seis vectoriales se vuelven masivos.

**Respuesta a «¿se va el vacío al punto genérico?».** **No hace falta.** El FI se cancela con
vevs del orden de 0,1 M_P que dejan casi todo g0 sin romper, cerca del punto de Gepner. La
dirección de los módulos sigue libre (el FI fija una sola combinación), así que la familia de
vacíos también llega al punto genérico, pero nada obliga a ir allí. Como el espectro de 6A es
vectorial bajo el grupo no abeliano (R334), aquí no hay quiralidad no abeliana que conservar.

Confianza: **comprobado por código** (D-planitud exacta, ausencia de fuentes con las reglas 1–3,
grupo no roto). La regla de selección completa de este orbifold asimétrico no está derivada, pero
la que falta solo puede quitar términos (§1).

## 6. R389: forma equilibrada, el su(3) quiral sobrevive

**Búsqueda.** Pedimos que los vevs sean singletes de su(3)_B. Un estado de peso μ con
etiquetas nulas en su(3)_B puede estar en un 8 (peso cero) o en un singlete. Exigimos que no haya
estados de la misma clase en μ ± α para las raíces α de su(3)_B: así μ solo está en singletes
(`neighbours_ok`). De 263 clases, 205 son seguras, y con ellas **el FI se puede cancelar**. 150
costes aleatorios dan 107 vértices; 7 no tienen fuentes hasta grado 6 y 100 tienen fuentes
cúbicas.

**El mejor vacío** (`VACUUM_BALANCED`): **dos vevs**.

| campo | sector | r_B | q | w | ⟨φ⟩ / M_P |
|---|---|---|---|---|---|
| E₃ | sin torcer | (0, 0, 1) | −1/40 | 24 | 0,080 |
| — | θ³ (mult. 2) | (½, 0, ½) | −1/60 | 24 | 0,080 |

* **D-plano exacto**: 24 μ₁ + 24 μ₂ + t_A = 0. Los dos campos están cargados bajo uno de los
  siete su(2), y sus cargas se cancelan entre ellos; cada vev ocupa un solo peso de su
  multiplete.
* **F-plano a todos los órdenes** (por ausencia, con las reglas 1–3). Los dos pesos son
  independientes, así que ningún monomio puro φ₁^a φ₂^b es gauge invariante. Para ψ φ₁^a φ₂^b,
  |aμ₁ + bμ₂|² ≥ λ_min (a² + b²) con λ_min ≈ 1,19, y todos los pesos del espectro tienen
  |μ|² ≤ 2. Por tanto solo a + b ≤ 1 podría funcionar, es decir, términos de masa ψφ, que no
  existen para estados sin masa (`all_orders_bound`, grado 5). Hasta ese grado no aparece ninguna
  fuente.
* **Lo que queda**: su(2)⁶ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁶, dimensión 40 (de 44), rango 16. Se rompen
  el séptimo su(2) y el U(1) anómalo; 4 vectoriales se vuelven masivos.
* **Contenido quiral neto** (`net_after`, bajo su(3)_B × u(1)⁶, sumando los demás factores con su
  dimensión): 10 entradas 3̄ y 3 entradas 3 que no pueden emparejarse, más **1 sextete**. En
  total, **7 antitripletes netos + 1 sextete neto**, el mismo índice que en el punto de Gepner. La
  anomalía cúbica de su(3)_B sigue cancelándose: 7 × (−1) + 7 = 0.
* **El u(1)⁶ que queda no tiene anomalías.** Las direcciones x no rotas cumplen μ_φ·x = 0 para los
  vevs, luego t_A·x = 0, es decir L(x) = 0. Como P = ¼ L Q (R399), P se anula sobre ellas, también
  en las mezclas.

**El tamaño.** |φ|² = 24 g² M_P² / (192 π²) = g² M_P² / (8 π²), así que ⟨φ⟩/M_P = g/(2√2 π) ≈
0,080 con g² = ½, unos 1,9 × 10¹⁷ GeV. Frente a la masa de cuerda (≈ 0,15 M_P, R203) es ≈ 0,5:
de orden uno, como en R203. Es una estimación.

Confianza: el vacío (D exacto, F por ausencia, grupo no roto, contenido neto) es **comprobado por
código**; que el índice de su(3)_B no cambie es **argumento físico** (estándar). Todo depende del
χ guardado. Los 12 candidatos dan el mismo espectro (R399, R386), pero el vacío solo se ha buscado
con uno.

## 7. Conclusión: ¿sobrevive la quiralidad no abeliana?

**Sí, en la forma equilibrada.** Hay un vacío supersimétrico (D- y F-plano, con el FI de un lazo
cancelado) en el que su(3)_B no se rompe y conserva 7 3̄ + 1 6 netos. Lo consiguen solo dos vevs,
de unas 0,08 M_P. El grupo que queda es su(2)⁶ ⊕ su(3)² ⊕ u(1)⁶. En 6A no había quiralidad no
abeliana que conservar, y su vacío tampoco está obligado a ir al punto genérico.

Lo que este resultado **no** dice:

* que el sector sea realista: un su(3) con 7 antitripletes y un sextete no es el color del Modelo
  Estándar (allí, 3 familias dan cero tripletes netos; la quiralidad del Modelo Estándar está en
  SU(2) × U(1)). Siguiendo la indicación del propietario, los estados extra son una pregunta
  abierta, no un defecto;
* que las reglas de selección sean completas (§1: lo que falta solo quita términos);
* que los 7 3̄ + 1 6 estén confirmados fuera del marco de Kac (R385, R386).

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* el término FI a un lazo de un U(1) anómalo (Dine, Seiberg y Witten, Nucl. Phys. B289 (1987)
  589; Atick, Dixon y Sen, Nucl. Phys. B292 (1987) 109; no releídos);
* direcciones D-planas como conos de pesos positivos y F-planitud por reglas de selección (método
  estándar en orbifolds y modelos fermiónicos; lo usamos como en R175 y R200);
* la conjugación de Weyl de los automorfismos de orden finito y la alcoba de Kac (Kac, *Infinite
  dimensional Lie algebras*, 3.ª ed., cap. 8);
* que el índice quiral de un grupo no roto no cambia con vevs (estándar; Weinberg, *QFT II*,
  §22.4, para la anomalía).

**Nuestro** (sin búsqueda en la literatura): el cruce de la forma equilibrada, la localización
de la ambigüedad de χ, los vacíos explícitos y la supervivencia del su(3) quiral.

## 9. Lo que no está hecho

* Resolver la ambigüedad residual a lo largo de B1. Una opción: buscar un automorfismo de Γ que
  conmute con g' y actúe sobre B1.
* Confirmar los 7 3̄ + 1 6 por un camino independiente del marco de Kac.
* Coeficientes del superpotencial y reglas de selección completas para el orbifold asimétrico
  (simetrías solo derechas, como en R175).
* Masas de los estados vectoriales en el vacío de R389. Qué queda ligero además del índice.

## Siguiente paso

1. Calcular en el vacío de R389 qué pares vectoriales ganan masa (rango genérico de las matrices
   de masa, como en R175/R200) y cuál es el espectro ligero bajo su(3)_B × su(2)⁶ × u(1)⁶.
2. Buscar en la familia de formas de R399 una en la que el factor quiral sea su(2) × u(1) (el
   lugar de la quiralidad del Modelo Estándar) en lugar de su(3).

## Referencias

* M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B289 (1987) 589 (no releído).
* J. J. Atick, L. J. Dixon, A. Sen, Nucl. Phys. B292 (1987) 109 (no releído).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge University Press, cap. 8.
* S. Weinberg, *The Quantum Theory of Fields II*, Cambridge University Press, §22.4.
* Para R317–R319, R330–R334, R399: [core-12.md](core-12.md), [core-14.md](core-14.md); R175, R203:
  [astra-line9.md](astra-line9.md), [astra-line10.md](astra-line10.md).

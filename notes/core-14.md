# R330–R334, R399 · El modelo 6A × Z6-II en su punto de Gepner, en forma de Kac: representaciones, anomalías y familias

Registros R330–R334, R399. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-12.md](core-12.md) (R315–R319). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_fourteen.py`](../src/strings4d/core_fourteen.py); pruebas:
[`tests/test_core_fourteen.py`](../tests/test_core_fourteen.py) (6 rápidas, unos 2 min; 4 lentas con
`STRINGS4D_SLOW=1`).

## Respuesta corta

1. **El giro del punto de Gepner se reescribe como «automorfismo de red + desplazamiento»**
   (R330, R331). Con 18 reflexiones en raíces ortogonales a B1, el giro g pasa a g' = g·w, que
   conserva una cámara de Weyl. En la parte izquierda, g' es una **involución τ**: deja fijas 18
   direcciones y le da la vuelta a 4. Por el teorema de Kac, el levantamiento σ es conjugado, por
   una simetría interna del modelo, a σ' = ĝ'·e^{2πi s·p}. Leemos el desplazamiento s del propio σ
   (252 ecuaciones de fase, solución única). Lo comprobamos de forma exacta: la traza de σ' sobre
   la red izquierda coincide con la de σ, resuelta por las cargas de B1.
2. **Ahora los momentos de los estados torcidos son sus pesos gauge.** El espectro completo
   reproduce R317–R319 **estado por estado** (cargas de B1 y helicidad, en los cinco sectores
   torcidos). Además da las representaciones de **su(2)² ⊕ su(4)² ⊕ sp(4) ⊕ sp(6) ⊕ u(1)⁵**
   (R332).
3. **Anomalías** (R333). Ningún sector está libre de anomalías por separado, pero **la suma sí lo
   está**. Las anomalías no abelianas se cancelan y hay **un U(1) anómalo**, cancelado por
   Green–Schwarz con la relación universal exacta: el polinomio cúbico factoriza como
   P = ¼·L·Q. No hay anomalía global (Witten).
4. **Familias** (R334). Cada su(4) tiene **cero fundamentales netos**: bajo el grupo no abeliano
   el espectro es vectorial. La quiralidad vive solo en las cargas u(1). Restringido al grupo
   común con el punto genérico, U(1)⁶ = B1, **el índice quiral es cero en cada sector**, y el
   U(1) anómalo no tiene carga de B1. Es el mecanismo de recombinación que conecta R319 (sector
   sin torcer quiral) con R317 (espectro vectorial).
5. **La forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷** (R399) tiene la misma estructura de Kac, sobre
   Γ_L = A2² + E6³. En su punto de Gepner el grupo es su(2)⁷ ⊕ su(3) ⊕ su(3) ⊕ u(1)⁷, y **uno de
   los su(3) tiene un espectro quiral no abeliano**: 7 antitripletes netos y un sextete neto. Su
   anomalía cúbica se cancela: 7 × (−1) + 7 = 0. Hay otra vez un U(1) anómalo con Green–Schwarz
   exacto, y otra vez el índice restringido a B1 es nulo.

| Registro | Contenido | Confianza |
|---|---|---|
| R330 | Marco de Kac: g' = g·w (18 reflexiones ⊥ B1) conserva una cámara; τ = g'_L de orden 2, 18 direcciones fijas; I1 = Γ^{g'} de det 48 (𝔽₂³ ⊕ ℤ/6), raíces D4 + D6 + E7 | comprobado por código (exacto) |
| R331 | σ es conjugado a ĝ'·e^{2πi s·p}; χ = e(s·p) sobre I1 sale única de σ (252 ecuaciones, rango 18 mod 2 y mod 3) y reproduce la traza de σ resuelta por B1 | comprobado por código (identidad exacta hasta q²; la lectura de χ es numérica sobre un álgebra exacta) + teorema de Kac (literatura) |
| R332 | Espectro con pesos de g0: 72 vectoriales, 136 + 64 + 90 + 144 quirales; idéntico a R317–R319 estado por estado; tabla de representaciones | comprobado por código |
| R333 | Sin anomalías no abelianas ni globales; un U(1) anómalo con P = ¼ L Q exacto (Green–Schwarz universal); ningún sector cancela solo | comprobado por código (exacto en racionales) |
| R334 | Cero familias netas de cada su(4); índice quiral restringido a U(1)⁶ = B1 nulo en cada sector; t_A ⊥ B1; los 10 módulos del toro están cargados bajo g0 | comprobado por código |
| R399 | 1⁷2⁻⁵3⁻⁵6⁷ en Gepner: g0 = su(2)⁷ ⊕ su(3)² ⊕ u(1)⁷; 44 vectoriales y 326 quirales; un su(3) quiral (7 antitripletes + 1 sextete netos); P = ¼ L Q; vectorial sobre B1 | comprobado por código (consistencia interna; χ con una ambigüedad residual que no cambia ningún resultado; sin comprobación cruzada independiente) |

## 1. Lo básico

**El problema que quedaba.** En el punto de Gepner (R318), la red izquierda Γ_L (rango 22) tiene
las raíces E6 + D7 + E7, y el grupo gauge invariante g0 tiene rango 18. Pero el giro g solo fija
6 direcciones de la red (B1). Los otros 12 generadores de Cartan de g0 son combinaciones de
operadores de vértice e^α. Las cargas de un estado torcido bajo esos 12 generadores no son
momentos de la red, así que el método de R319 no las daba.

**La idea (forma de Kac).** Un automorfismo de orden finito de un álgebra de Lie siempre se puede
conjugar a una forma estándar: «automorfismo de diagrama τ» por «exponencial de un elemento del
Cartan fijo» (Kac, cap. 8). En la cuerda, la conjugación es e^{iX} con X un modo cero de las
corrientes izquierdas. Es una simetría de toda la teoría: conmuta con la energía y no toca a los
derechos. Así que el orbifold por σ es **el mismo modelo** que el orbifold por la forma
conjugada σ' = ĝ'·e^{2πi s·p}. En σ', el Cartan de g0 es el espacio fijo de g'. Por eso el
momento de un estado (en el espacio fijo) es directamente su peso bajo g0.

**Cómo se calcula un orbifold «giro + desplazamiento».** Es el método de siempre (R195, R317) con
dos cambios:

* La red invariante es I1 = Γ ∩ ker(g' − 1) (rango 18, det 48) en lugar de B1 (rango 6). La traza
  de σ' en el sector sin torcer lleva el carácter χ(p) = e^{2πi s·p} sobre I1.
* En el sector g'^k, los momentos están en I_k^* + k·s (desplazados).

Los osciladores izquierdos cambian: g' tiene 18 + 2 direcciones izquierdas sin girar (las 2 del
cono de luz) y 4 giradas por −1. La energía del vacío izquierdo es entonces −1 + 4 × 1/16 = −3/4
en los sectores impares y −1 en los pares.

## 2. R330: el marco de Kac

Tomamos un vector x = b + ε·y, con b genérico en B1. Las raíces positivas son las α con α·x > 0.
g lleva esta cámara a la de x·g. Reflejamos x·g en raíces simples hasta volver a la cámara, y
salen 18 reflexiones, **todas en raíces ortogonales a B1**. Por eso las cargas de B1 no cambian.
El producto w de las reflexiones da g' = g·w:

* g' es una isometría de Γ de orden 6, con polinomio característico
  (x − 1)¹⁸ (x + 1)⁶ (x² − x + 1)(x² + x + 1). La parte derecha es la de g: el plano de B6 girado
  1/6, el de B3 girado 1/3 y el de B2 girado 1/2. La parte izquierda es una **involución τ**: 18
  direcciones fijas y 4 invertidas.
* τ conserva la cámara, así que es un automorfismo de diagrama: el exterior de E6 (fija F4), el
  exterior de D7 (fija B6), la identidad en E7, e invierte una de las dos direcciones centrales.
* La red fija I1 tiene det 48, discriminante 𝔽₂³ ⊕ ℤ/6 y raíces **D4 + D6 + E7**: las raíces
  largas de F4 y de B6, y todo E7. Rangos fijos de g'^k (k = 1…6): 18, 24, 20, 24, 18, 28.

Confianza: **comprobado por código**, exacto (enteros).

## 3. R331: el desplazamiento s, leído de σ

**Cómo se lee.** El código hace lo siguiente sobre el álgebra de corrientes de R318 (304
dimensiones):

1. Toma un Cartan h0 de g0 que contiene a B1 (dimensión 18).
2. Calcula su centralizador h en g_L: un Cartan de g_L estable por σ (dimensión 22).
3. Diagonaliza ad(h) y obtiene 282 raíces, de norma 2 con la forma invariante.
4. Empareja las raíces de h con las de la red. Usa raíces simples de cámaras que contienen el mismo
   b ∈ B1, la matriz de Cartan y los productos con B1. Hay 4 emparejamientos, uno por cada
   automorfismo de diagrama de E6 y D7. Los 4 cumplen σ ↔ g' sobre las 282 raíces.
5. Para cada raíz fija α, el autovalor de σ es (−1)^{q'(α)}·e^{2πi s·α}, con q' el signo del
   levantamiento estándar de g'. Para cada par {α, g'α}, σ² da (−1)^{q'(α)+q'(αg')}·
   e^{2πi s·(α + αg')}.

Salen 252 ecuaciones para χ sobre I1, con χ = 1 sobre B1. Todas las fases son sextos. El sistema
tiene rango 18 módulo 2 y módulo 3, es consistente, y **los 4 emparejamientos dan el mismo χ**:

χ = (4, 0, 2, 0, 2, 2, 2, 2, 0, 4, 3, 3, 4, 2, 1, 2, 1, 4) (en sextos, sobre la base
`integer_kernel(g' − 1)` de I1).

**Comprobación exacta (`twining_check`).** Solo los momentos fijos contribuyen a Tr σ. Por tanto,
para todo q y todo valor de las cargas de B1:

Θ_{I1,χ}(q, y) / ∏ₙ det(1 − qⁿ g'_L) = Θ_{B1}(q, y) / ∏ₙ det(1 − qⁿ g_L).

Se cumple hasta q² en sus 163 términos (error 2·10⁻¹⁴, solo de redondeo de las fases). La
igualdad es exigente: solo 9 de esos términos son no nulos. En todos los demás, los momentos de
I1 con esa carga de B1 tienen que sumar cero con sus fases χ.

**Por qué basta χ sobre I1.** Cambiar s por un vector de I1^* no cambia ningún sector:
k·π₁(γ) = π_k(γ + γg' + …) está en I_k^*.

Confianza: el teorema de conjugación es **literatura** (Kac, cap. 8). La lectura de χ es
**numérica** sobre un álgebra exacta (tolerancia 10⁻⁶, fases redondeadas a sextos). La identidad
de trazas es **comprobado por código**.

## 4. R332: el espectro con pesos de g0

**Método.** Para los sectores k = 1, 5 usamos las trazas Z(k, l), obtenidas de Z(0, 1) o Z(0, 5)
con palabras en S y T, como en R317. El retículo M = ker χ (índice 6, |M^*/M| = 1728) lleva la
representación de Weil, y el vector inicial es χ^l sobre I1/M. Para k = 2, 3, 4 usamos además el
recuento directo con momentos en I_k^* + k·s y p_R = 0 (degeneraciones NSV de g': 2, 1, 4, 1, 2).
Todos los momentos sin masa de los sectores 2, 3 y 4 resultan fijos por g'. Se cumplen todas las
comprobaciones de R317: relaciones T, cocientes enteros, CPT entre θ^k y θ^{6−k}, y soporte de
las trazas dentro de los momentos del sector.

El sector sin torcer sale de los autovalores de σ' sobre g_L, que son exactos (enteros y sextos):
72 con autovalor 1 (g0), 32 con e(1/6), 64 con e(1/3) y 40 con −1. Los fermiones izquierdos son
los de las tres familias E_j (r = e_j − ½(1,1,1,1)).

**Comprobación contra R317–R319.** Proyectamos cada peso sobre B1 (las cargas U(1)⁶ de
`core_twelve`). Para k = 1…5, el multiconjunto (carga de B1, peso derecho r) **coincide exactamente**
con el de R317 más lo que añade R319 en el punto de Gepner (128, 180, 576, 180 y 128 términos con
signo). Por sectores, los fermiones izquierdos son θ: 64, θ²: 32, θ³: 144, θ⁴: 58 y θ⁵: 0, como en
R319.

**De dónde sale cada factor de g0.** E7 da su(4) ⊕ su(2) ⊕ su(2) ⊕ u(1)²; E6 con τ exterior da
sp(6) ⊕ u(1); D7 con τ exterior da su(4) ⊕ sp(4) ⊕ u(1); el centro da u(1). En total,
su(2)² ⊕ su(4)² ⊕ sp(4) ⊕ sp(6) ⊕ u(1)⁵.

**Representaciones** (fermiones izquierdos, notación (su(2), su(2)', su(4), su(4)', sp(4), sp(6));
4̄ es el conjugado; se omiten las cargas u(1), que están en `net_chirality`):

| sector | contenido no abeliano | dim |
|---|---|---|
| sin torcer E₁ | (1,1,1,1,1,6) + (1,2,1,6,1,1) + (2,1,1,4,1,1) + (1,1,4̄,1,1,1) + (1,2,1,1,1,1) | 32 |
| sin torcer E₂ | (1,1,1,1,1,14) + (1,1,4,1,5,1) + (2,2,1,4̄,1,1) + (1,1,1,6,1,1) + (1,1,6,1,1,1) + 2·(1,…,1) | 64 |
| sin torcer E₃ | (1,1,1,1,1,14) + (1,1,1,1,5,1) + (2,1,1,4,1,1) + (2,1,1,4̄,1,1) + 2·(1,2,1,1,1,1) + (1,…,1) | 40 |
| θ ⊕ θ⁵ | 2·(1,1,1,1,1,6) + 4·(1,1,1,1,4,1) + 2·(1,1,4̄,1,1,1) + 2·(1,2,1,1,1,1) + 4·(2,1,1,1,1,1) + 2·(2,1,1,1,4,1) | 64 |
| θ² ⊕ θ⁴ | 4·(1,…,1) + (1,1,1,6,1,1) + (1,1,6,1,1,1) + 2·(1,1,4̄,4,1,1) + 3·(1,2,1,1,1,1) + (1,2,6,1,1,1) + (2,1,1,4̄,1,1) + 2·(2,1,4,1,1,1) | 90 |
| θ³ | 2·[(1,…,1) + 3·(1,1,1,1,1,6) + (1,1,1,1,1,14) + (1,1,1,1,5,1) + 2·(1,1,4,1,1,1) + (1,1,4̄,1,1,1) + (1,2,1,1,1,1) + (1,2,1,6,1,1) + (2,1,1,4̄,1,1)] | 144 |

Más los 72 gauginos (la adjunta). Total: 72 vectoriales y 434 quirales.

Confianza: **comprobado por código** (trazas en coma flotante redondeadas a enteros; pesos y
autovalores exactos).

## 5. R333: anomalías y Green–Schwarz

Sea x un elemento del Cartan de g0 (el espacio fijo V^{g'}, con la métrica de la red, que es la
métrica cinética de las corrientes). Sumando sobre todos los fermiones izquierdos μ definimos:

* P(x) = Σ (μ·x)³, la anomalía cúbica;
* L(x) = Σ μ·x, la anomalía mixta con la gravedad;
* Q(x) = x·x.

Sin anomalías significa P = L = 0. Green–Schwarz con un único axión significa P = λ·L·Q, con
λ = ¼. Ese valor sale de la relación universal Tr Q_A / 24 = Tr Q_A³ / (6 |t_A|²).

* **Cada sector por separado falla**: ni el sin torcer, ni θ ⊕ θ⁵, ni θ² ⊕ θ⁴, ni θ³ factorizan.
  Los gauginos son vectoriales.
* **La suma factoriza exactamente** (aritmética racional en los 18³ coeficientes): P = ¼·L·Q.
* Por tanto, las anomalías no abelianas se cancelan (P = 0 en los Cartan de su(4) y de los demás
  factores), y **hay un único U(1) anómalo**. Su dirección es t_A = Σ μ, con
  Tr Q_A = |t_A|² = 5760 y Tr Q_A³ = 8 294 400 = ¼·5760². Las mezclas Tr Q_A Q_B² cumplen la
  misma relación universal, porque están dentro de P = ¼ L Q.
* **Anomalía global (Witten)**: ½ Σ ⟨μ, θ^∨⟩² es par para su(2), su(2)', sp(4) y sp(6). No hay.

Lectura física (**argumento físico**, no calculado): con un U(1) anómalo aparece a un lazo un
término de Fayet–Iliopoulos proporcional a Tr Q_A (Dine, Seiberg y Witten, 1987). El punto de
Gepner solo sería un vacío supersimétrico si algunos campos con carga Q_A de signo opuesto toman
valor esperado. Eso desplaza el vacío hacia fuera del punto de Gepner.

Confianza: **comprobado por código** (exacto).

## 6. R334: familias y el índice restringido al grupo común

**Familias.** Contamos fundamentales menos antifundamentales de cada su(4), cada uno pesado por la
dimensión del resto de la representación. El resultado es **0 y 0**. Solo el sector sin torcer
daría +4 y −2; los torcidos lo compensan. Los factores sp y su(2) son pseudorreales y no tienen
quiralidad. **Bajo el grupo no abeliano, el espectro es vectorial: cero familias netas.** Sí hay
representaciones netas quirales cuando se incluyen las cargas u(1): 42 irreps distintas, con
multiplicidad neta 1 o 2 (57 en total).

**El grupo común y la recombinación** (petición de Astra a través del padre). Los módulos del
toro que unen el punto de Gepner con el genérico son los 10 quirales neutros de R317. Tienen carga
de B1 nula, así que U(1)⁶ = B1 se conserva en todo el camino: es el grupo común. Restringimos el
índice quiral completo a B1:

* El multiconjunto de cargas de B1 de los fermiones izquierdos es **simétrico bajo q → −q en
  cada sector** (gauginos, sin torcer, θ ⊕ θ⁵, θ² ⊕ θ⁴, θ³) y en total.
* **t_A no tiene carga de B1**: el U(1) anómalo es una dirección de g0 que no está en B1.
* Los 10 módulos están **cargados bajo g0**. Dentro de cada E_j generan un g0-módulo de dimensión
  22 (de 32), 63 (de 64) y 20 (de 40). El último es (1,1,1,1,1,14) + (1,1,1,1,5,1) + (1,…,1),
  neutro bajo los u(1).

**Conclusión.** La quiralidad del punto de Gepner desaparece al restringir al grupo común. Al
moverse por los módulos, g0 → U(1)⁶ por el mecanismo de Higgs: 66 vectoriales se comen 66
quirales. Los estados que eran quirales bajo g0 (o bajo u(1)⁵ fuera de B1) se emparejan en
representaciones vectoriales de U(1)⁶ y ganan masa. **Es el mecanismo de recombinación.** Cuadra
con R317 (espectro vectorial, sin U(1) anómalo) y con el índice, que es invariante a lo largo de
direcciones planas para el grupo que no se rompe. No falta ningún sector en R317/R319: la
coincidencia de §4 es estado por estado.

Confianza: **comprobado por código** (las tres afirmaciones de la lista). La lectura «Higgs +
emparejamiento a lo largo de los módulos» es **argumento físico** (estándar). No hemos seguido
explícitamente los estados a lo largo de la deformación.

## 7. R399: la forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷

**El marco de Kac.** En su punto de Gepner, Γ_L tiene det 27 y raíces
**A2 + A2 + E6 + E6 + E6** (rango 22, sin centro). B1 tiene rango 2. Con el mismo procedimiento
(44 reflexiones ⊥ B1), g' tiene el mismo polinomio característico que en 6A. τ fija 18
direcciones: F4 en un E6, los otros dos E6 y la diagonal de A2 + A2. I1 tiene det 48 y raíces
D4 + E6 + E6.

**El desplazamiento.** Como B1 solo tiene rango 2, los datos de raíces fijan χ módulo 2 pero
dejan **una dirección libre módulo 3** (rango 17). Los 32 emparejamientos compatibles dan 4
soluciones, y con la dirección libre salen 12 candidatos. Los 12 pasan la identidad de trazas
(débil aquí: 15 términos) y los 12 reproducen los autovalores de σ en el sector sin torcer:
44, 43, 38, 44, 38, 43. Calculado con cada uno de los 12, **todo lo que sigue sale idéntico**:
recuentos, g0, anomalías y representaciones netas. La ambigüedad no afecta a ningún resultado,
aunque eso solo está comprobado a través de estos invariantes.

**Espectro.**

* g0 = **su(2)⁷ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁷** (dimensión 44). su(3)_A es la diagonal de A2 + A2;
  su(3)_B es el su(3) de raíces cortas de F4 ⊂ E6. Los dos tienen raíces de norma 1 en la métrica
  de la red (índice de inmersión 2). Los 7 su(2) están dentro de los E6.
* 44 vectoriales y **326 quirales**: 125 sin torcer (43 + 38 + 44), 78 de θ ⊕ θ⁵ (78 + 0), 81 de
  θ² ⊕ θ⁴ (39 + 42) y 42 de θ³.
* **Anomalías**: P = ¼·L·Q exacto. No hay anomalías no abelianas ni de Witten. Hay **un U(1)
  anómalo** con |t_A|² = Tr Q_A = 1440. Restringido a B1 = U(1)², cada sector es vectorial y t_A
  no tiene carga de B1.
* **Familias**: su(3)_A tiene cero fundamentales netos. **su(3)_B es quiral**: tiene 7
  antitripletes netos (contados con la dimensión del resto de la irrep) y un sextete neto. La
  anomalía cúbica cuadra: A(3̄) = −1 y A(6) = +7, así que 7·(−1) + 7 = 0. Por sectores, en
  unidades de tripletes netos: +1 sin torcer, −6 en θ ⊕ θ⁵, 0 en θ² ⊕ θ⁴, −2 en θ³. Es la primera
  vez en esta línea que sale un **espectro quiral bajo un factor no abeliano**.

**Lo que no está comprobado.** El cruce con R317 no se puede hacer aquí: `core_twelve` lleva fijos
los osciladores izquierdos de 6A (`LEFT_BOSONS`, `NLF`), así que sus trazas no valen para esta
forma. Las comprobaciones son internas: relaciones T, cocientes enteros, CPT, soporte de las
trazas, autovalores del sector sin torcer y factorización exacta de P. Como en 6A, la quiralidad
desaparece al restringir al grupo común U(1)²: lejos del punto de Gepner el espectro vuelve a ser
vectorial.

Confianza: **comprobado por código** (consistencia interna), con la salvedad de la ambigüedad
residual de χ, que no cambia ningún resultado en los 12 candidatos.

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* la forma normal de Kac de los automorfismos de orden finito (Kac, *Infinite dimensional Lie
  algebras*, 3.ª ed., cap. 8);
* los levantamientos estándar y los módulos torcidos de las álgebras de vértices de red
  (Lepowsky, Proc. Natl. Acad. Sci. 82 (1985) 8295, no releído);
* la prescripción de Vafa y las degeneraciones NSV (Narain, Sarmadi y Vafa, Nucl. Phys. B288
  (1987) 551, no releído);
* el mecanismo de Green–Schwarz en 4D con un U(1) anómalo y su relación universal (Dine, Seiberg
  y Witten, Nucl. Phys. B289 (1987) 589; Kobayashi y Nakano, Nucl. Phys. B496 (1997) 103,
  arXiv:hep-th/9612066, no releídos);
* la anomalía global de SU(2) (Witten, Phys. Lett. B117 (1982) 324).

**Nuestro** (sin búsqueda en la literatura): la forma de Kac explícita de este modelo, la lectura
de χ a partir de σ, el espectro con pesos de g0, la cancelación con un U(1) anómalo y la
comprobación de recombinación.

## 9. Lo que no está hecho

* Los niveles de cada factor de g0. P = ¼ L Q usa la métrica de la red, así que no los necesita.
* Seguir explícitamente los estados a lo largo de la deformación (masas a primer orden en los
  módulos).
* El término de Fayet–Iliopoulos y las direcciones D-planas que estabilizan el vacío.
* Forma equilibrada: generalizar `core_twelve` a sus osciladores para cruzar el espectro con un
  cálculo independiente, y quitar la ambigüedad módulo 3 de χ (por ejemplo, con la traza de σ²).

## Siguiente paso

1. Calcular el potencial D del U(1) anómalo (término FI a un lazo) y buscar las direcciones planas
   que lo anulan. ¿Lleva el vacío al punto genérico (espectro vectorial) o a otro punto con un
   grupo intermedio?
2. Para la línea de D = 4: en la forma equilibrada, el punto de Gepner da un su(3) quiral (7 3̄ +
   1 6). Hay que ver si la D-planitud del U(1) anómalo deja algún vacío donde ese su(3) sobreviva.
   En el punto genérico la quiralidad desaparece.

## Referencias

* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge University Press, cap. 8.
* J. Lepowsky, Proc. Natl. Acad. Sci. USA 82 (1985) 8295 (no releído).
* K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B288 (1987) 551 (no releído).
* M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B289 (1987) 589 (no releído).
* T. Kobayashi, H. Nakano, Nucl. Phys. B496 (1997) 103, arXiv:hep-th/9612066 (no releído).
* E. Witten, Phys. Lett. B117 (1982) 324.
* Para R302, R315–R319: [core-9.md](core-9.md), [core-12.md](core-12.md).

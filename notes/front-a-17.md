# Frente A-17 · Cuándo se puede romper un SU(3) débil, y por qué el sector ⅓ es la puerta

Registros R1780–R1785 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a17.py`](../src/strings4d/front_a17.py); pruebas:
[`tests/test_front_a17.py`](../tests/test_front_a17.py) (las rápidas tardan unos cuatro minutos con
una CPU; `STRINGS4D_SLOW=1` añade E₈³(b) y D₄⁶ con el motor exacto, tres levantamientos más de
D₁₀E₇² y la quiralidad de todos los levantamientos del grupo pequeño, una media hora). Sin Lean.
Continúa [front-a-16.md](front-a-16.md) (R1553–R1555) y [front-a-14.md](front-a-14.md) (R1531), y
enlaza con [front-b-32.md](front-b-32.md) (R1720–R1727). No toca N(A₅⁴D₄) ni Z6-I.

## Resumen en seis frases

1. **Criterio general.** Un SU(3) «débil» W solo puede romperse a SU(2) × U(1) con vevs D-planos si
   sus campos sin color tienen las dos orientaciones (3 y 3̄) o un octete. La prueba es de una línea:
   un vev que respeta el SU(2) tiene «aplicación momento» a lo largo de un solo generador T, y su
   valor es Σ qᵢ|vᵢ|²; con todas las cargas del mismo signo solo vale 0 si todo es 0.
   *(Demostración en papel + código: R1780.)*
2. **De los seis elementos con el 3 exacto, solo dos dan 3 dobletes de quarks netos**: E₈³(a) y
   D₁₀E₇²(a), y siempre con el color y el SU(2) en el mismo bloque E girado por 3A₂. D₄⁶ y D₈³ dan
   0, E₈³(b) 0, 6 o 9, y A₇²D₅² no tiene ningún SU(3). *(Código: R1781.)*
3. **D₁₀E₇²(a) supera el no-go de E₈³(a).** Sus campos sin color del SU(3) débil son 7 de una
   orientación y 1 de la otra; la ruptura es D-plana para hipercargas con exactamente 3 familias
   netas, y **el campo de la orientación opuesta viene siempre del sector ⅓**. *(Código: R1782.)*
4. **El porqué: una graduación ℤ₃ por sectores.** En el sector θᵏ los estados cargados bajo un SU(3)
   tienen la orientación k·g (mód 3). θ y θ⁵ están bloqueados a una orientación; θ² y θ⁴ llevan
   orientaciones opuestas; θ⁰ y θ³ no están graduados. Es la versión «de red» de la carga de
   Heisenberg k mód 3 de front-b-32. *(Demostración de la parte de isometría + código: R1783.)*
5. **Pero choca con la misma pared que E₈³(a): k_Y.** Las hipercargas con cargas limpias empiezan en
   k_Y = 17/3, y los acoplamientos medidos piden k_Y ≲ 1,5 a un lazo. *(Código: R1784.)*
6. **El cuadro grande:** el sector ⅓ es la puerta común de los frentes A y B. Para los antiquarks
   hace falta un sector ⅓ quiral; para el Higgs débil basta un par vectorial del sector ⅓.
   *(Argumento físico: R1785.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1780 | Criterio: ruptura D-plana W → SU(2) × U(1) ⇒ singletes de SU(2) con carga T de los dos signos (3 y 3̄) o un 8 | demostración en papel + código |
| R1781 | 3 Q netos solo en E₈³(a) y D₁₀E₇²(a), color y SU(2) en el mismo bloque 3A₂; D₄⁶, D₈³: 0; E₈³(b): 0, 6, 9; A₇²D₅²: sin SU(3). Los 1728 levantamientos del grupo pequeño son no quirales | comprobado con código |
| R1782 | D₁₀E₇²(a): 7 + 1 campos sin color del SU(3) débil, ruptura D-plana posible, siempre con un campo del sector ⅓; cargas limpias desde k_Y = 17/3 | comprobado con código (Cartan; F-planitud sin comprobar) |
| R1783 | Graduación ℤ₃: θᵏ lleva la clase k·g; θ/θ⁵ una sola orientación, θ²/θ⁴ opuestas, θ⁰/θ³ libres | isometría demostrada; masa cero en θ²/θ⁴ comprobada con código |
| R1784 | Pared de k_Y: todas las lecturas con 3 familias tienen k_Y ≥ 11/3; los acoplamientos medidos piden ≤ 1,29 (≤ 1,50 con supercompañeros) | comprobado con código (un lazo) |
| R1785 | Una sola graduación explica el bloqueo de orientación, los no-go de antiquarks y del SU(3) débil, y la salida por el sector ⅓ | argumento físico |

## 1. Lo básico

* **El modelo** es el de front-a-16: cuerda heterótica en 4D, a la izquierda una red L de 22
  dimensiones (una red de Niemeier N menos el plano del espacio-tiempo), a la derecha 6 dimensiones
  con el giro Z6-II, que gira tres planos con ⅙, ⅓ y −½ de vuelta. Los **sectores** θᵏ
  (k = 0, …, 5) son las cuerdas que se cierran tras girar k veces: «sector ⅙» = θ y θ⁵, «sector ⅓» =
  θ² y θ⁴, «sector ½» = θ³, «sin torcer» = θ⁰.
* **Lectura.** Elegimos dos factores SU(3) que sobreviven: C (el color) y W (el SU(3) «débil»), y
  dentro de W el SU(2)_L de una raíz b. Para llegar al Modelo Estándar hay que romper W → SU(2)_L ×
  U(1), como en los modelos «3-3-1» o de trinificación.
* **Orientación / trialidad.** Un estado con peso x tiene trialidad t(x) = x·(α₁ + 2α₂) mód 3 bajo un
  SU(3) de raíces simples α₁, α₂: 1 en un 3, 2 en un 3̄, 0 en un singlete o un octete. Ejemplo: el
  peso más alto del 3 tiene x·α₁ = 1, x·α₂ = 0, así que t = 1 + 2·0 = 1.
* **Términos D.** Con supersimetría N = 1 el potencial contiene, para cada generador T^a del grupo,
  D^a = Σ φ† T^a φ (suma sobre todos los campos escalares). En un vacío supersimétrico todos son 0:
  eso es «D-plano».

## 2. R1780: el criterio

**Enunciado.** Sea W = SU(3), H = SU(2) ⊂ W y T el generador de W que conmuta con H
(T = diag(1, 1, −2) en el 3, si H actúa en las dos primeras componentes). Si un vev D-plano rompe W
pero deja H intacto, entonces entre los campos sin color cargados bajo W hay componentes singlete de
H con carga T **positiva y negativa**, o una con carga 0 dentro de un multiplete no trivial.

**Demostración.**

1. Si H no se rompe, cada vev φ es un vector fijo por H.
2. La aplicación momento μ(φ) = (D^a)_a es equivariante: si φ es fijo por H, μ(φ) también, así que
   μ(φ) está en la parte de Lie(W) que conmuta con H. Esa parte es la recta de T.
3. Sobre las componentes singlete de H, T es diagonal con cargas qᵢ, así que la componente T de μ es
   **Σᵢ qᵢ |vᵢ|²**.
4. Si todas las qᵢ tienen el mismo signo y no son 0, la suma solo es 0 si todos los vᵢ son 0. ∎

**Qué dice en la práctica.** Las cargas T de los singletes de H en las representaciones pequeñas
(prueba `test_r1780_singlet_charges_of_small_irreps`):

| representación de W | singletes de H | carga T |
|---|---|---|
| 3 | 1 | −2 |
| 3̄ | 1 | +2 |
| 6 | 1 | −4 (¡como el 3, aunque su trialidad es la del 3̄!) |
| 6̄ | 1 | +4 |
| 8 | 1 | 0 (el vev «adjunto», que rompe W → SU(2) × U(1) sin coste D) |

Así que con los multipletes que aparecen en estos modelos (3, 3̄, 8): **hace falta un 3 y un 3̄, o un
8.** Un par 3 + 3̄ con |v| = |w| es D-plano: los dos términos T se cancelan. El término de
Fayet–Iliopoulos del U(1) anómalo no cambia nada: su dirección es ortogonal a todos los factores no
abelianos. R1553 era el caso «solo tripletes» de este criterio.

*Lo que no cubre:* la F-planitud (hace falta el superpotencial) y el caso sin supersimetría
espaciotemporal, donde los términos D no son exactos y la pregunta pasa a ser a qué escala se rompe W.

## 3. R1781: las lecturas de los seis elementos con el 3 exacto

Los seis elementos con D₁ = 3 y H1 (R1513, R1524) son D₄⁶, D₈³, A₇²D₅², D₁₀E₇² y dos de E₈³. En
cada uno los 15 552 levantamientos (las líneas de Wilson discretas del marco de desplazamiento) se
reparten en **dos grupos gauge, de 13 824 y 1 728 levantamientos, y los 1 728 son todos no quirales**
(60 estados en el sector ⅙; prueba lenta). Así que todo levantamiento quiral tiene el mismo grupo.

`quark_doublet_sweep` prueba **todas** las lecturas: color = cualquier factor A₂, SU(2) = cualquier
raíz simple de cualquier otro factor (también los A₁ y los SU(2) dentro de SU(4), SU(6)…), y cuenta
los dobletes de quarks netos (3, 2):

| elemento | grupo no abeliano (levantamientos quirales) | |Q netos| posibles |
|---|---|---|
| D₄⁶ | SU(3)³ | 0 |
| D₈³ | SU(4)² × SU(3) × SU(2)⁴ | 0 (y solo hay un SU(3)) |
| A₇²D₅² | sin SU(3) (R1513) | — |
| E₈³(b) | SU(6)² × SU(3)³ | 0, 6, 9 |
| E₈³(a) | SU(6) × SU(3)⁴ × SU(2)³ | 0, 3, 6 |
| D₁₀E₇²(a) | SU(4) × SU(3)³ × SU(2)³ | 0, 1, 2, **3**, 4 |

**Tres dobletes netos solo salen con el color y el SU(2) dentro de dos SU(3) del mismo bloque
girado por 3A₂** (el E₈ de E₈³(a), el E₇ de D₁₀E₇²(a)). En E₈³(a) también hay lecturas con W = SU(3)′
(el bloque A₂ + D₄) y 3 Q netos, pero ninguna admite una hipercarga del Modelo Estándar.

Con el motor exacto (todos los supercampos quirales, no solo los netos), las lecturas de E₈³(b) y
D₄⁶ cumplen el criterio (tienen 3 y 3̄ sin color), pero no tienen 3 familias.

## 4. R1782: D₁₀E₇²(a) supera el no-go

Las seis lecturas (color, W) dentro de los tres SU(3) del E₇ girado por 3A₂ dan, con el motor exacto
(326 supercampos quirales):

| sector | multipletes sin color de W |
|---|---|
| θ⁵ (sector ⅙) | 6, de una orientación |
| θ² (sector ⅓) | 1, de la misma orientación |
| θ⁴ (sector ⅓) | **1, de la orientación opuesta** |

Es decir, **7 + 1**: el criterio deja pasar. Compárese con E₈³(a), donde todo viene de θ⁵: 3 + 0.

**Hipercargas.** Hay muchas hipercargas sin anomalía con exactamente 3 familias netas
(Q = u^c = d^c = L = e^c = 3), con k_Y desde 14/3. Para cada una:

* el programa lineal de front-a-16 (pesos sin color, singletes de SU(2), Y = 0, más el término FI de
  U(1)_A con cualquier signo) encuentra **direcciones D-planas que rompen W** en buena parte de ellas;
* **todas esas direcciones usan un campo del sector ⅓** (θ⁴ con θ⁵, o θ² con θ⁴);
* con cargas limpias (ningún estado sin color con carga eléctrica fraccionaria y Q + t/3 entero) el
  menor k_Y con dirección D-plana es **17/3**; con k_Y = 14/3 hay 28 estados sin color con carga
  fraccionaria;
* Y es ortogonal a U(1)_A.

El contenido vectorial extra de la mejor lectura (k_Y = 17/3) es de tipo D, L, E: 4–5 pares D,
4 pares L y entre 6 y 15 pares E, más singletes.

*Confianza:* D-planitud al nivel de Cartan (existe un monomio invariante; Luty–Taylor,
arXiv:hep-th/9506098). F-planitud sin comprobar. Lo mismo en tres levantamientos quirales más
(prueba lenta).

## 5. R1783: la graduación ℤ₃ por sectores

**La parte demostrada.** El lema de realidad (R1531) dice: si una isometría u del conmutante de un
SU(3) cumple u(V_⊥) = −V_⊥ + δ, entonces σ = −u lleva la clase de trialidad t del sector θ a la clase
c − t, y fija la clase g = 2c. El sector θᵏ usa el desplazamiento kV en lugar de V. Repitiendo la
cuenta: σ(z_⊥ − kV_⊥) = (kδ − u z_⊥) − kV_⊥, así que t ↦ k·c − t, y **la clase fija es k·g**; la
gemela de los singletes es −k·g. Por ejemplo, con g = 1: θ fija la clase 1, θ² la 2, θ³ la 0 (3·1 = 3
≡ 0), θ⁴ la 1, θ⁵ la 2.

**La parte comprobada con código.** En el sector ⅙ los estados sin masa son estados fundamentales y
la clase −g está prohibida (R1531). En θ² y θ⁴ podría haber osciladores, así que no está demostrado
que solo aparezca la clase k·g. Pero en todos los casos calculados (`sector_trialities`: cada SU(3)
de E₈³(a), E₈³(b), D₁₀E₇²(a) y D₄⁶, dos levantamientos quirales de cada uno, todos los supercampos):

* cada sector torcido k = 1, 2, 4, 5 tiene **una sola trialidad**, igual a k·g′ con un g′ por factor
  (g′ = −g en la numeración de sectores del motor exacto);
* θ⁰ y θ³ tienen las dos.

| sector | clase | consecuencia |
|---|---|---|
| θ, θ⁵ (⅙) | ±g | una sola orientación: el bloqueo de R1531 |
| θ², θ⁴ (⅓) | ∓g | orientaciones **opuestas** entre θ² y θ⁴ |
| θ³ (½), θ⁰ | 0 | sin preferencia |

Es exactamente la regla de front-b-32 (R1720): la carga de Heisenberg de los puntos fijos en θᵏ es
k mód 3. Ahí la carga la lleva el toro de los puntos fijos; aquí, la red. Son dos caras de la misma
graduación: θᵏ lleva k veces la clase de θ.

**Consecuencia.** «Solo tripletes» es lo genérico cuando **todos** los campos sin color de W vienen
del sector ⅙. Es lo que pasa en E₈³(a), cuyo sector ⅓ está vacío (R1533). Hay dos salidas:

1. **el sector ⅓**, que trae las dos orientaciones (θ² y θ⁴ son opuestos): es la salida de
   D₁₀E₇²(a);
2. **los sectores sin torcer o ½**, que no están graduados: es lo que pasa en E₈³(b) y D₄⁶, pero ahí
   no hay 3 familias.

*Lo que falta:* demostrar por qué el sector ⅓ de los bloques E₈ no tiene estados sin masa, y que la
clase k·g vale también para los estados con osciladores de θ² y θ⁴.

## 6. R1784: la pared de k_Y

k_Y = 2|y|² mide la normalización de la hipercarga Y = y·p (5/3 en SU(5)). Cuanto mayor es, más débil
es el acoplamiento de Y en la escala de la cuerda.

| lecturas con 3 familias | k_Y mínimo | k_Y mínimo con cargas limpias |
|---|---|---|
| E₈³(a) (R1552) | 11/3 | 17/3 |
| D₁₀E₇²(a) (R1782) | 14/3 | 17/3 |

A un lazo (método de core-64, umbrales |δ| ≤ 1, α_cuerda ≤ ¼):

| contenido por debajo de la escala de la cuerda | k_Y permitido |
|---|---|
| SM + los pares D, L, E del propio modelo (hasta 5, 4, 26) | ≤ 1,29 |
| MSSM + esos pares | ≤ 1,50 |
| SM + Q, U, D, L, E vectoriales arbitrarios (≤ 3 de cada) | ≤ 3,08 |
| MSSM + lo mismo | ≤ 7,28 |

Así que **17/3 no cabe** con el contenido propio, ni sin supercompañeros. Solo con supercompañeros y
quarks vectoriales Q, U ajenos al modelo. D₁₀E₇²(a) pasa la prueba D-plana pero no la de los
acoplamientos.

## 7. R1785: el cuadro grande

**Un objeto, cuatro resultados.** La graduación «θᵏ lleva k veces la clase de θ» (R1783, y R1720 en
los módulos) explica:

1. que el sector ⅙ tenga color de un solo lado (R1531);
2. que los puntos fijos no den antiquarks quirales (no-go A y B de front-b-32, R1724–R1725);
3. que el SU(3)_L de E₈³(a) no se pueda romper (R1553): todo viene de θ⁵ porque el sector ⅓ está
   vacío;
4. que D₁₀E₇²(a) sí pueda: el par opuesto viene del sector ⅓.

**La puerta común es el sector ⅓.** Front B (R1726, R1727, front-b-33) necesita un sector ⅓
**quiral** para los antiquarks, y propone el Yukawa θ · θ² · θ³ (⅙ + ⅓ + ½ = 1). Aquí basta un sector
⅓ **vectorial**: un par 3 + 3̄ es justo lo que necesita un Higgs que rompe W. Dicho de otra forma: la
regla ½ + ⅓ + ⅙ = 1 pide los tres sectores, y el no-go de E₈³(a) es lo que pasa cuando falta el
sector ⅓.

**Relación con la cadena de Front B** (3 familias = 3 puntos fijos ⇒ Z6-II ⇒ plano sin raíces,
R1490–R1494). En E₈³(a) y D₁₀E₇²(a) el 3 de las familias es un triplete de un SU(3) gauge de
familias (R1557), no los puntos fijos; por eso escapan del no-go B. La graduación no depende de esa
elección: vale para cualquier SU(3) que sobreviva, sea color, débil o de familia.

**Lo que queda es k_Y.** Las dos lecturas con 3 familias tienen Y con una componente grande en los
U(1) (el SU(3) débil solo aporta 2·(1/6) = 1/3 a k_Y). Es la pared siguiente.

## 8. Callejones y avisos tempranos

* **D₄⁶, D₈³, E₈³(b), A₇²D₅²:** ninguna lectura con 3 familias (R1781).
* **«Una línea de Wilson discreta cambia el grupo»:** los 1728 levantamientos del grupo pequeño son
  todos no quirales (R1781).
* **«W = SU(3)′ en E₈³(a)»:** 3 Q netos pero ninguna hipercarga del Modelo Estándar (R1781).
* **D₁₀E₇²(a) con k_Y = 14/3:** tiene 28 estados sin color con carga fraccionaria (R1782).
* **D₁₀E₇²(a) en conjunto:** pasa la prueba D-plana, pero k_Y ≥ 17/3 no cuadra con los acoplamientos
  medidos a un lazo (R1784).

## 9. Siguiente paso concreto

1. **La pared de k_Y.** Buscar una cota inferior general de k_Y para lecturas con el SU(2) dentro de
   un bloque 3A₂, o lecturas con el SU(2) en otro sitio (dentro de SU(4)/SU(6), o un A₁ de verdad, que
   en D₁₀E₇² da 4 familias, R1535) donde Y viva menos en los U(1).
2. **El sector ⅓ en los bloques E₈:** demostrar por qué está vacío en E₈³ y no en D₁₀E₇², y la clase
   k·g para los estados con osciladores.
3. **Juntar los dos frentes:** un modelo con el sector ⅓ quiral (front-b-33, ℤ₆ × ℤ₂) daría a la vez
   antiquarks y el par 3 + 3̄ del Higgs débil; comprobar el criterio R1780 allí.

## Referencias

* M. A. Luty, W. Taylor, *Varieties of vacua in classical supersymmetric gauge theories*,
  arXiv:hep-th/9506098 (direcciones D-planas e invariantes holomorfos).
* G. Kempf, L. Ness, *The length of vectors in representation spaces*, Lecture Notes in Math. 732
  (1979) 233 (aplicación momento y órbitas cerradas; de memoria).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070.

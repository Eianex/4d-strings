- **Eslabón de la ley:** «el 8 no cabe», dentro de F3. **Decisión en 4D que cambia:** el dato prestado «tantos quarks como antiquarks zurdos» se cambia por otro que se mide de verdad: *todos los quarks pesan*.
- **Impuesto:** nada nuevo. Las condiciones de core-law4.
- **Deducido:** la igualdad sale de «todos los quarks pesan, con el color entero». No sale de las sumas de cargas en D = 8.
- **Seguir o cerrar:** **se cierra.** Hay una cuerda guardada con el excedente: hace falta *algún* dato, y ya sabemos cuál.

# core-balance: ¿hace falta decir «tantos quarks como antiquarks zurdos»?

> **Nota del 31 de diciembre de 2026, integración 97.** La razón «solo 3 y 3̄» se cambia: basta que lo único con color que sienta la débil con ese giro sean quarks (R15684). La lista de R8304 ya la quitaba F2.

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15400 a R15407. Programa repetido, misma salida. *R15405 y R15407 entran como heurísticos:* a mano. Las palabras de F3 y F4 están en [core-law4](core-law4.md). La hipótesis `HBalance` de Lean no cambia.

## Una página para el propietario

**La pregunta.** En 4 dimensiones las cuentas obligan a que haya tantos quarks zurdos como antiquarks zurdos. En 8 lo poníamos como dato. ¿Se puede deducir?

**Respuesta.** *De las cuentas, no: hay un ejemplo. De que los quarks pesan, sí.*

**Paso 1. La cuenta que hay que pagar.** Llamo N a los dobletes de quarks (cada uno son 2 quarks) y b a los quarks zurdos que sobran. En 8 dimensiones todo cuadra si

> b × (nivel de la débil) = 12 × N, con el color a nivel 1.

Con N = 1 y nivel 1 sobran 12. A nivel 2 sobran 6; a nivel 3, 4. Se divide 12 entre el nivel. *Nunca sale 0.*

**Paso 2. ¿Cabe en la cuerda?** Sí. El color y la débil ocupan menos de 5, y hay sitio para 18.

**Paso 3. ¿Existe una cuerda así?** Sí, y ya la teníamos: 8 dimensiones, sin taquiones, fuerzas SU(9) × SU(9). Miro dentro el color y la débil:

> dobletes: **3**, que son 3 × 2 = 6 quarks. Sueltos: **30**. Total: 6 + 30 = **36** = 12 × 3.

Tres dobletes de quarks zurdos y ningún antiquark zurdo ligero. *Cumple todo lo demás.* Luego el dato hacía falta.

**Paso 4. ¿Se parece a nuestro mundo?** No, y se ve en algo medido. Un quark pesa cuando un quark zurdo se junta con un antiquark zurdo. Si sobran 36, *36 quarks no pesan nunca*. Los nuestros pesan todos: el más ligero, unos 2,14 MeV, a más de 30 veces el error de ser cero.

**El dato nuevo.** «Todos los quarks pesan» se dice igual en cualquier dimensión, sin contar manos. De ahí sale b = 0, y con b = 0 el 8 cae.

**Una segunda salida, por la electricidad.** Con las cargas eléctricas conocidas, el 8 tampoco cuadra para *ningún* número de quarks y antiquarks de los que vemos, si hay al menos un antiquark.

**Qué no dice.** Sigue sin explicar por qué hay 4 dimensiones: cambia un dato por otro mejor.

**Confianza.** *Las sumas, exactas por código. El ejemplo, a primer orden y con una cuerda calculada antes. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15400 a R15407, propuestas. Programa: [core_balance.py](../scripts/core_balance.py), unos segundos; salida: [core_balance.txt](../data/core_balance.txt). No reclamo novedad.

## 0. ¿Estaba ya contestado?

**La mitad.** R8302 y R14042 tienen b k₂ = 12 N. R14166 da (1 doblete, 1 antiquark) a niveles 1 y 12 y dice «sin ningún dato, D = 8 queda abierto». R14766 lo ve en la garganta SU(16), que incumple la condición 3 (fuerza que cambia de sitio en sitio). R8303 midió 12 en la cuerda SU(9)².
*Nuevo aquí:* que esa cuerda sirve de ejemplo contra la frase de la ley; la cuenta con hipercarga y números libres; la torre entera; y el cambio de dato.

## 1. Las sumas de D = 8 con excedente (R15400)

N dobletes (3,2), n tripletes sueltos netos (3,1), b = 2N + n. C color, W débil, p₁ curvatura. *Sin carga suelta, la forma entera es:*

    tr C³ × [ b (tr C² − p₁)/144 + N tr W²/12 ]

| Suma | Coeficiente | Con un solo campo que paga |
|---|---|---|
| color⁵ | b/144 | fija k₃ = 1 |
| color³ × gravedad | −b/144 | fija el pago |
| color³ × débil² | N/12 | **b k₂ = 12 N** |
| color² × débil², débil⁵, gravedad sola | 0 | nada que pagar |

| k₂ | b, N = 1 | n | b, N = 3 | n |
|---:|---:|---:|---:|---:|
| 1 | 12 | 10 | 36 | 30 |
| 2 | 6 | 4 | 18 | 12 |
| 3 | 4 | 2 | 12 | 6 |
| 4 | 3 | 1 | 9 | 3 |
| 6 | 2 | 0 | 6 | 0 |
| 9 | – | – | 4 | −2 |
| 12 | 1 | −1 | 3 | −3 |
| 18 | – | – | 2 | −4 |
| 36 | – | – | 1 | −5 |

*La más pequeña:* **un doblete y nada más** (N = 1, n = 0, k₂ = 6), o un doblete y un antiquark (k₂ = 12). *La más parecida a tres familias:* 3 dobletes y 5 antiquarks, donde nosotros tenemos 6; pide la débil a nivel 36. Las anomalías globales no las he mirado.

## 2. Sitio, coste y torre entera (R15401, R15402)

- **Sitio.** Lado de 24: quedan 18. Color de nivel 1 ocupa 2 y la débil 3k₂/(k₂ + 2) < 3: menos de 5. *Todas caben.* En el lado de 12, el quark gasta 1/8 + 3/8 = 1/2, como siempre; las fuerzas no van ahí.
- **Coste.** El doblete paga 1/3 + 3/(4(k₂ + 2)) ≤ 7/12, y hay 1.
- **Torre.** Contar los estados de una mano de *todos* los niveles pide una función modular (de Jacobi): (θ₃ − θ₃̄) η¹⁶ × h, con h de peso 0, índice k₂ y primer término ζ + n + ζ⁻¹. Para N = 1 existe *en los seis casos*: con k₂ = 1, 2, 3 y 4 son los generadores conocidos; con 6 y 12, cocientes de thetas, enteros y con energías permitidas hasta el orden q⁶.

**Ni las sumas, ni el sitio, ni la torre quitan el excedente.** *Que haya función no quiere decir que haya cuerda.* Para N = 3, los casos b = 4, 2 y 1 no los he mirado en la torre.

## 3. El ejemplo (R15403, R15404)

**La cuerda.** R8224, publicada en arXiv:2406.00185: heterótica, D = 8, SU(9)² × U(1)², sin taquión, con (84,1) + (1,84) + 3 (9,9) de una mano. Solo uso su contenido guardado.

**La forma se anula con k₃ = k₂ = 1:** es (36/144) tr C³ × (tr C² + tr W² − p₁), exacto.

**a. Sin salir de una dirección plana.** Los escalares 84 llenan e₁₂₃ + e₄₅₆ + e₇₈₉. *No cuesta energía a primer orden:* cada índice aparece una vez, y su término de carga es proporcional a la identidad.
- SU(9) → SU(3)³, dimensión 24 por código. Color = la primera. La débil es un SU(2) *dentro* de la segunda.
- Queda (3,3,3) + 3 × [(3,1,1) + (1,3,1) + (1,1,3)] × 9. *Los antitripletes de color de la 84 toman masa.*
- Con color: 9 + 27 = **36 tripletes y ningún antitriplete ligero**. Dobletes: 3.
- R9245 da la energía de un lazo constante a lo largo de estas direcciones. Cerca del punto SU(9)² ningún escalar conocido baja (R9264); *lejos, sí* (R9265). El dilatón se mueve.

**b. Con justo SU(3) × SU(2).** Valores genéricos de los escalares neutros dejan dimensión 8 + 3 = 11 dentro del primer SU(9). Hay 4 (3,2) y 1 (3̄,2): el (3̄,2) se junta con uno y pesa. Los 4 antitripletes sueltos también. **Quedan 3 (3,2) + 30 (3,1).** *Solo teoría de grupos: el potencial no está calculado.*

*Comprobación bonita:* en D = 8 la masa de dos zurdos pide un acoplo antisimétrico, y el de 84 × 84 × 84 lo es.

**Frente a la ley.** Condiciones 1 a 13, sí, a orden más bajo. F1, sí. F2, sí: ningún antiquark zurdo ligero siente la W, porque no hay ninguno. Color, solo 3. **Solo falla la igualdad.** *En (a) la débil es parte de una fuerza mayor, que la prueba actual admite.*

## 4. Traducir el excedente a algo medido en 4D (R15405)

1. El color queda entero cuando la débil se rompe. Luego b no cambia: es un número neto de tripletes.
2. Una masa junta dos zurdos en un neutro de color: 3 con 3̄. Vale en D = 4 y en 8, donde la antipartícula cambia de mano.
3. Si *todos* los quarks pesan, a cada triplete le toca un antitriplete. **b = 0.** ∎
4. Con b = 0, color⁵ pide k₃ α = 0, con k₃ > 0; queda N/12 sin pagar. **D = 8 fuera** (R14706).

**¿Es honesto importarlo?** *Sí, más que la igualdad.* «El color trata igual a las dos manos» es un hecho del color, no de la dimensión: se ve en que los quarks pesan sin romperlo. Ninguna palabra dice 4. Sigue siendo un dato medido aquí y llevado allí.

**Lo que se mide.** PDG, revisión de masas: m_u = 2,14 ± 0,08 MeV a 2 GeV, y «*differs from zero by more than 30 times the quoted error*». Es una masa del esquema MS̄, sacada con retículo.

**Lo que no arregla.** «Color con mano, solo 3 y 3̄» sigue haciendo falta: 4 (3,2) + (3̄,3) + 5 (3̄,1) tiene el color equilibrado, luego puede pesar, y cierra las sumas (R8304).

## 5. Segunda salida: la hipercarga (R15406)

Números libres de lo conocido: a_Q (3,2)₁⸝₆, a_u (3̄,1)₋₂⸝₃, a_d (3̄,1)₁⸝₃, y *cualquier* materia sin color. La hipercarga sigue sin masa, así que solo paga B. S es la suma de hipercargas de los dobletes sin color. Condiciones exactas:

1. k₂ (2a_Q − a_u − a_d) = 12 a_Q
2. (k₂ − 1)(2S + a_Q) = 0
3. 6S + k₂ (2a_Q + 2a_d − 4a_u) = 9 a_Q
4. el nivel de la hipercarga es positivo: a_Q > 8a_u + 2a_d

- **Si k₂ = 1:** a_u + a_d = −10 a_Q. Sobran quarks sueltos zurdos: la mano contraria a la que se ve.
- **Si no:** 2S = −a_Q, y 1 y 3 dan a_u = a_d = m, k₂ = 6a_Q/(a_Q − m). Por 4, 10m < a_Q. Con m > 0, k₂ quedaría entre 6 y 6,67, y tiene que ser entero. **Luego m = 0 o negativo.**

Sin mano equivocada solo queda (a_Q, 0, 0): dobletes sin ningún antiquark, con k_Y = 2/3. Ahí el positrón costaría 1/k_Y = 3/2 > 1 y no puede ser ligero. **Con un solo antiquark u o d neto, D = 8 no cuadra.** *El programa lo repite con números hasta 60.*

Cuesta más datos (tres cargas y la mano de tres quarks). La sección 4 es más corta. *Tiene una ventaja:* no pide masas.

## 6. Veredicto (R15407)

**HACE FALTA un dato, con ejemplo.** La igualdad no se deduce en D = 8 de las sumas, el sitio ni la torre. **Pero no tiene que ser esa frase.** Se deduce de otra, medida y sin dimensión dentro.

**Palabras exactas para F3:**

> **F3.** *Color SU(3) y débil SU(2). Todos los quarks pesan, y el color sigue entero. Color con mano, solo 3 y 3̄.*

**Nota debajo:**

> *De que todos pesan sale que hay tantos quarks como antiquarks zurdos: cada masa junta uno con otro. En 4 dimensiones, además, lo obligan las cuentas. En 8, no: una cuerda publicada, sin taquiones, tiene 3 dobletes y 36 quarks zurdos sin pareja.*

Y F4 debe decir «pesan poco, *pero no cero,* frente a la cuerda».

| Impuesto | Observado, en 4D | Deducido |
|---|---|---|
| cuerda cerrada, débil, un campo que paga | los quarks pesan; el color, entero | b = 0 |
| lados 24 + 12 | la débil distingue quark de antiquark zurdo | b k₂ = 12 N, k₃ = 1 |
| | solo 3 y 3̄ con mano | D = 8 fuera |

*El número de condiciones no cambia. Cambia la calidad de un hecho.*

## 7. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [PDG 2024, Quark Masses](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-quark-masses.pdf) | m_u y su distancia a cero; buscado en el texto, no leído entero |
| [math/9906190](https://arxiv.org/abs/math/9906190), Gritsenko, resumen y ejemplo 1.1 | los cuatro generadores enteros de peso 0 y el cociente ϑ(2z)/ϑ(z). *Los primeros términos de índices 1, 2 y 3 los cito de memoria* |
| [arXiv:2406.00185](https://arxiv.org/abs/2406.00185), resumen | cuerdas sin taquión en D = 8, materia de una mano, energía positiva |

## 8. Límites

1. El contenido de SU(9)² viene de R8224 y R8970; no lo recalculo. Vale a primer orden; el dilatón no está quieto, y la ley no pide que lo esté.
2. En 3b falta el potencial. En 3a la débil está dentro de un SU(3).
3. El acoplo 84³ lo doy por presente: las cargas lo permiten. No he calculado su valor.
4. La sección 5 supone los niveles usuales y que ningún escalar paga hipercarga, porque eso le daría masa al fotón.
5. No sé si existen cuerdas con k₂ mayor que 1 y excedente.
6. Misma línea; nadie lo ha revisado.
7. **Ejecutado:** `core_balance.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15400 | In D = 8, N (3,2) + n (3,1) without abelian charges has the whole ten-form tr C^3 [b (tr C^2 - p1)/144 + N tr W^2/12]; one two-index field pays it iff k3 = 1 and b k2 = 12 N, b = 2N + n: six cases for N = 1 and nine for N = 3 | symbolic; completes R8302 and R14166 |
| R15401 | Every one of those cases fits: colour and weak force use less than 5 of the 18 left on the side of 24, and the quark doublet costs at most 7/12 of 1 | symbolic |
| R15402 | For N = 1 the count of one-handed states on all levels, (theta_3 - theta_3bar) eta^16 h, exists in the six cases, h a weak Jacobi form of weight 0 and index k2 with first term zeta + n + 1/zeta | symbolic for k2 = 4, 6, 12 through q^6; literature for 1, 2, 3; existence of a function, not of a string |
| R15403 | COUNTEREXAMPLE: the tachyon-free D = 8 string SU(9)^2 x U(1)^2 on the flat direction e123 + e456 + e789 has colour SU(3), a weak SU(2) inside another SU(3), three net left quark doublets, 36 left triplets and no light left antitriplet; it meets every condition of the draft law at lowest order except equal numbers of left quarks and antiquarks | numerical; content from R8224 |
| R15404 | Generic neutral scalars of the same string leave exactly SU(3) x SU(2) of one SU(9), with 3 (3,2) + 30 (3,1) light after the pairs (3bar,2) with (3,2) and (3bar,1) with (3,1) get mass | numerical; group theory only, no potential |
| R15405 | If every quark has a mass with colour unbroken, the numbers of left triplets and left antitriplets are equal, in D = 4 and in D = 8; so the balance of F3 follows from a measured fact that names no dimension | symbolic, by hand |
| R15406 | With the known hypercharges, any colour-free matter and any net numbers aQ > 0, au, ad >= 0 with at least one antiquark, the D = 8 sums cannot be paid by one two-index field with whole weak level and positive hypercharge level | symbolic, by hand and by code to 60 |
| R15407 | VERDICT: some datum is needed to remove D = 8; the equality of left quarks and antiquarks can be replaced in F3 by 'every quark has a mass and colour stays whole' | symbolic, given R14706 and R15403 |

**Dependencias:** R15400 de R8302 y R14166; R15403 y R15404 de R8224, R9245, R9264 y R15400; R15405 de R13000; R15406 de R15400; R15407 de R14706, R15403 y R15405. Libres: R15408 a R15419.

**Notas para otros:** R15326, «a datum that follows from R15405». R14766, «a string of constant strength exists: R15403». R12784 y las cuerdas abiertas, sin cambio.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 10. Siguiente paso

Poner las palabras de F3 y F4 en la cuarta edición. Para otro modelo, una sola comprobación: la sección 3a, si la dirección plana conserva los tres dobletes. *Nada más en D = 8.*

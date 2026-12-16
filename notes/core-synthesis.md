# R205–R209 · Síntesis del núcleo: ¿«6A izquierdo sin raíces + canal C derecho» obliga a D = 4?

Registros R205–R209. Autor `opus-5.5-high`, 16 de diciembre de 2026. Reúne
[el estado del núcleo](intrinsic-core-status.md) (R134, H1–H8),
[la rama D = 6](intrinsic-core-d6.md) (R165–R168) y [sus orbifolds](intrinsic-core-d6-orbifold.md)
(R180–R183), [K3 × toro](k3-torus.md) (R150–R153), [la red de Narain](k3-narain.md) (R170–R174),
[el padre sin raíces](rootless-6a.md) (R185–R189) y [su espectro](rootless-spectrum.md)
(R195–R198). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_synthesis.py`](../src/strings4d/core_synthesis.py); pruebas:
[`tests/test_core_synthesis.py`](../tests/test_core_synthesis.py) (7 pruebas, unos 10 s).

## Respuesta corta

**No.** «6A izquierdo con padre sin raíces + canal C a la derecha» no obliga a D = 4. Deja
exactamente **D = 4 o D = 6**, y las dos se realizan con modelos explícitos que están en pie de
igualdad respecto a C. A2 no sale como consecuencia. Lo que separa D = 4 de D = 6 es la hipótesis
H4 de R134 («el giro interno izquierdo es una permutación»). Con un padre sin raíces, H4 se puede
escribir de forma invariante como una **positividad**:

> Tr(g | corrientes izquierdas internas de peso 1) = m₁ − (D − 2) ≥ 0, con m₁ = 2 invariante.

Con esto, D − 2 ≤ 2. La paridad de H3 y D ≥ 3 dan D = 4, y la igualdad de A2 sale gratis. Pero H4
sigue siendo una **hipótesis de selección**: no la deduce ni C ni ninguna condición de
consistencia que conozcamos.

| Registro | Contenido | Confianza |
|---|---|---|
| R205 | C **nunca** sobrevive a la proyección GSO, en ninguna dimensión. En el trío, la simetría de etiquetas es e^{iπJ₀} y su cuadrado es la GSO J. Solo a·b (carga 1) puede quedar | comprobado por código (6 + 95 portadores) + literatura (BDFM) |
| R206 | El giro derecho del modelo sin raíces de 6D (R197), la rotación (1/6, −1/6) de T⁴, lleva el canal C en la misma forma «sin proyectar» que el de 4D: 243 de 729 pares de rotaciones del punto de Gepner E × E′ | comprobado por código (exacto) |
| R207 | Censo en D = 3, …, 10: H3 + C (portador con det 1 y orden 6 fiel) + un modelo 6A sin raíces con orden derecho 6 deja **D ∈ {4, 6}** | comprobado por código + resultados previos |
| R208 | Teorema: con H1–H3, padre sin raíces con m₁ = 2 y H4 en forma de positividad, D = 4. **H4 es independiente** de todo lo demás: R197 cumple H1–H3 y H5–H8 y vive en D = 6 | deducción exacta; independencia: comprobado por código (R196, R197) + este censo |
| R209 | A2′ (D − 2 = índice torcido derecho) **depende del representante**: 2 en K3 con 6A, 1 en T⁴ con la rotación, 0 en T⁴ × T². No es un selector invariante | comprobado por código (exacto) |

## 1. Lo básico

**El canal C (R039, R123).** A la derecha, la cuerda heterótica lleva una teoría superconforme
interna con supersimetría N = 2. Esa supersimetría trae una corriente U(1), J, cuya carga llamamos
q. Un **primario quiral** es un campo con peso conforme h = q/2. El canal C pide:

* dos primarios quirales a y b de pesos 1/6 y 1/3 (cargas q = 1/3 y 2/3) con producto a·b ≠ 0, que
  tiene peso 1/6 + 1/3 = 1/2;
* una simetría g de orden 6 que les ponga **etiquetas** ℓ = 6 × peso: ℓ(a) = 6 · 1/6 = 1 y
  ℓ(b) = 6 · 1/3 = 2. g multiplica un campo de etiqueta ℓ por e^{2πiℓ/6}.

**La carga central derecha.** En el cono de luz, el lado derecho tiene carga central transversa 12.
Cada dirección transversa del espacio-tiempo se lleva un bosón (c = 1) y un fermión (c = 1/2), es
decir 3/2. Con D dimensiones hay D − 2 direcciones transversas, así que la parte interna tiene
c_R = 12 − (3/2)(D − 2). Ejemplos: D = 4 da 12 − 3 = 9; D = 5 da 12 − 4,5 = 7,5; D = 6 da
12 − 6 = 6.

**La GSO (H3).** La proyección GSO quita los estados cuya carga U(1) interna no es entera. La
implementa el operador J = e^{2πiJ₀}, que multiplica un estado de carga q por e^{2πiq}. Solo se
quedan los estados con J = 1. Esto exige c_R ∈ 3ℤ (Banks, Dixon, Friedan y Martinec, Nucl. Phys.
B299 (1988) 613; literatura). En los modelos de Gepner, J multiplica cada campo x_j por
e^{2πi/K_j}, con K_j = k_j + 2.

**m₁ con padre sin raíces (R186).** m₁ es el número de ciclos de longitud 1 de g a la izquierda.
Si la red madre no tiene raíces (como la de Leech), m₁ es la traza de g sobre las corrientes
izquierdas de peso 1 en un punto genérico del espacio de módulos. Es un invariante de la teoría, y
para 6A vale 2.

## 2. R205: por qué C no sobrevive a la GSO, y qué queda

**El lema (elemental).** En el trío, a y b son primarios quirales, así que h = q/2. La etiqueta es
ℓ = 6h = 3q. g multiplica a por e^{2πiℓ/6} = e^{2πi·3q/6} = e^{iπq}. Es decir:

> **En el trío, la simetría de etiquetas actúa exactamente como e^{iπJ₀}, la «mitad» de la GSO.**
> Su cuadrado, e^{2πiJ₀}, es J.

Ejemplo: en a, q = 1/3. g da e^{iπ/3} = e^{2πi/6} (etiqueta 1) y g² da e^{2πi/3} = J(a) ≠ 1. En b,
q = 2/3, g da e^{2πi/3} (etiqueta 2) y g² da e^{4πi/3} = J(b) ≠ 1.

**Consecuencia.** Como q(a) = 1/3 y q(b) = 2/3 no son enteros, J mueve a y b, y la GSO los quita.
Esto vale en todas las dimensiones (c_R = 3, 6, 9). Lo único del trío que puede quedar es el
producto a·b, con q = 1/3 + 2/3 = 1 (entero), h = 1/2 y etiqueta 1 + 2 = 3: g lo multiplica por
e^{2πi·3/6} = −1. La parte de orden 3 de las etiquetas del trío **es** la GSO, así que en la teoría
física no tiene contenido propio. Esto precisa la advertencia de R167.

**Comprobado por código** (`test_trio_never_survives_gso`, `test_label_symmetry_is_half_r_rotation_on_trio`):

* en los 6 portadores de Gepner con trío graduado de c = 6 y en los 95 de c = 9, el testigo tiene
  cargas (1/3, 2/3, 1), etiquetas (1, 2, 3) y solo a·b es invariante bajo J. En c = 3 no hay ningún
  portador con graduación ℤ₆ (`carrier_census(3)`);
* en los 6 portadores de c = 6, toda simetría de etiquetas de R166 actúa en su trío como e^{iπJ₀} y
  su cuadrado como J;
* los primarios quirales invariantes bajo J (los monomios del sector sin torcer) tienen todos peso
  en (1/2)ℤ: 1/2 y 1 en c = 6.

**¿Hay una versión invariante de C?** Lo más que sobrevive a la GSO es:

> **C♭.** La teoría física derecha tiene una simetría g_R de orden 6, **fiel** (de orden 6 también
> después de la GSO), que conserva el flujo espectral (det g_R = 1). Además, existe una
> **cubierta** (la teoría sin proyectar, de la que la física es el orbifold por J) en la que g_R
> etiqueta un trío.

La primera mitad es invariante: es H6 con las condiciones de R166. La segunda no lo es, porque una
misma cubierta da teorías físicas distintas. Por ejemplo, (1)⁶, seis copias del modelo cúbico
x³, da **K3** si se proyecta con la J diagonal y **T⁴ = E × E′** si se proyecta con J₁ × J₂ (una
por cada curva cúbica). El trío vive en la cubierta común. Así que **C no puede distinguir K3 de
T⁴**, y mucho menos la dimensión. Confianza: lema y censo, **comprobado por código**; la
integralidad de las cargas bajo la GSO, **literatura**; la conclusión sobre C♭, **argumento
físico**.

## 3. R206: el modelo de 6D lleva C igual que el de 4D

**Los modelos sin raíces que tenemos** (todos con 6A a la izquierda y m₁ = 2 invariante):

| modelo | D | giro derecho g_R | orden de g_R | fuente |
|---|---|---|---|---|
| CHL ℤ₆ | 4, 5, 6 | trivial (más un desplazamiento) | 1 | R185, R187 |
| R188 / R195 | 4 | rotación (1/6, −1/6, 0) de T⁶ | 6 | R188, R195 |
| R197 | 6 | rotación (1/6, −1/6) de T⁴ | 6 | R196, R197 |

**CHL.** g_R = 1, así que no hay simetría de etiquetas de orden 6 en el giro: C, tal como la usa
R134 (la simetría de etiquetas es la parte derecha del giro, H6), falla en D = 4, 5 y 6 por igual.
Si se permite que la simetría de etiquetas sea una simetría global de la derecha no orbifoldeada,
C pasa a depender solo del punto del espacio de módulos del toro derecho, y vale igual en todas
las D. En los dos casos C no distingue dimensiones.

**R188 frente a R197: el hecho exacto.** R196 demostró que la red de R188 es
Γ^{22,6} = Γ^{20,4} ⊕ U ⊕ U, **compatible con g**, con g trivial sobre U ⊕ U. Es decir, el modelo
de 4D (R195) es el de 6D (R197) compactificado en un T² sobre el que g no actúa. La parte derecha
de 4D es la de 6D por un T² libre con g = 1. Así que **toda prueba de C para el modelo de 4D que
use solo el giro derecho es también una prueba para el de 6D**, y al revés si el trío no usa el
T² libre.

**La comprobación (exacta).** El toro hexagonal E es el punto de Gepner (1)³/J de la curva cúbica
x₁³ + x₂³ + x₃³ = 0 (R151). Sus simetrías son k = (permutación de los x_i) × (fases ω^{n_i}), con
ω = e^{2πi/3}. det k = sgn(σ)·ω^{Σn} es la fase de la forma holomorfa dz. Si det k = ζ₆^{±1}
(ζ₆ = e^{2πi/6}), k es una rotación de orden 6 con un solo punto fijo (R151). El giro de R197 es
un par (k₁, k₂) sobre E × E′ con det k₁ = ζ₆ y det k₂ = ζ₆⁻¹, así que det total = 1. Resultado
(`test_t4_rotation_pairs_carry_channel`):

* hay **729** pares así. Todos tienen orden 6 y son fieles: ni g² ni g³ caen en el grupo de la GSO
  ⟨J₁, J₂⟩;
* **243** llevan el canal C con etiquetas dadas por k en la cubierta (1)⁶: un a de peso 1/6 con
  autovalor ζ₆, un b de peso 1/3 con autovalor ζ₆², y a·b ≠ 0 en el anillo quiral (x_i² = 0). Es
  la misma prueba de R152, que allí se hizo para K3;
* ejemplo: k₁ = (x₂ ↔ x₃, ω² en x₃), k₂ = (x₂ ↔ x₃, ω en x₃). El «2» del orden 6 lo pone el
  intercambio y el «3» las fases;
* añadiendo una tercera curva con k = 1 (la parte derecha (1/6, −1/6, 0) de 4D), det sigue siendo
  1 y el canal se mantiene.

Confianza: **comprobado por código (exacto)** en el punto de Gepner. **Advertencia honesta:** no
hemos comprobado que el punto de la red de R188/R197 sea literalmente el punto de Gepner E × E′.
Lo mismo vale para el modelo de 4D: la evidencia de C para R188 (R152) también se obtuvo en un
punto de Gepner y no en la red. Por eso hablamos de **pie de igualdad**: lo que C dice de D = 4,
lo dice también de D = 6.

## 4. R207: el censo en D = 3, …, 10

`test_d_census` comprueba, para cada D, las condiciones siguientes:

| D | c_R | H3 (c_R ∈ 3ℤ, ≥ 3) | portadores con C | con det 1 y orden 6 fiel | modelo 6A sin raíces con N_R = 6 | H4 (D − 2 ≤ 2) |
|---|---|---|---|---|---|---|
| 3 | 10,5 | no | — | — | — | sí |
| **4** | 9 | sí | 95 | 48 | R188 | **sí** |
| 5 | 7,5 | no | — | — | (R197 en S¹) | no |
| **6** | 6 | sí | 6 | 2 | **R197** | no |
| 7 | 4,5 | no | — | — | — | no |
| 8 | 3 | sí | 0 | 0 | — | no |
| 9, 10 | 1,5; 0 | no | — | — | — | no |

* **D impar** cae por H3: 7,5 y 4,5 no son múltiplos de 3. No cae por C. En D = 5 el modelo de 6D en
  un círculo tiene la misma pieza c = 6 con C, pero la teoría interna entera (c = 7,5) no tiene una
  GSO de flujo espectral. Es la paridad de R131.
* **D = 8** cae por C: en c = 3 ningún producto de Gepner admite la graduación ℤ₆ del trío. R132 lo
  cierra también para toda teoría de c = 3 que conserve el flujo espectral.
* **D = 4 y D = 6 sobreviven** a H3 + C + «hay un modelo 6A sin raíces con orden derecho 6».

**Conclusión de R207:** «6A izquierdo sin raíces + C derecho + H3» ⇒ **D ∈ {4, 6}**, y las dos se
realizan. La implicación «⇒ D = 4» es **falsa**. Contraejemplo: R197, con C en el mismo sentido en
que lo tiene el modelo de 4D (R206). Confianza: **comprobado por código** para el censo; la
existencia de los modelos es **comprobado por código** en R188, R195, R196 y R197.

## 5. R208: el teorema que sí vale, y qué hipótesis quedan

**Teorema (R208).** Sea una cuerda heterótica en el cono de luz con

| | Hipótesis | Tipo | Estado |
|---|---|---|---|
| H1 | carga central transversa 24 a la izquierda y 12 a la derecha | consistencia | literatura |
| H2 | Poincaré: izquierda = (D − 2 bosones libres no compactos) ⊗ W, g trivial en el espacio-tiempo, D ≥ 3 | consistencia | literatura |
| H3 | GSO por flujo espectral de un N = 2 interno: c_R ∈ 3ℤ, c_R ≥ 3 | consistencia | literatura (BDFM) |
| L | padre izquierdo sin raíces y g con forma 6A, así que m₁ = Tr(g \| corrientes de peso 1) = 2 de forma invariante (R186) | **alcance** | comprobado por código + literatura (Dong–Nagatomo) |
| H4⁺ | **positividad:** Tr(g \| corrientes izquierdas internas de peso 1) ≥ 0 | **selección** | — |

Entonces **D = 4**, y los dos ciclos de longitud 1 son exactamente las dos direcciones
transversas (A2 se cumple como conclusión).

**Demostración.** Por H2, las D − 2 corrientes del espacio-tiempo son fijas, así que
Tr(g | internas) = m₁ − (D − 2) = 2 − (D − 2) = 4 − D. H4⁺ da D ≤ 4. H3 da D par: c_R = 12 −
(3/2)(D − 2) ∈ 3ℤ obliga a (D − 2)/2 entero. H2 da D ≥ 3. Luego D = 4, y la traza interna vale 0:
ningún bosón interno fijo, que es la igualdad de A2. ∎

**Por qué H4⁺ es H4 (R130, con m₁ invariante).** La forma generalizada del giro interno es 6A con
m₁ rebajado en D − 2: 1^{4−D}2²3²6². Es una permutación genuina si y solo si todos los exponentes
son ≥ 0, es decir 4 − D ≥ 0. En D = 6 sale 1⁻²2²3²6² (`test_h4_is_positivity_of_internal_trace`).
Como en una permutación la traza cuenta puntos fijos, H4 y H4⁺ coinciden. Con padre sin raíces, H4⁺
es un enunciado sobre la teoría y no sobre cómo se escribe (R173 y R186).

**Comparación con H1–H8 de R134.**

| R134 | Papel ahora |
|---|---|
| H1, H2, H3 | sin cambios. H3 es la que quita D impar |
| H4 (A3 sobre W) | **es el selector.** En forma invariante, H4⁺. **No se puede quitar:** R197 cumple todo lo demás y vive en D = 6 |
| H5 (P1) | absorbida en L: 6A es equilibrada, vacío −(1/24)(2 + 2/2 + 2/3 + 2/6) = −4/24 = −1/6 = −1/N |
| H6 (C) | **ya no hace falta para D = 4.** Su papel en R134 era elegir 6A entre las permutaciones; aquí 6A se supone. Como selector de D, C no distingue 4 de 6 (R206, R207) y no sobrevive a la GSO (R205) |
| H7 (F) | se cumple en R188 **y en R197** (orden izquierdo 6 = orden derecho 6, ningún sector trivial a la izquierda). Por eso F tampoco mata a D = 6 con padre sin raíces. Esto es distinto de R180–R183, donde D = 6 violaba F |
| H8 (primos 2 y 3) | absorbida en L (orden 6) |

**Independencia de H4 (lo nuevo).** R197 cumple H1, H2, H3, L (con m₁ = 2 invariante), P1, F,
H8, y C en el mismo sentido que el modelo de 4D. Solo viola H4: en D = 6, Tr(g | internas) =
2 − 4 = −2 < 0. Por tanto **ningún subconjunto de {H1, H2, H3, H5, H6, H7, H8, L} implica D = 4**.
Hace falta H4 o algo equivalente. Confianza: deducción exacta a partir de R196, R197 (comprobado
por código) y R206 (comprobado por código, con la advertencia del punto de Gepner).

**¿Está A2 deducida?** Solo su mitad de igualdad, y ya lo estaba en R131: se deduce de la
desigualdad H4⁺ más la paridad de H3. La desigualdad no se deduce. Lo que ha cambiado: (i) con
padre sin raíces, H4⁺ es invariante (antes dependía de la presentación, R173); (ii) sabemos que C
**no** puede sustituirla.

## 6. R209: A2′ no es un selector invariante

La alternativa de R167 era A2′: «D − 2 = índice de Witten torcido de la simetría de etiquetas
derecha». El índice torcido es φ_g(τ, 0), la traza con signo de g sobre los estados fundamentales
de Ramond. Lo calculamos con la fórmula del orbifold de Landau–Ginzburg de R150 y R151, sobre tres
representantes de la misma acción derecha de orden 6 (`test_a2prime_depends_on_representative`):

| representante | índice torcido | A2′ daría |
|---|---|---|
| K3 = (1)⁶/J con el testigo 6A (R150) | 2 | D = 4 |
| T⁴ = E × E′ con el par de rotaciones (el giro de R197) | 1 · 1 = 1 | D = 3 |
| T⁴ × T² con g trivial en el T² (el giro de R188) | 1 · 1 · 0 = 0 | D = 2 |

Por ejemplo, en cada curva la rotación de orden 6 tiene |1 − ζ₆|² = 1 punto fijo: el lado del
hexágono regular mide lo mismo que su radio. En el T² fijo, |1 − 1|² = 0, porque los modos cero
fermiónicos de dz y dz̄ matan la traza.

**Consecuencia.** A2′ da 2 solo en el representante K3. **El modelo de 4D que de verdad tenemos
(R188) daría 0, o 1 en la lectura A2″ sobre la pieza N = 4.** A2′ no es una propiedad del giro
derecho, sino de cómo se elige el representante. No puede reemplazar a H4⁺. Confianza:
**comprobado por código (exacto)**; la lectura física, **argumento físico**.

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* los modelos CHL ℤ_N y su espacio de módulos: Chaudhuri, Hockney y Lykken, hep-th/9505054;
  Chaudhuri y Polchinski, hep-th/9506048. Para Co₀ en general, con la dualidad de Fricke (la P1 de
  6A): Persson y Volpato, arXiv:1504.07260. La forma 6A en CHL ℤ₆: Govindarajan y Gopala Krishna,
  arXiv:0907.1410;
* que la proyección GSO deja cargas U(1) enteras: Banks, Dixon, Friedan y Martinec (1988);
* la estructura de los automorfismos de un álgebra de vértices de red: Dong y Nagatomo,
  arXiv:math/9808088;
* la fórmula del género elíptico de los orbifolds de LG: Witten, hep-th/9304026; Kawai, Yamada y
  Yang, hep-th/9306096. Las simetrías de modelos sigma de K3: Gaberdiel, Hohenegger y Volpato,
  arXiv:1106.4315;
* la condición de anomalía de 6D, H − V + 29T = 273: Green, Schwarz y West (1985).

**Nuestro** (dentro de este repositorio, sin búsqueda sistemática de la literatura):

* el lema «simetría de etiquetas = e^{iπJ₀} en el trío» y la observación de que una misma cubierta
  (1)⁶ da K3 y T⁴ (R205). El lema es elemental; puede estar implícito en la literatura de Gepner;
* el censo de pares de rotaciones con C (R206) y el censo en D (R207);
* la independencia de H4 mediante R197 y su escritura invariante H4⁺ (R208);
* la dependencia de A2′ del representante (R209).

## 8. Lo que no está hecho

* No hemos comprobado que la red de R188/R197 esté en el punto de Gepner E × E′. La afirmación
  «C vale en D = 6» es tan fuerte como la de «C vale en D = 4», no más.
* No hemos construido un modelo 6A sin raíces con la derecha K3 de Gepner, (4, 4, 4) o (1, 10, 10),
  que sí tienen C con det 1 y orden 6 fiel (R166). No hace falta para el contraejemplo.
* No conocemos un **principio físico** para H4⁺. Candidatos por examinar: positividad de un número
  de Lefschetz izquierdo interno, o la ausencia de módulos de descompactificación. Este último
  apunta en contra: R197 es la dimensión **máxima** de su familia, así que «tomar la dimensión
  máxima» elegiría D = 6, no 4.

## Siguiente paso

1. Buscar un argumento para H4⁺ o, al revés, un modelo sin raíces con Tr(g | internas) < 0 en D = 4.
   Esto exigiría otra forma izquierda con m₁ < 2, fuera de 6A.
2. Comprobar si el punto de la red de R197 admite una descripción de Gepner (mirar la red derecha
   proyectada).
3. Para un artículo: el enunciado honesto es «6A sin raíces + H3 + C ⇒ D ∈ {4, 6}, y D = 4 ⇔ H4⁺»,
   con R197 como testigo de la independencia.

## Referencias (IDs ya comprobados en notas anteriores)

* S. Chaudhuri, G. Hockney, J. Lykken, arXiv:hep-th/9505054; S. Chaudhuri, J. Polchinski,
  arXiv:hep-th/9506048.
* D. Persson, R. Volpato, *Fricke S-duality in CHL models*, arXiv:1504.07260.
* S. Govindarajan, K. Gopala Krishna, arXiv:0907.1410.
* C. Dong, K. Nagatomo, arXiv:math/9808088.
* E. Witten, arXiv:hep-th/9304026; T. Kawai, Y. Yamada, S.-K. Yang, arXiv:hep-th/9306096.
* M. Gaberdiel, S. Hohenegger, R. Volpato, arXiv:1106.4315.
* T. Banks, L. Dixon, D. Friedan, E. Martinec, Nucl. Phys. B299 (1988) 613 (no releído).
* M. Green, J. Schwarz, P. West, Nucl. Phys. B254 (1985) 327 (no releído).

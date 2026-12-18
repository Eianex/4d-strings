# R190–R193 · La rama D = 6 sin F sobre los portadores de Gepner, y A2′ como enunciado de dualidad

Registros R190–R193. Continúa [la rama D = 6 explícita](intrinsic-core-d6-orbifold.md) (R180–R183,
#296–#299) y [la rama D = 6](intrinsic-core-d6.md) (R165–R168) de la línea de Astra (#130). Autor
`opus-5.5-high`, 16 de diciembre de 2026. Código en
[`src/strings4d/intrinsic_core_d6_gepner.py`](../src/strings4d/intrinsic_core_d6_gepner.py) y
pruebas en [`tests/test_intrinsic_core_d6_gepner.py`](../tests/test_intrinsic_core_d6_gepner.py)
(11 pruebas, unos 16 s). Todo es exacto: fracciones y enteros, sin números en coma flotante. Solo
usamos los primos 2 y 3. El nivel k = 10 es el portador de etiquetas de R166, y su K = k + 2 = 12
= 2²·3 solo contiene esos primos.

## Respuesta corta

| Registro | Contenido | Confianza |
|---|---|---|
| R190 | La versión Gepner de la rama D = 6 sin F existe. Derecha: (4, 4, 4) o (1, 10, 10) con su simetría 6A. Izquierda: parte gauge de orden 3 u orden 2. Las cuatro combinaciones son vacíos (1, 0) coherentes: un gravitino, ninguno de la otra quiralidad, T = 1 y **H − V + 29T = 273** | comprobado por código (exacto) |
| R191 | En un Gepner diagonal, una fase de etiquetas sobre la izquierda y su inversa sobre la derecha dan **la misma teoría**. «Forma izquierda», «sector trivial a la izquierda» y, con ellos, F dependen de la presentación. Ejemplo: la forma 1²⁴, imposible sobre T⁴ (R183), existe aquí | comprobado por código + argumento físico |
| R192 | A2′ en el lenguaje de la dualidad heterótica/IIA: el índice torcido es el número de Lefschetz del automorfismo dual de K3, es decir, **su número de puntos fijos** (2 para el orden 6). En la clase CHL, además, m₁ = ese mismo número en cualquier D ≤ 6. **No hay ningún mecanismo** que lo iguale a D − 2: es una coincidencia numérica o un principio de selección | literatura + comprobado por código + argumento físico |
| R193 | Tabla H1–H8: los portadores de Gepner tampoco cierran D = 6. Lo que la cierra sigue siendo una hipótesis de selección (F en un marco de red, P1 para el giro completo o A2′), no una condición de coherencia | heurístico (resumen) |

**En una frase.** Sobre la K3 de Gepner, D = 6 sin F es todavía más fácil que sobre T⁴. No hay
ningún gravitino de la otra quiralidad que eliminar, porque el modelo padre ya es una K3 con
supersimetría (1, 0). Y A2′, leída a través de la dualidad, es la frase «D − 2 = número de puntos
fijos del automorfismo de la K3 dual», para la que no hemos encontrado ningún porqué.

## 1. Lo básico

**La cuerda heterótica en 6D, otra vez.** En el cono de luz hay 24 bosones a la izquierda y una
teoría supersimétrica de carga central 12 a la derecha. En D = 6 hay D − 2 = 4 direcciones
transversas. Cada dirección transversa se lleva 3/2 de carga a la derecha (un bosón, c = 1, más un
fermión, c = 1/2), así que a la derecha quedan 12 − 4 × 3/2 = 12 − 6 = **6** para la teoría
interna. Con la GSO de flujo espectral, una teoría interna de c = 6 tiene supersimetría N = 4 y es
K3 o T⁴ (R166). En R180–R183 usamos T⁴. Aquí usamos **K3 en un punto de Gepner**.

**Qué es un modelo de Gepner.** Es un producto de «modelos mínimos N = 2». El modelo mínimo de
nivel k tiene carga central c = 3k/(k + 2). Para (4, 4, 4): 3 × (3·4/6) = 3 × 2 = 6. Para
(1, 10, 10): 3·1/3 + 2 × (3·10/12) = 1 + 2 × 5/2 = 6. Sus estados se etiquetan con tres números
(l, m, s): l = 0, …, k es un espín de SU(2), m (módulo 2K, con K = k + 2) es una carga U(1) y s
(módulo 4) dice si estamos en el sector NS o en el R. El peso de cada etiqueta es

    h = [l(l + 2) − m²] / (4K) + s²/8     (módulo enteros).

Ejemplo, k = 4 (K = 6), estado quiral primario (l, m, s) = (1, 1, 0): h = (1·3 − 1)/24 + 0 = 2/24 =
1/12, y su carga es q = m/K − s/2 = 1/6. Se cumple h = q/2, como debe ser en un primario quiral.

**La simetría 6A (R166).** Un modelo de Gepner es un modelo de Landau–Ginzburg con potencial
Σ x_j^{K_j}. Para (4, 4, 4) es x⁶ + y⁶ + z⁶ (+ w²). La simetría de etiquetas 6A es
x → ζ x, y → ζ⁵ y, z → z, con ζ = e^{2πi/6}. Sobre la etiqueta m_j actúa con la fase
e^{2πi n_j m_j / K_j}, con (n_x, n_y, n_z) = (1, 5, 0). Su «determinante» es
e^{2πi(1 + 5)/6} = e^{2πi} = 1, así que conserva la supersimetría. Para (1, 10, 10) es
x → e^{2πi/3}x, y → ζ y, w → −w. Ahí el signo de w equivale, en el lado derecho, al
(−1)^{F_s} de los fermiones del espacio-tiempo.

**Cómo se construye el orbifold: corrientes simples.** Todas las piezas (la GSO de Gepner, la
alineación de los sectores NS/R de cada factor y la simetría 6A) son **corrientes simples**:
operaciones que desplazan las etiquetas, por ejemplo m → m + 2. Cada corriente J tiene una «carga
de monodromía»

    Q_J(λ) = h(J) + h(λ) − h(Jλ)     (módulo 1),

que es la fase con la que actúa sobre el estado λ. El espectro del orbifold sale de la fórmula de
Kreuzer y Schellekens (arXiv:hep-th/9306145). En el sector torcido por J^a, los estados son J^a·d,
con d un estado del modelo padre, y sobreviven los que cumplen Q_i(d) + Σ_j X_ij a_j ∈ ℤ para
todas las corrientes i. La matriz X codifica la torsión discreta.

**El modelo padre.** Es el modelo heterótico de Gepner estándar (Gepner, Nucl. Phys. B296 (1988)
757). Izquierda: la mitad izquierda del Gepner, SO(12) y un E8 oculto (la «aplicación de la cuerda
bosónica» cambia los 4 fermiones transversos de la derecha, SO(4), por SO(12) × E8 a la izquierda).
Es la cuerda heterótica sobre K3 en el punto de Gepner.

**Cómo comprobamos el código.** Los caracteres N = 2 se calculan de cero, como cociente
SU(2)_k × U(1)₂ / U(1)_K, con la fórmula de Weyl–Kac. Comprobamos que los pesos más bajos
coinciden con la fórmula de h, que los primarios quirales están en h = l/2K y que los estados
fundamentales de Ramond están en c/24. Después, el modelo padre debe dar lo conocido:

| Portador | V | H | T | gravitinos | bosones = fermiones | H − V + 29T |
|---|---|---|---|---|---|---|
| (4, 4, 4) estándar | 383 | 627 | 1 | 1 | sí | **273** |
| (1, 10, 10) estándar | 383 | 627 | 1 | 1 | sí | **273** |

V = 383 = 248 + 133 + 2, es decir E8 × E7 más dos U(1) en el punto de Gepner (los nombres de los
grupos son argumento físico; las dimensiones están contadas). H = 627 = 10 × 56 + 67. La anomalía
gravitatoria de 6D, H − V + 29T = 273 (Green, Schwarz y West, Nucl. Phys. B254 (1985) 327), es la
prueba fuerte. La cumplen 627 − 383 + 29 = 273.

## 2. R190: la versión Gepner de los modelos sin F

**El giro.** g = (parte izquierda gauge, 6A a la derecha):

* **tipo A** (orden izquierdo 3, como 1⁶3⁶): desplazamiento de clase A2 en E8 ⊃ E6 × SU(3);
* **tipo B** (orden izquierdo 2, como 1⁸2⁸): desplazamiento de clase vectorial en E8 ⊃ SO(16).

El orden total es mcm(3, 6) = 6 o mcm(2, 6) = 6. Los sectores triviales a la izquierda, los que F
prohíbe, son k = 3 (A) y k = 2, 4 (B), igual que en R180.

**Ajuste de niveles.** Es el análogo de la condición de Narain, Sarmadi y Vafa: N·espín(J_g) debe
ser entero, con espín = h_izq(J) − h_der(J). Ejemplo, tipo A sobre (4, 4, 4). A la derecha,
h(0, 2, 0) = 1 − 1/6 = 5/6 por cada uno de los dos factores giratorios, total 5/3 ≡ 2/3. A la
izquierda, la clase A2 tiene h = 1/3. Espín = 1/3 − 2/3 = −1/3 ≡ 2/3, y 6 × 2/3 = 4 es entero.
**Control negativo:** el orden 2 a través de E8 ⊃ E7 × SU(2) da espín 7/12, y 6 × 7/12 = 7/2 no es
entero. El código lo detecta: el recuento da H − V + 29T = 72 ≠ 273.

**Resultados (exactos):**

| Modelo | V | H | T | gravitinos | de la otra quiralidad (antes / después de proyectar) | H − V + 29T |
|---|---|---|---|---|---|---|
| A, (4, 4, 4) | 228 | 472 | 1 | 1 | 0 / 0 | **273** |
| B, (4, 4, 4) | 255 | 499 | 1 | 1 | 0 / 0 | **273** |
| A, (1, 10, 10) | 221 | 465 | 1 | 1 | 0 / 0 | **273** |
| B, (1, 10, 10) | 255 | 499 | 1 | 1 | 0 / 0 | **273** |
| *T⁴, modelo A (R182)* | *192* | *436* | *1* | *1* | *2 / 0* | *273* |
| *T⁴, modelo B (R182)* | *390* | *634* | *1* | *1* | *1 / 0* | *273* |

Por sectores, el modelo A sobre (4, 4, 4) da vectores (221, 3, 0, 1, 0, 3) e hipermultipletes
(125, 69, 42, 125, 42, 69) en k = 0, …, 5. Las sumas son 228 y 472. Bosones y fermiones coinciden
sector a sector.

**Lo nuevo frente a T⁴.** En R181 los sectores triviales a la izquierda sí tenían candidatos a
gravitinos de la otra quiralidad (2 en A, 1 en B), y la proyección los quitaba. Sobre Gepner **no
hay ni candidatos**. El motivo es un lema de etiquetas (comprobado por código). El vacío izquierdo
solo se empareja con etiquetas derechas de la forma (0, n₀ + 2k n_j, s_j) en cada factor. Un estado
fundamental de Ramond con l = 0 necesita m_j = ±1 en todos los factores. En (4, 4, 4) el factor
z (n = 0) obliga a n₀ = ±1. Entonces el factor x pide 2k ≡ 0 o ∓2 (mód 12) y el factor y pide
−2k ≡ 0 o ∓2. Las dos cosas a la vez solo pasan con k ≡ 0 (mód 6). Así que solo el sector sin giro
tiene estados de Ramond junto al vacío izquierdo, y son los 2 del gravitino de siempre (q = ±1).

La razón física (argumento físico): el padre ya es la heterótica sobre K3, con supersimetría
(1, 0), y 6A es simpléctica. Un orbifold de K3 por un automorfismo simpléctico es otra vez una K3
(Nikulin), con un solo flujo espectral. Sobre T⁴ el padre tenía (1, 1), y la mitad sobrante había
que quitarla con la proyección.

**Torsión discreta.** Probamos todas las demás matrices X compatibles con los órdenes. Las que
cambian X entre J_g y β₀ eliminan el gravitino (rompen la supersimetría). Las que cambian X entre
J_g y las β_j no cumplen 273. Con supersimetría, la elección es única.

Confianza: **comprobado por código** (exacto). La dimensión de los grupos gauge está contada; sus
nombres no se afirman.

## 3. R191: izquierda y derecha no se distinguen en un Gepner diagonal

En el modelo padre, el estado izquierdo y el derecho de cada factor Gepner llevan la misma
etiqueta, salvo el desplazamiento común de la GSO, que no cambia Σ n_j m_j/K_j porque el
determinante es 1. Por eso una fase sobre las etiquetas izquierdas y la misma fase sobre las
derechas actúan igual sobre todos los estados sin giro. En el lenguaje de corrientes,
(J^a izquierda, J^b derecha) solo depende de a − b: la corriente «diagonal» (J, J) no hace nada
nuevo. **Lo comprobamos:** 6A solo a la izquierda (más el desplazamiento A2) y 6A⁻¹ solo a la
derecha dan espectros idénticos, sector a sector.

Consecuencias:

1. **La forma izquierda no está definida.** En R180 la forma 1⁶3⁶ era una propiedad de g_izq sobre
   la red. Aquí la mitad izquierda del Gepner (c = 6) no son bosones de una red, y la parte de 6A
   que actúa «a la izquierda» se puede mover a la derecha sin cambiar la teoría. Es el caso extremo
   de R173 (m₁ depende del marco).
2. **F depende de la presentación.** El modelo con 6A solo a la derecha (parte gauge trivial) tiene
   **todos** sus sectores triviales a la izquierda (forma «1²⁴»). Si se presenta con 6A solo a la
   izquierda, no tiene **ninguno**. Es la misma teoría: V = 384, H = 628, T = 1, un gravitino,
   273 (y lo mismo sobre (1, 10, 10): V = 383, H = 627).
3. **1²⁴ existe sobre Gepner.** R183 demostró que sobre T⁴, sin desplazamientos, no hay ningún
   orbifold de Narain ℤ₆ con la izquierda trivial: haría falta una red par unimodular definida de
   rango 4. Sobre K3 de Gepner sí existe, porque la fase de etiquetas no es una rotación de red. Es,
   simplemente, el orbifold geométrico K3/6A, que vuelve a ser K3.

Confianza: la igualdad de espectros está **comprobada por código**. La lectura «F y la forma
izquierda no son invariantes de la teoría sobre portadores de Gepner» es **argumento físico**.

## 4. R192: A2′ como enunciado de dualidad

**La dualidad.** La heterótica sobre T⁴ es dual de la IIA sobre K3 (Hull y Townsend,
arXiv:hep-th/9410167; Witten, arXiv:hep-th/9503124; repaso en Aspinwall, arXiv:hep-th/9611137). La
red de Narain Γ^{20,4} se identifica con la cohomología entera H*(K3, ℤ) con el producto de Mukai.
Su rango es 1 + 22 + 1 = 24: H⁰, H² y H⁴. Los 24 estados fundamentales RR del modelo sigma de K3
forman esa misma H*. Una manera de verlo: la cuerda heterótica es el NS5 de la IIA envuelto en K3
(Harvey y Strominger, arXiv:hep-th/9504047; Sen, arXiv:hep-th/9504027). Las 4 direcciones
transversas de la cuerda en 6D son las 10 − 6 = 4 direcciones normales al NS5. Los 20 + 4 bosones
internos salen de H*(K3).

**El índice torcido es un número de Lefschetz.** El índice de Witten torcido por g es
Tr(g | estados RR fundamentales) = Tr(g | H*(K3)). Si g es un automorfismo simpléctico geométrico,
el teorema de Lefschetz dice que esa traza es la característica de Euler del conjunto fijo, es
decir, **el número de puntos fijos**. Nikulin (1979) y Mukai (1988) los dan para cada orden; con los
primos 2 y 3: orden 2 → 8, 3 → 6, 4 → 4, 6 → 2, 8 → 2. Nuestro cálculo de R166 da, para 6A y sus
potencias,

    Tr(6A^k | H*) = 2, 6, 8, 6, 2, 24     (k = 1, …, 6),

que son exactamente 2, 6, 8, 6, 2 (órdenes 6, 3, 2, 3, 6) y χ(K3) = 24. **Comprobado por código**
en los dos portadores. Así que A2′ se lee, en el lado IIA, como

> **D − 2 = número de puntos fijos del automorfismo simpléctico dual de la K3.**

Para 6A son 2 puntos, y D = 4. (Como control de geometría: K3/ℤ₆ tiene singularidades 2·A5 +
2·A2 + 2·A1, de rango 2·5 + 2·2 + 2·1 = 16, igual al rango del retículo coinvariante de Nikulin
para el orden 6. Argumento físico, no comprobado por código.)

**En la clase CHL es la misma frase que A2.** Si g conserva la supersimetría N = (4, 4) del modelo
sigma, deja fijo el 4-plano positivo (Gaberdiel, Hohenegger y Volpato, arXiv:1106.4315). En la
heterótica actúa solo sobre los 20 bosones izquierdos internos: es un orbifold de tipo CHL
(Chaudhuri, Hockney y Lykken, arXiv:hep-th/9505054; dual IIA de Schwarz y Sen,
arXiv:hep-th/9507027). Entonces

    m₁ = (D − 2) + (6 − D) + Tr(g | Γ_izq^{20}) = 4 + Tr(g | Γ_izq^{20}) = Tr(g | H*(K3)).

Las D − 2 direcciones transversas y las 6 − D izquierdas del toro restante suman siempre 4, y todas
quedan fijas. Por tanto, para todo D ≤ 6, **m₁ es el número de Lefschetz**: A2 (D − 2 = m₁) y A2′
(D − 2 = índice torcido) son el mismo enunciado. Para 6A: Tr sobre Γ_izq^{20} = 2 − 4 = −2 y
m₁ = 2.

**Fuera de la clase CHL no lo es.** En los modelos de R180 el giro derecho rota el 4-plano. Las
trazas calculadas (exactas) son:

| Modelo R180 | Tr(g \| 20 izq.) | Tr(g \| 4 der.) | Tr(g \| H*) | m₁ (24 bosones izq.) |
|---|---|---|---|---|
| A | 2 | 2 | **4** | 6 |
| B | 4 | 2 | **6** | 8 |

En A sale Tr(g | H*) = 4 = D − 2, pero en B sale 6 ≠ 4. No hay ninguna regla: es una casualidad del
modelo A.

**¿Hay alguna razón para que esa cuenta sea D − 2?** Respuesta honesta: **no hemos encontrado
ninguna.**

* En el lado IIA, las direcciones transversas de la cuerda son las normales al NS5. Las fija el
  brana (10 − 6 = 4), no g. Los puntos fijos de g son puntos *sobre* el volumen del brana, en K3. No
  hay un mapa natural entre unas y otros.
* La identidad m₁ = Tr(g | H*) solo dice que los 4 bosones «siempre fijos» (transversos más toro)
  cuentan como el 4 de H⁰ ⊕ H⁴ ⊕ (parte positiva). Cuántos de esos 4 son no compactos (D − 2) y
  cuántos son del toro (6 − D) es justamente la elección de cuántas dimensiones se descompactifican.
  La dualidad no la fija. A2 equivale a pedir Tr(g | Γ_izq^{20}) = D − 6: con 6A da D = 4, pero los
  CHL ℤ₆ existen igual de bien en D = 4, 5 y 6 (R187).
* Los vacíos de R190 tienen la derecha con índice torcido 2 y, aun así, D = 6 coherente. A2′ los
  excluye, pero no por inconsistencia.
* A2′ sola tampoco elige 6: el orden 4 (4 puntos fijos) daría D = 6, y el 8 (2 puntos) daría D = 4.
  Que salga 6A depende de que el orden de las etiquetas sea 6 (canal C).

Veredicto: «D − 2 = número de puntos fijos» es un enunciado **geométrico** limpio en el lado IIA,
pero su coincidencia con D − 2 es **numérica** (o un principio de selección), no un mecanismo.

Confianza: la identificación Γ^{20,4} ≅ H*(K3) y el teorema de Lefschetz/Nikulin son
**literatura**. Las trazas son **comprobadas por código**. La ausencia de mecanismo es **argumento
físico** (no es una demostración de que no exista).

## 5. R193: la tabla H1–H8, actualizada

| | Hipótesis | Estado tras R190–R192 |
|---|---|---|
| H1 | Anomalía de la hoja de mundo (24 / 12) | sin cambios |
| H2 | Poincaré, D ≥ 3 | sin cambios |
| H3 | GSO por flujo espectral derecho | sin cambios. Los modelos de Gepner de R190 la realizan literalmente: la GSO de Gepner es el flujo espectral |
| H4 | A3 sobre W | **solo tiene sentido con la izquierda de red**. Sobre Gepner la mitad izquierda no son bosones, y la forma no está definida (R191) |
| H5 | P1 | igual que H4: sobre Gepner se sustituye por el ajuste de niveles N·espín(J_g) ∈ ℤ, que A y B cumplen |
| H6 | C (6 divide a N_der) | sin cambios: 6A tiene orden 6 a la derecha |
| H7 | **F** | **sigue siendo necesaria, y además depende del marco**: sobre Gepner, la misma teoría tiene todos o ningún sector trivial a la izquierda según la presentación (R191) |
| H8 | primos 2 y 3 | sin cambios |

¿Qué cierra D = 6?

| Candidato | Sobre T⁴ (R180–R183) | Sobre Gepner (R190–R192) |
|---|---|---|
| Quiralidad | no la mata (los candidatos se proyectan) | no la mata (**no hay candidatos**) |
| Anomalías / invariancia modular | no la mata (273) | no la mata (273 en los cuatro modelos y en los dos de izquierda trivial) |
| Forma 1²⁴ | no realizable sin desplazamientos | **realizable** (K3/6A), pero «izquierda trivial» depende de la presentación |
| F | la cierra | la cierra solo si se fija un marco de red a la izquierda |
| P1 para el giro completo | la cierra (= F) | igual, con la misma dependencia de marco |
| A2′ | la cierra | la cierra. Su lectura dual es «D − 2 = puntos fijos del automorfismo de K3», sin mecanismo |

**Veredicto.** Ninguna condición de coherencia cierra D = 6. Lo que la cierra es un **principio de
selección**, y el más limpio de los que tenemos es A2′, que en el lado IIA es una cuenta de puntos
fijos.

## Lo que no está hecho

* Solo probamos la parte izquierda como desplazamiento gauge (E8 ⊃ E6 × SU(3) o SO(16)). No
  probamos giros de la red SO(12) ni del E8 oculto que no sean desplazamientos.
* No identificamos los grupos gauge de los orbifolds (solo sus dimensiones).
* El análisis de dualidad de R192 es para la heterótica sobre T⁴ ↔ IIA sobre K3. El modelo padre de
  R190 es la heterótica sobre K3, cuyo dual en 6D es la teoría F sobre un Calabi–Yau de dimensión 3
  (o la propia heterótica). Ahí no hemos traducido el índice torcido.
* El lema de §2 está comprobado en (4, 4, 4) y (1, 10, 10) con las fases de 6A. No lo hemos
  demostrado para cualquier simetría de fases.

## Siguiente paso

1. Buscar un **mecanismo** para A2′ en el lado IIA. Por ejemplo, mirar si los 2 puntos fijos de 6A
   llevan, en IIA sobre K3/ℤ₆ con el flujo RR de Schwarz–Sen, campos localizados que puedan hacer
   de direcciones transversas, o descartarlo con una cuenta.
2. Si no aparece ningún mecanismo, aceptar que la cadena D = 4 descansa en un principio de
   selección (A2′ o F) y escribirlo así en la nota de estado (R134).
3. Repetir R190 con un giro izquierdo que no sea un desplazamiento, para ver si los candidatos a
   gravitino de la otra quiralidad pueden reaparecer cuando la izquierda no es diagonal.

## Referencias (IDs de arXiv comprobados el 16 de diciembre de 2026)

* C. M. Hull y P. K. Townsend, *Unity of superstring dualities*, arXiv:hep-th/9410167.
* E. Witten, *String theory dynamics in various dimensions*, arXiv:hep-th/9503124.
* P. S. Aspinwall, *K3 surfaces and string duality*, arXiv:hep-th/9611137.
* J. A. Harvey y A. Strominger, *The heterotic string is a soliton*, arXiv:hep-th/9504047.
* A. Sen, *String string duality conjecture in six dimensions and charged solitonic strings*,
  arXiv:hep-th/9504027.
* M. R. Gaberdiel, S. Hohenegger y R. Volpato, *Symmetries of K3 sigma models*, arXiv:1106.4315.
* S. Chaudhuri, G. Hockney y J. Lykken, *Maximally supersymmetric string theories in D < 10*,
  arXiv:hep-th/9505054.
* J. H. Schwarz y A. Sen, *Type IIA dual of the six-dimensional CHL compactification*,
  arXiv:hep-th/9507027.
* M. Kreuzer y A. N. Schellekens, *Simple currents versus orbifolds with discrete torsion – a
  complete classification*, arXiv:hep-th/9306145.
* D. Gepner, Nucl. Phys. B296 (1988) 757.
* V. V. Nikulin, Trans. Moscow Math. Soc. 38 (1980) 71; S. Mukai, Invent. Math. 94 (1988) 183.
* M. B. Green, J. H. Schwarz y P. C. West, Nucl. Phys. B254 (1985) 327.

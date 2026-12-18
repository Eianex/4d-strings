# R1120–R1127 · Frente A-3: un motor exacto para giros que no son traslaciones, y el espectro completo de (6A | Z6-II)

Registros R1120–R1127 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a3.py`](../src/strings4d/front_a3.py) con los datos de red
[`front_a3_leech.json`](../src/strings4d/front_a3_leech.json); pruebas:
[`tests/test_front_a3.py`](../tests/test_front_a3.py) (las rápidas tardan unos 20 s; el espectro
completo de Leech, su cierre modular y el banco Z6-II necesitan `STRINGS4D_SLOW=1`, unos 2 min en
total); Lean: [`lean/FourDStrings/FrontA3.lean`](../lean/FourDStrings/FrontA3.lean), sin `sorry`.
Continúa [front-a-2.md](front-a-2.md) (R1110–R1117) y usa el modelo de
[leech-spacetime-plane.md](leech-spacetime-plane.md) y [z6ii-chirality.md](z6ii-chirality.md).

## La idea en un párrafo

El frente A-2 terminó señalando el orbifold **(6A | Z6-II)**: 6A a la izquierda (el lado sin
supersimetría) y el giro Z6-II, de ángulos ⅙, ⅓ y ½, a la derecha. Hacía falta un calculador para
giros que **rotan** coordenadas, no solo las trasladan. La idea que lo hace sencillo es antigua
(Vafa 1986; Narain–Sarmadi–Vafa 1987): un orbifold de orden 6 queda fijado por sus **trazas sin
torcer**, y todo lo demás sale de aplicar las dos simetrías modulares del toro, τ → τ + 1 y
τ → −1/τ. Si cada pieza se escribe como una función theta con «característica», esas dos
transformaciones son reglas exactas de dos líneas. Así el número de puntos fijos y todas las fases
**salen solos**: no hay que suponerlos. Con el motor validado en dos casos de libro (los orbifolds
simétricos Z3 y Z6-II, con 36 y 24 familias), calculamos el modelo (6A | Z6-II) de Leech **entero y
con invariancia modular completa**, algo que seguía abierto. Sale consistente: N = 1, sin taquiones,
sin anomalías. Su materia quiral neta es **3 × 27 + 9**. Pero el grupo gauge es solo U(1)⁶: **no
hay color ni isospín**. En la comparación de familias, el orbifold geométrico da otra vez el **24 de
K3** y el modelo asimétrico, sin geometría interna, lo cambia por un **3**: el número de puntos
fijos del giro ⅙.

**Corrección del encargo.** El encargo decía que el sector g³ de este modelo «solo se había fijado
por cancelación de anomalías». No es exacto: [z6ii-chirality.md](z6ii-chirality.md) §5 (S3) ya lo
calculó directamente, y [z6ii-multiplets.md](z6ii-multiplets.md) dio espectros completos de las
versiones de Niemeier. Lo que seguía abierto en las tres notas era la **invariancia modular
completa**, con las funciones Z(gᵃ, gᵇ) «no coprimas» como Z(g², g²) o Z(g³, g³), y un banco de
pruebas publicado para el método. Eso es lo que añade este frente.

| Registro | Contenido | Confianza |
|---|---|---|
| R1120 | Motor SL(2, ℤ) exacto para orbifolds cíclicos de red con rotación y traslación, simétricos o asimétricos | comprobado con código |
| R1121 | Banco Z3 (E8 × E8, encaje estándar): N = 1, E6 × SU(3) × E8, 36 familias = χ/2 | comprobado con código |
| R1122 | Banco Z6-II: N = 1, E6 × U(1)² × E8, 24 familias = 2 + 12 + 6 + 4 por sectores | comprobado con código; aritmética en Lean |
| R1123 | (6A \| Z6-II) de Leech: las 36 funciones Z(gᵃ, gᵇ) cierran bajo T y S: invariancia modular completa | comprobado con código |
| R1124 | Su espectro sin masa completo: N = 1, sin taquiones, U(1)⁶, 178 multipletes quirales, índice neto 3 × 27 + 9, sin anomalías | comprobado con código |
| R1125 | Ni color en los sectores ⅓ ni isospín en el ½: no hay grupo no abeliano | comprobado con código |
| R1126 | Familias: el orbifold geométrico da 24 (el de K3); el asimétrico da 3 = D₁ | comparación sobre resultados comprobados (argumento físico) |
| R1127 | Veredicto y siguiente paso | argumento físico |

## 1. Lo básico

**La función de partición a un lazo.** Una cuerda cerrada que recorre un toro (un lazo en el
tiempo y otro en el espacio) suma sobre todos sus estados con un peso q^{L₀} q̄^{L̄₀}, con
q = e^{2πiτ}. Aquí τ es la forma del toro, L₀ la energía de los modos que van hacia la izquierda y
L̄₀ la de los que van hacia la derecha. Dos τ que describen el mismo toro deben dar el mismo
resultado. Basta exigirlo para los dos cambios básicos: **T**, τ → τ + 1, y **S**, τ → −1/τ. Eso es
la **invariancia modular**.

**El orbifold.** Un orbifold de orden 6 identifica la cuerda con su imagen bajo una simetría g con
g⁶ = 1. Aparecen 6 × 6 piezas: Z(a, b) cuenta los estados del **sector torcido** gᵃ (la cuerda se
cierra solo salvo una aplicación de gᵃ) con gᵇ insertado en la traza. Los estados físicos del sector
a son los invariantes, y su número es (1/6)·Σ_b Z(a, b). T y S mezclan las piezas:
Z(a, b) → Z(a, a + b) y Z(a, b) → Z(b, −a). Así, empezando por las trazas sin torcer Z(0, d), que se
calculan directamente, se llega a todas. Por ejemplo, Z(2, 1) = Z(0, 1) tras S, T⁻² y S. Hay dos
comprobaciones: (i) **cierre**: si Z(a, b) se construye por un camino, T y S deben llevarla
exactamente a la Z(a, a + b) y a la Z(b, −a) construidas por otros caminos; (ii) **enteros**: el
número de estados de cada tipo debe ser un entero no negativo.

**Las piezas y sus reglas.** La función theta con característica es
θ[α, β](τ) = Σₙ q^{(n+α)²/2} e^{2πi(n+α)β}. Un ejemplo: θ[0, 0] = 1 + 2q^{1/2} + 2q² + …
Sus reglas exactas son:

* T: θ[α, β](τ+1) = e^{−iπα(α+1)} θ[α, α+β+½](τ);
* S: θ[α, β](−1/τ) = (−iτ)^{1/2} e^{2πiαβ} θ[β, −α](τ).

Cada objeto del problema es una de estas:

* un bosón complejo girado un ángulo φ contribuye −2 sen(πφ)·η/θ[½, ½+φ], donde
  η = q^{1/24} Π(1 − qⁿ) es la función eta de Dedekind;
* un fermión con giro v contribuye θ[α, β+v]/η (con la proyección GSO, la suma sobre α, β ∈ {0, ½});
* los momentos de la red invariante Λ contribuyen su función theta,
  Θ[μ, ν] = Σ_{p∈Λ+μ} q^{p_L²/2} q̄^{p_R²/2} e^{2πi p·ν}, con las reglas
  T: e^{−iπμ²} Θ[μ, ν+μ] y S: |Λ*/Λ|^{−1/2} e^{2πiμ·ν} Σ_γ Θ[ν+γ, −μ]. Aquí Λ* es la red dual,
  la suma recorre las clases γ del grupo Λ*/Λ y |Λ*/Λ| = |det Λ|.

La traslación h entra como ν = d·h en Z(0, d). El factor 1/√|det Λ| de S, multiplicado por los
factores 2 sen(πφ) de los bosones, da el **número de puntos fijos** D de Narain–Sarmadi–Vafa sin
haberlo puesto a mano. Las características conservan las etiquetas de cada estado (su carga bajo
U(1)⁶ y su helicidad), así que el cálculo da el espectro **estado por estado**, no solo la función
total. *(Las reglas, comprobadas numéricamente a 10⁻¹², también la de la red indefinida:
`test_r1120_theta_rules` y el borrador de comprobación; son las de Polchinski, String Theory vol. 1,
§7.2, ampliadas a redes por la fórmula de Poisson.)*

## 2. R1120–R1122: el motor y sus dos bancos de prueba

[`front_a3.py`](../src/strings4d/front_a3.py) toma una red par autodual Γ de signatura (22, 6), la
rotación g (una matriz entera), la traslación h y los ángulos, y calcula todas las Z(a, b), el cierre
modular, el espectro sin masa de cada sector, N, los bosones gauge, los taquiones y la quiralidad.

**Validación con modelos de libro** *(comprobado con código)*. La cuerda heterótica E8 × E8 en el
orbifold simétrico T⁶/Z3 con el «encaje estándar» (la traslación h igual al giro v) es el ejemplo
clásico de Dixon–Harvey–Vafa–Witten. El motor da:

* **N = 1**, grupo E6 × SU(3) × E8 y 27 puntos fijos, cada uno con 27 + 3 × 3̄ multipletes;
* **36 familias netas** de 27 de E6 (9 del sector sin torcer y 27 de los torcidos), que es χ/2 = 72/2;
* cierre exacto: defecto 3·10⁻¹⁴.

Para Z6-II (red A2 ⊕ D4 del toro, la misma que usa el lado derecho del modelo de Leech):

* **N = 1** y **E6 × U(1)² × E8**: con ángulos ⅙, ⅓, ½ todos distintos, el SU(3) del encaje se
  rompe a U(1)²;
* sin taquiones;
* **24 familias netas = χ/2 = 48/2**.

Por sectores, las 24 familias se reparten así:

| sector | sin torcer | ⅙ (g, g⁵) | ⅓ (g², g⁴) | ½ (g³) | total |
|---|---|---|---|---|---|
| familias netas | 2 | 12 | 6 | 4 | **24** |

El 12 son los 12 puntos fijos de g: |1 − ζ₆|²·|1 − ζ₃|²·|1 − (−1)|² = 1 · 3 · 4 = 12 (ζₙ = e^{2πi/n}). El
2 sin torcer coincide con h¹¹ − h²¹ = 3 − 1 de las formas sin torcer (una por plano, menos la del
plano de ángulo ½). La suma total cumple la fórmula de Euler del orbifold: los 24 pares (a, b) que
generan ℤ₆ fijan 12 puntos cada uno y el resto fija toros, de característica 0, así que
χ = 24 · 12 / 6 = 48 *(aritmética en Lean: `z6ii_generating_pairs`, `z6ii_euler`)*.

**Cómo contamos las familias.** E6 no tiene invariante cúbico, así que la anomalía cúbica no las
cuenta (fue nuestro primer intento, y daba 0). Usamos que el 27 y el 27̄ no comparten ningún peso:
familias netas = (fermiones con peso del 27 − fermiones con peso del 27̄)/27.

Las 6 corrientes extra del toro son las sumas sobre órbitas de raíces del toro en el punto
enriquecido, con el levantamiento trivial. No tocan las familias.

## 3. R1123–R1124: el modelo (6A | Z6-II) completo

**El modelo.** Es el de [leech-spacetime-plane.md](leech-spacetime-plane.md):

* a la izquierda, la red de Leech con el plano de espacio-tiempo inclinado (clase de det 1728);
* a la derecha, (A2 ⊕ D4)(−1) con el giro Z6-II;
* en [z6ii-chirality.md](z6ii-chirality.md), una traslación de orden 3 (la clase «102211»).

Las redes invariantes tienen |det| = 1728, 729 y 1024 para g, g² y g³. El motor reproduce las
degeneraciones D = 3, 3, 2: D₁² = 2⁶3⁵/1728 = 9, D₂² = 3⁸/729 = 9, D₃² = 2¹²/1024 = 4
*(Lean: `nsv_degeneracies`)*.

**R1123: invariancia modular completa** *(comprobado con código, `test_r1124_*`, lento)*. Las 36
funciones Z(gᵃ, gᵇ), incluidas las no coprimas, cierran bajo T y S con un defecto máximo de 2·10⁻¹³.
En los seis sectores todos los conteos son enteros no negativos. Hemos supuesto fases triviales del
levantamiento sobre las redes invariantes de g² y g³, y el cierre y los enteros las confirman a
posteriori.

**Control negativo.** Una traslación fija por g pero sin ajuste de niveles (h²/2 = 1/18) **pasa** la
prueba de los enteros y **falla** el cierre (defecto 21). Por eso los enteros, la comprobación de las
notas anteriores, eran necesarios pero no suficientes. El cierre sí es una prueba de invariancia
modular a un lazo.

**R1124: el espectro** *(comprobado con código)*.

| | sin torcer | ⅙ (g⁵ ≡ g por CPT) | ⅓ (g², g⁴) | ½ (g³) | total |
|---|---|---|---|---|---|
| fermiones de helicidad +½ | 16 neutros (6 gauginos + 10 módulos) | 81 = 3 × 27 | 18 + 18 | 51 (45 cargados, 6 neutros) | 184 |
| parte quiral neta | 0 | 81 | 0 (se emparejan g² con g⁴) | 9 | **90** |
| bosones gauge | 6 (U(1)⁶) | 0 | 0 | 0 | 6 |

* **N = 1** (6 gauginos de Cartan, contados por su estado R invariante) y **ningún taquión** (barrido
  de todos los niveles por debajo del sin masa, en los seis sectores).
* **Índice neto 90 = 3 × 27 + 9.** Las 27 cargas del sector ⅙ forman el patrón (3, 3, 3): sus
  productos valen ⅙, 0 y −⅙ en 81, 162 y 108 pares, la distancia de Hamming en (ℤ/3)³ (son los pares
  de 27 · 6/2, 27 · 12/2 y 27 · 8/2, que suman C(27, 2); Lean: `leech_net_index`). Las 9 cargas
  netas del sector ½ tienen norma 1 y se emparejan con las 27 con ⅙ (18 veces) y −⅓ (9 veces): son
  los v = −3u de z6ii-chirality R5.
* **Todas las anomalías U(1)⁶ (cúbicas y gravitacionales mixtas) se cancelan exactamente**, ahora sin
  usar la anomalía como dato. Reproduce z6ii-chirality R2–R5 y S3 con un método independiente.
* **Sin traslación**, el mismo modelo tiene N = 1, U(1)⁶, ningún taquión y quiralidad neta 0. El
  sector ⅙ da 3 × (18 momentos + 2 osciladores) = 60 estados.

**Las tres cuentas, separadas como pedía el encargo.**

1. **Índice neto:** 90 multipletes quirales (3 × 27 + 9). Es topológico: no cambia con las masas.
2. **Multiplicidades antes de masas:** 178 multipletes quirales sin masa, más los 6 multipletes
   vectoriales: 90 quirales netos, 36 pares vectoriales con carga (18 entre los sectores ⅓ y 18
   dentro del ½) y 16 multipletes neutros (10 módulos sin torcer y 6 del sector ½).
3. **Modos ligeros tras las masas:** todas las anomalías se cancelan, así que no hay término de
   Fayet–Iliopoulos y nada obliga a dar valores esperados. En el origen del espacio de módulos los
   178 siguen sin masa. Los pares vectoriales solo ganan masa si se elige una dirección plana, y eso
   requiere el superpotencial, que no hemos calculado. Los 90 netos no pueden ganar masa mientras
   U(1)⁶ no se rompa. *(Las cuentas 1 y 2, comprobadas con código; la 3, argumento físico estándar.)*

## 4. R1125: ¿color en los sectores ⅓, isospín en el ½?

**No, en este vacío** *(comprobado con código)*. No hay ningún grupo no abeliano:

* la red de Leech no tiene raíces, así que el sector sin torcer solo da U(1)⁶;
* ningún sector torcido da bosones vectoriales, porque el giro derecho nunca es trivial en gᵏ;
* los sectores ⅓ son vectoriales (g² y g⁴ se emparejan);
* el sector ½ aporta las 9 cargas que cancelan la anomalía.

Lo único «tipo SU(3)³» es el patrón de pesos (3, 3, 3) de las cargas del sector ⅙, que solo es una
sombra en el toro de Cartan. Que los sectores ⅓ lleven color y el ½ isospín queda como pregunta para
las versiones con raíces (Niemeier), no para la de Leech.

## 5. R1126: ¿24 familias otra vez, o aparece un 3?

*(Comparación sobre resultados comprobados; la lectura es un argumento físico.)*

* **En la versión geométrica sale el 24.** El orbifold simétrico T⁶/Z6-II con encaje estándar da
  24 = χ/2 = 48/2 familias. Es la misma χ = 48 de la variedad (K3 × T²)/ℤ₆ de front-b-4/5, con los
  mismos números de Hodge (35, 11). Que sean la misma familia de variedades (una resolución de
  T⁶/Z6-II) es una idea por comprobar. Por sectores, 24 = 2 + 12 + 6 + 4; front-b-5 lo reparte por
  la geometría como 6 + 3 · 6.
* **En la versión sin geometría interna sale un 3.** En (6A | Z6-II) de Leech no hay toro interno:
  la izquierda es la red de Leech entera. La multiplicidad del patrón quiral es **3 = D₁**, el número
  de puntos fijos del giro ⅙ que dan las fórmulas de Narain–Sarmadi–Vafa, más 9 estados del sector ½.
  El 3 no se elige: sale de |det Λ_g| = 1728 = 2⁶3⁵/9.
* **Pero no son familias del Modelo Estándar.** Sin E6 ni SU(3) × SU(2) × U(1), «familia» solo
  significa «copia del mismo patrón de cargas». El 3 es un número de copias, no aún un número de
  generaciones de quarks y leptones.

## 6. R1127: qué significa

* **Prometedor.** La consistencia de (6A | Z6-II) ya no es una suposición: invariancia modular
  completa, N = 1, ningún taquión, sin anomalías, todo calculado y no inferido. El motor es general:
  sirve para cualquier orbifold cíclico de red, simétrico o asimétrico, y está validado con dos
  resultados publicados. El 3 aparece donde la geometría desaparece, y lo fija la aritmética de la red
  (D₁ = 3), no una elección.
* **No prometedor (aquí).** Con Leech no hay grupo gauge no abeliano, así que no puede haber color.
  Sin color, el 3 no es aún físicamente una generación.
* **Callejón evitado.** No hacía falta ningún barrido: un solo modelo, calculado entero.

## 7. Siguiente paso concreto

Las versiones de Niemeier del mismo marco (6A | Z6-II) ya están en el repositorio y tienen raíces:
N(A₁²⁴) con SU(2)⁶ ([niemeier-a1-z6ii.md](niemeier-a1-z6ii.md)) y N(E₆⁴) con SU(3)³
([niemeier-e6-z6ii.md](niemeier-e6-z6ii.md)). El siguiente paso es pasarles este motor, que solo
necesita la matriz de Gram, la acción y la traslación:

1. invariancia modular completa por cierre;
2. espectro estado por estado;
3. la pregunta de esta nota con un grupo que sí puede tener color: ¿los sectores ⅓ llevan los
   tripletes de SU(3) y el ½ los dobletes de SU(2)? ¿Sobrevive el 3 = D₁ como número de familias?

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (referencia comprobada en registros bibliográficos el 17 de
  diciembre de 2026; texto completo no leído).
* K. Aoki, E. D'Hoker, D. H. Phong, *On the construction of asymmetric orbifold models*,
  arXiv:hep-th/0402134: fuente accesible sobre la construcción explícita de las funciones de partición
  a un lazo de orbifolds asimétricos y sus condiciones (existencia y resumen comprobados; no lo hemos
  seguido línea a línea: nuestras reglas son las de las funciones theta, comprobadas numéricamente).
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592 (ya
  citado en el repositorio; no releído).
* L. Dixon, J. Harvey, C. Vafa, E. Witten, *Strings on orbifolds*, Nucl. Phys. B 261 (1985) 678, y
  *Strings on orbifolds (II)*, Nucl. Phys. B 274 (1986) 285 (el banco Z3 y familias = χ/2 con encaje
  estándar; la cita de la parte II es de memoria: la búsqueda confirmó el título y los autores, no el
  volumen).
* J. Erler, A. Klemm, *Comment on the generation number in orbifold compactifications*,
  arXiv:hep-th/9207111 (las cuentas de generaciones dependen de la red del toro en algunos casos; no
  releído).
* J. Polchinski, *String Theory*, vol. 1, Cambridge 1998, §7.2 (funciones theta con característica).

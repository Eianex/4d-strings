# Frente B-7 · Por qué la geometría da 24 familias y el modelo sin geometría da 3

Registros R1260–R1266 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_b7.py`](../src/strings4d/front_b7.py); pruebas:
[`tests/test_front_b7.py`](../tests/test_front_b7.py) (las rápidas tardan unos 13 s; el recorrido
de las ocho clases de planos necesita `STRINGS4D_SLOW=1`, unos 95 s); Lean:
[`lean/FourDStrings/FrontB7.lean`](../lean/FourDStrings/FrontB7.lean), sin `sorry`. Continúa
[front-b-6.md](front-b-6.md) (R1250–R1256) y [front-a-3.md](front-a-3.md) (R1120–R1127), y usa los
modelos de [leech-spacetime-plane.md](leech-spacetime-plane.md),
[z6ii-chirality.md](z6ii-chirality.md), [niemeier-a1-z6ii.md](niemeier-a1-z6ii.md) y
[niemeier-a2-z6ii.md](niemeier-a2-z6ii.md).

## La idea en cinco frases

1. **El giro Z6-II del lado derecho tiene tres planos**: uno girado ⅙, otro ⅓ y otro ½. En la
   imagen geométrica, el plano ⅓ es el toro E, el mismo que el ajuste de niveles exige para D = 4.
   Los planos ⅙ y ½ son las direcciones de la K3.
2. **En el modelo sin geometría (Leech), los 3 estados fundamentales del sector ⅙ son exactamente
   los 3 puntos fijos del plano ⅓.** Las etiquetas de los planos de la K3 desaparecen al pegar la
   red izquierda con la derecha. *(Comprobado con código, de forma exacta.)*
3. **La regla general es corta.** Las redes izquierdas con la forma de 6A (Leech y dos redes de
   Niemeier) no tienen puntos fijos propios. El número de copias del sector ⅙ es D₁ = 12 / i,
   donde 12 = 3 · 4 son los puntos fijos del lado derecho e i es el «índice de pegado» del plano de
   espacio-tiempo. Las ocho clases de planos dan D₁ = 1, 2, 3, 4 o 6. *(Comprobado con código; la
   aritmética, en Lean.)*
4. **Resultado principal: la quiralidad necesita el plano ⅓.** En las ocho clases, el sector ⅙
   puede ser quiral si y solo si sobreviven los 3 puntos fijos del plano ⅓ (es decir, si 3 divide a
   D₁). Si solo quedan etiquetas de la K3 (D₁ = 1, 2 o 4), todo sale emparejado. *(Comprobado con
   código en las ocho clases; que los desplazamientos de orden 2 siempre dan pares está demostrado
   en Lean.)*
5. **Así, el 3 no está forzado, pero es el mínimo.** Una clase de N(A₁²⁴) da 6 = 3 × 2 copias
   quirales. Pero el número de copias quirales es siempre 3 × 2ᵇ, y el 3 es siempre el mismo plano
   que da D = 4. Leech, y una clase de N(A₁²⁴) que repite su patrón, toman el valor mínimo, 3.

| Registro | Contenido | Confianza |
|---|---|---|
| R1260 | Leech quiral: el grupo de estados fundamentales del sector ⅙ es (ℤ/3)², y su imagen derecha son los 3 puntos fijos del plano ⅓; la parte de la K3 se pega fuera | comprobado con código |
| R1261 | Sector a sector: 24 = (2 + 4) + (12 + 6) reproduce s = δ = 6 de front-b-5/6; el sector ⅙ es 12 = 3 · 4 en la geometría y 3 · 1 en Leech | código para los grupos; la identificación, argumento físico |
| R1262 | Fórmula D₁ = D_L · 12 / i, con D_L = 1 en Leech, N(A₁²⁴) y N(A₂¹²); tabla de las ocho clases | comprobado con código + Lean (aritmética) |
| R1263 | **Quiral ⇔ sobrevive el ℤ₃ del plano ⅓ ⇔ 3 \| D₁** (ocho de ocho clases); orden 2 ⇒ emparejado | código + Lean (el lema de orden 2) |
| R1264 | ¿Es forzado el 3? No del todo: copias quirales = 3 × 2ᵇ, y el 3 es el mínimo | comprobado con código + Lean (aritmética) |
| R1265 | El mecanismo 24 → 3, en forma de enunciado con hipótesis | argumento físico |
| R1266 | La tesis en una página, con el estado de cada pieza | resumen |

## 1. Lo básico

**Estados fundamentales torcidos y su grupo.** En un orbifold de orden 6, el sector torcido por
θᵏ (la cuerda solo se cierra salvo un giro θᵏ) tiene un estado fundamental repetido D_k veces.
En un orbifold geométrico, D_k es el número de puntos fijos del giro: la cuerda puede quedarse
enganchada en cualquiera de ellos. En un orbifold asimétrico, Narain, Sarmadi y Vafa dieron la
fórmula general D_k² = det′(1 − θᵏ) / |det Γ^{θᵏ}|. Aquí det′(1 − θᵏ) es el producto de (1 − λ)
sobre los autovalores λ ≠ 1 del giro, y Γ^{θᵏ} es la red de los vectores que el giro deja quietos.
Hay una manera más fina de ver lo mismo. Los D_k estados forman el módulo irreducible de un grupo
de Heisenberg finito construido sobre el grupo abeliano

    A_k = Γ_θ / (1 − θᵏ)Γ,   de orden D_k²,

donde Γ_θ son los vectores de la red perpendiculares a los fijos (front-b-6, R1250). Como en
mecánica cuántica con «posición» y «momento» en un retículo finito, A_k es «posiciones × momentos»,
y los D_k estados se pueden etiquetar por las posiciones. *(Estándar.)*

**Puntos fijos de un giro en un toro.** Si θ gira un toro ℝⁿ/Λ, sus puntos fijos son las x con
(1 − θ)x ∈ Λ, y su número es el índice [Λ_θ : (1 − θ)Λ]. Ejemplos con ζₙ = e^{2πi/n}:

* el plano girado ⅙ tiene |1 − ζ₆|² = 1 punto fijo;
* el plano girado ⅓ (toro hexagonal) tiene |1 − ζ₃|² = 3;
* el plano girado ½ tiene |1 − (−1)|² = 4.

Por eso Z6-II, con un plano de cada clase, tiene 1 · 3 · 4 = 12 puntos fijos.

**El lado derecho del modelo.** En todos los modelos (6A | Z6-II) del repositorio, los seis
movimientos derechos internos viven en la red (A₂ ⊕ D₄)(−1):

* el giro de Coxeter de A₂ es el plano ⅓, con 3 puntos fijos: el grupo A₂*/A₂ = ℤ/3;
* el elemento de D₄ gira un plano ⅙ y otro ½, con 1 · 4 = 4 puntos fijos: el grupo D₄*/D₄ = (ℤ/2)².

Así, el «grupo de puntos fijos» del lado derecho es ℤ/3 ⊕ (ℤ/2)², de orden 12. Además, este giro
cumple (1 − θ)M* = M, porque det(1 − θ) = 12 = |det M| (para un giro de tipo Coxeter, det(1 − θ) es
el determinante de la matriz de Cartan: 3 para A₂ y 4 para D₄). *(Comprobado con código,
`test_r1261_geometric_fixed_points_by_plane`.)*

**El diccionario con la geometría (front-b-5/6).** En la variedad (K3 × T²)/ℤ₆, el toro E es el
plano girado ⅓, y g³ deja E quieto: es la involución de Nikulin de la K3, que gira los planos ⅙ y ½.
Por tanto, en el lenguaje de Z6-II:

* **plano ⅓ = E = A₂**, con sus 3 puntos fijos, que son los que albergaban los tripletes;
* **planos ⅙ y ½ = la K3 = D₄**.

## 2. R1260: en Leech, los 3 son los puntos fijos del plano ⅓

Calculamos A_k directamente en la red de Narain del modelo de Leech, de signatura (22, 6), con la
forma normal de Smith. También calculamos su imagen al proyectar sobre el lado derecho. Esa imagen
está bien definida: (1 − θ)Γ cae dentro de M, porque θ actúa trivialmente sobre M*/M.

| clase de plano | sector | A_k | imagen en A₂ (plano ⅓) | imagen en D₄ (K3) |
|---|---|---|---|---|
| det 1728 (quiral) | ⅙ | (ℤ/3)² | ℤ/3 (3 puntos) | 0 |
| det 1728 | ⅓ | (ℤ/3)² | ℤ/3 | 0 |
| det 1728 | ½ | (ℤ/2)² | — (g³ no gira A₂) | — |
| det 15552 (no quiral) | ⅙ y ⅓ | 0 | 0 | 0 |

**Lectura.** En la clase quiral, las tres copias del patrón 27 del sector ⅙ (front-a-3, R1124) están
etiquetadas por los **3 puntos fijos del plano ⅓** del toro derecho. Las 4 etiquetas de la K3
(el ℤ/2² de D₄) no aparecen: la red de Leech las absorbe al pegarse con M a través del plano de
espacio-tiempo. *(Comprobado con código, `test_r1260_*`.)* El grupo (ℤ/3)² es «3 posiciones ×
3 momentos» del Heisenberg: D₁ = 3.

## 3. R1261: la comparación sector a sector

Ponemos en paralelo tres modelos: el orbifold simétrico (geométrico) Z6-II de front-a-3 (R1122), el
gemelo asimétrico de K3 × T² de front-b-5 (R1242) y el modelo de Leech (R1124).

| sector | ¿gira el plano ⅓? | geométrico: puntos o toros fijos (por lado) | geométrico: familias | gemelo: D | Leech: D | Leech: quiralidad neta |
|---|---|---|---|---|---|---|
| sin torcer | — | — | 2 | — | — | 0 |
| ⅙ (g, g⁵) | sí | 12 = **3** (E) × 4 (K3) | 12 | 9 | 3 = **3** × 1 | 3 × 27 |
| ⅓ (g², g⁴) | sí | 3 = **3** (E) × 1 | 6 | 9 | 3 = **3** × 1 | 0 (pares) |
| ½ (g³) | no | 16 = 1 × 16 (K3) | 4 | 1 | 2 | 9 |
| total | | | **24** | N = 2, sin quiralidad | | **3 × 27 + 9** |

*(Puntos fijos por lado: código, `test_r1261_*`; familias geométricas y espectro de Leech: front-a-3,
código; D del gemelo: front-b-5.)*

**La separación «volumen / puntos de E» sale de los sectores.** Los sectores en los que el plano ⅓
no gira (sin torcer y ½) son el «volumen» respecto de E. Los sectores en los que sí gira (⅙ y ⅓)
viven en sus 3 puntos fijos. En la geometría:

    24 = (2 + 4) + (12 + 6) = 6 + 3 × 6.

Es exactamente la separación de front-b-5 (R1243), 24 = 6 + 3 · 6, y la regla de los cuartetos de
front-b-6 (R1254), s = δ = 6, obtenida ahora por otro camino: con los sectores del orbifold, no con
la resolución. *(La cuenta es aritmética; la identificación supone que T⁶/Z6-II y (K3 × T²)/ℤ₆ son
de la misma familia, que en R1126 quedó como idea por comprobar. Lean: `geometric_sectors`.)*

**En Leech:**

* el volumen no aporta copias del patrón: el sector sin torcer es vectorial, y el 9 del sector ½ no
  es un triplete, sino 3 cargas por plano que cancelan la anomalía (z6ii-chirality R5);
* los puntos de E aportan una copia cada uno, solo en el sector ⅙: el factor de la K3 pasa de 4 a 1.

## 4. R1262: la fórmula de D₁ y las ocho clases de planos

**El enunciado.** Sea N una red par unimodular de rango 24 con una simetría g de forma 1²2²3²6²
(la de 6A), F el plano de espacio-tiempo dentro de los vectores fijos, K = N ∩ F ≅ A₂(2) y
Γ = pegado(N ∩ F^⊥, (A₂ ⊕ D₄)(−1)). Entonces

    D₁ = D_L · [K* : π_K(N^g)] = D_L · 12 / i.

Aquí:

* D_L² = det′(1 − g) / |det N^g| son los «puntos fijos de la red izquierda por sí sola»;
* i = [N^g : K ⊕ K′] es el índice de pegado del plano de espacio-tiempo K con su complemento K′
  dentro de la red fija;
* 12 = |det K| = |det M|.

**De dónde sale.** De la fórmula de Narain–Sarmadi–Vafa, D₁² = det′(1 − g) · det(1 − θ_R) / |det K′|,
y de la identidad de redes |det K| · |det K′| = |det N^g| · i². Si ponemos det(1 − θ_R) = 12 = |det K|,
queda D₁² = (det′(1 − g) / |det N^g|) · (12 / i)². *(Es una cuenta de dos líneas, con dos datos de
entrada estándar.)*

**El dato clave: D_L = 1.** En Leech, en N(A₁²⁴) y en N(A₂¹²), la red fija N^g tiene
|det| = 1296 = 1 · 2² · 3² · 6² = det′(1 − g). Es decir, **la red izquierda no tiene puntos fijos
propios**: (1 − g)N es todo el complemento de los fijos. Por eso las únicas etiquetas posibles son las
del lado derecho que el pegado deja vivas: D₁ divide a 12.

| red | clase (ciclos que sobreviven) | \|det K′\| | i | D₁ | imagen: A₂ × D₄ | ¿quiral? |
|---|---|---|---|---|---|---|
| Leech | det 1728 | 1728 | 4 | **3** | 3 × 1 | **sí** (8 cosets de orden 3, 27 estados sin pareja) |
| Leech | det 15552 | 15552 | 12 | 1 | 1 × 1 | no |
| N(A₁²⁴) | (1,1,2,3,3,6) | 432 | 2 | **6** | 3 × 2 | **sí** (24 cosets: 15 o 12 sin pareja) |
| N(A₁²⁴) | (6,6) | 15552 | 12 | 1 | 1 × 1 | no |
| N(A₁²⁴) | (1,3,6,6) | 3888 | 6 | 2 | 1 × 2 | no |
| N(A₁²⁴) | (2,2,6,6) | 1728 | 4 | **3** | 3 × 1 | **sí** (igual que Leech: 8 × 27) |
| N(A₂¹²) | (6) | 15552 | 12 | 1 | 1 × 1 | no |
| N(A₂¹²) | (1,3,6) | 972 | 3 | 4 | 1 × 4 | no |

*(Código: un plano por clase, `test_r1263_survey_of_all_plane_classes`, lento; los valores de D₁ de
Leech, N(A₁²⁴) (1,1,2,3,3,6) y N(A₂¹²) (1,3,6) coinciden con los de las notas anteriores. Lean:
`d1_table`, `d1_values`.)*

## 5. R1263: la quiralidad necesita el plano ⅓ (resultado principal)

**El hecho.** En las ocho clases de la tabla, hay algún desplazamiento que deja estados sin masa del
sector ⅙ sin su opuesto (la condición de quiralidad de z6ii-chirality T1) **si y solo si la imagen
en A₂ es ℤ/3**, es decir, si y solo si sobreviven los 3 puntos fijos del plano ⅓. Equivale a que
3 divida a D₁. Cuando solo quedan etiquetas de la K3 (D₁ = 1, 2 o 4), todos los desplazamientos
admisibles dan un sector ⅙ emparejado. *(Comprobado con código, ocho de ocho.)*

**La mitad que es un teorema.** Si el desplazamiento h tiene orden 2 módulo I* (2h ∈ I*), el conjunto
de momentos I* + h es simétrico: si p está, −p también está, porque −p − h = −(p − h) − 2h ∈ I*. Así
que **un desplazamiento de orden 2 nunca da quiralidad**. *(Lean: `paired_of_two_torsion`.)* En las
ocho clases, todos los cosets sin pareja tienen orden 3. *(Código.)* Lo que falta para un teorema
completo es demostrar que los cosets de orden 3 admisibles existen exactamente cuando sobrevive el
ℤ₃ de A₂. Lo hemos comprobado, no demostrado.

**Lectura.** El ingrediente que da quiralidad es el mismo plano ⅓ que hace consistente D = 4 en el
gemelo (R1234: el ajuste de niveles exige exactamente un plano girado ⅓). Así que **un único plano
hace dos cosas**: permite D = 4 y da la quiralidad, con multiplicidad igual a su número de puntos
fijos, 3. Es el tipo de estructura que «explica varias cosas a la vez».

## 6. R1264: ¿está forzado el 3?

**No del todo.** Con 6A a la izquierda y Z6-II a la derecha, D₁ depende de la red y del plano de
espacio-tiempo, y una clase de N(A₁²⁴) da 6 copias quirales. Pero en todos los casos calculados:

    copias quirales del sector ⅙ = 3 × 2ᵇ,   b ∈ {0, 1}  (b = 2, el valor geométrico 12, no aparece).

El 3 es siempre el plano ⅓, y 2ᵇ son las etiquetas de la K3 que el pegado deja vivas. **El mínimo
quiral es 3** (Lean: `least_chiral_value`, sobre D₁ = 12/i con i | 12). Lo alcanzan Leech y la
clase (2,2,6,6) de N(A₁²⁴), que repite el patrón de Leech (ocho cosets de orden 3, cada uno con 27
estados sin pareja).

**Un aviso útil para front-a-4.** La clase (2,2,6,6) de N(A₁²⁴) tiene raíces (los ciclos que
sobreviven dan SU(2) a niveles 2, 2, 6 y 6, según el argumento de niemeier-a1-z6ii §1) y el mismo
3 que Leech. No hemos calculado su grupo gauge con desplazamiento ni su espectro completo: eso es
trabajo de front-a-4, y no lo duplicamos.

**Lo que no cubre.** Solo la red derecha (A₂ ⊕ D₄)(−1). Los planos K ≅ ⟨6⟩ ⊕ ⟨6⟩ (P4 de
leech-spacetime-plane) necesitarían otra red derecha y no los hemos mirado. Tampoco las redes de
Niemeier con otra forma de 6A (por ejemplo, los modelos de N(E₆⁴) usan otros elementos de orden 6 y tienen D₁ = 72).

## 7. R1265: el mecanismo 24 → 3

**Enunciado** *(argumento físico sobre resultados comprobados)*. Con el plano ⅓ girado:

1. **Geometría (simétrica).** Cada punto fijo del lado derecho tiene su gemelo geométrico a la
   izquierda, y no hay pegado: todas las etiquetas sobreviven. Las familias son 6 cuartetos:
   24 = 6 × (1 en el volumen + 1 en cada uno de los 3 puntos de E). El 6 son los datos fijos de la
   K3 (front-b-6: 4 puntos + C₀ + C₁ con pesos), y la igualdad volumen = tripletes es una identidad
   entre el orbifold y su resolución.
2. **Sin geometría.** La red izquierda (Leech) no tiene puntos fijos propios (D_L = 1). Las
   etiquetas solo pueden venir del lado derecho, a través del pegado del plano de espacio-tiempo.
   En la clase quiral de Leech, el pegado absorbe todas las etiquetas de la K3 (i = 4 = |D₄*/D₄|) y
   deja las 3 de E. El factor de la K3 pasa de 4 a 1, y el singlete del volumen desaparece: sin
   resolución geométrica no hay identidad volumen = tripletes que lo exija.
3. **Resultado:** 24 = 6 × (1 + 3) se convierte en 3 = 1 × (0 + 3). Las 3 copias son **la sombra
   no geométrica del triplete de los tres puntos fijos del plano ⅓**: lo que queda del cuarteto
   cuando se quita la K3.

**Precisión necesaria.** El contenido de cada copia cambia: en la geometría es un 27 de E6; en Leech
es un patrón de 27 cargas U(1)⁶ con forma (3, 3, 3), sin E6. La parte «sombra del triplete» es una
afirmación sobre las etiquetas (comprobada), no sobre el contenido de cada copia.

## 8. R1266: la tesis en una página

**La tesis.** Hay un único objeto discreto, el giro de orden 6 con su reparto ½ + ⅓ + ⅙, que vive
de verdad solo en 4 dimensiones. Sus piezas, con su estado honesto:

| pieza | qué dice | estado |
|---|---|---|
| 6A da D = 4 | Si todas las potencias de un giro de las 24 hebras transversales tienen un primer nivel torcido sin masa, la forma del giro queda fijada y las hebras fijas son 2 = D − 2 (R1200). Con el gemelo, el ajuste de niveles permite un único plano girado ⅓, así que D ≤ 4 (R1234). | Lean (R1200); comprobado con código (R1234) |
| ½ + ⅓ + ⅙ = 1 da N = 6 | En K3/ℤ₆, 1/2 + 1/3 + 1/6 = 1 es la igualdad de las características de Euler del orbifold, y obliga al orden 6 con los primos 2 y 3 (R1230). | Lean |
| el gemelo de K3 une los dos frentes | Una misma simetría no simpléctica de la K3 realiza 6A (lado izquierdo) y el giro (1²3²) del frente A, a nivel entero, y pasa todas las condiciones conocidas a un lazo (R1233, R1240–R1242, R1250). | comprobado con código (R1240–R1242, R1250); la identificación con el frente A (R1233), argumento físico; la suficiencia, no demostrada |
| la versión geométrica da 24 | (K3 × T²)/ℤ₆: 24 = χ(K3) familias en 6 cuartetos; nunca 3 con E6 (R1243, R1254). | comprobado con código, con hipótesis locales |
| la versión no geométrica da 3 | (6A \| Z6-II) de Leech: invariante modular, N = 1, sin taquiones ni anomalías, 3 copias (R1123–R1124). Las 3 son los puntos fijos del plano ⅓ (R1260), y la quiralidad los necesita (R1263). | comprobado con código |
| el plano de D = 4 es el plano de las familias | El plano ⅓ que permite D = 4 (R1234) es el que da quiralidad y su multiplicidad 3 (R1263–R1264). | comprobado con código en las ocho clases; argumento físico la lectura |

**Problema abierto principal.** No hay todavía un grupo del Modelo Estándar, SU(3) × SU(2) × U(1).
Con Leech solo hay U(1)⁶, porque Leech no tiene raíces. front-a-4 lo está probando en redes de
Niemeier con raíces. La clase (2,2,6,6) de N(A₁²⁴), que tiene el mismo 3 que Leech, es una candidata
natural para el isospín.

**Otros abiertos.** Demostrar R1263 en general (que los cosets quirales de orden 3 existen si y solo
si sobrevive el ℤ₃ de A₂). Comprobar que T⁶/Z6-II y (K3 × T²)/ℤ₆ son la misma familia (R1126,
R1261). El 9 del sector ½: no es un triplete, y su papel (cancelar anomalías) sigue sin lectura
física.

## 9. Qué es prometedor y qué no

* **Prometedor.** El 3 ya no es un número suelto. Es el número de puntos fijos del mismo plano que da
  D = 4, y la quiralidad no puede aparecer sin él (ocho de ocho clases). Es una estructura que explica
  varias cosas a la vez: D = 4, la existencia de quiralidad y su multiplicidad.
* **No prometedor.** Que 6A con Z6-II **fuerce** exactamente 3: no es verdad en general (hay 6 en
  N(A₁²⁴)). Lo que queda es «3 o 3 × 2», con 3 el mínimo.
* **Callejón evitado.** No hubo barrido: un grupo finito por modelo y una sola fórmula.

## 10. Siguiente paso concreto

1. **Demostrar R1263.** Hay que relacionar los cosets admisibles de I*/I con la parte 3-primaria del
   grupo de puntos fijos derechos, a través del pegado de K. Es aritmética de formas discriminantes,
   probablemente formalizable en Lean.
2. **Pasar a front-a-4 la clase (2,2,6,6)** de N(A₁²⁴): el mismo 3 que Leech y con raíces SU(2).
3. **El papel del 9 del sector ½**, el único sector en el que la K3 sobrevive en Leech (D₃ = 2):
   ¿es la sombra de los 6 singletes del volumen?

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (fórmula de las degeneraciones; referencia comprobada en
  front-a-3; texto completo no leído).
* L. Dixon, J. Harvey, C. Vafa, E. Witten, *Strings on orbifolds*, Nucl. Phys. B 261 (1985) 678
  (puntos fijos y familias en orbifolds simétricos; ya citado en front-a-3, no releído).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020, §3.2 (los tres puntos fijos de un plano T²/ℤ₃ como
  triplete; leído en front-b-6).
* La identidad |det K| · |det K′| = |det N^g| · [N^g : K ⊕ K′]² para un subretículo primitivo y su
  complemento es estándar (véase, por ejemplo, V. V. Nikulin, Math. USSR Izv. 14 (1980) 103, sobre el
  pegado de redes, ya citado en leech-spacetime-plane). Aquí la comprobamos numéricamente en las ocho
  clases.

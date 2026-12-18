# Frente B-32 · Por qué los puntos fijos nunca dan antiquarks: la carga ℤ₃ de cada sector

Registros R1720–R1728 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b32.py`](../src/strings4d/front_b32.py); pruebas:
[`tests/test_front_b32.py`](../tests/test_front_b32.py). Las rápidas tardan 1 min con una CPU; la
tabla por sectores del modelo B necesita `STRINGS4D_SLOW=1` (unos 30 s más). Sin Lean. Reúne
[front-b-9](front-b-9.md), [front-b-27](front-b-27.md), [front-b-28](front-b-28.md),
[front-b-30](front-b-30.md), [front-b-31](front-b-31.md), [front-a-9](front-a-9.md) y
[front-a-12](front-a-12.md). No toca N(A₅⁴D₄) (front-a-13), la demostración de R1525 del lado de la
red (front-a-14), ni Z6-I frente a Z6-II (front-b-29): de Z6-I solo uso la tabla de helicidades.

## La idea en seis frases

1. **Los 3 puntos fijos llevan una carga ℤ₃, y esa carga es el número del sector módulo 3.** En el
   sector θᵏ los puntos fijos del plano ⅓ forman un 3 si k = 1, 4 y un 3̄ si k = 2, 5. Los sectores
   0 y 3 no tienen puntos fijos de ese plano. *(Demostración de dos líneas, comprobada con código:
   R1720.)*
2. **Con Z6-II, solo el sector θ (y su conjugado θ⁵) puede ser quiral y llevar puntos fijos.** θ²
   y θ⁴ dejan fijo el plano ½ y salen en parejas de helicidades. Por tanto todo campo quiral que
   lleve el 3 de los puntos fijos tiene carga 1, nunca 2. *(Código: R1721.)*
3. **Si el color son los puntos fijos, la trialidad de color es exactamente k mod 3.** Todo lo que
   no viene de los puntos fijos tiene trialidad 0: el 8, el 10, el 10̄… nunca un 3̄. Así que **no hay
   antiquarks quirales en ningún punto de los módulos**, y la anomalía obliga a que el número de
   tripletes quirales sea múltiplo de 9 (el 27 de front-b-30). *(Argumento sobre resultados de código:
   R1722–R1724.)*
4. **Si las familias son los puntos fijos, el mismo hecho más R1525 cierra la puerta.** Todas las
   familias quirales salen del sector ⅙, y el sector ⅙ es de un solo lado de color (conjetura R1525).
   *(Argumento condicionado: R1725.)*
5. **La escapatoria exacta es un sector ⅓ quiral.** Es el único otro sector con puntos fijos, y su
   carga es la conjugada: ahí caben los antiquarks. El modelo B escapa justo por ahí: su sector ⅓ es
   quiral y lleva los tres dobletes de quarks. *(Código: R1726.)*
6. **Y entonces la regla ½ + ⅓ + ⅙ = 1 se vuelve un acoplamiento.** El único trío de sectores que
   respeta las dos reglas de selección es θ · θ² · θ³: quark del sector ⅙, antiquark del ⅓ y Higgs
   del ½. Es el Yukawa Q u^c H. *(Idea por comprobar, con un recuento hecho por código: R1727.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1720 | La carga de Heisenberg del sector θᵏ es k mod 3 | demostración + código |
| R1721 | Con Z6-II solo θ/θ⁵ son de una helicidad con puntos fijos; con Z6-I también θ²/θ⁴ | código |
| R1722 | Bajo su(3)_F ⊂ so(8), 8_v = 8_s = 8_c = 8: toda representación de so(8) tiene trialidad 0 | código + demostración |
| R1723 | Si la trialidad es 0, la anomalía es múltiplo de 9 | demostración + código |
| R1724 | No-go A: color = puntos fijos ⇒ trialidad = k mod 3 ⇒ ningún 3̄ quiral | argumento físico sobre código |
| R1725 | No-go B: familias = puntos fijos + R1525 ⇒ ningún par quark/antiquark de familias | argumento condicionado |
| R1726 | El modelo B tiene el sector ⅓ quiral (los tres dobletes de quarks) | código |
| R1727 | Modificación mínima: sector ⅓ quiral; el Yukawa es θ · θ² · θ³ (⅙ + ⅓ + ½ = 1) | idea por comprobar |
| R1728 | Mapa de lo establecido en el frente B | argumento físico |

## 1. Lo básico

* **El modelo.** Una cuerda heterótica en 4 dimensiones. A la izquierda hay una red de 22
  dimensiones; a la derecha, 6 direcciones internas con fermiones. Se divide por un giro θ de orden
  6: a la izquierda tiene la forma 6A, y a la derecha gira tres planos con ángulos v = (⅙, ⅓, −½)
  vueltas (Z6-II). Los estados físicos son los invariantes bajo θ más los **sectores torcidos** θᵏ
  (k = 1, …, 5): cuerdas que se cierran solo después de girar k veces.
* **Los puntos fijos.** El plano ⅓ es un toro H. θ lo gira 120° y deja 3 puntos fijos. En el sector
  θ cada estado aparece 3 veces, una por punto fijo. Ese «3» se ha leído de dos maneras: como las
  **tres familias** (front-b-9 a front-b-27) o como el **color** (front-b-28 a front-b-31).
* **El grupo de Heisenberg.** Las cuerdas que se mueven por H no conmutan del todo sobre los puntos
  fijos: actúan como las matrices de «reloj y desplazamiento» de 3 × 3. Al conmutar dos de ellas
  aparece una fase ω^B, con ω = e^{2πi/3} y B un número módulo 3 (el **emparejamiento**). Cambiar B
  por −B es pasar de un 3 a un 3̄.
* **Quiralidad.** Un fermión de 4 dimensiones es zurdo o diestro (su **helicidad** es −½ o +½). El
  Modelo Estándar es quiral: los quarks Q y los antiquarks u^c, d^c son todos zurdos, Q en un 3 de
  color y u^c, d^c en un 3̄. Una pareja (R zurdo) + (R̄ zurdo) es **vectorial**: puede tener masa sin
  romper nada, y no cuenta como materia quiral.
* **Trialidad.** Toda representación de SU(3) tiene una trialidad, 0, 1 o 2: el número de cajas de
  su diagrama de Young módulo 3. El 3 tiene 1, el 3̄ tiene 2, y el 8, el 10, el 10̄ y el 27 tienen 0.
  Si R = (p, q) en etiquetas de Dynkin, la trialidad es (p − q) mod 3. Es lo que ve el centro de SU(3)
  (las matrices ω · 1).

## 2. R1720: la carga ℤ₃ de cada sector

En el sector θᵏ, el emparejamiento de los puntos fijos es B_k(x, y) = ⟨x, (1 − θᵏ)⁻¹ y⟩ mód 1.

**Demostración.** θ gira H 120°, así que θ³ = 1 en H y no hay vectores fijos: 1 + θ + θ² = 0. De ahí
1 − θ² = (1 − θ)(1 + θ) = −(1 − θ)θ², y

  (1 − θ²)⁻¹ = −θ (1 − θ)⁻¹ = 1 − (1 − θ)⁻¹.

Por tanto B₂(x, y) = ⟨x, y⟩ − B(x, y) = −B(x, y) mód 1, porque ⟨x, y⟩ es entero en H. Como θ³ = 1 en
H, θ⁴ actúa en H como θ y θ⁵ como θ². Resumen: **B₁ = B₄ = B, B₂ = B₅ = −B**. En θ⁰ y θ³ el toro H
no gira y no hay puntos fijos de H. ∎

*(Código: en la H del modelo de Leech, los multiplicadores salen 1, 2, 1, 2 y det(1 − θ³) = 0.)*

**Lectura.** La carga de los puntos fijos es **k mod 3**: 3 en θ y θ⁴, 3̄ en θ² y θ⁵. Es la simetría
«cuántica» ℤ₃ del orbifold, la que distingue los sectores. R1480 ya había visto el caso k = 2.

## 3. R1721: qué sectores pueden ser quirales

Los fermiones del lado derecho de cada sector son estados de Ramond. Cuento sus estados
fundamentales sin masa con la fórmula estándar: y = q + k v con q ∈ (ℤ + ½)⁴, suma de q par, y

  y² = 1 − Σᵢ aᵢ (1 − aᵢ),  aᵢ = parte fraccionaria de k vᵢ.

La primera componente de y es la helicidad. Ejemplo, k = 1 en Z6-II: a = (⅙, ⅓, ½) y
Σ a(1 − a) = 5/36 + 8/36 + 9/36 = 22/36, así que y² = 14/36 = 7/18. El único estado es
q = (½, −½, −½, ½): y = (½, −⅓, −⅙, 0), con y² = ¼ + 1/9 + 1/36 = 7/18. **Una sola helicidad.**

| sector | planos fijos (Z6-II) | helicidades | puntos fijos de H | carga |
|---|---|---|---|---|
| sin torcer | los tres | ±½ | no | 0 |
| θ | ninguno | +½ | sí | 1 |
| θ² | el ½ | ±½ | sí | 2 |
| θ³ | el ⅓ | ±½ | no | 0 |
| θ⁴ | el ½ | ±½ | sí | 1 |
| θ⁵ | ninguno | −½ | sí | 2 |

Un sector con un plano fijo tiene modos cero en ese plano, y sus estados vienen en parejas de
helicidad. Solo es quiral si la proyección separa las dos mitades. En los modelos 6A | Z6-II con H1,
θ²/θ⁴ resultan vectoriales en todos los casos calculados (R1700, motor exacto; R1443). θ⁵ es el
conjugado de θ: sus fermiones diestros de carga 2 son las antipartículas de los zurdos de θ, de carga
1. Así que **los campos zurdos quirales con puntos fijos tienen todos carga 1**. *(Código.)*

Con **Z6-I**, v = (⅙, ⅙, −⅓), θ² gira los tres planos: es de una sola helicidad, la misma que θ (como
vio R1443), y da campos zurdos de carga 2. Ahí sí habría los dos lados, pero con D₂ = 9 copias y −6
familias netas (R1450). No sigo por ahí: es terreno de front-b-29.

## 4. No-go A: si el color son los puntos fijos (R1722–R1724)

Así es como aparece su(3)_F en front-b-28/30/31: un D₄ fijo por θ, al que llamo D4_F, sobre el que θ
actúa con un automorfismo externo de orden 3. Lo que sobrevive es un su(3), y el 28 de so(8) se
parte en 8 + 10 + 10̄ (R1701).

**R1722: todo lo que sale de D4_F sin torcer tiene trialidad 0.** Hay tres representaciones de
dimensión 8 de so(8): 8_v, 8_s y 8_c. El 28 es Λ²(8_v), el producto antisimétrico de dos 8_v.

* Si 8_v fuera 3 + 3̄ + 1 + 1, Λ²(8_v) contendría tripletes (3 ⊗ 1 = 3), y el 28 no los tiene.
* Si 8_v fuera ocho singletes, el 28 sería trivial.
* Así que 8_v = 8, el adjunto. Lo mismo para 8_s y 8_c, porque el automorfismo los permuta y deja
  fijo su(3)_F.

El adjunto tiene trialidad 0, y toda representación de so(8) está dentro de productos de 8_v, 8_s y
8_c. **Así que toda representación de so(8) tiene trialidad 0 bajo su(3)_F.** *(Comprobado con
matrices: la inmersión adjunta su(3) → so(8) y su elevación a espinores de Clifford son
homomorfismos, Λ² = 8 + 10 + 10̄ por el Casimir, y el centro ω · 1 de SU(3) actúa como 1 sobre 8_v,
8_s y 8_c, con error 10⁻¹⁵.)*

**R1724: la trialidad de color de un estado del sector θᵏ es k mod 3.**

* **k = 0, 3.** θ³ actúa trivialmente sobre las corrientes de D4_F, así que en estos sectores la parte
  D4_F es un módulo sin torcer de so(8): trialidad 0 por R1722. Coincide con lo calculado: el 10̄ del
  sector sin torcer (R1701) y los singletes de θ³ (R1702, R1711).
* **k = 1, 2, 4, 5.** Para un automorfismo que permuta v, s, c, el módulo torcido del álgebra de la
  red D₄ es único e irreducible: solo la clase adjunta es estable (Dong, Li y Mason,
  q-alg/9703016). Todos sus estados se obtienen de los estados fundamentales con modos de las
  corrientes, que llevan 8, 10 o 10̄, todos de trialidad 0. Así que el módulo entero tiene la
  trialidad de sus estados fundamentales, y esos son los puntos fijos: 3 o 3̄ según R1720.

| sector | trialidad | contenido calculado (V_W, P*) |
|---|---|---|
| sin torcer | 0 | 8 (bosones gauge) + 10̄ |
| θ / θ⁵ | 1 / 2 | 27 tripletes zurdos (y sus conjugados diestros) |
| θ² / θ⁴ | 2 / 1 | 6 (3̄, q) + 6 (3, −q): vectorial |
| θ³ | 0 | singletes |

**Consecuencia.** Un 3̄ zurdo necesita trialidad 2 en un campo zurdo. Eso solo pasa en θ², que es
vectorial, y en θ⁵, cuyos fermiones son diestros. **No hay ningún 3̄ quiral.** Como el argumento
no depende del punto, vale en todo el espacio de módulos donde sobrevive su(3)_F. Esto explica de una
vez R1700, R1711 y R1712: el resultado «el índice no se mueve» se convierte en «la trialidad no se
mueve».

**R1723: la anomalía cuenta en múltiplos de 9.** La anomalía cúbica de la representación (p, q) de
SU(3) es

  A(p, q) = (p − q)(p + 2q + 3)(2p + q + 3) · dim / 60,  dim = (p + 1)(q + 1)(p + q + 2)/2.

Ejemplos: A(3) = 1·4·5·3/60 = 1; A(6) = 2·5·7·6/60 = 7; A(10) = 3·6·9·10/60 = 27. Si p ≡ q (mód 3),
los tres primeros factores son múltiplos de 3. Entonces 27 divide a 60 A, y como 60 = 3 · 20, 9 divide
a A. *(Comprobado con pesos para p, q ≤ 9: las 34 representaciones de trialidad 0 dan múltiplos de 9.
Además, con p, q < 8, ninguna de trialidad distinta de 0 da un múltiplo de 9.)*

Toda la materia quiral de color que no son los tripletes de θ tiene trialidad 0. Para que la anomalía
total sea cero, **el número de tripletes quirales tiene que ser múltiplo de 9**. En V_W son 27 y los
cancela un 10̄ (A = −27): justo lo que encontró front-b-30. Tres familias de Q del Modelo Estándar
serían 6 tripletes, que no es múltiplo de 9: tampoco caben solas.

*(Confianza: argumento físico. Lo comprobado con código es R1720, R1721, R1722, R1723 y el contenido
de R1700–R1711. Del exterior uso la unicidad del módulo torcido, que es literatura, y que θ² sea
vectorial, que en el modelo de Leech está comprobado y no depende de los módulos.)*

## 5. No-go B: si las familias son los puntos fijos (R1725)

Ahora el color es un SU(3)_c que no ve los puntos fijos (de clase 0, R1480). Una familia del Modelo
Estándar sacada de los puntos fijos necesitaría Q (3 de color) y u^c, d^c (3̄ de color), todos
zurdos y todos con la multiplicidad 3.

* Por R1721, todo campo quiral con esa multiplicidad vive en el sector θ, el sector ⅙.
* Por R1525 (conjetura, todos los casos calculados), ningún SU(3) tiene en el sector ⅙ tripletes y
  antitripletes a la vez.

Así que **Q y u^c no pueden ser a la vez familias de puntos fijos.** Es exactamente R1285 (Leech),
R1511 y R1514 (redes A/D, sin color), R1523 y R1524 (redes E, color de un solo lado), R1473 (sin
(3, 2) en la sub-bola) y R1484–R1485 (el 3 de H es familia o triplete gauge, nunca las dos cosas).

**A y B juntos.** En el marco limpio (6A | Z6-II, H1, D₁ = 3), los puntos fijos pueden dar quarks o
antiquarks de forma quiral, pero nunca las dos cosas. La razón común: los puntos fijos llevan la
carga ℤ₃ del sector (R1720), y con Z6-II solo una de las dos cargas es quiral (R1721). En el caso A
la carga **es** la trialidad de color. En el caso B la carga es la de familia, y el lado de color lo
fija R1525.

*(Confianza: argumento físico condicionado a R1525. Demostrar R1525 en la red es trabajo de
front-a-14.)*

## 6. El hueco exacto: un sector ⅓ quiral (R1726)

El teorema tiene una sola hipótesis que no es aritmética: **θ² vectorial**. θ² es el único otro sector
con puntos fijos, y su carga es la conjugada (2). Si fuera quiral, los antiquarks tendrían sitio.

**El modelo B pasa justo por ahí** *(código: espectro exacto de front-a-5, contenido neto por sector
bajo SU(3)_c × SU(2)_L)*:

| sector | contenido neto |
|---|---|
| sin torcer | (3, 2) + (3̄, 1) |
| θ (⅙) | nada |
| **θ² (⅓)** | **3 (3̄, 2)** + 3 (3, 1) + 2 (3̄, 1) + (1, 2) |
| θ³ (½) | 2 (3, 1) + 3 (3̄, 1) |
| θ⁴ | 4 (3, 1) + 5 (1, 2) |
| θ⁵ | 3 (3, 1) + (3̄, 2) + 7 (1, 2) |

(Más singletes; los sectores conjugados no están emparejados en esta tabla.) Su sector ⅓ es quiral y
lleva los tres dobletes de quarks: el modelo B rompe precisamente «θ² vectorial». Por eso tiene
familias completas y lo paga con un k_Y = 25/3 y con la protección R (front-a-10, front-a-11).

**Por qué H1 importa aquí** *(argumento físico)*. En θ² los dos estados de helicidad difieren en el
modo cero del plano ½, y θ³ les da fases opuestas. A la izquierda, θ³ actúa como −1 sobre la parte de
la red que acompaña al plano ½ (el «2» de la forma 1²2²3²6²), y empareja cada momento y con −y. Con
H1 ese emparejamiento cubre todos los estados sin masa de θ², y el sector sale vectorial. Si se rompe
H1, aparece una fase de más y el emparejamiento falla.

## 7. Pregunta 2: la modificación mínima (R1727)

**Lo que hay que conseguir:** que el sector ⅓ sea quiral y conserve la multiplicidad 3 de los puntos
fijos de H. Entonces los quarks salen del sector ⅙ (carga 1) y los antiquarks del ⅓ (carga 2), y el 3
de las familias sigue siendo el de los puntos fijos para los dos.

**Una consecuencia bonita** *(recuento hecho por código)*. Un acoplamiento entre tres sectores
k₁, k₂, k₃ necesita k₁ + k₂ + k₃ ≡ 0 (mód 6) (la regla del grupo espacial) y que las cargas ℤ₃ sumen 0
(mód 3). Si pedimos un estado de carga 1 y otro de carga 2, con todos los sectores torcidos, solo
quedan (1, 2, 3) y su conjugado (3, 4, 5). Es decir, **el Yukawa Q u^c H tiene que ser θ · θ² · θ³**:
quark del sector ⅙, antiquark del ⅓ y Higgs del ½. Es la regla del propietario, ⅙ + ⅓ + ½ = 1, leída
como una interacción cúbica (MANDATE §4.3). En la familia de Heisenberg, Q es un 3 y u^c un 3̄, así
que Q u^c contiene un singlete y el Higgs puede ser ciego a la familia.

| candidato | ¿qué hipótesis rompe? | ¿da antiquarks quirales con el 3? | ¿elegante? |
|---|---|---|---|
| Romper H1 (modelo B, levantamiento de orden 12) | θ² vectorial | sí (calculado, R1726), pero las familias ya no son los puntos fijos | a medias: funciona, pero k_Y = 25/3 y la protección R lo encarecen |
| Las familias no son los puntos fijos | la identificación del 3 | posible | no: se pierde la explicación del 3 |
| Otro sector derecho: Z6-I | θ² pasa a una sola helicidad | sí, pero con 9 copias y −6 familias netas (R1450) | no: rompe el 3 exacto |
| Otro sector derecho tipo Gepner | depende | no, si θ² deja fijo un factor de carga central c = 3, que vuelve a emparejar las helicidades | ad hoc mientras no se construya |
| ℤ₆ × ℤ₂ con un ℤ₂ que separe las dos helicidades de θ² | θ² vectorial | **sí, en principio**: θ² tiene 6 = 3 × 2 cargas, las que piden u^c y d^c | **sí**: un solo objeto, y el Yukawa es ⅙ + ⅓ + ½ = 1 |
| ℤ₁₂ | H1 | como el modelo B | como el modelo B |
| Simétrico izquierda-derecha (tipo II) | todo el sector gauge de la red | no hay color de la red | no |

**Mi apuesta: ℤ₆ × ℤ₂.** El ℤ₂ tiene que actuar con signos opuestos sobre los dos estados de helicidad
de θ², es decir, girar el plano ½ derecho media vuelta, con una acción izquierda que lo haga
consistente. Ojo: el ℤ₂ de R1380, h = (−1)^F e(p·δ), no sirve, porque (−1)^F da el mismo signo a las
dos helicidades. Nada de esto está construido: quedan por comprobar la invariancia modular, el ajuste
de niveles, los sectores nuevos θᵏh y si su(3)_F (o el color) sobrevive al ℤ₂. La supersimetría del
espacio-tiempo no hace falta (decisión del propietario), así que perderla no es un problema.
*(Idea por comprobar.)*

## 8. Pregunta 3: el mapa del frente B (R1728)

**Firme** (código o demostración):

* **D = 4** de la regla de los divisores: σ(6) = 1 + 2 + 3 + 6 = 12 y D = 2 + 24/12 = 4 (R001).
* **Quiralidad** del giro Z6-II a la derecha: el sector ⅙ gira los tres planos y tiene una sola
  helicidad (R1721).
* **El 3 exacto** como los puntos fijos del plano ⅓: D₁ = 3 ⇔ I = A₂(2)³ (front-b-9), y la receta de
  Leech D₄²A₂⁴ en todas las redes con H1 (R1513, R1524).
* **½ + ⅓ + ⅙ = 1** seleccionado por «3 familias netas»: Z6-II da D₁ = 3 y Z6-I da −6 (R1450).
* **El grupo de sabor:** el Heisenberg de los puntos fijos (un Δ(27), como en Kobayashi, Nilles,
  Plöger, Raby y Ratz, hep-ph/0611020), que gradúa todo el álgebra gauge (R1480).

**Cerrado en el marco limpio:**

* **Color del Modelo Estándar con antiquarks quirales.** Si el color son los puntos fijos, falla por
  el no-go A (R1724). Si las familias son los puntos fijos, falla por el no-go B (R1725, con R1525).
* **Jerarquía de masas con módulos naturales**: el racetrack pone Im T ≈ 100, no 2–3 (front-b-27).
* **La vía 3-3-1** con color en los puntos fijos: medio modelo, sin antiquarks (R1717).

**Lo más prometedor:** un **sector ⅓ quiral que conserve los puntos fijos**. Es justo la hipótesis
que rompe el modelo B (R1726), y ahí el acoplamiento ⅙ + ⅓ + ½ = 1 es el Yukawa (R1727). La versión
limpia candidata es un ℤ₆ × ℤ₂.

## 9. Callejones sin salida (contados pronto)

* **«Barrer más módulos dará antiquarks con el color de los puntos fijos»:** no. La trialidad es
  k mod 3 en todo el espacio de módulos (R1724).
* **«Un 3 de color puede venir del sector sin torcer o de θ³ con su(3)_F»:** no. Todo lo que sale de
  D4_F sin torcer tiene trialidad 0 (R1722).
* **«Tres familias de Q con el color de los puntos fijos y nada más»:** no. Los tripletes quirales
  van en múltiplos de 9 (R1723).
* **«El ℤ₂ de R1380 rompe la supersimetría y de paso da quiralidad a θ²»:** no. (−1)^F no distingue
  las helicidades.
* **No demostrado en general:** que θ² sea vectorial para cualquier giro izquierdo 6A con H1. Está
  comprobado en el modelo de Leech y explicado por el emparejamiento y ↔ −y. Y el no-go A solo cubre
  un su(3)_F que viva dentro de un D₄ fijo, como en todos los puntos calculados.

## 10. Siguiente paso (el más prometedor)

1. **Construir un ℤ₆ × ℤ₂ sobre el modelo de Leech** en el que el ℤ₂ gire media vuelta el plano ½
   derecho. Hay que comprobar la invariancia modular con el motor exacto (`front_a3.Orbifold`
   extendido a dos generadores), y después ver si θ² se vuelve quiral con sus 6 cargas 3̄ (rama del
   color) o con −q (rama de las familias), y si la anomalía cierra.
2. **Demostrar «θ² vectorial ⇔ H1»** en el marco del giro: el emparejamiento y ↔ −y en el autoespacio
   −1 de w, y la fase extra que trae un levantamiento de orden 12. Eso convertiría R1724 y R1725 en
   teoremas con una sola hipótesis de red (R1525).

## Referencias

* C. Dong, H. Li, G. Mason, *Modular-invariance of trace functions in orbifold theory and generalized
  moonshine*, arXiv:q-alg/9703016 (número de módulos torcidos irreducibles).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315 (el grupo
  de Heisenberg de los modos cero torcidos).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020 (Δ(27)/Δ(54) de los puntos fijos de ℤ₃).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.
* L. J. Dixon, D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl.
  Phys. B 282 (1987) 13 (reglas de selección de los acoplamientos; de memoria, sin arXiv).

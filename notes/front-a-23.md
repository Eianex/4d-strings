# Frente A-23 · La hipercarga oculta: las cargas enteras cuestan exactamente 4 en k_Y, y salen tres familias

Registros R2060–R2066 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a23.py`](../src/strings4d/front_a23.py); pruebas:
[`tests/test_front_a23.py`](../tests/test_front_a23.py) (las rápidas, menos de un minuto con una
CPU, sin el motor exacto; `STRINGS4D_SLOW=1` añade el motor exacto en MODEL_A y MODEL_B, unos
cuatro minutos); censo completo: [`scripts/front_a23_census.py`](../scripts/front_a23_census.py)
(13 modelos exactos, unos 15 minutos). Sin Lean. Continúa [front-a-21.md](front-a-21.md)
(R1923–R1926), [front-a-20.md](front-a-20.md) (el filtro de ruptura) y
[front-a-19.md](front-a-19.md) (la pared de k_Y).

## Resumen en siete frases

1. **El mínimo es 17/3, exactamente.** Con Y = Y₅ + y_h (y_h en las direcciones U(1) ocultas,
   ortogonal a todas las raíces sin romper y al plano de SU(6)), pedir Q + t/3 entero en los
   sectores torcidos por la línea de Wilson g cuesta, en MODEL_A y en los 13 modelos exactos
   calculados, **k_Y = 17/3 como mínimo**. Es mayor que 11/3. *(Código: R2060.)*
2. **Y es un teorema, con una fórmula de una línea.** φ_Y = c + Y, con c = b/2 + (a₁ + 2a₂)/3 fijo
   y |c|² = 7/6. Así que **k_Y = 2|φ_Y|² − 7/3**. Si toda carga de color singlete del espectro
   completo de la cuerda es entera y hay un quark con su carga del Modelo Estándar, φ_Y está en
   una red par, |φ_Y|² ∈ {2, 4, 6, …} y **k_Y ∈ {5/3, 17/3, 29/3, 41/3, …}**. El valor 5/3 obliga
   a que r_X = a₁ + a₂ − φ_Y sea un bosón gauge sin masa con las cargas del bosón X de SU(5). Con el
   grupo exacto del Modelo Estándar queda **k_Y ≥ 17/3**, y 11/3 es imposible. *(Demostración +
   código: R2061.)*
3. **El precio es una raíz oculta.** La y_h más barata tiene norma 2: es una raíz de un E₈ oculto
   que **la misma línea de Wilson elimina**, con fase opuesta a la de φ (φ·A ≡ ⅓, y_h·A ≡ ⅔). Así la
   suma φ + y_h vuelve a ser invariante bajo g: 2 · 2 = 4 unidades de k_Y. *(Código: R2060, R2062.)*
4. **Y salen tres familias.** En una de las líneas muestreadas (MODEL_B) el índice quiral de
   SU(3) × SU(2), que no depende de Y, vale 3. Con la única Y anomalía-libre de k_Y = 17/3 el
   espectro neto es **exactamente tres familias del Modelo Estándar, sin exóticos quirales**. Todas
   las cargas son enteras, también las de los estados masivos. El modelo es consistente
   (N = 1, sin taquiones, cierre modular 3·10⁻¹⁵, anomalías por Green–Schwarz) y admite Yukawas
   cúbicos de arriba, de abajo y leptónicos. *(Motor exacto: R2062.)*
5. **Pero los acoplamientos no encajan.** Con k_Y = 17/3 y sin estados ligeros extra,
   sin²θ_W(M_Z) a un lazo sale −0,016 (sin superpartículas) o 0,114 (con superpartículas), frente
   a 0,231 medido. Harían falta umbrales de 32,6 o de 18,6 en unidades de α⁻¹. *(Código: R2063.)*
6. **Las U(1) de más sí se rompen.** En los 13 modelos hay vevs de singletes del Modelo Estándar
   (con Y = 0) que son planos en D (con término FI) y en F a orden cúbico (forma estricta) y rompen
   todas las U(1) salvo Y. *(Código, prueba necesaria: R2064.)*
7. **El cuadro grande (relación con front-b-41).** Cargas enteras más k_Y/k₂ = 5/3 fuerzan en la
   red un vector con las cargas del bosón X, (3, 2)_{−5/6}. En nivel 1 ese vector tiene norma 2: es
   un bosón gauge, y hay SU(5). En nivel 6 (front-b-41) tiene la norma de la materia: aparece como
   multiplete quiral (3, 2)_{−5/6} (tabla de R2022) y no hace falta ningún grupo GUT. Romper la GUT
   en nivel 1 obliga a pasar a la capa siguiente de la red, +4. *(Argumento físico: R2066.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2060 | mínimo k_Y = 17/3 con cargas enteras (red entera, estados sin masa, estados sin color); en los 13 modelos, nunca menor; con Y anomalía-libre: 17/3 (8 modelos), 29/3 (4), 41/3 (MODEL_A) | código |
| R2061 | k_Y = 2\|φ_Y\|² − 7/3 con φ_Y en una red par ⇒ k_Y ∈ 4n − 7/3; 5/3 ⇔ bosón X sin masa ⇒ con el MS exacto k_Y ≥ 17/3 | demostración + código |
| R2062 | MODEL_B: MS exacto, tres familias netas, sin exóticos quirales, cargas enteras en toda la red, Y anomalía-libre con k_Y = 17/3, y_h = raíz oculta eliminada por la línea | código (motor exacto) |
| R2063 | k_Y = 17/3 falla a un lazo: sin²θ_W = −0,016 / 0,114; umbrales 32,6 / 18,6 | código (un lazo) |
| R2064 | filtro de U(1): en los 13 modelos, vevs planos D + F (cúbico estricto) rompen todas las U(1) menos Y | código (prueba necesaria) |
| R2065 | el índice de dobletes de quarks no depende de Y; en 13 modelos vale −1, 0, 1, 2 o 3; tres familias solo donde vale 3 | código |
| R2066 | cuadro grande: el bosón X como sombra de las cargas enteras, en nivel 1 (gauge) y en nivel 6 (materia, front-b-41) | argumento físico |

## 1. Lo básico

* **El punto de partida (front-a-21).** En E₈³(a), lectura SU(6), una línea de Wilson g de orden 3
  (una fase e^{2πi A·p} que actúa solo a la izquierda) rompe SU(6) a SU(3) × SU(2) × U(1)_{Y₅}
  sin ningún campo adjunto, con k_Y = 5/3. Pero el vector de carga φ = Y₅ + b/2 + (a₁ + 2a₂)/3
  (b la raíz de SU(2), a₁, a₂ las de color) mide Q + t/3 (t la trialidad de color), y R1924 mostró
  que φ·A ≡ ⅓ (mód 1). Todos los estados del coseto de g tienen Q + t/3 fraccionario.
* **La idea.** Añadir a la hipercarga un trozo oculto y_h con y_h·A ≡ −φ·A, para que
  (φ + y_h)·A sea entero. Como y_h es ortogonal a Y₅, k_Y = 2|Y|² = 5/3 + 2|y_h|². Ejemplo: con
  |y_h|² = 2, k_Y = 5/3 + 4 = 17/3.
* **Qué pedimos a Y.** (i) Que conmute con todo el grupo sin romper: y_h ortogonal a todas las
  raíces. (ii) Que no toque SU(6): y_h ortogonal al plano de SU(6) (variante «y5»: solo ortogonal a
  Y₅, y_h puede usar X; sin la condición de anomalía da los mismos mínimos). (iii) Sin anomalía: Y · u_A = 0 (u_A la U(1) anómala). (iv) Q + t/3
  entero en: todos los supercampos sin masa; solo los que no tienen color; o toda la red (los
  estados masivos con enrollamiento incluidos, R2061).

## 2. R2060: el mínimo como problema de red

Las condiciones (i)–(iii) son igualdades lineales sobre y_h. La (iv) dice
y_h·x ≡ −φ·x (mód 1) para cada peso x de la lista. Las soluciones forman una **red afín**:
`coset_cvp` la construye con aritmética entera exacta (reducción por filas unimodular), reduce la
base con LLL y el centro módulo la red **de forma exacta** (el centro en bruto puede medir 10²⁷), y
`shortest` busca el vector más corto (Fincke–Pohst). La versión «red entera»
(`lattice_hypercharge`) no necesita el motor exacto: pide φ_Y·x ∈ ℤ para x en
P_L(Γ_A) = K_A* (todos los momentos izquierdos, masivos incluidos) y φ_Y·V ∈ ℤ (sector θ).

Resultados (motor exacto en 13 modelos: MODEL_A y las 12 primeras líneas de `sample_lines`,
semilla 1; `scripts/front_a23_census.py`):

| modelo | índice (3,2) | red entera | sin masa | sin color | anomalía-libre | 3 familias | U(1) rotas |
|---|---|---|---|---|---|---|---|
| A | −1 | 17/3 | 17/3 | 17/3 | 41/3 | no | sí (9/9) |
| L0 | 0 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L1 | 1 | 17/3 | 17/3 | 17/3 | 29/3 | no | sí |
| L2 | 1 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L3 | −1 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L4 | 0 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L5 | 1 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L6 | 1 | 17/3 | 17/3 | 17/3 | 29/3 | no | sí |
| L7 | −1 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L8 | 3 | 29/3 | 29/3 | 29/3 | 29/3 | no (con la Y mínima) | sí |
| **L9 = MODEL_B** | **3** | **17/3** | **17/3** | **17/3** | **17/3** | **sí** | **sí (13/13)** |
| L10 | 1 | 17/3 | 17/3 | 17/3 | 17/3 | no | sí |
| L11 | 2 | 17/3 | 17/3 | 17/3 | 29/3 | no | sí |

Tres hechos: el mínimo nunca baja de 17/3; pedirlo solo a los estados sin masa da lo mismo que
pedirlo a toda la red (en los 13 modelos); y todos los valores son de la forma 4n − 7/3. Eso último
pedía una explicación.

## 3. R2061: por qué 17/3 (el teorema)

**Enunciado.** Sea un modelo heterótico en el marco de desplazamiento (red de Narain Γ par y
autodual; en los modelos con línea de Wilson, Γ_A) con SU(3)_C y SU(2)_L de nivel 1 (raíces de
norma 2) y una hipercarga Y que solo actúa a la izquierda y es ortogonal a sus raíces. Pongamos
φ_Y = Y + b/2 + (a₁ + 2a₂)/3. Entonces:

1. **k_Y = 2|φ_Y|² − 7/3.**
2. Si todos los estados sin color del espectro completo (masivos incluidos) tienen Q entera y hay
   un quark con Q + t/3 entero, φ_Y es un vector de la red par K_A = Γ_A ∩ (izquierda). Por tanto
   |φ_Y|² es par y **k_Y ∈ {5/3, 17/3, 29/3, 41/3, …}**.
3. Si además los estados del sector θ tienen carga entera y el color no está roto,
   **k_Y = 5/3 ⇒ el vector r_X = a₁ + a₂ − φ_Y es un bosón gauge sin masa** con cargas
   (3, 2)_{−5/6}: el bosón X. El grupo contiene SU(5).
4. Con el grupo exacto SU(3) × SU(2) × U(1)_Y (sin bosón X): **k_Y ≥ 17/3.** En particular,
   ningún valor entre 5/3 y 17/3 (11/3 incluido) es compatible con cargas enteras.

**Demostración.** (1) c = b/2 + (a₁ + 2a₂)/3 está en el plano de las raíces del Modelo Estándar e
Y es ortogonal a él: |φ_Y|² = |c|² + |Y|². Las cuentas son elementales: |b/2|² = 2/4 = ½;
|a₁ + 2a₂|² = 2 + 4·2 + 4·(−1) = 6, así que |(a₁ + 2a₂)/3|² = 6/9 = ⅔. Y b es ortogonal a los
a_i: |c|² = ½ + ⅔ = 7/6. Así que k_Y = 2|Y|² = 2|φ_Y|² − 7/3.

(2) Q + t/3 = φ_Y·x. Para un estado sin color se puede restar a x una combinación de raíces de
color hasta que su parte de color sea 0, sin cambiar Y ni T₃. Así que «Q entera en todo estado sin
color» equivale a φ_Y·x ∈ ℤ para todo x de trialidad 0. Junto con un quark (trialidad 1) se cubren
todas las clases: φ_Y·x ∈ ℤ para todo momento izquierdo x de Γ_A. Esos momentos son P_L(Γ_A) =
K_A*, y como φ_Y solo actúa a la izquierda, φ_Y ∈ (K_A*)* = K_A. K_A es par porque Γ_A lo es.

(3) Si |φ_Y|² = 2: (a₁ + a₂)·φ_Y = (a₁ + a₂)·c = (2 + 2·(−1) + (−1) + 2·2)/3 = 3/3 = 1, así que
|r_X|² = |a₁ + a₂|² + |φ_Y|² − 2 = 2 + 2 − 2 = 2. r_X está en K_A (suma de vectores de K_A). La
proyección de θ lo conserva si r_X·V ∈ ℤ: a_i·V ∈ ℤ (el color no está roto) y φ_Y·V ∈ ℤ (cargas
enteras en el sector θ, cuyos momentos están en K_A* + V). Sus cargas son φ_Y·r_X = 1 − 2 = −1 y
Y·r_X = −|Y|² = −5/6: el (3, 2)_{−5/6} de SU(5).

(4) Sigue de (2) y (3). ∎

Es la versión exacta, con el hueco medido, del teorema de cuantización de la carga de Schellekens
(A. N. Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B237 (1990) 363,
de memoria): en nivel 1 con k_Y = 5/3, o hay SU(5) o hay cargas fraccionarias. Aquí se ve además
cuánto cuesta salir: **una capa de la red, 4 unidades de k_Y**. Comprobado en código: la fórmula
(1) en todas las Y encontradas, |φ_Y|² = 4 y |r_X|² = 4 (ya no es raíz) en el mínimo.

**Consecuencia para front-a-19 (sin comprobar en esos modelos).** Las lecturas «producto» de
E₈³(a) con k_Y = 11/3 (R1862) tendrían |φ_Y|² = (11/3 + 7/3)/2 = 3, impar. Por (2), alguna carga de
un estado sin color de su espectro completo (quizá masivo) es fraccionaria, o algún quark no
cumple Q + t/3 entero. Es una predicción comprobable con `lattice_hypercharge` sobre esas Y.

## 4. R2062: MODEL_B, tres familias con cargas enteras

**La línea.** A = A₁ + A_r con A₁ en el E₈ visible (coeficientes de SU(6)
(5, −13, 5, 11, −7, −1)/18: fases distintas en color, isospín y la sexta entrada) y |A₁|² = 4/3.
La parte oculta tiene |A_r|² = 10 y en total |A|² = 34/3, sin torsión (`MODEL_B`, la décima línea
de `sample_lines(seed=1)`).

**El modelo** (motor exacto): cierre modular 3·10⁻¹⁵, N = 1, sin taquiones. Grupo
SU(3)_C × SU(2)_L × SU(2)⁵ × U(1)¹⁴. Anomalías cúbicas nulas y una U(1) anómala con cociente
Green–Schwarz universal.

**La hipercarga.** La única Y anomalía-libre con cargas enteras y k_Y = 17/3 es
Y = Y₅ + y_h, con y_h un vector de norma 2 del tercer E₈. φ_Y·x es entero en toda K_A* y
φ_Y·V = 0: **cargas enteras en todo el espectro de la cuerda**, masivo incluido. En la versión de
red, y_h es una raíz del E₈ oculto con y_h·A ≡ ⅔, mientras φ·A ≡ ⅓: la línea elimina a la vez el
bosón X y esa raíz oculta, y la hipercarga es la combinación que sobrevive.

**El espectro neto** con esa Y: exactamente 3 × (Q, u^c, d^c, L, e^c). No hay ningún exótico quiral,
ni siquiera singletes con Y ≠ 0. En el espectro completo hay pares vectoriales (por ejemplo 8
multipletes con las cargas de H_u frente a 11 con las de L o H_d; 8 con las de d^c, 3 netos). Los
tres Q están en el sector sin torcer; de los multipletes con cargas de u^c, tres están en θ⁵ y uno
en θ³.

**Yukawas cúbicos** (reglas de selección necesarias de front-a-18): Q u^c H_u permitido (2
términos), Q d^c H_d (6), L e^c H_d (4).

**Confianza.** Motor exacto y aritmética exacta. Es un modelo de una muestra de 12 líneas: no está
clasificado cuántas de las 915 (A, torsión) de R1923 tienen índice 3.

## 5. R2063: los acoplamientos

sin²θ_W en la escala de la cuerda es 1/(1 + k_Y) = 1/(1 + 17/3) = 3/20 = 0,15, ya muy por debajo de
0,231. A un lazo (front_a19.sin2_one_loop, M_cuerda de Kaplunovsky):

| k_Y | sin²θ_W(M_Z), sin superpartículas | con superpartículas | umbral necesario (SM / MSSM) |
|---|---|---|---|
| 5/3 | 0,172 | 0,219 | 7,9 / 3,3 |
| 17/3 | −0,016 | 0,114 | 32,6 / 18,6 |
| 29/3 | −0,063 | 0,088 | 39,3 / 22,0 |

Con k_Y = 17/3 hacen falta umbrales enormes o muchos estados ligeros extra. Los pares vectoriales
propios del modelo son una pregunta abierta. Sin Q vectoriales (los tres Q son quirales) el menú de
R1865 no basta.

## 6. R2064: el filtro de U(1)

Con la Y mínima anomalía-libre de cada modelo: candidatos = supercampos singletes de
SU(3) × SU(2) con Y = 0. Condiciones: plano D en todos los Cartan (con FI a lo largo de u_A, de
cualquier signo) y plano F cúbico estricto (ningún par de vevs en un término cúbico permitido).
Objetivo: que los vevs rompan todas las U(1) salvo Y (rango de sus cargas U(1) = número de U(1) − 1).
La prueba usa la unión de los campos que caben en algún soporte plano y después un soporte máximo
concreto. **En los 13 modelos el soporte encontrado ya tiene el rango pedido** (9 de 9 en MODEL_A,
13 de 13 en MODEL_B). Es una condición necesaria: los acoplamientos permitidos podrían anularse, y
el orden cuártico y superior no está mirado.

## 7. R2065: lo que Y no puede cambiar

El número neto de (3, 2) menos (3̄, 2) no depende de Y: es un índice de SU(3) × SU(2). En MODEL_A
vale −1. Por eso ninguna Y le da tres familias, con parte oculta o sin ella. En las 12 líneas de la
muestra: −1 (2), 0 (2), 1 (5), 2 (1), 3 (2). Con índice 3, MODEL_B da las tres familias con
la Y mínima; L8 tiene la Y mínima en 29/3 y con ella no da las familias exactas (sin mirar la capa
siguiente).

## 8. R2066: el cuadro grande, y la relación con front-b-40/41

* **Una sola cuenta para los dos frentes.** Cargas enteras ⇔ φ_Y en la red dual de cargas;
  k_Y = 2|φ_Y|² − 2|c|². Con k_Y/k₂ = 5/3 la red contiene el vector «tipo X»,
  r_X = a₁ + a₂ − φ_Y, de cargas (3, 2)_{−5/6}. Su norma es la de una raíz del nivel en que vive el
  Modelo Estándar.
* **Nivel 1 (este frente).** Esa norma es 2: r_X es un bosón gauge y el grupo es SU(5)
  (k_Y = 5/3 con familias completas, front-a-19). Si la línea de Wilson lo quita, las cargas se
  vuelven fraccionarias (R1924). Si se arreglan con una parte oculta, φ_Y pasa a la capa siguiente
  de la red (norma 4) y **k_Y = 17/3**. No hay término medio.
* **Nivel 6 (front-b-41).** Las tres líneas A₂(2) tienen raíces de norma ⅓, igual que las cargas de
  las familias. El vector tipo X tiene entonces la norma de la **materia**: en la lectura de color de
  R2022 aparece el multiplete quiral (3, 2)_{−5/6}, con cargas de bosón X pero como campo de materia.
  No hace falta ningún grupo GUT, k_Y/k₂ = 5/3 sale gratis y las cargas son enteras por la trialidad
  compartida. *(Idea por comprobar: identificar ese multiplete con r_X en la red de front-b-41.)*
* **Moraleja.** El 5/3 y las cargas enteras van juntos con el bosón X, en una de dos formas: como
  bosón gauge (nivel 1: hace falta SU(5) y en nivel 1 no se puede romper sin adjunto) o como materia
  (nivel alto: k_Y/k₂ = 5/3 sin GUT, pero α_cuerda ≈ 0,25). Romper el GUT en nivel 1 y quedarse con
  cargas enteras cuesta 4 en k_Y, y eso rompe los acoplamientos.
* **El ℤ₃ que comparten.** En los dos casos la fracción ⅓ de la carga va atada a un ℤ₃: aquí el de
  la línea de Wilson (φ·A ≡ ⅓, y la raíz oculta lo compensa con ⅔); en front-b-41 el número de
  sector módulo 3 (Q ≡ 2k/3). En la lectura de nivel 6, la trialidad de color *es* el número de
  sector, y por eso no hace falta pagar nada.

## 9. Callejones (avisados pronto)

* **MODEL_A no puede dar tres familias con ninguna Y** (índice −1). Su mínimo anomalía-libre,
  41/3, es además el peor de la muestra.
* **11/3 o cualquier k_Y entre 5/3 y 17/3 con cargas enteras y MS exacto: imposible** (R2061).
* La variante «y5» (y_h puede usar X y las direcciones rotas de SU(6)) no baja ningún mínimo sin
  la condición de anomalía (17/3 siempre). Con ella a veces ayuda: MODEL_A pasa de 41/3 a 29/3 y
  L11 (solo estados sin color) de 29/3 a 17/3. Nunca baja de 17/3, como dice R2061.
* Pedir cargas enteras solo a los estados sin masa no ayuda: en los 13 modelos el mínimo coincide
  con el de toda la red.

## 10. Siguiente paso concreto

1. **Clasificar las líneas con índice 3** entre las 915 (A, torsión) de R1923 (el índice necesita
   el motor exacto, un minuto por modelo; un filtro previo barato sería el índice en el sector sin
   torcer). Para cada una: Y mínima (17/3 es el suelo), familias exactas y estados vectoriales.
2. **Acoplamientos con el espectro propio de MODEL_B.** ¿Bastan sus pares vectoriales ligeros (d^c,
   L, e^c) con superpartículas para llevar 17/3 a 0,231? R1865 decía que 17/3 pide dos pares Q, y
   MODEL_B no tiene Q vectoriales: probablemente no.
3. **Comprobar la consecuencia de R2061 en front-a-19:** buscar con `lattice_hypercharge` el estado
   sin color de carga fraccionaria de las lecturas de k_Y = 11/3.
4. **Nivel alto en el frente A.** La moraleja de R2066 dice que el 5/3 sin GUT y con cargas enteras
   vive en nivel > 1. La ruta natural es el frente B (front-b-41) con un color de verdad.

## Referencias

* A. N. Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B237 (1990) 363
  (de memoria).
* X.-G. Wen, E. Witten, *Electric and magnetic charges in superstring models*, Nucl. Phys. B261
  (1985) 651 (de memoria).
* L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B187 (1987) 25
  (de memoria).
* A. K. Lenstra, H. W. Lenstra, L. Lovász, *Factoring polynomials with rational coefficients*,
  Math. Ann. 261 (1982) 515 (LLL); U. Fincke, M. Pohst, Math. Comp. 44 (1985) 463 (enumeración).

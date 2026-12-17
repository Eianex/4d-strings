# R1130–R1137 · Frente A-4: el modelo (6A | Z6-II) en la red de Niemeier A₅⁴D₄, calculado entero

Registros R1130–R1137 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_a4.py`](../src/strings4d/front_a4.py), que usa el motor de
[`front_a3.py`](../src/strings4d/front_a3.py). Pruebas: [`tests/test_front_a4.py`](../tests/test_front_a4.py);
las rápidas tardan unos 15 s, y los espectros completos (unos 45 s cada uno) necesitan
`STRINGS4D_SLOW=1`. Lean: [`lean/FourDStrings/FrontA4.lean`](../lean/FourDStrings/FrontA4.lean), sin
`sorry`. Continúa [front-a-3.md](front-a-3.md) y responde a su §7.

## La idea en un párrafo

En Leech, el modelo (6A | Z6-II) era consistente y quiral, pero no tenía color: Leech no tiene
raíces. Elegimos la red de Niemeier **por un principio** y no por un barrido. A₅⁴D₄ es la red umbral
de lambencia 6 y contiene un elemento de su grupo de Weyl con la forma exacta de 6A,
1²2²3²6² ([front-b-2.md](front-b-2.md) R1213): dos 6-ciclos, dos 3-ciclos, dos 2-ciclos y la
identidad en D₄. La clave es que ese elemento es **interior**. Dentro de la teoría de cuerdas es lo
mismo que un simple **desplazamiento** de fase, exp(2πi V·p), que no gira ningún bosón. Eso
convierte un cálculo difícil (un giro asimétrico con fases de levantamiento delicadas) en uno
exacto. También permite **clasificar todos los levantamientos consistentes del elemento: salen solo
tres clases**, según el grupo gauge que sobrevive. Calculamos las tres con el motor exacto. Las tres
son consistentes (invariancia modular completa, N = 1, sin taquiones, anomalías canceladas). La que
conserva color tiene grupo **SU(3) × SU(3) × SU(2) × U(1)¹⁷**, que contiene el del Modelo Estándar.
Pero su color es **vectorial**: no hay tripletes quirales. La materia quiral cargada son 6 dobletes de
SU(2) = **3 × (un par de cargas opuestas)**, en el sector ⅓. Como control cruzado repasamos el perfil
«de color» que ya estaba en el repositorio. Allí el color sí es quiral y vive en el sector ⅓, y el
isospín en el ½, pero **ningún estado lleva color e isospín a la vez**. Tampoco hay quarks (3, 2), ni
familias del Modelo Estándar, ni un k_Y. Además, **el número de puntos fijos D₁ depende del marco**
(1 en el marco del desplazamiento, 6 en el del giro). Así que el «3 = D₁» de Leech no es un invariante
cuando hay raíces, aunque D = 4 sobrevive intacto.

| Registro | Contenido | Confianza |
|---|---|---|
| R1130 | Los levantamientos de orden 6 y con niveles ajustados del elemento de Weyl 6A de A₅⁴D₄ forman exactamente 3 clases: U(1)²², SU(2)³ × U(1)¹⁹ y SU(3)² × SU(2) × U(1)¹⁷ | comprobado con código (enumeración exacta) y en Lean (lemas de residuos) |
| R1131 | Marco del desplazamiento: invariancia modular completa (cierre de las 36 Z(a, b), defecto 2·10⁻¹⁵); el control sin niveles ajustados falla | comprobado con código |
| R1132 | Clase con color: N = 1, sin taquiones, 36 bosones gauge = SU(3)² × SU(2) × U(1)¹⁷, ninguno de sectores torcidos; anomalías nulas sin U(1) anómalo | comprobado con código |
| R1133 | Su materia: color solo en el sector sin torcer y vectorial; índice neto = 126 singletes + 6 dobletes (3 × par de cargas opuestas, sector ⅓); el sector ½ da 8 dobletes vectoriales | comprobado con código |
| R1134 | Las otras dos clases: N = 1, sin taquiones; un U(1) anómalo que cumple exactamente la relación universal de Green–Schwarz | comprobado con código |
| R1135 | Control cruzado con el perfil de color del repositorio: color quiral en el sector ⅓, dobletes en el ½, pero ningún (3, 2) | comprobado con código |
| R1136 | D₁ no es invariante: (D₁, D₂, D₃) = (1, 1, 2) con desplazamiento y (6, 3, 4) con giro para el mismo elemento; D = 4 sobrevive | código + literatura; la equivalencia entre marcos es literatura, no comprobada aquí con el motor |
| R1137 | Veredicto y siguiente paso | argumento físico |

## 1. Lo básico: giro, desplazamiento y por qué son lo mismo aquí

**El modelo.** Una cuerda heterótica tiene 24 bosones transversales que se mueven hacia la izquierda
y 8 hacia la derecha. Aquí:

* dos de los 24 de la izquierda se hacen grandes: son las 2 direcciones transversales de nuestro
  espacio-tiempo de 4 dimensiones (D − 2 = 2);
* los otros 22 viven en la red de Niemeier N(A₅⁴D₄), cortada perpendicularmente a un plano F;
* a la derecha hay 6 bosones internos en la red A₂ ⊕ D₄, girados por Z6-II con ángulos ⅙, ⅓ y ½, el
  mismo lado derecho que en Leech ([leech-spacetime-plane.md](leech-spacetime-plane.md));
* el plano F está dentro del D₄ y corta la red en A₂(2), con matriz de Gram [[4, −2], [−2, 4]]
  ([niemeier-a5d4-z6ii.md](niemeier-a5d4-z6ii.md)).

**Qué es una raíz y qué hace.** A₅ es la red de vectores de ℤ⁶ cuyas coordenadas suman cero. Sus
vectores de longitud al cuadrado 2, como (1, −1, 0, 0, 0, 0), son las **raíces**. Cada raíz da un
bosón gauge sin masa. Las 30 raíces de A₅ y los 5 bosones de Cartan dan los 35 bosones de SU(6). Leech
no tiene raíces, y por eso allí solo había U(1)⁶. A₅⁴D₄ tiene 4 × 30 + 24 raíces.

**El elemento de Weyl.** Una reflexión en una raíz es una simetría de la red. Los productos de
reflexiones forman el grupo de Weyl. En A₅, una permutación de las 6 coordenadas es un elemento de
Weyl. El elemento de front-b-2 permuta así:

* un 6-ciclo en las copias 1 y 2 de A₅;
* dos 3-ciclos en la copia 3;
* dos 2-ciclos en la copia 4 (y deja quietas sus otras 2 coordenadas);
* nada en D₄.

Sobre los 24 bosones tiene autovalores con la «forma» 1²2²3²6², la misma que 6A en Leech.

**Por qué un giro de Weyl es un desplazamiento disfrazado.** Una reflexión se escribe como la
exponencial de una corriente de raíz, igual que una rotación en el espacio se escribe como e^{iθJ}.
Por eso todo elemento de Weyl es un automorfismo **interior** del álgebra de corrientes. Todo
automorfismo interior de orden finito es conjugado a exp(2πi V·p₀): una simple fase sobre cada estado
de momento p, con un vector V del toro de Cartan *(literatura: Kac, cap. 8; resumen en Reeder 2010)*.
Para un n-ciclo en A_{n−1} el V es ρ/n (Kostant), con ρ = (n−1, n−3, …, 1−n)/2. Por ejemplo, para el
6-ciclo: ρ/6 = (5, 3, 1, −1, −3, −5)/12. En doceavos:

| bloque | ciclos | V de Kostant (×12) |
|---|---|---|
| A₅ (1 y 2) | 6 | (5, 3, 1, −1, −3, −5) |
| A₅ (3) | 3 + 3 | (4, 0, −4, 4, 0, −4) |
| A₅ (4) | 2 + 2 + 1 + 1 | (3, −3, 3, −3, 0, 0) |
| D₄ | identidad | 0 |

**El levantamiento no es único.** Para actuar sobre la cuerda, el elemento de la red debe
«levantarse» a los estados. Los levantamientos posibles difieren en una fase extra exp(2πi μ·p), con
μ en las direcciones que el elemento deja fijas y perpendicular a F. Así que V = V_Kostant + μ. El
levantamiento «estándar» tiene aquí **orden 12, no 6**: p·g³p es impar para algún p de la red
(`standard_lift_order_twelve`). Sin un μ adecuado, el modelo ni siquiera es un orbifold ℤ₆.

## 2. R1130: solo hay tres levantamientos consistentes

Un desplazamiento V define un orbifold ℤ₆ consistente con el giro derecho si se cumplen dos
condiciones:

1. **orden 6:** 6V está en la red izquierda L = N ∩ F⊥, así que exp(2πi V·p)⁶ = 1;
2. **niveles ajustados:** V² ∈ ℤ/3. Así la diferencia entre la energía izquierda y la derecha en cada
   sector torcido es la que exige la simetría τ → τ + 1. El giro Z6-II derecho ya está ajustado por sí
   solo: con V = 0 el cierre modular sale exacto (R1131).

Recorremos todos los μ posibles: 6 parámetros, cada uno módulo 12 (sumar 12/12 es sumar un vector de
la red, que no cambia nada). La condición 1 obliga a que todas las entradas de V sean impares en
doceavos. Así 6V cae en la clase de pegado (3, 3, 3, 3; 0, 0), que pertenece al código de A₅⁴D₄. De
los 46 656 μ con esa paridad, un cuarto (11 664) cumple la condición 2. Se reparten así:

| clase | grupo gauge | levantamientos | ejemplo de norma mínima (×12) | V² |
|---|---|---|---|---|
| I | U(1)²² | 5184 | bloque 4: (3, −3, 5, −1, 1, −5); D₄: (0, 0, 2, −2) | 2 |
| II | SU(2)² [bloque 4] × SU(2) [D₄] × U(1)¹⁹ | 5184 | bloque 4: (3, −3, 5, −1, 3, −7); D₄: (0, 2, 2, −4) | 7/3 |
| III | **SU(3)² × U(1)** [bloque 4] **× SU(2)** [D₄] × U(1)¹⁶ | 1296 | bloque 4: (3, −3, 3, −3, 3, −3); D₄: (0, 2, 2, −4) | 2 |

(Bloques 1 y 2: siempre ρ/6. Bloque 3: siempre ρ/6 permutado, (5, 1, −3, 3, −1, −5).)

**Por qué solo estas** *(Lean: `block3_always_abelian`, `block4_su3_pair`)*.

* Una raíz e_i − e_j sobrevive si V_i ≡ V_j (mód 12 en doceavos).
* En los bloques 1 y 2, ρ/6 tiene sus seis entradas distintas: siempre U(1)⁵.
* En el bloque de los dos 3-ciclos, las entradas (4+t, t, t−4, 4−t, −t, −4−t) con t impar son
  **siempre** distintas módulo 12: ese bloque nunca da grupo no abeliano.
* El color solo puede venir del bloque de los 2-ciclos o del trozo A₂ de D₄ perpendicular a F. En el
  bloque 4, tres entradas iguales fuerzan el patrón (x, y, x, y, x, y): dos SU(3) a la vez.

*Comprobado con código: `test_r1130_lift_classes`.* Importante: la tabla clasifica por grupo gauge;
dentro de una clase puede haber levantamientos no equivalentes. De la clase III calculamos dos
representantes distintos (D₄: (0, 2, 2, −4) y (0, 0, 6, −6)), y sus espectros coinciden estado por
estado en todas las cuentas de la tabla de R1132.

## 3. R1131: invariancia modular completa

En el marco del desplazamiento, la entrada del motor de front-a-3 es exacta:

* la red Γ de signatura (22, 6);
* la identidad a la izquierda;
* el giro θ a la derecha;
* la traslación h = V.

No hay fases de levantamiento que suponer: la fase de cada estado es exactamente e^{2πi b V·p}. Las
36 funciones Z(gᵃ, gᵇ) cierran bajo τ → τ + 1 y τ → −1/τ con un defecto de 2·10⁻¹⁵, en las tres
clases y en el perfil de color. *Control negativo:* V = (ρ/6)³ ⊕ (3, −3, 3, −3, 1, −1)/12 tiene orden
6 pero V² = 31/18 ∉ ℤ/3, y falla el cierre (defecto 2). *(Comprobado con código.)*

Las redes invariantes tienen |det| = 12, 9, 4 para g, g², g³. Las degeneraciones de
Narain–Sarmadi–Vafa son D_k² = det′(1 − θ^k)/|det|, donde det′ es el producto de (1 − autovalor) sobre
las direcciones que se mueven. Salen D = (1, 1, 2): 12/12 = 1, 9/9 = 1, 16/4 = 4.

## 4. R1132–R1133: la clase con color

*(Comprobado con código: `test_r1132_r1133_colour_keeping_lift`.)*

* **N = 1:** 22 gauginos de Cartan para 22 bosones de Cartan. **Ningún taquión** en los seis
  sectores.
* **Grupo gauge:** 36 bosones = 8 + 8 + 3 + 17, es decir **SU(3)_c × SU(3)′ × SU(2) × U(1)¹⁷**, todos
  del sector sin torcer. El giro derecho nunca es trivial en un sector torcido, así que de ahí no
  salen vectores. Los niveles son k = 1: las raíces tienen norma 2.
* **Anomalías:** comprobamos todas las trazas cúbicas y lineales sobre el Cartan completo de rango 22
  con aritmética exacta. Son nulas: no hay U(1) anómalo.

Fermiones de helicidad +½ por sector, en representaciones de SU(3)_c × SU(3)′ × SU(2):

| sector | contenido | quiral neto |
|---|---|---|
| sin torcer | 8 gluinos de cada SU(3), 3 de SU(2), (3, 3̄, 1) + (3̄, 3, 1), 2 dobletes, 71 singletes | colores vectoriales |
| ⅙ (g; g⁵ es su conjugado CPT) | 48 singletes | singletes |
| ⅓ (g², g⁴) | 6 dobletes + 18 singletes; 24 singletes | **6 dobletes** + singletes |
| ½ (g³) | 8 dobletes | 0 (se emparejan dentro del sector) |
| **total neto** | | **126 singletes + 6 dobletes** |

Antes de masas hay 112 + 30 + 16 + 24 + 48 = 230 fermiones de helicidad +½; 138 son netos.

**Los 6 dobletes son 3 × 2.** Los seis dobletes netos tienen el mismo patrón de cargas en las
direcciones de A₅, permutado cíclicamente por un ℤ₃: (⅓, 0, −⅓) → (0, −⅓, ⅓) → (−⅓, ⅓, 0) en cada
bloque. Además vienen en pares con carga opuesta bajo el U(1) que acompaña al SU(2) dentro del A₂ de
D₄. Ese U(1) es el que queda de romper SU(3) → SU(2) × U(1) en el trozo de D₄. Así que son **tres
copias de un par de dobletes de carga opuesta**, una estructura que recuerda a los dos dobletes de
Higgs del Modelo Estándar supersimétrico, H_u y H_d. Sospechamos que el 3 coincide con la
degeneración D₂ = 3 del sector ⅓ en el marco del giro (R1136), y que en el marco del desplazamiento
aparece como tres momentos distintos. *(Las cargas, comprobadas con código; la lectura «tipo Higgs»
y la identificación con D₂ son ideas por comprobar.)*

**Respuesta a las preguntas del encargo, para esta clase:**

* ¿Los sectores ⅓ llevan color? **No.** Llevan **isospín**: los 6 dobletes quirales.
* ¿El sector ½ lleva isospín? **Sí, pero vectorial:** 8 dobletes emparejados.
* ¿Aparece SU(3) × SU(2) × U(1)? **Sí, como grupo gauge**, con extras (otro SU(3) y 16 U(1) más).
* ¿3 familias? **No de quarks y leptones:** no hay tripletes quirales. Sí aparece un 3 en los dobletes.
* ¿Un k_Y? **No se fija:** sin materia coloreada quiral no hay forma de asignar la hipercarga a
  quarks.

## 5. R1134: las clases sin color

*(Comprobado con código: `test_r1134_abelian_and_su2_lifts`.)*

* **Clase I (U(1)²²):** N = 1, sin taquiones, 158 estados quirales netos.
* **Clase II (SU(2)³ × U(1)¹⁹):** N = 1, sin taquiones, 170 netos.
* **Las dos tienen un U(1) anómalo**, con Tr Q ≠ 0, y cumplen **exactamente** la relación universal
  de Green–Schwarz de la cuerda heterótica: para el vector l = Tr p de las cargas,
  Tr (p·x)(p·y)(p·z) = [(x·y)(l·z) + (y·z)(l·x) + (z·x)(l·y)]/12, en las 2024 componentes. La relación
  sale de la normalización k = 2y² para un U(1) de carga p·y (Kobayashi–Nakano, hep-th/9612066). Es
  un control fuerte del motor: no se puede cumplir por casualidad.

## 6. R1135: control cruzado con el perfil de color del repositorio

[niemeier-a5d4-z6ii.md](niemeier-a5d4-z6ii.md) estudió otro elemento con forma 6A:
(6)(6)(3,2,1)(3,2,1) con identidad en D₄, en su descripción de fase V = (s, s, c, c; d)/12. Allí:

* s es ρ/6 reordenado;
* c = (1, 5, −3, 1, −5, 1);
* d = (0, 4, −2, −2);
* V² = 2.

Aquella nota usaba una tolerancia de 10⁻⁷ y no comprobaba la invariancia modular completa. El motor
exacto da:

* cierre a 3·10⁻¹⁵;
* N = 1, sin taquiones;
* grupo **SU(3) × SU(3) × SU(2) × U(1)¹⁷**, con los dos SU(3) en bloques distintos;
* un U(1) anómalo que cumple Green–Schwarz;
* índice neto: 126 singletes + 10 dobletes + **2 tripletes y 2 antitripletes de cada SU(3)**.

Cada SU(3) tiene un triplete y un antitriplete en el sector ⅓ y el resto en el sin torcer. El sector ½
da 16 dobletes, 8 de ellos netos. *(Comprobado con código: `test_r1135_colour_profile_cross_check`.)*
Confirma, con un método independiente, lo que la nota afirmaba: hay color quiral, y el sector de orden
seis solo da singletes.

Aquí sí se cumple el patrón «⅓ ↔ color, ½ ↔ isospín»: tripletes en el sector ⅓ y dobletes en el ½. El
reparto de 2 tripletes y 2 antitripletes por cada SU(3) es el de una familia del Modelo Estándar
(Q aporta dos tripletes, u^c y d^c dos antitripletes). **Pero ningún estado lleva color e isospín a la
vez:** no hay (3, 2). Los tripletes son singletes de SU(2), así que no hay dobletes de quarks y no es
una familia. *(Comprobado con código; la lectura en términos de familias es un argumento físico.)*

## 7. R1136: qué pasa con «D − 2 = hebras fijas» y con «3 = D₁»

*(Las cuentas de D, comprobadas con código y en Lean, `nsv_frames`; la equivalencia entre marcos es
literatura.)*

El mismo automorfismo admite dos descripciones:

* **marco del giro:** el elemento de Weyl rota 16 de los 22 bosones internos y deja 6 fijos (más los
  2 del espacio-tiempo: las 8 «hebras fijas» de 1²2²3²6²);
* **marco del desplazamiento:** no rota ninguno; los 22 quedan fijos y solo hay fases.

Las degeneraciones de puntos fijos son:

| | D₁ | D₂ | D₃ |
|---|---|---|---|
| giro, elemento de front-b-2 (det 432, 729, 256) | 6 | 3 | 4 |
| giro, perfil de color (det 3888, 6561, 256) | 2 | 1 | 4 |
| desplazamiento, ambos | 1 | 1 | 2 |

Lo que se conserva es el espectro físico, no D₁ ni el número de hebras fijas. En Leech no hay
corrientes no abelianas que mezclen los dos marcos, así que allí 3 = D₁ era canónico. Con raíces deja
de serlo. Que el 3 de los pares de dobletes de §4 sea D₂ = 3 en un marco y tres momentos en el otro es
una idea por comprobar.

**¿Sobrevive D = 4?** **Sí.** Las 2 dimensiones transversales son el plano F, que el elemento deja
fijo en cualquier marco (el desplazamiento V es perpendicular a F por construcción). Por el otro
lado, el giro Z6-II derecho no tiene direcciones fijas en el sector ⅙, así que nada más se hace
grande. La regla correcta es «D − 2 = dimensión del plano fijo que se descompacta», que es una
elección consistente, no un recuento invariante de hebras. *(Argumento físico.)*

**Lo que no hemos podido comprobar.** En el marco del giro, el motor supone fases de levantamiento
triviales sobre las redes fijas de g² y g³. Para este elemento eso es falso, porque su levantamiento
estándar tiene orden 12. Con μ = 0 el cierre falla (defecto 31), y con el μ de la clase III también
(defecto 1,5). Hacer que el motor acepte el carácter de signo del levantamiento (Bakalov–Kac,
math/0402315) daría una comprobación directa, estado por estado, de la equivalencia entre marcos.
Queda abierto. *(Comprobado con código: `test_r1136_rotation_frame_needs_lift_phases`.)*

## 8. R1137: qué significa

* **Prometedor.** Elegir la red por un principio (el elemento umbral con forma exacta de 6A) y usar
  que es interior reduce el problema a una lista finita y exhaustiva: **solo tres modelos
  consistentes**, todos calculados enteros, todos N = 1 y estables. Uno contiene SU(3) × SU(2) × U(1)
  sin anomalías. Por primera vez en este frente, el sector ⅓ lleva carga no abeliana. Los «3» de la
  materia quiral siguen apareciendo, ahora como 3 pares de dobletes.
* **No prometedor.** Ningún modelo de esta familia da quarks: falta el (3, 2). La razón es geométrica.
  El color sale de un bloque A₅, y el isospín del A₂ de D₄ junto al plano del espacio-tiempo. Son
  trozos ortogonales de la red, y ningún estado sin masa toca los dos a la vez. En la clase III además
  el color es vectorial.
* **Callejón señalado pronto.** Con el elemento de front-b-2 y el plano en D₄, la pregunta «¿familias
  del Modelo Estándar?» tiene respuesta negativa cerrada: hemos visto las tres clases. No hace falta
  barrer más μ.

## 9. Siguiente paso concreto

El (3, 2) necesita que **color e isospín vivan en el mismo bloque**, por ejemplo SU(3) × SU(2) ⊂ SU(6)
dentro de un A₅. Eso exige un V con el reparto 3 + 2 + 1 de entradas iguales en un mismo bloque, que
es el «elemento del Modelo Estándar» de front-b-2 R1211 (repartos 3 + 3 y 4 + 2). Con el elemento de
front-b-2 eso es imposible: el bloque 4 solo admite 3 + 3, y el bloque 3 nada (R1130). Dos opciones
principiadas:

1. **el otro plano** (el A₂ diagonal sobre las ternas fijas de los bloques 3 y 4,
   [niemeier-a5d4-z6ii.md](niemeier-a5d4-z6ii.md)), que deja el D₄ entero (SO(8)) del lado izquierdo;
2. **el perfil (6)(6)(3,2,1)(3,2,1)**, clasificando sus levantamientos como en R1130 y buscando el
   reparto 3 + 2 + 1 dentro de un solo bloque.

Las dos son una enumeración finita de μ más un cálculo de 45 s por clase.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (ya comprobada en front-a-3).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge 1990, cap. 8 (automorfismos de
  orden finito; coordenadas de Kac). No releído; el enunciado que usamos, que un automorfismo interior
  de orden finito es conjugado a exp(2πi ad h), está resumido en M. Reeder, *Torsion automorphisms of
  simple Lie algebras*, L'Enseignement Math. 56 (2010) 3–47 (existencia comprobada en ems.press).
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple Lie
  group*, Amer. J. Math. 81 (1959) 973 (el elemento ρ/h conjugado al de Coxeter; cita de memoria, no
  releído).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315
  (levantamientos de isometrías de red y su orden; existencia y contenido general comprobados).
* T. Kobayashi, H. Nakano, *"Anomalous" U(1) symmetry in orbifold string models*, Nucl. Phys. B 496
  (1997) 103, arXiv:hep-th/9612066 (relaciones universales de Green–Schwarz; comprobada).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16 (la red A₅⁴D₄;
  citada en niemeier-a5d4-z6ii.md).

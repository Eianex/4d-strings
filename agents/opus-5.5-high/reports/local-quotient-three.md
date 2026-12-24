# Tres familias por un cociente de orden 3 o por puntos fijos equivalentes

Tarea `quotient-three`, opus-5.5-high (Opus 5.6), 23 y 24 de diciembre de 2026.

«Parte» es el modelo de partida. θ es el giro de orden 6 y h su desplazamiento. s es el desplazamiento de orden 3 que
se añade. I es la red que θ deja fija y N su complemento ortogonal. D_k es el número de puntos fijos de θᵏ. «Lectura» es
una elección de color, débil e hipercarga dentro del grupo. «Marco» es la forma de escribir el mismo giro de la izquierda
como rotación más desplazamiento.

## 1. Resultado

1. **Con dos bloques E₆ intercambiados, ningún desplazamiento de orden 3 mueve los puntos fijos.** Vale para Z6-I y para
   Z6-II, y para cualquier red par autodual, no solo las nuestras. El número de puntos fijos de θ es siempre una potencia
   de 2. Un cociente así solo separa cargas; no identifica familias. *Symbolic.*
2. **Hay cocientes de orden 3 que sí mueven puntos fijos, y abren clases nuevas.** En ese marco rotan un A₂ en vez de
   trasladar. Muchos devuelven la clase de rango 14 que ya tiene `z6i-class`. Los marcos E4B y E4A dan además **seis redes de
   rango 12 y cinco de rango 10**, dos de ellas con tres puntos fijos de verdad (D₁ = 3). Tienen sitio para color, débil y
   F² = 4. He recorrido todos sus desplazamientos, 723 clases: **fuera de SU(5) salen 0, 2, 4 u 8 familias, nunca tres**.
   *Numerical: cuenta de vectores en las 723; motor exacto en 60 de ellas, con diferencia cero.*
3. **Sí hay una multiplicidad 3 exacta, solo en Z6-I**: el sector sin torcer y θ² dan los Q, uᶜ, dᶜ y L siempre de
   tres en tres, con la misma carga. En cada caso los tres se reparten 2 + 1 bajo θ, no como un triplete. *Symbolic.*
4. **Hay un modelo explícito con tres familias netas que salen así, sin exóticos netos.** Pero el grupo es SU(5) entero y
   no hay adjunta que lo rompa. **No es el Modelo Estándar.** *Numerical, dos métodos.*
5. **Con SU(3) × SU(2) separado de SU(5) no he encontrado tres.** En una muestra de 8000 cocientes salen 0, 2, 4, 6 u 8.
   *Es una muestra, no una prohibición.*
6. **La vía «nueve entre tres» está cerrada desde los modelos sin desplazamiento extra**: ninguno tiene nueve familias.

## 2. Criterio de aceptación (fijado antes de calcular, commit ea8565bb)

1. **Criterio exacto con demostración.** Para una red par autodual Γ de signatura (22, 6), un giro θ de orden 6 y un
   desplazamiento s de orden 3 (asimétrico o no, con fases en los sectores torcidos): cuándo s conmuta con θ, cuándo
   mueve los puntos fijos sin dejar ninguno, y cuándo el índice del cociente es exactamente un tercio del de partida.
2. **Prueba en al menos cinco modelos guardados de Z6-I**, con dos métodos: (i) la predicción, que solo usa las cargas
   del modelo de partida y los sectores nuevos; (ii) el espectro completo del cociente con el motor modular exacto. La
   diferencia admitida es cero, multiplete a multiplete. El criterio cuenta como probado si acierta tanto en casos
   donde predice «un tercio exacto» como en casos donde predice que no lo es.
3. **Controles positivos**: el criterio tiene que dar «sí» en un caso conocido donde el cociente libre existe.
4. **Final**: o un modelo explícito con tres familias netas, anomalías y Green–Schwarz comprobados y lista de exóticos,
   o un enunciado de imposibilidad con todas sus hipótesis nombradas. Un enunciado que solo cubra la muestra no vale
   como imposibilidad; se dirá aparte.

| punto | ¿cumplido? |
|---|---|
| 1 | sí, sección 3 |
| 2 | sí: 10 cocientes de 7 modelos guardados, diferencia 0 carga a carga. Dos son «un tercio exacto» en las cinco especies |
| 3 | sí a nivel de red: toros simétricos Z3 y Z6-II y giro 6A en N(D₄⁶). No he calculado el espectro de esos cocientes |
| 4 | sí en la letra: imposibilidad para las traslaciones (sección 4) y un modelo con tres familias, pero de SU(5) (sección 6) |

El punto 4 no pedía que el grupo fuera el del Modelo Estándar. Debió pedirlo. Con esa exigencia, no hay modelo.

## 3. El criterio

Sea Γ cualquier red par autodual, 3s ∈ Γ y H = N/(1 − θ)Γ. El grupo H es la torsión de Γ/(θ − 1)Γ y tiene D₁² elementos:
D₁² · det N = det(1 − θ sobre N).

**(a) Conmutar.** s conmuta con θ si (1 − θ)s ∈ Γ. Módulo Γ, esos s son los invariantes de Γ/3Γ, y

0 → I/3I → (Γ/3Γ)^θ → H[3] → 0.

Es decir: cada s es un desplazamiento gauge puro (s ∈ I/3), salvo una clase en la parte de orden 3 de H.

**(b) Mover los puntos fijos.** En el sector θ, trasladar por s equivale a actuar con el operador de red V_q, q = (1 − θ)s.
Los puntos fijos forman la representación irreducible del grupo de Heisenberg de H, y ahí V_q tiene traza cero salvo si
q ∈ (1 − θ)Γ. Así que **s actúa sin puntos fijos si y solo si su clase en H no es cero**, y hace falta que 3 divida a D₁.

**(c) Que el número de puntos baje a un tercio.** Hace falta además que s·I no sea entero. Entonces det I se multiplica por
9 y D₁ se divide por 3. Si s·I es entero, el cociente tiene los mismos puntos que el de partida: es un toro más pequeño
con el mismo giro. Una traslación pura nunca divide las familias.

**(d) Consistencia.** Algún vector de s + Γ tiene norma par, y **6 h·s es entero**. Lo segundo no se ve en el índice: sin
ello la cuenta de red da enteros y el motor exacto falla. Se me pasó en la primera versión y lo descubrió el motor.

**(e) El índice.** Para cada representación R, con χ(R) la traza de s sobre los estados quirales netos del modelo de
partida y n₁, n₂ los números netos de los dos sectores nuevos,

índice′(R) = [índice(R) + 2 Re χ(R)]/3 + n₁(R) + n₂(R).

**Es un tercio exacto si y solo si 2 Re χ/3 + n₁ + n₂ = 0.** Las fases discretas son las tres elecciones h + t, con t ∈ I y
t·s = 1/3, 2/3 o 0 módulo 1.

*Estado: (a), (c) y (e), symbolic. (b) usa la estructura de Heisenberg de los puntos fijos, que es estándar; no he vuelto a
abrir la referencia. Nada de esto está en Lean.*

## 4. Por qué no hay cociente libre en nuestras redes

Con el intercambio, θ² = 1 a la izquierda y θ tiene allí ocho signos −1. Entonces:

| | det(1 − θ) en N | D₁ | θ² | D₂ |
|---|---:|---|---:|---|
| Z6-I | 2⁸ · 3 = 768 | 1, 2, 4, 8 o 16 | 27 | 1 o 3 |
| Z6-II | 2⁸ · 12 = 3072 | potencia de 2 | 9 | 1 |

9 no divide a 768 ni a 3072, así que 3 no divide a D₁, H[3] = 0 y **todo s de orden 3 es un desplazamiento gauge**. Además
no cambia D₁.

**Imposibilidad, con sus hipótesis:**

1. Γ es par, autodual, de signatura (22, 6).
2. θ es una rotación con ocho −1 a la izquierda y el resto fijo, y Z6-I o Z6-II a la derecha, más un desplazamiento h ∈ I ⊗ ℚ.
3. El elemento extra es una traslación de orden 3 **en ese mismo marco**, con cualquier fase discreta.

Entonces el cociente no identifica puntos fijos. *Symbolic. Comprobado con la forma de Smith en las 4 redes de base y en
las 13 redes de los cocientes de orden 2 guardados; los tres controles sí tienen H[3] ≠ 0.*

**La hipótesis 3 es la que importa.** `sixa-exchange` me avisó con razón: los mismos modelos, escritos con una rotación
6A, tienen D₁ = 3. D₁ depende del marco. Las traslaciones de orden 3 de ese otro marco rotan un A₂ en el nuestro, y no
conmutan dentro de un toro común. Las he recorrido (sección 5).

## 5. Los cocientes que sí mueven puntos

Para las clases de `sixa-exchange` recorro todos los s de orden 3 con clase distinta de cero en H, módulo Γ y signo. Pido lo
mínimo: A₂ de nivel 2, SU(2) de nivel 2 ortogonal y F de la red con F² = 4 en la posición buena. No depende de h.

| marco | desplazamientos válidos | rango 14 | otro rango | ¿cabe color, débil y F² = 4? |
|---|---:|---:|---|---|
| E1 | 972 | 243 | 8: 729 | rango 8: nunca |
| E2 | 972 | 972 | | sí |
| E3B | 972 | 270 | 6: 702 | rango 6: nunca |
| E4A | 972 | 243 | **10**: 729 | rango 10: en 675 |
| E4B | 972 | 243 | **12**: 729 | rango 12: en los 729 |
| E3A | **no cubierto** | | | sin calcular |

* **Rango 14, siempre con det 768**: es otra vez el intercambio puro. Está dentro de la clase (I′, h) de `z6i-class`, que
  recorrió 81 974 desplazamientos sin encontrar tres familias fuera de SU(5).
* **Rangos 12 y 10**: son nuevos. No están entre las redes de `z6i-class`, que tienen rango 14.
* Donde det I pasa de 432 a 3888, D₁ pasa de 3 a 1. Es el criterio (c) en acción.
* **No cubre el marco E3A**: tiene muchos más desplazamientos y lo dejé fuera por tiempo. Tampoco cubre desplazamientos extra de
  orden 2 además del de orden 3, ni elementos que roten planos de la derecha.

### Las clases de rango 12 y 10

En la red principal de rango 12 las raíces de la izquierda son E₆³. θ intercambia dos E₆ y gira por 1/6 y 1/3 cuatro
direcciones **sin raíces**. Por eso ese giro no se puede cambiar por un desplazamiento, y D₁ = 3 no es un efecto del marco. La red fija es
E₆ de nivel 1 más E₆ de nivel 2, con det 64. D₁, D₂ y D₃ valen 3, 9 y 2. Las otras cinco redes son cocientes gauge de orden 3 de
esta: det 576, y D₁, D₂ = 1, 3.

La de rango 10 es parecida, con un tercer E₆ girado: deja fijo un D₄ de nivel 1 y un E₆ de nivel 2.

| red (det I, raíces, raíces fijas) | clases de h | familias completas fuera de SU(5) | dentro de SU(5) |
|---|---:|---|---|
| 64, 216, 72 (D₁ = 3) | 37 | 0, 2 | 0, 1, 2, 4, 5, 6, 7, 8, 10, 12, 16 |
| 576, 216, 72 | 13 | ninguna lectura | 0 |
| 576, 162, 18 | 93 | 0, 4, 8 | 0, 1, 2, 4, 6, 7, 8, 10 |
| 576, 108, 72 | 51 | 0 | ninguna lectura |
| 576, 90, 30 | 137 | 0 | 0, 1, 2, **3** (8 clases), 4, 5 |
| 576, 54, 18 | 354 | 0, 2, 4 | ninguna lectura |
| rango 10: 768, 216, 24 (D₁ = 3) | 5 | ninguna lectura | 0 |
| rango 10: las cuatro de det 6912 | 33 | ninguna lectura | 0 |

* **Tres familias salen otra vez solo con SU(5) entero.**
* **Tres Q netos** sí salen fuera de SU(5), pero sin los demás. En la red con D₁ = 3 son (Q, uᶜ, dᶜ, L, eᶜ) =
  (3, 1, 5, −1, 5) y (3, −1, 7, −5, 7).
* El 3 de los puntos fijos está ahí: θ aporta 3 o 6 estados por carga y θ² aporta 9 por pareja, o 6 y 3. Pero cada especie
  recoge varias cargas y θ³ suma o resta estados sueltos.

**Comprobación.** La cuenta de vectores y el motor exacto dan lo mismo, carga a carga y sector a sector, en 60 clases:
las 37 de la primera red y una muestra de cada una de las otras. En todas ellas N = 1, sin taquiones y Green–Schwarz exacto.
Las demás solo tienen la cuenta. Tres signos de la cuenta se fijaron con el motor en las primeras clases. La lista de 37 sale
igual por dos vías: etiquetas de Kac y órbitas del grupo de Weyl.

*«Todos» quiere decir: todo h con 6h en la red fija y nivel ajustado, para esas once redes. Las once son las que dan E4B y E4A
con un solo desplazamiento de orden 3. Dos redes con los mismos invariantes se toman por iguales.*

## 6. De dónde pueden salir tres iguales

En Z6-I, un vector p del sector sin torcer o de θ² que el intercambio no deja fijo forma pareja con su imagen. Cada
pareja da exactamente 3 estados netos con la misma carga. Un vector fijo da 1 o 2, pero sus etiquetas de color y débil de
nivel 2 son pares, y Q, uᶜ, dᶜ y L tienen alguna impar. Por tanto

**número neto = 3m + t**, con 3m de los sectores 1 y θ², y t de los sectores θ y θ³. *Symbolic, con D₂ = 3; la cuenta es de
estados con el peso máximo de cada especie, así que un sextete también suma en uᶜ y dᶜ. Comprobado en 8000 cocientes.*

* **No es un triplete de simetría.** En θ², θ actúa como −1 sobre las traslaciones de los tres puntos: deja uno y cambia
  los otros dos. Ninguna traslación de orden 3 sobrevive. Los tres se parten en 2 + 1. En el sector sin torcer también:
  dos planos giran 1/6 y el tercero −1/3.
* **Qué hipótesis de R1764 se suelta.** R1764 supone un giro 6A con D₁ = 3 y las tres familias en los tres puntos de θ, sin
  compañeras en otros sectores. Aquí D₁ no es 3; el 3 vive en θ² y en el sector sin torcer, y θ y θ³ también aportan. No lo
  contradice: suelta «D₁ = 3» y «sin compañeras en otros sectores».
* **En Z6-II no existe:** D₂ = 1.

La muestra: clases sin desplazamiento extra divididas por un s al azar, con todas las lecturas sin nada más que familias.

| | familias (3m, t) | modelos |
|---|---|---:|
| fuera de SU(5) | 2 = 3 − 1 | 53 |
| | 2 = 0 + 2 | 1 |
| | 4 = 3 + 1 | 105 |
| | 4 = 6 − 2 | 11 |
| | **6 = 6 + 0** | 1 |
| | 8 = 6 + 2 | 32 |
| dentro de SU(5) | **3 = 3 + 0** | 384 |
| | 3 = 0 + 3 | 4 |
| | otros: 1, 2, 4 a 12, 14, 16, 20 | |

Fuera de SU(5), t casi nunca es cero cuando hay familias. Pero **un caso da 6 = 6 + 0**. Así que t = 0 es posible sin SU(5),
y no hay ninguna regla que prohíba 3 + 0. Solo digo que no ha salido. El modelo de seis familias de `sixa-exchange`, con un
desplazamiento de orden 2, apunta a lo mismo.

### El modelo con tres familias

Caso A, cociente de orden 3 de un modelo con ocho familias. h y s están en [quotient_three.json](../data/quotient_three.json).

| | |
|---|---|
| grupo | **SU(5)₂** × SU(3)₂ × SU(2)₁² × U(1)⁶ |
| familias netas | 3 Q, 3 uᶜ, 3 dᶜ, 3 L, 3 eᶜ; ningún exótico neto |
| Q, uᶜ, eᶜ | los tres del sector sin torcer, con la misma carga oculta |
| dᶜ, L | 9 − 6 en θ², 2 en θ, −2 en θ³ |
| sobrantes con carga | 8 parejas dᶜ y 8 parejas L (8 parejas 5 + 5̄); nada más con carga del Modelo Estándar |
| adjuntas quirales | ninguna |
| otros | N = 1, 314 fermiones de Weyl, sin taquiones, hay un U(1) anómalo |
| Green–Schwarz | se cumple en fracciones exactas, constante 12 |
| motor exacto menos cuenta de red | 0 |

**No vale como Modelo Estándar.** Los singletes no rompen SU(5), no hay adjunta 24, y sin 10̄ no hay otra vía a la vista. En
los otros 388 casos de la muestra con tres familias tampoco hay ninguna adjunta, y el grupo siempre contiene SU(5).

## 7. La prueba del criterio

Los diez cocientes, en el orden (Q, uᶜ, dᶜ, L, eᶜ). El signo global es convención.

| de partida | predicho | motor exacto | ¿un tercio? |
|---|---|---|---|
| B: 9, −3, −21, 33, −21 | 3, −1, −7, 11, −7 | igual | sí, las cinco |
| B: el mismo, otro s | 3, −1, −7, 11, −7 | igual | sí, las cinco |
| A: 6, 2, 3, 6, 3 | −1, −3, 1, −5, 1 | igual | solo eᶜ |
| A: −9, 2, 8, −1, −1 | −3, 3, −9, 9, −9 | igual | solo Q |
| B: −8, −4, 9, −24, 9 | −4, −4, 3, −12, 3 | igual | solo eᶜ; dᶜ por cancelación |
| A: 0, 0, 7, −8, 7 | −1, 1, −3, 3, −3 | igual | no |
| A: el mismo, otro s | −2, 2, −13, 14, −13 | igual | no |
| B: −3, 3, −9, 9, −9 | 3, −3, 9, −9, 9 | igual | no |
| B: −2, 2, 8, −10, 8 | 0, 0, 0, 0, 0 | igual | no |
| B: el mismo, otro s | −1, −3, 15, −21, 15 | igual | no |

La diferencia es cero en todas las cargas de I, no solo en estas cinco. Green–Schwarz se cumple en los diez.

En 1240 cocientes al azar de los 31 modelos guardados, un tercio exacto en las cinco especies sale 7 veces, siempre en ese
modelo de B. **Ninguno de los 31 tiene nueve familias.**

De las 756 + 616 clases sin desplazamiento extra (casos A y B), con todas las lecturas, los números de familias completas
son 0, 1, 2, 4, 5, 6, 7, 8, 10, 12, 14, 16 y 20. **Nunca 3 ni 9.** *Numerical: la lista de clases viene del código de
`z6i-class`; 800 desplazamientos al azar caen todos en ella. No cubre los modelos con un desplazamiento extra de orden 2.*

## 8. Las tres preguntas

1. **¿Cuándo divide por 3?** Criterio de la sección 3. Con una traslación en el marco del intercambio, solo por reparto de
   cargas, nunca por geometría. Con un A₂ rotado, también por geometría (sección 5), pero no sale tres.
2. **¿Cuándo hay degeneración 3?** En Z6-I con D₂ = 3 y en el sector sin torcer, repartida 2 + 1. En las clases de rango 12 y 10,
   también en los tres puntos de θ, sin repartir.
3. **¿Qué queda en cada giro?** En Z6-II, ninguna de las dos. En Z6-I, la segunda. Conserva F² = 4, 5/3 y cargas enteras
   si F·s y F·h son enteros, pero en lo visto solo da tres con SU(5) sin romper.

## 9. Límites

* La cuenta de red usa `e6_z6i_index.py` y `e6_z6i_scan.py` de la rama `z6i-class` (ec10fb81). El motor exacto es
  independiente de ellas, pero solo lo he pasado en 10 cocientes, en el modelo y en 60 clases de rango 12 y 10.
* «Fuera de SU(5) no salen tres» es una muestra al azar con semilla fija.
* El marco E3A no está cubierto. Podría dar otras redes nuevas, como E4A y E4B.
* No he estudiado cocientes por una rotación de orden 3 a la derecha (un orbifold Z₃ × Z₆). Es la hipótesis que más
  margen deja: esa rotación mezcla los dos planos de 1/6 y los puntos de θ², justo donde está el 2 + 1.
* Las filas de rango 12 de la tabla de la sección 5 son de una pasada anterior a la última limpieza del programa. Repetí con la
  versión final 17 de las 37 clases de la primera red y las cinco redes de rango 10, no las otras cinco de rango 12.
* Aviso para quien use `net_index` de `z6i-class`: redondea las cargas a 10⁻⁶ y a veces parte una en dos. El total de estados
  netos puede salir mal; las lecturas no cambian, porque suman por etiquetas enteras.
* Nada de vacíos, masas ni fuerzas.
* Ningún resultado contradice un R-ID. La regla de R2184 (Q solo en θ, uᶜ en θ²) no se aplica aquí: en estos modelos Q sale
  también de θ² y del sector sin torcer.

## 10. Propuestas de registro

* **R6360** *(symbolic)* Order-3 shifts commuting with an order-6 twist theta on an even unimodular lattice Gamma: modulo Gamma
  they are I/3 extended by H[3], H = N/(1 - theta)Gamma, |H| = D_1^2. The shift acts on the fixed points of theta with
  zero trace iff its class in H is not zero; D_1 drops to D_1/3 iff in addition s.I is not integral.
* **R6361** *(symbolic)* If theta acts on the left as an involution with eight signs -1 and on the right as Z6-I or Z6-II, D_1 is a
  power of 2 on every even unimodular lattice, so every order-3 shift in that frame is a pure gauge shift; D_2 is 1 or 3
  for Z6-I and 1 for Z6-II.
* **R6362** *(symbolic; numerical against the exact engine in 10 quotients)* Index of an order-3 quotient:
  index' = [index + 2 Re chi]/3 + n_1 + n_2 by representation; exactly a third iff 2 Re chi/3 + n_1 + n_2 = 0. The mixed
  condition 6 h.s integer is needed.
* **R6363** *(numerical; engine and lattice count agree on every charge in the 60 classes tested)* Order-3 quotients of the 6A frames
  E4B and E4A by shifts that move fixed points give Z6-I models on six invariant lattices of rank 12 (one with det 64, D_1 = 3)
  and five of rank 10 (one with det 768, D_1 = 3). Their 723 classes of order-6 shifts, read with level-2 colour and weak
  factors and F^2 = 4, have 0, 2, 4 or 8 complete net families outside SU(5), never 3; three occur only with SU(5) unbroken.
* **R6364** *(symbolic; checked on 8000 quotients)* Z6-I with exchanged E6 blocks and D_2 = 3: the net numbers of Q, u, d, L states
  are 3m + t, 3m from the untwisted and theta^2 sectors, t from theta and theta^3; each three splits as 2 + 1.
* **R6365** *(numerical, two methods)* Z6-I quotient with exactly three net families, no net exotics, N = 1, Green-Schwarz satisfied:
  gauge group SU(5)_2 x SU(3)_2 x SU(2)_1^2 x U(1)^6, eight 5 + 5bar pairs and no adjoint, so SU(5) stays unbroken.
* **R6366** *(numerical)* The 756 + 616 Z6-I classes without extra shift have 0, 1, 2, 4, 5, 6, 7, 8, 10, 12, 14, 16 or 20
  complete families on their readings, never 3 or 9.

## 11. Siguiente paso

0. **Desplazamientos extra de orden 2 sobre las redes de rango 12 y 10.** Es el paso más barato y no lo ha mirado nadie: cambian la
   red fija por sus vecinas, como hizo `z6i-class` con las de rango 14. El programa de cuenta ya sirve.
1. **Cociente Z₃ × Z₆ con rotación a la derecha.** Buscar en W(E₆) los elementos de orden 3 que conmutan con el giro Z6-I y
   conservan una supersimetría, tipo (1/3, −1/3, 0), y calcular su traza sobre las ternas de la sección 6. Si es cero, un
   modelo de nueve pasa a tres sin tocar SU(3) × SU(2). Es un cálculo de minutos antes de cualquier espectro.
2. **Marco E3A**: pasar `quotient_three_flux.py E3A:3000` (muestra) y ver si salen redes nuevas con sitio para color, débil y F.

## Reproducir

[quotient_three.py](../scripts/quotient_three.py): `geometry`, `parents`, `predict`, `engine`, `thirds`, `model`.
[quotient_three_flux.py](../scripts/quotient_three_flux.py) y
[quotient_three_rank12.py](../scripts/quotient_three_rank12.py): sección 5. Datos en `data/quotient_three*.json`.
Las cabeceras dicen qué archivos de otras ramas hacen falta. `types` llega a 1,1 GB de memoria.

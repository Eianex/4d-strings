# R1110–R1117 · Frente A-2: la quiralidad, el Z6-II y un calculador de espectros de fermiones libres

Registros R1110–R1117 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a2.py`](../src/strings4d/front_a2.py); pruebas rápidas
(unos 16 s): [`tests/test_front_a2.py`](../tests/test_front_a2.py); Lean:
[`lean/FourDStrings/FrontA2.lean`](../lean/FourDStrings/FrontA2.lean), sin `sorry`. Continúa
[front-a-1.md](front-a-1.md) (R1100–R1107) y usa la regla R1200 del frente B-1 (`notes/front-b-1.md`
en la rama `opus-5.5-high/front-b-1`). Se apoya en trabajo anterior sobre Z6-II:
[core-10.md](core-10.md) (R303–R308), [leech-spacetime-test.md](leech-spacetime-test.md) (S4, S7),
[leech-spacetime-plane.md](leech-spacetime-plane.md) (P4) y [z6ii-chirality.md](z6ii-chirality.md).

## La idea en un párrafo

El frente A-1 terminó con un modelo de cuerda en 4D consistente pero **no quiral**: el giro derecho
es un ciclo de orden 3 que deja fijo un plano interno, y ese plano empareja las dos quiralidades.
La pregunta era cómo girar también ese plano, y si existe una forma elegante, impuesta por los mismos
principios. **La respuesta es sí, y es muy concreta.** El giro de orden 6 que reparte los tres planos
internos con ángulos **⅙, ⅓ y ½** (el «Z6-II» de la literatura de orbifolds) cumple tres cosas a la
vez: su cuadrado es exactamente el ciclo de orden 3 del frente A-1; su cubo es la reflexión que gira
el plano fijo; y la condición para que conserve una supersimetría es **⅙ + ⅓ = ½**, la suma del
propietario. Es el único giro de orden 6 con esas propiedades. No es un giro nuevo en el
repositorio: otras dos rutas ya llevaban a él (core-10, con los selectores L y T, y
leech-spacetime-plane P4, con la aritmética de la red de Leech). Lo nuevo es que ahora sale también
de la regla del frente A: es la única forma de completar su ciclo de orden 3. Lo malo: los modelos de fermiones
libres, el lenguaje del frente A-1, **no pueden** construirlo. Para comprobarlo hemos programado el
primer calculador de espectros del repositorio para estos modelos, validado contra resultados
publicados. Con él, el modelo del frente A-1 queda confirmado y descrito por completo (N = 2, sin
quiralidad). Las variantes quirales que sí caben en fermiones libres tienen **taquiones**, y los
tienen justo donde falla la regla del primer nivel sin masa. El camino que queda es el orbifold
(6A | Z6-II) sobre una red. El repositorio ya tiene uno, con un plano de espacio-tiempo inclinado
(leech-spacetime-plane) y materia quiral en su sector g (z6ii-chirality), pero sin su espectro
completo. Calcularlo es el siguiente paso.

| Registro | Contenido | Confianza |
|---|---|---|
| R1110 | Calculador de espectros (fases racionales, GSO, grupo gauge con sectores torcidos, N, quiralidad, taquiones); reproduce el modelo N = 4 con SO(44) y el conjunto NAHE (N = 1, SO(10) × SO(6)³ × E8, 48 familias) | comprobado con código |
| R1111 | Las reglas de KLT, comprobadas numéricamente en lugar de citarlas de memoria; el modelo {1, S, b} del frente A-1 es invariante modular | comprobado con código |
| R1112 | Espectro completo del modelo del frente A-1: N = 2, sin quiralidad; los bosones gauge extra salen de los sectores ½ | comprobado con código |
| R1113 | Con fermiones libres no hay forma de completar el ciclo de orden 3 a N = 1 | comprobado con código (búsqueda exhaustiva) |
| R1114 | La forma elegante es Z6-II: ⅙ + ⅓ = ½ es la condición N = 1; su cuadrado es el ciclo de orden 3 y su cubo refleja el plano fijo; con 6A, todas las potencias tienen nivel sin masa a los dos lados. Tercera ruta independiente hacia Z6-II (tras core-10 y leech-spacetime-plane P4) | demostrado en Lean (aritmética) + comprobado con código; la consistencia completa del orbifold es una idea por comprobar |
| R1115 | Un vector de orden 6 a cada lado, (6A \| −c), da quiralidad, pero con 96 taquiones, justo donde falla la regla P1 | comprobado con código |
| R1116 | Reflejar todo el plano fijo es incompatible con las reglas de KLT en este marco | comprobado con código |
| R1117 | Veredicto: la estructura ½ + ⅓ + ⅙ apunta a (6A \| Z6-II); hay que salir de los fermiones libres | argumento físico |

## 1. Lo básico

**Fermiones libres.** En la construcción de Kawai–Lewellen–Tye (KLT) y de
Antoniadis–Bachas–Kounnas (ABK), todos los grados de libertad internos de la cuerda son fermiones
de la hoja de mundo. Un modelo se define por unos pocos **vectores de condiciones de contorno**: para
cada fermión complejo f, al dar la vuelta a la cuerda, f → −e^{iπα} f, con α entre −1 y 1. α = 0 es
el caso «antiperiódico» (Neveu–Schwarz, NS) y α = 1 el «periódico» (Ramond, R). Una fase racional
como α = 1/3 es un **giro de orden finito**. Contamos 22 fermiones complejos a la izquierda (el lado
sin supersimetría; con las 2 coordenadas transversas del espacio-tiempo suman la carga central
24) y 10 a la derecha (el lado supersimétrico: el compañero ψ^μ de las coordenadas del
espacio-tiempo y 9 internos, χ, y, w; con las 2 coordenadas suman 12).

**Cargas y masas.** Cada fermión complejo equivale a un bosón con «carga» Q. En un sector con fase α,
Q vale un entero más α/2. La masa es (suma de Q² a la izquierda)/2 − 1 en un lado y
(suma de Q² a la derecha)/2 − ½ en el otro. Un estado no tiene masa si Q_izq² = 2 y Q_der² = 1. Un
ejemplo: el gluón corriente lleva Q_izq = (1, −1, 0, …, 0), una «raíz», y a la derecha el fermión
ψ^μ excitado, Q_der = (1, 0, …).

**Proyección GSO.** No todos los estados sobreviven: la invariancia modular (que la cuerda no
distinga cómo se corta el toro del lazo cerrado) obliga a quedarse solo con los estados cuyas
cargas cumplen una congruencia para cada vector de la base. Las fases libres de esa congruencia son
las «fases GSO» (o torsión discreta).

**Supersimetría y quiralidad.** El número N de supersimetrías en 4D es el número de gravitinos sin
masa. La **quiralidad** es que los fermiones de mano izquierda y los de mano derecha no tengan las
mismas cargas. El Modelo Estándar es quiral: el doblete de quarks izquierdo (3, 2) no tiene
compañero derecho con las mismas cargas. Con N = 2 nunca hay quiralidad.

## 2. R1110: el calculador

[`front_a2.py`](../src/strings4d/front_a2.py) toma una base de vectores con fases racionales y
calcula:

1. el grupo de sectores Ξ = {Σ aᵢ Vᵢ};
2. las fases GSO compatibles con la invariancia modular (§3);
3. **la prueba de invariancia modular término a término**. Escribimos la función de partición a un
   lazo como suma de productos de funciones theta con características,
   θ[a, b](τ) = Σₙ exp(iπτ(n + a)² + 2πi(n + a)b), y comprobamos numéricamente, término a término, las
   transformaciones τ → τ + 1 y τ → −1/τ. La comprobación término a término también funciona en
   modelos supersimétricos, cuya función de partición total es idénticamente cero;
4. el espectro sin masa: todas las cargas Q de norma 2 (izquierda) y 1 (derecha) en cada sector, más
   los osciladores (∂X^μ y las 22 corrientes de Cartan), filtradas por la GSO;
5. el **grupo gauge completo**, sectores torcidos incluidos: las raíces son las Q_izq de los
   bosones vectoriales sin masa, sus componentes conexas se identifican por rango y número de raíces
   (A_n, D_n, E_6,7,8);
6. N (gravitinos de helicidad 3/2), la **quiralidad neta** (cargas de los fermiones izquierdos menos
   las opuestas) y los **taquiones** (estados con masa² < 0 que cumplen el ajuste de niveles).

**Validación** *(comprobado con código; `test_r1110_*`)*:

* {1, S}: N = 4 y SO(44), con dimensión 946 = 44 · 43/2, sin taquiones. Es el modelo de partida
  de KLT/ABK.
* El conjunto NAHE {1, S, b₁, b₂, b₃} de Faraggi (hep-th/9208024, ec. 5), con los fermiones reales
  emparejados en complejos: **N = 1, SO(10) × SO(6)³ × E8 y 768 = 48 × 16 pesos quirales netos**,
  es decir, las 48 familias del 16 de SO(10). Es el resultado publicado (hep-th/9208024, §3). Las
  otras elecciones de fases GSO dan las variantes conocidas: E8 → SO(16), o N = 0.

## 3. R1111: las reglas de KLT, comprobadas en lugar de citadas

El frente A-1 citaba las reglas de memoria. Ahora las **derivamos y comprobamos**:

* Fuentes accesibles: S. Chaudhuri, S.-W. Chung, G. Hockney, J. Lykken, *String consistency for
  unified model building*, arXiv:hep-ph/9501361, ec. 4.1 (convención de fases), ec. 4.3–4.5
  (función de partición como suma de estructuras de espín, Z^U_V = Tr (−1)^{U·F}) y §5 (reglas de
  los fermiones reales); A. E. Faraggi, arXiv:hep-th/9208024, ec. 3a–3b (proyección GSO,
  e^{iπ bᵢ·F_α}|s⟩ = δ_α c*(α|bᵢ)|s⟩) y ec. 4 (Q(f) = α(f)/2 + F(f)). Las leímos el 17 de diciembre
  de 2026. Ninguna de las dos escribe todas las relaciones entre fases: dicen «las demás las fija
  la invariancia modular».
* **Nuestra derivación.** Para que la suma sobre β de C(α|β) e^{iπβ·F} sea un proyector, C(α|·) tiene
  que ser un carácter del grupo Ξ por un signo de estadística. La transformación S fija entonces
  todos los caracteres a partir de una matriz K_ij:
  χ_α(V_j) = ε_j ε_α exp 2πi [α·V_j/4 − Σᵢ aᵢ K_ji], con
  K_ij + K_ji = V_i·V_j/4 (más ½ si solo uno de los dos vectores da fermiones del espacio-tiempo) y
  K_ii + K_i0 = V_i·V_i/8 + ½. Son las relaciones c(bᵢ|bⱼ) = e^{iπ bᵢ·bⱼ/2} c(bⱼ|bᵢ)* y
  c(bᵢ|bᵢ) = −e^{iπ bᵢ·bᵢ/4} c(bᵢ|1) de KLT. **Toda K bien definida pasa la prueba numérica de S y T**
  *(comprobado con código: N = 4, NAHE, frente A-1 y (6A | −c); hasta 2430 términos, tolerancia
  10⁻⁷)*. La forma bilineal ingenua en los coeficientes de la base no funciona: falla en cuanto un
  vector se sale del intervalo (−1, 1] y hay que reducirlo.
* **El modelo del frente A-1.** Con los fermiones complejos contados una vez:
  N_b = 12, b·b = 4, b·1 = −4, b·S = −4/3. El frente A-1 daba el doble, porque contaba en
  unidades de fermiones reales. Se cumplen N_b b·b ≡ 0 (mod 8) y N_ij bᵢ·bⱼ ≡ 0 (mod 4), y el
  modelo {1, S, b} es invariante modular con 16 elecciones de fases *(comprobado con código)*. **Las
  reglas citadas de memoria en front-a-1 §5 quedan verificadas.**

## 4. R1112: el espectro completo del modelo del frente A-1

*(comprobado con código, `test_r1112_front_a1_spectrum`)*. Según la torsión discreta:

| fases GSO | N | grupo gauge | dim | quiralidad | taquiones |
|---|---|---|---|---|---|
| clase 1 | 2 | SU(2)² × SU(4) × SU(8) × SO(16) × U(1)² | 206 | ninguna | 0 |
| clase 2 | 2 | SU(4)⁴ × SU(8) × U(1)³ | 126 | ninguna | 0 |
| clase 3 | 0 | SO(4) × U(8) × U(4)³ (sin bosones torcidos) | 118 | ninguna | sí |

* La parte no torcida es la que calculó el frente A-1: **SO(4) × U(8) × U(4)³**, dimensión 118.
* Los **bosones gauge torcidos** existen y salen **solo de los sectores b³ y b⁹**, los «sectores ½»:
  b³ = (6A³ | c³ = 1) solo actúa a la izquierda. Amplían el grupo a SO(16) o a un cuarto SU(4).
  Los sectores ⅓ (b⁴, b⁸) no dan bosones gauge. Esto no reproduce el reparto de R1205 (los sectores
  ⅓ hacían SU(3) en el orbifold de Leech con agujero profundo): en este modelo, el sector ½ es el
  único que añade simetría.
* **Sin quiralidad en ningún caso**: confirma R1106, ahora con el espectro completo y no solo con el
  argumento del plano fijo.

## 5. R1113–R1114: la pregunta de la elegancia

**¿Qué hace falta?** El ciclo c = (123)(456) de los seis supercampos internos gira dos planos 1/3 de
vuelta y deja fijo el tercero (el de las dos diagonales). Hay que girar también ese plano, con una
simetría que **conmute** con c, sea compatible con el resto del modelo y, si se puede, deje N = 1.

**R1114: la respuesta elegante es Z6-II** *(demostrado en Lean: `square_fixes_plane_iff_z6ii`,
`z6ii_one_susy`, `rule_two_susy`; comprobado con código: `test_r1114_z6ii`)*. Escribimos un giro de
los tres planos internos como v = (a, b, c)/6, en sextos de vuelta. Pedimos:

1. orden 6, los primos 2 y 3;
2. **N ≥ 1**: a + b + c ≡ 0 (mod 6), es decir, v está en SU(3);
3. **ningún plano interno fijo**, para que haya exactamente D − 2 = 2 direcciones fijas;
4. **el cuadrado es la regla del frente A-1**: 2v fija un plano y gira los otros dos 1/3.

Las condiciones 1 a 3 dejan dos giros, Z6-I = (1, 1, 4)/6 y Z6-II = (1, 2, 3)/6. La condición 4 deja
**solo Z6-II**, con ángulos (⅙, ⅓, −½). Lo que significa:

* **⅙ + ⅓ = ½ es la condición de supersimetría N = 1.** La suma del propietario (MANDATE §4.3),
  leída en el lado supersimétrico, es literalmente la condición de que el giro esté en SU(3). La
  versión con todos los términos, ½ + ⅓ + ⅙ = 1, es la suma de los ángulos del sector torcido, y
  por eso su estado fundamental NS no tiene masa: −½ + (⅙ + ⅓ + ½)/2 = 0.
* **El orden 6 trae el Z2 de serie.** g² = (⅓, ⅔, 0) es el ciclo c del frente A-1. g³ = (½, 0, ½) es
  la reflexión que gira el plano fijo. Es la estructura 2 × 3 de 6A, ahora en el lado
  supersimétrico.
* **El emparejamiento (6A | Z6-II): orden 6 a los dos lados.** Para cada potencia k = 1, …, 5, el
  sector g^k tiene un primer nivel sin masa a la izquierda (6A^k sobre 24 bosones) y a la derecha
  (Z6-II^k tras la GSO NS). Es el principio de R1200, «todas las potencias sin masa», cumplido a los
  dos lados:

| k | 6A^k (izq.): fundamental | primer nivel | Z6-II^k (der.): fundamental | primer nivel GSO |
|---|---|---|---|---|
| 1 | −1/6 | 0 | 0 | 0 |
| 2 | −1/3 | 0 | −1/6 | 0 |
| 3 | −1/2 | 0 | 0 | 0 |
| 4 | −1/3 | 0 | −1/6 | 0 |
| 5 | −1/6 | 0 | 0 | 0 |

  *(comprobado con código; es la condición necesaria de ajuste de niveles que usó R1105. La
  invariancia modular completa del orbifold asimétrico no está demostrada.)* Z6-I también cumple
  «todas las potencias sin masa», así que lo que distingue a Z6-II es la condición 4 (cuadrado = la
  regla) junto con ⅙ + ⅓ = ½.

**Tres rutas hacia el mismo giro.** Z6-II ya había salido dos veces en el repositorio, por caminos
distintos: (i) core-10 (R304–R305): los selectores L y T («un plano por cada peso ⅙, ⅓, ½») solo
los cumple Z6-II, y N = 1 por sí solo no basta, porque Z6-I también lo da; (ii) leech-spacetime-plane
(P4): si el lado izquierdo es la red de Leech con 6A, el único giro N = 1 de orden que divide 6 que
se puede pegar es Z6-II, y solo con el plano de espacio-tiempo inclinado A₂(2). La condición 4 de
aquí es una **tercera ruta**, y la más cercana a la regla del 4: la regla del lado supersimétrico
(R1102) obliga al ciclo c, el emparejamiento (R1103) lo empareja con 6A, y pedir un orden 6 con N = 1
que tenga c como cuadrado deja solo Z6-II. Que tres criterios independientes señalen el mismo giro
es la mejor señal de que no es una elección arbitraria. *(argumento físico sobre resultados
comprobados)*

**R1113: los fermiones libres no llegan** *(comprobado con código, búsqueda exhaustiva,
`test_r1113_*`)*. En un modelo con el vector S, las simetrías derechas que conmutan con S actúan sobre
los seis χ^I como **permutaciones con signo**. Las traslaciones (fases en y + iw) no tocan los χ.
Hay 36 permutaciones con signo de determinante +1 que conmutan con c. Para cada una contamos los
espinores internos que el grupo ⟨c, h⟩ deja invariantes, admitiendo cualquier levantamiento de
espín (una cuenta generosa): **siempre sale N = 0 o N = 2, nunca N = 1.** La razón es geométrica:
Z6-II no es una permutación con signo de seis coordenadas (necesitaría la red hexagonal A2 en cada
plano), y las redes de fermiones libres son de tipo D_n. Es el análogo, en fermiones libres, de la
obstrucción 2-ádica S4 de leech-spacetime-test, que prohíbe Z6-II cuando el plano de espacio-tiempo
es el de las dos hebras fijas de 6A. Allí el ciclo de orden 3 con un plano fijo (S7) sí existía, igual
que aquí.

## 6. R1115–R1116: las variantes quirales que sí caben en fermiones libres

Como el propietario no exige supersimetría en el espacio-tiempo, probamos las variantes N = 0 más
naturales.

**R1115: (6A | −c), un vector de orden 6 a cada lado** *(comprobado con código,
`test_r1115_*`)*. −c es «el ciclo con signo», X^I → −X^{I+1}: su cuadrado es c² (la regla) y su cubo
es −1, la reflexión de todo el espacio interno. Es el análogo de Z6-II más cercano que existe en
fermiones libres. El modelo {1, S, (6A | −c)} es invariante modular (1350 términos) y **quiral: 520
pesos quirales netos**. Pero tiene **96 taquiones** en los sectores g, g⁵, g⁷ y g¹¹. Allí el primer
nivel derecho vale −1/12: es exactamente la regla P1 de R1102 la que falla. Con ángulos
(⅙, −⅙, ½), los ángulos ya no cumplen ⅙ + ⅓ = ½. **La regla del primer nivel sin masa funciona como
criterio de estabilidad**: donde se cumple no hay taquiones, y donde falla aparecen.

**R1116: reflejar solo el plano fijo no es posible aquí** *(comprobado con código,
`test_r1116_*`)*. La única reflexión de determinante +1 que conmuta con c y gira todo el plano fijo
es h = −1 sobre las seis coordenadas. Con S, su solapamiento S·h = −3 es impar. Combinada con
b = (6A | c), con cualquier potencia de 6A como parte izquierda (k = 0, …, 5), el grupo contiene un
elemento de orden 2 que viola las reglas de KLT, con S o sin él. **No probamos otras partes
izquierdas**, porque sería un barrido a ciegas, contra la indicación del propietario.

**Pregunta 3 (¿Modelo Estándar? ¿familias?).** La única quiralidad que hemos encontrado está en un
vacío taquiónico, (6A | −c). Su grupo SU(2)² × SU(4)³ × SU(8) × U(1)⁴ contiene SU(3) × SU(2) × U(1)
como subgrupo, y la materia quiral neta sale del sector no torcido (256 pesos), del sector ½, g³
(180), y de los sectores g⁴, g⁸, g⁷ y g¹¹. **No contamos familias en un vacío inestable**: sería
interpretar ruido. La pregunta queda abierta para el modelo (6A | Z6-II).

## 7. R1117: qué significa

* **Prometedor.** La pregunta de la elegancia tiene una respuesta limpia y forzada: **(6A | Z6-II)**,
  orden 6 a los dos lados, con la estructura 2 × 3 en cada uno. La suma del propietario, ⅙ + ⅓ = ½,
  es la condición N = 1. El ciclo del frente A-1 es su cuadrado y la reflexión que hace falta para la
  quiralidad es su cubo. Todas las potencias tienen nivel sin masa a los dos lados. Es el mismo giro
  al que llevaban core-10 y leech-spacetime-plane, y ahora sale también de los principios del frente
  A, no de un barrido.
* **Callejón (por ahora).** Los fermiones libres solo realizan el cuadrado de Z6-II (el modelo N = 2
  del frente A-1, sin quiralidad, ya calculado entero) o primos N = 0 con taquiones.
* **Herramienta.** El calculador de espectros queda validado y sirve para cualquier modelo de
  fermiones complejos con fases racionales. Tarda menos de un segundo por espectro.

## 8. Siguiente paso concreto

No hace falta construir (6A | Z6-II) desde cero: el repositorio ya tiene la red. leech-spacetime-plane
pega L = Λ ∩ F⊥ (Leech con un plano inclinado F, Λ ∩ F = A₂(2)) con (A₂ ⊕ D₄)(−1), con 6A a la
izquierda y Z6-II a la derecha, y z6ii-chirality encontró 3 × 27 estados quirales en su sector g con
un desplazamiento de orden 3. El sector g³ solo quedó fijado por la cancelación de anomalías (R5). El
paso siguiente es:

1. extender `front_a2.py` a giros que no son traslaciones, con degeneraciones de puntos fijos y
   fases de Narain–Sarmadi–Vafa, para calcular el **espectro completo** de ese modelo, sector a
   sector (g, g², g³), sin recurrir a la anomalía;
2. comprobar en él la estructura de este frente: que g² sea el ciclo c (el modelo N = 2 del frente
   A-1, ya calculado entero aquí) y que g³ refleje su plano fijo;
3. responder la pregunta 3: N = 1 quiral, número neto de familias, y si los sectores ⅓ llevan color
   y el ½ isospín.

## Referencias

* S. Chaudhuri, S.-W. Chung, G. Hockney, J. Lykken, *String consistency for unified model building*,
  Nucl. Phys. B 456 (1995) 89, arXiv:hep-ph/9501361 (leído: ec. 4.1, 4.3–4.5, §5).
* A. E. Faraggi, *Construction of realistic standard-like models in the free fermionic superstring
  formulation*, Nucl. Phys. B 387 (1992) 239, arXiv:hep-th/9208024 (leído: ec. 3–5, §3, conjunto NAHE
  y su espectro).
* H. Kawai, D. C. Lewellen, S.-H. H. Tye, Nucl. Phys. B 288 (1987) 1; I. Antoniadis, C. Bachas,
  C. Kounnas, Nucl. Phys. B 289 (1987) 87; K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B 288
  (1987) 551 (ya citados en front-a-1; no leídos en texto completo).
* Los orbifolds Z6-I y Z6-II y la condición de supersimetría v₁ + v₂ + v₃ = 0 son estándar (por
  ejemplo, L. E. Ibáñez y A. M. Uranga, *String Theory and Particle Physics*, Cambridge 2012, capítulo
  de orbifolds toroidales; no releído). El contenido que usamos lo comprobamos aquí en Lean.

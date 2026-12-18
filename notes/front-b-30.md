# Frente B-30 · Si los 3 puntos fijos son el color: anomalía nula, espectro quiral, pero sin antiquarks quirales

Registros R1700–R1707 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b30.py`](../src/strings4d/front_b30.py); pruebas:
[`tests/test_front_b30.py`](../tests/test_front_b30.py) (las rápidas tardan 1 min con una CPU; el
barrido del lugar B² necesita `STRINGS4D_SLOW=1`). Sin Lean. Continúa
[front-b-28.md](front-b-28.md) (R1480–R1486), que dejó la idea R1486: leer como **color** el SU(3)
del punto P*. No toca N(A₅⁴D₄) ni Z6-I frente a Z6-II.

## La idea en seis frases

1. **El color de los puntos fijos es consistente.** En P* calculo todos los sectores bajo el su(3)
   de los puntos fijos (lo llamo su(3)_F). La anomalía cúbica se anula de forma muy limpia: los 27
   tripletes del sector θ dan 27, y el sector sin torcer da un único **10̄**, cuya anomalía vale
   exactamente −27. *(Código, salvo un signo fijado por consistencia.)*
2. **El espectro es quiral bajo su(3)_F**, pero lo quiral es 27 × 3 + 10̄. No queda **ningún
   antitriplete quiral**.
3. **Los antiquarks de θ² existen, pero son vectoriales.** Cada una de las 6 cargas del sector θ²
   aparece con las dos helicidades, y su parte izquierda es la misma. Dan 6 pares de Dirac
   (3̄, q) + (3, −q). La mitad «antiquarks» de R1486 falla. *(Código, motor exacto.)*
4. **Un grupo débil tiene que ser de clase 0**, y en P* la parte de clase 0 es abeliana. En el
   lugar B² donde su(3)_F sobrevive, aparece a menudo un **su(3)_W** de clase 0. Entonces el sector
   θ contiene **exactamente tres (3, 3)**: un patrón tipo «3-3-1». *(Código sobre una muestra.)*
5. **Pero no hay SU(2) débil aislado ni hipercarga.** Ningún su(2) de clase 0 aparece suelto en
   55 puntos. Ninguna combinación lineal de las cargas I da Y = 1/6 a los dobletes y −2/3, 1/3 a
   los antitripletes de θ² (0 de 120 sistemas). *(Código.)*
6. **Veredicto.** «3 puntos fijos = color» es un color gauge consistente y quiral, pero el Modelo
   Estándar no está contenido en ningún punto calculado. Es un callejón sin salida como Modelo
   Estándar directo, y queda abierto como pista 3-3-1 si los antiquarks quirales vinieran de otro
   sitio. *(Argumento físico sobre resultados de código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1700 | θ²/θ⁴: 6 cargas × (dos helicidades) × 3 → 6 pares de Dirac (3̄, q) + (3, −q), vectoriales; θ: 27 tripletes quirales | código (motor exacto) |
| R1701 | Sin torcer en P*: el 28 de D4_F se parte en 8 (bosones gauge), 10 y 10̄; índice cúbico ±27 frente al triplete de Pauli; existen los dos tripletes de Pauli (3 y 3̄) | código |
| R1702 | θ³ en P*: 247 momentos sin masa, todos singletes de su(3)_F | código |
| R1703 | Anomalía su(3)_F³ = 27 − 27 + 0 + 0 = 0; contenido quiral 27 × 3 + 10̄ | código + un signo por consistencia |
| R1704 | El grupo débil debe ser de clase 0; en B² aparece su(3)_W con θ = 3 × (3, 3) + 18 × (3, 1); ningún su(2) aislado | código (muestra de 55 puntos) |
| R1705 | Ninguna hipercarga lineal en las cargas I: 0 de 120 | código |
| R1706 | Las 27 cargas son 3 × 3 × 3 (un valor por plano de I); las familias candidatas son las tres (3, 3) | código |
| R1707 | Veredicto: color consistente y quiral, pero sin Modelo Estándar contenido | argumento físico |

## 1. Lo básico (repaso)

* **El modelo.** Cuerda heterótica en 4 dimensiones sin geometría. A la izquierda va una red de 22
  dimensiones sacada de la de Leech; a la derecha, 6 direcciones con fermiones. Se divide por un giro
  θ de orden 6 (6A a la izquierda, Z6-II a la derecha, con planos girados ⅙, ⅓ y ½). Los estados
  físicos son los invariantes bajo θ, más los **sectores torcidos** θᵏ (k = 1, …, 5): cuerdas que
  se cierran solo después de girar k veces.
* **Los 3 puntos fijos.** El toro H del plano ⅓ gira 120° bajo θ y deja 3 puntos fijos. En el
  sector θ cada estado aparece 3 veces, una por punto fijo (la multiplicidad D₁ = 3). Hasta ahora
  esas 3 copias eran las **tres familias**.
* **El punto P*.** Es un punto del espacio de líneas de Wilson (la bola B⁴) en el que un D₄ fijo
  por θ, al que llamo D4_F, da un su(3) gauge, su(3)_F. Sus 8 corrientes mueven los puntos fijos
  como las 8 matrices de «reloj y desplazamiento» de 3 × 3. Así los 3 puntos fijos forman un
  **triplete** de su(3)_F (front-b-28, R1482). La idea R1486 es leer su(3)_F como el **color**.
* **Quiralidad.** En 4 dimensiones un fermión de Weyl es zurdo o diestro. El Modelo Estándar es
  **quiral**: los quarks zurdos Q están en (3, 2) y los antiquarks zurdos u^c, d^c en (3̄, 1). Un
  par (R zurdo) + (R̄ zurdo) es **vectorial**: puede tener masa de Dirac sin romper nada, y por eso
  no cuenta como materia quiral.
* **Anomalía cúbica.** En una teoría gauge SU(3), cada fermión zurdo en la representación R aporta
  A(R), con A(3) = 1, A(3̄) = −1, A(8) = 0, A(10) = 27 y A(10̄) = −27. La suma tiene que ser 0. En
  una cuerda con invariancia modular esto está garantizado (Schellekens y Warner, 1986–87, sin
  arXiv), así que calcularlo es una comprobación del recuento.

## 2. Sector por sector en P*

### Sin torcer (R1701)

Los estados de peso 1 cargados bajo su(3)_F son solo los 28 del D4_F: sus 24 raíces y sus 4
direcciones de Cartan. Las demás raíces están en otras componentes, son ortogonales y conmutan con
él. θ tiene orden 3 sobre esos 28 (las raíces de D4_F no tienen peso I, así que la fase e(h₀·p)
vale 1). Sus autoespacios *(código)*:

* autovalor 1: dimensión 8, el su(3)_F mismo (bosones gauge y gauginos);
* autovalores e(1/3) y e(2/3): dimensión 10 cada uno. Su Casimir cuadrático vale el doble que el
  del adjunto, como corresponde a C₂(10)/C₂(8) = 6/3 = 2. Su traza cúbica vale −27 y +27 veces la
  del triplete: son el **10** y el **10̄**. La cuenta es 28 = 8 + 10 + 10̄.

La materia sin torcer combina un estado izquierdo de autovalor λ con un fermión derecho de fase
λ⁻¹. Los fermiones derechos del plano ⅓ tienen fase e(±1/3), así que la materia zurda cargada es
**un único multiplete de tipo 10**.

**Los dos tripletes de Pauli.** Construyo explícitamente una representación de dimensión 3 con
ρ(J_c) proporcional a la matriz de Heisenberg W_c, para los dos signos posibles del conmutador
(ω^{±B}). Las dos existen, con residuo 10⁻¹⁶, y son 3 y 3̄. Esto comprueba con matrices la
afirmación de R1482: los puntos fijos son de verdad un triplete de su(3)_F.

### Sector θ (y su conjugado θ⁵)

Lo calcula el motor modular exacto (`front_a3.Orbifold`) en el modelo de Leech quiral. Los sectores
θ y θ² no dependen de los módulos de B⁴: sus redes fijas son ortogonales a L_ω. Hay 27 cargas I,
todas con la misma helicidad y multiplicidad 3. Esa multiplicidad son los puntos fijos. Resultado:
**27 tripletes zurdos** de su(3)_F.

### Sector θ² (y θ⁴): vectorial (R1700)

Hay 6 cargas I. Cada una aparece **con las dos helicidades**, 3 veces cada una, y con el mismo
p_L² = 1/3: la parte izquierda es idéntica y solo cambia el estado derecho. Los puntos fijos del
sector θ² forman la representación de Heisenberg conjugada (R1480), así que son 3̄. En lenguaje de
fermiones zurdos: (3̄, q) desde θ² y (3, −q) desde θ⁴, para las mismas 6 cargas q. Son **6 pares
de Dirac**, vectoriales bajo cualquier grupo gauge, porque las cargas gauge solo miran la parte
izquierda. La multiplicidad 3 = √9 sale entera del toro H: el resto de la red no añade nada.

Esto **refuta la mitad «antiquarks» de R1486**. Los antitripletes existen, pero no son quirales.
Curiosidad numérica: son exactamente 6 = 3 × 2, lo que necesitarían u^c y d^c de tres familias.
Pero vienen con su compañero vectorial.

### Sector θ³ (R1702)

θ³ deja fijo todo L_ω, así que este sector sí depende del punto. Los estados sin masa necesitan
momento derecho nulo (el estado fundamental derecho torcido ya usa (q + 3v)² = 1/2). Cuento los
momentos x + 3h con x en la red dual (M^{θ³})* (rango 16), ortogonales al plano derecho R (rango 14)
y de norma ≤ 1. Salen **247**: 246 de norma 1 y uno nulo. **Ninguno tiene componente en D4_F**: el
sector θ³ es singlete de su(3)_F en P*. En la sub-bola, el D₄ fijo anterior daba 8_v + 8_s + 8_c
(R1475).

## 3. La anomalía y la quiralidad (R1703)

| Sector | Contenido bajo su(3)_F (zurdos) | Anomalía |
|---|---|---|
| θ / θ⁵ | 27 × 3 | +27 |
| sin torcer | 10̄ (más el 8 de los gauginos) | −27 |
| θ² / θ⁴ | 6 × (3̄ + 3), vectorial | 0 |
| θ³ | singletes | 0 |
| **total** | **27 × 3 + 10̄** | **0** |

El valor absoluto 27 de cada lado está calculado. El signo relativo entre el triplete del sector θ
y el 10 sin torcer depende de un convenio del módulo torcido que no calculo aparte. Con un signo
la suma es 0 y con el otro sería 54. Como la invariancia modular obliga a que sea 0, el signo queda
fijado. *(Código para las magnitudes; el signo, por consistencia.)*

**Lo bonito.** La cancelación «27 tripletes contra un 10̄» es exacta y no viene de ningún ajuste:
el 27 de un lado es el número de cargas de familia, 3³, y el del otro es A(10) = 27.

**Lo que no encaja con el Modelo Estándar.** La parte quiral es 27 × 3 + 10̄, y no contiene ningún
3̄ quiral. En el Modelo Estándar cada familia aporta 2 tripletes (Q) y 2 antitripletes (u^c, d^c)
quirales. Aquí la única «anti-materia de color» quiral es un 10̄, una representación exótica.

## 4. ¿Hay un SU(2) débil y una hipercarga? (R1704–R1705)

**El débil tiene que ser de clase 0.** Una corriente de clase c ≠ 0 actúa sobre el sector θ como
X ⊗ σ_c. Si conmuta con su(3)_F, que actúa de forma irreducible sobre los puntos fijos, entonces
X = 0 sobre los estados sin masa. Así que solo una corriente de clase 0 puede actuar sobre los
quarks a la vez que el color. En P* la parte de clase 0 es abeliana (u(1)¹⁰, R1482): ahí **no hay
débil**.

**El lugar B².** Los puntos de B⁴ donde D4_F sigue sin masa forman una sub-bola B² (dos
condiciones complejas). Sobre ella vuelvo sin masa 1–3 órbitas de raíces de clase 0, al menos una
con un peso I de tipo su(3)_A o su(3)_B, que son los que unen cargas de θ. Barro 55 puntos con
semillas fijas. Resultado *(código)*:

* su(3)_F **sobrevive en los 55**;
* aparece a menudo un **su(3)_W de clase 0**, siempre con un hexágono completo de pesos de la
  sub-bola, nunca un su(2) suelto. Por ejemplo, en el punto V_W el álgebra gauge es
  **su(3)_F ⊕ su(3)_W ⊕ u(1)⁶** (dimensión 22);
* con el su(3)_W de pesos tipo B, las 27 cargas de θ contienen **3 triángulos completos**. Así el
  sector θ es **3 × (3, 3) + 18 × (3, 1)**, y el sector θ² es singlete de su(3)_W.

Es el esqueleto de un modelo **3-3-1**, en el que SU(2)_L × U(1) vive dentro de un SU(3)_L (Pisano
y Pleitez, Phys. Rev. D 46 (1992) 410; Frampton, Phys. Rev. Lett. 69 (1992) 2889; citados de
memoria). Al romper su(3)_W → su(2) × u(1), cada (3, 3) da un (3, 2) más un (3, 1): tres dobletes
de quarks.

**La hipercarga** *(código)*. Tomo como su(2)_L el de cualquier raíz w de su(3)_W (6 opciones).
Sus dobletes dentro de las (3, 3) son exactamente 3 pares simétricos (q, q + w). Busco Y lineal en
las 6 cargas I con Y·w = 0, Y = 1/6 en los 3 dobletes, y Y = −2/3 (3 veces) y 1/3 (3 veces) en los
6 antitripletes de θ². Hay **0 soluciones de 120**. Las corrientes de clase 0 con peso I nulo
actúan trivialmente sobre los sectores torcidos, así que ningún otro u(1) puede ayudar ahí. No
sale ningún k_Y.

## 5. ¿De dónde saldrían las familias? (R1706)

Si los puntos fijos son el color, la multiplicidad D₁ = 3 ya está gastada. Lo que queda *(código)*:

* **las 27 cargas son un producto exacto 3 × 3 × 3**: un valor entre 3 en cada plano de
  I = A₂(2)³, y aparecen las 27 combinaciones;
* **con su(3)_W, exactamente 3 de las 9 «columnas» forman (3, 3)**. Esas tres (3, 3) son las
  candidatas naturales a familias de quarks;
* **el sector θ²** tiene 6 = 3 × 2 antitripletes, pero es vectorial;
* **el sector ½ (θ³)** es singlete de color en P*: ahí solo podrían vivir leptones.

## 6. Veredicto (R1707) y relación con R1285 y front-a-9/12

* **¿Candidato serio?** Como **color gauge** sí: es consistente (anomalía nula, de forma elegante),
  quiral, y en B² viene con un su(3)_W y exactamente tres (3, 3). Como **Modelo Estándar** no, en
  ningún punto calculado: los antiquarks son vectoriales, la única anti-materia de color quiral es
  un 10̄, no aparece un su(2) débil aislado y ninguna hipercarga lineal funciona.
* **Frente a R1285** (front-b-9): allí todo eran tripletes, sin antitripletes. Ahora los
  antitripletes existen (θ²), pero no son quirales. El no-go se afina: **no hay antitripletes
  quirales** de este color.
* **Frente a front-a-9/12** («el 3 exacto no guarda color de familia»): es coherente. El 3 de H
  puede ser familia o color (R1485), y si es color, la cuerda paga la quiralidad con un 10̄ exótico
  en vez de antiquarks.
* **Lo que queda abierto.** La pista 3-3-1: tres (3_c, 3_W) con color en los puntos fijos. Para que
  contenga el Modelo Estándar harían falta antiquarks quirales (3̄, 1) de algún otro sitio, por
  ejemplo de otro plano o de otro sector, y una hipercarga que use también u(1) que no estén en I.

## 7. Callejones sin salida

* **«θ² da los antiquarks que faltaban en R1285»:** falso. θ² es vectorial (R1700).
* **«Hay un SU(2) débil en P*»:** no; la parte de clase 0 es abeliana y la de clase ≠ 0 no puede
  actuar sobre quarks coloreados.
* **«Moviéndose en B² aparece un su(2) débil suelto»:** en 55 puntos, nunca; siempre un su(3)_W
  entero.
* **«Hipercarga lineal en las cargas I con Q desde θ y u^c, d^c desde θ²»:** 0 de 120.

## 8. Siguiente paso (el más prometedor)

1. **Antiquarks quirales para la pista 3-3-1.** Buscar en los módulos de los planos ⅙ y ½ (que
   aquí siguen fijos en W_R) puntos donde el sector θ³, o un sector sin torcer con su(3)_F, dé
   (3̄, 1) quirales. Comprobar después la anomalía de su(3)_W sumando todos los sectores con el
   motor exacto en un punto con su(3)_W. Es el siguiente cálculo decisivo, y es caro: requiere el
   sector θ³ con quiralidades en ese punto.
2. **Ruptura su(3)_W → su(2) × u(1)** por un módulo continuo, si existe, y repetir la búsqueda de
   hipercarga con Y = β T₈ + X.

## Referencias

* A. N. Schellekens, N. P. Warner, *Anomalies and modular invariance in string theory*, Phys. Lett.
  B 177 (1986) 317, y *Anomaly cancellation and self-dual lattices*, Phys. Lett. B 181 (1986) 339
  (sin arXiv; de memoria).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315.
* F. Beye, T. Kobayashi, S. Kuwakino, *Gauge origin of discrete flavor symmetries in heterotic
  orbifolds*, arXiv:1406.4660.
* F. Pisano, V. Pleitez, Phys. Rev. D 46 (1992) 410; P. H. Frampton, Phys. Rev. Lett. 69 (1992)
  2889 (modelos 3-3-1; de memoria, sin arXiv verificado).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.

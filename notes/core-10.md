# R303–R308 · ¿Un plano por cada peso de C? Qué condición obliga al giro derecho a ser Z6-II

Registros R303–R308. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-9.md](core-9.md) (R250–R254, R302), [la síntesis del núcleo](core-synthesis.md) (R205–R209),
[core-h4.md](core-h4.md) y [el estado de la cadena intrínseca](intrinsic-core-status.md) (R134).
Solo usamos los primos 2 y 3. Código: [`src/strings4d/core_ten.py`](../src/strings4d/core_ten.py);
pruebas: [`tests/test_core_ten.py`](../tests/test_core_ten.py) (8 pruebas, unos 7 s). Todo es
exacto: fracciones, enteros y aritmética en ℚ(ω).

## Respuesta corta

La pregunta era si alguna condición precisa y natural obliga al giro derecho a girar un plano
complejo por cada peso del canal C (1/6, 1/3 y 1/2), es decir, a ser Z6-II, y si el giro del T⁴
(1/6, −1/6, 0) la incumple.

1. **Sí hay una condición precisa que lo hace, y solo una de las tres candidatas.** Es la forma
   estricta de (a), que llamamos **L**: «a vive en un plano y b en otro, y cada uno se transforma
   como su propio plano». L solo se cumple con Z6-II. Obliga a D = 4 sin usar nada del lado
   izquierdo: dos planos con ángulos 1/6 y 1/3, y la supersimetría (suma de ángulos = 0) obliga a
   un tercero de ángulo 1/2, que es el peso de a·b. Comprobado por código, en todos los giros de
   orden 6 de 1, 2 y 3 toros hexagonales en el punto de Gepner (R303, R304).
2. **Las formas débiles de (a) no sirven.** «a y b viven cada uno en un solo plano» (L0), o «en
   planos distintos» (L1), también lo cumplen el giro del T⁴ en D = 6 y en D = 4 y Z6-I (R304).
3. **(c), que llamamos T («trío = tangente»), es la sombra física de L.** El giro actúa sobre los
   tres fermiones internos ψ₁, ψ₂ y ψ₃ con los autovalores del trío, ζ₆, ζ₆² y ζ₆³. Es invariante
   bajo la GSO y solo la cumple Z6-II. La supersimetría sale gratis, porque
   h(a) + h(b) + h(ab) = 2·h(ab) = 1 (R305). Pero es la definición de Z6-II reescrita.
4. **(b), N = 1, no basta.** Separa Z6-II del giro del T⁴ (N = 2), pero **Z6-I = (1/6, 1/6, −1/3)
   también lleva C y también da N = 1**. Además ajusta niveles con las mismas 23 formas
   izquierdas. Como selector de dimensión, «el mínimo de supersimetría» es «la menor D permitida»
   disfrazada (R306).
5. **Los modelos Z6-II de R302** (R307). En 11 de los 18 modelos explícitos, el punto de Gepner E³
   es alcanzable dentro de los módulos equivariantes. Entre ellos están 6A y otras tres de las
   seis formas con P1. En los 7 restantes, un plano derecho es rígido y del tipo L(2), sin vectores
   de norma −2 (certificado). Ahí C, en el sentido de Gepner, no se puede realizar en el modelo
   construido.
6. **Veredicto honesto** (R308). L y T son **selectores nuevos y lógicamente independientes de A2 y
   de H4⁺**. Dan D = 4 solo con el lado derecho: hay modelos Z6-II que violan H4⁺, y el modelo 6A
   con el giro del T⁴ cumple A2 pero no T. Pero **siguen siendo una elección**, un diccionario
   «miembro del trío ↔ plano». C no los implica, porque el giro del T⁴ lleva C sin cumplir L.
   Mejoran a A2 en una cosa: el número 3 de planos no se pone a mano. Sale de 2 generadores
   (a y b) más 1 plano que exige la supersimetría.

| Registro | Contenido | Confianza |
|---|---|---|
| R303 | Censo de giros derechos de orden 6 con det 1 sobre n toros hexagonales de Gepner (D = 10 − 2n). D = 8: ninguno. D = 6: solo (1/6, 5/6). D = 4: cinco clases (giro del T⁴ con un plano fijo, Z6-I, Z6-II y los conjugados de los dos últimos). Todas llevan C en la cubierta; C sola deja D ∈ {4, 6} | comprobado por código (exacto) |
| R304 | L (a y b en planos distintos, cada uno con el autovalor de su plano) se cumple **solo** para Z6-II (1458 de 19683 levantamientos), así que solo en D = 4. L0 y L1 también se cumplen con el giro del T⁴ (D = 4 y 6) y con Z6-I | comprobado por código (exacto) + argumento aritmético |
| R305 | T (espectro de los planos = etiquetas del trío) solo vale para Z6-II, y lleva la supersimetría incorporada (1/6 + 1/3 + 1/2 = 1). Con la GSO del toro ⟨J₁, J₂, J₃⟩ mueren a, b y a·b; con la J diagonal solo queda a·b (R205). Lo que sobrevive del trío es el espectro del giro sobre los ψⱼ, es decir T | comprobado por código + literatura (GSO, BDFM) |
| R306 | N = 1 (4 supercargas) lo dan Z6-I y Z6-II, ambos con C; el giro del T⁴ da 8 supercargas en D = 4 y en D = 6. Z6-I, Z6-II y el giro del T⁴ ajustan niveles con las mismas 23 formas izquierdas | comprobado por código (exacto) |
| R307 | Modelos Z6-II de R302: punto de Gepner E³ alcanzable en 11 de 18 (6A, 1¹2⁷3⁻³6³, 1⁴2¹3⁻⁴6⁵ y 1⁷2⁻⁵3⁻⁵6⁷ entre las formas con P1). En 7, un plano derecho es una red L(2) sin vectores de norma −2 | comprobado por código + identificación del punto de Gepner (literatura, no releída) |
| R308 | L y T dan D = 4 sin el lado izquierdo y son independientes de A2 y de H4⁺. No se deducen de C: son una selección | deducción exacta a partir de R302–R307 |

## 1. Lo básico

**Toros hexagonales y su cubierta.** Un plano complejo interno a la derecha es, en el punto de
Gepner, el toro hexagonal E = (1)³/J: tres modelos mínimos cúbicos u₁, u₂, u₃ (cada uₖ tiene peso
h = 1/6 y carga q = 1/3), proyectados por J, que multiplica cada uₖ por ω = e^{2πi/3} (R151).
La teoría sin proyectar, (1)³, es la **cubierta**. Con n planos el lado derecho interno tiene
carga central c = 3n, y como c = 12 − (3/2)(D − 2), resulta D = 10 − 2n: n = 3 da D = 4, n = 2 da
D = 6 y n = 1 da D = 8.

**Ángulo de un plano.** Una simetría k de la cubierta permuta las uₖ y las multiplica por
potencias de ω. Actúa sobre dz = u₁u₂u₃ (el fermión ψ del plano, de carga 1) por su determinante
det k = e^{2πit}. Ese t es el **ángulo de rotación del plano**, medido en la estructura compleja
en la que los campos quirales son holomorfos. Un giro derecho es una tupla (k₁, …, kₙ) con
ángulos t = (t₁, …, tₙ). Conserva el flujo espectral, y por tanto alguna supersimetría del
espacio-tiempo, si t₁ + … + tₙ ≡ 0 (mod 1).

**El canal C (R039, R205).** En la cubierta, un campo a de peso 1/6 (una u) con autovalor ζ₆ =
e^{2πi/6} (etiqueta 1), un campo b de peso 1/3 (un producto u·u′) con autovalor ζ₆² (etiqueta 2),
y a·b ≠ 0. Por R205, en el trío el giro actúa como e^{2πih}: las etiquetas son 6h. Las del trío
{a, b, a·b} son 1, 2 y 3.

**Las candidatas, escritas con precisión.**

* **L0**: a está en la cubierta de un plano y b en la de un plano (el mismo u otro).
* **L1**: lo mismo, pero en planos distintos.
* **L** (la forma fuerte de (a)): planos distintos i ≠ j, y cada uno se transforma como su propio
  plano: etiqueta(a) = 6tᵢ y etiqueta(b) = 6tⱼ. Entonces a·b ≠ 0 automáticamente, porque usan
  variables distintas.
* **T** (la candidata (c)): el multiconjunto de los e^{2πitⱼ} es exactamente {ζ₆, ζ₆², ζ₆³}.
* **N = 1** (la candidata (b)): el giro conserva exactamente 4 de las 16 supercargas (contadas
  sobre los pesos de 8_s, con el mejor levantamiento al espinor).

**Por qué el censo es fácil.** Todas las condiciones son invariantes al conjugar cada kⱼ por una
simetría de su propia curva: eso conserva los pesos, el anillo quiral y el plano de cada
variable. Basta un representante por clase de conjugación en cada curva (`curve_classes`), y se
multiplica por los tamaños de las clases. Todo el censo tarda menos de 2 s.

## 2. R303: el censo de giros con C

`full_census` recorre todos los espectros de ángulos de orden 6 con suma ≡ 0 (mod 1):

| D | ángulos t | tuplas | con C | L0 | L1 | L | supercargas | T |
|---|---|---|---|---|---|---|---|---|
| 8 | — (ninguno: un solo plano con det 1 no gira) | | | | | | | |
| 6 | (1/6, 5/6) = giro del T⁴ | 729 | 243 | 243 | 243 | 0 | 8 | no |
| 4 | (0, 1/6, 5/6) = giro del T⁴ con un plano fijo | 18225 | 10044 | 9963 | 9963 | 0 | 8 | no |
| 4 | (1/6, 1/6, 2/3) = Z6-I | 19683 | 10935 | 7533 | 7533 | 0 | 4 | no |
| 4 | **(1/6, 1/3, 1/2) = Z6-II** | 19683 | 9234 | 5832 | 5832 | **1458** | 4 | **sí** |
| 4 | (1/3, 5/6, 5/6) = Z6-I conjugado | 19683 | 10935 | 7533 | 7533 | 0 | 4 | no |
| 4 | (1/2, 2/3, 5/6) = Z6-II conjugado | 19683 | 9234 | 5832 | 5832 | 0 | 4 | no |

Todas las tuplas son de orden 6 y fieles (ni g² ni g³ caen en el grupo de la GSO). La fila de
D = 6 reproduce R206 (243 de 729). **C sola deja D ∈ {4, 6}**, como en R207. Los conjugados son
las mismas rotaciones vistas con la estructura compleja opuesta. Allí C se realiza con otros
campos, pero L y T, que dependen de la orientación, fallan. Con la conjugación global (quiral ↔
antiquiral) pasan a las versiones C̄, L̄ y T̄, así que no cuentan como opciones nuevas.

Confianza: **comprobado por código (exacto)** en el punto de Gepner de cada plano.

## 3. R304: la forma fuerte de (a) obliga a Z6-II

**El argumento aritmético (elemental).** Si se cumple L, hay un plano i con tᵢ = 1/6 (el de a) y
otro j con tⱼ = 1/3 (el de b). Con dos planos la suma es 1/6 + 1/3 = 1/2 ≢ 0: no hay
supersimetría. Hace falta al menos un tercer plano, así que D ≤ 4. Con D ≥ 3 y D par (los planos
son complejos; o H3), D = 4. Con tres planos, el tercero tiene ángulo −1/2 ≡ 1/2, que es
**exactamente el peso de a·b**. Sale Z6-II, y sin elegir el tercer ángulo.

**Que no es vacío.** L se realiza: 1458 de los 19683 levantamientos de Z6-II la cumplen
(`first_l_witness`). Un ejemplo, con u, v y w las variables de los planos 1, 2 y 3:

* k₁: u₁ → ω u₁, u₂ → u₃, u₃ → ω u₂ (det = −ω² = ζ₆). a = u₂ − ω u₃ cumple k₁a = ζ₆ a;
* k₂: v₃ → ω v₃ (det = ω = ζ₆²). b = v₁v₃ cumple k₂b = ζ₆² b;
* k₃: w₂ ↔ w₃ (det = −1 = ζ₆³);
* a·b = (u₂ − ω u₃)v₁v₃ ≠ 0 tiene autovalor ζ₆³ = −1 = det k₃: **a·b se transforma como el tercer
  plano.** El trío se reparte uno por plano.

**Las formas débiles no distinguen.** L0 y L1 se cumplen en D = 6 (243 de 729) y, en D = 4, con el
giro del T⁴ y con Z6-I. Ahí a y b viven en planos propios, pero no se transforman como ellos.
Lo que separa a Z6-II es exactamente la **igualdad entre autovalores de campo y autovalores de
plano**. Comprobado por código (`test_r304_strict_localization_forces_z6ii`).

**¿Es la idea del «campo de giro» de (a)?** No literalmente. El estado fundamental de un plano
girado por un ángulo v es un primario quiral de carga q = v y peso v/2, no v. Si se pidiera que
a fuera el campo de giro de su plano, saldrían ángulos iguales a las **cargas** (1/3, 2/3, 1), es
decir (1/3, −1/3, 0): el ℤ₃ de T⁴, de orden 3 y no 6. La lectura que funciona es la de las
etiquetas (ángulo = peso), que es la de R205.

## 4. R305: T, la sombra de L que sobrevive a la GSO

**T solo vale para Z6-II** (por definición) y lleva la supersimetría incorporada. Si los ángulos
son los pesos del trío, su suma es h(a) + h(b) + h(a·b) = 2·h(a·b) = 2·(1/2) = 1 ≡ 0. La regla
«1/6 + 1/3 = 1/2» de C **es** la condición de supersimetría de Z6-II, ahora como consecuencia y no
como coincidencia.

**La salvedad de la GSO (R205).** En la cubierta, J_j multiplica las variables del plano j por ω.
Con el testigo de L, las cargas (exponentes de ω bajo J₁, J₂, J₃) son:

| campo | (J₁, J₂, J₃) | GSO del toro ⟨J₁, J₂, J₃⟩ | J diagonal (Gepner 1⁹) |
|---|---|---|---|
| a | (1, 0, 0) | muere | muere |
| b | (0, 2, 0) | muere | muere |
| a·b | (1, 2, 0) | muere | **sobrevive** (1 + 2 ≡ 0) |
| ψⱼ = uⱼ₁uⱼ₂uⱼ₃ | (0, 0, 0) | sobrevive | sobrevive |

Así, en el toro T⁶ ningún miembro del trío es un campo físico. Pero los tres fermiones ψ₁, ψ₂ y ψ₃
sí lo son, y con L llevan los autovalores ζ₆, ζ₆² y ζ₆³: **lo que queda de C en la teoría física
es el espectro del giro sobre los ψⱼ, es decir T.** Con la J diagonal queda además a·b, como en
R205. Comprobado por código (`test_r305_gso_fate_of_localized_trio`). La regla «la GSO deja
cargas enteras» es literatura (BDFM).

**¿Es natural?** T tiene una lectura física clara: en 4D, los tres sectores sin giro de la materia
(ψⱼ con corrientes izquierdas) tienen fases ζ₆, ζ₆² y −1. Pero eso **es** la definición de Z6-II.
T es un diccionario, «espectro del giro sobre la tangente = espectro de etiquetas del trío», no
una consecuencia de C ni de la consistencia.

## 5. R306: N = 1 no elige Z6-II

* El giro del T⁴ deja 8 supercargas en D = 4 (N = 2) y 8 en D = 6. Z6-I y Z6-II dejan 4 (N = 1).
* **Z6-I lleva C** (10935 de 19683 levantamientos), así que «C + quiralidad» deja dos giros, no
  uno. Z6-I no cumple L (no tiene ningún plano de ángulo 1/3 donde poner b) ni T.
* **El lado izquierdo tampoco los separa**: Z6-I, Z6-II y el giro del T⁴ ajustan niveles del vacío
  con las mismas 23 formas de R251 (`test_r306_z6i_level_matches_same_shapes`).
* **Como selector de D**, «el mínimo de supercargas compatible con C» da D = 4 (4 en D = 4, 8 en
  D = 6). Pero con det = 1 el número de supercargas baja con cada plano girado, así que el mínimo
  es «la menor D que permiten H2 y la paridad». Además, «quiralidad en 4D» ya presupone D = 4.

Confianza: **comprobado por código (exacto)**; la lectura «mínimo = menor D», **argumento físico**.

## 6. R307: los modelos Z6-II de R302 y el punto de Gepner

Para comprobar C en un modelo de red hay que poder llevar su lado derecho al punto de Gepner E³.
Cada plano derecho tiene que contener, como vectores puramente derechos, una red A2(−1): las
corrientes SU(3)₁ del toro hexagonal. Que el punto de Gepner de la cúbica es el toro con SU(3)
es literatura (Gepner), no releída. En Z6-II los bloques con parte derecha son B6 (ángulo 1/6),
B3 (1/3) y B2 (1/2), cada uno con exactamente un plano derecho (signatura (·, 2)), y tienen
módulos. En B6 y B3 basta un vector v de norma −2: span(v, gv) es A2(−1) y es un plano derecho
admisible. En B2 (g = −1) hacen falta dos vectores de norma −2 con producto ±1. Cuando no se
encuentran, el código busca un certificado: si la matriz de Gram tiene la diagonal divisible por 4
y el resto par, todas las normas son múltiplos de 4.

| forma | P1 | traza interna m₁ − 2 | B6 | B3 | B2 |
|---|---|---|---|---|---|
| 1²2²3²6² (6A) | ✔ | 0 | sí | sí | sí |
| 1¹2⁷3⁻³6³ | ✔ | −1 | sí | sí | sí |
| 1⁴2¹3⁻⁴6⁵ | ✔ | 2 | sí | sí | sí |
| 1⁷2⁻⁵3⁻⁵6⁷ | ✔ | 5 | sí | sí | sí |
| 1⁻¹2⁸3³ | ✔ | −3 | **no** (A2(−2)) | sí | sí |
| 1⁵2⁻⁴3¹6⁴ | ✔ | 3 | sí | sí | **no** (A2(−2)) |
| 1⁻¹⁰2⁸3⁶, 1⁻⁵2¹⁰3⁻¹6², 1⁻⁷2²3⁵6², 1⁻⁸2⁷6³, 1⁻¹2⁻¹3³6³, 1⁻²2⁴3⁻²6⁴, 1¹2⁻²3⁻³6⁶ | | < 0 | sí | sí | sí |
| 1⁻¹⁷2¹⁶3³, 1⁻¹¹2¹³3¹6¹, 1⁻⁴2⁵3⁴6¹ | | < 0 | **no** | sí | sí |
| 1⁸2⁻¹6³, 1¹⁰2⁻²3⁻⁶6⁶ | | > 0 | sí | sí | **no** |

**Resultado** (`test_r307_gepner_point_on_r302_models`): **11 de 18** alcanzan E³ en los tres
planos, y ninguna casilla queda indecisa. En esos 11 la rotación de cada A2(−1) es la de Z6-II,
así que, por R303 y R304, **C y L son compatibles** con su giro: existen levantamientos a la
cubierta que llevan C (9234) y L (1458). En los otros 7, el plano derecho correspondiente es
rígido a la escala A2(−2), sin corrientes SU(3)₁, y C en el sentido de Gepner no se realiza en el
modelo construido. **Matiz:** otra realización de la misma forma podría tener ese bloque
distinto, así que no excluimos la forma, solo el modelo.

**Lo que no está comprobado (la salvedad de R206, otra vez).** La red solo fija el ángulo de cada
plano. Qué levantamiento k de la cubierta es el g del modelo (los 19683 posibles difieren en
traslaciones de orden 3 y en la acción sobre los sectores torcidos) no está determinado. Así que
para estos modelos «C y L se cumplen» quiere decir «son compatibles con su giro», no «comprobados
en su g».

Confianza: **comprobado por código** (la búsqueda y el certificado mod 4); la identificación del
punto de Gepner con A2(−1) es **literatura** (no releída).

## 7. R308: qué ha cambiado respecto a A2 y H4⁺

* **L y T dan D = 4 solo con el lado derecho.** A2 y H4⁺ (R208, R254) eran condiciones sobre el
  giro izquierdo. Aquí no se usa nada de la izquierda.
* **Son independientes de A2 y H4⁺.** Hay modelos Z6-II (cumplen T) con traza interna izquierda
  negativa, por ejemplo 1⁻¹2⁸3³ (m₁ − 2 = −3), que violan H4⁺. Y el modelo 6A de 4D con el giro del
  T⁴ (R253) cumple A2 pero no T (`test_r308_selector_is_independent_of_a2`).
* **Siguen siendo una elección.** C no implica L: el giro del T⁴ lleva C (R206) y cumple L0 y L1,
  pero nunca L. Ninguna condición de consistencia que conozcamos (anomalía, invariancia modular,
  GSO, ajuste de niveles) separa Z6-II del giro del T⁴ o de Z6-I.
* **Lo que mejora.** En A2 el número de direcciones (D − 2 = 2) se pone a mano. En L el 3 sale
  solo: dos generadores del trío, cada uno con su plano, y la supersimetría añade el tercero
  justo con el peso de a·b. La aritmética de C (1/6 + 1/3 = 1/2) y la de la supersimetría de Z6-II
  (1/6 + 1/3 − 1/2 = 0) son la misma cuenta.

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):** los orbifolds Z6-I y Z6-II y su supersimetría (Dixon, Harvey, Vafa y
Witten, Nucl. Phys. B261 (1985) 678 y B274 (1986) 285, no releídos; el mini-landscape Z6-II:
Lebedev et al., hep-th/0611095); el modelo de Gepner 1³ como toro con SU(3) (Gepner, Nucl. Phys.
B296 (1988) 757, no releído); la GSO con cargas enteras (Banks, Dixon, Friedan y Martinec, Nucl.
Phys. B299 (1988) 613, no releído).

**Nuestro** (sin búsqueda en la literatura): las condiciones L0, L1, L y T y su censo (R303–R305),
el argumento «dos generadores + supersimetría = tres planos» (R304), la lectura de T como lo que
sobrevive de C a la GSO del toro (R305), la tabla de puntos de Gepner de los modelos de R302
(R307) y la independencia respecto de A2 (R308).

## 9. Lo que no está hecho

* Identificar el levantamiento k del g de los 11 modelos con E³ alcanzable, para comprobar C y L
  en su g y no solo su compatibilidad.
* Espectros de los modelos Z6-II (cuántas familias, grupo gauge) en el punto de Gepner.
* Un argumento físico para L. Un candidato: que los acoplos de Yukawa del sector sin giro,
  ψ₁ψ₂ψ₃, sean invariantes. Eso es det = 1, que T ya da gratis; falta ver si algo pide la
  igualdad de autovalores campo-plano.
* Fuera del punto de Gepner (otros radios, lados derechos no libres), L y T no están definidas.

## Siguiente paso

1. Para 6A con Z6-II (el modelo más simétrico con E³ alcanzable), leer en la red el g sobre las
   corrientes SU(3)₁ y sus representaciones, y fijar el levantamiento: decide si L se cumple en
   el modelo y no solo en el giro.
2. Calcular el espectro sin masa de ese modelo y compararlo con el de R220 y con el
   mini-landscape.
3. Buscar si alguna condición física (acoplos, anomalías del espacio-tiempo en 4D) distingue L
   de L1. Si no la hay, L queda como el diccionario más económico que da D = 4, y así hay que
   presentarlo.

## Referencias

* L. Dixon, J. Harvey, C. Vafa, E. Witten, Nucl. Phys. B261 (1985) 678; B274 (1986) 285 (no
  releídos).
* D. Gepner, Nucl. Phys. B296 (1988) 757 (no releído).
* T. Banks, L. Dixon, D. Friedan, E. Martinec, Nucl. Phys. B299 (1988) 613 (no releído).
* O. Lebedev et al., *A mini-landscape of exact MSSM spectra in heterotic orbifolds*,
  hep-th/0611095.
* Para R205–R209, R250–R254 y R302: [core-synthesis.md](core-synthesis.md) y [core-9.md](core-9.md).

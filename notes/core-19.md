# R410–R413 · El su(3) quiral de la forma equilibrada: comprobación sin χ, la ambigüedad ℤ/3 y el espectro ligero del vacío R389

Registros R410–R413. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-18.md](core-18.md) (R385–R389) y [core-14.md](core-14.md) (R399). Solo usamos los primos 2
y 3. Código: [`src/strings4d/core_nineteen.py`](../src/strings4d/core_nineteen.py); pruebas:
[`tests/test_core_nineteen.py`](../tests/test_core_nineteen.py) (3 rápidas, menos de 1 min; 3
lentas, unos 10 min, con `STRINGS4D_SLOW=1`).

## Respuesta corta

1. **Comprobación sin χ del su(3)_B, parcial** (R410). En el marco original (el giro σ tal cual,
   sin forma de Kac y sin el desplazamiento χ), el sector sin torcer da bajo su(3)_B:
   E₁ = 3 + 2·6̄ + 28 singletes, E₂ = 6 + 2·3̄ + 26 singletes, E₃ = 8 + 36 singletes. Es
   **exactamente** lo que da el marco de Kac, campo a campo. La anomalía cúbica de su(3)_B de ese
   sector, calculada sin χ, es **−8**. Como el modelo entero no tiene anomalías, los sectores
   torcidos tienen que aportar +8. Por tanto **son quirales bajo su(3)_B sin que haga falta χ**.
   El marco de Kac lo reparte como +6 en θ ⊕ θ⁵, +2 en θ³ y 0 en θ² ⊕ θ⁴. Lo que no queda
   confirmado sin χ es el reparto entre tripletes y sextetes de los sectores torcidos. Con solo
   la anomalía, «8 tripletes» (lo de Kac, total 7 + 1 quiral) y «1 triplete + 1 sextete» (total
   vectorial) cuadran los dos.
2. **La ambigüedad ℤ/3 no cambia la física sin masa** (R411). Los 12 candidatos de χ dan
   espectros sin masa **isomorfos**. Para cada uno hay una isometría entera del Cartan de g0 (det
   ±1) que fija la dirección anómala t_A y conserva B1. Esa isometría lleva el espectro completo
   del candidato de referencia, sector a sector y peso r a peso r (raíces de g0 y materia sin
   torcer incluidas), al del otro candidato. En dos de las cinco clases actúa sobre B1 como una
   reflexión. Antes probamos un test más fuerte que el de R386: las identidades de trazas
   Tr σ'^m = Tr σ^m (m = 1, 2, 3) **sobre la red de Narain completa**, con momentos derechos. No
   separan los candidatos. Era de esperar, porque los candidatos no son físicamente distintos.
3. **Espectro ligero del vacío R389** (R412). De los 128 campos quirales, bajo
   su(2)⁶ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁶, 4 se los comen los vectoriales que ganan masa. Las reglas
   de selección solo permiten términos de masa **cúbicos**: 7 con el vev sin torcer y 6 con el de
   θ³. Con coeficientes genéricos, **20 campos ganan masa y 104 (270 estados) quedan ligeros**.
   El espectro ligero **no tiene anomalías** bajo el grupo no roto: ni cúbicas ni mixtas de
   u(1)⁶, ni gravitatorias, ni mixtas con cada factor no abeliano. su(3)_B conserva su índice:
   7 tripletes netos de un tipo y 1 sextete neto del tipo contrario. su(3)_A es vectorial.
4. **Estructura de tipo Modelo Estándar** (R413). **No hay doblete de quarks.** Ningún campo
   ligero está cargado a la vez bajo un su(3) y un su(2), así que no existe un (3, 2). Sí hay
   dos ingredientes sueltos:
   * cada uno de los seis su(2) tiene 18 dobletes ligeros, 14 de ellos sin pareja de carga
     opuesta bajo u(1)⁶: quiralidad de tipo «leptón», su(2) × u(1);
   * hay direcciones Y de u(1)⁶ que dan a todos los tripletes ligeros de su(3)_B hipercargas de
     quark singlete (1/3 o −2/3 para los antitripletes): 4 patrones de signos, con 2 parámetros
     libres cada uno.

   Es una **idea por comprobar**, no un resultado sobre el Modelo Estándar.

| Registro | Contenido | Confianza |
|---|---|---|
| R410 | Sin χ (marco original): su(3)_B en E₁, E₂, E₃ = 3 + 2·6̄, 6 + 2·3̄, 8 (+ singletes), igual que Kac; anomalía cúbica sin torcer −8, luego los torcidos son quirales bajo su(3)_B (+8; Kac: +6, 0, +2) | comprobado por código (álgebra en coma flotante sobre un álgebra exacta) + argumento estándar (cancelación de anomalías) |
| R411 | Los 12 χ dan espectros sin masa isomorfos (isometría entera del Cartan de g0 que fija t_A y B1); trazas de σ^m (m = 1, 2, 3) sobre la red de Narain completa no los separan | comprobado por código |
| R412 | Vacío R389: 4 comidos, 13 acoplamientos cúbicos permitidos, 20 masivos, 104 campos ligeros (270 estados); sin anomalías bajo su(2)⁶ ⊕ su(3)² ⊕ u(1)⁶; su(3)_B conserva 7 + 1 | comprobado por código (reglas de selección necesarias: el espectro ligero es una cota inferior de lo que queda ligero) |
| R413 | Sin dobletes de quarks (ningún campo bajo su(3) y su(2) a la vez); dobletes quirales bajo cada su(2) × u(1)⁶; direcciones de hipercarga de quark singlete para los tripletes de su(3)_B | heurístico (idea por comprobar) |

## 1. Lo básico

**Qué es χ y por qué importa.** El giro σ que define el orbifold, en el punto de Gepner, no es
una simple rotación de la red: mezcla corrientes. Para leer las cargas gauge de los estados
torcidos lo reescribimos (R330, R331) como «automorfismo de la red g' por una traslación de fase»:
σ' = ĝ'·e^{2πi s·p}. Aquí p es el momento y s un vector fijo, el desplazamiento. χ(p) = e^{2πi s·p}
es esa fase sobre la red fija I1. En la forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷, los datos de raíces fijan
χ salvo una dirección de orden 3: hay 12 candidatos (R399, R386). El su(3)_B quiral (R399) se
calculó con uno de ellos. Las preguntas eran dos: ¿se ve el su(3)_B sin χ?, y ¿los 12 candidatos
son modelos distintos?

**Anomalía cúbica de su(3).** Cada representación R de su(3) tiene un número A(R): A(3) = 1,
A(3̄) = −1, A(6) = 7, A(6̄) = −7, A(8) = 0. Para un fermión quiral de cuatro dimensiones, la suma
de A(R) sobre todos los fermiones izquierdos tiene que ser 0. Si no, la teoría es inconsistente.
Ejemplo: 7 antitripletes y 1 sextete dan 7 × (−1) + 7 = 0.

**Masas en un vacío con vevs.** En supersimetría N = 1, una masa para dos campos quirales X e Y
sale de un término del superpotencial X·Y·φ₁^a·φ₂^b, con φ₁ y φ₂ los campos con vev. Ese término
tiene que respetar todas las simetrías (§5). Cuando los campos toman sus vevs, X e Y ganan una
masa del orden de ⟨φ⟩^{a+b}. Si existe tal término para un par (X, Y), decimos que el par es
«masivo». Con coeficientes genéricos, el número de campos que ganan masa es el rango de la matriz
de masas.

## 2. R410: lo que se ve sin χ

**Método.** En el marco original, σ actúa sobre las 250 corrientes izquierdas (22 de Cartan y
228 raíces de A2 + A2 + E6 + E6 + E6) por el levantamiento estándar de g. No interviene χ
(`core_twelve.current_algebra`). Calculamos numéricamente:

* g0, el subálgebra fija por σ (dimensión 44); un Cartan h0 de g0 y las raíces de g0;
* los dos factores A2 de g0, distinguidos por su soporte. su(3)_A usa las 12 raíces de A2 + A2.
  su(3)_B usa 72 raíces, las de un E6;
* los pesos de h0 sobre los espacios propios E_j de σ (autovalor e(V_j)), que son los campos
  quirales sin torcer, y sus etiquetas de Dynkin bajo cada su(3). Después los descomponemos en
  irreps (`untwisted_su3_original`).

**Resultado** (convenio 3 = (1, 0); solo los signos relativos tienen sentido):

| | su(3)_B | su(3)_A |
|---|---|---|
| E₁ (43) | 3 + 2·6̄ + 28·1 | 43·1 |
| E₂ (38) | 6 + 2·3̄ + 26·1 | 38·1 |
| E₃ (44) | 8 + 36·1 | 8 + 36·1 |

Coincide **exactamente** con el marco de Kac (`untwisted_su3_kac`). Anomalía cúbica de su(3)_B
del sector sin torcer: E₁: 1 + 2 × (−7) = −13; E₂: 7 + 2 × (−1) = 5; E₃: 0. En total, **−8**.

**La consecuencia.** El espectro completo no tiene anomalías (R399, y es obligatorio en una cuerda
consistente). Por tanto los sectores torcidos aportan +8. Esto no depende de χ. Los sectores
torcidos son, pues, **necesariamente quirales bajo su(3)_B**. En el marco de Kac
(`su3b_sector_anomalies`) el +8 se reparte en +6 (θ ⊕ θ⁵), 0 (θ² ⊕ θ⁴) y +2 (θ³), todo en
tripletes. El total es 7 tripletes netos de un tipo y 1 sextete neto del otro: el «7 3̄ + 1 6» de
R399 con el convenio opuesto.

**Lo que falta.** La anomalía sola no fija el reparto. Si los sectores torcidos tuvieran
1 triplete + 1 sextete netos (1 + 7 = 8), el total sería vectorial. Distinguir 8·3 de 3 + 6 en
los sectores torcidos sin χ requiere los módulos torcidos de σ en el marco original. Habría que
hacer actuar los modos cero de las corrientes de g0 sobre los estados fundamentales torcidos
(construcción de Lepowsky). El sector θ tiene degeneración 6 y energía del vacío izquierdo
−1 + 5/6 = −1/6, así que el cálculo es finito. No está hecho.

Confianza: **comprobado por código** (álgebra numérica, tolerancia 10⁻⁶, sobre un álgebra exacta);
el paso «anomalía ⇒ torcidos quirales» es **argumento estándar**.

## 3. R411: los 12 candidatos de χ son el mismo modelo sin masa

**Un test más fuerte que el de R386, que tampoco separa.** R386 comparó Tr σ'^m = Tr σ^m sobre la
red puramente izquierda. Pero los 12 candidatos se diferencian, salvo Weyl, por una fase a lo
largo de B1. Una fase así podría verse en estados con parte derecha. Generalizamos a la red de
Narain completa (`full_twining`): sumamos sobre Γ^{g'^m} y Γ^{g^m} con momentos izquierdos y
derechos. Los osciladores y fermiones derechos son comunes a los dos lados y se cancelan.
Resolvemos por (h_L, h_R, carga de B1, p_R). Para m = 2, g² fija el plano derecho de B2; para
m = 3, g³ fija el de B3. Hasta h_L, h_R ≤ 1 (m = 3: 7 vectores originales frente a 1183 de Kac;
m = 2: 91 frente a 1603), **los 12 candidatos pasan** con error 0.

**Los espectros completos.** Para cada χ calculamos el espectro sin masa completo con sus pesos
de g0 (`candidate_spectrum`): los cinco sectores torcidos por (peso, r) y las corrientes sin
torcer por (peso, autovalor). Tras la reducción de Weyl de R386 quedan 5 clases. Sus espectros
**no son literalmente iguales**: en θ, θ², θ⁴ y θ⁵ cambian las cargas u(1). Pero todos los
invariantes que no dependen de la base coinciden: por sector y peso r, el multiconjunto de
(|μ|², μ·t_A, |μ_B1|²).

**La isometría** (`spectrum_isometry`). Buscamos un mapa lineal φ del Cartan de g0 (18
dimensiones, métrica de I1^*) que:

* conserve los productos escalares;
* lleve t_A (el de un candidato) a t_A (el del otro);
* lleve el espectro completo de uno al del otro, con sus etiquetas (sector, r).

Fijamos 18 pesos independientes de las clases más raras y buscamos sus imágenes, podando por la
matriz de Gram. Después comprobamos el resultado en **todos** los estados. Se encuentra en unos
20 nodos para cada una de las cuatro clases y para el χ guardado sin reducir. En todos los casos
φ es **entera** y tiene det ±1. Sobre B1 actúa como la identidad o como la reflexión
[[2, 3], [−1, −2]], una isometría de B1 (Gram [[12, −6], [−6, 4]]). Al terminar comprobamos los
12 candidatos originales directamente frente al primero.

**Lectura.** Un mapa así conserva todo lo que mide la física sin masa: grupo gauge, irreps,
cargas abelianas (salvo cambio de base), sectores, helicidades, la dirección anómala y por tanto
el término FI. Los 12 candidatos describen **el mismo espectro sin masa de cuatro dimensiones**.
El su(3)_B quiral, el vacío R389 y el espectro ligero de R412 valen para cualquiera de ellos. No
hemos comprobado los estados masivos ni los coeficientes de los acoplamientos. Que los 12 sean
la misma CFT completa es **idea por comprobar**. Lo más probable es que φ venga de un automorfismo
de la red de Narain que conmuta con g' y actúa sobre B1.

Confianza: **comprobado por código** (exacto en racionales; las trazas, en coma flotante con
error 0).

## 4. R412: el espectro ligero del vacío R389

**El vacío** (R389): dos vevs, singletes de su(3)_B. Uno es un estado sin torcer de E₃, con r_B =
(0, 0, 1); el otro es de θ³, con r_B = (½, 0, ½). Rompen el séptimo su(2) y el U(1) anómalo. φ₁
es el peso más alto de su doblete de su(2)_7 y φ₂ el más bajo.

**Paso 1: campos bajo el grupo no roto** (`unbroken_fields`). Agrupamos los 326 estados quirales
por (sector, r_B). Descomponemos cada grupo en irreps de su(2)⁶ ⊕ su(3)_A ⊕ su(3)_B y guardamos
las 8 cargas abelianas restantes (Cartan del su(2) roto y u(1)⁷). Salen **128 campos**.

**Paso 2: los campos comidos.** Se rompen 4 generadores (el Cartan de su(2)_7, sus dos raíces y
el U(1) anómalo). Cada uno se come un campo quiral: δφ = T·⟨φ⟩. Son φ₁, φ₂ y sus compañeros de
doblete de su(2)_7 (el peso de φ₁ menos la raíz y el de φ₂ más la raíz). Los cuatro existen en el
espectro y los quitamos.

**Paso 3: términos de masa** (`coupling`). X·Y·φ₁^a·φ₂^b, con a, b ≥ 0 y a + b ≥ 1, está
permitido si:

1. X e Y son conjugados bajo el grupo no roto (irreps conjugadas y cargas u(1)⁶ opuestas);
2. las 8 cargas abelianas suman −(a q(φ₁) + b q(φ₂)). Esto es invariancia gauge completa, y como
   q(φ₁) y q(φ₂) son independientes, fija a y b;
3. los sectores suman 0 módulo 6 (giro ℤ6);
4. si es cúbico (a + b = 1), los momentos H bosónicos suman (1, 1, 1).

Son las reglas de R389. **Solo pasan términos cúbicos**: 7 con φ₁ y 6 con φ₂. Ningún término de
grado ≥ 4 pasa las reglas.

**Paso 4: rango genérico** (`light_spectrum`). Matriz de masas simétrica con coeficientes al azar
(semilla fija) en las entradas permitidas. Los campos ligeros son el núcleo, bloque a bloque por
números cuánticos no rotos. Resultado: **20 campos ganan masa; quedan 104 campos ligeros, 270
estados.**

**Comprobaciones** (`light_checks`), todas exactas:

* anomalías cúbicas de u(1)⁶ (los 216 coeficientes Σ q_a q_b q_c): 0;
* u(1)–gravedad (Σ q_a): 0;
* mixtas T(R)·q_a con cada uno de los ocho factores no abelianos: 0;
* su(3)_B: 5 tripletes y 12 antitripletes ligeros más un sextete (convenio de §2): 7 netos y 1
  sextete, anomalía 7 − 7 = 0. El índice de R389 no se mueve, como debía;
* su(3)_A: 6 + 6, vectorial.

**El espectro ligero** (dimensiones bajo (su(2)⁶, su(3)_A, su(3)_B); se omiten las cargas u(1)⁶,
que están en el código):

* no abeliano «grande»: 1 (8 de su(3)_A), 1 (8 de su(3)_B), 1 (6 de su(3)_B), 5 tripletes y
  12 antitripletes de su(3)_B, 6 tripletes y 6 antitripletes de su(3)_A;
* su(2): 18 dobletes de cada uno de los seis su(2) (contados con la dimensión del resto), entre
  ellos dos campos (2, 2, 2) bajo tres su(2) y varios (2, 2);
* el resto, singletes.

Confianza: **comprobado por código**. Las reglas de selección son necesarias, no completas: con
reglas adicionales (simetrías solo derechas, R175) habría **menos** términos de masa. Así que 104
es una **cota inferior** de los campos que quedan ligeros. Los coeficientes reales tampoco están
calculados: algún acoplamiento permitido podría anularse.

## 5. R413: ¿hay algo parecido al Modelo Estándar?

Siguiendo la indicación del propietario, los estados extra son una pregunta abierta, no un
defecto. Lo que buscamos es si hay una estructura reconocible.

* **No hay dobletes de quarks.** En el Modelo Estándar, los quarks izquierdos son (3, 2): color y
  SU(2)_L a la vez. Aquí ningún campo ligero tiene carga bajo un su(3) y un su(2) a la vez
  (`bifundamentals` vacío). Si el color es su(3)_A o su(3)_B y SU(2)_L es uno de los su(2), no
  hay quarks izquierdos.
* **Quiralidad de tipo su(2) × u(1).** Para cada uno de los seis su(2) hay 18 dobletes ligeros.
  De ellos, 14 tienen cargas u(1)⁶ sin pareja opuesta, en 7 clases. Eso es quiralidad bajo
  su(2) × u(1), la del sector débil (los leptones izquierdos son dobletes con hipercarga −½ sin
  pareja). Que sobreviva para una sola dirección Y depende de Y.
* **Hipercargas de quark singlete.** Buscamos direcciones Y de u(1)⁶ que den a cada triplete
  ligero de su(3)_B la hipercarga de un quark singlete: −1/3 o 2/3 para el 3, y 1/3 o −2/3 para
  el 3̄ (`hypercharge_candidates`). Hay 4 patrones de signos que funcionan, cada uno con 2
  parámetros libres. En dos de ellos (uno y su opuesto, Y → −Y), con los parámetros a 0, todos
  los campos ligeros tienen carga en {0, ±1/3, ±1/2, ±2/3, ±1}. Para su(3)_A hay 18 patrones.

Lectura: hay piezas sueltas (antiquarks singletes posibles, dobletes quirales), pero no el
ensamblaje del Modelo Estándar. El su(3) quiral de este vacío **no** se comporta como el color: el
color del Modelo Estándar es vectorial. Una alternativa que queda abierta es leer su(3)_B como un
grupo débil ampliado. Si se rompe a su(2) × u(1), el 3̄ da 2 + 1 y el índice 7 se convierte en
dobletes quirales, como en los modelos 3-3-1. **Idea por comprobar.**

Confianza: **heurístico**. Las hipercargas tienen parámetros libres y no las fija ninguna
condición de la cuerda (normalización, anomalías mixtas con Y): está por hacer.

## 6. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* la cancelación de anomalías en cuatro dimensiones y los valores A(R) de su(3) (por ejemplo,
  Weinberg, *The Quantum Theory of Fields II*, §22.4);
* el mecanismo de Higgs supersimétrico (un quiral comido por cada generador roto) y las masas
  por términos del superpotencial con vevs (método estándar en orbifolds, como en R175, R200);
* los módulos torcidos de las álgebras de vértices de red (Lepowsky, Proc. Natl. Acad. Sci. 82
  (1985) 8295, no releído), para el paso siguiente de R410;
* los modelos 3-3-1 como extensión del grupo débil (Pisano y Pleitez, Phys. Rev. D46 (1992) 410;
  Frampton, Phys. Rev. Lett. 69 (1992) 2889; no releídos), solo como comparación.

**Nuestro** (sin búsqueda en la literatura): la comprobación sin χ del sector sin torcer, el
argumento de anomalía para los sectores torcidos, las isometrías entre los 12 candidatos, el
espectro ligero del vacío R389 y su comparación con el Modelo Estándar.

## 7. Lo que no está hecho

* **Sectores torcidos sin χ.** Construir los modos cero de g0 sobre el sector θ en el marco
  original (Lepowsky) y decidir entre «8 tripletes» y «triplete + sextete». Es la confirmación
  completa del su(3)_B quiral.
* Que los 12 candidatos sean la misma CFT completa: encontrar el automorfismo de la red de Narain
  que induce φ.
* Coeficientes de los acoplamientos cúbicos y reglas de selección completas (simetrías solo
  derechas). Solo pueden **aumentar** el espectro ligero.
* Objetivo 4 del encargo, no empezado: ¿hay en la familia de R399 una forma con su(2) × u(1)
  quiral bajo un único U(1) y con bifundamentales (3, 2)?

## Siguiente paso

1. Lepowsky en el sector θ de la forma equilibrada: degeneración 6, energía del vacío izquierdo
   −1/6, 78 fermiones izquierdos. Hay que calcular los modos cero de las corrientes de su(3)_B
   (sumas de órbita de raíces ⊥ B1) sobre ese espacio finito. Si da −6 tripletes netos, el su(3)_B
   quiral queda confirmado sin χ en el 75 % de su anomalía torcida.
2. Recorrer la familia de formas de R399 buscando campos bifundamentales (3, 2) en el espectro
   ligero: es la condición mínima para tener quarks del Modelo Estándar.

## Referencias

* S. Weinberg, *The Quantum Theory of Fields II*, Cambridge University Press, §22.4.
* J. Lepowsky, Proc. Natl. Acad. Sci. USA 82 (1985) 8295 (no releído).
* F. Pisano, V. Pleitez, Phys. Rev. D46 (1992) 410, arXiv:hep-ph/9206242 (no releído).
* P. H. Frampton, Phys. Rev. Lett. 69 (1992) 2889 (no releído).
* Para R385–R389: [core-18.md](core-18.md); R330–R334, R399: [core-14.md](core-14.md); R175:
  [astra-line9.md](astra-line9.md).

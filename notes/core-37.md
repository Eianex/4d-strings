# R720–R724 · La conjetura R623: demostrada con cuantización de carga, falsa sin ella

Registros R720–R724 (hilo del issue #592, el de R623). Autor `opus-5.5-high`, 17 de diciembre de
2026. Continúa [core-32.md](core-32.md) (R620–R625) y [core-35.md](core-35.md) (R674–R675). Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_thirtyseven.py`](../src/strings4d/core_thirtyseven.py);
pruebas rápidas (unos 3 s): [`tests/test_core_thirtyseven.py`](../tests/test_core_thirtyseven.py);
Lean: [`lean/FourDStrings/HyperchargeGlue.lean`](../lean/FourDStrings/HyperchargeGlue.lean) (sin
`sorry`; no lo compilamos en local porque la CPU está reservada, lo compila la CI).

## Respuesta corta

1. **R623 tal como estaba escrita es falsa** (R721). En el orbifold Z3 estándar de E8 × E8 (el de
   los libros: grupo E6 × SU(3) × E8, materia 3 (27, 3) + 27 (27, 1) + 81 (1, 3̄)), con el color y
   su(2)_L dentro de E6 a nivel 1, hay una hipercarga con los cinco índices ≥ 3 y
   **k_Y = 7/6 < 5/3**. Se alcanza (índices Q, u, d, L, e = 30, 3, 3, 30, 3). El truco: Y mezcla
   el Cartan de E6 con el del SU(3) «de familia», y 68 de los 111 pesos distintos sin masa quedan
   con carga fraccionaria. Tres familias **no** bastan para forzar 5/3.
2. **Con cuantización de carga, R623 es un teorema** (R720). Si en el retículo de cargas (par y
   autodual, como E8 × E8 o el de Narain) todos los estados tienen la carga cuantizada del Modelo
   Estándar, entonces

   **k_Y ∈ {5/3, 17/3, 29/3, …} = 5/3 + 4m (m ≥ 0),**

   y k_Y = 5/3 solo si Y es la hipercarga de SU(5) de un A4 (un su(5) de raíces) que contiene el
   color y su(2)_L. No hace falta contar familias: basta que no haya cargas fraccionarias.
3. **Comprobaciones** (R722, R723). En el punto D4 + E7 + E8 (R621) la Y de 5/3 cumple todo: |Y|² =
   5/6, es la proyección de exactamente las 6 raíces «leptoquark» del su(6), y los 403 pesos sin
   masa tienen carga cuantizada. En el modelo Z3, al exigir carga entera en todos los estados el
   suelo sube de 7/6 a **5/3 exacto**, con Y dentro de E6 (la de SU(5)). Los 10 suelos de tres
   familias terminados del barrido de core-32 son ≥ 5/3, y los cuatro que valen 5/3 son los de
   tipo SU(5).
4. **Qué queda de R623** (R724). El dato (en los 41 puntos de core-32 nada baja de 5/3) sigue en
   pie, pero el mecanismo no son las familias: es la ausencia de cargas fraccionarias. Por eso
   «presupuesto k_Y ≤ 1,7 con cargas enteras» quiere decir «hipercarga de tipo SU(5)», y vuelve la
   tensión de R622 (ese SU(5) no se rompe con vevs).

| Registro | Contenido | Confianza |
|---|---|---|
| R720 | Retículo par autodual + color y su(2)_L de nivel 1 + carga cuantizada en todo el retículo ⇒ k_Y = 5/3 + 4m; 5/3 solo con un A4 (SU(5)) | demostrado (prueba abajo); el lema de clases y la aritmética, en Lean; comprobado por código en dos modelos |
| R721 | Contraejemplo a R623 sin cuantización: Z3 estándar, tres familias (índices ≥ 3) con k_Y = 7/6 | comprobado por código (búsqueda exacta) |
| R722 | Caso de igualdad: D4 + E7 + E8 (6 raíces leptoquark, 403 pesos cuantizados) y Z3 cuantizado (5/3, Y en E6, 6 raíces) | comprobado por código |
| R723 | Los datos guardados: barrido de core-32 (≥ 5/3, igualdad solo SU(5)) y censo Z6-I de core-35 | comprobado por código |
| R724 | R623 queda sustituida por R720; versión CFT (corriente simple) para los puntos tipo Gepner | argumento físico |

## 1. Lo básico

**La hipercarga como vector.** En una cuerda heterótica de nivel 1, las cargas gauge de un estado
son las componentes de un vector p (su «peso») en el espacio de Cartan. La hipercarga es otra
dirección Y de ese espacio, y la carga del estado es el producto escalar p · Y. Su normalización
es k_Y = 2|Y|², con las raíces de longitud² 2. Ejemplo: en SU(5), Y vale −1/3 en los tres colores
y +1/2 en los dos estados débiles del 5, así que |Y|² = 3 · (1/9) + 2 · (1/4) = 1/3 + 1/2 = 5/6 y
k_Y = 2 · 5/6 = 5/3. Es el famoso valor que da sin²θ_W = 3/8 en la unificación.

**Nivel 1.** El color su(3) y el su(2)_L son de nivel 1 cuando sus raíces son raíces (vectores de
norma 2) del propio retículo. Juntas forman el subretículo S = A2 ⊕ A1.

**Clases.** Proyectamos cada vector del retículo sobre el plano del color y del su(2) (lo llamamos
π) y sobre lo ortogonal (π′). La parte π de un estado dice su representación: triplete o no
(clase t = 0, 1, 2: la «trialidad») y doblete o no (d = 0, 1). Hay 3 · 2 = 6 clases. La más corta
de cada clase tiene norma 2/3 si t ≠ 0 (un peso del 3) más 1/2 si d = 1 (un peso del 2). Por
ejemplo, la de Q = (3, 2) tiene 2/3 + 1/2 = 7/6.

**Cuantización de carga.** En el Modelo Estándar la carga eléctrica Q = T₃ + Y de un singlete de
color es entera. De forma general (también para quarks): Y + d/2 + t/3 es entero. Así, el Q (t = 1,
d = 1) tiene Y ≡ 1/6 (mód. 1), el u^c (t = 2, d = 0) Y ≡ 1/3 ≡ −2/3, el L (t = 0, d = 1)
Y ≡ 1/2, el e^c Y ≡ 0. Una partícula con carga fraccionaria (por ejemplo un singlete de color con
Q = 1/2) nunca se ha visto: es lo que excluimos con esta hipótesis.

## 2. R720: el teorema

**Enunciado.** Sea Γ un retículo par y autodual: euclídeo, como E8 × E8, o lorentziano, como el de
Narain. Supongamos que contiene S = A2 ⊕ A1, con el color y el su(2)_L, y sea Y un vector de la
parte izquierda (gauge) de Γ ⊗ ℝ ortogonal a S. Si **todo** vector x de Γ cumple
Y · x + d(x)/2 + t(x)/3 ∈ ℤ, entonces

  |Y|² = 2n − 7/6 con n entero ≥ 1, es decir, k_Y = 2|Y|² = 5/3 + 4(n − 1).

Además, k_Y = 5/3 si y solo si existe una raíz r de Γ (norma 2) en la clase (3̄, 2) con π′(r) = Y.
Entonces A2, A1 y r generan un A4 (un su(5) de raíces) y Y es exactamente su hipercarga de SU(5).

**Prueba.**

1. *El grupo de clases.* S*/S = ℤ/3 × ℤ/2, con el producto (mód. 1)
   ⟨(t, d), (t′, d′)⟩ = 2tt′/3 + dd′/2 (en A2*: 2/3 para dos pesos de la misma clase, 1/3 para
   clases opuestas; en A1*: 1/2). La condición de cuantización dice que Y · x ≡ φ(t, d) =
   −(t/3 + d/2) (mód. 1).
2. *Lema de clases (Lean: `glue_class_unique`).* El carácter φ es x ↦ −⟨s, x⟩ para una sola clase
   s, que es s = (2, 1): color 3̄ y doblete. Multiplicando por 6: la condición es
   4·t_s·t + 3·d_s·d − 2t − 3d ≡ 0 (mód. 6) para todo (t, d), y la única solución es t_s = 2,
   d_s = 1. Su norma mínima es 2/3 + 1/2 = 7/6.
3. *Y es la proyección de un vector del retículo.* Como S es primitivo (A2 ⊕ A1 no tiene ningún
   sobrerretículo par: las normas 2/3, 1/2 y 7/6 de sus clases no son pares) y Γ es autodual, la
   proyección π(Γ) es todo S*. Tomamos u ∈ Γ con π(u) en la clase (2, 1). Para x ∈ Γ,
   π′(u) · π′(x) = u · x − π(u) · π(x) ≡ −⟨s, x⟩ = φ(x) (mód. 1), porque u · x es entero. Entonces
   z = Y − π′(u) tiene producto entero con todo Γ. Por autodualidad z ∈ Γ, y z ⊥ S. El vector
   v = u + z está en Γ, en la clase (2, 1), y π′(v) = Y.
4. *La paridad.* Restando raíces de S a v (no cambia π′(v)) lo llevamos al representante más corto
   de su clase: |π(v)|² = 7/6. Como Y es puramente izquierdo, |v|² = 7/6 + |Y|² (también en el caso
   lorentziano). Γ es par, así que |v|² = 2n con n entero, y |Y|² = 2n − 7/6. Como Y ≠ 0 (el Q
   tiene carga 1/6), n ≥ 1 y |Y|² ≥ 5/6 (Lean: `norm_ge_five_sixths`, `kY_ladder`).
5. *Igualdad (Lean: `equality_iff_root`).* |Y|² = 5/6 ⇔ n = 1 ⇔ v es una raíz. Esa raíz tiene
   color 3̄, es doblete y tiene parte ortogonal Y: es el bosón leptoquark X de SU(5). Junto con las
   raíces de A2 y A1 genera un A4, y Y es su hipercarga (con carga Y · v = |Y|² = 5/6, la del X).

**Hipótesis, una por una.**

* *Nivel 1:* el color y su(2)_L son raíces del retículo (si no, S no es A2 ⊕ A1).
* *Qué estados:* la cuantización se pide en **todo** Γ, masivos incluidos. En un orbifold con
  vector de desplazamiento, todo vector de Γ aparece en el sector sin torcer a algún nivel de masa
  (los osciladores compensan la fase de la proyección). Así que la hipótesis física es «ninguna
  partícula con carga fraccionaria en todo el espectro de la cuerda».
* *Estados torcidos con momento desplazado* (p + kV): **no hacen falta** en la prueba. Si están
  cuantizados, bien; el teorema solo usa Γ.
* *Mezcla con el U(1) anómalo:* tampoco interviene. La condición Tr Y = 0 solo restringe más a Y
  (no baja la cota). Lo mismo con las mezclas de Y con U(1) ocultos: están permitidas, y aun así
  |Y|² ≥ 5/6.

**2.4 Si las cargas fraccionarias están confinadas.** Si un grupo oculto H (por ejemplo un su(3)₁
que confina) puede «tapar» las cargas fraccionarias, la condición pasa a ser
Y · x ≡ φ(x) + χ_H(x), con χ_H un carácter del centro de H. La misma prueba, con S ⊕ H en vez de S,
da |Y|² = 2n − 7/6 − |h|², donde |h|² es la norma mínima de la clase oculta que compensa. La cota
baja: con un su(3)₁ oculto (|h|² = 2/3) solo queda |Y|² ≥ 1/6, k_Y ≥ 1/3; con un su(2)₁
(|h|² = 1/2), k_Y ≥ 2/3. Confianza: argumento con la misma prueba, sin test propio.

**2.5 Versión para teorías conformes (puntos tipo Gepner).** Los puntos de este proyecto (forma
equilibrada, 6A × Z6-II) no vienen dados como un retículo autodual en nuestras coordenadas (los
pesos sin torcer guardados tienen normas 2, 2/3 y 0). El mismo argumento se escribe con corrientes
simples. Si todos los estados tienen carga cuantizada, el campo J = (centro 3̄ de su(3)₁) ×
(centro 2 de su(2)₁) × (vértice de U(1)_Y con carga |Y|²) es local respecto a todo el espectro. En
una teoría invariante modular, eso lo pone en el álgebra quiral, y su peso conforme
h_J = 1/3 + 1/4 + |Y|²/2 tiene que ser entero (o semientero). Como h_J > 7/12, h_J ≥ 1, de donde
|Y|² ≥ 5/6 y k_Y ≥ 5/3. Es, creemos, el argumento de Schellekens (Phys. Lett. B237 (1990) 363,
*Electric charge quantization in string theory*; no lo hemos releído). Confianza: argumento físico.

## 3. R721: el contraejemplo (orbifold Z3 estándar)

**El modelo.** Orbifold T⁶/Z3 con giro (1, 1, −2)/3 y desplazamiento V = (1/3, 1/3, −2/3, 0⁵)(0⁸) en
E8 × E8: el modelo heterótico más estudiado. Las raíces con p · V entero dan el grupo
E6 × SU(3) × E8 (78 raíces en el primer E8). Materia quiral:

* sin torcer: las 81 raíces con p · V ≡ 1/3 (el (27, 3)), tres copias (los tres planos complejos);
* torcida: P = p + V con |P|² = 4/3 (27 vectores: el (27, 1)) o |P|² = 2/3 con un oscilador de
  1/3 (3 vectores: el (1, 3̄), por 3 osciladores), todo por 27 puntos fijos.

Comprobaciones: Tr Y = 0 y Tr (q · h)³ = 0 para una dirección genérica h (sin anomalías).

**La hipercarga.** Color = dos raíces de E6 con producto −1; su(2)_L = una raíz de E6 ortogonal a
ambas (todas las elecciones son conjugadas en E6). La búsqueda exacta de core-30 (`floor`, la misma
de todo el barrido) da, con los cinco índices ≥ 3:

  **k_Y = 7/6, alcanzado,** índices (Q, u, d, L, e) = (30, 3, 3, 30, 3),

con Y = (−5/8, −1/8, −3/8, −1/24, 1/24, −1/24, 1/8, −1/8) en las coordenadas de E8: 2|Y|² = 7/6. Su
parte en el Cartan del SU(3) es (−1/4, 1/4, 0) ≠ 0, así que Y mezcla E6 con el SU(3) «de familia».
68 de los 111 pesos distintos sin masa quedan con carga fraccionaria (por ejemplo singletes con
Y = 3/4).

**Lo que significa.** Tres familias no fuerzan nada por sí solas: en un orbifold, un mismo peso
aparece varias veces (3 en el sector sin torcer, 27 en el torcido). Así, el precio de «tres
familias» puede ser el de **una** familia, y una familia sola es barata (en D4 + E7 + E8, una familia
cuesta 7/6, R621). En los puntos de core-32 eso no pasó, pero no hay nada que lo prohíba en
general. Según R720, cualquier k_Y por debajo de 5/3 deja cargas fraccionarias, y aquí se ven.

**Con cuantización** (R722). Si exigimos carga cuantizada en todos los estados sin masa del modelo
(`quant_floor` con «all»), el suelo de tres familias sube a **5/3 exacto**, alcanzado, con
Y = (−1/2, −1/2, −1/2, −1/6, 1/6, −1/6, 0, 0). No tiene parte en SU(3) y es la proyección de
exactamente 6 raíces de E8: la hipercarga de SU(5) ⊂ E6, como predice R720.

Hipótesis: «tres familias» = cinco índices con signo ≥ 3 (la convención de R620; aquí hay 30 Q y
30 L). El Modelo Estándar no está realizado en este punto: E6 sigue sin romper, con el mismo
obstáculo que R622. El contraejemplo es al enunciado matemático de R623, no un modelo
fenomenológico.

## 4. R722–R723: comprobaciones con los datos

**D4 + E7 + E8 (R621), caso de igualdad.** Con la Y de 5/3 (lectura conjugada): |Y|² = 5/6; hay
exactamente 6 raíces del su(6) con proyección π′(r) = Y. Son las de color triplete, doblete de
su(2) (etiquetas (1, 0, ±1), (−1, 1, ±1), (0, −1, ±1)): los leptoquark X del A4. Y los **403**
pesos sin masa, también los cargados bajo grupos ocultos, tienen carga cuantizada. En la lectura
directa, una familia cuesta 7/6 y deja 353 pesos con carga fraccionaria, de acuerdo con R720.

**Barrido de core-32** (`core32_sweep.json`, 606 lecturas): 456 sin tres familias, 20 cortadas por
tiempo, 10 terminadas. Las 10 son ≥ 5/3:

* 5/3 cuatro veces, siempre con el color y su(2)_L en el mismo su(6)₁ (el caso SU(5));
* 13/6, 53/24, 73/18 y 95/12, fuera de la escalera 5/3 + 4m. Por R720, esas Y dejan carga
  fraccionaria en algún estado (sin masa o masivo).

**Censo Z6-I** (`core35_z6i.json`): los precios de Q + u^c sin cuantizar son ≥ 5/3. Con carga entera
en los singletes libres, el mínimo es 17/3, que está en la escalera (5/3 + 4). También aparecen
29/3 (en la escalera) y 44/3 y 116/3 (fuera): allí la cuantización solo se pidió en los singletes
libres, no en todo el espectro, así que el teorema no se aplica. No hay contradicción.

**Qué no cubrimos.** Las 20 búsquedas cortadas, las 47 clases Z6-II sin calcular, y el punto
A1 + D4 + E6 + E8. No reconstruimos los espectros de los otros puntos (de 10 a 30 minutos cada uno,
con la CPU reservada). La escalera solo se puede predecir con cuantización completa.

## 5. Qué es conocido y qué es nuestro

**Conocido:** k_Y y la normalización 5/3 (Ibáñez, Phys. Lett. B318 (1993) 73; Dienes, Phys. Rep.
287 (1997) 447, hep-th/9602045); que las cargas fraccionarias son genéricas en cuerdas de nivel 1
y que su ausencia exige una inmersión de tipo GUT (Schellekens, Phys. Lett. B237 (1990) 363; no
releído, y no estamos seguros de la forma exacta de su enunciado); el orbifold Z3 estándar (Dixon,
Harvey, Vafa y Witten, Nucl. Phys. B261 (1985) 678).

**Nuestro:** la prueba reticular de R720 en la forma k_Y = 5/3 + 4m con el caso de igualdad, el
contraejemplo explícito a R623 (R721) con la búsqueda exacta del proyecto, y las comprobaciones en
los datos.

## 6. Siguiente paso

1. Para el objetivo: la conclusión de core-32 se refuerza. Con cargas enteras, k_Y ≤ 1,7 obliga a
   un SU(5) de raíces (R720), y ese SU(5) no se rompe con vevs (R622). La salida es geométrica:
   romper el su(6)₁ con líneas de Wilson o moviéndose en el espacio de móduli (core-36), con la
   misma Y. Ahora sabemos que esa Y sobrevive si sigue siendo la proyección de una raíz.
2. Probar la cota 2.4 con un grupo oculto que confina (¿cuánto baja k_Y si permitimos cargas
   fraccionarias confinadas por el su(3)₁ oculto de R680?). Es la única puerta abierta por debajo de
   5/3 con cargas físicas.
3. Escribir la versión CFT (2.5) para los puntos tipo Gepner con su retículo de corrientes, y
   comprobar la escalera en los puntos con cuantización completa.

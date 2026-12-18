# R1100–R1107 · Frente A-1: la regla del 4 escrita directamente en 4D, en el lado supersimétrico

Registros R1100–R1107 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a.py`](../src/strings4d/front_a.py); pruebas rápidas:
[`tests/test_front_a.py`](../tests/test_front_a.py) (menos de 1 s); Lean:
[`lean/FourDStrings/FrontA.lean`](../lean/FourDStrings/FrontA.lean), sin `sorry`. Parte de
[permutation-twist-mechanism.md](permutation-twist-mechanism.md),
[leech-spacetime-test.md](leech-spacetime-test.md), [intrinsic-core-status.md](intrinsic-core-status.md)
(R134) y [core-66.md](core-66.md).

## La idea en un párrafo

Hasta ahora la regla del 4 vivía en el lado **bosónico** de la cuerda heterótica: una permutación de
orden 6 (6A = 1²2²3²6²) de los 24 bosones transversos, cuyos ciclos de longitud 1, 2, 3 y 6 dan los
términos 1/24, 1/48, 1/72 y 1/144. Aquí la escribimos en el lenguaje propio de las cuerdas
construidas directamente en 4D (fermiones libres de Kawai–Lewellen–Tye y de
Antoniadis–Bachas–Kounnas) y encontramos que **la regla del 4 vive con más naturalidad en el lado
supersimétrico** (el lado «derecho», con supersimetría de hoja de mundo). Allí no hace falta una
permutación de orden 6: basta una de orden **3**, porque el primo 2 ya lo pone la propia
supersimetría de la hoja de mundo. Los cuatro términos de la conversación de origen pasan a ser
**cuatro campos concretos**:

| término | campo | de dónde sale el número |
|---|---|---|
| 1/24 | X, una dirección transversa del espacio-tiempo | un bosón libre tiene energía de vacío −1/24 |
| 1/48 | ψ, su compañero fermiónico (sector NS) | un fermión real con condición antiperiódica: −1/48 |
| 1/72 | un bosón en una cuerda 3 veces más larga | 3 bosones internos permutados en ciclo: −1/(24·3) |
| 1/144 | un fermión NS en una cuerda 3 veces más larga | 3 fermiones internos permutados en ciclo: −1/(48·3) |
| 1/6 (término inicial) | el primer modo de ese último fermión | modos (n + ½)/3: el primero es ½ · ⅓ = 1/6 |

Con dos direcciones transversas (D − 2 = 2):
1/6 − 2·(1/24 + 1/48 + 1/72 + 1/144) = 1/6 − 2·(1/12) = 0. El primer nivel excitado no tiene masa
exactamente en D = 4. Es la fórmula de la conversación de origen, término a término, con campos
corrientes y sin espines raros: los números fraccionarios son **modos de la hoja de mundo**, no
espines del espacio-tiempo (dirección 2 del propietario).

## 1. Lo básico

**Energía de vacío.** En el gauge de cono de luz, cada campo libre de la hoja de mundo aporta una
energía de punto cero. Un bosón aporta −1/24 (es −½ · 1/12, y 1/12 sale de la suma regularizada
1 + 2 + 3 + … = −1/12). Un fermión real antiperiódico (sector NS) aporta −1/48, y uno periódico
(sector R) +1/24. Un estado no tiene masa cuando la energía de vacío más las excitaciones suma 0.

**Ciclos («cuerdas largas»).** Si d copias de un campo se permutan en ciclo al dar la vuelta a la
cuerda (X₁ → X₂ → … → X_d → X₁), equivalen a **un solo** campo sobre una cuerda d veces más larga:
sus modos van de 1/d en 1/d y su energía de vacío se divide por d. Un ciclo de d bosones aporta
−1/(24d) (ya demostrado en Lean, `cycle_zero_point`).

**Supercampo.** En el lado supersimétrico cada dirección transversa es una pareja (X^i, ψ^i), un
«supercampo». La supercorriente de la hoja de mundo es T_F = Σ ψ^i ∂X^i. Una simetría que la respete
tiene que mover ψ^i igual que X^i. En la cuerda heterótica en cono de luz hay **8** supercampos
transversos a la derecha (carga central 8 · 3/2 = 12) y **24** bosones a la izquierda (carga central
24). Son los recuentos de consistencia «26» y «10»; aquí no los leemos como dimensiones reales, sino
como contenido cuántico interno (dirección del propietario del 17 de diciembre).

## 2. R1100: los ciclos en lenguaje de fermiones

| Afirmación | Confianza |
|---|---|
| **F1.** d fermiones NS complejos permutados en ciclo, con el levantamiento cuya potencia d-ésima es −1, tienen desfases (2k+1)/(2d), k = 0,…,d−1, y energía de vacío −1/(24d): exactamente la de d bosones en ciclo. Es un fermión NS sobre una cuerda d veces más larga. | demostrado en Lean (`long_cycle_energy`) y comprobado por código |
| **F2.** Si los fermiones reales se permutan **igual** que sus bosones compañeros (lo que exige T_F), un ciclo de longitud impar ℓ da −1/(48ℓ), y uno de longitud par da **+1/(24ℓ)**: el fermión vuelve periódico sobre la cuerda larga. | comprobado por código, exacto |
| **F3.** Por tanto un ciclo de ℓ supercampos aporta −1/(16ℓ) si ℓ es impar y **exactamente 0** si ℓ es par: bosón y fermión se cancelan. | demostrado en Lean (caso impar, `superfield_odd_cycle`) y comprobado por código |

F1 dice qué es la permutación 6A en el lenguaje de KLT: un **vector de condiciones de contorno** con
desfases racionales. La permutación desaparece como tal, y queda una lista de fases sobre 22
fermiones complejos: ±1/2 en los ciclos de longitud 2; 0 y ±2/3 en los de longitud 3; ±1/6, ±1/2 y
±5/6 en los de longitud 6 (en la convención α = 2a − 1, con α = 0 para NS). **Las fracciones 1/3 y
1/6 son ahora fases de fermiones libres.** Con la fórmula de energía de KLT,
E = −1 + Σ α²/8 = −1 + 5/6 = −1/6, igual que con bosones.

F3 es el punto clave: **en el lado supersimétrico los ciclos pares no cuentan**. El primo 2 no puede
entrar en la permutación porque ya está dentro, en el modo semientero del fermión NS.

## 3. R1101–R1102: la regla del 4 en el lado supersimétrico

**R1102 (comprobado por código, exacto).** Recorremos todas las permutaciones de los 8 supercampos
transversos (22 formas de ciclos) y pedimos:

1. que respete T_F (automático con el levantamiento de F2);
2. que sea **par** (de determinante +1). Una permutación impar cambia la quiralidad del espinor de
   SO(8) que selecciona la proyección GSO (8_s ↔ 8_c), así que no es simetría de la teoría proyectada;
3. que su sector torcido tenga el **primer nivel sin masa** (P1: energía de vacío + primer modo = 0);
4. que los supercampos fijos sean el espacio-tiempo (D − 2 = número de fijos).

Solo quedan tres: **1⁸ → D = 10** (sin giro: la supercuerda corriente), **1²3² → D = 4** y
1·7 → D = 3. La única solución impar es 1⁴4 (D = 6), descartada por el punto 2. Con los primos 2 y 3
y un giro no trivial, **solo queda 1²3²: D = 4**.

Lectura: cada una de las dos direcciones transversas X^i lleva asociado un ciclo de 3 supercampos
internos (2 + 2·3 = 8). La energía del sector torcido es −(2/16)(1 + 1/3) = −1/6, y el primer modo
del fermión del ciclo de 3 es 1/6 (R1101, Lean `super_rule`, `four_terms`, `intercept_product`).
Además, el estado sin masa λ_{−1/6}|σ⟩ lleva **un** fermión, y por eso sobrevive a la proyección GSO
del sector NS.

## 4. R1103: los dos lados de la heterótica coinciden, y 6A queda forzada

En la cuerda heterótica el sector torcido de un mismo elemento g = (π_izq | π_der) necesita **ajuste
de niveles**: las energías de vacío izquierda y derecha deben encajar. Pedimos lo más simple:

* P1 a los dos lados (primer nivel sin masa a izquierda y a derecha);
* E_izq = E_der (el estado fundamental torcido equilibrado);
* el mismo número de direcciones fijas, D − 2, a los dos lados.

**Resultado (comprobado por código, exacto, sobre las 1575 formas de 24 y las 22 de 8):** solo hay
tres parejas, (1⁸2⁸ | 1⁸) con D = 10, **(6A | 1²3²) con D = 4** y (1·2·7·14 | 1·7) con D = 3. En las
tres, el orden izquierdo es el doble del derecho. Con los primos 2 y 3 y un giro derecho no trivial,
la pareja es única: **6A no se elige; la impone el lado supersimétrico.**

**Por qué el orden se duplica (demostrado en Lean).** Para M impar, σ(2M) = 3σ(M), donde σ(n) es la
suma de los divisores de n. Por ejemplo, σ(3) = 1 + 3 = 4 y σ(6) = 1 + 2 + 3 + 6 = 12 = 3 · 4. Las
reglas uniformes son m·σ(2M) = 24 a la izquierda y m·σ(M) = 8 a la derecha, y como 24 = 3 · 8 son
**la misma ecuación** (`sigma_two_mul_odd`, `heterotic_uniform`). El factor 3 entre los 24 bosones y
los 8 supercampos es σ(2) = 1 + 2: el primo 2 que la izquierda necesita en la permutación, la
derecha lo obtiene de la supersimetría.

La primera fila, (1⁸2⁸ | 1⁸) en D = 10, es la propia cuerda heterótica: el vacío NS derecho (−1/2)
coincide con el vacío de la forma 2A a la izquierda. Es la conocida inmersión de la supercuerda en
la cuerda bosónica (Casher–Englert–Nicolai–Taormina, Phys. Lett. B 162 (1985) 121; Lerche–Lüst–
Schellekens, Nucl. Phys. B 287 (1987) 477, cuyo resumen la menciona). La fila de D = 4 es su análogo
con el primo 3.

## 5. R1104–R1105: un modelo de fermiones libres que lo realiza

Partimos del modelo de KLT/ABK más sencillo en 4D, generado por los vectores {1, S}: N = 4, grupo
gauge SO(44), 22 fermiones complejos a la izquierda y 18 fermiones reales (χ^I, y^I, w^I), I = 1,…,6,
a la derecha, con T_F = ψ^μ∂X_μ + Σ_I χ^I y^I w^I. Añadimos **un** vector b:

* izquierda: 6A sobre los 22 fermiones complejos, con las fases de F1;
* derecha: el ciclo de 3 sobre los índices I de dos tríos (χ^I, y^I, w^I). En cada trío de fermiones
  reales queda uno sin girar y un fermión complejo con α = 2/3.

| Afirmación | Confianza |
|---|---|
| T_F es invariante (b permuta los índices I) y b preserva la red de Narain (D22 ⊕ D6)⁺ del modelo SO(44): actúa por permutación de coordenadas a cada lado. | argumento físico (la forma exacta de la red pegada no está programada) |
| b tiene orden 12, E_izq = E_der = −1/6, y b·b = 8, b·1 = −8, b·S = −8/3. Con las reglas de KLT tal como las recordamos (N·b·b ≡ 0 mod 8, N·b_i·b_j ≡ 0 mod 4, N = 12) todas se cumplen. | comprobado por código; **las reglas se citan de memoria**: no pudimos leer los artículos originales (no son de acceso abierto) |
| Ajuste de niveles en cada sector g^k (k = 1,…,5), tras la proyección GSO NS: E_izq − E_der ∈ ℤ/N_k. Para k = 1 encajan exactamente: α_{−1/6} a la izquierda y λ_{−1/6} a la derecha, los dos sin masa. | comprobado por código; condición necesaria. Que baste para este orbifold asimétrico es un argumento (Narain–Sarmadi–Vafa), no una demostración |

Es decir: **sí hay un modelo consistente en todos los niveles que hemos comprobado**, en el que la
simetría 6A actúa sobre los fermiones internos y las dos direcciones transversas son exactamente lo
que la simetría deja fijo. Lo que falta para la consistencia completa es el espectro con todas las
fases GSO de KLT (o la función de partición del orbifold asimétrico).

## 6. R1106: la física del modelo mínimo, y su límite

* **Grupo gauge (lo no torcido).** Las corrientes de SO(44) que conmutan con b forman
  **SO(4) × U(8) × U(4)³** (rango 22, dimensión 118). Los sectores torcidos pueden añadir más bosones
  gauge; no lo hemos calculado. *(comprobado por código para la parte no torcida)*
* **Supersimetría y quiralidad.** El ciclo de 3 a la derecha deja fijo un plano interno, el de las
  dos diagonales de los ciclos. Eso da N = 2 en 4D (o N = 0 si se añade (−1)^{F_s}). El modo cero de
  ese plano empareja las dos quiralidades en cada sector, así que **el espectro es vectorial, sin
  quiralidad**. Es la misma conclusión que S7 de leech-spacetime-test, ahora vista desde la regla:
  el diagonal de cada ciclo de 3 es justo lo que impide la quiralidad. *(argumento físico +
  comprobado por código para el espinor 4 frente a 4̄)*

Según la regla de mente abierta del propietario, esto no es un fallo del modelo, pero sí es el
siguiente frente crítico: **la quiralidad**. Sin ella no hay familias del Modelo Estándar.

## 7. R1107: qué responde esto a las tres preguntas

1. **La regla del 4 en lenguaje nativo 4D: sí, y queda más limpia.** Esto es lo que hace cada papel:
   * **el 24** es la carga central transversa izquierda (2 X^μ + 22 fermiones complejos). Su pareja
     a la derecha es **el 8**: los 8 supercampos transversos (carga central 12);
   * **la permutación** se convierte en un vector de condiciones de contorno de KLT con fases
     racionales (F1). En el lado supersimétrico es un ciclo de orden 3 que respeta T_F;
   * **los hilos fijos** son las coordenadas que no se fermionizan: los X^μ no compactos, a cada lado
     con su compañero ψ^μ.

   D = 4 sale de los 8 supercampos más una simetría no trivial que respeta T_F y deja el primer nivel
   torcido sin masa. La entrada C de R134 (el canal 1/6 + 1/3) se sustituye por «el giro derecho no es
   trivial». **Siguen siendo hipótesis:** P1 y que los hilos fijos sean exactamente el espacio-tiempo
   (f = 0). No es una deducción sin hipótesis. *(argumento físico sobre resultados comprobados por
   código y en Lean)*
2. **Un modelo: sí, en todos los niveles comprobados** (T_F, red de Narain, energías, ajuste de
   niveles, productos de KLT). No se ha comprobado aún el espectro completo con las fases GSO.
3. **Física:** N = 2 y sin quiralidad. Para tener quiralidad hay que girar también el plano de las
   diagonales.

**¿Es prometedor?** Sí: es la primera vez que la fórmula de origen aparece **término a término** como
campos de una cuerda en 4D (X, ψ, y su copia sobre una cuerda triple), con 1/6 = ½ · ⅓ como el primer
modo de un fermión, y que 6A sale **forzada** por el lado supersimétrico en lugar de elegirse.
**Callejón probable:** la permutación pura (1²3²) nunca da quiralidad, por el plano diagonal fijo.

## 8. Siguiente paso concreto

Añadir al modelo {1, S, b} un segundo vector que actúe sobre el plano de las diagonales y respete T_F.
El candidato natural es una reflexión Z₂ de los supercampos internos, al estilo de los vectores b₁,
b₂ de los modelos Z₂ × Z₂ de fermiones libres. Hay que comprobar tres cosas:
(i) que conmute con el ciclo de 3 y no cambie la regla (P1 sigue valiendo para g);
(ii) que rompa el emparejamiento de quiralidades;
(iii) el espectro quiral con las fases GSO completas de KLT. Para eso habrá que programar el motor de
espectros de KLT con fases racionales, y sería el primer código del repositorio que lo hace.

## Referencias (comprobadas en INSPIRE el 17 de diciembre de 2026)

* H. Kawai, D. C. Lewellen, S.-H. H. Tye, *Construction of fermionic string models in four
  dimensions*, Nucl. Phys. B 288 (1987) 1, doi:10.1016/0550-3213(87)90208-2. Del resumen: todas las
  coordenadas internas como fermiones; reglas sobre las condiciones de contorno; redes de carga
  fermiónicas autoduales impares.
* I. Antoniadis, C. P. Bachas, C. Kounnas, *Four-dimensional superstrings*, Nucl. Phys. B 289 (1987)
  87, doi:10.1016/0550-3213(87)90372-5 (fermiones periódicos y antiperiódicos; reglas necesarias y
  suficientes).
* W. Lerche, D. Lüst, A. N. Schellekens, *Chiral four-dimensional heterotic strings from self-dual
  lattices*, Nucl. Phys. B 287 (1987) 477, doi:10.1016/0550-3213(87)90115-5 (redes covariantes;
  inmersión en la cuerda bosónica; relación entre supersimetría extendida y grupos excepcionales).
* W. Lerche, A. N. Schellekens, N. P. Warner, *Lattices and strings*, Phys. Rept. 177 (1989) 1,
  doi:10.1016/0370-1573(89)90077-X.
* H. Kawai, D. C. Lewellen, J. A. Schwartz, S.-H. H. Tye, *The spin structure construction of string
  models and multiloop modular invariance*, Nucl. Phys. B 299 (1988) 431,
  doi:10.1016/0550-3213(88)90544-5.
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* A. Casher, F. Englert, H. Nicolai, A. Taormina, Phys. Lett. B 162 (1985) 121 (ya citada en el
  repositorio).
* Para la notación de los modelos de fermiones libres ({1, S}, χ, y, w): A. E. Faraggi, C. Kounnas,
  J. Rizos, arXiv:hep-th/0606144 (leído).

**Nota sobre las fuentes.** Los artículos de 1987 no son de acceso abierto. Comprobamos los datos
bibliográficos y los resúmenes en INSPIRE, pero no el texto completo. Las reglas de KLT de la §5 se
citan de memoria y deben verificarse contra el original antes de dar el modelo por cerrado.

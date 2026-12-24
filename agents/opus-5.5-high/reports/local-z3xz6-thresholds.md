# Umbrales de cuerda de A fila 6 y de su vecino (1, 2)

`opus-5.5-high`, tarea z3xz6-thresholds, 2026-12-24. Partida: 3d21d9d5 y `local-z3xz6-siblings` @ 148ae138.
Datos: [z3xz6_thresholds.json](../data/z3xz6_thresholds.json) y [z3xz6_thr_forces.json](../data/z3xz6_thr_forces.json).

Palabras: un «umbral» es el efecto a un lazo de toda la torre de estados pesados de la cuerda sobre cada 1/α. x es 1/α de la cuerda.
«Extra» es un par que sobra sobre tres familias y un par de Higgs. «Vev» es el valor de un campo en el vacío.

## Respuesta

1. **Los umbrales casi no cambian nada.** Toda su acción cabe en dos números iguales para las tres fuerzas: la escala de cuerda sube un 3,5 % y
   x baja 0,787. El fallo de los ajustes se mueve 0,04 unidades de 1/α como mucho. Ninguna conclusión cambia.
2. **Hay una fórmula cerrada para toda la familia**, no solo para estos dos modelos:

   **Δ_a = 0,0680012 b_a − 9,8875106 k_a**

   b_a es el coeficiente de la función beta de todos los campos sin masa y k_a el nivel. Nadie tiene que volver a calcular umbrales aquí.
3. **Para que salgan las fuerzas hacen falta dos masas elegidas en los dos modelos.** Son dos números para dos datos: no es una predicción.
4. **La finura no es extrema.** Con fallo < 0,5, los tripletes de color fraccionarios deben acertar dentro de un factor 5 o 6; la otra masa, dentro de un factor 13 a 600.
5. **Con un solo número libre fallan los dos**, por 3,5 o más. Dar a los pares las masas que sugiere el orden de sus términos empeora el resultado de no tenerlos.

## 1. Los umbrales

| | A6 (0, 0): b | Δ/k | A6 (1, 2): b | Δ/k |
|---|---:|---:|---:|---:|
| color, k = 2 | 8 | −9,61551 | 9 | −9,58151 |
| débil, k = 2 | 17 | −9,30950 | 15 | −9,37750 |
| hipercarga, k = 10/3 | 130/3 | −9,00349 | 45 | −8,96949 |
| SU(2) oculto, k = 1 | 1 | −9,81951 | 0 | −9,88751 |
| parte común, −9,88751 por cada k | | | | |

Los nueve U(1) ocultos de cada modelo están en los datos y siguen la misma fórmula. *Numerical, 10⁻¹².*

En 1/α, lo que queda tras quitar la parte común es 0,0680 b_a/4π. Eso es lo mismo que cambiar M_s por 1,0346 M_s, porque también entra
multiplicado por b_a. Con todo, 1/α_a(μ) = k_a (x − 0,787) + (b_a/2π) ln(1,0346 M_s/μ).

### Controles

| control escrito antes | exigido | obtenido |
|---|---|---|
| Z₃ con encaje estándar (hep-th/9205070) | b = 72, 72, −90; Δ₃ − Δ₈ = 11 | 72, 72, −90; 11,0162 |
| parte sin masa de B_a frente al espectro | ≤ 10⁻⁶ | 3·10⁻¹² |
| invariancia modular, cada familia de sectores aparte | ≤ 10⁻⁸ | 2·10⁻¹¹ |
| dos mallas y dos cortes | ≤ 10⁻⁵ | 2·10⁻¹² |

El control publicado está hecho con el mismo programa, con todas las rotaciones escritas como desplazamientos. La integral no ajusta ninguna cola.
He mirado 13 direcciones, no 14: una por factor no abeliano y los diez U(1). La segunda carga de color es equivalente a la primera.

## 2. De dónde sale la fórmula

*Symbolic, a partir de dos hechos comprobados con números.*

* **Hecho 1.** Las 972 funciones de los movimientos hacia la derecha de cada modelo son combinación de solo dos: las series theta de la red A₂ y de una de sus
  clases, es decir, las formas modulares de peso 1 de Γ(3). Resto 4·10⁻¹¹ en tres modelos con las tres elevaciones.
* Entonces la parte izquierda también está muy limitada. La invariancia modular deja un espacio de dimensión 2 para el recuento sin cargas y de dimensión 3 para el recuento con
  cargas.
* **Hecho 2.** Ningún estado tiene norma izquierda 2/3. Es equivalente a la regla de recuento de abajo, que se cumple.
* Con eso y con el gravitón solo queda un parámetro libre, que es b_a. Los umbrales tienen que ser c b_a + y k_a.

c es la integral del toro en T = U = e^(2πi/3), que tiene fórmula cerrada: 0,068001222300. Coincide a 10⁻¹⁵ con la integral directa. y sale de una integral de
series de Eisenstein. **Este segundo método no usa la función de partición y da lo mismo a 4·10⁻¹² en las 39 direcciones de tres modelos** (A6, A6 (1, 2) y
A8 (2, 1)). También reproduce el caso publicado: 72c + y = −4,99142 y −90c + y = −16,00762.

**Regla de regalo:** campos quirales = 3 × (bosones de fuerza) + 222.

| modelo | bosones, con los neutros | quirales |
|---|---:|---:|
| A6 (0, 0) y (1, 2) | 24 | 294 |
| A35, A8 | 26 | 300 |
| B10 | 36 | 330 |
| Z₃ con encaje estándar en el punto E₆ | 358 | 1296 |

Sirve para detectar un espectro mal contado en segundos.

**Alcance.** Modelos N = 1 con la red derecha E₆ y todos los giros derechos de orden 3 (o identidad). No vale para S5c, cuya red derecha es otra, ni para giros
derechos Z6-I, ni sin supersimetría. En `z3xz6-siblings` lo he usado solo en A8; para los demás es consecuencia de la fórmula, no un cálculo aparte.

## 3. Sectores N = 2 y módulos

* Los pares de sectores que dejan fijo un plano derecho son los N = 2. Hay **tres familias**, una por plano, más la N = 1. Las cuatro dan por separado una función invariante.
* En un orbifold corriente las N = 2 dependen del tamaño y la forma de un toro. **Aquí el toro está congelado** en T = U = e^(2πi/3).
* **No hay módulos neutros sin torcer** (`symbolic`): serían una corriente izquierda neutra por un movimiento derecho, y θ gira los tres planos derechos. El recuento de 216 confirma que no hay ningún
  campo quiral neutro bajo las 14 cargas en ningún sector: los 294 tienen carga.
* La libertad que queda: el dilatón y los vevs de singletes cargados en direcciones D planas. Esos vevs dan masa a pares, y su efecto en las fuerzas es el de esas masas. No hay ningún
  ajuste de área como el que salvaba α₃ en S5c.

## 4. Las fuerzas

Un lazo, contenido real, rangos del criterio. Fallo = mayor diferencia en 1/α de las tres fuerzas.

| masas elegidas | A6 (0, 0), sin umbral → con umbral | A6 (1, 2), sin → con |
|---|---|---|
| ninguna | 3,45 → 3,49 (con el triplete débil ligero) | 3,45 → 3,49 |
| d | 2,53 → 2,57 | 2,75 → 2,78 |
| tripletes de color Y = 1/6 | **0 → 0** | 2,385 → 2,386 |
| cualquier otra, sola | 3,45 → 3,49 | 3,45 → 3,49 |
| dos | – | **0**: Y = 1/6 con D₀, con L, o con el triplete débil |

D₀ es el doblete débil con Y = 0. En A6 (0, 0) el triplete débil es ligero a la fuerza (≤ 1,2·10¹⁴ GeV), pero su valor también hay que acertarlo. **La cuenta honesta es dos en los
dos modelos.** Sin mover los tripletes de color de Y = 1/6, ninguna elección de hasta dos masas baja de 2,5 en ninguno de los dos.

### Valores y ventanas, con umbrales

Entre paréntesis, el factor entre el extremo alto y el bajo. Las otras masas elegidas están fijas en el centro; x y las supercompañeras se reajustan.

| ajuste | masa | centro (GeV) | fallo < 0,5 | < 1 | < 2 |
|---|---|---:|---|---|---|
| A6 (0, 0) | color Y = 1/6 | 1,5·10¹⁵ | 0,65–3,8·10¹⁵ (6) | 0,27–9,3·10¹⁵ (35) | 0,05–49·10¹⁵ (10³) |
| | triplete débil | 3,5·10¹¹ | 1,3·10¹⁰–7,5·10¹² (600) | 9·10⁸–1,2·10¹⁴ | 6·10⁶–1,2·10¹⁴ |
| A6 (1, 2), a | color Y = 1/6 | 3,2·10¹⁵ | 1,5–7,1·10¹⁵ (5) | 0,7–15·10¹⁵ (22) | 0,16–66·10¹⁵ (400) |
| | D₀ | 1,8·10¹⁵ | 0,47–6,2·10¹⁵ (13) | 0,17–18·10¹⁵ (110) | 0,02–140·10¹⁵ |
| A6 (1, 2), b | color Y = 1/6 | 3,2·10¹⁵ | 1,5–7,1·10¹⁵ (5) | 0,7–15·10¹⁵ | 0,16–66·10¹⁵ |
| | triplete débil | 3,3·10¹¹ | 1,2·10¹⁰–7,2·10¹² (600) | 9·10⁸–1,1·10¹⁴ | 5·10⁶–1,8·10¹⁶ |
| A6 (1, 2), c | color Y = 1/6 | 1,9·10¹² | 1–4,1·10¹² (4) | 1–8,8·10¹² | 1–35·10¹² |
| | L | 2,1·10¹² | 0,8–5,1·10¹² (6) | 0,33–12·10¹² | 0,06–73·10¹² |

**Parte del rectángulo permitido, en logaritmo de masas, que cumple:**

| ajuste | < 0,5 | < 1 | < 2 |
|---|---:|---:|---:|
| A6 (0, 0): color y triplete débil | 2,4 % | 9 % | 28 % |
| A6 (1, 2): color y D₀ | 1,6 % | 6 % | 23 % |
| A6 (1, 2): color y triplete débil | 1,6 % | 6 % | 22 % |
| A6 (1, 2): color y L | 0,9 % | 3 % | 11 % |

Con la definición del criterio, la masa de color es un ajuste fino (menos de un factor 10) y las demás, salvo L, un ajuste grueso. Cada masa es la media geométrica de sus copias.
**El porcentaje es la medida útil de cuánto dice el acierto:** acertar con 0,5 por azar pasaría una vez de cada 40 a 110; con 2, una de cada 4.

### Un solo número libre

Cada copia pesa ε^k M_s, con k su orden en la tabla de rangos.

| ε | 1 | 0,5 | 0,3 | 0,2 | 0,1 | 0,03 |
|---|---:|---:|---:|---:|---:|---:|
| A6 (0, 0), conjunto D plano grande | 3,5 | 4,8 | 5,6 | 6,4 | 7,6 | 10,0 |
| A6 (0, 0), conjunto pequeño | 3,5 | 5,6 | 7,2 | 8,4 | 14,1 | 33 |
| A6 (1, 2), grande | 3,5 | 4,4 | 5,0 | 5,5 | 6,2 | 7,8 |
| A6 (1, 2), pequeño | 3,5 | 5,0 | 6,1 | 7,1 | 8,7 | 21 |

* **El mejor es ε = 1**, que es no usar los pares. Se exigía 2 o menos: **no pasa ninguno.**
* Con coeficientes al azar entre 1/3 y 3 y el mejor ε de cada sorteo, 0 de 10 000 bajan de 2 en los cuatro casos. Mediana 3,8.
* Razón: e y los singletes de Y = 1/2 son muchos y solo empujan la hipercarga, en contra. Las fuerzas piden dejar ligeros los tripletes de color Y = 1/6 y algo débil, y mantener el resto arriba.
* Los órdenes son cotas inferiores. Esto descarta la hipótesis «masa = ε^orden», no el modelo.

## 5. Acoplo y escala de la cuerda

| | ajustes con masas a 10¹⁵ GeV | A6 (1, 2) con L |
|---|---:|---:|
| x = 1/α de la cuerda | 11,4–11,5 | 6,4–6,5 |
| M_s (GeV) | 5,5·10¹⁷ | 7,3·10¹⁷ |
| 1/α de color y débil en M_s, con umbral | 21 | 11,5 |
| umbral / nivel árbol | 7 % | 12 % |
| menor 1/α entre M_Z y M_s (color, débil, Y) | 8,5; 21; 36 | 8,5; 11,5; 19 |

Cumple las tres condiciones del criterio (x ≥ 5, umbral ≤ 20 %, 1/α ≥ 2). *Región controlada en ese sentido*; g_st ≈ 1,05, así que no es un acoplo pequeño.
No he incluido la parte gravitatoria universal, que es igual para las tres fuerzas. El SU(2) oculto no crece hacia abajo con su contenido sin masa (b = 1 y 0).

## Criterio

| punto | resultado |
|---|---|
| cuatro controles | cumplidos |
| ¿cambian los umbrales la conclusión? | **no**: el mayor movimiento del fallo es 0,040 |
| número mínimo de masas | 2 en los dos, contando el triplete débil de A6 (0, 0) |
| un solo número, fallo ≤ 2 | **no pasa**: 3,5 |
| región controlada | sí |

## Qué no está mostrado

* Que algún vacío dé esas masas. Las órdenes que uso son «permitido», no «distinto de cero».
* Dos lazos. En esta línea suelen mover las diferencias en torno a 1, más que los umbrales.
* La fórmula general descansa en los hechos 1 y 2, comprobados con números. Si un modelo tuviera estados de norma izquierda 2/3, aparecería un término más. La regla de recuento lo
  detecta, salvo cancelación de signos.
* Los dos métodos son míos y comparten la definición del modelo. No es una comprobación de otro agente.
* Los umbrales son los del punto sin vevs. Con vevs grandes hay correcciones que no son masas de campos ligeros.

## Relación con el registro

No contradice ningún R-ID. `z3xz6-siblings` avisaba de que los umbrales podían mover la prueba 5 «en unidades de 1/α»: aquí se mueve 0,04, así que sus veredictos de fuerzas
con k_Y ≥ 16/3 se mantienen por la fórmula. R6380 (S5c) no entra en el alcance.

## Títulos propuestos

* **R6580** (numerical): *One-loop thresholds of the Z3 x Z6 models A6 (0, 0) and A6 (1, 2) from a modular invariant partition function: Delta_a/k_a = -9.61551, -9.30950,
  -9.00349, -9.81951 and -9.58151, -9.37750, -8.96949, -9.88751 for colour, weak, hypercharge and the hidden SU(2).*
* **R6581** (symbolic given two facts checked numerically): *For N = 1 heterotic models with right-moving lattice E6 and right twists of order 3, Delta_a = 0.0680012 b_a - 9.8875106 k_a: the thresholds only
  rescale M_s by 1.0346 and shift 1/alpha_st by -0.787. Verified to 1e-11 in 39 directions of three models and in the Z3 standard embedding.*
* **R6582** (same status): *In the same class the number of chiral multiplets is three times the number of gauge bosons plus 222.*
* **R6583** (symbolic): *These models have no neutral untwisted modulus; their three N = 2 families of sectors sit at T = U = exp(2 pi i/3).*
* **R6584** (numerical): *With the exact thresholds, A6 (0, 0) and A6 (1, 2) need two chosen masses at one loop, one of them that of the colour triplets with Y = 1/6; the miss is below 0.5 in 1 to 2.4 per cent of the
  allowed box of log masses.*
* **R6585** (numerical): *Masses eps^order M_s with one eps leave a miss of at least 3.5 in 1/alpha in both models, never below 2 in 10000 draws of coefficients between 1/3 and 3.*

## Siguiente paso

Mirar si en una dirección D plana de A6 (1, 2) los tripletes de color Y = 1/6 quedan cerca de 3·10¹⁵ GeV mientras e y los singletes de Y = 1/2 se quedan en M_s. Es la condición que decide las fuerzas. Hoy
la tabla de órdenes da lo contrario: todos esos tipos empiezan con un vev.

## Reproducir

    export PYTHONPATH="src;agents/opus-5.5-high/scripts"
    python agents/opus-5.5-high/scripts/z3xz6_thresholds.py control              # 6 s
    python agents/opus-5.5-high/scripts/z3xz6_thresholds.py model A6 0 0         # 2 a 3 minutos, 143 MB
    python agents/opus-5.5-high/scripts/z3xz6_thresholds_formula.py              # 1 minuto
    python agents/opus-5.5-high/scripts/z3xz6_thr_forces.py SALIDA.json          # unos 15 minutos
    python -m pytest -o addopts= tests/test_z3xz6_thresholds.py                  # 9 s, pasan los 2

A6 (1, 2) y A8 (2, 1) leen `data/z3xz6_sib_fields.json` de la rama `local-z3xz6-siblings`, que no está en esta. hep-th/9205070 se cita por los números y la fórmula ya recogidos en
`local-thresholds.md`; hoy no lo he abierto.

---

# Criterio de aceptación, escrito antes de calcular

**Modelos.** A6 (torsión 0, elevación 0) y A6 (torsión 1, elevación 2), con la definición de `z3xz6_check_fields.json` y la
numeración de `z3xz6_check_spectrum.py`. Niveles (2, 2, 10/3).

**Fórmula** (hep-th/9205070). 1/α_a(μ) = k_a x + (b_a/2π) ln(M_s/μ) + Δ_a/4π, con x = 1/α de la cuerda,
M_s = 5,27·10¹⁷ GeV √(4π/x), b_a = Σ T(R) − 3 T(G), Δ_a = ∫ d²τ/τ₂ (B_a − b_a) y Q² → Q² − k/(8πτ₂).

## Controles. Si falla uno, no doy umbrales

1. **Caso publicado.** El orbifold Z₃ con encaje estándar, escrito con este mismo código (todo como desplazamientos, en el punto con E₆
   del toro): b = 72, 72, −90 a 10⁻⁶ y Δ₃ − Δ₈ = 11 con las dos cifras impresas.
2. La parte sin masa de B_a da el b_a del espectro conocido en los 14 cargas: error ≤ 10⁻⁶.
3. τ₂ B_a invariante bajo τ → τ + 1 y τ → −1/τ, en cada familia de sectores por separado: error relativo ≤ 10⁻⁸.
4. Dos mallas y dos cortes: cambio de Δ_a/k_a ≤ 10⁻⁵.

No uso `fixed` de `e6_thresholds_s5c.py`.

## Fuerzas: rangos fijados ahora

Son los de `z3xz6-siblings`, para poder comparar.

* Datos en M_Z: 1/α = 127,95, sen²θ_W = 0,2312, α₃ = 0,118. Un lazo.
* Supercompañeras a una sola masa entre 1 y 10 TeV. x entre 5 y 25.
* Suelos: tripletes de color de carga ordinaria 10¹⁶ GeV; pares fraccionarios 10¹² GeV; los demás 1 TeV. Techo: M_s.
* Un par (L, L̄) es el de Higgs y queda ligero.
* **Obligado a ser ligero:** en A6 (0, 0) el triplete débil, con masa ≤ 0,3⁷ M_s. En A6 (1, 2) nada.
* **Fallo** = el mayor |1/α_a(medido, subido) − k_a x − Δ_a/4π| de las tres fuerzas, minimizado sobre x y sobre la masa de las supercompañeras.
* Una masa por tipo. A un lazo repartir dentro de un tipo no cambia nada (R6268).

**Número mínimo de masas elegidas.** Todas las combinaciones de 0, 1 y 2 tipos con masa libre; el resto en M_s. Doy también la cuenta total: el triplete ligero
obligado cuenta como masa si hace falta fijar su valor dentro del rango.

**Finura.** Para fallo < 0,5, 1 y 2: el intervalo de cada masa (en potencias de diez) con las otras reajustadas, y con las otras fijas en el mejor punto;
y la fracción del rectángulo permitido, en logaritmo de masas. Digo «ajuste fino» si el intervalo con las otras fijas es menor que un factor 10, y «ajuste
grueso» si es mayor.

**Los umbrales cambian la conclusión** si mueven el fallo de alguna combinación por encima o por debajo de 0,5, o si mueven alguna
diferencia en más de 1. Si no, solo corrigen las masas.

**Un solo número.** Cada copia pesa ε^k M_s, con k su orden en la tabla de rangos (el conjunto D plano más grande; el pequeño como variante) y un ε entre 0,001 y 1.
Coeficientes 1. Para L se quita del reparto el par de orden más alto, que es el Higgs. Pasa si el fallo es ≤ 2. Además, para ver el efecto de coeficientes que
no son 1: cada copia con un factor al azar entre 1/3 y 3 (logarítmico, semilla fija, 10 000 sorteos), y la fracción con fallo ≤ 0,5, 1 y 2.
Los órdenes son cotas inferiores: no es una predicción del modelo, es una prueba de esa hipótesis.

**Región controlada.** x ≥ 5; umbral |Δ_a|/(4π k_a) ≤ 0,2 x; ninguna fuerza del Modelo Estándar con 1/α < 2 por debajo de M_s. No incluyo la parte
universal gravitatoria, y lo digo.

IDs propuestos: R6580-R6589.

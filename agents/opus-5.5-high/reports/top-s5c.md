# El top de S5c: primer tamaño calculado, y qué piden los acoplos gauge

Tarea `top-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`model-s5.md`](model-s5.md).

Unidades: α′ es la constante de la cuerda y 1/√α′ = g_st M_P/2 ≈ 1,2·10¹⁸ GeV × g_st. M_s = 5,27·10¹⁷ GeV × g_st es la escala de unificación heterótica habitual. **No son la misma escala: difieren en 2,3.** g_st² = 2 g², con g el acoplo del color y de la débil, que tienen nivel 2.

## 1. Resultado

1. **El coeficiente del Yukawa del top está calculado.** Es un contacto de cinco campos,

   y_t(M_s) = 1,983 · g_st³ · α′|s s′|,

   con s de θ y s′ de θ³. *numerical, con cinco comprobaciones; en el punto racional del toro.*
2. **No es una mezcla con masa cero.** Ninguno de los cuatro acoplos con el Higgs de θ² tiene un campo sin masa en ningún canal, y Q y uᶜ no tienen espejos en ese lugar del toro. Es la torre de estados pesados de la cuerda, así que y_t no sale de orden 1 por mezcla.
3. **En el vacío V, m_t depende de dónde estén los octetes y tripletes que sobran:**

   | materia sobrante | g_st | y_t(M_s) | m_t (GeV) | m_t con y_t ±30 % |
   |---|---:|---:|---:|---:|
   | toda en M_s | 0,97–0,99 | 0,09–0,10 | **50–62** | 35–79 |
   | un octete y un triplete ligeros, el resto en M_s | 1,05–1,08 | 0,12 | 65–79 | 47–98 |
   | la que V deja sin masa, donde los acoplos gauge se unen | 1,50 | 0,34 | **148–165** | 125–180 |
   | medido | | | **172,6** | |

   Los intervalos recorren tan β = 2, 10, 50 y superpartículas a 1 o 10 TeV. *heuristic: V no es un vacío completo.*
4. **Los acoplos gauge no encajan si todo lo sobrante pesa M_s.** Con niveles (2, 2, 10/3) y una sola escala sale sen²θ_W = 0,214 (medido 0,231) y α₃ = 0,23 (medido 0,118). Los acoplos medidos se cruzan 53 veces por debajo de M_s.
5. **Encajan con el contenido ligero de V.** Una sola masa, 3·10¹² GeV, para sus dos octetes, dos tripletes y el par (3,2) da sen²θ_W = 0,2316 y α₃ = 0,120. *Un parámetro ajusta dos números. No he derivado esa masa.*
6. **La segunda familia.** A orden 2 y sin módulos, V da masa solo al top. El charm necesita además un módulo del toro. Eso es bueno: su masa será pequeña si el módulo lo es. *El tamaño no está calculado.*

El punto 3 es lo más interesante: **la misma materia que arregla los acoplos gauge sube m_t de unos 60 a unos 160 GeV**, porque y_t crece con g_st³. No es una predicción de la masa del top.

## 2. Los acoplos de orden 2

En el lugar del toro con el par de Higgs sin triplete, las reglas dejan 48 productos Q uᶜ H_u s s′. Veinte conservan el momento derecho exacto; los otros 28 necesitan además un módulo del toro.

| Higgs | s, s′ | exactos | integral I | intercambio sin masa |
|---|---|---:|---:|---|
| θ²e(δ), el que queda ligero | θe(δ), θ³ | 4 | **78,29** | ninguno |
| θ³ | θe(δ), θ²e(δ) | 16 | 55,36 | s s′ X, con X neutro de θ³ |

* Q y uᶜ son de θ³ en todos. El momento H pide dos cambios de imagen, uno en el plano 1 y otro en el 3.
* Los cuatro del Higgs ligero usan el mismo s′. Con s₃₆, s₃₅ y s₈₆ los valores de los tres campos de θ y todos los coeficientes iguales en módulo, la matriz up es

  | | u147 | u158 | u159 |
  |---|---|---|---|
  | Q122 | s₃₆ | 0 | s₈₆ |
  | Q124 | s₃₅ | s₈₆ | 0 |
  | Q195 | 0 | 0 | 0 |

  Sus dos valores propios están en proporción **|s₈₆| : √(|s₃₅|² + |s₃₆|² + |s₈₆|²)**. *symbolic, dados los cuatro coeficientes.*
* V enciende s₃₅ y s′. Queda una sola entrada: el top es Q124 u147. La segunda entrada, Q195 u159, usa los mismos dos vevs y un módulo.
* En los 16 del Higgs de θ³, s y s′ tienen un cúbico con otro neutro X. Encender los dos crea una fuente F. Y ese Higgs no es el ligero de V.
* En el punto racional hay además 40 productos con una Q sin torcer. Esa Q tiene masa en el lugar de V. No los he calculado.

## 3. Cómo se calcula

**La idea.** El movimiento derecho es como en [`model-e.md`](model-e.md): el giro es una traslación y cada campo torcido es una exponencial. En la parte izquierda quedan 8 direcciones con el signo cambiado; cuatro campos impares son cuatro campos de giro Z₂, que se resuelven en un toro que cubre la esfera dos veces. El resultado es una fórmula cerrada.

* **Corrientes.** El cambio de imagen inserta corrientes del toro girado. Son raíces de D₄ de altura 1 y 3 módulo 6. Sus coeficientes salen del centralizador del elemento cíclico: |c|² = m/6 con m la marca, y 1/6 para las seis de altura 3.
* **Queda un solo término** en la parte derecha, con coeficiente 1/√18. No hay signos relativos que fijar.
* **Parte izquierda:** Σ (−1)^{n·μ} e^{iπτn²/2 + 2πi n·p t}, con n en la clase de momentos del canal, E₈(2).
* **Integral** sobre las dos posiciones libres, sin polos: no hay que restar nada.

**Normalización.** Cada campo de más aporta g_st√α′/2π por la integral de su vértice. Lo fija un caso exacto: el vev de un módulo debe dar a un estado de carga q la masa BPS g_st q φ. Con la misma convención, un cúbico sin torcer de nivel 1 da y = g.

**Comprobaciones.**

| prueba | resultado |
|---|---|
| el integrando no cambia al dar la vuelta a cada punto (tres periodos, seis zonas) | 1 con error 10⁻⁷ |
| las seis zonas encajan al cruzarse, también en los ciclos cerrados | error 2·10⁻⁶ |
| cuatro elecciones del punto en el infinito | 78,2862; 78,2861; 78,2861; 78,2861 |
| tres repartos de las imágenes | mismo integrando |
| cúbicos del Z₃ en el punto SU(3), contra la fórmula de hep-th/9110060 | 1,154701 y 0,577350: iguales en 10⁻¹⁵ relativo |
| derivada de un acoplo con dos campos de giro respecto de un módulo | da 4 ln 2, como la fórmula exacta (a mano) |

La prueba del Z₃ valida la normalización de los campos torcidos, no la integral. Con α′ = 2 el punto SU(3) es |e|² = 8π² y campo B entero en su convención.

## 4. De y_t a m_t

* **Tamaño de los vevs.** El término de Fayet–Iliopoulos da α′|φ|² = n/48π². En V, n = 24 para s₃₅ y para s′: √α′|φ| = 0,225. Es el mismo valor que «0,52 M_s» de `model-s5`, medido en otra unidad. **Como 0,52 no está en unidades de 1/√α′, no es el parámetro de desarrollo natural.** Con 0,225 el desarrollo converge mejor de lo que se decía.
* **Muestra.** De los 51 403 vacíos mínimos guardados en la búsqueda anterior, 17 402 encienden una entrada up. Allí α′|s s′| va de 0,008 a 0,124; V tiene 0,051. Con los siete pares D–dᶜ masivos, de 0,025 a 0,062. En esa muestra, la segunda entrada a orden 2 es cero o al menos la mitad de la primera, así que un charm de orden 2 pesaría demasiado.
* **Qué haría falta.** Para 172,6 GeV con tan β = 10: y_t(M_s) = 0,48 con todo en M_s, cinco veces lo que da V. Con los adjuntos ligeros, 0,38–0,40; V da 0,34.
* **Sensibilidad.** Un par 5 + 5̄ a 10¹⁵ GeV lleva m_t de 163 a 173 GeV. La cuenta no distingue entre 150 y 175 GeV.

m_t es la masa de polo, con las ecuaciones a un lazo y la corrección de color a dos lazos al final.

## 5. Los acoplos gauge

Hipótesis: 1/α_a(M_s) = k_a/k₂ · 1/α, con M_s = 5,27·10¹⁷ g_st GeV y g_st² = 2 g².

| contenido | sen²θ_W predicho | α₃ predicho | 1/α₁, 1/α₂, 1/α₃ medidos, llevados a M_s |
|---|---:|---:|---|
| medido | 0,2312 | 0,118 | |
| Modelo Estándar solo | 0,171 | sin solución | 35,5; 47,7; 48,6 |
| MSSM desde 1 TeV | 0,214 | 0,234 | 21,9; 25,4; 27,3 |
| MSSM desde 10 TeV | 0,211 | 0,251 | 22,8; 26,9; 28,8 |
| y siete 5 + 5̄ a 10⁻² M_s | 0,213 | 0,243 | 16,6; 20,2; 22,3 |
| **y el contenido de V a 3·10¹² GeV** | **0,2316** | **0,120** | 11,5; 11,4; 11,6 |

* **Tamaño del fallo:** el cruce de α₁ y α₂ está en 1·10¹⁶ GeV y la cuerda pide 5·10¹⁷. Es el problema conocido de las cuerdas heteróticas.
* **Los pares completos 5 + 5̄ no ayudan.** Suben g y dejan igual el cruce.
* **Ajuste exacto.** Con octete y tripletes libres: 4,6 y 6,6·10¹² GeV (superpartículas a 1 TeV). Si el octete arrastra una 24 completa, 2,2 y 3,6·10¹² GeV, con g_st = 1,50 y M_s = 7,9·10¹⁷ GeV.
* α = g²/4π en M_s es entonces 0,09: aún perturbativo, pero los umbrales y el segundo lazo pesan más.

## 6. Hipótesis y límites

* **El coeficiente es el del punto racional.** V vive en otro lugar del toro, porque algunas masas piden módulos encendidos. El cambio no está calculado.
* **Métrica de Kähler igual a 1.** En V, Σ α′|v|² = 0,28. El ±30 % de la tabla es una estimación por esa cifra, no una cota.
* **V no es completo.** Falta ver si la tercera fuente F se anula. Q L dᶜ sale a orden 1. Otro agente busca vacíos mejores; la fórmula del punto 1 les sirve igual.
* **La masa de los adjuntos no está derivada.** En V está prohibida mientras W = 0, y aquí la fijo pidiendo que los acoplos se unan.
* Un lazo, sin umbrales de la cuerda. Ambas cosas mueven α₃ varios puntos por ciento, y con g_st = 1,5 más.
* Los términos con más vevs no están sumados.
* No he ejecutado la suite de pytest.

## 7. Estado

| afirmación | estado |
|---|---|
| I = 78,29 y 55,36; un solo término derecho | numerical |
| sin intercambio sin masa en los cuatro acoplos | numerical, lista exacta |
| cociente de las dos familias | symbolic |
| y_t en V y la tabla de m_t | heuristic |
| acoplos gauge a un lazo | numerical, dadas las hipótesis |
| los adjuntos cerca de 3·10¹² GeV | conjecture |

## 8. Títulos propuestos

* *S5c, rational point: the order-2 top coupling Q u^c H_u s s' is a contact term from the five-point sphere amplitude, y_t = 1.983 g_st^3 alpha' |s s'|, equal in modulus for the four couplings of the theta^2 Higgs; no channel has a massless exchange.* (`numerical`)
* *S5c, vacuum V: one-loop running gives a top pole mass of 50-62 GeV with all extra matter at the string scale and 148-165 GeV with the octets, triplets and (3,2) pair of V at the mass where the gauge couplings meet; Kahler metric set to 1.* (`heuristic`)
* *Levels (2, 2, 10/3) at the heterotic scale: with the MSSM below it sin^2 = 0.214 and alpha_3 = 0.23; with the adjoint content of V at 3e12 GeV, 0.2316 and 0.120.* (`numerical`)

## 9. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_top_s5c.py                      # tablas guardadas, 1 minuto
    python agents/opus-5.5-high/scripts/e6_top_s5c.py ORB5 FIELDS HAM --save   # 3 minutos
    python agents/opus-5.5-high/scripts/e6_top_running.py --save           # 1 minuto

HAM es un pickle {(caso, …): (…, espectro)} con `spectrum_at` en el lugar del Higgs. La estadística de vacíos salió de las muestras de `e6_model_s5_search.py` con código auxiliar que usa la fórmula de `fi`. Scripts: [`e6_top_s5c.py`](../scripts/e6_top_s5c.py), [`e6_top_running.py`](../scripts/e6_top_running.py). Datos: [`e6_top_s5c.json`](../data/e6_top_s5c.json), [`e6_top_running.json`](../data/e6_top_running.json).

Literatura abierta: hep-th/9110060 (fórmulas de los Yukawa Z₃), 0905.3323 (relación y_t = g para el top sin torcer).

**Siguiente paso exacto:** el mismo coeficiente con un módulo del plano 3 insertado, para Q195 u159 s₃₅ s′: da el charm de V. En la parte izquierda es el mismo toro con una corriente; en la derecha, un cambio de imagen más.

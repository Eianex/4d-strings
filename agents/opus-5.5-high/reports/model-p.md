# El modelo P aguanta la revisión: tiene un valle local, pero nada sujeta su última escala

Tarea `model-p`, opus-5.5-high, 22 de diciembre de 2026. P es el modelo «A» de [`parent-first.md`](parent-first.md); P2 es su «B». Se renombran para no confundirlos con los modelos A y B de módulos congelados.

> **Nota del 23 de diciembre.** El valle se ha revisado en [`valley-p.md`](valley-p.md): a nivel árbol hay una bajada en direcciones D-planas, y con el signo habitual del término de Fayet–Iliopoulos un eᶜ y un doblete son inestables. Ese signo sigue abierto.

## 1. Resultado

1. **P sobrevive a todas las comprobaciones.** Tres métodos independientes dan los mismos estados. Cargas, hipercarga y anomalías pasan en fracciones exactas. No hay taquiones ni gravitinos escondidos. *numerical; cargas y anomalías, exactas sobre la lista de estados*
2. **El motor de `parent-first` tenía un fallo, ya corregido.** Fallaban 4 de los 144 pares modulares. Faltaba el signo de θ⁶ en una red con p·θp impar. El espectro no cambia.
3. **A nivel árbol no hay ningún acoplo cúbico permitido entre escalares sin masa** en el punto genérico. Hay, por tanto, un conjunto abierto sin ellos: P no es una silla a orden cúbico como el E. *numerical, reglas de selección*
4. **El punto con N_b = N_f es una silla.** V = −8,43 · 10⁻⁶ M_s⁴ con m₃/₂ = 0,316 M_s, y tres singletes y el triplete débil tienen masa² negativa.
5. **No hay ningún mínimo de V con n ≤ 0.** La obstrucción de R6083 se aplica a P: donde las masas² de los módulos no son negativas, n ≥ 11.
6. **Hay un mínimo local de V respecto a los 15 módulos del toro, con la masa del gravitino fija.** Lo llamo «el valle». Allí siguen el Modelo Estándar, las tres familias y los mismos 136 fermiones, no hay taquiones y tampoco hay cúbicos permitidos. *numerical, espectro por dos métodos*
7. **El valle no fija m₃/₂.** V baja siempre al crecer esa masa. El camino acaba en un taquión neutro bajo el Modelo Estándar, entre 0,400 y 0,408 M_s. No he encontrado ningún punto estacionario.
8. **Las masas de quarks, leptones y parejas sobrantes están permitidas con vevs neutros. El protón no queda protegido.** En los 39 conjuntos mínimos de vevs que he encontrado con masa para todas las parejas, las reglas permiten los cuatro contactos peligrosos.
9. **Hay un B − L de gauge sin anomalías,** y aquí sí se puede romper; en el 2532 no se podía.

**No he calculado la masa a un lazo de los escalares cargados de θ y θ³.** Hasta que se haga, el valle es un mínimo solo en los módulos del toro.

## 2. Intento de romperlo

Puntos: genérico, N_b = N_f y valle, los tres con y_n² = 1/20, es decir, m₃/₂ = 0,316 M_s.

| | genérico | N_b = N_f | valle |
|---|---:|---:|---:|
| fermiones de Weyl | 136 | 200 | 136 |
| escalares reales | 324 | 352 | 336 |
| vectores | 22 | 22 | 28 |
| N_b − N_f | 100 | 0 | 124 |
| taquiones; candidatos antes de proyectar | 0; 0 | 0; 0 | 0; 0 |
| grupo, además de SU(3)_c × SU(2)_w | U(1)¹¹ | U(1)¹¹ | SU(3) oculto × U(1)⁹ |
| Q, uᶜ, dᶜ, L, eᶜ | 3+0, 3+0, 7+4, 7+4, 5+2 | 5+2, 4+1, 9+6, 10+7, 5+2 | como el genérico |
| cargas eléctricas mal, una sola orientación del color | 0 | 0 | 0 |
| (con la contraria) | 180 | 234 | 180 |
| Green y Schwarz, 14 cargas | exacta | exacta | exacta |
| Tr Y, Tr Y³ | 0, 0 | 0, 0 | 0, 0 |
| SU(2) con dobletes impares | 0 de 8 raíces | 0 de 8 | 0 de 14 |
| espín 3/2 más ligero | 0,316 M_s | 0,316 M_s | 0,316 M_s |

«Raíces» cuenta los bosones gauge con carga; cada pareja ± da un SU(2).

* **Tres métodos.** La enumeración de R6051; el motor modular exacto, en los puntos N_b = N_f y valle; y un tercero nuevo, en otro punto. Allí el giro derecho se escribe como un desplazamiento, porque la red derecha es A₂ ⊕ D₄. Cero diferencias en los ocho sectores en todos los casos.
* **Los 144 pares modulares.** Fallaban los cuatro sin θ, entre (h^α, h^β) con α, β = 0 o 1, con una violación de 0,5. La red de P tiene vectores con p·θ³p impar, y levantar θ exige un signo también en θ⁶. Con él pasan los 144 a 10⁻⁹. La prueba anterior solo miraba 5 pares, y ninguno era de estos.
* **Regla F.** F ∈ I, F² = 4, F·h = −1, F·δ = −2. Las cargas eléctricas son estándar **a toda masa** (R6052). k_Y/k_2 = 5/3 sale exacto. *symbolic*
* **Gravitinos.** Con θ o θ³ no puede haber espín 3/2 ligero: su energía izquierda de punto cero es −1/2 y no cabe el oscilador del espacio-tiempo. En los otros cuatro sectores he enumerado todos los candidatos por debajo de 0,95 M_s. El único por debajo de 0,94 M_s es el esperado, m₃/₂ = √(2y_n²) M_s.
* **Taquiones.** Con p_R² < 1 y p² fijo, la lista de vectores es finita y está entera. No hay ninguno antes de proyectar.

## 3. Estabilidad a nivel árbol

* **Las etiquetas.** El tercer método da el momento derecho de cada estado, que es lo que piden las reglas de selección. En el genérico todos los estados tienen una etiqueta sin ambigüedad.
* **Cúbicos.** De los 324 escalares reales, ninguna terna está permitida, tampoco con los módulos del toro. Lo mismo pasa con los 336 del valle. No hace falta calcular amplitudes, a diferencia de E.
* **Multipletes.** Los estados de los sectores impares forman 58 + 72 multipletes quirales completos, uno por cada extremo de la quinta dimensión.
* **El conjunto abierto.** En el genérico solo las raíces del Modelo Estándar son vectores con p_R = 0 fuera de la red congelada. Al mover los 10 módulos que conservan el grupo no cambia nada cerca.
* **Sin decidir:** el punto N_b = N_f. Allí aparecen 7 cargas escalares nuevas de θ² cuya etiqueta no conozco.

*Que no haya cúbicos no es un mínimo.* El potencial es plano a segundo orden y el cuártico no está calculado.

## 4. Energía a un lazo

**El método.** Es el de R6081: cerca del borde supersimétrico, V es una suma sobre estados 5D. He contado los números netos por clase con un recuento directo de estados. Salen enteros a 6 · 10⁻¹⁰, y con el 610 reproduce su balance neutro 44. En P ese balance es 64.

| m₃/₂ / M_s | V en N_b = N_f | V en el genérico |
|---:|---:|---:|
| 0,353 | −3,785 · 10⁻⁵ | −2,705 · 10⁻³ |
| 0,316 | −8,429 · 10⁻⁶ | −1,736 · 10⁻³ |
| 0,224 | −3,394 · 10⁻⁸ | −4,313 · 10⁻⁴ |
| 0,158 | −2,02 · 10⁻¹¹ | −1,063 · 10⁻⁴ |

V va en unidades de M_s⁴. En el 610 la fórmula coincide con la integral completa a 4 · 10⁻⁹ con m₃/₂ = 0,316. **En P no he hecho esa integral.**

**La silla.** En el punto N_b = N_f, los valores propios de la matriz de masas H de R6083, a orden dominante, son −24, −24 y −16 (singletes), −8 (triplete débil), 0 y 0 (octete de color) y +8.

**La obstrucción.** n = 64 + Σ m(q) C(α·q). La red de cargas 5D es la misma que en el 610, U ⊕ E₆, pero los números m(q) cambian: hasta 6 en valor absoluto, y una clase nueva con q² = 4. He recorrido las 1 370 880 cámaras, las 8 225 280 posiciones del Modelo Estándar y las 182 caras.

| caras | cota de n donde H ≥ 0 |
|---|---:|
| 168, solo con q² = 2 | 59,5 (31,5 si además cuentan las cargas q² = 4) |
| 14, con q² = 4/3 | 21,4 sin las cargas q² = 4; 11,2 con ellas, salvo una cara |

En la cara 013456 el argumento general no basta con las cargas q² = 4. Allí he recorrido su única dirección libre: solo cruzan dos vectores con q² = 4 y los dos tienen m(q) = 0. Queda la cota sin ellas, 22,8. *symbolic el argumento, numerical las listas; orden dominante, Modelo Estándar sin romper.*

**El valle.** He bajado V con los 10 módulos que conservan el Modelo Estándar, a m₃/₂ fija. Desde el punto genérico, la bajada se detiene:

| | valor en m₃/₂ = 0,316 M_s |
|---|---|
| V | −2,9875 · 10⁻³ M_s⁴ |
| gradiente en los 15 módulos | 5 · 10⁻¹¹ |
| segundas derivadas, 15 módulos | de 1,2 · 10⁻⁴ a 1,8 · 10⁻², **todas positivas** |
| estados 5D ligeros | desde 0,050 M_s |
| dV/d ln m₃/₂ | −1,23 · 10⁻² |

* Las 15 direcciones incluyen las que romperían el color y la fuerza débil. En ellas también sube.
* El valle se conserva al cambiar m₃/₂ entre 0,300 y 0,353 M_s. Su posición se mueve poco.
* **No es el fondo.** Hacia dos tipos de extremo del espacio de módulos hay una barrera, de un 3 % y un 11 % de |V|, y detrás V baja sin límite aparente. Desde el punto N_b = N_f, la bajada va directa a uno de esos extremos: otra dimensión se abre y V llega a −1,4 · 10⁻² sin parar. *Solo he probado cuatro direcciones y dos comienzos.*
* El punto racional de la tabla de la sección 2 está al lado del mínimo, no en él; tiene los mismos estados 4D sin masa.

**Adónde va.** V baja con m₃/₂ en todos los puntos calculados. Desde el valle:

| m₃/₂ / M_s | taquiones |
|---:|---|
| 0,354; 0,378; 0,400 | 0 |
| 0,408; 0,500 | 1, en θ²h, neutro bajo el Modelo Estándar |

Así que **el camino acaba en el muro de taquiones, no en un punto estacionario**. La cota de R6057 lo garantizaba solo hasta 0,354. El taquión no lleva color ni carga eléctrica. *No sé qué hay al otro lado.*

El dilatón tampoco está fijado: V < 0 y va con g⁴.

## 5. Partículas

Todo son reglas de selección: lo prohibido es firme; lo permitido es una cota superior. No he calculado amplitudes.

**Masas.**

| | sin vevs | un vev | dos vevs | algún orden, D-plano |
|---|---:|---:|---:|---:|
| up, down, leptones cargados (rango sobre 3 familias; todos) | 0, 0, 0 | 3, 3, 3 | 3, 3, 3 | 3, 3, ≥ 3 |
| 4 parejas dᶜ | 0 | 1 | 3 | **4** |
| 4 parejas L | 0 | 0 | 4 | **4** |
| 2 parejas eᶜ | 0 | 0 | 1 (0 con D-planos) | **2** |

* Los 48 campos quirales neutros caben en una dirección D-plana, con cualquier signo del término del U(1) anómalo. Encendidos todos, queda exactamente SU(3) × SU(2) × U(1)_Y.
* **El top no tiene Yukawa sin vevs.** Es la paridad de θ de siempre.

**B − L.** Es único, de gauge y sin anomalías: Tr, Tr³ y las mezclas con Y valen 0. Las tres familias y tres singletes con carga +1 (netos) forman el patrón de tres neutrinos derechos. Las parejas sobrantes son vectoriales bajo él.

* Con vevs de B − L = 0 (35 campos) su fotón sigue sin masa, y todas las parejas pueden ganar masa.
* También hay escalares neutros con B − L = ±1 en direcciones D-planas. Lo rompen. **En el 2532 no los había.**

**Protón.**

| vevs | QQQL, uude, QQu\*e\*, QLu\*d\* | parejas dᶜ, L, eᶜ con masa |
|---|---|---|
| ninguno | prohibidos a todo orden | 0, 0, 0 |
| sector (3,0), B − L = 0 | prohibidos a todo orden | 0, 0, 0 |
| (1,0) y (3,0), B − L = 0 | solo QLu\*d\* | 1, 0, 0 |
| (0,0), (3,0) y (5,1), B − L = 0 | uude y QLu\*d\* | 3, 3, 1 |
| 39 conjuntos mínimos con las 10 parejas | los cuatro | **4, 4, 2** |

* Sin vevs lo protegen las cargas U(1) y las etiquetas de los sectores. Ningún escalar con color mezcla quark-quark y quark-leptón. Con un vev lo hacen 6 de los 11 de tipo d.
* Los 39 conjuntos salen de una búsqueda al azar de 200 s; no es un censo. No hay demostración de que sea imposible, y «permitido a algún orden» puede ser muy pequeño.
* **B − L solo no protege al protón:** los cuatro contactos lo conservan.

## 6. Comparación

| | 610 (región) | 2532 (región) | **P** |
|---|---|---|---|
| fermiones de Weyl | 280 | 202 | **136** |
| escalares reales | 576 | 296 | 324 |
| parejas sobrantes Q, uᶜ, dᶜ, L, eᶜ | 1, 1, 10, 10, 1 | 1, 1, 3, 5, 2 | **0, 0, 4, 4, 2** |
| exóticos con carga | (3,2) con abs(6Y) = 5; triplete; octete | sextete; (1,3) con Y = ±1; tripletes; octete | **ninguno** |
| k_Y/k_2; cargas estándar a toda masa | 5/3; sí | 5/3; sí | 5/3; sí |
| dobletes tipo Higgs | 23 | 11 | 11 |
| borde supersimétrico | sí | no | sí |
| cúbicos entre escalares en el genérico | 0 permitidos | 0 permitidos | 0 permitidos |
| punto con N_b = N_f | sí, silla | no buscado | sí, silla |
| cota de n en un mínimo | n > 0 | no se aplica | n ≥ 11 |
| mínimo de V en los módulos del toro | no encontrado; no seguido el movimiento conjunto | una silla, ningún mínimo | **sí, a m₃/₂ fija** |
| top sin vevs; con uno | no; rango 3 o más (2 en las tres ligeras) | no; rango 3 | no; rango 3 |
| masa para todas las parejas | sí, con términos abiertos | sí, si se abre la desintegración del protón | sí, igual |
| protón sin vevs | permitido | prohibido (familias) | **prohibido** |
| protón con todas las masas | permitido | permitido | permitido |
| B − L de gauge | no mirado | sí, no se puede romper | **sí, se puede romper** |

## 7. Límites

* Falta la masa a un lazo de los escalares cargados. Es lo que puede hundir el valle, y también lo que dice si el Higgs y los squarks quedan bien.
* V sale de la fórmula de la banda, no de la integral completa. Cerca del muro el error puede ser mayor.
* El cuártico a nivel árbol no está calculado.
* La unión de «valle» y «vevs que dan masas» no está estudiada: el valle tiene todos esos vevs a cero.
* Que las partículas extra no se hayan visto no descarta el modelo: su masa es una pregunta abierta.
* El lazo entero depende de g⁴; dos lazos, sin calcular.

## 8. Estado de cada afirmación

| afirmación | estado |
|---|---|
| espectro en tres puntos | numerical, dos métodos (el genérico, uno; sus etiquetas, el tercero) |
| cargas y anomalías | symbolic sobre la lista de estados |
| ningún cúbico en el genérico ni en el valle | numerical |
| no hay mínimo con n ≤ 0 | symbolic y numerical, orden dominante |
| mínimo local en los 15 módulos a m₃/₂ fija | numerical |
| V empuja m₃/₂ hasta el taquión | numerical |
| rangos de masas y reglas del protón | numerical, necesarias |
| no hay vacío con todas las masas y protón estable | conjecture, búsqueda al azar |

## 9. Propuesta de registro (en inglés)

1. *Model P: three net families, k_Y/k_2 = 5/3, standard charges at every mass level, no charged exotic beyond 4 d^c, 4 L and 2 e^c pairs, supersymmetric boundary; checked by three methods.* `numerical`
2. *No cubic coupling of massless scalars is allowed at generic points of P; the N_b = N_f point is a saddle and no minimum has n <= 0.* `numerical`
3. *P has a local minimum of the one-loop V over the 15 torus moduli at fixed gravitino mass, with unbroken Standard Model; V then drives the gravitino mass up to a neutral tachyon at 0.40 to 0.41 M_s.* `numerical`
4. *Selection rules of P: masses, B - L and proton.* `numerical`

## 10. Reproducir y siguiente paso

* [`e6_model_p.py`](../scripts/e6_model_p.py) `DIR check | exact | pairs | wall | rules | vacua N`
* [`e6_model_p_labels.py`](../scripts/e6_model_p_labels.py) `DIR` (tercer método)
* [`e6_model_p_energy.py`](../scripts/e6_model_p_energy.py) `DIR points | descend | valley | ray`
* [`e6_model_p_bound.py`](../scripts/e6_model_p_bound.py) `DIR` (2 min, 4 GB)
* Datos: [`e6_model_p.json`](../data/e6_model_p.json). DIR contiene `orb0.pkl`.

**Siguiente paso exacto:** la masa a un lazo, en el valle, de los escalares de θ y θ³ (sectores (1,0), (3,0), (0,0), (5,1) y (3,1) de `e6_model_p.model("valley")`). Es la función de dos puntos a momento cero; cerca del borde se reduce a la suma sobre estados 5D con el Casimir de las cargas que siente cada extremo. Primero los 11 dobletes de Higgs y los 14 tripletes de color: signo de cada uno.

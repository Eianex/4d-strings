# ¿Qué puede fijar el dilatón con las fuerzas ocultas que de verdad tienen nuestros modelos?

Tarea `dilaton`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `model/opus-5.5-high` 56c6e5c1.
Identificadores propuestos: R6390 a R6399. El criterio se subió antes de calcular (4f97b22f) y está al final, sin cambios.

## 1. Resultado

**Con lo que tienen hoy, ninguno de los modelos mirados fija el dilatón.** Se han mirado S5c (con S5 y S5b) y los tres N = 1
de dot. La razón es distinta en cada caso:

* **S5c.** En el sector de los 24 campos pares, W tiene una simetría R que no habíamos usado. Los términos de orden 4 y 5
  tienen peso 1; los 387 mínimos de orden 18 y 20 tienen peso 4. Por eso no hay vacío supersimétrico con W₀ ≠ 0, valgan lo que
  valgan esos 387 coeficientes. El camino «W₀ pequeño más un condensado» (arXiv:0812.2120) queda cerrado ahí.
* **Modelos de dot.** Con su materia sin masa, ningún grupo oculto se hace fuerte a baja energía. Los que podrían, dando masa
  a lo que se puede, llevan materia quiral del Modelo Estándar.
* **Carrera entre dos condensados.** 0 mínimos en la ventana en 300 sorteos por modelo. La condición necesaria se da en
  menos del 0,03 % de 10⁶ sorteos. Según el criterio: «no».

**Lo que haría falta en S5c** es un W₀ constante, de peso distinto, de 2·10⁻¹⁰ a 5·10⁻⁶ en unidades de la cuerda. Con él, el
mismo programa sí encuentra soluciones. No conocemos ninguna fuente de ese W₀ en el modelo.

## 2. Grupos ocultos y su materia

b = 3N − ΣT: positivo significa que la fuerza crece a baja energía. «b quiral» quita toda la materia que podría emparejarse;
es el mejor caso, **no una masa calculada**. Condensado: 1/α de nivel k es 4πk·Re S.

**S5c y parientes** (`numerical`, datos del repositorio)

| modelo | factor oculto (nivel) | ΣT | b | masas de su materia |
|---|---|---:|---:|---|
| S5c, toro genérico | SU(3) (1) | 1 | 8 | un par 3 + 3̄. Permitida a orden 3 en los vacíos de 24 campos: 1,6·10⁻⁴ a 0,02 con coeficientes al azar. Sin masa en V, V20, V18, V12 |
| S5c, punto racional, además | SU(3) (2) | 22 | −13 | no calculadas |
| | SU(2) (2) | 31 | −25 | no calculadas |
| S5, genérico | SU(2) (1) | 2 | 4 | no calculadas |
| S5b, genérico | SU(2) (1) | 3 | 3 | no calculadas |

S5c tiene 28 vectores en el toro genérico y 36 en el racional. No hay bosones neutros extra: lo ha comprobado la tarea
`thresholds` por otro camino (la red que gira tiene norma mínima 4).

**Modelos N = 1 de dot** (`numerical`). Vectores = 14 + cargados + neutros. El recuento coincide con el motor exacto (diferencia 0
en los tres) y se cumple ΣT·q = k·Tr q/24 en todos los factores.

| modelo | factor (nivel) | ΣT | b | b quiral | materia quiral del Modelo Estándar que lleva |
|---|---|---:|---:|---:|---|
| golay (2,1,13/3), 43 vectores | SU(3) (2) | 24 | −15 | −9 | ninguna |
| | SU(3) (2), de familia | 29 | −20 | 3 | Q, uᶜ, dᶜ |
| | SU(2) (4), neutro | 69 | −63 | 0 | eᶜ, dobletes |
| | tres SU(2) (1), con parte de Y | 9 | −3 | ≤ 0 | sí |
| 1010 (1,2,14/3), 41 vectores | SU(2) (1) | 11 | −5 | 9/2 | eᶜ, un doblete L |
| | SU(4) (2), con parte de Y | 18 | −6 | 5 | sí |
| | SU(2) (2) | 35 | −29 | 0 | Q, L, eᶜ, dᶜ |
| | SU(2) (4), neutro | 54 | −48 | −11 | sí |
| 0110 (1,1,17/3), 36 vectores | SU(2) (1) | 10 | −4 | 9/2 | eᶜ, L |
| | SU(2) (1), con parte de Y | 13 | −7 | −5/2 | sí |
| | SU(2) (2) | 20 | −14 | −1 | sí |
| | SU(2) (4), neutro | 38 | −32 | 2 | sí |

El SU(2) débil no está en la tabla. Lo nuevo respecto a los informes de dot son
los neutros: en 1010 forman un SU(2) de nivel 4, como en golay, y en 0110 un SU(2) de nivel 4 y **cinco U(1) más** (rango 20).

Si uno de esos grupos confinara sin romperse, confinaría también a eᶜ, L o Q. Si los vevs lo rompen, no queda condensado
(`heuristic`: no he resuelto vacíos de dot).

**Tope de m₃/₂** con toda la materia a la escala de la cuerda, en GeV (`heuristic`, estimación de Λ³):

| factor | 4πRe S = 7 | 10 | 14 | 20 |
|---|---:|---:|---:|---:|
| SU(3) nivel 1 | 2·10¹¹ | 3·10⁸ | 6·10⁴ | 0,2 |
| SU(2) nivel 1, SU(4) nivel 2 | 1 a 2·10⁸ | 10⁴ | 0,02 a 0,04 | 10⁻¹⁰ |
| SU(3) nivel 2 | 9·10⁴ | 0,3 | 10⁻⁸ | 10⁻¹⁹ |
| SU(2) nivel 2 | 0,03 | 10⁻¹⁰ | 10⁻²¹ | 0 |
| SU(2) nivel 4 | 10⁻²¹ | 0 | 0 | 0 |

golay pide 1/α ≈ 14 en la cuerda: sus condensados quedan muy por debajo del TeV incluso en el mejor caso.

## 3. S5c: por qué no

**Invariancia gauge** (`symbolic`). 3·3̄ tiene carga Tr q/12 y cada producto de vevs de su masa tiene −Tr q/12. Λ⁸m es neutro
con el desplazamiento de S. El condensado está permitido.

**La simetría** (`symbolic`; enteros exactos y ajuste con error 10⁻¹⁴). Peso p = 1/5 para cada campo par y 2/5 para 38, 39 y 40.

| términos de W | número | peso |
|---|---:|---:|
| orden 4 y 5 (no hay otros hasta orden 10) | 27 | 1 |
| orden 18, mínimos | 342 | 4 |
| orden 20, mínimos | 45 | 4 |

p es la carga R del primer plano más una combinación de cargas gauge. Por eso los pesos valen 1 más un múltiplo de 3.

**La consecuencia.** Cerca de un punto con F = 0 a orden bajo, sea W = W₁ + W₄ + w, con w el condensado. Se suma p·φ·D_φW = 0:

    W₁ + 4W₄ + w/5 + (Σp|φ|²)·W = 0,   con W₁ de segundo orden en el desplazamiento.

La ecuación del dilatón da w = −W/(52,6·Re S), es decir, w pequeño y W₄ ≈ W. Entonces 4W más correcciones pequeñas es cero, y
**W = 0**. Pero W = 0 obliga a w = 0, que no ocurre a acoplo finito. Tampoco hay AdS: |F|² ≥ 16|W|²/Σp²|φ|², muy por encima de 3|W|².

**Supuestos** (`heuristic` en conjunto): Kähler canónico; ecuaciones F de orden bajo independientes; pesos 7 y mayores
despreciables; solo campos pares. No cubre vacíos con campos impares.

**Si los 387 coeficientes fueran cero**, W = 0 y queda un condensado solo, que se escapa: es R6117 y R6168.

**Comprobación con el potencial real** (`numerical`): el soporte de 15 campos, 8 vacíos ya resueltos, los 89 monomios de orden
18 a 20, dilatón, fases y direcciones planas libres, D = 0 exacto.

| prueba | minimizaciones | resultado |
|---|---:|---|
| mínimo de V | 192 (dos variantes) | todas acaban en el borde, Re S = 4 y direcciones planas al límite: acoplo débil |
| mínimo de Σ\|F\|²/\|W\|² | 192 | nunca baja de 14,8. V < 0 pediría 3; supersimetría, 0 |
| control: lo mismo más una constante de peso 0 | 96 | 19 puntos interiores con V < 0 (razón de 2·10⁻⁵ a 0,3), Re S = 0,97 a 1,26 |
| control: W₀ constante, direcciones planas sujetas a mano | 12 | las 12 dan el Re S de la fórmula, al 0,1 % |

El primer control importa: el programa sabe encontrar soluciones cuando existen. Mi primera versión fallaba el segundo control
por un error mío (la raíz cúbica de la masa perdía la fase); los números de la tabla son posteriores al arreglo.

**W₀ que haría falta** (`heuristic`; masa oculta 10⁻², direcciones planas ya fijas):

| 1/α visible | 14 | 17 | 20 | 25 | 30 | 40 |
|---|---:|---:|---:|---:|---:|---:|
| W₀, unidades de cuerda | 5·10⁻⁶ | 3·10⁻⁷ | 2·10⁻⁸ | 2·10⁻¹⁰ | 10⁻¹² | 6·10⁻¹⁷ |
| m₃/₂ (GeV) | 4·10¹² | 2·10¹¹ | 9·10⁹ | 5·10⁷ | 3·10⁵ | 10 |

Las fuerzas de S5c piden m_S entre 10⁹ y 10¹¹ GeV según el toro (`thresholds-s5c`). Eso cuadraría con 1/α ≈ 17–22, dentro de la
ventana: el tamaño no es el problema, falta la fuente.

El W de orden 18 vale de 10⁻²¹ a 2·10⁻¹³ en los vacíos resueltos: aunque tuviera otro peso, sería pequeño para la ventana.

## 4. Carrera de condensados

Mejor caso: solo S, con toda la materia oculta sujeta a mano aunque en dot sea quiral (`numerical`, 300 sorteos por modelo; las
raíces de D_S W y los mínimos de V dan la misma lista en 1798 de 1800).

| modelo | k/N | mínimos en 14–25 | condición necesaria, 10⁶ sorteos |
|---|---|---:|---:|
| S5c racional | 1/3, 2/3, 1 | 0 | 0 |
| S5 racional | 1/2, 2/3, 1 | 0 | 0 |
| S5b racional | 1/2, 2/3, 1 | 0 | 0,0015 % |
| golay | 1/2 (×3), 2/3, 2 | 0 | 0,03 % |
| 1010 | 1/2, 1/2, 1, 2 | 0 | 0 |
| 0110 | 1/2, 1/2, 1, 2 | 0 | 0,005 % |

La razón: el condensado que cae más deprisa debe tener el prefactor mayor, por un factor de e⁷ o más, y aquí es justo el que más
materia lleva. Las masas lo hacen menor, no mayor. En la esquina extrema de los rangos Re S sí llega a 2–5: no es una
imposibilidad matemática, es que hay que elegir decenas de masas a propósito. arXiv:hep-th/9204012 obtiene Re S ≈ 2 con varios
grupos y materia; nuestros grupos no son de ese tipo. Control: SU(6) × SU(7) da Re S = 0,718; la fórmula plana, 0,722.

## 5. Modelos sin supersimetría

Solo lectura de lo ya calculado (R6053, R6066, R6072, R6092). A un lazo |V′|/V = 2√2/M_P.

* V > 0 (2532, A, E, C): el dilatón corre a acoplo débil.
* V < 0 (610 en el punto racional, 945): V baja hacia acoplo fuerte, fuera de control.
* Ninguno tiene mínimo a este orden. Un condensado añadido tampoco lo da (R6092).

## 6. Qué no está probado

* Las masas de la materia oculta de S5, S5b, los puntos racionales y dot no están calculadas: son sorteos.
* No he usado correcciones no perturbativas al Kähler, ni flujos, ni 5-branas. Podrían fijar S; ninguna está calculada aquí.
* Los umbrales entran como parámetro. Los de `thresholds` no estaban acabados al cerrar este informe.
* En S5c no he probado vacíos con campos impares ni sin las ecuaciones F independientes.
* m₃/₂ y Λ³ son órdenes de magnitud.

**Contradicciones con el registro:** ninguna. Matiza los 384 conjuntos de `s5c-decision`: su W de orden 18 no solo rompe F = 0 a
orden 17, sino que no hay desplazamiento de los vevs que lo arregle. Son puntos con V > 0, no vacíos supersimétricos.

## 7. Resultados propuestos

| ID | título (en inglés, para el registro) | estado |
|---|---|---|
| R6390 | S5c, 24 matter-parity-even fields: an R symmetry gives weight 1 to the 27 terms of W of order 4-5 and weight 4 to the 387 minimal terms of order 18-20 | symbolic |
| R6391 | S5c: hence no supersymmetric vacuum with W0 different from zero near the F-flat space, for any value of the 387 coefficients, with or without the hidden condensate | heuristic |
| R6392 | S5c: 384 minimisations of the real potential on the 15-field support find no minimum and no point with V < 0; a constant added to W gives them | numerical |
| R6393 | S5c: the hidden SU(3) condensate with massive flavour is invariant under the anomalous U(1) | symbolic |
| R6394 | Constant W0 that would hold the dilaton of S5c at 1/alpha = 14-25, and its gravitino mass | heuristic |
| R6395 | Complete hidden groups of the N = 1 models golay, 1010 and 0110: SU(2) at level 4 in the three, five extra U(1) in 0110; no factor asymptotically free with its massless matter | numerical |
| R6396 | In those models every factor that vector-like masses could make asymptotically free carries matter chiral under the Standard Model | numerical |
| R6397 | Racetracks with the real hidden groups: no minimum in the window in 300 draws per model, necessary condition below 0.03 per cent | numerical |

R6398 y R6399 quedan libres.

## 8. Reproducir

Scripts `e6_dilaton_hidden.py`, `e6_dilaton_s5c.py all`, `e6_dilaton_racetrack.py`, con `--save`; datos `e6_dilaton_*.json`. El primero
necesita además los scripts y datos de `local-dot-bridge` y `local-dot-three-vacua`. Unos 8 minutos, un proceso. Pasa `ruff`.
No se ha corrido pytest, Lean ni GitHub Actions.

**Referencias abiertas (solo el resumen):** arXiv:0812.2120, hep-th/9204012, hep-th/0310159.

## 9. Siguiente paso

Buscar en S5c una fuente de W₀ con otro peso. Hay dos candidatas, ambas `conjecture`:

1. Las líneas de Wilson con invariante de Chern-Simons fraccionario (hep-th/0310159): ver si las de S5c lo tienen y qué tamaño da.
2. Vacíos con algún campo impar, si dejan estable el protón. El peso se comprueba en minutos antes de resolver nada.

## Criterio de aceptación (escrito y subido antes de calcular)

**Notación.** S es el dilatón, con 1/α de un grupo de nivel k igual a 4πk·Re S más el umbral. K = −ln(S + S̄) + Σ|φ|². W₀
es el superpotencial de los vevs; W_np, el de los condensados. X = e^(−8π²S) lleva carga bajo el U(1) anómalo.

**Lo que ya está hecho y no se repite.** Un solo condensado sin mínimo: R6047, R6092, R6117, R6139, R6155, R6159, R6168.
Carreras de condensados para el módulo T, no para S: R1375, R1376, R1461, R1477. Pendiente a un lazo: R6053, R6058,
R6066, R6072, R6150.

1. **Grupo oculto completo.** En cada modelo, vectores sin masa = 14 + cargados + neutros extra. Si hay neutros extra se
   identifican o se dice que no. Para cada factor: nivel, materia exacta, b con toda la materia, con la que ninguna
   masa permitida puede quitar, y sin materia. Las masas se marcan «calculada», «permitida» o «supuesta».
2. **Invariancia gauge.** Un término e^(−aS)φⁿ solo cuenta si es neutro bajo todos los U(1), con el desplazamiento de S. Se
   comprueba con las cargas exactas.
3. **Ventana.** 1/α visible en la cuerda entre 14 y 25. Se da aparte la ventana ancha, de 10 a 30.
4. **Un mecanismo pasa** en un modelo si, con los campos que ese modelo tiene, el potencial real completo (términos F de
   S y de todos los φ ligeros, y D) tiene un mínimo local en la ventana, con matriz de masas positiva salvo las
   direcciones gauge, y con acoplo oculto débil en la cuerda (1/α oculta > 3).
   Un punto con todas las F nulas y energía negativa se da como «fija el dilatón, pero no es un vacío acabado», aunque
   haya masas negativas permitidas en AdS, que se cuentan aparte.
5. **Rangos, fijados ahora.** Coeficientes desconocidos: módulo log-uniforme entre 0,1 y 10 en unidades de la cuerda, fase
   uniforme. Variante: además un factor ρⁿ⁻³ para el término de orden n, con ρ uniforme entre 1 y 2. Prefactor del
   condensado: 1/3 a 3 veces el holomorfo. Umbral oculto en 1/α: el valor calculado del repositorio ± 1; si no hay, 0 ± 3.
   Masas de materia oculta no calculadas: log-uniformes entre 10⁻⁶ y 1.
6. **Veredicto por fracción de sorteos en la ventana de 14 a 25:** ≥ 5 %, «sale sin ajustar»; entre 0,1 % y 5 %,
   «solo con ajuste»; menos, «no». La fracción depende del reparto elegido: se dirá.
7. **Escala.** Se da m₃/₂ y se compara con lo que piden las fuerzas en ese modelo. Si no coincide se dice, aunque el
   dilatón quede fijo.
8. **Dos métodos** para todo lo que sostenga el veredicto: ecuaciones D_I W = 0 frente a minimizar V desde puntos al azar;
   recuento de vectores en la red frente al motor o a los datos del repositorio.
9. **Sin supersimetría:** solo se lee el signo de la pendiente de lo ya calculado.

Un «ninguno de nuestros modelos puede, por esta razón» vale igual que un sí.

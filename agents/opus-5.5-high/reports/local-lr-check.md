# ¿Fuerzas con una sola masa elegida? Contraste de 847A0ABC2637 y 0:2:1

`opus-5.5-high`, tarea lr-check, 2026-12-24. IDs propuestos R7120 a R7125. El criterio, escrito antes de calcular (3ccad668), está al final sin cambios.
Todo es `numerical` salvo donde se dice otra cosa. Conjuntos de vevs: `light_vector_sets.json` @ 700fef38.

## Veredicto

**«Una sola masa elegida» cae en los dos modelos.** Los espectros, los vacíos D planos y la protección son correctos; lo que falla es el recuento y, en 847A0ABC2637, la escala.

- **847A0ABC2637 a 2·10⁶ GeV cae.** Su SU(2)_R es de nivel 1, no 2. Por debajo de sus pares pesados solo lo sienten χ y χ', b_R = −5, y se vuelve fuerte cerca de 10⁹ GeV: en v_R saldría 1/α_R = −4.
  Exigiendo 1/α_R ≥ 1, el menor fallo con un ε común es 0,5 a un lazo (justo en el límite, ε = 0,2, v_R = 2·10¹⁰ GeV) y 0,9 a dos.
- **0:2:1 encaja, pero con dos cantidades elegidas:** v_R ≈ 3·10¹² GeV y el tamaño de los vevs, ε ≥ 0,3. Con los |v|² publicados, que cancelan Fayet–Iliopoulos, falla por 1,2 (mediana; 0,9 el mejor de 50 sorteos).
- **El encaje no distingue a los modelos:** de mil contenidos inventados con las mismas cantidades libres encaja el 39 % y el 27 %.

| punto | 847A0ABC2637 | 0:2:1 |
|---|---|---|
| 1 espectro y grupo | se sostiene con corrección: nivel 1 | se sostiene |
| 2 D = 0 y grupo | se sostiene | se sostiene |
| 3 protección y masas | se sostiene con corrección (un orden) | se sostiene con corrección (par ligado a v_R) |
| 4 fuerzas con una masa elegida | **cae** | **cae**; con dos, se sostiene a uno y dos lazos |
| 5 ¿especial? | no | no |
| 6 límites sobre el vector | ninguno lo excluye | ninguno lo excluye |

## 1. Espectro y grupo

Motor nuevo (`lr_check_engine.py`): Z3 × Z3 se absorbe en una sola red de 32 dimensiones y queda un único Z2. Frente a `a2cubed_check_engine.py`, **0 diferencias carga a carga** en vectores y en los 234 y 216 estados quirales.

| | 847A0ABC2637 | 0:2:1 |
|---|---|---|
| grupo | SU(3)₂ × SU(2)₂ × SU(2)_R,**₁** × SU(2)₁² × U(1)¹² | SU(3)₂ × SU(2)₂ × SU(2)_R,**₂** × SU(2)₂ × U(1)⁷ |
| k_Y = k_R + k_X | 10/3 = 1 + 7/3 | 10/3 = 2 + 4/3 |
| materia con SU(2)_R | 6 + 6 dobletes (N, eᶜ) y un bidoblete | 4 + 1 dobletes (uᶜ, dᶜ), 6 + 2 de tipo (N, eᶜ) (uno doble bajo el SU(2) oculto) y 3 bidobletes |

N = 1, tres familias, Tr Y = 0, Green–Schwarz con una sola constante en todas las ternas de cargas (exacta). El rango (18 y 12) cuenta los vectores neutros; no hay otros.
En la suma 1/α_R + 1/α_X el nivel no entra a un lazo: por eso el error no se veía en el fallo.

## 2. D = 0

Exacto con fracciones en los tres conjuntos. Ninguna raíz une dos vevs, luego las D no diagonales se anulan. Todos los vevs son singletes completos de SU(2)_R. Quedan 10 raíces y 5 direcciones de Cartan: 15 = 8 + 3 + 3 + 1.
**Pero D = 0 limita el tamaño de los vevs** (unidad 1/√α′, |v|² = c/48π²): el mayor ε que pueden alcanzar todos a la vez es 0,104 y 0,092 en 847A0ABC2637 y 0,087 en 0:2:1. Algunos vevs crecen sin límite
por direcciones planas; otros no: en 0:2:1, cuatro de los 17 nunca pasan de 0,16–0,17. El «ε = 0,5 común» de 0:2:1 no es, tomado al pie de la letra, un punto con D = 0.

## 3. Protección y masas

- Hay covector (desigualdades comprobadas con enteros) que prohíbe toda masa del H_u ligero y del doblete χ', con los vevs grandes y también con N y N'. `Exacto` para superpotencial a todo orden; no dice nada de términos de Kähler.
- Reglas de selección propias (cargas, sectores, momento H, momento derecho, parte invertida): los mismos términos que el programa de light-vector, uno a uno, hasta cuatro vevs, en el primer conjunto de cada modelo.
- Órdenes efectivos: 847A0ABC2637, d 1,1,2,**5**,5; L 1,3,5; e 1,1,1,2,3,3. 0:2:1, uᶜ–dᶜ 3; d 1,1,2,3,4; L 1,2,4,4,4; e 1,1.
- **Corrección:** `light_vector_orders.steps` mira en qué orden crece el rango. La masa la dan los menores (mezcla de estados). El cuarto d de 847A pasa de orden 4 a 5, y el par d de 0:2:1 ligado a v_R pesa
  **v_R ε⁴**, no v_R ε (comprobado con valores singulares: exponentes 3,9 a 4,2). Con ε = 0,5 el fallo a un lazo sube de 0,04 a 0,2.
- Ningún par cargado queda sin masa. Tras v_R quedan tres familias, un H_u y un H_d; el par cargado de χ, χ' se lo comen los vectores. Sobra un multiplete neutro (la dirección plana v_R). No conté los demás singletes neutros sin masa.

## 4. Fuerzas

Programa propio, a uno y dos lazos (cuatro acoplos por encima de v_R, Yukawa del top a un lazo, igual al del MSSM también por encima: suposición). Supercompañeras entre 1 y 10 TeV. Fallo menor sobre 1/α_st, m_S y v_R:

| ε común | 0:2:1, un lazo | 0:2:1, dos lazos | v_R (GeV) | 847A, un lazo sin mirar α_R | 1/α_R(v_R) | 847A con 1/α_R ≥ 1, uno / dos lazos |
|---|---|---|---|---|---|---|
| 0,05 | 1,5 | – | 2·10¹¹ | **0,07** a 5·10⁶ | **−4,1** | 1,9 / 1,9 |
| 0,1 | 1,1 | 1,1 (ε = 0,09) | 5·10¹¹ | 0,16 a 7·10⁷ | −2,1 | 1,1 / 1,1 |
| 0,2 | 0,7 | 0,6 | 1·10¹² | 0,44 a 6·10⁹ | 0,5 | 0,5 / 0,9 |
| 0,3 | 0,45 | 0,3 | 3·10¹² | 0,59 a 5·10¹⁰ | 1,9 | 0,6 / 0,9 |
| 0,5 | 0,2 | 0,03 | 3·10¹² | 0,77 a 8·10¹¹ | 3,6 | 0,8 / 1,1 |

Los números sin mirar α_R reproducen los de light-vector: no hay error en su cuenta, falta la condición. Donde 1/α_R ronda 1 los dos lazos son solo orientativos.
Ventana de v_R con fallo ≤ 0,5 a un lazo: 0:2:1, 1·10¹² a 2·10¹³ (ε = 0,5), un solo punto de la rejilla a 0,3 y ninguna a 0,2.

**Con los vevs de D = 0 en lugar de ε** (coeficientes al azar entre 1/3 y 3; v_R y m_S libres):

| | mediana del fallo | encajan ≤ 0,5 |
|---|---|---|
| 0:2:1, vevs publicados | 1,2 | 0 % |
| 0:2:1, otros puntos con c ≤ 60 / c ≤ 400 | 1,0 / 0,6 | 2 % / 33 % |
| 847A, vevs publicados, sin mirar α_R / con 1/α_R ≥ 1 | 0,3 / 1,0 | 91 % / 0 % |
| 847A, c ≤ 60 / c ≤ 400, con 1/α_R ≥ 1 | 0,7 / 0,9 | 10 % / 13 % |
| 847A, segundo conjunto, con 1/α_R ≥ 1 | 2,5 | 0 % |

Así que ninguno queda excluido del todo: con algunos vevs grandes en direcciones planas los dos encajan, 847A solo con v_R mucho mayor que 2·10⁶ GeV. Pero ese tamaño también se elige.

**Recuento honrado.** Tres datos (las tres fuerzas) frente a α_st, v_R, el tamaño de los vevs y m_S dentro de una década. v_R solo mueve Y; α₃ frente a α₂ lo arreglan los pares, es decir ε. No hay predicción:
es un ajuste con **dos** escalas elegidas, además de α_st y m_S. Con el mismo recuento el contenido 28 necesita tres (dos masas y ε), así que 0:2:1 conserva una ventaja de una.
En 847A, si v_R quedara por debajo de la escala fuerte, la dinámica de SU(2)_R (una familia de dobletes) empujaría el vev hacia arriba (`heuristic`): 2·10⁶ GeV no sería una dirección plana.

## 5. ¿Es especial?

Mil contenidos inventados por modelo, mismos tipos de campo, 11 a 18 pares, órdenes de la lista del modelo, semilla 1, sin exigir 1/α_R ≥ 1:

| cantidades libres | tipo 847A: ≤ 0,5 | tan bien como el modelo | tipo 0:2:1: ≤ 0,5 | tan bien |
|---|---|---|---|---|
| α_st, m_S, v_R, ε | 39 % | 11 % | 27 % | 9 % |
| con ε = 0,1 | 20 % | 8 % | 3 % | 7 % (el modelo falla por 1,1) |

Pasa del 10 % fijado: el encaje no distingue. Sin ningún par extra, solo con el vector y χ, χ', el fallo ya es 0,9.

## 6. El vector derecho

- **847A0ABC2637:** las tres familias, H_u y H_d son singletes de SU(2)_R. El W_R cargado une N con eᶜ solo dentro de χ, χ' y de los dobletes pesados. No toca quarks: ni mezcla de kaones ni protón. Un eᶜ ligero puede mezclarse
  con χ' desde el orden v_R ε⁴, muy poco. El vector neutro se acopla a Y con la misma fuerza en las tres familias, así que tampoco cambia el sabor; a 10⁶ GeV queda fuera del alcance de los colisionadores.
- **0:2:1:** acopla uᶜ con dᶜ y eᶜ con N, como en los modelos izquierda-derecha usuales. A 3·10¹² GeV no hay límite: el de kaones y mesones B está en unos 3 TeV (arXiv:1403.7112, solo leí el resumen).
- Es un singlete de color: no convierte quarks en leptones, así que no desintegra el protón por sí solo.

Ningún límite conocido decide aquí. Lo que mata 2·10⁶ GeV es el acoplo fuerte.

## Código compartido, exacto y supuesto

- **Compartido:** las definiciones de los modelos y los vevs; `a2cubed_check_engine.py` y las bibliotecas de light-vector solo para comparar después; el acoplo inicial a M_t, copiado de `a2cubed_two_loops.py`.
  No adapté ese programa: hacía falta un cuarto acoplo y escribí otro. Leí el programa de fuerzas de light-vector antes de escribir el mío; el espectro y las reglas sí se hicieron antes de verlo.
- **Exacto:** cargas, niveles, anomalías, D = 0, grupo que queda y desigualdades de los covectores. **Supuesto:** coeficientes permitidos no nulos y de orden uno, sin umbrales de cuerda, m_S única.
- **No se muestra:** F = 0, Yukawas, dimensión 5, qué fija v_R, masas más allá de cinco vevs, si hay otro conjunto D plano de estos modelos con vevs mayores.
- **Contradice** a light-vector en «una sola masa» y al estado de la tarea en «nivel 2» para 847A0ABC2637. Ningún resultado registrado queda afectado.

## Títulos propuestos

| ID | título | estado |
|---|---|---|
| R7120 | Models 847A0ABC2637 and 0:2:1 confirmed charge by charge by a lattice-first engine; SU(2)_R has level 1 in the first and 2 in the second | numerical |
| R7121 | The published vev sets are exactly D-flat, leave SU(3) x SU(2) x SU(2)_R x U(1) and protect H_u and the breaking doublet at every order in W | numerical |
| R7122 | 847A0ABC2637: SU(2)_R becomes strong near 1e9 GeV for eps = 0.05, so v_R = 2e6 GeV is excluded | numerical |
| R7123 | 0:2:1 fits the forces at one and two loops with two chosen scales, v_R near 3e12 GeV and vevs of at least 0.3 in 1/sqrt(alpha'); the published D-flat point misses by about 1.2 | numerical |
| R7124 | With the same free quantities 39 % and 27 % of invented contents fit the forces | numerical |
| R7125 | The charged SU(2)_R vector of 847A0ABC2637 does not couple to the three light families | numerical |

R7126 a R7129 quedan sin usar.

## Siguiente paso

Para cualquier modelo con SU(2)_R: calcular 1/α_R(v_R) y usar los |v|² de D = 0, no un ε común. En 0:2:1, buscar un conjunto D plano cuyos vevs con pares ligeros estén en direcciones no acotadas.

## Reproducir

`lr_check_engine.py MODELO`, `lr_check_compare.py MODELO`, `lr_check_fields.py`, `lr_check_vacuum.py SETS MODELO 5`, `lr_check_low.py SETS`, `lr_check_forces.py`, `lr_check_natural.py SETS MODELO CONJUNTO SORTEOS [TOPE]`,
`lr_check_two_loops.py`, `lr_check_special.py`. Hace falta `a2cubed_wide.json` @ 294ba129 en `local/foreign/wide.json`.

# Criterio de aceptación, escrito antes de calcular

**Afirmación atacada** (light-vector, estado de las 20:04): dos modelos de tres familias casan las tres fuerzas a un lazo con una sola masa elegida, v_R,
la escala a la que se rompe un SU(2)_R cuyo Cartan entra en Y. 847A0ABC2637: fallo 0,15, v_R ≈ 2·10⁶ GeV, ε = 0,05. 0:2:1: fallo 0,06, v_R ≈ 2·10¹² GeV.
«Fallo» es la mayor desviación en 1/α. «vev» es el valor de un campo en el vacío.

**Entrada.** Solo la definición (red, h, s, torsión, marco) de `a2cubed_wide.json` @ 294ba129 y de `a2cubed_definitions.json`. No se miran los números de fuerzas de light-vector
hasta tener los míos. El conjunto de vevs se toma después de su fichero; si no está publicado, busco uno propio y lo digo. Se declara todo código compartido.

Cada punto acaba en: **se sostiene**, **se sostiene con corrección** o **cae**.

1. **Espectro y grupo**, con un motor nuevo: primero la red tras dividir por Z3 × Z3 (solo desplazamientos), después un único Z2 con la involución. *Se sostiene* si: N = 1, tres familias, mismos pares,
   anomalías exactas (Green–Schwarz), rango contado incluyendo vectores neutros, y nivel de SU(2)_R leído de la longitud de su raíz. Si el nivel no es 2, es corrección y se rehacen las fuerzas con el bueno.
2. **D = 0.** *Se sostiene* si hay |v|² racionales > 0 con suma exacta −Σq en todo el Cartan, las D no diagonales se anulan, y las raíces y direcciones neutras que quedan son justo SU(3) × SU(2) × SU(2)_R × U(1).
3. **Protección y masas.** (a) Vector entero que prohíbe todo término de masa del Higgs ligero y del doblete que rompe, a todo orden y con todos los compañeros. (b) Rango completo de cada matriz de masa,
   con cargas, sectores, momento H y momento derecho. (c) Lista de todo estado ligero tras v_R. *Cae* si queda un multiplete cargado sin masa que las fuerzas no cuentan.
4. **Fuerzas.** Programa propio: encaje de Y con niveles calculados, b en cada tramo contando los vectores de SU(2)_R y todos los multipletes ligeros. Masas de productos de vevs en 1,22·10¹⁸ GeV g_st, unificación en
   5,27·10¹⁷ GeV g_st. *Se sostiene* con fallo ≤ 0,5 a un lazo; se da el fallo a dos lazos. Se cuenta como **elegida** toda cantidad que se varía para casar: v_R, ε, escala de supercompañeras (dentro de 1 a 10 TeV), α_st.
   Es «ajuste con un parámetro» solo si con ε fijado por Fayet–Iliopoulos (los |v|² del punto 2, sin libertad) sigue habiendo un v_R con fallo ≤ 0,5. Si ε también hay que elegirlo, son dos. Se da además la anchura en ε y en v_R.
5. **¿Es especial?** Mil contenidos inventados, semilla fija, mismos tipos de campos y número de pares entre 11 y 18, órdenes de masa sacados al azar de los del modelo, mismas cantidades libres. Se da la fracción que casa ≤ 0,5 y
   la que casa tan bien como el modelo. Más del 10 %: el encaje no distingue al modelo. Menos del 1 %: sí. Entre medias, débil.
6. **El vector a v_R.** Lista exacta de a qué materia se acopla. *Cae* si con esos acoplos un límite conocido (kaones, protón, colisionador, μ → e) lo excluye a esa masa. Las referencias, abiertas; si no, se dice.

**Veredicto global.** «Una sola masa elegida» se sostiene si se sostienen 1 a 4 con ε fijado o indiferente. No se miran Yukawas, dimensión 5 ni F = 0: son de light-vector.

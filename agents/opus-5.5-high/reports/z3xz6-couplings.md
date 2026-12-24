# Los acoplos cúbicos de A fila 6: el top vale exactamente g

Tarea `z3xz6-couplings`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa [`local-z3xz6-check.md`](local-z3xz6-check.md).

M_s es la escala de cuerda, 5,27·10¹⁷ GeV × g_st. g es el acoplo de color y débil en M_s. Los dos tienen nivel 2: g = g_st/√2. «Permitido» es lo que
dejan pasar las reglas de selección. Las variantes se nombran (torsión, elevación), con los índices de `z3xz6_check_spectrum.py`, los mismos que usa el hilo hermano en `local-z3xz6-siblings`.

## 1. Resultado

1. **Todo acoplo cúbico permitido es distinto de cero, y solo hay dos valores: g_st y g_st/√2 = g.** Vale en las nueve variantes. En (0, 0) son 470
   términos de componentes: 434 valen g_st/√2 y 36 valen g_st. *Symbolic la fórmula, numerical la lista.*
2. **y_t(M_s) = g, exacto a nivel árbol.** Igual que el del bottom, el del tau y los que rompen B y L (udd, QLd, LLe). *Symbolic, sección 3.*
3. **Son números puros.** El modelo no tiene ningún campo quiral neutro: no quedan módulos del toro. Solo quedan el dilatón, que fija g_st, y los vevs de campos cargados. *Numerical, 18 sectores.*
4. **El top medido cabe.** Con y_t = g a un lazo y sin β = 1 sale una masa de 188 a 214 GeV: sobra. Los 172,6 GeV piden tan β entre 1,0 y 2,2, o un Higgs ligero que sea solo
   en parte el que se acopla. *Numerical a un lazo, con las hipótesis de la sección 4.*
5. **El protón no recibe ninguna ayuda del tamaño.** udd y QLd son tan fuertes como el top. Hace falta una paridad exacta. *Numerical el coeficiente, heuristic la cota.*

La variante **(1, 2)** da lo mismo: 464 términos, 430 y 34, los mismos dos acoplos del top y los mismos valores.

## 2. La lista

| acoplos entre multipletes, orden cúbico | (0, 0) | (1, 2) | valor |
|---|---:|---:|---|
| Q uᶜ H_u (top) | 2 | 2 | g |
| Q dᶜ L (bottom si L es el Higgs; si no, rompe L) | 6 | 6 | g |
| L L eᶜ (tau si una L es el Higgs; si no, rompe L) | 5 | 5 | g |
| uᶜ dᶜ dᶜ (rompe B) | 1 | 1 | g |
| masa de un par fraccionario con un singlete: triplete | 14 | 10 | g |
| doblete | 11 | 9 | g |
| singlete de carga 1/2 | 45 | 47 | g; g_st en 4 y 1 |
| masa de dᶜ; de L, H; de eᶜ, con un singlete | 6; 13; 4 | 6; 14; 8 | g; g; g_st |
| todos los multipletes | 204 | 205 | |

L cuenta todos los dobletes con Y = −1/2. El informe anterior daba para udd 2 y para LLe 10: eran componentes, no multipletes. No hay contradicción. Las filas de masas cuentan pares y componentes de singlete.

Por sectores, en (0, 0): 7 acoplos son de campos sin torcer, 17 solo de θ, 8 solo de φ y 172 mezclan los dos. En 133 hay dos campos torcidos por la involución. El sector no cambia el valor.

**Quién es quién en (0, 0)** (números de `z3xz6_check_fields.json`):

| Q | con uᶜ, H_u | con dᶜ, L |
|---|---|---|
| 2 | 44, 68 | 49, 63 · 62, 50 |
| 143 | 121, 164 | 36, 215 · 159, 122 |
| 16 | nada | 36, 0 · 159, 209 |

* Los dos acoplos del top usan Q, uᶜ y H_u distintos. Si el Higgs ligero es c₁H₆₈ + c₂H₁₆₄, las dos masas valen g c₁ y g c₂. **La jerarquía entre charm y top sería la de la mezcla de Higgs**, c₂/c₁ de unas milésimas.
  La tercera familia no tiene masa up a este orden.
* udd usa uᶜ 121 con dᶜ 49 y 227. El uᶜ 44 no entra. Conviene leer el top como **Q2 uᶜ44 H68**.

**No falta ninguna regla a orden cúbico.** Los 470 términos aparecen en un invariante de todo el grupo, con el SU(2) oculto incluido, y ninguno tiene coeficiente cero. Lo mismo en las otras ocho variantes. A órdenes mayores no lo he mirado.

## 3. Por qué sale g

**Los campos.** En la base donde los giros derechos son traslaciones, la parte derecha de cada campo es una sola exponencial. Queda un único giro de verdad: la
involución izquierda, que cambia el signo de 8 direcciones (red E₈ de nivel 2, un solo punto fijo). Todo campo sin masa cargado es de una de tres clases:

| clase | momento en las 8 direcciones | estado |
|---|---|---|
| T, torcido por la involución | – | campo de giro por exponencial |
| E1 | o, con o² = 1 | (P + imagen de P)/√2 |
| E0 | cero | P |

**El coeficiente.** El superpotencial es W = g_st C φ₁φ₂φ₃, con campos de norma 1.

* Tres campos E1: dos de las ocho combinaciones de signos cierran. C = 2 · (1/√2)³ = 1/√2.
* T T E1: dos imágenes, norma 1/√2, y el campo de giro aporta 2^(−o²) = 1/2. C = 2 · (1/√2) · 1/2 = 1/√2.
* E0 E1 E1, T T E0 y E0 E0 E0: C = 1.

Las imágenes suman siempre con la misma fase: θ es una simetría del correlador, deja fijo cada campo e intercambia los dos términos. Por eso no puede haber cancelación.

**El top.** Un campo con color o con carga débil no puede ser E0. Si lo fuera, su compañero de multiplete se obtendría sumando una raíz de nivel 2, que tiene parte impar 1, y sería E1. Los dos tendrían cargas de longitud distinta
(2 y 1), y las reflexiones del grupo conservan esa longitud. Así que en Q uᶜ H_u, Q dᶜ L y uᶜ dᶜ dᶜ los tres campos son T o E1, y **C = 1/√2 siempre**, en las nueve variantes.
Como g_st² = 2 g², y = g. Con eᶜ, que es singlete, el valor g_st también es posible: sale una vez en (0, 2) y una en (1, 1).

**Comprobaciones.**

| prueba | resultado |
|---|---|
| **nivel**: la misma fórmula para vector–campo–campo, 10 vectores por 294 campos, contra el elemento de matriz del grupo dividido por √k | error 1·10⁻¹⁶ en 2 940 casos, 320 no nulos, con y sin giro |
| **simetría**: módulos dentro de cada invariante contra Clebsch–Gordan, 204 órbitas; en las del triplete débil aparece el √2 que pide el grupo | error 1·10⁻¹⁵ |
| **factorización**: con 2^(−p²), la función de cuatro puntos tiende a la identidad con coeficiente 1 | sí, con p² = 1/2, 1, 2 |
| **normalización**: W de N = 4 con SU(3) de nivel 1, tres raíces | y = g |

La primera es la que habría detectado un factor 2 mal puesto. Con otro factor del campo de giro, SU(3) no tendría nivel 2 en los sectores torcidos. Las dos primeras pasan también en (1, 2). Las cuatro son mías.

## 4. De y_t = g a la masa del top

Un lazo, umbrales bruscos, sin umbrales de cuerda. «r» es la fracción del acoplo que ve el Higgs ligero: el coseno de las mezclas, como mucho 1.

**Contenido mínimo.** Las fuerzas no se unen (1/α₂ y 1/α₃ difieren en 1,2 a 1,9). Uso g = g₂; g₃ es entre un 1 y un 4 % menor.

| masa de las supercompañeras (GeV) | g | y_t necesario: tan β = 1,5; 2; 3; 10; 50 | tan β con r = 1 | r con tan β = 10 | m_t con y_t = g, sin β = 1 |
|---:|---:|---|---:|---:|---:|
| 10³ | 0,70 | 2,52; 0,79; 0,58; 0,49; 0,55 | 2,2 | 0,70 | 188 |
| 10⁴ | 0,68 | 1,07; 0,69; 0,56; 0,49; 0,52 | 2,0 | 0,71 | 189 |
| 10⁶ | 0,65 | 0,76; 0,61; 0,53; 0,48; 0,50 | 1,8 | 0,74 | 190 |
| 10⁸ | 0,62 | 0,66; 0,57; 0,51; 0,47; 0,48 | 1,7 | 0,76 | 190 |
| 10¹⁰ | 0,59 | 0,61; 0,54; 0,49; 0,46; 0,47 | 1,6 | 0,78 | 189 |
| 10¹² | 0,57 | 0,57; 0,52; 0,48; 0,45; 0,45 | 1,5 | 0,79 | 189 |

Con tan β = 1 hace falta 0,73 a 10¹² GeV, y no hay solución perturbativa por debajo de 10⁶.

**Con los pares extra de A6 a masas que unen las tres fuerzas** (una masa libre por tipo, dos repartos extremos): 1/α va de 5 a 26 y g de 1,59 a 0,70. El y_t necesario con tan β ≥ 3 es de 0,3 a 0,6. Con r = 1,
m_t sería de 193 a 214 GeV con sin β = 1, y tan β tiene que estar entre 1,0 y 1,9. En parte de los casos con supercompañeras de 10⁸ GeV o más ni tan β = 1 basta y hace falta r < 1.

El y_t necesario de S5c, 0,4 a 0,6, se confirma. **Con tan β ≥ 3, A6 lo supera en todos los casos calculados.** La corrección de Kähler de los vevs no cambia esa conclusión: Σα′|v|² es al menos 0,10, un efecto de orden 10 %.

**Bottom y tau.** Con tan β = 10 necesitan entre 0,02 g y 0,10 g (bottom) y entre 0,04 g y 0,16 g (tau). El H_d ligero debe tener solo unas centésimas del doblete que se acopla a orden cúbico, o tomar esas masas de órdenes mayores.
La otra salida, los tres iguales a g con tan β ≈ 50, no encaja a un lazo: da m_t = 178 a 210 GeV y un bottom de 3,0 a 4,6 GeV a 173 GeV, contra 2,76. Es el caso clásico en que el lazo de gluinos cambia m_b, así que no lo excluyo.

**Masa del Higgs.** Con r = 1, tan β queda fijado y la relación supersimétrica da m_h. A un lazo y con contenido mínimo: 90, 106, 116, 121, 128, 131 y 133 GeV para 10³, 10⁴, 10⁵, 10⁶, 10⁸, 10¹⁰ y 10¹² GeV. **Los 125 GeV caerían hacia 10⁷ GeV.** *Heuristic*:
el segundo lazo y la mezcla de stops mueven esa escala varios órdenes de magnitud.

## 5. Protón y pares fraccionarios

* **Protón.** Con los dos acoplos iguales a g, un squark intercambiado da una vida del orden de m⁴/(g⁴ m_p⁵). Los 1,6·10³⁴ años exigidos piden m ≳ 2·10¹⁶ GeV. Con supercompañeras a 1 TeV el producto udd × QLd
  tendría que ser menor que 10⁻²⁷. *Heuristic, dimensional; la cota experimental es de memoria.* Una simetría aproximada no sirve si las supercompañeras son ligeras.
* **Masas.** Un par con acoplo cúbico pesa g_st |φ| C. El término de Fayet–Iliopoulos fija la escala: α′|φ|² = n/48π², y la suma de n es al menos 48 en (0, 0) y 54 en (1, 2). La solución mínima de (0, 0) usa cuatro campos con n = 12.
  Con n = 12, √α′|φ| = 0,16 y **la masa es 1,4·10¹⁷ GeV × g_st²** (1,9 con C = 1): cerca de M_s, y casi igual para todos.
* **Tensión con las fuerzas.** Los ajustes que unen las fuerzas usan pares fraccionarios muy por debajo, por ejemplo hacia 10¹³ GeV. Los que ganan masa a orden cúbico no pueden ser esos. Tienen que ser los que esperan a cuatro vevs (R6503): 2 de los 7 tripletes, por ejemplo.

## 6. Lo que no está mostrado

* **Qué campos son ligeros.** Ningún vacío está resuelto aquí. r, c₁, c₂ y la mezcla de H_d salen de él.
* Umbrales de cuerda, dos lazos, métrica de Kähler en el vacío, órdenes superiores. El valor y = g es en el punto sin vevs.
* La prueba de que solo hay E0, E1 y T usa que hay un punto fijo y que o² vale 0 o 1: comprobado en las nueve variantes de A6, no en B fila 10 ni en A fila 35.
* El programa lineal de los vevs cuenta las cargas del Cartan, no F = 0.
* No he usado bibliografía nueva. La fórmula del campo de giro está deducida y comprobada, no citada.

## 7. Criterio

| punto | resultado |
|---|---|
| 1. todo monomio cúbico aparece en un invariante | cumplido, nueve variantes |
| 2a, 2b, 2c. nivel, simetría, factorización | cumplidos |
| 3. módulos | cero: números puros |
| 4. top | compatible |
| 5. tamaños | hecho |

No choca con ningún R-ID que conozca. Precisa R6504 y R6503: a orden cúbico, permitido sí quiere decir distinto de cero.

## 8. Títulos propuestos

* R6560 (symbolic, checked numerically): *A row 6 of Z3 x Z6 and its nine torsion/lift variants: every cubic coupling allowed by the selection rules is non-zero and equals g_st or g_st/sqrt(2); those among three fields charged under the
  level-2 colour or weak groups equal g_st/sqrt(2) = g_2 = g_3, so y_t(M_s) = g at tree level.*
* R6561 (numerical): *A row 6, all nine variants: no neutral chiral field in the 18 sectors, hence no torus modulus; the cubic couplings are pure numbers times g_st.*
* R6562 (numerical): *A row 6, variants (0,0) and (1,2): 470 and 464 cubic monomials (204 and 205 multiplet couplings), with two Q u H_u, six Q d L, five L L e and one u d d, all of size g.*
* R6563 (numerical, one loop): *With y_t(M_s) = g the measured top needs tan beta between 1.0 and 2.2 or a light-Higgs mixing factor below 1, for superpartners between 1e3 and 1e12 GeV; for tan beta >= 3 the tree value is never too small.*
* R6564 (heuristic): *A row 6: pairs with a cubic mass term weigh about 1.4e17 GeV g_st^2 at the Fayet-Iliopoulos scale, so the intermediate masses needed for one-loop unification must come from higher orders; u d d and Q L d of size g need an exact parity.*

## 9. Siguiente paso

En los vacíos de `z3xz6-yukawas`: calcular el vector del H_u ligero y su componente en H68 y H164. Da r y m_t sin más cuentas de cuerda, y c₂/c₁ dice si el charm es posible. Exigir a la vez una paridad exacta que prohíba udd o los términos con L.

## Reproducir

    export PYTHONPATH=src:agents/opus-5.5-high/scripts
    python agents/opus-5.5-high/scripts/z3xz6_couplings.py controls      # también: table 0 0 | table 1 2 | vevs | all, con --save
    python agents/opus-5.5-high/scripts/z3xz6_top_mass.py --save         # 1 minuto

Datos: [`z3xz6_couplings.json`](../data/z3xz6_couplings.json), [`z3xz6_top_mass.json`](../data/z3xz6_top_mass.json). Ninguna parte pasa de un minuto. No he ejecutado la suite de pytest.

---

# Criterio de aceptación, escrito antes de calcular

**Orden.** Variante (torsión, elevación) = (0, 0) primero, luego (1, 2), con las etiquetas de `z3xz6_check_spectrum.py`. Las otras siete solo si salen gratis.

1. **Lista.** Todos los monomios cúbicos de componentes que pasan las reglas G, S, R, P, N, por tipo de sector y por contenido del Modelo Estándar.
   *Pasa* si cada monomio aparece en un invariante de todo el grupo no abeliano, el oculto incluido. *Falla* si uno solo no aparece: entonces falta una regla.
2. **Coeficiente.** y = g_st · C, con C el coeficiente de tres puntos con campos de norma 1. Fórmula propuesta antes de calcular:
   sin campos torcidos por ν, C cuenta las imágenes P y νP con normas 1/√2; con dos torcidos por ν, además un factor 2^(−p²), con p la parte impar del momento.
   *Pasa* si cumple las tres:
   a. **Control de nivel.** La misma fórmula, aplicada a vector–campo–campo conjugado, da el elemento de matriz de SU(3) y SU(2) dividido por √k, en todas las raíces y todos los campos. Es el sitio donde aparecería un factor 2 mal puesto.
   b. **Simetría.** Dentro de cada invariante, los módulos de las componentes están en la proporción que fija el grupo (Clebsch–Gordan), calculada aparte con los operadores de subida.
   c. **Factorización.** El factor del campo de giro sale de una función de cuatro puntos cuyo otro límite es la identidad con coeficiente 1.
   Si falla una, no hay y_t.
   Un coeficiente cero con todas las reglas cumplidas cuenta como resultado negativo y se busca su causa.
3. **Módulos.** Contar los campos quirales neutros en los 18 sectores. Si son cero, los acoplos son números puros.
4. **Top.** y_t(M_s) necesario para 172,6 GeV de masa de polo, a un lazo, supercompañeras entre 10³ y 10¹² GeV, tan β de 1 a 50, un Higgs ligero. *Compatible* si para algún tan β y alguna escala el valor calculado, o una mezcla de Higgs con coseno ≤ 1, lo da. *Excluido* si el valor calculado, sin mezcla, queda siempre por debajo.
   Las fuerzas no se unen con el contenido mínimo, así que se dan dos casos: contenido mínimo, y pares extra elegidos para que se unan. El segundo tiene parámetros libres y se dice.
5. **Tamaños** de udd, QLd, LLe y de las masas cúbicas de los pares fraccionarios, en unidades del top.

Un acoplo entre campos no es una masa: qué campos quedan ligeros depende del vacío, que no calculo.

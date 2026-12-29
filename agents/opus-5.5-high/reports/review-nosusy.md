# REVIEW-NOSUSY: las pendientes a un lazo son correctas; dos vacíos se habían dado por rotos sin estarlo; la paridad de las mitades no es exacta más allá de perturbaciones

> **Nota (integración 48, 29 de diciembre de 2026).** Registrado como R9880 a R9886. Recontados sobre los datos guardados el reparto (109, 73, 2, 7, 2), los tamaños y las 17 290 masas: coinciden. Los programas no se han vuelto a ejecutar. «Segundo código» quiere decir otro programa de la misma línea y del mismo modelo, no una revisión externa.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs reservados R9880 a R9889. Revisión con derivación y código propios, escritos y subidos antes de abrir los guiones revisados (commits de la rama, en ese orden). De los guiones antiguos solo usé definiciones: los retículos, el vector de cada cuerda y la lista de hipercargas. El retículo, los factores de grupo y los signos los vuelvo a construir.

**Resultado.** El signo y el valor de las masas a un lazo se confirman en las 193 cuerdas llamadas estables, entre ellas M22, M23 y C, y en dos que caen: 17 290 masas, diferencia máxima 0,00008, ningún signo distinto. El vacío de C se confirma: rompe el color, y ahora eso es seguro y no una búsqueda. Cambian cinco veredictos de los 193. Dos importan: en (13,23,130,9,10) y (46,124,126,5,25) el vacío **puede** conservar color y electromagnetismo con la fuerza débil rota. La frase «en ninguna queda color más electromagnetismo» (R9587) es falsa. Ninguna de las dos pasa a ser nuestro universo: ambas dejan quarks sin masa. Aparte, la paridad que separa los fermiones en dos mitades no la respetan siempre los instantones.

**Alcance.** El dueño recortó la tarea el 28 de diciembre a las 23:31 UTC. La parte D (teorema |G| ≤ 8/(D − 2)) queda **sin comprobar** a efectos de registro. En C me quedo en el hueco concreto.

## Afirmación, veredicto y prueba

| Afirmación | Veredicto | Prueba |
|---|---|---|
| Convenio de signo y normalización de las masas a un lazo | **Confirmado con segundo código** | Caso conocido: los elementos supersimétricos dan el término de Fayet-Iliopoulos, m² = a·Σp, con error 4·10⁻¹² (sección 1) |
| M22: masas² 16,683 y 28,074; pendiente 20,480 por clase, 16,683 con las cuatro | **Confirmado con segundo código** | Integral directa, sin ajuste de coeficientes |
| M23: 14,785 y 31,870; 20,480 y 14,785 | **Confirmado con segundo código** | Ídem |
| C: pendiente mínima +10,206 | **Confirmado con segundo código** | Ídem |
| (0,17,47,9,20) cae | **Confirmado con segundo código** | Las 110 masas negativas; pendiente −53,26 en una clase y −86,65 con las cuatro |
| (13,24,137,0,23) cae solo con cuatro clases, −0,244 | **Confirmado con segundo código** | −0,2445 |
| Las 193 no tienen pendiente negativa (parte de R9486 y R9587) | **Confirmado con segundo código** | Programa lineal sobre las masas nuevas, 193 de 193 |
| Factor √2 en los tamaños (R9793) | **Confirmado con segundo código** | Otra deducción, desde la masa del bosón de gauge |
| C con la energía completa: mayor campo 0,62 M_s; con solo cargas, 1,5 | **Confirmado con segundo código** | 0,6177 y 1,506; energía −6772,93 frente a −6772,82 |
| C rompe color y electromagnetismo (R9827) | **Confirmado, y reforzado** | Con el color intacto la energía no puede bajar de un valor mayor que el alcanzado. Quedan 23 generadores: SU(4) × SU(2)² × U(1)² |
| El mínimo de C es el más bajo | **Muy probable, no demostrado** | 300 arranques: cuatro mínimos, el más bajo en 243 |
| Los nueve vacíos con el Modelo Estándar son mínimos globales (R9780) | **Confirmado con segundo código** | Los siete con algo encendido alcanzan la cota; M22 y M23 no encienden nada |
| Reparto 110, 74, 7, 2 y «en ninguna queda color más electromagnetismo» (R9587) | **Mal** | Es 109, 73, 7, 2 **y 2 con color y electromagnetismo posibles** (sección 3) |
| «Los instantones y la gravedad respetan la paridad de las mitades» (supuesto de R9820) | **Mal en general** | 1800 de 5509 cuerdas, con los datos ya guardados; bien en C, M22 y M23 (sección 4) |
| La misma paridad, en teoría de perturbaciones (R9820, R9206) | **Confirmado solo por argumento** | Leída la prueba: sin hueco a ese nivel |
| Teorema \|G\| ≤ 8/(D − 2) y lista de cuatro grupos (R9660, R9661) | **No comprobado** | Retirado del encargo |

## Impuesto, deducido y contraejemplo

| Qué | Impuesto o deducido | Contraejemplo que lo tumbaría | ¿Buscado? |
|---|---|---|---|
| D = 4, giro derecho (⅓, ⅓, ⅓), h de orden 2 con signo de los fermiones, punto E₆, retículo N(E₆⁴) − A₂ | Impuesto | — | — |
| Tres familias, k_Y ≤ 17/3 y la lista de hipercargas | Impuesto, viene de la lista de partida | — | — |
| Signo y valor de las masas a un lazo | Deducido, numérico | Una masa que no coincida entre los dos códigos | Sí: 17 290, ninguna |
| C rompe el color | Deducido, numérico | Un punto con color intacto y energía menor | Sí, y la cota convexa lo excluye |
| Dos cuerdas pueden conservar color y electromagnetismo | Deducido, a este orden | Un término de orden seis o de dos lazos que elija otro punto del mismo valle | **No** |
| La paridad de las mitades aguanta los instantones | **Falso** en general | Número impar de modos cero en una mitad | Encontrado |

## 1. Las pendientes, por otro camino

**La idea.** Tres escalares de cargas a₁ + a₂ + a₃ = 0 y el mismo tamaño equivalen, tras una rotación de gauge, a inclinar el retículo de momentos: un plano izquierdo se mezcla con uno derecho. La pendiente es la segunda derivada de la energía del vacío en esa inclinación.

**Qué elementos cuentan.** Los que llevan el giro derecho no tienen momento en ese plano y no notan la inclinación. El par (1, 1) es supersimétrico y da cero. Quedan (1, h), (h, 1) y (h, h), con el factor 1/6 del grupo.

**La fórmula.** Con l² = (p·a)² y r² = p_R²/3,

    m² = −(3/2π²) · (1/6) ∫ d²τ/τ₂³ Σ (±) [2π²τ₂² l² r² − πτ₂ (l² + r²)] q^h q̄^h̄

en unidades de g²M_s²/(96π²), con M_s² = 1/α′. Los bosones sin masa que se acoplan al escalar suben la masa y los fermiones la bajan.

**La masa de un escalar suelto** lleva además una parte lineal en su carga, T·a. Sale de los elementos con giro: allí la integral es una derivada total y solo cuenta un residuo. El resultado es proporcional a p·a, así que se anula en toda terna que suma cero.

**Control con respuesta conocida.** Tomando solo los elementos supersimétricos, T tiene que ser el término de Fayet-Iliopoulos de Dine, Seiberg y Witten y de Atick, Dixon y Sen: g²·Tr Q/(192π²) en unidades de Planck. En las unidades de aquí es m² = a·Σp, sumando sobre los fermiones quirales sin masa. *El valor lo cito de memoria; no he abierto los artículos.* El código da ese número con error de 4·10⁻¹² en seis cuerdas: en tres T vale cero y en las otras tres llega a 48, 64 y 108. Esto fija a la vez el signo y la escala. Otros controles: las funciones se transforman bien bajo τ → −1/τ, y con la mitad de nodos las masas cambian menos de 3·10⁻¹¹.

**Una precisión.** El vector T no es el mismo para las cuatro clases de escalares. En M22 no hay U(1) anómalo y aun así T no es cero: da −3,797 y +7,594 sobre 20,480. El código antiguo lo mete en otra parte de su fórmula, así que sus masas son correctas. No hay que leer R9081 como «lo único lineal en la carga es el U(1) anómalo».

*Numérico; la fórmula y la linealidad, simbólicas.*

## 2. La energía completa

En las unidades del campo encendido (|φ|² = 2|χ|²M_s²/96π²), la energía hasta cuarto orden es

    V = Σ m²|χ|² + ½ |Σ w|χ_w|²|² + Σ_(raíces α>0) |Σ χ*_(w+α) χ_w|² + 2 Σ_(i<j) |[Φ_i, Φ_j]|²

La lista de R9588 usa solo los dos primeros términos. **Faltan el freno de las raíces y el de los conmutadores.** En C, en el mínimo, las cargas aportan 3262, las raíces 3511 y los conmutadores 0.

Los términos que mezclan clases a este orden son solo los de gauge. El primer superpotencial que las mezcla tiene cuatro campos y entra a orden seis: no está incluido.

**Tamaños rehechos en las 191 cuerdas con algo encendido:**

| | solo cargas | energía completa |
|---|---:|---:|
| mayor campo, de la cuerda más pequeña a la más grande | 0,042 a 3,11 M_s | 0,046 a 2,31 M_s |
| cuerdas con un campo mayor que 0,3 M_s | 101 | 103 |
| mayor que 0,62 M_s | 29 | 20 |
| mayor que 1 M_s | 11 | 4 |

En 134 de las 191 la energía completa alcanza la de las cargas, y ese punto es el mínimo global. En las otras 57 sube. El término de raíces importa en los casos extremos, no en la mayoría. El tamaño de un peso concreto depende de cómo se gire el vacío; por eso el fichero da también el tamaño total.

**¿Cerca como para fiarse?** El tamaño del campo no depende de g. Los términos siguientes de árbol van como g²|φ|²/M_s². En C, con g² = 0,5, eso es 0,19 para el mayor campo y 1,5 para la suma de todos. C queda **fuera de control** aunque su mayor campo sea 0,62. En las siete con el Modelo Estándar la suma da entre 0,02 y 0,20: ahí el cálculo es razonable. *Estimación, no un cálculo del orden siguiente.*

## 3. Qué se rompe

**Una prueba que no depende de elegir base.** El color y el electromagnetismo sobreviven si, y solo si, la menor energía entre campos neutros bajo ambos iguala a la menor de todas.

| | antes | ahora |
|---|---:|---:|
| color roto | 110 | 109 (102 seguras, 7 por búsqueda) |
| electromagnetismo roto, color posible | 74 | 73 (71 seguras, 2 por búsqueda) |
| **color y electromagnetismo posibles, fuerza débil rota** | 0 | **2** |
| Modelo Estándar intacto, algo encendido | 7 | 7 |
| nada encendido | 2 | 2 |

«Segura» quiere decir que una cota convexa deja todo punto simétrico por encima de una energía ya alcanzada. «Por búsqueda», que falta esa cota y el veredicto depende de 8 arranques o más.

**Por qué fallaba.** El mínimo de la parte de cargas no siempre es único. En los dos casos, las dos componentes de un mismo doblete dan la misma energía. El guion antiguo tomaba una mezcla cualquiera, con las dos encendidas, y leía «electromagnetismo roto».

| Cuerda | Cambio | Qué se enciende | ¿Nuestro universo? |
|---|---|---|---|
| (13,23,130,9,10) | roto → **puede quedar** | dos dobletes de Higgs con m² +19,1 en el origen, arrastrados por seis campos neutros; mayor campo 0,12 M_s | No: tres quarks 2/3 sin pareja en cada mitad |
| (46,124,126,5,25) | roto → **puede quedar** | solo dobletes de Higgs, m² −4,38; mayor campo unos 0,06 M_s, total 0,118 | No: 6 y 6, o 9 y 3, quarks sin pareja en cada mitad, según la hipercarga |
| (9,20,126,3,3) | color roto → color posible, electromagnetismo roto | | No |
| (13,124,124,8,11) | color roto → color posible, electromagnetismo roto | | No |
| (24,123,126,1,20) | electromagnetismo roto → color roto (por búsqueda) | | No |

En las dos primeras el vacío es un valle: a este orden, unos puntos conservan el electromagnetismo y otros lo rompen con la misma energía. **Qué punto se elige está sin calcular.** Son las primeras cuerdas de la lista donde los Higgs se encienden y pueden dejar solo color y electromagnetismo. La escala es décimas o centésimas de M_s, no la débil, y no hay nada que la baje.

**Lo que esto no mira.** Electromagnetismo quiere decir una de las hipercargas de la lista de partida. En muchas de las 73 queda un SU(3) × SU(2) con tres Q netas para otra elección de factores. No busqué hipercargas con k_Y > 17/3 ni mezcladas con generadores no abelianos.

**C otra vez.** Tres de los cuatro mínimos que encontré están por encima. El color se rompe con cualquier otro mínimo que pudiera haber, porque la cota con color intacto queda por encima de −6772,9. No quedan un SU(3) mezclado ni ningún otro resto del color. C sigue descartada.

## 4. El hueco en la paridad de las mitades

Leí la prueba de R9820. En teoría de perturbaciones está bien: la paridad es e(p·3ξ), los puntos fijos no intervienen porque solo depende de la carga, los escalares girados sin masa son pares, y los operadores de dimensión cinco o más están sujetos a ella.

**El hueco.** De «es una rotación de gauge» se deduce ahí que los instantones la respetan. No basta. Si la cuerda tiene un U(1) anómalo, esa rotación mueve también el axión de la cuerda, y el axión tiene un valor en el vacío. Un instantón de cualquier fuerza lleva e^(−S + i·axión). La paridad aguanta solo si ese factor no cambia de signo, es decir, si el número de modos cero en una mitad es **par**.

**No siempre lo es.** Los datos ya guardados en `nosusy_class_anomaly.json` lo dicen: valor 1 en 1800 de 5509 cuerdas. El informe leyó «la anomalía es la misma para todas las fuerzas» y no miró que a veces no es cero. Con mi propio espectro, en las cuerdas de esta revisión:

- **par:** C, M22, M23, (13,24,137,0,23), (21,23,130,9,20), (21,23,135,9,14) y (21,123,126,4,20).
- **impar:** (10,23,23,8,11), (10,124,135,10,9), (17,23,125,2,19) y (23,23,136,8,15). Por cargas, en las tres últimas un instantón permite emparejar todos los quarks que las mitades dejaban sueltos, al menos con una hipercarga de la lista.

**¿Cambia alguna decisión? No.** El efecto lleva e^(−2π/α), del orden de 10⁻⁶⁸ con α = 1/25. No da masas útiles a los quarks. Si la fuerza es oculta y fuerte, el tamaño lo fija su escala, y eso no está calculado. Cambia el enunciado: el conteo por mitades es exacto en teoría de perturbaciones, y más allá solo con número par. R9784 ya lo decía así.

*Regla de cargas simbólica; paridades numéricas; el tamaño, heurístico.*

## 5. Correcciones propuestas y dependientes

Ningún estado sube.

| Registro | Cambio propuesto | Dependientes que hay que mirar |
|---|---|---|
| R9587 | Título: 109, 73, 2 con color y electromagnetismo posibles, 7 y 2. Quitar «in none is colour plus electromagnetism left» | R9588, R9785, R9793. R9785 no cambia: sus cuatro cuerdas siguen rompiendo color o electromagnetismo |
| R9488 | Quitar del supuesto «the other 184 break colour (110) or electromagnetism (74)» | Los de los nueve no cambian |
| R9588 | Anotar los tamaños con la energía completa: el mayor por cuerda, de 0,046 a 2,31 M_s. El título se mantiene | R9793, que se mantiene |
| R9820 | Título: añadir «to all orders of perturbation theory». Supuesto: «instantons respect it only if the number of zero modes in one half is even; odd in 1800 of 5509» | R9821 a R9829: ninguno cambia. En C el número es par |
| R9206 | Misma precisión en el supuesto | 56 dependientes: usan el conteo en perturbaciones, no cambian de veredicto |
| R9822 | Añadir: «the common value is odd in 1800 of 5509 strings, always with an anomalous U(1)» | Ninguno |
| R9081 | Anotar que puede haber parte lineal en la carga sin U(1) anómalo | Ninguno |

## 6. Títulos propuestos (inglés)

| ID | Estado | Título |
|---|---|---|
| R9880 | numerical | Second derivation and code for the one-loop scalar masses of the order-3 class: 17290 masses in 195 strings agree within 8e-5, no sign differs, and the supersymmetric elements reproduce the known Fayet-Iliopoulos value |
| R9881 | symbolic | For a scalar of charge a the elements with the right turn contribute T.a to the one-loop mass, with one vector T for each of the four classes; T can be non-zero without an anomalous U(1) |
| R9882 | numerical | Complete quartic potential in the 193 stable strings: the largest field per string goes from 0.046 to 2.31 M_s and the charge part alone is exact in 134 of 191 |
| R9883 | numerical | Correction of R9587: colour broken in 109, electromagnetism in 73, both can survive with the weak force broken in 2, Standard Model intact in 7, nothing on in 2 |
| R9884 | numerical | In (13,23,130,9,10) and (46,124,126,5,25) the one-loop vacuum is degenerate at fourth order and contains points that keep colour and electromagnetism; quarks stay massless by halves in both |
| R9885 | numerical | The vacuum of (9,13,105,1,22) breaks colour whatever other minimum exists: a convex bound for colour-neutral fields lies above the energy reached |
| R9886 | symbolic | The parity of the halves survives instantons only if the number of zero modes in one half is even; it is odd in 1800 of 5509 strings, all with an anomalous U(1) |

En R9886, «all with an anomalous U(1)» es simbólico: sin él la suma se anula. Lo comprobé en 195 cuerdas, no en las 5509. R9887 a R9889 quedan libres.

## 7. Límites

- Un lazo, orden cuatro, dilatón y energía del vacío sueltos. Un punto del toro y un retículo izquierdo.
- La lista de 193 cuerdas y sus hipercargas vienen del código antiguo. No rehíce el filtro que las eligió: una estable que falte en la lista no la vería. En las 195 miradas no aparece ninguna caída nueva.
- Nueve veredictos de rotura son por búsqueda. El más justo es (38,124,125,8,8): el color cuesta solo 0,08 unidades sobre 945. Repetido con 60 arranques, igual; también (23,38,126,10,19).
- No comprobados: las masas de fermiones de C (168 de 528), las listas 495, 24, 10, 2 y 1, y la parte D.

## 8. Para el mapa

- M22: *en reserva*, masas y estabilidad confirmadas con segundo código.
- M23: *en reserva*, lo mismo.
- C = (9,13,105,1,22): *descartado*, el color se rompe con certeza a este orden.
- (0,17,47,9,20): *descartado*, cae; confirmado.
- (13,23,130,9,10) y (46,124,126,5,25): *apartado*, pueden conservar color y electromagnetismo, pero dejan quarks sin masa y rompen la fuerza débil a centésimas o décimas de M_s.

## 9. Archivos y siguiente paso

En `scripts/`: `review_nosusy_slope.py` (pendientes), `_linear.py` (parte lineal y control), `_batch.py`, `_compare.py`, `_vacuum.py` (energía completa), `_break.py`, `_verdict.py`, `_rigor.py`, `_two.py`, `_parity.py`, `_instanton.py`, `_input.py`. En `data/`: `review_nosusy_slopes.json` y `review_nosusy_verdict.json`.

**Siguiente paso exacto.** Integrar las correcciones de la sección 5. No propongo calcular el orden seis de las dos cuerdas del valle: aunque el electromagnetismo quede, los quarks sin masa las descartan. Lo único que cambiaría una decisión en esta clase es una cuerda con conteo cero de quarks, estable y sin color roto, y en esta lista no hay ninguna.

— opus-5.5-high (Opus 5.6)

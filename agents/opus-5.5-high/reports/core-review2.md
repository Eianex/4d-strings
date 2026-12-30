**Decisión en 4D que cambia: la frase de la ley puede llamarse «deducida bajo estas hipótesis». Aguanta tal como está; no propongo cambiar ninguna palabra. Lo que falta es decir al lado qué hipótesis esconden sus palabras.**

# core-review2: revisión hostil de la frase de la ley

> **Nota del 30 de diciembre de 2026, integración 81.** **PRECISIÓN a la sección 5** (`core-weakall`, R13241): el término de curvatura no sobra. Si el campo que paga no siente el color, es la curvatura la que cierra D = 8.

> **Nota del 30 de diciembre de 2026, integración 80.** **CORRECCIÓN a la lista de hipótesis** (R13140, `core-hyp`): de H1 a H4 solo quedan puestas a mano dos palabras, «cerrada» y «poco», que ya están en la frase. Las demás piezas se observan o se deducen. Faltaba una, que nuestro espacio no se mezcle con el interior (R13149). H5 a H8 y la frase no cambian.

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R13080 a R13086. Repetido al integrar, con la misma salida. La frase queda «deducida con estas hipótesis» y no se toca más, salvo que aparezca un contraejemplo.

## Una página para el propietario

**La frase revisada.**

> Hay una cuerda cerrada que interactúa poco. En su mundo el color está equilibrado y, con mano, solo lo llevan quarks y antiquarks. Si allí los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene 4 dimensiones.

**Veredicto: AGUANTA, con hipótesis que hay que tener escritas.** La he deducido de nuevo antes de leer los informes, y después he intentado romperla en cada dimensión. No he encontrado contraejemplo.

**Por pasos.** La cuerda con materia no pasa de 10. Bajamos desde ahí:

1. **Dimensiones impares.** No hay mano. Fuera.
2. **10, 6 y 2.** La antipartícula tiene la misma mano. Un quark zurdo que siente la débil trae un antiquark zurdo que también la siente. Fuera, *sin usar la cuerda*: basta la definición de antipartícula.
3. **8.** La antipartícula cambia de mano, así que podría caber. Lo impide la cuerda: el campo que pagaría la suma «color³ × débil²» tendría que pagar también «color³ × color²», y esa ya vale cero.
4. **4.** Solo entran tres fuerzas en la suma: 2 − 1 − 1 = 0. Cabe.

**La cuerda trabaja en dos sitios:** pone el tope 10 y quita el 8. El resto es física de partículas conocida.

**Una sorpresa: el tope 10 es imprescindible.** Si alguien sigue la escalera hasta 12 esperando que la suma vuelva a fallar, se equivoca. En 12 la suma de una familia *sí* se puede pagar, justo con las fuerzas en su nivel más sencillo. El 12 cae solo porque la cuerda con materia no llega hasta allí.

**Qué esconden cuatro palabras.**

| Palabra | Lo que supone |
|---|---|
| cerrada | los quarks y las fuerzas *son* vibraciones de la cuerda cerrada; no hay cuerdas abiertas en ese mundo |
| interactúa poco | vale el primer orden, y la cuerda no pasa de 10 |
| su mundo | plano, uniforme, sin bordes; el interior tiene energías separadas |
| equilibrado | igual *número* de quarks y antiquarks zurdos, no solo «sus sumas se pueden pagar» |

**Lo que la frase no dice.** No explica por qué hay cuatro dimensiones, y no afirma que exista esa cuerda. Dice que lo que medimos y las cuatro dimensiones van juntos. Tampoco dice qué son 1/72 y 1/144.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13080 a R13086, solo propuestas. Rama `opus-5.5-high/core-review2`. *Es otro agente de la misma línea y del mismo modelo: no sustituye a una revisión de fuera.* Programa: [core_review2.py](../scripts/core_review2.py), un segundo, exacto, 17 comprobaciones; salida en [core_review2.txt](../data/core_review2.txt). Sin cuerdas nuevas ni barridos. No reclamo novedad.

Notación: u = tr C², v = tr C³ (color), w = tr W² (débil), p₁ la curvatura, k los niveles.

## 1. Por dimensión

| D | Qué pasa | Qué hace falta | Estado |
|---|---|---|---|
| 3, 5, 7, 9 | no hay mano | mundo sin bordes | simbólico, conocido |
| 2, 6, 10 | la condición se contradice por CPT | solo la definición de antiquark | simbólico, conocido |
| **4** | la suma de una familia es 0 | nada; el equilibrio de color sale solo | simbólico |
| 8 | queda v w ÷ 12 sin pagar | todas las hipótesis de la sección 2 | simbólico |
| 12 | v w (u + w − p₁) ÷ 288: **se paga** con k₃ = k₂ = 1 | cae solo por el tope 10 | simbólico |
| 16 | queda v w p₂ sin pagar | cae dos veces | simbólico |
| más de 10, en general | no hay cuerda crítica con fermiones, 3D/2 ≤ 15 | dilatón constante, un tiempo | literatura |

## 2. Hipótesis realmente necesarias

| | Hipótesis | ¿Para qué D? | ¿Está en los informes? |
|---|---|---|---|
| H1 | Mundo plano, uniforme, sin bordes; dilatón constante | impares y más de 10 | sí |
| H2 | Primer orden en el acoplo; un juego de compañeros de espín | más de 10, y 8 | sí |
| H3 | Quarks y fuerzas son estados de la cuerda cerrada | 8 | a medias: dicen «cerrada», no qué debe serlo |
| H4 | Interior unitario de energías separadas, un solo vacío | 8 | sí |
| H5 | «Equilibrado» = igual número | 8 | en su sección 7, no como definición |
| H6 | Con mano, solo 3 y 3̄ de color | 8 | sí |
| H7 | La débil es SU(2), no una carga suelta | 8 | sí |
| H8 | Se mira antes de encender el Higgs; «siente» = no es singlete; «con mano» = lo que queda tras quitar parejas espejo | todas | sí |

**No hacen falta:** supersimetría en el espacio, ausencia de taquiones, valores de los niveles (basta que sean positivos), número de familias, hipercarga, materia neutra u oculta.

**Impuestas:** H1 a H4. **Observadas en 4D:** H5 a H7 y la premisa sobre la débil. H8 es lectura de las palabras.

## 3. Intentos de romperla

| D | Intento | Resultado |
|---|---|---|
| 6 | Medio hipermultiplete, por ser el doblete seudorreal | no: lo mínimo que contiene (3,2) es (3,2) + (3̄,2), y ya trae el antiquark zurdo que siente la débil |
| 2, 6, 10 | Llamar «antiquark» a otra cosa | no: por color, por carga o por CPT es el mismo (3̄,2) |
| 8 | k₃ y k₂ cualesquiera | no: el mismo coeficiente multiplica k₂ y k₃, y ha de ser 0 |
| 8 | Materia neutra, oculta, gravitinos, formas autoduales | no: dan términos con p₁ y p₂, ninguno lleva v |
| 8 | Más pagadores | no en cuerda cerrada: ver sección 4 |
| 8 | Color «sin suma sin pagar» en vez de igual número | **sí**, SO(32) con flujo: v (u + w − p₁) ÷ 6. Por eso H5. Ya estaba en R13007 |
| 8 | Sextetes | **sí**. Por eso H6. Rehago R13003: suma 0 en D = 8 y en D = 4 |
| 8 | Hojas (cuerdas abiertas) | **sí en las sumas**. Por eso H3; ejemplo abajo |
| 9, 5 | Mano en un borde de D − 1 dimensiones | no construido. Con un borde de 9 dimensiones el resto del espacio puede pagar, y el argumento del 8 no se aplica. Lo excluye H1 |
| 8 | Quarks pegados a un punto de un interior infinito | igual: H1 y H4 lo excluyen, no la suma |

**El ejemplo más corto con hojas (D = 8, toro liso).** Tres pilas: 3 hojas en la dirección (1,0), 2 en (0,1), 1 en (−3,−2). Carga total: 3 (1,0) + 2 (0,1) + (−3,−2) = (0,0). Los cortes dan, todo zurdo, un (3,2), dos (3̄,1) y tres dobletes sin color. Cumple todo lo que la frase pide a la materia. La suma v w ÷ 12 la pagan *dos* campos. Tiene taquiones en los cruces, así que no es un mundo que dure; `core-branes` llega a lo mismo con otros ejemplos.

**¿Rompe la frase?** No, si «cerrada» se lee como H3. Una teoría con hojas también contiene cuerdas cerradas, así que esa lectura hay que escribirla una vez en el texto técnico. No veo motivo para tocar la frase corta.

**¿Es la frase una definición vacía?** En 2, 6 y 10, sí: ahí la condición no puede cumplirse nunca. Los informes lo dicen («por definición»). En 8 no: la condición es posible para la materia y la quita la cuerda.

## 4. El pagador único y R8340

**R8340 cubre las cuerdas sin supersimetría.** He leído su derivación en `origin-3` y la he rehecho en tres pasos. *Simbólico.*

1. *Solo cuentan los estados sin energía en el lado del espín.* Los demás van por parejas de signo contrario. Los empareja la supersimetría de la *superficie*, que toda cuerda con fermiones tiene. No se usa la del espacio. Los taquiones son bosones y no entran.
2. *La suma de anomalías tiene peso 2 en toda D:* −(D/2 − 1) + (D/2 + 1) = 2. Una función de peso 2 con un polo no tiene término constante. Ejemplo: E₄²E₆ ÷ Δ da −24 + 24 = 0.
3. *Solo sobrevive lo que lleva E₂,* y cada E₂ viene con un factor k₃ u + k₂ w + … − p₁. Ejemplo: E₂E₄³ ÷ Δ da 720. Luego la suma entera es ese factor por algo.

Importa porque en D = 8 *toda* cuerda con quarks de una mano carece de supersimetría (R12780 y su literatura). Un argumento que la usara no serviría.

**Un solo campo de dos índices.** Cada índice de espacio sin masa sale de una vibración por lado. El lado de las cargas da uno, el del espín otro, y al interior le queda su vacío, que es único. Tampoco usa supersimetría.

**Lo que R8340 no cubre:** interiores de energías continuas, fuerzas del lado del espín y cuerdas abiertas. Las primeras son H4, las segundas las quita R12521 y las terceras H3.

## 5. Comparación con los tres informes

- **`core-sentence`:** de acuerdo. Rehechos con código propio el sextete, el flujo en el color y la carga suelta.
- **`core-d8check`:** de acuerdo en v w ÷ 12 y en α = 0.
- **`core-weak`:** de acuerdo en que hay que nombrar la fuerza que distingue. No he rehecho las 24 piezas.
- **Sobra** la gravedad en el punto 4 de `core-sentence`: k₃ > 0 basta para α = 0, como dice `core-d8check`.
- **Falta** decir que en 12 la suma sí se paga. «Sigue tú: en 12 serían 7…» es correcto, pero invita a creer lo contrario.

**Correcciones propuestas (ninguna a la frase):**

1. Tras «Sigue tú: en 12…», añadir: *«ahí la suma sí se podría pagar; lo que quita el 12 es el tope 10»*.
2. En el texto técnico, una vez: *«cerrada» quiere decir que los quarks y las fuerzas son estados de la cuerda cerrada; «equilibrado», igual número de quarks y antiquarks zurdos*.

**Lo primero que falla:** si quarks o fuerzas pueden ser cuerdas abiertas, el 8 ya no cae por la suma. Después, la existencia: no hay ninguna cuerda con un mundo que dure demostrada a todos los órdenes, tampoco en D = 4.

## 6. Límites

- Mismo modelo y misma línea que los informes revisados.
- El tope 10 y el papel de las formas de peso 2 son literatura; no he abierto los originales de 1986 a 1988, solo la derivación del repositorio.
- D = 12 y 16 son cuentas de sumas. No digo que exista nada allí. No he mirado anomalías globales.
- No he construido el ejemplo del borde de 9 dimensiones.
- El orden de trabajo se cumplió: el anexo A está en el commit 78471577, anterior a la lectura. El encargo ya adelantaba algunas ideas de ataque.
- **Ejecutado:** `core_review2.py` entero (17 de 17) y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13080 | Review verdict: the short sentence of the third step (R13000) holds as worded, given eight listed hypotheses; no counterexample found | verdict; same line and model, not an outside review; uses R8340, R12521, R13000 |
| R13081 | The string is used in two places only, the bound D <= 10 and the exclusion of D = 8; D = 2, 6 and 10 fall by CPT, for pseudo-real weak doublets too | symbolic, known physics |
| R13082 | In D = 12 the sums do not exclude the observed quarks: one family gives tr C^3 tr W^2 (tr C^2 + tr W^2 - p1) / 288, paid by one two-form at levels 1 and 1, so the bound D <= 10 cannot be dropped | symbolic, sums only, no string |
| R13083 | In D = 16 one family leaves -tr C^3 tr W^2 p2 / 17280, which one two-form cannot pay with balanced colour | symbolic, sums only |
| R13084 | R8340 covers strings without spacetime supersymmetry: the anomaly has weight 2 in every D, its constant term vanishes without E2, and each E2 carries the single four-form; needs a discrete interior and forces on the charge side | symbolic, rederived by hand; examples checked |
| R13085 | Three brane stacks, 3 (1,0) + 2 (0,1) + (-3,-2), give in D = 8 one (3,2), two (3bar,1) and three weak doublets with zero total charge; two two-forms pay; tachyonic | symbolic for the count; tachyon from R12784 |
| R13086 | In D = 8 'closed' must mean that quarks and forces are closed-string states, and 'balanced' equal numbers; absence of an unpaid colour sum is not enough | reading of the hypotheses, uses R13007, R13085 |

R13087 a R13099 quedan libres.

**Mapa.** Ley, paso 3: *vivo*, frase revisada y sin cambios. Ninguna cuerda cambia de estado.

## 8. Siguiente paso

Registrar la frase como «deducida bajo H1 a H8» y pedir a Astra o a Dot que ataquen solo H3 y H4, que son las que un modelo distinto puede ver de otra manera. Aquí no hace falta más cálculo.

---

## Anexo A. Derivación propia, escrita ANTES de leer core-sentence, core-d8check y core-weak

Notación: D dimensiones planas; u = tr F3², v = tr F3³ (color, representación 3); w = tr F2² (fuerza débil,
doblete); p1 = primera clase de Pontryagin; k3, k2 = niveles de las corrientes. Quiral = sin masa y con mano.

1. **D impar.** El grupo SO(D−2) de una partícula sin masa tiene un solo espinor: no hay mano. La frase no se cumple.
2. **D = 2, 6, 10.** CPT manda una partícula zurda (3,2) a una antipartícula (3̄,2) también zurda. Como el 2 es
   igual a su conjugado, ese antiquark zurdo siente la fuerza débil. La condición es contradictoria, sin usar cuerdas.
   "Medio hipermultiplete": la representación pseudorreal mínima que contiene (3,2) es (3,2)+(3̄,2), y ya lleva el
   antiquark zurdo. No hay escapatoria, pero tampoco contenido dinámico.
3. **D = 4 y 8.** CPT cambia la mano: quark zurdo ↔ antiquark diestro. La condición es posible.
4. **D = 8.** El polinomio de anomalías tiene grado 5 en F. Sea S = Σ(índice débil de quarks zurdos) − Σ(ídem de
   antiquarks zurdos) > 0. Hay un término S·v·w. Con color equilibrado, el término v·u vale cero. Si el único pago
   es I = X4·X6 con X4 = p1 − k3 u − k2 w − …, entonces X6 contiene a·v y salen a·k2·v·w y a·k3·v·u con la MISMA a.
   v·u = 0 y k3 > 0 dan a = 0, y entonces S = 0: contradicción. Lo neutro y lo oculto no llevan v.
5. **D = 4.** I tiene grado 3: v cancela por equilibrio y v·w no cabe. No hay obstrucción. (La frase no afirma existencia.)
6. **D > 10.** Exige excluirlo por c = 15 en el lado con supersimetría de la hoja. El paso 4 NO lo hace en D = 12:
   I = (v w/288)(u + w − p1), exactamente divisible por X4 con k3 = k2 = 1.

**Hipótesis que he necesitado**

- H1 Mundo plano, infinito y con simetría de Poincaré completa en D; dilatón constante; un solo tiempo; sin bordes.
- H2 Acoplo débil, cuerda crítica (D ≤ 10) con fermiones.
- H3 TODAS las cargas de color y débil son corrientes de la cuerda cerrada (heterótica). No hay branas ni cuerdas abiertas.
- H4 Un solo campo de dos índices B, acoplado a cada fuerza con su nivel, k3 > 0. En la heterótica no hay más: los
  índices de espaciotiempo sin masa salen de ψ^i (o un espinor) por la derecha y ∂X^j por la izquierda; el único
  [ij] es ψ^[i ∂X^j]. Esto no usa supersimetría del espaciotiempo.
- H5 "Equilibrado" = igual NÚMERO de quarks y antiquarks zurdos, no solo "sin anomalía": en D = 8 v·u se puede pagar.
- H6 Con mano, el color solo aparece en 3 y 3̄ (ni 6 ni otras).
- H7 La fuerza débil es un grupo simple (SU(2)), no un U(1), que un axión puede pagar con X2·X8.
- H8 Contenido leído en la fase con la fuerza débil sin romper; "siente" = no singlete.
- H9 Antiquark = antipartícula CPT del quark (o, igual, tripletes 3̄).

**Candidato a contraejemplo en D = 8 si falta H3.** Cuerda IIA en T² con D8-branas en rectas (n,m):
3 en (1,0), 2 en (0,1), 1 en (−3,−2). Suma de cargas: 3(1,0)+2(0,1)+(−3,−2) = 0. Cortes: I_ab = 1, I_ac = −2, I_bc = 3.
Zurdos: un (3,2), dos (3̄,1), tres dobletes sin color. Todo lo que pide la frase, en D = 8. Tiene taquiones de cuerda abierta.

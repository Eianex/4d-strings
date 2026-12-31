> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R16977 a R16981. La ley está congelada: sus cinco líneas no entran en core-law.

# core-review42: el último paso, de 10 a 4, deducido otra vez

- **Eslabón de la ley:** Teorema 3, «D = 4»: Lema 10, 4.1 y 4.3 de core-final @ 12efabba.
- **Decisión en 4D que cambia:** si se puede decir «4», o solo «4 u 8», o «4, 8, 12».
- **Impuesto:** la lista de core-final, los Teoremas 1 y 2 y los Lemas 3 a 5, tal como están. **Deducido:** la antipartícula, 4.1, y que nada paga la suma de D = 8.
- **Justifica seguir:** coincide. Cerraría: un hueco. No hay ninguno que cambie el resultado; faltan cinco frases de texto.

*Soy el mismo modelo que el autor: otra deducción, no una lectura de fuera.*

## Veredicto

**Se puede seguir diciendo «4», con las condiciones de la lista.** La cuenta no se mueve: 11 filas, 8 supuestos con nombre, 31 frases.

1. **Toda cuerda con carga tiene su antipartícula (Lema 10): sale.** Mi prueba, escrita antes de leer la suya, usa la misma idea: un solo polo visto en dos zonas reales. Un tramo es distinto: yo comparo los rangos a lo largo del lugar del polo, y el texto mueve la función con un giro complejo. Los dos valen.
2. **Fuera 5, 6, 7, 9 y 10 (4.1): sale.** En esas dimensiones la antipartícula gira igual que el quark, y la fuerza débil la sentiría. Eso no se ve. Quedan 4 y 8.
3. **Fuera 8 (4.3).** Para salvar el 8, algo tendría que pagar una suma que no cierra. Hice mi lista de pagadores antes de abrir la del texto:
   - *La mía olvidaba uno*, la gravedad contra una energía del vacío. El texto lo tiene.
   - *Al texto le faltan tres renglones*, y los tres dan cero: los fermiones, la gravedad en un caso más, y los términos de escalares con otra forma.
   - Con esos renglones, la lista está completa.
4. **La nueva frase sobre las masas (F3) no abre nada.** Solo deja sin masa materia cuyo color es su propio conjugado, como los octetes, y esa no entra en las sumas. Sextetes, y materia con color y fuerza débil a la vez: cubiertos.
5. **La fila 13 no está unida a lo que se observa.** Habla del segundo término de la serie, y la fila 2 solo une el primero con nuestro mundo. *La prueba no necesita esa unión:* la fila 13 es una condición que se pide a la cuerda. Pero hay que decirlo. Quien no la acepte se queda en **«4 u 8»**.
6. **No encontré un mundo de 5, 6, 8 o 10 dimensiones que cumpla toda la lista.** El que más se acerca es ya conocido, de D = 8: solo cae por la fila 13.

*El 4 queda seleccionado por hechos medidos en 4D. No queda explicado.*

## 1. Lema 10 y 4.1, comparados

| Paso | Lo mío | core-final | Juicio |
|---|---|---|---|
| La cadena no se anula | los adjuntos ven justo lo que producen los vértices | lo mismo, S ⊕ K (2, 3) | sigue |
| Dos zonas | hacen falta al menos 2 que entran y 2 que salen por mitad | 3 y 2, cinco patas | sigue |
| De P a −P | menores que se anulan en una zona real se anulan siempre; el lugar es de una pieza | giro complejo Λ, y solo después el polo de dentro (4, 5) | sigue. El suyo evita hablar de ramas |
| Conjugación | el empuje iπ conmuta con Spin(D − 2) | igual (6) | sigue |
| Solo la inclusión | Y siente a W «en alguna orientación» | igual | sigue |
| Números iguales | toda carga no trivial está en E | igual (7) | sigue |
| 4.1 | espinor único (5, 7, 9); número par de planos (6, 10) | igual | sigue |

- **Paso 5, la cuádrica.** Con q fijo, cada mitad tiene cinco patas: tres libres y dos sobre una cuádrica de dimensión D − 2. Rehecho: irreducible, también con patas sin masa.
- **Un control.** En reposo el lema sería falso si se dijera ρ̄ del grupo entero: en D = 5, la antipartícula de (2, 1) es (1, 2). El texto dice «para un vuelo dado» y «Spin(D − 2)». Está bien dicho.

## 2. 4.3, paso 6: la lista completa

Ocho unidades y ocho índices antisimétricos. Un factor lleva el símbolo; el otro no puede gastar unidades de más. El programa `core_review42.py` da **ocho** casos y ninguno más:

| Campo | Símbolo en la regla nueva | Símbolo en S₀ | En el texto |
|---|---|---|---|
| escalar | una constante, V′(0) = 0 | desplazamiento s(ε), cambio de origen | sí |
| vector | un campo suelto: masa | siete-forma con una D: DF = 0 | sí |
| B | tr F = 0 | α₀ B tr C³, con k₃α₀ = 0 | sí |
| gravedad | energía del vacío, cero | **falta** | añadir |

- **Gravedad, el caso que falta.** Un término hecho solo del símbolo y de las F no ve la métrica: su ecuación es cero. Además, δ₁h = η s(ε) pide un número lineal en ε sin carga, y no lo hay.
- **Fermiones.** Su ecuación es lineal en fermiones: cero con el resto en cero. El texto lo dice en K₁ (paso 5), no en δ₁ (paso 6).
- **Escalares.** El texto nombra solo «φ·W tr C³». También cabe φ en la adjunta de color, φᵃ d_abc Cᵇ Cᶜ tr W². El argumento (Whitehead y la invariancia de S₀) vale igual. Comprobado para doblete y adjunta de SU(2), y triplete y adjunta de SU(3): todos los desplazamientos permitidos son cambios de origen (2 de 2, 3 de 3, 3 de 3, 8 de 8).

## 3. F3, tal como está ahora

1. Antes de romperse la débil, las cuerdas ligeras son una representación de Spin(6) × SU(3). Con valores pequeños son las mismas, repartidas de otro modo.
2. Lo que pesa llena representaciones de Spin(7). Vistas en vuelo traen tantas 4 como 4̄, con el mismo color R.
3. Lo que no pesa tiene, por F3, R = R̄.
4. El Lema 10, usado *antes* de la rotura, dice que 4̄ con R es 4 con R̄. Luego para cada R hay tantas 4 con R como con R̄: **tr C³ tr C² = 0 y tr C³ p₁ = 0.**
5. F2 deja una sola cosa con color que sienta la débil con esa mano: el quark. Todas suman con el mismo signo: **tr C³ tr W² ≠ 0.**

- **Octetes, 27, 64:** trazas impares cero, con o sin fuerza débil.
- **Sextetes, decupletes, 15:** R ≠ R̄, F3 los cubre.
- **Color y débil a la vez, que no sean quarks:** F2 los prohíbe con esa mano, y el Lema 10 con la otra.
- **Espín 3/2 con color:** no lo hay sin masa. El color está en el lado de 24, y allí un índice gasta todo el peso.
- **Programa:** 300 listas al azar que cumplen F2 y F3, con seis clases de color complejo y tres reales; siempre (0, ≠ 0, 0). Control: la lista con sextetes de core-sentence da (0, 0, 0): cierra, y la saca F2.

## 4. Los usos de la fila 2

- **Lema 10 y 4.1:** leen la función de orden más bajo: polo central, polos de dentro, momentos complejos. Correcto.
- **4.3:** a la tabla le **falta el paso 3**. Lee elementos de una unión con una pata corta, el vértice por (T2), y la acción de (A0). Es la función, no la naturaleza. El paso 4, bien. El paso 1 usa el Lema 10: la función.
- **F2 y las cargas** se miden en choques duros, y la prueba las usa en los vértices. El puente aguanta: la carga es una representación, un dato entero. Un valor aproximado basta para fijarla.
- **Fila 13.** *¿La une la nueva fila 2 con choques observados?* **No.** La vieja tampoco: también hablaba solo del primer término. No es un hueco de la prueba.
  - *Un punto a favor:* el fallo de D = 8 es un término local y, por encima de D = 4, una vuelta no tiene infinitos por partículas blandas. «Choques duros» no lo tapa.
  - *Si se quisiera unir*, haría falta una frase más: «los dos primeros términos de la serie aproximan esos choques». No la recomiendo: la prueba no la usa.

## 5. Mundos que intentan escapar

| Mundo | Cae por |
|---|---|
| D = 5, dobletes con masa +m y singletes con −m | F2: en vuelo, la antipartícula gira igual |
| D = 5 con quarks en una pared | fila 3: moverse no cambia nada |
| D = 6 o 10, quark (3, 2) de una mano | Lema 10 y F2 |
| D = 8, materia extra en octetes con carga débil | F2; y no pagaría: traza impar cero |
| D = 8, un escalar con color y término φCC tr W² | cambio de origen (sección 2) |
| D = 8, el color hecho uniendo dos copias | k₃ sigue sin ser cero (P): la suma no cierra |
| D = 8, W pesada ya a primer orden, sin unión con una ligera | **no cae por la suma**: la deja fuera (U), ya declarado |
| D = 8, la cuerda recortada de core-twocuts | solo la fila 13 |

No repetí las cinco cuerdas reales de core-review39. Búsqueda a mano, no exhaustiva.

## 6. Palabras exactas (cero frases nuevas en la cuenta)

1. **Fila 13, al final:** *"This is asked of the string of the list. Row 2 links only the first term of the series to observed collisions, so row 13 is imposed, not read from them."*
2. **4.3, paso 6, tras «for gravity, the vacuum energy, zero in flat space»:** *"; for a fermion, a fermion, zero here"*.
3. **4.3, paso 6, tras «DF = 0»:** *"Gravity does not see such a term, which has no metric in it."*
4. **4.3, paso 6:** en vez de «against a term φ·W tr C³ in S₀», *"against a term of S₀ with one φ and four F's, such as φ·W tr C³ or φ·CC tr W²"*.
5. **Tabla de la fila 2:** una línea, *"4.3, step 3 | a joining with a short force or graviton | the vertex, by (T2), and the action of (A0)"*.

*Opcional, 4.3, paso 1:* usar el Lema 10 solo antes de la rotura, como en la sección 3. Así no hay que leer las cargas después.

## 7. Estado, límites y registro

- **Límites.** Mismo modelo. No rehíce los pasos 3 y 4 de 4.3 (el vértice de B y que B sea uno), ni 4.2, ni los Lemas 1 a 8. No juzgo si (A0), (U) o la fila 13 son verdad. El programa comprueba cuentas, no física. Mi deducción no fue del todo ciega (sección 8).
- **Registro propuesto** (un autor, mismo modelo, sin revisar):

| ID | Title | Status |
|---|---|---|
| R16977 | Lemma 10 of core-final (every charged string has its antiparticle) derived again by continuing ranks along the pole; same statement, same rows | heuristic |
| R16978 | 4.1 of core-final derived again: with F2, D = 5, 6, 7, 9 and 10 fall and 4 and 8 are left | heuristic |
| R16979 | With eight units and eight antisymmetric indices there are exactly eight classes of one-loop rule for bosons; the text lacks one (gravity against a symbol in the action), which vanishes | symbolic for the count, heuristic for the physics |
| R16980 | F3 as reworded leaves only colours equal to their own conjugate massless; they enter none of the three sums, and tr C^3 tr W^2 stays unpaid | symbolic for the traces, heuristic for the pairing |
| R16981 | Row 2 does not link row 13 to observed collisions; the proof does not use such a link, and without row 13 the result is 4 or 8 | heuristic |

- **Dependencias:** R16977 y R16978 de R16286 a R16288; R16979 a R16981 de R16918 y R16919.
- **Datos:** ninguno. Programa: [core_review42.py](../scripts/core_review42.py), segundos.
- **Mapa:** no toca ningún modelo.
- **Siguiente paso exacto:** poner las cinco líneas en core-final, en la misma pasada que las de core-review41. Y que otro modelo lea 4.3, paso 6, con la tabla de la sección 2 delante.

## 8. Mi deducción, tal como la escribí antes de leer (commit 51d69c6e; solo cambian los números de los títulos)

*La tabla de δ₁ de abajo es la primera, con el olvido dicho arriba: la gravedad contra una energía del vacío.*

### Qué había leído

*Leído antes de escribir esto: de core-final @ 12efabba, la sección 0, la 1, los enunciados y los supuestos con nombre (también vi, al pasar, las filas de la tabla de usos). De PRIORITY.md, las partes 1 a 299, que resumen pruebas antiguas (la 299 nombra la idea de Olive). Mismo modelo que el autor: no es una lectura ciega de otro modelo.*

### 8.1 Lema 10 (la antipartícula)

Sea V el conjunto de vértices A → W x, con x de masa M; por (R) su adjunto es x W → A. E = lo que producen todos los V.

1. **Una cadena que hace x con patas de fuera.** A → W x′ → (con otra W que entra) A′ → W x. Se alarga cuanto se quiera. *No se anula:* con el momento de la línea de dentro real, (R) dice que el núcleo común de los adjuntos (sobre todas las k complejas, conjunto cerrado por conjugación) es lo ortogonal a la imagen de los V. Así que lo que sale de un eslabón nunca muere en todos los siguientes, y las imágenes de A″ llenan lo que V no mata: la última x recorre **todo E**.
2. **Dos zonas reales.** Llamo I a las patas de la cadena y J a las de su espejo; P es lo que pasa de I a J. Si I tiene al menos dos patas que entran y dos que salen, hay momentos reales con P hacia delante, y otros con P hacia atrás, *con las mismas patas entrando y saliendo.* Con una y una no: el signo de P queda fijado por las masas. *No se usa cruce de patas.*
3. **Un solo polo.** El lugar P² = −M² es, en complejo, una sola pieza (D ≥ 4; con tres patas sin masa en un vértice, D ≥ 5: ahí la cuádrica es de rango D − 2 ≥ 3; en D = 4 se parte en dos, las dos manos). Quitar otros polos no la rompe. El residuo es una función analítica en ella.
4. **Se lee dos veces.** Delante, residuo = Σₓ (I hace x)(J absorbe x). Detrás, el mismo residuo = Σ_Y (J hace Y)(I absorbe Y), con Y cuerdas de la lista, de energía positiva y masa M. El rango en (datos de I, datos de J) es el mismo, porque un menor que se anula en una zona real abierta se anula siempre; y es finito (fila 4). Luego hay tantas Y como dim E.
5. **Los giros.** Se lleva P a −P con el empuje complejo de ángulo iπ en el plano (tiempo, vuelo). Conmuta con Spin(D − 2), los giros alrededor del vuelo. "Sale de I" pasa a "entra en I": la representación pasa a su dual. **ρ_Y = ρ̄.** *(En reposo, el grupo entero Spin(D − 1) se conjuga además con una reflexión. Control: en D = 5 una partícula de Dirac (2, 1) tiene antipartícula (1, 2). Por eso el lema tiene que hablar del vuelo, no del reposo.)*
6. **Las cargas.** La función es invariante bajo SU(3) × SU(2) por la regla blanda (gluón o W blandos, ΣT = 0, con T de la frase de las cargas). Igual que el giro: **r_Y = r̄.**
7. **Los números.** Si r no es trivial, W o un gluón siente x por su propia T: toda x con esa carga está en E. Así n(ρ, r) ≤ n(ρ̄, r̄), y al revés. Iguales.
8. **Y siente a W.** El residuo tiene también el polo de dentro (P + k)² = −M_A²; en él aparece el vértice de Y, W y otra cuerda, a momentos complejos: por eso "en alguna orientación".

Filas: 2 con (T1), 4, 5 con (R), 9; y 8 con la frase de las cargas en 6 y 7.

### 8.2 Cuatro punto uno

Un cuark sin masa gira ±½ en cada plano: un espinor ρ de Spin(D − 2).
- D = 5, 7, 9: hay un solo espinor, ρ̄ = ρ.
- D = 6, 10: 2 y 4 planos. Conjugar cambia todos los signos, un número par: la misma mano, ρ̄ = ρ.
- D = 4, 8: 1 y 3 planos, un número impar: la otra mano.

Si ρ̄ = ρ, el lema da una antipartícula con color, que vuela igual, gira igual y tiene carga débil r̄, no trivial. F2 lo prohíbe. **Quedan 4 y 8.**

### 8.3 Las clases de δ₁, escritas antes de abrir 4.3

**El marco.** A una vuelta: δ₀(Γ₁ + S₁) + δ₁S₀ = 0, con S₁ local y δ₁S₀ = Σ_φ δ₁φ · E_φ (E_φ = ecuación de φ a primer orden). Miro solo gluones y W fuera. Lo que hay que pagar es una 8-forma: 4 derivadas y 4 campos, ocho unidades, cada una con un índice del tensor ε de ocho índices. No sobra ninguna.

**Regla.** S₀ de los bosones no lleva ε: a primer orden, cambiar el signo de X¹ y ψ¹ es una simetría de los bosones en 24 + 12. Luego ε está en δ₁φ, y E_φ no puede tener ningún par de índices contraído entre sí: gastaría dos unidades fuera de ε.

| Campo que cambia a una vuelta | E_φ sin par contraído | Por qué cae |
|---|---|---|
| gluón, W, otro vector con carga | término de masa, A_ν | sin masa: no hay |
| vector neutro | A_ν | igual |
| B (dos índices) | F_νρ de un U(1) suelto | tr F = 0 para SU(3), SU(2); rompe además δB = dλ |
| gravitón, otro h | simétrico, dos índices | ε los pide antisimétricos |
| dilatón, escalar neutro | V′(0), cero unidades | cero: el fondo es un vacío |
| escalar con carga | V′(0); o un desplazamiento constante | cero; el desplazamiento es un cambio de origen (Whitehead) |
| fermión, espín 3/2 | — | pide un fermión fuera |
| formas de 3 o más índices | — | no existen en 24 + 12: con masa cero hay como mucho un índice por lado |

Queda S₁: B ∧ X₆, con δ₀B. Escalar × X₈ es invariante: no paga.

**Las sumas.** Solo tres piezas: tr C³ tr C², tr C³ tr W², tr C³ p₁. B paga α tr C³ (k₃ tr C² + k₂ tr W² − p₁/2…), en proporción fija. Con F2, la segunda es N × (número no nulo), N ≥ 1. Con F3, tras romperse la débil, cada R ≠ R̄ aparece tantas veces como R̄: la primera y la tercera son cero. Entonces α = 0 y la segunda no se paga.

**Lo que F3 deja fuera.** Solo colores R = R̄ (octete, 27…): todas sus trazas impares son cero, también con carga débil. No abren nada.

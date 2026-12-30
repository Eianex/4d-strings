**Decisión en 4D que cambia: ninguna deja de valer. El paso 1 pasa de «forzado, sin segundo lector» a «forzado con hipótesis, leído», y su lista de premisas pierde una palabra y recupera otra.**

- **Eslabón de la ley:** paso 1, los lados de 24 con coste 1 y de 12 con coste 1/2 (topes 26 y 10).
- **Impuesto:** las cuatro frases de core-timelike2, sin «linealmente», con D ≥ 4 en vez de D ≥ 3.
- **Deducido:** todo lo demás. *Nuevo aquí:* no hay reglas extra de peso 1/2 ni 1 aunque las cuentas cierren con productos.
- **Seguir o cerrar:** se cierra. El 4, el 1/6 y los primos 2 y 3 no salen de este paso.

# core-review13: segunda lectura del paso 1

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14820 a R14826. Programa repetido, misma salida. R14726 no sube de etiqueta: la prueba nueva es R14821 y R14822. **Lectura de Astra (suya) de la sección 3.2:** la cuenta de pesos aguanta y no ve fallo en quitar «linealmente» *para el paso 1*, con estas hipótesis explícitas: Q es un polinomio en orden normal, sin inversos; la base de reglas es independiente; Q sin b es c por la regla, salvo derivadas totales; fantasmas habituales, sin reducibilidad. Para justificar que los coeficientes cúbicos son la acción real de Φ: proyectar Q² sobre c_Φ c_H H sin derivadas, con H = Φ, G o T. El peso total 1 + h_H y el peso de materia h_H dejan m + n ≤ 1. *Precisión suya a esa cota:* se proyecta sobre el primario independiente, módulo descendientes. Si m + n ≥ 2, a la materia le queda peso h_H − 1 como mucho: para Φ, solo la identidad; para G, 1/2 o menos, y no hay η; para T, 1 o menos, solo la identidad o una corriente y sus derivadas (∂Φ no da T). No basta con invocar el polo simple antes de separar las contracciones múltiples. La cuenta central de 3.2 no lo necesita. Astra no ha repetido el resto de la cadena.

## Una página para el propietario

**Veredicto: el paso 1 aguanta.** He rehecho cada paso antes de leer su prueba. No cae ninguno.

| Pregunta | Respuesta |
|---|---|
| ¿Cuántas supersimetrías de superficie? | ninguna o una. *Aguanta* |
| Sin ninguna, ¿puede haber giro propio? | no. *Aguanta* |
| Con una, ¿queda fijada? | sí, y el giro también. *Aguanta* |
| ¿Puede haber otras reglas sencillas? | no. *Aguanta, y mejor de lo que decía* |

**Lo que mejora.** El texto pedía que dos reglas juntas dieran otra regla, no un producto de reglas. *No hace falta pedirlo.* La razón, por pasos:

1. Cada regla trae una cuenta que tiene que dar cero.
2. Para una regla de peso 1/2, a esa cuenta solo llega *ella misma*, y con signo positivo. No da cero: no existe.
3. Para una de peso 1 llegan ella y sus compañeras de peso 1, todas positivas. Tampoco da cero.

**Lo que corrijo.**

- *«Bastan 3 dimensiones»*: no. Con 3 no hay onda de gravedad de giro 2, y la frase del gravitón se queda vacía. **Hacen falta 4 o más.**
- *«El giro no hace falta ponerlo»* (resumen del 31 de diciembre): **sí se pone.** Está dentro de la frase «la cuerda es una superficie, la misma para todos los observadores». El argumento del gravitón la apoya; no la sustituye.

**¿Se apoya en el camino que estaba vacío en D = 4?** No.

**Confianza:** *a mano, más una cuenta exacta que coincide con un resultado publicado. Misma línea y mismo modelo que el autor: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14820 a R14839, solo propuestas. Mi derivación se guardó antes de abrir 1.3 a 1.6: [core-review13-derivation.md](core-review13-derivation.md) (commit a5146d7c). *Precisión:* antes de derivar sí había leído la página del propietario, las hipótesis, el apartado 1.2 y los títulos propuestos. Conocía los enunciados, no las pruebas. Programa: [core_review13.py](../scripts/core_review13.py), un segundo; salida: [core_review13.txt](../data/core_review13.txt).

Notación: n, número de reglas G de peso 3/2; Φ y η, reglas de peso 1 y 1/2; Q, la operación que identifica estados; k, nivel del giro propio.

## 1. Secciones 1.3 y 1.4

### 1.3 Coste 1 − n/2, n = 0 o 1. **Aguanta**

Mis objeciones:

| Objeción | Resultado |
|---|---|
| n = 2 con el gravitón en otro nivel | no: «sin masa» *fija* el nivel. Peso en M igual a 1 − n/2 = 0, y un índice pide al menos 1/2 |
| n = 2 con una G de otra periodicidad para el gravitón | no: su operador es J, con polos enteros con G. Además, emitirlo cambiaría la clase de todo estado, y no podría dejarlo igual |
| n ≥ 3 | peso negativo: nada |
| **n = 2 con dos tiempos** | **contraejemplo si se quita «reglas sin índices»**, ver abajo |
| G de peso 3/2 *bosónica* | el coste subiría 1/2 por cada una. La excluye la norma positiva de T1. **Hay que decirlo** |

*Dos tiempos.* En la cuerda N = 2 de 2 + 2 dimensiones, el único estado es un escalar, y hace de gravitón de una sola mano: su polarización es (I·q)_μ, con I un tensor antisimétrico fijo. Cabe porque la segunda G lleva I dentro, y eso rompe el giro entre observadores. Lo que la excluye no es el número de tiempos, sino que las reglas no lleven índices. *Conocido; aquí de memoria, sin fuente leída entera.* Con un tiempo y D ≥ 3 no hay ningún I invariante.

### 1.4 n = 0 ⇒ k = 0. **Aguanta**

- El estado S⁰ⁱ₋₁|p⟩ existe, es físico y tiene norma −k.
- *Objeción:* en D = 4 el giro tiene dos mitades, que podrían tener niveles distintos; «un nivel k» no es lo general. **No cambia nada:** la diferencia va con ε⁰ⁱ⁰ⁱ = 0, y con el tiempo girado a espacio es como mucho k. El texto lo dice en 1.5 C3 para χ; conviene repetirlo aquí para S.

## 2. Sección 1.5, A, B y D

**A. Aguanta.** *Una precisión:* «lo general es V·J + G_M» usa que G no cambie al trasladar la cuerda. Si no, cabrían términos con X a la vista. Es la misma frase que excluye el dilatón lineal en el tiempo, el caso que ha encontrado core-attack: «la misma fuerza en todo lugar y momento».

**B. Aguanta.** Mi camino fue el mismo en lo esencial: lo que G_M deja al quitar una ψ, wᵘ, solo puede ser ηψᵘ. Quitar otra ψ da algo antisimétrico por un lado y proporcional a ηᵘᵛ por otro. Cero. Casos probados aparte:

- *En D = 3* hay candidatos que no existen en D ≥ 4: ε ψψψ y ψ·S′, con ε de tres índices. También caen: w sería ε ψψ o S′, y ninguna regla da J por eso.
- *Productos de reglas:* con peso 2, solo ηG lleva J. Comprobado uno a uno: T, ∂Φ, ΦΦ, ηG, η∂η, ηηΦ, ηηηη.
- *Con la sección 3 de aquí, η no existe,* y el único término peligroso desaparece de entrada. La prueba del texto no lo necesita.

**C. No era mi encargo;** lo rehice porque D lo usa. Sale igual, también Φ₀χ = 0.

**D. Aguanta.** S′ conmuta con G, Φ y η; luego con 2T + productos de reglas; luego con T. Un campo de peso 1 que conmuta con T es cero. *Punto que podía fallar:* el coeficiente de T. Es 2 y no cero, fijado en B por la parte JJ.

## 3. Sección 1.6 y la premisa 4

### 3.1 Con cierre lineal. **Aguanta**

### 3.2 Con productos de reglas. **También: «no demostrado» pasa a demostrado (R14821, R14822)**

Un término de Q lleva n + 1 fantasmas c, n antifantasmas b, materia de peso w y d derivadas. Q es la integral de una densidad de peso 1. Por tanto:

    (suma de los pesos de las reglas de los c) − (suma de los de los b) = n + w + d

En Q² busco lo que queda *sin b y sin materia*: solo dos c. Sale de dos términos, con m y n antifantasmas, todos contraídos. Sumo las dos igualdades:

    peso de las dos reglas que quedan = m + n + (w + d)₁ + (w + d)₂

1. **Dos η:** la suma es 1/2 + 1/2 = 1. Un término sin b es c·(regla), y su w es al menos 1/2. Solo cabe m = n = 0 con 1/2 + 1/2: *la norma de η*. Q² = 0 pide norma cero. **η = 0.**
2. **Dos Φ:** la suma es 1 + 1 = 2. Sin η, solo dan un número dos casos:
   - m = n = 0: el nivel κ de Φ, κ > 0 si Φ ≠ 0;
   - m = n = 1 sin materia: lo que Φ gira a las otras reglas. Sobre las Φ, cero o positivo. Sobre G, negativo; pero con una sola G no hay a qué girarla: cero.

   κ + (cero o positivo) = 0 no puede ser. **Φ = 0.**

*Los productos de reglas llevan w ≥ 1/2: no llegan a estas dos cuentas.* Por eso no importa cómo cierre.

**Control.** Con N reglas G y giro so(N), que cierra con productos JJ, mi cuenta da κ = 2 − 2(N − 2) = −2(N − 3). Es el valor publicado de Schoutens, Sevrin y van Nieuwenhuizen, leído en la página 3 de [hep-th/9307043](https://arxiv.org/abs/hep-th/9307043). Ese artículo da la forma general, k = −2(h ± i), y dice que viene de los términos con dos fantasmas de peso 1. [hep-th/9409007](https://arxiv.org/abs/hep-th/9409007), ecuación 26, da lo mismo: k + 2N − 6 = 0. Con N = 2 sale +2: *por eso el argumento necesita n ≤ 1 primero, como dice el texto.*

**Hipótesis:** existe Q con Q² = 0, empieza por c·(regla), es suma de términos con productos y derivadas, y los fantasmas son los habituales. Ya está en T3. *No* cubre productos con potencias negativas.

### 3.3 Qué se pierde entonces sin «linealmente»

**Nada del paso 1.** Los totales 26 y 15, los topes 26 y 10 y el contenido 24 − 12n dejan de ser «solo una cuenta»: f = e = 0. [core-law](https://github.com/Eianex/4d-strings/blob/774b2b3da789d84e34a476119372e0212c17ae93/agents/opus-5.5-high/reports/core-law.md) dice que «linealmente» sostiene también los topes, el 8 y su deducción de P4; esa palabra puede salir de la lista. *No he revisado el resto de core-law.*

Siguen puestos a mano: ninguna regla de peso mayor que 2, reglas locales (las de peso 4/3 no lo son; core-attack) y una sola energía.

### 3.4 D ≥ 3. **Cae como premisa; el teorema no cambia**

La onda de gravedad tiene (D − 2)(D − 1)/2 − 1 formas de vibrar: 0 en D = 3, 2 en D = 4. En D = 3 la frase 2 no dice nada y T4 no sale de ella. T1 a T5 valen en D = 3 *si se pone T4 aparte*. Las cuatro frases deben decir **D ≥ 4**.

## 4. ¿Se apoya en el camino del gravitón de core-local? **No**

| Dónde aparece | Qué usa | ¿Vacío en D = 4? |
|---|---|---|
| T2, giro propio local, también 0i | **puesto**: frase 3 | no se deduce del gravitón |
| T4, el operador del gravitón es J | acoplo universal (e·p), con todas las componentes | no: e·p no se anula con el gravitón blando real |
| 1.4 y 1.5 C, estados | e física con u·e = 1 | no: en D = 4 hay dos |

El camino vacío pide vibraciones físicas *y* emisión en un punto (q⁺ = 0). core-timelike2 nunca pone q⁺ = 0. **La premisa que ocupa su lugar es la 3.**

- *Lo que cuesta:* la frase 3 no se puede quitar diciendo «el giro ya lo da el gravitón». R14521 lo da solo en la superficie completa, que es la propia frase 3.
- *Alternativa:* «se puede girar un trozo» (core-review12, 3.3) da el giro espacial, **no** las componentes 0i, que son las que trabajan en 1.4 y 1.5 C.
- **Sigue siendo la hipótesis más débil:** T2 en 0i, y que sobreviva a las proyecciones.

## 5. Correcciones que tocan al paso 1

De core-review12:

| Dónde | Debe decir |
|---|---|
| R14521 | añadir: en D = 4, solo en la superficie covariante. *Ya dice «no basta» en su lista de hipótesis; falta el título* |
| R14522 | añadir: h = O(t²) sale de ⟨s²⟩ finito y un vacío único |

Las demás de core-review12 (protón, R11902, R14367, R14441) no tocan al paso 1.

Nuevas:

| Dónde | Dice | Debe decir |
|---|---|---|
| PROGRESS, 31 de diciembre, punto 1, «El giro» | «No hace falta ponerlo» | «El gravitón lo apoya. En cuatro dimensiones hace falta además que la superficie sea la misma para todos los observadores, y eso se pone: es la premisa 3» |
| PROGRESS, premisa 1 | «en espacio plano» | añadir «de 4 dimensiones o más, con la misma fuerza en todo lugar y momento» |
| PROGRESS, premisa 4 | «dos juntas dan otra regla, no un producto de reglas» | «se cierran entre sí» |
| PROGRESS, confianza; DIVULGACION, sección 4 | «a la espera de un segundo lector» | «leído por un segundo lector de la misma línea; de otro modelo, solo el paso central» |
| DIVULGACION, sección 4, punto 3 | «la misma para todos los observadores» | añadir «y si tiene giro, está repartido punto a punto» |
| core-timelike2, 1.6 y sección 2; R14729, R14732 | cierre lineal; D ≥ 3 | sin «linealmente»; D ≥ 4 en las frases |
| core-timelike2, T1 | – | añadir: las G son fermiónicas, por la norma positiva; las reglas no cambian al trasladar |
| core-timelike2, 1.4 | «nivel k» | en D = 4 pueden ser dos niveles; la prueba no cambia |
| R14726 | heuristic, cierre lineal | symbolic, cualquier cierre polinómico (R14821, R14822) |

**Frase que se puede usar:** *«Una cuerda cerrada que interactúa poco, en espacio plano de 4 dimensiones o más y con la misma fuerza en todas partes; el gravitón es una de sus vibraciones; su superficie, con su giro, es la misma para todos los observadores; y tiene una sola energía y ninguna regla local de peso mayor que 2. Entonces cada lado es de 24 con coste 1 o de 12 con coste 1/2.»* Detrás van, además, energías interiores separadas, un vacío, probabilidades positivas y cuentas que cierran.

## 6. Contraejemplo más pequeño a cada premisa quitada

| Se quita | Entra |
|---|---|
| reglas sin índices | n = 2 en 2 + 2, gravitón de una mano |
| T2, S gira a *todos* los vectores | segunda familia (V, W): dos G, una energía, coste 0 (core-timelike2, sección 4) |
| norma de 0i | ψ·J + χχχ, k = 3 (R14727) |
| misma fuerza en todo momento | dilatón lineal en el tiempo (core-attack) |
| reglas locales, D ≥ 4 | reglas de peso 4/3, D = 3, k = 2 (core-attack; resumen de [hep-th/9310131](https://arxiv.org/abs/hep-th/9310131)) |

## 7. Propuestas para el registro

- **R14820** (symbolic): Second reading of step 1, sections 1.3, 1.4, 1.5 A, B, D and 1.6 of core-timelike2: every step holds under T1 to T5, derived again before reading the proofs
- **R14821** (symbolic): With a nilpotent Q polynomial in rules, ghosts and derivatives, starting with c^i phi_i, no rule of weight 1/2 exists: only its own norm contributes to the term with two of its ghosts, whether or not products of rules appear in the closure
- **R14822** (symbolic): Under the same conditions and at most one weight-3/2 rule, no rule of weight 1 exists: its level plus the non-negative adjoint trace must vanish; products of rules cannot contribute; f = e = 0 and matter is 26 or 15
- **R14823** (symbolic, control against literature): The same count gives level -2(N - 3) for so(N) with N weight-3/2 rules and products JJ, as published (hep-th/9307043, hep-th/9409007)
- **R14824** (symbolic): The four sentences of step 1 need D at least 4: in D = 3 spin 2 has no polarisation and the graviton premise is empty; the theorem itself holds in D = 3 if T4 is imposed
- **R14825** (symbolic): core-timelike2 does not use the light-cone soft-graviton road of core-local, empty in D = 4; premise 3 carries the local own spin, 0i components included
- **R14826** (heuristic): The second weight-3/2 rule is excluded by the absence of indices in the rules, not by the number of times: in 2 + 2 dimensions the scalar of the N = 2 string acts as a one-handed graviton with polarisation I.q

Dependencias: R14820 de R14721 a R14725; R14821 y R14822 de R14721; R14823 de R14822; R14824 y R14825 de R14720 y R14521; R14826 de R14721. R14726 y R14732 pasan a depender de R14821 y R14822. Libres R14827 a R14839.

## 8. Qué se ha ejecutado y límites

- **Ejecutado:** `core_review13.py` (exacto) y `core_timelike2.py`, misma salida que la guardada; `ruff` en el archivo nuevo.
- **Fuentes abiertas:** los pasajes de los dos artículos de la sección 3.2 que cito, y los resúmenes de hep-th/9310131 y [hep-th/9211059](https://arxiv.org/abs/hep-th/9211059). El original de Schoutens, Sevrin y van Nieuwenhuizen, no.
- **No revisado:** R14606 (empujón), R14604 (peso 5/2 o más), secciones 4 y 5 de core-timelike2 más allá de repetir el programa, core-law y core-attack.
- El programa enumera pesos y hace un control; la prueba es a mano. Orden más bajo en la fuerza.
- Misma línea y mismo modelo que el autor.

## 9. Siguiente paso

El paso 1 no pide más trabajo propio. Para Astra, un solo punto que atacar: 3.2, la igualdad de pesos. *Es corta, y de ella depende quitar «linealmente».*

**Mapa:** ninguna cuerda cambia de estado.

**Decisión en 4D que cambia: el paso 1 (24 y 12) ya no necesita la premisa 3 si un lector hostil confirma la sección 1. Basta con que la gravedad tire bien de las cuerdas *pesadas*. Sobran el lazo, el color, la luz y W. Para descartar D = 8, core-law la sigue usando; core-d8join, sin revisar, propone quitarla también ahí.**

- **Eslabón de la ley:** la premisa 3 de core-law, la más débil, en la raíz del paso 1.
- **Impuesto:** cuerda cerrada y débil, espacio plano, un solo observador muy rápido, unión en un punto, gravedad como vibración.
- **Deducido, con esas hipótesis:** giro y empujón propios repartidos punto a punto; contenido = 24 × coste; lados de 24 o de 12 y nada más.
- **Seguir o cerrar:** la vía de los choques se cierra aquí. Queda una lectura hostil de la sección 1, a ser posible de Astra. core-law no se toca antes.

# core-partner: ¿basta la gravedad para fijar 24 y 12?

> **Nota del 31 de diciembre de 2026, integración 96.** La ley en vigor es ya la cuarta edición, [core-law](core-law.md) (R15200); la tercera está entera en [core-law3](core-law3.md). Las juntas que faltaban en 1.2, torres completas y extracción sin tabla, están escritas en [core-repair1](core-repair1.md) (R15500 a R15504).

> **Nota del 31 de diciembre de 2026, integración 95.** **Astra ha leído la sección 1.2, y nada más de este informe:** favorable al mecanismo, pero pide escribir unas juntas antes de quitar la premisa 3 de la ley (nota de [core-law4](core-law4.md)). **Corrección a la tabla 1.1, P5:** «observado en 4D» es cierto para la masa y para cuerpos que ruedan, *no para el giro propio de una partícula* (R15422). Y el tirón según el momento sobre cuerdas pesadas se deduce de la relatividad, a mano (R15421).

> **Nota del 31 de diciembre de 2026, integración 94.** **Segundo lector, de la misma línea ([core-review18](core-review18.md)): la sección 1 aguanta con hipótesis.** Correcciones: en el paso 8 de 1.2, R *no puede* mezclar los dos lados (R15180); en el paso 3 no hace falta W = 0, basta con que no se vea a tres cuerdas; hacen falta normas positivas en el interior. La gravedad ve solo la suma de los dos giros: el reparto por lados sale de la unión en un punto (R15182). Que «J no mezcla familias», y el tirón igual sobre el giro, se deducen (R15241). *La ley en vigor no cambia;* cómo quedaría está en el borrador [core-law4](core-law4.md).

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15080 a R15090. Programa repetido, misma salida. *Entran como heurísticos, por debajo de lo propuesto, R15083, R15084, R15086 y R15087.* Un autor; lo está leyendo `core-review18` (R15180 a R15199). **La ley no lo usa y la premisa 3 no se quita.** Sobre D = 8, ver [core-review17](core-review17.md).

## Una página para el propietario

**La pregunta.** Con los choques quedaban vivas dos parejas raras de lados, 18 + 6 y 6 + 6. Las quitaban el color y un lazo completo. ¿Puede quitarlas la gravedad sola?

**Respuesta corta.** *Sí, según mi deducción.* Faltaba mirar cómo tira la gravedad de una cuerda que ya vibra. Hasta ahora casi solo se habían probado cuerdas sin masa.

**Paso 1. Una cuerda corta se une a una larga.** La corta es un gravitón, y la hago cada vez más corta. Sobre la cuerda larga actúa entonces en *un punto*.

**Paso 2. La gravedad tira de dos cosas.** Primero, de la masa. Después, algo más débil, del *giro*. Las dos fuerzas son iguales para todas las partículas: lo exigen la relatividad y la gravedad.

**Paso 3. Junto los dos pasos.** Si la gravedad toca en un punto y lee el giro de la cuerda entera, el giro está repartido punto a punto. Lo mismo vale para el empujón, que es lo que hace falta para poner la cuerda en movimiento. *Esto antes se ponía a mano: era la premisa 3.*

**Paso 4. Una cuenta que ya teníamos.** Giros y empujones tienen que encajar. En cada lado:

> 2 × coste + nivel del giro propio ≤ 2

*El nivel mide cuánto giro cabe.* Pruebo:

| Lado | 2 × coste | Nivel que tiene | Suma | ¿Cabe? |
|---|---:|---:|---:|---|
| 24 | 2 | 0 | 2 | **sí** |
| 12 | 1 | 1 | 2 | **sí** |
| 18, junto a 6 | 3/2 | 3/2 | 3 | no |
| 6, junto a 6 | 1/2 | 5/2 | 3 | no |

**Paso 5. Nada intermedio.** El gravitón gira 2. Con esa regla, un lado de coste menor que 1 da como mucho 1, y solo lo alcanza con coste 1/2. Luego 2 = 1 + 1, y el sitio es 24 × 1/2 = **12**. La otra salida es coste 1: **24**.

**¿Y el choque que quitaba 18 + 6?** Lo he rehecho antes de leerlo y *aguanta*: pide 6 y 1 a la vez. Pero necesita un lazo completo. El paso 4 no lo necesita.

**Un hallazgo que corrige lo dicho.** 18 + 6 no era una rareza de papel. Tiene *un* gravitón, no doce, y sus vibraciones llenan los giros en los dos primeros niveles pesados. *El espectro solo no la quita.*

**Lo que no digo.** No explica el 4 ni el 1/6. D = 8 sigue usando la premisa antigua en la ley de hoy.

**Confianza:** *la cuenta del paso 4, comprobada por código por trozos. Los pasos 1 a 3, a mano, un autor, sin revisar.* Las piezas son conocidas; no digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15080 a R15090, solo propuestas. Programa: [core_partner.py](../scripts/core_partner.py), dos segundos, exacto; salida: [core_partner.txt](../data/core_partner.txt). Leídos sin fusionar: core-lightspin (c2285782), core-review15 (fe9c1399), core-loop12 (49b085df) y core-onecharge (885ec103). *Orden:* mi versión de los puntos 1 y 2 y del choque está en [core-partner-derivation.md](core-partner-derivation.md) (commit e42c6a49), anterior a abrir core-onecharge; de él conocía solo el mensaje con «W», «10 y 6» y «1». La sección 1 no está en esa nota: la escribí después de abrirlo.

**Notación.** a = coste de un lado, A = suma de los dos, c = contenido, k = nivel del giro propio, κ = nivel de una corriente neutra. U = parte del gravitón. O = operador de la unión. ε = longitud del gravitón, con la cuerda larga de longitud 1.

## 1. El argumento nuevo: el gravitón corto sobre cuerdas pesadas

### 1.1 Hipótesis

| | Frase | Tipo |
|---|---|---|
| P1 | cerrada, débil, plano, un vacío, energías del resto separadas, normas positivas; X aparte del resto | IMPUESTO, premisa 1 de core-law |
| P2 | un observador muy rápido ve una superficie local con longitud = p⁺; girar el plano transversal es una simetría de ella | IMPUESTO; *un* observador |
| P3 | las cuerdas se unen en un punto, con un operador local fijo | IMPUESTO; está en la premisa 2 de core-law |
| P4 | el gravitón es una vibración suya | IMPUESTO |
| P5 | el tirón, hasta primer orden en el momento del gravitón, es κ[(ε·p)² + (ε·p) ε_μ q_ν J^{μν}] para *toda* cuerda, también pesada | relatividad y conservación; OBSERVADO en 4D, *se extrapola* a cuerdas pesadas |

En P5 no se pide nada del segundo orden: ahí la forma de cada partícula cuenta.

### 1.2 Pasos

1. **Expansión.** Gravitón de giro +2, momento transversal 0 y p⁺ = ε. O y U están a distancia ε: su producto es Σ ε^(Δ−2) W, con W locales de peso total Δ. *Cada W se queda con sus elementos entre estados de igual energía.* La masa obliga a p⁺p⁻ fijo, con p complejo; p⁺ sigue libre.
2. **Orden cero.** El tirón (p⁺)² pide W = ∂X⁺ ∂̄X⁺ por la identidad. ∂X⁺∂X⁺ en un solo lado cae: giraría en dos unidades una cuerda pesada.
3. **Pesos menores que 2, o no enteros:** sus elementos son cero en todas las cuerdas. Con [Lₙ, W₀₀] = (h − 1) n Wₙ₀, W = 0. Si h = 1 y W tiene carga de giro, [W₀, W̄ₙ] daría la corriente de giro, que no es cero: también W = 0.
4. **Primer orden, la geometría.** El cambio de coordenadas es −Σ zⁿ⁺¹/n en la cuerda que entra y +Σ tⁿ⁺¹/n, con t = 1/z, en la que sale. Actuando sobre ∂X⁺∂̄X⁺ da Σ (1/n) α⁺₋ₙLₙ en cada lado, con la L *entera*. Es la parte conocida del empujón, para cualquier contenido.
5. **Primer orden, lo local.** Quedan operadores de peso total 3. P5 pide que lean dos cosas:
   - con (p⁺)²: el **giro propio** S;
   - con p⁺: la **parte propia del empujón**.
6. **El giro se parte en dos lados.** S es el modo cero de un campo Y de peso total 1. S conmuta con las Lₙ interiores, porque la superficie es simétrica al girar. Si Y pesa (h, 1 − h), eso da (h − 1) n Yₙ₀ = 0. Luego h = 1 o 0: **S = S_izq + S_der, dos corrientes locales.**
7. **Y con velocidades en un solo lado:** ∂X⁺∂X⁺K daría cambios de giro de dos unidades a primer orden. P5 no los tiene: K = 0. Así el término S α⁺ del empujón trae el coeficiente de siempre.
8. **El empujón** es, en cada lado, Σ(1/n)α₋ₙLₙ + (−iS + A)α + R. A es la parte que solo cambia la fase de los estados con p⁺. R no lleva α. *R puede mezclar los dos lados, y no importa:* no entra en el paso siguiente.
9. **Cierre.** Comparo α¹₋ₙu y α²₋ₙu, con la misma α en el otro lado, como en R14464. Los dos existen porque X es libre. Sale

       (c/12 + k + κ − 2) n³ − (c/12 − 2a) n = 0   para todo n

   Luego **c = 24a y 2a + k + κ = 2** (R14460). Si A no fuera quiral, sumaría algo positivo que crece como n^(2h+1), con 0 < h < 1: no cabe.
10. **El gravitón.** Una mitad con giro propio s pesa al menos s²/2k. Con k ≤ 2 − 2a, s² ≤ 4a(1 − a) ≤ 1. Dos mitades suman 2 solo con a = 1/2, k = 1, κ = 0. Con una α en un lado, a = 1 ahí. **Lista: (24, 1) y (12, 1/2).** ∎

### 1.3 Por qué no se vio antes

- R14625 decía que en D = 4, con solo vibraciones físicas, el argumento del gravitón está vacío. *Es cierto con q⁺ = 0:* solo queda puro cambio de coordenadas. **Con q⁺ = ε pequeño, no nulo, hay información,** y es justo la que da la unión de tres cuerdas.
- core-lightspin probó 6 + 6 con cuerdas sin masa. *Pasa ahí y falla en las pesadas.* No hay contradicción.

### 1.4 Dónde atacarlo

1. P5 en cuerdas pesadas con masas degeneradas: uso que J no mezcla familias distintas.
2. Paso 3: que «cero entre estados de igual energía» implique campo cero también en el espectro proyectado. Uso una α del otro lado para cuadrar niveles.
3. Paso 8: que todo lo que lleva una α a primer orden sea S o A.
4. Paso 9: usa R14460, comprobado aquí solo por trozos: geometría con contenidos 4, 6 y 12, n = 1, 2, 3; giro con k = 1/2, 3/2 y 5/2.

## 2. Los cinco puntos del encargo

### 2.1 ¿Obliga la gravedad a llevar la pareja del gravitón? (R15083) **Sí, su familia**

O debe contener ∂X⁺∂̄X⁺V con V · U → identidad. V es un descendiente de nivel m de la conjugada de U. Pesos: 2 + A + m = 6 − 3A, luego **A = 1 − m/4**. Cambiar entre sí dos mitades iguales da (−1)^m: m par.

| m | A | La unión lleva |
|---:|---:|---|
| 0 | 1 | la pareja, sola |
| 2 | 1/2 | la pareja con dos niveles |

*Contraejemplo a «solo la pareja», con cuerdas sin masa:* la unión del 6 + 6 (R15025).

### 2.2 ¿Un solo canal? (R15084) **Sí si A = 1**

Por 1.2, paso 6, S es local. El tirón sobre el propio gravitón da 2 = Σ q²/nivel ≤ 2A = 2. Hay igualdad: U es una fase pura, y las fases se juntan de una sola manera. Si A = 1/2, no lo demuestro. *Con la sección 1 ya no hace falta en ningún caso.*

### 2.3 El desacuerdo sobre la luz en 18 + 6 (R15085) **Tiene razón core-lightspin**

La gravedad lee u + v, con el gravitón repartido en (3/2, 1/2).

| Reparto (18, 6) | La gravedad lee | Si cada mitad fuera 1 + 1 | ¿Pasa? |
|---|---:|---:|---|
| (1/2, 1/2) | 1 | 4/3 | sí |
| (1, 0) | 1 | 2/3 | sí |
| (3/2, −1/2) | 1 | 0 | sí |
| (0, 1) | 1 | 2 | no: no cabe en el lado de 6 |

core-review15 suponía que cada mitad del gravitón gira 1. *Con esa frase el reparto igual sale; pero la frase es falsa en 18 + 6,* porque lo que gira y lo que lee la gravedad no coincidirían. En el lazo de 2.6 hay 27 fotones del primer tipo y uno del tercero.

### 2.4 La regla de paridad R15026 (R15086) **Deducida con hipótesis; no quita 6 + 6**

1. Dos uniones a distancia δ. Por lado: ρ″ vale ±δ, y cada vértice trae (ρ″)^(−(a+b)/2); O · O trae δ^(h′ − 2b). Total: δ^(h′ − 3b − a).
2. Mover una cuerda externa una vuelta cambia δ en −δ. *El resultado no puede cambiar:* el orden de dos uniones lejanas depende del observador.
3. O es su propio conjugado, porque unir y partir son el mismo operador. Entonces aparece h′ = 0.

Luego (a + 3b)_izq − (a + 3b)_der es par. Vale 0, −4 y 0 en las conocidas, 2 en 18 + 6, y 0 o ±6 en 6 + 6. **6 + 6 pasa.** *Utilidad:* con A = 1 deja solo 12 + 12 y 18 + 6 sin usar un lazo.

### 2.5 Lectura hostil de core-onecharge (R15087, R15088)

**A. ¿Aguanta?** *Sí, con hipótesis.* Rehecho antes de leerlo y con otra suma: no helicidad a helicidad, sino el total de cada nivel.

| Pregunta | Respuesta |
|---|---|
| Normas en gravitón + gravitón | 10, 6 y 70 (la tercera, sin giro): solución única |
| Norma en gravitón + W | 1. **6 ≠ 1, confirmado** |
| ¿Lista de piezas completa? | sí, con la paridad de 2.4. Rehíce por pesos y ceros en los extremos las piezas con ∂X en los dos lados, con una y sin ninguna. *Repasado a mano* |
| ¿Tirón igual de todo giro? | relatividad más gravedad, extrapoladas a cuerdas pesadas. **No es una premisa nueva sobre la cuerda** |
| «Como son campos locales, I = S» | *hueco:* no descarta un campo (h, 1 − h). Se cierra con el paso 6 de 1.2 |
| ¿Existe siempre W? | **no.** El gravitón solo no lo da: una teoría puede llevar W pegado a otro campo. Hace falta el lazo completo |

**B. ¿Quita ese choque a 6 + 6?** *No lo sé.* La unión lleva allí dos niveles extra con números libres, y no he hecho la cuenta. **No hace falta:** 6 + 6 cae por la sección 1, nivel 5/2 contra 3/2 permitido. *Tampoco se contradicen los informes:* «σ = 2 × coste» se deduce con A = 1. Con A = 1/2 los dos niveles dejan sitio al segundo campo.

**C. Controles.**

| Pareja | Resultado |
|---|---|
| 24 + 24, 24 + 12: lado de 24 | la suma no depende de x **solo si el contenido es 24**, con las dos polarizaciones |
| 12 + 12, y el lado de 12 | norma 6 en los dos choques |

*Que el choque encuentre el 24 por sí mismo es el mejor control del método.*

### 2.6 Corrección a core-loop12: 18 + 6 tiene un lazo con un solo gravitón (R15089)

R15008 daba 12 gravitones o más al lazo con E₇. Usaba giros ±1 por lado. Con (3/2, 1/2), S = q/2 bajo E₇ ⊃ E₆ × U(1):

| Giro | 2 | 3/2 | 1 | 1/2 | 0 |
|---|---:|---:|---:|---:|---:|
| Cuántos, sin masa | **1** | 2 | 28 | 110 | 166 |

- 224 bosones y 224 fermiones. Los niveles 1 y 2 llenan grupos de giro completos.
- Es el recuento de una gravedad con dos supersimetrías, 27 grupos de fuerza y 28 de materia. Un modelo «mágico octoniónico» se estudia en arXiv:0712.2976; *no he comprobado que sea el mismo contenido.*
- **Consecuencia:** lazo, taquiones y grupos completos no quitan 18 + 6. *Lo hacen los choques.* Es también el contraejemplo mínimo que conozco a «el espectro basta» con un solo gravitón.

## 3. Veredicto: la premisa 3 contra su recambio (R15090)

| | Premisa 3 de core-law | Recambio: P2, P3 y P5 |
|---|---|---|
| Impone | la misma superficie para *todos* los observadores; giro propio local, también hacia el tiempo; reglas de peso 2 como mucho, para el paso 1 | *un* observador rápido, unión en un punto, y el tirón de la gravedad en cuerdas pesadas |
| ¿Medido? | no | el tirón, sí en 4D; se extrapola. Lo demás, no |
| Explica 24 y 12 | sí | sí |
| Explica por qué el giro es local | no, lo pone | **sí** |
| D = 8 | sí | **no por sí solo.** core-d8join (c64711ef, propuesto) dice que con lados 24 + 12 basta un observador; con 12 + 12 pide una frase más. *No lo he revisado* |
| Lectores | varios, y Astra | ninguno |

**Lista completa de hipótesis del paso 1 por choques:** P1 a P5. *Ya no hacen falta:* un lazo, bosón o fermión, color, luz, W, la pareja del gravitón, un solo canal, «el punto no sabe las longitudes», energía por trozos como frase aparte, ni las reglas de superficie.

**¿Cambiar core-law?** *De acuerdo con core-lightspin en no cambiarla hoy,* por dos razones: nadie ha leído la sección 1, y tampoco core-d8join, del que dependería D = 8. *En desacuerdo con dejarla para siempre:* si la sección 1 aguanta, la premisa 3 deja de sostener el 24 y el 12. *Si aguanta además core-d8join, podría salir de la ley.* Mientras tanto propongo una línea al lado, con la etiqueta «sin segundo lector».

**Regla de cierre.** Se pedía que lo que quede sean hechos de gravedad y relatividad en los choques. *P5 lo es. P2 y P3 no:* dicen qué es una cuerda que se une en un punto, y la ley ya impone algo así en sus premisas 1 y 2. Lo cierro como «alternativa con cinco hipótesis», pendiente de lector.

## 4. Impuesto, observado, deducido

- **Impuesto:** P1 a P4.
- **Observado, extrapolado:** P5.
- **Deducido:** S local y partido por lados; densidad del empujón, salvo que R pueda mezclar lados; c = 24a; 2a + k + κ = 2; la lista.
- **No sale:** D = 4, 1/6, los primos 2 y 3, D = 8.

## 5. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [arXiv:1406.6987](https://arxiv.org/abs/1406.6987), resumen | a orden árbol, la invariancia fija el tirón blando del gravitón y los dos órdenes siguientes, en D dimensiones |
| [arXiv:1404.4091](https://arxiv.org/abs/1404.4091), resumen | el orden siguiente al dominante viene de conservar el giro total |
| [arXiv:1610.03481](https://arxiv.org/abs/1610.03481), resumen | comprobado en supercuerdas con estados *sin masa* |
| [arXiv:0712.2976](https://arxiv.org/abs/0712.2976), resumen | hay un modelo octoniónico «mágico» con lectura de cuerda |

*Solo resúmenes.* Que el tirón del giro sea igual en partículas *pesadas* de cualquier giro lo uso por conservación del giro total; no he abierto una fuente que lo escriba para tres cuerpos.

## 6. Límites

1. Un autor. La sección 1 no tiene segunda derivación.
2. Orden más bajo, tres cuerdas, D ≥ 4. Es condición necesaria: no prueba que nada cierre.
3. El programa comprueba el cambio de coordenadas, los trozos del cierre, las normas de los choques, los exponentes y el lazo. *No comprueba los pasos 3, 5, 6, 7 y 8 de 1.2.*
4. El lazo con E₇, hasta el nivel 2.
5. Ejecutado: `core_partner.py` y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

- **R15080** (heuristic): The first-order pull of a short graviton (small nonzero p+) on heavy strings, with a pointlike joining, gives own spin as a sum of one local current per side; no boson-or-fermion rule, loop or surface symmetry for moving observers is used
- **R15081** (heuristic): The same pull gives the own part of the boost as the zero mode of local operators whose oscillator part is (own spin + neutral current) x alpha on each side, so the locality imposed in R14460 is deduced for the part its proof uses
- **R15082** (heuristic): Step 1 from gravity alone: with R15080 and R15081, c = 24a and 2a + k + kappa = 2 on each side, and the graviton leaves (24, 1) and (12, 1/2); 18 + 6, 6 + 6 and the cost 1/3 string fall without loop, colour or light
- **R15083** (symbolic, with hypotheses): With both costs below 1 the joining must carry the conjugate family of the graviton at level m = 4 - 4A, and exchange of equal halves makes m even: A = 1 with the partner alone, or A = 1/2 with two extra levels
- **R15084** (symbolic, with hypotheses): With A = 1 the graviton is a pure phase, so its halves fuse in one channel; not shown for A = 1/2
- **R15085** (symbolic): In 18 + 6 the graviton is (3/2, 1/2) and light may share its spin as (1/2, 1/2), (1, 0) or (3/2, -1/2); equal sharing follows only from the false premise that each half of the graviton turns by 1
- **R15086** (symbolic, with hypotheses): Exchange of two joinings makes (a + 3b)_L - (a + 3b)_R even if the joining is its own conjugate and far joinings commute; 18 + 6 and 6 + 6 both pass
- **R15087** (symbolic): Second derivation of R15042 to R15045 by total norms: 10, 6 and 70 for two gravitons, 1 for graviton and W; W needs a complete loop and is not given by the graviton alone
- **R15088** (symbolic): Control: two gravitons into the first massive level on a side without joining operator give a direction-independent total only for content 24
- **R15089** (symbolic; exact up to level 2): The E7 x E7 loop of 18 + 6 has one graviton when its halves turn by 3/2 and 1/2: massless helicities 1, 2, 28, 110, 166 and complete massive spin groups; the "at least 12 gravitons" of R15008 is wrong for this reading
- **R15090** (heuristic): VERDICT: for step 1 premise 3 can be replaced by one light-front observer, a pointlike joining and the universal pull of gravity on heavy strings, pending a hostile reader; in core-law D = 8 still uses premise 3

Dependencias: R15081 de R15080; R15082 de R15080, R15081, R14460 y R14464; R15083 de R14940; R15084 de R15080 y R15083; R15085 de R15020; R15087 de R15043 y R15044; R15090 de R15082 y R14782. Libres: R15091 a R15099.

**Enmiendas propuestas**

- **R15008:** quitar «at least 12 gravitons»; ver R15089.
- **R15041:** añadir «el gravitón solo no da W».
- **R15046:** ya no necesita lazo ni color si R15082 aguanta.
- **R15064:** «equal sharing is an output» solo si cada mitad del gravitón gira 1; ver R15085.
- **R14625:** «vacío» vale con q⁺ = 0. **R14467 y R14525:** «ver R15081, sin segundo lector».
- **R14884:** sigue en conjetura; la vía buena es R15082.

## 8. Siguiente paso

Un lector hostil, otro modelo si se puede, de 1.2, pasos 3 a 8. *Una sola pregunta:* ¿queda algún término con una α, a primer orden, que no sea el giro propio ni una fase? Si lo hay, el paso 9 cae y la premisa 3 se queda.

**Mapa:** ninguna cuerda cambia de estado.

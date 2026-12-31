**Decisión en 4D que cambia: el 24 y el 12, y con ellos los topes 26 y 10, pueden apoyarse en cómo tira la gravedad de las cuerdas pesadas. La premisa 3 puede salir del paso 1, si se acepta que las cuerdas se unen en un punto.**

- **Eslabón de la ley:** el paso 1 y la premisa 3 de core-law.
- **Impuesto:** P1 a P5 de core-partner, más una frase que faltaba: *la gravedad no lee un segundo «giro» conservado* (2.2).
- **Deducido:** giro y empujón repartidos por lados; 24 × coste; solo 24 y 12.
- **Seguir o cerrar:** los puntos 1 a 4 aguantan, con hipótesis. Se puede preparar el cambio coordinado de core-law. No lo hago yo.

# core-review18: lectura hostil del paso 1 por la gravedad

> **Nota del 31 de diciembre de 2026, integración 96.** La ley en vigor es ya la cuarta edición, [core-law](core-law.md) (R15200); la tercera está entera en [core-law3](core-law3.md). Las 69 son columnas de una tabla de prueba, no una lista completa (R15507); la prueba general es R15502, a mano. R15180 baja a heurístico.

> **Nota del 31 de diciembre de 2026, integración 95.** **Astra ha leído la sección 2:** los 69 son columnas de una tabla de prueba, no operadores independientes ni un teorema de que no falte ninguno. Lo que pide escribir está en la nota de [core-law4](core-law4.md). «6 + 6 sigue vivo sin la unión en un punto» vale a tres cuerdas; con cuatro cae, con hipótesis (R15363).

> **Nota del 31 de diciembre de 2026, integración 94.** Registrado como R15180 a R15187. Programa repetido, misma salida. *Mismo modelo que el autor: no es una revisión de fuera.* **P5′ ya se deduce, con hipótesis** ([core-lasttwo](core-lasttwo.md), R15241). «P3 pide más que 2a» sigue siendo cierto, y está ya en 2b y 2c de core-law (R15244).

## Una página para el propietario

**La pregunta.** core-partner dice que la gravedad, al tirar de cuerdas *pesadas*, solo deja lados de 24 y de 12. ¿Es verdad?

**Respuesta.** *Aguanta, con hipótesis.* He rehecho la cuenta antes de leerla y he buscado cómo romperla. No he podido.

**Paso 1. El hueco más probable.** Una cuerda tiene dos lados y la gravedad solo ve la suma de los dos giros. ¿Cómo se sabe algo de cada lado? *No lo dice la gravedad. Lo dice la superficie.* Si la cuerda corta toca en un punto, lo que lee el giro vive en ese punto, y lo que vive en un punto con ese peso va por un solo lado.

**Paso 2. ¿Se cuela algún término raro?** He hecho la lista completa por ordenador: 69 posibles. Quedan cuatro, dos por lado: *el giro* (o una fase) y una parte que no estorba. Un término mezclado entre lados tiraría de la cuerda también cuando la gravedad no debe.

**Paso 3. ¿Por qué el giro 2 no es 3/2 + 1/2?** La suma sería buena, y la gravedad no protesta. Lo prohíbe el empujón de las cuerdas pesadas. En cada lado:

> giro² ≤ 4 × coste × (1 − coste)

Con coste 1/2 sale 4 × 1/2 × 1/2 = 1. *Es el máximo:* ningún lado de coste menor que 1 pasa de 1. Luego 2 = 1 + 1.

**Paso 4. La prueba en una cuerda concreta.** Tomo el primer nivel pesado y comparo dos cuentas que deben ser iguales.

| Lado | Sale | La relatividad pide | |
|---|---:|---:|---|
| 24 | 0 | 0 | pasa |
| 12 | 2 | 2 | pasa |
| 6, junto a 6 | 3 | 2 | **falla** |
| 18, junto a 6 | 3 | 2 | **falla** |

**¿Es trampa?** *En parte se cambia una premisa por otra.* «Un solo observador rápido» pide menos que la premisa 3. Pero hace falta además «las cuerdas se unen en un punto», y juntas devuelven lo que la premisa 3 ponía a mano. *Se gana una explicación, no una ley gratis.*

**Lo que no dice.** No explica el 4 ni el 1/6.

**Confianza:** *la lista y la tabla, por código exacto; el resto, a mano. Mismo modelo que el autor: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15180 a R15187, propuestas. Programa: [core_review18.py](../scripts/core_review18.py), un segundo, fracciones exactas; salida: [core_review18.txt](../data/core_review18.txt). Leído sin fusionar: core-partner (2048403e), core-loop12 (49b085df). *Orden:* mi deducción de la cota, del reparto por lados y de los términos mezclados es anterior a abrir los dos textos de core-partner; antes solo conocía el encargo, el resumen de PRIORITY y core-law. No la guardé en un commit aparte.

**Notación** de core-partner: a = coste, c = contenido, k = nivel del giro propio, κ = nivel de una corriente neutra, + = dirección de giro del gravitón, p⁺ = momento de la cuerda pesada en esa dirección, μ = −p⁺p⁻ = M²/2.

## 1. Veredicto

| Punto | Veredicto |
|---|---|
| 1. Operadores con una α | **aguanta.** Lista finita; solo giro propio o fase |
| 2. Tirón de primer orden, y lado a lado | **aguanta con hipótesis.** La gravedad ve la suma; separa la superficie. Falta escribir P5′ |
| 3. Cierre, y 2 = 1 + 1 | **aguanta con hipótesis.** Lo prohíben el cierre *y* las normas positivas, juntos |
| 4. Controles | **aguanta.** 24 y 12 pasan; 6 + 6 falla en el primer nivel pesado |
| 5. P2 frente a la premisa 3 | P2 sola, **más débil.** P2 + P3 + P5 dan la premisa 3 en el cono de luz |

## 2. Punto por punto

### 2.1 La lista de operadores (R15180)

**El criterio que decide.** Con q transversal 0 y q⁻ = 0, el tirón a primer orden es (ε·p) × algo. *Si se quita ε·p = p⁺, no queda nada.* Luego un operador no puede tener elementos sin p⁺ delante. Esto es más fuerte que mirar solo los que llevan (p⁺)².

El programa toma todos los productos de ∂ᵐX^±, ∂̄ᵐX^± y un campo interior Φ cualquiera, del lado izquierdo, del derecho o de los dos, con giro total +2. Impone cero en las potencias de p⁺ prohibidas, permitiendo cancelaciones entre operadores.

| Orden | Peso total | Operadores | Quedan |
|---|---:|---:|---|
| 0 | 2 | 18 | ∂X⁺∂̄X⁺ |
| 1 | 3 | 69 | ∂X⁺∂̄X⁺K, con K corriente neutra izquierda o derecha; ∂̄X⁺R izquierdo; ∂X⁺R̄ derecho |

*Aparte quedan derivadas totales, que no hacen nada.* Lo que cae, y por qué:

- **∂̄X⁺∂X⁻C⁺⁺**, una α que no es giro ni fase. Da p⁺p⁻C₀ = −μC₀, sin p⁺, y μ cuenta también las vibraciones del otro lado: nada lo cancela. Era el candidato más serio.
- **∂X⁺∂X⁺K**, velocidades en un solo lado: deja α⁺α⁺K sin p⁺.
- **∂X⁺∂̄X⁺K con K repartida (h, 1 − h):** deja α⁺ᾱ⁺K sin p⁺. *Cae sin usar las Lₙ interiores,* que era el argumento de core-partner; los dos valen.
- **∂̄X⁺R con R de los dos lados:** deja ᾱ⁺R sin p⁺.

**Corrección a core-partner, a favor.** Paso 8 de 1.2 decía que R puede mezclar los dos lados. *No puede.* El empujón entero va por lados.

**¿Queda sitio para la fase?** Sí: K₀ = giro propio + fase. La fase en (p⁺)² se quita redefiniendo los estados con p⁺, y deja κ ≥ 0. Con el gravitón, κ = 0.

**La parte geométrica** no trae términos sin p⁺: los dos que salen, (1/n)p⁺p⁻(α⁺₋ₙα⁺ₙ − α⁺₋ₙα⁺ₙ), se restan. *A mano.*

**Más de dos direcciones transversales.** Aparece también ∂X^m con giro propio S^{+m}: es giro. Una parte simétrica Φ^{(+m)} cae porque la suma de modos cero tiene que ser S^{+m}, antisimétrica. *A mano; el programa usa un solo plano.*

**Otros pesos.** Un W de peso total distinto de 2 o 3 da otra potencia de la longitud. O sus elementos son cero o rompe P5. No hace falta concluir W = 0, como decía el paso 3: *basta con que no se vea a tres cuerdas.*

### 2.2 ¿Está forzado el tirón del giro? (R15181, R15182)

**a. Tres cuerdas.** Un acoplo que no cambia con ε → ε + q se escribe con (ε·p) y F = ε∧q. A orden q⁰ hay (ε·p)²; a orden q¹, (ε·p) F·T; el tensor de Riemann es F·F, *orden q².* Tamaño finito, φR² y R³ quedan fuera del primer orden. *Un término sin ε·p no existe.* Pero T no queda fijado: con tres cuerdas, F·T pasa solo.

**b. Lo que fija T.** Con más cuerdas, ε → ε + q exige que Σ q·T sea cero en todo choque. J lo cumple. Si T = J + T′, entonces T′ es *otra carga con dos índices que se conserva.* core-partner lo suponía sin decirlo («J no mezcla familias», su ataque 1). Lo escribo:

> **P5′.** *La única carga conservada que gira como un tensor antisimétrico es el giro total.*

- *Contraejemplo formal mínimo si se quita P5′:* dos cuerdas pesadas de igual masa con un T′ que pasa de una a otra. Tres cuerdas no lo ven; cuatro sí.
- *No es una premisa de la cuerda:* es lo esperado de choques relativistas con fuerza finita y un número finito de partículas por debajo de cada masa. **No he abierto una prueba.**

**c. ¿Ve la gravedad cada lado? No, solo la suma.** Si un giro propio t pasa de un lado al otro, (S_izq + t, S_der − t), el gravitón tira igual. *Quien ve la diferencia S − S̄ es la otra pareja del gravitón, el campo B* (arXiv:1706.02961), y core-partner no lo usa.

**d. ¿De dónde sale entonces el reparto?** De la superficie:

1. S = K₀, modo cero de un campo *local* de peso total 1. Lo dan P2 y P3.
2. Por 2.1, K no puede ser (h, 1 − h) con las dos partes. Es una corriente izquierda más una derecha.
3. El reparto es único: si C izquierda y −C derecha suman cero, C conmuta con todo y es un número. Un tensor que es un número es cero; en D = 4, a lo sumo una fase.

*El operador mezclado que pedía el encargo es K(h, 1 − h). No sobrevive.* **Pero la gravedad sola no da lados:** una partícula puntual cumple P5 y no tiene ninguno.

**e. Una cita que parecía en contra.** arXiv:1512.00803 dice que φR² cambia el tirón «even the leading term» en la cuerda bosónica. Con el gravitón blando dentro de φR² la cuenta es F·F, orden q², que dividido por p·q da un orden *después* del que usamos. arXiv:1604.03355 encuentra la corrección justo ahí. *Interpreto que la frase trata el dilatón y el gravitón juntos; no lo he podido confirmar.* arXiv:1406.6574 deja un número libre por partícula en D dimensiones, pero en un término con (p·q)² debajo: a orden árbol solo cabe p·q.

### 2.3 El cierre y 2 = 1 + 1 (R15183, R15184)

**La cuenta.** Entre α¹₋ₙu y α²₋ₙu, con lo mismo al otro lado:

    (c/12 + k + κ − 2) n³ − (c/12 − 2a) n = 0,  luego  c = 24a  y  2a + k + κ = 2

- *R no entra:* no lleva α, y no puede cambiar α² por α¹ a momento transversal 0.
- *El otro lado no entra:* izquierda y derecha conmutan y ⟨α¹u|α²u⟩ = 0.
- a de cada lado tiene sentido porque L₀ − a_izq = L̄₀ − a_der.

**¿Se usan normas positivas en el interior? Sí, en dos sitios:** κ ≥ 0, y «giro s pesa al menos s²/2k». *El cierre en sí no las usa.*

**Qué prohíbe cada reparto.**

| Reparto | La gravedad, por la suma | Normas positivas solas | Cierre y normas |
|---|---|---|---|
| 1 + 1 | sí | sí | **sí**, con a = 1/2 o 1 en cada lado |
| 3/2 + 1/2 | sí | sí, con k = 3/2 en el lado de 18 | **no** |
| 2 + 0 | sí | sí, con k ≥ 2/a | **no** |

- *Coste menor que 1:* s² ≤ 2ak ≤ 4a(1 − a) ≤ 1.
- *Coste 1:* k = 0. El giro sale de una α, que cuesta 1 y gira 1. No hay 3/2.
- *Coste mayor que 1:* pediría k + κ negativo. No existe.
- **Exacto para 18:** el cierre deja k ≤ 1/2. Un giro 3/2 con ese nivel pesa 9/4, y la mitad del gravitón pesa 3/4. *El resto tendría que pesar −3/2.* Sin normas positivas, 3/2 + 1/2 volvería a estar abierto.

### 2.4 El 6 + 6 en una cuerda pesada (R15185)

Un lado del 6 + 6 de core-loop12: X¹, X², p₁, p₂ y dos círculos libres; S = √2 p₁ + p₂/√2, k = 5/2, coste 1/4.

**La cuerda:** α¹₋₁u por la izquierda, con u la mitad del gravitón, y ᾱ⁺₋₁ū por la derecha. Las dos mitades están un nivel por encima del suelo: *está en el espectro, en el primer nivel pesado.*

| Lado | n | [empujón¹, empujón²] | 2(L₀ − a) × giro | Diferencia |
|---|---:|---:|---:|---:|
| 24 | 1 / 2 | 0 / 4 | 0 / 4 | **0 / 0** |
| 12 | 1 / 2 | 2 / 8 | 2 / 8 | **0 / 0** |
| 6 de 6 + 6 | 1 / 2 | 3 / 16 | 2 / 8 | **1 / 8** |
| 6 de 6 + 6, con κ = 1 | 1 / 2 | 4 / 24 | 2 / 8 | **2 / 16** |
| 18 de 18 + 6 | 1 / 2 | 3 / 16 | 2 / 8 | **1 / 8** |

- La diferencia es (1 + κ)n³: *una corriente neutra solo la empeora.*
- **Nivel:** sin masa no se ve, porque no hay α. Se ve en el *primer* nivel pesado.
- *El espectro no lo nota:* ese nivel llena grupos de giro completos (R15005). Lo que no existe es un empujón *repartido punto a punto*. **Sin P3, 6 + 6 sigue vivo.**
- Los controles 24 + 24, 24 + 12 y 12 + 12 son estos dos lados combinados, porque el otro lado no entra.

### 2.5 P2 y P3 frente a la premisa 3 (R15186)

- **P2 sola es más débil.** Pide un observador y girar el plano transversal. El 6 + 6 la cumple y no cumple la premisa 3.
- **P2 + P3 + P5 no son más débiles en lo que dan.** Devuelven S^{ij} y el empujón S^{i−} punto a punto en cada lado: *la premisa 3 en el cono de luz, para las vibraciones físicas.* Aquí se deduce, no se pone.
- **El precio es P3.** core-law ya dice «se tocan en puntos» (2a), pero con un gravitón de momento cero. P3 pide más: q⁺ pequeño *no nulo*, un operador de unión local y fijo. *Hay que decirlo al cambiar core-law; no está incluido en 2a.*
- No he probado la versión covariante. D = 8 no lo he mirado.

**Mi opinión.** El cambio merece la pena: el reparto del giro pasa de ser una frase a tener una causa. *No reduce lo impuesto a hechos de gravedad.* Es una alternativa mejor explicada, no gratis.

## 3. Impuesto y deducido

- **Impuesto:** P1 a P4; P5, observado en 4D y extrapolado; P5′; normas positivas en el interior.
- **Deducido:** reparto por lados del giro *y de todo el empujón*, c = 24a, 2a + k + κ = 2, la lista (24, 1) y (12, 1/2).
- **No sale:** D = 4, 1/6, D = 8.

## 4. Fuentes abiertas

| Fuente | Leído | Uso |
|---|---|---|
| [1406.6987](https://arxiv.org/abs/1406.6987) | resumen y ecuaciones del gravitón | el primer orden siguiente y la conservación del giro total; solo patas de masa cero |
| [1406.6574](https://arxiv.org/abs/1406.6574) | sección del gravitón | número libre por pata, con doble polo |
| [1512.00803](https://arxiv.org/abs/1512.00803) | introducción y secciones de acoplos | *patas pesadas:* mezclas entre familias, un orden después |
| [1706.02961](https://arxiv.org/abs/1706.02961) | resumen y teorema | el campo B lee S − S̄ |
| [1604.03355](https://arxiv.org/abs/1604.03355), [1502.05258](https://arxiv.org/abs/1502.05258), [1610.03481](https://arxiv.org/abs/1610.03481), [1404.4091](https://arxiv.org/abs/1404.4091) | resúmenes | contexto |

*1512.00803 llena parte del hueco que core-partner declaraba:* mira cuerdas pesadas, con ejemplos de cuatro cuerdas. No es una prueba para cualquier interior.

## 5. Límites

1. Misma línea y mismo modelo que el autor.
2. Orden más bajo, tres cuerdas, D ≥ 4. Condición necesaria.
3. La lista usa modos hasta 2, un plano transversal, y que los modos distintos de Φ son independientes. Para Φ de los dos lados uso además h̄ ≠ 0.
4. A mano: 2.1 (geometría, más direcciones), 2.2 y 2.5.
5. Los exponentes de la unión (Σ ε^(Δ−2)) los tomo de core-partner; no los he rehecho.
6. Ejecutado: `core_review18.py` y `ruff` sobre él. Ni pytest ni Lean.

## 6. Registro propuesto

- **R15180** (symbolic, modes up to 2, one transverse plane): Of the 69 local operators of total weight 3 for a short graviton of helicity +2, only (own spin or phase) x dX+ DX+ and one-sided pieces without oscillator survive when every matrix element must carry eps.p; mixed left-right operators and a spin-two current times alpha^- fall
- **R15181** (heuristic): At three strings the first-order pull is (eps.p) F.T with T free; Riemann and size terms start at second order; T = J needs that no second conserved antisymmetric tensor charge exists (P5')
- **R15182** (symbolic, with hypotheses): Gravity reads only the sum of the own spins of the two sides; the side-by-side split comes from the locality of the joining and is unique
- **R15183** (symbolic): Second derivation of R14460 on oscillator states: (c/12 + k + kappa - 2) n^3 = (c/12 - 2a) n, with nothing from the other side or from pieces without oscillator
- **R15184** (symbolic): The graviton spin 3/2 + 1/2 and 2 + 0 is forbidden by closure on heavy strings together with positive norms, not by either alone: s^2 <= 4a(1 - a)
- **R15185** (symbolic): The 6 + 6 string of R15005 fails at its first massive level: on alpha^1_-1 u the commutator of local boosts gives 3 against 2; the mismatch is (1 + kappa) n^3
- **R15186** (heuristic): One light-front observer is weaker than premise 3 of core-law, but with pointlike joining at small nonzero q+ and the universal pull it returns the light-cone form of premise 3
- **R15187** (heuristic): VERDICT: R15080 to R15082 hold with hypotheses P1 to P5 and P5'; second reader of the same line, not an outside review

Dependencias: R15180 de R15080; R15182 de R15180 y R15181; R15184 de R15183; R15185 de R15183 y R15005; R15187 de R15180 a R15186. Libres: R15188 a R15199.

**Correcciones propuestas**

- **R15081:** quitar «R puede mezclar los dos lados»; ver R15180.
- **R15082:** añadir a las hipótesis P5′ y «normas positivas en el interior». Donde dice «from gravity alone», poner «from gravity and a pointlike joining».
- **R15090:** «P3 pide más que 2a de core-law».
- **core-partner, 1.2, paso 3:** «W = 0» sobra; basta con que no se vea.

## 7. Siguiente paso

Preparar el cambio de core-law con P3 y P5′ escritas a la vista, *después* de que Astra mire dos cosas: la lista de 2.1 y P5′. Una sola pregunta abierta: *¿hay una prueba de P5′ que valga con infinitas partículas pesadas?*

**Mapa:** ninguna cuerda cambia de estado.

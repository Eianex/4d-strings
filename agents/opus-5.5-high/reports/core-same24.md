**Decisión en 4D que cambia: la unión de gravedad, color y fuerza débil no se usa como prueba de la ley. La pista de que las tres se juntan sin añadir nada no aguanta la cuenta a dos lazos.**

- **Eslabón de la ley que decide:** cómo salen la gravedad y las fuerzas de las mismas 24 vibraciones de la izquierda.
- **Impuesto:** cuerda cerrada que interactúa débilmente; fuerzas en el lado izquierdo; color y débil con el mismo número de copias (niveles iguales).
- **Deducido:** una relación exacta a nivel árbol, g² · k = 32πG/α′. No usa supersimetría.
- **Seguir o cerrar: se cierra.** El desajuste (1,34 ± 0,06) se puede tapar con correcciones de la cuerda que no sabemos acotar. No distingue la ley de una casualidad.

# core-same24: ¿vienen la gravedad y las fuerzas de las mismas 24 vibraciones?

> **Nota del 30 de diciembre de 2026, integración 87.** Registrado como R14120 a R14128. La relación ya estaba en R12540 por otro camino. Programa repetido, misma salida. *Aviso:* en la tabla de la sección 3, los tamaños para la hipercarga dicen 156, 55 y 19; la salida guardada da 146, 51 y 18. El veredicto no cambia: con δb = 1 o 3 pasan del techo de 47.

## Para el propietario

**La idea.** Una cuerda cerrada tiene 24 vibraciones a la izquierda: 24 = 2 + 22. Si vibra una de las 2 del espacio, es un gravitón. Si vibra una de las 22 internas, es un portador de fuerza. *El lado derecho es el mismo en los dos casos.*

1. **Una sola cuerda, una sola intensidad.** Gravedad y fuerzas no se pueden elegir por separado. Medida la gravedad, la intensidad fija la masa de la cuerda.
2. **La gravedad crece con la energía muy deprisa; las otras, despacio.** Se cruzan una vez, hacia 2,7 · 10¹⁷ GeV.
3. **En ese punto, las líneas de color y débil deberían pasar por el mismo sitio.** Miro 1 ÷ intensidad.

| | 1 ÷ intensidad en el cruce con la gravedad |
|---|---:|
| Débil | 47,3 |
| Color | 48,6 |
| Hipercarga, con el factor habitual 5/3 | 35,6 |

![Las cuatro líneas](core-same24.png)

**Lo que sale.** Color y débil quedan cerca, pero no se tocan: faltan 1,34, con un error de 0,06. La primera cuenta daba 0,6 porque era más tosca. *La hipercarga falla por mucho: 11,7.*

**¿Es una señal?** No se puede saber. Si el cruce de color y débil cayera en cualquier sitio entre 10³ y 10¹⁹ GeV, caería así de cerca *una vez de cada ocho*. Eso es una casualidad corriente.

**Lo que sí queda en pie.** Con solo las partículas conocidas y una cuerda de tamaño normal por dentro, no se juntan. Tiene que haber algo más: materia nueva, o un interior más grande.

**Tres salidas para la hipercarga, con su precio.**

| Salida | Precio | ¿Qué se vería? |
|---|---|---|
| Un factor de 1,22 a 1,26 en vez de 5/3 | Existen fracciones de carga sueltas, a alguna masa. Color y débil aún necesitan otra pareja de quarks, hacia 10¹² GeV | Una partícula con una fracción de la carga del electrón |
| Materia nueva y 5/3 | Cuatro parejas de quarks como mínimo: dos Q y dos d | Quarks pesados, entre el LHC y mucho más arriba: la cuenta fija su media, no cada uno |
| Corrección de la propia cuerda | Unas diez veces más grande que para el color. Pide un plano interior muy ancho | Nada directo |

**¿Cuál prefiere la ley? Ninguna.** La ley dice que hay una intensidad común. No dice cuánto vale el factor de la hipercarga.

**¿Prueba el paso a 4 dimensiones, o el 2 × 3?** No. Prueba *una cuerda cerrada que interactúa débilmente*. La relación vale igual en 10 dimensiones y con cualquier giro. Solo los números usan que vivimos en 4.

**Confianza.** *Relación: conocida, y rehecha a mano. Números: comprobados con código, un autor. Tema publicado desde 1997: aquí no hay nada nuevo.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14120 a R14128, solo propuestas. Un autor, sin revisar. Programa: [core_same24.py](../scripts/core_same24.py), unos veinte segundos. Salida: [core_same24.txt](../data/core_same24.txt).

## 1. Lo que ya estaba resuelto

**En esta línea.**

- R12228 y R12229: a un lazo las tres 1/α difieren en 12,4 con lo conocido. El factor de la hipercarga pedido es 1,25.
- [no-partners.md](no-partners.md): a dos lazos, factor entre 1,23 y 1,25, y color y débil **no** coinciden por 1,6. Allí la escala era 4,7 · 10¹⁷ GeV; aquí, 2,7 · 10¹⁷. Eso explica casi toda la diferencia con mi 1,34.
- R12942: las correcciones de cuerda calculadas en el punto simétrico son 0,03 en M1 y 0,18 en M56, por unidad de nivel.
- `core-weakall` (R13240 a R13246): si la cuerda es fuerte por dentro, la relación con G no se sostiene en esta forma.
- `core-levels`: con toda carga entera, k_Y = 4N − k₂ − 4k₃/3.

**En la literatura, abierto.**

| Fuente | Qué dice |
|---|---|
| Cho y Hagiwara, [hep-ph/9709279](https://arxiv.org/abs/hep-ph/9709279) (1997) | Esta misma pregunta, a dos lazos: el cruce está como mucho hacia 4 · 10¹⁶ GeV, por debajo de la cuerda, y k_Y ≈ 1,33 a 1,35 en ese cruce |
| Barger, Jiang, Langacker y Li, [hep-ph/0503226](https://arxiv.org/abs/hep-ph/0503226) y [hep-ph/0612206](https://arxiv.org/abs/hep-ph/0612206) | Modelo Estándar con otra normalización de la hipercarga, y materia extra hasta la escala de la cuerda |
| Emmanuel-Costa y González Felipe, [hep-ph/0606012](https://arxiv.org/abs/hep-ph/0606012) | Señalan el casi encuentro a 10¹⁷ GeV a un lazo, y que a dos lazos baja. Una pareja u o d hacia 7 · 10¹² GeV lo arregla con k_Y de 1,20 a 1,25 |
| Dienes, Faraggi y March-Russell, [hep-th/9510223](https://arxiv.org/abs/hep-th/9510223) | Sin fracciones de carga, k_Y ≥ 5/3 a nivel 1. Existen casos aislados por debajo de 5/3 |

## 2. Por qué comparten intensidad (R14120)

**La derivación, en cinco pasos.** Todo es física clásica del campo de la cuerda.

1. *Un círculo de radio R.* El momento a lo largo del círculo vale n/R y se ve como una carga. Su fuerza sale de la gravedad: carga² = 16πG · (n/R)².
2. *La cuerda también se enrolla*, w veces. Cambiar momento por vuelta no cambia la teoría: carga² = 16πG · (wR/α′)².
3. *Sumo y separo los lados*, con p = n/R ± wR/α′: carga² = 8πG · (p² izquierda + p² derecha). **La izquierda sola tiene su propia fuerza, y la G es la misma.**
4. *Fijo la unidad.* En R² = α′, el estado n = w = 1 es un portador de fuerza. Su p izquierda al cuadrado es 4/α′ y su p derecha es 0. Lleva carga 1 de un SU(2) a nivel 1.
5. Luego g² = 8πG · 4/α′ = **32πG/α′**. Con k copias iguales la carga se reparte: g² · k = 32πG/α′.

Las 22 direcciones internas de la izquierda se pueden girar entre sí en el toro. Por eso la cuenta de una vale para todas. En una cuerda con giro, la constante es la misma, porque el producto de dos corrientes en el árbol no ve el giro.

**Fuente con la misma constante:** Kiritsis, Kounnas, Petropoulos y Rizos, [hep-th/9605011](https://arxiv.org/abs/hep-th/9605011), nota al pie: M_s = g ÷ √(32πG). *Aviso de convenios:* [Dienes](https://arxiv.org/abs/hep-th/9602045) y [Kaplunovsky](https://arxiv.org/abs/hep-th/9205070) escriben 8πG/α′. Es otro α′; la escala física en GeV es la misma.

**¿Qué pasos usan supersimetría? Ninguno.** El lado derecho solo pone la dirección del campo. Tampoco usan D = 4: con la G de cada dimensión, la relación es la misma.

**A un lazo, sin supersimetría.** Kaplunovsky dice que su fórmula vale para todo modelo heterótico de 4 dimensiones sin taquiones, *supersimétrico o no*. La escala es

        M_s = 5,27 · 10¹⁷ GeV · g      16π²/g_a² = k_a · 16π²/g² + b_a · ln(M_s²/μ²) + Δ_a

en el esquema DR. Lo que cambia sin supersimetría:

- Δ_a recibe contribuciones de toda la torre de estados. Aun así, en una clase con supersimetría rota de forma espontánea, las *diferencias* siguen una fórmula común ([arXiv:1407.8023](https://arxiv.org/abs/1407.8023)).
- G puede recibir una corrección. En esa misma clase no depende de los tamaños ([arXiv:1611.10323](https://arxiv.org/abs/1611.10323)).
- La intensidad misma se mueve, porque el vacío no está quieto a un lazo. *Este hueco es de toda cuerda sin supersimetría.*

**Por qué G no estropea la cuenta.** Un cambio común de 5 unidades en 1/α mueve la escala un 5 % y el desajuste solo 0,03. *Todo depende de una única incógnita: Δ del color menos Δ de la débil.*

## 3. Los números (R14121 a R14123)

Dos lazos en las fuerzas. Arranque en la masa del top con las fórmulas de [arXiv:1307.3536](https://arxiv.org/abs/1307.3536). Datos: α₃ = 0,1180 ± 0,0009; m_top = 172,60 ± 0,6 GeV, con el error de definición; m_W = 80,3625 ± 0,008 GeV.

| | Un lazo | Dos lazos |
|---|---:|---:|
| Escala de la cuerda (GeV) | 2,7 · 10¹⁷ | 2,7 · 10¹⁷ |
| 1/α color | 48,16 | 48,61 |
| 1/α débil | 47,55 | 47,27 |
| 1/α hipercarga ÷ (5/3) | 35,83 | 35,61 |
| **color − débil** | 0,61 | **1,34 ± 0,06** |
| cruce de color y débil (GeV) | 9,5 · 10¹⁶ | 3,0 · 10¹⁶ |
| k_Y que pide la débil / el color | 1,256 / 1,240 | 1,256 / 1,221 |

**La pista del encargo.** Decía 0,5. Es la cuenta a un lazo; con dos lazos se dobla.

**De dónde sale el error.** Casi todo es de α₃: 0,062. El top mueve 0,004. No incluye el tercer lazo, que no he calculado.

**Leído al revés.** Si no hubiera correcciones, la relación predice α₃ ≈ 0,14 en el Z. Se mide 0,118. *Aproximado: extrapolo la fórmula de arranque.*

**¿Cuánto tendría que corregir la cuerda?** Δ(débil) − Δ(color) = −17. Lo típico en modelos calculados es de orden 1, según la revisión de Dienes (sección 6). Nuestras M1 y M56 están en 0,4 y 2,2, en el punto simétrico. *Hace falta unas diez veces más.*

**¿Es posible esa corrección? Sí.** La parte conocida que depende del tamaño T de un plano crece como −δb · ln(T · |η|⁴), con δb la diferencia de contenido de ese plano.

| δb | T para arreglar el color | T para arreglar la hipercarga |
|---:|---:|---:|
| 1 | 20 | 156 |
| 3 | 8 | 55 |
| 10 | 4 | 19 |

El techo con cuerda débil por dentro es de unas 47 celdas (R12540 y siguientes). El color cabe siempre, si el signo es el bueno. *Por eso la prueba se cierra: el desajuste no puede refutar la relación.* La fórmula es la de planos con supersimetría; sin ella hay más términos.

**La casualidad, contada.** Supongo que el cruce cae igual de fácil en cada factor diez. El cruce está a un factor 9 de la escala de la cuerda.

| Intervalo posible (GeV) | Probabilidad |
|---|---:|
| 10³ a 10¹⁹ | 12 % |
| 10¹⁰ a 10¹⁹ | 21 % |
| 10² a 10⁴⁰ | 5 % |

El número depende del intervalo, que es una elección. Además la pista se eligió después de verla.

## 4. La hipercarga (R14124 a R14126)

**Salida 1: otro factor.** k_Y entre 1,22 y 1,26.

- Es legal: solo se exige k_Y ≥ 1, para que quepa el electrón.
- A nivel 1 obliga a que haya fracciones de carga sueltas. *Pero a nivel 1 con las fuerzas separadas el 5/3 también obliga* (Schellekens). Bajar de 5/3 no añade un tipo de precio nuevo.
- Con todas las cargas enteras harían falta 9 copias o más: a nivel 9 sale 11/9 = 1,22 y a nivel 10, 1,27. Ya estaba en `no-partners`.
- **No arregla el color.** Queda el 1,34. Con una pareja d a 1,4 · 10¹² GeV se juntan las cuatro, con k_Y = 1,24. Con una pareja u, 1,18.
- De nuestras cuerdas con etiqueta, las que menos tienen son M39 y M40, con 7/5. No llega.

**¿Sirve el «un solo tres» de `core-samethree`?** Da fracciones en tercios y una partícula estable hacia 10¹⁸ GeV. Pero no fija k_Y, y en E6 deja sin leptones. *No es una salida para la hipercarga.*

**Salida 2: materia extra con k_Y = 5/3.** Con cargas enteras, masas por encima de 1,5 TeV y solo fermiones Q, u, d, L y e.

- Con tres parejas no se puede. **Con cuatro solo hay una lista: 2 Q + 2 d.** *Lista completa hasta cuatro, a un lazo para lo añadido; tolerancia 0,15.*
- Comprobado a dos lazos: Q a 3 · 10⁷ GeV y d a 1,2 · 10⁵ GeV de media. Error 0,00, 1/α = 32, escala 3,3 · 10¹⁷ GeV.
- Son dos masas elegidas para dos condiciones: *encaja, no predice*.
- No estropea color y débil: los arregla a la vez.

**Un caso que un experimento ya aprieta.** Con niveles 2 y 1 para color y débil, k_Y = 13/3 y tres parejas Q de igual masa ([hep-ph/0606012](https://arxiv.org/abs/hep-ph/0606012)), me salen 920 a 1000 GeV; ellos dieron 650 a 820. CMS excluye por debajo de 1,48 TeV los quarks T que decaen en la tercera familia ([arXiv:2209.07327](https://arxiv.org/abs/2209.07327)). *Así se ve una versión que sí se puede perder.* No es una de nuestras cuerdas.

**Salida 3: correcciones.** ΔY/k_Y − Δ(débil) = −146. Con δb = 1 o 3 pide un plano por encima del techo de 47 celdas. Con δb = 10 cabría.

## 5. ¿Depende del paso 3? (R14127)

| Pieza | ¿Usa D = 4? | ¿Usa 2 × 3? |
|---|---|---|
| g² · k = 32πG/α′ | no | no |
| Cómo cambian las fuerzas con la energía | sí, y ahí el 4 se mide, no se deduce | no |
| La hipercarga, k_Y | no | no |

**Solo prueba «una cuerda cerrada débil, vista en D = 4».** El paso de 26 a 10 y a 4 no aparece.

## 6. Impuesto, observado, deducido

| | |
|---|---|
| IMPUESTO | cuerda cerrada, débil también por dentro; niveles iguales; nada nuevo entre el top y la cuerda, salvo donde se dice |
| OBSERVADO | las tres intensidades, G, m_top; ninguna fracción de carga vista |
| DEDUCIDO | g² · k = 32πG/α′; con lo conocido y correcciones de orden 1, color, débil y gravedad **no** se juntan, sea cual sea k_Y |

**¿Qué lo refutaría?**

- *La relación:* medir la masa de la cuerda y la intensidad, y que no cumplan M_s² = g²/(32πG). Hoy es imposible. Indirectamente, una dimensión sentida solo por la gravedad (R13180).
- *Lo deducido:* un error en la cuenta a dos lazos, o una cuerda con interior de tamaño normal y Δ(débil) − Δ(color) cerca de −17.
- *Ningún dato de fuerzas de hoy la refuta.* Esa es la razón de cerrar.

**Límites.** Tercer lazo no incluido. Masas extra como escalones. La fórmula de tamaños no está probada para toda cuerda sin supersimetría. La lista de cuatro parejas no incluye escalares, octetes, tripletes ni X.

## 7. Propuestas de registro

| ID | Título | Estado |
|---|---|---|
| R14120 | At tree level g^2 k = 32 pi G / alpha' follows from two classical facts (momentum charge from gravity, exchange of momentum and winding) plus the SU(2) at the self-dual radius; no step uses supersymmetry or D = 4 | symbolic; literature (hep-th/9605011) |
| R14121 | Two loops, known particles only: at the string scale fixed by gravity (2.7e17 GeV) 1/alpha(colour) - 1/alpha(weak) = 1.34 +- 0.06, against 0.61 at one loop; colour and weak cross at 3.0e16 GeV | numerical |
| R14122 | A common string shift of 5 in 1/alpha changes that mismatch by 0.03: the test of colour, weak and gravity depends on one unknown, Delta(weak) - Delta(colour), which must be -17 against typical values of order one | numerical |
| R14123 | The nearness of the colour-weak crossing to the string scale has a chance of 5 to 21 % under log-uniform priors: not distinguishable from coincidence | heuristic |
| R14124 | At the string scale the data ask k_Y between 1.22 and 1.26; no k_Y repairs colour against weak; one d pair at 1.4e12 GeV does, with k_Y = 1.24 | numerical; known (hep-ph/0606012) |
| R14125 | With k_Y = 5/3 and pairs Q, u, d, L, e above 1.5 TeV the least set that joins the three forces and gravity has four pairs and is unique, 2 Q + 2 d (tolerance 0.15, steps at one loop, the set checked at two) | numerical |
| R14126 | Levels (13/3, 1, 2) with three equal Q pairs need 0.92 to 1.00 TeV, below the CMS limit of 1.48 TeV for decays to the third family | numerical and literature |
| R14127 | The relation tests one weakly coupled closed string, not the step to D = 4 nor the order 2 x 3 | verdict |
| R14128 | Closed as a test: a plane of 4 to 20 cells, under the ceiling, can supply the missing correction if its sign is right | heuristic |

R12228 sigue en pie a un lazo. *Nota propuesta:* añadirle que a dos lazos color − débil pasa de 0,6 a 1,3.

## 8. Comprobaciones y siguiente paso

- El programa entero, dos veces, misma salida. Coeficientes a uno y dos lazos del Modelo Estándar iguales a los conocidos. Control de fuera: Cho y Hagiwara dan el cruce a 2,75 · 10¹⁶ GeV con los datos de 1997; aquí, 3,0 · 10¹⁶. `ruff` limpio. Sin pytest.
- **Siguiente paso:** ninguno por esta vía. Se reabriría con una cuerda sin supersimetría, con nuestras fuerzas y el tamaño de su interior fijado: entonces Δ sería un número y el 1,34 una prueba de verdad. *Aparte, en una línea:* la salida 2 Q + 2 d sirve de filtro rápido para listas sin supercompañeras.

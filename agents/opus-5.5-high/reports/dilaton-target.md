**Decisión en 4D que cambia: qué grupos ocultos se le piden a la próxima cuerda.** «Número de Coxeter 5 o menos» no basta. Hacen falta **dos** grupos ocultos distintos, y el mayor tiene que llevar materia pesada. Un grupo oculto solo no fija el acoplo, y un E6 puro tampoco sirve de segundo.

# DILATON-TARGET: qué contenido oculto fija el acoplo

> **Nota del 30 de diciembre de 2026, integración 69.** El filtro T₂ ≥ 3(C₂ − C₁) supone que la materia del grupo mayor pesa más que la escala fuerte. Sin esa hipótesis, y para materia vectorial, queda T₂ > C₂ − C₁ (R11987, `core-hidden56`). Releídas las cuerdas de R10308: siguen sin pasar, con índices 3 y 1 donde haría falta más de 3.

> **Nota (integración 53, 29 de diciembre de 2026).** Registrado como R10300 a R10309. Pasa otra vez `dilaton_target_test.py`. **Dos precisiones.** Los «178 casos» son 112 pares de grupos, 66 de ellos contados en las dos listas. Que a nivel 2 a la vista no quepa un grupo oculto puro de nivel impar ya estaba en R8822; lo nuevo de R10305 es la tabla para los demás niveles.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10300 a R10309 (R10310 a R10319 libres). Rama `opus-5.5-high/dilaton-target`. Un autor, sin revisar.

**Notación.** x: inversa del acoplo de la cuerda, 1/α de un grupo de nivel 1. S: el dilatón, el campo cuyo valor da x. C: número de Coxeter de un grupo (N para SU(N), 8 para SO(10), 12 para E6). «Condensado»: energía que aparece cuando un grupo oculto se hace fuerte. «Rápido» y «lento»: el de C menor y el de C mayor; el condensado del rápido cae antes al crecer x. T: suma de índices de la materia; una pareja N + N̄ de SU(N) cuenta 1. «Vev»: valor de un campo en el vacío. W: superpotencial. M_s: escala de la cuerda.

## 1. Resultado

**Filtro de una línea** (nivel 1):

> **Dos factores ocultos simples con C₁ < C₂, C₁ entre 3 y 5 (6 al límite), y el mayor con T₂ ≥ 3(C₂ − C₁) de materia que pueda pesar toda, sin romper los grupos. Con la Z₄ᴿ exacta, además, los dos C impares: SU(3) × SU(5) o SU(5) × SU(7).**

Ninguna cuerda guardada que he mirado lo cumple: ni M30, ni M31, ni la 56, ni las otras dos de `sixth-susy`.

| Contenido oculto | 1/α | gravitino (GeV) | ventana de P₂/P₁ | T₂ mínimo | Z₄ᴿ exacta |
|---|---|---|---|---:|---|
| SU(3) × SU(4) | 6,1 a 9,0 | 5·10¹¹ a 10⁹ | 0,04 a 0,009 | 3 | no |
| **SU(3) × SU(5)** | 6,4 a 9,3 | 5·10¹¹ a 10⁹ | 0,005 a 4·10⁻⁴ | 6 | **sí** |
| SU(4) × SU(5) | 8,0 a 11,9 | 5·10¹¹ a 10⁹ | 0,08 a 0,02 | 3 | no |
| SU(4) × SU(6) | 8,4 a 12,3 | 5·10¹¹ a 10⁹ | 0,012 a 0,0016 | 6 | no |
| SU(5) × SU(6) o SO(8) | 9,9 a 13,3 | 5·10¹¹ a 6·10⁹ | 0,12 a 0,06 | 3 | no |
| **SU(5) × SU(7)** | 10,5 a 13,3 | 5·10¹¹ a 10¹⁰ | 0,023 a 0,008 | 6 | **sí** |
| SU(5) × SO(10) | 10,8 a 13,3 | 5·10¹¹ a 2·10¹⁰ | 0,006 a 0,002 | 9 | no |
| SU(6) × SU(7) | 11,8 a 13,3 | 5·10¹¹ a 10¹¹ | 0,17 a 0,14 | 3 | no |
| SU(2) × SU(3) | 4,1 a 6,0 | 5·10¹¹ a 10⁹ | 0,013 a 0,002 | 3 | no |
| un grupo solo, o varios iguales sin materia ligera | se escapa | – | – | – | – |
| SU(3) solo, o SU(3)³, **más una constante** en W | 8,2 a 11,3 | 5·10¹¹ a 10⁹ | – | – | no |
| SU(4) solo más una constante | 11,1 a 13,3 | 5·10¹¹ a 2·10¹⁰ | – | – | no |
| E6 puro con un grupo de C ≤ 6 | ninguno | – | – | 18 o más, y tiene 0 | no |

P mide cuánto rebajan el condensado las masas de su materia: P = producto de (masa/M_s) elevada a T/C. Vale 1 si no hay materia. El tope 13,3 es lo máximo que admiten las fuerzas con la materia de M30 (k_Y = 3). El tope 5·10¹¹ viene del Higgs si la supercompañera pesa como el gravitino. *(heuristic: los tamaños dependen de factores de orden uno.)*

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| Condensados de teoría de campos, K = −ln(S + S̄), un lazo, sin umbrales | IMPUESTO | – | Correcciones de K no calculadas |
| Las masas ocultas las ponen vevs ya fijados por otra parte de W | IMPUESTO | – | Si esos vevs son libres, el propio condensado los mueve y la cuenta cambia (sección 5) |
| Gravitino entre 10⁹ y 5·10¹¹ (10¹³ sin Higgs) | IMPUESTO | – | – |
| El grupo rápido fija la relación entre x y el gravitino | DEDUCIDO | symbolic; los números, heuristic | – |
| T₂ ≥ 3(C₂ − C₁) | DEDUCIDO | numerical en los 178 casos de las dos listas, con prefactores fijos | Un factor 3 en P₂/P₁ lo mueve hasta 1,2 unidades en los pares de la tabla con C₁ ≤ 5 |
| El mínimo es estable en S y de energía negativa | DEDUCIDO | symbolic | Solo se ha mirado S |
| Con Z₄ᴿ, nivel 1 a la vista: C impar en ambos | DEDUCIDO | symbolic | Un grupo de nivel k pide C de la misma paridad que k |

## 2. De dónde sale el filtro

**Un condensado solo empuja x a infinito.** Dos condensados iguales suman uno solo (R6712). Por eso la clase 1/3 no servía (R8827). Dos distintos pueden compensarse: basta que tengan signos opuestos, y la fase del dilatón lo ajusta sola.

En el equilibrio hay dos ecuaciones:

    |A₁|/|A₂| = [(2a₂s + 1)/(2a₁s + 1)] · e^((a₁ − a₂)s),   con s = Re S = x/4π y a = 8π²k/C

    m₃/₂ ∝ A₁ · e^(−2πx/C₁)

1. **La segunda dice que C₁ y el gravitino dan x.** Es la misma cuenta de `hidden-scale`. El «5 o menos» de R10266 se aplica al grupo **menor**; el mayor puede ser más grande.
2. **La primera pide que el grupo lento salga rebajado.** A igual prefactor, el lento gana siempre. Lo único que lo rebaja es su materia: por eso tiene que tenerla.
3. **Hay un tope a esa rebaja.** La materia tiene que pesar más que la escala donde el grupo se hace fuerte. Si no, deja de ser materia pesada. Con ese tope la cuenta da T₂ ≥ 3(C₂ − C₁). Dicho de otra forma: con toda su materia, el grupo grande no puede correr más deprisa que el pequeño sin ella (b₂ ≤ 3C₁). Con niveles distintos, b₂/k₂ ≤ 3C₁/k₁.

**Ejemplo.** SU(4) × SU(5) con x = 10: SU(5) necesita al menos tres parejas 5 + 5̄. Con una vez y media el mínimo, la masa sale de 0,06 a 0,016 M_s. Son uno o dos vevs de tamaño 0,2: no hace falta ninguna cancelación. Lo mismo ocurre en los demás pares de la tabla: de 0,06 a 0,013.

**Lo ya sabido.** El mecanismo no es nuevo. [hep-th/9204012](https://arxiv.org/abs/hep-th/9204012) (abierto; leídos el resumen y partes de las secciones 2 y 3) concluye que los grupos puros no dan un acoplo realista y que con materia oculta sí. Para gravitinos de 10² a 10⁴ GeV da la regla empírica M₂ − M₁ ≃ 6(N₂ − N₁). Aquí cambian tres cosas: gravitino mucho más pesado, x menor y ningún módulo de tamaño.

## 3. ¿Y 1/α entre 20 y 30?

Depende del nivel de la hipercarga, no de los grupos ocultos.

| Caso | x que admiten las fuerzas, gravitino 10⁹ a 5·10¹¹ | C₁ que encaja |
|---|---|---|
| Sin parejas extra, color y fuerza débil | 35 a 39 | 12 o más |
| Materia de M30, k_Y = 3 | hasta 12,5 a 13,5 | 2 a 6 |
| La misma con k_Y = 11/3 | hasta 10 a 10,5 | 2 a 5 |
| La misma con k_Y = 5/3 | hasta 25,8 a 27,8 | 2 a 12 |

- Para x de 20 a 30 el grupo **menor** tiene que ser SU(7) o más, y eso solo cabe con k_Y cerca de 5/3. Ejemplos: SU(7) × SU(9), x hasta 21; SU(8) × E6, hasta 25; SU(9) × SU(11), hasta 27. Caben en rango (18 como mucho), con poco sitio para más.
- **Si el color tiene nivel 2 o 3 es más fácil.** La 1/α visible es nivel por x. Con nivel 3 y 1/α = 20 a 28, x va de 6,7 a 9,3 y el grupo rápido es SU(3).

## 4. La simetría Z₄ᴿ (W → −W)

**La cuenta.** Un grupo puro de nivel k exige C/2 = k·δ, módulo 1. El color exige lo mismo con su nivel: k₃·δ = 1/2. Una pareja oculta con masa dada por vevs neutros no cambia nada.

| Nivel de color y débil | Oculto de nivel 1 | Oculto de nivel 2 |
|---:|---|---|
| 1 | C impar | C par |
| 2 | **ninguno** | C impar |
| 3 | C impar | C par |

- **Quedan parejas.** A nivel 1 y con redes sin giro izquierdo solo los SU(N) con N impar: los SO(2n), E6, E7 y E8 tienen C par. La diferencia mínima es 2, así que T₂ ≥ 6.
- **Los dos condensados llevan la misma carga sin pedirlo.** Si la anomalía se cancela en cada grupo, los dos giran como W. El condensado rompe Z₄ᴿ y deja la paridad de materia.
- **La constante no vale.** Con vevs neutros está prohibida a todo orden. Con Z₄ᴿ exacta la carrera es la única vía de las dos.
- **Consecuencia para M2 y M6** (color de nivel 2): ningún grupo oculto puro de nivel 1 convive con Z₄ᴿ exacta. Concuerda con R7268, que lo encontró en M6 caso a caso.
- Esto **amplía R10184**, que solo miraba nivel 1.

**Otra regla corta.** Un grupo oculto sin materia obliga a que ningún U(1) sea anómalo, porque la anomalía es la misma para todos los grupos. Si la cuerda necesita un U(1) anómalo para encender vevs, **los dos** grupos deben llevar materia. *(symbolic)*

## 5. El mínimo, dicho sin adornos

- **La energía es negativa:** exactamente −3 m₃/₂² M_P². No es nuestro universo tal cual.
- **La supersimetría sigue entera en el mínimo.** El gravitino pesa, pero nada separa todavía a las partículas de sus compañeras. Lo tiene que hacer otra cosa que suba la energía a cero. Esa subida no está calculada en ninguna cuerda nuestra.
- **Es estable en S.** Las dos masas son √((M ∓ 1)(M ± 2)) veces el gravitino, con M = (2a₁s + 1)(2a₂s + 1) − 1, siempre mayor que 2. En los seis casos calculados S pesa de 700 a 1100 gravitinos.
- **Aguanta la subida.** Con un término a mano que lleve la energía a cero, x se mueve unos 0,0003 como mucho. La barrera hacia el acoplo cero es de 36 a 53 veces la profundidad.
- **Dato nuevo sobre c** (el cociente entre supercompañeras y gravitino, desconocido en `hidden-scale`): lo que el dilatón da a los gauginos tras la subida es solo de 0,006 a 0,008 veces el gravitino. Los escalares dependen de la subida, no calculada.
- **Hay que suponer:** la subida; que los demás campos estén fijados con más masa; y que las masas ocultas no se muevan. Si el campo que da la masa oculta solo tiene un término cúbico, se ajusta a la escala del condensado y el exponente pasa de C a b/3 (hep-th/9204012, sección 3). En ese caso también compiten dos SU(N) iguales con materia distinta.
- **Correcciones de K:** podrían ayudar o estropear a estos x tan bajos; no sé calcularlas.

**La otra vía, una constante en W.** Tiene que valer de 2·10⁻⁵ a 2·10⁻⁹ en unidades de la cuerda para un gravitino de 10¹³ a 10⁹ GeV. Son unos 7 a 12 vevs de tamaño 0,2. No es una cancelación, pero hace falta que falten todos los términos de orden menor. Con ella basta un grupo: C = 3 o 4 con la materia de M30.

## 6. Las cuerdas guardadas

Solo he leído espectros guardados.

| Cuerda | Grupos ocultos | ¿Pareja que valga? | Por qué |
|---|---|---|---|
| **M30, M31** | E6 puro; SU(4) y dos SU(2) que nunca pierden su materia | **no** | El E6 es el lento y no tiene materia. Con una constante, el gravitino pesaría 2·10¹⁶ GeV a x = 13,3 |
| **M30 con E6 → SU(3)³** | tres grupos iguales | no por carrera; **sí con una constante** | x de 8,2 a 11,3, dentro de las fuerzas. La constante no está calculada y Z₄ᴿ la prohíbe |
| M30 con SU(5) × SU(2) | C = 5 y 2 | solo a x de 4,4 a 6,4 y si SU(5) trae T ≥ 9 | Con una constante y SU(5) solo: 1,1·10¹² GeV a x = 13,3, un factor 2 por encima del Higgs |
| M30 con SU(6) × SU(2) | C = 6 y 2 | solo a x de 4,5 a 6,5 y con T ≥ 12 | – |
| M30 con SU(6), SO(8) o SO(10) solos | uno | no | Uno solo se escapa; con constante el gravitino sale alto |
| **56** | SU(3) de nivel 1 | no | Un solo grupo. Con constante, de 3·10¹³ a 3·10¹⁴ GeV en sus puntos |
| (3,10,23,8,23), «S2» | SU(2) × SU(5) × SO(10) | no | La más parecida en grupos. SU(5) conserva T = 15 sin masa, y SO(10) trae T = 3 cuando harían falta 9 |
| (3,10,105,8,8), «S4» | los mismos | no | SU(5) entero no admite D = 0; SO(10) trae T = 1 |

Dentro de un solo E6 no caben dos factores buenos: todos los pares distintos llevan un SU(2). **Romper el E6 de M30 baja la escala, pero no fija el acoplo.** Para eso hace falta materia en otro grupo o una constante.

**Para los que están eligiendo cuerdas:**

- `sixth-lattices`: en N(A₂¹²) solo cabe SU(2) × SU(3), con 1/α de 4 a 6 y sin Z₄ᴿ. N(D₄⁶) y N(A₅⁴D₄) admiten por tamaño SU(3) × SU(4); la segunda, también SU(4) × SU(5), SU(3) × SU(5) y SU(5) × SU(6). Es solo por tamaño: no he mirado ningún desplazamiento.
- `sixth-shifts`: SU(3)³ es la mejor rotura del E6, pero cuenta como un solo condensado. Hay que buscarle la constante.
- `z4r-build`: pedir dos SU(N) con N impar y distinto.

## 7. Cuenta de números

| Elegidos | Reproducidos | Reservados |
|---|---|---|
| La ventana del gravitino, los prefactores de orden uno, P₁ = 1, y las masas de las parejas de M30 | **ninguno** | La energía del vacío (sale negativa), la masa de los escalares y el Higgs en una cuerda concreta |

Con la carrera, x y el gravitino dejan de ser dos elecciones: los dan C₁, C₂ y las masas de la materia oculta. Esas masas tendrían que salir del vacío.

## 8. Límites y correcciones

- Factores de orden uno en los prefactores. Un P₁ de 0,01 baja x en 1,4 unidades si C₁ = 2 y en 3,5 si C₁ = 5.
- A x de 6 a 9 el acoplo no es muy pequeño. Las correcciones a K pueden importar.
- «Que admiten las fuerzas» supone libres las masas de las parejas extra: es condición necesaria, no un vacío. En la lista se usó un x máximo fijo, 13,3 y 27,5.
- No cuento grupos ocultos con carga de color, ni SO impar, ni parejas ligeras con masa de K. Con n parejas así, C pasa a C − n (R8831) y puede cambiar la paridad.
- Los pares están en la lista por rango, no porque exista la cuerda.
- **Corrección a la regla de trabajo de `hidden-scale`** (C ≤ 5): vale para el grupo menor de una carrera. Con una constante, C ≤ 4.
- **Corrección propia:** mi prueba falló dos veces por llamar a la función antigua con nivel y C cambiados y por un caso con dos exponentes iguales. Los resultados no cambiaron.

**Comprobaciones hechas:** `dilaton_target_test.py` pasa. Compara el equilibrio con `hidden_condense_min.race`, el gravitino con W, el valor −3, la estabilidad, la regla de T₂ en tres pares y la ausencia de mínimo con exponentes iguales. `ruff check agents/opus-5.5-high`, limpio. Sin pytest completo ni Lean.

Órdenes, desde `scripts/` con `PYTHONPATH=../../../src:.` (un minuto):

```
python dilaton_target.py t.json
python dilaton_target_strings.py s.json
python dilaton_target_test.py
```

Datos: `data/dilaton_target.json`.

## 9. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10300 | heuristic | Two level-one condensates fix the dilaton with the matter masses held fixed only if the larger group carries heavy matter of index T2 at least about 3 (C2 - C1), that is b2 at most 3 C1 |
| R10301 | heuristic | In a race the smaller group sets the gravitino mass: with the forces of the M30 content (k_Y = 3) and m_3/2 of 1e9 to 5e11 GeV its Coxeter number is 2 to 6 and 1/alpha at most 13.3 |
| R10302 | heuristic | 1/alpha of 20 to 30 at level one needs a smaller group of Coxeter number 7 or more, and with the M30 content k_Y near 5/3 |
| R10303 | symbolic | The race extremum is a supersymmetric minimum with V = -3 m_3/2^2 M_P^2, stable in S for the tree Kaehler potential; its masses are sqrt((M -+ 1)(M +- 2)) m_3/2 with M = (2 a1 s + 1)(2 a2 s + 1) - 1 |
| R10304 | heuristic | With a small uplift by hand 1/r^2 the dilaton gives gauginos only 0.006 to 0.008 of the gravitino mass in six examples |
| R10305 | symbolic | With exact Z4R a pure hidden group of level k needs C = k mod 2 when colour and weak force have level 1 or 3; at visible level 2 no pure level-one group is allowed (extends R10184) |
| R10306 | symbolic | A pure hidden group excludes an anomalous U(1), by the universality of the mixed anomalies |
| R10307 | heuristic | One condensate and a constant W0 of 2e-5 to 2e-9 in string units give m_3/2 of 1e13 to 1e9 GeV; with the forces of M30 and 5e11 GeV as the upper limit the Coxeter number is 2 to 4; an exact Z4R forbids the constant |
| R10308 | numerical | The strings (3,10,23,8,23) and (3,10,105,8,8) have no pair of hidden condensates that can race: SU(5) keeps matter without mass or has no D = 0, and SO(10) has index 3 and 1 |
| R10309 | heuristic | M30, M31 and string 56 have no pair of hidden groups that fixes the dilaton; breaking the E6 to SU(3)^3 does not give a race either, only the option of a constant |

## 10. Mapa

- **M30: candidato, sin acoplo fijado.** Romper su E6 no basta: falta un segundo grupo con materia o una constante.
- **M31: en reserva,** igual.
- **56: en reserva,** igual: un solo grupo.
- **«Acoplo fijado por dos grupos ocultos»: abierto.** Hay contenidos que sirven en el papel; ninguna cuerda guardada mirada los tiene.
- **«Acoplo fijado por un grupo y una constante»: abierto.** Incompatible con Z₄ᴿ exacta.

## 11. Siguiente paso

Aplicar el filtro a las listas de `sixth-lattices`, `sixth-shifts` y `z4r-build` cuando salgan: grupos ocultos y su T, segundos por cuerda. En las que pasen, comprobar con `hidden_scale_groups.string` si toda la materia del grupo mayor puede pesar con D = 0 y los dos grupos enteros. Para M30 con SU(3)³, la pregunta corta es a qué orden aparece el primer término de W hecho solo de vevs: hace falta entre 9 y 12.

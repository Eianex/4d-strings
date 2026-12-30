**Decisión en 4D que cambia: el paso 4 de la ley no obliga a construir sobre exp(2πiY). D = 4 no sale de tener color y fuerza débil separados. Sale de que la fuerza débil distingue el quark del antiquark a igual mano, y eso vale con cualquier elemento a la izquierda.**

# core-anyleft: ¿D = 4 sale de las fuerzas, o de un elemento especial?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11080 a R11087, solo propuestas. Rama `opus-5.5-high/core-anyleft`. Un autor, sin revisar, a nivel árbol. Programa: [core_anyleft.py](../scripts/core_anyleft.py), un segundo; salida en [core_anyleft.txt](../data/core_anyleft.txt).

## 1. En una página

**Resultado.** El contraejemplo existe. He tomado el lado izquierdo de M20, una cuerda de D = 4 con tres familias, y lo he puesto sin tocarlo en D = 6. Sale una cuerda sin taquiones y sin anomalías, con color, fuerza débil y quarks. Una segunda cuerda tiene además todas las cargas eléctricas enteras.

Por pasos:

1. **En D = 4, M20 tiene a la derecha tres planos girados 1/3.** A la izquierda, un elemento de orden 3 separa el color y la fuerza débil. Sobra una fuerza oculta SU(3) que ese elemento no toca.
2. **Se quita esa fuerza oculta y se deja de girar un plano.** Las dos vibraciones que llevaban la fuerza SU(3) pasan a ser dos direcciones de espacio. Quedan dos planos girados 1/3 y D = 6.
3. **El elemento izquierdo es el mismo.** La condición de consistencia de los dos lados también: los dos números se diferencian en 1 exacto, y basta que sean enteros.
4. **La cuenta de la gravedad cuadra.** En seis dimensiones hace falta que campos de materia menos campos de fuerza sea 244. Salen 288 − 44 = 244 y 294 − 50 = 244.

**¿Qué les falta a esos quarks?** Una sola cosa. En D = 6 el quark y el antiquark tienen la misma mano. La fuerza débil no puede distinguirlos.

| Hecho observado | ¿Lo cumple la cuerda de D = 6? |
|---|---|
| Color y fuerza débil, separados desde el principio | sí |
| Quarks: dobletes débiles con color, Y = 1/6 | sí |
| Q, u, d, L y e con sus cargas | sí |
| Cargas eléctricas enteras | la segunda cuerda sí; la de M20 tiene también mitades |
| Gravedad, sin taquiones | sí |
| La materia siente la fuerza débil con una sola mano | sí |
| **A igual mano, el quark y el antiquark tienen cargas débiles distintas** | **no, y es imposible en D = 6** |

**La cadena más corta** desde lo observado:

| Paso | Enunciado | Tipo |
|---|---|---|
| 1 | Hay supercuerda en un lado, por los electrones: D ≤ 10 | IMPUESTO |
| 2 | Los quarks y sus fuerzas van en el otro lado | deducido (R11000) |
| 3 | A igual mano, la fuerza débil distingue quark y antiquark | **observado** |
| 4 | D = 10, 6 y 2 fuera: ahí la antipartícula tiene la misma mano | DEDUCIDO |
| 5 | D = 8 fuera, por una de las dos vías de la sección 4 | DEDUCIDO, con lo que allí se dice |
| 6 | **D = 4, con cualquier elemento a la izquierda** | DEDUCIDO |

**Qué aporta a la ley 26 → 10 → 4.** El paso a 4 es un enunciado sobre **la fuerza débil**. El color y el electromagnetismo solos no bastan: tratan igual a las dos manos también en nuestro mundo.

**Lo primero que falla.** Esta cadena no dice por qué el paso es ÷ (1 + 3), ni usa los primos 2 y 3. Da el 4 sin dar el mecanismo. Y el hecho del paso 3 se midió en cuatro dimensiones: encaja con D = 4, no explica por qué hay cuatro.

## 2. Las dos cuerdas

Red izquierda: la de Niemeier A5⁴D4 sin dos A2, de rango 20. Red derecha: A2 + A2, girada (0, 0, 1, 1)/3. Un solo generador, de orden 3.

| | Con el elemento de M20 | Con el elemento de la cuerda c 36 |
|---|---|---|
| Ajuste de niveles, 3V²/2 | 2 | 1 |
| Taquiones | 0 | 0 |
| Campos de fuerza | 44 | 50 |
| Campos de materia (sin girar + girados) | 288 = 36 + 252 | 294 = 33 + 261 |
| Resta | **244** | **244** |
| Fuerzas | SU(3) × SU(2) × [SU(3) × SU(2)⁵] × U(1)¹⁰ | SU(3) × SU(2) × [SU(4) × SU(2)⁵] × U(1)⁹ |
| k_Y / k₂ | 8/3 | 17/3 |
| Q, u, d | 1, 2, 8 | 1, 7, 15 |
| Dobletes con Y = 1/2 | 13 | 19 |
| Singletes con Y = 1 | 8 | 51 |
| Cargas en mitades | 78 singletes, 12 dobletes, 6 tripletes | **ninguna** |
| Dobletes de quarks izquierdos en D = 4 con el mismo elemento | 3, y 0 con cargas opuestas | 3, y 0 con cargas opuestas |
| Lo mismo en D = 6, en una mano | **1, y 1 con cargas opuestas** | **1, y 1 con cargas opuestas** |

La c 36 es la cuerda «con media vuelta» de [asym-planes.md](asym-planes.md). Aquí uso su elemento izquierdo y su hipercarga, no la media vuelta.

**Comprobaciones, todas exactas salvo redondeo:**

- cada estado tiene su antipartícula;
- hay una sola gravedad supersimétrica;
- la anomalía de las fuerzas se cancela en las 20 direcciones izquierdas, con resto 10⁻¹⁵ en 20 direcciones al azar;
- la hipercarga es la misma que en D = 4 y ninguna fuerza oculta la siente.

*Numérico.* La resta 244 y la anomalía no se usan para construir la cuerda: son controles.

**La regla general.** Sea una cuerda de D = 4 con giro (1, 1, 1)/3 en la red E6, sin giro a la izquierda y con elemento V. Si tiene una fuerza SU(3) oculta a nivel 1, ortogonal a V, y esa A2 y la ya quitada forman una parte primitiva de la red de Niemeier, el mismo V da una cuerda consistente de D = 6. Dos razones:

1. **Niveles.** En D = 4 tiene que ser entero 3(V² − 4/3)/2. En D = 6, 3(V² − 2/3)/2. Se diferencian en 1.
2. **Red.** El pegado de A2 + A2 a la izquierda con A2 + A2 a la derecha existe: d = (c₁ + c₂, c₁ − c₂) cumple d² = 2c² ≡ −c² módulo 3.

*Simbólico.* No he contado cuántas cuerdas de D = 4 la cumplen.

**¿Qué hipótesis de `core-three` se rompe?** Solo H2, que el elemento sea exp(2πiY). Las otras tres se cumplen: supercuerda a la derecha, ninguna potencia actúa solo a la izquierda, sin taquiones.

## 3. El hecho observado más débil que la excluye

**Una frase basta:** *hay un doblete de quarks de mano izquierda sin compañero izquierdo de cargas opuestas.* Un solo campo, una sola comparación.

Lo que **no** basta:

1. **La violación de paridad.** En las dos cuerdas la materia tiene una mano y los compañeros de las fuerzas la otra. La fuerza débil ve materia de una sola mano. La versión sin supersimetría ya estaba en R8382 y R8383.
2. **El color y el electromagnetismo solos.** En nuestro mundo, a igual mano, la lista de cargas de esas dos fuerzas es igual a su opuesta. Hace falta la débil.
3. **La fuerza débil sola.** Un doblete de SU(2) es igual a su conjugado. Hace falta mirarla junto con el color o la hipercarga.

**Un segundo hecho, independiente: las masas.** En D = 6 un escalar solo une dos fermiones de manos opuestas (4 × 4 = 6 + 10, sin escalar). Si la derecha conserva supersimetría, toda la materia tiene la misma mano. Entonces:

- Q u H está prohibido, y con él toda masa de quark como la que da el Higgs;
- un quark solo puede pesar uniéndose al compañero de una fuerza;
- con supersimetría sin romper vendría con un bosón de fuerza de su misma masa, color y carga. No se ve ninguno junto al top ni a los demás quarks.

Este argumento necesita supersimetría a la derecha. El primero no. Por eso el primero es el más débil. *Simbólico, a mano.*

**Las dos vías son la misma en este punto.** Para un elemento izquierdo cualquiera, el paso 4 «desde las fuerzas» solo se salva añadiendo la frase de arriba. Y con la frase, separar el color y la débil ya no hace falta.

## 4. Las dos rutas, unidas

| | Ruta A: materia y antimateria | Ruta B: el elemento exp(2πiY) |
|---|---|---|
| Hecho observado que usa | la débil distingue quark y antiquark | color y débil separados |
| Impuesto además | supercuerda a la derecha; y para D = 8, ver abajo | supercuerda; ese elemento en los dos E8; nada más a la izquierda; sin taquiones; un plano de espacio |
| Vale para cualquier izquierda | **sí** | no: este informe |
| Contraejemplo si se quita algo | sin el hecho: estas dos cuerdas | con otro elemento: estas dos cuerdas |
| Qué ventaja tiene | menos hipótesis | no compara materia y antimateria, y ata el orden 2 × 3 |

**La ruta A es la más fuerte.** Su única parte larga es D = 8, donde partícula y antipartícula sí tienen manos distintas. Hay dos maneras ya registradas de cerrarla:

1. **Con supersimetría** (R10729): si la derecha es un solo giro que conserva una carga de cada clase, quedan 8, 4 o 2 direcciones. Nunca 6. No hay D = 8.
2. **Sin supersimetría ni giro** (R8220, R8380): el color no prefiere una mano, el número neto de dobletes de quarks no es cero y no hay materia neta exótica con color. En D = 8 la anomalía no se cancela con un solo campo B.

La segunda usa más hechos observados y menos imposiciones. Es la que recomiendo para la ley. No la he rehecho aquí.

**Lo que la ruta B conserva.** Dentro de su hipótesis sigue siendo correcta: con exp(2πiY) en los dos E8, D = 6 no cabe. Y sigue siendo la única de las dos que explica un giro de orden 2 × 3. Pero ese orden no está obligado por los hechos: M20 tiene tres familias con un elemento de orden 3.

**La ley queda así:**

1. 24 vibraciones: 2 + 24 ÷ 1 = 26. Impuesto: cuerda cerrada.
2. Electrones: un lado baja a 2 + 24 ÷ (1 + 2) = 10. Impuesto: el espín viene de compañeros.
3. Los quarks no caben en ese lado. Deducido.
4. La fuerza débil distingue quark y antiquark: D = 4. **Observado más deducido, con cualquier izquierda.**
5. Que 4 se escriba 2 + 24 ÷ [(1 + 2) × (1 + 3)], con 1/72 y 1/144: pide elegir un giro. **Impuesto.** exp(2πiY) es una manera de llegar al orden 2 × 3, no la única manera de tener nuestro mundo.

## 5. Correcciones

| Dónde | Frase | Poner |
|---|---|---|
| core-three, cabecera | «El color y la fuerza débil, juntos dentro de un E8, bajan a D = 4» | «El elemento exp(2πiY), puesto en los dos E8, baja a D = 4. Con otro elemento el color y la débil caben en D = 6.» |
| core-three, sección 1 | «el 4 necesita los dos primos a la vez» | Solo si el elemento es exp(2πiY). Con orden 3 y otra izquierda se separan las dos fuerzas, en D = 6 y en D = 4. |
| core-three, tabla de la sección 6, paso 4 | «Color y fuerza débil separados: exp(2πiY)…» | Paso 4: la fuerza débil distingue quark y antiquark a igual mano. |

R11026 y R11027 no cambian: sus títulos ya llevan la hipótesis del elemento.

## 6. Límites

- Nivel árbol, estados sin masa, un solo generador, sin giro a la izquierda.
- Dos cuerdas concretas. No hay búsqueda ni lista.
- Tienen un doblete de quarks, no tres. No afirmo que haya D = 6 con tres familias completas.
- Son controles, no candidatas a nuestro mundo.
- No he comprobado interacciones ni direcciones planas.
- R8220 y R10729 se citan; no se revisan. R8220 no cubre dos campos B ni materia neta exótica por encima de nivel 1.
- «Sin compañero de cargas opuestas» quiere decir que no se ha visto a las energías exploradas.
- Ejecutado: `core_anyleft.py` con sus controles internos y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11080 | The left element of M20 with the right turn (0,0,1,1)/3 on A2 + A2 is a consistent D = 6 string without tachyon: H = 288, V = 44, H - V = 244, gauge anomaly factorised; colour and weak force are separate simple factors and there is one quark doublet field with Y = 1/6 | numerical |
| R11081 | The left element of the string A5^4 D4 c 36 does the same with H = 294, V = 50 and all electric charges of the massless matter whole, k_Y/k_2 = 17/3 | numerical |
| R11082 | Lowering rule: a D = 4 string with right turn (1,1,1)/3 on E6, no left turn and an unbroken hidden SU(3) at level 1 orthogonal to V gives with the same V a D = 6 string with (0,0,1,1)/3 on A2 + A2, if the two removed A2 are primitive in the Niemeier lattice; the two level conditions differ by exactly 1 | symbolic |
| R11083 | Separate colour and weak force, quarks with the observed charges, whole charges, gravity and no tachyon do not imply D = 4; in core-three the hypothesis that the element is exp(2 pi i Y) cannot be dropped | numerical, by R11080 and R11081 |
| R11084 | The weakest added observed fact is that one left-handed quark doublet has no left-handed partner of opposite charges; colour with electromagnetism alone, or the weak SU(2) alone, does not suffice, and neither does parity violation | symbolic, with the two strings as counterexamples |
| R11085 | In D = 6 with right-side supersymmetry all matter has one handedness and two such fermions make no scalar: Q u H is forbidden and a quark gets mass only with a gaugino, together with a vector of equal mass, colour and charge while supersymmetry is unbroken | symbolic, by hand |
| R11086 | Shortest chain for the fourth step: superstring on the right (imposed) and the weak force telling quark from antiquark at equal handedness (observed) exclude D = 10, 6, 2 for any left element; D = 8 falls by R10729 or by R8220 with their hypotheses | symbolic, joins registered results |
| R11087 | The order 2 x 3 of the turn is not forced by separate colour and weak force: elements of order 3 separate them in D = 4 (M20) and in D = 6 | numerical |

R11088 a R11099 quedan libres.

**Siguiente paso.** Buscar qué distingue el paso 5 dentro de D = 4. Pregunta concreta: comparar M20 (orden 3, sin exp(2πiY)) con M30 y M48 (orden 2 × 3) en un hecho observado que no sea la dimensión. El primero que mirar es charm distinto de top: con (1, 1, 1)/3 y las tres copias en los planos salen iguales (R9446), y el reparto dos y uno del giro (1, 1, 2)/6 lo permite distinto. Hay que decir si queda alguna salida a orden 3.

**Mapa.** M20 a D = 6 y c 36 a D = 6: apartadas, controles que no pueden distinguir quark de antiquark.

## Nota al integrar (29 de diciembre, integración 65)

Para quitar D = 8 no hacen falta anomalías ni supersimetría si se acepta que el signo es un paso propio y que nada girado empieza bajo cero por la izquierda (`core-chain`, R11481). Son dos condiciones impuestas.

## Nota al integrar (30 de diciembre, integración 67)

- La cuerda R11080 es E₈ × E₈ sobre T⁴/Z₃ con dos líneas de orden 3 (`core-lineas`, R11781). Sin líneas y desde E₈ × E₈ o SO(32), las fuerzas sí dan D = 4 (R11762).
- La cadena que se recomienda aquí, materia distinta de antimateria, es ahora el tercer paso de la ley (R11791).

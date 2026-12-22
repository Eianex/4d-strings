# Masas, Yukawas y protón lejos del punto racional: 610 y 2532

> **Corrección posterior (`fi-2532.md`).** Las tres cargas nuevas del punto 226 ya tienen etiqueta. Ninguna de las seis que se probaron aquí era la correcta. Con ella hay 22 acoplos cúbicos permitidos entre escalares en ese punto, no cero. Los rangos con campos D‑planos y las reglas del protón no cambian. También está calculada la parte de Fayet e Iliopoulos del U(1) anómalo.

## Resultado

1. **En la región sin taquiones, el 610 pierde la masa del top sin vevs.** El acoplo Q uᶜ H que había en el punto racional usaba un Higgs que allí deja de tener masa cero. Una paridad exacta prohíbe todos los Yukawas cúbicos. Con un vev neutro vuelven, y sobre las tres familias ligeras el rango del up es 2. *numerical, reglas de selección*
2. **El par exótico (3,2)₋₅ del 610 no se va en ningún punto de los 16 módulos del toro.** Tampoco se permite su masa con uno, dos o tres vevs. A orden más alto las reglas sí la permiten. *numerical*
3. **No hay un vacío limpio del 610 que dé masa a sus pares extra Q, uᶜ y eᶜ.** Limpio quiere decir sin ningún término permitido que levante el potencial. Un solo conjunto de 8 vevs permite masa para todos los pares Q, uᶜ, dᶜ, L y eᶜ, pero deja abiertos 60 términos. Solo sirve si sus amplitudes se anulan o se cancelan. *numerical*
4. **El 2532 protege el protón de sus tres familias y el 610 no.** Sin vevs, y también con 12 vevs D‑planos concretos, ningún contacto de cuatro fermiones con los Q y uᶜ de las familias puede violar el número bariónico. En el 610 están permitidos sin vevs. *numerical*
5. **El 2532 tiene el problema contrario: al menos 3 pares dᶜ y 3 pares L extra se quedan sin masa** en los fondos D‑planos a nivel árbol, a cualquier orden. *numerical*

**Ninguno de los dos modelos pasa las cuatro pruebas.** Casi todo lo anterior son condiciones necesarias. Que un término esté permitido no dice que su amplitud sea distinta de cero: no he calculado ninguna. Que esté prohibido sí es una conclusión firme dentro de las reglas.

## Los dos modelos, lado a lado

* **610:** órbita 5, punto con todo el grupo gauge.
* **2532 (226):** órbita 0, ε = −1, el punto racional interior de `model-2532.md`, con espectro comprobado por dos métodos. Es el de referencia.
* **2532 (194):** un punto más general, a una distancia corta del de 202 fermiones. Su espectro sale de un solo método.

| | 610 | 2532 (226) | 2532 (194) |
|---|---:|---:|---:|
| fermiones de Weyl | 288 | 226 | 194 |
| escalares reales | 596 | 320 | 284 |
| familias netas | 3 | 3 | 3 |
| pares extra Q, uᶜ, dᶜ, L, eᶜ | 1, 1, 10, 10, 1 | 2, 1, 4, 5, 2 | 1, 1, 3, 3, 2 |
| par (3,2)₋₅ | sí | no | no |
| dobletes tipo Higgs | 23 | 11 | 11 |
| rango permitido up, down, leptón, sin vevs | 0, 0, 0 | 1, 1, 2 | 1, 0, 1 |
| ídem con un vev neutro | 2, 4, 4 | 4, 5, 4 | 4, 4, 4 |
| trilineales de escalares sin masa | 0 | 22 (corregido) | 0 |
| campos neutros que pueden estar en un fondo D‑plano | 90 de 90 | 37 de 43 | 31 de 37 |
| rango de masas Q, u, d, L, e, hasta dos vevs D‑planos | 1, 1, 10, 10, 1 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 |
| ídem, a algún orden | 1, 1, 10, 10, 1 | 2, 2\*, **1, 2**, 3\* | 1, 2\*, **0, 0**, 3\* |
| B violado con cuatro fermiones, sin vevs | permitido | solo entre pares extra | **prohibido a todo orden** |
| ídem, con Q y uᶜ de las familias | permitido | **prohibido a todo orden** | **prohibido a todo orden** |

Los Yukawas cuentan todos los estados, no solo las familias. Los otros exóticos son un triplete débil y un octeto en el 610, y un par (6,1)₋₄, un par (1,3)₆, dos tripletes débiles y un octeto en el 2532.

\* Los rangos cuentan pesos. En el 2532, un peso del (6,1) cuenta como «uᶜ» y uno del (1,3) como «eᶜ». Los pares verdaderos son 1 y 2.

## Qué he calculado y cómo

`e6_region_masses.py` acepta cualquier (órbita, δ, ε, punto).

* **Estados.** Calcula una vez los estados sin masa del punto racional con todas sus cargas. En otro punto los módulos quitan estados. El script exige que cada carga conserve todos sus estados o ninguno, así que se sabe cuáles quedan.
* **Tres cargas nuevas en el punto 226.** Allí se vuelven sin masa 3 cargas de escalares del sector θ², sin color ni hipercarga, que no estaban en el punto racional. Su etiqueta derecha no la conozco: les permito las seis posibles. Eso solo puede aumentar los rangos.
* **Regla fuera del punto racional.** Se conservan las 14 cargas, el momento H, los sectores y el momento derecho p, este último solo módulo la red que generan los cambios de imagen del plano 3.
* **Módulos del toro.** Las etiquetas dejan que un módulo dé masa a cualquier estado con etiquetas compatibles. Es falso: su acoplo es proporcional al momento del estado a lo largo del módulo, que es cero en los que siguen sin masa. Los he excluido.
* **Rangos.** Son los de una matriz con coeficientes al azar donde la regla permite un acoplo: cotas superiores.

**Comprobaciones.** En el punto racional del 610 salen los rangos de R6055. Los recuentos de 400, 288 y 280 fermiones (610) y de 280, 226 y 202 (2532) son los de sus informes, y también los escalares con color. Las anomalías cancelan.

**Una corrección durante el trabajo.** Mi primera cuenta daba un vacío limpio de 4 vevs. Era falso: no contaba los términos en los que los cuatro campos tienen vev. Al repetir la búsqueda desde cero salió la contradicción. Las cifras de aquí usan la definición corregida.

## 1. Yukawas del 610

En los dos puntos («todo el grupo» y «solo el Modelo Estándar») los resultados son iguales.

Toda la materia cargada y los 23 dobletes están en sectores con potencia impar de θ. La paridad de esa potencia se conserva. Tres campos impares no se acoplan, luego **no hay Yukawa cúbico ni masa cúbica para los pares**. Con un vev impar sí.

| sobre las 3 familias ligeras, un vev | up | down | leptón |
|---|---:|---:|---:|
| una combinación general de dobletes | 2 | 3 | 3 |
| el mejor doblete solo | 2 | 2 | 2 |

Estas cifras son las del conjunto de 14 vevs de la sección 3. El tercer valor propio del up está permitido a un orden mayor.

## 2. Pares extra del 610

* **Q, uᶜ, dᶜ, L, eᶜ:** rango completo con dos vevs. Q, uᶜ y eᶜ necesitan un vev de cada extremo (ver abajo). Con vevs de un solo extremo, d y L llegan a 3 o a 6.
* **(3,2)₋₅, triplete débil y octeto:** nada hasta tres vevs. Están en el sector (3,1), que no depende de los módulos del toro. Por eso moverse por la región no los quita. Es una pregunta abierta, no un defecto: serían partículas a buscar, con masa a un orden alto o a lazos.

## 3. El potencial del 610

**La estructura.** El informe `susy-boundary` (rama del mismo nombre, 51cf49e5) deduce que el 610 es una teoría en un segmento cuyos dos extremos conservan supersimetrías distintas, con las familias en uno de ellos. Aquí sale lo mismo por otro camino. Los escalares impares sin h se emparejan con los fermiones impares con h, y al revés, por medio de una supercarga distinta en cada caso: 140 multipletes quirales en el extremo A y 120 en el B, **sin que sobre ninguno**. Las tres familias están en A. *numerical*

Una consecuencia: los 23 dobletes tipo Higgs son los compañeros de los 13 L y 10 L conjugados. El Higgs del 610 sería un «sleptón» de uno de los extremos.

**Qué fija la supersimetría.**

* No hay términos cúbicos entre escalares sin masa.
* Con vevs solo en A, o solo en B, el potencial a nivel árbol es el de una teoría con una supersimetría. *Argumento de herencia, heuristic.*
* Los términos que mezclan A y B **no** quedan fijados. Los cuento con las reglas de selección. Dejo fuera los del tipo |φ|²|χ|², que siempre están permitidos y que espero que se cancelen si cada extremo es D‑plano por separado. *heuristic*

**Candidatos, con un solo conjunto de vevs cada uno.** Son D‑planos en A y en B por separado, conservan Y y no tienen pares unidos por una raíz.

| número de vevs | 3 | 5 | 8 | 14 |
|---|---:|---:|---:|---:|
| pares con masa permitida Q, u, d, L, e | 1, 1, 4, 4, 1 | 1, 1, 7, 7, 1 | 1, 1, 10, 10, 1 | 1, 1, 10, 10, 1 |
| fuentes F hasta grado 5 | 0 | 0 | 0 | 0 |
| fuentes F de grado 6 | 0 | 0 | 5 | 14 |
| términos cuárticos mixtos A–B permitidos | 10 | 20 | 60 | 170 |
| rango gauge que queda (con el axión) | 12 | 11 | 7 | 6 |
| Yukawas sobre las familias ligeras: up, down, leptón | 2, 2, 2 | 2, 2, 2 | 2, 2, 2 | 2, 3, 3 |

Con 14 vevs el rango que queda es el del Modelo Estándar (4) más un SU(3) oculto (2).

**Resultado negativo.** Un programa entero demuestra que, sin ningún término mixto permitido, no hay solución que dé masa al par Q, ni al par uᶜ, ni al par eᶜ, ni a 4 o más pares d y L. Para 1, 2 o 3 pares d y L el programa no terminó. Vale para campos neutros de los extremos, D‑planos por separado, sin fuentes F hasta grado 5 y con pesos dentro de un factor 100.

**No he demostrado que exista ningún vacío, ni que no exista.** Un término permitido puede tener coeficiente cero o cancelarse con otro.

## 4. Protón en el 610

Sin vevs, las reglas permiten contactos de cuatro fermiones. Los números cuentan combinaciones de pesos.

| operador | permitidos | con los cuatro en sectores con h, los de las familias |
|---|---:|---:|
| QQQL | 324 | 0 |
| uᶜuᶜdᶜeᶜ | 54 | 0 |
| QQ ūᶜēᶜ | 168 | 90 |
| QL ūᶜd̄ᶜ | 768 | 252 |

Ninguna carga gauge ni etiqueta los prohíbe. Los contactos irían como 1/M_s². Si las amplitudes no se anulan, exigen una escala de cuerda alta. Los 23 tripletes escalares de tipo dᶜ no se acoplan a pares de materia sin vevs. Con un vev, los 23 pueden mediar la desintegración.

## 5. El 2532

**Yukawas.** Hay un acoplo cúbico del up sin vevs, pero su uᶜ está en el sector (0,1) y no es de las familias quirales. No es todavía una masa del top.

**Sin multipletes en los extremos.** Ningún escalar impar se empareja con fermiones por una supercarga. Concuerda con R6067: aquí no hay borde supersimétrico. Los argumentos de la sección 3 no se trasladan.

**Fondos D‑planos.** En el punto 226 pueden participar 37 de los 43 campos neutros. Rompen rango 8 y dejan dos U(1) de más. Quedan fuera los tres del sector (1,0) y tres del (3,1).

**Pares extra.** Con esos campos, a cualquier orden:

| | dᶜ | L |
|---|---|---|
| punto 226 | 1 de 4 | 2 de 5 |
| punto 194 | 0 de 3 | 0 de 3 |

**Siempre quedan 3 y 3 sin masa.** Un término constante del U(1) anómalo a un lazo cambia esto: con un signo se permiten todos los pares (d a algún orden, L casi todos con dos vevs), y con el otro no hay fondo D‑plano. **No he calculado el signo.** Q, uᶜ y eᶜ esperan a órdenes altos, salvo un par Q y uno dᶜ, con tres vevs en el punto 226.

### Protón, con los escalares de color

Escalares complejos con color sin masa. «Media B» cuenta los que se acoplan a la vez a pares de fermiones con distinto número bariónico.

| tipo (6Y) | 226: número | acoplos sin vevs | media B sin vevs / con uno | 194: número | media B sin vevs / con uno |
|---|---:|---|---:|---:|---:|
| dᶜ (triplete, 2) | 11 | QL, uᶜdᶜ, uᶜeᶜ | **2** / 5 | 9 | 0 / 3 |
| uᶜ (triplete, 4) | 5 | dᶜdᶜ | 0 / 0 | 5 | 0 / 0 |
| Q (doblete, 1) | 3 | dᶜL | 0 / 0 | 3 | 0 / 0 |
| octeto (reales) | 2 | ninguno | 0 / 0 | 2 | 0 / 0 |

* **En el punto 226 sí hay dos tripletes peligrosos**, del sector sin torcer (0,0). Pero los acoplos conectan solo fermiones de los pares extra: Q y L de (0,0) y (3,1), uᶜ y dᶜ de (0,1). Los contactos permitidos, 36 combinaciones de QL ūᶜd̄ᶜ, usan también solo esos.
* **Las familias están protegidas.** Los tres Q y tres uᶜ netos están en el sector (1,1). Con ellos, los cuatro operadores están prohibidos a cualquier orden sin vevs.
* **Doce campos del sector (3,1) forman fondos D‑planos y conservan esa protección a todo orden.** Rompen rango 5. A algún orden permiten masa para uᶜ y eᶜ extra, y en el punto 226 también para 1 Q, 1 dᶜ y 2 L.
* Con los 37 campos encendidos la protección se pierde: los cuatro operadores se permiten a algún orden.
* **Un aviso.** Las masas pueden mezclar los uᶜ de las familias con los de (0,1). La protección es de los campos de (1,1), no de la mezcla. No la he seguido después de mezclar.

## Estado y límites

| afirmación | estado |
|---|---|
| sin Yukawas ni masas cúbicas de pares en el 610, por la paridad | *numerical*; la regla es *symbolic* |
| rangos permitidos | *numerical*, cotas superiores |
| (3,2)₋₅ independiente de los módulos del toro | *symbolic* (sector con θ³) |
| multipletes quirales 140 y 120 en los extremos | *numerical* |
| potencial de cada extremo como N = 1 | *heuristic* |
| sin vacío limpio con masa para Q, uᶜ o eᶜ | *numerical*, programa entero con los supuestos dichos |
| el conjunto de 8 vevs es un vacío | *conjecture* |
| protección del protón de las familias en el 2532 | *numerical* |
| 3 pares d y 3 L sin masa en el 2532 | *numerical*, D‑planitud a nivel árbol y solo campos neutros sin masa |

* No se calcula ninguna amplitud, ni tamaños de masas, ni la vida del protón.
* No sigo el momento de las 8 direcciones izquierdas que no son de Cartan. Podría prohibir algo más, nunca permitir más.
* No cuento términos de la forma (k·ψ)(k′·ψ), que se anulan a momento cero salvo que haya un polo.
* Las masas a un lazo de los escalares no están incluidas. Ninguno de los dos modelos tiene un punto estable conocido a un lazo (`susy-boundary`, `model-2532`).

## Títulos propuestos para el registro

* *Selection rules of model 610 in the tachyon-free region: the parity of the theta sector forbids every cubic Yukawa and pair mass; with one neutral vev the allowed ranks on the three light families are at most 2, 3, 3, and the (3,2)_5 pair has no allowed mass with up to three vevs.* (numerical)
* *The odd sectors of model 610 form 140 + 120 chiral multiplets of two different supercharges, with the three families on one side.* (numerical)
* *Model 610: no D-flat set of neutral vevs gives mass to the extra Q, u or e pair without an allowed quartic term that mixes the two ends; with 8 vevs all Q, u, d, L, e pairs are allowed, with 60 such terms.* (numerical, necessary conditions)
* *Model 2532: no baryon-number violating four-fermion coupling with the Q and u of the three families at any order without vevs, nor with the twelve D-flat vevs of sector (3,1); three d and three L pairs stay massless at every order in tree-level D-flat neutral backgrounds.* (numerical)

## Reproducir

`PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/e6_region_masses.py CACHE` tarda unos 8 minutos. CACHE contiene `orb0.pkl` y `orb5.pkl` de `e6_no_susy_orbits.setup`. `--vacua 600` añade la búsqueda y las demostraciones de imposibilidad: unos 5 minutos para Q, u y e, y otros 10 para d y L. La de Q, u y e la he repetido desde cero, cada una por separado. La de 4 pares d y L solo ha terminado una vez, aprovechando los cortes de las anteriores; desde cero no acabó en 500 segundos. `--states ÓRBITA "[d]" EPS SALIDA.pkl` prepara un modelo nuevo. Datos: `data/e6_region_masses.json`.

## Siguiente paso

1. **El signo del término constante del U(1) anómalo en el 2532**, a partir de la traza de esa carga sobre la torre completa. Decide si los 3 pares d y 3 pares L pueden tener masa. Después hay que repetir la prueba del protón con esos vevs.
2. **La amplitud cuártica mixta A–B del 610** para el conjunto de 3 vevs, que solo tiene 10 términos. Si no se anula, el 610 no puede librarse ni del par Q con vevs neutros.

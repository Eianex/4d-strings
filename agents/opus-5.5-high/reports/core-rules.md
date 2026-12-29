**Decisión en 4D que cambia: la ley 26 → 10 → 4 no se defiende con una predicción sobre el protón, porque hoy no hace ninguna que valga para toda cuerda. Lo que sí da es una relación entre el número de Higgs y la forma en que decae el protón, y solo con hipótesis añadidas.**

# core-rules: qué permite y qué prohíbe el tercer paso

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10940 a R10953, solo propuestas. Rama `opus-5.5-high/core-rules`. Un autor, sin revisar. Programa: [core_rules.py](../scripts/core_rules.py); salida en [core_rules.txt](../data/core_rules.txt).

## 1. En una página

**Respuesta corta.** No he encontrado **ninguna** afirmación que valga para toda cuerda con este giro y tres familias y que un experimento pueda desmentir. Para las candidatas naturales (protón y neutrinos) hay cuerdas guardadas que dicen lo contrario entre sí. El tercer paso deja reglas exactas, pero casi todas se rompen cuando un campo neutro toma un valor, y casi toda cuerda realista lo necesita.

**Qué cuenta cada paso.** Una regla de selección es una cuenta que tiene que cuadrar en cada interacción.

1. **Paso 1.** Los 24 bosones vibran sin giro. No hay sectores ni cuenta nueva.
2. **Paso 2.** Se añade un signo: + para bosones, − para fermiones. El producto tiene que ser +. Eso solo dice que los fermiones entran por parejas. La rotación del espacio ya lo exige.
3. **Paso 3.** El giro es de 1/6 de vuelta. Cada partícula lleva un número, su **potencia**: 0, 1, 2, 3, 4 o 5. En cada interacción las potencias suman un múltiplo de 6. Por ejemplo 1 + 2 + 3 = 6, o 2 + 2 + 2 = 6.

Lo que el 3 añade al 2 es la posibilidad de que **tres** partículas distintas cierren la cuenta. Con un signo, tres partículas impares no pueden encontrarse solas. Con el 3, sí. Es la forma de la interacción que da masa: quark, antiquark y Higgs.

**Tres reglas, de más firme a menos.**

| Regla | ¿Hasta dónde es exacta? | ¿La rompe un campo neutro encendido? |
|---|---|---|
| Las potencias suman 0 módulo 6 | todos los órdenes | sí, si su potencia no es 0 |
| Rotaciones de los planos internos que conmutan con el giro (sección 3) | todos los órdenes, si solo gira la derecha | sí, casi siempre |
| La carga común de los tres planos se conserva | solo la primera aproximación, sin partículas virtuales | no, mientras ese valor no cueste energía |

**Lo que sale con la tercera.** Un protón puede decaer de cuatro formas mediante un contacto de tres quarks y un leptón. «Contacto» incluye el intercambio de cualquier partícula, ligera o pesada. La carga común decide cuáles existen.

1. Dos formas juntan cuatro fermiones de la misma clase. Cada uno lleva −1/2 y suman −2. Prohibidas.
2. Las otras dos llevan dos fermiones y dos conjugados: −1/2 − 1/2 + 1/2 + 1/2 = 0. La carga común las deja.
3. Un solo Higgs que dé masa a la vez al quark up y al down necesita que sus dos cargas sean opuestas. Eso solo ocurre si el quark doblete está en una mitad de la cuerda y los dos singletes en la otra.
4. En ese caso las cuatro formas de decaer suman distinto de 0. **Quedan todas prohibidas en primera aproximación.**

En una frase, y siempre en primera aproximación: *o hay dos dobletes de Higgs, o el protón no decae por contacto directo.*

**Lo primero que falla.** La regla exacta de las potencias no protege al protón. Con supercompañeros, el decaimiento más peligroso pasa por ellos (dimensiones 4 y 5). M30 lo permite sin encender nada. Un hijo suyo, con el mismo giro, lo prohíbe a todos los órdenes. La ley no distingue entre los dos.

## 2. Impuesto, deducido, contraejemplo

| Enunciado | Tipo | Confianza | Qué lo tumba |
|---|---|---|---|
| Supercuerda a la derecha, giro (0, 1, 1, 2)/6 | IMPUESTO | – | – |
| Potencias: suma 0 módulo 6, a todo orden | DEDUCIDO | *simbólico, hecho conocido* | nada: es la simetría del cociente |
| En M30, M43 y M27 la potencia es una carga de las fuerzas | DEDUCIDO | *numérico, todos los campos sin masa* | – |
| Solo gira la derecha → 72 rotaciones exactas | DEDUCIDO (usa que la red derecha es E6, core-complete) | *simbólico, lista completa* | M1, que gira también la izquierda |
| La carga común se conserva en primera aproximación | DEDUCIDO | *simbólico* | un lazo |
| La clase «materia, módulo 3» se conserva siempre | **FALSO** | *numérico, M30* | términos de cuatro campos |
| Las tres familias en una mitad | IMPUESTO | – | la cuerda (105, 121, 183), con −3 y +3 |
| Entonces: dos dobletes de Higgs y solo dos formas de decaer | DEDUCIDO | *simbólico, primera aproximación* | valores que cuestan energía; lazos |
| La ley prohíbe las dimensiones 4 y 5 | **NO** | *registrado* | M30 (R10024) |
| La ley obliga a las dimensiones 4 y 5 | **NO** | *registrado* | hijo de M30 (R10206) |
| Contactos de dimensión 6 con valores encendidos | **sin decidir** | – | no calculado en ese hijo |

## 3. Las reglas exactas

**La potencia.** En las tres cuerdas revisadas el lado izquierdo «ve» el giro entero. Existe una dirección z de la red izquierda con 6 × (z · carga) = potencia, para todos los campos sin masa: 448 en M30, 368 en M43 y 604 fermiones en M27. La potencia es, pues, un trozo de las propias fuerzas, y las reglas de carga ya la contienen. En M30 y M43 la suma de potencias sobre el color y sobre la fuerza débil es 0 módulo 6. Los efectos no perturbativos de esas dos fuerzas tampoco la rompen en el punto simétrico. *Numérico.*

**Qué queda al encender un neutro.**

1. Potencia 1 o 5: no queda nada.
2. Potencia 2 o 4: queda la paridad de la potencia.
3. Potencia 3: queda la potencia módulo 3.
4. Potencia 0: queda entera.

M30 tiene 15, 14, 82 y 20 campos neutros en las potencias 0, 1, 2 y 3. M43 tiene 14, 27, 81 y 37. La ley no dice cuáles se encienden. Una mezcla de la potencia con otra carga puede sobrevivir: eso ya depende de la cuerda.

**La mitad.** Sin supercompañeros hay además una paridad exacta: el número de partículas de la mitad 1 es par en cada interacción (R9841). R9823 ya mostró que por sí sola no protege al protón.

**Las 72 rotaciones.** Cuando solo gira el lado derecho, su red es siempre E6. Hay 72 rotaciones de E6 que conmutan con el giro y no tocan las clases que comparte con la izquierda. Son simetrías de la cuerda sea cual sea la izquierda. Están en [sixth-shifts](sixth-shifts.md); aquí añado qué hacen.

- **Giran W en tercios de vuelta: 0, 1/3 o 2/3.** W es la función que reúne las masas y los acoplos cuando hay supercompañeros. Nunca la giran en 1/2. La simetría de orden 4 que protege al protón (Z4R) no sale del giro. Necesita además un movimiento del lado izquierdo, como en las dos cuerdas de R10289.
- **Ocho de ellas dejan quieta W y el plano de 1/3, y mezclan los dos planos de 1/6.** Forman el grupo de los cuaterniones. Los dos planos son un doblete que no se puede separar.
- **Consecuencia para masas.** Si el quark doblete y el Higgs salen de esa pareja y el up del plano de 1/3, la única combinación permitida es Q₁H₂ − Q₂H₁. Da masa a **una** familia y deja otra sin ella. Es la regla ya vista en los cúbicos de [sixth-susy](sixth-susy.md). Ahora tiene causa: una simetría exacta, que solo se rompe al encender campos. No vale para toda cuerda, porque las familias pueden nacer en otros sectores.
- **Consecuencia para el primer nivel con masa.** Las dos copias de 1/6 que halló core-mode son ese doblete. Tienen la misma masa a todo orden en el punto simétrico. Su masa es del orden de la escala de la cuerda, así que no se puede comprobar.

## 4. La regla aproximada: la carga común

**Por qué solo es aproximada.** Al añadir lazos o más bosones hay que introducir operadores que cambian la carga común en 1. Con dos fermiones y un escalar no hace falta ninguno. Con cuatro fermiones, tampoco. Con cuatro campos de W sí hace falta uno, y la carga suma 4 en vez de 3.

**Corrección a la lectura «tres clases, suma módulo 3».** Es cierta en el encuentro de tres partículas. Con tres campos la suma es 3, que es 0 módulo 3. Con cuatro es 4, que es 1. Esos términos de cuatro campos existen, y M30 los tiene (*numérico; con la regla de raíces gruesa, que solo da cota superior, y con los 96 términos u u d e de la regla fina en sixth-shifts*). La división en W, A y Ā clasifica estados. No es una simetría exacta. El único resto exacto módulo 3 es el de la **potencia** y el de las 72 rotaciones.

**Las cuatro formas de decaer.** Q es el quark doblete; u y d los antiquarks singletes; L el leptón doblete; e el antielectrón. El asterisco es el conjugado.

| Contacto | Suma con todo en una mitad | Primera aproximación |
|---|---|---|
| Q Q Q L | −2 | prohibido |
| u u d e | −2 | prohibido |
| Q Q u* e* | 0 | la carga común lo deja |
| Q L u* d* | 0 | la carga común lo deja |

Las 32 maneras de repartir Q, u, d, L y e entre las dos mitades, enteras:

- Q Q Q L está prohibido en las 32.
- Un solo Higgs para up y down sale en 8: Q en una mitad, u y d en la otra. En las 8 los cuatro contactos están prohibidos.
- Con las tres familias en una mitad, el down y el electrón usan el mismo tipo de doblete, y el up el otro.

Hipótesis: cada especie de una familia es de tipo materia, q = ±1/2, y las tres familias se reparten igual. En M27 toda la materia neta es así (*numérico*). Si el estado ligero lleva mezcla de los fermiones de «tipo fuerza», q = ±3/2, la frase «o dos Higgs o no hay contacto» puede fallar.

**Con campos encendidos.** El resultado se mantiene si los valores no cuestan energía. Si la cuestan, un escalar puede mezclarse con otro de carga común contraria, y los contactos prohibidos aparecen al orden de esa mezcla. *Argumento físico.* En M27 no hay un vacío controlado, así que no lo aplico a ella como universo.

**Las cuerdas de prueba, sin encender nada** (*numérico, exacto en cargas, primera aproximación*):

| | Q Q Q L | u u d e | Q Q u* e* | Q L u* d* |
|---|---|---|---|---|
| M30 | 0 | 0 | 0 | **144** |
| M43 | 0 | 0 | 0 | 0 |
| M27, sin supercompañeros | 0 | 0 | 0 | 0 |

Los números cuentan combinaciones de componentes. En M43 y M27 el contacto directo pide encender algún valor. Los ceros de las dos primeras columnas son la ley. Los de las otras dos son de cada cuerda.

## 5. Aplicado a cada pregunta

«Decide la cuerda» quiere decir que hay reparto de potencias en los dos sentidos. Con potencias 0 a 3 para Q, u, d, L, e y los dos Higgs, 97 repartos permiten las tres masas. Entre ellos cada término peligroso aparece permitido en unos y prohibido en otros. En 25 de los 97 están prohibidos a la vez los siete que cambian el número de quarks o leptones. *Simbólico, lista completa.* Lo único común es una relación ya conocida para otras simetrías (R10221): las potencias de Q Q Q L, de u u d e y dos veces la de μ suman 0 módulo 6.

| | Con supercompañeros | Sin supercompañeros |
|---|---|---|
| Masa: dos fermiones y un Higgs | permitida por la carga común; potencias: decide la cuerda | igual si los dos son de la misma mitad (Higgs con q = ±1) o de distinta (q = 0) |
| Up y down con un solo Higgs | prohibido en primera aproximación | solo si Q está en una mitad y u, d en la otra |
| Protón, dimensión 4 (u d d, Q L d) | la carga común lo permite; decide la cuerda | no existe: usa supercompañeros |
| Protón, dimensión 5 (Q Q Q L, u u d e) | la carga común lo permite; decide la cuerda. En M30, permitido (R10024) | no existe |
| Protón, dimensión 6, una sola clase | prohibido en primera aproximación; vuelve a un lazo por la dimensión 5 | prohibido si las familias están en una mitad |
| Protón, dimensión 6, clases mezcladas | la carga común lo permite; decide la cuerda | igual, si las familias están en una mitad |
| Neutrino (L L H H) | la carga común lo permite; potencias: hace falta L + H = 0 módulo 3, o un valor encendido | igual, si L y H acoplan como el up |
| Primer nivel con masa en 1/6 | existe siempre que exista el sector 1; doblete exacto | existe; la mitad 1 cambia qué estados quedan |

## 6. ¿Hay algo que un experimento pueda desmentir?

**Para toda cuerda con este giro y tres familias: no he encontrado ninguna.** M30 y su hijo tienen el mismo giro. Dicen lo contrario sobre las dimensiones 4 y 5 del protón. También sobre los neutrinos: el hijo los deja sin masa de Majorana (R10206), y M30 admite una elección con uno de balancín (R10204). La masa del primer nivel no cuenta como predicción: está cerca de la escala de la cuerda.

**Con hipótesis añadidas, sí hay una prueba.** Hipótesis:

1. No hay supercompañeros ligeros.
2. Las tres familias están en la misma mitad.
3. El protón decae, y manda la primera aproximación, sin escalares con color que mezclen cargas comunes opuestas.

Entonces solo quedan los contactos de clases mezcladas. El cálculo de la fuerza fuerte en red de [Aoki y otros, arXiv:1705.01338](https://arxiv.org/abs/1705.01338) (tabla de W₀) da un número muy distinto para cada tipo:

| Contacto | (ritmo de p → e⁺ η) ÷ (ritmo de p → e⁺ π⁰) |
|---|---|
| clases mezcladas | **0,001**; menos de 0,004 sumando los dos errores citados |
| una sola clase | **0,32** |

La cuenta, por pasos: (0,006 ÷ 0,131)² = 0,0021, por el factor de masas 0,453, da 0,001. En el otro caso (0,113 ÷ 0,134)² = 0,71, por 0,453, da 0,32.

**Qué la desmentiría.** Ver p → e⁺ η a un ritmo parecido a un tercio de p → e⁺ π⁰. Caería el conjunto de las tres hipótesis, no la ley 26 → 10 → 4.

**Qué no es.**

- **No es exclusiva de la cuerda.** La gran unificación clásica, con bosones pesados, también da los contactos de clases mezcladas.
- **No fija el ritmo.** Super-Kamiokande no ha visto el decaimiento: τ/B(p → e⁺ π⁰) > 2,4 · 10³⁴ años ([PRD 102, 112011](https://link.aps.org/doi/10.1103/PhysRevD.102.112011); leído solo el resumen). R8495 sitúa ese límite cerca de 5 · 10¹⁵ GeV. El ritmo cae con la cuarta potencia de la escala. A 10¹⁷ GeV sería unas 10⁵ veces más lento. Un decaimiento visto pronto señalaría algo más ligero que la cuerda. *Heurístico.*
- **El segundo Higgs tampoco es una predicción utilizable.** El Higgs medido se acopla a los quarks top y bottom. Con las familias en una mitad tendría que ser mezcla de dos dobletes. La ley no dice la masa del otro.

**Qué entrada daría una predicción propia.** Haría falta algo que obligue a una de estas dos cosas:

- las tres familias en una mitad **y** los valores encendidos con potencia fija. Entonces quedaría una parte exacta de la potencia, y se sabría si protege al protón;
- los campos encendidos respetan parte de las 72 rotaciones. Si dos familias formaran el doblete de los planos de 1/6 y el Higgs no, tendrían masas iguales. Las masas medidas lo desmienten: en ese caso la simetría tiene que estar rota.

## 7. Correcciones, límites y comprobaciones

- **Matiza core-mode (sección 5) y core-complete (sección 1):** las clases W, A y Ā suman módulo 3 solo en el encuentro de tres campos.
- **Completa core-mode (R10705):** las dos copias del primer nivel son un doblete exacto.
- **Completa sixth-shifts:** las 72 rotaciones giran W solo en tercios.
- La parte de la carga común supone vibraciones internas libres y giros que suman un entero. En R9591 no lo suman y no se aplica.
- La lista de 72 usa que solo gira la derecha. En M1 no vale.
- Que la potencia sea una carga de las fuerzas está comprobado en tres cuerdas, no demostrado para todas. La regla de sumar 0 módulo 6 no depende de eso.
- «Exacta a todos los órdenes» se refiere a la serie de lazos. Lo no perturbativo solo está mirado para el color y la fuerza débil de M30 y M43, no para las fuerzas ocultas.
- El cálculo en red usado tiene quarks más pesados que los reales y no incluye una parte del estado η. La diferencia entre 0,001 y 0,32 es mucho mayor que esos errores.
- Ejecutado: las siete partes de `core_rules.py` y `ruff` sobre ese archivo. Ni pytest ni Lean. Tampoco rehíce los resultados citados del registro.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10940 | The power of the third-step turn adds to 0 mod 6 at every order of perturbation theory; steps 1 and 2 give no selection rule beyond fermion parity | symbolic |
| R10941 | In M30, M43 and M27 the power is a gauge charge (6 z.P = power mod 6 on all massless fields); its colour and weak sums vanish mod 6 in M30 and M43 | numerical |
| R10942 | A neutral value of power 1 breaks the rule, of power 2 leaves its parity, of power 3 leaves it mod 3; M30 and M43 have neutral fields in powers 0 to 3 | numerical |
| R10943 | The 72 right-side turns that commute with (1/6,1/6,1/3) at the E6 point turn W only by thirds; a Z4R needs a partner action on the left | symbolic, complete list |
| R10944 | Eight of them, the quaternion group, keep W and the 1/3 plane and act on the two 1/6 planes as one irreducible doublet, so Q1 H2 - Q2 H1 is the only cubic for a doublet Q, a doublet H and a singlet u | symbolic |
| R10945 | The two copies of the first massive level of the 1/6 sector are that doublet: equal masses at every order at the symmetric point | symbolic |
| R10946 | The common charge is conserved exactly only at tree level; the class of matter mod 3 is not a symmetry: M30 allows W terms with four fields | symbolic; example numerical |
| R10947 | At tree level the common charge forbids QQQL and uude as four-fermion contacts and leaves QQu*e* and QLu*d* when the families sit in one half | symbolic |
| R10948 | For matter-type states alike in the three families, one Higgs doublet feeds up and down quarks at tree level only if u and d are in the half opposite to Q, and then the four proton contacts vanish at tree level | symbolic, all 32 choices |
| R10949 | With no value on, tree contacts QLu*d* exist in M30 and none of the four exists in M43 and M27 | numerical |
| R10950 | Of 97 assignments of powers that allow the three Yukawas, each proton, neutrino and mu term is allowed in some and forbidden in others | symbolic, complete list |
| R10951 | The turn does not decide proton decay of dimensions 4 and 5: M30 allows uude in W with no value on (R10024), a daughter with the same turn forbids udd, QLd, QQQL and uude in W at every order (R10206) | numerical, uses R10024, R10206 |
| R10952 | Mixed contacts give a rate of p -> e eta of 0.001 of p -> e pi0, contacts of one class 0.32, with the matrix elements of arXiv:1705.01338 | numerical, literature input |
| R10953 | Without superpartners, with the families in one half and tree level leading, p -> e eta near one third of p -> e pi0 would contradict the string; the test is shared with gauge-boson exchange in unified theories | heuristic |

R10954 a R10959 quedan libres.

**Siguiente paso.** Buscar si una condición de consistencia obliga a que las tres familias caigan en una sola mitad. Primera prueba: en las cuerdas guardadas con tres familias y sin escalares impares, comparar la suma de anomalías de color de cada mitad por separado. Si cada mitad tuviera que anularse sola salvo un múltiplo de 3, la hipótesis 2 dejaría de ser impuesta.

## 9. Una línea por modelo

- M30: **laboratorio**. Permite u u d e y el contacto Q L u* d* sin encender nada.
- M43: **laboratorio**. Ningún contacto directo sin encender nada.
- M27: **apartada** como universo. Aquí ilustra la regla de los dos dobletes.

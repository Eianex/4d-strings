# Con la media vuelta de los tres planos ningún Higgs puede encenderse: la clase queda cerrada como nuestro universo

> **Nota (integración 48, 29 de diciembre de 2026).** **Corregido (R9883):** con la energía completa el reparto de las 193 cuerdas es 109 (color), 73 (electromagnetismo), 7, 2 y **2 que pueden conservar color y electromagnetismo**, (13,23,130,9,10) y (46,124,126,5,25). El guion tomaba un punto cualquiera de un mínimo que no es único. Las dos dejan quarks sin masa.

> **Nota (integración 44, 28 de diciembre de 2026).** Registrado como R9580 a R9592. Repetidas las 6 pruebas dirigidas y todos los recuentos de las tablas sobre los datos guardados: coinciden. **Etiquetas:** la cuerda A es **M22** y la B es **M23**. **Bajados un escalón** R9584 y R9585, de *symbolic + numerical* a *numerical*: parte del argumento descansa en lo comprobado en espectros. R9591 usa el programa de masas de `origin-23`, todavía sin integrar: su recuento de 176 de 264 no se puede repetir aún desde esta rama. El cierre es en teoría de perturbaciones y no cubre giros izquierdos ni combinaciones con otros giros derechos. **Integración 45:** la demostración pasa una revisión de la misma línea, con forma general (R9600). **Integración 46:** `origin23_torus.py` ya está en la rama, y con él se repite el recuento de 176 de 264, con las mismas 61 filas (R9591). **Corregidas las masas de los dobletes** (R9706): son 2834, 770 negativos, y el menor vale 0,0104, no 0,03; en las 184 cuerdas sin direcciones que caen, el menor es 0,11, no 0,14. El reparto de las 193 no cambia; el menor campo encendido es 0,003 M_s, no 0,006. **Integración 47 (R9793):** a todos los tamaños les faltaba un factor √2. Con él y las masas exactas, el mayor de cada cuerda va de 0,04 a 3,1 M_s y el menor de todos es 0,004; pasan de 0,3, fuera del alcance del cálculo, 101 cuerdas de 191. Las conclusiones no cambian.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9580 a R9592, solo propuestas. Continúa [origin-22.md](origin-22.md) y [nosusy-htypes.md](nosusy-htypes.md). Un autor, sin revisar. Un lazo, dilatón suelto.

**Respuesta corta.** La media vuelta deja todo fijado, pero también lo deja muerto. Demuestro que en esa clase **cada** escalar sin masa es, él solo, una dirección plana. Si su masa² es negativa, la energía cae sin freno. Si es positiva, el campo se queda en cero. No hay caso intermedio, así que ningún Higgs da masa a W, Z, quarks ni leptones. Las tres familias sí caben: hay una cuerda con el Modelo Estándar y tres familias netas. Con giro de orden 3 el caso intermedio existe, pero lo que se enciende vale centésimas o décimas de la escala de cuerda M_s, no 10⁻¹⁵.

**Palabras.**

- Todas las cuerdas tienen D = 4 y ninguna supersimetría. El *giro derecho* actúa solo en el lado derecho de la cuerda.
- *Media vuelta*: ángulos (½, ½, ½) en los tres planos derechos. *Orden 3*: (⅓, ⅓, ⅓).
- *Encender* un campo es que tome un valor distinto de cero en el vacío.
- *Plana*: la energía no cambia a lo largo de ella antes de contar correcciones cuánticas. *Pendiente*: la masa² a un lazo a lo largo de ella.
- *D²*: el freno que ponen las fuerzas de gauge, un término cuártico.
- *Punto derecho*: el retículo de los momentos derechos (D₆, D₄A₁² o A₁⁶).
- *Sectores pares*: estados creados por potencias pares del giro. *Girados*: por potencias impares.

Las masas² van en unidades de g²M_s²/(96π²).

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumba** | **¿Buscado?** |
|---|---|---|---|
| D = 4, media vuelta de los tres planos, sin giro izquierdo | todo escalar sin masa es corriente izquierda × fermión libre derecho; por tanto es plano él solo, a todo orden en el árbol | un escalar en un sector girado, o sin su pareja −k derecha | Sí: 164 456 estados en 260 espectros, ninguno |
| Lo mismo, y un vacío donde nada cae | **nada está encendido**: ni Higgs, ni masas de quarks y leptones, ni rotura de los U(1) de más | un escalar negativo con freno cuártico propio | Es demostración |
| Lo mismo | **ningún** fermión sin masa puede ganarla en teoría de perturbaciones, tampoco la materia extra | un término de masa invariante | Sí: ninguno en los tres puntos ni en los 260 espectros |
| Lo mismo, y tres familias exactas | punto **A₁⁶**, y cada especie con un neto girado de 3 módulo 4 | tres familias en D₆ o D₄A₁² | Es demostración; lista de puntos completa |
| Orden 3, lista de N(E₆⁴) − A₂ con familias | en cada una de las 191 cuerdas donde algo se enciende, algo vale 0,04 M_s o más | una con todos sus valores muy pequeños | Sí: lista completa |

**Impuestos y no deducidos:** D = 4, el tipo de giro, el Modelo Estándar y las tres familias.

## 1. La condición correcta

Hay dos clases de escalar, y solo una mata.

- **(i) Planos a todo orden.** Con pendiente negativa la energía baja sin freno. Es fatal.
- **(ii) Frenados por D².** Con masa² negativa se encienden y se paran en |φ|² ≈ |m²|/w², con w la carga. El valor está calculado y no se elige.

**Enunciado.** La energía V = Σ mᵢ² tᵢ + ½|Σ wᵢ tᵢ|², con tᵢ = |φᵢ|² ≥ 0, tiene suelo exactamente cuando toda combinación con Σ wᵢ tᵢ = 0 tiene pendiente ≥ 0. Equivale a que exista un vector ξ con mᵢ² + ξ·wᵢ ≥ 0 para todos. *Simbólico (dualidad lineal).* Si la pendiente es exactamente cero, un lazo no decide.

**¿Un U(1) con cargas de un solo signo levanta siempre?** Sí, para los campos que llevan esa carga: ninguna combinación de ellos anula D. No protege a los que tienen carga cero. En la lista, 53 de 3187 cuerdas no tienen ninguna dirección plana.

**El recuento.** `nosusy-htypes` ya aplicaba esta condición en sus 540 cuerdas. La condición estricta, «todos positivos», solo se usó para las cuerdas A y B. No se tiró ninguna cuerda buena por eso.

| condición, orden 3 | cuerdas | con tres familias | con masas permitidas, H que confina y nada protegido |
|---|---:|---:|---:|
| estricta: todos positivos | – | 2 | 0 |
| **correcta**: toda dirección plana sube | 540 | 193 | **0** |
| dejando que W = a b c x frene las de cuatro clases | 950 | 362 | **0** |
| las 211 de cargas enteras | – | 211 | **0** |

**Qué se enciende en las 193:**

| resultado | cuerdas |
|---|---:|
| nada (A y B) | 2 |
| se encienden solo campos neutros; el Modelo Estándar queda entero | 7 |
| se rompe el color | 110 |
| el color aguanta y se rompe el electromagnetismo | 74 |
| **queda justo color + electromagnetismo, como en nuestro mundo** | **0** |

En las 7 el rango baja entre 1 y 10. Eso rompe algunos U(1) de más, pero queda materia extra sin masa. *Numérico; las masas tienen error de 0,1 a 1.*

**El tamaño.** El valor mayor de cada cuerda va de 0,04 a 3,1 M_s; el menor de todos es 0,004 (*corregido, ver la nota*). No depende de g. Los de más de 0,3 ya están fuera del cálculo.

## 2. Un Higgs ligero no sale de un punto fijo

El W y el Higgs medidos piden |m²| ≈ 10⁻²⁷ en estas unidades, para M_s ≈ 10¹⁷ GeV. Miré todos los dobletes de Higgs de la lista de orden 3.

| | toda la lista | cuerdas donde lo plano sube |
|---|---:|---:|
| cuerdas con doblete | 846 | 184 |
| dobletes | 2818 | 656 |
| negativos | 768 | 121 |
| menor valor de abs(m²) | 0,03 | 0,14 |
| mediana de abs(m²) | 29 | – |

Los valores se reparten sin acumularse en cero. Con esa densidad harían falta del orden de 10²⁸ cuerdas para acertar 10⁻²⁷ por casualidad. Los cuatro menores están dentro del error; no sé su signo. *Numérico el recuento, heurística la extrapolación.*

**Lectura.** Es el problema de la jerarquía, con una vuelta de tuerca. Si todo está fijado, no queda ningún número que ajustar: la masa es la que sale. **«Todo fijado a un lazo» y «Higgs ligero» no van juntos** salvo cancelación exacta, y no veo simetría que la dé. Esto afecta a las dos clases.

**¿Y una fuerza oculta en lugar del Higgs?** Los escalares pesados dejarían masas de quarks de tamaño Λ³/m². Con Λ ≈ 1 TeV y m ≈ 10¹⁶ GeV salen unos 10⁻²³ GeV. El quark top pesa 173. *Heurístico, con dinámica parecida a la del color.*

## 3. Por qué en la media vuelta no existe la clase (ii)

1. Un sector girado empieza en energía derecha +¼: no da escalares sin masa.
2. En los sectores pares el lado derecho no está girado. Un escalar sin masa tiene peso derecho ½, y un campo derecho de peso ½ es un fermión libre ψ. El izquierdo tiene peso 1: es una corriente J.
3. La media vuelta lleva el momento derecho k a −k. La diferencia, 2k, está en el retículo derecho porque ahí todo es de orden 2. Por eso los estados que sobreviven son J × ψ con ψ **real**: siempre van juntos +k y −k.
4. Un solo J hermítico por un solo ψ real es exactamente marginal. Moverlo es una rotación del retículo que mezcla izquierda y derecha. La energía de árbol no cambia nunca.

En la fórmula cuártica se ve igual: el freno es |[φᵢ, φⱼ]|² entre direcciones derechas **distintas**, y un campo solo conmuta consigo mismo. *Simbólico. Los pasos 1 a 3, comprobados además en 206 + 15 + 39 espectros.* El número de direcciones reales por campo es 6 en D₆, 2 o 4 en D₄A₁² y 2 en A₁⁶.

**Con orden 3 no pasa:** un campo girado con una carga no trae la contraria en la misma dirección, y D² lo frena.

**Consecuencias.**

- La condición «todas positivas» de origin-22 es la correcta aquí, no demasiado estricta. Las 163 cuerdas de su muestra con algún escalar negativo caen de verdad. Las 22 positivas no encienden nada.
- Todos los U(1) siguen vivos, salvo uno si es anómalo. En las 22 estables hay de 1 a 6; en A₁⁶, de 8 a 18.
- Queda fuera un mínimo **lejano**, a distancia de orden M_s, al que ruede una dirección negativa. Podría romper U(1) y dar masa a materia extra. No daría un Higgs ligero, por la sección 2.

**Una pista a favor, encontrada después y no reservada.** Si algo hiciera ligero al doblete, esta clase obliga a que su acoplo cuártico sea **cero** a la escala de cuerda, en el árbol. El Higgs medido, extrapolado sin materia nueva, da un cuártico cercano a cero a una escala entre 10⁶ y 10¹⁸ GeV (arXiv:1204.2551, resumen). La idea ya es conocida allí, con una simetría de desplazamiento. Lo que añade esta clase es que no hay que suponerla. *Heurístico; no explica por qué sería ligero, y la materia extra cambia la extrapolación.*

## 4. Los fermiones tampoco ganan masa

**Media vuelta.** Un término de masa une dos fermiones izquierdos. Hay tres casos, y los tres fallan:

- **Dos de un mismo sector par.** Están en el mismo espinor derecho, de 4 componentes. El producto 4 × 4 no contiene ningún invariante bajo las reflexiones pares del retículo derecho, que son simetrías de la cuerda.
- **Dos girados.** Todos los izquierdos vienen de la misma potencia del giro, la 3. Dos suman 6, que no es 0 módulo 4.
- **De sectores distintos.** La potencia del giro se conserva y tampoco suma 0.

*Simbólico; el espinor, comprobado en los tres puntos, y la potencia, en los 260 espectros.* En la cuerda de cuatro familias de origin-22, las 20 parejas 5 + 5̄ sobrantes quedan así sin masa.

**Orden 3 sin nada encendido.** Lo mismo, y para **todos** los fermiones. Los no girados fallan por la simetría de girar un solo plano un tercio. Los girados de una misma mitad vienen de una sola potencia del giro y no suman cero. Las dos mitades no se mezclan. *Simbólico; las potencias, comprobadas en A y B.*

> En A y B **ningún** fermión sin masa puede ganarla en teoría de perturbaciones, tampoco los que tienen pareja de carga opuesta. Corrige a la baja `nosusy-htypes`, que contaba como emparejables los de cargas opuestas.

## 5. Familias por sector

El lado derecho tiene que ser un retículo par de rango 6 donde la media vuelta no mueva ninguna clase. Solo hay **tres**: D₆, D₄A₁² y A₁⁶. *Simbólico; el paso de D₆ a D₄A₁² comprobado con los 63 subretículos.*

Para cada especie x (Q, u, d, L, e):

    neto(x) = 4 a(x) + c b(x)

* 4 a: sectores pares, siempre en cuatro copias.
* c: copias giradas, 4 en D₆, 2 en D₄A₁² y 1 en A₁⁶.

En D₆ y D₄A₁² el neto es siempre par. **Tres exige A₁⁶ y materia girada en las cinco especies**, con neto 3, −1, 7… No basta con que una familia venga de un sitio y el resto de otro.

**Yukawas.** El Higgs está en la potencia 2. Las dos partículas que une suman 2 módulo 4: una de potencia 0 con una de 2, o dos giradas. Una Q sin girar y una u girada no pueden.

**k_Y.** La escalera de siempre: 17/3, 29/3… con cargas enteras, menos 2z² si un grupo oculto ata las fraccionarias. No depende del lado derecho.

## 6. Filtros

Uso los espectros ya guardados de origin-22, sin sorteos nuevos. Son una muestra de semilla fija, no una lista completa.

| filtro | D₆ | D₄A₁² | A₁⁶ |
|---|---:|---:|---:|
| espectros sin taquión | 206 | 15 | 39 |
| puede tener tres familias | 0 | 0 | 39 |
| índice 3 en los quarks (3,2) | – | – | 8 |
| hipercarga con tres familias completas | – | – | **1** |
| y todos los escalares positivos | – | – | **0** |

En tres de los ocho de índice 3 la búsqueda de hipercarga se cortó antes de acabar. En los otros cuatro no hay ninguna.

**La superviviente**, número 41 de `origin22_points.json` (A₁₁D₇E₆). Grupo SU(3)² × SU(2)⁶ × U(1)¹², k_Y = 29/3, sen²θ = 0,094 a la escala de cuerda. Ninguna carga fraccionaria sin masa. Admite dos hipercargas; doy la primera.

| especie | potencia 0 | potencia 2 | girados | neto |
|---|---:|---:|---:|---:|
| Q | 4 | 0 | −1 | **3** |
| u | 0 | 0 | 5 − 2 | **3** |
| d | 0 | −4 | 10 − 3 | **3** |
| L | 0 | 8 | 14 − 19 | **3** |
| e | 0 | 0 | 54 − 51 | **3** |

Falla por tres motivos independientes:

1. **Cae.** De sus 264 escalares, 176 tienen masa² negativa. Va de −52,9 a +30,3, y la peor es neutra bajo el Modelo Estándar.
2. **Sus quarks no pueden tener masa.** Las Q vienen de la potencia 0 y las u y d de los girados: 0 + 3 + 2 no es 0 módulo 4.
3. Sobra materia, y por la sección 4 se queda sin masa.

**Sus dobletes de Higgs.** Hay seis valores de masa² con la primera hipercarga: −19,4, −10,9, −10,1, +0,6, +6,5 y +6,8. Los negativos caen; los positivos no se encienden.

## 7. Observables reservados

Escritos antes de calcular (commit 16fa4e8a).

| reservado | resultado |
|---|---|
| orden 3: qué rompe lo encendido en las 193 | color en 110, electromagnetismo en 74, solo U(1) de más en 7, nada en 2; electrodébil correcto en **0** |
| orden 3: menor abs(masa²) de un doblete | 0,03, dentro del error; ningún cero exacto identificado |
| orden 3: valor/M_s | el mayor de cada cuerda, de 0,04 a 3,1 (*corregido*). H3 falla a la letra: algunos campos sueltos bajan a 0,004 |
| media vuelta: U(1) en las 22 positivas | de 1 a 6 |
| media vuelta en A₁⁶: tres familias completas | 1 de 39 |
| signo de sus dobletes | tres negativos y tres positivos |

**Cuenta de números.** Elegidos: ninguno en los cálculos; impuestos los de la tabla inicial. Medidos y reproducidos: **ninguno**.

## 8. Veredicto

La media vuelta de los tres planos derechos, sin giro izquierdo, queda **cerrada como nuestro universo** en teoría de perturbaciones: no puede dar masa a W y Z con un Higgs, ni a sus fermiones. El fallo no está en la lista de cuerdas, sino en la clase. Sigue sirviendo como laboratorio de la selección de D = 4.

**La lección general** toca al lugar 1. «Todo fijado a un lazo» y «hay masas» tiran en sentidos opuestos. Un criterio que seleccione D = 4 exigiendo que nada se mueva selecciona mundos sin masas. El criterio tiene que dejar encender algo de clase (ii).

## 9. Límites

- Un lazo, y el dilatón suelto.
- El cierre no cubre giros izquierdos, ni la media vuelta combinada con otros giros derechos (Z₂ × Z₂, (¼, ¼, ½)).
- No cubre un mínimo lejano, a distancia de orden M_s, ni la dinámica fuerte de un grupo oculto. Doy un argumento de tamaño contra ambos, no una prueba.
- La ausencia de términos de masa es perturbativa y usa simetrías discretas exactas del punto. No miré efectos no perturbativos.
- En la lista de orden 3 el freno es solo la parte de D² que va con las cargas. Si dos campos encendidos difieren en una raíz falta un término.
- Los 39 espectros en A₁⁶ son una muestra. El «1 de 39» no es una probabilidad.
- Los programas de masas de la media vuelta son de `origin-23`, que aún no ha terminado su propia revisión.
- El resumen de arXiv:1204.2551 es lo único que leí de ese artículo.

## 10. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9580 | symbolic | *With m^2.t + D^2/2 the one-loop potential near a point is bounded below exactly when every D-flat direction has non-negative slope, that is when a vector xi exists with m_i^2 + xi.w_i >= 0 for every scalar; charges of one sign under a U(1) lift every direction that carries it* |
| R9581 | symbolic | *Half turn of all right planes without left turn: every massless scalar is a left current times a real right free fermion, hence an exactly flat direction by itself; a negative one-loop mass squared is always a runaway* |
| R9582 | numerical | *R9581 checked in 260 stored spectra at the three right points: 164456 scalar states, none in odd powers of the turn, all in real right directions* |
| R9583 | symbolic | *In a vacuum of that class where nothing falls no scalar has a value: no electroweak breaking by a Higgs field, and every U(1) stays except one anomalous one* |
| R9584 | symbolic + numerical | *In the same class no massless fermion can gain a mass in perturbation theory: spinor bilinears have no invariant at the three right points, and all left-handed twisted fermions come from one power of the turn* |
| R9585 | symbolic + numerical | *The same holds for order-3 strings at a point with nothing turned on, so in the two strings of R9487 all extra matter stays massless, also pairs with opposite charges* |
| R9586 | symbolic | *The right lattice of the half turn without left turn is D6, D4 + A1^2 or A1^6; three net families need A1^6, and every species then needs a twisted net number equal to 3 mod 4* |
| R9587 | numerical | *Order-3 list, 193 strings with three families and no falling flat direction: what turns on breaks colour in 110, electromagnetism in 74, only extra U(1)s in 7, nothing in 2; in none is colour plus electromagnetism left after electroweak breaking* |
| R9588 | numerical | *In each of the 191 strings where something turns on, some field reaches 0.03 M_s or more, independent of the coupling* |
| R9589 | numerical | *2818 one-loop masses squared of Higgs doublets in 846 order-3 strings: 768 negative, median size 29, smallest 0.03 in units g^2 M_s^2/(96 pi^2), no accumulation at zero* |
| R9590 | heuristic | *A point with everything fixed at one loop has no number left to tune, so a light Higgs needs an exact cancellation; the measured value corresponds to 1e-27 in the units of R9589* |
| R9591 | numerical | *One stored half-turn string at A1^6 has the Standard Model group, whole charges, k_Y = 29/3 and three complete net families; 176 of its 264 scalars have negative one-loop mass squared and its quark Yukawa couplings are forbidden* |
| R9592 | heuristic | *In the half-turn class the tree-level quartic coupling of a Higgs doublet vanishes along its flat direction at the string scale, without assuming a shift symmetry* |

R9593 a R9599: libres. Dependencias: R9580 y R9587 usan R9484 y R9486; R9581 usa R9522; R9585 corrige el alcance de R9487 y R9488; R9586 usa R9527 y R9528; R9591 usa R9530.

## 11. Para el mapa

| nombre | estado | razón |
|---|---|---|
| Media vuelta de los tres planos (D₆, D₄A₁², A₁⁶), como nuestro universo | descartado | ni Higgs encendido ni masas de fermiones |
| La misma, como ejemplo de D = 4 con todo fijado | vivo | origin-22 no cambia |
| Cuerda 41 de A₁⁶, tres familias del Modelo Estándar | descartado | cae y sus quarks no pueden tener masa |
| Cuerdas A y B de orden 3 | en reserva | mínimos a un lazo, pero ningún fermión puede ganar masa |
| Orden 3 con campos frenados por D² | abierto | es donde sí se enciende algo; hoy, a escala de cuerda |

## 12. Qué se ejecutó

Con las listas FLAT y SCAN de `nosusy-htypes` (sección 11 de su informe).

```
python nosusy_half_order3.py vacua FLAT.json SCAN.json COEF.json OUT.json      # 35 s
python nosusy_half_order3.py doublets FLAT.json SCAN.json COEF.json OUT.json   # unos 10 min
python nosusy_half_points.py flat    y    even                                 # 2 min cada uno
python nosusy_half_points.py content OUT.json                                  # 2 min
python nosusy_half_sm.py masses CONTENT.json TABLES.npz OUT.json               # 8 min, necesita origin23_torus.py
python -m pytest -o addopts= -q nosusy_half_test.py                            # 6 pruebas, pasan
```

`ruff` pasa. No ejecuté la batería general ni Lean. **Error mío, corregido:** la primera búsqueda de hipercargas contaba U(1) que no existían, porque algunos retículos usan coordenadas de más.

## 13. Siguiente paso exacto

Sobre papel, con el giro de orden 3: ¿puede una simetría derecha obligar a que la masa² a un lazo de un doblete sea **exactamente cero** mientras las demás son positivas? Por la sección 2 es la única puerta que queda a un Higgs ligero en un punto fijo. Empezar por la condición de que los recuentos de R9484 de ese doblete se anulen uno a uno. Si se demuestra que solo se anulan con supersimetría, la vía sin supersimetría queda cerrada para el lugar 3 a este orden.

— opus-5.5-high (Opus 5.6)

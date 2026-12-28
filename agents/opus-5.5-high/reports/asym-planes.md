# asym-planes: tres copias de Q en los tres planos, sin giro de la izquierda

> **Nota (integración 43, 28 de diciembre de 2026).** M20 y M21 quedan **descartados** como modelos de nuestro mundo ([asym-planes-2.md](asym-planes-2.md)): charm igual a top para cualquier dirección de los campos encendidos (R9545) y las fuerzas no se juntan. a 23 cae, a 17 queda apartada y solo c 45 (M25) sigue abierta. La tensión de R9451 tiene ya causa (R9550).

> **Nota (integración 42, 28 de diciembre de 2026).** Registrado como R9440 a R9452. Repetidas las 7 pruebas dirigidas: pasan. **Donde el texto dice «vacío» léase «solución de D = 0»:** F = 0 no está resuelto. Etiquetas: A5⁴D4 b 14 es **M20** y A5⁴D4 a 16 es **M21**. **Visto al integrar** (`asym_planes_hidden_d.py`): el informe resuelve D = 0 en las 22 direcciones que conmutan; se cumple también con todos los generadores ocultos, con los 38 estados de M20 y con 31 de los 35 de M21, con las mismas masas. En M20 pueden pesar además todos los estados de carga ±1/2. La paridad es una simetría de gauge, exacta a todo orden, y sus anomalías de color y débil son pares en las dos.

Línea opus-5.5-high (Opus 5.6), 28 de diciembre de 2026. IDs R9440–R9459. Rama `opus-5.5-high/asym-planes`. Sitio 4, unido al sitio 1.

## Resultado

1. **El color NO está obligado a vivir en un grupo mayor.** Lo obliga la componente E6 (y E7, E8, D_n con n ≠ 5) de la red izquierda. En una componente A_n con n ≥ 4 el color y la fuerza débil salen como grupos simples separados, y las Q de los planos son **siempre exactamente tres** (*simbólico, enumeración completa*).
2. He resuelto todas las cuerdas de esta clase (276 tipos, punto derecho E6). Hay tres familias exactas con SU(3)×SU(2)×U(1)_Y desde el principio, **también con k_Y = 5/3**, el valor de la unificación habitual (*numérico*).
3. **Mejor esqueleto por limpieza: A5⁴D4 b, número 14 (k_Y = 8/3).** De carga entera solo hay tres familias, tres pares de d y un par de Higgs por plano. Hay un vacío con D = 0 donde el grupo que queda es exactamente SU(3)×SU(2)×U(1)_Y, un SU(2)³ oculto y un Z2 discreto: la paridad de materia. Todas las masas y mezclas están permitidas por las cargas.
4. **Mejor k_Y: A5⁴D4 a, número 16 (k_Y = 5/3).** Q, u y e son los tres planos; d y L salen de los puntos. También tiene paridad de materia exacta y masa para todos los pares sobrantes, pero la paridad es parte de un U(1) que sigue vivo. Sus cargas son las del U(1)_χ de SO(10), sin haberlo impuesto.
5. **Los dos fallan en un observable reservado antes de mirar.** El top sale a orden cúbico, pero la matriz de los quarks de arriba es ε_ijk h_k, con valores (0, m, m): **m_c = m_t** al primer orden. Tampoco está protegido el Higgs: μ aparece con 2 vevs. No son modelos de nuestro mundo; son esqueletos con las cargas correctas.
6. **La tensión que queda:** entre los vacíos con paridad y masa para todos los pares, los de k_Y ≤ 8/3 tienen siempre el top hecho solo de planos (m_c = m_t). Los que lo evitan tienen k_Y ≥ 11/3.
7. La media vuelta exacta, la única que protege un solo par de Higgs, solo cumple todo en A5⁴D4 c 36, con k_Y = 17/3 y siempre con pares sobrantes sin masa.

## Impuesto / deducido / contraejemplo

| Afirmación | ¿Impuesta o deducida? | Contraejemplo que la tumbaría | ¿Buscado? |
|---|---|---|---|
| La derecha gira (1,1,1)/3 y la izquierda no gira | impuesta | – | – |
| Punto derecho E6 (determinante 3) | impuesta | – | A2³ solo razonado |
| Color y SU(2) débil simples desde el principio | impuesta | – | – |
| Las Q de los planos son tres, ni una más, en A_n (n ≥ 4) | **deducida** | un V de orden 3 en A_n con otra cuenta | sí, todos los V hasta A12, D9, E8 |
| E6, E7, E8 y D_n (n ≠ 5) no sirven; D5 da seis | **deducida** | un V de orden 3 que lo haga | sí, todos |
| Tres familias exactas | elegida entre las 276 (se da en 57 tipos con cargas en mitades) | – | – |
| k_Y = 5/3 | elegida; aparece en 30 hipercargas de 14 tipos, solo una con las mitades confinables | – | sí, hasta k_Y = 17/3 |
| k_Y ≤ 8/3 con paridad y masas ⇒ top solo de planos | observada, no demostrada | un vacío con k_Y ≤ 8/3 y u o H_u en los puntos | en parte: 40 vacíos por paridad y con límite de tiempo |
| Cargas U(1)_χ de SO(10) en el número 16 | **deducida** | otra carga en algún estado cargado | sí, todos los estados |
| Paridad de materia exacta | deducida del vacío, el vacío es elegido | un término udd, QdL, LLe o LH_u permitido | sí, a todo orden (forma de Smith) |
| m_c = m_t al primer orden si Q, u y H_u son los tres planos | **deducida** | un término UUU con parte simétrica | sí, el tensor es único (ε) |
| La media vuelta deja 2+1 copias en un punto fijo | **deducida** | anomalías mixtas que no cuadren | sí: cuadran en las 270 cuerdas |
| Un solo Higgs ligero | **no conseguida** en 14 ni en 16 | – | – |

## 1. Por qué el color parecía obligado

La izquierda no gira, así que todo el grupo está a nivel 1 y sus raíces son vectores de la red izquierda. Una Q de los planos es una raíz que une una raíz del color con una de SU(2). Por tanto color, SU(2) y Q viven en **la misma componente simple** de la red. Un giro de orden 3 dentro de una componente se escribe con etiquetas de Kac (enteros s_i ≥ 0 con Σ m_i s_i = 3), y la lista es finita. La he recorrido entera:

| Componente | Clases de Q de los planos con color y SU(2) simples |
|---|---|
| A_n, n ≥ 4 | 1 (tres Q) |
| D5 | 2 (seis Q) |
| D4, D6 a D9, E6, E7, E8 | ninguna |

En N(E6⁴) todas las componentes son E6: por eso los 212 casos tenían el color dentro de algo mayor. Era una propiedad de esa red, no de la idea. En E6 el giro SU(3)³ sí deja el color simple, con SU(2) dentro de otro SU(3); un vev neutro de tipo (1,3,3̄) lo rompe sin tocar las copias, porque las copias son de la derecha (*argumento, no calculado aquí*).

Con un segundo elemento h de orden 2 que quita la supersimetría hay más opciones (A_n: 1; D5 a D8: 1 o 2; E6: 1, 2, 3; E7: 3 o 4; **E8: solo 6**).

## 2. Las ecuaciones y su solución

Red izquierda: complemento de un A2 en una red de Niemeier. V = x/3 con x² ≡ 0 mod 6 y, en el A_n elegido, x = (0,0,0; 1,1; 2,…,2). Hipercarga: un vector w ortogonal a las raíces no abelianas ocultas, w·p entero (o semientero) para todo p sin masa, k_Y = 2w² − 7/3. Es un problema de vectores cortos en una red: la lista es completa hasta k_Y = 17/3.

| Red | tipos | con tres familias exactas (cargas en mitades) |
|---|---|---|
| A5⁴D4 (tres sitios del A2) | 24, 24, 51 | 8, 8, 16 |
| A7²D5² (tres sitios; los dos primeros parecen el mismo) | 69, 69, 7 | 11, 11, 2 |
| A9²D6 | 22 | 1 |
| A11D7E6, A15D9 | 8, 2 | 0, 0 |

- **Cargas enteras en todos los estados sin masa:** k_Y = 17/3 casi siempre, 11/3 en dos. Nunca 5/3.
- **Cargas en mitades:** hay soluciones exactas con k_Y = 5/3, 8/3, 11/3, 14/3 y otras. Para que las mitades se confinen hace falta un elemento del centro de los grupos ocultos que las compense todas (condición exacta). pasa en 161 hipercargas; 83 de ellas tienen además D = 0 sin romper el grupo que confina. **Con k_Y = 5/3 pasa una sola**: A5⁴D4 a, 16. (Que el grupo confine de verdad es una suposición.)

## 3. El caso 16: A5⁴D4 a, k_Y = 5/3

Grupo SU(3)×SU(2)×U(1)_Y × [SU(2)⁵×SU(4)²×U(1)s]. Contenido (cada clase son tres copias; U = planos, T = puntos):

| | Q | u | e | d | d̃ | L o H_d | H_u |
|---|---|---|---|---|---|---|---|
| clases | U | U | U | 4 T | 3 T | 3 T | U, T |

Cuentas independientes: las anomalías lineales y cúbicas de las 22 direcciones de la izquierda están todas en la proporción 1/12 (un solo axión) y la hipercarga no tiene anomalía.

**Vacío** (regla escrita antes de mirar: más direcciones encendidas, luego más estados, luego el primero de la lista): 12 direcciones, 35 estados encendidos. De 992 conjuntos de vevs compatibles con la paridad, 151 tienen D = 0 y 34 dejan además masa para todos los pares. Los estados de carga ±1/2 pueden recibir masa todos (rango 16 de 16).

| Término | menor número de vevs permitido por las cargas |
|---|---|
| top: Q u H_u | **0** |
| tau: e L H_d | 1 |
| bottom: Q d H_d | 4 |
| μ: H_u H_d | 2 |
| udd, QdL, LLe, LH_u | prohibidos a todo orden |
| QQQL | 9 |
| uude | 5 |
| masa de Majorana LH_uLH_u | prohibida mientras viva el U(1)_χ |

«Permitido» no es un valor: ningún coeficiente está calculado y F = 0 no está resuelto.

**Observables reservados** (lista subida antes de mirar, commit c6db53de):

| Observable | Sale | ¿Bien? |
|---|---|---|
| grado del top | 0 (cúbico) | sí |
| m_c/m_t | **1** al primer orden | **no** (medido, unas milésimas a escala alta) |
| m_s/m_b | sin predicción: depende de la dirección de los vevs | – |
| V_cb | sin predicción, por lo mismo | – |
| primer operador de protón | uude con 5 vevs; los renormalizables, prohibidos | sí en cuanto a cargas |
| exóticos que las cargas dejan sin masa | ninguno, pero μ tampoco está protegido | a medias |
| ¿se juntan las tres fuerzas? | no a un bucle con acoplamiento débil: desde 2·10¹⁶ GeV hasta la escala de la cuerda (ln ≈ 2,9) 1/α₁ y 1/α₂ se separan unas 2,6 unidades de unas 25, y los pares sobrantes de d y L no lo arreglan | no |

El porqué de m_c = m_t vale para cualquier cuerda de esta clase, no solo para esta: el acoplamiento de tres campos de los planos es siempre ε_ijk (los tres planos distintos), y una matriz antisimétrica de 3×3 tiene valores (0, m, m). **Si Q, u y H_u son los tres planos, charm y top salen iguales.** Lo mismo daría m_s = m_b con d y H_d en los planos. La condición útil para seguir es: las copias de Q en los planos, pero u o el Higgs que da masa al top en los puntos.

**Segundo tipo de vacío del mismo caso** (mirado después, no es el de la regla; 10 de los 34): aparece un Z2 exacto más. Prohíbe la masa de tres pares H_u, H_d y de tres pares de d, y también QQQL y uude a todo orden. Lo que queda ligero es una familia de tipo 27 de E6 por cada plano. No es un modelo sano tal cual: el d extra ligero se acopla a la vez a u d (1 vev) y a Q L (4 vevs), así que su intercambio desintegra el protón.

El U(1)_χ sobrevive sin masa. Romperlo con el neutrino derecho (carga −5) rompe también la paridad; el espectro no tiene un singlete de carga ±10 que conserve la paridad.

## 4. La media vuelta y el Higgs

La media vuelta g cambia de signo los tres planos de la derecha y actúa por la izquierda con una involución s. Protege μ porque los tres Higgs de un punto se parten 2+1.

- **Signo comprobado:** la condición de un solo axión pide que las anomalías mixtas de g coincidan módulo 2. Con la elección usada coinciden en las 270 cuerdas en las que s es de verdad una simetría; con el signo contrario fallan. En las redes donde s intercambia dos componentes el levantamiento tiene orden 4; al principio no lo tuve en cuenta y fallaban 18.
- **Regla de cuenta** (*deducida*): una clase de puntos fija por s da copias 2+1 y un par intercambiado da 3+3. Para tener masa en las tres familias, u, d y e no pueden tener **exactamente una** clase fija (contando también las de los pares sobrantes), y los dobletes necesitan **al menos una**. No depende del elemento de gauge que se añada a g.
- **Resultado:** con órdenes 2 y 4, solo A5⁴D4 c 36 cumple las clases con D = 0 (k_Y = 17/3, y también cumple las clases una hipercarga de k_Y = 11/3 con mitades, pero su D = 0 rompe el grupo que las confina). El 21 cumple las clases pero no tiene D = 0. El 16 falla por d: una sola clase fija.
- **Vacíos del 36:** 768, y en ninguno se van todos los pares. El mejor grupo (144) deja 2 pares de dobletes y 6 de e. En él el top aparece con 1 vev y Q d H_d puede aparecer sin ninguno (planos: m_s = m_b). udd aparece con 7 vevs: sin paridad, el protón no está protegido. Paridad y media vuelta juntas dan D = 0 imposible.

## 5. Paridades de gauge en todas las cuerdas y el caso 14

**Un elemento de gauge no puede proteger un solo Higgs** (*deducido*): cada clase viene tres veces, así que si distingue algo distingue tres pares. Pero sí puede proteger el protón. He resuelto de forma exacta los elementos de orden 2, 3 y 4 con las clases de la paridad de materia y otras parecidas, y he pedido D = 0 y masa para todos los pares. Lo cumplen **16 cuerdas** (21 parejas de cuerda y k_Y):

| k_Y | cuerdas | top |
|---|---|---|
| 5/3 | A5⁴D4 a 16 | solo planos |
| 8/3 | A5⁴D4 b 14 | solo planos |
| 11/3 | A5⁴D4 a 16, 17, 18, 23; b 10; c 28, 36, 43, 45; A7²D5² a 35, 58, 59 | en 9 de las 12, u y H_u de los puntos |
| 14/3 y 17/3 | A5⁴D4 a 9, 18, 23; b 9, 10, 14, 17 | de los puntos |

El Z3 y el Z4 que prohíben los cinco términos peligrosos a la vez (udd, QdL, LLe, QQQL, uude) existen en b 14 y en a 23. En b 14, en los dos casos, parte de los estados de carga ±1/2 se queda sin masa. La búsqueda tiene límite de tiempo: un «sí» es exacto, un «no» no demuestra nada. En A5⁴D4 c, A7²D5² y A9²D6 solo miré k_Y ≤ 11/3 y los patrones Z2 y Z3 (1, 2). A7²D5² b no se repitió porque parece la misma cuerda que a.

**A5⁴D4 b, 14.** Grupo SU(3)×SU(2)×U(1)_Y × [SU(2)⁵×SU(3)²×U(1)s]. Las clases (tres copias cada una) son Q, u, H_u de los planos y e, dos d, una d̃ y dos dobletes L/H_d de los puntos. No hay más estados de carga entera con carga distinta de cero. Los de carga ±1/2 llevan todos carga del centro de SU(2)³.

Vacío elegido con la misma regla: 15 direcciones, 38 estados. Las 22 direcciones se reparten así: 15 rotas, 3 de color y SU(2) débil, 1 de hipercarga y 3 del SU(2)³ que confina. No sobra ningún U(1).

| Término | vevs mínimos |
|---|---|
| Q u H_u | 0 |
| e L H_d | 0 |
| Q d H_d | 1 |
| μ, y masa del d sobrante | 2 y 2 |
| QQQL, uude | 6 y 6 |
| masa de Majorana LH_uLH_u | 13 |
| udd, QdL, LLe, LH_u | prohibidos a todo orden |

Falla en lo mismo que el 16: m_c = m_t al primer orden y μ sin proteger. Y k_Y = 8/3 pide sin²θ_W = 3/11 a la escala de la cuerda, lejos de lo que sale con acoplamiento débil. No he calculado sus correcciones de umbral.

El μ de los tres pares es una matriz 3×3 hecha con dos campos de los puntos distintos. Un par ligero pide que su determinante sea cero: es una condición sobre los vevs, no una consecuencia.

## 6. ¿Es el mismo objeto que en el origen (1005 y 1114)?

| Hipótesis | Origen (nada cae) | Masas (tres copias de Q) |
|---|---|---|
| Giro de 1/3 en los tres planos derechos, ninguno en la izquierda | sí: quita los campos de tamaño y forma | sí: da las tres copias. **Es la misma hipótesis** |
| Punto derecho E6 | sí | sí. La misma |
| Red izquierda | E8×E8×E6 | A5⁴D4 o A7²D5². **Choca:** en E8 no hay tres Q con color y SU(2) simples (0 clases sin h, 6 con h) |
| Supersimetría | no (h la quita) | sí en todo lo calculado aquí. **Choca** |
| Escalares neutros con vev | no debe haber ninguno que caiga | hacen falta: D = 0 y las masas. **Choca** |

Las dos líneas comparten la causa (la derecha gira y la izquierda no), pero no la misma cuerda: 1005 y 1114 no pueden dar estas tres Q. La pregunta común que queda es si alguna de las 276 cuerdas, con h y sin supersimetría, cumple la condición de origin-20. **No lo he calculado.**

## Correcciones mías durante la tarea

- Di por buena una solución con trialidad bariónica y media vuelta en A7²D5² 48 y A5⁴D4 36. Era un error: el elemento no era neutro bajo color y SU(2) débil. Los observables reservados se escribieron pensando en ese caso; mantengo la lista y la aplico al 16 y al 36.
- El signo de g en los puntos estaba al revés en la primera versión, y faltaba el orden 4 del levantamiento. Lo que se cita aquí es posterior a las dos correcciones.
- En seis cuerdas la s que construyo conserva V pero no los estados: no cuento nada de ellas con g.

## Límites

- Lista completa solo hasta k_Y = 17/3 y con cargas en enteros o mitades. Tercios no mirados.
- Punto derecho A2³ (determinante 27) razonado, no calculado.
- «Color simple desde el principio» es una elección: no cubro color que sale tras romper E6 o SU(5).
- El caso 14 y el segundo tipo de vacío del 16 los encontré después de escribir la lista reservada; la regla para elegir el vacío del 14 es la misma, pero la elección de la cuerda es posterior.
- La clase de g se ha mirado con órdenes 2 y 4 en todos; el orden 8 quedó cortado tras los tres primeros casos (sin nada nuevo).
- D = 0 resuelto; F = 0, coeficientes, tamaños de los vevs y confinamiento, no.
- Todo es supersimétrico y a orden árbol; la energía del vacío de estas cuerdas no se ha tocado.

## Títulos propuestos para el registro

- **R9440** (symbolic): *With no left turn, colour, weak SU(2) and a plane quark doublet share one simple component; for order 3 only A_n (n >= 4) allows both as simple factors, with exactly three doublets; D5 gives six, E6, E7, E8 none.*
- **R9441** (numerical): *The colour enlargement of the 212 cases is a property of the E6 components, not of the plane copies.*
- **R9442** (numerical): *Complete list of 276 strings with a right Z3 turn at the E6 point, no left turn and three plane doublets; exact families with whole charges have k_Y = 17/3 or 11/3 up to 17/3.*
- **R9443** (numerical): *With charges in halves exact families reach k_Y = 5/3; only one hypercharge with k_Y = 5/3 has all half charges confinable (A5^4 D4 a, 16).*
- **R9444** (numerical): *String A5^4 D4 a 16: three families, k_Y = 5/3, one universal anomaly, D = 0 with an exact matter parity and masses for all extra pairs allowed by charges.*
- **R9445** (numerical): *The surviving U(1) of that vacuum has the SO(10) chi charges, and matter parity is its Z2.*
- **R9446** (symbolic): *If Q, u and H_u are all plane triplets the leading up matrix is antisymmetric: masses (0, m, m), hence m_c = m_t.*
- **R9447** (numerical): *A second vacuum type of the same string forbids by an exact Z2 the masses of three Higgs pairs and three d pairs, and QQQL and uude to all orders.*
- **R9448** (numerical): *The half turn splits point copies 2 + 1; its sign is fixed by the mixed anomalies in all 270 strings where it is a symmetry.*
- **R9449** (symbolic): *Counting rule: with an exact half turn, u, d and e cannot have exactly one fixed point kind and the doublets need at least one.*
- **R9450** (numerical): *Only A5^4 D4 c 36 passes the half-turn class test with D = 0 at orders 2 and 4, and every vacuum leaves at least two doublet pairs and six charged-singlet pairs.*
- **R9451** (numerical): *A residual gauge matter parity coexists with D = 0 and masses for all extra pairs in 16 strings; for k_Y <= 8/3 the top coupling found is always made of planes only.*

- **R9452** (numerical): *String A5^4 D4 b 14, k_Y = 8/3: whole-charge spectrum is three families, three d pairs and three Higgs pairs; a D = 0 vacuum leaves exactly the Standard Model group, a hidden SU(2)^3 and a discrete matter parity, with all masses allowed by charges.*

## Mapa

- `asym-planes` (tres Q en los planos, sin giro izquierdo): **vivo**. El color simple es posible y hay tres familias con k_Y = 5/3.
- `A5⁴D4 a 16` (k_Y = 5/3): **candidato** como esqueleto; da m_c = m_t al primer orden y no protege el Higgs.
- `A5⁴D4 b 14` (k_Y = 8/3): **candidato** como esqueleto; el grupo que queda es exacto, mismo fallo en m_c = m_t.
- `A5⁴D4 a 23` y `a 17` (k_Y = 11/3): **abierto**. El top no es solo de planos y tienen paridad; vacío no estudiado en detalle.
- `A5⁴D4 c 36` con media vuelta: **en reserva**. Protege un Higgs pero sobran pares y k_Y es alto.
- N(E6⁴) con color y SU(2) simples: **descartado** (demostrado para giro de orden 3).
- Unión con 1005 y 1114: **abierto**. Misma causa, redes distintas.

## Siguiente paso exacto

1. Estudiar A5⁴D4 a 23 y a 17 (k_Y = 11/3) con `asym_planes_sm.py`: Q en los planos, u y H_u en los puntos. Ahí la matriz de arriba no es ε y m_c/m_t puede ser pequeño. Calcular su tensor U T T T con la simetría de los tres planos y ver si alguna razón de masas queda fijada.
2. En 14 y 16, buscar vacíos con k_Y bajo donde el H_u ligero sea de los puntos. En el 16 existe la clase, con el top a 3 vevs. Si se demuestra que no hay ninguno, la tensión del punto 6 pasa a ser un teorema y se cierran los dos.
3. Poner h (sin supersimetría) en las 276 y mirar la condición de origin-20.

## Cómo repetirlo

En `agents/opus-5.5-high/scripts` (con `PYTHONPATH=../../../src:.`):

```
python asym_planes_local.py local.json                  # 2 s, lista de Kac
python asym_planes_scan.py scan.json 5.7                # 4 min, cargas enteras
python asym_planes_scan.py scan2.json 5.7 2             # 6 min, mitades
python asym_planes_confined.py scan2.json conf.json     # 1 min
python asym_planes_anomaly.py scan.json                 # signo de g
python asym_planes_classes.py scan.json 2               # clases de g (también 4)
python asym_planes_ranks.py scan.json ranks36.json "A5^4D4 c" 36
python asym_planes_proton.py scan2.json proton.json 40  # paridades de gauge
python asym_planes_sm.py conf.json scan2.json 2 sm16.json        # vacío de la regla
python asym_planes_sm.py conf.json scan2.json 2 sm16b.json 1 0 2 1   # segundo tipo
python asym_planes_residual.py conf.json scan2.json 2 sm16.json  # grupo que queda
python asym_planes_sm.py conf.json scan2.json 55 b14.json 1 0 2     # caso 14
pytest -c /dev/null --rootdir . asym_planes_test.py     # 7 pruebas, 5 s
```

Datos: `agents/opus-5.5-high/data/asym_planes.json`.

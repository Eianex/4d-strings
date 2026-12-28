# La cuerda fija y_top = g y un cuártico entre 0 y g²/2; sin supersimetría esos valores no encajan con lo medido, y ninguna combinación (c1, c2) junta las tres escalas

> **Nota (integración 46, 28 de diciembre de 2026).** Registrado como R9680 a R9690. Repetidas las 5 pruebas dirigidas: pasan. **Bajado** R9685 a *numerical*: el argumento es simbólico a un lazo, pero el 0,78 es un número a dos lazos. **Dos avisos que hay que leer con el titular:** el fallo de 3,8 σ baja a 1,8 σ con otra medida del top, añadida **después** de evaluar; y todos los vectores extra están en M_s, sin umbrales de cuerda. Las masas extra de las seis cuerdas de P3 están elegidas por un programa. Sin repetir: los recuentos de cargas de la sección 5.

Tarea `relations-12`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9680 a R9690, solo propuestas. Un autor, sin revisar. Declaración previa en el commit 4fba589f, anterior a cualquier número de las secciones 3 y 4 (copiada al final). Usa [asym-planes-2.md](asym-planes-2.md), [nosusy-quarter.md](nosusy-quarter.md) y [high-scale.md](high-scale.md).

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| D = 4, giro solo derecho (1/3, 1/3, 1/3), punto E6, color y fuerza débil de nivel 1, orden árbol | Todo acoplo cúbico vale **g**, con los tres campos sin girar o los tres girados: c1 = 1 | Un acoplo cúbico de otro tamaño. Excluido por cálculo; comprobado por dos caminos |
| Lo mismo, un Higgs que sea un solo estado | **c2 = (1 + 1/k_Y)/8 + r/4**, entre (1 + 1/k_Y)/8 y 1/2 | Un estado con otra norma de carga: imposible sin masa |
| Lo mismo, **cualquier** mezcla | **λ(M_s) ≥ 0**; el valor 0 se alcanza con H_u y H_d* a partes iguales | Una energía de árbol negativa. Demostrado que no con este giro (R9606) |
| Además: sin supersimetría, y toda la materia y los vectores extra en M_s | λ(M_s) = −0,0117 ± 0,0031: **falla a 3,8 σ** | Un top de 170,8 GeV. Con la masa del polo, 172,1 ± 0,6, el fallo baja a **1,8 σ** |
| Además: sin supersimetría, sin vectores nuevos de color o débiles, y sin otros Yukawas de Q₃, u₃ o H | **y_top/g ≤ 0,78 en M_s, con cualquier materia extra.** Un top puro (c1 = 1) no es posible | Materia cargada que suba el cociente. No existe a un lazo; los 6 contenidos calculados dan de 0,08 a 0,19 |
| Supersimetría hasta m_S, sin parejas extra | y_top = g y el cuártico dan m_S ≈ 9·10⁸ GeV y tan β ≈ 1,44; **las fuerzas fallan** | k_Y = 1,35. No está en la lista: el mínimo con familias es 5/3 |

**D = 4, el giro, tres familias y la ligereza del Higgs están impuestos.** Nada de aquí explica por qué el Higgs es ligero.

# Resultado

**Lo que falla.**

1. **Las escalas no coinciden.** Con solo el Modelo Estándar, y_top = g pide 10^8,1 GeV, el cuártico pide 10^4,1 o 10^10,4 y las fuerzas piden 10^16,5. La gravedad pone la cuerda en 10^17,4.
2. **Con contenidos reales de cuerdas sin supersimetría tampoco.** Las fuerzas se juntan, pero entonces el top medido es de 5 a 12 veces menor que g, y el cuártico es la mitad del valor de un Higgs sin mezclar.
3. **No hay un número predicho.** Al mezclar estados, c1 baja de 1 y c2 baja hasta 0. Las mezclas dependen del vacío.

**Lo que queda en pie.**

1. **Las dos constantes son exactas** para estados puros, y son las mismas en los planos y en los puntos.
2. **Una desigualdad sin mezclas ni vevs:** λ(M_s) ≥ 0 a nivel árbol.
3. **Un «no» útil:** en estas cuerdas sin supersimetría el top no puede ser el acoplo cúbico puro. Tiene que ser una mezcla, o hacen falta otros Yukawas. Si esos Yukawas son del propio Higgs, empujan λ muy por debajo de cero.

**Veredicto: la relación con igualdades necesita coeficientes que no tenemos** (los ángulos de mezcla). La relación con desigualdades existe, y solo refuta la versión «desierto hasta la cuerda», con reservas.

## 1. Los símbolos

- g: acoplo común de la cuerda. En M_s, g₃ = g₂ = g y g_Y² = g²/k_Y. k_Y es la normalización de la hipercarga; 5/3 es el valor de SU(5).
- y_top: acoplo del top al Higgs, m_t = y_top v/√2 con v = 246 GeV.
- λ: cuártico del Higgs, V = λ (H†H)², m_h² = 2 λ v².
- c1 = y_top/g y c2 = λ/g², los dos en M_s.
- *Plano*: estado sin girar, viene en tres copias, una por plano. *Punto*: estado girado, también en tres copias.
- r: parte de la carga del Higgs que cae fuera del Modelo Estándar y que ningún campo encendido puede apagar.

## 2. Cuánto valen c1 y c2

### 2.1. c1 (*symbolic*)

**Planos.** La materia sin girar es la de la teoría con máxima supersimetría, cortada por el giro. Su acoplo es W = √2 g f_abc Φ₁ᵃ Φ₂ᵇ Φ₃ᶜ. Para tres cargas que suman cero y campos bien normalizados queda

    W = g ε_ijk Q_i u_j H_k     →     c1 = 1

**Puntos.** El encargo pedía «dos de ellos girados». Eso no existe: cada campo girado aporta un tercio de vuelta, y uno sin girar con dos girados no completa la vuelta. Los casos permitidos son los tres sin girar o los tres girados.

Con los tres girados el acoplo es el mismo. En el punto E6, un estado girado es una exponencial con vector derecho r_a = (⅓, ⅓, ⅓; u_a). Los tres vectores son ortonormales, r_a·r_b = δ_ab, igual que los de los planos. Las dos amplitudes son por tanto iguales: módulo g y tensor ε.

**Control por otro camino.** En un plano del toro simétrico, los acoplos de puntos fijos salen de sumar triángulos. En el punto SU(3), la suma da |C(f,f,f)|/|C(0,1,2)| = 2,000000. Las exponenciales dan 2. *Numérico.*

**Literatura abierta.** [0905.3323](https://arxiv.org/abs/0905.3323) obtiene y_t = g a nivel árbol para campos sin girar, con otra geometría y la misma normalización. No es nuestro. Allí las correcciones bajan el cociente a 0,69–0,86.

**El precio.** El tensor ε da dos masas iguales y una nula: m_c = m_t (R9545). Con un solo tipo de Q y de u no se evita. Con dos tipos, el u ligero puede ser mezcla, y entonces c1 puede quedar por debajo de 1. Con un vev de por medio, c1 es g por un coeficiente por ⟨φ⟩, y no hay número.

### 2.2. c2 (*symbolic*)

Un escalar sin masa tiene carga izquierda de norma w² = 2. Si es un solo estado, su freno es ½ g² (w²/2) |φ|⁴. Sumando **todas** las fuerzas, λ = g²/2. Esa norma se reparte:

| parte de la carga | norma | aporta a λ/g² |
|---|---|---|
| fuerza débil | 1/2 | 1/8 |
| hipercarga | 1/(2 k_Y) | 1/(8 k_Y) |
| lo demás | 3/2 − 1/(2 k_Y) | r/4 |

«Lo demás» se apaga si hay campos neutros encendidos con esa carga: se recolocan y anulan el término. Si pueden apagarlo entero, r = 0.

| k_Y | c2 con r = 0 | c2 máximo |
|---|---:|---:|
| 5/3 | 0,200 | 0,5 |
| 8/3 | 0,172 | 0,5 |
| 11/3 | 0,159 | 0,5 |
| 14/3 | 0,152 | 0,5 |
| 17/3 | 0,147 | 0,5 |

**¿Es una lista finita?** Con el Higgs puro y las cargas dadas, sí. Con mezcla, no: H = sin β H_u + cos β H_d* da c2 = cos²(2β)(1 + 1/k_Y)/8 cuando r = 0, y eso es continuo.

**¿Qué direcciones dan cuártico cero?** Las que anulan todos los D y todos los F. La más simple es tan β = 1, con el resto de las cargas apagado. Es la idea ya publicada en [1204.2551](https://arxiv.org/abs/1204.2551). En la media vuelta cada campo es plano él solo (R9580 y siguientes); en el giro de ⅓, ninguno lo es.

**¿Con supersimetría y sin ella?** A nivel árbol, igual. Con este giro todos los escalares sin masa son los de la cuerda supersimétrica de la que se parte (R9606). La diferencia está en dónde se aplica λ: en M_s sin ella, en m_S con ella.

**Por qué λ ≥ 0 no depende de mezclas.** La energía de árbol es una suma de cuadrados. Eliminar campos pesados es quedarse con el mínimo sobre ellos, y el mínimo de algo no negativo sigue siendo no negativo.

## 3. La prueba, una sola evaluación

Datos PDG 2026: m_t = 172,60 ± 0,27 GeV, m_h = 125,13 ± 0,11 GeV, α₃ = 0,1180 ± 0,0009. Modelo Estándar a dos lazos, con los valores de partida de [1307.3536](https://arxiv.org/abs/1307.3536). La gravedad fija M_s = 5,27·10¹⁷ g GeV ([hep-th/9205070](https://arxiv.org/abs/hep-th/9205070)).

**Qué se supone en M_s:** toda la materia extra (salvo en P3), **todos los vectores extra**, incluidos los U(1) de más, y los umbrales de la cuerda, puestos a cero.

### P1. Solo Modelo Estándar

| condición | log₁₀ de la escala en GeV |
|---|---:|
| λ = (g₂² + g_Y²)/8, Higgs puro | 4,14 ± 0,04 |
| y_top = g₂ | 8,13 ± 0,14 |
| λ = 0, mezcla con tan β = 1 | 10,4 ± 0,7 |
| g₂ = g₃ | 16,47 ± 0,04 |
| gravedad | 17,43 |
| λ = g₂²/2 | nunca |
| y_top = g₃ | nunca |

Ninguna pareja entre top, Higgs y fuerzas coincide en media década. La más próxima, top y λ = 0, se separa 2,3 décadas. El top queda a 9,3 décadas de la gravedad.

El k_Y que piden las fuerzas es **1,341 ± 0,004**, más un 3 % por umbrales. El menor de la lista declarada es 5/3. En las cinco cuerdas de P3 aparece k_Y = 4/3 entre las hipercargas posibles, pero nunca con tres familias.

### P2. La desigualdad λ ≥ 0

λ en la escala de la gravedad es −0,0117 ± 0,0031. Con la regla declarada, **clase más desierto queda refutada a 3,8 σ**. Es menos firme de lo que parece:

- Con la masa del polo medida por secciones eficaces, 172,1 ± 0,6 GeV, es −0,0084 ± 0,0047: **1,8 σ**. *Añadido después; no declarado.*
- Una corrección de un lazo en M_s de 26 veces g⁴/16π² la salvaría. Hay cientos de estados en esa escala, así que no puedo descartarla.
- Un vector extra ligero la cambia (sección 5).

**No es nuestro:** en el Modelo Estándar λ pasa por cero hacia 10¹⁰–10¹² GeV. Lo que añade la clase es que un λ negativo no se puede poner a mano.

### P3. Contenidos de cuerdas sin supersimetría

Cuerdas de R9200 en adelante que juntan las fuerzas. Las masas extra son la solución del programa lineal declarada, no una medida. La materia extra no se acopla al Higgs.

| cuerda | k_Y | 1/α | y_top/g₂ | λ/g₂² | Higgs puro pediría |
|---|---:|---:|---:|---:|---:|
| (31,124,126,10,16) | 14/3 | 9 | 0,082 | 0,072 | 0,152 |
| (31,124,126,10,16) | 11/3 | 13,5 | 0,171 | 0,082 | 0,159 |
| (11,40,134,5,25) | 14/3 | 7,5 | 0,121 | 0,073 | 0,152 |
| (1,124,137,3,18), a | 14/3 | 9 | 0,089 | 0,065 | 0,152 |
| (1,124,137,3,18), b | 14/3 | 10 | 0,147 | 0,066 | 0,152 |
| (9,11,89,4,17) | 11/3 | 14,5 | 0,192 | 0,082 | 0,159 |

Los errores de los datos son menores que 0,002 en las dos columnas. El 5 % de lazos altos no cambia nada.

- **λ ≥ 0 se cumple en las seis.** La materia extra hace crecer las fuerzas y eso sube λ. La desigualdad no las excluye.
- **Ninguna acierta c1 = 1 ni ninguno de los tres c2.** Pedirían un Higgs mezclado con cos²2β ≈ 0,43–0,52.
- Un segundo contenido de (31,…) no junta las fuerzas. El mejor de cargas enteras, (0,17,47,9,20), tampoco (le faltan 4,35), y por eso no tiene M_s que evaluar.

### P4. Con supersimetría por encima de m_S

Dos condiciones, y_top(M_s) = g y λ(m_S) = D², y dos incógnitas. Contenido mínimo, un lazo:

    m_S = 8,6·10⁸ GeV (de 3·10⁸ a 3·10⁹ moviendo un dato 1 σ),   tan β = 1,44 ± 0,04

La prueba reservada eran las fuerzas. En M_s las inversas son 1/α₂ = 34,4, 1/α₃ = 36,1 y (5/3)·1/α₁ = 46,4. El desvío entre color y débil es 1,74, por encima del margen de 1,5. La hipercarga pide k_Y = 1,35. **Falla.**

**Coincidencia que anoto sin contarla.** Esa m_S cae en la ventana 10^8,2–10^9,9 que prefieren las fuerzas cuando hay una pareja Q ligera (R8740 y siguientes). Son contenidos de **otra** clase, donde y_top = g no está demostrado, y la pareja Q cambiaría la cuenta. *Idea por comprobar.*

### Cuántas combinaciones

P1, 3; P3, 6 contenidos por 3 valores; P4, 1. Son 22, no las 19 anunciadas, porque dos cuerdas traen dos contenidos. Aciertos: ninguno, así que no hay nada que descontar.

## 4. Un «no» que no depende de las masas extra

**Enunciado.** Sin supersimetría, si la materia extra no añade Yukawas a Q₃, u₃ ni H, y no hay vectores nuevos con color o carga débil por debajo de M_s, entonces y_top/g ≤ 0,78 en M_s.

**Prueba, a un lazo.** Cada multiplete extra sube g₁, g₂ y g₃ en toda escala superior. Las fuerzas frenan a y_top, luego y_top solo puede bajar. El cociente baja por los dos lados. El caso sin materia extra da el máximo: 0,779 con g₂ y 0,790 con g₃. *Symbolic a un lazo; el 0,78 es numérico, a dos lazos.* Un U(1) neutro extra también frena a y_top y va en el mismo sentido.

**¿Y con otros Yukawas?** Una pareja de quarks nueva acoplada al Higgs sube y_top. Para llegar a y_top = g desde 1 TeV hace falta y′ = 0,71, y entonces λ(M_s) = **−0,18**, prohibido por λ ≥ 0. *Heurístico: un lazo para y′, sin el efecto de la pareja sobre las fuerzas; calculado después de la prueba declarada.* Queda la salida de un Yukawa con otro escalar, que no toca λ directamente.

**Lectura.** El top puro y el Higgs estable tiran en sentidos opuestos. En esta clase sin supersimetría, el top medido pide mezcla: exactamente lo que también pide m_c ≪ m_t.

## 5. Qué cuerdas

Solo cargas. *Numérico.*

| | supersimétricas, 222 hipercargas | sin supersimetría, 603 (211 cuerdas) |
|---|---:|---:|
| con Q u H a orden cero | 98 | 467 |
| de dónde sale ese H | siempre de los planos | 336 de planos, 215 de puntos |
| un solo tipo de Q y de u: **m_c = m_t sin remedio** | 42 | 71 |
| r = 0 posible | 87 | 94 |
| r = 0 y más de un tipo de Q o u | 47 | 94 |

- **M20, M21 y c 45 tienen un solo tipo de Q y de u**, así que caen en m_c = m_t si su top es el acoplo puro. M20 y M21, con k_Y = 8/3 y 5/3, tienen r = 0.
- **A5⁴D4 a 17** (k_Y = 11/3) tiene tres tipos de u y r = 0. Es la que puede evitar el charm pesado con c1 cerca de 1, pero sus fuerzas no se juntan (R9551).
- En las 94 sin supersimetría con r = 0 siempre hay más de un tipo. Pero las 211 caen a un lazo (R9490).
- «Más de un tipo» permite evitar m_c = m_t; no lo demuestra.
- r = 0 supone que se encienden todos los neutros bajo el Modelo Estándar, también los que sienten fuerzas ocultas.

**Ninguna cuerda realiza un (c1, c2) que encaje**, porque ninguno encaja.

## 6. Límites

- **Vectores extra.** La integración 45 vio que relations-11 los ponía en M_s sin decirlo. Aquí pasa lo mismo: están todos en M_s. El aviso llegó con la prueba ya evaluada, así que **no la he repetido con una escala intermedia de vectores**. En esta clase color y débil son simples desde la cuerda, de modo que los vectores ligeros posibles son U(1) y fuerzas ocultas. Un vector con color o carga débil bajaría g y podría romper la cota 0,78. Un U(1) que sienta el Higgs subiría λ y debilitaría P2.
- Umbrales de cuerda sin calcular. Para y_top harían falta un 22 %; para λ, 26 unidades de g⁴/16π².
- El Yukawa del b y del τ no entra. P4 es a un lazo y con todas las masas iguales.
- En P3 las masas extra son una solución entre muchas. El fallo de c1 no depende de ella (sección 4); el valor de λ/g², sí. Tampoco impongo que la fuerza oculta confine en su sitio.
- La cota c2 ≤ 1/2 está demostrada para un Higgs de una sola carga, no para mezclas.
- m_h y m_t son datos. **La ligereza del Higgs no se explica.**

**Cuenta de números.** Entran g, k_Y, las masas extra y los ángulos de mezcla. Medidos y reproducidos: **ninguno**.

## 7. Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9680 | symbolic | *Right turn (1/3,1/3,1/3) at the E6 point, level 1: every cubic coupling without vevs, of three untwisted or three twisted fields, has size g and tensor eps; one untwisted with two twisted is forbidden* |
| R9681 | symbolic | *Tree-level Higgs quartic of a single charged state in that class: lambda/g^2 = (1 + 1/k_Y)/8 + r/4, at most 1/2, r the part of its charge that no vacuum value screens* |
| R9682 | symbolic | *In that class the tree-level quartic of the light Higgs at the string scale is never negative, for any mixing and after integrating out heavy scalars, with or without spacetime supersymmetry* |
| R9683 | numerical | *Standard Model alone: y_t = g2 at 10^8.1, the pure D-term quartic at 10^4.1, zero quartic at 10^10.4, g2 = g3 at 10^16.5 GeV with k_Y = 1.341; no pair of top, Higgs and forces within half a decade* |
| R9684 | numerical | *Quartic at the string scale with a desert: -0.0117 +- 0.0031, 3.8 sigma below the bound of R9682 with the direct top mass and 1.8 sigma with the pole mass from cross sections; all extra vectors at the string scale, no thresholds* |
| R9685 | symbolic + numerical | *Without supersymmetry, extra matter without new Yukawa couplings and without new coloured or weak vectors cannot raise y_t/g at the string scale above 0.78 (one-loop argument); an unmixed cubic top is excluded* |
| R9686 | numerical | *Six contents of strings without supersymmetry that join the forces give y_t/g between 0.08 and 0.19 and lambda/g^2 between 0.065 and 0.082 at one choice of masses: allowed by R9682, none at an unmixed value* |
| R9687 | heuristic | *Raising y_t to g with one new quark pair coupled to the Higgs needs y' = 0.71 at 1 TeV and drives the quartic to -0.18* |
| R9688 | numerical | *Minimal supersymmetric content above m_S: y_t = g and the D-term quartic fix m_S = 9e8 GeV and tan beta = 1.44; the forces then miss by 1.74 in 1/alpha and ask k_Y = 1.35* |
| R9689 | numerical | *Of 222 supersymmetric hypercharges 98 have an up coupling without vevs, 42 of them with a single kind of Q and u, hence m_c = m_t; 87 can screen every extra charge of the Higgs* |
| R9690 | numerical | *The same for 603 hypercharges of 211 strings without supersymmetry: 467, 71 and 94* |

R9691 a R9699, libres. R9681, R9682 y R9684 usan R9606; R9680 refuerza R9542; R9685 usa R9545.

## 8. Mapa

- «y_top = g y λ = c2 g² dan tres escalas iguales»: **descartado** para estados puros sin supersimetría; **en reserva** con mezclas, porque faltan los ángulos.
- «λ(M_s) ≥ 0»: **vivo** como condición necesaria de la clase.
- Desierto hasta la escala de la cuerda en esta clase: **apartado** (3,8 σ o 1,8 σ según la masa del top; umbrales sin calcular).
- M20, M21, a 17 y c 45: sin cambios.

## 9. Siguiente paso exacto

Buscar si la mezcla que baja el charm **fija** también el top. En A5⁴D4 a 17 hay un Q, tres tipos de u y tensores conocidos hasta cuatro campos. La pregunta, sobre papel: con F = 0 y D = 0, ¿queda y_top/g como función de m_c/m_t? Si queda, c1 deja de ser libre y vuelve a haber una igualdad que probar. Si no, esta vía solo da desigualdades.

## 10. Qué se ejecutó

En `scripts/`, con `PYTHONPATH=.:../../../src`:

```
echo '{"sm": [[31,124,126,10,16],[11,40,134,5,25],[1,124,137,3,18],[9,11,89,4,17],[0,17,47,9,20]]}' > five.json
python nosusy_confine_scan.py E6E6E6A2A2 five.json scan.json
python nosusy_confine_filter.py E6E6E6A2A2 scan.json filt.json
python relations12_couplings.py                              # sección 2
python relations12_scales.py filt.json out.json              # sección 3, 30 s, una vez
python relations12_extra.py                                  # añadidos posteriores
python asym_planes_scan.py scan2.json 5.7 2                  # 6 min
python relations12_strings.py susy scan2.json su.json        # sección 5
python relations12_strings.py nosusy GOOD.json ns.json       # GOOD: salida de nosusy_e6_good.py
python -m pytest -o addopts= -q relations12_test.py          # 5 pruebas, pasan
```

Datos: [relations12.json](../data/relations12.json). `ruff check agents/opus-5.5-high` pasa. No ejecuté la batería general ni Lean.

## 11. Declaración previa, tal como se subió



`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9680 a R9699. Ningún número de la sección 3 se ha calculado todavía con este programa.

### Declarado: 1. Valores que se comparan (deducidos sobre papel, a nivel árbol)

Clase: cuerda heterótica D = 4, giro solo derecho (1/3, 1/3, 1/3), retículo derecho E6, color y fuerza débil simples de nivel 1. Entonces g3 = g2 = g en M_s y g_Y² = g²/k_Y. Convenio V = λ (H†H)², m_h² = 2 λ v².

- **c1 = y_top/g.** Un solo valor si Q3, u3 y H son cada uno un estado puro: **1**, tanto con los tres sin girar como con los tres girados. Con mezcla: entre 0 y 1.
- **c2 = λ/g².** H puro: c2 = (1/8)(1 + 1/k_Y) + r/4, con r la parte de la carga de H que cae en fuerzas de más y que no apaga ningún campo encendido; 0 ≤ r ≤ 3/2 − 1/(2 k_Y). Extremos **(1 + 1/k_Y)/8** y **1/2**. Con mezcla H_u, H_d* puede bajar hasta **0**.
- **Desigualdad que no depende de ninguna mezcla:** 0 ≤ λ(M_s).

### Declarado: 2. Datos y renormalización

PDG 2026: m_t = 172,60 ± 0,27; m_h = 125,13 ± 0,11; α3(M_Z) = 0,1180 ± 0,0009. Valores de partida en M_t de 1307.3536 (55) a (60), con error teórico 0,0005 en y_t y 0,0003 en λ. Modelo Estándar a dos lazos (`e6_high_scale.standard`). Escala de la cuerda por la gravedad: M_s = 5,27·10¹⁷ g GeV (hep-th/9205070).

### Declarado: 3. Pruebas, una sola evaluación

**P1, solo Modelo Estándar hasta M_s.** Cuatro escalas: g2 = g3; y_t = c1 g (con g2 y con g3); λ = c2 g2² con c2 = 0, (g2² + g_Y²)/(8 g2²) y 1/2; y la de la gravedad. Coinciden si difieren en menos de media década. Además el k_Y que piden las fuerzas se compara con la lista {5/3, 13/6, 34/15, 8/3, 3, 19/6, 11/3, 25/6, 14/3, 31/6, 17/3}; margen 3 % en 1/α.

**P2, la desigualdad.** λ en la escala de la gravedad, solo Modelo Estándar. Refutada (clase + desierto) si λ < 0 a más de 3 σ, errores experimentales y teóricos en cuadratura. Aparte: qué corrección de un lazo haría falta para salvarla, comparada con g⁴/(16π²).

**P3, contenido real de cuerdas sin supersimetría.** Las cuatro que juntan las fuerzas a un lazo con masas libres: (31,124,126,10,16), (11,40,134,5,25), (1,124,137,3,18), (9,11,89,4,17), y el mejor contenido de cargas enteras. Masas: la solución del programa lineal con menor suma de ln(M_s/m) en el mayor 1/α posible. La materia extra no se acopla al Higgs (hipótesis). Se da y_t/g y λ/g² en M_s y se comparan con c1 = 1 y los tres c2. Coincide si el desvío es menor que 3 σ sumando 5 % por lazos altos.

**P4, con supersimetría hasta m_S.** Contenido mínimo supersimétrico por encima de m_S a un lazo, masas iguales. y_t(M_s) = g2 y λ(m_S) = D² dan dos ecuaciones para (m_S, tan β). Falla si no hay solución. Las fuerzas son la prueba reservada: distancia de 1/α3 a 1/α2 en M_s, margen 1,5.

**Mirar en otro sitio.** Combinaciones: P1 tiene 1 × 3 valores; P3 tiene 5 contenidos × 3; P4 una. Total 19. Una coincidencia aislada a 2 σ no cuenta.

**Ya sabido y no nuestro:** en el Modelo Estándar λ cruza cero entre 10¹⁰ y 10¹² GeV, y es negativo por encima. Así que espero que P2 salga mal; lo que se mide es por cuánto.

# Cuenta sin coeficientes de los mejores modelos

> **Nota del 27 de diciembre de 2026 (integración 24).** Los programas de esta tarea tomaban con el signo malo el intercambio de dos dobletes de un mismo multiplete oculto: afecta al 39 de M1 y a los 67 y 73 de M4 (`sign-fix.md`). Las listas completas de esos dos modelos, con el signo bueno, están en `m1-m4-lists.md`: R8090 a R8097.

> **Nota (integración 51, 29 de diciembre de 2026).** Los conjuntos de 30 y 31 campos de M1 no reaparecen como equilibrio con el signo corregido hasta grado 12, en una búsqueda corta, y el de 31 permite QdL ya con tres campos (R10168).

Tarea `generic-count`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8030 a R8039 (solo propuestas). Sin PR.
M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M4 = C14C91A0588D, M8 = 28:666, M9 = A2875013B181:0:2, M10 = ADE85C047396:0:1.
«Vev» = campo neutro encendido. «Genérico» = vale para un conjunto abierto denso de coeficientes. «Pareja extra» = pareja de más, fuera de las tres familias.

## Resultado

**Sí: M1 tiene conjuntos de vevs donde vacío, parejas extra con masa, Higgs ligero y top salen a la vez de la estructura.** Son dos, de 30 y de 31 vevs:

- Una simetría R de orden 3 hace **W = 0 a todo grado** sobre el conjunto. Solo quedan las ecuaciones F de los campos de carga W, y hay menos que incógnitas.
- **Todas** las parejas extra pueden pesar. Las últimas lo hacen con 8 vevs (30 vevs) o 10 vevs (31 vevs).
- **Un par de Higgs queda sin masa a todo grado sin ajustar nada**, y su top aparece con 1 vev (31 vevs) o 2 (30 vevs).
- Quedan 2 direcciones planas complejas y exactamente el grupo del Modelo Estándar.

M2 también tiene los cuatro a la vez, pero con el Higgs ajustado (una condición). M4 se queda a una pareja y es el que resuelve F a menor grado (7). M10 se queda a una pareja. M9 no llega.

**El precio, y va por delante:**

1. **Las ecuaciones F solo tienen solución genérica desde grado 13 en M1** (11 en M2, 7 en M4, 8 a 10 en M10). Cúbicos contra términos de grado 13 exige vevs de orden uno: en mis ejemplos la mediana es 0,4
   en unidades de cuerda. Ahí la serie de W no está bajo control. Es existencia algebraica, no un vacío calculado.
2. **El protón no queda protegido a dimensión 5 en M1.** El número bariónico se conserva a dimensión 4 (udd prohibido), pero uude está permitido sin ningún vev, y QdL también (rompe número leptónico).
3. **En M2, tau y electrón no reciben masa de W a ningún grado** en el conjunto bueno, y el bottom necesita 13 vevs.
4. Los puntos numéricos usan **un sorteo** de coeficientes. Prueban que hay ceros; no son los vacíos del modelo.

| | vevs | F = 0 desde grado | planas | parejas extra sin masa | Higgs | primer top | protón, dim. 4 |
|---|---|---|---|---|---|---|---|
| **M1** | 31 | 13 | 2 | **0** | **protegido** | 1 vev | B exacto, L no |
| **M1** | 30 | 13 | 2 | **0** | **protegido** | 2 vevs | B exacto, L no |
| M1 | 33 | 9 | 3 | **0** | otro par, 1 condición | 2 vevs | B exacto, L no |
| **M2** | 25 y 23 | 11 | 2 | **0** | 1 condición | cúbico | prohibido todo |
| M2 | 27 | 11 | 1 | **0** | 1 condición | cúbico | prohibido todo |
| M4 | 49 | 7 | 7 | 1 (e) | protegido | cúbico, rango 3 | L exacto, B no |
| M10 | 30 | 8 | 4 | 1 (d) | protegido | **nunca** | prohibido todo, y dim. 5 |
| M10 | 37 | 10 | 1 | 1 (triplete débil) | 1 condición | 5 vevs | B exacto, L no |
| M9 | 34 | no hasta 12 | – | 1 (e) | protegido | – | B exacto, L no |

En el conjunto M1 de 33 vevs el par protegido no se acopla al top hasta 10 vevs; el que sirve es un segundo par, así que quedan dos ligeros.

## 1. Por qué basta contar

En los cinco modelos A₂³ (M1, M2, M4, M9, M10) las cargas de los campos neutros generan Z¹⁴ × Z₃, y W solo tiene carga bajo ese Z₃ (*symbolic*, comprobado con todos los cúbicos permitidos: 0 fallos).
De ahí dos casos y ninguno más:

- **El conjunto guarda la simetría R.** Entonces W = 0 a todo grado. Exceso = direcciones D-planas − ecuaciones F + relaciones gauge. Si es ≥ 0 y el rango genérico es completo, el vacío existe a todo grado
  comprobado sin fijar nada.
- **No la guarda.** Hay tantas ecuaciones como incógnitas: puntos aislados. Un vacío truncado con muchas planas las va perdiendo al subir de grado.

La prueba de rango, grado a grado: hay solución genérica si y solo si la imagen de dF/dφ contiene la de dF/da (los pares punto-coeficientes con F = 0 forman un fibrado lineal sobre los puntos genéricos).

**Dos correcciones que hice por el camino, y que afectan a quien use estas cuentas:**

- **D = 0 con todos los generadores ocultos.** El cono de cargas de Cartan no basta. El mejor conjunto de M2 por exceso (33 vevs, exceso 5) cae por esto. En M2 pasan 23 de 76.
- **Que las clases permitan un término no significa que exista.** Los vevs con D = 0 llevan la carga anómala de un signo, y las potencias son positivas. En M10 (30 vevs) el triplete débil parece poder pesar,
  y un programa lineal dice «nunca» en un conjunto y «16 vevs o más» en el otro.

## 2. Los puntos ya conocidos

| punto | vevs | solución genérica a grado | planas | parejas sin masa a ese grado |
|---|---|---|---|---|
| M2, puntos 1 y 3 | 32 | 4 a 8; falla a 9 | 10 → 9 | 1 u, 1 d, 1 e |
| M2, puntos 0, 2, 4 | 24, 31, 32 | 6 a 8, 4 a 8, 4 a 8; fallan a 9 | 4, 9, 9 | 1 u, 1 d, 2 e (el 4, además W y octeto) |
| M1, grado 7 | 34 | 6 y 7; falla a 8 por 2 | 10 | **0** |
| M1, grado 10 | 31 | 5 a 10 | 10 | 1 Q, W, octeto |
| M4, grados 7, 8 y 10 | – | 7; 7 a 10; 8 a 10 | 15, 16, 15 | 2 d y 3 e; 1 d y 4 e; 1 d y 3 e |
| M9, cuatro puntos | 47 y 48 | hasta 9; hasta 9; 8 y 9; 8 | 10 a 16 | 4 o más |
| M10, cinco puntos | 21 a 48 | hasta 8 o 9 | 4 a 18 | 6 o más |

- **Control:** la ventana de grados coincide con el grado al que se construyó cada punto. Las masas de M2 a grado 8 repiten las publicadas con 50 cifras.
- **Los ceros nuevos de `coefficient-rule` no cambian M2** (puntos 0 a 4, hasta grado 8): quitan de 1 a 8 tensores de coeficientes por punto, y la solución y las planas siguen igual.
- **En M1 sí explican uno:** el punto de 37 vevs no tenía solución genérica por una ecuación con un solo término; ese término es justo el cero exacto de grado 5. Con él, hay solución a grado 6 y 7.
- **A y B de M1:** el fallo a grado 8 del punto de 34 vevs son dos condiciones, y mi cuenta usa coeficientes libres. Si A y B son cero, no hay fallo. No lo decido aquí.
- Los conjuntos completos que deja la paridad del protón tienen solución genérica desde grado 8 a 10, con pocas o ninguna plana: M1 (0), M10 (0), M4 (1), M2 (3 o 4, según el conjunto; en uno falla a grado 10).
  Vacío hay, pero no queda sitio para ajustar el Higgs en M1 ni en M10. En M9, y en los dos conjuntos de trialidad de M10, no hay solución hasta grado 9 y 10.

## 3. Búsqueda de conjuntos con simetría R y protón protegido

Recorrido: (a) todas las simetrías Z₂ (2¹⁴ por modelo) que dejan como mucho una pareja extra sin masa y prohíben udd o la rotura de número leptónico a dimensión 4; (b) dentro de cada una, todas las simetrías R
de orden 3. Son listas, no sorteos.

| | Z₂ que sirven | vistas en (b) | conjuntos con exceso ≥ 0 y todas las D = 0 | con solución genérica hasta grado 10 a 13 | de ellos, 0 parejas extra sin masa |
|---|---|---|---|---|---|
| M2 | 152 | **todas** | 23 | 15 | 7 |
| M10 | 532 | 55 (incluidas todas las que prohíben la dimensión 5) | 72 | 16 | 1 (Higgs protegido, top con 8 vevs) |
| M9 | 89 | 78 | 25 | 0 | 0 |
| M1 | 273 | 17 | 27 (solo mirados los de 0 parejas extra) | 7 | 7 |
| M4 | 132 | 6 | 78 (puntuados 10) | 4 | 0 (hasta grado 10) |

M1 se quedó con 17 de 273 por tiempo, y ya da 549 candidatos (979 conjuntos con exceso ≥ 0). **Es el modelo con más sitio.**

**Control cruzado:** el exceso (cuenta por clases) y las planas (rango de los monomios reales) son dos programas distintos; coinciden cuando ya han aparecido todas las ecuaciones.

## 4. Los conjuntos buenos de cerca

**M1, 31 vevs.** W ≡ 0. Trece condiciones independientes, solución a grado 13 y 14, 2 planas. Primer número de vevs de cada masa:

| | 1.ª | 2.ª | 3.ª |
|---|---|---|---|
| up | 1 | 3 | no por clases |
| down (H_d en la clase de dos leptones) | 0 | 4 | 8 |
| leptones | 3 | 6 | no por clases |

Los números son cotas inferiores de un programa lineal. Operador de neutrinos LH_uLH_u: desde 6 vevs. Como H_d y un leptón comparten clase, QdL es posible sin vevs: hay que mirar los límites de rotura de número leptónico.

**M1, 30 vevs.** Lo mismo con top a 2 vevs, charm a 5, up a 10; bottom sin vevs; los leptones cargados, nunca o con 12 vevs según quién sea H_d. Peor que el anterior.

**M2, 25 vevs.** Última masa de cada tipo: Q 5 vevs, u 6, d 10, e 5, L 7, W y octeto 2. Top cúbico y charm con 5 vevs. QdL, LLe, udd y LH_u **nunca**; QQQL solo desde 12 vevs y uude desde 18: el mejor protón de la lista.
Con los ceros de `coefficient-rule` puestos hasta grado 11, la solución a grado 11 sigue. Falla: leptones cargados nunca; bottom desde 13 vevs; LH_uLH_u nunca, y los neutrinos recibirían masa de Dirac con 1 vev.

**M4, 49 vevs.** F resuelta desde grado 7, con 8 planas (7 a todo grado por la cuenta). El Higgs protegido da top y charm cúbicos y el up con 1 vev. QdL, LLe, QQQL y uude prohibidos a todo grado; udd permitido:
el protón no se desintegra por estos acoplos porque el número leptónico es exacto. Falla: una pareja e sin masa, y down y leptones cargados nunca reciben masa de W. Hay otro con 41 vevs sin ninguna pareja extra
condenada, sin solución hasta grado 12 (falta una condición) y con el top en un Higgs ajustado.

**M10, 37 vevs.** F desde grado 10, 1 plana, Higgs ajustado. Los tres rangos de Yukawas son completos (up desde 5 vevs, down desde 0, leptones 0, 1 y 2). Solo le falta la masa del triplete débil. uude desde 5 vevs.

**M10, 30 vevs.** Prohíbe QdL, LLe, udd, QQQL y uude a todo grado, con 4 planas y F resuelta a grado 8. Pero su Higgs protegido **no se acopla nunca** a un Q y un u ligeros; tampoco hay masa de W para down ni leptones, y sobra una pareja d. Protón seguro porque no hay Yukawas: no sirve.

**Ceros explícitos** (un sorteo; tamaño Λ^(k−3), un coeficiente por invariante oculto; término de Fayet-Iliopoulos puesto): solución en 11 o 12 de 12 arranques en M1 (30 y 31 vevs) y en 11 de 12 en M2 con el Higgs ya
ajustado (25 y 27 vevs), y 6 de 6 en M4 (49). V entre 10⁻³¹ y 10⁻³⁶. **No llegan a 10⁻⁵⁰**: los invariantes ocultos están en doble precisión y las ecuaciones redundantes solo casan hasta ahí. Por la regla de precisión **no son vacíos contados**, solo una
comprobación de la cuenta.

## 5. Tabla de trece, sin sorteos

G = garantizado, P = posible (algún grado lo permite), X = prohibido a todo grado en ese conjunto, ? = no calculado.

| | M1 (31 vevs) | M2 (25 vevs) | M10 (37 vevs) | M9 (34 vevs) | M4 (49 vevs) | M8 |
|---|---|---|---|---|---|---|
| grupo del Modelo Estándar | G | G (queda un grupo oculto; con 27 vevs, no) | G | G | G | G |
| tres familias netas | G | G | G | G | G | G |
| vacío | P, W ≡ 0, grado 13 | P, W ≡ 0, grado 11 | P, W ≡ 0, grado 10 | no hasta 12 | P, W ≡ 0, grado 7 | aislado |
| Higgs ligero | **G** | P, 1 condición | P, 1 condición | G | **G** | P, 1 condición |
| fuerzas (dos) | ? | ? | ? | ? | ? | ? |
| protón, dim. 4 | seguro (B exacto) | seguro (todo X) | seguro (B exacto) | seguro (B exacto) | seguro (L exacto) | seguro (trialidad) |
| protón, dim. 5 | permitido sin vevs: **malo** | desde 12 vevs | desde 5 vevs | desde 4 vevs | seguro (X) | seguro (trialidad) |
| parejas extra pesadas | P, todas | P, todas | falta el triplete débil | falta 1 e | falta 1 e | P, todas |
| top | P, 1 vev | P, cúbico | P, 5 vevs | P, cúbico | P, cúbico | P, cúbico |
| tres up | 2 de 3 | 2 de 3 | P | 1 de 3 | P | P (rango 3) |
| bottom | P, sin vevs | P, 13 vevs | P, sin vevs | P, 1 vev | **X** | ? |
| tau | P, 3 vevs | **X** | P, sin vevs | P, sin vevs | **X** | ? |
| neutrinos (LH_uLH_u) | P, 6 vevs | **X** | P, 10 vevs | P, 9 vevs | P, 9 vevs | ? |

- «P» no es «sale». Las fuerzas dependen de las masas de las parejas, y eso pide coeficientes.
- **M8:** no lo he recalculado. Sale de `m8-exact`: ningún conjunto de su lista de 1 564 con simetría R es vacío; su vacío de 53 vevs es un punto aislado, y el Higgs necesita ajuste.
- **M4:** solo 6 de 132 simetrías Z₂ y 10 conjuntos puntuados. Es lo menos explorado y lo de menor grado.

## 6. Dónde puede fallar

- **Vevs de orden uno.** Lo principal. La solución necesita que un cúbico se compense con términos de grado 8 a 13.
- **Relaciones entre coeficientes.** «Genérico» no dice nada de los coeficientes verdaderos, que son números concretos. Una relación puede quitar la solución o añadir planas.
- **Ceros.** Puestos solo donde se dice: M2 (25 vevs) hasta grado 11, M2 (31) y M1 (31) hasta 7. Los monomios con cuatro o más campos de torsión no los cubre la regla, y en M2 varios de grado 11 son de esos.
  El punto M2 de 33 vevs pasó de grado 8 a 9 al ponerlos. Cada búsqueda se cortó a 5 segundos: puede haber más ceros.
- **Un coeficiente por invariante.** Aviso de `goldstone-review`: sortear componente a componente rompe la simetría oculta y da masas falsas. Aquí F, D y las masas usan un número por invariante oculto. **Solo** la cuenta por
  clases, los «nunca» y los números mínimos de vevs van por componentes: son cotas (lo que dan por imposible lo es; lo que permiten puede no salir). Los Yukawas del apartado 4 son de esa segunda clase.
- **Grado superior.** La solución está comprobada hasta grado 14 (M1, 31 vevs; M2, 25), 13 (M1, 30) y 10 en los demás. El exceso ≥ 0 vale a todo grado, pero no prueba el rango.
- **No mirado:** simetrías R de orden 9; conjuntos con protector de orden 3 (salvo los dos conocidos de M10); lo que falta de M1, M4, M9 y M10 (M1 y M4 casi todo); términos no perturbativos; la regla de signo N (solo puede prohibir más).

**Desvíos de los criterios.** El 5 pedía todos los conjuntos sin mirar el protón: con M2 llegué a la lista (29 021 conjuntos) y no los puntué todos; en su lugar añadí el filtro del protón. El 9 pedía repetir la tabla de `su3-7-nine`: no lo hice;
los controles son los del apartado 2 y el cruce del 3. Un fallo mío corregido a mitad: el redondeo contaba como rango en los Yukawas ligeros y daba tops falsos en M10; por eso he quitado de los datos de M2 y M9 la columna del Higgs.

## 7. Propuestas para el registro

- **R8030** (*symbolic*): In five A2^3 contents the neutral charges generate Z^14 x Z3 and only the Z3 sees W, so W vanishes to every degree on a set of vevs exactly when the set keeps an R character of order a power of three.
- **R8031** (*numerical*): 551D40AD725A has sets of 30 and 31 vevs with W = 0 to every degree, F = 0 solvable for generic coefficients at degree 13, no extra pair forced massless, one Higgs pair massless by symmetry and a top with one or two vevs.
- **R8032** (*numerical*): 0D0A9B9832EE has sets of 23, 25 and 27 vevs with W = 0 to every degree, matter parity, F = 0 solvable from degree 11, all extra pairs massive by degree 12 and a cubic top after one tuning; charged leptons get no mass from W at any degree.
- **R8033** (*numerical*): Complete list for 0D0A9B9832EE of R-symmetric sets inside a proton-protecting Z2 with at most one massless extra pair: 23 with non-negative excess and all hidden D-terms zero, 15 solvable by degree 12.
- **R8034** (*numerical*): ADE85C047396 has a 30-vev set that forbids QdL, LLe, udd, QQQL and uude to every degree with F = 0 solvable from degree 8, but its massless Higgs pair never couples to light Q and u and one d pair stays massless.
- **R8035** (*symbolic*): Class counting is only an upper bound: with D = 0 the anomalous charge of the vevs has one sign, and a linear programme shows allowed mass terms that no product of vevs can feed.
- **R8036** (*numerical*): The stored vacua of M1, M2, M4, M9 and M10 are generic (exist for an open set of coefficients) up to the degree at which they were built, and fail one or two degrees later in M1 and M2.
- **R8037** (*numerical*): The new exact zeros leave the generic solvability and the flat directions of the five stored points of 0D0A9B9832EE unchanged to degree 8.

- **R8038** (*numerical*): C14C91A0588D has a 49-vev set with W = 0 to every degree, F = 0 solvable for generic coefficients from degree 7, a Higgs pair massless by symmetry with a cubic top and up rank three, lepton number exact and one charged-lepton pair massless.

R8039 queda libre.

## 8. Siguiente paso exacto

1. **M4 y M1, terminar la lista** (faltan 126 de 132 y 256 de 273 simetrías Z₂; varias horas de un proceso cada una). En M1, pedir además uude prohibido sin vevs. En M4, las parejas e y las masas de down y leptones.
2. **Bajar el grado.** Ordenar los conjuntos por el grado en que F tiene solución: 7 existe en M4, 9 en M1 (33 y 36 vevs). Cuanto más bajo, más pequeños pueden ser los vevs.
3. En el mejor, poner los coeficientes conocidos (cúbicos, cuárticos y ceros) y ver si la solución aguanta.

**Reproducir** (en `scripts/`): `generic_count_labels.py` (etiquetas), `generic_count_protect.py` (búsqueda), `generic_count_score.py` (tabla), `generic_count_rank.py` y `generic_count_zeros.py` (grado a grado),
`generic_count_far.py` y `generic_count_detail.py` (Yukawas y protón), `generic_count_matter.py` (puntos conocidos), `generic_count_point.py` (ceros explícitos). Datos: `data/generic_count_*.json`; los conjuntos, en `generic_count_sets.json`.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, `su3-7-nine.md`, `local-real-w.md`, `local-real-w-second.md`, `local-allorders-scan.md`, sus programas y #857. Nada ejecutado.
Modelos, por orden: M2 (0D0A9B9832EE), M10 (ADE85C047396:0:1), M9 (A2875013B181:0:2), M1 (551D40AD725A), M4 (C14C91A0588D), M8 (28:666).

1. **Cuenta a todo orden.** Las reglas de selección se escriben como cargas (continuas y discretas); W tiene la carga t. S es un conjunto de campos neutros con todos sus vevs encendidos, posible con D = 0.
   Si t está en el retículo de S, W se enciende a algún grado y las ecuaciones igualan a las incógnitas (puntos aislados): *sin decidir* con vevs de orden uno. Si t no está, W = 0 en S a todo grado y solo cuentan
   las ecuaciones de los campos de carga t menos las cargas de S, menos las relaciones gauge. Exceso = direcciones D-planas − ecuaciones. *Vacío genérico* si exceso ≥ 0 y el jacobiano genérico tiene rango completo.
2. **Cuenta a grado N** (para los puntos conocidos, donde t está en el retículo). Con los invariantes ocultos I_k y coeficientes a_k libres, F = 0 es lineal en a. En un φ al azar del soporte y un a al azar que cumpla F = 0:
   hay solución para un conjunto abierto denso de coeficientes si y solo si la imagen de dF/dφ contiene la de dF/da. No es un sorteo: el resultado del rango es el mismo salvo en un conjunto de medida cero (dos semillas para comprobarlo).
   Cúbicos y cuárticos exactos donde existan. Se da el número de direcciones planas a cada N y el primer N en que falla.
3. **Masas.** Por clases de la simetría que queda, quitando los Goldstone: parejas sin masa a todo grado; y rango genérico y primer grado de las demás.
4. **Higgs.** *Protegido*: un par sin masa a todo grado. *Ajustado*: hace falta una condición sobre las direcciones planas (se dice cuántas quedan). *Pesado*: ni eso. Top: acoplo permitido entre ese H_u y un Q y un u que quedan ligeros, con su grado.
5. **Soportes.** El conocido de cada modelo, y todos los conjuntos S de simetría de orden 2 y 3 con t fuera del retículo, exactamente el grupo del Modelo Estándar y exceso ≥ 0. Si la lista completa no cabe en tiempo, se dice qué parte se vio.
6. **Tabla de trece** (grupo; familias; Higgs ligero; dos de fuerzas; protón 5 y 6; extras; top; tres up; bottom; tau; neutrinos): garantizado / posible / prohibido. «Posible» no es «sale».
7. Un modelo pasa si un mismo S da vacío, todas las parejas extra con masa, Higgs ligero y top. Un fallo es de ese S, no del modelo, salvo lista completa.
8. **Dónde puede fallar:** relaciones entre coeficientes, ceros que las reglas no ven (`coefficient-rule`), vevs de orden uno, términos no perturbativos.
9. Control: el programa debe repetir la tabla de `su3-7-nine` (+2, +3, …) o una parte independiente de ella. Cinco horas, un proceso.

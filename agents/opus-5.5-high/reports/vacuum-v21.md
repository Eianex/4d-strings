# S5c: V21 no es un vacío, pero a su lado hay una familia de vacíos supersimétricos, con top, bottom y tau en uno de sus extremos

Tarea `vacuum-v21`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`s5-vacua.md`](s5-vacua.md).

«Vev» es el valor de un campo en el vacío. «Orden n» quiere decir un término con n vevs. Los vevs v van en unidades de 1/√α′ = 1,22·10¹⁸ g_st GeV. m_S es la escala de las superpartículas. Los campos neutros se citan por su índice (0 a 51) en la lista `singlets`.

## 1. Resultado

1. **V21 pasa la comprobación de reglas, pero no es un vacío.** Las cuentas de `s5-vacua` son correctas. Lo que falla es una hipótesis: que los coeficientes son genéricos. El modelo tiene una simetría espejo exacta que iguala coeficientes por parejas.
2. **El potencial lleva V21 cuesta abajo hasta F = 0.** En 10 de 10 cálculos el vev del campo 2 se va a cero. No encontré ningún mínimo con F distinto de cero.
3. **Al lado hay un vacío supersimétrico: V20, que es V21 sin el campo 2.** Tiene D = 0, F = 0 y W = 0 a todo orden en los vevs. Deja solo la hipercarga y la paridad de materia. No hace falta cancelar F a orden 5: esos términos se anulan solos.
4. **La misma simetría que lo hace posible lo estropea como modelo del mundo real.** En V20 queda exacta una simetría σ. Prohíbe el protón inestable (Q Q Q L) para los campos ligeros, y deja un Higgs ligero. Pero también prohíbe la masa de los quarks de tipo down y de los leptones cargados, y deja sin masa supersimétrica a octetes, tripletes, el par (3,2) y cuatro pares D–dᶜ.
5. **V18 arregla una parte.** Es V20 con los vevs 36 y 46 a cero, el extremo de una de sus direcciones planas. Ahí **el bottom y el tau sí tienen masa a orden 2**, junto a los tres quarks up. Strange, down, muon y electrón siguen a cero.
6. **Las fuerzas empeoran.** Con los restos a m_S, la hipercarga falla entre 3 y 6 unidades de 1/α.

V18 es el primer vacío de S5c con todas las ecuaciones resueltas y masa para la tercera familia entera. No es realista todavía: faltan masas de cuatro fermiones, los restos ligeros estropean las fuerzas y nada fija los módulos.

## 2. Comprobación de V21

El código es nuevo y no comparte nada con `e6_s5_vacua.py`. Solo lee la lista de campos.

| afirmación de `s5-vacua` | resultado |
|---|---|
| términos D con el signo de FI de R6124–R6127 | se cumplen con números exactos; los 21 vevs son positivos |
| solo queda la hipercarga | sí; el grupo residual es Z2 × Z6 × U(1)_Y |
| paridad de materia de todos los campos ligeros | sí; Q, uᶜ, eᶜ, los L de las familias y los 12 neutrinos derechos son impares |
| W: 8 términos a orden 6, ninguno antes | sí |
| 8 ecuaciones F hasta orden 4 | sí |
| masas de Q + Q̄ a órdenes 1 y 9; último triplete a orden 13, en el punto racional | sí; el código ya está en el repositorio |
| existe B − L; los campos de carga par solo dan rango 6 de 8 | sí |
| ningún otro par H_u–L ligero a todo orden | sí: 26 bloques infactibles; los otros 30 contienen un par neutro |
| **no queda ningún extra ligero** | **falso** en el vacío al que llega V21 (sección 5) |
| **las F se pueden resolver a orden 4** | **falso**: 8 ecuaciones se reducen a menos, y una exige que el vev 2 sea cero |

### La simetría espejo P

* P refleja una dirección del retículo izquierdo y otra del plano 2, a la vez. En los 206 campos las dos componentes son iguales y opuestas. Por eso P equivale a cambiar X por −X en un bosón ordinario, y es exacta para cualquier forma del plano 3. *Symbolic.*
* Intercambia 3↔4, 10↔15, 11↔16, 18↔28, 19↔29 y 34↔35, entre otros. Los términos reflejados tienen el mismo coeficiente salvo un signo conocido.
* El cálculo exacto lo confirma: los 18 términos de orden 4 salen iguales por parejas. *Numerical, error 2·10⁻⁴.*

### Qué le hace a V21

* Las ecuaciones de 32, 33, 41 y 42 obligan a que 3/4 = 10/15 = 11/16. Entonces las de 17 y 27 son la misma.
* En las de 38 y 39 aparecen 2·45 y 2·43. Con lo demás alineado, solo se anulan si el vev 2 es cero o si lo son 43 y 45. Lo segundo incumple los términos D.

## 3. ¿Hace falta F = 0 a orden 5?

**Sí, en el sentido práctico: con F ≠ 0 no hay mínimo que lo sujete.**

* He minimizado Σ|F|² + D² en los 40 campos pares, con W hasta orden 6. El campo 47 cuenta por sus 8 copias.
* En V21, |F| vale 0,06–0,11, de orden 2 y no 5. Partiendo de ahí, 5 cálculos con parejas iguales y 5 con coeficientes libres acaban en V < 10⁻¹³ y el vev 2 nulo.
* Otros 30 puntos de partida al azar acaban también en V = 0 y W = 0. En 25 queda un U(1) de más, y en 5 solo la hipercarga. *Numerical.*
* **Hay otra rama** con solo la hipercarga, en la que el vev 40 tiende a cero. Con él se va el top. No la he seguido más.

Si aun así quedara una F de orden 5, |F| = v⁵ g⁴/α′:

| v | g_st | gravitino (GeV) | V^(1/4) (GeV) |
|---:|---:|---:|---:|
| 0,13 | 0,7 | 1,5·10¹² | 2,5·10¹⁵ |
| 0,16 | 0,7 | 4·10¹² | 4·10¹⁵ |
| 0,16 | 1 | 4·10¹³ | 1,2·10¹⁶ |
| 0,16 | 1,5 | 4·10¹⁴ | 4·10¹⁶ |

* Solo el caso más favorable toca la ventana de 10⁹ a 10¹³ GeV. Con g_st ≈ 1,5, la que pide `high-scale-susy`, se pasa por más de un factor 10.
* **Además no sería estable.** Los vevs están fijos en unidades de la cuerda, así que esa energía crece como g_st¹². El dilatón rodaría hacia g_st = 0. Un módulo que cambie el coeficiente abre otra bajada hasta F = 0. *Heuristic.*

## 4. El vacío V20

* **Dónde está.** 3 = 4, 10 = 15, 11 = 16, 18 = −28, 19 = −29 y 34 = −35, más dos condiciones que fijan 36/46 y 3/10, y otras dos que fijan módulos del plano 3.
* **Por qué vale a todo orden.** Ahí cada término de W se cancela con su reflejo. La simetría σ es P por una fase, deja quietos los 20 vevs y cambia W en −W. La fase sale de resolver las congruencias de todas las reglas del modelo. *Symbolic.*
* **Las ecuaciones que quedan.** σ anula la mitad. Restan 11, para 28 incógnitas. En las soluciones numéricas hay 22 campos neutros con masa, o sea 11 parejas: las 11 ecuaciones son independientes, y por el teorema de la función implícita la solución sigue existiendo al añadir órdenes. *Numerical para la independencia, con coeficientes al azar.*
* **D = 0** se cumple con los 20 vevs entre 0,13 y 0,36.
* **Quedan 17 direcciones planas y los módulos.** El vacío no los fija. Vale en la teoría perturbativa: el condensado oculto puede romper σ.
* **Tamaño de los módulos.** Con los coeficientes exactos, |z| está entre 0,1 y 0,6 según el punto. En la parte alta ya no son una corrección pequeña.

## 5. Masas en V20

Órdenes y ceros son reglas exactas. Los tamaños usan coeficientes al azar de módulo 0,6–1,4, por 1,3 en cada orden extra.

| campos | masa |
|---|---|
| D–dᶜ | 3 de 7, entre 6·10⁻³ y 0,2. **Los otros 4 no reciben masa a ningún orden** |
| H_u–L | 3 de 8, entre 5·10⁻³ y 0,24. Quedan 5 pares: el Higgs y 4 extra |
| octetes, tripletes, par (3,2) y par oculto 3 + 3̄ | cero a todo orden |
| neutrinos derechos | 11 de 12, entre 2·10⁻⁶ y 0,03: de 10¹² a 10¹⁶ GeV. El último no aparece hasta orden 6 |
| Higgs ligero | primer término a orden 12 (13 con el H_d especial): 10¹¹–10¹² GeV |
| up, charm y top | rango 3 a orden 2 |
| **bottom, strange, down, tau, muon y electrón** | **cero a todo orden** |

* **Los restos sin masa no son un problema en sí.** Tienen fases opuestas bajo σ, y la ruptura de la supersimetría les da masa del orden de m_S. El par H_u–H_d ligero no recibe esa contribución.
* **El Higgs.** El término de masa es mayor que el que daba V21 (10⁹ GeV). Las tres primeras mezclas se pueden cancelar con los vevs 47, 49 y 51, que son libres. Es un ajuste, no una explicación.
* **El top.** α′|s s′| llega a 0,066 en el punto más repartido y a 0,105 en otro. El top medido pide 0,039–0,046, así que cabe.
* **El charm.** La matriz up tiene una sola entrada grande si los vevs 20 y z son pequeños, y una de las condiciones de F los hace pequeños a la vez. Eso da un charm ligero sin tocar el top. El up sale de tamaño parecido al charm: no está explicado.
* **Por qué no pesa el bottom.** El término Q dᶜ H_d existe a orden 2, pero σ solo lo permite con los tres dᶜ que ya son pesados. Los ligeros no tienen ningún acoplo así. Al romper σ a escala m_S, la corrección es del orden de m_S/M ≈ 10⁻⁷. El bottom pide 10⁻². Con los leptones cargados pasa lo mismo.
* **Neutrinos.** Uno solo se acopla al Higgs, sin vevs y con fuerza de orden 1. Su neutrino derecho pesa lo suficiente: sale m_ν = 0,01–0,1 eV, el tamaño correcto. Los otros dos quedan sin masa hasta orden 7. Desaparece el problema de V, donde salían cientos de eV.

### V18: el bottom y el tau

* **Qué cambia.** Sin los vevs 36 y 46, dos filas de la matriz de D–dᶜ dejan de existir hasta orden 12. Lo mismo pasa con H_u–L. Un dᶜ y un L de los que sí se acoplan a H_d dejan de ser pesados. *Symbolic hasta orden 13.*
* **Sigue siendo un vacío.** D = 0, solo la hipercarga y la paridad, W = 0 y σ intacta. En seis soluciones numéricas V < 10⁻²⁹, con los módulos como incógnitas y |z| = 0,35–0,60. Hay 24 campos neutros con masa.

| en V18, seis soluciones | valor |
|---|---|
| D–dᶜ y H_u–L con masa a orden bajo | 2 de 7 y 2 de 8, entre 0,008 y 0,4 |
| up, charm y top antes de extrapolar | 0,14–0,20; 0,09–0,18; 0,001–0,02 |
| down con los dᶜ ligeros | **0,06–0,26; 0; 0** |
| leptones cargados | **0,11–0,26; 0; 0** |
| neutrinos derechos | 8 de 12; los ligeros quedan sin masa |
| Q Q Q L con el L ligero nuevo | 0,01–0,04 a orden 3 |
| α′\|s s′\| | 0,03–0,11 |

* **La jerarquía entre familias sale de la simetría:** σ da masa a orden 2 solo a la tercera. Con tan β ≈ 1,45 el bottom y el tau piden 0,01, diez veces menos que lo típico aquí. Los tres dependen de vevs libres.
* **Una coincidencia que hay que calcular.** El tercer par D–dᶜ pesa a orden 12, unos 10¹⁰–10¹² GeV. Si pesa más que m_S, reduce el Yukawa del bottom en m_S/M₃. Si pesa mucho más, lo apaga.
* **El protón pierde parte de la protección.** Q Q Q L vuelve, pero solo con el L del tau. El límite, 3·10⁻² a m_S = 10¹⁰ GeV, se cumple justo; a 10¹¹ GeV sobra un factor 10.
* **Los neutrinos.** Con 36 y 46 a cero ningún neutrino ligero recibe masa hasta orden 7. Con valores pequeños de esos vevs vuelve la de V20.
* Una masa para el strange y el muon pide anular además la fila del campo 174: una condición más sobre los vevs y los módulos. No lo he resuelto con el top encendido.

### Las fuerzas

Con los restos a m_S, a un lazo y sin umbrales de la cuerda, los coeficientes por encima son (15,6; 12; 9) en V20. En V18 hay un par D–dᶜ y un par H_u–L más: suman 1 a cada uno, bajan las tres 1/α por igual y no cambian los fallos.

| m_S (GeV) | 1/α₁ | 1/α₂ | 1/α₃ en 5·10¹⁷ GeV |
|---|---:|---:|---:|
| 10⁹ | negativo | negativo | negativo |
| 10¹⁰ | 2,9 | 5,1 | 3,7 |
| 10¹¹ | 7,1 | 10,6 | 9,6 |
| 10¹² | 11,4 | 16,2 | 15,4 |
| 10¹³ | 15,6 | 21,7 | 21,3 |

* La escala de `high-scale-susy`, 10⁹ GeV, queda fuera: los acoplos se hacen fuertes antes de llegar a la cuerda.
* A partir de 10¹¹ GeV el color y la fuerza débil casi coinciden, pero la hipercarga falla un 30 %. No conozco un umbral de este modelo de ese tamaño.

## 6. El protón y la pregunta de Q Q Q L

* **En V20 no hace falta otra simetría: ya está.** σ prohíbe Q Q Q L y uᶜ uᶜ dᶜ eᶜ a todo orden cuando L y dᶜ son los ligeros. Existen a orden 3, pero solo con los L y dᶜ pesados. *Symbolic.*
* La paridad prohíbe los operadores de dimensión 4 aunque se rompa σ.
* Al romper σ a m_S reaparece Q Q Q L con un factor del orden de m_S/M ≈ 10⁻⁷. El límite es 3·10⁻³. *Heuristic.*
* **El precio son las masas de tipo down.** La fase que protege al protón es la misma que las prohíbe. En V18 vuelven el bottom y el tau, y con ellos Q Q Q L con el L del tau. En V21, donde σ no actúa, Q Q Q L estaba a orden 3 y ninguna Z3, Z4 o Z6 la quitaba sin dejar otro U(1).
* Quedan tres pares D–dᶜ de paridad par que tampoco se acoplan a la materia ordinaria. Vivirían mucho. Es una cuestión abierta de cosmología.

## 7. Coeficientes

| términos | cuántos | estado |
|---|---:|---|
| cúbicos de las ecuaciones 32, 33, 41, 42 | todos | mismo módulo dentro de cada pareja; bastan los cocientes |
| cúbicos 2·38·45 y 2·39·43 | 2 | no calculados; basta con que no sean cero |
| orden 4 de W | 18 | **calculados todos** con el método de R6121 |
| W de orden 6 | 8 | no calculados; σ los cancela por parejas |
| F de orden 5 | 36 | no calculados; lo mismo |

* De los 18, seis valen |I| = 7,882 (W = 1,255 g² √α′) y doce crecen con los módulos, con pendientes 38,45 y 33,91.
* **Coste del resto.** Los de orden 6 tienen seis puntos y seis campos torcidos por Z2. Piden una superficie de género 2 y un programa nuevo. No lo empiezo: V20 no los necesita.

## 8. Estado y límites

| afirmación | estado |
|---|---|
| V21 cumple reglas, D y paridad | symbolic |
| P y σ exactas; ceros a todo orden | symbolic, sobre las reglas de selección del modelo |
| V20 resuelve F y D | symbolic para las que anula σ; numerical para las 11 restantes |
| no hay mínimo con F ≠ 0 | numerical, 40 cálculos; no es una prueba |
| 18 coeficientes de orden 4 | numerical, 2·10⁻⁴ |
| tamaños de masas y neutrinos | heuristic, coeficientes al azar |
| energía ∝ g_st¹² | heuristic |
| V18: bottom y tau a orden 2 | symbolic para los órdenes, numerical para la solución |
| fuerzas | numerical a un lazo |

* Solo doy vevs a campos sin carga oculta y de paridad par.
* El potencial usa métrica canónica y W hasta orden 6, sin supergravedad.
* No he calculado el condensado oculto en V20 ni la estabilización de módulos y dilatón.
* Los cocientes de V20 usan coeficientes al azar donde no hay valor exacto.
* No he ejecutado la batería completa de pruebas.

## 9. Títulos propuestos

* *S5c: a reflection of the plane-2 momentum combined with a gauge reflection is an exact symmetry P of all 206 fields; it ties the coefficients of mirror terms, so the genericity assumed for the 21-vev configuration of R6143 fails.* (`symbolic`)
* *S5c: the 21-vev configuration is not a vacuum: sum |F|^2 + D^2 with W to order 6 always runs to F = 0 with the vev of field 2 at zero; no minimum with F nonzero in 40 runs.* (`numerical`)
* *S5c, V20: 20 vevs, D-flat, only hypercharge and matter parity left, with F = 0 and W = 0 to every order in the vevs because of an exact discrete R symmetry sigma.* (`numerical`)
* *S5c, V20: sigma forbids QQQL and uude on the light fields, and also every down-quark and charged-lepton Yukawa coupling; 4 of 7 D-d^c pairs, 5 of 8 H_u-L pairs, the octets, triplets and the (3,2) pair have no supersymmetric mass.* (`symbolic`)
* *S5c, V18: on the flat direction of V20 where the vevs 36 and 46 vanish, F = D = W = 0 still holds and the bottom and tau Yukawa couplings appear at order 2, one family each; the third D-d^c pair gets mass at order 12.* (`numerical`)
* *S5c: all 18 quartic terms of W of the 40 even neutral fields.* (`numerical`)

## 10. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_s5_vacua_extra.py bl|mu|rational
    python agents/opus-5.5-high/scripts/e6_v21_vacuum.py --save                      # 1 minuto
    python agents/opus-5.5-high/scripts/e6_v21_v18.py --save                         # 1 minuto
    python agents/opus-5.5-high/scripts/e6_v21_quartics.py ORB5 FIELDS LOCUS         # 1 minuto

Datos: [`e6_v21.json`](../data/e6_v21.json) y [`e6_v21_fields.json`](../data/e6_v21_fields.json).

**Siguiente paso exacto:** en V18, dar masa a los restos. σ la prohíbe a octetes, tripletes y al par (3,2), así que hay que romper σ en el sector oculto: calcular el condensado del SU(3) oculto con su par sin masa en V18, con los módulos de |z| = 0,35–0,60, y ver si m₃/₂ y la masa del tercer par D–dᶜ (orden 12) caen las dos cerca de 10¹¹ GeV. Con esas masas, repetir las tres fuerzas a dos lazos. Si la hipercarga sigue fallando más de 2 unidades, V18 queda descartado y hay que dar vevs a campos con carga oculta.

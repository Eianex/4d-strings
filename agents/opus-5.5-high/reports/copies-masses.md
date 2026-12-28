# COPIES-MASSES: tres copias y un Higgs protegido caben juntos. Lo que falla en las cuerdas guardadas son las masas: el charm sale tan pesado como el top

> **Nota (integración 42, 28 de diciembre de 2026).** El color dentro de un grupo mayor (los 212 casos de R9406) es cosa de las componentes E6 de esa red, no de las copias. En componentes A_n el color es simple ([asym-planes.md](asym-planes.md), R9440, R9441).

> **Nota (integración 41, 28 de diciembre de 2026).** Registrado como R9400 a R9411. **Dos hipótesis de R9404 y R9405 que hay que decir en el enunciado:** el orden de la simetría está hecho solo de 2 y 3 (con 5 o 7 la lista crece y el paso 4 no cierra), y la red admite también el giro de orden 3 (por eso no aparece el orden 16). R9400 es el teorema de Koide.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9400 a R9419, solo propuestas. Un autor, sin revisar. Cuerda heterótica, supersimetría, nivel árbol. Continúa [planes-fraction.md](planes-fraction.md) y [order6.md](order6.md).

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Simetría de familias **exacta**, un par de Higgs, masas distintas | solo puede haber mezcla de quarks si la simetría trata igual a las tres Q. Entonces no las intercambia | mezcla 3 × 3 con copias relacionadas por una simetría exacta | Es demostración; conocido (Koide 2004) |
| Tres copias, simetría que las relaciona rota **solo por vevs**, otra simetría que protege el Higgs | **las dos cosas caben**. La solución más pequeña con neutrinos de Majorana es de orden 4: materia 1, Higgs 0, W 2 | una regla de clases que lo cierre | Lista completa, órdenes 2 a 9. Y hay cuerdas guardadas que la cumplen (R8590) |
| Lo mismo con orden 3 o 9, cargas enteras, tres familias | **imposible** | una solución de clases | Lista completa y demostración para el 3 |
| Las tres copias son los **tres planos**, cargas enteras, Higgs protegido, mezcla completa | la media vuelta **derecha** de los tres planos es simetría exacta. En E₈ × E₈ simétrica eso es imposible: **izquierda y derecha tienen que ser distintas** | una cuerda simétrica así; o que tampoco la asimétrica lo permita | Lo primero, demostración (con R9301). Lo segundo, **no**: hay un ejemplo parcial |
| Dos copias y una familia de otro sitio | **nada obliga a que el total sea tres** | una anomalía que fije el número de familias | Es demostración: cada familia completa se cancela sola |
| Copias en los tres puntos de un plano, masas al orden más bajo | o las tres masas son iguales, o los datos no encajan en el ajuste | coeficientes que encajen | Lo primero, demostración. Lo segundo, ajuste numérico, **no es prueba** |
| Cuerda 407·707, elegida antes de mirar | m_c/m_t = 1 y m_s/m_b = 1, con corrección relativa de orden ε⁷ | un término de orden más bajo que distinga los puntos | Sí, programa entero: el primero tiene 9 vevs, frente a 2 |

D = 4 está puesto en todo el informe.

## Resultado

1. **«Tres copias» y «Higgs protegido» no chocan.** Chocaban en los planos de Z₃ simétrico porque allí la misma simetría hacía las dos cosas. Si la protección viene de otro plano, las tres copias quedan en la misma clase.
2. **Para los planos hay una condición que fuerza la asimetría.** Tres copias de los planos, un Higgs protegido y mezcla de quarks piden una simetría que gire media vuelta los tres planos **solo por la derecha**. Es la relación que esta línea buscaba, con sus hipótesis delante.
3. **El choque real está en las masas.** Copias casi iguales dan masas casi iguales. El top exige que la simetría esté rota en al menos la mitad de su masa.
4. **2 + 1 no recupera el «por qué tres».** Por esa vía se pierde, sin matices.
5. **Las dos cuerdas miradas fallan** en los observables reservados de masas. En los del protón, bien.

## 1. Qué masas permite cada tipo de copia

M es la matriz de masas de quarks. Con una simetría exacta y un Higgs, M M† no mezcla Q de distinta clase.

| las tres Q | M M† con P exacta | masas | mezcla | qué falla primero, medido |
|---|---|---|---|---|
| triplete de un grupo no abeliano | múltiplo de la unidad | m, m, m | sin sentido | **m_c/m_t = 0,0036**, no 1 |
| permutación completa de tres | unidad más matriz de unos | m₁, m₂, m₂ | la pareja, aislada de la tercera | **m_u/m_c = 0,002**, no 1; V_cb = 0 |
| permutación cíclica | tres masas libres | m₁, m₂, m₃ | ninguna | **V_us = 0,22**, no 0 |
| solo dos copias | bloque 2 + 1 | pareja igual, tercera libre | la tercera, aislada | m_u/m_c y V_cb |

*Simbólico.* Es el teorema de [Koide, hep-ph/0406286](https://arxiv.org/abs/hep-ph/0406286), aplicado aquí.

**Rota solo por vevs.** Con vevs bastantes y coeficientes generales, M puede ser cualquier matriz de rango 3. Lo que se conserva es una cota: si M = (parte invariante) + δ, entonces

- triplete: δ ≥ (m_t − m_u)/2, **la mitad del top**. La simetría no es ni aproximada
- permutación de tres, o dos copias: δ ≥ (m_c − m_u)/2 = 0,002 m_t arriba y 0,009 m_b abajo. Para V_cb = 0,04 hace falta un 4 % en uno de los dos

**Lectura.** Una permutación de tres copias ya se parte sola en 1 + 2: la suma de las tres y una pareja. El patrón 2 + 1 de los datos es ese, con el top en la suma. Un triplete de verdad no lo da. *Simbólico; las masas son a M_Z y aproximadas.*

## 2. ¿Se pueden tener las dos cosas?

**Las condiciones.** g es la simetría que queda. t es la clase de W y μ la de H_u H_d. Con un par de Higgs y V_us, V_cb, V_ub distintos de cero:

- las tres Q tienen la misma clase q. También las tres u y las tres d: u = t − q − h_u, d = t − q − h_d
- leptones: e = t − l − h_d, y 2(l + h_u) = t si los neutrinos son de Majorana
- Higgs protegido: μ ≠ t
- anomalías: las dos igualdades de la sección 3

Todas las copias en una clase quiere decir que **g conmuta con el grupo que las relaciona**, si este es irreducible. Los vevs son neutros bajo g y se reparten de forma desigual entre las copias.

| orden de g | k_Y = 5/3 | k_Y = 17/3 |
|---|---|---|
| 2 | sí, pero sin LLH_uH_u en W | igual |
| **3** | **no** | **no** |
| **4** | **sí: 8 soluciones**, todas con W → −W | sí: 8 |
| 9 | no | no |

- **La más pequeña con neutrinos de Majorana:** materia 1, Higgs 0, W 2, módulo 4. Las otras siete son ella combinada con la hipercarga, el centro de la fuerza débil y su propio cuadrado. Es la Z₄ᴿ conocida ([1009.0905](https://arxiv.org/abs/1009.0905)). QLd, LLe, udd, LH_u, QQQL y uude quedan prohibidos en las ocho.
- **Orden 3:** las anomalías dan μ = t. Con cargas fraccionarias de denominador múltiplo de 3 ese argumento no vale. No lo cierro.

*Simbólico para el orden 3; lista completa para los demás, con cargas enteras.* No miré órdenes mayores que 9: a mano, el orden 27 sí cabe en k_Y = 5/3.

**Ya existe en cuerdas guardadas.** En Z₃ × Z₃ con una línea, las copias son los tres puntos de un plano y la protección es la media vuelta de otro (R8580, R8590, R8727). Todas tienen k_Y = 17/3, y sus fuerzas piden acoplo fuerte.

## 3. Los tres planos fuerzan una cuerda asimétrica

**Enunciado (R9405).** Hipótesis: tres Q que son una copia por plano; una simetría exacta prohíbe la masa del Higgs por la clase de W; un par de Higgs; mezcla completa; cargas enteras. Entonces la media vuelta de los tres planos derechos es simetría exacta, salvo giros del propio grupo.

**Prueba.**

1. La mezcla pide que los tres planos derechos giren el mismo ángulo ζ (R9300).
2. Ese giro es simetría de una red de rango 28. Cada raíz primitiva del mismo orden aparece tres veces, y eso solo deja los órdenes 1, 2, 3, 4, 6, 8, 9, 12, 18 y 24.
3. Si el orden es par, una potencia de la simetría es la media vuelta.
4. Si es 1, 3 o 9, la clase de W cumple 3t = 0. Con cargas enteras y tres familias, (3L − 5)(μ − t) = 3t = 0. El factor 3L − 5 no tiene divisores 2 ni 3, porque L es par. Luego μ = t: no protege.

**Consecuencia.** En E₈ × E₈ con giro simétrico, esa media vuelta deja un número par de tríos de Q (R9301): **tres es imposible**. Hace falta una cuerda donde la simetría actúe distinto a izquierda y derecha. *Simbólico.* Usa R9300 y R9301, sin revisar. No explica por qué las copias serían los planos.

**¿Sirve de algo soltar la simetría izquierda-derecha? Sí.** En la red de E₆⁴ con la parte derecha en E₆:

- la simetría hace −1 a la derecha y (a, b, c, d) → (a, −b, −d, −c) a la izquierda. Es la media vuelta más un intercambio de dos E₆. Es automorfismo exacto de la red
- el primer E₆ queda quieto entero. Ahí hay **tres** tipos de (3, 2), no seis, y la paridad que lo prohibía desaparece: 144 de 512 elecciones de fases dan un trío neto con color y fuerza débil separados dentro de ese E₆
- **un ejemplo con todo el color contado:** ningún bosón (3, 2), tres Q netas, **todas de los planos**, ninguna en los puntos fijos, anomalía de color 0. La simetría deja quieta la carga de cada Q

*Numérico.* **No es un modelo.** El color está dentro de un grupo mayor, con dos tipos de bosón extra (3, 1) y sus conjugados. Pasa en los 212 casos que miré con un trío neto de planos, y no sé por qué. No he buscado hipercarga, ni contado L y e, ni D = 0, ni masas. Tampoco he comprobado los signos de los operadores girados. Hay un trío extra de parejas Q.

## 4. Dos copias más una: ¿sigue saliendo tres?

Sumo las anomalías con n familias, sin poner n = 3. L = k_Y/2 + 7/6, y B es la clase de QQQL:

- **(1 + n(L − 2)) μ = (3L − 2) t**
- **n (B − 2t + μ) = 2t − μ**; si las familias difieren, el lado izquierdo es la suma de cada una

**Con k_Y = 5/3 (L = 2), n desaparece de la primera:** μ = 4t para cualquier número de familias.

| n familias, W → −W, orden 4 | ¿Higgs protegido? | ¿operadores del protón? |
|---|---|---|
| impar: 1, 3, 5, 7 | siempre | todos prohibidos |
| par: 2, 4, 6 | siempre | algunas soluciones los permiten |

- **No sale tres.** Da igual de dónde venga cada familia: una familia completa se cancela sola. Con 2 + 1, el uno se añade a mano. **El «por qué tres» se pierde en esa vía.**
- Queda una relación más débil: **un número impar de familias** une la protección del Higgs y la del protón. Vale igual con 1 o 5. Ya estaba en R9120 y R9122.
- Con los tres puntos de un plano el tres sigue siendo geometría: un punto, una copia. Tampoco es obligado, porque puede haber cero, uno o varios tríos.

*Simbólico; la lista de clases coincide, n de 1 a 7 y órdenes hasta 9.*

## 5. Las masas de tres copias en los puntos

Q en el punto a, u en el b y el Higgs en el c. La regla del plano deja dos casos, si los vevs que dan la masa están fuera de ese plano:

1. **El Higgs no está en los puntos.** Entonces a = b, y las tres copias tienen el mismo coeficiente. **M es un múltiplo de la unidad: tres masas iguales.** *Simbólico.*
2. **El Higgs está en los puntos,** con dirección (h₀, h₁, h₂). Los tres puntos son iguales (coeficiente 1) o todos distintos (coeficiente r):

| | b = 0 | b = 1 | b = 2 |
|---|---|---|---|
| a = 0 | h₀ | r h₂ | r h₁ |
| a = 1 | r h₂ | h₁ | r h₀ |
| a = 2 | r h₁ | r h₀ | h₂ |

Con r = 0 y con r = 1 no hay mezcla, sea cual sea h. *Simbólico.* Entre medias ajusté los diez números de los quarks, con |r| ≤ 1:

| supuesto | χ² mínimo hallado | qué falla |
|---|---|---|
| r igual arriba y abajo, que es lo físico (depende solo del tamaño del plano) | 708 | m_s = m_b, y charm 2,6 veces de más |
| además la misma dirección h | 1777 | no hay mezcla |
| r = 0, plano grande | 1356 | no hay mezcla |
| r distinto arriba y abajo | 256 | m_s/m_b = 0,28 en vez de 0,019 |

**Ninguno encaja.** *Numérico: 150 arranques y 150 saltos por caso, sin demostración.* Hay que contar con vevs en los puntos, y entonces no queda relación: M es general.

El tres natural es además el del caso 1. Lo que se protege es **un** par de Higgs, y lo que vive en los puntos cuenta de tres en tres en cada clase. El par que sobra nace fuera de los puntos. Puede mezclarse después con otros que sí están.

## 6. Dos cuerdas guardadas

Elegida antes de mirar: 407·707, la que mejor equilibra F = 0. La segunda, 1471·1204, tiene las familias enteras en los puntos. Enciendo los estados neutros que D = 0 permite. Cuento cuántos vevs lleva cada término: ε es el tamaño común de los vevs.

| observable reservado | medido | 407·707 | 1471·1204 |
|---|---|---|---|
| masa del top | 171 GeV | ε² | **ε¹⁴** |
| m_c/m_t | 0,0036 | **1**, con corrección ε⁷ | no fijado |
| m_s/m_b | 0,019 | **1**, con corrección ε⁷ | no fijado |
| V_cb/V_us² | 0,83 | sin sentido con masas iguales | permitido, no predicho |
| V_ub/V_cb | 0,09 | ídem | ídem |
| QLd y QQQL en W | no vistos | prohibidos por clase | prohibidos por clase |

- **407·707 es el caso 1, exacto.** Los dos Higgs ligeros están fuera del plano de las familias, arriba y abajo. El término de masa lleva 2 vevs. El primero que distingue un punto de otro lleva 9. Para separar charm y top haría falta ε cerca de 1, y ahí la serie no vale.
- **1471·1204 rompe la igualdad y pierde el top.** Su Higgs ligero sí está en los puntos, pero la masa del top necesita 14 vevs.
- Las clases prometían mezcla permitida. Es cierto, pero solo a orden muy alto. **«Permitido» no basta.**

*Numérico para los grados, enteros exactos.* Con un solo tamaño para los vevs. No resolví F = 0 ni calculé coeficientes. No miré las otras cuerdas de la lista: no digo que todas fallen.

## 7. Veredicto

| camino | «por qué tres» | masas |
|---|---|---|
| tres planos, cuerda simétrica | sí, 3 = planos | cerrado con cargas enteras |
| tres planos, cuerda **asimétrica** | sí, 3 = planos | **abierto**: ejemplo parcial, sin masas |
| tres puntos de un plano | a medias: un plano da tres | copias demasiado iguales en 407·707 |
| 2 + 1 | **no** | es lo que encaja con los datos |

El origen y las masas tiran en sentidos opuestos, y ahora hay un número: la simetría entre copias tiene que estar rota en la mitad de la masa del top. Una permutación de tres copias, con el top en la suma, es la única vía exacta que se parece a los datos sin romperla tanto.

## 8. Límites

- Teoremas para simetrías exactas de W y de los términos cinéticos. Sin efectos de romper la supersimetría.
- La sección 3 pide cargas enteras. Con cargas fraccionarias queda el orden 9.
- La lista de órdenes de giro es una condición necesaria sobre la red, no una lista de cuerdas.
- El ejemplo asimétrico sale de un barrido corto y determinista, sin sorteos. Los 212 casos no son una lista completa.
- El ajuste de la sección 5 no incluye correcciones de los términos cinéticos.
- El ejemplo de Δ(54) publicado que sí da V_us ([1607.06812](https://arxiv.org/abs/1607.06812), leído solo el resumen) usa otra estructura. No lo he comparado.

## 9. Entradas propuestas para el registro

| ID | título | estado |
|---|---|---|
| R9400 | Exact family symmetry and one light Higgs pair: triplet copies give three equal masses, permutation copies m1, m2, m2, cyclic copies no mixing (after Koide) | symbolic |
| R9401 | Triplet copies must be broken by at least half of the top mass; permutation or doublet copies by 0.2 per cent of it and by 4 per cent for V_cb | symbolic |
| R9402 | One Higgs pair protected by the class of W and a full quark mixing fit with three copies when the protection commutes with the family group; with Majorana neutrinos the least solution has order 4, matter 1, Higgs 0, W 2 | symbolic |
| R9403 | Whole charges, three families in one class: no protecting symmetry of order 3 or 9 at k_Y = 5/3 and 17/3 | numerical |
| R9404 | A right turn equal in the three planes has order 1, 2, 3, 4, 6, 8, 9, 12, 18 or 24 on a lattice of rank 28 | symbolic |
| R9405 | Three plane Q, a Higgs pair protected through W, full mixing and whole charges make the right half turn of the three planes an exact symmetry; with R9301 this excludes the symmetric E8 x E8 orbifold and asks for a symmetry that acts differently on left and right | symbolic |
| R9406 | N(E6^4) with right side E6 has a symmetry with W -> -W that fixes one E6; the parity of R9301 is absent and a partial example has exactly three net Q, all from the planes, colour anomaly 0 | numerical |
| R9407 | n families: (1 + n(L - 2)) mu = (3L - 2) t and n([QQQL] - 2t + mu) = 2t - mu; at k_Y = 5/3 the number of families drops out of mu, so 2 + 1 copies do not force three | symbolic |
| R9408 | Copies at the three points of a plane with the light Higgs unturned there and masses from vevs outside the plane: the mass matrix is a multiple of the identity | symbolic |
| R9409 | With the light Higgs at the points the leading texture has no mixing at r = 0 and r = 1 and no fit found in between | numerical |
| R9410 | String 407.707: both light Higgs lie outside the family plane, mass terms at 2 vevs, first term that tells the copies apart at 9: m_c = m_t and m_s = m_b up to e^7 | numerical |
| R9411 | String 1471.1204: the light Higgs lies at the points and the top mass needs 14 vevs | numerical |

R9412 a R9419 quedan libres. R9402 y R9407 amplían R8284, R8722 y R9120; no son nuevos en su núcleo.

## 10. Siguiente paso

Una pregunta, sobre el ejemplo asimétrico: **¿por qué el color queda siempre dentro de un grupo mayor?** Los bosones extra (3, 1) aparecen en los 212 casos. Si la simetría los obliga, o ningún vev neutro los rompe, esa vía se cierra también y «tres = planos» queda descartado con Higgs protegido. Si no, buscar una hipercarga para ese único ejemplo. No abriría una lista.

## 11. Cómo repetirlo

```
export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
cd agents/opus-5.5-high/scripts
python -m pytest -q -o addopts= copies_masses_test.py          # 5 pruebas
python copies_masses_classes.py classes.json                   # secciones 2 a 4, 8 s
python copies_masses_asym.py asym.json                         # sección 3, 2 s
python copies_masses_fit.py fit.json 7                         # sección 5, unos minutos
python copies_masses_string.py s.json                          # 407.707, 45 s
python copies_masses_string.py 1471 1204 1 0 0 s2.json         # 12 s
```

`copies_masses_string.py` necesita `/tmp/order6/z3z3.pkl`, que rehace `order6_z3z3.py`. Datos: [copies_masses.json](../data/copies_masses.json) y [copies_masses_asym.json](../data/copies_masses_asym.json).

Ejecutado hoy: la prueba dirigida (5 de 5), la de planes-fraction (7 de 7), todos los programas de arriba y `ruff check` de la carpeta, en verde. No ejecuté la batería completa ni Lean.

**Para el mapa:** «Tres Q de los planos, cuerda asimétrica»: abierta; ejemplo solo de color. «Copias en los tres puntos, Z₃ × Z₃, k_Y = 17/3»: en reserva; 407·707, apartada, porque charm y top salen iguales; 1471·1204, apartada, porque el top sale demasiado ligero. «2 + 1 como origen del número tres»: descartada.

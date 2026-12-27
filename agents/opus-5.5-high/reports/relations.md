# ¿Hay una relación obligada entre las masas, el protón y la unificación?

> **Nota de la integración 27 (27 de diciembre de 2026).** Comprobado con otro código de la misma línea ([relations-2.md](relations-2.md)): E1, E2, R1 y R2 se mantienen. **Retirados: R8250 entero y la mitad de M3 de R8251**; con ellos, la frase sobre ln J1 de 52 a 181, los puntos «Neutralidad» (como dato de ese punto) y «Movimiento» de la sección 5 y la fila de B565D9970A05 de la tabla de fuerzas. R8245 repite R7420 y queda sustituido. 4t = 0 incluye t = 0, que no protege a μ. El fallo de fuerzas de 1,09 (sección 9) usa como unidad 1,36·10¹⁸ GeV: no es comparable con el 0,56 de R7889 ni con el 0,72 de R8190.
>
> **Corrección de Astra (27 de diciembre de 2026), aplicada en la integración 26.** El punto de B565D9970A05 (M3), clase 23, y su primera pareja de valores solo se reproducen con la regla vieja del espín oculto (`RULE_I=shortcut`). Hasta grado 8, a su W le faltan 74 monomios, 30 de ellos con un solo campo apagado, y dos términos nuevos de grado 7 tienen coeficientes opuestos en F66 y F67. Al añadirlos, V pasa de 2,3·10⁻³² a 1,05·10⁻¹⁰. **Así que los 298 pasos no son vacíos del modelo corregido, y no está establecido que J1 y J2 cambien a lo largo de vacíos suyos.** La proyección que respeta la raíz rota actúa en la prueba de neutralidad, no en el paseo. Donde este informe diga «no son constantes» o dé el fallo de −13,3, léase con ese límite (R8250, R8251). Visto al integrar: el punto de M1 es el de R7326, que tampoco es un cero con los coeficientes exactos (R7610). E1, E2 y todo lo que solo usa cargas no cambian. La cuestión de J1 y J2 la lleva Astra.
>
> **Antecedentes.** La regla módulo 3 con las parejas extra ya estaba en R7420, además de lo citado en la sección 7. No se afirma originalidad: falta la revisión independiente. Las 42 146 comprobaciones son elecciones del Higgs ligero en conjuntos de campos de tres contenidos, no universos independientes.

Tarea `relations` (y cierre de `m2-exact`), `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8240 a R8252 y R8210 a R8213; solo propuestas.

# Resultado

**Sí, hay dos relaciones exactas, pero no son una predicción numérica.** En los modelos con un axión universal las anomalías dejan dos identidades entre cargas. Cada una se convierte en una relación entre cantidades medibles, y en ellas no aparece ninguna masa de pareja extra por separado:

* **R1** une μ, det Y_e/det Y_d y la diferencia entre la fuerza eléctrica y la de color.
* **R2** une el término QQQL del protón, μ, det Y_u·det Y_d y la diferencia entre la fuerza débil y la de color.

Cada relación deja un solo número sin fijar, J1 y J2. **J1 y J2 no son constantes**: en B565 ln J1 va de 52 a 181 a lo largo de una familia de vacíos. Por eso no se predice ninguna fuerza ni ninguna masa. Lo que sí hay es una regla exacta sobre qué puede tener masa a la vez.

Lo que falla o limita, primero:

1. **El núcleo de la primera identidad no es nuevo.** R7110, R7111, R7360 y R7361 ya daban μ = 4t con las tres familias masivas, y Nir (1995) ya unía μ·det M_d/det M_e con las fuerzas para un solo U(1). Lo nuevo está en la sección 7.
2. **J1 y J2 dependen siempre de los vevs.** Ninguno de los 29 195 conjuntos de vevs de M1, M2 y M4 deja cero combinaciones neutras; el mínimo es 1 y lo normal, de 13 a 18.
3. **R1 y R2 solo se han probado con números en B565 (las dos) y en M1 (R1).** En los ceros guardados de M2, M4 y T3 algún determinante de masas es cero y las relaciones no se pueden cerrar.
4. **Esos dos vacíos no dan las fuerzas medidas** con m_S = 3 TeV: 1/α_em − 8/(3α_3) falla en +2,1 (M1) y −13,3 (B565).
5. Ningún operador del protón sale obligado ni prohibido del todo. Solo se prohíben grupos completos de operadores.

| pregunta | respuesta | tipo | estado |
|---|---|---|---|
| ¿Puede haber μ protegido por una simetría, tres familias masivas y nada más ligero? | solo si 4t = 0. En los A₂³ vistos t tiene orden 3: no | regla | *symbolic*, bajo hipótesis |
| ¿Hay contraejemplo? | sí en cargas: la Z₄ᴿ de M6 y del contenido 10. No es un vacío | regla | *numerical* |
| ¿Y con parejas extra ligeras? | sí, si su cuenta da 1 módulo 3; lo mínimo es una d, una Q o un octeto | regla | *symbolic* |
| ¿Pueden permitirse a la vez los tres QQQL que usan las tres familias por igual? | no, con las tres familias masivas y t de orden 3 | regla | *symbolic* |
| ¿Hay una combinación de fuerzas y masas sin parejas extra? | sí, dos: R1 y R2 | relación | *heuristic* en cuerdas; *numerical* en el rodamiento |
| ¿Es un número fijo? | no; se mueve con los vevs y con los coeficientes | – | *numerical*, B565 |

## 1. Las dos identidades

**Notación.** Cada campo f tiene una carga x_f que reúne todas sus cargas, sectores y momentos discretos. La de W se llama t. Un término puede estar en W si sus cargas suman t; una combinación es neutra si suma 0. Todo se lee después de sumar o restar las cargas de los vevs, porque eso es lo que queda sin romper.

* μ = H_u + H_d.
* δ_u = ΣQ + Σu + 3H_u − 3t, y lo mismo δ_d (Q, d, H_d) y δ_e (L, e, H_d). Si las tres masas de un tipo están permitidas, su δ es 0. Al revés no: δ = 0 no garantiza la masa.
* λ = ΣL − 3H_d.
* Para cada clase de pareja extra, ε = suma sobre sus parejas de (carga de la pareja − t). Vale 0 si su masa sale de W. Para el octeto y el triplete débil, ε = 2x − t.

**Hipótesis (H).**

1. Los tres grupos tienen niveles 2, 2 y 10/3, que es la unificación habitual, y un solo axión cancela todas las anomalías.
2. Las cargas son enteras en la red usada, y la parte discreta se cancela módulo esa red.
3. El espectro con carga del Modelo Estándar es tres familias, dos Higgs y parejas de los tipos Q, u, d, L, e, octeto y triplete débil. Las parejas que se comen los bosones pesados cuentan como parejas.
4. Los campos que no están en esa lista y tengan carga añaden su propio término.

**E1 (eléctrica menos 8/3 de color):**

    μ = 4t + δ_d − δ_e + ε_Q + ε_d + 4ε_8 − ε_L − ε_e − ε_W

**E2 (débil menos color),** con P = ε_Q − ε_u − ε_d + ε_L − 3ε_8 + 2ε_W:

    3ΣQ + ΣL = 8t − 4μ + δ_u + δ_d − P

La fórmula del encargo, μ = 4t + δ_d − δ_e + Σ c_p (t − s_p), es E1 con c = −1 para Q y d, 0 para u, +1 para L, e y el triplete débil, y −4 para el octeto.

**Demostración.** El fermión de un campo tiene carga x − t/2 y el gaugino t/2. Con los índices habituales:

    2A₃ = δ_u + δ_d + 3t − 3μ + 2ε_Q + ε_u + ε_d + 3ε_8
    2A₂ = 3ΣQ + ΣL + μ − 5t + 3ε_Q + ε_L + 2ε_W

* Un axión con niveles iguales exige A₂ = A₃. Restando sale E2.
* La hipercarga exige A₂ + A_Y = (8/3)A₃. Ahí los quarks up se cancelan entre sí: de cada u, el peso eléctrico 3·(2/3)² = 4/3 es justo 8/3 del de color, 1/2. Quedan solo los d y los leptones, y eso es E1.
* La parte de los vevs con número de flujo entero no cambia nada, porque entra igual en A₂ y A₃.

*Symbolic*, y comprobado con 200 sorteos de cargas racionales: la combinación de anomalías es exactamente la diferencia entre los dos lados, sin imponer nada.

**Por qué la masa del up no sale en E1.** Es la cancelación del punto anterior. Por eso un fallo en los quarks up no ayuda a proteger μ, y uno en los d o en los leptones sí.

**Cuántas hay.** E1 y E2 son todas las comunes entre campos con carga del Modelo Estándar: en 35 espectros la matriz de cargas tiene 12 tipos y rango 10. La gravedad da una tercera, que incluye los neutros: Σq = 24 S₃/k₃.
Con otros niveles, 8/3 pasa a ser (k₂ + k_Y)/k₃ y 1 pasa a ser k₂/k₃. En los modelos con T = 0 no hay U(1) anómalo y cada suma se anula por separado, lo que da una condición más.

## 2. Comprobación en los espectros guardados

| espectros | E1 y E2 | gravedad | resto |
|---|---|---|---|
| A₂³ (tipo Z₆-I), 35 de 37 | se cumplen, con la parte discreta | cumplida; la parte discreta, salvo un múltiplo de t | dos espectros fuera por tener otros tipos de campo |
| Z₃×Z₆, 4 | cumplidas, 1e-15; niveles 2, 2, 10/3 | cumplida | con 112 a 140 estados de carga fraccionaria, que no estropean nada |
| Z₂×Z₆-II, contenido 16 | cumplidas, 1e-15 | cumplida | sin estados de carga fraccionaria |
| T1, T2 y T3 (k_Y = 8/3, 11/3, 5/3) | cada suma es 0 (4e-14) | cero | sin U(1) anómalo |

Conjunto a conjunto de vevs, E1 y las tres igualdades de operadores (QQQL, uude, udd) se cumplen en todas las elecciones del Higgs ligero: **32 877 en M1, 6 846 en M2 y 2 423 en M4, sin ningún fallo.** *Numerical*, enteros exactos.
En Z₃×Z₆, Z₂×Z₆-II y los modelos T solo he comprobado la parte continua de las cargas. Tampoco hay un espectro Z₆-I distinto de A₂³ en esta comprobación; los 169 contenidos de R7111 cubren E1 con todas las parejas pesadas.

## 3. Qué se sigue para las masas

**Tres familias masivas y nada extra ligero.** Entonces δ = ε = 0 y queda μ = 4t.

* Si t tiene orden 3, como en todos los espectros A₂³ mirados, μ = t. El término μ está permitido en W: hay que ajustarlo o esperar que salga pequeño por un orden alto. Nunca es neutro, así que **no puede salir solo del potencial de Kähler**.
* En las listas: todas las elecciones con δ_u = δ_d = δ_e = 0 tienen μ = t (536 en M1, 595 en M2, 38 en M4). Eso explica por qué los ceros con rangos 3, 3, 3 piden siempre μ = 0 por ajuste.

**El contraejemplo.** μ es neutro con las tres familias masivas si y solo si 4t = 0, es decir, con t de orden 1, 2 o 4. La Z₄ᴿ del MSSM lo cumple (materia 1, Higgs 0, W 2). En la cuerda hay dos conjuntos de vevs así: M6 y el contenido 10 (R7384).
Son contraejemplos de la regla, no vacíos: en M6 sobra una ecuación con coeficientes genéricos, y el contenido 10 sigue indeciso (`local-z4r-e16b.md`).

**Con parejas ligeras.** Una pareja que toma masa del Kähler, igual que μ, tiene ε = −t. Con t de orden 3, μ es neutro si

    n_Q + n_d + n_8 − n_L − n_e − n_W ≡ 1 (módulo 3)

* Lo mínimo es una d, una Q o un octeto ligeros, o dos entre L, e y W.
* Una u ligera no sirve, y una sola L o e neutra tampoco.
* Una sola L sí sirve si su pareja no es neutra ni está en W: con clase 2t, ε_L = t y sale μ = 3t = 0.

| rangos (up, down, leptones) con μ neutro y down y leptones 3, 3 | pareja ligera | elecciones |
|---|---|---|
| M1 | – | ninguna |
| M2: (2,3,3), (1,3,3) | una d | 11 |
| M2: (2,3,3), (0,3,3) | una Q | 15 |
| M2: (2,3,3) | una L | 7 |
| M4: (2,3,3) | una d | 12 |
| M4: (1,3,3) | una L | 3 |

**Corrige una frase del encargo:** μ neutro con down y leptones completos sí aparece en M4, si hay una pareja ligera. Con los tres rangos 3, 3, 3 no aparece en ningún conjunto de los tres modelos. E1 no lo prohíbe con parejas ligeras: eso es un dato de estas listas, no un teorema.

**μ pequeño por orden alto.** Con una carga y que sea positiva o cero en todos los vevs, la misma cuenta da el orden:

    n(tres QQQL) = n_u + n_d − 4n_μ − n_Q' + n_u' + n_d' − n_L' + 3n_8 − 2n_W

(las tres primeras son las masas de up, down y μ; el resto, las parejas pesadas). **Si μ se hace pequeño gastando orden, el QQQL sale menos suprimido**, salvo que las parejas pesadas lo compensen. *Symbolic*; extiende la regla R7112 al protón.

## 4. Qué se sigue para el protón

Sumando operadores que usan las tres familias por igual:

| grupo de operadores | suma de cargas | para estar todos permitidos |
|---|---|---|
| tres QQQL | 8t − 4μ + δ_u + δ_d − P | 3t |
| tres uude | 4t − 2μ + δ_u + δ_e + P | 3t |
| tres udd | t + μ + δ_d + P + λ | 3t |
| tres QdL | 3t + δ_d + λ | 3t |
| tres LLe | 3t + δ_e + λ | 3t |
| tres LH_u | λ + 3μ | 3t |

Con las tres familias masivas, parejas pesadas y t de orden 3 (así que μ = t):

* **Los tres QQQL suman t y los tres uude suman 2t, no 0. No pueden estar permitidos los tres miembros del grupo.** Al menos un QQQL y un uude por grupo quedan prohibidos. No dice que falte el peligroso.
* Los tres udd suman 2t + λ y los tres QdL suman λ. **Los dos grupos no pueden estar completos a la vez.** Los tres LLe van con los QdL.
* Ningún operador resulta obligado.

En las 595 elecciones de M2 con δ = 0 casi siempre sigue permitido algún QQQL y algún uude: la regla se cumple, pero no protege al protón.

Si la simetría que queda es ordinaria (t = 0): los grupos udd, QdL, LLe y LH_u suman todos λ, y QQQL y uude suman 0. Es la versión con cargas distintas por familia de lo que Ibáñez y Ross vieron con cargas iguales. Con cargas iguales, 3·(carga) = λ, y prohibir udd sin prohibir QdL solo cabe con una parte de orden 3, la trialidad bariónica.

## 5. Las fuerzas

**Idea.** Cada pareja pesada cambia las fuerzas según el logaritmo de su masa. Las mismas combinaciones que cancelan las anomalías cancelan las funciones de onda desconocidas de todos los campos. Se eliminan a la vez las normalizaciones y las masas de las parejas. Queda, a la energía p ≤ μ y con L la escala de la cuerda:

    R1:  π(1/α_em − 8/(3α_3)) + ln g₂² − 4 ln g₃² = 9 ln(L/p) + ln(det Y_e/det Y_d) − ln J1
    R2:  2π(1/α_2 − 1/α_3) + 2 ln g₂² − 3 ln g₃² = 3 ln(μ/p) + ln K − ln(det Y_u det Y_d) − ln J2

K es la combinación del QQQL que cambia con las familias como tres operadores juntos, Tr k₁[k₂,k₃]. Los dos números que quedan son productos de coeficientes y vevs de W:

    J1 = μ det Y_e · M_L M_e M_W / (det Y_d · M_d M_Q M_8⁴ · |g₁g₂|)
    J2 = K μ⁴ · M_L M_Q M_W² / (det Y_u det Y_d · M_u M_d M_8³)

M_x es el determinante de masas de las parejas x, y |g₁g₂| la masa al cuadrado de un bosón pesado con carga eléctrica, si lo hay. Si μ sale del Kähler, J1 pasa a J1/μ con 10 ln(L/p), y J2 a J2/μ⁴ con 4 ln(L/p).

**Las dos condiciones de unificación son estas dos relaciones.** No hay una tercera: el valor común de las fuerzas queda libre.

**¿Dependen del punto?** Que E1 y E2 cierren significa que J1 y J2 son neutros bajo todas las cargas rotas. Solo pueden depender de combinaciones neutras de vevs, que son las coordenadas de las direcciones planas, y de los coeficientes de W. Serían números puros solo con tantos vevs independientes como cargas rotas (14). No pasa en ningún conjunto:

| modelo | conjuntos | combinaciones neutras: mínimo, mediana, máximo |
|---|---|---|
| M1 | 10 173 | 2, 13, 33 |
| M2 | 12 134 | 1, 18, 46 |
| M4 | 6 888 | 3, 16, 35 |

**Pruebas con números.**

* *Rodamiento.* En el MSSM con matrices 3×3 complejas al azar, los dos lados de R1 y R2 ruedan igual a 4e-15, sobre tamaños de 10 y 4. Con dos lazos también en los logaritmos la diferencia es 0,009 y 0,006, el orden que falta. *Numerical.*
* *Neutralidad.* En un vacío de B565 (V = 2e-32, rangos 3, 3, 3, todas las parejas con masa), cinco transformaciones de las cargas rotas mueven los factores hasta en 5 unidades de logaritmo. J1 cambia menos de 3e-9 y J2 menos de 1e-7. *Numerical.*
* *Movimiento.* Con 30 sorteos de coeficientes, ln J1 = 51 ± 4 y ln J2 = 17 ± 7. A lo largo de 298 pasos por vacíos, ln J1 va de 52 a 181 y ln J2 de 7 a 47. **No son constantes.**

**Qué pide el mundo real** (tan β = 10, L = 1,3e18 GeV, fuerzas y masas medidas):

| m_S | ln J1 si μ está en W | ln J1 si μ viene del Kähler |
|---|---|---|
| 3 TeV | 12,6 | 46,3 |
| 1e9 GeV | 41,2 | 62,1 |

Con las masas de cada modelo en vez de las medidas:

| vacío | ln J1, mediana (mínimo a máximo) | pedido a 3 TeV | fallo de 1/α_em − 8/(3α_3) a 3 TeV | a 1e9 GeV | a 1e12 GeV |
|---|---|---|---|---|---|
| M1 (R7326) | 2,8 (−2,3 a 10,5) | 9,4 | +2,1 | +10,8 | +15,5 |
| B565, clase 23 | 51,2 (43 a 58) | 9,4 | −13,3 | −4,6 | +0,1 |

* M1 queda cerca con supercompañeros ligeros: su mejor sorteo (10,5) llega al valor pedido a 3 TeV. B565 lo cumple solo con m_S cerca de 1e12 GeV.
* Son sorteos de coeficientes. No es una predicción ni un ajuste a los datos.

**Dos consecuencias útiles.** *Heuristic.*

* Si J1 fuese 1, la unificación estaría a 3e17 GeV (μ en W) o a 1,3e16 GeV (μ del Kähler), con m_S = 3 TeV. **Las parejas extra no pueden subirla sin cambiar J1.** El clásico 2e16 GeV sale aquí del caso Kähler sin ninguna pareja.
* Con μ del Kähler y J2 = 1, R2 fija el tamaño medio del QQQL: 2e-8/L con L = 1,3e18 GeV. El protón deja hasta 1,4e-7/L a 3 TeV, así que pasa. Con L = 2e16 GeV serían 5e-6/L y solo se permiten 2e-9/L: no pasa. Es una media sobre familias, no la entrada de la familia ligera.

**La pareja ligera que ayuda.** Con μ del Kähler a 3 TeV, las parejas tienen que aportar −47 en R1. Una d ligera pone −34 de esos 47. Es la única de las mínimas que reduce lo que falta: la suma de logaritmos de las demás baja de 19 a 15. Una Q la sube a 45 y un octeto a 87. Es la misma d que E1 permite.

## 6. Regla y predicción, separadas

| | qué dice | qué no dice |
|---|---|---|
| E1, E2 | qué combinaciones de masas, μ y operadores del protón caben juntas | ningún tamaño |
| fórmula de órdenes | cómo se reparte la supresión entre μ, QQQL y las masas | los coeficientes ni el tamaño de los vevs |
| R1, R2 | dos fuerzas, si se conocen las masas, J1 y J2 | el valor de J1 y J2 |

**Elegido contra reproducido.** Elegido: el modelo, los vevs, los coeficientes sorteados, m_S y tan β. Reproducido: ningún número medido. Explicado: por qué las listas de M1, M2 y M4 nunca dan μ neutro con tres familias masivas y sin parejas ligeras.

## 7. Qué había ya y qué es nuevo

* **Nir, hep-ph/9504312:** une μ·det M_d/det M_e con las fuerzas para un U(1) anómalo y un solo vev. Es E1 en ese caso. **Binétruy y Ramond, hep-ph/9412385:** relación entre masas y anomalías. **Ibáñez, hep-ph/9210211:** las fuerzas por anomalías mixtas.
* **Ibáñez y Ross, hep-ph/9403338; Dreiner y otros, hep-ph/0512163 y hep-ph/0312012:** simetrías discretas y protón, con cargas iguales o con un U(1). **Lee y otros, 1009.0905 y 1102.3595:** la Z₄ᴿ.
* **Demir, hep-ph/0408043:** una combinación con μ que no rueda a un lazo, para una familia.
* **En este repositorio:** R7110 a R7112 y R7360 a R7363.
* **Nuevo aquí, hasta donde he mirado:** los términos de las parejas extra y de los δ en el grupo completo; la segunda identidad con QQQL, uude y udd por grupos de familias; la eliminación simultánea de parejas y normalizaciones que da R1 y R2; y la medida de J1 y J2 en vacíos. He abierto los trabajos citados, pero no he hecho una búsqueda exhaustiva.

## 8. Límites

* R1 y R2 usan la fórmula exacta en supersimetría de Novikov, Shifman, Vainshtein y Zakharov y un solo valor de m_S. Faltan los umbrales propios de la cuerda, que entran como constantes en J1 y J2.
* En el caso Kähler he puesto a 1 la función de onda de los Higgs a la escala L.
* En B565, los acoplos con carga bajo la raíz rota se han proyectado para respetar esa simetría, y sus coeficientes son sorteos. En el QQQL, el reparto entre intercambio y término directo no está normalizado.
* t tiene orden 3 en los A₂³ mirados; no está probado para otras clases.
* Un solo autor y un solo código para R1, R2, J1 y J2. La prueba del rodamiento no usa ningún modelo.

## 9. Cierre de `m2-exact`

El encargo partía de que un conjunto de 42 vevs de M2 tiene W = 0 a todo orden. **Es falso:** tiene 34 ecuaciones F hasta grado 8; solo μ está protegido a todo orden.

* **No he encontrado un cero controlado de M2 con el protón a salvo.** De los 121 conjuntos con μ neutro y protón a salvo salen 578 partes con las clases correctas. Ninguna pasa el recuento de ecuaciones; a 563 les sobran.
* De los otros con μ neutro he mirado 175 de 1 065. Pasan tres partes, con rangos (3,3,1) dos veces y (3,2,0), y todas permiten los operadores del protón. Con una Q ligera pasa una, (2,3,3), con el mismo defecto. Con una d ligera, ninguna.
* La búsqueda se paró por orden nueva: no es una imposibilidad. El árbol del conjunto de 25 vevs no se ha corrido.
* **Fuerzas:** el fallo mínimo es 1,09 con todas las parejas entre 0,01 y 1 de la masa de la cuerda. Baja de 0,5 solo con masas hacia 0,003.
* **Recuento del protón corregido:** en M2 no cambia nada hasta 2 vevs. En C4FEBEC13A70 los LLe con 2 vevs pasan de 34 a 28; EE9FA312E5A0 y 36ABA3070535 cambian en una o dos unidades. Los primeros órdenes no cambian en ninguno.

## 10. Siguiente paso exacto

1. **Buscar un modelo donde J1 y J2 no puedan moverse:** un conjunto de vevs con 14 vevs independientes o con las direcciones planas fijadas por F. En M2 hay dos conjuntos con una sola combinación neutra; empezar por ellos y leer de qué potencia de ella dependen J1 y J2.
2. **Buscar clases con 4t = 0** (órdenes 2 y 4 de la simetría de W) en modelos hechos con 2 y 3, porque E1 dice que solo ahí caben μ protegido y tres familias sin nada más. Es una pregunta sobre cargas, sin coeficientes.
3. Comprobar la parte discreta en Z₃×Z₆ y Z₂×Z₆-II.

## Títulos propuestos para el registro

* **R8240** (*symbolic*): Two identities among charges, E1 and E2, tie mu, the three Yukawa determinants, the family sums of QQQL, uude and udd, and all extra pairs, for one universal axion at levels (2, 2, 10/3)
* **R8241** (*numerical*): E1 and E2 hold in the full label group in 35 A2^3 spectra and are the only two common relations among kinds with Standard Model charge
* **R8242** (*numerical*): E1 and the three operator identities hold in all 42146 choices of a light Higgs pair on the vev sets of M1, M2 and M4
* **R8243** (*numerical*): The gauge part of the same identities holds in four Z3xZ6 spectra and one Z2xZ6-II spectrum; T1, T2 and T3 have no anomalous U(1)
* **R8244** (*symbolic*): With three massive families and no light extra pair, a neutral mu requires 4t = 0; Z4^R is the controlled exception
* **R8245** (*symbolic*): With t of order 3 and extra pairs massive from K, a neutral mu requires n_Q + n_d + n_8 - n_L - n_e - n_W = 1 mod 3
* **R8246** (*symbolic*): With three massive families and t of order 3, no family-complete triple of QQQL or of uude is fully allowed, and udd and QdL triples are not both complete
* **R8247** (*symbolic*): Lowering mu by depth in the vevs lowers the depth of QQQL by four units each unless heavy pairs compensate
* **R8248** (*heuristic*): Two relations between gauge couplings, mu, Yukawa determinants and QQQL contain no extra-pair mass except through two holomorphic neutral numbers J1 and J2
* **R8249** (*numerical*): Both sides of these relations run alike in the MSSM with complex 3x3 Yukawas, to 4e-15 at the exact order
* **R8250** (*numerical*): At a vacuum of B565 J1 and J2 are invariant to 1e-7 under broken complexified gauge moves and vary along the vacua, ln J1 from 52 to 181
* **R8251** (*numerical*): Against measured couplings at m_S = 3 TeV, J1 misses 1/alpha_em - 8/(3 alpha_3) by +2.1 in M1 and -13.3 in B565 (medians of 30 draws)
* **R8252** (*numerical*): No vev set in the lists of M1, M2 and M4 has zero neutral combinations, so J1 and J2 are not fixed by charges there
* **R8210** (*numerical*): The 42-vev set of M2 with protected mu has 34 F equations through degree 8, so W does not vanish at all orders
* **R8211** (*numerical*): None of 578 class-viable parts of the 121 proton-safe sets of M2 with neutral mu passes the generic equation count
* **R8212** (*numerical*): The least miss of the forces in M2 is 1.09 with extra pairs between 0.01 and 1 of the string mass
* **R8213** (*numerical*): The corrected proton recount changes no first order in M2, C4FEBEC13A70, EE9FA312E5A0 and 36ABA3070535

## Archivos

* [relations_test.py](../scripts/relations_test.py): la prueba dirigida; corre en segundos solo con archivos del repositorio y pasa.
* [relations_rules.py](../scripts/relations_rules.py), [relations_structures.py](../scripts/relations_structures.py): identidades. [relations_rg.py](../scripts/relations_rg.py), [relations_point.py](../scripts/relations_point.py), [relations_vacua.py](../scripts/relations_vacua.py): fuerzas.
* Datos: [relations_tables.json](../data/relations_tables.json), [relations_rg.json](../data/relations_rg.json), [relations_vacua.json](../data/relations_vacua.json).
* `m2-exact`: `scripts/m2_exact_*.py`, `data/m2_exact_{forces,quartic,classes,proton}.json`.
* Pruebas corridas: `relations_test.py` y `ruff`. Ni pytest ni Lean.

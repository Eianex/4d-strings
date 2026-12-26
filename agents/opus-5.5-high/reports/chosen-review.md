# Revisión de los filtros: qué descarta de verdad y qué solo ordena

Tarea `chosen-review`, opus-5.5-high (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7600–R7609 (solo propuestas). Los criterios se escribieron y subieron antes de leer veredictos y de calcular (commit ece0a4ff); están al final, sin cambios.

Palabras: «vev» es el valor de un campo en el vacío. «Par extra» es una partícula de más con su compañera de carga opuesta. «m_S» es la masa de las supercompañeras. «1/α» es el inverso de la intensidad de una fuerza; las tres medidas tienen que juntarse a alta energía con un error de 0,5 como mucho.

## Resultado

**De 41 filtros y notas usados desde el 21 de diciembre, 12 son hechos experimentales, 10 son matemática y 19 son supuestos nuestros o tienen una parte supuesta. Varios supuestos se usaron para apartar. Propongo que 11 nodos del mapa vuelvan a «abierto» (unos 18 contenidos), que una veintena más pase de «apartado» o «descartado» a «en reserva» o «apartado», y dejar como están los que tienen un fallo experimental o matemático calculado.**

1. **El supuesto que más ha apartado es el límite de masas elegidas** (una, dos o tres «copias elegidas») en A₂³. En Z3 × Z6 creí lo mismo y el cálculo lo desmiente: con todas las masas libres solo 1 de 32 filas pasa; lo que decide allí son los suelos de masa (sección 2.2). Detrás van: exigir una simetría exacta para el protón en vez de medir si el protón dura bastante, exigir un acoplo directo para el top, exigir que el Higgs esté protegido por una simetría, y pedir que una fuerza oculta explique sola la rotura de la supersimetría.
2. **Se reabren** (ningún fallo experimental ni matemático calculado los sostiene): 551D40AD725A, 51, 26, 30, DEE022226ED3, los nueve de wide-2 «con seis masas», 0D0A9B9832EE, 1DA63C5D8ADB, y en Z3 × Z6 la fila A0 (pasa las fuerzas con todas las masas libres). A6 (0, 0) y las ocho filas «grandes» que pasaban las pruebas baratas pasan a «en reserva». Detalle y matices en la sección 2 (el 31 queda en reserva, no abierto).
3. **Siguen apartados, con razón que no es de gusto:** 28 (el sextete de color queda sin masa en los 67 equilibrios verdaderos con los coeficientes reales), B8CDD4279DA2 (siempre un par sin masa), S5c (top de 0,17 como mucho), los «gemelos» (charm igual al top), los que fallan las fuerzas con todas las masas libres por 2,7 (regla 2, 3, −3), y los modelos sin supersimetría que no tienen punto quieto.
4. **Cálculo nuevo, B565D9970A05 clase 18** (los dos puntos certificados, V = 10⁻⁶⁰): con masas elegidas, las tres fuerzas **sí se juntan**. Sin límite a la masa elegida basta **una** (el octete en unos 3·10¹⁵ GeV) en 9 de 12 sorteos y dos en 12 de 12. Con la m_S que pide el protón (4·10¹⁰ GeV o más) hacen falta **dos** (Q y octete) en el primer punto, 12 de 12. Si la masa elegida no puede pasar de diez veces la calculada en ese punto, hacen falta **cuatro o cinco** en el primero y no se consigue con cinco en el segundo. **El protón también se arregla eligiendo masas:** subir a 2·10¹⁶ GeV los tres tripletes de color ligeros del primer punto (dos en el segundo) deja la desintegración por dimensión 5 y 6 bajo el límite en 12 de 12 sorteos, y las fuerzas piden entonces dos masas más. *Numerical, un lazo, un código.*
5. **Cuenta «elegidos contra reproducidos»** (13 cosas medidas, lista fijada antes): el primer punto de la clase 18 reproduce **11 de 13 con 8 números elegidos** en la lectura libre (10 de 13 con 5 si no se arregla el protón), y 10 de 13 con 7 u 8 en la lectura estricta. Le fallan siempre la masa del quark up y un neutrino 60 veces demasiado ligero. La lectura libre pide en realidad otro punto de la misma rama de vacíos, que nadie ha buscado. 551D40AD725A reproduce 10 de 13 con 5 elegidos en el 17 % de los sorteos; su protón por dimensión 5 queda al borde y le faltan la dimensión 6 y los neutrinos. Ningún punto certificado reproduce las 13.
6. **Supersimetría:** todas las búsquedas de vacíos desde el 23 de diciembre resolvieron F = D = 0 como método. Solo una (`a2cubed-28-susybreak`) miró un punto con F distinta de cero. La sección 4 dice qué habría que pedir en su lugar.

Nada de esto sube ningún modelo a «vivo». Cambia qué puertas se dan por cerradas.

**Un error mío corregido por el cálculo:** en la primera versión de este informe proponía reabrir 22 filas de Z3 × Z6 porque su prueba de fuerzas tenía un tope de tres masas. Repetida con todas las masas libres, 31 de 32 siguen fallando. El tope no era el motivo.

## 1. Paso 0: todos los filtros, clasificados

E = hecho experimental. M = consistencia matemática o validez de la aproximación. A = supuesto o gusto. Un filtro mixto se parte: la parte E o M puede apartar, la parte A solo ordena.

| n.º | filtro o nota | clase | parte que sí puede apartar | parte que solo ordena | dónde apartó usando la parte A |
|---|---|---|---|---|---|
| 1 | tres familias netas | E | toda | – | – |
| 2 | grupo SU(3) × SU(2) × U(1) y cargas del Modelo Estándar | E | toda | – | – |
| 3 | ninguna partícula sin masa con carga fraccionaria | E | las que quedan sin masa | que existan pares pesados con carga fraccionaria | Z3 × Z6 entera («se dejó al aparecer los modelos de carga entera») |
| 4 | proporción k_Y/k₂ = 5/3 de la hipercarga | A | que las tres intensidades medidas salgan (filtro 17) | el valor 5/3 en sí | hermanos de Z3 × Z6 con 16/3, 19/3 y 22/3 se anotan «lejos del 10/3» |
| 5 | anomalías, invariancia modular, emparejamiento de niveles | M | toda | – | – |
| 6 | sin taquiones en el punto | M | toda | – | – |
| 7 | el punto es quieto (sin empuje a un lazo, sin caída cúbica) | M | toda | – | – |
| 8 | vacío con supersimetría, F = D = 0 | A como requisito, M como método | – | toda | ver sección 4 |
| 9 | cero verdadero: V < 10⁻⁵⁰ y cada ecuación frente a sus términos | M | toda | – | – |
| 10 | D = 0 con todos los generadores ocultos | M | toda | – | – |
| 11 | vevs por debajo de 0,3 | A | vevs por debajo de 1 (serie bajo control) | el margen de 0,3 | `a2cubed-28-joint` no contó un vacío con un vev de 0,40 |
| 12 | el vacío aguanta al añadir el grado siguiente de W | M | toda | – | – |
| 13 | coeficientes sorteados entre 0,5 y 1,5 | ni E ni M: número sin calcular | lo que vale para cualquier coeficiente | tamaños concretos de masas | bottom, tau, neutrinos «demasiado» en conjuntos sin resolver |
| 14 | acoplo directo (cúbico) del top a una sola familia | mixto | top con acoplo de 0,5 o más a alta energía | que sea directo | grupo «sin un top único», los wide «sin acoplo directo», 26:1055, 26:1059, 25:203, contenido 18, Golay 13/3 |
| 15 | el Higgs ligero es el del top (peso ≥ 0,9) | E | toda (es la masa del top) | – | – |
| 16 | Higgs protegido por una simetría, o μ ≤ 10¹⁰ GeV | A | que haya un par de Higgs y que su masa pueda ajustarse | protección y umbral de 10¹⁰ | 0D0A9B9832EE, CAE4CEBD2AE1, 28:684, contenido 16 de Z2 × Z6-II, 2790 (2, 0) |
| 17 | las tres fuerzas dentro de 0,5 | mixto | que haya **algún** reparto de masas permitido que las junte | sin elegir masas; con una, dos o tres como mucho; m_S fija a 1–10 TeV | 51, DEE022226ED3, nueve de wide-2, A6 (0, 0), fila A0, estudio del Higgs afinado, pares ligeros |
| 18 | margen de 0,5 a un lazo | M | fallos mayores que el error del método (0,4 frente a dos lazos, más umbrales) | fallos entre 0,5 y 0,9 | contenido 30, descartado por 0,66 |
| 19 | «el encaje no distingue» (contenidos inventados) | A | – | toda | no apartó a nadie; bien usado |
| 20 | simetría exacta que prohíbe la desintegración del protón | A | vida del protón por encima del límite (filtro 21) | que sea exacta | listas (a) y (b), marcador estricto, 26, 31, ADE85C047396, 68A6F7787814, 4EB7EC91AF36, F7127FEAD9A5 |
| 21 | protón por dimensión 4, 5 y 6 frente al límite medido | E | toda | – | – |
| 22 | m_S que pide el protón, 10¹⁰ a 2·10¹¹ GeV como mucho | E con un supuesto | que exista una m_S que valga para protón y fuerzas a la vez | que m_S sea baja | – |
| 23 | todos los pares extra con masa (hasta n vevs) | E con límite M | par sin masa en un cero verdadero | «sin masa hasta n vevs» en un conjunto sin resolver | varios «apartados» por el techo; se quedan, con el aviso del orden |
| 24 | la prueba del techo (todos los campos encendidos) | E con límite M | igual que 23 | – | – |
| 25 | tres quarks up, down y leptones con masa; jerarquías | E | rango y cotas | tamaños con coeficientes sorteados | – |
| 26 | charm distinto del top (gemelos) | E | toda (regla de selección exacta) | – | – |
| 27 | neutrinos: ni sin masa para siempre ni por encima de 0,8 eV | E | toda | «N neto = +3» cuando otra cuenta da neutrinos correctos | 37 y 51 se apartaron en parte por esto: se quedan con el aviso de la sección 2 |
| 28 | número de pares extra (P ≤ 18, «ninguno compite con el 28») | A | – | toda | Z2 × Z6-II, 66, las filas «grandes» |
| 29 | estados extra ligeros permitidos por los experimentos (triplete débil, sextete por encima de 2,5 TeV) | A | por debajo de los límites directos | por encima | A6 (0, 0), A1 |
| 30 | fuerza de más sin romper | mixto | si nuestras partículas la sienten y no tiene masa | fuerza oculta que no nos toca | contenido 3 de Z2 × Z6-II (SU(2) oculta), C14C91A0588D se anota |
| 31 | que una fuerza oculta fije el dilatón | A | – | toda (ningún modelo lo hace) | 551D40AD725A |
| 32 | que una fuerza oculta explique la rotura de la supersimetría; W₀ no puesto a mano | A | – | toda | 551D40AD725A, 28, S5c (en parte) |
| 33 | «F fuerte»: ninguna ecuación F de un solo término, o todos los términos de W apagados | método | – | toda: la clase 18 de B565D9970A05 tiene 1524 términos encendidos que se cancelan por grupos | E62FC0CF2572 (R7466), 27, 37 |
| 34 | programa entero con topes de órdenes (masas con 5 vevs o menos, etc.) | método con topes A | «imposible con esos topes» | «imposible» a secas | 28 (`joint`), 47, 28:684 |
| 35 | regla 2, 3, −3 de las fuerzas | M | toda (identidad a un lazo) | – | – |
| 36 | predicción a ciegas fallida (vacío V de S5c) | E | toda | – | – |
| 37 | duplicado de otro modelo | M | toda | – | – |
| 38 | segundo programa que lo confirme | M (verificación) | – | ordena la confianza | – |
| 39 | «quedó atrás», «no se estudió» | A (prioridad) | – | toda | filas «grandes», 2790 (1, 0), órbita 0 |
| 40 | cocientes de \|v\|² por debajo de 50 al buscar D = 0 | A | – | toda | 26 |
| 41 | suelos de masa: color de más por encima de 10¹⁶ GeV, carga fraccionaria por encima de 10¹² GeV | mixto | el suelo del color, si ese par acopla a quarks y leptones a la vez (protón); los límites directos, 1 a 2,5 TeV | el suelo puesto sin mirar los acoplos; el de 10¹² para cargas fraccionarias (supone una historia del universo) | A22, B12, B16, A3, A6 (1, 1) con 19/3, B41; contenido 31; «parity» y «strict» en los 78 |

Cuenta: E los filtros 1, 2, 3, 15, 21, 22, 23, 24, 25, 26, 27 y 36 (12); M los 5, 6, 7, 9, 10, 12, 18, 35, 37 y 38 (10); supuestos, métodos o mixtos con parte supuesta los otros 19 (4, 8, 11, 13, 14, 16, 17, 19, 20, 28, 29, 30, 31, 32, 33, 34, 39, 40 y 41).

**Los doce puntos, uno a uno.** 1 (F = 0) es M. 2 (μ) es A en su umbral y E en que haya un Higgs ligero. 3 (H_u del top) es E. 4 a 6 (pares) son E con el aviso del orden. 7 (fuerzas) es mixto: filtro 17. 8 y 9 (protón) son E. 10 a 12 (masas) son E. La regla «al menos nueve sin ningún fallo para estar vivo» es A: cuenta igual un fallo de gusto que uno medido.

## 2. Paso 1: contenidos y vacíos cuyo veredicto usó un supuesto

Regla aplicada (criterios): **sigue apartado** si hay un fallo E o M calculado en **todos** los puntos examinados y elegir números que el modelo deja libres no lo quita. **Se reabre** si lo único que falla es A, o si los fallos E vienen solo de conjuntos sin resolver o de un tope de orden.
«Fuente» dice si he leído el informe (I) o solo el texto del mapa (T).

### 2.1 Familia A₂³

| contenido o vacío | estado hoy | razón escrita | clase | ¿falla algo que no sea elegir? | veredicto |
|---|---|---|---|---|---|
| **551D40AD725A** | apartado | ninguna fuerza oculta fija el dilatón sin poner W₀ a mano; pide dos copias elegidas | A (31, 32, 17) | uno a medias: el protón por dimensión 5 (intercambio de tripletes, coeficiente 14 de mediana) pide m_S de 10¹¹ a 10¹² GeV, por encima de los 3·10¹⁰ que admite la masa del Higgs, salvo que el coeficiente con u, d, s sea menor (no separado por sabores). Sin calcular: QQQL directo, dimensión 6, neutrinos, grado 7. Tiene vacío certificado (V = 10⁻⁶⁸, grado 6) con μ = 10¹¹ GeV sin ajustar | **se reabre** → abierto (I) |
| vacío de 551D40 hasta grado 6 (nodo `x551v`) | apartado | el primer punto: V = 3·10⁻²², top perdido a grado 7 | M para el primer punto | el segundo punto aguanta | **se reabre** el segundo punto → abierto (I) |
| «el mejor caso, probado» (`cond551`) | apartado | W₀ = 0 exacto con vevs pequeños | resultado M sobre un mecanismo | – | pasa a «resultado»: dice algo del mecanismo, no del contenido |
| **51** | apartado | cinco masas elegidas o más; neutrinos demasiado pesados | A (17) + E con coeficientes sorteados (27) | en siete vacíos exactos a todo orden el neutrino más pesado sale de un término de 3 a 6 vevs y harían falta 13 a 24 (E, con coeficientes de tamaño 1). `a2cubed-51-neutrinos` da una salida sin probar: masa por el potencial de Kähler si el gravitino pesa unos 10⁵ GeV | **se reabre** → abierto; primero el neutrino (I) |
| **26** | apartado | con su simetría exacta no se halló equilibrio (con cocientes de \|v\|² por debajo de 50) | A (20, 40) | nada: con solo paridad las fuerzas encajan con seis copias elegidas y tiene dos acoplos directos del top | **se reabre** → abierto, como el grupo «fuerzas y top, sin protector» (dato de `a2cubed_contents.json`) |
| **31** | apartado | el top directo y su simetría exacta no caben juntos | A (14) + E | sí a medias: sin la simetría sus fuerzas fallan por 2,99 con masas libres, porque el color de más tiene que pesar 10¹⁶ GeV; con ella no hay top directo | pasa a **en reserva**: falta su top con un vev (dato de `a2cubed_contents.json`) |
| **30** | descartado | fuerzas fuera por 0,66 con masas libres, a un lazo | M insuficiente (18) | no: el código de fuerzas de `a2cubed-28-joint` difiere hasta 0,4 del de dos lazos, y los umbrales de la cuerda mueven la ventana del 28 en 0,5 (R6670) | **se reabre** → abierto; repetir a dos lazos con umbrales (dato de `a2cubed_contents.json`) |
| **DEE022226ED3** | apartado | cinco masas elegidas con masas de hasta 4 vevs | A (17) | no; con 8 vevs la cota baja a una | **se reabre** → abierto (I) |
| nueve de wide-2 «con seis masas» (`w2seis`) | en reserva | seis masas elegidas, solo paridad | A (17, 20) | nada calculado | **se reabren** → abiertos (I) |
| **0D0A9B9832EE** | en reserva | proteger su Higgs deja sin masa el octete | A (16) | con un Higgs ajustado, no | **se reabre** → abierto (T) |
| **1DA63C5D8ADB** | en reserva | D = 0 pide varias componentes del mismo campo oculto | límite del método | no | **se reabre** → abierto (T) |
| ADE85C047396, 68A6F7787814, 4EB7EC91AF36, F7127FEAD9A5 | apartados | con la simetría exacta del protón quedan pares sin masa hasta 6 vevs | A (20) condicionando un E | sin esa simetría, no mirado | pasan a **en reserva**: probar solo con paridad (T) |
| grupo «sin un top único» y wide «sin acoplo directo» | apartados | ningún acoplo cúbico de una sola familia | A (14) | un acoplo de cuatro campos con vev 0,3 a 0,6 y coeficiente hasta 2,5 llega a 0,75–1,5 | pasan a **en reserva**: nadie ha calculado su top con un vev (T) |
| **18** | descartado | top a dos vevs mientras el bottom es directo | E con estimación | con vev 0,6 y coeficiente 1,5 el top llega a 0,54; «descartado» es demasiado | pasa a **apartado** (T) |
| 0:2:1 (contenido 0, R6858) | abierto, «más débil» | dos cantidades elegidas (v_R y tamaño de los vevs) | A (17) | sí: en el conjunto con rango 3 el protón se desintegra por dimensión 4 (E); F = 0 sin cumplir (M) | sin cambio de estado; quitar «más débil por elegir dos» (I) |
| **847A0ABC2637** | en reserva | «una sola masa» cayó; a 2·10⁶ GeV su fuerza derecha se dispara | A (17) + M | sí: en los conjuntos publicados ningún leptón cargado gana masa y udd, QLd son casi directos (E) | sigue en reserva; con v_R = 2·10¹⁰ GeV el fallo es 0,5 a un lazo y 0,9 a dos (I) |
| **28** | apartado | con los coeficientes reales el sextete queda sin masa en 67 de 67 equilibrios; antes, fuerzas | E (23) + M | sí. Los vacíos viejos son ceros de una energía sorteada: con la real V = 0,01 | **sigue apartado**; quitar de su texto «no tiene fuerza oculta» como motivo (I) |
| vacíos del 28 con un número elegido (`c28t`) | apartado | fuerzas fuera por 13 a 17; con cuatro masas, 2,6 | E + M | sí, y usan coeficientes sorteados | sigue |
| **B8CDD4279DA2** | apartado | siempre un par Q y d, o un par L, sin masa; «una copia de más» | E (23) + A (17) | sí: par sin masa en los 12 vacíos que aguantan | **sigue apartado**; borrar «una de más» como motivo (I) |
| B565D9970A05, vacíos viejos (clases 23 y 24) | superados | top de 0,002 | E (15) | sí. Sus fuerzas sí pasan con dos masas elegidas (0,09–0,15) | siguen; la clase 18 es la que cuenta |
| 37 | apartado | neutrinos sin masa para siempre con la simetría; sin equilibrio | E condicionado a A (20) + M | sí mientras la simetría sea exacta | sigue; salida anotada: romperla un poco da neutrinos pequeños |
| 40, 9096D4D703C8, C4FEBEC13A70, 36ABA3070535, EE9FA312E5A0, 1D979620E344, BA989B046878, cuatro de wide-2 que «caen» | apartados | pares o familias sin masa hasta 6–8 vevs en todo lo mirado | E con tope de orden | sí, hasta ese orden | siguen |
| 16 y el grupo de 2,73 | descartados | regla 2, 3, −3 | M | sí | siguen |
| estudio «un doblete afinado» (R7320–R7328) | «ningún contenido pasa» | fuerzas con una sola copia elegida como límite | A (17) | B8CD: par sin masa; 51, 37, 7F5B, EE9F: conjuntos sin resolver | el veredicto cambia para **551D40AD725A**: pasa con dos copias |
| pares ligeros (R7420–R7427) | «pasan tres con una masa» | tres cantidades elegidas como máximo | A (17) | – | con el límite quitado: **41 parejas más** (modelo, conjunto ligero) con los seis operadores prohibidos pasan con dos masas elegidas, además de las 3 con una; otras 79 no encajan con dos y no se probaron con tres o más (`light_pairs_forces.py` para en dos) |

### 2.2 Otras familias (texto del mapa, salvo donde se dice)

| contenido | estado hoy | razón escrita | clase | veredicto |
|---|---|---|---|---|
| A6 (0, 0) de Z3 × Z6 | apartado | dos masas elegidas, triplete débil ligero, «se apartó al aparecer los de carga entera» | A (17, 29, 3, 39) | **se reabre** → en reserva: top exacto igual a la intensidad de las fuerzas, sin fallo E |
| filas «grandes»: B31 (0, 0), A24 (2, 0), A20 (1, 0), A20 (2, 0), A10 (0, 0), B31 (1, 0), A20 (1, 0) bis, A1 | apartados | «quedó sin estudiar su vacío» | A (39) | **en reserva**: pasaron las cinco pruebas baratas |
| **A0** (fila de «grandes») | apartado | fuerzas fuera por 1,6 con tres masas | A (17) | **se reabre** → abierto: con todas las masas libres y los mismos suelos el fallo es 0,24 (calculado aquí) |
| A22, B12, B16, A3; A6 (1, 1) con 19/3; B41 (1, 0) y (2, 0) | apartados | fuerzas fuera por 1,7 a 7,2 con tres masas | E si los suelos valen, A si no (41) | con todas las masas libres siguen fallando (0,7 a 7,2). Pasan solo si pares con color o con carga fraccionaria pesan entre 10³ y 10¹¹ GeV. Pasan a **en reserva**: falta mirar si ese color ligero rompe el protón (calculado aquí) |
| las otras 24 filas de Z3 × Z6 que fallaban las fuerzas (A6 con 22/3, A7, A20, A23, A25, A31, A32, A35, A37, A40, A43, B26) | apartados | fuerzas fuera por 7 a 53 con tres masas | E | **siguen apartados**: con todas las masas y m_S libres, suelos experimentales y vevs hasta 0,6 siguen fallando por 1,2 a 14,4 (calculado aquí, un lazo) |
| A10, A26, A28 (tres), A34, B4, B26 y B50 (dos) de «grandes» | apartados | fuerzas fuera por 8,4 a 11,0 con tres masas | sin decidir | no se pudo repetir: sus pares no están guardados en `larger_groups.json` |
| 2790 (1, 0) y clase 2769 | apartados | «por detrás en la clasificación» | A (39) | en reserva |
| 2790 (2, 0) | apartado | el protón pide m_S de 5·10¹¹ a 2·10¹² GeV (estimación); el Higgs del top no se puede proteger | E estimado que una m_S elegida cumple + A (16) | **en reserva**: con m_S elegida y un Higgs ajustado no queda fallo calculado |
| familia Z3 × Z6 (nodo) | apartada | cargas fraccionarias en pares que deben pesar | A (3) | en reserva |
| órbita 0 (y modelo S) | apartado | sobra un U(1)′ «mientras haya supersimetría»; fuerzas | A (8) + E dentro de lo mirado | en reserva: sin exigir supersimetría el U(1)′ puede romperse |
| Z2 × Z6-II (nodo y contenido 3) | apartados | un par raro de hipercarga −5/6, «ninguno compite con el 28», SU(2) oculta | A (28, 30, 16) | en reserva: en 15 de 18 las fuerzas encajan con masas libres |
| 26:1055, 26:1059, 25:203 | descartados | sin acoplo directo del top | A (14) | pasan a en reserva |
| 36:1527 | descartado | primer top con cinco vevs | E con M (0,6⁵ · 1,5 = 0,12) | pasa a apartado: no es una prueba |
| S5c | apartado | top de 0,17 como mucho; «sus fuerzas ocultas no explican m_S» | E + A (32) | sigue por el top; quitar la segunda frase como motivo |
| gemelos (59 contenidos), hermano (3, 0), 31:773 y 25:242, Golay 0110 | apartados o descartados | charm = top; bottom y tau ×6; fuerzas con todas las masas libres | E | siguen |
| A8 (2, 1), A6 (1, 2), B10 y los sin punto de equilibrio | apartados o descartados | charm ≥ top/2; top a tres vevs; certificado exacto de que D = 0 no tiene solución | E, E con M, M | siguen |
| 610, 629, 607, 2532, 945, A, E, P, P2, P3, Z6-I sin supersimetría, Golay sin supersimetría | apartados | sin punto quieto: taquión al deformar, caída cúbica, campo con color o carga que se enciende, empuje del dilatón | M (6, 7) y E | siguen. Ninguno se apartó por no tener supersimetría |
| Golay 1010 | apartado | las fuerzas piden tres tripletes de color ligeros, «peligro» para el protón | E sin calcular | abierto hasta mirar si esos tripletes acoplan a QQ y a QL |

## 3. Paso 2: los doce puntos con cantidades elegidas

### 3.1 Lo calculado: fuerzas en la clase 18 de B565D9970A05

Programa `chosen_review_forces.py`. Toma los dos puntos certificados de `b565-top-rule` (V = 1,1·10⁻⁶⁰ y 3,8·10⁻⁶⁰, residuo relativo 10⁻⁹) sin tocar los vevs. Para doce sorteos de los coeficientes desconocidos (los mismos que la tabla original) calcula las masas de los pares y busca el menor número K de masas que hay que sustituir por una elegida para que el fallo baje de 0,5. El acoplo de la cuerda y m_S son dos números elegidos más, como en la tabla original.

| caso | primer punto (semilla 1) | segundo punto (semilla 2) |
|---|---|---|
| masas calculadas, K = 0 | fallo 3,2 (mediana) | 3,5 |
| octete y triplete elegidos entre 10³ y 10¹¹ GeV (tabla original) | 0,9 | 1,0 |
| **cualquier masa**, m_S libre | **K = 1 en 9 de 12** (octete de 10¹⁰ a unos 3·10¹⁵ GeV), K = 2 en 12 de 12 | K = 1 en 10 de 12 (octete de 10⁸ a 10¹⁵), K = 2 en 12 de 12 |
| cualquier masa, **m_S ≥ 4·10¹⁰ GeV** (lo que pide el protón) | **K = 2 en 12 de 12**: Q de 2·10¹⁷ a 10¹³ y octete a 10¹⁴ | K = 2 en 8 de 12, K = 3 en 12 de 12 |
| masa elegida ≤ 10 × la calculada, m_S libre | K = 3 en 12 de 12 | K = 6 en 1 de 12; en 11 no se consigue |
| masa elegida ≤ 10 × la calculada, m_S ≥ 4·10¹⁰ | K = 4 en 5 de 12, K = 5 en 12 de 12 | no se consigue con 5 (fallo 1,9) |
| **protón**: tripletes de color (pares d pares bajo la paridad) que hay que subir a 2·10¹⁶ GeV para pasar dimensión 5 y 6 con m_S = 4·10¹⁰ | **3 en 12 de 12** (están entre 10⁷ y 3·10⁸ GeV) | **2 en 12 de 12** (10⁹ y 10¹¹ GeV) |
| fuerzas con esos tripletes ya subidos, cualquier masa, m_S ≥ 4·10¹⁰ | **K = 2 más en 12 de 12** (Q a 10¹⁵ y otro d o L) | K = 1 más en 5 de 12, K = 2 en 12 de 12 |

Lectura:
- La diferencia con el 0,9 de la tabla original es el tope de 10¹¹ GeV que aquella ponía al octete. Sin ese tope el octete solo basta.
- Las dos lecturas no son equivalentes. En un punto resuelto las masas ya están calculadas; «elegir» el octete 10⁵ veces más pesado no es mover un número libre de ese punto, es pedir **otro punto** de la misma rama donde su término de masa sea mayor. Bajar una masa (Q de 10¹⁷ a 10¹³) es una cancelación entre términos: un ajuste de una parte en 10⁴.
- La lectura estricta (hasta 10 veces arriba, lo que pueden dar coeficientes desconocidos de 0,5 a 1,5) es la honrada para **ese** punto: cuatro o cinco masas en el primero, y el segundo no llega.
- Este rango no estaba en los criterios. Doy las dos lecturas y no elijo.
- Con m_S baja la solución cae en el borde de la rejilla (1/α de la cuerda = 5,6). Con m_S ≥ 4·10¹⁰ cae dentro (8,8 a 9,6).
- El protón (`chosen_review_proton.py`): con las masas calculadas la tasa de dimensión 6 es 10¹⁵ veces el límite en el primer punto. La causan los tres pares d ligeros. Subidos los tres, queda en 10⁻⁸ del límite y la de dimensión 5 en 10⁻² a 10⁻⁴. Subir solo uno o dos empeora la dimensión 5: hoy se compensan entre sí. Es un factor 10⁸ sobre lo calculado, así que solo cabe en la lectura libre.

### 3.2 La cuenta «N elegidos contra M reproducidos»

Las 13 cosas medidas son las de los criterios. N cuenta siempre tres números comunes a todos (el acoplo de la cuerda, m_S y el ajuste de la escala electrodébil, que hace falta en cuanto m_S pasa de unos TeV) más las masas elegidas. Solo el primer bloque de B565D9970A05 se ha recalculado; lo demás sale de las tablas publicadas.

| punto | certificado | N | M de 13 | lo que reproduce | lo que falla y no se elige | sin calcular |
|---|---|---|---|---|---|---|
| **B565D9970A05, clase 18, punto 1**, lectura libre con el protón arreglado | sí, V = 10⁻⁶⁰ (y 7·10⁻⁷⁰ en `b565-degree9`), grado 8 | **8** (3 comunes, 3 tripletes, 2 más) | **11** | grupo y familias, cargas enteras, Higgs ligero (μ = 4·10³ GeV sin elegir), las dos relaciones de fuerzas, protón dim 5 y dim 6, pares pesados, top 0,79, bottom/top 0,021, tau/bottom 0,52 | up/top 5·10⁻¹⁴, neutrino más pesado 8·10⁻⁴ eV (hace falta 0,05) | las masas y mezclas con los tripletes subidos |
| el mismo punto, lectura libre sin tocar el protón | – | 5 | 10 | lo mismo menos protón dim 6 | protón dim 6 (10¹⁵ a 10¹⁸ veces el límite), up, neutrino | – |
| el mismo punto, lectura estricta | – | 7–8 | 10 | lo mismo | protón dim 6, up, neutrino | – |
| B565D9970A05, clase 18, punto 2, lectura libre con el protón arreglado | sí, V = 4·10⁻⁶⁰ | 6–7 (3 comunes, 2 tripletes, 1 o 2 más); estricta no llega | 10 | como el punto 1 menos bottom/top (rango menor que 3), con tau/bottom en el 58 % de los sorteos | up sin masa, bottom/top, neutrino 5·10⁻³ eV | – |
| B565D9970A05, clase 23, punto 1 | sí (`vacua-recheck`) | 5 (octete y triplete; fallo 0,15) | 10 | todo menos el top | **top 0,002** (el H_u ligero no es el del top); bottom/top y tau/bottom rozan | – |
| **551D40AD725A**, carácter 39 | sí, V = 10⁻⁶⁸, grado 6 | 5 (dos copias) | 10 en el 17 % de los sorteos | grupo, cargas, Higgs (μ = 10¹¹ GeV), fuerzas, pares, top, tres rangos y dos cocientes | protón dim 5 al borde: pide m_S de 10¹¹ a 10¹² GeV sin separar sabores | QQQL directo, protón dim 6, neutrinos, grado 7 |
| C14C91A0588D, grado 7 (cinco vacíos) | sí tras `vacua-recheck` | 3 + las que hagan falta (no probado) | 8 | grupo, cargas, Higgs, protón (simetría exacta), pares, top, rango 3 | neutrinos demasiado pesados (solo masa de Dirac); fuerzas a 6,3 o más con las masas calculadas | fuerzas con masas elegidas; una fuerza oculta queda sin romper |
| E62FC0CF2572, grados 8 a 10 | sí, V < 10⁻¹³⁰, pero vevs de 0,75 a 1,4 | 3 + 2 o más | 5 | grupo, cargas, Higgs, protón dim 5 y 6 | dos pares d sin masa contando hasta donde F está resuelta, up de rango 2, neutrinos, fuerzas a 5 o más, top solo en un caso de grado 10 | – |
| 28, mejor vacío de grado 8 | **no**: con los coeficientes reales V = 0,01 | – | – | – | no es un cero de la energía real (M) | – |

Sin punto certificado (conjuntos con D = 0, F sin resolver): 0:2:1 (dos elegidos, v_R y tamaño de los vevs; el conjunto que da rango 3 rompe el protón), 27 (conjunto de 33 campos; las ecuaciones F se contradicen), 51, 7F5B675CA9CA, FC476E787E1E, 55, 0D0A9B9832EE, 0EF54B38C4FD, F73D172E8E3C, E7640B694C90 y FB6C0481D80E (cero masas elegidas según la cota), 25B5D2621F18 y 2F95BE78E13E (una masa elegida con pares ligeros). Para ellos la cuenta no existe todavía.

## 4. Supersimetría: método, no requisito

**Qué búsquedas supusieron F = D = 0 solo como método.** Todos los paseos por vacíos de A₂³ (28, B8CDD4279DA2, B565D9970A05, C14C91A0588D, 9096D4D703C8, 551D40AD725A, E62FC0CF2572, 40, 47), los vacíos de S5c y S5, los de A6 (1, 2) y A8 (2, 1), y los 384 conjuntos de S5c. En todos, un final con F o D distinta de cero se tiró sin mirar si era un punto quieto. En el primer paseo de la clase 18 fueron 48 de 139 arranques.
También dependen de la supersimetría: «el U(1)′ de la órbita 0 no se rompe», «ninguna fuerza oculta condensa con esa simetría», y el filtro 31 del dilatón.

**Lo que no depende de ella.** Los modelos sin supersimetría (610 y los demás) se apartaron por no tener punto quieto, que es M. Ahí no hay nada que reabrir.

**Qué habría que pedir a un punto sin supersimetría** (*heuristic*; la aritmética es de `a2cubed-28-susybreak`, R7000–R7019):
1. Que sea un punto quieto de la energía completa, V = suma de |F|² más la mitad de la suma de D², con V > 0: derivadas nulas en todos los campos, no solo F = D = 0.
2. Que sea un mínimo: ninguna masa al cuadrado negativa, y en particular ninguna de un campo con color o carga eléctrica.
3. Que V sea del tamaño justo. Con m_S ≈ F/v y v entre 0,15 y 0,3, una m_S de 10¹⁰ a 10¹¹ GeV pide que la primera F que no se puede anular venga de un término de W de grado 10 a 17. Todo lo que venga de grado 6 o menos da 5·10¹³ GeV o más. En números de los paseos: V entre 10⁻¹⁸ y 10⁻¹³ en unidades de la cuerda (m_S ≈ √V · M_s / v, o √V · M_s² / (√3 M_Planck) si solo cuenta la gravedad), justo la zona que hoy se descarta como «no resuelto».
4. Que el Fayet–Iliopoulos sostenga encendidos los campos de esa F. En el único caso probado (28, grado 7) no los sostiene: un vev se apaga y V baja a cero en 12 de 12 sorteos. Para grado 9 o más está abierto.
5. Que el dilatón no se escape: a un lazo eso pide que la energía de vacío del punto sea prácticamente cero.

**Idea a comprobar** (*conjecture*): los «casi ceros» que `vacua-recheck` y `551d-su3` encontraron (V de 10⁻³² a 10⁻²²) son puntos de este tipo con F demasiado pequeña; casi todos bajan al cero verdadero al afinarlos. Los que no bajaron («cae: no he encontrado un cero a menos de 0,05», 6 de 20 en B8CDD4279DA2) no se miraron como mínimos con V > 0.

**Prueba hecha aquí** (*numerical*, no concluyente; `scripts/chosen_review_nosusy.py`, datos en `data/chosen_review_nosusy.json`). En la clase 18 de B565D9970A05, con W hasta grado 8, minimicé V completa (no F = D = 0) desde 8 arranques al azar, hasta 8000 pasos cada uno, 7 minutos, precisión doble. Seis acabaron en V de 10⁻³⁰ a 10⁻²⁸, que es cero a esa precisión. Dos se pararon en V = 7,6·10⁻²¹ y 1,1·10⁻²¹, casi todo de F, sin llegar a derivada nula: no sé si son valles que siguen bajando a cero o puntos quietos con V > 0. Mínimos con V > 0 encontrados: ninguno. Ocho arranques en un contenido no dicen que no existan; además esos dos valores quedan por debajo de la ventana útil del punto 3 (darían m_S de 10⁸ a 10⁹ GeV). Para decidirlo hace falta seguir esos dos finales en precisión cuádruple hasta derivada nula o hasta V < 10⁻⁵⁰.

## 5. Paso 3: clasificación de los contenidos abiertos

Orden de los criterios: primero sin fallo E ni M calculado; dentro, M mayor; luego N menor; punto certificado antes que sin certificar.

| puesto | contenido | punto | fallo E o M calculado | M de 13 | N |
|---|---|---|---|---|---|
| 1 | **551D40AD725A** | certificado, grado 6 | protón dim 5 al borde (dos puntos más sin calcular) | 10 (17 % de los sorteos) | 5 |
| 2 | **B565D9970A05, clase 18** | certificado, grado 8 | up y neutrino ligero siempre; protón dim 6 salvo en la lectura libre; no aguanta a grado 9 | 11 (libre), 10 (estricta) | 8 (libre), 7–8 (estricta) |
| 3 | C14C91A0588D con B + L − 2Y | certificado, grado 7 | neutrinos; fuerzas sin probar con masas elegidas | 8 | 3 + ? |
| 4 | E62FC0CF2572 | certificado, vevs cerca de 1 | dos pares d, up, neutrinos, fuerzas | 5 | 5 o más |
| 5 | 27 | sin certificar | F contradictorias en su conjunto | – | – |
| 6 | 0:2:1 | sin certificar | protón dim 4 en el conjunto de rango 3 | – | 2 + 3 |
| 7 | 0D0A9B9832EE, 0EF54B38C4FD, F73D172E8E3C, E7640B694C90, FB6C0481D80E, 2F95BE78E13E, 25B5D2621F18, 51, 7F5B675CA9CA, FC476E787E1E, 55, 5FFD60EB0115, 26, 30, DEE022226ED3, nueve de wide-2 | sin vacío buscado o sin resolver | ninguno calculado | – | – |

Dos avisos. El puesto 1 de 551D40AD725A viene de que le faltan cálculos, no de que los pase, y se ordena con la lectura estricta, que es la que vale para un punto dado. Con la lectura libre B565D9970A05 pasa delante (11 de 13). Y el orden mide lo trabajado: los del puesto 7 no tienen cuenta porque nadie ha andado sus vacíos.

## 6. Cambios propuestos (los aplica quien integra)

**Mapa** (una línea por contenido que cambia):
- 551D40AD725A: apartado → **abierto**. Tiene un vacío certificado con Higgs sin ajustar y fuerzas con dos masas elegidas; el protón por dimensión 5 queda al borde y faltan neutrinos, dimensión 6 y grado 7.
- vacío de 551D40 (`x551v`): apartado → **abierto** para el segundo punto.
- `cond551`: apartado → **resultado** (dice que ese mecanismo no fija W₀; no es un veredicto del contenido).
- 51: apartado → **abierto**. El límite de masas era nuestro; lo primero es el acoplo del neutrino.
- 26: apartado → **abierto** (fuerzas y top sin protector exacto, como su grupo). 31: apartado → **en reserva** (con su simetría falta el top con un vev; sin ella fallan las fuerzas).
- 30: descartado → **abierto**. Falla por 0,66 a un lazo; dos lazos y umbrales mueven 0,4 a 0,5.
- DEE022226ED3: apartado → **abierto**.
- nueve de wide-2 (`w2seis`): en reserva → **abiertos**.
- 0D0A9B9832EE y 1DA63C5D8ADB: en reserva → **abiertos**.
- ADE85C047396, 68A6F7787814, 4EB7EC91AF36 y F7127FEAD9A5: apartados → **en reserva** (probar sin la simetría exacta).
- grupo «sin un top único» y los wide «sin acoplo directo»: apartados → **en reserva**.
- 18: descartado → **apartado**. 36:1527: descartado → **apartado**. 26:1055, 26:1059 y 25:203: descartados → **en reserva**.
- A6 (0, 0), las ocho filas «grandes», 2790 (1, 0), 2790 (2, 0), Z3 × Z6 (nodo), órbita 0, Z2 × Z6-II y su contenido 3: apartados → **en reserva**.
- A0: apartado → **abierto** (fuerzas a 0,24 con todas las masas libres). A22, B12, B16, A3, A6 (1, 1) con 19/3 y B41: apartados → **en reserva** (pasan solo con color o carga fraccionaria ligeros). Las otras filas de Z3 × Z6 que fallaban las fuerzas: **siguen apartadas**, ahora con el motivo «fallan con todas las masas libres».
- Golay 1010: apartado → **abierto**.
- Sin cambio de estado, con el texto corregido: 28, B8CDD4279DA2, S5c, 847A0ABC2637, 0:2:1 (quitar los motivos de gusto y dejar el fallo medido).
- B565D9970A05: sigue **abierto**; añadir «con masas elegidas sin tope las fuerzas y el protón pasan (cinco masas: tres tripletes de color a 2·10¹⁶ GeV y dos más), y quedan el quark up y la escala de los neutrinos; con masas a menos de diez veces de las calculadas el protón no se arregla».

**Registro** (anotar en `assumptions`, sin cambiar `state`): R7320–R7328 («no content passes» vale con el límite de una copia elegida; con dos, 551D40AD725A pasa los puntos mirados); R7422–R7425 (el límite de tres cantidades es un criterio nuestro); R7520–R7527 (apartar el contenido no se sigue de que el mecanismo falle); R7102 para 26; R7310 y R7313; R6600–R6605 y R6570–R6576 (fuerzas con tres masas y m_S de 1 a 10 TeV).

**Texto de criterios para los próximos informes:** «vivo» no debería pedir «ningún fallo» contando fallos de gusto. Propuesta: vivo = ningún fallo E ni M en un punto certificado; la cuenta N contra M se da siempre aparte.

## 7. Qué se ha calculado y qué se supone

- **Calculado aquí:** la sección 3.1 (fuerzas a un lazo y protón en dos puntos, doce sorteos, ocho casos) y las fuerzas de 32 filas de Z3 × Z6 con todas las masas libres (`chosen_review_z3xz6.py`, programa lineal de `z3xz6_sib_forces.py` con tres cambios; datos en `data/chosen_review_z3xz6.json`). *Numerical, un código, sin umbrales de cuerda ni dos lazos.* El método de fuerzas original yerra hasta 0,4 frente a dos lazos.
- **Leído:** la parte de resultados y criterios de 16 informes (`a2cubed-28-joint`, `a2cubed-28-susybreak`, `a2cubed-filters-91`, `b565-walk`, `b565-top-rule`, `551d-su3`, `vacua-recheck`, `e62f-check`, `local-e62f-set`, `lr-protected`, `local-lr-check`, `local-light-vector`, `local-tuned-higgs`, `local-light-pairs`, `local-wide2-filters`, `local-scoreboard`), el texto de los 113 nodos del mapa con estado apartado, descartado o en reserva fechados desde el 21 de diciembre, los abiertos y vivos de A₂³, los veredictos escritos en `research_map.py` y el hilo #857. No he releído los 153 informes. Donde la tabla dice (T), el veredicto sale del texto del mapa.
- **Supuesto:** que cada informe dice bien lo que calculó. No he repetido ningún cálculo ajeno.
- **Estado de cada afirmación:** la clasificación E, M, A es un juicio razonado (*heuristic*); las cuentas de la sección 3.1 son *numerical*; la tabla 3.2 es *numerical* de segunda mano salvo el bloque recalculado; la sección 4 es *heuristic* y su idea final *conjecture*.

## 8. Límites

- La frontera entre «fallo E calculado» y «no probado» es de juicio en varios casos (51, 37, 9096D4D703C8). Lo digo en cada fila.
- La lectura libre de las masas elegidas pide en realidad otro punto del espacio de vacíos, que nadie ha buscado. Hasta entonces la lectura estricta es la que vale para un punto dado.
- Al subir los tripletes no he recalculado las masas de las familias ni el neutrino: el punto es el mismo y solo cambian las masas de los pares en las fórmulas de fuerzas y protón. En un punto de verdad distinto cambiarían.
- En el protón subí los tripletes a un valor fijo, 2·10¹⁶ GeV; no busqué el mínimo que basta.
- Las tablas `t18.pkl` que usa el programa están en `/tmp/b565-top-rule/x/`; se regeneran con `b565_walk.py table`.
- El recuento de 13 cosas medidas no incluye la segunda familia ni las mezclas.
- No he comprobado en GitHub el estado de los registros citados más allá de R6858.

## 9. Registro propuesto (títulos en inglés)

| ID | título | estado |
|---|---|---|
| R7600 | Of 41 filters and scores used since 21 December to set aside or rank contents, 12 are experimental facts, 10 are mathematical consistency or validity, and 19 are assumptions or have an assumed part; the assumed parts alone set aside contents in 11 map nodes | heuristic |
| R7601 | The limit on the number of chosen pair masses is the only computed reason against 551D40AD725A, DEE022226ED3, nine wide-2 contents and row A0 of Z3 x Z6, and with the neutrino coupling against 51; content 30 was discarded for a one-loop miss of 0.66, which two loops and thresholds can move by 0.4 to 0.5 | heuristic |
| R7602 | B565D9970A05 class 18, first certified point: with pair masses free the three couplings meet within 0.5 at one loop with one chosen mass (the octet near 3e15 GeV) in 9 of 12 draws and with two in 12 of 12; with m_S at least 4e10 GeV, with two (Q and octet) in 12 of 12 | numerical |
| R7603 | The same point with chosen masses at most ten times the computed ones needs three chosen masses, and four or five with m_S at least 4e10 GeV; the second certified point does not reach 0.5 with five | numerical |
| R7609 | B565D9970A05 class 18: dimension-6 proton decay at the two certified points comes from three (two) light even d pairs; with them raised to 2e16 GeV both dimension 5 and 6 pass in 12 of 12 draws at m_S = 4e10 GeV, and the forces then need two more chosen masses | numerical |
| R7604 | Count of chosen against reproduced at certified points: B565D9970A05 class 18 point 1 reproduces 11 of 13 measured items with 8 chosen numbers if any mass may be chosen (10 with 7 or 8 if chosen masses stay within ten times the computed ones) and always fails the up mass and the neutrino scale; 551D40AD725A reproduces 10 of 13 with 5 in 17 % of the draws, with dimension-5 proton decay at the edge and two items not computed | numerical |
| R7605 | Z3 x Z6, 32 rows that failed the forces with three tuned masses: with every mass free and the same floors 1 passes (A0, miss 0.24); with the superpartner mass free up to 1e12 GeV, 1; with experimental floors only and vevs up to 0.6, 8; the other 24 miss by 1.2 to 14.4 at one loop | numerical |
| R7606 | With the limit on chosen quantities removed, 41 further pairs (model, light set) of the light-pairs sweep with the six operators forbidden fit the forces with two chosen masses, besides the three with one; 79 more were not tried with three or more | numerical |
| R7607 | Every vacuum search since 23 December used F = D = 0 as a method; ends with F or D different from zero were not examined as stationary points (48 of 139 starts in the first class-18 walk) | numerical |
| R7608 | A stable point without supersymmetry in these models needs a first non-removable F from a term of degree 10 to 17 for superpartners at 1e10 to 1e11 GeV, that is V between 1e-18 and 1e-13 in string units; the near zeros of the precision recheck that did not fall to a true zero may be such points (conjecture) | heuristic |

## 10. Siguiente paso

1. **551D40AD725A:** subir el segundo punto a grado 7 (`tuned_higgs_551d.py … 7`), separar por sabores el coeficiente de QQQL (hoy 14 de mediana, que pide m_S de 10¹¹ a 10¹² GeV) y calcular dimensión 6 y neutrinos. Es el único contenido reabierto con vacío certificado.
2. **B565D9970A05, clase 18:** andar por la rama del primer punto buscando un punto donde los tres pares d ligeros pesen 10¹⁵ GeV o más (hoy 10⁷ a 3·10⁸), con el top y los demás pares como están. Si existe, la lectura libre pasa a ser un punto de verdad con 11 de 13. `chosen_review_forces.py` y `chosen_review_proton.py` dan la cuenta en cada punto en 12 segundos.
3. **Z3 × Z6:** en A22, B12, B16, A3, A6 (1, 1) con 19/3 y B41, mirar qué acoplos tienen los pares con color que las fuerzas quieren ligeros (10³ a 10¹¹ GeV): si no unen quarks con leptones, el suelo de 10¹⁶ GeV no les toca y pasan a abiertos. Y guardar los pares de las diez filas que no se pudieron repetir.
4. **Sin supersimetría:** en un paseo de la clase 18, guardar los finales con F o D distinta de cero, minimizar V entera con 34 cifras y anotar V, el gradiente y la menor masa al cuadrado. Empezar por los seis de B8CDD4279DA2 que «caen».

## 11. Cómo repetirlo

```
export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
P=/home/ubuntu/work/4d-strings/local/.venv/bin/python; S=agents/opus-5.5-high
N="B565D9970A05 class 18, exact, seed 1, degree 8"
$P $S/scripts/chosen_review_forces.py /tmp/b565-top-rule/x/t18.pkl $S/data/b565_top_rule_vacua.json "$N" out.json 6 0
$P $S/scripts/chosen_review_forces.py /tmp/b565-top-rule/x/t18.pkl $S/data/b565_top_rule_vacua.json "$N" out.json 5 10 10.6
$P $S/scripts/chosen_review_proton.py /tmp/b565-top-rule/x/t18.pkl $S/data/b565_top_rule_vacua.json "$N" proton.json 10.6
$P $S/scripts/chosen_review_forces.py /tmp/b565-top-rule/x/t18.pkl $S/data/b565_top_rule_vacua.json "$N" out.json 4 0 10.6 even:3:16.3
```
`$P $S/scripts/chosen_review_nosusy.py /tmp/b565-top-rule/x/t18.pkl 1 420 out.json 8 8000` repite la búsqueda de puntos quietos sin supersimetría (7 minutos).
`$P $S/scripts/chosen_review_z3xz6.py out.json` repite las 32 filas de Z3 × Z6 en un minuto. Argumentos finales del primero: mayor K, tope de la masa elegida en veces la calculada (0 = sin tope), log₁₀ de la menor m_S, y pares puestos de antemano (`even:3:16.3` = los tres pares d pares más ligeros a 2·10¹⁶ GeV). Datos: `data/chosen_review_forces.json` y `data/chosen_review_proton.json`. De 12 s a 7 minutos por caso, 300 MB.


## Criterios (escritos y subidos antes de leer veredictos y de calcular nada)

**Clases de filtro.**

- **E, hecho experimental.** Partículas medidas y sus cargas, tres neutrinos ligeros, cuatro dimensiones grandes, las tres intensidades medidas a baja energía, masas medidas, cota de la vida del protón, cotas directas a partículas cargadas o con color ligeras.
- **M, consistencia matemática o validez de la aproximación.** Anomalías, invariancia modular, que el punto sea un cero de verdad de las ecuaciones que se dice resolver (V < 1e-50 en precisión cuádruple), que la serie esté bajo control (vevs por debajo de 1 en unidades de la cuerda), ausencia de taquiones.
- **A, supuesto o gusto.** Naturalidad, pocos números elegidos, simetrías exactas donde basta una suficiente, unificación sin masas elegidas, ausencia de estados extra, vacío con supersimetría, Higgs ligero «por simetría», coeficientes «de tamaño 1», techos de vevs más bajos que lo que pide la serie, net N = +3 si los neutrinos ligeros salen bien de otra forma.

**Regla.** Solo E y M apartan. Un filtro A ordena, nunca aparta.

**Cómo clasifico un filtro mixto.** Un filtro que mide algo experimental con una exigencia añadida se parte en dos: la parte E (por ejemplo «las tres intensidades medidas se reproducen con algún reparto de masas de los pares permitido por el modelo») y la parte A («sin elegir esas masas»). Solo la primera aparta.

**«No probado» no es «falla».** Si falta un vacío certificado, o un punto no se ha calculado, el contenido queda *abierto*, con la lista de lo que falta. No se aparta.

**Veredicto por contenido.**

- *se reabre*: su veredicto negativo usó algún filtro A y no hay ninguna razón E ni M calculada que lo sostenga.
- *sigue apartado*: hay al menos una razón E o M calculada, que se cita con su registro.
- *sigue abierto / sin cambio*: no estaba apartado.

**Cuenta «N elegidos contra M reproducidos».**

- N = números reales continuos puestos a mano y que las ecuaciones del modelo no fijan: cada masa de par elegida, μ ajustado, v_R, W₀, m_S, cada dirección plana cuyo vev se elige, la intensidad de la cuerda y su escala. Las elecciones discretas (qué modelo, qué conjunto de campos) se anotan aparte y no cuentan en N.
- M = cuántas de estas 13 cosas medidas salen bien en el mismo punto: (1) grupo SU(3)×SU(2)×U(1) con tres familias netas; (2) cargas eléctricas enteras para todo estado sin color; (3) un par de Higgs ligero; (4) y (5) las dos relaciones entre las tres intensidades medidas (error en 1/α dentro de 0,5, umbral sin cambiar); (6) protón, dimensión 5; (7) protón, dimensión 6; (8) pares d, e, L y demás extras con carga fuera del alcance de los experimentos; (9) top con Yukawa de orden 1 en el Higgs ligero; (10) tres quarks up con masa (rango 3); (11) bottom/top; (12) tau/bottom; (13) tres neutrinos ligeros.
- Solo cuentan puntos certificados (V < 1e-50, o el estado que diga el registro tras `vacua-recheck`). Si no hay punto certificado, la cuenta se da «con conjuntos D-planos, sin certificar» y se marca así.
- No cambio ningún umbral de los doce puntos. Lo único que cambia: las masas de pares, μ, v_R y vevs de direcciones planas pueden elegirse, y cada uno suma 1 a N.

**Orden de la clasificación final.** Primero los que no tienen ningún fallo E ni M calculado; dentro, por M mayor; a igualdad, por N menor; a igualdad, punto certificado antes que sin certificar. La razón M/N se da pero no ordena.

**Supersimetría.** F = D = 0 es un método para encontrar puntos estacionarios, no un requisito. Anoto qué búsquedas lo usaron solo como método.

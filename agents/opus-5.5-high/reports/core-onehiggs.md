**Decisión en 4D que cambia: en qué cuerda trabajamos. Ninguna de las trece con un solo Higgs ligero por simetría merece hoy el primer puesto. M1 sigue delante. En ellas el Higgs y W = 0 salen solos, pero a cambio fallan el top, las fuerzas o el equilibrio.**

**Lo primero que falla en la mejor por cuenta, la fila 390:** el quark encanto sale igual de pesado que el top. Después, las tres fuerzas no casan.

# core-onehiggs: las cuerdas con un solo Higgs por una razón

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13720 a R13733, solo propuestas. Un autor, sin revisar, nivel árbol. Programa: [core_onehiggs.py](../scripts/core_onehiggs.py). Datos: [core_onehiggs.json](../data/core_onehiggs.json).

## 1. Una página para el propietario

**Paso 1. La idea.** En M1 el Higgs ligero se ajusta a mano. En otras trece cuerdas nuestras lo impone una simetría: al aplicarla, la función W, de la que salen las masas, cambia de signo. Si solo encendemos campos que no la notan:

        W = −W   →   W = 0        siempre, a cualquier orden
        un par de Higgs sin pareja →   ligero, sin ajustar nada

**Paso 2. ¿Y el equilibrio?** Hay que contar direcciones contra ecuaciones. Sobran o faltan:

| Cuerda | Direcciones − ecuaciones | Lectura |
|---|---:|---|
| 390 | 53 − 47 = **+6** | por cuenta cabe un equilibrio que ningún orden quita |
| 438 | 50 − 44 = **+6** | igual |
| M45 | 33 − 35 = **−2** | falta algo, pero tarde: las ecuaciones que sobran nacen con 18 campos o más |

**Paso 3. ¿Y al resolverlo?** En la 390 los 62 arranques llegan a un cero con hasta siete campos, mayor valor 0,32 o más. Pero en todos ellos de 17 a 44 campos se van a cero, y quedan **sin fijar 17 o más de las 47 ecuaciones**. *Es el mismo mal de M1: una mesa plana.* Un cero con todo encendido, que sería firme, no lo he encontrado. Los coeficientes por encima de tres campos son sorteados.

**Paso 4. Lo que falla.**
- **Encanto = top.** El Higgs ligero toca a dos familias con la misma fuerza, sea cual sea la mezcla. Medido: el top pesa unas 300 veces más a esa energía.
- **Las fuerzas.** Los últimos extras no reciben masa hasta el término de 9 a 12 campos. Para que las tres fuerzas casen habría que mover las masas un factor común de 200 o más. En M1 basta de 1,4 a 2,4.

| | M1 | 390 | M45 |
|---|---|---|---|
| Higgs ligero | a mano | **por simetría** | **por simetría** |
| W = 0 | no | **sí, exacto** | **sí, exacto** |
| Equilibrio | falla a 10 campos | cabe por cuenta; los hallados, sin fijar | no cierra a 5 campos |
| Un solo top | **sí** | no | **sí** |
| Factor que piden las fuerzas | **1,4 a 2,4** | 200 a 1000 | 20 a 200 |

**Veredicto.** Ninguna sube al primer puesto. Lo que se gana es una receta que se comprueba en segundos, solo con cargas: *W cambia de signo, tantas direcciones como ecuaciones, y un top solo.* Las tres a la vez, con fuerzas, no están en ninguna de las trece.

**El cálculo que decidiría:** M45 a cinco, seis y siete campos con sus coeficientes calculados. Es la única con top solo y fuerzas que casan con masas libres por encima de 10⁹ GeV.

**Medidas reproducidas sin elegir: ninguna. Qué añade a la ley 26 → 10 → 4:** nada nuevo; se cumple igual que en M1.

## 2. Las trece, en una tabla (R13720)

*Fuerzas:* mayor m_S (masa de las supercompañeras, GeV) con cada extra libre desde m_S hasta la cuerda. **Es un criterio demasiado amable** (R12582). *Top:* cuántas familias toca con tres campos el Higgs candidato. *Saldo:* direcciones menos ecuaciones con todo lo permitido encendido, los U(1) y el grupo oculto rotos.

| Cuerda | Fuerzas, masas libres | Top a tres campos | Saldo mejor | Nueve masas y extras, por cargas | Por qué se apartó | ¿Sigue siendo la razón? |
|---|---|---|---:|---|---|---|
| M45 (fila 159) | 4·10¹² | **uno** | −2 | sí, 60 casos de 60 | un SU(3) oculto entero con materia de carga ½ | no hace falta entero; ahora falla el equilibrio |
| 390 | 4·10⁹ | dos iguales | **+6** | sí, 102 de 120 | lo mismo, y sin top (muestra) | no; fallan encanto y fuerzas |
| 438 | 4·10⁹ | dos, 0,52 a 1 | **+6** | sí, 1787 de 1948 | lo mismo, y fuerzas | encanto y fuerzas |
| 802 | 4·10¹³ | dos iguales | −5, con grupo oculto en pie | faltaban masas | lo mismo | sí |
| 493 | 5·10¹¹ | uno o dos | sin D = 0 | – | sin D = 0 | sí, y también con todo roto |
| 94 | 4·10⁹ | dos iguales | −10 | – | sobra un U(1) | falla el equilibrio |
| 460 | 4·10⁹ | uno | siempre un U(1) | – | sin D = 0 | sobra una fuerza |
| 244 | no casan | dos iguales | −2 | – | fuerzas | sí |
| 461 | no casan | uno | siempre un U(1) | – | fuerzas | sí |
| Madre 4, fila 6 | no casan | uno | **+2** | sin mirar | fuerzas | sí |
| Madre 4, fila 7 | no casan | uno | −2 | sin mirar | fuerzas | sí |
| M6 | fallan por 6 a 17 | ninguno | −1 en **todos** los subconjuntos | sí | equilibrio (R7442, R7577) | sí, y es la prueba más dura |
| Contenido 10 | sin dato propio | ninguno | cuenta bien, pero quedan extras sin masa | no (R8293) | extras sin masa | sí |

- **Demasiado amables:** los criterios de fuerzas de las once, con masas libres. Con las masas en su escalón natural, las tres mejores fallan (apartado 5).
- **Demasiado duro:** exigir un SU(3) oculto entero. Se pedía para romper la supersimetría, y con él se descartaron 390 y 438. Sin él son las únicas con saldo positivo. *El precio: no queda dicho quién la rompe.*
- **Mal contados:** los saldos antiguos de las once (R10485 y su segunda ronda). Usaban solo las raíces simples de los grupos ocultos. El «0» de M45 era de ahí. Con todas, −2.
- 438, 390 y 461 están miradas en una muestra: 4096 elementos como mucho de 9888, 16108 y 16128. En las filas de la madre 4, el top solo corrige lo que decía `z4r-shift`: hay un acoplo de tres campos; no he comprobado que su Higgs sea el protegido.

## 3. La cuenta (R13721 a R13723)

**La regla.** Encendemos los campos de clase 0. Entonces W = 0 y solo quedan las ecuaciones de los campos neutros de clase 2, los que cambian de signo con W.

        saldo = (campos de clase 0 − fuerzas rotas) − (campos de clase 2 − fuerzas de clase 2 rotas)

        negativo   no hay cero con coeficientes cualesquiera
        cero       punto aislado
        positivo   quedan direcciones libres para siempre

Con saldo cero o más, y si hay D = 0, existe un cero firme para un conjunto abierto de coeficientes. *Argumento mío a mano, con cocientes de grupos complejos; sin revisar. Dice que existe para algunos coeficientes, no para los de la cuerda.*

**390.** Dos clases de casos con saldo +6: 70 campos y 50 ecuaciones (24 casos), y 75 y 47 (6 casos). Con todas las reglas de selección: tres familias, un par de Higgs, nueve masas, μ prohibido en W, ningún extra ligero. De 668 acoplos de tres campos, 0 violan las reglas.

**438.** Un solo caso con +6, visto 36 veces por reflexiones, y 108 con +2. De 556 acoplos, 0 violan las reglas.

**M45, y el aviso de la línea sobre romper el tercio.** En estos casos solo queda exacta la media vuelta W → −W; el tercio ya está roto por los campos. El saldo por orden:

| Contando las ecuaciones nacidas hasta N campos | 5 | 9 | 12 | 15 | 18 | 25 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 24 casos (ejemplo 82) | 14 | 11 | 3 | 0 | −1 | −2 | −2 |
| 24 casos (ejemplo 98) | 14 | 11 | 4 | 0 | −1 | −1 | −2 |
| 12 casos (ejemplo 232) | 18 | 15 | 11 | 9 | 8 | 1 | 1 |

*Un empuje que llega con 18 campos es muy pequeño.* Podría ser incluso lo que rompe la supersimetría. **Es una idea por comprobar**, con una pega: la simetría que protege al Higgs también prohíbe masa a los gauginos, y ese empuje no la rompe. Los 12 últimos casos no sirven: sus extras de carga ½ esperan al término de 56 campos.

Una paridad más sube el saldo de M45 hasta +6, pero 0 de 41 casos conservan las masas.

## 4. Tamaños (R13724 a R13727)

| | Mínimo del valor mayor por D = 0 | Ceros encontrados | Qué hace el orden siguiente |
|---|---:|---|---|
| 390, caso 174 | 0,20 | 62 de 62 arranques, hasta siete campos, mayor desde 0,32 | mueve algún valor, de mediana, 0,13 (cinco campos), 0,013 (seis) y 0,14 (siete) |
| 390, caso 4 | 0,225 | pocos, hasta cuatro campos | no cierra a cinco |
| 438, caso 118 | 0,225 | no con todo encendido: hasta siete campos hay dos ecuaciones con un solo término | – |
| M45, caso 98 | 0,243 | 18 de 18, hasta cuatro campos, mayor 0,34 | **no cierra a cinco**: queda 0,02 a 0,04 |
| M1 (core-generic) | 0,07 a 0,09 | aislados, valores 0,29 a 0,70 | multiplica alguno por 4 a 57 |

- **Por qué los valores son grandes.** Lo fija D = 0: la suma de cuadrados tiene que compensar un número fijo de la cuerda con las cargas que hay. Con W → −W solo se puede encender una parte de los neutros, y tocan a más cada uno. *No se puede bajar de 0,20 en la 390.*
- **¿Es firme el cero de la 390? No está mostrado.** En un lugar cualquiera, con siete campos, las 47 ecuaciones son independientes: por eso el saldo +6 es real. Pero en los 62 ceros hallados solo lo son de 24 a 30. Buscando sin dejar que ningún valor se anule: 0 de 36 arranques con D = 0. *La cuenta permite un cero firme; no lo exige con estos tamaños.*
- **Movimiento.** 0,14 es menos que lo que pide M1, pero es como el valor mediano (cerca de 0,1). No es pequeño.
- **Un punto a seis campos (arranque 30).** 46 campos por encima de 0,001, mayor 0,34, mediano 0,11, todas las fuerzas ocultas rotas y ninguna simetría de más. *Todos los extras tienen algún producto que les da masa*, el último a 18 campos. Quarks arriba: dos a tres campos, el tercero a 11. Quarks abajo: 10, 17 y 20. Leptones: 6, 6 y 10. Cuenta de cargas, sin tamaños.
- **M45.** Al resolver, de 12 a 19 de sus 42 valores se van a cero, y una ecuación de cinco campos se queda sin compañero. No es prueba de que no haya solución: es búsqueda numérica con sorteo.
- **Un cero casi exacto en la 438.** Con 18 valores (mayor 0,45) 42 de las 44 ecuaciones no reciben ningún término a ningún orden, y las otras dos esperan a 34 campos. D = 0 se cumple. Pero deja ligeros casi todos los extras: solo pesan 2 de 7 pares de Higgs y 1 de 5 de tipo d. *Equilibrio perfecto y masas piden cosas opuestas.*

## 5. Las dos cosas que fallan (R13728 a R13730)

**Encanto = top.** Con tres campos, los quarks arriba de la 390 tienen esta forma, con a y b la mezcla del Higgs ligero:

        fila 1:   a, b, 0        columna 3 de las otras dos filas:   a, b
        las dos masas mayores:   √(a² + b²)   y   √(a² + b²)

Iguales para cualquier a y b. Lo mismo en 94, 244 y 802. En la 438 el que queda ligero es uno solo, con dos entradas de valor 1. Bajarlo a 1/300 pide una cancelación de una parte en 300 con órdenes más altos: es otro ajuste a mano. *En M45 las tres opciones dan una sola familia pesada.*

**Las fuerzas.** Orden al que recibe masa la última pareja de cada clase, con todo encendido (demostrado por programa entero):

| | Higgs | tipo d | dobletes de carga ½ | singletes de carga ½ | tripletes de carga ½ |
|---|---:|---:|---:|---:|---:|
| 390, caso 4 | 8 | 12 | 9 | 9 | – |
| 390, caso 174 | 10 | 9 | 7 | sin mirar | – |
| 438, caso 118 | 10 | 10 | 10 | 9 | – |
| M45, caso 98 | 10 | 10 | 9 | 13 | 8 |
| M45, caso 82 | 10 | 10 | 22 | 14 | 16 |

Un producto de n campos da una masa de unas G^(n−3) · v^(n−2) veces la de la cuerda. Con G = 2,5 o 1, v = 0,225 o 0,3 y m_S de 3000 o 10⁸ GeV (un bucle, error admitido 0,5):

| | Error tal cual | con un factor 10 a cada lado | Factor común que hace falta |
|---|---|---|---|
| 390, caso 4 | 5,0 a 7,9 | 1,6 a 3,3 | 200 a 1000 |
| 438 | 5,8 a 8,7 | 2,4 a 5,4 | 3000 o más |
| M45, casos 82 y 98 | 5,0 a 8,7 | 0,7 a 4,1 | 20 a 200 |
| M1, P1 y P2 (R13400) | – | – | **1,4 a 2,4** |

*Regla de tamaño, no masas calculadas.* En el caso 174 de la 390, con los singletes del caso 4, sale igual o peor (500 a 3000). La comparación con M1 no es del todo igual: allí las masas son de un punto resuelto, aquí de una regla.

## 6. ¿Se cuenta la ley en ellas?

| Paso | M1 | 390, 438, M45 |
|---|---|---|
| 24 + 2 = 26 y 8 + 2 = 10 | sí, por consistencia | sí, igual |
| 8 − 6 = 2, y 2 + 2 = 4 | giro de los tres planos, impuesto | el mismo tercio de vuelta en los tres planos, impuesto |
| Mano de la fuerza débil | tres familias | tres familias iguales bajo la simetría |
| Color que crece y da un protón ligero | cuando pesan sus extras | igual: con 9 parejas ligeras (390) o 5 (438 y M45) el color aún no crece |

No añaden ni quitan nada. La media vuelta aquí no cierra dimensiones: solo protege al Higgs.

## 7. Impuesto, deducido, límites

| Enunciado | Tipo | Estado |
|---|---|---|
| Las trece cuerdas, cuatro dimensiones, supersimetría N = 1, W → −W, nueve masas | **IMPUESTO** | – |
| Un Higgs ligero y W = 0 | **DEDUCIDO** de la simetría | *symbolic*, por cargas |
| Saldos y orden de cada ecuación y masa | **DEDUCIDO** | *numerical*, aritmética exacta de cargas |
| Dos up iguales a tres campos | **DEDUCIDO** | *numerical*, los acoplos de tres campos |
| Ceros, ecuaciones sin fijar y movimiento | **DEDUCIDO** | *numerical* con coeficientes sorteados que respetan todo el grupo oculto |
| Fuerzas con masas por orden | estimación | *heuristic* |

- Tres campos llevan el tamaño exacto y fase sorteada; de cuatro en adelante, sorteo.
- El orden por cargas puede ser menor que el real: no resta lo que prohíbe el grupo oculto ni la regla de signo N.
- 390, caso 174: resuelto con los 72 campos sencillos, sin los tres pares que la media vuelta intercambia.
- Dilatón y tamaños internos quedan fijos. No hay ruptura de supersimetría en ninguna.
- Con W = 0 a nivel árbol, el protón y μ los protege la misma simetría; no he recalculado el protón.
- **Ejecutado:** derivadas contra diferencias finitas; invariancia de cada término bajo el grupo oculto; control de reglas en 298, 556 y 668 acoplos con 0 fallos; `ruff`. Ni pytest ni Lean.

## 8. Correcciones

1. **R10485 y la segunda ronda de `z4r_shift`:** el recuento de fuerzas rotas usaba solo raíces simples. No toca a R10480.
2. **`z4r-shift`, filas 390 y 438:** apartadas por un requisito (SU(3) oculto entero) que no es de la observación.
3. **`z4r-shift`, 390 «sin top de tres campos»:** 6 de los 30 casos con +6, y los 72 con +2, sí lo tienen.
4. **core-generic: «regla y Higgs ligero se excluyen».** Vale para M1 y M62. Por cuenta, en 390 y 438 no se excluyen; falta un cero que lo muestre.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13720 | Thirteen strings with an exact Z4R and one light Higgs pair: none passes the equilibrium count, a single heavy up quark and the forces together | numerical |
| R13721 | With only class-0 fields on, W vanishes at every order and a zero persists for an open set of coefficients if class-0 directions are at least the class-2 equations and D = 0 is possible | symbolic, by hand |
| R13722 | Rows 390 and 438 have complete Z4R supports with six more directions than equations, hidden groups broken, D = 0, nine masses and no light extra pair by all labels | numerical, sampled elements |
| R13723 | The complete supports of M45 have two equations more than directions, but those in excess are born with 18 fields or more in 48 of 60 cases | numerical |
| R13724 | Row 390, case 174: at a generic place the 47 equations are independent at seven fields; the 62 zeros found to seven fields with the whole D = 0 fix only 24 to 30 of them, 17 to 44 fields running to zero | numerical, drawn coefficients |
| R13725 | At one zero to six fields 46 fields are on, the hidden group is broken and every extra pair keeps an allowed mass product, the last at 18 fields | numerical |
| R13726 | M45, case 98: zeros with the whole D = 0 to four fields in 18 of 18 starts, none found at five | numerical, drawn coefficients |
| R13727 | Row 438 has an 18-value support with D = 0 where 42 of 44 F equations get no product at any order and two wait for 34 fields; it leaves most extra pairs massless | numerical, integer programme |
| R13728 | In rows 94, 244, 390 and 802 the two largest cubic up couplings are equal for every mixture of the light Higgs; in M45 only one family couples | numerical, cubic couplings |
| R13729 | The last extra pairs get mass only with 9 to 12 fields in 390 and 438 and 13 to 22 in the usable cases of M45 | numerical, proved by integer programme |
| R13730 | With pairs at the size of their first product the forces need a common factor 200 to 1000 in 390, 3000 or more in 438, 20 to 200 in M45 | heuristic |
| R13731 | The class-2 count of R10485 used simple roots only; with all roots the best balance of M45 is -2 | numerical |
| R13732 | One more parity raises the balance of M45 to at most +6 and none of 41 cases keeps the nine masses and the extra masses | numerical, sampled |
| R13733 | M1 stays first; the deciding calculation is M45 at five to seven fields with computed coefficients | judgement |

## 10. Siguiente paso exacto

1. M45, caso 98: calcular los cuatro coeficientes de cinco campos y los seis de cuatro. Son pocos: 8 y 12 productos.
2. Con ellos, repetir `climb`. Si cierra a cinco, seguir a siete. Si no cierra, M45 queda apartada.
3. Si hace falta otra cuerda: pedir desde el principio las tres cosas, saldo cero o más, un solo top y extras con masa a pocos campos. Se comprueban solo con cargas, en segundos por cuerda.

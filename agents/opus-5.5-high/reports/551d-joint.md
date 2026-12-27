# 551D40AD725A, carácter 39: ¿son compatibles las comprobaciones que fallan? (estructura antes que búsqueda)

> **Nota de integración (26 de diciembre de 2026).** B2 falla la comprobación 13 cuando su relleno respeta la simetría oculta: neutrino de Dirac de 6,8 eV y 11 de 13 (R8064, `goldstone-review.md`). «Sin conflicto estructural» queda sin probar. Las demás masas sorteadas son provisionales.

Tarea `551d-joint`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7930 a R7937 (solo propuestas). Sin PR.
Un autor; nadie lo ha comprobado. Los criterios, subidos antes de calcular, están al final sin cambios.

## 1. Resultado

**Pregunta: ¿impide alguna relación del modelo, a grado 7, que las comprobaciones 3 a 13 se cumplan a la vez? No.** Las once ecuaciones
del vacío se resuelven enteras en forma cerrada, y el punto certificado B2 las cumple todas con las masas generadas.

**Eso no quiere decir que el modelo reproduzca esos números.**

- Con los coeficientes desconocidos sin fijar, **ninguna de las comprobaciones 3 a 13 está garantizada**. Solo quedan fuera de esa duda la 1 y la 2 (grupo y familias, dadas por enteros de la red; aquí no se han recalculado).
- B2 se **buscó** contra un relleno concreto de los coeficientes. Con otros 79 rellenos, el mismo punto no las pasa todas ni una vez.
- B2 **deja de pasarlas** al añadir a las masas los términos de grado 8, 9 o 10. Tampoco sigue siendo un cero exacto a grado 8.
- Sus neutrinos no son los de las oscilaciones, y sus fermiones ligeros quedan muy lejos de los medidos.

Lectura: el 551D no tiene un conflicto estructural conocido a grado 7, pero tampoco una predicción en las comprobaciones 3 a 13. La
búsqueda queda parada por la directriz de no ajustar vacíos a sorteos, y las que no llegaron a cero no dicen nada ni a favor ni en contra.

## 2. Las once ecuaciones y el cono D

El soporte son 34 campos encendidos. W no tiene, hasta grado 7, ningún monomio hecho solo con ellos; las únicas condiciones vienen de 11
campos apagados. (n) o (n,r) es el nombre del campo, y las constantes con «sorteo» son desconocidas (*symbolic* la forma; *numerical* a
1e-12 o mejor en el punto guardado, A2 y 28).

| Relación | Coeficientes | Consecuencia |
|---|---|---|
| (91)(121,1) = ±(0,2)(67,1); (2)(73) = ∓(3)(72) | exactos | dos vevs quedan fijados por los demás |
| (90)(123) ∝ (94)(120) | sorteo | ídem; la forma vale con cualquier valor no nulo |
| (54)(79)(131) = K (54)(9)(33,1)²(2)(111) / ((61,1)(3)(72)) | K de sorteo (4,10 en este) | **(79) está atado a (9)(33)²**, no a las fuerzas ni a μ |
| k (3)(72)(48)(80) + (2)(33,1)[a (0,2)(31,1)(123) + b (80)(91)(94)] = 0 | k = 4,986 calculado; a, b de sorteo | bajar (48), o sea el octeto, pide que el corchete casi se cancele o que (33,1) sea pequeño |
| ecuación de (20): término en (2)(33,1)(60)(80) contra uno en (35,1)(79)(90)(112), y otros menores | los dos principales calculados | (60) puede bajar moviendo (112): **el producto (3)(35,1)(60)(80) del neutrino de Dirac no está obligado** |
| ecuación de (62) | mezcla | da (9) a partir de (56), (60)(112), (64)… |

Las otras cuatro (campos (10,1), (1), (23,2), (124)) fijan (4,1), (70,1), (87,1) y (113). La lista completa, con coeficientes, está en
`joint_551d_relations.json`.

**Cono D** (solo cargas enteras, así que vale con cualquier coeficiente; *numerical*, programa convexo): la suma mínima de |v|² es 0,133. El
único campo del soporte que no puede apagarse es **(35,1), con |v| ≥ 0,0919**, ya se limiten los demás a 0,5 o a 0,6. Como (35,1) entra
en el octeto, en μ y en el Dirac, ninguno de los tres se puede bajar con él.

**Término D de la raíz oculta:** cero exacto en el punto guardado, A2, 28, 23, 26 y B2. Ningún doblete tiene encendidas sus dos componentes.

**Las preguntas 1 y 2 del encargo.** El vev de (79) **no baja obligado**: es una elección que se paga en (9) y (33,1). Lo mismo el Dirac, a
través de (60) y (112). Los vevs compartidos por μ y el par L ligan los dos números sin impedirlos:
μ = c·M_P·Lb·Lc·(35,1)/((2)(61,1)(80)(94)), con Lb = (61,1)(64)(94)(131) y Lc = (2)(3)(65)(80).

## 3. Tabla de compatibilidad

B2 pasa todas a la vez, así que **las parejas son todas compatibles a grado 7**, para al menos un relleno de los coeficientes. La tabla da
la relación que liga cada pareja; las que no aparecen no comparten ninguna que yo haya encontrado.

| Pareja | Relación que decide | Veredicto a grado 7 |
|---|---|---|
| fuerzas y neutrinos | el octeto, el triplete W3 y la masa de los tres N salen del **mismo producto** (3)(35,1)(48)(111) | tensión: un octeto pesado ayuda al neutrino y estorba a las fuerzas; se arregla con un par Q ligero, que depende solo de (56) |
| fuerzas y up | up depende de (79), atado a (9)(33,1)²; el par Q, de (56) | compatible: palancas distintas |
| fuerzas y ecuación de (28,1) | (48) pequeño pide cancelación del corchete | compatible, con un ajuste entre vevs |
| μ y protón de dimensión 5 | μ y el par L comparten Lb y Lc | ligadas, sin desigualdad que lo impida |
| μ y neutrino de Dirac | comparten (3), (35,1) y (80) | compatible: (60) entra en el Dirac y no en el término dominante de μ |
| μ y top | μ es el valor singular menor del bloque L, y ese mismo estado fija cuánto H_u hay en el top | compatible; depende de números desconocidos |
| bottom y tau | bottom lleva (3)(35,1)(65)(90) y tau (3)(35,1)(65) | ligadas: el cociente lo da (90) por un número desconocido |
| fuerzas, dimensión 5 y μ | usan la misma m_S | compatible en B2, en una sola casilla de la rejilla (1e12 GeV) |
| Dirac y balancín | la ventana pide que ninguno pase de 0,5 eV | compatible: productos distintos |

Relación nueva: **fuerzas y neutrinos no son independientes**. Con acoplos de tamaño fijo, un neutrino diez veces más ligero pide un octeto
diez veces más pesado (*heuristic*: el factor lleva coeficientes desconocidos).

## 4. Qué vale con cualquier coeficiente y qué no

**No depende de los desconocidos** (enteros, reglas de selección o coeficientes calculados):

- Las comprobaciones 1 y 2, las relaciones exactas de la sección 2, el cono D y el D de la raíz.
- Masa del par Q: 0,794·|(56)|·M_P, con un solo término y de coeficiente exacto. Los dos pares e tienen términos exactos dominantes en B2 y no se mueven en 80 rellenos.
- **Octeto y W3 tienen la misma masa**, 2·9,89·|(3)(35,1)(48)(111)|·M_P (coeficiente calculado en la serie, sin segundo código).
- En B2, cinco de los ocho pares d (cuatro sobre 1e17 GeV y uno en 5e12) y uno de los cinco L salen de coeficientes exactos, y tampoco se mueven.
- El Yukawa cúbico que da el top es exacto, 0,891; el top es ese número por la fracción de H_u que toca.
- **El electrón no tiene masa hasta grado 7** en este soporte: la matriz de leptones tiene rango 2 con coeficientes y vevs genéricos (*numerical*, 80 dígitos), y un valor especial solo puede bajar el rango. A grado 8 el rango ya es 3.
- Hasta grado 7, el quinto N, (95,0), no tiene masa propia: solo un acoplo de Dirac. A grado 8 ya la puede tener. Los otros cuatro N sin masa los protege el U(1) oculto sin romper.

**Depende de números desconocidos:**

| Comprobación | Qué parte depende | Fracción de 80 rellenos en que B2 la pasa |
|---|---|---|
| 3 μ | todo μ (sin los desconocidos es cero) | 100 % |
| 4-5 fuerzas | un par d y uno L ligeros | 20 % (11 % con el peor caso de fases) |
| 6 protón, dimensión 5 | pares y mezclas | 61 % (42,5 % peor caso) |
| 7 protón, dimensión 6 | acoplos | 94 % |
| 8 pares ligeros | los d y L ligeros | 100 % |
| 9 top | fracción de H_u | 91 % |
| 10 up y charm | todo | 4 % |
| 11 bottom | todo | 100 % |
| 12 tau/bottom | todo | 99 % |
| 13 neutrinos | todo, salvo que los N y el octeto comparten producto | 6 % |

Que una fracción sea del 100 % no es una garantía: es el resultado con coeficientes de tamaño 1/3 a 3.

El error que apareció al certificar vale también para la serie: la escala que pide el protón de dimensión 5 en `s551d_checks.py` usa dos
**fases arbitrarias** de la descomposición en valores singulares (y mezclas arbitrarias cuando dos fermiones no tienen masa). Con el
peor caso, los puntos conocidos suben como mucho 0,22 décadas y no cambian de veredicto, pero otro punto final sí: pedía 11,77 y son 12,50.

## 5. El punto B2: qué prueba y qué no

V = 3,8e-68 (60 dígitos), D < 2e-34, D de la raíz 0, 34 campos, vev mayor 0,480 (*numerical*, un código). Números en 40 dígitos: `joint_551d_point_B2.json`.

**Cuenta: 3 elegidos + 20 posiciones reales sobre direcciones planas, contra 12 de 13** con la convención de la serie (4 y 5 cuentan una
vez; contando las dos por separado, 13 de 13). Pasan 1 y 2 (heredadas), 3 μ, 4-5 fuerzas, 6 y 7 protón, 8 pares, 9 top, 10 up y charm, 11
bottom, 12 tau/bottom y 13 neutrinos. Los 3 son el acoplo, m_S y el ajuste electrodébil. **Solo 1 y 2 cuentan como reproducidas.**

Las posiciones no son un adorno: las 12 cantidades que miran las comprobaciones tienen derivadas **independientes** (rango 12 de 12) a lo
largo de las 20 direcciones. Localmente, cada una se puede poner donde se quiera, y por eso pasarlas no es una predicción. Hay sitio
alrededor: siguen pasando el 100 % de los desplazamientos de tamaño 0,03, el 43 % de los de 0,1 y ninguno de los de 1.

**Al filo.** Las fuerzas fallan 0,469 con corte 0,5 a m_S = 1e12 GeV. En la rejilla de 0,2 décadas solo sirve esa casilla: por debajo la
excluye el protón (necesita 1e11,87 en el peor caso) y a 1e12,2 el fallo ya es 0,578. El neutrino está en 0,466 eV con tope 0,5.

**Neutrinos contra oscilaciones** (NuFIT 6.0, arXiv:2410.05380; orden normal, primero sin masa):

| | B2 (balancín) | medido |
|---|---|---|
| mayor | 0,466 eV | 0,0501 eV |
| segundo | 1,7e-5 eV | 0,00865 eV |
| Dirac con (95,0) | 0,466 eV | no se ha visto |

Pasa la ventana antigua (0,03 a 0,5 eV) y **falla la fila estricta en las dos masas**. No se ha buscado otro punto.

**Fermiones cargados** (Yukawas a 10 TeV de arXiv:1306.6879, tabla 1, para tener una referencia; no están llevados a la misma escala):

| | medido | B2, grado 7 | B2, hasta grado 10 |
|---|---|---|---|
| u | 5,7e-6 | 9,5e-8 | 1,0e-7 |
| c | 2,8e-3 | 3,5e-4 | 3,8e-4 |
| t | 0,79 | 0,89 | 0,89 |
| d | 1,2e-5 | 4,8e-15 | 5,0e-12 |
| s | 2,4e-4 | 8,6e-11 | 4,4e-7 |
| b | 1,2e-2 | 8,3e-3 | 0,17 |
| e | 2,9e-6 | 0 | 2,1e-7 |
| μ | 6,1e-4 | 6,7e-18 | 5,6e-6 |
| τ | 1,0e-2 | 7,9e-2 | 0,39 |

Aquí el único cero exacto a grado 7 es el electrón, y ninguno está protegido a todo orden: a grado 8 las tres matrices tienen rango 3.
La mezcla de quarks no se ha calculado; en el protón entra puesta a mano.

**El corte importa.** El mismo punto con los términos siguientes en las masas y los acoplos del protón:

| Masas hasta grado | Fallan | Fuerzas | m_S que pide dimensión 5 | log₁₀ dimensión 6 (≤ 0 pasa) |
|---|---|---|---|---|
| 7 | ninguna | 0,469 | 11,87 | −5,3 |
| 8 | fuerzas, protón (las dos), up | 1,37 | 15,05 | 14,8 |
| 9 | fuerzas, protón (las dos), neutrinos | 0,73 | 12,47 | 10,3 |
| 10 | fuerzas, protón (las dos), neutrinos | 0,73 | 12,47 | 10,3 |

La causa es estructural: las masas pequeñas se logran con vevs muy pequeños en los órdenes bajos, y a los altos les basta con los
grandes. μ baja de 3,2e10 a 8,7e6 GeV, y bottom y tau suben. Las tablas del protón de tres patas y del sector neutro solo llegan a
grado 8, así que las filas 9 y 10 son incompletas.

**El vacío no continúa tal cual a grado 8.** Aparecen dos términos de W hechos solo con campos encendidos:
(3)(35,1)(48)(61,1)(64)(111)(113)(123) y (35,1)²(48)²(57)²(73)². Sus gradientes a lo largo de las diez direcciones planas son independientes
(rango 2). Por tanto, si algún coeficiente no es nulo, **no hay cero a grado 8, a primer orden en los términos nuevos, con los 34
encendidos** (*numerical* en B2). Aquí el efecto es minúsculo (F ≤ 1,9e-14), pero a grado 9 los hay de hasta 2,9e-4. Sumando grados 8 a 10
son 22 términos de rango 8: estos términos levantan direcciones planas. Lo que lo cambia es el soporte: apagar un campo del segundo y
**dos** del primero, para que también se anulen sus derivadas. No se ha hecho.

## 6. Direcciones planas: 9 complejas o 20 reales

**Son 20 reales, o sea 10 complejas** en el soporte de 34 (*numerical*, tres puntos). Hay 68 direcciones reales, 22 las quitan las F
y 13 las D: quedan 33. De los 15 generadores rotos, 13 mueven campos del soporte y 2 (la raíz oculta) solo mueven campos apagados. 33 − 13 = 20.
R7682 es correcto. Las 9 complejas de R7814 salen de restar los 15 (33 − 15 = 18 reales) en `s551d_unify.local`: **es una resta equivocada**.
Los puntos 23 y 26 tienen 37 campos encendidos y 26 reales. Con los 62 campos libres son 17 complejas.

## 7. Los sorteos ya hechos

Punto B2 fijo, 40 rellenos por ley. Fracción que pasa cada número de comprobaciones, de 13 (peor caso entre paréntesis):

| Forma | Elegidos | 12 | 10 | 9 | 8 o menos | Fallos más comunes |
|---|---|---|---|---|---|---|
| masas generadas | 3 | 1,25 % (1,25) | 16 % (10) | 49 % (35) | 34 % (54) | fuerzas, up y charm, neutrinos |
| octeto y W3 a mano | 5 | 1,25 % (1,25) | 62,5 % (45) | 26 % (42,5) | 10 % (11) | up y charm, neutrinos |

El 1,25 % es el relleno contra el que se buscó. **El punto 28 sorteo a sorteo no se calculó**, así que esa duda de la nota sigue abierta.
Tampoco se hicieron la búsqueda con neutrinos estrictos ni el reajuste sobre sorteos nuevos, por la orden de parar.

## 8. Calculado, supuesto y límites

- **Calculado aquí:** forma cerrada, cono D, conteo de direcciones, B2, sensibilidad, estabilidad por orden y clasificación de coeficientes.
- **Supuesto:** W calculado hasta grado 5 y desconocido desde el 6; masas desconocidas desde grado total 5; el coeficiente −9,89 y las reglas de selección vienen de la serie. Mezcla de quarks a mano. Vevs hasta 0,5, sin prueba de que la serie converja; la tabla por órdenes indica que en B2 no lo hace bien.
- **Un solo código**, el de la serie. Lo nuevo reutiliza sus tablas de términos.
- `joint_551d_search_ends.json` guarda los finales de búsqueda sin certificar. Algunos pasan a grado 9 y 10 y fallan a 7 y 8. No se usan para ninguna conclusión.
- `s551d_levers.py` se ha acelerado y admite otro grado de corte; con el de siempre da lo mismo.
- No se ha ejecutado pytest ni Lean; solo `ruff`.

## 9. Registro propuesto (sin tocar `results/registry.toml`)

- **R7930** (*symbolic* the forms, *numerical* the checks): the eleven F equations of the 34-field support of 551D40AD725A (character 39) to degree 7 solved in closed form; ten complex moduli.
- **R7931** (*numerical*): D cone of that support: only (35,1) cannot vanish, |v| at least 0.0919; least sum of squares 0.133; the hidden root D term is zero at all points used.
- **R7932** (*numerical*): 20 real (10 complex) flat directions; corrects the 9 complex of R7814 and confirms R7682.
- **R7933** (*numerical*): no structural conflict at degree 7 among checks 3 to 13: a certified zero (B2) passes all for one filling of the unknown coefficients. Not a reproduction: 20 tuned positions, 12 independent quantities.
- **R7934** (*numerical*): octet, W3 and the Majorana mass of three neutral states come from one monomial, so forces and neutrino masses are linked.
- **R7935** (*numerical*): B2 fails the forces and both proton checks once mass terms of degree 8, 9 or 10 are added, and its zero does not continue to degree 8 with all 34 fields on.
- **R7936** (*numerical*): of checks 3 to 13 none is guaranteed for every value of the unknown coefficients; the Q and e pair masses, octet = W3, the cubic top coupling and a massless electron to degree 7 do not depend on them.
- **R7937** (*numerical*): the dimension-5 scale of `s551d_checks.py` depends on arbitrary phases; the worst case adds up to 0.22 decades at the known points and 0.73 at another.

## 10. Siguiente paso

Uno finito, sin sorteos: **¿son cero por alguna regla los coeficientes de los dos términos de grado 8 de la sección 5?** Son dos correladores.
Si los dos son cero, el soporte de 34 sigue siendo un vacío a grado 8. Si alguno no lo es, este soporte queda cerrado a primer orden y hay que
cambiarlo. Aparte, los términos de grado 8 en las masas quitan valor a cualquier cuenta de 3 a 13 cortada a grado 7 con vevs de 0,5.

Reproducir: `joint_551d.py flat | relations | certify | draws | fermions | sensitivity | orders | beyond | known`, tras regenerar las tablas de
términos (`s551d_second.py fields|w|tensors`, `s551d_checks.py terms`).

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos.** `551d-real.md`, `551d-rsym.md`, `local-551d-levers.md` (con el addendum) enteros; `s551d_levers.py`,
`s551d_unify.py` (clase `Zero`), `s551d_checks.py`. Solo se han regenerado las tablas de términos (`s551d_second.py fields|w|tensors`,
`s551d_checks.py terms`). Ningún cálculo de la tarea lanzado.

**Objeto.** W real hasta grado 5, resto sorteado (sorteo A0 del certificado `real_551d_cert_Z0_A0_degree7.json.gz`, el mismo de todos los
puntos), cortado a grado 7; soporte de 34 campos. Puntos: el guardado, A2, 28, 23 y 26 de `s551d_levers_points_quoted.json` (nunca
`s551d_levers_point_A2.json`). Orden consistente: masas con ≤ 5 vevs, Yukawas con ≤ 4.

**0. Término D de la raíz oculta.** En cada punto usado: |D_raíz| con las cargas enteras y los vevs guardados, y el desajuste relativo a la
suma de sus módulos. Pasa si < 1e-12. Lo mismo en todo punto nuevo.

**1. Ecuaciones.** Se escriben las ecuaciones F de los 62 campos restringidas al soporte (monomios con todos los demás campos encendidos).
Tres clases de relación: (a) **exacta**: ecuación con dos términos (o combinación de ecuaciones que da dos términos); da un cociente de
productos de vevs igual a una constante, sin aproximar; se dice si la constante depende del sorteo (grado ≥ 6) o no; (b) **de cota**: una
ecuación con k términos obliga a que el mayor sea ≤ suma de los demás: |t1| ≤ Σ|tj|; exacta como desigualdad; (c) **de punto**:
dominio de dos términos en los puntos conocidos, solo numérico. Se calcula además, en precisión múltiple, qué monomios de vevs son
**constantes** a primer orden sobre el conjunto plano.
Pregunta (79,0): «**obligado**» si de (a), (b), los D y las cotas pedidas por fuerzas y μ (fallo ≤ 0,5; μ ≤ m_S) sale una cota superior
de up/top por debajo de 1e-7 con coeficientes de los sorteos dentro de sus leyes; «**elección**» si se halla un cero certificado con
fuerzas, μ y up a la vez, o (más débil, y se dice) si a primer orden existe en el punto una dirección plana que sube (79,0) sin mover las
masas que cuentan en fuerzas y μ; «**sin decidir**» en otro caso.

**2. Tabla de compatibilidad.** Para las comprobaciones 3 a 13 (4-5 juntas): los monomios (hasta el orden consistente) que llevan cada
número, y para cada pareja: *conflicto estructural* (hay una desigualdad de clase (a)/(b) o de puro reparto de vevs que impide las dos,
con sus hipótesis), *compatible* (un punto certificado conocido o nuevo pasa las dos, se dice cuál) o *sin decidir* (comparten vevs que
tiran en sentidos opuestos, pero sin desigualdad). «Compatible por pareja» no es «compatible todo a la vez»: se da además el mayor
conjunto que pasa en un solo punto. La cota global se busca como programa convexo/lineal en ln|v| (monomios dominantes, relaciones (a),
cotas (b) y |v| ≤ 0,5): si no tiene solución, se dan las filas que lo prueban; si la tiene, sirve de partida en 3. Lo que dé este
programa es *heurístico* salvo que use solo desigualdades exactas.
**Neutrino:** los monomios del acoplo L H_u N con N los estados sin masa, y si existe otro producto que tome el relevo cuando el dominante
baja (suelo). El blanco es m_Dirac ≤ 0,5 eV, o masa de Majorana para el quinto N y balancín en 0,03 a 0,5 eV.

**3. Búsqueda** (solo después de 1 y 2, con lo que digan como blancos). Partidas: 26, 23, A2, 28, el guardado y, si lo hay, el punto del
programa de 2. m_S en la rejilla hasta 1e13,8 GeV. Coste: todas las comprobaciones 3 a 13, con los neutrinos (Dirac y balancín) dentro;
sin masas a mano; una sola m_S para fuerzas, dimensión 5 y μ. Sorteos de masas: ley A y B, 0 a 3. Los puntos finales se certifican con los
coeficientes de W leídos a 60 dígitos (V < 1e-50, D de la raíz incluido, U(1) sin romper proyectada) y se juzgan con masas y N en 40
dígitos. Se guardan con nombres de campo, vevs a ≥ 50 dígitos y su W. No es una campaña: como mucho dos horas de reloj.

**4. Cuenta.** N elegidos (acoplo de cuerdas, m_S, ajuste electrodébil, y cada masa o μ puesta a mano) contra M de 13, con la
convención de la serie (las fuerzas una vez en «3 a 12»; se da la cuenta de 13 como en R7836). Fracción de los sorteos (al menos 40, de
las dos leyes) en que el punto fijo pasa cada comprobación y el total. Qué no depende del sorteo. Una m_S muy por encima de 1e12 GeV no
se cuenta como fallo, pero se dice.

**5. Direcciones planas.** 9 complejas (R7814) contra 20 reales (R7682): se cuenta en precisión múltiple en el mismo punto: rango de la
matriz de segundas derivadas en el soporte y con los 62 campos, direcciones comidas por los 15 generadores rotos, y qué definición usa
cada registro (en qué punto, qué campos libres, qué tolerancia). Se resuelve si las dos cifras salen del mismo cálculo cambiando solo
la definición; si no, se dice cuál está mal.

**Límites sabidos antes.** Un código (el de la hermana, en el que se apoya este), un autor; grado 7; W sorteado desde grado 6 y masas
desde grado total 5; umbrales en el punto orbifold; una búsqueda local que no encuentra no prueba nada. Un proceso, `nice -n 10`, ≤ 2,5 GB,
cinco horas. No se ejecuta pytest ni Lean.

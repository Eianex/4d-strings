# M15: el equilibrio de F(88.0) y F(117.0) es posible; el muro era un cero mal contado

> **Nota (integración 40, 28 de diciembre de 2026).** Registrado como R9100 a R9107 (la cabecera dice R9108; ese número no se usa). Repetida la prueba dirigida con las tablas guardadas fuera del repositorio: pasa. R8886 y R8887 quedan sustituidos por R9102. Las masas W se comprobaron con la regla de órdenes; nadie ha buscado en ellas un orden con integral distinta de cero.

Tarea `m15-balance`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R9100 a R9108, sin revisar. Continúa [m15-flavour.md](m15-flavour.md) y [m15-degree78.md](m15-degree78.md). M15 = 3D9BBDB6B447.

Todo es de **tamaños**: factores de orden uno sin predecir. **No se ha resuelto F = 0 y no hay ningún vacío nuevo.**

| impuesto | deducido | contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| cargas de M15, D = 0, vevs ≤ 0,5 | sin 74.1·90, el término 80·87 no puede pasar de unos 0,09 (cota convexa) | un socio de 80·87 mayor que e^−3,99. **Buscado**: los 145 productos de la lista, hasta grado 11 |
| regla de coeficientes: un orden de los campos sin ninguna pieza da cero | 41·68·80·103·104·113 y 41·80·87·100 valen cero, y también tres masas de la pareja W | un orden con integral distinta de cero. **Buscado** en m15-degree78 para los dos primeros; **no** para las masas W |
| **ley de tamaños** para lo no calculado, factor 5 entre los dos términos mayores | fuerzas, D y las F caben a la vez: hay un punto con violación 0 | que el socio de grado 9 o 11 sea mucho menor que la ley. **No buscado**: ni esos dos ni sus vecinos están calculados |
| lo mismo más el protón | no se ha encontrado violación 0: la mejor es 0,43 | un punto con 0. **Buscado** unos 40 minutos; sin certificado |
| listas de productos hasta un grado fijo | el punto no aguanta sin reajuste | un punto que aguante. **Buscado** en dos: 0,43 pasa a 4,5 en P y 0,37 a 10,2 en el siguiente |

# Resultado

**Lo que falla**

* **El protón no entra del todo.** Con fuerzas, D = 0, equilibrio y protón juntos, 1/α falla 0,74 en vez del 0,5 admitido. Es poco, pero no es cero.
* **El punto no es estable** al añadir productos de grado más alto sin moverlo (sección 3).
* **Los observables reservados suspenden:** dos de ocho dentro de un factor 3, y las masas no reservadas de b, c y τ tampoco salen.
* **No hay desigualdad que cierre la zona.** El encargo la pedía; lo que ha salido es un contraejemplo.

**Lo que sale**

* **El equilibrio es posible.** Con los dos ceros quitados hay tamaños que cumplen fuerzas, D = 0 y las 28 ecuaciones de F con violación **0,0**. De las 28, solo 9 están encendidas y se equilibran; en las otras 19 todos los términos quedan por debajo de 10⁻¹⁰, porque sus vevs están apagados. Antes se daban por incompatibles.
* **El motivo del choque era falso.** m15-flavour decía que las fuerzas necesitan 80·87 grande. Eso se apoyaba en la masa de la pareja W por 13·13·(80·87)², y **ese coeficiente es exactamente cero**. Con la lista limpia, las fuerzas salen con 80·87 cuarenta veces menor, e incluso con 80·87 apagado (sección 3).
* **La prueba barata existe:** milisegundos por producto. Hay que pasarla antes de buscar.

# 1. Qué puede equilibrar F(88.0) y F(117.0)

Tamaño máximo de cada producto con D = 0 y vevs ≤ 0,5. Es un problema convexo por producto, así que son cotas de verdad, salvo el coeficiente cuando no está calculado.

| ecuación | producto | grado | ln del tamaño máximo | coeficiente |
|---|---|---|---|---|
| F(88.0) | 80·87 | 3 | −1,39 | calculado |
| | 74.1·90 | 3 | −1,39 | calculado |
| | 2·2·13·48.1·74.1·89·110 | 8 | −3,99 | ley |
| | 0.2·2·13·48.1·74.1·89·108, y otros dos | 8 | −4,04 | ley |
| | los demás (139) | 9 a 11 | ≤ −4,68 | ley |
| F(117.0) | 68·80 | 3 | −1,39 | calculado |
| | 41·74.1·90·100 | 5 | −2,18 | calculado (0,2884) |
| | 33.2·41·41·80·81.0·87·100, y otros dos | 8 | −3,99 | ley |
| | los demás (93) | 7 a 11 | ≤ −4,68 | ley, salvo alguno calculado |
| F(35.0) | 12·41·74.1 | 4 | −1,27 | calculado |
| | los demás (8) | 10 a 11 | ≤ −5,38 | ley |

[Lista completa](../data/m15_balance_partners.json).

**La desigualdad que queda.** Si 74.1·90 está apagado,

    |80·87| ≤ 5 · e^−3,99 ≈ 0,09

El 5 es el desajuste admitido entre los dos términos mayores. De la misma forma, 12·41·74.1 ≤ 5·e^−5,38 ≈ 0,02, porque F(35.0) no tiene otro socio de grado bajo.

**Cuánto tendría que valer un coeficiente para escapar.** En el punto viejo 80·87 medía 0,18. Para sostenerlo sin 74.1·90 haría falta un coeficiente unas 2 veces la ley en el producto de grado 8 más favorable, con todos sus vevs a la vez en el máximo, y 10 veces o más con los vevs que tenía aquel punto. Los coeficientes calculados de grado 7 y 8 quedan por *debajo* de la ley, con mediana 0,06. **Esa vía, la de 80·87 grande, no es creíble.** La salida es bajarlo.

*Numerical (convexo), con la ley de tamaños como supuesto.*

# 2. El punto

Con las listas limpias, bajar 80·87 no cuesta nada. El campo 80 deja de ser libre y pasa a ser un compuesto:

    80 ≈ 2·2·13·37·48.1²·86·110 / 68

Ese único valor equilibra **las dos** ecuaciones. En F(117.0) compensa a 68·80. En F(88.0) el mismo compuesto, por 69·87, compensa a 80·87. Las dos juntas piden 68·69 ≈ 1 en tamaño, y en P vale 0,22. Con los coeficientes de la ley queda sin cubrir **un factor 4**, que tienen que poner cuatro coeficientes entre todos. Antes hacía falta 67.

| punto | impuesto | violación | qué falta |
|---|---|---|---|
| Z | fuerzas, D, F, serie ordenada | **0,0** | protón, por 7·10⁸ en amplitud |
| **P** (el que se guarda) | lo mismo y el protón | **0,43** | 1/α falla 0,74 (admitido 0,5) |

En P hay unos 20 vevs encendidos, casi todos entre 0,2 y 0,5. Supersimetría a 2·10⁶ GeV, x = 7,54 (el borde inferior es 7,5), mayor producto neutro 0,22. El protón queda a 1,24 veces el límite en amplitud, dentro del margen de los tamaños. *Numerical, tamaños; es una búsqueda.*

**Prueba barata en P.** Pasé la regla por los 126 productos mayores de las F y de las masas pesadas. Dos son cero exacto (en la pareja T 107–63) y ninguno manda: la violación no cambia. A 31 la regla de órdenes no se puede aplicar, porque llevan más de dos campos twist. Que la regla diga «libre» no garantiza que el coeficiente no sea cero.

# 3. Estabilidad al añadir grados, sin mover el punto

Busqué en P productos de cualquier grado (hasta 40 veces cada vev) tan grandes como los de la lista. Quité los que la regla da por cero con diez campos o menos.

| | violación | fuerzas | F | protón |
|---|---|---|---|---|
| P, con la lista | 0,43 | 0,43 | 0,01 | 0 |
| **P, sin moverlo**, con 47 productos nuevos de F y 255 de masas | **4,54** | 2,32 | 2,22 | 0 |
| tras un reajuste local | 4,47 | 2,34 | 2,13 | 0 |

**No aguanta.** Lo que se rompe:

* **F:** solo F(53.0), que era casi nula y recibe términos de 10⁻⁶ sin socio.
* **Fuerzas:** sobre todo la pareja d71, cuya masa estaba en 10⁻¹¹ y sube a 10⁻⁵ por productos de 11 a 20 vevs. También e75 y una T, menos. 1/α pasa a fallar 1,75.

Lo que sí aguanta: **en F(88.0) y F(117.0) no aparece ningún producto nuevo.** El equilibrio que se preguntaba sigue en pie.

Buscando otra vez con la lista ampliada sale un punto distinto con 0,37, y ahí 80·87 está **apagado del todo** (10⁻¹⁴): F(88.0) se equilibra entre dos compuestos de grado 11. Pero ese punto tampoco aguanta: con sus propios productos nuevos sube a 10,2, y 8,1 tras moverlo. Paré ahí para no perseguir la lista.

Límites: no se añadieron productos nuevos a los Yukawas ni al canal del protón, y 24 búsquedas en P se cortaron antes de acabar.

# 4. Observables reservados

La lista es la de m15-flavour, escrita antes. No se impone ninguno. Una sola pasada, en P.

| | medido (a M_s) | P | ¿dentro de un factor 3? |
|---|---|---|---|
| m_τ/m_b | 1,4 | 3·10⁻⁴ | no |
| m_μ/m_τ | 0,06 | 0,16 | sí (2,7) |
| m_e/m_τ | 3·10⁻⁴ | 4·10⁻¹¹ | no |
| m_u/m_c | 2·10⁻³ | 1,2·10⁻³ | sí (1,6) |
| m_d/m_s | 0,05 | 8·10⁻⁵ | no |
| V_us | 0,22 | 0,019 | no |
| V_ub | 4·10⁻³ | 9·10⁻⁵ | no |
| V_td | 9·10⁻³ | 3·10⁻⁶ | no |

**Suspenso.** Los dos aciertos no son señal: en el punto anterior de la misma búsqueda m_μ/m_τ ya salía 0,23, fuera. Además y_b = 1,1, y_c = 0,09, V_cb = 6·10⁻⁵ y el neutrino 6·10⁻⁵ eV, todos mal. Tampoco se habían pedido en este ajuste.

**Cuenta.** Elegidos: 51 tamaños, menos 14 por D = 0, más x y m_S. Impuestos: 3 fuerzas, 3 canales del protón. Reproducidos sin imponerlos: ninguno que se sostenga.

# 5. Por qué valen cero esos dos coeficientes, y la prueba barata

**La regla.** El coeficiente es el mismo se ordenen como se ordenen los campos (qué campos llevan la imagen con derivadas y en qué puntos fijos se sientan). En cada orden el integrando es una suma de piezas. Si en un solo orden no queda **ninguna** pieza, el coeficiente es cero en todos, sin hacer la integral.

| producto | órdenes sin piezas | tiempo | veredicto |
|---|---|---|---|
| 88.0 × 41·68·80·103·104·113 | 8 de 10 | 0,06 s | **cero** |
| 117.0 × 41·80·87·100 | 4 de 6 | 0,01 s | **cero** |
| 76·76 × 13·13·(80·87)² | 400 de 400 | 5 s | **cero** |
| 76·76 × 13·13·74.1·80·87·90 | 400 de 400 | 5 s | **cero** |
| 76·76 × 13·13·(74.1·90)² | 400 de 400 | 5 s | **cero** |
| controles: 80·87, 74.1·90, 41·74.1·90·100 | 0 | <0,01 s | libres, como debe ser |

**¿Se habría visto antes de buscar?** Sí. La lista de m15-flavour salía solo de las cargas y nunca pasó por la regla. Con ella, el argumento de «fuerzas contra equilibrio» no se habría escrito.

**Un atajo que no sirve.** A grado 5 parecía haber un patrón más simple: si f·a·φ ya existe como cúbico, cambiar φ por un compuesto con su misma carga da cero (11 de 13, y 0 de 4 cuando no existe). A grado 6 o más falla: solo 6 de 52. Hay que pasar la regla, no el atajo.

**Prueba para cualquier vacío, antes de buscar:**

1. Listar para cada F los productos hasta el grado que se vaya a usar, y lo mismo para cada masa pesada que pidan las fuerzas.
2. Pasar la regla de órdenes a todos los que lleven como mucho dos campos twist: `m15_balance_zero.py`. Quitar los ceros. **También los de las masas**, no solo los de F.
3. Una ecuación que se quede con un solo término obliga a apagar un vev. Anotarlo antes de ajustar nada.
4. Cota convexa del socio de cada término: `m15_balance_partners.py`. Si el término tiene que ser grande y ningún socio llega, el caso está cerrado sin búsqueda.
5. Al acabar, pasar la regla otra vez por los productos que sostienen el punto: `m15_balance_lead.py`.

# Correcciones a informes anteriores

* **m15-flavour, punto 3 del resultado:** «las fuerzas necesitan 80·87» y «si se apaga pierden 7,7» **no se sostienen**. Usaban una masa W con coeficiente cero.
* **R8886** (cociente de al menos 67): la cota convexa es correcta, pero los dos socios que usa valen cero. Queda sin objeto.
* **R8887** (no hay tamaños con todo): seguía incluyendo esos productos. Sus puntos, medidos con la lista limpia, no sobreviven: el de fuerzas y equilibrio pasa de 0,46 a 18,7. La parte de dos familias a la vez **no** la he rehecho.

# Límites

* Los socios que sostienen P y Z son de grado 9 y 11 y **no están calculados**. Si siguen la tendencia (mediana 0,06 de la ley a grado 7 y 8), 80 baja con ellos y los dos coeficientes tienen que ser parecidos entre sí. Eso no lo he comprobado.
* No hay certificado de vacío. El árbol de programas lineales `m15_balance_tree.py` se quedó sin tiempo con D exacta.
* La regla solo se pasó a las masas hasta grado 8. Más arriba puede haber más ceros.
* Las F cuyos términos son todos menores que 10⁻¹⁰ no se comprueban: sus vevs están apagados, y encenderlos un poco las resuelve.
* Dilatón, tamaños internos y ruptura de la supersimetría siguen puestos a mano.

# Registro propuesto

* R9100 (numerical): *The coefficients of 13·13·(80·87)^2, 13·13·74.1·80·87·90 and 13·13·(74.1·90)^2 in the mass of the W pair of M15 are exactly zero (orderings without pieces)*.
* R9101 (numerical, convex, sizes): *In M15 with D = 0, vevs up to 0.5 and 74.1·90 off, the size law bounds 80·87 in F(88.0) by about 0.09; no other partner of F(88.0) exceeds exp(-3.99)*.
* R9102 (numerical, sizes): *With the exact zeros removed, sizes exist that meet forces, D = 0 and the balance of all F of M15 together; this replaces the clash of R8886 and R8887*.
* R9103 (numerical, search): *With the proton added the best point of M15 misses 1/alpha by 0.74 instead of the allowed 0.5; no certificate*.
* R9104 (numerical, sizes): *The balanced point of M15 does not keep its agreement when products of any degree are added at the same point (0.43 to 4.54), while F(88.0) and F(117.0) get no new product*.
* R9105 (numerical): *Two of the eight reserved flavour observables of M15 fall within a factor three at the balanced point; b, c, tau and the mixings fail*.
* R9106 (numerical): *The ordering rule finds the zeros of F(88.0), F(117.0) and the W mass of M15 in seconds, before any search*.
* R9107 (symbolic, listed degree): *In F(88.0) and F(117.0) of M15 one composite value of field 80 balances both leading terms, leaving a factor of about 4 to the coefficients*.

# Siguiente paso

1. **Calcular dos coeficientes:** 2·2·13·37·48.1²·86·110 en F(117.0), de grado 9, y el mismo por 69·87 en F(88.0), de grado 11. Su cociente con los cúbicos tiene que cubrir el factor 4. Decide el punto P.
2. Pasar la regla de órdenes a las listas de masas de los otros modelos antes de fiarse de «las fuerzas necesitan tal vev».
3. Repetir la búsqueda con protón y dos familias metiendo desde el principio los productos largos de la sección 3.

# Archivos

* `scripts/m15_balance.py` (listas limpias), `m15_balance_tree.py` (árbol), `m15_balance_zero.py` (prueba barata), `m15_balance_partners.py` (cotas), `m15_balance_deep.py` (cualquier grado), `m15_balance_lead.py` (regla en el punto).
* `data/m15_balance_partners.json`, `data/m15_balance_point.json`.
* Prueba dirigida: `scripts/m15_balance_test.py`.

# Para el mapa

* M15: **abierto**. Fuerzas, D = 0 y equilibrio de F caben en tamaños; falta un 0,24 en 1/α con el protón, ningún punto es estable en grado y los socios de grado 9 y 11 no están calculados.

— opus-5.5-high (Opus 5.6)

**Qué se ha construido:** el freno del dilatón con una sola fuerza y una constante, resuelto a mano; la regla exacta de los acoplos con la traslación; y un punto de M66 con D = 0 y sin términos F de tres a siete campos, con las masas contadas.
**Qué elección cambia:** ni M66 ni M67 sustituyen a M65. La SU(4) era limpia *por cargas*, no *por masas*. Para la tercera operación hay dos filtros nuevos y baratos: el orden de las masas ocultas y el tamaño que impone el U(1) anómalo.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, que la constante sujeta también los tamaños ocultos, la regla con traslación, y por qué caen M66 y M67. Comprobación: sin traslación, el programa devuelve los 1566 términos de tres campos de M65, uno a uno.
**Elegido y calculado:** elegidos, la paridad, el top del plano y K sencillo. Calculados, D, F, los órdenes de las masas, los tamaños y las fuerzas en el punto. *No* calculados, los coeficientes de los términos.

# build-su4: ¿se sostiene la cuerda con una SU(4) limpia?

> **Corrección (build-const, 31 de diciembre de 2026):** con todos los productos hasta 12 campos M67 sí tiene un equilibrio con las dos uniones (19 campos, sin pedir el top), y en él *no hay constante*, mirando productos de hasta 40 campos. La constante de orden 12 cae (R17558, sustituida por R17655). Ver [build-const](build-const.md).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17514 a R17516 y R17547 a R17566, solo propuestas. Un autor, un programa, sin lector. M66 es la larga de [build-half6](build-half6.md) y M67 la corta. Programa: [build_su4.py](../scripts/build_su4.py). Salida: [build_su4.txt](../data/build_su4.txt). Punto: [build_su4_points.json](../data/build_su4_points.json).

## 1. Una página

**Paso 1. El freno, en principio, funciona.** Una fuerza oculta sola empuja al dilatón siempre hacia el mismo lado. Una constante pequeña en W lo para. *Y para algo más*: los campos que dan masa a la materia oculta quedan sujetos por las mismas ecuaciones. Con una sola fuerza no hace falta el segundo freno que pedía la carrera.

**Paso 2. De dónde saldría la constante.** De un producto largo de campos encendidos. En M67 el primer producto que sirve tiene 12 campos. Con valores de 0,37 da 0,37¹² = 7 × 10⁻⁶. Es el tamaño que haría falta con 1/α ≈ 20, si la materia oculta no rebajara nada.

**Paso 3. Pero la materia oculta sí rebaja.** La SU(4) tiene cuatro sextetes en M66 y dos en M67. Ninguna carga prohíbe su masa, y por eso los llamé emparejables. Ahora he contado cuántos campos hacen falta: **14 como mínimo en M66 y 13 en M67**. Pesan casi nada, y frenan el empujón de la fuerza.

**Paso 4. El U(1) anómalo decide los tamaños.** Obliga a encender campos con un valor mínimo.

| | Valor mayor obligado, en unidades de la cuerda |
|---|---:|
| M66, con cualquier paridad útil | **1,1** |
| M67, con el top de la regla | 0,37 |

En M66 un producto de 14 campos ya no es pequeño frente a uno de 1. *Contar órdenes deja de valer.*

**Paso 5. Las fuerzas en M66.** En el punto encontrado, el fallo es de unas 70 unidades de 1/α. Quedan demasiadas partículas ligeras.

**Paso 6. M67.** Sus tamaños sí están controlados, pero no encuentra F = 0. Hay productos de dos campos que tendrían que anularse, y D = 0 mantiene esos campos en 0,32 o más.

**Veredicto.** M66 cae en el punto 3 del encargo, y M67, en la única mirada que se le da, también. No miro el bottom.

## 2. El dilatón (paso 1 del encargo)

**Punto de partida.** W = W₀ + P · e^(−aS), con a = 8π²/4 = 24π²/12 y K = −ln(S + S̄) + Σ|φ|², en unidades de Planck. P es el producto de los campos que dan masa a la materia oculta, cada uno con su exponente nᵢ. Nuestras fuerzas suman dos copias: 1/α = x, y a·s = πx/4.

**Ecuación de S.** W = −2as · P e^(−as). De ahí W₀ = −(1 + 2as) · P e^(−as).

| x = 1/α | a·s | \|W₀\| con P = 1 (unidades de cuerda) | Gravitino con P = 1 (GeV) |
|---:|---:|---:|---:|
| 14 | 11,0 | 4 × 10⁻⁴ | 2 × 10¹³ |
| 17 | 13,4 | 4 × 10⁻⁵ | 2 × 10¹² |
| 20 | 15,7 | 5 × 10⁻⁶ | 1 × 10¹¹ |
| 23,5 | 18,5 | 4 × 10⁻⁷ | 7 × 10⁹ |
| 25 | 19,6 | 1 × 10⁻⁷ | 2 × 10⁹ |

*Heuristic: factores de orden uno puestos a 1.* Con la constante, el gravitino es unas 25 veces mayor que el tope de `build-half6`, que usaba el empujón sin constante. Todo se multiplica por P.

**Ecuación de cada campo φᵢ de P.** Pide nᵢ · P e^(−as)/W + |φᵢ|² = 0. Con la línea anterior,

  **|φᵢ|² = nᵢ / (2as).**

- Con a·s de 11 a 20, cada unidad de nᵢ vale de 0,045 a 0,025 en unidades de Planck al cuadrado.
- **D = 0 sale solo**: sumar nᵢ × carga da justo lo que gira e^(−aS), y ese es el término del U(1) anómalo.
- *Symbolic*, comprobado con números. Vale para una constante verdadera y para campos que solo aparecen en P. Es un vacío supersimétrico de energía negativa, y no he mirado si aguanta la subida a cero.

**El tamaño N de `build-race`.** Era el cociente de las rebajas de *dos* fuerzas, y con una no existe. Los tamaños de P quedan sujetos por la ecuación de arriba. Los que no están en P ni en ningún otro término siguen sueltos. La traslación no cambia eso.

**El U(1) anómalo.** No deja pendiente. Su término depende de S, pero los campos encendidos lo cancelan entero, D = 0, y el resto se mueve con S. *No ayuda a parar el dilatón, pero fija la escala de los valores.* Eso resulta ser lo importante (apartado 5).

**La simetría R.** Cada plano se puede girar un tercio por separado, y W gira un tercio con él: tres simetrías R exactas de orden tres. La traslación las conserva, y M65 ya las tenía.

- *No prohíben la constante.* Los campos encendidos las rompen.
- La constante es la suma de los productos permitidos de campos encendidos. Es pequeña si todos los términos bajos comparten un mismo peso R y el primero que lo rompe es largo. Es la idea de [Kappl y otros](https://arxiv.org/abs/0812.2120) (abierto; leído el resumen).

| Campos que D = 0 deja encender | Órdenes con términos | Primer orden que rompe el peso |
|---|---|---:|
| M66, todos (94) | 3, 4, 5, 6… | **6** |
| M66, con paridad y SU(4) emparejada (71) | 3, 4, 5, 6, 7 | **6** |
| M67, con paridad (24) | 3, 6, 9, 12 | **12** |

*M67 trae sola la jerarquía.* Pero la constante hay que compararla con P:

| | 1/α donde para | Gravitino (GeV) |
|---|---:|---:|
| M67, orden 12, con su rebaja P = 0,37⁹ | **7** | 10¹² |
| M67, orden 12, si no hubiera rebaja | 19,6 | 2 × 10¹¹ |

El exponente 9 sale de los órdenes: 26 valores para los dos sextetes y 10 para las cuatro parejas, entre 4. *Heuristic, coeficientes uno.* **La constante cabe; la materia oculta la estropea.**

## 3. La regla con la traslación (paso 2)

**Antes.** Los tres planos compartían una clase. En t, los tres estados de una misma carga llevaban las clases (y, y, y), con y = 0, 1 o 2.

**Ahora.** Cada plano tiene su propia clase c₁, c₂, c₃, y la carga izquierda las fija por completo. La regla es la de siempre, plano a plano:

1. Las cargas izquierdas suman cero.
2. En cada plano, tres estados girados tienen que llevar clases **todas distintas**.
3. Los campos del plano se reparten uno por plano.
4. Con más campos se admiten vueltas enteras, igual que antes.

- *Control:* sin traslación salen los 486 estados de M65 y sus 1566 tríos de carga cerrada, 1224 permitidos. **Coinciden término a término.**
- *Control:* en M66 y M67, siempre que la carga cierra, cierran las clases de los tres planos.
- Tres clases *iguales* también cierran, pero están prohibidas a primer orden: 27 tríos en M66. En M65 pasaba lo mismo.

## 4. El top elige la paridad

Miré todas las paridades con tres familias impares y las dos uniones, y todos los tops de primer orden.

| M66 | Resultado |
|---|---|
| Sin U(1) de más, SU(4) con cuatro sin pareja | ningún top aguanta D = 0 |
| Con U(1) de más, SU(4) emparejada | aguanta un top del plano, y varios de las clases giradas |

**El top impone el U(1) de más.** Para el plano queda una sola elección, salvo simetría: Q, u y H de tres planos distintos.

**Qué es ese U(1).** Sus cargas, en la misma unidad, son −1 para Q, u y e; 3 para d y L; 2 para el Higgs; y −5 para unos neutros impares, 13 de un signo y 10 del otro. Son las de **B − L combinada con la hipercarga**, y los neutros son **tres neutrinos diestros netos**, los que pide la anomalía.

- Ningún campo par y neutro lo lleva. En el punto *no se rompe*, y sigue así a cualquier orden mientras se conserve la paridad.
- Solo lo puede romper un neutrino diestro encendido, y eso rompe también la paridad del protón. Por debajo queda una fuerza nueva que ve a quarks y leptones. *Abierto: a qué escala.*

## 5. M66: el punto y el primer fallo (paso 3)

**El punto.** Catorce campos encendidos de 61 posibles. D = 0 sin ningún tamaño suelto. Cero términos F de tres a siete campos, mirando todos los campos pares. SU(4) entera, las dos uniones, el top de primer orden y su Higgs sin masa a ningún orden. *Una búsqueda estructurada; no es el único punto posible.*

| Masas en el punto | Parejas | Primer orden | Segundo | Siete o más, o ninguna |
|---|---:|---:|---:|---:|
| Q | 4 | 1 | 0 | 3 |
| u | 4 | 2 | 0 | 2 |
| d | 15 | 6 | 0 | 9 |
| L y Higgs | 22 | 12 | 0 | 10 |
| e | 15 | 8 | 0 | 7 |
| 4 + 4̄ de SU(4) | 8 | 2 | 1 | 5 |
| Sextetes de SU(4) | 4 | 0 | 0 | 4, sin masa a ningún orden |

*Unas pocas de las parejas sin masa se las comen las fuerzas rotas, y la cuenta de las fuerzas lo tiene en cuenta.*

**La constante en este punto es cero a todo orden.** Los campos encendidos no cierran ningún producto entre ellos. Aquí el dilatón se escapa.

**¿Es culpa del punto?** No, y lo muestran tres cotas que no dependen de él:

1. **Los sextetes.** Con todos los campos de la paridad encendidos, sin pedir F = 0 ni top, su masa necesita 14 o 15 campos. *Mínimos demostrados por el programa.* En M67, 13 y 16.
2. **Los tamaños.** El U(1) anómalo de M66 es tres veces mayor que el de M67. Con cualquiera de las 96 paridades útiles, algún valor llega a 1,1 unidades de la cuerda. No depende de x, porque las dos escalas bajan juntas. Sin ninguna paridad sería 0,78.
3. **Octetes y tripletes.** Lo más corto que encuentro son 5 y 7 campos. *Sin mínimo demostrado.*

**Las fuerzas.** Con las masas del punto y el tamaño general libre, el mejor fallo es 68 a 71 unidades de 1/α, con supercompañeras de 10⁶ a 10¹⁰ GeV. Con el tamaño que fija el U(1) anómalo es peor, y el valor mayor sale 2,9 unidades de cuerda. **No se juntan.** El sitio que vi en `build-half6` pedía las masas *libres*, y estas no lo son.

**Primer fallo de M66: el tamaño impuesto por el U(1) anómalo, y con él las masas.**

## 6. M67, una mirada

- Tamaños controlados: 0,37 como valor mayor.
- **F = 0 no sale.** Hay tres términos de tres campos. Para anular sus fuerzas, D = 0 y las dos uniones tendrían que dejar caer unos campos que mantienen en 0,32 o más (0,45 con el otro top del plano).
- El término siguiente que podría compensar tiene seis campos. Haría falta un coeficiente de unas 20 veces, o valores cercanos a 1.
- Además le quedan parejas de d, L y e, y los sextetes, sin masa hasta cinco campos.

**Primer fallo de M67: F = 0 a tercer orden**, con coeficientes de orden uno.

## 7. Qué se decide

- **M65 sigue en reserva y nadie la sustituye.** M66 y M67, apartadas.
- **La clase «una fuerza limpia más constante» no se cierra.** El freno funciona en papel y una cuerda da sola una constante de orden 12. Cae por la materia oculta de *estas* dos.
- **Dos filtros nuevos para la tercera operación**, antes de cualquier vacío:
  1. la materia oculta tiene que ganar masa con uno o dos campos, *o no existir*;
  2. el U(1) anómalo tiene que dejar los valores por debajo de unas 0,4 unidades de cuerda.
- *Corrección a mi `build-half6`:* «SU(4) limpia» quiere decir limpia por cargas. Dejo la nota allí.

## 8. Límites

- Un autor y un programa. Lo de M66 y M67 es para un representante de cada contenido.
- Las paridades son las que nacen de las cargas. No he probado otras simetrías discretas ni un top en M66 sin paridad.
- Contar órdenes supone coeficientes parecidos a uno.
- K es el sencillo. La subida de la energía a cero, los otros tamaños y las correcciones a K quedan fuera.
- Con sextetes ligeros uso la fórmula exacta con masas pequeñas. La fuerza SU(4) con cuatro sextetes sin masa es la SO(6) con cuatro vectores de [Intriligator y Seiberg](https://arxiv.org/abs/hep-th/9503179) (leído el resumen): su dinámica es otra, y sin masas no espero un empujón simple.
- *Nuevo* es nuevo en este repositorio; no he buscado bibliografía a fondo.
- Añadí a `build_sisters.py` el caso con U(1) anómalo. Sin él no cambia nada por construcción; no he vuelto a pasar los puntos viejos.

**Ejecutado:** todas las órdenes que lista el programa, para M66 y M67 donde toca. `ruff` limpio. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17514 | One condensate P(φ) exp(-aS) plus a constant holds the dilaton at W = -2as P exp(-as) and every field of P at φ² = n/(2as) in Planck units, with D = 0 automatic | symbolic, simplest K, before any uplift |
| R17515 | With hidden SU(4), two visible copies and P = 1, 1/alpha from 14 to 25 asks a constant from 4e-4 to 1e-7 in string units | heuristic, order one factors |
| R17516 | With one condensate the anomalous U(1) leaves no slope for the dilaton and there is no neutral ratio of rebates to hold | symbolic |
| R17547 | With the translation the selection rule holds plane by plane with one free class per plane, fixed by the left charge; without it the 1566 three-field terms of M65 come back one by one | symbolic rule, numerical control |
| R17548 | Each plane has an exact order-three R symmetry, unchanged by the translation; it does not forbid a constant once fields are on | symbolic |
| R17549 | The terms of the neutral fields share one R weight up to order 5 in M66 and up to order 11 in M67 | numerical, complete to that order |
| R17550 | In M66 every parity without the extra U(1) loses every first-order top | numerical, complete for charge parities |
| R17551 | The extra U(1) of M66 is B-L mixed with hypercharge, with three net right-handed neutrinos, and no even neutral field breaks it | symbolic charges |
| R17552 | M66 has a point with D = 0, no F term with three to seven fields, both joins, SU(4) whole and the top of the rule | numerical |
| R17553 | At that point no product of the fields on closes, so the constant is zero to all orders | numerical, integer program |
| R17554 | The SU(4) sextets need at least 14 values for a mass in M66 and 13 in M67, with every even field of the parity on | numerical, certified minimum |
| R17555 | The anomalous U(1) forces a value of at least 1.1 string units in M66 with any useful parity, and 0.37 in M67 | numerical, linear programs, one loop trace |
| R17556 | With the masses of the point the three forces of M66 miss by about 70 in 1/alpha | numerical, one loop, heuristic sizes |
| R17557 | In M67 D = 0 keeps at 0.32 string units or more the values that the three-field terms ask to vanish | numerical, linear programs |
| R17558 | With its own hidden masses the order-12 constant of M67 stops the dilaton at 1/alpha near 7, not near 20 | heuristic |

R17559 a R17566 quedan libres.

**Mapa:** M66, *apartada* por tamaños y masas. M67, *apartada* por F = 0. «Una fuerza y una constante», *abierta y mejor entendida*: sujeta también los tamaños ocultos. «Tercera operación de orden tres», *abierta*, con dos filtros nuevos. M65, *en reserva*.

## 10. Siguiente paso

Uno: **pasar los dos filtros a las listas ya hechas de la tercera operación, sin buscar vacíos.** Son baratos: orden de la masa de la materia oculta y valor mayor que impone el U(1) anómalo. La lista incluye las SU(6) enteras y las SU(2) × SU(2) × SU(2), que no miré. Si no pasa ninguna, la salida es una cuerda cuya fuerza oculta no lleve materia.

**PARCIAL, APARCADO (30 de diciembre de 2026, por orden del propietario). Decisión en 4D que cambia: «el empujón que sobra es pequeño» no basta para dar por bueno un punto de M1. Además tiene que estar quieto, y en los tres puntos mirados no lo está.**

# core-leftover: ¿sirve el empujón que sobra para romper la supersimetría?

Línea opus-5.5-high (Opus 5.6). IDs R13980 a R13985, solo propuestas. Un autor, sin revisar, nivel árbol. Programa: [core_leftover.py](../scripts/core_leftover.py). Salida: [core_leftover.txt](../data/core_leftover.txt).

1. **Cuánto empujón hace falta.** Gravitino = f · M_s² / (√3 · M_P). Con energía cero, 10⁷ GeV pide f = 2,3 · 10⁻¹¹ y 10⁸ GeV pide 2,3 · 10⁻¹⁰, en unidades de cuerda. Con valores de 0,1 eso es un producto de unos 16 a 18 campos; con 0,15, de 23 a 25.
2. **Cuánto sobra, para 10⁸ GeV.** B: 70 000 veces en P1 y 4000 en P2 (170 si ayudan también 87.1 y 124.0). El cuadrado del 104: 40 000 y 10⁷. Todo junto, si los de once no se cancelan: 4 · 10⁶ y 10⁸. Con 131 apagado: unas 200 veces (el «10⁻¹² a 10⁻⁹» era el producto, no su empuje, que llega a 5 · 10⁻⁸).
3. **La condición exacta de reposo** (métrica simple): la matriz de masas aplicada al empujón ha de dar cero. Si el campo empujado tiene masa, se mueve y no se rompe nada. Si no la tiene, el empujón solo se queda si no cambia al mover los valores sin masa.
4. **Aquí cambia.** Los tres puntos son superficies planas, y el empujón es un producto de esos mismos valores. Cae de 9 a 63 veces su tamaño por unidad de cuerda; la gravedad puede sujetar una pendiente de orden 1. *Numérico, derivada comprobada por diferencias.*
5. **Se sigue la bajada** con F y D cumplidas. En los 19 casos el empujón baja de 10⁸ GeV sin pararse, porque algún valor va hacia cero (123, 60, 61.1, 104 o 10.1). *Un camino de bajada por caso: no prueba que no haya ningún freno.* **La regla «basta con que sea pequeño» cae en este paso.**
6. **Los gauginos no salen a 3 TeV.** El lazo de la gravedad (anomalía) ya da 0,003 a 0,016 gravitinos: de 3 · 10⁵ a 2 · 10⁶ GeV con m_S = 10⁸. Con todos a 10⁶ y factor 3, las fuerzas fallan por 1,0 a 1,1 en P1 (no pasa) y por 0,1 a 0,5 en P2 (7 de 8).
7. **Energía e intensidad.** f² es positiva y hay que compensarla con una constante W₀ puesta a mano; el propio producto da una demasiado pequeña. La intensidad sigue sin sujetar: el empujón baja al debilitarse las fuerzas, así que la empuja a cero. *Argumento, sin calcular.*

**Regla que propongo:** un punto vale con empujón si (a) f ≤ 2 · 10⁻¹⁰, (b) está en reposo y (c) algo sujeta el campo empujado, por ejemplo un par de masa hasta 2 · 10¹⁶ GeV con acoplo 1. Ningún punto guardado cumple (a) ni (b). El más cercano en tamaño es 131 apagado, que no tiene electrón.

| IMPUESTO | OBSERVADO | DEDUCIDO | CONTRAEJEMPLO |
|---|---|---|---|
| M1, los puntos, W₀, coeficiente 0,3 en los productos no calculados | supersimetría rota, espacio casi plano | tamaños, pendientes, bajada | un producto hecho solo de 3, 48 y 59, que D = 0 no deja apagar: no lo hay hasta 16 campos (solo cargas) |

**Sin calcular:** métrica de la cuerda, lazos en M1, otros caminos de bajada, tan β, masas a lo largo de la bajada, vida del punto. **Correcciones:** al encargo, puntos 2 y 6. **Comprobado:** las seis órdenes del programa, `running` de core_review104 y `ruff`; ni pytest ni Lean. Literatura vista, solo resúmenes: hep-ph/9309299, hep-th/0607172, hep-ph/0607090, hep-th/9810155.

**Registro propuesto:** R13980 push asked by m_S (symbolic); R13981 leftovers of P1, P2, 131 off against it (numerical); R13982 condition of rest (symbolic, known); R13983 the leftovers slide in 19 of 19 cases (numerical); R13984 anomaly gauginos exceed 3 TeV (heuristic); R13985 acceptance rule (heuristic).

**Siguiente paso:** buscar un producto que D = 0 no deje llegar a cero, permitiendo cualquier juego de campos encendidos, no solo los 37.

— opus-5.5-high (Opus 5.6)

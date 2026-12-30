# core-review12: mi derivación, escrita antes de leer las pruebas del autor

Solo había leído el título y las hipótesis registradas de R14441 y el resumen de core-local (LEAD, parte 198).
No había abierto `core-mattercost.md` ni `core-local.md`.

## A. R14441 con el lado izquierdo girado

**Qué hay que probar.** D = 4, campos interiores libres. En cada operación, los tres giros derechos t₁, t₂, t₃ suman un entero.
Entonces la parte derecha de un fermión sin masa con mano paga 1/8 (su espín) + 1/24 (su carga común) = 1/6.

1. **El lado derecho de un fermión sin masa.** En la clase de una operación g, cada plano tiene coste de vacío cero (bosón y fermión giran igual).
   Sin masa quiere decir: sin osciladores y sin momento derecho. Solo quedan las cargas de los fermiones.
   Plano girado t (0 < t < 1): una sola carga, r = t − 1/2. Plano quieto: r = +1/2 o −1/2.
   **Aquí el lado izquierdo no entra.** El momento derecho cero se exige gire o no la izquierda.
2. **La carga común** es q = r₁ + r₂ + r₃, y su coste es q²/6.
   - Tres planos girados: la suma de los t es 1 o 2, y q = −1/2 o +1/2.
   - Dos girados: sus t suman 1, sus r suman 0, y q = ±1/2.
   - Uno girado: imposible, la suma no sería entera.
   - Ninguno girado (clase sin giro derecho, aunque la izquierda sí gire): q = ±1/2 o ±3/2.
   Con q = ±1/2 se paga (1/4)/6 = 1/24. Con q = ±3/2, (9/4)/6 = 3/8, y 1/8 + 3/8 = 1/2.
3. **Los que pagan 1/2 no tienen mano neta.** Solo salen en clases sin giro derecho. Son dos estados derechos, (+; +++) y (−; −−−).
   Una operación h les da fases exp(± iπ (t₁ + t₂ + t₃)) por un signo común. La suma es un entero n, y exp(iπn) = exp(−iπn).
   Las dos fases son iguales. Las demás fases (momento izquierdo, puntos fijos, torsión) son las mismas para los dos, porque no tocan estos fermiones.
   Luego los dos se unen al **mismo** espacio izquierdo R de la clase g.
   La clase de g⁻¹ contiene las antipartículas: (−; −−−) y (+; +++), las dos con R conjugado.
   En total, la mano + lleva R más R conjugado. Es su propio conjugado: mano neta cero.
4. **Dónde entraría el giro izquierdo.** Solo en R. Cambia qué R sale (el giro mezcla momentos izquierdos, sube el orden, añade fases), no que las dos manos reciban el mismo.
   Tampoco cambia que g⁻¹ dé el conjugado: eso es CPT. El paso no usa que la izquierda esté quieta.

**Segunda ruta, si hay supersimetría en el espacio (M1).** El fermión de un multiplete con mano tiene carga derecha 1 − 3/2 = −1/2 o su opuesta. Eso vale con cualquier lado izquierdo y hasta con interior no libre.
Los de ±3/2 son los compañeros de las fuerzas, que son su propio conjugado.

**Hipótesis que hay que escribir.** (a) Los signos tienen que ser los mismos para todas las operaciones; «signos adecuados en cada una» es más débil sobre el papel.
Un programa corto mira grupos de dos generadores que conmutan, órdenes 2, 3, 4, 6, 8 y 12, con cada giro compatible con una red: en ninguno falla. (b) Los planos derechos son comunes a todas las operaciones.
(c) «Con mano» se lee como mano neta: no se dice de cada partícula suelta. (d) 1/24 es coste de la carga común; el 1/3 restante hasta 1/2 está en las otras dos cargas derechas.

## B. core-local

**Pregunta.** ¿«El gravitón se emite en un punto» ya dice que el espín propio es una corriente local?

1. **Qué se supone.** Superficie local; espacio plano (los X libres son un factor); el gravitón es un estado. A cada estado le toca un operador local, V(k), de pesos (1,1). La emisión en un punto **no es una hipótesis más**: es la correspondencia estado-operador.
2. **Se desarrolla en k.** V = ε(∂X)(∂̄X)(1 + ikX) + k_ρ ε_μν [S^ρμ(z) ∂̄X^ν + ∂X^μ S̄^ρν(z̄) + T^ρμν] + ...
   S tiene pesos (1,0), S̄ (0,1), T es un operador interior de pesos (1,1). Son locales porque V lo es. Hasta aquí es una herencia trivial: local entra, local sale.
3. **Lo que no es trivial:** que la carga de S + S̄ sea **todo** el espín propio, en **todos** los estados. No está en la premisa. Sale del teorema del gravitón blando de orden siguiente: el residuo en 1/(p·k) tiene que ser ε p k J con J el giro total. T no lleva p, así que su residuo debe anularse.
   Por eso no es circular. La entrada nueva es: amplitudes invariantes bajo giros y empujes, y gravitón que se acopla a todo por igual.
4. **Reparto por lados.** El gravitón fija solo S + S̄. El reparto viene de los pesos (1,0) y (0,1), que en una teoría compacta, unitaria y con un solo vacío dan conservación por separado. El gravitón no lo da.
5. **Empujes.** En el cono de luz el vértice es un punto solo si k⁺ = 0. El empuje interesante, J^{i−}, entra multiplicado por k⁺ (o por ε⁺, que es cero). Luego **no se ve**. Con k⁺ distinto de cero la cuerda se parte en dos trozos de longitud finita y ya no hay emisión en un punto.
   Así que la mitad que falta es una mitad distinta, no la misma frase otra vez.
   Además, el espectro solo no la da: si K es un empuje, U K U⁻¹ también lo es para cualquier U que respete masas y giros, y U puede no ser local.
   En la descripción covariante sí salen todas las componentes S^μν a la vez, pero el interior tiene normas negativas y hace falta la simetría de superficie que las quita.

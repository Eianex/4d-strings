# Dos modelos con el protón protegido y fuerzas posibles: ¿aguantan el resto?

`opus-5.5-high`, tarea protected-two, 2026-12-24. En curso. IDs R6990 a R6999, solo propuestas.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** ADE85C047396 y B8CDD4279DA2 de `data/a2cubed_wide.json` @ 294ba129, con la torsión de esa lista. «Vev» es el valor de un campo en el vacío; «conjunto», los campos neutros encendidos; m_S, la masa de las
supercompañeras; H_u y H_d, los dos Higgs; μ, su término de masa. «Exacto» quiere decir aritmética entera o racional.

El orden es el de la tarea. Un modelo cae en el primer punto que falle con claridad, y se dice sobre qué conjuntos vale el fallo.

1. **Espectro y simetría.**
   - (a) Las cargas de todos los fermiones zurdos coinciden entre el motor de a2cubed-check (el que usan los filtros) y `a2cubed_engine.py` (otra álgebra para las parejas de giros y la torsión). Comparten retículo, desplazamientos y programa de comparación.
     Las etiquetas que usan las reglas (sector, 6 r_B, P_R) se comparan entre `a2cubed_rank_fields.py` y `a2cubed_rules.py`. Si no coinciden, se para.
   - (b) Para cada carácter de orden 3 de grado A o B con punto plano exacto: grupo entero que dejan los vevs, carga de W, cargas de los campos ligeros y a qué fila de la tabla de #857 (17:47 UTC) corresponde.
     *Pasa* si prohíbe udd, QQQL y uude, W es neutro (si W lleva carga es una simetría R, que rompe la masa del gravitino: se anota y no cuenta como exacta), las sumas de anomalía de color y débil son iguales módulo 3, y solo queda el Modelo Estándar.
   - (c) **Neutrinos y mezclas.** Si obliga a que los tres neutrinos ligeros tengan masa exactamente cero, o separa a una familia de quarks o de leptones de las otras a todo orden, ese carácter cae: contradice medidas.
     Que obligue a tener singletes N con masa Dirac se anota, con el orden más bajo de L H_u N, pero no elimina.
2. **Un solo conjunto** que conserve la simetría y sea D = 0 exacto con Fayet–Iliopoulos, con todo a la vez:
   - un H_u con acoplo cúbico Q uᶜ H_u y una sola familia pesada con él;
   - μ de ese H_u prohibido a todo orden (vector entero con y·q ≥ 0 en los vevs y > 0 en H_u L para todo L que la simetría no prohíba ya);
   - todos los pares extra con masa (términos reales, todas las reglas, hasta seis vevs);
   - matrices up, down y leptones de rango 3, con H_d separado de los leptones por su carga conservada.
   Primero la obstrucción del contenido 5: H_u protegido junto con up de rango 3. *Imposible* solo si un programa entero termina en «imposible» sobre todos los conjuntos invariantes, y se dice qué supone (un vector, H_u y H_d componentes puras o mezclas).
   Cortado por tiempo es «abierto».
3. **Fuerzas**, un lazo, k = (2, 2, 10/3), sin umbrales de cuerda, en un conjunto del punto 2. Masas naturales: 1/√α′ = 1,22·10¹⁸ GeV·g_st por producto de vevs, unificación en 5,27·10¹⁷ GeV·g_st, escalares de un par nunca por debajo de m_S.
   *Encaja* con un fallo ≤ 0,5 en 1/α. Se da el fallo natural y el menor número de copias con masa elegida, para m_S = 10³, 10⁶, 10⁹ y 10¹² GeV. *Pasa* con cuatro o menos.
4. **Dimensión 6**: ningún triplete de color ligero acopla a la vez a los dos lados, o lo prohíbe la simetría. Bottom y tau por el orden más bajo: se ordena, no elimina, salvo que el top no sea el más pesado.
5. **F = 0**: se minimiza V con todos los campos que la simetría permite, coeficientes genéricos, como en a2cubed-28-susybreak. *Pasa* si V baja a cero con el Modelo Estándar solo y los puntos 2 a 4 siguen valiendo.

**Veredicto.** «Aguanta» si pasa 1 a 3 en el mismo conjunto; «rival serio» si además pasa 4 y 5. Un «no» vale solo para los caracteres y conjuntos que cubra el cálculo.
**Fuera:** dos lazos, umbrales de cuerda, tamaños exactos de los acoplos, dilatón. La rama a2cubed-filters mira estos dos modelos con otro código; no repito su tabla.

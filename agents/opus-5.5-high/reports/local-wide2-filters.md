# Los 25 modelos de wide-2 por los mismos filtros que los demás

`opus-5.5-high`, tarea wide2-filters, 2026-12-24. En curso. IDs R7310 a R7319, solo propuestas.

# Criterio de aceptación, escrito antes de calcular

«Vev» es el valor de un campo en el vacío; «orden k», un término con k vevs; «copia elegida», un par extra cuya masa se pone a mano; m_S, la masa de las supercompañeras; μ, el término de masa de los dos Higgs; x = 1/α de la cuerda.

**Entrada.** Los 25 modelos de `data/wide2.json` (`local-wide-2` @ 875d2707), cada uno con su orden y torsión publicados. Su espectro ya tiene dos motores (`local-wide-check-all` @ c2567065) y no se repite. Si wide-2 publica otra lista mientras trabajo, va después de los 25 y se cuenta aparte.
Lo que se diga vale para esa torsión.

0. **Control, primero.** B8CDD4279DA2 (lista a) y 551D40AD725A (lista b, con octete) con el programa de abajo tienen que dar su línea de `a2cubed_filters_all.json` sin una sola diferencia, salvo el tiempo de cálculo. Si no, no se sigue.
1. **Filtros: los de `a2cubed-filters-91` @ 34390695, sin cambiar ni una línea** (`a2cubed_filters_all.py`; esa versión ya cuenta los dos estados de peso cero del octete). Solo cambia la lista de entrada. En resumen:
   - *Fuerzas*, un lazo, k = (2, 2, 10/3), sin umbrales: pasa con fallo ≤ 0,5 para alguna m_S ≥ 1 TeV. Con Z₃ protectora, color ≥ 2,5 TeV; con paridad sola, d y u ≥ 10¹⁶ GeV. Copias elegidas a m_S = 3 TeV.
   - *Top*: Q u H_u cúbico con todas las reglas (momento derecho incluido), H_u de rango 1 y las fases de los campos ligeros. *Bottom*: se apunta, no elimina.
   - *Simetría*: todos los caracteres de orden 2 y 3 con W neutro, iguales para las tres familias, con masa permitida para todos los pares, Yukawas y μ. Z₃ exacta: trialidad bariónica, o B + L − 2Y con recuento neto positivo de N. Paridad: prohíbe udd, QLd, LLe y L H_u.
   - *D = 0* con todos los generadores ocultos y el grupo extra roto del todo. Un «sí» con una componente por multiplete es prueba; un «no» es una búsqueda.
   - **(a)** = Z₃ exacta, top, fuerzas y D = 0 en el mismo carácter. **(b)** = sin (a), pero paridad con lo mismo.
   77AC66683805 y 34D17760649D deberían quedarse sin top (R7175): sirve de control.
2. **Repetidos.** Se compara la firma de cada uno con las 169 entradas anteriores y con los otros 24.
3. **Mejor que lo conocido.** Referencias: 28 (b, 2 copias, 26 pares), 37 (a, 2, 26), B565D9970A05 (b, 2, 15) y 9096D4D703C8 (a, 2, 17).
   *Mejor sobre el papel* que una referencia: misma clase o mejor (a antes que b), copias elegidas ≤, sin necesitar vector ligero si la referencia no lo necesita, pares ≤, y algo de eso estricto.
   *Mejor* a secas: además, las cotas del punto 5 no encuentran ningún defecto que valga para todo conjunto.
4. **Grupos ocultos**, para F496932F3E68 en todo caso, y para todo (a) y todo (b) con 3 copias o menos.
   - Grupo, niveles, materia y b de cada factor. Para cada carácter bueno (clases, si hay simetrías ocultas): ¿qué factores pueden quedar sin romper con un punto D = 0 que respete la simetría y deje solo el Modelo Estándar más esos factores? ¿Queda materia con carga del Modelo Estándar en ellos?
   - *Hay carrera* si quedan dos factores a la vez, los dos condensan (sin materia, o con materia neutra que las cargas permiten hacer masiva) y sus exponentes 1/b son distintos.
   - *Fija el acoplo* si además hay mínimo con D_S W = 0 y sin constante W₀ para x en la ventana de fuerzas del modelo, con prefactores que las órdenes de masa permitan. Kähler −ln(S + S̄), sin correcciones. Se da m₃/₂.
   - Sin simetría protectora se da también el resultado, como dato.
5. **Cotas para todo conjunto**, para los supervivientes: todo (a) y todo (b) con 3 copias o menos, en el orden de la lista. Se encienden **todos** los campos neutros que la simetría deja invariantes, con todas las reglas de selección, coeficientes genéricos y hasta seis vevs; hasta ocho solo para lo que quede sin masa.
   - pares sin masa en todo conjunto (se descuentan los que se comen los vectores rotos);
   - rango posible de las matrices up, down y leptones, con el H_u del top cúbico; primer orden de μ de ese H_u;
   - F = 0: condición necesaria «ninguna ecuación F con un solo término encendido», W hasta grado 6, junto con las masas. «Imposible» solo si la búsqueda termina;
   - intercambio de tripletes: si la simetría permite que un par d acople a la vez a QQ (o u e) y a QL (o u d).
   *Descartado* solo con un fallo que valga para todo conjunto de la simetría, y se dice hasta qué orden.
6. **Orden de la lista**, como `a2cubed_filters_all_ranked.txt`: (a) antes que (b); dentro, sin vector ligero antes que con él, copias elegidas, pares.

**No se hace:** buscar modelos, andar por F = D = 0, otras torsiones, dos lazos, trabajo nuevo en contenidos de listas anteriores. Un «no» limpio con su alcance es un resultado.
**Memoria:** un proceso, menos de 120 MB con Unity abierto; corte propio a 200 MB.

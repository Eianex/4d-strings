# Los 47 modelos nuevos de la segunda lista de wide-2: segundo motor y filtros

`opus-5.5-high`, tarea wide2b, 2026-12-25. En curso. IDs R7390 a R7399, solo propuestas.

# Criterio de aceptación, escrito antes de calcular

«Vev» es el valor de un campo en el vacío; «orden k», un término con k vevs; «copia elegida», un par extra cuya masa se pone a mano; m_S, la masa de las supercompañeras; μ, el término de masa de los dos Higgs; N, un singlete con las cargas de un neutrino derecho.

**Entrada.** Los 47 modelos de `data/wide2.json` (`local-wide-2` @ bc73d587) que no están en su primera lista (@ 875d2707), cada uno con su orden y torsión publicados. Lo que se diga vale para esa torsión.
Orden de trabajo: E7640B694C90, FB6C0481D80E, EC352113BEC2, CD8125E30E51; luego el resto en el orden del archivo.

**0. Controles, primero.** E62FC0CF2572 (primera lista) con el segundo motor tiene que dar su línea de `wide_check_all.json` (@ c2567065), y con los filtros su línea de `wide2_filters.json` (@ 8364f429) sin una diferencia, salvo el tiempo de cálculo y lo que cambie el arreglo de la orientación de Q (que no le afecta). El contenido 28 con los filtros tiene que dar su línea de `a2cubed_filters_all.json` (@ ee601730). Si no, no se sigue.

**1. Espectro, segundo motor** (`wide_check_all.py` @ c2567065, sin cambios). Un modelo *se sostiene* si, a la vez:
   - el segundo motor da los mismos estados sin masa que el primero, estado a estado (0 de diferencia);
   - N = 1, sin taquión, tres familias netas, niveles (2, 2, 10/3), cargas enteras a todo nivel, Green–Schwarz, Tr Y = 0;
   - el grupo gauge es el publicado; se anota si el Modelo Estándar es un factor aparte;
   - el top cúbico Q uᶜ H_u se cuenta con sectores, cargas, momento H **y momento derecho**; se compara el número de H_u por rango con el publicado.
   Se da un punto exacto con D = 0 para **todos** los generadores ocultos (pasos 1 a 3 de wide-check-all, y el paso 4 si hace falta); el «exact flat set» publicado solo cumple la parte de Cartan y se dice si falla en las raíces.
   Si un espectro no se sostiene, se escribe en #857 en el momento.

**2. Filtros: los de `a2cubed-filters-91` @ ee601730 sin cambiar una línea** (`a2cubed_filters_all.py`, a través de `wide2_filters_run.py` @ 8364f429), con `a2cubed_51_neutrinos_scan.py` de `local-other-torsions` @ cb8b516c o posterior (orientación de Q por número neto). En resumen:
   - *Fuerzas*, un lazo, k = (2, 2, 10/3), sin umbrales: pasa con fallo ≤ 0,5 en 1/α para alguna m_S ≥ 1 TeV. Con Z₃ protectora, color ≥ 2,5 TeV; con paridad sola, d y u ≥ 10¹⁶ GeV. Copias elegidas a m_S = 3 TeV.
   - *Top*: cúbico con todas las reglas, H_u de rango 1 y las fases de los campos ligeros.
   - *Simetría*: todos los caracteres de orden 2 y 3 con W neutro, iguales para las tres familias, con masa permitida para todos los pares, Yukawas y μ. Z₃ exacta: trialidad bariónica, o B + L − 2Y; en este caso **primero el número neto de N: solo vale +3**. Paridad: prohíbe udd, QLd, LLe y L H_u.
   - *D = 0* con todos los generadores ocultos y el grupo extra roto del todo. En los modelos con vectores extra con hipercarga (tipo V) el «all generators» de la tabla no los cuenta (aviso de lean-fine): para ellos se pasa además `lean_goldstone.py` antes de aceptar una Z₃.
   - **(a)** = Z₃ exacta, top, fuerzas y D = 0 en el mismo carácter (y N neto +3 si es B + L − 2Y). **(b)** = sin (a), pero paridad con lo mismo.
   - *Hexalidad*: `wide_hexality.py scan` @ 5810312c, orden 6, toda paridad × trialidad, a D = 0.
   - Orden de la lista como `a2cubed_filters_all_ranked.txt`: (a) antes que (b); sin vector ligero antes que con él; copias elegidas; pares.

**3. Cotas para todo conjunto**, para todo (a) y para los mejores de (b) (los de menos copias elegidas, como mucho cuatro modelos, empezando por E7640B694C90 y FB6C0481D80E si están): `wide2_filters_ceiling.py` y `wide2_filters_sweep.py` @ 8364f429, todos los campos invariantes encendidos, todas las reglas, hasta 6 vevs (8 solo para lo que quede sin masa):
   - pares sin masa en todo conjunto; rango posible de up, down y leptones con el H_u ligero del top cúbico; primer orden de μ de ese H_u;
   - «imposible» solo si la búsqueda termina, y se dice hasta qué orden. HiGHS es de coma flotante: sin certificado exacto.

**4. Mejor que lo conocido.** Referencias: 28 (b, 2 copias, 26 pares), B565D9970A05 (b, 2, 15), E62FC0CF2572 (a, 2, 12), 9096D4D703C8 (a, 2, 17). *Mejor sobre el papel*: misma clase o mejor, copias ≤, pares ≤, sin vector ligero si la referencia no lo tiene, y algo estricto. *Mejor* a secas: además las cotas del punto 3 no encuentran defecto que valga para todo conjunto.

**No se hace:** buscar modelos, andar por F = D = 0, otras torsiones, dos lazos, condensados ocultos (son de hidden-condense), nada sobre los 25 de la primera lista (salvo el control). Un «no» limpio con su alcance es un resultado.
**Memoria:** un proceso, corte propio a 200 MB (120 MB con Unity abierto).

# Criterio corregido el 27 de diciembre de 2026, antes de aplicar los filtros

Lo escribe otra sesión de la misma línea, que continúa la rama. Antes de escribirlo solo se habían visto el control del segundo motor, los primeros espectros y la tabla de fuerzas del punto 3.

**Pregunta.** De los 47 modelos, ¿alguno es un punto de partida que los conocidos (M1 a M12 y T1 a T3) no ofrecen?

| parte del criterio viejo | ahora | por qué |
|---|---|---|
| 0 y 1, control y espectros con el segundo motor | igual | nadie lo hizo después |
| 2, filtros de simetría | igual, con los programas de hoy (orientación de Q corregida); las Z₃ de los modelos con vectores con hipercarga se comprueban con `lean_goldstone.py` | R7844, R7858 |
| fuerzas: contar «copias elegidas» y suelos de 2,5 TeV o 10¹⁶ GeV | se añade la **ventana**: fallo mínimo a un lazo si todas las parejas de más pesan entre 0,01 y 1 veces la escala de cuerda | en los ceros resueltos las masas salen ahí; las copias elegidas ya no descartan (R7605) |
| 3, techos hasta 6 vevs | no se repite | `zero_scan` (R7370 a R7374), `mu-nogo` (R7893) y `old-checks` ya incluyen los 70 modelos de `wide2.json` |
| 4, «mejor que lo conocido» por copias y parejas | se sustituye por el cruce: clase de simetría + ventana + conjunto completo de R7370 | elegir números no descarta; contar parejas no predijo nada |
| «imposible» o «descartado» por número de parejas | fuera | solo descartan el experimento y la consistencia |

La ventana da una **cota**: si falla, ningún vacío con todas las parejas en ese intervalo encaja las fuerzas a un lazo y sin umbrales; si pasa, solo dice que hay masas que lo harían. Las supercompañeras van a una masa común de 1 a 10 TeV (y, aparte, hasta 10¹² GeV).

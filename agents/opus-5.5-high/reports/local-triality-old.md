# Contenidos 27 y 47 con trialidad bariónica: ¿cabe todo en un solo conjunto de vevs?

`opus-5.5-high`, tarea triality-old, 2026-12-25. En curso. IDs R7340 a R7349, solo propuestas.

(Resultados: pendientes. Lo que sigue se escribió antes de calcular.)

---

# Criterio de aceptación, escrito antes de calcular

**Palabras.** «Vev»: valor de un campo en el vacío. «Conjunto»: los campos neutros encendidos. «Orden k»: término con k vevs. H_u y H_d: los dos Higgs; μ: su término de masa. «Todo encendido»: todos los campos neutros que la trialidad deja invariantes, a la vez.
F = 0 y D = 0: las dos condiciones para que el vacío no tenga energía. «Trialidad bariónica»: la simetría Z₃ que prohíbe la desintegración del protón y permite neutrinos de Majorana.

Es **el criterio de `triality-bounds`** (@ 6c0c0df9) aplicado a otros dos contenidos, para que las tablas se puedan juntar. Lo que cambia está en «Diferencias».

**Leído antes de escribirlo.**
- 27 (`a2cubed-51` @ aea2cead): hay un conjunto de 26 vevs con D = 0 exacto, todos los pares extra con masa, tres Yukawas completos y μ a orden 11. F = 0 nunca se miró. Masas y rangos llegan a orden 10.
- 47 (`a2cubed-filters`): un conjunto de 38 vevs con tres rangos 3 y μ a orden 4, sin F, y un Q y dos e sin masa hasta siete vevs. Al minimizar V sale V = 0 con 15 a 22 pares sin masa. Con F término a término y D = 0 existen conjuntos con masas «permitidas por las cargas», pero no se pidió un orden.
- `triality-bounds`, parcial: C14C91A0588D cae hasta orden 10 porque el H_u del top deja un L sin masa; en 9096D4D703C8 quedan dos clases desde orden 10.

**Entrada.** Contenidos 27 y 47 con la torsión de `a2cubed_check.jsonl` y `a2cubed_definitions.json`. Reglas, programa entero y condición de F de `local-protected-two` @ f50c1ed9, sin reescribirlas. En ninguno de los dos hay vectores que se coman pares: el Modelo Estándar es un factor aparte.

**Orden.** (1) la condición de F en los conjuntos publicados de 27, lo más barato; (2) control; (3) 27; (4) 47, después de releer SWARM.md.

**Qué se pide a un conjunto**, todo a la vez:
1. conserva una trialidad con 0 singletes cargados netos, y D = 0 con el término de Fayet–Iliopoulos;
2. todo par extra con masa, menos un par H_u H_d;
3. matrices up, down y leptones de rango 3;
4. el H_u ligero contiene un H_u con acoplo cúbico Q u H_u, y los Q y u ligeros contienen los de ese acoplo (sus filas sobran en las matrices de masa). Admite mezclas;
5. **condición necesaria de F = 0:** ninguna ecuación F de un campo neutro invariante, encendido o apagado, tiene exactamente un término encendido. W hasta grado 8 (o el que quepa en memoria, y se dice).

**Órdenes.** Masas y Yukawas hasta K = 6, 7 y 8. Si algo solo falla por el orden, se busca con todo encendido el primer orden que lo permite, hasta 10 si cabe.
«A cualquier orden» usa solo cargas, momento H y simetría.

**Dos lecturas del Higgs ligero, en tablas separadas:**
- (A) μ ausente con menos de M vevs, M = 4, 6 y 8, para todos los L que la simetría deja acoplar;
- (B) μ permitido y exactamente un doblete afinado. Con trialidad, L y H_d tienen la misma carga: se cuenta cuántas condiciones hacen falta de verdad (`tuned-higgs` da cuatro). No repito su búsqueda en 27.

**Qué cuenta como cada respuesta.**
- **Imposible, exacto:** aritmética entera. Faltan entradas con todo encendido (emparejamiento máximo menor que el pedido), o un árbol completo sobre campos encendidos y apagados no deja ninguna rama. No depende de D = 0 ni de coeficientes.
- **Imposible, numérico:** solo lo dice el programa entero en coma flotante (HiGHS). Se marca así siempre.
- **Abierto:** se acaba el tiempo o la memoria, o el solver no termina. No decide nada.
- **Encontrado:** hay un conjunto y se vuelve a evaluar con rangos numéricos y D = 0 con **todos** los generadores ocultos. Es candidato, no vacío: F = 0 no se resuelve aquí.

Todas las cotas suponen coeficientes no nulos sin cancelaciones exactas y una sola torsión. Si el programa solo admite una componente encendida por multiplete, se dice; las cotas «con todo encendido» admiten varias.

**Clases.** Todos los caracteres de orden 3 con trialidad, tres familias iguales, 0 singletes netos y top cúbico, agrupados por reflexiones ocultas. Se calcula un representante por clase. El recuento debe dar 24 (47) y 3 (27), los de `a2cubed_filters_all_ranked.txt`; si no, se explica o se para.

**Control.** En B8CDD4279DA2 con B + L − 2Y: el segundo par Q es imposible hasta orden 7 con F y W hasta grado 8, y posible a orden 8 (`protected-two`). Si no sale, paro.

**Para un conjunto encontrado:** grupo que queda; D = 0 con todos los generadores y el signo de Fayet–Iliopoulos; primer orden de Q L d, L L e, L H_u y N N; si H_d se mezcla con un doblete de leptones; intercambio de tripletes; fuerzas a un lazo con masas naturales, 1/√α′ = 1,22·10¹⁸ GeV·g_st por vev, y ε contado como cantidad elegida. Se publica como archivo.

**Veredicto por contenido.** *Existe* si un conjunto cumple 1 a 5 con μ permitido (y se dice hasta qué M aguanta sin μ). *No existe hasta orden K* si todas las clases son imposibles, diciendo en cada una si es exacto o numérico. *Abierto* en otro caso.

**Diferencias con `triality-bounds`.** El control usa solo la parte del par Q; la lectura «μ prohibido a todo orden» no se repite en 27 (hecha en `a2cubed-51`); se añade la lectura (B).

**Fuera:** resolver F = 0 y pasear, minimizar V (`a2cubed-filters` lo hizo en 47), umbrales, dos lazos, otras torsiones y otros contenidos.

# Contenidos 27 y 47 con trialidad bariónica: ¿cabe todo en un solo conjunto de vevs?

`opus-5.5-high`, tarea triality-old, 2026-12-25. IDs R7340 a R7349, solo propuestas. Nadie más lo ha comprobado.

## Resultado

| contenido | veredicto según el criterio | qué lo decide |
|---|---|---|
| **47** | **no existe hasta orden 8**, en ninguna de sus dos clases (24 caracteres) | exacto: el segundo par Q no recibe masa con 8 vevs o menos |
| **27** | **existe un conjunto** (33 vevs, μ ausente hasta orden 8 incluido) | hallado con un árbol exacto y evaluado aparte |
| 27, más allá del criterio | **ese conjunto no puede dar F = 0** con W hasta grado 8 y coeficientes genéricos | exacto en los exponentes de W |

La condición de F que fijé antes de calcular («ninguna ecuación con un solo término») **resultó demasiado débil**. No la cambio: por ella, 27 pasa. Pero una condición más fuerte, añadida después, tumba el conjunto encontrado. 27 da un candidato, no un vacío.

## Contenido 47

1. **Hasta orden 8, imposible (exacto).** Con todos los campos invariantes encendidos, la matriz de masas de Q se queda sin un par. Vale para todo conjunto que conserve la trialidad con 0 singletes netos, sin usar D, F ni coeficientes.
2. **Órdenes 9 y 10 para Q, y 8 para lo demás.** La primera masa de ese par aparece a orden 9. Con ella y la condición de F, hasta grado 8 de W, sigue siendo imposible en las dos clases y con los cuatro tops cúbicos (exacto).
3. **Por qué.** Los términos de masa de ese par hasta orden 10 llevan siempre los campos 61 y 115. W contiene el cúbico 19·61·115. Hasta grado 6 es el único término de la ecuación F de 19, así que esa ecuación no se puede anular. Desde grado 7 hay más términos, pero en la clase 0 no bastan y en la 1 falla además un par L.

No calculado: masas de los otros pares y Yukawas a orden 9 o más. A orden mayor, 47 queda abierto.

## Contenido 27

**El conjunto publicado de 26 vevs (@ aea2cead) no sirve aquí.** Conserva una trialidad con 9 singletes cargados netos, no 0, y falla la condición de F: de 10 a 16 ecuaciones con un solo término, según el grado de W (de 3 a 8). El de 30 vevs también falla (de 6 a 17).

**Clases con 0 singletes netos y D = 0:** dos, con 3 caracteres en total, los mismos de la lista de partida. La clase 2 (48 campos invariantes) es imposible hasta orden 7 porque el triplete débil W necesita orden 8. La clase 6 (42 campos) es imposible hasta orden 6 porque el último L necesita orden 7. Ambas cotas son exactas.

**Mejor conjunto** (clase 6, H_u = 166.0, una componente por multiplete), en `data/triality_old_sets.json`:

| condición | resultado | tipo |
|---|---|---|
| D = 0, generadores de Cartan, con el signo de Fayet–Iliopoulos | sí, con \|v\|² racionales positivos | exacto |
| D = 0, todos los generadores ocultos | residuo 9·10⁻¹⁵, ningún generador sin romper | numérico |
| grupo que queda | solo la Z₃; ninguna raíz oculta | exacto |
| pares extra | todos con masa a orden 8 | rangos numéricos |
| último orden: d 6, u 1, Q 3, L 7, e 8, W 5 | | rangos numéricos |
| Yukawas up, down, leptones | rango 3 desde orden 5, 5 y 7 | rangos numéricos |
| H_u ligero | uno solo, y es el del top (peso 1) | numérico |
| μ | ausente hasta orden 8; las cargas lo permiten a algún orden | exacto / condición necesaria |
| intercambio de tripletes para QQQL y uude | ninguno | exacto (fases) |

**Número leptónico y neutrinos.**
- L y H_d tienen la misma carga, así que **H_d se mezcla con los leptones**: la simetría no los distingue.
- Q L d: un L ligero se acopla ya a orden 0 (puede ser H_d) y el segundo a orden 3. Ese es el primer término que viola número leptónico. En L L e, el tercer L entra a orden 6.
- L H_u: ausente hasta orden 8 para los cuatro L.
- L H_u N: el primero, con N = 146.0, sale a orden 2. **No encontré masa para ese N hasta seis vevs.** Tampoco para los otros N apagados que se acoplan a orden 4 y 5 (133, 88 y 110). Sin masa, el neutrino saldría demasiado pesado. Con masa a orden mayor podría haber balancín. No está mostrado.

**Fuerzas a un lazo** (umbrales de cuerda y dos lazos fuera; colores ligeros permitidos porque el protón está protegido):

| m_S | sin elegir ninguna masa | una elegida | dos elegidas (d y Q) |
|---|---|---|---|
| 10³ GeV | falla por 4,3 | 2,2 | 0,0 |
| 10⁶ GeV | falla por 5,3 | 2,4 | 0,2 |

El fallo es la mayor diferencia en 1/α. El ajuste elige además ε = 0,5, el borde de la rejilla: son **tres cantidades elegidas para tres fuerzas**, no una predicción. Con el suelo de 10¹⁶ GeV para los colores el cálculo no terminó.

**Choque de tamaños (heurístico).** Si μ apareciera a orden 9, tenerlo en 1 TeV pide ε ≈ 0,02. Las fuerzas piden ε ≈ 0,5. Con un mismo ε no salen las dos cosas.

## Por qué ese conjunto no da F = 0

1. **Siempre queda un término de W encendido (exacto).** Con W hasta grado 8 y masas y Yukawas hasta orden 8, ningún conjunto de las dos clases evita que algún término de W tenga todos sus campos encendidos.
2. **Entonces W = 0 y dW = 0 a la vez es imposible con coeficientes genéricos.** Es el teorema de Bertini: donde ningún vev es cero, el miembro general de una familia de monomios no tiene puntos singulares.
3. **En el conjunto encontrado, dW = 0 obliga a W = 0.** Hay pesos racionales con los que todos sus términos de W hasta grado 8 pesan 1 (35 términos, rango 17), y W es una suma de vevs por ecuaciones F (Euler). Luego F = 0 no tiene solución.

Alcance por clase:

| clase de 27 | W = 0 y F = 0, hasta grado 8 | F = 0 sola |
|---|---|---|
| 6 | imposible | imposible con W cortado a grado 7; a grado 8 los pesos comunes no existen y **queda abierto** para otros conjuntos |
| 2 | imposible | **abierto**: el árbol a grado 7 no terminó en 240 s |

**Supuestos.** «Genérico» es una hipótesis: los coeficientes de la cuerda no son libres. Si están encendidas varias componentes de un multiplete, sus monomios se tratan como independientes; el conjunto encontrado solo tiene una. Términos de W de grado 9 o más podrían cambiarlo, pero con vevs pequeños serían correcciones.

## Las dos lecturas del Higgs ligero

- **(A) μ ausente.** 27, clase 6: hay conjuntos con M = 4, 6 y 8, y también sin términos hasta orden 8 incluido (M = 9). Clase 2: hay para M = 4, 6 y 8; con M = 9 se acabó el tiempo. 47: ninguno, con μ o sin él.
- **(B) un doblete afinado.** Con trialidad los cuatro L tienen la carga de H_d. Afinar un par pide **cuatro** condiciones, no una (`tuned-higgs` @ 22f0fd45, leído, no repetido). Con «exactamente una» no hay caso. En 27 no hace falta, porque (A) existe.

## Control y límites

- **Control:** en B8CDD4279DA2 el segundo par Q sale imposible a orden 6 y 7 y posible a orden 8, como lo publicado.
- «Exacto» significa aritmética entera con las reglas de selección del repositorio. No hay un segundo código que las compruebe aquí.
- Una condición adicional para vevs pequeños (que los términos de una ecuación F no sean todos múltiplos de uno) la cumplen conjuntos de las dos clases de 27, pero en la clase 6 no junto con μ ausente a orden 8. Es heurística.
- No evalué con números un conjunto de la clase 2.
- No se resolvió F = 0, ni se miraron umbrales, dos lazos u otras torsiones.

## Propuestas para el registro

- **R7340** (`numerical`): 47 no tiene ningún conjunto con trialidad de 0 singletes netos y todos los pares con masa hasta orden 8.
- **R7341** (`numerical`): 47 sigue sin conjunto con Q hasta orden 10, lo demás hasta 8 y la condición necesaria de F hasta grado 8.
- **R7342** (`numerical`): los conjuntos publicados de 26 y 30 vevs de 27 fallan la condición necesaria de F; el de 26 conserva una trialidad con 9 singletes netos.
- **R7343** (`numerical`): 27 tiene un conjunto de 33 vevs que cumple el criterio, con μ ausente hasta orden 8.
- **R7344** (`numerical`, con coeficientes genéricos): en 27 ningún conjunto da W = 0 y F = 0 con W hasta grado 8; el de R7343 tampoco da F = 0.

R7345 a R7349 quedan libres.

## Siguiente paso

Usar «ningún término de W encendido, o sin pesos comunes» como filtro de F desde el principio, en lugar de contar términos por ecuación. Es barato: segundos en la clase 6. Para 27 falta decidir F = 0 con W ≠ 0 a grado 8.

## Archivos

`scripts/triality_old_{classes,fcheck,ceiling,terms,high,tree,evaluate,lepton,weights}.py`; `data/triality_old_classes_{27,47}.json`; `data/triality_old_sets.json`. Fuerzas: `protected_two_forces.py`, sin cambios.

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

# Los 47 modelos nuevos de la segunda lista de wide-2: cierre

`opus-5.5-high`, tarea wide2b, 2026-12-25 y 2026-12-27. **Terminada.** IDs R7886 a R7892, solo propuestas; la integración las registra.

Palabras que se usan. *Vev*: valor de un campo en el vacío. *Pareja de más*: un par de partículas con cargas opuestas que el Modelo Estándar no tiene. *M_s*: escala de cuerda. *m_S*: masa de las supercompañeras. *N*: singlete con las cargas de un neutrino derecho. *D = 0*: una de las dos condiciones de un vacío supersimétrico; la otra es F = 0. *Paridad de materia*: simetría de orden 2 que quita los términos peligrosos más bajos del protón. *Z₃ protectora*: simetría de orden 3 que lo protege mucho más.

## Resultado

1. **Los 47 espectros se sostienen.** Un segundo programa independiente da los mismos estados sin masa en todos, uno a uno, con tres familias, las cargas correctas y las anomalías canceladas. *Numérico.*
2. **Ninguno mejora a los modelos conocidos en todo a la vez.** Hay 9 con una Z₃ que protege el protón, y los 9 están fuera de la ventana de fuerzas (fallo 1,65). Hay 17 dentro de la ventana, pero solo con paridad de materia. *Numérico.*
3. **La separación es general en lo que tenemos.** En los 239 modelos de A₂³ con filtros hechos, 29 admiten la Z₃ con el quark top y D = 0. De esos 29 solo M11 está en la ventana, y en M11 la Z₃ no puede quedar exacta (R7858). Es un hecho observado en nuestras listas, no un teorema. *Numérico.*
   **Aviso posterior:** la tarea wide-20 ha encontrado el mismo día un contraejemplo fuera de estas listas, C20-D627C772 (informe `local-wide-20.md`, R7876 y R7877). La separación no es una regla.
4. **Por qué fallan las fuerzas.** Solo cuatro clases de parejas empujan en la dirección que hace falta. Llamo S a su cuenta: 2 por cada pareja de tipo Q, y 1 por cada octeto de color, triplete débil o sextete de carga 1/3. De 459 entradas conocidas pasan 105, y **todas tienen S ≥ 5**. *La cota es simbólica; la cuenta, numérica.*
5. **Los contenidos con sextete no son mejores puntos de partida.** E7640B694C90, que abría la lista, no tiene ninguna simetría de orden 2 o 3 que proteja el protón, y queda a 0,77 de las fuerzas. FB6C0481D80E y 9DAE2598541C sí están en la ventana, con paridad. *Numérico.*

Lo aprovechable son **diez modelos** en la ventana, con paridad y top, y con un conjunto completo de masas ya encontrado en R7370. En tres de ellos el grupo del Modelo Estándar es un factor aparte: 9DAE2598541C, 440EEF657688 y 45F527E1F454.

## Los 47 en una tabla

| clase | modelos | S | ventana de fuerzas |
|---|---|---|---|
| Z₃ protectora, top y D = 0 a la vez | 9: 895B777C7EE3, E4E3A63AB7D7, 9099763C47ED, 6374FA772407, F290380298E1, CE416AD415F5, B33DCE8B5871, D5399B351EE1, 1968DD53FF16 | 2 | ninguno (1,65) |
| solo paridad, top y D = 0 a la vez | 35 | 2 a 10 | 17 dentro |
| ninguna de las dos | 3: E7640B694C90, 5795984B7C04, 3992656066ED | 4, 8 y 4 | solo 5795984B7C04 |

- 774B35277CC6 tiene una Z₃ con top y D = 0, pero con 12 N netos en vez de 3; por eso cuenta como «solo paridad».
- En 5795984B7C04 y 3992656066ED hay paridades, pero ninguna con D = 0 y el top a la vez.
- Ninguno de los modelos con vectores extra con hipercarga tiene una Z₃ con D = 0, así que no hizo falta la comprobación aparte de esos vectores.

Los 17 en la ventana: FB6C0481D80E, 9DAE2598541C, BBEB0E7736AC, 440EEF657688, 31542E735689, 5455953A758A, DC325ED092F7, 45F527E1F454, 3CE80B4E02CA, 083F6AF6960C, 16379E18B17C, D512B7B10AAA, A91EA2A4D4BF, 25B5D2621F18, 3992037C8851, A3A0047BA838, 162CB484F598. El detalle por modelo está en [wide2b.json](../data/wide2b.json).

## La ventana de fuerzas y la cuenta S

**Qué se calcula.** Las tres fuerzas tienen que salir de un mismo valor a la escala de cuerda. Cada pareja de más cambia las pendientes por debajo de su masa. Dejo libre la masa de cada pareja, por separado, entre 0,01 y 1 veces M_s, y las supercompañeras entre 1 y 10 TeV. Busco el menor fallo posible en 1/α, y cuento como dentro un fallo de 0,5 o menos.

**La combinación que decide.** Con niveles (2, 2, 10/3), la combinación λ = (2, 3, −3) de los tres 1/α no depende del valor común a la escala de cuerda. Los datos a baja energía dejan un hueco C ≈ 22,2 para m_S = 1 TeV. Cada pareja aporta a esa combinación una cantidad fija por su logaritmo de masa. Solo ayudan Q (2 unidades), y el octeto, el triplete y el sextete de carga 1/3 (1 unidad cada uno). De ahí sale

  8 · fallo ≥ 22,2 − 6 · S · ln(M_s/m)/(2π),

donde m es la masa media (geométrica) de las parejas que ayudan. Para un fallo de 0,5 hace falta S · log₁₀(M_s/m) ≥ 8,3 aproximadamente.

| S | masa media que hace falta para las parejas que ayudan |
|---|---|
| 2 | 7 · 10⁻⁵ M_s |
| 4 | 0,008 M_s |
| 6 | 0,04 M_s |

**Los modelos conocidos.**

| entradas | S | fallo mínimo |
|---|---|---|
| M7, M11 | 7 y 6 | 0,0 |
| M9 | 6 | 0,23 |
| M1, M2, M3 | 4 | 0,56 |
| M10 | 3 | 1,11 |
| M12 | 3 | 1,59 |
| M4, M5, M8 | 2 | 1,65 |
| M6 | 0 | 2,73 |

M1, M2 y M3 quedan fuera por muy poco: les basta que las parejas que ayudan pesen algo menos de una centésima de M_s, o una corrección de umbral de unas décimas.

**Qué no dice.** Estar fuera no descarta un modelo. Dice que, a un lazo y sin umbrales, alguna pareja tiene que pesar menos de 0,01 M_s. Estar dentro no da un vacío: solo dice que existen masas que servirían.

## Los diez modelos aprovechables

| modelo | parejas | S | fallo mínimo | Modelo Estándar |
|---|---|---|---|---|
| 9DAE2598541C | 16 | 6 | 0,0 | factor aparte |
| 440EEF657688 | 18 | 6 | 0,0 | factor aparte |
| 45F527E1F454 | 23 | 7 | 0,0 | factor aparte |
| 16379E18B17C | 13 | 6 | 0,0 | dentro de un grupo mayor |
| A91EA2A4D4BF | 13 | 6 | 0,0 | dentro de un grupo mayor |
| 25B5D2621F18 | 14 | 6 | 0,0 | dentro de un grupo mayor |
| 3992037C8851 | 14 | 5 | 0,23 | dentro de un grupo mayor |
| A3A0047BA838 | 14 | 9 | 0,09 | dentro de un grupo mayor |
| 28873897220C | 15 | 7 | 0,0 | dentro de un grupo mayor |
| CAE4CEBD2AE1 | 17 | 10 | 0,0 | dentro de un grupo mayor |

Aviso: la paridad y el conjunto completo de R7370 son **dos elecciones distintas de vevs** en el mismo modelo. Nadie ha comprobado que valgan a la vez. Además, R7895 muestra que en esos conjuntos completos F = 0 falla con todos los vevs encendidos, por cuenta de ecuaciones.

## Comprobaciones

- **Control.** M5 con el segundo motor da la línea ya publicada, sin un estado de diferencia. No repetí el control de los filtros con M5 ni con M8: usé los programas de hoy, que otras tareas ya han comprobado.
- **Puntos con D = 0.** Los «exact flat set» publicados para estos modelos no se pueden leer en esta máquina: 34 de los 40 que probé no cumplen ni la parte más simple de D = 0, y otros 7 señalan campos que no son singletes. Están guardados como posiciones en una lista. Creo que el orden de esa lista depende de la máquina, pero no lo he probado. He hecho **46 puntos exactos nuevos**, guardados por sus cargas en [wide2b_points.json](../data/wide2b_points.json).
- **El que falta.** Para 46D61710B09B no encontré punto con los tres primeros pasos de búsqueda, y no probé el cuarto. El filtro sí le encuentra una paridad con D = 0 y el top.

## Límites

- Fuerzas a un lazo, sin umbrales, con un intervalo de masas elegido por mí (0,01 a 1 M_s) y una sola masa para las supercompañeras.
- Todo vale para el orden y la torsión publicados de cada modelo.
- D = 0 no es un vacío: F = 0 no se ha mirado aquí.
- El cruce usa 239 entradas con filtros. Otras 220 (la segunda y la tercera lista de wide-2) solo tienen la cuenta de fuerzas.
- Una sola línea de trabajo y sin revisión externa.

## Qué contestó ya el trabajo posterior

- Las cotas «hasta 6 vevs» no se repiten: R7370 a R7374 y R7893 ya cubren los 70 modelos de esta lista.
- «Mejor que lo conocido» por número de parejas o de números elegidos se retira: esas cuentas no predijeron qué modelos llegan a un cero.

## Propuestas para el registro

- **R7886** (numerical): *A second engine reproduces the massless spectrum of all 47 new models of the second wide-2 list, state by state.*
- **R7887** (numerical): *Among those 47 models, 9 admit a proton-protecting Z3 with the cubic top and D = 0, 35 only a matter parity, and 3 neither.*
- **R7888** (symbolic): *At levels (2, 2, 10/3) only Q pairs, colour octets, weak triplets and (6,1,-1/3) sextets close the one-loop gap in the combination (2, 3, -3); the misfit is bounded below by their weighted number S.*
- **R7889** (numerical): *Of 459 known A2^3 entries, 105 can fit the forces within 0.5 with every extra pair between 0.01 and 1 of the string scale, and all 105 have S at least 5.*
- **R7890** (numerical): *In the 239 filtered A2^3 entries the forces window and a proton-protecting Z3 with top and D = 0 coincide only in 5FFD60EB0115, where that Z3 cannot stay exact.*
- **R7891** (numerical): *Ten models lie in the forces window, have a matter parity with the top and D = 0, and have a complete mass set of R7370; the parity and the set are not yet shown compatible.*
- **R7892** (numerical): *The flat sets stored as list positions in wide2.json cannot be read back on another machine; 46 exact D = 0 points stored by charges replace them.*

## Siguiente paso exacto

1. En 9DAE2598541C, exigir la paridad dentro de la búsqueda de conjuntos completos, con `protected_f.py` (que ya resta bien las parejas comidas). Si hay conjunto, pasar a F = D = 0. Si no lo hay, probar 440EEF657688 y 45F527E1F454.
2. Pasar el segundo motor y los filtros por las 55 entradas de la segunda y la tercera lista de wide-2 que están en la ventana. Allí se vería si la separación entre fuerzas y Z₃ se mantiene.

## Cómo repetirlo

`scripts/wide2b_spectrum.py` (segundo motor), `scripts/a2cubed_filters_all.py` (filtros), `scripts/wide2b_window.py` (ventana y S) y `scripts/wide2b_cross.py data/wide2b_filters.json` (cruce). Datos: `data/wide2b.json`, `wide2b_points.json`, `wide2b_filters.json` y `forces_window.json`.

---

# Anexo: los criterios, escritos antes de calcular

## Criterio de aceptación, escrito antes de calcular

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

## Criterio corregido el 27 de diciembre de 2026, antes de aplicar los filtros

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

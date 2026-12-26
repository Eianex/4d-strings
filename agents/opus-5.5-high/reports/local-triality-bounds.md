# 9096D4D703C8 y C14C91A0588D con trialidad bariónica: ¿cabe todo en un solo conjunto de vevs?

`opus-5.5-high`, tarea triality-bounds, 2026-12-25. IDs R7300 a R7308, solo propuestas (R7309 sin usar). Una sola autoría: nadie lo ha comprobado con otro código. El criterio, escrito antes de calcular, está al final sin cambios.

## Resultado

- **C14C91A0588D: no, hasta orden 10.** Un doblete tipo H_u (el campo 73.2) no recibe masa de ningún L con 10 vevs o menos, en ninguna de las tres clases de trialidad y con cualquier conjunto encendido. Exacto.
- **9096D4D703C8: no hasta orden 8, y sí a orden 10, en una sola de sus cuatro clases.** Hay un conjunto de 33 campos con D = 0, todas las masas, las tres matrices de Yukawa de rango 3, el H_u del top ligero y ninguna ecuación F con un solo término. Las tres familias, los pares pesados y los Higgs salen en los números, no solo en el recuento.
- **Ese conjunto no es todavía un buen vacío.** Es un candidato que cumple condiciones necesarias, y F = 0 no está resuelto. Los números que da son malos: un triplete extra con masa de 8·10⁻⁹, un Yukawa del tau de 5·10⁻⁷ y un acoplo Q L d de 0,03. Además, las fuerzas no se unen con sus masas naturales.
- **Hay un segundo conjunto con Q L d más pequeño** (4·10⁻⁴), pero solo cumple la condición de F si W se corta justo a grado 10. En esta clase, μ alto, Q L d pequeño y una condición de F estable tiran en direcciones contrarias.
- **μ no se puede prohibir ahí.** Con rango y masas completos, siempre hay un μ con 10 vevs o menos (exacto). Con la condición de F, el mejor primer orden es 8.

## Por clase

Una «clase» es un grupo de caracteres de trialidad iguales salvo reflexiones ocultas. «Singletes de más» son fermiones neutros que la trialidad deja sin masa.

| Contenido | Clase | Caracteres | Campos neutros | Singletes de más | Veredicto | Qué falla |
|---|---|---|---|---|---|---|
| 9096 | 0 | 4 | 39 | 0 | **existe a orden 10**; imposible a 9 | a 9 falta el par L 95.0 con 92.0 |
| 9096 | 1 | 4 | 36 | 9 | imposible hasta 10, con F | sin F cabría; la condición de F lo cierra |
| 9096 | 2 | 2 | 30 | 9 | imposible hasta 10 | 75.0 no tiene ningún L |
| 9096 | 3 | 2 | 37 | 18 | imposible hasta 10 | 95.0 no tiene ningún L |
| C14C | 0 | 2 | 51 | 0 | imposible hasta 10 | 73.2 no tiene ningún L |
| C14C | 1 | 2 | 41 | 0 | imposible hasta 10 | 73.2 no tiene ningún L |
| C14C | 2 | 12 | 39 | 0 | imposible hasta 10 | 73.2 no tiene ningún L |

- **Corrección al encargo:** en 9096 solo la clase 0 tiene 0 singletes de más. Las otras dejan 9, 9 y 18.
- **Todos los «imposible» de la tabla son exactos**: aritmética entera, con cualquier mezcla de Higgs ligeros y sin usar D = 0. Ninguno viene de un programa en coma flotante.
- **No hay ningún «nunca».** Busqué entradas prohibidas a cualquier orden y no hay ninguna demostrada, así que C14C podría abrirse con 11 vevs o más. Por cargas solas, las masas de 73.2 podrían existir desde 8 a 11 vevs, según la entrada.
- El recuento con todo encendido coincide con el techo de `a2cubed-alist-walk`. La clase 0 de C14C no está en ese techo; aquí solo pasa D = 0 de Cartan, y no comprobé el resto.

## Las cotas en la clase 0 de 9096

Masas y Yukawas hasta orden 10. El árbol recorre todos los conjuntos posibles.

| W cortado a grado | ¿Cabe todo? | Mejor primer orden de μ | Campos |
|---|---|---|---|
| sin condición de F | sí | 10 | (no guardado) |
| 7 | **no** | – | – |
| 8 | sí | 8 | 33 |
| 9 | sí | 8 | 35 |
| 10 | sí | 9 | 32 |
| 8, 9 y 10 a la vez | sí | 8 | 33 |
| 8, 9 y 10, con μ libre | sí | – | 37 |

- El orden siguiente de μ es imposible en cada fila (exacto).
- Las Yukawas necesitan orden 9 (lo pide la matriz down). Las masas, 10 en un par L y 7 en el resto. En el conjunto de 33 campos un par d sube a 8 y otro a 10.
- **Punto débil:** con W hasta grado 7 siempre queda una ecuación F con un solo término. Todo F = 0 en esta clase tiene que compensar términos de grado 7 o menos con otros de grado 8 o más. Con vevs pequeños eso es difícil.
- **Los «sí» con D = 0** usan un programa lineal en coma flotante. En el conjunto publicado se rehízo con fracciones exactas.

## El conjunto de 33 campos

Está en `data/triality_bounds_set_9096.json`, con etiquetas que no dependen de la numeración (sector, 6r_B, P_R y las 22 cargas) y |v|² exactos. No hay pares de vevs unidos por una raíz.

**Simetría y D = 0.** Queda el Modelo Estándar y la trialidad Z₃, nada más: las 6 combinaciones de raíces ocultas están rotas. D = 0 de Cartan es exacto, con el signo de Fayet–Iliopoulos incluido, y D = 0 de las raíces ocultas da 0.

**Números** con coeficientes al azar, una sola semilla, en unidades de 1/√α′. Los |v| van de 0,05 a 0,52.

| Cantidad | Orden por vevs | Valor |
|---|---|---|
| par Q; par u | 1; 1 | 0,14; 0,8 |
| pares d | 2, 2, 2, 7, 8, 10 | 0,21 … 7·10⁻⁶, 3·10⁻⁶, 8·10⁻⁹ |
| pares e (6, y uno más comido) | 1, 1, 2, 2, 3, 3 | 0,45 … 0,001 |
| pares L | 2, 2, 10 | 0,05; 0,001; 9·10⁻⁹ |
| μ | 8 | 1,7·10⁻⁶ |
| Yukawas up | – | 1,4; 1,6·10⁻⁵; 1,6·10⁻⁶ |
| Yukawas down | – | 0,04; 9·10⁻⁶; 2·10⁻¹¹ |
| Yukawas de leptones | – | 5·10⁻⁷; 1·10⁻⁹; 8·10⁻¹³ |

- **μ no es pequeño:** 1,7·10⁻⁶ equivale a unos 2·10¹² GeV·g_st. Un Higgs ligero exigiría una cancelación elegida.
- **D = 0 no fija el tamaño.** Hay direcciones planas: pedir |v|² ≥ 20 unidades sube el tau a 0,002 y el charm a 0,1, pero con vevs de 0,2 a 1,3 y μ de 0,03. A ese tamaño cortar W a grado 10 ya no está justificado.

**Protón y número leptónico.**
- La trialidad prohíbe u d d. Ningún par de tripletes puede hacer de puente en Q Q Q L ni en u u d e (0 de 17).
- **Q L d está permitido y sale grande, 0,03**, como el bottom. L L e da 4·10⁻⁷. Estimación física, no cálculo: con supercompañeros de 1 TeV, un lazo con ese Q L d daría neutrinos de cientos de eV, miles de veces de más.
- L H_u es el mismo μ: aparece a orden 8, 9 y 10 con 100.0, 99.0 y 36.0. El campo 43.0 no lo tiene hasta 10.
- L H_u N es cúbico para 43.0 (con N = 28.0) y 99.0 (con N = 76.0). 28.0 recibe masa ya a orden 1 y 76.0 a orden 3, así que el balancín es posible. No calculé masas de neutrinos.

## Q L d pequeño contra μ alto

El bottom nace a orden 2 de Q 27.0 · d 60.1 con el L 36.0 o el 100.0. Si los dos están encendidos, uno hace de H_d y el otro da un Q L d de orden 2. Pedí al árbol que solo uno de los dos acople a los Q ligeros con menos de N vevs:

| W cortado a grado | μ a partir de orden | Q L d a partir de orden | ¿Cabe? |
|---|---|---|---|
| 8, 9 y 10 a la vez | 1 | 7 | sí (31 o 33 campos), pero entonces μ sale a orden 1 |
| 8 (y también 8, 9 y 10) | 2 | 3 | **no**, con ninguno de los dos como H_d (exacto) |
| solo 10 | 8 | 5 | **sí**, con H_d = 100.0 (33 campos) |
| solo 10 | 8 | 6 | no con H_d = 100.0 (usa D = 0 en coma flotante) |

- Queda una salida que no miré: que H_d sea justo la mezcla de 36.0 y 100.0 que acopla al bottom. Eso es un alineamiento, no una regla de orden.
- **Segundo conjunto** (`data/triality_bounds_set_9096_b.json`): 62.0 y 82.0 en lugar de 38.0 y 39.0. También tiene D = 0 completo, todos los rangos, solo el Modelo Estándar y Z₃, y μ a orden 8 (4·10⁻⁵).
- Baja Q L d a 4·10⁻⁴, pero empeora lo demás: bottom 0,003, tau 10⁻⁸ y un triplete a 7·10⁻¹⁰. Con W cortado a grado 8 o 9 deja 5 y 2 ecuaciones F con un solo término. Sus fuerzas fallan por 3,8.

## Fuerzas

**Fuerzas a un lazo** (guion de `protected-two`, ε elegido). Sin más cantidades elegidas fallan por 3,4 unidades de 1/α con m_S = 1 TeV. Si además se elige muy ligera la masa del par Q, el fallo baja a 0,24. Pero en este conjunto ese par pesa a orden 1, así que esa elección va contra el propio conjunto. El guion no incluye el vector con carga de electrón que se rompe.

## Qué es exacto, qué numérico y qué falta

- **Exacto:** los imposibles, el recuento, el grupo discreto y D = 0 de Cartan del conjunto.
- **Numérico:** rangos, tamaños, D = 0 de raíces y fuerzas.
- **Supuesto:** coeficientes no nulos y sin cancelaciones, una torsión, W hasta grado 10.
- **No mostrado:** que haya F = 0; que 33 campos sea lo mejor en jerarquías (solo busqué que existiera); nada de umbrales, dos lazos o grupos ocultos.

**Control.** B8CDD4279DA2 sale como decía `protected-two`: todo cabe sin F, el segundo par Q es imposible a 7 y posible a 8, y masas ≤ 7 con Yukawas ≤ 7 es imposible. Eso último valía para Higgs de una componente y ahora es exacto en los casos H_u 29 y 33 con H_d 75, 97 y 101. **Con mezclas de Higgs arbitrarias, en cambio, no está excluido** (cabe con 49 campos). No repetí H_d 90 ni H_u 15.

**Desvíos del criterio.** El control se hizo después de las primeras cotas, no antes. Subí a orden 10 porque a 8 no cabía nada. El programa HiGHS pasaba de memoria y lo sustituyó el árbol; está retirado. Dos procesos míos pasaron del límite de memoria (1016 y 241 MB) antes de añadir el corte automático.

## Títulos propuestos para el registro

- **R7300** (numerical, exact integers): In C14C91A0588D the doublet H_u 73.2 has no mass term with up to 10 vevs in any baryon-triality class, so no set of vevs gives every extra pair a mass up to order 10.
- **R7301** (numerical, exact integers): In 9096D4D703C8 no set of vevs that keeps a baryon triality has all masses, rank-3 Yukawas and the top's light H_u up to order 8; three of the four classes stay impossible up to order 10, one of them only with the necessary condition for F = 0.
- **R7302** (numerical): One triality class of 9096D4D703C8 has a set of 33 vevs with D = 0, all extra pairs massive at order at most 10, rank-3 Yukawas, the top's H_u light and no F equation with a single term for W cut at degree 8, 9 or 10.
- **R7303** (numerical, exact integers): In that class every such set has a mu term with at most 10 vevs; with the F condition at degrees 8, 9 and 10 the first mu has at most 8.
- **R7304** (numerical, exact integers): In that class an F equation with a single term is unavoidable when W is cut at degree 7.
- **R7305** (numerical): The 33-field set leaves the Standard Model and Z_3 only, with D = 0 for all hidden generators and full numerical ranks, but has a tau Yukawa near 5e-7 and an order-one-coefficient Q L d near 0.03.
- **R7306** (numerical): With natural masses the 33-field set misses one-loop unification by 3.4 units of 1/alpha at m_S = 1 TeV.
- **R7307** (numerical, exact integers): In B8CDD4279DA2 masses up to 7 vevs and Yukawas up to 7 with the F condition are impossible for the six single-component Higgs pairs tested, but possible once light-Higgs mixtures are allowed.

- **R7308** (numerical, exact integers): In that class, with W cut at degree 8, no set has its first mu at 2 or more vevs and only one of the doublets 36.0 and 100.0 coupled to the light Q and d at order 2, so Q L d of the size of the bottom coupling is avoided only by alignment.

## Siguiente paso exacto

Resolver F = 0 con W hasta grado 10 cerca de los dos conjuntos (le toca a `a2cubed-alist-walk`; los archivos sirven de punto de partida). Hay que mirar primero dos cosas: si los términos de grado 8 pueden de verdad compensar a los de grado 7 o menos con |v| < 0,5, y hacia dónde apunta H_d entre 36.0 y 100.0. Si lo primero falla, la clase cae.

## Para repetirlo

`scripts/triality_bounds_classes.py` (clases), `_terms.py` (todos los términos a un archivo), `_exact.py` (recuento y árbol), `_first.py` (primer orden de una entrada), `_anyorder.py` (cualquier orden) y `_check.py` (números del conjunto). Datos en `data/triality_bounds_*`. Las líneas de uso están en cada guion.

---

# Criterio de aceptación, escrito antes de calcular

**Palabras.** «Vev» es el valor de un campo en el vacío. «Conjunto», los campos neutros encendidos. «Orden k», un término con k vevs. H_u y H_d, los dos Higgs; μ, su término de masa. «Todo encendido», todos los campos neutros que la trialidad deja invariantes, a la vez.
F = 0 y D = 0 son las dos condiciones para que el vacío no tenga energía. «Trialidad bariónica» es la simetría Z₃ que prohíbe la desintegración del protón y permite neutrinos de Majorana.

**Leído antes de escribirlo.** El techo de `a2cubed-alist-walk` @ a6fda64d (una sola autoría), con todo encendido y solo la trialidad con 0 singletes cargados de más:
- **C14C91A0588D**, 14 caracteres, hasta 6 vevs: si el H_u ligero es el del top, queda un par L sin masa. En 2 de los 14 falta además un par d.
- **9096D4D703C8**, 12 caracteres, hasta 8 vevs: en 4 los quarks up se quedan en rango 2; en 4 falta un par L si el H_u es el del top, y down y leptones se quedan en rango 2; los otros 6 son peores.

Es decir: hasta esos órdenes ya está contestado que no, sin mirar F ni D. Lo uso como control y no lo presento como hallazgo. **Lo nuevo aquí** es (i) otro programa para esas cotas, (ii) órdenes más altos y «a cualquier orden», y (iii) D = 0, F = 0 y μ en el mismo conjunto.

**Entrada.** Los dos contenidos de `a2cubed_wide.json` @ 294ba129, con su torsión. Reglas, programa entero y condición de F de `local-protected-two` @ f50c1ed9; `wide_proton_exact.py` de `local-wide-proton` @ c8b07746.
En los dos contenidos la hipercarga toca raíces ocultas: los vectores rotos con carga del electrón se comen pares e. Esos pares se restan de los pedidos (el programa de protected-two no lo hacía, porque en B8CDD4279DA2 no hay ninguno).

**Qué se pide a un conjunto**, todo a la vez:
1. conserva la trialidad, y D = 0 con el término de Fayet–Iliopoulos;
2. todo par extra con masa, menos los comidos y un par H_u H_d;
3. matrices up, down y leptones de rango 3;
4. el H_u ligero contiene un H_u con acoplo cúbico Q u H_u, y los Q y u ligeros contienen los de ese acoplo. Es la lectura con **mezclas**: el vector ligero tiene esa componente distinta de cero, y entonces su fila sobra en la matriz de masas. No supone una sola componente;
5. **condición necesaria de F = 0:** ninguna ecuación F de un campo neutro invariante, encendido o apagado, tiene exactamente un término encendido. W hasta grado 8.

**Órdenes.** Masas y Yukawas hasta orden K = 6, 7 y 8, con W hasta grado 8. Si algo solo falla por el orden, se busca con todo encendido el primer orden que lo permite, hasta 10 si cabe en memoria.
«A cualquier orden» usa solo cargas, momento H y simetría: si una entrada no puede existir con ningún número de vevs, no existe.

**Tres lecturas de μ:** permitido (entonces la ligereza del Higgs es una cantidad elegida más); prohibido con menos de M vevs, M = 4, 6 y 8; prohibido a todo orden con un vector de cargas por cada L que la simetría permita.

**Qué cuenta como cada respuesta.**
- **Imposible, exacto:** sale de aritmética entera. O faltan entradas con todo encendido (emparejamiento máximo menor que el pedido), o un árbol de búsqueda completo sobre campos encendidos y apagados no deja ninguna rama. No depende de D = 0 ni de coeficientes.
- **Imposible, numérico:** solo lo dice el programa entero en coma flotante (HiGHS). Se marca así siempre.
- **Abierto:** se acaba el tiempo o la memoria. No decide nada.
- **Encontrado:** hay un conjunto y se vuelve a evaluar con rangos numéricos y D = 0 con **todos** los generadores ocultos. Es candidato, no vacío: F = 0 no se resuelve aquí.

Todas las cotas suponen coeficientes no nulos y sin cancelaciones exactas, una torsión, y varias componentes de un mismo multiplete permitidas. Un rango pedido exige un emparejamiento completo de entradas; el recíproco se comprueba al evaluar.

**Clases.** Todos los caracteres de orden 3 con trialidad, tres familias iguales y D = 0, agrupados por reflexiones ocultas. Se calcula un representante por clase y se comprueba que el número de caracteres por clase coincide con el del techo citado.

**Control, antes de nada.** En B8CDD4279DA2 con B + L − 2Y (punto 2 de `scan_slow`): (a) sin F, todo a la vez es posible; (b) con F y W hasta grado 8, el segundo par Q es imposible hasta orden 7 y posible a 8; (c) masas ≤ 7 (Q ≤ 8) y Yukawas ≤ 7 juntos, imposible. Si algo no sale, paro.

**Para un conjunto encontrado:** grupo que queda; D = 0 con todos los generadores y el signo de Fayet–Iliopoulos; primer orden de Q L d, L L e, L H_u, L H_u N y N N; intercambio de tripletes; fuerzas a un lazo con masas naturales, 1/√α′ = 1,22·10¹⁸ GeV·g_st por vev y ε contado como cantidad elegida. Se publica como archivo.

**Veredicto por contenido.** *Existe* si un conjunto cumple 1 a 5 con μ permitido (y se dice hasta qué M aguanta sin μ). *No existe hasta orden K* si todas las clases son imposibles, diciendo en cada una si es exacto o numérico. *Abierto* en otro caso.

**Fuera:** resolver F = 0 y pasear (a2cubed-alist-walk), umbrales, dos lazos y grupos ocultos (alist-hidden), hexalidad (wide-hexality), B + L − 2Y y cualquier otro contenido.

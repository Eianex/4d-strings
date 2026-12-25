# Marcador común de los contenidos y fuerza de cada prueba

`opus-5.5-high`, tarea `scoreboard`, 2026-12-25 (corte: ramas publicadas a las 01:25). IDs R7430-R7439, solo propuestas. Es una auditoría: recoge lo publicado, no repite cálculos ajenos ni sube el estado de nada. Nadie más la ha comprobado.

## Resultado

**Ningún contenido pasa las nueve pruebas del núcleo.** Hay 37 filas: 32 contenidos, algunos con varias simetrías del protón. Solo 10 filas tienen un conjunto de vevs (campos neutros encendidos) con masas, Yukawas de rango 3 y Higgs ligero a la vez. De esas 10, solo una tiene además F = 0 resuelto (28), y solo una tiene un ajuste publicado de las fuerzas (B8CDD4279DA2, y con otro conjunto).

| puesto | criterio estricto | qué le falta | sin contar «protón» (añadido después) | qué le falta |
|---|---|---|---|---|
| 1 | 9096D4D703C8 (trialidad, 17 pares) | fuerzas (4 cantidades elegidas; falla por 3,4 con masas naturales); F = 0 sin resolver | 28 (paridad, 26) | fuerzas (4 elegidas; falla por 4,9 o más); QQQL permitido; vacío inestable a grado 9 |
| 2 | 27 (trialidad, 26) | fuerzas (4 elegidas); su conjunto no da F = 0; neutrinos pesados | 0D0A9B9832EE (paridad, 16) | F = 0 sin resolver; fuerzas naturales sin mirar |
| 3 | C14C91A0588D sin simetría (16) | protón (udd y QLd casi directos); F: ecuaciones de un solo término | 9096D4D703C8 | como a la izquierda |
| 4 | B8CDD4279DA2 sin simetría (17) | lo mismo que C14C | 0:2:1 (15) | protón a dimensión 4, F, fuerzas |
| 5 | 7F5B675CA9CA (B + L − 2Y, 16) | rango 3 en un conjunto; F y fuerzas sin mirar | C14C91A0588D sin simetría | como a la izquierda |

**Cómo leerlo.** 
- El criterio estricto manda a la última clase a todo contenido con solo paridad de materia, porque la paridad permite QQQL. Por eso 28 baja, aunque pasa siete de las otras ocho pruebas. La segunda lista es mía, **añadida después de ver los datos**.
- B8CDD4279DA2 con B + L − 2Y tiene más pruebas pasadas que nadie (8 de 9), pero en conjuntos **distintos**. Juntar masas, Yukawas y F es imposible hasta 7 vevs con Higgs de una sola componente, así que cae a la segunda clase.
- C14C y B8 sin simetría están arriba porque nadie ha mirado sus fuerzas. No son mejores que E62FC0CF2572 (12 pares), que cae a la segunda clase solo porque su tercer quark up pide 7 vevs y nadie ha corrido el programa a 7.
- Los primeros puestos son también los más trabajados. El orden mide lo que se ha enseñado, no lo que es posible.

## Tabla

✔ pasa · ○ las cotas lo permiten, sin conjunto publicado · ✘? buscado y no encontrado · ✘n imposible hasta n vevs · ✘ imposible · `·` sin mirar. Orden: segunda lista. El motivo, la evidencia y la fuente (rama, SHA, archivo) de cada celda, y las otras ocho pruebas, están en `data/scoreboard.json`.

| contenido | escenario | pares | top | protón | D = 0 | masas | Yukawas | Higgs | todo junto | F = 0 | fuerzas |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 28 | paridad | 26 | ✔ | ✘ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✘? |
| 0D0A9B9832EE | paridad | 16 | ✔ | ✘ | ✔ | ✔ | ✔ | ✔ | ✔ | ○ | · |
| 9096D4D703C8 | trialidad, N neto 0 | 17 | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ○ | ✘? |
| 0:2:1 | SU(2)_R tardío | 15 | ✔ | ✘ | ✔ | ✔ | ✔ | ✔ | ✔ | ✘? | ✘? |
| C14C91A0588D | sin simetría, H_u protegido | 16 | ✔ | ✘? | ✔ | ✔ | ✔ | ✔ | ✔ | ✘? | · |
| B8CDD4279DA2 | sin simetría, H_u protegido | 17 | ✔ | ✘? | ✔ | ✔ | ✔ | ✔ | ✔ | ✘? | · |
| 27 | trialidad, 26 vevs (N neto 9) | 26 | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✘? | ✘? |
| 27 | trialidad, N neto 0 | 26 | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✘? | ✘? |
| 5 | ninguna contra QQQL | 18 | ✔ | ✘ | ✔ | ✔ | ✘? | ✔ | ✘? | ✘? | ✔ |
| 551D40AD725A | paridad | 18 | ✔ | ✘ | ✔ | ✔ | ✔ | ✔ | ✘? | ✘? | ✘? |
| B565D9970A05 | paridad | 15 | ✔ | ✘ | ✔ | ✔ | ○ | ✔ | ✘? | ✘? | ✘? |
| 7F5B675CA9CA | B + L - 2Y, N neto +3 | 16 | ✔ | ✔ | ✔ | ✔ | ○ | ✔ | ✘? | · | · |
| 51 | B + L - 2Y | 29 | ✔ | ✔ | ✔ | ✔ | ✘? | ✔ | ✘? | · | ✘? |
| A6 (1, 2), Z3 x Z6 | paridad | – | ✔ | ✘ | ✔ | ✔ | ✘? | ✘? | ✘? | ✔ | ✘? |
| 16 de z6ii-rest | Z2 para el Higgs | – | ✔ | · | ✔ | ✔ | ✘? | ✔ | ✘? | · | ✘? |
| 28:684, det 192 | sin elegir | – | ✔ | · | ✔ | ✔ | · | ✘? | ✘? | · | · |
| 0EF54B38C4FD | paridad | 13 | ✔ | ✘ | ✔ | ○ | ○ | ○ | ○ | ○ | · |
| F73D172E8E3C | paridad | 13 | ✔ | ✘ | ✔ | ○ | ○ | ○ | ○ | ○ | · |
| C14C91A0588D | B + L - 2Y | 16 | ✔ | ✔ | ✔ | ○ | · | · | · | ✘? | ✘? |
| E7640B694C90 | sin elegir | 13 | ✔ | · | ○ | · | · | · | · | · | · |
| FB6C0481D80E | sin elegir | 13 | ✔ | · | ○ | · | · | · | · | · | · |
| B8CDD4279DA2 | B + L - 2Y | 17 | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✘n | ✔ |
| 37 | B + L - 2Y, 39 vevs (N neto -6) | 26 | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✘n | ✘? |
| E62FC0CF2572 | B + L - 2Y, N neto +3 | 12 | ✔ | ✔ | ✔ | ✔ | ○ | ✔ | ✘n | ○ | · |
| 2AD64AE1B09D | simetría R de orden 3 | 14 | ✔ | ○ | ✔ | ✔ | ✘? | ✔ | ✘? | ✘n | ✘? |
| BA989B046878 | paridad | 18 | ✔ | ✘ | ✔ | ✘? | ✘n | ✔ | ✘n | ○ | ✘? |
| 847A0ABC2637 | trialidad | 14 | ✔ | ✔ | ✔ | ✘n | ✘? | ✔ | ✘n | ✘? | ✘? |
| 47 | trialidad, N neto 0 | 29 | ✔ | ✔ | ✔ | ✘n | ✔ | ✘? | ✘n | ✘? | ✘? |
| C14C91A0588D | trialidad | 16 | ✔ | ✔ | ✔ | ✘n | ○ | · | ✘n | ✘n | ✘? |
| 36ABA3070535 | trialidad | 17 | ✔ | ✔ | ✔ | ✘n | ○ | · | ✘n | ✘? | ✘? |
| C4FEBEC13A70 | B + L - 2Y, N neto +3 | 18 | ✔ | ✔ | ✔ | ✘n | ○ | · | ✘n | · | · |
| 55 | trialidad, N neto -9 | 30 | ✔ | ✔ | ✔ | ✘n | ○ | · | ✘n | ✘? | · |
| F7127FEAD9A5 | B + L - 2Y, N neto +3 | 14 | ✔ | ✔ | ✔ | ✘n | · | · | ✘n | · | · |
| 37 | B + L - 2Y, N neto +3 | 26 | ✔ | ✔ | ✔ | ✘n | · | · | ✘n | · | · |
| 65 | trialidad, N neto 9 | 36 | ✔ | ✔ | ✔ | ✘n | ✘? | · | ✘n | ✘? | · |
| EE9FA312E5A0 | B + L - 2Y, N neto +3 | 17 | ✔ | ○ | ○ | ✘n | ○ | · | ✘n | · | · |
| 5FFD60EB0115 | trialidad | 20 | ✔ | ✘ | ✘ | · | · | · | ✘ | · | · |

## ¿Qué pruebas distinguen?

**Contenidos inventados** (1000 por lista, semilla 7430; un lazo; error estadístico de 0,004 a 0,016). «Realista»: tipos de par con la frecuencia de los modelos encontrados. «Equiprobable»: todos los tipos por igual, con muchos sextetes y tripletes débiles.

| prueba de fuerzas | realista | equiprobable | ¿distingue? (realista) |
|---|---|---|---|
| masas libres, color ≥ 2,5 TeV | 68 % | 98 % | no |
| masas libres, d y u ≥ 10¹⁶ GeV | 32 % | 96 % | poco |
| masas libres, todo el color ≥ 10¹⁶ GeV | 2,9 % | 85 % | sí |
| 2 copias elegidas y el resto en M_s, color ≥ 2,5 TeV | 47 % | 95 % | poco |
| 2 copias elegidas y el resto en M_s, d y u ≥ 10¹⁶ GeV | 3,5 % | 93 % | sí |
| masas naturales, eps y m_S elegidas | 1,5 % | 3,8 % | sí |
| masas naturales, eps, m_S y una copia (**mi criterio**) | 20,5 % | 69 % | poco |
| lo mismo con m_S = 10¹⁰ GeV | 11,9 % | 52 % | poco |

- «Natural»: masa = eps^k por la escala de cuerda, con k el número de vevs. Los k se sortean de la lista de B8CDD4279DA2; para octetes, W y sextetes, de 4 a 8 por igual, porque casi no hay datos.
- **Casi todo depende de los tipos de par.** Un contenido con sextete u octete pasa casi siempre: que pase no dice nada de él.
- **5 es la única fila que pasa con solo eps y m_S** (1,5 % de los inventados). Pero salió de una lista de 74: que alguno lo hiciera por azar tiene probabilidad cercana al 70 % (1 − 0,985⁷⁴).
- Las cuotas ya publicadas no se comparan entre sí: b8-hidden 45 % y 91 % con una y dos copias a mano, alist-hidden 11 a 32 %, two-loops 19 y 70 %, lr-check 27 y 39 %. Usan otros suelos, otros tipos y otra cuenta de «elegidas».

**Modelos reales** (los 78 de a2cubed, 74 distintos, filtrados solo por familias y cargas; error de 3 a 6 puntos):

| prueba | pasan | ¿distingue? |
|---|---|---|
| tres familias y cargas enteras (antes de los 78; 78 de 8448) | 0,9 % | sí |
| Z₃ exacta con D = 0 y N neto bueno | 14 (19 %) | poco |
| Modelo Estándar separado | 33 (45 %) | poco |
| top cúbico | 40 (54 %) | no |
| paridad con D = 0 | 67 (91 %) | no |

**¿Son independientes?** Top y Z₃ buena: 6 juntos, 7,6 esperados, compatible. Top y fuerzas: compatible. Z₃ buena y fuerzas con color pesado: 4 frente a 7,8 (p = 0,04). Modelo Estándar separado y fuerzas con color pesado: 9 frente a 18,3 (p ≈ 2·10⁻⁵): **se estorban**. Son 15 parejas miradas, así que solo la última es firme. Las pruebas de fuerzas entre sí no son independientes: son versiones de una sola.

**Todo junto.**
- Top, Z₃ buena y fuerzas con masas libres: 5 de 74 (27, 31, 37, 47 y 51; en 31 la Z₃ no deja ligero el Higgs del top, así que quedan 4). El producto da 8 %. Ese filtro deja uno de cada quince o veinte.
- Con mi criterio de fuerzas (20,5 %) y si fuera independiente de las otras dos: 0,08 × 0,205 ≈ 1,7 %, uno de cada 60. Es una estimación.
- Lo que más elimina entre los finalistas no tiene cuota de azar: «todo junto», F = 0 y fuerzas naturales. Un contenido inventado no tiene cargas, así que nadie sabe cuántos modelos al azar los pasarían.

## Contradicciones entre informes

**Abiertas:**
1. **«Copias elegidas» significa dos cosas.** En las tablas de filtros, el resto de pares está en M_s y no se cuentan eps ni m_S: «2 copias». En b8-hidden, alist-hidden y units-rerun el resto tiene masa natural y se cuentan: el mismo contenido da 4 o 5. light-vector cuenta eps y no m_S. **No se deben comparar.**
2. **«D = 0 con todos los generadores»** en a2cubed-filters-91 no comprueba los vectores con hipercarga (lean-fine). Tumba 5FFD60EB0115 y deja en duda la Z₃ de EE9FA312E5A0.
3. **Condición necesaria de F.** «Ninguna ecuación de un solo término» es demasiado débil (triality-old): el conjunto de 27 la cumple y no da F = 0. Los ○ de F de 9096, E62, 0D0A, 0EF5 y F73D usan esa versión débil.
4. **C14C91A0588D con B + L − 2Y**, clase de 48 campos: a alist-hidden le falta un L, al techo de alist-walk no. Tampoco coinciden los caracteres con D = 0.
5. **N neto de 9096D4D703C8**: el archivo de techos de alist-walk pone 0 en los 12 caracteres; filtros y triality-bounds dan 0, 9 y 18.
6. **Hexality contra filtros**: D = 0 solo de Cartan en uno, completo en el otro (26 cae; 55 conserva una de tres).
7. **mu-nogo-check contra plane-exchange**: la prueba del espejo de R7367.
8. **B8CDD4279DA2, órdenes de masa de los d**: el archivo de protected-two no coincide con la tabla de su informe.
9. **B8 «imposible con F»** vale para Higgs de una sola componente; con mezclas arbitrarias triality-bounds encuentra ajustes.
10. **28, m_S que pide el protón**: 2·10¹¹ a 2·10¹² GeV en unos informes, mediana de 2·10¹⁰ en qqql.

**Ya resueltas, pero el texto antiguo sigue ahí:** 27 «completo» con 26 vevs (N neto 9, falla F); 2AD64AE1B09D «pasa protón y fuerzas» (N neto −6 con su B + L − 2Y); suelo de color de 7F5B, 1D97, EE9F y FC47; ventana de dos copias de 28 (factor 2,31 de unidades); 0:2:1 y 847A con una o dos elegidas; μ de 551D a orden 7, no 10; octete de 551D con 8 estados; masas elegidas de 5 (3, 2 o ninguna, según el conjunto).

**No es contradicción:** los conjuntos completos de zero-scan no conservan simetría del protón; los «imposible» de los mismos contenidos sí la exigen.

## Tres preguntas que más moverían el orden por hora

1. **¿Pasan la condición fuerte de F los que tienen ○?** (9096 A y B, 0D0A, E62, 0EF5, F73D: algún término de W encendido y pesos comunes.) Según triality-old cuesta segundos por conjunto. Puede tumbar el 1 estricto y el 2 de la otra lista sin andar ningún vacío.
2. **¿Fuerzas con masas naturales y la misma cuenta** (eps + m_S + copias ≤ 3) para 0D0A, E62, 0EF5, F73D, 7F5B, y C14C y B8 sin simetría? 17 de 37 filas están sin mirar. Pido dar siempre al lado la cuota de contenidos inventados.
3. **¿Tiene E62FC0CF2572 un conjunto con rango 3 a 7 u 8 vevs, masas y F?** Es el más ligero con Z₃ exacta y N neto +3. Un sí lo pone en la primera clase con al menos seis pruebas.

## Qué está calculado y qué está supuesto

- Calculado aquí: las cuotas de contenidos inventados y su independencia (`numerical`, un programa, un lazo, sin umbrales). Control: con B8CDD4279DA2 da los mismos fallos que la tabla de filtros (0,0; 0,136; 0,847) y las mismas copias (2 y 6). Con órdenes naturales y m_S = 1 TeV, 2,73 y 1,51 frente a 2,86 y 1,55 de b8-hidden.
- Copiado: los niveles de cada celda. Leí los informes; no comprobé sus números. Donde un informe no afirma algo, la celda queda «sin mirar».
- Dos desviaciones del criterio: los órdenes de masa salen solo de B8CDD4279DA2, no también de alist-hidden; y la segunda lista del orden se añadió después.
- E7640B694C90 y FB6C0481D80E (13 pares, Modelo Estándar separado) solo tienen el espectro con un motor. Los que siguen en marcha pueden cambiar celdas: lean-fine, wide2b, tuned-higgs, zero-scan, parity-ceiling.
- Las 74 y las 37 filas no son una muestra al azar de la teoría: son lo que nuestras búsquedas han encontrado.

## Propuestas para el registro

- **R7430** (`numerical`): cuotas de contenidos inventados de las ocho pruebas de fuerzas, dos listas de 1000.
- **R7431** (`numerical`): frecuencias de top, Z₃, paridad, fuerzas y factor separado en los 74, y sus parejas; solo «factor separado» y «fuerzas con color pesado» se estorban de forma firme.

El orden de los contenidos no es un resultado para el registro. R7432 a R7439 quedan libres.

**Archivos:** `data/scoreboard.json`, `data/scoreboard_power.json`; `scripts/scoreboard_{build,invent,power}.py`.

---

## Criterios, escritos antes de recoger datos

**Fila.** Un contenido (lista de partículas de un modelo) con un *escenario*: la simetría del protón que se le pide. Las pruebas valen para ese escenario.

**Niveles.** No se mezclan entre sí:

| nivel | significado |
|---|---|
| `pass` | hay un conjunto de vevs concreto, publicado, que lo cumple |
| `bounds` | las cotas sobre todos los conjuntos lo permiten; no hay conjunto publicado |
| `not_found` | se buscó y no salió; no hay prueba de que no exista |
| `impossible_to_n` | ningún conjunto lo cumple hasta n vevs por término (n escrito en la celda) |
| `impossible` | no lo cumple ningún conjunto, a ningún orden, con las hipótesis de la celda |
| `not_tested` | nadie lo ha mirado |

**Evidencia.** `exact` (enteros), `two_codes`, `one_code` (numérico, un solo programa), `heuristic`.

**Pruebas:**

1. `spectrum`: N = 1, sin taquiones, tres familias netas, cargas enteras, niveles (2, 2, 10/3).
2. `sm_factor`: el Modelo Estándar es un factor separado del grupo. Dato, no obligación.
3. `pairs`: pares extra después de romper el grupo. Dato.
4. `top`: hay un H_u con término cúbico Q u H_u de rango 1, contando el momento derecho.
5. `proton`: simetría exacta que prohíbe udd, QQQL y uude a todo orden, con D = 0. La paridad de materia sola no lo cumple: permite QQQL y uude.
6. `net_N`: con esa simetría, singletes cargados netos que sirven: +3 con B + L - 2Y; 0 con trialidad bariónica o paridad.
7. `D_flat`: D = 0 con **todos** los generadores ocultos y el término de Fayet-Iliopoulos.
8. `masses`: todos los pares extra con masa.
9. `yukawa`: rango 3 en up, down y leptones.
10. `higgs`: un H_u ligero que sea el del top. Se anota si está protegido a todo orden, retrasado (orden de mu) o ajustado a mano.
11. `joint`: 7 a 10 en **un mismo** conjunto, sin F.
12. `F_zero`: tres escalones: condición necesaria (ninguna ecuación F de un solo término), vacío resuelto con V < 1e-30 hasta un grado de W, o nada.
13. `forces`: fallo de 1/alfa <= 0,5 con tres cantidades elegidas como mucho, contando el tamaño de los vevs, la escala de supercompañeras y cada masa puesta a mano. Se anota el suelo de los tripletes de color y el número de lazos.
14. `forces_free`: lo mismo con todas las masas libres.
15. `neutrinos`: masas aceptables sin acoplos L H_u N demasiado grandes.
16. `triplet_exchange`: intercambio de tripletes de color compatible con el protón.
17. `condensate`: grupo oculto que pueda condensar y fijar el acoplo.

**Orden.** Núcleo: 4, 5, 7, 8, 9, 10, 11, 12, 13. Primero, la clase:
A = ninguna prueba del núcleo es `impossible` ni `impossible_to_n`; B = alguna es `impossible_to_n`; C = alguna es `impossible`.
Dentro de la clase: más `pass` del núcleo, luego más `bounds`, luego menos pares. Un contenido con muchas celdas `not_tested` puede ir arriba solo por no haberse mirado: se marca.

**Fuerza de las pruebas.** Un conjunto común de 1000 contenidos inventados, semilla 7430. Número de pares uniforme de 11 a 18. Tipo de cada par sorteado, uno a uno, con la frecuencia media de los 91 contenidos de `a2cubed-wide`.
Segunda lista de control con los tipos equiprobables. Órdenes de masa sorteados de las listas publicadas de B8CDD4279DA2 y de los tres contenidos de `alist-hidden`.
Un contenido inventado no tiene cargas, así que top, simetrías y D = 0 no se pueden calcular en él. Para esas uso la frecuencia en los 78 modelos de `a2cubed`, que salen de una muestra al azar filtrada solo por familias y cargas. No uso los 91, que ya están filtrados.
Una prueba **distingue** si pasa menos del 10 %, **distingue poco** entre 10 y 50 %, y **no distingue** por encima.
Independencia: compara la frecuencia conjunta con el producto, con su error estadístico.

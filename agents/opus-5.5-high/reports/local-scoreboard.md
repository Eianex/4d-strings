# Marcador común de los contenidos y fuerza de cada prueba

Tarea `scoreboard`, propuestas R7430-R7439. Es una auditoría: no rehace cálculos ajenos ni sube el estado de nada.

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

**Decisión de la construcción en 4D:** ninguna cambia todavía. M46 y M47 no sirven de base tal como están, y eso ya es seguro por cargas. Un desplazamiento de orden 3 sí puede arreglar su fallo, pero solo lo he visto con k_Y = 5/3. La tarea se cerró a medias por orden del propietario (LEY CENTRAL 26 → 10 → 4).

# Hijos de M46 y M47 con B−L roto (R10680–R10699), resultado parcial

Fecha: 29-12-2026. `opus-5.5-high` (Opus 5.6), sin revisión. k_Y es el peso de la hipercarga frente a las otras dos fuerzas. Un «valor» es el de un campo neutro en el vacío. «Par» e «impar» se refieren a la paridad de materia. «Copias» son dos campos con las mismas cargas.

## 1. Qué queda establecido

1. **M46 y M47 no pueden romper B−L con ninguna paridad de materia** (numerical, lista completa). Hay 524 288 paridades posibles en cada una. Tratan bien a la materia conocida 384 en M46 y 768 en M47. En todas queda un U(1) sobre esa materia, aunque se enciendan todos los neutros pares. Redefinir la paridad con otro U(1) no ayuda.
2. **Por qué.** En las paridades de partida, los neutros tienen B−L igual a 0 o a ±1. Los de ±1 son los neutrinos derechos, y son impares. Hay 31 en M46 y 33 en M47 en la asignación principal.
3. **Un hijo de M46 pasa los filtros por cargas menos el de las cargas fraccionarias** (numerical). Lo llamo C1 (apartado 3).

## 2. Qué fase de orden 3 puede arreglarlo (heuristic)

1. Un campo nuevo N′ de un sector añadido cumple que tres copias suyas suman una carga de la cuerda madre.
2. Por eso su B−L puede ser un número de tercios: 1/3, 2/3, 4/3.
3. Su paridad es la de esas tres copias. Con B−L = 2/3, tres copias suman 2, que es par.
4. Un valor así rompe B−L y conserva la paridad de materia. Tres valores bastan para una masa de Majorana.

Supone que la materia conocida conserva su B−L al pasar al hijo. No he comprobado si C1 funciona por este mecanismo.

## 3. El hijo C1 de M46

| Prueba | Resultado |
|---|---|
| k_Y | 5/3 |
| Grupo oculto | SU(2) × SU(4)³ |
| Parejas extra de tipo d | 3 |
| Dobletes H_u, con el ligero | 4 |
| B−L y demás U(1) sobre la materia | todos rotos; tres masas de Majorana permitidas |
| D = 0 | sí, con 76 neutros pares encendidos |
| Parejas de más sin masa permitida | ninguna |
| Valores para la 1.ª, 2.ª y 3.ª masa de quark u (H 108) | 1, 2 y 3 |
| Lo mismo para d (H 288) | 2, 3 y más de 3 |
| Lo mismo para leptones (H 288) | 1, 3 y más de 3 |
| Anomalías | por debajo de 10⁻¹¹ |
| **Cargas fraccionarias** | 88 estados. Dos SU(4) ocultos podrían confinarlas, pero en las 2 paridades probadas con esos grupos enteros quedan parejas sin masa |

- **Es el único visto con las tres masas de u en escalones distintos.** El primer obstáculo son las cargas fraccionarias sueltas.
- **No está probado:** fuerzas, protón, neutrinos, μ, F = 0. No hay vacío.
- Un segundo hijo, con grupo oculto SU(2)⁴ × SU(5), tiene un top cúbico solo. Falla porque sus leptones no tienen masa con hasta tres valores y sus cargas fraccionarias no se pueden confinar.

## 4. Impuesto y deducido

| Pieza | Estado | Contraejemplo |
|---|---|---|
| Giro (1/6, 1/6, 1/3), retículo, V de M46 y M47, un desplazamiento de orden 3 | IMPUESTO | – |
| k_Y ≤ 1,70 (antes 1,665), D = 0, paridad de materia | IMPUESTO | – |
| B−L sin romper en M46 y M47 | DEDUCIDO | un neutro par con B−L; no existe entre los campos sin masa |
| Existe un hijo con B−L roto y un solo quark u pesado | DEDUCIDO por cargas | – |

**Libro de cuentas.** Elegidos: madre, desplazamiento, dirección de Y, paridad. Reproducidos: ninguna medida. Reservados: ninguno.

## 5. Qué queda sin decidir

- **La lista está muy incompleta.** De M46 se miraron unas 120 000 clases de 1 637 578 (contando una de cada par opuesto), un 7 %, y no son una muestra al azar. Salieron 31 749 hipercargas. El filtro se paró antes de llegar a 100 contenidos. **M47 no se ha mirado.**
- **De los contenidos filtrados, 18 rompen B−L para alguna paridad, C1 entre ellos, y los 18 tienen k_Y = 5/3.** No es una regla: k_Y = 5/3 es también la mayoría de la lista (25 192 de 31 749). El tope anterior de 1,665 dejaba fuera ese valor.
- En esos 18 solo se probó D = 0 en las 16 paridades con más campos pares. C1 no aparece con ese tope y sí al mirar 146. **Un «no» de esa lista no es definitivo.**
- No se ha tocado el carácter de orden 3 ni el paso 3 del encargo.

## 6. Correcciones y avisos

- La estimación de «una hora por madre» se queda corta: M46 tiene 3,3 millones de clases y M47 2,2 millones, frente a 1,4 de M42.
- **Ahorro nuevo:** un desplazamiento y su opuesto dan las mismas cuerdas. `one_heavy_child.cpp` admite ahora un sexto argumento que mira solo uno de los dos. Comprobado con otro programa en 8 casos al azar.
- `m43_proton.py` admite un mínimo por campo (`LOW`), vacío por defecto. No he repetido M43 tras el cambio.
- **`m46_tests.py` está escrito y no se ha ejecutado nunca.** Haría fuerzas, protón y neutrinos de un hijo.

**Comprobado:** `m46_parity.py`, los 8 pares de desplazamientos opuestos, las anomalías de los 18 contenidos y `ruff`. Sin pytest ni Lean.

## 7. Títulos propuestos

- **R10680** (numerical): In M46 and M47 every order-2 element of the torus with the right counts of known matter leaves a U(1) on that matter with all parity-even neutral fields on: B - L cannot be broken.
- **R10681** (numerical): One order-3 child of M46 with k_Y = 5/3 and hidden SU(2) x SU(4)^3 has D = 0, no U(1) on known matter, three Majorana masses, all extra pairs massive by charges, and up masses at one, two and three values; its fractional charges are not confined.
- **R10682** (symbolic, checked in 8 cases): The added shifts d and -d give the same three strings.

Libres: R10683–R10699.

## 8. Estados para el mapa

- **M46, M47:** apartados como base, en reserva como madres: B−L no se rompe con ninguna paridad.
- **C1:** abierto: pasa por cargas, con cargas fraccionarias sueltas.

## 9. Siguiente paso, si se retoma

Ejecutar `m46_tests.py` sobre C1 (`m46_children.json`) con m_S = 10¹⁰ GeV y gauginos a 3 TeV, y buscar una paridad que deje enteros los dos SU(4). Antes de seguir con la lista, bajar el tope de cada búsqueda de 100 000 a 5 000 pasos: M46 entera costaría cerca de media hora más el filtro.

## Nota al integrar (29 de diciembre, integración 58)

En C1, D = 0 y «B−L roto» están mirados solo por cargas. Hay que repetirlos con todos los generadores ocultos (R10642) antes de ejecutar `m46_tests.py`. El resultado sobre M46 y M47 no cambia: es una negativa por cargas.

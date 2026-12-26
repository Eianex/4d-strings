# Vacíos para los ocho contenidos nuevos de la lista corta

Tarea `a2cubed-alist-walk`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7220–R7228. Los criterios, escritos antes de calcular (dc30d399), están al final sin cambios.

## Resultado

**Ningún contenido pasa. Tampoco hay un «casi».** De los ocho, solo C14C91A0588D tiene vacíos con F = D = 0 y todos los pares extra con masa, y solo con W cortado en grado 7: al añadir el grado 8 el vacío se mueve entero y vuelven a quedar pares sin masa.
Las tres fuerzas fallan en todos los vacíos (6,3 en 1/α en el mejor; el límite es 0,5) y los neutrinos salen entre 10⁵ y 10⁷ eV.

| contenido | techo (todo encendido, hasta 8 vevs) | paseo | veredicto |
|---|---|---|---|
| C14C91A0588D | B + L − 2Y pasa (27 caracteres); trialidad cae: falta un par L | vacíos a grado 7; a grado 8 no aguantan | no encontrado |
| 7F5B675CA9CA | pasa (3 caracteres) | ningún punto con F = D = 0: V ≥ 5·10⁻⁵ en grados 3 a 8 | no encontrado |
| FC476E787E1E | pasa en 9 caracteres, solo con 7 u 8 vevs | no hecho | abierto |
| 36ABA3070535 | cae: falta un par L (o dos e) con el H_u del top | – | cae en el techo |
| 9096D4D703C8 | cae: up de rango 2, o falta L y down y leptones de rango 2 | – | cae en el techo |
| EE9FA312E5A0 | cae: falta un par L con el H_u del top | – | cae en el techo |
| C4FEBEC13A70 | cae: faltan un d y un e (y un L con el top) | – | cae en el techo |
| 1D979620E344 | cae: faltan 3 d, un e y un L; el H_u libre no tiene top | – | cae en el techo |

«Cae en el techo» vale hasta ocho vevs, con una torsión y con mi único programa. No es «imposible».

## Comparación con el mejor vacío del contenido 28

C14C91A0588D: mediana de cinco sorteos de W (semillas 11 a 15, clases de 46 campos, líneas 154 y 177 del techo), cada uno con doce sorteos de masas. Masas en GeV con 1/√α′ = 1,37·10¹⁸ GeV.

| punto | contenido 28, grado 8 | C14C91A0588D, grado 7 | C14C91A0588D, al añadir el grado 8 |
|---|---|---|---|
| 1. F = 0 | hasta grado 8; no aguanta el 9 | **hasta grado 7** (casi) | el vacío se desplaza 0,22 a 0,26, tanto como su vev mayor |
| 2. μ | 8·10¹¹ GeV (casi) | 5·10⁻³ a 7·10⁴ GeV (pasa) | pasa |
| 3. peso del H_u del top | 1,00 | 1,00 | 1,00 |
| 4. pares de color | – | todos; d más ligero 8·10¹¹ a 4·10¹³; Q 3·10¹⁵ a 10¹⁶ | falta uno en 9 de 10 |
| 5. pares e | – | todos; el más ligero 6·10⁷ a 2·10¹¹ | faltan dos o más en 10 de 10 |
| 6. pares L | – | todos; el más ligero 5·10¹¹ a 7·10¹³ | falta uno o más en 9 de 10 |
| 7. fuerzas, fallo en 1/α | 6,3 | **6,3 a 9,1** (falla) | 15 a 24 |
| 8, 9. protón | dim. 5 con m_S 3·10⁸; dim. 6 al 33 % | prohibido por la Z₃ exacta | igual |
| 10. up | up/top 3·10⁻⁸ | pasa: charm/top 6·10⁻⁵ a 0,02; up/top 3·10⁻⁶ a 10⁻⁴ | rango 3 en la mitad |
| 11. down | bottom/top 0,59 | **bottom/top 2,2 a 3,1** (casi: rango 3) | rango 3 en la mitad |
| 12. leptones | tau/bottom 0,69 | tau/bottom 1,4 (pasa) | pasa en 5 de 10 |
| 13. neutrino más pesado | no medido | **10⁵ a 10⁷ eV** (falla) | falla |
| total de 1 a 12 | 8 pasan | 9 pasan, 2 casi, 1 falla | 4 o 5 pasan |

- Quitando 8 y 9, que aquí salen gratis por simetría: 7 de 10 frente a 6 de 10 del contenido 28. No es una mejora real: el fallo de las fuerzas es el mismo y la estabilidad es peor (se pierde un grado antes).
- y_t en la unidad de cuerdas: 0,23 a 0,32.

## Qué se calculó

1. **Techo** (`a2cubed_alist_ceiling.py`, datos `a2cubed_alist_ceiling_6.jsonl` solo C14C91A0588D y `_8.jsonl` los otros siete). Todos los singletes invariantes encendidos, todas las reglas, hasta 6 y 8 vevs. Los pares e que se comen los vectores rotos se restan (2 en C14C91A0588D, 1 en 36ABA3070535, 9096D4D703C8, EE9FA312E5A0 y 7F5B675CA9CA).
   Solo cuenta como H_u del top el de acoplo cúbico de rango 1; el del sector (4,0) de C14C91A0588D y 36ABA3070535, de rango 2, se rechaza.
2. **Soportes** (`a2cubed_alist_flat.py`): programa entero con D = 0, F = 0 término a término hasta grado 6, todo U(1) roto, un emparejamiento de masas para cada par con el H_u del top fuera, par Q sin masa de 1 a 3 vevs, y cada N con acoplo L H_u N de 3 vevs o menos con masa.
   Clase de 46 campos de C14C91A0588D: con masas de 4 vevs o menos quedan al menos un d, cuatro e y un L sin masa (cota del programa, numérica); con 6 vevs caben todos (conjuntos de 19 a 28 campos). Pidiendo además F = 0 término a término hasta grado 8 quedan dos d, dos e y dos L (cota 60,6 de 61,9; numérica, 146 s).
3. **Vacíos** (`a2cubed_alist_walk.py`): desde cada soporte se resuelve F = D = 0 a grado 6 y se sube de grado en grado. D lleva **todos** los generadores ocultos neutros, no solo el Cartan; W es invariante bajo las raíces ocultas entre campos neutros. No se usó ningún «punto exacto» de `a2cubed_wide.json`.
   Se exige V < 10⁻²⁹ (los guardados tienen de 10⁻³³ a 10⁻³¹) y los vevs menores que 10⁻⁹ se ponen a cero. Con el umbral 10⁻²⁰ que usé al principio salían masas falsas del tamaño de √V: esos vacíos están descartados.
   A grado 7, de 14 soportes por sorteo salen de 31 a 44 vacíos con los 14 U(1) y los 18 generadores ocultos rotos y todos los pares con masa. A grado 8, en 300 s y una semilla, ninguno conservó todos los pares: o V no baja de 10⁻²⁸, o quedan de 4 a 9 pares sin masa.
4. **Paseo** por las direcciones planas, 200 s por sorteo. Baja el coste poco (de 9,4 a 8,8): el fallo de las fuerzas no se mueve de 6 a 9.
5. **Paso a grado 8** de los cinco vacíos, con dos sorteos de los términos nuevos cada uno: los diez se resuelven (V < 10⁻²⁹), pero lejos del punto de partida y con pares sin masa. El primer término de W hecho solo con los vevs encendidos es de grado 4 en tres vacíos; en dos no hay ninguno hasta grado 7.
6. **Neutrinos.** Con B + L − 2Y son de Dirac. Masas de los N hasta 8 vevs; los N que se comen los vectores ocultos con carga Z₃ se quitan (3 pares). Los espacios nulos se hacen por pivotes; una comprobación con 40 cifras da los mismos tres valores a 10 cifras.
   L H_u N existe sin ningún vev y con uno, así que hay acoplos de 10⁻⁵ a 10⁻⁴ para los N ligeros. Bajarlos a 10⁻¹² pediría prohibirlos con otra simetría.
7. **7F5B675CA9CA**, clase de 48 campos y N neto 12: cientos de arranques por grado, V nunca por debajo de 5·10⁻⁵; con una componente por multiplete, F = 0 término a término es imposible desde grado 3 (programa entero, numérico).

## Acuerdo con los resultados de la hermana (un código cada uno)

- **36ABA3070535:** de acuerdo con `local-wide-proton` y `local-alist-hidden`. Falta un par L con el H_u del top hasta 8 vevs (clases de 45 y 49 campos) y dos e en la de 35.
- **7F5B675CA9CA:** mi techo lo deja pasar, como el suyo; el paseo no halla vacío, que es compatible con su resultado de que simetría, masas hasta seis vevs y H_u protegido se excluyen.
- **1D979620E344:** de acuerdo (3 d, un e y un L).
- **C14C91A0588D y 9096D4D703C8 con trialidad** (`local-triality-bounds`): de acuerdo hasta donde llego (6 y 8 vevs). No he paseado ninguna clase con trialidad.
- **C14C91A0588D, B + L − 2Y, 46 campos:** de acuerdo con `local-alist-hidden` (todo par pesa).
- **Diferencia 1, clase de 48 campos.** En mi tabla, el doblete H 73.2 solo recibe masa de L 73.0 y L 73.1, a 6 vevs. Los tres son componentes del mismo multiplete oculto. Mi techo cuenta entradas por componentes y no impone las relaciones no abelianas ocultas en los acoplos de materia, que solo pueden bajar el rango.
  Lo más probable es que esa entrada se anule y que ella tenga razón (*heuristic*: no lo he calculado). No cambia nada aquí: los vacíos son de la clase de 46.
- **Diferencia 2, D = 0 en las clases de 38 y 40 campos.** Mis 43 caracteres de C14C91A0588D tienen una solución racional exacta de la parte de Cartan con los 14 U(1) rotos (37 de 38 y 39 de 40 campos encendidos). Los puntos están en `a2cubed_alist_flatcheck.json` para comprobarlos por sustitución (*symbolic*, fracciones exactas).
  No sé por qué su prueba los rechaza; puede que su clase de 38 campos sea otra (cuenta 20 caracteres, yo 12). En la práctica no sirven: con F = 0 no pasé de 11 de 14 U(1) rotos en esa clase.

## Estado de cada afirmación

- Techos, cotas del programa entero, vacíos, masas y fuerzas: *numerical*, un solo programa (el mío), sin segundo motor. Semillas fijas; V < 10⁻²⁹.
- D = 0 de Cartan de los 43 caracteres: *symbolic*.
- «El grado 8 deshace los vacíos de grado 7»: *numerical*, 10 de 10 casos. No es prueba de que no exista un vacío bueno a grado 8.
- Explicación de la diferencia 1: *heuristic*.

## Límites

- Una sola torsión por contenido. W hasta grado 8 con coeficientes sorteados de tamaño uno (los cúbicos, con su módulo); sin cancelaciones exactas.
- Los acoplos de materia no llevan impuesta la invariancia bajo las raíces ocultas (sí W entre campos neutros y los términos D). Puede bajar rangos; no subirlos.
- Fuerzas a un lazo con el desplazamiento medio de dos lazos, sin umbrales de cuerda (los de `local-alist-hidden` cambian 0,2 como mucho).
- Yukawas hasta 8 vevs, L H_u N hasta 8, m_S libre de 2,5 TeV a 10¹² GeV.
- El paseo final es corto (200 s por sorteo) por el reparto de la máquina. Las clases de 48 y 52 campos de C14C91A0588D no se pasearon: en ellas no pasé de 12 de 14 U(1) rotos.
- FC476E787E1E no se miró más allá del techo. El código de trialidad del paseo (neutrinos por W″, punto 14) no se ha ejecutado en ningún caso real.

## Títulos propuestos para el registro (solo propuestas)

- R7220: Ceiling test of eight short-list a2cubed contents with all invariant singlets on: only C14C91A0588D (B+L−2Y), 7F5B675CA9CA and FC476E787E1E survive up to eight vevs (numerical)
- R7221: 36ABA3070535, 9096D4D703C8, EE9FA312E5A0, C4FEBEC13A70 and 1D979620E344 leave a pair massless or a Yukawa below rank 3 in every flat character up to eight vevs (numerical)
- R7222: C14C91A0588D with B+L−2Y has F = D = 0 vacua at degree 7 with all hidden generators broken and every extra pair massive (numerical)
- R7223: Those vacua miss gauge unification by 6.3 to 9.1 in 1/alpha and give Dirac neutrinos of 1e5 to 1e7 eV (numerical)
- R7224: Adding the degree-8 terms moves each of those vacua by its own size and leaves pairs massless, 10 of 10 draws (numerical)
- R7225: No F = D = 0 point found for 7F5B675CA9CA in its 48-field class at degrees 3 to 8 (numerical, search)
- R7226: Supports of C14C91A0588D: masses within four vevs leave at least one d, four e and one L massless; within six vevs none (numerical, integer programme)
- R7227: Exact rational Cartan D-flat points with all U(1) broken for the 43 good characters of C14C91A0588D (symbolic)
- R7228: A residual V of 1e-20 fakes masses of size sqrt(V): vacua must be solved to V < 1e-29 before counting massive pairs (numerical)

## Siguiente paso exacto

En C14C91A0588D con B + L − 2Y y 46 campos, cerrar el programa entero con F = 0 término a término hasta grado 8 **y** masas de hasta 8 vevs (`a2cubed_alist_flat.py`, `solve(d, 8, True, masses=8)`).
Lo empecé: en 170 s por clase queda sin cerrar. El mejor conjunto hallado deja dos e y un L sin masa (línea 177) o dos L (línea 154), sin exigir todavía todos los U(1) rotos, y la cota inferior no prueba nada (0,4 de 20 a 32). Hace falta una hora y menos de 1 GB.
Si al cerrar siguen quedando pares sin masa, el contenido se aparta: no hay vacío estable con todo pesado. Si los da todos, resolver desde esos soportes a grado 8 y repetir el paso a grado 9 del contenido 28. Las fuerzas seguirán fallando salvo que el par Q baje a ~10¹¹ GeV, que es lo que ya dice `local-alist-hidden`.

---

# Criterios, escritos antes de calcular

**Entrada.** C14C91A0588D, 36ABA3070535, 9096D4D703C8, EE9FA312E5A0, C4FEBEC13A70, 7F5B675CA9CA, FC476E787E1E y 1D979620E344, cada uno con la única torsión de `a2cubed-filters-91` @ origin. La lista del encargo dice diez contenidos y nombra ocho: los otros dos (B8CDD4279DA2 y 847A0ABC2637) son de otras tareas.
**Unidad de los vevs:** 1/√α′ = 1,22·10¹⁸ GeV · g_st, con g_st = 1,12.

**Paso 1, techo.** Para cada carácter plano: Z₃ exacta con W neutro, tres familias iguales y D = 0 con todos los generadores ocultos. Se encienden a la vez todos los singletes invariantes, con todas las reglas y hasta seis vevs.
Un carácter **cae** si, aun así, (a) algún par extra no puede tener masa, (b) ningún H_u con acoplo cúbico Q u H_u puede quedar ligero con todos los demás pares masivos, o (c) alguna Yukawa de los campos ligeros no puede tener rango 3.
Se cuenta con rango genérico de la matriz de entradas permitidas, que es cota superior: «cae» vale para todo conjunto de vevs hasta seis, con esa torsión y sin decir nada de órdenes más altos.
El H_u que queda sin masa con todo encendido se da también: si ya no es el del top, es un aviso, no una caída, porque un conjunto menor puede cambiarlo.

**Paso 2, paseo.** El de `a2cubed-28-joint`: F = D = 0 en todos los campos invariantes, W hasta grado 8 si cabe en 4 GB, y paseo por las direcciones planas. Resuelto si V < 10⁻²⁴, |v| ≤ 0,3 («casi» hasta 0,4) y rango de cargas completo.
Final con al menos cinco sorteos de W. Medianas sobre sorteos de masas que el paseo no ve.

| punto | pasa si | casi |
|---|---|---|
| 1. F | F = 0 hasta grado 8 | hasta 6 o 7 |
| 2. μ del H_u ligero | ≤ 10¹⁰ GeV | ≤ 10¹² GeV |
| 3. H_u ligero | peso ≥ 0,9 en los H_u con acoplo cúbico Q u H_u | ≥ 0,3 |
| 4. pares de color | todos con masa (> 10⁻¹² en la unidad) | falta uno |
| 5. pares e | todos | falta uno |
| 6. pares L y Higgs extra | todos | falta uno |
| 7. fuerzas, fallo en 1/α, m_S libre de 2,5 TeV a 10¹² GeV | ≤ 0,5 | ≤ 1,5 |
| 8. protón, dimensión 5 | la Z₃ exacta prohíbe Q Q Q L y u u d e | – |
| 9. protón, dimensión 6 (escalares) y 4 | la Z₃ lo prohíbe | – |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top entre 10⁻³ y 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom entre 0,1 y 10 | rango 3 |
| 13. neutrinos | el más pesado entre 0,03 y 0,5 eV | ≤ 50 eV |
| 14. solo trialidad bariónica: Q L d y L L e | m_S necesaria ≤ 10¹⁰ GeV | ≤ 2·10¹¹ GeV |

- Los umbrales 3 a 12 son los de `a2cubed-28-joint`, sin cambios. El 2 es el de tamaño usado allí después de buscar; aquí queda fijado antes. El 13 es el de `a2cubed-b8-walk`.
- **8 y 9 salen gratis por simetría.** La comparación con el contenido 28 se da también sin ellos.
- **13 con B + L − 2Y:** masa de Dirac, 174 GeV por el valor singular de L H_u N ligero; no hay Majorana. **13 con trialidad:** los campos invariantes hacen de N. Se integra su matriz de masas W''; los que no tienen masa supersimétrica se toman con masa m_S.
- **14.** H_d es la combinación de los cuatro L ligeros que aparece en μ. Cotas a los productos de λ y λ′ de la tabla II de hep-ph/9906209, escaladas con (m/100 GeV)²: se da la m_S que hace falta. L H_u: se da el ángulo entre μ y las Yukawas down, sin aprobar ni suspender, porque depende de la ruptura de supersimetría.
- **Respuesta por contenido.** «Sí» si pasa todo; «casi» si nada falla y pasan nueve sin contar 8 y 9; si no, «no encontrado».
- **Estabilidad.** Grado del primer término de W hecho con los vevs encendidos. Si es el del corte más uno, el vacío es del corte.
- «No encontrado» no es «imposible». Un contenido se descarta solo si caen en el paso 1 todos sus caracteres planos, y aun así con el límite de seis vevs y una torsión.

# Contenido 28: ¿hay un conjunto de vevs bueno en todo?

Tarea `a2cubed-28-joint`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7050–R7056. Los criterios se escribieron y subieron antes de buscar; están al final, sin cambios.

## Resultado

**No he encontrado un vacío bueno en todo, y las fuerzas fallan siempre.** Lo mejor es un vacío con F = D = 0 resuelto hasta grado 8 en los 67 campos pares.
De los doce puntos cumple ocho, roza tres y falla uno, las fuerzas. Son medianas; en 4 de 12 sorteos de masas pasan o rozan los once a la vez. *Numerical, un sorteo de W.*
Con los criterios escritos antes de buscar, la respuesta es «no»: hay un punto por debajo de «casi» y menos de nueve pasan.

**Pero ese vacío no es estable al subir el grado de W.** Al añadir los términos de grado 9 hay otra solución cerca (los vevs cambian 0,07) y las partes finas se estropean:
el protón vuelve a fallar en dimensión 6 y las fuerzas van de 6 a 11. Después anduve 25 minutos más a grado 9 y no recuperé la nota. De grado 7 a 8 pasa lo mismo, y peor (0,25).
Hoy sabemos que hay vacíos, no qué masas dan. *Numerical.*

Lo que queda claro:

1. **Las fuerzas chocan con el resto.** El mejor error en 1/α en un vacío resuelto es 4,9 (grado 7, con m_S cerca de 10⁴ GeV; 6,6 con la m_S que pide el protón) y 6,3 (grado 8); el límite es 0,5.
   En el mejor caso imaginable, con cada par en su orden más bajo, coeficientes 1 y |v| = 0,3, queda 0,55 con m_S = 10⁹ GeV y 1,06 con 10¹⁰. *Heuristic.*
2. **Hay una combinación imposible, demostrada por un programa entero.** Ningún conjunto da a la vez todos los pares d, e, L con 5 vevs o menos, las tres Yukawas de rango 3 con 4 vevs o menos,
   μ ausente hasta 7 vevs, ningún término de W hasta grado 7, D = 0 y F resoluble hasta 5 vevs. *Numerical: HiGHS termina con «Infeasible»; no es Lean.*
3. **La búsqueda por conjuntos engaña.** Hay conjuntos que pasan o rozan once puntos con vevs que cumplen D = 0. Al resolver F = 0 en los 67 campos, el H_u ligero deja de ser el del top en los dos que probé.
4. **Lo que funciona es andar por el espacio de vacíos.** A grado 8 quedan unas 40 direcciones reales planas. Moverse por ellas y resolver F = D = 0 en cada paso sube la nota mucho más que cambiar de conjunto.

## Añadido: ¿qué simetría deja 23 campos a cero?

**Ninguna. Y no hay protección a todo orden.** Los ceros son un efecto de cortar W en el grado 8. *Numerical: cuenta exacta con las etiquetas de todas las reglas de selección.*

1. **La única simetría que queda es la paridad de materia.** El grupo de todas las etiquetas, dividido por las de los 44 campos encendidos, es Z₂. Los 23 campos a cero son pares, igual que W. No queda ninguna simetría R ni otra discreta que los distinga.
2. **Los 23 admiten un término lineal con vevs de los 44.** Los órdenes van de 2 a 12 vevs. En 20 de ellos el término encontrado pasa también las reglas exactas; en los campos 20, 29 y 44 solo he comprobado etiquetas y momento.
   Esos campos están a cero porque los 44 vevs cumplen sus ecuaciones F una a una, no porque algo lo prohíba.
3. **Aquí está el motivo de la inestabilidad.** El primer término de W hecho solo con los 44 campos tiene grado 9, justo uno más que el corte. En el vacío resuelto a grado 7, el primero tiene grado 8.
   El paseo elige campos cuya W es cero hasta donde miramos. Al subir un grado aparecen de golpe las ecuaciones de los campos encendidos. Eso también explica las 40 direcciones planas: buena parte son del corte.
4. **¿Se puede resolver F = 0 a todo orden de todas formas? Abierto.** Sin simetría no está garantizado, pero hay tantas ecuaciones como incógnitas, y a grado 9 apareció otra solución cerca.
   Una protección de verdad pide una R. `a2cubed-28-rsym` ya vio que ninguna R exacta con paridad deja masas y Yukawas de rango 3, y que las de un solo lado que probó dejan pares sin masa.

**Consecuencia para el método:** antes de fiarse de un vacío hay que mirar el grado del primer término de W hecho con sus vevs. Si es K + 1, el vacío es un producto del corte. Programa: `a2cubed_28_joint_zeros.py`.

## Tabla

Puntos: ✔ pasa, ~ casi, ✘ falla. Los dos viejos van con vevs D-planos, sin resolver F. Las otras tres columnas son vacíos resueltos. Las dos últimas son medianas de 12 sorteos nuevos de masas y Yukawas, que la búsqueda no vio.

| punto | `V24` viejo | `S20` viejo | `V24` relajado, grado 7 | **mejor, grado 8** | el mismo, seguido a grado 9 |
|---|---|---|---|---|---|
| 1. primer F que no se quita | ~ (6) | ~ (7) | ✔ ninguno hasta grado 7 | ✔ ninguno hasta grado 8 | ✔ ninguno hasta grado 9 |
| 2. μ | ~ (orden 7) | ✔ (orden 8) | 2–4·10¹¹ GeV | ~ 8·10¹¹ GeV | ✘ 8·10¹² GeV |
| 3. H_u ligero = el del top | ✔ | ✔ | ✔ 0,998 | ✔ 1,00 | ~ 0,67 |
| 4–6. pares d, e, L | ✔ ✔ ✔ | ~ ✔ ✘ (5 sin masa) | ✔ ✔ ✔ | ✔ ✔ ✔ | ✔ ✔ ✔ (d: 10 de 12 sorteos) |
| 7. fuerzas, error en 1/α | ✘ 10,8 | ✘ 28 | ✘ 8 | ✘ 6,3 | ✘ 13 |
| 8. protón dim 5, m_S necesaria | ~ 2·10¹⁰ | ✔ | ~ 1–6·10¹⁰ | ✔ 3·10⁸ GeV | ~ 10¹⁰ |
| 9. protón dim 6 | ✘ | ✘ | ✘ | ~ pasa en el 33 % | ✘ en todos |
| 10. up | ✔ | ✘ up sin masa | ✔ | ✔ charm/top 10⁻³, up/top 3·10⁻⁸ | ✔ up/top 7·10⁻¹¹ |
| 11. bottom/top | ~ 0,9 | ✘ | ~ 0,9 | ~ 0,59 | ~ 0,68 |
| 12. tau/bottom | ~ | ~ | ~ 10⁻³ | ✔ 0,69 | ✔ 0,23 |

Avisos sobre la tabla:

- En los vacíos resueltos los 67 campos pueden encenderse, y vevs muy pequeños dan términos de μ de solo 3 vevs. Leído al pie de la letra, el punto 2 fallaría. Cuento el número. La regla que uso es posterior a los criterios: «pasa» si μ ≤ 10¹⁰ GeV, «casi» si ≤ 10¹².
- El mejor vacío tiene un vev de 0,40, por encima del 0,3 que me puse. No lo cuento como pasar ese criterio.
- Ahí el sextete y el triplete débil no reciben masa hasta 8 vevs. Son estados ligeros extra: pregunta abierta, no fallo en sí, pero cuentan en las fuerzas. El par e más ligero está cerca de 10¹¹ GeV.
- up/top de 3·10⁻⁸ y strange/bottom de 0,6 están lejos de lo medido. Los criterios solo pedían cotas, así que «pasa» aquí significa «no excluido», no «bien».
- bottom/top cerca de 1 podría deberse a tan β grande, con dos Higgs. No lo he usado para aprobar el punto.

## Otros vacíos

| inicio | grado | V | vev máximo | qué tiene | qué falla |
|---|---|---|---|---|---|
| `V24`, andado | 7 | 6·10⁻³³ | 0,30 | todo menos μ y las fuerzas (4,9) pasa o casi en 10 de 12 sorteos; protón dim 5 y 6 pasan | μ = 10¹³ GeV; tau/bottom 0,002; se rompe a grado 8 (vevs se mueven 0,25) |
| `S20`, andado | 9 | 7·10⁻²⁸ | 0,41 | μ = 9·10⁷ GeV, tau/bottom 3, fuerzas 5,9 | no hay quark top (Yukawa 4·10⁻⁴) |
| conjunto D0 nuevo | 9 | 3·10⁻³⁰ | 0,53 | μ = 5·10⁸ GeV, bottom/top 0,004, tres familias con jerarquía | H_u ligero no es el del top; fuerzas 14 |
| `V24`, otro sorteo | 9 | 9·10⁻²⁶ | 0,25 | todos los pares con masa | μ 10¹⁰, dim 6, fuerzas 14 |
| conjunto E0 nuevo | 8 | 10⁻²⁷ | 0,43 | μ = 6·10⁹ GeV | sin top |

**Un patrón en estos vacíos, no una prueba:** con μ por debajo de unos 10¹⁰ GeV el H_u ligero deja de ser el del top, y cuando es el del top (peso ≥ 0,9) μ está entre 10¹¹ y 10¹³ GeV.
Son seis vacíos. `a2cubed-28-susybreak` halló μ de 10⁸ a 2·10¹⁰ con el H_u del top contando masas hasta 7 vevs; con los términos de 8 vevs, en dos sorteos míos sale 2–4·10¹¹. *Conjecture.*

## Conjuntos: lo hallado y lo demostrado

- **Hallado.** 25 vevs, `[1,4,5,8,11,13,15,17,18,19,20,26,27,29,32,34,35,44,45,46,55,58,59,60,65]`: las ecuaciones F con 7 vevs o menos y D = 0 resueltas en el propio conjunto (residuo ≤ 10⁻¹²) en 3 de 5 sorteos.
  Once puntos pasan o casi, fuerzas 3 a 5, |v| hasta 0,5. *Numerical.* Números de campo: posición en la lista de campos pares de `data/a2cubed_28_sets.json`.
- **La nota depende del sorteo.** El conjunto que ganó con unos coeficientes (coste 3,7) saca 13,9 con otros. La posición de los vevs se ajusta a coeficientes que no conocemos. *Numerical.*
- **Cotas demostradas** con puertas de D = 0, un miembro por doblete oculto, sin W hasta grado 7 y sin μ hasta 7 vevs. Suma de órdenes de los pares, contando 5 lo que pase de 4: e ≥ 14, d ≥ 24, e + d + L ≥ 59
  (64 si se pide además que ninguna F de 3 vevs quede con un término solo). Son óptimos cerrados de HiGHS.
- **Alcance de la imposibilidad.** Vale para conjuntos con un solo miembro de cada doblete oculto. Usa «orden» y rango genérico, así que no excluye cancelaciones con coeficientes especiales.
  Quitando los Yukawas, o quitando μ, el programa no terminó en 500 s: ahí no sé la respuesta.

## Qué se ha calculado y qué se supone

- **Calculado:** todos los términos permitidos con la tabla de reglas de selección (masas hasta 8 vevs, Yukawas y W hasta grado 10), D = 0 con Fayet–Iliopoulos, F = 0 en los 67 campos pares, valores singulares de las masas, tasas del protón con el programa de `a2cubed-28-qqql`,
  fuerzas a un lazo con el desplazamiento de dos lazos (coincide con el programa de dos lazos a 0,4).
- **Supuesto:** coeficientes de orden 1 al azar, con los cúbicos exactos; W truncado; potencial de Kähler canónico; masas a la escala 1/√α′ = 1,36·10¹⁸ GeV (la unidad corregida, con g_st = 1,12); m_S libre y común.
- **No hecho:** el grado 10 (lo intenté y se acabó la memoria permitida, 6 GB), campos impares, ruptura de supersimetría en estos vacíos, comprobación a dos lazos del vacío final. El vacío se buscó con un sorteo de W por inicio, no con los cinco que pedían los criterios.
- **Comprobaciones ejecutadas:** ruff; las nuevas F y sus derivadas contra `a2cubed_28_susybreak_full.py` (acuerdo 10⁻¹⁵); órdenes de un conjunto de 34 contra `a2cubed_solve.deep`. Ni pytest ni Lean.

## Registro propuesto (títulos en inglés)

- **R7050** (numerical) *Content 28 has F = D = 0 vacua to degree 8 in all 67 even fields with every extra d, e, L pair massive, the light H_u of the top and rank-3 Yukawas; the forces miss by 6.3.*
- **R7051** (numerical) *No one-member-per-doublet set of content 28 gives all d, e, L pairs at ≤ 5 vevs, rank-3 Yukawas at ≤ 4, no mu to 7 and solvable F to 5 (integer programme, infeasible).*
- **R7052** (numerical) *Lower bounds on total mass orders in content 28: e ≥ 14, d ≥ 24, e + d + L ≥ 59.*
- **R7053** (heuristic) *Even with every pair at its lowest order and |v| = 0.3 the forces of content 28 miss by 0.55 at m_S = 1e9 GeV and 1.06 at 1e10 GeV.*
- **R7054** (numerical) *The fine structure of content-28 vacua is not stable under the next degree of W: from degree 7 to 8 vevs move by 0.25, from 8 to 9 by 0.07.*
- **R7055** (numerical) *No symmetry beyond matter parity keeps the 23 zero fields of the best content-28 vacuum at zero; each admits a linear term by labels, 20 of them by all exact rules.*
- **R7056** (numerical) *The degree-7 and degree-8 vacua of content 28 are vacua of the truncation: the first superpotential term made of their vevs has degree 8 and 9.*

## Siguiente paso

Pasear solo por conjuntos cuya W sea cero a todo orden (una R de un solo lado) o por vacíos que ya resuelvan un W no nulo, y mirar cuánto se mueven al subir el grado. Las fuerzas piden otra cosa: bajar a mano el sextete y el triplete débil, como en `local-units-rerun`.

## Cómo repetirlo

`PYTHONPATH=src:agents/opus-5.5-high/scripts`, con `a2cubed_two_loops.py` de `model/opus-5.5-high`. Datos: `data/a2cubed_28_joint_vacua.json`, `data/a2cubed_28_joint_sets.json`.

```
a2cubed_28_joint_table.py                       tabla de términos (7 min)
a2cubed_28_joint.py T.pkl anneal 1800 31 P.json búsqueda por conjuntos
a2cubed_28_joint_relax.py T.pkl P.json 0 8 3    de un conjunto a F = 0 en los 67 campos
a2cubed_28_joint_walk.py T.pkl - V24 8 1 330 OUT.json V24s1     andar por los vacíos
a2cubed_28_joint_walk.py T.pkl higher OUT.json V24s1 9 1        añadir el grado 9
a2cubed_28_joint_walk.py summary OUT.json       medianas de la tabla
a2cubed_28_joint_bound.py T.pkl 1500 5 7 5 '{"e": 1, "d": 0.4, "L": 0.2}' 4 OUT 1 90 0.08 1     imposibilidad (276 s)
a2cubed_28_joint_best.py T.pkl                  mejor caso de las fuerzas
```

---

# Criterios, escritos antes de buscar

**Base.** `a2cubed-28` @ 21927a2b, `a2cubed-28-rsym` @ cc0ebfb7, y las ecuaciones de fuerzas de `local-a2cubed-two-loops` @ 3cb7a7b0. Coeficientes genéricos: un orden es
cota inferior y un rango es máximo. «Orden n» es n vevs además de los campos nombrados. Masas con M_s = 5·10¹⁷ GeV.

**Puertas.** Un conjunto que no las pasa no entra en la tabla:
solo campos pares bajo la paridad; un miembro de cada doblete oculto como mucho; D = 0 con Fayet–Iliopoulos y todos los vevs distintos de cero; rango de cargas 11;
ningún término de W hecho de vevs hasta grado 7; F = 0 resoluble para toda ecuación cuyo término más bajo tenga 5 vevs o menos (grado 6).

**Doce puntos.** Los conjuntos viejos y los nuevos se miden igual, con el mismo programa:

| punto | pasa si | casi |
|---|---|---|
| 1. orden n_F del primer término F que no se puede quitar | ≥ 8 vevs | 6 o 7 |
| 2. μ del H_u del top | ningún término hasta 7 vevs | hasta 6 |
| 3. H_u ligero | peso ≥ 0,9 del que tiene top cúbico | ≥ 0,3 |
| 4. pares d | los 9 con masa hasta 8 vevs | 8 |
| 5. pares e | los 7 | 6 |
| 6. pares L y Higgs extra | los 8 (sin contar el Higgs ligero) | 7 |
| 7. fuerzas: fallo mínimo en 1/α, con m_S libre de 2,5 TeV a 10¹² GeV | ≤ 0,5 | ≤ 1,5 |
| 8. protón, dimensión 5: m_S necesaria (mediana) | ≤ 10¹⁰ GeV | ≤ 2·10¹¹ |
| 9. protón, dimensión 6: intercambio del escalar de un triplete par | pasa el límite en más de la mitad de los sorteos | en más del 10 % |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top entre 10⁻³ y 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom entre 0,1 y 10 | rango 3 |

Los puntos 8 y 9 usan el programa de `a2cubed-28-qqql`; si esa tarea cambia su cuenta, mando la suya. El sextete y el triplete débil entran por el punto 7, y se dan sus masas.
Los valores numéricos son medianas de sorteos de los coeficientes desconocidos. Un término F de orden 6 a 8 no es un fallo por sí solo: lo estudia `a2cubed-28-susybreak`.

**Respuesta a la pregunta.** «Sí» si un conjunto pasa los doce. «Casi» si ningún punto queda por debajo de «casi» y pasan al menos nueve. Si no, se da el mejor y qué puntos chocan.

**Imposible.** Solo si un programa entero termina, o si el recorrido es completo. Se dice con qué órdenes y qué condiciones. «No encontrado» no es «imposible».

**Solución numérica** de los dos mejores: residuo relativo < 1e-8 y |v| ≤ 0,3 en unidades de 1/√α′, al menos 5 sorteos de coeficientes. Se dice cuántos fallan.

**Búsqueda.** Recocido desde los dos conjuntos viejos y desde otros al azar, con todos los puntos en la puntuación, y programas enteros para las cotas. Límite: unas 4 horas de un proceso.

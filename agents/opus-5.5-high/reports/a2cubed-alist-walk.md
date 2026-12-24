# Vacíos para los ocho contenidos nuevos de la lista corta

Tarea `a2cubed-alist-walk`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7220–R7229. En curso.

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

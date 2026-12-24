# Z2 × Z6-II con el intercambio en reposo: ¿hay tres familias?

`opus-5.5-high`, tarea z6ii-rest, 2026-12-24. Partida: `model/opus-5.5-high` 3d21d9d5; clase abierta por `local-adjoint-theorem` (91e2e78c).

**En pausa, sin respuesta todavía.** Resultados parciales:

* *Numerical, comprobado con el motor (8 vectores neutros extra)* El intercambio x sin desplazamiento propio no sirve: su sector contiene p = 0 y devuelve ocho vectores neutros. El rango izquierdo es 22, no 14, y el nivel 2 no es real.
  Es el caso del ejemplo de `adjoint_theorem.py`. x necesita un desplazamiento δ en I/2, con δ² entero y fuera de P_I(L). Sobre N(E₆⁴) hay dos clases de δ en el caso A y una en el B (`z6ii_rest_shifts.py`).
* *Condiciones de los doce sectores* (deducción a mano): δ² entero, 3h² entero, 6 δ·h entero; dos torsiones.
* *Numerical.* El índice (`z6ii_rest_index.py`) cumple Green–Schwarz en los 8 primeros modelos y en los 100 de la primera muestra.
* *Muestra de prueba, 100 modelos, solo 2 cocientes por x del caso A, semilla 1.* Familias completas fuera de SU(5): 0 en 37 modelos, 2 en 7, 4 en 4. Dentro de SU(5) salen también impares (1 en 6 modelos).
  Q neto fuera de SU(5) puede ser impar. Es demasiado pequeña para concluir nada.
* **Punto 2, hecho.** Índice y motor modular coinciden estado a estado, en todos los sectores, en 4 modelos × 2 torsiones (diferencia 0; con la torsión equivocada, de 16 a 156). N = 1, cierre 5e-14.
* **Tres familias netas completas fuera de SU(5): sí aparecen**, por ahora solo por el índice: 34 de 6000 modelos en el caso B, 0 de 6000 en el A, y algunos en redes vecinas de orden 2 (muestra cortada).
  También sale una familia: aquí no hay regla de paridad. Falta leer pares, octetes, bosones extra con carga del Modelo Estándar y el espectro completo por el motor. Candidatos: `data/z6ii_rest_hits.jsonl`.

---

# Criterio de aceptación, escrito antes de calcular

Clase: red N(E₆⁴) con parte derecha E₆ (casos A y B), x = (intercambio ν de dos bloques E₆, desplazamiento izquierdo δ; nada a la derecha), η = (desplazamiento izquierdo h; giro derecho Z6-II).

1. **Consistencia.** Condiciones exactas sobre δ, h y la torsión para que los doce sectores x^a η^k estén bien definidos, comprobadas en cada modelo. Se decide para qué δ el cociente N = 4 por x tiene
   de verdad rango izquierdo 14. Si el sector x devuelve ocho vectores neutros, el rango es 22 y el «nivel 2» visible es falso: ese δ no cuenta.
2. **Índice** por carga con los doce sectores. Se compara sector a sector con el motor modular exacto de `front_a3`, con otra derivación (sin convertir el giro derecho en desplazamiento), en al menos
   tres modelos y con las dos torsiones. Una sola diferencia lo tumba. Además Green–Schwarz exacto en todos los modelos contados.
3. **Muestra** con semilla fija y reglas dichas antes: niveles (2, 2), marco F con F² = 4 y cargas enteras (k_Y = 10/3). Se dice cuántos modelos, qué δ, qué redes. Si se amplía la regla
   (hipercarga libre, cargas fraccionarias en pares), se dice que es una ampliación. No se llama lista completa a una muestra.
4. **Un acierto exige a la vez:** N = 1; sin taquiones; niveles (2, 2, k_Y) contando los vectores de los sectores x; ningún bosón gauge con cargas del Modelo Estándar fuera de su grupo (fuera de SU(5));
   (Q, u, d, L, e) = (3, 3, 3, 3, 3) y nada más neto; Green–Schwarz; espectro completo por un segundo método igual carga a carga.
5. **De cada acierto** (o de los distintos, si son muchos): cargas enteras o fraccionarias, pares, octetes y tripletes por sector. Ahí se para: ni fuerzas, ni vacíos, ni Yukawas.
6. **Paridad.** Se dice si las familias completas fuera de SU(5) salen siempre pares, y con qué apoyo.
7. **Negativo válido:** ningún acierto en la muestra, con su alcance exacto, o una demostración.

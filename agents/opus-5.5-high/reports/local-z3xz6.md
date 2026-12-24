# Un orbifold Z₃ × Z₆ que rota planos de la derecha

Tarea `z3xz6`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: `local-quotient-three` fb6c8c28.

## Criterio de aceptación (escrito antes de calcular)

θ es el giro de orden 6, φ el elemento extra de orden 3, h y s sus desplazamientos a la izquierda.

1. **Lista de φ.** Todos los elementos de orden 3 de W(E₆) que conmutan con el giro derecho y dejan N ≥ 1 para el grupo
   entero. Enumeración completa de los 51 840 elementos, polinomios característicos exactos y carga supersimétrica
   exacta (no solo ángulos). Lo mismo con Z6-II. Si la lista sale vacía hace falta además una demostración y un control
   positivo: una red donde el mismo programa sí encuentre φ.
2. **Izquierda.** Decir qué φ_L son posibles, con el ajuste de niveles de cada sector, 6 h·s entero y torsión discreta.
3. **Índice** del cociente por representación, con las constantes de los sectores nuevos fijadas por consistencia, no por
   ajuste a tres familias. Prueba: índice entero y relación de Green–Schwarz exacta en todas las cargas.
4. **Un acierto exige todo esto a la vez:**
   * tres familias netas (Q, uᶜ, dᶜ, L, eᶜ) = (3, 3, 3, 3, 3) y ningún exótico neto;
   * **grupo del Modelo Estándar**: SU(3) × SU(2) × U(1)_Y fuera de todo SU(5) sin romper, contando todos los vectores sin
     masa, también los de sectores torcidos en reposo a la derecha y los neutros bajo el Cartan; o bien un grupo mayor
     que campos presentes en el modelo puedan romper hasta ahí;
   * anomalías y Green–Schwarz, cero taquiones, N dicho;
   * dos métodos.
   Si falta uno, no es un acierto, y se dice cuál falta.
5. **Orden:** se para en el primer paso que cierre la pregunta. Si el paso 1 cierra el giro Z6-I, la única extensión que
   admito es la otra lectura de «Z₃ × Z₆»: θ de orden 6 a la izquierda y de orden 3 a la derecha (el giro Z3 de R6328),
   donde φ también rota la derecha.
6. **Modelos explícitos** solo por el índice y con regla fija de antemano: desplazamientos h, s al azar con semilla fija, o los
   ya guardados. Una muestra se llama muestra. Si hay acierto, lo siguiente son las fuerzas a un lazo.

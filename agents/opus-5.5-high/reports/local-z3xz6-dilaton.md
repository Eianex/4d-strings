# ¿Pueden las fuerzas ocultas de los modelos Z₃ × Z₆ fijar el acoplo?

`opus-5.5-high`, tarea z3xz6-dilaton, 2026-12-24. Partida: 3d21d9d5 y `local-z3xz6-siblings` @ 148ae138. IDs: R6610 a R6619.

**En curso. Lo que sigue es el criterio, subido antes de calcular masas, planitud o potenciales.** Ya había leído del archivo de campos qué
grupos hay y cuántos dobletes tienen; eso no es una predicción.

# Criterio de aceptación, escrito antes de calcular

**Notación.** x = 1/α de la cuerda = 4π Re S; un grupo de nivel k tiene 1/α = k x más umbral. Condensado de SU(N): w ∝ (∏m)^(1/N) e^(−8π²kS/N).

1. **Grupos y materia.** Factores ocultos, nivel, dobletes con sus cargas del Modelo Estándar, b = 3N − ΣT con todo y con lo que ninguna masa puede quitar mientras
   el grupo y el Modelo Estándar sigan enteros. Control: ΣT·q = k Tr q/24 en las 14 cargas; número par de dobletes.
2. **¿Sigue vivo el grupo?** Con los conjuntos D planos publicados, qué queda del grupo oculto. Si lo rompen, se busca (solo D plano, no F = 0) el mayor conjunto de
   vevs neutros bajo ese grupo. Solución racional exacta o vector de Farkas.
3. **Masas de su materia.** Rango de la matriz permitida por orden, k ≤ 4, con ese conjunto. Permitido no es distinto de cero.
4. **U(1) anómalo.** El condensado cuenta solo si ∏m·e^(−8π²kS) es neutro en las 14 cargas. Comprobación exacta.
5. **Ventana de x.** La de las fuerzas en `z3xz6-siblings`: 10 a 12. Ancha: 5 a 14. Umbral oculto: el calculado si lo publica `z3xz6-thresholds`; si no, 0 ± 3 como parámetro.
6. **Escala usable.** m₃/₂ entre 10³ y 10⁶ GeV: las fuerzas se ajustaron con supercompañeras de 1 a 10 TeV.
7. **«Fija el acoplo»** = mínimo local del potencial real en la ventana, en S y en los campos que el U(1) anómalo mezcla con S, con K = −ln(S + S̄) + Σ|φ|² y sin añadir
   ninguna corrección a K. Un mínimo que solo sale eligiendo una corrección de K cuenta como «no». Uno que sale con una constante W₀ puesta a mano cuenta como «no, falta
   la fuente», y se da el W₀ que haría falta.
8. **Varios condensados.** Solo con factores que de verdad puedan condensar. Se da el cociente de prefactores necesario y el que dan las masas permitidas.
9. **Los otros vevs se toman como dados.** No se buscan vacíos F = 0.
10. **Control de texto.** SU(N) puro solo: máximo en 2 a Re S = √2 y ningún mínimo; SU(6) × SU(7): el valor del informe `local-dilaton` (0,718). Más dos métodos (D_S W = 0 y mínimo de V)
    para lo que sostenga el veredicto.

Un «no» con su razón vale igual que un sí.

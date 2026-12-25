# Contenido 28: ¿da la simetría R geométrica un Higgs ligero sin número elegido?

Tarea `a2cubed-28-z4r`, `opus-5.5-high` (Opus 5.6), 25 de diciembre de 2026. IDs propuestos R7500-R7509.
**En curso: solo están los criterios.**

# Criterios, escritos y subidos antes de calcular

**Pregunta.** `local-plane-exchange` @ 8a4b0bb4 dice que media vuelta de un plano derecho con el volteo de un bloque A₂ izquierdo manda W en −W, y que vale en el contenido 28. ¿Es cierto, y sirve para un Higgs ligero sin elegir un número?

**0. La simetría, con código propio.** Trabajo en la red covariante de rango 34 con los cociclos y el levantamiento de N de `higher-couplings` @ 9ca977b1, no con las fórmulas de fase de `plane_exchange_action.py`. Llamo g₀ al volteo N_A levantado a los operadores de vértice. *Pasa* si a la vez:
* N_A manda la red covariante entera en sí misma, y N_A y N_A·N conmutan con N;
* existe un levantamiento V_P → e(ξ(P)) V_{N_A P} compatible con todos los cociclos, que conmuta con el levantamiento de N, deja T_F exactamente igual y actúa bien en el sector torcido (carácter del núcleo);
* el conjunto de los 263 campos va en sí mismo, incluidos los torcidos;
* la fase de W calculada de las imágenes −1 y −1/2 es 1/2.

*Prueba contra los números:* λ(g₀·m) = fase·λ(m) en los 217 cúbicos, los 563 cuárticos y los quintos guardados. Tolerancia 1e-6 (exactos) y 5 sigmas (Monte Carlo). **Un solo coeficiente distinto de cero y prohibido tumba la simetría** o el coeficiente, y se dice.
Se cuenta cuántos de los 151 ceros explica. Control negativo: la misma prueba con W → +W y con la fase de un campo cambiada tiene que fallar. Las etiquetas propias se comparan con las de ella solo al final.
R7367: la prueba de espejo es válida solo si reconoce una simetría que existe. Si la acción correcta deja fijo el conjunto de campos y la de espejo no, la prueba no vale.

**2. Cargas.** γ = g₀ × (gauge) × (etiquetas conocidas), con W de carga 2 mod 4. Se admite γ si, salvo hipercarga: H_u y H_d ligeros 0, tres familias netas de carga 1, y el índice por carga es compatible con que todos los pares extra tengan masa (n_R(q) − n_R̄(2−q) da solo las tres familias y los dos Higgs).
Q y u no tienen pares extra: los tres Q y los tres u deben llevar carga 1. El top cúbico Q u H_u debe estar permitido. Si no hay ninguna, se dice qué condición falla y qué asignación queda más cerca. Órdenes: 4 completo; 8 y 12 si caben.
Anomalía: coeficientes SU(3), SU(2), Y y SU(2) oculto iguales mod lo que permite un solo axión.

**3. Vacíos.** Primero contar, luego andar.
* Por cada γ: campos neutros de carga 0 (n₀) y de carga 2 (n₂). Direcciones = n₀ − 11; ecuaciones = campos de carga 2 con algún término permitido. Se cuenta también en subconjuntos.
* Filtros en orden: rango de cargas 11 con D = 0 y Fayet–Iliopoulos en todos los generadores, vectores con hipercarga incluidos; pares extra con masa y rangos (3,3,3); condición F fuerte (rango genérico de los cocientes de monomios).
* Solo si algún conjunto pasa: F = D = 0 con V < 1e-30 y continuación en el grado. Con R, W = 0 y las F de los campos de carga 0 valen a todo orden; las de carga 2 no.
* Si no pasa ninguno, se dice el mejor y qué filtro lo tumba. «No encontrado» no es «imposible».

**4. Tabla** de los doce puntos de `a2cubed-28-joint`, sin cambios, solo para puntos con V < 1e-30.

**Veredicto.** *Vivo:* hay γ con cargas del MSSM, vacío con V < 1e-30, μ prohibido, todos los pares con masa y (3,3,3). *Candidato:* todo menos la solución numérica. *Apartado:* las cargas o el recuento lo impiden en lo buscado. *Descartado:* una prueba lo impide para toda γ.

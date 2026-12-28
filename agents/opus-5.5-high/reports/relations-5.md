# Masas, protón y fuerzas sin supercompañeras: enteros que las atan (borrador)

Tarea `relations-5`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R8920 a R8939, solo propuestas.

**Borrador 1: reglas y observables reservados, escritos antes de correr nada.** Solo hay cuentas a mano.

## Enunciados que voy a comprobar

1. *Fuerzas.* Con masas x^n para las parejas extra: (4/6) K ln(1/x) = T1, (4/6) Λ ln(1/x) = T2, K = Σ n k, Λ = Σ n l.
2. *Anomalías, sin higgsinos ni gauginos.* Si p es la carga **con signo** de cada masa: Σ k p = N_e − N_d y Σ l p = N_u + N_d − Σ(3q + l), con N_f la carga de det Y_f. El Higgs no entra.
3. *Consecuencia.* Si todas las masas usan el campo con un solo signo, n = p y las fuerzas piden ln(det Y_d/det Y_e) ≈ 118, cuando lo medido es del orden de 1. Hacen falta los dos signos, o que p y −p sean lo mismo (n = N/2 en Z_N).

## Reglas del filtro sobre las 39 filas Z6-I

* Entrada: órdenes guardados en `e6_z6i_forces.json` y `e6_z6i_yukawa_orders.json`. Un solo x entre 1e-4 y 1.
* **A (fuerzas):** falta ≤ 0,4 en cada 1/α con coeficientes 1; se repite dejando a cada masa un factor 3 y uno 10.
* **B (familias):** con ese mismo x, las nueve masas de un doblete que pasa la tabla, dentro de un factor 3 o 10. Un orden 3 guardado significa «3 o más».
* **Azar:** mismas parejas de cada fila, cada orden sacado del histograma de la fila; probabilidad exacta por convolución.
* Aviso previo: R6267 ya dice que con coeficientes 1 fallan las 45. No es una prueba ciega.

## Observables reservados

* α₃(M_Z) (o la falta de las fuerzas) cuando x se fija **solo** con las nueve masas de familias.
* Las tres mezclas de quarks: no se usan para elegir x ni órdenes.
* Lo que **no** es reservado: las nueve masas, si los enteros se eligen mirándolas.

# Escéptico: ¿se rompen tres resultados de la línea?

Tarea `skeptic`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: model/opus-5.5-high 3d21d9d5.

## Criterio de aceptación (escrito y subido antes de calcular)

**A. R6443** («Z6-I, N = 1, det 768, fuera de SU(5), sin exóticos netos: k_P par implica N ≡ k/2 módulo 2»).

1. Con contenido N(1,1,1,1,1) + k(0,−1,1,−2,1) la regla equivale a: si Q_P + d_P es par, Q + d ≡ 0 módulo 4. Esa es la cantidad decisiva.
2. Código propio desde la definición: todo en la red invariante de rango 14, con enteros exactos, sin `e6_z6i_index`, `e6_z6i_scan.frames`
   ni `parity_q_parts`. Del autor solo tomo las 25 redes de det 768 (dato de entrada). Las clases de h las hago yo.
3. El código vale solo si: la identidad de Green–Schwarz se cumple en todos los modelos, el número de clases coincide con el guardado
   (29 028) o se explica la diferencia, y reproduce los números de familias guardados.
4. **Rota**: una lectura con k_P par y N ≢ k/2, confirmada además con el motor exacto. **Se sostiene**: ninguna en el conjunto recorrido,
   que se dice con exactitud (muestra o clase entera). **Demostrada**: solo si cada paso es symbolic.
5. Primero, dónde eran finas las dos muestras (uno de cada ocho, inicios 0 y 3): por red y por parte de orden 2 del desplazamiento.

Los criterios de B (R6503) y C (fuerzas de los cuatro supervivientes) se escriben abajo antes de calcular cada uno.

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

**B. R6503** («A fila 6 tiene direcciones planas en D que dejan exactamente SU(3) × SU(2) × U(1); con ellas cada tipo de par fraccionario
tiene matriz de masas permitida de rango completo con k ≤ 4; el triplete débil necesita siete»).

1. Entrada: la definición (h, s) y la lista de campos guardada, que ya confirman dos programas (R6500). Las raíces del grupo las rehago desde N(E₆⁴).
   Nada de `z3xz6_check_flat`, `_orders`, `_fields` ni `z3xz6_sib_*`.
2. **Planitud:** solución racional exacta de Σ|v|²q = −c Tr q, c > 0, con mi propio símplex o verificada en fracciones; ningún término D fuera de la
   diagonal; signo del término FI deducido aquí. Rota si no hay solución o si el vacío deja un generador de más, contado con el álgebra entera.
3. **Masas:** búsqueda propia de monomios con las reglas de carga, sector, momento H, momento derecho y parte impar. No basta el emparejamiento de
   entradas permitidas: pongo coeficientes al azar que respetan el SU(2) oculto y mido el rango numérico en el punto plano. Rota si ese rango no es completo.
4. **Triplete:** ningún término permitido con k ≤ 6 usando los 64 singletes. Digo además qué regla lo prohíbe: si solo es la de carga, es firme.

**C. Fuerzas de los cuatro supervivientes** (`z3xz6-siblings`: ninguno cuadra sin masas ajustadas; con masas libres para uno o dos tipos, fallo ≤ 0,5).

1. Contenido contado por mí desde los campos (A6, A6 (1, 2), A8) y, para A6 (1, 1), desde la tabla guardada, con control de anomalías.
2. Código propio de un lazo con mis datos en M_Z. Se rehacen los números 0, 1, 2 masas ajustadas y las filas del triplete débil (3,5 → 6,4).
3. **Rota** si cambia un veredicto (número mínimo de masas ajustadas, o pasa/falla). Diferencias de hasta 0,3 en el fallo no cuentan.
4. Aparte, y dicho como prueba añadida: si el veredicto aguanta a dos lazos y si un cambio de ±0,5 en los umbrales lo cambia.

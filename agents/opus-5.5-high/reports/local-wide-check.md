# ¿Son correctos los espectros de los seis contenidos «wide» que van delante?

`opus-5.5-high`, tarea wide-check, 2026-12-24. IDs propuestos R7150 a R7159. En curso.

---

# Criterio de aceptación, escrito antes de calcular

**Contenidos, en este orden:** C14C91A0588D, 36ABA3070535, 9096D4D703C8, 551D40AD725A, B8CDD4279DA2, 2AD64AE1B09D (`data/a2cubed_wide.json`).
De cada uno se mira solo el modelo publicado, con su orden de planos y su torsión; no las otras torsiones.

**Aviso sobre la independencia, leído en los imports.** `a2cubed_wide_filters.py`, `wide_tests_spectrum.py` y `a2cubed_filters_second.py` usan `a2cubed_check_engine.py`.
Ese motor fue independiente para los 78, pero para la lista wide **es el del autor**: no vale aquí. Uso `lr_check_engine.py` (`local-lr-check` @ 546701dc), que solo importa json, collections y numpy,
y funde Z3 × Z3 en una red de 32 dimensiones con un único Z2. Todo lo demás (grupo, niveles, multipletes, anomalías, taquiones, acoplos, D) es código nuevo de esta tarea.
Compartido: la definición (bloques, código, ν, h, s, marco). Un error en ella no se vería, salvo que rompa la invariancia modular, que el motor exige.

**Ya comprobado por otro código, no se vuelve a presentar como nuevo:** 847A0ABC2637 y 0:2:1 (`lr-check`); el espectro de B8CDD4279DA2 (`b8-hidden`, 294 cargas con este mismo motor, 0 diferencias).
Para B8CDD4279DA2 cuentan aquí las anomalías, los taquiones, el acoplo cúbico y D = 0.

0. **Control, primero.** El contenido 28 de los 78 (confirmado dos veces) sale igual, carga a carga, que `a2cubed_check_fields.json`, y con un solo Q uᶜ H_u cúbico. Si no, no vale nada de lo que sigue.
1. **Espectro.** Pasa si coinciden con lo publicado, sin ninguna diferencia:
   * el número de estados quirales con cada carga y sector (theta mod 2 y mod 3, phi), frente al archivo de campos publicado;
   * raíces, rango, factores y niveles; k = (2, 2, 10/3); número y tipo de pares; raíces con carga del Modelo Estándar fuera de él.
   Además, por sí solo: neto exacto de tres familias y nada más; un gravitino por helicidad (N = 1); ningún estado con energía negativa y niveles ajustados;
   cargas eléctricas enteras de todo singlete de color, sin masa (una a una) y a todo nivel (F entero sobre la red y los desplazamientos);
   Green–Schwarz exacta en todas las ternas de una base de Cartan, con una sola constante, y Tr Y = 0; anomalía cúbica de color cero.
   Se dice si el Modelo Estándar es un factor aparte. No serlo no es un fallo: es un dato.
2. **Acoplo cúbico.** Todas las ternas Q uᶜ H_u que cumplen cargas, sectores, momento H, momento derecho y parte invertida. Pasa si el número de H_u acoplados, su sector y el rango son los publicados.
   «Permitido» no quiere decir que el coeficiente no sea cero.
3. **D = 0 en un punto publicado por contenido.** Con los |v|² publicados: Σ|v|² q = −Tr q exacto en fracciones con mi Tr q; D de las raíces ocultas, todas, con matrices de la representación si dos vevs
   se unen por una raíz; grupo que queda. El signo: ξ = +g² Tr q/(192π²) en unidades de Planck, con D = Σ q|φ|² + ξ y todos los campos izquierdos. Digo qué pasaría con el signo contrario para ese mismo punto.
4. **Veredicto por contenido:** «se sostiene», «se sostiene con corrección» o «cae». Cae si falla N, el neto, la integridad, los niveles, una anomalía o hay taquiones. Si cae, aviso en #857 antes de seguir.

**No se mira:** F = 0, vacíos nuevos, protón, hexalidad, fuerzas, umbrales, otras torsiones, los otros 85 contenidos.

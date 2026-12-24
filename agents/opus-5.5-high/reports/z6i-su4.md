# ¿Tiene un vacío bueno el modelo Z6-I sin supersimetría con SU(4)₂?

Tarea `z6i-su4`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-class.md`. **En curso.**

## Reglas escritas antes de calcular

Modelo: fila 3 de `e6_z6i_class.json` (tipo II). «Neutro» es sin carga bajo SU(3) × SU(2) × U(1)_Y. Las masas van en g²M_s²/(48π²).

- **Paso 0, pasa si:** cero taquiones en los doce sectores; Green-Schwarz con una sola dirección; tres familias netas; bosones de fuerza = Cartan + raíces de la tabla, sin otros en θ³ ni neutros escondidos; un segundo método da el mismo espectro.
- **Paso 1, pasa si:** hay un conjunto de escalares neutros sin masa cuyos vevs dejan exactamente el Modelo Estándar, que anula todos los términos D no anómalos, y la energía a nivel árbol no baja en esas direcciones. Se dirá si queda algún U(1) de más.
- **Paso 2, pasa en el origen si:** a un lazo, FI incluido, ningún escalar con color, con carga eléctrica o doblete débil sin pareja neutra tiene masa² negativa, y algún neutro sí la tiene o el FI lo empuja.
- **Paso 2, segunda oportunidad:** si un cargado es taquiónico, se minimiza el potencial (árbol + masas) solo con neutros encendidos y se calculan las masas² de los cargados. Pasa si todas son positivas más allá del error. Si una es negativa por más que el error, el vacío queda **cerrado** en esa aproximación.
- **Errores:** cada masa lleva el intervalo de dos cortes de integración distintos. Un signo dentro del intervalo se llama «no decidido».
- **Paso 3** es información, no criterio. **Paso 4** solo si pasa el 2.
- Si el tipo II falla, los pasos 0 a 2 en la fila 0 (tipo I).

## Resultados parciales (se reescribirán al cerrar)

- **Paso 0 pasa** (numérico): 672 estados fermiónicos, 440 escalares reales, 34 vectores (14 neutros + 20 raíces, ninguno en sectores torcidos), 0 taquiones en 12 sectores, un solo U(1) anómalo, tres familias netas. Un segundo método (`verify_z6i_su4.py`) da 0 diferencias en los 8 sectores que cubre.
- **Paso 1 pasa** (numérico): 53 de 54 pesos neutros entran en direcciones con todos los D nulos; dejan el Modelo Estándar y un U(1) de más, que se solapa con el anómalo.
- **Paso 2, tres grupos de ocho calculados:** hay taquiones con color, con carga eléctrica y dobletes a un lazo en el origen.
- **Paso 3** (numérico): energía de vacío +0,01801 M_s⁴; sin mínimo del dilatón a este orden.

# ¿Algún modelo Z6-I sin supersimetría puede romper al Modelo Estándar sin romper color ni carga?

Tarea `z6i-stability`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-yukawa-orders.md` y `z6i-su4.md`. **En curso.**

## Reglas escritas antes de calcular

Son las de `z6i-su4.md`, para poder comparar. Filas 169, 114, 103, 177, 172, 166 de `e6_z6i_yukawa_orders.json`, en ese orden. Las masas² van en g_a²M_s²/(48π²), con g_a² = g²/2. «Neutro» es sin carga bajo SU(3) × SU(2) × U(1)_Y.

- **Motor.** Antes de usarlo en una fila nueva tiene que reproducir una masa conocida por otro camino.
- **Integral en τ.** Los 23 nodos de SU(4)₂ se sustituyen por cuatro, con pesos ajustados a los 44 escalares distintos de SU(4)₂ (validación cruzada dejando fuera un sector entero: error típico 0,14 a 0,4). Cada masa se da con dos juegos de nodos distintos; su diferencia es el error. Un signo dentro del error es «no decidido».
- **Paso 1, pasa si:** hay escalares neutros sin masa cuyos vevs dejan exactamente el Modelo Estándar, que anulan los términos D no anómalos, sin bajada a nivel árbol. Se dirá si queda algún U(1) de más.
- **Paso 2, pasa en el origen si:** a un lazo, FI incluido, ningún escalar con color, con carga eléctrica o doblete débil sin pareja neutra tiene masa² negativa, y algún neutro sí la tiene o el FI lo empuja.
- **Paso 3, segunda oportunidad.** Sean μ_j las masas² y q_j las cargas de los campos cargados. Encender neutros cambia μ_j en q_j·X (términos D) y añade términos positivos solo a los campos con un acoplo cúbico a un neutro encendido.
  - **Falla claro** si hay c_j ≥ 0 con Σ c_j q_j = 0 y Σ c_j μ_j < 0, más allá del error, usando solo cargados **sin** ningún cúbico permitido con un neutro. Ninguna elección de vevs neutros lo arregla en esta aproximación.
  - **Falla sin cúbicos** si lo hay usando todos los cargados. Entonces hacen falta cúbicos, y se dice cuáles son genéricos.
  - **Pasa** si no lo hay.
- **Filtro general.** Una fórmula se acepta si predice el signo del «falla claro» o de las masas con color en los modelos ya calculados. Se dirá su error. Un modelo descartado por un filtro lo es con el estado de ese filtro, no más.

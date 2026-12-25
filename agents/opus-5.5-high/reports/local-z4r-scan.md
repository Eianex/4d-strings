# Barrido: ¿algún contenido con W → −W admite la Z₄ᴿ limpia sin que sobren ecuaciones F?

`opus-5.5-high`, tarea z4r-scan, 2026-12-25. IDs propuestos R7470-R7479. Rama base: `local-z4r-e16b` @ 5fdf7211.

*(Resultado: pendiente. Lo que sigue es el criterio, subido antes de calcular.)*

# Criterio de aceptación, escrito y subido antes de calcular

**Pregunta.** Entre los contenidos con la simetría W → −W (media vuelta de un plano derecho con el flip de un bloque A₂), ¿hay alguno con un conjunto de vevs que
conserve una Z₄ᴿ limpia, dé masa a todos los pares extra y Yukawas de rango 3, y no quede excluido por el recuento de F (ecuaciones − direcciones ≤ 0)?

**Alcance.**
- *Primer nivel:* los 50 modelos de los casos 5, 6, 12, 20, 21 (31 de los 78 y 19 de los 91), únicos con la acción sobre los campos programada.
  Orden: contenido 10; después los demás de los 27 con alguna γ que pasa el filtro de fases de `plane-exchange`, en el orden de su tabla. Los 23 sin
  ninguna γ que pase el filtro se anotan como «0 simetrías» con el dato de `plane-exchange`, sin recalcular.
- *Segundo nivel, solo si el primero acaba:* modelos con la simetría que no es por construcción (20 de los 78, 9 de los 91, 14 + 17 de `wide-2`). Su
  acción sobre los campos no está programada; si no llego, se listan como «no cubiertos».
- *Saltados (otra sesión u otro agente):* contenido 28, B565D9970A05, CAE4CEBD2AE1, 9096D4D703C8, C14C91A0588D, EE9FA312E5A0, C4FEBEC13A70, 7F5B675CA9CA,
  FC476E787E1E, 1D979620E344, 36ABA3070535, E62FC0CF2572. E16B8B00F3E2 no se repite: se cita el resultado de `z4r-e16b`.

**Pasos por contenido** (programas de `z4r-e16b`, convertidos en barrido).
1. *Fases:* media vuelta deducida en la red covariante y comparada con `plane_exchange_action.py`. Pasa con 0 relaciones violadas. Si no pasa: «fases sin
   confirmar», y el contenido queda indeciso.
2. *Simetrías limpias:* todas las γ con γ⁴ = 1 sobre los campos, W de fase 2, que por fases dejan un solo H_u protegido, prohíben μ, udd, QLd, LLe, L H_u,
   QQQL y uude, y permiten rango 3 en up. Se agrupan por (vevs de fase 0, ecuaciones de fase 2). Se da el número de γ y de conjuntos distintos.
3. *Masas y rangos con todos los vevs encendidos, a cualquier orden por cargas:* todos los pares extra (tripletes de color incluidos) y rango 3 en up, down
   y leptones. Si falla en todas las γ limpias: **excluido por masas**.
4. *Grupo oculto:* fase de cada raíz oculta bajo γ y multipletes con más de una componente entre vevs y ecuaciones. Una raíz de fase 2 que une un vev con
   una ecuación puede dar una identidad entre ecuaciones: el recuento se hace con margen permitido t₂ = número de raíces así (en vez de 0). Las raíces de
   fase 0 quitarían direcciones: no se restan (favorece el «sí»). Si hay multipletes con dos componentes en juego y t₂ = 0, el «no» se da con la
   etiqueta «coeficientes atados sin resolver» y el contenido cuenta como **indeciso (oculto)**, no como excluido.
5. *Recuento, nivel optimista:* árbol completo sobre subconjuntos de vevs con D = 0 de Cartan (con Fayet–Iliopoulos), solo Y sin romper, masas y rangos a
   cualquier orden, ecuación activa si tiene un término real de hasta 99 vevs, y condición fuerte con los politopos racionales (más grandes que los
   reales). Si el árbol termina sin ningún subconjunto con ecuaciones − direcciones ≤ t₂: esa γ queda **excluida para coeficientes genéricos**.
6. *Recuento, nivel finito, solo si 5 deja algún subconjunto:* lo mismo con masas y Yukawas de a lo sumo 8 vevs con todas las reglas y la condición fuerte
   con los términos reales de F hasta 8 vevs (10 si cabe en memoria); las ecuaciones siguen activas por términos de hasta 99 vevs. Un superviviente es un
   **candidato**.

**Veredicto por contenido.**
- **sin simetría limpia:** 0 γ en el paso 2.
- **excluido (coeficientes genéricos):** todas las γ limpias caen en 3 o en 5, sin la etiqueta de coeficientes atados.
- **candidato:** alguna γ tiene un superviviente del paso 6.
- **indeciso:** cualquier otro caso; se dice cuál: «solo a orden alto» (pasa 5 y el árbol de 6 termina sin nada), «no terminado» (con rondas, nodos y
  cortes alcanzados y el mejor margen visto), «oculto», «fases».

**Presupuesto.** Un solo proceso de cálculo, tope de 190 MB dentro de cada programa. Por contenido: 40 minutos de árbol en total, repartidos entre sus
conjuntos distintos (mínimo 5 minutos por conjunto; si no caben todos, los de menos ecuaciones − vevs primero y el resto «no mirados»). Contenido 10: 120
minutos, con el árbol reordenado en cada ronda por las listas de vevs necesarios. Los pasos 1 a 4 no tienen tope propio, pero un contenido que pase de 30
minutos en ellos se deja como «no terminado».

**Solución numérica.** Solo para el mejor candidato, o los dos mejores: F = D = 0 con coeficientes genéricos y W hasta el grado del paso 6, refinado a
V < 1e-50 en precisión múltiple, y recuento de pares sin masa en ese punto. Sin candidato no se hace.

**Lo que este criterio no decide.** Coeficientes reales de la cuerda (no son genéricos), γ de orden 8, vacíos con otro U(1) sin romper, D = 0 de las raíces
ocultas conjunto a conjunto, tamaños de masas, fuerzas y neutrinos.

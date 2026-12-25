# Segundo nivel: la Z₄ᴿ en los contenidos donde W → −W existe pero no por construcción

`opus-5.5-high`, tarea z4r-rest, 2026-12-25. IDs propuestos R7490-R7499. Rama base: `local-z4r-scan` @ e35145ba.
**Sin resultados todavía.** Este fichero contiene solo el criterio, subido antes de calcular.

---

# Criterio de aceptación, escrito y subido antes de calcular

**Pregunta.** En los contenidos donde la prueba exacta de red de `plane-exchange` da una simetría con W → −W que no es por construcción (20 de los 78,
9 de los 91, 14 + 17 de `wide-2`), ¿hay algún conjunto de vevs que conserve una Z₄ᴿ limpia, dé masa a todos los pares extra y Yukawas de rango 3, y no
quede en contra por el recuento de F (ecuaciones − direcciones ≤ 0)?

**Alcance.** Las 60 filas son 48 contenidos distintos (las dos listas de `wide-2` comparten 12 claves): 20 + 9 + 19. Según `plane_exchange.json`, en 29 la
simetría conserva el marco del Modelo Estándar y en 19 no.
- *Saltados, de las listas que me dieron:* E62FC0CF2572 más allá del control (es de `allorders-scan`). Ningún otro de los 48 está en mis listas de
  prohibidos. El contenido 65 de los 78 aparece en la lista general de WAVE-10 (otra sesión, tarea de vacíos); aquí solo se le cuenta las simetrías y
  se marca la fila para que el coordinador la quite si no procede.
- Parte 2 (contenido 10, sexto conjunto, a 8 vevs) solo si la parte 1 termina.

**Qué se programa (parte 1).** Para cada simetría (g, pegado) que da `plane_exchange_test.Case.symmetries`:
1. *Mapa lineal.* El elemento de Weyl u se sigue bloque a bloque (como en `e62f_set_halfturn.py`) y se compone con el elemento de Weyl del grupo gauge
   que devuelve la cámara dominante a sí misma. Queda un mapa f de las 22 cargas, único por simetría, que permuta las raíces simples del grupo gauge.
   **El marco se conserva si y solo si f fija a, b, w e Y.** Si no los fija, ningún vacío cuyo grupo sin romper sea exactamente el del Modelo Estándar
   puede conservar la simetría (el álgebra sin romper es estable bajo f, y un espectro quiral no admite Y → −Y ni conjugar el color): veredicto
   **«no conservable por un vacío del Modelo Estándar»**, que es una afirmación matemática, con cero γ utilizables. Debe coincidir con la columna
   «marco» de `plane_exchange.json`; si no coincide, se dice y la fila queda «indecisa: marco».
2. *Acción sobre los campos.* Levantamiento exacto mód 1 sobre la red covariante (`a2cubed_28_z4r_symmetry.Lift`, con los estados de giro que se mueven
   como en `e62f_set_halfphase.py`): imagen y fase de cada campo y fase de W. Si sale 1/6 o 5/6 se usa el cubo.
   **Pasa** si todos los acoplos cúbicos exactos cumplen λ(g m) = fase · λ(m) y los dos controles alterados (W + 1/2; un campo cambiado) fallan.
   Si no hay levantamiento o falla la prueba: «indeciso: fases».
3. *Control obligatorio antes de creer nada:* E62FC0CF2572 con este programa general debe reproducir lo publicado por `e62f-set`: 169 cúbicos exactos y
   446 de 449 cuárticos invariantes, controles alterados fallan. Si no lo reproduce, se para y se informa.
4. *Todas las γ de orden 4.* γ = g × (rotación gauge) × (signo de sector), con γ⁴ = 1 sobre los campos y W de fase 2 (en cuartos). Donde g intercambia dos
   campos i ↔ j con etiquetas distintas, γ se diagonaliza: las dos combinaciones tienen fases y e y + 2, con 2y fijado por las fases de g y por el
   carácter evaluado en la suma de las dos cargas. (Ciclos de longitud 4: las cuatro fases. Otras longitudes: «no tratado».) Las reglas por fases
   así obtenidas son **necesarias**: lo que prohíben está prohibido a todo orden; lo que permiten puede no estar. Mismos filtros que `z4r-scan`:
   pares masivos por fase, un solo H_u protegido, rangos down y de leptones 3 por fase; después las clases «dimensión 4», «dim 5» y «limpia»
   (prohíbe μ, udd, QLd, LLe, L H_u, QQQL y uude con rango up 3 por fase).
   Se barre cada acción distinta (permutación distinta de los campos) de las simetrías que conservan el marco.

**Columnas de la tabla, por contenido:** clases de simetría y cuáles conservan el marco; campos intercambiados; cúbicos comprobados; γ que pasan el
filtro; cuántas son «dim 5 con rango 3» y cuántas limpias; qué deja permitido la mejor (de μ, dimensión 4, QQQL, uude); para la mejor γ, con todos los
singletes neutros de fase 0 encendidos: D = 0 de Cartan, pares sin masa, rangos y número de vevs (reglas por etiquetas exactas donde los vevs no se
intercambian; si hay vevs intercambiados con etiquetas distintas se dice y la columna queda «solo por fases»).

**Contenidos con alguna γ limpia.** Se sigue el criterio de `z4r-scan` (pasos 3 a 6 de su informe): masas y rangos con todos los vevs, grupo oculto
(raíces de fase 2 que atan ecuaciones: margen t₂; multipletes atados sin resolver: «indeciso (oculto)»), árbol optimista y, si deja supervivientes,
nivel finito a 8 vevs. Mínimo de ecuaciones − direcciones sobre subconjuntos, o «no terminado» con rondas, nodos y mejor margen visto.
Si los vevs de esa γ incluyen parejas intercambiadas con etiquetas distintas, el árbol actual no vale tal cual: se intenta con las parejas atadas
(los dos miembros encendidos a la vez) y, si no llega, la fila queda «limpia por fases, recuento no hecho».
**Candidato** = γ limpia, masas y rangos permitidos, recuento no en contra. Para el mejor o los dos mejores: F = D = 0 con coeficientes genéricos,
refinado a V < 1e-50 en precisión múltiple, y pares sin masa contados a orden coherente (masa con k vevs = término de W de grado k + 2). Se informa
en cuanto aparezca.

**Veredictos.** Solo experimento y consistencia matemática apartan un contenido. «Sin Z₄ᴿ limpia» ordena, no excluye: se da lo que su mejor simetría
deja permitido. «En contra para coeficientes genéricos» se escribe así, nunca como imposibilidad. Cada fila termina con «N elegido contra M reproducido»
(elegido: la γ que se conserva; reproducido: cuántas de las cuatro prohibiciones μ, dimensión 4, QQQL, uude salen).

**Presupuesto.** Un solo proceso de cálculo; tope de 190 MB de bytes privados dentro de cada programa (120 MB si corre el editor de Unity),
`OPENBLAS_NUM_THREADS=1`. Por contenido: 15 minutos para los pasos 1 a 4 (48 contenidos ≈ 12 h como máximo; los 19 sin marco se quedan en el paso 1,
unos minutos). Si un paso pasa de su tope: «no terminado», con lo alcanzado. Árboles: 40 minutos por contenido con γ limpia, repartidos entre sus
conjuntos (mínimo 5 minutos por conjunto). Control de E62FC0CF2572: sin tope propio, hasta 60 minutos.

**Lo que este criterio no decide.** Coeficientes reales de la cuerda (no son genéricos); γ de orden 8; simetrías con W → −W que no sean automorfismos de
red del tipo de la prueba exacta; vacíos con otro U(1) sin romper; tamaños de masas, fuerzas y neutrinos.

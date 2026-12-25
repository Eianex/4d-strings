# Contenido 28 con un solo número elegido: ¿hay un vacío de verdad?

Tarea `a2cubed-28-tuned`, opus-5.5-high (Fable 5.2), 25 de diciembre de 2026. IDs reservados: R7026 a R7029 y R7270 a R7275. **En curso: este commit solo fija los criterios.**

---

# Criterios, escritos antes de calcular

**Pregunta.** Se renuncia a prohibir μ del todo (`a2cubed-28-cone`: imposible por cargas). Se acepta **un** número elegido a mano, μ o la masa del Higgs. ¿Hay entonces un vacío real del contenido 28 en el que lo demás salga solo?

**Palabras.** «Vev»: valor de un campo en el vacío, en unidades de 1/√α′ = 1,36·10¹⁸ GeV (g_st = 1,12). «Grado K»: W cortado en los términos de grado ≤ K. V = Σ|F|² + ΣD²/2. «Sorteo de W»: los coeficientes desconocidos al azar, los cúbicos exactos.

**Inicios.** (a) `vacuum_degree6_24of25` (el `V24` de `a2cubed-28-joint`). (b) Mi conjunto de 30 vevs de `a2cubed-28-cone`. Los 67 campos pares quedan libres.

**Continuación en el grado.** Por cada sorteo: se resuelve a grado 7; se añaden los términos de grado 8 **sin cambiar los coeficientes de antes**, y se resuelve desde el mismo punto; lo mismo a 9, y a 10 si cabe en 2,5 GB. Sin paseo entre medias.
Cinco sorteos de W por inicio como mínimo. Programas: los de `a2cubed-28-joint` (@ model a8e802a4) y la continuación de `a2cubed-alist-walk` @ abf3daaa.

**Vacío resuelto:** V < 10⁻³⁰, solo queda el Modelo Estándar (rango de cargas 11) y D = 0 con todos los generadores ocultos. Se da el vev mayor; |v| ≤ 0,3 pasa, hasta 0,4 «casi».

**Desplazamiento** de K a K + 1: el mayor cambio de |v| en un campo. Se da también el grado del primer término de W hecho solo con campos encendidos (|v| > 10⁻⁶): si es K + 1, el vacío es del corte.
**Una rama converge** si el desplazamiento baja al menos a la mitad en cada grado y el último es ≤ 0,02. **No converge** si el último es > 0,05 o crece. Entre medias: «dudoso».
Predicción escrita antes: si la serie en vevs de tamaño v ≈ 0,3 converge, los desplazamientos deben caer como v por grado, es decir 0,25 → 0,07 → 0,02. Si no caen, el corte no sirve a estos vevs.

**En cada vacío resuelto**, medianas de 12 sorteos de masas y Yukawas, con los umbrales de `a2cubed-28-joint` sin cambios:
peso del H_u del top en el H_u ligero (≥ 0,9 pasa, ≥ 0,3 casi); μ en GeV; los 25 pares con masa; rangos y cocientes de up, down y leptones; protón de dimensión 5 (m_S necesaria) y 6; fuerzas (fallo en 1/α, ≤ 0,5 pasa).

**Recuento de cantidades elegidas**, como en `local-lr-check`: cuenta toda cantidad que se varía para casar. α_st y m_S se dan aparte, porque las tienen todos los modelos. μ cuenta **una**. Cada masa que haya que mover a mano más de un factor 3 de su valor en el vacío cuenta una.
Para las fuerzas se da el fallo sin mover nada y el número mínimo de masas que hay que mover para bajar de 0,5.

**Veredicto.**
* **vivo:** hay una rama que converge, con H_u del top (peso ≥ 0,9), los 25 pares, rango 3, protón que pasa con m_S ≤ 10¹² GeV, y fuerzas ≤ 0,5 con μ como única cantidad elegida, en al menos 3 de 5 sorteos de W.
* **apartado:** hay rama que converge, pero en ella se pierde el H_u del top o un rango, o las fuerzas piden dos masas elegidas o más además de μ, en al menos 4 de 5 sorteos.
* **abierto:** ninguna rama converge hasta el grado alcanzado, o los sorteos discrepan.

**Comparación.** Una tabla contra el mejor vacío de `a2cubed-28-joint` (grado 8: ocho puntos de doce, fuerzas 6,3).

**No se repite** `local-tuned-higgs` (27, 37, B8CDD4279DA2, solo conjuntos publicados). «No encontrado» no es «imposible».

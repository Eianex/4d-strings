# Comprobación con segundo código del contenido 51

`opus-5.5-high` (Opus 5.6), tarea a2cubed-51-check, 24 de diciembre de 2026. Se revisa `local-a2cubed-proton` @ 830d24ca. IDs R7070 a R7089, solo propuestas. **En curso.**

# Criterios, escritos antes de calcular

**Entrada.** Solo la lista de campos del contenido 51, torsión 1 (cargas, sectores, momento H, momento derecho, parte impar), y el conjunto de 39 vevs con sus |v|². Las reglas G, S, H, P, N son las de
`local-a2cubed-check` y `a2cubed-28-challenge`. No uso sus funciones de simetría, masas ni Yukawas. «Orden n»: n vevs además de los campos nombrados. «Permitido» es condición necesaria; «prohibido» vale siempre.

0. **Lista.** La lista exportada coincide, carga a carga, con otra extracción del motor. Tres familias, cargas enteras. Si no, no sigo.
1. **Simetría.** (a) Calculo yo el grupo Hom(etiquetas/⟨39 vevs⟩, U(1)) con enteros. *Se sostiene* si es U(1)_Y por Z₃ (más los centros de color y fuerza débil) y si el generador vale B + L − 2Y mod 3, salvo
   hipercarga y centros, en las tres familias ligeras y el par de Higgs, con W neutro o cargado: digo cuál. (b) *Exacta*: el generador es suma de una carga gauge finita, de la regla de sectores y de la del momento derecho;
   digo qué parte es cada una y si cada parte es un automorfismo de la CFT o solo una regla de campos sin masa. (c) *Anomalías*: Σ q sobre todos los fermiones quirales sin masa, con color, fuerza débil y gravedad, módulo 3
   (índice de la fundamental 1); si W tiene carga, con gauginos. (d) Operadores: por cuenta y por pertenencia a la red, los seis de dimensión 4 y 5, y los de dimensión 6 QQu*e*, QLu*d*. Intercambio: todo estado masivo lleva una fase
   bien definida, así que se conserva en cada vértice. *Cae* si hay estados masivos fuera de la red de etiquetas de modo que la fase no exista. (e) Enumero los operadores con violación de B hasta dimensión 9 que quedan.
2. **D = 0.** Σ|v|² q + c Σ_todos q = 0 en fracciones, c > 0, también las D fuera de la diagonal (dos vevs cuyas cargas difieren en una raíz). Grupo restante: rango de las cargas de los 39 y raíces que los anulan. *Se sostiene* con rango total − 1 y solo raíces de color y fuerza débil.
3. **Top y Yukawas.** Cúbicos Q u H_u con todas las reglas; coeficiente con la fórmula de R6741 (C = √2·2^(−o²) con dos torcidos por la involución), en unidades de g. Órdenes mínimos de las tres matrices, y rango genérico (emparejamiento y sorteo de coeficientes) por orden. H_u ligero: núcleo de la matriz de masas de dobletes por orden. *Se sostiene* si es exactamente el del top hasta orden 6 y si los rangos por orden salen como ella dice (2, 3, 3 hasta seis).
4. **Masas.** Rango genérico de cada matriz de pares por orden. *Se sostiene* si todos los pares extra tienen masa con ≤ 6 vevs. Lista de extras.
5. **Neutrinos.** Campos neutros con X = −(L + H_u) mod 3 y órdenes de L H_u N y N N. Solo órdenes. *Heuristic.*

**Veredicto.** *Se sostiene* si 1, 2 y 4 pasan y 3 da y_t ≥ 0,3 g. *Con correcciones* si cambia algún número o condición sin anular la protección. *Cae* si la simetría no es exacta, el punto no es plano o no hay top. No miro fuerzas, ni tasas de dimensión 6, ni F = 0.

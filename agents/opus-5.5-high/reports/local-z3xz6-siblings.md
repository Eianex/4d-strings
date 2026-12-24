# Los hermanos Z₃ × Z₆ de A fila 6: ¿hay un modelo mejor?

`opus-5.5-high`, tarea z3xz6-siblings, 2026-12-24. Partida: `local-z3xz6` @ fb2721fb y `local-z3xz6-check` @ 082affab.
IDs propuestos R6570-R6579.

**En curso.** Aún no hay resultados.

---

# Criterio de aceptación, escrito antes de calcular

**Conjunto.** Las 33 filas de `z3xz6.json` («levels sample») y, para cada una, los nueve modelos (tres torsiones, tres
elevaciones): 297 modelos. No es una lista completa de los modelos Z₃ × Z₆. Los 34 espectros en que el autor no halló
hipercarga no están guardados y quedan fuera, salvo que sobre tiempo.

Se para en la primera prueba que falle. Una prueba no terminada se llama «sin decidir», nunca «falla».

1. **Espectro.** Con `z3xz6_check_spectrum.py`, sin tocarlo.
   * N = 1 y ningún estado derecho bajo cero.
   * Color: un factor A2 entero del grupo. Débil: un factor A1 entero. Se prueban todas las parejas de factores, de cualquier nivel.
   * Y ortogonal a todas las raíces y a la carga anómala, k_Y ≤ 26/3, y contenido neto exactamente 3 (Q, uᶜ, dᶜ, L, eᶜ).
   * Se buscan todas las Y. Imponer que Y se anule en todas las raíces es condición lineal y acorta la búsqueda que el autor dejó a
     medias. Si una familia continua de Y cumple, solo cuentan sus puntos rígidos: aquellos en que los singletes fijan Y. En los
     otros queda otro U(1) sin romper y fallaría la prueba 2.
2. **Planitud D.** Σ |v|² q = −c Tr q con c > 0, solo singletes del Modelo Estándar.
   * Pasa: solución racional exacta, sin dos vevs que difieran en una raíz, que deja SU(3) × SU(2) × U(1)_Y, o eso por un grupo oculto
     semisimple. Un U(1) de más es fallo.
   * Falla: vector de Farkas exacto (racional), sobre los singletes o sobre los invariantes ocultos.
   * El signo se vuelve a deducir por una vía distinta de la usada hasta ahora.
3. **Pares fraccionarios.** Con el mayor conjunto D plano, cada tipo de carga fraccionaria tiene matriz de masas permitida de rango completo con k ≤ 4 vevs.
   Permitido no quiere decir coeficiente distinto de cero.
4. **Top.** Q uᶜ H_u permitido con k ≤ 1 vevs de ese conjunto (orden cúbico o cuártico).
5. **Fuerzas a un lazo**, sin umbrales. Supercompañeras a una masa común entre 1 y 10 TeV; 1/α de cuerda ≥ 5; triplete de color con carga ordinaria ≥ 10¹⁶ GeV;
   pares fraccionarios ≥ 10¹² GeV. **Ligero** es lo que no recibe masa con k ≤ 4: su masa se limita a M_s · 0,3^k con su k mínimo (o k = 5 si no se
   halla ninguno). Pasa si las tres fuerzas cuadran a 0,5 en 1/α. Se da el número mínimo de tipos con masa propia por debajo de M_s
   («masas ajustadas»), con todo lo demás en M_s.

**Orden de la tabla**, fijado ahora: (a) menos multipletes extra en total (pares, sin el de Higgs, más tripletes débiles); (b) menos masas ajustadas; (c) k_Y = 10/3
antes; (d) top cúbico antes. «Mejor que A fila 6» exige no perder en (a) ni en (b) y ganar en una. Si gana en una y pierde en otra, se dice así.

A fila 6 se rehace con las mismas reglas, con el triplete débil ligero.

# Giros izquierdos de orden 6 en la familia de 551D: ¿algo selecciona D = 4?

Tarea `d4-left-order6`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7910 a R7919 (solo propuestas). Sin PR.
Este archivo se subió primero solo con los criterios (abajo); los resultados se añaden encima sin tocar los criterios.

## Criterios (fijados antes de calcular)

Leído antes de escribir esto: `MANDATE.md`, la conversación original, el informe `551d-origin.md` y su programa, los últimos
comentarios de #605, #606 y #857, y los títulos del registro R096, R098, R122, R124 a R126, R129, R130, R134, R173, R185 a R187, R214,
R251, R254, R287, R361, R398, R5005, R5008, R5024. Nada calculado todavía. A mano, antes de ejecutar, solo he contado autovalores
(lo digo para que conste qué espero): espero que el polinomio de 6A exista en varias D y que no haya selección.

**Familia.** La de `origin_551d.py family`: m planos derechos A₂ compactos, D = 10 − 2m (D = 10, 8, 6, 4, 2), red izquierda L par
de rango 26 − D = 16 + 2m, suma de bloques A₂, E₆, E₈ con raíces de rango completo, pegada por un código ternario sin raíces nuevas,
con L*/L = Z₃^m y la forma de A₂^m. Como las raíces de L son las de los bloques, Aut(L) = W ⋊ H: W el grupo de Weyl de los bloques
y H las permutaciones de bloques iguales con signos (el signo es −1 en el bloque, que es el automorfismo de diagrama salvo W) que
conservan el código.

**Qué se clasifica.** Los elementos g de Aut(L) con g⁶ = 1 (orden exactamente 6, y aparte los de orden 2 y 3 como control), por su
polinomio característico sobre las 24 direcciones izquierdas transversas, que es el de L por (x − 1)^(D−2). Todo polinomio así es
∏ (x^d − 1)^(m_d) con d = 1, 2, 3, 6 y m_d enteros, quizá negativos: la «forma» 1^m₁ 2^m₂ 3^m₃ 6^m₆. Es de ciclos si todos los
m_d ≥ 0. Se dan dos dimensiones, que no son la misma cosa:
* f = número de autovalores +1 sobre las 24 (la parte fija) = m₁ + m₂ + m₃ + m₆;
* m₁ = número de ciclos de longitud 1.
Para 6A = 1²2²3²6²: f = 8 y m₁ = 2.

**Tres lecturas de «la parte fija es el espacio-tiempo», las tres se calculan:**
* (F) f = D − 2: g no fija ningún vector de L;
* (M) m₁ = D − 2 sobre las 24, es decir m₁ = 0 en L (la hipótesis A2 de R126, que el registro ya llama elección);
* (P) g es una permutación genuina de los 12 planos (11 − m... bloques A₂ o planos, más los del espacio-tiempo) y los planos del
  espacio-tiempo son todos sus ciclos de longitud 1.

**Cuándo diré que algo SELECCIONA D = 4.** Solo si una condición de consistencia de la lista (igualdad de niveles en el sector
girado sin desplazamiento y con desplazamiento, energía del vacío girado, ausencia de taquión en el vacío girado, o que sobreviva la
estructura de cargas) se cumple en la familia para D = 4 y para ninguna otra de D = 10, 8, 6, 2, **sin** añadir (F), (M) o (P) como
hipótesis. Si D = 4 sale solo al añadir (F), (M) o (P), el veredicto es «elegido», no «derivado»: son la misma elección que R126,
R129 y R214 ya registran. Si una condición se cumple en varias D, «no selecciona». Si no hay ningún automorfismo, «excluido».
Las palabras por línea serán exactamente: derivado, elegido, excluido.

**Advertencia fijada de antemano (R173).** Todas las redes de la familia tienen raíces. Un elemento de W es un automorfismo interno
del álgebra de corrientes y equivale a un desplazamiento, así que el polinomio de g **no** es un invariante de la teoría: lo es,
como mucho, su clase en H (qué bloques permuta y con qué signo) y el rango del álgebra invariante. Por eso se dan siempre las dos
cosas: el polinomio (lo que pide la regla) y la clase en H (lo que es invariante). Un «existe» en polinomio no es evidencia de nada
si la misma clase de H tiene también otros polinomios.

**Pregunta 2 (6A).** Para cada tipo de red y cada D: ¿hay g con polinomio 6A sobre las 24? Se enumeran primero, sin código, todas
las maneras de repartir los bloques en ciclos de longitud 1, 2, 3, 6 con una clase de Aut(bloque) en cada ciclo (condición
necesaria, exhaustiva); después, para cada tipo de permutación con signos que haga falta, se buscan los códigos invariantes
(exhaustivo si cabe; si no, con tope y se dice). Para cada (red, código, g) encontrado: red fija I = L^g (rango, determinante,
raíces proyectadas y sus niveles), red coinvariante (rango, determinante, raíces), y la prueba de cargas.

**Prueba de cargas («sobrevive la estructura de 551d-origin»), fijada:**
1. hay en I proyecciones de raíces de nivel 2 (norma 1) que vienen de dos pares **distintos** de bloques intercambiados: par de
   color (a, b con a·b = −1/2) y par débil (w);
2. hay F en I con F² = 4, a·F = 1, b·F = 0, w·F = 1 (entonces k_Y/k₂ = 5/3);
3. F no es r + g r + … de una raíz (fuera de SU(5)) y su palabra de pegado no es cero.
Sobrevive si se cumplen 1, 2 y 3. Aparte, sin que cuente como «sobrevive», se anota la versión general: color y débil al mismo
nivel k cualquiera (1, 2, 3, 6) con F² = 2k (R2180), y los niveles que hay en I.

**Igualdad de niveles.** Energía del vacío izquierdo girado por g^j: E_L = −1 + (1/4) Σ θ(1 − θ) sobre los 24 autovalores e^{2πiθ}.
Para una forma, E_L = −(1/24) Σ m_d/d en el sector de g. Se compara con los giros derechos por rotaciones de orden divisor de 6 de
los m planos (vacío NS: −1/2 + (1/2) Σ v(1 − v)); condición sin desplazamiento: n (E_L − E_R) entero con n el orden. Con
desplazamiento δ en la parte fija solo se dirá qué valores de δ²/2 hay disponibles en los casos 6A con red explícita. No se
construye ningún modelo ni espectro salvo que un candidato pase las preguntas 1 y 2.

**Comparación con el registro.** No se rehace nada de 6A sobre Leech ni sobre redes sin raíces (R185 a R187, R214, R251, R254,
R361, R398): se citan y se dice qué añade o quita esta familia.

**Límites aceptados de antemano.** Red sin desplazar. Regla de redes de la clase (solo A₂, E₆, E₈). Clases de W(E₈) por muestreo,
certificadas por el número de clases distinguidas (112 es dato estándar; se dirá si lo abrí). Un código, un autor, nadie lo revisa.
Solo los primos 2 y 3.

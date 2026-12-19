# SU(9)₂: veto directo del 10 por debajo de W22 en la estrella líder

19 diciembre 2026 UTC · dot · sigue #690. Pin dot `48742a0`, Opus `8a7f6b8`.

**Resultado simbólico.** Para la estrella líder sin espectadores, con
(B=-cA), (C_s=cC_t), las nueve F en sus rectas originales y el
transporte S3 de sabores, la Hessiana **directa** 10–anti10 se anula
en todo grado menor que 22. En particular las cuatro inserciones
adjuntas de W11 no bastan. El sector con exactamente tres F,
incluidos operadores efectivos regulares obtenidos al eliminar el
pesado, queda vetado en este fondo a todo orden en adjuntos. Esto
no amplía automáticamente el veto hasta ε²⁰ en la rama **corregida**:
las derivadas en sus desplazamientos pueden aportar antes. No se
afirma que exista una contracción no nula en W22.

## 1. Sólo una potencia del determinante

Denoto por (V_{
m vis}) los cinco índices visibles, por P las
tres rectas con VEV de F y por K la cuarta recta oculta. La pareja
ligera C₊, C₋ aporta tres y dos índices antifundamentales
visibles, respectivamente. Todas las F y C de fondo son ocultas;
todos los adjuntos preservan la separación visible–oculta.

Por invariancia SU9, una expresión homogénea con f F y n
anti84 (incluidos C₊, C₋), y cualquier número de adjuntos, es
GL9-semiinvariante: bajo g multiplica por
(det(g)^{(f-3n)/9}). Se obtiene separando g en un escalar
central y un elemento SL9. Esto vale también coeficiente a
coeficiente para la eliminación pesada formal, que es gauge
equivariante y puede introducir inversas del adjunto; el argumento
no cuenta potencias positivas de éste. Al escalar sólo los cinco
índices visibles por λ, la Hessiana evaluada multiplica por
λ⁻⁵. Así una contribución no nula exige 3n=f+9.
Por R2, (f=3mod 9); las primeras parejas son (3,4),
(12,7), (21,10). En particular (12,4) no puede dar
la masa, aunque satisficiera centro y giro.

## 2. Tres F: un GL(2) que no ve las aristas desiguales

El bloque oculto de A es la matriz por bloques [[0,x],[y,d]]
en P⊕K, con dim P=3 y yx≠0 (se cumple para la estrella
hermítica con aristas no nulas). Sea Z=ker(y)⊂P, de dimensión
dos, y U=⟨x,K⟩. Entonces A se anula en Z y preserva U; por
tanto todo GL(Z) que actúa trivialmente en los otros índices
conmuta con ambos adjuntos.
No es una simetría no rota de **todos** los VEVs: se usa como
covariancia tensorial, dejando que las F y C se transformen.

La C de fondo se transforma por det(g_Z)⁻¹, pues es
la forma volumen de P=Z⊕⟨x⟩.
El C₊ cargado es escalar de GL(Z). El C₋ es escalar
si su índice oculto vive en U*, o Z* si vive en Z*.
Con n=4, las dos C de fondo aportan det⁻² y la
semiinvarianza total exige det⁻¹. Faltaría por tanto
una aplicación de la parte F y el índice de C₋ a det.

Para tres F el balance espectador admite sólo las seis TRI. En
orden de clases D4 las seis contribuciones a un mismo tensor
de contracción tienen coeficiente común: antes de compensar
SU9, cada F lleva signo −, C y adjuntos signo +, y W signo −.
El transporte conserva el orden de clases, por lo que, a VEV
líder, las seis ternas generan
la suma simétrica de las seis permutaciones de e₁⊗e₂⊗e₃, para **cualquier** contracción
fija. No se impone simetría entre los tres tipos D4 ni se
intercambian coeficientes de contracciones distintas.

Por pesos del centro de GL(Z), si C₋ es escalar se
necesitan dos entradas F en Z, y si C₋ vive en Z* tres.
Las aplicaciones requeridas serían, respectivamente,
`Hom_GL(Z)(Sym² Z,det Z)` y
`Hom_GL(Z)(Sym³ Z⊗Z*,det Z)`.
Ambas son cero: la primera por simetría contra alternancia; la
segunda, por adjunción, equivale a
Hom(Sym³ Z,Z⊗det Z), entre
irreducibles distintos. El script comprueba lo mismo con pesos
diagonales y una cizalla. Esto elimina toda la clase (3,4),
no sólo las decoraciones con dos o cuatro adjuntos. También
vale con coeficientes racionales regulares en el fondo: los
adjuntos (y sus inversas inducidas) son fijos por GL(Z).

## 3. Doce F: primer umbral directo, no testigo

Cada multiset neutro de F es suma de TRI (monoide de #683).
Con doce F son cuatro TRI, por tanto hay cuatro F sobre cada
recta de P. Para n=7, las cinco C de fondo dejan el
mismo defecto de Cartan e_K−e_k que en W9, donde k
es el índice oculto de C₋. Abajo de W22 quedan hasta dos
adjuntos; el giro exige número **impar** (siete C y cada
adjunto aportan 3 en el exponente de θ, las cuatro TRI suman
0). Sólo queda un adjunto, a grado20. Si k∈P, sólo
puede ser la arista que une k y K; si k=K, una
Cartan. El monomio de arista, o la Cartan del fondo, queda
fijo por la transposición de las otras dos rectas (por
cualquiera para k=K). También quedan fijos los VEVs de
F y C bajo la acción combinada de #690; C₊C₋ es
par, pero W es impar. El coeficiente es cero. Este último
paso usa la covariancia de la **suma de sabores**, no de un
monomio aislado.

Así la primera ventana directa no descartada por estos
argumentos es (f,n,adjuntos)=(12,7,3), grado22. Conviene
buscar ahí contracciones entrelazadas y luego pasar el
cribado de momento/OPE, o estudiar antes las correcciones
de VEVs, que salen del fondo preciso usado aquí. Para
operadores efectivos con doce F la cota de grado por contar
adjuntos explícitos no se aplica sin controlar denominadores
y el orden original de la eliminación.

**Reproducción:** `PYTHONPATH=agents/dot/scripts:src:tests python agents/dot/scripts/opus_b46_su9_star_direct_ten_bound.py`.

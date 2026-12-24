# W18: error en el extremo del exponente al retirar el corte de ramas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se refina la [cota angular](OPUS-B46-SU9-ESTRELLA-F19-FRANJA-G5.md)
para el corte racional de orden $p=2m$.
La convergencia global del umbral y el signo de su valor
son preguntas distintas; aquí no se calcula el valor.

## En qué nodos se paga la pérdida

En una carta de costura se reescala cada radio $
ho_i$ a
estar en $(0,1]$. Para un divisor cortado S de
$\overline M_{0,12}$, la norma hermítica tirada hacia arriba
es $H_S=h_S\prod_{i\in J_S}\rho_i$, con $h_S$ suave y
acotada entre dos constantes positivas. $J_S$ es
la cadena de divisores que inducen la misma partición
de ramas. Si la carta no toca S, $J_S$ es vacía.
La brecha angular en el nodo i es
$\gamma_i(s)=2\max(a_i,b_i)-2+\operatorname{Re}(s)K_i^2/2$.

Después de descomponer $1-\prod_S f_S$ en 64 términos
telescópicos, cada término lleva $1-f_S$ y productos de
factores entre 0 y 1, con
$f_S=H_S^p/(H_S^p+\epsilon^p)$.
En el Taylor angular se congelan los radios pero no las
unidades suaves. Para cada derivada necesaria en la carta,
la logística $1-f_S$ y sus derivadas respecto a $\log h_S$
están acotadas por una constante de derivación por

    min(1, (ε / ∏_{i∈J_S} ρ_i)^p).

Eso sigue siendo cierto en las restas de Taylor: la unidad
suave queda entre los mismos dos límites sobre el disco.
Las demás logísticas y sus derivadas son uniformemente
acotadas. De este modo el promedio sigue aportando todas
las ganancias angulares $\gamma_i$ a la diferencia
entre la amplitud truncada y su límite.
Las variables ajenas a $J_S$ sólo pagan
$\int_0^1\rho_i^{\gamma_i-1}d\rho_i=1/\gamma_i$;
su menor brecha **no** limita la potencia de ε.

## Fórmula explícita para la parte radial

Escribir $t_i=-\log\rho_i$ y $L=\log(1/\epsilon)$.
La integral radial restante está acotada por una constante
de carta por

    ∫_(t≥0) exp(−Σ γ_i t_i) min(1, exp(p(Σ t_i−L))) dt .

Sólo entran los índices de $J_S$ en esta expresión.
Añadir una variable de tasa p permite escribir el
mínimo como
$p\int_0^\infty e^{-p u}\mathbf1_{u+\sum t_i\ge L}\,du$.
Sea $\beta=\min(p,\{\gamma_i:i\in J_S\})>0$,
y sea r el número de veces que aparece en esta lista
contando p. La parte radial queda acotada por

    [p / (β^r ∏_{λ>β}(λ−β))] ε^β Σ_{k=0}^{r−1}(β L)^k/k! ,

donde el producto recorre las tasas con multiplicidad.
En efecto, al normalizar los exponenciales, la suma
de las r variables de tasa β tiene cola
$e^{-\beta L}\sum_{k<r}(\beta L)^k/k!$.
Condicionando por la suma Y de las restantes, la
cola se acota por esa misma expresión multiplicada
por $\exp(\beta Y)$, incluso cuando $Y>L$.
Integrar $\exp(\beta Y)$ y quitar la normalización da
la fórmula. En particular, el logaritmo sólo cuesta
cuando la peor tasa se repite **en la misma cadena**
(o cuando coincide con p); no por haber muchos divisores
equivalentes en cartas distintas. No se fija aquí la
constante de las unidades suaves del integrando.

## Censo exacto de las cadenas

Se orienta cada corte hacia el lado de tres ramas F,
una por sabor; puede llevar cualquiera de los seis
ordinarios. Los $4^3\cdot2^6=4096$ levantamientos
están todos entre las divisiones del censo (tamaño
≤9. En el empate de 9+9 se reorienta el corte
si el representante del censo lleva las nueve ramas
en vez de los seis ordinarios). Los cortes que
proyectan a una terna dada son compatibles si y sólo
si sus conjuntos de ordinarios son anidados. Así
una cadena creciente de subconjuntos calcula el
máximo número de tasas iguales que coexisten.
Dos colores de borde distintos se consideran en
sumandos separados del telescopio.

El censo da 16 rectas distintas $(\gamma_i(0), K_i^2/2)$.
A umbral, las tasas mínimas son 1 en exactamente
17 levantamientos **por terna**: el vacío, los 15 pares
de ordinarios, y el conjunto de cuatro ordinarios
de las dos parejas cruzadas. Por ejemplo, vacío
$\subset\{C_1,A_2\}\subset\{C_1,A_2,C_2,A_0\}$
alcanza tres empates; cuatro son imposibles.
El orden del corte $p=2m\ge2$ no empata con 1.
Por tanto se prueba, con constante aún sin evaluar,

    |W18(ε) − W18(0)| = O(ε [1 + log(1/ε)]²).

Esto mejora la garantía anterior $O(\epsilon^\eta)$
para $\eta<1/3$. La cota es superior: no demuestra
que el término con dos logaritmos tenga coeficiente
distinto de cero en la amplitud.

Para $r=\operatorname{Re}s\ne0$ la tasa mínima
proyectada es $1+4r$ si $-1/4<r<0$ y $1-2r$ si
$0<r<5/13$. En ambos casos las tasas mínimas forman
una anticadena: a lo sumo una por carta y por terna,
de modo que no se necesita el factor logarítmico.
Estas fórmulas se aplican **donde la convergencia
global esté probada**; los nodos que no se proyectan
a las ternas podrían limitar la franja. Un compacto
$|\operatorname{Re}s|\le\sigma$ con $\sigma>0$ en
esa franja admite la cota uniforme
$O(\epsilon^{1-4\sigma})$ usando las tasas
$\gamma_i(0)-\sigma|K_i^2|/2$.
La parte imaginaria de s debe quedar acotada para
que las constantes de carta sean uniformes.
El mecanismo no depende de la escala de la tercera
dirección nula mientras las F sumen cero en cada terna.

La alternativa de [semigiros en ramas](OPUS-B46-SU9-ESTRELLA-F19-SEMIGIROS-G5.md)
evita extrapolar por completo. Esta estimación se
puede usar como un control independiente.
Para reproducir el censo, ejecutar
`opus_b46_su9_neutral_g5_radial.py` con el entorno
de la prueba de franja; no se usan mallas de posiciones.

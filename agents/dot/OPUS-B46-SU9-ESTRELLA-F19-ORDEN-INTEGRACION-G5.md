# W18: el corte angular se puede aplicar después de las seis integraciones ordinarias

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Esto cierra el intercambio de orden **para la prescripción de
umbral usada en el canal aislado**: se integra primero sobre
ordinarios con las ramas separadas y después se retira un corte
suave **sólo en el espacio de ramas**. No afirma convergencia
absoluta sin corte ni que el valor integrado sea distinto de cero.

## Qué ve el mapa que olvida los ordinarios

Sea $\pi:\overline M_{0,18}\to\overline M_{0,12}$ el mapa
que olvida los seis ordinarios. Se fija la simetría proyectiva
con tres F para que, en el interior, su fibra sea precisamente
la de las [seis integraciones](OPUS-B46-SU9-ESTRELLA-F19-TABLA-CAUCHY-G5.md).
Usamos el [censo de umbral](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md):
todas las divisiones tienen ganancia radial estricta, salvo
128 divisores con un solo modo marginal de espín −1.
Cada uno separa una terna F de distintos sabores y **una**
de las dos parejas cruzadas. Después de olvidar las parejas
quedan 3 F de un lado y 9 del otro. El nodo marginal no
desaparece: contribuye a uno de 64 divisores de la base.

En cualquier árbol estable hay como máximo dos nodos
marginales; si hay dos, pertenecen a distintas parejas y
sus ternas F son disjuntas. Dos divisores de la misma
pareja se cruzan. Entre parejas hay $64\cdot3^3=1728$
combinaciones disjuntas. En particular, los dos
levantamientos de una **misma** terna no coexisten en
una carta de costura. Si hay dos marginales en una carta,
cada uno se ve en un divisor distinto de la base.

El parámetro $Q_D$ de un nodo de la curva estabilizada
se tira atrás como una unidad holomorfa por un producto
de parámetros $q_e$ de la curva de 18 puntos:

    π*Q_D = u_D(q,z) · ∏_(e→D) q_e,      u_D(0,z) ≠ 0.

Los factores son las aristas que inducen la misma
partición de las marcas conservadas. Es la forma
local de la [regla de retroceso de divisores de Keel](https://www.math.colostate.edu/~renzo/teaching/Moduli16/keel.pdf).
También se obtiene insertando una componente de dos
nodos: si $xw=q_1$ y $w^{-1}y=q_2$, al contraerla
$xy=q_1q_2$. Iterar en la cadena de aristas da el
producto, con unidades de cambio de coordenadas.
Los puntos inestables unidos por una cola sólo
desaparecen; no añaden factores a un nodo conservado.

## Cortar abajo y aplicar Fubini antes de retirar el corte

Se toman normas hermíticas suaves de las secciones
de los 64 divisores de la base. Se multiplica la
densidad por un producto de funciones
$\chi(\log(\|Q_D\|/ε))$ que valen cero cerca de
$\|Q_D\|≤ε$ y uno para $\|Q_D\|≥2ε$.
A $ε>0$, cada nodo marginal de arriba está
separado de cero por el producto anterior.
Los demás divisores son estrictos, incluso los
contratados por $\pi$. Por tanto la integral
truncada es absoluta y Fubini permite hacer primero
las seis integraciones ordinarias sin regulador en
cada fibra con ramas distintas.

Queda identificar el límite con el de la costura, para
que el corte de base no cambie el término finito.
Se usa una partición suave de unidad en cartas de
cruces normales. Allí se separan los términos
marginales $e^{-i\theta_e}\,dρ_e/ρ_e\,d\theta_e$
del resto con potencia radial positiva. A radios fijos,
escribimos el argumento del corte como

    Σ_(e→D) log ρ_e − log ε + log h_D(q,z),

con $h_D>0$ suave. Todos los cambios angulares del
corte están en $h_D$, no en las potencias radiales.
En el término marginal, al congelar los multiplicadores
suaves en $q_e=0$ **sin cambiar los radios en los
logaritmos**, el factor restante es independiente de
$\theta_e$ y su integral contra $e^{-i\theta_e}$ es cero.
La diferencia cuesta $O(ρ_e)$ uniformemente en $ε$:
$\chi$ tiene derivadas acotadas en su argumento
logarítmico y $\log h_D$ es suave. Esto vale también
para la partición de unidad y para la unidad de costura.
Si hay dos nodos marginales se usa la doble diferencia
$(1-E_1)(1-E_2)$, donde $E_i$ congela el multiplicador
suave en el nodo $i$. Las partes congeladas se anulan
de nuevo por un ángulo; la doble diferencia cuesta
$O(ρ_1ρ_2)$ por la derivada mixta acotada. Los términos
con ganancia radial positiva se tratan directamente.

Así, tras el promedio angular, al retirar el corte
sobrevive una mayorante absoluta local independiente
de $ε$. Para cada carta, la convergencia dominada
compara con el mismo límite obtenido por corte radial
de costura; la colección finita de cartas globaliza
la comparación. Es esencial que las 128 divisiones
marginales se proyecten a divisores de las ramas:
un marginal contraído impediría justificar Fubini
con este corte de base.

También se obtiene una tasa algebraica local, no una
constante numérica. Tras esas restas, las mayorantes
tienen ganancias radiales estrictas $γ_i>0$.
Un corte de la base sólo quita, en una carta, regiones
donde el producto de los radios de una de las cadenas
es $O(ε)$. Para cualquier $0<η<\min_i γ_i$,
el indicador de esa región se acota por
$(Cε)^η/\prod_{i\in\mathrm{cadena}}ρ_i^η$.
Quedan ganancias positivas en todos los nodos de la
cadena. Las cotas del resto y las diferencias de corte
dan por tanto un error $O(ε^η)$ tras el promedio,
sin fijar aquí ni $η$ óptimo ni la constante.

En consecuencia, el valor de umbral se puede escribir como

    lim_(ε→0) ∫_(M0,12) χ_ε(ramas) · [contracción ordinaria](ramas).

La fórmula no permite integrar absolutamente la
contracción **sin** prescripción, ni usar cotas de
cada entrada de Cauchy en lugar de las del bloque
físico combinado. Establece el orden válido de
operaciones para una futura evaluación.

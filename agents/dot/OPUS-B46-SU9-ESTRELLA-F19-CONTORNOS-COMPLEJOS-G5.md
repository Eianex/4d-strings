# W18 de género cinco: contornos complejos y residuos cruzados

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: <code>8a7f6b8</code>. Se sigue la
[densidad con los dos bloques comprobados](OPUS-B46-SU9-ESTRELLA-F19-IZQUIERDA-G5.md)
y la [reducción a núcleos de Cauchy](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-INTEGRALES-G5.md).

Se obtiene una carta de contornos que ya no requiere
ramas colineales. A radio finito hay una entrada del
núcleo compleja y **certificada por intervalos** tanto
en tubos como en elipses. Los dos residuos izquierdos
cruzados y su residuo doble se identifican con
bloques de raíces fusionadas. No se ha calculado la
integral de esfera ni confundido un residuo
izquierdo con un polo de la amplitud física.

## Tubos en una carta compleja

Después de una rotación, se ordenan las doce ramas
por proyección real estricta y se unen por una
poligonal monótona. Los tubos se obtienen con dos
traslaciones verticales y tapas de semicírculo.
En cada segmento recto, el cambio de argumento
respecto al comienzo está estrictamente entre
$-π$ y $π$; las tapas se subdividen con la misma
propiedad. Los dos recorridos se inicializan en
el mismo punto a la derecha y continúan cada
$\log(z-b_j)$ por separado. Ambos dan una vuelta
horaria a cada rama. Esto fija los saltos y la
rama a infinito incluso si los extremos del
corte no están sobre la recta real.

Se integran las primitivas $U,V,W$ por paneles de
Legendre con una matriz de integrales parciales.
La primera parte de la fórmula de doble contorno
usa una proyección de Cauchy; la segunda se reduce
al residuo del contorno interior. En un panel
recto, la parte cercana de la proyección no se
cuadratura como un pico: se integra exactamente el
interpolante polinómico contra $1/(ζ-s)$.
Si $h$ es el interpolante,
$(h(s)-h(ζ))/(ζ-s)$ es un polinomio, de modo que

    ∫ h(s)/(ζ−s) ds = h(ζ) log(ζ/(ζ−1))
                       + Σ w_j [h(s_j)−h(ζ)]/(ζ−s_j).

Los pesos se implementan en forma baricéntrica.
Para el nodo más próximo se combinan algebraicamente
las dos contribuciones antes de dividir: evita una
pérdida de precisión si $ζ$ casi coincide con un
nodo. Los paneles se acortan geométricamente cerca
de tangentes de rama. En la carta vertical se
elige el centro del mayor hueco entre direcciones
de proyección prohibidas y se transforman los
momentos de vuelta a $z$.

### Controles numéricos independientes

* La carta elíptica real reproduce las 2700 entradas
  del evaluador FFT por una contracción diferente:
  discrepancia relativa de Frobenius $1.61·10^{-15}$.
* En las ramas $b_j=(2j-11)/20+0.12i\sin(1.4j)$,
  dos resoluciones con anchos $(0.11,0.055)$
  difieren relativamente $1.49·10^{-15}$.
  Rotar la configuración y corregir los pesos
  monomiales da $1.16·10^{-15}$.
* En la misma geometría, los tubos delgados
  $(0.0016,0.0008)$ dan diferencias de
  $9.68·10^{-13}$ entre resoluciones; la
  recurrencia con los dos Gram es compatible a
  $1.55·10^{-14}$. Son comprobaciones a ancho fijo,
  no intervalos ni una extrapolación certificada.

La cota de cola por convolución local conserva
$O(ε^{1/3}(1+|\log ε|))$ en esta carta. En un
disco chico de una rama sólo entran los dos
segmentos incidentes: la intersección angular
con el tubo vuelve a medir $O(ε/r)$ para $r>ε$.
En el resto del árbol los pesos no tienen una
singularidad de rama. Las constantes siguen
dependiendo de la separación y de la geometría
del corte; esto no da todavía un error pequeño
al quitar el tubo.

## Certificados por bolas a contorno finito

En ambos controles se usó
$b_j=(2j-11)/20+i((3j+1\bmod7)-3)/125$ para
$1≤j≤10$, y extremos reales. Se trata de la
entrada $B_{1,0;0,0}$ de la tabla.

**Elipses complejas.** En el chart
$z=m+(\ell/2)(t+t^{-1})$, las 24 raíces de los
factores en $t$ definen un disco común de
analiticidad. Se usa el producto de series
binomiales de esos factores, con bolas complejas,
para no propagar intervalos en una recurrencia
de alto grado basada en el producto expandido.
Los límites superiores de Cauchy son
$(1-R|\kappa_j|)^{-λ}$ sobre discos mayores
$R_a,R_c$; la cola de Taylor se acota por suma
geométrica. Se proyectan coeficientes de Laurent
por convoluciones de polinomios. La expansión
en $(t_a,t_c)$ necesita sólo un número finito
de potencias de Cauchy para los polinomios
truncados. La propagación de las colas usa
la cota uniforme
$2r_a/[\ell(1-r_a/r_c)(1-r_a r_c)]$.

Para $\ell=11/20$, $(r_a,r_c)=(9/20,13/20)$
y discos mayores $(3/5,39/50)$, el resultado
es aproximadamente $563300902.79312036
+1633329.50148124i$. El error de truncación
absoluto es menor que $3.31·10^{-9}$,
además del redondeo encerrado por las bolas.
Se verifica también la entrada intercambiada
$B_{0,1;0,0}$: la diferencia encierra el producto
independiente de normas de Gram.

**Tubos complejos.** Se calculan las tres
primitivas por series de Taylor en cada panel con
bolas de [FLINT](https://flintlib.org/). Los discos
de mayoración no tocan ramas ni el disco del
otro contorno. Cada panel de la cuadratura de
Clenshaw–Curtis tiene pesos positivos que suman
dos en la coordenada normalizada. Para elipse
de Bernstein de parámetro $ρ$, se trunca la
serie de Chebyshev en el grado de exactitud
de la regla y se añade la cola geométrica.
El error se propaga por la contracción de
Cauchy y por el residuo. Para anchos
$(11/20,3/10)$ se obtiene

    B_1000 = [10942107.58168 ± 5.47e−6] + [−124372.75739 ± 3.96e−6] i,

con mayorante de error de cuadratura
$1.575·10^{-6}$. Este es un recinto finito,
no un intervalo del valor de ancho cero.

## Residuos del bloque racional izquierdo

La densidad izquierda en cada A tiene como
único polo ordinario el C cruzado correspondiente.
Multiplicar por $P(A)(A-C)$ deja un polinomio
de grado a lo sumo cinco en esa variable. Se
interpolan los dos A en una rejilla racional de
seis por seis, con comprobación en puntos
adicionales, y se evalúan numéricamente **en el
cuerpo finito** de primo 100000081. Hay dos
configuraciones separadas de ordinarios sobre
la misma curva de prueba:

| Configuración | Residuo A₂–C₁ | Residuo A₀–C₂ | Residuo doble |
| --- | ---: | ---: | ---: |
| (3.2,2.7,1.9,1.6,1.2,1.0) | 81735428 | 63462996 | 22250036 |
| (3.7,2.8,2.1,1.7,1.4,0.9) | 29131263 | 93605682 | 18432353 |

Se calculan además los bloques fusionados de
17 y 16 piernas **sin interpolación**, reemplazando
en cada par la fila A–C por la raíz suma. La
paridad de intercambio de la raíz suma es impar,
el producto de paridades del C y del A originales.
En la normalización racional del código, cada
cociente simple es −2 y el doble es 4 en las dos
configuraciones. El signo se ve en
$1/(z_C-z_A)$ y al eliminar la fila y columna
de fermiones opuestos de la misma coordenada;
el factor dos es el factor por entrada del
núcleo de Szegő que se quitó en la normalización.
No hay polo en la contribución con los dos
root currents en hojas distintas.

Por tanto no es correcto omitir los términos
de tercer tipo suponiendo cero su residuo
izquierdo. Los bloques fusionados sirven para
extraerlo sin calcular un límite singular.
La identidad de Ward previa sigue diciendo que
estos no son polos sin masa de la **amplitud**.

Reproducción: <code>opus_b46_su9_neutral_g5_cauchy_complex.py</code>
para la carta y los controles flotantes;
<code>opus_b46_su9_neutral_g5_cauchy_ball.py</code> y
<code>opus_b46_su9_neutral_g5_cauchy_ball_tube.py</code>
para las bolas; y
<code>opus_b46_su9_neutral_g5_left_residues.py</code>
para la interpolación modular. Este último usa, como
el bloque izquierdo, el pin de Opus en
<code>PYTHONPATH</code>; <code>--check-frame</code>
reconstruye además el marco físico antes de interpolar.

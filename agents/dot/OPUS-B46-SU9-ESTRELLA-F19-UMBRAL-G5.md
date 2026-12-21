# Una región de convergencia para el canal W18 de género cinco

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: `8a7f6b8`. Se sigue una
componente Cartan del [canal aislado](OPUS-B46-SU9-ESTRELLA-F19-CANAL-AISLADO-G5.md),
con los fermiones en las dos C axiales. Su
[bloque derecho exacto](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md)
permite escoger el escalar en picture −1
según el divisor, sin cambiar el correlador derecho.

**Resultado.** En el cosido afín estándar hay una
trayectoria explícita de momentos de cuatro
dimensiones hacia el umbral en la que **todas** las
divisiones de la esfera son absolutamente
integrables. En el umbral mismo sólo quedan 128
divisores marginales en las cotas. Su único término
marginal posible tiene espín de costura −1, no
espín cero; el promedio angular lo elimina.
No se calcula el valor de la amplitud integrada
ni se afirma convergencia absoluta en el punto
de momento cero antes del promedio.

## Cota exacta desde los momentos de los dos bloques

En una partición con sección de costura $q=ρe^{iθ}$,
la potencia radial por $dρ/ρ$ al umbral es
$Δ=h_L+h_R-2$. El modo angular es
$h_L-h_R$; los pesos incluyen el espín y
superghost de las piernas derechas. Las dos potencias
se pueden leer sumando los exponentes del OPE en el
grupo que colisiona. Es el uso de los parámetros
de costura de [Sen, §3](https://arxiv.org/abs/1408.0571).

* A la izquierda se suma el momento $p$ de
  semilla de los dos E8 y el momento espectador $s$.
  En giro de intercambio impar, el suelo es
  $p²/4+s²/2+1/2$. En giro par se reemplaza el último
  $1/2$ por el mínimo cuadrático en $E_8-(p-aV)/2$,
  donde $a$ es la suma de etiquetas afines. La primera
  fórmula usa el peso del twist de intercambio; la
  segunda permite todos los repartos de momento entre
  las dos copias. Proyectar o añadir osciladores
  sólo puede quitar términos o elevar el peso.
* A la derecha las asignaciones de PCO se agrupan
  por momento y por tres conteos de H. Para cada
  subconjunto se conservan sólo las sumas que
  tienen complemento con las cargas totales
  correctas. El suelo del exponente es
  $(p_R²+H²+H_{\mathrm{espacio\mbox{-}tiempo}}²-q_φ(q_φ+2))/2$.
  $q_φ$ está entre −2 y 0 en toda división.
  Intersectar los dos inventarios evalúa el
  mínimo de **toda** asignación, sin muestrear
  posiciones ni recurrir a fases.

Se examinan 131 053 divisiones (todas, salvo las
piernas individuales, identificando un conjunto
con su complemento). En el picture fijo inicial
hay sólo 281 divisiones donde la cota bruta no es
estrictamente positiva: 25 de dos piernas, 128 de
cuatro y 128 de cinco. Variar la última pierna
sin elevar deja una cota **estricta** en las 153
de dos y cuatro. Los dos Ramond nunca se mueven.
El resto son exactamente:

| Divisor marginal | Número | $h_L,h_R$ |
| --- | ---: | --- |
| una F de cada sabor (0,3,6), más C₁ y A₂ | 64 | (1/2, 3/2) |
| una F de cada sabor (0,3,6), más C₂ y A₀ | 64 | (1/2, 3/2) |

Son las dos parejas cruzadas, con tres F añadidas.
Como $Δ=0$ sólo en los mínimos, cualquier
término marginal tiene (e^{-i	heta}). El promedio
en un círculo completo de costura lo quita. Dos
divisores de la misma fila son incompatibles en
una degeneración estable: se cruzan y ninguno
contiene al otro. Entre filas se cruzan salvo
en 1728 pares disjuntos; por tanto como máximo
dos parámetros pueden ser marginales a la vez.
En una carta de cruces normales se promedia cada
ángulo por separado y se eliminan también los
términos conjuntos. Las potencias positivas quedan
separadas de cero en la rejilla racional de pesos.

## Una aproximación real desde integrales absolutas

Tómense tres vectores nulos futuros (n=(1,0,0,1)),
(u=(1,1,0,0)), (v=(1,0,1,0)) con firma
((-+++)). Los momentos externos, antes de
multiplicar todos por (t), son:

| Pierna | Momento |
| --- | --- |
| F₀ y F₃ (cuatro de cada una) | (n) |
| F₆ (cuatro) | (-2n) |
| C₁, C₂ | (u) |
| A₀, A₂ | (-v) |
| C₃, C₄ (los dos fermiones) | (-2u, 2v) |

Conservan el momento total, son nulos y el
producto espinorial de los dos fermiones no es
idénticamente cero. Todos los 128 divisores
marginales llevan (K=u-v), así que
$K²=2>0$. El factor de espacio-tiempo sube ahí
$Δ$ en $α′t²$ sin alterar el espín de costura.
En los demás divisores, $|K²|≤72$ y la brecha
estricta calculada es al menos $1/6$.
Así $0<α′t²<1/216$
hace positivas a la vez todas las potencias
radiales. El cosido de esferas sólo tiene divisores
de separación; en las intersecciones se usan sus
parámetros independientes y las mismas cotas en
cada variable.

Esto da una forma de acercarse al umbral sin
restar ningún polo sin masa. Si se trabaja
directamente a momento cero, puede quitarse
localmente el único modo marginal, cuyo promedio
angular es cero. Este control de convergencia no
determina el signo, la normalización relativa de
otros tensores, ni si la integral finita se anula.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_neutral_g5_radial.py`.

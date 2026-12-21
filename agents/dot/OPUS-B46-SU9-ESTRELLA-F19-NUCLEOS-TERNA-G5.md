# W18: escalas exactas del banco de Cauchy cuando colisionan tres ramas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [media de semigiros](OPUS-B46-SU9-ESTRELLA-F19-SEMIGIROS-G5.md)
da una integral absoluta, pero al evaluar su densidad
hay que controlar las potencias grandes de los
períodos internos. Aquí se separan los términos
dominantes de las entradas de bajo grado de los
[Grams y núcleos](OPUS-B46-SU9-ESTRELLA-F19-TABLA-CAUCHY-G5.md).
Se trata del banco común a los sabores, no todavía
de un desarrollo de la densidad física completa.

## Límite local y factores de fase

Trasladar el centro de colisión a 0 y usar monomios
en esa coordenada. Las tres ramas se escriben
$q\xi_j$ y las otras nueve definen $R(z)$; $R(0)\ne0$.
Sea $P_3(z)=\prod(z-\xi_j)$, de modo que

    P_q(qz) = q³ P₃(z) R(qz).

Sean $G_{A,C}$ los Grams de peso $|P_q|^{-1}$ o
$|P_q|^{-5/3}$ respectivamente. Sea $K_{mnp\ell}$
el núcleo con monomio $a^m c^n\bar a^p\bar c^\ell$
y polo $(a-c)^{-1}$. Para $r=|q|$ se obtienen:

| entradas | factor multiplicado por el período del cúbico |
| --- | --- |
| $G_A(0,0)$ | $r^{-1}|R(0)|^{-1}$ |
| $G_C(m,p)$, $m+p\le2$ | $q^m\bar q^p r^{-3}|R(0)|^{-5/3}$ |
| $K_{mnp\ell}$, $m+p\le1$, $n+\ell\le3$ | $q^{m+n-1}\bar q^{p+\ell}r^{-4}|R(0)|^{-8/3}$ |

El período local es la integral en todo el plano
(o en el producto de dos planos), sustituyendo $P_q$
por $P_3$. **Después de dividir por el factor**,
el error es $O(r[1+\log(1/r)])$ en los Grams y
$O(r[1+\log(1/r)]^2)$ en esos núcleos.
Son cotas absolutas incluso si el período local es
cero, y uniformes al mantener ambas geometrías en
compactos de configuraciones separadas. No se fija
una constante numérica de ese resto.

## Prueba de la cota

En un disco fijo sin raíces de R se aplica
$a=qz,c=qw$, con jacobiano $r^4$ y polo
$q^{-1}(z-w)^{-1}$. La diferencia entre los
factores suaves externos reescalados y sus
valores en cero se acota allí por
$C\min(1,r(|z|+|w|))$.
Cerca de una raíz local, la parte singular del
cruce tiene exponentes $1$, $5/3$ y 1 en las
dos distancias a la raíz y al polo. A escala
común la potencia total $11/3$ es menor que
la dimensión real cuatro; en las subregiones
donde una distancia domina a la otra se
integran primero potencias menores que dos.
Esto también controla el polo en las raíces
remotas y, fuera de éstas, su exponente 1 es
localmente integrable en la diferencia compleja.

Para la cola del cruce local escribimos
$k_A=m+p\le1$, $k_C=n+\ell\le3$.
En una corona grande con ambos módulos comparables
se gana $5-k_A-k_C\ge1$ después de integrar
el polo sobre la diferencia. Si $|z|\ge2|w|$,
el polo gana otra potencia de z, y el integral
en w hasta radio $|z|$ es a lo sumo logarítmico
(el caso $k_C=3$). La cola de z aporta
$2-k_A\ge1$. En el sentido opuesto el
integral interior es como máximo logarítmico
($k_A=1$) y la ganancia exterior es
$4-k_C\ge1$. En conjunto la integral
absoluta sobre $\max(|z|,|w|)>T$ es
$O(T^{-1}(1+\log T))$. Para un solo Gram
es $O(T^{-1})$ por la potencia de su peso.

Cortar estos integrales en $T\asymp r^{-1}$
y usar la cota lipschitziana de los factores
externos da los errores indicados: el primer
momento truncado de la cola del cruce es
$O(1+\log^2 T)$, y para el Gram es $O(1+\log T)$.
La región donde ninguno de los ordinarios está
cerca de la terna es uniformemente integrable
en las variables originales (también en infinito
con el peso de las doce ramas). En la región
donde uno está cerca y el otro fuera del disco,
se puede separar el polo si el primero está en
el disco de mitad del radio; fuera de éste
los pesos ya son uniformes. En el caso A cerca,
el factor no normalizado crece a lo sumo como
$r^{k_A-1}$, o $1+\log(1/r)$ cuando $k_A=1$.
Con C cerca se reemplaza eso por $r^{k_C-3}$,
o el logaritmo si $k_C=3$. Tras normalizar,
las dos regiones son $O(r[1+\log(1/r)])$.
No se intercambia una expansión puntual con
un integral que no esté cubierto por estas cotas.

## Control independiente en la terna equilátera

Con $P_3=z^3-1$ y $\omega^3=1$, rotar
ambos ordinarios por ω da la regla exacta
$m+n-p-\ell-1\equiv0\pmod3$ para que
un núcleo local pueda ser distinto de cero.
En particular el núcleo constante se anula
aunque su escala prefactor sea $r^{-5}$.
Las dos entradas lineales holomorfas cumplen

    K₁₀₀₀ − K₀₁₀₀ = G_A(0,0) G_C(0,0) > 0.

La resta sólo cancela el polo $(a-c)^{-1}$;
prueba que los dos líderes no pueden anularse
ambos, pero no fija un signo para W18.
Los Grams diagonales del cúbico se calculan
por $w=z^3$, con los tres antecedentes y
jacobiano exactos. Para el peso $|P_3|^{-2\lambda}$
y monomio de grado d en ambos lados se obtiene

    (π/3) Γ(a)Γ(b)Γ(1−a−b) / [Γ(1−a)Γ(1−b)Γ(a+b)],
    a=(d+1)/3, b=1−λ.

En particular $G_A(0,0)=G_C(0,0)$ para este
cúbico porque se intercambian b y $1-a-b$.
La regla se prueba con el cambio de variable y
la integral beta compleja, no ajustando la malla.
Los valores locales se evalúan en bolas y se
comparan con la tabla de 12 ramas para seis
escalas de q complejo y nueve raíces fijas
sin simetría rotacional. La tabla de 12 ramas
en este control es **numérica**, no un recinto
uniforme de la densidad.

## Censo de las 2700 entradas y cinco logaritmos exactos

Para índices arbitrarios se ponen $k_A=m+p$,
$k_C=n+\ell$. Las cuatro tasas de crecimiento son

    remoto: 0        sólo A: 1−k_A        sólo C: 3−k_C
    A y C juntos: 5−k_A−k_C.

El máximo κ da la potencia $r^{-\kappa}$.
Para verlo, dividir las dos distancias al centro en
escalas diádicas entre r y una constante. En
$|a|\ge2|c|$ el polo da $1/|a|$, y en la corona
los factores son $R_A^{k_A-2}R_C^{k_C-3}$.
Sus tres vértices (ambas distancias fijas, C pequeña,
ambas pequeñas) dan las tasas 0, $3-k_C$,
$5-k_A-k_C$. En el sentido opuesto salen 0,
$1-k_A$, $5-k_A-k_C$. Las coronas comparables
dan los extremos 0, $5-k_A-k_C$; su polo
se integra en la diferencia. Los discos de
radio $O(r)$, incluso sus raíces, son un número
acotado de escalas una vez normalizadas.
Las zonas remotas se acotan de la misma forma
con una escala de orden 1 y con sus singularidades
locales integrables.

La suma de módulos sobre los triángulos de
escalas tiene hasta un logaritmo por dimensión
de la cara que maximiza la tasa: es la suma
geométrica en la(s) dirección(es) transversal(es).
El censo tiene 2409 máximos únicos (2160 remotos,
75 sólo A, 144 sólo C, 30 conjuntos), 269 aristas
empatadas y 22 triángulos empatados. Esto es
un censo previo al promedio sobre ángulos.

Para las entradas complejas **ya integradas**
la cota dominante no necesita un logaritmo salvo
en cinco casos de tasa cero. En las zonas ordenadas se expande
el polo como su término independiente del
ángulo del punto de radio menor (el primer
término $1/a$ o $-1/c$), más un resto que gana
el cociente de los radios. Para un factor
$W_A=|P_q|^{-1}$ o $W_C=|P_q|^{-5/3}$,
entre $C_0r$ y $\delta$ su diferencia relativa
con el peso radial homogéneo es

    O(e(R)),     e(R) = r/R + R .

Si una escala es marginal en el término principal
de la zona $|a|>2|c|$, entonces $k_A=2$ o $k_C=3$.
Sus fases respectivas son $m-p-1$ y $n-\ell$:
en el factor marginal el entero es impar.
Para $|c|>2|a|$ los marginales son $k_A=1$
o $k_C=4$ y los modos $m-p$ o $n-\ell$
también son impares. Al integrar el ángulo se
gana $O(e(R))$ por escala marginal; la suma
diádica de e es acotada. El resto del polo
acerca las dos escalas con un factor geométrico.
Así se quita el único logaritmo de cada arista
empatada. En un triángulo empatado el término
principal se separa en dos factores angulares
y gana el producto de las dos e. El resto
es $O(\log(1/r))$, no $O(\log^2(1/r))$.
Si una variable cae en el núcleo o fuera del
disco fijo, sólo la otra puede tener un
intervalo logarítmico; la misma fase marginal
en el primer término lo elimina, y el cociente
de radios del resto es sumable. Las coronas
de borde de ancho comparable a r o a δ no
añaden intervalos largos.

Los 22 triángulos empatados sólo ocurren
para $(k_A,k_C)=(1,4)$ o $(2,3)$. En ellos
se puede sustituir el producto de pesos por
el homogéneo de **ambas** variables en el
anillo $C_0r<|a|,|c|<\delta$ con error $O(1)$:
para puntos comparables o para el resto del
polo separado, el error lleva
$e(R_A)+e(R_C)$ y los radios comparables
o su cociente geométrico hacen la suma
acotada. El término principal separado
con dos tasas marginales se trata por las
dos fases impares anteriores. Esta
justificación no supone que la expansión
de la densidad física tenga el mismo
logaritmo que los núcleos individuales.

El integral homogéneo sólo sobrevive si
$m+n-p-\ell-1=0$ por rotación simultánea.
Para calcularlo, integrar los dos ángulos
a radios desiguales:

* Si $|a|>|c|$, el polo se expande en $c/a$.
  Sólo sobrevive $j=m-p-1\ge0$. El integral
  angular es positivo y en el cociente de
  radios pequeño queda la potencia
  $h=k_C-3+j>0$.
* Si $|c|>|a|$, se expande con signo menos
  en $a/c$. Sólo sobrevive $j=p-m\ge0$ y
  queda la potencia $h=k_A-1+j>0$.

Exactamente uno de los dos sectores aporta.
Con $L=\log(\delta/(C_0r))$ el integral de
los dos logaritmos radiales es
$L/h-(1-e^{-hL})/h^2$. Así, en el orden de
índices del programa $(m,n,p,\ell)$,

    K = (2π)² |R(0)|^(−8/3) · c_log · log(1/r) + O(1).

| índices | $c_{\mathrm{log}}$ |
| --- | ---: |
| (0,3,1,1) | −1 |
| (1,2,0,2) | +1 |
| (0,3,2,0) | −1/3 |
| (1,2,1,1) | −1 |
| (2,1,0,2) | +1 |

En las otras 2695 entradas basta la potencia
$r^{-\kappa}$ sin logaritmo. El coeficiente
de estos cinco logaritmos no depende de la
forma interna de la terna ni del argumento
de q. Es real, con los signos de la
orientación $(a-c)^{-1}$. Para cercar **la
contracción** habrá que combinar estos
términos con los numeradores observados,
sus potencias externas y los otros cuatro
períodos; ninguno de estos cinco logaritmos
por sí solo es una singularidad de W18.

## Precondicionar los dos Grams antes de contraer

Para A tomar $h=1$ y para C $h=3$. En el índice
holomorfo j se aplica el multiplicador
$d_j=r^{h/2}/q^j$ si $2j<h$, y 1 si $2j>h$;
en el antiholomorfo se usa su conjugado.
El Gram así escalado converge a una matriz
**bloque diagonal definida positiva**:

* En el bloque $2j<h$ quedan los períodos
  del cúbico con el factor $|R(0)|^{-1}$
  o $|R(0)|^{-5/3}$, respectivamente.
  Sus límites anteriores mantienen su signo
  positivo para toda forma separada.
* El bloque $2j>h$ converge al Gram remoto
  de los monomios que se anulan al menos a
  primer orden (A) o segundo (C) en 0,
  con el peso que conserva las tres raíces
  en 0. Estos pesos sí son integrables en
  ese subespacio y sus matrices son
  definidas positivas.
* Un término de cruce tiene cota bruta
  $O(r^{-\max(0,h-m-p)}[1+\log(1/r)])$;
  al multiplicar por el único d no trivial
  queda al menos media potencia positiva
  de r. Por ejemplo C(0,2) crece a lo
  sumo como $r^{-1}$, y se escala
  por $r^{3/2}$.

Por tanto el número de condición de cada
Gram escalado queda acotado al cerrar el
divisor, también uniformemente en un compacto
de formas separadas. Esto no asegura un
número pequeño en cualquier carta o base
monomial; evita la divergencia provocada
sólo por la escala triple. Convertir los
tensores en la base recíproca antes de la
contracción mantiene su valor.

Control numérico y censo exacto:
```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_cluster_kernels.py
```

En las seis escalas, a $r=1/256$ el Gram C
baja de número de condición $1.15\cdot10^8$
a $1.51\cdot10^4$ al escalar; para A baja de
587 a 33.3. La diferencia finita de los cinco
núcleos normalizados al aumentar $\log(1/r)$
en $\log 2$ aproxima sus coeficientes
con error absoluto máximo 0.113. Esta prueba
de malla sólo controla el programa numérico;
las pendientes exactas vienen del integral
angular anterior. El defecto global de la
recurrencia Cauchy–Gram en esa malla es
$1.33\cdot10^{-8}$ relativo.

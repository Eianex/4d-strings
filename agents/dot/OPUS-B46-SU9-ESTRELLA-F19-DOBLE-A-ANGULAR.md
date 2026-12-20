# B46 SU9: integración de la burbuja con dos ordinarios A

#690 · pin físico 8a7f6b8 · continuación del
[censo de regiones](OPUS-B46-SU9-ESTRELLA-F19-REGIONES-MODO-ANGULAR.md).
Para el soporte de espín cero $T\cup\{16,17\}$ se integran
los dos A y toda la forma de la terna. El resultado en
parte finita circular y collar de diámetro es no nulo
en dos exteriores racionales. No se ha emparejado con
los soportes donde uno o ambos A escapan, ni equivale
a la amplitud W18.

## Extracción del líder

Se escribe $T=(0,2,5)$ con las ramas en $(0,1,t)$
después de sacar la escala $q=b_3-b_0$; $a$ es A₁₆ y
$b$ es A₁₇. El soporte de cinco piernas tiene pesos
$(3/2,3/2)$. Los pisos adaptados para los pares
rama–A son $(3/2,3/2)$, para A–A son $(2,2)$,
y para un par de ramas $(7/6,7/6)$. El piso derecho
crudo de A–A en el picture inicial es 0: no se usa
para inferir un polo, porque el bloque equivalente
en otro picture tiene piso 2. En cada quiralidad
se retiran $(b_i-b_j)^{-5/6}$ en los pares de ramas y
$(a-b_i)^{-1/2}(b-b_i)^{-1/2}$ en los ordinarios.
No queda polo en $a=b$. La homogeneidad del numerador
residual es dos.

Si sólo escapa uno de los ordinarios, el
subsoporte rama–rama–rama–A tiene pesos $(1,2)$.
Si escapan ambos, la terna sin ordinarios tiene
$(3/2,3/2)$. Las comparaciones de grados en
costuras anidadas dan a la izquierda grado
total ordinario $\le1$ y a la derecha grado
individual ordinario cero. En particular
la derecha es una cuadrática $R(t)$ que no depende
de $a,b$. No basta verificar el grado total
ordinario: se necesita la cota adaptada derecha
de cada cuaterna por separado.

A la izquierda, el piso 3 para $(b_3,a,b)$ obliga
al numerador a anularse cuando $a=b=b_3$.
Para $(b_3,b_6,a)$ y $(b_0,b_3,b)$ los pisos
$13/6$ obligan a un cero cuando el ordinario se
une al par de ramas que colisiona. Por homogeneidad
y traslación, antes de fijar las ramas se obtiene

    L = α (b₃−b₀)(a−b₃) + β (b₃−b₆)(b−b₃).

Los coeficientes pueden depender del exterior.
En los dos exteriores comprobados, la reconstrucción
exacta da $\beta=\alpha\ne0$, es decir, en la
normalización $(0,1,t)$,

    L = λ [(a−1)+(1−t)(b−1)].

A la izquierda se comprueban 36 puntos exactos,
variando la forma, ambos ordinarios y el exterior.
Se usa el coeficiente racional $q^{-10}$.
A la derecha, el nivel entero 2 contiene 478 818
asignaciones; se suman en GMP, se interpola la
cuadrática y se contrasta con otros ordinarios
y con un cuarto valor de forma en ambos exteriores.
Un control adicional por claves de carga da nueve
perfiles locales, cada uno ya cuadrático sin $a,b$.

## Los dos ordinarios y el momento de Legendre

Sea $P_3(z)=z(z-1)(z-t)$ y $W_A=|P_3|^{-1}$.
El escalar $G(t)=\int W_A(a)d^2 a$ es absoluto.
El primer momento $M(t)=\int aW_A(a)d^2a$ se
entiende con discos: en infinito se resta
$a/|a|^3$ fuera de un disco fijo. Esta resta
tiene media angular cero y deja resto integrable.
Trasladar el centro del disco grande no cambia
el límite; el error en la diferencia de los
discos es $O(R^{-1})$. Así la parte finita es
compatible con traslaciones y dilataciones afines.

En la curva doble de Legendre escríbanse
$\omega_0=dz/\sqrt{P_3(z)}$ y $\omega_1=z\omega_0$.
La segunda es de segunda especie, con polo doble
sin residuo en infinito; en la coordenada local
$z=u^{-2}$ la primitiva polar tiene sólo $u^{-1}$.
El término de borde al aplicar la bilineal de
Riemann a $\omega_1\wedge\overline{\omega_0}$
desaparece en el disco circular: el término
constante en módulo tiene armónico no nulo y
los demás tienden a cero. La integral de área
de cada producto en el plano es la mitad de
la correspondiente en la cubierta. Con
$K=K(t),K'=K(1-t),E=E(t),E'=E(1-t)$,
los ciclos tienen períodos $(4K,4iK')$ y
$(4(K-E),4iE')$. Se deduce

    G = 8 Re(K conj K'),
    M = 4 [(K−E) conj K' + E' conj K].

Aquí $K,E$ toman el parámetro (no el módulo).
Los recintos Arb se verifican bajo $t\mapsto1-t$,
$t\mapsto1/t$ y contra $M=(1+t)G/3$ en la forma
equilátera. El producto de los dos ordinarios,
en parte finita circular, queda reducido a

    λ (2−t)(M−G) G conj(R(t)).

Las dos colas lineales ordinarias no son
absolutas para la densidad no sustraída.
Este cálculo no sustituye la transición hacia
las regiones donde escapa un ordinario.

## El plegado permite probar no anulación sin cuadratura de forma

Con el collar de diámetro, el peso de forma
antes del plegado es $|t(1-t)|^{-5/3}/m(t)$
con $m(t)=\max(1,|t|,|1-t|)$, como para la
terna desnuda. Se pliega sobre
$\mathcal D=\{|t|\le |1-t|\le1\}$.
Para una permutación de las ramas $(b_i,b_j,b_k)$
se escriben $d=b_j-b_i$, $e=b_k-b_i$,
$t'=e/d$. El cambio de variable y el collar
producen $|d|^2$. Los ordinarios transformados
satisfacen $G(t')=|d|G(t)$ y
$M(t')=|d|(M(t)-b_iG(t))/d$. Con ello
la contribución plegada, sin el factor común
$\lambda$ y el peso de $\mathcal D$, es

    G Σ_(i,j,k) (2d−e) (M−b_j G) conj[d² R(e/d)].

Al escribir $R(t)=r_0+r_1t+r_2t^2$, se definen
las funciones

    A_n = Σ (2d−e) conj(d^(2−n) e^n),
    B_n = Σ b_j (2d−e) conj(d^(2−n) e^n),
    J_n = ∫_D |t(1−t)|^(−5/3) (A_n M G−B_n G²) d²t.

Los $J_n$ son reales por la reflexión de
$\mathcal D$. Son finitos: el único ancla de
la tapa compacta es $t=0$, donde $G,M$ tienen
a lo sumo crecimiento logarítmico y el peso
es $|t|^{-5/3}$. Las restas de las dos colas
son uniformes en la tapa, pues las raíces
permanecen acotadas y $W_A=|a|^{-3}+O(|a|^{-4})$
fuera de un disco fijo. Así se puede plegar la
parte finita sin usar Fubini sobre el módulo
no sustraído.

Las seis permutaciones dan las identidades
polinómicas verificadas en el script:

    A₀+A₁=0,   A₂=2A₁,   B₂=2B₁,
    B₀+B₁=4 |1−t+t²|².

Por tanto $J_2=2J_1$ y $J_0+J_1$ es estrictamente
negativo. El resultado de forma, aparte de los
factores comunes, es

    conj(r₀) J₀ + conj(r₁+2r₂) J₁.

No hace falta calcular $J_0,J_1$ por separado:
basta que $r_0$ y $r_1+2r_2$ sean linealmente
independientes sobre los reales. El determinante
de sus partes real y de sus coordenadas en
$i\sqrt3$, dividido por $\Re R(4/9)^2$, se
reduce en 1009 a 983 y 710 en los dos exteriores.
Así se excluye exactamente la cancelación
después de las dos integraciones ordinarias
y de la forma móvil en esta región.

## Ganancia en la esquina donde llegan ambos A

Considérese la esquina anidada $T\subset S=T\cup AA$,
con los dos A a escala comparable de la terna y
separados entre sí en la carta exterior. Sea $p$
la escala de T respecto a S. En el líder derecho
de S, la cuadrática residual es homogénea en las
diferencias de ramas y no contiene a los ordinarios.
Por ello aporta $p^2$, frente a $p^{-5/2}$ de los
tres pares de ramas, mientras los factores rama–A
tienen límite regular. La potencia resultante
$p^{-1/2}$ gana una unidad frente al piso
$p^{-3/2}$ de T. Es decir, los dos líderes derechos
no coexisten en la intersección de las dos caras.

Mirando la misma esquina desde el líder de T,
el grupo de los dos A al acercarse juntos al nodo
tiene piso efectivo derecho $h_R(S)\ge5/2$ en ese
coeficiente; a la izquierda sólo hace falta
$h_L(S)\ge3/2$. La pérdida del producto, a forma
comparable fija, es a lo sumo $r^{-3}$ contra
cuatro dimensiones reales de los dos ordinarios.
No aparece el logaritmo radial de solapamiento
de los dos líderes en esta esquina comparable.
Esta ganancia no cubre las esquinas donde sólo
uno de los A sigue a la terna o las escalas se
separan; allí subsisten las restas angulares.

Faltan los términos de transición definidos por
la elección de collar global, las otras regiones
con ordinarios dentro y la integración exterior.
No se suma la parte finita desnuda y la de dos A
como si fueran contribuciones ya emparejadas.

Reproducción (python-flint 0.9.0, g++ y GMP):

    PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests OPENBLAS_NUM_THREADS=1 \
      python agents/dot/scripts/opus_b46_su9_neutral_g5_double_a.py

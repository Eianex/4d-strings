# CCAA par: del momento reducido al corte conjunto

#690 · pin físico `8a7f6b8`. En el sector de terna `(0,2,5)`
y cuatro ordinarios `(3,7,16,17)`, el **coeficiente líder par** admite un corte por diámetro
común. Su integral de forma y ordinarios converge al límite
circular con error $O((1+\log R)/R)$, incluso cerca de la
degeneración. Esto vale tanto antes como después de la
reducción de momentos, sin identificar ambas integrales
a radio finito.

## Densidad y dos truncamientos

Usamos la carta de diámetro (D_0=\{|t|≤|1-t|≤1\}), ramas
(0,1,t), (r=|t|), (L=1+|\log r|),
(P(z)=z(z-1)(z-t)), y pesos
(w_A=|P|^{-1}, w_C=|P|^{-5/3}).
El peso externo de forma es (|t(1-t)|^{-5/3}).
Sean (B_R) los cuatro discos de radio (R) centrados en cero;
(D_R) exige diámetro menor que (R) entre los siete puntos, y
por tanto (D_R\subset B_R). Los resultados siguientes permiten
tomar el límite de cualquiera de estos dos dominios.

La parte regular reducida es el producto de los dos pesos A y la norma
(|R_e(c,d)|^2 w_C(c)w_C(d)) de la [identidad par](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-ORDINARIOS.md).
Los coeficientes del polinomio (R_e), en variables no
centradas, son (O(1),O(r),O(r^2)) en grados (2,1,0);
el grado dos es exclusivamente (cd). Luego
\[
 |R_e(c,d)| \le C(|c|+r)(|d|+r).
\]
Cada uno de los dos residuos es una suma de dos productos,
indexados por (m=0,1). Uno de ellos, salvo los factores
exteriores a la burbuja, es de la forma
\[
 w_A(b)\,g_m(c)\,K_m(a,d),\qquad
 K_m(a,d)=\frac{P(d)\bar d^m w_C(d)w_A(a)}{a-d}.
\]
Aquí (g_m) incluye (w_C(c)), el factor
(D(c-t/2)+O(t^2)) y el coeficiente de (\bar d^m) en
(\overline{R_e(c,d)}). En consecuencia
\[
 |g_m(c)|\le C r^{1-m}(|c|+r)^2w_C(c).
\]
La otra pareja se trata intercambiando (a,b) y (c,d).
Estas cotas no requieren que (g_m) tenga signo.

## Cotas uniformes y sustracción angular

El peso (v_C=(|z|+r)^2 w_C(z)) tiene integral (O(1)).
En el disco de la colisión, (|z|≤2r), se reescala por (t):
el coste es (O(r^{2/3})). Entre (2r) y (1/2) es
(O(|z|^{-4/3})); en torno a 1 queda una sola singularidad
integrable y en infinito (v_C=O(|z|^{-3})). En parte compacta
alejada de (t=0) la separación de las ramas da las mismas
cotas con una constante mayor. Los dos pesos (v_C,w_A) tienen
colas (O(1/R)); sus primeros momentos absolutos truncados son
(O(1+\log R)) y (O(L+\log R)), respectivamente, y
(\int w_A=O(L)). Esto prueba el error de truncamiento de la norma
por la unión de las cuatro colas con radio (R/2).

Para (m=1) se sustrae de (K_1) el término
\[
 S(a,d)=-w_A(a)\,\frac{e^{i\arg d}}{|d|^2}\,
        \mathbf 1_{|d|\ge 2(1+|a|)}.
\]
Se toma (S=0) para (m=0). Por construcción su integral en
(B_R) es cero: toda la dependencia angular de (d) allí es
un solo armónico. Fuera de una bola fija en las dos variables:

* Si (d) domina, el resto de (K_1) es
  (O(w_A(a)(1+|a|)|d|^{-3})); para (K_0) se tiene
  (O(w_A(a)|d|^{-3})) sin sustracción. En la cola de
  (max(|a|,|d|)) mayor que (R/2), primero se integra (d);
  dividiendo en (|a|≤R) y (|a|>R) queda
  (O((L+\log R)/R)).
* Con radios comparables y grandes, un anillo diádico de radio
  (s) cuesta (O(s^{m-2})), pues la integral de
  (|a-d|^{-1}) sobre un disco de escala (s) vale (O(s)).
* Si domina (a), se usa (|a-d|^{-1}=O(|a|^{-1})).
  La integral en (d), hasta radio (|a|/4), de
  (|d|^m|P(d)|^{-2/3}) es (O(1+\log |a|)) para
  (m=0), (O(1+|a|)) para (m=1). Cerca de las dos ramas
  móviles, los exponentes (2/3+2/3<2) dan una cota uniforme.
  La cola en (a) queda (O(1/R)).

En región acotada el resto es absolutamente integrable para
cada (t\ne 0). Uniformemente, su norma (L^1(da,dd))
queda (O(L^2(1+r^{m-1/3}))). Para verlo se separan los
discos del choque (0,t) del de la rama 1. En un anillo
de escala (s≥2r) cerca del choque, con radios comparables,
el coste es (O(s^{m-1/3})), contando el polo de la diagonal.
Si domina el radio de (d), la masa A interior cuesta
(O(1+\log(s/r))); si domina (a), la masa interior en (d)
es (O(s^{m+2/3})) antes del (s^{-1}) del polo.
El disco de escala (2r) da (O(r^{m-1/3})) por rescalado.
Con un solo punto en el disco y el otro lejos, el acoplamiento
cuesta como máximo la masa logarítmica A; las interfaces de los
discos se cubren con regiones superpuestas sin choque de ramas,
donde el polo diagonal sigue siendo integrable. La rama 1
por sí sola tiene pérdida (1+2/3+1<4). Esto, con
(r^{1-m}|g_m/r^{1-m}|), deja sólo potencias de (L) al
multiplicar las dos integrales restantes. En la parte de
(B_R\setminus D_R) donde alguna coordenada es mayor que (R/2),
al menos uno de los factores aporta la cola (1/R) anterior.

## El armónico en el corte por diámetro

Queda comparar los dominios en (S(a,d) w_A(b)g_1(c)).
Si un competidor (a,b,c) supera (R/4), la integral angular
absoluta de (S) en (d) hasta (R) cuesta (O(1+\log R));
el competidor aporta su cola (O(1/R)).
En el caso restante sea (M=\max(1,|a|,|b|,|c|)).
Todas las demás distancias ya son menores que (R) y,
si (|d|≤R-M), las distancias desde (d) también.
La banda de (d) tiene, contra (|d|^{-2}), masa
(O(M/R)). Los primeros momentos truncados de los tres
competidores acotan su integral por un polinomio en (L)
por (O((1+\log R)/R)). Así ni el desplazamiento del círculo
ni la pérdida del ángulo completo a radio finito aportan un
término constante.

Las mismas estimaciones controlan el resto fuera de (B_R).
Finalmente (|t(1-t)|^{-5/3}L^k) es integrable en (D_0):
cerca de cero su radial es (O(r^{-2/3}L^k)).
Por tanto el error total conserva el orden anunciado.
La prueba no intercambia las integrales de la densidad **sin**
la sustracción y no impone que el término de polo tenga signo
puntual.

## Quitar la reducción de momentos

Para los dos exteriores testados, el numerador original
pertenece a la familia $(U,W,Z)$ de la
[reconstrucción](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-ORDINARIOS.md).
El plegado par y el intercambio de parejas preservan el corte
sobre la **razón** de ambos diámetros: el de los siete
puntos dividido por el de las ramas. Las permutaciones no
añaden un factor al producto densidad-medida, y el polo
doble se cancela antes de integrar. Los dos polos sencillos
son los de arriba, sin usar la reducción de momentos C.
Lo único que cambia es el numerador regular izquierdo.
La identidad exacta nueva, en la carta no centrada, es
\[
 \frac{E}{3U+Z}
 =-\frac{D}{6}cd(c+d)
 +\frac{t(1+t)}{12}(c^2+d^2)
 +\frac{(1+t)(2t^2-3t+2)}6 cd
 -\frac{tD}6(c+d),\qquad D=1-t+t^2.
\]
Se comprueba en la base polinómica exacta mediante
`check_even_diameter` de
[`four_shape.py`](scripts/opus_b46_su9_neutral_g5_four_shape.py).
No se necesita imponer $W=Z+2U$ para esta identidad
regular; sí se usa esa relación para el cociente
$p^{-1}q=1/6$ de los dos testigos. El grado máximo en
cada C es dos y **no hay** término $c^2d^2$.

En parte compacta $|E|$ está acotado por
$C(|c|+r)(|d|+r)(1+|c|+|d|)$, así que su producto por
$\overline{R_e}\,w_C(c)w_C(d)$ es integrable uniformemente
hasta $t=0$ allí. A grandes radios sólo son críticos
$c^2\bar c$ o $d^2\bar d$, **nunca ambos en un monomio**.
Por ejemplo, el coeficiente izquierdo de $c^2$ es
$(3U+Z)(-Dd/6+t(1+t)/12)$ y el coeficiente derecho de
$\bar c$ es $O(|d|+r)$; ambos con el peso de $d$ quedan
dominados por $C v_C(d)$. Se sustrae del término crítico
en $c$ la función $e^{i\arg c}/|c|^2$ para $|c|>4$,
con su coeficiente exacto. El resto de ese momento
en infinito es $O(|c|^{-3})$. Tras las dos sustracciones,
la densidad regular queda dominada por
$Cw_A(a)w_A(b)v_C(c)v_C(d)$. Esto se comprueba por la
expansión de $w_C$ en la cola y la cota anterior en
parte compacta, o separando los grados en la variable
grande. Cada término sustraído tiene media cero en $B_R$;
la diferencia con $D_R$ es la misma estimación de banda
y colas que para $S$, con un competidor C de peso $v_C$
y dos A. La integración en $t$ conserva el orden del
error. Se puede aplicar la reducción de momentos al
**límite circular** y llevar su valor a $D_R$:
no hay que aplicarla dentro del dominio truncado.

Para reconstruir y verificar la identidad sin el coste
del testigo GMP, ejecutar en `agents/dot/scripts` con
`PYTHONPATH=<pin>/src:<pin>/tests` y SymPy:

```python
import opus_b46_su9_neutral_g5_four_shape as f
import sympy as sp

_, _, _, h, _ = f.initialize()
U, W, Z = sp.symbols("U W Z")
z = f.centered(f.left_family(f.basis(h, 0), U, W, Z))
z = (z + z.xreplace({f.a:f.b, f.b:f.a, f.c:f.d, f.d:f.c})) / 2
E, _, _, double = f.split((f.average(z, f.EVEN) + f.average(z, f.ODD)) / 2)
assert not double
f.check_even_diameter(E, 3 * U + Z)
```

## Control del regulador para la pieza impar

Para la parte impar usamos la otra identidad polinómica
del [plegado](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-ORDINARIOS.md).
Su término regular proporcional a \(a-b\) se anula en
**ambos** dominios por el intercambio de las dos A:
el resto de ese integrando no distingue \(a,b\).
Quedan un regular proporcional a \(\Delta(c-d)^2\) y
dos polos sencillos de coeficiente proporcional a \(\Delta\).
A derecha, \(R_o=\Delta(9c_0d_0-D)/4\) con \(c_0,d_0\)
centradas; \(\Delta=O(r)\) en el reducido. En el regular
sólo puede ser crítico un momento C a la vez. En parte
compacta, \((|c|+|d|)^2\le2(|c|^2+|d|^2)\) y las dos
potencias de \(\Delta\) permiten usar
\(\int |z|^2w_C=O(1)\) e \(\int w_C=O(r^{-4/3})\).
Queda \(O(r^{2/3})\) antes de los pesos A. Fuera de la
parte compacta se sustraen los mismos armónicos
\(e^{i\arg c}/|c|^2\), \(e^{i\arg d}/|d|^2\) con
coeficientes dominados por \(C r^2(1+|z|)w_C(z)\)
en la otra C. Para el resto se usa, en la variable
grande, la ganancia de una potencia; en la otra,
todo posible \(r^{-4/3}\) se absorbe en \(r^2\).
Así los primeros momentos truncados y las colas se
controlan con el mismo orden en \(R\).

Para los polos, los pesos de la C no cruzada que acompañan
\(K_0,K_1\) están dominados por
\(C r^2 (|z|+r)w_C\) y \(C r^2(1+|z|)w_C\), respectivamente.
El primero usa la ausencia de término independiente
de orden \(r\) en \(R_o(0,0)\), pues
\(9((1+t)/3)^2-D=3t\).
Sus integrales son \(O(r^{5/3}),O(r^{2/3})\) y sus colas
y primeros momentos truncados se acotan uniformemente.
Por lo tanto también aquí vale el control del polo y
del armónico, con error de forma
\(O((1+\log R)/R)\). No se calcula el valor impar:
en los exteriores reales queda en la parte imaginaria
después de retirar el mismo escalar derecho, pues la
reflexión conjuga todos los polinomios de coeficientes
reales y \(R_o\) lleva además el factor \(\sqrt{-3}\).

## Consecuencia en un collar separado

Para los siete puntos, el piso completo \((3/2,3/2)\)
da grado real \(-11\), con doce dimensiones reales
relativas. La escala \(\sigma\) del diámetro de la terna
tiene entonces medida líder \(d\sigma\) tras absorber
la rotación global, igual que para el corte de cinco puntos.
Si el diámetro de los siete se limita a \(\delta\), y
\(A(R)\) es la integral del coeficiente líder par
en forma y ordinarios bajo \(D_R\), el collar
\(\sigma<\delta/R_0\) aporta
\[
 \int_0^{\delta/R_0} A(\delta/\sigma)\,d\sigma
 =\frac{\delta}{R_0}A(\infty)
   +O\!\left(\frac{\delta(1+\log R_0)}{R_0^2}\right).
\]
Esto no es una corrección logarítmica al acoplamiento:
el error se integra en una potencia superior.
Tampoco fija \(\int_1^\infty A(R)dR/R^2\), que es el
coeficiente del collar homogéneo sin separación adicional.

## Alcance

Se comparan reguladores para el **coeficiente líder CCAA** en
los dos exteriores exactos. La
[proyección del espacio completo](OPUS-B46-SU9-ESTRELLA-F19-CCAA-PERFIL-EXTERIOR.md)
extiende el control de corte a exteriores generales.
La
[certificación par](OPUS-B46-SU9-ESTRELLA-F19-CCAA-ANILLOS.md)
excluye su anulación en esos dos exteriores. Pendientes: emparejar con
subórdenes y regiones exteriores, sumar las otras clases
de ordinarios, y determinar W18. No se afirma que la
parte impar tenga el mismo signo ni que quede resuelta.

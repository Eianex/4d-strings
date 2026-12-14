# Orden 6: la dinámica fuerte pone a prueba el origen del vacío elíptico

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** censo, cota de masas y cargas comprobados con
aritmética exacta. La conclusión no perturbativa vale en
el límite efectivo 4D de SQCD descrito abajo, no para el
problema completo de cuerda a radio infinito.

El reajuste de seis singletes conserva a árbol uno de
los dos acoplamientos de \(1/6,1/3,1/2\). Pero que
un vacío resuelva las ecuaciones perturbativas no
significa que siga siendo un vacío cuando se incluye
una fuerza de calibre que se vuelve fuerte. Aquí
identificamos esa fuerza y la primera contribución
no perturbativa en un régimen donde la teoría de
campos 4D se puede aislar. El término nuevo es
singular cuando los mesones de esa fuerza son cero.

## 1. Cuántos sabores quedan antes de llegar al acoplamiento fuerte

A radio genérico finito, el [censo del vacío](MIXED-SIX-A24-PHI6-ELLIPTIC-CHIRAL.md)
tiene diez fundamentales y diez antifundamentales
de \(SU(11)\), y ningún adjunto escalar ni otra
representación cargada. Agrupamos cada fundamental
y conjugada como un *sabor* para contar su efecto
en \(SU(11)\); no son familias del Modelo Estándar.
Sus cargas abelianas pueden ser distintas. El
soporte de seis valores esperados es singlete de
\(SU(11)\) y sólo permite seis entradas en la
matriz de masas de estos sabores, con rango
máximo cinco por el emparejamiento de etiquetas.

Si la matriz tiene rango \(r\), quedan
\(f=10-r\) sabores ligeros, con \(0\le r\le5\).
La beta holomorfa en la convención
\(\Lambda^b=\mu^b e^{-8\pi^2/g^2(\mu)+i\theta}\)
tiene \(b=3(11)-f=23+r\). Es positiva, y en
todos los casos \(f<11\). Se puede considerar
acoplamiento de partida suficientemente débil
y radio finito para separar la escala fuerte
\(\Lambda\) del primer modo adicional de
momento, de las masas de cuerda y, si \(r>0\),
de las masas no nulas que se integran.
Si esas jerarquías fallan, no se debe aplicar
el argumento de SQCD 4D a este fondo.

Hasta ese límite, las cargas del sector fuerte
son consistentes con su determinante de mesones
\(\det M\), con \(M_{ij}=\widetilde Q_j Q_i\).
En el censo de diez sabores, su carga eléctrica
completa es el vector instantónico
\(a=\operatorname{Tr}Q/12\) y su rótulo cuántico
es \(2\bmod 6\). El
[axión universal](MIXED-SIX-A24-PHI6-ELLIPTIC-DISCRETE-FI.md)
permite el factor instantónico con el mismo
carácter que el determinante (en la convención
holomorfa del cociente de abajo). En las
dos direcciones abelianas residuales el
determinante es neutro y también tiene
carga cero bajo la simetría diagonal de
orden seis. Cada entrada de masa admitida
es neutra bajo esas simetrías, de modo que
integrar los \(r\) pares pesados no cambia
la neutralidad. En las cargas rotas, el
carácter de la masa pesada completa el
emparejamiento por
\[
  \Lambda_{\rm baja}^{\,23+r}
  =\Lambda_{\rm alta}^{\,23}\det m_{\rm pesada}.
\]
\(\det m_{\rm pesada}\) es el determinante del
bloque pesado en una base holomorfa de rango \(r\).
Cuando \(r=0\) su valor en la fórmula es uno.

## 2. La contribución que la prueba perturbativa no veía

Con los singletes tratados como fuentes lentas,
sin nuevos estados al umbral y en el límite de
SQCD con supersimetría \(\mathcal N=1\), el
superpotencial de Affleck–Dine–Seiberg es
\[
 W_{\rm fuerte}
   =(11-f)
     \left(\frac{\Lambda_{\rm baja}^{\,33-f}}
                       {\det M}\right)^{1/(11-f)} .
\]
Es la dinámica estándar de SQCD con \(f<N_c\),
no una nueva regla de selección de la cuerda.
Para \(f=10\) tiene la descripción de un instantón;
si \(f<10\), puede obtenerse por condensación
del grupo no abeliano remanente en una rama con
mesones de rango máximo. Véase
[Intriligator y Seiberg, arXiv:hep-th/9509066, §4.1](https://arxiv.org/abs/hep-th/9509066);
para el tratamiento holomorfo de acoplamientos
como fuentes, [Intriligator, Leigh y Seiberg,
arXiv:hep-th/9403198](https://arxiv.org/abs/hep-th/9403198).

A \(\Lambda_{\rm baja}\ne0\) este término es
singular en el origen \(\det M=0\).
No se cancela con un superpotencial de árbol
regular de mesones y singletes fijados.
Así la solución sólo con los seis valores
esperados singletes **no se puede certificar
como un vacío supersimétrico cuántico del
mismo tipo** en este límite. La descripción
con el origen de SQCD, a acoplamiento finito,
tiene una obstrucción concreta. No deducimos
si el sistema completo elige un vacío con
mesones, una dirección de fuga, otro régimen
fuerte o una degeneración con campos nuevos.
Tampoco identificamos una transición física
entre las descripciones de Higgs y de
confinamiento sólo por observar ese polo.

Como control de que el determinante se puede
variar sin contradecir D, en la aproximación
canónica con diez sabores elegimos un color
ortogonal para cada par y magnitud común \(t\)
para quark y antiquark. Los momentos D de
\(SU(11)\) se cancelan par a par. El aporte
abeliano total es \(|t|^2 a\). Como los seis
valores esperados iniciales \(D_i\) obedecen
\(\sum_i D_i S_i=-a/4\) en las unidades del
censo, la sustitución
\(D_i\mapsto (1+4|t|^2)D_i\)
conserva esa ecuación tras sumar los quarks.
Es un control **D** de un modelo de dos
derivadas, no una prueba de que todo ese
camino sea **F** plano.

## 3. Qué pasa cuando también se abre el radio

En una dirección diagonal de rango \(f\),
\(M=t^2\mathbf1_f\), la dependencia fuerte
es \(W\propto t^{-2f/(11-f)}\).
Es importante no intercambiar este límite
con el de radio grande. Escribiendo
\(t=K\Lambda_{\rm baja}\), en la parte
semiclásica \(K\gg1\) la magnitud del
superpotencial es proporcional a
\(\Lambda_{\rm baja}^3/K^{2f/(11-f)}\)
y la derivada radial a
\(\Lambda_{\rm baja}^2/K^{1+2f/(11-f)}\).
A acoplamiento del volumen fijo, \(g_4^{-2}\)
crece con el radio y la escala fuerte de
esta descripción puede caer exponencialmente,
mucho más rápido que el primer modo de momento.
Eso permite un límite controlado alejado
del origen de mesones aunque el polo exista
a cada radio finito; no se ha construido
un vacío al pasar al continuo.

La conclusión es sobre el candidato y una
fuerza concreta de su teoría de campos.
El vértice perturbativo de los tres modos
fraccionarios y sus pruebas de consistencia
siguen siendo válidos donde se calcularon.
Sigue abierta la estabilidad del fondo
Fayet–Iliopoulos completo y la deducción
intrínseca de cuatro dimensiones.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_ads.py](../../tests/test_mixed_six_a24_phi6_elliptic_ads.py).

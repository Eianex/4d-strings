# El cuártico conmutante del espejo sobrevive a la integración

**Estado `symbolic`** para los índices de área, la congruencia del
retículo de períodos y los pesos de gauge. **Estado `numerical`**
para los controles de los períodos complejos a 55 cifras decimales,
con tolerancia absoluta $10^{-49}$. **Estado `heuristic`** para
la deducción del coeficiente físico en campos libres, sobre la rama
perturbativa del orbifold a área grande. Se usa la normalización
cinética de la [nota de períodos](nonabelian-mirror-quartic-periods.md)
y tensor antisimétrico cero.

## Una cota de acción que vale en la esfera compleja

Para el cuártico $P_1P'A_1C_2$, las cuatro inserciones se ordenan
como $P_1,C_2,P',A_1$ en $0,x,1,\infty$. Tomo los sabores de
$C_2$ y $A_1$ en el origen del tercer toro y el sabor de $A_1$
fuera de las dos órbitas comunes de la ecuación cúbica. Sea
$\omega=e^{2\pi i/3}$. Las dos diferencias sucesivas del plano
simétrico son $p,q$ en coordenadas ortonormales. La razón de
períodos sin la fase entre las filas es
$$
U(x)=\frac{F(1-x)}{F(x)},\qquad
F(x)={}_2F_1(1/3,2/3;1;x).
$$
En una carta que continúa el intervalo real, escribo
$w=\omega^{-1}q$. Los períodos holomorfo y antiholomorfo del
simétrico tienen primeras entradas proporcionales a $-F(x)$ y
$-\overline{F(x)}$. Las segundas son respectivamente
$-\omega F(1-x)$ y $+\omega\overline{F(1-x)}$. La energía
resultante de resolver las dos ecuaciones es
$$
E_s=\sqrt3\left(\operatorname{Re}(\bar p w)
    +\frac{|U p-w|^2}{2\operatorname{Re} U}\right).
$$
El primer término es la diferencia entre las energías de las dos
orientaciones y el segundo es dos veces la energía antiholomorfa.
Así $E_s\geq\sqrt3|\operatorname{Re}(\bar p w)|$, y para área
orientada positiva la igualdad equivale a $U p=w$.
[Control en la carta compleja](../tests/test_heterotic_mirror_quartic_saddle.py).

Sean $s,t$ las diferencias simétricas en tercios de la base original
$(1,\omega)$, antes de dividir la suma por $\sqrt2$. Entonces
$p=s/(3\sqrt2)$ y $q=t/(3\sqrt2)$. El entero
$n=2\operatorname{Re}(\bar s\omega^{-1}t)$ da la cota
$E_s\geq\sqrt3|n|/36$. Ambas diferencias tienen residuos $(1,2)$
módulo tres. Sustituir $s=(1+3a,2+3b)$ y $t=(1+3c,2+3d)$
da $n=-3+9(a-b-c+2ad-ac-bc-bd)$, así que $n=6$ módulo nueve.

En el antisimétrico, las diferencias $u,v$ antes de normalizar
ya son elementos enteros de $\mathbb Z[\omega]$. El producto
ordenado en el sitio escogido de $A_1$ exige que la suma de las
coordenadas de $u+v$ sea 2 módulo tres. Esta condición se
lee en la multiplicación por $1+2\omega$ del producto afín.
Al intercambiar los dos tori pasa a 1 módulo tres. En ambos
casos la condición requiere clase distinta de cero. La energía
antisimétrica se reescribe como
$$
E_a=\tfrac{\sqrt3}{12}
  \bigl(|u|^2+|v|^2+|u-\omega^{-1}v|^2\bigr).
$$
La suma de las tres normas es al menos dos. Si fuera tres,
las tres normas tendrían que valer uno. La norma es congruente
módulo tres con el cuadrado de la suma de coordenadas. Dos
unidades cuya suma tiene clase no nula tienen la misma clase,
por lo que $u-\omega^{-1}v$ tiene clase cero y su norma no puede
ser uno. En el caso de suma dos, uno de los tres vectores es
cero. Las reducciones de $s,t$ módulo dos coinciden con las
de $u,v$, respectivamente, porque suma y diferencia coinciden
módulo dos. Por ello $n$ es par cuando la suma de normas vale
dos. En ese caso $|n|\geq6$, y la única igualdad es $n=6$.

Se obtiene $E_s+E_a\geq\sqrt3/3$ para todo $x$ y todo mapa.
La igualdad exige suma de normas antisimétricas dos, $n=6$
y un mapa simétrico holomorfo. En el tercer plano la energía
es no negativa y el testigo de la nota anterior la hace cero.
Un sabor de $C_2$ fuera del origen con este $A_1$ sí tiene coste
estrictamente positivo en ese plano. La enumeración hasta suma
tres comprueba el descarte de los otros casos de acción baja.
[Censo entero](../tests/test_heterotic_mirror_quartic_saddle.py).

## Todos los mapas mínimos están en el punto medio

**`literature` y `symbolic`.** La coordenada
$\tau=iU/\sqrt3$ del simétrico uniformiza la razón cruzada por
$\Gamma_0(3)$. Con la normalización anterior,
$$x=\frac{27}{27+(\eta(\tau)/\eta(3\tau))^{12}},$$
con $\eta$ la función de Dedekind. El punto medio da
$\tau_0=i/\sqrt3$. Los dos bordes degenerados $x=0,1$ son
cúspides, y $x=\infty$ corresponde al punto elíptico de orden tres.
[Maier, arXiv:math/0611041, §10 y tabla 19](https://arxiv.org/abs/math/0611041) ·
[Shen y Zhou, arXiv:1603.02660, §3.2](https://arxiv.org/abs/1603.02660).

Si se alcanza la igualdad de la cota, $U=\omega^{-1}t/s$ y
por tanto $\tau=k/s$, con $k=(1-\omega)t/3\in \mathbb Z[\omega]$.
El determinante de los dos vectores $(s,k)$ en la base
$(1,\omega)$ es $n/3=2$. Así forman una base positiva de un
subretículo de índice dos. Hay tres subretículos de ese índice,
las preimágenes de las tres rectas módulo dos. La multiplicación
por $\omega$ los permuta cíclicamente y conserva el cociente
$k/s$. También conserva las congruencias $s\equiv1+2\omega$
módulo 3 y $k\equiv-1$ módulo $1-\omega$. En un mismo
subretículo dos bases positivas se relacionan por una matriz
entera de determinante uno. En la matriz que actúa por fracción
lineal sobre $k/s$, la entrada inferior izquierda es múltiplo
de tres. En efecto, $s$ se anula módulo $1-\omega$ y $k$ tiene
clase no nula. Por tanto todas las razones de igualdad son
equivalentes a $\tau_0$ en $\Gamma_0(3)$, y todas se dan
en $x=1/2$. En la carta local, los tres mapas mínimos por sitio
son los de la [suma explícita](nonabelian-mirror-quartic-periods.md).

## La integral y el núcleo de los términos F

**`heuristic`.** Al escalar las áreas por un parámetro positivo
$L$ que incluye la normalización de $\alpha'$, cada mapa lleva
$e^{-L(E_s+E_a+E_3)}$. El determinante cuántico bosónico, las
potencias de gauge y las de momento H son comunes a los tres
mapas mínimos del mismo sitio. El determinante es finito y
distinto de cero en el punto medio. Los cuatro giros de cada
plano dejan sin modo constante a las fluctuaciones y las
matrices de períodos allí son invertibles. Los cociclos de
momentos se mantienen fijos en la cubierta, donde el Wilson
se incorpora por la fase de hoja ya calculada. El intercambio
de los dos primeros tori y las otras orientaciones conjugadas
de las reflexiones dan las mismas fases para los vértices
proyectados. El peso total en el punto medio es distinto de cero.

Hay una separación uniforme de acción fuera de un entorno del
punto medio. En compactos de la carta compleja la energía
controla una forma positiva en las diferencias de la red. Solo
un conjunto finito de mapas está bajo cualquier corte de energía.
En $x=0$ la parte real de $U$ crece como $|\log x|$. Se puede
escribir la energía simétrica como
$$E_s=\frac{\sqrt3}{2\operatorname{Re}U}
 \left(|w-i\operatorname{Im}(U)p|^2+(\operatorname{Re}U)^2|p|^2\right).$$
Como $p$ tiene clase no trivial, la acción crece al menos
logarítmicamente. En $x=1$ se usa $1/U$ y el período $q$, que
también tiene clase no trivial. En esas dos regiones la suma
gaussiana de los períodos restantes puede crecer a lo sumo
como una potencia del logaritmo, y los prefactores cuánticos
tienen singularidades algebraicas o logarítmicas. A área grande
la inclusión de ambas regiones no cambia el término dominante.

En $x=\infty$, la razón de períodos llega a un punto interior
del semiplano de $\tau$. Su monodromía es finita y no hay un
mapa de acción mínima en ese punto. Para controlar la integral
allí, el factor bosónico no excitado cae como $|x|^{-2/3}$.
Al invertir $x$ se fusionan dos giros de un tercio en los tres
planos. Cada campo bosónico tiene peso conforme $1/9$ por
plano y el giro de dos tercios tiene el mismo peso. El factor
de inversión y el del producto de operadores dan esa caída.
El determinante antisimétrico es proporcional a
$[x(1-x)]^{-1/2}$. Se obtiene derivando los dos períodos y
eliminando la integral con un polo en $z=x$ mediante la
derivada total de $z(z-1)$ por la forma holomorfa de base.
La traza de la ecuación diferencial es
$-\tfrac12(1/x+1/(x-1))$. Las dos columnas son de orden
$|x|^{-2/3}$ y $|x|^{-1/3}$, respectivamente, como se ve en
los exponentes hipergeométricos en infinito. De aquí
$a=O(|x|^{2/3})$, $b=O(|x|^{1/3})$ y $c=O(|x|^{1/3})$ para
diferencias fijas. Los osciladores dan a lo sumo $|x|^{5/3}$.

Los productos de momentos de gauge de $C_2$ con $P_1,P'$ son
$0,-2/3$. Los productos de momento H son $-1/3$ en ambos
casos. Los límites de los osciladores aportan potencias
holomorfas $-2/3$ en $x,1-x$ y antiholomorfas $-1/3$
en $\bar x,1-\bar x$. Con todo ello la densidad es
$O(|x|^{-7/3})$ en infinito, multiplicada por la suma gaussiana
de los mapas. Es integrable en dos dimensiones y queda separada
en acción del punto medio. Para los pesos de torsión y la
factorización se usan las convenciones del correlador de
cuatro giros. [Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6) ·
[Choi y Kobayashi, arXiv:0711.4894, §§4–5](https://arxiv.org/abs/0711.4894).

En el punto medio $U=1$, $U'\ne0$ y el exceso de acción es
$\kappa|x-1/2|^2$ a segundo orden, con
$\kappa=\sqrt3 |U'(1/2)|^2/12>0$ en los mapas mínimos.
Tras quitar la normalización común de los estados, la integral
tiene un término principal $e^{-L\sqrt3/3}/L$ multiplicado
por el peso de los tres mapas, el prefactor cuántico local y
$\pi/\kappa$. Su coeficiente es distinto de cero.

La corrección al núcleo cúbico exacto entra con coste cúbico
de al menos $\sqrt3/3$ en los dos primeros planos. Sobre los
sabores comunes de $A_1$, las clases simétricas siguen siendo
$(1,2)$ para ambas diferencias, por lo que $|n|\geq3$ para
todos los mapas. Con la integración, esos términos cuestan
al menos $5\sqrt3/12$, por encima del testigo $\sqrt3/3$.
Se conserva así el término de contacto en el núcleo cúbico.

En este régimen el Hessiano primitivo tiene una entrada de
orden cuadrático en los seis VEV para $P_1P'$. El otro
cuártico permitido usa $A_2C_1$ y la elección de su fase
relativa puede evitar una cancelación. Las ecuaciones cúbicas
y las normas de los VEV todavía permiten esa fase. La entrada
$P_0P'$ empieza al menos en orden cúbico de VEV, así que la
combinación ligera primitiva tiende a $P_0$ al acercarse al
orbifold en esta dirección. Las orientaciones de las patas
de 1/3 y 1/2 y su Yukawa proyectado quedan por calcular.
[Bloques de masa](nonabelian-mirror-mass-blocks.md).

# Orden 6: el perfil de calibre no puede ser invisible a las dos patas de orden tres

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** identidad de CFT a árbol para alinear los rótulos;
cargas y desigualdad exactas para la fuente de campos ligeros;
solución explícita en un modelo efectivo rígido de intervalo.
No es una solución del tadpole de cuerda ni una derivación de 4D.

El [test de la fuente impar](MIXED-SIX-A24-PHI6-ELLIPTIC-ODD-FI.md)
mostró que el reajuste 4D no se puede trasladar sin cambios
a la dirección grande en la aproximación de campos ligeros.
Aquí resolvemos dos preguntas: si las patas localizadas del
Yukawa pertenecen a la misma clase para el modo que mide
esa fuente, y si un perfil que la compense podría dejar
totalmente intactas las dos versiones de la pata propagante.

## 1. Los orígenes del momento impar coinciden en el canal marcado

Se introduce el vértice de momento puro \(V_a\), con \(a=n_+/3\),
en la amplitud no nula \(PQA\) del fondo sin FI. Fijamos
\(P\) en cero, \(A\) en infinito y \(Q\) en uno. \(Q\)
es neutro y sin oscilación en el plano del radio.
Además \(g^{-2}\) actúa trivialmente sobre \(V_a\),
incluido el levantamiento, por el
[OPE al vacío de \(V_a,V_{-a}\)](MIXED-SIX-A24-PHI6-ELLIPTIC-CONTINUUM.md).
Por tanto no hay monodromía de ese vértice al cruzar el
corte del campo \(Q\); en el plano del radio, \(Q\) lleva
la identidad de osciladores y conmuta con \(L_0^\parallel\).

Sea \(h_a=p_{a,L}^2/2\) el peso de \(V_a\) y análogamente
\(\bar h_a\). El conmutador de \(L_0^\parallel\) con \(V_a(z)\)
es \((z\partial_z+h_a)V_a(z)\): el vértice sólo tiene
osciladores y momento en este plano. Las dos patas
reflejadas son vacíos del plano y tienen los mismos
pesos. Así la dependencia en la posición de \(V_a\)
en este correlador es sólo
\(z^{-h_a}\bar z^{-\bar h_a}\), con la rama local
apropiada. El argumento usa el álgebra de osciladores,
no un desacoplo del pegado de retículos: éste sólo
puede entrar en el coeficiente constante.

Al acercar \(V_a\) a una u otra pata reflejada, la
expansión del mismo coeficiente da el operador de
modo cero \(U_a\) sobre el vacío respectivo, con la
conjugación usual entre entrada y salida. Los
factores universales de osciladores son iguales
porque ambas reflexiones en el plano son la misma.
Al tomar el coseno hermítico la conjugación no
altera su signo. Al ser no nulo el tres puntos
\(PQA\), sus dos patas localizadas tienen el mismo
signo para la sonda. Vale para las órbitas proyectadas
porque la clase no varía al recorrerlas. Esto alinea
los orígenes relativos de las tablas de \(k=1,3\):
el signo \(+\) se refiere al del par marcado en
los dos sectores. No determina una coordenada
absoluta en una cubierta geométrica.

## 2. Una combinación de cargas que detecta el perfil

Escribimos \(D\) para la fuente impar vectorial en
unidades de traza de la nota anterior, y
\(\langle q,D\rangle\) para su contracción con
la carga en la métrica de las corrientes fijas.
En esa métrica, a un vector del código
\((q_{0:16},q_{17})\) le corresponde
\(\operatorname{chargevec}(q_{0:16})+q_{17}b/12\);
el último dato del código es \(6q_b\) y \(b^2=2\).
Llamamos \(Q_+\) y \(Q_-\) a las patas de cargas
\(q_b=2/3,-4/3\), respectivamente.

Con los orígenes alineados, la parte localizada
de la fuente (incluidos los seis valores esperados)
satisface
\[
  \langle Q_+,D_{\mathrm{loc}}\rangle=172/9,\qquad
  \langle Q_-,D_{\mathrm{loc}}\rangle=40/9.
\]
En vez de acotar cada dirección por separado, usamos
\(W=7Q_+-4Q_-\). Para las 64 contribuciones posibles
de volumen, los valores de \(\langle W,q\rangle\)
y sus multiplicidades son

| Valor | \(0\) | \(-1\) | \(-2\) | \(-3\) | \(-4\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Multiplicidad | 24 | 30 | 2 | 6 | 2 |

La misma cota de paridad y proyección que en el
[censo impar](MIXED-SIX-A24-PHI6-ELLIPTIC-ODD-FI.md)
da \(|\langle W,D_{\mathrm{vol}}\rangle|\le60\),
sin tener que elegir las paridades.
Pero \(\langle W,D_{\mathrm{loc}}\rangle=116\).
Luego \(7\langle Q_+,D\rangle-4\langle Q_-,D\rangle\ge56\).
Al menos una de las dos contracciones tiene módulo
no menor que \(56/11\) en estas unidades. En particular
no se puede elegir un perfil que compense la fuente
y al que **ambas** patas de orden tres sean neutras,
en la misma aproximación de trazas ligeras.
La desigualdad no identifica cuál es la afectada;
en particular *no* declara afectada necesariamente
la pata \(Q_-\) del Yukawa que queda sin masa tras FI.

## 3. De los armónicos blandos a un control de intervalo

La comparación de las clases no se limita al primer coseno.
En los sectores de volumen, sea \(T=U_a\) el traslado de
momento, \(\mathscr R=\widehat g^3\) la reflexión, y
normalicemos la fase del vértice de forma que
\(\mathscr R T\mathscr R^{-1}=T^{-1}\). Se puede hacer
porque la recta es nula y el producto de las dos fases
de reflexión es uno. El coseno de índice \(m\) devuelve
el momento en el lazo reflejado si \(p=p_0+ma/2\).
Trasladar por \(T^n\) identifica \(m\) con \(m+2n\):
\[
 T^{-n}(T^{m+2n}\mathscr R)T^{n}=T^m\mathscr R .
\]
Esto identifica tanto la capa afín como la firma aun
sin conocer su signo. En la materia localizada
\(U_{ma}\) da el signo de su clase elevado a \(m\).
Para todo \(m\) fijo, al hacer grande \(R\), el
momento externo y la diferencia entre masas de
los modos del lazo tienden a cero. La parte de
traza ligera queda por tanto separada en una
firma par y otra impar, salvo correcciones de
momento. Con el modo integrado cancelado, en
cada armónico fijo la pauta es la diferencia
entre dos fuentes de borde. Esto no controla
uniformemente armónicos de orden \(R\) ni los
términos de cuerda que darían la forma fina
de cada fuente.

Como control, reemplazamos esa pauta por dos fuentes
opuestas en los extremos \(0,L\) y omitimos masa de
borde, mezcla de campos, términos con derivadas de
la fuente y gravedad. En una teoría rígida abeliana,
el término D local puede cancelarse con \(\partial_y\Sigma\),
donde \(\Sigma\) es el escalar impar del multiplete
vectorial. El perfil de pared fina es constante
en el interior y salta en los extremos; sus dos
saltos son opuestos y la condición integrada
se cumple. Esto construye una solución de la
ecuación D de **este modelo efectivo**, no de
todos los campos de cuerda. Para el vínculo con
el modo cero y el control por límites de pared fina
véase [Groot Nibbelink, Nilles y Olechowski, arXiv:hep-th/0205012](https://arxiv.org/abs/hep-th/0205012),
§5.

Para una hipermultipleta de carga \(q\), ponemos
\(\mu=g_5\langle q,\Sigma\rangle\) con signo.
Su componente par tiene problema de Sturm–Liouville
\(-f''+\mu^2 f=M^2 f\) y
\((\partial_y-\mu)f=0\) en los dos extremos.
El modo cero es proporcional a \(e^{\mu y}\) y
en el extremo \(y=0\) su valor al cuadrado es
\[
   \frac{2\mu}{e^{2\mu L}-1}.
\]
Para \(\mu<0\), se concentra en este extremo y
el valor tiende a \(2|\mu|\); con \(\mu>0\) se
concentra en el otro y aquí cae exponencialmente.
Con \(\mu=0\) se recupera \(1/L\). Los excitados
satisfacen \(k_j=j\pi/L\), \(M_j^2=\mu^2+k_j^2\),
y su valor al cuadrado en la primera pared es
\(2k_j^2/[L(k_j^2+\mu^2)]\).
En el límite continuo hay un umbral \(|\mu|\) y
una densidad de solapamiento proporcional a
\(k^2/(k^2+\mu^2)\), **si** se acopla localmente
a esa pared. El continuo de árbol sin perfil
no se puede trasladar sin más al reajustado.
Si el acoplamiento local mismo cambia con \(\Sigma\),
estas fórmulas sólo dan el cambio de la onda, no
el del vértice de cuerda.

Quedan por decidir la fuente de cuerda completa,
la contracción \(\mu\) de la pata ligera y otras
ecuaciones del vacío. Que un perfil modifique
el umbral no impide en sí la existencia de
una quinta dirección ni selecciona 4D.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_profile.py](../../tests/test_mixed_six_a24_phi6_elliptic_profile.py).

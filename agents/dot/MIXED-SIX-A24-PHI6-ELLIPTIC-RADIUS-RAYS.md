# Dos límites del mismo locus: con torre gravitatoria y con brecha uniforme

**14 de diciembre de 2026 UTC. Estado:** argumento exacto de red,
con los datos de la forma y la integralidad comprobados en código.
El resultado se refiere al sector gravitatorio untorcido de la
Cartan elíptica A24 de orden seis, con las tres patas marcadas
\(P,Q,A\) sin masa. No es una afirmación sobre todo el espectro,
el vacío ni la distancia en el cociente por dualidades.

## 1. Qué direcciones permiten una torre fija

El [locus de las tres patas ligeras](MIXED-SIX-A24-PHI6-ELLIPTIC-LIGHT-RADII.md)
se mueve en \(W=\langle a_0,b_0,b_1\rangle\), con la forma de Narain
\(\operatorname{diag}(6,-4,-6)\). El giro es \(-1\) en \(W\).
Una geodésica de la cubierta se obtiene al mezclar \(a_0\) con una
dirección derecha fija, y al enviar la rapidez del boost a infinito.
Una de sus dos rectas nulas se contrae y la otra se expande.
Todo \(W^\perp\) queda fijo. Los tres momentos marcados son
ortogonales a \(W\), así que conservan las masas durante el recorrido.

Un momento gravitatorio fijo y no nulo puede hacerse arbitrariamente
ligero a lo largo de ese boost sólo si pertenece a la recta contraída:
el componente expandido diverge y cualquier componente transversal
fijo tendría norma euclidiana positiva. La recta debe por tanto ser
racional en \(\Gamma\). A la inversa, toda recta nula racional de \(W\)
contiene un vector integral no nulo; al multiplicarlo por tres, se
anula el carácter de \(g^2\), de orden divisor de tres. La suma del
vértice de espín dos y su imagen por \(g\) da una torre proyectada,
por el mismo [argumento del radio conocido](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS.md).
Ese argumento no fija el primer momento que sobrevive sin el factor tres.

En coordenadas \((x,y,z)\) de \(W\), la condición nula es
\(3(x-z)(x+z)=2y^2\). Sus rectas racionales están dadas por
\[
  (x:y:z)=(2u^2+3v^2:6uv:2u^2-3v^2),
  \qquad (u:v)\in\mathbb P^1(\mathbb Q).
\]
Para \(x\ne z\), se recupera \(u/v=y/(x-z)\);
la recta excepcional \(x=z,\ y=0\) corresponde a \(v=0\).
Así se obtienen todos los extremos racionales en la cubierta, no
un recuento de cúspides inequivalentes bajo dualidades.

## 2. Un boost ilimitado que no produce ningún gravitón de momento ligero

Elijamos ahora el boost en el plano \(\langle a_0,b_0\rangle\),
dejando \(b_1\) quieto. Sus dos rectas nulas son irracionales.
En efecto, para \(z=0\), la condición sería \(3x^2=2y^2\):
al limpiar denominadores, reducir módulo cuatro obliga a que
\(x,y\) sean pares. Por descenso no hay solución racional no nula.
Esto por sí solo excluiría una torre de cargas fijas, pero no una
sucesión de cargas distintas a medida que crece el boost.

Para excluir también esa posibilidad, sea \(p\ne0\) un momento integral
nulo, e \(E(p)=\|p_L\|^2+\|p_R\|^2\) en el punto actual:

1. Si \(p\notin W\), su proyección congelada en \(W^\perp\) ya
   cuesta al menos \(1/12\) en \(E\), por la cota de la nota anterior.
2. Si \(p\in W\), el descenso obliga a que \(z\ne0\).
   La base \(b_1\) es integral, tiene norma de Narain \(-6\) y sigue
   siendo puramente derecha. Por tanto \(H(p,b_1)=-6z\) es un entero
   no nulo y sólo ese componente aporta \(6z^2\ge 1/6\) a \(E\).

En toda la geodésica, incluyendo ambos sentidos, resulta
\[
  \frac{\alpha' M^2}{4}=\frac{E(p)}4\ \ge\ \frac1{48}
\]
para los modos gravitatorios de momento no nulo; \(\alpha'\) fija
la unidad de escala de cuerda. La proyección orbifold sólo puede
eliminar modos y no debilita la cota. La desigualdad es uniforme,
no una afirmación de que el umbral sea óptimo. La geodésica tiene
rapidez ilimitada en la cubierta de Narain; no se ha calculado
su imagen en el cociente físico. En particular, el resultado no
supone ni implica una excepción a expectativas de distancia física.

**Reproducción:** test exacto
[de radios del locus elíptico](../../tests/test_mixed_six_a24_phi6_elliptic_light_radii.py).

**Continuación:** el [retorno de Pell](MIXED-SIX-A24-PHI6-ELLIPTIC-PELL.md)
identifica esta última geodésica en el cociente, primero en la red
padre y después con el levantamiento del giro de orden seis.

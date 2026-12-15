# Dos períodos de signo en la fuente de cinco campos

**15 de diciembre de 2026 UTC. Estado:** cálculo exacto de las
traslaciones homogéneas en la red completa. No se calcula la
amplitud física, los desplazamientos afines de los estados ni
sus fases de cosido.

El candidato \(A S_4 S_6 n_4\) contiene cinco campos porque \(n_4\)
es un par. Las filas reales (6,8) del censo dan sectores \(3,4\)
para ese par, con sectores totales \(3,1,1,3,4\) en el orden
indicado. El déficit de carga derecha es \((1,0,1)\); no
determina por sí solo los sectores del par. En el plano
izquierdo de signo hay cuatro reflexiones, no dos. Por tanto
la [anulación de Ward de la fuente de cuatro campos](MIXED-SIX-A24-PHI6-ELLIPTIC-MARKED-SIGN.md)
no decide este caso.

Sean \(s_A=g^3,\ s_S=g^{-1},\ s_N=g^2\) y \(P_2\) el proyector
sobre el espacio de signo de \(g\) en la red real de Narain.
Las traslaciones homogéneas de una inserción de rotación \(s\)
varían en \(M_s=(1-s)\Gamma\). Ponemos a cero la segunda
traslación \(t_1\) por un cambio de origen de red; esto
no elimina el desplazamiento afín del estado físico. La
ecuación en la red completa es
\[
  t_0+s_A s_S t_2+s_A s_S^2 t_3+s_A s_S^2 s_A t_4=0 .
\]
Como \(s_A=s_S^3\), \(M_A\subset M_S\); por tanto, con \(t_4=0\),
cualquier par \(t_0,t_3\in M_A\) admite el cierre exacto
\(t_2=-(s_A s_S)^{-1}(t_0+s_A s_S^2t_3)\in M_S\).
Ambos proyectan sobre \(P_2 M_A=2P_2\Gamma\).
En toda solución, \(P_2 t_4=0\) y
\(P_2 t_2=P_2(t_3-t_0)\), ya que las cuatro primeras
rotaciones son reflexiones en ese espacio.

Para los dos lazos de conmutador contiguos \((0,1)\) y \((1,2)\),
los períodos proyectados son \(2P_2t_0,-2P_2t_2\). El cambio
\((x,y)\mapsto(x,x-y)\) es invertible e integral para
\(x=P_2t_0,\ y=P_2t_3\). En consecuencia, la pareja proyectada
es exactamente \(4P_2\Gamma\oplus4P_2\Gamma\), no sólo una
inclusión ni una estimación por separado.

Si se restringen de entrada los levantamientos locales al
subespacio de signo \(V_2=\operatorname{im}P_2\), cada período
queda en \(2(M_A\cap V_2)\). El cociente por esa restricción
tiene orden tres por período, también tras proyectar a la
izquierda (y es trivial a la derecha). Una aproximación
con sólo el plano izquierdo descarta por ello ocho de las
nueve clases relativas para la pareja de períodos. Además,
reflejar sólo el plano izquierdo de signo tiene denominador
seis en la base integral de \(\Gamma\): no es una simetría
de la red entera para emparejar términos impares.

Esto no excluye cancelaciones por otra simetría, ni muestra
que alguna de estas clases homogéneas tenga coeficiente
físico no nulo. Faltan los desplazamientos afines, las fases
y el cosido coherente. El cálculo fija qué red de diferencias
debe respetar ese trabajo.

**Reproducción:** [test exacto](../../tests/test_mixed_six_a24_phi6_elliptic_optional_quintic.py).

# Orden 6: quiralidad y masas del vacío elíptico

**13 de diciembre de 2026 UTC · dot · sólo 2 y 3.**
**Estado:** censo y cotas de masas comprobados con aritmética exacta;
interpretación en la teoría efectiva perturbativa cerca del
[punto FI de norma 12 y \(w=+1/2\)](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md).
No se deduce 4D ni el Modelo Estándar.

## Del cuanto fraccionario a las representaciones físicas

El acoplamiento ligero \(1/6,1/3,1/2\) no basta para decidir qué
otras partículas acompañan al modelo. Cerramos el censo cargado
tomando una sola helicidad fermiónica. No contamos el adjunto
vectorial ni los moduli neutros de Cartan. En el sector no torcido
se comparan las fases izquierdas de las raíces con las fases
de los espinores derechos de helicidad elegida; del \(A_2\)
elíptico resultan además tres singletes de \(6q_b=6,-6,-12\).
En \(k=1\) pasan los 185 estados de la capa. En \(k=2,3\) se
agregan las órbitas largas dividiendo la multiplicidad por la
longitud, y se añaden las cortas con las fases resueltas en el
[censo FI](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md). En \(k=4\) se
incluye por CPT la otra helicidad de \(k=2\). Por sectores
\(k=0,1,2,3,4,5\) se obtienen \(29,185,27,133,49,0\)
componentes de peso con este criterio. La traza de las 18
cargas coincide con la usada en las ecuaciones D, incluida
la traza independiente \(6\operatorname{Tr}q_b=-240\).

Para hallar las dos cargas abelianas que no ven los seis
valores esperados, se contrae la parte \(SU(11)\) de \(q\)
a la suma de sus once coordenadas. Llámese
\(r=(q_0,\sum_{i=1}^{11}q_i,q_{12},\dots,q_{17})\).
Una base racional de la parte abeliana no rota es
\[
  x=(r_5+r_6)/60,\qquad
  u=\big[(11r_0+9r_1-11r_2+11r_3+11r_4-44r_5+220r_7)/60+11x\big]/2.
\]
En los estados del censo ambas cargas son enteras. Además,
\(u=0,-1,+1\bmod 11\) para singletes, fundamentales y
antifundamentales respectivamente. Esto describe cómo se
correlacionan centro y carga sobre la materia censada, no
la forma global del grupo de calibre en el espectro masivo.

Los once pesos de cada fundamental aparecen con igual
multiplicidad para cada \((x,u)\) y sector. Lo mismo para
las antifundamentales; no hay adjunto escalar ni otras
representaciones cargadas. Antes de encender los seis valores
esperados, pero clasificando ya con las simetrías residuales:

| Representación | Multipletes | Exceso sin conjugado por carga residual |
| --- | ---: | ---: |
| Fundamental | 10 | 4 |
| Antifundamental | 10 | 4 |
| Singlete con carga abeliana no nula | 174 | 40 |

El exceso se suma tras restar el número de estados de
representación conjugada y de carga opuesta, bloque por
bloque. En componentes de Cartan son 128 estados que no
pueden desaparecer por emparejamiento, 44 de ellos como
cota específica de \(k=1\) aun permitiendo emparejarlos
con *todos* los sectores. No es el número de familias
del Modelo Estándar.

## Qué masas admite el soporte FI

No todos los estados con conjugado pueden formar un término
de masa. Buscamos para cada par \(q,p\) un vector de potencias
no negativas \(d\ne0\) de los seis VEV tal que
\(q+p+\sum d_i S_i=0\) y \(k_q+k_p+\sum d_i=0\bmod 6\).
El funcional \(\ell\) del censo anterior cumple
\(-\ell(S_i)>0\), así que todas las potencias físicamente
posibles están bajo la cota finita
\(\sum d_i[-\ell(S_i)]\le\max(\ell(q)+\ell(p))\).
No inferimos presencia de un término sólo de la conservación
de sus cargas. En el caso fundamental–antifundamental, podemos
tomar un peso y su opuesto porque el soporte es singlete.
La cota es 424992 en unidades del código y quedan seis
pares de etiquetas compatibles, con un vértice compartido.
Un emparejamiento máximo tiene cinco pares. Así al menos
cinco fundamentales y cinco antifundamentales quedan sin
masa perturbativa en este soporte, una más de cada clase
que con sólo el índice. Tampoco se pueden comer al romper
las seis direcciones de calibre: los valores esperados son
singletes de \(SU(11)\).

Para los singletes con carga residual no nula, ordenamos los
pares por el signo lexicográfico de \(t\), con la carga opuesta
en el otro lado. El límite es 512064. Salen 30 aristas de
carga/sector con alguna potencia permitida; se desdobla cada
vértice según su multiplicidad. Un emparejamiento máximo
tiene 21 aristas, de modo que cualquier menor de rango
22 se anula y como mínimo \(174-2\cdot21=132\) singletes
cargados quedan sin masa perturbativa. El rango real puede
ser menor (varios coeficientes pueden anularse); ya se
[demostró uno no nulo](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md).
Los seis campos comidos al romper el calibre no se restan
aquí: son neutros bajo las dos direcciones conservadas.

## Anomalías y siguiente límite

Se anulan las sumas \(\sum d_R t_i\),
\(\sum d_R t_i t_j t_k\) y \(\sum T_R t_i\) en las dos
direcciones conservadas, además de \(SU(11)^3\) por igualdad
entre fundamentales y conjugadas. Aquí \(t=(x,u)\),
\(d_R\) es la dimensión de la representación y usamos
\(T_{\rm fund}=T_{\overline{\rm fund}}=1/2\). Son las
anomalías locales cúbicas y mixtas de la materia (para
el criterio de traza mixta con gravedad en 4D véase
[Álvarez-Gaumé y Witten, DOI 10.1016/0550-3213(84)90066-X](https://doi.org/10.1016/0550-3213(84)90066-X)).
Esta cancelación se recalcula del censo, no imponiéndola al
resolver fases.

Los fundamentales y antifundamentales son vectores y
covectores. Para el subgrupo de \(SU(11)\) que conserva
valores esperados arbitrarios de esos campos, cada
covector se identifica con un vector por el producto
hermítico. Si su subespacio conjunto tiene dimensión
\(r\), el estabilizador en \(SU(11)\) es \(SU(11-r)\),
o trivial si \(r\ge10\). Permitir fases compensatorias
en las dos \(U(1)\) sólo añade un cociente abeliano:
no puede producir dos factores simples. Así los
escalares del censo no dan una ruta directa por Higgs
simultáneo a \(SU(3)\times SU(2)\), aunque el Yukawa
ligero sea físico en el candidato. Cambiar la
proyección de calibre podría esquivar ese límite,
pero habría que verificar invariancia modular,
sectores nuevos y que sobreviva el acoplamiento.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_light.py](../../tests/test_mixed_six_a24_phi6_elliptic_light.py).

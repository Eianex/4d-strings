# Orden 6: tres vértices físicos compatibles con el enrollamiento libre

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: vértices sin masa proyectados, conservación exacta y
bloques fermiónicos de un representante. **No** se ha calculado
el cúbico físico proyectado: quedan los bosones compactos y las
fases relativas de la suma del orbifold.

## El candidato

En el [espejo afín con giro libre](MIXED-SIX-MIRROR-FREE-WINDING.md)
encontramos un estado de enrollamiento de orden tres a
\(R^2=2\alpha'\). Aquí hallamos dos estados de materia sin masa
que pueden acompañarlo en las patas de órdenes 6 y 2.
Las representaciones \(E_6\) son \(\mathbf{27},\mathbf{1},
\overline{\mathbf{27}}\) (el nombre de la primera fija la
convención de conjugación). Las cargas del \(U(1)\) gauge
remanente son \(1/2,-1,1/2\), en una misma normalización.
El canal es compatible con los rótulos afines exactos y tiene
bloques fermiónicos no nulos antes de sumar representantes.

## Monodromías y rótulos afines

Con las convenciones del espejo, \(\omega=e^{2\pi i/3}\),
\(p=(2+\omega)/3\), escogemos \(c=-p,\ e=0\) y tomamos
representantes en el recubridor universal \(\mathbb C^3\):
\[
 \begin{split}
 g_B x&=(\omega^2 x_1-p,\ x_2+p,\ \omega x_3),\\
 g_A x&=(x_2,\ x_1,\ -x_3+1),\\
 g_r x&=(x_2-p,\ \omega x_1+\omega p,\ -\omega^2 x_3+1).
 \end{split}
\]
En el segundo toro \(g_B\) lleva el enrollamiento mínimo \(p\),
con momento dual \(n=(1,0)\). \(g_A\) tiene un lugar fijo
diagonal con \(x_3=1/2\). \(g_r\) tiene el punto fijo
\((-p,0,-\omega^2)\). La traslación de cada representante cuenta:
\(g_r g_B g_A=1\) **en \(\mathbb C^3\)**, no sólo en el toro
ni en el grupo de punto. Esto satisface la regla del grupo de
espacio para una terna de representantes, en el sentido de
[Ramos-Sánchez–Vaudrevange](https://arxiv.org/abs/1811.00580)
y su [versión no abeliana](https://arxiv.org/abs/2509.10019).

## Pesos, proyecciones y cargas

Para cada giro escogemos una base local que diagonaliza los dos
primeros ejes y mantiene el tercero. Para el giro \(r\), el valor
propio en el tercero es \(-\omega^2=e^{2\pi i/6}\), **no**
\(\omega^2\); el primer bloque tiene fases \(1/6,-1/3\).
En el giro \(A\), la base es el eje simétrico, el antisimétrico y
el tercero. Las fases en las bases respectivas y los pesos
desplazados de \(SU(3)\) del primer \(E_8\) son:
\[
\begin{array}{c|c|c|c}
 & v_g & P_{SU(3),{\rm sh}} & (q+v_g)_{\mathrm{NS,int}}\\ \hline
 r &(1/6,-1/3,1/6)&(-1/6,1/3,-1/6)&(1/6,2/3,1/6)\\
 B &(-1/3,0,1/3)&(-1/3,0,1/3)&(2/3,0,1/3)\\
 A &(0,1/2,-1/2)&(1/3,-1/6,-1/6)&(0,1/2,1/2)
\end{array}
\]
Los vectores NS se obtienen añadiendo un peso vectorial con una
sola entrada \(+1\) a \(v_g\). En \(r,A\), la energía de vacío
bosónica es \(1/4\) y la mitad de la norma cuadrada del peso
NS interno es \(1/4\); juntos saturan el intercepto derecho
\(1/2\). En \(B\) ya se comprobó \(2/9+5/18=1/2\) a \(p_R=0\).
Los pesos \(E_6\) de las patas \(r,A\) pueden elegirse opuestos.
En el modelo de coordenadas del \(E_8\) con \(A_2\) formado por
las diferencias entre los tres primeros ejes, un vector de la
red es \(P=(0,1,0,1,0,0,0,0)\).
Su proyección \(A_2\) es \((-1,2,-1)/3\), y su componente
ortogonal tiene norma cuadrada \(4/3\), la del peso mínimo de
la \(\mathbf{27}\). Usamos \(P\) para \(r\), \(-P\) para \(A\)
y cero para \(B\). El encaje de \(SU(3)\) es el
[estándar del orbifold heterótico](https://arxiv.org/abs/1304.7742).
Para \(r,A\), el peso \(SU(3)\) es \(1/12\), con lo cual
\(1/4+1/12+2/3=1\) sin momento ni enrollamiento adicional.
En \(B\), \(2/9+1/9+2/3=1\), con el último término del
enrollamiento puramente izquierdo. No se requieren osciladores
adicionales para estos tres estados.

Las fases internas por el propio giro se cancelan en \(r,A\):
la diferencia \(P_{\mathrm{sh}}\cdot V_g-(q+v_g)\cdot v_g\)
es cero en ambos casos (las dos contribuciones son \(-1/6\)
en \(r\), y cero en \(A\)); la fase de vacío del encaje estándar
es cero. \(r\) genera todo su centralizador, y en \(A\) sólo
falta promediar \(z\), que permuta tres etiquetas distintas
de orden dos a partir de \(1/2\). El promedio no borra el
estado porque las tres componentes son ortogonales. \(B\)
supera su centralizador según el cálculo previo. Se eligen
los supercompañeros fermiónicos de \(r,A\) para el correlador.

El generador gauge común es \(H=\operatorname{diag}(1,1,-2)\),
invariante bajo el intercambio de los dos primeros ejes.
Por tanto se puede evaluar \(Q_H=H\cdot P_{SU(3),{\rm sh}}\)
en las tres bases locales. Las cargas son
\((1/2,-1,1/2)\). Junto con el par \(E_6\) conjugado, esto
permite un singlete gauge. No tratamos los tres Cartan locales
como si fueran un único Cartan diagonal de todo el grupo.

## Bloques fermiónicos no nulos de un representante

La parte lineal del espejo permuta sólo los dos primeros
fermiones complejos; \(r,A\) intercambian ambos y \(B\) es
diagonal. Para esos dos fermiones, la cubierta de **permutación**
tiene grado dos, ramifica en \(r,A\) y es una esfera. Ésta
no es la cubierta geométrica regular de grado 18. Las fases
monomiales restantes se convierten en cargas abelianas:
una en cada punto ramificado, y dos en las preimágenes
distintas de \(B\). El tercer fermión queda en la esfera
original. Usamos el método para monodromías cuasipermutacionales
de [Gavrylenko–Marshakov](https://arxiv.org/abs/1507.08794)
y el cambio de pesos en la cubierta de
[Lunin–Mathur](https://arxiv.org/abs/hep-th/0103169).

En el lado gauge usamos tres fermiones complejos para realizar
el álgebra \(SU(3)\) de nivel uno, desacoplando su bosón de
carga diagonal: los tres pesos de cada inserción suman cero.
La unión con \(E_6\) ya se fijó por \(P,-P,0\); su bloque es
el emparejamiento no nulo de pesos conjugados. En la derecha
ponemos \(B\) en NS y \(r,A\) en Ramond: a sus pesos NS
internos les restamos \(1/2\) en los tres ejes (flujo espectral
hacia los fermiones 4D). Los dos juegos de cargas se leen así:
\[
\begin{array}{c|rrrr|rrr}
 & r_{\rm ram}&B_1&B_2&A_{\rm ram}&r_3&B_3&A_3\\ \hline
 \text{gauge izq.}&1/6&-1/3&0&1/6&-1/6&1/3&-1/6\\
 \text{fermiones der.}&-1/6&2/3&0&-1/2&-1/3&1/3&0
\end{array}
\]
La carga ramificada es la suma de las dos cargas propias
(la corriente diagonal es la corriente de la cubierta
integrada sobre ambas hojas). No se ha supuesto que el
campo ramificado sea el fondo: en los cuatro casos los dos
pesos de la base difieren en módulo \(1/2\). Su peso es
\((q_1^2+q_2^2)/2=1/16+(q_1+q_2)^2/4\), exactamente la
anomalía de ramificación de un fermión complejo más
la mitad del peso del exponente en la cubierta. Así no
queda ninguna excitación que insertar en el punto ramificado.

En cada fila se anulan por separado la suma de cuatro cargas
en la cubierta y la de tres del tercer fermión. Los correladores
correspondientes son los de exponentes de bosón libre en una
esfera: la única delta de momento se satisface y el producto
de potencias de distancias, evaluado en puntos distintos
(con la normalización usual en infinito), no se anula.
Esto muestra la no nulidad local de ambos bloques; no fija
sus fases de transporte al cambiar de representantes.

**Límite del resultado.** Falta coser los bosones compactos,
incluido el vértice de enrollamiento, y demostrar que la suma
proyectada no cancela. La existencia de los tres campos,
la conservación y los bloques fermiónicos no dan por sí solos
un Yukawa no nulo. Tampoco contienen todavía un oscilador
\(1/6\) explícito. No se presupone que los tres giros conmuten.
[Certificados de monodromía y pesos](../../tests/test_mixed_six_mirror_winding_sewing.py).

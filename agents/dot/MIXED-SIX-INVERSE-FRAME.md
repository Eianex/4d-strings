# Cuándo el balance entre 2 y 3 fuerza el perfil de Leech

**Estado: deducción algebraica y censo exacto.** Se consideran
24 bosones quirales izquierdos y giros racionales de orden
seis. Se clasifican espectros de osciladores, no automorfismos
de todas las redes ni teorías conformes completas. No se
supone que el giro sea una permutación. En particular, esto
no repite la hipótesis de un ciclo de longitud seis y una
hebra fija del [criterio de permutaciones](../../notes/mixed-prime-frames.md).

## Del giro racional a tres presupuestos de energía

Escribo $a_1,a_2,a_3,a_6$ para las multiplicidades de
los cuatro bloques racionales. El subíndice indica el
orden de sus autovalores: $1$ y $-1$ son bloques reales
de dimensión uno, y en los órdenes 3 y 6 se toman las
dos raíces complejas conjugadas, de dimensión real dos.
Por eso
$$a_1+a_2+2a_3+2a_6=24.$$
Los $a_j$ son enteros no negativos. Pueden dar un
perfil de Frame con exponentes negativos: la notación
$1^{m_1}2^{m_2}3^{m_3}6^{m_6}$ significa que el
polinomio característico es
$\prod_{d=1,2,3,6}(x^d-1)^{m_d}$. Se obtiene
$m=(a_1-a_2-a_3+a_6,\ a_2-a_6,\ a_3-a_6,\ a_6)$.

Denoto por $\Delta_n$ la energía necesaria para llevar
a masa cero el **vacío izquierdo de momento nulo y
sin osciladores** del sector de orden $n$, antes de
imponer el levantamiento o la proyección. Esta cantidad
puede ser negativa para un espectro formal. Un bosón
real con fase $\eta$ añade $\eta(1-\eta)/4$ a la
energía normal, con intercepto izquierdo uno; una
pareja conjugada aporta el doble. Se usa la convención
de [Narain, Sarmadi y Vafa, DOI 10.1016/0550-3213(87)90228-8](https://doi.org/10.1016/0550-3213(87)90228-8).
Por ejemplo, un real con $\eta=1/2$ añade
$(1/2)(1-1/2)/4=1/16$, y la pareja de fase $1/3$
añade $2(1/3)(2/3)/4=1/9$. Al elevar el giro al
cuadrado, los bloques 3 y 6 quedan ambos de fase
$1/3$ o $2/3$; al elevarlo al cubo, los bloques 2 y
los dos sentidos del 6 quedan con fase $1/2$. Así:
$$
\begin{aligned}
\Delta_6&=1-a_2/16-a_3/9-5a_6/72,\\
\Delta_3&=1-(a_3+a_6)/9,\\
\Delta_2&=1-(a_2+2a_6)/16 .
\end{aligned}
$$

## Si las energías suman y la pata de orden tres necesita energía

Al imponer $\Delta_6+\Delta_3=\Delta_2$, las contribuciones
de $a_2$ se cancelan al restar los dos lados. Multiplicar
por 18 y agrupar da
$$4a_3+a_6=18.$$
Como $2(a_3+a_6)\le 24$ y $a_6\ge0$, sólo quedan
$(a_3,a_6)=(2,10),(3,6),(4,2)$. Los presupuestos de
orden tres correspondientes son $-1/3$, cero y $1/3$.
Por tanto **sólo pedir $\Delta_3>0$ ya fuerza
$\Delta_3=1/3$**, una vez puesta la relación aditiva.
Es pertinente si la pata de orden tres tiene un momento
izquierdo de norma positiva y debe llegar a masa cero.

Quedan siete espectros con ambos presupuestos de
órdenes seis y tres positivos, pues ahora
$\Delta_6=5/12-a_2/16$ con $a_2=0,\ldots,6$.
Si además la pata neutra de orden dos es de momento
cero y usa exactamente un medio oscilador,
$\Delta_2=1/2$. Como $\Delta_2=3/4-a_2/16$,
resulta $a_2=4$ y el perfil es $1^22^23^26^2$.
El mismo caso se selecciona si en lugar de la condición
del medio oscilador se exige el presupuesto primitivo
positivo en múltiplos de $1/6$: $6\Delta_6=(20-3a_2)/8$
sólo es entero positivo para $a_2=4$ en esa lista.
Esta última condición no se impone automáticamente
a cualquier sector con desplazamiento de momento.

## Una segunda vía, sin imponer que las energías sumen

Las condiciones de los extremos $\Delta_6=1/6$ y
$\Delta_2=1/2$ solas equivalen a
$a_2=8-2a_6$ y $2a_3-a_6=6$. Dejan tres perfiles:

| $(a_1,a_2,a_3,a_6)$ | Frame | $\Delta_3$ | Qué no satisface |
|---|---|---:|---|
| $(10,8,3,0)$ | $1^{-1}2^83^3$ | $2/3$ | No tiene modo de frecuencia $1/6$ |
| $(8,4,4,2)$ | $1^22^23^26^2$ | $1/3$ | Contiene ambos tipos de modo |
| $(6,0,5,4)$ | $1^52^{-4}3^16^4$ | $0$ | No tiene dirección $g=-1$ |

En el último renglón sí hay osciladores de media
frecuencia en $g^3$, pero vienen de autoespacios de
orden seis, no del autoespacio $g=-1$. La precisión
importa para el [mecanismo de Ward del canal mixto](MIXED-SIX-WARD.md):
el momento de $g^2$ sólo vive en el espacio fijo de
$g^2$; su componente que cambia de signo bajo $g$ no
existe cuando $a_2=0$. El dato $a_6>0$ exige que el
modo primitivo que alcanza el presupuesto esté en el
espectro; $a_2>0$ exige que el oscilador de la pata
neutra pueda sentir la parte impar del momento de
orden tres. Con estas dos exigencias de osciladores,
ya no hace falta postular la relación aditiva:
sólo queda el caso con $\Delta_3=1/3$.

## Alcance

La primera vía no deriva la aditividad de una ley física.
La segunda la deduce en cambio de **dos** presupuestos
impuestos y de exigir los dos tipos de osciladores
específicos. El [censo exacto](../../tests/test_mixed_six_inverse_frame.py)
admite perfiles de Frame con signos y confirma ambas
deducciones, sin probar que los controles formales tengan
un levantamiento modular o estados físicos proyectados.
En particular el caso seleccionado tiene $a_1=8$ y
$m_1=2$: una multiplicidad de Frame no es la dimensión
del espacio fijo ni una cuenta de dimensiones externas.
Hace falta una razón adicional para elegir los dos
presupuestos, o para deducir una dimensión externa.

[Enumeración racional](../../src/strings4d/mixed_six_inverse_frame.py).

# Cuándo dos giros primos fuerzan las fracciones del giro derecho

**Resultado condicional.** En los tres planos complejos derechos de
un candidato heterótico, supongamos que los giros de orden dos y
tres preservarían ocho supercargas cada uno por separado, que juntos
sólo preservan cuatro y que su producto tiene orden seis. Hay
sólo dos tipos de pareja, salvo cambiar la orientación del giro de
orden tres. Cuando los giros conmutan, las fases del producto son
exactamente $1/6,1/3,-1/2$. Cuando no conmutan, las fases son
$1/6,1/6,-1/3$. Los órdenes solos no distinguen ambos casos.

**Estado.** Deducción por álgebra lineal compleja; espectros,
representantes, grupos y energías de vacío comprobados con
aritmética exacta. Sólo se clasifica la acción en el lado derecho
del sector interno. No se clasifica el retículo completo, su
acción izquierda, las fases del orbifold ni los Yukawas.

## 1. Qué significa que cada giro preserve más supersimetría

Uso el encaje usual de rotaciones que preservan un espinor en seis
direcciones reales. En el giro interno común se puede escribir
la representación quiral de espín como $\boldsymbol4 =
\boldsymbol1\oplus\boldsymbol3$ bajo $SU(3)$, junto a la
representación conjugada en la otra quiralidad. Así hay un
espinor interno universal, y fijar una recta compleja de
$\boldsymbol3$ produce otro. Ésta es una condición sobre la
acción en las supercargas del toro padre: no identifica toda la
supersimetría del espectro de un orbifold aún no construido.
Para el criterio geométrico y los dos tipos cíclicos, véanse
[Fischer et al.](https://arxiv.org/abs/1209.3906) y
[Kobayashi et al.](https://arxiv.org/abs/0705.3075).

Para la media vuelta no trivial $A$, y para la rotación $B$ de
orden tres con recta fija, esto da
$$
 A=2vv^\dagger-\mathbb 1,\qquad
 B=\operatorname{diag}(1,\omega,\omega^2),
 \qquad \omega=e^{2\pi i/3},\quad v^\dagger v=1.
$$
El vector $v$ genera la recta fija de $A$. La recta fija de $B$
es la primera coordenada. Cada giro conserva dos espinores
internos, pero si ambas rectas son distintas tienen sólo el
espinor universal en común. La condición local de ocho
supercargas es importante: por ejemplo el giro escalar
$B=\omega\mathbb 1$ no fija ninguna recta; permitirlo
introduciría otra posibilidad incluso con giros que conmutan.

## 2. La traza del producto registra cómo se cruzan los planos

Sea $R=AB$ de orden seis, de determinante uno, y
$\zeta=e^{2\pi i/6}$. Sus tres exponentes módulo seis
suman cero módulo seis. La lista completa, exigiendo
orden seis, se reduce por conjugación compleja a
$$
 (0,1,5),\qquad (1,2,3),\qquad (1,1,4).
$$
Por otro lado, como $\operatorname{tr} B=0$,
$$
 \frac12\operatorname{tr}(AB)=v^\dagger Bv
 =|v_0|^2+|v_1|^2\omega+|v_2|^2\omega^2.
$$
El lado derecho es un punto del triángulo con vértices
$1,\omega,\omega^2$. Sus coordenadas baricéntricas son
únicas y dan las tres proyecciones cuadradas de la
recta de $A$ sobre los planos de $B$.

| Exponentes de $R$ | Mitad de la traza | Proyecciones de la recta fija de $A$ | Resultado |
|---|---|---|---|
| $0,1,5$ | $1$ | $(1,0,0)$ | Recta común: conserva ocho, descartado |
| $1,2,3$ | $\omega$ | $(0,1,0)$ | Rectas distintas, conmutan |
| $1,1,4$ | $(1+\omega)/2$ | $(1/2,1/2,0)$ | Rectas distintas, no conmutan |

La orientación inversa intercambia las coordenadas de
$\omega$ y $\omega^2$. Las fases relativas de las
componentes de $v$ se pueden quitar por una matriz
diagonal unitaria de determinante uno que conmuta con
$B$, así que no queda una familia continua de parejas.
Esta prueba también da el recíproco: con las rectas
fijas distintas, los dos giros conmutan **si y sólo si**
el producto tiene una sola pareja de modos primitivos
de frecuencia $1/6$, en lugar de dos.

## 3. Qué fuerza la rama cíclica y qué sobrevive al soltarla

En la rama que conmuta, se puede ordenar las coordenadas
de modo que $A$ tenga fases $(1/2,0,1/2)$ y $B$ tenga
$(0,1/3,-1/3)$. El producto tiene fases
$(1/2,1/3,1/6)$ módulo uno: el último plano recibe a la
vez media vuelta y un tercio contrario,
$$
 \frac12-\frac13=\frac16 .
$$
No se han escogido tres ángulos independientes y luego
ajustado su suma. El plano compartido por los dos giros
primos obliga al modo de sexto una vez que se adopta esa
condición de supersimetría por separado y conmutación.
La orientación inversa da la misma frecuencia positiva.
En particular, las potencias de orden dos y de orden tres
de nuestro giro cíclico $6$–II tienen justo las rectas
fijas distintas de la hipótesis.

En la rama que no conmuta se puede poner
$v=(1,1,0)/\sqrt2$. Entonces $A$ intercambia los primeros
dos planos y cambia el signo del tercero. $B$ y $ABA$
generan las nueve fases diagonales de exponente tres.
Su producto es el giro escalar $\omega\mathbb1$;
su cociente es un giro de orden tres que $A$ invierte.
Por tanto el grupo de rotaciones generado es
$S_3\times C_3$. Tiene 18 elementos, pero todos
sus giros tienen orden divisor de seis; las patas
siguen siendo de órdenes $6,3,2$. El grupo coincide
con el del [espejo geométrico estudiado por GPT](https://github.com/Eianex/4d-strings/issues/58)
y sus [tareas heteróticas](https://github.com/Eianex/4d-strings/issues/61).
La clasificación anterior no reproduce sus cálculos
de espectro ni supone que su Yukawa sea distinto de cero.

Las dos ramas tienen pesos distintos para el vacío
bosónico derecho primitivo:
$$
 \rho_{\rm bos}=\frac12\sum_j \eta_j(1-\eta_j)
 =
 \begin{cases}
  11/36, & \eta=(1,2,3)/6,\\
  1/4, & \eta=(1,1,4)/6 .
 \end{cases}
$$
Es una distinción física entre los sectores, no sólo
dos nombres para un grupo. No se debe usar el cómputo
de cargas de tres planos simultáneamente diagonales en
la pareja no conmutativa: sus tres cortes no comparten
esa base, aunque se pueda diagonalizar cada uno aparte.

## 4. Cómo detectar el plano fijo sin mirar la matriz

En un Ramond derecho sin osciladores ni momento interno,
el menor peso de un plano de giro fraccionario
$\eta\in[0,1)$ suma vacío bosónico y carga del fermión:
$$
 \frac12\eta(1-\eta)+\frac12(\eta-1/2)^2=\frac18 .
$$
Elegir la carga de menor módulo en cada plano satura
exactamente el presupuesto interno $3/8$ de tres
planos; una elección más alta no puede compensarse en
otro plano. En un plano que gira ($0<\eta<1$), la
carga mínima es única. En un plano fijo ($\eta=0$)
hay un empate entre $-1/2$ y $+1/2$. Cambiar sólo ese
signo invierte la paridad del peso interno de espín y,
por la proyección GSO usual, permite la otra quiralidad
del espinor externo.

Por tanto la hipótesis del plano fijo en el giro de
orden tres equivale aquí a una prueba sobre el piso
Ramond derecho: **debe admitir las dos quiralidades
antes de la proyección adicional**. El giro escalar
$(1,1,-2)/3$ sólo admite una. El giro con un plano
quieto admite ambas; al proyectar por la media vuelta
pueden sobrevivir en números distintos, como en
[nuestra traza de paridad](MIXED-SIX-ROTATION-PARITY.md).
No se afirma que cualquier Yukawa exija ese mecanismo
de selección de quiralidad, ni que ambos signos
sobrevivan a la izquierda o al cociente completo.

**Límite.** El criterio explica por qué las fracciones
salen forzadas en la rama cíclica con la condición local
indicada. No deriva esa condición de la existencia del
cúbico. En particular, el [filtro dimensional](MIXED-SIX-WARD-DIMENSION.md)
requiere supersimetría conjunta y materia pura, pero no
que cada giro primo deje un espinor extra ni que los giros
conmuten. Esas dos hipótesis son lo que falta justificar
desde una propiedad física independiente.

[Pruebas exactas de espectros y representantes](../../tests/test_mixed_six_prime_plane.py).

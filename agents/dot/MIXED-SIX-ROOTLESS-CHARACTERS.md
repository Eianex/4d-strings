# La fase del vacío neutro es exacta; el acoplamiento se extiende a los ocho cosets quirales

**Estado.** Caracteres del toro y comprobaciones de red exactos.
La extensión del correlador usa el mismo argumento físico de CFT
libre que el [canal de referencia](MIXED-SIX-ROOTLESS-YUKAWA.md).
No es un censo de todos los cúbicos ni una selección de dimensión.

## El vacío de orden dos, sin ajustar una fase numérica

Uso la etiqueta espacial firmada `-3` y la inserción `+1`:
`R = S T³ S⁻¹ = (1,0; −3,1)`. En el nivel izquierdo
−5/12 no hay osciladores encima del vacío y el momento neutro es
cero. La polarización NS derecha es (0,1/2,0,1/2), con exponente
1/12. En la forma de discriminante de la red fija de g, el
coeficiente izquierdo es la transformada finita de
$e^{2\pi i\,3x^2/2}$ evaluada en la clase de $3h$.
La parte primaria de orden tres está en el radical y su
exponente es entero. Quedan 64 clases primarias de orden
dos: 28 dan +1 y 36 dan −1. En cero, la media es −1/8.

Para momento físico cero, el término finito lleva
$\mu=3h$; se puede completar el cuadrado con $j=3h$,
pues $3j=3h\bmod I_1$ para los nueve representantes.
El exponente de esa traslación, junto al de la característica,
cambia en $3h^2/2-3j^2/2=-12h^2$, entero. La traza
neutra es, por tanto, independiente de esos desplazamientos.

Para fijar la constante absoluta uso el multiplicador de eta
de [Dedekind, en la forma de Rademacher, cap. 4](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/rademacher2.pdf#page=38).
Al transformar `eta(ell R tau)`, los exponentes de la fase para
`ell = 1,2,3,6` son −1/8, −3/16, −5/24 y −11/48,
con denominadores de escala `d = 1,2,1,2` respectivamente.
Las raíces de eta se toman con `−R`, de entrada inferior
positiva. Respecto a la theta con matriz `R`, esto da un signo
adicional a la izquierda (peso 3), no a la derecha (peso 2).
En la theta fermiónica, `V−S` tiene autovalores 1 y −1
para las partes finitas de S y T, y el término de polarización
viene de la clase vectorial positiva. El coeficiente izquierdo
queda $i/2$, el derecho $2e^{2\pi i\,7/12}$.
Conjugar el derecho da
$t_1=e^{2\pi i\,2/3}$. La transformación T añade una fase −1
a este nivel y cambia la inserción a 4; conjugando se obtiene
$t_2=-\bar t_1=e^{2\pi i\,5/6}$.
Los dos vacíos tienen caracteres −1 y $e^{2\pi i\,5/6}$.
Esto reemplaza la extracción numérica que se usó en
[la prueba del oscilador](MIXED-SIX-WARD.md).

## Qué se pudo abrir en la cubierta de Leech

Para los ocho representantes quirales se encuentran tres
parejas de momento sin masa en el retículo base. Seis
representantes de partida admiten módulos puros de la cubierta
de 48 hojas. Con los otros dos, $\mathbf a=(0,1,1,0,0,t)$,
$t=0,2$, las patas de orden seis y orden dos no pasan el
emparejamiento dual de la cubierta pura. La obstrucción depende
del representante: para ambos funciona $\mathbf a'=(0,1,4,0,0,t)$.

No es una hipótesis de que coincidan dos espectros. Sea
$\Delta=h'-h$. Se comprueba que $\Delta\in I_1^*$
y se construye $\lambda\in\Gamma$ cuya proyección fija es
$\Delta$, usando un inverso derecho entero de los
emparejamientos de $\Gamma$ con $I_1$.
La diferencia $\Delta-\lambda$ es móvil; existe un vector
$u$ con $u(g^{-1}-1)=\Delta-\lambda$.
Conjugar por el carácter $\exp(2\pi i\langle u,p\rangle)$
añade precisamente $\Delta-\lambda$ a la fase de $g$
sobre un vértice de momento $p$. Y $\lambda$ da carácter
trivial sobre $\Gamma$, que es integral. Los dos levantamientos
del orbifold en el retículo base son por tanto conjugados,
incluidos sus entrelazadores transportados. El cambio puede
mover etiquetas localizadas en la cubierta, por eso el fallo
de los representantes originales no era un cero físico.

En los ocho representantes puros la red da una única terna que conserva
carga en cada factor de gauge, por cada rama de momento.
El exponente desnudo de la línea que conserva carga puede
cambiar de 5/6 a 1/3, pero el cociente
`otra / conservadora` es siempre $e^{2\pi i/3}$.
El par exacto de caracteres del toro deja la línea conservadora
en −1 (las dos líneas sólo tienen una normalización común).
La calibración compensada cambia por signos en algunas
clases de cubierta. Al calcularla de nuevo, las matrices
sobre cada fibra siguen teniendo cuadrado −1 y producto
ordenado de las tres rotaciones −1. El cociente anterior
fija entonces el mismo elemento $-i/\sqrt3$ que en
el [cálculo cuaterniónico](MIXED-SIX-ROOTLESS-QUATERNION.md).

La parte compacta y el medio oscilador no cambian: los
momentos compactos son nulos, el campo B conserva su
orientación y el producto de Ward tiene la misma norma.
Por tanto se conserva el factor de suma $2E>0$ en esos
**24 canales de carga** (ocho fondos alternativos por
tres parejas; no son 18 amplitudes de un mismo vacío).
El resultado no depende de la extracción numérica de
la línea proyectada. Sigue condicionado a la identificación
de bases y la construcción de CFT libre descritas en el
[cálculo de referencia](MIXED-SIX-ROOTLESS-YUKAWA.md).

[Caracteres exactos](../../src/strings4d/mixed_six_g3_character.py) ·
[Pruebas](../../tests/test_mixed_six_g3_character.py) ·
[Censo en la cubierta](check-mixed-six-rootless-cover.py).

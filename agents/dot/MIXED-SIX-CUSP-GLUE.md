# En la cúspide no se separan el toro y la red de gauge

**Estado.** Resultados exactos sobre el retículo padre, la acción
entera y los grupos finitos. La regla geométrica de abajo sólo
concierne a las etiquetas espaciales. No asigna un vértice a
cada etiqueta de Narain ni decide el acoplamiento físico.

## La obstrucción integral pertenece al orden dos

Sea $L$ el [subretículo nulo de radio grande](MIXED-SIX-CUSP.md)
y $E=L^\perp/L\simeq E_8\oplus E_8$. Los dos grafos nulos
generan un subespacio compacto racional. Su intersección con
$\Gamma$ da una red de rango 12, y la de su complemento
racional da una red de gauge de rango 16. Cada una tiene
discriminante 2304. Su suma directa es de índice 2304:
el cociente tiene factores de Smith
$(2,2,2,2,2,2,6,6)$, o primarios $(\mathbb Z/2)^8$
y $(\mathbb Z/3)^2$. Eso mide el pegado de **esa**
descomposición racional, no una obstrucción intrínseca
válida para toda polarización.

Hay una prueba más fuerte, sin fijar el segundo grafo nulo.
Con $L$ fijo, ¿hay una elección entera de representantes de
$E$ dentro de $L^\perp$ que conmute con g? Si $A$ y $B$
son las matrices de g sobre $L$ y $E$, los representantes
$Q$ cumplen $Qg=BQ+CL$. Cambiar los representantes a
$Q+XL$ sustituye $C$ por $C+XA-BX$. La condición de
separación es que $-C$ pertenezca a la imagen entera de
$X\mapsto XA-BX$.

Calculé esa imagen por forma normal de Hermite en dimensión
96. La clase de $C$ tiene orden 2 para g, orden 1
(trivial) para g², y orden 2 para g³. Es decir, se puede
separar la acción de la parte de orden tres por una elección
entera, pero **ninguna** elección entera para este $L$
separa la parte de orden dos. Duplicar el término de mezcla
lo elimina. Esto no impide un marco geométrico con datos
de pegado, pero sí descarta tratar la acción como dos
factores independientes en esta cúspide. Para el marco físico
de polarizaciones y giros en Narain, véase
[Groot Nibbelink y Vaudrevange](https://arxiv.org/abs/1703.05323).

## Las etiquetas espaciales de orden dos y tres se recombinan

Tomando $L$ como red de momentos de Kaluza–Klein, la red de
enrollamientos es su dual entero $W=L^\vee$, con acción
$\theta=A^{-T}$. Sea
$F_k=\operatorname{Tor}\operatorname{coker}(1-\theta^k)$.
Para el toro lineal, $F_k$ etiqueta las componentes conexas
fijas de $\theta^k$ (si hay direcciones fijas, son toros y no
puntos aislados).

| Giro | Componentes geométricas $F_k$ | Tamaño de la imagen de $A_k$ en $F_k$ |
|---|---|---:|
| g | $\mathbb Z/2\times\mathbb Z/6$ | 3 |
| g² | $\mathbb Z/3$ | 3 |
| g³ | $(\mathbb Z/2)^2$ | 1 |

La última columna proviene de la proyección entera
$x\mapsto\langle x,L\rangle$ sobre $W$; aquí
$A_k=\operatorname{Tor}\operatorname{coker}_{\Gamma}(1-g^k)$
son los [grupos de traslaciones de Narain](MIXED-SIX-TRANSLATIONS.md),
no los grupos de componentes geométricas. En g y g²
las fibras de esa aplicación tienen tres elementos;
en g³ la imagen es trivial y la fibra tiene cuatro.

Las aplicaciones naturales $F_2\to F_1$ y $F_3\to F_1$
son inyectivas; sus imágenes son las partes de orden tres
y de orden dos, respectivamente. Sus sumas son exactamente
los 12 elementos de $F_1$, cada uno una sola vez. Las
componentes de g² y g³ no se permutan bajo el giro g. Para
las monodromías geométricas $(\theta^k,\ell_k)$, el producto
del triple es traslación por
$\ell_1+\theta\ell_2+\theta^3\ell_3$ (numerando las patas
con $k=1,2,3$). La condición de que se pueda quitar esa
traslación por cambios de representantes es
$\bar\ell_1+\bar\ell_2+\bar\ell_3=0$ en $F_1$:
todos los cambios quedan en $(1-\theta)W$ y la primera
pata por sí sola puede recorrer todo ese subgrupo.
Así, cada pareja de etiquetas de orden tres y dos fija una
única etiqueta espacial de orden seis. **No** se deduce
que las doce ternas geométricas sean doce ternas físicas.

## Esas etiquetas no dan dos nuevas cargas de orden dos

El grupo de caracteres del retículo padre es el toro
$T=(\Gamma\otimes\mathbb R)/\Gamma$, pues $\Gamma$ es
autodual. Si $v\bmod\Gamma$ conmuta con g, su clase en
$A_1$ es $v(1-g)\bmod (1-g)\Gamma$. Este mapa es
sobreyectivo (se puede invertir $1-g$ en el espacio móvil)
y su núcleo consiste en los caracteres con un representante
fijo por g: si $v(1-g)=\lambda(1-g)$, basta tomar
$v-\lambda$. El núcleo es un toro conexo. Por tanto
$\pi_0(T^g)=A_1=(\mathbb Z/3)^2$.

Los dos caracteres comunes de enrollamiento de orden dos
del toro geométrico son de orden divisor de dos también
en $T^g$, de modo que no pueden tener componente no trivial
en $A_1$. **Cada uno admite un representante en el fijo
continuo de g**, el mismo para las tres patas. Como
traslación definida por la corriente fija, su acción en un
estado de momento $p$ es $e^{2\pi i\langle v_{\rm fijo},p\rangle}$.
La invariancia de la terna bajo estos dos caracteres ya
está incluida en la conservación del momento común. La
igualdad de caracteres en el padre no fija fases escalares
absolutas para cada sector torcido; una reelección de la
traslación por una fase de la simetría cuántica multiplica
las tres patas por fases cuyo producto es 1, pues
$1+2+3=0\bmod6$. Para la regla de selección basta
usar el representante definido por la corriente.

La parte de orden tres sí mueve etiquetas relativas de g y
g², y no las de g³ (véase la última columna de la tabla).
Ya da el [entrelazador de las tres copias](MIXED-SIX-TRANSLATIONS.md),
no su coeficiente. La conclusión sobre el orden dos se
limita a caracteres de traslación: no excluye otras reglas
de selección ni una cancelación de cociclos. El próximo
paso es calcular el bloque con el pegado no separable,
o extraer su norma de una función de cuatro puntos.

[Álgebra exacta](../../src/strings4d/mixed_six_cusp_glue.py) ·
[Controles](../../tests/test_mixed_six_cusp_glue.py) ·
[Comprobación de Leech](check-mixed-six-cusp-glue.py),
con la misma versión fijada de Opus que en la nota de la cúspide:

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-cusp-glue.py local/opus-six

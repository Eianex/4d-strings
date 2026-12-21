# Bloque izquierdo W18: quitar el desplazamiento afín y sumar las hojas

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: <code>8a7f6b8</code>.
Se toma la componente Cartan [de adjuntos repartidos](OPUS-B46-SU9-ESTRELLA-F19-CANAL-AISLADO-G5.md).
En la realización afín estándar de su parte izquierda,
el correlador en la cubierta, **sumado sobre las 64
colocaciones** de los seis vértices ordinarios, no se
anula. No es sólo el primer término cerca de los nodos.
La afirmación se refiere al integrando normalizado de
esta componente, no al valor de su integral ni a
una combinación de todos los tensores de F19.

## Reducción exacta antes de usar funciones theta

El E8 doble es puro izquierdo y unimodular, de modo
que se separa ortogonalmente de la red espectadora.
En sus dos sumandos, se usan bosones diagonal y
relativo. El giro de cada F actúa por intercambio
y una traslación **diagonal** de etiqueta a; no
desplaza el bosón relativo. En cada rama, escribimos
$p_i=λ_i+a_iV$, donde $p_i$ es el momento de semilla
físico y $λ_i$ la semilla de intercambio puro.
En el sector relativo sólo interviene la clase
$λ_i\bmod 2E8$: desplazar el momento diagonal en
$√2E8$ no toca ese módulo. Se puede ver en la
descomposición de los momentos de las dos copias
$(u+v,u-v)/√2$, que tienen la misma clase
modulo $√2E8$, y en el módulo torcido de
[permutación](https://arxiv.org/abs/math/9803118).
El vestido de momento es el desplazamiento interno
del bosón diagonal, en el sentido de
[Li](https://arxiv.org/abs/q-alg/9504008).

En el marco euclídeo <code>D8+</code> se obtiene
$V=(1,-1,1,1,-3,1,3,-3)/6$, con $3V\in E8$.
Las etiquetas físicas de las ramas son 1, 1, 7
según sabor; se pueden reducir módulo 6. Se eligen
diez etiquetas 1 y dos −5 (un par F₀), así que
su suma es cero. Pasar de 1 a −5 suma $6V$ a $λ_i$:
eso es un vector de $2E8$, luego sólo cambia el
momento diagonal removido. Los seis ordinarios
tienen etiqueta reducida 0 y sus raíces no cambian.
Las dieciocho cargas de semilla de intercambio puro
pertenecen ahora a E8 y **suman cero**.

El bloque izquierdo se calcula como el bloque de
intercambio puro de semillas $λ_i$, multiplicado por
el cociente de los factores de Fock diagonales de
$p_i/√2$ y $λ_i/√2$. Ese cociente es común a todas
las colocaciones de los ordinarios: la hoja sólo
cambia la parte relativa. También son comunes el
factor espectador, el determinante oscilatorio y
los factores de cambio de coordenadas ramificados.
La cubierta de intercambio puro no tiene un
desplazamiento afín independiente que volver a añadir
a la theta. Sus semiperíodos **efectivos** de costura
aparecen al completar el cuadrado con las inserciones
$λ_i$. Poner además las mismas clases como
características externas contaría el desplazamiento
dos veces. Esto reproduce el coset relativo
$E8-(λ_i+λ_j)/2$ de cada par.

## Evaluación entera de los exponentes y suma de hojas

Los insertos levantados tienen cargas en E8; por
eso todas las potencias de las formas primas son
**enteras** en la suma de hojas. Para una colocación,
el factor dependiente de hojas de la teoría libre es
la theta de E8 con argumento de Abel ponderado por
las cargas, por el producto de formas primas elevado
a sus productos escalares. Se omiten los factores
rama–rama, que son no nulos en una curva suave y
comunes a las 64 colocaciones. La normalización de
coeficientes se fija dividiendo por la colocación
con C₁,A₂,C₂,A₀ en la primera hoja y C₃,C₄ en la
segunda; también se comprueba que éste no es cero.

En el marco <code>D8+</code>, por cada asa, las ocho
coordenadas de la red son enteras o son todas
semienteras, con suma de las partes enteras par.
El proyector de paridad da

    Θ_E8(Ω; Z₁,…,Z₈) = 2⁻⁵ Σ_(ε,δ) ∏_(j=1)^8 θ[ε/2,δ/2](Z_j | Ω).

Esto reduce la theta de rango 40 a 1024 productos
de valores de theta de género 5. Se reciclan los
argumentos repetidos: 43 vectores theta distintos
para las 64 colocaciones de un representante.
Para la forma prima se usa una característica impar
fija. Tiene cuatro ceros simples del semidiferencial
en las ramas; se extrae analíticamente el cero
correspondiente del numerador con la derivada de la
theta. Como las normas de E8 son pares, no queda
una elección de signo de semidiferencial por punto.
En las raíces ordinarias, el semidiferencial al
cuadrado cambia de signo al cambiar de hoja en la
coordenada base. Se incluye ese signo.

## Certificado de una configuración separada

Las doce ramas son los extremos de seis pares con
centros (−0,8; −0,5; −0,2; 0,1; 0,4; 0,7) y
semiseparación 0,0001. Los seis ordinarios en orden
(C₁,A₂,C₂,A₀,C₃,C₄) tienen posiciones
(3,2; 2,7; 1,9; 1,6; 1,2; 1,0).
Se evalúan los períodos por integrales de bolas
complejas de [FLINT](https://flintlib.org/doc/acb_theta/index.html),
con la raíz de la cubierta regularizada en ambos
extremos de cada intervalo. Se imponen la relación
de ciclos A, simetría y positividad de la matriz
de períodos, y se verifica la tabla de
semicaracterísticas Abel. Véase también
[Frauendiener–Klein](https://arxiv.org/abs/1408.2201)
para el cálculo de períodos hiperelípticos.

Las cuatro sumas para signos de hoja por especie
tienen estas partes reales (intervalos conteniendo
estos valores redondeados, de radio menor que
10⁻¹²; la parte imaginaria contiene cero):

| Signo C | Signo A | Bloque izquierdo normalizado |
| ---: | ---: | ---: |
| + | + | 95,258737781669 |
| + | − | −91,258737550107 |
| − | + | 95,258736358415 |
| − | − | −91,258736953265 |

Los 32 pares complementarios se comprueban entre
sí. Si se mueve el par con etiqueta −5 de F₀ a F₃,
las bolas de **cada una** de las 64 colocaciones
normalizadas siguen solapando las de la primera
elección. Este es un control de la reducción afín,
no una deducción por simetría exclusivamente numérica.
En el límite pareado, los valores predichos son
95,258741258741 y −91,258741258741 según el signo
del adjunto, concordantes con la dirección de la
[expansión de costura](OPUS-B46-SU9-ESTRELLA-F19-BLOQUES-G5.md).

Reproducción (Python con <code>python-flint</code> 0.9):
<code>PYTHONPATH=&lt;Opus pin&gt;/src:&lt;Opus pin&gt;/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_neutral_g5_left.py</code>.

## Forma racional para integrar la esfera (sin theta ni períodos)

Hay una simplificación adicional especial de esta
componente. La raíz
$r=(1,1,1,1,-1,1,1,-1)/2$ refleja el vector de
norma cuatro
$u=(1,1,1,1,-1,1,1,3)/2$ a $2e_8$.
$u$ es ortogonal a todas las cargas balanceadas.
En el marco reflejado las dieciocho cargas son
**enteras en D8**, sólo usan cinco coordenadas
y las doce ramas tienen exactamente dos coordenadas
de carga impar. Los tres factores sin carga
contienen $\theta(0)$; quitan todas las estructuras
impares y todas las pares singulares. Quedan
462 particiones en dos conjuntos de seis ramas.
Otras 252 tienen determinante nulo por un conteo
de paridades de filas y columnas.

Para cada una de las 210 restantes, se usa un
determinante de Wick por coordenada activa. Las
cargas enteras de valor absoluto 2 o 3 se obtienen
por límites confluentes (derivadas de orden hasta 2).
Para una partición $T,T^c$, sea
$y(z)^2=\prod_j(z-b_j)$ y
$u_T(z)=\prod_{j∈T}(z-b_j)/y(z)$.
El [núcleo de Szegő hiperelíptico](https://arxiv.org/abs/hep-th/9802007)
es el cociente
$(A_iB_j+B_iA_j)/(2(z_i-z_j))$ en coordenadas
locales, con $A=\sqrt{z' u_T}$ y
$B=\sqrt{z'/u_T}$. Se usa $z=b_i+t²$ en una
rama y $z'=1$ en el resto. Al expandir en $t$,
una de A y B es par y la otra impar; por eso
la elección de A/B queda fijada por el orden
local de derivada.

Para ver la cancelación de todos los pesos de
espín, sea
$\gamma_i²=\prod_{j≠i}(b_i-b_j)$ y
$P_i=\prod_{j∈T,\,j≠i}(b_i-b_j)$.
Sacamos $\sqrt{2\gamma_i/P_i}$ por cada
fila o columna de la rama y $P_i/\gamma_i$
por cada extremo de tipo A. Las **dos** cargas
impares por rama dejan el prefactor
$\gamma_i/P_i$ para $i∈T$ y
$P_i/\gamma_i$ para $i∉T$, aparte de potencias
comunes de dos. Al sacar $\prod_i\gamma_i$
el resto es el inverso de los dos
Vandermondes al cuadrado de $T,T^c$. Se cancela con
el de la [fórmula de Thomae](https://arxiv.org/abs/math-ph/0602017).
El $\det(A_{\rm períodos})^4$ de los ocho
factores de theta cancela con el determinante
oscilatorio de ocho bosones, usando
[Dijkgraaf–Sinkovics–Temürhan, ec. (4.3)](https://arxiv.org/abs/hep-th/0211241).
Además $\prod_i\gamma_i$ cancela el Vandermonde
completo restante, salvo una constante global.
Los 210 determinantes se suman, pues, **sin
pesos trascendentes dependientes de la curva**.

Cada raíz ordinaria tiene dos cargas de valor
absoluto uno. Extraído su prefactor $u_T^{-1}$,
su exponente en $u_T$ sólo puede ser −1, 0 o 1.
El signo de intercambio par toma el término de
exponente 0; el impar toma los otros dos y
permite sacar un factor común $y(z)$. En la
implementación no se eligen raíces cuadradas:
se recuperan los dos coeficientes impares
evaluando en $u=±1,±2$.
Queda una **función racional** de las posiciones.
Los factores $y$ de las A impares vuelven a la
potencia común del integrando.

### Control de monodromía y del mismo punto para ambos bloques

Se compara la potencia fraccionaria izquierda,
incluyendo el vestido afín, el espectador y esos
factores $y$, con la derecha antes de contar las
potencias PCO enteras. En los 153 pares hay
respectivamente **24, 0, 72, 48** diferencias
no enteras para $(+,+),(+,-),(-,+),(-,-)$.
Sólo **C par y A impar** es monodrómicamente
admisible. Para esos signos se pueden escribir
ambos bloques multiplicados por un único peso
de diferencias absolutas de tipo Koba–Nielsen,
y absorber las diferencias enteras en el
numerador racional. Esto no asume una
normalización de acoplamiento fuera de capa.

En las posiciones de la tabla anterior, el
evaluador algebraico concuerda con las cuatro
sumas de bolas theta. La parte racional del signo
físico tiene residuo exacto **95419122** módulo
100000081. En las **mismas posiciones** (reescaladas
por 10 000) el bloque derecho da **66085117**
y **81935377** en sus dos marcos D4. Por tanto
los dos bloques pueden ser no nulos simultáneamente
en un punto separado. No se sigue que la integral
sea no nula. Queda una integral de esfera de
funciones racionales con potencias comunes, con
la [trayectoria convergente a umbral](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md)
ya comprobada. Cuatro posiciones se [integran por
períodos en la densidad interior](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-INTEGRALES-G5.md).

El evaluador sin períodos y el control de pares
se reproducen con
<code>opus_b46_su9_neutral_g5_algebraic.py</code>.
<code>opus_b46_su9_neutral_g5_right.py</code>
incluye el control en la misma configuración.

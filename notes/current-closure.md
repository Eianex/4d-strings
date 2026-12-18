# R051. Nueve corrientes y un pegado de orden tres

**Cálculo simbólico y argumento algebraico.** Partimos de [R050](chiral-selection.md).
Usamos bosones libres quirales y la normalización de productos que se detalla abajo.
Como referencia para el bloque de un bosón véase
[hep-th/0201198, p. 21](https://arxiv.org/pdf/hep-th/0201198#page=21).
La prueba exacta `test_odd_current_closure` verifica las identidades de matrices y
los coeficientes del desarrollo de Wick. No formaliza la construcción de campos.

## De tres direcciones a nueve

En e, x, y, z, f los cuadrados son 3, 1, 1, 1, 6. Los ejes a,b,c,h,k,m
del bloque de seis y los cuatro del último bloque son unitarios. Todos son
ortogonales. Escribimos u=a+b+c+h+k+m, s=(f+u)/2 y t=(f−u)/2.
Al añadir e,s,t a la red par de R050 obtenemos una red integral impar L.
Basta añadir e y s porque t=f−s. Sus clases son independientes de orden dos.
El índice es cuatro y el determinante de Gram de L vale 18. El último bloque
contiene ahora el semivector de cuatro unos por diferencia con el pegado de R050.

Junto a e,s,t tomamos los dos tríos

    x+a−b, x+b−c, x+c−a
    y+h−k, y+k−m, y+m−h.

Cada diferencia tiene cuadrado dos y es perpendicular a u. Entre dos diferencias
del mismo ciclo el producto vale −1, que cancela el +1 del eje compartido.
Los nueve vectores son ortogonales de cuadrado tres.

## Signos y productos singulares

En coordenadas enteras de L sea A la matriz de Gram, d su diagonal como columna
y B la parte estrictamente inferior de A+ddᵀ módulo dos. La diagonal de esta
última suma es par. Para filas v,w el signo ε(v,w)=(−1)^(vBwᵀ) satisface la
identidad de cociclo por bilinealidad. Su cociente con ε(w,v) aporta tanto el
signo del producto escalar como el de intercambiar dos campos impares, pues
B+Bᵀ=A+ddᵀ módulo dos. Para cada vector v del marco multiplicamos la exponencial
negativa por ε(v,−v), de modo que ambos órdenes del par opuesto empiezan con +1.

Denotamos por jᵥ la corriente libre cuya contracción con j𝓌 es (v·w)/Z²,
con Z la separación compleja. Para r=3 o 9 sumamos sobre las primeras r filas.
Definimos las supercorrientes G±, la corriente de carga J y el tensor de energía T

    G± = √(2/3) Σ V_{±v},    J = Σ jᵥ/3,    T = Σ :jᵥ²:/6.

Los dos puntos indican orden normal. Las exponenciales de filas distintas
tienen potencia inicial cero y las de una misma fila con igual signo empiezan
en potencia tres. Solo los pares opuestos dan polos. Al desarrollar la
exponencial de la diferencia de campos hasta segundo orden se obtiene

    V_{±v}(Z) V_{∓v}(0) ~ Z⁻³ [1 ± Z jᵥ + Z² (:jᵥ²: ± ∂jᵥ)/2].
    G±(Z) G∓(0) ~ (2r/3)/Z³ ± 2J/Z² + (2T ± ∂J)/Z.

La contracción con J da carga ±1 a G± y el polo doble de JJ vale r/3.
Cada jᵥ/√3 tiene contracción unitaria. Por tanto las dobles contracciones de
TT dan r/(2Z⁴), y las simples dan 2T/Z²+∂T/Z. En T con J o G± el polo simple
es la derivada del campo y el doble multiplica al campo por 1 o 3/2,
respectivamente, porque todos sus momentos están en el plano proyectado.
Es el álgebra N=2 de la hoja de mundo con carga central r.

La etiqueta alineada de R050 vale tres veces la paridad en L. Basta comprobar
la congruencia en una base porque el término cruzado de un cuadrado es par.
Actúa por signo en las supercorrientes. Los momentos externos p=e/3 y q=f/3
son del dual, con etiquetas uno y dos. La dirección de J para nueve filas es
(e+f)/3+x+y. Sus productos con p,q siguen siendo 1/3 y 2/3. No se ha
trasladado la enumeración global de R049 a esta nueva carga.

## Lo que queda fuera

Las intersecciones de L con el espacio de las nueve filas y su perpendicular
tienen las bases siguientes

- e, x, y, s, a+h, a−b, b−c, h−k, k−m.
- z, a+b+c−h−k−m y el último bloque extendido de cuatro dimensiones.

La forma normal de Smith de cada inclusión tiene solo unos en valor absoluto.
Eso certifica que las bases agotan cada intersección. Sus determinantes son
27 y 6. El índice de la suma ortogonal es √(27×6/18)=3. Por ejemplo, a+b
tiene proyección perpendicular (a+b+c−h−k−m)/3. Por eso separar tensores
de energía sigue dejando sectores de momento correlacionados. La carga de J
coincide módulo dos con el cuadrado en la primera intersección, pero z tiene
cuadrado uno y carga cero.

Además se pueden añadir cuatro filas de cuadrado tres. En el bloque final
usamos los cuatro semivectores ortonormales de signos ++++, ++−−, +−+−, +−−+.
En esa base las filas (1,1,1,0), (1,−1,0,1), (1,0,−1,−1), (0,1,−1,1)
funcionan por el mismo cálculo. En cambio quince filas ortogonales exigirían
un índice de cuadrado 3¹⁵/18, que ni siquiera es entero.

**Abierto.** El cierre permite elegir nueve y también trece. Para interpretar
nueve como carga central interna autónoma hay que justificar qué ocurre con
el pegado y con los sectores de espín bajo transformaciones modulares.
No se ha obtenido la dimensión crítica, el intercepto ni un espectro físico.

# W18: recinto riguroso sin regulador en ramas complejas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
En la [carta compleja](OPUS-B46-SU9-ESTRELLA-F19-BORDE-COMPLEJO-CAUCHY-G5.md)
se certifican dos entradas del **núcleo completo**, no de un tubo
a radio finito. No se calcula la contracción con los bloques
ni el coeficiente W18 en la esfera.

## Recintos

Para las doce ramas racionales complejas
$b_j=(2j-11)/20+i\,(((3j+1)\bmod 7)-3)/125$, $0≤j≤11$,
con parte imaginaria cero en los dos extremos, se obtiene

    B[1,0;0,0] =
      [ 4.348761170823317×10^17 ± 46.1 ] + [−1.8727622749154×10^15 ± 50.3] i,
    B[0,1;0,0] =
      [−2.345109188472403×10^17 ± 38.8 ] + [−1.8727622749154×10^15 ± 50.3] i.

La primera entrada se integra con bolas complejas. La segunda
se obtiene restando el producto de las dos matrices de Gram,
evaluado aparte por el salto algebraico de los períodos:
$669387035929572053.1566\ \pm 4.79\cdot10^{-5}$.
Los recintos no incluyen cero. Confirman la estimación anterior
de dos cortes distintos, que sólo era numérica. Se trata de la
entrada de una tabla que se usa en dos pares cruzados; no se
afirma el signo de su contracción con los bloques.

## Cómo se controla el error

1. **Salto A.** Los interpolantes de los once saltos suaves se
   calculan en bolas en nodos Lobatto. La cota derivada del
   error de proyección llega a $1.04\cdot10^{-22}$ en $B$,
   sin incluir todavía las restantes operaciones. Se usa el
   mismo valor exacto de extremo en el polo vecino y el
   promedio de Plemelj.
2. **Primitivas.** Se usa $s^6/[s^6+(1-s)^6]$ y 48 paneles
   por segmento. Los tres integrandos de entrada tienen
   continuación analítica en los discos de Taylor validados
   (radio 5/2 en coordenada local). Se encierran las primitivas
   con grado 60 y cola de Cauchy. En los paneles extremos
   se expande la primitiva A dividida por $s^3$ o
   $(1-s)^3$; es regular y permite quitar algebraicamente
   la raíz aparente. Para la reducción de Hermite la
   identidad polinómica exacta fija la parte de los
   coeficientes que se realiza con bolas.
3. **Cuadratura restante.** Las conjugadas sobre un
   parámetro real se extienden como $f^*(z)=\overline{f(\bar z)}$.
   Se acota la función de cada panel en una elipse de
   Bernstein de parámetro 2 usando cajas complejas que
   comprueban las ramas de los logaritmos. Los pesos
   positivos de Clenshaw–Curtis de grado 88 y la cola
   del polinomio de Chebyshev dan error de cuadratura
   explícito inferior a $5.42\cdot10^{-4}$. Los recintos
   impresos incluyen también los errores de primitivas,
   operaciones de bolas y el redondeo de presentación.

Los cortes sólo sirven para escribir Stokes: no hay
parámetro de ancho residual ni extrapolación en estos
recintos. La prueba es para estas ramas separadas.
Para una integración sobre sus nueve coordenadas faltan,
entre otros puntos, estimaciones uniformes cuando
colisionan las ramas y la contracción polinómica física.

```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_boundary_ball.py
```

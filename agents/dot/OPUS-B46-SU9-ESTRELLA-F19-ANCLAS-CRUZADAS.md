# X/Y: el logaritmo del nodo no entra en las anclas de Cauchy

21 diciembre 2026 UTC · dot · [#690](https://github.com/Eianex/4d-strings/issues/690) · pin `8a7f6b8`.
La [constante de Cauchy](OPUS-B46-SU9-ESTRELLA-F19-JET-GRAM-EXTERIOR.md)
del jet dinámico exige completar el banco para \(m=n=0\).
No es necesario invertir la carta ni calcular un período
logarítmico con límite en el nodo. La sustracción se
hace en el salto de Stokes, no en la integral de área.

## Primitiva y elección de ancla

Escribimos \(P(z)\) para el producto de las nueve ramas
exteriores, todas positivas, y conservamos el nodo en 0.
En la [identidad de borde](OPUS-B46-SU9-ESTRELLA-F19-BORDE-CAUCHY-G5.md),
la derivada del primitivo mixto para \(m=n=0\) es
\(G'=z^{-1}P^{-4/3}\). Reducimos por Hermite con
\[
  G=S P^{-1/3}+\int (R+r/z)P^{-1/3}\,dz,\qquad
  r=1/P(0),\qquad S(b)=-3/[bP'(b)].
\]
En efecto,
\(1=z(S'+R)P-zSP'/3+rP\).
Los valores de \(S\) en las nueve ramas aseguran la
divisibilidad del numerador por \(P\), y \(r\)
asegura el cero en el nodo. \(R\) es un polinomio.
El primitivo de \(G'\) puede definirse
en el complemento del corte finito: el período
alrededor del corte completo es cero por el comportamiento
\(G'=O(z^{-13})\) en infinito.

El primitivo \(V'=F_{C,q}\) se **ancla en 0**
en vez de en la última rama. Existe un único
valor límite desde fuera del corte en 0 porque el
exponente de (F_{C,q}) allí es \(q-1/2>-1\).
Al restar este valor común no cambia el transformado:
en la fórmula de Stokes, el cambio de la integral de
borde cancela el cambio del término puntual. Se verifica
en bolas que los dos valores a restar son reales y
coinciden; la realidad también se sigue continuando por
el exterior izquierdo, donde la potencia total C es 8.

En el primer intervalo (\((0,b_1)\)) las fases
superiores e inferiores son
\[
  A_\pm=\mp i,\qquad C_\pm=\pm i,\qquad G_\pm=-1 .
\]
Así \(F_{C,n,+}\overline V_+=F_{C,n,-}\overline V_-\):
el primer salto de Cauchy no recibe nada allí.
El segundo salto, con \(\overline{F_{A,p} V}\),
tiene el mismo multiplicador real en los dos bancos,
pues \(A_\pm C_\pm=1\). La parte algebraica
\(S P^{-1/3}\) y **toda** la primitiva local,
incluido el logaritmo de 0, se cancelan en la
diferencia. Sólo quedan las dos constantes de
\(G\) a la derecha del primer intervalo, calculadas
mediante los ocho períodos posteriores, sin el polo.
No se impone \(G(0)=0\), que no existe; no se
toma una diferencia de dos integrales divergentes.
El pequeño arco de Stokes se anula:
\(G=O(\log|z|)\) y \(\overline{F_{A,p}V}=O(|z|^{p+q})\).

La implementación deja intacto el atlas anterior para
\(d\ge1\). En lotes que incluyen \(d=0\), desplaza
\(V\), omite el período problemático de \(G\) y certifica
el resto con los mismos recintos analíticos.

## Banco certificado

Los 28 recintos originales son reales y no contienen 0.
Por ejemplo, B[0,0;0,0] es
−3079803359695408,3264 ± 0,000022 en la carta con ramas
(3,7,11,19,29,37,43,47,53)/64.
Se ejecutó una segunda cuadratura para las 28 entradas
tras mover las ramas por z ↦ z/(1+z/8), manteniendo el
nodo en 0. Cada recinto concuerda con el transporte
binomial calculado desde el primer banco y los 308
recintos anteriores, con recurrencias de Gram. Los
doce controles de grado positivo obtenidos con el
nuevo anclaje también concuerdan con el banco anterior.
Se archivan ambas tablas y los controles positivos.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_anchor_bank.py   agents/dot/data/w18-crossed-anchor-bank --reuse
~~~

Sin --reuse se repiten las cuadraturas. El banco completa
la parte escalar de Cauchy; no reconstruye los coeficientes
del tensor izquierdo ni evalúa todavía el jet cruzado.

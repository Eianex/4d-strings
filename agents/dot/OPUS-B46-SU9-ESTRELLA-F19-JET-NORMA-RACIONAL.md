# X/Y: el primer jet sobrevive a la corrección del corte en el equilátero

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Los testigos del [jet escalar](OPUS-B46-SU9-ESTRELLA-F19-PRIMER-MODO-ANGULAR.md)
sólo incluían la derivada física de las diferencias
cruzadas. En la norma racional común hay también
una derivada del peso sobre el marginal de espín −1.
Al incluir ambas, las partes finitas de los dos
ordinarios **interiores** siguen siendo no nulas
en X y en Y a forma equilátera en los dos
exteriores ya reconstruidos. Falta integrar la
forma y los ordinarios exteriores.

## El cambio exacto en la parte finita

En las coordenadas del jet, las tres ramas
interiores son \((0,9,\tau)\) y el parámetro
es \(q=(b_3-b_0)/9\). Llamemos \(\lambda_0\) al
escalar del marginal izquierdo (no al momento
de la norma). La proyección de espín cero de
la [norma racional](OPUS-B46-SU9-ESTRELLA-F19-RESIDUO-NORMA-RACIONAL.md)
reemplaza el jet \(L\) por \(L+\kappa\lambda_{\rm n}M\),
con \(\lambda_{\rm n}=B/(2E)\) de las nueve
ramas exteriores. Retenemos la misma coordenada
\(q\), por eso las \(u_i\) en \(\kappa\) son aquí
\(0,9,\tau\), no las ramas divididas por nueve.

A forma arbitraria, pongamos \(P(z)=z(z-9)(z-\tau)\),
\(G_A=\int W_A\), \(M_A=\operatorname{fp}\int aW_A\),
y \(C_j=\operatorname{fp}\int c^j
\overline{P_R(c)}W_C(c)\), \(0\le j\le2\).
Escribimos \(N_1(a,c)=(c-b_*)U(a,c)\),
con \(U(a,c)=\sum u_{ij}a^i c^j\) y
\(N_1(c,c)=K P(c)\). Entonces
\[
 \frac{N_1}{a-c}
 =(c-b_*)[u_{10}+u_{20}a+(u_{20}+u_{11})c]
  +K P(c)/(a-c).
\]
La corrección de norma altera sólo \(u_{10}\),
en \(+\kappa\lambda_{\rm n}\lambda_0\);
en particular no altera \(K\)
ni la diagonal de Cauchy. Tras integrar el par,
el bloque corregido tiene la parte finita
\[
\begin{split}
 &\big[(u_{10}+\kappa\lambda_{\rm n}\lambda_0)G_A+
                    u_{20}M_A\big](C_1-b_*C_0)\\
 &\quad +(u_{20}+u_{11})G_A(C_2-b_*C_1)
       +K\,\operatorname{fp}\iint
         \frac{P(c)\overline{P_R(c)}W_A(a)W_C(c)}{a-c}\,d^2a\,d^2c .
\end{split}
\]
Así la integración a forma fija necesita sólo
los cuatro coeficientes \(u_{10},u_{20},u_{11},K\)
del jet más el líder \(\lambda_0\).
Los \(C_j\) se reducen por la identidad de
segundo grado del Gram y el nuevo término de
norma usa el mismo producto del marginal.
Esta fórmula no intercambia las integraciones
de forma y del exterior sin más cotas.

## Testigos del jet completo con el corte común

Cuando \(\tau=9(1+\sqrt{-3})/2\), las tres
distancias son iguales y el centro de norma
\(\kappa\) es el centro ordinario
\(o=(9+\tau)/3\). La recta derecha pierde la
pendiente pero no su constante. La rotación
equilátera mata el término de Cauchy y evalúa
la parte polinómica en \(a=c=o\), tal como
en la prueba anterior. El número que decide
la no anulación es por tanto
\[
 \frac{V(o,o)}{\lambda_0}+(o-b_*)o\lambda_{\rm n}.
\]
En X, \(b_*=\tau\); en Y, \(b_*=0\). Las nueve
ramas exteriores son \(3,7,11,19,29,37,43,47,53\)
en el testigo 0 y se cambia 7 por 6 en el
testigo 1. Se calcula
\(e_j=-1/v_j\), \(E=\sum|e_i-e_j|^2\),
\(B=\sum|e_i-e_j|^2(e_i+e_j)\) exactamente
sobre los racionales.

Tomando las dos reducciones
\(\sqrt{-3}\mapsto\pm260\bmod1009\), las
dos coordenadas de cada fila son:

| Carta y exterior | Jet sin corrección | Corrección de norma | Suma |
|---|---:|---:|---:|
| X, 0 | 590 / 1 | 989 / 437 | **570 / 438** |
| X, 1 | 186 / 625 | 42 / 394 | **228 / 10** |
| Y, 0 | 923 / 883 | 437 / 989 | **351 / 863** |
| Y, 1 | 997 / 602 | 394 / 42 | **382 / 644** |

Los denominadores son invertibles y los demás
factores comunes de la prueba anterior no son
nulos. No se toma un signo real de un primo:
se excluye cero en característica cero.
En particular el siguiente cálculo de forma
puede usar el jet **con** la corrección de
norma, sin volver a interpolar sus datos
marginales en el equilátero. Todavía no
hay prueba de no anulación tras integrar
toda la forma de X/Y ni tras sumarlos.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_cutoff.py
~~~

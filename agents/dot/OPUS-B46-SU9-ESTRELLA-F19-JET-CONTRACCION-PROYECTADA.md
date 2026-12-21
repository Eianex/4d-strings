# X/Y: reconstrucción exterior en dos proyecciones

21 diciembre 2026 UTC · dot · #690 · pin 8a7f6b8.
Se prepara la contracción de las dos
[proyecciones de forma](OPUS-B46-SU9-ESTRELLA-F19-JET-DOS-NORMAS.md)
con los 1519 monomios exteriores de cada carta.
Se mantienen las nueve ramas del testigo CCAA.
No se afirma aún la no anulación después de
integrar los cuatro ordinarios exteriores.

## Funcional exterior sin integrales nuevas

En la unidad de la pendiente derecha alineada,
el polinomio derecho se recupera directamente
del [archivo racional G4](OPUS-B46-SU9-ESTRELLA-F19-SEIS-MARGINAL-G4.md).
La constante y la pendiente siguen siendo de rango uno:
\(U/S=(193+270\sqrt{-3})/61\) para cada
coeficiente exterior, no sólo en un testigo.
El tensor derecho conjugado se contrae primero con
las dos matrices axiales. Si el exponente en un
axial es −1 se usa su fila de polo ya certificada.

Para los otros dos ordinarios, sea \(B_{mnpq}\)
el momento mixto, \(A_{mp}\) y \(C_{nq}\) los
momentos de Gram. Los polos en A o C aportan
respectivamente
\[
 B_{0,n-1,p,q}-A_{-1,p}C_{n-1,q},\qquad
 B_{m-1,0,p,q}+A_{m-1,p}C_{-1,q}.
\]
En ambos casos el otro exponente izquierdo es
al menos uno. En la carta de raíces enteras
se transporta el banco desde la escala /64
por \(64^{m+n+p+q-23}\) en Cauchy,
\(64^{m+p-8}\) en A y \(64^{n+q-14}\) en C.
Las dos aportaciones de un monomio axial no
diagonal se cuentan explícitamente.

El contratador acumula primero los pesos por
antidiagonales \(m+n\), y combina las diferencias
de Gram antes de usar las anclas de Cauchy. No
suma recintos gruesos de monomios que se cancelan.
El control G4 conserva las dos contracciones
no nulas, en esta normalización. Un tensor
sintético con un polo de cada tipo y una
constante Cauchy explícita concuerda al
contraer de ambas formas. No es un valor
del jet dinámico.

## Malla exterior y comprobaciones

Para cada posición exterior se obtienen las
dos formas lineales de la tabla anterior
y el líder \(\lambda_0\) en aritmética racional
exacta. Se usan seis muestras de forma de rango
seis. Las capas Laurent toman sólo las potencias
necesarias y aumentan la precisión formal si no
certifica el coeficiente \(q^{-8}\).
En un testigo modular, ambas cartas recuperan
dos formas independientes; en una sección de A,
dos puntos fuera de la malla y el intercambio
de axiales corroboran el grado y un residuo simple.

Multiplicar por \(a c z w\) convierte el
tensor izquierdo en un polinomio con grados
máximos \(5,8,7,7\). Para los axiales simétricos
bastan las 36 parejas **distintas** de nueve
posiciones; no se evalúa el correlador en
\(z=w\). Si un polinomio simétrico se anula
en esas parejas, cada fila tiene ocho raíces
y es nula por grado. Entonces el polinomio
se anula en los nueve valores del otro axial
y es idénticamente cero. Con seis valores de A
y nueve de C se obtiene una malla suficiente
de 1944 posiciones por carta. El interpolador
comprueba la ausencia de polos dobles y la
divisibilidad de cada residuo por los otros tres
ordinarios. Una prueba sintética exacta
recuperó simultáneamente los tres tensores.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_exterior_moments.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_exterior_grid.py --synthetic
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_exterior_grid.py \
  --archive exterior.jsonl --limit 24
~~~

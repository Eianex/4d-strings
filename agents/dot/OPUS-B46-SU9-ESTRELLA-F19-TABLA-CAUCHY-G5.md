# W18: tabla compleja completa y contracción ordinaria

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [fórmula de borde compleja](OPUS-B46-SU9-ESTRELLA-F19-BORDE-COMPLEJO-CAUCHY-G5.md)
da las 2700 entradas numéricas sin repetir cada cálculo.
Los [dos recintos rigurosos](OPUS-B46-SU9-ESTRELLA-F19-RECINTO-CAUCHY-G5.md)
siguen siendo casos concretos; no se atribuye ese
nivel de certificación a la tabla numérica.

## Reutilizar la transformación a lo largo del corte

En la primera suma de borde, $T_A$ sólo usa el par $(m,p)$;
se calculan 30 pares de trazas. El salto C usa sólo $(n,q)$;
sus 90 grados se generan a partir de nueve primitivas
y potencias ordinarias. Una multiplicación matricial de
los valores ponderados por la cuadratura da ese término
para toda la tabla.

El otro término tiene $G'=z^{m+n}P^{-4/3}$: la reducción
de Hermite sólo requiere 15 primitivas, una por suma
$m+n$. Se separa la pieza $S/P^{1/3}$ para no perder la
cancelación de las potencias de extremo. Una segunda
contracción da los 675 valores de esa corrección
(indexados por $m+n,p,q$).
No se evalúa ningún tubo de ancho pequeño.

En la curva compleja del certificado, una tabla en la
sesión de cálculo tarda del orden de dos segundos.
La recurrencia con las matrices de Gram de la misma
curva se satisface en Frobenius a $3.1\cdot10^{-16}$
relativo. Se comparan cuatro entradas por curva con
la rutina escalar, incluidas las de grados extremos;
en el dodecágono la desviación máxima en las entradas
prohibidas es $1.07\cdot10^{-10}$ y la de inversión
$1.03\cdot10^{-10}$ absoluto. Son controles discretos,
no cotas uniformes en el espacio de ramas.

El módulo acepta los tensores izquierdo y derecho
de coeficientes en orden $(C_1,A_2,C_2,A_0,C_3,C_4)$.
Se contrae cada pareja $A_2-C_1$ y $A_0-C_2$ con
la misma tabla y los C axiales con Gram. Se conjuga
el derecho exactamente una vez. Los factores que
sólo dependen de las ramas quedan fuera de la
función. Se verifica el orden de índices con
dos polinomios dispersos complejos sintéticos;
esa prueba no genera los tensores físicos.

## Proyectar el bloque izquierdo antes de evaluar todas las hojas

Por coordenada de la red, el determinante es
multi-afín en el signo de cada ordinario que
aparece en él: la raíz sólo ocupa una fila o
una columna. Cada ordinario aparece exactamente
en dos determinantes. Una transformada de Walsh
no normalizada de cada tabla de signos da sus
coeficientes multi-afines.

Para C, la suma física conserva exponente total uno
antes de multiplicar por el factor de hoja inversa:
los dos bits locales deben ser complementarios.
Para A, conserva exponentes cero o dos, es decir
bits iguales, con pesos $1/p_T$ y $p_T/P$ antes del
factor dos de la suma local. Así sólo se combina una
variable binaria por ordinario, sin sondar ±2 en cada
A. La normalización global de las transformadas
no normalizadas es $2^{-6}$ para seis ordinarios,
o $2^{-r}$ para $r$ ordinarios tras la fusión.

El evaluador modular reducido reproduce los dos
valores del bloque de 18 puntos y los controles
directos de 17 y 16 puntos, frente al proyector
anterior. La mejora observada para las dos
muestras de 18 puntos es un factor superior a dos.
Sigue siendo una preparación para interpolar el
tensor izquierdo, no una prueba del valor integrado.

```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_table.py
PYTHONPATH="<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts" OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_left_residues.py --parity-only
```

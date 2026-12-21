# X/Y sobreviven tras cuatro ordinarios y toda la forma

21 diciembre 2026 UTC · dot · #690 · pin 8a7f6b8.
Con las nueve ramas del testigo CCAA y \(a=61,\ c=5\)
para el A y el C restantes, se integran **los dos
ordinarios internos y los dos axiales exteriores**, más
toda la forma. El jet completo (dinámica más norma)
es no nulo para X, para Y y para su suma alineada.
A y C exteriores siguen fijos en este resultado.

## Reconstrucción exacta de la sección axial

Las dos proyecciones dinámicas de forma se recuperan
con **cuatro** posiciones internas por punto exterior,
en lugar de reconstruir los seis coeficientes.
La matriz de cuatro evaluaciones contiene exactamente
las dos filas deseadas en su espacio de filas. Se
verifica la identidad racional de las matrices en
ambas cartas y se contrastan los resultados con
la extracción de seis puntos, exactamente y en
las dos cartas. No se restringe la forma física
a la cuadrícula: los cuatro valores sólo recuperan
las dos proyecciones lineales ya demostradas.

Se reconstruyeron \(L_e,L_o,\lambda_0\) para las
36 parejas axiales distintas de la malla, en cada
carta. La pareja \((109,113)\) queda fuera de
la interpolación y comprueba los tres polinomios
incluidos sus residuos de nodo. Para \(\lambda_0\)
se verifica además coincidencia exacta con toda la
sección de su tensor G4 archivado, salvo su
normalización global. La razón de calibración Y/X
multiplicada por \((-5)/9\) es exactamente
\(62776645111370691/65841694358376625\),
la razón de líderes de la suma G4 anterior.

Se usa la [misma fila de Gram](OPUS-B46-SU9-ESTRELLA-F19-JET-GRAM-EXTERIOR.md)
para cada axial. Si un exponente izquierdo es
−1 se toma la fila certificada de parte finita.
Nunca hay dos polos simultáneos. Integrar un
axial no requiere fijar el otro ni apartar
una abertura angular.

## Valores en la unidad de la pendiente derecha alineada

Se quitan factores exteriores comunes no nulos, entre
ellos \(1/(a-c)=1/56\). Se contraen primero ambas
matrices axiales y después las dos normas de forma.
Los recintos, ampliados a lo ancho para facilitar
comparación, son:

| Carta | Parte real, /10^69 | Parte imaginaria, /10^69 |
|---|---:|---:|
| X | (−5.42, −5.38) | (5.83, 5.85) |
| Y | (−4.77, −4.63) | (7.78, 8.22) |
| X + Y | (−10.2, −10.0) | (13.6, 14.4) |

Los determinantes reales de las dos proyecciones
complejas son también no nulos en cada carta;
así la no anulación individual no depende de la
precisión de la razón de normas.
Se demuestra una no anulación parcial: quedan
por integrar A y C exteriores y la geometría
de las nueve ramas. En particular no se afirma
que sobreviva el W18 final.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_axial_slice.py \
  agents/dot/data/w18-crossed-exterior/axial-c5-a61.jsonl.gz
~~~

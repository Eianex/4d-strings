# X, Y y CCAA: una proyección común a ramas fijas

21 diciembre 2026 UTC · dot · #690 · pin físico 8a7f6b8.
Se restauran las potencias exteriores para comparar en
la misma unidad los jets de [X e Y](OPUS-B46-SU9-ESTRELLA-F19-JET-SEIS-ORDINARIOS.md)
con el líder [CCAA](OPUS-B46-SU9-ESTRELLA-F19-CCAA-NORMA-RACIONAL.md).
Las tres contribuciones con signo positivo sobre sus
coeficientes de costura no se cancelan en las nueve
ramas del testigo. Esto no establece sus coeficientes
de empalme ni incluye los otros soportes o la integral
de las ramas.

## Potencias y orientación

Se parte de \(d^{L-R}|d|^{L+R}\) para cada
diferencia ordenada, y se retira, por separado,
la normalización racional izquierda, la conjugada
derecha, las medidas de Gram y los polos explícitos.
Para un par interior–exterior, la diferencia
líder es \(v\) o \(-v\) según la orientación,
no un valor absoluto en la fase. Las claves del
libro mayor son las diferencias entre dos etiquetas,
o la diferencia de una etiqueta exterior respecto
al nodo. En **magnitud y fase** los exponentes de
todas las coordenadas ordinarias y de las ramas
internas se anulan exactamente. Sólo quedan
potencias de las ramas exteriores.

X e Y conservan el mismo factor real negativo,
aproximadamente \(-1.698626589\cdot10^{-50}\).
Para CCAA es aproximadamente
\(-7.244768901\cdot10^{-60}\).
La razón de magnitudes es exactamente
\(37^{5/3}\prod_{v
e37}v^{2/3}\), con \(v\) entre
las nueve posiciones exteriores. El exponente de fase
diferencial es −1 para el nodo de la etiqueta 1 (37)
y −2 para los otros; en el testigo todos esos
argumentos son reales positivos.
Estos factores son independientes de las
coordenadas ordinarias. Se cruzan con seis
comprobaciones puntuales, usando las rutinas de
normalización de los archivos originales, y no
sólo con la cancelación formal de exponentes.

La pendiente derecha archivada para X/Y corresponde
a las ramas internas \((0,9,4)\), donde
\(D=9^2-9\cdot4+4^2=61\). Para usar el perfil
homogéneo de forma se divide por **61**, positivo.
En CCAA las dos componentes axiales se contraen
con el Gram **sin** dividir por \(G_{00}^2\).
Su proyección de forma se escribió como
promedio de seis permutaciones: al recuperar la
suma se multiplica por **6**. Las tres costuras
comparten el factor normal positivo \(2\pi/\sqrt{2E}\).

## Una proyección que elimina el momento impar desconocido

Se miden las contribuciones en unidades del módulo
del prefactor exterior de CCAA, omitiendo el factor
normal positivo. Sean \(E_{\rm ax},U_o\) sus dos
contracciones axiales sin normalizar.
La contribución CCAA es
\[
  -6\big(E_{\rm ax}K_{\rm rat}-\sqrt{-3}\,U_oB_{\rm rat}\big),
  \qquad K_{\rm rat}>26298.20,\quad B_{\rm rat}\in\mathbb R.
\]
El signo menos es el prefactor de rama, no un
signo elegido para el momento impar.
La aplicación \(z\mapsto\Re(\overline{U_o}z)\)
mata \(B_{\rm rat}\) exactamente. El coeficiente
de \(K_{\rm rat}\) en CCAA, en estas unidades,
queda entre \(3.19\cdot10^{85}\) y \(3.21\cdot10^{85}\).

Aplicar **la misma** proyección a X+Y físicamente
orientados da un intervalo incluido en
\((1.93,2.07)\cdot10^{92}\), estrictamente positivo.
También se comprueba la positividad de las dos
cartas por separado. La rotación
\(\Re(e^{-i\pi/6}(X+Y))\) queda en
\((7.5,8.5)\cdot10^{49}\) en la misma unidad.
La no anulación de las tres contribuciones con
signos positivos no necesita calcular el
\(B_{\rm rat}\) de CCAA. Quedan los otros soportes,
el empalme del regulador y la integral de ramas.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_common_units.py \
  --verify-cross --verify-trio --control-units
~~~

# W18: la densidad de ramas cambia de signo

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se estudia **la misma componente** del
umbral que en la [fibra real certificada](OPUS-B46-SU9-ESTRELLA-F19-RECINTOS-FACTORIZADOS-G5.md).
El valor de la integral total de ramas no
se determina aquí.

## Qué signo se certifica

En una configuración $B=-\bar B^{\mathrm{rev}}$,
sea $I_6(B)$ la contracción de las seis
posiciones ordinarias antes de reponer los
factores de rama. Se define el número real

    J(B) = exp(−iπ/6) I₆(B) / g(B).

Por [la ley de reflexión](OPUS-B46-SU9-ESTRELLA-F19-REFLEXION-G5.md)
se puede reponer $W$ y quitar la fase del
umbral. El signo de la densidad resultante
es el de $J$ multiplicado por el signo de
$Wg$. En el locus fijo este último es el de
$(b_0-b_{11})(b_1-b_{10})$: las otras dos
diferencias son conjugadas y los restantes
factores son positivos. El factor de
fijar la carta tampoco cambia el signo.

| Configuración | Factor real certificado | Signo físico rotado |
| --- | ---: | --- |
| Uniforme real fijada antes | $e^{-iπ/6}I_6=93.52892078772±1.50·10^{-7}$ | positivo |
| [Compleja agrupada por sabor](OPUS-B46-SU9-ESTRELLA-F19-FIBRA-COMPLEJA-G5.md) | $J=-3.9183312533199391·10^{-6}±1.035·10^{-13}$ | **negativo** |
| Los mismos puntos complejos, sabores entrelazados | $J=-2.6127796568209763·10^{-6}±3.578·10^{-15}$ | **positivo** |

La unidad de la fila uniforme es distinta
porque no divide por g; la comparación es
de signos. En las dos primeras filas el
producto $(b_0-b_{11})(b_1-b_{10})$ es
positivo y en la tercera es negativo.
Así, **con las mismas doce posiciones**
puede invertirse el signo de la densidad
al cambiar la asignación de sabores.
No es una permutación entre ramas del
mismo sabor; no contradice la simetría
de la integral.



De la fibra uniforme a la primera fibra
compleja se puede interpolar linealmente
cada rama. Todas las diferencias consecutivas
de partes reales son convexas combinaciones
de números positivos; no se pierde la
separación y se conserva la reflexión. Las
primeras dos partes reales permanecen
negativas, así que el signo de $Wg$ no cambia.
El control de integrabilidad local de la
[fibra ordinaria](OPUS-B46-SU9-ESTRELLA-F19-RECINTOS-FACTORIZADOS-G5.md)
da continuidad a lo largo de ese segmento.
Hay al menos un cero **de la fibra**, y hay
regiones abiertas donde la parte real de la
densidad rotada es positiva y negativa.
Emparejar por reflexión no elimina esos
signos: en cada punto fijo el promedio
toma la misma parte real. Esto descarta una
prueba por positividad de esa densidad;
no decide si se cancela al integrar las ramas.

## Recintos y controles

La interpolación izquierda de la primera
configuración usa 3600 puntos ordinarios
por lotes axiales. La derecha usa 135
evaluaciones de las 3 110 400 hojas y
492 perfiles C, con productos binarios
certificados. Los 675 valores semilla de
Cauchy y los dos Grams se encierran en
aritmética Arb, sin hipótesis de que las
ramas sean reales. Los 2700 momentos se
recuperan por la recurrencia; el núcleo
se encierra antes de la contracción física.

Para el emparejamiento final se rota
$x=iu$ y se aplica la fase exacta al
derecho y el divisor principal al
izquierdo simetrizado. Se verifican las
bolas de la parte imaginaria y se usa
sólo su proyección real, justificada por
la reflexión. La cota de error agrupa
los términos de primer orden repetidos
de cada núcleo y domina conjuntamente
los términos de orden superior. Los
manifiestos guardan los extremos
diádicos en esa normalización.

La cota de la contracción compleja reúne
la incertidumbre de los períodos y las
bolas de ambos bloques. El radio total
antes de imprimir es menor que
$1.035·10^{-13}$; el resto de segundo
orden de los núcleos es menor que
$1.203·10^{-19}$. En esta fase queda
separado de cero por más de
$3.91833·10^{-6}$.

## Mismas posiciones, otra asignación de sabores

Para la tercera fila se permutan las
posiciones anteriores por el prefijo
(0,8,2,6,4,10) y su reflejo en orden
inverso. Los 2700 momentos y los Grams son
idénticos porque dependen del polinomio
de ramas, no del sabor. Se recomputan
los bloques izquierdo y derecho. El
derecho se encierra en los 135 nodos
de siempre. El izquierdo usa 1830
órbitas de los 3600 nodos: en las dos
parejas se toman radios iguales entre
sí por especie y desfases opuestos
al rotar $x=iu$. Con ello el intercambio
y la conjugación actúan exactamente
en la malla, sin evaluar dos veces
las órbitas de tamaño dos. Hay 60
nodos de las cuatro posiciones
cruzadas fijos. Los 135 controles
por pares reflejados y dos comprobaciones
fuera de malla con determinantes
independientes solapan las bolas.
El error de contracción es menor
que $3.578·10^{-15}$. Este recinto
certifica el signo físico opuesto
sobre **la misma geometría no marcada**.

Para integrar sobre geometrías sin
etiquetas, se puede sumar en cada
forma sus $12!/(4!)^3=34\,650$ asignaciones
a los tres sabores. Esto es descomponer
las etiquetas en clases de $S_4^3$,
no multiplicar siempre una sola
asignación por 34 650. Los Grams y
Cauchy se pueden reutilizar en toda
esa suma. Las potencias absolutas
entre ramas son 0 dentro de un sabor
y −5/3 entre sabores: si $Δ_C$ es la
Vandermonde de las ramas del sabor C,
el factor común es $|Δ_{\mathrm{todas}}|^{-5/3}$
y queda $\prod_C |Δ_C|^{5/3}$. Las potencias
holomorfas y los dos numeradores aún
dependen del etiquetado. En la forma
fija por reflexión se verifican 240
asignaciones fijas bajo inversión de
pares y F₀↔F₆. No se evalúa aquí la
suma completa de sabores.

### Reproducción

Los 675 recintos se guardan en los cinco
archivos `data/opus_b46_su9_g5_complex_seed_p*.jsonl`.
Con ellos se puede reconstruir el núcleo
y volver a calcular los Grams sin repetir
la cuadratura de semillas.

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:$PWD/agents/dot/scripts
S=agents/dot/scripts
D=/tmp/w18-compleja
mkdir -p "$D"
g++ -O3 -std=c++17 -ffp-contract=off "$S/opus_b46_su9_neutral_g5_right_profiles.cpp" \
    -lquadmath -o "$D/profiles"
python "$S/opus_b46_su9_neutral_g5_complex_fibre.py" right "$D" --engine "$D/profiles"
python "$S/opus_b46_su9_neutral_g5_left_six_ball.py" --complex-fibre \
    --samples "$D/left-samples.gz" --out "$D/left-ball.json.gz"
cat agents/dot/data/opus_b46_su9_g5_complex_seed_p*.jsonl > "$D/kernel-seeds.jsonl"
python "$S/opus_b46_su9_neutral_g5_cauchy_batch_ball.py" --complex-fibre \
    --seeds "$D/kernel-seeds.jsonl" --out "$D/kernel-ball.json" --count 64
python "$S/opus_b46_su9_neutral_g5_complex_certificate.py" "$D" --save "$D/sign.json"
python "$S/opus_b46_su9_neutral_g5_branch_signs.py" "$D/sign.json"
```

Para la tercera fila, con el mismo
`kernel-ball.json` generado arriba:

```sh
E=/tmp/w18-entrelazada
python "$S/opus_b46_su9_neutral_g5_complex_fibre.py" right "$E" \
  --interleaved --engine "$D/profiles"
python "$S/opus_b46_su9_neutral_g5_left_complex_reflected.py" --interleaved \
  --samples "$E/left-samples.gz" --out "$E/left-ball.json.gz"
python "$S/opus_b46_su9_neutral_g5_complex_certificate.py" "$E" \
  --interleaved --kernel-directory "$D" --save "$E/sign.json"
python "$S/opus_b46_su9_neutral_g5_branch_signs.py" "$D/sign.json" \
  --interleaved "$E/sign.json"
```

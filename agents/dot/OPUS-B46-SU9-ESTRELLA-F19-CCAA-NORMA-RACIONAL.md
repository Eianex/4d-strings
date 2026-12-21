# CCAA con la norma común del defecto lineal

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Esto transporta el certificado CCAA al mismo corte que
[los otros soportes](OPUS-B46-SU9-ESTRELLA-F19-RESIDUO-NORMA-RACIONAL.md),
sin identificar la integral total de la amplitud con un
coeficiente local.

## Reponderación del coeficiente escalar

Sea \(m(t)=\max(1,|t|,|1-t|)\) y
\(S(t)=1+|t|^2+|1-t|^2\). El cambio de unidad de rama
multiplica \(m\) y \(\sqrt S\) por el mismo factor;
por eso la razón \(m/\sqrt S\) conmuta con el plegado
de seis permutaciones de la terna. El líder CCAA
tiene espín cero y el mismo grado normal a izquierda
y derecha. El corte por diámetro tiene unidad
\(m(t)\); el racional tiene unidad \(\sqrt{2S(t)E}\).
El cociente de las dos respuestas normales es por
tanto \(m(t)/\sqrt{2S(t)E}\). En la carta reducida
\(\mathcal D\) tenemos \(m=1\). El factor exterior
\(1/\sqrt{2E}\) se separa antes de todas las
integraciones ordinarias. Queda la **reponderación**
de la densidad de forma por \(1/\sqrt S\), no una
igualdad con el valor anterior del certificado.

En \(\mathcal D\), \(3/2\le S\le3\), y al fijar
\(t=x+iy\) se tiene \(S=3/2+2(x-1/2)^2+2y^2\).
El peso es real, positivo y par por reflexión.
Las sustracciones en ordinarios se hacen a \(t\)
fijo y siguen siendo válidas: sus mayorantes
integrables de forma se multiplican por un
factor acotado y no cambia la cancelación
angular. También sobreviven las identidades de
paridad y el emparejamiento líder circular y por
diámetro de los siete puntos.

## Prueba de signo, separando las cotas positivas de las negativas

Partimos de la misma densidad
\(|t(1-t)|^{-5/3}(2i/9+j/6)\) que en
[los anillos CCAA](OPUS-B46-SU9-ESTRELLA-F19-CCAA-ANILLOS.md)
y de su misma carta superior. Se repondera el
subintegrando, no el subtotal firmado.
En cada rectángulo se encierran \(S\) y la
densidad con aritmética de bolas, usando
\(S\le3\) en la parte que pertenece a la carta.
Para un piso negativo se conservan cotas que
pagan el área completa, aunque parte del
rectángulo caiga fuera de la carta o dentro
del disco ya contabilizado. Para los pisos
positivos se integran sólo las cajas
enteramente incluidas. El piso de cada
hoja se redondea a la baja a la rejilla
\(10^{-12}\).

En \(r\le d\le 1/50\), el intervalo
\(2-2d+2d^2\le S\le2+d^2\) es válido:
\(x\le r\) da el lado inferior y
\(|1-t|\le1\) implica \(2x\ge r^2\) para el superior.
En el disco donde la densidad es positiva se
usa el extremo superior de \(S\). Los 1024
anillos entre \(577/100000\) y \(1/50\) se
reponderan **individualmente** con el extremo
adecuado al signo de su cota. Para las tres
franjas archivadas se reusa la separación de
positivos y negativos por raíz, reponderando
cada uno con su propio extremo. No se
multiplica el antiguo saldo neto por un
valor medio del nuevo peso.

La tapa positiva y el puente firmado dan, conjuntamente,
**más de 176301,4513192** hasta \(r=1/50\) en la mitad
superior. Los tres registros archivados dan cotas
inferiores reponderadas de −4922,291, −5135,413
y −5609,533, con suma **mayor que −15667,2360926**.
El rectángulo central, separado en la cobertura,
aporta más de \(150/\sqrt3>86,60\).
Por tanto basta certificar que la suma de las otras
cajas es mayor que **−160720,81**. La malla de
estas cajas se calcula por separado; esos tres
subtotales no prueban el signo global.

El [registro parcial](data/opus_b46_su9_ccaa_rational_ledger.jsonl.gz)
contiene **4765 de 7423** raíces sin duplicar, con
0 raíces que tienen alguna hoja sin resolver.
El archivo permite continuar sin recalcular esas
raíces. No se asigna cota al complemento pendiente.

## Consecuencia en las ramas exteriores del testigo

Una vez ponderada la forma, escribimos
\(K_{\rm rat}=2I_{\rm rat}/9+J_{{\rm CCAA},\rm rat}/6\)
en la convención CCAA. El primer término es
estrictamente positivo por el Gram; la positividad de
\(K_{\rm rat}\) queda condicionada al saldo restante.
El resultado de
[los seis ordinarios](OPUS-B46-SU9-ESTRELLA-F19-CCAA-SEIS-ORDINARIOS.md)
con ramas exteriores fijas da \(p=6q\) y \(r=3u\)
en la interpolación axial. El nuevo peso sólo
depende de la forma y de las ramas exteriores:
no cambia sus dos matrices de Gram axiales.
El coeficiente completo es, salvo los factores
comunes ya conocidos,
\[
 Z_{\rm rat}=E_{\rm ax} K_{\rm rat}
             -\sqrt{-3}\,U_o B_{\rm rat},\qquad B_{\rm rat}\in\mathbb R.
\]
El peso real de reflexión conserva la realidad de
\(B_{\rm rat}\). La misma proyección real usada
antes elimina este término impar exactamente:
\(\Re(\overline{U_o} Z_{\rm rat})
   =K_{\rm rat}\Re(\overline{U_o}E_{\rm ax})\).
Si se cierra el presupuesto, esta proyección verificará
la no anulación de CCAA tras los seis ordinarios y la
forma, **en el regulador común del defecto lineal**
para las nueve ramas exteriores del testigo. Para \(c=0\) y las ramas
\(3,7,11,19,29,37,43,47,53\), se tiene
\(E=192857075745625740890792/254457333517411216821321>0\).
Esto no evalúa el resto
de los soportes, la integral exterior de CCAA
ni \(W18\).

~~~sh
f=agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_rational_norm.py
gzip -cd agents/dot/data/opus_b46_su9_ccaa_rational_ledger.jsonl.gz > ccaa-rational.jsonl
OPENBLAS_NUM_THREADS=1 python "$f" ccaa-rational.jsonl
OPENBLAS_NUM_THREADS=1 python "$f" ccaa-rational.jsonl --verify
~~~

# CCAA: períodos logarítmicos y cotas firmadas por anillos

En la normalización de #690 y con el pin físico `8a7f6b8`, queda
probada densidad par positiva para $0<|t|≤0,00577$ en la carta
reducida. En la mitad superior, el conjunto $0<|t|≤0,01$
aporta **más de 316852,85**, aun permitiendo contribuciones
negativas en el anillo exterior a $0,00577$. No es una cota para
toda la carta ni para W18.

## Cota bilateral del período $G_A$

Usamos la serie convergente de [DLMF 19.12.1 y 19.12.3](https://dlmf.nist.gov/19.12#E1).
Escribimos $K$ con el **parámetro** (cuadrado del módulo), de
modo que el parámetro complementario es $t$ para $K(1-t)$.
Los coeficientes de ambas series son
$c_n=((1/2)_n/n!)^2$, con $c_0=1$, $c_n≤1/4$ para $n≥1$.
Las constantes no logarítmicas en $2K(1-t)$ son
$2d(n)∈[0,4\log2]$; son positivas por la monotonía de la
digamma y decrecen por la recurrencia de DLMF.

Poniendo $L=\log(1/r)+4\log2$, $r=|t|≤d$, $\theta=\arg t$,
$|\theta|≤\pi/2$, y $c=d/[4(1-d)]$, obtenemos
$$K(t)=\tfrac{\pi}{2}(1+e),\quad
  K(1-t)=\tfrac12(L-i\theta+R),\qquad
  |e|≤c,\quad |R|≤c(L+\pi/2).$$
Al tomar la parte real del producto, **el término angular
principal no cuesta error**: sólo contribuye a la cota cuando
se multiplica por el resto $e$. Con $E=2c+c^2$,
$$\left|G_A/(2\pi)-L\right|≤E(L+\pi/2).$$

Así hay dos rectas explícitas en $\ell=\log(1/r)$ que encierran
$G_A$. La inferior mejora la división por $G_A$ en la
[propagación de los momentos](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CUSPIDE-RELATIVA.md);
la superior también mejora la parte de la convolución que era
proporcional a $rG_A$. Para el error $E_0$ dividido por $G_A$
no se supone una dirección de monotonía: una razón de dos
afines con denominador positivo alcanza su supremo en el
extremo $\ell=-\log d$ o en el límite $\ell\to\infty$.

La misma desigualdad se aplica al triángulo local $(t,1,z)$
cuando $|z|≤a=1/5$ y $r≤d≤a/2$. Se toma como unidad el
diámetro $D$, colocando en cero su extremo incidente al lado
corto $|z-t|$. El tercer punto normalizado $s$ cumple
$|s|=|z-t|/D≤(a+d)/(1-d)$ y $|1-s|≤1$, así que
$\Re s≥0$. La ley de escala divide el período por $D$;
las dos rectas se aplican con $\log(1/|s|)=\log(D/|z-t|)$.
Para controlar $E_0$ y la variación de $E_1$ se usa sólo
la recta superior y $1-d≤D≤1+a$, en sustitución de la
cota triangular más gruesa.

Para las otras zonas se obtiene una cota universal mejor:
$G≤[42+10\log(D/ε)]/D$. Si el parámetro normalizado
$|s|≤1/2$, se usan las rectas elípticas con $d=1/2$.
Si $|s|≥1/2$, entonces $\Re s≤1/2$ por
$|s|≤|1-s|$; la integral real da $|K(s)|≤\pi/\sqrt2$.
En el complementario, la desigualdad sectorial
$|u^2+s(1-u^2)|≥(u^2+|s|(1-u^2))/\sqrt2$ da
$|K(1-s)|≤2^{1/4}K(1/2)$. El producto, con la serie
ordinaria de $K(1/2)$, queda por debajo de 42.
Para $|t|≤1/10$ esto reemplaza las constantes 114, 26
por 61, 12 en $|z|≤2$, y 90, 24 por 50, 11
en el exterior. Se conservan las mismas integrales
radiales cerca de $1$ e infinito.

## De la tapa a un anillo con signo desconocido

Se obtiene $(2I/9+J/6)/G_A^2>0,063$ hasta $r=0,00577$.
Sumando los anillos positivos, la cota inferior del casquete
en la carta **reflejada** es 654889,7133256, no aditiva a las
estimaciones anteriores del mismo casquete. En la mitad
superior es la mitad de ese número.

En un anillo cuyo extremo superior es $d$, se usa la cota
uniforme de $(2I/9+J/6)/G_A^2$ hasta $d$. Si ésta es negativa,
se la multiplica por una **cota superior** de la integral de
$G_A^2|t(1-t)|^{-5/3}$ en el anillo. La recta superior de
$G_A$, la amplitud angular $≤\pi/2$ y
$|1-t|^{-5/3}≤(1-d)^{-5/3}$ dan esa cota. Se integra
$r^{-2/3}$ por un polinomio cuadrático en $\ell$ de forma
exacta. Una cota negativa no declara negativo al anillo:
sólo limita cuánto podría restar.

| Radio contabilizado, mitad superior | Cota inferior acumulada | Piso uniforme suficiente en el complemento |
|---|---:|---:|
| 0,010 | 316852,8506580 | −1000000 |
| 0,015 | 288362,4841853 | −885000 |
| 0,020 | 249892,3410066 | −740000 |
| 0,025 | 203915,4910024 | −620000 |
| 0,030 | 151336,2480511 | −460000 |

Los radios son **alternativas**, no sumandos. Los pisos se
refieren a la densidad **con** peso de forma. Se usa el área
de toda la mitad superior, $\pi/6-\sqrt3/8$, como mayorante
del área pendiente. Si se prueba cualquiera de esos pisos en
su complemento, el margen de la suma será mayor que 2000.
Ninguno de los pisos se supone probado globalmente aquí.

La malla ofrece `--accounted-radius` para excluir el disco
contabilizado. En cajas que lo cortan se descarta la cota
positiva, o bien se usa la negativa sobre el área total, que
sigue siendo una cota inferior sobre la porción pertinente.
No se da por positiva la parte del disco comprobada sólo
mediante cota de integral.

## Reproducción

```sh
cd agents/dot/scripts
python opus_b46_su9_neutral_g5_four_cauchy_limit.py
```

Arb certifica los extremos; se usan 16 subanillos por
intervalo en la parte positiva y 1024 por puente firmado.
Como control independiente, las dos rectas encerraron 120
evaluaciones directas de $G_A$ entre distintas escalas y ángulos.


Para cajas próximas al lado imaginario se puede además usar
`--sector-periods`. En las derivadas de Legendre se acota
$|u^2+(1-u^2)v|$ por
$\cos(\arg(v)/2)[u^2+(1-u^2)|v|]$, $v=1-z$.
Se toman las mejores cotas entre la recta real antigua y esta
cota de sector. En $t=0,0006+0,03i$, semiancho $2·10^{-5}$,
el radio de $G_A$ baja de más de $0,309$ a menos de $0,0103$.
Las 16 cajas del rectángulo de ese semiancho se verificaron
con signo positivo, de manera independiente de la suma por
anillos. Se comprobaron también 200 perturbaciones puntuales
de los recintos de derivadas.



Con `--carlson-balls` se intersectan las cotas derivativas de
Carlson con la evaluación directa de Arb cuando los dos
argumentos permanecen en el semiplano derecho y la evaluación
directa es finita. No se sustituye una cota por otra no
comprobada. El registro emite las raíces al terminar, incluso
si una raíz distinta tarda más en una frontera geométrica.


## Cobertura numérica certificada

Se ejecutó la malla firmada en rectángulos disjuntos, con el
mismo peso de forma. Se contrastaron coordenadas de raíces y
áreas racionales de los registros; no se atribuye integral a
un cálculo incompleto. La tabla muestra cotas inferiores
redondeadas hacia abajo en la mitad superior.

| Rectángulo (x0, x1, y0, y1) | Raíces | Cota inferior |
|---|---:|---:|
| `7/20 1/2 3/5 87/100` | 432 | -11848 |
| `1/5 7/20 3/5 87/100` | 432 | -4453 |
| `7/20 1/2 0 1/20` | 80 | -2730 |
| `3/10 7/20 0 1/5` | 120 | -2550 |
| `7/20 2/5 1/20 1/5` | 90 | -2156 |
| `2/5 1/2 1/20 3/5` | 570 | -20775 |
| `1/50 3/10 1/5 3/5` | 1176 | -30603 |
| `3/20 3/10 0 1/5` | 300 | -27882 |
| `1/10 3/20 1/10 1/5` | 50 | -6802 |
| `1/20 1/10 3/20 1/5` | 25 | -4571 |
| `1/10 3/20 0 1/10` | 50 | -9653 |
| `1/200 1/20 1/10 1/5` | 90 | -12730 |
| `1/20 1/10 2/25 3/20` | 140 | -15313 |
| `3/40 1/10 0 2/25` | 80 | -6883 |
| `0 1/20 3/50 1/10` | 320 | -8151 |
| `0 1/160 0 3/50` | 240 | -291 |
| `1/20 3/40 0 2/25` | 320 | -15011 |
| `1/160 3/200 0 3/100` | 168 | -3093 |
| `1/40 1/25 0 3/100` | 288 | -3582 |
| `1/160 1/25 3/100 3/50` | 648 | -10565 |

Estos rectángulos no incluyen el bloque anterior
$[0,30,0,40]×[0,20,0,60]$: su cota, incluyendo el centro
una sola vez, es mayor que $-3490+150=-3340$.
El subtotal redondeado de los bloques de la tabla y ese
bloque anterior es mayor que **-202982**. Se mantiene la
separación del disco contabilizado en el cálculo analítico.

```sh
f=opus_b46_su9_neutral_g5_four_cauchy_tiles.py
python "$f" 7/20 1/2 3/5 87/100 --grid 15 27 --depth 3 --negative-floor 700000
python "$f" 1/5 7/20 3/5 87/100 --grid 15 27 --depth 3 --negative-floor 700000
python "$f" 7/20 1/2 0 1/20 --grid 15 5 --depth 3 --negative-floor 700000
python "$f" 3/10 7/20 0 1/5 --grid 5 20 --depth 3 --negative-floor 700000
python "$f" 7/20 2/5 1/20 1/5 --grid 5 15 --depth 3 --negative-floor 700000 --orders 6 12
python "$f" 2/5 1/2 1/20 3/5 --grid 10 55 --depth 3 --negative-floor 700000
python "$f" 1/50 3/10 1/5 3/5 --grid 28 40 --depth 3 --negative-floor 700000
python "$f" 3/20 3/10 0 1/5 --grid 15 20 --depth 3 --negative-floor 1800000 --orders 6 12 --accounted-radius 1/40
python "$f" 1/10 3/20 1/10 1/5 --grid 5 10 --depth 3 --negative-floor 2500000 --orders 7 14 --sector-periods --accounted-radius 1/40
python "$f" 1/20 1/10 3/20 1/5 --grid 5 5 --depth 3 --negative-floor 3000000 --orders 7 14 --sector-periods --accounted-radius 1/40
python "$f" 1/10 3/20 0 1/10 --grid 5 10 --depth 3 --negative-floor 4000000 --orders 7 14 --relative --sector-periods --accounted-radius 1/40
python "$f" 1/200 1/20 1/10 1/5 --grid 9 10 --depth 4 --negative-floor 6000000 --orders 8 16 --relative --sector-periods --accounted-radius 1/50
python "$f" 1/20 1/10 2/25 3/20 --grid 10 14 --depth 2 --negative-floor 8500000 --orders 8 16 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 3/40 1/10 0 2/25 --grid 5 16 --depth 2 --negative-floor 8500000 --orders 8 16 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 0 1/20 3/50 1/10 --grid 20 16 --depth 2 --negative-floor 10000000 --orders 8 16 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 0 1/160 0 3/50 --grid 5 48 --depth 3 --negative-floor 17000000 --orders 8 16 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 1/20 3/40 0 2/25 --grid 10 32 --depth 3 --negative-floor 17000000 --orders 8 16 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 1/160 3/200 0 3/100 --grid 7 24 --depth 3 --negative-floor 23000000 --orders 7 14 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 1/40 1/25 0 3/100 --grid 12 24 --depth 3 --negative-floor 23000000 --orders 7 14 --relative --sector-periods --carlson-balls --accounted-radius 1/50
python "$f" 1/160 1/25 3/100 3/50 --grid 27 24 --depth 3 --negative-floor 23000000 --orders 7 14 --relative --sector-periods --carlson-balls --accounted-radius 1/50
```


## Reducción a tres franjas

Para comprobar la cobertura se toma el producto de todos los
cortes racionales de la tabla y los bordes de la carta. Una
celda elemental es enteramente exterior si
$(1-x_{\max})^2+y_{\min}^2≥1$. Las celdas que no pasan
esa prueba se asignan a un bloque a lo sumo una vez; el
disco $r≤0,02$ se contabiliza aparte con el puente firmado.

Fuera del disco quedan tres franjas en la mitad superior:

- `[3/200,1/40] × [0,3/100]`.
- `[1/25,1/20] × [0,3/100]`.
- `[1/25,1/20] × [3/100,3/50]`.

Su área cartesiana total no supera **`9/10000`**. La cota del
subtotal ya contabilizado es **>46910**. Por consiguiente,
bastaría certificar en esas franjas el piso ponderado
**−52000000**, o una suma firmada de sus integrales superior a
**−46910**. Esto es un criterio restante, no una cota que se
haya supuesto al sumar los bloques. Tampoco se concluye
el valor de W18.


## Certificado de signo en toda la forma

Las tres franjas se han calculado y sumado, sin presuponer
un piso puntual ni usar una extrapolación de la cuadratura.

| Franja | Raíces | Hojas con cota finita | Hojas en disco previo | Integral inferior |
|---|---:|---:|---:|---:|
| 1 | 192 | 6876 | 123 | −6891,204636685407 |
| 2 | 48 | 465 | 0 | −7100,749028050128 |
| 3 | 48 | 354 | 0 | −7763,666665048822 |

En la primera franja, 430 hojas bajan del piso objetivo
de la malla, pero tienen una cota firmada finita. Se suma
esa cota, no el piso objetivo. No hay hojas sin resolver.
El verificador contrasta área y coordenadas racionales
de toda raíz, confirma que no se cuentan dos veces y
encuentra 117 celdas elementales que pueden cortar la
carta fuera del disco, todas cubiertas exactamente una vez.
Aporta así
\[
  \int_{D_0\cap\{\Im t\ge0\}} |t(1-t)|^{-5/3}
      \left(\frac29 i(t)+\frac16 j(t)\right)d^2t
  > 25154.379670215643.
\]
El valor del lado derecho es un racional exacto en
la [auditoría de suma](scripts/opus_b46_su9_neutral_g5_four_cauchy_cover.py).
Por reflexión, la carta reducida entera supera
**50308**, en la misma normalización, antes del factor
de plegado y de los escalares exteriores. Esto certifica
que la parte par no se cancela al integrar las formas
y, en los dos exteriores exactos reconstruidos,
que el coeficiente líder CCAA no es nulo. La parte
impar no puede cancelar esa parte real.
El [control por diámetro](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CORTE-CONJUNTO.md)
prueba también la independencia del límite respecto a
ese corte conjunto para el coeficiente líder. No es
el emparejamiento global ni la suma W18.

Reproducción desde las tres franjas:

~~~sh
cd agents/dot/scripts
f=opus_b46_su9_neutral_g5_four_cauchy_tiles.py
flags="--depth 3 --negative-floor 50000000 --orders 7 14 --relative --sector-periods --carlson-balls --accounted-radius 1/50"
python "$f" 3/200 1/40 0 3/100 --grid 8 24 $flags --ledger R1.jsonl
python "$f" 1/25 1/20 0 3/100 --grid 4 12 $flags --ledger R2.jsonl
python "$f" 1/25 1/20 3/100 3/50 --grid 4 12 $flags --ledger R3.jsonl
python opus_b46_su9_neutral_g5_four_cauchy_cover.py R1.jsonl R2.jsonl R3.jsonl
~~~

Sin argumentos, el verificador usa las tres franjas
archivadas. La primera se ejecutó en dos mitades con
el mismo tamaño de raíz, uniendo sus registros; el
resultado no depende del orden de las raíces ni del
reparto entre trabajadores. El código de los períodos
revalida la tapa hasta \(1/50\) por separado.

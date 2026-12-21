# CCAA: una tapa analítica mayor y carta radial relativa

Resultado en la normalización de #690, pin físico `8a7f6b8`.
La densidad par antes del peso de forma supera
$0,208\,G_A^2$ en todo el casquete reducido $0<|t|≤0,00126$.
La cota de la **integral** en la carta reflejada es **201185,4315696975**;
en la mitad superior es >100592,7157848487. Esto reemplaza la
tapa $|t|≤0,0005$ y su cota, no se suma a ellas. No fija el signo
del complemento ni el coeficiente W18.

## Mayorantes analíticos

Escribimos $r=|t|$, $a=1/8$, $r≤d≤a/2$, y especializamos a
$d=0,00126$ al final. Para $|z|≤a$, $|z-t|$ es el lado corto de
$(t,1,z)$ y el diámetro $D$ verifica $1-d≤D≤1+a$.
En la [estimación triangular](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CASQUETE-EFECTIVO.md)
se puede usar directamente $(70+22\log(D/|z-t|))/D$ en esa
zona. Así se conservan mejores constantes cerca de las ramas
que se juntan.

- **$E_0$.** Se escala $z=ru$ en $|z|≤a$ y se mayoriza la masa
  del núcleo $|u|^{-5/3}|u-t/r|^{-2/3}$ mediante la beta compleja
  exacta $B_{\mathbb C}(1/6,2/3)$. Para el logaritmo positivo en
  $|u-t/r|$, fuera del disco de radio $1/2$ basta $\log 2$;
  dentro se usa $|u|≥1/2$ y una integral radial logarítmica.
  En $a≤|z|≤2$, salvo el disco de $1$ de radio $1/4$, se tiene
  $|z-t|≥(1-d/a)|z|$, $|z-1|≥1/4$ y el mayorante radial de
  orden $|z|^{-7/3}$, con logaritmo truncado en $|z|=1$.
  Cerca de $1$ y fuera de $2$ se mantienen los mayorantes
  previos. Esto da $r^{1/3}|E_0|≤A(d)+B(d)\log(1/r)$.
- **Variación de $E_1$.** Se divide el término geométrico en
  $|z|≤2r$, $2r≤|z|≤a$ y $|z|≥a$. En el disco escalado
  se aplica el mismo mayorante triangular y la cota de los
  productos radiales por capas; la integral del logaritmo
  centrado es $9\pi/2$. En el segundo anillo $|z-t|≥r$
  y $|z-1|≥1-a$. En la parte exterior a $a$ reaparece la
  integral radial de orden $7/3$ con logaritmo, más las
  zonas de $1$ e infinito que ya estaban separadas. La
  convolución no cambia. A $d=0,00126$ resulta
  $|E_1(t)-E_1(0)|<231,934$ uniformemente.
- **Norma $I$.** La suma de cuatro cuadrados
  $I/G_A^2=\sum_{a,b}|p_a^T W p_b|^2$ permite conservar sólo
  el cuadrado regular–regular. Se acota su entrada $11$
  por debajo, y se restan los dos términos $01$ y el $00$
  en valor absoluto. El período singular ya no deteriora
  esta cota.

Las constantes se propagan a $2I/9+J/6$ como en el
[límite previo](OPUS-B46-SU9-ESTRELLA-F19-CCAA-LIMITE-FIRMADO.md).
La razón $(A+B\ell)/(\ell-2)$ disminuye con $\ell$ y
$r^{2/3}(A+B\ell)$ crece en el intervalo radial usado;
por ello la evaluación en $d$ sirve para **todo** $r≤d$.
La integral se acota sumando anillos, con
$G_A≥2\pi(\ell-2)$. No se extrapola una evaluación puntual.

## Contornos certificados con perturbación relativa

En una celda de Voronoi de referencia ponemos
$u_0=z-b_0$, $A_0=u_0/d_0$, y en la celda fija evaluamos
$A=(z-b)/d$. Se tiene $\Re A_0≤1/2$ y, para $0<x≤1$,
$|1-xA_0|/x≥|1-A_0|≥\max(|A_0|,1/2)$.
Entonces
$$\left|\frac{x(A-A_0)}{1-xA_0}\right|
 ≤\frac{2|b-b_0|+|d-d_0|}{|d|}.$$
La condición implementada es que el lado derecho sea menor que
$1/4$, y que $|d/d_0|≥3/4$ (igual para el otro lado).
En particular $1-xA$ continúa en el plano cortado, incluso
cuando el semiplano derecho no alcanza a contenerlo.

Para el disco complejo de cuadratura, si la deriva del contorno
es $m<|u_0|/8$, la perturbación adicional de $d(1-xA)$ es ≤$xm$.
Antes de ella su módulo es ≥$(9/16)x|u_0|$, y el factor
normalizado tiene módulo ≥$3/8$. Después, el módulo normalizado
es ≥$7/24$ y también ≥$x|u_0|/(4|d|)$.
El código usa la constante algo menor $1/4$. Así se justifican
el disco analítico, la rama de Taylor y los mayorantes de los
dos períodos interiores por integración de $x^{-1/2}$ y
$x^{1/2}$. Se conservan las comprobaciones del logaritmo normal
en cada interfaz y el emparejamiento de hojas.

En la evaluación de Carlson que ya no quede en el semiplano,
$$|s+v|≥\cos(\arg v/2)(s+|v|),\qquad s≥0.$$
Se toma el mínimo certificado del coseno para los dos factores.
La pérdida elevada a $5/2$ o $7/2$ cubre la integral de la
derivada de $R_F$ o $R_D$, respectivamente. El corte principal
se excluye también en la primitiva por series: la ruta recta
$1-xA$ arranca en 1 y no cruza ese corte.

## Reproducción

```sh
cd agents/dot/scripts
python opus_b46_su9_neutral_g5_four_cauchy_limit.py
python opus_b46_su9_neutral_g5_four_cauchy_stokes.py --certify-jumps
python opus_b46_su9_neutral_g5_four_cauchy_stokes.py --check
f=opus_b46_su9_neutral_g5_four_cauchy_tiles.py
python "$f" 24/25000 26/25000 33/50000 37/50000 --grid 40 40 --depth 1 --relative
python "$f" 299/1000000 301/1000000 409/1000000 411/1000000 --grid 20 20 --depth 1 --relative
python "$f" 341/250000 359/250000 141/250000 159/250000 --grid 24 24 --depth 1 --relative
```

La ruta relativa usa órdenes 12, 24. No se cuenta una caja de
nuevo por estar también dentro del casquete analítico.

| Rectángulo (orden de los comandos) | Hojas positivas | Cota inferior ponderada, media carta |
|---|---:|---:|
| Cerca de 0,001+0,0007i | 1639 | 47,091459488861 |
| Cerca de 0,0003+0,00041i | 403 | 0,344899677599 |
| Cerca de 0,0014+0,0006i | 579 | 33,429766148404 |

El primero cruza el nuevo radio y el segundo queda dentro: se
usan como controles independientes, no como sumandos íntegros.
El tercero queda completamente fuera y su cota sí se puede
sumar a la de la tapa en la **misma** media carta. Ningún
bloque dejó hojas abiertas. A modo de control de implementación,
se encerraron 160 perturbaciones puntuales de Carlson en
sectores, y seis pares de momentos radiales en el plano
cortado coincidieron con cuadratura independiente.

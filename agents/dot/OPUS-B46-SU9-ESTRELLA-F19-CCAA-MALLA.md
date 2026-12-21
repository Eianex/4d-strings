# B46 SU9: malla adaptativa para la pieza par CCAA

Pin físico: Opus-high `8a7f6b8`, sector W18 de #690. Se prueba el
signo de la **densidad** y se acumulan cotas de la integral, usando el
certificado de [interfaces holomorfas](OPUS-B46-SU9-ESTRELLA-F19-CCAA-SALTOS.md).
No se presupone que cualquier parte de W18 restante tenga ese signo.

## Geometría exacta y suma de las cotas

Para $t=x+iy$, la media carta por conjugación es
$0≤x≤1/2$, $y≥0$, $(1-x)^2+y^2≤1$.
En una caja racional $[a,b]×[c,d]$ dentro de $[0,1/2]×[0,1]$,
los valores extremos de la última forma cuadrática son
$(1-b)^2+c^2$ y $(1-a)^2+d^2$.
Se descartan cajas exteriores salvo conjuntos de medida cero.
El corte circular no se aproxima con una decisión en el punto medio.

Cada evaluación usa Arb a 96 bits sobre toda la caja y el peso
$|t(1-t)|^{-5/3}$. El parámetro puede cruzar el borde circular: el
integrando de la carta es válido a ambos lados, y el recinto se aplica
a su restricción. Para una densidad positiva se suma la cota por el
área sólo si la caja está enteramente en la carta y fuera de la tapa.
Para una densidad sin signo seguro, una cota negativa multiplicada por
el área **total** también acota por debajo la integral sobre cualquier
porción de la caja. Un fallo sin cota se registra como no resuelto, nunca
como una contribución nula. Se redondea hacia abajo cada cota de integral
a un entero en unidades de `10^-12`, antes de sumarlas.

El rectángulo de la sesión anterior se excluye partiendo primero en sus
cuatro bordes racionales; la tapa analítica se reconoce por el máximo
exacto de `x²+y²`. Una caja positiva que cruza la tapa no recibe crédito
en la suma. El script comprueba la partición de área racional y permite
exportar cajas pendientes (`--holes`), sin tratar los resultados
guardados como insumos de un nuevo certificado. Las cajas cerradas
comparten bordes de medida cero.

## Mejor mayorante para las funciones elípticas

Para $u$ y $v$ en el semiplano derecho, $|s+u|≥|u|$ y
$|s+u|≥s+λ$ si $s≥0$ y $λ≤\operatorname{Re}u$.
En la derivada de $R_F$ respecto de $u$ aparecen exponentes
$(3/2,1/2,1/2)$ en $(s+u,s+v,s+1)$, con prefactor $1/4$.
En $R_D$ son $(3/2,1/2,3/2)$, con prefactor $3/4$.
Uniformemente en el segmento de perturbación se pueden sacar
potencias $p$ y $q$ de las cotas inferiores de $|u|$ y $|v|$.
El resto, con exponente total $h>1$, se integra exactamente:
$\int_0^∞(s+λ)^{-h}ds=λ^{1-h}/(h-1)$.
Tomar el mínimo entre las cotas válidas conserva el rigor y deja
de penalizar con $λ$ los factores grandes en dirección imaginaria.

También $|K'(z)|≤1/(2λ)$ para $λ=\min(1,1-\sup\operatorname{Re}z)>0$:
en la integral de Legendre se usa $u=\cosθ$ y
$\sqrt{1-u^2}≤1$. La integral restante de
$(λ+(1-λ)u^2)^{-3/2}$ en $[0,1]$ es $1/λ$.
El recinto de $E$ no cambia.

En $t=0,02205+0,01205 i$, una caja de semiancho $5×10^{-5}$
daba una cota inferior de $J/I$ por debajo de −143.
Los nuevos mayorantes dan $J/I>−0,706$ en la misma caja.
La mejora no se debe a aumentar el orden de cuadratura. En cambio,
contraer el vector $q$ en el punto medio de cada salto mejoró algunos
testigos puntuales pero ensanchó varios recintos de cajas; no se
adoptó para la malla. A $|t|≈10^{-3}$ queda pendiente cambiar la carta
radial: la condición de semiplano sobre toda la caja domina.

## Contabilidad e instrucciones de cálculo

Con `--negative-floor M` se permite detener una subdivisión si el
recinto está por encima de `-M` aunque no certifique signo positivo.
Se **suma** la cota negativa real obtenida, no se declara positiva la
caja. Esto permite probar una contribución integrada con un presupuesto
de errores, sin exigir un signo puntual en todo el dominio.
`--ledger` escribe un registro por caja raíz terminada y `--holes`
localiza las hojas donde no se obtuvo signo positivo ni cobertura
anterior. Si no se conoce de antemano el signo de las cajas restantes,
ni los subtotales positivos ni las cotas de los bloques resueltos
constituyen una cota global.

## Resultado cerca de la cúspide (sin contar la tapa)

El rectángulo $[0,022,0,024]×[0,012,0,014]$ queda enteramente dentro
de la media carta y fuera de la tapa $|t|≤0,0005$. Se certifican
400 hojas positivas sin subdivisiones extra, con integral ponderada
superior a **76,920377585365**. El mayorante nuevo para Carlson por sí
solo certificó las mismas 400 hojas con suma inferior
66,502497558275; la diferencia es de calidad del recinto, no de valor
físico.

```sh
cd agents/dot/scripts
f=opus_b46_su9_neutral_g5_four_cauchy_tiles.py
python "$f" 11/500 3/125 3/250 7/500 --grid 20 20 --depth 2 --workers 4
python opus_b46_su9_neutral_g5_four_cauchy_stokes.py --certify-jumps
python opus_b46_su9_neutral_g5_four_cauchy_stokes.py --check
```

## Cota firmada en un bloque mediano

Con los mayorantes anteriores (pin `c61a17c`) se completó el bloque
$[0,30,0,40]×[0,20,0,60]$ de la media carta, sin contar de nuevo el
rectángulo central ya demostrado. Una verificación de coordenadas
comparó las 1804 cajas raíz terminadas con el producto exacto de
los cortes racionales. No quedó ninguna hoja sin cota:
18 879 hojas con cota firmada, 788 positivas y 110 excluidas por
cobertura central, con área total `1/25`. La suma de los dos
subtotales no excluidos fue `−3489639541399336` en unidades de
`10^-12`: la integral del bloque sin el centro es **mayor que −3490**.
Es un débito acotado, no una prueba de que esa integral sea negativa.
Como test aparte, $[0,45,0,47]×[0,10,0,15]$ dio 1000 hojas positivas
e integral superior a 28,757494840530 con ese mismo pin.

Para reproducir **los enteros antiguos**, usar una copia temporal de
los scripts base y añadir el controlador de esta sesión; con los
mayorantes nuevos pueden variar el árbol y los subtotales.

```sh
f=opus_b46_su9_neutral_g5_four_cauchy_tiles.py
base=$(mktemp -d)
git archive c61a17c agents/dot/scripts | tar -x -C "$base"
cp "agents/dot/scripts/$f" "$base/agents/dot/scripts/"
cd "$base/agents/dot/scripts"
python "$f" 3/10 2/5 1/5 3/5 --grid 20 80 --depth 2 --workers 8 --negative-floor 250000
python "$f" 9/20 47/100 1/10 3/20 --grid 20 50 --depth 2 --workers 4
```

La cota firmada es mucho menor en magnitud que la positiva de la
tapa ya probada (más de 85 296 en la **media** carta). Pero ninguna
cota se atribuye al complemento aún no cubierto. Quedan el signo
integrado en toda la carta, la combinación con los otros bloques y
el coeficiente físico W18.

# W18: cotas de continuación después del promedio angular

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se estudia **la misma componente** del umbral, con
los mismos bloques internos y dos fermiones axiales.
Se deforma únicamente por el escalar de
Koba–Nielsen de la [trayectoria nula ya comprobada](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md).

Con `s=α′t²`, el factor adicional es holomorfo en s
en el interior de las configuraciones. En una
costura e de parámetro q, añade
`Re(s) K_e²/2` a la potencia del módulo de q,
no al modo angular. El término regular de ese
factor es liso con derivadas acotadas uniformemente
para s en compactos. En efecto, cada diferencia
tira atrás al producto de los q de su cadena por
una unidad holomorfa. El exponente de esa arista
suma los productos internos de los momentos del
subconjunto: `Σ_{i<j} k_i·k_j=K_e²/2`, pues
todos los momentos externos son nulos. La suma
por cada pierna es cero por conservación de
momento, de modo que el peso es proyectivo.

No se identifica esta familia escalar con la
amplitud física completa a momentos finitos:
no se añaden los términos de PCO de espacio-tiempo
que ésta puede requerir. Su valor en cero sí es
la misma integral de umbral del bloque fijado.

## Usar la potencia de cada modo, no sólo su suma

En una carta de cruces normales se factoriza,
para cada q, una potencia holomorfa de peso a y
otra antiholomorfa de peso b. En la notación de
[los cortes](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md)
el integrando radial tiene exponente a+b−2
contra dρ/ρ, y su modo angular es a−b.
Los bloques algebraizados son racionales por
factores comunes de diferencias con exponentes
racionales. Esas diferencias son monomios de
costura por unidades. La elección física de
hojas deja diferencia de exponentes entera para
cada par, y cada elección de corrientes PCO
sólo altera los exponentes derechos en enteros.
La fracción común de a y b en un corte S es
por tanto `Σ_(i<j∈S) R^{ref}_{ij} mod 1`.
El jacobiano de las coordenadas de costura da
un entero y no afecta esa fracción.
La rutina comprueba esta fracción también
contra los mínimos derechos no nulos enumerados.

Se redondea hacia arriba cada cota inferior de
peso dentro de esa clase módulo 1; sigue siendo
una cota componente a componente. Puede usarse
la cota derecha tras adaptar el picture: es el
mismo bloque derecho exacto antes de multiplicar
por el escalar. Las cotas genéricas en cada
divisor se usan simultáneamente en una esquina:
tras sacar los monomios comunes, las órdenes
a lo largo de los hiperplanos coordenados se
factorizan simultáneamente en las series
holomorfas y antiholomorfas.

El resto liso, incluyendo la partición de unidad,
debe aportar el modo -(a−b). Su coeficiente de
Fourier en `q=ρe^{iθ}` es `O(ρ^|a−b|)`: el
Taylor en q y conjugado a grados totales menores
que |a−b| no tiene ese modo. Con varios nodos
se puede restar ese Taylor por separado en cada
variable; las cotas de las derivadas mixtas
multiplican las ganancias. Por tanto **después**
del promedio hay una cota radial uniforme de
exponente

    2 max(a,b) − 2 + Re(s) K_e²/2.

En particular, los antiguos marginales de
pesos (1/2,3/2) aportan ganancia al menos **1**
en vez de 0 antes de la deformación. No se
supone que el primer modo compatible tenga
coeficiente no nulo.

La misma prueba funciona con el corte suave
sólo en ramas: en cada logaritmo del corte se
mantienen fijos los radios de la cadena y se
hace Taylor únicamente en los multiplicadores
lisos. Las derivadas angulares que sobreviven
cuestan las mismas potencias de radio, porque
la dependencia en los ángulos pasa sólo por la
unidad suave y las derivadas de la función de
corte son uniformes. La forma sin corte obtenida
por promedio coincide con el límite truncado
donde todos los exponentes anteriores son
positivos. En compactos de esa franja, la
mayorante sigue siendo integrable al insertar
potencias de logaritmos. Esto permite derivar en
s, o aplicar el teorema de Morera; la integral
define una función holomorfa de s.

Las fronteras de la prueba se calculan tomando
`min 2(2 max(a,b)−2)/|K_e²|` por cada signo de
K² en las 131 053 divisiones. Son fronteras de
una **cota suficiente**, no localizaciones de
polos. El censo da

| Familia de cortes | Límite para Re(s)<0 | Límite para Re(s)>0 |
| --- | ---: | ---: |
| Sólo los estrictos previos, sin mejora angular | −1/30 (100 cortes) | 1/48 (340 cortes) |
| Todos, después del promedio y redondeo | **−1/12** (4 cortes) | **1/12** (4 cortes) |

En la primera fila, los marginales excluidos
requieren Re(s)>0 para usar una integral sin
promedio. En la segunda, cada signo extremo
sale de cuatro pares de una F₆ con una C
axial, exponente ajustado 1/3 y $|K²|=8$.
El bloque de umbral tiene por tanto una
continuación holomorfa en **$|\operatorname{Re}s|<1/12$**.
La cota no fija el valor real de ese germen en cero.

```sh
PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_radial.py
```

La ruta por defecto toma las 18 piernas del
fixture de `8a7f6b8`, reconstruye el marco y
verifica su Gram y las 153 potencias de
referencia por monodromía antes de contar.
No recalcula los estados ajenos a esta
componente; `--rebuild` conserva la ruta de
reconstrucción completa.

## Una semirregión para cuadrar el valor real

La carta de [reflexión](OPUS-B46-SU9-ESTRELLA-F19-REFLEXION-G5.md)
tiene coordenadas $s_0=x_{10}$ y $x_2,…,x_9$
(se escribe $s_0$ para no confundirlo con la
variable cinemática s de arriba). Se puede tomar
la mitad $\operatorname{Im}s_0>0$ como dominio
fundamental fuera de un conjunto de medida cero.
Para cada corte invariante con ε positivo se
integra allí **dos veces** la parte real de la
densidad rotada, incluyendo el jacobiano de las
tres F fijas. Sólo después se retira el corte:
un dominio con borde podría romper el círculo
angular que elimina un modo marginal.

Además, en las cuatro parejas de índices
$j,11-j$ ($j=2,…,5$) se pueden tomar las
coordenadas $y_j=x_j$, $z_j=s_0/x_{11-j}$. La
reflexión sólo intercambia $y_j,z_j$ y conjuga.
Con $u_j=(y_j+z_j)/2$ y $v_j=(y_j-z_j)/(2i)$,
se convierte en conjugación de las nueve
coordenadas $s_0,u,v$. El jacobiano de área
desde $(s_0,u,v)$ a la carta antigua es

    4⁴ |s₀|⁸ / ∏_{j=2}^5 |z_j|⁴.

En $(s_0,y,z)$, además de $s_0≠0,1$, ningún y o z
es 0, 1 o $s_0$; no se repiten ni los y ni los z;
y se evita $y_jz_k=s_0$ para todo j,k. No se
eliminan divisores ni se asume positividad de
la parte real.

## Qué permite la franja para el cálculo

El germen coincide con las integrales absolutas
para s positivo suficientemente pequeño y con
el límite angular cuando s vale cero. En esta
familia no se agrega una constante de
sustracción al continuar. Si se quiere conservar
un valor real para s real, se toma la media
holomorfa de $e^{-iπ/6}I(s)$ y
$e^{iπ/6}\overline{I(\bar s)}$. En cero no cambia
el valor real que falta calcular. La trayectoria
de momentos no tiene por qué ser fija por la
reflexión para usar esta media.

Por ejemplo, con un disco de radio r dentro de
la franja y una **cota explícita** $M_r$ de la
función en su borde, se podría extrapolar desde
valores absolutamente convergentes $0<s_j<r/3$.
El error de interpolar en cero está acotado por

    M_r ∏_j s_j/(r−s_j)

por la fórmula integral de Cauchy para el resto.
Se tienen que sumar además los errores de cada
valor absoluto con sus pesos de interpolación.
Aquí no se calcula $M_r$ ni esos valores; no
sería lícito tratar un acuerdo entre mallas
como cota del error de extrapolación.

## Variante racional del corte explícito

Con las [normas proyectivas de los 64 divisores](OPUS-B46-SU9-ESTRELLA-F19-ORDEN-INTEGRACION-G5.md#corte-explícito-e-invariante-en-la-carta-de-ramas)
se puede prescindir de una frontera dura de
cuadratura. Para entero $m≥1$, se usa

    χ_ε = ∏_S H_S^(2m)/(H_S^(2m) + ε^(2m)).

Es un producto de funciones logísticas del
argumento de corte $\log H_S-\log ε$ y tiene
derivadas de cualquier orden acotadas en ese
argumento. Para ε fijo añade $2m$ a la potencia
radial de cada marginal. Las otras potencias
no empeoran, incluida una esquina donde varios
parámetros tiran atrás el mismo divisor.
Por tanto se puede integrar absolutamente a
umbral con este peso y aplicar Fubini.

El mismo Taylor angular demuestra que al
retirar ε da el valor prescrito. Para una tasa
se usa que $1-χ$ de cada factor y sus derivadas
logarítmicas están acotados por una constante
por $\min(1,(ε/H_S)^{2m})$. Para todo
$0<η<2m$ esta función es a lo sumo
$(ε/H_S)^η$. Al sacar unidades suaves y
restar los Taylor angulares se conservan
los demás exponentes positivos si η es
menor que la ganancia radial apropiada.
Así se recupera una tasa $O(ε^η)$ después
del promedio, con constante aún sin
cuantificar. Los 32 emparejamientos hacen al
peso racional exactamente invariante.

Para esta componente todas las fracciones de
los pesos de referencia por pares están en
$\mathbf Z/6$. La ganancia a umbral después del
promedio es por tanto al menos 1/3 en los
cortes estrictos: el mayor peso es >1 y
pertenece a esa rejilla. En los marginales ya
tratados la ganancia es 1. Además el censo de
la franja da $\delta≥|K²|/24$, donde δ es la
ganancia después del promedio en s=0. En
$|\operatorname{Re}s|≤σ<1/12$ queda por lo
menos $(1-12σ)/3$. Para el corte racional se
puede, en particular, usar **todo $η<1/3$ en
s=0** en la cota de error algebraica. Sigue
faltando su constante explícita.

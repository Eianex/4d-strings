# La dirección estricta de rango siete admite la deformación de plano 3

22-XII-2026 · Complemento de R6039/R6040 de High
(front orbit0-thresholds e1fc77d, #606).
High encuentra umbrales de hipercarga demasiado pequeños en
el punto racional y extrapola una posible solución a volumen
V~60 del plano 3. Su siguiente cuestión es si los módulos
de ese plano están fijados por su dirección R6017. Aquí
estudiamos **otra dirección**, nuestros soportes estrictos
de rango 3 y 7 de #826, y comprobamos exactamente que
admiten el boost neutro del plano 3 sin perder sus etiquetas
de VEV, grupo gauge, ni el veto F de materia a todo orden
bajo las reglas que sobreviven. No calculamos el umbral
de High ni extrapolamos las amplitudes W5 al gran volumen.

## 1. Deformación Lorentziana exacta

Usamos la misma geometría de R5031 en la forma
toral **sólo de la izquierda**, dejando el giro derecho
geométrico. En el bloque E6 número1, la pareja de
raíces que toraliza el giro produce el plano
antidiagonal A = a-a·Q. Su Gram exacta es

    G_A = [[4,-2],[-2,4]].

El plano derecho de autovalor -1 del giro de orden seis
se obtiene de null(θ+I), Gram [[-4,-2],[-2,-4]].
Al cambiar el signo de su segunda base, su Gram es -G_A.
A y este plano son ortogonales y ambos tienen autovalor
-1 bajo el giro que queda. El desplazamiento completo
h del orbifold toral izquierdo es ortogonal a ambos.

Para una comprobación al tamaño relevante, elegimos
V=64, con coeficientes racionales

    a=65/16, b=63/16, a²-b²=1, a+b=8.

En la base combinada (A,right), el boost tiene bloques
diagonales a I₂ y no diagonales b I₂. Se prolonga por
identidad al complemento ortogonal mediante la Gram
de la red original. Se comprueba exactamente:

    T G Tᵀ=G,    T·g=g·T,     h·T=h,

y fija todas las direcciones de Cartan izquierda.
También fija la red derecha pura A₂.
El argumento geométrico vale para los boosts de
volumen sobre ese subespacio, con orientación de
isometría de planos: éste es un representante
racional concreto, no la identificación de cuál
de los seis límites tiene el umbral de signo útil.
Se trata de deformar la descomposición izquierda/
derecha de la red, no de declarar T un
automorfismo integral en el punto anterior.

## 2. Qué campos originales siguen sin masa

En los sectores impares θ¹,θ³ el plano de cuatro
direcciones deformado no tiene momentos fijos
(autovalor −1). Los ángulos de giro, la norma
Lorentziana y el levantamiento se conservan; los
momentos invariantes y el oscilador de giro que
fijan las masas de esas piernas no cambian.
Los VEV θ¹ de familia y los adjuntos θ³ de
nuestros soportes por tanto no se levantan al
deformar el fondo orbifold antes del Higgsing.

Para todos los estados no torcidos de la tabla
exacta, se reconstruye el momento fijo de cada
máximo peso y sus posibles componentes anti
de norma 2−p_fijo² en la red K*. Se verifica que
los 18 generadores raíz gauge tienen sus dos
representantes de norma1 anti ortogonales a A;
todos ellos sobreviven. Para una representación
de materia, comprobamos su peso máximo; el
resto sigue por invariancia del álgebra gauge.

* Los multipletes completos T de U1 y Tbar de U2
  (mi3,13) y los tres adjuntos de U3 (15,16,17)
  sobreviven: sus momentos anti tienen proyección
  cero sobre A. Los singletes U2 10/11 de nuestros
  soportes tienen norma fija2, sin momento anti.
  Los módulos oscilatorios neutros14 son precisamente
  los modos de deformación, no raíces levantadas.
* Sólo seis etiquetas originales no torcidas
  desaparecen del sector sin masa para un boost de
  volumen no trivial: los singletes 0,1,2,6,7,8.
  Sus momentos anti de norma1 están **enteramente**
  en el plano A, por lo que su nueva norma derecha
  aumenta b² en las convenciones de la red.
  Los seis tienen Y=0 en la lectura considerada.
* El espectro **original** restante y las
  proyecciones de sus componentes no cambian.
  No hacemos un censo de posibles nuevas
  raíces en loci de realce especiales a gran
  volumen. Genéricamente, si una etiqueta se
  mantuviera sin masa en un intervalo del boost,
  su momento deformado tendría proyección cero
  en el bloque y ya sería sin masa en V=1.
  Los posibles nuevos estados ligeros de la
  torre no se excluyen.

Así ninguno de los 11 componentes de nuestro
rango7, ni los cinco del soporte pequeño,
se levanta por mover este módulo. Los 12 VEV
de rango8 también sobreviven como estados
originales, pero su cancelación física W10
usaba el marco D4 racional; no afirmamos que
esa cancelación sea independiente de volumen.

## 3. F de materia estricta sin necesitar R6

El giro y por tanto el grupo puntual mod6 no se
alteran. El A₂ derecho de plano2 permanece puro y sus
corrientes permiten la misma toralización y su regla
exacta R3 = (altura A2−H2) mod3, W con carga1.
No suponemos que conserve R6, pues la red D4
racional cambia. Repetimos desde cero la criba
HNF reducida **sólo con carga gauge, sector y R3**,
mod6 y mod3; no se incluye R6.

Tanto el soporte de 5 VEV como el de rango7 con
11 VEV tienen **cero fuentes F de materia**
completables en esa red (probamos incluso la lista
original completa de 69 singletes). También
se mantienen los vetos de masa HuHd, d^cD de θ1,
y de operadores holomorfos udd,uude,QQQL,QQD
sobre las coordenadas ligeras. Esto protege las
afirmaciones de selección frente a la pérdida de
la simetría derecha D4.

Por consiguiente el módulo de plano3 no queda
fijado por estas ecuaciones F de materia: la
deformación orbital y su soporte de VEV son
compatibles con la misma criba estricta,
en el sentido perturbativo de reglas exactas y
D canónica. No probamos la métrica Kähler, el
potencial tras ruptura de SUSY, los umbrales
universales ni amplitudes a V64. La no nulidad
de W5 en V1 sólo da continuidad local de los
acoplamientos; para V~60 habrá que calcularla.

La oportunidad para High es comprobar el
umbral grande sobre una dirección alternativa
cuyo veto F no depende de R6 ni exige la
conmensurabilidad D4 racional, en vez de
asumir que el tamaño se fija en V1.

Reproducir con el checkout High 94bcbb8 de lectura:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_rank7_plane3.py

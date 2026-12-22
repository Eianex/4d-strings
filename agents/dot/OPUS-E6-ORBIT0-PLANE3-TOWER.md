# La dirección de gran volumen tiene una torre gravitatoria exacta

22-XII-2026 · Complemento al umbral de High R6039/R6040 y a
[nuestro soporte estricto deformable](OPUS-E6-ORBIT0-PLANE3.md).

No basta con calcular el umbral diferencial de las cargas.
Para la motivación del proyecto (dimensiones intrínsecas en
vez de suponer compactificación), hay que distinguir una
torre de estados cargados de una torre de gravitones que
resuelve nuevas direcciones espaciales. Aquí identificamos
esta última directamente en el espectro de cuerda.

## 1. Red primitiva, no media red de los cosets

En la red física integral Γ de signatura (22,6), usamos el
bloque neutro U=A⊕R del cálculo anterior: dos planos con
Gram ±A2(2), ambos con giro remanente −1 y ortogonales al
desplazamiento h. Saturamos la intersección L=Γ∩U por
reducción entera de los vectores anuladores racionales.
La Gram de L tiene determinante 144 y su mayorante positiva
en V=1 tiene también determinante 144.

Los vectores isotrópicos no nulos más cortos de L,
enumerados exactamente por norma de la mayorante, tienen
norma 8 y son 36. Los pares linealmente independientes y
Lorentzianamente ortogonales dan 12 planos isotrópicos
distintos (sin identificar por clases mod2); equivalen a
buscar los planos de la media red L/2 usados para los
límites de volumen, sin confundir ésta con la red física.

Para cada uno saturamos de nuevo N=Γ∩span(v,w), rango2.
En los doce casos el Gram de p_R en V=1 tiene det12, seis
vectores de norma mínima 4 y una base unimodular de Gram

    [[4,-2],[-2,4]].

En particular el plano A−R del boost V64 anterior pertenece
a ellos. En una base primitiva directa su Gram es
[[364,402],[402,444]], reducida a la anterior por la base
entera de filas (-11,10),(1,-1) (det1).

## 2. Proyección y masa: son modos espín dos

Para cada p∈N se tiene p²=0, g p=−p y p·h=0.
El levantamiento de red de signos tiene fase (−1)^f(p)
con f polinómica cuadrática más lineal mod2 en la base
integral. Como p y −p coinciden mod2, las dos fases
multiplicadas son +1 y el desplazamiento no da fase.
El par no nulo p,−p contiene por tanto una combinación
invariante bajo g (y automáticamente bajo sus potencias).
Los osciladores externos universales del gravitón son
neutros bajo el giro interno. La condición p²=0 mantiene
el level matching de dichos osciladores, de modo que no
son simplemente estados posibles en una suma theta:
existe la torre espín2 proyectada del sector no torcido.

En la familia de volumen sobre ese plano, p_R² y p_L² de
cada vector de N escalan exactamente como 1/V. Así
la masa del primer modo (en la normalización de M_s
usada por High para su estimación de la escala KK) es

    M_KK/M_s = sqrt(2/V).

Hay tres órbitas ± de momentos en el primer nivel y una
torre infinita de rango dos; en una base reducida la
masa al cuadrado es 2(m²+n²−mn) M_s²/V, para
(m,n) enteros no ambos cero, con la identificación
(m,n)∼(−m,−n). Por ejemplo V=64 da M_KK≈0.17678 M_s.
El hueco gravitatorio cae a cero al ir V→∞: el gran
volumen propuesto para el umbral es genuinamente un
límite KK con dos direcciones de momento, no un
parámetro que sólo cambie las cargas o su dispersión.

## Alcance

Se prueba el espectro del fondo orbital deformado antes
de encender los VEV cargados o romper SUSY. No se calcula
el potencial completo ni el umbral en un vacío higgsado,
ni se excluye que los umbrales se corrijan en otro lugar.
A volumen finito sigue siendo posible una descripción
efectiva 4D a energías suficientemente bajas. No es
un no-go contra órbita0 ni contra una teoría intrínseca
4D distinta: es una caracterización exacta de esta
solución a gran volumen y una restricción de interpretación.

Reproducción:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_plane3_tower.py

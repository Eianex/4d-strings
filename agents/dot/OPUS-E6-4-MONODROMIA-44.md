# Cuarta monodromía de E6⁴ (44 vectores): índice SM y soporte D/F

22 diciembre 2026. Seguimiento #606/#798/#818, High e026bf84 (R6023).
Se trata de la primera marca de la monodromía 4, det S=1296,
órbita de seis planos, raíces ortogonales a K (6,72,72,72),
D1 ordenado (3,3,12,12). No es la marca hermana de 50 vectores
que investiga High, ni R5031 (32 vectores).

## Cartan y prueba de conjugación

3K tiene filas (3,6,6,6,3,0;0¹⁸) y (0,0,0,3,0,3;0¹⁸).
Se toraliza un A2 de Coxeter en bloque 0 y dos en el retorno
del par 2/3 (mismo método de cociclo exacto que #818).
El bloque exterior E6 se reemplaza por ω con λ=(0,2/3,0,4/3,0,0).
A diferencia de la tercera monodromía, aquí el desplazamiento
antiguo toca E6, en dos valores distintos: (0,1/6,1/6,0,0,0)
o el doble. Se comprueba cada uno por separado: las dimensiones
de los seis autoespacios de fase son (16,9,18,8,18,9);
el endomorfismo Killing/doble polo del subálgebra fija tiene
espectro {6:8,3:8}, luego dos A2, semisimple de rango cuatro.
Es la misma clase exterior de orden seis de Kac, con el único
nodo de coeficiente 3 de E6^(2). Véase [Draper–Viruel, §5.1](https://arxiv.org/abs/1207.6690).
La subred E6 es primitiva (Smith todos 1), su complemento
det=3 y el índice de extensión 3. La diferencia de signos en
el complemento es un coborde de toro de denominador 18,
y el carácter residual ternario se absorbe por la inversión
exterior, como en la prueba anterior de monodromía 3.

Se comparan las ocho clases y seis sectores conservando
las cargas del Cartan espectador (el Cartan antiguo interior
del E6 sí cambia al conjugar). Las 48 distribuciones con
espín derecho coinciden. N=1, tensor de anomalías de rango
14 nulo. 44 vectores: SU(3)_1 × SU(3)_2^4 × U(1)^4.
420 componentes Weyl de una helicidad, incluidos 44 gauginos;
por sectores (160,81,0,179,0,0). El motor modular numérico
comprueba las proyecciones enteras; toda la aritmética de
raíces, caracteres, cargas y minimización es exacta.

## Hipercarga

21.120 etiquetas de inclusión: 2.640 por desplazamiento.
360 pasan el índice no abeliano, 312 pasan los primeros
momentos y **las 312 también pasan la distribución SM completa**.
El algoritmo afín de #816 da 2.664 nodos de decisión.
El algoritmo exhaustivo que conserva el mapa afín (como #818)
da los siguientes mínimos de norma, sin cota de denominador:

| k3,k2 | kY mínimo | Inclusiones | mínimos por inclusión |
|---|---:|---:|---:|
| 2,2 | 10/3 | 48 | 25 |
| 2,3 | 10/3 | 48 | 25 |
| 2,6 | 10/3 | 48 | 25 |
| 3,2 | 3 | 48 | 36 |
| 3,2 | 10/3 | 48 | 1 |
| 2,2 | 10/3 | 24 | 60 |
| 2,3 | 10/3 | 24 | 60 |
| 2,6 | 10/3 | 24 | 60 |

Total 9.696 puntos mínimos etiquetados. 144 carecen de
fraccionarios eléctricos singletes de color; 96 satisfacen
Q_el+trialidad/3 entero en **todo** el espectro sin masa
(incluidos bosones). De estos 96, 48 tienen (k3,k2,kY)=(2,2,10/3),
los otros 48 (2,6,10/3).

A norma arbitraria, 72 de las 312 inclusiones no admiten ni
cargas eléctricas integrales para los singletes de color. Para
las otras 240 hay una hoja afín que sí las admite, de 34.224
hojas examinadas. Prueba: sea A t+c el vector de Y+w/2 de los
singletes de color; existe t real con A t+c entero si y sólo
si z·c entero para cada z en el núcleo entero de A^t.
Una reducción entera unimodular de filas da exactamente
los generadores de ese núcleo. La imagen del mapa racional
sobre el toro es un subtoro conexo cerrado, cuyo anulador
es precisamente el núcleo. Este criterio no impone norma
ni confunde integridad de singletes con la condición más
fuerte de trialidad de todo el espectro.

## Un soporte físico distinto que evade la restricción D de R5031

Se elige (0,0,1,0,1,1), color factor 3 conjugado y débil 2
regular, numeración desde cero de los cinco factores de la
reconstrucción. Las coordenadas de Y en la base fija son

    (0,-5/3,-1/2,-1/3,-2/3,3/2,-1,-1,1,0,0,0,0,0).

El índice firmado SM se comprueba directamente y todos los
estados sin masa obedecen la integridad eléctrica-trialidad.
k3=k2=2, kY=10/3. Ahora los singletes de SM con T8≠0 del SU3
débil tienen ambos signos: en θ¹ hay nueve de -2, en θ³ seis
de +2 y tres de -2. Esta diferencia es real respecto a R5031.

Siete valores esperados de módulo cuadrado igual, con
cargas en la base de 14 Cartans (cada uno es un singlete SM
de multiplicidad una, no un peso cero de un multiplete
no trivial):

| sector, plano si U | carga |
|---|---|
| U3 | (0,0,0,0,0,0,0,0,0,0,0,0,1,0) |
| U3 | (0,0,0,0,0,0,0,0,0,0,0,0,0,1) |
| U3 | (0,0,1,0,0,1,1,0,0,0,0,0,0,0) |
| U3 | (0,-1,0,0,1,0,1,0,0,0,0,0,0,0) |
| U3 | (0,0,0,0,0,0,0,0,0,0,0,0,-1,-1) |
| θ³ | (0,1,-1,0,-1,-1,-1,0,1,0,0,0,0,0) |
| θ³ | (0,0,0,0,0,0,-1,0,-1,0,0,0,0,0) |

La suma de las siete cargas es cero, rango cinco, no hay
FI anómalo (traza nula). No hay dos componentes con mismo
sector/espín separadas por una raíz: los D fuera de Cartan
también son cero en la métrica canónica. T8 de los dos
campos θ³ es +2,-2 respectivamente. Se dejan intactos color,
SU2 débil e Y, se rompen cinco direcciones de Cartan.
Siete pares de raíces no tienen transiciones hacia ningún
estado a partir de los VEV y por tanto sobreviven; no se
identifica aún toda el álgebra residual (posibles bloqueos
diagonales). El módulo de los valores esperados es libre.

Además, **F de materia se anula a todo orden del
superpotencial perturbativo de árbol por una condición
necesaria de momento H**, sin ajustar coeficientes.
Los siete campos tienen R2=0, sum R_i=-1 y R_i≤0
(R_U3=(0,0,-1), R_θ3=(-1/2,0,-1/2)).
En N puntos con dos fermiones y un bosón en picture -1,
la condición exige que ∑R+(1,1,1) sea suma de N−3 vectores
unidad con signo. Si R2 suma cero, su componente es +1
pero la suma total es 3−N; la norma L1 excede N−3
en al menos dos unidades. Esto veta todos los monomios
sólo de VEVs. Una fuente F externa de R2 fraccionario
falla integralidad, otra con R2=0 falla el mismo argumento.
Única clase restante R2=−1: 48 componentes U2. Las 48
cargas están **fuera del espacio racional de rango cinco
generado por todos los VEV**, así que ninguna puede tener
completación gauge a ningún grado. Se excluyen todos los
F de materia sin suponer cancelaciones entre amplitudes.

No es aún un vacío seleccionado: D se comprobó canónico,
no toda la métrica de Kähler; no se fija el módulo ni los
F de moduli no perturbativos; falta álgebra residual
completa, masas, Yukawas, estabilidad de protón y unificación.
No se afirma que la compatibilidad con tres familias
derive D=4. Siguiente paso: matriz de masas y veto bariónico
en este soporte, comparando con R6019 de High.

## Reproducción

Con src de Opus-b 3080cb02 y agents/dot/scripts en PYTHONPATH:

    python agents/dot/scripts/opus_e6_monodromy4_equivalence.py
    python agents/dot/scripts/opus_e6_monodromy4_toral.py /tmp/e6-m4.pkl
    python agents/dot/scripts/opus_e6_monodromy4_hypercharge.py /tmp/e6-m4.pkl --output /tmp/e6-m4-scan.pkl
    python agents/dot/scripts/opus_e6_monodromy4_norm.py /tmp/e6-m4.pkl /tmp/e6-m4-scan.pkl
    python agents/dot/scripts/opus_e6_monodromy4_integrality.py /tmp/e6-m4.pkl /tmp/e6-m4-scan.pkl
    python agents/dot/scripts/opus_e6_monodromy4_flat.py /tmp/e6-m4.pkl

Los pickles son salidas locales de confianza, no entradas externas.

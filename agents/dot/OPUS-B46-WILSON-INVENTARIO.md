# B46: hipercargas arbitrarias e inventario de orden dos (#654)

**18 diciembre 2026, 16:07 UTC.** Pin `c61a430`.
Continuación de [la proyección](OPUS-B46-WILSON-PROYECCION.md).
La traza de hipercarga no basta por sí sola para excluir otras Y.
Aquí se amplía al Cartan completo y se abre un censo finito
de alternativas. No se afirma que la regla de cuatro se deduzca.

## 1. No basta cambiar la Y del candidato

Reproducimos las 144 trazas de masa cero y las dos proyecciones
del candidato anterior. En las clases no triviales del centro
de SU(3), extraemos caracteres por el peso exterior del sexteto,
luego del triplete, y el mayor peso de cada SU(2). La reconstrucción
de todos los pesos en esas dos clases es exacta.

Las dos opciones de signos tienen el mismo contenido bruto
con centro de color no trivial, contando fermiones izquierdos:

| SU(3), SU(2) heredado, SU(2)' extra | copias |
|---|---:|
| (3,2,1) | 6 |
| (3,1,2) | 6 |
| (3bar,1,1) | 3 |
| (6bar,1,1) | 3 |

El otro SU(2) tiene raíces de norma 1/3 y nivel 6.
No hay otro factor de color en el álgebra, ni
dobletes con el color conjugado. Elegir el SU(2) extra
o el diagonal tampoco crea nuevos antitripletes.
Los tres antitripletes tienen exactamente la misma
carga de todos los Cartan fuera de SU(3). En el orden
original de I (índices 0...5), esa proyección es

* signos (-,+): (u=(1/3,0,1/3,-2/3,0,1/3));
* signos (+,-): (u=(-2/3,0,1/3,-2/3,0,1/3)).

La traza T de **todos** los fermiones izquierdos,
en las dos opciones, satisface exactamente

`T = -36 u`.

Cualquier generador Y que conmute con SU(3) tiene
coeficientes cero en los índices 1,4, incluso si
se rompe uno o ambos SU(2). Luego
`Tr Y = T·Y = -36 Y(u)`. La condición necesaria
de hipercarga no anómala **implica Y(u)=0**:
no puede dar ni -2/3 ni +1/3. No depende de fijar
Y de los dobletes, ni de la elección de débil.
Además, aun permitiendo Y anómala, las tres copias
no se pueden repartir entre dos hipercargas distintas.
La rotura de otras simetrías no cambia las cargas
de los campos bajo una Y preservada.
Es un no-go del espectro perturbativo **de este punto**
y del color existente, no de otras deformaciones
o mecanismos no perturbativos.

## 2. Censo completo de las clases de Wilson de orden dos

En cada uno de los doce planos de B46, calculamos sobre F2 el
núcleo conjunto de (θ-1) y (k-1) en Γ/2Γ.
Tiene dimensión 6 y las seis filas del I fijo son independientes
módulo 2 y lo generan. Por tanto **todas** las clases B mod 2Γ de
desplazamientos A=B/2 que conmutan con ambas rotaciones se
representan por A=x·I/2 (x en {0,1}^6), incluso si se parte de
un desplazamiento con parte derecha. Hay 64 clases incluyendo
la trivial; ningún nuevo representante derecho. La norma B²
es divisible por 4 para todas, pues I=A2(2)^3; 2A² es par
(condición de nivel para el desplazamiento solo).
Las clases se reparten según el número de rectas con x no cero:
1,9,27,27 respectivamente para 0,1,2,3 rectas.
En cada coset quiral las dos rectas noabelianas conservan 6 raíces
si x=0 en esa recta, y exactamente 2 si no. No es una afirmación
sobre raíces de sectores nuevos ni sobre posibles realces.

## 3. Ventana exacta de momentos fijos

Se deja intacta una recta de color de las dos originales, se
elige cualquiera de las parejas de raíces débiles heredadas
que sobreviva, y se prueban los dos caracteres de la línea
mod 2 (uno si trivial). Para los sectores θ² y θ²k se usa
el espacio fijo L, un retículo primitivo del padre.

Por ser A fijo, `L_A = { λ+m A : λ∈L, m=0,1,
A·λ+m A²/2 ∈ Z }`. Para un candidato de momento en I de carga
q, sea `P=q-(2+3e)h` (e=0,1) antes de la torsión,
`Z=2P·L` y `b=B·L mod 2` en la base de L.
Z es integral. Sobre las filas anteriores al desplazamiento,
la dualidad es equivalente a Z mod2=0 o b. Para la clase
añadida, cuando A² es par, basta `2P·A - e t = 0 mod2`
con t=0,1 la fase cuántica. Si A² impar y b no nulo, hay
que sumar Z_i para cualquier i con b_i=1; si b=0 no hay
clase añadida. La fórmula da idéntico resultado que construir
explícitamente Γ_A y sus dos espacios fijos para A=b3/2 y
A=(b3+b5)/2, ambos caracteres.

El censo de cargas es completo para **momentos en I**:
q-(2+3e)h∈I*, q²≤2/3 y ≤1/3. Se enumeran exactamente
las coordenadas de 3q por bloques A2. Como G_ii=4,
`|q_i|²≤4q²≤8/3`, de modo que |3q_i|<5.
Se exigen los tres pesos de un antitriplete familiar
y peso cero bajo la raíz débil superviviente.
No se afirma que cada peso permitido sea un estado
ni que una proyección bajo el grupo completo lo conserve.

## 4. Resultado en los 12 planos

720 configuraciones etiquetadas por plano:
8 cosets, 2 elecciones de color entre rectas originales,
45 (A, raíz débil, carácter) por cada una. No se
identifican configuraciones físicamente equivalentes.
Las 8640 dan cero rebanadas completas de antitripletes
en θ². En θ²k:

| Desplazamiento en débil | fase t | 0 rebanadas | 1 | 2 |
|---|---:|---:|---:|---:|
| no | 0 | 1152 | 1152 | 0 |
| no | 1 | 288 | 1440 | 0 |
| sí | 0 | 864 | 1120 | 320 |
| sí | 1 | 1440 | 608 | 256 |
| total | | 3744 | 4320 | 576 |

Cada rebanada son los tres pesos de un antitriplete con
idéntica carga fuera de color. Sólo 576 (48 por plano)
superan este filtro necesario de dos rebanadas; todas
rompen al menos la recta débil original a un A1.
En θ² la conclusión está restringida a momentos en I;
no se han contado los momentos transversales ni las
proyecciones de los grupos de esas alternativas.
El candidato anterior pertenecía a las 576, y falló
después. Hay que resolver las trazas no cíclicas para
las restantes, no declarar 576 teorías físicas.

## 5. Segunda alternativa proyectada: dos rebanadas zurdas, pero vectorlike

Plano 0, coset 0, A=(b2+b3+b5)/2, t=0, débil
r=(0,0,-1,1,0,0). Es otra de las 576 etiquetas.
Las 216 restricciones binarias de lift dan rango 34
y solución. Los tres padres cíclicos cierran <2.5e-13;
semillas con rangos 431/432,255/256 y soporte 216,128,
54 trazas no cíclicas cierre <5e-14 y soporte exacto.
Tras fijar una fase real por una inserción de orden dos,
sólo dos normalizaciones pasan los doce caracteres.
CPT y las 216 identidades cúbicas GS pasan en ambas.

| opción | componentes sin masa | raíces | Q en θ | antitripletes izquierdos en θ²k |
|---|---:|---:|---:|---:|
| A | 864 | 10 | 6 | 0 |
| B | 576 | 14 | 0 | 6 |

En B las dos cargas fuera de color son
(q0,q2+q3,q5)=(-2/3,2/3,1/3),(1/3,2/3,1/3),
tres antitripletes en cada una, ambos de helicidad izquierda.
**Pero no hay ningún índice quiral de Cartan**:
para todo vector de seis cargas, m(q)=m(-q) contando
fermiones izquierdos. De hecho se restaura un A2 extra
en la recta abeliana. No hay manera de hacer un espectro
quiral subdividiendo sus representaciones por un generador
Cartan; toda representación compleja viene con su conjugada.
La opción A sí es quiral (20 pesos con índice no cero)
pero no tiene las dos rebanadas en θ²k.
La posibilidad física de que ambas rebanadas tengan
la misma helicidad no se debe confundir con un índice quiral.

## 6. Fase cuántica independiente de θ

En el mismo segundo A, conservando t_k=0, se añade
la fase cuántica t_θ=1 al generador θ. La regla de
desplazamiento espacial es
`(j+3e)h+(j t_θ+e t_k)τ` antes de proyectar al espacio fijo.
Las ventanas de θ²k no cambian (j=2 es par). La
proyección sí cambia. Tres padres cierran <2.5e-13,
54 trazas <7e-14 y soporte exacto. Dos normalizaciones
pasan todos los caracteres, CPT y GS; 864 componentes
y 10 raíces en ambos casos. Cada opción conserva seis
Q y **sólo una** rebanada de tres antitripletes izquierdos.
La traza vuelve a alinearse con su carga fuera de color,
T=-36 u, u=(q0,0,1/3,1/3,0,1/3), q0=-2/3 o 1/3.
Cualquier Y no anómala les da de nuevo Y=0.

Ambas fases de θ con t_k=0 están por tanto examinadas
para ese A. Quedan las otras elecciones del censo; no se
extrapola la alineación T=-36u a ellas sin prueba.

## Reproducción

```sh
export PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts
python agents/dot/scripts/opus_b46_even_inventory.py
python agents/dot/scripts/opus_b46_even_hypercharge.py
python agents/dot/scripts/opus_b46_even_alternative.py
```

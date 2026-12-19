# B46: todas las combinaciones de líneas de Wilson de orden dos (#654)

**18 diciembre 2026, 18:07 UTC.** Pin `c61a430`.
Continuación de [equivalencias y cierre de una línea](OPUS-B46-WILSON-EQUIVALENCIAS.md).
El cierre anterior sólo cubría un desplazamiento de orden dos.
Aquí se amplía al grupo abeliano de desplazamientos de exponente
dos, permitiendo su torsión discreta mutua y sus dos caracteres
cuánticos independientes frente a θ y k. Se conserva el color y
la raíz débil heredados, h de los ocho cosets quirales admisibles
y k=θ³_L con desplazamiento inicial 3h.

## 1. Sólo tres generadores independientes

El núcleo conjunto mod 2 de θ−1 y k−1 es exactamente I/2I.
En el marco anterior (I=A_2(2)^3), las tres líneas tienen
índices (0,5), (1,4), (2,3). En los ocho cosets quirales,
las líneas 1,2 tienen las seis raíces originales de SU(3).
Si se conserva todo un SU(3) de color, ningún vector de
desplazamiento puede tener clase binaria no nula en esa
línea. Conservar una pareja débil exige una condición
lineal adicional en la línea débil. Por tanto el espacio
binario de Wilson tiene dimensión máxima **tres**.

Se comprueba que las simetrías propias de la sesión
anterior son transitivas sobre las seis elecciones
de color (1 o 2) y pareja débil (tres por color).
Así basta fijar color 1, raíz débil con carga
(0,0,-1,0,0,0) y trabajar en
V=span_F2{b0,b3,b5}. Los símbolos b_i son las filas
de la base original de I del motor, no la base de
la etiqueta h de Opus. Hay siete subespacios de
dimensión dos y uno de dimensión tres.

## 2. Plegado multigenerador y torsión discreta

Para B_i en I, independientes módulo 2Γ, sea A_i=B_i/2.
Sea C una matriz de fases en {0,1/2}, definida módulo 1, con

    C_ii = A_i²/2,
    C_ij+C_ji = A_i·A_j.

Entonces el retículo plegado es

    Γ_W = { λ + Σ m_i A_i : λ∈Γ, m_i∈{0,1},
            A_i·λ + Σ_j m_j C_ij ∈ Z para todo i }.

Las condiciones sobre C son las de norma par e
integralidad mutua: al desarrollar el cuadrado de
λ+Σm_i A_i, las condiciones de la fase cancelan
los términos mixtos y diagonales módulo 2. Cambiar
m_i por m_i+2 se absorbe en λ, porque B_i∈Γ
y B_i·A_j∈Z. Las elecciones C de fuera de diagonal
representan las 2^(r(r−1)/2) fases discretas.
Esto incluye todas las torsiones del grupo puro de
traslaciones de exponente dos de esta forma.

Para construir el retículo de modo efectivo, definimos
J=B G mod2, y buscamos filas R_i de Γ con J R^t=1 mod2
(posibles por la unimodularidad de Γ y la independencia
de B). Las filas de 2Γ y de 1−J^t R generan el núcleo viejo;
se añaden las filas A_i+(2C)^t_ij R_j.
Se obtiene la base por HNF tras multiplicar todo por dos.
Se verifican Gram entera y par, determinante absoluto uno,
I⊂Γ_W, θ y k enteros y conmutantes. Para cada r=2,3
las fases independientes de θ,k son vectores
t_θ,t_k∈F2^r; su representante de desplazamiento es
t R. No exigimos que R sea puramente izquierdo: el
carácter cuántico está definido por el emparejamiento
con A_i, y el motor de trazas contempla su proyección fija.

El resultado son 14 geometrías etiquetadas de rango dos
y ocho de rango tres, con los determinantes del I fijo:

| rango | det 1728 | det 432 |
|---:|---:|---:|
| 2 | 5 | 9 |
| 3 | 2 | 6 |

## 3. Censo directo de las ventanas necesarias

Se recorren todos los 13824 h=a·I/6 admisibles
de los cosets quirales. Para cada retículo, las
restricciones de los once elementos no triviales de G
agrupan exactamente los h en 32 firmas cíclicas;
cada firma está en un único coset modulo I*.
Para θ² y θ²k se reconstruyen los espacios fijos
de Γ_W, y se comprueba la dualidad del momento
en I directamente, con enteros (multiplicando
los emparejamientos por 12). Se exigen los tres
pesos de un antitriplete familiar y el peso débil
cero, con norma no superior a 2/3 y 1/3 respectivamente,
como en las sesiones anteriores. No se presupone que
pasar el filtro equivalga a tener un estado físico.

| rango | 0 rebanadas θ²k | 1 | 2 |
|---:|---:|---:|---:|
| 2 | 317952 | 331776 | 124416 |
| 3 | 387072 | 331776 | 165888 |

No hay ninguna rebanada completa en θ² con momento
en I (esto **no** excluye los momentos transversales).
Tampoco aparecen tres rebanadas en θ²k. Las etiquetas
de la tabla cuentan h y t_k, antes de t_θ; la fase
t_θ da respectivamente factores 4 y 8 adicionales.
El número total de etiquetas de rangos dos y tres
es **10 174 464**. Las 4224 etiquetas reducidas
que pasan el filtro de dos rebanadas (incluido t_θ)
no son necesariamente estados ni modelos.

## 4. Teorema de eliminación por reflexión de norma cuatro

Este censo revela una razón estructural para que no
disminuya det I más allá de 432. Sea B una clase en
W que tenga un representante de norma 4. El giro
racional

    s_B(p) = p - (p·B) B/2

es una reflexión ortogonal puramente izquierda, conmuta
con θ y k y deja intactas las cargas de los otros
bloques. Si W tiene rango al menos dos dentro de V,
interseca el plano abeliano span{b0,b5} en una clase
no nula. Cualquiera de las tres clases no nulas de
A2(2)/2A2(2) tiene un representante de norma 4.
Se elige B allí. Así la reflexión también fija los
vectores de raíz del color y débil ya elegidos.

**Prueba de que elimina una línea.** Se puede tomar B=B_1
como primer generador. Para p=λ+Σm_i B_i/2 de Γ_W,
la norma par exige C_11=1/2. La condición de fase da
B·λ ≡ Σ_j (2C_1j) m_j mod2. Por tanto

    p·B ≡ m_1 + Σ_(j>1) c_j m_j  mod2

para ciertos c_j, pues A_1·B=2. En la clase de 2s_B(p)
módulo 2Γ se resta precisamente (p·B) B. El componente
m_1 desaparece como variable independiente, mientras
los demás componentes siguen siendo libres. El nuevo
espacio de clases tiene rango r−1. Como B∈I⊂Γ_W,
p·B es entero, de modo que siguen siendo coordenadas
semi-integrales. Se reescribe el retículo reflejado
en base HNF y se repite. Una línea única de norma
cuatro también se puede eliminar (si está en el débil,
se usa b3, que deja fija la raíz elegida).
Una clase restante de norma ocho, soportada en débil
y abeliana, no se elimina por este argumento.

Comprobación exacta en los 22 retículos: las matrices
de reflexión preservan separadamente Gram izquierda
y derecha, conmutan con los dos giros y reducen el
rango de residuos en uno en cada paso. Se construye
explícitamente una matriz de cambio de base integral
unimodular al padre Γ o a un único plegado de orden
dos. Los cinco de rango dos y dos de rango tres con
det1728 se eliminan por completo. Los otros nueve y
seis se reducen a un plegado de norma ocho. No se usa
una isometría impropia del espacio derecho: éstos son
cambios puramente izquierdos.

**Importante:** eliminar una línea geométrica no basta
para eliminar sus fases. Por ejemplo si t_θ y t_k no
coinciden, tras la reflexión puede quedar un medio
desplazamiento independiente en k. Hay que transportar
el par completo de desplazamientos y comparar datos
cíclicos, no sólo el retículo.

## 5. Las fases restantes ya estaban en el censo anterior

Se transportan los dos desplazamientos afines por
las mismas reflexiones y se compara su restricción a
cada retículo fijo del grupo (módulo 1, en unidades
enteras de 1/24). Esto conserva las trazas cíclicas
y los soportes afines de las semillas no cíclicas.
El certificado exacto de rango uno de la sesión anterior
se aplica a las clases relevantes, porque se trata de
una isometría que no cambia la rotación ni el espacio
de semillas. Las opciones de normalización son las
mismas; no se presume identidad de álgebras de operadores.

Las 10 174 464 etiquetas colapsan a **256 claves**.
De ellas 224 aparecen directamente en las claves del
censo anterior de cero/una línea. Las otras 32 parecían
nuevas, todas con retículo Γ tras eliminar las líneas.
Las simetrías que conservan las dos fuerzas las agrupan
en dos familias (24 y 8 claves). Se leen explícitamente
como k=θ³_L con desplazamiento 3h+b3/2;
dos representantes de h en la base de Opus son
(2,1,5,4,2,1) y (0,4,0,2,0,3).
En ambos se comprueba además la proyección cíclica
completa de θ²: cierre <2.5e-13, las doce trazas
y las intersecciones de padres coinciden, no hay
fermiones sin masa en θ².

Finalmente se aplica **la misma eliminación** a todas
las líneas únicas de norma cuatro del censo anterior.
Se comparan las claves con orientación de color/débil
fijada. El conjunto resultante es **exactamente igual**
al conjunto de 256 claves de rangos dos y tres.
También las 32 aparentes novedades estaban ya allí:
eran fases de una sola línea de norma cuatro, no
nueva geometría ni nueva información espectral.

Por tanto no es preciso extrapolar la cancelación
de momentos transversales: todas las claves equivalen
a casos ya examinados en las dieciocho clases anteriores.
La prueba precedente incluyó el índice completo de θ²
y, para las tres clases relevantes, las 54 trazas no
cíclicas, las semillas de dimensión exactamente uno,
todas las opciones de normalización, CPT y GS.

**Cierre:** en esta rama B46 no hay dos tipos netos
de antiquark con las fuerzas heredadas para ninguna
combinación independiente de líneas de Wilson de
orden dos, con el k, h y lifts estipulados. No hay
rango cuatro posible con esas fuerzas. No es un cierre
de desplazamientos de exponente cuatro o superiores,
de líneas impares, de otros k o lifts, de h no quirales
en el padre, de realces de color fuera de las líneas,
ni de otras geometrías de moonshine. No es una
derivación de D=4 ni un resultado de masas físicas.

## 6. Reproducción directa de dos plegados múltiples

Como prueba independiente de la comparación de claves,
se construyen de nuevo los tres padres cíclicos y las
54 trazas no cíclicas para dos ejemplos de dos rebanadas:

* Rango dos: X=(b5,b3), 2C=(1,1;1,1),
  a=(0,0,1,0,0,4), t_k=t_θ=(0,0).
* Rango tres: X=(b5,b3,b0), filas de 2C=(1,0,0),
  (0,1,1),(1,1,1), a=(0,0,1,0,0,2),
  t_k=(1,0,1), t_θ=(0,0,0).

Ambos pasan las 216 ecuaciones de lift (rango 34)
y la prueba exacta de dimensión uno de las semillas
por grafo de fases. Las 54 trazas cierran <9e-14;
las restricciones de soporte exactas y las intersecciones
de los padres cíclicos coinciden. Se proyecta cada
carácter de G y se comprueba CPT y GS.
Se transporta cada estado a un marco común de I con
las mismas reflexiones: las claves incluyen sector,
las seis cargas, todas las etiquetas fermiónicas y
la norma izquierda, sin promediar pesos.

En rango dos los dos espectros tienen 864 y 576
componentes; en rango tres 864 y 864. **Los dos
espectros completos de cada ejemplo coinciden
exactamente** con los dos del correspondiente
modelo de una línea, permitiendo permutar las
normalizaciones de las semillas. Esto comprueba
de forma directa el uso de las firmas de trazas.

## Reproducción

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts
python agents/dot/scripts/opus_b46_multi_even.py
python agents/dot/scripts/opus_b46_multi_reduce.py
python agents/dot/scripts/opus_b46_multi_new.py
python agents/dot/scripts/opus_b46_multi_direct.py
```

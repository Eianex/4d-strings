# B46: cierre del exponente cuatro y su combinación con tres (#654)

**18 diciembre 2026, 19:07 UTC.** Pin `c61a430`.
Continuación de [líneas múltiples](OPUS-B46-WILSON-MULTIPLES.md)
y [quiralidad transversal impar](OPUS-B46-WILSON-IMPAR-TRANSVERSAL.md).
Se conserva el color y un SU(2) de las raíces heredadas,
Y en I, el giro k=θ³_L con desplazamiento inicial 3h,
los lifts y el patrón geométrico B46. No se presupone
que toda geometría de orden cuatro sea nueva.

## 1. El núcleo binario controla todos los órdenes 2^s

En la red original, el núcleo conjunto de θ−1 y k−1
modulo 2 es I/2I. Si B es fijo modulo 2^s, se resta
un vector de I con su clase mod2 y se divide la
diferencia por dos en Γ. El cociente vuelve a ser
fijo modulo 2^(s−1). Por inducción todos los
desplazamientos de exponente potencia de dos
que conmutan con los giros tienen representante
puramente en I. No hay una fase derecha nueva
en esos exponentes.

Fijamos color línea 1 y raíz débil -e2 por las
isometrías propias previamente verificadas.
Una línea de orden cuatro es A=B/4 con
B=a b0+c b3+d b5, a,c,d modulo4.
La condición de nivel de la línea sola es
B² divisible por8, o

    a²+d²−ad+c² = 0 modulo2.

Primitividad modulo2 obliga a que c sea impar
y (a,d) no sea cero modulo2. Hay 24 clases
primitivas, 12 modulo signo. Por representantes
de menor norma en cada clase: seis con B²=8
y seis con B²=16. Son todos los casos compatibles
con conservar las raíces antiguas antes de
las proyecciones adicionales.

## 2. Fases cuánticas: cuidado con el orden del lift

Se reconstruye Γ_A par unimodular por HNF, y las
matrices T,K son integrales y conmutantes. El
orden cuatro de la línea permite quantum τ con
A·τ=1/4 modulo1. No basta tomar índices tθ,t_k
pares por el orden seis/dos de los giros: 6h
puede no pertenecer al retículo plegado.
Los desplazamientos son

    d_θ=h+t_θ τ,   d_k=3h+t_k τ.

Como A está fijo, el emparejamiento con la suma
de las seis imágenes de τ es 6/4 (mod1);
con la suma de las dos de k es 2/4.
Así las relaciones afines exigen

    B·6h + 6t_θ = 0 modulo4,
    B·6h + 2t_k = 0 modulo4.

La cantidad B·6h es par; la paridad de ambos
índices queda determinada por ella y hay dos
opciones por índice, separadas por dos. Se
examina esta elección completa (incluidos los
índices impares cuando hacen falta), no sólo
torsión trivial. La conmutación afín no introduce
otra fase sobre A fijo.

Para cada una de las 12 geometrías, los 13824 h
de la clase quiral se agrupan en 64 firmas
cíclicas, incluyendo el control de paridad.
Al contar las etiquetas de h,t_k y las ventanas
de antitriplete familiar débil singlete con
momento en I, se usa ahora q en unidades de 1/6
(no de 1/3): 2I⊂Γ_A aunque I no necesariamente
está contenido. Se exige el dual desplazado
exacto de cada retículo fijo. Los resultados son:

| B² mínimo | det I_A | 0 rebanadas θ²k | 1 | 2 |
|---:|---:|---:|---:|---:|
| 8 | 1728 | 41472 | 124416 | 0 |
| 16 | 432 | 82944 | 41472 | 41472 |

En ninguno aparece una rebanada completa de
antitripletes en θ² con momento en I. Se incluye
la otra fase tθ (factor dos) para un total de
663552 etiquetas y 768 claves cíclicas.

## 3. Una reflexión de norma general reduce toda geometría

Sea A=B/n de orden n, y B²=2nk con k entero
positivo. En los casos donde B/k también es
primitivo de orden k, la reflexión

    s_B(p)=p−(p·B)B/(nk)

lleva exactamente Γ_{B/n} a Γ_{B/k}.
En efecto, p=λ+m B/n y la condición de la fase
es B·λ+km=nℓ con ℓ entero. Al reflejar se obtiene
p'=λ−ℓ B/k; la condición de la nueva fase es

    B·λ/k−ℓ n/k = −m,

entera. El argumento inverso es el mismo pues
s_B²=1. La reflexión preserva las formas
izquierda/derecha, conmuta con θ,k y deja intactas
las raíces de color y la pareja débil elegida
(B es ortogonal a ellas).

Para las líneas de orden cuatro, las seis de
norma ocho se reflejan al retículo Γ; las seis
de norma 16 a un plegado de orden dos, de clase
B mod2. Se verifica exactamente el cambio de
base integral unimodular en los doce casos.

Pero los desplazamientos afines no deben
identificarse por la geometría sola. Se
transporta el par (dθ,dk) y se comprueba su
restricción a cada retículo fijo, con fases
en unidades de 1/96. Se obtienen 256 claves
canónicas: 112 coinciden con el censo anterior
de orden dos una vez reflejado, y **144 no**.
Las simetrías propias que dejan color y débil
dan doce componentes, seis de ellas nuevas.
Las 144 claves nuevas (248832 etiquetas)
están todas sobre geometrías de det I=432.
El cierre precedente de orden dos no las cubría
por sí solo.

## 4. Proyección transversal y de las nuevas semillas

Las seis clases nuevas tienen la misma
representante de Wilson x=(1,0,0,1,0,2),
con dos h etiquetados en la base original de
Opus (A y C), y las fases siguientes. Se
construyen los tres padres cíclicos, se
comprueba cierre <2.5e-13, intersecciones
cíclicas comunes, y se proyecta θ² por sus
doce trazas incluyendo momentos transversales.

| clase nueva | a de h | t_k,t_θ | rebanadas θ²k | índice anti3 débil singlete θ² |
|---:|---|---|---:|---:|
| 0 | A=(0,0,1,0,0,4) | 0,2 | 1 | 0 |
| 1 | A | 2,0 | 2 | -3 |
| 2 | A | 2,2 | 2 | +3 |
| 3 | C=(0,1,0,0,0,5) | 0,0 | 0 | +3 |
| 4 | C | 0,2 | 0 | -3 |
| 5 | C | 2,0 | 0 | 0 |

Los cuatro índices no nulos tienen la misma
carga fuera de color en este marco:
u=(-2/3,0,-1/6,1/3,0,-1/6).
No se supone que los momentos transversales
se cancelen. Sólo las clases 1 y 2 pueden
dar dos cargas netas distintas, pues las
otras no tienen simultáneamente una ventana
y un índice transversal positivo.

Para las dos clases críticas se resuelven
las 54 trazas no cíclicas. Lift compatible
216 ecuaciones mod2 de rango34. Los grafos
exactos de fases de las semillas dan de nuevo
dos componentes de 216/128 puntos y una
consistente en cada semilla; dimensión uno
exacta. Cierre <9e-14, soporte exacto,
doce caracteres en masa cero, CPT y 216
identidades GS. Cada clase admite dos
normalizaciones:

* Clase 1: dos espectros quirales, diez
  raíces y seis Cartans neutros, veinte
  pesos con índice, tres antitripletes
  de una sola carga u. T=-36u en ambas.
* Clase 2: una opción quiral de las mismas
  características, T=-36u; la otra tiene
  catorce raíces, seis Cartans y todos
  los índices de Cartan nulos (vectorlike).

La primera clase tiene en sus dos opciones
u=(-2/3,0,1/3,-2/3,0,1/3) y
(-2/3,0,-1/6,1/3,0,5/6); la segunda en
la opción quiral tiene u de la tabla.
Por tanto una hipercarga no anómala que
conmute con color (T·Y=0) da Y(u)=0,
aunque se cambie el débil. Las dos cargas
netas buscadas no aparecen.

## 5. Todos los grupos de exponente cuatro

En V=(Z/4)^3 se reduce modulo2 el grupo de
generadores primitivos de orden cuatro. La
condición de nivel obliga a que toda clase
no nula de esta imagen sea isotrópica para
q(a,c,d)=a²+d²−ad+c² sobre F2: c=1 y
(a,d) no nulo. La suma de dos de estas clases
distintas no es isotrópica (c=0, ab no nulo).
Por tanto hay a lo sumo una dirección
primitiva de orden cuatro. Los grupos
restantes son Z4×Z2^r, r=1,2.

Se enumeran exactamente los subgrupos de
V: 18 de tipo Z4×Z2 y tres de tipo Z4×Z2².
Para generadores A_i=B_i/n_i, n_i=4,2,…,
las fases C satisfacen las condiciones de
norma/simetría y n_i C_ij integral. Por cada
pareja hay gcd(n_i,n_j)=2 posibilidades.
Construcción HNF generalizada con el mapa
de fase a Z4×Z2^r y representantes de cada
carácter por recorrido de la imagen finita.
Se verifican unimodularidad, paridad y
rotaciones. Se transportan las fases con
la paridad apropiada en tθ,t_k para la
línea de orden cuatro y los caracteres
libres para las otras.

Como en el exponente dos, el subgrupo de
orden dos tiene rango ≥2 y encuentra una
clase de norma cuatro en la recta abeliana.
Se aplica su reflexión y se reconstruye
la clase de residuos modulo4. En los 60
retículos etiquetados se verifica de forma
exacta que elimina un factor dos en cada
paso (luego se aplica la reflexión
general de §3 y la de la nota previa).
El destino es Γ o un solo plegado par.

Se examinan 29 196 288 etiquetas de h y
fases cuánticas de esos grupos, y se
transporta el par afín completo. Las 256
claves canónicas resultantes son
**exactamente el conjunto de las 256 de
la línea única de orden cuatro**, no sólo
un subconjunto. No hay una firma nueva.
El no-go espectral se extiende por ello
a todos los grupos de desplazamiento de
exponente cuatro que preserven las raíces
y el Cartan heredados.

## 6. Exponente divisor de doce

El [argumento local a los primos 2 y 3](OPUS-B46-WILSON-IMPAR-TRANSVERSAL.md)
se aplica al plegado de exponente cuatro
también: a primo 2 sólo se ve Γ_E y a
primo 3 sólo Γ_O. El multiplicador de la
fase cuántica par debe ser ahora 9 (1 mod4
y 0 mod3), en vez de 3. La diferencia 8τ
es integral en Γ_E y 9τ empareja integralmente
con el plegado impar. Las ocho redes fijas
de orden3/6, las tres proyecciones de
orden2 a I y el soporte S/ST de la
primera semilla no cíclica permanecen
como en el padre par.

Se vuelven a permitir todas las normalizaciones
de la primera semilla compatibles **sólo**
con los seis sectores de orden seis, sin
asumir que las trazas de orden dos sigan
iguales. En las dos clases nuevas relevantes
son |c|=1 y 1/3, ambos signos.
Los índices netos positivos de antitripletes
en la unión de los sectores de orden3/6
son (por normalización) 3,0,0,3 y 3,2,1,0,
cada vez en a lo sumo una carga.
Por tanto el grupo impar no puede rescatar
dos hipercargas netas distintas.

Control directo de una construcción mixta:
orden cuatro x=(1,0,0,1,0,2), h=A,
t_k=2,t_θ=0, y la línea impar de clase
B con índices 22,23=1,2 en Γ.
Se pliega ésta como 4B/3 sobre la red par.
Se verifican las ocho redes fijas y tres
proyecciones, y las 96 trazas
con sector espacial de orden3/6 son iguales
hasta la única fase global de la semilla
(en el test, 1 salvo redondeo de 3×10⁻¹⁵).
Ambos grafos exactos tienen una semilla y
rango de restricciones 431. (La comparación no presupone
igualdad de trazas de orden dos.)

## 7. El corte en h es de hecho una condición de nivel

Se comprueba que los 15552 desplazamientos
originalmente admisibles h=a·I/6 son
**exactamente** los que satisfacen
3h²∈Z. En las tres líneas A2(2), la
norma módulo 3 de cada clase es 0 o 1;
la condición exige cero o tres líneas
no nulas. Las 1728 etiquetas de clase
trivial y las 13824 de las ocho clases
quirales agotan el corte de norma.

Este corte se conserva al plegar:
θ fija el espacio puramente izquierdo I.
Su característica afín difiere de h por
la proyección de un vector cuántico δ
que empareja integralmente con I en el
primo 3 (en el plegado par sólo se
introducen denominadores de potencia dos;
el impar de raíces heredadas deja I_θ
igual a su padre par). Así 6h·δ y
3δ² son 3-ádicamente enteros: 6h∈I y
3G_I^-1 tiene denominadores coprimos a 3.
El test T^6 de la característica h+δ
requiere que 3(h+δ)² sea entero, con la
misma fase osciladora que el giro
no desplazado. Un fallo de 3h² en el
primo 3 no se corrige por tales fases.
Por tanto las clases que fallan la
condición inicial no pueden recuperarse
con esas líneas.

La clase trivial h∈I* tiene trialidad
de color cero en todos los sectores,
pues I_color está contenido en los
retículos plegados que conservan las
raíces y las fases cuánticas emparejan
integralmente con I_color. No puede
dar un triplete fundamental de ese
color heredado. Esto explica por qué
las ocho clases antes examinadas son
las relevantes para h de orden
divisor seis en la red original.

**Conclusión con alcance:** campos de
los dos tipos netos de antiquark no
aparecen simultáneamente en B46 con
grupos de desplazamiento de exponente
divisor doce, color/débil e hipercarga
en I heredados, h de orden divisor seis
en Γ, k=θ³_L con 3h inicialmente y
lifts estándar. No se excluyen extensiones
del grupo donde θ no sea de orden seis
antes de plegar, órdenes ocho/nueve y
mayores, otros giros/lifts, realces con
Cartan fuera de I, ni geometrías distintas.
No es una derivación de D=4.

## Reproducción

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts
python agents/dot/scripts/opus_b46_order4.py
python agents/dot/scripts/opus_b46_order4_multi.py
python agents/dot/scripts/opus_b46_order4_spectra.py
python agents/dot/scripts/opus_b46_order12_witness.py
```

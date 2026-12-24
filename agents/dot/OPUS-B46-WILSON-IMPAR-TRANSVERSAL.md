# B46: revisión de los momentos transversales con líneas de orden tres (#654)

**18 diciembre 2026, 18:07 UTC.** Pin `c61a430`.
La [nota anterior](OPUS-B46-WILSON-EQUIVALENCIAS.md) corregía
que la cancelación automática de las órbitas de longitud dos
de θ² no sobrevive necesariamente a introducir k.
Aquí se comprueban los retículos que realmente determinan
su proyección conjunta en las líneas impares de orden tres.

## 1. Fases que conservan las raíces

La geometría de los doce planos de B46 es la misma por
las isometrías propias de la sesión anterior. Se trabaja
en el plano 0, color original línea 1 y raíz débil
(0,0,-1,0,0,0). El núcleo conjunto mod 3 de θ−1 y k−1
tiene dimensión 8 en Γ/3Γ. Entre las fases compatibles
con la condición de norma, las 243 de clase cero en I
tenían la propiedad de no separar las tres clases de
carga familiar. Pero **eso no garantiza que las raíces
se conserven**. Comprobamos la fase en los representantes
de las órbitas de raíces del padre, no sólo en I:

| raíces de línea 1, línea 2 | fases |
|---|---:|
| 0,0 | 108 |
| 0,6 | 54 |
| 6,0 | 54 |
| 6,6 | 27 |

Las fases separadoras de clase no cero (la otra familia
de la prueba anterior) ya pierden el SU(3) heredado
como álgebra de esas raíces. Luego para conservar el
color entero y una raíz débil original sólo quedan
las 27 fases de la última fila, incluyendo cero.
Forman un espacio **ternario**
de dimensión 3, con norma B² divisible por seis.
Las simetrías propias que conservan color y la pareja
débil agrupan las 14 clases modulo signo en seis
órbitas de tamaños 1,1,2,1,6,3.

Para A=B/3, la condición de nivel de la línea sola es
3A² par. Se reconstruye el retículo unimodular par
Γ_A con base exacta. La clase A puede tener una parte
derecha; no se elimina por hipótesis. Si τ∈Γ con
A·τ=1/3 modulo 1, la fase cuántica independiente de
θ da h→h+tτ con t∈{0,1,2}. k de orden dos no admite
torsión discreta con un grupo de exponente tres
(cualquier carácter común debe tener orden divisor
de 2 y de 3).

## 2. Los retículos que importan a θ² no se alteran

En cada una de las seis órbitas y para los 14
representantes modulo signo se comprueban las bases
saturadas en Γ original. **Los retículos fijos completos
de los ocho elementos (j,e) con j=1,2,4,5 no cambian**:
se igualan las HNF en coordenadas originales.
Los tres retículos de orden dos k,θ³,θ³k sí
pueden cambiar; sus proyecciones en I son iguales
antes y después (certificado por HNF de proyecciones).
No se confunde igualdad de determinante con igualdad
de retículo.

Por consiguiente las cuatro trazas de generador
necesarias para el sector θ² (de θ,θk,θ²k y θ²)
son las mismas que sin Wilson. Las fases tτ no
alteran su restricción a un retículo fijo que sigue
siendo un retículo de Γ. Las 32 firmas cíclicas de
los 13824 h admisibles de cada geometría son
exactamente las del problema sin Wilson para el sector
θ², incluyendo los tres valores de t. Esto no es un
argumento de cancelación de momentos fuera de I:
es identidad de las trazas cíclicas completas, por
lo que también conserva sus contribuciones transversales.
El censo sin línea de la sesión anterior verificó
en sus dos clases reducidas que θ² no contiene
antitripletes netos (de hecho está vacío de fermiones).
La ventana de θ²k tampoco se amplía porque su retículo
fijo y su clase de desplazamiento son idénticos.
Por tanto una línea impar de orden tres que conserve
las raíces heredadas no resuelve los dos antiquarks.

## 3. Varias líneas de exponente tres: forma alternante

Para una base B_i del espacio ternario de dimensión tres,
la generalización del plegado de la [nota par](OPUS-B46-WILSON-MULTIPLES.md)
usa A_i=B_i/3, m_i∈F3 y C_ij∈{0,1/3,2/3} con
C_ii=A_i²/2 y C_ij+C_ji=A_i·A_j módulo 1.
Hay trece planos de rango dos (tres fases mutuas por
plano) y un espacio de rango tres (27 fases mutuas).

Un giro g que fija cada B_i modulo 3 no necesariamente
preserva el retículo plegado. Es necesario y suficiente

    F_g(B_i,B_j)= B_i·(B_j g−B_j)/3 ≡ 0 mod 3.

En efecto, bajo el giro A_j va a A_j+ξ_j, con
ξ_j=(B_j g−B_j)/3∈Γ. La condición de la fase en i
sólo cambia en Σm_j A_i·ξ_j, que debe ser entera para
todo m_j. Esto no depende de la elección C.
La forma F_g es alternante y bien definida modulo 3:
g isométrico implica que la suma de las dos parejas
transpuestas es un múltiplo de nueve antes de dividir
por tres, y cambiar B_j por B_j+3λ no cambia el valor
porque B_i es fijo modulo tres.

En la base extraída por orden lexicográfico de las
27 fases se obtiene exactamente

    F_θ = [[0,0,2],[0,0,2],[1,1,0]],
    F_k = 0.

F_θ tiene rango 2 y radical de dimensión 1.
Así los únicos planos compatibles son los cuatro
que contienen el radical; el espacio de rango tres
no puede ser isotrópico. En la construcción directa
se obtienen 12 plegados compatibles de rango dos,
27 incompatibles de rango dos y los 27 de rango tres
incompatibles. No se rechaza una elección de fase
por una hipótesis fenomenológica: el giro no es una
isometría entera del retículo.

En los 12 retículos compatibles se comprueban las
ocho igualdades de retículos fijos de cuerpos de
orden tres/seis y las tres igualdades de proyección
de cuerpos de orden dos, como para las líneas únicas.
La primera parte también se deduce directamente:
si p=λ+Σm_i A_i está en la red múltiple, la suma
de las condiciones de la fase ponderadas por m_i
implica la condición cíclica
A(m)·λ + A(m)²/2 integral, con A(m)=Σm_i A_i.
Si p es fijo, pertenece al retículo fijo del
plegado de esa línea única, que aquí es el original.
A la inversa todos los vectores fijos viejos
pasan cada fase. No se necesita un argumento
incompleto sobre órbitas transversales.

**Resultado:** ninguna combinación de líneas de
exponente tres que conserve las raíces originales
ofrece dos tipos netos de antiquark con la hipercarga
del Cartan heredado. No se excluyen otros exponentes,
otras raíces emergentes o una dirección Y que use
Cartan nuevo fuera del subespacio fijo I.

## 4. Combinaciones de órdenes dos y tres

Ahora se permiten simultáneamente ambos grupos de
traslación, es decir exponente divisor de seis.
Denotemos Γ_E el plegado par, Γ_O el impar y Γ_C
el combinado. La fase discreta mutua entre los
grupos primarios no es libre, porque no hay
bicaracteres de orden divisor simultáneamente de
2 y 3. Se puede hacer el plegado en cualquier
orden, escogiendo representantes del otro grupo
en el primer retículo plegado. Por ejemplo una
línea B/3 se representa como -2B/3 en Γ_E,
pues 3(-2B/3)∈2Γ⊂Γ_E.

Una forma más algebraica de verlo es localizar
los retículos. A primo p, una traslación de orden n
coprimo con p tiene A∈Γ⊗Z_p. Su mA se absorbe en
λ, y las condiciones de fase también, porque
la periodicidad exige n(C_ij−A_i·A_j) integral
para esa columna. Las propias condiciones de
esa fila son triviales modulo Z_p, usando la
condición simétrica de C. Por tanto

    (Γ_C)_2=(Γ_E)_2,   (Γ_C)_3=(Γ_O)_3,
    (Γ_C)_p=Γ_p para otros primos.

Tomar el núcleo de g−1 (espacio fijo) y tomar
la proyección racional a I conmutan con esta
localización. Toda igualdad local de retículos
en todos los primos es igualdad global.
Por lo probado en §2–3, los ocho retículos
de orden tres/seis de Γ_C son **exactamente**
los de Γ_E, y las proyecciones en I de los
tres de orden dos son las de Γ_E.

Las fases cuánticas de orden dos se pueden
representar por 3τ_2 en vez de τ_2: conservan
el signo de la fase par y son triviales sobre
las terceras partes viejas. Las fases de orden tres
de θ se representan por vectores τ_3∈Γ_E
(no hay fase t_k de orden tres). Así en los
ocho retículos fijos que no cambian, las fases
de los nuevos generadores son idénticas a las
del caso par modulo un emparejamiento entero.
En particular todos los pares cíclicos de los
sectores de orden 3/6 coinciden en sus trazas.
La contribución transversal de θ² permanece
exactamente la que se calculó en las 18 clases
del caso par (aunque sus retículos de orden dos
sí puedan haber cambiado).

## 5. Semilla no cíclica relevante y normalización

El sector θ²k de orden seis también necesita
la semilla Z(θ,k) y sus imágenes S,T (órbita de 48).
Su retículo común L_θ queda idéntico. La inserción
ν de k en L_θ no cambia modulo dual integral.
Para la condición de soporte de S en L_k,
el momento p está en I⊗Q. En el primo 2
L_k combinado es el par localizado y el cambio
2τ_2 de fase es integral allí. En el primo 3,
3τ_2 empareja integralmente con Γ_O⊂Γ/3
(aquí Γ/3 significa el retículo (1/3)Γ);
p−3h sólo necesita la proyección en I, que es
la misma que antes. En todos los demás primos
no cambia nada. La condición de dualidad de S
es por tanto idéntica en la semilla. La de ST
tiene como destino L_{θ k}, que tampoco cambia.
En las clases relevantes del caso par la
dimensión uno del espacio de semillas ya fue
certificada exactamente. El grupo impar no
puede añadir amplitudes independientes; los
posibles controles adicionales de soporte sólo
pueden reducir las soluciones.

Hay que tener cuidado con la **normalización**:
las trazas de los sectores de orden dos pueden
variar y no se puede asumir que impongan las
mismas condiciones al multiplicador c de la
primera semilla. Para evitar esa suposición se
recalculó la proyección imponiendo los doce
caracteres **sólo en los seis sectores de orden seis**.
Un coeficiente de inserción de orden dos con
dimensión y módulo tres da las cuatro posibilidades
|c|=1 o 1/3, dos signos cada una; de hecho las cuatro
pasan el control restringido en las tres clases
críticas 7,8,11 del censo par. En vez de eliminar
prematuramente 1/3, se lee el índice neto de
antitripletes en todos los sectores de orden 3/6,
restando los tripletes conjugados a la misma carga.

Para las cuatro normalizaciones de cada clase, el
índice neto positivo de (3bar,1), agrupado por
carga fuera del color, es:

| clase | multiplicidades positivas, una por normalización |
|---:|---|
| 7 | 3, 0, 0, 3 |
| 8 | 3, 2, 1, 0 |
| 11 | 3, 2, 1, 0 |

En ninguno hay dos cargas distintas con índice
positivo al mismo tiempo. Las otras quince clases
no lo permiten por el filtro previo (θ² no aumenta
el índice neto y θ²k como máximo una rebanada).
Los controles de los sectores de orden dos o de
los estados masivos, sean los que sean, no pueden
introducir una quinta normalización del primer
espacio de semillas ni alterar estas trazas.

Como verificación independiente se construyó un
plegado combinado con la línea par crítica
A=(b3+b5)/2, t_k=1,t_θ=0, y la línea impar de
clase B=(0,…,0,1,2,0,0,0,0) (índices 22,23
de Γ, base original). Se comprueban los ocho
retículos fijos y las tres proyecciones exactas,
el cierre de los padres y de la órbita de 48,
el rango uno exacto de la semilla y todos los
soportes. **Las 96 trazas con sector espacial
de orden tres/seis coinciden** con las del padre
par tras una única fase global de la semilla.
No se afirma igualdad del sector de orden dos
ni del espectro completo sin masa.

## 6. Alcance final

Para exponente divisor de seis, con las raíces
de color y débil heredadas, la hipercarga dentro
del Cartan fijo I, h admisible de los cosets
quirales del padre y k=θ³_L con 3h y sus fases
cuánticas, la búsqueda de dos tipos netos de
antiquark queda cerrada. Es una conclusión
de espectros sin masa y de restricciones modulares
necesarias, con matemática exacta de retículos,
rangos certificados y proyecciones numéricas
controladas. El candado de color se conserva
(I está contenido en los retículos plegados
y las fases cuánticas emparejan enteramente con I),
por lo que sólo los sectores con j=2 y su CPT
conjugado pueden aportar los antitripletes netos.
No se necesita suprimir el momento transversal.

No se descartan fases de exponente cuatro, nueve u
otros, grupos de rotaciones alternativos, h de clase
no quiral en el padre, Cartan nuevos fuera de I
(que podría afectar a la hipercarga), álgebras
de color realzadas distintas, otros lifts, ni
otras geometrías de moonshine. No es una derivación
de D=4 ni un no-go del programa global.

## Reproducción

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts
python agents/dot/scripts/opus_b46_odd_transverse.py
python agents/dot/scripts/opus_b46_odd_multi.py
python agents/dot/scripts/opus_b46_order6_norms.py
python agents/dot/scripts/opus_b46_mixed_witness.py
```

# El giro central admite un límite de seis direcciones grandes

**Estado:** certificado racional e integral exacto para la parte Narain
del candidato. Se construye una deformación del orbifold de partida
que conserva los dos giros y produce una torre de momento ligera.
No se sigue la rama con valores escalares del vacío efectivo a lo
largo de esa deformación.

## Qué habría sido una obstrucción

Un giro puede actuar de manera diferente a izquierda y derecha en
una base de corrientes y aun así admitir una polarización de momentos
y enrollamientos compatible con esos giros. Para descartar un límite
convencional de seis direcciones grandes, una primera prueba es
buscar un subespacio nulo racional de rango seis que el giro
preserve. No basta comparar las frecuencias en la base original.
Véanse [Groot Nibbelink y Vaudrevange](https://doi.org/10.1007/JHEP04%282017%29030)
para orbifolds de Narain y
[Israel, Melnikov y Proto](https://doi.org/10.21468/SciPostPhys.20.2.039)
para el criterio cinemático de decompactificación.

En el [candidato central](MIXED-SIX-E6-CENTRAL-THREE.md),
el giro derecho de orden tres no deja ningún plano quieto. Aun así,
la prueba da el resultado contrario a una obstrucción: **hay** una
polarización nula primitiva de rango seis, estable bajo el generador
y por tanto bajo los dos primos.

## Certificado

Escribimos los vectores en coordenadas de raíces simples. En cada
fila de la tabla, se toma el vector y su imagen bajo el giro de su
propio lado. Los otros bloques izquierdos son cero. El bloque
izquierdo 0 es el E6 con giro en D4, y el 2 el E6 con giro en A5A1.
El lado derecho es un E6 con signo de Lorentz negativo.

| Orden del par | Bloque izquierdo | Semilla izquierda | Semilla derecha |
|---|---|---|---|
| 6 | 0 | (0,0,1,1,0,0) | (0,1,0,0,0,0) |
| 6 | 2 | (1,0,2,2,1,0) | (1,0,1,0,−1,−1) |
| 3 | 2 | (1,0,0,0,1,0) | (1,0,0,0,1,0) |

En ambos lados los tres Gram positivos son
`[[2,1],[1,2]]`, `[[4,2],[2,4]]` y `[[4,−2],[−2,4]]`;
están en suma ortogonal. El giro tiene la misma matriz compañera
en cada par: polinomio x²−x+1, x²−x+1 y x²+x+1,
respectivamente. Al emparejar izquierda y derecha obtenemos seis
vectores nulos integrales independientes p_i=(l_i,r_i).
El test también construye seis vectores de la red completa
(cinco raíces simples y un vector de pegado) cuya matriz de
emparejamiento con los p_i tiene determinante −1. Por tanto el
retículo I que generan los p_i es primitivo en Γ, no sólo en un
subretículo sin pegado: cualquier vector de Γ en su span racional
tiene coordenadas enteras al emparejar con esos seis compañeros.

La red positiva residual I^⊥/I es par unimodular de rango 16.
Se puede ver separando seis pares hiperbólicos: se eligen compañeros
duales sobre ℤ y se corrigen por sumas enteras de los p_i para
anular su Gram (su diagonal ya es par). La última copia izquierda
de E6 está ortogonal al bloque construido y se incrusta sin perder
norma en el cociente. De las dos redes pares unimodulares de
rango 16 ([Conway y Sloane](https://neilsloane.com/doc/Me102.pdf)),
esto selecciona E8⊕E8 y excluye D16⁺. En efecto, en D16 las raíces
son ±e_i±e_j. Fijada la raíz central de E6 como e₁−e₂, de
sus tres vecinas mutuamente ortogonales dos tendrían que tener
la forma −e₁±e_k (o e₂±e_k). Ninguna de esas dos puede
extenderse un nodo más sin enlazar la otra o la raíz central.
Pero en el nodo central de E6 sólo hay un brazo de longitud uno.

## La familia invariante y la torre ligera

El grafo opuesto q_i=(l_i,−r_i) también es nulo y estable. El
emparejamiento entre los dos es dos veces el Gram positivo de
arriba, no degenerado. Una transformación de Lorentz de la red
real puede escalar p_i por e^(−s), q_i por e^s y dejar fijo el
complemento positivo. Conmuta con el giro de orden seis, de modo que
define una recta en el espacio de deformaciones de Narain que
conservan el orbifold. El conteo exacto de deformaciones de Narain
lineales en la base original, como dimensión de los mapas
izquierda-derecha invariantes, da 60 si sólo se conserva el giro de
orden dos, 36 si sólo se conserva el de orden tres y 16 si se
conservan ambos. No se cuenta el cociente de todas las ramas
de Higgs ni se afirma que esos parámetros sean singletes de la
simetría gauge aumentada del punto inicial.

El subretículo I proporciona estados no torcidos con los
osciladores externos del gravitón. Como p_i²=0 en la red de
Lorentz, las masas de esos estados vienen del momento interno y
escalan como e^(−s). Los vectores genéricos de I tienen órbitas
de longitud seis. Cualquier fase de la elevación de orden seis
se cancela a lo largo de una órbita completa, que por ello contiene
una combinación invariante. La proyección deja una torre ligera
de rango seis. No es necesario que el giro fije alguno de esos
momentos de manera individual.

**Consecuencia para la pregunta original:** el Yukawa 6–3–2 y el
vacío efectivo local anterior son resultados de este modelo, pero
no demuestran que sus cuatro dimensiones sean intrínsecas. La
acción del orbifold de partida admite una ruta de volumen grande
en las seis direcciones internas. Un [control posterior](MIXED-SIX-E6-CENTRAL-THREE-CUSP-YUKAWA.md)
prolonga un Yukawa en un intervalo local; no demuestra que éste,
el vacío con FI o la simetría gauge persistan hasta el límite. Tampoco se descartan otros candidatos
sin esa ruta, ni se afirma que toda dualidad del CFT completo sea
una difeomorfía geométrica.

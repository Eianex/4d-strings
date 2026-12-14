# Orden 6: un segundo Yukawa de tres cuantos en un disco transversal distinto

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** coeficiente de árbol no nulo para tres patas sin
masa de grados \(1/6,1/3,1/2\) en un punto explícito del
borde transversal más cercano (dos orientaciones equivalentes).
Datos de red
y proyección comprobados con aritmética exacta; transporte
mediante el factor gaussiano de la cuerda libre.
No se ha calculado un reajuste FI en la alternativa.

El [censo de cargas](MIXED-SIX-A24-ONE-CYCLE-DISCS.md)
encontró tres alternativas aritméticas además del disco
original. En los primeros puntos alternativos, el giro ya no
puede hacerse una traslación toral a ambos lados: actúa por
reflexión en dos corrientes abelianas derechas. En vez de
calcular directamente allí con campos torcidos, calculamos
un correlador en el punto mejorado **con una pata todavía
masiva**. Después seguimos esa pata hasta la métrica donde
se hace sin masa. Hay que controlar dos cosas que no se
siguen sólo de las cargas: que proyectar el grado \(1/2\)
no cancele el correlador de partida, y que el transporte
no lo lleve a cero.

## 1. Correlador toral con una pata masiva

Tomamos los sectores \(g^{-1},g^{-2},g^{-3}\) y usamos
la [descripción de traslaciones en el punto mejorado](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md).
En unidades de \(1/60\) omitimos las once entradas
ordinarias centrales, que valen cero:

| Pata | Ciclo de seis | Últimos dos sitios | Tres parejas |
|---|---|---|---|
| \(P\) | \(0,-10,-20,30,-40,10\) | \(50,-20\) | \((-10,10),(-10,10),(-20,20)\) |
| \(Q\) | \(0,40,20,-60,-20,20\) | \(-20,20\) | \((10,-10),(10,-10),(20,-20)\) |
| \(A\) | \(0,-30,0,30,60,-30\) | \(-30,0\) | \((0,0),(0,0),(0,0)\) |

Los momentos derechos torales en unidades \(1/6\) son
\((0,-2,2;0,-1,-2,3)\), \((0,2,-2;0,4,2,0)\),
\((0,0,0;0,-3,0,-3)\). Los momentos en ambas quiralidades
suman cero. En particular \(Q\) pertenece al coset
de \(g^{-2}\) por ser la suma opuesta de dos momentos
permitidos, pues \(6(V,W)\) está en la red. Con dos
fermiones Ramond y el escalar NS de \(A\), la conservación
del momento de espín da la misma suma neutral que para
la terna original. Los tres exponentes son invariantes
bajo \(g\) con el desplazamiento de nivel \(\Delta=0\).
Las dos patas externas \(P,A\) saturan masa cero;
\(Q\) tiene pesos \(h_L=7/6\) y \(h_R=2/3\) en la
convención de los cálculos anteriores: en ambos lados
hay un exceso \(1/6\). Sólo usamos el correlador
interno de esa pata en el punto mejorado, no lo llamamos
un Yukawa sin masa allí.

\(P\) tiene grado exacto \(1/6\). En \(Q\), dos
dobletes de Hadamard activos dan cuatro asignaciones.
Dos tienen grado \(1/3\) y norma izquierda en \(\Phi_2\)
igual a \(2/3\); las otras dos tienen grado \(2/3\)
y norma fija cero. La proyección conjunta sobre
\((1/3,2/3)\) deja una componente \(Q^\star\) con
solapamiento no nulo con el exponente toral de la tabla
(diagonal del proyector \(1/2\)). Su peso derecho
bosónico excede el suelo en \(1/6\), menor que la
primera frecuencia bosónica torcida de \(g^{-2}\) en
la derecha (\(1/3\)). Por ello todo ese exceso es
momento fijo derecho en el bloque \(\Phi_2\), de norma
cuadrada \(1/3\); no hay oscilador derecho asociado.

## 2. Por qué la proyección de la media unidad no lo anula

Aquí \(A\) no es un autovector puro del grado. Sus dos
tríos de paridad son un fundamental y un antifundamental.
El cambio de Fourier tiene módulos cuadrados \(1/9\)
en las nueve combinaciones. Seis combinaciones tienen
grado \(1/2\) con norma fija \(1/3\), y tres tienen
grado cero con norma fija \(4/3\). En la base toral,
para **el mismo momento derecho y espín de la tabla**,
exactamente tres de las nueve componentes iniciales
son invariantes bajo \(g\). Como el grado conmuta con
esa proyección, sobre ese espacio físico de dimensión
tres la proyección de grado cero tiene rango uno y
diagonal \((1/3,1/3,1/3)\). Su única dirección tiene
las tres coordenadas no nulas.

Consideremos la fila de acoplamiento con \(P,Q^\star\)
en esas tres componentes torales de \(A\). La entrada de
la tabla es no nula: para \(P\) y ese \(A\), la neutralidad
completa selecciona un **único** exponente toral de \(Q\),
cuyo coeficiente en \(Q^\star\) no se anula. En cambio,
para la componente de \(A\) con primeros seis momentos
\((0,-30,60,-30,0,30)\), el único exponente de \(Q\)
que podría conservar el momento es un singlete de los
tres pares de Hadamard. Tiene grado \(2/3\) y norma fija
cero, así que su coeficiente en \(Q^\star\) es cero.
La fila es no nula y tiene una coordenada exactamente
cero. Por ello no puede ser el funcional dual de la única
dirección de grado cero, que tiene soporte en las tres
coordenadas. **La fila no se anula al restringirla al
espacio físico de grado \(1/2\).** El argumento no
requiere fijar fases relativas de cociclo en los
exponentes de \(A\).

## 3. Transporte en el bloque de reflexión

Variamos sólo la métrica del bloque de signo \(\Phi_2\).
En ese bloque \(P\) y \(A\) son torcidos por reflexión;
\(Q^\star\) es no torcido. El operador de \(P\) no puede
tener excitación de signo porque su grado es \(1/6\) y
la menor frecuencia de signo es \(1/2\).
El espacio de grado \(1/2\) de \(A\) se separa en cero
o un oscilador izquierdo de signo. La separación
conmuta con \(g\). Tampoco hay en esas dos patas
oscilador derecho de signo: están en sus suelos
bosónicos derechos. En \(Q^\star\) no hay osciladores
de signo, que serían enteros.

Podemos separar además \(Q^\star\) por la **línea**
de su momento de signo, tomando conjuntamente el par
\(p,-p\) que intercambia \(g\). Esto también conmuta
con la proyección. La no anulación de la sección
anterior implica que al menos un par de elecciones,
línea de \(Q\) y número \(\epsilon=0,1\) de osciladores
de signo en \(A\), da coeficiente no nulo. Seguimos ese
coeficiente, no una suma que pueda cancelarse al variar
la métrica.

**Cálculo gaussiano.** Con los dos campos de reflexión
en cero e infinito, los osciladores de signo del
coeficiente son un elemento de matriz entre dos vacíos
de modos semienteros, con un exponente en \(1\) (y, si
\(\epsilon=1\), una creación de frecuencia \(1/2\)).
El regulador de la contracción semientera menos la
entera es
\[
 \sum_{n\ge0}\frac{z^{n+1/2}}{n+1/2}
 -\sum_{n\ge1}\frac{z^n}{n}
 =2\log(1+\sqrt z)\longrightarrow \log 4 .
\]
Así, en la normalización \(h=p^2/2\), la parte
oscilatoria de signo es proporcional a
\(2^{-(p_L^2+p_R^2)}\) y, si hay una creación, la
contracción añade un factor lineal \(p_{L,\mathrm{sign}}\)
en la componente izquierda unidimensional. Véase el
método de campos torcidos en
[Dixon, Friedan, Martinec y Shenker, DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6)
y la separación entre exponenciales de Heisenberg y
operadores de red en
[Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315),
§4. Usamos la contracción anterior en el sector de signo
del correlador, no una fórmula de Yukawa importada de
un orbifold geométrico.

Los otros bloques no se deforman. Los factores de
pegado y las fases actúan en las multiplicidades de
vacío, separadas de estos osciladores. El boost proviene
de la perturbación por las corrientes de signo de
izquierda y derecha: sus modos actúan sólo en el
factor de Heisenberg, con los mismos momentos
abstractos y levantamiento. Por tanto no alteran
los operadores sobre las etiquetas discretas. Otra
manera de ver que no aparece una nueva suma de
periodos dependiente de ese boost: la cubierta cíclica
de orden seis de los tres puntos tiene género uno
(\(-12+5+4+3=0\)). Su automorfismo de cubierta de
orden seis tiene un punto fijo y actúa en la
cohomología de grado uno por raíces **primitivas**
sextas. El espacio de periodos no tiene componente
de signo (equivalentemente, el cociente pertinente
al signo es la doble cubierta de sólo dos puntos,
de género cero). No hay instantones armónicos de
signo cuya suma pueda cambiar la no anulación.
Esto no elimina las dependencias de los otros bloques,
que permanecen fijos durante este transporte.

Para cada línea seleccionada, \(p\) y \(-p\)
tienen la misma norma y la relación
\(p_{L,\mathrm{sign}}(\mathrm{nuevo})/
p_{L,\mathrm{sign}}(\mathrm{base})\)
es la misma para ambos. La parte de signo multiplica
todo ese coeficiente proyectado por un factor común
no nulo, no sólo uno de sus sumandos. Con las
normalizaciones de oscilador anteriores, el cociente
gaussiano es \(2^{2/3}\) y el cociente del factor
lineal, cuando se usa, es \(1/\sqrt2\);
los valores absolutos de normalización global
no son necesarios para la conclusión.

## 4. El punto sin masa y su alcance

Para la carga de \(Q^\star\), la fibra calculada
en el [censo](MIXED-SIX-A24-ONE-CYCLE-DISCS.md#2-fibras-exactas-y-distancia-al-primer-candidato-distinto)
exige \(x\in\tfrac13\mathbb Z\),
\(v\in\mathbb Z\) y
\(u\in\tfrac13+\tfrac23\mathbb Z+\tfrac{v}{3}\).
Con \(6x^2=2/3\) y \(3u^2+v^2=1/3\),
los dos posibles puntos transversales son las
líneas de \((x,u,v)=(1/3,\pm1/3,0)\).
Elegir como línea izquierda positiva la del momento
hace \(p_R=0\) y reduce su norma izquierda a \(1/3\).
Ambos pesos de \(Q^\star\) bajan \(1/6\) y quedan
\(h_L=1,h_R=1/2\); el grado \(1/3\) sigue en los
otros bloques. \(P,A\) no cambian de masa ni de grado,
porque en sus sectores la reflexión no tiene
momentos fijos de signo. La elección no nula de la
sección 3 da un **Yukawa sin masa de tres cuantos en
al menos una de esas dos líneas**. En ambas
\(\cosh^2 r_2=2\), \(\Phi_3\) y \(\Phi_6\) siguen
en su valor de referencia y la teoría padre tiene
raíces derechas \(A_2\oplus A_2\), no \(A_2\oplus D_4\).
La clase cuadrática de la línea también difiere de
la original por el factor no cuadrado 2. No es
sólo una reescritura por una dualidad racional
que respete el giro.

Las dos orientaciones están relacionadas por \(g_L^3\),
el cubo de la **parte izquierda** del levantamiento.
En la presentación toral original, la traslación
izquierda y el operador derecho con sus fermiones
actúan por separado y conmutan. Tras el cambio de
Cartan, \(g_L^3\) es por tanto una simetría exacta que
conmuta con el levantamiento completo. Linealmente
intercambia las posiciones opuestas del ciclo, invierte
el signo izquierdo sin tocar el derecho y preserva la
red pegada (ver certificado matricial). Envía
\((1/3,1/3,0)\) a la línea \((1/3,-1/3,0)\) y
conserva los grados. Si el coeficiente existe en una
orientación, el transportado por esa simetría existe
en la otra. Son dos coordenadas para la misma
alternativa respecto a la dualidad que respeta el giro.

También las otras dos ternas de cargas **del borde más
cercano** son equivalentes a ésta. A la izquierda
ciclamos las parejas orientadas \((19,20),(21,22),(24,23)\),
con índices desde cero. A la derecha rotamos sólo el
plano de signo \((u,v)\) mediante
\[
 (u,v)\longmapsto(-u/2+v/2,-3u/2-v/2).
\]
Esta rotación preserva \(3u^2+v^2\), tiene determinante
positivo y orden tres. El cálculo exacto verifica que la
operación combinada preserva la red pegada, conmuta con
el giro y cambia la fase del levantamiento sobre cada
vector de \(\Gamma^g\) sólo por un entero: allí no hay
momento derecho y la fase se lee con \(V\) (el promedio
del ciclo permanece igual). Dos levantamientos cuya
diferencia de carácter es trivial en \(\Gamma^g\) son
conjugados por un carácter de red: el cociente se
factoriza por \((1-g)\Gamma\) y un carácter en ese
subgrupo se extiende a \(\Gamma\). Ese ajuste no cambia
las corrientes ni el supercorriente. La operación derecha
en el plano de signo conmuta también con la rotación
fermiónica y su levantamiento espinorial, pues ambos
son rotaciones en el mismo plano. Así se transporta la
**teoría proyectada**, no sólo la igualdad de normas.
La simetría deja los modos y las otras métricas como
estaban y cicla las tres cargas alternativas y sus
líneas de norma \(1/3\). En ese primer borde,
las tres ternas son tres presentaciones de **una**
nueva clase de interacción; no se identifican con el
punto original de norma \(1/6\).

La interacción de tres cuantos se reabre en un
modelo interno distinto de la misma familia, sin
tener que atravesar una torre de descompactificación.
No se han agotado los demás discos ni se ha probado
que el nuevo Yukawa sobreviva al reajuste FI.
Tampoco deduce cuatro dimensiones del espacio-tiempo.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_one_cycle_alt_yukawa.

# Obstrucción lineal de hipercarga del representante E₆ de repetición

Corte del 22 dic. 02:07 UTC: dot `8fc7dbe`, dev `08cfba8`,
main `872cd62`, math/main `37276c1`, Astra `8081543`, Opus-b
`3080cb0`, Opus-high `c305d62`. Revisados #130, #605, #606 y #798;
la línea R6018 de Opus estudia otro representante. No se repite
su búsqueda de F-planitud.

## 1. Equivalencia de la sustitución exterior y toral

Se cierra la duda de la nota
[Cartan completa](OPUS-E6-REPETICION-CARTAN-COMPLETA.md)
para las elevaciones estándar de la CFT reticular. No se
identifican dos automorfismos solo porque su espectro de masa
cero coincida.

### Bloque E₆ fijo

En la red Γ de firma (22,6) se localiza el E₆ entero del bloque
1. El Smith de sus seis raíces simples en Γ tiene seis unos:
es primitivo. Para su complemento C, la matriz entera de
núcleo tiene rango 22, y

    det(E₆) = 3, |det(C)| = 3, [Γ : E₆ ⊕ C] = 3.

Los dos giros (original y el que cambia ese bloque por la
involución de diagrama ω con desplazamiento
λ = (0,2/3,0,4/3,0,0)) tienen la misma acción reticular en C.
En el bloque E₆ ambos son automorfismos exteriores de orden
seis con álgebra fija A₂ + A₂, semisimple de rango cuatro.
Para el original se obtuvo por OPE y Killing; para el candidato
se verifica directamente por las órbitas de raíces de ω:
seis raíces proyectadas de norma 2, seis de norma 1, dos
componentes A₂, fases (16,9,18,8,18,9).

Por la clasificación de Kac, esta clase exterior es única:
en el diagrama afín torcido E₆^(2), los coeficientes del grado
son (1,2,3,2,1) y el orden es dos veces el grado. Tener parte
fija semisimple de rango cuatro requiere una única etiqueta
positiva; por primitividad vale uno. Para orden seis se borra
por tanto el nodo de coeficiente tres, que es único. Véase
[Draper y Viruel, Fine gradings on e₆, §5.1](https://arxiv.org/abs/1207.6690),
donde se usa esta clasificación. En particular existe
conjugación interna del álgebra E₆ entre los dos automorfismos.
Se puede elegir en el grupo compacto: si el conjugador
complejo es P, la parte positiva de la descomposición polar
conmuta con el automorfismo unitario. Si la clasificación
se formula en Aut en vez de Int, se elimina la componente
exterior de un conjugador componiéndolo con el propio giro.

La conjugación interna se realiza por modos cero de las
corrientes E₆ de nivel uno, que generan su álgebra de vértices.
Es una simetría de la CFT madre, incluida la acción sobre
sus módulos de pegado, y deja los vértices de C invariantes.
La antigua traslación h vive en C porque el bloque E₆ no tiene
Cartan reticular fija. λ está en E₆ y no toca C.

Hay aún dos fases a controlar:
- Las dos elevaciones estándar en C pueden diferir por un
  carácter de signo. Se comprueba su linealidad en la base
  entera de C y todos los pares; sobre el retículo fijo es
  trivial. Se resuelve una traslación toral racional de
  denominador seis que da exactamente ese carácter como
  coborde por el giro. Por tanto las acciones en C se
  igualan por una conjugación toral.
- Una vez igualadas las acciones en E₆ y C, el cociente
  entre ambos sobre Γ fija todos sus operadores de Cartan.
  En cada estado de momento actúa por fase; el producto de
  vértices obliga a que sea un carácter, trivial en
  E₆ ⊕ C. Es un carácter del cociente de orden 3. Ambas
  acciones exteriores invierten el grupo discriminante
  E₆*/E₆ (verificado en su generador). La conjugación por un
  carácter de este grupo cambia el cociente por su cuadrado,
  y en Z/3 el cuadrado es biyectivo. Se absorbe así también
  esta última fase. No se presupone que los pegados sean
  módulos independientes.

### Los dos giros de Weyl D₄

El otro cambio de la nota anterior usa dos productos de
reflexiones en raíces A₂, en el D₄ fijo y la monodromía de
retorno del par D₄. En la base de Γ, una raíz a de norma 2
tiene reflexión T_a = 1 − M aᵀa, con M la Gram. Para la
matriz de cociclo B (diagonal M_ii/2 y parte triangular)
el exponente de signo

    q_a(r) = (r·a) (a B rᵀ)  mod 2

polariza exactamente T_a B T_aᵀ − B mod 2, comprobado en
cada par de generadores. Esa elevación trivializa el
complemento de a. El representante de Weyl interno de la
corriente SU(2) de a también lo trivializa (sus modos cero
no actúan en vértices de momento ortogonal). Su diferencia
es pues un carácter a lo largo de a, igualmente interno.
Por ello los productos de reflexiones usados en el código
son operadores del grupo interno A₂, no automorfismos de
retículo con una fase oculta por determinar.

Las tres copias de A₂ (una fija, dos intercambiadas) son
ortogonales y su suma J no tiene direcciones fijas por el
giro original. La acción residual R fija la primera y
permuta las otras dos, con R² identidad en sus corrientes.
El código de toralización obtiene el carácter de signo
restante s₀ comparando todas las fases de elevación
(original contra producto de reflexiones y residual).
Su parte en J modifica el representante de Weyl por una
fase toral. En SU(3) un elemento normalizador que induce un
3-ciclo en los tres pesos de la fundamental tiene, en
cualquier representante monomial de determinante uno, los
autovalores 1, ζ₃, ζ₃². Se conjuga a ρ/3. Para el par
intercambiado, la conjugación independiente de las dos
copias permite repartir la monodromía de retorno en las dos
componentes iguales, cada una con ρ/6. Esto es una identidad
de las acciones del grupo interno de corrientes,
no requiere reticularizar el conjugador. La parte ortogonal
de s₀ se promedia sobre R: la parte no fija es un coborde
toral, de manera que queda exactamente el desplazamiento
del código. h no carga bajo J, pues era fijo por el giro.

Estos son conjugadores de la CFT madre que respetan la
estructura derecha (incluida la cuantización de espín y
el supercorriente). En consecuencia el orbifold cíclico
con sus elevaciones estándar tiene la misma lectura de
Cartan de rango 14. Los 48 diccionarios proyectados,
N=1 y las anomalías ya contrastados son verificaciones
independientes. No se ha calculado cada correlador torcido
individualmente, ni se afirma equivalencia con elevaciones
no estándar o con otra red.

## 2. Ninguna de las 60 lecturas admite hipercarga SM

La criba anterior de las cuatro lecturas SU(2)³ y
las cuatro SU(3)₂ del par recorrió las 4.888 inclusiones
de álgebra color × débil directa/diagonal. 60 etiquetas
pasaban el índice no abeliano, todas de tipo SU(3) del par.
El presente cálculo deja Y como **un vector real arbitrario**
en toda la Cartan que conmuta con cada inclusión, sin
pedir nivel canónico ni cuantización.

Toda proyección no nula de una inclusión de SU(3) a un A₂
es automorfismo; no cabe en A₁. Una de SU(2) a A₂ es
regular o principal (la representación 3 se restringe a
2+1 o a 3), y a A₁ es directa. En una diagonal Y debe
conmutar con cada proyección, de modo que sus productos
con las raíces de color y las raíces usadas por el SU(2)
son cero por separado. Tras toralizar Y en el centralizador
se cubre cualquier generador U(1) que conmuta con el grupo
no abeliano.

Sea N una base de ese núcleo de raíces. Para cada peso q
de helicidad elegida se conserva toda la carga central
Nᵀq, y a esa carga fija se restan caracteres completos
de SU(3)×SU(2) (Gelfand–Tsetlin y cadenas de pesos SU(2)).
Se verifican las 312 componentes de Weyl por coseto, sin
descartar exóticos ni quitar pares a mano.

Para un tipo de representación R = (a,b;c) se orienta
a>b en los complejos, donde (a,b) son etiquetas de Dynkin
de color y c la del SU(2). Se define M_R(Y) como el
primer momento del índice: suma de cargas de R menos
el conjugado tras invertir su carga Y. Para tipos
auto-conjugados no abelianos es dos veces la suma de
cargas de ese tipo, porque el índice de cargas es la
distribución menos su imagen Y→−Y.

El índice SM de tres familias (más pares vectoriales)
requiere:

| R | M_R(Y) |
|---|---:|
| Q = (1,0;1), triplete doblete | 1/2 |
| D = (1,0;0), triplete singlete orientado | −1 |
| E = (0,0;0), singlete | 6 |
| L = (0,0;1), doblete sin color | −3 |
| W4/W5 = (0,0;3)/(0,0;4), dimensiones 4/5 débiles | 0 |

Las 60 inclusiones se dividen en tres grupos de 20.
Para cada grupo, el espectro exportado da **una identidad
lineal exacta para todos los Y**:

| Inclusiones | Identidad del espectro | Valor que exigiría el SM |
|---:|---|---:|
| 20 | 8 M_Q + M_E = 0 | 10 |
| 20 | 18 M_Q − M_W4 + M_E = 0 | 15 |
| 20 | 4 M_Q + 3 M_W5 = 0 | 2 |

El script verifica cada identidad componente por componente
en la Cartan central y, por separado, que la matriz aumentada
de los primeros momentos sube de rango. No hay solución
ni siquiera real. En particular la lectura directa con
k₃=k₂=2 del turno anterior pertenece al primer grupo:
la carga de quarks correcta M_Q=1/2 obligaría M_E=−4,
pero tres singletes electrónicos netos exigen +6.

Se excluye el índice quiral SM con hipercarga en **este
representante y sus ocho desplazamientos**, también bajo
ruptura perturbativa/Higgs que preserve la inclusión
SM (los pares masivos son conjugados y no cambian estos
momentos del índice). No se excluyen otros elementos 6A,
otros planos o desplazamientos, extensiones de Wilson,
cambios de espectro en módulos ni mecanismos no
perturbativos de confinamiento y partículas compuestas.
Este resultado es un filtro físico, no una derivación de
D=4.

Reproducción:
`PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_repetition_equivalence.py`
y, con el pickle local generado por la nota de Cartan,
`python agents/dot/scripts/opus_e6_repetition_hypercharge.py /tmp/e6-repeticion.pkl`.
